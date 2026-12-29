"""File checksums for run inputs and artifact caches."""

import gzip
import hashlib
import json
import os
from collections.abc import Callable
from pathlib import Path

from genokeeper.textfile import DAMAGED

_CHUNK = 1 << 20
# The empty block every whole BGZF file ends with (the SAM specification, 4.1.2).
_BGZF_END = bytes.fromhex("1f8b08040000000000ff0600424302001b0003000000000000000000")


def sha256_file(path: Path) -> str:
    """The hex sha256 of the file at `path`, read in 1 MiB chunks."""
    digest = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(_CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


def _sorted_records(path: Path) -> bytes:
    records = (b"\n" + path.read_bytes().removesuffix(b"\n")).split(b"\n>")
    return b"\n>".join(sorted(records))


def fasta_records_sha256(path: Path) -> str:
    """The hex sha256 of the FASTA at `path` with its records sorted, read whole: the same
    for the same records in any order, another for one changed, missing, repeated or cut."""
    return hashlib.sha256(_sorted_records(path)).hexdigest()


def write_sorted_fasta(path: Path, dest: Path) -> None:
    """The FASTA at `path` with its records sorted by their bytes, as `dest`."""
    dest.write_bytes(_sorted_records(path).removeprefix(b"\n") + b"\n")


def md5_file(path: Path) -> str:
    """The hex md5 of the file at `path`, read in 1 MiB chunks: an identity the calibration
    compares (the checkpoint's and reference's md5, as their publishers list them), not a
    security check."""
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as f:
        while chunk := f.read(_CHUNK):
            digest.update(chunk)
    return digest.hexdigest()


def bgzf_text_sha256(path: Path) -> str:
    """The hex sha256 of what the BGZF file `path` holds, which another zlib compresses to
    other bytes. `ValueError` for one damaged (each block's checksum) or cut short (no end
    block)."""
    try:
        with path.open("rb") as raw, gzip.open(raw) as f:
            digest = hashlib.file_digest(f, "sha256").hexdigest()
            raw.seek(-min(len(_BGZF_END), path.stat().st_size), os.SEEK_END)
            if raw.read() != _BGZF_END:
                raise EOFError
    except DAMAGED as e:
        raise ValueError(f"{path} is damaged or cut short; delete it") from e
    return digest


def bgzf_text_sha256_cached(path: Path, cache: Path) -> str:
    """`bgzf_text_sha256(path)`, kept in `cache` as `sha256_cached` keeps the file's."""
    return _cached_digest(path, cache, "bgzf_text_sha256", bgzf_text_sha256)


def md5_cached(path: Path, cache: Path) -> str:
    """`md5_file(path)`, kept in `cache` beside the file's sha256 as `sha256_cached` keeps
    that (and on the same anchor)."""
    return _cached_digest(path, cache, "md5", md5_file)


def sha256_cached(path: Path, cache: Path) -> str:
    """`sha256_file(path)`, kept in the JSON file `cache` under the resolved path with the
    file's size, mtime and inode, and read from there while all three are unchanged.

    A delivered FASTQ is about 100 GB: hashing it whole takes minutes, every run. A file
    replaced by another (a new inode), rewritten (another mtime) or truncated (another size)
    is hashed again; so is one the cache does not know. The cache holds only file metadata
    and digests, written whole through a temp file and a rename.

    Its anchor comes from the filesystem's size, mtime and inode of the file, which a
    delivery copied over, re-downloaded or rewritten cannot leave all unchanged, because a
    new file takes a new inode and a write sets the mtime; only a deliberate reset of the
    mtime on an in-place rewrite of equal size defeats it, which no step of this lab does."""
    return _cached_digest(path, cache, "sha256", sha256_file)


def _cached_digest(
    path: Path, cache: Path, algorithm: str, compute: Callable[[Path], str]
) -> str:
    """The digest `compute` gives of `path`, kept as `algorithm` in `cache`: an entry whose
    size, mtime and inode still match keeps its digests, and gains one it lacks; any other
    entry is replaced."""
    stat = path.stat()
    key = str(path.resolve())
    known: dict[str, dict[str, object]] = (
        json.loads(cache.read_text()) if cache.is_file() else {}
    )
    entry: dict[str, object] = {
        "size": stat.st_size,
        "mtime_ns": stat.st_mtime_ns,
        "inode": stat.st_ino,
    }
    found = known.get(key)
    if found is not None and {k: found.get(k) for k in entry} == entry:
        if algorithm in found:
            return str(found[algorithm])
        entry = found
    digest = compute(path)
    known[key] = {**entry, algorithm: digest}
    cache.parent.mkdir(parents=True, exist_ok=True)
    tmp = cache.with_name(f".{cache.name}.{os.getpid()}")
    tmp.write_text(json.dumps(known, indent=1, sort_keys=True))
    tmp.replace(cache)
    return digest
