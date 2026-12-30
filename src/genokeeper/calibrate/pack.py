"""The ready-made calibration tables, one archive a sequencer: `scripts/bootstrap.sh` checks it
against the sha256 in `resources/tables/release.pin`, which whoever replaces the release's file
cannot move, and `install` unpacks it. `build` prepares an archive and publishes nothing.

    python -m genokeeper.calibrate.pack install LAB SEQUENCER ARCHIVE
    python -m genokeeper.calibrate.pack build LAB SEQUENCER ARCHIVE     # prints its sha256
"""

import io
import json
import re
import shutil
import sys
import tarfile
import tempfile
from dataclasses import asdict, replace
from importlib import resources
from pathlib import Path

from genokeeper import calibrate, containers
from genokeeper.align import DNBSEQ, ILLUMINA
from genokeeper.calibrate import BENCH_BED, stage3, tables
from genokeeper.calibrate.hg002_cells import PARTS, REGIONS
from genokeeper.calibrate.records import (
    ALIGNED,
    NOT_SHIPPED,
    RECORDED,
    library_dir,
    read_record,
)
from genokeeper.calibrate.table import CELLS, MANIFEST
from genokeeper.checksum import sha256_file
from genokeeper.typing_files import typing_files

NOTICE = "ready-tables-NOTICE.txt"
SHIPPED = tuple(name for name in tables.TABLES if name not in tables.SHARED)
# Every file a table's folder may hold in a pack.
_COMMON = {tables.VERSIONS, tables.BASES, tables.REPORT}
_OWN = {
    "small_variants": {CELLS, MANIFEST},
    "hg002_cells": {f"{p}/{n}" for p in PARTS for n in (CELLS, MANIFEST, REGIONS)},
    "foundation": {"report.json"},
}
FILES = {name: _COMMON | _OWN.get(name, {"table.json"}) for name in SHIPPED}

# An absolute path of any machine, not an address or an image's name.
_PATH = re.compile(rb"(?<![\w./>])/[\w.-]+/|/(root|home|Users)/")


def _records(lab: Path) -> list[Path]:
    return [library_dir(lab, key) / ALIGNED for key in RECORDED]


def _contents(lab: Path) -> list[Path]:
    """What a pack holds: the tables' folders, the libraries' records and the notice; in
    DNBSEQ's alone, what serves both sequencers: two benchmark BEDs and the ancestry file."""
    found = [tables.folder(lab, name) for name in SHIPPED] + _records(lab)
    found.append(calibrate.calibration_dir(lab) / NOTICE)
    if calibrate.platform == DNBSEQ:
        found.append(calibrate.layout(lab)["truth"] / BENCH_BED)
        found += [stage3.hg002_truth(lab)[1], typing_files(lab).reference_p()]
    return found


def _sums(lab: Path, path: Path) -> dict[str, str]:
    """Each file of `path` (a folder or a file) but hidden ones, by its path in `lab`."""
    files = path.rglob("*") if path.is_dir() else [path]
    return {
        p.relative_to(lab).as_posix(): sha256_file(p)
        for p in sorted(files)
        if p.is_file() and p.name[0] != "."
    }


def _users(lab: Path, path: Path, ours: set[tuple[str, str]]) -> bool:
    """Whether `path` holds anything but `ours`. A link is the user's, one to nothing too: its
    disk may not be connected."""
    gone = (p for p in path.parents if not p.exists())
    links = any(p.is_symlink() for p in (path, *path.rglob("*"), *gone))
    return links or not _sums(lab, path).items() <= ours


def _reference_stays(lab: Path, own: bool) -> bool:
    """Whether the ancestry file there is a link, or one a `slice3f` of the user's may name,
    this sequencer's (`own`) or the other's. Else DNBSEQ's archive replaces it."""
    reference = typing_files(lab).reference_p()
    if calibrate.platform == ILLUMINA:
        with calibrate.using(DNBSEQ):
            return reference.exists() and not tables.is_ready(lab, reference)
    with calibrate.using(ILLUMINA):
        ready = {*tables.ready_files(lab).items()}
        own |= _users(lab, tables.folder(lab, "slice3f"), ready)
    return reference.is_symlink() or (own and reference.exists())


def _write_list(lab: Path, archive: str, files: dict[str, str]) -> None:
    tmp = lab / "calibration" / ".ready.json"
    tmp.write_text(json.dumps({"archive": archive, "files": files}, indent=1))
    tmp.replace(tables.ready_list(lab))


def install(lab: Path, archive: Path) -> None:
    """Unpack `archive` into `lab` over what an earlier pack wrote and nothing else: a table or
    record that is not byte for byte a pack's is the user's, and stays."""
    with tempfile.TemporaryDirectory(dir=lab / "calibration", prefix=".ready-") as tmp:
        new = Path(tmp)
        with tarfile.open(archive) as tar:
            tar.extractall(new, filter="data")
        sources = {path: new / path.relative_to(lab) for path in _contents(lab)}
        ours = tables.ready_files(lab).items() | _sums(new, new).items()
        kept = {path for path in sources if _users(lab, path, ours)}
        slice3f = tables.folder(lab, "slice3f")
        if kept & {*_records(lab)}:  # these name the alignments by their keys
            kept |= {*_records(lab), tables.folder(lab, "foundation"), slice3f}
            if containers.AMD64:
                kept.add(tables.folder(lab, "hg002_cells"))
        reference = typing_files(lab).reference_p()
        kept.discard(reference)
        if _reference_stays(lab, slice3f in kept):
            kept |= {reference, slice3f}
        free = {p: s for p, s in sources.items() if p not in kept and s.exists()}
        placed: dict[str, str] = {}
        for path, source in free.items():
            shutil.rmtree(path) if path.is_dir() else path.unlink(missing_ok=True)
            placed |= _sums(new, source)
        # Listed before they are there: cut short here, the next install knows them for ours.
        _write_list(lab, "", placed)
        for path, source in free.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(source, path)
    _write_list(lab, sha256_file(archive), placed)
    print(f"ready-made {calibrate.platform} tables -> {calibrate.calibration_dir(lab)}")
    if left := [name for name in SHIPPED if tables.folder(lab, name) in kept]:
        print(f"left out, for tables or alignments of your own: {', '.join(left)}")


def _write_bare(lab: Path, new: Path) -> None:
    """In `new`: records without this machine's paths, stage 3 without HG002's haplogroup."""
    for key, path in zip(RECORDED, _records(new), strict=True):
        record = read_record(lab, key)
        assert record is not None
        # A table's versions read the call step's key from the gVCF's folder.
        called = record.gvcf and Path(record.gvcf).parent.name
        gvcf = called and f"{NOT_SHIPPED}/{called}/sample.g.vcf.gz"
        bare = replace(record, cram=NOT_SHIPPED, gvcf=gvcf, replaced=None)
        path.write_text(json.dumps(asdict(bare)))
    folder = tables.folder(new, "stage3")
    table = stage3.read_table(folder)
    for library, measured in table.measured.items():
        if library != stage3.RULES:
            measured["yleaf"]["haplogroup"] = NOT_SHIPPED
    stage3.write_table(folder, table)
    (folder / tables.REPORT).write_text(stage3.report(table) + "\n")


def build(lab: Path, archive: Path) -> None:
    """Write the pack of `lab`'s tables; `ValueError` for a table not made on Linux x86_64, a
    file that is a link or not in `FILES`, or one that names a folder of a machine."""
    for name in SHIPPED:
        versions = tables.folder(lab, name) / tables.VERSIONS
        if tables.MACHINE not in json.loads(versions.read_text()):
            raise ValueError(f"{name} was not measured on Linux x86_64")
    tops = _contents(lab)
    every = (p for top in tops for p in (top, *top.rglob("*")))
    found = [p for p in every if p.is_symlink() or not p.is_dir()]
    known = {*tops, *(tables.folder(lab, n) / f for n in SHIPPED for f in FILES[n])}
    if odd := [p for p in found if p.is_symlink() or p not in known]:
        raise ValueError(f"links, or files no pack holds: {', '.join(map(str, odd))}")
    with tempfile.TemporaryDirectory() as tmp:
        new = Path(tmp)
        notice = resources.files("genokeeper") / "resources" / "tables" / NOTICE
        for path in found:
            target = new / path.relative_to(lab)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes((notice if path.name == NOTICE else path).read_bytes())
        _write_bare(lab, new)
        with tarfile.open(archive, "w:gz") as tar:
            for name in _sums(new, new):
                data = (new / name).read_bytes()
                if _PATH.search(data):
                    raise ValueError(f"{name} names a folder of its maker's machine")
                info = tarfile.TarInfo(name)  # and no user's name
                info.size = len(data)
                tar.addfile(info, io.BytesIO(data))
    print(sha256_file(archive))


if __name__ == "__main__":
    command, lab, sequencer, archive = sys.argv[1:]
    with calibrate.using(sequencer):
        {"install": install, "build": build}[command](Path(lab), Path(archive))
