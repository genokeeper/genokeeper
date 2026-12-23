"""The calibration samples re-aligned from their CRAMs (HG003, both HG002 libraries): their
FASTQ were deleted after the first alignment, so the reads come back out of the old CRAM.

`cram_to_fastq` converts (`genokeeper.reads.to_fastq`, which a run's `--reads` shares)
against NCBI's unmasked FASTA, the only one an old CRAM decodes against: every
primary read, unmapped included and duplicates kept, as a gzipped pair. The pair is refused
unless its reads and bases (`fastq_counts`) equal the old CRAM's (`cram_counts`, `samtools
stats`), and `python -m genokeeper.calibrate.hg002 realign` refuses the new alignment unless
its `total_bases` equals the old CRAM's bases by the same count, never a record's stored
metrics (HG003's first record has none of its own).

`old_record` finds the CRAM a re-alignment may start from in its record, never in a typed
path; its anchor comes from the record's `cram` equalling `<work>/align/<key>/sample.cram`,
the one place the run's align step (`_aligned`, after its full platform gate) writes, which
a record naming another file cannot meet; so the read-name test the gate skips for the
re-aligned pair (`check_platform(names=False)`) was passed by these reads once. This module
imports `records` and `pipeline`, never the `hg002` CLI, which imports it.
"""

import json
import os
import shutil
from pathlib import Path

from genokeeper import reads
from genokeeper.calibrate import calibration_dir, hg003_dir, layout
from genokeeper.calibrate.records import (
    ALIGNED,
    Record,
    label,
    library_dir,
    need_space,
    on_this_reference,
    read_record,
    write_record,
)
from genokeeper.checksum import sha256_cached
from genokeeper.config import unmasked_fasta
from genokeeper.pipeline import GENOME_SAMPLE, IDENTITIES, RunRefused
from genokeeper.tools import require

# Free disk a re-alignment needs, times the old CRAM's size (`reads.SPACE`); `need_space`
# keeps its margin beyond.
REALIGN_SPACE = reads.SPACE[reads.CRAM]
_CRAM = f"{GENOME_SAMPLE}.cram"
_FASTQ = ("*.fq.gz", "*.fastq.gz")


def work_name(key: str) -> str:
    """The folder under the calibration folder that `align_sample` and `run_sample` write
    `key`'s steps in: HG002's `hg002-<key>`, HG003's `hg003`, HG004's `hg004-pcrfree`."""
    if key == "hg003":
        return "hg003"  # hg003_dir's
    return "hg004-pcrfree" if key == "hg004" else f"hg002-{key}"


def cram_counts(cram: Path, fasta: Path, *, threads: int) -> tuple[int, int]:
    """The primary reads and their bases in `cram` (`samtools stats` "raw total sequences"
    and "total length"), decoded against `fasta`; `RunRefused` when `fasta` is missing."""
    if not fasta.is_file():
        raise RunRefused(
            f"missing input: the FASTA {cram} decodes against, {fasta}; run"
            " scripts/bootstrap.sh"
        )
    return reads.counts(cram, fasta, threads=threads)


def fastq_counts(pair: tuple[Path, Path]) -> tuple[int, int]:
    """The reads and bases of both files of `pair`, summed (`reads.fastq_counts`)."""
    return reads.fastq_counts(pair)


def check_counts(expected: tuple[int, int], found: tuple[int, int], what: str) -> None:
    """`RunRefused` unless the FASTQ's reads and bases (`found`) are the CRAM's
    (`expected`)."""
    if found != expected:
        (r, b), (r0, b0) = found, expected
        raise RunRefused(
            f"{what}: the FASTQ holds {r} reads and {b} bases, the CRAM {r0} and {b0}"
        )


def cram_to_fastq(
    cram: Path, fasta: Path, out: tuple[Path, Path], *, threads: int
) -> tuple[Path, Path]:
    """Every primary read of `cram` (decoded against `fasta`), unmapped included and
    duplicates kept, as the gzipped pair `out`, mates in one order and named as in the CRAM
    (`reads.to_fastq`), beside `out` on the lab's disk. Raises `RunRefused` without
    `REALIGN_SPACE` times the CRAM's size free, `ToolFailed` when a stage fails,
    `ToolMissing` without samtools; a killed run's leftovers are removed first."""
    require("samtools")
    folder = out[0].parent
    folder.mkdir(parents=True, exist_ok=True)
    for pattern in (".collate-*", *(f".{o.name}.*" for o in out)):
        for old in folder.glob(pattern):
            shutil.rmtree(old) if old.is_dir() else old.unlink()
    need_space(
        folder, int(REALIGN_SPACE * cram.stat().st_size), f"re-aligning {cram.name}"
    )
    return reads.to_fastq(cram, fasta, out, threads=threads)


def hg003_pair(lab: Path) -> tuple[Path, Path]:
    """The two FASTQ names HG003's identities (`IDENTITIES`, which its first alignment
    wrote) hold in `layout(lab)["downsampled"]`, in name order, there: the names its
    re-aligned pair takes. `RunRefused` naming what was found for any other count."""
    folder = layout(lab)["downsampled"]
    identities = hg003_dir(lab) / IDENTITIES
    known = json.loads(identities.read_text()) if identities.is_file() else {}
    names = sorted(
        Path(p).name
        for p in known
        if Path(p).parent == folder.resolve() and any(Path(p).match(g) for g in _FASTQ)
    )
    if len(names) != 2:
        raise RunRefused(
            f"HG003's identities {identities} name {len(names)} FASTQ in {folder}"
            f" ({', '.join(names) or 'none'}), not the pair its first alignment read"
        )
    return folder / names[0], folder / names[1]


def old_record(lab: Path, key: str) -> Record:
    """The record a re-alignment of `key` (`pcrfree`, `pcr` or `hg003`) starts from: its
    `aligned.json` (3a's legacy shape included) whose `cram` is
    `<work>/align/<record key>/sample.cram`, `<work>` the folder `align_sample` writes in
    (`work_name`). A record on this reference is returned as it is. HG003 with no record
    (2b never wrote one) starts from its single `<hg003>/align/<key>/sample.cram`, whose
    record (`metrics` its bases from `cram_counts`, on the unmasked FASTA) is written
    first. `RunRefused` for anything else, naming what is missing or what was found."""
    work = calibration_dir(lab) / work_name(key)
    record = read_record(lab, key)
    if record is not None:
        if on_this_reference(lab, record):
            return record
        expected = work / "align" / record.key / _CRAM
        if Path(record.cram) != expected:
            raise RunRefused(
                f"{label(key)}'s record {library_dir(lab, key) / ALIGNED} names the CRAM"
                f" {record.cram}, not {expected}, where `align` writes it: nothing to"
                " re-align from"
            )
        if not expected.is_file():
            raise RunRefused(
                f"{label(key)}'s CRAM {expected} is gone: nothing to re-align"
            )
        return record
    if key != "hg003":
        raise RunRefused(
            f"{label(key)} has no record at {library_dir(lab, key) / ALIGNED}: nothing to"
            f" re-align from; run `python -m genokeeper.calibrate.hg002 fetch {key}`, then"
            f" `align {key}`"
        )
    # A killed align step leaves its staging folder hidden; only a renamed one is complete.
    crams = sorted(
        p
        for p in (work / "align").glob(f"*/{_CRAM}")
        if not p.parent.name.startswith(".")
    )
    if len(crams) != 1:
        found = (
            f"{len(crams)} CRAMs ({', '.join(map(str, crams))})" if crams else "no CRAM"
        )
        raise RunRefused(
            f"HG003 has no record and {found} under {work / 'align'}: one is needed to"
            " re-align from"
        )
    (cram,) = crams
    fasta = unmasked_fasta(lab)
    _, bases = cram_counts(cram, fasta, threads=os.cpu_count() or 4)
    record = Record(
        cram=str(cram),
        key=cram.parent.name,
        metrics={"total_bases": bases},
        gvcf=None,
        reference_sha256=sha256_cached(fasta, calibration_dir(lab) / IDENTITIES),
        accepted=True,
        snp_f1=None,
        replaced=None,
    )
    write_record(lab, key, record)
    return record
