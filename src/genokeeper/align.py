"""Stage 2a alignment: the platform gate on the delivered FASTQ, and bwa mem to a
coordinate-sorted, duplicate-marked CRAM on the GRCh38 no-alt FASTA.

The platform gate stops reads the T7 checkpoint was not trained on: a DNBSEQ-G400 run
(flowcell `V...`) or a DNBSEQ-T7+ run (flowcell `ML...`, base qualities binned to four
levels), and any read whose name is not in DNBSEQ's shape (flowcell, lane, column, row),
Illumina's among them: a HiSeq X instrument ID also starts with E. Its anchor comes from the
FASTQ itself, the flowcell ID the sequencer writes into every read name and the quality
characters of every base, which a mislabelled delivery or a file mix-up cannot move because
no one downstream of the instrument rewrites them. A sequence archive (SRA, ENA, DDBJ) puts
its run accession first and keeps the instrument's name as the second field; the gate reads
that one.
"""

import gzip
import os
import re
import secrets
import shlex
import shutil
import subprocess
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

from genokeeper.tools import ToolFailed, gated, require

# The original DNBSEQ-T7 names its flowcells E...: the platform the T7 checkpoint wants.
T7_FLOWCELL = "E"
# T7+ bins base qualities to four levels; an unbinned T7 run writes dozens.
MIN_QUALITY_LEVELS = 5
_FLOWCELL = re.compile(r"^@([A-Z]+)\d")
# A DNBSEQ read name: flowcell, then L<lane>C<column>R<row> and the read number.
_DNBSEQ = re.compile(r"^@([A-Z]+)\d+L\d+C\d+R\d+")
# Illumina's: instrument:run:flowcell:lane:tile:x:y, and an eighth field when it holds a UMI.
_ILLUMINA = re.compile(r"^@[^\s:]+(?::[^\s:]+){6,7}(?:\s|$)")
ILLUMINA = "Illumina"
_ARCHIVED = re.compile(r"^@[SED]RR\d+\.\d+\s+(?=[A-Z]+\d)")
_KNOWN = {"E": "DNBSEQ-T7", "V": "DNBSEQ-G400", "ML": "DNBSEQ-T7+"}


@dataclass(frozen=True)
class Platform:
    """What the FASTQ's first reads show: the flowcell's letter prefix and how many distinct
    base quality values occur."""

    flowcell_prefix: str
    quality_levels: int


class PlatformRefused(RuntimeError):
    """The FASTQ is not from the platform the T7 checkpoint was trained on."""


def _records(fastq: Path) -> Iterator[tuple[str, str]]:
    """(name line, quality line) of each record, gzipped or plain."""
    with fastq.open("rb") as raw:
        gzipped = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if gzipped else open
    with opener(fastq, "rt") as f:
        while name := f.readline():
            f.readline()
            f.readline()
            yield name.rstrip("\n"), f.readline().rstrip("\n")


def _refuse_non_fastq(fastq: Path) -> None:
    """Refuse (`PlatformRefused`), by its first bytes alone, a file that is not FASTQ,
    naming what it is: a BAM (BGZF whose decompressed data starts with `BAM\\1`), a CRAM
    (`CRAM`), a VCF, plain or gzipped (first line `##fileformat=VCF`), or anything whose
    first byte, after gzip, is not FASTQ's `@`. An empty file is left to the caller's
    no-reads refusal. The formats are named, never parsed."""
    with fastq.open("rb") as raw:
        head = raw.read(64)
    if head.startswith(b"\x1f\x8b"):
        try:
            with gzip.open(fastq, "rb") as f:
                head = f.read(64)
        except OSError, EOFError:
            head = b"\x00"  # unreadable as gzip, so not the FASTQ it claims to be
    if not head or head.startswith(b"@"):
        return
    if head.startswith(b"BAM\x01"):
        found = "a BAM file"
    elif head.startswith(b"CRAM"):
        found = "a CRAM file"
    elif head.startswith(b"##fileformat=VCF"):
        found = "a VCF file"
    else:
        found = "not FASTQ"
    raise PlatformRefused(
        f"{fastq}: {found}; genokeeper run takes paired FASTQ from a DNBSEQ-T7"
        " (BAM and CRAM: #73, VCF: #74, Illumina: #75)"
    )


def check_platform(
    fastq1: Path, *, reads: int = 100_000, names: bool = True
) -> Platform:
    """The platform of the first `reads` records of `fastq1`; raises `PlatformRefused` unless
    every read name is in DNBSEQ's shape (`_DNBSEQ`: flowcell, lane, column, row) with an E...
    flowcell, and the qualities take at least `MIN_QUALITY_LEVELS` values. A refusal names
    what the names were: another DNBSEQ flowcell, Illumina's shape, or the letters a name in
    neither shape starts with. Only aggregates leave this function.

    `names=False` skips the flowcell tests and reports the first alignment's `E`: a FASTQ
    written back from a calibration CRAM carries ENA's accession alone (bwa kept the
    name's first word), and its reads passed the full gate when that CRAM was aligned. The
    quality test runs as before."""
    _refuse_non_fastq(fastq1)
    flowcells: set[str] = set()  # the DNBSEQ names' flowcell prefixes
    others: set[str] = (
        set()
    )  # ILLUMINA, or the letters a name in neither shape starts with
    qualities: set[str] = set()
    seen = 0
    for name, quality in _records(fastq1):
        name = _ARCHIVED.sub("@", name, count=1)
        if match := _DNBSEQ.match(name):
            flowcells.add(match.group(1))
        elif _ILLUMINA.match(name):
            others.add(ILLUMINA)
        else:
            match = _FLOWCELL.match(name)
            others.add(match.group(1) if match else "?")
        qualities.update(quality)
        seen += 1
        if seen == reads:
            break
    if not seen:
        raise PlatformRefused(f"{fastq1}: no reads")
    if not names:
        flowcells, others = {T7_FLOWCELL}, set()
    if others and (flowcells or len(others) > 1):
        kinds = [f"DNBSEQ flowcell {p}" for p in sorted(flowcells)]
        kinds += [o if o == ILLUMINA else f"names starting {o}" for o in sorted(others)]
        raise PlatformRefused(
            f"{fastq1}: reads of {' and '.join(kinds)}; one run's FASTQ comes from one"
            " sequencer"
        )
    if others == {ILLUMINA}:
        raise PlatformRefused(
            f"{fastq1}: Illumina read names (instrument:run:flowcell:lane:tile:x:y);"
            f" genokeeper takes reads from the original DNBSEQ-T7 only, whose model and"
            f" calibration tables are its"
        )
    if others:
        raise PlatformRefused(
            f"{fastq1}: read names starting {others.pop()} are in neither DNBSEQ's shape"
            f" (flowcell, then L<lane>C<column>R<row>) nor Illumina's; genokeeper takes"
            f" reads from the original DNBSEQ-T7 only"
        )
    if len(flowcells) > 1:
        raise PlatformRefused(
            f"{fastq1}: reads from flowcells {' and '.join(sorted(flowcells))}; one run's"
            " FASTQ comes from one kind of flowcell"
        )
    prefix = flowcells.pop()
    if prefix != T7_FLOWCELL:
        kind = _KNOWN.get(prefix, "an unknown platform")
        raise PlatformRefused(
            f"{fastq1}: flowcell prefix {prefix} ({kind}); the T7 checkpoint is for the"
            f" original DNBSEQ-T7 ({T7_FLOWCELL}...)"
        )
    if len(qualities) < MIN_QUALITY_LEVELS:
        raise PlatformRefused(
            f"{fastq1}: {len(qualities)} base quality levels (binned, as DNBSEQ-T7+ writes"
            f" them); the T7 checkpoint was trained on unbinned qualities"
        )
    return Platform(flowcell_prefix=prefix, quality_levels=len(qualities))


def align(
    fastq1: Path, fastq2: Path, fasta: Path, out: Path, *, sample: str, threads: int
) -> Path:
    """`bwa mem | samtools fixmate -m | samtools sort | samtools markdup -O cram` into `out`,
    indexed, as one unit behind the core gate (`dna:align`). bwa finds its index beside
    `fasta` (`<fasta>.bwt` and the rest, as the bootstrap unpacks it).

    Every stage's exit status is checked: the first that failed raises `ToolFailed` with its
    stderr. The CRAM and its index are written under temp names and renamed only when every
    stage succeeded, so a failed or killed run leaves no `out`."""
    require("bwa", "samtools")
    work = out.parent / f".align-{secrets.token_hex(4)}"
    work.mkdir()
    tmp = out.with_name(f".{out.name}.{secrets.token_hex(4)}.cram")
    t = str(threads)
    group = f"@RG\\tID:{sample}\\tSM:{sample}\\tPL:DNBSEQ"
    stages = [
        # -K: a fixed batch size makes the output independent of the thread count.
        ["bwa", "mem", "-t", t, "-K", "100000000", "-Y", "-R", group, str(fasta)]
        + [str(fastq1), str(fastq2)],
        ["samtools", "fixmate", "-m", "-u", "-@", t, "-", "-"],
        ["samtools", "sort", "-u", "-@", t, "-T", str(work / "sort"), "-"],
        ["samtools", "markdup", "-@", t, "-T", str(work / "markdup")]
        + ["-O", "cram", "--reference", str(fasta), "-", str(tmp)],
        ["samtools", "index", "-@", t, str(tmp)],
    ]
    status = work / "status"
    pipe = " | ".join(
        f"{shlex.join(stage)} 2> {shlex.quote(str(work / f'err{i}'))}"
        for i, stage in enumerate(stages[:-1])
    )
    index = f"{shlex.join(stages[-1])} 2> {shlex.quote(str(work / 'err4'))}"
    script = (
        f'{pipe}\ns=("${{PIPESTATUS[@]}}")\n'
        f'if [ "${{s[*]}}" = "0 0 0 0" ]; then {index}; s+=($?); fi\n'
        f'echo "${{s[*]}}" > {shlex.quote(str(status))}\n'
    )
    try:
        ran = subprocess.run(
            gated("dna:align", ["bash", "-c", script]),
            check=False,  # each stage's status is read from the status file below
            stdin=subprocess.DEVNULL,
            capture_output=True,
            text=True,
            errors="replace",
        )
        codes = [int(c) for c in status.read_text().split()] if status.exists() else []
        if not codes:
            raise ToolFailed(ran.returncode, ["bash", "-c", script], None, ran.stderr)
        for i, code in enumerate(codes):
            if code:
                stderr = (work / f"err{i}").read_text(errors="replace")
                raise ToolFailed(code, stages[i], None, stderr)
        os.replace(f"{tmp}.crai", f"{out}.crai")
        os.replace(tmp, out)
    finally:
        tmp.unlink(missing_ok=True)
        Path(f"{tmp}.crai").unlink(missing_ok=True)
        shutil.rmtree(work, ignore_errors=True)
    return out
