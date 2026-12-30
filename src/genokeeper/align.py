"""Stage 2a alignment: the platform gate on the delivered FASTQ, and bwa mem to a
coordinate-sorted, duplicate-marked CRAM on the GRCh38 no-alt FASTA.

The platform gate stops reads the T7 checkpoint was not trained on: a DNBSEQ-G400 run
(flowcell `V...`) or a DNBSEQ-T7+ run (flowcell `ML...`, base qualities binned to four
levels), and any read whose name is not in DNBSEQ's shape (flowcell, lane, column, row).
Illumina's reads are told by their own names (a HiSeq X instrument ID also starts with E) and
refused too, except where the caller takes them (`wanted`). Its anchor comes from the
FASTQ itself, the flowcell ID the sequencer writes into every read name and the quality
characters of every base, which a mislabelled delivery or a file mix-up cannot move because
no one downstream of the instrument rewrites them. A sequence archive (SRA, ENA, DDBJ) puts
its run accession first and keeps the instrument's name as the second field; the gate reads
that one. A BAM or CRAM keeps both in its records, and `genokeeper.reads` passes its first
reads through the same test (`judge_platform`).
"""

import gzip
import os
import re
import secrets
import shlex
import shutil
import signal
import subprocess
import sys
from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from pathlib import Path

from genokeeper.textfile import DAMAGED
from genokeeper.tools import ToolFailed, as_argument, gated, require

# The original DNBSEQ-T7 names its flowcells E...: the platform the T7 checkpoint wants.
T7_FLOWCELL = "E"
# T7+ bins base qualities to four levels; an unbinned T7 run writes dozens.
MIN_QUALITY_LEVELS = 5
_FLOWCELL = re.compile(r"^@([A-Z]+)\d")
# A DNBSEQ read name: flowcell, then L<lane>C<column>R<row> and the read number.
_DNBSEQ = re.compile(r"^@([A-Z]+)\d+L\d+C\d+R\d+")
# Illumina's: instrument:run:flowcell:lane:tile:x:y, and an eighth field when it holds a UMI.
_ILLUMINA = re.compile(r"^@([^\s:]+)(?::[^\s:]+){6,7}(?:\s|$)")
# The whole instrument IDs Illumina's machines write: other makers' reads (Element's AVITI,
# AV...) have names of the same shape, and a T7 flowcell's ID starts as a HiSeq X's does. The
# lengths of C, D, E, J, K, M, MN, NB and NS are 10x Genomics' (supernova, tenkit's
# illumina_instrument.py); the others' are from read names seen, with no published list.
_ILLUMINA_ID = re.compile(
    r"HWI-[A-Z]{1,3}\d{3,7}|HWUSI-[A-Z]+\d+[A-Z]?|SN\d{3,7}|FS\d{8}|(?:NB|NDX|NS)\d{6}"
    r"|(?:A|C|D|(?:ST-)?E|J|K|LH|M|MN|SH|VH|VL)\d{5}"
)
_ARCHIVED = re.compile(r"^@[SED]RR\d+\.\d+\s+(?=[A-Z]+\d|[^\s:]+(?::[^\s:]+){6})")
DNBSEQ = "dnbseq"
ILLUMINA = "illumina"
# The machines behind the letters an Illumina instrument ID starts with.
_INSTRUMENTS = {
    "A": "a NovaSeq",
    "LH": "a NovaSeq X",
    "NB": "a NextSeq",
    "VH": "a NextSeq",
    "E": "a HiSeq X",
}
# The machine each platform's calibration libraries were sequenced on.
MEASURED_ON = {DNBSEQ: "DNBSEQ-T7", ILLUMINA: "Illumina NovaSeq 6000"}
_KNOWN = {"E": "DNBSEQ-T7", "V": "DNBSEQ-G400", "ML": "DNBSEQ-T7+"}


# The memory of an alignment beside what the sort is given, measured on 85 billion bases
# (BR-096): 8.5 GiB at the most in a whole one with 8 threads, most of it bwa's index, and
# about 72 MiB for each thread of bwa's. Some 2 GiB more is left for the system and the page cache.
BESIDE_SORT = 10 * 2**30
BWA_THREAD = 72 * 2**20
# For all threads together: with less, the sort of one genome is hundreds of files.
SORT_LEAST = 2**30
SORT_THREAD = 768 * 2**20  # samtools' own default, never passed

_CGROUP = Path("/sys/fs/cgroup")


@dataclass(frozen=True)
class Platform:
    """What the FASTQ's first reads show: the letters the flowcell's ID starts with (an
    Illumina read's instrument ID), how many distinct base quality values occur, and whose
    reads they are (`DNBSEQ` or `ILLUMINA`)."""

    flowcell_prefix: str
    quality_levels: int
    kind: str = DNBSEQ


class PlatformRefused(RuntimeError):
    """The FASTQ is not from the platform the T7 checkpoint was trained on."""


def _damaged(path: Path, error: BaseException) -> PlatformRefused:
    return PlatformRefused(
        f"{path}: a damaged or incomplete gzip file ({' '.join(str(error).split())});"
        " copy or download it again"
    )


def _records(fastq: Path) -> Iterator[tuple[str, str]]:
    """(name line, quality line) of each record, gzipped or plain; `PlatformRefused` when
    the gzip stream is cut short or corrupted where it is read."""
    with fastq.open("rb") as raw:
        gzipped = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if gzipped else open
    try:
        with opener(fastq, "rt") as f:
            while name := f.readline():
                f.readline()
                f.readline()
                yield name.rstrip("\n"), f.readline().rstrip("\n")
    except DAMAGED as e:
        raise _damaged(fastq, e) from e


def head(path: Path) -> bytes:
    """The first 64 bytes of `path`, after gzip when it is gzipped (BGZF, a BAM's
    container, is); `PlatformRefused` when that gzip is cut short or corrupted."""
    with path.open("rb") as raw:
        start = raw.read(64)
    if not start.startswith(b"\x1f\x8b"):
        return start
    try:
        with gzip.open(path, "rb") as f:
            return f.read(64)
    except DAMAGED as e:
        raise _damaged(path, e) from e


# A VCF's first bytes, plain or after gzip, and where a refusal of one sends it.
VCF_START = b"##fileformat=VCF"
VCF_FLAG = "pass a GRCh38 gVCF from DeepVariant or DRAGEN to genokeeper run as --gvcf"


def refuse_non_fastq(fastq: Path) -> None:
    """Refuse (`PlatformRefused`), by its first bytes alone, a file that is not FASTQ,
    naming what it is: a BAM (BGZF whose decompressed data starts with `BAM\\1`) or a CRAM
    (`CRAM`) or a VCF, plain or gzipped (first line `##fileformat=VCF`), each with the
    flag that takes it, or anything whose first byte, after gzip, is not FASTQ's `@`. An
    empty file is left to the caller's no-reads refusal. The formats are named, never
    parsed."""
    start = head(fastq)
    if not start or start.startswith(b"@"):
        return
    if start.startswith(b"BAM\x01"):
        raise PlatformRefused(
            f"{fastq}: a BAM file, not FASTQ; pass it to genokeeper run as --reads"
        )
    if start.startswith(b"CRAM"):
        raise PlatformRefused(
            f"{fastq}: a CRAM file, not FASTQ; pass it to genokeeper run as --reads,"
            " with the FASTA it was compressed against as --reference"
        )
    if start.startswith(VCF_START):
        raise PlatformRefused(f"{fastq}: a VCF file, not FASTQ; {VCF_FLAG}")
    raise PlatformRefused(
        f"{fastq}: not FASTQ; genokeeper run takes paired FASTQ, or a BAM or CRAM as"
        " --reads, from a DNBSEQ-T7 or an Illumina sequencer"
    )


def check_platform(
    fastq1: Path,
    *,
    reads: int = 100_000,
    names: bool = True,
    wanted: str | None = DNBSEQ,
) -> Platform:
    """The platform of the first `reads` records of `fastq1`; raises `PlatformRefused` unless
    every read name is in DNBSEQ's shape (`_DNBSEQ`: flowcell, lane, column, row) with an E...
    flowcell, and the qualities take at least `MIN_QUALITY_LEVELS` values. A refusal names
    what the names were: another DNBSEQ flowcell, Illumina's shape, or the letters a name in
    neither shape starts with. Only aggregates leave this function.

    `wanted=ILLUMINA`, for a calibration library alone, takes Illumina's names and no
    others; `wanted=None`, for a run once Illumina's bounds are measured, takes either
    sequencer's. Illumina's qualities are not tested, since binning is normal there.

    `names=False` skips the flowcell tests and reports the first alignment's `E`: a FASTQ
    written back from a calibration CRAM carries ENA's accession alone (bwa kept the
    name's first word), and its reads passed the full gate when that CRAM was aligned. The
    quality test runs as before."""
    refuse_non_fastq(fastq1)
    return judge_platform(
        _records(fastq1), fastq1, reads=reads, names=names, wanted=wanted
    )


def _letters(instrument: str) -> str:
    return re.split(r"[^A-Z]", instrument, maxsplit=1)[0]


def judge_platform(
    records: Iterable[tuple[str, str]],
    fastq1: Path,
    *,
    reads: int = 100_000,
    names: bool = True,
    wanted: str | None = DNBSEQ,
) -> Platform:
    """`check_platform`'s test on the first `reads` of `records`, each a FASTQ name line
    (with its `@`) and a quality line; `fastq1` is the file a refusal names."""
    flowcells: set[str] = set()  # the DNBSEQ names' flowcell prefixes
    instruments: set[str] = set()  # the Illumina names' instrument IDs
    strangers: set[str] = set()  # the IDs of that shape that no Illumina machine writes
    others: set[str] = set()  # the letters a name in neither shape starts with
    qualities: set[str] = set()
    seen = 0
    for name, quality in records:
        name = _ARCHIVED.sub("@", name, count=1)
        if match := _DNBSEQ.match(name):
            flowcells.add(match.group(1))
        elif match := _ILLUMINA.match(name):
            illumina = _ILLUMINA_ID.fullmatch(match.group(1))
            (instruments if illumina else strangers).add(match.group(1))
        else:
            match = _FLOWCELL.match(name)
            others.add(match.group(1) if match else "?")
        qualities.update(quality)
        seen += 1
        if seen == reads:
            break
    if not seen:
        raise PlatformRefused(f"{fastq1}: no reads")
    if wanted == ILLUMINA:
        if flowcells or strangers or others or not instruments:
            raise PlatformRefused(f"{fastq1}: not Illumina reads by their names")
        return Platform(_letters(min(instruments)), len(qualities), ILLUMINA)
    if not names:
        flowcells = {T7_FLOWCELL}
        instruments, strangers, others = set(), set(), set()
    kinds_seen = bool(flowcells) + bool(instruments) + bool(strangers) + len(others)
    if kinds_seen > 1:
        kinds = [f"DNBSEQ flowcell {p}" for p in sorted(flowcells)]
        kinds += ["Illumina"] if instruments else []
        kinds += [f"instrument {s}" for s in sorted(strangers)]
        kinds += [f"names starting {o}" for o in sorted(others)]
        raise PlatformRefused(
            f"{fastq1}: reads of {' and '.join(kinds)}; one run's FASTQ comes from one"
            " sequencer"
        )
    if strangers:
        name = min(strangers)
        maker = " (an Element AVITI)" if re.match(r"AV\d", name) else ""
        raise PlatformRefused(
            f"{fastq1}: instrument {name}{maker} is no Illumina machine genokeeper knows by"
            " its read names; reads of other sequencers are not supported"
        )
    if instruments and wanted is None:
        return Platform(_letters(min(instruments)), len(qualities), ILLUMINA)
    if instruments:
        machine = _INSTRUMENTS.get(_letters(min(instruments)))
        named = ", ".join([min(instruments), *([machine] if machine else [])])
        raise PlatformRefused(
            f"{fastq1}: Illumina reads (instrument {named}): not supported yet, see #75"
        )
    if others:
        raise PlatformRefused(
            f"{fastq1}: read names starting {others.pop()} are in neither DNBSEQ's shape"
            f" (flowcell, then L<lane>C<column>R<row>) nor Illumina's; genokeeper takes"
            f" reads from the original DNBSEQ-T7 or an Illumina sequencer only"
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


class AlignmentStopped(RuntimeError):
    """The alignment does not fit the memory there is, one of its stages was killed, or the
    pair's files hold different numbers of reads."""


# What bwa (0.7.19, the bootstrap's) says on stderr when one file of the pair ends before the
# other; it then drops the longer one's rest and exits 0. A test holds the words to the bwa here.
_FEWER = re.compile(r"the (1st|2nd) file has fewer sequences")


def machine_memory() -> int:
    """The bytes of memory this machine has."""
    return os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")


def memory_limit(own: Path = Path("/proc/self/cgroup"), root: Path = _CGROUP) -> int:
    """The bytes of memory this process may use: the machine's, or on Linux the lowest limit
    (cgroup v2 `memory.max`) of the unit it runs in and of those above it, as systemd, a
    container or a batch system sets one. On a Mac the machine's, Docker's share included:
    macOS takes back what Docker's machine leaves idle, and swaps before it kills."""
    limits = [machine_memory()]
    if own.is_file():
        for line in own.read_text().splitlines():
            if line.startswith("0::"):
                unit = root / line.removeprefix("0::").strip("/")
                for folder in (unit, *unit.parents):
                    limit = folder / "memory.max"
                    if limit.is_file():
                        value = limit.read_text().strip()
                        limits += [int(value)] if value.isdigit() else []
    return min(limits)


def sort_memory(memory: int, threads: int) -> int:
    """`samtools sort -m` in MiB: what `memory` bytes leave beside the rest of the alignment,
    shared among `threads`, at most samtools' own default. Raises `AlignmentStopped` when
    too little is left."""
    beside = BESIDE_SORT + threads * BWA_THREAD
    if memory < beside + SORT_LEAST:
        raise AlignmentStopped(
            f"the alignment needs about {(beside + SORT_LEAST) / 2**30:.1f} GiB of memory with"
            f" {threads} threads, and there are {memory / 2**30:.1f} GiB to use"
        )
    return min(SORT_THREAD, (memory - beside) // threads) // 2**20


def _way_out(memory: int, threads: int) -> str:
    """What to do after a kill. Fewer threads are named only from the count that asks for
    2 GiB less: below samtools' own 768 MiB the sort takes over what a thread gives up."""

    def asked(n: int) -> int:
        return n * (sort_memory(memory, n) * 2**20 + BWA_THREAD)

    out = "Free memory or raise its limit, then run it again"
    for n in range(threads - 1, 0, -1):
        if (less := asked(threads) - asked(n)) >= 2 * 2**30:
            less_gib = f"{less / 2**30:.1f} GiB"
            return f"{out}; --threads {n} needs about {less_gib} less and takes longer"
    return out


def read_group(sample: str, platform: str) -> str:
    """The `@RG` line as `bwa mem -R` takes it."""
    return f"@RG\\tID:{sample}\\tSM:{sample}\\tPL:{platform.upper()}"


def align(
    fastq1: Path,
    fastq2: Path,
    fasta: Path,
    out: Path,
    *,
    sample: str,
    threads: int,
    platform: str = DNBSEQ,
) -> Path:
    """`bwa mem | samtools fixmate -m | samtools sort | samtools markdup -O cram` into `out`,
    indexed, as one unit behind the core gate (`dna:align`). bwa finds its index beside
    `fasta` (`<fasta>.bwt` and the rest, as the bootstrap unpacks it).

    The sort's memory follows from what there is (`sort_memory`), and is printed once with
    the threads; the output does not depend on either.

    Every stage's exit status is checked: one that was killed raises `AlignmentStopped`, else
    the first that failed raises `ToolFailed` with its stderr. A pair whose files hold different
    numbers of reads raises `AlignmentStopped` too. The CRAM and its index are
    written under temp names and renamed only when every stage succeeded, so a failed or
    killed run leaves no `out`."""
    require("bwa", "samtools")
    memory, threads = memory_limit(), max(threads, 1)
    share = sort_memory(memory, threads)
    print(
        f"genokeeper: aligning with {threads} thread{'s' if threads > 1 else ''}; samtools"
        f" sort gets {share} MiB for each, with {memory / 2**30:.1f} GiB of memory to use",
        file=sys.stderr,
        flush=True,
    )
    work = out.parent / f".align-{secrets.token_hex(4)}"
    work.mkdir()
    tmp = out.with_name(f".{out.name}.{secrets.token_hex(4)}.cram")
    t = str(threads)
    group = read_group(sample, platform)
    stages = [
        # -K: a fixed batch size makes the output independent of the thread count.
        ["bwa", "mem", "-t", t, "-K", "100000000", "-Y", "-R", group, str(fasta)]
        + [as_argument(fastq1), as_argument(fastq2)],
        ["samtools", "fixmate", "-m", "-u", "-@", t, "-", "-"],
        ["samtools", "sort", "-u", "-@", t, "-m", f"{share}M"]
        + ["-T", str(work / "sort"), "-"],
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
        # Before the others: they end because the killed one no longer reads or writes.
        if 128 + signal.SIGKILL in codes:
            stage = stages[codes.index(128 + signal.SIGKILL)]
            raise AlignmentStopped(
                f"the alignment was stopped: {' '.join(stage[:2])} was killed, most often"
                f" because the memory ran out ({memory / 2**30:.1f} GiB to use, threads:"
                f" {threads}). {_way_out(memory, threads)}"
            )
        for i, code in enumerate(codes):
            if code:
                stderr = (work / f"err{i}").read_text(errors="replace")
                raise ToolFailed(code, stages[i], None, stderr)
        if short := _FEWER.search((work / "err0").read_text(errors="replace")):
            fewer, more = (fastq1, fastq2) if short[1] == "1st" else (fastq2, fastq1)
            raise AlignmentStopped(
                f"{fewer} holds fewer reads than {more}, so the reads left over have no mate and"
                " the alignment is not kept. A lane or the end of a download may be missing from"
                " one file: compare both with the delivery, then run again"
            )
        os.replace(f"{tmp}.crai", f"{out}.crai")
        os.replace(tmp, out)
    finally:
        tmp.unlink(missing_ok=True)
        Path(f"{tmp}.crai").unlink(missing_ok=True)
        shutil.rmtree(work, ignore_errors=True)
    return out
