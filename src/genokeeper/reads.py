"""The reads of a BAM or CRAM written back as the gzipped FASTQ pair they came from, so a
delivery without FASTQ runs through the same alignment, calls and calibration tables as one
with it. The run (`pipeline.reads_step`) and the calibration's re-alignment
(`calibrate.realign`) both convert through `to_fastq` and count through `counts` and
`fastq_counts`.

Which records become reads: every primary record, once. A secondary or supplementary record
is another alignment of a read its primary record already gives whole. Duplicates and reads
that failed the provider's QC were in the FASTQ and stay; the run marks duplicates itself.
Unmapped reads stay. A read without its mate in the file, and a single-end read, are written
to neither file: the pair then holds fewer reads than the file, which the caller refuses on.
Qualities kept in `OQ` (the sequencer's, where a pipeline recalibrated them) are the ones
written.

`check_reads` refuses, in seconds and before the hours of conversion, what the run cannot
take. Its anchors come from the file itself: its first bytes, its header's `@RG SM` and
`@SQ M5`, and the names, flags, CIGARs and qualities of its first records, the same names
and qualities the platform gate reads from a FASTQ. `@RG PL` is never read: DNBSEQ data is
often labelled ILLUMINA so that other tools accept it, and the read name says which
sequencer wrote the read whatever the label says. What these checks cannot see: pairs a
provider removed whole, a hard clip or an unpaired read past the first records (the counts
catch the second), and recalibrated qualities whose header does not name the step.
"""

import os
import re
import secrets
import shlex
import shutil
import subprocess
import tempfile
from collections.abc import Iterator
from contextlib import contextmanager
from pathlib import Path

from genokeeper.align import (
    DNBSEQ,
    VCF_FLAG,
    VCF_START,
    Platform,
    PlatformRefused,
    head,
    judge_platform,
)
from genokeeper.tools import ToolFailed, as_argument, gated, require, run_tool

BAM, CRAM = "BAM", "CRAM"
# The records `check_reads` looks at: as many reads as the platform gate takes from a FASTQ.
SAMPLE = 100_000
# Free disk a conversion and the alignment after it need, times the file's size. A CRAM's
# was measured on the calibration libraries: collate's level-1 temporaries (about 1.6x) and
# the gzipped pair (about 2x) exist together, and the alignment holds the pair and the new
# CRAM (about 3x). A BAM's is derived from it, a BAM being about 1.4x its CRAM; it has not
# been measured on a delivered BAM.
SPACE = {CRAM: 3.6, BAM: 2.6}
# Base quality recalibration as a header's program records (`@PG`) name it: GATK's ApplyBQSR
# and BaseRecalibrator, GATK 3's `PrintReads -BQSR`, and pipelines that take it as an option
# (`--run-bqsr`). `_names_recalibration` says where in a record it is looked for.
_RECALIBRATED = re.compile(r"bqsr|baserecalibrator", re.IGNORECASE)
_WORD = re.compile(r"[A-Za-z]+")
_SECONDARY_OR_SUPPLEMENTARY = 0x900
_PAIRED = 0x1


class ReadsRefused(RuntimeError):
    """The BAM or CRAM is not one whole paired DNBSEQ-T7 run that can be read back."""


def file_kind(path: Path) -> str | None:
    """`BAM` or `CRAM` by the file's first bytes, never its name; None for anything else.
    `PlatformRefused` when its first block is cut short or corrupted."""
    start = head(path)
    if start.startswith(b"BAM\x01"):
        return BAM
    return CRAM if start.startswith(b"CRAM") else None


def _reference(fasta: Path | None) -> list[str]:
    return [] if fasta is None else ["--reference", str(fasta)]


def _last_line(failed: ToolFailed) -> str:
    """The last line the tool wrote to stderr, where samtools says what went wrong."""
    lines = (failed.stderr or "").strip().splitlines()
    return lines[-1].strip() if lines else f"exit status {failed.returncode}"


def _names_recalibration(tags: dict[str, str]) -> bool:
    """Whether a `@PG` record names base quality recalibration: in the program's name (`ID`,
    `PN`), or in its command line (`CL`) as an option's name (`--run-bqsr`, `-BQSR`,
    `BQSR=table`) or a word of letters alone (`ApplyBQSR`). Of a `KEY=value` token the key
    alone is read, whatever the value. Any other token that starts with no dash and holds a
    character that is not a letter (a path, a file name, a list) is not read.
    An option's value of letters alone is read as a word (`-T nobqsr` names it), and what an
    option is set to is not, so one that turns the step off is taken as naming it. BR-069
    lists what this refuses wrongly and what it misses."""
    if _RECALIBRATED.search(f"{tags.get('ID', '')} {tags.get('PN', '')}"):
        return True
    for token in tags.get("CL", "").split():
        if token.startswith("-") or "=" in token:
            name = token.lstrip("-").split("=", 1)[0]
        elif _WORD.fullmatch(token):
            name = token
        else:
            continue
        if "/" not in name and _RECALIBRATED.search(name):
            return True
    return False


def _header(path: Path) -> tuple[set[str], dict[str, str | None], str | None]:
    """From the header (`samtools view -H`, which needs no reference; `--no-PG` keeps out
    the line samtools would add for this very command, which holds the file's path): the
    samples its read groups name, each contig's `M5`, and the first `@PG` ID whose
    program recalibrates base qualities (`_RECALIBRATED`)."""
    samples: set[str] = set()
    contigs: dict[str, str | None] = {}
    recalibrated: str | None = None
    listed = run_tool(["samtools", "view", "-H", "--no-PG", as_argument(path)])
    for line in listed.splitlines():
        kind, *fields = line.split("\t")
        tags = dict(f.split(":", 1) for f in fields if ":" in f)
        if kind == "@RG" and "SM" in tags:
            samples.add(tags["SM"])
        elif kind == "@SQ" and "SN" in tags:
            contigs[tags["SN"]] = tags.get("M5")
        elif kind == "@PG" and recalibrated is None and _names_recalibration(tags):
            recalibrated = tags.get("ID", "@PG")
    return samples, contigs, recalibrated


def _check_reference(cram: Path, contigs: dict[str, str | None], fasta: Path) -> None:
    """Refuse (`ReadsRefused`) unless every contig of the CRAM's header has an `M5` and
    `fasta` holds a sequence of that name with that MD5 (`samtools dict`). Its anchor comes
    from the header's `M5`, written when the CRAM was compressed, which a FASTA of another
    build or another naming cannot meet because the MD5 is of the sequence itself.

    This reads the FASTA's sequences; samtools decoding a CRAM reads its index. Only with an
    index of these same bytes (`indexed`) does passing here mean every contig is taken from
    this FASTA."""
    if not fasta.is_file():
        raise ReadsRefused(f"missing input: the reference FASTA {fasta}")
    try:
        listed = run_tool(gated("dna:qc", ["samtools", "dict", as_argument(fasta)]))
    except ToolFailed as e:
        raise ReadsRefused(
            f"{fasta}: not a FASTA samtools reads: {_last_line(e)}"
        ) from e
    ours: dict[str, str] = {}
    for line in listed.splitlines():
        kind, *fields = line.split("\t")
        tags = dict(f.split(":", 1) for f in fields if ":" in f)
        if kind == "@SQ":
            ours[tags["SN"]] = tags["M5"]
    for name, md5 in contigs.items():
        if md5 is None:
            raise ReadsRefused(
                f"{cram}: its header gives {name} no M5, so the reference cannot be"
                " checked against it"
            )
        if name not in ours:
            raise ReadsRefused(
                f"{fasta} has no sequence {name}, which {cram} was compressed against;"
                " give the FASTA its provider aligned to as --reference"
            )
        if ours[name] != md5:
            raise ReadsRefused(
                f"{fasta}: {name} is not the sequence {cram} was compressed against (MD5"
                f" {ours[name]}, the CRAM's header says {md5}); give the FASTA its"
                " provider aligned to as --reference"
            )


@contextmanager
def indexed(fasta: Path | None) -> Iterator[Path | None]:
    """`fasta` under a name of its own in a temporary folder, with an index (`samtools
    faidx`) made there from its bytes: what the run's check and conversion give samtools as
    a CRAM's reference (the calibration's re-alignment gives it the lab's FASTA as it is).
    None passes through, for a BAM.

    samtools finds a contig through the `.fai` beside the FASTA it is given, and one it
    does not find there it looks for by MD5 in `REF_PATH` (which may be a URL) and
    `REF_CACHE`, then at the path in the CRAM header's `UR`. An index left beside the
    user's FASTA by an older file would send it there although the FASTA holds the
    sequence. A fresh index of a FASTA that passed `_check_reference` lists every contig
    of the CRAM, so none is looked for anywhere else, and nothing is written beside the
    user's file. Refuses (`ReadsRefused`) a FASTA samtools cannot index."""
    if fasta is None:
        yield None
        return
    require("samtools")
    with tempfile.TemporaryDirectory(prefix="genokeeper-reference-") as folder:
        link = Path(folder) / fasta.name
        link.symlink_to(fasta.resolve())
        try:
            run_tool(gated("dna:qc", ["samtools", "faidx", str(link)]))
        except ToolFailed as e:
            raise ReadsRefused(
                f"{fasta}: samtools cannot index it ({_last_line(e)}); a FASTA is read"
                " plain or under bgzip, not gzip"
            ) from e
        yield link


def _refuse_recalibrated(
    path: Path, recalibrated: str | None, bare: int, seen: int
) -> None:
    """The rule for recalibrated qualities, whole: refuse (`ReadsRefused`) a file whose
    header names the step (`recalibrated`, `_header`'s) when `bare` of its `seen` first
    reads keep no `OQ`. The variant caller's model and the calibration tables are for the
    sequencer's qualities, and nothing restores them. A file recalibrated by a step its
    header does not name passes: the header is the only evidence read."""
    if recalibrated is not None and bare:
        raise ReadsRefused(
            f"{path}: its base qualities were recalibrated (the header names"
            f" {recalibrated}) and {bare} of its first {seen} reads keep no originals"
            " (OQ); pass the run's FASTQ, or a file that kept the originals in OQ"
        )


def check_reads(
    path: Path,
    reference: Path | None = None,
    *,
    records: int = SAMPLE,
    wanted: str | None = DNBSEQ,
) -> Platform | None:
    """The reads' platform (None: not read, below); refuse (`ReadsRefused`), before any read is converted, a file `to_fastq` would not
    give one whole paired DNBSEQ-T7 run from: one that is neither BAM nor CRAM by its first
    bytes; one cut short (`samtools quickcheck`); read groups of more than one sample; a
    CRAM whose contigs `reference` does not hold (`_check_reference`); and, among its first
    `records` records, reads the platform gate refuses (`judge_platform`, given
    `wanted`, on the `OQ` qualities where a read has them), a read that is not paired, a primary record with a
    hard clip (its bases are gone), or qualities the header says were recalibrated with no
    `OQ` kept.

    A CRAM given no `reference` has only its header checked: its records cannot be
    decoded, and the caller reuses a pair converted before or refuses."""
    try:
        kind = file_kind(path)
    except PlatformRefused as e:
        raise ReadsRefused(str(e)) from e
    if kind is None:
        if head(path).startswith(VCF_START):
            raise ReadsRefused(f"{path}: a VCF file, not a BAM or CRAM; {VCF_FLAG}")
        raise ReadsRefused(
            f"{path}: neither a BAM nor a CRAM file, the two --reads takes"
        )
    require("samtools")
    try:
        run_tool(["samtools", "quickcheck", as_argument(path)])
    except ToolFailed as e:
        raise ReadsRefused(
            f"{path}: cut short or damaged ({_last_line(e)}); copy or download it again"
        ) from e
    samples, contigs, recalibrated = _header(path)
    if len(samples) > 1:
        raise ReadsRefused(
            f"{path}: its read groups name {len(samples)} samples; a run reads one"
            " person's sample"
        )
    if kind == CRAM:
        if reference is None:
            return
        _check_reference(path, contigs, reference)
    try:
        with indexed(reference if kind == CRAM else None) as fasta:
            sample = run_tool(
                gated(
                    "dna:qc",
                    ["samtools", "head", "-h", "0", "-n", str(records)]
                    + _reference(fasta)
                    + [as_argument(path)],
                )
            )
    except ToolFailed as e:
        raise ReadsRefused(f"{path}: samtools cannot read it: {_last_line(e)}") from e
    seen = unpaired = clipped = bare = 0
    gate: list[tuple[str, str]] = []
    for line in sample.splitlines():
        fields = line.split("\t")
        flag = int(fields[1])
        if flag & _SECONDARY_OR_SUPPLEMENTARY:
            continue
        seen += 1
        unpaired += not flag & _PAIRED
        clipped += "H" in fields[5]
        original = next((f[5:] for f in fields[11:] if f.startswith("OQ:Z:")), None)
        bare += original is None
        gate.append((f"@{fields[0]}", original or fields[10]))
    if not seen:
        raise ReadsRefused(f"{path}: no reads")
    if unpaired:
        raise ReadsRefused(
            f"{path}: {unpaired} of its first {seen} reads are not paired; genokeeper run"
            " takes a paired run"
        )
    if clipped:
        raise ReadsRefused(
            f"{path}: {clipped} of its first {seen} reads are hard-clipped, so their"
            " bases are not in the file; the reads cannot be read back as sequenced"
        )
    _refuse_recalibrated(path, recalibrated, bare, seen)
    if any(quality == "*" for _name, quality in gate):
        raise ReadsRefused(f"{path}: reads without base qualities")
    try:
        return judge_platform(gate, path, reads=records, wanted=wanted)
    except PlatformRefused as e:
        raise ReadsRefused(str(e)) from e


def counts(path: Path, reference: Path | None, *, threads: int) -> tuple[int, int]:
    """The primary records of the BAM or CRAM `path` and their bases (`samtools stats`
    "raw total sequences" and "total length"): every read of the file once, duplicates,
    QC-fail and unmapped reads among them. A CRAM is decoded against `reference`."""
    out = run_tool(
        gated(
            "dna:qc",
            ["samtools", "stats", "-@", str(threads)]
            + _reference(reference)
            + [as_argument(path)],
        )
    )
    found: dict[str, int] = {}
    for line in out.splitlines():
        fields = line.split("\t")
        if fields[0] == "SN" and fields[1] in ("raw total sequences:", "total length:"):
            found[fields[1]] = int(fields[2])
    return found["raw total sequences:"], found["total length:"]


def fastq_counts(pair: tuple[Path, Path]) -> tuple[int, int]:
    """The reads and bases of both files of `pair`, as `seqtk size` counts them, summed."""
    reads = bases = 0
    for fastq in pair:
        n, b = run_tool(
            gated("dna:downsample", ["seqtk", "size", as_argument(fastq)])
        ).split()
        reads, bases = reads + int(n), bases + int(b)
    return reads, bases


def to_fastq(
    path: Path, reference: Path | None, out: tuple[Path, Path], *, threads: int
) -> tuple[Path, Path]:
    """Every paired primary read of the BAM or CRAM `path` (a CRAM decoded against
    `reference`), unmapped included and duplicates kept, as the gzipped pair `out`, mates
    in one order and named as in the file: `samtools collate -O -u | samtools fastq -n -O
    -F 0x900 -0 /dev/null -s /dev/null` as one `bash -c` behind the core gate
    (`dna:downsample`). `-n` leaves the read name as it is, the instrument's, with no `/1`
    or `/2`; `-O` writes the qualities of `OQ` where a read has them.

    collate's temporaries go to a hidden `.collate-<hex>/` folder beside `out`, removed
    after; the pair lands under hidden names renamed only when every stage exited 0, both
    or neither. Raises `ToolFailed` when a stage fails and `ToolMissing` without samtools;
    a failed run's leftovers are removed."""
    require("samtools")
    folder = out[0].parent
    folder.mkdir(parents=True, exist_ok=True)
    scratch = folder / f".collate-{secrets.token_hex(4)}"
    scratch.mkdir()
    tag = secrets.token_hex(4)
    # samtools fastq compresses a file whose name ends in .gz.
    tmps = [o.with_name(f".{o.name}.{tag}.gz") for o in out]
    t = str(threads)
    collate = ["samtools", "collate", "-O", "-u", "-@", t, *_reference(reference)]
    collate += ["-T", f"{scratch}/", as_argument(path)]
    fastq = ["samtools", "fastq", "-n", "-O", "-F", "0x900", "-0", "/dev/null", "-s"]
    fastq += ["/dev/null", "-@", t, "-1", str(tmps[0]), "-2", str(tmps[1]), "-"]
    script = f"set -o pipefail; {shlex.join(collate)} | {shlex.join(fastq)}"
    command = gated("dna:downsample", ["bash", "-c", script])
    try:
        done = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            errors="replace",
            stdin=subprocess.DEVNULL,
        )
        if done.returncode != 0:
            raise ToolFailed(done.returncode, command, None, done.stderr)
        for tmp, final in zip(tmps, out, strict=True):
            os.replace(tmp, final)
    finally:
        for tmp in tmps:
            tmp.unlink(missing_ok=True)
        shutil.rmtree(scratch, ignore_errors=True)
    return out
