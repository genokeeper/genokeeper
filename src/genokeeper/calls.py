"""Calls somebody else made: the gate a VCF passes before a run is built from it.

A VCF holds calls and no reads, so a run built from one keeps neither of the two things the
reads give: an error rate measured for each genotype, and every result that is read from
the alignment. What it can still state rests on the file saying, at each site, whether the
sample is reference, variant or unread, and only a gVCF does. `check_calls` therefore takes
one person's GRCh38 gVCF from DeepVariant, the one dialect `genotype.gvcf` reads, and
refuses everything else in one line.

Nobody attacks here: the file is of unknown origin and the person is honest. The checks
guard against a wrong answer, and their anchors are the file's own bytes, which a header
cannot move: the REF base of each record against the lab's FASTA, the ALT and FORMAT of
its records, and whether any record is a reference block. A `##contig` length is a second,
weaker proof of the build. The header's caller and version are self-declared and cannot be
checked: they are shown, never used to choose a behaviour. What these checks cannot see:
whether the file is one whole germline genome (an exome or a filtered file looks the same
in its first records), and anything past the records read.

The file is a person's genome and its header is its author's text. The gate reads a local
regular file and writes nothing. What the file says enters through three bounds and no
other way: a line is read to `LINE` characters at most; a number (a position, a contig's
declared length) is at most ten ASCII digits (`_number`); and text shown in a refusal (a
contig, an allele, the version) is one short token (`_token`). Another caller is named by
a fixed word. So a refusal holds numbers and tokens of the file and nothing else of it.
"""

import gzip
import re
import zlib
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path

import pysam

from genokeeper.align import PlatformRefused, head
from genokeeper.variants.key import ucsc_contig

# The records `check_calls` reads: as many as the reads gate takes from a BAM.
SAMPLE = 100_000
CALLER = "DeepVariant"

_BLOCK = "<*>"
_PRIMARY = frozenset({*(f"chr{n}" for n in range(1, 23)), "chrX", "chrY"})
# chr1's length in the two other assemblies a person's calls are likely to be on (UCSC's
# hg19 and hs1 chrom.sizes, read 2026-12-23); GRCh38's is 248,956,422.
_CHR1_BUILDS = {249_250_621: "a GRCh37 file", 248_387_328: "a T2T-CHM13 file"}
_GRCH38_CHR1 = 248_956_422
_FROM_READS = (
    "genokeeper reads GRCh38. With the BAM, CRAM or FASTQ, run from the reads (--reads)"
)
_FROM_DEEPVARIANT = f"genokeeper reads gVCFs from: {CALLER}"
_FORMAT = re.compile(r"##FORMAT=<ID=([^,>]+)")
_DAMAGED = (EOFError, zlib.error, gzip.BadGzipFile)


class CallsRefused(RuntimeError):
    """The file is not one person's GRCh38 gVCF from DeepVariant."""


@dataclass(frozen=True)
class Accepted:
    """A gVCF `check_calls` took."""

    path: Path


# What a refusal shows for a header's version line that is not a version.
UNREADABLE_VERSION = "(version not readable)"
# Text a file's author chose reaches a refusal line only as one such token: no control
# character, no space, so no terminal sequence and no sentence written for whoever,
# person or agent, reads the output.
_TOKEN = re.compile(r"[0-9A-Za-z<>*._+-]{1,32}")
_VERSION = re.compile(r"[0-9]+(\.[0-9]+){1,3}([-+.][0-9A-Za-z]{1,12})?")
# The callers a refusal names, each by a word of its `##source` line. Nothing else of
# that line is shown: it can hold a person's name or a path.
_KNOWN_CALLERS = (
    "HaplotypeCaller",
    "GATK",
    "DRAGEN",
    "Strelka",
    "freeBayes",
    "bcftools",
)
# No position and no contig's length has more digits than this.
_DIGITS = 10
# The longest line read. A record of one person's gVCF is a few hundred characters.
LINE = 1 << 20


def _token(text: str) -> str:
    """`text` when it is one `_TOKEN`, else `?`."""
    return text if _TOKEN.fullmatch(text) else "?"


def _number(text: str) -> int | None:
    """The number `text` writes in at most `_DIGITS` ASCII digits, else None. Every
    number of the file is read here, so no conversion fails and none is long in a line."""
    if text.isascii() and text.isdigit() and len(text) <= _DIGITS:
        return int(text)
    return None


def _contig(line: str) -> tuple[str, int] | None:
    """The ID and the length a `##contig=<…>` line declares, when it declares both."""
    if not (line.startswith("##contig=<") and line.endswith(">")):
        return None
    said: dict[str, str] = {}
    for pair in line[10:-1].split(","):
        key, _, value = pair.partition("=")
        said[key] = value
    length = _number(said.get("length", ""))
    return (said["ID"], length) if said.get("ID") and length is not None else None


@dataclass
class _Header:
    samples: list[str]
    formats: set[str]
    lengths: dict[str, int]
    version: str | None = None
    # The first of `_KNOWN_CALLERS` a `##source` line names.
    source: str | None = None
    gatk: bool = False

    def caller(self) -> str:
        """The caller a refusal names."""
        return self.source or ("GATK" if self.gatk else "another caller")


def _lines(path: Path) -> Iterator[str]:
    with path.open("rb") as raw:
        gzipped = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if gzipped else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        while line := f.readline(LINE + 1):
            yield line


def _read(path: Path) -> tuple[_Header, list[list[str]]]:
    """The header and the first `SAMPLE` records, each split into its columns; no record
    of a file that does not hold one sample, whose lines can be thousands of columns."""
    header = _Header(samples=[], formats=set(), lengths={})
    records: list[list[str]] = []
    for number, line in enumerate(_lines(path), start=1):
        if len(line) > LINE:
            raise CallsRefused(
                f"{path}: line {number} is longer than {LINE} characters, which no line"
                " of one person's gVCF is"
            )
        line = line.rstrip("\r\n")
        if line.startswith("##"):
            if contig := _contig(line):
                header.lengths[contig[0]] = contig[1]
            elif declared := _FORMAT.match(line):
                header.formats.add(declared[1])
            elif line.startswith("##DeepVariant_version="):
                written = _token(line.partition("=")[2].strip())
                known = _VERSION.fullmatch(written)
                header.version = written if known else UNREADABLE_VERSION
            elif line.startswith("##source="):
                said = line.lower()
                header.source = header.source or next(
                    (name for name in _KNOWN_CALLERS if name.lower() in said), None
                )
            elif line.startswith("##GATKCommandLine"):
                header.gatk = True
        elif line.startswith("#"):
            header.samples = line.split("\t")[9:]
            if len(header.samples) != 1:
                break
        elif line:
            fields = line.split("\t")
            if len(fields) < 8 or _number(fields[1]) is None:
                raise CallsRefused(f"{path}: line {number} is not a VCF record")
            records.append(fields)
            if len(records) >= SAMPLE:
                break
    return header, records


def _refuse_build_by_length(
    path: Path, header: _Header, fasta: pysam.FastaFile
) -> None:
    """Refuse a header whose primary contig has another length than the FASTA's."""
    lengths = {ucsc_contig(name): n for name, n in header.lengths.items()}
    for name in fasta.references:
        if name not in _PRIMARY or name not in lengths:
            continue
        expected = fasta.get_reference_length(name)
        if lengths[name] != expected:
            build = _CHR1_BUILDS.get(lengths.get("chr1", 0), "not a GRCh38 file")
            raise CallsRefused(
                f"{path}: {build} ({name} is {lengths[name]} bases, GRCh38's is"
                f" {expected}); {_FROM_READS}"
            )


def _ref_mismatch(
    fasta: pysam.FastaFile, name: str, pos: int, ref: str
) -> tuple[int, str | None]:
    """The reference bases compared at a record on `fasta`'s contig `name`, and the first
    difference as text, or None. A base the FASTA has as `N` (a gap, or a block the lab's
    reference masks) is not compared, nor is a record at position 0, the format's
    telomere; a record past the contig's end is a difference. The contig is shown by the
    FASTA's name for it, not the file's."""
    length = fasta.get_reference_length(name)
    if pos < 1:
        return 0, None
    if pos > length:
        return 0, (
            f"its record at {name}:{pos} is past the end of GRCh38's {name},"
            f" {length} bases"
        )
    have = fasta.fetch(name, pos - 1, pos - 1 + len(ref)).upper()
    compared = 0
    for offset, base in enumerate(ref.upper()):
        there = have[offset : offset + 1]
        if there == "N":
            continue
        compared += 1
        if base != there:
            return compared, (
                f"its REF at {name}:{pos + offset} is {_token(base)},"
                f" GRCh38 has {there or 'no base there'}"
            )
    return compared, None


def _prove_build(
    path: Path, header: _Header, records: list[list[str]], fasta: Path | None
) -> None:
    """Refuse (`CallsRefused`) a file on another build than `fasta`'s, by a primary
    contig's declared length and by every read record's REF bases. With no `fasta`
    nothing can prove the build: only a chr1 length of a known other assembly refuses."""
    if fasta is None:
        chr1 = {ucsc_contig(n): v for n, v in header.lengths.items()}.get("chr1")
        if chr1 in _CHR1_BUILDS:
            raise CallsRefused(
                f"{path}: {_CHR1_BUILDS[chr1]} (chr1 is {chr1} bases, GRCh38's is"
                f" {_GRCH38_CHR1}); {_FROM_READS}"
            )
        return
    with pysam.FastaFile(str(fasta)) as reference:
        _refuse_build_by_length(path, header, reference)
        known = set(reference.references)
        compared = 0
        for fields in records:
            name, pos, ref = ucsc_contig(fields[0]), _number(fields[1]), fields[3]
            if name not in known or pos is None:
                continue
            bases, mismatch = _ref_mismatch(reference, name, pos, ref)
            compared += bases
            if mismatch is not None:
                raise CallsRefused(
                    f"{path}: not a GRCh38 file ({mismatch}); {_FROM_READS}"
                )
    if records and not compared:
        raise CallsRefused(
            f"{path}: none of its first {len(records)} records is on a GRCh38"
            f" chromosome, so its build cannot be checked; {_FROM_READS}"
        )


def check_calls(path: Path, fasta: Path | None) -> Accepted | None:
    """Refuse (`CallsRefused`), in one line starting with `path`, a file a run cannot be
    built from; return what was read of one it can. `fasta` is the lab's GRCh38 FASTA,
    indexed. Only the header and the first `SAMPLE` records are read, as text, plain or
    gzipped; nothing is written. With no `fasta` (a lab before its bootstrap) everything
    that needs none is still refused, and None is returned for a file that passed it: its
    build is then not proven.

    In this order: no such file, or a directory or a pipe; a file that cannot be read;
    not a VCF (a BCF is named); a line longer than `LINE`; no sample, or several; in a
    file of one sample, a line that is no record; imputed genotypes
    (`DS` or `GP` declared); a primary contig whose declared length is not the FASTA's
    (GRCh37 and T2T-CHM13 named by chr1's); no record; a REF base that is not the FASTA's,
    a record past its contig's end, or no record on a contig of the FASTA to compare; a
    caller that is not DeepVariant by its header, or records that are not DeepVariant's
    gVCF (a symbolic ALT other than `<*>`, a FORMAT field of the dialect not declared, a
    block without `MIN_DP`); and no reference block at all, which is a VCF that lists
    only variant sites."""
    if not path.exists():
        raise CallsRefused(f"{path}: no such file")
    if not path.is_file():
        what = "a directory, not a file" if path.is_dir() else "not a regular file"
        raise CallsRefused(f"{path}: {what}")
    try:
        start = head(path)
        if start.startswith(b"BCF"):
            raise CallsRefused(
                f"{path}: a BCF file; write it as VCF first (bcftools view -Oz)"
            )
        if not start.startswith(b"##fileformat=VCF"):
            raise CallsRefused(f"{path}: not a VCF file")
        header, records = _read(path)
    except (PlatformRefused, *_DAMAGED) as e:
        # The decoder's own words can quote bytes of the file: not shown.
        raise CallsRefused(
            f"{path}: a damaged or incomplete gzip file; copy or download it again"
        ) from e
    except OSError as e:
        raise CallsRefused(f"{path}: cannot be read ({e.strerror})") from e

    if not header.samples:
        raise CallsRefused(
            f"{path}: holds no sample; a run reads one person's genotypes"
        )
    if len(header.samples) > 1:
        raise CallsRefused(
            f"{path}: holds {len(header.samples)} samples; a run reads one person's"
            " sample"
        )
    for field in ("DS", "GP"):
        if field in header.formats:
            raise CallsRefused(
                f"{path}: imputed genotypes (FORMAT {field}), not sequencing calls"
            )

    _prove_build(path, header, records, fasta)
    if not records:
        raise CallsRefused(f"{path}: holds no record")

    if header.version is None:
        raise CallsRefused(f"{path}: called by {header.caller()}; {_FROM_DEEPVARIANT}")
    blocks = 0
    odd = next(
        (
            f"FORMAT {k} is not declared"
            for k in ("GT", "GQ", "DP")
            if k not in header.formats
        ),
        None,
    )
    for fields in records:
        if odd is not None:
            break
        where = f"{_token(fields[0])}:{fields[1]}"
        alts = fields[4].split(",")
        keys = fields[8].split(":") if len(fields) > 8 else []
        symbolic = next((a for a in alts if a.startswith("<") and a != _BLOCK), None)
        if symbolic is not None:
            odd = f"ALT {_token(symbolic)} at {where}"
        elif alts == [_BLOCK]:
            blocks += 1
            if "MIN_DP" not in keys:
                odd = f"a reference block without MIN_DP at {where}"
    if odd is not None:
        raise CallsRefused(
            f"{path}: its header says {CALLER} {header.version}, but its records are"
            f" not written as {CALLER} writes a gVCF ({odd}); {_FROM_DEEPVARIANT}"
        )
    if not blocks:
        raise CallsRefused(
            f"{path}: lists only variant sites, so a site it does not list could be"
            " reference or unread; pass the gVCF, or the BAM or CRAM as --reads"
        )
    return Accepted(path=path) if fasta is not None else None
