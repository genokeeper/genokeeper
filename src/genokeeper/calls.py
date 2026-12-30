"""Calls somebody else made: the gate a VCF passes before a run is built from it.

A VCF holds calls and no reads, so a run built from one keeps neither of the two things the
reads give: an error rate measured for each genotype, and every result that is read from
the alignment. What it can still state rests on the file saying, at each site, whether the
sample is reference, variant or unread, and only a gVCF does. `check_calls` therefore takes
one person's GRCh38 gVCF from DeepVariant or DRAGEN, the two dialects `genotype.gvcf`
reads, and refuses everything else in one line.

Nobody attacks here: the file is of unknown origin and the person is honest. The checks
guard against a wrong answer, and their anchors are the file's own bytes, which a header
cannot move: the REF base of each record against the lab's FASTA, the ALT and FORMAT of
its records, and whether any record is a reference block. A `##contig` length is a second,
weaker proof of the build. The header's caller and version are self-declared and cannot be
checked. The caller chooses which of the two dialects the records are held against, and
records of the other are refused; GATK writes DRAGEN's block symbol too, so a GATK file
relabelled as DRAGEN's passes. The version is shown and recorded, never used to choose a
behaviour. What these checks cannot see: whether the file is one whole germline genome (an exome or a filtered file
looks the same in its first records), whether it was edited after its caller wrote it
(merged with another file, normalised, lifted over from another build: a lifted file has
GRCh38's REF bases, and may have lost records and broken blocks on the way), and anything
past the records read.

The file is a person's genome and its header is its author's text. The gate reads a local
regular file and writes nothing. What the file says enters through three bounds and no
other way: a line is read to `LINE` characters at most; a number (a position, a contig's
declared length) is at most ten ASCII digits (`_number`); and text shown in a refusal (a
contig, an allele, the version) is one short token (`_token`). Another caller is named by
a fixed word. So a refusal holds numbers and tokens of the file and nothing else of it.

`import_calls` then writes what the run's steps read in place of its own call: the gVCF
bgzipped and indexed, its contigs under `chr` names and its sample under the run's name,
and beside it the variant records alone, as DeepVariant writes its plain VCF. Two more
passes, each of its own, count the records it wrote as no-calls, which the run says, and
the autosome bases under a called genotype in the file written, which
`judge_whole_genome` holds against a whole genome's with the calls' Ti/Tv and het/hom.
"""

import gzip
import os
import re
import subprocess
import tempfile
from collections import Counter
from collections.abc import Iterable, Iterator, Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path
from typing import Literal

import pysam

from genokeeper.align import VCF_START, PlatformRefused, head
from genokeeper.config import QcThresholds
from genokeeper.masking import load_correct_copies, load_mask
from genokeeper.qc import judge
from genokeeper.regions import Interval
from genokeeper.textfile import DAMAGED
from genokeeper.tools import ToolFailed, as_argument, require, run_tool
from genokeeper.variants.key import ucsc_contig

# The one reason of every statement a run built from a VCF cannot make.
NEEDS_READS = "needs the reads: this run was built from a VCF"
# A genotype of a file called on a reference without the mask, in a region whose reads
# that reference shares with its false copy: the caller saw about half of them, at a
# mapping quality that says so, and a variant there can be written as reference.
UNMASKED_REASON = (
    "genotype unknown: this file was called on a reference without the mask of GRCh38's"
    " false duplications, where this region's reads are shared with a false copy; a run"
    " from DNBSEQ-T7 reads reads it"
)
# DRAGEN writes a man's chrX with one allele, so `X_SHARE_MALE_MAX` says nothing of it.
DRAGEN_NEEDS_SEX = (
    "a DRAGEN gVCF needs --sex male or --sex female: the check that reads the sex from"
    " the calls was measured on DeepVariant files only"
)
# The least GQ at which an indel in a difficult region reads medium in a DRAGEN file. From
# GQ 20, the bound of every other call, 1.83% of them were wrong (10,897 of 595,424), above
# the 1% medium allows; from 40, 0.21% (591 of 282,974). Measured on one public genome,
# HG002 by DRAGEN 4.4.7 against GIAB v5.0q, and the bound was chosen on the same genome.
# In a file made without machine learning (`Accepted.older_scale`) it holds single-letter
# changes too: docs/reference.md, "A DRAGEN gVCF", has the numbers and what they rest on.
DRAGEN_HARD_GQ = 40
# The genes of those regions the run names, for a person deciding whether the limit
# touches them: CBS, which holds most of the statements there, KCNE1, which is on the ACMG
# secondary-findings list, then the next two by statements (a run from reads of HG002 on
# ClinVar 20261108 holds 959 there: CBS 736, SIK1 67, KCNE1 66, PRODH 46).
SHARED_GENES = ("CBS", "KCNE1", "SIK1", "PRODH")
# The records `check_calls` reads: as many as the reads gate takes from a BAM.
SAMPLE = 100_000
CALLER = "DeepVariant"
DRAGEN = "DRAGEN"

# The symbol each caller writes for the allele it did not see: alone in a record's ALT, it
# marks a reference block.
BLOCKS = {CALLER: "<*>", DRAGEN: "<NON_REF>"}
# The filters `_FILTERED` names beside PASS, which every header has.
_NAMED = ("RefCall", "NoCall")


def _filtered(caller: str) -> str:
    """A record of `caller`'s that holds no genotype a run may read, as a bcftools
    expression: one under another filter than the three the reader knows. A reference
    block (the record whose one ALT is the caller's symbol) may have no filter; one under
    any other is such a record too. DRAGEN's block with GQ 0 is one under any filter: its
    manual calls GQ 0 no evidence, and 3.7.6 writes it as `0/0` under PASS."""
    symbol = BLOCKS[caller]
    known = " && ".join(f'FILTER!="{name}"' for name in ("PASS", *_NAMED))
    expression = f'{known} && (FILTER!="." || N_ALT>1 || ALT!="{symbol}")'
    if caller == DRAGEN:
        expression = f'({expression}) || (N_ALT=1 && ALT="{symbol}" && FMT/GQ=0)'
    return expression


# The fields of a DRAGEN file the run reads, as `bcftools annotate -x` keeps them. Its
# manual shows records with one AF for two ALTs, which `bcftools view -A` refuses.
_READ = ("GT", "GQ", "DP", "MIN_DP", "AD")
_KEPT = "^INFO/END," + ",".join(f"^FORMAT/{f}" for f in _READ)
# When a DRAGEN file counts as called with the mask: its records cover at most this share
# of the masked bases, and the median depth of the regions whose reads the false copies
# would share is at least this share of the autosomes'. Three public files: DRAGEN 4.4.7
# with the mask 0.000007 and 1.10; DRAGEN 3.7.6 without it 0.35 and 0; DeepVariant 1.10.0
# without it 1 and 0.60.
MASK_COVERED_MAX = 0.01
COPY_DEPTH_MIN = 0.85
# Bumped when `import_calls` writes other files from a file an earlier release took. A
# caller it took none from (DRAGEN) needs no bump, which would run every step again.
IMPORT_VERSION = "4"
# The least share of the autosomes a whole genome's calls cover at 10 reads or more.
# Measured on public GIAB gVCFs of Google's DeepVariant case studies: three whole genomes
# cover 0.945 (DNBSEQ-T7+, HG002, DeepVariant 1.10.0, 40x), 0.929 and 0.929 (Illumina,
# HG003, 1.10.0 and 1.6.1 on the same reads); an exome (HG003) 0.013; RNA-seq (HG005) 0.007.
MIN_AUTOSOME_COVERED = 0.8
# The share of allele-balanced SNVs on the mappable non-PAR chrX (`sex.x_het_share`) that
# tells one X from two in a file of calls. The share is counted under `[dosage] het_low`,
# `het_high` and `min_x_sites` and `[reliability] min_dp` as they stood when these were
# measured: a change to one of them moves the measure, and the bounds are measured again. On chrX of the same case studies' VCFs, six
# male files of two men (HG002, HG003; Illumina and PacBio; DeepVariant and DeepTrio
# 1.4.0 and 1.10.0) give 0.052 to 0.315, and five female files of one woman (HG004;
# Illumina and PacBio; DeepTrio 1.4.0 to 1.10.0) give 0.591 to 0.647; a share between
# the bounds decides nothing. A short-read male's share is not near zero because these
# callers call his chrX as diploid.
X_SHARE_MALE_MAX = 0.42
X_SHARE_FEMALE_MIN = 0.54
_AUTOSOMES = frozenset(f"chr{n}" for n in range(1, 23))
_PRIMARY = _AUTOSOMES | {"chrX", "chrY"}
# chr1's length in the two other assemblies a person's calls are likely to be on (UCSC's
# hg19 and hs1 chrom.sizes, read 2026-12-23); GRCh38's is 248,956,422.
_CHR1_BUILDS = {249_250_621: "a GRCh37 file", 248_387_328: "a T2T-CHM13 file"}
_GRCH38_CHR1 = 248_956_422
_FROM_READS = (
    "genokeeper reads GRCh38. With the BAM, CRAM or FASTQ of a DNBSEQ-T7 run, run from"
    " the reads (--reads)"
)
_READS_FROM = f"genokeeper reads gVCFs from: {', '.join(BLOCKS)}"
_FORMAT = re.compile(r"##FORMAT=<ID=([^,>]+)")


def built_from(calls_from: str) -> str:
    """What a text surface says first of a run built from a VCF; `calls_from` is the
    caller's label as the run's tools record it."""
    return (
        f"built from a VCF called by {calls_from}: genotypes carry no measured error"
        " rate, and results that need reads are not assessed"
    )


def depth_said(other_depth: str) -> str:
    """What a text surface says once of a run whose `tools` hold `other_depth`
    (`pipeline.other_depth`)."""
    ours, measured = other_depth.split(" vs ")
    return (
        f"error rates measured at another depth: {ours} billion bases here, {measured} in"
        " the calibration samples"
    )


# Said once of a run whose `tools` name tables under `rates_from_linux` (`tables.from_linux`).
RATES_FROM_LINUX = "Error rates: measured on Linux, not compared with a Mac."


def print_linux_mark(tools: Mapping[str, str]) -> None:
    """The mark, on every text surface that shows a run's rates."""
    if "rates_from_linux" in tools:
        print(RATES_FROM_LINUX)


# The run's `tools` hold this under `calls_scale` for a file with `Accepted.older_scale`.
OLDER_SCALE = "without machine learning"
OLDER_SCALE_NOTE = (
    "This file was made without DRAGEN's machine-learning step. Its confidence numbers"
    " are on an older scale, which genokeeper has checked on one public genome."
)


class CallsRefused(RuntimeError):
    """The file is not one person's GRCh38 gVCF from DeepVariant or DRAGEN."""


@dataclass(frozen=True)
class Accepted:
    """A gVCF `check_calls` took: the caller and version its header declares (labels;
    the version only when it reads as one, else `UNREADABLE_VERSION`) and whether its
    contigs are named `chr1` or `1`. The sample's name is not carried: nothing reads it,
    and it is the file author's text. `older_scale` marks a DRAGEN file whose header has no
    `##ML=` line: made without the machine-learning step that recalibrates its GQ."""

    path: Path
    caller: str
    version: str
    contigs: Literal["chr", "plain"]
    older_scale: bool = False

    def hard_gq(self, *, indel: bool) -> int:
        """The least GQ at which this file's indel, or else its single-letter change, reads
        medium in a difficult region; 0 for no bound beyond every call's."""
        held = self.caller == DRAGEN and (indel or self.older_scale)
        return DRAGEN_HARD_GQ if held else 0


# What a refusal shows, and `Accepted.version` holds, for a header's version line that
# is not a version.
UNREADABLE_VERSION = "(version not readable)"
# Text a file's author chose reaches a refusal line, a stored warning or the run's record
# only as one such token: no control character, no space, so no terminal sequence and no
# sentence written for whoever, person or agent, reads the output.
_TOKEN = re.compile(r"[0-9A-Za-z<>*._+-]{1,32}")
_VERSION = re.compile(r"[0-9]+(\.[0-9]+){1,3}([-+.][0-9A-Za-z]{1,12})?")
# DRAGEN's own header line. `ID=HashTableBuild`, on a line of the same name, is the
# version that built the reference's index. In `SW: 13.021.779.4.4.7` the last three
# numbers are the release; the rest of the line can hold names and paths.
_DRAGEN_LINE = re.compile(r"##DRAGEN(?:CommandLine|Version)=<ID=dragen,")
_DRAGEN_VERSION = re.compile(r"\bSW: *(?:[0-9]+\.)*([0-9]+\.[0-9]+\.[0-9]+)(?![0-9.])")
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
    dragen: str | None = None
    machine_learning: bool = False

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
            elif _DRAGEN_LINE.match(line):
                release = _DRAGEN_VERSION.search(line)
                written = _token(release[1]) if release else "?"
                header.dragen = UNREADABLE_VERSION if written == "?" else written
            elif line.startswith("##ML="):
                header.machine_learning = True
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
    reference masks) or as another ambiguity code (`M`) is not compared, nor is a record at position 0, the format's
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
        if there and there not in "ACGT":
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
    (`DS` declared; or `GP`, unless the header names DRAGEN, which writes it itself); a primary contig whose declared length is not the FASTA's
    (GRCh37 and T2T-CHM13 named by chr1's); no record; a REF base that is not the FASTA's,
    a record past its contig's end, or no record on a contig of the FASTA to compare; a
    caller that is neither DeepVariant nor DRAGEN by its header, or records that are not
    that caller's gVCF (a symbolic ALT other than its own (`BLOCKS`), a FORMAT field of the
    dialect not declared, a block without `MIN_DP`, a variant record whose FILTER is `.`,
    which neither leaves empty); and no reference block at all, which is a VCF that lists only
    variant sites."""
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
        if not start.startswith(VCF_START):
            raise CallsRefused(f"{path}: not a VCF file")
        header, records = _read(path)
    except (PlatformRefused, *DAMAGED) as e:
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
    by_dragen = header.dragen is not None or header.source == DRAGEN
    for field in ("DS",) if by_dragen else ("DS", "GP"):
        if field in header.formats:
            raise CallsRefused(
                f"{path}: imputed genotypes (FORMAT {field}), not sequencing calls"
            )

    _prove_build(path, header, records, fasta)
    if not records:
        raise CallsRefused(f"{path}: holds no record")

    if header.version is not None:
        caller, version = CALLER, header.version
    elif header.dragen is not None:
        caller, version = DRAGEN, header.dragen
    elif header.caller() == DRAGEN:
        raise CallsRefused(
            f"{path}: its header names DRAGEN and gives no version (no DRAGENCommandLine"
            " or DRAGENVersion line with ID=dragen), so what wrote it cannot be told"
        )
    else:
        raise CallsRefused(f"{path}: called by {header.caller()}; {_READS_FROM}")
    symbol = BLOCKS[caller]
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
        symbolic = next((a for a in alts if a.startswith("<") and a != symbol), None)
        if symbolic is not None:
            odd = f"ALT {_token(symbolic)} at {where}"
        elif alts == [symbol]:
            blocks += 1
            if "MIN_DP" not in keys:
                odd = f"a reference block without MIN_DP at {where}"
        elif fields[6] == ".":
            odd = f"a variant record without a FILTER at {where}"
    if odd is not None:
        raise CallsRefused(
            f"{path}: its header says {caller} {version}, but its records are"
            f" not written as {caller} writes a gVCF ({odd}); {_READS_FROM}"
        )
    if not blocks:
        raise CallsRefused(
            f"{path}: lists only variant sites, so a site it does not list could be"
            " reference or unread; pass the gVCF, or a DNBSEQ-T7 run's BAM or CRAM"
            " as --reads"
            + (". DRAGEN names its gVCF *.hard-filtered.gvcf.gz" * (caller == DRAGEN))
        )
    if fasta is None:
        return None
    return Accepted(
        path=path,
        caller=caller,
        version=version,
        contigs="chr" if records[0][0].startswith("chr") else "plain",
        older_scale=caller == DRAGEN and not header.machine_learning,
    )


@dataclass(frozen=True)
class Imported:
    """An accepted gVCF as the run reads it: `gvcf` bgzipped and indexed, with `chr`
    contig names and the run's sample name; `vcf`, its variant records without the unseen
    allele, indexed; the share of the reference's autosome bases under a called genotype
    at the reader's depth; how many records, being under another filter than the reader
    knows, were written as no-calls; how many were left out for touching a base the
    reference masks (`in_mask`); and whether the file was called on a reference without
    the mask (`unmasked`)."""

    gvcf: Path
    vcf: Path
    autosome_covered: float
    made_no_call: int
    in_mask: int
    unmasked: bool


def _measure(
    gvcf: Path, fasta: Path, min_dp: int, copies: Sequence[Interval]
) -> tuple[float, float]:
    """Two measures of `gvcf`, in one streamed pass: a whole genome's holds tens or
    hundreds of millions of blocks. The autosome bases under a called genotype (a
    reference block whose MIN_DP is at least `min_dp`, or a variant record), over the
    autosomes' length in `fasta`'s index. And the median depth of `copies` over the
    autosomes' (0 where the latter is 0), each over bases: a block's MIN_DP under a block,
    0 under no record, and a variant record's bases left out."""
    require("bcftools")
    total = 0
    with Path(f"{fasta}.fai").open() as index:
        for line in index:
            name, length = line.split("\t")[:2]
            if name in _AUTOSOMES:
                total += int(length)
    query = ["bcftools", "query", "-f", "%CHROM\t%POS\t%END\t[%GT\t%MIN_DP]\n"]
    covered = 0
    # Only a few chromosomes hold a copy: every other line skips the comparison.
    holding = {chrom for chrom, _, _ in copies}
    # Bases at each depth as written; `.` is a variant record's.
    depths, copy_depths = Counter[str](), Counter[str]()
    # What bcftools says can quote the file, and nothing shows it: it is kept nowhere.
    with subprocess.Popen(
        [*query, str(gvcf)],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        stdin=subprocess.DEVNULL,
        text=True,
    ) as tool:
        assert tool.stdout is not None
        for line in tool.stdout:
            chrom, pos, last, gt, depth = line.rstrip("\n").split("\t")
            if chrom not in _AUTOSOMES:
                continue
            start, end = int(pos) - 1, int(last)
            depths[depth] += end - start
            if chrom in holding:
                for inside in _overlaps(chrom, start, end, copies):
                    copy_depths[depth] += inside
            if "." in gt or (depth != "." and int(depth) < min_dp):
                continue
            covered += end - start
        if tool.wait():
            raise ToolFailed(tool.returncode, tool.args)
    typical = _median(depths, total)
    shared = _median(copy_depths, sum(end - start for _, start, end in copies))
    return covered / total if total else 0.0, shared / typical if typical else 0.0


def _overlaps(
    chrom: str, start: int, end: int, intervals: Iterable[Interval]
) -> Iterator[int]:
    """How many bases of [`start`, `end`) on `chrom` each of `intervals` holds, if any."""
    for contig, first, last in intervals:
        if contig == chrom and first < end and start < last:
            yield min(end, last) - max(start, first)


def _median(bases: Counter[str], length: int) -> int:
    """The median depth of `length` bases, `bases` of them at each depth written; those
    under a variant record (`.`) are left out, and those under no record have depth 0."""
    known = {int(depth): n for depth, n in bases.items() if depth != "."}
    known[0] = known.get(0, 0) + max(length - bases.total(), 0)
    seen, half = 0, sum(known.values()) / 2
    for depth in sorted(known):
        seen += known[depth]
        if seen >= half:
            return depth
    return 0


def _mask_covered(source: str, mask: Sequence[Interval]) -> float:
    """The share of `mask`'s bases on chr1-22, X and Y (where the files behind
    `MASK_COVERED_MAX` were read) under a record of `source` whose REF is a real base; a
    block that starts before an interval and runs into it covers it."""
    mask = [i for i in mask if i[0] in _PRIMARY]
    reaching = " || ".join(
        f'(CHROM="{chrom}" && POS<={end} && INFO/END>{start})'
        for chrom, start, end in mask
    )
    listed = ["bcftools", "query", "-i", f"{_touches(mask)} || {reaching}"]
    covered = 0
    for line in run_tool(
        [*listed, "-f", "%CHROM\t%POS\t%END\t%REF\n", source]
    ).splitlines():
        chrom, pos, last, ref = line.split("\t")
        if not ref.upper().startswith("N"):
            covered += sum(_overlaps(chrom, int(pos) - 1, int(last), mask))
    return covered / sum(end - start for _, start, end in mask)


def _touches(mask: Iterable[Interval]) -> str:
    """A record that touches a base of `mask` (0-based, half-open), as a bcftools
    expression: one that starts there, or whose REF reaches there. A reference block's
    REF is its first base, so a block is judged by where it starts."""
    return " || ".join(
        f'(CHROM="{chrom}" && POS<={end} && POS+strlen(REF)>{start + 1})'
        for chrom, start, end in mask
    )


def _piped(first: list[str], second: list[str]) -> str:
    """`first`'s output read by `second`, and what `second` writes; `ToolFailed` names
    the command that failed. What either says is kept nowhere: it can quote the file."""
    require(first[0])
    null = subprocess.DEVNULL
    with subprocess.Popen(
        first, stdin=null, stdout=subprocess.PIPE, stderr=null
    ) as head:
        tail = subprocess.run(
            second,
            stdin=head.stdout,
            stdout=subprocess.PIPE,
            stderr=null,
            text=True,
            check=False,
        )
        assert head.stdout is not None
        head.stdout.close()  # a `second` that stopped early ends `first` too
    # `first` killed by the closed pipe (a negative status) is `second`'s failure.
    if head.returncode > 0 or not tail.returncode and head.returncode:
        raise ToolFailed(head.returncode, first)
    if tail.returncode:
        raise ToolFailed(tail.returncode, second)
    return tail.stdout


def import_calls(
    accepted: Accepted,
    fasta: Path,
    out: Path,
    *,
    name: str,
    min_dp: int,
    mask: Sequence[Interval] | None = None,
    copies: Sequence[Interval] | None = None,
    threads: int = 2,
) -> Imported:
    """Write `accepted`'s gVCF into the folder `out` as `<name>.g.vcf.gz` and its variant
    records as `<name>.vcf.gz`, both indexed, and measure the gVCF written
    (`Imported`). The sample is renamed `name`; `1`-style contigs become `chr1`-style;
    records on a contig `fasta` does not have are left out; a header without contig
    lengths takes them from `fasta`'s index, and one that does not declare RefCall or
    NoCall is given the declaration. Genotypes, qualities and depths are copied
    as written, but for one rule: a record under another filter than PASS, RefCall and
    NoCall holds no genotype a run may read, and is written as a no-call (GT `./.`,
    FILTER `NoCall`). For a variant record that is any other filter (DeepVariant's
    headers declare `LowQual`) and, past the records the gate read, none (`.`); for a
    reference block, which is written with none, any other. The reader, which stops at
    such a filter in a run from reads and never looks at a block's, then gives the
    record's position, every base it spans and an allele that deletes it as unknown.
    Those records are counted by bcftools on the same contigs under the same expression,
    in a pass of its own, before they are rewritten. bcftools writes `PASS` on a block's
    empty FILTER in the filter's pass; no step reads a block's.

    `fasta` has N where GRCh38 falsely duplicates a region (`mask`, the committed
    intervals when None), and a file called without that mask holds records there. A
    record that touches a masked base (`_touches`) is left out before anything else and
    counted: the lab reads no such base, and `bcftools norm`, which the reader and VEP's
    input run against `fasta`, stops at each. A block that starts before the mask and
    ends in it is kept whole; one that starts in it is left out whole, so the bases
    after the mask that it covered have no record.

    The file was called without the mask (`unmasked`) when, from DeepVariant, one of those
    records has a REF that is not N: DeepVariant writes a record on every base. DRAGEN
    does not, and writes a few at a mask's edge, so its file counts as masked only by two
    proofs: `_mask_covered` is at most `MASK_COVERED_MAX`, and the depth of `copies` (the
    true copies whose reads a false one shares; the committed ones when None) at least
    `COPY_DEPTH_MIN` of the autosomes'. Either missing leaves those regions unknown.

    From a DRAGEN file only the fields a run reads are copied (`_KEPT`), and a genotype
    that calls the allele DRAGEN did not see is a no-call in the variant records too.

    Raises `ToolFailed` when a bcftools command fails, and `CallsRefused` when a variant
    record written still has a REF `fasta` does not have: the check the later steps run
    (`bcftools norm`), run here, so the file is refused in one line and at once."""
    gvcf, vcf = out / f"{name}.g.vcf.gz", out / f"{name}.vcf.gz"
    with Path(f"{fasta}.fai").open() as index:
        known = [line.split("\t")[:2] for line in index]
    contigs = {contig for contig, _ in known}
    mask = [i for i in (load_mask() if mask is None else mask) if i[0] in contigs]
    masked = _touches(mask)
    copies = load_correct_copies() if copies is None else copies
    dragen = accepted.caller == DRAGEN
    filtered = _filtered(accepted.caller)
    with tempfile.TemporaryDirectory(prefix=".import-", dir=out) as scratch:
        work = Path(scratch)
        source = as_argument(accepted.path)
        to_file = ["--no-version", "--threads", str(threads), "-Oz", "-o"]
        # bcftools refuses an expression (`_filtered`) that names a filter the header does
        # not declare. Only a file that needs one of the edits pays for this pass.
        edits = ["-x", _KEPT] if dragen else []
        said = run_tool(["bcftools", "view", "--no-version", "-h", source])
        if any(f"##FILTER=<ID={name}," not in said for name in _NAMED):
            declared = work / "filters.txt"  # one the header has keeps its own line
            declared.write_text(
                "".join(
                    f'##FILTER=<ID={name},Description="{accepted.caller}: {name}">\n'
                    for name in _NAMED
                )
            )
            edits += ["-h", str(declared)]
        if accepted.contigs == "plain":
            names = work / "contigs.txt"
            plain = {str(n): f"chr{n}" for n in range(1, 23)}
            plain |= {"X": "chrX", "Y": "chrY", "MT": "chrM", "M": "chrM"}
            names.write_text("".join(f"{old}\t{new}\n" for old, new in plain.items()))
            edits += ["--rename-chrs", str(names)]
        if edits:
            edited = work / "edited.g.vcf.gz"
            run_tool(["bcftools", "annotate", *edits, *to_file, str(edited), source])
            source = str(edited)
        # Only the reference's contigs: a file aligned to a reference with decoys or
        # alternate contigs holds records no step can place.
        copied = work / "copied.g.vcf.gz"
        whole = work / "contigs.tsv"  # a file: a contig's name may hold `:` or `,`
        whole.write_text("".join(f"{c}\t1\t{length}\n" for c, length in known))
        select = ["bcftools", "view", "--no-version", "-T", str(whole)]
        in_mask, unmasked = 0, False
        if masked:
            # The REF alleles of the records in the mask, a block's one base each.
            listed = ["bcftools", "query", "-i", masked, "-f", "%REF\n", source]
            refs = run_tool(listed).splitlines()
            in_mask = len(refs)
            unmasked = (
                _mask_covered(source, mask) > MASK_COVERED_MAX
                if dragen
                else any(not ref.upper().startswith("N") for ref in refs)
            )
            select += ["-e", masked]
        # As text: a header that declares no contig cannot be written as BCF.
        select += ["-Ov", source]
        # Both read the records `select` keeps, so the count is of what is rewritten.
        # One character a record: nothing of the person's is read into memory.
        count = ["bcftools", "query", "-i", filtered, "-f", "x\n", "-"]
        made_no_call = len(_piped(select, count).splitlines())
        kept = ["bcftools", "filter", "-e", filtered, "-s", "NoCall", "-S", "."]
        _piped(select, [*kept, *to_file, str(copied), "-"])
        sample = work / "sample.txt"
        sample.write_text(f"{name}\n")
        header = ["bcftools", "reheader", "-s", str(sample), "--fai", f"{fasta}.fai"]
        run_tool([*header, "-o", str(gvcf), str(copied)])
    run_tool(["bcftools", "index", "-t", str(gvcf)])
    to_vcf = ["--no-version", "--threads", str(threads), "-Oz", "-o", str(vcf)]
    # The filter is judged before `-A` trims: a block is the record whose one ALT is the
    # caller's symbol.
    trim = ["bcftools", "view", "-A", "-e"]
    trim += [f'N_ALT=1 && ALT="{BLOCKS[accepted.caller]}"']
    if dragen:
        # `1/2` that calls the unseen allele is `1/.` once that is trimmed: half a call.
        half = ["bcftools", "filter", "-e", 'GT~"[.]"', "-s", "NoCall", "-S", "."]
        _piped([*trim, "--no-version", "-Ou", str(gvcf)], [*half, *to_vcf, "-"])
    else:
        run_tool([*trim, *to_vcf, str(gvcf)])
    run_tool(["bcftools", "index", "-t", str(vcf)])
    try:
        check = ["bcftools", "norm", "--no-version", "-f", str(fasta), "-c", "e"]
        run_tool([*check, "-Ou", "-o", os.devnull, str(vcf)])
    except ToolFailed as e:
        for written in (gvcf, vcf):
            written.unlink()
            Path(f"{written}.tbi").unlink()
        raise CallsRefused(
            f"{accepted.path}: a REF base past its first records is not the"
            " reference's, so not a GRCh38 file as its caller wrote it (lifted over, or"
            f" edited); {_FROM_READS}"
        ) from e
    covered, copy_depth = _measure(gvcf, fasta, min_dp, copies)
    if dragen and mask:
        unmasked = unmasked or copy_depth < COPY_DEPTH_MIN
    return Imported(gvcf, vcf, covered, made_no_call, in_mask, unmasked)


def judge_whole_genome(
    path: Path,
    covered: float,
    metrics: Mapping[str, float],
    qc: QcThresholds,
    *,
    floor: float,
    min_dp: int,
) -> None:
    """Refuse (`CallsRefused`) a file of calls that is not one whole germline genome:
    one whose called bases cover less than `floor` of the autosomes (an exome, a panel, a
    file with regions removed), or whose Ti/Tv or het/hom (`qc.vcf_stats`) falls outside
    `qc`'s bounds. The gate's first records cannot show either."""
    if covered < floor:
        raise CallsRefused(
            f"{path}: its calls cover {covered:.1%} of the autosomes at {min_dp} reads or"
            f" more, and a whole genome's cover at least {floor:.0%}: an exome, a panel"
            " or a filtered file, not one whole germline genome"
        )
    if failed := judge(dict(metrics), qc):
        raise CallsRefused(
            f"{path}: not one whole germline genome by its calls: {'; '.join(failed)}"
        )
