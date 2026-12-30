"""A delivered BAM or CRAM read back into the FASTQ pair its reads came from: which records
become reads, what is refused before the hours of work, and the run's cached step. Every
read here is invented: random bases under DNBSEQ-T7-shaped names over the mini reference."""

import gzip
import random
import shutil
from collections.abc import Iterator, Sequence
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pysam
import pytest
from fixtures.grch38_mini import (
    QUALITIES,
    READ,
    bwa_index,
    read_name,
    write_fastq_pair,
    write_reference,
)

from genokeeper import calibrate, pipeline, reads
from genokeeper.align import align
from genokeeper.calibrate import tables
from genokeeper.calibrate.tables import SAME_MEASURE
from genokeeper.cli import main
from genokeeper.config import IlluminaBounds, Paths, load_grading
from genokeeper.pipeline import RunRefused
from genokeeper.reads import ReadsRefused, check_reads, counts, fastq_counts, to_fastq

_COMPLEMENT = str.maketrans("ACGT", "TGCA")
PAIRED, PROPER, UNMAPPED, MATE_UNMAPPED, REVERSE, MATE_REVERSE = 1, 2, 4, 8, 16, 32
READ1, READ2, SECONDARY, QC_FAIL, DUPLICATE, SUPPLEMENTARY = (
    64,
    128,
    256,
    512,
    1024,
    2048,
)
ILLUMINA = "A00123:45:HXXXXXXXX:1:1101:{i}:1000"


@pytest.fixture(scope="module")
def fasta(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The mini reference with its bwa index, built once; read only."""
    return bwa_index(write_reference(tmp_path_factory.mktemp("reads") / "mini.fa"))


class Reads:
    """Invented records for one file, and each read as the sequencer wrote it (`first`,
    `second`: name to bases and qualities), which is what must come back."""

    def __init__(self, *, seed: int = 73) -> None:
        self.rng = random.Random(seed)
        self.records: list[dict[str, Any]] = []
        self.first: dict[str, tuple[str, str]] = {}
        self.second: dict[str, tuple[str, str]] = {}

    def _read(self, qualities: str = QUALITIES) -> tuple[str, str]:
        bases = "".join(self.rng.choice("ACGT") for _ in range(READ))
        return bases, "".join(self.rng.choice(qualities) for _ in range(READ))

    def _add(
        self, name: str, flag: int, pos: int | None, seq: str, qual: str, **kw: Any
    ):
        self.records.append(
            {"name": name, "flag": flag, "pos": pos, "seq": seq, "qual": qual, **kw}
        )

    def pair(
        self,
        i: int,
        *,
        name: str | None = None,
        flags: int = 0,
        mapped: bool = True,
        oq: bool = False,
        qualities: str = QUALITIES,
        hard_clip: bool = False,
    ) -> str:
        """Read 1 forward and read 2 on the reverse strand (stored reverse-complemented,
        its qualities reversed), as an aligner writes a pair. `oq` stores other qualities
        and keeps the sequencer's in `OQ`; `hard_clip` cuts 30 bases off read 1's primary
        record, as a hard-clipping pipeline does."""
        name = name or read_name(i)
        (seq1, qual1), (seq2, qual2) = self._read(qualities), self._read(qualities)
        self.first[name], self.second[name] = (seq1, qual1), (seq2, qual2)
        pos = 100 + 50 * i if mapped else None
        base = PAIRED | flags | (PROPER if mapped else UNMAPPED | MATE_UNMAPPED)
        stored2 = (
            (seq2.translate(_COMPLEMENT)[::-1], qual2[::-1])
            if mapped
            else (seq2, qual2)
        )
        both = [
            (READ1 | (MATE_REVERSE if mapped else 0), seq1, qual1),
            (READ2 | (REVERSE if mapped else 0), *stored2),
        ]
        for extra, seq, qual in both:
            tags = [("OQ", qual)] if oq else []
            cigar = f"{READ}M"
            if hard_clip and extra & READ1:
                seq, qual, cigar = seq[30:], qual[30:], f"30H{READ - 30}M"
            self._add(
                name,
                base | extra,
                pos,
                seq,
                "I" * len(qual) if oq else qual,
                cigar=cigar if mapped else None,
                tags=tags,
            )
        return name

    def extra(
        self, name: str, flag: int, *, bases: int = READ, cigar: str | None = None
    ):
        """One more record under `name` that is no read of its own: a secondary or
        supplementary alignment of read 1."""
        seq, qual = self._read()
        self._add(
            name,
            PAIRED | READ1 | flag,
            700,
            seq[:bases],
            qual[:bases],
            cigar=cigar or f"{bases}M",
            tags=[],
        )

    def orphan(self, i: int) -> str:
        """Read 1 of a pair whose mate is not in the file."""
        name = read_name(i)
        seq, qual = self._read()
        self._add(
            name, PAIRED | READ1 | MATE_UNMAPPED, 900, seq, qual, cigar=f"{READ}M"
        )
        return name

    def single(self, i: int) -> str:
        """A read of a single-end run: no pairing flag at all."""
        name = read_name(i)
        seq, qual = self._read()
        self._add(name, 0, 950, seq, qual, cigar=f"{READ}M")
        return name

    def write(
        self,
        path: Path,
        fasta: Path,
        *,
        samples: Sequence[str] = ("invented",),
        programs: Sequence[str | tuple[str, str]] = (),
    ) -> Path:
        """The records, coordinate-sorted with the unmapped last, as a BAM or (by the
        suffix) a CRAM compressed against `fasta`."""
        with pysam.FastaFile(str(fasta)) as ref:
            contigs = [
                {"SN": n, "LN": ln} for n, ln in zip(ref.references, ref.lengths)
            ]
        header = {
            "HD": {"VN": "1.6", "SO": "coordinate"},
            "SQ": contigs,
            "RG": [
                {"ID": f"rg{n}", "SM": sample, "PL": "ILLUMINA"}
                for n, sample in enumerate(samples)
            ],
            "PG": [
                {"ID": program, "PN": program}
                if isinstance(program, str)
                else {"ID": program[0], "PN": program[0], "CL": program[1]}
                for program in programs
            ],
        }
        cram = path.suffix == ".cram"
        kw: dict[str, Any] = {"reference_filename": str(fasta)} if cram else {}
        path.parent.mkdir(parents=True, exist_ok=True)
        with pysam.AlignmentFile(
            str(path), "wc" if cram else "wb", header=header, **kw
        ) as f:
            order = sorted(
                self.records, key=lambda r: (r["pos"] is None, r["pos"] or 0)
            )
            for r in order:
                a = pysam.AlignedSegment(f.header)
                a.query_name, a.flag = r["name"], r["flag"]
                mapped = r["pos"] is not None
                a.reference_id = 0 if mapped else -1
                a.reference_start = r["pos"] if mapped else -1
                a.mapping_quality = 60 if mapped else 0
                a.cigarstring = r.get("cigar")
                a.query_sequence = r["seq"]
                a.query_qualities = pysam.qualitystring_to_array(r["qual"])
                a.next_reference_id = a.reference_id
                a.next_reference_start = a.reference_start
                for tag, value in r.get("tags", []):
                    a.set_tag(tag, value)
                f.write(a)
        return path


def _fastq(path: Path) -> dict[str, tuple[str, str]]:
    """Name to (bases, qualities) of a gzipped FASTQ; a name met twice fails the test."""
    found: dict[str, tuple[str, str]] = {}
    for name, seq, qual in _records(path):
        assert name not in found, f"{name} twice in {path.name}"
        found[name] = (seq, qual)
    return found


def _records(path: Path) -> Iterator[tuple[str, str, str]]:
    with gzip.open(path, "rt") as f:
        lines = f.read().splitlines()
    for i in range(0, len(lines), 4):
        yield lines[i].removeprefix("@"), lines[i + 1], lines[i + 3]


def _good(
    tmp_path: Path, fasta: Path, suffix: str = "bam", **kw: Any
) -> tuple[Path, Reads]:
    made = Reads()
    for i in range(8):
        made.pair(i)
    return made.write(tmp_path / "delivered" / f"reads.{suffix}", fasta, **kw), made


def _reference(suffix: str, fasta: Path) -> Path | None:
    return fasta if suffix == "cram" else None


# --- which records become reads -----------------------------------------------------------


@pytest.mark.tools
@pytest.mark.parametrize("suffix", ["bam", "cram"])
def test_every_read_comes_back_once_as_the_sequencer_wrote_it(
    tmp_path: Path, fasta: Path, suffix: str
) -> None:
    """A reverse-strand read is turned back, a duplicate and a QC-fail read are kept, an
    unmapped pair is kept, `OQ` qualities replace recalibrated ones, and a secondary or a
    hard-clipped supplementary record adds no read: both files hold each name once, in one
    order, with the bases and qualities the sequencer wrote."""
    made = Reads()
    for i in range(4):
        made.pair(i)
    made.pair(4, flags=DUPLICATE)
    made.pair(5, flags=QC_FAIL, mapped=False)
    split = made.pair(6)
    made.extra(split, SECONDARY)
    made.extra(split, SUPPLEMENTARY, bases=40, cigar="60H40M")
    made.pair(7, oq=True)
    source = made.write(tmp_path / f"reads.{suffix}", fasta)
    reference = _reference(suffix, fasta)
    out = tmp_path / "pair"
    pair = (out / "reads_1.fq.gz", out / "reads_2.fq.gz")
    assert to_fastq(source, reference, pair, threads=2) == pair
    assert _fastq(pair[0]) == made.first
    assert _fastq(pair[1]) == made.second
    assert [r[0] for r in _records(pair[0])] == [r[0] for r in _records(pair[1])]
    assert (
        fastq_counts(pair)
        == counts(source, reference, threads=2)
        == (2 * len(made.first), 2 * len(made.first) * READ)
    )
    assert sorted(p.name for p in out.iterdir()) == ["reads_1.fq.gz", "reads_2.fq.gz"]


@pytest.mark.tools
def test_reads_bwa_aligned_come_back_by_content(tmp_path: Path, fasta: Path) -> None:
    """The pair written back from an alignment of a FASTQ pair is that pair by content,
    from the run's own CRAM and from a BAM of it: every name with its bases and qualities
    in the file of its mate number (bwa drops the `/1` and `/2`)."""
    fq1, fq2 = write_fastq_pair(tmp_path, fasta)
    cram = tmp_path / "aligned" / "sample.cram"
    cram.parent.mkdir()
    align(fq1, fq2, fasta, cram, sample="sample", threads=2)
    bam = tmp_path / "aligned" / "sample.bam"
    pysam.view("-b", "-T", str(fasta), "-o", str(bam), str(cram), catch_stdout=False)
    delivered = [
        {name[:-2]: read for name, read in _fastq(fq).items()} for fq in (fq1, fq2)
    ]
    assert len(delivered[0]) == 400
    for source, reference in ((cram, fasta), (bam, None)):
        out = tmp_path / f"from-{source.suffix[1:]}"
        pair = to_fastq(
            source, reference, (out / "x_1.fq.gz", out / "x_2.fq.gz"), threads=2
        )
        assert [_fastq(p) for p in pair] == delivered


@pytest.mark.tools
def test_a_read_without_its_mate_makes_the_counts_differ(
    tmp_path: Path, fasta: Path
) -> None:
    """A read whose mate is not in the file and a single-end read are in neither FASTQ, so
    the pair's counts fall short of the file's: what the run's step refuses on."""
    made = Reads()
    made.pair(0)
    made.orphan(1)
    made.single(2)
    bam = made.write(tmp_path / "reads.bam", fasta)
    out = tmp_path / "pair"
    pair = to_fastq(bam, None, (out / "x_1.fq.gz", out / "x_2.fq.gz"), threads=2)
    assert fastq_counts(pair) == (2, 2 * READ)
    assert counts(bam, None, threads=2) == (4, 4 * READ)


# --- refused before the work --------------------------------------------------------------


@pytest.mark.tools
@pytest.mark.parametrize("suffix", ["bam", "cram"])
def test_a_whole_t7_file_passes_the_checks(
    tmp_path: Path, fasta: Path, suffix: str
) -> None:
    source, _ = _good(tmp_path, fasta, suffix)
    check_reads(source, _reference(suffix, fasta))


@pytest.mark.tools
def test_a_file_name_that_begins_with_a_dash_is_read_as_a_file(
    tmp_path: Path, fasta: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """samtools would read `-ox.bam` as its option `-o` and the file as missing."""
    source, _ = _good(tmp_path, fasta)
    monkeypatch.chdir(source.parent)
    source.rename("-ox.bam")
    typed = Path("-ox.bam")

    check_reads(typed)
    out = (tmp_path / "1.fq.gz", tmp_path / "2.fq.gz")
    to_fastq(typed, None, out, threads=1)

    assert counts(typed, None, threads=1) == fastq_counts(out)
    assert not Path("x.bam").exists()


@pytest.mark.tools
def test_a_reference_name_that_begins_with_a_dash_is_read_as_a_file(
    tmp_path: Path, fasta: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """samtools would read `-oKEPT.fa` as its option `-o`, and write over `KEPT.fa`."""
    source, _ = _good(tmp_path, fasta, "cram")
    monkeypatch.chdir(source.parent)
    shutil.copy(fasta, "-oKEPT.fa")
    kept = Path("KEPT.fa")
    kept.write_text("a file the person already had\n")
    typed = Path("-oKEPT.fa")

    check_reads(source, typed)
    out = (tmp_path / "1.fq.gz", tmp_path / "2.fq.gz")
    to_fastq(source, typed, out, threads=1)

    assert counts(source, typed, threads=1) == fastq_counts(out)
    assert kept.read_text() == "a file the person already had\n"


@pytest.mark.tools
def test_a_file_that_is_neither_bam_nor_cram_is_refused(tmp_path: Path) -> None:
    text = tmp_path / "reads.bam"
    text.write_text("@HD\tVN:1.6\n")
    with pytest.raises(ReadsRefused, match="neither a BAM nor a CRAM"):
        check_reads(text)


def test_a_vcf_given_as_reads_is_sent_to_its_flag(tmp_path: Path) -> None:
    vcf = tmp_path / "calls.g.vcf"
    vcf.write_text("##fileformat=VCFv4.2\n")
    with pytest.raises(ReadsRefused) as refused:
        check_reads(vcf)
    assert str(refused.value) == (
        f"{vcf}: a VCF file, not a BAM or CRAM; pass a GRCh38 gVCF from DeepVariant or DRAGEN to"
        " genokeeper run as --gvcf"
    )


@pytest.mark.tools
def test_a_file_cut_short_is_refused(tmp_path: Path, fasta: Path) -> None:
    source, _ = _good(tmp_path, fasta)
    cut = tmp_path / "cut.bam"
    cut.write_bytes(source.read_bytes()[:-28])  # without BGZF's end-of-file block
    with pytest.raises(ReadsRefused, match="cut short or damaged") as refused:
        check_reads(cut)
    assert "\n" not in str(refused.value)


@pytest.mark.tools
def test_two_samples_are_refused(tmp_path: Path, fasta: Path) -> None:
    source, _ = _good(tmp_path, fasta, samples=("one", "two"))
    with pytest.raises(ReadsRefused, match="read groups name 2 samples"):
        check_reads(source)


@pytest.mark.tools
def test_a_cram_with_another_reference_is_refused(tmp_path: Path, fasta: Path) -> None:
    """The same contig names over other sequence: refused on the header's M5 before any
    read is decoded, naming the contig."""
    source, _ = _good(tmp_path, fasta, "cram")
    other = write_reference(tmp_path / "other" / "mini.fa", seed=39)
    with pytest.raises(ReadsRefused, match="chr1.*is not the sequence") as refused:
        check_reads(source, other)
    assert "\n" not in str(refused.value)


@pytest.mark.tools
def test_a_cram_is_decoded_against_the_given_fasta_alone(
    tmp_path: Path, fasta: Path
) -> None:
    """A FASTA that lacks the CRAM's contigs is refused although the CRAM's header still
    points (`UR`) at the FASTA it was written with, which samtools would follow by itself:
    no other source of the reference is ever asked, a local path or a server."""
    source, _ = _good(tmp_path, fasta, "cram")
    assert f"UR:{fasta}" in str(pysam.AlignmentFile(str(source), "rc").header)
    renamed = tmp_path / "renamed.fa"
    renamed.write_text(fasta.read_text().replace(">chr", ">contig"))
    pysam.faidx(str(renamed))
    with pytest.raises(ReadsRefused, match="has no sequence chr1"):
        check_reads(source, renamed)


def _stale_index(tmp_path: Path, fasta: Path) -> tuple[Path, Path]:
    """A CRAM whose own reference (its header's `UR`) is gone, and a FASTA of the same
    sequences whose `.fai` beside it is another file's, as a FASTA replaced under an old
    index has: samtools reading that index finds no contig of the CRAM in the FASTA and
    turns to `REF_PATH` and `UR`."""
    written = tmp_path / "written" / "mini.fa"
    written.parent.mkdir()
    shutil.copy(fasta, written)
    pysam.faidx(str(written))
    source, _ = _good(tmp_path, written, "cram")
    shutil.rmtree(written.parent)
    given = tmp_path / "given" / "mini.fa"
    given.parent.mkdir()
    shutil.copy(fasta, given)
    Path(f"{given}.fai").write_text("another\t100\t9\t60\t61\n")
    return source, given


@pytest.mark.tools
def test_a_stale_index_beside_the_fasta_sends_samtools_nowhere_else(
    tmp_path: Path, fasta: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The given FASTA is the only source of the reference: its sequences are indexed
    afresh for the run, so an index beside it that lacks the contigs cannot turn samtools
    to `REF_PATH`, a cache or the header's `UR`, and nothing is written beside the file."""
    monkeypatch.setenv("REF_PATH", str(tmp_path / "no-such-store" / "%s"))
    monkeypatch.setenv("REF_CACHE", str(tmp_path / "no-such-cache" / "%s"))
    source, given = _stale_index(tmp_path, fasta)
    before = sorted(p.name for p in given.parent.iterdir())
    check_reads(source, given)
    paths = _paths(tmp_path)
    pair = pipeline.reads_step(paths, source, given, threads=2)
    made = Reads()
    for i in range(8):
        made.pair(i)
    assert _fastq(pair[0]) == made.first
    assert _fastq(pair[1]) == made.second
    assert sorted(p.name for p in given.parent.iterdir()) == before
    assert Path(f"{given}.fai").read_text().startswith("another")


@pytest.mark.tools
def test_a_fasta_samtools_cannot_index_is_named(tmp_path: Path, fasta: Path) -> None:
    """A FASTA under plain gzip has every sequence but cannot be indexed: the line names
    the FASTA and what to do, not the CRAM."""
    source, _ = _good(tmp_path, fasta, "cram")
    packed = tmp_path / "packed" / "mini.fa.gz"
    packed.parent.mkdir()
    with gzip.open(packed, "wt") as f:
        f.write(fasta.read_text())
    with pytest.raises(ReadsRefused, match=r"mini\.fa\.gz.*cannot index.*bgzip"):
        check_reads(source, packed)


@pytest.mark.tools
@pytest.mark.parametrize("suffix", ["bam", "cram"])
def test_another_platform_is_refused_by_its_first_reads(
    tmp_path: Path, fasta: Path, suffix: str
) -> None:
    """The platform gate reads the file's own first reads, whatever its `@RG PL` says."""
    made = Reads()
    for i in range(8):
        made.pair(i, name=ILLUMINA.format(i=i))
    source = made.write(tmp_path / f"reads.{suffix}", fasta)
    with pytest.raises(ReadsRefused, match="Illumina reads"):
        check_reads(source, _reference(suffix, fasta))


@pytest.mark.tools
def test_binned_qualities_are_refused(tmp_path: Path, fasta: Path) -> None:
    made = Reads()
    for i in range(8):
        made.pair(i, qualities="#+5?")
    with pytest.raises(ReadsRefused, match="4 base quality levels"):
        check_reads(made.write(tmp_path / "reads.bam", fasta))


@pytest.mark.tools
def test_single_end_reads_are_refused(tmp_path: Path, fasta: Path) -> None:
    made = Reads()
    made.pair(0)
    made.single(1)
    with pytest.raises(ReadsRefused, match="1 of its first 3 reads are not paired"):
        check_reads(made.write(tmp_path / "reads.bam", fasta))


@pytest.mark.tools
def test_a_hard_clipped_read_is_refused(tmp_path: Path, fasta: Path) -> None:
    """A primary record that lost bases to a hard clip cannot give its read back; a
    hard-clipped supplementary record loses nothing and passes."""
    made = Reads()
    split = made.pair(0)
    made.extra(split, SUPPLEMENTARY, bases=40, cigar="60H40M")
    check_reads(made.write(tmp_path / "split.bam", fasta))
    made.pair(1, hard_clip=True)
    with pytest.raises(ReadsRefused, match="hard-clipped"):
        check_reads(made.write(tmp_path / "clipped.bam", fasta))


@pytest.mark.tools
def test_recalibrated_qualities_need_the_originals(tmp_path: Path, fasta: Path) -> None:
    """A header that names base quality recalibration is refused unless every read keeps
    the sequencer's qualities in `OQ`; then those are what the gate judges and what is
    written (the stored ones here have one level, which the gate would refuse)."""
    made = Reads()
    for i in range(8):
        made.pair(i)
    recalibrated = made.write(
        tmp_path / "bqsr.bam", fasta, programs=["bwa", "GATK ApplyBQSR"]
    )
    with pytest.raises(
        ReadsRefused,
        match="recalibrated.*GATK ApplyBQSR.*OQ.*pass the run's FASTQ.*or a file that kept",
    ):
        check_reads(recalibrated)
    kept = Reads()
    for i in range(8):
        kept.pair(i, oq=True)
    check_reads(kept.write(tmp_path / "oq.bam", fasta, programs=["GATK ApplyBQSR"]))


@pytest.mark.tools
def test_a_path_or_command_line_that_spells_bqsr_is_not_recalibration(
    tmp_path: Path, fasta: Path
) -> None:
    """Recalibration is read from the program a header line names, never from a path: not
    the file's own name, which samtools would write into a header line of its own, and not
    an aligner's command line."""
    made = Reads()
    for i in range(8):
        made.pair(i)
    aligned = (
        "bwa",
        "bwa mem -R @RG\\tID:bqsr-free /data/no-bqsr/ref.fa my-nobqsr_1.fq.gz",
    )
    check_reads(made.write(tmp_path / "my-nobqsr-run.bam", fasta, programs=[aligned]))


@pytest.mark.tools
@pytest.mark.parametrize(
    "program",
    [
        ("GATK PrintReads", "-T PrintReads -BQSR recal.table -I in.bam"),
        ("MegaBOLT", "MegaBOLT --type full --run-bqsr 1 --outputdir /data/out"),
        ("gatk", "java -jar /opt/gatk.jar ApplyBQSR -I in.bam -O out.bam"),
        ("picard-like", "tool INPUT=in.bam BQSR=recal.table"),
    ],
)
def test_recalibration_named_only_in_a_command_line_is_seen(
    tmp_path: Path, fasta: Path, program: tuple[str, str]
) -> None:
    """The step named as an option or a program word of a command line, where the
    program's own name says nothing: GATK 3's `PrintReads -BQSR`, a pipeline's
    `--run-bqsr`, a wrapper that runs `ApplyBQSR`, a `KEY=value` option."""
    made = Reads()
    for i in range(8):
        made.pair(i)
    with pytest.raises(ReadsRefused, match=f"recalibrated.*{program[0]}"):
        check_reads(made.write(tmp_path / "named.bam", fasta, programs=[program]))


# --- the run's step -----------------------------------------------------------------------


def _paths(tmp_path: Path) -> Paths:
    return Paths(
        repo=tmp_path,
        raw=tmp_path / "raw",
        reports=tmp_path / "reports",
        lab=tmp_path / "lab",
    )


def _cache(paths: Paths) -> list[Path]:
    """What the step has left under `work/reads`."""
    return sorted((paths.reports / "work" / "reads").glob("*"))


@pytest.mark.tools
@pytest.mark.parametrize("suffix", ["bam", "cram"])
def test_the_step_writes_the_pair_once(
    tmp_path: Path, fasta: Path, monkeypatch: pytest.MonkeyPatch, suffix: str
) -> None:
    """The pair is built under `work/reads/<key>/` and a second run reuses it without
    reading the file again; a CRAM converted once needs no `--reference` after."""
    source, made = _good(tmp_path, fasta, suffix)
    paths = _paths(tmp_path)
    pair = pipeline.reads_step(paths, source, _reference(suffix, fasta), threads=2)
    assert [p.name for p in pair] == ["reads_1.fq.gz", "reads_2.fq.gz"]
    assert pair[0].parent == pair[1].parent == _cache(paths)[0]
    assert _fastq(pair[0]) == made.first
    assert _fastq(pair[1]) == made.second

    def never(*_a: object, **_k: object) -> None:
        raise AssertionError("the cached pair was not reused")

    monkeypatch.setattr(reads, "to_fastq", never)
    monkeypatch.setattr(reads, "counts", never)
    assert pipeline.reads_step(paths, source, None, threads=2) == pair
    # Neither does an upgrade to a samtools that writes the same.
    installed = pipeline._tool_version("samtools")
    monkeypatch.setitem(SAME_MEASURE, "samtools", {"9.9": installed})
    monkeypatch.setattr(pipeline, "_tool_version", lambda _tool: "9.9")
    assert pipeline.reads_step(paths, source, None, threads=2) == pair


@pytest.mark.tools
def test_a_cram_not_yet_converted_needs_its_reference(
    tmp_path: Path, fasta: Path
) -> None:
    """Refused by the check, in seconds and before the file is hashed, while the lab holds
    no converted pair; the step refuses too, for a lab that holds another file's."""
    source, _ = _good(tmp_path, fasta, "cram")
    paths = _paths(tmp_path)
    with pytest.raises(RunRefused, match="--reference"):
        pipeline.checked_reads(paths, source, None)
    assert not (paths.reports / "work").exists()
    with pytest.raises(RunRefused, match="--reference"):
        pipeline.reads_step(paths, source, None, threads=2)
    assert _cache(paths) == []


def test_a_run_from_reads_needs_seqtk_before_it_converts(
    tmp_path: Path, fasta: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The pair is counted with seqtk after the hours of conversion: without it the run is
    refused at the check, naming the tool."""
    source, _ = _good(tmp_path, fasta)
    which = shutil.which
    monkeypatch.setattr(
        shutil, "which", lambda tool, *a, **k: None if tool == "seqtk" else which(tool)
    )
    with pytest.raises(RunRefused, match="seqtk is not on PATH"):
        pipeline.checked_reads(_paths(tmp_path), source, None)


@pytest.mark.tools
def test_the_step_refuses_a_file_with_reads_missing(
    tmp_path: Path, fasta: Path
) -> None:
    """Past the first reads the checks sample, a read without its mate is found by the
    counts: the run is refused and no pair is kept."""
    made = Reads()
    for i in range(8):
        made.pair(i)
    made.orphan(8)
    source = made.write(tmp_path / "reads.bam", fasta)
    paths = _paths(tmp_path)
    with pytest.raises(RunRefused, match="holds 16 reads.*the file 17"):
        pipeline.reads_step(paths, source, None, threads=2)
    assert _cache(paths) == []


@pytest.mark.tools
def test_the_step_refuses_without_the_disk(
    tmp_path: Path, fasta: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    source, _ = _good(tmp_path, fasta)
    paths = _paths(tmp_path)
    usage = SimpleNamespace(total=10**12, used=10**12 - 10**9, free=10**9)
    monkeypatch.setattr(shutil, "disk_usage", lambda _path: usage)
    monkeypatch.setattr(reads, "to_fastq", lambda *_a, **_k: pytest.fail("converted"))
    with pytest.raises(RunRefused, match="GB free"):
        pipeline.reads_step(paths, source, None, threads=2)
    assert _cache(paths) == []


@pytest.mark.tools
def test_the_reads_align_as_the_fastq_they_came_from(
    tmp_path: Path, fasta: Path
) -> None:
    """A BAM of the FASTQ pair's alignment, read back by the step and aligned again, gives
    the alignment of the FASTQ pair itself, record for record."""
    fq1, fq2 = write_fastq_pair(tmp_path, fasta)
    first = tmp_path / "first" / "sample.cram"
    first.parent.mkdir()
    align(fq1, fq2, fasta, first, sample="sample", threads=2)
    bam = tmp_path / "delivered.bam"
    pysam.view("-b", "-T", str(fasta), "-o", str(bam), str(first), catch_stdout=False)
    pair = pipeline.reads_step(_paths(tmp_path), bam, None, threads=2)
    second = tmp_path / "second" / "sample.cram"
    second.parent.mkdir()
    align(*pair, fasta, second, sample="sample", threads=2)

    def alignments(cram: Path) -> list[tuple[object, ...]]:
        with pysam.AlignmentFile(str(cram), "rc", reference_filename=str(fasta)) as f:
            return sorted(
                (
                    r.query_name,
                    r.flag,
                    r.reference_start,
                    r.cigarstring,
                    r.mapping_quality,
                )
                + (
                    r.query_sequence,
                    tuple(r.query_qualities or ()),
                    r.next_reference_start,
                    r.template_length,
                )
                for r in f
            )

    assert alignments(second) == alignments(first)
    assert len(alignments(first)) >= 800


# --- finding the input --------------------------------------------------------------------


def _touch(folder: Path, *names: str) -> list[Path]:
    folder.mkdir(parents=True, exist_ok=True)
    made = [folder / name for name in names]
    for path in made:
        path.write_bytes(b"")
    return made


def test_a_fastq_pair_in_raw_is_taken_before_a_bam(tmp_path: Path) -> None:
    fq1, fq2, _ = _touch(tmp_path, "a_1.fq.gz", "a_2.fq.gz", "a.bam")
    assert pipeline.delivered(tmp_path) == (fq1, fq2)


@pytest.mark.parametrize("name", ["a.bam", "a.cram"])
def test_the_one_bam_or_cram_in_raw_is_taken_without_fastq(
    tmp_path: Path, name: str
) -> None:
    (source,) = _touch(tmp_path, name)
    assert pipeline.delivered(tmp_path) == source


def test_two_alignment_files_in_raw_are_refused(tmp_path: Path) -> None:
    _touch(tmp_path, "a.bam", "a.cram")
    with pytest.raises(RunRefused, match="2 BAM or CRAM files.*--reads"):
        pipeline.delivered(tmp_path)


def test_an_empty_raw_names_every_input(tmp_path: Path) -> None:
    tmp_path.mkdir(exist_ok=True)
    with pytest.raises(RunRefused) as refused:
        pipeline.delivered(tmp_path)
    assert str(refused.value) == (
        "missing input: expected two FASTQ files (*.fq.gz, *.fastq.gz), one BAM or"
        f" CRAM, or one gVCF (*.g.vcf.gz) in {tmp_path}, found none; name them with"
        " --fastq1 and --fastq2, --reads or --gvcf"
    )


@pytest.mark.parametrize("name", ["a.g.vcf.gz", "a.g.vcf", "a.vcf.gz", "a.vcf"])
def test_the_one_vcf_in_raw_is_taken_without_reads(tmp_path: Path, name: str) -> None:
    """Any VCF, so that the gate says why a plain one is not read."""
    (source,) = _touch(tmp_path, name)
    assert pipeline.delivered(tmp_path) == source


def test_reads_in_raw_are_taken_before_a_vcf(tmp_path: Path) -> None:
    """Reads give everything a VCF gives and more."""
    fq1, fq2, _ = _touch(tmp_path, "a_1.fq.gz", "a_2.fq.gz", "a.g.vcf.gz")
    assert pipeline.delivered(tmp_path) == (fq1, fq2)
    other = tmp_path / "other"
    bam, _ = _touch(other, "a.bam", "a.g.vcf.gz")
    assert pipeline.delivered(other) == bam


def test_two_vcfs_in_raw_are_refused(tmp_path: Path) -> None:
    _touch(tmp_path, "a.g.vcf.gz", "a.vcf.gz")
    with pytest.raises(RunRefused) as refused:
        pipeline.delivered(tmp_path)
    assert str(refused.value) == (
        f"2 VCF files in {tmp_path}; name the gVCF to read with --gvcf"
    )


@pytest.mark.tools
def test_a_run_with_no_flag_reuses_the_pair_of_the_cram_in_raw(
    tmp_path: Path, fasta: Path
) -> None:
    """`default_input`, which `genokeeper refresh` runs on: the CRAM in `data/raw` cannot be
    read back without its reference, and after a run that named it the cached pair is taken."""
    paths = _paths(tmp_path)
    made = Reads()
    for i in range(8):
        made.pair(i)
    source = made.write(paths.raw / "reads.cram", fasta)
    with pytest.raises(RunRefused, match="--reference"):
        pipeline.default_input(paths)
    pair = pipeline.reads_step(paths, source, fasta, threads=2)
    assert pipeline.default_input(paths) == pipeline.RunInput(*pair)


@pytest.mark.tools
def test_the_run_command_refuses_another_platforms_bam_on_an_empty_lab(
    tmp_path: Path,
    fasta: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """`genokeeper run --reads` as a newcomer runs it before the bootstrap: one line,
    before any table is looked for and before any read is converted."""
    made = Reads()
    for i in range(8):
        made.pair(i, name=ILLUMINA.format(i=i))
    bam = made.write(tmp_path / "reads.bam", fasta)
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    monkeypatch.setattr(reads, "to_fastq", lambda *_a, **_k: pytest.fail("converted"))
    assert main(["run", "--reads", str(bam)]) == 2
    err = capsys.readouterr().err
    assert "Illumina reads" in err
    assert len(err.strip().splitlines()) == 1


@pytest.mark.tools
def test_an_illumina_bam_is_taken_once_its_bounds_and_table_are_there(
    tmp_path: Path, fasta: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Without Illumina's small-variant table it is refused before the conversion, which
    takes hours, whatever table of the T7's the lab holds."""
    made = Reads()
    for i in range(8):
        made.pair(i, name=ILLUMINA.format(i=i))
    bam = made.write(tmp_path / "reads.bam", fasta)
    paths = _paths(tmp_path)
    measured = replace(load_grading(), illumina=IlluminaBounds(min_het_vaf=0.3))
    monkeypatch.setattr(pipeline, "load_grading", lambda: measured)
    tables.write_table(paths.lab, "small_variants", lambda _s: None, {})
    with pytest.raises(RunRefused, match="genokeeper calibrate --platform illumina"):
        pipeline.checked_reads(paths, bam, None)
    with calibrate.using("illumina"):
        tables.write_table(paths.lab, "small_variants", lambda _s: None, {})
    assert pipeline.checked_reads(paths, bam, None) == "illumina"
    # A working folder that holds a run of the T7's reads: refused here too, not after.
    held = [SimpleNamespace(inputs={})]
    monkeypatch.setattr(pipeline.history, "snapshots", lambda _folder: held)
    with pytest.raises(RunRefused, match="runs built from DNBSEQ-T7 reads"):
        pipeline.checked_reads(paths, bam, None)


@pytest.mark.tools
def test_the_run_command_judges_a_cram_before_the_bootstrap(
    tmp_path: Path,
    fasta: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A newcomer's CRAM on an empty lab: without `--reference` the one line asks for it,
    not for a table, and with it another platform's reads are named."""
    made = Reads()
    for i in range(8):
        made.pair(i, name=ILLUMINA.format(i=i))
    cram = made.write(tmp_path / "reads.cram", fasta)
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    monkeypatch.setattr(reads, "to_fastq", lambda *_a, **_k: pytest.fail("converted"))
    assert main(["run", "--reads", str(cram)]) == 2
    err = capsys.readouterr().err
    assert "--reference" in err
    assert len(err.strip().splitlines()) == 1
    assert main(["run", "--reads", str(cram), "--reference", str(fasta)]) == 2
    err = capsys.readouterr().err
    assert "Illumina reads" in err
    assert len(err.strip().splitlines()) == 1


@pytest.mark.parametrize(
    ("flags", "said"),
    [
        (
            ["--reads", "x.bam", "--fastq1", "a_1.fq.gz", "--fastq2", "a_2.fq.gz"],
            "--reads",
        ),
        (
            ["--reference", "ref.fa", "--fastq1", "a_1.fq.gz", "--fastq2", "a_2.fq.gz"],
            "--reference",
        ),
    ],
)
def test_the_run_command_refuses_flags_that_do_not_go_together(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    flags: list[str],
    said: str,
) -> None:
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    assert main(["run", *flags]) == 2
    err = capsys.readouterr().err
    assert said in err
    assert len(err.strip().splitlines()) == 1
