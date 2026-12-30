import gzip
import stat
from pathlib import Path

import pysam
import pytest
from fixtures.grch38_mini import bwa_index, write_fastq_pair, write_reference

from genokeeper import align as align_module
from genokeeper import pipeline, tools
from genokeeper.align import (
    DNBSEQ,
    ILLUMINA,
    AlignmentStopped,
    Platform,
    PlatformRefused,
    align,
    check_platform,
    machine_memory,
    memory_limit,
    sort_memory,
)
from genokeeper.cli import main
from genokeeper.config import Paths
from genokeeper.pipeline import RunRefused, _platform, align_step, run_genome
from genokeeper.tools import ToolFailed


@pytest.fixture(autouse=True)
def no_gate(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(tools, "GATE", tmp_path / "no-gate")


@pytest.fixture(scope="session")
def indexed_reference(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The mini GRCh38 reference with its bwa index, built once per session; read only."""
    return bwa_index(write_reference(tmp_path_factory.mktemp("grch38") / "mini.fa"))


def test_t7_platform_accepted(tmp_path: Path) -> None:
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta)
    assert check_platform(fq1) == Platform(flowcell_prefix="E", quality_levels=40)


def _alignment_file(tmp_path: Path, name: str, mode: str) -> Path:
    """An empty BAM or CRAM over an invented reference, as pysam writes it."""
    out = tmp_path / name
    header = {"HD": {"VN": "1.6"}, "SQ": [{"SN": "chr1", "LN": 1000}]}
    with pysam.AlignmentFile(str(out), mode, header=header):
        pass
    return out


def test_bam_refused_naming_the_format_and_its_flag(tmp_path: Path) -> None:
    with pytest.raises(PlatformRefused, match="a BAM file, not FASTQ.*--reads"):
        check_platform(_alignment_file(tmp_path, "reads.bam", "wb"))


def test_cram_refused_naming_the_format_and_its_flags(tmp_path: Path) -> None:
    with pytest.raises(
        PlatformRefused, match="a CRAM file, not FASTQ.*--reads.*--reference"
    ):
        check_platform(_alignment_file(tmp_path, "reads.cram", "wc"))


@pytest.mark.parametrize("gzipped", [False, True])
def test_vcf_refused_naming_the_format(tmp_path: Path, gzipped: bool) -> None:
    vcf = tmp_path / ("calls.vcf.gz" if gzipped else "calls.vcf")
    text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    if gzipped:
        with gzip.open(vcf, "wt") as f:
            f.write(text)
    else:
        vcf.write_text(text)
    with pytest.raises(PlatformRefused) as refused:
        check_platform(vcf)
    assert str(refused.value) == (
        f"{vcf}: a VCF file, not FASTQ; pass a GRCh38 gVCF from DeepVariant or DRAGEN to"
        " genokeeper run as --gvcf"
    )


def test_not_fastq_refused(tmp_path: Path) -> None:
    other = tmp_path / "reads.txt"
    other.write_text("not reads at all\n")
    with pytest.raises(PlatformRefused, match="not FASTQ; genokeeper run takes"):
        check_platform(other)


def _damaged(fq: Path, tmp_path: Path, how: str) -> Path:
    """A copy of the gzipped FASTQ `fq` as a broken download or copy leaves it."""
    data = fq.read_bytes()
    middle = len(data) // 2
    out = tmp_path / f"{how}_1.fq.gz"
    out.write_bytes(
        {
            "cut-after-40-bytes": data[:40],
            "cut-in-the-middle": data[:middle],
            "corrupt-at-the-start": data[:12] + bytes(64) + data[76:],
            "corrupt-in-the-middle": data[:middle] + bytes(64) + data[middle + 64 :],
        }[how]
    )
    return out


@pytest.mark.parametrize(
    "how",
    [
        "cut after 40 bytes",
        "cut in the middle",
        "corrupt at the start",
        "corrupt in the middle",
    ],
)
def test_damaged_gzip_refused_as_damaged(tmp_path: Path, how: str) -> None:
    """A FASTQ cut short or corrupted is refused as that, in one line: not with a
    traceback, and not as "not FASTQ", which sends the user after the wrong problem."""
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta)
    with pytest.raises(PlatformRefused, match="damaged or incomplete gzip") as refused:
        check_platform(_damaged(fq1, tmp_path, how.replace(" ", "-")))
    assert "\n" not in str(refused.value)
    assert "not FASTQ" not in str(refused.value)


def test_binned_qualities_refused(tmp_path: Path) -> None:
    # DNBSEQ-T7+ bins base qualities to four levels; the T7 checkpoint never saw that.
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta, qualities="#+5?")
    with pytest.raises(PlatformRefused, match="4 base quality levels"):
        check_platform(fq1)


@pytest.mark.parametrize(
    ("flowcell", "prefix"), [("V300012345", "V"), ("ML1000123", "ML")]
)
def test_g400_flowcell_refused(tmp_path: Path, flowcell: str, prefix: str) -> None:
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta, names=flowcell)
    with pytest.raises(PlatformRefused, match=f"flowcell prefix {prefix}"):
        check_platform(fq1)


def test_reads_from_two_flowcell_kinds_refused(tmp_path: Path) -> None:
    # A plain (not gzipped) FASTQ whose reads come from a T7 and a G400 flowcell.
    fasta = write_reference(tmp_path / "ref.fa")
    records: list[str] = []
    for kind, flowcell in (("t7", None), ("g400", "V300012345")):
        (tmp_path / kind).mkdir()
        fq1, _ = write_fastq_pair(tmp_path / kind, fasta, pairs=10, names=flowcell)
        records += gzip.decompress(fq1.read_bytes()).decode().splitlines()
    mixed = tmp_path / "mixed.fq"
    mixed.write_text("\n".join(records) + "\n")
    with pytest.raises(PlatformRefused, match="E and V"):
        check_platform(mixed)


def _renamed(fastq: Path, tmp_path: Path, name: str) -> Path:
    """`fastq` with every read named `name` and its record number, qualities kept."""
    lines = gzip.decompress(fastq.read_bytes()).decode().splitlines()
    for i in range(0, len(lines), 4):
        lines[i] = "@" + name.format(n=i // 4 + 1)
    out = tmp_path / "renamed.fq"
    out.write_text("\n".join(lines) + "\n")
    return out


@pytest.mark.parametrize(
    "name",
    [
        # A HiSeq X instrument ID starts with E, and its binned qualities still clear the
        # level test: it passed as a T7 before the name's shape was checked (invented reads).
        "E00123:8:HABCDCCXY:1:1101:{n}:1000 1:N:0:ACGTACGT",
        "SRR1234567.{n} E00123:8:HABCDCCXY:1:1101:{n}:1000 length=150",
        # An eighth field holds a UMI.
        "E00123:8:HABCDCCXY:1:1101:{n}:1000:ACGTACGT 1:N:0:ACGTACGT",
    ],
)
def test_illumina_names_with_an_e_instrument_refused(tmp_path: Path, name: str) -> None:
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta, qualities="#-7<AFJ")
    with pytest.raises(PlatformRefused, match="Illumina reads") as refused:
        check_platform(_renamed(fq1, tmp_path, name))
    assert "flowcell prefix" not in str(refused.value)


@pytest.mark.parametrize(
    ("name", "instrument"),
    [
        ("A00123:8:HABCDXX:1:1101:{n}:1000 1:N:0:ACGT", "A00123, a NovaSeq"),
        ("LH00123:8:22ABCDLT3:1:1101:{n}:1000 1:N:0:ACGT", "LH00123, a NovaSeq X"),
        ("NB501234:8:HABCDBGX5:1:11101:{n}:1000 1:N:0:1", "NB501234, a NextSeq"),
        ("VH00123:8:AAABCDEM5:1:1101:{n}:1000 1:N:0:1", "VH00123, a NextSeq"),
        ("E00123:8:HABCDCCXY:1:1101:{n}:1000 1:N:0:ACGT", "E00123, a HiSeq X"),
        ("SRR1234567.{n} A00123:8:HABCDXX:1:1101:{n}:1000/1", "A00123, a NovaSeq"),
        ("SRR1234567.{n} HWI-ST123:8:C0ABCACXX:1:1101:{n}:1000", "HWI-ST123"),
    ],
)
def test_illumina_is_told_by_its_names_and_not_by_its_qualities(
    tmp_path: Path, name: str, instrument: str
) -> None:
    """Refused as Illumina, whatever its first letter and however few its quality levels;
    taken where Illumina's are asked for (the calibration's libraries)."""
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta, qualities="#,:F")
    renamed = _renamed(fq1, tmp_path, name)
    with pytest.raises(PlatformRefused) as refused:
        check_platform(renamed)
    assert str(refused.value) == (
        f"{renamed}: Illumina reads (instrument {instrument}): not supported yet, see #75"
    )
    found = check_platform(renamed, wanted=ILLUMINA)
    assert (found.kind, found.quality_levels) == (ILLUMINA, 4)
    assert check_platform(renamed, wanted=None) == found  # either sequencer's


@pytest.mark.parametrize(
    ("instrument", "said"),
    [
        ("AV240503", "AV240503 (an Element AVITI)"),
        ("ZZTOP9", "ZZTOP9"),
        # An Illumina prefix with another length: a T7 flowcell's ID, and invented ones.
        *((name, name) for name in ("E150012345", "E200012345", "M2100", "FS2000")),
        ("A00123X", "A00123X"),
    ],
)
def test_another_maker_s_reads_are_no_illumina_reads(
    tmp_path: Path, instrument: str, said: str
) -> None:
    """Their names have Illumina's shape; alone, or mixed with Illumina's."""
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta)
    renamed = _renamed(fq1, tmp_path, instrument + ":8:ABCDEF:1:1101:{n}:1000 1:N:0:1")
    for wanted in (DNBSEQ, None):
        with pytest.raises(PlatformRefused) as refused:
            check_platform(renamed, wanted=wanted)
        assert f"instrument {said} is no Illumina machine" in str(refused.value)
    with pytest.raises(PlatformRefused, match="not Illumina reads"):
        check_platform(renamed, wanted=ILLUMINA)
    lines = renamed.read_text().splitlines()
    lines[0] = "@A00123:8:HABCDXX:1:1101:1:1000 1:N:0:1"
    renamed.write_text("\n".join(lines) + "\n")
    with pytest.raises(PlatformRefused, match=f"Illumina and instrument {instrument}"):
        check_platform(renamed, wanted=None)


def test_t7_reads_refused_where_illumina_s_are_asked_for(tmp_path: Path) -> None:
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta)
    with pytest.raises(PlatformRefused, match="not Illumina reads"):
        check_platform(fq1, wanted=ILLUMINA)


@pytest.mark.parametrize(
    "name",
    [
        "E100000001L1C001R{n:07d}/1",
        "E100000001L01C001R{n:07d}/1",
        "E100000001L1C001R{n:07d} 1:N:0",
        "E100000001L1C001R{n:07d}\t1:N:0",
        "E100000001L1C001R{n:07d}#ACGTACGT/1",
        "E100000001L1C001R{n:07d}_1",
        "SRR1234567.{n} E100000001L1C001R{n:07d}/1 length=150",
        "ERR1234567.{n} E100000001L1C001R{n:07d}/1",
        "DRR123456.{n} E100000001L1C001R{n:07d}/1",
    ],
)
def test_t7_name_variants_accepted(tmp_path: Path, name: str) -> None:
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta)
    assert check_platform(_renamed(fq1, tmp_path, name)) == Platform(
        flowcell_prefix="E", quality_levels=40
    )


def test_t7_and_illumina_reads_in_one_file_refused(tmp_path: Path) -> None:
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta, pairs=10)
    lines = gzip.decompress(fq1.read_bytes()).decode().splitlines()
    lines[0] = "@E00123:8:HABCDCCXY:1:1101:1:1000 1:N:0:ACGTACGT"
    mixed = tmp_path / "mixed.fq"
    mixed.write_text("\n".join(lines) + "\n")
    for wanted in (DNBSEQ, None):
        with pytest.raises(PlatformRefused, match="DNBSEQ flowcell E and Illumina"):
            check_platform(mixed, wanted=wanted)


def test_e_prefix_without_the_dnbseq_shape_refused(tmp_path: Path) -> None:
    # An E and digits alone is not a T7 name: lane, column and row must follow.
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta)
    with pytest.raises(PlatformRefused, match="names starting E are in neither DNBSEQ"):
        check_platform(_renamed(fq1, tmp_path, "E100000001.{n}/1"))


def _archived(fastq: Path, tmp_path: Path, original: bool) -> Path:
    """`fastq` as ENA serves a run: each name replaced by the run accession and a counter,
    with the instrument's name kept as the second field when `original`."""
    lines = gzip.decompress(fastq.read_bytes()).decode().splitlines()
    for i in range(0, len(lines), 4):
        kept = f" {lines[i][1:]}" if original else f" {i // 4 + 1} length=150"
        lines[i] = f"@SRR38517577.{i // 4 + 1}{kept}"
    out = tmp_path / "archived.fq"
    out.write_text("\n".join(lines) + "\n")
    return out


def test_archive_accession_reads_the_instruments_name(tmp_path: Path) -> None:
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta)
    archived = _archived(fq1, tmp_path, original=True)
    assert check_platform(archived) == Platform(flowcell_prefix="E", quality_levels=40)


def test_archive_accession_without_the_instruments_name_refused(tmp_path: Path) -> None:
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta)
    with pytest.raises(PlatformRefused, match="names starting SRR are in neither"):
        check_platform(_archived(fq1, tmp_path, original=False))


def test_names_false_skips_the_flowcell_keeps_the_qualities(tmp_path: Path) -> None:
    """A FASTQ written from a CRAM of ENA's reads carries the accession alone
    (`@SRR38517577.12`): `names=False` skips the flowcell and keeps the quality test."""
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta)
    archived = _archived(fq1, tmp_path, original=False)
    assert archived.read_text().startswith("@SRR38517577.1 ")
    assert check_platform(archived, names=False) == Platform(
        flowcell_prefix="E", quality_levels=40
    )
    with pytest.raises(PlatformRefused, match="names starting SRR are in neither"):
        check_platform(archived)
    (tmp_path / "binned").mkdir()
    binned, _ = write_fastq_pair(tmp_path / "binned", fasta, qualities="#+5?")
    with pytest.raises(PlatformRefused, match="4 base quality levels"):
        check_platform(
            _archived(binned, tmp_path / "binned", original=False), names=False
        )


def test_run_gate_skips_read_names_only_when_asked(tmp_path: Path) -> None:
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, fq2 = write_fastq_pair(tmp_path, fasta)
    archived = _archived(fq1, tmp_path, original=False)
    assert _platform(archived, fq2, names=False).flowcell_prefix == "E"
    with pytest.raises(RunRefused, match="names starting SRR are in neither"):
        _platform(archived, fq2)
    (tmp_path / "binned").mkdir()
    binned, fq2 = write_fastq_pair(tmp_path / "binned", fasta, qualities="#+5?")
    archived = _archived(binned, tmp_path / "binned", original=False)
    with pytest.raises(RunRefused, match="4 base quality levels"):
        _platform(archived, fq2, names=False)


@pytest.mark.tools
def test_align_writes_sorted_markdup_cram(
    indexed_reference: Path, tmp_path: Path
) -> None:
    fq1, fq2 = write_fastq_pair(tmp_path, indexed_reference)
    out = tmp_path / "out" / "mini.cram"
    out.parent.mkdir()
    assert align(fq1, fq2, indexed_reference, out, sample="mini", threads=2) == out
    assert out.read_bytes()[:4] == b"CRAM"
    with pysam.AlignmentFile(
        str(out), "rc", reference_filename=str(indexed_reference)
    ) as cram:
        header = cram.header.to_dict()
        assert header["HD"]["SO"] == "coordinate"
        assert any("markdup" in pg.get("CL", "") for pg in header["PG"])
        assert header["RG"] == [{"ID": "mini", "SM": "mini", "PL": "DNBSEQ"}]
        reads = list(cram.fetch("chr1"))  # needs the index
    assert len(reads) == 800
    assert sum(r.is_duplicate for r in reads) == 2  # the repeated pair
    assert sorted(p.name for p in out.parent.iterdir()) == [
        "mini.cram",
        "mini.cram.crai",
    ]


@pytest.mark.tools
def test_a_fastq_name_bwa_would_run_as_a_command_is_read_as_a_file(
    indexed_reference: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """bwa runs what follows `<` in a file's name and reads its output as the reads."""
    fq1, fq2 = write_fastq_pair(tmp_path, indexed_reference)
    monkeypatch.chdir(tmp_path)
    odd = Path(f"<touch MARK; cat {fq1.name}")
    fq1.rename(odd)
    out = tmp_path / "out" / "mini.cram"
    out.parent.mkdir()

    align(odd, fq2, indexed_reference, out, sample="mini", threads=2)

    assert not Path("MARK").exists()
    with pysam.AlignmentFile(
        str(out), "rc", reference_filename=str(indexed_reference)
    ) as cram:
        assert sum(1 for _ in cram.fetch("chr1")) == 800


@pytest.mark.tools
def test_failing_stage_raises_and_leaves_no_cram(tmp_path: Path) -> None:
    fasta = write_reference(tmp_path / "unindexed.fa")  # no bwa index: bwa mem fails
    fq1, fq2 = write_fastq_pair(tmp_path, fasta)
    out = tmp_path / "out" / "mini.cram"
    out.parent.mkdir()
    with pytest.raises(ToolFailed, match="bwa") as failed:
        align(fq1, fq2, fasta, out, sample="mini", threads=1)
    assert failed.value.cmd[0] == "bwa"
    assert list(out.parent.iterdir()) == []


@pytest.mark.tools
def test_one_gate_wraps_the_whole_pipeline(
    indexed_reference: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    gate_log = tmp_path / "gate.log"
    gate = tmp_path / "coreslot-gate"
    gate.write_text(
        f'#!/usr/bin/env bash\necho "$1 $2 $3" >> "{gate_log}"\nshift 2\nexec "$@"\n'
    )
    gate.chmod(gate.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setattr(tools, "GATE", gate)
    fq1, fq2 = write_fastq_pair(tmp_path, indexed_reference)
    out = tmp_path / "mini.cram"
    align(fq1, fq2, indexed_reference, out, sample="mini", threads=2)
    # One slot for bwa | fixmate | sort | markdup and the index: gating each stage of a
    # pipe makes the later ones wait for the slot the first holds while it blocks on them.
    assert gate_log.read_text().splitlines() == ["dna:align -- bash"]


@pytest.mark.parametrize(
    ("gib", "threads", "mib"),
    [(16, 8, 696), (16, 11, 486), (16, 14, 366), (48, 14, 768), (12, 8, 184)],
)
def test_the_sort_gets_what_the_rest_of_the_alignment_leaves(
    gib: int, threads: int, mib: int
) -> None:
    """At 16 GiB, 11 threads at samtools' own 768 MiB each were killed; 8 were not."""
    assert sort_memory(gib * 2**30, threads) == mib


@pytest.mark.parametrize(
    ("gib", "threads", "fewer"), [(16, 11, 4), (16, 14, 4), (48, 14, 11), (12, 8, None)]
)
def test_the_fewer_threads_named_after_a_kill_need_less_memory(
    gib: int, threads: int, fewer: int | None
) -> None:
    """With 16 GiB, 8 threads ask for as much as 11: the sort takes what the others leave."""

    def asked(n: int) -> int:
        return n * (sort_memory(gib * 2**30, n) * 2**20 + align_module.BWA_THREAD)

    said = align_module._way_out(gib * 2**30, threads)
    assert said.startswith("Free memory or raise its limit, then run it again")
    if fewer is None:
        assert "--threads" not in said
    else:
        assert f"--threads {fewer} needs" in said
        assert asked(threads) - asked(fewer) >= 2 * 2**30


@pytest.mark.tools
@pytest.mark.parametrize("threads", [0, -1])
def test_a_thread_count_below_one_is_one(
    threads: int,
    indexed_reference: Path,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(align_module, "memory_limit", lambda: 48 * 2**30)
    fq1, fq2 = write_fastq_pair(tmp_path, indexed_reference)
    out = tmp_path / "x.cram"
    align(fq1, fq2, indexed_reference, out, sample="mini", threads=threads)
    assert out.is_file()
    assert (
        "aligning with 1 thread; samtools sort gets 768 MiB" in capsys.readouterr().err
    )


@pytest.mark.tools
@pytest.mark.parametrize("side", [0, 1])
@pytest.mark.parametrize("lost", [1, 100])
def test_a_pair_with_fewer_reads_on_one_side_is_refused(
    side: int, lost: int, indexed_reference: Path, tmp_path: Path
) -> None:
    """bwa drops the longer file's rest and ends with 0; a lane left out of one file."""
    pair = write_fastq_pair(tmp_path, indexed_reference)
    with gzip.open(pair[side], "rt") as f:
        lines = f.readlines()
    with gzip.open(pair[side], "wt") as f:
        f.writelines(lines[: -4 * lost])
    out = tmp_path / "out"
    out.mkdir()
    with pytest.raises(AlignmentStopped) as stopped:
        align(*pair, indexed_reference, out / "x.cram", sample="mini", threads=2)
    assert f"{pair[side]} holds fewer reads than {pair[1 - side]}" in str(stopped.value)
    assert list(out.iterdir()) == []


def test_an_alignment_that_cannot_fit_is_refused_before_it_starts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(align_module, "memory_limit", lambda: 8 * 2**30)
    monkeypatch.setattr(align_module, "require", lambda *_: None)
    fq = tmp_path / "x.fq.gz"
    with pytest.raises(AlignmentStopped, match=r"needs about 11\.6 GiB.*8\.0 GiB"):
        align(fq, fq, tmp_path / "x.fa", tmp_path / "x.cram", sample="x", threads=8)
    assert list(tmp_path.iterdir()) == []


def test_the_lowest_limit_above_the_process_counts(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """systemd bounds a unit by its slice, a folder above the unit's own."""
    unit = tmp_path / "user.slice" / "jobs.slice" / "run.service"
    unit.mkdir(parents=True)
    own = tmp_path / "cgroup"
    own.write_text("0::/user.slice/jobs.slice/run.service\n")
    # This machine's own reading, not `ample_memory`'s: the name imported above is the real one.
    monkeypatch.setattr(align_module, "machine_memory", machine_memory)
    host = memory_limit(tmp_path / "absent", tmp_path)
    assert host > 2**30
    (unit / "memory.max").write_text("max\n")
    assert memory_limit(own, tmp_path) == host
    (unit.parent / "memory.max").write_text(f"{2**29}\n")
    assert memory_limit(own, tmp_path) == 2**29
    (unit / "memory.max").write_text(f"{2**40}\n")
    assert memory_limit(own, tmp_path) == 2**29


@pytest.mark.tools
def test_a_smaller_sort_memory_writes_the_same_alignment(
    indexed_reference: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    fq1, fq2 = write_fastq_pair(tmp_path, indexed_reference)
    written: list[list[str]] = []
    for name, gib, threads in (("a", 48, 1), ("b", 16, 14)):
        monkeypatch.setattr(align_module, "memory_limit", lambda gib=gib: gib * 2**30)
        out = align(
            fq1,
            fq2,
            indexed_reference,
            tmp_path / f"{name}.cram",
            sample="mini",
            threads=threads,
        )
        with pysam.AlignmentFile(
            str(out), "rc", reference_filename=str(indexed_reference)
        ) as cram:
            sort = [p["CL"] for p in cram.header.to_dict()["PG"] if " sort " in p["CL"]]
            written.append([r.to_string() for r in cram.fetch(until_eof=True)])
        assert f"-m {768 if gib == 48 else 366}M" in sort[0]
    assert written[0] == written[1]
    said = (
        "genokeeper: aligning with {}; samtools sort gets {} MiB for each, with {} GiB"
    )
    assert capsys.readouterr().err == (
        f"{said.format('1 thread', 768, '48.0')} of memory to use\n"
        f"{said.format('14 threads', 366, '16.0')} of memory to use\n"
    )


def _killed_sort(folder: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """bwa and samtools that pass text on, and a sort the kernel kills."""
    folder.mkdir()
    for name, body in (
        ("bwa", "while echo read; do :; done"),
        (
            "samtools",
            "case $1 in sort) head -c 1000 > /dev/null; kill -9 $$ ;; *) cat ;; esac",
        ),
    ):
        (folder / name).write_text(f"#!/bin/bash\n{body}\n")
        (folder / name).chmod(0o755)
    monkeypatch.setenv("PATH", str(folder), prepend=":")
    monkeypatch.setattr(align_module, "memory_limit", lambda: 16 * 2**30)


def test_a_killed_stage_is_named_with_the_way_out(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Not the stages before it, which end because nothing reads them any more."""
    _killed_sort(tmp_path / "bin", monkeypatch)
    fq, work = tmp_path / "x.fq.gz", tmp_path / "work"
    fq.touch()
    with pytest.raises(RunRefused) as stopped:
        align_step(
            work,
            fastq1=fq,
            fastq2=fq,
            fasta=fq,
            shas=dict.fromkeys(("fastq1", "fastq2", "fasta"), "0" * 64),
            versions={"bwa": "1", "samtools": "1"},
            threads=11,
        )
    assert str(stopped.value) == (
        "the alignment was stopped: samtools sort was killed, most often because the memory"
        " ran out (16.0 GiB to use, threads: 11). Free memory or raise its limit, then run it"
        " again; --threads 4 needs about 2.7 GiB less and takes longer"
    )
    assert not list(work.rglob("*.cram"))


@pytest.mark.tools
def test_an_alignment_is_reused_whatever_the_threads_and_the_memory(
    indexed_reference: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    fq1, fq2 = write_fastq_pair(tmp_path, indexed_reference)
    steps = []
    for gib, threads in ((48, 1), (16, 14)):
        monkeypatch.setattr(align_module, "memory_limit", lambda gib=gib: gib * 2**30)
        steps.append(
            align_step(
                tmp_path / "work",
                fastq1=fq1,
                fastq2=fq2,
                fasta=indexed_reference,
                shas=dict.fromkeys(("fastq1", "fastq2", "fasta"), "0" * 64),
                versions={"bwa": "1", "samtools": "1"},
                threads=threads,
            )
        )
    assert steps[0].key == steps[1].key
    assert (steps[0].reused, steps[1].reused) == (False, True)


def test_an_alignment_is_reused_after_an_upgrade_with_the_same_output(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """samtools 1.24 and 1.25 write the same records: whichever aligned, the other reuses
    it under its key, so the calls keyed on it stay. Another version aligns again."""

    def aligned(_f1: Path, _f2: Path, _fa: Path, out: Path, **_k: object) -> None:
        out.write_text("cram")

    monkeypatch.setattr(pipeline, "align", aligned)

    def step(work: str, samtools: str) -> tuple[str, bool]:
        done = align_step(
            tmp_path / work,
            fastq1=tmp_path,
            fastq2=tmp_path,
            fasta=tmp_path,
            shas=dict.fromkeys(("fastq1", "fastq2", "fasta"), "0" * 64),
            versions={"bwa": "1", "samtools": samtools},
            threads=1,
        )
        return done.key, done.reused

    for first, then in (("1.24", "1.25"), ("1.25", "1.24")):
        key, reused = step(first, first)
        assert not reused
        assert step(first, then) == (key, True)
        assert step(first, "1.26")[1] is False


def test_run_refuses_other_reads_before_any_table(tmp_path: Path) -> None:
    """A newcomer's non-T7 reads are refused by an empty lab's first run, before the gnomAD
    FAF table or a calibration table is looked for: before the bootstrap's downloads."""
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, fq2 = write_fastq_pair(tmp_path, fasta)
    paths = Paths(
        repo=tmp_path, raw=tmp_path, reports=tmp_path / "reports", lab=tmp_path / "lab"
    )
    with pytest.raises(RunRefused, match="names starting SRR are in neither"):
        run_genome(
            paths,
            fastq1=_archived(fq1, tmp_path, original=False),
            fastq2=fq2,
            clinvar38=tmp_path / "absent.vcf.gz",
        )


def test_the_run_command_refuses_other_reads_on_an_empty_lab(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """`genokeeper run` itself, as a newcomer runs it before the bootstrap."""
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, fq2 = write_fastq_pair(tmp_path, fasta)
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    archived = _archived(fq1, tmp_path, original=False)
    assert main(["run", "--fastq1", str(archived), "--fastq2", str(fq2)]) == 2
    assert "names starting SRR are in neither" in capsys.readouterr().err


def test_the_run_command_refuses_a_bam_with_one_line(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A BAM passed as FASTQ exits 2 naming the format, not a UnicodeDecodeError."""
    fasta = write_reference(tmp_path / "ref.fa")
    _, fq2 = write_fastq_pair(tmp_path, fasta)
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    bam = _alignment_file(tmp_path, "reads.bam", "wb")
    assert main(["run", "--fastq1", str(bam), "--fastq2", str(fq2)]) == 2
    err = capsys.readouterr().err
    assert "a BAM file, not FASTQ; pass it to genokeeper run as --reads" in err
    assert len(err.strip().splitlines()) == 1


def test_the_run_command_names_a_bam_given_as_the_second_fastq(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """The second file is looked at too: a BAM there is named before any table is looked
    for, not hours later by bwa as reads with different names."""
    fasta = write_reference(tmp_path / "ref.fa")
    fq1, _ = write_fastq_pair(tmp_path, fasta)
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    bam = _alignment_file(tmp_path, "reads.bam", "wb")
    assert main(["run", "--fastq1", str(fq1), "--fastq2", str(bam)]) == 2
    err = capsys.readouterr().err
    assert f"{bam}: a BAM file, not FASTQ" in err
    assert len(err.strip().splitlines()) == 1
