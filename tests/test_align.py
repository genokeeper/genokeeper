import gzip
import stat
from pathlib import Path

import pysam
import pytest
from fixtures.grch38_mini import bwa_index, write_fastq_pair, write_reference

from genokeeper import tools
from genokeeper.align import Platform, PlatformRefused, align, check_platform
from genokeeper.cli import main
from genokeeper.config import Paths
from genokeeper.pipeline import RunRefused, _platform, run_genome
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
        f"{vcf}: a VCF file, not FASTQ; pass a GRCh38 gVCF from DeepVariant to"
        " genokeeper run as --vcf"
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
    with pytest.raises(PlatformRefused, match="Illumina read names") as refused:
        check_platform(_renamed(fq1, tmp_path, name))
    assert "flowcell prefix" not in str(refused.value)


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
    with pytest.raises(PlatformRefused, match="DNBSEQ flowcell E and Illumina"):
        check_platform(mixed)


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
