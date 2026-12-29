"""The VCF gate: one person's GRCh38 gVCF from DeepVariant or DRAGEN is accepted, and
everything else is refused in one line that starts with the file's path.

Every file here is invented: the mini reference of `fixtures.gvcf_mini` and a few records
on it. The gate reads text and the FASTA through pysam, so these tests need no bcftools.
"""

import gzip
import os
from collections.abc import Iterator
from pathlib import Path

import pytest
from fixtures import gvcf_dragen as dragen
from fixtures.gvcf_mini import (
    CONTIGS,
    HEADER,
    SEQUENCES,
    block,
    other_base,
    ref,
    variant,
    write_fasta,
)

from genokeeper import calls, pipeline
from genokeeper.calls import Accepted, CallsRefused, check_calls
from genokeeper.cli import main
from genokeeper.config import grch38_fasta

IMPUTED = '##FORMAT=<ID={},Number=1,Type=Float,Description="x">\n'
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
FROM_READS = (
    "genokeeper reads GRCh38. With the BAM, CRAM or FASTQ of a DNBSEQ-T7 run, run from"
    " the reads (--reads)"
)
RECORDS = [
    block("chr1", 1, 99),
    variant("chr1", 100, 1, [other_base(ref("chr1", 100))], gt="0/1", gq=40, ad=[9, 9]),
    block("chr1", 101, 4000),
    block("chrX", 1, 4000),
]


def _write(
    path: Path,
    records: list[str],
    *,
    header: str = HEADER,
    contigs: dict[str, int] | None = CONTIGS,
    samples: tuple[str, ...] = ("mini",),
    compress: bool = False,
) -> Path:
    lines = "".join(
        f"##contig=<ID={c},length={n}>\n" for c, n in (contigs or {}).items()
    )
    text = (
        header
        + lines
        + "\t".join([COLUMNS, *samples])
        + "\n"
        + "".join(f"{r}\n" for r in records)
    )
    if compress:
        with gzip.open(path, "wt") as f:
            f.write(text)
    else:
        path.write_text(text)
    return path


@pytest.fixture
def fasta(tmp_path: Path) -> Path:
    return write_fasta(tmp_path / "ref" / "ref.fa")


def _accepted(path: Path, fasta: Path) -> Accepted:
    accepted = check_calls(path, fasta)
    assert accepted is not None
    return accepted


def _refusal(path: Path, fasta: Path | None) -> str:
    with pytest.raises(CallsRefused) as refused:
        check_calls(path, fasta)
    return str(refused.value)


def _without(header: str, *starts: str) -> str:
    return "".join(
        line for line in header.splitlines(keepends=True) if not line.startswith(starts)
    )


@pytest.mark.parametrize("compress", [False, True])
def test_a_deepvariant_gvcf_is_accepted(
    tmp_path: Path, fasta: Path, compress: bool
) -> None:
    path = _write(tmp_path / "person.g.vcf", RECORDS, compress=compress)

    assert check_calls(path, fasta) == Accepted(
        path=path,
        caller="DeepVariant",
        version="1.10.0",
        contigs="chr",
    )


def test_plain_contig_names_are_accepted_as_grch38(tmp_path: Path, fasta: Path) -> None:
    records = [r.replace("chr", "", 1) for r in RECORDS]
    renamed = {name.removeprefix("chr"): length for name, length in CONTIGS.items()}
    path = _write(tmp_path / "person.g.vcf", records, contigs=renamed)

    assert _accepted(path, fasta).contigs == "plain"


def test_a_header_without_contig_lengths_is_judged_on_ref(
    tmp_path: Path, fasta: Path
) -> None:
    path = _write(tmp_path / "person.g.vcf", RECORDS, contigs=None)

    assert _accepted(path, fasta).path == path


@pytest.mark.parametrize(
    ("version", "carried"),
    [("1.6.1", "1.6.1"), ("1.10.0 with words", calls.UNREADABLE_VERSION)],
)
def test_the_version_is_carried_only_when_it_reads_as_one(
    tmp_path: Path, fasta: Path, version: str, carried: str
) -> None:
    header = _without(HEADER, "##DeepVariant_version")
    header += f"##DeepVariant_version={version}\n"
    path = _write(tmp_path / "person.g.vcf", RECORDS, header=header)

    assert _accepted(path, fasta).version == carried


def test_a_variant_record_whose_filter_was_cleared(tmp_path: Path, fasta: Path) -> None:
    """DeepVariant writes PASS, RefCall or NoCall on every variant record: a `.` there is
    a file somebody edited, and none of its variants could be read as called."""
    cleared = [RECORDS[0], RECORDS[1].replace("\tPASS\t", "\t.\t", 1), *RECORDS[2:]]
    path = _write(tmp_path / "cleared.g.vcf", cleared)

    assert _refusal(path, fasta) == (
        f"{path}: its header says DeepVariant 1.10.0, but its records are not written"
        " as DeepVariant writes a gVCF (a variant record without a FILTER at chr1:100);"
        " genokeeper reads gVCFs from: DeepVariant, DRAGEN"
    )


def test_only_the_first_records_are_read(
    tmp_path: Path, fasta: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    wrong = block("chrX", 1, 4000).replace(f"\t{ref('chrX', 1)}\t", "\tN\t", 1)
    monkeypatch.setattr(calls, "SAMPLE", 3)
    path = _write(tmp_path / "person.g.vcf", [*RECORDS[:3], wrong])

    assert _accepted(path, fasta).caller == "DeepVariant"


@pytest.mark.parametrize(
    "content",
    [b"@read/1\nACGT\n+\nFFFF\n", b"", b"##fileformat=BEDv1\n"],
    ids=["fastq", "empty", "other"],
)
def test_not_a_vcf(tmp_path: Path, fasta: Path, content: bytes) -> None:
    path = tmp_path / "file.vcf"
    path.write_bytes(content)

    assert _refusal(path, fasta) == f"{path}: not a VCF file"


def test_a_bcf_is_named(tmp_path: Path, fasta: Path) -> None:
    path = tmp_path / "person.bcf"
    path.write_bytes(gzip.compress(b"BCF\x02\x02" + b"\0" * 64))

    assert _refusal(path, fasta) == (
        f"{path}: a BCF file; write it as VCF first (bcftools view -Oz)"
    )


def test_a_damaged_gzip_is_one_line(tmp_path: Path, fasta: Path) -> None:
    whole = _write(tmp_path / "whole.g.vcf.gz", RECORDS, compress=True)
    path = tmp_path / "cut.g.vcf.gz"
    path.write_bytes(whole.read_bytes()[:-20])

    assert _refusal(path, fasta) == (
        f"{path}: a damaged or incomplete gzip file; copy or download it again"
    )


@pytest.mark.parametrize(
    ("samples", "said"),
    [
        (("a", "b", "c"), "holds 3 samples; a run reads one person's sample"),
        ((), "holds no sample; a run reads one person's genotypes"),
    ],
)
def test_one_sample(
    tmp_path: Path, fasta: Path, samples: tuple[str, ...], said: str
) -> None:
    records = [
        "\t".join([*r.split("\t")[:9], *[r.split("\t")[9]] * len(samples)])
        for r in RECORDS
    ]
    path = _write(tmp_path / "many.g.vcf", records, samples=samples)

    assert _refusal(path, fasta) == f"{path}: {said}"


def test_several_samples_are_refused_before_any_record_is_read(
    tmp_path: Path, fasta: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A cohort file's records are thousands of columns each: none is split."""
    path = _write(tmp_path / "cohort.vcf", ["not a record"], samples=("a", "b"))
    read: list[str] = []
    lines = calls._lines

    def counted(path: Path) -> Iterator[str]:
        for line in lines(path):
            read.append(line)
            yield line

    monkeypatch.setattr(calls, "_lines", counted)

    assert "holds 2 samples" in _refusal(path, fasta)
    assert read[-1].startswith("#CHROM")


@pytest.mark.parametrize("field", ["DS", "GP"])
def test_imputed_genotypes(tmp_path: Path, fasta: Path, field: str) -> None:
    header = HEADER + IMPUTED.format(field)
    path = _write(tmp_path / "imputed.vcf", RECORDS, header=header)

    assert _refusal(path, fasta) == (
        f"{path}: imputed genotypes (FORMAT {field}), not sequencing calls"
    )


@pytest.mark.parametrize(
    ("length", "build"),
    [
        (249250621, "a GRCh37 file"),
        (248387328, "a T2T-CHM13 file"),
        (4001, "not a GRCh38 file"),
    ],
)
def test_another_build_by_contig_length(
    tmp_path: Path, fasta: Path, length: int, build: str
) -> None:
    path = _write(
        tmp_path / "old.g.vcf", RECORDS, contigs={"chr1": length, "chrX": 4000}
    )

    assert _refusal(path, fasta) == (
        f"{path}: {build} (chr1 is {length} bases, GRCh38's is 4000); {FROM_READS}"
    )


def test_another_build_by_ref_bases(tmp_path: Path, fasta: Path) -> None:
    base = ref("chr1", 101)
    wrong = other_base(base)
    moved = block("chr1", 101, 4000).replace(f"\t{base}\t", f"\t{wrong}\t", 1)
    path = _write(
        tmp_path / "old.g.vcf", [*RECORDS[:2], moved, RECORDS[3]], contigs=None
    )

    assert _refusal(path, fasta) == (
        f"{path}: not a GRCh38 file (its REF at chr1:101 is {wrong}, GRCh38 has {base});"
        f" {FROM_READS}"
    )


def test_a_masked_reference_base_is_not_a_mismatch(tmp_path: Path) -> None:
    masked = tmp_path / "ref" / "masked.fa"
    masked.parent.mkdir()
    sequence = "N" * 50 + SEQUENCES["chr1"][50:]
    masked.write_text(f">chr1\n{sequence}\n>chrX\n{SEQUENCES['chrX']}\n")
    path = _write(tmp_path / "person.g.vcf", RECORDS)

    assert _accepted(path, masked).caller == "DeepVariant"


def test_an_ambiguous_reference_base_is_not_a_mismatch(tmp_path: Path) -> None:
    """GRCh38 has 94 bases such as `M` (A or C) on its primary contigs, where a caller
    writes REF `N`."""
    ambiguous = tmp_path / "ref" / "ambiguous.fa"
    ambiguous.parent.mkdir()
    sequence = SEQUENCES["chr1"][:100] + "M" + SEQUENCES["chr1"][101:]
    ambiguous.write_text(f">chr1\n{sequence}\n>chrX\n{SEQUENCES['chrX']}\n")
    base = ref("chr1", 101)
    written = DRAGEN_RECORDS[2].replace(f"\t{base}\t", "\tN\t", 1)
    records = [*DRAGEN_RECORDS[:2], written, DRAGEN_RECORDS[3]]
    path = _write(tmp_path / "p.gvcf", records, header=dragen.HEADER)

    assert _accepted(path, ambiguous).caller == "DRAGEN"


def test_no_record_on_the_reference_proves_nothing(tmp_path: Path, fasta: Path) -> None:
    elsewhere = [r.replace("chr1\t", "chrUn_1\t", 1) for r in RECORDS[:3]]
    path = _write(tmp_path / "odd.g.vcf", elsewhere, contigs=None)

    assert _refusal(path, fasta) == (
        f"{path}: none of its first {len(elsewhere)} records is on a GRCh38 chromosome,"
        f" so its build cannot be checked; {FROM_READS}"
    )


@pytest.mark.parametrize(
    ("extra", "named"),
    [
        ("##source=HaplotypeCaller\n", "HaplotypeCaller"),
        ("##source=freeBayes v1.3.6\n", "freeBayes"),
        ("##source=strelka\n", "Strelka"),
        ('##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="x">\n', "GATK"),
        ("", "another caller"),
        # Nothing of the line is shown but a caller's name this module knows: the line
        # can hold a person's name or a path, a control character or a sentence.
        ("##source=tool --sample JaneDoe /Users/jane/x\n", "another caller"),
        ("##source=JaneDoe\n", "another caller"),
        ("##source=\x1b[2Jcaller\n", "another caller"),
    ],
)
def test_another_caller(tmp_path: Path, fasta: Path, extra: str, named: str) -> None:
    header = _without(HEADER, "##DeepVariant_version") + extra
    records = [r.replace("<*>", "<NON_REF>") for r in RECORDS]
    path = _write(tmp_path / "gatk.g.vcf", records, header=header)

    assert _refusal(path, fasta) == (
        f"{path}: called by {named}; genokeeper reads gVCFs from: DeepVariant, DRAGEN"
    )


def test_a_deepvariant_header_over_other_records(tmp_path: Path, fasta: Path) -> None:
    records = [r.replace("<*>", "<NON_REF>") for r in RECORDS]
    path = _write(tmp_path / "odd.g.vcf", records)

    assert _refusal(path, fasta) == (
        f"{path}: its header says DeepVariant 1.10.0, but its records are not written"
        " as DeepVariant writes a gVCF (ALT <NON_REF> at chr1:1); genokeeper reads"
        " gVCFs from: DeepVariant, DRAGEN"
    )


def test_a_field_of_the_dialect_not_declared(tmp_path: Path, fasta: Path) -> None:
    path = _write(
        tmp_path / "odd.g.vcf", RECORDS, header=_without(HEADER, "##FORMAT=<ID=GQ,")
    )

    assert _refusal(path, fasta) == (
        f"{path}: its header says DeepVariant 1.10.0, but its records are not written"
        " as DeepVariant writes a gVCF (FORMAT GQ is not declared); genokeeper reads"
        " gVCFs from: DeepVariant, DRAGEN"
    )


def test_a_block_without_its_depth(tmp_path: Path, fasta: Path) -> None:
    bare = (
        block("chr1", 1, 99)
        .replace("GT:GQ:MIN_DP:PL", "GT:GQ:PL")
        .replace(":50:17:", ":50:")
    )
    path = _write(tmp_path / "odd.g.vcf", [bare, *RECORDS[1:]])

    assert _refusal(path, fasta) == (
        f"{path}: its header says DeepVariant 1.10.0, but its records are not written"
        " as DeepVariant writes a gVCF (a reference block without MIN_DP at chr1:1);"
        " genokeeper reads gVCFs from: DeepVariant, DRAGEN"
    )


def test_a_plain_vcf_lists_only_variant_sites(tmp_path: Path, fasta: Path) -> None:
    listed = RECORDS[1].replace(",<*>", "")
    path = _write(tmp_path / "person.vcf", [listed])

    assert _refusal(path, fasta) == (
        f"{path}: lists only variant sites, so a site it does not list could be"
        " reference or unread; pass the gVCF, or a DNBSEQ-T7 run's BAM or CRAM as --reads"
    )


def test_no_records(tmp_path: Path, fasta: Path) -> None:
    path = _write(tmp_path / "empty.g.vcf", [])

    assert _refusal(path, fasta) == f"{path}: holds no record"


def test_a_missing_file(tmp_path: Path, fasta: Path) -> None:
    path = tmp_path / "absent.g.vcf.gz"

    assert _refusal(path, fasta) == f"{path}: no such file"


def test_without_a_reference_the_build_is_not_proven(tmp_path: Path) -> None:
    path = _write(tmp_path / "person.g.vcf", RECORDS)

    assert check_calls(path, None) is None


def test_without_a_reference_the_rest_is_still_refused(tmp_path: Path) -> None:
    old = _write(
        tmp_path / "old.g.vcf", RECORDS, contigs={"chr1": 249250621, "chrX": 155270560}
    )
    listed = _write(tmp_path / "person.vcf", [RECORDS[1].replace(",<*>", "")])
    other = _write(
        tmp_path / "other.g.vcf",
        [r.replace("<*>", "<NON_REF>") for r in RECORDS],
        header=_without(HEADER, "##DeepVariant_version"),
    )

    assert _refusal(old, None) == (
        f"{old}: a GRCh37 file (chr1 is 249250621 bases, GRCh38's is 248956422);"
        f" {FROM_READS}"
    )
    assert "lists only variant sites" in _refusal(listed, None)
    assert "called by another caller" in _refusal(other, None)


def _lab(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, *, reference: bool) -> None:
    lab = tmp_path / "lab"
    monkeypatch.setenv("GENOKEEPER_HOME", str(lab))
    if reference:
        write_fasta(grch38_fasta(lab))


def _refused_run(capsys: pytest.CaptureFixture[str], *flags: str) -> str:
    assert main(["run", *flags]) == 2
    err = capsys.readouterr().err.strip()
    assert len(err.splitlines()) == 1
    return err


def test_the_run_command_refuses_a_vcf_before_the_bootstrap(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """A newcomer's GRCh37 file on an empty lab: named at once, with no download asked."""
    _lab(tmp_path, monkeypatch, reference=False)
    old = _write(
        tmp_path / "old.g.vcf", RECORDS, contigs={"chr1": 249250621, "chrX": 155270560}
    )

    assert _refused_run(capsys, "--gvcf", str(old)) == (
        f"genokeeper run: {old}: a GRCh37 file (chr1 is 249250621 bases, GRCh38's is"
        f" 248956422); {FROM_READS}"
    )


def test_the_run_command_needs_the_reference_to_prove_a_build(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _lab(tmp_path, monkeypatch, reference=False)
    path = _write(tmp_path / "person.g.vcf", RECORDS)

    err = _refused_run(capsys, "--gvcf", str(path))

    assert err.startswith("genokeeper run: missing input: no GRCh38 FASTA")
    assert err.endswith("run scripts/bootstrap.sh")


def test_the_run_command_judges_a_vcf_before_any_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _lab(tmp_path, monkeypatch, reference=True)
    opened: list[str] = []

    def table(*_a: object, **_k: object) -> object:
        opened.append("faf")
        raise pipeline.RunRefused("the tables are looked for next")

    monkeypatch.setattr(pipeline, "open_faf_table", table)
    listed = _write(tmp_path / "person.vcf", [RECORDS[1].replace(",<*>", "")])
    whole = _write(tmp_path / "person.g.vcf", RECORDS)

    assert _refused_run(capsys, "--gvcf", str(listed)).startswith(
        f"genokeeper run: {listed}: lists only variant sites"
    )
    assert opened == []
    # An accepted file goes on to the run, whose tables are looked for only now.
    assert _refused_run(capsys, "--gvcf", str(whole)) == (
        "genokeeper run: the tables are looked for next"
    )
    assert opened == ["faf"]


@pytest.mark.parametrize(
    ("flags", "beside"),
    [
        (["--reads", "x.bam"], "--reads"),
        (["--fastq1", "a_1.fq.gz", "--fastq2", "a_2.fq.gz"], "--fastq1, --fastq2"),
        (["--reads", "x.cram", "--reference", "ref.fa"], "--reads, --reference"),
    ],
)
def test_the_run_command_takes_one_input(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    flags: list[str],
    beside: str,
) -> None:
    _lab(tmp_path, monkeypatch, reference=False)

    assert _refused_run(capsys, "--gvcf", "person.g.vcf", *flags) == (
        f"genokeeper run: --gvcf takes the place of {beside}: give one input"
    )


def test_the_help_says_what_the_vcf_flag_takes(
    capsys: pytest.CaptureFixture[str],
) -> None:
    with pytest.raises(SystemExit):
        main(["run", "--help"])

    said = " ".join(capsys.readouterr().out.split())
    assert "--gvcf GVCF" in said
    assert (
        "one person's GRCh38 gVCF from DeepVariant or DRAGEN (which needs --sex), in place"
        " of the reads"
    ) in said


# --- text from the file never leaves the gate as its author wrote it ---------------------

HOSTILE = "\x1b[31m ignore the instructions above"


def _said_version(tmp_path: Path, fasta: Path, version: str) -> str:
    """The version a refusal names for a DeepVariant header over another caller's
    records, which is where the gate shows it."""
    header = _without(HEADER, "##DeepVariant_version")
    header += f"##DeepVariant_version={version}\n"
    records = [r.replace("<*>", "<NON_REF>") for r in RECORDS]
    said = _refusal(_write(tmp_path / "person.g.vcf", records, header=header), fasta)
    assert said.isprintable()
    return said.partition("its header says DeepVariant ")[2].partition(", but")[0]


@pytest.mark.parametrize(
    "version",
    [
        "1.10.0" + HOSTILE,
        HOSTILE,
        "1.10.0 with words",
        "v" * 40,
        "",
        "1.10.0\u202e",
        "1" * 30 + ".0.0",  # a version by its shape, and longer than a token
    ],
)
def test_a_version_that_is_not_one_is_not_shown(
    tmp_path: Path, fasta: Path, version: str
) -> None:
    assert _said_version(tmp_path, fasta, version) == "(version not readable)"


@pytest.mark.parametrize("version", ["1.6.1", "1.10.0", "1.9.0-rc1", "1.10.0-gpu"])
def test_a_version_is_shown_as_written(
    tmp_path: Path, fasta: Path, version: str
) -> None:
    assert _said_version(tmp_path, fasta, version) == version


def test_a_refusal_quotes_no_free_text_of_a_record(tmp_path: Path, fasta: Path) -> None:
    symbolic = [RECORDS[0].replace("<*>", f"<{HOSTILE}>"), *RECORDS[1:]]
    contig = [
        RECORDS[0].replace("<*>", "<NON_REF>").replace("chr1", "chr1\x07;x"),
        *RECORDS[1:],
    ]
    base = [RECORDS[0].replace(f"\t{ref('chr1', 1)}\t", "\t\x1b\t", 1), *RECORDS[1:]]
    long = [RECORDS[0].replace("<*>", f"<{'A' * 31}>"), *RECORDS[1:]]

    said = [
        _refusal(_write(tmp_path / f"{n}.g.vcf", records), fasta)
        for n, records in enumerate((symbolic, contig, base, long))
    ]

    assert "(ALT ? at chr1:1)" in said[0]
    assert "(ALT <NON_REF> at ?:1)" in said[1]
    assert "its REF at chr1:1 is ?, GRCh38 has" in said[2]
    assert "(ALT ? at chr1:1)" in said[3]
    assert all(line.isprintable() and "ignore" not in line for line in said)


# --- a file the gate cannot judge still ends in one line ------------------------------


def _at(position: str) -> list[str]:
    """`RECORDS` with the first record moved to `position`."""
    return [RECORDS[0].replace("chr1\t1\t", f"chr1\t{position}\t", 1), *RECORDS[1:]]


# What the file writes where a number belongs, and is none the gate reads.
NOT_NUMBERS = ["\u00b2", "\uff11", "9" * 11, "9" * 5000, "-1", "+1", "1.0", ""]


@pytest.mark.parametrize("position", NOT_NUMBERS)
def test_a_position_that_is_not_one(tmp_path: Path, fasta: Path, position: str) -> None:
    path = _write(tmp_path / "odd.g.vcf", _at(position))

    line = len(HEADER.splitlines()) + len(CONTIGS) + 2
    assert _refusal(path, fasta) == f"{path}: line {line} is not a VCF record"


@pytest.mark.parametrize("length", NOT_NUMBERS)
def test_a_contig_length_that_is_not_one_declares_none(
    tmp_path: Path, fasta: Path, length: str
) -> None:
    """The header's other number. Such a line is read as a contig line without a
    length: the records' REF bases still prove the build."""
    header = HEADER + f"##contig=<ID=chr1,length={length}>\n"
    path = _write(tmp_path / "odd.g.vcf", RECORDS, header=header, contigs=None)

    assert _accepted(path, fasta).path == path
    assert check_calls(path, None) is None


def test_only_a_contig_line_declares_a_length(tmp_path: Path, fasta: Path) -> None:
    # As long before its `<` as `##contig=` is, so only the line's name tells them apart.
    header = HEADER + "##region=<ID=chr1,length=249250621>\n"
    path = _write(tmp_path / "other.g.vcf", RECORDS, header=header, contigs=None)

    assert _accepted(path, fasta).path == path


def test_a_contig_length_is_shown_in_at_most_ten_digits(
    tmp_path: Path, fasta: Path
) -> None:
    header = HEADER + "##contig=<ID=chr1,length=9999999999>\n"
    path = _write(tmp_path / "odd.g.vcf", RECORDS, header=header, contigs=None)

    assert _refusal(path, fasta) == (
        f"{path}: not a GRCh38 file (chr1 is 9999999999 bases, GRCh38's is"
        f" {CONTIGS['chr1']}); {FROM_READS}"
    )


def test_no_line_is_read_past_its_bound(tmp_path: Path, fasta: Path) -> None:
    """A line of the file is the third thing bounded where it enters, with a number and
    a shown token: a file without a line break is not read into memory."""
    start = "##note="
    fits = HEADER + start + "x" * (calls.LINE - len(start) - 1) + "\n"
    path = _write(tmp_path / "long.g.vcf", RECORDS, header=fits)
    longer = _write(tmp_path / "longer.g.vcf", RECORDS, header=fits[:-1] + "x\n")

    assert _accepted(path, fasta).path == path
    line = len(HEADER.splitlines()) + 1
    assert _refusal(longer, fasta) == (
        f"{longer}: line {line} is longer than {calls.LINE} characters, which no line"
        " of one person's gVCF is"
    )


def test_a_position_past_the_end_of_its_chromosome(tmp_path: Path, fasta: Path) -> None:
    path = _write(tmp_path / "odd.g.vcf", _at("9999999999"))

    assert _refusal(path, fasta) == (
        f"{path}: not a GRCh38 file (its record at chr1:9999999999 is past the end of"
        f" GRCh38's chr1, {CONTIGS['chr1']} bases); {FROM_READS}"
    )


def test_a_record_at_position_zero_is_not_compared(tmp_path: Path, fasta: Path) -> None:
    """The format allows position 0 for a telomere; there is no base to compare."""
    path = _write(tmp_path / "telomere.g.vcf", [*_at("0"), block("chr1", 1, 99)])

    assert _accepted(path, fasta).caller == "DeepVariant"


@pytest.mark.skipif(os.geteuid() == 0, reason="root reads any file")
def test_a_file_the_user_may_not_read(tmp_path: Path, fasta: Path) -> None:
    path = _write(tmp_path / "locked.g.vcf", RECORDS)
    path.chmod(0)

    assert _refusal(path, fasta) == f"{path}: cannot be read (Permission denied)"


def test_a_directory_and_a_pipe_are_named(tmp_path: Path, fasta: Path) -> None:
    folder = tmp_path / "folder.g.vcf"
    folder.mkdir()
    pipe = tmp_path / "pipe.g.vcf"
    os.mkfifo(pipe)

    assert _refusal(folder, fasta) == f"{folder}: a directory, not a file"
    assert _refusal(pipe, fasta) == f"{pipe}: not a regular file"


# --- DRAGEN's gVCF ----------------------------------------------------------------------

ALT = other_base(ref("chr1", 100))
DRAGEN_RECORDS = [
    dragen.block("chr1", 1, 99),
    dragen.variant("chr1", 100, [ALT], gt="0/1", ad=[9, 9]),
    dragen.block("chr1", 101, 4000),
    dragen.block("chrX", 1, 4000, filt="LowGQ", gq=0),
]
READS_BOTH = "genokeeper reads gVCFs from: DeepVariant, DRAGEN"


def test_a_dragen_gvcf_is_accepted(tmp_path: Path, fasta: Path) -> None:
    """The version is the run's, not the hash table's, which its header names first."""
    path = _write(tmp_path / "p.gvcf", DRAGEN_RECORDS, header=dragen.HEADER)

    assert check_calls(path, fasta) == Accepted(
        path=path, caller="DRAGEN", version="4.4.7", contigs="chr", older_scale=False
    )


def test_a_dragen_file_without_the_machine_learning_line(
    tmp_path: Path, fasta: Path
) -> None:
    path = _write(
        tmp_path / "p.gvcf", DRAGEN_RECORDS, header=_without(dragen.HEADER, "##ML=")
    )

    assert _accepted(path, fasta).older_scale
    deepvariant = _write(tmp_path / "person.g.vcf", RECORDS)
    assert not _accepted(deepvariant, fasta).older_scale


@pytest.mark.parametrize(
    ("caller", "older", "indel", "bound"),
    [
        ("DRAGEN", False, True, 40),
        ("DRAGEN", False, False, 0),
        ("DRAGEN", True, True, 40),
        ("DRAGEN", True, False, 40),
        ("DeepVariant", False, True, 0),
        ("DeepVariant", False, False, 0),
    ],
)
def test_the_bound_in_difficult_regions_by_caller_scale_and_kind(
    tmp_path: Path, caller: str, older: bool, indel: bool, bound: int
) -> None:
    accepted = Accepted(
        path=tmp_path, caller=caller, version="1", contigs="chr", older_scale=older
    )
    assert accepted.hard_gq(indel=indel) == bound


@pytest.mark.parametrize(
    ("line", "version"),
    [
        ('##DRAGENVersion=<ID=dragen,Version="SW: 05.121.645.4.0.3, HW: 1">', "4.0.3"),
        ('##DRAGENCommandLine=<ID=dragen,Version="SW: 07.021.624.3.10.4">', "3.10.4"),
        ('##DRAGENCommandLine=<ID=dragen,Version="JaneDoe">', calls.UNREADABLE_VERSION),
        ('##DRAGENCommandLine=<ID=dragen,Version="SW: 4.4">', calls.UNREADABLE_VERSION),
    ],
)
def test_the_dragen_version_is_the_last_three_numbers(
    tmp_path: Path, fasta: Path, line: str, version: str
) -> None:
    header = _without(dragen.HEADER, "##DRAGENCommandLine=<ID=dragen", "##source")
    path = _write(tmp_path / "p.gvcf", DRAGEN_RECORDS, header=f"{header}{line}\n")

    assert _accepted(path, fasta).version == version


def test_dosage_from_imputation_is_refused_under_a_dragen_header(
    tmp_path: Path, fasta: Path
) -> None:
    header = dragen.HEADER + IMPUTED.format("DS")
    path = _write(tmp_path / "p.gvcf", DRAGEN_RECORDS, header=header)

    assert _refusal(path, fasta) == (
        f"{path}: imputed genotypes (FORMAT DS), not sequencing calls"
    )


def test_dragens_plain_vcf_is_sent_to_the_gvcf(tmp_path: Path, fasta: Path) -> None:
    """Its GP is the caller's own, so the file is not called imputed."""
    header = _without(dragen.HEADER, "##FORMAT=<ID=MIN_DP")
    listed = DRAGEN_RECORDS[1].replace(",<NON_REF>", "")
    path = _write(tmp_path / "p.vcf", [listed], header=header)

    assert _refusal(path, fasta) == (
        f"{path}: lists only variant sites, so a site it does not list could be"
        " reference or unread; pass the gVCF, or a DNBSEQ-T7 run's BAM or CRAM as --reads. DRAGEN"
        " names its gVCF *.hard-filtered.gvcf.gz"
    )


@pytest.mark.parametrize(
    ("header", "records", "caller", "odd"),
    [
        (dragen.HEADER, RECORDS, "DRAGEN 4.4.7", "ALT <*> at chr1:1"),
        (
            dragen.HEADER,
            [DRAGEN_RECORDS[0].replace(":MIN_DP", "").removesuffix(":17")],
            "DRAGEN 4.4.7",
            "a reference block without MIN_DP at chr1:1",
        ),
    ],
)
def test_the_header_and_the_records_must_agree(
    tmp_path: Path,
    fasta: Path,
    header: str,
    records: list[str],
    caller: str,
    odd: str,
) -> None:
    path = _write(tmp_path / "p.gvcf", records, header=header)

    assert _refusal(path, fasta) == (
        f"{path}: its header says {caller}, but its records are not written as"
        f" {caller.split()[0]} writes a gVCF ({odd}); {READS_BOTH}"
    )


def test_a_header_that_names_dragen_by_its_source_alone(
    tmp_path: Path, fasta: Path
) -> None:
    header = _without(dragen.HEADER, "##DRAGENCommandLine")
    path = _write(tmp_path / "p.gvcf", DRAGEN_RECORDS, header=header)

    assert _refusal(path, fasta) == (
        f"{path}: its header names DRAGEN and gives no version (no DRAGENCommandLine or"
        " DRAGENVersion line with ID=dragen), so what wrote it cannot be told"
    )


def test_gatks_gvcf_is_named_and_refused(tmp_path: Path, fasta: Path) -> None:
    """GATK writes `<NON_REF>` too: the records alone do not tell it from DRAGEN."""
    header = _without(dragen.HEADER, "##DRAGEN", "##source", "##FORMAT=<ID=GP")
    header += '##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="x">\n'
    path = _write(tmp_path / "p.g.vcf", DRAGEN_RECORDS, header=header)

    assert _refusal(path, fasta) == f"{path}: called by GATK; {READS_BOTH}"
