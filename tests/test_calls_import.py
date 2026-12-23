"""The import of an accepted gVCF: what the run's steps read in place of its own call.

Invented files on the mini reference; bcftools runs for real.
"""

from pathlib import Path

import pysam
import pytest
from fixtures.gvcf_mini import (
    CONTIGS,
    HEADER,
    block,
    other_base,
    ref,
    variant,
    write_fasta,
    write_gvcf,
)

from genokeeper.calls import (
    CallsRefused,
    Imported,
    check_calls,
    import_calls,
    judge_whole_genome,
)
from genokeeper.config import load_grading
from genokeeper.genotype.gvcf import NOCALL_REASON, calls_at
from genokeeper.store.db import RowType

pytestmark = pytest.mark.tools

QC = load_grading().qc
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tperson"
HET = ("chr1", 100, ref("chr1", 100), other_base(ref("chr1", 100)))
RECORDS = [
    block("chr1", 1, 99),
    variant("chr1", 100, 1, [HET[3]], gt="0/1", gq=40, ad=[9, 9]),
    variant(
        "chr1", 101, 1, [other_base(ref("chr1", 101))], gt="0/0", gq=20, ad=[15, 3],
        filt="RefCall",
    ),
    block("chr1", 102, 2000),
    block("chr1", 2001, 3000, gq=1, min_dp=0),
    block("chr1", 3001, 4000, gq=0, gt="./."),
    block("chrX", 1, 4000),
]  # fmt: skip


def diploid(chrom: str, pos: int) -> bool:
    del chrom, pos
    return False


def _imported(
    tmp_path: Path,
    records: list[str],
    *,
    contigs: dict[str, int] | None = CONTIGS,
    header: str = HEADER,
) -> Imported:
    fasta = write_fasta(tmp_path / "ref" / "ref.fa")
    lines = "".join(
        f"##contig=<ID={c},length={n}>\n" for c, n in (contigs or {}).items()
    )
    source = tmp_path / "person.g.vcf"
    source.write_text(
        header + lines + COLUMNS + "\n" + "".join(f"{r}\n" for r in records)
    )
    accepted = check_calls(source, fasta)
    assert accepted is not None
    out = tmp_path / "out"
    out.mkdir()
    return import_calls(accepted, fasta, out, name="sample", min_dp=10)


def test_import_writes_an_indexed_gvcf_under_the_runs_sample_name(
    tmp_path: Path,
) -> None:
    imported = _imported(tmp_path, RECORDS)

    assert imported.gvcf == tmp_path / "out" / "sample.g.vcf.gz"
    with pysam.VariantFile(str(imported.gvcf)) as gvcf:
        assert list(gvcf.header.samples) == ["sample"]
        assert [r.pos for r in gvcf.fetch("chr1", 99, 101)] == [100, 101]
    assert sorted(p.name for p in (tmp_path / "out").iterdir()) == [
        "sample.g.vcf.gz",
        "sample.g.vcf.gz.tbi",
        "sample.vcf.gz",
        "sample.vcf.gz.tbi",
    ]


def test_the_derived_vcf_holds_the_variant_records_without_the_unseen_allele(
    tmp_path: Path,
) -> None:
    imported = _imported(tmp_path, RECORDS)

    with pysam.VariantFile(str(imported.vcf)) as vcf:
        records = list(vcf.fetch())
    assert [(r.pos, r.alts, list(r.filter)) for r in records] == [
        (100, (HET[3],), ["PASS"]),
        (101, (other_base(ref("chr1", 101)),), ["RefCall"]),
    ]
    assert records[0].samples[0]["AD"] == (9, 9)
    assert records[0].samples[0]["VAF"] == pytest.approx((0.5,))


def test_pass_on_a_blocks_empty_filter_changes_nothing_a_run_reads(
    tmp_path: Path,
) -> None:
    """bcftools writes `PASS` on a block's empty FILTER in the import's pass. The gVCF is
    opened by the reader alone, which reads a block the same under either; the steps that
    keep to `PASS` read the derived VCF, which holds no block."""
    imported = _imported(tmp_path, RECORDS)
    as_written = write_gvcf(tmp_path / "written" / "sample.g.vcf.gz", RECORDS)
    fasta = tmp_path / "ref" / "ref.fa"
    claims = [
        HET,
        ("chr1", 101, ref("chr1", 101), other_base(ref("chr1", 101))),
        *(
            (chrom, pos, ref(chrom, pos), other_base(ref(chrom, pos)))
            for chrom, pos in (
                ("chr1", 50),
                ("chr1", 2500),
                ("chr1", 3500),
                ("chrX", 7),
            )
        ),
    ]

    def filters(path: Path) -> set[tuple[str, ...]]:
        with pysam.VariantFile(str(path)) as gvcf:
            return {
                tuple(str(name) for name in r.filter)
                for r in gvcf.fetch()
                if r.alts == ("<*>",)
            }

    def read(path: Path, scratch: str) -> object:
        return calls_at(
            path, claims, fasta=fasta, haploid=diploid, scratch=tmp_path / scratch
        )

    assert (filters(as_written), filters(imported.gvcf)) == ({()}, {("PASS",)})
    assert read(imported.gvcf, "a") == read(as_written, "b")
    with pysam.VariantFile(str(imported.vcf)) as vcf:
        assert all("<*>" not in (r.alts or ()) for r in vcf.fetch())


def test_plain_contig_names_are_read_at_chr_names(tmp_path: Path) -> None:
    plain = [r.replace("chr", "", 1) for r in RECORDS]
    renamed = {name.removeprefix("chr"): length for name, length in CONTIGS.items()}
    decoy = (
        "KI270742.1\t1\t.\tA\t<*>\t0\t.\tEND=500\tGT:GQ:MIN_DP:PL\t0/0:50:17:0,51,509"
    )
    imported = _imported(
        tmp_path, [*plain, decoy], contigs={**renamed, "KI270742.1": 500}
    )
    fasta = tmp_path / "ref" / "ref.fa"
    with pysam.VariantFile(str(imported.gvcf)) as gvcf:
        assert {r.chrom for r in gvcf.fetch()} == set(CONTIGS)

    called = calls_at(
        imported.gvcf, [HET], fasta=fasta, haploid=diploid, scratch=tmp_path / "scratch"
    )[HET]

    assert (called.dosage, called.gq) == ("1", 40)


@pytest.mark.parametrize("style", ["chr", "plain"])
def test_a_file_name_that_begins_with_a_dash_is_read_as_a_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, style: str
) -> None:
    """bcftools would read `-oPWNED.g.vcf` as its option `-o` and write that file."""
    fasta = write_fasta(tmp_path / "ref" / "ref.fa")
    records, contigs = RECORDS, CONTIGS
    if style == "plain":
        records = [r.replace("chr", "", 1) for r in RECORDS]
        contigs = {name.removeprefix("chr"): n for name, n in CONTIGS.items()}
    lines = "".join(f"##contig=<ID={c},length={n}>\n" for c, n in contigs.items())
    monkeypatch.chdir(tmp_path)
    source = Path("-oPWNED.g.vcf")
    source.write_text(HEADER + lines + COLUMNS + "\n" + "\n".join(records) + "\n")
    accepted = check_calls(source, fasta)
    assert accepted is not None
    (tmp_path / "out").mkdir()

    imported = import_calls(accepted, fasta, tmp_path / "out", name="sample", min_dp=10)

    assert not Path("PWNED.g.vcf").exists()
    with pysam.VariantFile(str(imported.gvcf)) as gvcf:
        assert sum(1 for _ in gvcf) == len(RECORDS)


def test_a_header_without_contig_lengths_is_imported(tmp_path: Path) -> None:
    imported = _imported(tmp_path, RECORDS, contigs=None)
    fasta = tmp_path / "ref" / "ref.fa"

    called = calls_at(
        imported.gvcf, [HET], fasta=fasta, haploid=diploid, scratch=tmp_path / "scratch"
    )[HET]

    assert called.dosage == "1"


def test_autosome_covered_counts_called_bases_at_the_readers_depth(
    tmp_path: Path,
) -> None:
    # chr1 is the mini reference's one autosome: 99 + 2 + 1899 of its 4000 bases are under
    # a called genotype at 10 reads or more; the block with no reads and the no-call block
    # are not, and chrX is not an autosome.
    imported = _imported(tmp_path, RECORDS)
    assert imported.autosome_covered == pytest.approx(2000 / 4000)
    assert imported.made_no_call == 0


def test_a_file_that_is_not_a_whole_genome_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "exome.g.vcf.gz"
    good = {"titv": 2.05, "het_hom": 1.5}

    judge_whole_genome(path, 0.93, good, QC, floor=0.8, min_dp=10)
    with pytest.raises(CallsRefused) as refused:
        judge_whole_genome(path, 0.031, good, QC, floor=0.8, min_dp=10)
    assert str(refused.value) == (
        f"{path}: its calls cover 3.1% of the autosomes at 10 reads or more, and a whole"
        " genome's cover at least 80%: an exome, a panel or a filtered file, not one"
        " whole germline genome"
    )


def test_calls_that_do_not_look_germline_are_refused(tmp_path: Path) -> None:
    path = tmp_path / "odd.g.vcf.gz"

    with pytest.raises(CallsRefused) as refused:
        judge_whole_genome(
            path, 0.93, {"titv": 1.2, "het_hom": 1.5}, QC, floor=0.8, min_dp=10
        )
    assert str(refused.value) == (
        f"{path}: not one whole germline genome by its calls:"
        f" titv 1.2 < {QC.min_titv:.4g}"
    )


def test_records_on_a_contig_the_reference_lacks_are_left_out(tmp_path: Path) -> None:
    # A GRCh38 file aligned to a reference with decoys or alternate contigs: the lab's
    # reference has no such contig, no claim is on one, and the rest must still be read.
    decoy = (
        "chrUn_decoy\t1\t.\tA\t<*>\t0\t.\tEND=500\tGT:GQ:MIN_DP:PL\t0/0:50:17:0,51,509"
    )
    filtered = (
        "chrUn_decoy\t501\t.\tA\tC,<*>\t0\tLowQual\t.\tGT:GQ:DP:AD\t0/1:3:9:5,4,0"
    )
    # A `1` in a file of `chr1` names is another contig to bcftools, and left out too:
    # what is measured is the file written, not the file given read under other names.
    other_names = [
        block("chr1", 1, 2999).replace("chr1", "1", 1),
        variant(
            "chr1", 3000, 1, [other_base(ref("chr1", 3000))], gt="0/1", gq=3,
            ad=[5, 4], filt="LowQual",
        ).replace("chr1", "1", 1),
    ]  # fmt: skip
    imported = _imported(
        tmp_path,
        [*RECORDS, decoy, filtered, *other_names],
        contigs={**CONTIGS, "chrUn_decoy": 600, "1": CONTIGS["chr1"]},
    )
    fasta = tmp_path / "ref" / "ref.fa"
    # A record that is left out is not one the import made a no-call, nor covers a base.
    assert imported.made_no_call == 0
    assert imported.autosome_covered == pytest.approx(2000 / 4000)

    with pysam.VariantFile(str(imported.gvcf)) as gvcf:
        assert {r.chrom for r in gvcf.fetch()} == set(CONTIGS)
    called = calls_at(
        imported.gvcf, [HET], fasta=fasta, haploid=diploid, scratch=tmp_path / "scratch"
    )[HET]
    assert called.dosage == "1"


# --- a record its caller filtered, or whose filter was cleared ---------------------------

DELETION = ("chr1", 3001, ref("chr1", 3001, 4), ref("chr1", 3001))
FILTERED = [
    block("chr1", 1, 99),
    variant("chr1", 100, 1, [HET[3]], gt="0/1", gq=3, ad=[9, 9], filt="LowQual"),
    block("chr1", 101, 1000),
    variant(
        "chr1", 1001, 4, [ref("chr1", 1001)], gt="0/1", gq=3, ad=[8, 8], filt="LowQual"
    ),
    block("chr1", 1005, 3002),
    variant(
        "chr1", 3003, 1, [other_base(ref("chr1", 3003))], gt="1/1", gq=3, ad=[0, 9],
        filt="Foo;LowQual",
    ),
    block("chr1", 3004, 3500),
    block("chr1", 3501, 4000).replace("\t.\tEND=", "\tLowQual\tEND=", 1),
    block("chrX", 1, 4000),
]  # fmt: skip
CLAIMS = [
    HET,  # at the filtered record
    ("chr1", 1003, ref("chr1", 1003), other_base(ref("chr1", 1003))),  # a base it spans
    DELETION,  # an allele that deletes its position
    (
        "chr1",
        3600,
        ref("chr1", 3600),
        other_base(ref("chr1", 3600)),
    ),  # a filtered block
]


def test_a_record_its_caller_filtered_is_imported_as_a_no_call(tmp_path: Path) -> None:
    """A variant record under another filter than PASS, RefCall and NoCall (DeepVariant
    declares `LowQual`) holds no genotype the run may read: the import writes it as a
    no-call, so the reader, unchanged, gives every claim it touches as unknown."""
    header = HEADER.replace(
        "##FILTER=<ID=PASS", '##FILTER=<ID=Foo,Description="x">\n##FILTER=<ID=PASS', 1
    )
    imported = _imported(tmp_path, FILTERED, header=header)

    assert imported.made_no_call == 4
    # None of the four counts as covered: 99 + 900 + 1998 + 497 block bases of chr1.
    assert imported.autosome_covered == pytest.approx(3494 / 4000)
    with pysam.VariantFile(str(imported.gvcf)) as gvcf:
        written = {
            r.pos: (list(r.filter.keys()), r.samples[0]["GT"])
            for r in gvcf
            if r.alts != ("<*>",) or r.pos == 3501
        }
    assert written == {
        100: (["NoCall"], (None, None)),
        1001: (["NoCall"], (None, None)),
        3003: (["NoCall"], (None, None)),
        3501: (["NoCall"], (None, None)),
    }
    fasta = tmp_path / "ref" / "ref.fa"
    called = calls_at(
        imported.gvcf,
        CLAIMS,
        fasta=fasta,
        haploid=diploid,
        scratch=tmp_path / "scratch",
    )
    for claim in CLAIMS:
        assert called[claim].dosage == "unknown", claim
        assert called[claim].row_type == RowType.NOCALL, claim
        assert called[claim].warnings == (NOCALL_REASON,), claim
    with pysam.VariantFile(str(imported.vcf)) as vcf:
        assert all(r.samples[0]["GT"] == (None, None) for r in vcf)


def test_the_reader_itself_still_stops_at_an_unknown_filter(tmp_path: Path) -> None:
    """The rule is the import's alone: a gVCF read as it is, which is how a run from
    reads and the calibration read their own caller's, raises as before."""
    fasta = write_fasta(tmp_path / "ref" / "ref.fa")
    raw = write_gvcf(tmp_path / "raw.g.vcf.gz", FILTERED)

    with pytest.raises(ValueError, match="unexpected FILTER 'LowQual'"):
        calls_at(raw, [HET], fasta=fasta, haploid=diploid, scratch=tmp_path / "scratch")
