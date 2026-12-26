"""The import of an accepted gVCF: what the run's steps read in place of its own call.

Invented files on the mini reference; bcftools runs for real.
"""

from collections.abc import Sequence
from pathlib import Path

import pysam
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
    write_gvcf,
)

from genokeeper import calls as calls_module
from genokeeper.calls import (
    CallsRefused,
    Imported,
    check_calls,
    import_calls,
    judge_whole_genome,
)
from genokeeper.config import load_grading
from genokeeper.genotype import gvcf as reader
from genokeeper.genotype.gvcf import (
    MASKED_REASON,
    NO_COVERAGE_REASON,
    NOCALL_REASON,
    calls_at,
)
from genokeeper.regions import Interval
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


# Two masked intervals of the mini chr1, 0-based half-open: bases 2001-2100 and 3001-3050.
MASK = [("chr1", 2000, 2100), ("chr1", 3000, 3050)]
# A file called on the reference without the mask: a record on every base, the masked
# ones among them, each with the base the unmasked reference has.
UNMASKED = [
    block("chr1", 1, 1995),
    # A deletion that starts before the mask and whose REF reaches into it.
    variant("chr1", 1996, 8, [ref("chr1", 1996)], gt="0/1", gq=40, ad=[9, 9]),
    block("chr1", 2004, 2050),
    variant("chr1", 2051, 1, [other_base(ref("chr1", 2051))], gt="0/1", gq=40, ad=[9, 9]),
    block("chr1", 2052, 2150),  # starts in the mask, ends after it
    block("chr1", 2151, 3010),  # starts before the second interval, ends in it
    block("chr1", 3011, 3040),
    block("chr1", 3041, 4000),  # starts in the mask, ends after it
    block("chrX", 1, 4000),
]  # fmt: skip


def diploid(chrom: str, pos: int) -> bool:
    del chrom, pos
    return False


def _masked_fasta(path: Path) -> Path:
    """The mini reference with `MASK`'s bases as N, as the lab's reference has the GRC
    false duplications."""
    write_fasta(path)
    lines = path.read_text().splitlines()
    out: list[str] = []
    for name, seq in SEQUENCES.items():
        bases = list(seq)
        for chrom, start, end in MASK:
            if chrom == name:
                bases[start:end] = "N" * (end - start)
        out.append(f">{name}")
        out += ["".join(bases[i : i + 60]) for i in range(0, len(bases), 60)]
    assert len(out) == len(lines)
    path.write_text("\n".join(out) + "\n")
    pysam.faidx(str(path))
    return path


def _imported(
    tmp_path: Path,
    records: list[str],
    *,
    contigs: dict[str, int] | None = CONTIGS,
    header: str = HEADER,
    masked: bool = False,
    copies: Sequence[Interval] = (),
) -> Imported:
    fasta = (_masked_fasta if masked else write_fasta)(tmp_path / "ref" / "ref.fa")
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
    return import_calls(
        accepted,
        fasta,
        out,
        name="sample",
        min_dp=10,
        mask=MASK if masked else (),
        copies=copies,
    )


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

    imported = import_calls(
        accepted, fasta, tmp_path / "out", name="sample", min_dp=10, mask=()
    )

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


@pytest.mark.parametrize(
    "undeclared", [("NoCall",), ("RefCall",), ("RefCall", "NoCall")]
)
@pytest.mark.parametrize("prefix", ["chr", ""])
def test_a_file_that_does_not_declare_deepvariants_filters_is_imported_the_same(
    tmp_path: Path, undeclared: tuple[str, ...], prefix: str
) -> None:
    """bcftools refuses an expression that names a filter the header does not declare.
    A record under one keeps it: a RefCall stays a reference, a NoCall a no-call."""
    alt = other_base(ref("chr1", 102))
    nocall = variant("chr1", 102, 1, [alt], gt="./.", gq=0, ad=[1, 1], filt="NoCall")
    records = [*RECORDS[:3], nocall, *RECORDS[3:]]
    declared = HEADER.splitlines(keepends=True)
    kept = [x for x in declared if not any(f"<ID={u}," in x for u in undeclared)]
    assert len(declared) - len(kept) == len(undeclared)
    imported = _imported(
        tmp_path,
        [prefix + r.removeprefix("chr") for r in records],
        header="".join(kept),
        contigs={prefix + c.removeprefix("chr"): n for c, n in CONTIGS.items()},
    )

    assert imported.made_no_call == 0
    with pysam.VariantFile(str(imported.vcf)) as vcf:
        assert [(r.pos, list(r.filter.keys())) for r in vcf] == [
            (100, ["PASS"]),
            (101, ["RefCall"]),
            (102, ["NoCall"]),
        ]


def test_records_on_the_references_masked_bases_are_left_out_and_counted(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The lab's reference has N where GRCh38 falsely duplicates a region, and a file
    called without that mask holds records there. A record that starts on a masked base,
    and a variant record whose REF reaches one, is left out: `bcftools norm`, which the
    reader and VEP's input run against the lab's reference, stops at each. A reference
    block that starts before the mask and ends in it is kept whole: its own REF base is
    the reference's, and the reader answers a claim in the mask from the mask."""
    imported = _imported(tmp_path, UNMASKED, masked=True)

    assert (imported.in_mask, imported.unmasked) == (6, True)
    assert imported.made_no_call == 0
    with pysam.VariantFile(str(imported.gvcf)) as gvcf:
        kept = [(r.chrom, r.pos, r.stop) for r in gvcf]
    assert kept == [("chr1", 1, 1995), ("chr1", 2151, 3010), ("chrX", 1, 4000)]
    with pysam.VariantFile(str(imported.vcf)) as vcf:
        assert list(vcf) == []
    # Only the two kept blocks' bases outside nothing: 1995 + 860 of chr1's 4000.
    assert imported.autosome_covered == pytest.approx((1995 + 860) / 4000)
    monkeypatch.setattr(reader, "load_mask", lambda: MASK)
    claims = [
        ("chr1", p, ref("chr1", p), other_base(ref("chr1", p)))
        for p in (1990, 2051, 2120, 3005, 3060)
    ]
    called = calls_at(
        imported.gvcf,
        claims,
        fasta=tmp_path / "ref" / "ref.fa",
        haploid=diploid,
        scratch=tmp_path / "scratch",
    )
    # 1990 is 6 bases before the deletion the reader would have normalised and stopped at.
    assert [(called[c].dosage, called[c].warnings) for c in claims] == [
        ("0", ()),
        ("unknown", (MASKED_REASON,)),
        ("unknown", (NO_COVERAGE_REASON,)),
        ("unknown", (MASKED_REASON,)),
        ("unknown", (NO_COVERAGE_REASON,)),
    ]


def test_a_file_called_on_the_masked_reference_has_nothing_in_the_mask(
    tmp_path: Path,
) -> None:
    """A caller writes no call on N, so such a file holds no record with a real base in
    the mask: the observation that tells the two kinds of file apart."""
    records = [
        block("chr1", 1, 2000),
        block("chr1", 2001, 2100).replace(f"\t{ref('chr1', 2001)}\t<*>", "\tN\t<*>", 1),
        block("chr1", 2101, 3000),
        block("chr1", 3051, 4000),
        block("chrX", 1, 4000),
    ]
    imported = _imported(tmp_path, records, masked=True)

    assert (imported.in_mask, imported.unmasked) == (1, False)
    with pysam.VariantFile(str(imported.gvcf)) as gvcf:
        assert [r.pos for r in gvcf.fetch("chr1")] == [1, 2101, 3051]


def test_a_ref_base_that_is_not_the_references_stops_the_import(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The gate compares the first records with the reference; past them the import runs
    the check the reader and VEP's input run later (`bcftools norm`), so a file that
    disagrees is refused here in one line and not by a tool after hours of steps."""
    wrong = other_base(ref("chr1", 3500))
    records = [
        block("chr1", 1, 3499),
        variant("chr1", 3500, 1, ["A" if wrong != "A" else "C"], gt="0/1", gq=40, ad=[9, 9])
        .replace(f"\t{ref('chr1', 3500)}\t", f"\t{wrong}\t", 1),
        block("chr1", 3501, 4000),
        block("chrX", 1, 4000),
    ]  # fmt: skip
    monkeypatch.setattr(calls_module, "SAMPLE", 1)

    with pytest.raises(CallsRefused) as refused:
        _imported(tmp_path, records)

    assert str(refused.value) == (
        f"{tmp_path / 'person.g.vcf'}: a REF base past its first records is not the"
        " reference's, so not a GRCh38 file as its caller wrote it (lifted over, or"
        " edited); genokeeper reads GRCh38. With the BAM, CRAM or FASTQ of a"
        " DNBSEQ-T7 run, run from the reads (--reads)"
    )
    assert list((tmp_path / "out").iterdir()) == []


def test_the_reader_itself_still_stops_at_an_unknown_filter(tmp_path: Path) -> None:
    """The rule is the import's alone: a gVCF read as it is, which is how a run from
    reads and the calibration read their own caller's, raises as before."""
    fasta = write_fasta(tmp_path / "ref" / "ref.fa")
    raw = write_gvcf(tmp_path / "raw.g.vcf.gz", FILTERED)

    with pytest.raises(ValueError, match="unexpected FILTER 'LowQual'"):
        calls_at(raw, [HET], fasta=fasta, haploid=diploid, scratch=tmp_path / "scratch")


# --- DRAGEN's gVCF ----------------------------------------------------------------------

ALT_200 = other_base(ref("chr1", 200))


def test_a_dragen_gvcf_is_imported_with_what_is_read_and_nothing_else(
    tmp_path: Path,
) -> None:
    """GQ 0 is DRAGEN's "no evidence", under `LowGQ` or, in old files, under `PASS`. A
    record may carry one AF for two ALTs, which `bcftools view -A` refuses."""
    records = [
        dragen.block("chr1", 1, 99),
        dragen.variant("chr1", 100, [HET[3]], gt="0/1", ad=[9, 9], af="0.5"),
        dragen.variant("chr1", 200, [ALT_200], gt="1/2", ad=[1, 9]),
        dragen.block("chr1", 201, 300, gq=0),
        dragen.block("chr1", 301, 400, gq=0, filt="LowGQ"),
        dragen.block("chr1", 401, 4000, gq=1),
        dragen.block("chrX", 1, 4000),
    ]
    imported = _imported(tmp_path, records, header=dragen.HEADER)

    assert imported.made_no_call == 2
    with pysam.VariantFile(str(imported.gvcf)) as gvcf:
        assert set(gvcf.header.formats) == {"GT", "GQ", "DP", "MIN_DP", "AD"}
        assert set(gvcf.header.info) == {"END"}
        blocks = {r.pos: r.samples[0]["GT"] for r in gvcf if r.alts == ("<NON_REF>",)}
    assert blocks == {
        1: (0, 0),
        201: (None, None),
        301: (None, None),
        401: (0, 0),
    }
    with pysam.VariantFile(str(imported.vcf)) as vcf:
        variants = [
            (r.pos, r.alts, list(r.filter), r.samples[0]["GT"], r.samples[0]["AD"])
            for r in vcf
        ]
    assert variants == [
        (100, (HET[3],), ["PASS"], (0, 1), (9, 9)),
        (200, (ALT_200,), ["NoCall"], (None, None), (1, 9)),
    ]


COPIES = [("chr1", 499, 700)]


def _around_the_mask(
    *covered: tuple[int, int], copy: tuple[int, int, int] = (500, 700, 20)
) -> list[str]:
    """Blocks at depth 20 over the mini genome outside `MASK`; `copy`, the block (start,
    end, depth) over `COPIES`; and one over each of `covered`, in the mask."""
    outside = [(1, 499, 20), (701, 2000, 20), (2101, 3000, 20), (3051, 4000, 20)]
    spans = sorted([*outside, copy, *((a, b, 20) for a, b in covered)])
    return [
        *(dragen.block("chr1", a, b, min_dp=depth) for a, b, depth in spans),
        dragen.block("chrX", 1, 4000),
    ]


@pytest.mark.parametrize(
    ("records", "unmasked"),
    [
        pytest.param(_around_the_mask((2100, 2100)), False, id="an edge base"),
        pytest.param(_around_the_mask(), False, id="nothing in the mask"),
        pytest.param(_around_the_mask((2099, 2100)), True, id="over 1% of the mask"),
        pytest.param(
            _around_the_mask((2100, 2100), copy=(500, 700, 16)),
            True,
            id="thin true copies",
        ),
        pytest.param(
            _around_the_mask(copy=(500, 700, 17)), False, id="depth at the bound"
        ),
        pytest.param(
            _around_the_mask(copy=(500, 590, 20)),
            True,
            id="true copies mostly without records",
        ),
    ],
)
def test_a_dragen_file_is_masked_by_two_proofs(
    tmp_path: Path, records: list[str], unmasked: bool
) -> None:
    imported = _imported(
        tmp_path, records, header=dragen.HEADER, masked=True, copies=COPIES
    )

    assert imported.unmasked is unmasked


def test_a_dragen_block_that_runs_into_the_mask_covers_it(tmp_path: Path) -> None:
    """It starts before the mask, so it is kept; the bases it covers there count."""
    records = _around_the_mask()
    spans = dragen.block("chr1", 701, 2050, min_dp=20)
    records = [spans if "END=2000" in r else r for r in records]

    imported = _imported(
        tmp_path, records, header=dragen.HEADER, masked=True, copies=COPIES
    )

    assert (imported.in_mask, imported.unmasked) == (0, True)


def test_the_masks_share_is_taken_on_the_chromosomes_alone(tmp_path: Path) -> None:
    records = _around_the_mask((2100, 2100), (3001, 3001))
    source = write_gvcf(tmp_path / "p.g.vcf.gz", records)
    mask = [*MASK, ("chrUn_x", 0, 1000)]

    assert calls_module._mask_covered(str(source), mask) == pytest.approx(2 / 150)


def test_one_real_base_in_the_mask_still_tells_a_deepvariant_file(
    tmp_path: Path,
) -> None:
    records = [
        block("chr1", 1, 2000),
        block("chr1", 2100, 2100),
        block("chrX", 1, 4000),
    ]

    assert _imported(tmp_path, records, masked=True).unmasked
