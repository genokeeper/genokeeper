"""The gVCF call layer: a genotype, or unknown with its reason, at every claimed allele.

Records are DeepVariant 1.10's real shapes (`fixtures.gvcf_mini`); `bcftools norm` runs for
real, so these tests need bcftools.
"""

import ast
import tempfile
from collections.abc import Callable
from dataclasses import replace
from pathlib import Path

import pysam
import pytest
from fixtures import gvcf_dragen as dragen
from fixtures.gvcf_mini import (
    HOMOPOLYMER,
    PAR_END,
    SEQUENCES,
    block,
    other_base,
    ref,
    star_record,
    variant,
    write_fasta,
    write_gvcf,
)

from genokeeper import masking
from genokeeper.calibrate.table import VERSION_KEYS, CalibrationTable
from genokeeper.config import load_grading
from genokeeper.genotype import gvcf as gvcf_module
from genokeeper.genotype.gvcf import (
    INDEL_BLOCK_WARNING,
    INSIDE_DELETION_REASON,
    MASKED_REASON,
    MULTI_BASE_REASON,
    NO_COVERAGE_REASON,
    NOCALL_REASON,
    OTHER_ALLELE_WARNING,
    Called,
    calls_at,
)
from genokeeper.genotype.reliability import (
    DEPTH_WARNING,
    HAPLOID_HET,
    OUTSIDE_CALIBRATED,
    Reliability,
    StrataIndex,
    grade_called,
)
from genokeeper.store.db import Level, RowType
from genokeeper.tools import ToolFailed, run_tool

pytestmark = pytest.mark.tools

GRADING = load_grading()
NO_STRATA = StrataIndex.from_beds({})
# No benchmark and no cells: every call is graded from its GQ, as outside HG003's benchmark
# (the measured grades: tests/test_reliability.py).
UNMEASURED = CalibrationTable(
    cells={}, versions={key: f"{key}-value" for key in VERSION_KEYS}
)
MEDIANS = {"chr1": 30.0, "chrX": 15.0}

type Claim = tuple[str, int, str, str]


def diploid(chrom: str, pos: int) -> bool:
    del chrom, pos
    return False


def male(chrom: str, pos: int) -> bool:
    """One copy: a male's chrX outside the mini PAR."""
    return chrom == "chrX" and pos > PAR_END


def _calls(
    tmp_path: Path,
    records: list[str],
    claims: list[Claim],
    haploid: Callable[[str, int], bool] = diploid,
) -> dict[Claim, Called]:
    fasta = write_fasta(tmp_path / "ref.fa")
    gvcf = write_gvcf(tmp_path / "mini.g.vcf.gz", records)
    return calls_at(gvcf, claims, fasta=fasta, haploid=haploid, scratch=tmp_path)


def _snv(chrom: str, pos: int, k: int = 0) -> Claim:
    base = ref(chrom, pos)
    return (chrom, pos, base, other_base(base, k))


def _grade(
    called: Called, claim: Claim, *, indel: bool = False, haploid: bool = False
) -> Reliability:
    return grade_called(
        called,
        claim[0],
        claim[1],
        strata=NO_STRATA,
        medians=MEDIANS,
        grading=GRADING,
        indel=indel,
        haploid=haploid,
        table=UNMEASURED,
        benchmark=NO_STRATA,
    )


def test_variant_record_dosage(tmp_path: Path) -> None:
    het, hom = _snv("chr1", 2001), _snv("chr1", 2101)
    records = [
        block("chr1", 1900, 2000),
        variant("chr1", 2001, 1, [het[3]], gt="0/1", gq=37, ad=[14, 16]),
        block("chr1", 2002, 2100),
        variant("chr1", 2101, 1, [hom[3]], gt="1/1", gq=40, ad=[0, 26]),
        block("chr1", 2102, 2200),
    ]
    calls = _calls(tmp_path, records, [het, hom])
    assert replace(calls[het], vaf=None) == Called(
        gt="0/1",
        dosage="1",
        row_type=RowType.PASS,
        gq=37,
        dp=30,
        ad=(14, 16, 0),
        vaf=None,
        warnings=(),
    )
    assert calls[het].vaf == pytest.approx(16 / 30, abs=1e-5)
    assert (calls[hom].gt, calls[hom].dosage, calls[hom].gq) == ("1/1", "2", 40)


def test_called_alleles_written_only_under_the_runs_work_dir(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The alleles `bcftools norm` reads (the user's calls) go under the run's work
    directory, which the deny rules cover, and are gone afterwards; never the system temp."""
    system_tmp = tmp_path / "system-tmp"
    system_tmp.mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(system_tmp))
    scratch = tmp_path / "reports" / "work"
    scratch.mkdir(parents=True)
    read: list[Path] = []

    def spy(args: list[str]) -> str:
        read.append(Path(args[-1]))
        return run_tool(args)

    monkeypatch.setattr(gvcf_module, "run_tool", spy)
    het = _snv("chr1", 2001)
    records = [variant("chr1", 2001, 1, [het[3]], gt="0/1", gq=37, ad=[14, 16])]
    fasta = write_fasta(tmp_path / "ref.fa")
    gvcf = write_gvcf(tmp_path / "mini.g.vcf.gz", records)
    calls = calls_at(gvcf, [het], fasta=fasta, haploid=diploid, scratch=scratch)
    assert calls[het].dosage == "1"
    assert len(read) == 2  # the claims, then the gVCF's records near them
    assert all(p.is_relative_to(scratch) and not p.exists() for p in read)
    assert (list(scratch.iterdir()), list(system_tmp.iterdir())) == ([], [])


def test_refcall_zero_with_network_gq(tmp_path: Path) -> None:
    claim = _snv("chr1", 3001)
    # A RefCall deletion: its REF span has no block (as after a called deletion).
    spanned = _snv("chr1", 3202)
    records = [
        block("chr1", 2900, 3000),
        variant(
            "chr1",
            3001,
            1,
            [claim[3]],
            gt="0/0",
            gq=32,
            ad=[10, 2],
            filt="RefCall",
            qual=0,
        ),
        block("chr1", 3002, 3200),
        variant(
            "chr1",
            3201,
            3,
            [ref("chr1", 3201)],
            gt="0/0",
            gq=21,
            ad=[12, 3],
            filt="RefCall",
            qual=0,
        ),
        block("chr1", 3204, 3300),
    ]
    calls = _calls(tmp_path, records, [claim, spanned])
    assert (calls[spanned].dosage, calls[spanned].row_type, calls[spanned].gq) == (
        "0",
        RowType.REFCALL,
        21,
    )
    called = calls[claim]
    assert (called.gt, called.dosage, called.row_type, called.gq) == (
        "0/0",
        "0",
        RowType.REFCALL,
        32,
    )
    assert called.warnings == ()


def test_block_zero_with_block_gq(tmp_path: Path) -> None:
    inside, capped, shallow = _snv("chr1", 1550), _snv("chr1", 1750), _snv("chr1", 1950)
    records = [
        block("chr1", 1500, 1600, gq=37, min_dp=15),
        block("chr1", 1700, 1800, gq=60, min_dp=25),  # never seen from DeepVariant
        block("chr1", 1900, 2000, gq=12, min_dp=4),
    ]
    calls = _calls(tmp_path, records, [inside, capped, shallow])
    assert calls[inside] == Called(
        gt="0/0",
        dosage="0",
        row_type=RowType.REF_BLOCK,
        gq=37,
        dp=15,
        ad=None,
        vaf=None,
        warnings=(),
    )
    assert calls[capped].gq == 50  # binomial, capped at 50 (spec, 2a)
    assert _grade(calls[inside], inside).level == Level.HIGH
    # A block's depth is its MIN_DP.
    assert calls[shallow].dp == 4
    assert DEPTH_WARNING in _grade(calls[shallow], shallow).warnings
    assert DEPTH_WARNING not in _grade(calls[inside], inside).warnings


def test_block_at_indel_capped_medium(tmp_path: Path) -> None:
    deletion = ("chr1", 1550, ref("chr1", 1550, 3), ref("chr1", 1550))
    snv = _snv("chr1", 1550)
    calls = _calls(tmp_path, [block("chr1", 1500, 1600)], [deletion, snv])
    assert (calls[deletion].dosage, calls[deletion].row_type) == (
        "0",
        RowType.REF_BLOCK,
    )
    graded = _grade(calls[deletion], deletion, indel=True)
    assert graded.level == Level.MEDIUM
    assert INDEL_BLOCK_WARNING in graded.warnings
    assert _grade(calls[snv], snv).level == Level.HIGH  # the cap is the indel's alone


def test_nocall_unknown(tmp_path: Path) -> None:
    record, in_block = _snv("chr1", 2001), _snv("chr1", 2201)
    records = [
        variant(
            "chr1",
            2001,
            1,
            [record[3]],
            gt="./.",
            gq=14,
            ad=[8, 8],
            filt="NoCall",
            qual=0.2,
        ),
        block("chr1", 2201, 2201, gq=0, min_dp=34, gt="./."),
    ]
    calls = _calls(tmp_path, records, [record, in_block])
    for claim in (record, in_block):
        called = calls[claim]
        assert (called.gt, called.dosage, called.row_type) == (
            "./.",
            "unknown",
            RowType.NOCALL,
        )
        assert called.warnings == (NOCALL_REASON,)
        assert _grade(called, claim).level == Level.LOW
    assert calls[record].gq == 14


def test_nocall_record_on_a_deleted_base_unknown(tmp_path: Path) -> None:
    # No record at the deletion's position; a NoCall record on a base it deletes.
    deletion = ("chr1", 3001, ref("chr1", 3001, 4), ref("chr1", 3001))
    alt = other_base(ref("chr1", 3003))
    records = [
        block("chr1", 2900, 3002),
        variant(
            "chr1", 3003, 1, [alt], gt="./.", gq=14, ad=[8, 8], filt="NoCall", qual=0.2
        ),
        block("chr1", 3004, 3400),
    ]
    called = _calls(tmp_path, records, [deletion])[deletion]
    assert (called.dosage, called.row_type) == ("unknown", RowType.NOCALL)
    assert called.warnings == (NOCALL_REASON,)


def test_no_coverage_unknown(tmp_path: Path) -> None:
    uncovered, absent, other_contig = (
        _snv("chr1", 2050),
        _snv("chr1", 3500),
        _snv("chrX", 3500),
    )
    records = [block("chr1", 2001, 2100, gq=1, min_dp=0)]
    calls = _calls(tmp_path, records, [uncovered, absent, other_contig])
    assert calls[uncovered] == Called(
        gt=None,
        dosage="unknown",
        row_type=RowType.NONE,
        gq=None,
        dp=0,
        ad=None,
        vaf=None,
        warnings=(NO_COVERAGE_REASON,),
    )
    for claim in (absent, other_contig):
        assert calls[claim].dosage == "unknown"
        assert calls[claim].row_type == RowType.NONE
        assert calls[claim].warnings == (NO_COVERAGE_REASON,)


# Ten bases of chr1 from 3001 on: as a deletion of nine, and as one replaced whole.
_TEN = ref("chr1", 3001, 10)
_LONG = {
    "deletion": ("chr1", 3001, _TEN, _TEN[0]),
    "replaced": ("chr1", 3001, _TEN, _TEN.translate(str.maketrans("ACGT", "CATG"))),
}


@pytest.mark.parametrize("claim", _LONG.values(), ids=_LONG)
@pytest.mark.parametrize("beside", [False, True], ids=["blocks", "a call beside it"])
@pytest.mark.parametrize(
    ("spans", "read"),
    [
        ([(3003, 3400)], False),
        ([(2900, 3003), (3006, 3400)], False),
        ([(2900, 3003), (3005, 3007), (3009, 3400)], False),
        ([(2900, 3009)], False),
        ([(2900, 3010)], True),
        ([(2900, 3004), (3005, 3400)], True),
    ],
    ids=["start", "middle", "two gaps", "last base", "to the end", "adjacent"],
)
def test_a_base_without_a_record_leaves_a_long_allele_unknown(
    tmp_path: Path, claim: Claim, beside: bool, spans: list[tuple[int, int]], read: bool
) -> None:
    records = [block("chr1", start, end) for start, end in spans]
    if beside:  # another allele's record at the claim's first base
        alt = other_base(ref("chr1", 3001))
        first = variant("chr1", 3001, 1, [alt], gt="0/1", gq=40, ad=[9, 9])
        before = [block("chr1", 2900, 3000)]
        after = [block("chr1", max(a, 3002), b) for a, b in spans]
        records = [*before, first, *after]

    called = _calls(tmp_path, records, [claim])[claim]

    if read:
        assert called.dosage == "0"
    else:
        assert (called.dosage, called.warnings) == ("unknown", (NO_COVERAGE_REASON,))


# What a base of the allele can be when nobody called it.
_UNCALLED = {
    "no-call record": lambda: variant(
        "chr1",
        3005,
        1,
        [other_base(ref("chr1", 3005))],
        gt="./.",
        gq=3,
        ad=[4, 4],
        filt="NoCall",
        qual=0.2,
    ),
    "no-call block": lambda: block("chr1", 3005, 3005, gq=0, gt="./."),
    "depth 0": lambda: block("chr1", 3005, 3005, gq=1, min_dp=0),
    "depth unknown": lambda: block("chr1", 3005, 3005).replace(":17:", ":.:"),
    "record of depth 0": lambda: variant(
        "chr1", 3005, 1, [other_base(ref("chr1", 3005))], gt="0/0", gq=20, ad=[0, 0],
        filt="RefCall",
    ),
}  # fmt: skip


@pytest.mark.parametrize("claim", _LONG.values(), ids=_LONG)
@pytest.mark.parametrize("uncalled", [*_UNCALLED, None])
@pytest.mark.parametrize("beside", ["block", "RefCall", "call", "spanning RefCall"])
def test_not_carried_needs_every_base_of_the_allele_called(
    tmp_path: Path, claim: Claim, uncalled: str | None, beside: str
) -> None:
    """Whatever record decides the first base, another base the allele covers can be one
    nobody called."""
    alt = other_base(ref("chr1", 3001))
    first = {
        "block": block("chr1", 3001, 3001),
        "RefCall": variant(
            "chr1", 3001, 1, [alt], gt="0/0", gq=40, ad=[30, 1], filt="RefCall"
        ),
        "call": variant("chr1", 3001, 1, [alt], gt="0/1", gq=40, ad=[9, 9]),
        "spanning RefCall": variant(
            "chr1", 3000, 2, [ref("chr1", 3000)], gt="0/0", gq=40, ad=[30, 1],
            filt="RefCall",
        ),
    }[beside]  # fmt: skip
    fifth = _UNCALLED[uncalled]() if uncalled else block("chr1", 3005, 3005)
    records = [
        block("chr1", 2900, 2999 if beside == "spanning RefCall" else 3000),
        first, block("chr1", 3002, 3004), fifth, block("chr1", 3006, 3400),
    ]  # fmt: skip

    called = _calls(tmp_path, records, [claim])[claim]

    assert called.dosage == ("unknown" if uncalled else "0")
    if uncalled:
        reason = NO_COVERAGE_REASON if "depth" in uncalled else NOCALL_REASON
        assert called.warnings == (reason,)


def test_a_site_whose_own_record_has_depth_0_is_unknown(tmp_path: Path) -> None:
    claim = _snv("chr1", 3001)
    other = [other_base(ref("chr1", 3001), 1)]
    record = variant("chr1", 3001, 1, other, gt="0/0", gq=20, ad=[0, 0], filt="RefCall")

    called = _calls(tmp_path, [record], [claim])[claim]

    assert (called.dosage, called.warnings) == ("unknown", (NO_COVERAGE_REASON,))


def test_the_callers_own_answer_on_the_allele_stands_over_an_uncalled_base(
    tmp_path: Path,
) -> None:
    """A RefCall that lists the claim's very allele is the caller's judgement of it."""
    claim = _LONG["deletion"]
    records = [
        variant(
            "chr1", claim[1], len(claim[2]), [claim[3]], gt="0/0", gq=20, ad=[30, 1],
            filt="RefCall",
        ),
        _UNCALLED["no-call record"](),
    ]  # fmt: skip

    called = _calls(tmp_path, records, [claim])[claim]

    assert (called.dosage, called.gq, called.warnings) == ("0", 20, ())


def test_a_called_site_stays_called_under_a_no_call_that_spans_it(
    tmp_path: Path,
) -> None:
    claim = _snv("chr1", 3001)
    records = [
        variant(
            "chr1", 2999, 4, [ref("chr1", 2999)], gt="./.", gq=3, ad=[4, 4],
            filt="NoCall", qual=0.2,
        ),
        variant(
            "chr1", 3001, 1, [other_base(ref("chr1", 3001), 1)], gt="0/0", gq=40,
            ad=[30, 1], filt="RefCall",
        ),
    ]  # fmt: skip

    assert _calls(tmp_path, records, [claim])[claim].dosage == "0"


@pytest.fixture
def masked_fasta(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """The mini reference with chr1's bases 3001-3100 masked (N, and listed in the mask) and
    3501-3510 N but not masked, as a gap of the reference is."""
    resource = tmp_path / "mask.tsv"
    resource.write_text("# derived\nchrom\tstart\tend\nchr1\t3000\t3100\n")
    monkeypatch.setattr(masking, "MASK_RESOURCE", resource)
    bases = list(SEQUENCES["chr1"])
    bases[3000:3100] = "N" * 100
    bases[3500:3510] = "N" * 10
    sequences = SEQUENCES | {"chr1": "".join(bases)}
    fasta = tmp_path / "masked.fa"
    fasta.write_text("".join(f">{c}\n{seq}\n" for c, seq in sequences.items()))
    pysam.faidx(str(fasta))
    return fasta


def test_allele_in_a_masked_block_is_unknown(
    tmp_path: Path, masked_fasta: Path
) -> None:
    """A resource's allele over N is unknown, its REF spanning into the block or its contig
    named `1`; the bases beside the block are called as ever."""
    first, last = _snv("chr1", 3001), _snv("chr1", 3100)
    spanning = ("chr1", 2999, ref("chr1", 2999, 3), ref("chr1", 2999))
    bare = ("1", *_snv("chr1", 3050)[1:])
    before, after = _snv("chr1", 3000), _snv("chr1", 3101)
    records = [
        block("chr1", 2900, 3000),
        variant("chr1", 3101, 1, [after[3]], gt="0/1", gq=37, ad=[14, 16]),
        block("chr1", 3102, 3200),
    ]
    gvcf = write_gvcf(tmp_path / "mini.g.vcf.gz", records)
    claims = [first, last, spanning, bare, before, after]
    calls = calls_at(
        gvcf, claims, fasta=masked_fasta, haploid=diploid, scratch=tmp_path
    )
    for claim in (first, last, spanning, bare):
        assert calls[claim] == Called(
            gt=None,
            dosage="unknown",
            row_type=RowType.NONE,
            gq=None,
            dp=None,
            ad=None,
            vaf=None,
            warnings=(MASKED_REASON,),
        )
    assert (calls[before].dosage, calls[after].dosage) == ("0", "1")


@pytest.mark.parametrize("pos", [2950, 3505])
def test_ref_mismatch_outside_a_masked_block_stops(
    tmp_path: Path, masked_fasta: Path, pos: int
) -> None:
    """A REF the FASTA lacks stops the run on a base and on an N the mask does not list: the
    alleles and the gVCF are then on different references."""
    base = ref("chr1", pos)
    wrong = ("chr1", pos, other_base(base), base)
    gvcf = write_gvcf(tmp_path / "mini.g.vcf.gz", [block("chr1", 2900, 3000)])
    with pytest.raises(ToolFailed, match="Reference allele mismatch"):
        calls_at(gvcf, [wrong], fasta=masked_fasta, haploid=diploid, scratch=tmp_path)


def test_other_alt_dosage_zero_with_warning(tmp_path: Path) -> None:
    # `A C,G,<*>` at 0/1: G's reads did not make a genotype (observed at 0/1, GQ 13).
    pos = 2001
    base = ref("chr1", pos)
    c, g, t = (other_base(base, k) for k in range(3))
    in_record, not_in_record, called_alt = (
        ("chr1", pos, base, g),
        ("chr1", pos, base, t),
        ("chr1", pos, base, c),
    )
    deletion = ("chr1", pos, ref("chr1", pos, 2), base)
    records = [
        block("chr1", 1900, 2000),
        variant("chr1", pos, 1, [c, g], gt="0/1", gq=43, ad=[10, 10, 6]),
        block("chr1", 2002, 2100),
    ]
    calls = _calls(tmp_path, records, [in_record, not_in_record, called_alt, deletion])
    for claim in (in_record, not_in_record, deletion):
        assert (calls[claim].dosage, calls[claim].row_type) == ("0", RowType.PASS)
        assert calls[claim].warnings == (OTHER_ALLELE_WARNING,)
    assert (calls[called_alt].dosage, calls[called_alt].warnings) == ("1", ())
    # GQ 43 is high for an SNV; for an indel the inference is capped at medium.
    assert _grade(calls[in_record], in_record).level == Level.HIGH
    assert _grade(calls[deletion], deletion, indel=True).level == Level.MEDIUM


def test_multiallelic_record_counts_claim_allele(tmp_path: Path) -> None:
    pos = 2001
    base = ref("chr1", pos)
    first, second = other_base(base, 0), other_base(base, 1)
    snv_pos = 2501  # `TGG AGG,T,<*>`: an SNV and a deletion of one position, 1/2
    snv_ref = ref("chr1", snv_pos, 3)
    snv_alt = other_base(snv_ref[0])
    claims = [
        ("chr1", pos, base, second),
        ("chr1", pos, base, first),
        ("chr1", snv_pos, snv_ref[0], snv_alt),
        ("chr1", snv_pos, snv_ref, snv_ref[0]),
    ]
    records = [
        variant("chr1", pos, 1, [first, second], gt="1/2", gq=76, ad=[0, 20, 19]),
        variant(
            "chr1",
            snv_pos,
            3,
            [snv_alt + snv_ref[1:], snv_ref[0]],
            gt="1/2",
            gq=73,
            ad=[0, 21, 16],
        ),
    ]
    calls = _calls(tmp_path, records, claims)
    for claim in claims:
        assert (calls[claim].gt, calls[claim].dosage, calls[claim].warnings) == (
            "1/2",
            "1",
            (),
        )
    assert calls[claims[0]].vaf == pytest.approx(19 / 39, abs=1e-5)


def test_inside_deletion_unknown(tmp_path: Path) -> None:
    # `CTGCGT C,<*>` at 0/1, an SNV on the other haplotype at its third deleted base: a
    # record of its own; the next block starts after the deletion's REF.
    pos = 3000
    inside, own_record = _snv("chr1", pos + 2), _snv("chr1", pos + 3)
    star_pos = 3501
    star = _snv("chr1", star_pos, 2)
    star_alt = other_base(ref("chr1", star_pos), 0)
    # A called multi-base substitution (`TGG AGG`, alone): its second base is no deletion,
    # and is not worked out either.
    mnv_pos = 3701
    in_mnv = _snv("chr1", mnv_pos + 1)
    mnv_ref = ref("chr1", mnv_pos, 3)
    records = [
        block("chr1", 2900, pos - 1),
        variant("chr1", pos, 6, [ref("chr1", pos)], gt="0/1", gq=30, ad=[10, 20]),
        variant("chr1", pos + 3, 1, [own_record[3]], gt="0/1", gq=14, ad=[0, 9]),
        block("chr1", pos + 6, 3400),
        star_record("chr1", star_pos, star_alt, gt="0/2"),
        variant(
            "chr1",
            mnv_pos,
            3,
            [other_base(mnv_ref[0]) + mnv_ref[1:]],
            gt="0/1",
            gq=40,
            ad=[12, 12],
        ),
    ]
    calls = _calls(tmp_path, records, [inside, own_record, star, in_mnv])
    assert (calls[in_mnv].dosage, calls[in_mnv].warnings) == (
        "unknown",
        (MULTI_BASE_REASON,),
    )
    assert calls[inside].dosage == "unknown"
    assert calls[inside].warnings == (INSIDE_DELETION_REASON,)
    assert calls[inside].row_type == RowType.NONE
    assert (calls[own_record].dosage, calls[own_record].row_type) == ("1", RowType.PASS)
    assert calls[star].dosage == "unknown"
    assert calls[star].warnings == (INSIDE_DELETION_REASON,)


def test_haploid_one_copy(tmp_path: Path) -> None:
    hom, in_block, refcall = _snv("chrX", 2001), _snv("chrX", 2500), _snv("chrX", 3001)
    in_par = _snv("chrX", 501)
    records = [
        block("chrX", 400, 500),
        variant("chrX", 501, 1, [in_par[3]], gt="1/1", gq=45, ad=[0, 14]),
        variant("chrX", 2001, 1, [hom[3]], gt="1/1", gq=45, ad=[0, 14]),
        block("chrX", 2002, 3000, min_dp=8),
        variant(
            "chrX",
            3001,
            1,
            [refcall[3]],
            gt="0/0",
            gq=32,
            ad=[10, 2],
            filt="RefCall",
            qual=0,
        ),
    ]
    calls = _calls(tmp_path, records, [hom, in_block, refcall, in_par], haploid=male)
    assert (calls[hom].gt, calls[hom].dosage) == ("1", "1")
    # DeepVariant writes a male's non-PAR reference blocks 0/0: one copy of the reference.
    assert (calls[in_block].gt, calls[in_block].dosage) == ("0", "0")
    assert calls[in_block].row_type == RowType.REF_BLOCK
    assert (calls[refcall].gt, calls[refcall].dosage) == ("0", "0")
    assert (calls[in_par].gt, calls[in_par].dosage) == ("1/1", "2")


def test_haploid_het_low(tmp_path: Path) -> None:
    claim = _snv("chrX", 2001)
    records = [variant("chrX", 2001, 1, [claim[3]], gt="0/1", gq=40, ad=[7, 7])]
    called = _calls(tmp_path, records, [claim], haploid=male)[claim]
    assert (called.gt, called.dosage) == ("0/1", "1")
    graded = _grade(called, claim, haploid=True)
    assert graded.level == Level.LOW
    assert HAPLOID_HET in graded.warnings
    assert OUTSIDE_CALIBRATED in graded.warnings  # chrX: outside HG003's benchmark
    assert _grade(called, claim, haploid=False).level == Level.HIGH


def test_alleles_compared_after_normalisation(tmp_path: Path) -> None:
    # `CAA C,CA,<*>` at 1/2 in a homopolymer (observed): its CA allele is CA>C.
    contig, pos, run = HOMOPOLYMER
    one_a = (contig, pos, run[:2], run[0])
    two_a = (contig, pos, run[:3], run[0])
    one_a_shifted = (
        contig,
        pos + 7,
        run[7:9],
        run[7],
    )  # the same deletion, written right
    records = [
        block(contig, 900, pos - 1),
        variant(contig, pos, 3, [run[0], run[:2]], gt="1/2", gq=78, ad=[2, 14, 8]),
        block(contig, pos + 3, 1100),
    ]
    calls = _calls(tmp_path, records, [one_a, two_a, one_a_shifted])
    for claim in (one_a, two_a, one_a_shifted):
        assert (calls[claim].dosage, calls[claim].warnings) == ("1", ()), claim
    assert calls[one_a].vaf == pytest.approx(8 / 24, abs=1e-5)


# --- DRAGEN's gVCF ----------------------------------------------------------------------


def _dragen_calls(tmp_path: Path, claims: list[Claim]) -> dict[Claim, Called]:
    first = other_base(ref("chr1", 100))
    records = [
        dragen.block("chr1", 1, 99, min_dp=12),
        dragen.variant("chr1", 100, [first], gt="0/1", ad=[27, 3]),
        # Its genotype's second allele is the one the caller did not see.
        dragen.variant(
            "chr1", 200, [other_base(ref("chr1", 200))], gt="1/2", ad=[1, 9]
        ),
    ]
    path = tmp_path / "p.vcf"
    contigs = "".join(
        f"##contig=<ID={c},length={len(s)}>\n" for c, s in SEQUENCES.items()
    )
    columns = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tmini\n"
    path.write_text(dragen.HEADER + contigs + columns + "\n".join(records) + "\n")
    pysam.tabix_index(str(path), preset="vcf", force=True)
    fasta = write_fasta(tmp_path / "ref" / "ref.fa")
    return calls_at(
        Path(f"{path}.gz"),
        claims,
        fasta=fasta,
        haploid=diploid,
        scratch=tmp_path / "scratch",
    )


def _at(pos: int, k: int = 0) -> Claim:
    return ("chr1", pos, ref("chr1", pos), other_base(ref("chr1", pos), k))


def test_a_dragen_block_is_reference_at_its_least_depth(tmp_path: Path) -> None:
    called = _dragen_calls(tmp_path, [_at(50)])[_at(50)]

    assert (called.row_type, called.dosage) == (RowType.REF_BLOCK, "0")
    assert (called.gq, called.dp) == (50, 12)  # GQ capped; not the block's median


def test_a_dragen_variants_fraction_is_read_from_its_allele_depths(
    tmp_path: Path,
) -> None:
    called = _dragen_calls(tmp_path, [_at(100)])[_at(100)]

    assert (called.dosage, called.dp) == ("1", 30)
    assert called.vaf == pytest.approx(0.1)


def test_a_genotype_that_calls_the_unseen_allele_is_unknown(tmp_path: Path) -> None:
    claims = [_at(200), _at(200, 1)]
    found = _dragen_calls(tmp_path, claims)

    for claim in claims:
        assert found[claim].dosage == "unknown"
        assert found[claim].warnings == (NOCALL_REASON,)


# Every caller of the call reader in `src`, and the version to bump when an answer of the
# reader changes. A step missing here would keep the old answer in an updated store.
_READER = {"calls_at", "genome_calls", "sites_vcf", "genotypes_step"}
_STEPS_ON_THE_READER = {
    "pipeline.run_genome.build_genotypes": "GENOTYPES_STEP_VERSION",
    "pipeline.run_genome.build_pgx_genotypes": "PGX_GENOTYPES_STEP_VERSION",
    "pipeline.run_genome": "GWAS_, TYPING_ and PREDICTED_GENOTYPES_STEP_VERSION",
    "pipeline.prs_genotypes_step.build": "PRS_GENOTYPES_STEP_VERSION",
    "pipeline.typing_steps.build_sites": "ROH_SITES_STEP_VERSION",
    "pipeline.typing_steps.build_bloodgroups": "BLOODGROUPS_STEP_VERSION",
    "pipeline.typing_steps.build_admixture": "ADMIXTURE_STEP_VERSION",
    "pipeline.typing_steps.placed.build": "CLOSEST_STEP_VERSION",
    "pipeline.genome_calls": "its callers'",
    "pipeline.genotypes_step.build": "its callers'",
    "pipeline.typing_steps.graded": "its callers'",
    "roh.sites_vcf.graded": "its caller's",
    "calibrate.build._measure_library": "slice 3f's table: calibrate.slice3f.MEASURE_VERSION",
}


def test_every_step_on_the_call_reader_is_listed() -> None:
    source = Path(gvcf_module.__file__).parents[1]
    found: set[str] = set()

    def walk(node: ast.AST, where: str, names: set[str]) -> None:
        for child in ast.iter_child_nodes(node):
            if isinstance(child, ast.Call):
                called = child.func
                if (isinstance(called, ast.Name) and called.id in names) or (
                    isinstance(called, ast.Attribute) and called.attr in _READER
                ):
                    found.add(where)
            inside = isinstance(child, ast.FunctionDef | ast.ClassDef)
            walk(child, f"{where}.{child.name}" if inside else where, names)

    for path in source.rglob("*.py"):
        module = ".".join(path.relative_to(source).with_suffix("").parts)
        # `typing_steps` reaches the reader through its own `graded`.
        names = _READER | ({"graded"} if module == "pipeline" else set())
        walk(ast.parse(path.read_text(encoding="utf-8")), module, names)

    assert found == set(_STEPS_ON_THE_READER)
