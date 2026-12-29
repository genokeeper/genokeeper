"""One copy of a truncating DPYD variant that PharmCAT does not read (`evidence.dpyd`). The
records are ClinVar's, as of its release of 2026-12-08; no genotype here is a person's."""

import json
from dataclasses import replace
from importlib.resources import files
from pathlib import Path

import pytest
from fixtures.run_context import run_context

from genokeeper.deletions.screen import CallClass, Deletion, Shown
from genokeeper.evidence.dpyd import (
    BOTH_COPIES,
    FLUOROPYRIMIDINES,
    IF_THERE,
    NOT_SETTLED,
    ONE_COPY,
    PHARMCAT_REDUCED,
    pharmcat_reads,
)
from genokeeper.genelists import DPYD_NOTE, screen_overrides
from genokeeper.genotype.gvcf import Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.labels import Audience, labels
from genokeeper.panel.build import Claim, ClaimSet
from genokeeper.pgx.pharmcat import PHARMCAT_VERSION
from genokeeper.phasing import IN_TRANS_REASON, Phase
from genokeeper.sources import Collected, Fields, Row, RunContext
from genokeeper.sources.deletions import DeletionSource
from genokeeper.sources.panel import ClaimsSource
from genokeeper.sources.pgx import PGX_TOOL
from genokeeper.sources.promote import candidate_pairs, promote_compound_hets
from genokeeper.store.db import Level, RowType

TWO = "criteria_provided,_multiple_submitters,_no_conflicts"
ONE = "criteria_provided,_single_submitter"
NONE = "no_assertion_criteria_provided"
# (ClinVar variation id, vid, CLNSIG, CLNREVSTAT, MC) of real DPYD records.
NONSENSE = (
    370760,
    "GRCh38:chr1:97305283:G:A",
    "Pathogenic/Likely_pathogenic",
    TWO,
    "SO:0001587|nonsense",
)
FRAMESHIFT = (
    1722331,
    "GRCh38:chr1:97098508:CT:C",
    "Likely_pathogenic",
    TWO,
    "SO:0001589|frameshift_variant",
)
DONOR = (
    371215,
    "GRCh38:chr1:97193068:C:T",
    "Likely_pathogenic",
    TWO,
    "SO:0001575|splice_donor_variant",
)
ACCEPTOR = (
    429794,
    "GRCh38:chr1:97082471:C:T",
    "Likely_pathogenic",
    TWO,
    "SO:0001574|splice_acceptor_variant",
)
SINGLE_SUBMITTER = (
    2674948,
    "GRCh38:chr1:97082400:GC:G",
    "Likely_pathogenic",
    ONE,
    "SO:0001589|frameshift_variant",
)
NO_CRITERIA = (
    370956,
    "GRCh38:chr1:97098500:GA:G",
    "Likely_pathogenic",
    NONE,
    "SO:0001589|frameshift_variant",
)
# *2A is C>T and drug_response in ClinVar; C>G at the same base is a different variant.
OTHER_AT_STAR_2A = (
    2429124,
    "GRCh38:chr1:97450058:C:G",
    "Pathogenic/Likely_pathogenic",
    TWO,
    "SO:0001575|splice_donor_variant",
)
MISSENSE = (
    1028072,
    "GRCh38:chr1:97740456:G:A",
    "Pathogenic/Likely_pathogenic",
    TWO,
    "SO:0001583|missense_variant",
)
START_LOST = (
    370476,
    "GRCh38:chr1:97920920:C:T",
    "Likely_pathogenic",
    TWO,
    "SO:0001582|initiator_codon_variant,SO:0001583|missense_variant",
)
# PharmCAT reads these two (*7, c.61C>T); ClinVar calls both pathogenic.
STAR_7 = (
    495550,
    "GRCh38:chr1:97740410:GATGA:G",
    "Pathogenic",
    TWO,
    "SO:0001589|frameshift_variant",
)
R21X = (
    188848,
    "GRCh38:chr1:97883353:G:A",
    "Pathogenic/Likely_pathogenic",
    TWO,
    "SO:0001587|nonsense",
)
TRUNCATING = [NONSENSE, FRAMESHIFT, DONOR, ACCEPTOR]


def _claim(record: tuple[int, str, str, str, str] = NONSENSE, **other: object) -> Claim:
    variation_id, vid, clnsig, stars, consequence = record
    _, chrom, pos, ref, alt = vid.split(":")
    claim = Claim(
        variation_id=variation_id,
        gene="DPYD",
        clnsig=clnsig,
        clnrevstat=stars,
        disease_ids="MONDO:MONDO:0010130",
        condition="Dihydropyrimidine_dehydrogenase_deficiency",
        chrom=chrom,
        pos=int(pos),
        ref=ref,
        alt=alt,
        vid=vid,
        rsid=None,
        consequence=consequence,
    )
    return replace(claim, **other)  # pyright: ignore[reportArgumentType]


def _pharmcat(score: str, ctx: RunContext) -> Collected:
    """PharmCAT's resolved DPYD result at this activity score, as its source writes it."""
    claim = {"type": "pharmcat_gene", "gene": "DPYD", "activity_score": score}
    statement: Fields = {
        "run_id": ctx.run_id,
        "statement_id": "pharmcat:DPYD",
        "kind": "finding",
        "vid": None,
        "gene": "DPYD",
        "claim": json.dumps(claim),
        "source": PGX_TOOL,
        "topic": "drugs",
    }
    return Collected(PGX_TOOL, [Row(None, None, statement)], {}, 1, {})


def _rows(
    tmp_path: Path,
    *seen: tuple[Claim, str],
    deletion: bool = False,
    phase: Phase | None = None,
    activity: str | None = None,
) -> list[Fields]:
    """The DPYD statements of a run that `seen` these claims at these dosages, the pairs
    in `phase`, with PharmCAT's DPYD result at `activity`."""
    ctx = replace(
        run_context(tmp_path, male=False),
        inheritance={"DPYD": "AR"},
        gene_level={"DPYD": "Definitive"},
    )
    sure = Reliability(p_wrong=1e-5, level=Level.HIGH, flags=(), warnings=())
    graded = [
        (c, Called("x", d, RowType.PASS, 50, 30, (15, 15, 0), 0.5, ()), sure)
        for c, d in seen
    ]
    claims = [c for c, _ in seen]
    collected = [ClaimsSource(ClaimSet(claims, len(claims), {}), graded).collect(ctx)]
    if deletion:
        d = Deletion("chr1", 97_600_000, 97_601_000, "N", "0/1", {}, 0.5)
        shown = Shown(d, CallClass("long", "both", False, False), {"DPYD": (2,)}, None)
        source = DeletionSource(
            shown=[shown],
            called=1,
            dropped={},
            not_run=None,
            p_wrong=lambda _: (0.3, 0.2, 0.4),
            haploinsufficient=frozenset(),
            recall={},
            placement_overrides=screen_overrides(),
        )
        collected.append(source.collect(ctx))
    if activity:
        collected.append(_pharmcat(activity, ctx))
    given = (ctx.lists, ctx.inheritance, ctx.haploid)
    phases = dict.fromkeys(candidate_pairs(collected, *given), phase) if phase else {}
    out = promote_compound_hets(collected, *given, phases)
    return [
        r.statement
        for c in out
        for r in c.rows
        if r.statement["gene"] == "DPYD" and r.statement["source"] != PGX_TOOL
    ]


def _placed(row: Fields) -> tuple[object, ...]:
    return row["kind"], row["topic"], row["validity"], row["actionable"]


def _drugs(row: Fields) -> list[object]:
    return json.loads(str(row["claim"])).get("drugs", [])


@pytest.mark.parametrize("record", TRUNCATING)
def test_one_truncated_copy_pharmcat_does_not_read_is_a_drugs_finding(
    tmp_path: Path, record: tuple[int, str, str, str, str]
) -> None:
    """CPIC calls five truncating alleles no function, and a heterozygote of one partly
    deficient; no source names these, so the finding is never strong or actionable."""
    (row,) = _rows(tmp_path, (_claim(record), "1"))
    assert _placed(row)[:2] == ("finding", "drugs")
    assert row["validity"] == "moderate" and row["actionable"] is False
    assert _drugs(row) == [{"drug": drug} for drug in FLUOROPYRIMIDINES]
    assert str(row["reason"]).endswith(ONE_COPY)
    for said in (
        "DPD test (uracil in blood)",
        "specialist",
        "PharmCAT result for DPYD",
    ):
        assert said in str(row["reason"])


def test_a_record_with_less_review_is_no_stronger(tmp_path: Path) -> None:
    for record, level in ((SINGLE_SUBMITTER, "moderate"), (NO_CRITERIA, "limited")):
        (row,) = _rows(tmp_path, (_claim(record), "1"))
        assert _placed(row) == ("finding", "drugs", level, False)


@pytest.mark.parametrize("record", [STAR_7, R21X])
@pytest.mark.parametrize("dosage", ["1", "2"])
def test_a_variant_pharmcat_reads_stays_pharmcats_alone(
    tmp_path: Path, record: tuple[int, str, str, str, str], dosage: str
) -> None:
    (row,) = _rows(tmp_path, (_claim(record), dosage))
    assert (row["kind"], row["topic"]) == (
        ("non_finding", None) if dosage == "1" else ("finding", "risks")
    )
    assert ONE_COPY not in str(row["reason"]) and not _drugs(row)
    assert NOT_SETTLED not in str(row["reason"])


def test_another_change_at_a_place_pharmcat_reads_is_not_read(tmp_path: Path) -> None:
    assert OTHER_AT_STAR_2A[1] not in pharmcat_reads()
    (row,) = _rows(tmp_path, (_claim(OTHER_AT_STAR_2A), "1"))
    assert row["topic"] == "drugs"


@pytest.mark.parametrize("record", [MISSENSE, START_LOST])
def test_a_variant_that_may_spare_the_enzyme_only_says_so(
    tmp_path: Path, record: tuple[int, str, str, str, str]
) -> None:
    (row,) = _rows(tmp_path, (_claim(record), "1"))
    assert _placed(row) == ("non_finding", None, "strong", False)
    assert str(row["reason"]).endswith(NOT_SETTLED) and not _drugs(row)


@pytest.mark.parametrize(
    ("dosage", "clnsig", "placed"),
    [
        ("0", "Pathogenic", ("non_finding", None, "strong", False)),
        ("1", "Benign", ("non_finding", None, None, False)),
        ("1", "Uncertain_significance", ("non_finding", None, None, False)),
        (
            "1",
            "Conflicting_classifications_of_pathogenicity",
            ("non_finding", None, "conflicting", False),
        ),
    ],
)
def test_any_other_genotype_or_class_is_as_before(
    tmp_path: Path, dosage: str, clnsig: str, placed: tuple[object, ...]
) -> None:
    (row,) = _rows(tmp_path, (_claim(clnsig=clnsig), dosage))
    assert _placed(row) == placed
    assert ONE_COPY not in str(row["reason"]) and NOT_SETTLED not in str(row["reason"])
    assert BOTH_COPIES not in str(row["reason"]) and not _drugs(row)
    assert IF_THERE not in str(row["reason"])


@pytest.mark.parametrize("record", TRUNCATING)
def test_two_copies_and_an_unknown_genotype_say_what_they_would_mean(
    tmp_path: Path, record: tuple[int, str, str, str, str]
) -> None:
    """Grade and topic stay as they were (`finding` under risks; `unassessed` where the
    genotype is not known); only the text is added, and the claim names no drug."""
    (two,) = _rows(tmp_path, (_claim(record), "2"))
    assert _placed(two) == ("finding", "risks", "strong", False)
    (unknown,) = _rows(tmp_path, (_claim(record), "unknown"))
    assert _placed(unknown) == ("unassessed", "risks", "strong", False)
    assert str(two["reason"]).endswith(BOTH_COPIES)
    assert str(unknown["reason"]).endswith(IF_THERE)
    for row in (two, unknown):
        said = str(row["reason"])
        for drug in FLUOROPYRIMIDINES:
            assert drug in said
        assert "DPD test (uracil in blood)" in said and "specialist" in said
        assert "CPIC's guideline does not name it" in said
        assert "PharmCAT result for DPYD did not look at this variant" in said
        assert not _drugs(row)


@pytest.mark.parametrize("record", [STAR_7, MISSENSE])
@pytest.mark.parametrize("dosage", ["2", "unknown"])
def test_two_copies_of_another_variant_are_as_before(
    tmp_path: Path, record: tuple[int, str, str, str, str], dosage: str
) -> None:
    (row,) = _rows(tmp_path, (_claim(record), dosage))
    for said in (ONE_COPY, BOTH_COPIES, IF_THERE, NOT_SETTLED):
        assert said not in str(row["reason"])


def test_a_partner_whose_effect_no_source_settles_is_not_called_damaged(
    tmp_path: Path,
) -> None:
    """The row of the truncating variant says both copies carry a pathogenic variant, not
    that both are damaged, whether the pair is in trans or its phase is unknown."""
    for phase in (None, Phase.IN_TRANS):
        small, partner = _rows(
            tmp_path, (_claim(), "1"), (_claim(MISSENSE), "1"), phase=phase
        )
        said = str(small["reason"])
        assert BOTH_COPIES in said and "both copies are damaged" not in said
        assert "CPIC's guideline does not name it" in said
        assert NOT_SETTLED in str(partner["reason"])
        assert (IN_TRANS_REASON in said) is (phase is Phase.IN_TRANS)


@pytest.mark.parametrize("other", [DONOR, STAR_7])
def test_two_variants_pair_as_before(
    tmp_path: Path, other: tuple[int, str, str, str, str]
) -> None:
    for row in _rows(tmp_path, (_claim(), "1"), (_claim(other), "1")):
        assert (row["kind"], row["topic"]) == ("finding", "risks")
        assert "phase unknown" in str(row["reason"])


def test_a_deletion_beside_it_moves_nothing_and_says_not_known(tmp_path: Path) -> None:
    """The deletion is not confirmed and its copies are not measured, so whether one or both
    copies are hit is not known; the row's own advice replaces the gene's."""
    (alone,) = _rows(tmp_path, (_claim(), "1"))
    small, _ = _rows(tmp_path, (_claim(), "1"), deletion=True)
    assert _placed(small) == _placed(alone)
    reason = str(small["reason"])
    assert "it is not known whether one or both copies are hit" in reason
    assert f"if one: {ONE_COPY}; if both: {BOTH_COPIES}" in reason
    assert "was called in this gene as well" in reason and DPYD_NOTE not in reason
    # The row of a variant PharmCAT reads has no advice of its own.
    small, _ = _rows(tmp_path, (_claim(STAR_7), "1"), deletion=True)
    assert DPYD_NOTE in str(small["reason"])
    # Nor has two copies' or an unknown genotype's of one that does not.
    for dosage in ("2", "unknown"):
        small, _ = _rows(tmp_path, (_claim(), dosage), deletion=True)
        assert DPYD_NOTE not in str(small["reason"])


def test_a_result_of_pharmcat_below_normal_says_the_other_copy_may_be_hit(
    tmp_path: Path,
) -> None:
    """A carried allele that ClinVar files as a drug response is no hit of `sources.copies`;
    PharmCAT's own DPYD result, where it is below normal, is what says it."""
    reduced = PHARMCAT_REDUCED.format(score="1.0")
    (row,) = _rows(tmp_path, (_claim(), "1"), activity="1.0")
    assert _placed(row)[:2] == ("finding", "drugs")
    assert str(row["reason"]).endswith(reduced)
    for activity in ("2.0", None):
        (row,) = _rows(tmp_path, (_claim(), "1"), activity=activity)
        assert "PharmCAT's DPYD result here" not in str(row["reason"])
    # Two copies already say both are hit.
    (row,) = _rows(tmp_path, (_claim(), "2"), activity="1.0")
    assert "PharmCAT's DPYD result here" not in str(row["reason"])


def test_it_is_for_whoever_prescribes(tmp_path: Path) -> None:
    (row,) = _rows(tmp_path, (_claim(), "1"))
    shaped = {
        **row,
        "claim": json.loads(str(row["claim"])),
        "gene_call": None,
        "sources": [{"source": "clinvar"}],
        "marker": {"rsid": None},
        "validity": {"source_level": row["source_level"], "reason": row["reason"]},
    }
    assert labels(shaped)["audience"] is Audience.PRESCRIBER


def test_the_list_of_what_pharmcat_reads_is_of_the_pinned_version() -> None:
    path = files("genokeeper").joinpath("resources", "pgx", "dpyd_alleles.tsv")
    assert path.read_text().startswith(f"# version: {PHARMCAT_VERSION}\n")
    assert len(pharmcat_reads()) == 83 and {STAR_7[1], R21X[1]} <= pharmcat_reads()
