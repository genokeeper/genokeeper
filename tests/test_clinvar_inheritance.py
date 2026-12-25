"""One copy of a ClinVar variant placed by its own diseases' inheritance: each record's
conditions and MONDO ids are ClinVar's (GRCh38 release of 2026-12-08), each mode ClinGen's or
GenCC's (exports of 2026-12-13). No genotype here is a person's."""

from typing import Any

import pytest

from genokeeper.config import load_grading
from genokeeper.evidence.clingen import Curation
from genokeeper.evidence.clinvar import (
    DOMINANT_NOTE,
    INHERITANCE_REASON,
    MATERNAL_REASON,
    X_LINKED_NOTE,
    ValidityGrade,
    grade_clinvar,
)
from genokeeper.evidence.disease import Dominance, dominance, parse_clndisdb
from genokeeper.genelists import load_gene_lists

LISTS = load_gene_lists()
CLINVAR = "https://www.ncbi.nlm.nih.gov/clinvar/variation"
TWO = "criteria_provided,_multiple_submitters,_no_conflicts"


def _cur(mondo: str, *modes: str, word: str = "Definitive") -> Curation:
    return Curation(mondo, word, frozenset(modes))


CURATIONS = {
    "GJB2": [
        _cur("MONDO:0019497", "AR"),
        _cur("MONDO:0009076", "AR"),
        _cur("MONDO:0011103", "AD", word="Strong"),
        _cur("MONDO:0007852", "AD"),
    ],
    "HBB": [_cur("MONDO:0054801", "AD"), _cur("MONDO:0013517", "AR")],
    "HNRNPU": [_cur("MONDO:0033362", "AD")],
}
# GJB2 R75W (17011) and 35delG (17004): both name dominant and recessive deafness.
MIXED_IDS = (
    "MONDO:MONDO:0019497|MONDO:MONDO:0011103|MONDO:MONDO:0009076|MONDO:MONDO:0007852|."
)
MIXED_NAMES = (
    "Non-syndromic_genetic_hearing_loss|Autosomal_dominant_nonsyndromic_hearing_loss_3A"
    "|Autosomal_recessive_nonsyndromic_hearing_loss_1A"
    "|Palmoplantar_keratoderma_with_deafness_syndrome|not_provided"
)


def _of(gene: str, ids: str, names: str) -> Dominance:
    return dominance(parse_clndisdb(ids), names, CURATIONS.get(gene, []))


def _grade(gene: str, dosage: str = "1", **kw: Any) -> ValidityGrade:
    given: dict[str, Any] = {
        "clnsig": "Pathogenic",
        "clnrevstat": TWO,
        "gene_validity": "Definitive",
        "validity_matched": True,
        "lists": LISTS,
        "faf_grpmax": None,
        "grading": load_grading(),
    }
    return grade_clinvar(gene=gene, dosage=dosage, **(given | kw))


@pytest.mark.parametrize(
    ("gene", "ids", "names", "inheritance", "was"),
    [
        # {CLINVAR}/15322/: familial erythrocytosis 6, dominant; HBB is on Tier 3 as AR.
        (
            "HBB",
            "MedGen:C1|MONDO:MONDO:0054801",
            "not_provided|Erythro",
            None,
            "carrier",
        ),
        # {CLINVAR}/559858/: a dominant epilepsy; CGD calls HNRNPU recessive.
        ("HNRNPU", "MONDO:MONDO:0033362|.", "DEE_54|not_provided", "AR", None),
    ],
)
def test_one_copy_for_a_dominant_disease_is_a_risk(
    gene: str, ids: str, names: str, inheritance: str | None, was: str | None
) -> None:
    before = _grade(gene, inheritance=inheritance)
    assert (before.topic and str(before.topic)) == was
    grade = _grade(gene, inheritance=inheritance, dominance=_of(gene, ids, names))
    assert (str(grade.kind), str(grade.topic)) == ("finding", "risks")
    assert (str(grade.level), grade.reason) == ("strong", None)


def test_a_mixed_record_stays_carrier_and_names_the_dominant_disease() -> None:
    """The commonest recessive deafness allele, 35delG, and the dominant R75W cannot be
    told apart by their records, so neither becomes a risk."""
    grade = _grade("GJB2", dominance=_of("GJB2", MIXED_IDS, MIXED_NAMES))
    assert (str(grade.kind), str(grade.topic)) == ("finding", "carrier")
    names = (
        "Autosomal dominant nonsyndromic hearing loss 3A /"
        " Palmoplantar keratoderma with deafness syndrome"
    )
    assert grade.reason == DOMINANT_NOTE.format(names)
    assert (
        _grade("GJB2", "2", dominance=_of("GJB2", MIXED_IDS, MIXED_NAMES)).reason
        is None
    )


def test_dominance_needs_every_named_disease() -> None:
    dominant = _cur("MONDO:1", "AD")
    gene = [dominant, _cur("MONDO:2", "AD", "AR"), _cur("MONDO:3", "SD")]
    gene.append(_cur("MONDO:4", "AD", word="Limited"))

    def of(*ids: int) -> tuple[bool, tuple[str, ...]]:
        text = "|".join(f"MONDO:MONDO:{i}" for i in ids)
        found = dominance(parse_clndisdb(text), "|".join(f"d{i}" for i in ids), gene)
        return found.only, found.names

    assert of(1) == (True, ("d1",))
    assert of(1, 2) == (False, ("d1", "d2"))
    assert of(1, 3) == (False, ("d1", "d3"))
    assert of(1, 9) == (False, ("d1",))  # a disease nobody gives a mode
    assert of(4) == (False, ())  # Limited: no curation to rest a mode on
    assert dominance(parse_clndisdb("."), "not_provided", gene) == Dominance()


def test_a_recessive_sf_gene_keeps_the_lists_mode() -> None:
    """ACMG SF reports two variants there: one copy must not become its finding."""
    grade = _grade("MUTYH", dominance=Dominance(only=True, names=("x",)))
    assert str(grade.topic) == "carrier"


@pytest.mark.parametrize("gene", ["GLA", "OTC"])
def test_a_womans_copy_acmg_sf_reports_is_a_risk(gene: str) -> None:
    """ACMG SF v3.3, Table 1, footnote a (PMC12318660): heterozygous females are reported
    for Fabry disease and OTC deficiency."""
    grade = _grade(gene, male=False)
    assert (str(grade.kind), str(grade.topic)) == ("finding", "risks")
    assert grade.reason == X_LINKED_NOTE


@pytest.mark.parametrize("gene", ["DMD", "ABCD1", "CDKL5"])
def test_a_womans_other_x_linked_copy_is_carrier_with_a_note(gene: str) -> None:
    grade = _grade(gene, male=False)
    assert (str(grade.topic), grade.reason) == ("carrier", X_LINKED_NOTE)
    assert _grade(gene, "2", male=False).reason is None
    man = _grade(gene, male=True, haploid=True)
    assert X_LINKED_NOTE not in str(man.reason)


def test_a_chrm_claim_says_maternal() -> None:
    """m.3243A>G (`{CLINVAR}/9589/`): mitochondrial inheritance, "also known as maternal"
    (https://medlineplus.gov/genetics/understanding/inheritance/inheritancepatterns/)."""
    grade = _grade("MT-TL1", "2")
    assert grade.reason == MATERNAL_REASON
    assert _grade("NO_SUCH_GENE").reason == INHERITANCE_REASON
