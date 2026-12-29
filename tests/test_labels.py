"""The three labels of a statement (`genokeeper.labels`): whom it is for, whether its result
is the typical one, whether its topic is sensitive. The dashboard tests hold `typical`'s terms."""

from typing import Any

import pytest

from genokeeper.evidence.clinvar import (
    DOMINANT_NOTE,
    HEMIZYGOUS_REASON,
    INHERITANCE_REASON,
    X_LINKED_NOTE,
)
from genokeeper.labels import copies_mean, diseases, labels
from genokeeper.phasing import IN_CIS_REASON, IN_TRANS_REASON
from genokeeper.sources.promote import COMPOUND_HET_REASON


def _statement(
    topic: str, kind: str = "finding", source_level: str | None = None, **changed: Any
) -> dict[str, Any]:
    claim = {"type": "clinvar_germline", "condition": None}
    return {
        "kind": kind,
        "topic": topic,
        "gene": "BRCA1",
        "marker": {"rsid": None, "grch38": None},
        "claim": claim,
        "gene_call": None,
        "validity": {"level": "strong", "source_level": source_level, "reason": None},
        "sources": [{"source": "clinvar", "id": "1", "version": "1"}],
        **changed,
    }


CLINPGX = {"type": "pharmgkb_clinical_annotation"}
NORMAL = {"diplotype": "*1/*1", "phenotype": "Normal Metabolizer"}


@pytest.mark.parametrize(
    ("statement", "audience"),
    [
        (_statement("risks"), "doctor"),
        (_statement("risks", claim={"type": "pgs"}), "interest"),
        (_statement("carrier"), "family"),
        (_statement("traits"), "interest"),
        (_statement("drugs", claim={"type": "deletion"}), "prescriber"),
        (_statement("drugs", source_level="ClinPGx level 1B", claim=CLINPGX), "prescriber"),
        (_statement("drugs", source_level="ClinPGx level 2A", claim=CLINPGX), "interest"),
        # A carried HLA risk allele is the exception itself, whatever its level.
        (_statement("drugs", source_level="PharmGKB 2A", claim={"type": "hla_allele"}), "prescriber"),
        (_statement("drugs", claim={"type": "pharmcat_gene"}, gene_call=NORMAL), "typical"),
        (_statement("risks", kind="watch"), None),
        (_statement("drugs", kind="unassessed"), None),
        (_statement("carrier", kind="non_finding"), None),
        (_statement("risks", claim=None), "doctor"),
        # One research association grades nobody's risk; the commonest APOE genotype is typical.
        (_statement("risks", claim={"type": "gwas_association"}), "interest"),
        (_statement("risks", claim={"type": "apoe_diplotype", "diplotype": "ε3/ε3"}), "typical"),
        (_statement("risks", claim={"type": "apoe_diplotype", "diplotype": "ε3/ε4"}), "doctor"),
    ],
)  # fmt: skip
def test_audience(statement: dict[str, Any], audience: str | None) -> None:
    assert labels(statement)["audience"] == audience


@pytest.mark.parametrize("kind", ["unassessed", "watch"])
def test_only_what_was_assessed_is_typical(kind: str) -> None:
    claim = {"type": "pharmcat_gene"}
    assert labels(_statement("drugs", claim=claim, gene_call=NORMAL))["typical"]
    assert not labels(_statement("drugs", kind, claim=claim, gene_call=NORMAL))["typical"]  # fmt: skip


EPSILON = {"marker": {"rsid": "rs7412", "grch38": None}}


def _repeat(gene: str) -> dict[str, Any]:
    source = [{"source": "expansionhunter", "id": gene, "version": "5"}]
    return _statement("risks", kind="non_finding", gene=gene, sources=source)


def _named(condition: str | None, gene: str = "BRCA1") -> dict[str, Any]:
    return _statement("risks", gene=gene, claim={"condition": condition})


@pytest.mark.parametrize(
    ("statement", "sensitive"),
    [
        # APOE's ε genotype itself tells the risk of Alzheimer's, whatever the claim is about;
        # the gene's treatable cholesterol variants do not.
        (_named("Familial_type_3_hyperlipoproteinemia", "APOE") | EPSILON, True),
        (_named("LDL cholesterol levels", "TOMM40") | EPSILON, True),
        (_named(None, "APOE"), True),
        (_named("Hypercholesterolemia,_familial,_1", "APOE"), False),
        (_named("LDL cholesterol levels", "APOE"), False),
        (_repeat("HTT"), True),
        # The repeat is a late ataxia; the gene's other variants are not.
        (_repeat("CACNA1A"), True),
        (_statement("risks", gene="CACNA1A"), False),
        (_repeat("DMPK"), False),
        *((_repeat(gene), True) for gene in ("BIN1", "DAB1", "BEAN1", "EP400", "GOLGA8A", "NOTCH2NLC")),
        # A listed gene goes by the disease its claim names, and by the gene when it names none.
        (_named(None, "SOD1"), True),
        (_named("not_provided|LRRK2-related_disorder|Inborn_genetic_diseases", "LRRK2"), True),
        (_named("Interstitial_pulmonary_disease", "LRRK2"), False),
        (_named("Autosomal_dominant_Charcot-Marie-Tooth_disease_type_2Y", "VCP"), False),
        (_named("Acne_inversa,_familial,_3|Alzheimer_disease_3", "PSEN1"), True),
        (_named("Neuronal_ceroid_lipofuscinosis_type_11", "GRN"), True),
        # Any other gene: every named disease is the topic's.
        (_named("Amyotrophic_lateral_sclerosis_type_4|not_provided|SETX-related_disorder|See_cases", "SETX"), True),
        (_named("Gaucher_disease|Lewy_body_dementia", "GBA1"), False),
        (_named("Parkinson_disease,_late-onset", "GBA1"), True),
        (_named("not_provided"), False),
        (_named("BRCA1-related_disorder"), False),
        (_named(None), False),
        (_named("Spinocerebellar_ataxia_type_14"), True),
        (_named("Spinocerebellar_ataxia_type_29"), False),
        (_named("Autosomal_recessive_spinocerebellar_ataxia_13"), False),
        (_named("Childhood-onset_autosomal_recessive_slowly_progressive_spinocerebellar_ataxia"), False),
        # Not the disease a word of it suggests.
        (_named("Wolff-Parkinson-White_pattern"), False),
        (_named("Niemann-Pick_disease,_type_C"), False),
        (_named("Rapid_onset_dystonia_parkinsonism"), False),
        (_named("MM+DMDF / Encephalomyopathy / Dementia+diabetes+ophthalmoplegia"), False),
        (_named("Parkinson's disease"), True),
        (_named("Asthma"), False),
    ],
)  # fmt: skip
def test_sensitive(statement: dict[str, Any], sensitive: bool) -> None:
    assert labels(statement)["sensitive"] is sensitive


NOTE = f"no ClinGen gene validity; {DOMINANT_NOTE.format('deafness')}"


@pytest.mark.parametrize(
    ("topic", "dosage", "reason", "changed", "means"),
    [
        ("carrier", "1", None, {}, "carrier"),
        ("carrier", "1", NOTE, {}, "carrier_or_ill"),
        ("carrier", "1", X_LINKED_NOTE, {}, "x_linked"),
        ("carrier", "1", IN_CIS_REASON, {}, "carrier"),
        ("risks", "1", None, {}, "one_enough"),
        ("risks", "1", X_LINKED_NOTE, {}, "x_linked"),
        ("risks", "1", f"no assertion criteria; {INHERITANCE_REASON}", {}, "unknown"),
        ("risks", "1", HEMIZYGOUS_REASON, {}, "only_copy"),
        ("risks", "1", IN_TRANS_REASON, {}, "pair"),
        ("risks", "1", f"{INHERITANCE_REASON}; {COMPOUND_HET_REASON}", {}, "pair_unknown"),
        ("risks", "2", INHERITANCE_REASON, {}, "both"),
        ("risks", "1", None, {"classification": "Established_risk_allele"}, "raises_risk"),
        # Nothing is said where the copies say nothing.
        ("risks", "1", None, {"classification": "Conflicting_classifications_of_pathogenicity"}, None),
        ("risks", "1", None, {"classification": "a new term"}, None),
        ("risks", "1", None, {"type": "deletion"}, None),
        ("risks", "unknown", None, {}, None),
        ("drugs", "1", None, {}, None),
    ],
)  # fmt: skip
def test_what_the_copies_of_a_clinvar_finding_usually_mean(
    topic: str,
    dosage: str,
    reason: str | None,
    changed: dict[str, str],
    means: str | None,
) -> None:
    claim = {"type": "clinvar_germline", "classification": "Pathogenic", **changed}
    validity = {"level": "strong", "source_level": None, "reason": reason}
    finding = _statement(
        topic, claim=claim, genotype={"dosage": dosage}, validity=validity
    )
    assert copies_mean(finding) == means
    assert copies_mean({**finding, "gene": "MT-TL1"}) is None


def test_the_diseases_a_claim_names() -> None:
    said = "F11-related_disorder|not_provided|Factor_XI_deficiency|Inborn_genetic_diseases|Not_Specified"
    assert diseases({"condition": said}) == ["Factor XI deficiency"]
    assert diseases({"condition": None}) == diseases({}) == []
