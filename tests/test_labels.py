"""The three labels of a statement (`genokeeper.labels`): whom it is for, whether its result
is the typical one, whether its topic is sensitive. The dashboard tests hold `typical`'s terms."""

from typing import Any

import pytest

from genokeeper.evidence.clinvar import (
    DOMINANT_NOTE,
    HEMIZYGOUS_REASON,
    INHERITANCE_REASON,
    ONE_COPY_NOTE,
    X_LINKED_NOTE,
)
from genokeeper.evidence.disease import DISPUTED_NOTE
from genokeeper.labels import aside, copies_mean, diseases, labels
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


def _two_copies(one: str | None) -> dict[str, Any]:
    two = "Autosomal_recessive_early-onset_Parkinson_disease_6"
    claim = {"type": "clinvar_germline", "condition": one, "two_copies_condition": two}
    return _statement("risks", gene="GBA1", claim=claim)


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
        # A row about one copy keeps the names that need two under a key of its own.
        (_two_copies(None), True),
        (_two_copies("Asthma"), False),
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
        ("risks", "1", ONE_COPY_NOTE.format("deafness"), {}, "one_enough"),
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


LATE = "Parkinson_disease,_late-onset"


@pytest.mark.parametrize(
    ("condition", "shown"),
    [
        (f"Gaucher_disease|{LATE}|not_provided", "Gaucher_disease|not_provided"),
        (f"{LATE}|Late_onset_dementia|Gaucher_disease", "Gaucher_disease"),
        ("MM / Dementia+diabetes / DEAF", "MM / DEAF"),
        # ClinVar's own names: a neighbour's "recessive" or "childhood" is not the ataxia's.
        (
            "Hydrocephalus,_nonsyndromic,_autosomal_recessive_1|Spinocerebellar_ataxia_type_40",
            "Hydrocephalus,_nonsyndromic,_autosomal_recessive_1",
        ),
        (
            "Spinocerebellar_ataxia_type_48|Autosomal_recessive_spinocerebellar_ataxia_16",
            "Autosomal_recessive_spinocerebellar_ataxia_16",
        ),
        ("Gaucher_disease|Parkinsonism|Idiopathic_Parkinsonism", "Gaucher_disease"),
        ("Gaucher_disease", "Gaucher_disease"),
        # Wholly on the topic: not shown at all, so nothing is taken out.
        (f"{LATE}|not_provided", f"{LATE}|not_provided"),
        (None, None),
    ],
)
def test_a_record_leaves_out_the_topics_names_while_it_is_closed(
    condition: str | None, shown: str | None
) -> None:
    finding = _statement("risks", claim={"condition": condition})
    finding |= labels(finding)
    assert aside(finding)["claim"]["condition"] == shown
    assert finding["claim"]["condition"] == condition


def _noted(names: str) -> str:
    return DOMINANT_NOTE.format(names)


@pytest.mark.parametrize(
    ("reason", "shown"),
    [
        (_noted("Parkinson disease, late-onset"), None),
        (_noted("Lewy body dementia / Parkinson disease, late-onset and 2 more"), None),
        (_noted("deafness / Parkinson disease and 1 more"), _noted("deafness and 1 more")),
        (_noted("deafness / keratoderma"), _noted("deafness / keratoderma")),
        (f"no assertion criteria; {_noted('ataxia / Parkinson disease')}; few reads", f"no assertion criteria; {_noted('ataxia')}; few reads"),
        ("few reads; read as Alzheimer disease", "few reads"),
        (_noted("deafness, autosomal recessive / spinocerebellar ataxia type 40"), _noted("deafness, autosomal recessive")),
        ("a recessive form; read as spinocerebellar ataxia type 40", "a recessive form"),
        ("few reads", "few reads"),
        (None, None),
    ],
)  # fmt: skip
def test_a_stored_note_leaves_out_the_topics_names_while_it_is_closed(
    reason: str | None, shown: str | None
) -> None:
    """The note says that one copy is enough, so what the copies mean follows it."""
    validity = {"level": "strong", "source_level": None, "reason": reason}
    claim = {"type": "clinvar_germline", "classification": "Pathogenic", "condition": "Gaucher_disease"}  # fmt: skip
    finding = _statement("carrier", claim=claim, validity=validity, genotype={"dosage": "1"})  # fmt: skip
    finding |= labels(finding)
    assert aside(finding)["validity"]["reason"] == shown
    noted = shown is not None and "dominant condition" in shown
    assert copies_mean(aside(finding)) == ("carrier_or_ill" if noted else "carrier")


@pytest.mark.parametrize(
    ("gene", "condition", "own", "rated", "marked"),
    [
        ("GLE1", "Lethal_congenital_contracture_syndrome_1", "lethal congenital contracture syndrome 1", "amyotrophic lateral sclerosis", True),
        ("KCND3", "Spinocerebellar_ataxia_type_19/22|Brugada_syndrome_9", "spinocerebellar ataxia type 19/22", "Brugada syndrome", True),
        ("RASA1", "Capillary_malformation-arteriovenous_malformation_1", "CM-AVM 1", "Noonan syndrome", None),
    ],
)  # fmt: skip
def test_a_disputed_reason_that_names_the_topic_is_marked_beside_sensitive(
    gene: str, condition: str, own: str, rated: str, marked: bool | None
) -> None:
    note = DISPUTED_NOTE.format(own, rated, "Disputed")
    claim = {"type": "clinvar_germline", "condition": condition, "disputed": note}
    found = _statement("risks", gene=gene, claim=claim)
    assert labels(found)["sensitive"] is False
    assert labels(found).get("disputed_sensitive") is marked
