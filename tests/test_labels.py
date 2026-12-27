"""The three labels of a statement (`genokeeper.labels`): whom it is for, whether its result
is the typical one, whether its topic is sensitive. The dashboard tests hold `typical`'s terms."""

from typing import Any

import pytest

from genokeeper.labels import labels


def _statement(
    topic: str, kind: str = "finding", source_level: str | None = None, **changed: Any
) -> dict[str, Any]:
    claim = {"type": "clinvar_germline", "condition": None}
    return {
        "kind": kind,
        "topic": topic,
        "gene": "BRCA1",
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
    ],
)  # fmt: skip
def test_audience(statement: dict[str, Any], audience: str | None) -> None:
    assert labels(statement)["audience"] == audience


def _repeat(gene: str) -> dict[str, Any]:
    source = [{"source": "expansionhunter", "id": gene, "version": "5"}]
    return _statement("risks", kind="non_finding", gene=gene, sources=source)


@pytest.mark.parametrize(
    ("statement", "sensitive"),
    [
        (_statement("risks", gene="APOE"), True),
        (_repeat("HTT"), True),
        # The repeat is a late ataxia; the gene's other variants are not.
        (_repeat("CACNA1A"), True),
        (_statement("risks", gene="CACNA1A"), False),
        (_repeat("DMPK"), False),
        (_statement("risks", gene=None, claim={"type": "pgs", "condition": "Parkinson's disease"}), True),
        (_statement("risks", gene=None, claim={"type": "pgs", "condition": "Asthma"}), False),
        (_statement("risks", gene="X", claim={"condition": "not_provided|Frontotemporal_dementia_1"}), True),
        # One other disease keeps the result in view: a Gaucher carrier stays told.
        (_statement("carrier", gene="GBA1", claim={"condition": "Gaucher_disease|Lewy_body_dementia"}), False),
        (_statement("risks", claim={"condition": "not_provided"}), False),
        (_statement("risks"), False),
    ],
)  # fmt: skip
def test_sensitive(statement: dict[str, Any], sensitive: bool) -> None:
    assert labels(statement)["sensitive"] is sensitive
