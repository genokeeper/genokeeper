"""ClinVar's diseases (CLNDISDB) matched to ClinGen's curations by MONDO ID."""

from genokeeper.evidence.clingen import Curation
from genokeeper.evidence.disease import CurationMatch, match_curation, parse_clndisdb


def test_parse_clndisdb_keeps_one_set_of_mondo_ids_per_disease() -> None:
    assert parse_clndisdb("MedGen:C1|MONDO:MONDO:0011450,OMIM:604370") == [
        frozenset(),
        frozenset({"MONDO:0011450"}),
    ]


def test_parse_clndisdb_of_no_value() -> None:
    assert parse_clndisdb(".") == [frozenset()]


def _diseases(*mondo: str) -> list[frozenset[str]]:
    return [frozenset({m}) for m in mondo]


CURATIONS = {
    "GENE": [
        Curation("MONDO:0000001", "Moderate"),
        Curation("MONDO:0000002", "Definitive"),
        Curation("MONDO:0000003", "Disputed"),
        Curation("MONDO:0000004", "Limited"),
        Curation("MONDO:0000005", "Refuted"),
    ]
}


def test_strongest_matched_positive_wins() -> None:
    found = match_curation(
        "GENE", _diseases("MONDO:0000001", "MONDO:0000002"), CURATIONS, "Definitive"
    )
    assert found == CurationMatch("Definitive", matched=True)
    # A matched positive beats a matched negative.
    found = match_curation(
        "GENE", _diseases("MONDO:0000003", "MONDO:0000001"), CURATIONS, "Definitive"
    )
    assert found == CurationMatch("Moderate", matched=True)


def test_matched_negative_only_without_positive() -> None:
    found = match_curation("GENE", _diseases("MONDO:0000003"), CURATIONS, "Definitive")
    assert found == CurationMatch("Disputed", matched=True)
    found = match_curation(
        "GENE", _diseases("MONDO:0000003", "MONDO:0000005"), CURATIONS, "Definitive"
    )
    assert found == CurationMatch("Refuted", matched=True)


def test_unmatched_diseases_ignored_when_one_matches() -> None:
    # MONDO:0000009 has no curation; the gene's Refuted curation is for another disease.
    found = match_curation(
        "GENE", _diseases("MONDO:0000009", "MONDO:0000001"), CURATIONS, "Definitive"
    )
    assert found == CurationMatch("Moderate", matched=True)


def test_no_match_falls_back_to_gene_level() -> None:
    found = match_curation("GENE", _diseases("MONDO:0000009"), CURATIONS, "Definitive")
    assert found == CurationMatch("Definitive", matched=False)
    assert match_curation("GENE", [frozenset()], CURATIONS, "Definitive") == (
        CurationMatch("Definitive", matched=False)
    )
    assert match_curation("OTHER", _diseases("MONDO:0000001"), CURATIONS, None) == (
        CurationMatch(None, matched=False)
    )


def test_a_curation_without_a_mondo_id_matches_nothing() -> None:
    curations = {"GENE": [Curation("", "Definitive")]}
    assert match_curation("GENE", [frozenset()], curations, "Definitive") == (
        CurationMatch("Definitive", matched=False)
    )


def test_limited_is_not_positive() -> None:
    found = match_curation(
        "GENE", _diseases("MONDO:0000004", "MONDO:0000003"), CURATIONS, "Definitive"
    )
    assert found == CurationMatch("Disputed", matched=True)
    found = match_curation("GENE", _diseases("MONDO:0000004"), CURATIONS, "Definitive")
    assert found == CurationMatch("Limited", matched=True)


# TRIM32 as ClinGen and GenCC curate it (exports of 2026-12-13). ClinVar 7350, D487N, names
# Bardet-Biedl syndrome 11 and Hutterite muscular dystrophy
# (https://www.ncbi.nlm.nih.gov/clinvar/variation/7350/).
BBS11, DYSTROPHY, HUTTERITE = "MONDO:0014439", "MONDO:0015152", "MONDO:0009683"
TRIM32 = [Curation(BBS11, "Limited"), Curation(DYSTROPHY, "Definitive")]
BY_GENCC = [*TRIM32, Curation(HUTTERITE, "Definitive")]


def _trim32(
    named: list[str], curated: list[Curation], known: list[Curation], level: str
) -> CurationMatch:
    ids = [frozenset({m}) for m in named]
    return match_curation("TRIM32", ids, {"TRIM32": curated}, level, known)


def test_a_limited_match_does_not_speak_for_the_records_other_disease() -> None:
    both = _trim32([BBS11, HUTTERITE], TRIM32, BY_GENCC, "Definitive")
    assert both == CurationMatch("Definitive", matched=False)


def test_a_limited_match_stands_without_another_curated_disease() -> None:
    limited = CurationMatch("Limited", matched=True)
    # The record names that disease alone, or beside one nobody curates for the gene.
    assert _trim32([BBS11], TRIM32, BY_GENCC, "Definitive") == limited
    assert _trim32([BBS11, "MONDO:0015356"], TRIM32, BY_GENCC, "Definitive") == limited
    # The other disease is no better than Limited; or the gene is not.
    weak = [*TRIM32, Curation(HUTTERITE, "Limited")]
    assert _trim32([BBS11, HUTTERITE], TRIM32, weak, "Definitive") == limited
    assert _trim32([BBS11, HUTTERITE], TRIM32[:1], BY_GENCC, "Limited") == limited


def test_a_disputed_match_is_never_outweighed() -> None:
    disputed = [Curation(BBS11, "Disputed"), TRIM32[1]]
    found = _trim32([BBS11, HUTTERITE], disputed, BY_GENCC, "Definitive")
    assert found == CurationMatch("Disputed", matched=True)
