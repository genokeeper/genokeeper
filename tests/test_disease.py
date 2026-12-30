"""ClinVar's diseases (CLNDISDB) matched to ClinGen's curations by MONDO ID."""

import re
from dataclasses import replace
from pathlib import Path

import pytest

from genokeeper.evidence.clingen import Curation
from genokeeper.evidence.clingen import gene_level as clingen_level
from genokeeper.evidence.disease import (
    DISPUTED_NOTE,
    DISPUTED_ONE_COPY,
    GENERAL_NOTE,
    CurationMatch,
    Disputed,
    general_names,
    match_curation,
    parse_clndisdb,
)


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


# Genes as ClinGen (`BY_CLINGEN`) and GenCC curate them (exports of 2026-12-13); each record's
# diseases are ClinVar's (https://www.ncbi.nlm.nih.gov/clinvar/variation/<id>/).
def _cur(mondo: str, word: str, name: str, mode: str = "AR") -> Curation:
    return Curation(mondo, word, frozenset({mode}), name)


AMD2, RETINOPATHY, CORD3 = "MONDO:0007932", "MONDO:0800406", "MONDO:0011395"
BBS11, DYSTROPHY, LGMD2H = "MONDO:0014439", "MONDO:0015152", "MONDO:0009683"
PCD, PCD52, HETEROTAXY = "MONDO:0016575", "MONDO:0957922", "MONDO:0018677"
BREAST, NBSLD = "MONDO:0016419", "MONDO:0013118"
BY_CLINGEN = {
    "ABCA4": [
        _cur(RETINOPATHY, "Definitive", "ABCA4-related retinopathy"),
        _cur(AMD2, "Disputed", "age related macular degeneration 2", "AD"),
    ],
    "TRIM32": [
        _cur(BBS11, "Limited", "Bardet-Biedl syndrome 11"),
        _cur(DYSTROPHY, "Definitive", "limb-girdle muscular dystrophy"),
    ],
    "DAW1": [
        _cur(HETEROTAXY, "Moderate", "visceral heterotaxy"),
        _cur(PCD, "Limited", "primary ciliary dyskinesia"),
    ],
    "RAD50": [_cur(BREAST, "Refuted", "hereditary breast carcinoma", "AD")],
}
BY_GENCC = {
    "ABCA4": [_cur(CORD3, "Definitive", "cone-rod dystrophy 3")],
    "TRIM32": [
        _cur(BBS11, "Strong", "Bardet-Biedl syndrome 11"),
        _cur(LGMD2H, "Definitive", "limb-girdle muscular dystrophy type 2H"),
    ],
    "DAW1": [_cur(PCD52, "Strong", "ciliary dyskinesia, primary, 52")],
    "RAD50": [_cur(NBSLD, "Strong", "Nijmegen breakage syndrome-like disorder")],
}


def _rated(
    gene: str, *named: str, gencc: list[Curation] | None = None
) -> CurationMatch:
    known = [*BY_CLINGEN[gene], *(BY_GENCC[gene] if gencc is None else gencc)]
    level = clingen_level(BY_CLINGEN[gene])
    return match_curation(gene, _diseases(*named), BY_CLINGEN, level, known)


@pytest.mark.parametrize(
    ("gene", "named", "word"),
    [
        ("ABCA4", [CORD3, AMD2], "Definitive"),  # 99468: Disputed for AMD2
        ("TRIM32", [BBS11, LGMD2H], "Definitive"),  # 7350, D487N: Limited for BBS11
        ("RAD50", [NBSLD, BREAST], "Strong"),  # 567271: no positive rating by ClinGen
    ],
)
def test_the_best_supported_disease_a_record_names_grades_it(
    gene: str, named: list[str], word: str
) -> None:
    found = _rated(gene, *named)
    assert (found.classification, found.matched) == (word, True)


def test_a_general_name_lifts_by_the_supported_disease_it_covers() -> None:
    """BR-215: BRIP1's records name hereditary breast cancer, which ClinGen refutes, and
    "Hereditary cancer-predisposing syndrome", which covers its ovarian cancer."""
    ovary = _cur("MONDO:0016248", "Definitive", "familial ovarian cancer", "AD")
    rated = {"BRIP1": [ovary, _cur(BREAST, "Refuted", "hereditary breast carcinoma")]}
    general = "Hereditary_cancer-predisposing_syndrome|Familial_cancer_of_breast"

    def found(names: str, *named: str) -> CurationMatch:
        ids = _diseases(BREAST, *named)
        return match_curation("BRIP1", ids, rated, "Definitive", rated["BRIP1"], names)

    lifted = found(general)
    assert (lifted.classification, lifted.matched, lifted.general) == ("Definitive", True, True)  # fmt: skip
    assert lifted.note == GENERAL_NOTE.format(
        "Refuted", "hereditary breast carcinoma", "Hereditary cancer-predisposing syndrome",
        "familial ovarian cancer")  # fmt: skip
    # The bad disease alone, or a name that is not on the list, changes nothing; a record that
    # names the supported disease is lifted by it.
    for names in ("Familial_cancer_of_breast", "Neoplasm_of_stomach"):
        assert found(names) == CurationMatch("Refuted", matched=True)
    assert not found(general, "MONDO:0016248").general
    # The name covers nothing once its disease is no longer supported.
    rated["BRIP1"][0] = _cur("MONDO:0016248", "Limited", "familial ovarian cancer")
    assert found(general) == CurationMatch("Refuted", matched=True)


def test_the_packaged_general_names_have_their_source() -> None:
    text = Path("src/genokeeper/resources/clinvar_general_names.tsv").read_text()
    rows = [x.split("\t") for x in text.splitlines() if x[0] != "#"][1:]
    assert len(rows) == len(general_names()) == 22
    for _, _, covers, source in rows:
        assert re.fullmatch(r"MONDO:\d{7}(,MONDO:\d{7})*", covers)
        assert re.match(r"name$|MONDO MONDO:\d{7}$|definitions: ", source)


def test_the_reason_names_both_ratings() -> None:
    assert _rated("ABCA4", CORD3, AMD2).note == (
        "ClinGen rates the gene Disputed for age related macular degeneration 2; graded by"
        " another disease the record names, cone-rod dystrophy 3 (Definitive, GenCC)"
    )
    assert _rated("ABCA4", RETINOPATHY, AMD2).note is None


def test_a_bad_rating_stands_without_another_supported_disease() -> None:
    disputed = CurationMatch("Disputed", matched=True)
    assert _rated("ABCA4", AMD2) == disputed  # 851220
    assert _rated("ABCA4", AMD2, "MONDO:0019118") == disputed  # one nobody rates
    weak = [_cur(CORD3, "Limited", "cone-rod dystrophy 3")]
    assert _rated("ABCA4", AMD2, CORD3, gencc=weak) == disputed


def test_clingens_word_on_a_disease_outranks_gencc() -> None:
    """GenCC holds Strong submissions for the very disease ClinGen rates Limited."""
    assert _rated("TRIM32", BBS11) == CurationMatch("Limited", matched=True)
    unnamed = [Curation(BBS11, "Strong")]
    assert _rated("TRIM32", BBS11, gencc=unnamed).classification == "Limited"


def test_a_subtype_of_the_badly_rated_disease_is_no_other_disease() -> None:
    """1325692, DAW1 S364T."""
    assert _rated("DAW1", PCD52, PCD) == CurationMatch("Limited", matched=True)


def test_gencc_hides_nothing_clingen_supports() -> None:
    """The record names no disease ClinGen rates: the gene's own value, as ever."""
    bad = [_cur(CORD3, "Disputed", "cone-rod dystrophy 3")]
    found = _rated("ABCA4", CORD3, gencc=bad)
    assert found == CurationMatch("Definitive", matched=False)


def test_one_copy_follows_the_lifting_diseases_inheritance() -> None:
    """RAD50's Nijmegen-like disorder is recessive; the breast cancer ClinGen refutes is
    not what one copy would mean."""
    assert _rated("RAD50", NBSLD, BREAST).recessive
    assert not _rated("RAD50", BREAST).recessive
    dominant = [_cur(NBSLD, "Strong", "Nijmegen breakage syndrome-like disorder", "AD")]
    assert not _rated("RAD50", NBSLD, BREAST, gencc=dominant).recessive


def test_a_gene_clingen_supports_as_dominant_is_not_placed_as_recessive() -> None:
    """4081277, COL6A3: it names dystonia 27 (Limited), recessive Ullrich dystrophy, which
    lifts it, and dominant Bethlem myopathy 1C, which nobody rates by that ID."""
    rated = [
        _cur("MONDO:0014627", "Limited", "dystonia 27"),
        _cur("MONDO:0100225", "Definitive", "collagen 6-related myopathy", "AD"),
    ]
    ullrich = _cur("MONDO:0958236", "Definitive", "Ullrich dystrophy 1C")
    named = _diseases("MONDO:0014627", "MONDO:0958236")
    known = [*rated, ullrich]
    found = match_curation("COL6A3", named, {"COL6A3": rated}, "Definitive", known)
    assert (found.classification, found.recessive) == ("Definitive", False)


def test_a_bad_rating_of_a_disease_the_record_does_not_name_decides_nothing() -> None:
    """BR-203. 13496, POLG A467T: ClinGen rates POLG for Leigh syndrome alone, Limited, and
    the record names Alpers syndrome, which GenCC holds Definitive submissions for."""
    leigh, alpers = "MONDO:0009723", "MONDO:0008758"
    rated = [_cur(leigh, "Limited", "Leigh syndrome")]
    known = [*rated, _cur(alpers, "Definitive", "Alpers syndrome")]

    def found(*named: str, carrier: bool = True) -> CurationMatch:
        return match_curation(
            "POLG",
            _diseases(*named),
            {"POLG": rated},
            "Limited",
            known,
            carrier=carrier,
        )

    assert found(alpers) == CurationMatch(
        "Definitive",
        matched=True,
        note="ClinGen rates the gene Limited for Leigh syndrome; graded by another disease the"
        " record names, Alpers syndrome (Definitive, GenCC)",
        recessive=True,
    )
    # GenCC's Moderate alone does not outweigh it: LRP2 4072186, Stickler syndrome.
    weak = [*rated, _cur(alpers, "Moderate", "Alpers syndrome")]
    kept = match_curation(
        "POLG", _diseases(alpers), {"POLG": rated}, "Limited", weak, carrier=True
    )
    assert (kept.classification, kept.matched) == ("Limited", False)
    assert kept.disputed and kept.disputed.level == "Moderate"
    # Outside the carrier lists the gene's own value stands (CLCN2, SCN9A).
    note = DISPUTED_NOTE.format("Alpers syndrome", "Leigh syndrome", "Limited")
    assert found(alpers, carrier=False) == CurationMatch(
        "Limited",
        matched=False,
        disputed=Disputed("Definitive", note, DISPUTED_ONE_COPY),
    )
    # So it does for a disease nobody supports, or none with an ID.
    for named in ("MONDO:0000009", ""):
        assert found(named) == CurationMatch("Limited", matched=False)


def test_a_form_of_the_badly_rated_disease_is_not_lifted_alone() -> None:
    """PCDH15: ClinGen rates nonsyndromic hearing loss Limited; GenCC's deafness 23 is a form
    of it, its Usher syndrome 1F is not."""
    rated = [_cur("MONDO:0019497", "Limited", "nonsyndromic genetic hearing loss")]
    form = _cur("MONDO:0012293", "Definitive", "autosomal recessive nonsyndromic hearing loss 23")  # fmt: skip
    usher = _cur("MONDO:0011186", "Definitive", "Usher syndrome type 1F")
    known = [*rated, form, usher]
    for disease, word in ((form, "Limited"), (usher, "Definitive")):
        found = match_curation(
            "PCDH15",
            _diseases(disease.mondo),
            {"PCDH15": rated},
            "Limited",
            known,
            carrier=True,
        )
        assert found.classification == word


HCM, HCM14, HCM25 = "MONDO:0005045", "MONDO:0013197", "MONDO:0011843"


def test_the_deciding_disease_is_none_clingen_disputes_for_the_gene() -> None:
    """3366965, MYH6: Limited for dilated cardiomyopathy 1EE. ClinGen disputes hypertrophic
    cardiomyopathy, which the record names only as its form 14; the septal defect decides."""
    dcm, asd = "MONDO:0013198", "MONDO:0013567"
    rated = [
        _cur(HCM, "Disputed", "hypertrophic cardiomyopathy", "AD"),
        _cur(dcm, "Limited", "dilated cardiomyopathy 1EE", "AD"),
    ]
    form = _cur(HCM14, "Strong", "hypertrophic cardiomyopathy 14", "AD")
    known = [*rated, form, _cur(asd, "Moderate", "atrial septal defect 3", "AD")]
    named = _diseases(dcm, HCM14, asd)
    found = match_curation("MYH6", named, {"MYH6": rated}, "Disputed", known)
    assert found.classification == "Moderate"
    assert found.note is not None and "atrial septal defect 3 (Moderate" in found.note


def test_the_files_order_does_not_choose_the_disease() -> None:
    other = _cur("MONDO:0009549", "Definitive", "early-onset retinal dystrophy")
    both = [BY_GENCC["ABCA4"][0], other]
    named = [AMD2, CORD3, other.mondo]
    notes = {_rated("ABCA4", *named, gencc=g).note for g in (both, both[::-1])}
    assert len(notes) == 1 and "early-onset retinal dystrophy" in str(notes)
    # Two bad ratings of one class: the same.
    bad = [
        _cur("MONDO:0000008", "Disputed", "disease b"),
        _cur("MONDO:0000007", "Disputed", "disease a"),
    ]
    named_all = _diseases("MONDO:0000007", "MONDO:0000008", CORD3)
    for rated in (bad, bad[::-1]):
        known = [*rated, *BY_GENCC["ABCA4"]]
        found = match_curation("G", named_all, {"G": rated}, "Disputed", known)
        assert "Disputed for disease a;" in str(found.note)
    # The best supported one, not the first.
    weaker = replace(other, classification="Moderate")
    assert "cone-rod" in str(_rated("ABCA4", *named, gencc=[weaker, both[0]]).note)


def test_a_disease_clingen_supports_is_not_outweighed() -> None:
    found = _rated("ABCA4", RETINOPATHY, AMD2, CORD3)
    assert found == CurationMatch("Definitive", matched=True)


def test_a_form_of_a_disease_clingen_supports_too_still_lifts() -> None:
    """SHOC2: ClinGen rates Noonan syndrome badly and "Noonan syndrome-like disorder with
    loose anagen hair" Definitive; GenCC's form 1 of it holds the words of both."""
    noonan, form = "MONDO:0018997", "MONDO:0054637"
    hair = "Noonan syndrome-like disorder with loose anagen hair"
    rated = [
        _cur(noonan, "Disputed", "Noonan syndrome", "AD"),
        _cur("MONDO:0011899", "Definitive", hair, "AD"),
    ]
    known = [*rated, _cur(form, "Strong", f"{hair} 1", "AD")]
    named = _diseases(noonan, form)
    found = match_curation("SHOC2", named, {"SHOC2": rated}, "Definitive", known)
    assert found.classification == "Strong"
