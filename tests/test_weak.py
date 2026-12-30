"""What the section "Weak or unchecked" may say (`genokeeper.weak`), from invented statements."""

from typing import Any

import pytest

from genokeeper.dashboard import messages, names
from genokeeper.evidence.clinvar import (
    NO_CONCLUSION,
    UNREVIEWED_DISEASE,
    UNREVIEWED_DRUG,
)
from genokeeper.lang import LANGUAGES
from genokeeper.prs.scores import load_research_scores, load_scores
from genokeeper.weak import REPEATS, TESTS, _reasons, weak

NOT_COVERED = "not covered: false call in calibration"
SCORE = {"decile": 3, "percentile": 22.0, "match_rate": 0.99}


def _held(sid: str, claim: dict[str, Any], value: Any, reason: str = NOT_COVERED, would_be: str = "finding", gene: str | None = None) -> dict[str, Any]:  # fmt: skip
    entry = {"reliability": "low", "reason": reason, "value": value, "would_be": would_be,
             "significance": "normal: a verdict", "confirm": "needs confirmation by the exact test"}  # fmt: skip
    source = sid.split(":")[0]
    return {"id": sid, "kind": "unassessed", "gene": gene, "effect": None,
            "sources": [{"source": source}], "claim": {**claim, "withheld": [entry]}}  # fmt: skip


def _repeat(gene: str, *sizes: int, reason: str = NOT_COVERED) -> dict[str, Any]:
    alleles = [{"repeats": n, "ci": [n, n + 1], "spanning": 9} for n in sizes]
    value = {"alleles": alleles, "range": {"estimate": "normal"}}
    claim = {"type": "repeat_expansion"}
    return _held(f"expansionhunter:{gene}", claim, value, reason, gene=gene)


def _blood(system: str, would_be: str = "finding") -> dict[str, Any]:
    value = {"genotype": "A/B", "phenotype": "AB"}
    claim = {"type": "blood_group", "system": system}
    return _held(f"bloodgroup:{system}", claim, value, would_be=would_be)


def _mito(level: float, reason: str = NOT_COVERED) -> dict[str, Any]:
    claim = {"type": "mitomap", "allele": "A3243G"}
    return _held("mitomap:3243A>G", claim, {"level": level}, reason)


def _insertion(**callers: str) -> dict[str, Any]:
    reason = "not calibrated: no mei calls measured"
    claim = {"type": "insertion"}
    return _held("insertions:ARSA:1", claim, {"callers": callers}, reason, gene="ARSA")


def _low(reason: str, score: dict[str, Any], kind: str = "pgs") -> dict[str, Any]:
    claim = {"type": kind, "condition": "gout", "trait_efo": "E"}
    return _held("pgsc_calc:PGS1", claim, score, reason)


def _research(kind: str = "finding") -> dict[str, Any]:
    claim = {"type": "pgs_research", "condition": "urate", "trait_efo": "EFO_0004531", "why": "one cohort"}  # fmt: skip
    return {"id": "pgsc_calc:research:PGS002231", "kind": kind, "gene": None, "claim": claim,
            "sources": [{"source": "pgsc_calc_research"}], "effect": {"score": SCORE}}  # fmt: skip


@pytest.mark.parametrize(
    ("row", "said"),
    [
        (_research(), {"score": SCORE, "part": None, "group": "same_study", "why": "one cohort"}),
        (_low("score overlap 0.71, below 0.75", {**SCORE, "match_rate": 0.71}), {"group": "score_part", "part": 0.71}),
        (_repeat("ZFHX3", 20, 20), {"group": "repeat_same_length"}),
        (_repeat("ZFHX3", 20, 21), {"group": "repeat_unproven"}),
        (_repeat("TBP", 37, 36), {"group": "repeat_few_reads"}),
        (_repeat("ATXN2", 22, 22), {"group": "repeat_off_by_3",
                                    "sizes": [{"repeats": 22, "ci": [22, 23]}] * 2}),
        (_blood("XG"), {"group": "blood", "partly": False, "test": "the exact test"}),
        (_blood("ABO", "unassessed"), {"group": "blood", "partly": True}),
        (_held("paralogs:AMY1", {"type": "paralog_copy_number"}, {"P": {"copies": 6}}), {"group": "amy1", "copies": [6]}),
        (_insertion(scramble="Alu Plus 5"), {"family": "Alu", "group": "insertion"}),
        (_mito(0.60), {"level": 0.60, "group": "mito"}),
    ],
)  # fmt: skip
def test_a_shown_value_has_its_mark_and_no_verdict(row: dict[str, Any], said: dict[str, Any]) -> None:  # fmt: skip
    [line] = weak([row])
    assert {k: line[k] for k in said} == said
    assert "normal" not in str(line)


@pytest.mark.parametrize(
    "row",
    [
        _research("unassessed"),  # a score for the other sex
        _low("not applicable: a score for men", SCORE),
        _low("score overlap 0.10, below 0.75", {"decile": None, "percentile": None, "match_rate": 0.1}),
        *(_repeat(gene, 24, 24) for gene in ("FMR1", "AFF2", "RFC1", "HTT")),
        _repeat("ZFHX3", 20, 20, reason="another reason"),
        _held("deletions:LDLR:1", {"type": "deletion"}, {"callers": {"delly": "x"}}, "not graded: a deletion this long would halve the read depth"),
        _insertion(scramble="Alu Plus 5", dysgu="x"),
        _mito(0.59),
        _mito(0.80, "haplocheck: contaminated"),
        _blood("RHD"),
        _held("paralogs:SMN1", {"type": "paralog_copy_number"}, {"P": {"copies": 1}}),
        _held("pharmcat:UGT1A1", {"type": "pharmcat_gene"}, {"diplotype": "*1/*28"}, gene="UGT1A1"),
        _held("hla:table", {"type": "hla_table"}, {"HLA-A": "x"}),
        {**_blood("XG"), "kind": "finding"},
        {**_blood("XG"), "claim": None},
    ],
)  # fmt: skip
def test_anything_not_listed_stays_hidden(row: dict[str, Any]) -> None:
    assert weak([row]) == []


def _clinvar(reason: str | None, condition: str, level: str, kind: str = "unassessed") -> dict[str, Any]:  # fmt: skip
    claim = {"type": "clinvar_germline", "condition": condition}
    return {"id": "clinvar:1", "kind": kind, "gene": "GENE1", "claim": claim, "effect": None,
            "marker": {"rsid": "rs1", "grch38": "GRCh38:chr1:5:A:G"}, "sources": [{"source": "clinvar"}],
            "validity": {"reason": reason, "source_level": level}}  # fmt: skip


def test_clinvars_unreviewed_classes_have_their_line() -> None:
    """BR-217: a medicine's record without a star, and a disease's class of few; one beside
    ClinPGx's annotations, or a reviewed one, has a row of its own and no line here."""
    drug = _clinvar(UNREVIEWED_DRUG, "Tramadol_response_-_Efficacy|tramadol_response|not_provided", "drug_response (0★)")  # fmt: skip
    gilbert = _clinvar(f"{UNREVIEWED_DISEASE}; no assertion criteria", "Gilbert_syndrome", "Pathogenic (0★)")  # fmt: skip
    assert weak([drug]) == [{"id": "clinvar:1", "group": "drug_unreviewed", "name": "GENE1 rs1", "drugs": ["tramadol"]}]  # fmt: skip
    [line] = weak([gilbert])
    assert line["class"] == {"condition": "Gilbert_syndrome", "level": "Pathogenic (0★)"}  # fmt: skip
    assert (line["group"], line["test"]) == ("disease_unreviewed", TESTS["Gilbert_syndrome"])  # fmt: skip
    for reason, kind in ((f"{NO_CONCLUSION}1 (level 3: x)", "unassessed"), (UNREVIEWED_DRUG, "finding"), (None, "unassessed")):  # fmt: skip
        assert weak([_clinvar(reason, "x_response", "drug_response (0★)", kind)]) == []  # fmt: skip


def test_every_research_score_says_why_it_is_weak() -> None:
    """Each has its one reason, and every reason a line can carry is a heading in each
    language; a score this version no longer lists reads as not chosen."""
    listed = {s.pgs_id for s in load_research_scores() if not s.lab_test}
    assert set(_reasons()) == listed
    reasons = {*_reasons().values(), "not_chosen", "score_part", "lab_test"}
    reasons |= {
        *REPEATS.values(),
        "blood",
        "amy1",
        "insertion",
        "mito",
        "repeat_same_length",
        "drug_unreviewed",
        "disease_unreviewed",
        "disputed",
    }
    for lang in LANGUAGES:
        assert set(messages(lang)["weak_groups"]) == reasons
    gone = {**_research(), "id": "pgsc_calc:research:PGS9"}
    assert [x["group"] for x in weak([gone])] == ["not_chosen"]


def test_a_score_for_a_blood_test_says_so_in_an_older_run_too() -> None:
    """Chosen and read in part or research: by the list, since an older claim has no mark."""
    urate = {**_research(), "id": "pgsc_calc:research:PGS004161"}
    ldl = {**_low("score overlap 71%", SCORE), "id": "pgsc_calc:PGS003978"}
    assert [x["group"] for x in weak([urate, ldl])] == ["lab_test"] * 2


def test_every_score_has_its_russian_name() -> None:
    conditions = {s.condition for s in (*load_scores(), *load_research_scores())}
    assert {c for c in conditions if c.lower() not in names()["ru"]} == set()
