"""What the section "Weak or unchecked" may say (`genokeeper.weak`), from invented statements."""

from typing import Any

import pytest

from genokeeper.dashboard import messages
from genokeeper.lang import LANGUAGES
from genokeeper.weak import BLOOD, REPEATS, weak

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
    return {"id": "pgsc_calc:research:PGS2", "kind": kind, "gene": None, "claim": claim,
            "sources": [{"source": "pgsc_calc_research"}], "effect": {"score": SCORE}}  # fmt: skip


@pytest.mark.parametrize(
    ("row", "said"),
    [
        (_research(), {"score": SCORE, "part": None, "marks": [], "why": "one cohort"}),
        (_low("score overlap 0.71, below 0.75", {**SCORE, "match_rate": 0.71}), {"part": 0.71}),
        (_repeat("ZFHX3", 20, 20), {"marks": ["repeat_same_length"]}),
        (_repeat("ZFHX3", 20, 21), {"marks": ["repeat_unproven"]}),
        (_repeat("TBP", 37, 36), {"marks": ["repeat_few_reads"]}),
        (_repeat("ATXN2", 22, 22), {"marks": ["repeat_off_by_3"],
                                    "sizes": [{"repeats": 22, "ci": [22, 23]}] * 2}),
        (_blood("XG"), {"marks": ["blood"], "test": "the exact test"}),
        (_blood("ABO", "unassessed"), {"marks": ["blood", "blood_partly"]}),
        (_held("paralogs:AMY1", {"type": "paralog_copy_number"}, {"P": {"copies": 6}}), {"copies": [6]}),
        (_insertion(scramble="Alu Plus 5"), {"family": "Alu", "marks": ["insertion"]}),
        (_mito(0.60), {"level": 0.60, "marks": ["mito"]}),
    ],
)  # fmt: skip
def test_a_shown_value_has_its_mark_and_no_verdict(row: dict[str, Any], said: dict[str, Any]) -> None:  # fmt: skip
    [line] = weak([row])
    assert {k: line[k] for k in said} == said
    assert line["marks"] or line["part"] or line["why"]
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


def test_each_line_has_its_words() -> None:
    """Every mark and group a line can carry is in the catalog, in each language."""
    rows = [_repeat("ZFHX3", 1, 1), *(_repeat(g, 1, 2) for g in REPEATS), _research(),
            *(_blood(s, "unassessed") for s in BLOOD), _mito(0.9), _insertion(scramble="L1 Plus 5"),
            _held("paralogs:AMY1", {"type": "paralog_copy_number"}, {"P": {"copies": 6}})]  # fmt: skip
    lines = weak(rows)
    assert len(lines) == len(rows)
    for lang in LANGUAGES:
        said = messages(lang)
        assert {m for x in lines for m in x["marks"]} == set(said["weak_marks"])
        assert {x["group"] for x in lines} == set(said["weak_groups"])
