"""The list of conditions the page will say were looked for (`resources/checks/`): the rule
`scripts/conditions.py` builds it by, on invented curations, and the packaged files. No
genotype here is a person's."""

import re
from collections.abc import Sequence

import conditions as c
import pytest

from genokeeper.config import load_grading
from genokeeper.genelists import LISTED, load_gene_lists

HEARING = "MONDO:0019497"


def _clingen(
    gene: str, mondo: str, word: str = "Definitive", panel: str = "X"
) -> c.Row:
    return {
        "GENE SYMBOL": gene,
        "DISEASE LABEL": f"disease {mondo}",
        "DISEASE ID (MONDO)": mondo,
        "CLASSIFICATION": word,
        "GCEP": panel,
    }


def _gencc(gene: str, mondo: str, submitter: str, word: str = "Strong") -> c.Row:
    return {
        "gene_symbol": gene,
        "disease_curie": mondo,
        "disease_title": f"disease {mondo}",
        "classification_title": word,
        "submitter_title": submitter,
    }


def _built(
    clingen: Sequence[c.Row], gencc: Sequence[c.Row], genes: set[str]
) -> dict[str, tuple[str, str]]:
    found = c.conditions(clingen, gencc, genes)
    return {m: (" ".join(sorted(x.genes)), x.source) for m, x in found.items()}


def test_clingens_definitive_and_strong_conditions_with_all_their_genes() -> None:
    clingen = [
        _clingen("A", "M:1"),
        _clingen("B", "M:1", "Strong"),
        _clingen("C", "M:1", "Moderate"),
        _clingen("A", "M:2", "Limited"),
        _clingen("D", "M:3"),
    ]
    # GenCC is not read for a gene with a ClinGen condition.
    gencc = [_gencc("A", "M:4", s) for s in ("one", "two")]
    assert _built(clingen, gencc, {"A"}) == {"M:1": ("A B", "ClinGen")}


@pytest.mark.parametrize(
    ("submissions", "kept"),
    [
        ([("one", "Strong"), ("two", "Definitive")], True),
        ([("one", "Strong"), ("one", "Definitive")], False),
        ([("one", "Strong"), ("two", "Moderate")], False),
        ([("one", "Strong"), ("two", "Strong"), ("three", "Disputed Evidence")], False),
        ([("one", "Strong"), ("two", "Strong"), ("three", "Refuted Evidence")], False),
    ],
)
def test_gencc_needs_two_submitters_and_no_dispute(
    submissions: list[tuple[str, str]], kept: bool
) -> None:
    gencc = [_gencc("A", "M:1", who, word) for who, word in submissions]
    assert _built([], gencc, {"A"}) == ({"M:1": ("A", "GenCC")} if kept else {})


def test_a_gencc_gene_that_joins_clingens_condition_is_said_to_come_from_both() -> None:
    clingen, gencc = [_clingen("A", "M:1")], [_gencc("B", "M:1", s) for s in "xy"]
    assert _built(clingen, gencc, {"A", "B"}) == {"M:1": ("A B", "ClinGen, GenCC")}


def test_a_label_over_a_whole_field_is_replaced_but_hearing_loss_stays() -> None:
    many = [f"G{n}" for n in range(26)]
    clingen = [_clingen(g, m) for g in many for m in ("M:wide", HEARING)]
    gencc = [_gencc("G0", "M:own", s) for s in ("one", "two")]
    assert set(_built(clingen, gencc, {"G0"})) == {HEARING}
    alone = [r for r in clingen if r["DISEASE ID (MONDO)"] == "M:wide"]
    assert _built(alone, gencc, {"G0"}) == {"M:own": ("G0", "GenCC")}


def test_a_fields_name_rated_for_one_gene_is_no_condition() -> None:
    """BR-249: "congenital myopathy: checked" on CACNA1S alone, one of its many genes."""
    field = "MONDO:0019952"
    gencc = [_gencc("CACNA1S", m, s) for m in (field, "M:own") for s in ("one", "two")]
    assert set(_built([], gencc, {"CACNA1S"})) == {"M:own"}
    rows = c.table(c.CONDITIONS, c.COLUMNS)
    assert not c.FIELDS & {r["mondo"] for r in rows}


def test_two_panels_genes_are_wanted_beside_the_lists() -> None:
    clingen = [
        _clingen("A", "M:1", panel="Hereditary Cancer Gene Curation Expert Panel"),
        _clingen("B", "M:2", panel="Monogenic Diabetes Gene Curation Expert Panel"),
        _clingen("C", "M:3", "Limited", "Hereditary Cancer Gene Curation Expert Panel"),
        _clingen("D", "M:4", panel="Retina Gene Curation Expert Panel"),
    ]
    assert c.panel_genes(clingen) == {"A", "B"}


def test_the_hand_written_columns_are_carried_and_a_new_condition_asks_for_them() -> (
    None
):
    found = c.conditions([_clingen("A", "M:1"), _clingen("A", "M:2")], [], {"A"})
    lines = c.lines(found, {"M:1": ("болезнь", "blood")})
    assert lines == ["?\tA\tM:2\tdisease M:2\t?\tClinGen", "blood\tA\tM:1\tdisease M:1\tболезнь\tClinGen"]  # fmt: skip


def test_the_packaged_list() -> None:
    rows = c.table(c.CONDITIONS, c.COLUMNS)
    assert len({r["mondo"] for r in rows}) == len(rows)
    assert [
        r["mondo"] for r in rows if not re.fullmatch(r"MONDO:\d{7}", r["mondo"])
    ] == []
    # A condition the generator found and nobody has named yet reads `?`.
    assert [r["mondo"] for r in rows if not re.search("[а-яё]", r["name_ru"])] == []
    assert {r["area"] for r in rows} == c.AREAS
    assert {r["source"] for r in rows} == {
        "ClinGen",
        "ClinGen, GenCC",
        "GenCC",
        "named",
    }
    order = [(r["area"], r["genes"], r["name"].lower()) for r in rows]
    assert order == sorted(order)


def test_every_wanted_gene_has_a_condition() -> None:
    held = {g for r in c.table(c.CONDITIONS, c.COLUMNS) for g in r["genes"].split()}
    lists = load_gene_lists()
    wanted = {g for name in LISTED for g in lists[name].genes}
    wanted |= set(load_grading().repeats.loci) | c.familiar_genes()
    wanted |= {g for x in c.table(c.GENES, c.GENE_COLUMNS) for g in x["genes"].split()}
    assert wanted - held == set()


def test_each_added_gene_has_its_reason_and_each_familiar_test_its_better_one() -> None:
    added = c.table(c.GENES, c.GENE_COLUMNS)
    assert all(x["reason"] and bool(x["mondo"]) == bool(x["name"]) for x in added)
    genes = [g for x in added if not x["mondo"] for g in x["genes"].split()]
    assert len(genes) == len(set(genes)) and not set(genes) & c.familiar_genes()
    checks = c.table(c.CHECKS, c.CHECK_COLUMNS)
    assert len(checks) == 24
    assert all(x[k] for x in checks for k in c.CHECK_COLUMNS)
