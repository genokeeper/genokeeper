"""What a run read of each listed disease (`genokeeper.checks`) and the tab that shows it. No
genotype here is a person's."""

from pathlib import Path
from typing import Any

import pytest
from fixtures.store_mini import RUN, Row, seed, seed_coverage
from test_dashboard import NO_CACHE, OPEN_TOPIC, _rendered

from genokeeper.checks import (
    REPEAT_CONDITIONS,
    Reason,
    Run,
    _table,
    _verdict,
    checks,
    gene_reasons,
    read_run,
)
from genokeeper.config import load_grading
from genokeeper.dashboard import messages, payload
from genokeeper.lang import LANGUAGES
from genokeeper.store.db import connect


def _run(**changed: Any) -> Run:
    """A run that read BRCA1 and BRCA2 whole."""
    whole = {
        "sites": {"BRCA1": (100, 95), "BRCA2": (100, 100)},
        "coverage": {"BRCA1": (True, None), "BRCA2": (True, None)},
        "assessed": set[tuple[str, str]](),
        "unstated": set[str](),
        "screened": True,
        "genes": frozenset({"BRCA1", "BRCA2", "CHEK2"}),
    }
    return Run(**{**whole, **changed})


@pytest.mark.parametrize(
    ("gene", "changed", "reasons"),
    [
        ("BRCA1", {}, []),
        ("BRCA1", {"sites": {"BRCA1": (100, 94)}}, ["sites"]),
        ("BRCA1", {"sites": {}}, ["sites"]),
        ("BRCA1", {"coverage": {"BRCA1": (False, None)}}, ["coverage"]),
        ("BRCA1", {"coverage": {}}, ["unmeasured"]),
        ("BRCA1", {"coverage": {}, "sites": {"BRCA1": (9, 0)}}, ["unread"]),
        ("BRCA1", {"screened": False}, ["no_screen"]),
        ("BRCA1", {"unstated": {"BRCA1"}}, ["part"]),
        # Outside the screen, and in it beside a near copy.
        ("F5", {"sites": {"F5": (9, 9)}, "coverage": {"F5": (True, None)}}, ["outside"]),
        ("CHEK2", {"sites": {"CHEK2": (9, 9)}, "coverage": {"CHEK2": (True, None)}}, ["missed"]),
        # The list is the run's own: without one nothing is said of the search.
        ("BRCA1", {"genes": frozenset({"BRCA2"})}, ["outside"]),
        ("BRCA1", {"genes": None}, ["unrecorded"]),
        ("CHEK2", {"genes": None, "sites": {"CHEK2": (9, 9)}, "coverage": {"CHEK2": (True, None)}}, ["unrecorded", "missed"]),
        ("BRCA1", {"genes": None, "screened": False}, ["no_screen"]),
        ("BRCA1", {"genes": frozenset({"BRCA2"}), "screened": False}, ["no_screen"]),
        # A lost exon of DMD is looked for where the run's list has it, and often missed.
        ("DMD", {"genes": frozenset({"DMD"}), "sites": {"DMD": (9, 9)}, "coverage": {"DMD": (True, None)}}, ["missed"]),
        ("DMD", {"genes": frozenset({"DMD"}), "screened": False}, ["mechanism"]),
        ("PHOX2B", {"sites": {"PHOX2B": (9, 9)}, "coverage": {"PHOX2B": (True, None)}}, ["mechanism"]),
        # A tool that states the gene answers for its coverage, one that did not does not.
        ("BRCA1", {"coverage": {"BRCA1": (False, "smn")}}, ["coverage"]),
        ("BRCA1", {"coverage": {"BRCA1": (False, "smn")}, "assessed": {("smn", "BRCA1")}}, []),
        # The commonest cause unread outweighs a gene read whole, until a tool states it.
        ("DMD", {"sites": {"DMD": (9, 9)}, "coverage": {"DMD": (True, None)}}, ["mechanism"]),
        ("DMD", {"sites": {"DMD": (9, 9)}, "coverage": {"DMD": (True, None)}, "assessed": {("paralogs", "DMD")}, "genes": frozenset({"DMD"})}, []),
        ("FXN", {"assessed": {("paralogs", "FXN")}}, ["mechanism"]),
        ("FXN", {"assessed": {("expansionhunter", "FXN")}}, ["unread"]),
    ],
)  # fmt: skip
def test_what_a_run_did_not_read_of_a_gene(
    gene: str, changed: dict[str, Any], reasons: list[str]
) -> None:
    assert gene_reasons(gene, _run(**changed)) == reasons


@pytest.mark.parametrize(
    ("genes", "repeat", "state", "reasons"),
    [
        (["BRCA1", "BRCA2"], False, "checked", {}),
        (["BRCA1", "F8"], False, "partly", {"mechanism": ["F8"]}),
        (["HBA1", "F8"], False, "not_checked", {"mechanism": ["HBA1", "F8"]}),
        (["F8", "PALB2"], False, "not_checked", {"mechanism": ["F8"], "unread": ["PALB2"]}),
        # A repeat's length is all of the disease, however well the gene was read.
        (["BRCA1"], True, "not_checked", {"mechanism": ["BRCA1"]}),
        (["HTT"], True, "checked", {}),
    ],
)  # fmt: skip
def test_a_line_is_checked_only_when_every_gene_was_read(
    genes: list[str], repeat: bool, state: str, reasons: dict[Reason, list[str]]
) -> None:
    run = _run(assessed={("expansionhunter", "HTT")})
    found = _verdict(genes, run, repeat=repeat)
    assert found == {"state": state, "reasons": reasons}


def _store(tmp_path: Path) -> Any:
    con = connect(tmp_path / "checks.duckdb")
    rows = [
        Row("clinvar:1", "non_finding", dosage="0", pos=1),
        Row("clinvar:2", "unassessed", dosage="unknown", pos=2, warnings=["genotype unknown: no call"]),
        Row("clinvar:3", "unassessed", call=False, pos=3),
        Row("clinvar:4", "finding", pos=4),
        # Not of ClinVar's disease-causing class, so no known site.
        Row("clinvar:5", "non_finding", dosage="0", pos=5, classification="Uncertain_significance"),
        Row("paralogs:PMS2", "unassessed", "PMS2", None, claim={"type": "x"}),
        Row("expansionhunter:AR", "non_finding", "AR", None, claim={"type": "x"}),
        Row("expansionhunter:HTT", "unassessed", "HTT", None, claim={"type": "x"}),
        *(Row(f"{s}:screen", "non_finding", None, None, claim={"type": "x"}) for s in ("deletions", "cnv", "insertions")),
    ]  # fmt: skip
    seed(con, rows)
    con.execute("UPDATE statement SET source = split_part(statement_id, ':', 1)")
    con.execute("""UPDATE run SET inputs = '{"screened_genes": ["AR", "BRCA1"]}'""")
    seed_coverage(con, "BRCA1", 0.99)
    seed_coverage(con, "AR", 0.5, owner="expansionhunter")
    return con


def test_a_runs_known_sites_coverage_and_own_tools(tmp_path: Path) -> None:
    con = _store(tmp_path)
    assert read_run(con, RUN) == Run(
        sites={"BRCA1": (4, 2)},
        coverage={"BRCA1": (True, None), "AR": (False, "expansionhunter")},
        assessed={("expansionhunter", "AR")},
        unstated={"PMS2"},
        screened=True,
        genes=frozenset({"AR", "BRCA1"}),
    )
    con.execute("UPDATE call SET level = 'low' WHERE vid LIKE '%:1:%'")
    assert read_run(con, RUN).sites == {"BRCA1": (4, 1)}
    con.execute("UPDATE run SET inputs = '{}'")
    assert read_run(con, RUN).genes is None
    con.execute("DELETE FROM statement WHERE source = 'cnv'")
    assert not read_run(con, RUN).screened


def test_the_repeat_and_the_genes_other_condition_have_lines_of_their_own(
    tmp_path: Path,
) -> None:
    lines = checks(_store(tmp_path), RUN)["conditions"]
    own = {x["names"]["en"][0]: x["state"] for x in lines if x["genes"] == ["AR"]}
    assert own == {
        "Kennedy disease": "checked",
        "androgen insensitivity syndrome": "partly",
    }
    (repeats_gene,) = [x for x in lines if x["names"]["en"][0].startswith("androgen")]
    assert "coverage" in repeats_gene["reasons"]
    named = [x["names"]["en"] for x in lines if x["genes"] == ["SMN1"]]
    assert len(named) == 1 and len(named[0]) == 4


def test_every_repeat_locus_is_a_condition_or_named_here_as_another() -> None:
    """AFF2, FMR1, TCF4 and RFC1 have no line of a repeat alone; FMR1's main mechanism and
    FXN's are the repeat's (`gene_reasons`)."""
    listed = {(r["genes"], r["mondo"]) for r in _table("conditions.tsv")}
    assert set(REPEAT_CONDITIONS.items()) <= listed
    others = set(load_grading().repeats.loci) - REPEAT_CONDITIONS.keys()
    assert others == {"AFF2", "FMR1", "FXN", "TCF4"}


def test_the_tab_answers_by_name_or_gene_and_never_clears_a_reader(
    tmp_path: Path,
) -> None:
    con = _store(tmp_path)
    data = payload(con, None, NO_CACHE)

    def page(query: str, *actions: tuple[str, str, str]) -> dict[str, dict[str, Any]]:
        return _rendered(data, tmp_path, f"#tab=checks&q={query}", list(actions))

    for query in ("pku", "aspirin"):
        shown = page(query)
        assert "says nothing about it" in shown["checks-none"]["text"]
        assert shown["checks-familiar"]["text"] == shown["checks-areas"]["text"] == ""
    shown = page("brca1")
    assert "Breast and ovarian cancer" in shown["checks-familiar"]["text"]
    said = shown["checks-familiar"]["text"].replace("\n", " ")
    assert "checked in part" in said and "BRCA1: too few of the known" in said
    assert "Limit" in said and "MLPA" in said and "BRCA1: 1 result" in said
    russian = page("Кеннеди", ("lang-ru", "", "click"))["checks-areas"]["text"]
    assert "болезнь Кеннеди" in russian and "проверено" in russian
    chips = [b["text"] for b in page("")["checks-chips"]["buttons"]]
    counts = [int(chip.rsplit(": ", 1)[1]) for chip in chips]
    assert counts[0] == sum(counts[1:]) > 400
    only = page("", ("checks-chips/1", "", "click"))
    assert "Kennedy" in only["checks-areas"]["text"]
    assert "androgen" not in only["checks-areas"]["text"]
    assert only["checks-familiar"]["text"] == ""


def test_a_result_opens_in_the_results_tab(tmp_path: Path) -> None:
    data = payload(_store(tmp_path), None, NO_CACHE)
    click = [("checks-familiar/0", "", "click")]
    shown = _rendered(data, tmp_path, "#tab=checks&q=breast&rel=2", click)
    assert not shown["feed-view"]["hidden"] and "BRCA1" in shown["feed"]["text"]
    assert shown["#history"]["urls"][-1] == "#tab=feed&q=BRCA1"


def test_a_weaker_result_is_counted_beside_the_line(tmp_path: Path) -> None:
    """A variant below the default thresholds is no silence: its button opens it."""
    con = _store(tmp_path)
    seed(con, [Row("clinvar:8", gene="BRCA1", pos=8, level="low")])
    data = payload(con, None, NO_CACHE)
    said = _rendered(data, tmp_path, "#tab=checks&q=breast")["checks-familiar"]["text"]
    assert "BRCA1: 1 result" in said and "BRCA1: 1 weaker or doubtful record" in said
    click = [("checks-familiar/1", "", "click")]
    shown = _rendered(data, tmp_path, "#tab=checks&q=breast", click)
    assert shown["#history"]["urls"][-1] == "#tab=feed&rel=0&ev=0&q=BRCA1"


def test_the_closed_topics_diseases_are_not_in_the_tab(tmp_path: Path) -> None:
    """Whatever the run read of them; one line, the same for everybody, says so."""
    con = _store(tmp_path)
    late = Row(
        "clinvar:9", gene="GBA1", pos=9, condition="Parkinson_disease,_late-onset"
    )
    seed(con, [late])
    data = payload(con, None, NO_CACHE)
    assert (
        "GBA1: 1 result"
        not in _rendered(data, tmp_path, "#tab=checks&q=gaucher")["checks-familiar"][
            "text"
        ]
    )
    tab = "#tab=checks&q=huntington"
    shown = _rendered(data, tmp_path, tab)
    assert "Huntington" not in shown["checks-areas"]["text"]
    assert "not in the list" not in shown["checks-unseen"]["text"]
    assert "closed topic" in shown["checks-unseen"]["text"]
    to_checks = [*OPEN_TOPIC, ("tab-checks", "", "click")]
    opened = _rendered(data, tmp_path, "#q=huntington", to_checks)
    assert "Huntington disease" in opened["checks-familiar"]["text"]
    assert "Huntington disease" in opened["checks-areas"]["text"]
    opened = _rendered(data, tmp_path, "#q=gaucher", to_checks)
    assert "GBA1: 1 result" in opened["checks-familiar"]["text"]


def test_every_state_reason_and_area_has_its_words() -> None:
    areas = {r["area"] for r in _table("conditions.tsv")}
    for lang in LANGUAGES:
        texts = messages(lang)
        assert set(texts["check_areas"]) == areas
        assert set(texts["check_reasons"]) == set(Reason)
