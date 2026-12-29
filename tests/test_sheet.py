"""The Doctor sheet, the tab that prints one page for a doctor. No genotype here is a
person's."""

import re
from importlib.resources import files
from pathlib import Path
from typing import Any
from urllib.parse import quote

import pytest
from fixtures.store_mini import Row, seed
from test_dashboard import GENE_CALL, NO_CACHE, OPEN_TOPIC, PGX_CLAIM, _rendered

from genokeeper.dashboard import messages, payload
from genokeeper.store.db import connect

SHEET = ("tab-sheet", "", "click")


def _text(data: dict[str, Any], tmp_path: Path) -> str:
    return " ".join(_rendered(data, tmp_path, "#tab=sheet")["sheet"]["text"].split())


@pytest.fixture
def data(tmp_path: Path) -> dict[str, Any]:
    score = {"type": "pgs", "condition": "gout"}
    rows = [
        *(Row(f"clinvar:{i}", gene=f"G{i}", pos=i) for i in range(1, 8)),
        Row("clinvar:8", gene="WEAK", pos=8, validity="limited"),
        Row("clinvar:9", gene="CFTR", pos=9, topic="carrier"),
        Row("clinvar:11", gene="LOWQ", pos=11, level="low"),
        Row("clinvar:10", gene="APP", pos=10, condition="Alzheimer_disease"),
        Row("pharmcat:NAT2", gene="NAT2", level=None, topic="drugs", claim=PGX_CLAIM, gene_call=GENE_CALL),
        Row("pgsc_calc:PGS1", gene=None, level=None, topic="risks", claim=score,
            effect={"score": {"decile": 10, "percentile": None}}),
    ]  # fmt: skip
    con = connect(tmp_path / "sheet.duckdb")
    seed(con, rows)
    return payload(con, None, NO_CACHE)


def test_the_sheet_holds_every_result_for_a_doctor_and_no_other(
    data: dict[str, Any], tmp_path: Path
) -> None:
    text = _text(data, tmp_path)
    assert all(
        f"G{i}: Hereditary breast ovarian cancer One copy. One changed copy of this"
        in text
        for i in range(1, 8)
    )
    assert (
        "ClinVar: Pathogenic (2★) · GRCh38 chr17:1:C:T · Strength of evidence: strong"
        in text
    )
    assert "Chance that this reading is wrong: under 0.1%" in text
    assert "One copy. For the recessive disease of this gene, a carrier" in text
    assert "NAT2: *1/*2" in text and "Medicines: hydralazine" in text
    assert not any(
        name in text for name in ("WEAK", "LOWQ", "APP:", "Alzheimer", "gout")
    )
    assert "Huntington" not in text


def test_what_was_not_read_stands_by_its_kind(
    data: dict[str, Any], tmp_path: Path
) -> None:
    """What was not checked at all, then what was read in part, then what was checked; a
    reason that holds for every line of a part once; the drug genes under the medicines."""
    states: dict[str, tuple[str, dict[str, list[str]]]] = {
        "CFTR": ("partly", {"no_screen": ["CFTR"]}),
        "F8": ("partly", {"mechanism": ["F8"], "no_screen": ["F9"]}),
        "DMD": ("not_checked", {"mechanism": ["DMD"]}),
        "FMR1": ("not_checked", {"mechanism": ["FMR1"]}),
        "HFE": ("checked", {}),
    }
    familiar = [c for c in data["checks"]["familiar"] if c["genes"][0] in states]
    data["checks"]["familiar"] = familiar
    for check in familiar:
        check["state"], check["reasons"] = states[check["genes"][0]]
    text = _text(data, tmp_path)
    parts = ("bear on medicines", "Genes and alleles not read: ", "bear on family planning",
             "not checked at all", "Fragile X syndrome (FMR1). More exact: ",
             "checked in part", "Cystic fibrosis (CFTR)", "ask about: checked Haemochromatosis (HFE)", "Left out")  # fmt: skip
    places = [text.index(part) for part in parts]
    assert places == sorted(places)
    assert "a sweat test" in text and "CYP2D6" in text[: places[2]]
    for reason in (
        "the commonest cause was not looked at",
        "this run did not look for",
    ):
        assert f"For every line here: {reason}" in text
    assert text.count("this run did not look for") == 1
    # A reason of some genes only names them.
    assert "F8: the commonest cause was not looked at" in text


def test_the_medicines_stand_by_their_own_state(
    data: dict[str, Any], tmp_path: Path
) -> None:
    """A gene that was not read is named as a gene; one read answers by the medicine, since
    its result can matter for one and change nothing for another."""

    def told(state: str, gene: str, sid: str | None = None, line: str = "read") -> str:
        lines = [{"gene": gene, "id": sid, "state": line, "alleles": None}]
        data["medicines"] = [{"name": "codeine", "state": state, "guidelines": [], "genes": lines}]  # fmt: skip
        return _text(data, tmp_path)

    assert "has an unknown effect: HLA-B*15:11" in told("partly", "HLA-B*15:11", line="partly")  # fmt: skip
    # A result below the usual thresholds is not printed, so its medicine is named.
    for state in ("matters", "note"):
        assert "that is not printed here: codeine" in told(state, "HLA-C", "hla:1")
    printed = told("matters", "G1", "clinvar:1")
    assert "Medicines: codeine" in printed and "not printed here" not in printed
    # Printed for another medicine: this one is not among those it matters for.
    assert "Medicines: " not in told("no_change", "G1", "clinvar:1")
    assert "asks for no change at this result: codeine" in told("no_change", "CYP2C9")
    silent = told("no_recommendation", "CYP2C9")
    assert "The guideline gives no recommendation for this result: codeine" in silent
    assert "adds advice: codeine" in told("advice", "MT-RNR1")
    assert "guideline here covers: codeine" in told("no_guideline", "UGT1A1")


@pytest.mark.parametrize("lang", ["en", "ru"])
def test_ivacaftor_has_its_own_sentence(
    lang: str, data: dict[str, Any], tmp_path: Path
) -> None:
    """And is not among the medicines whose guideline adds advice."""
    lines = [{"gene": "CFTR", "id": None, "state": "read", "alleles": None}]
    data["medicines"] = [{"name": "ivacaftor", "state": "advice", "guidelines": [], "genes": lines}]  # fmt: skip
    own = messages("ru" if lang == "ru" else "en")
    text = _text({**data, "lang": lang}, tmp_path)
    assert own["medicine_notes"]["ivacaftor"] in text
    assert own["sheet_medicine_lists"]["advice"] not in text


def test_a_name_held_back_among_those_that_need_two_is_told_of(tmp_path: Path) -> None:
    """Then the sheet does not call the names it prints all the record has."""
    claim = {
        "type": "clinvar_germline",
        "classification": "Pathogenic",
        "condition": None,
        "two_copies_condition": "Saldino-Mainzer_dysplasia|Idiopathic_Parkinsonism",
    }
    con = connect(tmp_path / "two.duckdb")
    seed(con, [Row("clinvar:9", gene="IFT140", claim=claim)])
    data = payload(con, None, NO_CACHE)
    two = "only with two damaged copies: Saldino-Mainzer dysplasia"
    text, held = _text(data, tmp_path), messages("en")["held_back"]
    assert f"IFT140: {two} {held}" in text and "Parkinsonism" not in text
    shown = _rendered(data, tmp_path)["feed"]["text"]
    assert two in shown and held in shown and "Parkinsonism" not in shown
    opened = _rendered(data, tmp_path, "", [("feed/0", "", "click")])["feed"]["text"]
    only = "names only diseases that need two damaged copies: Saldino-Mainzer dysplasia"
    assert f"{only}, Idiopathic Parkinsonism" in opened


def test_the_medicines_name_no_more_than_was_read(
    data: dict[str, Any], tmp_path: Path
) -> None:
    """Under a printed result only the medicines it matters for; a gene once, as unread where
    it is unread for one medicine; and never a gene of the closed topic."""

    def medicine(name: str, state: str, line: str, gene: str, sid: str | None) -> dict[str, Any]:  # fmt: skip
        lines = [{"gene": gene, "id": sid, "state": line, "alleles": None}]
        return {"name": name, "state": state, "guidelines": [], "genes": lines}

    data["medicines"] = [
        medicine("codeine", "matters", "read", "G1", "clinvar:1"),
        medicine("tramadol", "advice", "read", "G1", "clinvar:1"),
        medicine("warfarin", "not_read", "not_read", "CYP4F2", None),
        medicine("phenytoin", "partly", "partly", "CYP4F2", None),
        medicine("aspirin", "partly", "partly", "NUDT15", None),
        medicine("levodopa", "not_read", "not_read", "SNCA", "x:closed"),
    ]
    data["closed"] = [*data["closed"], "x:closed"]
    text = _text(data, tmp_path)
    assert re.findall(r"Medicines: (\S+)", text) == ["codeine"]
    assert "Genes and alleles not read: CYP4F2 " in text
    assert "has an unknown effect: NUDT15 " in text and "SNCA" not in text


def test_what_is_left_out_is_named_by_kind_and_count(
    data: dict[str, Any], tmp_path: Path
) -> None:
    """Every kind but the closed topic, of which the page says only that it is never here."""
    data["screened"]["watch"] = [{"id": "x:1"}, {"id": "x:2"}]
    data["screened"]["normal"] = [{"id": "x:3"}]
    data["weak"] = [{"id": "x:4"}, {"id": "x:5"}]
    view = data["views"]["low|conflicting|"]
    view["hidden"] = {"research_association": 9, "unassessed:research_association": 2}
    view["unassessed"]["total"] = 6

    def left() -> str:
        return _text(data, tmp_path).split("Left out of this page")[1]

    kinds = ("read unreliably: 1", "conflicting evidence: 1", "without an answer: 6",
             "nobody could check: 2", "borderline length: 2", "without a finding: 1",
             "polygenic scores: 1", "research associations: 11")  # fmt: skip
    said = left()
    assert [k for k in kinds if k not in said] == []
    assert "dementia" in said and "of interest only" not in said
    # A closed line is in no count, and the page says no word of it.
    data["closed"] = [*data["closed"], "x:2", "x:3", "x:5", "clinvar:11"]
    view["closed"] = {"hidden": {"research_association": 4}, "unassessed": {"total": 5}}
    said = left()
    kinds = ("answer: 1", "check: 1", "length: 1", "associations: 7", "evidence: 1")
    assert [k for k in kinds if k not in said] == []
    assert "unreliably" not in said and "folds" not in said
    assert "dementia" in said


def test_a_printed_result_carries_the_cautions_stored_with_it(tmp_path: Path) -> None:
    con = connect(tmp_path / "cautions.duckdb")
    smn = {"type": "smn_copy_number"}
    rows = [
        Row("clinvar:1", gene="F8", chrom="chrX", reason="hemizygous (haploid locus)"),
        Row("clinvar:2", gene="LDLR", pos=2, reason="inheritance unknown",
            warnings=["few reads"], condition="F11-related_disorder|not_provided"),
        Row("smn:SMN1", gene="SMN1", level=None, claim=smn, reason="a false zero is possible",
            gene_call={**GENE_CALL, "warnings": ["one caller only", "a false zero is possible"]}),
    ]  # fmt: skip
    seed(con, rows)
    data = payload(con, None, NO_CACHE)
    text = _text(data, tmp_path)
    assert "It is the only copy: a man has one X" in text
    assert re.search(r"Note: hemizygous \(haploid locus\); .*chrX", text)
    assert "LDLR: ClinVar names no disease One copy. This program does not know" in text
    assert "Note: inheritance unknown; few reads" in text
    assert "Note: a false zero is possible; one caller only " in text
    # In Russian too, the terms the program has.
    text = _text({**data, "lang": "ru"}, tmp_path)
    assert (
        "Одна копия. Программа не знает" in text and "ClinVar: патогенный (2★)" in text
    )
    assert "Важно: тип наследования неизвестен; few reads" in text


def test_a_disease_reads_in_russian_where_the_program_has_its_name(
    tmp_path: Path,
) -> None:
    con = connect(tmp_path / "names.duckdb")
    told = "Factor_XI_deficiency|Plasma_factor_XI_deficiency|androgen_insensitivity_syndrome|Some_disease"
    seed(con, [Row("clinvar:1", gene="F11", condition=told)])
    text = _text({**payload(con, None, NO_CACHE), "lang": "ru"}, tmp_path)
    assert re.search(
        r"F11: дефицит фактора XI, [^,]*андроген[^,]*, Some disease ", text
    )


@pytest.mark.parametrize(("lang", "more"), [("en", "+2 more"), ("ru", "и ещё 1")])
def test_a_record_counts_the_rest_of_its_diseases_alike_in_the_list(
    lang: str, more: str, tmp_path: Path
) -> None:
    con = connect(tmp_path / "count.duckdb")
    told = "Factor_XI_deficiency|Plasma_factor_XI_deficiency|One_disease|Two_disease|Three_disease"
    seed(con, [Row("clinvar:1", gene="F11", condition=told)])
    data = {**payload(con, None, NO_CACHE), "lang": lang}
    assert f"disease {more}" in _text(data, tmp_path)
    page = _rendered(data, tmp_path)["feed"]["text"]
    assert f"disease {more}" in page
    # What the list shows, its search finds.
    found = _rendered(data, tmp_path, f"#q={quote('дефицит фактора')}")
    assert "F11" in found["feed"]["text"]


def test_no_search_and_no_path_reach_the_paper(
    data: dict[str, Any], tmp_path: Path
) -> None:
    """The address says the tab alone, however the reader came, and the page leaves the
    browser no margin to print it in; the search is back on the other tabs."""
    chosen = "#rel=0&ev=0&topic=risks&for=doctor&q=huntington"
    opened = _rendered(data, tmp_path, f"{chosen}&tab=sheet")
    assert opened["#history"]["urls"][-1] == "#tab=sheet"
    russian = [("lang-ru", "", "click")]
    clicked = _rendered(data, tmp_path, chosen, [SHEET, *russian])
    assert set(clicked["#history"]["urls"]) == {"#tab=sheet"}
    back = _rendered(data, tmp_path, chosen, [SHEET, ("tab-meds", "", "click")])
    assert back["#history"]["urls"][-1].endswith("&q=huntington")
    css = files("genokeeper").joinpath("resources", "dashboard", "dashboard.css")
    assert "@page { margin: 0; }" in css.read_text("utf-8")
    assert "Headers and footers" in opened["sheet-send"]["text"]


def test_the_sheet_is_the_same_whatever_the_reader_chose_or_opened(
    data: dict[str, Any], tmp_path: Path
) -> None:
    usual = _rendered(data, tmp_path, "#tab=sheet")["sheet"]["text"]
    for chosen in ("#rel=2&ev=3", "#rel=0&ev=0&q=G3", "#topic=drugs&for=doctor"):
        shown = _rendered(data, tmp_path, chosen, [*OPEN_TOPIC, SHEET])
        assert shown["sheet"]["text"] == usual, chosen
    assert shown["search"]["hidden"] and shown["groups"]["hidden"]


def test_an_empty_part_denies_no_closed_result(tmp_path: Path) -> None:
    con = connect(tmp_path / "closed.duckdb")
    seed(con, [Row("clinvar:1", gene="APP", condition="Alzheimer_disease")])
    shown = _rendered(payload(con, None, NO_CACHE), tmp_path, "#tab=sheet")
    text = shown["sheet"]["text"]
    assert text.count("no such result on this page") == 3
    assert "Nothing was found" not in text


def test_the_button_prints(data: dict[str, Any], tmp_path: Path) -> None:
    page = _rendered(data, tmp_path, "#tab=sheet", [("sheet-send/0", "", "click")])
    assert page["#prints"]["count"] == 1
    assert "Do not send the file" in page["sheet-send"]["text"]
