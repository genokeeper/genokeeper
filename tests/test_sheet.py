"""The Doctor sheet, the tab that prints one page for a doctor. No genotype here is a
person's."""

from pathlib import Path
from typing import Any

import pytest
from fixtures.store_mini import Row, seed
from test_dashboard import GENE_CALL, NO_CACHE, OPEN_TOPIC, PGX_CLAIM, _rendered

from genokeeper.dashboard import payload
from genokeeper.store.db import connect

SHEET = ("tab-sheet", "", "click")


@pytest.fixture
def data(tmp_path: Path) -> dict[str, Any]:
    score = {"type": "pgs", "condition": "gout"}
    rows = [
        *(Row(f"clinvar:{i}", gene=f"G{i}", pos=i) for i in range(1, 8)),
        Row("clinvar:8", gene="WEAK", pos=8, validity="limited"),
        Row("clinvar:9", gene="CFTR", pos=9, topic="carrier"),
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
    text = " ".join(_rendered(data, tmp_path, "#tab=sheet")["sheet"]["text"].split())
    assert all(f"G{i}: Pathogenic" in text for i in range(1, 8))
    assert "CFTR: Pathogenic" in text and "NAT2: *1/*2" in text
    assert "Medicines: hydralazine" in text
    assert not any(name in text for name in ("WEAK", "APP", "Alzheimer", "gout"))
    # What was not read: a familiar test with the test that answers better, and CYP2D6.
    assert "Cystic fibrosis (CFTR): checked in part" in text and "a sweat test" in text
    assert "Fragile X syndrome (FMR1): not checked" in text
    assert "were not read: " in text and "CYP2D6" in text
    assert "Huntington" not in text and "dementia" in text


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
