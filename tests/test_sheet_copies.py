"""What one copy of a disease-causing change is headed with, and the lines under it: in the
feed and on the Doctor sheet they say the same, and neither says what the record does not.
The records are ClinVar's of 2026-12-08, graded at one invented copy; nobody's genotype."""

import csv
import re
from pathlib import Path
from typing import Any

import pytest
from fixtures.store_mini import Row, seed
from test_dashboard import NO_CACHE, OPEN_TOPIC, _rendered

from genokeeper.dashboard import messages, payload
from genokeeper.labels import diseases, named_conditions, on_topic
from genokeeper.store.db import connect

RECORDS = Path(__file__).parent / "fixtures" / "one_copy_records.tsv"


def _records() -> list[dict[str, str]]:
    with RECORDS.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def one_copy_page(records: list[dict[str, str]], path: Path) -> dict[str, Any]:
    """The page of `records`, each finding under its own id for a gene, `RECORD<variation id>`."""
    rows = [
        Row(
            f"clinvar:{r['variation_id']}",
            gene=r["gene"],
            pos=n,
            topic=r["topic"],
            reason=r["reason"] or None,
            claim={
                "type": "clinvar_germline",
                "classification": r["classification"],
                "condition": r["condition"] or None,
                **({"two_copies_condition": r["two_copies_condition"]} if r["two_copies_condition"] else {}),
            },
        )
        for n, r in enumerate(records, 1)
    ]  # fmt: skip
    con = connect(path / "one.duckdb")
    seed(con, rows)
    data = payload(con, None, NO_CACHE)
    for sid, item in data["items"].items():
        item["gene"] = f"RECORD{sid.removeprefix('clinvar:')}"
    return data


def _parts(text: str) -> dict[str, str]:
    """Each finding's own text by its id; a sheet's last one ends before the next part."""
    found = re.split(r"\bRECORD(\d+)\b", " ".join(text.split()))
    return dict(zip(found[1::2], found[2::2], strict=True))


def sheet_names(data: dict[str, Any]) -> dict[str, str]:
    """A disease's name on the sheet by its name in lower case, where the page has its own."""
    lang = data["lang"]
    lists = [*data["checks"]["conditions"], *data["checks"]["familiar"]]
    pairs = [zip(x["names"]["en"], x["names"][lang], strict=True) for x in lists]
    own = {en.lower(): name for pair in pairs for en, name in pair}
    return data["names"].get(lang, {}) | own


def contradictions(
    record: dict[str, str],
    feed: str,
    sheet: str,
    own: dict[str, Any],
    names: dict[str, str],
) -> list[str]:
    """What the two texts of one record say against it, against each other or in themselves."""
    claim = {k: record[k] or None for k in ("condition", "two_copies_condition")}
    one = [" ".join(name.split()) for name in diseases(claim)]
    two = diseases({"condition": claim["two_copies_condition"]})
    shown = [name for name in one if not on_topic(name)]
    apart = [name for name in two if not on_topic(name)]
    held = not shown and (len(shown), len(apart)) != (len(one), len(two))
    only = own["two_copies_only"].split("{")[0]
    said = own["two_copies"].split("{")[0]
    wrong: list[str] = []

    def rule(name: str, holds: bool) -> None:
        if not holds:
            wrong.append(f"{record['variation_id']}: {name}")

    for where, text in (("feed", feed), ("sheet", sheet)):
        at = names if where == "sheet" else {}
        rule(f"{where}: all names need two", (only in text) == bool(apart and not one and not held))  # fmt: skip
        rule(f"{where}: names apart", bool(apart) == (only in text or said in text))
        rule(
            f"{where}: every name that needs two",
            all(at.get(name.lower(), name) in text for name in apart),
        )
        rule(f"{where}: what one copy can cause", all(at.get(name.lower(), name) in text for name in shown[:3]))  # fmt: skip
        rule(f"{where}: a closed name", not on_topic(text))
    rule("feed: more is held back", (own["held_back"] in feed) == (len(shown) + len(apart) != len(one) + len(two)))  # fmt: skip
    rule("sheet: more is held back", (own["held_back"] in sheet) == held)
    rule("sheet: no disease", (own["sheet_no_disease"] in sheet) == (not one and not two))  # fmt: skip
    means = own["sheet_means"]
    told = [key for key, line in means.items() if line in sheet]
    # One line on the copies, and it speaks of the gene, not of the disease in the title.
    expected = ("carrier", "carrier_or_ill") if record["topic"] == "carrier" else ("one_enough", "unknown")  # fmt: skip
    rule(f"sheet: means {told}", len(told) == 1 and told[0] in expected)
    # What the sources say of one copy is said; the name of a closed disease alone is not.
    known = [n for n in record["dominant"].split("|") if n and not on_topic(n)]
    rule("sheet: one copy is known", not known or "unknown" not in told)
    return wrong


@pytest.mark.parametrize("lang", ["en", "ru"])
def test_the_title_and_the_lines_under_it_agree_with_the_record(
    lang: str, tmp_path: Path
) -> None:
    records = _records()
    data = {**one_copy_page(records, tmp_path), "lang": lang}
    own = messages("ru" if lang == "ru" else "en")
    page = _rendered(data, tmp_path)["feed"]["text"]
    # What was opened before changes nothing on paper.
    opened = _rendered(data, tmp_path, "", [*OPEN_TOPIC, ("tab-sheet", "", "click")])
    paper = opened["sheet"]["text"].replace(own["sheet_closed"], "")
    feed, sheet = _parts(page), _parts(paper)
    assert [w for r in records for w in contradictions(r, feed[r["variation_id"]], sheet[r["variation_id"]], own, sheet_names(data))] == []  # fmt: skip
    only = own["two_copies_only"].split("{")[0]
    printed = {r["variation_id"]: only in sheet[r["variation_id"]] for r in records}
    assert printed == {r["variation_id"]: r["kind"] == "two_only" for r in records}


def test_the_lines_on_the_copies_speak_of_the_gene() -> None:
    """A title may name a disease of two copies, or none, so no line says "this disease"."""
    for lang, gene, this in (("en", "this gene", "this disease"), ("ru", "этого гена", "этой болезни")):  # fmt: skip
        means = messages("ru" if lang == "ru" else "en")["sheet_means"]
        assert not [k for k, line in means.items() if this in line]
        for key in ("one_enough", "carrier", "carrier_or_ill"):
            assert gene in means[key], key


def test_an_opened_record_names_what_one_copy_causes(tmp_path: Path) -> None:
    """Opened, it still does not say that all its diseases need two."""
    record = next(r for r in _records() if r["variation_id"] == "3751799")
    data = one_copy_page([record], tmp_path)
    own = messages("en")
    for click in (("feed/0", "", "click"), OPEN_TOPIC[0]):
        text = _rendered(data, tmp_path, "", [click])["feed"]["text"]
        assert "Amyotrophic lateral sclerosis type 4" in text, click
        assert own["two_copies"].split("{")[0] in text
        assert own["two_copies_only"].split("{")[0] not in text
    assert set(named_conditions(record).split("|")) > {record["two_copies_condition"]}
