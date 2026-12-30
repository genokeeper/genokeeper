"""The closed topic over every text the page and the printed sheet can show: each name of
ClinVar's release that holds a word of the topic, in each form the store writes a name in."""

import csv
import re
import unicodedata
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pytest
from fixtures.store_mini import Row, seed
from test_dashboard import NO_CACHE, OPEN_TOPIC, _rendered

from genokeeper import dashboard
from genokeeper.checks import _table
from genokeeper.dashboard import payload
from genokeeper.evidence.clinvar import (
    BOTH_COPIES_NOTE,
    DOMINANT_NOTE,
    ENOUGH_NOTE,
    MAY_NOT_LOSE_NOTE,
    NOT_RULED_OUT_NOTE,
    ONE_COPY_NOTE,
    PASSED_NOTE,
)
from genokeeper.evidence.disease import DISPUTED_NOTE
from genokeeper.explain import Explanation
from genokeeper.labels import _listed, on_topic, text_aside, value_aside
from genokeeper.sources.paralogs import GBA_REASON
from genokeeper.sources.smn import SMN_TOOL
from genokeeper.store.db import connect

NAMES = Path(__file__).parent / "fixtures" / "clinvar_topic_names.tsv"


def _names() -> tuple[list[str], list[str]]:
    lines = [x for x in NAMES.read_text("utf-8").splitlines() if x[0] != "#"]
    rows = list(csv.DictReader(lines, delimiter="\t"))
    return [x["name"] for x in rows if x["topic"] == "1"], [
        x["name"] for x in rows if x["topic"] == "0"
    ]


CLOSED, OPEN = _names()
# Names whose words once answered for the name beside them, in ClinVar's own spelling.
BESIDE = [
    "Hydrocephalus,_nonsyndromic,_autosomal_recessive_1",
    "Deafness,_X-linked,_childhood-onset",
    "Gaucher_disease_type_I",
    "Spinal_muscular_atrophy,_infantile",
]
Form = Callable[[str, str], str]


def _plain(name: str) -> str:
    return name.replace("_", " ")


# A text that holds `n`, with the name `o` beside it where the form is a list.
LISTS: dict[str, Form] = {
    "ClinVar, first": lambda n, o: f"{n}|{o}",
    "ClinVar, last": lambda n, o: f"{o}|{n}",
    "ClinVar, between": lambda n, o: f"{o}|{n}|not_provided",
    "MITOMAP": lambda n, o: f"{_plain(o)} / {_plain(n)}",
    "ClinPGx": lambda n, o: f"{_plain(n)}; {_plain(o)}",
    "note, first": lambda n, o: DOMINANT_NOTE.format(f"{_plain(n)} / {_plain(o)}"),
    "note, last": lambda n, o: DOMINANT_NOTE.format(f"{_plain(o)} / {_plain(n)} and 3 more"),
    "note among reasons": lambda n, o: f"few reads; {DOMINANT_NOTE.format(f'{_plain(n)} / {_plain(o)}')}; one caller only",
    "one copy": lambda n, o: ONE_COPY_NOTE.format(f"{_plain(o)} / {_plain(n)} and 3 more"),
    "one lost copy": lambda n, o: ENOUGH_NOTE.format(f"{_plain(n)} / {_plain(o)}"),
    "not ruled out": lambda n, o: NOT_RULED_OUT_NOTE.format(f"{_plain(n)} / {_plain(o)}"),
    "both copies": lambda n, o: BOTH_COPIES_NOTE.format(f"{_plain(o)} / {_plain(n)}"),
}  # fmt: skip
ALONE: dict[str, Form] = {
    "as ClinVar writes it": lambda n, _: n,
    "in words": lambda n, _: _plain(n),
    "in capitals": lambda n, _: _plain(n).upper(),
    "with a long hyphen": lambda n, _: _plain(n).replace("-", "‑"),
    "in brackets": lambda n, _: f"({_plain(n)})",
    "note": lambda n, _: DOMINANT_NOTE.format(_plain(n)),
    "one copy": lambda n, _: ONE_COPY_NOTE.format(_plain(n)),
    "one lost copy": lambda n, _: ENOUGH_NOTE.format(_plain(n)),
    "may not lose": lambda n, _: MAY_NOT_LOSE_NOTE.format(_plain(n)),
    "passed": lambda n, _: PASSED_NOTE.format(f"Limited for {_plain(n)}"),
    "in a sentence": lambda n, _: f"One copy raises the risk of {_plain(n)} a little.",
    "after a neighbour's words": lambda n, o: f"Beside {_plain(o)}, it bears on {_plain(n)}, a childhood or recessive form aside",
}  # fmt: skip


@pytest.mark.parametrize("form", [*LISTS.values(), *ALONE.values()], ids=[*LISTS, *(f"{x}, alone" for x in ALONE)])  # fmt: skip
def test_no_text_of_any_form_shows_a_closed_name(form: Form) -> None:
    """Nor does another disease that shares a word lose its name in any of them."""
    assert (len(CLOSED), len(OPEN)) == (190, 51)
    told: list[str] = []
    for name in CLOSED:
        for beside in [*BESIDE, *OPEN] if form in LISTS.values() else BESIDE:
            text = form(name, beside)
            shown = text_aside(text) or ""
            rest = _plain(shown).replace(_plain(beside), "").lower()
            if on_topic(shown) or _plain(name).lower() in rest:
                told.append(text)
            elif form in LISTS.values() and _plain(beside) not in _plain(shown):
                told.append(f"lost {beside}: {text}")
    cut = [text for name in OPEN for beside in BESIDE if text_aside(text := form(name, beside)) != text]  # fmt: skip
    assert (told, cut) == ([], [])


def test_a_reason_keeps_its_words_without_the_name() -> None:
    late, other = "Idiopathic Parkinsonism", "deafness"
    for template in (DOMINANT_NOTE, NOT_RULED_OUT_NOTE, MAY_NOT_LOSE_NOTE, ENOUGH_NOTE, ONE_COPY_NOTE, BOTH_COPIES_NOTE):  # fmt: skip
        assert text_aside(template.format(f"{late} / {other}")) == template.format(
            other
        )
        said = f"few reads; {template.format(late)}; one caller only"
        assert text_aside(said) == "few reads; one caller only"


def test_every_text_of_a_value_is_asked() -> None:
    late = "Idiopathic Parkinsonism"
    held = {"a": [late, "few reads", None], "b": {"c": f"x; {late}"}, "d": 1, "e": None}
    assert value_aside(held) == {"a": ["few reads", None], "b": {"c": "x"}, "d": 1, "e": None}  # fmt: skip


def test_a_rule_says_only_the_words_of_its_own_name() -> None:
    """One that looks at what stands around the name answers for the neighbour's words."""
    rules = [*_listed()["condition"], *_listed()["other"]]
    assert not [x for x in rules if re.search(r"\^|\$|\.\*|\(\?[!<]", x)]


def test_a_medicines_side_effect_is_not_the_disease() -> None:
    assert not on_topic("a higher risk of antipsychotic-induced parkinsonism")
    assert not on_topic("an increased risk for tardive dyskinesia or parkinsonism")
    assert on_topic("Patients with Parkinson’s disease and the CT genotype")


def test_the_russian_names_answer_as_the_english_ones() -> None:
    pairs = [
        (row["name"], row["name_ru"])
        for table in ("checks.tsv", "conditions.tsv")
        for row in _table(table)
    ]
    assert len(pairs) > 500 and sum(on_topic(en) for en, _ in pairs) > 15
    assert [x for x in pairs if on_topic(x[0]) != on_topic(x[1])] == []


def _russian(topic: str) -> dict[str, list[str]]:
    text = NAMES.with_name("topic_names_ru.tsv").read_text("utf-8")
    lines = [x for x in text.splitlines() if x[0] != "#"]
    rows = csv.DictReader(lines, delimiter="\t")
    return {x["name"]: x["forms"].split("|") for x in rows if x["topic"] == topic}


def test_every_listed_disease_has_its_russian_names() -> None:
    english = [x for x in _listed()["condition"] if not re.search("[а-я]", x)]
    names = [name.lower() for name in _russian("1")]
    assert [x for x in english if not any(re.search(x, name) for name in names)] == []


def test_no_russian_text_shows_a_closed_name() -> None:
    """In each case, whatever other disease stands beside it, which keeps its name."""
    closed = [form for forms in _russian("1").values() for form in forms]
    others = [form for forms in _russian("0").values() for form in forms]
    assert (len(closed), len(others)) == (81, 26)
    told = []
    for name in closed:
        for own in (name, name.upper(), unicodedata.normalize("NFD", name)):
            for text in (own, f"({own})", f"Другие изменения этого гена связаны с {own}, но не ваше."):  # fmt: skip
                if text_aside(text):
                    told.append(text)
        for beside in others:
            kept = f"Другая болезнь: {beside}."
            for text in (f"{kept} Здесь о {name}.", f"Здесь о {name}. {kept}"):
                if text_aside(text) != kept:
                    told.append(text)
            if text_aside(f"{name} / {beside}") != beside:
                told.append(f"{name} / {beside}")
    assert told == []
    assert [text for text in others if text_aside(text) != text] == []


def test_a_childs_motor_neuron_disease_is_not_the_topics() -> None:
    for text in (
        "Spinal muscular atrophy is an inherited motor neuron disease of childhood.",
        "Spinal muscular atrophy (SMA), a motor neuron disease, needs both copies lost.",
    ):
        assert text_aside(text) == text
    assert on_topic("Spinal muscular atrophy is not ALS, the motor neuron disease.")


# ClinVar's own names of three GBA1 records, whose stored note names the closed one.
GBA1 = {
    "4322": "Adult_Gaucher_disease|Idiopathic_Parkinsonism|Perinatal_lethal_Gaucher_disease|Gaucher_disease_type_I",
    "634558": "Idiopathic_Parkinsonism|not_provided|not_specified|Gaucher_disease_type_I",
    "242810": "Gaucher_disease_type_I|Gaucher_disease_type_II|Gaucher_disease_type_III|Gaucher_disease-ophthalmoplegia-cardiovascular_calcification_syndrome|Adult_Gaucher_disease|not_specified|Idiopathic_Parkinsonism|Perinatal_lethal_Gaucher_disease|GBA1-related_disorder|not_provided",
}  # fmt: skip


def _row(sid: int, names: str, late: str, **more: Any) -> Row:
    own: dict[str, Any] = {"gene": "GBA1", "topic": "carrier", "pos": sid} | more
    reason = f"few reads; {DOMINANT_NOTE.format(_plain(late))}"
    warnings = [f"read beside {_plain(late)}"]
    return Row(f"clinvar:{sid}", condition=names, reason=reason, warnings=warnings, **own)  # fmt: skip


@pytest.mark.parametrize("lang", ["en", "ru"])
def test_no_tab_and_no_sheet_shows_a_closed_name(
    lang: str, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A record for each closed name beside another disease, its note, its genotype's warning
    and its explanation; the same on a drug gene, which counts it under "Also on this gene"."""
    told = "Болезнь Паркинсона и другое." if lang == "ru" else "It bears on Parkinson’s disease."  # fmt: skip
    said = Explanation("A GBA1 change", told, [], "claude-x")
    monkeypatch.setattr(dashboard, "lookup", lambda *_args, **_kwargs: said)
    rows = [_row(int(sid), names, "Idiopathic_Parkinsonism") for sid, names in GBA1.items()]  # fmt: skip
    rows += [_row(n, f"{name}|Gaucher_disease", name) for n, name in enumerate(CLOSED, 1)]  # fmt: skip
    drug = {"gene": "DPYD", "kind": "watch", "classification": "Uncertain_significance"}
    rows += [_row(1000 + n, names, "Idiopathic_Parkinsonism", **drug) for n, names in enumerate(GBA1.values())]  # fmt: skip
    copies = {"type": "paralog_copy_number", "gene": "GBA1"}
    rows += [Row("paralogs:GBA1", gene="GBA1", topic="carrier", pos=5000, reason=f"few reads; {GBA_REASON}", claim=copies)]  # fmt: skip
    con = connect(tmp_path / "topic.duckdb")
    seed(con, rows)
    data = {**payload(con, None, NO_CACHE), "lang": lang}
    own = dashboard.messages("ru" if lang == "ru" else "en")
    everything = "#rel=0&ev=0"
    seen = {
        "feed": _rendered(data, tmp_path, everything)["feed"]["text"],
        "meds": _rendered(data, tmp_path, "#tab=meds&q=fluorouracil")["meds"]["text"],
        "sheet": _rendered(data, tmp_path, everything, [*OPEN_TOPIC, ("tab-sheet", "", "click")])["sheet"]["text"],
    }  # fmt: skip
    assert seen["feed"].count(own["held_back"]) == len(CLOSED) + len(GBA1) + 1
    assert "GBA1: " in seen["sheet"] and own["sheet_closed"] in seen["sheet"]
    assert seen["meds"].count("Gaucher") >= len(GBA1)
    for tab, text in seen.items():
        text = text.replace(own["sheet_closed"], "")
        assert "Gaucher" in text and "few reads" in text, tab
        assert not on_topic(text), tab
    opened = _rendered(data, tmp_path, everything, OPEN_TOPIC)["feed"]["text"]
    assert opened.count("Idiopathic Parkinsonism") >= len(GBA1)


def test_a_drug_text_about_the_topics_patients_waits_whole(tmp_path: Path) -> None:
    text = "Patients with Parkinson disease and the CT genotype may need more. Other factors count."
    claim = {
        "type": "pharmgkb_clinical_annotation",
        "annotation_id": "1",
        "drugs": [{"drug": "levodopa"}],
        "genotype_label": "CT",
        "text": text,
        "genotype_share": 0.4,
    }
    con = connect(tmp_path / "drug.duckdb")
    seed(con, [Row("pharmgkb:1", gene="DRD2", topic="drugs", claim=claim)])
    data = payload(con, None, NO_CACHE)
    shown = _rendered(data, tmp_path)["feed"]["text"]
    held = dashboard.messages("en")["held_back"]
    assert "DRD2" in shown and held in shown
    assert "Parkinson" not in shown and "Other factors" not in shown
    assert text in _rendered(data, tmp_path, "", OPEN_TOPIC)["feed"]["text"]


def test_a_line_to_watch_says_that_something_waits(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Its wording and its explanation come back with the click and with the topic opened, and
    so does an excluded line's wording."""
    late = "It bears on Parkinson disease."
    said = Explanation("Of note", f"Kept back too. {late}", [], "claude-x")
    monkeypatch.setattr(dashboard, "lookup", lambda *_args, **_kwargs: said)
    call = {"diplotype": "SMN1 2, SMN2 2", "phenotype": None, "level": "high", "callers": {}, "warnings": []}  # fmt: skip
    con = connect(tmp_path / "watch.duckdb")
    seed(con, [
        Row("smn:SMN1", kind="watch", gene="SMN1", level=None, claim={"type": "smn"}, gene_call=call, reason=f"few reads; {late}"),
        Row("expansionhunter:DMPK", kind="non_finding", gene="DMPK", level=None, claim={"type": "repeat_expansion", "confirm": "PCR"}, reason=late),
    ])  # fmt: skip
    con.execute("UPDATE statement SET source = ? WHERE gene = 'SMN1'", [SMN_TOOL])
    con.execute("UPDATE statement SET source = 'expansionhunter', exclusion = true WHERE gene = 'DMPK'")  # fmt: skip
    data = payload(con, None, NO_CACHE)
    held = dashboard.messages("en")["held_back"]
    shown = _rendered(data, tmp_path)
    for block, own in (("screened", "few reads"), ("excluded", "PCR")):
        text = shown[block]["text"]
        assert own in text and text.count(held) == 1
        assert not re.search("Parkinson|Kept back|null|Written by", text)
        for click in ((f"{block}/0", "", "click"), OPEN_TOPIC[0]):
            opened = _rendered(data, tmp_path, actions=[click])[block]["text"]
            assert late in opened and held not in opened, click
    assert "Kept back too." in _rendered(data, tmp_path, actions=OPEN_TOPIC)["screened"]["text"]  # fmt: skip


def test_the_disputed_results_are_counted_and_open_with_their_topic(
    tmp_path: Path,
) -> None:
    """The page of a disputed PSEN1 result alone is, while its topic is closed, the page of
    none; opened, its card holds the result."""
    pages = {}
    for name, genes in {"both": ("RASA1", "PSEN1"), "late": ("PSEN1",), "none": ()}.items():  # fmt: skip
        con = connect(tmp_path / f"{name}.duckdb")
        seed(con, [Row(f"clinvar:{n}", gene=gene, pos=n, validity="conflicting", condition="Alzheimer_disease" if gene == "PSEN1" else "CM-AVM") for n, gene in enumerate(genes, 1)])  # fmt: skip
        con.execute(
            "UPDATE statement SET claim = json_merge_patch(claim, json_object('disputed', ?))",
            [DISPUTED_NOTE.format("a disease", "another", "Disputed")],
        )
        pages[name] = payload(con, None, NO_CACHE) if genes else None
    said = dashboard.messages("en")
    shown = _rendered(pages["both"], tmp_path)
    assert shown["disputed"]["text"].startswith("1 disputed result needs checking")
    assert "RASA1" in shown["weak"]["text"] and "PSEN1" not in shown["weak"]["text"]
    closed = _rendered(pages["late"], tmp_path)
    assert closed["disputed"]["text"] == "" and "PSEN1" not in closed["feed-view"]["text"]  # fmt: skip
    opened = _rendered(pages["late"], tmp_path, actions=OPEN_TOPIC)
    assert opened["disputed"]["text"].startswith("1 disputed")
    assert "PSEN1" in opened["topic"]["text"] and "PSEN1" in opened["weak"]["text"]
    assert said["topic_empty"] not in opened["topic"]["text"]
    russian = _rendered({**pages["both"], "lang": "ru"}, tmp_path)["weak"]["text"]
    assert "Спорно, нужно проверить" in russian and "Одна копия. ClinVar называет" in russian  # fmt: skip


def test_a_disputed_line_keeps_back_only_what_it_says_of_the_topic(
    tmp_path: Path,
) -> None:
    """GLE1: the record is on a childhood disease, ClinGen's bad rating on ALS. At the lowest
    thresholds the row in the list has the label too."""
    con = connect(tmp_path / "gle1.duckdb")
    seed(con, [Row("clinvar:1", gene="GLE1", validity="conflicting", condition="Lethal_contracture")])  # fmt: skip
    note = DISPUTED_NOTE.format("contracture", "amyotrophic lateral sclerosis", "Disputed")  # fmt: skip
    con.execute(
        "UPDATE statement SET claim = json_merge_patch(claim, json_object('disputed', ?))",
        [note],
    )
    data, said = payload(con, None, NO_CACHE), dashboard.messages("en")
    shown = _rendered(data, tmp_path, "#rel=0&ev=0")
    assert shown["disputed"]["text"].startswith("1 disputed")
    for block in ("weak", "feed"):
        text = shown[block]["text"]
        assert "GLE1" in text and said["held_back"] in text and not on_topic(text)
    assert said["disputed_label"] in shown["feed"]["text"]
    opened = _rendered(data, tmp_path, actions=OPEN_TOPIC)["weak"]["text"]
    assert "amyotrophic" in opened and said["held_back"] not in opened
