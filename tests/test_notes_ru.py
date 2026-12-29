"""The program's own notes on the Russian page (`resources/notes_ru.tsv`, `said` in `common.js`),
held to the texts the program writes. No genotype here is a person's."""

import json
import re
import subprocess
from itertools import count

import pytest
from fixtures.notes import VALUE, left_in_english, of_one_score, templates

from genokeeper.dashboard import _folder, messages, names, notes
from genokeeper.evidence.clinvar import ENOUGH_NOTE, ONE_COPY_NOTE

ENGLISH = re.compile(r"\b(?!et al\b|genokeeper\b)[a-z]{2,} [a-z]{2,}")


def _page(code: str, lang: str = "ru") -> list[str]:
    """What `code` gives with the page's first script loaded."""
    data = {"messages": {x: messages(x) for x in ("en", "ru")}, "lang": lang, "names": names(),
            "notes": notes(), "default": "medium|moderate|", "closed": [], "items": {}}  # fmt: skip
    page = f"const document = {{ getElementById: () => ({{ textContent: {json.dumps(json.dumps(data))} }}) }};"
    script = _folder().joinpath("common.js").read_text("utf-8")
    out = f"{page}\n{script}\nconsole.log(JSON.stringify({code}));"
    ran = subprocess.run(["node", "-"], input=out, capture_output=True, text=True, check=True)  # fmt: skip
    return json.loads(ran.stdout)


def _said(texts: list[str], lang: str = "ru") -> list[str]:
    return _page(f"{json.dumps(texts)}.map((text) => said(text))", lang)


def _filled(template: str) -> str:
    """The template with a value of its own in each place."""
    n = count(1)
    return re.sub(re.escape(VALUE), lambda _: f"X{next(n)}", template)


@pytest.fixture(scope="module")
def written() -> dict[str, str]:
    """Each text the program can write, and what the Russian page makes of it."""
    texts = templates()
    return dict(zip(texts, _said([_filled(t) for t in texts]), strict=True))


def test_a_note_has_its_russian_or_stands_on_the_named_list(
    written: dict[str, str],
) -> None:
    """A new note, or a changed one, fails here until `notes_ru.tsv` holds it, or
    `fixtures/notes_in_english.txt` names it as left in English; so does a line of the list
    that the program no longer writes, or that has its Russian now."""
    english = {text for text, ru in written.items() if ENGLISH.search(ru)}
    english -= of_one_score()
    assert english ^ left_in_english() == set()


def test_no_translation_stands_for_a_note_the_program_does_not_write(
    written: dict[str, str],
) -> None:
    texts = [_filled(text) for text in written]
    for note, _ in notes()["ru"]:
        own = re.compile(".+?".join(map(re.escape, note.split(VALUE))), re.IGNORECASE)
        assert any(own.search(text) for text in texts), note


def test_each_note_is_told_by_its_own_row_alone_and_behind_a_prefix() -> None:
    """Whichever other rows fit the text too, and whatever the first value could swallow."""
    rows = notes()["ru"]
    heads = [("", ""), *((note, ru) for note, ru in rows if note.endswith(": "))]
    told = {
        head + _filled(note): head_ru + _filled(ru)
        for head, head_ru in heads
        for note, ru in rows
        if not note.endswith(": ") and not (head and note.startswith(head))
    }
    got = dict(zip(told, _said(list(told)), strict=True))
    assert {text: ru for text, ru in got.items() if ru != told[text]} == {}


def test_a_possible_result_is_not_told_as_likely_nor_a_gain_as_a_loss() -> None:
    for note, ru in notes()["ru"]:
        if "possibl" in note.lower() and "likely" not in note.lower():
            assert "вероятно" not in ru.lower(), note
        if "a possible {}" in note or "only if this {}" in note:
            assert "потеря" not in ru, note


def test_the_values_of_a_note_come_through(written: dict[str, str]) -> None:
    for text, ru in written.items():
        values = set(re.findall(r"\bX\d+\b", _filled(text)))
        assert ru and values <= set(re.findall(r"X\d+", ru)), text
    for note, ru in notes()["ru"]:
        assert note.count(VALUE) == ru.count(VALUE), note


def test_a_note_is_told_in_the_pages_language_and_never_lost() -> None:
    held = ONE_COPY_NOTE.format("Schwannomatosis / Factor XI deficiency and 2 more")
    drugs = "ClinPGx says it for each drug apart: 1449 (level 2A: warfarin), 7 (level 3, F5: x)"
    texts = [f"{held}; a note nobody translated; no-call", drugs, "", "Disputed for A"]
    one, two, empty, rated = _said(texts)
    assert "(Schwannomatosis / дефицит фактора XI и ещё 2)" in one
    assert one.endswith(
        "; a note nobody translated; программа не смогла его определить"
    )
    assert "1449 (уровень 2A: варфарин), 7 (уровень 3, F5: x)" in two
    assert empty == "" and rated == "A: оспаривается"
    assert _said(texts, "en") == texts
    assert "болезнь" in _said([ENOUGH_NOTE.format("a disease")])[0]


def test_a_class_reads_in_russian_beside_its_stars() -> None:
    told = ["Pathogenic (2★)", "Pathogenic|risk_factor (1★)", "Unheard_of (0★)"]
    ru = _page(f"{json.dumps(told)}.map((text) => graded(text))")
    assert ru == ["патогенный (2★)", ru[1], "Unheard of (0★)"]
    assert ru[1].startswith("патогенный, ") and ru[1].endswith(" (1★)")
