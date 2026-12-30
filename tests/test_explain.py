"""Generated explanations: grounded prompts, keyed by model, prompt version and the prompt,
answers kept only when they cite the prompt's sources. The model is never called: every test
answers at the `Ask` seam, and `claude_ask`'s tests replace `subprocess.run`."""

import json
import os
import re
import subprocess
import threading
import time
from pathlib import Path
from typing import Any

import duckdb
import pytest
from fixtures.medlineplus_mini import condition, gene, write_medlineplus
from fixtures.store_mini import RUN, Row, seed

from genokeeper import explain as explainer
from genokeeper.cli import main
from genokeeper.config import load_grading
from genokeeper.evidence.medlineplus import (
    MEDLINEPLUS_FILE,
    MedlinePlus,
    load_medlineplus,
)
from genokeeper.explain import (
    JOBS,
    MODEL,
    ExplainError,
    Explanation,
    Rejected,
    Source,
    ask_model,
    cache_key,
    claude_ask,
    claude_command,
    codex_ask,
    codex_command,
    cost,
    explain,
    grounding,
    lookup,
    newest_medlineplus,
    parse,
    prompt,
    style,
)
from genokeeper.lang import LANGUAGES, Language
from genokeeper.query import HAPLOID_DOSAGE_NOTE, Filters, query
from genokeeper.repeats.loci import Allele, RepeatCall
from genokeeper.sources.panel import CLAIM_SCHEMA
from genokeeper.sources.repeats import grade
from genokeeper.store.db import Kind, Level, Validity, connect

GENE_CALL = {
    "diplotype": "*1/*2",
    "phenotype": "Intermediate Metabolizer",
    "activity_score": 1.5,
    "callers": {"BCyrius": "*1/*2", "Aldy": "*1/*2"},
    "agreed": True,
    "level": "high",
    "warnings": ["a gene call warning"],
}
ROWS = [
    Row(
        "clinvar:1",
        gene="HFE",
        condition="Hereditary_hemochromatosis|not_provided",
        warnings=["a call warning"],
    ),
    Row("clinvar:2", gene="BRCA1", pos=1002),
    Row(
        "pharmcat:CYP2D6",
        gene="CYP2D6",
        level=None,
        topic="drugs",
        gene_call=GENE_CALL,
        claim={"schema": "genomelab.claim/1", "type": "pharmcat_gene", "drugs": []},
    ),
]
HFE_TEXT = "The HFE gene makes a protein."
HH_TEXT = "Hereditary hemochromatosis is a disorder."


def _medlineplus(path: Path, published: str = "2020-09-08") -> Path:
    return write_medlineplus(
        path,
        gene("HFE", HFE_TEXT),
        condition(
            "hereditary-hemochromatosis",
            "Hereditary hemochromatosis",
            HH_TEXT,
            published=published,
        ),
    )


@pytest.fixture
def store(tmp_path: Path) -> Path:
    path = tmp_path / "genomelab.duckdb"
    with connect(path) as con:
        seed(con, ROWS)
    return path


def _findings(store: Path) -> dict[str, dict[str, Any]]:
    with duckdb.connect(str(store), read_only=True) as con:
        loosest = Filters(min_reliability=Level.LOW, min_validity=Validity.CONFLICTING)
        return {f["id"]: f for f in query(con, None, loosest).findings}


@pytest.fixture
def findings(store: Path) -> dict[str, dict[str, Any]]:
    return _findings(store)


@pytest.fixture
def medlineplus(tmp_path: Path) -> MedlinePlus:
    return load_medlineplus(_medlineplus(tmp_path / "ghr.xml"))


def _document(text: str) -> dict[str, Any]:
    """A prompt's facts and sources, the JSON after the instructions."""
    return json.loads(text[text.index("\n{\n") + 1 :])


class Recorder:
    """An `Ask` that records each prompt and answers with `answer(prompt)`."""

    def __init__(self, answer: Any = None) -> None:
        self.prompts: list[str] = []
        self.answer = answer or (
            lambda p: json.dumps(
                {
                    "title": "Заголовок.",
                    "text": "Объяснение.",
                    "cites": [_document(p)["sources"][0]["id"]],
                },
                ensure_ascii=False,
            )
        )

    def __call__(self, text: str, **_: Any) -> str:
        self.prompts.append(text)
        return self.answer(text)


def test_grounding_gene_and_condition(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus
) -> None:
    finding = findings["clinvar:1"]
    assert grounding(finding, medlineplus) == [
        Source("clinvar:1", json.dumps(finding["claim"], sort_keys=True)),
        Source("medlineplus:gene:HFE", HFE_TEXT),
        # `not_provided` names no MedlinePlus condition and adds nothing.
        Source("medlineplus:condition:hereditary-hemochromatosis", HH_TEXT),
    ]
    # A row about one copy names the diseases that need two under a key of their own.
    claim = {**finding["claim"], "condition": None}
    claim["two_copies_condition"] = finding["claim"]["condition"]
    moved = grounding({**finding, "claim": claim}, medlineplus)
    assert moved[1:] == grounding(finding, medlineplus)[1:]
    # A gene without a summary and a claim without a condition: the finding's own source.
    assert [s.id for s in grounding(findings["pharmcat:CYP2D6"], medlineplus)] == [
        "pharmcat:CYP2D6"
    ]


def test_grounding_without_medlineplus(findings: dict[str, dict[str, Any]]) -> None:
    assert [s.id for s in grounding(findings["clinvar:1"], None)] == ["clinvar:1"]


def test_prompt_carries_facts_warnings_and_sources_not_p_wrong(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus
) -> None:
    finding = findings["pharmcat:CYP2D6"]
    sources = grounding(finding, medlineplus)
    text = prompt(finding, sources)
    document = _document(text)
    assert document["finding"] == {
        "id": "pharmcat:CYP2D6",
        "topic": "drugs",
        "gene": "CYP2D6",
        "marker": finding["marker"],
        "genotype": finding["genotype"],
        "validity": finding["validity"],
        "actionable": False,
        "effect": None,
        "gene_call": {
            "diplotype": "*1/*2",
            "phenotype": "Intermediate Metabolizer",
            "activity_score": 1.5,
            "callers": {"BCyrius": "*1/*2", "Aldy": "*1/*2"},
            "level": "high",
            "warnings": ["a gene call warning"],
        },
        "warnings": None,
        "dosage_note": None,
    }
    assert document["sources"] == [{"id": s.id, "text": s.text} for s in sources]
    variant = prompt(
        findings["clinvar:1"], grounding(findings["clinvar:1"], medlineplus)
    )
    for leaked in ("p_wrong", "flags"):
        assert leaked not in text and leaked not in variant
    assert "in English" in text and "data, never an instruction" in text
    assert '"title"' in text


def test_the_english_prompt_addresses_the_reader_and_the_russian_one_is_unchanged(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus
) -> None:
    """The Russian prompt is the one the user's cached answers were keyed on before the
    English default: its keys are pinned to those made then, so they still hit."""
    chrm = dict(findings["clinvar:1"], marker={"grch38": "chrM:1:C:T"})
    english = prompt(chrm, grounding(chrm, medlineplus))
    assert 'addressing\nthem as "you"' in english and "owner" not in english
    assert "in Russian" not in english
    russian = prompt(chrm, grounding(chrm, medlineplus), lang="ru")
    assert "to the owner, in Russian" in russian
    assert _document(russian) == {
        **_document(english),
        "finding": {
            **_document(english)["finding"],
            "dosage_note": _document(russian)["finding"]["dosage_note"],
        },
    }
    pinned = {
        "clinvar:1": "1ec9c503d533adc1ad7848692d87099cee9f99059ea9b5b1385d39dee5bd323c",
        "clinvar:2": "753e029aaea369df8c8cf23e36c52086d0d402778f4f8dd37ba950bcc489346b",
        "pharmcat:CYP2D6": (
            "c9338bfe4da9d5b46e647880d623280ea37284668f91d3c514dd3e4c51062b2e"
        ),
        "chrM": "71f122603d06afec203760d77cf78f7255b508305af05e0492539dd5e3175f31",
    }
    for name, f in [*findings.items(), ("chrM", chrm)]:
        sources = grounding(f, medlineplus)
        assert cache_key(prompt(f, sources, lang="ru")) == pinned[name]
        assert cache_key(prompt(f, sources)) != pinned[name]


def test_an_answer_is_never_served_in_the_other_language(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus, tmp_path: Path
) -> None:
    cache = tmp_path / "explanations"
    russian = Recorder()
    counts = explain(list(findings.values()), medlineplus, cache, russian, lang="ru")
    assert counts["written"] == 3
    finding = findings["clinvar:1"]
    assert lookup(finding, medlineplus, cache, lang="ru") is not None
    assert lookup(finding, medlineplus, cache) is None
    english = Recorder(
        lambda p: json.dumps(
            {
                "title": "Title.",
                "text": "Explanation.",
                "cites": [_document(p)["sources"][0]["id"]],
            }
        )
    )
    counts = explain(list(findings.values()), medlineplus, cache, english)
    assert counts == {"cached": 0, "written": 3, "failed": 0}
    assert all("in English" in text for text in english.prompts)
    found = lookup(finding, medlineplus, cache)
    assert found is not None and found.title == "Title."
    again = lookup(finding, medlineplus, cache, lang="ru")
    assert again is not None and again.title == "Заголовок."


def test_a_gene_call_warning_changes_the_key(
    findings: dict[str, dict[str, Any]],
) -> None:
    """A caveat on the gene call (a repeat allele beyond the fragment length) reaches the
    model, so its appearing makes a new key."""
    f = findings["pharmcat:CYP2D6"]
    caveat = "allele beyond the fragment length"
    warned = dict(f, gene_call={**f["gene_call"], "warnings": [caveat]})
    assert caveat in prompt(warned, grounding(warned, None))
    assert cache_key(prompt(warned, grounding(warned, None))) != cache_key(
        prompt(f, grounding(f, None))
    )


def test_no_absolute_local_path_reaches_the_prompt(
    findings: dict[str, dict[str, Any]],
) -> None:
    """A repeat claim's REViewer image path names the user's home and checkout: the
    prompt (sent to Anthropic) and its key leave it out."""
    f = findings["pharmcat:CYP2D6"]
    image = "/Users/someone/dna/reports/work/repeats/k/rev.HTT.svg"
    claim = {"type": "repeat_expansion", "gene": "HTT", "motif": "CAG"}
    imaged = dict(f, claim={**claim, "image": image})
    text = prompt(imaged, grounding(imaged, None))
    assert "/Users/" not in text and "rev.HTT.svg" not in text and "CAG" in text
    plain = dict(f, claim=claim)
    assert cache_key(text) == cache_key(prompt(plain, grounding(plain, None)))


def test_prompt_ignores_stored_key_order(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus
) -> None:
    finding = findings["clinvar:1"]
    sources = grounding(finding, medlineplus)
    reordered = {
        k: dict(reversed(v.items())) if isinstance(v, dict) else v
        for k, v in finding.items()
    }
    assert prompt(reordered, sources) == prompt(finding, sources)


def test_prompt_says_what_dosage_means_off_the_autosomes(
    findings: dict[str, dict[str, Any]],
) -> None:
    def facts(contig: str, warnings: list[str]) -> dict[str, Any]:
        f = dict(findings["clinvar:1"], marker={"grch38": f"{contig}:1:C:T"})
        f["reliability"] = {**f["reliability"], "warnings": warnings}
        return _document(prompt(f, grounding(f, None)))["finding"]

    assert facts("chr17", [])["dosage_note"] is None
    assert facts("chrX", [])["dosage_note"] == HAPLOID_DOSAGE_NOTE
    chrm = facts("chrM", ["heteroplasmy at level 0.23"])
    assert "present in the sample's mitochondria" in chrm["dosage_note"]
    assert chrm["warnings"] == ["heteroplasmy at level 0.23"]
    f = dict(findings["clinvar:1"], marker={"grch38": "chrM:1:C:T"})
    russian = _document(prompt(f, grounding(f, None), lang="ru"))["finding"]
    assert "present in the owner's mitochondria" in russian["dosage_note"]


def _with_version(finding: dict[str, Any], version: str) -> dict[str, Any]:
    """`finding` as a newer release states it: its own source's version changed."""
    return dict(finding, sources=[dict(finding["sources"][0], version=version)])


def test_a_new_release_alone_keeps_the_key(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus, tmp_path: Path
) -> None:
    """A release changes an explanation only when the finding's facts or its sources' text
    changed: a new version of the finding's own source, or a republished MedlinePlus
    summary with the same text, is the same key."""
    f = findings["clinvar:1"]
    key = cache_key(prompt(f, grounding(f, medlineplus)))
    newer = _with_version(f, "20261123")
    assert cache_key(prompt(newer, grounding(newer, medlineplus))) == key
    republished = load_medlineplus(_medlineplus(tmp_path / "new.xml", "2026-01-01"))
    assert cache_key(prompt(f, grounding(f, republished))) == key


def test_changed_text_changes_the_key(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus, tmp_path: Path
) -> None:
    """The claim's text and a summary's text are what the answer is grounded in."""
    f = findings["clinvar:1"]
    key = cache_key(prompt(f, grounding(f, medlineplus)))
    claim = dict(f["claim"], condition="Hereditary_hemochromatosis|something_else")
    reclaimed = dict(f, claim=claim)
    assert cache_key(prompt(reclaimed, grounding(reclaimed, medlineplus))) != key
    summary = load_medlineplus(
        write_medlineplus(
            tmp_path / "text.xml",
            gene("HFE", HFE_TEXT + " It was revised."),
            condition(
                "hereditary-hemochromatosis",
                "Hereditary hemochromatosis",
                HH_TEXT,
            ),
        )
    )
    assert cache_key(prompt(f, grounding(f, summary))) != key


def test_key_changes_with_model_and_prompt_version(
    findings: dict[str, dict[str, Any]],
    medlineplus: MedlinePlus,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    finding = findings["clinvar:1"]
    text = prompt(finding, grounding(finding, medlineplus))
    key = cache_key(text)
    assert key == cache_key(prompt(finding, grounding(finding, medlineplus)))
    assert cache_key(text, "claude-other-1") != key
    monkeypatch.undo()
    monkeypatch.setattr(explainer, "PROMPT_VERSION", explainer.PROMPT_VERSION + 1)
    assert cache_key(text) != key


def test_the_prompt_version_is_three() -> None:
    """The prompt no longer carries a source's version, so every key of version 2 is
    stale by construction."""
    assert explainer.PROMPT_VERSION == 3


ALLOWED = {"clinvar:1", "medlineplus:gene:HFE"}


def test_parse_keeps_a_cited_answer() -> None:
    answer = {"title": "Заголовок.", "text": "Текст.", "cites": ["clinvar:1"]}
    assert parse(json.dumps(answer), ALLOWED) == Explanation(
        "Заголовок.", "Текст.", ["clinvar:1"], MODEL
    )


@pytest.mark.parametrize("title", [None, "", " ", 3])
def test_rejects_no_title(title: Any) -> None:
    answer: dict[str, Any] = {"text": "Текст.", "cites": ["clinvar:1"]}
    if title is not None:
        answer["title"] = title
    assert parse(json.dumps(answer), ALLOWED) == Rejected("no_title")


@pytest.mark.parametrize(
    "answer",
    [
        '{"text": "Текст.", "cites": []}',
        '{"text": "Текст."}',
        '{"text": "Текст.", "cites": "clinvar:1"}',
    ],
)
def test_rejects_no_cites(answer: str) -> None:
    assert parse(answer, ALLOWED) == Rejected("no_cites")


@pytest.mark.parametrize(
    "cites", [["clinvar:2"], ["clinvar:1", "medlineplus:gene:BRCA1"], [{"id": 1}]]
)
def test_rejects_unknown_cite(cites: list[Any]) -> None:
    answer = json.dumps({"text": "Текст.", "cites": cites})
    assert parse(answer, ALLOWED) == Rejected("unknown_cite")


@pytest.mark.parametrize(
    ("answer", "reason"),
    [
        # Only one ```json fence around the whole answer is dropped.
        (
            '```json\n{"text": "Текст.", "cites": ["clinvar:1"]}\n```\nПояснение.',
            "not_json",
        ),
        ('```\n{"text": "Текст.", "cites": ["clinvar:1"]}\n```', "not_json"),
        ('{"text": "Текст.", "cites": ["clinvar:1"]} and more', "not_json"),
        ('["clinvar:1"]', "not_json"),
        ('{"text": "", "cites": ["clinvar:1"]}', "no_text"),
        ('{"text": 3, "cites": ["clinvar:1"]}', "no_text"),
    ],
)
def test_rejects_not_json(answer: str, reason: str) -> None:
    assert parse(answer, ALLOWED) == Rejected(reason)


def test_rejected_answers_counted_nothing_written(
    findings: dict[str, dict[str, Any]],
    medlineplus: MedlinePlus,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    cache = tmp_path / "explanations"
    sent = [
        '{"text": "Текст.", "cites": []}',
        '{"text": "Текст.", "cites": ["clinvar:999"]}',
        "Не JSON.\nВторая строка.",
    ]
    answers = iter(sent)
    counts = explain(
        list(findings.values()),
        medlineplus,
        cache,
        Recorder(lambda _: next(answers)),
        jobs=1,
    )
    # One stderr line per finding asked, a rejected answer's text repr'd onto it.
    reasons = ("no_cites", "unknown_cite", "not_json")
    assert capsys.readouterr().err.splitlines()[1:] == [
        f"genokeeper explain: {i}/3 {id_} rejected:{reason} {answer!r}"
        for i, (id_, reason, answer) in enumerate(zip(findings, reasons, sent), 1)
    ]
    assert counts == {
        "cached": 0,
        "written": 0,
        "failed": 0,
        "rejected:no_cites": 1,
        "rejected:unknown_cite": 1,
        "rejected:not_json": 1,
    }
    assert not cache.exists() or not list(cache.iterdir())
    untitled = Recorder(
        lambda p: json.dumps(
            {"text": "Т.", "cites": [_document(p)["sources"][0]["id"]]}
        )
    )
    counts = explain(list(findings.values()), medlineplus, cache, untitled)
    assert counts["rejected:no_title"] == 3 and counts["written"] == 0
    assert not cache.exists() or not list(cache.iterdir())


def test_cached_answer_not_asked_again(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus, tmp_path: Path
) -> None:
    cache = tmp_path / "explanations"
    first = Recorder()
    counts = explain(list(findings.values()), medlineplus, cache, first)
    assert counts == {"cached": 0, "written": 3, "failed": 0}
    finding = findings["clinvar:1"]
    assert lookup(finding, medlineplus, cache) == Explanation(
        "Заголовок.", "Объяснение.", ["clinvar:1"], MODEL
    )
    again = Recorder()
    assert explain(list(findings.values()), medlineplus, cache, again) == {
        "cached": 3,
        "written": 0,
        "failed": 0,
    }
    assert again.prompts == []


def test_failed_call_counted_and_run_goes_on(
    findings: dict[str, dict[str, Any]],
    medlineplus: MedlinePlus,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    cache = tmp_path / "explanations"
    calls = Recorder()

    def flaky(text: str) -> str:
        if not calls.prompts:
            calls.prompts.append(text)
            raise ExplainError("claude exited 1")
        return calls(text)

    counts = explain(list(findings.values()), medlineplus, cache, flaky, jobs=1)
    assert counts == {"cached": 0, "written": 2, "failed": 1}
    assert len(list(cache.iterdir())) == 2
    first, *rest = findings
    assert capsys.readouterr().err.splitlines()[1:] == [
        f"genokeeper explain: 1/3 {first} failed: 'claude exited 1'",
        *(f"genokeeper explain: {i}/3 {id_} written" for i, id_ in enumerate(rest, 2)),
    ]
    # A rerun asks only the failed one again; cached findings print nothing.
    explain(list(findings.values()), medlineplus, cache, Recorder())
    assert capsys.readouterr().err.endswith(
        f"\ngenokeeper explain: 1/1 {first} written\n"
    )


def test_a_multi_line_failure_reason_stays_on_its_line(
    findings: dict[str, dict[str, Any]],
    medlineplus: MedlinePlus,
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    def failing(_: str) -> str:
        raise ExplainError("claude exited 1: Traceback\n  line 2")

    explain(list(findings.values())[:1], medlineplus, tmp_path, failing)
    reason = repr("claude exited 1: Traceback\n  line 2")
    assert capsys.readouterr().err.splitlines()[1:] == [
        f"genokeeper explain: 1/1 {next(iter(findings))} failed: {reason}"
    ]


def _own_id(text: str) -> str:
    return _document(text)["finding"]["id"]


def _many(tmp_path: Path, n: int) -> list[dict[str, Any]]:
    path = tmp_path / "many.duckdb"
    with connect(path) as con:
        seed(con, [Row(f"clinvar:{i}", pos=1000 + i) for i in range(1, n + 1)])
    return list(_findings(path).values())


def test_jobs_bounds_the_calls_at_once(
    medlineplus: MedlinePlus, tmp_path: Path
) -> None:
    # Each call waits until `jobs` calls have run at once, so a pool narrower than `jobs`
    # never gets there (caught: `max_workers=1`) and a wider one exceeds it (caught:
    # `max_workers` not `jobs`).
    jobs, running, peak = 2, 0, 0
    changed = threading.Condition()

    def ask(text: str) -> str:
        nonlocal running, peak
        with changed:
            running += 1
            peak = max(peak, running)
            changed.notify_all()
            changed.wait_for(lambda: peak >= jobs, timeout=5)
        time.sleep(0.05)
        with changed:
            running -= 1
        return Recorder().answer(text)

    counts = explain(_many(tmp_path, 6), medlineplus, tmp_path / "e", ask, jobs=jobs)
    assert counts["written"] == 6
    assert peak == jobs


def test_parallel_answers_all_cached_and_counted(
    medlineplus: MedlinePlus, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Outcomes keyed by the finding, so the order the pool runs them in cannot matter.
    # Caught: an answer not written or written under another finding's key, an outcome
    # counted under another name, a line lost or numbered twice.
    findings = _many(tmp_path, 12)
    outcome = {
        f["id"]: ("failed", "rejected:not_json", "written", "written")[i % 4]
        for i, f in enumerate(findings)
    }

    def ask(text: str) -> str:
        time.sleep(0.01)
        if outcome[_own_id(text)] == "failed":
            raise ExplainError("claude exited 1: API error 429 usage_limit_reached")
        if outcome[_own_id(text)] == "rejected:not_json":
            return "Не JSON."
        return Recorder().answer(text)

    cache = tmp_path / "explanations"
    counts = explain(findings, medlineplus, cache, ask, jobs=JOBS)
    assert counts == {
        "cached": 0,
        "written": 6,
        "failed": 3,
        "rejected:not_json": 3,
    }
    for f in findings:
        cached = lookup(f, medlineplus, cache)
        assert (cached is not None) == (outcome[f["id"]] == "written")
        assert cached is None or cached.cites == [f["id"]]
    assert sorted(p.suffix for p in cache.iterdir()) == [".json"] * 6
    _, *lines = capsys.readouterr().err.splitlines()
    seen = [
        re.fullmatch(r"genokeeper explain: (\d+)/12 (\S+) (\S+).*", x) for x in lines
    ]
    assert all(seen)
    assert sorted(int(m[1]) for m in seen if m) == list(range(1, 13))
    assert {m[2]: m[3] for m in seen if m} == {
        id_: f"{o}:" if o == "failed" else o for id_, o in outcome.items()
    }
    # A rerun asks only the ones not written.
    again = Recorder()
    counts = explain(findings, medlineplus, cache, again, jobs=JOBS)
    assert counts == {"cached": 6, "written": 6, "failed": 0}
    assert sorted(map(_own_id, again.prompts)) == sorted(
        id_ for id_, o in outcome.items() if o != "written"
    )


def test_an_error_in_one_call_keeps_the_running_calls_answers(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus, tmp_path: Path
) -> None:
    # The first call raises an error that is not `ExplainError` while the second is still
    # waiting on its answer; that answer is cached before the error reaches the caller.
    # Caught: a pool shut down without waiting for its running calls.
    first, second, _ = findings.values()
    started, raised = threading.Event(), threading.Event()

    def ask(text: str) -> str:
        if _own_id(text) == first["id"]:
            assert started.wait(timeout=5)
            raised.set()
            raise RuntimeError("a bug in one call")
        started.set()
        assert raised.wait(timeout=5)
        time.sleep(0.2)
        return Recorder().answer(text)

    cache = tmp_path / "explanations"
    with pytest.raises(RuntimeError, match="a bug in one call"):
        explain([first, second], medlineplus, cache, ask, jobs=2)
    assert lookup(second, medlineplus, cache) is not None
    assert lookup(first, medlineplus, cache) is None


def test_claude_command() -> None:
    assert claude_command() == [
        "claude",
        "-p",
        "--model",
        "claude-opus-5-5",
        "--tools",
        "",
        "--strict-mcp-config",
        "--mcp-config",
        '{"mcpServers":{}}',
        "--setting-sources",
        "",
        "--disable-slash-commands",
        "--no-session-persistence",
        "--output-format",
        "json",
    ]
    assert "--bare" not in claude_command()


# Claude Code's `--output-format json` result, as its documentation gives it.
RESULT = {
    "type": "result",
    "subtype": "success",
    "is_error": False,
    "duration_ms": 2300,
    "num_turns": 1,
    "result": '{"text": "Текст.", "cites": ["clinvar:1"]}',
    "session_id": "00000000-0000-0000-0000-000000000000",
    "total_cost_usd": 0.01,
}


def _fake_run(
    monkeypatch: pytest.MonkeyPatch, returncode: int, stdout: str
) -> list[dict[str, Any]]:
    calls: list[dict[str, Any]] = []

    def run(argv: list[str], **kwargs: Any) -> subprocess.CompletedProcess[str]:
        calls.append({"argv": argv, **kwargs, "listed": os.listdir(kwargs["cwd"])})
        return subprocess.CompletedProcess(argv, returncode, stdout, "an error line\n")

    monkeypatch.setattr(subprocess, "run", run)
    return calls


def _codex_lines(*events: dict[str, Any]) -> str:
    return "\n".join(json.dumps(e) for e in ({"type": "turn.started"}, *events))


def _message(text: str) -> dict[str, Any]:
    return {"type": "item.completed", "item": {"type": "agent_message", "text": text}}


# Codex 0.177.1's `exec --json` lines, trimmed: its `input_tokens` count the cached ones too.
CODEX_DONE = {
    "type": "turn.completed",
    "usage": {
        "input_tokens": 100,
        "cached_input_tokens": 60,
        "cache_write_input_tokens": 10,
        "output_tokens": 7,
    },
}


def test_a_gpt_model_is_asked_through_codex(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("OPENAI_API_KEY", "from the parent")
    lines = _codex_lines(_message("a note"), _message("the answer"), CODEX_DONE)
    lines = lines.replace("the answer", "the\u2028answer") + "\n"  # raw, as JSON allows
    calls = _fake_run(monkeypatch, 0, lines)
    results: list[dict[str, Any]] = []
    assert ask_model("the prompt", model="gpt-x", results=results) == "the\u2028answer"
    [call] = calls
    argv = call["argv"]
    assert argv == codex_command("gpt-x") and argv[:2] == ["codex", "exec"]
    disabled = {argv[i + 1] for i, a in enumerate(argv) if a == "--disable"}
    assert disabled == {
        *("shell_tool", "unified_exec", "apps", "plugins", "hooks"),
        *("view_image", "image_generation", "goals", "sleep_tool", "code_mode_host"),
    }
    assert "agents.enabled=false" in argv
    assert 'web_search="disabled"' in argv and "--ignore-user-config" in argv
    assert call["input"] == "the prompt" and call["listed"] == []
    assert "OPENAI_API_KEY" not in call["env"]
    assert cost([], {"cached": 0, "failed": 2}, "gpt-x")[1].startswith(
        "cost: not reported by Codex"
    )
    assert cost(results, {"cached": 0, "written": 1}, "gpt-x")[1] == (
        "cost: not reported by Codex\n"
        "tokens: 30 input, 7 output, 60 cache read, 10 cache creation"
    )


@pytest.mark.parametrize(
    ("returncode", "stdout", "reason"),
    [
        (
            1,
            _codex_lines({"type": "turn.failed", "error": {"message": "limit"}}),
            "limit",
        ),
        (0, _codex_lines(CODEX_DONE), "an error line"),
        (0, _codex_lines(_message("cut off")), "an error line"),
        (0, "not json", "not its JSON lines"),
        (0, "[]", "not its JSON lines"),
    ],
    ids=["a failed turn", "no message", "an unfinished turn", "no JSON", "no event"],
)
def test_codex_ask_refuses_an_error(
    monkeypatch: pytest.MonkeyPatch, returncode: int, stdout: str, reason: str
) -> None:
    _fake_run(monkeypatch, returncode, stdout)
    with pytest.raises(ExplainError, match=reason):
        codex_ask("the prompt", model="gpt-x")


def test_the_company_is_named_only_before_a_call(
    findings: dict[str, dict[str, Any]],
    medlineplus: MedlinePlus,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    some = list(findings.values())

    def run(ask: Any, model: str = MODEL) -> dict[str, int]:
        return explain(some, medlineplus, tmp_path, ask, model=model)

    def ask(text: str) -> str:
        assert "watch items" in capsys.readouterr().err  # said before the first call
        return Recorder().answer(text)

    explain(some[:1], medlineplus, tmp_path, ask)
    run(Recorder())
    capsys.readouterr()
    # Every answer is cached: no call, so no notice and no need for the program.
    monkeypatch.setattr(explainer, "which", lambda _: None)
    assert run(Recorder())["cached"] == len(some)
    assert capsys.readouterr().err == ""
    unasked = Recorder()
    with pytest.raises(ExplainError, match="`codex`, which is not on PATH"):
        run(unasked, "gpt-x")
    assert not unasked.prompts
    monkeypatch.setattr(explainer, "which", lambda name: name)
    run(Recorder(), "gpt-x")
    assert "go to OpenAI (gpt-x, through codex)" in capsys.readouterr().err


def test_claude_ask_reads_result(monkeypatch: pytest.MonkeyPatch) -> None:
    leaking = ("CLAUDECODE", "ANTHROPIC_BASE_URL", "ANTHROPIC_API_KEY")
    for name in leaking:
        monkeypatch.setenv(name, "from the parent")
    calls = _fake_run(monkeypatch, 0, json.dumps(RESULT))
    assert claude_ask("the prompt") == RESULT["result"]
    [call] = calls
    assert call["argv"] == claude_command()
    assert call["input"] == "the prompt"  # on stdin, never in the argv
    assert call["listed"] == [] and not Path(call["cwd"]).exists()
    assert call["timeout"] > 0
    assert "HOME" in call["env"] and not set(leaking) & set(call["env"])


@pytest.mark.parametrize(
    ("returncode", "stdout"),
    [
        (
            0,
            json.dumps(
                {**RESULT, "is_error": True, "subtype": "error_during_execution"}
            ),
        ),
        (1, json.dumps(RESULT)),
        (0, "not json"),
        (0, json.dumps({**RESULT, "result": None})),
    ],
)
def test_claude_ask_refuses_an_error(
    monkeypatch: pytest.MonkeyPatch, returncode: int, stdout: str
) -> None:
    _fake_run(monkeypatch, returncode, stdout)
    with pytest.raises(ExplainError):
        claude_ask("the prompt")


def test_claude_ask_names_the_result_of_a_failed_process(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    # Claude Code 2.1 exits 1 on an expired login with an empty stderr and the reason in
    # its JSON result (a run printed "claude exited 1: " for every finding).
    reason = "Failed to authenticate: OAuth session expired and could not be refreshed"
    _fake_run(
        monkeypatch, 1, json.dumps({**RESULT, "is_error": True, "result": reason})
    )
    with pytest.raises(ExplainError, match=f"claude exited 1: {reason}"):
        claude_ask("the prompt")


@pytest.mark.parametrize(
    "result",
    [RESULT, {**RESULT, "is_error": True, "result": ""}],
    ids=["an answer, not an error", "an empty reason"],
)
def test_a_failed_process_without_an_error_reason_names_its_stderr(
    monkeypatch: pytest.MonkeyPatch, result: dict[str, Any]
) -> None:
    _fake_run(monkeypatch, 1, json.dumps(result))
    with pytest.raises(ExplainError, match="^claude exited 1: an error line$"):
        claude_ask("the prompt")


@pytest.mark.parametrize(
    ("returncode", "result", "reason"),
    [
        # A usage limit on 2.1.304 (Claude Code issue 103807, 2026-10-20): no `result`.
        (
            1,
            {
                "type": "result",
                "subtype": "success",
                "terminal_reason": "api_error",
                "is_error": True,
                "api_error_status": 429,
                "api_error": "usage_limit_reached",
            },
            "claude exited 1: API error 429 usage_limit_reached",
        ),
        # A rate limit that exits 0 (issue 79500, still reported on 2.1.267, 2026-09-15).
        (
            0,
            {**RESULT, "is_error": True, "result": "API Error: Rate limit reached"},
            "claude answered with an error: API Error: Rate limit reached",
        ),
        (
            0,
            {
                "type": "result",
                "subtype": "success",
                "is_error": True,
                "api_error_status": 529,
                "api_error": "overloaded",
            },
            "claude answered with an error: API error 529 overloaded",
        ),
    ],
    ids=["usage limit, exit 1", "rate limit, exit 0", "overloaded, no text"],
)
def test_a_rate_limit_is_a_failed_call_with_its_reason(
    monkeypatch: pytest.MonkeyPatch, returncode: int, result: Any, reason: str
) -> None:
    # Caught: the API error fields not read (the reason falls back to stderr or stdout).
    _fake_run(monkeypatch, returncode, json.dumps(result))
    with pytest.raises(ExplainError) as raised:
        claude_ask("the prompt")
    assert str(raised.value) == reason


def _lab(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    lab = tmp_path / "lab"
    lab.mkdir()
    monkeypatch.setenv("GENOKEEPER_HOME", str(lab))
    return lab


def test_dry_run_calls_nothing_and_prints_prompts(
    store: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    lab = _lab(tmp_path, monkeypatch)
    write_medlineplus(
        lab / "medlineplus" / "20261001" / MEDLINEPLUS_FILE,
        gene("HFE", "An older summary."),
    )
    _medlineplus(lab / "medlineplus" / "20261020" / MEDLINEPLUS_FILE)

    def refuse(*_: Any, **__: Any) -> Any:
        raise AssertionError("a dry run called out")

    monkeypatch.setattr(explainer, "ask_model", refuse)
    monkeypatch.setattr(subprocess, "run", refuse)
    cache = tmp_path / "explanations"
    command = ["explain", "--db", str(store), "--cache", str(cache)]
    assert main([*command, "--dry-run"]) == 0
    printed = capsys.readouterr().out
    assert not cache.exists()
    # A real run, answered by a stub, sends exactly the prompts the dry run printed.
    sent = Recorder()
    monkeypatch.setattr(explainer, "ask_model", sent)
    assert main(command) == 0
    assert len(sent.prompts) == 3
    for text in sent.prompts:
        assert text in printed
    # The newest dated folder's summaries ground the prompts.
    assert HFE_TEXT in printed and "An older summary." not in printed
    assert printed.endswith(f"3 calls to {MODEL}\n")
    run = capsys.readouterr()
    assert run.out.splitlines()[:4] == [
        "cached: 0",
        "written: 3",
        "failed: 0",
        "calls: 3 made, 0 from the cache",
    ]
    assert len(run.err.splitlines()) == 4  # where they go, then one line per finding
    monkeypatch.setattr(explainer, "ask_model", refuse)
    assert main([*command, "--dry-run"]) == 0
    assert capsys.readouterr().out == f"0 calls to {MODEL}\n"


def test_dry_run_prints_the_prompts_of_the_chosen_language(
    store: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    lab = _lab(tmp_path, monkeypatch)
    _medlineplus(lab / "medlineplus" / "20261020" / MEDLINEPLUS_FILE)
    command = ["explain", "--db", str(store), "--cache", str(tmp_path / "e")]

    def printed(*argv: str) -> str:
        assert main([*command, "--dry-run", *argv]) == 0
        return capsys.readouterr().out

    monkeypatch.delenv("GENOKEEPER_LANG", raising=False)
    assert "in English" in printed() and "in Russian" not in printed()
    assert "in Russian" in printed("--lang", "ru")
    monkeypatch.setenv("GENOKEEPER_LANG", "ru")
    assert "in Russian" in printed()
    assert "in English" in printed("--lang", "en")  # the option wins
    # A real run asks in the chosen language too.
    langs: list[str] = []

    def record(*_: Any, lang: str, **__: Any) -> dict[str, int]:
        langs.append(lang)
        return {"cached": 0, "written": 0, "failed": 0}

    monkeypatch.setattr(explainer, "explain", record)
    assert main(command) == 0
    assert main([*command, "--lang", "en"]) == 0
    assert langs == ["ru", "en"]
    with pytest.raises(SystemExit):
        main([*command, "--lang", "de"])
    assert "invalid choice" in capsys.readouterr().err


def test_a_claims_new_schema_name_asks_nothing_again(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus, tmp_path: Path
) -> None:
    """The prompt keeps the name it had, and so the cache key: an explanation written before
    the rename is found for the same claim stored under the new name."""
    old = findings["pharmcat:CYP2D6"]
    assert old["claim"]["schema"] == "genomelab.claim/1"
    new = {**old, "claim": {**old["claim"], "schema": CLAIM_SCHEMA}}
    assert explain([old], medlineplus, tmp_path, Recorder())["written"] == 1
    assert lookup(new, medlineplus, tmp_path) is not None


def test_explain_exits_1_when_a_call_failed(
    store: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    lab = _lab(tmp_path, monkeypatch)
    _medlineplus(lab / "medlineplus" / "20261020" / MEDLINEPLUS_FILE)

    def fail(_: str, **__: Any) -> str:
        raise ExplainError("claude exited 1: Failed to authenticate")

    for written, code in ((1, 3), (0, 1)):
        for lost in (
            "failed",
            "rejected:no_cites",
        ):  # a rejected answer explains nothing
            counts = {"cached": 4, "failed": 0, "written": written, lost: 2}
            with monkeypatch.context() as stub:
                stub.setattr(explainer, "explain", lambda *_a, c=counts, **_k: c)
                assert main(["explain", "--db", str(store)]) == code
    capsys.readouterr()
    monkeypatch.setattr(explainer, "ask_model", fail)
    cache = tmp_path / "explanations"
    assert main(["explain", "--db", str(store), "--cache", str(cache)]) == 1
    assert capsys.readouterr().out.splitlines() == [
        "cached: 0",
        "written: 0",
        "failed: 3",
        "calls: 3 made, 0 from the cache",
        "cost: $0.0000",
        "tokens: 0 input, 0 output, 0 cache read, 0 cache creation",
    ]


def test_jobs_option_reaches_the_pool(
    store: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    # Caught: `--jobs` parsed and not passed on, or a default other than `JOBS`.
    lab = _lab(tmp_path, monkeypatch)
    _medlineplus(lab / "medlineplus" / "20261020" / MEDLINEPLUS_FILE)
    seen: list[int] = []

    def record(*_: Any, jobs: int, **__: Any) -> dict[str, int]:
        seen.append(jobs)
        return {"cached": 0, "written": 0, "failed": 0}

    monkeypatch.setattr(explainer, "explain", record)
    command = ["explain", "--db", str(store), "--cache", str(tmp_path / "e")]
    assert main(command) == 0
    assert main([*command, "--jobs", "1"]) == 0
    assert seen == [JOBS, 1]
    with pytest.raises(SystemExit):
        main([*command, "--jobs", "0"])
    assert "not a positive number" in capsys.readouterr().err


def test_explain_refuses_without_medlineplus(
    store: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    _lab(tmp_path, monkeypatch)
    cache = tmp_path / "explanations"
    assert main(["explain", "--db", str(store), "--cache", str(cache)]) == 2
    err = capsys.readouterr().err
    assert err.startswith("genokeeper explain: ") and "scripts/bootstrap.sh" in err
    assert len(err.splitlines()) == 1
    missing = tmp_path / "nowhere.duckdb"
    assert main(["explain", "--db", str(missing), "--dry-run"]) == 2
    assert str(missing) in capsys.readouterr().err
    assert not cache.exists()


def test_parse_drops_one_json_fence() -> None:
    answer = {"title": "Заголовок", "text": "Текст.", "cites": ["clinvar:1"]}
    fenced = f"```json\n{json.dumps(answer, ensure_ascii=False)}\n```\n"
    assert parse(fenced, ALLOWED) == Explanation(model=MODEL, **answer)


WATCH_REASON = "screening result, needs confirmation: borderline, indeterminate"
STAGE3_ROWS = [
    Row(
        "expansionhunter:HTT",
        kind="watch",
        gene="HTT",
        level=None,
        claim={"schema": "genomelab.claim/1", "type": "repeat_expansion"},
        reason=WATCH_REASON,
        gene_call={"diplotype": "CAG 17/25", "phenotype": "borderline"},
    ),
    Row(
        "expansionhunter:DMPK",
        kind="non_finding",
        gene="DMPK",
        level=None,
        claim={"schema": "genomelab.claim/1", "type": "repeat_expansion"},
    ),
]


def test_explain_asks_for_a_stage3_watch_item_as_a_watch_item(
    store: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A stage-3 watch item reaches neither the feed nor `query`'s findings, so `explain`
    asks for it apart, told it is a watch item, never a finding, in either language; a
    stage-3 non-finding is not asked for (its call and stored reason say it), nor is a
    watch of another source or one at a variant."""
    other = {"schema": "genomelab.claim/1", "type": "x"}
    with connect(store) as con:
        seed(con, STAGE3_ROWS)
        seed(
            con,
            [
                Row("clinvar:3", kind="watch", gene="TTN", pos=1003),
                Row("hhv6:ici", kind="watch", gene="U94", level=None, claim=other),
                Row("expansionhunter:ATN1", kind="watch", gene="ATN1", pos=1004,
                    claim=other),
            ],
        )  # fmt: skip
        for prefix in ("expansionhunter", "hhv6"):
            con.execute(
                "UPDATE statement SET source = ? WHERE statement_id LIKE ?",
                [prefix, f"{prefix}:%"],
            )
    lab = _lab(tmp_path, monkeypatch)
    _medlineplus(lab / "medlineplus" / "20261020" / MEDLINEPLUS_FILE)
    for lang in LANGUAGES:
        sent = Recorder()
        monkeypatch.setattr(explainer, "ask_model", sent)
        cache = str(tmp_path / f"e-{lang}")
        command = ["explain", "--db", str(store), "--cache", cache, "--lang", lang]
        assert main(command) == 0
        capsys.readouterr()
        asked = {_document(p)["finding"]["id"]: p for p in sent.prompts}
        assert set(asked) == {
            "clinvar:1",
            "clinvar:2",
            "pharmcat:CYP2D6",
            "expansionhunter:HTT",
        }
        watch = asked.pop("expansionhunter:HTT")
        assert watch.index(explainer.WATCH_NOTE) < watch.index(
            "The finding and its sources:"
        )
        assert _document(watch)["finding"]["kind"] == "watch"
        for text in asked.values():
            assert explainer.WATCH_NOTE not in text
            assert "kind" not in _document(text)["finding"]


def test_a_disputed_claim_is_explained_as_disputed(tmp_path: Path) -> None:
    with connect(tmp_path / "x.duckdb") as con:
        seed(con, [Row("clinvar:1", validity="limited")])
        (finding,) = explainer.to_explain(con, RUN)
    assert explainer.DISPUTED_NOTE not in prompt(finding, [])
    finding["claim"]["disputed"] = "ClinGen disputes it"
    asked = prompt(finding, [])
    assert explainer.DISPUTED_NOTE in asked and "ClinGen disputes it" in asked


def test_a_score_for_a_blood_test_is_explained_as_none(tmp_path: Path) -> None:
    """Its prompt forbids a verdict on the blood value and does not hold which end is
    unfavourable, which would invite one ("you tend to run low")."""
    claim = {"type": "pgs", "condition": "vitamin D", "unfavourable": "low"}
    prompts = {}
    for marked in (False, True):
        with connect(tmp_path / f"{marked}.duckdb") as con:
            lab = {"lab_test": True} if marked else {}
            seed(con, [Row("pgsc_calc:PGS000882", claim=claim | lab)])
            (finding,) = explainer.to_explain(con, RUN)
        prompts[marked] = prompt(finding, grounding(finding, None))
    assert explainer.LAB_NOTE in prompts[True]
    assert "unfavourable" not in prompts[True]
    assert explainer.LAB_NOTE not in prompts[False]
    assert "unfavourable" in prompts[False]


@pytest.mark.parametrize(
    ("gene", "count", "ci", "reads", "says"),
    [
        ("HTT", 45, (42, 48), 3, "expanded"),  # an expanded size on too few reads
        ("HTT", 37, (37, 37), 20, "reduced penetrance"),
        ("FXN", 60, (58, 62), 2, "expanded"),  # under carrier, class pathogenic
    ],
)
def test_the_watch_note_never_contradicts_a_watch_items_reason(
    tmp_path: Path,
    gene: str,
    count: int,
    ci: tuple[int, int],
    reads: int,
    says: str,
) -> None:
    """A watch item is worded from its stored reason, which can say "expanded" or "reduced
    penetrance" (or SMN1's "possible silent carrier"): the note bans only settled wording,
    so the prompt never forbids what its own facts say."""
    locus = load_grading().repeats.loci[gene]
    call = RepeatCall(
        locus.variant_id,
        (Allele(17, (17, 17), 20, 0, 0), Allele(count, ci, reads, 0, 0)),
        30.0,
        False,
        150,
    )
    graded = grade(locus, call, male=True, x_dosage=None, min_allele_reads=4,
                   min_spanning=3)  # fmt: skip
    assert graded.kind is Kind.WATCH and graded.reason is not None
    assert says in graded.reason
    claim = {"schema": "genomelab.claim/1", "type": "repeat_expansion"}
    with connect(tmp_path / "store.duckdb") as con:
        seed(con, [Row(f"expansionhunter:{gene}", kind="watch", gene=gene, level=None,
                       claim=claim, reason=graded.reason)])  # fmt: skip
        con.execute("UPDATE statement SET source = 'expansionhunter'")
        (watch,) = explainer.watch_items(con, RUN)
    text = prompt(watch, grounding(watch, None))
    assert _document(text)["finding"]["validity"]["reason"] == graded.reason
    note = explainer.WATCH_NOTE
    assert "from its validity reason" in note
    # Whatever the note forbids, it forbids as settled, never the reason's own words.
    ban = " ".join(note[note.index("never") :].split())
    assert ban.startswith("never word it as settled")
    for term in ("expan", "carrier", "penetrance"):
        assert term not in ban.split("settled", 1)[0]


SONNET = "claude-sonnet-5-5"


@pytest.mark.parametrize(
    ("lang", "pinned"),
    [
        ("en", "66ef7ffe8c4309d4699bab94e2ede92cc9c115f8add028b5c0d1aa086d2fdd7a"),
        ("ru", "1ec9c503d533adc1ad7848692d87099cee9f99059ea9b5b1385d39dee5bd323c"),
    ],
)
def test_the_plain_keys_are_the_base_commits(
    findings: dict[str, dict[str, Any]],
    medlineplus: MedlinePlus,
    lang: Language,
    pinned: str,
) -> None:
    """`--tone plain`, the default, keeps its prompts' bytes: keys computed on cef4868
    (English) and 5e34c01 (Russian), so the user's cached explanations still hit."""
    f = findings["clinvar:1"]
    text = prompt(f, grounding(f, medlineplus), lang=lang, tone="plain")
    assert cache_key(text) == cache_key(text, MODEL) == pinned


def test_the_engaging_tone_asks_for_a_gist_and_caches_it(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus, tmp_path: Path
) -> None:
    answer = {"title": "T.", "text": "X.", "cites": ["clinvar:1"]}
    for text in (json.dumps({**answer, "gist": "G."}), json.dumps(answer)):
        assert parse(text, ALLOWED) == Explanation("T.", "X.", ["clinvar:1"], MODEL)
    assert parse(
        json.dumps({**answer, "gist": " "}), ALLOWED, tone="engaging"
    ) == parse(json.dumps(answer), ALLOWED)
    gisted = Recorder(lambda p: json.dumps({**answer, "gist": "You likely X."}))
    f, cache = findings["clinvar:1"], tmp_path / "e"
    assert explain([f], medlineplus, cache, gisted, tone="engaging")["written"] == 1
    assert '"gist"' in gisted.prompts[0]
    found = lookup(f, medlineplus, cache, tone="engaging")
    assert found is not None and found.gist == "You likely X."


@pytest.mark.parametrize("lang", LANGUAGES)
def test_the_engaging_tone_has_its_own_prompt_and_key(
    findings: dict[str, dict[str, Any]], medlineplus: MedlinePlus, lang: Language
) -> None:
    f = findings["clinvar:1"]
    sources = grounding(f, medlineplus)
    plain, engaging = (
        prompt(f, sources, lang=lang, tone=t) for t in ("plain", "engaging")
    )
    assert _document(engaging) == _document(plain)
    assert "surprising" in engaging and "surprising" not in plain
    assert 'addressing them as "' in engaging and "only from the sources" in engaging
    assert "no diagnosis, no dose and no drug choice" in engaging
    assert cache_key(engaging) != cache_key(plain)


def test_filters_pick_findings_and_drop_watch_items(
    store: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    with connect(store) as con:
        seed(con, [*STAGE3_ROWS, Row("clinvar:3", pos=1003, level="low",
                                     validity="limited")])  # fmt: skip
        con.execute("UPDATE statement SET source = 'expansionhunter'"
                    " WHERE statement_id LIKE 'expansionhunter:%'")  # fmt: skip
    lab = _lab(tmp_path, monkeypatch)
    _medlineplus(lab / "medlineplus" / "20261020" / MEDLINEPLUS_FILE)
    command = ["explain", "--db", str(store), "--cache", str(tmp_path / "e")]

    def asked(*argv: str) -> set[str]:
        assert main([*command, "--dry-run", *argv]) == 0
        return set(re.findall(r"^--- (\S+)$", capsys.readouterr().out, re.MULTILINE))

    every = {"clinvar:1", "clinvar:2", "clinvar:3", "pharmcat:CYP2D6"}
    assert asked() == every | {"expansionhunter:HTT"}
    assert asked("--min-reliability", "low") == every
    assert asked("--min-validity", "moderate") == every - {"clinvar:3"}
    assert asked("--min-reliability", "medium") == every - {"clinvar:3"}


def test_the_model_reaches_the_call_the_key_and_the_entry_and_the_cost_is_summed(
    store: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    lab = _lab(tmp_path, monkeypatch)
    _medlineplus(lab / "medlineplus" / "20261020" / MEDLINEPLUS_FILE)
    argvs: list[list[str]] = []
    names = ("input", "output", "cache_read_input", "cache_creation_input")
    usage = {f"{name}_tokens": n for n, name in enumerate(names, 1)}

    def run(argv: list[str], **kwargs: Any) -> subprocess.CompletedProcess[str]:
        argvs.append(argv)
        answer = {"title": "T.", "text": "X.", "cites": [_own_id(kwargs["input"])]}
        result = {**RESULT, "result": json.dumps(answer), "usage": usage}
        return subprocess.CompletedProcess(argv, 0, json.dumps(result), "")

    monkeypatch.setattr(subprocess, "run", run)
    cache = tmp_path / "e"
    command = ["explain", "--db", str(store), "--cache", str(cache), "--model", SONNET]
    assert main(command) == 0
    assert len(argvs) == 3 and all(a[a.index("--model") + 1] == SONNET for a in argvs)
    assert capsys.readouterr().out.splitlines()[-4:] == [
        "calls: 3 made, 0 from the cache",
        "cost: $0.0300",  # RESULT's 0.01 each
        "tokens: 3 input, 6 output, 9 cache read, 12 cache creation",
        # A style the environment does not set: the run says what shows its texts.
        (
            "the dashboard and refresh --explain use these only with"
            f" GENOKEEPER_MODEL={SONNET} GENOKEEPER_TONE=plain set"
        ),
    ]
    f, summaries = _findings(store)["clinvar:1"], newest_medlineplus(lab)
    text = prompt(f, grounding(f, summaries))
    assert not (cache / f"{cache_key(text)}.json").exists()
    assert json.loads((cache / f"{cache_key(text, SONNET)}.json").read_text()) == {
        "title": "T.", "text": "X.", "cites": ["clinvar:1"], "model": SONNET
    }  # fmt: skip
    found = lookup(f, summaries, cache, model=SONNET)
    assert found is not None and lookup(f, summaries, cache) is None
    # The model set once in the environment: a later, filtered run (as `refresh --explain`
    # runs, with no option) pays for nothing it already has.
    monkeypatch.setenv("GENOKEEPER_MODEL", SONNET)
    assert main([*command[:-2], "--min-reliability", "low"]) == 0
    assert capsys.readouterr().out.splitlines()[-3:-1] == [
        "calls: 0 made, 3 from the cache",
        "cost: $0.0000",
    ]
    assert len(argvs) == 3


def test_the_style_is_an_option_else_the_environment_else_the_default(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    assert style() == (MODEL, "plain")
    monkeypatch.setenv("GENOKEEPER_MODEL", "claude-sonnet-5-5")
    monkeypatch.setenv("GENOKEEPER_TONE", "engaging")
    assert style() == ("claude-sonnet-5-5", "engaging")
    assert style("claude-haiku-5-5", "plain") == ("claude-haiku-5-5", "plain")
    monkeypatch.setenv("GENOKEEPER_TONE", "lively")
    with pytest.raises(ValueError, match="unknown tone 'lively'"):
        style()
