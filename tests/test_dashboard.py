"""The dashboard's data is the query's: one view per filter combination, the findings once.
Its page keeps every source text as data, under a CSP pinned to the inlined script and style."""

import base64
import hashlib
import html
import json
import re
import shutil
import subprocess
from dataclasses import replace
from datetime import UTC, datetime
from importlib.resources import files
from itertools import product
from pathlib import Path
from typing import Any
from unittest.mock import ANY
from urllib.parse import quote

import duckdb
import pytest
from fixtures import snapshots_mini as sm
from fixtures.medlineplus_mini import condition, gene, write_medlineplus
from fixtures.store_mini import RUN, TOOLS, Row, seed

from genokeeper import dashboard, refresh_log
from genokeeper.align import MEASURED_ON
from genokeeper.calls import OLDER_SCALE, OLDER_SCALE_NOTE
from genokeeper.carrier import (
    NOT_COVERED,
    SCREENS,
    assessed_sources,
    load_mechanisms,
    not_covered,
)
from genokeeper.changes import NO_BASE, report
from genokeeper.cli import main
from genokeeper.config import DEMO_MARKER, Paths
from genokeeper.dashboard import payload, render
from genokeeper.evidence.clinvar import DOMINANT_NOTE
from genokeeper.evidence.medlineplus import MEDLINEPLUS_FILE, load_medlineplus
from genokeeper.explain import MODEL, Explanation, explain, lookup, watch_items
from genokeeper.history import Change, diff, kind_of, states, trusted_ids
from genokeeper.insertions import INSERTION_WORDING
from genokeeper.lang import LANGUAGES, Language
from genokeeper.query import Filters, open_store, query
from genokeeper.refresh_log import RefreshRecord, SourceOutcome, SourceStatus
from genokeeper.sources.cnv import LARGE_WORDING
from genokeeper.sources.deletions import DELETION_WORDING
from genokeeper.sources.gwas import GWAS_TOOL
from genokeeper.sources.paralogs import GBA_REASON, LPA_REASON, RHD_NOTE
from genokeeper.sources.repeats import POSSIBLE_ABOVE
from genokeeper.store.db import Level, Topic, Validity, connect, export_snapshot

PGX_CLAIM = {"schema": "genomelab.claim/1", "type": "pharmcat_gene", "drugs": []}
GENE_CALL = {
    "diplotype": "*1/*2",
    "phenotype": "Intermediate Metabolizer",
    "activity_score": 1.5,
    "callers": {"BCyrius": "*1/*2", "Aldy": "*1/*2"},
    "agreed": True,
    "level": "high",
    "warnings": [],
}
NOCALL = "genotype unknown: nocall"
NO_CACHE = Path(__file__).parent / "no-explanations"

# Findings across levels, validities and topics, a gene result, a chrX and a chrM row, and
# two unassessed claims (a NoCall site, a gene without a gene call).
ROWS = [
    Row("clinvar:1", rsid="rs1", pos=1001, actionable=True),
    Row("clinvar:2", level="medium", validity="moderate", pos=1002, topic="carrier"),
    Row("clinvar:3", level="low", validity="limited", pos=1003),
    Row("clinvar:4", validity="conflicting", pos=1004, topic="carrier"),
    Row("clinvar:5", gene="DMD", chrom="chrX", gt="1", validity="moderate"),
    Row(
        "clinvar:6",
        gene="MT-ND4",
        chrom="chrM",
        gt="1",
        level="medium",
        warnings=["heteroplasmy at level 0.23"],
    ),
    Row(
        "pharmcat:CYP2D6",
        gene="CYP2D6",
        level=None,
        topic="drugs",
        gene_call=GENE_CALL,
        claim=PGX_CLAIM,
    ),
    Row(
        "clinvar:7",
        kind="unassessed",
        level="low",
        dosage="unknown",
        pos=1007,
        warnings=[NOCALL],
    ),
    Row(
        "pharmcat:CYP2C19",
        kind="unassessed",
        gene="CYP2C19",
        level=None,
        topic="drugs",
        claim=PGX_CLAIM,
    ),
]

NONE_ASSESSED = "none among what this run assessed"


@pytest.fixture
def con(tmp_path: Path) -> duckdb.DuckDBPyConnection:
    con = connect(tmp_path / "genomelab.duckdb")
    seed(con, ROWS)
    return con


def _one(page: str, tag: str) -> str:
    """The text of the page's one `<tag>` element, which the page writes without attributes."""
    parts = page.split(f"<{tag}>")
    assert len(parts) == 2, f"{len(parts) - 1} <{tag}> elements"
    return parts[1].split(f"</{tag}>", 1)[0]


def test_every_view_is_the_query(con: duckdb.DuckDBPyConnection) -> None:
    data = payload(con, None, NO_CACHE)
    combinations = list(product(Level, Validity, (None, *Topic)))
    assert len(data["views"]) == len(combinations)
    for reliability, validity, topic in combinations:
        result = query(
            con,
            None,
            Filters(topic=topic, min_reliability=reliability, min_validity=validity),
        )
        assert data["views"][f"{reliability}|{validity}|{topic or ''}"] == {
            "findings": [f["id"] for f in result.findings],
            "hidden": result.hidden,
            "unassessed": result.unassessed,
            "closed": {"hidden": {}, "unassessed": {"total": 0, "by_gene": {}}},
        }


def test_items_hold_every_finding_once(con: duckdb.DuckDBPyConnection) -> None:
    data = payload(con, None, NO_CACHE)
    loosest = query(
        con, None, Filters(min_reliability=Level.LOW, min_validity=Validity.CONFLICTING)
    )
    assert (data["run_id"], data["versions"]) == (RUN, TOOLS)
    assert [
        {
            k: v
            for k, v in item.items()
            if k
            not in (
                "explanations",
                "better_test",
                "diseases",
                "copies_mean",
                "search",
                "behind",
            )
        }
        for item in data["items"].values()
    ] == loosest.findings
    assert not any(item["explanations"] for item in data["items"].values())
    assert {i for view in data["views"].values() for i in view["findings"]} == set(
        data["items"]
    )
    assert {item["kind"] for item in data["items"].values()} == {"finding"}


def test_default_view_is_the_spec_default(con: duckdb.DuckDBPyConnection) -> None:
    data = payload(con, None, NO_CACHE)
    assert data["default"] == "medium|moderate|"
    assert data["default"] in data["views"]


def _sha256(text: str) -> str:
    return base64.b64encode(hashlib.sha256(text.encode()).digest()).decode()


def _resource(name: str) -> str:
    folder = files("genokeeper").joinpath("resources", "dashboard")
    return folder.joinpath(name).read_text(encoding="utf-8")


def test_csp_first_in_head(con: duckdb.DuckDBPyConnection) -> None:
    _assert_csp_first(render(payload(con, None, NO_CACHE)))


def _assert_csp_first(page: str) -> None:
    csp = re.match(
        r'<meta http-equiv="Content-Security-Policy" content="([^"]*)">',
        page.split("<head>", 1)[1].lstrip(),
    )
    assert csp is not None
    script, style = _one(page, "script"), _one(page, "style")
    assert (script, style) == (dashboard.script(), _resource("dashboard.css"))
    assert csp[1] == (
        f"default-src 'none'; script-src 'sha256-{_sha256(script)}';"
        f" style-src 'sha256-{_sha256(style)}'"
    )


def _outside_data(page: str) -> str:
    return re.sub(
        r'<script type="application/json" id="data">.*?</script>',
        "",
        page,
        flags=re.DOTALL,
    )


def test_banner_shown_as_text(con: duckdb.DuckDBPyConnection) -> None:
    """The banner is text: a `<details>` strip, its summary first, then its paragraphs,
    every string escaped once, the CSP still the inlined script's and style's."""
    banner = ["Summary <script>alert(1)</script>", "One & two.", "<b>Three</b>"]
    page = render(payload(con, None, NO_CACHE), banner)
    _assert_csp_first(page)
    assert page.count("&lt;script&gt;alert(1)&lt;/script&gt;") == 1
    assert "<script>alert" not in page and "<b>Three" not in page
    assert (
        '<details class="frame-note" lang="en"><summary>Summary &lt;script&gt;alert(1)'
        "&lt;/script&gt;</summary><p>One &amp; two.</p><p>&lt;b&gt;Three&lt;/b&gt;</p>"
        "</details>"
    ) in page


def test_no_banner_page_unchanged(con: duckdb.DuckDBPyConnection) -> None:
    """Without a banner the page is today's: the slot adds its one element and nothing
    else, and no strip outside the data."""
    data = payload(con, None, NO_CACHE)
    page = render(data)
    assert render(data, None) == render(data, ()) == page
    strip = (
        '<details class="frame-note" lang="en"><summary>S</summary><p>P</p></details>'
    )
    with_banner = render(data, ["S", "P"])
    assert with_banner.count(strip) == 1
    assert with_banner.replace(strip, "", 1) == page
    assert 'frame-note" lang' not in _outside_data(page)


INTENDED_USE = {
    "en": (
        "Research and educational use only. Not intended for diagnosis, prevention,"
        " prediction, prognosis or treatment; not a medical device, not CE-marked."
        " Confirm any result in a clinical laboratory."
    ),
    "ru": (
        "Только для исследований и обучения. Не предназначено для диагностики,"
        " профилактики, предсказания, прогноза или лечения; не медицинское изделие,"
        " без маркировки CE. Любой результат подтвердите в клинической лаборатории."
    ),
}


@pytest.mark.parametrize("lang", LANGUAGES)
def test_page_states_its_intended_use(
    con: duckdb.DuckDBPyConnection, lang: Language
) -> None:
    """Every page, with a banner or none, says above its heading, as fixed text and not in
    the folded banner, that it is for research and education only."""
    line = f'<p class="intended-use" id="intended-use">{html.escape(INTENDED_USE[lang])}</p>'
    data = payload(con, None, NO_CACHE, lang=lang)
    for page in (render(data), render(data, ["S", "P"])):
        shown = _outside_data(page)
        assert shown.count(line) == 1
        assert (
            shown.index("</details>" if 'frame-note" lang' in shown else "<main")
            < shown.index(line)
            < shown.index("<h1 ")
        )


CALLS_NOTE = {
    "en": (
        "Built from a VCF called by DeepVariant <1.10.0> outside genokeeper. Genotypes"
        " carry no measured error rate, and results that need reads are not assessed."
    ),
    "ru": (
        "Построено по VCF, который вне genokeeper получен программой DeepVariant"
        " <1.10.0>. У генотипов нет измеренной вероятности ошибки, а результаты,"
        " которым нужны прочтения, не оценены."
    ),
}


OLDER_SCALE_SAID = {
    "en": OLDER_SCALE_NOTE,
    "ru": (
        "Файл получен без шага машинного обучения DRAGEN. Его оценки уверенности — в"
        " старой шкале, которую genokeeper проверил на одном публичном геноме."
    ),
}


@pytest.mark.parametrize("lang", LANGUAGES)
def test_a_store_built_from_a_vcf_says_so_above_the_heading(
    con: duckdb.DuckDBPyConnection, tmp_path: Path, lang: Language
) -> None:
    """Its line stands between the intended use and the heading, not folded, in the page's
    language; a store built from reads has no such text."""
    page = render(payload(con, None, NO_CACHE, lang=lang))
    assert (
        page.index("</p>") < page.index('<p class="frame-note" id="calls-note"></p>')
    ) and page.index('id="calls-note"') < page.index("<h1 ")

    def note(**tools: str) -> str:
        said = json.dumps({**TOOLS, **tools})
        con.execute("UPDATE run SET tools = ?", [said])
        data = payload(con, None, NO_CACHE, lang=lang)
        return _rendered(data, tmp_path)["calls-note"]["text"]

    caller = {"calls_from": "DeepVariant <1.10.0>"}
    assert note() == ""
    assert note(**caller) == CALLS_NOTE[lang]
    older = note(**caller, calls_scale=OLDER_SCALE)
    assert older == f"{CALLS_NOTE[lang]} {OLDER_SCALE_SAID[lang]}"


@pytest.mark.parametrize("lang", LANGUAGES)
def test_a_run_of_another_depth_says_so_once(
    con: duckdb.DuckDBPyConnection, tmp_path: Path, lang: Language
) -> None:
    noted = {"other_depth": "90 vs 85-120", "rates_from_linux": "cnv"}
    tools = json.dumps({**TOOLS, **noted})
    con.execute("UPDATE run SET tools = ?", [tools])
    data = payload(con, None, NO_CACHE, lang=lang)
    text = dashboard.messages(lang)["other_depth_note"]
    said = str(text).replace("{ours}", "90").replace("{measured}", "85-120")
    assert "{" not in said
    said += f" {dashboard.messages(lang)['linux_rates_note']}"
    assert _rendered(data, tmp_path)["calls-note"]["text"] == said


def test_an_illumina_run_s_rates_name_its_sequencer(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    seed(con, RESULT_ROWS)
    for platform, machine in MEASURED_ON.items():
        tools = json.dumps({**TOOLS, "platform": platform})
        con.execute("UPDATE run SET tools = ?", [tools])
        data = {**payload(con, None, NO_CACHE), "default": "low|conflicting|"}
        shown = _rendered(data, tmp_path, actions=OPEN_TOPIC)
        text = shown["topic"]["text"] + shown["feed"]["text"]
        assert f"(measured on GIAB reference samples, {machine})" in text


def test_written_dashboard_states_its_intended_use(
    con: duckdb.DuckDBPyConnection, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    con.close()
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    out = tmp_path / "reports" / "dashboard.html"
    db = str(tmp_path / "genomelab.duckdb")
    assert (
        main(["dashboard", "--db", db, "--cache", str(NO_CACHE), "--out", str(out)])
        == 0
    )
    assert INTENDED_USE["en"] in _outside_data(out.read_text(encoding="utf-8"))


def test_hostile_text_stays_data(con: duckdb.DuckDBPyConnection) -> None:
    hostile = "</script><img src=x onerror=alert(1)>"
    seed(con, [Row("clinvar:9", gene="<b>X</b>", condition=hostile, pos=1009)])
    data = payload(con, None, NO_CACHE)
    page = render(data)
    assert "</script><img" not in page and "<b>X" not in page and "<b>x" not in page
    [text] = re.findall(
        r'<script type="application/json" id="data">(.*?)</script>', page, re.DOTALL
    )
    assert json.loads(text) == data
    assert data["items"]["clinvar:9"]["claim"]["condition"] == hostile
    # The search string carries the same markup, lower-cased, and stays escaped too.
    assert hostile in data["items"]["clinvar:9"]["search"]
    assert "<b>x</b>" in data["items"]["clinvar:9"]["search"]


def test_script_builds_no_markup_from_strings() -> None:
    script = dashboard.script()
    for sink in (
        "innerHTML",
        "outerHTML",
        "insertAdjacentHTML",
        "document.write",
        "eval(",
        "new Function",
    ):
        assert sink not in script


def test_dashboard_command_writes_the_page(
    con: duckdb.DuckDBPyConnection,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    con.close()
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    out = tmp_path / "reports" / "dashboard.html"
    db = str(tmp_path / "genomelab.duckdb")
    cache = str(NO_CACHE)
    assert main(["dashboard", "--db", db, "--cache", cache, "--out", str(out)]) == 0
    assert '<script type="application/json" id="data">' in out.read_text(
        encoding="utf-8"
    )
    assert list(out.parent.iterdir()) == [out]
    # No MedlinePlus file at all: the page is built, with one warning naming the lab.
    [warning] = capsys.readouterr().err.splitlines()
    assert str(tmp_path / "lab") in warning and "scripts/bootstrap.sh" in warning


def test_dashboard_command_refuses_missing_store(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    missing = tmp_path / "nowhere.duckdb"
    out = tmp_path / "dashboard.html"
    assert main(["dashboard", "--db", str(missing), "--out", str(out)]) == 2
    [err] = capsys.readouterr().err.splitlines()
    assert err.startswith("genokeeper dashboard: ") and str(missing) in err
    assert not out.exists() and not missing.exists()


# --- slice 1c: explanations on the page ----------------------------------------------------

HOSTILE_EXPLANATION = "</script><img src=x onerror=alert(1)> и <b>X</b>"


def _page_data(page: str) -> dict[str, Any]:
    [text] = re.findall(
        r'<script type="application/json" id="data">(.*?)</script>', page, re.DOTALL
    )
    return json.loads(text)


def _explained(
    con: duckdb.DuckDBPyConnection,
    tmp_path: Path,
    text: str = "Объяснение.",
    title: str | None = None,
) -> tuple[Path, Path]:
    """A lab's MedlinePlus file, and a cache `explain` filled through a stub `Ask`
    that answers `text` (headed `title`, or `text` again) citing each finding's own
    source."""
    ghr = write_medlineplus(
        tmp_path / "lab" / "medlineplus" / "20261020" / MEDLINEPLUS_FILE,
        gene("BRCA1", "The BRCA1 gene makes a protein."),
        condition("hboc", "Hereditary breast ovarian cancer", "A condition."),
    )
    cache = tmp_path / "explanations"
    findings = list(payload(con, None, NO_CACHE)["items"].values())

    def ask(prompt: str) -> str:
        own = re.search(r'"id": "([^"]+)"', prompt[prompt.index("\n{\n") :])
        assert own is not None
        answer = {"title": title or text, "text": text, "cites": [own[1]]}
        return json.dumps(answer, ensure_ascii=False)

    assert explain(findings, load_medlineplus(ghr), cache, ask)["written"] == len(
        findings
    )
    return ghr, cache


def test_cached_explanation_shown(
    con: duckdb.DuckDBPyConnection,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    ghr, cache = _explained(con, tmp_path)
    medlineplus = load_medlineplus(ghr)
    data = payload(con, None, cache, medlineplus)
    assert data["items"]["clinvar:1"]["explanations"]["en"] == {
        "title": "Объяснение.",
        "text": "Объяснение.",
        "cites": ["clinvar:1"],
        "model": MODEL,
    }
    # The command finds the lab's MedlinePlus and the cache, so the keys match.
    con.close()
    monkeypatch.setenv("GENOKEEPER_HOME", str(ghr.parents[2]))
    out = tmp_path / "dashboard.html"
    db = str(tmp_path / "genomelab.duckdb")
    assert (
        main(["dashboard", "--db", db, "--cache", str(cache), "--out", str(out)]) == 0
    )
    assert _page_data(out.read_text(encoding="utf-8")) == data
    # A MedlinePlus file that does not parse: a warning, and the page built without the
    # explanations it grounded, keeping one whose sources did not change.
    ghr.write_text("<html>maintenance</html>", encoding="utf-8")
    assert (
        main(["dashboard", "--db", db, "--cache", str(cache), "--out", str(out)]) == 0
    )
    assert str(ghr) in capsys.readouterr().err
    items = _page_data(out.read_text(encoding="utf-8"))["items"]
    assert items["clinvar:1"]["explanations"] == {}
    assert items["pharmcat:CYP2D6"]["explanations"]["en"]["cites"] == [
        "pharmcat:CYP2D6"
    ]


def test_stale_explanation_not_shown(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """An explanation is shown while its sources' text stands, across a new release of
    them, and not once the claim's text changed."""
    ghr, cache = _explained(con, tmp_path)
    medlineplus = load_medlineplus(ghr)
    finding = payload(con, None, NO_CACHE)["items"]["clinvar:1"]
    assert lookup(finding, medlineplus, cache) is not None
    newer = {**finding, "sources": [{**finding["sources"][0], "version": "20261101"}]}
    assert lookup(newer, medlineplus, cache) is not None
    reworded = {**finding, "claim": {**finding["claim"], "condition": "Another"}}
    assert lookup(reworded, medlineplus, cache) is None


def test_hostile_explanation_stays_data(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    ghr, cache = _explained(con, tmp_path, HOSTILE_EXPLANATION)
    medlineplus = load_medlineplus(ghr)
    data = payload(con, None, cache, medlineplus)
    page = render(data)
    assert "</script><img" not in page and "<b>X" not in page
    assert _page_data(page) == data
    explanation = data["items"]["clinvar:1"]["explanations"]["en"]
    assert explanation["title"] == explanation["text"] == HOSTILE_EXPLANATION


def test_item_search_text(con: duckdb.DuckDBPyConnection, tmp_path: Path) -> None:
    """The page's search string: the query's `--text` fields and the explanation's
    words, lower-cased, with ClinVar's `_` read as a space."""
    warfarin = {**PGX_CLAIM, "drugs": [{"drug": "Warfarin", "source": "CPIC"}]}
    seed(
        con,
        [
            Row("clinvar:9", condition="Hereditary_hemochromatosis", pos=1009),
            Row(
                "pharmcat:CYP2C9",
                gene="CYP2C9",
                level=None,
                topic="drugs",
                gene_call=GENE_CALL,
                claim=warfarin,
            ),
        ],
    )
    ghr, cache = _explained(
        con, tmp_path, "Наследственный Гемохроматоз.", "Избыток железа"
    )
    items = payload(con, None, cache, load_medlineplus(ghr))["items"]
    assert "hereditary hemochromatosis" in items["clinvar:9"]["search"]
    assert "warfarin" in items["pharmcat:CYP2C9"]["search"]
    assert "избыток железа" in items["clinvar:9"]["search"]
    assert "наследственный гемохроматоз." in items["clinvar:9"]["search"]


# --- stage 4: the Changes tab --------------------------------------------------------------

D1, D2, D3 = sm.run_id(1), sm.run_id(2), sm.run_id(3)
ANALYSER = "a" * 64
PUBMED = "https://pubmed.ncbi.nlm.nih.gov/"
CLINPGX = "https://www.clinpgx.org/clinicalAnnotation/"
T0 = datetime(2026, 10, 3, 13, 0, tzinfo=UTC)


def _vid(pos: int) -> str:
    return f"GRCh38:chr17:{pos}:C:T"


def _at(sid: str, pos: int, **kw: Any) -> dict[str, Any]:
    return sm.statement(sid, vid=_vid(pos), **kw)


def _snapshot(
    con: duckdb.DuckDBPyConnection,
    root: Path,
    rid: str,
    clinvar: str,
    statements: list[dict[str, Any]],
    calls: list[dict[str, Any]],
    gene_calls: list[dict[str, Any]],
) -> None:
    tools = {"clinvar": clinvar, "analyser": ANALYSER}
    inputs = {"clinvar38": sm.file(f"cv{clinvar}"), "gwas": sm.file(f"gw{clinvar}")}
    sm.fill(con, rid, sm.started(rid), tools, inputs, statements, calls, gene_calls)
    export_snapshot(con, rid, root)


def _history(reports: Path) -> None:
    """A store at `reports/genomelab.duckdb` holding three runs, each exported to
    `reports/snapshots/`: from D1 to D3 a statement enters, leaves (by validity, by
    reliability, by its gene call, by going, by becoming a non-finding), moves, appears
    below the line, changes a detail, merges its ClinVar ID, and a GWAS row appears."""
    unchanged = [_at("clinvar:1", 1001), _at("clinvar:10", 1010, kind="watch")]
    unchanged_calls = [sm.call(_vid(1001)), sm.call(_vid(1010))]
    gwas = _at(
        "gwas:rs1-T:EFO_1",
        1011,
        gene="PPARG",
        rsid="rs1",
        source="gwas_catalog",
        topic="research",
    )
    early = [
        _at("clinvar:2", 1002, validity="moderate"),
        _at("clinvar:3", 1003, validity="limited"),
        _at("clinvar:4", 1004),
        _at("clinvar:5", 1005),
        _at("clinvar:7", 1007, reason="old reason"),
        _at("clinvar:8", 1008),
        _at("clinvar:9", 1009),
        sm.statement("pharmcat:CYP2D6", vid=None, gene="CYP2D6", source="pharmcat"),
    ]
    late = [
        _at("clinvar:2", 1002, validity="limited"),
        _at("clinvar:3", 1003),
        _at("clinvar:4", 1004),
        _at("clinvar:6", 1006, validity="conflicting"),
        _at("clinvar:7", 1007, reason="new reason"),
        _at("clinvar:8", 1008, kind="non_finding"),
        _at("clinvar:99", 1009, validity="moderate"),
        sm.statement("pharmcat:CYP2D6", vid=None, gene="CYP2D6", source="pharmcat"),
        gwas,
    ]
    calls = [sm.call(_vid(p)) for p in (1002, 1003, 1005, 1006, 1007, 1008, 1009)]
    reports.mkdir(parents=True)
    con = sm.store(reports / "genomelab.duckdb")
    try:
        root = reports / "snapshots"
        _snapshot(
            con,
            root,
            D1,
            "20261001",
            unchanged + early,
            [*unchanged_calls, *calls, sm.call(_vid(1004), level="medium")],
            [sm.gene_call("CYP2D6", level="medium")],
        )
        # D2: the run in between, with the same ClinVar and one reliability moved.
        _snapshot(
            con,
            root,
            D2,
            "20261001",
            unchanged + early,
            [*unchanged_calls, *calls, sm.call(_vid(1004), level="low")],
            [sm.gene_call("CYP2D6", level="medium")],
        )
        _snapshot(
            con,
            root,
            D3,
            "20261101",
            unchanged + late,
            [
                *unchanged_calls,
                *calls,
                sm.call(_vid(1004), level="low"),
                sm.call(_vid(1011)),
            ],
            [sm.gene_call("CYP2D6", level="low")],
        )
    finally:
        con.close()


def _changes(reports: Path, lab: Path) -> dict[str, Any]:
    with open_store(reports / "genomelab.duckdb") as con:
        data = payload(con, None, NO_CACHE, reports=reports, lab=lab)
    return data["changes"]


def test_changes_views_match_history_for_every_threshold_pair(tmp_path: Path) -> None:
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    sm.refreshed(reports, lab, D2, {"clinvar:1": {"litvar": ["1"], "clinvar": []}})
    sm.refreshed(reports, lab, D3, {"clinvar:1": {"litvar": ["1", "2"], "clinvar": []}})
    root = reports / "snapshots"
    changes = _changes(reports, lab)
    assert (changes["run"], changes["default_base"]) == (D3, D2)
    assert list(changes["bases"]) == [D2, D1]
    pairs = list(product(Level, Validity))
    for base, compared in changes["bases"].items():
        found = {c.statement_id: c for c in diff(root, base, D3)}
        before_states, after_states = states(root, base), states(root, D3)
        for sid in ("clinvar:1",):  # the statements D3's refresh lists
            if sid not in found and base == D2:  # D1 lists none: a baseline
                found[sid] = Change(sid, before_states[sid], after_states[sid], (), ())
        listed = {
            sid: c
            for sid, c in found.items()
            if getattr(c.after or c.before, "source", None) != GWAS_TOOL
        }
        assert set(compared["rows"]) == set(listed)
        assert len(compared["views"]) == len(pairs)
        for rel, val in pairs:
            f = Filters(min_reliability=rel, min_validity=val)
            trusted_before = trusted_ids(root, base, f)
            trusted_after = trusted_ids(root, D3, f)
            expected = {
                sid: str(
                    kind_of(
                        c,
                        f,
                        c.before is not None
                        and c.before.statement_id in trusted_before,
                        c.after is not None and sid in trusted_after,
                    )
                )
                for sid, c in listed.items()
            }
            assert compared["views"][f"{rel}|{val}"] == expected, (base, rel, val)
        # The rows are `changes --all`'s at the default filters, with their history.
        document = report(
            reports,
            lab,
            base=base,
            run=None,
            f=Filters(),
            every=True,
            gene=None,
            marker=None,
            text=None,
        )
        assert [
            {k: v for k, v in row.items() if k not in ("history", "source")}
            for row in compared["rows"].values()
        ] == document["changes"]
        assert {row["source"] for row in compared["rows"].values()} == {
            "clinvar",
            "pharmcat",
        }
        [gwas] = [c for c in found.values() if c not in listed.values()]
        assert compared["research"] == [
            {"kind": kind, "causes": list(gwas.causes), "count": n, "closed": 0}
            for kind, n in document["research"].items()
        ]
        assert [c.split("@")[0] for c in gwas.causes] == ["source:gwas"]
    views = changes["bases"][D2]["views"]
    # The oracle discriminates: the thresholds move a statement across the line.
    assert views["medium|moderate"]["clinvar:6"] == "new"
    assert views["low|conflicting"]["clinvar:6"] == "entered"
    assert views["medium|moderate"]["clinvar:2"] == "left"
    assert views["medium|limited"]["clinvar:2"] == "level"
    assert views["medium|moderate"]["clinvar:1"] == "publications"
    assert views["medium|moderate"]["clinvar:8"] == "left"  # became a non-finding
    assert changes["bases"][D1]["views"]["medium|moderate"]["clinvar:4"] == "left"
    assert changes["bases"][D1]["views"]["low|moderate"]["clinvar:4"] == "level"
    # A row's history spans every snapshot up to the run, under its earlier id too.
    rows = changes["bases"][D2]["rows"]
    assert rows["clinvar:99"]["before"]["validity"] == "strong"
    assert rows["clinvar:99"]["history"] == [
        {
            "run": rid,
            "date": f"2026-10-0{day}",
            "kind": "finding",
            "validity": validity,
            "level": "high",
        }
        for day, rid, validity in (
            (1, D1, "strong"),
            (2, D2, "strong"),
            (3, D3, "moderate"),
        )
    ]
    assert [h["kind"] for h in rows["clinvar:8"]["history"]] == [
        "finding",
        "finding",
        "non_finding",
    ]
    assert rows["clinvar:8"]["after"]["kind"] == "non_finding"
    assert [h["level"] for h in rows["pharmcat:CYP2D6"]["history"]] == [
        "medium",
        "medium",
        "low",
    ]


def test_level_3_never_enters_change_feed(tmp_path: Path) -> None:
    """The Changes tab counts a new level-3 PharmGKB annotation under research and lists
    no row for it."""
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    reports.mkdir(parents=True)
    research = _at(
        "pharmgkb_research:655384602",
        1002,
        gene="RGS4",
        rsid="rs951439",
        validity="limited",
        source="pharmgkb_research",
        topic="research",
    )
    unchanged = [_at("clinvar:1", 1001)]
    calls = [sm.call(_vid(1001)), sm.call(_vid(1002))]
    con = sm.store(reports / "genomelab.duckdb")
    try:
        root = reports / "snapshots"
        _snapshot(con, root, D1, "20261001", unchanged, calls[:1], [])
        _snapshot(con, root, D2, "20261001", [*unchanged, research], calls, [])
    finally:
        con.close()
    compared = _changes(reports, lab)["bases"][D1]
    assert compared["rows"] == {}
    assert [(r["kind"], r["count"]) for r in compared["research"]] == [("new", 1)]


def test_a_research_score_is_counted_never_listed_on_the_changes_tab(
    tmp_path: Path,
) -> None:
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    reports.mkdir(parents=True)
    research = _at(
        "pgsc_calc:research:PGS002746",
        1002,
        gene=None,
        validity="limited",
        source="pgsc_calc_research",
        topic="research",
    )
    unchanged = [_at("clinvar:1", 1001)]
    calls = [sm.call(_vid(1001)), sm.call(_vid(1002))]
    con = sm.store(reports / "genomelab.duckdb")
    try:
        root = reports / "snapshots"
        _snapshot(con, root, D1, "20261001", unchanged, calls[:1], [])
        _snapshot(con, root, D2, "20261001", [*unchanged, research], calls, [])
    finally:
        con.close()
    compared = _changes(reports, lab)["bases"][D1]
    assert compared["rows"] == {}
    assert [(r["kind"], r["count"]) for r in compared["research"]] == [("new", 1)]


def test_a_panel_variant_is_counted_never_listed_on_the_changes_tab(
    tmp_path: Path,
) -> None:
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    reports.mkdir(parents=True)
    panel = _at(
        f"panelapp:{_vid(1002)}:ENST01",
        1002,
        gene="GENEZ",
        validity="limited",
        source="panelapp",
        topic="research",
    )
    unchanged = [_at("clinvar:1", 1001)]
    calls = [sm.call(_vid(1001)), sm.call(_vid(1002))]
    con = sm.store(reports / "genomelab.duckdb")
    try:
        root = reports / "snapshots"
        _snapshot(con, root, D1, "20261001", unchanged, calls[:1], [])
        _snapshot(con, root, D2, "20261001", [*unchanged, panel], calls, [])
    finally:
        con.close()
    compared = _changes(reports, lab)["bases"][D1]
    assert compared["rows"] == {}
    assert [(r["kind"], r["count"]) for r in compared["research"]] == [("new", 1)]


def test_banner_names_failed_sources_with_their_before(tmp_path: Path) -> None:
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    sources = (
        SourceOutcome("clinvar", "20261001", "20261101", SourceStatus.NEW),
        SourceOutcome("gwas", "2026-10-21", None, SourceStatus.FAILED, "http:503"),
        SourceOutcome("cpic", "20261001", "20261001", SourceStatus.UNCHANGED),
        SourceOutcome("litvar", None, None, SourceStatus.FAILED, "TimeoutError"),
    )
    refresh_log.append(
        lab, RefreshRecord(T0, T0, "partial", sources, D2, None, D3, None)
    )
    changes = _changes(reports, lab)
    assert changes["failed"] == [
        {"name": "gwas", "before": "2026-10-21"},
        {"name": "litvar", "before": None},
    ]
    # Another run's refresh is not this run's banner.
    refresh_log.append(lab, RefreshRecord(T0, T0, "complete", (), D3, None, D2, None))
    assert _changes(reports, lab)["failed"][0]["name"] == "gwas"


def test_a_refresh_that_made_no_run_is_compared_with_itself(tmp_path: Path) -> None:
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    refresh_log.append(lab, RefreshRecord(T0, T0, "complete", (), D2, None, D3, None))
    refresh_log.append(lab, RefreshRecord(T0, T0, "complete", (), D3, None, D3, None))
    changes = _changes(reports, lab)
    assert changes["default_base"] == D3
    assert changes["bases"][D3]["rows"] == {} and list(changes["bases"])[1:] == [D2, D1]


def test_the_changes_head_names_the_source_versions_that_differ(tmp_path: Path) -> None:
    """Each base carries the inputs a source reads whose files differ from it to the run,
    with their releases; the head shows them as dates and the run ids only as tooltips."""
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    with open_store(reports / "genomelab.duckdb") as con:
        data = payload(con, None, NO_CACHE, reports=reports, lab=lab)
    clinvar = {"name": "clinvar38", "before": "20261001", "after": "20261101"}
    gwas = {"name": "gwas", "before": "gw20261001", "after": "gw20261101"}
    for base in (D1, D2):
        assert data["changes"]["bases"][base]["sources"] == [clinvar, gwas]
    page = _rendered(data, tmp_path, "#tab=changes")
    head = page["changes-head"]
    assert head["text"].startswith("Changed: ClinVar 2026-10-01 → 2026-11-01")
    # A row's cause reads its release as the head does.
    assert "ClinVar 2026-11-01" in page["changes"]["text"]
    assert "20261101" not in page["changes"]["text"]
    assert D2 not in head["text"] and D3 not in head["text"]
    assert {D2, D3} <= {node["attrs"]["title"] for node in head["titled"]}


def test_the_changes_tab_opens_on_all_changes_when_none_is_at_the_thresholds(
    tmp_path: Path,
) -> None:
    """Thresholds no hash chose that keep no change open on all of them, saying so; a
    hash's thresholds, or the loosest keeping none either, leave the trusted tier on."""
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    with open_store(reports / "genomelab.duckdb") as con:
        data = payload(con, None, NO_CACHE, reports=reports, lab=lab)
    views = data["changes"]["bases"][D2]["views"]
    views["medium|moderate"] = dict.fromkeys(views["medium|moderate"], "level")
    n = len(data["changes"]["bases"][D2]["rows"])
    tiers = dashboard.messages("en")

    def opened(url_hash: str, *actions: tuple[str, str, str]) -> tuple[str, str]:
        shown = _rendered(data, tmp_path, url_hash, list(actions))
        on = [
            b["text"]
            for b in shown["change-chips"]["buttons"]
            if "on" in b["className"]
        ]
        return on[0], shown["no-base"]["text"]

    every = tiers["tier_all"].replace("{n}", str(n))
    for url_hash, actions in (
        ("#tab=changes", []),
        ("", [("tab-changes", "", "click")]),
    ):
        tier, said = opened(url_hash, *actions)
        assert tier == every and str(n) in said
    # The tab writes back a link that opens it the same way.
    click = [("tab-changes", "", "click")]
    urls = _rendered(data, tmp_path, "", click)["#history"]["urls"]
    assert urls == ["#tab=changes&tier=all"]
    trusted = opened("#tab=changes&rel=1&ev=2")
    assert trusted[0] != every and trusted[1] == ""
    assert opened("#tab=changes&rel=0&ev=0")[1] == ""
    # A link a cell or a tier chip wrote reopens the tier it showed.
    views["medium|strong"] = dict.fromkeys(views["medium|strong"], "level")
    for action, tier in (("matrix/7", every), ("change-chips/0", trusted[0])):
        moved = _rendered(data, tmp_path, "#tab=changes", [(action, "", "click")])
        assert opened(moved["#history"]["urls"][-1])[0] == tier
    # Its count is the page's number.
    rows = data["changes"]["bases"][D2]["rows"]
    row = next(iter(rows.values()))
    rows.update({f"x{i}": {**row, "id": f"x{i}"} for i in range(1000)})
    for view in views.values():
        view.update(dict.fromkeys((f"x{i}" for i in range(1000)), "level"))
    assert f"{n + 1000:,} changes" in opened("#tab=changes")[1]
    views["low|conflicting"] = dict.fromkeys(views["low|conflicting"], "level")
    assert opened("#tab=changes")[0] != every


def test_tab_says_no_base_on_first_snapshot(tmp_path: Path) -> None:
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    reports.mkdir()
    con = sm.store(reports / "genomelab.duckdb")
    _snapshot(
        con,
        reports / "snapshots",
        D1,
        "20261001",
        [_at("clinvar:1", 1001)],
        [sm.call(_vid(1001))],
        [],
    )
    con.close()
    changes = _changes(reports, lab)
    assert changes["run"] == D1
    assert (changes["default_base"], changes["note"], changes["bases"]) == (
        None,
        NO_BASE,
        {},
    )
    # The feed's findings carry their dates from the snapshots.
    with open_store(reports / "genomelab.duckdb") as con:
        items = payload(con, None, NO_CACHE, reports=reports, lab=lab)["items"]
    assert items["clinvar:1"]["dates"] == {
        "first_found": "2026-10-01",
        "last_changed": "2026-10-01",
        "assessment_changed": "2026-10-01",
        "on_or_before": True,
    }


def test_non_digit_pmid_never_reaches_the_payload(tmp_path: Path) -> None:
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    hostile = [
        "123",
        "45x",
        "javascript:alert(1)",
        "١٢٣",
        " 7",
        "8\n",
        "//evil.example",
    ]
    sm.refreshed(reports, lab, D2, {"clinvar:1": {"litvar": [], "clinvar": []}})
    sm.refreshed(
        reports, lab, D3, {"clinvar:1": {"litvar": hostile, "clinvar": hostile[::-1]}}
    )
    with open_store(reports / "genomelab.duckdb") as con:
        data = payload(con, None, NO_CACHE, reports=reports, lab=lab)
    row = data["changes"]["bases"][D2]["rows"]["clinvar:1"]
    assert row["publications"] == {"new": ["123"], "attached_by_lab": ["123"]}
    pmids = [
        pmid
        for compared in data["changes"]["bases"].values()
        for listed in compared["rows"].values()
        for found in listed["publications"].values()
        for pmid in found
    ]
    assert pmids and all(re.fullmatch(r"[0-9]+", pmid) for pmid in pmids)
    page = render(data)
    for text in ("45x", "javascript:alert", "١٢٣", "//evil.example"):
        assert text not in page


def test_page_loads_nothing_from_the_network(tmp_path: Path) -> None:
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    sm.refreshed(reports, lab, D2, {"clinvar:1": {"litvar": ["1"], "clinvar": []}})
    sm.refreshed(
        reports, lab, D3, {"clinvar:1": {"litvar": ["1", "2"], "clinvar": ["3"]}}
    )
    with open_store(reports / "genomelab.duckdb") as con:
        data = payload(con, None, NO_CACHE, reports=reports, lab=lab)
    assert data["changes"]["bases"][D2]["rows"]["clinvar:1"]["publications"]["new"]
    page = render(data)
    js, css = dashboard.script(), _resource("dashboard.css")
    [csp] = re.findall(r'http-equiv="Content-Security-Policy" content="([^"]*)"', page)
    assert csp == (
        f"default-src 'none'; script-src 'sha256-{_sha256(js)}';"
        f" style-src 'sha256-{_sha256(css)}'"
    )
    # Outside the data (which may hold any text, inside application/json), the page's
    # only URLs are the script's PubMed and ClinPGx prefixes.
    outside = re.sub(
        r'<script type="application/json" id="data">.*?</script>',
        "",
        page,
        flags=re.DOTALL,
    )
    assert re.findall(r"https?://[^\"'`\s]*", outside) == [PUBMED, CLINPGX]
    assert re.findall(r"https?://[^\"'`\s]*", js) == [PUBMED, CLINPGX]
    assert "Golos" not in css  # no font the page does not ship
    for url in (PUBMED, CLINPGX):
        [name] = re.findall(rf'const (\w+) = "{re.escape(url)}";', js)
        uses = re.findall(rf"(.{{0,16}})\b{name}\b(.{{0,3}})", js)
        assert len(uses) >= 2
        for before, after in uses:
            assert before.endswith("const ") or (
                before.endswith(".href = ") and after == " + "
            )


def test_write_dashboard_writes_the_page_with_the_tab(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    paths = Paths(
        repo=tmp_path,
        raw=tmp_path / "raw",
        reports=tmp_path / "reports",
        lab=tmp_path / "lab",
    )
    _history(paths.reports)
    out = dashboard.write_dashboard(paths)
    assert out == paths.reports / "dashboard.html"
    data = _page_data(out.read_text(encoding="utf-8"))
    assert data["run_id"] == D3
    assert data["changes"]["default_base"] == D2
    assert data["changes"]["bases"][D2]["views"]["medium|moderate"]["clinvar:3"] == (
        "entered"
    )
    assert not out.with_name(out.name + ".tmp").exists()
    # An older run: its changes compare with the snapshots before it.
    out = dashboard.write_dashboard(paths, D2)
    changes = _page_data(out.read_text(encoding="utf-8"))["changes"]
    assert (changes["run"], list(changes["bases"])) == (D2, [D1])


def _write_check(lab: Path, ran_at: datetime, *sources: dict[str, Any]) -> None:
    (lab / "refresh").mkdir(parents=True, exist_ok=True)
    (lab / "refresh" / "check.json").write_text(
        json.dumps({"ran_at": ran_at.isoformat(), "notified": {}, "sources": sources})
    )


def test_tab_carries_the_check_without_its_age(tmp_path: Path) -> None:
    """The payload holds `ran_at`, what is newer and what failed, never an age: the page
    outlives the check, and the script computes the age when it is viewed."""
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    ran = datetime(2026, 8, 1, 10, tzinfo=UTC)  # months before the page is generated
    newer = {
        "name": "pharmcat",
        "kind": "pinned",
        "upstream": "3.5.0",
        "local": "3.4.0",
        "status": "newer",
        "error": None,
    }
    broken = {**newer, "name": "gwas", "status": "failed", "upstream": None}
    _write_check(lab, ran, newer, broken)
    block = _changes(reports, lab)["check"]
    assert block == {
        "ran_at": ran.isoformat(),
        "newer": [
            {
                "name": "pharmcat",
                "kind": "pinned",
                "local": "3.4.0",
                "upstream": "3.5.0",
            }
        ],
        "failed": ["gwas"],
        "stale_days": 35,
    }
    # No check at all: never ran, not "nothing newer".
    assert _changes(reports, tmp_path / "other")["check"] == {
        "ran_at": None,
        "newer": [],
        "failed": [],
        "stale_days": 35,
    }
    # The page is the data and a script that reads the age off the clock.
    with open_store(reports / "genomelab.duckdb") as con:
        data = payload(con, None, NO_CACHE, reports=reports, lab=lab)
    page = render(data)
    assert ran.isoformat() in page
    js = dashboard.script()
    assert "Date.now()" in js and "Date.parse(info.ran_at)" in js
    assert "info.stale_days" in js and "info.failed" in js and "info.newer" in js


# The page's script under a minimal DOM: each element's text and links, by id, after it
# rendered `data` (argv: the script, the data).
_DOM = r"""
const fs = require("fs");
const vm = require("vm");
class Text {
  constructor(t) { this.text = String(t); }
  get textContent() { return this.text; }
  links() { return []; }
}
class Node {
  constructor(tag) {
    Object.assign(this, { tag, kids: [], style: {}, className: "", hidden: false, value: "", href: "", listeners: {}, attrs: {} });
  }
  nodes() { return this.kids.filter((k) => k instanceof Node).flatMap((k) => [k, ...k.nodes()]); }
  append(...xs) { for (const x of xs) this.kids.push(typeof x === "string" ? new Text(x) : x); }
  replaceChildren(...xs) { this.kids = []; this.append(...xs); }
  set textContent(t) { this.kids = [new Text(t)]; }
  get textContent() { return this.kids.map((k) => k.textContent).join("\n"); }
  links() { return [...(this.tag === "a" ? [this.href] : []), ...this.kids.flatMap((k) => k.links())]; }
  setAttribute(name, value) { this.attrs[name] = String(value); }
  addEventListener(type, listener) { (this.listeners[type] ??= []).push(listener); }
  // A row stands as many lines down as rows stand before it, a line higher in Russian.
  getBoundingClientRect() {
    const top = document.querySelectorAll("details, tr").indexOf(this) * (document.documentElement.attrs.lang === "ru" ? 30 : 20) - window.scrollY;
    return { top, bottom: top + 20 };
  }
}
const byId = {};
const document = {
  documentElement: new Node("html"),
  querySelectorAll: (tags) => Object.values(byId).flatMap((n) => n.nodes()).filter((n) => tags.split(", ").includes(n.tag)),
  createElement: (tag) => new Node(tag),
  getElementById: (id) => (byId[id] ??= new Node("div")),
  // A class looked up (the banner's) is there when the rendered page (argv) has it.
  querySelector: (s) => (fs.readFileSync(process.argv[6], "utf8").includes(`class="${s.slice(1)}"`) ? new Node("details") : null),
};
document.getElementById("data").textContent = fs.readFileSync(process.argv[3], "utf8");
// The URL's hash (argv), and each URL the script gave `history.replaceState`.
const urls = [];
const location = { hash: process.argv[4] };
const history = { replaceState: (state, title, url) => urls.push(url) };
let prints = 0;
const window = Object.assign(new Node("window"), { scrollY: 0, print: () => { prints += 1; }, scrollBy: (x, y) => { window.scrollY += y; } });
const kept = process.argv[7] ? { "genokeeper-lang": process.argv[7] } : {};
// "refused": a browser that keeps nothing for a page and throws when asked.
const allowed = () => { if (process.argv[7] === "refused") throw new Error("SecurityError"); };
const localStorage = { getItem: (key) => (allowed(), kept[key] ?? null), setItem: (key, value) => { allowed(); kept[key] = value; } };
// Each read of an item's search string, counted (`#reads`): what typing or a click recomputes.
let reads = 0;
const parse = (text, reviver) => {
  const data = JSON.parse(text, reviver);
  for (const item of Object.values(data.items)) {
    const search = item.search;
    Object.defineProperty(item, "search", { get: () => (reads++, search) });
  }
  return data;
};
const sandbox = { document, location, history, window, localStorage, JSON: { parse } };
vm.runInNewContext(fs.readFileSync(process.argv[2], "utf8"), sandbox);
// Then each action (argv, JSON [id, value, event]): the control (or, for "window", the URL's
// hash; for "<id>/<n>", the n-th button in it) takes the value, its event fires.
for (const [spec, value, type] of JSON.parse(process.argv[5])) {
  const [id, at] = spec.split("/");
  if (at === "scroll") {
    window.scrollY = Number(value);
    continue;
  }
  if (at === "open") {
    for (const node of document.getElementById(id).nodes()) node.open = node.tag === "details";
    continue;
  }
  const found = id === "window" ? window : document.getElementById(id);
  if (at === "line") { // the first line of a table
    for (const listener of found.nodes().find((n) => n.className === "line").listeners[type]) listener();
    continue;
  }
  const node = at ? found.nodes().filter((n) => n.tag === "button")[at] : found;
  if (node === window) location.hash = value;
  else node.value = value;
  for (const listener of node.listeners[type] ?? []) listener();
}
const out = { "#scroll": { y: window.scrollY }, "#history": { urls }, "#reads": { count: reads }, "#prints": { count: prints }, "#storage": kept, "#lang": document.documentElement.attrs };
for (const [id, node] of Object.entries(byId)) {
  const { className, hidden, value, attrs } = node;
  const picked = [(n) => n.tag === "button", (n) => n.attrs.title, (n) => n.tag === "details", (n) => n.attrs.lang];
  const [buttons, titled, details, foreign] = picked.map((keep) => node.nodes().filter(keep)
    .map((n) => ({ text: n.textContent, className: n.className, attrs: n.attrs, open: Boolean(n.open) })));
  out[id] = { text: node.textContent, links: node.links(), className, hidden, value, attrs, open: node.open, buttons, titled, details, foreign };
}
console.log(JSON.stringify(out));
"""


def _rendered(
    data: dict[str, Any],
    tmp_path: Path,
    url_hash: str = "",
    actions: list[tuple[str, str, str]] | None = None,
    banner: list[str] | None = None,
    stored: str = "",
) -> dict[str, dict[str, Any]]:
    node = shutil.which("node")
    if node is None:
        pytest.skip("node is not installed")
    (tmp_path / "dom.js").write_text(_DOM)
    (tmp_path / "page.js").write_text(dashboard.script())
    (tmp_path / "data.json").write_text(json.dumps(data, ensure_ascii=False))
    (tmp_path / "page.html").write_text(render(data, banner))
    args = [
        "page.js",
        "data.json",
        url_hash,
        json.dumps(actions or []),
        "page.html",
        stored,
    ]
    done = subprocess.run(
        [node, "dom.js", *args],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        check=True,
    )
    return json.loads(done.stdout)


# The click on the closed topic's card.
OPEN_TOPIC = [("topic-toggle", "", "click")]


def test_a_drug_annotation_shows_the_sources_words_and_how_common(
    tmp_path: Path,
) -> None:
    said = (
        "Patients with the rs1127354 CC genotype may have an increased risk of anemia."
    )
    claim = {
        "type": "pharmgkb_clinical_annotation",
        "annotation_id": "1446905691",
        "drugs": [{"drug": "ribavirin"}],
        "genotype_label": "CC",
        "direction": "less favourable",
        "text": said,
        "genotype_share": 0.834,
    }
    shown = []
    variants: tuple[dict[str, object], ...] = (
        {},
        {"genotype_share": None, "text": None},
        {"genotype_share": 0.0},
        {"genotype_share": 0.996},
        {"genotype_label": None, "genotype_share": None, "text": None},
    )
    for i, more in enumerate(variants):
        folder = tmp_path / str(i)
        folder.mkdir()
        con = connect(folder / "genomelab.duckdb")
        row = Row("pharmgkb:1", gene="ITPA", topic="drugs", claim={**claim, **more})
        seed(con, [row])
        data = {**payload(con, None, NO_CACHE), "default": "low|conflicting|"}
        page = _rendered(data, folder)
        shown.append(page["feed"]["text"])
        assert CLINPGX + "1446905691" in json.dumps(page)

    assert f"CC, about 83% of people worldwide. {said}" in shown[0]
    assert "people worldwide" not in shown[1]
    assert "CC. Its text is not shown here: read it at the source." in shown[1]
    assert "CC, under 1% of people worldwide." in shown[2]
    assert "CC, over 99% of people worldwide." in shown[3]
    assert "Its text is not shown here: read it at the source." in shown[4]


IMAGE = "/lab/reports/work/repeats/k/rev.HTT.svg"
RESULT_ROWS = [
    Row(
        "yleaf:haplogroup",
        gene=None,
        level=None,
        topic="ancestry",
        claim={"type": "y_haplogroup", "haplogroup": "R1b-M269"},
    ),
    Row(
        "haplogrep3:haplogroup",
        gene=None,
        level=None,
        topic="ancestry",
        claim={"type": "mito_haplogroup", "haplogroup": "H1a"},
    ),
    Row(
        "pgsc_calc:PGS000018",
        gene=None,
        level=None,
        claim={"type": "pgs", "condition": "Coronary artery disease"},
        effect={
            "relative": None,
            "absolute": None,
            "score": {
                "percentile": 91.5,
                "z": 1.37,
                "population": "EUR",
                "match_rate": 0.98,
            },
        },
    ),
    Row(
        "predicted:GRCh38:chr17:1050:C:T:ENST1",
        pos=1050,
        claim={
            "type": "predicted_variant",
            "classification": "predicted, not classified",
            "consequence": "stop_gained",
            "hgvsc": "ENST1:c.121C>T",
            "hgvsp": "ENSP1:p.Arg41Ter",
        },
    ),
    Row(
        "repeats:HTT",
        gene="HTT",
        level=None,
        topic="carrier",
        gene_call={**GENE_CALL, "diplotype": "CAG 17/20", "phenotype": None},
        claim={"type": "repeat_expansion", "class": "normal", "image": IMAGE},
    ),
]


def test_rows_show_each_claim_types_result(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """A haplogroup, a polygenic score, a predicted finding and a repeat locus show their
    result in the row, the search string holds it, and the REViewer image is linked."""
    seed(con, RESULT_ROWS)
    data = {**payload(con, None, NO_CACHE, lang="ru"), "default": "low|conflicting|"}
    page = _rendered(data, tmp_path, actions=OPEN_TOPIC)
    feed = {k: page["topic"][k] + page["feed"][k] for k in ("text", "links")}
    for shown in (
        "Y-гаплогруппа R1b-M269",
        "митохондриальная гаплогруппа H1a",
        "ишемическая болезнь сердца: 91.5-й перцентиль",
        "z 1.37 (популяция EUR",
        "stop_gained, ENSP1:p.Arg41Ter",
        "HTT: CAG 17/20, норма",
    ):
        assert shown in feed["text"], shown
    assert f"file://{IMAGE}" in feed["links"]
    search = {sid: item["search"] for sid, item in data["items"].items()}
    assert "r1b-m269" in search["yleaf:haplogroup"]
    assert "p.arg41ter" in search["predicted:GRCh38:chr17:1050:C:T:ENST1"]
    assert "cag 17/20" in search["repeats:HTT"] and "normal" in search["repeats:HTT"]


WEAK = "слабая предсказательная сила"


def test_pgs_headline_names_weak_power(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """A weak score names its weakness beside the percentile, in the row's result."""
    (pgs,) = (r for r in RESULT_ROWS if r.id == "pgsc_calc:PGS000018")
    weak = replace(
        pgs,
        id="pgsc_calc:PGS004885",
        claim={"type": "pgs", "condition": "depression", "weak": True},
    )
    seed(con, [weak])
    data = {**payload(con, None, NO_CACHE, lang="ru"), "default": "low|conflicting|"}
    lines = _rendered(data, tmp_path)["feed"]["text"].split("\n")
    assert f"депрессия: 91.5-й перцентиль, {WEAK}" in lines


def test_pgs_headline_says_which_end_is_unfavourable_only_where_it_is_the_low_one(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """A disease's score (high is the risk) and a neutral trait's read as before; a score
    whose claim says the low end is the unfavourable one says so beside the percentile
    (https://medlineplus.gov/hdlthegoodcholesterol.html : "With HDL cholesterol, higher
    numbers are better")."""
    (pgs,) = (r for r in RESULT_ROWS if r.id == "pgsc_calc:PGS000018")
    claims = {
        "pgsc_calc:PGS004156": {"condition": "HDL cholesterol", "unfavourable": "low"},
        "pgsc_calc:PGS002802": {"condition": "height", "unfavourable": None},
        "pgsc_calc:PGS004885": {"condition": "depression"},
    }
    seed(
        con, [replace(pgs, id=i, claim={"type": "pgs", **c}) for i, c in claims.items()]
    )
    data = {**payload(con, None, NO_CACHE, lang="en"), "default": "low|conflicting|"}
    lines = _rendered(data, tmp_path)["feed"]["text"].split("\n")
    assert (
        "HDL cholesterol: 91.5th percentile, the low end is the unfavourable one"
        in lines
    )
    assert "height: 91.5th percentile" in lines
    assert "depression: 91.5th percentile" in lines


@pytest.mark.parametrize(
    ("lang", "expected"),
    [
        (
            "en",
            "Genetic score for HDL cholesterol: 10th decile. "
            + "Not a blood test: only a laboratory can tell your own value",
        ),
        (
            "ru",
            "Генетическая оценка, холестерин ЛПВП: 10-й дециль. "
            + "Это не анализ крови: ваше значение покажет только лаборатория",
        ),
    ],
)
def test_a_laboratory_score_reads_as_a_genetic_score(
    con: duckdb.DuckDBPyConnection, tmp_path: Path, lang: Language, expected: str
) -> None:
    """Its line names the score and not the test alone, and calls neither end of the blood
    value good or bad."""
    (pgs,) = (r for r in RESULT_ROWS if r.id == "pgsc_calc:PGS000018")
    claim = {"type": "pgs", "condition": "HDL cholesterol", "unfavourable": "low"}
    score = {"percentile": 95.0, "z": 1.7, "population": "EUR", "match_rate": 0.9}
    row = replace(
        pgs,
        id="pgsc_calc:PGS004156",
        claim=claim | {"lab_test": True},
        effect={"relative": None, "absolute": None, "score": score | {"decile": 10}},
    )
    seed(con, [row])
    data = {**payload(con, None, NO_CACHE, lang=lang), "default": "low|conflicting|"}
    assert expected in _rendered(data, tmp_path)["feed"]["text"].split("\n")


def test_a_score_for_a_blood_test_says_so_in_an_older_run(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """The mark goes by the packaged list, and the closed section names the test."""
    (pgs,) = (r for r in RESULT_ROWS if r.id == "pgsc_calc:PGS000018")
    ldl = {"type": "pgs", "pgs_id": "PGS003978", "condition": "LDL cholesterol"}
    urate = {"type": "pgs_research", "pgs_id": "PGS004161", "condition": "urate",
             "trait_efo": "EFO_0004531", "why": "one cohort"}  # fmt: skip
    seed(con, [replace(pgs, id="pgsc_calc:PGS003978", claim=ldl),
               replace(pgs, id="pgsc_calc:research:PGS004161", claim=urate, topic="research")])  # fmt: skip
    con.execute(
        "UPDATE statement SET source = 'pgsc_calc_research' WHERE statement_id LIKE '%research%'"
    )
    data = {**payload(con, None, NO_CACHE), "default": "low|conflicting|"}
    page = _rendered(data, tmp_path)
    assert "Genetic score for LDL cholesterol" in page["feed"]["text"]
    said = page["weak"]["text"].replace("\n", " ")
    assert "more exact:  a blood test for urate" in said
    page = _rendered({**data, "lang": "ru"}, tmp_path)
    assert "точнее:  анализ крови на показатель «мочевая кислота»" in page["weak"][
        "text"
    ].replace("\n", " ")


def test_pgs_headline_without_weak_is_unchanged(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """A score from a store before slice 3g (no `weak` key) shows today's headline."""
    seed(con, [r for r in RESULT_ROWS if r.id == "pgsc_calc:PGS000018"])
    data = {**payload(con, None, NO_CACHE, lang="ru"), "default": "low|conflicting|"}
    text = _rendered(data, tmp_path)["feed"]["text"]
    assert "ишемическая болезнь сердца: 91.5-й перцентиль" in text.split("\n")
    assert WEAK not in text


def test_not_covered_is_not_shown_as_genotype_unknown(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """A not-covered condition is unassessed: the heading allows for it, and its line
    carries its stored reason, whose beginning the page has in Russian."""
    reason = (
        "not covered: no score meets the criteria (evaluated only in its own cohort)"
    )
    row = Row(
        "pgsc_calc:not-covered:migraine", kind="unassessed", gene=None, level=None
    )
    claim = {"type": "pgs_not_covered", "condition": "migraine"}
    seed(con, [replace(row, validity="limited", reason=reason, claim=claim)])
    data = {**payload(con, None, NO_CACHE, lang="ru"), "default": "low|conflicting|"}
    shown = _rendered(data, tmp_path)["unassessed"]["text"].split("\n")
    assert "генотип не определён или условие не покрыто, см. причину" in shown[0]
    assert (
        f"без гена: 1; {reason.replace('not covered', 'не проверяется')} (1)" in shown
    )


def test_pgs_line_shows_decile(con: duckdb.DuckDBPyConnection, tmp_path: Path) -> None:
    """A score stored with its decile shows the decile, not the percentile, and its
    score line adds `Z_norm2` when present (slice 3f, "PGS")."""
    score = {
        "percentile": 91.5,
        "z": 1.37,
        "population": "EUR",
        "match_rate": 0.98,
        "z_norm2": 1.2,
        "decile": 10,
    }
    row = Row(
        "pgsc_calc:PGS000018",
        gene=None,
        level=None,
        claim={"type": "pgs", "condition": "Coronary artery disease"},
        effect={"relative": None, "absolute": None, "score": score},
    )
    seed(con, [row])
    data = {**payload(con, None, NO_CACHE, lang="ru"), "default": "low|conflicting|"}
    text = _rendered(data, tmp_path)["feed"]["text"]
    assert "ишемическая болезнь сердца: 10-й дециль" in text
    assert "перцентиль" not in text
    assert "z 1.37, Z_norm2 1.2 (популяция EUR" in text


def test_carrier_topic_lists_what_is_not_covered(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """The carrier topic names what no run looks at and each gene whose mechanism this
    run did not assess, in Russian; SMN1 leaves the list once its copy number is."""
    smn = {"type": "smn_copy_number", "smn1": 2}
    seed(con, [Row("smn:SMN1", gene="SMN1", level=None, topic="carrier", claim=smn)])
    con.execute("UPDATE statement SET source = 'smn' WHERE statement_id = 'smn:SMN1'")
    data = payload(con, None, NO_CACHE, lang="ru")
    carrier = _rendered({**data, "default": "low|conflicting|carrier"}, tmp_path)
    shown = carrier["not-covered"]["text"]
    assert "структурные варианты" in shown and "не значит «не носитель»" in shown
    for symbol in ("HBA1", "HBA2", "CYP21A2", "F8", "GBA1", "DMD", "FMR1"):
        assert f"{symbol}: " in shown, symbol
    assert "SMN1: " not in shown
    every = _rendered({**data, "default": "low|conflicting|"}, tmp_path)
    assert every["not-covered"]["text"] == ""


def test_russian_not_covered_lists_match_the_carrier_ones() -> None:
    """Each Russian line keeps its English line's gene symbols and numbers, so an English
    line that changes without its translation fails here (3d's copy-number line once did)."""
    ru = dashboard.messages("ru")
    assert len(ru["carrier_not_covered"]) == len(NOT_COVERED)
    assert set(ru["carrier_mechanisms"]) == set(load_mechanisms())
    mechanisms = load_mechanisms()
    pairs = [*zip(NOT_COVERED, ru["carrier_not_covered"])]
    assert list(ru["carrier_screens"]) == list(SCREENS)
    for source, lines in SCREENS.items():
        translated = ru["carrier_screens"][source]
        pairs += [*zip(lines, translated, strict=True)]
    pairs += [
        (mechanisms[gene], text) for gene, text in ru["carrier_mechanisms"].items()
    ]
    for en, translated in pairs:
        tokens = set(re.findall(r"[A-Z][A-Z0-9]{2,}|\b\d+\b", en))
        assert tokens <= set(re.findall(r"[A-Z][A-Z0-9]{2,}|\b\d+\b", translated)), en


def test_english_not_covered_lists_are_the_carrier_ones(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    data = payload(con, None, NO_CACHE)
    listed = not_covered(assessed_sources(con, data["run_id"]))
    assert data["not_covered"]["en"] == {"all": listed, "genes": load_mechanisms()}
    carrier = _rendered({**data, "default": "low|conflicting|carrier"}, tmp_path)
    shown = carrier["not-covered"]["text"]
    assert "does not mean “not a carrier”" in shown
    assert "Genes whose main mechanism is not assessed" in shown


def test_dashboard_names_the_reference_cause() -> None:
    """A change the masked reference moved is grouped under its own label."""
    js = dashboard.script()
    assert 'reference: "cause_reference"' in js
    assert dashboard.messages("ru")["cause_reference"] == "референсный геном"
    assert dashboard.messages("en")["cause_reference"] == "reference genome"


def _texts(message: Any) -> list[str]:
    """A message's texts: itself, each of its plural forms, or none for a table."""
    if isinstance(message, str):
        return [message]
    if isinstance(message, dict) and "other" in message:
        return [str(form) for form in message.values()]
    return []


def test_catalog_has_every_message_in_every_language() -> None:
    """Each message has exactly the languages `genokeeper.lang` names, with the same
    placeholders in each, and the script and page use every message and no other."""
    catalog = dashboard.catalog()
    en, ru = dashboard.messages("en"), dashboard.messages("ru")
    for key, entry in catalog.items():
        assert tuple(entry) == LANGUAGES, key
        holes = {
            lang: {h for form in _texts(own[key]) for h in re.findall(r"{(\w+)}", form)}
            for lang, own in (("en", en), ("ru", ru))
        }
        assert holes["en"] == holes["ru"], key
    js = dashboard.script()
    used = set(re.findall(r'"(\w+)"', js)) | set(re.findall(r"\bM\.(\w+)", js))
    page = {m[1] for m in re.finditer(r"\{\{(\w+)\}\}", _resource("page.html"))}
    page |= {f"tab_{name}" for name in dashboard.TABS}
    filled = {
        "carrier_not_covered",
        "carrier_screens",
        "carrier_mechanisms",
    }
    assert set(catalog) - filled <= used | page
    called = set(re.findall(r'\bt\("(\w+)"', js)) | set(re.findall(r"\bM\.(\w+)", js))
    assert called <= set(catalog)


def test_a_message_two_files_hold_is_refused(tmp_path: Path) -> None:
    """Each tab's messages are a file of their own, and no file replaces another's text."""
    (tmp_path / "messages.json").write_text('{"a": {"en": "A", "ru": "A"}}')
    (tmp_path / "tab-feed.json").write_text('{"a": {"en": "B", "ru": "B"}}')
    (tmp_path / "tab-meds.json").write_text("{}")
    (tmp_path / "tab-changes.json").write_text("{}")
    with pytest.raises(ValueError, match=r"tab-feed\.json: a"):
        dashboard.catalog(tmp_path)


def test_each_tab_has_its_button_its_view_and_its_place_in_the_registry(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """The page's tabs are `TABS`, in order; a click opens that one and hides the others."""
    data = payload(con, None, NO_CACHE)
    page = _outside_data(render(data))
    assert tuple(re.findall(r'class="tab" id="tab-(\w+)"', page)) == dashboard.TABS
    assert tuple(re.findall(r'class="view" id="(\w+)-view"', page)) == dashboard.TABS
    for name in dashboard.TABS:
        shown = _rendered(data, tmp_path, actions=[(f"tab-{name}", "", "click")])
        assert [t for t in dashboard.TABS if not shown[f"{t}-view"]["hidden"]] == [name]
        assert shown["#history"]["urls"] == [f"#tab={name}"]


def test_a_closed_statement_leaves_every_tab(tmp_path: Path) -> None:
    """The one filter: a statement in `closed` is in no row, count, search, topic chip,
    screening block or change."""
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    with open_store(reports / "genomelab.duckdb") as con:
        data = payload(con, None, NO_CACHE, reports=reports, lab=lab)
    assert _closed_results(data) == []
    data["default"] = "low|conflicting|"
    data["excluded"] = [{"id": "x:1", "gene": "ATXN10", "wording": "w", "confirm": "c"}]
    data["screened"]["normal"] = [{"id": "x:2", "label": "HTT 17/24", "wording": None}]
    n = len(data["items"])
    [base] = [b for b in data["changes"]["bases"].values() if b["rows"]][:1]
    data["changes"]["default_base"] = next(
        run for run, b in data["changes"]["bases"].items() if b is base
    )
    everything = "#tab=changes&rel=0&ev=0&tier=all"

    def shown() -> tuple[dict[str, dict[str, Any]], str]:
        changes_tab = _rendered(data, tmp_path, everything)["changes"]["text"]
        return _rendered(data, tmp_path), changes_tab

    before, changed = shown()
    assert before["count"]["text"].startswith(f"Showing {n} of {n}")
    assert (
        "ATXN10" in before["excluded"]["text"] and "HTT" in before["screened"]["text"]
    )
    gene_shown = {row["gene"] for row in base["rows"].values()}
    assert all(g in changed for g in gene_shown if g)
    data["closed"] = [*data["items"], *base["rows"], "x:1", "x:2"]
    after, changed = shown()
    assert after["count"]["text"].startswith("Showing 0 of 0")
    assert after["feed"]["text"] == "" and len(after["chips"]["buttons"]) == 1
    assert "match the search" not in after["hidden"]["text"]
    assert "ATXN10" not in after["excluded"]["text"]
    assert "HTT" not in after["screened"]["text"]
    assert not any(g in changed for g in gene_shown if g)


SENSITIVE_ROWS = [
    Row("apoe:APOE", gene="APOE", level=None, claim={"type": "apoe_diplotype", "diplotype": "ε3/ε4"}),
    Row("clinvar:50", gene="HTT", pos=1050, level="low", claim={"type": "clinvar_germline", "classification": "Pathogenic", "condition": "Huntington_disease"}),
    Row("clinvar:51", kind="unassessed", gene="APP", pos=1051, level="low", dosage="unknown", warnings=[NOCALL],
        claim={"type": "clinvar_germline", "condition": "Alzheimer_disease"}),
]  # fmt: skip


def _closed_results(data: dict[str, Any]) -> list[str]:
    """The closed ids less the listed diseases', which are the same for every run."""
    return [sid for sid in data["closed"] if not sid.startswith("check:")]


def test_a_closed_topic_shows_no_sign_of_what_it_holds(tmp_path: Path) -> None:
    """The page of a run with results on the closed topic reads, while it is closed, as the
    page of the same run without them, in every tab and view; opened, the card holds them
    and the counts take them in, and closed again the page is as it was."""
    pages: list[dict[str, Any]] = []
    for name, rows in (("without", ROWS), ("with", [*ROWS, *SENSITIVE_ROWS])):
        con = connect(tmp_path / f"{name}.duckdb")
        seed(con, rows)
        pages.append(payload(con, None, NO_CACHE))
    without, held = pages
    assert (_closed_results(without), _closed_results(held)) == (
        [],
        ["apoe:APOE", "clinvar:50"],
    )
    hashes = ("", "#rel=0&ev=0", "#rel=2&ev=3", "#q=huntington", "#topic=risks")
    for url_hash in (*hashes, "#tab=checks", "#tab=checks&q=huntington", "#tab=sheet"):
        assert _rendered(held, tmp_path, url_hash) == {
            **_rendered(without, tmp_path, url_hash),
            "data": ANY,
            "#reads": ANY,
        }, url_hash
    everything = "#rel=0&ev=0"
    shown = _rendered(held, tmp_path, everything, OPEN_TOPIC)
    assert "APOE" in shown["topic"]["text"] and "HTT" in shown["topic"]["text"]
    assert "APOE" not in shown["feed"]["text"] and "HTT" not in shown["feed"]["text"]
    assert "APP" in shown["unassessed"]["text"]
    assert "Showing 9 of 9" in shown["count"]["text"]
    assert "does not mean" not in shown["topic"]["text"]
    empty = _rendered(without, tmp_path, everything, OPEN_TOPIC)["topic"]["text"]
    assert "does not mean the risk is absent" in empty
    first = _rendered(held, tmp_path, everything)
    # Closed again by the button or by printing.
    for close in (OPEN_TOPIC[0], ("window", everything, "beforeprint")):
        again = _rendered(held, tmp_path, everything, [*OPEN_TOPIC, close])
        assert all(again[k]["text"] == first[k]["text"] for k in first if k[0] != "#")


OPEN_NAMES = ["Gaucher_disease", "Gaucher_disease_type_II", "Gaucher_disease_type_III"]
TOPIC_NAMES = ["Parkinson_disease,_late-onset", "Late_onset_dementia_due_to_Lewy_body_disease"]  # fmt: skip
TOPIC_WORDS = re.compile(
    r"parkinson|dementia|lewy|паркинсон|деменц|леви|dominant|доминант", re.IGNORECASE
)
MIXED = {
    "last": [*OPEN_NAMES, *TOPIC_NAMES],
    "first": [*TOPIC_NAMES, *OPEN_NAMES],
    "between": [TOPIC_NAMES[0], OPEN_NAMES[0], TOPIC_NAMES[1], *OPEN_NAMES[1:]],
    "the note alone": OPEN_NAMES,
}


def _mixed(names: list[str], tmp_path: Path, **row: Any) -> dict[str, Any]:
    """The page of one record, and the note its grading stores with it."""
    note = DOMINANT_NOTE.format("Parkinson disease, late-onset")
    tmp_path.mkdir(exist_ok=True)
    con = connect(tmp_path / "mixed.duckdb")
    own = {
        "gene": "GBA1",
        "topic": "carrier",
        "condition": "|".join(names),
        "reason": note,
    }
    seed(con, [Row("clinvar:4290", **{**own, **row})])
    return payload(con, None, NO_CACHE)


@pytest.mark.parametrize("names", MIXED.values(), ids=MIXED)
@pytest.mark.parametrize("lang", ["en", "ru"])
def test_a_disease_of_the_topic_beside_another_waits_for_the_click(
    names: list[str], lang: str, tmp_path: Path
) -> None:
    """The row stays, with its other diseases and one line that names nothing; the click, or
    the topic opened, shows the rest, and the sheet, where a disease is left, never says a word of it."""
    data = {**_mixed(names, tmp_path), "lang": lang}
    own = dashboard.messages("ru" if lang == "ru" else "en")
    closed = _rendered(data, tmp_path)
    row = closed["feed"]["text"]
    shown = [name.replace("_", " ") for name in OPEN_NAMES]
    own_names = data["names"].get(lang, {})
    assert ", ".join(own_names.get(name.lower(), name) for name in shown) in row
    assert not re.search(r"\+\d", row)
    assert not TOPIC_WORDS.search(row) and own["held_back"] in row
    reveal = ("feed/0", "", "click")
    for click in (reveal, OPEN_TOPIC[0]):
        shown = _rendered(data, tmp_path, actions=[click])["feed"]["text"]
        assert "Parkinson disease, late-onset" in shown, click
        told = {"en": "dominant condition (", "ru": "доминантная болезнь ("}
        assert own["held_back"] not in shown and told[lang] in shown
        if names != OPEN_NAMES:
            assert "Lewy" in shown
    sheet = [("tab-sheet", "", "click")]
    paper = _rendered(data, tmp_path, actions=[reveal, *OPEN_TOPIC, *sheet])["sheet"]
    said = paper["text"].replace(own["sheet_closed"], "")
    assert "GBA1: " in said and own["sheet_copies"]["1"] in said
    assert own["sheet_means"]["carrier"] in said
    assert not TOPIC_WORDS.search(said) and own["held_back"] not in said
    assert paper["text"] == _rendered(data, tmp_path, "#tab=sheet")["sheet"]["text"]
    # Printing closes what one row's line opened, as it closes the topic.
    printed = _rendered(data, tmp_path, actions=[reveal, ("window", "", "beforeprint")])
    assert printed["feed"]["text"] == row


@pytest.mark.parametrize("word", ["parkinson", "Lewy", "паркинсон", "dominant"])
def test_a_search_for_the_topic_finds_no_record_while_it_is_closed(
    word: str, tmp_path: Path
) -> None:
    """Neither typed nor in the address, whatever language; opened, it finds the record."""
    data = _mixed(MIXED["last"], tmp_path)
    found = _rendered(data, tmp_path, f"#q={quote(word)}")
    typed = _rendered(data, tmp_path, actions=[("search", word, "input")])
    for page in (found, typed):
        assert page["feed"]["text"] == "" and "Showing 0 of 1" in page["count"]["text"]
    if word in ("parkinson", "Lewy"):
        opened = _rendered(data, tmp_path, f"#q={word}", OPEN_TOPIC)
        assert "GBA1" in opened["feed"]["text"]
    assert "GBA1" in _rendered(data, tmp_path, "#q=gaucher")["feed"]["text"]


def test_a_record_of_the_topics_diseases_only_is_closed_whole(tmp_path: Path) -> None:
    data = _mixed(TOPIC_NAMES, tmp_path)
    assert data["items"]["clinvar:4290"]["behind"] is None
    page = _rendered(data, tmp_path)
    assert page["feed"]["text"] == "" and "of 0" in page["count"]["text"]
    assert "Parkinson" in _rendered(data, tmp_path, "", OPEN_TOPIC)["topic"]["text"]


def test_an_explanation_of_the_whole_record_waits_with_it(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A model wrote it from every name; one that names the topic on its own waits too."""
    told = Explanation("One copy of a GBA1 change", "It also bears on Parkinson disease.", [], "claude-x")  # fmt: skip
    monkeypatch.setattr(dashboard, "lookup", lambda *_args, **_kwargs: told)
    for name, note in (
        ("last", {}),
        ("the note alone", {}),
        ("the note alone", {"reason": None}),
    ):
        data = _mixed(MIXED[name], tmp_path / f"{name}{len(note)}", **note)
        assert not TOPIC_WORDS.search(_rendered(data, tmp_path)["feed"]["text"])
        shown = _rendered(data, tmp_path, actions=[("feed/0", "", "click")])
        assert "bears on Parkinson" in shown["feed"]["text"]


def test_the_medicines_tab_holds_the_same_names_back(tmp_path: Path) -> None:
    """On the line of a finding that bears on a medicine; among the counted ones, for good."""
    own, tab = dashboard.messages("en"), "#tab=meds&q=fluorouracil"
    data = _mixed(MIXED["first"], tmp_path, gene="DPYD")
    text = _rendered(data, tmp_path, tab)["meds"]["text"]
    assert not TOPIC_WORDS.search(text) and own["held_back"] in text
    assert "Lewy" in _rendered(data, tmp_path, tab, OPEN_TOPIC)["meds"]["text"]
    data = _mixed(MIXED["first"], tmp_path / "counted", gene="DPYD", kind="watch", classification="Uncertain_significance")  # fmt: skip
    text = _rendered(data, tmp_path, tab)["meds"]["text"]
    assert "Gaucher" in text and not TOPIC_WORDS.search(text)


def test_a_changed_note_on_the_topic_waits_for_the_click(tmp_path: Path) -> None:
    """The Changes tab prints a reason that changed, so it asks the same question."""
    reports = tmp_path / "reports"
    reports.mkdir()
    con = sm.store(reports / "genomelab.duckdb")
    claim = {"type": "clinvar_germline", "condition": "Gaucher_disease"}
    note = DOMINANT_NOTE.format("Parkinson disease, late-onset")
    for rid, reason in ((D1, "few reads"), (D3, f"few reads; {note}")):
        rows = [_at("clinvar:2", 1002, gene="GBA1", claim=claim, reason=reason)]
        calls = [sm.call(_vid(1002))]
        _snapshot(con, reports / "snapshots", rid, rid[:8], rows, calls, [])
    data = payload(con, None, NO_CACHE, reports=reports)
    # The row is opened by a click on its line, then the note by its own.
    row = ("changes/line", "", "click")
    everything = "#tab=changes&rel=0&ev=0&tier=all"
    closed = _rendered(data, tmp_path, everything, [row])["changes"]["text"]
    assert "GBA1" in closed and "wants to read" in closed
    assert not TOPIC_WORDS.search(closed) and "basis" not in closed
    for click in (("changes/0", "", "click"), OPEN_TOPIC[0]):
        shown = _rendered(data, tmp_path, everything, [row, click])["changes"]["text"]
        assert "basis: few reads → few reads; ClinVar's record" in shown, click
        assert "Parkinson" in shown and "wants to read" not in shown


def test_a_changed_row_with_an_unchanged_note_holds_nothing_back(tmp_path: Path) -> None:  # fmt: skip
    """The note is not printed there, so the row does not say that something waits."""
    reports = tmp_path / "reports"
    reports.mkdir()
    con = sm.store(reports / "genomelab.duckdb")
    note = DOMINANT_NOTE.format("Parkinson disease, late-onset")
    for rid, validity in ((D1, "limited"), (D3, "strong")):
        rows = [_at("clinvar:2", 1002, gene="GBA1", validity=validity, reason=note)]
        _snapshot(con, reports / "snapshots", rid, rid[:8], rows, [sm.call(_vid(1002))], [])  # fmt: skip
    data = payload(con, None, NO_CACHE, reports=reports)
    row = ("changes/line", "", "click")
    shown = _rendered(data, tmp_path, "#tab=changes&rel=0&ev=0&tier=all", [row])
    text = shown["changes"]["text"]
    assert "GBA1" in text and dashboard.messages("en")["held_back"] not in text


def test_a_row_about_one_copy_names_apart_what_needs_two(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    claim = {
        "type": "clinvar_germline",
        "classification": "Pathogenic",
        "condition": "autosomal dominant polycystic kidney disease",
        "two_copies_condition": "Saldino-Mainzer_dysplasia|Retinitis_pigmentosa_80",
    }
    one = Row("clinvar:9", gene="IFT140", pos=1009, claim=claim)
    seed(
        con,
        [
            one,
            replace(one, id="clinvar:8", pos=1008, claim={**claim, "condition": None}),
        ],
    )
    text = _rendered(payload(con, None, NO_CACHE), tmp_path)["feed"]["text"]
    two = "two damaged copies: Saldino-Mainzer dysplasia, Retinitis pigmentosa 80"
    assert f"Pathogenic, {claim['condition']}; only with {two}" in text
    assert f"Pathogenic; ClinVar's record names only diseases that need {two}" in text


def test_an_older_claim_on_the_topic_closes_nothing(tmp_path: Path) -> None:
    """A finding goes by the run's own claim, so one whose older record named only the topic
    is in the feed; a changed statement the run no longer holds goes by its gene."""
    reports, late = tmp_path / "reports", "Parkinson_disease,_late-onset"
    reports.mkdir()
    con = sm.store(reports / "genomelab.duckdb")
    for rid, named, more in (
        (D1, late, [_at("clinvar:3", 1003, gene="APP")]),
        (D3, f"Gaucher_disease|{late}", []),
    ):
        claim = {"type": "clinvar_germline", "condition": named}
        rows = [_at("clinvar:2", 1002, gene="GBA1", claim=claim), *more]
        calls = [sm.call(_vid(p)) for p in (1002, 1003)]
        _snapshot(con, reports / "snapshots", rid, rid[:8], rows, calls, [])
    data = payload(con, None, NO_CACHE, reports=reports)
    assert _closed_results(data) == ["clinvar:3"]
    shown = _rendered(data, tmp_path)
    assert "GBA1" in shown["feed"]["text"] and "of 1 result" in shown["count"]["text"]


def test_the_closed_topics_share_of_the_changes(tmp_path: Path) -> None:
    """The research layer's count of changes leaves the topic's own out while it is closed,
    and one line, whatever changed, says that the tab does."""
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    with open_store(reports / "genomelab.duckdb") as con:
        data = payload(con, None, NO_CACHE, reports=reports, lab=lab)
    for base in data["changes"]["bases"].values():
        for entry in base["research"]:
            entry.update(count=3, closed=2)
    tab = "#tab=changes&rel=0&ev=0"
    shown = _rendered(data, tmp_path, tab)
    assert "1" in shown["research"]["text"] and "3" not in shown["research"]["text"]
    assert "not shown while that topic is closed" in shown["topic-line"]["text"]
    to_changes = [*OPEN_TOPIC, ("tab-changes", "", "click")]
    opened = _rendered(data, tmp_path, "#rel=0&ev=0", to_changes)
    assert "3" in opened["research"]["text"] and opened["topic-line"]["text"] == ""


def test_a_row_says_how_accurate_it_is_and_what_answers_better(tmp_path: Path) -> None:
    """The measured chance of a wrong reading, a score's own limit or "not measured"; then
    the ordinary test for the score's trait, else the one its source names."""
    con = connect(tmp_path / "accuracy.duckdb")
    seed(con, ROWS[:1])
    data = {**payload(con, None, NO_CACHE), "default": "low|conflicting|"}
    [item] = data["items"].values()
    under = "Chance that this reading is wrong: "
    for p, claim, test, said in (
        (1e-5, {"type": "clinvar_germline"}, None, under + "under 0.1%"),
        (0.25, {"type": "clinvar_germline"}, None, under + "25%"),
        (0.9997, {"type": "insertion"}, "long reads", under + "over 99% · more exact: long reads"),
        (None, {"type": "pgs", "trait_efo": "EFO_0004611"}, None,
         "for one person the score is approximate · more exact: a cholesterol"),
        (None, {"type": "x"}, None, "Chance of error not measured"),
    ):  # fmt: skip
        item["reliability"].update(p_wrong=p, p_wrong_ci=None)
        item.update(claim=claim, better_test=test)
        feed = _rendered(data, tmp_path)["feed"]["text"]
        assert said in feed.replace("\n", ""), said


@pytest.mark.parametrize(
    ("kind", "reason", "test"),
    [
        ("insertion", INSERTION_WORDING.likely, "long reads or PCR across the insertion"),
        ("deletion", DELETION_WORDING.possible, "MLPA, a microarray, qPCR or long reads"),
        ("large_copy_number", LARGE_WORDING, "a chromosomal microarray"),
        ("paralog_copy_number", GBA_REASON, "long-range PCR and sequencing"),
        ("paralog_copy_number", RHD_NOTE, None),
        ("repeat_expansion", POSSIBLE_ABOVE, "repeat-primed PCR"),
        ("lpa_kiv2", LPA_REASON, "a one-off Lp(a) blood test"),
        ("blood_group", None, "serology"),
        ("clinvar_germline", None, None),
    ],
)  # fmt: skip
def test_the_better_test_is_the_sources_own(
    kind: str, reason: str | None, test: str | None
) -> None:
    finding = {"claim": {"type": kind}, "validity": {"reason": reason}}
    assert dashboard._better_test(finding) == test


# --- slice 3f: the "Excluded by screening" block --------------------------------------------

RULED_OUT = (
    "coeliac disease practically excluded: no HLA-DQ2 or -DQ8;"
    " the tag SNPs are validated in Europeans"
)
CONFIRM = "HLA-DQ typing in a laboratory"
EXCLUSION_ROWS = [
    Row(
        "hla:coeliac",
        kind="non_finding",
        gene="HLA-DQ",
        level=None,
        claim={"type": "hla_coeliac", "confirm": CONFIRM},
        reason=RULED_OUT,
    ),
    Row(
        "hla:HLA-B*27",
        kind="non_finding",
        gene="HLA-B",
        level=None,
        claim={"type": "hla_allele", "confirm": "HLA-B typing"},
        reason="not carried",
    ),
    Row(
        "hla:HLA-B*51:association",
        kind="unassessed",
        gene="HLA-B",
        level=None,
        claim={"type": "hla_association", "confirm": "HLA-B typing"},
        reason="the callers do not agree",
    ),
    Row(
        "hla:HLA-C*06:02:association",
        gene="HLA-C",
        level=None,
        claim={"type": "hla_association", "confirm": "HLA-C typing"},
        reason="carried",
    ),
]
# Flagged: the rule-out, and (to prove the kind filter) the unassessed and finding rows.
FLAGGED = ("hla:coeliac", "hla:HLA-B*51:association", "hla:HLA-C*06:02:association")


def _flag(con: duckdb.DuckDBPyConnection, *ids: str) -> None:
    for sid in ids:
        con.execute(
            "UPDATE statement SET exclusion = true WHERE statement_id = ?", [sid]
        )


def test_excluded_lists_only_flagged_non_findings(
    con: duckdb.DuckDBPyConnection,
) -> None:
    seed(con, EXCLUSION_ROWS)
    _flag(con, *FLAGGED)
    expected = [
        {
            "id": "hla:coeliac",
            "gene": "HLA-DQ",
            "wording": RULED_OUT,
            "confirm": CONFIRM,
        }
    ]
    assert dashboard._excluded(con, RUN) == expected
    assert payload(con, None, NO_CACHE)["excluded"] == expected


def test_excluded_block_rendered(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """The page holds the block's container under the feed, the script names each item's
    gene, reason and confirming test, and the CSP still pins the script's bytes."""
    seed(con, EXCLUSION_ROWS)
    _flag(con, *FLAGGED)
    data = payload(con, None, NO_CACHE, lang="ru")
    page = render(data)
    assert page.index('id="feed"') < page.index('id="excluded"')
    script = _one(page, "script")
    [csp] = re.findall(r'http-equiv="Content-Security-Policy" content="([^"]*)"', page)
    assert f"script-src 'sha256-{_sha256(script)}';" in csp
    assert _page_data(page)["excluded"][0]["gene"] == "HLA-DQ"
    shown = _rendered(data, tmp_path)["excluded"]["text"].replace("\n", "")
    assert "Исключено скринингом" in shown
    assert (
        "HLA-DQ: целиакия практически исключена: HLA-DQ2 и -DQ8 нет; маркерные варианты"
        " проверены на европейцах; подтвердить: типирование HLA-DQ в лаборатории"
        in shown
    )
    assert "HLA-B" not in shown and "HLA-C" not in shown


REPEAT = {"type": "repeat_expansion"}
SCREENED_ROWS = [
    Row(
        "expansionhunter:HTT",
        kind="watch",
        gene="HTT",
        level=None,
        claim=REPEAT,
        reason="screening result, needs confirmation: borderline, indeterminate",
        gene_call={"diplotype": "CAG 17/25", "phenotype": "borderline"},
    ),
    Row(
        "expansionhunter:DMPK",
        kind="non_finding",
        gene="DMPK",
        level=None,
        claim=REPEAT,
        gene_call={"diplotype": "CAG 5/12", "phenotype": "normal"},
    ),
    Row(
        "smn:SMN1",
        kind="non_finding",
        gene="SMN1",
        level=None,
        claim={"type": "smn_copy_number"},
        gene_call={"diplotype": "SMN1 3, SMN2 2", "phenotype": "not a carrier"},
    ),
    # Not listed: a flagged normal (the "Excluded by screening" block's), a stage-3
    # finding and unassessed claim (the feed's and its counts'), CFTR's poly-T/TG (no
    # cystic-fibrosis test), and a gene-level non-finding of another source.
    Row(
        "expansionhunter:CNBP",
        kind="non_finding",
        gene="CNBP",
        level=None,
        claim={"type": "repeat_expansion", "confirm": "PCR sizing"},
        reason="normal: 15 and 18 CAGG, each allele read across in full",
    ),
    Row("expansionhunter:ATXN1", gene="ATXN1", level=None, claim=REPEAT),
    Row(
        "expansionhunter:ATXN2",
        kind="unassessed",
        gene="ATXN2",
        level=None,
        claim=REPEAT,
    ),
    Row(
        "expansionhunter:CFTR-polyT-TG",
        kind="non_finding",
        gene="CFTR",
        level=None,
        claim=REPEAT,
        reason="no 5T allele: T 7/9, TG 11/12",
    ),
    Row("hhv6:ici", kind="non_finding", gene="U94", level=None, claim={"type": "x"}),
]


def test_screened_lists_stage3_watch_items_and_non_findings_apart(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """A stage-3 watch item and a stage-3 non-finding reach neither the feed nor its
    counts: the page lists them in a block of their own, a watch apart from a normal."""
    seed(con, SCREENED_ROWS)
    _flag(con, "expansionhunter:CNBP")
    for prefix in ("expansionhunter", "smn", "hhv6"):
        con.execute(
            "UPDATE statement SET source = ? WHERE statement_id LIKE ?",
            [prefix, f"{prefix}:%"],
        )
    data = payload(con, None, NO_CACHE, lang="ru")
    page = render(data)
    assert page.index('id="excluded"') < page.index('id="screened"')
    assert data["screened"] == {
        "watch": [
            {
                "id": "expansionhunter:HTT",
                "label": "HTT CAG 17/25",
                "wording": SCREENED_ROWS[0].reason,
                "explanations": {},
            }
        ],
        "normal": [
            {"id": "expansionhunter:DMPK", "label": "DMPK CAG 5/12", "wording": None},
            {"id": "smn:SMN1", "label": "SMN1 3, SMN2 2", "wording": None},
        ],
    }
    assert "HTT" not in _rendered(data, tmp_path)["screened"]["text"]
    shown = _rendered(data, tmp_path, actions=OPEN_TOPIC)["screened"]["text"]
    assert "Под наблюдением: ни норма, ни находка" in shown
    assert (
        "HTT CAG 17/25: \nэто предварительный результат, его нужно подтвердить: "
        in shown
    )
    assert "Скрининг: не находка" in shown and "DMPK CAG 5/12" in shown
    assert "not a carrier" not in shown
    assert shown.index("HTT") < shown.index("Скрининг") < shown.index("DMPK")
    for name in ("CNBP", "ATXN1", "ATXN2", "CFTR", "U94"):
        assert name not in shown
    other = connect(tmp_path / "other.duckdb")
    seed(other, ROWS)
    empty = payload(other, None, NO_CACHE)
    assert empty["screened"] == {"watch": [], "normal": []}
    assert _rendered(empty, tmp_path)["screened"]["text"].count(NONE_ASSESSED) == 2


def test_a_watch_items_cached_explanation_shown(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """A stage-3 watch item `explain` wrote an explanation for (BR-025) shows it in the
    stage-3 block; a non-finding has none."""
    seed(con, SCREENED_ROWS)
    con.execute(
        "UPDATE statement SET source = 'expansionhunter'"
        " WHERE statement_id LIKE 'expansionhunter:%'"
    )
    (watch,) = watch_items(con, RUN)
    cache = tmp_path / "explanations"

    def ask(prompt: str) -> str:
        answer = {"title": "Пограничный размер.", "text": "Не норма и не находка.",
                  "cites": [watch["id"]]}  # fmt: skip
        return json.dumps(answer, ensure_ascii=False)

    assert explain([watch], None, cache, ask, lang="ru")["written"] == 1
    data = payload(con, None, cache, None, lang="ru")
    (listed,) = data["screened"]["watch"]
    assert listed["explanations"]["ru"]["text"] == "Не норма и не находка."
    assert all("explanations" not in x for x in data["screened"]["normal"])
    shown = _rendered(data, tmp_path, actions=OPEN_TOPIC)["screened"]["text"]
    assert "Не норма и не находка." in shown
    assert payload(con, None, NO_CACHE)["screened"]["watch"][0]["explanations"] == {}


def test_excluded_empty_run(con: duckdb.DuckDBPyConnection, tmp_path: Path) -> None:
    data = payload(con, None, NO_CACHE, lang="ru")
    assert data["excluded"] == []
    shown = _rendered(data, tmp_path)["excluded"]["text"]
    assert (
        "Исключено скринингом" in shown
        and "нет исключений среди того, что этот запуск оценил" in shown
    )


# --- slice 3f: a headline for every claim type ----------------------------------------------

SLICE3F_ROWS = [
    Row(
        "hla:HLA-B*27",
        gene="HLA-B",
        level=None,
        claim={
            "type": "hla_allele",
            "gene": "HLA-B",
            "allele": "*27",
            "condition": "ankylosing spondylitis",
        },
    ),
    Row(
        "hla:HLA-C*06:02:association",
        gene="HLA-C",
        level=None,
        claim={
            "type": "hla_association",
            "gene": "HLA-C",
            "allele": "*06:02",
            "condition": "psoriasis",
        },
    ),
    Row(
        "hla:coeliac",
        gene="HLA-DQ",
        level=None,
        claim={
            "type": "hla_coeliac",
            "t1k": {"dq25": 0, "dq22": 0, "dq8": 1, "half": False},
            "confirm": CONFIRM,
        },
    ),
    Row(
        "hla:table",
        gene=None,
        level=None,
        claim={"type": "hla_table", "genes": [{"gene": "HLA-A"}, {"gene": "HLA-B"}]},
    ),
    Row(
        "mitomap:3243A>G",
        gene="MT-TL1",
        chrom="chrM",
        pos=3243,
        claim={
            "type": "mitomap",
            "allele": "m.3243A>G",
            "condition": "MELAS",
            "level": 0.3,
        },
    ),
    Row(
        "hhv6:ici",
        gene=None,
        level=None,
        claim={"type": "hhv6_ici", "species": "HHV-6B", "ratio": 1.02},
    ),
    Row(
        "roh:summary",
        gene=None,
        level=None,
        claim={"type": "roh_summary", "total_long": 12_020_000, "n_long": 2},
    ),
    Row(
        "bloodgroup:FY",
        gene=None,
        level=None,
        claim={"type": "blood_group", "system": "FY", "phenotype": "Fy(a-b+)"},
    ),
    Row(
        "ancestry:similarity",
        gene=None,
        level=None,
        claim={"type": "ancestry_similarity", "population": "EUR"},
    ),
    Row(
        "ancestry:admixture",
        gene=None,
        level=None,
        claim={
            "type": "ancestry_admixture",
            "proportions": {"AFR": 0.03, "EUR": 0.85, "MID": 0.12},
        },
    ),
    Row(
        "ancestry:neanderthal",
        gene=None,
        level=None,
        claim={"type": "ancestry_neanderthal", "share": 0.011324},
    ),
    Row(
        "trait:lactase",
        gene="LCT",
        level=None,
        claim={"type": "trait", "trait": "lactase", "result": "likely"},
    ),
    Row(
        "trait:ACTN3",
        gene="ACTN3",
        level=None,
        claim={"type": "trait", "trait": "ACTN3", "result": 2},
    ),
    Row(
        "trait:TAS2R38",
        gene="TAS2R38",
        level=None,
        claim={"type": "trait", "trait": "TAS2R38", "result": "PAV/AVI"},
    ),
    Row(
        "trait:MC1R",
        gene="MC1R",
        level=None,
        claim={"type": "trait", "trait": "MC1R", "result": "one strong"},
    ),
    Row(
        "trait:HERC2",
        gene="HERC2",
        level=None,
        claim={"type": "trait", "trait": "HERC2", "result": 2},
    ),
]


def test_headline_for_every_3f_claim_type(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """Each slice 3f claim type has its own result in the row; none falls back to the
    claim's type or to a condition alone."""
    seed(con, SLICE3F_ROWS)
    data = {**payload(con, None, NO_CACHE, lang="ru"), "default": "low|conflicting|"}
    feed = _rendered(data, tmp_path)["feed"]["text"]
    for shown in (
        "HLA-B: аллель HLA-B*27, анкилозирующий спондилит",
        "HLA-C: исследовательская ассоциация HLA-C*06:02, псориаз",
        "HLA-DQ: целиакия: найден DQ8 — результат скрининга",
        "таблица HLA: 2 гена",
        "MT-TL1: MITOMAP m.3243A>G, MELAS, уровень 30%",
        "встроенный HHV-6B, отношение глубин 1.02",
        "участки гомозиготности: 12.02 Мб в 2 участках",
        "группа крови FY: Fy(a-b+)",
        "ближе всего к популяции EUR",
        "доли предков: EUR 85%, MID 12%, AFR 3%",
        "доля неандертальской ДНК 1.13%",
        "LCT: сохранение лактазы у взрослых: вероятно",
        "ACTN3: R577X, белок быстрых мышечных волокон: копий аллеля эффекта 2",
        "TAS2R38: восприятие горького вкуса: PAV/AVI",
        "MC1R: варианты рыжих волос: один сильный вариант",
        "HERC2: цвет глаз: копий аллеля эффекта 2",
    ):
        assert shown in feed, shown
    for row in SLICE3F_ROWS:
        assert row.claim is not None
        assert f": {row.claim['type']}\n" not in feed, row.id


def test_the_closest_groups_line_names_the_second_references_group(
    tmp_path: Path,
) -> None:
    """A group the second reference confirms follows the usual line; "not confirmed" adds
    nothing to the line."""
    near = [{"group": "G.HO", "n": 7}, {"group": "A", "n": 30}]

    def feed(lang: Language, **claim: object) -> str:
        row = Row(
            "ancestry:closest",
            gene=None,
            level=None,
            topic="ancestry",
            claim={"type": "ancestry_closest", **claim},
        )
        store = tmp_path / f"{len(list(tmp_path.glob('*.duckdb')))}.duckdb"
        with connect(store) as fresh:
            seed(fresh, [row])
            data = payload(fresh, None, NO_CACHE, lang=lang)
        shown = _rendered({**data, "default": "low|conflicting|"}, tmp_path)
        return shown["feed"]["text"]

    confirmed = {"group": "G.HO", "status": "confirmed"}
    listed = "nearest reference groups, not ranked: G.HO (7), A (30)"
    second = "; a second reference has G.HO as the nearest group"
    assert f"{listed}{second}\n" in feed(
        "en", closest=near, independent_check=confirmed
    )
    unconfirmed = {"group": "G.HO", "status": "not_confirmed"}
    text = feed("en", closest=near, independent_check=unconfirmed)
    assert f"{listed}\n" in text and "second reference" not in text
    assert (
        "ближайшие референсные группы, без ранжирования: G.HO (7), A (30);"
        " во втором референсе ближайшая группа — G.HO\n"
    ) in feed("ru", closest=near, independent_check=confirmed)


def test_clinvar_strings_read_as_words(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """ClinVar's `_` and `|` show as a space and a comma: a title with no break point
    widened a phone's page."""
    long = "Conflicting_classifications_of_pathogenicity"
    seed(con, [Row("clinvar:77", pos=1077, classification=long, condition="a_b|c")])
    data = {**payload(con, None, NO_CACHE), "default": "low|conflicting|"}
    feed = _rendered(data, tmp_path)["feed"]["text"]
    assert "BRCA1: Conflicting classifications of pathogenicity, a b, c\n" in feed
    assert (
        "Conflicting classifications of pathogenicity (2★)" in feed and long not in feed
    )
    # What the row shows is what the search finds, and another source's text is its own.
    for typed in ("A b, C", "a_b|c"):
        found = _rendered(data, tmp_path, actions=[("search", typed, "input")])["feed"]
        assert "a b, c\n" in found["text"], typed
    con.execute(
        "UPDATE statement SET source_level = 'pgsc_calc 1.3', source = 'pgsc_calc'"
    )
    assert (
        " · pgsc_calc 1.3"
        in _rendered(payload(con, None, NO_CACHE), tmp_path)["feed"]["text"]
    )


def test_clinvar_subtitles_drop_placeholders_and_a_drug_row_names_its_drugs(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    told = "not_provided|Breast_cancer|See_cases|Ovarian_cancer|not_specified|A_b|C_d"
    drug = "not_specified|Thrombosis|warfarin_response_-_Dosage|Warfarin_response|x_response"
    # The shapes A3s leaves: a ClinVar drug row limited with its reason, the grade on the
    # ClinPGx row beside it.
    clinpgx = {"schema": "genomelab.claim/1", "type": "pharmgkb_clinical_annotation",
               "annotation_id": "1449", "gene": "MTHFR", "condition": "Toxicity",
               "drugs": [{"drug": "methotrexate"}]}  # fmt: skip
    seed(con, [Row("clinvar:20", pos=1020, condition=told),
               Row("clinvar:21", gene="VKORC1", pos=1021, topic="drugs", validity="limited",
                   classification="drug_response", condition=drug,
                   reason="graded on the VKORC1 gene call"),
               Row("pharmgkb:1449", gene="MTHFR", pos=1022, topic="drugs",
                   validity="moderate", claim=clinpgx)])  # fmt: skip
    con.execute(
        "UPDATE statement SET source_level = 'ClinPGx level 2A', source = 'pharmgkb'"
        " WHERE statement_id = 'pharmgkb:1449'"
    )
    data = {**payload(con, None, NO_CACHE), "default": "low|conflicting|"}
    lines = _rendered(data, tmp_path)["feed"]["text"].split("\n")
    [told_line] = [line for line in lines if "Breast cancer" in line]
    assert "Breast cancer, Ovarian cancer, A b" in told_line and "+1" in told_line
    assert not re.search("(?i)not provided|not specified|see cases|C d", told_line)
    [drug_line] = [line for line in lines if line.startswith("VKORC1")]
    assert "warfarin, x" in drug_line and "graded on the VKORC1 gene call" in drug_line
    assert not re.search("Thrombosis|Dosage|limited", drug_line)
    [clinpgx_line] = [line for line in lines if line.startswith("MTHFR")]
    assert "methotrexate" in clinpgx_line and "ClinPGx level 2A" in clinpgx_line
    assert "Toxicity" not in clinpgx_line


def test_typical_results_fold(con: duckdb.DuckDBPyConnection, tmp_path: Path) -> None:
    """The CPIC phenotype terms for a typical gene fold into one closed line per topic,
    opened by a search. Counts keep every row."""
    typical = Row("pharmcat:CYP2C9", gene="CYP2C9", level=None, topic="drugs",
                  gene_call={**GENE_CALL, "diplotype": "*1/*1", "phenotype": "Normal Metabolizer", "activity_score": 2.0}, claim=PGX_CLAIM)  # fmt: skip
    hla = replace(typical, id="pharmcat:HLA-B", gene="HLA-B",
                  gene_call={**GENE_CALL, "phenotype": "*57:01 negative; *58:01 negative"})  # fmt: skip
    seed(con, [typical, hla])
    data = {**payload(con, None, NO_CACHE), "default": "low|conflicting|"}
    normal = {"pharmcat:CYP2C9", "pharmcat:HLA-B"}
    assert {i for i, f in data["items"].items() if f["typical"]} == normal
    shown = _rendered(data, tmp_path)
    folds = [d for d in shown["feed"]["details"] if d["className"] == "fold"]
    assert len(folds) == 1 and not any(d["open"] for d in folds)
    n = len(data["views"]["low|conflicting|"]["findings"])
    assert shown["count"]["text"].startswith(f"Showing {n} of")
    found = _rendered(data, tmp_path, "#q=CYP2C9")["feed"]["details"]
    assert [d["open"] for d in found if d["className"] == "fold"] == [True]


def test_the_groups_say_whom_each_result_is_for(tmp_path: Path) -> None:
    """Four groups above the matrix, by `audience`: a doctor's and a prescriber's name their
    first five rows, the others a count by topic; each button opens the list it counted. They
    follow the thresholds only, and a closed or typical result is in none."""
    rows = [Row(f"clinvar:{30 + i}", gene=f"G{i}", pos=1030 + i) for i in range(7)]
    rows[6] = replace(rows[6], level="low")
    rows += [Row("clinvar:40", gene="CFTR", pos=1040, topic="carrier"),
             Row("pharmcat:CYP2D6", gene="CYP2D6", level=None, topic="drugs",
                 gene_call=GENE_CALL, claim=PGX_CLAIM),
             Row("pharmcat:CYP2C9", gene="CYP2C9", level=None, topic="drugs", claim=PGX_CLAIM,
                 gene_call={**GENE_CALL, "diplotype": "*1/*1", "phenotype": "Normal Metabolizer", "activity_score": 2.0}),
             Row("apoe:APOE", gene="APOE", level=None, topic="risks", claim={"type": "apoe"}),
             Row("traits:LCT", gene="LCT", level=None, topic="traits",
                 claim={"type": "trait", "trait": "lactase"})]  # fmt: skip
    con = connect(tmp_path / "groups.duckdb")
    seed(con, rows)
    data = {**payload(con, None, NO_CACHE), "default": "low|conflicting|"}
    page = _rendered(data, tmp_path)
    text = page["groups"]["text"]
    doctor = sum(
        i["audience"] == "doctor" and not i["sensitive"] for i in data["items"].values()
    )
    assert f"Show a doctor: {doctor} · Show whoever prescribes your medicines: " in text
    shown = [d["text"] for d in page["groups"]["details"] if d["className"] == "row"]
    assert sum(t.startswith("G") for t in shown) == 5
    assert any(t.startswith("CYP2D6") for t in shown)
    assert not any(g in text for g in ("CYP2C9", "APOE", "CFTR", "LCT"))
    opened = _rendered(data, tmp_path, actions=OPEN_TOPIC)["groups"]["text"]
    assert f"Show a doctor: {doctor + 1} · " in opened

    buttons = [b["text"] for b in page["groups"]["buttons"]]
    assert buttons[0] == f"Show all {doctor} results in the list"
    listed = _rendered(data, tmp_path, actions=[("groups/0", "", "click")])
    assert listed["count"]["text"].startswith(f"Showing {doctor} of")
    assert "for=doctor" in listed["#history"]["urls"][-1]
    chip = [b["text"] for b in listed["chips"]["buttons"]].index("Show a doctor ×")
    cleared = [("groups/0", "", "click"), (f"chips/{chip}", "", "click")]
    back = _rendered(data, tmp_path, actions=cleared)
    assert back["count"]["text"] == page["count"]["text"]

    searched = _rendered(data, tmp_path, "#q=G3")
    assert searched["groups"]["text"] == text
    changes = _rendered(data, tmp_path, "#tab=changes")
    assert changes["groups"]["hidden"] and not page["groups"]["hidden"]

    # A click in the matrix moves the counts, a topic does not, and a button drops both filters.
    strict = _rendered(data, tmp_path, actions=[("matrix/3", "", "click")])
    assert strict["groups"]["text"].startswith(f"Show a doctor: {doctor - 1} · ")
    assert _rendered(data, tmp_path, "#topic=drugs")["groups"]["text"] == text
    dropped = _rendered(
        data, tmp_path, "#topic=risks&q=G3", [("groups/0", "", "click")]
    )
    assert dropped["count"]["text"] == listed["count"]["text"]
    # A link carries the group and folds the groups; an edited link forgets it.
    linked = _rendered(data, tmp_path, "#for=doctor")
    assert linked["count"]["text"] == listed["count"]["text"]
    assert page["groups"]["open"] and not linked["groups"]["open"]
    edited = _rendered(data, tmp_path, "#for=doctor", [("window", "", "hashchange")])
    assert edited["count"]["text"] == page["count"]["text"]


def test_an_empty_group_rules_nothing_out(tmp_path: Path) -> None:
    """Nor does it deny a closed result: until the topic is opened each says that the topic
    is not shown, whatever was found."""
    con = connect(tmp_path / "empty.duckdb")
    seed(con, [Row("traits:LCT", gene="LCT", level=None, topic="traits",
                   claim={"type": "trait", "trait": "lactase"})])  # fmt: skip
    data = payload(con, None, NO_CACHE)
    for item in data["items"].values():
        item["audience"] = None
    for lang in LANGUAGES:
        own = dashboard.messages(lang)
        for actions, aside in (([], own["topic_aside"]), (OPEN_TOPIC, "")):
            shown = _rendered({**data, "lang": lang}, tmp_path, actions=actions)
            text = shown["groups"]["text"]
            assert text.count(own["group_empty"].replace("{aside}", aside)) == 3
            assert text.count(own["group_empty_family"].replace("{aside}", aside)) == 1


def test_the_medicines_tab_answers_by_either_name(tmp_path: Path) -> None:
    """The search finds a medicine by its name in either language or by its gene; a chip keeps
    one state; of one not in the list nothing is claimed, and no change is said of an unread gene."""
    rows = [Row("pharmcat:CYP2C9", gene="CYP2C9", level=None, topic="drugs", claim=PGX_CLAIM,
                gene_call={**GENE_CALL, "phenotype": "Normal Metabolizer", "activity_score": 2.0}),
            Row("pharmcat:NAT2", gene="NAT2", level=None, topic="drugs", claim=PGX_CLAIM,
                gene_call=GENE_CALL)]  # fmt: skip
    vus = {"type": "clinvar_germline", "classification": "Uncertain_significance"}
    rows.append(Row("clinvar:7", gene="CYP2C9", kind="watch", claim=vus))
    cftr = {"diplotype": "Reference/Reference", "phenotype": "ivacaftor non-responsive in CF patients"}  # fmt: skip
    rows.append(Row("pharmcat:CFTR", gene="CFTR", level=None, topic="drugs", claim=PGX_CLAIM, gene_call={**GENE_CALL, **cftr}))  # fmt: skip
    con = connect(tmp_path / "meds.duckdb")
    seed(con, rows)
    data = payload(con, None, NO_CACHE)

    def lines(query: str, *actions: tuple[str, str, str]) -> str:
        shown = _rendered(data, tmp_path, f"#tab=meds&q={query}", list(actions))
        return shown["meds"]["text"].replace("\n", " ")

    codeine = "codeine кодеин gene not read CYP2D6: gene not read"
    assert lines("codeine") == lines("Кодеин") == codeine
    no_change = "the guideline asks for no change at this result source: CPIC CYP2C9: read, *1/*2"  # fmt: skip
    assert no_change in lines("celecoxib") and "Also on this gene" not in codeine
    assert (
        "Also on this gene (CYP2C9): results whose effect is not settled: 1"
        in lines("celecoxib")
    )
    assert "certain CFTR variants, and none was found source: CPIC" in lines(
        "ivacaftor"
    )
    assert "typical" not in lines("celecoxib")
    data["beside"]["CYP2C9"]["unsettled"]["n"] = 3
    assert "settled: 3" in lines("celecoxib") and "and 2 more" in lines("celecoxib")
    for state, said in (
        ("listed", "these for long deletions: DPYD"),
        ("unrecorded", "kept no list"),
        ("none", "searched none"),
    ):
        data["searched"] = {"state": state, "genes": ["DPYD"], "n": 25}
        assert said in _rendered(data, tmp_path, "#tab=meds")["meds-searched"]["text"]
    hydralazine = lines("nat2")
    assert (
        "a result that matters for it source: CPIC NAT2: *1/*2, Intermediate"
        in hydralazine
    )
    assert "Chance of error not measured" in hydralazine
    to_ru = ("lang-ru", "", "click")
    assert lines("codeine", to_ru).startswith("кодеин codeine ген не прочитан")

    page = _rendered(data, tmp_path, "#tab=meds&q=aspirin")
    assert (
        page["meds"]["text"] == "" and "not in this list" in page["meds-none"]["text"]
    )
    assert not any(
        "not checked" in str(v)
        for k, v in dashboard.messages("en").items()
        if k.startswith("meds_")
    )
    assert not page["search"]["hidden"]
    assert page["matrix"]["hidden"] and page["groups"]["hidden"]
    page = _rendered(data, tmp_path, "#tab=meds")
    chips = [b["text"] for b in page["meds-chips"]["buttons"]]
    assert chips[0] == f"all: {len(data['medicines'])}"
    counts = [int(chip.rsplit(": ", 1)[1]) for chip in chips]
    assert counts[0] == sum(counts[1:])
    one = _rendered(data, tmp_path, "#tab=meds", [("meds-chips/1", "", "click")])
    assert "NAT2" in one["meds"]["text"] and "CYP2D6" not in one["meds"]["text"]


def test_the_guide_names_each_word_and_each_thing_left_out(tmp_path: Path) -> None:
    con = connect(tmp_path / "guide.duckdb")
    seed(con, [])
    data = payload(con, None, NO_CACHE)
    held = {lang: dashboard.messages(lang) for lang in LANGUAGES}
    for part in ("guide_terms", "guide_reasons"):
        assert list(held["en"][part]) == list(held["ru"][part])
    for lang, texts in held.items():
        shown = _rendered({**data, "lang": lang}, tmp_path, "#tab=guide")["guide"]
        entries = [*texts["guide_terms"].values(), *texts["guide_reasons"].values()]
        assert all(x in shown["text"].split("\n") for entry in entries for x in entry)
        # Each state of a medicine is explained under the words its line shows.
        said = texts["guide_terms"]["medicine"][1].lower()
        states = texts["medicine_states"].values()
        assert [state for state in states if state.lower() not in said] == []


def test_the_weak_section_is_no_finding(tmp_path: Path) -> None:
    """Closed, below the list, in both languages: a withheld value shows there with its mark and
    test, one of the closed topic only once it is opened, and no count or group moves."""

    def held(system: str, value: dict[str, Any], **claim: Any) -> dict[str, Any]:
        entry = {"reliability": "low", "reason": "not covered: unmeasured", "value": value,
                 "would_be": "finding", "significance": "normal", "confirm": "serology"}  # fmt: skip
        return {**claim, "system": system, "withheld": [entry]}

    ab = {"genotype": "ABO*A.01/ABO*B.01", "phenotype": "AB"}
    sizes = [{"repeats": 11, "ci": [11, 11]}, {"repeats": 12, "ci": [11, 19]}]
    rows = [Row("clinvar:1", gene="LDLR", pos=1001),
            Row("bloodgroup:ABO", kind="unassessed", level=None, topic="traits",
                claim=held("ABO", ab, type="blood_group")),
            Row("expansionhunter:CACNA1A", kind="unassessed", gene="CACNA1A", level=None,
                claim=held("", {"alleles": sizes}, type="repeat_expansion",
                           condition="spinocerebellar ataxia type 6"))]  # fmt: skip
    con = connect(tmp_path / "weak.duckdb")
    seed(con, rows)
    data = payload(con, None, NO_CACHE)
    score = {"decile": 8, "percentile": 74.0, "match_rate": 0.71}
    data["weak"].append({"id": "pgsc_calc:PGS7", "group": "score_part", "name": "gout",
                         "trait_efo": "EFO_0004340", "score": score, "part": 0.71, "why": "in 916 twins"})  # fmt: skip
    assert "expansionhunter:CACNA1A" in data["closed"]
    page = _rendered(data, tmp_path)
    without = _rendered({**data, "weak": []}, tmp_path)
    for part in ("count", "groups", "matrix", "chips", "feed", "hidden", "unassessed"):
        assert page[part] == without[part]
    text = page["weak"]["text"].replace("\n", " ")
    assert "Weak or unchecked: 2. None of it is a finding; the closed topic" in text
    assert "Blood groups read from DNA, never checked against a known answer;" in text
    assert "ABO :  AB, ABO*A.01/ABO*B.01  ·  more exact:  serology" in text
    assert (
        "under 75% could be read: 1 gout (PGS7) :  8th decile, 71% of the score read"
        in text
    )
    assert "more exact:  height, weight and waist measurement" in text
    assert "How it was checked in 916 twins" in text and "CACNA1A" not in text
    assert not page["weak"].get("open")
    assert not any(d["open"] for d in page["weak"]["details"])
    assert '<details class="note" id="weak"></details>' in render(data)
    opened = _rendered(data, tmp_path, actions=OPEN_TOPIC)["weak"]["text"]
    assert "unchecked: 3. None of it is a finding\n" in opened
    assert "repeats in each copy: 11, 12 (11–19)" in opened
    assert "up to 3 repeats off" in opened
    assert ": 0." in _rendered(data, tmp_path, "#q=LDLR")["weak"]["text"]
    russian = _rendered(data, tmp_path, "#q=abo", [("lang-ru", "", "click")])["weak"]
    assert "Слабое или непроверенное: 1." in russian["text"]
    assert "не для переливания" in russian["text"]
    assert "серологическое исследование" in russian["text"]
    for name in ("подагра", "gout"):  # a name is found in either language
        switched = _rendered(data, tmp_path, f"#q={name}", [("lang-ru", "", "click")])
        assert "меньше чем на 75%: 1\nподагра (PGS7)" in switched["weak"]["text"]
    assert "#weak," in _resource("dashboard.css").partition("@media print {")[2]


def test_the_russian_page_names_a_sources_terms_in_russian(tmp_path: Path) -> None:
    """A phenotype, a medicine, a condition and a test of the packaged lists read in Russian,
    and are found by it; an allele, a diplotype and an unlisted text stay as written."""
    cyp4f2 = {"diplotype": "*4/*5", "phenotype": "warfarin, unlisted response"}
    hla = {
        "diplotype": "*15:02/*58:01",
        "phenotype": "*15:02 positive; *57:01 negative",
    }
    rows = [Row("pharmcat:NAT2", gene="NAT2", level=None, topic="drugs", claim=PGX_CLAIM,
                gene_call=GENE_CALL),
            Row("pharmcat:CYP4F2", gene="CYP4F2", level=None, topic="drugs", claim=PGX_CLAIM,
                gene_call={**GENE_CALL, **cyp4f2}),
            Row("pharmcat:HLA-B", gene="HLA-B", level=None, topic="drugs", claim=PGX_CLAIM,
                gene_call={**GENE_CALL, **hla}),
            Row("hla:HLA-C*04:01", gene="HLA-C", level=None, topic="drugs",
                claim={"type": "hla_allele", "gene": "HLA-C", "allele": "*04:01",
                       "condition": "drug hypersensitivity (SJS)", "drugs": ["nevirapine"],
                       "confirm": "HLA typing in a laboratory"})]  # fmt: skip
    con = connect(tmp_path / "names.duckdb")
    seed(con, rows)
    data = payload(con, None, NO_CACHE)
    to_ru = ("lang-ru", "", "click")

    def text(url_hash: str, *actions: tuple[str, str, str]) -> str:
        page = _rendered(data, tmp_path, url_hash, list(actions))
        return (page["meds"] if "meds" in url_hash else page["feed"])["text"].replace(
            "\n", " "
        )

    shown = text("#tab=meds", to_ru)
    for said in (
        "NAT2: *1/*2, промежуточный метаболизатор",
        "HLA-B: *15:02 есть",
        "HLA-B*15:11: этот аллель не искали",
        "аллель HLA-C*04:01, лекарственная гиперчувствительность (синдром Стивенса",
        "точнее:  HLA-типирование в лаборатории",
    ):
        assert said in shown
    assert "CYP4F2: *4/*5, ответ на лечение: варфарин, unlisted" in text("", to_ru)
    english = text("#tab=meds")
    assert "Intermediate Metabolizer" in english
    assert not re.search("[а-я]{4}ый метаб", english)
    assert "HLA-C" in text("#q=гиперчувств", to_ru)


def test_the_hidden_line_names_each_reason_once(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    data = payload(con, None, NO_CACHE)
    data["views"]["medium|moderate|"]["hidden"] = {
        "research_association": 209569,
        "unassessed:research_association": 596,
        "reliability_below:medium": 105,
        "validity_below:moderate": 1320,
    }
    lines = _rendered(data, tmp_path)["hidden"]["text"].split("\n")
    research = dashboard.messages("en")["research_hidden"]
    assert [line for line in lines if research in line] == [f"210,165 {research}"]
    assert "211,590" in lines[0] and len(lines) == 4
    assert any(line.startswith("1,320 ") for line in lines)


def test_mc1r_two_strong_names_copies() -> None:
    """MC1R's "two strong" counts copies (one strong variant on both is two), so its label
    names copies, not variants, in each language."""
    en, ru = dashboard.messages("en"), dashboard.messages("ru")
    assert en["trait_results"]["two strong"] == "two copies with a strong variant"
    assert ru["trait_results"]["two strong"] == "две копии с сильным вариантом"


# --- the page's language --------------------------------------------------------------------


def test_english_page_names_each_view(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """The English page names the levels, the topics, a percentile, a decile, a gene call,
    a genotype's reliability, a weak score and the empty states, in English."""
    pgs = next(r for r in RESULT_ROWS if r.id == "pgsc_calc:PGS000018")
    weak = replace(
        pgs,
        id="pgsc_calc:PGS004885",
        claim={"type": "pgs", "condition": "depression", "weak": True},
    )
    assert pgs.effect is not None
    decile = replace(
        pgs,
        id="pgsc_calc:PGS000001",
        claim={"type": "pgs", "condition": "asthma"},
        effect={**pgs.effect, "score": {**pgs.effect["score"], "decile": 1}},
    )
    seed(con, [*RESULT_ROWS, *SLICE3F_ROWS, weak, decile])
    data = payload(con, None, NO_CACHE)
    assert data["lang"] == "en"
    shown = _rendered({**data, "default": "low|conflicting|"}, tmp_path)
    assert "HTT" not in shown["feed"]["text"] + shown["topic"]["text"]
    shown = _rendered(
        {**data, "default": "low|conflicting|"}, tmp_path, actions=OPEN_TOPIC
    )
    feed = shown["topic"]["text"] + shown["feed"]["text"]
    for text in (
        "Coronary artery disease: 91.5th percentile",
        "depression: 91.5th percentile, weak predictive power",
        "asthma: 1st decile",
        "CYP2D6: *1/*2, Intermediate Metabolizer",
        "reliability high, calls: BCyrius *1/*2; Aldy *1/*2",
        "0/1, reliability high, chance of error 1.0e-4 (measured on GIAB reference samples, DNBSEQ-T7)",
        "Y haplogroup R1b-M269",
        "HTT: CAG 17/20, normal",
        "HLA table: 2 genes",
        "runs of homozygosity: 12.02 Mb in 2 runs",
        "Strength of evidence: \nstrong",
        "\nmed.\n",
    ):
        assert text in feed, text
    assert not re.search("[а-яё]", feed, re.IGNORECASE)
    matrix = shown["matrix"]["text"]
    assert all(name in matrix for name in ("high only", "any genotype", "any evidence"))
    chips = shown["chips"]["text"].split("\n")
    assert chips[:4] == ["All topics", "Risks", "Carrier status", "Drugs"]
    assert (
        shown["excluded"]["text"] == "Excluded by screening\nno exclusions among"
        " what this run assessed"
    )
    assert shown["count"]["text"].endswith(" results · actionable first")
    hidden = _rendered(data, tmp_path)["hidden"]["text"]
    assert "with a genotype below “medium”" in hidden
    assert "Pick a cell lower or further left to see them" in hidden


def test_english_count_is_singular_for_one(
    tmp_path: Path, con: duckdb.DuckDBPyConnection
) -> None:
    con.execute("DELETE FROM statement WHERE statement_id <> 'clinvar:1'")
    shown = _rendered(payload(con, None, NO_CACHE), tmp_path)
    assert shown["count"]["text"] == "Showing 1 of 1 result · actionable first"


@pytest.mark.parametrize(
    ("env", "flag", "lang", "tab"),
    [
        (None, None, "en", "Feed"),
        ("ru", None, "ru", "Лента"),
        ("ru", "en", "en", "Feed"),
        (None, "ru", "ru", "Лента"),
    ],
)
def test_page_language_is_flag_then_env_then_english(
    con: duckdb.DuckDBPyConnection,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    env: str | None,
    flag: str | None,
    lang: str,
    tab: str,
) -> None:
    con.close()
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    if env is None:
        monkeypatch.delenv("GENOKEEPER_LANG", raising=False)
    else:
        monkeypatch.setenv("GENOKEEPER_LANG", env)
    out = tmp_path / "dashboard.html"
    db = str(tmp_path / "genomelab.duckdb")
    args = ["dashboard", "--db", db, "--cache", str(NO_CACHE), "--out", str(out)]
    assert main([*args, *(["--lang", flag] if flag else [])]) == 0
    page = out.read_text(encoding="utf-8")
    assert page.startswith(f'<!doctype html>\n<html lang="{lang}">')
    assert f'id="tab-feed">{tab}</button>' in page
    assert _page_data(page)["lang"] == lang


def test_unknown_language_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("GENOKEEPER_LANG", "fr")
    out = tmp_path / "dashboard.html"
    assert (
        main(["dashboard", "--db", str(tmp_path / "x.duckdb"), "--out", str(out)]) == 2
    )
    [err] = capsys.readouterr().err.splitlines()
    assert err.startswith("genokeeper dashboard: unknown language 'fr'")
    assert not out.exists()


def test_an_explanation_in_one_language_is_shown_in_it_and_marked(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """Explanations of the Russian cache alone stand on both pages: unmarked on the Russian
    one, marked `lang="ru"` on the English one; the English source texts the other way."""
    ghr = write_medlineplus(
        tmp_path / "lab" / "medlineplus" / "20261020" / MEDLINEPLUS_FILE,
        gene("BRCA1", "The BRCA1 gene makes a protein."),
        condition("hboc", "Hereditary breast ovarian cancer", "A condition."),
    )
    medlineplus = load_medlineplus(ghr)
    cache = tmp_path / "explanations"
    findings = list(payload(con, None, NO_CACHE)["items"].values())

    def ask(prompt: str) -> str:
        own = re.search(r'"id": "([^"]+)"', prompt[prompt.index("\n{\n") :])
        assert own is not None
        return json.dumps({"title": "Заголовок", "text": "Текст.", "cites": [own[1]]})

    explain(findings, medlineplus, cache, ask, lang="ru")
    data = payload(con, None, cache, medlineplus)
    assert list(data["items"]["clinvar:1"]["explanations"]) == ["ru"]
    data["items"]["clinvar:1"]["validity"]["reason"] = "a source's own words"
    for lang, marked in (("en", "ru"), ("ru", "en")):
        feed = _rendered({**data, "lang": lang}, tmp_path)["feed"]
        assert "Текст." in feed["text"]
        assert {x["attrs"]["lang"] for x in feed["foreign"]} == {marked}
        assert ("Текст." in [x["text"] for x in feed["foreign"]]) == (lang == "en")


def test_the_switch_changes_the_language_in_place(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """The switch turns every text and keeps the tab, the filters, the search, the opened
    topic and rows; the page reads as one written in that language, the choice is kept where the
    browser keeps one, and it wins over the language the page was written for."""
    seed(con, SENSITIVE_ROWS)
    data = payload(con, None, NO_CACHE)
    assert data["lang"] == "en" and set(data["messages"]) == set(LANGUAGES)
    view = "#tab=feed&rel=0&ev=0&q=a"
    to_ru = ("lang-ru", "", "click")
    texts = ("feed", "topic", "chips", "matrix", "count", "footer", "page-title", "tab-feed")  # fmt: skip
    own = _rendered({**data, "lang": "ru"}, tmp_path, view, OPEN_TOPIC)
    for actions in ([*OPEN_TOPIC, to_ru], [to_ru, *OPEN_TOPIC]):
        shown = _rendered(data, tmp_path, view, actions)
        for name in texts:
            assert shown[name]["text"] == own[name]["text"], name
        assert shown["#storage"] == {"genokeeper-lang": "ru"}
        assert shown["#lang"] == {"lang": "ru"}
    back = _rendered(data, tmp_path, view, [to_ru, ("lang-en", "", "click")])
    first = _rendered(data, tmp_path, view)
    assert all(back[k]["text"] == first[k]["text"] for k in first if k[0] != "#")
    kept = _rendered(data, tmp_path, view, stored="ru")
    assert kept["page-title"]["text"] == "Результаты генома"
    assert _rendered(data, tmp_path, view, stored="xx")["#lang"] == {"lang": "en"}
    changes = _rendered(data, tmp_path, "#tab=changes", [to_ru])
    assert not changes["changes-view"]["hidden"] and changes["feed-view"]["hidden"]
    [*_, last] = _rendered(data, tmp_path, view, [("feed/open", "", ""), to_ru])[
        "feed"
    ]["details"]
    assert last["open"]
    refused = _rendered(data, tmp_path, view, [to_ru], stored="refused")
    for page in (refused, _rendered(data, tmp_path, view, [to_ru])):
        ru = dashboard.messages("ru")
        assert page["intended-use"]["text"] == ru["intended_use"]
        assert page["search"]["attrs"]["placeholder"] == ru["search_placeholder"]
        assert "меньше 0,1\xa0%" in page["feed"]["text"]
        pressed = [page[f"lang-{name}"]["attrs"]["aria-pressed"] for name in LANGUAGES]
        assert pressed == ["false", "true"]


@pytest.mark.parametrize("tab", ["feed", "changes"])
def test_the_switch_keeps_the_readers_place(tmp_path: Path, tab: str) -> None:
    """The row at the top of the window stays there, on the Changes tab a table's row too."""
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    with open_store(reports / "genomelab.duckdb") as con:
        data = payload(con, None, NO_CACHE, reports=reports, lab=lab)
    moved = [("window/scroll", "65", ""), ("lang-ru", "", "click")]
    shown = _rendered(data, tmp_path, f"#tab={tab}&rel=0&ev=0&tier=all", moved)
    assert shown["#scroll"] == {"y": 95}  # 5 px into the fourth row, now 90 px down
    if tab == "changes":
        chips = [b["text"] for b in shown["change-chips"]["buttons"]]
        assert "генотип" in chips and not any("cause_" in chip for chip in chips)


# --- the HG002 demo: the view from the URL, and a demo lab -----------------------------------


def test_view_from_url_hash(con: duckdb.DuckDBPyConnection, tmp_path: Path) -> None:
    """`#tab=…&rel=…&ev=…&topic=…&q=…` opens that view; an unknown key or value is ignored;
    a control that moves writes the view back with `history.replaceState`."""
    data = payload(con, None, NO_CACHE)
    shown = _rendered(data, tmp_path, "#tab=changes&rel=2&ev=3&q=CYP2D6")
    assert _cell(shown) == (2, 3)
    assert shown["search"]["value"] == "CYP2D6"
    assert (shown["tab-changes"]["className"], shown["feed-view"]["hidden"]) == (
        "tab on",
        True,
    )
    assert shown["#history"]["urls"] == []  # loading writes nothing back
    feed = _rendered(data, tmp_path, "#rel=2&ev=3&topic=drugs&q=CYP2D6")["feed"]
    assert "CYP2D6" in feed["text"] and "BRCA1" not in feed["text"]
    ignored = "#tab=nope&rel=3&ev=-1&ev=1.5&topic=nope&zz=1&q=%E0%A4%A"
    shown = _rendered(data, tmp_path, ignored)
    assert _cell(shown) == (1, 2)
    assert (shown["tab-feed"]["className"], shown["search"]["value"]) == ("tab on", "")
    # The bottom row's moderate cell: any genotype, the default evidence.
    click = [("matrix/10", "", "click")]
    moved = _rendered(data, tmp_path, "#tab=changes&q=CYP2D6", click)
    assert moved["#history"]["urls"] == ["#tab=changes&rel=0&ev=2&q=CYP2D6"]
    assert _cell(moved) == (0, 2)
    # An edited hash on the open page is its view, from the defaults; nothing is written back.
    edit = [("search", "BRCA", "input"), ("window", "#rel=2&ev=3", "hashchange")]
    shown = _rendered(data, tmp_path, "#tab=changes&topic=risks", edit)
    assert _cell(shown) == (2, 3)
    assert (shown["tab-feed"]["className"], shown["search"]["value"]) == ("tab on", "")
    assert "CYP2D6" in shown["feed"]["text"] and len(shown["#history"]["urls"]) == 1


@pytest.mark.parametrize(
    "url_hash",
    [
        "#constructor=1",
        "#__proto__=1",
        "#toString=1",
        "#topic=constructor",
        "#valueOf=1&hasOwnProperty=2",
    ],
)
def test_a_hash_of_inherited_names_leaves_the_default_view(
    con: duckdb.DuckDBPyConnection, tmp_path: Path, url_hash: str
) -> None:
    shown = _rendered(payload(con, None, NO_CACHE), tmp_path, url_hash)
    assert _cell(shown) == (1, 2) and "BRCA1" in shown["feed"]["text"]


def test_the_search_is_run_once_per_typed_text(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """The twelve cells, the chips and the feed count from one pass over the rows per
    typed text: a click on a cell or a chip reads no row's search string again."""
    data = payload(con, None, NO_CACHE)
    n = len(data["items"])

    def reads(*actions: tuple[str, str, str]) -> int:
        return _rendered(data, tmp_path, actions=list(actions))["#reads"]["count"]

    loaded = reads()
    assert reads(("matrix/3", "", "click"), ("chips/1", "", "click")) == loaded
    typed = reads(("search", "D", "input"), ("search", "DM", "input"))
    assert typed == loaded + 2 * n


# The matrix's rows, top down, and its columns, left to right.
_MATRIX = list(product(Level, reversed(Validity)))


def _cell(shown: dict[str, dict[str, Any]]) -> tuple[int, int]:
    """The matrix's pressed cell as the hash's `rel` and `ev`."""
    buttons = shown["matrix"]["buttons"]
    [at] = [i for i, b in enumerate(buttons) if b["attrs"]["aria-pressed"] == "true"]
    return 2 - at // 4, at % 4


def test_matrix_counts_each_pair_under_topic_and_search(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """No slider remains: 12 cells count the findings each pair keeps under the topic and
    the search, following both; the default pair is marked and pressed."""
    data = payload(con, None, NO_CACHE)
    assert 'type="range"' not in render(data)

    def counts(topic: str, typed: str = "") -> list[str]:
        views = [data["views"][f"{r}|{v}|{topic}"]["findings"] for r, v in _MATRIX]
        return [str(sum(typed in data["items"][i]["search"] for i in v)) for v in views]

    def shown_counts(shown: dict[str, dict[str, Any]]) -> list[str]:
        return [b["text"].split("\n")[0] for b in shown["matrix"]["buttons"]]

    shown = _rendered(data, tmp_path)
    assert shown_counts(shown) == counts("") and len(set(counts(""))) > 2
    cells = shown["matrix"]["buttons"]
    assert [i for i, b in enumerate(cells) if "default" in b["className"]] == [6]
    assert cells[6]["text"] == f"{counts('')[6]}\ndefault" and _cell(shown) == (1, 2)
    # Each cell's name holds its count and both thresholds; a column head never breaks
    # inside a word, its short form shown on a phone.
    m = dashboard.messages("en")
    for (r, v), cell, n in zip(_MATRIX, cells, counts(""), strict=True):
        name = cell["attrs"]["aria-label"]
        assert name.startswith(f"{n} ") and m["matrix_rows"][r] in name
        assert m["matrix_columns"][v] in name
    assert not re.search(r"\.matrix \{[^}]*anywhere", _resource("dashboard.css"))
    assert all(s in shown["matrix"]["text"] for s in m["matrix_columns_short"].values())
    carrier = [b["text"] for b in shown["chips"]["buttons"]].index("Carrier status")
    chip = _rendered(data, tmp_path, actions=[(f"chips/{carrier}", "", "click")])
    assert shown_counts(chip) == counts("carrier") != counts("")
    typed = _rendered(data, tmp_path, actions=[("search", "DMD", "input")])
    assert shown_counts(typed) == counts("", "dmd") != counts("")


def test_an_empty_chip_says_where_its_rows_are_and_moves_there(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """At high|strong no carrier finding shows; the nearest pair that shows one is
    medium|moderate (two steps; high|any evidence is three)."""
    data = payload(con, None, NO_CACHE)
    texts = [
        b["text"] for b in _rendered(data, tmp_path, "#rel=2&ev=3")["chips"]["buttons"]
    ]
    [at] = [i for i, text in enumerate(texts) if text.startswith("Carrier status")]
    assert texts[at] != "Carrier status" and "moderate or more" in texts[at]
    moved = _rendered(data, tmp_path, "#rel=2&ev=3", [(f"chips/{at}", "", "click")])
    assert _cell(moved) == (1, 2) and moved["#history"]["urls"] == [
        "#tab=feed&topic=carrier"
    ]


def test_the_footer_folds_its_versions(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    footer = _rendered(payload(con, None, NO_CACHE), tmp_path)["footer"]
    first = footer["text"].split("\n")[0]
    assert RUN in first and "2026-10-11" in first and "deepvariant" not in first
    [fold] = footer["details"]
    assert not fold["open"] and "deepvariant 1.10.0" in fold["text"]


def test_a_matrix_click_sets_the_view(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    data = payload(con, None, NO_CACHE)
    shown = _rendered(data, tmp_path, actions=[("matrix/3", "", "click")])
    assert shown["#history"]["urls"] == ["#tab=feed&rel=2&ev=3"]
    assert _cell(shown) == (2, 3)
    n = len(data["views"]["high|strong|"]["findings"])
    assert n != len(data["views"]["medium|moderate|"]["findings"])
    assert shown["count"]["text"].startswith(f"Showing {n} of ")


def test_explanation_tooltip_names_the_model_and_a_demo(
    con: duckdb.DuckDBPyConnection, tmp_path: Path
) -> None:
    """An explanation's text, its gist and its label carry the tooltip naming the model;
    "for this demo" only on a demo lab's page; the gist leads."""
    ghr, cache = _explained(con, tmp_path)
    data = payload(con, None, cache, load_medlineplus(ghr))
    own = _rendered(data, tmp_path)["feed"]["titled"]
    demo = _rendered({**data, "demo": True}, tmp_path)["feed"]
    assert MODEL == "claude-opus-5-5" and own and len(own) == len(demo["titled"])
    assert own[0]["text"] == "Объяснение." and own[1]["text"].startswith("Written by")
    m = dashboard.messages("en")
    tip = m["explanation_tooltip"].format(model="Opus 5.5", demo="")
    on_demo = m["explanation_tooltip"].format(model="Opus 5.5", demo=m["for_this_demo"])
    for shown, text in ((own[:2], tip), (demo["titled"][:2], on_demo)):
        for node in shown:
            assert (node["attrs"]["title"], node["attrs"]["aria-description"]) == (
                text,
                text,
            )
    assert "демо" in dashboard.messages("ru")["for_this_demo"]
    # A dated model id reads as its name and version, without the date; a gist leads.
    for item in data["items"].values():
        item["explanations"]["en"].update(
            model="claude-sonnet-4-20250514", gist="You likely X."
        )
    gisted = _rendered(data, tmp_path)["feed"]["titled"]
    assert [node["text"] for node in gisted[:2]] == ["You likely X.", "Объяснение."]
    assert gisted[0]["attrs"]["title"].startswith("Generated automatically by Sonnet 4")
    assert gisted[0]["attrs"]["title"] == gisted[1]["attrs"]["title"]


def test_demo_lab_has_no_check_block(tmp_path: Path) -> None:
    """A demo lab (its folder holds `DEMO_MARKER`) has no update check to report: the tab's data
    leaves the block out and the page shows none; any other lab without a check reads
    "never ran"."""
    reports, lab = tmp_path / "reports", tmp_path / "lab"
    _history(reports)
    lab.mkdir()
    (lab.parent / DEMO_MARKER).write_text("{}")
    with open_store(reports / "genomelab.duckdb") as con:
        data = payload(con, None, NO_CACHE, reports=reports, lab=lab)
    assert "check" not in data["changes"]
    assert _rendered(data, tmp_path, "#tab=changes")["check"]["text"] == ""
    (lab.parent / DEMO_MARKER).unlink()
    assert _changes(reports, lab)["check"] == {
        "ran_at": None,
        "newer": [],
        "failed": [],
        "stale_days": 35,
    }


def test_a_reference_result_cpic_names_otherwise_folds(
    con: duckdb.DuckDBPyConnection,
) -> None:
    """CPIC's terms for a gene with no variant of note (RYR1 and CACNA1S "Uncertain
    Susceptibility", CFTR's "ivacaftor non-responsive", a gene CPIC gives no phenotype read
    by its drugs) fold only at a reference diplotype; beside a variant they stay shown."""

    def gene(name: str, diplotype: str, phenotype: str) -> Row:
        call = {**GENE_CALL, "diplotype": diplotype, "phenotype": phenotype}
        return Row(f"pharmcat:{name}", gene=name, level=None, topic="drugs",
                   gene_call=call, claim=PGX_CLAIM)  # fmt: skip

    vkorc1 = "rs9923231 reference (C)/rs9923231 {}"
    seed(con, [gene("CACNA1S", "Reference/Reference", "Uncertain Susceptibility"),
               gene("CFTR", "Reference/Reference", "ivacaftor non-responsive in CF patients"),
               gene("RYR1", "Reference/c.1840C>T", "Uncertain Susceptibility"),
               gene("VKORC1", vkorc1.format("reference (C)"), "warfarin response"),
               gene("CYP4F2", "*1/*1", "warfarin response")])  # fmt: skip
    data = payload(con, None, NO_CACHE)
    assert {i for i, f in data["items"].items() if f["typical"]} == {
        "pharmcat:CACNA1S",
        "pharmcat:CFTR",
        "pharmcat:VKORC1",
        "pharmcat:CYP4F2",
    }
    later = "20261101T120000Z-bbbbbb"
    seed(con, [gene("VKORC1", vkorc1.format("variant (T)"), "warfarin response")], later)  # fmt: skip
    assert not payload(con, later, NO_CACHE)["items"]["pharmcat:VKORC1"]["typical"]
