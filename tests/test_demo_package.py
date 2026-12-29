"""`python -m genokeeper.demo package OUT`: a fresh, path-scrubbed store and the site's pages,
refused (nothing under a final name) when a needle survives in any output."""

import hashlib
import html
import json
import os
import re
import shutil
from dataclasses import replace
from importlib.resources import files
from pathlib import Path
from typing import Any

import duckdb
import pytest
from fixtures.demo_site import RUN1, RUN2, seeded
from fixtures.medlineplus_mini import gene, write_medlineplus
from fixtures.store_mini import Row

import genokeeper
from genokeeper import changes, refresh_log
from genokeeper.calibrate.classes import BandTerms, ClassTable, Share, write_classes
from genokeeper.calibrate.table import VERSION_KEYS, CalibrationTable
from genokeeper.calibrate.tables import REPORT, TABLES, folder
from genokeeper.config import GRADING_FILE, load_grading
from genokeeper.dashboard import csp_sha256, messages
from genokeeper.demo import (
    MANIFEST,
    REFRESH_LOG_FILE,
    SHIPPED,
    SITE_FILES,
    STORE_FILE,
    demo_paths,
)
from genokeeper.demo import package as pkg
from genokeeper.demo.frame import (
    CALIBRATION_NOTE,
    CALIBRATION_PAGE,
    FRAME,
    TABLE_SAMPLES,
    TERMS,
    TERMS_SUMMARY,
)
from genokeeper.demo.install import QUESTIONS
from genokeeper.demo.package import Leak, package, scan_bytes, scan_paths
from genokeeper.evidence.clinvar import DOMINANT_NOTE
from genokeeper.evidence.medlineplus import MEDLINEPLUS_FILE
from genokeeper.explain import LOOSEST, explain, newest_medlineplus
from genokeeper.query import Filters, open_store, query
from genokeeper.sources.research import RESEARCH_LAYERS
from genokeeper.store.db import (
    SCHEMA_VERSION,
    Level,
    Validity,
    connect,
    export_snapshots,
)

# Seven changes: 1 and 2 enter or leave the default list, 6 leaves and 7, 8 enter the list of
# everything called, 3 and 4 change their grading inside both; 5 stays as it was.
BEFORE = {"clinvar:1": "limited", "clinvar:2": "strong", "clinvar:3": "conflicting"}
BEFORE |= {"clinvar:4": "moderate", "clinvar:5": "strong", "clinvar:6": "limited"}
AFTER = {**BEFORE, "clinvar:1": "strong", "clinvar:2": "conflicting"}
AFTER |= {"clinvar:3": "limited", "clinvar:4": "strong", "clinvar:7": "limited"}
AFTER = {sid: v for sid, v in AFTER.items() if sid != "clinvar:6"} | {
    "clinvar:8": "limited"
}
LEVELS = {
    "clinvar:5": "low",
    "clinvar:6": "medium",
    "clinvar:7": "low",
    "clinvar:8": "low",
}
# The landing's three counts: every change, then the entered or left at each list.
TIERS = ((LOOSEST, True), (LOOSEST, False), (Filters(), False))
M = messages("en")
# `SCALES` in the dashboard's `common.js`: `rel=<i>` and `ev=<i>` index these.
REL = (Level.LOW, Level.MEDIUM, Level.HIGH)
EV = (Validity.CONFLICTING, Validity.LIMITED, Validity.MODERATE, Validity.STRONG)
SITE = "https://genokeeper.github.io/genokeeper/social.png"


def _rows(validity: dict[str, str]) -> list[Row]:
    return [
        Row(
            sid,
            gene=f"GENE{sid[-1]}",
            pos=1000 + int(sid[-1]),
            validity=v,
            level=LEVELS.get(sid, "high"),
        )
        for sid, v in validity.items()
    ]


def _lab(tmp_path: Path) -> tuple[Path, Path]:
    """A home holding a lab whose demo root holds a two-run store with the maintainer's
    paths planted (JSON, `VARCHAR[]`), its refresh-log record, and one table's report."""
    home = tmp_path / "Users" / "someone"
    lab = home / "genome-lab"
    root = demo_paths(lab)
    with connect(seeded(lab, _rows(BEFORE), _rows(AFTER))) as con:
        tools = {"clinvar": "20261108", "deepvariant": "1.10.0"}
        con.execute(
            "UPDATE run SET tools = ? WHERE run_id = ?", [json.dumps(tools), RUN2]
        )
        inputs = {
            "fastq": f"{root.repo}/raw/r1.fq.gz",
            "clinvar38": {"path": f"{lab}/clinvar/x.vcf.gz", "sha256": "ab"},
            "vep": f"{lab}/vep/cache",
            "grading": {"path": str(GRADING_FILE)},
        }
        con.execute("UPDATE run SET inputs = ?", [json.dumps(inputs)])
        con.execute(
            "UPDATE call SET warnings = ? WHERE run_id = ? AND vid LIKE '%:1001:%'",
            [["first", f"log at {lab}/work/x.log"], RUN2],
        )
    report = folder(lab, "stage3") / REPORT
    report.parent.mkdir(parents=True)
    report.write_text(f"measured <b>on</b> {lab}/calibration/hg002\n")
    return lab, home


def _package(tmp_path: Path) -> Path:
    lab, home = _lab(tmp_path)
    return package(
        lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True
    )


def _needles(tmp_path: Path) -> dict[str, str]:
    home = tmp_path / "Users" / "someone"
    lab = home / "genome-lab"
    return {str(i): str(p) for i, p in enumerate((home, lab, demo_paths(lab).repo))}


def _read(out: Path, name: str) -> str:
    return (out / name).read_text(encoding="utf-8")


def _page_data(page: str) -> dict[str, Any]:
    [text] = re.findall(
        r'<script type="application/json" id="data">(.*?)</script>', page, re.DOTALL
    )
    return json.loads(text)


def _report(
    out: Path, tmp_path: Path, f: Filters = TIERS[2][0], every: bool = False
) -> dict[str, Any]:
    """`changes.report` at `f` (the default filters) over the shipped store, as the demo
    folder will have it: its snapshots exported, a lab holding the shipped refresh log."""
    reports, lab = tmp_path / "check" / "reports", tmp_path / "check" / "lab"
    with open_store(out / STORE_FILE, files=True) as con:
        export_snapshots(con, reports / "snapshots")
    (lab / "refresh").mkdir(parents=True)
    shutil.copyfile(out / REFRESH_LOG_FILE, lab / "refresh" / refresh_log.LOG)
    return changes.report(
        reports,
        lab,
        base=None,
        run=None,
        f=f,
        every=every,
        gene=None,
        marker=None,
        text=None,
    )


def test_shipped_store_bytes_hold_no_planted_path(tmp_path: Path) -> None:
    out = _package(tmp_path)
    assert scan_bytes(out / STORE_FILE, _needles(tmp_path)) == []
    assert str(tmp_path).encode() not in (out / STORE_FILE).read_bytes()
    with open_store(out / STORE_FILE) as con:
        rows = con.execute("SELECT inputs FROM run").fetchall()
    assert {json.loads(inputs)["fastq"] for (inputs,) in rows} == {
        "<demo>/raw/r1.fq.gz"
    }
    assert json.loads(rows[0][0])["clinvar38"]["path"] == "<lab>/clinvar/x.vcf.gz"
    assert json.loads(rows[0][0])["vep"] == "<lab>/vep/cache"
    grading = json.loads(rows[0][0])["grading"]["path"]
    assert grading == "<genokeeper>/config/grading.toml"


@pytest.mark.parametrize(
    "planted", ["{elsewhere}/config/grading.toml", "~/Dev/genokeeper/config/g.toml"]
)
def test_scan_refuses_any_absolute_path_left(tmp_path: Path, planted: str) -> None:
    """A path under neither root, lab nor checkout (the grading config of another checkout,
    or one the home rewrite already shortened) survives every rewrite: the scan names it."""
    lab, home = _lab(tmp_path)
    path = planted.format(elsewhere=tmp_path / "elsewhere")
    with connect(demo_paths(lab).reports / STORE_FILE) as con:
        con.execute("UPDATE run SET inputs = ?", [json.dumps({"grading": path})])
    with pytest.raises(Leak, match=r"^refusing to package: run\.inputs: a path$"):
        package(lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True)
    assert os.listdir(tmp_path / "out") == []


@pytest.mark.parametrize(
    ("text", "leaks"),
    [
        ("<td>/Users/me/x</td>", True),
        ("file:///Users/me/x", True),
        ('{"vep": "cache:/opt/vep/x"}', True),
        ("/Users/Михаил/x", True),
        ("&lt;lab&gt;/a/b, <lab>/vep/c, \\u003cdemo>/raw/r1.fq.gz", False),
        ("https://pubmed.ncbi.nlm.nih.gov/1/, ~/genokeeper-demo, 1/2/3 *1/*2", False),
    ],
)
def test_scan_paths_after_any_character(tmp_path: Path, text: str, leaks: bool) -> None:
    """A path after a tag, a scheme, a key or in any script is one; a placeholder's own
    path, a web URL and the demo folder's default are not."""
    page = tmp_path / "page.html"
    page.write_text(text, encoding="utf-8")
    assert bool(scan_paths(page)) == leaks


def test_scrub_covers_list_columns(tmp_path: Path) -> None:
    out = _package(tmp_path)
    with open_store(out / STORE_FILE) as con:
        found = con.execute(
            "SELECT warnings FROM call WHERE run_id = ? AND vid LIKE '%:1001:%'", [RUN2]
        ).fetchone()
    assert found == (["first", "log at <lab>/work/x.log"],)


def test_scan_refuses_planted_path_in_any_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    home = tmp_path / "Users" / "someone"
    scrub = pkg.scrub

    def scrub_then_plant(con: duckdb.DuckDBPyConnection, replacements: Any) -> None:
        scrub(con, replacements)
        con.execute("CREATE TABLE notes (body VARCHAR)")
        con.execute("INSERT INTO notes VALUES (?)", [f"kept {home}/x"])

    monkeypatch.setattr(pkg, "scrub", scrub_then_plant)
    with pytest.raises(Leak, match=r"notes\.body"):
        _package(tmp_path)
    assert os.listdir(tmp_path / "out") == []


def test_scan_reads_the_refresh_log(tmp_path: Path) -> None:
    """The log is copied as it is: the scan of the shipped files is its only control."""
    lab, home = _lab(tmp_path)
    with (demo_paths(lab).repo / "lab" / "refresh" / refresh_log.LOG).open("a") as log:
        log.write(f"cut at {home}/x\n")
    with pytest.raises(
        Leak, match=f"^refusing to package: {REFRESH_LOG_FILE}: the home"
    ):
        package(lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True)
    assert os.listdir(tmp_path / "out") == []


def test_private_ids_are_read_as_the_guard_reads_them(tmp_path: Path) -> None:
    """`grep -E`'s POSIX classes, in a page alone; a pattern it cannot read refuses."""
    lab, home = _lab(tmp_path)
    (folder(lab, "stage3") / REPORT).write_text("kit KIT-0042\n")
    ids = tmp_path / "genome-private-ids"
    ids.write_text("KIT-[[:digit:]]{4}\n")
    with pytest.raises(Leak, match=r"calibration\.html: private ID on line 1$"):
        package(lab, tmp_path / "out", home=home, private_ids=ids)
    ids.write_text("# a comment\nKIT-[\n")
    with pytest.raises(Leak, match="cannot read the private ID on line 2"):
        package(lab, tmp_path / "out", home=home, private_ids=ids)
    assert os.listdir(tmp_path / "out") == []


def test_package_refuses_an_out_holding_other_files(tmp_path: Path) -> None:
    lab, home = _lab(tmp_path)
    (tmp_path / "out").mkdir()
    (tmp_path / "out" / "shot.png").write_bytes(b"png")
    with pytest.raises(FileExistsError, match="holds shot.png"):
        package(lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True)
    assert os.listdir(tmp_path / "out") == ["shot.png"]


def test_private_ids_skip_comments_and_missing_file(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    lab, home = _lab(tmp_path)
    out = tmp_path / "out"
    # Each of these would match the pages were it a pattern: "#" a link, "" and "  " any.
    ids = tmp_path / "genome-private-ids"
    ids.write_text("#\n\n  \nKIT-[0-9]{4}\n")
    package(lab, out, home=home, private_ids=ids)
    assert set(os.listdir(out)) == {*SHIPPED, MANIFEST}
    # A pattern line is a needle, in the store's text as anywhere.
    with connect(demo_paths(lab).reports / STORE_FILE) as con:
        con.execute(
            "UPDATE statement SET reason = 'kit KIT-0042' WHERE run_id = ?", [RUN2]
        )
    with pytest.raises(Leak, match=r"statement\.reason: private ID on line 4"):
        package(lab, tmp_path / "out2", home=home, private_ids=ids)
    assert os.listdir(tmp_path / "out2") == []
    # Without the file, nothing is written unless the waiver names it; then the run says so.
    with pytest.raises(Leak, match="no private-ID file.*--no-private-ids"):
        package(lab, tmp_path / "out3", home=home, private_ids=None)
    assert not (tmp_path / "out3").exists()
    # A file of comments and blank lines checks nothing: refused as a missing one.
    ids.write_text("#\n\n  \n")
    with pytest.raises(Leak, match="no private-ID file.*--no-private-ids"):
        package(lab, tmp_path / "out3", home=home, private_ids=ids)
    assert not (tmp_path / "out3").exists()
    capsys.readouterr()
    package(lab, tmp_path / "out3", home=home, private_ids=None, no_private_ids=True)
    err = capsys.readouterr().err.splitlines()
    assert [line for line in err if "private-ID" in line] == [
        "genokeeper demo package: --no-private-ids: the private-ID check is skipped"
    ]


def test_package_writes_site_and_manifest(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GENOKEEPER_LANG", "ru")
    out = _package(tmp_path)
    assert set(os.listdir(out)) == {*SHIPPED, MANIFEST}
    manifest = json.loads(_read(out, MANIFEST))
    assert set(manifest) == {"version", "schema_version", "runs", "files"}
    assert (manifest["version"], manifest["schema_version"]) == (
        genokeeper.__version__,
        SCHEMA_VERSION,
    )
    assert manifest["runs"] == [
        {"run_id": RUN1, "clinvar": "20261011"},
        {"run_id": RUN2, "clinvar": "20261108"},
    ]
    assert manifest["files"] == {
        name: hashlib.sha256((out / name).read_bytes()).hexdigest() for name in SHIPPED
    }
    first = html.escape(FRAME.split(". ")[0])
    for name in SITE_FILES:
        assert first in _read(out, name), name
    assert _page_data(_read(out, "dashboard.html"))["lang"] == "en"


def test_one_header_on_every_page(tmp_path: Path) -> None:
    """The same links on every page, the dashboard's in its banner slot, ahead of the frame."""
    out = _package(tmp_path)
    navs = {
        name: re.findall(r'<nav class="site"[^>]*>(.*?)</nav>', _read(out, name))
        for name in SITE_FILES
    }
    assert {name: len(found) for name, found in navs.items()} == dict.fromkeys(
        SITE_FILES, 1
    )
    assert len({found[0] for found in navs.values()}) == 1
    hrefs = re.findall(r'href="([^"]+)"', navs["index.html"][0])
    assert [html.unescape(h) for h in hrefs] == [
        "index.html",
        *(h for _, h in pkg.SITE_NAV),
    ]
    assert "dashboard.html#tab=changes&amp;rel=0&amp;ev=0" in hrefs
    dashboard = _read(out, "dashboard.html")
    assert dashboard.index('<nav class="site"') < dashboard.index(
        '<details class="frame-note"'
    )


def test_dashboard_shows_a_refresh_and_no_check_warning(tmp_path: Path) -> None:
    out = _package(tmp_path)
    shown = _page_data(_read(out, "dashboard.html"))["changes"]
    assert "check" not in shown
    assert shown["default_base"] == RUN1  # the refresh's base run
    assert shown["bases"][RUN1]["rows"]
    # The shipped log is what makes `changes --json` in the demo folder show a refresh.
    assert _report(out, tmp_path)["refresh"]["run"] == RUN2


def test_landing_numbers(tmp_path: Path) -> None:
    out = _package(tmp_path)
    index = _read(out, "index.html")
    with open_store(out / STORE_FILE) as con:
        every = Filters(min_reliability=REL[0], min_validity=EV[0])
        loosest = len(query(con, None, every).findings)
        default = len(query(con, None, Filters()).findings)
    assert (loosest, default) == (7, 2)
    assert f"One genome, {loosest:,} results. <span>{default:,} at the" in index
    n = [
        len(_report(out, tmp_path / str(i), *t)["changes"]) for i, t in enumerate(TIERS)
    ]
    assert n == [7, 3, 2]
    assert (
        f"ClinVar brought {n[0]} changes; {n[1]} results entered or left the list of"
        f" everything called, and {n[2]} entered or left the list at the default"
        " thresholds.</p>"
    ) in index
    # The folder's first question is the landing's.
    assert html.escape(QUESTIONS[0]) in index


def test_the_drug_guides_pharmcat_version_comes_from_the_releases_pin() -> None:
    """The guide's text holds the name alone; the Pages workflow fills it from the newest
    release's `pharmcat.py`, whose line it reads as it stands."""
    root = Path(__file__).parents[1]
    guide = (root / "docs/demo/site/drug-response-from-genome.html").read_text()
    assert "We run PharmCAT PHARMCAT_VERSION." in guide
    workflow = (root / ".github/workflows/pages.yml").read_text()
    assert "s/PHARMCAT_VERSION/$pin/" in workflow
    source = (root / "src/genokeeper/pgx/pharmcat.py").read_text()
    assert re.search(r'^PHARMCAT_VERSION = "[0-9.]+"$', source, re.MULTILINE)


def test_landing_leaves_out_the_changes_of_the_closed_topic(tmp_path: Path) -> None:
    """BR-247: the landing counts and shows what the Changes tab does before the topic is opened."""
    lab, home = _lab(tmp_path)
    with connect(demo_paths(lab).reports / STORE_FILE) as con:
        con.execute(
            "UPDATE statement SET gene = 'PSEN1', claim = json_merge_patch(claim, ?)"
            " WHERE statement_id IN ('clinvar:2', 'clinvar:8')",
            [json.dumps({"condition": "Alzheimer_disease"})],
        )
    out = package(lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True)  # fmt: skip
    index, data = _read(out, "index.html"), _page_data(_read(out, "dashboard.html"))
    rows = data["changes"]["bases"][RUN1]["rows"]
    assert {"clinvar:2", "clinvar:8"} <= {*data["closed"]} & {*rows}
    openly = len(rows.keys() - {*data["closed"]})
    assert "PSEN1" not in index and f"ClinVar brought {openly} changes; " in index
    assert "; 2 results entered or left" in index and "and 1 entered or left" in index


def test_landing_links_every_guide() -> None:
    root = Path(__file__).parents[1]
    page = (root / "src/genokeeper/resources/demo/index.html").read_text("utf-8")
    [listed] = re.findall(r"<h2>Guides</h2>.*?</ul>", page, re.DOTALL)
    pages = {p.name for p in (root / "docs/demo/site").glob("*.html")}
    # Search Console's file proves the site's owner to Google; it is no page to read.
    guides = {name for name in pages if not re.fullmatch(r"google\w+\.html", name)}
    assert sorted(re.findall(r'href="([^"]+)"', listed)) == sorted(guides)


def test_landing_matrix(tmp_path: Path) -> None:
    out = _package(tmp_path)
    cells = re.findall(
        r'<a class="m(\d)(\d)( default)?" href="dashboard\.html#rel=(\d)&amp;ev=(\d)"'
        r' aria-label="([^"]+)">([\d,]+)',
        _read(out, "index.html"),
    )
    assert len(cells) == 12
    # "high only" on top: the display order flips, each link keeps its own indices.
    assert [c[3] for c in cells[::4]] == ["2", "1", "0"]
    with open_store(out / STORE_FILE) as con:
        for r, v, _, r_, v_, name, count in cells:
            assert (r, v) == (r_, v_)  # the colour is the pair's
            f = Filters(min_reliability=REL[int(r)], min_validity=EV[int(v)])
            assert int(count.replace(",", "")) == len(query(con, None, f).findings)
            row, column = M["matrix_rows"][REL[int(r)]], M["matrix_columns"][EV[int(v)]]
            assert name.startswith(
                f"{count} results: genotype {row}, evidence {column}"
            )
    assert [(c[0], c[1]) for c in cells if c[2]] == [("1", "2")]
    assert {(c[0], c[1]) for c in cells} == {
        (str(r), str(v)) for r in range(3) for v in range(4)
    }


def _contrast(a: str, b: str) -> float:
    def luminance(hex_: str) -> float:
        rgb = [int(hex_[i : i + 2], 16) / 255 for i in (1, 3, 5)]
        lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in rgb]
        return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]

    hi, lo = sorted((luminance(a), luminance(b)), reverse=True)
    return (hi + 0.05) / (lo + 0.05)


def test_matrix_cells_are_legible() -> None:
    """Every cell's text on its colour at WCAG AA (4.5:1), for all twelve pairs."""
    css = (files("genokeeper") / "resources" / "demo" / "site.css").read_text()
    found = re.findall(
        r"\.m(\d\d) \{ background: (#[0-9a-f]{6}); color: (#[0-9a-f]{6}); \}", css
    )
    assert sorted(c for c, _, _ in found) == [
        f"{r}{v}" for r in range(3) for v in range(4)
    ]
    assert min(_contrast(bg, fg) for _, bg, fg in found) >= 4.5


def test_landing_examples_by_rule(tmp_path: Path) -> None:
    """ClinVar's own reversal at a carried variant first, then the first that left and the
    first that entered the list of everything called; each with both sides."""
    lab, home = _lab(tmp_path)
    with connect(demo_paths(lab).reports / STORE_FILE) as con:
        con.execute(
            "UPDATE statement SET source_level = 'Uncertain_risk_allele (0★)'"
            " WHERE run_id = ? AND statement_id = 'clinvar:5'",
            [RUN2],
        )
    out = package(
        lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True
    )
    [diff] = re.findall(
        r'<div class="diff"[^>]*>(.*?)\n</div>', _read(out, "index.html"), re.DOTALL
    )
    shown = re.findall(r'<div class="g h">(GENE\d) ', diff)
    assert shown == ["GENE5", "GENE6", "GENE7"]
    lines = diff.split("GENE5 ", 1)[1].split("\n")
    assert lines[1].startswith('<div class="m">- Pathogenic (2★), strong evidence')
    assert lines[2].startswith('<div class="p">+ Uncertain risk allele (0★), strong')


def test_examples_skip_an_uncarried_or_unreversed_change() -> None:
    def row(sid: str, kind: str, before: str, after: str, dosage: str = "1") -> Any:
        sides = [{"source_level": level, "dosage": dosage} for level in (before, after)]
        return {"id": sid, "kind": kind, "before": sides[0], "after": sides[1]}

    left = row("clinvar:1", "left", "Pathogenic (2★)", "Pathogenic (2★)")
    entered = row("clinvar:2", "entered", "Benign (1★)", "Benign (2★)")
    every = [
        row("clinvar:3", "details", "Pathogenic (1★)", "Likely_pathogenic (2★)"),
        row("clinvar:4", "details", "Pathogenic (1★)", "Benign (1★)", dosage="0"),
        row(
            "clinvar:5",
            "details",
            "Conflicting_classifications_of_pathogenicity (1★)",
            "Pathogenic (2★)",
        ),
    ]
    assert [r["id"] for _, r in pkg._examples(every, [left, entered])] == [  # pyright: ignore[reportPrivateUsage]
        "clinvar:5",
        "clinvar:1",
        "clinvar:2",
    ]
    # The lead is labelled as ClinVar's reversal whatever its kind; the dates are escaped.
    sides = {"kind": "finding", "validity": None, "level": None, "reason": None}
    lead = {**every[2], "kind": "left", "gene": "G", "marker": {"rsid": "rs1"}}
    for side in ("before", "after"):
        lead[side] = {**sides, **lead[side]}
    shown = pkg._diff([lead], [lead], "<b>", "20261108")  # pyright: ignore[reportPrivateUsage]
    assert "G rs1 (ClinVar reversed itself)" in shown and "(left)" not in shown
    assert "&lt;b&gt; → 2026-11-08" in shown and "<b>" not in shown


def test_landing_diff_reads_clinvar_as_words() -> None:
    side = {"kind": "finding", "validity": "conflicting", "level": "high"}
    side["source_level"] = "Conflicting_classifications_of_pathogenicity|risk_factor"
    side["reason"] = "gnomAD FAF above BA1"  # the reason the store holds, shown
    assert pkg._side(side) == (  # pyright: ignore[reportPrivateUsage]
        "Conflicting classifications of pathogenicity, risk factor,"
        " conflicting evidence (gnomAD FAF above BA1), genotype high"
    )


def test_landing_counts_the_default_by_topic_and_the_research_layer(
    tmp_path: Path,
) -> None:
    lab, home = _lab(tmp_path)
    with connect(demo_paths(lab).reports / STORE_FILE) as con:
        con.execute(
            "UPDATE statement SET topic = 'drugs' WHERE statement_id = 'clinvar:4'"
        )
        con.execute(
            "UPDATE statement SET source = ? WHERE statement_id = 'clinvar:3'",
            [min(RESEARCH_LAYERS)],
        )
    out = package(
        lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True
    )
    index = _read(out, "index.html")
    assert "The 2 at the default thresholds by topic: drugs 1, risks 1." in index
    assert "A research layer outside these counts holds 1 GWAS association." in index


def _band(calls: int, false: int, found: int, truth: int) -> dict[str, Any]:
    return {"calls": calls, "false": false, "found": found, "truth": truth}


def _tables(lab: Path) -> None:
    """HG003's small-variant table with its F1, and a deletions class table: two bands,
    two libraries of one sample."""
    versions: dict[str, str] = dict.fromkeys(VERSION_KEYS, "v")
    f1 = {"snp": 0.9961234, "indel": 0.9960876}
    CalibrationTable(cells={}, versions=versions, f1=f1).write(
        folder(lab, "small_variants")
    )
    bands = {"short": BandTerms(Share(0.5, 0, 1), 1, 1, Share(0.5, 0, 1), None, 0.1)}
    bands["long"] = bands["short"]
    measured = {
        "pcrfree": {"short": _band(10, 9, 30, 70), "long": _band(3, 1, 56, 127)},
        "pcr": {"short": _band(12, 11, 31, 70), "long": _band(5, 3, 50, 127)},
    }
    write_classes(folder(lab, "deletions"), ClassTable({}, bands, {}, measured, {}))


def _cal_rows(page: str) -> dict[str, list[str]]:
    """The "How often it is wrong" table's rows, by class: their other cells."""
    table = page.split('class="cal"')[1].split("</table>")[0]
    rows = [
        re.findall(r"<td[^>]*>(.*?)</td>", r)
        for r in re.findall(r"<tr>(.*?)</tr>", table)
    ]
    return {cells[0]: cells[1:] for cells in rows if cells}


def test_how_often_it_is_wrong_comes_from_the_tables(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    lab, home = _lab(tmp_path)
    _tables(lab)
    with connect(demo_paths(lab).reports / STORE_FILE) as con:
        withheld = json.dumps({"withheld": [{"reason": "a"}, {"reason": "b"}]})
        con.execute(
            "UPDATE statement SET claim = json_merge_patch(claim, ?)"
            " WHERE statement_id = 'clinvar:3'",
            [withheld],
        )
    grading = replace(load_grading(), p_high=0.002, p_low=0.02, ba1=0.07)
    monkeypatch.setattr(pkg, "load_grading", lambda: grading)
    out = package(
        lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True
    )
    index = _read(out, "index.html")
    for page in (index, _read(out, "calibration.html")):
        rows = _cal_rows(page)
        assert len(rows) == len(TABLE_SAMPLES)
        deletions = rows[html.escape(TABLE_SAMPLES["deletions"].measures)]
        # Truth 197 a library; found and false pooled over both bands, per library.
        assert deletions[1:4] == ["197", "81 (pcr), 86 (pcrfree)", "80%"]
        assert deletions[-1] == "same sample"
        small = rows[html.escape(TABLE_SAMPLES["small_variants"].measures)]
        assert small[2] == "SNP F1 0.99612, INDEL F1 0.99609"
        assert small[-1] == "related sample"
    for said in ("This run holds 2 withheld values", "is at most 0.002 ",
                 "low above 0.02 ", "above BA1 (0.07)"):  # fmt: skip
        assert said in index, said


@pytest.mark.parametrize(
    ("checkpoint", "named"),
    [
        ("weights-51-0.995354.ckpt", "Google&#x27;s Complete Genomics T7 checkpoint"),
        ("weights-7-0.5.ckpt", "weights-7-0.5.ckpt"),
    ],
)
def test_deepvariant_names_the_runs_checkpoint(
    tmp_path: Path, checkpoint: str, named: str
) -> None:
    lab, home = _lab(tmp_path)
    tools = {"deepvariant": "1.10.0", "clinvar": "20261108"}
    tools["checkpoint_md5"] = f"example_info.json:ab,{checkpoint}.index:cd"
    with connect(demo_paths(lab).reports / STORE_FILE) as con:
        con.execute("UPDATE run SET tools = ?", [json.dumps(tools)])
    out = package(
        lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True
    )
    published = "SNP F1 0.997509 and INDEL F1 0.998207 on HG001 chr20"
    for name in ("index.html", "calibration.html"):
        page = _read(out, name)
        assert f"DeepVariant 1.10.0 with {named}" in page, name
        assert (published in page) == (named != checkpoint), name


def test_no_deepvariant_version_leaves_the_clause_out(tmp_path: Path) -> None:
    said = pkg._wrong(tmp_path, {})  # pyright: ignore[reportPrivateUsage]
    assert "DeepVariant with a checkpoint" in said and "DeepVariant None" not in said


def test_sources_page_is_built_on(tmp_path: Path) -> None:
    out = _package(tmp_path)
    index, built = _read(out, "index.html"), _read(out, "sources.html")
    tools = pkg.citations()
    line = index.split("<h2>Built on</h2>")[1].split("<h2>")[0]
    assert f"runs {len(tools)} published" in line and 'href="sources.html"' in line
    groups = list(dict.fromkeys(t["group"] for t in tools))  # in the file's order
    assert set(groups) == set(pkg.GROUP_MEASURED)
    assert re.findall(r"<h3>([^<]+)</h3>", built) == [html.escape(g) for g in groups]
    for t in tools:
        link = f'<a href="{html.escape(t["url"])}">{html.escape(t["name"])}</a>'
        assert link in built and html.escape(t["citation"]) in built, t["name"]
    # The run's recorded versions (the fixture's `tools`), where `version_key` names one.
    assert (
        '<a href="https://doi.org/10.1038/nbt.4235">DeepVariant</a> 1.10.0 with a'
        " checkpoint the run did not record." in built
    )
    assert "ClinVar</a> 20261108." in built and "BWA-MEM</a>. Li" in built


def test_every_page_has_its_own_title_and_description(tmp_path: Path) -> None:
    out = _package(tmp_path)
    heads = {
        name: re.findall(
            r'<title>([^<]+)</title>\n<meta name="description" content="([^"]+)">',
            _read(out, name),
        )
        for name in SITE_FILES
    }
    assert {len(found) for found in heads.values()} == {1}
    assert len({found[0] for found in heads.values()}) == len(SITE_FILES)
    title, description = heads["dashboard.html"][0]
    assert "HG002" in title and "Research and educational use only" in description


def test_every_page_says_whose_terms_the_data_is_under(tmp_path: Path) -> None:
    """The line is on each page outside the folded part, the list on the sources page, and
    NOTICE has the same entries, word for word."""
    out = _package(tmp_path)
    for name in SITE_FILES:
        summary = re.search(
            r'<details class="frame-note"[^>]*><summary>(.*?)</summary>',
            _read(out, name),
        )
        assert summary is not None and TERMS_SUMMARY in summary[1], name
    assert html.escape(TERMS) in _read(out, "dashboard.html")
    for name in ("index.html", "calibration.html"):
        assert 'href="sources.html#terms"' in _read(out, name), name
    listed = _read(out, "sources.html").split('<h2 id="terms">')[1].split("</ul>")[0]
    link = re.compile(r'<a href="([^"]+)">([^<]+)</a>')
    shown = [
        html.unescape(" ".join(link.sub(r"\2 (\1)", item).split()))
        for item in re.findall(r"<li>(.*?)</li>", listed, re.DOTALL)
    ]
    notice = (Path(__file__).parents[1] / "NOTICE").read_text(encoding="utf-8")
    section = notice.split("Third-party data in the public HG002 demo\n")[1]
    entries = section.split("\n\n\n")[0].split("\n- ")[1:]
    assert [" ".join(e.split()) for e in entries] == shown


def test_landing_has_share_tags(tmp_path: Path) -> None:
    index = _read(_package(tmp_path), "index.html")
    tags = dict(
        re.findall(r'<meta (?:property|name)="([^"]+)" content="([^"]*)">', index)
    )
    assert tags["og:title"] and tags["og:description"] and tags["twitter:card"]
    assert tags["og:image"] == SITE
    assert re.search(r"<title>[^<]+</title>", index)


def test_calibration_summary_covers_every_table(tmp_path: Path) -> None:
    assert set(TABLE_SAMPLES) == set(TABLES)
    out = _package(tmp_path)
    page, index = _read(out, "calibration.html"), _read(out, "index.html")
    for shown in (_cal_rows(page), _cal_rows(index)):
        assert list(shown) == [html.escape(m.measures) for m in TABLE_SAMPLES.values()]
    assert html.escape(CALIBRATION_NOTE.split(". ")[0]) in page
    # A table's report, its paths rewritten, escaped in its own section.
    assert (
        "<pre>measured &lt;b&gt;on&lt;/b&gt; &lt;lab&gt;/calibration/hg002\n</pre>"
        in page
    )
    # The note points at the calibration page from the others only: a link on the landing.
    assert (
        CALIBRATION_PAGE not in page and "outside the calibrated regions.</p>" in page
    )
    link = '<a href="calibration.html">the calibration page</a> says which table'
    assert link in index and CALIBRATION_PAGE in _read(out, "dashboard.html")
    assert '<summary>Versions and digests</summary><p class="methods sub">Tools' in page


def test_site_pages_load_nothing(tmp_path: Path) -> None:
    out = _package(tmp_path)
    for name in ("index.html", "calibration.html"):
        page = _read(out, name)
        assert re.search(
            r'</header>\n<main class="sheet">.*</main>\n</body>', page, re.DOTALL
        )
        assert "<script" not in page and "<link" not in page and "@import" not in page
        assert re.findall(r"\bsrc\s*=|url\(", page) == []
        assert re.findall(r'content="(https?://[^"]*)"', page) == (
            [SITE] if name == "index.html" else []
        )
        [style] = re.findall(r"<style>(.*?)</style>", page, re.DOTALL)
        csp = f"default-src 'none'; style-src 'sha256-{csp_sha256(style)}'"
        assert f'<meta http-equiv="Content-Security-Policy" content="{csp}">' in page


def test_built_on_page_names_every_citation() -> None:
    """docs/built-on.md, which the README's "Built on" points to, lists every citation."""
    docs = Path(__file__).parents[1] / "docs"
    listed = (docs / "built-on.md").read_text(encoding="utf-8")
    missing = [
        t["name"] for t in pkg.citations() if f"[{t['name']}]({t['url']})" not in listed
    ]
    assert missing == []


def test_dashboard_shows_the_demo_roots_explanations(tmp_path: Path) -> None:
    """Written as the demo's are: another model and tone, grounded in the lab's MedlinePlus."""
    lab, home = _lab(tmp_path)
    write_medlineplus(lab / "medlineplus" / "20261020" / MEDLINEPLUS_FILE,
                      gene("GENE2", "The GENE2 gene makes a protein."))  # fmt: skip
    cite = "medlineplus:gene:GENE2"
    with open_store(demo_paths(lab).reports / STORE_FILE) as con:
        [finding] = [
            f for f in query(con, None, LOOSEST).findings if f["gene"] == "GENE2"
        ]

    def ask(text: str) -> str:
        return json.dumps(
            {"title": "T.", "gist": "You G.", "text": "X.", "cites": [cite]}
        )

    cache = demo_paths(lab).reports / "explanations"
    model = "claude-sonnet-5-5"
    explain(
        [finding], newest_medlineplus(lab), cache, ask, model=model, tone="engaging"
    )
    out = package(
        lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True
    )
    shown = _page_data(_read(out, "dashboard.html"))["items"]["clinvar:2"][
        "explanations"
    ]
    assert shown["en"] == {"title": "T.", "text": "X.", "cites": ["medlineplus:gene:GENE2"],
                     "model": model, "gist": "You G."}  # fmt: skip
    # The only explained result is the landing's opened one, with both bars and a link.
    [card] = re.findall(r'<aside class="card"[^>]*>(.*?)</aside>', _read(out, "index.html"),
                        re.DOTALL)  # fmt: skip
    for said in ("<h3>T.</h3>", "<p>X.</p>", f"Generated by {model}", 'class="r2"',
                 'class="e0"', 'href="dashboard.html#rel=2&amp;ev=0&amp;q=clinvar%3A2"'):  # fmt: skip
        assert said in card, said
    assert card.index("You G.") < card.index("<p>X.</p>")  # the gist above its text


def test_landing_quotes_no_name_of_the_closed_topic(tmp_path: Path) -> None:
    """A record that names the topic beside another disease is quoted without it, and is
    never the opened result, though it alone has an explanation."""
    lab, home = _lab(tmp_path)
    reports = demo_paths(lab).reports
    with connect(reports / STORE_FILE) as con:
        con.execute(
            "UPDATE statement SET reason = ?, claim = json_merge_patch(claim, ?),"
            " validity = if(statement_id = 'clinvar:6', 'conflicting', validity)"
            " WHERE statement_id IN ('clinvar:2', 'clinvar:6')",
            [
                f"few reads; {DOMINANT_NOTE.format('Alzheimer disease')}",
                json.dumps({"condition": "Gaucher_disease|Alzheimer_disease"}),
            ],
        )
    write_medlineplus(lab / "medlineplus" / "20261020" / MEDLINEPLUS_FILE,
                      gene("GENE2", "The GENE2 gene makes a protein."))  # fmt: skip
    with open_store(reports / STORE_FILE) as con:
        found = [f for f in query(con, None, LOOSEST).findings if f["gene"] == "GENE2"]
    said = {"title": "T.", "gist": "G.", "text": "X.", "cites": ["medlineplus:gene:GENE2"]}  # fmt: skip
    explain(found, newest_medlineplus(lab), reports / "explanations",
            lambda _text: json.dumps(said), model="claude-sonnet-5-5", tone="engaging")  # fmt: skip
    out = package(lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True)  # fmt: skip
    index = _read(out, "index.html")
    assert "GENE6" in index and "few reads" in index
    assert "Alzheimer" not in index and '<aside class="card"' not in index


def test_package_says_what_the_explanations_cover(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """No explanation shipped: the run counts none and warns that the opened card is empty."""
    out = _package(tmp_path)
    assert '<aside class="card"' not in _read(out, "index.html")
    n = len(_page_data(_read(out, "dashboard.html"))["items"])
    err = [
        line for line in capsys.readouterr().err.splitlines() if "explanation" in line
    ]
    assert len(err) == 2 and f"0 of {n} " in err[0] and "card" in err[1]


def _result(sid: str, rel: str, ev: str, *, dosage: str = "1", p: float | None = 1e-4,
            classification: str = "Pathogenic") -> dict[str, Any]:  # fmt: skip
    return {"id": sid, "genotype": {"dosage": dosage}, "gene_call": None,
            "reliability": {"level": rel, "p_wrong": p},
            "validity": {"level": ev}, "claim": {"classification": classification}}  # fmt: skip


def test_hero_is_the_strictest_explained_carried_finding() -> None:
    results = [
        _result("a", "high", "strong", dosage="0"),  # not carried
        _result("b", "high", "strong", classification="Benign"),  # normal
        _result("c", "high", "strong"),  # no explanation shipped
        _result("d", "medium", "strong"),
        _result("e", "high", "moderate", p=None),
        _result("f", "high", "moderate", p=0.01),
        _result("g", "high", "limited"),
    ]
    explained = {"d", "e", "f", "g", "a", "b"}
    found = pkg._hero(results, lambda r: r["id"] if r["id"] in explained else None)  # pyright: ignore[reportPrivateUsage]
    assert (
        found is not None and found[1] == "f"
    )  # high first, then strong, then the rate
    assert pkg._hero(results[:3], lambda r: None) is None  # pyright: ignore[reportPrivateUsage]


@pytest.mark.parametrize("recorded", [True, False])
def test_ask_it_shows_the_recorded_transcript(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, recorded: bool
) -> None:
    transcript = tmp_path / "transcript.md"
    if recorded:
        transcript.write_text(
            "---\nrecorded: 2026-12-01\nversion: 9.9\n---\n> Q?\n<b>A.</b>\n"
        )
    monkeypatch.setattr(pkg, "TRANSCRIPT", transcript)
    ask = (
        _read(_package(tmp_path), "index.html")
        .split('<h2 id="ask">')[1]
        .split("<h2")[0]
    )
    shown = re.findall(r'<pre class="transcript">(.*?)</pre>', ask, re.DOTALL)
    assert shown == (["&gt; Q?\n&lt;b&gt;A.&lt;/b&gt;"] if recorded else [])
    assert ("Recorded on 2026-12-01 from genokeeper 9.9." in ask) == recorded
    assert "uvx --python 3.14 genokeeper demo" in ask


def test_scan_reads_the_sources_page(tmp_path: Path) -> None:
    lab, home = _lab(tmp_path)
    with connect(demo_paths(lab).reports / STORE_FILE) as con:
        tools = {"clinvar": "20261108", "deepvariant": f"built in {home}/dv"}
        con.execute("UPDATE run SET tools = ?", [json.dumps(tools)])
    with pytest.raises(Leak, match=r"sources\.html: the home directory"):
        package(lab, tmp_path / "out", home=home, private_ids=None, no_private_ids=True)


def test_built_on_shows_each_version_once() -> None:
    tools = {"haplogrep3": "3.2.2", "haplogrep3_tree": "phylotree-rcrs@17.3"}
    tools |= {
        "acmg_sf": "3.3",
        "carrier_tier3": "2021",
        "gnomad_faf": "4.1, floor 1e-06",
    }
    built = pkg._built_on(tools)
    assert "PhyloTree Build 17</a> phylotree-rcrs@17.3. " in built
    assert "Haplogrep 3</a> 3.2.2. " in built
    for name in ("ACMG SF v3.3", "ACMG carrier screening tiers (2021)", "gnomAD v4.1"):
        assert re.search(rf">{re.escape(name)}[^<]*</a>\. ", built), name
    assert "Filtering allele frequency (FAF)</a> 4.1, floor 1e-06. " in built
