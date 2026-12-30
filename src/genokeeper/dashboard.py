"""The dashboard (spec item 10): one static page over a run's findings.

The page's data comes from the query alone. `payload` runs `query.query` once per threshold pair and
topic combination and keeps each result as a view of finding ids beside the query's own
hidden and unassessed counts, so the page's script only looks a view up and never filters.

The Changes tab's data (`changes`) comes from the run snapshots (`genokeeper.history`): the
comparison with each of the last snapshots before the run, each change's kind at every
threshold pair, so the tab's line between trusted and not is always the feed's. Each snapshot
is queried once at the loosest filters, and a threshold pair's trusted set is the findings
of that result the pair's filters keep, as `query.query` would keep them.

`render` fills `resources/dashboard/page.html`. Its Content-Security-Policy allows nothing
but the inlined script and style, by the sha256 of their exact bytes, and the data sits in a
`<script type="application/json">` the browser never runs, with every `<` escaped, so no
source text can close it or add markup; the script builds nodes with `textContent` only.
Its one URL is PubMed's prefix, an anchor's `href` before a PMID of digits only; a
REViewer image is linked as the local file it is. A caller's banner (the demo's frame) is
escaped text in a neutral strip above the tabs, and below it every page states its intended
use (the `intended_use` message: research and education only, not a medical device). The
script takes its view from the URL's hash (`#tab=…&rel=…&ev=…&topic=…&q=…`) and writes it
back when a control moves.

The page holds both languages and a switch between them; it opens in the reader's last choice,
else in `genokeeper.lang.language()`'s. Every text it shows is a message of the catalog
(`catalog`), embedded in the data in each language and, for the page's own headings, filled into
`page.html`. An English message stored as null is the analyser's own English text (`_english`),
kept once. A text stored in one language only (a source's words, an explanation written in one)
is shown in it, marked with its `lang`; nothing is translated when the page is read.

The carrier topic lists what the run did not look at (`carrier.not_covered`) and each gene whose main
mechanism is not assessed (the packaged mechanisms file), in each language, less a gene
the run's own stage-3 statement assessed.

Under the feed, the "Excluded by screening" block lists the run's flagged non-findings
(`_excluded`), each with the test that would confirm it, and the stage-3 block the run's
other stage-3 watch items and non-findings (`_screened`), which the feed and its counts never
hold, a watch item apart from a non-finding.

One topic is closed until the reader opens it (`labels.sensitive`): the page draws none of its
statements (`closed`) and takes its share out of each count (a view's `closed`). The card that
opens it is on every page, whatever was found. It is a convenience: the page holds the data.
"""

import argparse
import base64
import hashlib
import html
import json
import re
import sys
from collections.abc import Mapping, Sequence
from dataclasses import asdict, replace
from functools import cache
from importlib.resources import files
from importlib.resources.abc import Traversable
from itertools import product
from pathlib import Path
from typing import TYPE_CHECKING, Any

import duckdb

from genokeeper import changes, check, history, refresh_log
from genokeeper.carrier import (
    CFTR_REPEAT_ID,
    NOT_COVERED,
    SCREENS,
    STAGE3_SOURCES,
    assessed_sources,
    load_mechanisms,
    not_covered,
)
from genokeeper.checks import checks, disease_names
from genokeeper.config import Paths, demo_lab, load_paths, repo_folder
from genokeeper.evidence.medlineplus import MEDLINEPLUS_FILE, MedlinePlus
from genokeeper.explain import (
    LOOSEST,
    MODEL,
    Tone,
    lookup,
    newest_medlineplus,
    watch_items,
)
from genokeeper.explain import style as explain_style
from genokeeper.history import Change, ChangeKind, Dates, Snapshot
from genokeeper.labels import (
    aside,
    copies_mean,
    diseases,
    sensitive,
    value_aside,
)
from genokeeper.lang import LANGUAGES, Language, language
from genokeeper.medicines import held, medicines, russian_names, searched
from genokeeper.query import (
    HAPLOID_DOSAGE_NOTE,
    OWNS_GENE_CALL,
    Filters,
    RunNotFound,
    add_db,
    hidden_by,
    load,
    open_store,
    query,
    searchable,
    text_fields,
)
from genokeeper.schedule import STALE_DAYS
from genokeeper.sources.research import is_research_layer
from genokeeper.sources.withheld import CONFIRM_TYPE
from genokeeper.store.db import Kind, Level, Topic, Validity, store_path
from genokeeper.weak import blood_tests, weak

if TYPE_CHECKING:
    from genokeeper.cli import Subparsers

# The view the page opens on: the query's default filters, every topic.
_DEFAULT = Filters()
# The snapshots the Changes tab compares the run with: refreshes first, then plain runs.
BASES = 12
# The page's tabs, in order. Each has three files of its own, `tab-<name>.js`,
# `tab-<name>.html` (its view) and `tab-<name>.json` (its messages), and a `tab_<name>` message.
TABS = ("feed", "meds", "checks", "changes", "sheet", "guide")
_PAIRS = [Filters(min_reliability=r, min_validity=v) for r in Level for v in Validity]
# The claim's and gene call's result fields a row shows, which its search string holds too.
_RESULTS = ("haplogroup", "class", "consequence", "hgvsc", "hgvsp")
# What a record holds back while the closed topic is closed, beside the names themselves.
_BEHIND = ("claim", "reliability", "gene_call", "validity", "explanations", "search")
# The fields of a ClinPGx claim that draw its text for the person's genotype.
_CLINPGX_SAYS = ("genotype_label", "text")
# The test a finding's reason asks for ("needs confirmation by <test>: ..."); the claim types
# whose reason names none and whose ordinary test (`CONFIRM_TYPE`) still says more.
_NEEDS = re.compile(r"needs (?:confirmation by |(?=a |repeat-))([^:;]+)")
_ORDINARY = ("lpa_kiv2", "hla_allele", "hla_association", "blood_group")
# The messages `page.html` holds, filled in by `render`.
_PAGE = (
    "page_title",
    "intended_use",
    "search_label",
    "search_placeholder",
)


def _folder() -> Traversable:
    return files("genokeeper").joinpath("resources", "dashboard")


def _english() -> dict[str, Any]:
    """The catalog's English messages that are the analyser's own texts."""
    return {
        "haploid_note": HAPLOID_DOSAGE_NOTE,
        "carrier_not_covered": list(NOT_COVERED),
        "carrier_screens": SCREENS,
        "carrier_mechanisms": load_mechanisms(),
    }


def script() -> str:
    """The page's one script: what every tab uses, each tab's own, then what starts them."""
    parts = ("common.js", *(f"tab-{name}.js" for name in TABS), "boot.js")
    return "\n".join(_folder().joinpath(part).read_text("utf-8") for part in parts)


def catalog(folder: Traversable | None = None) -> dict[str, dict[str, Any]]:
    """The messages by language: the shared `messages.json`, then each tab's. A key two files
    hold is refused (`ValueError`), so that no tab replaces another's text."""
    folder = folder or _folder()
    found: dict[str, dict[str, Any]] = {}
    for part in ("messages.json", *(f"tab-{name}.json" for name in TABS)):
        own = json.loads(folder.joinpath(part).read_text("utf-8"))
        if twice := found.keys() & own.keys():
            raise ValueError(f"{part}: {', '.join(sorted(twice))}: already a message")
        found |= own
    return found


def messages(lang: Language) -> dict[str, Any]:
    """Each message of `catalog` in `lang`: a text with `{name}` placeholders, its forms by
    plural category, or a table; an English null is `_english`'s."""
    own = _english() if lang == "en" else {}
    return {
        key: own[key] if entry[lang] is None else entry[lang]
        for key, entry in catalog().items()
    }


def _translated(table: str) -> list[list[str]]:
    """The English and Russian texts of a packaged table."""
    text = files("genokeeper").joinpath("resources", table).read_text("utf-8")
    lines = [line for line in text.splitlines() if not line.startswith("#")][1:]
    return [line.split("\t") for line in lines]


@cache
def notes() -> dict[Language, list[list[str]]]:
    """The notes the program writes beside a result, each with its text in each other language
    (`resources/notes_ru.tsv`), the one with the most fixed text first; the page alone translates them (`said` in
    `common.js`), so the store and the JSON keep the English."""
    rows = _translated("notes_ru.tsv")
    return {"ru": sorted(rows, key=lambda own: -len(own[0].replace("{}", "")))}


@cache
def names() -> dict[Language, dict[str, str]]:
    """The sources' English terms, in lower case, in each other language: the lines of
    `resources/names_ru.tsv`, the medicines' names and the diseases of "What was checked"."""
    return {
        "ru": {name.lower(): ru for name, ru in _translated("names_ru.tsv")}
        | russian_names()
        | disease_names()
    }


def _key(f: Filters) -> str:
    """A view's key: `<reliability>|<validity>|<topic>`, the topic empty for all of them."""
    return f"{f.min_reliability}|{f.min_validity}|{f.topic or ''}"


def _pair(f: Filters) -> str:
    """A Changes view's key: `<reliability>|<validity>`."""
    return f"{f.min_reliability}|{f.min_validity}"


def _day(snapshot: Snapshot) -> str:
    return history.local_day(snapshot).isoformat()


def _trusted(root: Path, run_id: str) -> dict[str, frozenset[str]]:
    """The snapshot's trusted ids at each threshold pair, from one query at the loosest
    filters: a finding is trusted at a pair when the pair's filters keep it."""
    found = history.findings(root, run_id, LOOSEST)
    return {
        _pair(f): frozenset(x["id"] for x in found if hidden_by(x, f) is None)
        for f in _PAIRS
    }


def _kinds(
    change: Change,
    before: dict[str, frozenset[str]],
    after: dict[str, frozenset[str]],
) -> dict[str, ChangeKind]:
    """The kind of `change` at each threshold pair, given each snapshot's trusted ids there."""
    return {
        _pair(f): history.kind_of(
            change,
            f,
            change.before is not None
            and change.before.statement_id in before[_pair(f)],
            change.after is not None and change.statement_id in after[_pair(f)],
        )
        for f in _PAIRS
    }


def _timeline(
    root: Path, snaps: list[Snapshot], ids: dict[str, set[str]]
) -> dict[str, list[dict[str, Any]]]:
    """For each statement, its kind, validity and level in each snapshot of `snaps`,
    found under any of its `ids` (a ClinVar ID merge); absent as nulls."""
    wanted = set().union(*ids.values()) if ids else set()
    timeline: dict[str, list[dict[str, Any]]] = {sid: [] for sid in ids}
    for snap in snaps:
        held = history.states(root, snap.run_id, wanted)
        for sid, names in ids.items():
            state = next((held[n] for n in sorted(names) if n in held), None)
            timeline[sid].append(
                {
                    "run": snap.run_id,
                    "date": _day(snap),
                    "kind": None if state is None else state.kind,
                    "validity": None if state is None else state.validity,
                    "level": None if state is None else state.level,
                }
            )
    return timeline


def _better_test(finding: dict[str, Any]) -> str | None:
    """The test the finding's own source names: its claim's, its reason's, or its type's."""
    claim = finding["claim"] or {}
    needs = _NEEDS.search(finding["validity"]["reason"] or "")
    own = CONFIRM_TYPE[claim["type"]] if claim.get("type") in _ORDINARY else None
    return claim.get("confirm") or (needs[1] if needs else own)


def _closed(
    con: duckdb.DuckDBPyConnection, run_id: str, named: Mapping[str, tuple[Any, ...]]
) -> set[str]:
    """Those of `named` (statement id -> its gene, source and rsID) about the closed topic,
    by what `run_id` holds of them; one it no longer holds by the three alone."""
    rows = con.execute(
        "SELECT statement_id, gene, source, claim::VARCHAR FROM statement"
        " WHERE run_id = ? AND statement_id IN (SELECT unnest(?))",
        [run_id, list(named)],
    ).fetchall()
    held = {sid: (g, s, json.loads(claim or "{}") or {}) for sid, g, s, claim in rows}
    return {
        sid
        for sid, (gene, source, rsid) in named.items()
        if sensitive(*held.get(sid, (gene, source, {})), rsid)
    }


def _changes(
    con: duckdb.DuckDBPyConnection,
    closed: set[str],
    reports: Path | None,
    lab: Path | None,
    run_id: str,
    dates: dict[str, Dates],
) -> dict[str, Any]:
    """The Changes tab's data for `run_id`, its closed topic's ids added to `closed`: the
    sources its refresh could not fetch, the daily update check's `ran_at`, `newer` and
    `failed` (no age; none in a demo lab, `config.demo_lab`), and the comparison with each
    of the last `BASES` snapshots before it (refreshes first)."""
    # The age is the viewer's to compute from `ran_at`: the page outlives the check.
    state = check.read_state(lab) if lab is not None else None
    block: dict[str, Any] = {
        "run": run_id,
        "date": None,
        "oldest": None,
        "default_base": None,
        "note": changes.NO_BASE,
        "first_tier": [str(k) for k in ChangeKind if k in changes.FIRST_TIER],
        "failed": [],
        **(
            {}
            if demo_lab(lab)
            else {"check": {**check.summary(state), "stale_days": STALE_DAYS}}
        ),
        "bases": {},
    }
    if reports is None:
        return block
    root = reports / "snapshots"
    records = refresh_log.read(lab) if lab is not None else []
    if lab is not None:
        block["failed"] = changes.failed(changes.refresh_of(lab, run_id))
    snaps = history.snapshots(root)
    order = {s.run_id: i for i, s in enumerate(snaps)}
    if run_id not in order:
        return block
    block["date"], block["oldest"] = _day(snaps[order[run_id]]), _day(snaps[0])
    older = snaps[: order[run_id]][::-1]
    refreshed = {r.run for r in records if r.outcome in ("complete", "partial")}
    bases = [s for s in older if s.run_id in refreshed]
    bases = (bases + [s for s in older if s.run_id not in refreshed])[:BASES]
    default = refresh_log.default_base(lab, root, run_id) if lab is not None else None
    if default == run_id:  # a refresh that made no run: only its publications are new
        bases.insert(0, snaps[order[run_id]])
    if not bases:
        return block
    block["note"] = None
    block["default_base"] = default or bases[0].run_id
    trusted = {
        s.run_id: _trusted(root, s.run_id) for s in [snaps[order[run_id]], *bases]
    }
    ids: dict[str, set[str]] = {}
    for base in bases:
        found, publications = changes.compared(reports, lab, base.run_id, run_id)
        rows: list[dict[str, Any]] = []
        views: dict[str, dict[str, str]] = {_pair(f): {} for f in _PAIRS}
        # Per kind and causes, how many and how many of them of the closed topic.
        research: dict[tuple[ChangeKind, tuple[str, ...]], list[int]] = {}
        states = {sid: c.after or c.before for sid, c in found.items()}
        named = {sid: (x.gene, x.source, x.rsid) for sid, x in states.items() if x}
        closed |= (own := _closed(con, run_id, named))
        for sid, change in found.items():
            state = states[sid]
            assert state is not None
            kinds = _kinds(change, trusted[base.run_id], trusted[run_id])
            default = kinds[_pair(_DEFAULT)]
            if is_research_layer(state.source):
                counts = research.setdefault((default, change.causes), [0, 0])
                counts[0] += 1
                counts[1] += sid in own
                continue
            for key, kind in kinds.items():
                views[key][sid] = str(kind)
            listed = changes.row(sid, change, default, dates, publications)
            before, after = value_aside(listed["before"]), value_aside(listed["after"])
            sides: dict[str, Any] = {"before": before, "after": after}
            held = {k: listed[k] for k in sides if listed[k] != sides[k]}
            # A reason is printed only where it changed.
            if held and "reason" in listed["fields"] and sid not in own:
                if before and after and before["reason"] == after["reason"]:
                    sides["fields"] = [k for k in listed["fields"] if k != "reason"]
                    held["fields"] = listed["fields"]
                listed = {**listed, **sides, "behind": {"names": [], **held}}
            rows.append({**listed, "source": state.source})
            names = {sid} | ({change.before.statement_id} if change.before else set())
            ids.setdefault(sid, set()).update(names)
        rows.sort(key=changes.order)
        block["bases"][base.run_id] = {
            "date": _day(base),
            "refresh": base.run_id in refreshed,
            "sources": history.changed_inputs(base, snaps[order[run_id]]),
            "rows": {r["id"]: r for r in rows},
            "views": views,
            "research": [
                {"kind": str(k), "causes": list(causes), "count": n, "closed": c}
                for (k, causes), (n, c) in sorted(
                    research.items(),
                    key=lambda kv: (list(ChangeKind).index(kv[0][0]), kv[0][1]),
                )
            ],
        }
    timeline = _timeline(root, snaps[: order[run_id] + 1], ids)
    for compared in block["bases"].values():
        for sid, listed in compared["rows"].items():
            listed["history"] = timeline[sid]
    return block


def _not_covered(
    con: duckdb.DuckDBPyConnection,
    run_id: str,
    listed: list[str],
    screens: dict[str, list[str]],
    mechanisms: dict[str, str],
) -> dict[str, Any]:
    """The carrier topic's not-covered lists, `listed` and `screens` (`carrier.not_covered`)
    and the genes of `mechanisms`: a
    gene whose stage-3 statement this run assessed is covered, as `carrier.genotype` reads
    it."""
    marks = ", ".join("?" * len(STAGE3_SOURCES))
    assessed = {
        str(gene).upper()
        for (gene,) in con.execute(
            "SELECT gene FROM statement WHERE run_id = ? AND vid IS NULL"
            f" AND source IN ({marks}) AND kind <> ?",
            [run_id, *STAGE3_SOURCES, str(Kind.UNASSESSED)],
        ).fetchall()
    }
    genes = {g: text for g, text in mechanisms.items() if g not in assessed}
    uncovered = not_covered(assessed_sources(con, run_id), listed, screens)
    return {"all": uncovered, "genes": genes}


def _excluded(con: duckdb.DuckDBPyConnection, run_id: str) -> list[dict[str, str]]:
    """The run's exclusions (the "Excluded by screening" block): each non-finding flagged
    `exclusion`, by gene then id, with its stored reason and its claim's confirming test,
    which the writer refused to store a flagged statement without."""
    rows = con.execute(
        "SELECT statement_id, gene, reason, claim->>'confirm' FROM statement"
        " WHERE run_id = ? AND kind = ? AND exclusion ORDER BY gene, statement_id",
        [run_id, str(Kind.NON_FINDING)],
    ).fetchall()
    return [
        {"id": sid, "gene": gene, "wording": reason, "confirm": confirm}
        for sid, gene, reason, confirm in rows
    ]


def _screened(
    con: duckdb.DuckDBPyConnection, run_id: str
) -> dict[str, list[dict[str, Any]]]:
    """The run's stage-3 gene-level watch items (`watch`) and non-findings (`normal`) not
    flagged `exclusion`, each by gene then id: its gene with its gene call's diplotype
    (`label`) and its stored reason (`wording`, or null). Not a gene call's phenotype, which
    can say more than `carrier.genotype` answers (SMN1's "not a carrier"), nor CFTR's
    poly-T/TG, which `carrier` keeps apart: its "no 5T allele" is no cystic-fibrosis test."""
    marks = ", ".join("?" * len(STAGE3_SOURCES))
    rows = con.execute(
        "SELECT s.statement_id, s.kind, s.gene, g.diplotype, s.reason"
        " FROM statement AS s LEFT JOIN gene_call AS g"
        " ON g.run_id = s.run_id"
        f" AND {OWNS_GENE_CALL.format(s='s')}"
        " WHERE s.run_id = ? AND s.vid IS NULL AND s.kind IN (?, ?) AND NOT s.exclusion"
        f" AND s.source IN ({marks}) AND s.statement_id <> ?"
        " ORDER BY s.gene, s.statement_id",
        [
            run_id,
            str(Kind.WATCH),
            str(Kind.NON_FINDING),
            *STAGE3_SOURCES,
            CFTR_REPEAT_ID,
        ],
    ).fetchall()
    found: dict[str, list[dict[str, Any]]] = {"watch": [], "normal": []}
    for sid, kind, gene, diplotype, wording in rows:
        # SMN's and a paralog's diplotype names its gene already ("SMN1 2, SMN2 2").
        label = (
            gene
            if diplotype is None
            else diplotype
            if diplotype.startswith(gene)
            else f"{gene} {diplotype}"
        )
        listed = {"id": sid, "label": label, "wording": wording}
        found["watch" if kind == Kind.WATCH else "normal"].append(listed)
    return found


def payload(
    con: duckdb.DuckDBPyConnection,
    run_id: str | None,
    cache_dir: Path,
    medlineplus: MedlinePlus | None = None,
    *,
    reports: Path | None = None,
    lab: Path | None = None,
    lang: Language = "en",
    style: tuple[str, Tone] = (MODEL, "plain"),
) -> dict[str, Any]:
    """The page's data for `run_id` (None: the latest run), to open in `lang`: its messages by
    language (`messages` less the carrier lists), every finding once, by id (`items`), each
    with its explanations from `cache_dir` (by `style`'s model in its tone) by language, its
    search string and its dates, and one view per reliability, validity and topic (or none);
    and `changes`, the Changes tab's, from `reports/snapshots` and the refresh log in
    `lab` (without `reports`, no comparison); `excluded`, the run's exclusions; `screened`,
    its other stage-3 watch items, each with its explanations, and non-findings; `medicines`,
    the Medicines tab's lines; `weak`, those of the section "Weak or unchecked"; `checks`,
    the lines of the tab "What was checked"; `names`, the sources' terms in Russian."""
    dates = history.dates(reports / "snapshots", run_id) if reports is not None else {}
    # The run read once; every view filters it.
    loaded = load(con, run_id, dates if reports is not None else None)
    loosest = query(con, run_id, LOOSEST, loaded=loaded)

    def explained(finding: dict[str, Any]) -> dict[str, dict[str, Any]]:
        """The finding's cached explanations by language; one without a gist has no such key."""
        model, tone = style
        found = {
            to: lookup(finding, medlineplus, cache_dir, lang=to, model=model, tone=tone)
            for to in LANGUAGES
        }
        return {
            to: {k: v for k, v in asdict(e).items() if k != "gist" or v is not None}
            for to, e in found.items()
            if e is not None
        }

    def _item(finding: dict[str, Any]) -> dict[str, Any]:
        """The finding as the page shows it while the topic is closed (`labels.aside`), and
        `behind`: what the reader gets of it once it is opened, the topic's diseases it
        `names` and the fields that then read otherwise (None: nothing is held back). An
        explanation was written from the whole record, so it waits with the rest."""
        found, shown = explained(finding), aside(finding)
        told = value_aside(found) != found
        if finding["sensitive"] or (shown == finding and not told):
            return {**_shown(finding, found), "behind": None}
        full, item = _shown(finding, found), _shown(shown, {})
        names = [name for name in full["diseases"] if name not in item["diseases"]]
        own, cut = full["claim"] or {}, item["claim"] or {}
        if own.get("text") != cut.get("text"):
            # What is left of ClinPGx's words could mislead, so they wait whole.
            item["claim"] = {k: v for k, v in cut.items() if k not in _CLINPGX_SAYS}
        # The names have a line of their own (`held_back_names`).
        full["claim"] = own | {k: cut[k] for k in ("condition",) if k in cut} or None
        later = {k: full[k] for k in _BEHIND if full[k] != item[k]}
        return {**item, "behind": {"names": names, **later}}

    def _shown(
        finding: dict[str, Any], found: dict[str, dict[str, Any]]
    ) -> dict[str, Any]:
        claim, call = finding["claim"] or {}, finding["gene_call"] or {}
        results = [claim.get(k) for k in _RESULTS] + [
            call.get("diplotype"),
            call.get("phenotype"),
        ]
        fields = text_fields(finding) + [str(r) for r in results if r is not None]
        known = names().values()
        terms = [f.lower() for f in (*fields, *diseases(claim))]
        fields += [n[f] for n in known for f in terms if f in n]
        fields += [e[k] for e in found.values() for k in ("title", "text")]
        # One field per line, so that a search never matches across two of them; the
        # page reads the typed text as `searchable` does.
        search = searchable("\n".join(fields))
        # By the list too: an older run stored the score without the mark.
        if claim.get("pgs_id") in blood_tests():
            claim = {**claim, "lab_test": True}
        return {
            **finding,
            "claim": claim or finding["claim"],
            "explanations": found,
            "better_test": _better_test(finding),
            "diseases": diseases(claim),
            "copies_mean": copies_mean(finding),
            "search": search,
        }

    # The closed topic's own rows, whose share of each view's counts the page takes out.
    own = replace(
        loaded,
        rows={
            k: [x for x in rows if x["sensitive"]] for k, rows in loaded.rows.items()
        },
    )
    views: dict[str, Any] = {}
    for reliability, validity, topic in product(Level, Validity, (None, *Topic)):
        f = Filters(topic=topic, min_reliability=reliability, min_validity=validity)
        result = query(con, loosest.run_id, f, loaded=loaded)
        share = query(con, loosest.run_id, f, loaded=own)
        views[_key(f)] = {
            "findings": [finding["id"] for finding in result.findings],
            "hidden": result.hidden,
            "unassessed": result.unassessed,
            "closed": {"hidden": share.hidden, "unassessed": share.unassessed},
        }
    texts = {to: messages(to) for to in LANGUAGES}
    uncovered = {
        to: _not_covered(
            con,
            loosest.run_id,
            text.pop("carrier_not_covered"),
            text.pop("carrier_screens"),
            text.pop("carrier_mechanisms"),
        )
        for to, text in texts.items()
    }
    # A watch item carries the explanations `explain` wrote for it (BR-025).
    screened = _screened(con, loosest.run_id)
    watch = {w["id"]: w for w in watch_items(con, loosest.run_id)}
    for item in screened["watch"]:
        item["explanations"] = explained(watch[item["id"]])
    excluded = _excluded(con, loosest.run_id)
    listed_ids = [x["id"] for x in [*excluded, *screened["watch"], *screened["normal"]]]
    closed = {x["id"] for x in loosest.findings if x["sensitive"]}
    closed |= _closed(
        con, loosest.run_id, dict.fromkeys(listed_ids, (None, None, None))
    )
    for item in [*excluded, *screened["watch"], *screened["normal"]]:
        shown = value_aside(item)
        if item["id"] in closed or shown == item:
            continue
        # As in `_item`: an explanation waits whole.
        if shown.get("explanations") != item.get("explanations"):
            shown["explanations"] = {}
        behind = {k: held for k, held in item.items() if held != shown[k]}
        item |= {**shown, "behind": {"names": [], **behind}}
    statements = [row for rows in loaded.rows.values() for row in rows]
    apart = {x["id"]: x for x in [*statements, *loaded.disputed]}
    unchecked = weak(apart.values())
    closed |= {x["id"] for x in unchecked if apart[x["id"]]["sensitive"]}
    for line in unchecked:
        told = line.get("disputed")
        # As in `_item`: another disease's line keeps back what it says of the topic.
        if line["id"] not in closed and (shown := value_aside(told)) != told:
            line |= {"disputed": shown, "behind": {"names": [], "disputed": told}}
    checked = checks(con, loosest.run_id)
    closed |= {x["id"] for lines in checked.values() for x in lines if x["sensitive"]}
    changed = _changes(con, closed, reports, lab, loosest.run_id, dates)
    beside = held(con, loosest.run_id)
    return {
        "lang": lang,
        "messages": texts,
        "names": names(),
        "notes": notes(),
        "run_id": loosest.run_id,
        "versions": loosest.versions,
        "items": {finding["id"]: _item(finding) for finding in loosest.findings},
        "views": views,
        "medicines": medicines(statements, beside.bearing),
        "beside": beside.others,
        "searched": searched(con, loosest.run_id),
        "weak": unchecked,
        "checks": checked,
        "default": _key(_DEFAULT),
        "changes": changed,
        "demo": demo_lab(lab),
        "not_covered": uncovered,
        "excluded": excluded,
        # The ids no tab shows or counts until the topic is opened (`shows` in `common.js`).
        "closed": sorted(closed),
        "screened": screened,
    }


def csp_sha256(text: str) -> str:
    return base64.b64encode(hashlib.sha256(text.encode()).digest()).decode()


def _banner(banner: Sequence[str] | None) -> str:
    """The banner strip above the tabs: a `<details>` whose summary is the first string and
    whose paragraphs are the rest, all escaped and in English; none without strings."""
    if not banner:
        return ""
    summary, *paragraphs = (html.escape(text) for text in banner)
    shown = "".join(f"<p>{p}</p>" for p in paragraphs)
    return f'<details class="frame-note" lang="en"><summary>{summary}</summary>{shown}</details>'


def render(payload: dict[str, Any], banner: Sequence[str] | None = None) -> str:
    """The page for `payload`: `page.html` with its language, CSP, style, script, data,
    headings and `banner` (`_banner`'s) filled in."""
    folder = _folder()
    css = folder.joinpath("dashboard.css").read_text(encoding="utf-8")
    js = script()
    shown = payload["messages"][payload["lang"]]
    buttons = [
        f'<button type="button" class="tab" id="tab-{name}">'
        f"{html.escape(shown[f'tab_{name}'])}</button>"
        for name in TABS
    ]
    views = [folder.joinpath(f"tab-{name}.html").read_text("utf-8") for name in TABS]
    parts = {
        "csp": (
            f"default-src 'none'; script-src 'sha256-{csp_sha256(js)}';"
            f" style-src 'sha256-{csp_sha256(css)}'"
        ),
        "css": css,
        "js": js,
        "tabs": "\n    ".join(buttons),
        "views": "".join(views).rstrip(),
        "data": json.dumps(payload, ensure_ascii=False).replace("<", "\\u003c"),
        "lang": html.escape(payload["lang"]),
        "banner": _banner(banner),
        "languages": "".join(
            f'<button type="button" class="chip" id="lang-{name}" lang="{name}">'
            f"{name.upper()}</button>"
            for name in LANGUAGES
        ),
        **{key: html.escape(shown[key]) for key in _PAGE},
    }
    # One pass over the template: a filled-in part is never searched for placeholders.
    page = folder.joinpath("page.html").read_text(encoding="utf-8")
    return re.sub(r"\{\{(\w+)\}\}", lambda m: parts[m[1]], page)


def _write(
    db: Path,
    run_id: str | None,
    cache: Path,
    out: Path,
    reports: Path,
    lab: Path,
    lang: Language,
    banner: Sequence[str] | None = None,
    style: tuple[str, Tone] = (MODEL, "plain"),
) -> Path:
    """Write the page in `lang` for `run_id` of the store `db` to `out`, its history from
    `reports/snapshots`, with `banner` (`render`'s); a missing MedlinePlus file is one
    warning on stderr. Raises `RunNotFound`."""
    try:
        medlineplus = newest_medlineplus(lab)
        missing = f"no {lab}/medlineplus/<YYYYMMDD>/{MEDLINEPLUS_FILE}"
        warning = missing if medlineplus is None else None
    except ValueError as e:
        medlineplus, warning = None, str(e)
    with open_store(db) as con:
        data = payload(
            con,
            run_id,
            cache,
            medlineplus,
            reports=reports,
            lab=lab,
            lang=lang,
            style=style,
        )
    page = render(data, banner)
    # After the store, so that a refusal stays one line; a demo lab has no bootstrap to run.
    if warning is not None and not data["demo"]:
        print(
            f"genokeeper dashboard: {warning}: explanations grounded in MedlinePlus are"
            " not shown; run scripts/bootstrap.sh",
            file=sys.stderr,
        )
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_name(out.name + ".tmp")
    tmp.write_text(page, encoding="utf-8")
    tmp.replace(out)
    return out


def write_dashboard(
    paths: Paths,
    run_id: str | None = None,
    *,
    out: Path | None = None,
    lang: Language | None = None,
    banner: Sequence[str] | None = None,
    style: tuple[str, Tone] | None = None,
) -> Path:
    """Write the page for `run_id` (None: the latest run) of the store in `reports/`,
    with both tabs and `banner` (`render`'s), to `out` (default `reports/dashboard.html`)
    in `lang` (default `language()`'s), its explanations by `style`'s model in its tone
    (default `explain.style()`'s); return its path. Raises `RunNotFound`."""
    reports = paths.reports
    return _write(
        store_path(reports),
        run_id,
        reports / "explanations",
        out if out is not None else reports / "dashboard.html",
        reports,
        paths.lab,
        lang if lang is not None else language(),
        banner,
        style if style is not None else explain_style(),
    )


def _dashboard_command(args: argparse.Namespace) -> int:
    try:
        lang, style = language(args.lang), explain_style()
    except ValueError as e:  # an unknown $GENOKEEPER_LANG or $GENOKEEPER_TONE
        print(f"genokeeper dashboard: {e}", file=sys.stderr)
        return 2
    try:
        # The snapshots and refresh files sit beside the store, as `query` reads them.
        reports, lab = args.db.parent, load_paths().lab
        out = _write(
            args.db, args.run, args.cache, args.out, reports, lab, lang, style=style
        )
    except RunNotFound as e:
        print(f"genokeeper dashboard: {e}", file=sys.stderr)
        return 2
    print(f"genokeeper dashboard: wrote {out}")
    return 0


def register(subparsers: Subparsers) -> None:
    """Add the `dashboard` sub-command."""
    reports = repo_folder() / "reports"
    d = subparsers.add_parser("dashboard", help="write the findings page")
    add_db(d)
    d.add_argument("--run", metavar="RUN_ID", help="a run id (default: the latest run)")
    d.add_argument(
        "--cache",
        type=Path,
        default=reports / "explanations",
        help="the explanations' cache (default: reports/explanations/)",
    )
    d.add_argument(
        "--out",
        type=Path,
        default=reports / "dashboard.html",
        help="the page (default: reports/dashboard.html)",
    )
    d.add_argument(
        "--lang",
        choices=LANGUAGES,
        help="the language the page first opens in (default: $GENOKEEPER_LANG, else en)",
    )
    d.set_defaults(handler=_dashboard_command)
