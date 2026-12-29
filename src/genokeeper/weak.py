"""The dashboard's closed section "Weak or unchecked": the research scores and the values a
calibration table withheld that may be shown with a mark (how accurate, or why unchecked).

`_line` is the whole list of what may be shown, and anything it does not name stays hidden: a
value known to mislead (FMR1, AFF2 and RFC1, a long deletion the read depth contradicts, a
mitochondrial level under `MITO_SHOWN`, PharmCAT's read-backed phase) and a score for the other
sex. No line carries a verdict: what the statement would be were its value true stays with the
agent (`claim.withheld`). A line is not a finding, so no view, count or group holds it."""

from collections.abc import Iterable
from typing import Any

from genokeeper.sources.prs import MIN_OVERLAP
from genokeeper.store.db import Kind

# Below this level the calibration libraries gave heteroplasmies that count as false.
MITO_SHOWN = 0.60
# The withheld repeat sizes that may be shown, each with its mark (`weak_marks` in the catalog).
REPEATS = {
    "ZFHX3": "repeat_unproven",
    "THAP11": "repeat_unproven",
    "PPP2R2B": "repeat_unproven",
    "NOP56": "repeat_few_reads",
    "TBP": "repeat_few_reads",
    "CACNA1A": "repeat_off_by_3",
    "ATXN2": "repeat_off_by_3",
}
BLOOD = {"ABO", "FUT3", "C4A", "C4B", "CTL2", "MAM", "PIGG", "XG"}


def _score(claim: dict[str, Any], score: dict[str, Any]) -> dict[str, Any] | None:
    if score.get("decile") is None and score.get("percentile") is None:
        return None
    rate = score["match_rate"]
    return {
        "group": "scores",
        "name": claim["condition"],
        "trait_efo": claim.get("trait_efo"),
        "score": score,
        "part": rate if rate < MIN_OVERLAP else None,
        "marks": [],
        "why": claim.get("why"),
    }


def _line(row: dict[str, Any]) -> dict[str, Any] | None:
    """What the section says of a statement, or None: it stays hidden."""
    claim = row["claim"] or {}
    source, kind = row["sources"][0]["source"], claim.get("type")
    if kind == "pgs_research" and row["kind"] == Kind.FINDING:
        return _score(claim, row["effect"]["score"])
    if row["kind"] != Kind.UNASSESSED or not claim.get("withheld"):
        return None
    held = claim["withheld"][0]
    value, reason = held["value"], held["reason"]
    test = (held["confirm"] or "").removeprefix("needs confirmation by ")
    if source == "pgsc_calc" and kind == "pgs" and reason.startswith("score overlap"):
        return _score(claim, value)
    if kind == "insertion" and set(value["callers"]) == {"scramble"}:
        family = value["callers"]["scramble"].split()[0]
        found = {"group": "other", "name": row["gene"], "family": family}
        return {**found, "marks": ["insertion"], "test": test}
    # The marks below say what the calibration found, so they hold for its reasons only.
    if not reason.startswith("not covered: "):
        return None
    if kind == "repeat_expansion" and row["gene"] in REPEATS:
        mark = REPEATS[row["gene"]]
        sizes = [{k: a[k] for k in ("repeats", "ci")} for a in value["alleles"]]
        if mark == "repeat_unproven" and len({a["repeats"] for a in sizes}) == 1:
            mark = "repeat_same_length"
        found = {"group": "repeats", "name": row["gene"], "sizes": sizes}
        return {**found, "marks": [mark], "test": test}
    if row["id"] == "paralogs:AMY1":
        copies = sorted({v["copies"] for v in value.values()})
        found = {"group": "other", "name": "AMY1", "copies": copies}
        return {**found, "marks": ["amy1"], "test": test}
    if kind == "blood_group" and claim["system"] in BLOOD:
        partly = held["would_be"] == Kind.UNASSESSED
        marks = ["blood", *(["blood_partly"] if partly else [])]
        found = {"group": "blood", "name": claim["system"], "blood": value}
        return {**found, "marks": marks, "test": test}
    if kind == "mitomap" and value["level"] >= MITO_SHOWN:
        found = {"group": "other", "name": claim["allele"], "level": value["level"]}
        return {**found, "marks": ["mito"], "test": test}
    return None


def weak(statements: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """The section's lines, by name; `statements` are the run's findings and unassessed claims
    in `genokeeper.query`'s shape."""
    found = [(row["id"], _line(row)) for row in statements]
    lines = [{"id": sid, **line} for sid, line in found if line is not None]
    return sorted(lines, key=lambda x: (x["name"].lower(), x["id"]))
