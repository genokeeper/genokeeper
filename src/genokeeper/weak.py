"""The dashboard's closed section "Weak or unchecked": the research scores and the values a
calibration table withheld that may be shown with a mark (how accurate, or why unchecked), and
ClinVar's classes that too little review stands behind, and its pathogenic claims whose gene
ClinGen rates badly for another disease ("disputed").

`_line` is the whole list of what may be shown, and anything it does not name stays hidden: a
value known to mislead (FMR1, AFF2 and RFC1, a long deletion the read depth contradicts, a
mitochondrial level under `MITO_SHOWN`, PharmCAT's read-backed phase) and a score for the other
sex. No line carries a verdict: what the statement would be were its value true stays with the
agent (`claim.withheld`). Each line has the one reason it is weak (`group`, a heading of
`weak_groups` in the catalog). A line is not a finding, so no view, count or group holds it."""

import re
from collections.abc import Iterable
from functools import cache
from importlib.resources import files
from typing import Any

from genokeeper.evidence.clinvar import UNREVIEWED_DISEASE, UNREVIEWED_DRUG
from genokeeper.prs.scores import load_research_scores, load_scores
from genokeeper.sources.prs import MIN_OVERLAP
from genokeeper.store.db import Kind

# Below this level the calibration libraries gave heteroplasmies that count as false.
MITO_SHOWN = 0.60
# The withheld repeat sizes that may be shown, each with why it is weak.
REPEATS = {
    "ZFHX3": "repeat_unproven",
    "THAP11": "repeat_unproven",
    "PPP2R2B": "repeat_unproven",
    "NOP56": "repeat_few_reads",
    "TBP": "repeat_few_reads",
    "CACNA1A": "repeat_off_by_3",
    "ATXN2": "repeat_off_by_3",
}
# The test that answers a disease of an unreviewed class, where there is a plain one.
TESTS = {
    "Dihydropyrimidine_dehydrogenase_deficiency": "a uracil blood test (DPD activity)",
    "Gilbert_syndrome": "a bilirubin blood test",
}
_RESPONSE = re.compile(r"_response(_-_.*)?$")
BLOOD = {"ABO", "FUT3", "C4A", "C4B", "CTL2", "MAM", "PIGG", "XG"}


@cache
def _reasons() -> dict[str, str]:
    """Why each research score is weak, by its PGS Catalog id; none for a blood test's."""
    path = files("genokeeper").joinpath("resources", "pgs", "weak_reasons.tsv")
    lines = path.read_text("utf-8").splitlines()
    rows = [line.split("\t") for line in lines if not line.startswith("#")][1:]
    return {pgs_id: reason for pgs_id, reason in rows}


@cache
def blood_tests() -> set[str]:
    """The scores for what a blood test measures, by PGS Catalog id: the list says it of a
    score that an older run stored without the mark too."""
    return {s.pgs_id for s in (*load_scores(), *load_research_scores()) if s.lab_test}


def _score(
    claim: dict[str, Any], score: dict[str, Any], pgs_id: str, group: str
) -> dict[str, Any] | None:
    if score.get("decile") is None and score.get("percentile") is None:
        return None
    rate = score["match_rate"]
    return {
        # Not a blood test: said first, whatever else makes the score weak.
        "group": "lab_test" if pgs_id in blood_tests() else group,
        "name": claim["condition"],
        "trait_efo": claim.get("trait_efo"),
        "score": score,
        "part": rate if rate < MIN_OVERLAP else None,
        "why": claim.get("why"),
    }


def _named(row: dict[str, Any]) -> str:
    marker = row["marker"]["rsid"] or str(row["marker"]["grch38"]).removeprefix("GRCh38:")  # fmt: skip
    return f"{row['gene']} {marker}"


def _unreviewed(row: dict[str, Any], claim: dict[str, Any]) -> dict[str, Any] | None:
    """A drug-response record no reviewer gave a star and nothing else states, by the medicines
    it names; or ClinVar's class for a disease that few laboratories stand behind (BR-217)."""
    if row["kind"] != Kind.UNASSESSED:
        return None
    reason = str(row["validity"]["reason"])
    name, condition = _named(row), str(claim.get("condition"))
    said = {"condition": condition, "level": row["validity"]["source_level"]}
    if reason.startswith(UNREVIEWED_DISEASE):
        test = TESTS.get(condition)
        return {"group": "disease_unreviewed", "name": name, "class": said, "test": test}  # fmt: skip
    if reason.startswith(UNREVIEWED_DRUG):
        named = [part for part in condition.split("|") if _RESPONSE.search(part)]
        drugs = [_RESPONSE.sub("", part).replace("_", " ").lower() for part in named]
        what = {"drugs": list(dict.fromkeys(drugs))} if drugs else {"class": said}
        return {"group": "drug_unreviewed", "name": name, **what}
    return None


def _line(row: dict[str, Any]) -> dict[str, Any] | None:
    """What the section says of a statement, or None: it stays hidden."""
    claim = row["claim"] or {}
    source, kind = row["sources"][0]["source"], claim.get("type")
    if disputed := claim.get("disputed"):
        copies = row["genotype"]["dosage"]
        return {"group": "disputed", "name": _named(row), "disputed": disputed, "dosage": copies}  # fmt: skip
    if row["id"].startswith("clinvar:"):
        return _unreviewed(row, claim)
    pgs_id = row["id"].split(":")[-1]
    if kind == "pgs_research" and row["kind"] == Kind.FINDING:
        # A score an older run holds and the list no longer does has no reason of its own.
        group = _reasons().get(pgs_id, "not_chosen")
        return _score(claim, row["effect"]["score"], pgs_id, group)
    if row["kind"] != Kind.UNASSESSED or not claim.get("withheld"):
        return None
    held = claim["withheld"][0]
    value, reason = held["value"], held["reason"]
    test = (held["confirm"] or "").removeprefix("needs confirmation by ")
    if source == "pgsc_calc" and kind == "pgs" and reason.startswith("score overlap"):
        return _score(claim, value, pgs_id, "score_part")
    if kind == "insertion" and set(value["callers"]) == {"scramble"}:
        family = value["callers"]["scramble"].split()[0]
        found = {"group": "insertion", "name": row["gene"], "family": family}
        return {**found, "test": test}
    # The other reasons say what the calibration found, so they hold for its own only.
    if not reason.startswith("not covered: "):
        return None
    if kind == "repeat_expansion" and row["gene"] in REPEATS:
        group = REPEATS[row["gene"]]
        sizes = [{k: a[k] for k in ("repeats", "ci")} for a in value["alleles"]]
        if group == "repeat_unproven" and len({a["repeats"] for a in sizes}) == 1:
            group = "repeat_same_length"
        return {"group": group, "name": row["gene"], "sizes": sizes, "test": test}
    if row["id"] == "paralogs:AMY1":
        copies = sorted({v["copies"] for v in value.values()})
        return {"group": "amy1", "name": "AMY1", "copies": copies, "test": test}
    if kind == "blood_group" and claim["system"] in BLOOD:
        partly = held["would_be"] == Kind.UNASSESSED
        found = {"group": "blood", "name": claim["system"], "blood": value}
        return {**found, "partly": partly, "test": test}
    if kind == "mitomap" and value["level"] >= MITO_SHOWN:
        level = value["level"]
        return {"group": "mito", "name": claim["allele"], "level": level, "test": test}
    return None


def weak(statements: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """The section's lines, by name; `statements` are the run's findings and unassessed claims
    in `genokeeper.query`'s shape."""
    found = [(row["id"], _line(row)) for row in statements]
    lines = [{"id": sid, **line} for sid, line in found if line is not None]
    return sorted(lines, key=lambda x: (x["name"].lower(), x["id"]))
