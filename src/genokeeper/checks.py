"""What a run read of each listed disease: the dashboard's tab "What was checked".

The list is packaged (`resources/checks/`): the 24 genetic tests people ask about, then the
conditions `scripts/conditions.py` finds, those of one area with the same genes as one line.
What a run says of a line is computed here from the run, never written in the list, so a wider
screen or a newer calibration moves it by itself.

A line is `NOT_CHECKED` when the commonest cause of the disease was not looked at in any of its
genes, or nothing of them was read; `CHECKED` when every gene was read whole, by all of
`Reason`; `PARTLY` otherwise, each reason with its genes. None of the three says anything of
the person: what was found is in the Results tab."""

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from enum import StrEnum
from importlib.resources import files
from typing import Any

import duckdb

from genokeeper.carrier import (
    SV_NOUNS,
    assessed_sources,
    load_mechanisms,
)
from genokeeper.deletions.screen import DELETION_SCREEN_LIMITS
from genokeeper.evidence.clinvar import parse_clnsig
from genokeeper.labels import sensitive
from genokeeper.sources.paralogs import LPA_TOOL, PARALOGS_TOOL
from genokeeper.sources.repeats import REPEATS_TOOL
from genokeeper.sources.smn import SMN_TOOL
from genokeeper.store.db import Kind

# The conditions that a repeat's length alone causes: the locus answers for the line. Another
# condition of the same gene (episodic ataxia of CACNA1A) is read as any other.
REPEAT_CONDITIONS = {
    "AR": "MONDO:0010735",
    "ATN1": "MONDO:0007435",
    "ATXN1": "MONDO:0008119",
    "ATXN10": "MONDO:0011330",
    "ATXN2": "MONDO:0008458",
    "ATXN3": "MONDO:0007182",
    "ATXN7": "MONDO:0016163",
    "C9orf72": "MONDO:0007105",
    "CACNA1A": "MONDO:0008457",
    "CNBP": "MONDO:0011266",
    "DMPK": "MONDO:0008056",
    "FGF14": "MONDO:0859340",
    "HTT": "MONDO:0007739",
    "JPH3": "MONDO:0011671",
    "NOP56": "MONDO:0013594",
    "PABPN1": "MONDO:0008116",
    "PPP2R2B": "MONDO:0011439",
    "TBP": "MONDO:0011781",
    "THAP11": "MONDO:0975800",
    "ZFHX3": "MONDO:0010847",
}
# A repeat is the main cause of Friedreich ataxia, and a small variant the second allele of some.
_MAIN_REPEAT = "FXN"
# Genes whose commonest disease-causing change no tool here sees, beside `load_mechanisms`: a
# longer alanine repeat of PHOX2B (GeneReviews, NBK1427) and an exchange of SBDS with its near
# copy (NBK1756).
_UNSEEN = {"PHOX2B", "SBDS"}
# The gene whose commonest cause is a lost or doubled exon (`load_mechanisms`): the screens
# look for it and miss many.
_EXONS_LOST = "DMD"
# The share of a gene's known disease-causing sites a run must have read.
MIN_SITES = 0.95


class State(StrEnum):
    CHECKED = "checked"
    PARTLY = "partly"
    NOT_CHECKED = "not_checked"


class Reason(StrEnum):
    """What a run did not read of a gene."""

    MECHANISM = "mechanism"  # the commonest cause of the disease
    UNREAD = "unread"  # any of the gene
    SITES = "sites"  # enough of the known disease-causing sites
    COVERAGE = "coverage"  # enough of the gene's coding sequence
    UNMEASURED = "unmeasured"  # how much of it was read is not measured
    NO_SCREEN = "no_screen"  # long deletions and insertions, in this run
    OUTSIDE = "outside"  # long deletions and insertions, in this gene
    UNRECORDED = (
        "unrecorded"  # maybe those: the run did not keep in which genes it looked
    )
    MISSED = (
        "missed"  # some deletions: a near copy hides them, or the screens miss many
    )
    PART = "part"  # the part its own tool could not state


_NOTHING = {Reason.MECHANISM, Reason.UNREAD}


@dataclass(frozen=True)
class Run:
    """What `gene_reasons` asks of a run, read once."""

    # The known sites, and those of them read at more than low reliability.
    sites: dict[str, tuple[int, int]]
    coverage: dict[
        str, tuple[bool, str | None]
    ]  # read whole, and the tool that owns it
    assessed: set[tuple[str, str]]  # (source, gene) of an assessed gene-level statement
    unstated: set[str]  # the genes whose own tool left a statement unassessed
    screened: bool  # whether every screen for long changes ran
    # The genes they read; None: an older run kept no list, and no other list speaks for it
    genes: frozenset[str] | None


def _table(name: str) -> list[dict[str, str]]:
    path = files("genokeeper").joinpath("resources", "checks", name)
    lines = [x for x in path.read_text("utf-8").splitlines() if not x.startswith("#")]
    return [
        dict(zip(lines[0].split("\t"), x.split("\t"), strict=True)) for x in lines[1:]
    ]


def disease_names() -> dict[str, str]:
    """The Russian name of every listed test and disease by its English one in lower case."""
    rows = [*_table("conditions.tsv"), *_table("checks.tsv")]
    return {row["name"].lower(): row["name_ru"] for row in rows}


def read_run(con: duckdb.DuckDBPyConnection, run_id: str) -> Run:
    classes = con.execute(
        "SELECT DISTINCT claim->>'classification' FROM statement"
        " WHERE run_id = ? AND source = 'clinvar'",
        [run_id],
    ).fetchall()
    known = [c for (c,) in classes if c and parse_clnsig(c).cls == "pathogenic"]
    sites = con.execute(
        "SELECT s.gene, count(*), count(*) FILTER ("
        "c.dosage IN ('0', '1', '2') AND c.level <> 'low')"
        " FROM statement AS s LEFT JOIN call AS c USING (run_id, vid)"
        " WHERE s.run_id = ? AND s.source = 'clinvar'"
        " AND (s.claim->>'classification') IN (SELECT unnest(?)) GROUP BY s.gene",
        [run_id, known],
    ).fetchall()
    coverage = con.execute(
        "SELECT gene, reliable, owner FROM coverage WHERE run_id = ?", [run_id]
    ).fetchall()
    own = con.execute(
        "SELECT source, gene, kind FROM statement"
        " WHERE run_id = ? AND vid IS NULL AND gene IS NOT NULL AND source IN (?, ?, ?, ?)",
        [run_id, REPEATS_TOOL, SMN_TOOL, PARALOGS_TOOL, LPA_TOOL],
    ).fetchall()
    (genes,) = con.execute(
        "SELECT CAST(inputs->'$.screened_genes' AS VARCHAR[]) FROM run WHERE run_id = ?",
        [run_id],
    ).fetchall()[0]
    return Run(
        sites={gene: (n, read) for gene, n, read in sites},
        coverage={gene: (reliable, owner) for gene, reliable, owner in coverage},
        assessed={(s, g) for s, g, kind in own if kind != Kind.UNASSESSED},
        unstated={
            g for s, g, kind in own if kind == Kind.UNASSESSED and s != REPEATS_TOOL
        },
        screened=SV_NOUNS.keys() <= assessed_sources(con, run_id),
        genes=None if genes is None else frozenset(genes),
    )


def gene_reasons(gene: str, run: Run) -> list[Reason]:
    """What `run` did not read of `gene`; none: it was read whole."""
    stated = any(g == gene for _, g in run.assessed)
    in_screen = run.screened and run.genes is not None and gene in run.genes
    unseen = _UNSEEN | (
        load_mechanisms().keys() - ({_EXONS_LOST} if in_screen else set())
    )
    main_repeat = gene == _MAIN_REPEAT and (REPEATS_TOOL, gene) not in run.assessed
    if main_repeat or (gene in unseen and not stated):
        return [Reason.MECHANISM]
    known, read = run.sites.get(gene, (0, 0))
    whole, owner = run.coverage.get(gene, (None, None))
    # A tool that states the gene is measured on its own (`query.gene_coverage`); the
    # repeats' tool states one stretch of it.
    owned = (owner, gene) in run.assessed and owner != REPEATS_TOOL
    if not read and whole is None:
        return [Reason.UNREAD]
    outside = run.genes is not None and gene not in run.genes
    found = {
        Reason.SITES: not known or read < MIN_SITES * known,
        Reason.COVERAGE: whole is False and not owned,
        Reason.UNMEASURED: whole is None,
        Reason.NO_SCREEN: not run.screened,
        Reason.OUTSIDE: run.screened and outside,
        Reason.UNRECORDED: run.screened and run.genes is None,
        Reason.MISSED: run.screened
        and not outside
        and (gene in DELETION_SCREEN_LIMITS or (gene == _EXONS_LOST and not stated)),
        Reason.PART: gene in run.unstated,
    }
    return [reason for reason, holds in found.items() if holds]


def _verdict(genes: Sequence[str], run: Run, *, repeat: bool) -> dict[str, Any]:
    """The state of a line and each reason's genes, in `Reason`'s order."""
    if repeat:
        missing = [g for g in genes if (REPEATS_TOOL, g) not in run.assessed]
        by_gene = {g: [Reason.MECHANISM] if g in missing else [] for g in genes}
    else:
        by_gene = {g: gene_reasons(g, run) for g in genes}
    reasons = {r: [g for g in genes if r in by_gene[g]] for r in Reason}
    if all(_NOTHING & set(found) for found in by_gene.values()):
        state = State.NOT_CHECKED
    else:
        state = State.PARTLY if any(by_gene.values()) else State.CHECKED
    return {"state": state, "reasons": {r: held for r, held in reasons.items() if held}}


def _closed(names: Iterable[str]) -> bool:
    return all(sensitive(None, None, {"condition": name}, None) for name in names)


def checks(
    con: duckdb.DuckDBPyConnection, run_id: str
) -> dict[str, list[dict[str, Any]]]:
    """The `familiar` tests and the `conditions` by area, each with its id, its names in both
    languages, its genes and what `run_id` read of them; `sensitive`, a line of the closed
    topic, whatever was read or found."""
    run = read_run(con, run_id)
    familiar = []
    for row in _table("checks.tsv"):
        genes = row["genes"].split()
        familiar.append(
            {
                "id": f"check:{row['name']}",
                "names": {"en": [row["name"]], "ru": [row["name_ru"]]},
                "genes": genes,
                **_verdict(genes, run, repeat=set(genes) <= REPEAT_CONDITIONS.keys()),
                "blind": {"en": row["blind"], "ru": row["blind_ru"]},
                "better": {"en": row["better"], "ru": row["better_ru"]},
                "sensitive": _closed([row["name"]]),
            }
        )
    lines: dict[tuple[str, str, bool, bool], list[dict[str, str]]] = {}
    for row in _table("conditions.tsv"):
        repeat = REPEAT_CONDITIONS.get(row["genes"]) == row["mondo"]
        key = (row["area"], row["genes"], repeat, _closed([row["name"]]))
        lines.setdefault(key, []).append(row)
    conditions = [
        {
            "id": f"check:{rows[0]['mondo']}",
            "area": area,
            "names": {
                "en": [r["name"] for r in rows],
                "ru": [r["name_ru"] for r in rows],
            },
            "genes": genes.split(),
            **_verdict(genes.split(), run, repeat=repeat),
            "sensitive": closed,
        }
        for (area, genes, repeat, closed), rows in lines.items()
    ]
    return {"familiar": familiar, "conditions": conditions}
