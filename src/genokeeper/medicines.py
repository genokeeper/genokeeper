"""What a run says about each medicine: the dashboard's Medicines tab.

A medicine is listed when CPIC pairs it with a gene PharmCAT calls (`resources/drugs.tsv`) or
when a statement of the run names it, and nothing is said of any other. The index is needed
because PharmCAT names a medicine only where it has something to say: without it a medicine
whose gene was not read would be missing.

A statement counts when its claim lists drugs: PharmCAT's gene results, ClinPGx's annotations
and the HLA alleles. ClinVar's drug records do not, since they are graded on these or have no
review, nor does the research layer (ClinPGx level 3). What is on the closed topic (`labels.sensitive`) is left out, opened or not."""

from collections.abc import Iterable
from enum import StrEnum
from functools import cache
from importlib.resources import files
from typing import Any

from genokeeper.labels import Audience
from genokeeper.store.db import Kind, Level, Topic


class State(StrEnum):
    """What is known, of one gene and of the medicine; the medicine's is the first of these
    that a gene of its has, except that it is `NOT_READ` only when no gene was read."""

    MATTERS = "matters"
    NOTE = "note"
    PARTLY = "partly"
    NOT_READ = "not_read"
    TYPICAL = "typical"


@cache
def _index() -> dict[str, tuple[str, tuple[str, ...]]]:
    """Each medicine's Russian name and genes."""
    text = files("genokeeper").joinpath("resources", "drugs.tsv").read_text("utf-8")
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    rows = [line.split("\t") for line in lines[1:]]
    return {name: (name_ru, tuple(genes.split())) for name, name_ru, genes in rows}


def russian_names() -> dict[str, str]:
    """Each medicine of the index with its Russian name."""
    return {name: name_ru for name, (name_ru, _) in _index().items()}


def _gene_state(row: dict[str, Any], doubted: set[str]) -> State:
    """The state of a PharmCAT gene result; `doubted`, the genes with a known gap or a
    possible deletion, which a typical result does not rule out."""
    call = row["gene_call"] or {}
    if row["kind"] == Kind.UNASSESSED:
        return State.NOT_READ
    unclear = (call.get("phenotype") or "").startswith("Indeterminate")
    if call.get("level") == Level.LOW or unclear:
        return State.PARTLY
    if not row["typical"]:
        return State.MATTERS
    return State.PARTLY if row["gene"] in doubted else State.TYPICAL


def _state(row: dict[str, Any]) -> State:
    """The state of an annotation or an HLA allele that names its medicines."""
    if row["kind"] == Kind.UNASSESSED or row["reliability"]["level"] == Level.LOW:
        return State.PARTLY
    return State.MATTERS if row["audience"] == Audience.PRESCRIBER else State.NOTE


def _doubts(row: dict[str, Any]) -> bool:
    gap = (row["claim"] or {}).get("type") == "pharmcat_gap"
    reason = row["validity"]["reason"] or ""
    return gap or (row["kind"] == Kind.FINDING and reason.startswith("possible"))


def medicines(statements: Iterable[dict[str, Any]]) -> list[dict[str, Any]]:
    """Each medicine with its Russian name (None: not in the index), its state and, by gene,
    what each statement says of it (`id`; None: the run holds none), by state then name.
    `statements` are the run's findings and unassessed claims in `genokeeper.query`'s shape."""
    rows = [r for r in statements if r["topic"] == Topic.DRUGS and not r["sensitive"]]
    doubted = {row["gene"] for row in rows if _doubts(row)}
    called: dict[str, dict[str, Any]] = {}
    found: dict[str, dict[tuple[str, str | None], State]] = {n: {} for n in _index()}
    for row in rows:
        claim = row["claim"] or {}
        whole_gene = claim.get("type") == "pharmcat_gene"
        if whole_gene:
            called[row["gene"]] = row
        state = _gene_state(row, doubted) if whole_gene else _state(row)
        for drug in claim.get("drugs") or []:
            name = (drug["drug"] if isinstance(drug, dict) else drug).lower()
            found.setdefault(name, {})[row["gene"], row["id"]] = state
    for name, (_, genes) in _index().items():
        for gene in genes:
            row = called.get(gene)
            state = _gene_state(row, doubted) if row else State.NOT_READ
            found[name][gene, row["id"] if row else None] = state
    order = list(State)
    listed = []
    for name, lines in found.items():
        states = set(lines.values())
        if not states:
            continue
        first = min(states, key=order.index)
        if first is State.NOT_READ and len(states) > 1:
            first = State.PARTLY
        listed.append(
            {
                "name": name,
                "name_ru": _index().get(name, (None,))[0],
                "state": first,
                "genes": [
                    {"gene": gene, "id": sid, "state": state}
                    for (gene, sid), state in sorted(
                        lines.items(), key=lambda kv: (kv[0][0], kv[0][1] or "")
                    )
                ],
            }
        )
    return sorted(listed, key=lambda m: (order.index(m["state"]), m["name"]))
