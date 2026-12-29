"""What a run says about each medicine: the dashboard's Medicines tab.

A medicine is listed when CPIC pairs it with a gene PharmCAT calls (`resources/drugs.tsv`) or
when a statement of the run names it, and nothing is said of any other. The index is needed
because PharmCAT names a medicine only where it has something to say: without it a medicine
whose gene was not read would be missing.

A statement counts when its claim lists drugs: PharmCAT's gene results, ClinPGx's annotations
and the HLA alleles. ClinVar's drug records do not, since they are graded on these or have no
review, nor does the research layer (ClinPGx level 3). What is on the closed topic (`labels.sensitive`) is left out, opened or not."""

import json
from collections.abc import Collection, Iterable, Iterator
from enum import StrEnum
from functools import cache
from importlib.resources import files
from typing import Any

import duckdb

from genokeeper.evidence.clinvar import NO_CONCLUSION
from genokeeper.labels import Audience
from genokeeper.store.db import Kind, Level, Topic

# The claim types that say nothing of the gene's own result: a common variant's association
# with a trait, and what is listed under its own medicine or is the gene's result itself.
_SPEAKS_FOR_ITSELF = frozenset(
    {
        "gwas_association",
        "hla_allele",
        "hla_association",
        "pharmcat_gene",
        "pharmgkb_clinical_annotation",
    }
)
# The claim types that leave a gene typical when they found nothing, or rest on its result.
_READ_AS_ORDINARY = frozenset(
    {"clinvar_germline", "paralog_copy_number", "repeat_expansion"}
)
# How far beside a gene an event still counts: the promoter lies there (UGT1A1*28, VKORC1).
_BESIDE = 2_000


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


def _gene_state(row: dict[str, Any], doubted: Collection[str]) -> State:
    """The state of a PharmCAT gene result; `doubted`, the genes of
    which the run holds something else that is not ordinary."""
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


@cache
def _spans() -> dict[str, tuple[str, int, int]]:
    """Where each gene PharmCAT calls lies on GRCh38 (`resources/drug_gene_spans.tsv`)."""
    path = files("genokeeper").joinpath("resources", "drug_gene_spans.tsv")
    lines = path.read_text("utf-8").splitlines()
    rows = [line.split("\t") for line in lines if not line.startswith("#")][1:]
    return {gene: (chrom, int(lo), int(hi)) for gene, chrom, lo, hi in rows}


def _places(value: Any) -> Iterator[tuple[str, int, int]]:
    """Every place a claim names, at any depth (a withheld event is inside a list)."""
    if isinstance(value, dict):
        if {"chrom", "start", "end"} <= value.keys():
            yield value["chrom"], value["start"], value["end"]
        for inner in value.values():
            yield from _places(inner)
    elif isinstance(value, list):
        for inner in value:
            yield from _places(inner)


def ordinary(kind: str, claim: dict[str, Any], dosage: str | None, reason: str) -> bool:
    """Whether a statement on a drug gene leaves a typical result typical. This names what
    does; anything else, a claim type this version does not know included, is a doubt."""
    about = claim.get("type")
    if about in _SPEAKS_FOR_ITSELF:
        return True
    if about in _READ_AS_ORDINARY:
        read = kind == Kind.NON_FINDING and dosage in (None, "0")
        return read or reason.startswith(("graded on ", NO_CONCLUSION))
    return False


def doubted(con: duckdb.DuckDBPyConnection, run_id: str) -> set[str]:
    """The drug genes of which the run holds anything not `ordinary`, named by a statement
    or covered by the place it names, or whose coding sequence was poorly read."""
    genes = list(_spans())
    rows = con.execute(
        "SELECT s.gene, s.kind, s.claim, c.dosage, coalesce(s.reason, '')"
        " FROM statement AS s LEFT JOIN call AS c USING (run_id, vid) WHERE s.run_id = ?"
        " AND coalesce(s.claim->>'type', '') NOT IN (SELECT unnest(?::VARCHAR[]))"
        # Of ClinVar's many statements, only a drug gene's own: none names a place.
        " AND (coalesce(s.claim->>'type', '') <> 'clinvar_germline'"
        " OR s.gene IN (SELECT unnest(?::VARCHAR[])))",
        [run_id, sorted(_SPEAKS_FOR_ITSELF), genes],
    ).fetchall()
    found = {
        gene
        for (gene,) in con.execute(
            "SELECT gene FROM coverage WHERE run_id = ? AND NOT reliable", [run_id]
        ).fetchall()
    }
    for gene, kind, text, dosage, reason in rows:
        claim = json.loads(text) if text else {}
        if ordinary(kind, claim, dosage, reason):
            continue
        found.add(gene)
        for chrom, start, end in _places(claim):
            found |= {
                name
                for name, (at, lo, hi) in _spans().items()
                if at == chrom and start <= hi + _BESIDE and end >= lo - _BESIDE
            }
    return found & set(genes)


def medicines(
    statements: Iterable[dict[str, Any]], doubted: Collection[str]
) -> list[dict[str, Any]]:
    """Each medicine with its Russian name (None: not in the index), its state and, by gene,
    what each statement says of it (`id`; None: the run holds none), by state then name.
    `statements` are the run's findings and unassessed claims in `genokeeper.query`'s shape;
    `doubted` is `doubted`'s."""
    rows = [r for r in statements if r["topic"] == Topic.DRUGS and not r["sensitive"]]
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
