"""What CPIC's, DPWG's and the FDA's texts on a medicine ask for, by gene result.

The table (`resources/clinpgx/guidelines.tsv`, scripts/drug_guidelines.py) is PharmCAT's own:
which genes and alleles each guideline goes by, and whether it asks for a change there. The
store keeps neither: PharmCAT names a medicine under a gene with the strength of the advice,
which is as strong where the advice is to change nothing, and names none for a gene that was
not read."""

from collections.abc import Mapping
from enum import StrEnum
from functools import cache
from importlib.resources import files
from typing import Any, NamedTuple

TABLE = files("genokeeper").joinpath("resources", "clinpgx", "guidelines.tsv")
# The FDA's texts are no dosing guideline: a change they ask for is said, nothing else, and
# only by a gene that no guideline on the medicine goes by.
CHANGE_ONLY = frozenset({"FDA"})
_ANY, _NO = "Any Result", "No Result"


class Asks(StrEnum):
    CHANGE = "change"
    ADVICE = "advice"
    SILENT = "silent"  # it gives no recommendation
    NONE = "none"  # it asks for no change


class _Row(NamedTuple):
    asks: Asks
    result: dict[str, str]


@cache
def _table() -> dict[str, dict[tuple[str, tuple[str, ...]], list[_Row]]]:
    """By medicine and by guideline (its source and genes), what it asks for."""
    lines = TABLE.read_text("utf-8").splitlines()
    found: dict[str, dict[tuple[str, tuple[str, ...]], list[_Row]]] = {}
    for line in [line for line in lines if not line.startswith("#")][1:]:
        source, asks, result, medicines = line.split("\t")
        key = dict(part.split("=", 1) for part in result.split(";"))
        for name in medicines.split("; "):
            rows = found.setdefault(name, {}).setdefault((source, tuple(key)), [])
            rows.append(_Row(Asks(asks), key))
    return found


def covered() -> set[str]:
    """The medicines that a CPIC or DPWG guideline speaks of."""
    return {name for name in _table() if used(name)}


def used(medicine: str) -> dict[str, set[str]]:
    """The genes CPIC's and DPWG's guidelines on a medicine go by, each with the alleles they
    name where they go by a carried allele (HLA)."""
    genes: dict[str, set[str]] = {}
    for (source, _), rows in _table().get(medicine, {}).items():
        for gene, result in (i for row in rows for i in row.result.items() if source not in CHANGE_ONLY):  # fmt: skip
            alleles = genes.setdefault(gene, set())
            if gene.startswith("HLA-") and result.startswith("*"):
                alleles.add(result.split()[0])
    return genes


def results(call: Mapping[str, Any], claim: Mapping[str, Any]) -> set[str]:
    """Every word of the table that a stored gene call answers to; none where PharmCAT does
    not know what the call means. The call holds an activity score as a number, 0.0 among them;
    a bin (`≥3.0`) and alternatives (`1.0 or 2.0`) are only in the claim's text."""
    if "Indeterminate" in (call.get("phenotype") or ""):
        return set()
    phenotypes = (call.get("phenotype") or "n/a").split(" or ")
    said = {part for phenotype in phenotypes for part in phenotype.split("; ")}
    scores = (claim.get("activity_score"), call.get("activity_score"))
    said |= {part for s in scores if s is not None for part in str(s).split(" or ")}
    pairs = (call.get("diplotype") or "").split(" or ")
    return (said | {"/".join(sorted(pair.split("/"))) for pair in pairs}) - {""}


def asks(medicine: str, read: Mapping[str, set[str]]) -> dict[str, tuple[Asks, set[str]]]:  # fmt: skip
    """What each source asks for, by the `results` of the genes that were `read`, and the genes
    it asks by; a source that has no word on them is left out. A pair of alleles is the closest
    word."""

    def fits(gene: str, result: str) -> bool:
        if gene not in read:
            return result == _NO
        return result == _ANY or result in read[gene]

    found: dict[str, tuple[Asks, set[str]]] = {}
    for (source, genes), rows in _table().get(medicine, {}).items():
        fit = [row for row in rows if all(fits(*i) for i in row.result.items())]
        fit = [row for row in fit if any("/" in r for r in row.result.values())] or fit
        carried = all(gene.startswith("HLA-") and gene in read for gene in genes)
        # A guideline on carried alleles speaks only of those who carry one.
        silent = [Asks.SILENT] if carried and source not in CHANGE_ONLY else []
        if said := [row.asks for row in fit] or silent:
            new = (min(said, key=list(Asks).index), set(genes))
            old = found.get(source, new)
            found[source] = min(old, new, key=lambda told: list(Asks).index(told[0]))
    return found


def of_gene(gene: str, call: Mapping[str, Any], claim: Mapping[str, Any]) -> set[Asks]:  # fmt: skip
    """What the guidelines ask for by one gene's result alone, whatever the medicine. One that
    has advice whatever was read (warfarin's) counts as advice: it does not judge the result."""
    read = {gene: results(call, claim)}
    found: set[Asks] = set()
    for name, table in _table().items():
        if any(gene in genes for _, genes in table):
            told = [row for rows in table.values() for row in rows]
            whatever = any(_ANY in row.result.values() for row in told)
            found |= {Asks.ADVICE} if whatever else {w for w, _ in asks(name, read).values()}  # fmt: skip
    return found
