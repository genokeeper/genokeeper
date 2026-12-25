"""A ClinVar claim's diseases matched to ClinGen's gene-disease curations by MONDO ID.

ClinVar's `CLNDISDB` separates a record's diseases by `|` and each disease's IDs by `,`, and
writes a MONDO ID `MONDO:MONDO:0011450`; ClinGen writes it `MONDO:0011450`. Only MONDO IDs
match (track design, A3: 0.3% of the disease entries on P/LP records carry only an OMIM ID).
"""

from collections.abc import Mapping, Sequence
from dataclasses import dataclass

from genokeeper.evidence import clingen
from genokeeper.evidence.clingen import (
    NEGATIVE_VALIDITY,
    POSITIVE_VALIDITY,
    Curation,
)

_CLINVAR_MONDO = "MONDO:MONDO:"


def parse_clndisdb(value: str) -> list[frozenset[str]]:
    """Each disease's MONDO IDs, written as ClinGen writes them, one set per `|` part (an
    empty set for a disease without one, or for `.`)."""
    return [
        frozenset(
            "MONDO:" + part.strip().removeprefix(_CLINVAR_MONDO)
            for part in disease.split(",")
            if part.strip().startswith(_CLINVAR_MONDO)
        )
        for disease in value.split("|")
    ]


def _positive(curations: Sequence[Curation], diseases: frozenset[str]) -> bool:
    """Whether a positive curation among `curations` is of one of `diseases`."""
    return any(
        c.mondo in diseases and c.classification.lower() in POSITIVE_VALIDITY
        for c in curations
    )


@dataclass(frozen=True)
class CurationMatch:
    """The classification that grades a claim, and whether a curation of one of its own
    diseases gave it (else it is the gene-level value, or None for an uncurated gene)."""

    classification: str | None
    matched: bool


def match_curation(
    gene: str,
    diseases: Sequence[frozenset[str]],
    curations: Mapping[str, list[Curation]],
    gene_level: str | None,
    known: Sequence[Curation] = (),
) -> CurationMatch:
    """The curation of `gene` that grades a claim about `diseases` (`parse_clndisdb`).

    Of the gene's curations whose MONDO ID is one of the claim's, the one `clingen.gene_level`
    picks: positive, then negative, then the rest. Diseases with no curation are ignored
    while one matches. With no match the gene-level value `gene_level` applies, unmatched;
    so does a positive one over a match that is neither positive nor negative (Limited),
    when the claim names another disease with a positive curation among `known`, the gene's
    diseases by every source (`gencc.gene_diseases`). ClinGen rates TRIM32 Limited for
    Bardet-Biedl syndrome 11 and Definitive for muscular dystrophy; ClinVar's records name
    the first and, under a narrower MONDO ID that GenCC alone curates, the second.
    """
    wanted = frozenset().union(*diseases)
    matched = [c for c in curations.get(gene, []) if c.mondo and c.mondo in wanted]
    if not matched:
        return CurationMatch(gene_level, matched=False)
    found = clingen.gene_level(matched)
    others = wanted - {c.mondo for c in matched}
    if (
        found.lower() not in POSITIVE_VALIDITY | NEGATIVE_VALIDITY
        and (gene_level or "").lower() in POSITIVE_VALIDITY
        and _positive(known, others)
    ):
        return CurationMatch(gene_level, matched=False)
    return CurationMatch(found, matched=True)


def own_gene(
    genes: Sequence[str],
    diseases: Sequence[frozenset[str]],
    curations: Mapping[str, list[Curation]],
) -> str:
    """The gene of `genes` (the ones a record overlaps, the preferred first) the record is
    about: the first with a positive curation of one of the record's `diseases`, else the
    first. ClinVar 192319 is NTHL1's Gln82Ter and lies in TSC2 too: the ACMG list names
    TSC2, the record's diseases NTHL1."""
    wanted = frozenset().union(*diseases)
    for gene in genes:
        if _positive(curations.get(gene, []), wanted):
            return gene
    return genes[0]


@dataclass(frozen=True)
class Dominance:
    """What the diseases a record names say of one copy: `only`, whether each of them is
    curated dominant and nothing else, and the `names` of those curated dominant or
    semidominant at all."""

    only: bool = False
    names: tuple[str, ...] = ()


def dominance(
    diseases: Sequence[frozenset[str]], names: str, curations: Sequence[Curation]
) -> Dominance:
    """The dominance of a record's `diseases` (`parse_clndisdb`), whose `names` CLNDN gives
    in the same order, by the positive `curations` of its gene. A disease without a MONDO ID
    says nothing; one with an ID but no curated mode keeps `only` False."""
    modes: list[frozenset[str]] = []
    dominant: list[str] = []
    for ids, name in zip(diseases, names.split("|"), strict=False):
        if not ids:
            continue
        curated = [
            c.modes
            for c in curations
            if c.mondo in ids and c.classification.lower() in POSITIVE_VALIDITY
        ]
        modes.append(frozenset[str]().union(*curated))
        if modes[-1] & {"AD", "SD"}:
            dominant.append(name.replace("_", " "))
    only = bool(modes) and all(m == {"AD"} for m in modes)
    return Dominance(only, tuple(dominant))
