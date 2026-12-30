"""A ClinVar claim's diseases matched to ClinGen's gene-disease curations by MONDO ID.

ClinVar's `CLNDISDB` separates a record's diseases by `|` and each disease's IDs by `,`, and
writes a MONDO ID `MONDO:MONDO:0011450`; ClinGen writes it `MONDO:0011450`. Only MONDO IDs
match (track design, A3: 0.3% of the disease entries on P/LP records carry only an OMIM ID).
"""

import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from functools import cache
from importlib.resources import files

from genokeeper.evidence import clingen
from genokeeper.evidence.clingen import (
    NEGATIVE_VALIDITY,
    POSITIVE_VALIDITY,
    Curation,
)

GENERAL_NOTE = (
    "ClinGen rates the gene {} for {}; beside it the laboratories wrote only a general name,"
    " {}; the gene is well supported for {}, which that name covers, and not for the disease"
    " ClinGen rates so: weaker evidence than a record that names the supported one"
)
_WORD = re.compile(r"[a-z0-9]+")
_CLINVAR_MONDO = "MONDO:MONDO:"
# "Lower extremity-predominant" says nothing of the inheritance.
_SAYS_DOMINANT = re.compile("(?<!pre)dominant")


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


def _undisputed(c: Curation) -> bool:
    return c.classification.lower() not in NEGATIVE_VALIDITY


def dominant_names(curations: Sequence[Curation]) -> tuple[str, ...]:
    """The diseases a positive curation among `curations` calls dominant."""
    return tuple(
        c.name
        for c in curations
        if c.modes & {"AD", "SD"} and _positive([c], frozenset({c.mondo}))
    )


def _subtype(name: str, of: str) -> bool:
    """Whether `name` holds every word of the disease `of` but "genetic", which says nothing
    ("Ciliary dyskinesia, primary, 52" of "primary ciliary dyskinesia"). By name alone: a
    subtype under a name of its own is not seen."""
    words = set(_WORD.findall(of.lower())) - {"genetic"}
    return bool(words) and words <= set(_WORD.findall(name.lower()))


def _supported(rated: Sequence[Curation], known: Sequence[Curation]) -> list[Curation]:
    """The positive curations of `known`, a gene's diseases by every source, that ClinGen's
    `rated` do not contradict: ClinGen's word outranks GenCC's on a disease it rates, and on
    a subtype of one it rates badly, unless it supports another the subtype belongs to."""
    good = [c for c in rated if _positive([c], frozenset({c.mondo}))]
    bad = [c for c in rated if c not in good]

    def subtype_of(c: Curation, group: Sequence[Curation]) -> bool:
        return any(_subtype(c.name, other.name) for other in group)

    ids, good_ids = {c.mondo for c in rated}, {c.mondo for c in good}
    return [
        c
        for c in known
        if _positive([c], frozenset({c.mondo}))
        and (
            c.mondo in good_ids
            or c.mondo not in ids
            and (subtype_of(c, good) or not subtype_of(c, bad))
        )
    ]


DISPUTED_NOTE = (
    "ClinVar calls this variant pathogenic or likely pathogenic for {}, but ClinGen's rating"
    " of the gene, given for {}, is {}. How far to trust the result is not settled:"
    " a geneticist can judge it, and a second test can confirm the variant"
)
DISPUTED_ONE_COPY = (
    "the record names a disease that needs two damaged copies, so one copy may matter only"
    " together with a second one"
)
DISPUTED_EITHER = (
    "the sources know what the record names in both forms, one that a single damaged copy"
    " causes and one that needs two, so one copy may be enough"
)
DISPUTED_UNKNOWN = (
    "for a disease the record names no source says how many damaged copies it needs, so one"
    " copy may be enough"
)


@dataclass(frozen=True)
class Disputed:
    """A record that names a supported disease and keeps, by the gene's other disease, a bad
    rating (`match_curation`): what `level` its own disease would grade it by, the `note`
    that says so, and the note on `one_copy` ("" where one is known to be enough)."""

    level: str
    note: str
    one_copy: str


@dataclass(frozen=True)
class CurationMatch:
    """The classification that grades a claim, and whether a curation of one of its own
    diseases gave it (else it is the gene-level value, or None for an uncurated gene).
    Where that disease outweighs a bad rating of another: the `note` that names both, and
    whether it is `recessive`, and so every disease ClinGen supports for the gene, so that
    one copy is not placed by the badly rated one's inheritance. `general`: the better
    disease is only covered by a general name of the record's (`general_names`), so the grade
    is one step lower (BR-215)."""

    classification: str | None
    matched: bool
    note: str | None = None
    recessive: bool = False
    general: bool = False
    disputed: Disputed | None = None


@cache
def general_names() -> dict[tuple[str, str], frozenset[str]]:
    """The packaged list of general names, by gene and CLNDN name: the MONDO IDs each covers."""
    path = files("genokeeper").joinpath("resources", "clinvar_general_names.tsv")
    lines = path.read_text("utf-8").splitlines()
    rows = [line.split("\t") for line in lines if not line.startswith("#")][1:]
    return {(gene, name): frozenset(ids.split(",")) for gene, name, ids, _ in rows}


# Between equals the MONDO ID decides, never a file's order.
def _worst(rated: Sequence[Curation], found: str) -> Curation:
    return min((c for c in rated if c.classification == found), key=lambda c: c.mondo)


def _best(lifting: Sequence[Curation]) -> Curation:
    return min(
        lifting, key=lambda c: (-clingen.validity_rank(c.classification), c.mondo)
    )


def _disputed_copy(known: Sequence[Curation], named: frozenset[str]) -> str:
    """What one copy means by the modes `known`'s undisputed curations give the diseases
    `named`, weak ones too: "needs two" only where every one is recessive alone."""
    given = [c.modes for c in known if c.mondo in named and _undisputed(c)]
    if all(modes == {"AR"} for modes in given):
        return DISPUTED_ONE_COPY
    every = frozenset[str]().union(*given)
    if every & {"AD", "SD"}:
        return DISPUTED_EITHER if "AR" in every else ""
    return "" if all(given) else DISPUTED_UNKNOWN


def match_curation(
    gene: str,
    diseases: Sequence[frozenset[str]],
    curations: Mapping[str, list[Curation]],
    gene_level: str | None,
    known: Sequence[Curation] = (),
    names: str = "",
    carrier: bool = False,
) -> CurationMatch:
    """The curation of `gene` that grades a claim about `diseases` (`parse_clndisdb`): the
    best supported disease the claim names itself.

    Of the gene's curations whose MONDO ID is one of the claim's, the one `clingen.gene_level`
    picks: positive, then negative, then the rest. With no match the gene-level value
    `gene_level` applies, unmatched. A match that is not positive decides only when the
    claim names no other disease that is well supported (`_supported`) among `known`, the
    gene's diseases by every source (`gencc.gene_diseases`). So GenCC lifts a claim and never
    hides one: its bad ratings, read here too, would hide 1,224 of BRCA2's. With none, a
    general name among the claim's `names` (CLNDN) lifts it by the diseases it covers.
    In a gene of the `carrier` lists an unmatched gene-level value yields to a disease that
    is Definitive or Strong: ClinGen's Limited for POLG is of Leigh syndrome and says nothing
    of Alpers syndrome. A Moderate one can be one old submission (LRP2, Stickler syndrome).
    Elsewhere it stands, because one copy would be placed by a dominant disease whatever
    the variant does to the protein (CLCN2, SCN9A; BR-203), and the match is `disputed`.
    """
    wanted = frozenset().union(*diseases)
    rated = curations.get(gene, [])
    matched = [c for c in rated if c.mondo and c.mondo in wanted]
    found = clingen.gene_level(matched) if matched else gene_level
    supported = _supported(rated, known)
    lifting = [c for c in supported if c.mondo in wanted]
    strong = any(c.classification in ("Definitive", "Strong") for c in lifting)
    if found is None or (
        not matched
        and (not carrier or not strong or found.lower() in POSITIVE_VALIDITY)
    ):
        if found is None or found.lower() in POSITIVE_VALIDITY or not lifting:
            return CurationMatch(found, matched=False)
        best, bad = _best(lifting), _worst(rated, found)
        note = DISPUTED_NOTE.format(best.name, bad.name, found)
        disputed = Disputed(best.classification, note, _disputed_copy(known, wanted))
        return CurationMatch(found, matched=False, disputed=disputed)
    listed = general_names()
    general = [n for n in names.split("|") if not lifting and (gene, n) in listed]
    covered = frozenset[str]().union(*(listed[gene, n] for n in general))
    lifting = lifting or [c for c in supported if c.mondo in covered]
    if found.lower() in POSITIVE_VALIDITY or not lifting:
        return CurationMatch(found, matched=True)
    bad, best = _worst(matched or rated, found), _best(lifting)
    note = (
        f"ClinGen rates the gene {found} for {bad.name}; graded by another disease the"
        f" record names, {best.name} ({best.classification}, GenCC)"
    )
    if general:
        words = " / ".join(n.replace("_", " ") for n in general)
        better = " / ".join(sorted(c.name for c in lifting))
        note = GENERAL_NOTE.format(found, bad.name, words, better)
    # COL6A3's records also name dominant Bethlem myopathy, by an ID nobody rates.
    own = [c for c in rated if _positive([c], frozenset({c.mondo}))]
    recessive = all(c.modes == {"AR"} for c in [*lifting, *own])
    return CurationMatch(best.classification, True, note, recessive, bool(general))


def own_gene(
    genes: Sequence[str],
    diseases: Sequence[frozenset[str]],
    curations: Mapping[str, list[Curation]],
    names: str = "",
    outside: bool = False,
) -> str:
    """The gene of `genes` (the ones a record overlaps, the preferred first) the record is
    about: the first with a positive curation of one of the record's `diseases`, else the
    first its `names` (CLNDN) hold ("FBXO11-related disorders"), else, where the change lies
    `outside` the first gene's exons, the next with a positive curation of any disease, else
    the first. ClinVar 192319 is NTHL1's Gln82Ter and lies in TSC2 too: the ACMG list names
    TSC2, the record's diseases NTHL1."""
    wanted = frozenset().union(*diseases)
    for gene in genes:
        if _positive(curations.get(gene, []), wanted):
            return gene
    for gene in genes:
        if re.search(rf"(?<![A-Za-z0-9-]){re.escape(gene)}-related", names):
            return gene
    for gene in genes[1:] if outside else ():
        known = curations.get(gene, [])
        if _positive(known, frozenset(c.mondo for c in known)):
            return gene
    return genes[0]


def two_copy_names(
    diseases: Sequence[frozenset[str]],
    names: str,
    rated: Sequence[Curation],
    filed: Sequence[Curation],
    *,
    filings_count: bool,
) -> tuple[str, ...]:
    """A record's names that need two copies in its gene, on positive evidence only: the
    name says recessive and not dominant, or ClinGen (`rated`) curates its MONDO ID as
    recessive alone, with no submission to GenCC (`filed`) that calls it dominant and no
    wider or narrower disease of its name that ClinGen does. Weak statements count, disputed
    ones do not. Submitters alone, all agreeing, move a name only where `filings_count`:
    KRT14's epidermolysis bullosa simplex, mostly dominant, has one, who says recessive."""

    def needs_two(ids: frozenset[str], name: str) -> bool:
        if _SAYS_DOMINANT.search(name.lower()) or "recessive" in name.lower():
            return not _SAYS_DOMINANT.search(name.lower())
        by_clingen, by_gencc = (
            [c for c in given if c.mondo in ids and _undisputed(c)]
            for given in (rated, filed)
        )
        kin = [
            c
            for c in filter(_undisputed, rated)
            for own in by_clingen
            if _subtype(own.name, c.name) or _subtype(c.name, own.name)
        ]
        proof = by_clingen or (by_gencc if filings_count else [])
        against = any(c.modes & {"AD", "SD"} for c in [*by_gencc, *kin])
        return bool(proof) and all(c.modes == {"AR"} for c in proof) and not against

    named = zip(diseases, names.split("|"), strict=False)
    return tuple(name for ids, name in named if needs_two(ids, name))


@dataclass(frozen=True)
class Dominance:
    """What the diseases a record names say of one copy: `only`, whether each of them that
    ClinGen does not rate badly is curated dominant and nothing else, the `names` of
    those curated dominant or semidominant at all, and, where `only`, ClinGen's ratings of
    the ones `passed` over. Beside them, what the caller knows of the gene and the variant:
    `enough`, the dominant diseases ClinGen names for a gene whose one lost copy is enough
    (None for any other gene), `scored`, whether ClinGen's dosage score says that it is, not
    the screen's list alone (`ScreenGene`), `loses`, whether the variant loses the copy, and
    `recessive`, the record's names that need two (`two_copy_names`)."""

    only: bool = False
    names: tuple[str, ...] = ()
    passed: tuple[str, ...] = ()
    enough: tuple[str, ...] | None = None
    scored: bool = False
    loses: bool = False
    recessive: tuple[str, ...] = ()


def dominance(
    diseases: Sequence[frozenset[str]],
    names: str,
    known: Sequence[Curation],
    rated: Sequence[Curation] = (),
) -> Dominance:
    """The dominance of a record's `diseases` (`parse_clndisdb`), whose `names` CLNDN gives
    in the same order, by the well-supported curations of its gene (`_supported`; `rated`
    is ClinGen's alone). A disease without a MONDO ID says nothing, nor does one ClinGen
    rates below Moderate (PIK3R1's agammaglobulinemia 7 beside SHORT syndrome, 60763); one with an
    ID but no curated mode keeps `only` False, and so does one called recessive (PNPT1's
    hearing loss 70, dominant by a submitter)."""
    supported = _supported(rated, known)
    modes: list[frozenset[str]] = []
    dominant: list[str] = []
    passed: list[str] = []
    for ids, name in zip(diseases, names.split("|"), strict=False):
        if not ids:
            continue
        own = [c for c in supported if c.mondo in ids]
        if not own and (bad := [c for c in rated if c.mondo in ids]):
            passed += [f"{c.classification} for {c.name}" for c in bad]
            continue
        curated = [c.modes for c in own]
        # A general name covers its recessive forms: ClinGen curates TMC1 for "nonsyndromic
        # genetic hearing loss" as dominant alone, GenCC its recessive deafness 7 too.
        if any(
            c.modes == {"AR"} and _subtype(c.name, d.name)
            for d in own
            for c in supported
        ):
            curated.append(frozenset({"AR"}))
        if "recessive" in name.lower():
            curated = []
        modes.append(frozenset[str]().union(*curated))
        if modes[-1] & {"AD", "SD"}:
            dominant.append(name.replace("_", " "))
    only = bool(modes) and all(m == {"AD"} for m in modes)
    return Dominance(only, tuple(dominant), tuple(passed) if only else ())
