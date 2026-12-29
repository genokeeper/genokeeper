"""How many copies of a gene the run's losses hit: the one place that answers it.

A gene's hits (`gene_hits`) are its ClinVar and predicted small variants, and the deletions,
depth losses and insertions the structural screens call in it. A gain is none. A small variant
is `sure` or not: a truncating one with conflicting reports and an unknown genotype are not.
`copies_hit` says one, two or not known (None). The screens measure no zygosity, so a loss
they call on both copies is "not known". A small variant and a screen's loss are never counted
together: the variant's row says apart what the loss would mean if it is real
(`promote._loss_beside`). A variant on one copy inside a deletion speaks against it (`_against`). Not
read here: the copies of genes with a near copy (SMN1, STRC, GBA1), and a loss of a megabase or
more beside another hit: it is no one gene's event.
"""

import json
from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass

from genokeeper.annotate.vep import locus
from genokeeper.evidence.clinvar import UNREVIEWED_DISEASE, parse_clnsig
from genokeeper.evidence.predicted import FAILED_GATE
from genokeeper.insertions import INSERTION_WORDING
from genokeeper.phasing import Pair, Phase
from genokeeper.sources import Collected, Fields, Row
from genokeeper.sources.cnv import CNV_TOOL, GAIN_WORDING, LOSS_WORDING
from genokeeper.sources.deletions import DELETION_WORDING, DELETIONS_TOOL
from genokeeper.sources.predicted import PREDICTED_TOOL

SMALL = "small variant"
_SMALL_TOOLS = frozenset({"clinvar", PREDICTED_TOOL})
_SCREENS = frozenset({DELETIONS_TOOL, CNV_TOOL, INSERTION_WORDING.tool})
# Claim type -> what a reason calls it. A gain is one only as a tandem duplication that may
# break the gene (`Row.truncates`), as its own row is graded.
_LOSSES = {
    **{
        w.claim_type: w.noun
        for w in (DELETION_WORDING, LOSS_WORDING, INSERTION_WORDING)
    },
    GAIN_WORDING.claim_type: "tandem duplication",
    "named_copy_number": DELETION_WORDING.noun,
}
# From this length on, a small variant and a screen's call within as many bases of each other
# are one event told twice: the screens start here, and their breakpoints are not exact.
_SAME_EVENT = 50
_MEGABASE = 1_000_000
# How far inside a deletion's called span a variant must lie to be in it: the edges of a call
# from split reads are near exact, a depth caller's off by a bin or two of 500. Nearer the edge it
# may be outside, so the pair, which is told with an "if", is still told.
_EDGE = {DELETION_WORDING.noun: _SAME_EVENT, LOSS_WORDING.noun: 1_000}


@dataclass(frozen=True)
class Hit:
    """A loss in a gene: the row it is `at` (source, row), its `noun`, its `key` (a small
    variant's vid, else its span), its GRCh38 span, the `copies` it hits (None: not known),
    whether it is `sure` (never a screen's), and whether it `counts` beside another: a
    conflicting variant that does not truncate and a loss of a megabase are read for their
    own rows alone."""

    at: tuple[int, int]
    noun: str
    key: str
    chrom: str
    start: int
    end: int
    copies: int | None
    sure: bool
    counts: bool = True


def gene_hits(
    collected: Sequence[Collected], haploid: Callable[[str, int], bool]
) -> dict[str, list[Hit]]:
    """Every gene's hits, those on a haploid locus left out (one copy is all there is). Each
    is read on the call the store keeps at its vid, the first one written."""
    calls: dict[object, Fields] = {}
    for c in collected:
        for row in c.rows:
            if row.call is not None:
                calls.setdefault(row.call["vid"], row.call)
    found: dict[str, list[Hit]] = {}
    for i, c in enumerate(collected):
        for j, row in enumerate(c.rows):
            source = row.statement.get("source")
            if source in _SMALL_TOOLS:
                hits = _small(row, calls, (i, j))
            elif source in _SCREENS:
                hits = _structural(row, calls, (i, j))
            else:
                continue
            for gene, hit in hits:
                if not haploid(hit.chrom, hit.start):
                    found.setdefault(gene, []).append(hit)
    return found


def _small(
    row: Row, calls: Mapping[object, Fields], at: tuple[int, int]
) -> Iterator[tuple[str, Hit]]:
    s = row.statement
    gene, vid = str(s.get("gene") or ""), s.get("vid")
    call = calls.get(vid) if vid is not None else None
    if not gene or call is None or call.get("dosage") == "0":
        return
    sure = counts = True
    if s.get("source") == PREDICTED_TOOL:
        counts = FAILED_GATE not in str(s.get("reason"))
    else:
        # APOE's diplotype, from ClinVar's sites, is no record and has no class.
        cls = parse_clnsig(
            json.loads(str(s.get("claim"))).get("classification", "")
        ).cls
        weak = str(s.get("reason")).startswith(UNREVIEWED_DISEASE)
        if weak or cls not in ("pathogenic", "conflicting"):
            return
        sure = cls == "pathogenic"
        counts = sure or row.truncates
    copies = {"1": 1, "2": 2}.get(str(call.get("dosage")))
    chrom, pos, ref, _ = locus(str(vid))
    sure = sure and copies is not None
    yield (
        gene,
        Hit(at, SMALL, str(vid), chrom, pos, pos + len(ref), copies, sure, counts),
    )


def _structural(
    row: Row, calls: Mapping[object, Fields], at: tuple[int, int]
) -> Iterator[tuple[str, Hit]]:
    s = row.statement
    claim = json.loads(str(s.get("claim")))
    kind = claim.get("type")
    noun = _LOSSES.get(kind)
    if noun is None or (kind == GAIN_WORDING.claim_type and not row.truncates):
        return
    copies = 1 if calls.get(s.get("vid"), {}).get("dosage") == "1" else None
    chrom, start, end = claim["chrom"], claim["start"], claim["end"]
    counts = end - start < _MEGABASE
    key = f"{chrom}:{start}-{end}"
    for gene in claim.get("genes_hit") or [s.get("gene")]:
        yield str(gene), Hit(at, noun, key, chrom, start, end, copies, False, counts)


def _one_event(a: Hit, b: Hit) -> bool:
    """Whether `a` and `b` are one event two tools call, or two rows of one."""
    if a.key == b.key:
        return True
    if a.noun == b.noun == SMALL or not (_long(a) and _long(b)):
        return False
    near = a.start <= b.end + _SAME_EVENT and b.start <= a.end + _SAME_EVENT
    return a.chrom == b.chrom and near


def _long(hit: Hit) -> bool:
    if hit.noun != SMALL:
        return True
    _, _, ref, alt = locus(hit.key)
    return abs(len(ref) - len(alt)) >= _SAME_EVENT


def _against(a: Hit, b: Hit) -> bool:
    """Whether `a` is a small variant on one copy inside the deletion `b`, so that both
    cannot be: on the other copy it would be the only allele left, on the same one gone."""
    edge = _EDGE.get(b.noun)
    if a.noun != SMALL or a.copies != 1 or edge is None or a.chrom != b.chrom:
        return False
    return b.start + edge <= a.start and a.end <= b.end - edge


def others(hit: Hit, hits: Sequence[Hit]) -> list[Hit]:
    """The `hits` that count beside `hit`: another event, neither it nor any small variant
    speaking against a deletion among them."""
    return [
        h
        for h in hits
        if h.counts
        and not _one_event(hit, h)
        and not _against(h, hit)
        and not any(_against(a, h) for a in hits)
    ]


def pair(a: Hit, b: Hit) -> Pair:
    """Two small variants as `phasing` names them."""
    x, y = sorted((locus(a.key), locus(b.key)))
    return x, y


def phase(a: Hit, b: Hit, phases: Mapping[Pair, Phase]) -> Phase:
    """Whether two events share a copy; no read shows it for a screen's call."""
    if SMALL != a.noun or SMALL != b.noun:
        return Phase.UNPHASED
    return phases.get(pair(a, b), Phase.UNPHASED)


def copies_hit(
    hit: Hit, hits: Sequence[Hit], phases: Mapping[Pair, Phase]
) -> int | None:
    """How many copies of their gene `hit` and the `others` of its `hits` leave damaged: two
    with a sure one on both or a sure pair in trans; one where some hit is on one copy and
    every other is in cis with it; None where that is not known."""
    group = [hit, *others(hit, hits)]
    beside = [(h, [o for o in group if not _one_event(h, o)]) for h in group]
    if any(
        h.sure
        and (
            h.copies == 2
            or any(o.sure and phase(h, o, phases) is Phase.IN_TRANS for o in found)
        )
        for h, found in beside
    ):
        return 2
    told_twice = [h for h in hits if _one_event(hit, h)]
    if any(h.copies is None for h in [*group, *told_twice]):
        return None
    alone = any(all(phase(h, o, phases) is Phase.IN_CIS for o in f) for h, f in beside)
    return 1 if alone else None
