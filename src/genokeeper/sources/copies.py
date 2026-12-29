"""How many copies of a gene the run's losses hit: the one place that answers it.

A gene's hits (`gene_hits`) are its ClinVar and predicted small variants, and the deletions,
depth losses and insertions the structural screens call in it. A gain is none. Each is `sure`
or not: a truncating variant with conflicting reports, an unknown genotype and a call its
table withholds are not. `copies_hit` says one, two or not known (None). The screens measure
no zygosity, so a loss they call on both copies is "not known", as is any loss beside one, whose phase
no read shows. The copies of genes with a near copy (SMN1, STRC, GBA1) are not read here.
"""

import json
from collections.abc import Callable, Iterator, Mapping, Sequence
from dataclasses import dataclass

from genokeeper.annotate.vep import locus
from genokeeper.evidence.clinvar import parse_clnsig
from genokeeper.evidence.predicted import FAILED_GATE
from genokeeper.insertions import INSERTION_WORDING
from genokeeper.phasing import Pair, Phase
from genokeeper.sources import Collected, Fields, Row
from genokeeper.sources.cnv import CNV_TOOL, GAIN_WORDING, LOSS_WORDING
from genokeeper.sources.deletions import DELETION_WORDING, DELETIONS_TOOL
from genokeeper.sources.panel import WITHHELD
from genokeeper.sources.predicted import PREDICTED_TOOL
from genokeeper.store.db import Kind

SMALL = "small variant"
_SMALL_TOOLS = frozenset({"clinvar", PREDICTED_TOOL})
_SCREENS = frozenset({DELETIONS_TOOL, CNV_TOOL, INSERTION_WORDING.tool})
# Claim type -> what a reason calls it.
_LOSSES = {
    **{
        w.claim_type: w.noun
        for w in (DELETION_WORDING, LOSS_WORDING, GAIN_WORDING, INSERTION_WORDING)
    },
    "named_copy_number": DELETION_WORDING.noun,
}
# From this length on, a small variant and a screen's call within as many bases of each other
# are one event told twice: the screens start here, and their breakpoints are not exact.
_SAME_EVENT = 50


@dataclass(frozen=True)
class Hit:
    """A loss in a gene: the row it is `at` (source, row), its `noun`, its `key` (a small
    variant's vid, else its span), its GRCh38 span, the `copies` it hits (None: not known),
    whether it is `sure`, and whether it `counts` beside another: a gain and a conflicting
    variant that does not truncate are read for their own row alone."""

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
    is read on the call the store keeps at its vid, the first one written. An event that names
    no gene (`cnv:large`) is an unsure hit of each gene with another hit in its span."""
    calls: dict[object, Fields] = {}
    for c in collected:
        for row in c.rows:
            if row.call is not None:
                calls.setdefault(row.call["vid"], row.call)
    found: dict[str, list[Hit]] = {}
    unnamed: list[Hit] = []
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
                if haploid(hit.chrom, hit.start):
                    continue
                if gene:
                    found.setdefault(gene, []).append(hit)
                else:
                    unnamed.append(hit)
    for hits in found.values():
        hits += [
            event
            for event in unnamed
            if any(
                h.chrom == event.chrom and event.start <= h.start <= event.end
                for h in hits
            )
        ]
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
        if cls not in ("pathogenic", "conflicting"):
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
) -> Iterator[tuple[str | None, Hit]]:
    s = row.statement
    claim = json.loads(str(s.get("claim")))
    noun = _LOSSES.get(claim.get("type"))
    if noun is not None:
        call = calls.get(s.get("vid"), {})
        copies = 1 if call.get("dosage") == "1" else None
        sure = s.get("kind") != Kind.UNASSESSED
        for gene in claim.get("genes_hit") or [s.get("gene")]:
            counts = noun != GAIN_WORDING.noun
            yield str(gene), _event(at, noun, claim, copies, sure, counts)
    for event in [claim, *(e["value"] for e in claim.get(WITHHELD, []))]:
        if event.get("direction") == "DEL":
            yield None, _event(at, LOSS_WORDING.noun, event, None, False)


def _event(
    at: tuple[int, int],
    noun: str,
    event: Mapping[str, object],
    copies: int | None,
    sure: bool,
    counts: bool = True,
) -> Hit:
    chrom, start, end = str(event["chrom"]), event["start"], event["end"]
    assert isinstance(start, int) and isinstance(end, int)
    key = f"{chrom}:{start}-{end}"
    return Hit(at, noun, key, chrom, start, end, copies, sure, counts)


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


def others(hit: Hit, hits: Sequence[Hit]) -> list[Hit]:
    """The `hits` that are another event than `hit`."""
    return [h for h in hits if not _one_event(hit, h)]


def pair(a: Hit, b: Hit) -> Pair:
    """Two small variants as `phasing` names them."""
    x, y = sorted((locus(a.key), locus(b.key)))
    return x, y


def phase(a: Hit, b: Hit, phases: Mapping[Pair, Phase]) -> Phase:
    """Whether two events share a copy; no read shows it for a screen's call."""
    if SMALL != a.noun or SMALL != b.noun:
        return Phase.UNPHASED
    return phases.get(pair(a, b), Phase.UNPHASED)


def copies_hit(hits: Sequence[Hit], phases: Mapping[Pair, Phase]) -> int | None:
    """How many copies of their gene `hits` leave damaged: two with a sure one on both or a
    sure pair in trans; one where some hit is on one copy and every other is in cis with it;
    None where that is not known."""
    sure = [h for h in hits if h.sure]
    if any(h.copies == 2 for h in sure) or any(
        phase(a, b, phases) is Phase.IN_TRANS for a in sure for b in others(a, sure)
    ):
        return 2
    if any(h.copies is None for h in hits):
        return None
    alone = any(
        h.copies == 1
        and all(phase(h, o, phases) is Phase.IN_CIS for o in others(h, hits))
        for h in hits
    )
    return 1 if alone else None
