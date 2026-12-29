"""How many copies of a gene a run's losses hit, from every source that knows of one, and what
each row says of it (`sources.copies`, `sources.promote`). No genotype here is a person's."""

import json
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path
from typing import NamedTuple

import pytest
from fixtures.run_context import run_context

from genokeeper.cnv.screen import LargeEvent
from genokeeper.deletions.screen import CallClass, Deletion, Shown
from genokeeper.evidence.clinvar import BOTH_COPIES_NOTES, ONE_LOST_COPY_NOTES
from genokeeper.genelists import load_screen_genes, screen_overrides
from genokeeper.genotype.gvcf import Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.insertions import INSERTION_WORDING
from genokeeper.panel.build import Claim, ClaimSet
from genokeeper.phasing import Phase
from genokeeper.sources import Collected
from genokeeper.sources.cnv import GAIN_WORDING, LOSS_WORDING, CnvSource
from genokeeper.sources.deletions import DELETION_WORDING, DeletionSource, Wording
from genokeeper.sources.panel import WITHHELD, ClaimsSource
from genokeeper.sources.promote import (
    COMPOUND_HET_REASON,
    UNGRADED_BESIDE_NOTE,
    candidate_pairs,
    promote_compound_hets,
)
from genokeeper.store.db import Level, RowType

LOST, MISSENSE = "SO:0001587|nonsense", "SO:0001583|missense_variant"
TWO = "criteria_provided,_multiple_submitters,_no_conflicts"
SCORED = frozenset({"ABCB4", "DEPDC5", "HNRNPU"})
CGD = dict.fromkeys(("ALDH3A2", "DEPDC5", "DPYD", "HNRNPU", "IFT140"), "AR")


class Small(NamedTuple):
    dosage: str = "1"
    consequence: str = LOST
    clnsig: str = "Pathogenic"


class Event(NamedTuple):
    """A screen's call; `kind` as `Shown.kinds` has it, for a depth event."""

    gt: str = "0/1"
    wording: Wording = DELETION_WORDING
    graded: bool = True
    start: int = 5_000
    kind: str | None = None


LOSS = Event(wording=LOSS_WORDING, kind="loss")
GAIN = Event(wording=GAIN_WORDING, kind="whole")
TANDEM = Event(wording=GAIN_WORDING, kind="tandem")
INSERTION = Event(wording=INSERTION_WORDING)
UNGRADED = Event(graded=False)
CONFLICTING = "Conflicting_classifications_of_pathogenicity"


class Large(NamedTuple):
    """A megabase loss over the small variants, which names no gene; `held`: withheld."""

    held: bool = False


class Told(NamedTuple):
    kind: str
    topic: str
    reason: str


type Seen = Small | Event | Large


def _told(
    tmp_path: Path, gene: str, *seen: Seen, phase: Phase | None = None
) -> list[Told]:
    """What a woman's rows in `gene` say, one per thing `seen`, small variants first: each
    source's own rows, then the step across them, small pairs in `phase`."""
    ctx = replace(
        run_context(tmp_path, male=False), inheritance=CGD, haploinsufficient=SCORED
    )
    sure = Reliability(p_wrong=1e-5, level=Level.HIGH, flags=(), warnings=())
    graded = [
        (
            Claim(
                variation_id=n,
                gene=gene,
                clnsig=v.clnsig,
                clnrevstat=TWO,
                disease_ids=".",
                condition="not_provided",
                chrom="chr7",
                pos=n * 100,
                ref="A",
                alt="G",
                vid=f"GRCh38:chr7:{n * 100}:A:G",
                rsid=None,
                consequence=v.consequence,
            ),
            Called("x", v.dosage, RowType.PASS, 50, 30, (15, 15, 0), 0.5, ()),
            sure,
        )
        for n, v in enumerate((s for s in seen if isinstance(s, Small)), 1)
    ]
    claims = [claim for claim, _, _ in graded]
    collected = [ClaimsSource(ClaimSet(claims, len(claims), {}), graded).collect(ctx)]
    for event in seen:
        if isinstance(event, Event):
            collected.append(_screen(gene, event).collect(ctx))
        elif isinstance(event, Large):
            collected.append(_large(event).collect(ctx))
    given = (ctx.lists, ctx.inheritance, ctx.haploid)
    phases = dict.fromkeys(candidate_pairs(collected, *given), phase) if phase else {}
    out = promote_compound_hets(collected, *given, phases)
    return [
        Told(*(str(s[key]) for key in ("kind", "topic", "reason")))
        for s in _statements(out, gene)
    ]


def _statements(out: Sequence[Collected], gene: str) -> list[dict[str, object]]:
    return [r.statement for c in out for r in c.rows if r.statement["gene"] == gene]


def _screen(gene: str, event: Event) -> DeletionSource:
    band = CallClass("long", "both", False, False)
    end = event.start + 900
    d = Deletion("chr7", event.start, end, "N", event.gt, {}, 0.5)
    kinds = {gene: event.kind} if event.kind else {}
    return DeletionSource(
        shown=[Shown(d, band, {gene: (2, 3)}, None, kinds=kinds)],
        called=1,
        dropped={},
        not_run=None,
        p_wrong=lambda _: (0.05, 0.02, 0.1) if event.graded else None,
        haploinsufficient=SCORED,
        recall={},
        wording=event.wording,
        placement_overrides=screen_overrides(),
    )


def _large(event: Large) -> CnvSource:
    band = CallClass("loss_large", "both", False, False)
    d = Deletion("chr7", 0, 3_000_000, "N", "0/1", {}, None)
    return CnvSource(
        shown=[],
        large=[LargeEvent(d, band, ())],
        named=[],
        called=1,
        dropped={},
        not_run=None,
        p_wrong=lambda _: None,
        haploinsufficient=SCORED,
        triplosensitive=frozenset(),
        deletion_cautions=lambda _: [],
        cautions=lambda _: [],
        large_withheld={"loss_large": "not measured"} if event.held else {},
    )


def _copies(reason: str) -> str:
    """What a row of ABCB4 says of its copies."""
    if "it is not known whether one or both copies are hit; if one: " in reason:
        return "not known"
    one = ONE_LOST_COPY_NOTES["ABCB4"] in reason
    both = BOTH_COPIES_NOTES["ABCB4"] in reason
    assert one != both, reason
    return "one" if one else "both"


@pytest.mark.parametrize("gene", sorted(SCORED))
@pytest.mark.parametrize(
    "event", [Event(), Event("1/1"), UNGRADED, Event("1/1", graded=False)]
)
def test_beside_a_deletion_no_one_is_told_that_one_copy_is_lost(
    tmp_path: Path, gene: str, event: Event
) -> None:
    """ClinVar 4846553 in ABCB4 with a deletion of exons 2 and 3: the two may be on different
    copies, so what one lost copy means is said only beside what two do."""
    reason = _told(tmp_path, gene, Small(), event)[0].reason
    assert "it is not known whether one or both copies are hit; if one: " in reason
    assert "; if both: " in reason


# Everything that can stand beside one truncating copy, and the number then hit.
BESIDE: list[tuple[Seen | None, str]] = [
    (None, "one"),
    (Small(), "not known"),
    (Small(consequence=MISSENSE), "not known"),
    (Small("2"), "both"),
    (Small("unknown"), "not known"),
    (Small("0"), "one"),
    (Small(clnsig=CONFLICTING), "not known"),
    (Small("2", clnsig=CONFLICTING), "not known"),
    (Small("unknown", clnsig=CONFLICTING), "not known"),
    (Small(consequence=MISSENSE, clnsig=CONFLICTING), "one"),
    (Small(clnsig="Benign"), "one"),
    *[
        (e._replace(gt=gt, graded=graded), "not known")
        for e in (Event(), LOSS, INSERTION)
        for gt in ("0/1", "1/1")
        for graded in (True, False)
    ],
    *[
        (e._replace(gt=gt, graded=graded), "one")
        for e in (GAIN, TANDEM)
        for gt in ("0/1", "1/1")
        for graded in (True, False)
    ],
    (Large(), "not known"),
    (Large(held=True), "not known"),
]


@pytest.mark.parametrize(("beside", "copies"), BESIDE)
def test_the_copies_hit_by_each_source(
    tmp_path: Path, beside: Seen | None, copies: str
) -> None:
    seen: list[Seen] = [Small(), *([] if beside is None else [beside])]
    assert _copies(_told(tmp_path, "ABCB4", *seen)[0].reason) == copies


@pytest.mark.parametrize(
    ("phase", "beside", "copies"),
    [
        (Phase.IN_TRANS, None, "both"),
        (Phase.IN_CIS, None, "one"),
        # A pair in trans settles it; one in cis leaves the deletion's side open.
        (Phase.IN_TRANS, Event(), "both"),
        (Phase.IN_CIS, Event(), "not known"),
        (Phase.IN_CIS, GAIN, "one"),
    ],
)
def test_two_phased_variants_and_a_third_hit(
    tmp_path: Path, phase: Phase, beside: Seen | None, copies: str
) -> None:
    seen = [Small(), Small(), *([] if beside is None else [beside])]
    for told in _told(tmp_path, "ABCB4", *seen, phase=phase)[:2]:
        assert _copies(told.reason) == copies


@pytest.mark.parametrize(
    ("one", "other", "copies"),
    [
        # One event told by two screens, their edges not alike, and two events.
        (Event(), LOSS._replace(start=5_940), "one"),
        (Event(), Event(start=9_000), "not known"),
        (Event("1/1"), LOSS, "not known"),
    ],
)
def test_one_loss_two_screens_call_is_one_loss(
    tmp_path: Path, one: Event, other: Event, copies: str
) -> None:
    said = load_screen_genes()["LZTR1"]
    for told in _told(tmp_path, "LZTR1", one, other):
        assert ("if both: Noonan syndrome" in told.reason) == (copies != "one")
        assert (said.milder in told.reason) == (copies == "one")


def test_a_duplication_on_both_copies_is_not_told_as_one(tmp_path: Path) -> None:
    """It is no loss beside another, yet its own row speaks of copies."""
    (told,) = _told(tmp_path, "LZTR1", TANDEM._replace(gt="1/1"))
    assert "if both: Noonan syndrome" in told.reason


def test_a_withheld_deletion_keeps_what_it_would_say(tmp_path: Path) -> None:
    ctx = run_context(tmp_path, male=False)
    out = promote_compound_hets(
        [_screen("LZTR1", Event("1/1", graded=False)).collect(ctx)],
        *(ctx.lists, ctx.inheritance, ctx.haploid),
    )
    (statement,) = _statements(out, "LZTR1")
    (entry,) = json.loads(str(statement["claim"]))[WITHHELD]
    assert "if both: Noonan syndrome" in entry["significance"]
    assert "Noonan" not in str(statement["reason"])


@pytest.mark.parametrize("gene", ["CFTR", "ALDH3A2", "DPYD", "ABCB4", "IFT140"])
@pytest.mark.parametrize(
    ("event", "noun"),
    [
        (Event(), "a deletion"),
        (Event("1/1"), "a deletion"),
        (LOSS, "a copy-number loss"),
        (INSERTION, "an insertion"),
    ],
)
def test_a_loss_beside_a_small_variant_may_be_the_other_copy(
    tmp_path: Path, gene: str, event: Event, noun: str
) -> None:
    """BR-276: as two small variants of unknown phase are, both a finding, the small one a
    risk at its own level, so the default view shows the pair."""
    small, loss = _told(tmp_path, gene, Small(), event)
    assert small[:2] == ("finding", "risks")
    # What a DPYD loss says is of drugs, and stays there.
    assert loss[:2] == ("finding", "drugs" if gene == "DPYD" else "risks")
    for told in (small, loss):
        assert f"{noun} and a small variant in this gene; phase unknown" in told.reason
        assert "testing the parents or long reads can settle it" in told.reason
        assert COMPOUND_HET_REASON not in told.reason


@pytest.mark.parametrize("beside", [GAIN, TANDEM, UNGRADED, Large()])
def test_what_is_no_sure_loss_makes_no_pair(tmp_path: Path, beside: Seen) -> None:
    small = _told(tmp_path, "CFTR", Small(), beside)[0]
    assert small[:2] == ("finding", "carrier")
    noun = {UNGRADED: "a deletion", Large(): "a copy-number loss"}.get(beside)
    note = UNGRADED_BESIDE_NOTE.format(noun)
    assert (note in small.reason) == (noun is not None)


@pytest.mark.parametrize(
    ("other", "said"),
    [
        (Event(start=9_000), "two deletions in this gene"),
        (LOSS._replace(start=9_000), "a copy-number loss and a deletion in this gene"),
    ],
)
def test_two_losses_may_be_on_different_copies_too(
    tmp_path: Path, other: Event, said: str
) -> None:
    for told in _told(tmp_path, "CFTR", Event(), other):
        assert told[:2] == ("finding", "risks") and said in told.reason


def test_a_dominant_gene_makes_no_pair(tmp_path: Path) -> None:
    for told in _told(tmp_path, "BRCA1", Small(), Event()):
        assert "phase unknown" not in told.reason


def test_a_large_small_variant_and_its_deletion_are_one_event(tmp_path: Path) -> None:
    """DeepVariant and DELLY both call a deletion of 60 bases; ClinVar has it."""
    ctx = run_context(tmp_path, male=False)
    (row,) = [
        r
        for r in _screen("CFTR", Event()).collect(ctx).rows
        if r.statement["gene"] == "CFTR"
    ]
    vid = f"GRCh38:chr7:5010:{'A' * 61}:A"
    claim = json.dumps({"classification": "Pathogenic"})
    named = {"source": "clinvar", "vid": vid, "claim": claim, "topic": "carrier"}
    assert row.call is not None
    small = replace(
        row, statement={**row.statement, **named}, call={**row.call, "vid": vid}
    )
    collected = [Collected("x", [small, row], {}, 2, {})]
    given = (ctx.lists, ctx.inheritance, ctx.haploid)
    (out,) = promote_compound_hets(collected, *given)
    assert [r.statement["topic"] for r in out.rows] == ["carrier", "carrier"]
