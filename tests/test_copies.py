"""How many copies of a gene a run's losses hit, from every source that knows of one, and what
each row says of it (`sources.copies`, `sources.promote`). No genotype here is a person's."""

import json
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path
from typing import NamedTuple

import pytest
from fixtures.run_context import run_context

from genokeeper.deletions.screen import CallClass, Deletion, Shown
from genokeeper.evidence.clinvar import BOTH_COPIES_NOTES, ONE_LOST_COPY_NOTES
from genokeeper.genelists import DPYD_NOTE, load_screen_genes, screen_overrides
from genokeeper.genotype.gvcf import Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.insertions import INSERTION_WORDING
from genokeeper.panel.build import Claim, ClaimSet
from genokeeper.phasing import Phase
from genokeeper.sources import Collected
from genokeeper.sources.cnv import GAIN_WORDING, LOSS_WORDING
from genokeeper.sources.deletions import DELETION_WORDING, DeletionSource, Wording
from genokeeper.sources.panel import WITHHELD, ClaimsSource
from genokeeper.sources.promote import (
    CHANCE_UNKNOWN,
    LOSS_BESIDE_NOTE,
    SMALL_BESIDE_NOTE,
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
    end: int = 5_900
    kind: str | None = None


LOSS = Event(wording=LOSS_WORDING, kind="loss")
GAIN = Event(wording=GAIN_WORDING, kind="whole")
TANDEM = Event(wording=GAIN_WORDING, kind="tandem")
INSERTION = Event(wording=INSERTION_WORDING)
UNGRADED = Event(graded=False)
CONFLICTING = "Conflicting_classifications_of_pathogenicity"


class Told(NamedTuple):
    kind: str
    topic: str
    validity: str
    actionable: str
    reason: str


type Seen = Small | Event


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
    given = (ctx.lists, ctx.inheritance, ctx.haploid)
    phases = dict.fromkeys(candidate_pairs(collected, *given), phase) if phase else {}
    out = promote_compound_hets(collected, *given, phases)
    return [
        Told(*(str(s[key]) for key in Told._fields)) for s in _statements(out, gene)
    ]


def _statements(out: Sequence[Collected], gene: str) -> list[dict[str, object]]:
    return [r.statement for c in out for r in c.rows if r.statement["gene"] == gene]


def _screen(gene: str, event: Event) -> DeletionSource:
    band = CallClass("long", "both", False, False)
    d = Deletion("chr7", event.start, event.end, "N", event.gt, {}, 0.5)
    kinds = {gene: event.kind} if event.kind else {}
    return DeletionSource(
        shown=[Shown(d, band, {gene: (2, 3)}, None, kinds=kinds)],
        called=1,
        dropped={},
        not_run=None,
        p_wrong=lambda _: (0.998, 0.99, 1.0) if event.graded else None,
        haploinsufficient=SCORED,
        recall={},
        wording=event.wording,
        placement_overrides=screen_overrides(),
    )


def _copies(reason: str) -> str:
    """What a row of ABCB4 says of its copies."""
    if "it is not known whether one or both copies are hit; if one: " in reason:
        return "not known"
    one = ONE_LOST_COPY_NOTES["ABCB4"] in reason
    both = BOTH_COPIES_NOTES["ABCB4"] in reason
    assert one != both, reason
    return "one" if one else "both"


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
        # A doubtful loss is told in a sentence of its own, and moves nothing else.
        (e._replace(gt=gt, graded=graded), "one")
        for e in (Event(), LOSS, INSERTION, TANDEM)
        for gt in ("0/1", "1/1")
        for graded in (True, False)
    ],
    *[
        (GAIN._replace(gt=gt, graded=graded), "one")
        for gt in ("0/1", "1/1")
        for graded in (True, False)
    ],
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
        (Phase.IN_TRANS, Event(), "both"),
        (Phase.IN_CIS, Event(), "one"),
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
        (Event(), LOSS._replace(start=5_940, end=6_900), "one"),
        (Event(), Event(start=9_000, end=9_900), "not known"),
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


MLPA = "MLPA, a microarray, qPCR or long reads"
NOTES = [
    (Event(), "deletion", MLPA),
    (Event("1/1"), "deletion", MLPA),
    (UNGRADED, "deletion", MLPA),
    (LOSS, "copy-number loss", MLPA),
    (TANDEM, "tandem duplication", MLPA),
    (INSERTION, "insertion", "long reads or PCR across the insertion"),
]


@pytest.mark.parametrize(
    "gene", ["CFTR", "MUTYH", "HFE", "GJB2", "ALDH3A2", "DPYD", "ABCB4", "IFT140"]
)
@pytest.mark.parametrize(("loss", "noun", "confirm"), NOTES)
def test_a_loss_beside_a_small_variant_moves_neither_row(
    tmp_path: Path, gene: str, loss: Event, noun: str, confirm: str
) -> None:
    """BR-276: the loss is not confirmed, so each row stays what it is alone, and says what
    the other would mean if the loss is real."""
    small, lost = _told(tmp_path, gene, Small(), loss)
    assert small[:4] == _told(tmp_path, gene, Small())[0][:4]
    assert lost[:4] == _told(tmp_path, gene, loss)[0][:4]
    chance = "the measured chance that such a call is false is 99.8%"
    note = LOSS_BESIDE_NOTE.format(
        noun=noun, chance=chance if loss.graded else CHANCE_UNKNOWN, confirm=confirm
    )
    assert note in small.reason
    # A DPYD variant that truncates the gene has its own advice on the drugs (`evidence.dpyd`).
    assert DPYD_NOTE not in small.reason
    # Its own words stay, the calming ones too, whatever the loss.
    alone = _told(tmp_path, gene, Small())[0].reason
    assert small.reason.startswith("" if alone == "None" else alone)
    assert (SMALL_BESIDE_NOTE.format(noun=noun) in lost.reason) == loss.graded


@pytest.mark.parametrize(
    ("loss", "start", "end", "told"),
    [
        # The variant is at 100, on one copy: inside a loss it speaks against it.
        (Event(), 60, 1_000, True),  # within a breakpoint's error of the edge
        (Event(), -900, 140, True),
        (Event(), 40, 1_000, False),
        (Event()._replace(graded=False), -2_000, 2_000, False),
        (Event(), -2_000, 2_000, False),
        (LOSS, -2_000, 2_000, False),
        (LOSS, -500, 5_000, True),  # within a depth caller's bins of the edge
        (Event(), 200, 900, True),
        (Event(), 200, 2_000_000, False),  # a megabase: no gene's own event
        # Neither of these takes the place away.
        (INSERTION, 100, 101, True),
        (TANDEM, -2_000, 2_000, True),
    ],
)
def test_a_variant_on_one_copy_inside_a_deletion_speaks_against_it(
    tmp_path: Path, loss: Event, start: int, end: int, told: bool
) -> None:
    for gene in ("CFTR", "ABCB4"):
        placed = loss._replace(start=start, end=end)
        small, lost = _told(tmp_path, gene, Small(), placed)
        assert ("was called in this gene as well" in small.reason) == told
        assert ("a small variant was found" in lost.reason) == (told and loss.graded)
    assert _copies(small.reason) == "one"


@pytest.mark.parametrize("gt", ["0/1", "1/1"])
def test_what_makes_no_pair_says_nothing(tmp_path: Path, gt: str) -> None:
    alone = _told(tmp_path, "CFTR", Small())[0]
    assert _told(tmp_path, "CFTR", Small(), GAIN._replace(gt=gt))[0] == alone
    # Two losses the screens call, each mostly false, and a dominant gene.
    events = (Event(gt), Event(gt, start=9_000, end=9_900))
    assert _told(tmp_path, "CFTR", *events) == _told(tmp_path, "CFTR", Event(gt)) * 2
    for told in _told(tmp_path, "BRCA1", Small(), Event(gt)):
        assert "in this gene as well" not in told.reason


def test_two_variants_in_trans_need_no_loss(tmp_path: Path) -> None:
    pair = (Small(), Small())
    told = _told(tmp_path, "CFTR", *pair, Event(), phase=Phase.IN_TRANS)
    assert told[:2] == _told(tmp_path, "CFTR", *pair, phase=Phase.IN_TRANS)
    assert "in this gene as well" not in told[2].reason
    for one in _told(tmp_path, "CFTR", *pair, Event(), phase=Phase.IN_CIS)[:2]:
        assert one.topic == "carrier" and "in this gene as well" in one.reason


def test_every_row_of_a_gene_counts_a_tandem_duplication_alike(tmp_path: Path) -> None:
    for told in _told(tmp_path, "LZTR1", TANDEM, Event(start=9_000, end=9_900)):
        assert "if both: Noonan syndrome" in told.reason


@pytest.mark.parametrize("gene", sorted(SCORED))
def test_a_deletion_says_what_the_small_variant_does(tmp_path: Path, gene: str) -> None:
    (small,), (lost,) = (_told(tmp_path, gene, s) for s in (Small(), Event()))
    assert small.reason.partition("; ")[2] in lost.reason


def test_a_truncating_variant_in_ift140_is_the_risk_its_deletion_is(
    tmp_path: Path,
) -> None:
    """BR-275: ClinGen has one truncating copy as a cause of polycystic kidneys by itself."""
    (small,) = _told(tmp_path, "IFT140", Small())
    (lost,) = _told(tmp_path, "IFT140", Event())
    assert (small.kind, small.topic, small.actionable) == ("finding", "risks", "False")
    said = "one lost copy can cause polycystic kidney disease"
    assert small.reason[small.reason.index(said) :] in lost.reason
    assert "the kidneys usually keep working" in small.reason
    # A variant that may leave the copy working is no finding, and says what that leaves open.
    (missense,) = _told(tmp_path, "IFT140", Small(consequence=MISSENSE))
    assert missense.kind == "non_finding"
    assert "this result does not rule that disease out" in missense.reason
    (both,) = _told(tmp_path, "IFT140", Small("2"))
    assert both.topic == "risks" and "lost copy" not in both.reason
    for told in _told(tmp_path, "IFT140", Small(), Small(), phase=Phase.IN_TRANS):
        assert "kidneys usually" not in told.reason
        assert load_screen_genes()["IFT140"].two_copies in told.reason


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
