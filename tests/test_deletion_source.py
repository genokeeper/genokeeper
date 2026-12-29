"""Deletions as a source (`sources.deletions`): screened deletions built by hand become
statements, variants and calls, with the screen's own statement and a balanced account."""

import json
from collections.abc import Callable, Mapping, Sequence
from dataclasses import replace
from pathlib import Path

import pytest
from fixtures.run_context import run_context

from genokeeper.deletions.exons import load_exons
from genokeeper.deletions.screen import (
    NO_EXON,
    SHORT,
    CallClass,
    Deletion,
    PopulationSv,
    Shown,
)
from genokeeper.evidence.clinvar import X_LINKED_NOTE
from genokeeper.evidence.predicted import (
    BOTH_COPIES,
    NOT_HAPLOINSUFFICIENT,
    ONE_RECESSIVE_COPY,
)
from genokeeper.genelists import load_screen_genes
from genokeeper.sources import Collected, RunContext
from genokeeper.sources.deletions import (
    CONFIRM_BY,
    CONSEQUENCE_WARNING,
    DELETION_WORDING,
    DELETIONS_TOOL,
    DEPTH_UNREAD,
    FLANK_ONLY,
    LIKELY_REASON,
    NONE_FOR_BOTH,
    POSSIBLE_REASON,
    SOURCE_LEVEL,
    ZYGOSITY_WARNING,
    DeletionSource,
    Wording,
)
from genokeeper.sources.panel import WITHHELD
from genokeeper.sources.promote import COPIES_UNKNOWN_NOTE, promote_compound_hets
from genokeeper.store.db import Kind, Topic

LONG_BOTH = CallClass("long", "both+depth", False, False)
SHORT_DYSGU = CallClass("short", "dysgu", True, False)
CALLERS = {"dysgu": "1234 QUAL 45.0", "delly": "DEL00012 QUAL 300"}
# ClinGen rates both haploinsufficient (dosage score 3); PCSK9 and MUTYH it does not.
HAPLOINSUFFICIENT = frozenset({"BRCA1", "PALB2"})
# A deletion table's recall per band (`DeletionTable.recall`).
RECALL = {
    "long": {"pcr": (85, 197), "pcrfree": (85, 197)},
    "short": {"pcr": (1191, 7260), "pcrfree": (1325, 7260)},
}
type Rate = tuple[float, float, float] | None


def _shown(
    gene: str = "BRCA1",
    *,
    chrom: str = "chr17",
    pos: int = 43044000,
    end: int = 43046000,
    gt: str = "0/1",
    call_class: CallClass = LONG_BOTH,
    exons: Mapping[str, tuple[int, ...]] | None = None,
    population: PopulationSv | None = None,
) -> Shown:
    d = Deletion(chrom, pos, end, "A", gt, CALLERS, 0.4)
    return Shown(d, call_class, exons or {gene: (2, 3)}, population)


def _rate(value: float | None) -> Callable[[CallClass], Rate]:
    return lambda c: None if value is None else (value, value / 2, value * 2)


RATE_005 = _rate(0.05)


def _collect(
    tmp_path: Path,
    shown: Sequence[Shown],
    *,
    dropped: Mapping[str, int] | None = None,
    not_run: str | None = None,
    p_wrong: Callable[[CallClass], Rate] = RATE_005,
    haploinsufficient: frozenset[str] = HAPLOINSUFFICIENT,
    recall: Mapping[str, Mapping[str, tuple[int, int]]] = RECALL,
    inheritance: Mapping[str, str] | None = None,
    male: bool = True,
) -> Collected:
    dropped = dropped or {}
    called = len(shown) + sum(dropped.values())
    source = DeletionSource(
        shown, called, dropped, not_run, p_wrong, haploinsufficient, recall
    )
    ctx = replace(run_context(tmp_path, male=male), inheritance=dict(inheritance or {}))
    # What a loss means by the copies hit is said in the step across the sources.
    (out,) = promote_compound_hets(
        [source.collect(ctx)], ctx.lists, ctx.inheritance, ctx.haploid
    )
    return out


def _gene_rows(collected: Collected) -> list[dict[str, object]]:
    return [
        r.statement
        for r in collected.rows
        if r.statement["statement_id"] != "deletions:screen"
    ]


def test_finding_wording_and_not_actionable(tmp_path: Path) -> None:
    collected = _collect(tmp_path, [_shown()])
    (statement,) = _gene_rows(collected)
    assert statement["statement_id"] == "deletions:BRCA1:chr17:43044000-43046000"
    assert statement["vid"] == "GRCh38:chr17:43044000:A:<DEL>"
    assert statement["kind"] == str(Kind.FINDING)
    assert statement["validity"] == "limited"
    assert statement["topic"] == "risks"
    assert statement["actionable"] is False
    assert statement["source_level"] == SOURCE_LEVEL
    assert statement["source_version"] == "DELLY 2.7.0; Dysgu 1.10.0; Truvari 5.5.0"
    reason = str(statement["reason"])
    assert reason == (
        f"{LIKELY_REASON}; predicted, not classified; discuss with a geneticist"
    )
    assert LIKELY_REASON == (
        "likely present, needs confirmation by MLPA, a microarray, qPCR or long reads"
    )
    # "Likely" below `likely_below` (0.1): a chance of being true above 0.9.
    for rate in (0.1, 0.3, 0.6):
        (possible,) = _gene_rows(_collect(tmp_path, [_shown()], p_wrong=_rate(rate)))
        assert str(possible["reason"]).startswith(POSSIBLE_REASON)


def test_carrier_gene_topic_carrier(tmp_path: Path) -> None:
    shown = _shown("CFTR", chrom="chr7", pos=117530000, end=117531000)
    (statement,) = _gene_rows(_collect(tmp_path, [shown]))
    assert statement["kind"] == str(Kind.FINDING)
    assert statement["topic"] == "carrier"


def test_het_in_recessive_gene_outside_carrier_lists_non_finding(
    tmp_path: Path,
) -> None:
    """GENEZ is recessive (CGD), on no list and not haploinsufficient: one copy is a
    non-finding and both copies go under research (1e's gene gate, `lof_gene_gate`).
    MUTYH, recessive in ACMG SF and a carrier Tier 4 gene, is carrier status for one."""
    ar = {"GENEZ": "AR"}
    het = _shown("GENEZ", chrom="chr1", pos=45330000, end=45332000)
    (statement,) = _gene_rows(_collect(tmp_path, [het], inheritance=ar))
    assert statement["kind"] == str(Kind.NON_FINDING)
    assert ONE_RECESSIVE_COPY in str(statement["reason"])
    mutyh = _shown("MUTYH", chrom="chr1", pos=45330000, end=45332000)
    (statement,) = _gene_rows(_collect(tmp_path, [mutyh]))
    assert (statement["kind"], statement["topic"]) == (str(Kind.FINDING), "carrier")
    hom = _shown("GENEZ", chrom="chr1", pos=45330000, end=45332000, gt="1/1")
    collected = _collect(tmp_path, [hom], inheritance=ar)
    (statement,) = _gene_rows(collected)
    assert statement["kind"] == str(Kind.FINDING)
    assert statement["topic"] == "research"
    assert statement["validity"] == "limited"
    assert BOTH_COPIES in str(statement["reason"])
    call = collected.rows[1].call
    assert call is not None
    assert (call["gt"], call["dosage"]) == ("1/1", "2")


def test_not_haploinsufficient_non_finding(tmp_path: Path) -> None:
    """A deletion in an ACMG SF gene neither haploinsufficient nor Tier 3 (PCSK9, whose
    risk is a gain of function) is a non-finding that says why, at either dosage."""
    for gt in ("0/1", "1/1"):
        shown = _shown("PCSK9", chrom="chr1", pos=55039000, end=55041000, gt=gt)
        (statement,) = _gene_rows(_collect(tmp_path, [shown]))
        assert statement["kind"] == str(Kind.NON_FINDING)
        assert statement["topic"] is None
        assert statement["reason"] == (
            f"{LIKELY_REASON}; {NOT_HAPLOINSUFFICIENT}; predicted, not classified;"
            " discuss with a geneticist"
        )


def test_gene_gate_reads_haploinsufficient(tmp_path: Path) -> None:
    """BRCA1 is placed under risks only as a haploinsufficient gene; CFTR, in Tier 3, is
    placed whatever ClinGen rates."""
    (brca1,) = _gene_rows(_collect(tmp_path, [_shown()], haploinsufficient=frozenset()))
    assert (brca1["kind"], brca1["topic"]) == (str(Kind.NON_FINDING), None)
    assert NOT_HAPLOINSUFFICIENT in str(brca1["reason"])
    cftr = _shown("CFTR", chrom="chr7", pos=117530000, end=117531000)
    (statement,) = _gene_rows(_collect(tmp_path, [cftr], haploinsufficient=frozenset()))
    assert (statement["kind"], statement["topic"]) == (str(Kind.FINDING), "carrier")


def test_two_genes_one_call_row(tmp_path: Path) -> None:
    shown = _shown(exons={"BRCA1": (1,), "PALB2": (4,)})
    collected = _collect(tmp_path, [shown])
    genes = [r for r in collected.rows if r.statement["vid"] is not None]
    assert [r.statement["gene"] for r in genes] == ["BRCA1", "PALB2"]
    with_rows = [r for r in genes if r.variant is not None and r.call is not None]
    assert len(with_rows) == 1
    assert [r for r in genes if r.variant is None and r.call is None] == genes[1:]


def test_claim_lists_exons(tmp_path: Path) -> None:
    gnomad = PopulationSv(
        "gnomAD-SV_v3_DEL_chr17_9", "chr17", 43043900, 43046100, 0.001
    )
    shown = _shown(pos=43040000, end=43130000, exons={"BRCA1": tuple(range(1, 24))})
    shown = Shown(shown.deletion, shown.call_class, shown.exons, gnomad)
    (statement,) = _gene_rows(_collect(tmp_path, [shown]))
    claim = json.loads(str(statement["claim"]))
    assert claim["type"] == "deletion"
    assert claim["exons"] == list(range(1, 24))
    assert (claim["gene"], claim["chrom"]) == ("BRCA1", "chr17")
    assert (claim["start"], claim["end"], claim["length"]) == (
        43040001,
        43130000,
        90000,
    )
    assert claim["callers"] == CALLERS
    assert claim["depth_ratio"] == 0.4
    assert claim["class"] == {
        "band": "long",
        "evidence": "both+depth",
        "repeat": False,
        "masked": False,
    }
    assert claim["gnomad_sv"] == {"id": "gnomAD-SV_v3_DEL_chr17_9", "af": 0.001}
    assert claim["false_call_rate"] == [0.05, 0.025, 0.1]


@pytest.mark.parametrize(
    ("rate", "level"),
    [(0.05, "low"), (0.005, "medium"), (0.0005, "high")],
)
def test_level_from_p_wrong(tmp_path: Path, rate: float | None, level: str) -> None:
    collected = _collect(tmp_path, [_shown()], p_wrong=_rate(rate))
    call = collected.rows[1].call
    assert call is not None
    assert call["level"] == level
    assert call["row_type"] == "PASS"
    assert call["p_wrong"] == rate


def test_unmeasured_band_withheld(tmp_path: Path) -> None:
    """A class whose band the table did not measure (no call there: `p_wrong` None) is
    withheld: unassessed, naming the band, with no vid, variant or call."""
    collected = _collect(tmp_path, [_shown()], p_wrong=_rate(None))
    (statement,) = _gene_rows(collected)
    assert (statement["kind"], statement["vid"]) == (str(Kind.UNASSESSED), None)
    assert statement["reason"] == "not calibrated: no long calls measured"
    assert [(r.variant, r.call) for r in collected.rows] == [(None, None)] * 2


@pytest.mark.parametrize(
    ("end", "ratio", "withheld"),
    [
        (43044000 + 10**6, 1.0, True),  # a megabase the depth does not see
        (43044000 + 10**6, 0.5, False),  # one whose depth halves
        (43044000 + 10**6 - 1, 1.0, False),  # under a megabase depth does not decide
        (
            43044000 + 10**6,
            None,
            False,
        ),  # nothing to compare it with: shown, and says so
        (43044000 + 10**6 - 1, None, False),
    ],
)
def test_a_megabase_the_depth_does_not_see_is_withheld(
    tmp_path: Path, end: int, ratio: float | None, withheld: bool
) -> None:
    """A deletion of a megabase or more halves the read depth along it: one whose
    depth ratio does not drop is withheld, its value kept, whatever its class's rate."""
    shown = _shown(end=end, call_class=CallClass("long", "delly", False, False))
    shown = replace(shown, deletion=replace(shown.deletion, depth_ratio=ratio))
    (statement,) = _gene_rows(_collect(tmp_path, [shown]))
    assert (statement["kind"] == str(Kind.UNASSESSED)) == withheld
    assert str(statement["reason"]).startswith("not graded: ") == withheld
    unread = end == 43044000 + 10**6 and ratio is None
    assert (DEPTH_UNREAD in str(statement["reason"])) == unread
    if withheld:
        (entry,) = json.loads(str(statement["claim"]))[WITHHELD]
        assert entry["value"]["depth_ratio"] == ratio


@pytest.mark.parametrize(
    ("one_lost", "left"), [(0.5, "about 0.50"), (2 / 3, "about 0.67"), (0.0, "none")]
)
def test_a_withheld_megabase_says_what_was_measured(
    tmp_path: Path, one_lost: float, left: str
) -> None:
    """One of three copies lost leaves two thirds, not half, and the depth did drop."""
    shown = _shown(end=43044000 + 10**6)
    d = replace(shown.deletion, depth_ratio=0.712, one_lost=one_lost)
    (statement,) = _gene_rows(_collect(tmp_path, [replace(shown, deletion=d)]))
    reason = str(statement["reason"])
    assert "the read depth along it is 0.71 of that beside it" in reason
    assert f"one lost in every cell would leave {left}, and" in reason
    assert reason.endswith("shown only below 0.7")


@pytest.mark.parametrize("ratio", [0.5, None])
def test_a_long_call_only_dysgu_made_says_whether_its_depth_was_read(
    tmp_path: Path, ratio: float | None
) -> None:
    """BR-253: its depth is read from the alignment, so "not measured" would be wrong."""
    shown = _shown(
        end=43044000 + 10**6, call_class=CallClass("long", "dysgu", False, False)
    )
    shown = replace(shown, deletion=replace(shown.deletion, depth_ratio=ratio))
    (call,) = [r.call for r in _collect(tmp_path, [shown]).rows if r.call is not None]
    unread = "read depth not measured" in str(call["warnings"])
    assert unread == (ratio is None)


def test_a_withheld_megabase_is_one_statement_naming_its_genes(tmp_path: Path) -> None:
    """The depth speaks of the event, not of a gene: one unassessed statement names every
    gene it hits, under risks where it would be a risk in one of them, else under its first
    gene's topic, else (the gene gate stops it in each) under research. A megabase the
    depth supports keeps a statement per gene, as what it means differs by gene."""
    genes = {"BRCA1": (2, 3), "PALB2": (1,), "PCSK9": (4,)}
    end = 43044000 + 10**6
    shown = _shown(end=end, exons=genes)
    seen = replace(shown, deletion=replace(shown.deletion, depth_ratio=1.0))
    collected = _collect(tmp_path, [seen])
    (statement,) = _gene_rows(collected)
    assert statement["statement_id"] == f"deletions:large:chr17:43044000-{end}"
    assert (statement["gene"], statement["vid"]) == (None, None)
    assert (statement["kind"], statement["topic"]) == (str(Kind.UNASSESSED), "risks")
    assert str(statement["reason"]).startswith("not graded: ")
    claim = json.loads(str(statement["claim"]))
    assert claim["genes_hit"] == {g: list(n) for g, n in genes.items()}
    (entry,) = claim[WITHHELD]
    assert entry["value"]["genes_hit"] == claim["genes_hit"]
    assert entry["would_be"] == str(Kind.FINDING)
    assert [(r.variant, r.call) for r in collected.rows] == [(None, None)] * 2

    stopped = replace(seen, exons={"PCSK9": (4,)})
    (statement,) = _gene_rows(_collect(tmp_path, [stopped]))
    assert (statement["kind"], statement["topic"]) == (
        str(Kind.UNASSESSED),
        str(Topic.RESEARCH),
    )
    assert len(_gene_rows(_collect(tmp_path, [shown]))) == len(genes)


def test_class_sets_rate_and_warnings(tmp_path: Path) -> None:
    """Review Focus 6: a Dysgu-only 120 bp deletion with an end in a tandem repeat, over a
    CFTR exon, beside a deletion of another class."""
    rates = {LONG_BOTH: (0.1, 0.05, 0.2), SHORT_DYSGU: (0.7, 0.6, 0.8)}
    d = Deletion("chr7", 117530000, 117530120, "A", "0/1", {"dysgu": "7 QUAL 9"}, None)
    cftr = Shown(d, SHORT_DYSGU, {"CFTR": (4,)}, None)
    collected = _collect(tmp_path, [_shown(), cftr], p_wrong=rates.get)
    calls = [r.call for r in collected.rows if r.call is not None]
    assert [(c["p_wrong"], c["p_wrong_lo"], c["p_wrong_hi"]) for c in calls] == [
        rates[LONG_BOTH],
        rates[SHORT_DYSGU],
    ]
    assert calls[0]["warnings"] == [CONSEQUENCE_WARNING]
    assert calls[1]["warnings"] == [
        "found by one caller (Dysgu)",
        "read depth not measured",
        "an end in a tandem repeat: may be a repeat-length change",
        CONSEQUENCE_WARNING,
    ]
    assert str(_gene_rows(collected)[1]["reason"]).startswith(POSSIBLE_REASON)


def test_cautions_join_the_class_warnings(tmp_path: Path) -> None:
    """What the table says of the call itself (`cautions`: a class it never saw, a target
    outside its benchmark) follows the class's warnings."""
    source = DeletionSource(
        [_shown()], 1, {}, None, RATE_005, HAPLOINSUFFICIENT, RECALL,
        cautions=lambda shown: [f"caution {shown.call_class.band}"],
    )  # fmt: skip
    collected = source.collect(run_context(tmp_path))
    (call,) = [r.call for r in collected.rows if r.call is not None]
    assert call["warnings"] == ["caution long", CONSEQUENCE_WARNING]


def test_flank_only_gene_reason_says_so(tmp_path: Path) -> None:
    """A deletion that touches one gene's exon and only another's flank says so in the
    second gene's reason alone; its placement stays the gate's."""
    shown = replace(
        _shown(exons={"BRCA1": (2,), "PALB2": (1,)}), flank=frozenset({"PALB2"})
    )
    rows = {
        r["gene"]: str(r["reason"]) for r in _gene_rows(_collect(tmp_path, [shown]))
    }
    assert FLANK_ONLY in rows["PALB2"]
    assert FLANK_ONLY not in rows["BRCA1"]


def test_claim_names_plus_clinical_exons_apart(tmp_path: Path) -> None:
    """An exon only the Plus Clinical transcript has goes in `plus_clinical_exons`, never
    in `exons`, which are Select's numbers."""
    shown = replace(
        _shown("DYNC2H1", exons={"DYNC2H1": (64,)}),
        plus_clinical={"DYNC2H1": (64,)},
    )
    (row,) = _gene_rows(_collect(tmp_path, [shown]))
    claim = json.loads(str(row["claim"]))
    assert (claim["exons"], claim["plus_clinical_exons"]) == ([64], [64])
    (plain,) = _gene_rows(_collect(tmp_path, [_shown()]))
    assert json.loads(str(plain["claim"]))["plus_clinical_exons"] == []


def test_zygosity_and_consequence_warnings(tmp_path: Path) -> None:
    """A deletion called on both copies warns that zygosity is not calibrated; every one
    warns that its consequence is not assessed, last."""
    for gt, expected in (
        ("1/1", [ZYGOSITY_WARNING, CONSEQUENCE_WARNING]),
        ("0/1", [CONSEQUENCE_WARNING]),
    ):
        collected = _collect(tmp_path, [_shown(gt=gt)])
        (call,) = [r.call for r in collected.rows if r.call is not None]
        assert call["warnings"] == expected
    assert CONSEQUENCE_WARNING == (
        "its consequence (whole or partial exon, in frame, last exon, decay escape) is"
        " not assessed"
    )


def test_not_run_unassessed(tmp_path: Path) -> None:
    collected = _collect(tmp_path, [], not_run="no deletion table")
    (row,) = collected.rows
    s = row.statement
    assert s["statement_id"] == "deletions:screen"
    assert (s["kind"], s["validity"], s["topic"]) == ("unassessed", "strong", "carrier")
    assert s["gene"] is None
    assert s["reason"] == "no deletion table"
    assert s["source"] == DELETIONS_TOOL
    assert s["source_level"] == SOURCE_LEVEL
    assert s["source_version"] == "DELLY 2.7.0; Dysgu 1.10.0; Truvari 5.5.0"
    assert (collected.input_rows, collected.dropped) == (1, {})


def test_screened_none_shown_non_finding(tmp_path: Path) -> None:
    collected = _collect(tmp_path, [], dropped={SHORT: 2, NO_EXON: 1})
    (row,) = collected.rows
    assert row.statement["kind"] == str(Kind.NON_FINDING)
    assert row.statement["validity"] == "limited"
    assert row.statement["reason"] == (
        "screened: 3 deletions called, 0 shown; a miss is possible: on HG002's libraries"
        " the screen found 85 of 197 (pcr), 85 of 197 (pcrfree) rare long and 1191 of"
        " 7260 (pcr), 1325 of 7260 (pcrfree) rare short truth deletions"
    )
    (unrecorded,) = _collect(tmp_path, [], recall={}).rows
    assert str(unrecorded.statement["reason"]).endswith(
        "a miss is possible: the screen's recall on HG002 is not recorded"
    )
    assert collected.input_rows == 4
    assert collected.dropped == {SHORT: 2, NO_EXON: 1}


def test_accounting_balanced(tmp_path: Path) -> None:
    two = _shown(exons={"BRCA1": (1,), "PALB2": (4,)})
    one = _shown("CFTR", chrom="chr7", pos=117530000, end=117531000)
    collected = _collect(tmp_path, [two, one], dropped={SHORT: 1, NO_EXON: 2})
    assert len(collected.rows) == 4
    assert collected.input_rows == 7
    assert collected.rows[0].statement["reason"] == (
        "screened: 5 deletions called, 2 shown; a miss is possible: on HG002's libraries"
        " the screen found 85 of 197 (pcr), 85 of 197 (pcrfree) rare long and 1191 of"
        " 7260 (pcr), 1325 of 7260 (pcrfree) rare short truth deletions"
    )


# --- the wording and placement hooks (slice 3d) ---------------------------------------------


def _source(
    shown: Sequence[Shown], *, not_run: str | None = None, **options: object
) -> DeletionSource:
    return DeletionSource(
        shown, 3, {SHORT: 2}, not_run, RATE_005, HAPLOINSUFFICIENT,
        {"long": {"pcr": (85, 197)}}, **options,  # pyright: ignore[reportArgumentType]
    )  # fmt: skip


def test_deletion_wording_unchanged(tmp_path: Path) -> None:
    """3b's statements byte for byte under the defaults (taken from 94da76e's code)."""
    source = _source([_shown(exons={"BRCA1": (2, 3)})])
    assert source.wording is DELETION_WORDING
    collected = source.collect(run_context(tmp_path))
    assert (collected.tool, collected.input_rows) == ("deletions", 4)
    screen_row, gene_row = (r.statement for r in collected.rows)
    common = {
        "source": "deletions",
        "source_level": "DELLY 2.7.0 and Dysgu 1.10.0, matched by Truvari 5.5.0",
        "source_version": "DELLY 2.7.0; Dysgu 1.10.0; Truvari 5.5.0",
    }
    assert {k: screen_row[k] for k in (*common, "statement_id", "reason", "claim")} == {
        **common,
        "statement_id": "deletions:screen",
        "reason": "screened: 3 deletions called, 1 shown; a miss is possible: on HG002's"
        " libraries the screen found 85 of 197 (pcr) rare long truth deletions",
        "claim": '{"schema": "genomelab.claim/1", "type": "deletion_screen", "called": 3,'
        ' "shown": 1}',
    }
    assert {
        k: gene_row[k]
        for k in (*common, "statement_id", "reason", "claim", "vid", "source_id")
    } == {
        **common,
        "statement_id": "deletions:BRCA1:chr17:43044000-43046000",
        "reason": "likely present, needs confirmation by MLPA, a microarray, qPCR or long"
        " reads; predicted, not classified; discuss with a geneticist",
        "claim": '{"schema": "genomelab.claim/1", "type": "deletion", "gene": "BRCA1",'
        ' "chrom": "chr17", "start": 43044001, "end": 43046000, "length": 2000, "exons":'
        ' [2, 3], "plus_clinical_exons": [], "callers": {"dysgu": "1234 QUAL 45.0",'
        ' "delly": "DEL00012 QUAL 300"},'
        ' "depth_ratio": 0.4, "class": {"band": "long", "evidence": "both+depth",'
        ' "repeat": false, "masked": false}, "gnomad_sv": null, "false_call_rate":'
        " [0.05, 0.025, 0.1]}",
        "vid": "GRCh38:chr17:43044000:A:<DEL>",
        "source_id": "chr17:43044000-43046000",
    }
    call = collected.rows[1].call
    assert call is not None
    assert call["warnings"] == [CONSEQUENCE_WARNING]


CNV_LOSS = Wording(
    tool="cnv",
    noun="copy-number loss",
    claim_type="copy_number_loss",
    confirm_by=CONFIRM_BY,
    alt="<DEL>",
    source_level="DELLY 2.7.0 cnv and CNVpytor 1.3.2",
    source_version="DELLY 2.7.0; CNVpytor 1.3.2",
    callers=("dellycnv", "cnvpytor"),
)


def test_wording_sets_source_and_type(tmp_path: Path) -> None:
    """No row of another wording says `deletions` (C24); `screen_row=False` drops the
    `*:screen` row; a `place` given decides the kind, topic and placement line."""
    depth = CallClass("loss_1-5kb", "dellycnv", False, False)
    d = Deletion(
        "chr17", 43044000, 43046000, "N", "0/1", {"dellycnv": "CNV1 CN 1"}, None
    )
    shown = Shown(d, depth, {"BRCA1": (2, 3)}, None, kinds={"BRCA1": "loss"})
    collected = _source([shown], wording=CNV_LOSS).collect(run_context(tmp_path))
    assert collected.tool == "cnv"
    statements = [r.statement for r in collected.rows]
    assert [s["statement_id"] for s in statements] == [
        "cnv:screen",
        "cnv:BRCA1:chr17:43044000-43046000",
    ]
    assert {s["source"] for s in statements} == {"cnv"}
    assert {s["source_level"] for s in statements} == {CNV_LOSS.source_level}
    assert {s["source_version"] for s in statements} == {CNV_LOSS.source_version}
    claims = [json.loads(str(s["claim"])) for s in statements]
    assert [c["type"] for c in claims] == [
        "copy_number_loss_screen",
        "copy_number_loss",
    ]
    assert str(statements[0]["reason"]).startswith(
        "screened: 3 copy-number losses called, 1 shown;"
    )
    assert str(statements[0]["reason"]).endswith("rare long truth copy-number losses")
    assert statements[1]["vid"] == "GRCh38:chr17:43044000:N:<DEL>"
    assert str(statements[1]["reason"]).startswith(f"likely present, {CONFIRM_BY}")
    (possible,) = _gene_rows(
        DeletionSource(
            [shown],
            1,
            {},
            None,
            _rate(0.5),
            HAPLOINSUFFICIENT,
            {},
            wording=CNV_LOSS,
            screen_row=False,
        ).collect(run_context(tmp_path))
    )
    assert str(possible["reason"]).startswith(
        f"possible copy-number loss, {CONFIRM_BY}"
    )
    call = collected.rows[1].call
    assert call is not None
    assert call["warnings"] == ["found by one caller (DELLY cnv)", CONSEQUENCE_WARNING]

    seen: list[str] = []

    def place(
        ctx: RunContext, gene: str, s: Shown
    ) -> tuple[Kind, Topic | None, str | None]:
        seen.append(s.kinds[gene])
        return Kind.FINDING, Topic.RESEARCH, "possible extra copy, effect unknown"

    alone = _source([shown], wording=CNV_LOSS, screen_row=False, place=place)
    collected = alone.collect(run_context(tmp_path))
    (row,) = collected.rows
    assert row.statement["statement_id"] == "cnv:BRCA1:chr17:43044000-43046000"
    assert (row.statement["kind"], row.statement["topic"]) == ("finding", "research")
    assert "possible extra copy, effect unknown" in str(row.statement["reason"])
    assert seen == ["loss"]
    assert collected.input_rows == 1 + 2
    (unrun,) = [
        _source([], wording=CNV_LOSS, screen_row=False, not_run="x").collect(
            run_context(tmp_path)
        )
    ]
    assert (unrun.rows, unrun.input_rows) == ([], 0)


def test_depth_support_reason_only(tmp_path: Path) -> None:
    shown = _shown()
    d = shown.deletion
    plain = _source([shown]).collect(run_context(tmp_path))
    joined = _source(
        [shown], depth_support={(d.chrom, d.pos, d.end): "DELLY cnv"}
    ).collect(run_context(tmp_path))
    before, after = (_gene_rows(c)[0] for c in (plain, joined))
    assert after["reason"] == str(before["reason"]).replace(
        f"{LIKELY_REASON}; ",
        f"{LIKELY_REASON}; read depth also supports it (DELLY cnv); ",
    )
    assert "read depth also supports it (DELLY cnv)" in str(after["reason"])
    assert after["claim"] == before["claim"]
    calls = [c.rows[1].call for c in (plain, joined)]
    assert calls[0] == calls[1]


def test_placement_override(tmp_path: Path) -> None:
    """A4: a gene's override replaces the gate: a het DPYD deletion is a drugs finding."""
    dpyd = _shown("DPYD", chrom="chr1", pos=97500000, end=97502000)
    (gated,) = _gene_rows(_source([dpyd]).collect(run_context(tmp_path)))
    assert gated["kind"] == str(Kind.NON_FINDING)
    assert ONE_RECESSIVE_COPY in str(gated["reason"])
    overridden = _source(
        [dpyd], placement_overrides={"DPYD": ("drug_response", "a note")}
    ).collect(run_context(tmp_path))
    (statement,) = _gene_rows(overridden)
    assert (statement["kind"], statement["topic"]) == ("finding", "drugs")
    gates = (NOT_HAPLOINSUFFICIENT, ONE_RECESSIVE_COPY, BOTH_COPIES)
    assert not any(g in str(statement["reason"]) for g in gates)
    assert statement["reason"] == (
        f"{LIKELY_REASON}; a note; predicted, not classified; discuss with a geneticist"
    )


def test_one_lost_x_linked_copy_in_a_woman_says_that_it_can_affect_her(
    tmp_path: Path,
) -> None:
    """MECP2 is in carrier Tier 4, NSDHL in no list: each is placed as its small variants
    are, with the same sentence. CASK is a screen gene for its recessive disease alone."""
    genes = [("MECP2", "carrier"), ("NSDHL", "risks"), ("CASK", "carrier")]
    for gene, topic in genes:
        (row,) = _gene_rows(
            _collect(
                tmp_path,
                [_shown(gene, chrom="chrX", pos=154_000_000, end=154_002_000)],
                haploinsufficient=frozenset({"MECP2", "NSDHL"}),
                male=False,
            )
        )
        assert (row["kind"], row["topic"]) == ("finding", topic), gene
        assert X_LINKED_NOTE in str(row["reason"]), gene


def test_a_dominant_gene_clingen_has_not_scored_is_a_risk_that_says_why(
    tmp_path: Path,
) -> None:
    (row,) = _gene_rows(
        _collect(tmp_path, [_shown("PAX6")], haploinsufficient=frozenset())
    )
    assert (row["kind"], row["topic"]) == ("finding", "risks")
    assert load_screen_genes()["PAX6"].reason in str(row["reason"])


def test_one_lost_copy_speaks_of_the_genes_dominant_disease_too(
    tmp_path: Path,
) -> None:
    """A recessive gene with a dominant disease that comes from an altered protein (ACOX1):
    one lost copy is carrier status, and the row names that disease; two are a risk, and it
    does not. Where one lost copy is enough for the dominant one (IFT140), it is a risk."""
    for gene, gt, topic, said in (
        ("ACOX1", "0/1", "carrier", True),
        ("ACOX1", "1/1", "risks", False),
        ("IFT140", "0/1", "risks", True),
    ):
        (row,) = _gene_rows(
            _collect(tmp_path, [_shown(gene, gt=gt)], haploinsufficient=frozenset())
        )
        assert (row["kind"], row["topic"]) == ("finding", topic), (gene, gt)
        reason = load_screen_genes()[gene].reason
        assert (reason in str(row["reason"])) == said, (gene, gt)
    assert "Mitchell syndrome" in load_screen_genes()["ACOX1"].reason


COMFORT = ("often it shows as blood", "usually keep working", "stay well", "1 in 100")
COMFORT += (
    "mostly mild",
    "mild or silent",
    "falls ill",
    "fall ill",
    "preserved",
    "alone",
)


def test_a_loss_on_both_copies_names_both_diseases_and_never_comforts(
    tmp_path: Path,
) -> None:
    """The count of copies is not measured well, so the row names the disease of one lost
    copy too, without what makes it milder; then the disease of two, or that the sources
    establish none. Every screened gene, in a man and a woman."""
    genes = dict.fromkeys(sorted(load_exons()), (1,))
    for male in (True, False):
        rows = _gene_rows(
            _collect(
                tmp_path,
                [_shown(gt="1/1", exons=genes)],
                haploinsufficient=frozenset(),
                male=male,
            )
        )
        assert len(rows) == len(genes)
        for row in rows:
            gene, reason = str(row["gene"]), str(row["reason"])
            assert not [word for word in COMFORT if word in reason], gene
            screened = load_screen_genes().get(gene)
            if screened is None or screened.placement != "dominant_loss":
                assert "one lost copy" not in reason, gene
                assert "one copy" not in reason and "a lost copy" not in reason, gene
                continue
            both = screened.two_copies or NONE_FOR_BOTH
            assert COPIES_UNKNOWN_NOTE.format(screened.reason, both) in reason, gene


@pytest.mark.parametrize(
    ("gene", "one", "both"),
    [
        # Two lost copies are hereditary angioedema as well (PMID 31517426).
        ("SERPING1", "hereditary angioedema", "if both: hereditary angio"),
        ("POT1", "a tumour predisposition", "if both: Coats plus syndrome"),
        ("LZTR1", "schwannomatosis", "if both: Noonan syndrome"),
        (
            "PAX6",
            "aniridia",
            "if both: no source read here names a disease",
        ),
    ],
)
def test_both_lost_copies_name_the_gene_s_diseases(
    tmp_path: Path, gene: str, one: str, both: str
) -> None:
    (row,) = _gene_rows(_collect(tmp_path, [_shown(gene, gt="1/1")]))
    assert f"one lost copy can cause {one}" in str(row["reason"])
    assert both in str(row["reason"])


def test_one_lost_copy_keeps_what_makes_it_milder(tmp_path: Path) -> None:
    milder = {g.gene: g.milder for g in load_screen_genes().values() if g.milder}
    assert set(milder) == {
        "COL4A3",
        "COL4A4",
        "IFT140",
        "IMPG1",
        "LZTR1",
        "PRPF31",
        "SLC4A1",
        "VWF",
    }
    for gene, said in milder.items():
        (row,) = _gene_rows(_collect(tmp_path, [_shown(gene)]))
        assert said in str(row["reason"]), gene


def test_one_lost_copy_says_what_two_do_to_a_child(tmp_path: Path) -> None:
    for gene, said in (("SLC4A1", True), ("PAX6", False)):
        (row,) = _gene_rows(_collect(tmp_path, [_shown(gene)]))
        reason = str(row["reason"])
        assert "one lost copy can cause" in reason
        assert ("a child who gets a lost copy from both parents" in reason) == said


def test_a_near_copy_is_named_in_the_row(tmp_path: Path) -> None:
    pkd1, nf1, atm = (
        _gene_rows(_collect(tmp_path, [_shown(g)]))[0] for g in ("PKD1", "NF1", "ATM")
    )
    assert "74% of its exon sequence has a near copy" in str(pkd1["reason"])
    assert "31% of its exon sequence has a near copy" in str(nf1["reason"])
    assert "near copy" not in str(atm["reason"])


def test_screen_genes_are_placed_by_the_list_they_came_from(tmp_path: Path) -> None:
    """One lost copy of a recessive screen gene is carrier status and two are a risk, also
    where no ACMG list has the gene and CGD names two inheritances (CAPN3) or a dominant one
    (SYNE1); one of a haploinsufficient gene is a risk, though Tier 4 lists it recessive
    (HNRNPU); a gene whose loss ClinGen no longer rates so is a non-finding with its reason."""
    cases = [
        ("CAPN3", "0/1", "finding", "carrier"),
        ("CAPN3", "1/1", "finding", "risks"),
        ("SYNE1", "0/1", "finding", "carrier"),
        ("HNRNPU", "0/1", "finding", "risks"),
        ("NF1", "0/1", "non_finding", None),
    ]
    for gene, gt, kind, topic in cases:
        (row,) = _gene_rows(
            _collect(
                tmp_path,
                [_shown(gene, gt=gt)],
                haploinsufficient=frozenset({"HNRNPU"}),
                inheritance={"SYNE1": "AD"},
            )
        )
        assert (row["kind"], row["topic"]) == (kind, topic), (gene, gt)
        assert (NOT_HAPLOINSUFFICIENT in str(row["reason"])) == (topic is None)
