"""Compound-heterozygote promotion: a pure step over every source's collected rows, on the
hits of each gene (`sources.copies`), with the phase read-backed phasing found for each
candidate pair of small variants (`genokeeper.phasing`)."""

import json
import re
from collections.abc import Callable, Mapping, Sequence
from dataclasses import replace
from itertools import combinations

from genokeeper.evidence.clinvar import LostCopies
from genokeeper.evidence.dpyd import ADVICE, pharmcat_reads, pharmcat_reduced
from genokeeper.genelists import (
    DPYD_NOTE,
    REPORT_BIALLELIC,
    GeneList,
    carrier_genes,
    gene_mode,
)
from genokeeper.phasing import IN_CIS_REASON, IN_TRANS_REASON, Pair, Phase
from genokeeper.sources import Collected, Row
from genokeeper.sources.copies import (
    SMALL,
    Hit,
    copies_hit,
    gene_hits,
    others,
    pair,
    phase,
)
from genokeeper.sources.panel import TWO_COPIES, WITHHELD
from genokeeper.sources.pgx import PGX_TOOL
from genokeeper.sources.predicted import PREDICTED_TOOL
from genokeeper.store.db import Kind, Topic

COMPOUND_HET_REASON = "two heterozygous variants; phase unknown"
# Which variant the other of a pair is: the default view can leave it out (BR-230).
PARTNER_NOTE = "the other variant is {} (evidence: {})"
# What a screen's loss and a small variant of one gene say of each other. The loss is not
# confirmed, so it moves neither row.
LOSS_BESIDE_NOTE = (
    "a possible {noun} was called in this gene as well; it is not confirmed, and {chance}; only"
    " if it is real and on the other copy would both copies be hit; {confirm} can confirm it,"
    " and testing the parents or long reads can settle the phase"
)
FALSE_CHANCE = "the measured chance that such a call is false is {:.4g}%"
CHANCE_UNKNOWN = "how often such a call is false is not measured"
SMALL_BESIDE_NOTE = (
    "a small variant was found in this gene as well; only if this {noun} is real and on the"
    " other copy would both copies be hit; testing the parents or long reads can settle the"
    " phase"
)
_CONFIRM = re.compile(r"needs confirmation by ([^;]+)")
COPIES_UNKNOWN_NOTE = (
    "it is not known whether one or both copies are hit; if one: {}; if both: {}"
)


def _paired(
    collected: Sequence[Collected],
    hits: Mapping[str, list[Hit]],
    lists: Mapping[str, GeneList],
    inheritance: Mapping[str, str],
) -> dict[str, list[Hit]]:
    """Per recessive gene, its sure heterozygous small variants that their single-het grading
    left as one copy: a carrier finding (or, for a dominant disease, a risk) in a carrier gene
    (Tier 3 or 4, `carrier_genes`), a non-finding in an AR gene outside them, or a predicted
    research statement in an AR gene that failed no LoF gate (design decision, 2026-10-28). A
    ClinVar statement's inheritance is the one that placed its copy (`Row.inheritance`:
    KCNE1's, by the disease that lifted it), not read again from the gene. Beside a copy
    placed as recessive so, in a gene nothing else calls recessive, ClinVar's one-copy risks
    of the gene count too (design decision, 2026-12-27)."""
    carrier_list = carrier_genes(lists)
    paired: dict[str, list[Hit]] = {}
    for gene, found in hits.items():
        partners: list[Hit] = []
        lifted = False
        for hit in found:
            if hit.noun != SMALL or not (hit.sure and hit.counts) or hit.copies != 1:
                continue
            row = collected[hit.at[0]].rows[hit.at[1]]
            s = row.statement
            mode = gene_mode(gene, lists, row.inheritance or inheritance.get(gene))
            topic = s.get("topic") if s.get("kind") == Kind.FINDING else None
            predicted = s.get("source") == PREDICTED_TOOL
            single = s.get("kind") == Kind.NON_FINDING and gene not in carrier_list
            # One copy under risks in a recessive gene: its record's diseases are dominant;
            # one under drugs is DPYD's (`evidence.dpyd`).
            one_copy = (Topic.RESEARCH,) if predicted else (Topic.RISKS, Topic.DRUGS)
            placed = topic in one_copy
            if topic == Topic.CARRIER or (mode == "AR" and (single or placed)):
                paired.setdefault(gene, []).append(hit)
                lifted |= mode == "AR" != gene_mode(gene, lists, inheritance.get(gene))
            elif topic == Topic.RISKS and not predicted:
                partners.append(hit)
        if lifted:
            paired[gene] += partners
    return paired


def _means(copies: LostCopies, number: int | None) -> str:
    """What a gene's lost copies mean, by how many are hit."""
    unknown = COPIES_UNKNOWN_NOTE.format(copies.if_one, copies.if_both)
    return {1: copies.single, 2: copies.if_both, None: unknown}[number]


def _loss_beside(loss: Hit, row: Row, small: Row) -> str:
    """What a small variant's row says of the `loss` beside it, in its own `row`'s words: its
    class's measured chance of being false, and what confirms it."""
    claim = json.loads(str(row.statement["claim"]))
    rate = claim.get("false_call_rate")
    held = [entry["confirm"] for entry in claim.get(WITHHELD, [])]
    confirm = _CONFIRM.search(_joined(row.statement["reason"], *held))
    assert confirm is not None, row.statement["statement_id"]
    note = LOSS_BESIDE_NOTE.format(
        noun=loss.noun,
        chance=FALSE_CHANCE.format(100 * rate[0]) if rate else CHANCE_UNKNOWN,
        confirm=confirm[1],
    )
    # The visible row of a DPYD pair is not the loss's, whose advice is on the drugs, unless
    # the `small` variant's row has its own (`evidence.dpyd`).
    own = small.copies is not None or ADVICE in str(small.statement.get("reason"))
    dpyd = row.statement["gene"] == "DPYD" and not own
    return _joined(note, f"a lost copy of DPYD {DPYD_NOTE}" if dpyd else None)


def _partner(row: Row) -> str:
    """The other variant of a pair by its ClinVar number, else its place, with its grade."""
    s = row.statement
    clinvar = s.get("source") == "clinvar"
    name = (
        str(s["statement_id"]).replace("clinvar:", "ClinVar ") if clinvar else s["vid"]
    )
    return PARTNER_NOTE.format(name, s.get("validity"))


def _pharmcat_dpyd(collected: Sequence[Collected]) -> object:
    """The activity score of PharmCAT's own DPYD result, where that is a finding."""
    for c in collected:
        for row in c.rows:
            s = row.statement
            if (
                s.get("source") == PGX_TOOL
                and s.get("gene") == "DPYD"
                and s.get("kind") == Kind.FINDING
            ):
                return json.loads(str(s["claim"])).get("activity_score")
    return None


def _about_two(row: Row) -> Row:
    """`row` headed first with what two copies cause, where that stood apart."""
    claim = json.loads(str(row.statement["claim"]))
    if (two := claim.pop(TWO_COPIES, None)) is None:
        return row
    claim["condition"] = "|".join(filter(None, (two, claim["condition"])))
    return replace(row, statement={**row.statement, "claim": json.dumps(claim)})


def _joined(*reasons: object) -> str:
    return "; ".join(str(r) for r in reasons if r)


def _noted(row: Row, *why: str) -> Row:
    """`row` with `why` in its reason, or in that of what a table withheld from it."""
    claim = json.loads(str(row.statement["claim"]))
    if held := claim.get(WITHHELD):
        for entry in held:
            entry["significance"] = _joined(entry["significance"], *why)
        return replace(row, statement={**row.statement, "claim": json.dumps(claim)})
    reason = _joined(row.statement.get("reason"), *why)
    return replace(row, statement={**row.statement, "reason": reason})


def candidate_pairs(
    collected: Sequence[Collected],
    lists: Mapping[str, GeneList],
    inheritance: Mapping[str, str],
    haploid: Callable[[str, int], bool],
) -> list[Pair]:
    """The pairs read-backed phasing is asked about: every two distinct small variants of a
    gene `promote_compound_hets` would promote, as GRCh38 `(chrom, pos, ref, alt)` from their
    vids, each pair in order, sorted."""
    pairs: set[Pair] = set()
    hits = gene_hits(collected, haploid)
    for found in _paired(collected, hits, lists, inheritance).values():
        small = {h.key: h for h in found}
        pairs |= {pair(a, b) for a, b in combinations(small.values(), 2)}
    return sorted(pairs)


def promote_compound_hets(
    collected: Sequence[Collected],
    lists: Mapping[str, GeneList],
    inheritance: Mapping[str, str],
    haploid: Callable[[str, int], bool],
    phases: Mapping[Pair, Phase] | None = None,
) -> list[Collected]:
    """`collected` with possible compound heterozygotes promoted to findings; the input is
    left as it is.

    Two or more heterozygous pathogenic-class statements at different variants in one
    recessive gene, ClinVar's or predicted, each graded as one copy (`_paired`), are judged by
    their pairs' `phases` (`candidate_pairs`; a pair without one is unphased): a statement in
    trans with any partner becomes a finding under risks, "in trans (read-backed)"; one in
    cis with every partner keeps its single-het kind and topic, "in cis (read-backed)", as
    two variants on one haplotype still make one copy; any other becomes a finding under
    risks, "two heterozygous variants; phase unknown". Without `phases` every pair is
    unphased. A promoted ClinVar statement in an ACMG SF gene whose report rule is
    `biallelic` becomes actionable: SF v3.3 reports two P/LP variants "even when phase is
    undetermined" (Table 1 footnote a); a predicted one never does. Each names the partner it
    was judged by, with that one's grade (PARTNER_NOTE).

    A screen's loss beside such a statement moves neither, as it is not confirmed: each row
    says what the other would mean (LOSS_BESIDE_NOTE), unless the variant is in trans already
    or speaks against the loss (`copies.others`). Last, each statement with `Row.copies` says
    what the gene's lost copies mean, by their number (`copies_hit`).
    """
    known = phases or {}
    hits = gene_hits(collected, haploid)
    score = _pharmcat_dpyd(collected)
    outcome: dict[tuple[int, int], tuple[bool, str, bool]] = {}
    notes: dict[tuple[int, int], dict[str, None]] = {}
    for gene, found in _paired(collected, hits, lists, inheritance).items():
        sf = lists["acmg_sf"].report.get(gene) == REPORT_BIALLELIC
        for hit in found:
            i, j = hit.at
            beside = [(phase(hit, p, known), p) for p in others(hit, found)]
            phased = {at for at, _ in beside}
            reported = sf and collected[i].rows[j].statement.get("source") == "clinvar"
            told, why = Phase.UNPHASED, COMPOUND_HET_REASON
            if Phase.IN_TRANS in phased:
                told, why = Phase.IN_TRANS, IN_TRANS_REASON
            elif phased == {Phase.IN_CIS}:
                told, why = Phase.IN_CIS, IN_CIS_REASON
            if phased:
                named = {p.key: p.at for at, p in beside if at is told}.values()
                why = _joined(why, *(_partner(collected[s].rows[r]) for s, r in named))
                hurts = told is not Phase.IN_CIS
                outcome[hit.at] = (hurts, why, hurts and reported)
            if told is Phase.IN_TRANS:
                continue
            for loss in others(hit, hits[gene]):
                if loss.noun != SMALL:
                    row = collected[loss.at[0]].rows[loss.at[1]]
                    small = collected[i].rows[j]
                    notes.setdefault(hit.at, {})[_loss_beside(loss, row, small)] = None
                    said = SMALL_BESIDE_NOTE.format(noun=loss.noun)
                    notes.setdefault(loss.at, {})[said] = None

    def finished(at: tuple[int, int], row: Row) -> Row:
        if at in outcome:
            row = _judged(row, *outcome[at])
        why = list(notes.get(at, ()))
        if row.copies is not None:
            mine = hits.get(str(row.statement.get("gene")), [])
            own = next((h for h in mine if h.at == at), None)
            if own is not None and at in notes:
                # What the other sort of hit would mean is said by its note, with its doubt.
                mine = [h for h in mine if (h.noun == SMALL) == (own.noun == SMALL)]
            number = 1 if own is None else copies_hit(own, mine, known)
            why.insert(0, _means(row.copies, number))
            if number == 2:
                row = _about_two(row)
            elif row.statement.get("gene") == "DPYD":
                # An allele PharmCAT reads that the reads put on this variant's own copy.
                same = own is not None and any(
                    p.key in pharmcat_reads() and phase(own, p, known) is Phase.IN_CIS
                    for p in others(own, mine)
                )
                if said := pharmcat_reduced(score, same_copy=same):
                    why.append(said)
        return _noted(row, *why) if why else row

    return [
        replace(c, rows=[finished((i, j), row) for j, row in enumerate(c.rows)])
        for i, c in enumerate(collected)
    ]


def _judged(row: Row, finding: bool, why: str, reported: bool) -> Row:
    row = _noted(row, why)
    if not finding:
        return row
    return replace(
        row,
        statement={
            **row.statement,
            "kind": str(Kind.FINDING),
            "topic": str(Topic.RISKS),
            "actionable": row.statement.get("actionable") is True or reported,
        },
    )
