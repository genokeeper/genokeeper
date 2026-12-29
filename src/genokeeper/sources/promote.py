"""Compound-heterozygote promotion: a pure step over every source's collected rows, on the
hits of each gene (`sources.copies`), with the phase read-backed phasing found for each
candidate pair of small variants (`genokeeper.phasing`)."""

import json
from collections.abc import Callable, Mapping, Sequence
from dataclasses import replace
from itertools import combinations

from genokeeper.genelists import REPORT_BIALLELIC, GeneList, carrier_genes, gene_mode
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
from genokeeper.sources.panel import WITHHELD
from genokeeper.sources.predicted import PREDICTED_TOOL
from genokeeper.store.db import Kind, Topic

COMPOUND_HET_REASON = "two heterozygous variants; phase unknown"
# The same beside a screen's call, which no read phases.
LOSS_BESIDE_REASON = (
    "{} in this gene; phase unknown: if they are on different copies, both copies are hit,"
    " which can mean the gene's recessive disease and not carrier status; testing the parents"
    " or long reads can settle it"
)
UNGRADED_BESIDE_NOTE = (
    "{} called in this gene was not graded: if it is real and on the other copy, both copies"
    " are hit"
)
COPIES_UNKNOWN_NOTE = (
    "it is not known whether one or both copies are hit; if one: {}; if both: {}"
)


def _paired(
    collected: Sequence[Collected],
    hits: Mapping[str, list[Hit]],
    lists: Mapping[str, GeneList],
    inheritance: Mapping[str, str],
) -> dict[str, list[Hit]]:
    """Per recessive gene, its sure hits that their own grading left as one copy: a small
    variant's heterozygous statement that is a carrier finding (or, for a dominant disease, a
    risk) in a carrier gene (Tier 3 or 4, `carrier_genes`), a non-finding in an AR gene
    outside them, or a predicted research statement in an AR gene that failed no LoF gate
    (design decision, 2026-10-28); and a screen's loss there, on however many copies it is
    called. A statement's inheritance is the one that placed its copy (`Row.inheritance`:
    KCNE1's, by the disease that lifted it), not read again from the gene. Beside a copy
    placed as recessive so, in a gene nothing else calls recessive, ClinVar's one-copy risks
    of the gene count too (design decision, 2026-12-27), and beside any pathogenic copy here
    a loss that is a risk by itself."""
    carrier_list = carrier_genes(lists)
    paired: dict[str, list[Hit]] = {}
    for gene, found in hits.items():
        partners: list[Hit] = []
        lifted = False
        for hit in found:
            small = hit.noun == SMALL
            if not (hit.sure and hit.counts) or (small and hit.copies != 1):
                continue
            row = collected[hit.at[0]].rows[hit.at[1]]
            s = row.statement
            mode = gene_mode(gene, lists, row.inheritance or inheritance.get(gene))
            finding = s.get("kind") == Kind.FINDING
            topic = s.get("topic") if finding else None
            predicted = s.get("source") == PREDICTED_TOOL
            # One copy under risks in a recessive gene: its record's diseases are dominant.
            single = s.get("kind") == Kind.NON_FINDING and gene not in carrier_list
            recessive = mode == "AR" and (
                not small
                or single
                or topic == (Topic.RESEARCH if predicted else Topic.RISKS)
            )
            if topic == Topic.CARRIER or recessive:
                paired.setdefault(gene, []).append(hit)
                lifted |= mode == "AR" != gene_mode(gene, lists, inheritance.get(gene))
            elif topic == Topic.RISKS and not predicted:
                partners.append(hit)
        if gene in paired:
            paired[gene] += [h for h in partners if lifted or h.noun != SMALL]
    return paired


def _said(row: Row, copies_of_gene: int | None) -> Row:
    """`row` with what its gene's lost copies mean, by how many are hit, also in the entry of
    what a table withheld."""
    if (copies := row.copies) is None:
        return row
    unknown = COPIES_UNKNOWN_NOTE.format(copies.if_one, copies.if_both)
    why = {1: copies.single, 2: copies.if_both, None: unknown}[copies_of_gene]
    claim = json.loads(str(row.statement["claim"]))
    if held := claim.get(WITHHELD):
        for entry in held:
            entry["significance"] = _joined(entry["significance"], why)
        return replace(row, statement={**row.statement, "claim": json.dumps(claim)})
    return _noted(row, why)


def _joined(*reasons: object) -> str:
    return "; ".join(str(r) for r in reasons if r)


def _noted(row: Row, why: str) -> Row:
    reason = _joined(row.statement.get("reason"), why)
    return replace(row, statement={**row.statement, "reason": reason})


def _named(nouns: Sequence[str]) -> str:
    """ "a deletion and a small variant", "two deletions"."""
    kinds = sorted(set(nouns))
    if len(kinds) == 1:
        return f"two {kinds[0].removesuffix('s')}{'ses' if kinds[0].endswith('s') else 's'}"
    return " and ".join(_a(noun) for noun in kinds)


def _a(noun: str) -> str:
    return f"{'an' if noun[0] in 'aeiou' else 'a'} {noun}"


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
        small = {h.key: h for h in found if h.noun == SMALL}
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

    Two or more sure hits of one recessive gene, each graded as one copy (`_paired`), are
    judged by their pairs' `phases` (`candidate_pairs`; a pair without one, and any with a
    screen's loss, is unphased): a statement in trans with any partner becomes a finding
    under risks, "in trans (read-backed)"; one in cis with every partner keeps its single-het
    kind and topic, "in cis (read-backed)", as two variants on one haplotype still make one
    copy; any other becomes a finding under risks, "two heterozygous variants; phase
    unknown", or LOSS_BESIDE_REASON beside a screen's loss. A drugs finding (a DPYD loss) keeps
    its topic. Without `phases` every pair is unphased. A promoted ClinVar statement in an
    ACMG SF gene whose report rule is `biallelic` becomes actionable: SF v3.3 reports two
    P/LP variants "even when phase is undetermined" (Table 1 footnote a); a predicted one and
    a screen's never do. A hit that is not sure (`copies.Hit`) promotes nothing; beside one a
    screen called and its table withholds, a small variant says so. Last, each statement with
    `Row.copies` says what the gene's lost copies mean, by their number (`copies_hit`).
    """
    known = phases or {}
    hits = gene_hits(collected, haploid)
    outcome: dict[tuple[int, int], tuple[bool, str, bool]] = {}
    notes: dict[tuple[int, int], str] = {}
    for gene, found in _paired(collected, hits, lists, inheritance).items():
        sf = lists["acmg_sf"].report.get(gene) == REPORT_BIALLELIC
        ungraded = [
            h for h in hits[gene] if h.noun != SMALL and h.counts and not h.sure
        ]
        for hit in found:
            i, j = hit.at
            partners = others(hit, found)
            phased = {phase(hit, p, known) for p in partners}
            reported = sf and collected[i].rows[j].statement.get("source") == "clinvar"
            if Phase.IN_TRANS in phased:
                outcome[hit.at] = (True, IN_TRANS_REASON, reported)
                continue
            if phased - {Phase.IN_CIS}:
                nouns = [h.noun for h in (hit, *partners)]
                why = COMPOUND_HET_REASON
                if set(nouns) != {SMALL}:
                    why = LOSS_BESIDE_REASON.format(_named(nouns))
                outcome[hit.at] = (True, why, reported)
                continue
            if phased:
                outcome[hit.at] = (False, IN_CIS_REASON, False)
            if hit.noun == SMALL and (beside := others(hit, ungraded)):
                notes[hit.at] = UNGRADED_BESIDE_NOTE.format(_a(beside[0].noun))

    def finished(at: tuple[int, int], row: Row) -> Row:
        if at in outcome:
            row = _judged(row, *outcome[at])
        if row.copies is None:
            return _noted(row, notes[at]) if at in notes else row
        mine = hits.get(str(row.statement.get("gene")), [])
        counted = [h for h in mine if h.counts or h.at == at]
        return _said(row, copies_hit(counted, known))

    return [
        replace(c, rows=[finished((i, j), row) for j, row in enumerate(c.rows)])
        for i, c in enumerate(collected)
    ]


def _judged(row: Row, finding: bool, why: str, reported: bool) -> Row:
    row = _noted(row, why)
    if not finding:
        return row
    drugs = row.statement.get("topic") == Topic.DRUGS
    return replace(
        row,
        statement={
            **row.statement,
            "kind": str(Kind.FINDING),
            "topic": str(Topic.DRUGS if drugs else Topic.RISKS),
            "actionable": row.statement.get("actionable") is True or reported,
        },
    )
