"""Compound-heterozygote promotion: a pure step over every source's collected rows, with
the phase read-backed phasing found for each candidate pair (`genokeeper.phasing`)."""

import json
from collections.abc import Callable, Mapping, Sequence
from dataclasses import replace
from itertools import combinations

from genokeeper.annotate.vep import locus
from genokeeper.evidence.clinvar import parse_clnsig
from genokeeper.evidence.predicted import FAILED_GATE
from genokeeper.genelists import REPORT_BIALLELIC, GeneList, carrier_genes, gene_mode
from genokeeper.phasing import IN_CIS_REASON, IN_TRANS_REASON, Pair, Phase
from genokeeper.sources import Collected, Fields, Row
from genokeeper.sources.predicted import PREDICTED_TOOL
from genokeeper.store.db import Kind, Topic

COMPOUND_HET_REASON = "two heterozygous variants; phase unknown"
COPIES_UNKNOWN_NOTE = (
    "it is not known whether one or both copies are hit; if one: {}; if both: {}"
)
_SOURCES = frozenset({"clinvar", PREDICTED_TOOL})

type _Het = tuple[int, int, object]  # (source, row, vid)


def _hets(
    collected: Sequence[Collected],
    lists: Mapping[str, GeneList],
    inheritance: Mapping[str, str],
    haploid: Callable[[str, int], bool],
) -> dict[str, list[_Het]]:
    """Per recessive gene, its heterozygous pathogenic-class statements, ClinVar's and the
    predicted ones (slice 1e, `sources.predicted`), that their single-het grading left as
    one copy: a carrier finding (or, for a dominant disease, a risk) in a carrier gene (Tier 3 or 4, `carrier_genes`), a
    non-finding in an AR gene outside them,
    or a predicted research statement in an AR gene that failed no LoF gate (design
    decision, 2026-10-28). A ClinVar statement's inheritance is the one that placed its copy
    (`Row.inheritance`: KCNE1's, by the disease that lifted it), not read again from the
    gene. Beside a copy placed as recessive so, in a gene nothing else calls recessive,
    ClinVar's one-copy risks of the gene count too (design decision, 2026-12-27). Each is
    judged on the call the store keeps at its vid."""
    carrier_list = carrier_genes(lists)
    calls: dict[object, Fields] = {}
    for c in collected:
        for row in c.rows:
            if row.call is not None:
                calls.setdefault(row.call["vid"], row.call)
    by_gene: dict[str, list[_Het]] = {}
    partners: dict[str, list[_Het]] = {}
    lifted: set[str] = set()
    for i, c in enumerate(collected):
        for j, row in enumerate(c.rows):
            s = row.statement
            gene = str(s.get("gene") or "")
            given = row.inheritance or inheritance.get(gene)
            mode = gene_mode(gene, lists, given)
            found = s.get("kind") == Kind.FINDING
            carrier = found and s.get("topic") == Topic.CARRIER
            risk = found and s.get("topic") == Topic.RISKS
            # One copy under risks in a recessive gene: its record's diseases are dominant.
            dominant = risk and mode == "AR"
            single = s.get("kind") == Kind.NON_FINDING and gene not in carrier_list
            source = s.get("source")
            research = (
                source == PREDICTED_TOOL
                and s.get("kind") == Kind.FINDING
                and s.get("topic") == Topic.RESEARCH
                and FAILED_GATE not in str(s.get("reason"))
            )
            if source == "clinvar":
                carrier = carrier or dominant
            partner = source == "clinvar" and risk and not dominant
            paired = carrier or ((single or research) and mode == "AR")
            if not gene or not (paired or partner):
                continue
            if source not in _SOURCES:
                continue
            if not _pathogenic(s):
                continue
            vid = s.get("vid")
            call = calls.get(vid) if vid is not None else None
            if call is None or call.get("dosage") != "1":
                continue
            chrom, pos, _, _ = locus(str(vid))
            if haploid(chrom, pos):
                continue
            (by_gene if paired else partners).setdefault(gene, []).append((i, j, vid))
            if mode == "AR" != gene_mode(gene, lists, inheritance.get(gene)):
                lifted.add(gene)
    for gene in lifted:
        by_gene[gene] += partners.get(gene, [])
    return {
        gene: hets
        for gene, hets in by_gene.items()
        if len({vid for _, _, vid in hets}) >= 2
    }


def _pathogenic(statement: Fields) -> bool:
    """Whether a ClinVar statement's class is pathogenic; a predicted one has none to ask."""
    if statement.get("source") != "clinvar":
        return True
    # APOE's diplotype, from ClinVar's sites, is no record and has no class.
    clnsig = json.loads(str(statement.get("claim"))).get("classification", "")
    return parse_clnsig(clnsig).cls == "pathogenic"


def _copies_hit(
    collected: Sequence[Collected],
    hets: Mapping[str, list[_Het]],
    phases: Mapping[Pair, Phase],
) -> dict[str, int | None]:
    """How many copies of each gene that has a `Row.copies` its variants hit, None where
    their phase does not say: two with a pathogenic variant at two copies or a pair in
    trans, one with a single variant or one in cis with every other. The variants are those
    of the rows with `copies`, conflicting ones included, and the gene's `hets`."""
    rows = [row for c in collected for row in c.rows]
    vids: dict[str, set[str]] = {}
    for row in rows:
        if row.copies is not None:
            gene = str(row.statement["gene"])
            vids.setdefault(gene, {str(vid) for _, _, vid in hets.get(gene, [])})
            vids[gene].add(str(row.statement["vid"]))
    twice = {
        str(row.statement.get("gene"))
        for row in rows
        if row.call is not None
        and row.call.get("dosage") == "2"
        and row.statement.get("source") in _SOURCES
        and row.statement.get("kind") == Kind.FINDING
        and row.statement.get("topic") == Topic.RISKS
        and str(row.statement.get("gene")) in vids
        and _pathogenic(row.statement)
    }
    hit: dict[str, int | None] = {}
    for gene, found in vids.items():
        known = {a: {phases.get(_pair(a, b)) for b in found - {a}} for a in found}
        if gene in twice or any(Phase.IN_TRANS in k for k in known.values()):
            hit[gene] = 2
        else:
            hit[gene] = 1 if any(k <= {Phase.IN_CIS} for k in known.values()) else None
    return hit


def _said(row: Row, hit: Mapping[str, int | None]) -> Row:
    """`row` with what its gene's lost copies mean, by how many are `hit`."""
    if (copies := row.copies) is None:
        return row
    unknown = COPIES_UNKNOWN_NOTE.format(copies.if_one, copies.if_both)
    said = {1: copies.single, 2: copies.if_both, None: unknown}
    why = said[hit[str(row.statement["gene"])]]
    reason = "; ".join(str(r) for r in (row.statement.get("reason"), why) if r)
    return replace(row, statement={**row.statement, "reason": reason})


def _pair(a: object, b: object) -> Pair:
    x, y = sorted((locus(str(a)), locus(str(b))))
    return x, y


def candidate_pairs(
    collected: Sequence[Collected],
    lists: Mapping[str, GeneList],
    inheritance: Mapping[str, str],
    haploid: Callable[[str, int], bool],
) -> list[Pair]:
    """The pairs read-backed phasing is asked about: every two distinct alleles of a gene
    `promote_compound_hets` would promote, as GRCh38 `(chrom, pos, ref, alt)` from their
    vids, each pair in order, sorted."""
    pairs: set[Pair] = set()
    for hets in _hets(collected, lists, inheritance, haploid).values():
        vids = sorted({str(vid) for _, _, vid in hets})
        pairs |= {_pair(a, b) for a, b in combinations(vids, 2)}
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
    recessive gene, ClinVar's or predicted (slice 1e), each graded as one copy (`_hets`: a
    carrier finding in a carrier gene, a non-finding, or predicted research), are judged by their
    pairs' `phases` (`candidate_pairs`; a pair without one is unphased): a statement in
    trans with any partner becomes a finding under risks, "in trans (read-backed)"; one in
    cis with every partner keeps its single-het kind and topic, "in cis (read-backed)", as
    two variants on one haplotype still make one copy; any other becomes a finding under
    risks, "two heterozygous variants; phase unknown". Without `phases` every pair is
    unphased. A promoted ClinVar statement in an ACMG SF gene whose report rule is
    `biallelic` becomes actionable: SF v3.3 reports two P/LP variants "even when phase is
    undetermined" (Table 1 footnote a); a predicted one never does. Each statement is judged on the call the store keeps at its vid, the first
    one written (`write_collected`), whichever source collected the statement. A copy on a haploid locus (`haploid(chrom,
    pos)`, at the vid's GRCh38 locus) is no het and never enters the promotion; nor does
    an unknown genotype (only a dosage of 1 counts), so an unassessed statement never
    counts toward a pair and is never promoted. Last, each statement with `Row.copies` says
    what the gene's lost copies mean, now that their number is known (`_copies_hit`).
    """
    known = phases or {}
    outcome: dict[tuple[int, int], tuple[bool, str, bool]] = {}
    by_gene = _hets(collected, lists, inheritance, haploid)
    for gene, hets in by_gene.items():
        sf = lists["acmg_sf"].report.get(gene) == REPORT_BIALLELIC
        for i, j, vid in hets:
            partners = {str(other) for _, _, other in hets if other != vid}
            found = {known.get(_pair(vid, p), Phase.UNPHASED) for p in partners}
            reported = sf and collected[i].rows[j].statement.get("source") == "clinvar"
            if Phase.IN_TRANS in found:
                outcome[(i, j)] = (True, IN_TRANS_REASON, reported)
            elif found == {Phase.IN_CIS}:
                outcome[(i, j)] = (False, IN_CIS_REASON, False)
            else:
                outcome[(i, j)] = (True, COMPOUND_HET_REASON, reported)
    hit = _copies_hit(collected, by_gene, known)
    return [
        replace(
            c,
            rows=[
                _said(_judged(row, *outcome[(i, j)]) if (i, j) in outcome else row, hit)
                for j, row in enumerate(c.rows)
            ],
        )
        for i, c in enumerate(collected)
    ]


def _judged(row: Row, finding: bool, why: str, reported: bool) -> Row:
    reason = "; ".join(str(r) for r in (row.statement.get("reason"), why) if r)
    if not finding:
        return replace(row, statement={**row.statement, "reason": reason})
    return replace(
        row,
        statement={
            **row.statement,
            "kind": str(Kind.FINDING),
            "topic": str(Topic.RISKS),
            "reason": reason,
            "actionable": row.statement.get("actionable") is True or reported,
        },
    )
