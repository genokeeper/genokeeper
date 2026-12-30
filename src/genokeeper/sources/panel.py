"""ClinVar's genome-wide GRCh38 claims, each on our own call and graded, as a source
(`ClaimsSource`), and the rows a ClinVar statement and a call are stored as."""

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, replace
from functools import partial

from genokeeper.evidence.clinvar import (
    CFTR_5T,
    CFTR_5T_NOTE,
    FACTOR_V_LEIDEN,
    FACTOR_V_LEIDEN_NOTE,
    UNREVIEWED_DISEASE,
    Heading,
    ValidityGrade,
    clnsig_class,
    grade_clinvar,
    sf_actionable,
    sf_loss_note,
    stars,
    truncates,
)
from genokeeper.evidence.disease import (
    DISPUTED_ONE_COPY,
    dominance,
    dominant_names,
    match_curation,
    parse_clndisdb,
    two_copy_names,
)
from genokeeper.evidence.dpyd import dpyd_grade
from genokeeper.evidence.pgx import drug_row_actionable
from genokeeper.evidence.pharmgkb import in_words, on_the_medicine
from genokeeper.genelists import GeneList, carrier_genes, gene_mode, load_screen_genes
from genokeeper.genotype.gvcf import Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.panel.build import Claim, ClaimSet
from genokeeper.sources import Collected, Fields, Row, RunContext
from genokeeper.store.db import Kind, Level, Topic, Validity

CLAIMS_TOOL = "clinvar"
# Written into every stored claim; `genomelab.claim/1`, in a run from before 1.0, is the same
# schema under the project's old name.
CLAIM_SCHEMA = "genokeeper.claim/1"
# The claim key of what a calibration table withheld (`withheld_entry`, `sources.withheld`).
WITHHELD = "withheld"
# The claim key of the record's diseases that need two copies, on a row about one.
TWO_COPIES = "two_copies_condition"


def withheld_entry(
    reason: str,
    value: Fields,
    *,
    would_be: Kind,
    significance: str | None,
    confirm: str | None,
) -> Fields:
    """One element of a claim's `WITHHELD` list: what the tool measured (`value`), at the
    lowest reliability, why it is withheld, and were it true the kind and reason the
    statement would have (`would_be`, `significance`) and the test that confirms it."""
    return {
        "reliability": str(Level.LOW),
        "reason": reason,
        "value": value,
        "would_be": str(would_be),
        "significance": significance,
        "confirm": confirm,
    }


def clinvar_claim(
    *,
    variation_id: int,
    clnsig: str,
    clnrevstat: str,
    condition: str | None,
    two_copies: str | None = None,
    drugs: Sequence[str] = (),
    disputed: str | None = None,
) -> str:
    """The claim JSON of a ClinVar germline statement (schema `CLAIM_SCHEMA`);
    `two_copies` are the diseases that need two on a row about one (`Heading`), and `drugs`
    those it is about, as a gene result of PharmCAT's has them; `disputed` is the grade's."""
    return json.dumps(
        {
            "schema": CLAIM_SCHEMA,
            "type": "clinvar_germline",
            "classification": clnsig,
            "review_status": clnrevstat,
            "condition": condition,
            "variation_id": variation_id,
            **({TWO_COPIES: two_copies} if two_copies else {}),
            **({"drugs": [{"drug": d} for d in drugs]} if drugs else {}),
            **({"disputed": disputed} if disputed else {}),
        }
    )


def clinvar_statement(
    run_id: str,
    *,
    variation_id: int,
    vid: str,
    gene: str,
    clnsig: str,
    clnrevstat: str,
    condition: str,
    consequence: str,
    grade: ValidityGrade,
    source_version: str,
    lists: Mapping[str, GeneList],
    cpic_levels: Mapping[tuple[str, str], str] | None = None,
    rcv: str = "",
    dosage: str | None = None,
) -> Fields:
    """One ClinVar statement row, `clinvar:<variation_id>`, or `clinvar:<variation_id>:<rcv>`
    for ClinVar's class of one disease beside the record's own row (`Claim.rcv`); an unmapped CLNSIG's alert
    joins the reason, and so does why a loss of function is not ACMG SF's
    (`sf_loss_note`) and what CFTR's 5T means (`CFTR_5T_NOTE`)
    or one copy (`dosage`) of Factor V Leiden (`FACTOR_V_LEIDEN_NOTE`). `actionable` is a finding ACMG SF v3.3 would report
    (`evidence.clinvar.sf_actionable`, from the grade's kind and topic and the claim's
    molecular `consequence`), or a drug_response claim that is a finding and whose gene a drug its condition names
    pairs with at CPIC level A or B (`cpic_levels`, `evidence.pgx.drug_row_actionable`, the rule of ClinPGx's rows too)."""
    loss = sf_loss_note(
        clnsig=clnsig, gene=gene, kind=grade.kind, consequence=consequence
    )
    carried_5t = variation_id == CFTR_5T and grade.kind is Kind.FINDING
    leiden = variation_id == FACTOR_V_LEIDEN and grade.topic is Topic.RISKS
    notes = (
        grade.reason,
        grade.alert,
        loss,
        CFTR_5T_NOTE if carried_5t else None,
        FACTOR_V_LEIDEN_NOTE if leiden and dosage == "1" else None,
    )
    reason = "; ".join(r for r in notes if r) or None
    heading = grade.heading or Heading(condition, None)
    actionable = sf_actionable(
        clnsig=clnsig,
        gene=gene,
        lists=dict(lists),
        kind=grade.kind,
        topic=grade.topic,
        vid=vid,
        consequence=consequence,
    ) or (
        clnsig_class(clnsig) == "drug_response"
        and drug_row_actionable(
            gene, condition, cpic_levels or {}, finding=grade.kind is Kind.FINDING
        )
    )
    return {
        "run_id": run_id,
        "statement_id": f"clinvar:{variation_id}" + (f":{rcv}" if rcv else ""),
        "kind": str(grade.kind),
        "vid": vid,
        "gene": gene,
        "claim": clinvar_claim(
            variation_id=variation_id,
            clnsig=clnsig,
            clnrevstat=clnrevstat,
            condition=heading.one,
            two_copies=heading.two,
            drugs=grade.drugs,
            disputed=grade.disputed,
        ),
        "validity": None if grade.level is None else str(grade.level),
        "source_level": grade.source_level,
        "reason": reason,
        "effect": None,
        "actionable": actionable,
        "topic": None if grade.topic is None else str(grade.topic),
        "source": "clinvar",
        "source_id": str(variation_id),
        "source_version": source_version,
        "points": None,
    }


def call_row(run_id: str, vid: str, called: Called, reliability: Reliability) -> Fields:
    """The user's call at `vid` with its grade, as a row; the store keeps the first call
    written at a vid (`write_collected`)."""
    return {
        "run_id": run_id,
        "vid": vid,
        "gt": called.gt,
        "dosage": called.dosage,
        "p_wrong": reliability.p_wrong,
        "p_wrong_lo": None
        if reliability.p_wrong_ci is None
        else reliability.p_wrong_ci[0],
        "p_wrong_hi": None
        if reliability.p_wrong_ci is None
        else reliability.p_wrong_ci[1],
        "level": str(reliability.level),
        "gq": called.gq,
        "dp": called.dp,
        "ad": None if called.ad is None else list(called.ad),
        "vaf": called.vaf,
        "row_type": str(called.row_type),
        "flags": list(reliability.flags),
        "warnings": list(reliability.warnings),
    }


_SHOWN = {Validity.STRONG, Validity.MODERATE}  # what the default view shows
_WEAKER = {Validity.STRONG: Validity.MODERATE, Validity.MODERATE: Validity.LIMITED}


def grade_claim(
    claim: Claim, called: Called, ctx: RunContext, faf_grpmax: float | None
) -> ValidityGrade:
    """One claim graded on the user's call: on the ClinGen curation of its own disease,
    else the gene-level `ctx.gene_level` (`match_curation`), with gnomAD's filtering allele
    frequency at its vid; `ctx.haploid` takes the claim's GRCh38 locus. A validity GenCC
    gave is named so in the reasons (`ctx.validity_source`); a drug_response claim names
    the ClinPGx annotation at its own allele (`ctx.clinpgx`) or its gene's call
    (`ctx.gene_calls`). One copy is placed by the inheritance of the claim's own diseases
    (`disease.dominance`, on `ctx.diseases`; a recessive one that outweighs a bad rating)
    before its gene's: a truncating variant is a dominant disease's risk only where ClinGen
    scores one lost copy as enough, or its curation says so (`ScreenGene.one_is_enough`: IFT140,
    BR-275), or an expert panel classified it (3 stars, PIK3R1's 16;
    design decision, 2026-12-27; `clinvar.placement` says where ClinGen's score is enough
    whatever the record names). SCN4A's periodic paralysis is a gain of function, and a
    submitter files a recessive loss of function under it (ClinVar 2133553)."""
    at = ctx.clinpgx.get(claim.vid, ())
    found = on_the_medicine(at, claim.gene, claim.condition)
    named = parse_clndisdb(claim.disease_ids)
    known = ctx.diseases.get(claim.gene, [])
    # ClinGen's alone: in a gene it does not curate, `ctx.curations` holds GenCC's.
    by_gencc = claim.gene in ctx.validity_source
    rated = [] if by_gencc else ctx.curations.get(claim.gene, [])
    dominant = dominance(named, claim.condition, known, rated)
    loses = truncates(claim.consequence)
    screened = load_screen_genes().get(claim.gene)
    counts = screened is not None and screened.truncation_is_enough
    scored = claim.gene in ctx.haploinsufficient
    enough = dominant_names(rated) if scored or counts else None
    if loses and enough is None and stars(claim.clnrevstat) < 3:
        dominant = replace(dominant, only=False)
    inheritance = ctx.inheritance.get(claim.gene)
    # In a recessive gene the risk of one copy is this table's word alone (IFT140), so there
    # submitters who all say recessive are enough to keep its other diseases apart (BR-282).
    listed_here = counts and gene_mode(claim.gene, ctx.lists, inheritance) == "AR"
    two = two_copy_names(
        named,
        claim.condition,
        rated,
        ctx.submissions.get(claim.gene, []),
        filings_count=listed_here,
    )
    dominant = replace(
        dominant, enough=enough, scored=scored, loses=loses, recessive=two
    )
    if claim.variation_id == FACTOR_V_LEIDEN:
        inheritance = "AD"  # its thrombophilia's; F5 is in no list and not in CGD
    curation = match_curation(
        claim.gene,
        named,
        ctx.curations,
        ctx.gene_level.get(claim.gene),
        known,
        claim.condition,
        carrier=claim.gene in carrier_genes(ctx.lists),
    )
    if curation.note:  # it names the badly rated disease already
        dominant = replace(dominant, passed=())
    graded = partial(
        grade_clinvar,
        clnsig=claim.clnsig,
        clnrevstat=claim.clnrevstat,
        gene=claim.gene,
        validity_source=ctx.validity_source.get(claim.gene),
        validity_note=curation.note,
        lists=dict(ctx.lists),
        faf_grpmax=faf_grpmax,
        vid=claim.vid,
        ba1_exceptions=ctx.ba1_exceptions,
        dosage=called.dosage,
        grading=ctx.grading,
        inheritance="AR" if curation.recessive else inheritance,
        male=ctx.male,
        haploid=ctx.haploid(claim.chrom, claim.pos),
        clinpgx={claim.vid: in_words(found)} if found else {},
        clinpgx_apart="" if found else in_words(at, genes=True),
        gene_calls=ctx.gene_calls,
        dominance=dominant,
        condition=claim.condition,
    )
    grade = graded(
        gene_validity=curation.classification, validity_matched=curation.matched
    )
    held = curation.disputed
    carried = called.dosage in ("1", "2") and clnsig_class(claim.clnsig) == "pathogenic"
    # Only the gene's rating holds it back: not its frequency, nor too little review.
    if (
        held
        and carried
        and grade.level not in _SHOWN
        and graded(gene_validity=held.level, validity_matched=True).level in _SHOWN
    ):
        one = called.dosage == "1" and not ctx.haploid(claim.chrom, claim.pos)
        notes = (
            [held.note, DISPUTED_ONE_COPY] if one and held.recessive else [held.note]
        )
        grade = replace(grade, disputed="; ".join(notes))
    if curation.general and grade.level:
        grade = replace(grade, level=_WEAKER.get(grade.level, grade.level))
    if claim.gene == "DPYD":
        grade = dpyd_grade(
            grade,
            clnsig=claim.clnsig,
            consequence=claim.consequence,
            vid=claim.vid,
            dosage=called.dosage,
        )
    # A class of one disease beside a drug class (`Claim.rcv`) that few laboratories stand behind.
    unreviewed = claim.rcv and stars(claim.clnrevstat) < 2
    if unreviewed and called.dosage in ("1", "2"):
        reason = "; ".join(filter(None, (UNREVIEWED_DISEASE, grade.reason)))
        kept = replace(grade, reason=reason, copies=None, heading=None)
        return replace(kept, kind=Kind.UNASSESSED, topic=grade.topic or Topic.RISKS)
    return grade


@dataclass(frozen=True)
class ClaimsSource:
    """The genome-wide claims of one ClinVar GRCh38 release (`claims`, for its accounting),
    each with the user's call from our own gVCF (`genotype.gvcf.calls_at`) or, on chrM,
    from mutserve (`genokeeper.mito`), and its grade (`graded`, one per claim)."""

    claims: ClaimSet
    graded: Sequence[tuple[Claim, Called, Reliability]]
    tool: str = CLAIMS_TOOL

    def collect(self, ctx: RunContext) -> Collected:
        """Each claim's variant, call and ClinVar statement, graded by `grade_claim` (one
        `ctx.faf` lookup over the claims' vids; no frequency when the table lacks the
        vid)."""
        faf = ctx.faf.lookup([claim.vid for claim, _, _ in self.graded])
        rows: list[Row] = []
        for claim, called, reliability in self.graded:
            grade = grade_claim(claim, called, ctx, faf.get(claim.vid))
            variant: Fields = {
                "run_id": ctx.run_id,
                "vid": claim.vid,
                "rsid": claim.rsid,
            }
            statement = clinvar_statement(
                ctx.run_id,
                variation_id=claim.variation_id,
                vid=claim.vid,
                gene=claim.gene,
                clnsig=claim.clnsig,
                clnrevstat=claim.clnrevstat,
                condition=claim.condition,
                consequence=claim.consequence,
                grade=grade,
                source_version=ctx.source_version,
                lists=ctx.lists,
                cpic_levels=ctx.cpic_levels,
                rcv=claim.rcv,
                dosage=called.dosage,
            )
            rows.append(
                Row(
                    variant,
                    call_row(ctx.run_id, claim.vid, called, reliability),
                    statement,
                    inheritance=grade.inheritance,
                    copies=grade.copies,
                    truncates=truncates(claim.consequence),
                )
            )
        return Collected(
            tool=self.tool,
            rows=rows,
            extra={},
            input_rows=self.claims.input_rows,
            dropped=self.claims.dropped,
        )
