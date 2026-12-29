"""PharmGKB's clinical annotations as a source (`PharmGkbSource`): each annotation located
at its allele (`evidence.pharmgkb.locate`), graded on the user's call there, under drugs
(track design, slice 1b, "PharmGKB clinical annotations").

The genotype the source's own text calls less favourable is a finding, the reference
homozygote's too, and a more favourable one a non-finding (`evidence.pharmgkb.directions`);
where the text is not read by that rule or not kept, or the call is not two copies of the
annotation's alleles, the claim is unassessed and says which (`not_concluded`), as it is at an unknown genotype; validity is strong for level 1B and moderate for 2A
and 2B (ClinPGx's own words; A3s); `actionable` only for a finding in a gene and drug that are a CPIC level A or B pair
(`evidence.pgx.drug_row_actionable`, ClinVar's drug rows follow it), and never where one of the annotation's own texts says CPIC or DPWG gives no
recommendation (`evidence.pharmgkb.says_no_recommendation`): a typical pair or an unassessed one tells the prescriber nothing.

Built with `tool=PHARMGKB_RESEARCH_TOOL` over the level-3 annotations
(`ClinicalAnnotations.research`; slice 3f, "Research layers, one predicate"), it writes
`pharmgkb_research:<id>` statements under research: limited, never actionable, with the
reason `RESEARCH_REASON`; the query, the change feed and the dashboard hide them as they hide
GWAS associations (`sources.research.is_research_layer`).

An annotation keyed by star alleles or HLA types in a gene PharmCAT calls is a gene-level
statement (no variant, no call): its genotype is PharmCAT's diplotype, its text the sentence
about the pair, and where no direction is read the reason says "direction unclear" and gives
ClinPGx's level in its own words (`evidence.star_alleles`, BR-231).

The claim holds the annotation's id, gene, categories, phenotypes (as its `condition`) and
drugs; the person's `genotype_label`, its `direction`, the source's `text` for it and
`genotype_share`, how common it is worldwide, expected from the allele's frequency in the
HGDP+1kGP panel (null where the panel has none). No dosing text reaches the store:
`evidence.pharmgkb` keeps no text or item that speaks of a dose.
"""

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from genokeeper.evidence.pgx import drug_row_actionable, unresolved
from genokeeper.evidence.pharmgkb import (
    LESS,
    LEVEL_WORDS,
    Annotation,
    genotype_label,
    says_no_recommendation,
    validity,
)
from genokeeper.evidence.star_alleles import alleles, read_pair, unclassified, unread
from genokeeper.genotype.gvcf import Allele, Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.pgx.hla import agree_on
from genokeeper.pgx.outside import OutsideCall
from genokeeper.pgx.pharmcat import GeneResult
from genokeeper.sources import Collected, Fields, Row, RunContext, panel
from genokeeper.store.db import Kind, Topic
from genokeeper.variants.key import make_vid

PHARMGKB_TOOL = "pharmgkb"
PHARMGKB_RESEARCH_TOOL = "pharmgkb_research"
RESEARCH_REASON = "one study or an unconfirmed association"
# Why an annotation at a known genotype is unassessed.
DIRECTION_UNREAD = (
    "ClinPGx's text gives no direction for this genotype that a rule reads"
)
NO_LABEL = "the call is not two copies of the two alleles ClinPGx's texts are about"
NO_TEXT = (
    "ClinPGx's text for this genotype is missing, or is about an amount of the drug, which"
    " is not kept here"
)
# Why an annotation keyed by alleles is unassessed on a diplotype, or not a finding.
NO_DIPLOTYPE = "direction unclear: PharmCAT gives no single diplotype with a phenotype for this gene"
NO_PAIR_TEXT = "direction unclear: none of the ClinPGx sentences read is about your pair of alleles"
TEXT_NOT_READ = (
    "direction unclear: genokeeper has not read this ClinPGx annotation's texts for pairs"
    " of alleles (or one of them is new, changed or speaks of a dose); read it at the source"
)
ALLELE_NO_CLASS = (
    "direction unclear: ClinPGx's sentences speak of an allele's function, and CPIC gives none"
    " (unknown or uncertain function) for one of your two alleles"
)
PAIR_NO_DIRECTION = (
    "direction unclear: ClinPGx's sentences for your pair do not say the result is better or"
    " worse (they are about how the drug is handled, or give both)"
)
HLA_CALLERS_DIFFER = "direction unclear: the two HLA callers do not agree on the type ClinPGx's text is about"
NOT_CARRIED = (
    "you do not carry the HLA type ClinPGx's text is about, as PharmCAT was given it"
)
NOT_CONCLUDED = (
    DIRECTION_UNREAD,
    NO_LABEL,
    NO_TEXT,
    NO_DIPLOTYPE,
    NO_PAIR_TEXT,
    TEXT_NOT_READ,
    ALLELE_NO_CLASS,
    PAIR_NO_DIRECTION,
    HLA_CALLERS_DIFFER,
)


def genotype_share(frequency: float | None, dosage: str) -> float | None:
    """The share of people expected to hold `dosage` copies of an allele of `frequency`
    (Hardy-Weinberg)."""
    if frequency is None:
        return None
    other = 1 - frequency
    shares = {"0": other**2, "1": 2 * frequency * other, "2": frequency**2}
    return round(shares[dosage], 3) if dosage in shares else None


def pharmgkb_claim(
    annotation: Annotation,
    genotype: str | None,
    share: float | None,
    direction: str | None,
    text: str | None,
) -> str:
    """The claim JSON of an annotation (schema `genomelab.claim/1`, type
    `pharmgkb_clinical_annotation`) for the person's `genotype` (`genotype_label`: `AG`, or
    a diplotype `*4/*6`), which `share` of people hold, with the source's `direction` and
    `text` for it."""
    return json.dumps(
        {
            "schema": panel.CLAIM_SCHEMA,
            "type": "pharmgkb_clinical_annotation",
            "annotation_id": annotation.annotation_id,
            "gene": annotation.gene,
            "category": "; ".join(annotation.categories) or None,
            "condition": "; ".join(annotation.phenotypes) or None,
            "drugs": [{"drug": drug} for drug in annotation.drugs],
            "genotype_label": genotype,
            "direction": direction,
            "text": text,
            "genotype_share": share,
        },
        ensure_ascii=False,
    )


def not_concluded(annotation: Annotation, genotype: str | None) -> str | None:
    """Why `annotation` gives no verdict on a known call's `genotype`; None where it does."""
    if genotype is None:
        return NO_LABEL
    if genotype in annotation.directions:
        return None
    return DIRECTION_UNREAD if genotype in annotation.texts else NO_TEXT


def direction_kind(direction: str | None) -> Kind:
    """The kind a genotype's direction gives: none where the source's text is not read."""
    if direction is None:
        return Kind.UNASSESSED
    return Kind.FINDING if direction == LESS else Kind.NON_FINDING


def _pair_reading(
    annotation: Annotation, result: GeneResult, outside: OutsideCall | None
) -> tuple[Kind, str | None, str | None, str | None]:
    """The kind, direction, text and why-not of an annotation keyed by alleles on PharmCAT's
    diplotype for its gene (`evidence.star_alleles`). An HLA type that no sentence is about is
    not carried: a non-finding."""
    diplotype = result.diplotype or ""
    if unresolved(result, outside) or " or " in diplotype or not result.phenotype:
        return Kind.UNASSESSED, None, None, NO_DIPLOTYPE
    if unread(annotation):
        # one reason, whether a dose took one of its texts or all of them
        return Kind.UNASSESSED, None, None, TEXT_NOT_READ
    if not annotation.texts:
        return Kind.UNASSESSED, None, None, NO_TEXT
    hla = annotation.gene.startswith("HLA-")
    if hla and not (outside and agree_on(outside.callers, alleles(annotation))):
        # OptiType's diplotype alone is not a verdict on a type the callers need not agree on
        return Kind.UNASSESSED, None, None, HLA_CALLERS_DIFFER
    first, second = diplotype.split("/")
    if unclassified(annotation, (first, second)):
        return Kind.UNASSESSED, None, None, ALLELE_NO_CLASS
    reading = read_pair(annotation, (first, second))
    if reading is None:
        if hla:
            return Kind.NON_FINDING, None, None, NOT_CARRIED
        return Kind.UNASSESSED, None, None, NO_PAIR_TEXT
    why = None if reading.direction else PAIR_NO_DIRECTION
    return direction_kind(reading.direction), reading.direction, reading.text, why


@dataclass(frozen=True)
class PharmGkbSource:
    """The located annotations, each with its allele (normalised GRCh38), the user's call
    there and its grade; the download's rows and where the rest went; the download's
    CREATED date, the statements' source version; the ALTs' frequencies in the panel; and the
    annotations keyed by alleles, each with PharmCAT's result for its gene and the outside
    call it took (`star`); and, by annotation id, the note of one that stands beside
    PharmCAT's result on its drug for another gene (`beside`)."""

    located: Sequence[tuple[Annotation, Allele, Called, Reliability]]
    input_rows: int
    dropped: Mapping[str, int]
    version: str
    tool: str = PHARMGKB_TOOL
    frequencies: Mapping[Allele, float] = field(default_factory=dict)
    star: Sequence[tuple[Annotation, GeneResult, OutsideCall | None]] = ()
    beside: Mapping[str, str] = field(default_factory=dict)

    def _statement(
        self,
        ctx: RunContext,
        annotation: Annotation,
        kind: Kind,
        vid: str | None,
        claim: str,
        reasons: Sequence[str],
    ) -> Fields:
        from genokeeper.sources.research import is_research_layer  # it imports this

        research = is_research_layer(self.tool)
        return {
            "run_id": ctx.run_id,
            "statement_id": f"{self.tool}:{annotation.annotation_id}",
            "kind": str(kind),
            "vid": vid,
            "gene": annotation.gene,
            "claim": claim,
            "validity": str(validity(annotation.level)),
            "source_level": f"ClinPGx level {annotation.level}",
            "reason": "; ".join(reasons) or None,
            "effect": None,
            "actionable": not research
            and drug_row_actionable(
                annotation.gene,
                "; ".join(annotation.drugs),
                ctx.cpic_levels,
                finding=kind is Kind.FINDING,
                no_recommendation=says_no_recommendation(annotation),
            ),
            "topic": str(Topic.RESEARCH if research else Topic.DRUGS),
            "source": self.tool,
            "source_id": annotation.annotation_id,
            "source_version": self.version,
            "points": None,
            "exclusion": False,
        }

    def _beside(self, annotation: Annotation) -> list[str]:
        note = self.beside.get(annotation.annotation_id)
        return [] if note is None else [note]

    def collect(self, ctx: RunContext) -> Collected:
        """One variant, call and statement per located annotation, and a gene-level
        statement (no variant, no call) per annotation keyed by alleles."""
        from genokeeper.sources.research import is_research_layer  # it imports this

        rows: list[Row] = []
        research = is_research_layer(self.tool)
        for annotation, allele, called, reliability in self.located:
            vid = make_vid(*allele)
            genotype = genotype_label(allele[2], allele[3], called.gt, called.dosage)
            direction = annotation.directions.get(genotype or "")
            share = None
            if genotype is not None:
                share = genotype_share(self.frequencies.get(allele), called.dosage)
            why = None
            if called.dosage != "unknown":
                why = not_concluded(annotation, genotype)
            reasons = [RESEARCH_REASON] * research + ([] if why is None else [why])
            reasons += self._beside(annotation)
            claim = pharmgkb_claim(
                annotation,
                genotype,
                share,
                direction,
                annotation.texts.get(genotype or ""),
            )
            statement = self._statement(
                ctx, annotation, direction_kind(direction), vid, claim, reasons
            )
            variant: Fields = {
                "run_id": ctx.run_id,
                "vid": vid,
                "rsid": annotation.variant,
            }
            call = panel.call_row(ctx.run_id, vid, called, reliability)
            rows.append(Row(variant, call, statement))
        for annotation, result, outside in self.star:
            kind, direction, text, why = _pair_reading(annotation, result, outside)
            claim = pharmgkb_claim(annotation, result.diplotype, None, direction, text)
            level = f"ClinPGx level {annotation.level}: {LEVEL_WORDS[annotation.level]}"
            reasons = [level] if why is None else [why, level]
            reasons += self._beside(annotation)
            statement = self._statement(ctx, annotation, kind, None, claim, reasons)
            rows.append(Row(None, None, statement))
        return Collected(
            tool=self.tool,
            rows=rows,
            extra={},
            input_rows=self.input_rows,
            dropped=dict(self.dropped),
        )
