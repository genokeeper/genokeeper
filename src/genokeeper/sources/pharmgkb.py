"""PharmGKB's clinical annotations as a source (`PharmGkbSource`): each annotation located
at its allele (`evidence.pharmgkb.locate`), graded on the user's call there, under drugs
(track design, slice 1b, "PharmGKB clinical annotations").

The genotype the source's own text calls less favourable is a finding, the reference
homozygote's too, and a more favourable one a non-finding (`evidence.pharmgkb.directions`);
where the text is not read by that rule or not kept, or the call is not two copies of the
annotation's alleles, the claim is unassessed and says which (`not_concluded`), as it is at an unknown genotype; validity is strong for level 1B and moderate for 2A
and 2B (ClinPGx's own words; A3s); `actionable` when one of the annotation's drugs is a CPIC level A or B pair with its
gene (`evidence.pgx.cpic_actionable`).

Built with `tool=PHARMGKB_RESEARCH_TOOL` over the level-3 annotations
(`ClinicalAnnotations.research`; slice 3f, "Research layers, one predicate"), it writes
`pharmgkb_research:<id>` statements under research: limited, never actionable, with the
reason `RESEARCH_REASON`; the query, the change feed and the dashboard hide them as they hide
GWAS associations (`sources.research.is_research_layer`).

The claim holds the annotation's id, gene, categories, phenotypes (as its `condition`) and
drugs; the person's `genotype_label`, its `direction`, the source's `text` for it and
`genotype_share`, how common it is worldwide, expected from the allele's frequency in the
HGDP+1kGP panel (null where the panel has none). No dosing text reaches the store:
`evidence.pharmgkb` keeps no text or item that speaks of a dose.
"""

import json
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from genokeeper.evidence.pgx import cpic_actionable
from genokeeper.evidence.pharmgkb import LESS, Annotation, genotype_label, validity
from genokeeper.genotype.gvcf import Allele, Called
from genokeeper.genotype.reliability import Reliability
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
NOT_CONCLUDED = (DIRECTION_UNREAD, NO_LABEL, NO_TEXT)


def genotype_share(frequency: float | None, dosage: str) -> float | None:
    """The share of people expected to hold `dosage` copies of an allele of `frequency`
    (Hardy-Weinberg)."""
    if frequency is None:
        return None
    other = 1 - frequency
    shares = {"0": other**2, "1": 2 * frequency * other, "2": frequency**2}
    return round(shares[dosage], 3) if dosage in shares else None


def pharmgkb_claim(
    annotation: Annotation, genotype: str | None, share: float | None
) -> str:
    """The claim JSON of an annotation (schema `genomelab.claim/1`, type
    `pharmgkb_clinical_annotation`) for the person's `genotype` (`genotype_label`), which
    `share` of people hold."""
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
            "direction": annotation.directions.get(genotype or ""),
            "text": annotation.texts.get(genotype or ""),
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


@dataclass(frozen=True)
class PharmGkbSource:
    """The located annotations, each with its allele (normalised GRCh38), the user's call
    there and its grade; the download's rows and where the rest went; the download's
    CREATED date, the statements' source version; and the ALTs' frequencies in the panel."""

    located: Sequence[tuple[Annotation, Allele, Called, Reliability]]
    input_rows: int
    dropped: Mapping[str, int]
    version: str
    tool: str = PHARMGKB_TOOL
    frequencies: Mapping[Allele, float] = field(default_factory=dict)

    def collect(self, ctx: RunContext) -> Collected:
        """One variant, call and statement per located annotation."""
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
            statement: Fields = {
                "run_id": ctx.run_id,
                "statement_id": f"{self.tool}:{annotation.annotation_id}",
                "kind": str(direction_kind(direction)),
                "vid": vid,
                "gene": annotation.gene,
                "claim": pharmgkb_claim(annotation, genotype, share),
                "validity": str(validity(annotation.level)),
                "source_level": f"ClinPGx level {annotation.level}",
                "reason": "; ".join(reasons) or None,
                "effect": None,
                "actionable": not research
                and cpic_actionable(
                    annotation.gene, "; ".join(annotation.drugs), ctx.cpic_levels
                ),
                "topic": str(Topic.RESEARCH if research else Topic.DRUGS),
                "source": self.tool,
                "source_id": annotation.annotation_id,
                "source_version": self.version,
                "points": None,
                "exclusion": False,
            }
            variant: Fields = {
                "run_id": ctx.run_id,
                "vid": vid,
                "rsid": annotation.variant,
            }
            call = panel.call_row(ctx.run_id, vid, called, reliability)
            rows.append(Row(variant, call, statement))
        return Collected(
            tool=self.tool,
            rows=rows,
            extra={},
            input_rows=self.input_rows,
            dropped=dict(self.dropped),
        )
