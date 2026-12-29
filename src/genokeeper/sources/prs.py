"""Polygenic scores and APOE as a source (`PrsSource`; track design, slice 1d, "Findings").

Each chosen score is one statement with neither vid nor gene (`pgsc_calc:<PGS ID>`): a
finding with its percentile, decile, Z and `Z_norm2` against the population pgsc_calc finds
the user closest to, in `effect.score` beside a null relative and absolute effect (a Z is
no odds ratio, and the order would rank it as one). The decile is what the user is shown
(slice 3f, "PGS"; `DECILE_REASON` in a scored statement's reasons); the percentile stays
for the change feed. Its validity is moderate with a PGS Catalog evaluation in
that population and limited otherwise, or when pgsc_calc assigned the population with low
confidence. A score our target matches below `MIN_OVERLAP` of its variants is unassessed,
its reason the rate, and what pgsc_calc computed is kept in the claim's `WITHHELD` list
for the agent (`sources.withheld`); one pgsc_calc gave no percentile at a passing rate is
unassessed for that reason. A score for one sex (`Score.sex`) is unassessed as not applicable
to the other, and as undetermined where the run cannot tell (`sex.score_sex`), with no
percentile kept in either case. A weak score (slice 3g) adds `WEAK_REASON`, scored or not, and a
scored one its `Score.caution` last; one for what a laboratory measures in blood
(`Score.lab_test`) opens with `LAB_MARK`. One whose heaviest variant pgsc_calc never reads says
so, with the share of the weight it holds (`Score.heaviest_unread`, BR-268). A score whose
scoring file pgsc_calc cannot read (`faults`) is unassessed alone, saying what is wrong with it.

A research score (`ResearchScoreSource`, a research layer: `sources.research`) is one
`pgsc_calc:research:<PGS ID>` statement, limited and under the research topic, whatever its
overlap (given first in its reason): nothing is hidden from the agent, and its reliability
is stated. If the research run failed, every research score is unassessed, saying what
failed.

APOE is one gene-level statement (`apoe:APOE`, gene APOE, under risks) from our calls at
the ClinVar claims of rs429358 C and rs7412 T, with a gene call (the diplotype, at the
weaker call's level). Its validity is the weaker of the two SNPs' ClinVar grades, each
SNP's strongest claim first (builder's call), drug-response claims left out: a SNP with
only those does not limit it. An unknown call, or a double heterozygote no read phased,
leaves it unassessed with its reason; a release without a claim at either SNP, or with
drug-response claims only, drops it, counted as `apoe_no_clinvar_claim`.
"""

import json
import math
import re
import textwrap
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from genokeeper.evidence.clinvar import clnsig_class
from genokeeper.genotype.gvcf import Allele, Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.panel.build import Claim
from genokeeper.phasing import Phase
from genokeeper.prs.pgsc import (
    APOE_E2,
    APOE_E4,
    MIN_OVERLAP,
    PGSC_CALC_VERSION,
    ScoreResult,
    apoe_genotype,
)
from genokeeper.prs.scores import MIXED, ResearchScore, Score
from genokeeper.sex import Sex
from genokeeper.sources import Collected, Fields, Row, RunContext
from genokeeper.sources.panel import (
    CLAIM_SCHEMA,
    WITHHELD,
    grade_claim,
    withheld_entry,
)
from genokeeper.store.db import Kind, Level, Topic, Validity

PRS_TOOL = "pgsc_calc"
PRS_RESEARCH_TOOL = "pgsc_calc_research"
RESEARCH_SOURCE_LEVEL = (
    "research score: outside the chosen set (not reviewed, or not passing the selection"
    " rule)"
)
RESEARCH_REASON = (
    "this score says little about one person: it is outside the chosen set and is"
    " shown for research only"
)
WITHHELD_SIGNIFICANCE = (
    "Too few of the score's variants matched for its decile to be reliable."
)
DECILE_REASON = (
    "shown in deciles: one genome's score is less precise than its percentile"
    " (Ding et al., Nat Genet 2022)"
)
APOE_DROPPED = "apoe_no_clinvar_claim"
_SNPS = {APOE_E4: "rs429358", APOE_E2: "rs7412"}
_STRENGTH = {
    Validity.CONFLICTING: 0,
    Validity.LIMITED: 1,
    Validity.MODERATE: 2,
    Validity.STRONG: 3,
}
_LEVEL = {Level.LOW: 0, Level.MEDIUM: 1, Level.HIGH: 2}
WEAK_REASON = (
    "weak predictive power: the score explains little of the differences between people,"
    " so the percentile says little about this one person"
)

LAB_MARK = (
    "not a blood test: nobody has measured this in your blood. This is a guess from DNA"
    " about how people with similar variants differ on average. Your own value can be"
    " anything, and only a laboratory can tell it"
)

SEX_UNDETERMINED = (
    "sex undetermined: this score is for one sex, and the sex chromosomes do not clearly"
    " show the run's or were not measured (see the sex-chromosome dosage)"
)
_FOR = {"male": "men", "female": "women"}


def _wrong_sex(score: Score, sex: Sex | None) -> str | None:
    """Why a score for one sex says nothing of this sample; None where it does."""
    if score.sex is None or score.sex == sex:
        return None
    if sex is None:
        return SEX_UNDETERMINED
    return f"not applicable: this score is for {_FOR[score.sex]}, and the run's sex is {sex}"


def _unreadable(fault: str) -> str:
    fault = textwrap.shorten(fault, 120, placeholder="...")  # it can quote the file
    return f"the scoring program cannot read this score's file ({fault})"


def _measured(score: Score) -> list[str]:
    """What tells more than the score, for a row without a result."""
    return [r for r in (LAB_MARK if score.lab_test else None, score.exact_test) if r]


def _heaviest(score: Score) -> str | None:
    if score.heaviest_unread is None:
        return None
    return (
        f"its heaviest variant was not read, {score.heaviest_unread}% of the score's"
        " weight (squared weights), so it can tell less here than where it was tested"
    )


def decile(percentile: float) -> int:
    """The decile (1..10) a percentile (0..100) falls in; 100 is the tenth."""
    return min(10, math.floor(percentile / 10) + 1)


def _mostly_built_on(score: Score, population: str) -> bool:
    """Whether half or more of the GWAS or development sample is of `population`, by the
    catalog's codes (`development_ancestry`)."""
    code = {"CSA": "SAS", "MID": "GME"}.get(population, population)
    shares = re.findall(rf"\b{code} ([\d.]+)%", score.development_ancestry)
    return any(float(share) >= 50 for share in shares)


def prs_validity(score: Score, result: ScoreResult) -> tuple[Validity, str | None]:
    """Moderate when the score has a PGS Catalog evaluation in the population pgsc_calc
    finds the user closest to, assigned with confidence; limited, with why, otherwise."""
    if result.population not in score.evaluation_ancestry:
        # Of the evaluations listed, not of the catalog: it may hold one this list leaves out.
        known = sorted(score.evaluation_ancestry - {MIXED})
        there = (
            "the ancestry it was mostly built on"
            if _mostly_built_on(score, result.population)
            else "where it is likely less accurate"
        )
        uncounted = "".join(
            f"; the one in {group} does not count for the grade: {why}"
            for _, group, why in score.uncounted_evaluations
            if group == result.population
        )
        if not score.evaluations:
            return Validity.LIMITED, (
                "no evaluation listed for it counts for the grade, and"
                f" {result.population} is {there}{uncounted}"
            )
        return Validity.LIMITED, (
            f"the evaluations listed for it are in {', '.join(known)}, none in"
            f" {result.population}, {there}{uncounted}"
            if known
            else "the evaluations listed for it are in samples of mixed ancestry, none in"
            f" {result.population} alone{uncounted}"
        )
    if result.low_confidence:
        return Validity.LIMITED, (
            f"closest population {result.population} assigned with low confidence"
        )
    return Validity.MODERATE, None


def _score_effect(result: ScoreResult, scored: bool) -> dict[str, object]:
    """The statement's effect: a null relative and absolute effect, and the score, whose
    values are null unless `scored`."""
    return {
        "relative": None,
        "absolute": None,
        "score": {
            "percentile": result.percentile if scored else None,
            "z": result.z if scored else None,
            "population": result.population,
            "match_rate": result.match_rate,
            "z_norm2": result.z_norm2 if scored else None,
            "decile": decile(result.percentile)
            if scored and result.percentile is not None
            else None,
        },
    }


def _claim(score: Score) -> Fields:
    return {
        "schema": CLAIM_SCHEMA,
        "type": "pgs",
        "pgs_id": score.pgs_id,
        "condition": score.condition,
        "trait_efo": score.trait_efo,
        "publication": score.publication,
        "development_ancestry": score.development_ancestry,
        "evaluations": [list(e) for e in score.evaluations],
        "licence": score.licence,
        "weak": score.weak,
        "unfavourable": "low" if score.low_unfavourable else None,
        **({} if score.sex is None else {"sex": score.sex}),
        **({"lab_test": True} if score.lab_test else {}),
    }


def _statement(
    ctx: RunContext,
    score: Score,
    claim: Fields,
    validity: Validity,
    reasons: Sequence[str],
    effect: str | None,
    kind: Kind = Kind.UNASSESSED,
) -> Row:
    statement: Fields = {
        "run_id": ctx.run_id,
        "statement_id": f"{PRS_TOOL}:{score.pgs_id}",
        "kind": str(kind),
        "vid": None,
        "gene": None,
        "claim": json.dumps(claim, ensure_ascii=False),
        "validity": str(validity),
        "source_level": "PGS Catalog evaluations in "
        + ", ".join(sorted(score.evaluation_ancestry))
        if score.evaluations
        else "no PGS Catalog evaluation that counts",
        "reason": "; ".join(reasons) or None,
        "effect": effect,
        "actionable": False,
        "topic": str(score.topic),
        "source": PRS_TOOL,
        "source_id": score.pgs_id,
        "source_version": PGSC_CALC_VERSION,
        "points": None,
    }
    return Row(None, None, statement)


def _score_row(
    ctx: RunContext, score: Score, result: ScoreResult | str, sex: Sex | None
) -> Row:
    """The statement of `score`: `result` is pgsc_calc's, or its scoring file's fault."""
    wrong_sex = _wrong_sex(score, sex)
    if isinstance(result, str):
        reasons = [wrong_sex] if wrong_sex else [_unreadable(result), *_measured(score)]
        return _statement(ctx, score, _claim(score), Validity.LIMITED, reasons, None)
    validity, why = prs_validity(score, result)
    unscored = wrong_sex or (
        f"score overlap {result.match_rate:.2f}, below {MIN_OVERLAP}"
        if result.match_rate < MIN_OVERLAP
        else "pgsc_calc gave no percentile"
        if result.percentile is None
        else None
    )
    scored = unscored is None
    reasons = [
        r
        for r in (
            LAB_MARK if score.lab_test else None,
            unscored,
            why,
            _heaviest(score),
            None if unscored else DECILE_REASON,
            WEAK_REASON if score.weak else None,
            score.exact_test,
            None if unscored else score.caution,
        )
        if r
    ]
    if wrong_sex:
        reasons = [wrong_sex]
    claim = _claim(score)
    if unscored is not None and wrong_sex is None and result.percentile is not None:
        claim[WITHHELD] = [
            withheld_entry(
                unscored,
                {
                    "decile": decile(result.percentile),
                    "percentile": result.percentile,
                    "match_rate": result.match_rate,
                    "population": result.population,
                },
                would_be=Kind.FINDING,
                significance=WITHHELD_SIGNIFICANCE,
                confirm=None,
            )
        ]
    effect = json.dumps(_score_effect(result, scored))
    kind = Kind.FINDING if scored else Kind.UNASSESSED
    return _statement(ctx, score, claim, validity, reasons, effect, kind)


def _uncomputed(score: ResearchScore, what: str) -> list[str]:
    return [what, *_measured(score), score.why, RESEARCH_REASON]


def _research_row(ctx: RunContext, score: ResearchScore, result: ScoreResult) -> Row:
    scored = result.percentile is not None
    overlap = (
        f"score overlap {result.match_rate:.2f}, below {MIN_OVERLAP}"
        if result.match_rate < MIN_OVERLAP
        else None
    )
    reasons = [
        r
        for r in (
            LAB_MARK if score.lab_test else None,
            overlap,
            None if scored else "pgsc_calc gave no percentile",
            prs_validity(score, result)[1],
            _heaviest(score),
            score.why,
            score.exact_test,
            DECILE_REASON if scored else None,
            RESEARCH_REASON,
        )
        if r
    ]
    return _research_statement(
        ctx,
        score,
        Kind.FINDING if scored else Kind.UNASSESSED,
        reasons,
        json.dumps(_score_effect(result, scored)),
    )


def _research_statement(
    ctx: RunContext,
    score: ResearchScore,
    kind: Kind,
    reasons: Sequence[str],
    effect: str | None,
) -> Row:
    claim = {
        "schema": CLAIM_SCHEMA,
        "type": "pgs_research",
        "pgs_id": score.pgs_id,
        "condition": score.condition,
        "trait_efo": score.trait_efo,
        "publication": score.publication,
        "development_ancestry": score.development_ancestry,
        "evaluations": [list(e) for e in score.evaluations],
        "licence": score.licence,
        "why": score.why,
        **({"unfavourable": "low"} if score.low_unfavourable else {}),
        **({} if score.sex is None else {"sex": score.sex}),
        **({"lab_test": True} if score.lab_test else {}),
    }
    statement: Fields = {
        "run_id": ctx.run_id,
        "statement_id": f"{PRS_TOOL}:research:{score.pgs_id}",
        "kind": str(kind),
        "vid": None,
        "gene": None,
        "claim": json.dumps(claim, ensure_ascii=False),
        "validity": str(Validity.LIMITED),
        "source_level": RESEARCH_SOURCE_LEVEL,
        "reason": "; ".join(reasons),
        "effect": effect,
        "actionable": False,
        "topic": str(Topic.RESEARCH),
        "source": PRS_RESEARCH_TOOL,
        "source_id": score.pgs_id,
        "source_version": PGSC_CALC_VERSION,
        "points": None,
    }
    return Row(None, None, statement)


@dataclass(frozen=True)
class ResearchScoreSource:
    """pgsc_calc's result for each research score (`pgsc.parse_results`, pgs_id -> result),
    or what failed of the research run (`failed`, one line): then every score is unassessed.
    `faults`: the scores whose file cannot be read, with why. `sex`: `sex.score_sex`'s."""

    scores: Sequence[ResearchScore]
    results: Mapping[str, ScoreResult]
    failed: str | None = None
    sex: Sex | None = None
    faults: Mapping[str, str] = field(default_factory=dict)
    tool: str = PRS_RESEARCH_TOOL

    def _row(self, ctx: RunContext, score: ResearchScore) -> Row:
        if self.failed is not None:
            why = _uncomputed(score, f"research run failed: {self.failed}")
        elif wrong_sex := _wrong_sex(score, self.sex):
            why = [wrong_sex]
        elif fault := self.faults.get(score.pgs_id):
            why = _uncomputed(score, _unreadable(fault))
        else:
            return _research_row(ctx, score, self.results[score.pgs_id])
        return _research_statement(ctx, score, Kind.UNASSESSED, why, None)

    def collect(self, ctx: RunContext) -> Collected:
        """One statement per research score."""
        rows = [self._row(ctx, score) for score in self.scores]
        return Collected(
            tool=self.tool, rows=rows, extra={}, input_rows=len(rows), dropped={}
        )


@dataclass(frozen=True)
class PrsSource:
    """pgsc_calc's result for each chosen score (`pgsc.parse_results`, pgs_id -> result,
    one for every score), and APOE: the graded ClinVar claims at its two SNPs (`apoe`, as
    the run grades every claim) and the read-backed phase of a double heterozygote.
    `faults`: the scores with no result because their file cannot be read, with why.
    `sex`: `sex.score_sex`'s."""

    scores: Sequence[Score]
    results: Mapping[str, ScoreResult]
    apoe: Sequence[tuple[Claim, Called, Reliability]]
    apoe_phase: Phase | None = None
    sex: Sex | None = None
    faults: Mapping[str, str] = field(default_factory=dict)
    tool: str = PRS_TOOL

    def collect(self, ctx: RunContext) -> Collected:
        """One statement per score, and APOE's statement and gene call."""
        found = {**self.results, **self.faults}
        rows = [_score_row(ctx, s, found[s.pgs_id], self.sex) for s in self.scores]
        apoe, gene_calls = self._apoe(ctx)
        return Collected(
            tool=self.tool,
            rows=rows + apoe,
            extra={"gene_call": gene_calls},
            input_rows=len(self.scores) + 1,
            dropped={APOE_DROPPED: 1 - len(apoe)},
        )

    def _apoe(self, ctx: RunContext) -> tuple[list[Row], list[Fields]]:
        at: dict[Allele, list[tuple[Claim, Called, Reliability]]] = {
            snp: [
                g
                for g in self.apoe
                if (g[0].chrom, g[0].pos, g[0].ref, g[0].alt) == snp
            ]
            for snp in _SNPS
        }
        if not all(at.values()):
            return [], []
        faf = ctx.faf.lookup([claim.vid for claim, _, _ in self.apoe])
        # A drug-response record says nothing of the diplotype's disease association.
        disease = {
            snp: [g for g in graded if clnsig_class(g[0].clnsig) != "drug_response"]
            for snp, graded in at.items()
        }
        strongest = {
            snp: max(
                (
                    (grade_claim(claim, called, ctx, faf.get(claim.vid)), claim)
                    for claim, called, _ in graded
                ),
                key=lambda g: -1 if g[0].level is None else _STRENGTH[g[0].level],
            )
            for snp, graded in disease.items()
            if graded
        }
        if not strongest:
            return [], []
        validity = min(
            (g.level or Validity.LIMITED for g, _ in strongest.values()),
            key=_STRENGTH.__getitem__,
        )
        calls = {snp: graded[0][1] for snp, graded in at.items()}
        level = min(
            (graded[0][2].level for graded in at.values()), key=_LEVEL.__getitem__
        )
        diplotype = apoe_genotype(
            {snp: c.dosage for snp, c in calls.items()}, self.apoe_phase
        )
        unknown = [_SNPS[snp] for snp, c in calls.items() if c.dosage == "unknown"]
        reason = None
        if diplotype is None:
            reason = (
                f"genotype unknown at {' and '.join(unknown)}"
                if unknown
                else "ε2/ε4 or ε1/ε3: phase unknown"
            )
        statement: Fields = {
            "run_id": ctx.run_id,
            "statement_id": "apoe:APOE",
            "kind": str(Kind.FINDING if diplotype else Kind.UNASSESSED),
            "vid": None,
            "gene": "APOE",
            "claim": json.dumps(
                {
                    "schema": CLAIM_SCHEMA,
                    "type": "apoe_diplotype",
                    "gene": "APOE",
                    "diplotype": diplotype,
                },
                ensure_ascii=False,
            ),
            "validity": str(validity),
            "source_level": "; ".join(
                f"{_SNPS[snp]} {g.source_level}" for snp, (g, _) in strongest.items()
            ),
            "reason": reason,
            "effect": None,
            "actionable": False,
            "topic": str(Topic.RISKS),
            "source": "clinvar",
            "source_id": ";".join(str(c.variation_id) for _, c in strongest.values()),
            "source_version": ctx.source_version,
            "points": None,
        }
        gene_calls: list[Fields] = []
        if diplotype is not None:
            gene_calls.append(
                {
                    "run_id": ctx.run_id,
                    "gene": "APOE",
                    "diplotype": diplotype,
                    "phenotype": None,
                    "activity_score": None,
                    # The caller's name from before the rename, as the stored runs have it.
                    "callers": json.dumps({"genomelab": diplotype}, ensure_ascii=False),
                    "agreed": None,
                    "level": str(level),
                    "warnings": [],
                }
            )
        return [Row(None, None, statement)], gene_calls
