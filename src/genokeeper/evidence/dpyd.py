"""A truncating DPYD variant that PharmCAT does not read, as a result about drugs: at one copy
a finding, at two and at an unknown genotype what each would mean.

DPYD makes DPD, the enzyme that breaks down fluorouracil, capecitabine and tegafur. PharmCAT
reads the 83 variants of CPIC's allele table (`resources/pgx/dpyd_alleles.tsv`) and calls the
gene normal beside any other; the capecitabine label says of its own list that it "is not a
complete listing of all DPYD variants that may result in DPD deficiency".

What the sources say (read 2026-12-29). CPIC's 2017 guideline (PMID 29152729): "Patients who
are heterozygous for DPYD decreased/no function variants demonstrate partial DPD deficiency
and should receive reduced starting doses" (the row gives no dose).
Its allele table names five truncating alleles (c.1905+1G>A, c.1898del, c.295_298del, c.61C>T,
c.1156G>T) and gives each no function; it gives no function to missense alleles as well as
normal function, by lab evidence, so a missense variant's effect cannot be read from its
kind. No source says that a truncating variant outside the table lowers the enzyme: DPWG
(PMID 31745289) gives "no recommendations ... for other variants in DPYD" and notes that
"other variants may influence DPD activity as well"; ClinGen's dosage curation calls DPYD
autosomal recessive (haploinsufficiency score 30, 2018-01-23). So reading a truncating
variant by CPIC's five is our extrapolation: the row is a finding at most moderate, never
actionable, and says CPIC does not name the variant. Any other pathogenic variant keeps
its row and gets one sentence.
"""

import re
from dataclasses import replace
from functools import cache
from importlib.resources import files

from genokeeper.evidence.clinvar import (
    LostCopies,
    ValidityGrade,
    clnsig_class,
    truncates,
)
from genokeeper.store.db import Kind, Topic, Validity

FLUOROPYRIMIDINES = ("fluorouracil", "capecitabine", "tegafur")
# What a person is told to do, and what PharmCAT's normal result did not cover.
ADVICE = (
    "before fluorouracil, capecitabine or tegafur, ask for a DPD test (uracil in blood) or"
    " a specialist; a normal PharmCAT result for DPYD did not look at this variant"
)
ONE_COPY = (
    "this variant truncates DPYD, so one copy is damaged, which can lower the DPD enzyme"
    " that breaks down fluorouracil, capecitabine and tegafur, and a standard dose can be"
    f" dangerous; CPIC's guideline does not name it; {ADVICE}"
)
# A partner on the other copy may be a variant no source settles, so this says only that both
# copies carry a pathogenic variant, and that this one truncates.
BOTH_COPIES = (
    "both copies carry a pathogenic variant, and this one truncates DPYD, so the DPD enzyme"
    " can be missing and fluorouracil, capecitabine and tegafur can be life-threatening;"
    f" CPIC's guideline does not name it; {ADVICE}"
)
IF_THERE = (
    "if the variant is there: it truncates DPYD, so one copy would be damaged, which can lower"
    " the DPD enzyme that breaks down fluorouracil, capecitabine and tegafur, and two copies"
    f" can leave it missing; CPIC's guideline does not name it; {ADVICE}"
)
# What PharmCAT's own result, on the alleles it reads, adds to a row about one copy.
PHARMCAT_NONE_WORKING = (
    "PharmCAT's DPYD result here already counts both copies as without function (activity"
    " score {score}), from alleles it reads"
)
PHARMCAT_BOTH_LOWERED = (
    "PharmCAT's DPYD result here already counts both copies as lowered (activity score"
    " {score}), from alleles it reads"
)
PHARMCAT_REDUCED = (
    "PharmCAT's DPYD result here {be} below normal (activity score {score}), from an allele"
    " it reads; if that allele is on the other copy, both copies are hit"
)
PHARMCAT_SAME_COPY = (
    "PharmCAT's DPYD result here {be} below normal (activity score {score}); the reads put an"
    " allele it reads on the same copy as this variant"
)
NOT_SETTLED = (
    "no source used here says whether one copy of this variant lowers the DPD enzyme that"
    " breaks down fluorouracil, capecitabine and tegafur, and a normal PharmCAT result for"
    " DPYD did not look at it"
)
COPIES = LostCopies(single=ONE_COPY, if_one=ONE_COPY, if_both=BOTH_COPIES)


@cache
def pharmcat_reads() -> frozenset[str]:
    """The DPYD alleles PharmCAT reads, as vids (`resources/pgx/dpyd_alleles.tsv`)."""
    path = files("genokeeper").joinpath("resources", "pgx", "dpyd_alleles.tsv")
    return frozenset(
        line for line in path.read_text().splitlines() if line.startswith("GRCh38:")
    )


def pharmcat_reduced(activity_score: object, *, same_copy: bool = False) -> str | None:
    """What PharmCAT's DPYD activity score says beside one copy of a variant it does not
    read; None for a normal (2) or a missing one. The score is a text or a number, and 0.0
    is a score. Below 1 it has counted both copies already; "1.0 or 2.0" only may be below
    normal. `same_copy`: the reads put an allele it reads on the variant's own copy."""
    text = "" if activity_score is None else str(activity_score)
    scores = [float(n) for n in re.findall(r"\d+(?:\.\d+)?", text)]
    if not scores or min(scores) >= 2:
        return None
    if max(scores) == 0:
        return PHARMCAT_NONE_WORKING.format(score=text)
    if max(scores) < 1:
        return PHARMCAT_BOTH_LOWERED.format(score=text)
    said = PHARMCAT_SAME_COPY if same_copy else PHARMCAT_REDUCED
    return said.format(be="is" if max(scores) < 2 else "may be", score=text)


def dpyd_grade(
    grade: ValidityGrade, *, clnsig: str, consequence: str, vid: str, dosage: str
) -> ValidityGrade:
    """The `grade` of a pathogenic DPYD record that PharmCAT does not read. One copy of a
    variant that truncates the gene is a finding under drugs (`COPIES` say what one or both
    copies mean, once `sources.promote` knows how many are hit); two copies keep their grade
    and say what both mean; an unknown genotype keeps its grade and says what the variant
    would mean if it is there. Any other variant says at one copy that no source settles it.
    Unchanged for a variant PharmCAT reads, whose result says it, and for no copy or another
    class."""
    if dosage == "0" or clnsig_class(clnsig) != "pathogenic" or vid in pharmcat_reads():
        return grade
    if not truncates(consequence):
        if dosage != "1":
            return grade
        reason = "; ".join(filter(None, (grade.reason, NOT_SETTLED)))
        return replace(grade, reason=reason)
    if dosage == "2":
        return replace(grade, copies=COPIES, drugs=FLUOROPYRIMIDINES)
    if dosage == "unknown":
        reason = "; ".join(filter(None, (grade.reason, IF_THERE)))
        return replace(grade, reason=reason, drugs=FLUOROPYRIMIDINES)
    level = Validity.MODERATE if grade.level is Validity.STRONG else grade.level
    return replace(
        grade,
        kind=Kind.FINDING,
        topic=Topic.DRUGS,
        level=level,
        copies=COPIES,
        drugs=FLUOROPYRIMIDINES,
    )
