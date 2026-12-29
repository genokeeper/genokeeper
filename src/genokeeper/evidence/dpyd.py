"""One copy of a truncating DPYD variant that PharmCAT does not read, as a result about drugs.

DPYD makes DPD, the enzyme that breaks down fluorouracil, capecitabine and tegafur. PharmCAT
reads the 83 variants of CPIC's allele table (`resources/pgx/dpyd_alleles.tsv`) and calls the
gene normal beside any other; the capecitabine label says of its own list that it "is not a
complete listing of all DPYD variants that may result in DPD deficiency".

What the sources say (read 2026-12-29). CPIC's 2017 guideline (PMID 29152729): "Patients who
are heterozygous for DPYD decreased/no function variants demonstrate partial DPD deficiency".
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
BOTH_COPIES = (
    "both copies are damaged, so the DPD enzyme can be missing and fluorouracil, capecitabine"
    f" and tegafur can be life-threatening; {ADVICE}"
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


def dpyd_grade(
    grade: ValidityGrade, *, clnsig: str, consequence: str, vid: str, dosage: str
) -> ValidityGrade:
    """The `grade` of a DPYD record where one copy is carried and no more is known: a
    pathogenic one that truncates the gene is a finding under drugs (`COPIES` say what one
    or both copies mean, once `sources.promote` knows how many are hit), any other says
    that no source settles it. Unchanged for a variant PharmCAT reads, whose result says
    it, and for any other genotype or class."""
    if dosage != "1" or clnsig_class(clnsig) != "pathogenic" or vid in pharmcat_reads():
        return grade
    if not truncates(consequence):
        reason = "; ".join(filter(None, (grade.reason, NOT_SETTLED)))
        return replace(grade, reason=reason)
    level = Validity.MODERATE if grade.level is Validity.STRONG else grade.level
    return replace(
        grade,
        kind=Kind.FINDING,
        topic=Topic.DRUGS,
        level=level,
        copies=COPIES,
        drugs=FLUOROPYRIMIDINES,
    )
