"""The demo's frame, in one place: every page, and the demo folder's `CLAUDE.md`, render it
from here. `FRAME_SUMMARY` and `TERMS_SUMMARY` are the line always shown; `FRAME`,
`CALIBRATION_NOTE` and `TERMS` the paragraphs under it. `BANNER` is all of it, for the
dashboard. `TERMS` points at the sources page's list of the data the demo carries under its
sources' own terms; NOTICE holds the same list.

`TABLE_SAMPLES` says, for each calibration table (`calibrate.tables.TABLES`), what it
measures and on which libraries, so the calibration page can say which rates are in-sample
for HG002. It is kept by hand from the table builders (`calibrate.build`, `slice3d.TRIO`,
`slice3f.LIBRARIES`, `foundation.CONTROLS`); a test fails when a table is missing or extra.
"""

from dataclasses import dataclass
from typing import Literal

FRAME_SUMMARY = (
    "This is HG002, a public reference genome, not anyone's health record. It is also one"
    " of the samples the tool was calibrated on."
)
FRAME = (
    "HG002 comes from a Personal Genome Project participant under PGP's open consent. The"
    " results illustrate the tool. They are not a statement about anyone's health, and"
    " nobody should try to identify the person. The dashboard is written as its owner would"
    ' read it, so it says "you".'
)
CALIBRATION_PAGE = "https://genokeeper.github.io/genokeeper/calibration.html"
# The note's last clause; each site page shows it its own way (`package._note`).
POINTER = f"; the calibration page ({CALIBRATION_PAGE}) says"
CALIBRATION_NOTE = (
    "Most small-variant error rates were measured on HG003, HG002's father: a different"
    " library of a related sample. The rates for chrX, chrY and the regions only GIAB's"
    " v5.0q truth reaches, and those for repeats, deletions, copy number, insertions,"
    " paralog loci and the run-time checks, were measured on HG002's own libraries, this"
    " one among them, often beside HG003 and HG004, its mother: they are shown on data they"
    " were measured on. HG002, HG003 and HG004 are one Ashkenazi Jewish family, so every"
    " rate comes from one family of one ancestry. Inside GIAB's benchmark regions a call"
    " can be checked against a truth set; a call outside them is marked as outside the"
    f" calibrated regions{POINTER} which table was measured on which samples."
)

TERMS_SUMMARY = "Some of the data shown is licensed for non-commercial use only."
TERMS_PAGE = "https://genokeeper.github.io/genokeeper/sources.html#terms"
TERMS = (
    "The data shown keeps its sources' own terms; Genokeeper's licence covers its code, not"
    " that data. The SpliceAI and REVEL scores and the AlphaMissense predictions are for"
    " non-commercial use only. Aldy, which called CYP2B6, gave one of the three calls behind"
    " CYP2D6 and checked CYP2A6's copy number, is licensed for non-commercial research only."
    " ClinPGx's annotations are under CC BY-SA 4.0."
    f" The sources, with their terms and credits: {TERMS_PAGE}."
)
BANNER = (f"{FRAME_SUMMARY} {TERMS_SUMMARY}", FRAME, CALIBRATION_NOTE, TERMS)


@dataclass(frozen=True)
class Measured:
    """A calibration table: what it measures, the libraries it was measured on, whether
    HG002 is among them, the truth its calls were judged against and what the tool does
    with a call of its class."""

    measures: str
    samples: str
    for_hg002: Literal["related sample", "same sample", "not HG002"]
    truth: str
    does: str


_GRADES = "Grades each genotype by its cell's measured error rate."
_UNSURE = (
    "None is trustworthy without confirmation: each is graded by its class's chance of"
    " being false, never as likely."
)
_SAME = "same sample"
TABLE_SAMPLES: dict[str, Measured] = {
    "small_variants": Measured(
        "Small-variant genotypes, chr1-22",
        "HG003",
        "related sample",
        "GIAB v4.2.1",
        _GRADES,
    ),
    "hg002_cells": Measured(
        "Small-variant genotypes on chrX, chrY and v5.0q-only regions",
        "HG002 PCR-free",
        _SAME,
        "GIAB v5.0q",
        _GRADES,
    ),
    "stage3": Measured(
        "SMN1 and SMN2 copies, repeat lengths, the Y haplogroup",
        "HG002 PCR-free and PCR; HG003 and HG004 for repeats",
        _SAME,
        "GIAB v5.0q; a healthy sample",
        "Withholds a locus or gene a library got wrong; the rest carry the test that"
        " confirms them.",
    ),
    "deletions": Measured(
        "Deletions of 50 bp or more in ACMG SF and carrier genes",
        "HG002 PCR-free and PCR",
        _SAME,
        "GIAB v5.0q structural variants",
        "None is trustworthy without confirmation: each is shown only with a confirm-by"
        " note (MLPA, a microarray, qPCR or long reads).",
    ),
    "cnv": Measured(
        "Copy number from read depth",
        "HG002 PCR-free and PCR, HG003, HG004",
        _SAME,
        "GIAB v5.0q; spike-ins",
        _UNSURE,
    ),
    "insertions": Measured(
        "Insertions and mobile elements",
        "HG002 PCR-free and PCR",
        _SAME,
        "GIAB v5.0q structural variants",
        _UNSURE,
    ),
    "paralogs": Measured(
        "Paralog loci (GBA1, Lp(a) and others)",
        "HG002 PCR-free and PCR, HG003, HG004",
        _SAME,
        "a published HG002 copy-number list",
        "Withholds a locus no library measured; the rest carry a confirm-by note.",
    ),
    "foundation": Measured(
        "Run-time checks: sex dosage, allele fraction",
        "HG002 PCR-free and PCR, HG003, HG004",
        _SAME,
        "known sexes; GIAB v5.0q heterozygotes",
        "Sets the bounds of the run-time checks, which flag a run outside them.",
    ),
    "slice3f": Measured(
        "HLA, chrM variants, HHV-6, runs of homozygosity, blood groups, ancestry",
        "HG002 PCR-free, HG003, HG004",
        _SAME,
        "GIAB truths; the trio's inheritance",
        "Withholds what no library could measure; the rest carry the test that confirms"
        " them.",
    ),
    "ancestry_fine": Measured(
        "Closest reference populations (fine-scale ancestry)",
        "reference individuals of every group, each held out in a fold",
        "not HG002",
        "the panel's own group labels",
        "Sets how far apart two groups must be before one is called clearly closest,"
        " judged on folds that did not choose it; a group whose claims are too often"
        " wrong is never called clearly closest.",
    ),
}
