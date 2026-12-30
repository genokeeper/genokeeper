"""ClinVar germline claims graded into clinical validity, kind and topic.

`CLNSIG` is never split on commas (`Pathogenic,_low_penetrance` is one term). Its part before
the first `|` is the germline classification, which CLNREVSTAT reviews; its terms joined with
`/` span one classification. Each later `|` part is a separate assertion (`risk_factor`,
`drug_response`, ...) with no review status in the VCF. `parse_clnsig` accepts a whitelist and
fails closed: any other value is unmapped, which grades limited with an alert and is shown.
The class and level come from the germline part, except that the legacy `risk_factor` after a
`|`, following a VUS or no germline part, makes a risk allele whose level is capped at
limited; no other term after a `|` does. The level combines the review stars with ClinGen
gene-disease validity (matched to the claim's disease where a curation of it exists; an
expert-panel or practice-guideline claim stands without it) and the gnomAD grpmax filtering
allele frequency; the kind and topic follow the gene's inheritance and the user's dosage,
except on a haploid locus (a male's chrX or chrY outside the PARs), where one copy is
hemizygous whatever the gene's inheritance. A claim that would be a finding where the user's dosage is unknown is
unassessed, never a finding.

A `drug_response` claim (a whole CLNSIG of that term; slice 1b) is never graded by its stars,
which are the submitter's review status (owner's ruling A3s): it is limited, with no ClinGen
gate and no frequency filter, its reason naming the one authority that grades the variant:
the ClinPGx annotation kept at its allele, else the gene's PharmCAT call, else none. Carried,
it is a finding under drugs; at dosage 0 a non-finding.

`sf_actionable` says whether ACMG SF v3.3 would report a claim, from its class, its placement
and the gene's report rule in `acmg_sf_v3.3.tsv`.
"""

from collections.abc import Collection, Mapping, Sequence
from dataclasses import dataclass

from genokeeper.config import Grading
from genokeeper.evidence.clingen import NEGATIVE_VALIDITY, POSITIVE_VALIDITY
from genokeeper.evidence.disease import Dominance
from genokeeper.genelists import (
    INHERITANCE,
    REPORT_ALL,
    REPORT_BIALLELIC,
    REPORT_TRUNCATING,
    GeneList,
    ScreenGene,
    carrier_genes,
    gene_mode,
    load_screen_genes,
)
from genokeeper.store.db import Kind, Topic, Validity

BASE_CLASSES = frozenset(
    {"pathogenic", "benign", "vus", "risk", "drug_response", "other", "conflicting"}
)

# Every germline CLNSIG term, including those tallied in ClinVar's GRCh37 VCF of 2026-10-11
# (evidence-sources research note of 2026-10-18, "ClinVar").
CLNSIG_MAP: dict[str, str] = {
    "Pathogenic": "pathogenic",
    "Likely_pathogenic": "pathogenic",
    "Pathogenic,_low_penetrance": "pathogenic",
    "Likely_pathogenic,_low_penetrance": "pathogenic",
    "Uncertain_significance": "vus",
    "VUS-high": "vus",
    "VUS-mid": "vus",
    "VUS-low": "vus",
    "Likely_benign": "benign",
    "Benign": "benign",
    "Conflicting_classifications_of_pathogenicity": "conflicting",
    "Conflicting_interpretations_of_pathogenicity": "conflicting",  # before 2024
    "Established_risk_allele": "risk",
    "Likely_risk_allele": "risk",
    "Uncertain_risk_allele": "vus",  # findings take established and likely risk alleles only
    "risk_factor": "risk",  # legacy term for a risk allele
    "drug_response": "drug_response",
    "confers_sensitivity": "other",
    "protective": "other",
    "association": "other",
    "association_not_found": "other",
    "Affects": "other",
    "other": "other",
    "not_provided": "other",
    "no_classification_for_the_single_variant": "other",
    "no_classifications_from_unflagged_records": "other",
}

_STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,  # before 2024
}
_CONFLICT_STATUS = frozenset(
    {
        "criteria_provided,_conflicting_classifications",
        "criteria_provided,_conflicting_interpretations",
    }
)
# Classes graded only as watch or non-finding carry no level.
_UNGRADED = frozenset({"vus", "benign", "other"})
# The terms a germline classification (the part before the first `|`) may join with `/`.
GERMLINE_TERMS = frozenset(
    term
    for term, cls in CLNSIG_MAP.items()
    if cls in {"pathogenic", "benign", "vus", "conflicting"}
) | {"Established_risk_allele", "Likely_risk_allele"}
# A whole CLNSIG of one such term is a single non-germline assertion (legacy risk_factor,
# drug_response, ...), which CLNREVSTAT then reviews.
_ASSERTION_CLASSES = frozenset({"risk", "drug_response", "other"})
# The only terms allowed after a `|`: separate non-germline assertions. A germline
# classification term there (Pathogenic, Benign, a VUS or a risk-allele term) is unmapped.
LEGACY_RISK_TERM = "risk_factor"
ASSERTION_TERMS = frozenset(
    term for term, cls in CLNSIG_MAP.items() if cls in {"drug_response", "other"}
) | {LEGACY_RISK_TERM}

_DOSAGES = frozenset({"0", "1", "2", "unknown"})
_NO_DOMINANCE = Dominance()
# ClinVar's molecular consequences (MC) that truncate for ACMG SF's TTN rule: nonsense,
# frameshift, splice acceptor and splice donor.
SF_TRUNCATING = frozenset({"SO:0001587", "SO:0001589", "SO:0001574", "SO:0001575"})

CONFLICT_REASON = "conflicting classifications"
BA1_REASON = "population frequency above BA1"
BS1_REASON = "population frequency above BS1"
# Only the frequency: it does not say how often the variant causes the disease (MUTYH Y179C
# is above BS1 and "relatively severe", PMID 19032956).
ABOVE_BS1_NOTE = "more common in gnomAD than expected for this gene (above BS1)"
NO_CRITERIA_REASON = "no assertion criteria"
NO_CURATION_REASON = "no ClinGen gene validity"
NOT_MATCHED_REASON = "ClinGen curation not matched to this disease; gene-level"
RISK_PART_REASON = "risk_factor has no review status"
INHERITANCE_REASON = "inheritance unknown"
MATERNAL_REASON = "maternal inheritance (mitochondrial DNA)"
X_LINKED_NOTE = "X-linked: one copy can affect a woman too; how often and how badly depends on the disease"
_WHICH = "; it does not say which condition this variant causes"
DOMINANT_NOTE = (
    "ClinVar's record also names a dominant condition ({}), for which one copy is enough"
    f"{_WHICH}"
)
# Of one copy in a gene whose own inheritance is not known, where a disease the record names
# is curated dominant or semidominant (`Dominance.names`).
ONE_COPY_NOTE = (
    "ClinVar's record names a dominant condition ({}), for which one copy can be enough"
    f"{_WHICH}"
)
# Beside DOMINANT_NOTE, of a variant that truncates in a gene whose one lost copy no source
# calls enough (GJB2 35delG): such a dominant disease mostly comes of an altered protein. A
# bound, not a ruling: a shortened protein that is still made can act too (HBB's last exon).
NOT_BY_LOSS_NOTE = (
    "this variant cuts the gene's product short, and no source used here says that one lost"
    " copy of this gene is enough to cause a disease"
)
PASSED_NOTE = (
    "ClinGen rates the gene {}; one copy is read by the other diseases the record names, all"
    " dominant"
)
# One copy in a gene whose one lost copy ClinGen calls enough (dosage score 3): of a variant
# that loses it, and of one ClinVar does not say loses it.
ENOUGH_NOTE = "ClinGen says that one lost copy of this gene is enough to cause {}"
MAY_NOT_LOSE_NOTE = (
    "one lost copy of this gene is enough to cause {}, and ClinVar does not say whether this"
    " variant loses the copy"
)
NOT_RULED_OUT_NOTE = f"{MAY_NOT_LOSE_NOTE}: this result does not rule that disease out"
# What the curators say of the people who carry one lost copy. DEPDC5: ClinGen's gene
# validity curation, "reduced penetrance in families with disease" and "variable foci across
# affected family members" (PMID 23542697, 24283814, 23542701). ABCB4: ClinGen's curation of
# its recessive cholestasis sets the disease of one copy apart, "low penetrance"; its dosage
# page (ISCA-14023, 2024-04-16) names gallstones and cholestasis in pregnancy or
# under contraceptives, and cholestasis in children too.
ONE_LOST_COPY_NOTES = {
    "DEPDC5": (
        "not everyone with one lost copy of DEPDC5 falls ill (reduced penetrance), and the"
        " seizures can differ between relatives"
    ),
    "ABCB4": (
        "one lost copy of ABCB4 can itself cause gallstones, or cholestasis, for example in"
        " pregnancy; most people with one never fall ill (low penetrance)"
    ),
}
# Both copies hit. ABCB4: ClinGen's dosage page, "biallelic ... progressive familial
# intrahepatic cholestasis type 3". DEPDC5: ClinGen's dosage page gives its recessive form as
# developmental and epileptic encephalopathy 111 (OMIM 620504), and so does the CGD. HNRNPU:
# ClinGen names no recessive form, and calls the one the CGD lists dominant.
BOTH_COPIES_NOTES = {
    "DEPDC5": (
        "two damaged copies of DEPDC5 are linked to developmental and epileptic encephalopathy"
        " 111, an epilepsy of childhood that also affects development"
    ),
    "ABCB4": (
        "two damaged copies of ABCB4 are linked to progressive familial intrahepatic"
        " cholestasis type 3, a severe liver disease"
    ),
}
NONE_FOR_BOTH = "no source read here names a disease of its own"
BOTH_COPIES_NOTE = "ClinGen names {} for this gene; no source used here says what losing both copies changes"
# CFTR's 5T allele by its ClinVar variation ID, and what its statement says beside its class
# (https://www.ncbi.nlm.nih.gov/clinvar/variation/242535/: "not associated with cystic
# fibrosis when detected in isolation"; a longer TG tract raises the risk, PMID 14685937).
CFTR_5T = 242535
CFTR_5T_NOTE = (
    "the 5T allele: one copy alone usually causes no disease and is not cystic-fibrosis"
    " carrier status; it matters together with another CFTR variant on the other copy, more"
    " so beside a long TG tract (the poly-T/TG statement); 5T on both copies beside a long"
    " TG tract can itself cause a CFTR-related disorder"
)
# Factor V Leiden by its ClinVar variation ID, and what its thrombophilia statement says of
# one copy. MedlinePlus Genetics: "only about 10 percent of individuals with the factor V
# Leiden mutation ever develop abnormal clots", those with two copies, at a higher risk,
# included; one copy raises the yearly risk from 1 to 3-8 in 1,000
# (https://medlineplus.gov/genetics/condition/factor-v-leiden-thrombophilia/). GeneReviews:
# "Many individuals with the factor V Leiden variant never develop thrombosis" (PMID 20301542).
FACTOR_V_LEIDEN = 642
FACTOR_V_LEIDEN_NOTE = (
    "one copy raises the risk of blood clots in the veins; most people with one copy never"
    " have one"
)
# ACMG SF genes whose truncating variants cause another disease than the one the list
# reports, with what `sf_actionable`'s refusal says. RYR1: ClinGen's rules, "Loss of
# function is only a mechanism for autosomal recessive (AR) disease"
# (https://cspec.genome.network/cspec/SequenceVariantInterpretation/id/GN150), and SF v3.3
# reports the gene for malignant hyperthermia, not congenital myopathy (PMC12318660). APOB:
# ClinGen's dosage curation gives loss of function hypobetalipoproteinemia
# (MONDO:0014252); the list prints "All P and LP" for familial hypercholesterolemia, so
# leaving these out is our reading of it.
SF_LOSS_NOTES = {
    "RYR1": (
        "a loss of function in RYR1 causes recessive muscle disease, not malignant"
        " hyperthermia, the disease ACMG SF lists"
    ),
    "APOB": (
        "a loss of function in APOB lowers cholesterol (hypobetalipoproteinemia); ACMG SF"
        " lists familial hypercholesterolemia"
    ),
}
GENOTYPE_REASON = "genotype unknown"
HEMIZYGOUS_REASON = "hemizygous (haploid locus)"
# ClinVar's drug-response record says that the variant bears on a drug, and no more.
NO_DIRECTION = (
    "ClinVar's record does not say which genotype it means or in which direction"
)
_STARS_ONLY = f"{NO_DIRECTION}; its stars are the submitter's review status"
NO_CLINPGX_REASON = (
    f"{_STARS_ONLY}, and no ClinPGx annotation at levels 1B–3 is shown at this variant"
)
# Begins the reason of one beside annotations none of which takes it over
# (`evidence.pharmgkb.on_the_medicine`), which it then names with their genes and drugs.
APART_CLINPGX_REASON = (
    f"{_STARS_ONLY}; no ClinPGx annotation at levels 1B–3 shown at this variant names both"
    " this record's gene and a medicine the record names. Those shown there: "
)
# Begins every reason of a ClinVar row that is unassessed though its genotype is known.
NO_VERDICT = "no conclusion: "
# Begins the reason of one beside ClinPGx's annotations, which it then names (`by_vid`).
NO_CONCLUSION = f"{NO_VERDICT}{NO_DIRECTION}; ClinPGx says it for each drug apart: "
# Of a carried one with no star that nothing else states either (BR-217).
UNREVIEWED_DRUG = (
    f"{NO_VERDICT}{NO_DIRECTION}, no reviewer gave the record a star, and no ClinPGx"
    " annotation at levels 1B–3 is shown at this variant"
)
# Of ClinVar's class for a disease that a drug-response record also names.
UNREVIEWED_DISEASE = (
    f"{NO_VERDICT}ClinVar's class for this disease has one review star or none"
)


@dataclass(frozen=True)
class LostCopies:
    """What one copy of a variant means in a gene whose one lost copy ClinGen calls enough:
    where it is the only copy hit (`single`), and, where a second variant may hit the other,
    `if_one` and `if_both` copies are. Grading sees one variant, so it is `sources.promote`
    that says which applies."""

    single: str
    if_one: str
    if_both: str


@dataclass(frozen=True)
class Heading:
    """What a risk of one copy is headed with: the diseases of `one` copy, and any not known
    to need two (None: none is named), and those of the record's names that need `two`."""

    one: str | None
    two: str | None


@dataclass(frozen=True)
class ValidityGrade:
    """A ClinVar claim's kind, mapped level, the source's own level, reason, topic and alert,
    and the `inheritance` it was given, its gene's or its own disease's, which the gene
    lists win over (`gene_mode`). `copies` is not yet in the reason (`LostCopies`).
    `drugs` are those the claim is about (`evidence.dpyd`); `heading` replaces the record's
    own names on a risk of one copy (`one_copy_heading`)."""

    kind: Kind
    level: Validity | None
    source_level: str
    reason: str | None
    topic: Topic | None
    alert: str | None
    inheritance: str | None = None
    copies: LostCopies | None = None
    drugs: tuple[str, ...] = ()
    heading: Heading | None = None
    disputed: str | None = (
        None  # why its level is unsettled (`evidence.disease.Disputed`)
    )


def stars(clnrevstat: str) -> int:
    """ClinVar's review stars for a CLNREVSTAT value; anything unlisted is 0."""
    return _STARS.get(clnrevstat, 0)


@dataclass(frozen=True)
class ParsedClnsig:
    """A CLNSIG value's base class, or None when the value is unmapped; `risk_part` is True
    when the class is a risk term after the germline part, not the germline classification."""

    cls: str | None
    risk_part: bool = False


_UNMAPPED = ParsedClnsig(None)


def _one_class(terms: list[str]) -> str | None:
    """One class for mapped terms joined by `/`: all alike, P with B (conflicting), or P
    with a risk allele (pathogenic: prothrombin G20210A)."""
    classes = {CLNSIG_MAP[t] for t in terms}
    if len(classes) == 1:
        return classes.pop()
    if classes == {"pathogenic", "risk"}:
        return "pathogenic"
    return "conflicting" if classes == {"pathogenic", "benign"} else None


def parse_clnsig(clnsig: str) -> ParsedClnsig:
    """Classify a CLNSIG value against the whitelist; anything outside it is unmapped.

    - Every term after a `|` must be in ASSERTION_TERMS (legacy `risk_factor`,
      drug_response or an other-class term); a germline term there is unmapped.
    - A whole value of one non-germline term (`risk_factor`, `drug_response`, ...) is that
      assertion.
    - Otherwise the germline part's `/`-terms must all be GERMLINE_TERMS of one class (P with
      B is conflicting, P with a risk allele pathogenic). An empty germline part counts as
      absent when other parts follow.
    - `risk_factor` after a VUS or an absent germline part makes a risk allele
      (`risk_part`); after any other germline class it changes nothing. An absent germline
      part with no `risk_factor` after it is unmapped.
    """
    germline, bar, rest = clnsig.partition("|")
    others = rest.split("|") if bar else []
    if any(t not in ASSERTION_TERMS for t in others):
        return _UNMAPPED
    risk_after = LEGACY_RISK_TERM in others
    if not germline:
        # Absent: only a risk_factor after it makes a claim.
        return ParsedClnsig("risk", risk_part=True) if risk_after else _UNMAPPED
    if not others and CLNSIG_MAP.get(germline) in _ASSERTION_CLASSES:
        return ParsedClnsig(CLNSIG_MAP[germline])
    terms = germline.split("/")
    if any(t not in GERMLINE_TERMS for t in terms):
        return _UNMAPPED
    cls = _one_class(terms)
    if cls == "vus" and risk_after:
        return ParsedClnsig("risk", risk_part=True)
    return ParsedClnsig(cls)


def clnsig_class(clnsig: str) -> str | None:
    """The base class of a CLNSIG value, or None when it is unmapped."""
    return parse_clnsig(clnsig).cls


def _level(
    *,
    cls: str | None,
    clnrevstat: str,
    gene: str,
    gene_validity: str | None,
    faf_grpmax: float | None,
    grading: Grading,
    vid: str | None,
    mode: str | None,
    ba1_exceptions: frozenset[str],
    validity_matched: bool,
    validity_source: str | None = None,
) -> tuple[Validity, list[str]]:
    """The mapped level and its reasons, checked in this order:

    1. conflicting: a ClinVar conflict; BA1; BS1 under 2 stars; a Disputed or Refuted
       curation, when it is matched to the claim's disease (`validity_matched`) or the
       claim has under 3 stars;
    2. strong at 3 or 4 stars, the reason naming a gene-level negative curation;
    3. limited without a positive curation (Definitive, Strong, Moderate);
    4. strong at 2 stars, moderate at 1, else limited.

    A gene-level value graded in place of a disease-matched one adds NOT_MATCHED_REASON.
    BA1 and BS1 apply to a pathogenic claim with a frequency, unless its `vid` is on the
    ClinGen BA1 exception list. A claim of 2 stars or more outranks BS1, which "does not
    negate full variant classification" (PMC12458940, where the values come from), and
    carries ABOVE_BS1_NOTE instead; no stars outrank BA1. BS1 is the gene's
    (`Grading.bs1_for`), none in an autosomal recessive gene outside [bs1_by_gene] (`mode` "AR"). A reason naming the gene's validity
    names its `validity_source` after it, when one is given (GenCC's, slice 3f).
    """
    validity = None if gene_validity is None else gene_validity.strip().lower()
    named = f"gene validity {gene_validity}" + (
        f" ({validity_source})" if validity_source else ""
    )
    n = stars(clnrevstat)
    # The gene-level value stands in for a curation of the claim's own disease: say so.
    unmatched = [] if validity_matched or validity is None else [NOT_MATCHED_REASON]
    negative = [named, *unmatched]
    conflicts: list[str] = []
    notes: list[str] = []
    if validity in NEGATIVE_VALIDITY and (validity_matched or n < 3):
        conflicts.extend(negative)
    if cls == "conflicting" or clnrevstat in _CONFLICT_STATUS:
        conflicts.append(CONFLICT_REASON)
    if (
        cls == "pathogenic"
        and faf_grpmax is not None
        and (vid is None or vid not in ba1_exceptions)
    ):
        bs1 = grading.bs1_for(gene, autosomal_recessive=mode == "AR")
        if faf_grpmax > grading.ba1:
            conflicts.append(BA1_REASON)
        elif bs1 is not None and faf_grpmax > bs1:
            if n >= 2:
                notes.append(ABOVE_BS1_NOTE)
            else:
                conflicts.append(BS1_REASON)
    if conflicts:
        return Validity.CONFLICTING, [*conflicts, *notes]
    if n >= 3:
        # An expert panel or a practice guideline stands on its own (track design, A3).
        negated = negative if validity in NEGATIVE_VALIDITY else []
        return Validity.STRONG, [*negated, *notes]
    if validity not in POSITIVE_VALIDITY:
        reason = NO_CURATION_REASON if validity is None else named
        return Validity.LIMITED, [reason, *unmatched, *notes]
    if n == 2:
        return Validity.STRONG, [*unmatched, *notes]
    if n == 1:
        return Validity.MODERATE, unmatched
    return Validity.LIMITED, [NO_CRITERIA_REASON, *unmatched]


def placement(
    *,
    cls: str | None,
    gene: str,
    lists: dict[str, GeneList],
    dosage: str,
    inheritance: str | None,
    male: bool,
    haploid: bool,
    dominance: Dominance = _NO_DOMINANCE,
) -> tuple[Kind, Topic | None, list[str]]:
    """Kind, topic and reasons from the class, the gene's inheritance and the dosage, and
    the `dominance` of the claim's own diseases, where it has any.

    A claim that would be a finding at an `unknown` dosage is unassessed instead, keeping
    the topic and reasons it would have had: what is unknown is the user's genotype, so it
    is never a finding. A VUS watch item stays one whatever the dosage.
    """
    kind, topic, reasons = _claim_placement(
        cls=cls,
        gene=gene,
        lists=lists,
        dosage=dosage,
        inheritance=inheritance,
        male=male,
        haploid=haploid,
        dominance=dominance,
    )
    if kind is Kind.FINDING and dosage == "unknown":
        return Kind.UNASSESSED, topic, reasons
    return kind, topic, reasons


def _claim_placement(
    *,
    cls: str | None,
    gene: str,
    lists: dict[str, GeneList],
    dosage: str,
    inheritance: str | None,
    male: bool,
    haploid: bool,
    dominance: Dominance,
) -> tuple[Kind, Topic | None, list[str]]:
    """Kind, topic and reasons as if an `unknown` dosage could be any (`placement` makes
    such a finding unassessed).

    On a haploid locus (`haploid`: a male's chrX or chrY outside the PARs) one copy is the
    whole genotype, so a pathogenic or conflicting claim with a copy is a finding under
    risks whatever the gene's inheritance, and never carrier status.

    A claim whose every disease is dominant is placed as a dominant gene's, though its gene
    is listed recessive: HBB's erythrocytosis, HNRNPU's epilepsy (a truncating variant only
    where ClinGen or an expert panel says that one lost copy is enough:
    `sources.panel.grade_claim`). So is a truncating one where ClinGen says so and no ACMG
    list holds the gene, whatever the record names (DEPDC5 and IFT140, which the CGD calls
    recessive; BR-254, BR-275). Neither in an ACMG SF gene, whose list reports two variants
    there. In a gene whose inheritance is not known, the reason of one copy is what the record's
    own diseases, or what is known of a lost copy, say of it (`_one_copy_known`). A record
    that names dominant and recessive diseases stays carrier status, with DOMINANT_NOTE:
    GJB2's 35delG and R75W name both.
    A woman's one X-linked copy is carrier status with X_LINKED_NOTE, but a risk in the genes
    whose every heterozygote ACMG SF reports (Table 1, footnote a: GLA and OTC).
    """
    sf = lists["acmg_sf"].genes
    tier3 = lists["carrier_tier3"].genes
    if dosage == "0" or cls in {"benign", "other"}:
        return Kind.NON_FINDING, None, []
    if cls == "drug_response":
        return (
            Kind.FINDING,
            Topic.DRUGS,
            [GENOTYPE_REASON] if dosage == "unknown" else [],
        )
    if cls == "vus":
        listed = gene in sf or gene in tier3
        return (Kind.WATCH if listed else Kind.NON_FINDING), None, []
    unknown = [GENOTYPE_REASON] if dosage == "unknown" else []
    if cls is None:
        # An unmapped value is shown (limited, with its alert), never hidden.
        return Kind.FINDING, Topic.RISKS, unknown
    if cls == "risk":
        return Kind.FINDING, Topic.RISKS, unknown
    # A pathogenic or conflicting claim: the lists win over the caller's inheritance.
    if haploid:
        return Kind.FINDING, Topic.RISKS, unknown or [HEMIZYGOUS_REASON]
    mode = gene_mode(gene, lists, inheritance)
    if mode not in INHERITANCE:
        why = MATERNAL_REASON if gene.startswith("MT-") else INHERITANCE_REASON
        if dosage == "1" and why == INHERITANCE_REASON:
            why = _one_copy_known(gene, dominance) or why
        return Kind.FINDING, Topic.RISKS, [why, *unknown]
    unlisted = gene not in carrier_genes(lists)
    one_lost = dominance.enough is not None and dominance.loses and unlisted
    if mode == "AR" and gene not in sf and (dominance.only or one_lost):
        mode = "AD"
        if dosage == "1":
            passed = " and ".join(dominance.passed)
            notes = [PASSED_NOTE.format(passed)] if passed else []
            return Kind.FINDING, Topic.RISKS, notes
    reported = lists["acmg_sf"].report.get(gene) == REPORT_ALL
    carrier = gene in carrier_genes(lists) and (
        mode == "AR" or (mode == "XL" and not male and not reported)
    )
    if dosage == "unknown":
        return Kind.FINDING, (Topic.CARRIER if carrier else Topic.RISKS), unknown
    if mode == "AD" or dosage == "2" or (mode == "XL" and male):
        return Kind.FINDING, Topic.RISKS, []
    if carrier and mode == "XL":
        return Kind.FINDING, Topic.CARRIER, [X_LINKED_NOTE]
    if mode == "AR":
        names = _first_two(dominance.names)
        named = [DOMINANT_NOTE.format(names)] if names else []
        if named and dominance.loses and dominance.enough is None:
            named.append(NOT_BY_LOSS_NOTE)
        # Outside the carrier lists a single het in a recessive gene is no finding.
        if carrier:
            return Kind.FINDING, Topic.CARRIER, named
        return Kind.NON_FINDING, None, named
    # An XL het in a female, outside the carrier lists or in a gene ACMG SF reports.
    return Kind.FINDING, Topic.RISKS, [X_LINKED_NOTE]


def _first_two(names: Sequence[str]) -> str:
    more = f" and {len(names) - 2} more" if len(names) > 2 else ""
    return " / ".join(sorted(names)[:2]) + more


def _one_copy_known(gene: str, dominance: Dominance) -> str | None:
    """What is known of one copy where the gene's inheritance is not: a disease of the record
    that is curated dominant, else that the variant loses a copy whose loss is enough: by
    ClinGen's dosage score, which names no disease here, for the gene's dominant one may be
    of an altered protein; or by the screen's own reason and what makes it `milder`
    (`ScreenGene`), as of a deletion there."""
    if dominance.names:
        return ONE_COPY_NOTE.format(_first_two(dominance.names))
    if dominance.enough is None or not dominance.loses:
        return None
    if dominance.scored:
        return ENOUGH_NOTE.format("a disease")
    screened = load_screen_genes()[gene]
    return "; ".join(filter(None, (screened.reason, screened.milder)))


def one_copy_heading(
    condition: str, dominance: Dominance, *, recessive: bool
) -> Heading | None:
    """The `Heading` of a risk of one copy whose record names `condition`; None where the
    record's names stand as they are. The names that need two copies leave the heading. Where
    one lost copy is enough, the variant loses it and the record names no dominant disease,
    the gene's own leads: in a `recessive` gene, whose risk rests on it, or in place of what
    left. A gene with several is passed over: one may be a gain of function's (LZTR1, VWF)."""
    rest = [name for name in condition.split("|") if name not in dominance.recessive]
    enough = dominance.enough or ()
    if (
        dominance.loses
        and len(enough) == 1
        and not dominance.names
        and (recessive or dominance.recessive)
    ):
        rest = [*enough, *rest]
    one, two = "|".join(rest), "|".join(dominance.recessive)
    return None if one == condition else Heading(one or None, two or None)


def screened_loss(screened: ScreenGene) -> LostCopies:
    """What the lost copies of a screen gene mean where one is enough for a disease: that
    disease, what makes it `milder` where only one is hit, and the disease of two."""
    reason, two = screened.reason, screened.two_copies
    child = two and f"a child who gets a lost copy from both parents can have {two}"
    single = "; ".join(filter(None, (reason, screened.milder, child)))
    return LostCopies(single, reason, two or NONE_FOR_BOTH)


def lost_copies(
    gene: str, lists: Mapping[str, GeneList], kind: Kind, dominance: Dominance
) -> LostCopies | None:
    """What one copy, placed at `kind` in a recessive gene, says of the gene's lost copies;
    None in a gene whose one lost copy no source calls enough, and in one on an ACMG
    list that has no note of its own (ABCB4 has)."""
    known = ONE_LOST_COPY_NOTES.get(gene)
    if dominance.enough is None or gene in lists["acmg_sf"].genes:
        return None
    screened = load_screen_genes().get(gene)
    if screened and screened.one_is_enough and dominance.loses:
        return screened_loss(screened)
    if gene in carrier_genes(lists):
        if known is None or not dominance.loses:
            return None
        return LostCopies(known, known, BOTH_COPIES_NOTES[gene])
    disease = " / ".join(dominance.enough) or "disease"
    both = BOTH_COPIES_NOTES.get(gene, BOTH_COPIES_NOTE.format(disease))
    if dominance.loses:
        one = "; ".join(filter(None, (ENOUGH_NOTE.format(disease), known)))
        return LostCopies(one, one, both)
    if kind is not Kind.NON_FINDING:
        return None
    may_not = MAY_NOT_LOSE_NOTE.format(disease)
    return LostCopies(NOT_RULED_OUT_NOTE.format(disease), may_not, both)


def truncates(consequence: str) -> bool:
    """Whether ClinVar's MC names a consequence of SF_TRUNCATING."""
    return bool({part.split("|")[0] for part in consequence.split(",")} & SF_TRUNCATING)


def sf_loss_note(*, clnsig: str, gene: str, kind: Kind, consequence: str) -> str | None:
    """Why ACMG SF would not report a truncating P/LP finding of `gene` (SF_LOSS_NOTES)."""
    if (
        kind is not Kind.FINDING
        or clnsig_class(clnsig) != "pathogenic"
        or not truncates(consequence)
    ):
        return None
    return SF_LOSS_NOTES.get(gene)


def sf_actionable(
    *,
    clnsig: str,
    gene: str,
    lists: dict[str, GeneList],
    kind: Kind,
    topic: Topic | None,
    vid: str,
    consequence: str,
) -> bool:
    """Whether ACMG SF v3.3 would report a claim placed at `kind` and `topic` (`placement`):
    a P/LP claim in an SF gene, a finding, and one the gene's report rule admits. `all` takes
    any such finding, a woman's carrier copy in GLA or OTC included, but no truncating one
    in a gene of SF_LOSS_NOTES; `biallelic` a finding
    under risks, which placement gives a recessive gene only at two copies or a haploid
    locus; `truncating` one whose `consequence` (ClinVar's MC) is in SF_TRUNCATING;
    `homozygous:<vid>` a finding under risks at that vid. A pair of single copies is the
    compound-heterozygote promotion's (`sources.promote`)."""
    rule = lists["acmg_sf"].report.get(gene)
    if rule is None or kind is not Kind.FINDING or clnsig_class(clnsig) != "pathogenic":
        return False
    if rule == REPORT_ALL:
        return not (gene in SF_LOSS_NOTES and truncates(consequence))
    if topic is not Topic.RISKS:
        return False
    if rule == REPORT_BIALLELIC:
        return True
    if rule == REPORT_TRUNCATING:
        return truncates(consequence)
    return rule.partition(":")[2] == vid


def drug_response_reason(
    gene: str,
    vid: str | None,
    clinpgx: Mapping[str, str],
    gene_calls: Collection[str],
    apart: str = "",
) -> str:
    """What a drug_response claim in `gene` at allele `vid` rests on (A3s): the ClinPGx
    annotations `clinpgx` names there (`evidence.pharmgkb.by_vid`), else the run's PharmCAT
    call of the gene, when `gene_calls` holds it, else that no annotation is shown at the
    allele, or, where `apart` names those there, that none is on the record's gene and
    medicine."""
    if vid is not None and vid in clinpgx:
        return f"{NO_CONCLUSION}{clinpgx[vid]}"
    if gene in gene_calls:
        return f"graded on the {gene} gene call; {NO_DIRECTION}"
    return f"{APART_CLINPGX_REASON}{apart}" if apart else NO_CLINPGX_REASON


def grade_clinvar(
    *,
    clnsig: str,
    clnrevstat: str,
    gene: str,
    gene_validity: str | None,
    lists: dict[str, GeneList],
    faf_grpmax: float | None,
    dosage: str,
    grading: Grading,
    inheritance: str | None = None,
    male: bool = False,
    haploid: bool = False,
    vid: str | None = None,
    ba1_exceptions: frozenset[str] = frozenset(),
    validity_matched: bool = False,
    validity_source: str | None = None,
    clinpgx: Mapping[str, str] | None = None,
    clinpgx_apart: str = "",
    gene_calls: Collection[str] = frozenset(),
    dominance: Dominance = _NO_DOMINANCE,
    condition: str = "",
    validity_note: str | None = None,
) -> ValidityGrade:
    """Grade one ClinVar claim at a site where the user has `dosage` copies of the allele.

    `lists` holds `acmg_sf`, `carrier_tier3` and `carrier_tier4`; `inheritance` (AD, AR or
    XL) is used only for a gene on none of them. `haploid` says the site has one copy (a male's chrX or chrY
    outside the PARs, `reliability.on_haploid_contig`): a pathogenic or conflicting claim
    with a copy there is hemizygous, a finding under risks whatever the gene's inheritance.
    `faf_grpmax` is gnomAD's filtering allele frequency at `vid`, the claim's GRCh38
    allele; a `vid` in `ba1_exceptions` (`load_ba1_exceptions`) is exempt from BA1 and BS1.
    `gene_validity` is the ClinGen classification `match_curation` gives the claim, and
    `validity_matched` whether a curation of the claim's own disease gave it;
    `validity_source` who gave it, named in the reasons when given (GenCC's, slice 3f),
    `validity_note` the bad rating it outweighs (`CurationMatch.note`).
    `dominance` is what the claim's own diseases say of one copy (`disease.dominance`), and
    `condition` their names.
    A drug_response claim's reason is `drug_response_reason` of its `vid`, `clinpgx` and
    `gene_calls`; where `clinpgx` names annotations it is unassessed at every genotype, carried
    or not: the verdicts are those annotations' own statements. So is a carried one with no
    star that neither an annotation nor a gene call states (UNREVIEWED_DRUG).
    """
    if dosage not in _DOSAGES:
        raise ValueError(f"dosage {dosage!r}: expected one of {sorted(_DOSAGES)}")
    parsed = parse_clnsig(clnsig)
    cls = parsed.cls
    level: Validity | None
    if cls is None:
        level, level_reasons = Validity.LIMITED, []
    elif cls in _UNGRADED:
        level, level_reasons = None, []
    elif cls == "drug_response":
        reason = drug_response_reason(
            gene, vid, clinpgx or {}, gene_calls, clinpgx_apart
        )
        level, level_reasons = Validity.LIMITED, [reason]
    elif parsed.risk_part:
        # CLNREVSTAT reviews the germline part, not the risk term: grade with no stars.
        level, level_reasons = _level(
            cls=cls,
            clnrevstat="",
            gene=gene,
            gene_validity=gene_validity,
            faf_grpmax=faf_grpmax,
            grading=grading,
            vid=vid,
            mode=gene_mode(gene, lists, inheritance),
            ba1_exceptions=ba1_exceptions,
            validity_matched=validity_matched,
            validity_source=validity_source,
        )
        others = [r for r in level_reasons if r != NO_CRITERIA_REASON]
        level_reasons = [RISK_PART_REASON, *others]
    else:
        level, level_reasons = _level(
            cls=cls,
            clnrevstat=clnrevstat,
            gene=gene,
            gene_validity=gene_validity,
            faf_grpmax=faf_grpmax,
            grading=grading,
            vid=vid,
            mode=gene_mode(gene, lists, inheritance),
            ba1_exceptions=ba1_exceptions,
            validity_matched=validity_matched,
            validity_source=validity_source,
        )
    if validity_note and cls in ("pathogenic", "conflicting"):
        level_reasons = [*level_reasons, validity_note]
    kind, topic, kind_reasons = placement(
        cls=cls,
        gene=gene,
        lists=lists,
        dosage=dosage,
        inheritance=inheritance,
        male=male,
        haploid=haploid,
        dominance=dominance,
    )
    if cls == "drug_response" and vid in (clinpgx or {}) and dosage != "unknown":
        kind, topic, kind_reasons = Kind.UNASSESSED, Topic.DRUGS, []
    alone = level_reasons == [NO_CLINPGX_REASON] and not stars(clnrevstat)
    if cls == "drug_response" and alone and dosage in ("1", "2"):
        kind, level_reasons = Kind.UNASSESSED, [UNREVIEWED_DRUG]
    reasons = level_reasons + kind_reasons
    single = dosage == "1" and not haploid and cls in ("pathogenic", "conflicting")
    recessive = gene_mode(gene, lists, inheritance) == "AR"
    risk = single and kind is Kind.FINDING and topic is Topic.RISKS
    return ValidityGrade(
        kind=kind,
        level=level,
        source_level=f"{clnsig} ({stars(clnrevstat)}★)",
        reason="; ".join(reasons) or None,
        topic=topic,
        alert=f"unmapped CLNSIG: {clnsig}" if cls is None else None,
        inheritance=inheritance,
        copies=lost_copies(gene, lists, kind, dominance)
        if single and recessive
        else None,
        heading=one_copy_heading(condition, dominance, recessive=recessive)
        if risk
        else None,
    )
