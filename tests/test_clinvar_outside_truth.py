"""Named ClinVar records graded against what an outside source says of them: each row holds
the record's class and stars as ClinVar's GRCh38 release of 2026-12-08 gives them, gnomAD
v4.1's grpmax FAF95, and the page the class can be read on. No genotype here is a person's."""

import json
from dataclasses import replace
from importlib import resources
from pathlib import Path
from typing import Any

import pytest
from fixtures import clinvar_mini as cv
from fixtures import gvcf_mini as gm

from genokeeper.config import load_grading
from genokeeper.evidence.clingen import Curation
from genokeeper.evidence.clinvar import (
    ABOVE_BS1_NOTE,
    BS1_REASON,
    CFTR_5T_NOTE,
    INHERITANCE_REASON,
    SF_LOSS_NOTES,
    X_LINKED_NOTE,
    clnsig_class,
    grade_clinvar,
)
from genokeeper.evidence.frequency import load_ba1_exceptions
from genokeeper.genelists import load_gene_lists
from genokeeper.panel.build import build_claims, own_genes
from genokeeper.sources.panel import clinvar_statement

LISTS = load_gene_lists()
CLINVAR = "https://www.ncbi.nlm.nih.gov/clinvar/variation"
BS1_PAPER = "https://pmc.ncbi.nlm.nih.gov/articles/PMC12458940/"
PANEL = "reviewed_by_expert_panel"
TWO = "criteria_provided,_multiple_submitters,_no_conflicts"
ONE = "criteria_provided,_single_submitter"
P, LP, PLP = "Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic"
G20210A = (
    "Pathogenic/Likely_pathogenic/Pathogenic,_low_penetrance/Established_risk_allele"
    "|risk_factor"
)
NONSENSE = "SO:0001587|nonsense"
MISSENSE = "SO:0001583|missense_variant"


def _row(
    gene: str,
    clnsig: str,
    revstat: str,
    *,
    faf: float | None = None,
    dosage: str = "1",
    consequence: str = MISSENSE,
    variation_id: int = 1,
) -> dict[str, Any]:
    vid = "GRCh38:chr1:1000:A:G"
    grade = grade_clinvar(
        clnsig=clnsig,
        clnrevstat=revstat,
        gene=gene,
        gene_validity="Definitive",
        validity_matched=True,
        lists=LISTS,
        faf_grpmax=faf,
        dosage=dosage,
        grading=load_grading(),
        vid=vid,
    )
    return clinvar_statement(
        "r",
        variation_id=variation_id,
        vid=vid,
        gene=gene,
        clnsig=clnsig,
        clnrevstat=revstat,
        condition="not provided",
        consequence=consequence,
        grade=grade,
        source_version="20261208",
        lists=LISTS,
    )


# variation id, gene, class, review status, FAF, copies, topic, actionable
ABOVE_BS1 = [
    (38076, "BRCA2", P, PANEL, 0.00018915, "1", "risks", True),  # R2318Ter
    (38260, "BRCA2", LP, PANEL, 0.00019423, "1", "risks", True),  # C3233fs
    (4027, "GAA", P, PANEL, 0.00623351, "2", "risks", True),  # c.-32-13T>G
    (13426, "TTR", PLP, TWO, 0.0161943, "1", "risks", True),  # V142I, also BS1_PAPER
    (37102, "RET", PLP, TWO, 0.00010561, "1", "risks", True),  # V804M, also BS1_PAPER
    (5294, "MUTYH", PLP, TWO, 0.00576855, "2", "risks", True),  # G396D
    (5294, "MUTYH", PLP, TWO, 0.00576855, "1", "carrier", False),
    (5293, "MUTYH", PLP, TWO, 0.00225897, "2", "risks", True),  # Y179C
]


@pytest.mark.parametrize(
    ("variation_id", "gene", "clnsig", "revstat", "faf", "dosage", "topic", "act"),
    ABOVE_BS1,
    ids=[f"{r[1]}-{r[0]}-x{r[5]}" for r in ABOVE_BS1],
)
def test_reviewed_pathogenic_above_bs1_keeps_its_grade(
    variation_id: int,
    gene: str,
    clnsig: str,
    revstat: str,
    faf: float,
    dosage: str,
    topic: str,
    act: bool,
) -> None:
    """`{CLINVAR}/<id>/`: pathogenic, two stars or more, no conflict. BS1 "does not negate
    full variant classification" (BS1_PAPER), so the frequency is a note."""
    row = _row(gene, clnsig, revstat, faf=faf, dosage=dosage, variation_id=variation_id)
    got = (row["kind"], row["validity"], row["topic"], row["actionable"])
    assert got == ("finding", "strong", topic, act), f"{CLINVAR}/{variation_id}/"
    assert row["reason"] == ABOVE_BS1_NOTE


@pytest.mark.parametrize(
    ("variation_id", "gene", "clnsig", "revstat", "faf"),
    [
        (4900849, "EYA1", LP, ONE, 0.168307),
        (3720118, "MYH11", LP, ONE, 5.25e-05),
        (6621, "PPP2R1B", P, "no_assertion_criteria_provided", 0.0131),
        (37123, "G6PD", PLP, TWO, 0.120371),  # above BA1, given no exception list
    ],
)
def test_weakly_reviewed_or_very_common_stays_conflicting(
    variation_id: int, gene: str, clnsig: str, revstat: str, faf: float
) -> None:
    row = _row(gene, clnsig, revstat, faf=faf, variation_id=variation_id)
    assert row["validity"] == "conflicting", f"{CLINVAR}/{variation_id}/"
    assert ABOVE_BS1_NOTE not in row["reason"]


def test_one_star_above_bs1_names_bs1() -> None:
    assert _row("MYH11", LP, ONE, faf=5.25e-05)["reason"] == BS1_REASON


def test_prothrombin_g20210a_is_a_strong_risk() -> None:
    """`{CLINVAR}/13310/`: pathogenic beside an established risk allele, two stars. Its
    frequency is above the fallback BS1 too, so mapping its class alone would hide it."""
    row = _row("F2", G20210A, TWO, faf=0.0146888, variation_id=13310)
    assert (row["kind"], row["validity"], row["topic"]) == (
        "finding",
        "strong",
        "risks",
    )
    assert row["reason"] == f"{ABOVE_BS1_NOTE}; {INHERITANCE_REASON}"
    assert row["source_level"] == f"{G20210A} (2★)"


@pytest.mark.parametrize(
    "clnsig",
    [
        "Likely_pathogenic/Likely_risk_allele",
        "Pathogenic/Likely_risk_allele",
        "Pathogenic/Likely_pathogenic/Established_risk_allele",
        G20210A,
    ],
)
def test_pathogenic_beside_a_risk_allele_is_pathogenic(clnsig: str) -> None:
    assert clnsig_class(clnsig) == "pathogenic"


@pytest.mark.parametrize(
    "clnsig",
    ["Benign/Established_risk_allele", "Pathogenic/Benign/Likely_risk_allele"],
)
def test_other_mixes_with_a_risk_allele_stay_unmapped(clnsig: str) -> None:
    assert clnsig_class(clnsig) is None


def test_the_bs1_note_says_nothing_of_the_risk() -> None:
    """Two copies of MUTYH Y179C are "relatively severe" (PMID 19032956), though it is above
    BS1: how common a variant is does not say how often it causes the disease."""
    for word in ("risk", "chance", "illness", "lower", "penetrance"):
        assert word not in ABOVE_BS1_NOTE


@pytest.mark.parametrize(
    "consequence",
    [
        "SO:0001587|nonsense",
        "SO:0001589|frameshift_variant",
        "SO:0001574|splice_acceptor_variant",
        "SO:0001575|splice_donor_variant",
    ],
)
@pytest.mark.parametrize("gene", ["RYR1", "APOB"])
def test_every_truncating_term_counts(gene: str, consequence: str) -> None:
    row = _row(gene, P, TWO, consequence=f"{MISSENSE},{consequence}")
    assert row["actionable"] is False and SF_LOSS_NOTES[gene] in row["reason"]


@pytest.mark.parametrize(
    ("variation_id", "gene", "clnsig", "revstat"),
    [
        # ClinGen's RYR1 rules: "Loss of function is only a mechanism for autosomal
        # recessive (AR) disease" (https://cspec.genome.network/cspec/
        # SequenceVariantInterpretation/id/GN150); ACMG SF lists malignant hyperthermia.
        (3707090, "RYR1", PLP, TWO),
        # ClinGen dosage: APOB loss of function causes hypobetalipoproteinemia
        # (MONDO:0014252); ACMG SF lists familial hypercholesterolemia.
        (4794201, "APOB", P, ONE),
    ],
)
def test_loss_of_function_for_another_disease_is_not_actionable(
    variation_id: int, gene: str, clnsig: str, revstat: str
) -> None:
    row = _row(gene, clnsig, revstat, consequence=NONSENSE, variation_id=variation_id)
    assert row["kind"] == "finding" and row["topic"] == "risks"
    assert row["actionable"] is False, f"{CLINVAR}/{variation_id}/"
    assert SF_LOSS_NOTES[gene] in row["reason"]
    missense = _row(gene, clnsig, revstat)
    assert missense["actionable"] is True
    assert missense["reason"] is None
    absent = _row(gene, clnsig, revstat, consequence=NONSENSE, dosage="0")
    assert absent["reason"] is None


def test_loss_of_function_stays_actionable_in_other_sf_genes() -> None:
    assert _row("BRCA1", P, TWO, consequence=NONSENSE)["actionable"] is True


# The genes GENEINFO names, in its order, and the MONDO id of a disease the record names.
OWN_GENE = [
    # NM_002528.7(NTHL1):c.244C>T, NTHL1-deficiency tumor predisposition.
    (192319, "TSC2:7249|NTHL1:4913", "MONDO:0100502", "NTHL1"),
    # NM_001162498.3(LPAR6):c.562A>T, hypotrichosis 8.
    (1827, "RB1:5925|LPAR6:10161", "MONDO:0010206", "LPAR6"),
    # The listed gene's own disease keeps it, though the other gene is named first.
    (9000001, "LPAR6:10161|RB1:5925", "MONDO:0008380", "RB1"),
    # No gene's disease is the record's: the listed gene stays.
    (9000002, "LPAR6:10161|RB1:5925", "MONDO:0000001", "RB1"),
]
CURATIONS = {
    "TSC2": [Curation("MONDO:0013199", "Definitive")],
    "NTHL1": [Curation("MONDO:0100502", "Definitive")],
    "RB1": [Curation("MONDO:0008380", "Definitive")],
    "LPAR6": [Curation("MONDO:0010206", "Strong")],
}


def _claims(tmp_path: Path) -> Any:
    fasta = gm.write_fasta(tmp_path / "ref.fa")
    records: list[cv.Record] = []
    for n, (variation_id, genes, mondo, _) in enumerate(OWN_GENE):
        pos = 100 * (n + 1)
        base = gm.ref("chr1", pos)
        info = {
            "CLNSIG": P,
            "CLNREVSTAT": TWO,
            "GENEINFO": genes,
            "CLNDISDB": f"MedGen:C1,MONDO:{mondo}|.",
        }
        records.append(("1", pos, variation_id, base, gm.other_base(base), info))
    clinvar = cv.write_clinvar(tmp_path / "clinvar.vcf.gz", "GRCh38", records)
    return build_claims(clinvar, LISTS, fasta=fasta)


def test_a_claim_is_filed_under_the_gene_of_its_own_disease(tmp_path: Path) -> None:
    """ClinVar names the variant by its own gene; a listed gene that only overlaps it
    never takes the claim, and its report rule, from that gene."""
    claims = own_genes(_claims(tmp_path), CURATIONS)
    got = {c.variation_id: c.gene for c in claims.claims}
    assert got == {i: gene for i, _, _, gene in OWN_GENE}


@pytest.mark.parametrize(
    ("variation_id", "pos", "genes", "names", "consequence", "gene"),
    [
        # NM_001190274.2(FBXO11):c.2758G>T, past the last exon of MSH6.
        (872795, 47808144, ("MSH6", "FBXO11"), "not_provided", NONSENSE, "FBXO11"),
        # The disease's name holds the gene's, whatever the change does.
        (4955028, 47808413, ("MSH6", "FBXO11"), "FBXO11-related_disorders",
         "SO:0001627|intron_variant", "FBXO11"),
        # At an exon of MSH6, by a change that is in no exon, and beside a gene nobody curates.
        (9000003, 47806300, ("MSH6", "FBXO11"), "not_provided", NONSENSE, "MSH6"),
        (9000004, 47809153, ("MSH6", "FBXO11"), "not_provided",
         "SO:0001627|intron_variant", "MSH6"),
        (9000005, 47808144, ("MSH6", "LOC129933706"), "not_provided", NONSENSE, "MSH6"),
        # Up to 20 bases past the last exon, which ends at 47806953; none packaged for the gene.
        (9000006, 47806973, ("MSH6", "FBXO11"), "not_provided", NONSENSE, "MSH6"),
        (9000007, 47806974, ("MSH6", "FBXO11"), "not_provided", NONSENSE, "FBXO11"),
        (9000008, 47808144, ("NOEXONS", "FBXO11"), "not_provided", NONSENSE, "NOEXONS"),
        # Another gene's name that ends in this one's.
        (9000009, 47806300, ("MSH6", "FBXO11"), "LFBXO11-related_disorder", NONSENSE, "MSH6"),
        # A promoter repeat whose diseases name two of its genes: the curated one's.
        (549829, 233760233, ("UGT1A", "UGT1A9", "UGT1A1"),
         "UGT1A9-related_disorder|UGT1A1-related_disorder", "SO:0001627|intron_variant", "UGT1A1"),
    ],
)  # fmt: skip
def test_a_record_of_no_curated_disease_goes_by_its_name_or_its_exon(
    tmp_path: Path, variation_id: int, pos: int, genes: tuple[str, ...], names: str,
    consequence: str, gene: str,
) -> None:  # fmt: skip
    """BR-204: 14 records of FBXO11 were shown as actionable MSH6 findings."""
    known = {
        g: [Curation("MONDO:0032489", "Definitive")]
        for g in ("MSH6", "FBXO11", "UGT1A1")
    }
    found = _claims(tmp_path)
    own = replace(found.claims[0], variation_id=variation_id, pos=pos, genes=genes,
                  gene=genes[0], condition=names, disease_ids=".", consequence=consequence)  # fmt: skip
    assert own_genes(replace(found, claims=[own]), known).claims[0].gene == gene


def test_a_disputed_curation_does_not_take_the_claim(tmp_path: Path) -> None:
    disputed = {**CURATIONS, "NTHL1": [Curation("MONDO:0100502", "Disputed")]}
    claims = own_genes(_claims(tmp_path), disputed)
    assert next(c.gene for c in claims.claims if c.variation_id == 192319) == "TSC2"


def test_the_claims_genes_survive_json(tmp_path: Path) -> None:
    claim = _claims(tmp_path).claims[0]
    assert json.loads(json.dumps(claim.genes)) == ["TSC2", "NTHL1"]


# --- the two alleles above BA1 the list exempts beside ClinGen's nine -----------------------

G6PD_V68M = "GRCh38:chrX:154536002:C:T"
CFTR_5T_VID = "GRCh38:chr7:117548628:GTT:G"


def _above_ba1(
    gene: str, vid: str, variation_id: int, faf: float, dosage: str, **sex: Any
) -> dict[str, Any]:
    grade = grade_clinvar(
        clnsig=PLP,
        clnrevstat=TWO,
        gene=gene,
        gene_validity="Definitive",
        validity_matched=True,
        lists=LISTS,
        faf_grpmax=faf,
        dosage=dosage,
        grading=load_grading(),
        vid=vid,
        ba1_exceptions=load_ba1_exceptions(),
        **sex,
    )
    return clinvar_statement(
        "r",
        variation_id=variation_id,
        vid=vid,
        gene=gene,
        clnsig=PLP,
        clnrevstat=TWO,
        condition="not provided",
        consequence=MISSENSE,
        grade=grade,
        source_version="20261208",
        lists=LISTS,
    )


@pytest.mark.parametrize(
    ("dosage", "sex", "topic", "reason"),
    [
        ("1", {"male": True, "haploid": True}, "risks", "hemizygous (haploid locus)"),
        ("1", {"male": False}, "carrier", X_LINKED_NOTE),
        ("2", {"male": False}, "risks", None),
    ],
    ids=["a man's one copy", "a woman's one copy", "a woman's two copies"],
)
def test_g6pd_a_minus_is_shown(
    dosage: str, sex: dict[str, bool], topic: str, reason: str | None
) -> None:
    """`{CLINVAR}/37123/`: Val68Met, of the common African A- allele: pathogenic for G6PD
    deficiency at two stars, 12% in one group."""
    row = _above_ba1("G6PD", G6PD_V68M, 37123, 0.120371, dosage, **sex)
    assert (row["kind"], row["validity"]) == ("finding", "strong")
    assert (row["topic"], row["reason"]) == (topic, reason)


@pytest.mark.parametrize(("dosage", "topic"), [("1", "carrier"), ("2", "risks")])
def test_cftr_5t_is_shown_with_what_it_means(dosage: str, topic: str) -> None:
    """`{CLINVAR}/242535/`: "5T is not associated with cystic fibrosis when detected in
    isolation" (SCV of Myriad Genetics); it matters in trans with another CFTR variant."""
    row = _above_ba1("CFTR", CFTR_5T_VID, 242535, 0.0576825, dosage)
    assert (row["kind"], row["validity"]) == ("finding", "strong")
    assert (row["topic"], row["reason"]) == (topic, CFTR_5T_NOTE)
    # Both copies: 5T beside a long TG tract on each can itself cause a disorder.
    assert "on both copies" in CFTR_5T_NOTE
    absent = _above_ba1("CFTR", CFTR_5T_VID, 242535, 0.0576825, "0")
    assert absent["reason"] is None


def test_our_own_exceptions_are_marked_apart_with_a_source() -> None:
    path = resources.files("genokeeper").joinpath("resources", "ba1_exceptions.tsv")
    rows = [
        line.split("\t") for line in path.read_text().splitlines() if line[0] != "#"
    ]
    ours = {r[0]: r[3] for r in rows[1:] if "ClinGen" not in r[3]}
    assert set(ours) == {G6PD_V68M, CFTR_5T_VID}
    assert all(s.startswith("Genokeeper;ClinVar:") for s in ours.values())
    assert len(rows[1:]) == 9 + len(ours)
