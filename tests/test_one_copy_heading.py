"""What a risk of one copy is headed with (BR-282): the disease one copy can cause, never one
that needs two. No genotype here is a person's; the records are shaped as ClinVar's."""

import json
from dataclasses import replace
from pathlib import Path

import pytest
from fixtures.run_context import run_context

from genokeeper.evidence.clingen import Curation
from genokeeper.evidence.clinvar import (
    ENOUGH_NOTE,
    INHERITANCE_REASON,
    NOT_MATCHED_REASON,
    ONE_COPY_NOTE,
    _one_copy_known,
    screened_loss,
)
from genokeeper.evidence.disease import Dominance
from genokeeper.evidence.gencc import gene_diseases
from genokeeper.genelists import load_screen_genes
from genokeeper.genotype.gvcf import Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.panel.build import Claim, ClaimSet
from genokeeper.phasing import Phase
from genokeeper.query import text_fields
from genokeeper.sources.panel import ClaimsSource, grade_claim
from genokeeper.sources.promote import candidate_pairs, promote_compound_hets
from genokeeper.store.db import Level, RowType

LOST, MISSENSE = "SO:0001587|nonsense", "SO:0001583|missense_variant"


def _curation(
    mondo: int, mode: str, name: str, validity: str = "Definitive"
) -> Curation:
    return Curation(f"MONDO:{mondo}", validity, frozenset({mode}), name)


ADPKD = "autosomal dominant polycystic kidney disease"
CANCER = "ATM-related cancer predisposition"
CLINGEN = {
    "IFT140": [_curation(1, "AD", ADPKD), _curation(2, "AR", "a ciliopathy")],
    "ATM": [_curation(3, "AD", CANCER), _curation(4, "AR", "ataxia-telangiectasia")],
    # A gain of function, and no source says that one lost copy is enough.
    "SLC12A6": [
        _curation(5, "AD", "Charcot-Marie-Tooth disease"),
        _curation(6, "AR", "Andermann syndrome"),
    ],
    # One of the two is a gain of function, and the source does not say which.
    "LZTR1": [
        _curation(7, "AD", "Noonan syndrome"),
        _curation(8, "AD", "schwannomatosis"),
        _curation(9, "AR", "LZTR1 deficiency"),
    ],
    "MEFV": [_curation(13, "SD", "familial Mediterranean fever")],
    "RAD51C": [_curation(14, "AR", "Fanconi anemia group O", "Limited")],
    "TRIM63": [
        _curation(16, "AR", "cardiomyopathy", "Moderate"),
        _curation(16, "AD", "cardiomyopathy", "Disputed"),
    ],
    # Only the loss of its last exons causes it.
    "EPCAM": [_curation(10, "AD", "Lynch syndrome"), _curation(11, "AR", "diarrhea")],
    "PAX3": [_curation(17, "AD", "Waardenburg syndrome")],
    "JPH2": [
        _curation(18, "AD", "dilated cardiomyopathy"),
        _curation(19, "AR", "cardiomyopathy, dilated, 2E"),
    ],
    "TTN": [
        _curation(20, "AR", "TTN-related myopathy"),
        _curation(21, "AD", "TTN-related myopathy, dominant-negative"),
    ],
    "GP1BA": [_curation(22, "AR", "Bernard-Soulier syndrome")],
    "SLC4A1": [_curation(23, "AR", "renal tubular acidosis")],
}
# What GenCC's submitters file, one by one.
GENCC = {
    "IFT140": [
        _curation(24, "AR", "short-rib thoracic dysplasia 9", "Strong"),
        _curation(24, "AR", "short-rib thoracic dysplasia 9", "Limited"),
        _curation(25, "AR", "Leber congenital amaurosis", "Strong"),
        _curation(25, "AD", "Leber congenital amaurosis", "Limited"),
    ],
    # A submitter files the first, dominant by its name, as recessive.
    "MEFV": [_curation(12, "AR", "familial Mediterranean fever, autosomal dominant")],
    "KRT14": [_curation(26, "AR", "epidermolysis bullosa simplex", "Moderate")],
    "PAX3": [_curation(27, "AR", "Waardenburg syndrome type 3", "Strong")],
    "GP1BA": [_curation(22, "AD", "Bernard-Soulier syndrome", "Limited")],
    "SLC4A1": [_curation(23, "AD", "renal tubular acidosis", "Disputed")],
}


def _claims(
    tmp_path: Path,
    gene: str,
    *records: tuple[str, str],
    dosage: str = "1",
    consequence: str = LOST,
    phase: Phase | None = None,
) -> list[dict[str, object]]:
    """The claims of a run that carries `records` (MONDO numbers, names) of `gene`."""
    ctx = replace(
        run_context(tmp_path, male=False),
        curations=CLINGEN,
        diseases=gene_diseases(CLINGEN, GENCC),
        submissions=GENCC,
        gene_level=dict.fromkeys(CLINGEN, "Definitive"),
        inheritance={"IFT140": "AR"},
        haploinsufficient=frozenset({"ATM"}),
    )
    claims = [
        Claim(
            variation_id=n,
            gene=gene,
            clnsig="Pathogenic",
            clnrevstat="criteria_provided,_multiple_submitters,_no_conflicts",
            disease_ids="|".join(f"MONDO:MONDO:{i}" if i else "." for i in ids.split()),
            condition=names,
            chrom="chr16",
            pos=n,
            ref="A",
            alt="G",
            vid=f"GRCh38:chr16:{n}:A:G",
            rsid=None,
            consequence=consequence,
        )
        for n, (ids, names) in enumerate(records, 1)
    ]
    called = Called("x", dosage, RowType.PASS, 50, 30, (15, 15, 0), 0.5, ())
    sure = Reliability(p_wrong=1e-5, level=Level.HIGH, flags=(), warnings=())
    graded = [(claim, called, sure) for claim in claims]
    collected = [ClaimsSource(ClaimSet(claims, len(claims), {}), graded).collect(ctx)]
    given = (ctx.lists, ctx.inheritance, ctx.haploid)
    phases = dict.fromkeys(candidate_pairs(collected, *given), phase) if phase else {}
    (out,) = promote_compound_hets(collected, *given, phases)
    return [json.loads(str(row.statement["claim"])) for row in out.rows]


@pytest.mark.parametrize(
    ("variation_id", "gene", "consequence", "score", "names", "said"),
    [
        # ClinGen's dosage score 3: no disease, for NUS1's was scored for another one.
        (3337414, "NUS1", LOST, True, "", ENOUGH_NOTE.format("a disease")),
        (4167793, "ATM", LOST, True, "", ENOUGH_NOTE.format("a disease")),
        # No such score: the screen's own reason, SLC4A1's spherocytosis and not the acidosis.
        (5023759, "LZTR1", LOST, False, "", "one lost copy can cause schwannomatosis, though ClinGen's dosage list does not say so; without a family history fewer than 1 in 100 people with one fall ill"),
        (958392, "COL4A3", LOST, False, "", "one lost copy can cause Alport syndrome, though ClinGen's dosage list does not say so; often it shows as blood in the urine alone"),
        (2815953, "SLC4A1", LOST, False, "", "one lost copy can cause hereditary spherocytosis, though ClinGen's dosage list does not say so; it is mostly mild"),
        (958392, "COL4A3", MISSENSE, False, "", INHERITANCE_REASON),
        # Neither: the record's own disease, which is one of an overactive protein.
        (3754825, "CARD11", LOST, False, "BENTA_disease", ONE_COPY_NOTE.format("BENTA disease")),
        (3754825, "CARD11", LOST, False, "", INHERITANCE_REASON),
    ],
)  # fmt: skip
def test_one_lost_copy_is_enough_only_by_who_says_so(
    tmp_path: Path, variation_id: int, gene: str, consequence: str, score: bool, names: str, said: str
) -> None:  # fmt: skip
    dominant = {gene: [_curation(1, "AD", "BENTA disease")]}
    ctx = replace(
        run_context(tmp_path, male=False),
        curations=dominant,
        diseases=dominant,
        gene_level={gene: "Definitive"},
        haploinsufficient=frozenset({gene} if score else ()),
    )
    ids = "MONDO:MONDO:1" if names else "."
    vid = "GRCh38:chr6:1:C:T"
    stars = "criteria_provided,_multiple_submitters,_no_conflicts"
    claim = Claim(variation_id, gene, "Pathogenic", stars, ids, names or "not_provided", "chr6", 1, "C", "T", vid, None, consequence)  # fmt: skip
    called = Called("0/1", "1", RowType.PASS, 50, 30, (15, 15), 0.5, ())
    reason = str(grade_claim(claim, called, ctx, None).reason)
    assert reason.removeprefix(f"{NOT_MATCHED_REASON}; ") == said


def test_a_truncating_variant_says_what_a_deletion_does_of_a_milder_disease() -> None:
    """Both halves come from the gene's own row of the screen's table."""
    lost = Dominance(enough=(), loses=True)
    genes = {g: s for g, s in load_screen_genes().items() if s.truncation_is_enough}
    assert any(s.milder for s in genes.values())
    for gene, screened in genes.items():
        said = _one_copy_known(gene, lost)
        assert said and screened_loss(screened).single.startswith(said), gene
        assert (screened.milder or "") in said, gene


CILIOPATHY = ("24 24", "Saldino-Mainzer_dysplasia|Retinitis_pigmentosa_80")


@pytest.mark.parametrize(
    ("gene", "ids", "names", "one", "two"),
    [
        # ClinVar 1980756.
        ("IFT140", *CILIOPATHY, ADPKD, CILIOPATHY[1]),
        ("IFT140", "0", "not_provided", f"{ADPKD}|not_provided", None),
        ("IFT140", "1", "Polycystic_kidney_9", "Polycystic_kidney_9", None),
        ("IFT140", "2 1", "Saldino|PKD_9", "PKD_9", "Saldino"),
        ("ATM", "4", "Ataxia-telangiectasia", CANCER, "Ataxia-telangiectasia"),
        ("ATM", "0 4", "not_provided|A-T", f"{CANCER}|not_provided", "A-T"),
        # Nothing needs two copies here, and the gene's own mode places it: as it was.
        ("ATM", "0", "not_provided", "not_provided", None),
        ("SLC12A6", "6", "Andermann_syndrome", None, "Andermann_syndrome"),
        ("LZTR1", "9", "LZTR1_deficiency", None, "LZTR1_deficiency"),
        ("EPCAM", "11", "Diarrhea_5", None, "Diarrhea_5"),
        # A name that says dominant never needs two copies, whoever files it as recessive.
        ("MEFV", "12", "FMF,_autosomal_dominant", "FMF,_autosomal_dominant", None),
        (
            "ATM",
            "0",
            "Diabetes,_Dominant/Recessive",
            "Diabetes,_Dominant/Recessive",
            None,
        ),
        ("ATM", "4", "SMA,_leg-predominant", CANCER, "SMA,_leg-predominant"),
        # Weak evidence says how a disease is inherited too; disputed evidence does not.
        ("RAD51C", "14", "Fanconi_anemia_O", None, "Fanconi_anemia_O"),
        ("TRIM63", "16", "Cardiomyopathy", None, "Cardiomyopathy"),
        ("GP1BA", "22", "Bernard-Soulier", "Bernard-Soulier", None),
        ("SLC4A1", "23", "Acidosis", None, "Acidosis"),
        # Submitters alone move no name (ClinVar 1048025, 4214)...
        ("KRT14", "26", "EB_simplex", "EB_simplex", None),
        ("PAX3", "27", "Waardenburg_3", "Waardenburg_3", None),
        # ...but in IFT140, and there only where all of them agree.
        ("IFT140", "25", "Leber", f"{ADPKD}|Leber", None),
        # ClinGen calls a wider or a narrower disease of the name dominant.
        ("JPH2", "19", "Cardiomyopathy_2E", "Cardiomyopathy_2E", None),
        ("TTN", "20", "Myopathy", "Myopathy", None),
        # A name that says so, without an ID anybody rates.
        (
            "ATM",
            "3 0",
            "Cancer|Autosomal_recessive_X",
            "Cancer",
            "Autosomal_recessive_X",
        ),
    ],
)
def test_a_risk_of_one_copy_is_headed_with_what_one_copy_causes(
    tmp_path: Path, gene: str, ids: str, names: str, one: str | None, two: str | None
) -> None:
    (claim,) = _claims(tmp_path, gene, (ids, names))
    assert (claim["condition"], claim.get("two_copies_condition")) == (one, two)


def test_a_missense_variant_takes_no_disease_of_a_lost_copy(tmp_path: Path) -> None:
    (claim,) = _claims(tmp_path, "ATM", ("4", "A-T"), consequence=MISSENSE)
    assert (claim["condition"], claim["two_copies_condition"]) == (None, "A-T")


@pytest.mark.parametrize("gene", ["IFT140", "ATM"])
@pytest.mark.parametrize("dosage", ["0", "2", "unknown"])
def test_any_other_genotype_keeps_the_records_names(
    tmp_path: Path, gene: str, dosage: str
) -> None:
    (claim,) = _claims(tmp_path, gene, ("2 4", "X|Y"), dosage=dosage)
    assert claim["condition"] == "X|Y" and "two_copies_condition" not in claim


@pytest.mark.parametrize(
    ("phase", "one", "two"),
    [
        (Phase.IN_CIS, ADPKD, CILIOPATHY[1]),
        (None, ADPKD, CILIOPATHY[1]),
        # Both copies are hit: what two cause leads, and what one does stays named.
        (Phase.IN_TRANS, f"{CILIOPATHY[1]}|{ADPKD}", None),
    ],
)
def test_a_pair_in_trans_is_headed_with_what_two_copies_cause(
    tmp_path: Path, phase: Phase | None, one: str, two: str | None
) -> None:
    for claim in _claims(tmp_path, "IFT140", CILIOPATHY, CILIOPATHY, phase=phase):
        assert (claim["condition"], claim.get("two_copies_condition")) == (one, two)


def test_the_records_own_names_are_still_found(tmp_path: Path) -> None:
    (claim,) = _claims(tmp_path, "IFT140", CILIOPATHY)
    assert CILIOPATHY[1] in text_fields({"claim": claim, "gene": "IFT140", "id": "x"})
