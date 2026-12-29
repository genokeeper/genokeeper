"""ClinVar's class for a disease beside a record whose class in the VCF is a drug response alone
(BR-202): the packaged list, the second claim it gives, and what a person carrying it sees.
No genotype here is a person's."""

import json
from collections import Counter
from dataclasses import replace
from pathlib import Path

import pytest
from fixtures import clinvar_mini as cv
from fixtures import gvcf_mini as gm
from fixtures.faf_mini import write_faf_table

from genokeeper.config import load_grading
from genokeeper.evidence.clingen import Curation
from genokeeper.evidence.clinvar import (
    ABOVE_BS1_NOTE,
    FACTOR_V_LEIDEN_NOTE,
    UNREVIEWED_DISEASE,
    stars,
)
from genokeeper.evidence.frequency import FafTable
from genokeeper.genelists import load_gene_lists
from genokeeper.genotype.gvcf import Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.panel.build import (
    ClaimSet,
    build_claims,
    load_disease_classes,
    parse_disease_classes,
)
from genokeeper.phasing import Phase
from genokeeper.sources import Collected, Fields, RunContext
from genokeeper.sources.panel import ClaimsSource
from genokeeper.sources.promote import candidate_pairs, promote_compound_hets
from genokeeper.store.db import Level, RowType

LISTS = load_gene_lists()
PANEL = "reviewed_by_expert_panel"
ONE = "criteria_provided,_single_submitter"
TWO = "criteria_provided,_multiple_submitters,_no_conflicts"
GENES = {17626: "CACNA1S", 53365: "CFTR", 432: "DPYD", 642: "F5", 12984: "RYR1"}
# The curation of each disease the list names, in the files of 2026-12-13: ClinGen's, and
# GenCC's for DPYD, which ClinGen does not curate.
CURATED = {
    "CACNA1S": Curation("MONDO:0011163", "Moderate", frozenset({"AD"}), "MHS5"),
    "CFTR": Curation("MONDO:0009061", "Definitive", frozenset({"AR"}), "CF"),
    "DPYD": Curation("MONDO:0010130", "Definitive", frozenset({"AR"}), "DPD"),
    "F5": Curation("MONDO:0008560", "Definitive", frozenset({"AD"}), "thrombophilia"),
    "RYR1": Curation("MONDO:0007783", "Definitive", frozenset({"AD"}), "MHS1"),
}
LEIDEN_FAF = 0.0351821  # gnomAD v4.1, grpmax FAF95


def _claims(tmp_path: Path, *records: tuple[int, str, str]) -> ClaimSet:
    """The claims of `(variation id, gene, CLNSIG)` records at made-up places on chr1."""
    rows: list[cv.Record] = []
    for n, (number, gene, clnsig) in enumerate(records):
        pos = 100 * (n + 1)
        base = gm.ref("chr1", pos)
        info = {"CLNREVSTAT": PANEL, "GENEINFO": f"{gene}:1", "CLNSIG": clnsig}
        rows.append(("1", pos, number, base, gm.other_base(base), info))
    vcf = cv.write_clinvar(tmp_path / "clinvar38.vcf.gz", "GRCh38", rows)
    return build_claims(vcf, LISTS, fasta=gm.write_fasta(tmp_path / "ref.fa"))


def _collect(tmp_path: Path, found: ClaimSet, dosage: str) -> Collected:
    called = Called(
        gt={"0": "0/0", "1": "0/1", "2": "1/1"}[dosage],
        dosage=dosage,
        row_type=RowType.PASS,
        gq=50,
        dp=30,
        ad=(15, 15, 0),
        vaf=0.5,
        warnings=(),
    )
    graded = Reliability(p_wrong=1e-5, level=Level.HIGH, flags=(), warnings=())
    faf = {c.vid: LEIDEN_FAF for c in found.claims if c.variation_id == 642}
    curations = {gene: [c] for gene, c in CURATED.items()}
    ctx = RunContext(
        run_id="r",
        lists=LISTS,
        grading=load_grading(),
        curations=curations,
        gene_level={gene: c.classification for gene, c in CURATED.items()},
        faf=FafTable.open(write_faf_table(tmp_path / "faf", faf)),
        ba1_exceptions=frozenset(),
        inheritance={"DPYD": "AR"},  # as CGD has it; F5 is not in it
        male=False,
        haploid=lambda _chrom, _pos: False,
        source_version="20261208",
        diseases=curations,
    )
    return ClaimsSource(found, [(c, called, graded) for c in found.claims]).collect(ctx)


def _rows(collected: Collected) -> dict[str, Fields]:
    return {str(r.statement["statement_id"]): r.statement for r in collected.rows}


def test_the_packaged_list() -> None:
    classes = load_disease_classes()
    text = Path("src/genokeeper/resources/clinvar_disease_classes.tsv").read_text()
    genes = Counter(
        x.split("\t")[1] for x in text.splitlines() if x[0] not in "#v" and x
    )
    reviewed = {n: c for n, [c, *_] in classes.items() if stars(c.clnrevstat) > 1}
    assert genes == {"DPYD": 8, "CFTR": 5, "CACNA1S": 2, "RYR1": 2, "F5": 1, "EGFR": 5,
                     "MT-RNR1": 3, "KCNJ11": 1, "ALDH2": 1, "SLCO1B1": 1, "SLC19A1": 1}  # fmt: skip
    assert len(reviewed) == 16 and set(GENES) <= set(reviewed)
    # Conflicting for cystic fibrosis itself, though two stars for a CFTR-related disorder.
    assert not {53688, 35866} & set(classes)


@pytest.mark.parametrize(
    ("dosage", "kind", "topic", "note"),
    [
        ("0", "non_finding", None, False),
        ("1", "finding", "risks", True),
        ("2", "finding", "risks", False),
    ],
)
def test_factor_v_leiden_is_a_strong_risk_beside_its_drug_row(
    tmp_path: Path, dosage: str, kind: str, topic: str | None, note: bool
) -> None:
    found = _claims(tmp_path, (642, "F5", "drug_response"))
    rows = _rows(_collect(tmp_path, found, dosage))
    assert list(rows) == ["clinvar:642", "clinvar:642:RCV000454249"]
    drug, disease = rows.values()
    assert disease["vid"] == drug["vid"]
    assert (drug["validity"], drug["source_level"]) == ("limited", "drug_response (3★)")
    assert FACTOR_V_LEIDEN_NOTE not in str(drug["reason"])
    assert (disease["kind"], disease["topic"]) == (kind, topic)
    assert disease["validity"] == "strong"
    reasons = [ABOVE_BS1_NOTE] + [FACTOR_V_LEIDEN_NOTE] * note
    assert disease["reason"] == "; ".join(reasons)
    claim = json.loads(str(disease["claim"]))
    assert claim["condition"] == "Thrombophilia_due_to_activated_protein_C_resistance"
    assert claim["variation_id"] == 642 and disease["source_id"] == "642"


@pytest.mark.parametrize("dosage", ["1", "2"])
def test_factor_v_leiden_reads_the_same_when_the_vcf_gives_the_disease_class(
    tmp_path: Path, dosage: str
) -> None:
    """Then the list adds no row, and the record names F5's recessive deficiency too."""
    clnsig = "Pathogenic/Pathogenic,_low_penetrance|drug_response"
    found = _claims(tmp_path, (642, "F5", clnsig))
    whole = replace(
        found.claims[0],
        clnrevstat=TWO,
        disease_ids="MONDO:MONDO:0009210|MONDO:MONDO:0008560",
        condition="Hereditary_factor_V_deficiency_disease|Thrombophilia",
    )
    rows = _rows(_collect(tmp_path, replace(found, claims=[whole]), dosage))
    row = rows["clinvar:642"]
    assert (row["kind"], row["topic"], row["validity"]) == (
        "finding",
        "risks",
        "strong",
    )
    reasons = [ABOVE_BS1_NOTE] + [FACTOR_V_LEIDEN_NOTE] * (dosage == "1")
    assert row["reason"] == "; ".join(reasons)


@pytest.mark.parametrize(
    ("number", "one", "two", "actionable"),
    [
        (53365, ("finding", "carrier"), ("finding", "risks"), False),
        (432, ("non_finding", None), ("finding", "risks"), False),
        (12984, ("finding", "risks"), ("finding", "risks"), True),
        (17626, ("finding", "risks"), ("finding", "risks"), True),
    ],
)
def test_what_one_and_two_copies_of_each_gene_give(
    tmp_path: Path,
    number: int,
    one: tuple[str, str | None],
    two: tuple[str, str | None],
    actionable: bool,
) -> None:
    found = _claims(tmp_path, (number, GENES[number], "drug_response"))
    for dosage, expected in (("1", one), ("2", two)):
        disease = list(_rows(_collect(tmp_path, found, dosage)).values())[1]
        assert (disease["kind"], disease["topic"]) == expected
        assert disease["validity"] == "strong" and disease["actionable"] is actionable


@pytest.mark.parametrize(
    ("number", "clnsig"),
    [(642, "Pathogenic|drug_response"), (642, "Pathogenic"), (643, "drug_response")],
)
def test_only_a_listed_record_of_a_drug_class_alone_gives_a_second_claim(
    tmp_path: Path, number: int, clnsig: str
) -> None:
    found = _claims(tmp_path, (number, "F5", clnsig))
    assert [(c.clnsig, c.rcv) for c in found.claims] == [(clnsig, "")]
    assert found.input_rows == 1


def test_the_second_claim_is_accounted(tmp_path: Path) -> None:
    found = _claims(tmp_path, (642, "F5", "drug_response"), (7, "F5", "Benign"))
    assert (len(found.claims), found.input_rows) == (2, 3)
    assert found.input_rows == len(found.claims) + sum(found.dropped.values())


@pytest.mark.parametrize(
    ("phase", "topic"), [(Phase.IN_TRANS, "risks"), (Phase.IN_CIS, "carrier")]
)
def test_a_listed_cftr_variant_pairs_with_another(
    tmp_path: Path, phase: Phase, topic: str
) -> None:
    """One copy each of a listed variant and of an ordinary pathogenic one: phasing is asked
    about the pair, and its answer places both; the drug row stays as it was."""
    found = _claims(
        tmp_path, (53365, "CFTR", "drug_response"), (7105, "CFTR", "Pathogenic")
    )
    found = replace(
        found,
        claims=[replace(c, disease_ids="MONDO:MONDO:0009061") for c in found.claims],
    )
    collected = [_collect(tmp_path, found, "1")]
    pairs = candidate_pairs(collected, LISTS, {}, lambda _chrom, _pos: False)
    assert len(pairs) == 1
    (after,) = promote_compound_hets(
        collected, LISTS, {}, lambda _chrom, _pos: False, {pairs[0]: phase}
    )
    before, rows = _rows(collected[0]), _rows(after)
    assert rows["clinvar:53365:RCV000577633"]["topic"] == topic
    assert rows["clinvar:7105"]["topic"] == topic
    assert rows["clinvar:53365"] == before["clinvar:53365"]


def test_a_class_of_few_stars_is_stated_and_draws_no_conclusion(tmp_path: Path) -> None:
    """BR-217: DPYD 435, no star, beside an ordinary pathogenic record of the gene: it is
    unassessed when carried, and is no half of a pair."""
    found = _claims(tmp_path, (435, "DPYD", "drug_response"), (7, "DPYD", "Pathogenic"))
    for dosage, kind in (
        ("0", "non_finding"),
        ("1", "unassessed"),
        ("2", "unassessed"),
    ):
        row = _rows(_collect(tmp_path, found, dosage))["clinvar:435:RCV000000464"]
        assert row["kind"] == kind and row["actionable"] is False
        assert str(row["reason"]).startswith(UNREVIEWED_DISEASE) is (dosage != "0")
    collected = [_collect(tmp_path, found, "1")]
    assert candidate_pairs(collected, LISTS, {"DPYD": "AR"}, lambda *_: False) == []
    after = promote_compound_hets(collected, LISTS, {"DPYD": "AR"}, lambda *_: False)
    alone = [_collect(tmp_path, _claims(tmp_path, (7, "DPYD", "Pathogenic")), "1")]
    (apart,) = promote_compound_hets(alone, LISTS, {"DPYD": "AR"}, lambda *_: False)
    both, one = (_rows(c)["clinvar:7"] for c in (after[0], apart))
    assert (both["kind"], both["reason"]) == (one["kind"], one["reason"])


HEADER = "variation_id\tgene\trcv\tclnsig\tclnrevstat\tmondo\tcondition\tvcv\n"
GOOD = f"1\tA\tRCV000000001\tPathogenic\t{TWO}\tMONDO:0000001\tX\tVCV000000001.1\n"


def test_a_well_formed_list_is_read() -> None:
    ((only,),) = parse_disease_classes(HEADER + GOOD).values()
    assert only.disease_ids == "MONDO:MONDO:0000001"


@pytest.mark.parametrize(
    "text",
    [
        GOOD,
        HEADER + GOOD + GOOD,
        HEADER + GOOD.replace("\tVCV000000001.1", ""),
        HEADER + GOOD.replace("Pathogenic", "drug_response"),
        HEADER + GOOD + GOOD.replace("RCV000000001", "RCV000000002").replace(TWO, ONE),
        HEADER + GOOD.replace("MONDO:0000001", "OMIM:1"),
    ],
    ids=[
        "no header",
        "duplicate",
        "short",
        "class",
        "one star beside two",
        "no MONDO ID",
    ],
)
def test_a_malformed_list_is_refused(text: str) -> None:
    with pytest.raises(ValueError):
        parse_disease_classes(text)
