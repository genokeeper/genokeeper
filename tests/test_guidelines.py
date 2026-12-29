"""What the guidelines ask for (`genokeeper.guidelines`), by the packaged table."""

import importlib.util
from pathlib import Path

import pytest

from genokeeper.guidelines import TABLE, Asks, asks, covered, of_gene, used
from genokeeper.pgx.pharmcat import PHARMCAT_GENES

SCRIPT = Path(__file__).parent.parent / "scripts" / "drug_guidelines.py"


def test_the_table_is_what_the_pinned_pharmcat_says() -> None:
    spec = importlib.util.spec_from_file_location("drug_guidelines", SCRIPT)
    assert spec and spec.loader
    script = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(script)
    guidance = script.pinned()
    if guidance is None:
        pytest.skip("the pinned PharmCAT image is not here")
    assert script.table(guidance) == TABLE.read_text("utf-8")


def test_a_guideline_names_its_genes_and_alleles() -> None:
    assert used("phenprocoumon") == {"VKORC1": set()}
    assert used("abacavir") == {"HLA-B": {"*57:01"}}
    assert used("carbamazepine") == {"HLA-A": {"*31:01"}, "HLA-B": {"*15:02", "*15:11"}}
    assert used("belinostat") == {} and "belinostat" not in covered()
    assert {gene for name in covered() for gene in used(name)} <= PHARMCAT_GENES


def test_an_unread_gene_is_no_result_and_a_pair_of_alleles_is_the_closest_word() -> (
    None
):
    read = {"CYP2C9": {"2.0", "*1/*1"}, "VKORC1": {"rs9923231 reference (C)/rs9923231 reference (C)"}}  # fmt: skip
    assert asks("warfarin", read)["DPWG"][0] is Asks.SILENT
    assert asks("amitriptyline", {"CYP2C19": {"Poor Metabolizer"}})["CPIC"] == (Asks.CHANGE, {"CYP2C19", "CYP2D6"})  # fmt: skip
    assert "FDA" not in asks("tacrolimus", {"CYP3A5": {"Normal Metabolizer"}})


@pytest.mark.parametrize(
    ("gene", "phenotype", "asked"),
    [
        ("CYP3A5", "Poor Metabolizer", {Asks.NONE, Asks.SILENT}),
        ("CYP3A5", "Normal Metabolizer", {Asks.CHANGE}),
        ("CYP2C19", "Normal Metabolizer", {Asks.CHANGE, Asks.NONE, Asks.SILENT}),
        ("CYP2C19", "Indeterminate", set()),
        ("VKORC1", "warfarin response", {Asks.ADVICE}),
        ("TPMT", "Intermediate Metabolizer", {Asks.CHANGE}),
    ],
)
def test_what_one_genes_result_asks_for(gene: str, phenotype: str, asked: set[Asks]) -> None:  # fmt: skip
    assert of_gene(gene, {"phenotype": phenotype, "diplotype": "*1/*3"}, {}) == asked
