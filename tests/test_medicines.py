"""What a run says about each medicine (`genokeeper.medicines`), from invented statements."""

import re
from importlib.resources import files
from typing import Any

import pytest

from genokeeper.dashboard import names
from genokeeper.insertions import INSERTION_WORDING
from genokeeper.labels import labels
from genokeeper.medicines import _index, medicines
from genokeeper.pgx.pharmcat import PHARMCAT_GENES
from genokeeper.sources.cnv import LARGE_CONFIRM
from genokeeper.sources.deletions import CONFIRM_BY
from genokeeper.sources.pgx import UGT1A1_28_CONFIRM
from genokeeper.sources.repeats import CONFIRM_TEST, RFC1_CONFIRM
from genokeeper.sources.withheld import CONFIRM_TYPE

NORMAL = "Normal Metabolizer"


def _statement(sid: str, gene: str, claim: dict[str, Any], **changed: Any) -> dict[str, Any]:  # fmt: skip
    row = {
        "id": sid,
        "kind": "finding",
        "topic": "drugs",
        "gene": gene,
        "marker": {"rsid": None, "grch38": None},
        "claim": claim,
        "gene_call": None,
        "reliability": {"level": None},
        "validity": {"level": "strong", "source_level": "CPIC Strong", "reason": None},
        "sources": [{"source": sid.split(":")[0], "id": gene, "version": "1"}],
        **changed,
    }
    return {**row, **labels(row)}


def _gene(gene: str, phenotype: str | None = NORMAL, level: str = "medium", kind: str = "finding", drugs: tuple[str, ...] = ()) -> dict[str, Any]:  # fmt: skip
    call = {"diplotype": "*1/*2", "phenotype": phenotype, "level": level}
    claim = {"type": "pharmcat_gene", "drugs": [{"drug": d} for d in drugs]}
    return _statement(f"pharmcat:{gene}", gene, claim, kind=kind, gene_call=call)


def _noted(drug: str, grade: str = "2A", **changed: Any) -> dict[str, Any]:
    claim = {"type": "pharmgkb_clinical_annotation", "drugs": [{"drug": drug}]}
    validity = {"level": "moderate", "source_level": f"ClinPGx level {grade}", "reason": None}  # fmt: skip
    return _statement("pharmgkb:1", "ADD1", claim, validity=validity, **changed)


GAP = _statement(
    "pharmcat:G6PD-gap", "G6PD", {"type": "pharmcat_gap"}, kind="unassessed"
)
DELETION = _statement("deletions:DPYD:1", "DPYD", {"type": "deletion"},
                      validity={"level": "limited", "source_level": None,
                                "reason": "possible deletion, needs confirmation by MLPA"})  # fmt: skip
HLA = _statement("hla:HLA-C*04:01", "HLA-C", {"type": "hla_allele", "drugs": ["nevirapine"]})  # fmt: skip


def _known(drug: str, *rows: dict[str, Any]) -> dict[str, Any] | None:
    return next((m for m in medicines(rows) if m["name"] == drug), None)


@pytest.mark.parametrize(
    ("drug", "rows", "state"),
    [
        ("codeine", [], "not_read"),
        ("codeine", [_gene("CYP2D6", None, "low", "unassessed")], "not_read"),
        ("codeine", [_gene("CYP2D6")], "typical"),
        ("codeine", [_gene("CYP2D6", "Poor Metabolizer")], "matters"),
        ("codeine", [_gene("CYP2D6", "Poor Metabolizer", "low")], "partly"),
        ("codeine", [_gene("CYP2D6", "Indeterminate")], "partly"),
        # One gene of two read is never the whole answer, and a result comes before it.
        ("amitriptyline", [_gene("CYP2C19")], "partly"),
        ("amitriptyline", [_gene("CYP2C19", "Poor Metabolizer")], "matters"),
        ("amitriptyline", [_gene("CYP2C19"), _gene("CYP2D6")], "typical"),
        # A known gap and a possible deletion keep a typical gene from reading as typical.
        ("rasburicase", [_gene("G6PD", "Normal"), GAP], "partly"),
        ("rasburicase", [_gene("G6PD", "Deficient"), GAP], "matters"),
        ("fluorouracil", [_gene("DPYD"), DELETION], "partly"),
        # A medicine the index does not pair is listed when a statement names it.
        ("quetiapine", [_gene("CYP3A4", drugs=("quetiapine",))], "typical"),
        ("hydrochlorothiazide", [_noted("hydrochlorothiazide")], "note"),
        ("hydrochlorothiazide", [_noted("Hydrochlorothiazide", "1A")], "matters"),
        ("hydrochlorothiazide", [_noted("hydrochlorothiazide", reliability={"level": "low"})], "partly"),
        ("hydrochlorothiazide", [_noted("hydrochlorothiazide", kind="unassessed")], "partly"),
        ("nevirapine", [HLA], "matters"),
    ],
)  # fmt: skip
def test_the_state_of_a_medicine(
    drug: str, rows: list[dict[str, Any]], state: str
) -> None:
    found = _known(drug, *rows)
    assert found is not None and found["state"] == state


def test_what_is_not_checked_is_not_listed() -> None:
    """A medicine only a research, a ClinVar or a closed statement names has no line, and one
    that nothing names has none either."""
    clinvar = {"type": "clinvar_germline", "condition": "Tramadol_response"}
    rows = [
        _noted("quetiapine", topic="research"),
        _statement("clinvar:1", "ABCB1", clinvar),
        _noted("atazanavir", marker={"rsid": "rs7412", "grch38": None}),
    ]
    assert _known("quetiapine", *rows) is None
    for drug, gene in (("tramadol", "CYP2D6"), ("atazanavir", "UGT1A1")):
        found = _known(drug, *rows)
        assert found is not None
        assert [g["gene"] for g in found["genes"]] == [gene]


def test_the_index_names_each_medicine_once_and_only_genes_that_are_called() -> None:
    index = _index()
    assert list(index) == sorted(index) and all(n == n.lower() for n in index)
    for name, (name_ru, genes) in index.items():
        assert re.search("[а-я]", name_ru), name
        assert set(genes) <= PHARMCAT_GENES, name
    assert index["codeine"] == ("кодеин", ("CYP2D6",))


@pytest.mark.parametrize("tab", ["meds", "checks", "sheet", "guide"])
def test_the_tab_says_no_word_that_clears_a_reader(tab: str) -> None:
    """Of a person it says neither "normal" nor "negative", names no dose and gives no
    instruction."""
    told = re.compile(r"\bnormal|negative|healthy|you do not have|\btake\b|avoid|норм|отрицат|здоров|принимайте|избегайте", re.IGNORECASE)  # fmt: skip
    folder = files("genokeeper").joinpath("resources")
    said = folder.joinpath("dashboard", f"tab-{tab}.json").read_text("utf-8")
    if tab == "checks":
        said += folder.joinpath("checks", "checks.tsv").read_text("utf-8")
    assert said and told.findall(said) == []


def test_every_fixed_term_has_its_russian_name() -> None:
    """The packaged HLA conditions, the tests a claim type or a repeat names, and nothing of
    a gene or an allele, which no page translates."""
    known = names()["ru"]
    folder = files("genokeeper").joinpath("resources")
    alleles = folder.joinpath("hla", "alleles.tsv").read_text("utf-8").splitlines()
    rows = [line.split("\t") for line in alleles if not line.startswith("#")]
    at = rows[0].index("condition")
    tests = {
        *CONFIRM_TYPE.values(),
        *CONFIRM_TEST.values(),
        RFC1_CONFIRM,
        LARGE_CONFIRM,
    }
    terms = {row[at] for row in rows[1:]} | tests | {UGT1A1_28_CONFIRM}
    terms |= {
        c.removeprefix("needs confirmation by ")
        for c in (CONFIRM_BY, INSERTION_WORDING.confirm_by)
    }
    assert {term for term in terms if term.lower() not in known} == set()
    lines = folder.joinpath("names_ru.tsv").read_text("utf-8").splitlines()
    terms_ru = [line.split("\t") for line in lines if not line.startswith("#")][1:]
    assert all(len(x) == 2 and re.search("[а-яё]", x[1]) for x in terms_ru)
    assert len({x[0].lower() for x in terms_ru}) == len(terms_ru)
    assert not [x for x in terms_ru if re.search(r"\*\d|\brs\d", x[0])]
