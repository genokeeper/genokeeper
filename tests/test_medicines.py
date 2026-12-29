"""What a run says about each medicine (`genokeeper.medicines`), from invented statements."""

import re
from importlib.resources import files
from pathlib import Path
from typing import Any

import pytest
from fixtures.store_mini import RUN, Row, seed

from genokeeper.dashboard import messages, names, payload
from genokeeper.insertions import INSERTION_WORDING
from genokeeper.labels import labels
from genokeeper.medicines import (
    _BESIDE,
    _SCREENS,
    Doubt,
    Doubts,
    _about_a_medicine,
    _index,
    _spans,
    doubted,
    medicines,
)
from genokeeper.pgx.pharmcat import PHARMCAT_GENES
from genokeeper.sources.cnv import LARGE_CONFIRM
from genokeeper.sources.deletions import CONFIRM_BY
from genokeeper.sources.pgx import UGT1A1_28_CONFIRM
from genokeeper.sources.repeats import CONFIRM_TEST, RFC1_CONFIRM
from genokeeper.sources.withheld import CONFIRM_TYPE
from genokeeper.store.db import connect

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


HLA = _statement("hla:HLA-C*04:01", "HLA-C", {"type": "hla_allele", "drugs": ["nevirapine"]})  # fmt: skip


def _known(drug: str, *rows: dict[str, Any], doubts: Doubts | None = None) -> dict[str, Any] | None:  # fmt: skip
    return next((m for m in medicines(rows, doubts or {}) if m["name"] == drug), None)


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


DPYD_AT = {"chrom": "chr1", "start": 97_500_000, "end": 97_510_000}
EVENT = {"type": "deletion", **DPYD_AT}
HELD = {"withheld": [{"value": DPYD_AT, "reason": "not calibrated", "confirm": "MLPA"}]}
CLINVAR = {"type": "clinvar_germline", "classification": "Uncertain_significance"}
HARMLESS = {**CLINVAR, "classification": "Benign/Likely_benign"}
DRUG_RECORD = {**CLINVAR, "classification": "drug_response"}
CLINPGX = {"type": "pharmgkb_clinical_annotation", "drugs": [{"drug": "irinotecan"}]}
HEIGHT = {"type": "gwas_association", "condition": "body height"}
WARFARIN = {"type": "gwas_association", "condition": "warfarin measurement"}
LATER = {"type": "added_later"}
UNREAD = {"kind": "unassessed", "dosage": "unknown", "warnings": ["genotype unknown: nocall"]}  # fmt: skip
ABSENT = {"kind": "non_finding", "dosage": "0"}


def _screens(*left_out: str) -> list[Row]:
    """The three screens' own statements, which every run from reads holds."""
    return [
        Row(f"{name}:screen", kind="non_finding", gene=None, level=None, claim={"type": name})
        for name in _SCREENS
        if name not in left_out
    ]  # fmt: skip


def _called(gene: str) -> Row:
    call = {"diplotype": "Reference/Reference", "phenotype": NORMAL, "activity_score": 2.0,
            "callers": {}, "agreed": True, "level": "medium", "warnings": []}  # fmt: skip
    claim = {"type": "pharmcat_gene", "drugs": []}
    return Row(f"pharmcat:{gene}", gene=gene, level=None, topic="drugs", claim=claim, gene_call=call)  # fmt: skip


def _gene_line(tmp_path: Path, rows: list[Row], drug: str = "fluorouracil") -> tuple[str, list[str]]:  # fmt: skip
    """Through the store, as the page reads it: the medicine's state and its gene's doubts."""
    con = connect(tmp_path / "store.duckdb")
    seed(con, rows)
    listed = {m["name"]: m for m in payload(con, None, tmp_path)["medicines"]}
    (gene,) = listed[drug]["genes"]
    return listed[drug]["state"], gene["doubts"]


@pytest.mark.parametrize(
    ("beside", "doubts"),
    [
        # The closed list: read and not carried, or carried and stated harmless.
        (None, []),
        ({"claim": CLINVAR, **ABSENT}, []),
        ({"claim": DRUG_RECORD, **ABSENT}, []),
        ({"claim": CLINPGX, **ABSENT}, []),
        ({"claim": WARFARIN, **ABSENT}, []),
        ({"claim": HARMLESS}, []),
        ({"claim": HARMLESS, "dosage": "2"}, []),
        ({"claim": {"type": "repeat_expansion"}, "kind": "non_finding", "level": None}, []),
        # A common trait's association says nothing of a medicine, read or not.
        ({"claim": HEIGHT}, []),
        ({"claim": HEIGHT, **UNREAD}, []),
        # Elsewhere.
        ({"claim": {**EVENT, "chrom": "chr2"}, "gene": "MSH2"}, []),
        ({"claim": {**EVENT, "start": 1, "end": 97_000_000}, "gene": "AGL"}, []),
        # Carried, of whatever effect, a drug-response record among them.
        ({"claim": CLINVAR}, ["unsettled"]),
        ({"claim": CLINVAR, "dosage": "2", "kind": "watch"}, ["unsettled"]),
        ({"claim": DRUG_RECORD, "reason": "graded on the DPYD gene call"}, ["unsettled"]),
        ({"claim": CLINPGX, "topic": "research"}, ["unsettled"]),
        ({"claim": WARFARIN}, ["unsettled"]),
        ({"claim": {"type": "predicted_variant"}}, ["unsettled"]),
        # Not read.
        ({"claim": CLINVAR, **UNREAD}, ["unread"]),
        ({"claim": HARMLESS, **UNREAD}, ["unread"]),
        ({"claim": CLINVAR, **UNREAD, "dosage": "0"}, ["unread"]),
        ({"claim": DRUG_RECORD, **UNREAD}, ["unread"]),
        ({"claim": CLINPGX, **UNREAD}, ["unread"]),
        ({"claim": WARFARIN, **UNREAD}, ["unread"]),
        ({"claim": CLINVAR, **ABSENT, "level": "low"}, ["unread"]),
        ({"claim": CLINVAR, **ABSENT, "call": False}, ["unread"]),
        ({"claim": {"type": "insertion"}, "kind": "unassessed", "level": None}, ["unread"]),
        ({"claim": {"type": "pharmcat_gap"}, "kind": "unassessed", "level": None}, ["unread"]),
        # An event in it, however likely, withheld or without effect on a disease.
        ({"claim": EVENT, "level": None}, ["unsettled"]),
        ({"claim": EVENT, "level": None, "kind": "non_finding"}, ["unsettled"]),
        ({"claim": {**EVENT, **HELD}, "kind": "unassessed", "level": None}, ["unsettled"]),
        ({"claim": {**DPYD_AT, "type": "large_copy_number"}, "gene": None, "level": None}, ["unsettled"]),
        ({"claim": {"type": "deletion_signals", **HELD}, "kind": "non_finding", "gene": None, "level": None}, ["unsettled"]),
        ({"claim": {**EVENT, "start": "?", "end": None}, "gene": "AGL", "level": None}, ["unsettled"]),
        # A kind of result that this version does not know, or that names none.
        ({"claim": LATER, **ABSENT}, ["unsettled"]),
        ({"claim": {"schema": "x"}, **ABSENT}, ["unsettled"]),
    ],
)  # fmt: skip
def test_typical_is_said_only_beside_what_is_known_to_be_ordinary(
    beside: dict[str, Any] | None, doubts: list[str], tmp_path: Path
) -> None:
    rows = [_called("DPYD"), *_screens()]
    if beside:
        rows.append(Row("other:1", **{"gene": "DPYD", **beside}))
    expected = ("partly" if doubts else "typical", doubts)
    assert _gene_line(tmp_path, rows) == expected


@pytest.mark.parametrize("gene", ["DPYD", "OTHER", None])
@pytest.mark.parametrize("beside", [0, _BESIDE, _BESIDE + 1])
def test_a_variant_belongs_to_a_gene_by_place_first_then_by_name(
    gene: str | None, beside: int, tmp_path: Path
) -> None:
    chrom, _, end = _spans()["DPYD"]
    row = Row("other:1", gene=gene, claim=CLINVAR, chrom=chrom, pos=end + beside)
    near = gene == "DPYD" or beside <= _BESIDE
    state, _ = _gene_line(tmp_path, [_called("DPYD"), *_screens(), row])
    assert state == ("partly" if near else "typical")


def test_a_neighbour_in_mitochondria_is_another_gene(tmp_path: Path) -> None:
    """Its genes stand side by side, so nothing beside MT-RNR1 is its own."""
    chrom, _, end = _spans()["MT-RNR1"]
    for beyond, doubts in ((0, {"MT-RNR1": {Doubt.UNSETTLED}}), (1, {})):
        con = connect(tmp_path / f"{beyond}.duckdb")
        seed(con, [*_screens(), Row("mitomap:1", gene=None, chrom=chrom, pos=end + beyond, claim=LATER)])  # fmt: skip
        assert doubted(con, RUN) == doubts


@pytest.mark.parametrize("gene", sorted(PHARMCAT_GENES))
def test_a_result_of_an_unknown_kind_stops_every_gene(gene: str, tmp_path: Path) -> None:  # fmt: skip
    """However it is tied to the gene: its variant's place, a place in its claim, its name."""
    chrom, start, end = _spans()[gene]
    place = {"chrom": chrom, "start": start - 10, "end": start}
    ties: list[dict[str, Any]] = [
        {"gene": None, "chrom": chrom, "pos": (start + end) // 2, "claim": LATER},
        {"gene": "OTHER", "level": None, "claim": {**LATER, "found": [{"at": place}]}},
        {"gene": gene, "level": None, "claim": LATER},
    ]
    for n, tie in enumerate(ties):
        for kind in ("finding", "watch", "non_finding", "unassessed"):
            con = connect(tmp_path / f"{n}{kind}.duckdb")
            seed(con, [*_screens(), Row("later:1", kind=kind, dosage="0", **tie)])
            assert doubted(con, RUN).get(gene), (tie, kind)


@pytest.mark.parametrize(
    ("left_out", "doubts"),
    [(_SCREENS, ["unscreened"]), (_SCREENS[:1], ["unread"]), ((), [])],
)
def test_a_run_that_looked_for_no_long_change_never_says_typical(
    left_out: tuple[str, ...], doubts: list[str], tmp_path: Path
) -> None:
    """A run from a VCF has no reads to screen; one screen that failed is a part not read."""
    rows = [_called("DPYD"), *_screens(*left_out)]
    state = "partly" if doubts else "typical"
    assert _gene_line(tmp_path, rows) == (state, doubts)


def test_a_screen_that_did_not_run_is_not_one_that_did(tmp_path: Path) -> None:
    rows = [_called("DPYD"), *_screens()]
    for row in rows[1:]:
        row.kind, row.reason = "unassessed", "the screen did not run"
    assert _gene_line(tmp_path, rows) == ("partly", ["unscreened"])


def test_an_hla_type_that_was_withheld_is_not_read(tmp_path: Path) -> None:
    con = connect(tmp_path / "store.duckdb")
    typed = [{"gene": "HLA-A", "alleles": ["A*01:01", "A*02:01"]}, {"gene": "HLA-B", "alleles": None}, 7]  # fmt: skip
    table = Row("hla:table", kind="non_finding", gene=None, level=None, claim={"type": "hla_table", "genes": typed})  # fmt: skip
    seed(con, [*_screens(), table])
    assert doubted(con, RUN) == {"HLA-B": {Doubt.UNREAD}}


@pytest.mark.parametrize(
    ("trait", "about"),
    [
        ("response to anticoagulant", True),
        ("LDL cholesterol change measurement, response to statin", True),
        ("trait in response to thiopurine, Decreased total leukocyte count", True),
        ("adverse effect", True),
        ("peripheral neuropathy, ototoxicity", True),
        ("Stevens-Johnson syndrome, toxic epidermal necrolysis", True),
        ("Drug-induced agranulocytosis", True),
        ("drug allergy", True),
        ("warfarin measurement", True),
        ("clopidogrel metabolite measurement", True),
        ("methadone dose measurement", True),
        ("treatment resistant depression", True),
        # Who takes a medicine is who has the disease.
        ("aspirin use measurement", False),
        ("drug use measurement, gout", False),
        ("aspirin use measurement, response to anticoagulant", True),
        ("bilirubin measurement", False),
        ("metabolite measurement", False),
        ("nontoxic goiter", False),
        ("natural cytotoxicity triggering receptor 3 measurement", False),
        ("tumor necrosis factor alpha-induced protein 3 measurement", False),
        # Nothing to judge by.
        ("", True),
        (None, True),
        (["body height"], True),
    ],
)
def test_which_traits_are_about_a_medicine(trait: Any, about: bool) -> None:
    assert _about_a_medicine(trait) is about


@pytest.mark.parametrize(
    "claim",
    [
        ["not", "an object"],
        "text",
        {"type": ["pharmcat_gene"], "drugs": "codeine"},
        {"type": "hla_allele", "drugs": [None, 5, {"drug": None}, {"name": "x"}, ""]},
        {"type": "hla_table", "genes": 3},
        {"type": "deletion", "chrom": 1, "start": [], "end": {}},
    ],
)
def test_one_malformed_statement_does_not_stop_the_tab(claim: Any, tmp_path: Path) -> None:  # fmt: skip
    con = connect(tmp_path / "store.duckdb")
    seed(con, [_called("CYP2D6"), *_screens(), Row("other:1", gene="DPYD", topic="drugs", claim=claim)])  # fmt: skip
    assert "DPYD" in doubted(con, RUN) or claim == {"type": "hla_table", "genes": 3}
    row = {**_gene("DPYD"), "claim": claim, "gene": "DPYD"}
    assert _known("codeine", _gene("CYP2D6"), row) is not None


def test_a_poorly_read_gene_is_doubted(tmp_path: Path) -> None:
    con = connect(tmp_path / "store.duckdb")
    seed(con, _screens())
    for gene, reliable in (("RYR1", False), ("CFTR", True), ("BRCA1", False)):
        con.execute("INSERT INTO coverage (run_id, gene, reliable) VALUES (?, ?, ?)", [RUN, gene, reliable])  # fmt: skip
    assert doubted(con, RUN) == {"RYR1": {Doubt.UNREAD}}


def test_a_doubt_never_hides_a_result_that_matters() -> None:
    """Nor one of low reliability, whose own words say more than the doubt."""
    for gene, state, shown in (
        (_gene("DPYD"), "partly", ["unread"]),
        (_gene("DPYD", level="low"), "partly", []),
        (_gene("DPYD", "Poor Metabolizer"), "matters", []),
    ):
        found = _known("fluorouracil", gene, doubts={"DPYD": {Doubt.UNREAD}})
        assert found is not None and found["state"] == state
        assert found["genes"][0]["doubts"] == shown


def test_the_place_of_every_gene_pharmcat_calls_is_known() -> None:
    assert _spans().keys() == PHARMCAT_GENES
    assert all(0 < lo < hi for _, lo, hi in _spans().values())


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


@pytest.mark.parametrize("tab", ["meds", "checks", "sheet"])
def test_the_tab_says_no_word_that_clears_a_reader(tab: str) -> None:
    """Of a person it says neither "normal" nor "negative", names no dose and gives no
    instruction."""
    told = re.compile(r"\bnormal|negative|healthy|you do not have|\btake\b|avoid|норм|отрицат|здоров|принимайте|избегайте", re.IGNORECASE)  # fmt: skip
    folder = files("genokeeper").joinpath("resources")
    said = folder.joinpath("dashboard", f"tab-{tab}.json").read_text("utf-8")
    if tab == "checks":
        said += folder.joinpath("checks", "checks.tsv").read_text("utf-8")
    assert said and told.findall(said) == []
    assert messages("en")["medicine_doubts"].keys() == set(Doubt)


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
