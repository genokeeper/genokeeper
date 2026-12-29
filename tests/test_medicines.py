"""What a run says about each medicine (`genokeeper.medicines`), from invented statements."""

import json
import re
from dataclasses import replace
from importlib.resources import files
from pathlib import Path
from typing import Any

import pytest
from fixtures.store_mini import RUN, Row, seed
from test_dashboard import _rendered

from genokeeper.dashboard import messages, names, payload
from genokeeper.evidence.pgx import MISSING
from genokeeper.guidelines import covered
from genokeeper.insertions import INSERTION_WORDING
from genokeeper.labels import labels
from genokeeper.lang import LANGUAGES
from genokeeper.medicines import (
    _BESIDE,
    SHOWN,
    Beside,
    State,
    _about_a_medicine,
    _index,
    _spans,
    held,
    medicines,
    searched,
)
from genokeeper.pgx.pharmcat import PHARMCAT_GENES, GeneResult
from genokeeper.sources.cnv import LARGE_CONFIRM
from genokeeper.sources.deletions import CONFIRM_BY
from genokeeper.sources.pgx import UGT1A1_28_CONFIRM, _score, pgx_claim
from genokeeper.sources.pharmgkb import DIRECTION_UNREAD, NO_DIPLOTYPE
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
        "genotype": None,
        "claim": claim,
        "gene_call": None,
        "reliability": {"level": None},
        "validity": {"level": "strong", "source_level": "CPIC Strong", "reason": None},
        "sources": [{"source": sid.split(":")[0], "id": gene, "version": "1"}],
        **changed,
    }
    return {**row, **labels(row)}


def _gene(gene: str, phenotype: str | None = NORMAL, level: str = "medium", kind: str = "finding", **call: Any) -> dict[str, Any]:  # fmt: skip
    called = {"diplotype": "*1/*2", "phenotype": phenotype, "level": level, **call}
    return _statement(f"pharmcat:{gene}", gene, {"type": "pharmcat_gene", "drugs": []}, kind=kind, gene_call=called)  # fmt: skip


def _hla(gene: str, *alleles: str, positive: str = "") -> dict[str, Any]:
    said = (f"{a} {'positive' if a == positive else 'negative'}" for a in alleles)
    return _gene(gene, "; ".join(said))


HLA_A = _hla("HLA-A", "*31:01")
VKORC1 = "rs9923231 variant (T)/rs9923231 variant (T)"


def _noted(drug: str, grade: str = "2A", **changed: Any) -> dict[str, Any]:
    claim = {"type": "pharmgkb_clinical_annotation", "drugs": [{"drug": drug}]}
    validity = {"level": "moderate", "source_level": f"ClinPGx level {grade}", "reason": None}  # fmt: skip
    return _statement("pharmgkb:1", "ADD1", claim, validity=validity, **changed)


HLA = _statement("hla:HLA-C*04:01", "HLA-C", {"type": "hla_allele", "drugs": ["nevirapine"]})  # fmt: skip


def _known(drug: str, *rows: dict[str, Any]) -> dict[str, Any] | None:  # fmt: skip
    return next((m for m in medicines(rows, {}) if m["name"] == drug), None)


@pytest.mark.parametrize(
    ("drug", "rows", "state"),
    [
        ("codeine", [], "not_read"),
        ("codeine", [_gene("CYP2D6", None, "low", "unassessed")], "not_read"),
        ("codeine", [_gene("CYP2D6", activity_score=2.0)], "no_change"),
        ("codeine", [_gene("CYP2D6", "Poor Metabolizer", activity_score=0.0)], "matters"),
        ("codeine", [_gene("CYP2D6", "Poor Metabolizer", "low", activity_score=0.0)], "partly"),
        ("codeine", [_gene("CYP2D6", "Indeterminate", activity_score=None)], "partly"),
        # One gene of two read is never the whole answer, and a result comes before it.
        ("amitriptyline", [_gene("CYP2C19")], "partly"),
        ("amitriptyline", [_gene("CYP2C19", "Poor Metabolizer")], "matters"),
        ("amitriptyline", [_gene("CYP2C19"), _gene("CYP2D6", activity_score=2.0)], "no_change"),
        # A normal gene can ask for a change, and one that is not can ask for none.
        ("tacrolimus", [_gene("CYP3A5")], "matters"),
        ("tacrolimus", [_gene("CYP3A5", "Poor Metabolizer")], "no_change"),
        ("phenprocoumon", [], "not_read"),
        ("phenprocoumon", [_gene("CYP2C9", activity_score=2.0)], "not_read"),
        ("phenprocoumon", [_gene("VKORC1", None, diplotype=VKORC1)], "matters"),
        # By hand: advice, not change, for whoever has no variant that it works on.
        ("ivacaftor", [_gene("CFTR", "ivacaftor non-responsive in CF patients", diplotype="Reference/Reference")], "advice"),
        ("ivacaftor", [_gene("CFTR", "ivacaftor responsive in CF patients", diplotype="G551D/Reference")], "no_change"),
        # An allele is about the medicines whose guideline names it.
        *((drug, [_hla("HLA-B", "*15:02", "*57:01", "*58:01", positive="*57:01")], state) for drug, state in
          (("abacavir", "matters"), ("oxcarbazepine", "no_change"), ("lamotrigine", "no_recommendation"))),
        # DPWG's flucloxacillin speaks only of those who carry it.
        ("flucloxacillin", [_hla("HLA-B", "*57:01")], "no_recommendation"),
        # DPWG's carbamazepine goes by HLA-B*15:11 too, which PharmCAT does not type.
        ("carbamazepine", [HLA_A, _hla("HLA-B", "*15:02")], "partly"),
        ("carbamazepine", [HLA_A, _hla("HLA-B", "*15:02", positive="*15:02")], "matters"),
        ("gentamicin", [_gene("MT-RNR1", "normal risk of aminoglycoside-induced hearing loss")], "advice"),
        # Without a guideline there is no change to speak of; an FDA text says the change it asks for.
        ("brivaracetam", [_gene("CYP2C19")], "no_guideline"),
        ("brivaracetam", [], "no_guideline"),
        ("belinostat", [_gene("UGT1A1", "Poor Metabolizer", diplotype="*28/*28")], "matters"),
        # A gene the guideline goes by and the run did not read comes before a note.
        ("codeine", [_noted("codeine")], "not_read"),
        ("codeine", [_noted("codeine"), _gene("CYP2D6", activity_score=2.0)], "note"),
        ("hydrochlorothiazide", [_noted("hydrochlorothiazide")], "note"),
        ("hydrochlorothiazide", [_noted("Hydrochlorothiazide", "1A")], "matters"),
        ("hydrochlorothiazide", [_noted("hydrochlorothiazide", reliability={"level": "low"})], "partly"),
        ("hydrochlorothiazide", [_noted("hydrochlorothiazide", kind="unassessed")], "no_guideline"),
        ("nevirapine", [HLA], "matters"),
    ],
)  # fmt: skip
def test_the_state_of_a_medicine(
    drug: str, rows: list[dict[str, Any]], state: str
) -> None:
    found = _known(drug, *rows)
    assert found is not None and found["state"] == state


def test_a_line_shows_the_gene_and_the_alleles_the_text_on_the_medicine_goes_by() -> None:  # fmt: skip
    abacavir = _known("abacavir", _hla("HLA-B", "*15:02", "*57:01", positive="*57:01"))
    assert abacavir and [g["alleles"] for g in abacavir["genes"]] == ["*57:01 positive"]
    # The FDA's on a gene that CPIC's guideline (G6PD) does not go by.
    primaquine = _known("primaquine", _gene("CYP2D6", "Poor Metabolizer", activity_score=0.0))  # fmt: skip
    assert primaquine and primaquine["guidelines"] == ["FDA"]
    assert [g["gene"] for g in primaquine["genes"]] == ["CYP2D6", "G6PD"]


DPYD_AT = {"chrom": "chr1", "start": 97_500_000, "end": 97_510_000}
EVENT = {"type": "deletion", **DPYD_AT}
HELD = {"withheld": [{"value": DPYD_AT, "reason": "not calibrated", "confirm": "MLPA"}]}
CLINVAR = {"type": "clinvar_germline", "classification": "Uncertain_significance"}
HARMLESS = {**CLINVAR, "classification": "Benign/Likely_benign"}
HARMFUL = {**CLINVAR, "classification": "Pathogenic"}
WARFARIN_RECORD = {**CLINVAR, "classification": "drug_response", "condition": "not_specified|warfarin_response_-_Dosage"}  # fmt: skip
CLINPGX = {"type": "pharmgkb_clinical_annotation", "drugs": [{"drug": "irinotecan"}]}
HEIGHT = {"type": "gwas_association", "condition": "body height"}
RESPONSE = {"type": "gwas_association", "condition": "response to anticoagulant"}
LATER = {"type": "added_later"}
UNREAD = {"kind": "unassessed", "dosage": "unknown", "warnings": ["genotype unknown: nocall"]}  # fmt: skip
ABSENT = {"kind": "non_finding", "dosage": "0"}


CALL = {"callers": {}, "agreed": True, "level": "medium", "warnings": []}


def _called(gene: str, reason: str | None = None) -> Row:
    call = {**CALL, "diplotype": "Reference/Reference", "phenotype": NORMAL, "activity_score": 2.0}  # fmt: skip
    claim = {"type": "pharmcat_gene", "drugs": []}
    return Row(f"pharmcat:{gene}", gene=gene, level=None, topic="drugs", claim=claim, gene_call=call, reason=reason)  # fmt: skip


def _data(tmp_path: Path, *rows: Row) -> dict[str, Any]:
    """The page's data, through the store."""
    con = connect(tmp_path / "store.duckdb")
    seed(con, list(rows))
    return payload(con, None, tmp_path)


def _reported(gene: str, diplotype: str, phenotype: str, score: str | None) -> Row:
    """A gene result as `sources.pgx` stores it from PharmCAT's report."""
    result = GeneResult(gene, diplotype, phenotype, score, "MATCHER", (), ())
    call = {**CALL, "diplotype": diplotype, "phenotype": phenotype, "activity_score": _score(score)}  # fmt: skip
    return Row(f"pharmcat:{gene}", gene=gene, level=None, topic="drugs", claim=json.loads(pgx_claim(result)), gene_call=call)  # fmt: skip


POOR, BETWEEN, RAPID = (f"{x} Metabolizer" for x in ("Poor", "Intermediate", "Ultrarapid"))  # fmt: skip


@pytest.mark.parametrize(
    ("result", "states"),
    [
        (("DPYD", "*2A/*2A", POOR, "0.0"), {"fluorouracil": "matters", "capecitabine": "matters"}),
        (("DPYD", "Reference/*2A", BETWEEN, "1.0"), {"fluorouracil": "matters", "capecitabine": "matters"}),
        (("CYP2C9", "*3/*3", POOR, "0.0"), {"celecoxib": "matters", "siponimod": "matters"}),
        # DPWG's word on the pair comes before the one on its score, which asks for a change.
        (("CYP2C9", "*1/*2", BETWEEN, "1.5"), {"siponimod": "no_change"}),
        (("CYP2D6", "*4/*4", POOR, "0.0"), {"codeine": "matters", "tramadol": "matters", "tamoxifen": "matters", "ondansetron": "no_recommendation"}),
        (("CYP2D6", "*4/*41", BETWEEN, "0.5"), {"codeine": "matters", "tropisetron": "no_recommendation", "haloperidol": "no_change"}),
        (("CYP2D6", "*1/*4", BETWEEN, "1.0"), {"codeine": "matters", "ondansetron": "no_recommendation"}),
        (("CYP2D6", "*1/*1", NORMAL, "2.0"), {"codeine": "no_change", "ondansetron": "no_change", "flecainide": "no_recommendation"}),
        # The number is of neither: the claim's text says both, and no change only if both do.
        (("CYP2D6", "*1/*4 or *1/*1", f"{BETWEEN} or {NORMAL}", "1.0 or 2.0"), {"tamoxifen": "matters", "ondansetron": "no_recommendation"}),
        (("CYP2D6", "*1/*1x3", RAPID, "≥3.0"), {"codeine": "matters", "tramadol": "matters", "ondansetron": "matters", "hydrocodone": "no_recommendation",
                                               "fluvoxamine": "no_recommendation"}),
        (("CYP2C19", "*17/*17", RAPID, None), {"clopidogrel": "no_change", "citalopram": "matters"}),
    ],
)  # fmt: skip
def test_an_activity_score_is_read_as_the_store_returns_it(
    result: tuple[str, str, str, str | None], states: dict[str, str], tmp_path: Path
) -> None:
    """Zero is a score, and a bin or two alternatives are no number."""
    data = _data(tmp_path, _reported(*result))
    assert {drug: str(_of(data, drug)["state"]) for drug in states} == states


@pytest.mark.parametrize(
    ("result", "folds"),
    [
        (("CYP2B6", "*4/*4", RAPID, None), False),
        (("CYP3A4", "*1/*22", BETWEEN, None), False),
        (("CYP3A5", "*3/*3", POOR, None), False),
        (("CYP3A5", "*1/*1", NORMAL, None), False),
        (("CYP2B6", "*1/*1", NORMAL, None), True),
    ],
)
def test_the_results_tab_folds_only_a_normal_result(
    result: tuple[str, str, str, None], folds: bool, tmp_path: Path
) -> None:
    """And that only where no guideline asks for a change at it (a normal CYP3A5)."""
    items = _data(tmp_path, _reported(*result))["items"]
    assert items[f"pharmcat:{result[0]}"]["typical"] is folds


def _of(data: dict[str, Any], drug: str) -> dict[str, Any]:
    return next(m for m in data["medicines"] if m["name"] == drug)


@pytest.mark.parametrize(
    ("row", "kind"),
    [
        # Read and not carried, stated harmless, a common trait: nothing to add.
        ({"claim": CLINVAR, **ABSENT}, None),
        ({"claim": CLINPGX, "topic": "research", **ABSENT}, None),
        ({"claim": RESPONSE, "topic": "research", **ABSENT}, None),
        ({"claim": HARMLESS}, None),
        ({"claim": HEIGHT}, None),
        # The closed topic is not hinted at.
        ({"claim": {**CLINVAR, "condition": "Alzheimer disease"}}, None),
        ({"claim": HEIGHT, **UNREAD}, None),
        ({"claim": {"type": "repeat_expansion"}, "kind": "non_finding", "level": None}, None),
        ({"claim": {**DPYD_AT, "type": "roh_summary"}, "gene": None, "level": None}, None),
        ({"claim": {"type": "deletion_screen"}, "kind": "non_finding", "gene": None, "level": None}, None),
        # A medicine's own annotation has its own line.
        ({"claim": CLINPGX, "topic": "drugs"}, None),
        ({"claim": CLINPGX, "topic": "research"}, "weak"),
        ({"claim": RESPONSE, "topic": "research"}, "weak"),
        # Two copies of the reference allele, which the association is about.
        ({"claim": RESPONSE, "topic": "research", "dosage": "0"}, "weak"),
        ({"claim": {**CLINVAR, "classification": "association|drug_response"}}, "weak"),
        # Only a genotype that was not read is unread; a text without a direction is not.
        ({"claim": CLINVAR, **UNREAD}, "unread"),
        ({"claim": CLINPGX, "topic": "research", **UNREAD}, "unread"),
        ({"claim": CLINPGX, "topic": "research", "kind": "unassessed", "level": None}, "unsettled"),
        ({"claim": CLINVAR}, "unsettled"),
        ({"claim": CLINVAR, "kind": "watch", "dosage": "2"}, "unsettled"),
        ({"claim": HARMFUL, "level": "low"}, "misread"),
        ({"claim": {"type": "predicted_variant"}}, "unsettled"),
        ({"claim": EVENT, "level": None}, "long"),
        ({"claim": {**EVENT, **HELD}, "kind": "unassessed", "level": None}, "long"),
        ({"claim": {"type": "copy_number_screen", **HELD}, "kind": "non_finding", "gene": None, "level": None}, "long"),
        ({"claim": {**EVENT, "start": "?", "end": None}, "gene": "AGL", "level": None}, "long"),
        ({"claim": LATER, **ABSENT}, "other"),
        ({"claim": {"schema": "x"}, "level": None}, "other"),
    ],
)  # fmt: skip
def test_what_else_is_on_a_gene_is_counted_and_moves_no_state(
    row: dict[str, Any], kind: str | None, tmp_path: Path
) -> None:
    data = _data(tmp_path, _called("DPYD"), Row("other:1", **{"gene": "DPYD", **row}))
    counted = {k: v["n"] for k, v in data["beside"].get("DPYD", {}).items()}
    assert counted == ({kind: 1} if kind else {})
    assert _of(data, "fluorouracil")["state"] == "no_change"


def test_an_event_or_an_unread_site_is_counted_once_however_often_it_is_stored(
    tmp_path: Path,
) -> None:
    """An event is stored for every gene it covers, and one site by every record on it."""
    events = [Row(f"deletions:{g}", gene=g, level=None, claim=EVENT) for g in ("AGL", "DPYD")]  # fmt: skip
    sites = [
        Row(f"clinvar:{i}", gene="DPYD", claim=CLINVAR, call=i == 1, **UNREAD)
        for i in (1, 2)
    ]
    data = _data(tmp_path, *events, *sites, *(Row(f"later:{i}", gene="DPYD", level=None, claim=LATER) for i in range(SHOWN + 1)))  # fmt: skip
    found = data["beside"]["DPYD"]
    assert {k: v["n"] for k, v in found.items()} == {"unread": 1, "long": 1, "other": SHOWN + 1}  # fmt: skip
    assert found["long"]["rows"][0]["name"] == "chr1:97,500,000-97,510,000"
    assert len(found["other"]["rows"]) == SHOWN


@pytest.mark.parametrize("name", ["DPYD", "OTHER", None])
@pytest.mark.parametrize(
    ("gene", "reach"), [("DPYD", _BESIDE), ("UGT1A1", _BESIDE), ("MT-RNR1", 0)]
)
def test_a_result_belongs_to_a_gene_by_place_first_then_by_name(
    gene: str, reach: int, name: str | None, tmp_path: Path
) -> None:
    """In mitochondria genes stand side by side, so nothing beside one is its own."""
    chrom, _, end = _spans()[gene]
    for beyond in {0, reach, reach + 1}:
        con = connect(tmp_path / f"{beyond}.duckdb")
        seed(con, [Row("later:1", gene=name, chrom=chrom, pos=end + beyond, claim=LATER)])  # fmt: skip
        assert (gene in held(con, RUN).others) == (name == gene or beyond <= reach)


@pytest.mark.parametrize(("bases", "found"), [(5, False), (6, True)])
def test_a_variant_that_reaches_into_a_gene_belongs_to_it(
    bases: int, found: bool, tmp_path: Path
) -> None:
    """A deletion's position is its first base, which can lie before the gene."""
    chrom, start, _ = _spans()["DPYD"]
    con = connect(tmp_path / "store.duckdb")
    seed(con, [Row("clinvar:1", gene="OTHER", level=None, claim=CLINVAR)])
    vid = f"GRCh38:{chrom}:{start - _BESIDE - 5}:{'C' * bases}:C"
    con.execute("UPDATE statement SET vid = ?", [vid])
    assert ("DPYD" in held(con, RUN).others) == found


@pytest.mark.parametrize(
    ("row", "state"),
    [
        ({"claim": HARMFUL}, "matters"),
        ({"claim": HARMFUL, "validity": "limited"}, "note"),
        # A record of both kinds: the harm comes first, whichever medicine it names.
        (
            {
                "claim": {
                    **WARFARIN_RECORD,
                    "classification": "Pathogenic|drug_response",
                }
            },
            "matters",
        ),
        ({"claim": HARMFUL, "kind": "non_finding"}, "no_recommendation"),
        ({"claim": HARMFUL, "topic": "carrier"}, "note"),
        # A record of another medicine; the gene's own, before its body; a neighbour's there.
        ({"claim": WARFARIN_RECORD}, "no_recommendation"),
        (
            {"claim": HARMFUL, "gene": "UGT1A1", "pos": _spans()["UGT1A1"][1] - 9},
            "matters",
        ),
        ({"claim": HARMFUL, "pos": _spans()["UGT1A1"][1] - 9}, "no_recommendation"),
    ],
)
def test_a_finding_that_changes_the_genes_work_bears_on_its_medicines(
    row: dict[str, Any], state: str, tmp_path: Path
) -> None:
    """Also under another gene's name over its place: UGT1A for UGT1A1."""
    chrom, start, _ = _spans()["UGT1A1"]
    at = {"gene": "UGT1A", "chrom": chrom, "pos": start, **row}
    data = _data(tmp_path, _called("UGT1A1"), Row("clinvar:1", **at))
    irinotecan = _of(data, "irinotecan")
    assert irinotecan["state"] == state
    if state in ("matters", "note"):
        assert ("UGT1A1", "clinvar:1") in [(g["gene"], g["id"]) for g in irinotecan["genes"]]  # fmt: skip
        assert "UGT1A1" not in data["beside"]


@pytest.mark.parametrize(
    ("level", "line"), [("high", "note"), ("medium", "note"), ("low", "partly")]
)
def test_a_carried_drug_record_is_shown_at_the_medicine_it_names(
    level: str, line: str, tmp_path: Path
) -> None:
    """Also where no guideline on the medicine goes by the gene, and at no other medicine."""
    tacrolimus = {**WARFARIN_RECORD, "condition": "Tacrolimus_response"}
    data = _data(tmp_path, _called("CYP3A4"), Row("clinvar:1", gene="CYP3A4", level=level, claim=tacrolimus))  # fmt: skip
    shown = {m["name"]: g for m in data["medicines"] for g in m["genes"] if g["id"] == "clinvar:1"}  # fmt: skip
    assert {name: str(g["state"]) for name, g in shown.items()} == {"tacrolimus": line}
    assert "CYP3A4" not in data["beside"]


def test_records_that_say_the_same_of_one_gene_are_one_line(tmp_path: Path) -> None:
    """It gives their number and opens each whole; a record at another level, of another gene or
    read less surely keeps its own line."""
    both = {**WARFARIN_RECORD, "condition": "warfarin_response|phenprocoumon_response"}
    rows = [
        Row("clinvar:1", gene="VKORC1", pos=1, claim=both, reason="no direction"),
        Row("clinvar:2", gene="VKORC1", pos=2, claim=WARFARIN_RECORD, reason="no direction"),
        Row("clinvar:3", gene="VKORC1", pos=3, claim=WARFARIN_RECORD, reason="another"),
        Row("clinvar:4", gene="CYP4F2", pos=4, claim=WARFARIN_RECORD, reason="no direction"),
        Row("clinvar:5", gene="VKORC1", pos=5, level="low", claim=WARFARIN_RECORD, reason="no direction"),
    ]  # fmt: skip
    text = _rendered(_data(tmp_path, *rows), tmp_path, "#tab=meds&q=warfarin")["meds"][
        "text"
    ]
    assert text.count("records: ") == 1
    assert (
        "VKORC1: response to warfarin; no direction · records: 2, copies in each: 1"
        in text
    )
    # Each stands whole under it, with what else it names and where it was read.
    assert "VKORC1: response to warfarin, phenprocoumon; no direction" in text
    assert all(f"GRCh38 chr1:{n}:" in text or f":{n}:" in text for n in range(1, 6))


@pytest.mark.parametrize("told", ["dosage", "direction", "category"])
def test_records_that_differ_in_what_they_say_stay_apart(
    told: str, tmp_path: Path
) -> None:
    """The copies the person has, and ClinPGx's direction and category."""
    base = {**CLINPGX, "drugs": [{"drug": "warfarin"}], "category": "Dosage", "direction": "less favourable"}  # fmt: skip
    values = {"dosage": ("0", "1", "1", "2"),
              "direction": ("less favourable", "more favourable", "more favourable", None),
              "category": ("Toxicity", "Efficacy", "Efficacy", "Dosage")}[told]  # fmt: skip
    rows = []
    for n, value in enumerate(values, 1):
        row = Row(f"pharmgkb:{n}", gene="VKORC1", topic="drugs", pos=n, claim=base)
        own = {"claim": {**base, told: value}} if told in base else {told: value}
        rows.append(replace(row, **own))
    con = connect(tmp_path / "store.duckdb")
    seed(con, rows)
    con.execute("UPDATE statement SET source_level = 'ClinPGx level 2A'")
    data = payload(con, None, tmp_path)
    folds = _rendered(data, tmp_path, "#tab=meds&q=warfarin")["meds"]["details"]
    merged = [fold["text"] for fold in folds if "records: " in fold["text"]]
    assert len(merged) == 1 and "records: 2" in merged[0]


def test_one_line_of_several_records_prints_open(tmp_path: Path) -> None:
    rows = [Row(f"clinvar:{n}", gene="VKORC1", pos=n, claim=WARFARIN_RECORD) for n in (1, 2)]  # fmt: skip
    data = _data(tmp_path, *rows)

    def shown(*events: str) -> list[bool]:
        actions = [("window", "#tab=meds&q=warfarin", event) for event in events]
        folds = _rendered(data, tmp_path, "#tab=meds&q=warfarin", actions)["meds"]
        return [x["open"] for x in folds["details"] if "records: " in x["text"]]

    assert shown() == [False]
    assert shown("beforeprint") == [True]
    assert shown("beforeprint", "afterprint") == [False]


def test_no_change_is_said_only_of_a_gene_pharmcat_read_whole(tmp_path: Path) -> None:
    data = _data(tmp_path, _called("DPYD", f"{MISSING}: chr1:1"), _called("G6PD"),
                 Row("pharmcat:G6PD-gap", gene="G6PD", kind="unassessed", level=None, topic="drugs",
                     claim={"type": "pharmcat_gap"}))  # fmt: skip
    assert _of(data, "fluorouracil")["state"] == _of(data, "rasburicase")["state"] == "partly"  # fmt: skip


@pytest.mark.parametrize(
    ("changed", "line", "state"),
    [
        ({"validity": {"level": "moderate", "source_level": "x", "reason": DIRECTION_UNREAD}}, "unsettled", "no_guideline"),
        ({"claim": {**CLINPGX, "category": "Dosage; Metabolism/PK", "drugs": [{"drug": "rabeprazole"}, {"drug": "codeine"}]}}, "dose", "no_guideline"),
        ({"validity": {"level": "moderate", "source_level": "x", "reason": NO_DIPLOTYPE}}, "partly", "partly"),
        ({"genotype": {"dosage": "unknown"}}, "partly", "partly"),
    ],
)  # fmt: skip
def test_a_text_without_a_direction_is_not_a_site_that_was_not_read(
    changed: dict[str, Any], line: str, state: str
) -> None:
    """It moves nothing, and the medicine it alone names has no guideline."""
    row = {**_noted("rabeprazole", kind="unassessed"), **changed}
    found = _known("rabeprazole", row)
    assert found is not None and (found["state"], found["genes"][0]["state"]) == (state, line)  # fmt: skip
    codeine = {**_noted("codeine", kind="unassessed"), **changed}
    found = _known("codeine", codeine, _gene("CYP2D6", activity_score=2.0))
    assert found is not None
    assert found["state"] == ("partly" if line == "partly" else "no_change")


@pytest.mark.parametrize(
    ("kind", "listed", "said"),
    [
        (None, ["DPYD"], "none"),
        ("unassessed", ["DPYD"], "none"),
        ("non_finding", None, "unrecorded"),
        ("non_finding", ["BRCA1", "DPYD"], "listed"),
    ],
)
def test_the_tab_says_in_which_genes_long_deletions_were_looked_for(
    kind: str | None, listed: list[str] | None, said: str, tmp_path: Path
) -> None:
    """By the run's own record; a run from a VCF did not look."""
    con = connect(tmp_path / "store.duckdb")
    rows = [_called("DPYD")]
    if kind:
        rows.append(Row("deletions:screen", kind=kind, gene=None, level=None, reason="r", claim={"type": "deletion_screen"}))  # fmt: skip
    seed(con, rows)
    if listed is not None:
        con.execute("UPDATE run SET inputs = ?", [json.dumps({"screened_genes": listed})])  # fmt: skip
    found = searched(con, RUN)
    assert (found["state"], found["genes"]) == (said, ["DPYD"] if said == "listed" else [])  # fmt: skip


@pytest.mark.parametrize(
    ("trait", "about"),
    [
        ("LDL cholesterol change measurement, response to statin", True),
        ("peripheral neuropathy, ototoxicity", True),
        ("Drug-induced agranulocytosis", True),
        ("warfarin measurement", True),
        ("S-7-hydroxywarfarin measurement", True),
        ("plasma clozapine-to-N-desmethylclozapine ratio measurement", True),
        ("methadone dose measurement", True),
        # Who takes a medicine is who has the disease.
        ("drug use measurement, gout", False),
        ("aspirin use measurement, response to anticoagulant", True),
        ("metabolite measurement", False),
        ("nontoxic goiter", False),
        ("natural cytotoxicity triggering receptor 3 measurement", False),
        # Nothing to judge by.
        ("", True),
        (["body height"], True),
    ],
)
def test_which_traits_are_about_a_medicine(trait: Any, about: bool) -> None:
    assert _about_a_medicine(trait) is about


@pytest.mark.parametrize(
    "claim",
    [
        ["not", "an object"],
        {"type": ["pharmcat_gene"], "drugs": "codeine"},
        {"type": "hla_allele", "drugs": [None, 5, {"drug": None}, {"name": "x"}, ""]},
        {"type": "deletion", "chrom": 1, "start": [], "end": {}},
    ],
)
def test_one_malformed_statement_does_not_stop_the_tab(claim: Any, tmp_path: Path) -> None:  # fmt: skip
    con = connect(tmp_path / "store.duckdb")
    seed(con, [Row("other:1", gene="DPYD", claim=claim)])
    assert "DPYD" in held(con, RUN).others
    assert _known("codeine", _gene("CYP2D6"), {**_gene("DPYD"), "claim": claim}) is not None  # fmt: skip


def test_the_place_of_every_gene_pharmcat_calls_is_known() -> None:
    assert _spans().keys() == PHARMCAT_GENES
    assert all(0 < lo < hi for _, lo, hi in _spans().values())


def test_what_is_not_checked_is_not_listed() -> None:
    """A medicine only a research or a closed statement names has no line."""
    rows = [
        _noted("aspirin", topic="research"),
        _noted("atazanavir", marker={"rsid": "rs7412", "grch38": None}),
    ]
    assert _known("aspirin", *rows) is None
    atazanavir = _known("atazanavir", *rows)
    assert atazanavir and [g["gene"] for g in atazanavir["genes"]] == ["UGT1A1"]


def test_the_index_names_each_medicine_once_and_only_genes_that_are_called() -> None:
    index = _index()
    assert list(index) == sorted(index) and all(n == n.lower() for n in index)
    for name, (name_ru, genes) in index.items():
        assert re.search("[а-я]", name_ru), name
        assert set(genes) <= PHARMCAT_GENES and not (genes and name in covered()), name
    assert covered() <= index.keys()


@pytest.mark.parametrize("tab", ["meds", "checks", "sheet", "guide"])
def test_the_tab_says_no_word_that_clears_a_reader(tab: str) -> None:
    """Of a person it says neither "normal", "typical" nor "negative", names no dose and gives no
    instruction."""
    told = re.compile(r"\bnormal|typical|типичн|negative|healthy|you do not have|\btake\b|avoid|норм|отрицат|здоров|принимайте|избегайте", re.IGNORECASE)  # fmt: skip
    folder = files("genokeeper").joinpath("resources")
    said = folder.joinpath("dashboard", f"tab-{tab}.json").read_text("utf-8")
    if tab == "checks":
        said += folder.joinpath("checks", "checks.tsv").read_text("utf-8")
    assert said and told.findall(said) == []
    for lang in LANGUAGES:
        texts = messages(lang)
        assert texts["beside_kinds"].keys() == set(Beside)
        assert list(texts["medicine_states"]) == list(State)
        assert texts["medicine_notes"].keys() == {"ivacaftor"}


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
