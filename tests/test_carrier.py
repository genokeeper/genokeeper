"""`genokeeper genotype`: an answer per site from its dosage and reliability, a gene's answer
as counts with what was not looked at, and the genes whose main mechanism is not assessed."""

import json
from dataclasses import replace
from pathlib import Path
from typing import Any

import duckdb
import pytest
from fixtures.run_context import run_context
from fixtures.store_mini import RUN, TOOLS, Row, seed, seed_coverage

from genokeeper.carrier import (
    NOT_COVERED,
    SCREENS,
    Answer,
    _gene_level_site,
    _gene_lines,
    _site_block,
    assessed_sources,
    genotype,
    load_mechanisms,
    not_a_finding_because,
    not_covered,
    possible_carrier,
)
from genokeeper.cli import main
from genokeeper.config import load_grading
from genokeeper.deletions.screen import DELETION_SCREEN_LIMITS
from genokeeper.evidence.predicted import NOT_HAPLOINSUFFICIENT
from genokeeper.insertions import INSERTIONS_TOOL
from genokeeper.labels import Audience
from genokeeper.paralogs import LOCI, GauchianCall, PsCall
from genokeeper.query import Filters, query, show
from genokeeper.repeats.loci import Allele, RepeatCall
from genokeeper.smn import ParascopyCall, SmnCaller
from genokeeper.sources import write_collected
from genokeeper.sources.cnv import CNV_TOOL, WHOLE_GAIN
from genokeeper.sources.deletions import CONFIRM_BY
from genokeeper.sources.paralogs import LpaSource, ParalogSource
from genokeeper.sources.repeats import REPEATS_TOOL, RepeatSource
from genokeeper.sources.smn import SMN_TOOL, SmnSource
from genokeeper.store.db import SCHEMA_VERSION, connect, start_run, transaction
from genokeeper.store.writer import StoreWriter

NOCALL = "genotype unknown: nocall"


OLDER = "20260901T120000Z-bbbbbb"


@pytest.fixture
def con(tmp_path: Path) -> duckdb.DuckDBPyConnection:
    return connect(tmp_path / "genomelab.duckdb")


def test_not_covered_names_the_repeat_loci_of_3a_and_3e() -> None:
    ran, missing = SCREENS["expansionhunter"]
    assert ran.startswith(
        "repeat expansions outside the 24 loci, RFC1 and CFTR's poly-T/TG of stages 3a"
        " and 3e (FMR1 and AFF2 follow the X dosage; the loci short reads cannot assess"
        " are stated as not covered, with the reason)"
    )
    # One graded locus does not speak for the others.
    assert ran.endswith("a locus this run left unassessed says so in its own statement")
    assert missing == "repeat expansions, at any locus: none assessed"


@pytest.mark.parametrize("kind", ["finding", "non_finding", "unassessed"])
def test_cftr_5t_is_not_cf_carrier(
    con: duckdb.DuckDBPyConnection,
    capsys: pytest.CaptureFixture[str],
    tmp_path: Path,
    kind: str,
) -> None:
    """CFTR's poly-T/TG statement (`expansionhunter:CFTR-polyT-TG`) is never cystic-fibrosis
    carrier status: with no CF-causing call in the store, the CF sites and the gene's counts are
    what they are without it, and the statement answers neither carrier nor not a carrier;
    the text prints it as its own line."""
    cf = Row("clinvar:41", gene="CFTR", kind="non_finding", dosage="0", level="high")
    repeat = Row(
        "expansionhunter:CFTR-polyT-TG",
        kind=kind,
        gene="CFTR",
        level=None,
        validity="limited",
        topic="carrier",
        claim={
            "schema": "genomelab.claim/1",
            "type": "repeat_expansion",
            "gene": "CFTR",
            "locus_id": "CFTR",
            "alleles": {
                "tg": [{"repeats": 12}, {"repeats": 11}],
                "t": [{"repeats": 5}, {"repeats": 7}],
            },
        },
    )
    seed(con, [cf, repeat])
    con.execute(
        "UPDATE statement SET source = 'expansionhunter' WHERE source_id = 'CFTR-polyT-TG'"
    )
    result = genotype(con, None, gene="CFTR").to_json()
    [lead, site] = result["sites"]
    assert lead["id"] == "expansionhunter:CFTR-polyT-TG" and site["id"] == "clinvar:41"
    assert site["answer"] == Answer.NOT_A_CARRIER
    assert lead["answer"] == Answer.UNKNOWN
    assert "not cystic-fibrosis carrier status" in str(lead["not_a_finding_because"])
    summary = result["gene"]
    assert summary["carried"] == 0
    assert summary["by_answer"] == {
        "carrier": 0,
        "not_a_carrier": 1,
        "probably_not_a_carrier": 0,
        "unknown": 0,
        "needs_confirmation": 0,
        "possible_carrier": 0,
        "information": 0,
    }
    con.close()
    db = str(tmp_path / "genomelab.duckdb")
    assert main(["genotype", "--gene", "CFTR", "--db", db]) == 0
    out = capsys.readouterr().out
    assert "CFTR poly-T/TG: not cystic-fibrosis carrier status" in out
    assert "answer: carrier of the allele" not in out
    assert "answer: not a carrier of the allele" in out  # the CF site's own answer


@pytest.mark.parametrize(
    ("dosage", "answer"),
    [("1", Answer.INFORMATION), ("2", Answer.INFORMATION), ("0", Answer.NOT_A_CARRIER)],
)
def test_clinvars_cftr_5t_is_not_cf_carrier(
    con: duckdb.DuckDBPyConnection, dosage: str, answer: Answer
) -> None:
    """ClinVar's own 5T record (242535) says no more than the poly-T/TG statement: a carried
    5T is information, never "carrier", and is not counted as carried."""
    row = Row(
        "clinvar:242535", gene="CFTR", topic="carrier", dosage=dosage, level="high"
    )
    seed(con, [row])
    result = genotype(con, None, gene="CFTR").to_json()
    assert [s["answer"] for s in result["sites"]] == [answer]
    assert result["gene"]["carried"] == 0


@pytest.mark.parametrize("other_site", [False, True])
def test_a_panel_statement_needs_confirmation_never_carrier(
    tmp_path: Path, capsys: pytest.CaptureFixture[str], other_site: bool
) -> None:
    """A PanelApp statement answers `needs_confirmation`, whatever its dosage, and says so
    as a prediction, not a structural variant: in a gene with no other site and beside
    one."""
    con = connect(tmp_path / "genomelab.duckdb")
    panel_id = "panelapp:GRCh38:chr17:1000:C:T:ENST01"
    rows = [
        Row(
            panel_id,
            gene="GENEZ",
            validity="limited",
            topic="research",
            claim={"type": "panelapp_variant", "classification": "predicted"},
        )
    ]
    if other_site:
        rows.append(Row("clinvar:7", gene="GENEZ", pos=1001, dosage="0"))
    seed(con, rows)
    con.execute(
        "UPDATE statement SET source = 'panelapp' WHERE statement_id LIKE 'panelapp:%'"
    )
    found = {s["id"]: s for s in genotype(con, None, gene="GENEZ").to_json()["sites"]}
    assert found[panel_id]["answer"] == Answer.NEEDS_CONFIRMATION
    con.close()
    db = str(tmp_path / "genomelab.duckdb")
    assert main(["genotype", "--gene", "GENEZ", "--db", db]) == 0
    out = capsys.readouterr().out
    assert "answer: a computer's prediction that needs confirmation" in out
    assert "answer: carrier of the allele" not in out
    assert "a structural variant" not in out


@pytest.mark.parametrize(
    ("kind", "reason", "confirm", "expected"),
    [
        ("finding", "possible carrier; needs confirmation", None, "needs_confirmation"),
        ("non_finding", "an expansion is not seen", "PCR", "unknown"),
        ("non_finding", None, None, "not_a_carrier"),
        ("finding", "screening result, needs confirmation", None, "needs_confirmation"),
    ],
)
def test_screening_repeat_statements_answer_unknown(
    con: duckdb.DuckDBPyConnection,
    kind: str,
    reason: str | None,
    confirm: str | None,
    expected: str,
) -> None:
    """A slice-3e "possible" finding never answers `carrier`, nor an exclusion-flagged normal
    (its claim names a confirming test) `not_a_carrier`; under risks, where RFC1's are, it
    needs confirmation, as 3a's finding there does (a carrier-topic one is a possible
    carrier, BR-009, in the tests below); a normal is not a carrier."""
    repeat = Row(
        "expansionhunter:RFC1",
        kind=kind,
        gene="RFC1",
        level=None,
        validity="limited",
        reason=reason,
        claim={
            "schema": "genomelab.claim/1",
            "type": "repeat_expansion",
            "gene": "RFC1",
            "confirm": confirm,
        },
    )
    seed(con, [repeat])
    con.execute(
        "UPDATE statement SET source = 'expansionhunter' WHERE source_id = 'RFC1'"
    )
    [lead] = genotype(con, None, gene="RFC1").to_json()["sites"]
    assert lead["answer"] == expected


def test_not_covered_names_depth_limits() -> None:
    """What no screen sees is named; each screen's own line keeps the gene it cannot read."""
    assert NOT_COVERED[:2] == (
        (
            "copy-number variants under about 1 kb (most single-exon events), and where an"
            " extra whole-gene copy lies"
        ),
        (
            "structural variants: inversions and translocations (short-read inversion"
            " recall 0.12-0.17 at 30x)"
        ),
    )
    for tool in ("deletions", "cnv", "insertions"):
        assert (
            "outside the genes this run screened, and in SLC37A4;" in SCREENS[tool][0]
        )


@pytest.mark.parametrize("source", [None, *SCREENS])
def test_a_screen_is_said_to_have_run_only_where_it_assessed_something(
    con: duckdb.DuckDBPyConnection, source: str | None
) -> None:
    """Each screen's line follows its own statements in the run: an unassessed one, or
    none, is a screen that did not run, whatever another run of the store did."""
    seed(con, [Row(f"{s}:1", "non_finding", level=None) for s in SCREENS], OLDER)
    seed(con, [Row(f"{s}:1", "unassessed", level=None) for s in SCREENS])
    con.execute("UPDATE statement SET source = split_part(statement_id, ':', 1)")
    con.execute(
        "UPDATE statement SET kind = 'non_finding' WHERE source = ? AND run_id = ?",
        [source, RUN],
    )
    assert not_covered(assessed_sources(con, OLDER)) == [
        *NOT_COVERED,
        *(ran for ran, _ in SCREENS.values()),
    ]
    assert not_covered(assessed_sources(con, RUN)) == [
        *NOT_COVERED,
        *(ran if s == source else no for s, (ran, no) in SCREENS.items()),
    ]


@pytest.mark.parametrize(
    ("silent", "found", "own", "expected"),
    [
        (None, False, "non_finding", 0),
        ("deletions", False, "non_finding", None),
        ("cnv", False, "non_finding", None),
        ("insertions", False, "non_finding", None),
        (None, False, "unassessed", None),
        ("cnv", True, "non_finding", 1),
        (None, True, "unassessed", 1),
    ],
)
def test_no_possible_carrier_is_a_zero_only_where_every_screen_spoke(
    con: duckdb.DuckDBPyConnection,
    silent: str | None,
    found: bool,
    own: str,
    expected: int | None,
) -> None:
    """A possible carrier found is counted whatever else failed; none found is 0 only when
    the three screens ran and the gene's own statement is assessed."""
    claim = {"type": "copy_number"}
    rows = [
        Row(f"{s}:1", "unassessed" if s == silent else "non_finding", level=None)
        for s in ("deletions", "cnv", "insertions")
    ]
    rows += [Row("paralogs:2", own, "STRC", level=None, claim=claim)]
    # A site without a genotype is counted as unknown elsewhere: it silences nothing here.
    no_call = ["genotype unknown: no-call"]
    rows += [
        Row(
            "clinvar:4", "unassessed", "STRC", "low", dosage="unknown", warnings=no_call
        )
    ]
    if found:
        rows += [Row("paralogs:3", "finding", "STRC", level=None, claim=claim)]
        rows[-1] = replace(rows[-1], topic="carrier", validity="limited")
    seed(con, rows)
    con.execute("UPDATE statement SET source = split_part(statement_id, ':', 1)")
    summary = genotype(con, None, gene="STRC").gene
    assert summary is not None and summary["possible_carriers"] == expected


def _deletion(
    con: duckdb.DuckDBPyConnection,
    gene: str,
    kind: str,
    topic: str,
    reason: str | None = None,
) -> dict[str, Any]:
    """`genotype --gene` of a store holding one het deletion statement in `gene` (source
    `deletions`, at its symbolic vid, its validity reason `reason` when given)."""
    claim = {"schema": "genomelab.claim/1", "type": "deletion", "gene": gene}
    seed(
        con,
        [
            Row(f"deletions:{gene}:chr7:5000-7000", kind=kind, gene=gene, topic=topic,
                level="low", validity="limited", pos=5000, chrom="chr7", claim=claim),
        ],
    )  # fmt: skip
    vid = "GRCh38:chr7:5000:A:<DEL>"
    for table in ("variant", "call", "statement"):
        con.execute(f"UPDATE {table} SET vid = ?", [vid])
    con.execute("UPDATE statement SET source = 'deletions'")
    if reason is not None:
        con.execute("UPDATE statement SET reason = ?", [reason])
    return genotype(con, None, gene=gene).to_json()


def test_possible_carrier_3b_deletion(con: duckdb.DuckDBPyConnection) -> None:
    """A deletion under carrier is a possible carrier, never counted as carried; the
    same deletion under risks needs confirmation."""
    result = _deletion(con, "CFTR", "finding", "carrier", "likely present, …")
    (deletion,) = result["sites"]
    assert deletion["marker"]["grch38"] == "chr7:5000:A:<DEL>"
    assert deletion["genotype"]["dosage"] == "1"
    assert deletion["answer"] == Answer.POSSIBLE_CARRIER
    assert deletion["not_a_finding_because"] is None
    gene = result["gene"]
    assert (gene["deletions"], gene["carried"], gene["possible_carriers"]) == (1, 0, 1)
    assert gene["pathogenic_sites"] == 0
    con.execute("UPDATE statement SET topic = 'risks', gene = 'BRCA1'")
    (risk,) = genotype(con, None, gene="BRCA1").to_json()["sites"]
    assert risk["answer"] == Answer.NEEDS_CONFIRMATION


def test_the_text_names_apart_what_needs_two_copies(
    con: duckdb.DuckDBPyConnection,
) -> None:
    claim = {"type": "clinvar_germline", "condition": None}
    seed(
        con,
        [Row("clinvar:1", gene="ATM", claim={**claim, "two_copies_condition": "A-T"})],
    )
    (site,) = genotype(con, None, gene="ATM").to_json()["sites"]
    assert "condition: None; only with two damaged copies: A-T" in _site_block(
        site, "DNBSEQ-T7"
    )


def test_possible_carrier_text(con: duckdb.DuckDBPyConnection) -> None:
    """The text output says a possible carrier needs confirmation, and its deletion line
    names each way a deletion is confirmed."""
    result = _deletion(con, "CFTR", "finding", "carrier")
    confirm = "confirmation by MLPA, a microarray, qPCR or long reads"
    (site,) = result["sites"]
    assert (
        "possibly a carrier: a screening result that needs confirmation; see its reason"
    ) in _site_block(site, "DNBSEQ-T7")
    lines = _gene_lines("CFTR", result["gene"])
    assert f"  deletions of 50 bp or more: 1, each needing {confirm}" in lines


def _store(
    tmp_path: Path, *sources: ParalogSource | LpaSource
) -> duckdb.DuckDBPyConnection:
    """A store holding one run of `sources`' statements, written as the run writes them."""
    con = connect(tmp_path / "genomelab.duckdb")
    run_id = start_run(con, {}, {})
    ctx = replace(run_context(tmp_path), run_id=run_id)
    with transaction(con):
        collected = [source.collect(ctx) for source in sources]
        write_collected(StoreWriter(con, tmp_path / "work"), con, run_id, collected)
    return con


def test_possible_carrier_3d_strc(tmp_path: Path) -> None:
    """ParalogSource's STRC carrier finding (validity limited) answers possible carrier;
    an information copy number (RHD at 0 copies) and Lp(a) answer information, never
    carrier."""
    calls = {locus: PsCall(cn=2, qual=40.0, passed=True, rows=1) for locus in LOCI}
    calls["STRC"] = PsCall(cn=1, qual=40.0, passed=True, rows=1)
    calls["RHD"] = PsCall(cn=0, qual=40.0, passed=True, rows=1)
    calls["GBA1"] = PsCall(cn=4, qual=40.0, passed=True, rows=1)
    source = ParalogSource(
        calls=calls,
        unique_ratio=0.5,
        gauchian=GauchianCall(4, False, False, (), (), None),
        aldy_cyp2a6=2,
        withheld={},
        not_run=None,
    )
    lpa = LpaSource(kiv2=24.3, withheld=None, not_run=None)
    con = _store(tmp_path, source, lpa)
    result = genotype(con, None, gene="STRC").to_json()
    (strc,) = result["sites"]
    assert (strc["id"], strc["kind"], strc["validity"]["level"]) == (
        "paralogs:STRC",
        "finding",
        "limited",
    )
    assert strc["answer"] == Answer.POSSIBLE_CARRIER
    assert (result["gene"]["carried"], result["gene"]["possible_carriers"]) == (0, 1)
    for gene, statement_id in (("RHD", "paralogs:RHD"), ("LPA", "lpa:LPA")):
        (site,) = genotype(con, None, gene=gene).to_json()["sites"]
        assert (site["id"], site["kind"]) == (statement_id, "finding")
        assert site["answer"] == Answer.INFORMATION


def test_possible_carrier_3e_rfc1_shape(con: duckdb.DuckDBPyConnection) -> None:
    """3e's RFC1 carrier call (a repeat locus's gene-level finding at validity limited)
    answers possible carrier; from a source outside POSSIBLE_SOURCES it is not one, and its
    "possible" reason still keeps it from `carrier` (slice 3e's screening rule)."""
    seed(con, [Row("expansionhunter:RFC1", gene="RFC1", level=None, topic="carrier",
                   validity="limited", reason="possible carrier of …",
                   claim={"schema": "genomelab.claim/1", "type": "repeat"})])  # fmt: skip
    con.execute(f"UPDATE statement SET source = '{REPEATS_TOOL}'")
    (rfc1,) = genotype(con, None, gene="RFC1").to_json()["sites"]
    assert rfc1["answer"] == Answer.POSSIBLE_CARRIER
    con.execute("UPDATE statement SET source = 'repeats'")
    _run, finding = show(con, None, "expansionhunter:RFC1")
    assert finding is not None
    assert not possible_carrier(finding)
    assert _gene_level_site(finding)["answer"] == Answer.UNKNOWN


def test_repeat_carrier_at_strong_possible_carrier(
    con: duckdb.DuckDBPyConnection,
) -> None:
    """3a's FXN carrier finding is at validity strong, the gene's link to the disease, but a
    screening result: it answers possible carrier, never carrier (BR-009)."""
    seed(con, [Row("expansionhunter:FXN", gene="FXN", level=None, topic="carrier",
                   claim={"schema": "genomelab.claim/1", "type": "repeat"})])  # fmt: skip
    con.execute(f"UPDATE statement SET source = '{REPEATS_TOOL}'")
    (fxn,) = genotype(con, None, gene="FXN").to_json()["sites"]
    assert (fxn["validity"]["level"], fxn["answer"]) == (
        "strong",
        Answer.POSSIBLE_CARRIER,
    )


def test_smn1_finding_possible_carrier(con: duckdb.DuckDBPyConnection) -> None:
    """3a's SMN1 finding (one copy) is at validity strong, the gene's link to the disease,
    not the call's accuracy, and no calibration sample has measured a single SMN1 copy: it
    answers possible carrier, never carrier (BR-009, the owner's ruling)."""
    seed(con, [Row("smn:SMN1", gene="SMN1", level=None, topic="carrier",
                   claim={"schema": "genomelab.claim/1", "type": "smn"})])  # fmt: skip
    con.execute(f"UPDATE statement SET source = '{SMN_TOOL}'")
    (smn1,) = genotype(con, None, gene="SMN1").to_json()["sites"]
    assert (smn1["validity"]["level"], smn1["answer"]) == (
        "strong",
        Answer.POSSIBLE_CARRIER,
    )


def test_clinvar_limited_carrier_unchanged(con: duckdb.DuckDBPyConnection) -> None:
    """A ClinVar finding under carrier at validity limited answers as before: carrier."""
    seed(con, [Row("clinvar:41", gene="CFTR", topic="carrier", validity="limited")])
    (site,) = genotype(con, None, gene="CFTR").to_json()["sites"]
    assert site["answer"] == Answer.CARRIER
    assert site["genotype"]["dosage"] == "1"


def _sv_sites(
    con: duckdb.DuckDBPyConnection,
    gene: str,
    events: list[tuple[str, str, str, str]],
    start: int = 5000,
) -> dict[str, Any]:
    """`genotype --gene` of a store holding one het statement per event in `gene`, each
    (source, ALT, kind, reason) at its own position from `start`, under risks at validity
    limited."""
    rows = [
        Row(f"{source}:{gene}:chr7:{start + i}-7000", kind=kind, gene=gene,
            level="low", validity="limited", pos=start + i, chrom="chr7",
            reason=reason, claim={"schema": "genomelab.claim/1", "type": source})
        for i, (source, _alt, kind, reason) in enumerate(events)
    ]  # fmt: skip
    seed(con, rows)
    for i, (source, alt, _kind, _reason) in enumerate(events):
        old, new = f"GRCh38:chr7:{start + i}:C:T", f"GRCh38:chr7:{start + i}:A:{alt}"
        for table in ("variant", "call", "statement"):
            con.execute(f"UPDATE {table} SET vid = ? WHERE vid = ?", [new, old])
        con.execute("UPDATE statement SET source = ? WHERE vid = ?", [source, new])
    return genotype(con, None, gene=gene).to_json()


def test_cnv_and_insertion_answers(con: duckdb.DuckDBPyConnection) -> None:
    """A depth loss and an insertion under risks need confirmation; a whole-gene gain's
    non-finding gives WHOLE_GAIN; the gene counts its depth events and insertions."""
    gain = f"possible copy-number gain, {CONFIRM_BY}; {WHOLE_GAIN}; predicted, not classified"
    result = _sv_sites(
        con,
        "LDLR",
        [
            (CNV_TOOL, "<DEL>", "finding", "possible copy-number loss, …"),
            (CNV_TOOL, "<DUP>", "non_finding", gain),
            (INSERTIONS_TOOL, "<INS>", "finding", "possible insertion, …"),
        ],
    )
    loss, whole, insertion = result["sites"]
    assert (loss["answer"], insertion["answer"]) == (
        Answer.NEEDS_CONFIRMATION,
        Answer.NEEDS_CONFIRMATION,
    )
    assert (whole["answer"], whole["not_a_finding_because"]) == (
        Answer.NEEDS_CONFIRMATION,
        WHOLE_GAIN,
    )
    gene = result["gene"]
    assert (gene["copy_number"], gene["insertions"], gene["deletions"]) == (2, 1, None)
    assert (gene["carried"], gene["possible_carriers"]) == (0, None)
    assert (
        "a structural variant or a screening result that needs confirmation; see its reason"
        in (_site_block(loss, "DNBSEQ-T7"))
    )
    gated = f"possible; {NOT_HAPLOINSUFFICIENT}; predicted, not classified"
    other = _sv_sites(
        con,
        "MUTYH",
        [
            (CNV_TOOL, "<DEL>", "non_finding", gated),
            (CNV_TOOL, "<DUP>", "non_finding", "possible copy-number gain, …"),
            (INSERTIONS_TOOL, "<INS>", "non_finding", "possible insertion, …"),
        ],
        start=6000,
    )
    assert [s["not_a_finding_because"] for s in other["sites"]] == [
        f"a copy-number loss is a {NOT_HAPLOINSUFFICIENT}",
        "one copy-number gain in a gene whose condition needs two copies",
        "one insertion in a gene whose condition needs two copies",
    ]


def test_deletion_non_finding_reason(con: duckdb.DuckDBPyConnection) -> None:
    result = _deletion(con, "MUTYH", "non_finding", "risks")
    (deletion,) = (s for s in result["sites"] if s["id"].startswith("deletions:"))
    assert deletion["answer"] == Answer.NEEDS_CONFIRMATION
    assert deletion["not_a_finding_because"] == (
        "one deletion in a gene whose condition needs two copies"
    )


def test_deletion_not_haploinsufficient_reason(con: duckdb.DuckDBPyConnection) -> None:
    reason = f"possible; {NOT_HAPLOINSUFFICIENT}; predicted, not classified"
    result = _deletion(con, "PCSK9", "non_finding", "risks", reason)
    (deletion,) = (s for s in result["sites"] if s["id"].startswith("deletions:"))
    assert deletion["not_a_finding_because"] == (
        "a deletion is a loss of function in a gene neither haploinsufficient nor Tier 3"
    )


def _site(con: duckdb.DuckDBPyConnection, row: Row) -> dict[str, Any]:
    seed(con, [row])
    result = genotype(con, None, marker=f"GRCh38:{row.chrom}:{row.pos}:C:T")
    assert result.assessed
    [site] = result.to_json()["sites"]
    return site


def test_dosage_zero_medium_is_not_a_carrier(con: duckdb.DuckDBPyConnection) -> None:
    site = _site(con, Row("clinvar:1", kind="non_finding", dosage="0", level="medium"))
    assert site["answer"] == Answer.NOT_A_CARRIER
    assert site["genotype"] == {"gt": "0/0", "dosage": "0", "allele": "T"}
    assert site["kind"] == "non_finding"
    assert site["classification"] == "Pathogenic"
    assert site["condition"] == "Hereditary breast ovarian cancer"
    assert "not carried" in str(site["not_a_finding_because"])


def test_dosage_zero_high_is_not_a_carrier_and_one_copy_is_a_carrier(
    con: duckdb.DuckDBPyConnection,
) -> None:
    seed(
        con,
        [
            Row("clinvar:2", kind="non_finding", dosage="0", level="high", pos=1002),
            Row("clinvar:3", dosage="1", level="low", pos=1003),
        ],
    )
    sites = genotype(con, None, gene="brca1").to_json()["sites"]
    answers = {s["id"]: (s["answer"], s["not_a_finding_because"]) for s in sites}
    assert answers == {
        "clinvar:2": (Answer.NOT_A_CARRIER, "the allele is not carried (dosage 0)"),
        "clinvar:3": (Answer.CARRIER, None),
    }


def test_predicted_one_copy_says_why(con: duckdb.DuckDBPyConnection) -> None:
    """A stored one-copy predicted het (slice 1e) is not a finding because it is one
    predicted copy in a recessive gene, not for a classification outside disease risk."""
    claim = {"type": "predicted_variant", "classification": "predicted, not classified"}
    row = Row("predicted:1", kind="non_finding", gene="MUTYH", claim=claim)
    seed(con, [row])
    con.execute("UPDATE statement SET source = 'vep', topic = NULL")
    [site] = genotype(con, None, gene="MUTYH").to_json()["sites"]
    why = "one copy in an autosomal recessive gene outside the carrier list"
    assert (site["answer"], site["not_a_finding_because"]) == (
        Answer.CARRIER,
        f"predicted, not classified: {why}",
    )


def test_dosage_zero_low_is_probably_not(con: duckdb.DuckDBPyConnection) -> None:
    site = _site(con, Row("clinvar:4", kind="non_finding", dosage="0", level="low"))
    assert site["answer"] == Answer.PROBABLY_NOT_A_CARRIER


def test_unknown_dosage_is_unknown(con: duckdb.DuckDBPyConnection) -> None:
    row = Row(
        "clinvar:5", kind="unassessed", dosage="unknown", level="low", warnings=[NOCALL]
    )
    site = _site(con, row)
    assert site["answer"] == Answer.UNKNOWN
    assert site["not_a_finding_because"] == NOCALL


def test_no_call_row_is_unknown(con: duckdb.DuckDBPyConnection) -> None:
    site = _site(con, Row("clinvar:6", kind="unassessed", call=False))
    assert site["answer"] == Answer.UNKNOWN
    assert site["genotype"]["dosage"] is None
    assert site["not_a_finding_because"] == "no call row"


def test_marker_without_site_is_not_assessed(
    con: duckdb.DuckDBPyConnection, capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    seed(con, [Row("clinvar:7", rsid="rs7")])
    result = genotype(con, None, marker="rs999")
    assert result.to_json() == {
        "format": 1,
        "run_id": RUN,
        "versions": TOOLS,
        "assessed": False,
        "sites": [],
        "gene": None,
    }
    assert genotype(con, None, marker="RS7").assessed
    con.close()
    db = str(tmp_path / "genomelab.duckdb")
    assert main(["genotype", "--marker", "rs999", "--db", db]) == 0
    assert "rs999: not assessed" in capsys.readouterr().out


def test_gene_summary_has_no_gene_level_answer(
    con: duckdb.DuckDBPyConnection, capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    seed(
        con,
        [
            Row("clinvar:11", kind="non_finding", dosage="0", level="high", pos=1011),
            Row("clinvar:12", kind="non_finding", dosage="0", level="high", pos=1012),
            Row("clinvar:13", kind="non_finding", dosage="0", level="low", pos=1013),
            Row("clinvar:14", kind="unassessed", call=False, pos=1014),
            # A benign site is no known pathogenic variant: not counted.
            Row(
                "clinvar:15",
                kind="non_finding",
                dosage="0",
                pos=1015,
                classification="Benign",
            ),
            # Another gene's site stays out of BRCA1's answer.
            Row("clinvar:16", gene="BRCA2", dosage="0", kind="non_finding", pos=1016),
        ],
    )
    result = genotype(con, None, gene="BRCA1").to_json()
    assert [s["id"] for s in result["sites"]] == [f"clinvar:{n}" for n in range(11, 16)]
    summary = result["gene"]
    assert "answer" not in summary
    assert summary == {
        "pathogenic_sites": 4,
        "carried": 0,
        "by_answer": {
            "carrier": 0,
            "not_a_carrier": 2,
            "probably_not_a_carrier": 1,
            "unknown": 1,
            "needs_confirmation": 0,
            "possible_carrier": 0,
            "information": 0,
        },
        "by_level": {"high": 2, "medium": 0, "low": 1},
        "possible_carriers": None,
        # No screen ran in this store: a zero would read as a result.
        "deletions": None,
        "copy_number": None,
        "insertions": None,
        "not_covered": not_covered(set()),
        "dominant_mechanism_not_assessed": None,
        "deletion_screen_limit": None,
        "coverage": summary["coverage"],
    }
    assert summary["coverage"]["note"] == "not measured"
    con.close()
    db = str(tmp_path / "genomelab.duckdb")
    assert main(["genotype", "--gene", "BRCA1", "--db", db]) == 0
    out = capsys.readouterr().out
    gene_lines = [line for line in out.splitlines() if line.startswith("BRCA1:")]
    assert gene_lines
    assert not [line for line in gene_lines if "not a carrier" in line.lower()]
    assert "4 known pathogenic sites" in gene_lines[0]


def test_smn1_flagged(con: duckdb.DuckDBPyConnection) -> None:
    mechanisms = load_mechanisms()
    assert {"SMN1", "HBA1", "HBA2", "CYP21A2", "GBA1", "F8"} <= set(mechanisms)
    seed(con, [Row("clinvar:21", gene="SMN1", kind="non_finding", dosage="0")])
    summary = genotype(con, None, gene="smn1").to_json()["gene"]
    assert summary["dominant_mechanism_not_assessed"] == mechanisms["SMN1"]
    assert "exon 7" in mechanisms["SMN1"]
    # A gene the store holds no site for is still flagged, never answered.
    empty = genotype(con, None, gene="F8").to_json()
    assert empty["assessed"] is False
    assert empty["gene"]["pathogenic_sites"] == 0
    assert "inversion" in empty["gene"]["dominant_mechanism_not_assessed"]


def test_cbs_names_its_deletion_screen_limit(con: duckdb.DuckDBPyConnection) -> None:
    """CBS's two common depth-only gnomAD-SV records would drop a true deletion over them as
    common: `genotype --gene CBS` says so once a screen ran, in its JSON and its text, and
    in no other gene.
    It is not the main mechanism, which the run does assess."""
    seed(con, [Row("clinvar:30", gene="CBS", kind="non_finding", dosage="0")])
    unscreened = genotype(con, None, gene="cbs").to_json()["gene"]
    assert unscreened["deletion_screen_limit"] is None  # no screen to limit
    seed(con, [Row("cnv:1", "non_finding", None, level=None)])
    con.execute("UPDATE statement SET source = 'cnv' WHERE statement_id = 'cnv:1'")
    summary = genotype(con, None, gene="cbs").to_json()["gene"]
    assert summary["deletion_screen_limit"] == DELETION_SCREEN_LIMITS["CBS"]
    assert "depth-only" in summary["deletion_screen_limit"]
    assert summary["dominant_mechanism_not_assessed"] is None
    lines = _gene_lines("CBS", summary)
    assert f"  deletion screen limit: {DELETION_SCREEN_LIMITS['CBS']}" in lines
    other = genotype(con, None, gene="BRCA1").to_json()["gene"]
    assert other["deletion_screen_limit"] is None
    assert not [x for x in _gene_lines("BRCA1", other) if "deletion screen limit" in x]


def test_every_mechanism_row_names_its_source() -> None:
    text = (
        Path(__file__).resolve().parents[1]
        / "src/genokeeper/resources/mechanism_not_assessed.tsv"
    ).read_text()
    rows = [line.split("\t") for line in text.splitlines() if not line.startswith("#")][
        1:
    ]
    assert rows and all(len(r) == 3 and r[2].startswith("GeneReviews") for r in rows)


def test_cli_exit_codes(tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    path = tmp_path / "genomelab.duckdb"
    with connect(path) as con:
        seed(con, [Row("clinvar:31", rsid="rs31", kind="non_finding", dosage="0")])
    db = str(path)
    assert main(["genotype", "--marker", "rs31", "--json", "--db", db]) == 0
    document = json.loads(capsys.readouterr().out)
    assert document["sites"][0]["answer"] == "not_a_carrier"
    assert main(["genotype", "--db", db]) == 2
    assert "--gene or --marker" in capsys.readouterr().err
    missing = tmp_path / "nowhere.duckdb"
    assert main(["genotype", "--gene", "BRCA1", "--db", str(missing)]) == 2
    assert str(missing) in capsys.readouterr().err
    assert not missing.exists()
    assert main(["genotype", "--gene", "BRCA1", "--db", db, "--run", "nope"]) == 2
    assert "nope" in capsys.readouterr().err
    with duckdb.connect(db) as con:
        con.execute("UPDATE meta SET schema_version = ?", [SCHEMA_VERSION + 1])
    assert main(["genotype", "--gene", "BRCA1", "--db", db]) == 2
    err = capsys.readouterr().err
    assert (
        err.startswith("genokeeper genotype: ") and len(err.strip().splitlines()) == 1
    )


def test_gene_summary_says_not_reliably_assessed(
    con: duckdb.DuckDBPyConnection, capsys: pytest.CaptureFixture[str], tmp_path: Path
) -> None:
    """A gene below `[coverage] min_callable` with no stage-3 owner: its head starts with
    the coverage note, so "none carried" never reads as reassurance."""
    seed(con, [Row("clinvar:11", gene="PMS2", kind="non_finding", dosage="0")])
    seed_coverage(con, "PMS2", 0.82)
    summary = genotype(con, None, gene="pms2").to_json()["gene"]
    assert summary["coverage"]["note"] == "not reliably assessed: 82% callable"
    assert _gene_lines("PMS2", summary)[0].startswith(
        "not reliably assessed: 82% callable; PMS2: 1 known pathogenic sites"
    )
    con.close()
    db = str(tmp_path / "genomelab.duckdb")
    assert main(["genotype", "--gene", "PMS2", "--db", db]) == 0
    assert "not reliably assessed: 82% callable; PMS2:" in capsys.readouterr().out


def test_a_drug_statement_that_is_no_finding_says_whose_reading_it_is() -> None:
    """ClinPGx compares genotypes and calls none favourable: that is this tool's reading."""
    read = {"kind": "non_finding", "claim": {"direction": "more favourable"}}
    said = not_a_finding_because({**read, "validity": {"reason": None}})
    assert said is not None and said.startswith("genokeeper reads ClinPGx's text")


def _fxn_store(
    tmp_path: Path, *alleles: Allele, gene: str = "FXN"
) -> duckdb.DuckDBPyConnection:
    """A store holding the statement a real `RepeatSource` writes for `alleles` at
    `gene`'s locus (FXN's by default), called as a male sample."""
    loci = load_grading().repeats.loci
    fxn = RepeatCall(loci[gene].variant_id, alleles, 30.0, False, 150, 0)
    repeats = RepeatSource(
        calls={fxn.variant_id: fxn},
        not_run=None,
        loci={gene: loci[gene]},
        withheld={},
        caps={},
        images={},
        pcr_like=False,
        insert=400.0,
        male=True,
        min_allele_reads=5,
    )
    con = connect(tmp_path / "genomelab.duckdb")
    run_id = start_run(con, {}, {})
    ctx = replace(run_context(tmp_path), run_id=run_id)
    with transaction(con):
        write_collected(
            StoreWriter(con, tmp_path / "work"), con, run_id, [repeats.collect(ctx)]
        )
    return con


def test_a_finding_under_risks_is_never_answered_as_carrying(tmp_path: Path) -> None:
    """Huntington disease is autosomal dominant: one expanded HTT copy is the condition's
    own genotype (https://medlineplus.gov/genetics/condition/huntingtons-disease/ :
    "inherited in an autosomal dominant pattern, which means one copy of the altered gene
    in each cell is sufficient to cause the disorder"); a man has one X, so his expanded
    AR copy is his only one
    (https://medlineplus.gov/genetics/condition/spinal-and-bulbar-muscular-atrophy/ :
    "X-linked ... In males (who have only one X chromosome), one altered copy of the gene
    in each cell is sufficient to cause the condition")."""
    htt = _fxn_store(
        tmp_path / "htt",
        Allele(17, (17, 17), 20, 0, 0),
        Allele(45, (43, 47), 0, 20, 20),
        gene="HTT",
    )
    ar = _fxn_store(tmp_path / "ar", Allele(45, (44, 47), 0, 20, 20), gene="AR")
    for con, gene in ((htt, "HTT"), (ar, "AR")):
        result = genotype(con, None, gene=gene).to_json()
        site = result["sites"][0]
        assert (site["kind"], site["topic"]) == ("finding", "risks"), gene
        assert site["answer"] == Answer.NEEDS_CONFIRMATION, gene
        assert not result["gene"]["possible_carriers"], gene


def test_an_unsettled_second_fxn_allele_is_no_carrier_answer(tmp_path: Path) -> None:
    """One FXN allele expanded and the other in the disease range on three reads may be
    Friedreich ataxia's own genotype (both copies:
    https://medlineplus.gov/genetics/condition/friedreich-ataxia/), so `genotype` answers
    `needs_confirmation`; with the other allele settled as normal it is a possible carrier."""
    big = Allele(250, (230, 270), 0, 20, 20)
    unsettled = _fxn_store(tmp_path / "a", Allele(220, (200, 240), 0, 3, 0), big)
    site = genotype(unsettled, None, gene="FXN").to_json()["sites"][0]
    assert site["answer"] == Answer.NEEDS_CONFIRMATION
    assert site["audience"] == Audience.DOCTOR
    settled = _fxn_store(tmp_path / "b", Allele(9, (9, 9), 20, 0, 0), big)
    site = genotype(settled, None, gene="FXN").to_json()["sites"][0]
    assert site["answer"] == Answer.POSSIBLE_CARRIER
    assert site["audience"] == Audience.FAMILY


def test_a_conditions_own_genotype_is_shown_by_default_and_is_no_carrier_answer(
    tmp_path: Path,
) -> None:
    """No SMN1 copy from both callers, and both FXN alleles expanded, are the genotype of
    the condition itself (https://medlineplus.gov/genetics/condition/spinal-muscular-atrophy/
    and https://medlineplus.gov/genetics/condition/friedreich-ataxia/ : each recessive, both
    copies). The default filters, which are the dashboard's opening view, show each, and
    `genotype` never answers it with a word about carrying."""
    smn = SmnSource(
        SmnCaller(0, 4, 0, "high"), ParascopyCall(0, 4, 40.0, True), None, None, 20.0
    )
    loci = load_grading().repeats.loci
    fxn = RepeatCall(
        loci["FXN"].variant_id,
        (Allele(220, (200, 240), 0, 20, 20), Allele(250, (230, 270), 0, 20, 20)),
        30.0,
        False,
        150,
        0,
    )
    repeats = RepeatSource(
        calls={fxn.variant_id: fxn},
        not_run=None,
        loci={"FXN": loci["FXN"]},
        withheld={},
        caps={},
        images={},
        pcr_like=False,
        insert=400.0,
        male=True,
        min_allele_reads=5,
    )
    con = connect(tmp_path / "genomelab.duckdb")
    run_id = start_run(con, {}, {})
    ctx = replace(run_context(tmp_path), run_id=run_id)
    with transaction(con):
        collected = [smn.collect(ctx), repeats.collect(ctx)]
        write_collected(StoreWriter(con, tmp_path / "work"), con, run_id, collected)
    shown = {f["id"]: f for f in query(con, None, Filters()).findings}
    assert {"smn:SMN1", "expansionhunter:FXN"} <= set(shown)
    assert {shown[i]["topic"] for i in ("smn:SMN1", "expansionhunter:FXN")} == {"risks"}
    for gene in ("SMN1", "FXN"):
        site = genotype(con, None, gene=gene).to_json()["sites"][0]
        assert site["answer"] == Answer.NEEDS_CONFIRMATION, gene
    assert genotype(con, None, gene="SMN1").to_json()["gene"]["possible_carriers"] in (
        None,
        0,
    )
