"""The source seam: each source collects its rows, the promotion is a pure step across them,
and the run writes them with one accounting row per tool."""

import copy
import json
from dataclasses import dataclass, replace
from pathlib import Path

import duckdb
import pytest
from fixtures.clingen_mini import write_gene_validity
from fixtures.faf_mini import write_faf_table
from fixtures.pairs import unnamed
from fixtures.promotion_mini import INHERITANCE, haploid, promotion_rows

from genokeeper import pipeline
from genokeeper.config import load_grading
from genokeeper.evidence.clingen import Curation, gene_level, load_curations
from genokeeper.evidence.clinvar import BA1_REASON, NOT_MATCHED_REASON
from genokeeper.evidence.frequency import FafTable
from genokeeper.genelists import load_gene_lists
from genokeeper.genotype.gvcf import Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.panel.build import Claim, ClaimSet
from genokeeper.phasing import IN_CIS_REASON, Phase
from genokeeper.sources import Collected, Row, RunContext, write_collected
from genokeeper.sources.panel import ClaimsSource, clinvar_claim, grade_claim
from genokeeper.sources.promote import candidate_pairs, promote_compound_hets
from genokeeper.store.db import Level, RowType, connect, start_run, transaction
from genokeeper.store.writer import StoreWriter

REASON = "two heterozygous variants; phase unknown"
# What `pipeline._promote_compound_hets` (the store-side promotion this seam replaced) made
# of `promotion_rows`, run once on it before any code moved: statement -> (kind, topic,
# reason).
FROZEN = {
    "clinvar:1": ("finding", "risks", REASON),
    "clinvar:2": ("finding", "risks", f"a reason of its own; {REASON}"),
    "clinvar:3": ("unassessed", "risks", None),
    "clinvar:4": ("non_finding", None, None),
    "clinvar:5": ("non_finding", None, None),
    "clinvar:6": ("non_finding", None, None),
    "clinvar:7": ("non_finding", None, None),
    "clinvar:8": ("non_finding", None, None),
    "clinvar:9": ("non_finding", None, None),
    "clinvar:10": ("non_finding", None, None),
    "clinvar:11": ("non_finding", None, None),
    "clinvar:12": ("finding", "risks", REASON),
    "clinvar:13": ("finding", "risks", REASON),
    "clinvar:14": ("non_finding", None, None),
    "clinvar:15": ("non_finding", None, None),
    "clinvar:16": ("non_finding", None, None),
    "clinvar:17": ("non_finding", None, None),
    "clinvar:18": ("non_finding", None, None),
    "clinvar:19": ("non_finding", None, None),
    "clinvar:20": ("finding", "risks", REASON),
    "clinvar:21": ("finding", "risks", REASON),
    "clinvar:22": ("finding", "risks", REASON),
    "clinvar:23": ("non_finding", None, None),
    "clinvar:24": ("non_finding", None, None),
    "clinvar:25": ("non_finding", None, None),
    "clinvar:26": ("finding", "risks", REASON),
    "clinvar:27": ("finding", "risks", REASON),
}


def _store(tmp_path: Path) -> tuple[duckdb.DuckDBPyConnection, str, StoreWriter]:
    con = connect(tmp_path / "findings.duckdb")
    return con, start_run(con, {}, {}), StoreWriter(con, tmp_path / "work")


def _ctx(tmp_path: Path, run_id: str) -> RunContext:
    return RunContext(
        run_id=run_id,
        lists=load_gene_lists(),
        grading=load_grading(),
        curations={},
        gene_level={},
        faf=FafTable.open(write_faf_table(tmp_path / "faf")),
        ba1_exceptions=frozenset(),
        inheritance=INHERITANCE,
        male=True,
        haploid=haploid,
        source_version="20261012",
    )


def _collected(run_id: str, dropped: dict[str, int] | None = None) -> list[Collected]:
    """`promotion_rows` as one `Collected` per tool, in the order a run writes them;
    `dropped` is every tool's, its count added to the input rows."""
    by_tool: dict[str, list[Row]] = {}
    for tool, variant, call, statement in promotion_rows(run_id):
        by_tool.setdefault(tool, []).append(Row(variant, call, statement))
    gone = dropped or {}
    return [
        Collected(
            tool=tool,
            rows=rows,
            extra={},
            input_rows=len(rows) + sum(gone.values()),
            dropped=dict(gone),
        )
        for tool, rows in by_tool.items()
    ]


def _accounting(con: duckdb.DuckDBPyConnection, run_id: str) -> dict[str, tuple]:
    rows = con.execute(
        "SELECT tool, input_rows, findings, watch, non_findings, unassessed, dropped"
        " FROM accounting WHERE run_id = ?",
        [run_id],
    ).fetchall()
    return {tool: (*counts, json.loads(dropped)) for tool, *counts, dropped in rows}


def test_promotion_is_pure() -> None:
    collected = _collected("run")
    before = copy.deepcopy(collected)
    out = promote_compound_hets(collected, load_gene_lists(), INHERITANCE, haploid)
    assert collected == before
    assert [c.tool for c in out] == [c.tool for c in collected]
    got = {
        row.statement["statement_id"]: (
            row.statement["kind"],
            row.statement["topic"],
            unnamed(row.statement["reason"]),
        )
        for c in out
        for row in c.rows
    }
    assert got == FROZEN
    # Only statements change: every variant and call is the one collected.
    assert [(r.variant, r.call) for c in out for r in c.rows] == [
        (r.variant, r.call) for c in before for r in c.rows
    ]


def test_accounting_from_rows(tmp_path: Path) -> None:
    con, run_id, writer = _store(tmp_path)
    collected = _collected(run_id, {"not_in_scope": 2})
    promoted = promote_compound_hets(collected, load_gene_lists(), INHERITANCE, haploid)
    with transaction(con), writer:
        write_collected(writer, con, run_id, promoted)
    # The kinds the rows carry after the promotion (FROZEN), plus what each tool dropped.
    assert _accounting(con, run_id) == {
        "first": (26, 7, 0, 16, 1, {"not_in_scope": 2}),
        "second": (5, 2, 0, 1, 0, {"not_in_scope": 2}),
    }
    kinds = dict(
        con.execute(
            "SELECT statement_id, kind FROM statement WHERE run_id = ?", [run_id]
        ).fetchall()
    )
    assert kinds == {sid: kind for sid, (kind, _, _) in FROZEN.items()}


def test_extra_tables_written(tmp_path: Path) -> None:
    # Schema 3 has no table only a source's extras fill (slice 1b's gene_call will be one):
    # a source's extra rows go through the writer as its own rows do.
    con, run_id, writer = _store(tmp_path)
    collected = Collected(
        tool="extras",
        rows=[],
        extra={
            "variant": [
                {"run_id": run_id, "vid": "GRCh38:chr1:1:A:G", "rsid": "rs1"},
                {"run_id": run_id, "vid": "GRCh38:chr1:2:A:G", "rsid": None},
                # The first row at a key wins, as the store has always kept it.
                {"run_id": run_id, "vid": "GRCh38:chr1:1:A:G", "rsid": "rs-later"},
            ],
        },
        input_rows=0,
        dropped={},
    )
    with transaction(con), writer:
        write_collected(writer, con, run_id, [collected])
    assert con.execute(
        "SELECT vid, rsid FROM variant WHERE run_id = ? ORDER BY 1", [run_id]
    ).fetchall() == [("GRCh38:chr1:1:A:G", "rs1"), ("GRCh38:chr1:2:A:G", None)]
    assert _accounting(con, run_id) == {"extras": (0, 0, 0, 0, 0, {})}


@dataclass(frozen=True)
class _OneHet:
    """A source the run has never heard of: one MUTYH het (a carrier finding: MUTYH is a
    Tier 4 gene), and its variant as an extra row."""

    tool: str
    n: int

    def collect(self, ctx: RunContext) -> Collected:
        vid = f"GRCh38:chr1:{1000 + self.n}:A:G"
        call: dict[str, object] = {
            "run_id": ctx.run_id,
            "vid": vid,
            "gt": "0/1",
            "dosage": "1",
            "level": "high",
            "row_type": "PASS",
        }
        statement: dict[str, object] = {
            "run_id": ctx.run_id,
            "statement_id": f"clinvar:{self.n}",
            "kind": "finding",
            "topic": "carrier",
            "vid": vid,
            "gene": "MUTYH",
            "claim": clinvar_claim(
                variation_id=self.n,
                clnsig="Pathogenic",
                clnrevstat="criteria_provided,_single_submitter",
                condition="not provided",
            ),
            "validity": "strong",
            "source_level": "criteria_provided,_single_submitter",
            "source": "clinvar",
            "source_id": str(self.n),
            "source_version": ctx.source_version,
        }
        return Collected(
            tool=self.tool,
            rows=[Row(None, call, statement)],
            extra={"variant": [{"run_id": ctx.run_id, "vid": vid, "rsid": None}]},
            input_rows=2,
            dropped={"skipped": 1},
        )


def test_third_source_needs_no_run_change(tmp_path: Path) -> None:
    con, run_id, writer = _store(tmp_path)
    sources = [_OneHet("first", 1), _OneHet("second", 2), _OneHet("third", 3)]
    with transaction(con), writer:
        pipeline.store_sources(writer, con, _ctx(tmp_path, run_id), sources)
    # Each source's one het pairs with the others' in MUTYH: the promotion spans sources,
    # and each tool's accounting counts its promoted finding.
    assert _accounting(con, run_id) == {
        tool: (2, 1, 0, 0, 0, {"skipped": 1}) for tool in ("first", "second", "third")
    }
    stored = con.execute(
        "SELECT statement_id, kind, reason FROM statement WHERE run_id = ? ORDER BY 1",
        [run_id],
    ).fetchall()
    assert [(sid, kind, unnamed(why)) for sid, kind, why in stored] == [
        (f"clinvar:{n}", "finding", REASON) for n in (1, 2, 3)
    ]
    assert con.execute(
        "SELECT count(*) FROM variant WHERE run_id = ?", [run_id]
    ).fetchone() == (3,)


# OTC: Definitive for one disease (so Definitive gene-level), Disputed for the claim's own.
OWN_MONDO = "MONDO:0005001"
LIFTING = "MONDO:0005002"
LIFTED = "ClinGen rates the gene Disputed for "


@pytest.mark.parametrize(
    ("disease_ids", "faf", "validity", "reason"),
    [
        # The curation of the claim's own disease grades it.
        (f"MONDO:{OWN_MONDO},MedGen:C1", None, "conflicting", "gene validity Disputed"),
        # No curation of its disease: the gene-level one, unmatched.
        ("MedGen:C2", None, "strong", NOT_MATCHED_REASON),
        # Common in gnomAD: BA1 makes it conflicting.
        ("MedGen:C3", 0.2, "conflicting", BA1_REASON),
        # Another disease it names, by GenCC, outweighs the Disputed one: the reason says so.
        (f"MONDO:{OWN_MONDO}|MONDO:{LIFTING}", None, "strong", LIFTED),
    ],
)
def test_claims_are_graded_on_their_curation_and_frequency(
    tmp_path: Path,
    disease_ids: str,
    faf: float | None,
    validity: str,
    reason: str,
) -> None:
    validity_csv = write_gene_validity(
        tmp_path / "gene-validity.csv",
        [("OTC", "Definitive", "MONDO:0000077"), ("OTC", "Disputed", OWN_MONDO)],
    )
    curations = load_curations(validity_csv)
    vid = "GRCh38:chrX:38400000:A:G"
    claim = Claim(
        variation_id=1,
        gene="OTC",
        clnsig="Pathogenic",
        clnrevstat="criteria_provided,_multiple_submitters,_no_conflicts",
        disease_ids=disease_ids,
        condition="Ornithine transcarbamylase deficiency",
        chrom="chrX",
        pos=38_400_000,
        ref="A",
        alt="G",
        vid=vid,
        rsid=None,
    )
    het = Called(
        gt="0/1",
        dosage="1",
        row_type=RowType.PASS,
        gq=50,
        dp=30,
        ad=(15, 15, 0),
        vaf=0.5,
        warnings=(),
    )
    graded = Reliability(p_wrong=1e-5, level=Level.HIGH, flags=(), warnings=())
    ctx = replace(
        _ctx(tmp_path, "20261020T000000Z-abcdef"),
        curations=curations,
        gene_level={gene: gene_level(found) for gene, found in curations.items()},
        diseases={
            "OTC": [Curation(LIFTING, "Strong", frozenset({"AR"}), "another disease")]
        },
        faf=FafTable.open(
            write_faf_table(tmp_path / "faf", {} if faf is None else {vid: faf})
        ),
        male=False,
        haploid=lambda chrom, pos: False,
    )
    source = ClaimsSource(
        ClaimSet(claims=[claim], input_rows=1, dropped={}), [(claim, het, graded)]
    )
    (row,) = source.collect(ctx).rows
    assert row.statement["validity"] == validity
    assert str(row.statement["reason"]).startswith(reason)


def test_one_copy_of_a_lifted_claim_follows_the_disease_that_lifted_it(
    tmp_path: Path,
) -> None:
    """ClinVar 567271: ClinGen refutes RAD50's breast cancer, which is dominant; the record
    also names a Nijmegen-like disorder, recessive. One copy of it is no finding."""
    breast, nijmegen = "MONDO:0016419", "MONDO:0013118"
    claim = Claim(
        variation_id=567271,
        gene="RAD50",
        clnsig="Pathogenic",
        clnrevstat="criteria_provided,_multiple_submitters,_no_conflicts",
        disease_ids=f"MONDO:{nijmegen}|MONDO:{breast}",
        condition="Nijmegen_breakage_syndrome-like_disorder|Familial_cancer_of_breast",
        chrom="chr5",
        pos=132_600_000,
        ref="A",
        alt="G",
        vid="GRCh38:chr5:132600000:A:G",
        rsid=None,
    )
    refuted = Curation(breast, "Refuted", frozenset({"AD"}), "breast carcinoma")
    strong = Curation(nijmegen, "Strong", frozenset({"AR"}), "Nijmegen-like disorder")
    ctx = replace(
        _ctx(tmp_path, "20261020T000000Z-abcdef"),
        curations={"RAD50": [refuted]},
        gene_level={"RAD50": "Refuted"},
        diseases={"RAD50": [refuted, strong]},
        inheritance={"RAD50": "AD"},
    )
    called = [Called("0/1", "1", RowType.PASS, 50, 30, (15, 15, 0), 0.5, ())]
    called.append(replace(called[0], gt="1/1", dosage="2"))
    one, two = (grade_claim(claim, c, ctx, None) for c in called)
    assert (one.kind, two.kind, two.level) == ("non_finding", "finding", "strong")
    # By a general name alone (BR-215): one step lower than by the disease itself.
    general = replace(claim, disease_ids="MONDO:MONDO:0016419|.",
                      condition="Familial_cancer_of_breast|RAD50-related_disorder")  # fmt: skip
    assert grade_claim(general, called[1], ctx, None).level == "moderate"


LONG_QT, JERVELL = "MONDO:0013372", "MONDO:0012871"


def _kcne1(n: int, *named: str, dosage: str = "1") -> tuple[Claim, Called]:
    """A pathogenic KCNE1 record of `named` diseases, and a call at it."""
    pos = 34_449_400 + n % 100
    claim = Claim(
        variation_id=n,
        gene="KCNE1",
        clnsig="Pathogenic",
        clnrevstat="criteria_provided,_multiple_submitters,_no_conflicts",
        disease_ids="|".join(f"MONDO:{mondo}" for mondo in named),
        condition="|".join(["disease"] * len(named)),
        chrom="chr21",
        pos=pos,
        ref="A",
        alt="G",
        vid=f"GRCh38:chr21:{pos}:A:G",
        rsid=None,
    )
    gt = {"0": "0/0", "1": "0/1", "2": "1/1"}[dosage]
    return claim, Called(gt, dosage, RowType.PASS, 50, 30, (15, 15, 0), 0.5, ())


def _paired(
    tmp_path: Path,
    *carried: tuple[Claim, Called],
    phase: Phase = Phase.UNPHASED,
    word: str = "Limited",
    more: tuple[Row, ...] = (),
) -> tuple[int, list[tuple[object, ...]]]:
    """How many pairs phasing is asked about, and each statement after the promotion:
    KCNE1's long QT syndrome 5 is `word` by ClinGen, Jervell and Lange-Nielsen syndrome 2
    recessive by GenCC, and nothing calls the gene recessive."""
    bad = Curation(LONG_QT, word, frozenset({"AD"}), "long QT syndrome 5")
    strong = Curation(JERVELL, "Strong", frozenset({"AR"}), "Jervell syndrome 2")
    ctx = replace(
        _ctx(tmp_path, "20261020T000000Z-abcdef"),
        curations={"KCNE1": [bad]},
        gene_level={"KCNE1": word},
        diseases={"KCNE1": [bad, strong]},
        inheritance={},
    )
    graded = Reliability(p_wrong=1e-5, level=Level.HIGH, flags=(), warnings=())
    source = ClaimsSource(
        ClaimSet(claims=[c for c, _ in carried], input_rows=len(carried), dropped={}),
        [(claim, call, graded) for claim, call in carried],
    )
    collected = [source.collect(ctx), Collected("vep", list(more), {}, len(more), {})]
    given = (ctx.lists, ctx.inheritance, ctx.haploid)
    pairs = candidate_pairs(collected, *given)
    out = promote_compound_hets(collected, *given, dict.fromkeys(pairs, phase))
    keys = ("kind", "topic", "validity", "actionable")
    found = [r.statement for c in out for r in c.rows]
    return len(pairs), [
        # The reason's last part is the pairing's, which holds a "; " of its own.
        (
            *(s[k] for k in keys),
            REASON
            if str(unnamed(s["reason"])).endswith(REASON)
            else str(unnamed(s["reason"])).split("; ")[-1],
        )
        for s in found
    ]


FIRST = _kcne1(13475, JERVELL, LONG_QT)
ORDINARY = _kcne1(1, LONG_QT)


def test_two_lifted_claims_pair_by_the_disease_that_lifted_them(tmp_path: Path) -> None:
    """KCNE1 13475 and 430060: Limited by ClinGen for long QT syndrome 5, lifted by recessive
    Jervell and Lange-Nielsen syndrome 2: the pair is read by what placed each copy."""
    count, (alone,) = _paired(tmp_path, FIRST)
    assert (count, alone[0]) == (0, "non_finding")
    count, both = _paired(tmp_path, FIRST, _kcne1(430060, JERVELL, LONG_QT))
    assert (count, both) == (1, [("finding", "risks", "strong", False, REASON)] * 2)


@pytest.mark.parametrize(
    ("word", "level"), [("Limited", "limited"), ("Refuted", "conflicting")]
)
def test_a_lifted_copy_pairs_with_an_ordinary_one_which_keeps_its_level(
    tmp_path: Path, word: str, level: str
) -> None:
    """Two pathogenic variants of one gene are told as a possible pair (design decision,
    2026-12-27); a partner graded on the badly rated disease (RAD50's) is no surer for it."""
    count, (lifted, partner) = _paired(tmp_path, FIRST, ORDINARY, word=word)
    assert count == 1
    assert lifted == ("finding", "risks", "strong", False, REASON)
    assert partner == ("finding", "risks", level, False, REASON)


def test_a_lifted_copy_in_cis_with_an_ordinary_one_is_one_copy(tmp_path: Path) -> None:
    _, rows = _paired(tmp_path, FIRST, ORDINARY, phase=Phase.IN_CIS)
    assert [(r[0], r[-1]) for r in rows] == [
        ("non_finding", IN_CIS_REASON),
        ("finding", IN_CIS_REASON),
    ]


@pytest.mark.parametrize("dosage", ["0", "2"])
def test_ordinary_copies_pair_only_beside_a_lifted_het(
    tmp_path: Path, dosage: str
) -> None:
    """Every claim is collected, carried or not: a lifted one the person has no copy of,
    or two, makes no pair of two ordinary ones."""
    lifted = _kcne1(13475, JERVELL, LONG_QT, dosage=dosage)
    count, rows = _paired(tmp_path, lifted, ORDINARY, _kcne1(2, LONG_QT))
    assert count == 0
    assert all(REASON not in str(r) for r in rows)


def test_a_predicted_variant_is_no_partner_of_a_lifted_copy(tmp_path: Path) -> None:
    """The partner is a pathogenic record of ClinVar's; nothing calls the gene recessive."""
    vid = "GRCh38:chr21:34449777:A:G"
    statement: dict[str, object] = {
        "gene": "KCNE1",
        "vid": vid,
        "source": "vep",
        "kind": "non_finding",
        "topic": None,
        "validity": None,
        "actionable": False,
        "reason": "predicted, not classified",
    }
    row = Row(None, {"vid": vid, "dosage": "1"}, statement)
    assert _paired(tmp_path, FIRST, more=(row,))[0] == 0
