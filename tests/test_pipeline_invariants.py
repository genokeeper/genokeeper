"""`genokeeper run` end to end on a mini GRCh38 lab, its containers faked: every claim the
release keeps has a call row and the accounting balances, each row type reaches the store,
a candidate pair is phased, a QC failure stops before calling, a run is atomic, a rerun
reuses every cached artifact, stage 3 runs only with a current calibration table, and every
refusal comes before any step."""

import fcntl
import gzip
import hashlib
import json
import os
import re
import shutil
import socket
import subprocess
import sys
from collections.abc import Callable, Mapping
from compression import zstd
from dataclasses import dataclass, replace
from datetime import UTC, datetime
from functools import partial
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Literal, NoReturn

import duckdb
import pysam
import pytest
from fixtures.clingen_mini import write_dosage, write_gene_validity
from fixtures.clinvar_mini import write_clinvar
from fixtures.contract import (
    CONTRACT,
    COVERAGE_CONTRACT,
    PANELAPP_CONTRACT,
    PGX_CONTRACT,
    SLICE3F_FINDING_CONTRACT,
    key_paths,
)
from fixtures.genome_mini import (
    CALIBRATED_ERRORS,
    CHRM_LENGTH,
    CLASSIFIED_LOF_POS,
    DOSAGE_DATE,
    LARGE_REGION,
    MINI_QC,
    PHARMGKB_DATE,
    PREDICTED_POS,
    STAGE3_WITHHELD,
    FakeDeepVariant,
    FakeDeletions,
    FakeHaplocheck,
    FakeHaplogrep,
    FakeMutserve,
    FakeNextflow,
    FakePgx,
    FakeSlice3d,
    FakeStage3,
    FakeTyping,
    FakeVep,
    FakeVerifyBamID,
    FakeWhatsHap,
    GenomeLab,
    dellys_ratio,
    write_calibration,
    write_cnv,
    write_deletions,
    write_delivered,
    write_lab,
    write_paralogs,
    write_pgx,
    write_prs,
    write_slice3d,
    write_slice3f,
    write_stage3,
    write_sv,
)
from fixtures.genome_mini import bases as genome_bases
from fixtures.genome_mini import block as genome_block
from fixtures.genome_mini import variant as genome_variant
from fixtures.grch38_mini import CONTIGS as GRCH38_CONTIGS
from fixtures.grch38_mini import READ
from fixtures.gwas_mini import EFO, Assoc, write_gwas
from fixtures.panelapp_mini import AR, write_panel
from fixtures.pgsc_mini import PINNED, REVERSED, write_pairing
from fixtures.pharmgkb_mini import Ann, write_annotations

from genokeeper import (
    calibrate,
    checksum,
    cli,
    containers,
    haplocheck,
    haplogroup,
    insertions,
    masking,
    mito,
    paralogs,
    phasing,
    pipeline,
    qc,
    refresh,
    smn,
    tools,
    yhaplogroup,
)
from genokeeper import coverage as gene_coverage
from genokeeper.align import DNBSEQ, ILLUMINA
from genokeeper.ancestry import extended
from genokeeper.ancestry.build_fine import reference_dir as fine_reference_dir
from genokeeper.annotate import vep
from genokeeper.calibrate import (
    BENCH_BED,
    TARGET_BASES,
    TRUTH_VCF,
    ancestry_fine,
    hg002_cells,
    hg003_dir,
    layout,
    pack,
    rtg_path,
    table_dir,
    tables,
)
from genokeeper.calibrate import build as calibrate_build
from genokeeper.calibrate import foundation as calibrate_foundation
from genokeeper.calibrate import records as calibrate_records
from genokeeper.calibrate.ancestry_fine import AncestryFineTable
from genokeeper.calibrate.classes import ClassTable
from genokeeper.calibrate.deletions import DeletionTable, deletions_dir
from genokeeper.calibrate.hg002 import library_sex
from genokeeper.calibrate.hg002_cells import (
    HAPLOID,
    NOT_MEASURED,
    ONLY,
    SHARED,
    cells_dir,
    lab_regions,
    open_cells,
    write_cells,
)
from genokeeper.calibrate.records import Record, reference_sha256, write_record
from genokeeper.calibrate.repeat_rules import X_RULE_DID_NOT_HOLD
from genokeeper.calibrate.slice3d import CNV_FEATURES, INSERTION_FEATURES
from genokeeper.calibrate.stage3 import (
    FALSE_CALL,
    YLEAF_KEY,
    YLEAF_WITHHELD,
    hg002_truth,
    stage3_dir,
    stage3_versions,
    two_x_key,
)
from genokeeper.calibrate.table import (
    GENOTYPE,
    VERSION_KEYS,
    CalibrationTable,
    CellKey,
    Counts,
    jeffreys,
)
from genokeeper.calibrate.tables import NOT_CALIBRATED
from genokeeper.calibrate.tables import write_table as write_calibration_table
from genokeeper.call import deepvariant
from genokeeper.call.deepvariant import (
    CALLING_FLAGS,
    CHECKPOINT_FILES,
    checkpoint_path,
    deepvariant_args,
)
from genokeeper.carrier import genotype
from genokeeper.changes import report as changes_report
from genokeeper.checksum import sha256_cached, sha256_file
from genokeeper.cnv import callers as cnv_callers
from genokeeper.cnv.screen import LARGE_FILTERED
from genokeeper.config import (
    MASKED_REFERENCE,
    Grading,
    IlluminaBounds,
    QcThresholds,
    load_grading,
)
from genokeeper.containers import IMAGES, DockerUnavailable
from genokeeper.deletions import callers as deletion_callers
from genokeeper.deletions import truvari as deletion_truvari
from genokeeper.deletions.exons import GBA1_HOMOLOGY, Exon, load_spans
from genokeeper.deletions.files import truth_files
from genokeeper.deletions.screen import (
    COMMON,
    NO_EXON,
    SAME_POSITION,
    SHORT,
    CallClass,
    Deletion,
    warnings,
)
from genokeeper.evidence.clingen import DOSAGE_FILE
from genokeeper.evidence.clinvar import INHERITANCE_REASON, NO_CONCLUSION
from genokeeper.evidence.frequency import FafTable, faf_folder
from genokeeper.evidence.gencc import GENCC_FILE, load_gencc
from genokeeper.evidence.gwas import DOWNLOAD as GWAS_DOWNLOAD
from genokeeper.evidence.pgx import CPIC_FILES, GENE_UNRESOLVED
from genokeeper.evidence.pharmgkb import DOWNLOADS as PHARMGKB_DOWNLOADS
from genokeeper.genelists import DPYD_NOTE
from genokeeper.genotype import clonal
from genokeeper.genotype.clonal import Span
from genokeeper.genotype.gvcf import Called
from genokeeper.genotype.reliability import (
    AF_CLONAL,
    OUTSIDE_CALIBRATED,
    Reliability,
    StrataIndex,
    grade_called,
)
from genokeeper.history import dates, snapshots
from genokeeper.identity import analyser_identity
from genokeeper.masking import CORRECT_COPY_RESOURCE, masked_bed
from genokeeper.paralogs import LOCI
from genokeeper.pgx import cyp2d6, hla, pharmcat
from genokeeper.pgx.hla import t1k_index
from genokeeper.pgx.hla_typing import CONFIRM_DQ
from genokeeper.pgx.pharmcat import PHARMCAT_VERSION, GeneResult, positions_path
from genokeeper.phasing import IN_TRANS_REASON
from genokeeper.pipeline import RunRefused
from genokeeper.pipeline import pgx_inputs as read_pgx_inputs
from genokeeper.prs import pgsc
from genokeeper.prs.scores import (
    load_research_scores,
    load_scores,
)
from genokeeper.query import Filters, query, show
from genokeeper.regions import read_bed, subtract
from genokeeper.repeats import expansionhunter
from genokeeper.repeats.expansionhunter import EH_VERSION
from genokeeper.repeats.loci import Rule
from genokeeper.repeats.not_covered import NOT_COVERED
from genokeeper.sample_identity import IDENTITY_TOOL
from genokeeper.sources import INFORMATION_NOTE, Collected, RunContext
from genokeeper.sources import panel as panel_source
from genokeeper.sources import panelapp as panelapp_module
from genokeeper.sources import prs as prs_source
from genokeeper.sources.ancestry import ANCESTRY_NOTE, S1, closest_claim
from genokeeper.sources.bloodgroups import HPA_REASON, MNS_REASON, RH_REASON
from genokeeper.sources.deletions import CONSEQUENCE_WARNING
from genokeeper.sources.dosage import STATEMENT_ID as DOSAGE_STATEMENT
from genokeeper.sources.hhv6 import BELOW as HHV6_BELOW
from genokeeper.sources.hhv6 import BETWEEN as HHV6_BETWEEN
from genokeeper.sources.hla import KIR_REASON
from genokeeper.sources.mitomap import load_mitomap
from genokeeper.sources.panel import CLAIM_SCHEMA, ClaimsSource
from genokeeper.sources.panelapp import PANEL_VERSION, panelapp_path
from genokeeper.sources.paralogs import GBA1_CONTRADICTED
from genokeeper.sources.paralogs import NOT_COVERED as PARALOG_NOT_COVERED
from genokeeper.sources.promote import COMPOUND_HET_REASON
from genokeeper.sources.repeats import (
    BOUND_UNSET,
    CFTR_UNREAD,
    NORMAL_TWO_X,
    X_DOSAGE,
    X_NOT_CALIBRATED,
)
from genokeeper.sources.smn import TWO_COPIES_REASON
from genokeeper.sources.traits import TRAIT_ALLELES
from genokeeper.store.db import STORE_NAME, TABLES, Level, RowType, Validity, connect
from genokeeper.yhaplogroup import YLEAF_VERSION

pytestmark = pytest.mark.tools

TWO_STARS = "criteria_provided,_multiple_submitters,_no_conflicts"
CLINVAR_RELEASE = "20261012"  # the ##fileDate the miniature ClinVar files carry


def _alt(ref: str) -> str:
    return "A" if ref != "A" else "G"


def _row(
    con: duckdb.DuckDBPyConnection, run_id: str, variation_id: int
) -> dict[str, Any]:
    """The statement `clinvar:<id>` of the run with its call's columns."""
    cursor = con.execute(
        "SELECT s.kind, s.topic, s.reason, s.validity, c.gt, c.dosage, c.level,"
        " c.row_type, c.warnings, c.flags, c.ad, c.p_wrong, c.p_wrong_lo, c.p_wrong_hi,"
        " v.rsid"
        " FROM statement s LEFT JOIN call c ON c.run_id = s.run_id AND c.vid = s.vid"
        " LEFT JOIN variant v ON v.run_id = s.run_id AND v.vid = s.vid"
        " WHERE s.run_id = ? AND s.statement_id = ?",
        [run_id, f"clinvar:{variation_id}"],
    )
    row = cursor.fetchone()
    assert row is not None, f"no statement clinvar:{variation_id}"
    return dict(zip([d[0] for d in cursor.description], row, strict=True))


def _inputs_json(con: duckdb.DuckDBPyConnection, run_id: str) -> dict[str, Any]:
    row = con.execute("SELECT inputs FROM run WHERE run_id = ?", [run_id]).fetchone()
    assert row is not None
    return json.loads(row[0])


def _tools(g: Genome, run_id: str) -> dict[str, Any]:
    """`run.tools` of the run, as the store holds it."""
    with connect(g.store) as con:
        row = con.execute("SELECT tools FROM run WHERE run_id = ?", [run_id]).fetchone()
    assert row is not None
    return json.loads(row[0])


def _step(g: Genome, run_id: str, name: str) -> dict[str, Any]:
    """The step's record (key, path, reused) in the run's inputs."""
    with connect(g.store) as con:
        return _inputs_json(con, run_id)["steps"][name]


def _statements(g: Genome, run_id: str) -> dict[str, dict[str, Any]]:
    """Every statement of the run by id, as its columns."""
    with connect(g.store) as con:
        cursor = con.execute("SELECT * FROM statement WHERE run_id = ?", [run_id])
        names = [d[0] for d in cursor.description]
        return {row[1]: dict(zip(names, row, strict=True)) for row in cursor.fetchall()}


def _accounting(g: Genome, run_id: str, tool: str) -> SimpleNamespace:
    """The accounting row of `tool` (its counts, `dropped` as a dict)."""
    columns = "input_rows, findings, watch, non_findings, unassessed, dropped"
    with connect(g.store) as con:
        row = con.execute(
            f"SELECT {columns} FROM accounting WHERE run_id = ? AND tool = ?",
            [run_id, tool],
        ).fetchone()
    assert row is not None
    names = columns.split(", ")
    return SimpleNamespace(
        **dict(zip(names, row, strict=True)) | {"dropped": json.loads(row[5])}
    )


def _new_clinvar_release(
    g: Genome,
    date: str,
    genes: str = "BRCA1:672",
    diseases: str = ".",
    consequence: str = "SO:0001583|missense_variant",
) -> Path:
    """A second ClinVar release of the mini lab: the first with its file date changed and
    one more record (a pathogenic BRCA1 claim where the sample has no call)."""
    with gzip.open(g.clinvar38, "rt") as handle:
        lines = handle.read().splitlines()
    head = [ln for ln in lines if ln.startswith("#")]
    head = [
        f"##fileDate={date[:4]}-{date[4:6]}-{date[6:]}"
        if ln.startswith("##fileDate")
        else ln
        for ln in head
    ]
    records = [ln for ln in lines if not ln.startswith("#")]
    ref = genome_bases(g.lab.fasta, "chr1", 11000)
    info = f"CLNSIG=Pathogenic;CLNREVSTAT={TWO_STARS};GENEINFO={genes}"
    info += f";CLNDISDB={diseases};MC={consequence}"
    records.append(f"1\t11000\t8099\t{ref}\t{_alt(ref)}\t.\t.\t{info}")
    # The mini ClinVar holds contigs 1 and MT only, in that order.
    records.sort(key=lambda ln: (ln.split("\t")[0] != "1", int(ln.split("\t")[1])))
    path = g.clinvar38.with_name(f"clinvar38-{date}.vcf.gz")
    plain = path.with_suffix("")
    plain.write_text("\n".join([*head, *records]) + "\n")
    pysam.tabix_compress(str(plain), str(path), force=True)
    pysam.tabix_index(str(path), preset="vcf", force=True)
    plain.unlink()
    return path


def _counts(store: Path) -> dict[str, tuple[int, ...] | None]:
    with connect(store) as con:
        return {
            table: con.execute(f"SELECT count(*) FROM {table}").fetchone()
            for table in TABLES
        }


# --- the store's checks and the step cache ---------------------------------------------------


def _check_store(tmp_path: Path, rows: list[tuple[str, str | None, str | None]]) -> Any:
    """A store holding one run's statements (kind, vid) and the calls `CALLS` gives."""
    con = connect(tmp_path / "findings.duckdb")
    run_id = pipeline.start_run(con, {}, {})
    for vid, dosage in {"V_UNKNOWN": "unknown", "V_HET": "1", "V_ZERO": "0"}.items():
        con.execute(
            "INSERT INTO call (run_id, vid, dosage, level, row_type)"
            " VALUES (?, ?, ?, 'low', 'PASS')",
            [run_id, vid, dosage],
        )
    for n, (kind, vid, _note) in enumerate(rows):
        con.execute(
            "INSERT INTO statement (run_id, statement_id, kind, vid, gene, validity,"
            " source_level, source, source_version, topic)"
            " VALUES (?, ?, ?, ?, 'G', 'strong', 'l', 'clinvar', 'v', 'risks')",
            [run_id, f"clinvar:{n}", kind, vid],
        )
    return con, run_id


# Consistent: a finding on a known call, a gene-level finding, unassessed on an unknown
# call or on none, and a non-finding with no call.
CONSISTENT = [
    ("finding", "V_HET", None),
    ("finding", None, None),
    ("unassessed", "V_UNKNOWN", None),
    ("unassessed", "V_NONE", None),
    ("non_finding", "V_NONE", None),
    ("non_finding", "V_ZERO", None),
]


MISMATCH = "variant findings on an unknown, missing or zero-copy call"


def test_check_calls_passes_a_run_whose_kinds_agree_with_their_calls(
    tmp_path: Path,
) -> None:
    con, run_id = _check_store(tmp_path, CONSISTENT)
    pipeline.check_calls(con, run_id)


@pytest.mark.parametrize(
    ("kind", "vid", "counts"),
    [
        ("finding", "V_UNKNOWN", f"1 {MISMATCH} and 0"),
        ("finding", "V_NONE", f"1 {MISMATCH} and 0"),
        ("finding", "V_ZERO", f"1 {MISMATCH} and 0"),
        ("unassessed", "V_HET", f"0 {MISMATCH} and 1"),
        ("unassessed", "V_ZERO", f"0 {MISMATCH} and 1"),
    ],
)
def test_check_calls_raises_when_a_kind_contradicts_its_call(
    tmp_path: Path, kind: str, vid: str, counts: str
) -> None:
    con, run_id = _check_store(tmp_path, [*CONSISTENT, (kind, vid, None)])
    with pytest.raises(pipeline.CallMismatch, match=counts):
        pipeline.check_calls(con, run_id)


def test_a_cached_artefact_that_no_longer_resolves_is_rebuilt(tmp_path: Path) -> None:
    targets = [tmp_path / "old.txt"]
    targets[0].write_text("x")

    def build(out: Path) -> None:
        (out / "link.txt").symlink_to(targets[-1])

    def cached() -> Any:
        return pipeline._cached(tmp_path / "w", "step", "1", ["a"], "link.txt", build)

    first = cached()
    assert cached().reused is True
    targets[0].rename(tmp_path / "new.txt")
    targets.append(tmp_path / "new.txt")
    second = cached()
    assert (first.reused, second.reused, second.key) == (False, False, first.key)
    assert second.path.read_text() == "x"
    assert cached().reused is True


def test_a_step_another_run_finished_first_is_reused(tmp_path: Path) -> None:
    work = tmp_path / "w"
    final = work / "step" / pipeline._key("step", "1", "a")

    def build(out: Path) -> None:
        # Another process renames its complete directory into place meanwhile.
        (out / "out.txt").write_text("mine")
        final.mkdir()
        (final / "out.txt").write_text("theirs")

    step = pipeline._cached(work, "step", "1", ["a"], "out.txt", build)
    assert (step.reused, step.path) == (True, final / "out.txt")
    assert step.path.read_text() == "theirs"
    assert [p.name for p in (work / "step").iterdir()] == [final.name]


def _staging(work: Path) -> list[Path]:
    """What a killed run leaves: each staging folder, under its step or the CRAM's folder."""
    staged = [
        work / "call" / ".building-dead",
        work / ".pharmcat-input-dead",
        work / ".pgsc-input-dead",
        *(work / "align" / "k" / f".{p}-dead" for p in ("qc", "sex", "phase")),
    ]
    for folder in staged:
        folder.mkdir(parents=True)
        (folder / "part").write_text("x")
    return staged


def test_a_run_removes_a_killed_runs_staging_and_keeps_what_it_finished(
    tmp_path: Path,
) -> None:
    work = tmp_path / "w"
    staged = _staging(work)
    (work / "align" / "k" / "aligned.cram").write_text("done")
    with pipeline.run_lock(work):
        pass
    assert [f for f in staged if f.exists()] == []
    assert (work / "align" / "k" / "aligned.cram").read_text() == "done"


def test_what_a_run_deletes_gives_its_space_back_while_still_open(
    tmp_path: Path,
) -> None:
    """As Docker's virtual machine keeps files on a Mac: a failed step's folder, a killed
    run's, and Nextflow's work folder."""
    work, fds = tmp_path / "w", list[int]()

    def hold(path: Path) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("reads")
        fds.append(os.open(path, os.O_RDONLY))

    def build(out: Path) -> None:
        hold(out / "part")
        raise ValueError("no good")

    with pytest.raises(ValueError, match="no good"):
        pipeline._cached(work, "step", "1", ["a"], "out.txt", build)
    hold(work / "call" / ".building-dead" / "part")
    with pipeline.run_lock(work):
        pass
    hold(work / "pgsc" / "key" / "work" / "ab" / "part")
    results = work / "pgsc" / "key" / "results"
    results.mkdir()
    kept = pipeline._Step(key="key", path=results, reused=False)
    pipeline._free_nextflow_work("pgsc", kept)
    assert [os.fstat(fd).st_size for fd in fds] == [0, 0, 0]
    assert [p.name for p in results.parent.iterdir()] == ["results"]
    for fd in fds:
        os.close(fd)


def test_a_finished_steps_result_is_deleted_without_being_emptied(
    tmp_path: Path,
) -> None:
    """A run killed between the two would leave an empty file that counts as the result."""
    work, fds = tmp_path / "w", list[int]()

    def step(name: str, check: Any = None) -> pipeline._Step:
        def build(out: Path) -> None:
            for file in ("out.txt", "beside"):
                (out / file).write_text("reads")

        kept = pipeline._cached(work, "step", "1", [name], "out.txt", build, check)
        fds.append(os.open(kept.path.with_name("beside"), os.O_RDONLY))
        return kept

    step("gone").path.unlink()
    assert step("gone").reused is False
    step("refused")
    refusals = [ValueError("no good")]

    def check(path: Path) -> None:
        if refusals:
            raise refusals.pop()

    assert step("refused", check).reused is False
    assert [os.fstat(fd).st_size for fd in fds] == [5, 5, 5, 5]
    assert [os.fstat(fd).st_nlink for fd in fds] == [0, 1, 0, 1]
    for fd in fds:
        os.close(fd)


def test_a_live_runs_staging_survives_another_runs_start(tmp_path: Path) -> None:
    work = tmp_path / "w"
    with pipeline.run_lock(work):
        staged = _staging(work)
        with (
            pytest.raises(RunRefused, match="another run is under way"),
            pipeline.run_lock(work),
        ):
            pass
        assert all(f.exists() for f in staged)


# --- `genokeeper run` on the mini GRCh38 lab --------------------------------------------------

# (variation id, position on the mini chr1, gene, CLNSIG): the claims of the mini ClinVar.
BRCA1_HET = (8001, 1000, "BRCA1:672", "Pathogenic")
CGD_RECESSIVE = (8002, 2000, "GENEX:1", "Pathogenic")
NO_INHERITANCE = (8003, 3000, "GENEY:2", "Pathogenic")
REFCALL = (8004, 4000, "BRCA1:672", "Pathogenic")
NOCALL = (8005, 5000, "GENEY:2", "Pathogenic")
NO_RECORD = (8006, 6000, "BRCA1:672", "Likely_pathogenic")
BENIGN_38 = (8007, 7000, "BRCA1:672", "Benign")
VUS_UNLISTED = (8008, 8000, "GENEY:2", "Uncertain_significance")
WRONG_REF = (8009, 9000, "BRCA1:672", "Pathogenic")
DRUG = (8010, 10000, "CYP2C19:1557", "drug_response")
# A second het in the CGD-recessive gene: with CGD_RECESSIVE, a candidate pair to phase.
SECOND_RECESSIVE = (8011, 2100, "GENEX:1", "Likely_pathogenic")
# Inside the gVCF's reference block (BLOCK): two reference copies, from the block's GQ.
IN_BLOCK = (8013, 20050, "BRCA1:672", "Pathogenic")
BLOCK = (20000, 20100)
GENOME_CLAIMS = (
    BRCA1_HET,
    CGD_RECESSIVE,
    NO_INHERITANCE,
    REFCALL,
    NOCALL,
    NO_RECORD,
    BENIGN_38,
    VUS_UNLISTED,
    WRONG_REF,
    DRUG,
    SECOND_RECESSIVE,
    IN_BLOCK,
)
# Deletions of 60 bases written with explicit bases: one inside the reference
# block, one from a stretch the gVCF has no row for across the no-call. Structural variants,
# which DeepVariant's gVCF cannot genotype, so no claim: neither "not a carrier" from the
# block nor "unknown" from the missing rows.
LONG_DELETIONS = (
    (8015, BLOCK[0] + 10, "BRCA1:672", "Pathogenic"),
    (8016, NOCALL[1] - 10, "GENEY:2", "Pathogenic"),
)
# On chrM (ClinVar's MT), called from mutserve: a homoplasmic variant, and a position
# mutserve covers without a variant, which is the reference.
CHRM_CLAIM = (8012, 3000, "MT-TL1:4567", "Pathogenic")
CHRM_REFERENCE = (8014, 4000, "MT-TL1:4567", "Pathogenic")
# Slice 1b. PharmCAT's positions (chrom, pos, gene), each written into its input VCF from
# our call there: the carried drug_response allele, a position in the reference block, the
# no-call, and G6PD on the male's chrX, where no record is one unknown allele.
PGX_POSITIONS = (
    ("chr1", DRUG[1], "CYP2C19"),
    ("chr1", 20060, "CYP2C19"),
    ("chr1", NOCALL[1], "CYP2C19"),
    ("chrX", 100, "G6PD"),
)
PGX_GENOTYPES = ["1/1", "0/0", "./.", "."]
# The rsIDs the mini ClinVar's records carry, where PharmGKB's annotations are located.
RSIDS = {BRCA1_HET: "8001", REFCALL: "8004", NOCALL: "8005", DRUG: "8010"}
# The outside calls PharmCAT is given, from the fake callers: CYP2D6 agreed on the activity
# score alone (Aldy offers two diplotypes), CYP2B6 from Aldy, the HLA genes where OptiType
# and T1K agree (OptiType's diplotype), MT-RNR1 from mutserve (no CPIC variant).
OUTSIDE_LINES = (
    "CYP2D6\t\t\t1.0\n"
    "CYP2B6\t*1/*6\n"
    "HLA-A\t*01:01/*01:01\n"
    "HLA-B\t*08:01/*57:01\n"
    "MT-RNR1\tReference\n"
)


# Slice 1d. The scores' variants (each chosen score's file holds both: the het BRCA1 site
# and a position in the reference block) and the panel's ancestry positions (one where the
# gVCF has no record, and the block's again): the target VCF holds each we could read once,
# from our call.
PRS_SCORED = (BRCA1_HET[1], 20070)
PRS_ANCESTRY = (NO_RECORD[1], 20070)
PRS_GENOTYPES = ["0/1", "0/0"]
# The GWAS Catalog's associations, located at those ancestry positions (the panel's
# alleles there: the reference and `_alt`'s A). At the block's position a risk allele that
# is the reference (two copies: a finding) and one that is the ALT (none); at the position
# with no record the ALT (unknown). Then rows that are no statement: a weaker study of the
# first, a SNP the panel lacks, and a p-value above 5e-8.
GWAS_RELEASE = "20261003"
GWAS_ROWS = [
    Assoc(20070, "C"),
    Assoc(
        20070,
        "A",
        effect="0.02",
        ci="[0.01-0.03] unit decrease",
        trait="body height",
        uris=f"{EFO}EFO_0004339",
        gene="HMGA2",
    ),
    Assoc(6000, "A", trait="LDL cholesterol", uris=f"{EFO}EFO_0004611", gene="APOB"),
    Assoc(20070, "C", p="1E-9", study="GCST000002"),
    Assoc(BRCA1_HET[1], "A"),
    Assoc(20070, "C", p="1E-5"),
]


@dataclass(frozen=True)
class Genome:
    lab: GenomeLab
    clinvar38: Path
    deepvariant: FakeDeepVariant
    verifybamid: FakeVerifyBamID
    mutserve: FakeMutserve
    whatshap: FakeWhatsHap
    pgx: FakePgx
    table: CalibrationTable
    nextflow: FakeNextflow
    haplogrep: FakeHaplogrep
    vep: FakeVep
    stage3: FakeStage3
    deletions: FakeDeletions
    deletion_table: DeletionTable
    slice3d: FakeSlice3d
    haplocheck: FakeHaplocheck
    typing: FakeTyping

    @property
    def store(self) -> Path:
        return self.lab.paths.reports / STORE_NAME


@pytest.fixture
def genome(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Genome:
    """The mini GRCh38 lab with calibration tables of its own pipeline (stage 2b's, stage
    3's and the deletion screen's), its ClinVar release, slice 1b's inputs, the `sv` step's
    files, and the containers faked."""
    monkeypatch.setattr(tools, "GATE", tmp_path / "no-gate")
    # Trait sites off the mini contigs or past their ends are left out (read unknown).
    monkeypatch.setattr(
        pipeline,
        "TRAIT_ALLELES",
        tuple(a for a in TRAIT_ALLELES if a[1] <= GRCH38_CONTIGS.get(a[0], 0)),
    )
    lab = write_lab(tmp_path, cgd=[("GENEX", "AR")])
    table = write_calibration(lab, tmp_path / "calibration-scratch")
    write_stage3(lab)
    write_sv(lab)
    deletion_table = write_deletions(lab)
    write_slice3d(lab)

    def base(pos: int) -> str:
        return genome_bases(lab.fasta, "chr1", pos)

    records = []
    for claim in GENOME_CLAIMS:
        variation_id, pos, gene, clnsig = claim
        # WRONG_REF names a REF the reference does not have.
        ref = _alt(base(pos)) if (variation_id, pos) == WRONG_REF[:2] else base(pos)
        info = {
            "CLNSIG": clnsig,
            "CLNREVSTAT": TWO_STARS,
            "GENEINFO": gene,
            "CLNDN": "Some_disease",
        }
        if claim in RSIDS:
            info["RS"] = RSIDS[claim]
        records.append(("1", pos, variation_id, ref, _alt(ref), info))
    for variation_id, pos, gene, clnsig in LONG_DELETIONS:
        info = {"CLNSIG": clnsig, "CLNREVSTAT": TWO_STARS, "GENEINFO": gene}
        span = genome_bases(lab.fasta, "chr1", pos, 61)
        records.append(("1", pos, variation_id, span, span[0], info))
    chrm_ref = genome_bases(lab.fasta, "chrM", CHRM_CLAIM[1])
    for variation_id, pos, gene, clnsig in (CHRM_CLAIM, CHRM_REFERENCE):
        ref = genome_bases(lab.fasta, "chrM", pos)
        info = {"CLNSIG": clnsig, "CLNREVSTAT": TWO_STARS, "GENEINFO": gene}
        records.append(("MT", pos, variation_id, ref, _alt(ref), info))
    clinvar38 = write_clinvar(tmp_path / "clinvar38.vcf.gz", "GRCh38", records)

    def at(claim: tuple[int, int, str, str], **kw: Any) -> str:
        pos = claim[1]
        return genome_variant(lab.fasta, "chr1", pos, [_alt(base(pos))], **kw)

    gvcf = [
        at(BRCA1_HET, gt="0/1", gq=50, ad=[15, 15]),
        at(CGD_RECESSIVE, gt="0/1", gq=45, ad=[14, 16]),
        at(SECOND_RECESSIVE, gt="0/1", gq=45, ad=[15, 15]),
        at(NO_INHERITANCE, gt="0/1", gq=45, ad=[14, 16]),
        at(REFCALL, gt="0/0", gq=30, ad=[25, 3], filt="RefCall"),
        at(NOCALL, gt="./.", gq=5, ad=[2, 2], filt="NoCall"),
        at(DRUG, gt="1/1", gq=40, ad=[0, 28]),
        genome_block(lab.fasta, "chr1", *BLOCK, gq=50, min_dp=20),
        # ClinVar classifies it in no record: slice 1e's VEP annotates it (`FakeVep`).
        genome_variant(
            lab.fasta, "chr1", PREDICTED_POS, [_alt(base(PREDICTED_POS))],
            gt="0/1", gq=45, ad=[15, 15],
        ),
    ]  # fmt: skip
    fake_dv = FakeDeepVariant(gvcf, dict(GRCH38_CONTIGS))
    fake_vb = FakeVerifyBamID()
    fake_mutserve = FakeMutserve([(CHRM_CLAIM[1], chrm_ref, _alt(chrm_ref), 0.99)])
    fake_whatshap = FakeWhatsHap("in_trans")
    monkeypatch.setattr(deepvariant, "run_container", fake_dv)
    monkeypatch.setattr(deepvariant, "docker_memory", lambda: 64 * 2**30)
    monkeypatch.setattr(qc, "run_container", fake_vb)
    monkeypatch.setattr(mito, "run_container", fake_mutserve)
    monkeypatch.setattr(phasing, "run_container", fake_whatshap)

    def labels(claim: tuple[int, int, str, str]) -> tuple[str, ...]:
        ref = base(claim[1])
        return (ref + ref, ref + _alt(ref), _alt(ref) * 2)

    def position(chrom: str, pos: int, gene: str) -> tuple[str, int, str, str, str]:
        ref = genome_bases(lab.fasta, chrom, pos)
        return (chrom, pos, ref, _alt(ref), gene)

    write_pgx(
        lab,
        [position(*p) for p in PGX_POSITIONS],
        [
            Ann(
                "701",
                "rs8001",
                "TNF",
                "2B",
                labels(BRCA1_HET),
                worse=labels(BRCA1_HET)[1:],
            ),
            Ann(
                "702",
                "rs8004",
                "ADRB2",
                "2A",
                labels(REFCALL),
                worse=labels(REFCALL)[:1],
            ),
            Ann("703", "rs8005", "MTHFR", "1B", labels(NOCALL), drugs="methotrexate"),
            Ann("704", "rs8010", "CYP2C19", "1B", labels(DRUG), drugs="clopidogrel"),
            Ann("708", "rs8004", "CYP2C19", "2A", labels(REFCALL), drugs="fentanyl"),
            Ann("705", "rs8010", "XRCC1", "1A", labels(DRUG)),
            Ann("706", "CYP2A6*1, CYP2A6*2", "CYP2A6", "1B", ("*1/*1",)),
            Ann("707", "rs99999", "EGFR", "2B"),
        ],
    )
    fake_pgx = FakePgx()
    fake_slice3d = FakeSlice3d()
    for module in (hla, pharmcat):
        monkeypatch.setattr(module, "run_container", fake_pgx)
    monkeypatch.setattr(cyp2d6, "run_container", fake_slice3d.over(fake_pgx))
    write_prs(lab, PRS_SCORED, PRS_ANCESTRY)
    fake_nextflow = FakeNextflow()
    monkeypatch.setattr(pgsc, "run_tool", fake_nextflow)
    monkeypatch.setattr(pgsc, "docker_memory", lambda: 64 * 2**30)
    monkeypatch.setattr(pgsc, "container_user", lambda: None)
    write_gwas(lab.paths.lab / "gwas" / GWAS_RELEASE / GWAS_DOWNLOAD, GWAS_ROWS)
    fake_haplogrep = FakeHaplogrep()
    monkeypatch.setattr(haplogroup, "run_container", fake_haplogrep)
    fake_vep = FakeVep()
    monkeypatch.setattr(vep, "run_container", fake_vep)
    fake_stage3 = FakeStage3()
    for module in (expansionhunter, yhaplogroup):
        monkeypatch.setattr(module, "run_container", fake_stage3)
    monkeypatch.setattr(smn, "run_container", fake_slice3d.over(fake_stage3))
    monkeypatch.setattr(expansionhunter, "run_tool", fake_stage3.tool)
    fake_deletions = FakeDeletions()
    monkeypatch.setattr(pipeline, "over_readable", dellys_ratio)
    for module in (deletion_callers, deletion_truvari):
        monkeypatch.setattr(module, "run_container", fake_slice3d.over(fake_deletions))
    for module in (cnv_callers, insertions, paralogs):
        monkeypatch.setattr(module, "run_container", fake_slice3d)
    for module in (insertions, paralogs):
        monkeypatch.setattr(module, "run_tool", fake_slice3d.tool)
    fake_haplocheck = FakeHaplocheck()
    monkeypatch.setattr(haplocheck, "run_container", fake_haplocheck)
    fake_typing = FakeTyping(lab.fasta)
    fake_typing.install(monkeypatch)
    return Genome(
        lab,
        clinvar38,
        fake_dv,
        fake_vb,
        fake_mutserve,
        fake_whatshap,
        fake_pgx,
        table,
        fake_nextflow,
        fake_haplogrep,
        fake_vep,
        fake_stage3,
        fake_deletions,
        deletion_table,
        fake_slice3d,
        fake_haplocheck,
        fake_typing,
    )


def _grading(qc_thresholds: QcThresholds = MINI_QC) -> Grading:
    return replace(load_grading(), qc=qc_thresholds)


def _run_genome(
    g: Genome,
    *,
    qc_thresholds: QcThresholds = MINI_QC,
    clinvar38: Path | None = None,
    sex: Literal["male", "female"] | None = "male",
    grading: Grading | None = None,
    **kw: Any,
) -> str:
    return pipeline.run_genome(
        g.lab.paths,
        fastq1=g.lab.fastq1,
        fastq2=g.lab.fastq2,
        clinvar38=clinvar38 or g.clinvar38,
        sex=sex,
        grading=grading if grading is not None else _grading(qc_thresholds),
        gene_validity=g.lab.gene_validity,
        cgd=g.lab.cgd,
        threads=2,
        **kw,
    )


def test_a_run_opens_no_network_connection(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """README, "Privacy and network": `genokeeper run` needs no network once the lab is built.
    Every name lookup and socket connection from this process fails the test. Bound: a
    subprocess opens its own sockets; the containers have none (`--network none`, tested in
    test_containers.py), and the native tools (bwa, samtools) open none."""
    opened: list[str] = []

    def refuse(*args: object, **kwargs: object) -> NoReturn:
        opened.append(repr(args[:2]))
        raise OSError("network refused by the test")

    monkeypatch.setattr(socket, "getaddrinfo", refuse)
    monkeypatch.setattr(socket, "create_connection", refuse)
    monkeypatch.setattr(socket.socket, "connect", refuse)
    monkeypatch.setattr(socket.socket, "connect_ex", refuse)
    assert _run_genome(genome)
    assert opened == []


def test_run_records_the_analyser(genome: Genome) -> None:
    run_id = _run_genome(genome)
    assert _tools(genome, run_id)["analyser"] == analyser_identity()


def test_after_a_run_on_the_newest_files_a_refresh_needs_no_run(
    genome: Genome,
) -> None:
    # `refresh.run_needed` reads `run.inputs` as `run_genome` records them, not as a fake
    # writes them: right after a run on the lab's newest files, no grading input differs.
    lab = genome.lab.paths.lab
    newest = lab / "clinvar" / "20261011" / "clinvar_GRCh38.vcf.gz"
    newest.parent.mkdir(parents=True)
    shutil.copy(genome.clinvar38, newest)
    shutil.copy(f"{genome.clinvar38}.tbi", f"{newest}.tbi")
    _run_genome(genome, clinvar38=newest)
    latest = snapshots(genome.lab.paths.reports / "snapshots")[-1]
    assert not refresh.run_needed(lab, latest, analyser_identity())
    dosage = lab / "clingen-dosage" / "29991231" / DOSAGE_FILE
    dosage.parent.mkdir()
    dosage.write_text(
        next((lab / "clingen-dosage").glob(f"*/{DOSAGE_FILE}")).read_text() + "\n"
    )
    assert refresh.run_needed(lab, latest, analyser_identity())


def test_run_genome_end_to_end(genome: Genome) -> None:
    run_id = _run_genome(genome)
    with connect(genome.store) as con:

        def statement(claim: tuple[int, int, str, str]) -> dict[str, Any]:
            return _row(con, run_id, claim[0])

        accounting = con.execute(
            "SELECT tool, input_rows, findings, watch, non_findings, unassessed, dropped"
            " FROM accounting WHERE run_id = ? AND tool = 'clinvar'",
            [run_id],
        ).fetchall()
        without_call = con.execute(
            "SELECT count(*) FROM statement s LEFT JOIN call c"
            " ON c.run_id = s.run_id AND c.vid = s.vid"
            " WHERE s.run_id = ? AND s.vid IS NOT NULL AND c.vid IS NULL",
            [run_id],
        ).fetchone()
        row_types = dict(
            con.execute(
                "SELECT row_type, count(*) FROM call WHERE run_id = ? GROUP BY row_type",
                [run_id],
            ).fetchall()
        )
        inputs = _inputs_json(con, run_id)
        tools_row = con.execute(
            "SELECT tools FROM run WHERE run_id = ?", [run_id]
        ).fetchone()
        kept = (
            *GENOME_CLAIMS[:6],
            DRUG,
            SECOND_RECESSIVE,
            IN_BLOCK,
            CHRM_CLAIM,
            CHRM_REFERENCE,
        )
        rows = {c[0]: statement(c) for c in kept}

    # Every claim the release keeps has a call row, every row type among them; the
    # accounting balances.
    assert without_call == (0,)
    assert row_types == {
        # Slice 1e's predicted stop-gain among them, and slice 3d's insertion: Scramble's
        # HG002 Alu at chr22:50623930 lies in ARSA's exon.
        "PASS": 8,
        "RefCall": 1,
        "NoCall": 1,
        "none": 1,
        "ref_block": 3,  # a GWAS association's in the block
    }
    ((tool, input_rows, findings, watch, non_findings, unassessed, dropped),) = (
        accounting
    )
    reasons = {k: v for k, v in json.loads(dropped).items() if v}
    assert tool == "clinvar"
    # The carried drug_response claim is a finding since slice 1b.
    assert (input_rows, findings, watch, non_findings, unassessed) == (16, 6, 0, 3, 2)
    assert reasons == {
        "benign": 1,
        "vus_outside_lists": 1,
        "ref_disagrees_with_reference": 1,
        "structural_variant": 2,
    }
    assert input_rows == findings + watch + non_findings + unassessed + sum(
        reasons.values()
    )

    het = rows[BRCA1_HET[0]]
    assert (het["kind"], het["topic"], het["dosage"], het["row_type"]) == (
        "finding",
        "risks",
        "1",
        "PASS",
    )
    # The CGD-recessive gene's two hets, phased in trans by reads: a finding each.
    for pair in (CGD_RECESSIVE, SECOND_RECESSIVE):
        assert rows[pair[0]]["kind"] == "finding"
        assert IN_TRANS_REASON in rows[pair[0]]["reason"]
    assert genome.whatshap.sites == [("chr1", 2000), ("chr1", 2100)]
    assert inputs["phased_pairs"] == {"in_trans": 1, "in_cis": 0, "unphased": 0}
    # chrM from mutserve, never from DeepVariant: one copy at its level, medium; a covered
    # position without a variant is the reference.
    chrm = rows[CHRM_CLAIM[0]]
    assert (chrm["kind"], chrm["dosage"], chrm["row_type"], chrm["level"]) == (
        "finding",
        "1",
        "PASS",
        "medium",
    )
    chrm_reference = rows[CHRM_REFERENCE[0]]
    assert (chrm_reference["kind"], chrm_reference["dosage"]) == ("non_finding", "0")
    assert chrm_reference["row_type"] == "ref_block"
    assert genome.mutserve.runs == 1
    # A claim inside a reference block: two reference copies at the block's GQ.
    in_block = rows[IN_BLOCK[0]]
    assert (in_block["kind"], in_block["gt"], in_block["dosage"]) == (
        "non_finding",
        "0/0",
        "0",
    )
    assert (in_block["row_type"], in_block["level"]) == ("ref_block", "high")
    # p_wrong is the rate measured on HG003 for the call's cell, with its interval: here
    # one error in a million units in every cell.
    errors, total = CALIBRATED_ERRORS
    lo, hi = jeffreys(errors, total)
    for claim, cell in (
        (BRCA1_HET, CellKey("variant", "snv", "easy", 50)),
        (IN_BLOCK, CellKey("ref_block", "snv", "easy", 50)),
        (REFCALL, CellKey("RefCall", "snv", "easy", 30)),
    ):
        row = rows[claim[0]]
        assert genome.table.rate_for(cell).rate == errors / total
        assert (row["p_wrong"], row["p_wrong_lo"], row["p_wrong_hi"]) == pytest.approx(
            (errors / total, lo, hi)
        )
        assert "outside calibrated regions" not in row["warnings"]
    assert rows[NO_INHERITANCE[0]]["kind"] == "finding"
    assert INHERITANCE_REASON in rows[NO_INHERITANCE[0]]["reason"]
    assert (rows[REFCALL[0]]["kind"], rows[REFCALL[0]]["dosage"]) == (
        "non_finding",
        "0",
    )
    assert rows[NOCALL[0]]["kind"] == "unassessed"
    assert rows[NO_RECORD[0]]["kind"] == "unassessed"
    assert rows[NO_RECORD[0]]["row_type"] == "none"
    # A carried drug_response claim (slice 1b): a finding under drugs.
    assert (rows[DRUG[0]]["kind"], rows[DRUG[0]]["topic"]) == ("finding", "drugs")

    # QC was recorded, with the grading inputs.
    assert inputs["qc"]["metrics"]["mean_depth"] > 0
    assert inputs["sex"] == {"value": "male", "decided_by": "given"}
    assert inputs["grading"] == {"given": True}
    # By name, so that a later version's page can say which genes this run searched.
    assert {"BRCA1", "LDLR"} <= set(inputs["screened_genes"])
    assert inputs["gene_validity"] == {
        "path": str(genome.lab.gene_validity),
        "sha256": sha256_file(genome.lab.gene_validity),
        "date": "20261018",
        "present": True,
    }
    assert inputs["cgd"] == {
        "path": str(genome.lab.cgd),
        "sha256": sha256_file(genome.lab.cgd),
        "present": True,
    }
    manifest = faf_folder(genome.lab.paths.lab) / "manifest.json"
    assert (inputs["faf"]["path"], inputs["faf"]["sha256"]) == (
        str(manifest),
        sha256_file(manifest),
    )
    assert genome.verifybamid.calls == 1 and genome.deepvariant.calls == 1
    assert set(inputs["steps"]) >= {
        "align",
        "qc",
        "call",
        "claims",
        "genotypes",
        "mito",
        "phases",
        "pgx_alleles",
        "pgx_genotypes",
        "bcyrius",
        "aldy",
        "hla_reads",
        "optitype",
        "t1k",
        "pharmcat",
        "scoring_files",
        "prs_genotypes",
        "pgsc",
        "scoring_files_research",
        "prs_genotypes_research",
        "pgsc_research",
        "haplogroup",
        "gwas_alleles",
        "gwas_genotypes",
        "repeats",
        "smn",
        "yleaf",
        "delly",
        "dysgu",
        "deletions_union",
        "coverage",
        "dosage",
        *SLICE3D_STEPS,
    }
    assert not any(step["reused"] for step in inputs["steps"].values())
    assert tools_row is not None
    tools_json = json.loads(tools_row[0])
    assert tools_json["clinvar"] == CLINVAR_RELEASE
    assert tools_json["gnomad_faf"] == (
        f"{inputs['faf']['release']}, floor {inputs['faf']['floor']}"
    )
    # The run records the seven versions the table is checked against, and the table.
    assert {key: tools_json[key] for key in VERSION_KEYS} == genome.table.versions
    folder = table_dir(genome.lab.paths.lab)
    bench = layout(genome.lab.paths.lab)["truth"] / BENCH_BED
    assert inputs["calibration"] == {
        "path": str(folder),
        "manifest_sha256": sha256_file(folder / "manifest.json"),
        "benchmark": {"path": str(bench), "sha256": sha256_file(bench)},
        "hg002_cells": {"reason": NOT_MEASURED},
    }
    # What a refresh compares with the lab: the run recorded each lab table as found.
    lab = genome.lab.paths.lab
    assert "small_variants/manifest.json" in inputs["tables"]
    for name in refresh.LAB_TABLES:
        assert refresh._recorded(inputs, name) == refresh._on_disk(lab, name)  # pyright: ignore[reportPrivateUsage]

    # A rerun reuses every step: nothing is aligned, measured or called again.
    again = _run_genome(genome)
    assert again != run_id
    with connect(genome.store) as con:
        rerun = _inputs_json(con, again)
    assert all(step["reused"] for step in rerun["steps"].values())
    assert {"coverage", "dosage", "repeats"} <= set(rerun["steps"])
    assert genome.verifybamid.calls == 1 and genome.deepvariant.calls == 1
    assert genome.mutserve.runs == 1 and len(genome.whatshap.sites) == 2
    assert genome.pgx.runs == dict.fromkeys(
        ("bcyrius", "aldy", "optitype", "t1k", "pharmcat"), 1
    ) | {"aldy": 2}  # CYP2D6 and CYP2B6
    assert genome.nextflow.runs == 2  # the chosen scores' run and the research scores'
    assert genome.haplogrep.runs == 1
    # No HG002 allele is above its normal range, so REViewer draws nothing.
    # Parascopy's depth is the shared step's (`FakeSlice3d`), run once for SMN1 and the
    # paralog loci.
    assert genome.stage3.runs == dict.fromkeys(
        ("expansionhunter", "smncaller", "parascopy", "yleaf"), 1
    )
    assert genome.slice3d.runs == dict.fromkeys(
        (
            *("delly cnv", "parascopy depth", "cnvpytor", "insurveyor"),
            *("scramble", "truvari", "parascopy cn", "gauchian", "kilda", "aldy"),
        ),
        1,
    )
    # Each caller one container per primary chromosome of the mini FASTA (chr1, chrX, chrY).
    assert genome.deletions.runs == {"delly": 3, "dysgu": 3, "truvari": 1}
    # Dysgu's shards reach its cached step: every shard's records, kept on its chromosome.
    dysgu = Path(inputs["steps"]["dysgu"]["path"])
    with gzip.open(dysgu, "rt") as handle:
        chroms = [x.split("\t", 1)[0] for x in handle if not x.startswith("#")]
    assert chroms and set(chroms) == {"chr1", "chrX", "chrY"}


def test_run_writes_predicted_findings(genome: Genome) -> None:
    """Slice 1e in every run: VEP is given each PASS allele the user carries, offline in
    its image behind dna:annotate (SpliceAI on the listed genes), and grading keeps those
    no ClinVar record classifies germline; the stop-gain it predicts on BRCA1's MANE transcript (haploinsufficient,
    expressed, no NMD escape) is a finding under risks, validity limited, "predicted, not
    classified", with its call; the accounting counts every variant VEP was given; the
    feed puts it after the ClinVar findings."""
    run_id = _run_genome(genome)
    predicted = f"GRCh38:chr1:{PREDICTED_POS}:"
    classified = f"GRCh38:chr1:{CLASSIFIED_LOF_POS}:"
    # VEP is given the classified allele too: ClinVar's filter is at grading.
    assert sum(vid.startswith(predicted) for vid in genome.vep.sites) == 1
    assert sum(vid.startswith(classified) for vid in genome.vep.sites) == 1
    vep_run, *spliceai = genome.vep.runs
    assert vep_run == ("vep", "dna:annotate")
    assert spliceai and set(spliceai) == {("spliceai", "dna:spliceai")}
    with connect(genome.store) as con:
        (row,) = con.execute(
            "SELECT s.kind, s.topic, s.validity, s.source, s.reason, s.actionable,"
            " c.dosage FROM statement s JOIN call c ON c.run_id = s.run_id"
            " AND c.vid = s.vid WHERE s.run_id = ? AND s.statement_id LIKE 'predicted:%'",
            [run_id],
        ).fetchall()
        accounting = con.execute(
            "SELECT input_rows, findings, dropped FROM accounting"
            " WHERE run_id = ? AND tool = 'vep'",
            [run_id],
        ).fetchone()
        inputs = _inputs_json(con, run_id)
        loosest = Filters(min_reliability=Level.LOW, min_validity=Validity.LIMITED)
        order = [f["sources"][0]["source"] for f in query(con, None, loosest).findings]
    kind, topic, validity, source, reason, actionable, dosage = row
    assert (kind, topic, validity, source, actionable, dosage) == (
        "finding",
        "risks",
        "limited",
        "vep",
        False,
        "1",
    )
    assert reason.startswith("predicted, not classified") and "geneticist" in reason
    assert accounting is not None and accounting[:2] == (1, 1)
    assert not any(json.loads(accounting[2]).values())
    assert order.index("vep") > max(i for i, s in enumerate(order) if s == "clinvar")
    assert {"vep", "clingen_dosage"} <= set(inputs)
    assert {"clinvar_vids", "vep", "predicted_genotypes"} <= set(inputs["steps"])


def test_new_clinvar_release_reuses_vep(genome: Genome) -> None:
    first = _run_genome(genome)
    second = _run_genome(genome, clinvar38=_new_clinvar_release(genome, "20261101"))
    assert _tools(genome, second)["clinvar"] == "20261101"
    assert _step(genome, second, "vep")["reused"] is True
    assert _step(genome, first, "vep")["key"] == _step(genome, second, "vep")["key"]
    # The release's filter still runs at grading: its new records are another ClinVar's.
    assert (
        _step(genome, first, "clinvar_vids")["key"]
        != (_step(genome, second, "clinvar_vids")["key"])
    )


def test_a_claim_is_stored_under_the_gene_its_disease_names(genome: Genome) -> None:
    """The record lies in BRCA1, on the ACMG list, and in NTHL1, whose disease it names.
    GenCC alone curates that disease; ClinGen rates another one it names Limited, which
    neither keeps the claim in BRCA1 nor speaks for the first."""
    write_gene_validity(
        genome.lab.gene_validity,
        [
            ("BRCA1", "Definitive"),
            ("NTHL1", "Definitive"),
            ("NTHL1", "Limited", "MONDO:0000777"),
        ],
    )
    _write_gencc(genome, [("NTHL1", "MONDO:0100502", "Strong")])
    release = _new_clinvar_release(
        genome,
        "20261101",
        "BRCA1:672|NTHL1:4913",
        "MONDO:MONDO:0100502|MONDO:MONDO:0000777",
    )
    row = _statements(genome, _run_genome(genome, clinvar38=release))["clinvar:8099"]
    assert (row["gene"], row["validity"]) == ("NTHL1", "strong")


def test_a_run_grades_on_genccs_submissions_as_filed(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Both times the claims are graded: a submission that calls a disease dominant keeps it
    in a heading (BR-282), and without them nothing would say that it is missing."""
    path = _write_gencc(genome, [("BRCA1", "MONDO:0100502", "Limited")])
    seen: list[object] = []
    collect = ClaimsSource.collect

    def spy(self: ClaimsSource, ctx: RunContext) -> Collected:
        seen.append(ctx.submissions)
        return collect(self, ctx)

    monkeypatch.setattr(ClaimsSource, "collect", spy)
    _run_genome(genome)
    assert seen == [load_gencc(path)] * 2


@pytest.mark.parametrize(
    ("consequence", "score", "topic"),
    [
        ("SO:0001583|missense_variant", "0", "risks"),
        ("SO:0001587|nonsense", "0", "carrier"),
        ("SO:0001587|nonsense", "3", "risks"),
    ],
)
def test_a_claims_own_dominant_disease_reaches_its_grade(
    genome: Genome, consequence: str, score: str, topic: str
) -> None:
    """HBB is recessive on Tier 3; the record's one disease is curated dominant (the mini
    export's every mode is AD). A lost copy is a risk only by ClinGen's dosage score."""
    (dosage,) = genome.lab.paths.lab.glob(f"clingen-dosage/*/{DOSAGE_FILE}")
    write_dosage(dosage, [("BRCA1", "3"), ("HBB", score)])
    curated = [("BRCA1", "Definitive"), ("HBB", "Definitive", "MONDO:0054801")]
    write_gene_validity(genome.lab.gene_validity, curated)
    release = _new_clinvar_release(
        genome, "20261101", "HBB:3043", "MONDO:MONDO:0054801", consequence
    )
    row = _statements(genome, _run_genome(genome, clinvar38=release))["clinvar:8099"]
    # The sample has no call there: what a copy would be, unassessed.
    assert (row["kind"], row["topic"]) == ("unassessed", topic)


def test_clinvar_classified_allele_is_never_predicted(genome: Genome) -> None:
    run_id = _run_genome(genome)
    ref = genome_bases(genome.lab.fasta, "chr1", CLASSIFIED_LOF_POS)
    classified_lof_vid = f"GRCh38:chr1:{CLASSIFIED_LOF_POS}:{ref}:{_alt(ref)}"
    assert classified_lof_vid in genome.vep.sites
    ids = _statements(genome, run_id)
    assert not any(i.startswith(f"predicted:{classified_lof_vid}") for i in ids)
    # VEP was given the classified alleles too; grading neither predicts nor counts them.
    with gzip.open(_step(genome, run_id, "clinvar_vids")["path"], "rt") as handle:
        classified = set(handle.read().split())
    assert classified_lof_vid in classified
    acc = _accounting(genome, run_id, "vep")
    assert acc.input_rows == len(set(genome.vep.sites) - classified) == 1


def test_a_chrm_allele_vep_predicts_is_not_counted_no_predicted_effect(
    genome: Genome,
) -> None:
    # DeepVariant's chrM call, a stop-gain to the fake VEP: mutserve's, never VEP's.
    pos = CLASSIFIED_LOF_POS
    ref = genome_bases(genome.lab.fasta, "chrM", pos)
    genome.deepvariant.contigs["chrM"] = CHRM_LENGTH
    genome.deepvariant.records.append(
        genome_variant(
            genome.lab.fasta, "chrM", pos, [_alt(ref)], gt="1/1", gq=40, ad=[0, 30]
        )
    )
    run_id = _run_genome(genome)
    assert f"GRCh38:chrM:{pos}:{ref}:{_alt(ref)}" in genome.vep.sites
    acc = _accounting(genome, run_id, "vep")
    assert (acc.input_rows, acc.findings, acc.dropped["no_predicted_effect"]) == (
        1,
        1,
        0,
    )


def test_missing_vep_files_refused_before_any_step(genome: Genome) -> None:
    vep.vep_files(genome.lab.paths.lab).pext_max.unlink()
    _refused_before_any_step(genome, "no VEP 116 file.*bootstrap.sh --with-vep")


def test_run_states_the_haplogroup(genome: Genome) -> None:
    """Every run states the mitochondrial haplogroup from mutserve's homoplasmic calls,
    with Haplogrep3's version, tree and image in `run.tools`; when too much of chrM is
    uncovered, Haplogrep3 is not run and the haplogroup is unassessed with its reason."""
    run_id = _run_genome(genome)
    chrm_ref = genome_bases(genome.lab.fasta, "chrM", CHRM_CLAIM[1])
    # The homoplasmic call (0.99) is the VCF's one row.
    assert genome.haplogrep.vcf.splitlines()[-1] == (
        f"chrM\t{CHRM_CLAIM[1]}\t.\t{chrm_ref}\t{_alt(chrm_ref)}\t.\tPASS\t.\tGT\t1"
    )
    with connect(genome.store) as con:
        row = con.execute(
            "SELECT kind, topic, validity, claim, reason FROM statement"
            " WHERE run_id = ? AND statement_id = 'haplogrep3:haplogroup'",
            [run_id],
        ).fetchone()
        tools_row = con.execute(
            "SELECT tools FROM run WHERE run_id = ?", [run_id]
        ).fetchone()
    assert row is not None and row[:3] == ("finding", "ancestry", "strong")
    assert json.loads(row[3])["haplogroup"] == "J1c" and row[4] is None
    assert tools_row is not None
    tools_json = json.loads(tools_row[0])
    assert (tools_json["haplogrep3"], tools_json["haplogrep3_tree"]) == (
        haplogroup.HAPLOGREP_VERSION,
        haplogroup.TREE,
    )
    assert tools_json["haplogrep3_image"] == IMAGES["haplogrep3"]

    genome.mutserve.uncovered = range(1, 201)
    shutil.rmtree(genome.lab.paths.reports / "work" / "mito")
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        row = con.execute(
            "SELECT kind, reason FROM statement"
            " WHERE run_id = ? AND statement_id = 'haplogrep3:haplogroup'",
            [run_id],
        ).fetchone()
    assert row == (
        "unassessed",
        "200 of 16569 chrM positions below 10 reads; no haplogroup stated",
    )
    assert genome.haplogrep.runs == 1


STAGE3_TOOLS = ("expansionhunter", "smn", "yleaf")


def _stage3(
    con: duckdb.DuckDBPyConnection, run_id: str
) -> tuple[dict[str, dict[str, Any]], dict[str, tuple[int, ...]]]:
    """The run's stage-3 statements by statement id (with their gene calls), and each
    stage-3 tool's accounting (input_rows, findings, watch, non_findings, unassessed)."""
    cursor = con.execute(
        "SELECT s.statement_id, s.source, s.kind, s.reason, s.topic, s.actionable,"
        " s.claim, s.validity, s.exclusion, g.phenotype, g.level FROM statement s"
        " LEFT JOIN gene_call g"
        " ON g.run_id = s.run_id AND g.gene = s.gene AND s.source <> 'yleaf'"
        " WHERE s.run_id = ? AND s.source IN (?, ?, ?)",
        [run_id, *STAGE3_TOOLS],
    )
    names = [d[0] for d in cursor.description]
    rows = {row[0]: dict(zip(names, row, strict=True)) for row in cursor.fetchall()}
    accounting = {
        tool: tuple(counts)
        for tool, *counts in con.execute(
            "SELECT tool, input_rows, findings, watch, non_findings, unassessed"
            " FROM accounting WHERE run_id = ? AND tool IN (?, ?, ?)",
            [run_id, *STAGE3_TOOLS],
        ).fetchall()
    }
    return rows, accounting


# The X-linked loci, unassessed by the X-dosage rule under a [dosage] that is not calibrated
# (an empty `calibrated_on`, or no current `foundation` table), once the run's own checks
# pass.
X_LINKED = {"expansionhunter:FMR1", "expansionhunter:AFF2"}
# One X copy (a depth ratio of 0.5) or two, the run's X and Y depth ratios.
ONE_X = (0.5, 0.5)
ONE_SEX_SCORES = sum(s.sex is not None for s in load_scores())
TWO_X = (1.0, 0.0)
# HG002's slice-3e output (`hg002.eh3e.*`, male, one X) as the run grades it: Task 4's
# record, with the flanking condition off for two distinct autosomal alleles (CNBP 15/16 and
# FGF14 17/19 normal). AFF2 needs a calibrated one-X dosage.
ELEVEN_NORMAL = {"HTT", "DMPK", "C9orf72", "ATXN1", "ATXN3", "ATXN7", "ATN1", "FXN"}
ELEVEN = ELEVEN_NORMAL | {"ATXN2", "CACNA1A", "AR"}
NEW_NORMAL = {"TCF4", "PABPN1", "CNBP", "ATXN10", "TBP", "FGF14", "AFF2"}
SAME_LENGTH = (
    "not assessed (the two alleles are the same length: a longer one may be hidden);"
    " needs PCR sizing"
)
NEW_UNASSESSED = {
    # 31 CGG on one spanning read.
    "FMR1": "not assessed (an allele has fewer than 3 spanning reads); needs a targeted"
    " PCR test",
    "NOP56": "not assessed (an allele has fewer than 3 spanning reads); needs"
    " repeat-primed PCR",
    **dict.fromkeys(("PPP2R2B", "JPH3", "ZFHX3", "THAP11"), SAME_LENGTH),
}
EXCLUSION_NORMAL = {"CNBP", "ATXN10", "TBP", "FGF14", "AFF2", "RFC1"}


def _dosage_at(
    genome: Genome,
    monkeypatch: pytest.MonkeyPatch,
    ratios: tuple[float, float],
    **kw: Any,
) -> Grading:
    """A grading whose [dosage] is calibrated (`kw` replacing its fields) over a current
    `foundation` table, the run's X and Y depth ratios `ratios`."""
    lab = genome.lab.paths.lab
    versions = calibrate_foundation.foundation_versions(lab)
    write_calibration_table(lab, "foundation", lambda _: None, versions)
    monkeypatch.setattr(pipeline, "measure_ratios", lambda *_a, **_k: ratios)
    g = _grading()
    fields: dict[str, Any] = {"calibrated_on": "2026-10-30 test"} | kw
    return replace(g, dosage=replace(g.dosage, **fields))


def _eh_line(vcf: str, varid: str, alt: str, sample: str) -> str:
    """`vcf` with `varid`'s ALT and sample column replaced."""
    lines = vcf.splitlines()
    (i,) = [n for n, line in enumerate(lines) if f";VARID={varid};" in line]
    fields = lines[i].split("\t")
    fields[4], fields[9] = alt, sample
    lines[i] = "\t".join(fields)
    return "\n".join(lines) + "\n"


# The 23 loci written as not covered, each with its own reason whatever the run.
NOT_COVERED_IDS = {f"expansionhunter:{entry.gene}" for entry in NOT_COVERED}


def _assert_stage3_unassessed(genome: Genome, run_id: str, reason: str) -> None:
    """Every stage-3 statement unassessed with `reason`, FMR1 and AFF2 included, but the
    not-covered loci's, with their own; no stage-3 container ran; each tool's accounting
    balances."""
    with connect(genome.store) as con:
        rows, accounting = _stage3(con, run_id)
        inputs = _inputs_json(con, run_id)
    repeats = [r for r in rows.values() if r["source"] == "expansionhunter"]
    assert len(repeats) == 49
    assert {r["kind"] for r in rows.values()} == {"unassessed"}
    assert NOT_COVERED_IDS <= set(rows)
    assert all(rows[i]["reason"].startswith("not covered:") for i in NOT_COVERED_IDS)
    graded = set(rows) - NOT_COVERED_IDS
    assert {
        "expansionhunter:RFC1",
        "expansionhunter:CFTR-polyT-TG",
        *X_LINKED,
    } <= graded
    assert {rows[i]["reason"] for i in graded} == {reason}
    assert {i for i, r in rows.items() if r["source"] != "expansionhunter"} == {
        "smn:SMN1",
        "yleaf:haplogroup",
    }
    assert genome.stage3.runs == {}
    assert accounting == {
        "expansionhunter": (49, 0, 0, 0, 49),
        "smn": (1, 0, 0, 0, 1),
        "yleaf": (1, 0, 0, 0, 1),
    }
    assert not {"repeats", "smn", "yleaf"} & set(inputs["steps"])
    assert inputs["stage3"] == {"table": None, "reason": reason}


def test_uncalibrated_stage3_unassessed(genome: Genome) -> None:
    """With no stage-3 table no stage-3 tool runs: every locus, SMN1 and the Y haplogroup
    are unassessed with the calibrate command, and the rest of the run is written."""
    shutil.rmtree(stage3_dir(genome.lab.paths.lab))
    run_id = _run_genome(genome)
    _assert_stage3_unassessed(genome, run_id, NOT_CALIBRATED)
    assert NOT_CALIBRATED.endswith("run `genokeeper calibrate`")


def test_missing_parascopy_data_leaves_stage3_unassessed(genome: Genome) -> None:
    """A lab without the bootstrap's Parascopy data runs: stages 1-2 are written and every
    stage-3 gene is unassessed with a reason naming the bootstrap."""
    root = genome.lab.paths.lab / "parascopy"
    shutil.rmtree(root)
    run_id = _run_genome(genome)
    reason = (
        f"stage 3 not run: {root}: no Parascopy data md5s; run scripts/bootstrap.sh"
    )
    _assert_stage3_unassessed(genome, run_id, reason)


@pytest.mark.parametrize(
    ("key", "value"),
    [
        ("expansionhunter", "genomelab/expansionhunter:5.0.0-other"),
        ("exclusion", '{"min_spanning": 4}'),
    ],
)
def test_stale_stage3_table_unassessed(genome: Genome, key: str, value: str) -> None:
    """A stage-3 table measured with another ExpansionHunter image, or under another
    [exclusion], is refused as no table is, its reason naming the key that differs."""
    other: dict[str, Any] = {key: value}  # one version replaced
    write_stage3(genome.lab, **other)
    run_id = _run_genome(genome)
    reason = f"stale: {key} changed; run `genokeeper calibrate`"
    _assert_stage3_unassessed(genome, run_id, reason)


def test_calibrated_stage3_statements(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With a current table and a calibrated one-X dosage the three tools run on the run's
    CRAM and grade HG002's slice-3e output: eight of the eleven normal, ATXN2 and CACNA1A
    watch items (their intervals reach past the normal range), AR withheld by the table;
    of the thirteen new loci seven normal (AFF2 "normal, … on the one X"), FMR1 and NOP56
    on too few spanning reads and four with two alleles of one length unassessed; RFC1 and
    CFTR normal; the 23 not-covered loci unassessed; SMN1 two copies, reduced risk; the Y
    haplogroup stated. No repeat statement is actionable, none a watch but the eleven's,
    TCF4's or PABPN1's; the accounting balances; the run records the table's versions,
    ExpansionHunter's build and the five images."""
    run_id = _run_genome(genome, grading=_dosage_at(genome, monkeypatch, ONE_X))
    with connect(genome.store) as con:
        rows, accounting = _stage3(con, run_id)
        inputs = _inputs_json(con, run_id)
        tools_row = con.execute(
            "SELECT tools FROM run WHERE run_id = ?", [run_id]
        ).fetchone()
    repeats = {
        i.removeprefix("expansionhunter:"): r
        for i, r in rows.items()
        if r["source"] == "expansionhunter"
    }
    kinds = {g: r["kind"] for g, r in repeats.items()}
    normal = ELEVEN_NORMAL | NEW_NORMAL | {"RFC1", "CFTR-polyT-TG"}
    assert {g for g, k in kinds.items() if k == "non_finding"} == normal
    assert {g for g, k in kinds.items() if k == "watch"} == {"ATXN2", "CACNA1A"}
    assert {g for g, k in kinds.items() if k == "watch"} <= ELEVEN | {"TCF4", "PABPN1"}
    assert repeats["AR"]["kind"] == "unassessed" and repeats["AR"]["reason"] == (
        FALSE_CALL
    )
    assert {g: repeats[g]["reason"] for g in NEW_UNASSESSED} == NEW_UNASSESSED
    assert {g for g, r in repeats.items() if r["exclusion"]} == EXCLUSION_NORMAL
    aff2 = repeats["AFF2"]
    assert aff2["reason"].startswith("normal, 19 GCC on the one X")
    assert repeats["CNBP"]["reason"] == (
        "normal: 15 and 16 CAGG, each allele read across in full"
    )
    assert json.loads(repeats["RFC1"]["claim"])["rfc1"] == {
        "call": "normal",
        "description": "no expanded allele",
    }
    assert repeats["CFTR-polyT-TG"]["reason"] == "no 5T allele: T 7/7, TG 10/12"
    # A finding at a non-standard locus, RFC1 or CFTR would be a possible one at validity
    # limited; HG002 has none.
    loci = load_grading().repeats.loci
    standard = {g for g, locus in loci.items() if locus.rule is Rule.STANDARD}
    for gene, row in repeats.items():
        if row["kind"] == "finding" and gene not in standard:
            assert row["validity"] == "limited" and "possible" in row["reason"]
    assert {f"expansionhunter:{g}" for g in repeats} >= NOT_COVERED_IDS
    assert {rows[i]["kind"] for i in NOT_COVERED_IDS} == {"unassessed"}
    assert repeats["HTT"]["phenotype"] == "normal"
    smn1 = rows["smn:SMN1"]
    assert (smn1["kind"], smn1["reason"], smn1["phenotype"]) == (
        "non_finding",
        TWO_COPIES_REASON,
        "reduced risk",
    )
    y = rows["yleaf:haplogroup"]
    assert (y["kind"], y["topic"]) == ("finding", "ancestry")
    assert json.loads(y["claim"])["haplogroup"] == "J-C134621"
    assert not any(r["actionable"] for r in rows.values())
    # 49 statements: 24 loci, RFC1, CFTR and 23 not covered. Watch: ATXN2, CACNA1A.
    # Normal: 8 of the eleven, the 7 new, RFC1 and CFTR (17). Unassessed: AR, FMR1, NOP56,
    # PPP2R2B, JPH3, ZFHX3, THAP11 and the 23 (30).
    assert accounting == {
        "expansionhunter": (49, 0, 2, 17, 30),
        "smn": (1, 0, 0, 1, 0),
        "yleaf": (1, 1, 0, 0, 0),
    }
    assert "reviewer" not in genome.stage3.runs
    versions = inputs["stage3"]["table"]
    assert inputs["stage3"]["reason"] is None
    assert versions["expansionhunter"] == IMAGES["expansionhunter"]
    assert tools_row is not None
    tools_json = json.loads(tools_row[0])
    assert tools_json["expansionhunter"] == EH_VERSION
    for name in ("expansionhunter", "reviewer", "smncaller", "parascopy", "yleaf"):
        assert tools_json[f"{name}_image"] == IMAGES[name]


def test_rfc1_failure_unassessed_rest_written(genome: Genome, tmp_path: Path) -> None:
    """ExpansionHunter's JSON without RFC1's motif analysis leaves RFC1 unassessed with the
    failure, keeps the repeats step, and the 24 loci and CFTR are graded as ever."""
    data = json.loads(genome.stage3.json.read_text())
    del data["LocusResults"]["RFC1"]["Variants"]["RFC1"]["RFC1MotifAnalysis"]
    genome.stage3.json = tmp_path / "eh.json"
    genome.stage3.json.write_text(json.dumps(data))
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        rows, accounting = _stage3(con, run_id)
        inputs = _inputs_json(con, run_id)
    rfc1 = rows["expansionhunter:RFC1"]
    assert rfc1["kind"] == "unassessed"
    assert rfc1["reason"].startswith("rfc1 failed: ")
    assert "no RFC1 motif analysis" in rfc1["reason"]
    assert "repeats" in inputs["steps"]
    assert rows["expansionhunter:HTT"]["kind"] == "non_finding"
    assert rows["expansionhunter:CNBP"]["kind"] == "non_finding"
    assert rows["expansionhunter:CFTR-polyT-TG"]["kind"] == "non_finding"
    # The calibrated run's counts, under the shipped [dosage]: AFF2 unassessed by the X
    # dosage, RFC1 by the failure.
    assert accounting["expansionhunter"] == (49, 0, 2, 15, 32)


def test_female_run_fmr1_two_x(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """A female run with two X copies grades FMR1 by the two-X rule: two distinct spanned
    alleles are normal; the table withholding `FMR1:two_x` leaves it unassessed with that
    reason."""
    grading = _dosage_at(genome, monkeypatch, TWO_X)
    two = _eh_line(
        genome.stage3.vcf.read_text(),
        "FMR1",
        "<STR29>,<STR31>",
        "1/2:SPANNING/SPANNING:29/31:29-29/31-31:8/8:10/10:0/0:11.189189",
    )
    genome.stage3.vcf = tmp_path / "eh.vcf"
    genome.stage3.vcf.write_text(two)
    run_id = _run_genome(genome, sex="female", grading=grading)
    with connect(genome.store) as con:
        rows, _accounting = _stage3(con, run_id)
    fmr1 = rows["expansionhunter:FMR1"]
    assert (fmr1["kind"], fmr1["exclusion"]) == ("non_finding", True)
    assert fmr1["reason"] == NORMAL_TWO_X.format(a=29, b=31, motif="CGG", gene="FMR1")
    write_stage3(
        genome.lab, withheld={**STAGE3_WITHHELD, two_x_key("FMR1"): X_RULE_DID_NOT_HOLD}
    )
    run_id = _run_genome(genome, sex="female", grading=grading)
    with connect(genome.store) as con:
        rows, _accounting = _stage3(con, run_id)
    fmr1 = rows["expansionhunter:FMR1"]
    assert (fmr1["kind"], fmr1["reason"]) == ("unassessed", X_RULE_DID_NOT_HOLD)


def test_xxy_run_fmr1_unassessed(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Two X copies with a Y present (XXY): two distinct spanned FMR1 alleles are seen, but
    the closing design leaves an XXY sample unassessed, naming the measured dosage."""
    grading = _dosage_at(genome, monkeypatch, (1.0, 0.5))
    two = _eh_line(
        genome.stage3.vcf.read_text(),
        "FMR1",
        "<STR29>,<STR31>",
        "1/2:SPANNING/SPANNING:29/31:29-29/31-31:8/8:10/10:0/0:11.189189",
    )
    genome.stage3.vcf = tmp_path / "eh.vcf"
    genome.stage3.vcf.write_text(two)
    run_id = _run_genome(genome, sex="female", grading=grading)
    with connect(genome.store) as con:
        rows, _accounting = _stage3(con, run_id)
    fmr1 = rows["expansionhunter:FMR1"]
    assert (fmr1["kind"], fmr1["reason"]) == (
        "unassessed",
        X_DOSAGE.format(copies="2 X and a Y"),
    )


def test_uncalibrated_dosage_fmr1_unassessed(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A measured one-X dosage under a [dosage] whose `calibrated_on` is empty is not used:
    FMR1 and AFF2 are unassessed by the X-dosage rule, naming `genokeeper calibrate`."""
    grading = _dosage_at(genome, monkeypatch, ONE_X, calibrated_on="")
    run_id = _run_genome(genome, grading=grading)
    with connect(genome.store) as con:
        rows, _accounting = _stage3(con, run_id)
    assert {(rows[i]["kind"], rows[i]["reason"]) for i in X_LINKED} == {
        ("unassessed", X_NOT_CALIBRATED)
    }


@pytest.mark.parametrize("table", ["missing", "stale"])
def test_x_linked_loci_need_a_current_foundation_table(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, table: str
) -> None:
    """A measured one-X dosage under the shipped `calibrated_on` is not used while the
    `foundation` table is missing or stale: the dosage statement refuses that dosage with
    the table's reason, and FMR1 and AFF2 are unassessed by the X-dosage rule, not graded on
    it. The loci off the X keep their grades."""
    assert load_grading().dosage.calibrated_on
    monkeypatch.setattr(pipeline, "measure_ratios", lambda *_a, **_k: ONE_X)
    reason = NOT_CALIBRATED
    if table == "stale":
        lab = genome.lab.paths.lab
        versions = calibrate_foundation.foundation_versions(lab) | {"dosage": "{}"}
        write_calibration_table(lab, "foundation", lambda _: None, versions)
        reason = "stale: dosage changed; run `genokeeper calibrate`"
    run_id = _run_genome(genome)
    dosage = _statements(genome, run_id)[DOSAGE_STATEMENT]
    assert (dosage["kind"], dosage["reason"]) == ("unassessed", reason)
    with connect(genome.store) as con:
        rows, _accounting = _stage3(con, run_id)
    assert {(rows[i]["kind"], rows[i]["reason"]) for i in X_LINKED} == {
        ("unassessed", X_NOT_CALIBRATED)
    }
    assert rows["expansionhunter:HTT"]["kind"] == "non_finding"


def test_run_passes_min_spanning(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`[exclusion] min_spanning` reaches the source: at 50, under a table written with it,
    every non-standard locus is unassessed on too few spanning reads, and CFTR unread."""
    grading = _dosage_at(genome, monkeypatch, ONE_X)
    grading = replace(grading, exclusion=replace(grading.exclusion, min_spanning=50))
    write_stage3(genome.lab, grading=grading)
    run_id = _run_genome(genome, grading=grading)
    with connect(genome.store) as con:
        rows, _accounting = _stage3(con, run_id)
    loci = grading.repeats.loci
    other = {g for g, locus in loci.items() if locus.rule is not Rule.STANDARD}
    assert len(other) == 11
    for gene in other:
        row = rows[f"expansionhunter:{gene}"]
        assert row["kind"] == "unassessed", gene
        assert "an allele has fewer than 50 spanning reads" in row["reason"], gene
    assert rows["expansionhunter:CFTR-polyT-TG"]["reason"] == CFTR_UNREAD


def test_repeats_step_keyed_on_what_its_build_reads(genome: Genome) -> None:
    """A [repeat_loci] edit that changes no call (a note, the evidence, a disease
    threshold) reuses the repeats step; one to a field its build reads (`locus_id` and
    `variant_id` name the catalog entry, `normal_max` picks the loci REViewer draws) runs it
    again."""
    _run_genome(genome)
    loci = _grading().repeats.loci
    htt = loci["HTT"]
    worded = replace(htt, note="reworded", evidence="other", pathogenic_min=41)
    graded = replace(
        _grading(), repeats=replace(_grading().repeats, loci={**loci, "HTT": worded})
    )
    # The stage-3 table measures the thresholds: one measured under each grading.
    write_stage3(genome.lab, grading=graded)
    run_id = _run_genome(genome, grading=graded)
    with connect(genome.store) as con:
        reused = _inputs_json(con, run_id)
    assert reused["steps"]["repeats"]["reused"]
    # Each field the build reads, edited alone from the first run's: a key without it would
    # find that run's step and reuse it.
    for read in (
        {"normal_max": htt.normal_max + 1},
        {"variant_id": f"{htt.variant_id}_other"},
        {"locus_id": f"{htt.locus_id}_other"},
    ):
        edited = replace(htt, **read)
        redrawn = replace(
            _grading(),
            repeats=replace(_grading().repeats, loci={**loci, "HTT": edited}),
        )
        write_stage3(genome.lab, grading=redrawn)
        run_id = _run_genome(genome, grading=redrawn)
        with connect(genome.store) as con:
            again = _inputs_json(con, run_id)
        assert not again["steps"]["repeats"]["reused"], read


def test_expanded_allele_drawn_by_reviewer(genome: Genome, tmp_path: Path) -> None:
    """An HTT allele of 45 CAG (HG002's 24 grown past the full-penetrance threshold) is a
    finding, screening only, with the image REViewer drew of that locus alone."""
    vcf = FakeStage3().vcf.read_text()
    grown = vcf.replace("<STR24>", "<STR45>").replace(
        "17/24:17-17/24-24", "17/45:17-17/45-45"
    )
    assert grown.count("45-45") == 1
    genome.stage3.vcf = tmp_path / "eh.vcf"
    genome.stage3.vcf.write_text(grown)
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        rows, _accounting = _stage3(con, run_id)
    htt = rows["expansionhunter:HTT"]
    assert (htt["kind"], htt["actionable"]) == ("finding", False)
    assert "screening result, needs confirmation" in htt["reason"]
    image = json.loads(htt["claim"])["image"]
    assert image is not None and Path(image).name == "rev.HTT.svg"
    assert genome.stage3.runs["reviewer"] == 1


def test_low_reliability_gene_level_non_finding_is_probably_not(
    genome: Genome, tmp_path: Path
) -> None:
    """AR called with two alleles on this male's X is a non-finding at low reliability,
    which `genotype --gene AR` answers as probably not a carrier, as a site at low is."""
    vcf = FakeStage3().vcf.read_text()
    two = vcf.replace("\tT\t<STR27>\t", "\tT\t<STR20>,<STR22>\t").replace(
        "1:SPANNING:27:27-27:3:6:0:",
        "1/2:SPANNING/SPANNING:20/22:20-20/22-22:3/3:6/6:0/0:",
    )
    assert two.count("SPANNING/SPANNING:20/22") == 1
    write_stage3(genome.lab, withheld={})
    genome.stage3.vcf = tmp_path / "eh.vcf"
    genome.stage3.vcf.write_text(two)
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        found = genotype(con, run_id, gene="AR")
    (ar,) = [s for s in found.sites if s["marker"]["grch38"] is None]
    assert ar["kind"] == "non_finding"
    assert ar["answer"] == "probably_not_a_carrier"


def test_stage3_statements_answer_genotype_and_show(genome: Genome) -> None:
    """A stage-3 gene's statement answers `genotype --gene` and `show`, whatever its kind:
    HTT normal, SMN1 two copies (and no "main mechanism not assessed" line), ATXN2 a
    borderline watch."""
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        found = {g: genotype(con, run_id, gene=g) for g in ("HTT", "SMN1", "ATXN2")}
        _run, shown = show(con, run_id, "smn:SMN1")
    level = {
        g: [s for s in r.sites if s["marker"]["grch38"] is None]
        for g, r in found.items()
    }
    assert found["HTT"].assessed
    (htt,) = level["HTT"]
    assert (htt["kind"], htt["answer"]) == ("non_finding", "not_a_carrier")
    assert htt["not_a_finding_because"] == "normal"
    (smn1,) = level["SMN1"]
    assert (smn1["kind"], smn1["claim"]["smn1"]) == ("non_finding", 2)
    # Two copies leave a 2+0 carrier possible: never a plain "not a carrier".
    assert smn1["answer"] == "probably_not_a_carrier"
    assert smn1["not_a_finding_because"] == TWO_COPIES_REASON
    smn1_gene = found["SMN1"].gene
    assert (
        smn1_gene is not None and smn1_gene["dominant_mechanism_not_assessed"] is None
    )
    assert shown is not None
    assert (shown["kind"], shown["claim"]["smn1"]) == ("non_finding", 2)
    (atxn2,) = level["ATXN2"]
    assert (atxn2["kind"], atxn2["answer"]) == ("watch", "unknown")
    assert "borderline, indeterminate" in atxn2["not_a_finding_because"]


def test_fmr1_unassessed_at_the_default_filters(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """FMR1's unassessed statement is in `query`'s default output, with its reason."""
    run_id = _run_genome(
        genome, grading=_dosage_at(genome, monkeypatch, ONE_X, calibrated_on="")
    )
    with connect(genome.store) as con:
        result = query(con, run_id, Filters())
    fmr1 = result.unassessed["by_gene"]["FMR1"]
    assert fmr1["reasons"] == {f"{GENE_UNRESOLVED}: {X_NOT_CALIBRATED}": 1}


def test_withheld_y_haplogroup_at_the_default_filters(genome: Genome) -> None:
    """A Y haplogroup the table withholds is unassessed in `query`'s default output, with
    the table's reason, as FMR1's unassessed statement is."""
    write_stage3(genome.lab, withheld={YLEAF_KEY: YLEAF_WITHHELD})
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        result = query(con, run_id, Filters())
    # Beside it the dosage statement, not calibrated under the shipped [dosage], slice 3f's
    # HHV-6 and ROH statements without a slice 3f table (the same reason), and the scores for
    # one sex, which the mini genome's X and Y depths leave undetermined.
    assert result.unassessed["by_gene"][""]["reasons"] == {
        YLEAF_WITHHELD: 1,
        NOT_CALIBRATED: 3,
        prs_source.SEX_UNDETERMINED: ONE_SEX_SCORES,
    }


def test_stage3_tool_failure_unassessed_rest_written(genome: Genome) -> None:
    """SMNCopyNumberCaller failing leaves SMN1 unassessed with the failure, keeps nothing of
    its step, and the repeat loci and the Y haplogroup are graded as ever."""
    genome.stage3.fail.add("smncaller")
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        rows, accounting = _stage3(con, run_id)
        inputs = _inputs_json(con, run_id)
    smn1 = rows["smn:SMN1"]
    assert smn1["kind"] == "unassessed"
    assert smn1["reason"] == "smn failed: exit 1: smncaller crashed"
    assert rows["expansionhunter:HTT"]["kind"] == "non_finding"
    assert rows["yleaf:haplogroup"]["kind"] == "finding"
    assert accounting["smn"] == (1, 0, 0, 0, 1)
    assert "smn" not in inputs["steps"] and {"repeats", "yleaf"} <= set(inputs["steps"])
    genome.stage3.fail.clear()
    _run_genome(genome)
    assert genome.stage3.runs["smncaller"] == 2


def test_shared_depth_fault_unassessed_everywhere(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """One fault in the Parascopy depth step 3a and 3d share leaves both parts unassessed
    naming it, whichever reached it first, and never aborts the run."""

    def missing(*_a: Any, **_k: Any) -> None:
        raise tools.ToolMissing("samtools")

    monkeypatch.setattr(pipeline, "parascopy_depth_step", missing)
    run_id = _run_genome(genome)
    statements, _, _ = _slice3d(genome, run_id)
    with connect(genome.store) as con:
        rows, _ = _stage3(con, run_id)
    smn, strc = rows["smn:SMN1"], statements["paralogs:STRC"]
    assert smn["kind"] == strc["kind"] == "unassessed"
    assert smn["reason"].startswith("smn failed: samtools is not on PATH")
    assert strc["reason"].startswith("parascopy_depth failed: samtools is not on PATH")


# --- stage 3b: deletions --------------------------------------------------------------------

DELETION_TOOLS = {"delly", "dysgu", "truvari"}
SLICE3D_TOOLS = {"cnv", "insertions", "paralogs", "lpa"}
LOOSEST_FILTERS = Filters(min_reliability=Level.LOW, min_validity=Validity.CONFLICTING)
# Every slice-3d step a calibrated run makes.
SLICE3D_STEPS = (
    *("parascopy_depth", "dysgu_ins_dup", "dellycnv", "cnvpytor", "insurveyor"),
    *("scramble", "insertions_union", "parascopy_loci", "gauchian", "kilda"),
    "aldy_cyp2a6",
)
# Hand-added exons in the middle of two fixture deletions no other union call overlaps
# (tests/fixtures/hg002/hg002.callers.*): Dysgu's 2,030 bp het one at chr20:2014856 that
# DELLY confirms (depth ratio 0.47), and Dysgu's 174 bp het one at chr20:17481850 alone.
EXONS = {
    "BRCA1": [Exon("BRCA1", "ENST00000357654.9", 7, "chr20", 2015800, 2015900)],
    "CFTR": [Exon("CFTR", "ENST00000003084.11", 3, "chr20", 17481900, 17481950)],
}
FIXTURE_UNION = 57 + 43 + 30  # tp-base, fn and fp of hg002.callers.*
FIXTURE_SHORT = 3  # under 50 bp: Dysgu's 49 bp records (SVLEN 50) in tp-base and fn


def _deletion_rows(
    g: Genome, run_id: str
) -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, Any]], dict[str, Any]]:
    """The run's deletion statements by id, its deletion call rows by vid, and its inputs."""
    with connect(g.store) as con:
        cursor = con.execute(
            "SELECT * FROM statement WHERE run_id = ? AND source = 'deletions'",
            [run_id],
        )
        names = [d[0] for d in cursor.description]
        statements = {
            row[1]: dict(zip(names, row, strict=True)) for row in cursor.fetchall()
        }
        cursor = con.execute(
            "SELECT * FROM call WHERE run_id = ? AND vid LIKE '%:<DEL>'", [run_id]
        )
        names = [d[0] for d in cursor.description]
        calls = {
            row[names.index("vid")]: dict(zip(names, row, strict=True))
            for row in cursor.fetchall()
        }
        inputs = _inputs_json(con, run_id)
    return statements, calls, inputs


def _assert_deletions_unassessed(genome: Genome, run_id: str, reason: str) -> None:
    """One `deletions:screen` statement, unassessed with `reason`; no union matched; the
    accounting balanced; the run's `tools` without the three deletion tools."""
    statements, calls, inputs = _deletion_rows(genome, run_id)
    assert list(statements) == ["deletions:screen"]
    screen = statements["deletions:screen"]
    assert (screen["kind"], screen["reason"], screen["gene"]) == (
        "unassessed",
        reason,
        None,
    )
    assert calls == {}
    assert "truvari" not in genome.deletions.runs
    assert "deletions_union" not in inputs["steps"]
    accounting = _accounting(genome, run_id, "deletions")
    assert (accounting.input_rows, accounting.unassessed, accounting.findings) == (
        1,
        1,
        0,
    )
    assert not DELETION_TOOLS & set(_tools(genome, run_id))
    assert inputs["deletions"]["reason"] == reason


def test_uncalibrated_deletions_unassessed(genome: Genome) -> None:
    shutil.rmtree(deletions_dir(genome.lab.paths.lab))
    run_id = _run_genome(genome)
    _assert_deletions_unassessed(genome, run_id, NOT_CALIBRATED)
    assert NOT_CALIBRATED.endswith("run `genokeeper calibrate`")
    assert genome.deletions.runs == {}
    assert _deletion_rows(genome, run_id)[2]["deletions"]["table"] is None


def test_stale_deletion_table_unassessed(genome: Genome) -> None:
    write_deletions(genome.lab, dysgu="genomelab/dysgu:1.9.0-other")
    run_id = _run_genome(genome)
    reason = "stale: dysgu changed; run `genokeeper calibrate`"
    _assert_deletions_unassessed(genome, run_id, reason)
    assert genome.deletions.runs == {}


def test_sv_files_missing_unassessed(genome: Genome) -> None:
    shutil.rmtree(genome.lab.paths.lab / "sv")
    run_id = _run_genome(genome)
    _assert_deletions_unassessed(
        genome, run_id, "gnomAD-SV missing: run scripts/bootstrap.sh --with-sv"
    )
    assert genome.deletions.runs == {}


def test_screen_runs_without_hg002_truth(genome: Genome) -> None:
    """Calibrated, then HG002's v5.0q SV truth removed: the run still screens."""
    shutil.rmtree(truth_files(genome.lab.paths.lab)[0].parent, ignore_errors=True)
    screen = _deletion_rows(genome, _run_genome(genome))[0]["deletions:screen"]
    assert screen["kind"] == "non_finding"
    assert screen["reason"].startswith(f"screened: {FIXTURE_UNION} deletions called")


def test_female_run_shards_no_chry(genome: Genome) -> None:
    """A female run gives the callers no chrY shard, and the screen still runs."""
    run_id = _run_genome(genome, sex="female")
    assert genome.deletions.shards == {
        "delly": {"chr1", "chrX"},
        "dysgu": {"chr1", "chrX"},
    }
    screen = _deletion_rows(genome, run_id)[0]["deletions:screen"]
    assert screen["kind"] == "non_finding"


def test_caller_failure_unassessed(genome: Genome) -> None:
    """DELLY failing leaves the screen unassessed with its failure: the table was measured
    with both callers' classes, so Dysgu's calls alone are not shown under them."""
    genome.deletions.fail.add("delly")
    run_id = _run_genome(genome)
    _assert_deletions_unassessed(genome, run_id, "delly failed: exit 1: delly crashed")
    steps = _deletion_rows(genome, run_id)[2]["steps"]
    assert "dysgu" in steps and "delly" not in steps


def test_calibrated_deletions_statements(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With a current table, the sv files and two hand-added exons, the callers run on the
    run's CRAM: the both-callers deletion over BRCA1's exon and the Dysgu-only one over
    CFTR's are findings at validity limited, each call row with its class's chance of being
    false from the table and its warnings, hidden by `query`'s defaults; the rest dropped
    by reason; the screen's own statement a non-finding; the accounting balanced."""
    monkeypatch.setattr(pipeline, "load_exons", lambda: EXONS)
    # The run hands the table's own cautions (BR-002) to each call's warnings.
    monkeypatch.setattr(
        DeletionTable, "cautions", lambda _, d, c: [f"caution {c.band}"]
    )
    run_id = _run_genome(genome)
    statements, calls, inputs = _deletion_rows(genome, run_id)
    brca1 = statements["deletions:BRCA1:chr20:2014856-2016886"]
    cftr = statements["deletions:CFTR:chr20:17481850-17482024"]
    assert set(statements) == {
        "deletions:screen",
        *(s["statement_id"] for s in (brca1, cftr)),
    }
    for statement, topic in ((brca1, "risks"), (cftr, "carrier")):
        assert (statement["kind"], statement["validity"], statement["topic"]) == (
            "finding",
            "limited",
            topic,
        )
        assert statement["actionable"] is False
    both = json.loads(brca1["claim"])["class"]
    alone = json.loads(cftr["claim"])["class"]
    assert both == {
        "band": "long",
        "evidence": "both+depth",
        "repeat": False,
        "masked": False,
    }
    assert alone == {
        "band": "short",
        "evidence": "dysgu",
        "repeat": False,
        "masked": False,
    }
    for statement, cls in ((brca1, both), (cftr, alone)):
        call_class = CallClass(**cls)
        call = calls[statement["vid"]]
        rate = genome.deletion_table.p_wrong(call_class)
        assert rate is not None
        assert (
            call["p_wrong"],
            call["p_wrong_lo"],
            call["p_wrong_hi"],
        ) == pytest.approx(rate)
        assert call["warnings"] == [
            *warnings(call_class),
            f"caution {call_class.band}",
            CONSEQUENCE_WARNING,
        ]
        assert call["level"] == "low"
    assert set(calls) == {brca1["vid"], cftr["vid"]}
    screen = statements["deletions:screen"]
    assert (screen["kind"], screen["validity"], screen["reason"]) == (
        "non_finding",
        "limited",
        (
            f"screened: {FIXTURE_UNION} deletions called, 2 shown; a miss is possible:"
            " on HG002's libraries the screen found 9 of 10 (pcr), 9 of 10 (pcrfree)"
            " rare long and 9 of 10 (pcr), 9 of 10 (pcrfree) rare short truth deletions"
        ),
    )
    assert genome.deletion_table.recall() == {
        band: {"pcr": (9, 10), "pcrfree": (9, 10)} for band in ("long", "short")
    }
    accounting = _accounting(genome, run_id, "deletions")
    assert accounting.dropped == {
        SHORT: FIXTURE_SHORT,
        NO_EXON: FIXTURE_UNION - FIXTURE_SHORT - 2,
        COMMON: 0,
        SAME_POSITION: 0,
    }
    assert (accounting.findings, accounting.non_findings, accounting.unassessed) == (
        2,
        1,
        0,
    )
    assert accounting.input_rows == 3 + FIXTURE_UNION - 2
    with connect(genome.store) as con:
        default = query(con, run_id, Filters())
        loosest = query(
            con,
            run_id,
            Filters(min_reliability=Level.LOW, min_validity=Validity.LIMITED),
        )
    sources = [{s["source"] for s in f["sources"]} for f in default.findings]
    assert not any("deletions" in found for found in sources)
    listed = [
        f
        for f in loosest.findings
        if any(s["source"] == "deletions" for s in f["sources"])
    ]
    assert len(listed) == 2
    tools_json = _tools(genome, run_id)
    assert {tools_json[name] for name in DELETION_TOOLS} == {"2.7.0", "1.10.0", "5.5.0"}
    assert inputs["deletions"] == {
        "table": genome.deletion_table.versions,
        "reason": None,
    }


# --- slice 3d: copy number, insertions, paralog loci ----------------------------------------

# Hand-added exons, on chr20 where no fixture event lies unless said: CFTR's under Dysgu's and
# INSurVeyor's 228 bp insertion at chr20:3053197 (tests/fixtures/hg002/hg002.ins.tp-base),
# under a depth-only loss and under a Scramble-only mobile element; DPYD's under a depth loss.
EXONS_3D = {
    **EXONS,
    "CFTR": [
        *EXONS["CFTR"],
        Exon("CFTR", "ENST00000003084.11", 12, "chr20", 3053150, 3053250),
        Exon("CFTR", "ENST00000003084.11", 14, "chr20", 55001000, 55001200),
        Exon("CFTR", "ENST00000003084.11", 16, "chr20", 57000000, 57000300),
    ],
    "DPYD": [Exon("DPYD", "ENST00000370192.8", 5, "chr20", 56001000, 56001200)],
}
SLICE3D_IMAGES = ("cnvpytor", "insurveyor", "scramble", "gauchian", "kilda")
SLICE3D_KEYS = {"delly cnv", *SLICE3D_IMAGES, *(f"{n}_image" for n in SLICE3D_IMAGES)}
# Every slice-3d container a calibrated run starts but the depth step 3a shares.
SLICE3D_CONTAINERS = {
    *("delly cnv", "cnvpytor", "insurveyor", "scramble", "truvari"),
    *("parascopy cn", "gauchian", "kilda", "aldy"),
}


def _cnv_record(chrom: str, start: int, end: int, cn: int, vid: str) -> str:
    """A `delly cnv` PASS record over 0-based `[start, end)` at copy number `cn`."""
    return (
        f"{chrom}\t{start + 1}\t{vid}\tN\t<CNV>\t60\tPASS"
        f"\tIMPRECISE;SVTYPE=CNV;END={end}\tGT:CN:FT\t./.:{cn}:PASS"
    )


def _mei(chrom: str, at: int) -> str:
    """A row of Scramble's MEI table: an Alu at 0-based `at`."""
    return f"{chrom}:{at}\talu\tPlus\t7\t130.0\t100\t100\tGCC\tleft\t2\t64" + (
        "\tNone Found" * 4 + "\tNA"
    )


def _slice3d(
    g: Genome, run_id: str
) -> tuple[dict[str, dict[str, Any]], dict[str, SimpleNamespace], dict[str, Any]]:
    """The run's slice-3d statements by id, each tool's accounting, and the run's inputs."""
    statements = {
        i: s for i, s in _statements(g, run_id).items() if s["source"] in SLICE3D_TOOLS
    }
    accounting = {tool: _accounting(g, run_id, tool) for tool in SLICE3D_TOOLS}
    for tool, a in accounting.items():
        counted = a.findings + a.watch + a.non_findings + a.unassessed
        assert a.input_rows == counted + sum(a.dropped.values()), tool
    with connect(g.store) as con:
        inputs = _inputs_json(con, run_id)
    return statements, accounting, inputs


def _assert_part_unassessed(
    statements: Mapping[str, Mapping[str, Any]], part: str, reason: str
) -> None:
    """Slice 3d's `part` (cnv, insertions, paralogs with lpa) unassessed with `reason`."""
    ids = {
        "cnv": ["cnv:screen"],
        "insertions": ["insertions:screen"],
        "paralogs": [*(f"paralogs:{n}" for n in LOCI), "lpa:LPA"],
    }[part]
    for i in ids:
        # RHD's reason carries its note whatever it says (`sources.paralogs.RHD_NOTE`).
        assert statements[i]["kind"] == "unassessed"
        assert statements[i]["reason"].startswith(reason), i
    others = [s for s in statements.values() if s["source"] == ids[0].split(":")[0]]
    if part != "paralogs":
        assert [s["statement_id"] for s in others] == ids


def test_uncalibrated_slice3d_unassessed(genome: Genome) -> None:
    """With no slice-3d table no slice-3d step runs: the depth and insertion screens, every
    paralog locus and Lp(a) are unassessed with the calibrate command, each tool's
    accounting balances, and the run records none of 3d's tools."""
    for name in ("cnv", "insertions", "paralogs"):
        shutil.rmtree(tables.folder(genome.lab.paths.lab, name))
    run_id = _run_genome(genome)
    statements, accounting, inputs = _slice3d(genome, run_id)
    for part in ("cnv", "insertions", "paralogs"):
        _assert_part_unassessed(statements, part, NOT_CALIBRATED)
    not_covered = {f"paralogs:{gene}" for gene in PARALOG_NOT_COVERED}
    assert {i for i, s in statements.items() if s["kind"] != "unassessed"} == set()
    assert set(statements) == {
        "cnv:screen",
        "insertions:screen",
        "lpa:LPA",
        *(f"paralogs:{n}" for n in LOCI),
        *not_covered,
    }
    assert accounting["cnv"].input_rows == accounting["insertions"].input_rows == 1
    # Only the Parascopy depth SMN1 reads: 3a's, under its own table.
    assert genome.slice3d.runs == {"parascopy depth": 1}
    assert not set(SLICE3D_STEPS) - {"parascopy_depth"} & set(inputs["steps"])
    assert not SLICE3D_KEYS & set(_tools(genome, run_id))
    assert inputs["slice3d"]["cnv"] == {
        "table": None,
        "reason": NOT_CALIBRATED,
        "ran": False,
    }


def test_deletion_screen_independent_of_cnv(genome: Genome) -> None:
    """3b's deletions never wait on the `cnv` table (C6): without it they are graded as
    ever; with it and `delly cnv` failing, the depth screen names the failure and 3b's
    deletions are graded as ever."""
    shutil.rmtree(tables.folder(genome.lab.paths.lab, "cnv"))
    run_id = _run_genome(genome)
    statements, _, _ = _slice3d(genome, run_id)
    _assert_part_unassessed(statements, "cnv", NOT_CALIBRATED)
    screen = _deletion_rows(genome, run_id)[0]["deletions:screen"]
    assert screen["kind"] == "non_finding"
    assert "delly cnv" not in genome.slice3d.runs
    write_cnv(genome.lab)
    genome.slice3d.fail.add("delly cnv")
    run_id = _run_genome(genome)
    statements, _, inputs = _slice3d(genome, run_id)
    reason = statements["cnv:screen"]["reason"]
    assert reason == "dellycnv failed: exit 1: delly crashed"
    _assert_part_unassessed(statements, "cnv", reason)
    screen = _deletion_rows(genome, run_id)[0]["deletions:screen"]
    assert screen["kind"] == "non_finding"
    assert "dellycnv" not in inputs["steps"] and "deletions_union" in inputs["steps"]


def test_joined_depth_support(genome: Genome, monkeypatch: pytest.MonkeyPatch) -> None:
    """A depth loss over a shown 3b deletion (HG002's own `delly cnv` call at chr20:2014856,
    CN 1) is no statement of its own: 3b's deletion says read depth also supports it, its
    class and chance of being false unchanged."""
    monkeypatch.setattr(pipeline, "load_exons", lambda: EXONS)
    run_id = _run_genome(genome)
    deletions, calls, _ = _deletion_rows(genome, run_id)
    brca1 = deletions["deletions:BRCA1:chr20:2014856-2016886"]
    assert "; read depth also supports it (DELLY cnv); " in brca1["reason"]
    cls = json.loads(brca1["claim"])["class"]
    assert cls["evidence"] == "both+depth"
    rate = genome.deletion_table.p_wrong(CallClass(**cls))
    assert rate is not None
    call = calls[brca1["vid"]]
    assert (call["p_wrong"], call["p_wrong_lo"], call["p_wrong_hi"]) == (
        pytest.approx(rate)
    )
    statements, accounting, _ = _slice3d(genome, run_id)
    assert not any("2014856" in i for i in statements)
    assert accounting["cnv"].dropped["a 3b deletion"] == 1


STRC_LOST = "parascopy_loci failed: Parascopy did not finish STRC"


def _lose_strc(genome: Genome) -> None:
    genome.slice3d.lost, genome.slice3d.rowless = {"STRC"}, ("chr15\t",)


def _kept_without_strc(genome: Genome) -> None:
    """Make the kept paralog result one from before the step read Parascopy's list."""
    kept = genome.lab.paths.reports / "work" / "parascopy_loci"
    (cn,) = kept.glob("*/cn")
    listed, bed = cn / "model" / "list.txt", cn / "res.paralog.bed.gz"
    listed.write_text(listed.read_text().replace("STRC.gz\n", ""))
    rows = gzip.decompress(bed.read_bytes()).decode().splitlines(keepends=True)
    cut = "".join(row for row in rows if not row.startswith("chr15\t"))
    bed.write_bytes(gzip.compress(cut.encode()))


def test_a_region_parascopy_did_not_finish_fails_its_step(genome: Genome) -> None:
    """Parascopy leaves out a region that failed and exits 0: the step fails, names the
    locus and is not kept, so the next run calls it again."""
    _lose_strc(genome)
    statements, _, inputs = _slice3d(genome, _run_genome(genome))
    strc = statements["paralogs:STRC"]
    assert (strc["kind"], strc["reason"]) == ("unassessed", STRC_LOST)
    assert "parascopy_loci" not in inputs["steps"]
    genome.slice3d.lost, genome.slice3d.rowless = set(), ()
    statements, _, _ = _slice3d(genome, _run_genome(genome))
    assert statements["paralogs:STRC"]["kind"] != "unassessed"
    assert genome.slice3d.runs["parascopy cn"] == 2


def test_a_finished_region_without_a_row_is_kept(genome: Genome) -> None:
    """Parascopy writes no row for a copy whose own number it cannot tell, as over HG002's
    chr5:70900613-70925378 (its samples table: `?,?`), or for AMY1 with 12 copies: that
    locus alone is unassessed, and the result is kept and used again."""
    genome.slice3d.rowless = ("chr1\t103745406\t",)
    for reused in (False, True):
        statements, _, inputs = _slice3d(genome, _run_genome(genome))
        assert "(no row over AMY1)" in str(statements["paralogs:AMY1"]["reason"])
        assert statements["paralogs:STRC"]["kind"] != "unassessed"
        assert inputs["steps"]["parascopy_loci"]["reused"] is reused
    assert genome.slice3d.runs["parascopy cn"] == 1


@pytest.mark.parametrize("again", ["finishes", "fails"])
def test_a_kept_result_without_a_region_is_called_again(
    genome: Genome, again: str
) -> None:
    whole, _, _ = _slice3d(genome, _run_genome(genome))
    _kept_without_strc(genome)
    if again == "fails":
        _lose_strc(genome)
    statements, _, inputs = _slice3d(genome, _run_genome(genome))
    assert genome.slice3d.runs["parascopy cn"] == 2
    strc = statements["paralogs:STRC"]
    if again == "fails":
        assert str(strc["reason"]).startswith(f"{STRC_LOST}; the kept result")
        assert "parascopy_loci" not in inputs["steps"]
    else:
        assert strc["claim"] == whole["paralogs:STRC"]["claim"]
        assert not inputs["steps"]["parascopy_loci"]["reused"]


def test_a_kept_result_without_parascopys_list_is_called_again(genome: Genome) -> None:
    """Without the list nothing says its regions were finished."""
    _run_genome(genome)
    kept = genome.lab.paths.reports / "work" / "parascopy_loci"
    (listed,) = kept.glob("*/cn/model/list.txt")
    listed.unlink()
    statements, _, _ = _slice3d(genome, _run_genome(genome))
    assert statements["paralogs:STRC"]["kind"] != "unassessed"
    assert genome.slice3d.runs["parascopy cn"] == 2


def test_an_unreadable_parascopy_table_fails_its_step_and_is_not_kept(
    genome: Genome,
) -> None:
    genome.slice3d.torn = True
    statements, _, inputs = _slice3d(genome, _run_genome(genome))
    reason = str(statements["paralogs:STRC"]["reason"])
    assert reason.startswith("parascopy_loci failed: ")
    assert "parascopy_loci" not in inputs["steps"]
    genome.slice3d.torn = False
    statements, _, _ = _slice3d(genome, _run_genome(genome))
    assert statements["paralogs:STRC"]["kind"] != "unassessed"


def test_a_yleaf_result_kept_before_its_check_is_not_used(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Step version 1 kept what Yleaf left of a sample it did not finish (BR-109)."""
    with monkeypatch.context() as before:
        before.setattr(pipeline, "YLEAF_STEP_VERSION", "1")
        _run_genome(genome)
    _run_genome(genome)
    assert genome.stage3.runs["yleaf"] == 2


def test_an_empty_scramble_table_fails_its_step(genome: Genome) -> None:
    """Scramble writes a header when it found nothing: an empty table is no result."""
    genome.slice3d.no_meis_table = True
    statements, _, inputs = _slice3d(genome, _run_genome(genome))
    screen = statements["insertions:screen"]
    assert screen["kind"] == "unassessed"
    assert "no header" in str(screen["reason"])
    assert "scramble" not in inputs["steps"]


def test_a_neanderthal_share_kept_before_its_check_is_not_used(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Step version 1 kept a share hmmix took from a `bcftools` cut short (BR-116)."""
    write_slice3f(genome.lab)
    with monkeypatch.context() as before:
        before.setattr(pipeline, "ARCHAIC_STEP_VERSION", "1")
        _run_genome(genome)
    _run_genome(genome)
    assert genome.typing.runs["hmmix"] == 2


@pytest.mark.parametrize(
    ("kept", "tool", "statement"),
    [
        ("scramble/*/meis.txt", "scramble", "insertions:screen"),
        ("cnvpytor/*/calls.tsv", "cnvpytor", "cnv:screen"),
        ("dellycnv/*/dellycnv.vcf.gz", "delly cnv", "cnv:screen"),
        ("parascopy_loci/*/cn/res.paralog.bed.gz", "parascopy cn", "paralogs:STRC"),
        ("gauchian/*/gauchian.tsv", "gauchian", "paralogs:GBA1"),
        ("kilda/*/kilda-output/kilda_kiv2.CNs", "kilda", "lpa:LPA"),
        ("smn/*/smn.json", "smncaller", "smn:SMN1"),
        ("yleaf/*/yleaf/hg_prediction.hg", "yleaf", "yleaf:haplogroup"),
    ],
)
def test_a_kept_result_its_reader_refuses_is_called_again(
    genome: Genome, kept: str, tool: str, statement: str
) -> None:
    """Called again once, and the run ends as with a good one."""
    whole = _statements(genome, _run_genome(genome))[statement]
    (path,) = (genome.lab.paths.reports / "work").glob(kept)
    damaged = path.read_bytes()[:60] if path.suffix == ".gz" else b"\xff\xfe"
    path.write_bytes(damaged)
    again = _statements(genome, _run_genome(genome))[statement]
    assert (again["kind"], again["claim"]) == (whole["kind"], whole["claim"])
    assert {**genome.stage3.runs, **genome.slice3d.runs}[tool] == 2
    assert path.read_bytes() != damaged


@pytest.mark.parametrize(
    ("kept", "harm", "tool"),
    [
        (
            "yleaf/*/yleaf/hg_prediction.hg",
            lambda path: path.write_bytes(path.read_bytes()[:95]),
            "yleaf",
        ),
        ("gauchian/*/gauchian.json", Path.unlink, "gauchian"),
        (
            "cnvpytor/*/calls.tsv",
            lambda path: path.write_text("other\tchr1:1-9\t9\t1\t0\n"),
            "cnvpytor",
        ),
    ],
    ids=["cut inside a row", "FileNotFoundError", "KeyError"],
)
def test_each_kind_of_refusal_is_called_again(
    genome: Genome, kept: str, harm: Callable[[Path], object], tool: str
) -> None:
    _run_genome(genome)
    (path,) = (genome.lab.paths.reports / "work").glob(kept)
    harm(path)
    _run_genome(genome)
    assert {**genome.stage3.runs, **genome.slice3d.runs}[tool] == 2


@pytest.mark.parametrize("how", ["the tool fails", "the new one is refused"])
def test_a_refused_kept_result_stays_until_a_good_one_replaces_it(
    genome: Genome, capsys: pytest.CaptureFixture[str], how: str
) -> None:
    """The reader may be at fault: the old folder is not lost, and is named."""
    _run_genome(genome)
    (path,) = (genome.lab.paths.reports / "work" / "scramble").glob("*/meis.txt")
    path.write_bytes(b"\xff\xfe")
    genome.slice3d.fail = {"scramble"} if how == "the tool fails" else set()
    genome.slice3d.no_meis_table = how == "the new one is refused"
    screen = _slice3d(genome, _run_genome(genome))[0]["insertions:screen"]
    assert screen["kind"] == "unassessed"
    assert str(path.parent) in str(screen["reason"])
    assert str(path.parent) in capsys.readouterr().err
    assert path.read_bytes() == b"\xff\xfe"


def test_a_kept_result_that_cannot_be_removed_is_not_said_to_stay(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Part of it may be gone."""
    _run_genome(genome)
    (path,) = (genome.lab.paths.reports / "work" / "scramble").glob("*/meis.txt")
    path.write_bytes(b"\xff\xfe")
    remove = shutil.rmtree

    def rmtree(folder: Path, *args: Any, **options: Any) -> None:
        if Path(folder) == path.parent:
            raise OSError("cannot remove it")
        remove(folder, *args, **options)

    monkeypatch.setattr(pipeline.shutil, "rmtree", rmtree)
    screen = _slice3d(genome, _run_genome(genome))[0]["insertions:screen"]
    assert str(screen["reason"]).endswith("cannot remove it")


@pytest.mark.parametrize("error", [IndexError, PermissionError])
def test_an_error_that_is_no_refusal_replaces_nothing(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, error: type[Exception]
) -> None:
    """A fault in the reader, or a disk that does not answer, is not the result's."""
    _run_genome(genome)
    (path,) = (genome.lab.paths.reports / "work" / "scramble").glob("*/meis.txt")
    kept = path.stat().st_ino

    def broken(_: Path) -> None:
        raise error("broken")

    monkeypatch.setattr(pipeline, "read_scramble", broken)
    if error is IndexError:
        with pytest.raises(IndexError):
            _run_genome(genome)
    else:
        screen = _slice3d(genome, _run_genome(genome))[0]["insertions:screen"]
        assert screen["kind"] == "unassessed"
    assert (path.stat().st_ino, genome.slice3d.runs["scramble"]) == (kept, 1)


def test_parascopy_depth_once(genome: Genome) -> None:
    """SMN1 and the paralog loci read one Parascopy depth of the CRAM: one container."""
    run_id = _run_genome(genome)
    assert genome.slice3d.runs["parascopy depth"] == 1
    assert genome.stage3.runs["parascopy"] == 1  # SMN1's cn-using
    assert genome.slice3d.runs["parascopy cn"] == 1  # the six paralog models
    statements, _, inputs = _slice3d(genome, run_id)
    assert statements["paralogs:STRC"]["kind"] == "non_finding"
    assert _statements(genome, run_id)["smn:SMN1"]["kind"] == "non_finding"
    assert not inputs["steps"]["parascopy_depth"]["reused"]


def test_dysgu_raw_missing_fails_insertions(genome: Genome) -> None:
    """3b's Dysgu step folder without its raw calls: the depth and insertion screens, which
    both read them, are unassessed naming it; the paralog loci graded as calibrated."""
    first = _run_genome(genome)
    with connect(genome.store) as con:
        steps = _inputs_json(con, first)["steps"]
    (Path(steps["dysgu"]["path"]).parent / "dysgu.vcf.gz").unlink()
    shutil.rmtree(Path(steps["dysgu_ins_dup"]["path"]).parent)
    run_id = _run_genome(genome)
    statements, _, _ = _slice3d(genome, run_id)
    reason = statements["cnv:screen"]["reason"]
    assert reason.startswith("dysgu_ins_dup failed: ")
    assert reason.endswith(
        "Dysgu's raw calls are gone: delete what is inside its step's folder and rerun"
    )
    _assert_part_unassessed(statements, "cnv", reason)
    _assert_part_unassessed(statements, "insertions", reason)
    assert statements["paralogs:STRC"]["kind"] == "non_finding"
    assert statements["lpa:LPA"]["kind"] == "finding"


def test_stale_cnv_table_only_cnv_unassessed(genome: Genome) -> None:
    """A `cnv` table measured with another DELLY image leaves the depth screen unassessed
    naming the key; insertions, the paralog loci and 3b's deletions as calibrated."""
    write_cnv(genome.lab, delly="genomelab/delly:2.7.0-other")
    run_id = _run_genome(genome)
    statements, _, inputs = _slice3d(genome, run_id)
    reason = "stale: delly changed; run `genokeeper calibrate`"
    _assert_part_unassessed(statements, "cnv", reason)
    assert statements["insertions:screen"]["kind"] == "non_finding"
    assert statements["paralogs:STRC"]["kind"] == "non_finding"
    assert _deletion_rows(genome, run_id)[0]["deletions:screen"]["kind"] == (
        "non_finding"
    )
    assert "delly cnv" not in genome.slice3d.runs
    assert inputs["slice3d"]["cnv"]["reason"] == reason
    assert inputs["slice3d"]["insertions"]["ran"]


def test_calibrated_slice3d_statements(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """With current tables and hand-added exons: a depth-only loss, an insertion labelled
    by a Scramble Alu and a Scramble-only Alu are findings; a depth loss over 3b's BRCA1
    deletion only adds its depth note; GJB6-D13S1830 is a finding on GJB2; a DPYD loss is a
    drugs finding; STRC two copies a non-finding; the genes not covered unassessed. Each
    finding is hidden by `query`'s defaults and listed at the loosest filters, and the run
    records 3d's tools."""
    monkeypatch.setattr(pipeline, "load_exons", lambda: EXONS_3D)

    # The run hands each table's own cautions to its calls: the cnv table's to depth
    # events, the insertion table's to insertions.
    def by_table(table: ClassTable, d: Deletion, c: CallClass) -> list[str]:
        features = dict(table.features)
        kind = (
            "insertions"
            if features == INSERTION_FEATURES
            else "cnv"
            if features == CNV_FEATURES
            else "deletions"
        )
        return [f"caution {kind} {c.band}"]

    monkeypatch.setattr(ClassTable, "cautions", by_table)
    genome.slice3d.dellycnv += [
        _cnv_record("chr20", 55000000, 55003000, 1, "CNV_CFTR"),
        _cnv_record("chr20", 56000000, 56003000, 1, "CNV_DPYD"),
        _cnv_record("chr13", 20223037, 20531806, 1, "CNV_GJB6"),
    ]
    genome.slice3d.meis += [_mei("chr20", 3053300), _mei("chr20", 57000100)]
    run_id = _run_genome(genome)
    statements, accounting, _ = _slice3d(genome, run_id)
    depth = statements["cnv:CFTR:chr20:55000000-55003000"]
    dpyd = statements["cnv:DPYD:chr20:56000000-56003000"]
    labelled = statements["insertions:CFTR:chr20:3053197-3053198"]
    alone = statements["insertions:CFTR:chr20:57000100-57000101"]
    named = statements["cnv:named:GJB6-D13S1830"]
    findings = [depth, dpyd, labelled, alone, named]
    for s in findings:
        assert (s["kind"], s["validity"], s["actionable"]) == (
            "finding",
            "limited",
            False,
        )
    assert (depth["topic"], dpyd["topic"], named["topic"]) == (
        "carrier",
        "drugs",
        "carrier",
    )
    assert DPYD_NOTE in dpyd["reason"]
    assert named["gene"] == "GJB2"
    assert labelled["reason"].startswith("possible Alu insertion")
    with connect(genome.store) as con:
        for statement, kind in (
            (depth, "cnv"),
            (labelled, "insertions"),
            (named, "cnv"),
        ):
            row = con.execute(
                "SELECT warnings FROM call WHERE run_id = ? AND vid = ?",
                [run_id, statement["vid"]],
            ).fetchone()
            assert row is not None
            (warned,) = row
            band = json.loads(statement["claim"])["class"]["band"]
            assert f"caution {kind} {band}" in warned
    assert json.loads(alone["claim"])["class"]["band"] == "mei"
    assert not any("2014856" in i for i in statements)
    brca1 = _deletion_rows(genome, run_id)[0]["deletions:BRCA1:chr20:2014856-2016886"]
    assert "read depth also supports it" in brca1["reason"]
    assert statements["paralogs:STRC"]["kind"] == "non_finding"
    for gene, (topic, reason) in PARALOG_NOT_COVERED.items():
        s = statements[f"paralogs:{gene}"]
        assert (s["kind"], s["topic"], s["reason"]) == ("unassessed", topic, reason)
    assert not any(s["kind"] == "watch" for s in statements.values())
    assert accounting["cnv"].findings == 3
    with connect(genome.store) as con:
        default = query(con, run_id, Filters())
        loosest = query(
            con,
            run_id,
            Filters(min_reliability=Level.LOW, min_validity=Validity.LIMITED),
        )
    ids = {s["statement_id"] for s in findings}
    assert not ids & {f["id"] for f in default.findings}
    assert ids <= {f["id"] for f in loosest.findings}
    # An information copy number is no pharmacogene: no drug, no recommendation.
    (cyp2a6,) = [f for f in loosest.findings if f["id"] == "paralogs:CYP2A6"]
    assert "drugs" not in cyp2a6["claim"] and cyp2a6["actionable"] is False
    assert cyp2a6["gene_call"]["diplotype"] == "CYP2A6 2"
    tools_json = _tools(genome, run_id)
    assert SLICE3D_KEYS <= set(tools_json)
    assert tools_json["delly cnv"] == "2.7.0"


def test_cnvpytor_dropped_not_run(genome: Genome) -> None:
    """A `cnv` table that dropped CNVpytor: no CNVpytor container, every depth call DELLY's
    alone, no large event, and the `cnv:screen` claim says why."""
    write_cnv(genome.lab, cnvpytor="dropped")
    chrom, start, _ = LARGE_REGION
    genome.slice3d.dellycnv.append(_cnv_record(chrom, start, start + 600_000, 1, "BIG"))
    genome.slice3d.cnvpytor.append(
        f"deletion\t{chrom}:{start + 1}-{start + 600_000}\t600000\t0.5\t0.0"
    )
    run_id = _run_genome(genome)
    assert "cnvpytor" not in genome.slice3d.runs
    statements, accounting, inputs = _slice3d(genome, run_id)
    claim = json.loads(statements["cnv:screen"]["claim"])
    assert claim["notes"] == [pipeline.CNVPYTOR_DROPPED]
    assert not any(i.startswith("cnv:large:") for i in statements)
    assert accounting["cnv"].dropped[LARGE_FILTERED] >= 1
    assert "cnvpytor" not in inputs["steps"] and "cnvpytor" not in _tools(
        genome, run_id
    )
    with connect(genome.store) as con:
        callers = [
            json.loads(row[0])
            for row in con.execute(
                "SELECT claim->'callers' FROM statement WHERE run_id = ?"
                " AND source = 'cnv' AND statement_id <> 'cnv:screen'",
                [run_id],
            ).fetchall()
        ]
    assert all(set(c) == {"dellycnv"} for c in callers)


def test_large_event_not_calibrated(
    genome: Genome, capsys: pytest.CaptureFixture[str]
) -> None:
    """A 600 kb loss both depth callers make over a ClinGen region is shown, not
    calibrated: its call's chance of being false not measured, its level low."""
    chrom, start, _ = LARGE_REGION
    end = start + 600_000
    genome.slice3d.dellycnv.append(_cnv_record(chrom, start, end, 1, "BIG"))
    genome.slice3d.cnvpytor.append(
        f"deletion\t{chrom}:{start + 1}-{end}\t600000\t0.5\t0.0"
    )
    run_id = _run_genome(genome)
    statements, _, _ = _slice3d(genome, run_id)
    large = statements[f"cnv:large:{chrom}:{start}-{end}"]
    assert (large["kind"], large["topic"]) == ("finding", "risks")
    with connect(genome.store) as con:
        row = con.execute(
            "SELECT p_wrong, level FROM call WHERE run_id = ? AND vid = ?",
            [run_id, large["vid"]],
        ).fetchone()
    assert row == (None, "low")
    db = str(genome.store)
    args = [
        "query",
        "--db",
        db,
        "--min-validity",
        "limited",
        "--min-reliability",
        "low",
    ]
    assert cli.main([*args, "--text", "cnv:large", "--json"]) == 0
    (found,) = json.loads(capsys.readouterr().out)["findings"]
    assert found["reliability"]["p_wrong"] is None
    assert cli.main([*args, "--text", "cnv:large"]) == 0
    assert "p_wrong n/a (not measured)" in capsys.readouterr().out


def test_clingen_regions_missing_withholds_large(genome: Genome) -> None:
    """Without ClinGen's region lists the large-event rule is unavailable: a 600 kb loss
    both depth callers make is not shown, the `cnv:screen` claim says why, and the rest of
    the depth screen runs."""
    shutil.rmtree(genome.lab.paths.lab / "clingen-regions")
    chrom, start, _ = LARGE_REGION
    end = start + 600_000
    genome.slice3d.dellycnv.append(_cnv_record(chrom, start, end, 1, "BIG"))
    genome.slice3d.cnvpytor.append(
        f"deletion\t{chrom}:{start + 1}-{end}\t600000\t0.5\t0.0"
    )
    run_id = _run_genome(genome)
    statements, accounting, inputs = _slice3d(genome, run_id)
    screen = statements["cnv:screen"]
    assert screen["kind"] == "non_finding"
    assert json.loads(screen["claim"])["large_withheld"] == dict.fromkeys(
        ("loss_large", "gain_large"), pipeline.REGIONS_MISSING
    )
    assert pipeline.REGIONS_MISSING == (
        "large events not screened: ClinGen region lists missing; run"
        " scripts/bootstrap.sh"
    )
    assert not any(i.startswith("cnv:large:") for i in statements)
    # Over no region and no dosage-sensitive gene, it is no large event: no exon either.
    assert accounting["cnv"].dropped["no listed exon"] >= 1
    assert inputs["slice3d"]["clingen_regions"] == {"reason": pipeline.REGIONS_MISSING}


@pytest.mark.parametrize("tool", ["insurveyor", "scramble"])
def test_insertion_caller_failure_unassessed(genome: Genome, tool: str) -> None:
    """INSurVeyor or Scramble exiting non-zero leaves the insertion screen unassessed with
    its failure; every other part as calibrated."""
    genome.slice3d.fail.add(tool)
    run_id = _run_genome(genome)
    statements, _, inputs = _slice3d(genome, run_id)
    reason = f"{tool} failed: exit 1: {tool} crashed"
    _assert_part_unassessed(statements, "insertions", reason)
    assert statements["cnv:screen"]["kind"] == "non_finding"
    assert statements["paralogs:STRC"]["kind"] == "non_finding"
    assert statements["lpa:LPA"]["kind"] == "finding"
    assert tool not in inputs["steps"] and "insertions_union" not in inputs["steps"]
    assert "insurveyor" not in _tools(genome, run_id)


def test_gba1_contradiction_applied(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A ClinVar statement on a call carrying its allele inside GBA1's exons 9-11 (here moved
    over the mini chr1's first claims) where Gauchian is wild type is unassessed, its call's
    genotype unknown and every statement at its vid with it; a reference call there stays
    as it was; without Gauchian nothing changes. The store stays consistent: the run checks
    its calls and `query` reads why each is unassessed."""
    spans = {**load_spans(), GBA1_HOMOLOGY[0]: ("chr1", 900, 4100)}
    monkeypatch.setattr(pipeline, "load_spans", lambda: spans)
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        het = _row(con, run_id, BRCA1_HET[0])
        ref = _row(con, run_id, REFCALL[0])
        listed = query(con, run_id, LOOSEST_FILTERS, list_unassessed=True).to_json()
        at_vid = con.execute(
            "SELECT DISTINCT kind FROM statement WHERE run_id = ? AND vid = ("
            "SELECT vid FROM statement WHERE run_id = ? AND statement_id = ?)",
            [run_id, run_id, f"clinvar:{BRCA1_HET[0]}"],
        ).fetchall()
    assert (het["kind"], het["reason"], het["dosage"]) == (
        "unassessed",
        GBA1_CONTRADICTED,
        "unknown",
    )
    assert het["warnings"][0] == f"genotype unknown: {GBA1_CONTRADICTED}"
    assert at_vid == [("unassessed",)]
    assert (ref["kind"], ref["dosage"]) == ("non_finding", "0")
    (site,) = [s for s in listed["unassessed_sites"] if s["id"] == "clinvar:8001"]
    assert site["validity"]["reason"] == GBA1_CONTRADICTED
    # Gauchian's call contradicts nothing where the calibration withheld GBA1, nor
    # without the table.
    write_paralogs(genome.lab, withheld={"GBA1": "not covered: GBA1 not wild type"})
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        het = _row(con, run_id, BRCA1_HET[0])
    assert (het["kind"], het["dosage"]) == ("finding", "1")
    shutil.rmtree(tables.folder(genome.lab.paths.lab, "paralogs"))
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        het = _row(con, run_id, BRCA1_HET[0])
    assert (het["kind"], het["dosage"]) == ("finding", "1")


def test_female_no_haploid(genome: Genome) -> None:
    """A female run gives `delly cnv` no `--haploid-chr`, and chrY is on its exclude list."""
    run_id = _run_genome(genome, sex="female")
    assert genome.slice3d.haploid == {None}
    assert "chrY" in genome.slice3d.excluded
    assert not {"chr1", "chrX"} & genome.slice3d.excluded
    statements, _, _ = _slice3d(genome, run_id)
    assert statements["cnv:screen"]["kind"] == "non_finding"


def _gene_calls(con: duckdb.DuckDBPyConnection, run_id: str) -> dict[str, Any]:
    cursor = con.execute(
        "SELECT g.gene, g.diplotype, g.callers, g.agreed, g.level, g.warnings, s.kind,"
        " s.topic, s.validity, s.actionable"
        " FROM gene_call g JOIN statement s ON s.run_id = g.run_id"
        " AND s.statement_id = 'pharmcat:' || g.gene WHERE g.run_id = ?",
        [run_id],
    )
    names = [d[0] for d in cursor.description]
    return {row[0]: dict(zip(names, row, strict=True)) for row in cursor.fetchall()}


def test_run_writes_gene_calls(genome: Genome) -> None:
    """Every run calls the pharmacogenes: PharmCAT on our calls at each of its positions
    (graded: a low or unknown call is a no-call) with the outside callers' calls, and each
    gene result is stored as a gene call with its gene-level statement under drugs.
    PharmGKB's annotations in genes PharmCAT gives no drug are located at their ClinVar
    allele and graded on our call there. PharmCAT's HTML report stays under reports/."""
    run_id = _run_genome(genome)
    # PharmCAT's input: every position, from our calls; the outside calls as assembled.
    assert [line.split("\t")[-1] for line in genome.pgx.vcf] == PGX_GENOTYPES
    assert genome.pgx.outside == OUTSIDE_LINES
    with connect(genome.store) as con:
        calls = _gene_calls(con, run_id)
        accounting = {
            row[0]: row[1:]
            for row in con.execute(
                "SELECT tool, input_rows, findings, watch, non_findings, unassessed,"
                " dropped FROM accounting WHERE run_id = ?",
                [run_id],
            ).fetchall()
        }
        pharmgkb = dict(
            con.execute(
                "SELECT statement_id, kind FROM statement"
                " WHERE run_id = ? AND source = 'pharmgkb'",
                [run_id],
            ).fetchall()
        )
        claims = [
            row[0]
            for row in con.execute(
                "SELECT claim FROM statement WHERE run_id = ? AND topic = 'drugs'",
                [run_id],
            ).fetchall()
        ]
        inputs = _inputs_json(con, run_id)
        tools_row = con.execute(
            "SELECT tools FROM run WHERE run_id = ?", [run_id]
        ).fetchone()
    assert set(calls) == {"CYP2C19", "CYP2D6", "DPYD", "HLA-A", "HLA-B", "F2"}
    # F2: a gene PharmCAT calls with no drug (unannotated), PharmCAT alone.
    assert (calls["F2"]["kind"], calls["F2"]["level"]) == ("finding", "medium")
    cyp2d6_call = calls["CYP2D6"]
    assert (cyp2d6_call["agreed"], cyp2d6_call["level"]) == (True, "high")
    assert set(json.loads(cyp2d6_call["callers"])) == {"BCyrius", "Aldy", "StellarPGx"}
    assert (calls["HLA-B"]["agreed"], calls["HLA-B"]["level"]) == (True, "high")
    assert calls["DPYD"]["level"] == "medium"  # PharmCAT alone, nothing missing
    assert calls["CYP2C19"]["level"] == "low"  # a defining position missing
    assert (calls["HLA-A"]["kind"], calls["HLA-A"]["level"]) == ("unassessed", "low")
    assert {c["topic"] for c in calls.values()} == {"drugs"}
    assert calls["CYP2C19"]["actionable"] is True  # CPIC A: clopidogrel
    # The accounting balances for each pharmacogenomic source.
    pharmcat_counts = accounting["pharmcat"]
    assert pharmcat_counts[:5] == (7, 5, 0, 0, 2)  # HLA-A and the G6PD gap
    pgkb = accounting["pharmgkb"]
    reasons = {k: v for k, v in json.loads(pgkb[5]).items() if v}
    assert pgkb[:5] == (8, 2, 0, 0, 2)
    assert reasons == {
        "level_1a": 1,
        "pharmcat_gene": 1,
        "not_an_rsid": 1,
        "rsid_not_in_clinvar": 1,
    }
    assert pharmgkb == {
        "pharmgkb:701": "finding",
        "pharmgkb:702": "finding",  # the reference homozygote, by the source's text
        "pharmgkb:703": "unassessed",
        # CYP2C19 has PharmCAT's drugs, and fentanyl is none of them (BR-232).
        "pharmgkb:708": "unassessed",
    }
    # No dosing text in any stored drug claim.
    assert claims and not [c for c in claims if pharmcat.DOSING.search(c)]
    # The HTML report stays beside the JSON one, under reports/.
    report = Path(inputs["steps"]["pharmcat"]["path"])
    assert report.with_suffix(".html").is_file()
    assert report.is_relative_to(genome.lab.paths.reports)
    # The run records its slice-1b inputs and versions.
    lab = genome.lab.paths.lab
    pgx_inputs = inputs["pgx"]
    assert pgx_inputs["positions"] == {
        "path": str(positions_path(lab)),
        "sha256": sha256_file(positions_path(lab)),
    }
    assert pgx_inputs["t1k_index"]["path"] == str(t1k_index(lab))
    assert set(pgx_inputs["cpic"]) == set(CPIC_FILES.values())
    assert pgx_inputs["pharmgkb"]["created"] == PHARMGKB_DATE
    assert tools_row is not None
    tools_json = json.loads(tools_row[0])
    assert tools_json["pharmcat"] == PHARMCAT_VERSION
    assert tools_json["pharmgkb_clinical_annotations"] == PHARMGKB_DATE
    assert tools_json["pharmcat_image"] == IMAGES["pharmcat"]


@pytest.mark.parametrize(
    ("caller", "named", "genes"),
    [
        ("bcyrius", "BCyrius", {"CYP2D6"}),
        ("aldy", "Aldy", {"CYP2D6"}),  # and CYP2B6, which the report does not list
        ("t1k", "T1K", {"HLA-A", "HLA-B"}),
    ],
)
def test_a_failing_caller_leaves_its_genes_unassessed(
    genome: Genome, caller: str, named: str, genes: set[str]
) -> None:
    """A caller exiting non-zero on a sample's CRAM, run after run, leaves the genes it serves unassessed gene calls naming the failure; the run stores
    ClinVar's findings and the other genes, and keeps nothing of the failed step, so the
    rerun runs the caller again."""
    genome.pgx.fail[caller] = 1
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        calls = _gene_calls(con, run_id)
        (clinvar,) = con.execute(
            "SELECT count(*) FROM statement WHERE run_id = ? AND source = 'clinvar'",
            [run_id],
        ).fetchone() or (0,)
    for gene in genes:
        assert (calls[gene]["kind"], calls[gene]["level"]) == ("unassessed", "low")
        failure = f"{named} failed (exit 1: {caller} crashed)"
        assert failure in calls[gene]["warnings"][-1]
        assert json.loads(calls[gene]["callers"]) == {named: "failed"}
        assert gene not in (genome.pgx.outside or "")
    assert calls["CYP2C19"]["kind"] == "finding" and clinvar > 0
    assert caller != "aldy" or "CYP2B6" not in (genome.pgx.outside or "")
    _run_genome(genome)
    assert genome.pgx.runs[caller] == 2


@pytest.mark.parametrize("failure", ["pharmcat", "image"])
def test_pharmcat_failing_or_an_image_missing_refuses_in_one_line(
    genome: Genome, failure: str
) -> None:
    if failure == "pharmcat":
        genome.pgx.fail["pharmcat"] = 1
    else:
        genome.pgx.missing.add("optitype")
    with pytest.raises(pipeline.RunRefused) as refused:
        _run_genome(genome)
    assert len(str(refused.value).splitlines()) == 1
    assert ("pharmcat crashed" if failure == "pharmcat" else "No such image") in str(
        refused.value
    )


@pytest.mark.parametrize(
    ("missing", "named"),
    [
        ("positions", "PharmCAT 3.5.1 positions"),
        ("cpic", "CPIC"),
        ("pharmgkb", "ClinPGx clinical annotations"),
        ("t1k", "T1K HLA index"),
    ],
)
def test_missing_pgx_inputs_refused_before_any_step(
    genome: Genome, missing: str, named: str
) -> None:
    """A slice-1b input the bootstrap supplies refuses the run in one line naming it and
    the bootstrap, before any step."""
    lab = genome.lab.paths.lab
    if missing == "positions":
        positions_path(lab).unlink()
    elif missing == "cpic":
        shutil.rmtree(lab / "cpic")
    elif missing == "pharmgkb":
        shutil.rmtree(lab / "pharmgkb")
    else:
        t1k_index(lab).unlink()
    _refused_before_any_step(
        genome, rf"missing input: .*{named}.*scripts/bootstrap\.sh"
    )


def test_pgx_inputs_take_the_newest_folder_holding_either_download(
    genome: Genome,
) -> None:
    """The ClinPGx download a run reads is the newest dated folder's, the live
    `summaryAnnotations.zip` or the frozen `clinicalAnnotations.zip` an older bootstrap
    left; in one folder the live file wins."""
    lab = genome.lab.paths.lab
    pharmgkb = lab / "pharmgkb"
    live = pharmgkb / PHARMGKB_DATE / "summaryAnnotations.zip"
    assert read_pgx_inputs(lab).pharmgkb == live
    write_annotations(
        pharmgkb / "20240101" / "clinicalAnnotations.zip",
        [],
        created="2024-01-01",
        layout="clinical",
    )
    assert read_pgx_inputs(lab).pharmgkb == live
    frozen = write_annotations(
        pharmgkb / "20270101" / "clinicalAnnotations.zip",
        [],
        created="2027-01-01",
        layout="clinical",
    )
    found = read_pgx_inputs(lab)
    assert (found.pharmgkb, found.annotations.created) == (frozen, "20270101")
    newer = write_annotations(
        pharmgkb / "20270101" / "summaryAnnotations.zip", [], created="2027-01-01"
    )
    assert read_pgx_inputs(lab).pharmgkb == newer


def test_run_writes_research_associations(genome: Genome) -> None:
    """Every run states the GWAS Catalog's single-SNP associations on our calls at their
    panel alleles: a reference risk allele on a hom-ref call is a finding with two copies
    (`check_calls` passes it), the ALT there a non-finding, an unknown call unassessed;
    each limited, the topic from its trait; the rest counted; the release recorded."""
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        rows = {
            row[0]: row[1:]
            for row in con.execute(
                "SELECT s.statement_id, s.kind, s.gene, s.topic, s.validity, s.claim,"
                " c.row_type FROM statement s LEFT JOIN call c"
                " ON c.run_id = s.run_id AND c.vid = s.vid"
                " WHERE s.run_id = ? AND s.source = 'gwas_catalog'",
                [run_id],
            ).fetchall()
        }
        accounting = con.execute(
            "SELECT input_rows, findings, non_findings, unassessed, dropped"
            " FROM accounting WHERE run_id = ? AND tool = 'gwas_catalog'",
            [run_id],
        ).fetchone()
        inputs = _inputs_json(con, run_id)
        tools_row = con.execute(
            "SELECT tools FROM run WHERE run_id = ?", [run_id]
        ).fetchone()
    found = {
        sid: (kind, gene, topic, validity, json.loads(claim)["risk_allele_copies"], rt)
        for sid, (kind, gene, topic, validity, claim, rt) in rows.items()
    }
    assert found == {
        "gwas:rs20070-C:MONDO_0005148": (
            *("finding", "PPARG", "risks", "limited", 2, "ref_block"),
        ),
        "gwas:rs20070-A:EFO_0004339": (
            *("non_finding", "HMGA2", "research", "limited", 0, "ref_block"),
        ),
        "gwas:rs6000-A:EFO_0004611": (
            *("unassessed", "APOB", "wellness", "limited", None, "none"),
        ),
    }
    assert accounting is not None and accounting[:4] == (len(GWAS_ROWS), 1, 1, 1)
    assert {k: v for k, v in json.loads(accounting[4]).items() if v} == {
        "duplicate_association": 1,
        "not_in_panel": 1,
        "p_value_above_5e-8": 1,
    }
    catalog = genome.lab.paths.lab / "gwas" / GWAS_RELEASE / GWAS_DOWNLOAD
    variants = pgsc.panel_pvar(genome.lab.paths.lab)
    assert inputs["gwas"] == {
        "path": str(catalog),
        "sha256": sha256_file(catalog),
        "release": GWAS_RELEASE,
        "panel_variants": {"path": str(variants), "sha256": sha256_file(variants)},
    }
    assert tools_row is not None
    assert json.loads(tools_row[0])["gwas_catalog"] == GWAS_RELEASE


@pytest.mark.parametrize("missing", ["GWAS Catalog associations", "panel variants"])
def test_missing_gwas_inputs_refused_before_any_step(
    genome: Genome, missing: str
) -> None:
    if missing == "panel variants":
        pgsc.panel_pvar(genome.lab.paths.lab).unlink()
    else:
        shutil.rmtree(genome.lab.paths.lab / "gwas")
    _refused_before_any_step(
        genome, rf"missing input: no .*{missing} .*scripts/bootstrap\.sh"
    )


def test_run_phases_and_states_an_apoe_double_heterozygote(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """APOE from the run's graded ClinVar claims at its two SNPs (here two of the mini
    release's hets stand in for rs429358 C and rs7412 T): a double heterozygote joins the
    pairs phased from the reads, and its phase (in trans) makes it ε2/ε4, with a gene
    call."""
    e4, e2 = (
        ("chr1", pos, ref, _alt(ref))
        for pos in (BRCA1_HET[1], NO_INHERITANCE[1])
        for ref in [genome_bases(genome.lab.fasta, "chr1", pos)]
    )
    for module in (pipeline, pgsc):
        monkeypatch.setattr(module, "APOE_E4", e4)
        monkeypatch.setattr(module, "APOE_E2", e2)
    monkeypatch.setattr(prs_source, "_SNPS", {e4: "rs429358", e2: "rs7412"})
    run_id = _run_genome(genome)
    assert ("chr1", BRCA1_HET[1]) in genome.whatshap.sites
    assert ("chr1", NO_INHERITANCE[1]) in genome.whatshap.sites
    with connect(genome.store) as con:
        row = con.execute(
            "SELECT s.kind, s.claim, g.diplotype FROM statement s LEFT JOIN gene_call g"
            " ON g.run_id = s.run_id AND g.gene = s.gene"
            " WHERE s.run_id = ? AND s.statement_id = 'apoe:APOE'",
            [run_id],
        ).fetchone()
    assert row is not None
    assert (row[0], json.loads(row[1])["diplotype"], row[2]) == (
        "finding",
        "ε2/ε4",
        "ε2/ε4",
    )


@pytest.mark.parametrize(
    ("sex", "ratios", "kind", "reason"),
    [
        ("male", ONE_X, "finding", "shown in deciles"),
        ("female", TWO_X, "unassessed", "not applicable: this score is for men"),
        ("female", (1.0, 0.5), "unassessed", "sex undetermined"),
        ("female", None, "unassessed", "sex undetermined"),
    ],
)
def test_a_score_for_men_follows_the_sex_the_run_measured(
    genome: Genome,
    monkeypatch: pytest.MonkeyPatch,
    sex: Literal["male", "female"],
    ratios: tuple[float, float] | None,
    kind: str,
    reason: str,
) -> None:
    """`ratios` None: the dosage step failed, so nothing says that two X are a woman's."""
    grading = _dosage_at(genome, monkeypatch, ratios or TWO_X)
    if ratios is None:

        def fail(*_a: object, **_k: object) -> None:
            raise tools.ToolFailed(1, ["mosdepth"], "", "boom")

        monkeypatch.setattr(pipeline, "measure_ratios", fail)
    run_id = _run_genome(genome, sex=sex, grading=grading)
    with connect(genome.store) as con:
        rows = con.execute(
            "SELECT kind, reason, effect->'score'->>'percentile' FROM statement"
            " WHERE run_id = ? AND statement_id = 'pgsc_calc:PGS005240'",
            [run_id],
        ).fetchall()
    ((found, why, percentile),) = rows
    assert found == kind
    assert why.startswith(reason)
    assert (percentile is not None) == (kind == "finding")


def test_run_writes_polygenic_scores(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Every run scores the chosen PGS with pgsc_calc on our calls: its target VCF holds
    each score and ancestry position once, reference rows explicit, no-calls left out; each score
    is a finding with its percentile, one below 0.75 overlap unassessed with its rate; the
    APOE result needs ClinVar's claims at its two SNPs (the mini release has none)."""
    genome.nextflow.rates["PGS000903"] = 0.6
    monkeypatch.setattr(pipeline, "measure_ratios", lambda *_a, **_k: ONE_X)
    run_id = _run_genome(genome)
    assert [line.split("\t")[-1] for line in genome.nextflow.vcf] == PRS_GENOTYPES
    with connect(genome.store) as con:
        rows = {
            row[0]: row[1:]
            for row in con.execute(
                "SELECT source_id, kind, validity, reason, effect FROM statement"
                " WHERE run_id = ? AND source = 'pgsc_calc'",
                [run_id],
            ).fetchall()
        }
        accounting = con.execute(
            "SELECT input_rows, findings, unassessed, dropped FROM accounting"
            " WHERE run_id = ? AND tool = 'pgsc_calc'",
            [run_id],
        ).fetchone()
        inputs = _inputs_json(con, run_id)
        tools_row = con.execute(
            "SELECT tools FROM run WHERE run_id = ?", [run_id]
        ).fetchone()
    scores = load_scores()
    for_women = sum(s.sex == "female" for s in scores)
    assert set(rows) == {s.pgs_id for s in scores}
    kind, validity, reason, effect = rows["PGS000903"]
    assert (kind, reason) == ("unassessed", "score overlap 0.60, below 0.75")
    kind, validity, reason, effect = rows["PGS000018"]
    assert (kind, validity) == ("finding", "moderate")  # an EUR evaluation, EUR closest
    assert json.loads(effect)["score"]["percentile"] == 90.0
    assert accounting is not None
    assert accounting[:3] == (
        len(scores) + 1,
        len(scores) - 1 - for_women,
        1 + for_women,
    )
    assert json.loads(accounting[3]) == {"apoe_no_clinvar_claim": 1}
    assert tools_row is not None
    tools_json = json.loads(tools_row[0])
    assert (
        tools_json["pgsc_calc"] == f"{pgsc.PGSC_CALC_VERSION} ({pgsc.PGSC_CALC_COMMIT})"
    )
    assert tools_json["nextflow"] == pgsc.NEXTFLOW_VERSION
    assert tools_json["pgsc_plink2_image"] == IMAGES["pgsc_plink2"]
    lab = genome.lab.paths.lab
    assert inputs["prs"]["scores"]["PGS000018"] == {
        "path": str(pgsc.scoring_file(lab, "PGS000018")),
        "sha256": sha256_file(pgsc.scoring_file(lab, "PGS000018")),
    }
    # pgsc_calc's launch dir, work dir and results lie in its step, under reports/work.
    step = Path(inputs["steps"]["pgsc"]["path"])
    assert step.is_relative_to(genome.lab.paths.reports / "work" / "pgsc")
    # A task launched from an unpinned image refuses the run in one line; nothing of the
    # step is kept.
    genome.nextflow.image = None
    shutil.rmtree(step.parent)
    with pytest.raises(pipeline.RunRefused, match="not one of the pinned") as refused:
        _run_genome(genome)
    assert len(str(refused.value).splitlines()) == 1
    assert not step.parent.exists()
    # A failed Nextflow run keeps its stdout (with its log) under the run's work dir, in
    # one place each failure replaces, and the one-line refusal names it.
    genome.nextflow.image, genome.nextflow.fail = PINNED["plink2"], "ERROR ~ Missing"
    kept = genome.lab.paths.reports / "work" / "pgsc-failed"
    kept.mkdir()
    (kept / "stale").touch()
    with pytest.raises(pipeline.RunRefused, match="exit status 1") as refused:
        _run_genome(genome)
    assert str(refused.value).endswith(str(kept / "nextflow.stdout"))
    assert len(str(refused.value).splitlines()) == 1
    assert (kept / "nextflow.stdout").read_text() == "ERROR ~ Missing"
    assert {p.name for p in kept.iterdir()} == {".nextflow.log", "nextflow.stdout"}
    assert not step.parent.exists()


@pytest.mark.parametrize(
    "missing",
    [
        "scoring file",
        "reference panel",
        "ancestry positions",
        "Nextflow",
    ],
)
def test_missing_prs_inputs_refused_before_any_step(
    genome: Genome, missing: str
) -> None:
    """A slice-1d input the bootstrap supplies refuses the run in one line naming it and
    the bootstrap, before any step."""
    lab = genome.lab.paths.lab
    {
        "scoring file": pgsc.scoring_file(lab, "PGS000018"),
        "reference panel": pgsc.panel_path(lab),
        "ancestry positions": pgsc.ancestry_pvar(lab),
        "Nextflow": pgsc.nextflow_path(lab),
    }[missing].unlink()
    _refused_before_any_step(
        genome, rf"missing input: .*{missing}.*scripts/bootstrap\.sh"
    )


def _steps(genome: Genome, run_id: str) -> dict[str, Any]:
    with connect(genome.store) as con:
        return _inputs_json(con, run_id)["steps"]


@pytest.mark.parametrize("version", ["1", "2"])
def test_score_genotypes_kept_at_other_positions_are_not_used(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, version: str
) -> None:
    """Step version 1 kept genotypes at alleles that a scoring file only guessed (BR-196),
    version 2 at pairs whose direction the reference does not settle (BR-221)."""
    with monkeypatch.context() as before:
        before.setattr(pipeline, "PRS_GENOTYPES_STEP_VERSION", version)
        old = _steps(genome, _run_genome(genome))
    new = _steps(genome, _run_genome(genome))
    for step in ("prs_genotypes", "prs_genotypes_research"):
        assert new[step]["path"] != old[step]["path"]


def test_research_scores_leave_the_chosen_steps_keys_alone(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The chosen `prs_genotypes` and `pgsc` steps key on the chosen scoring files alone:
    the same keys with the research scores as without them, so a run reuses that cache."""
    first = _steps(genome, _run_genome(genome))
    assert genome.nextflow.scored == [
        {s.pgs_id for s in load_scores()},
        {s.pgs_id for s in load_research_scores()},
    ]
    for step in ("prs_genotypes_research", "pgsc_research"):
        assert first[step]["key"]
    monkeypatch.setattr(pipeline, "load_research_scores", lambda: ())
    without = _steps(genome, _run_genome(genome))
    assert "pgsc_research" not in without
    for step in ("prs_genotypes", "pgsc"):
        assert without[step]["key"] == first[step]["key"], step
        assert without[step]["reused"], step
    assert genome.nextflow.runs == 2  # the empty research list runs nothing


def _research_rows(genome: Genome, run_id: str) -> dict[str, tuple[Any, ...]]:
    with connect(genome.store) as con:
        return {
            row[0]: row[1:]
            for row in con.execute(
                "SELECT source_id, kind, validity, reason, topic, actionable, effect"
                " FROM statement WHERE run_id = ? AND source = 'pgsc_calc_research'",
                [run_id],
            ).fetchall()
        }


def test_a_run_stores_one_statement_per_research_score(genome: Genome) -> None:
    """One statement per research score, from the second pgsc_calc run, a low overlap
    shown with its overlap; the run records the research scoring files."""
    research = load_research_scores()
    low = research[0].pgs_id
    genome.nextflow.rates[low] = 0.5
    run_id = _run_genome(genome)
    rows = _research_rows(genome, run_id)
    assert set(rows) == {s.pgs_id for s in research}
    kind, validity, reason, topic, actionable, effect = rows[low]
    assert (kind, validity, topic, actionable) == (
        "finding",
        "limited",
        "research",
        False,
    )
    assert reason.startswith("score overlap 0.50, below 0.75; ")
    assert json.loads(effect)["score"]["percentile"] == 90.0
    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)
        accounting = con.execute(
            "SELECT input_rows, findings FROM accounting"
            " WHERE run_id = ? AND tool = 'pgsc_calc_research'",
            [run_id],
        ).fetchone()
    # The mini genome's X and Y depths show neither sex: a score for one is unassessed.
    sexed = sum(s.sex is not None for s in research)
    assert accounting == (len(research), len(research) - sexed)
    assert inputs["prs_research"]["failed"] is None
    lab = genome.lab.paths.lab
    assert inputs["prs_research"]["scores"][low] == {
        "path": str(pgsc.scoring_file(lab, low)),
        "sha256": sha256_file(pgsc.scoring_file(lab, low)),
    }
    assert Path(inputs["steps"]["pgsc_research"]["path"]).is_relative_to(
        genome.lab.paths.reports / "work" / "pgsc_research"
    )


def _research_failed(genome: Genome, run_id: str) -> str | None:
    with connect(genome.store) as con:
        return _inputs_json(con, run_id)["prs_research"]["failed"]


def _chosen_statements(genome: Genome, run_id: str) -> list[tuple[Any, ...]]:
    with connect(genome.store) as con:
        return con.execute(
            "SELECT statement_id, kind, validity, reason, effect, claim FROM statement"
            " WHERE run_id = ? AND source = 'pgsc_calc' ORDER BY statement_id",
            [run_id],
        ).fetchall()


def _every_research_score_unassessed(genome: Genome, run_id: str) -> dict[str, Any]:
    rows = _research_rows(genome, run_id)
    assert set(rows) == {s.pgs_id for s in load_research_scores()}
    assert len(rows) == len(load_research_scores())
    for row in rows.values():
        assert (row[0], row[1], row[3], row[4], row[5]) == (
            "unassessed",
            "limited",
            "research",
            False,
            None,
        )
        assert row[2].startswith("research run failed: ")
    return rows


def _damage_unreadable(genome: Genome) -> None:
    pgsc.scoring_file(genome.lab.paths.lab, load_research_scores()[3].pgs_id).chmod(0)


def _damage_results(genome: Genome) -> None:
    genome.nextflow.damage_research = True


@pytest.mark.parametrize("damage", [_damage_unreadable, _damage_results])
def test_anything_wrong_in_the_research_layer_leaves_the_chosen_run(
    genome: Genome, damage: Any
) -> None:
    """One boundary, one rule: whatever goes wrong inside, the run completes, the chosen
    statements do not move, all 27 research scores are unassessed with the error's text
    and the failure is in `run.inputs`."""
    first = _run_genome(genome)
    before = _chosen_statements(genome, first)
    assert not _research_failed(genome, first)
    work = genome.lab.paths.reports / "work"
    for step in ("prs_genotypes_research", "pgsc_research"):
        shutil.rmtree(work / step)
    damage(genome)
    run_id = _run_genome(genome)
    assert _chosen_statements(genome, run_id) == before
    _every_research_score_unassessed(genome, run_id)
    failed = _research_failed(genome, run_id)
    assert failed
    assert "\n" not in failed


def test_a_broken_scoring_file_leaves_its_own_score_alone_unassessed(
    genome: Genome, capsys: pytest.CaptureFixture[str]
) -> None:
    """A chosen and a research file cut short: pgsc_calc is not given them, and
    every other score is as before. The files are read once, after a line that says so."""
    first = _run_genome(genome)
    chosen = {row[0]: row for row in _chosen_statements(genome, first)}
    research = _research_rows(genome, first)
    assert "scoring files, which can take minutes" in capsys.readouterr().err
    broken = [load_scores()[0].pgs_id, load_research_scores()[3].pgs_id]
    for pgs_id in broken:
        path = pgsc.scoring_file(genome.lab.paths.lab, pgs_id)
        path.write_bytes(path.read_bytes()[:40])
    run_id = _run_genome(genome)
    after = {row[0]: row for row in _chosen_statements(genome, run_id)}
    row = after.pop(f"pgsc_calc:{broken[0]}")
    said = "the scoring program cannot read this score's file (not read: "
    assert row[1] == "unassessed" and row[3].startswith(said)
    assert chosen.pop(f"pgsc_calc:{broken[0]}")[1] == "finding"
    assert after == chosen
    rows = _research_rows(genome, run_id)
    row = rows.pop(broken[1])
    assert row[0] == "unassessed" and row[2].startswith(said)
    assert research.pop(broken[1])[0] == "finding"
    assert rows == research
    assert not _research_failed(genome, run_id)
    assert not set(broken) & set().union(*genome.nextflow.scored[-2:])
    capsys.readouterr()
    assert _steps(genome, _run_genome(genome))["scoring_files"]["reused"]
    assert "can take minutes" not in capsys.readouterr().err


def test_a_run_goes_on_when_no_chosen_scoring_file_can_be_read(
    genome: Genome, capsys: pytest.CaptureFixture[str]
) -> None:
    """As when the catalog changes its format: pgsc_calc is not started on an empty list."""
    first = _run_genome(genome)
    research = _research_rows(genome, first)
    for score in load_scores():
        path = pgsc.scoring_file(genome.lab.paths.lab, score.pgs_id)
        path.write_bytes(path.read_bytes()[:40])
    started = len(genome.nextflow.scored)
    capsys.readouterr()
    run_id = _run_genome(genome)
    assert "no chosen score's file can be read" in capsys.readouterr().err
    assert len(genome.nextflow.scored) == started
    rows = {row[0]: row for row in _chosen_statements(genome, run_id)}
    for score in load_scores():
        row = rows[f"pgsc_calc:{score.pgs_id}"]
        assert row[1] == "unassessed"
        assert score.sex or "cannot read this score's file" in row[3]
    assert _research_rows(genome, run_id) == research


def test_both_score_runs_write_one_row_per_alt(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """pgsc_calc drops a row of two ALTs, and plink2 refuses one past 254 (BR-039, BR-196);
    a no-call would count as one copy of the effect allele (BR-220). The other steps that
    write a target keep their no-calls."""
    real = pipeline.write_target_vcf
    seen: list[dict[str, bool]] = []

    def spy(calls: Any, out: Path, **how: bool) -> Path:
        if out.parent.name.startswith(".pgsc-input-"):
            seen.append(how)
        else:
            assert "no_calls" not in how
        return real(calls, out, **how)

    monkeypatch.setattr(pipeline, "write_target_vcf", spy)
    _run_genome(genome)
    assert seen == [{"one_row_per_alt": True, "no_calls": False}] * 2


def test_a_failed_research_run_leaves_the_chosen_run_intact(genome: Genome) -> None:
    """A failed research run is no refusal; its output is kept under its own step."""
    work = genome.lab.paths.reports / "work"
    genome.nextflow.fail_research = "ERROR ~ Missing"
    run_id = _run_genome(genome)
    rows = _every_research_score_unassessed(genome, run_id)
    assert all("exit status 1" in row[2] for row in rows.values())
    assert "exit status 1" in (_research_failed(genome, run_id) or "")
    kept = work / "pgsc_research-failed"
    assert (kept / "nextflow.stdout").read_text() == "ERROR ~ Missing"
    assert not (work / "pgsc-failed").exists()
    assert not [p for p in (work / "pgsc_research").iterdir()]
    assert [p for p in (work / "pgsc").iterdir() if not p.name.startswith(".")]


def test_a_wrong_pairing_fails_a_score_step_as_nextflow_does(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The research scores' run is left unassessed and the chosen one's refuses the run, in
    one line: as when pgsc_calc itself fails. Only the table is kept, under `-failed`."""
    work = genome.lab.paths.reports / "work"
    real, wrong = pgsc.check_pairing, "pgsc_research"

    def check(folder: Path) -> None:
        if folder.parents[1].name == wrong:
            write_pairing(folder, [REVERSED])
        real(folder)

    monkeypatch.setattr(pgsc, "check_pairing", check)
    run_id = _run_genome(genome)
    rows = _every_research_score_unassessed(genome, run_id)
    assert all("another variant of its panel" in row[2] for row in rows.values())
    table = f"{pgsc.SAMPLESET}_ALL_matched.txt.gz"
    assert [p.name for p in (work / "pgsc_research-failed").iterdir()] == [table]
    shutil.rmtree(work / "pgsc")
    wrong = "pgsc"
    with pytest.raises(pipeline.RunRefused, match="1 of 1 pairs") as refused:
        _run_genome(genome)
    assert len(str(refused.value).splitlines()) == 1
    assert str(refused.value).endswith(str(work / "pgsc-failed"))
    assert not [p for p in (work / "pgsc").iterdir()]


def test_a_scored_step_keeps_its_results_and_not_nextflows_work_folder(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Both score steps give back Nextflow's work folder once their results are in place,
    what a link in it points to stays, and the next run reuses the results. One that cannot
    be deleted is said in one line, fails nothing, and goes at the next run."""
    real, panel = shutil.rmtree, genome.lab.paths.lab / "unpacked-panel"
    panel.write_text("the lab's")

    def refuse(path: Path, *args: Any, **kwargs: Any) -> None:
        if Path(path).name == "work":
            (Path(path) / "panel").symlink_to(panel)
            raise PermissionError(13, "Permission denied", str(path))
        real(path, *args, **kwargs)

    monkeypatch.setattr(shutil, "rmtree", refuse)
    first = _steps(genome, _run_genome(genome))
    said = [x for x in capsys.readouterr().err.splitlines() if "Permission denied" in x]
    kept = [Path(first[step]["path"]) for step in ("pgsc", "pgsc_research")]
    assert len(said) == 2
    for line, results in zip(said, kept, strict=True):
        assert str(results.with_name("work")) in line
        assert results.with_name("work").is_dir()
    before = [sorted(p.parent.rglob("*")) for p in kept]
    monkeypatch.setattr(shutil, "rmtree", real)
    second = _steps(genome, _run_genome(genome))
    assert genome.nextflow.runs == 2  # the first run's two: nothing was computed again
    for step, results, had in zip(("pgsc", "pgsc_research"), kept, before, strict=True):
        assert second[step] == {**first[step], "reused": True}
        work = results.with_name("work")
        left = [p for p in had if p != work and not p.is_relative_to(work)]
        assert sorted(results.parent.rglob("*")) == left
    assert panel.read_text() == "the lab's"
    assert "work" not in capsys.readouterr().err


def test_nextflows_work_folder_stays_while_the_results_cannot_be_used(
    genome: Genome,
) -> None:
    """Its tasks' logs are what explains a table that cannot be read or lacks a score."""
    work = genome.lab.paths.reports / "work"
    genome.nextflow.damage_research = True
    _run_genome(genome)
    assert [p.name for p in work.glob("pgsc_research/*/work")] == ["work"]
    assert not list(work.glob("pgsc/*/work"))
    (kept,) = [p for p in (work / "pgsc").iterdir() if not p.name.startswith(".")]
    shutil.rmtree(kept)
    genome.nextflow.omit = {"PGS000018"}
    with pytest.raises(pipeline.RunRefused, match="reported nothing of PGS000018"):
        _run_genome(genome)
    assert [p.name for p in work.glob("pgsc/*/work")] == ["work"]


def test_nextflows_work_folder_stays_while_a_result_is_a_link(
    tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """A result that points into the folder about to go would be lost with it."""
    results, table = tmp_path / "key" / "results", tmp_path / "key" / "work" / "t.gz"
    for folder in (results, table.parent):
        folder.mkdir(parents=True)
    table.write_text("scores")
    (results / "t.gz").symlink_to(table)
    kept = pipeline._Step(key="key", path=results, reused=False)
    pipeline._free_nextflow_work("pgsc", kept)
    assert (results / "t.gz").read_text() == "scores"
    (line,) = capsys.readouterr().err.splitlines()
    assert "is a link" in line and str(table.parent) in line


def test_docker_not_running_still_refuses_at_the_research_run(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """As every container step does (`_attempt`): Docker going away is no research failure."""
    answers = iter([64 * 2**30])

    def memory() -> int:
        answer = next(answers, None)
        if answer is None:
            raise DockerUnavailable("Docker is not running")
        return answer

    monkeypatch.setattr(pgsc, "docker_memory", memory)
    with pytest.raises(pipeline.RunRefused, match="not running"):
        _run_genome(genome)


def test_a_missing_research_scoring_file_runs_no_research_score(genome: Genome) -> None:
    lab = genome.lab.paths.lab
    pgsc.scoring_file(lab, load_research_scores()[0].pgs_id).unlink()
    run_id = _run_genome(genome)
    rows = _every_research_score_unassessed(genome, run_id)
    assert all("scripts/bootstrap.sh" in row[2] for row in rows.values())
    assert genome.nextflow.runs == 1  # the chosen scores' alone
    assert "pgsc_research" not in _steps(genome, run_id)


def test_an_unreported_research_score_leaves_them_all_unassessed(
    genome: Genome,
) -> None:
    gone = load_research_scores()[0].pgs_id
    genome.nextflow.omit = {gone}
    run_id = _run_genome(genome)
    rows = _every_research_score_unassessed(genome, run_id)
    assert all(gone in row[2] for row in rows.values())
    assert gone in (_research_failed(genome, run_id) or "")


# --- the PanelApp research layer ---------------------------------------------------------


def _panel_finding(genome: Genome) -> None:
    """BRCA1 no longer haploinsufficient: the fake stop-gain is no `predicted:` finding, and
    only the panel's statement stands for it."""
    lab = genome.lab.paths.lab
    write_dosage(lab / "clingen-dosage" / DOSAGE_DATE / DOSAGE_FILE, [("GENEX", "3")])


def _panel_rows(genome: Genome, run_id: str) -> dict[str, tuple[Any, ...]]:
    with connect(genome.store) as con:
        return {
            row[0]: row[1:]
            for row in con.execute(
                "SELECT statement_id, kind, validity, topic, actionable, gene, reason"
                " FROM statement WHERE run_id = ? AND source = 'panelapp'",
                [run_id],
            ).fetchall()
        }


def _other_statements(genome: Genome, run_id: str) -> list[tuple[Any, ...]]:
    with connect(genome.store) as con:
        return con.execute(
            "SELECT statement_id, kind, validity, reason, effect, claim FROM statement"
            " WHERE run_id = ? AND source IS DISTINCT FROM 'panelapp'"
            " ORDER BY statement_id",
            [run_id],
        ).fetchall()


def test_a_run_states_a_panel_genes_variant(genome: Genome) -> None:
    """A rare loss of function in a panel gene that no `predicted:` statement states is one
    `panelapp:` statement: limited, under research, not actionable, hidden until a gene,
    marker or text names it, and counted; the panel file is in `run.inputs`."""
    _panel_finding(genome)
    run_id = _run_genome(genome)
    ((statement, row),) = _panel_rows(genome, run_id).items()
    vid_part = f"GRCh38:chr1:{PREDICTED_POS}:"
    assert statement.startswith(f"panelapp:{vid_part}")
    assert row[:5] == ("finding", "limited", "research", False, "BRCA1")
    assert "Intellectual disability" in row[5]
    panel = panelapp_path(genome.lab.paths.lab)
    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)["panelapp"]
        accounting = con.execute(
            "SELECT findings FROM accounting WHERE run_id = ? AND tool = 'panelapp'",
            [run_id],
        ).fetchall()
        default = query(con, run_id, Filters())
        named = query(con, run_id, Filters(gene="BRCA1", min_validity=Validity.LIMITED))
    assert inputs == {
        "path": str(panel),
        "sha256": sha256_file(panel),
        "version": PANEL_VERSION,
        "genes": 5,
        "failed": None,
    }
    assert accounting == [(1,)]
    assert default.hidden.get("research_association", 0) >= 1
    assert statement not in [f["id"] for f in default.findings]
    assert statement in [f["id"] for f in named.findings]


def test_a_predicted_finding_keeps_its_statement_in_a_run(genome: Genome) -> None:
    """The fake stop-gain is a `predicted:` finding in BRCA1: the panel lists BRCA1, its
    statement is counted out, and the predicted one stands."""
    run_id = _run_genome(genome)
    assert _panel_rows(genome, run_id) == {}
    with connect(genome.store) as con:
        row = con.execute(
            "SELECT dropped FROM accounting WHERE run_id = ? AND tool = 'panelapp'",
            [run_id],
        ).fetchone()
    assert row is not None
    assert json.loads(row[0])["already_predicted"] == 1


def test_the_panel_layer_leaves_every_steps_key_alone(genome: Genome) -> None:
    """No step depends on the panel file: every step's key is the same without it, VEP's
    is reused, and the layer adds no step of its own."""
    first = _steps(genome, _run_genome(genome))
    assert first["vep"]["key"]
    assert not [
        name for name in first if "panel" in name.lower() and name != "pgs_panel"
    ]
    panelapp_path(genome.lab.paths.lab).unlink()
    without = _steps(genome, _run_genome(genome))
    assert without["vep"]["reused"]
    assert {name: step["key"] for name, step in without.items()} == {
        name: step["key"] for name, step in first.items()
    }


def _panel_missing(genome: Genome) -> None:
    panelapp_path(genome.lab.paths.lab).unlink()


def _panel_truncated(genome: Genome) -> None:
    path = panelapp_path(genome.lab.paths.lab)
    path.write_bytes(path.read_bytes()[:20])


def _panel_unreadable(genome: Genome) -> None:
    panelapp_path(genome.lab.paths.lab).chmod(0)


def _panel_newer(genome: Genome) -> None:
    write_panel(panelapp_path(genome.lab.paths.lab), version="11.94")


@pytest.mark.parametrize(
    "damage", [_panel_missing, _panel_truncated, _panel_unreadable, _panel_newer]
)
def test_a_damaged_panel_leaves_the_run(genome: Genome, damage: Any) -> None:
    """One boundary: the run completes, no other statement moves, one unassessed statement
    says what failed, and `run.inputs` records it."""
    _panel_finding(genome)
    first = _run_genome(genome)
    before = _other_statements(genome, first)
    assert _panel_rows(genome, first)
    damage(genome)
    run_id = _run_genome(genome)
    assert _other_statements(genome, run_id) == before
    ((statement, row),) = _panel_rows(genome, run_id).items()
    assert statement == "panelapp:panel"
    assert row[:4] == ("unassessed", "limited", "research", False)
    with connect(genome.store) as con:
        failed = _inputs_json(con, run_id)["panelapp"]["failed"]
    assert failed
    assert failed in row[5]
    assert "\n" not in failed


def test_no_panel_statement_is_computed_after_the_boundary(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The panel's statements are computed once, inside its boundary: an error in anything
    the layer would compute after the boundary has returned cannot stop the run."""
    _panel_finding(genome)
    closed = False
    boundary = pipeline._panelapp_layer  # pyright: ignore[reportPrivateUsage]
    rule = panelapp_module.predicted_rule

    def layer(*args: Any, **kw: Any) -> Any:
        nonlocal closed
        found = boundary(*args, **kw)
        closed = True
        return found

    def after_the_boundary(*args: Any) -> Any:
        if closed:
            raise RuntimeError("computed after the boundary")
        return rule(*args)

    monkeypatch.setattr(pipeline, "_panelapp_layer", layer)
    monkeypatch.setattr(panelapp_module, "predicted_rule", after_the_boundary)
    run_id = _run_genome(genome)
    assert closed
    (row,) = _panel_rows(genome, run_id).values()
    assert row[0] == "finding"


def test_anything_wrong_inside_the_panel_layer_is_held_at_its_boundary(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Not only the file: a bug in the grading reaches the same one statement, and the
    store phase never meets it."""
    _panel_finding(genome)
    first = _run_genome(genome)
    before = _other_statements(genome, first)

    def broken(*_: Any) -> None:
        raise RuntimeError("panel grading broke")

    monkeypatch.setattr(panelapp_module, "predicted_rule", broken)
    run_id = _run_genome(genome)
    assert _other_statements(genome, run_id) == before
    (row,) = _panel_rows(genome, run_id).values()
    assert row[0] == "unassessed" and "panel grading broke" in row[5]


def test_a_refresh_carries_the_research_scores(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`genokeeper refresh` grades through `run_genome`, so its new run holds the research
    statements, and `changes` counts a changed one under research and lists it when
    named, as any research statement."""
    paths = genome.lab.paths
    first = _run_genome(genome)
    pgs_id = next(
        s.pgs_id for s in load_research_scores() if s.condition.startswith("chronotype")
    )
    genome.nextflow.rates[pgs_id] = 0.6
    shutil.rmtree(paths.reports / "work" / "pgsc_research")
    # The analyser differs, so a refresh runs even with every fetch failing.
    monkeypatch.setattr(refresh, "analyser_identity", lambda: "another")
    runs: list[str] = []

    def run() -> str:
        runs.append(_run_genome(genome))
        return runs[-1]

    record = refresh.refresh(
        paths,
        fetch=lambda name: subprocess.CompletedProcess(["fetch", name], 1, "", "no\n"),
        run=run,
        explain=None,
        dashboard=lambda run_id: None,
        now=lambda: datetime.now(UTC),
    )
    assert runs and record.run == runs[-1] != first
    rows = _research_rows(genome, runs[-1])
    assert set(rows) == {s.pgs_id for s in load_research_scores()}
    assert rows[pgs_id][2].startswith("score overlap 0.60, below 0.75; ")
    args: dict[str, Any] = {
        "base": first,
        "run": None,
        "f": Filters(),
        "every": True,
        "gene": None,
        "marker": None,
        "text": None,
    }
    shown = changes_report(paths.reports, paths.lab, **args)
    assert shown["research"] == {"details": 1}
    assert not [c for c in shown["changes"] if c["id"].startswith("pgsc_calc:research")]
    named = changes_report(paths.reports, paths.lab, **{**args, "text": "chronotype"})
    assert [(c["id"], c["kind"]) for c in named["changes"]] == [
        (f"pgsc_calc:research:{pgs_id}", "details")
    ]


def test_a_refresh_carries_the_panel_statements(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`genokeeper refresh` grades through `run_genome`, so its run states the panel's
    variants again: counted under research in `changes`, listed only when named."""
    _panel_finding(genome)
    paths = genome.lab.paths
    first = _run_genome(genome)
    before = _panel_rows(genome, first)
    assert before
    # A newer confidence for BRCA1 gives the statement a new reason, so the run changes it.
    amended = [
        ("BRCA1", "2", AR, "ENSG00000012048"),
    ]
    write_panel(panelapp_path(paths.lab), amended)
    monkeypatch.setattr(refresh, "analyser_identity", lambda: "another")
    runs: list[str] = []

    def run() -> str:
        runs.append(_run_genome(genome))
        return runs[-1]

    record = refresh.refresh(
        paths,
        fetch=lambda name: subprocess.CompletedProcess(["fetch", name], 1, "", "no\n"),
        run=run,
        explain=None,
        dashboard=lambda run_id: None,
        now=lambda: datetime.now(UTC),
    )
    assert runs and record.run == runs[-1] != first
    after = _panel_rows(genome, runs[-1])
    assert set(after) == set(before)
    ((statement, row),) = after.items()
    assert "gene rated amber on the panel" in row[5]
    args: dict[str, Any] = {
        "base": first,
        "run": None,
        "f": Filters(),
        "every": True,
        "gene": None,
        "marker": None,
        "text": None,
    }
    shown = changes_report(paths.reports, paths.lab, **args)
    assert not [c for c in shown["changes"] if c["id"].startswith("panelapp:")]
    assert shown["research"] == {"details": 1}
    named = changes_report(paths.reports, paths.lab, **{**args, "text": "panelapp:"})
    assert [(c["id"], c["kind"]) for c in named["changes"]] == [(statement, "details")]


def test_run_exports_its_snapshot_and_query_carries_the_contract(
    genome: Genome,
) -> None:
    run_id = _run_genome(genome)
    snapshot = genome.lab.paths.reports / "snapshots" / run_id
    assert sorted(p.name for p in snapshot.iterdir()) == sorted(
        f"{t}.parquet"
        for t in (*TABLES, "meta")  # meta: the store's schema version
    )
    loosest = Filters(min_reliability=Level.LOW, min_validity=Validity.CONFLICTING)
    # The run's own snapshot is one `history` reads: every finding carries its dates.
    found = dates(genome.lab.paths.reports / "snapshots")
    with connect(genome.store) as con:
        result = query(con, None, loosest, list_unassessed=True, dates=found).to_json()
        # A research association comes back only to a narrowed query: here by its id.
        gwas = query(con, None, replace(loosest, text="gwas:")).to_json()
        result["findings"] += gwas["findings"]
        result["unassessed"]["total"] += gwas["unassessed"]["total"]
    # ClinVar's two, PharmGKB's no-call and its text without a direction, PharmCAT's HLA-A
    # without a call and its G6PD gap, a GWAS association at the site with no record (7); AR withheld by the stage-3
    # table; 3c's sex-chromosome dosage statement under the shipped, not yet calibrated
    # [dosage], one more than the slice-3e plan counted; seven of the thirteen slice-3e
    # loci (FMR1 and AFF2 by the X dosage, which that [dosage] leaves unmeasured; NOP56
    # on too few spanning reads; PPP2R2B, JPH3, ZFHX3 and THAP11 with two alleles of one
    # length); the 23 not-covered loci: 7 + 1 + 1 + 7 + 23; each condition no polygenic
    # score covers; slice 3d's genes not covered (`sources.paralogs.NOT_COVERED`); and
    # slice 3f's 80 without a slice 3f table: 14 HLA (its three disease associations are
    # a research layer), HHV-6, ROH, 48 blood groups, the three gated ancestry statements
    # and the thirteen traits (no site of theirs on the mini contigs). The scores for one sex
    # are unassessed too: the mini genome's X and Y depths show neither.
    uncovered = len(PARALOG_NOT_COVERED) + ONE_SEX_SCORES
    # And DELLY's one megabase call over a screen gene that its depth contradicts.
    large = [
        s
        for s in result["unassessed_sites"]
        if s["id"].startswith("deletions:large:chr20:")
    ]
    assert len(large) == 1
    assert result["unassessed"]["total"] == 39 + 80 + uncovered + len(large)
    # No source gives an absolute effect.
    effect_keys = {p for p in CONTRACT if p.startswith("effect.absolute.")}
    show_only = {"statement"}  # `show`'s wrapper key, not part of `query`
    # Every source's keys appear: ClinVar's, PharmCAT's gene results and PharmGKB's.
    # SMN1's two copies here are a non-finding, which `query` does not return (`show` does);
    # `test_skill_contract` pins its claim keys.
    smn_keys = {"claim.smn1", "claim.smn2", "claim.g27134tg", "claim.callers"}
    # Slice 3d's statements (an Alu over ARSA's exon, the paralog loci, Lp(a)) carry claim
    # keys the contract does not pin, as 3b's deletions' do not: the skill words them.
    keyed = {
        **result,
        **{
            part: [
                f
                for f in result[part]
                if not {s["source"] for s in f["sources"]}
                & {*SLICE3D_TOOLS, "deletions"}
            ]
            for part in ("findings", "unassessed_sites")
        },
    }
    # A query without `--gene` prints no coverage.
    # Slice 3f's statements here are unassessed but the ungated similarity (R23): none
    # else writes the keys only a result has.
    similarity = {"claim.population", "claim.low_confidence", "claim.probabilities"}
    expected = CONTRACT - COVERAGE_CONTRACT - effect_keys
    expected -= SLICE3F_FINDING_CONTRACT - similarity
    # The panel layer's claim keys appear only on its statements, which this run has none of.
    expected -= PANELAPP_CONTRACT
    # No record here names a disease of one copy and one of two.
    expected -= {"claim.two_copies_condition", "claim.disputed", "disputed_sensitive"}
    expected -= show_only | (smn_keys - {"claim.callers"})
    assert key_paths(keyed) == expected
    assert PGX_CONTRACT <= key_paths(result)
    assert {f["sources"][0]["version"] for f in keyed["findings"]} == {
        CLINVAR_RELEASE,
        PHARMCAT_VERSION,
        PHARMGKB_DATE,
        pgsc.PGSC_CALC_VERSION,
        f"pgsc_calc {pgsc.PGSC_CALC_VERSION}",  # ancestry:similarity, ungated (R23)
        haplogroup.HAPLOGREP_VERSION,
        GWAS_RELEASE,
        vep.VEP_VERSION,
        YLEAF_VERSION,
    }
    # The run's versions say it was graded with the FAF table (the skill's marker).
    assert result["versions"]["gnomad_faf"].startswith("4.1, floor ")


def test_qc_failure_stops_before_calling(genome: Genome) -> None:
    failing = replace(MINI_QC, min_mean_depth=1000.0)
    with pytest.raises(RunRefused, match=r"QC gate: mean_depth .* < 1000"):
        _run_genome(genome, qc_thresholds=failing)
    assert genome.deepvariant.calls == 0
    assert not genome.store.exists()
    # The finished steps stay cached: a rerun with another threshold aligns nothing again.
    assert len(list((genome.lab.paths.reports / "work" / "align").iterdir())) == 1
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        steps = _inputs_json(con, run_id)["steps"]
    assert steps["align"]["reused"] and steps["qc"]["reused"]
    assert genome.verifybamid.calls == 1


def test_calls_outside_the_gate_refuse_after_calling(genome: Genome) -> None:
    """Ti/Tv and het/hom are judged once DeepVariant has called: a refusal there stores
    nothing and runs no step after it."""
    failing = replace(MINI_QC, min_titv=1e9)
    with pytest.raises(RunRefused, match=r"QC gate: titv .* < 1e\+09"):
        _run_genome(genome, qc_thresholds=failing)
    assert genome.deepvariant.calls == 1
    assert (genome.mutserve.runs, genome.whatshap.sites) == (0, [])
    assert not genome.store.exists()


def test_missing_inputs_refused_before_any_step(genome: Genome) -> None:
    """The lifecycle's missing inputs refuse in one line naming the bootstrap."""
    checkpoint = checkpoint_path(genome.lab.paths.lab)
    (checkpoint.parent / "example_info.json").unlink()
    with pytest.raises(RunRefused, match="T7 checkpoint.*bootstrap"):
        _run_genome(genome)
    assert not (genome.lab.paths.reports / "work" / "align").exists()


def test_run_refuses_without_faf_table(genome: Genome) -> None:
    shutil.rmtree(faf_folder(genome.lab.paths.lab))
    with pytest.raises(RunRefused, match="--with-gnomad") as refused:
        _run_genome(genome)
    assert str(faf_folder(genome.lab.paths.lab)) in str(refused.value)
    assert "scripts/bootstrap.sh" in str(refused.value)
    # Refused before any step ran.
    assert not (genome.lab.paths.reports / "work" / "align").exists()
    assert not genome.store.exists()


def _refused_before_any_step(genome: Genome, match: str) -> None:
    with pytest.raises(RunRefused, match=match):
        _run_genome(genome)
    assert not (genome.lab.paths.reports / "work" / "align").exists()
    assert not genome.store.exists()


@pytest.mark.parametrize("key", VERSION_KEYS)
def test_table_from_other_versions_refused(genome: Genome, key: str) -> None:
    """A table measured under another pipeline (another bwa, samtools, image, checkpoint,
    make_examples flags, reference or correct copies) is refused, naming what differs and
    the command that measures it again."""
    folder = table_dir(genome.lab.paths.lab)
    table = CalibrationTable.read(folder)
    replace_versions = {**table.versions, key: f"other-{key}"}
    write_calibration_table(
        genome.lab.paths.lab,
        "small_variants",
        CalibrationTable(cells=table.cells, versions=replace_versions).write,
        replace_versions,
    )
    _refused_before_any_step(
        genome, rf"stale: {key} changed; run `genokeeper calibrate`"
    )


def test_a_replaced_checkpoint_refuses_the_table(genome: Genome) -> None:
    """The run computes its versions from what it runs, never from the table: a
    checkpoint file replaced after calibrating changes the run's checkpoint md5."""
    weights = checkpoint_path(genome.lab.paths.lab).parent / CHECKPOINT_FILES[2]
    weights.write_text("retrained\n")
    _refused_before_any_step(genome, "checkpoint_md5.*genokeeper calibrate")


def test_run_refuses_without_calibration(genome: Genome) -> None:
    """Without a table the run aligns and measures QC, which it keeps, and refuses before
    calling."""
    shutil.rmtree(table_dir(genome.lab.paths.lab))
    with pytest.raises(
        RunRefused,
        match=r"80000 bases.* is not calibrated: run `genokeeper calibrate`$",
    ):
        _run_genome(genome)
    assert genome.deepvariant.calls == 0 and not genome.store.exists()
    write_calibration(genome.lab, genome.lab.paths.repo / "calibration-scratch")
    (layout(genome.lab.paths.lab)["truth"] / BENCH_BED).unlink()
    shutil.rmtree(genome.lab.paths.reports / "work" / "align")
    _refused_before_any_step(genome, "benchmark.*--with-calibration")


def test_open_cells_stale_is_not_a_refusal(genome: Genome) -> None:
    """HG002's cells measured under another reference are not used, and the run goes on
    recording why; current ones are opened beside HG003's table, haploid part first."""
    lab = genome.lab.paths.lab
    versions = genome.table.versions
    regions = {
        HAPLOID: [("chrX", 0, 1000)],
        ONLY: [("chr1", 0, 1000)],
        SHARED: [("chr1", 0, 10)],
    }
    stale = CalibrationTable(
        cells=genome.table.cells, versions={**versions, "reference_md5": "other"}
    )
    write_cells(cells_dir(lab), dict.fromkeys(regions, stale), regions)
    extra, reason = open_cells(lab, versions)
    assert extra == () and reason is not None and "reference_md5" in reason
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)
    assert inputs["calibration"]["hg002_cells"] == {"reason": reason}
    write_cells(cells_dir(lab), dict.fromkeys(regions, genome.table), regions)
    extra, reason = open_cells(lab, versions)
    assert reason is None and [part.haploid for part in extra] == [True, False]
    # samtools 1.25 writes what 1.24 does (`SAME_MEASURE`).
    older = CalibrationTable(
        cells=genome.table.cells, versions={**versions, "samtools": "1.24"}
    )
    write_cells(cells_dir(lab), dict.fromkeys(regions, older), regions)
    assert open_cells(lab, {**versions, "samtools": "1.25"})[1] is None
    write_cells(cells_dir(lab), dict.fromkeys(regions, genome.table), regions)
    assert extra[0].regions.flags_at("chrX", 500) and not extra[1].regions.flags_at(
        "chrX", 500
    )
    calibration = pipeline.open_calibration(lab, versions)
    assert calibration is not None and calibration.extra == extra
    assert calibration.record["hg002_cells"] == {
        part: {
            "path": str(cells_dir(lab) / part),
            "manifest_sha256": sha256_file(cells_dir(lab) / part / "manifest.json"),
            "regions_sha256": sha256_file(cells_dir(lab) / part / "regions.bed"),
        }
        for part in (HAPLOID, ONLY)
    }


def test_a_run_does_not_use_cells_cut_by_other_regions(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """What `calibrate` calls stale and a run can compute, a run does not grade with
    (BR-143): `[par]`, HG003's benchmark and HG002's alignment. The v5.0q files, which a run
    does not need, are not asked for."""
    lab = genome.lab.paths.lab
    write_record(
        lab,
        "pcrfree",
        Record(
            cram="x",
            key="k",
            metrics={},
            gvcf=None,
            reference_sha256=None,
            accepted=True,
            snp_f1=None,
            replaced=None,
        ),
    )
    regions = {part: [("chr1", 0, 1000)] for part in (HAPLOID, ONLY, SHARED)}
    current = {
        "pcrfree": "k",
        "par": json.dumps(load_grading().par, sort_keys=True),
        "hg003_benchmark": sha256_file(layout(lab)["truth"] / BENCH_BED),
        "v5_truth": "not asked for",
    }
    for other in (None, "pcrfree", "par", "hg003_benchmark"):
        recorded = current if other is None else {**current, other: "earlier"}
        write_calibration_table(
            lab,
            "hg002_cells",
            lambda s: write_cells(s, dict.fromkeys(regions, genome.table), regions),
            {**genome.table.versions, **recorded},
        )
        extra, reason = open_cells(lab, genome.table.versions)
        if other is None:
            assert reason is None and len(extra) == 2
        else:
            assert extra == ()
            assert reason == f"HG002 cells measured under other versions: {other}"
    # Made on Linux: not held to this Mac's own alignment of HG002, which it was not cut from.
    monkeypatch.setattr(containers, "AMD64", True)
    write_calibration_table(
        lab,
        "hg002_cells",
        lambda s: write_cells(s, dict.fromkeys(regions, genome.table), regions),
        {**genome.table.versions, **current, "pcrfree": "Linux's"},
    )
    monkeypatch.setattr(containers, "AMD64", False)
    extra, reason = open_cells(lab, genome.table.versions)
    assert reason is None and len(extra) == 2


def test_a_run_far_from_the_calibration_s_depth_says_so_once(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """In the run's tools, by every table the run graded with, and on no call."""
    lab = genome.lab.paths.lab
    ours = 2 * 400 * READ
    monkeypatch.setattr(pipeline, "other_depth", lambda o, m: f"{o:.0f} vs {sorted(m)}")
    for name, bases in (("small_variants", ours), ("deletions", 2 * ours)):
        (tables.folder(lab, name) / tables.BASES).write_text(json.dumps({"x": bases}))
    (stale := tables.folder(lab, "ancestry_fine")).mkdir(parents=True)
    (stale / tables.BASES).write_text(json.dumps({"x": 7}))  # a table no run opened
    run_id = _run_genome(genome)
    assert _tools(genome, run_id)["other_depth"] == f"{ours} vs {[ours, 2 * ours]}"
    with connect(genome.store) as con:
        said = con.execute("SELECT warnings FROM call WHERE run_id = ?", [run_id])
        assert not any(
            "another depth" in w for (ws,) in said.fetchall() for w in ws or []
        )
    monkeypatch.setattr(pipeline, "other_depth", lambda _o, _m: None)
    assert "other_depth" not in _tools(genome, _run_genome(genome))


def test_hg002_cells_stale_when_their_regions_change(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The cells' regions come from `[par]`, HG003's benchmark and v5.0q's truth: an edit
    to any of them stales the `hg002_cells` table."""
    lab = genome.lab.paths.lab
    vcf, v5 = calibrate_build.hg002_truth(lab)
    vcf.parent.mkdir(parents=True, exist_ok=True)
    for path in (vcf, v5):
        path.write_text("chr1\t0\t10\n")
    hg003 = layout(lab)["truth"] / BENCH_BED
    g = load_grading()
    edits = {
        "par": lambda: monkeypatch.setattr(
            calibrate_build,
            "load_grading",
            lambda: replace(g, par={**g.par, "chrX": [(1, 2)]}),
        ),
        "hg003_benchmark": lambda: hg003.write_text(hg003.read_text() + "chr2\t0\t5\n"),
        "v5_truth": lambda: vcf.write_text("chr1\t0\t11\n"),
        "v5_benchmark": lambda: v5.write_text("chr1\t0\t12\n"),
    }
    for key, edit in edits.items():
        versions = calibrate_build.hg002_cells_versions(lab)
        write_calibration_table(lab, "hg002_cells", lambda _: None, versions)
        assert isinstance(tables.open_table(lab, "hg002_cells"), tables.Current)
        edit()
        assert tables.open_table(lab, "hg002_cells") == tables.Stale(
            f"stale: {key} changed; run `genokeeper calibrate`"
        )


def test_small_variant_tables_stale_when_the_correct_copies_change(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """HG003's table is scored without the correct copies and HG002's cells take them
    in: another resource stales both."""
    lab = genome.lab.paths.lab
    vcf, v5 = calibrate_build.hg002_truth(lab)
    vcf.parent.mkdir(parents=True, exist_ok=True)
    for path in (vcf, v5):
        path.write_text("chr1\t0\t10\n")
    names = ("small_variants", "hg002_cells")
    for name in names:
        versions = tables.TABLES[name].versions(lab)
        write_calibration_table(lab, name, lambda _: None, versions)
        assert isinstance(tables.open_table(lab, name), tables.Current)
    other = tmp_path / "other.tsv"
    other.write_text("chrom\tstart\tend\n")
    monkeypatch.setattr(masking, "CORRECT_COPY_RESOURCE", other)
    for name in names:
        assert tables.open_table(lab, name) == tables.Stale(
            "stale: correct_copies changed; run `genokeeper calibrate`"
        )


def _write_hg002_cells(genome: Genome, table: CalibrationTable, v5_bed: str) -> None:
    """HG002's cells with v5.0q's benchmark `v5_bed`, each part holding `table`."""
    lab = genome.lab.paths.lab
    _, v5 = calibrate_build.hg002_truth(lab)
    v5.parent.mkdir(parents=True, exist_ok=True)
    v5.write_text(v5_bed)
    regions = lab_regions(lab)
    write_cells(cells_dir(lab), dict.fromkeys(regions, table), regions)


def test_a_site_on_a_correct_copy_is_rated_by_hg002_cells(genome: Genome) -> None:
    """HG003's table says nothing on a correct copy (chr21:44,095,806-44,253,497), though
    HG003's BED holds it: HG002's cell rates a site inside v5.0q, a site outside v5.0q is
    uncalibrated, and past the copy HG003's table still rates."""
    lab = genome.lab.paths.lab
    bench = layout(lab)["truth"] / BENCH_BED
    bench.write_text(bench.read_text() + "chr21\t44100000\t44300000\n")
    cell = CellKey("variant", "snv", "easy", 40)
    hg002 = CalibrationTable.from_counts(
        {(GENOTYPE, cell): Counts(7, 10_000, 3e5)}, genome.table.versions
    )
    _write_hg002_cells(genome, hg002, "chr21\t44100000\t44200000\n")
    calibration = pipeline.open_calibration(lab, genome.table.versions)
    assert calibration is not None and calibration.extra
    called = Called(
        gt="0/1",
        dosage="1",
        row_type=RowType.PASS,
        gq=45,
        dp=None,
        ad=None,
        vaf=None,
        warnings=(),
    )

    def grade(pos: int) -> Reliability:
        return grade_called(
            called,
            "chr21",
            pos,
            strata=StrataIndex({}),
            medians={},
            grading=load_grading(),
            indel=False,
            haploid=False,
            table=calibration.table,
            benchmark=calibration.benchmark,
            extra=calibration.extra,
        )

    in_v5 = grade(44_150_000)
    assert in_v5.p_wrong == 7 / 10_000 and OUTSIDE_CALIBRATED not in in_v5.warnings
    outside_v5 = grade(44_220_000)
    assert outside_v5.p_wrong is None and OUTSIDE_CALIBRATED in outside_v5.warnings
    past_the_copy = grade(44_260_000)
    assert past_the_copy.p_wrong == genome.table.rate_for(cell).rate


def test_gene_coverage_reads_the_benchmark_the_run_grades_with(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A gene on a correct copy is outside HG003's benchmark, and inside when HG002's cells
    are in use and v5.0q holds it."""
    one = {"GENEC": [Exon("GENEC", "NM_000001.1", 1, "chr1", 1000, 2000)]}
    monkeypatch.setattr(gene_coverage, "load_cds", lambda: one)
    monkeypatch.setattr(
        pipeline,
        "without_correct_copies",
        lambda bed: subtract(read_bed(bed), [("chr1", 0, 100_000)]),
    )

    def outside() -> float:
        run_id = _run_genome(genome)
        with connect(genome.store) as con:
            row = con.execute(
                "SELECT outside_benchmark FROM coverage WHERE run_id = ?", [run_id]
            ).fetchone()
        assert row is not None
        return row[0]

    assert outside() == 1.0
    _write_hg002_cells(genome, genome.table, "chr1\t0\t100000\n")
    assert outside() == 0.0


def test_coverage_runs_again_when_the_correct_copies_change(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """The coverage step's benchmark depends on the correct copies, so its key holds them:
    unchanged it is reused, and another resource (under a table measured on it) reads again."""
    lab = genome.lab.paths.lab
    one = {"GENEC": [Exon("GENEC", "NM_000001.1", 1, "chr1", 1000, 2000)]}
    monkeypatch.setattr(gene_coverage, "load_cds", lambda: one)

    def reused() -> bool:
        run_id = _run_genome(genome)
        with connect(genome.store) as con:
            return _inputs_json(con, run_id)["steps"]["coverage"]["reused"]

    assert not reused()
    assert reused()
    other = tmp_path / "other.tsv"
    other.write_text("chrom\tstart\tend\n")
    monkeypatch.setattr(masking, "CORRECT_COPY_RESOURCE", other)
    versions = {**genome.table.versions, "correct_copies": sha256_file(other)}
    table = CalibrationTable(cells=genome.table.cells, versions=versions)
    write_calibration_table(lab, "small_variants", table.write, versions)
    assert not reused()


def test_calibrate_refuses_hg002_cells_without_pcrfree_calls(
    genome: Genome,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """With the small-variant table current and no HG002 PCR-free calls, `genokeeper
    calibrate` skips HG002's cells with one line naming what is missing and the command
    that supplies it, and exits 2."""
    lab = genome.lab.paths.lab
    monkeypatch.setattr(
        tables,
        "TABLES",
        {name: tables.TABLES[name] for name in ("small_variants", "hg002_cells")},
    )
    assert tables.calibrate(lab, only=None, report=False, threads=2) == 2
    captured = capsys.readouterr()
    assert captured.out.splitlines() == ["small_variants: current"]
    (line,) = captured.err.strip().splitlines()
    assert line.startswith(
        "genokeeper calibrate: hg002_cells: HG002 cells not measured: "
    )
    assert line.endswith("`python -m genokeeper.calibrate.hg002 align pcrfree`")
    assert not cells_dir(lab).exists()


def test_the_readers_accept_the_tables_a_run_grades_with(genome: Genome) -> None:
    """`calibrate` builds again what these refuse, hours of work. (`ancestry_fine`'s own
    reader is tested in tests/test_closest.py.)"""
    lab = genome.lab.paths.lab
    write_slice3f(genome.lab)
    _write_hg002_cells(genome, genome.table, "chr1\t0\t100000\n")
    for name in calibrate_build.READERS.keys() - {"ancestry_fine"}:
        assert calibrate_build.READERS[name](tables.folder(lab, name))


def test_calibration_versions_come_from_the_pipeline(genome: Genome) -> None:
    """Each of the seven versions is read from what the run runs: the tools on PATH, the
    image digest and DeepVariant flags in the code, and the checkpoint's and reference's
    files on disk. The shard count is not among the flags: it follows the machine."""
    lab = genome.lab.paths.lab
    tool_versions = pipeline.genome_tool_versions()
    versions = pipeline.calibration_versions(
        lab, tools=tool_versions, identities=genome.lab.paths.repo / "ids.json"
    )
    checkpoint = checkpoint_path(lab)

    def md5(path: Path) -> str:
        return hashlib.md5(path.read_bytes()).hexdigest()

    assert versions == {
        "bwa": tool_versions["bwa"],
        "samtools": tool_versions["samtools"],
        "deepvariant_image": IMAGES["deepvariant"],
        "checkpoint_md5": ",".join(
            f"{name}:{md5(checkpoint.parent / name)}" for name in CHECKPOINT_FILES
        ),
        "make_examples_flags": " ".join(CALLING_FLAGS),
        "reference_md5": md5(genome.lab.fasta),
        "correct_copies": sha256_file(CORRECT_COPY_RESOURCE),
    }
    for shards in (1, 8):
        args = deepvariant_args(
            Path("x.cram"),
            genome.lab.fasta,
            Path("/out"),
            checkpoint=checkpoint,
            male=True,
            par_bed=Path("par.bed"),
            threads=shards,
        )
        assert set(CALLING_FLAGS) <= set(args)
    assert "num_shards" not in versions["make_examples_flags"]


def test_calibrate_writes_a_table_the_run_accepts(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """`genokeeper calibrate` downsamples HG003 to the target, with no run needed, runs it through the run's steps, checks its inferred sex is male, scores it and
    writes the table with the versions the run computes: a run then accepts it. Its
    downsampling, sex and scoring (rtg) are faked; their own tests run them for real."""
    lab = genome.lab.paths.lab
    shutil.rmtree(table_dir(lab))
    where = layout(lab)
    (where["truth"] / TRUTH_VCF).write_text("placeholder\n")
    where["sdf"].mkdir()
    rtg = rtg_path(lab)
    rtg.parent.mkdir(parents=True)
    rtg.write_text("placeholder\n")
    where["fastq"].mkdir(parents=True)  # HG003's full FASTQ, as the bootstrap puts it
    full = [
        Path(shutil.copy(fastq, where["fastq"] / fastq.name))
        for fastq in (genome.lab.fastq1, genome.lab.fastq2)
    ]
    bench = where["truth"] / BENCH_BED
    bench.write_text(bench.read_text() + "chr21\t44100000\t44300000\n")
    scored: list[Path] = []
    benches: list[list[tuple[str, int, int]]] = []
    targets: list[int] = []
    cell = CellKey("variant", "snv", "easy", 50)

    def count_cells(gvcf: Path, _truth: Path, bed: Path, **_kwargs: object) -> object:
        scored.append(gvcf)
        benches.append(read_bed(bed))
        return {"chr1": {("genotype", cell): Counts(2, 1000, 3e4)}}, {"snp": 0.9971}

    def downsample(*pair: Path, target_bases: int) -> tuple[Path, ...]:
        targets.append(target_bases)
        pair[2].mkdir(parents=True)
        return tuple(Path(shutil.copy(f, pair[2] / f.name)) for f in pair[:2])

    def failed(*_pair: Path, target_bases: int) -> tuple[Path, ...]:
        raise ValueError(f"cannot downsample 1 bases to {target_bases}")

    def refused(match: str) -> None:
        assert (
            cli.main(["calibrate", "--only", "small_variants", "--threads", "2"]) == 2
        )
        lines = capsys.readouterr().err.strip().splitlines()
        said = [x for x in lines if not x.startswith("genokeeper: ")]  # progress
        assert len(said) == 1 and not table_dir(lab).exists(), lines
        assert said[0].startswith("genokeeper calibrate: ")
        assert re.search(match, said[0]), said

    monkeypatch.setattr(calibrate_build, "count_cells", count_cells)
    monkeypatch.setattr(calibrate_build, "downsample", failed)
    monkeypatch.setattr(calibrate_build, "load_paths", lambda: genome.lab.paths)
    monkeypatch.setattr(calibrate_build, "load_grading", _grading)
    with pytest.raises(
        RunRefused, match="is not calibrated: run `genokeeper calibrate`"
    ):
        _run_genome(genome)
    refused("cannot downsample")
    assert all(f.is_file() for f in full)  # a failed downsample deletes nothing
    monkeypatch.setattr(calibrate_build, "downsample", downsample)
    monkeypatch.setattr(pipeline, "infer_sex_from_cram", lambda *_a, **_k: "female")
    refused("hg003's inferred sex is female, not male")
    # Both downsampled files landed: the full FASTQ is deleted, never read again.
    assert not any(f.exists() for f in full)
    assert genome.deepvariant.calls == 0
    shutil.rmtree(hg003_dir(lab) / "sex")
    monkeypatch.setattr(pipeline, "infer_sex_from_cram", lambda *_a, **_k: "male")
    assert (
        cli.main(
            ["calibrate", "--only", "small_variants", "--threads", "2", "--report"]
        )
        == 0
    )
    assert targets == [TARGET_BASES]  # once: a rerun reuses the downsampled pair
    out = capsys.readouterr().out
    assert f"calibration table: {table_dir(lab)}" in out
    assert "held out, odd chromosomes -> even chromosomes" in out
    assert "SNP F1 0.9971 (the part stops below 0.995)\n" in out
    # HG003 went through the run's own call step, under the calibration folder.
    (gvcf,) = scored
    assert gvcf.is_relative_to(lab / "calibration" / "hg003")
    assert genome.deepvariant.calls == 1
    # Its benchmark loses the correct copy (chr21:44,095,806-44,253,497), not just the mask.
    assert [i for i in benches[0] if i[0] == "chr21"] == [
        ("chr21", 44_253_497, 44_300_000)
    ]
    table = CalibrationTable.read(table_dir(lab))
    assert table.rate_for(cell).rate == 2 / 1000
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        row = _row(con, run_id, BRCA1_HET[0])
    assert row["p_wrong"] == 2 / 1000
    # Missing inputs refuse in one line, and write no table.
    shutil.rmtree(table_dir(lab))
    (where["truth"] / TRUTH_VCF).unlink()
    refused("--with-calibration")


def _hg003_record(genome: Genome, reference: str | None = None) -> Path:
    """The calibration inputs and an `hg003` record called on `reference` (default: this
    one); returns its gVCF."""
    lab = genome.lab.paths.lab
    shutil.rmtree(table_dir(lab))
    where = layout(lab)
    (where["truth"] / TRUTH_VCF).write_text("placeholder\n")
    where["sdf"].mkdir()
    rtg = rtg_path(lab)
    rtg.parent.mkdir(parents=True)
    rtg.write_text("placeholder\n")
    cram = hg003_dir(lab) / "align" / "k" / "sample.cram"
    # Where this pipeline's call step puts HG003's calls (BR-043: another folder means
    # another caller).
    fasta, checkpoint = pipeline.calling_inputs(lab)
    identities = calibrate_records.library_dir(lab, "hg003") / pipeline.IDENTITIES
    key = pipeline.call_key(
        "k",
        sha256_cached(fasta, identities),
        checkpoint,
        identities,
        "male",
        load_grading(),
    )
    gvcf = hg003_dir(lab) / "call" / key / "sample.g.vcf.gz"
    for p in (cram, gvcf):
        p.parent.mkdir(parents=True)
        p.write_bytes(b"")
    write_record(
        lab,
        "hg003",
        Record(
            cram=str(cram),
            key="k",
            metrics={"total_bases": 8e4},
            gvcf=str(gvcf),
            reference_sha256=reference or reference_sha256(lab),
            accepted=True,
            snp_f1=None,
            replaced=None,
        ),
    )
    return gvcf


def test_hg003_on_another_reference_refuses(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An `hg003` record on another reference belongs to `realign hg003`: `build_table`
    refuses naming it and aligns no pair, even one at the downsampled names."""
    _hg003_record(genome, reference="0" * 64)
    down = layout(genome.lab.paths.lab)["downsampled"]
    down.mkdir(parents=True, exist_ok=True)
    for name in ("x_1.fq.gz", "x_2.fq.gz"):
        (down / name).write_bytes(b"")

    def never(*_a: object, **_k: object) -> object:
        raise AssertionError("HG003 aligned outside realign")

    monkeypatch.setattr(calibrate_build, "run_sample", never)
    with pytest.raises(
        RunRefused,
        match=r"^HG003 is aligned on another reference; run"
        r" `python -m genokeeper\.calibrate\.hg002 realign hg003`$",
    ):
        calibrate_build.build_table(genome.lab.paths, grading=_grading(), threads=2)
    assert not table_dir(genome.lab.paths.lab).exists()


def test_hg003_scored_from_its_record(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A current `hg003` record (HG003 re-aligned from its CRAM and called) is scored from
    its gVCF: `build_table` runs no `run_sample` and reads no FASTQ."""
    lab = genome.lab.paths.lab
    gvcf = _hg003_record(genome)
    scored: list[Path] = []
    cell = CellKey("variant", "snv", "easy", 50)

    def count_cells(gvcf: Path, *_args: object, **_kwargs: object) -> object:
        scored.append(gvcf)
        return {"chr1": {("genotype", cell): Counts(2, 1000, 3e4)}}, {"snp": 0.9971}

    def never(*_a: object, **_k: object) -> object:
        raise AssertionError("HG003 aligned or downsampled again")

    monkeypatch.setattr(calibrate_build, "count_cells", count_cells)
    monkeypatch.setattr(calibrate_build, "run_sample", never)
    monkeypatch.setattr(calibrate_build, "downsample", never)
    table, _ = calibrate_build.build_table(
        genome.lab.paths, grading=_grading(), threads=2
    )
    assert scored == [gvcf]
    assert CalibrationTable.read(table_dir(lab)).rate_for(cell).rate == 2 / 1000
    assert table.rate_for(cell).rate == 2 / 1000


def test_a_library_called_by_another_caller_is_not_read(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """BR-043 for the tables that read a library's gVCF through `read_called` (HG002
    PCR-free's cells, the foundation, HG003): one from another caller is refused, naming
    the command that calls it again."""
    lab = genome.lab.paths.lab
    gvcf = _hg003_record(genome)
    assert calibrate_records.read_called(lab, "hg003") == gvcf
    monkeypatch.setitem(
        pipeline.IMAGES, "deepvariant", "other/deepvariant@sha256:" + "0" * 64
    )
    with pytest.raises(RunRefused, match=r"another caller .*BR-043.*recall hg003"):
        calibrate_records.read_called(lab, "hg003")


def test_hg003_called_by_another_caller_is_refused_naming_recall(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """BR-043: after the DeepVariant image changed, HG003's recorded gVCF is not scored, and
    the build names the command that calls its alignment again."""
    lab = genome.lab.paths.lab
    _hg003_record(genome)
    monkeypatch.setitem(
        pipeline.IMAGES, "deepvariant", "other/deepvariant@sha256:" + "0" * 64
    )

    def never(*_a: object, **_k: object) -> object:
        raise AssertionError("a gVCF from another caller was scored")

    monkeypatch.setattr(calibrate_build, "count_cells", never)
    monkeypatch.setattr(calibrate_build, "run_sample", never)
    with pytest.raises(RunRefused, match="another caller.*hg002 recall hg003"):
        calibrate_build.build_table(genome.lab.paths, grading=_grading(), threads=2)
    assert calibrate_records.caller_mark(lab, ["hg003", "pcr"]) == {
        "hg003:called_by": "another caller"
    }
    monkeypatch.undo()
    assert calibrate_records.caller_mark(lab, ["hg003"]) == {}


@pytest.mark.parametrize(
    "content",
    [
        None,
        '"GENE SYMBOL","MOI"\n"OTC","XL"\n',
        # A field over the csv module's limit raises csv.Error, not ValueError.
        f'"FILE CREATED: 2026-10-18"\n"{"x" * 200_000}"\n',
    ],
    ids=["absent", "no classification column", "csv error"],
)
def test_missing_or_unreadable_gene_validity_refuses_before_any_step(
    genome: Genome, content: str | None
) -> None:
    if content is None:
        genome.lab.gene_validity.unlink()
    else:
        genome.lab.gene_validity.write_text(content)
    with pytest.raises(RunRefused, match="gene-validity.csv"):
        _run_genome(genome)
    assert not (genome.lab.paths.reports / "work" / "align").exists()
    assert not genome.store.exists()


def test_missing_tool_refuses(
    genome: Genome, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("PATH", str(tmp_path / "no-tools"))
    with pytest.raises(RunRefused, match="bcftools"):
        _run_genome(genome)


def test_a_call_mismatch_rolls_the_run_back(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    # A writer that broke the one-call-per-vid rule: every call the source writes is
    # unknown while its statements keep their grades.
    call_row = panel_source.call_row

    def unknown(run_id: str, vid: str, called: Any, reliability: Any) -> Any:
        return call_row(run_id, vid, replace(called, dosage="unknown"), reliability)

    monkeypatch.setattr(panel_source, "call_row", unknown)
    with pytest.raises(pipeline.CallMismatch, match=MISMATCH):
        _run_genome(genome)
    assert _counts(genome.store) == dict.fromkeys(TABLES, (0,))


def test_interrupted_run_leaves_no_rows(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    def boom(*_args: object, **_kwargs: object) -> None:
        raise RuntimeError("injected after the rows")

    # Runs after every row of the run is written.
    monkeypatch.setattr(pipeline, "check_calls", boom)
    with pytest.raises(RuntimeError, match="injected"):
        _run_genome(genome)
    assert _counts(genome.store) == dict.fromkeys(TABLES, (0,))
    assert not (genome.lab.paths.reports / "snapshots").exists()


def test_a_run_exports_an_earlier_runs_snapshot_a_failed_export_left_out(
    genome: Genome,
) -> None:
    snapshots = genome.lab.paths.reports / "snapshots"
    first = _run_genome(genome)
    shutil.rmtree(snapshots / first)  # as an export that failed after the commit
    second = _run_genome(genome)
    assert {p.name for p in snapshots.iterdir()} == {first, second}


def test_a_held_lock_refuses_and_a_run_removes_a_killed_runs_rows(
    genome: Genome,
) -> None:
    # A SIGKILL mid-flush leaves the user's rows as JSONL; the next run, holding the lock,
    # removes them, and a refused run (another holds the lock) touches nothing.
    work = genome.lab.paths.reports / "work"
    stale = work / ".store-rows-killed"
    stale.mkdir(parents=True)
    (stale / "call.jsonl").write_text('{"dosage": "1"}\n')
    with (work / ".run.lock").open("w") as held:
        fcntl.flock(held, fcntl.LOCK_EX | fcntl.LOCK_NB)
        with pytest.raises(RunRefused, match="another run is under way"):
            _run_genome(genome)
    assert (stale / "call.jsonl").exists()
    assert not genome.store.exists()
    _run_genome(genome)  # released: the next run goes ahead
    assert not stale.exists()
    assert list(work.glob(".store-rows-*")) == []


@pytest.mark.parametrize("offset", [1, -1])
def test_a_store_of_another_schema_version_refuses_before_any_step(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, offset: int
) -> None:
    with connect(genome.store) as con:
        con.execute("UPDATE meta SET schema_version = schema_version + ?", [offset])
    before = genome.store.read_bytes()

    def no_step(*_args: object, **_kwargs: object) -> None:
        raise AssertionError("a step ran before the store was checked")

    monkeypatch.setattr(pipeline, "_check_genome_tools", no_step)
    monkeypatch.setattr(pipeline, "_cached", no_step)
    with pytest.raises(RunRefused, match="schema version"):
        _run_genome(genome)
    assert not any((genome.lab.paths.reports / "work").glob("*/*"))
    assert genome.store.read_bytes() == before


# --- the command line ---------------------------------------------------------------------


def _cli(genome: Genome, monkeypatch: pytest.MonkeyPatch) -> list[str]:
    """`genokeeper run`'s arguments, its paths and grading the mini lab's; the FASTQ pair,
    ClinGen, CGD and the FAF table are found where the bootstrap puts them."""
    monkeypatch.setattr(pipeline, "load_paths", lambda: genome.lab.paths)
    monkeypatch.setattr(pipeline, "load_grading", _grading)
    return ["run", "--clinvar38", str(genome.clinvar38), "--sex", "male"] + [
        "--threads",
        "2",
    ]


def test_cli_prints_the_run_and_its_accounting(
    genome: Genome,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    args = _cli(genome, monkeypatch)
    umask = os.umask(0o022)
    os.umask(umask)
    assert cli.main(args) == 0
    assert os.umask(umask) == umask  # restored for the caller
    out = capsys.readouterr().out
    with connect(genome.store) as con:
        row = con.execute("SELECT run_id FROM run").fetchone()
        counts = con.execute(
            "SELECT input_rows, findings, watch, non_findings, unassessed FROM accounting"
            " WHERE tool = 'clinvar'"
        ).fetchone()
    assert row is not None and counts is not None
    with connect(genome.store) as con:
        inputs = _inputs_json(con, row[0])
    assert f"run {row[0]}" in out
    # The unassessed count sits beside the others.
    assert "tool\tinput_rows\tfindings\twatch\tnon_findings\tunassessed\tdropped" in out
    assert f"clinvar\t{'\t'.join(map(str, counts))}\t" in out
    assert "\npharmcat\t" in out and "\npharmgkb\t" in out
    report = Path(inputs["steps"]["pharmcat"]["path"]).with_suffix(".html")
    assert out.count(f"PharmCAT report: {report}\n") == 1
    # The report's path holds a step key (hex), not the user's data.
    out = out.replace(str(report), "")
    assert "QC: " in out and "mean_depth" in out
    faf = FafTable.open(faf_folder(genome.lab.paths.lab)).describe()
    assert out.count(f"population frequency: {faf}\n") == 1
    # Everything the run wrote is the user's alone.
    written = [genome.lab.paths.reports, *genome.lab.paths.reports.rglob("*")]
    assert {oct(p.stat().st_mode & 0o077) for p in written if not p.is_symlink()} == {
        "0o0"
    }
    # Counts only: no genotype or position of the user's.
    assert "0/1" not in out
    assert str(BRCA1_HET[1]) not in out


@pytest.mark.parametrize(
    ("what", "message"),
    [
        ("tool", "bcftools is not on PATH"),
        ("gene validity", "gene-validity.csv"),
        ("faf table", "--with-gnomad"),
        ("calibration table", "genokeeper calibrate"),
        ("pharmgkb", "ClinPGx clinical annotations"),
        ("older store", "move it aside and rerun `genokeeper run`"),
    ],
)
def test_cli_exits_2(
    genome: Genome,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    what: str,
    message: str,
) -> None:
    args = _cli(genome, monkeypatch)
    before = None
    if what == "tool":
        monkeypatch.setenv("PATH", str(tmp_path / "no-tools"))
    elif what == "gene validity":
        genome.lab.gene_validity.unlink()
    elif what == "faf table":
        (faf_folder(genome.lab.paths.lab) / "faf-chr22.parquet").unlink()
    elif what == "calibration table":
        (table_dir(genome.lab.paths.lab) / "cells.tsv").unlink()
    elif what == "pharmgkb":
        shutil.rmtree(genome.lab.paths.lab / "pharmgkb")
    else:
        with connect(genome.store) as con:
            con.execute("UPDATE meta SET schema_version = schema_version - 1")
        before = genome.store.read_bytes()
    assert cli.main(args) == 2
    err = capsys.readouterr().err
    assert err.startswith("genokeeper run: ")
    assert message in err
    assert len(err.strip().splitlines()) == 1
    if before is None:
        assert not genome.store.exists()
    else:
        assert genome.store.read_bytes() == before  # refused untouched


def test_a_store_another_process_holds_refuses_in_one_line(
    genome: Genome,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    args = _cli(genome, monkeypatch)
    genome.store.parent.mkdir(parents=True)
    duckdb.connect(str(genome.store)).close()
    hold = "import duckdb, sys, time; c = duckdb.connect(sys.argv[1]); print('held', flush=True); time.sleep(60)"
    holder = subprocess.Popen(
        [sys.executable, "-c", hold, str(genome.store)],
        stdout=subprocess.PIPE,
        text=True,
    )
    try:
        assert holder.stdout is not None and holder.stdout.readline() == "held\n"
        assert cli.main(args) == 2
    finally:
        holder.kill()
        holder.wait()
    err = capsys.readouterr().err
    assert err.startswith("genokeeper run: ")
    assert "in use" in err
    assert len(err.strip().splitlines()) == 1


def test_inferred_sex_is_worded_as_the_x_copy_count(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """The run's sex is the X copy count's, never chrY's: in the run record and in
    `--sex`'s help."""
    monkeypatch.setattr(pipeline, "infer_sex_from_cram", lambda *_a, **_k: "male")
    run_id = _run_genome(genome, sex=None)
    with connect(genome.store) as con:
        decided_by = _inputs_json(con, run_id)["sex"]["decided_by"]
    assert decided_by.startswith("X copy count") and "chrY" not in decided_by
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(["run", "--help"])
    shown = " ".join(capsys.readouterr().out.split())
    start = shown.rindex("--sex")  # its help, after the usage line
    sex = shown[start : shown.index("--threads", start)]
    assert "X copy count" in sex and "chrY" not in sex


def test_run_command_takes_the_one_fastq_pair(tmp_path: Path) -> None:
    raw = tmp_path / "raw"
    raw.mkdir()
    (raw / "x_1.fq.gz").write_bytes(b"")
    with pytest.raises(RunRefused, match="expected two FASTQ.*--fastq1"):
        pipeline.fastq_pair(raw)
    (raw / "x_2.fq.gz").write_bytes(b"")
    assert pipeline.fastq_pair(raw) == (raw / "x_1.fq.gz", raw / "x_2.fq.gz")
    args = cli.build_parser().parse_args(["run", "--sex", "male", "--threads", "4"])
    assert args.handler is pipeline._genome_command
    assert (args.sex, args.threads, args.fastq1) == ("male", 4, None)


def test_fastq_hash_cached_by_inode(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A FASTQ is identified by its full sha256, computed again only when its path, size,
    mtime or inode changed."""
    fastq = tmp_path / "reads_1.fq.gz"
    fastq.write_bytes(b"@r1\nACGT\n+\nIIII\n")
    cache = tmp_path / "work" / "identities.json"
    real = checksum.sha256_file
    hashed: list[Path] = []

    def counting(path: Path) -> str:
        hashed.append(path)
        return real(path)

    monkeypatch.setattr(checksum, "sha256_file", counting)
    first = sha256_cached(fastq, cache)
    assert first == real(fastq) and len(hashed) == 1
    assert sha256_cached(fastq, cache) == first and len(hashed) == 1

    # Another file of the same size and mtime moved in over it: a new inode.
    before = fastq.stat()
    other = tmp_path / "other.fq.gz"
    other.write_bytes(b"@r1\nTTTT\n+\nIIII\n")
    os.utime(other, ns=(before.st_atime_ns, before.st_mtime_ns))
    os.replace(other, fastq)
    assert fastq.stat().st_ino != before.st_ino
    assert fastq.stat().st_mtime_ns == before.st_mtime_ns
    second = sha256_cached(fastq, cache)
    assert second == real(fastq) != first and len(hashed) == 2

    # Rewritten in place: the same inode, another mtime.
    fastq.write_bytes(b"@r1\nGGGG\n+\nIIII\n")
    os.utime(fastq, ns=(before.st_atime_ns, before.st_mtime_ns + 10**9))
    assert sha256_cached(fastq, cache) == real(fastq) and len(hashed) == 3
    # The cache holds file metadata and digests only.
    entry = json.loads(cache.read_text())[str(fastq.resolve())]
    assert set(entry) == {"size", "mtime_ns", "inode", "sha256"}


# --- slice 3c: identity, coverage, dosage, the allele-fraction guard -------------------------

# The one GWAS SNP of the mini lab both sides can hold: rs20070 in the reference block (two
# reference copies, not A/T or C/G); rs6000 has no call.
IDENTITY_POS = 20070
NOT_DELIVERED = "no delivered genotype file in data/raw"


def _deliver(g: Genome, genotype: str, name: str = "genome.txt") -> Path:
    return write_delivered(
        g.lab.paths.raw / name, [(f"rs{IDENTITY_POS}", "1", IDENTITY_POS, genotype)]
    )


def _reference_pair(g: Genome) -> tuple[str, str]:
    ref = genome_bases(g.lab.fasta, "chr1", IDENTITY_POS)
    return ref, _alt(ref)


def _min_compared(n: int) -> Grading:
    g = _grading()
    return replace(g, identity=replace(g.identity, min_compared=n))


def test_identity_refuses_a_mismatched_delivery(genome: Genome) -> None:
    """A delivered file whose genotypes oppose the run's calls refuses before the claims
    step, and nothing reaches the store."""
    _, alt = _reference_pair(genome)
    delivered = _deliver(genome, alt * 2)
    with pytest.raises(RunRefused, match="does not match the delivered genotypes"):
        _run_genome(genome, grading=_min_compared(1), delivered=delivered)
    assert not (genome.lab.paths.reports / "work" / "claims").exists()
    assert not genome.store.exists()


def test_identity_recorded_when_matched(genome: Genome) -> None:
    ref, _ = _reference_pair(genome)
    delivered = _deliver(genome, ref * 2)
    run_id = _run_genome(genome, grading=_min_compared(1), delivered=delivered)
    assert _tools(genome, run_id)["identity"] == (
        f"{IDENTITY_TOOL}: 1 SNPs, concordance 1.0000"
    )
    with connect(genome.store) as con:
        identity = _inputs_json(con, run_id)["identity"]
    skipped = identity.pop("skipped")
    assert sum(skipped.values()) == 1  # rs6000
    assert identity == {
        "path": str(delivered),
        "sha256": sha256_file(delivered),
        "verdict": "matched",
        "compared": 1,
        "concordant": 1,
        "reason": None,
    }


def test_identity_not_checked_without_a_file(genome: Genome) -> None:
    run_id = _run_genome(genome)
    assert _tools(genome, run_id)["identity"] == (
        f"{IDENTITY_TOOL}: not checked: {NOT_DELIVERED}"
    )
    with connect(genome.store) as con:
        identity = _inputs_json(con, run_id)["identity"]
    assert identity == {"verdict": "not checked", "reason": NOT_DELIVERED}


def test_identity_not_checked_below_min_compared(genome: Genome) -> None:
    """A matching file at the shipped `min_compared`, which the mini lab cannot reach: not
    checked, and the run completes."""
    assert load_grading().identity.min_compared == 1000
    ref, _ = _reference_pair(genome)
    run_id = _run_genome(genome, delivered=_deliver(genome, ref * 2))
    assert _tools(genome, run_id)["identity"].startswith(
        f"{IDENTITY_TOOL}: not checked: too few common SNPs"
    )


def test_two_delivered_files_refuse(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    ref, _ = _reference_pair(genome)
    _deliver(genome, ref * 2, "one.txt")
    _deliver(genome, ref * 2, "two.txt")
    monkeypatch.setattr(pipeline, "load_paths", lambda: genome.lab.paths)
    args = cli.build_parser().parse_args(["run"])
    assert args.genotypes is None
    assert pipeline._genome(args) == 2  # pyright: ignore[reportPrivateUsage]
    err = capsys.readouterr().err
    assert "--genotypes" in err and err.count("\n") == 1
    assert not genome.store.exists()


def test_genotypes_names_the_delivered_file(genome: Genome) -> None:
    args = cli.build_parser().parse_args(["run", "--genotypes", "/x/genome.txt"])
    assert args.genotypes == Path("/x/genome.txt")


def test_foundation_steps_write_coverage_and_dosage(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """One gene's CDS on mini chr1 [1000, 2000) is one coverage row of 1,004 bases (its
    2 bp margins); without a foundation table the dosage statement is unassessed."""
    one = {"GENEC": [Exon("GENEC", "NM_000001.1", 1, "chr1", 1000, 2000)]}
    monkeypatch.setattr(gene_coverage, "load_cds", lambda: one)
    run_id = _run_genome(genome)  # no HG002 record and no foundation table
    with connect(genome.store) as con:
        rows = con.execute(
            "SELECT gene, bases, owner, reliable FROM coverage WHERE run_id = ?",
            [run_id],
        ).fetchall()
        inputs = _inputs_json(con, run_id)
    assert rows == [("GENEC", 1004, None, False)]  # about 3x: below 20x
    dosage = _statements(genome, run_id)[DOSAGE_STATEMENT]
    assert (dosage["kind"], dosage["reason"]) == ("unassessed", NOT_CALIBRATED)
    assert inputs["coverage"] == {} and inputs["dosage"] == {}
    assert not inputs["steps"]["coverage"]["reused"]


def test_male_x_linked_gene_measured_per_copy(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A male run measures a chrX non-PAR gene at `min_depth_per_copy` x 1 and an
    autosomal one at x 2: one mosdepth call per expected copy count."""
    one = {
        "GENEC": [Exon("GENEC", "NM_000001.1", 1, "chr1", 1000, 2000)],
        "GENEXL": [Exon("GENEXL", "NM_000003.1", 1, "chrX", 1000, 2000)],
    }
    monkeypatch.setattr(gene_coverage, "load_cds", lambda: one)
    measured: dict[str, int | None] = {}
    real = pipeline.mosdepth

    def spy(
        cram: Path, fasta: Path, regions: Path, prefix: Path, **kw: Any
    ) -> dict[str, tuple[float, float]]:
        for line in regions.read_text().splitlines():
            measured[line.split("\t")[3]] = kw["thresholds"]
        return real(cram, fasta, regions, prefix, **kw)

    monkeypatch.setattr(pipeline, "mosdepth", spy)
    _run_genome(genome, sex="male")
    per_copy = load_grading().coverage.min_depth_per_copy
    assert measured == {"GENEC": per_copy * 2, "GENEXL": per_copy}


def test_dosage_follows_the_foundation_table(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A current `foundation` table grades the dosage; after `[dosage] tolerance` changes,
    which stales the table, the statement is unassessed with the table's own reason."""
    lab = genome.lab.paths.lab
    versions = calibrate_foundation.foundation_versions(lab)
    write_calibration_table(lab, "foundation", lambda _: None, versions)
    dosage = _statements(genome, _run_genome(genome))[DOSAGE_STATEMENT]
    assert dosage["kind"] != "unassessed"
    g = load_grading()
    edited = replace(g, dosage=replace(g.dosage, tolerance=0.14))
    monkeypatch.setattr(calibrate_foundation, "load_grading", lambda: edited)
    run_id = _run_genome(genome, grading=replace(edited, qc=MINI_QC))
    dosage = _statements(genome, run_id)[DOSAGE_STATEMENT]
    assert (dosage["kind"], dosage["reason"]) == (
        "unassessed",
        "stale: dosage changed; run `genokeeper calibrate`",
    )


def test_a_failed_dosage_step_leaves_the_statement_unassessed(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    def failing(*_a: Any, **_k: Any) -> tuple[float, float]:
        raise tools.ToolFailed(1, ["mosdepth"], "", "boom")

    monkeypatch.setattr(pipeline, "measure_ratios", failing)
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)
    assert "dosage" not in inputs["steps"]
    assert inputs["dosage"] == {"failed": "exit 1: boom"}
    dosage = _statements(genome, run_id)[DOSAGE_STATEMENT]
    assert dosage["kind"] == "unassessed" and "boom" in dosage["reason"]


def test_guarded_call_in_the_store(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A ClinVar-claimed heterozygote at VAF 0.2 inside a clonal gene's span: level low,
    the clonal warning."""
    monkeypatch.setattr(
        clonal,
        "load_spans",
        lambda: {
            gene: Span(gene, "NM_000002.1", "chr1", 900, 1100)
            for gene in load_grading().af_guard.clonal_genes
        },
    )
    pos = BRCA1_HET[1]
    low = genome_variant(
        genome.lab.fasta,
        "chr1",
        pos,
        [_alt(genome_bases(genome.lab.fasta, "chr1", pos))],
        gt="0/1",
        gq=50,
        ad=[24, 6],
    )
    records = genome.deepvariant.records
    records[:] = [low if r.split("\t")[1] == str(pos) else r for r in records]
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        row = _row(con, run_id, BRCA1_HET[0])
    assert row["level"] == "low"
    assert AF_CLONAL in row["warnings"]


def test_tools_record_the_reference(genome: Genome) -> None:
    run_id = _run_genome(genome)
    assert _tools(genome, run_id)["reference"] == MASKED_REFERENCE


def test_sex_step_key_holds_the_dosage_tolerance(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`sex_from_ratios` reads `[dosage] tolerance`: a changed tolerance rebuilds the sex
    step."""
    built: list[float] = []

    def infer(*_a: Any, grading: Grading, **_k: Any) -> str:
        built.append(grading.dosage.tolerance)
        return "male"

    monkeypatch.setattr(pipeline, "infer_sex_from_cram", infer)
    work = genome.lab.paths.reports / "work"
    aligned = pipeline._Step(key="k", path=work / "x.cram", reused=False)  # pyright: ignore[reportPrivateUsage]
    g = _grading()

    def step(grading: Grading) -> bool:
        return pipeline.sex_step(
            work,
            aligned=aligned,
            fasta=genome.lab.fasta,
            lab=genome.lab.paths.lab,
            versions={"mosdepth": "0.3"},
            grading=grading,
            threads=1,
        ).reused

    assert not step(g) and step(g)
    wider = replace(g, dosage=replace(g.dosage, tolerance=g.dosage.tolerance + 0.05))
    assert not step(wider)
    assert built == [g.dosage.tolerance, wider.dosage.tolerance]


# --- slice 3f: the typing sources, chrM, GenCC ----------------------------------------------

SLICE3F_TOOLS = (
    "hla",
    "mitomap",
    "hhv6",
    "roh",
    "rbceq2",
    "ancestry",
    "traits",
    "pharmgkb_research",
)
# The statements a slice 3f table gates, by prefix (`ancestry:similarity` aside, ruling
# R23); those of them that are never assessed carry their own reason.
GATED = ("hla:", "hhv6:", "roh:", "bloodgroup:", "ancestry:a", "ancestry:n")
NEVER_ASSESSED = {
    "hla:KIR": KIR_REASON,
    "bloodgroup:RH": RH_REASON,
    "bloodgroup:MNS": MNS_REASON,
    "bloodgroup:HPA": HPA_REASON,
}
GENCC_DATE = "20261025"
NO_GENCC = {"present": False, "reason": "no GenCC download: run scripts/bootstrap.sh"}
# The six DQ tag SNPs moved into the gVCF's reference block (the mini lab has no chr6):
# each called 0/0 there.
MINI_TAGS = tuple(range(BLOCK[0] + 11, BLOCK[0] + 17))


def _write_gencc(g: Genome, rows: list[tuple[str, str, str]]) -> Path:
    """A GenCC export of (gene, disease, classification title) rows in the lab."""
    path = g.lab.paths.lab / "gencc" / GENCC_DATE / GENCC_FILE
    path.parent.mkdir(parents=True)
    head = "gene_symbol\tdisease_curie\tclassification_title\tsubmitted_run_date\n"
    path.write_text(head + "".join(f"{r}\t{d}\t{t}\t2026-10-25\n" for r, d, t in rows))
    return path


def _mitomap(pos: int) -> Any:
    return next(v for v in load_mitomap() if v.pos == pos)


def _chrm_call(g: Genome, level: float, reference: float | None = None) -> None:
    """mutserve's calls: the ClinVar chrM claim's allele at `level` and, with `reference`,
    the second chrM claim's allele at that level; the mito step built again."""
    calls = []
    for claim, at in ((CHRM_CLAIM, level), (CHRM_REFERENCE, reference)):
        if at is not None:
            ref = genome_bases(g.lab.fasta, "chrM", claim[1])
            calls.append((claim[1], ref, _alt(ref), at))
    g.mutserve.calls = calls
    shutil.rmtree(g.lab.paths.reports / "work" / "mito", ignore_errors=True)


def _call_of(g: Genome, run_id: str, vid: str) -> dict[str, Any]:
    with connect(g.store) as con:
        cursor = con.execute(
            "SELECT dosage, vaf, warnings FROM call WHERE run_id = ? AND vid = ?",
            [run_id, vid],
        )
        row = cursor.fetchone()
        assert row is not None, f"no call at {vid}"
        return dict(zip([d[0] for d in cursor.description], row, strict=True))


def _flagged(rows: dict[str, dict[str, Any]]) -> set[str]:
    return {sid for sid, r in rows.items() if r["exclusion"]}


def test_an_untrusted_ugt1a1_call_goes_to_the_gene_result(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The run hands `PgxSource` the calls its gate left out (`test_pgx_grading` has the
    entry; no UGT1A1*28 position sits on the mini contigs, so the calls are stood in for)."""
    call = {"alt": "CATAT", "gt": "0/1", "dosage": "1", "level": "low"}
    given: list[dict[str, Any]] = []
    real = pipeline.PgxSource

    def source(**fields: Any) -> Any:
        given.append(fields)
        return real(**fields)

    monkeypatch.setattr(pipeline, "ugt1a1_read", lambda _: [call])
    monkeypatch.setattr(pipeline, "PgxSource", source)
    _run_genome(genome)
    assert [(g["ugt1a1_unread"], g["ugt1a1_calls"]) for g in given] == [(True, [call])]


def test_the_run_reads_gilbert_from_pharmcats_result(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The mini report has no UGT1A1: two reduced copies are stood in for; one of two would
    be unassessed, for the shipped lab has no table that trusts UGT1A1*28."""
    real = pipeline.parse_report
    found = {
        phenotype: GeneResult("UGT1A1", "x/y", phenotype, None, "MATCHER", (), ())
        for phenotype in ("Poor Metabolizer", "Normal Metabolizer")
    }
    kinds = {}
    for phenotype, result in found.items():
        monkeypatch.setattr(
            pipeline, "parse_report", lambda path, r=result: [*real(path), r]
        )
        row = _statements(genome, _run_genome(genome))["trait:Gilbert"]
        kinds[phenotype] = (row["kind"], json.loads(row["claim"])["result"])
    assert kinds == {
        "Poor Metabolizer": ("finding", 2),
        "Normal Metabolizer": ("unassessed", None),
    }


def test_uncalibrated_slice3f_unassessed(genome: Genome) -> None:
    """Without a slice 3f table the run finishes and no typing tool runs: every statement
    the table gates is unassessed with 3c's reason (KIR, RH, MNS and the platelet antigens
    with their own), PharmCAT is given no phase and UGT1A1*28 is not trusted. The ungated
    ones are written as without 3f's calibration: the traits, MITOMAP's and every chrM
    call at the config's floor, the scores' deciles and Z_norm2, GenCC's validity, the
    level-3 annotations as research, the G6PD gap; nothing is flagged an exclusion."""
    m591, m616 = _mitomap(591), _mitomap(616)
    genome.mutserve.calls = [
        *genome.mutserve.calls,
        (m591.pos, m591.ref, m591.alt, 0.06),
        (m616.pos, m616.ref, m616.alt, 0.15),
    ]
    _write_gencc(genome, [("GENEY", "MONDO:0000002", "Limited")])

    def labels(pos: int) -> tuple[str, ...]:
        ref = genome_bases(genome.lab.fasta, "chr1", pos)
        return (ref + ref, ref + _alt(ref), _alt(ref) * 2)

    write_annotations(
        genome.lab.paths.lab / "pharmgkb" / "20250706" / PHARMGKB_DOWNLOADS[0],
        [
            Ann(
                "801",
                "rs8001",
                "TNF",
                "3",
                labels(BRCA1_HET[1]),
                worse=labels(BRCA1_HET[1])[1:],
            ),
            Ann(
                "802",
                "rs8010",
                "CYP2C19",
                "1B",
                labels(DRUG[1]),
                drugs="clopidogrel",
            ),
            Ann(
                "803",
                "rs8010",
                "XRCC1",
                "3",
                labels(DRUG[1]),
                worse=labels(DRUG[1])[1:],
            ),
        ],
    )
    ref = genome_bases(genome.lab.fasta, "chr1", DRUG[1])
    pgsc.panel_pvar(genome.lab.paths.lab).write_bytes(
        zstd.compress(
            "#CHROM\tPOS\tID\tREF\tALT\tFILTER\tINFO\n"
            f"1\t{DRUG[1]}\tv\t{ref}\t{_alt(ref)}\tPASS\tAF=0.5\n".encode()
        )
    )
    run_id = _run_genome(genome)
    rows = _statements(genome, run_id)
    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)

    gated = {sid: r for sid, r in rows.items() if sid.startswith(GATED)}
    assert len(gated) == 14 + 3 + 1 + 1 + 45 + 3 + 2
    assert rows["ancestry:similarity"]["reason"] != NOT_CALIBRATED
    for sid, row in gated.items():
        assert (sid, row["kind"]) == (sid, "unassessed")
        assert (sid, row["reason"]) == (sid, NEVER_ASSESSED.get(sid, NOT_CALIBRATED))
    assert genome.typing.runs == {}
    assert inputs["slice3f"] == {"table": None, "reason": NOT_CALIBRATED}
    assert inputs["pgx"]["phase"] == NOT_CALIBRATED
    assert inputs["pgx"]["ugt1a1_28_trusted"] is False
    assert all(line.split("\t")[8] == "GT" for line in genome.pgx.vcf)
    assert not {"hhv6", "roh", "bloodgroups", "admixture", "archaic"} & set(
        inputs["steps"]
    )

    # Ungated: the traits on our genotypes (every trait site is off the mini contigs or
    # past their ends).
    traits = {sid: r for sid, r in rows.items() if r["source"] == "traits"}
    assert set(traits) == {
        f"trait:{n}"
        for n in ("lactase", "ADH1B", "ACTN3", "TAS2R38", "CYP1A2")
        + ("FUT2", "ABCC11", "MC1R", "HERC2", "AMPD1", "CCR5", "ALDH2", "Gilbert")
    }
    assert all(r["reason"] != NOT_CALIBRATED for r in traits.values())
    # AMPD1's chr1 site, left out of the step, is read unknown (a missing allele).
    ampd1 = traits["trait:AMPD1"]
    assert (ampd1["kind"], ampd1["reason"]) == (
        "unassessed",
        "genotype unknown at rs17602729",
    )
    # MITOMAP and chrM at the config's floor, 0.10.
    below, above = rows["mitomap:591C>T"], rows["mitomap:616T>C"]
    assert (below["kind"], above["kind"]) == ("unassessed", "finding")
    warned = _call_of(genome, run_id, below["vid"])["warnings"]
    assert "genotype unknown: heteroplasmy at level 0.06, below the floor 0.1" in warned
    assert inputs["haplocheck"]["status"] == "not contaminated"
    # The scores' deciles and Z_norm2.
    scores = [
        r
        for r in rows.values()
        if r["source"] == "pgsc_calc" and r["kind"] == "finding"
    ]
    assert scores
    for score in scores:
        effect = json.loads(score["effect"])["score"]
        assert effect["decile"] == 10 and "z_norm2" in effect
    # GenCC's validity for a gene ClinGen does not curate, named in the reason.
    assert "gene validity Limited (GenCC)" in rows["clinvar:8003"]["reason"]
    assert inputs["gencc"]["present"] is True
    assert inputs["gencc"]["sha256"] == sha256_file(
        genome.lab.paths.lab / "gencc" / GENCC_DATE / GENCC_FILE
    )
    # The level-3 annotation is research, the 1B one the clinical layer's.
    research = rows["pharmgkb_research:801"]
    assert (research["kind"], research["topic"], research["validity"]) == (
        "finding",
        "research",
        "limited",
    )
    assert "pharmgkb:801" not in rows and "pharmgkb_research:802" not in rows
    assert _accounting(genome, run_id, "pharmgkb_research").input_rows == 2
    # ClinVar's drug-response record at its allele stands alone: the research annotation 803 is
    # about another gene, so it takes nothing from it (`on_the_medicine`; the unit tests in
    # test_pharmgkb.py have the record that one on its own medicine and gene takes over).
    record = rows["clinvar:8010"]
    assert record["kind"] == "finding"
    assert not record["reason"].startswith(NO_CONCLUSION)
    assert "803" not in record["reason"]
    claim = json.loads(rows["pharmgkb_research:803"]["claim"])
    assert (claim["direction"], claim["genotype_share"]) == ("less favourable", 0.25)
    assert rows["pharmcat:G6PD-gap"]["kind"] == "unassessed"
    assert _flagged(
        {s: r for s, r in rows.items() if r["source"] in SLICE3F_TOOLS}
    ) == (set())


def test_haplocheck_flag_demotes_without_table(genome: Genome) -> None:
    """haplocheck runs in every run's mito step and its flag demotes without a table: a
    ClinVar chrM claim at level 0.40 is unassessed with the contamination reason, a 0.95
    call is unaffected."""
    _chrm_call(genome, 0.40, reference=0.95)
    genome.haplocheck.level = 0.08
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        demoted = _row(con, run_id, CHRM_CLAIM[0])
        kept = _row(con, run_id, CHRM_REFERENCE[0])
        inputs = _inputs_json(con, run_id)
    assert (demoted["kind"], demoted["dosage"]) == ("unassessed", "unknown")
    assert (
        "genotype unknown: haplocheck: possible contamination at level 0.08"
        in demoted["warnings"]
    )
    assert (kept["kind"], kept["dosage"]) == ("finding", "1")
    assert inputs["haplocheck"] == {
        "status": "contaminated",
        "level": 0.08,
        "major": "H5a7",
        "minor": "H5a7",
        "reason": None,
    }
    assert inputs["slice3f"]["table"] is None
    assert "haplocheck" in inputs["steps"] and genome.haplocheck.runs == 1


def test_slice3f_tool_failure_unassessed(genome: Genome) -> None:
    """haplocheck failing leaves its line in `run.inputs` and every chrM heteroplasmy
    unknown with it (ruling R20); RBCeq2 failing leaves each blood-group statement unassessed with its line
    while the other typing tools' statements are written; a rerun runs both again."""
    write_slice3f(genome.lab)
    _chrm_call(genome, 0.40)
    genome.haplocheck.fail = True
    genome.typing.fail.add("rbceq2")
    run_id = _run_genome(genome)
    rows = _statements(genome, run_id)
    with connect(genome.store) as con:
        chrm = _row(con, run_id, CHRM_CLAIM[0])
        inputs = _inputs_json(con, run_id)
    assert inputs["haplocheck"] == {
        "status": "failed",
        "level": None,
        "major": None,
        "minor": None,
        "reason": "haplocheck failed: exit 1: haplocheck crashed",
    }
    assert (chrm["kind"], chrm["dosage"]) == ("unassessed", "unknown")
    assert (
        "genotype unknown: haplocheck failed: exit 1: haplocheck crashed"
        in chrm["warnings"]
    )
    blood = {s: r for s, r in rows.items() if s.startswith("bloodgroup:")}
    for sid, row in blood.items():
        assert (sid, row["kind"]) == (sid, "unassessed")
        assert (sid, row["reason"]) == (
            sid,
            NEVER_ASSESSED.get(sid, "RBCeq2 failed: exit 1: rbceq2 crashed"),
        )
    assert rows["roh:summary"]["kind"] == "finding"
    assert rows["ancestry:admixture"]["kind"] == "finding"
    assert "bloodgroups" not in inputs["steps"] and "haplocheck" not in inputs["steps"]
    genome.haplocheck.fail = False
    genome.typing.fail.clear()
    _run_genome(genome)
    assert genome.typing.runs["rbceq2"] == 2 and genome.haplocheck.runs == 2


def test_haplocheck_image_missing_is_a_failure(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Ruling R21: on a lab bootstrapped before slice 3f, haplocheck's image is missing;
    the run finishes with the chrM heteroplasmies unknown, naming it. Docker not running
    still refuses the run."""

    def no_image(*_: object, **__: object) -> None:
        raise DockerUnavailable(f"Docker could not start {IMAGES['haplocheck']}")

    monkeypatch.setattr(haplocheck, "run_container", no_image)
    monkeypatch.setattr(pipeline, "image_missing", lambda name: name == "haplocheck")
    _chrm_call(genome, 0.40)
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        chrm = _row(con, run_id, CHRM_CLAIM[0])
    assert (chrm["kind"], chrm["dosage"]) == ("unassessed", "unknown")
    assert any(
        "haplocheck failed: Docker could not start" in w for w in chrm["warnings"]
    )
    monkeypatch.setattr(pipeline, "image_missing", lambda name: False)
    _chrm_call(genome, 0.30)
    with pytest.raises(RunRefused, match="Docker could not start"):
        _run_genome(genome)


def test_run_without_gencc_uses_clingen_only(genome: Genome) -> None:
    """Without a GenCC download the run goes on with ClinGen's validity alone and records
    why; a refresh right after it needs no run, and a GenCC file appearing is a new
    grading input."""
    lab = genome.lab.paths.lab
    newest = lab / "clinvar" / "20261011" / "clinvar_GRCh38.vcf.gz"
    newest.parent.mkdir(parents=True)
    shutil.copy(genome.clinvar38, newest)
    shutil.copy(f"{genome.clinvar38}.tbi", f"{newest}.tbi")
    run_id = _run_genome(genome, clinvar38=newest)
    rows = _statements(genome, run_id)
    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)
    assert inputs["gencc"] == NO_GENCC
    reason = rows["clinvar:8003"]["reason"]
    assert "no ClinGen gene validity" in reason and "GenCC" not in reason
    latest = snapshots(genome.lab.paths.reports / "snapshots")[-1]
    assert not refresh.run_needed(lab, latest, analyser_identity())
    _write_gencc(genome, [("GENEY", "MONDO:0000002", "Limited")])
    assert refresh.run_needed(lab, latest, analyser_identity())


def test_chrm_floor_is_max_of_config_and_table(genome: Genome) -> None:
    """The run's chrM floor is the larger of the config's (0.10) and the table's: the
    table can raise it, never lower it; a table withholding heteroplasmies makes them
    unknown with its reason; without a table the config's floor stands."""

    def graded(level: float, **table: Any) -> dict[str, Any]:
        if table:
            write_slice3f(genome.lab, **table)
        else:
            shutil.rmtree(tables.folder(genome.lab.paths.lab, "slice3f"))
        _chrm_call(genome, level)
        run_id = _run_genome(genome)
        with connect(genome.store) as con:
            return _row(con, run_id, CHRM_CLAIM[0])

    lowered = graded(0.06, chrm_floor=0.05)
    assert lowered["kind"] == "unassessed"
    assert any("below the floor 0.1" in w for w in lowered["warnings"])
    raised = graded(0.15, chrm_floor=0.20)
    assert raised["kind"] == "unassessed"
    assert any("below the floor 0.2" in w for w in raised["warnings"])
    why = "not covered: haplocheck missed a 0.05 mixture in calibration"
    withheld = graded(0.40, chrm_floor=None, withheld={"chrM heteroplasmy": why})
    assert withheld["kind"] == "unassessed"
    assert f"genotype unknown: {why}" in withheld["warnings"]
    config = graded(0.15)
    assert (config["kind"], config["dosage"]) == ("finding", "1")


def test_hhv6_reads_table_background(genome: Genome) -> None:
    """HHV-6 is classified against the table's background ceiling: with 0.03, a ratio of
    0.02 is a non-finding and 0.2 (between the ceiling and the band) unassessed."""
    write_slice3f(genome.lab, hhv6_background=0.03)
    kinds = []
    for ratio in (0.02, 0.2):
        genome.typing.ratio = ratio
        rows = _statements(genome, _run_genome(genome))
        kinds.append((rows["hhv6:ici"]["kind"], rows["hhv6:ici"]["reason"]))
    assert kinds == [("non_finding", HHV6_BELOW), ("unassessed", HHV6_BETWEEN)]
    assert genome.typing.runs["hhv6"] == 1


def test_rule_out_stored_flagged(
    genome: Genome, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """HLA calls that exclude DQ2 and DQ8 (T1K's DQA1 and DQB1, and the six tag SNPs
    called 0/0) store `hla:coeliac` as a non-finding flagged `exclusion` with the claim's
    `confirm`; no other slice 3f statement is flagged. HLA is typed once: the typing steps
    reuse the outside callers' MHC reads, OptiType and T1K. A table that trusts phase and
    UGT1A1*28 gives PharmCAT phase sets (`GT:PS`) and the trusted allele."""
    write_slice3f(genome.lab, phase_trusted=True, ugt1a1_trusted=True)
    t1k = tmp_path / "t1k_dq.tsv"
    t1k.write_text(
        genome.pgx.t1k.read_text()
        + "HLA-DQA1\t2\tHLA-DQA1*01:01:01\t0.5\t60\tHLA-DQA1*03:01:01\t0.5\t60\n"
        + "HLA-DQB1\t2\tHLA-DQB1*05:01:01\t0.5\t60\tHLA-DQB1*06:02:01\t0.5\t60\n"
    )
    genome.pgx.t1k = t1k
    tags = tuple(
        ("chr1", pos, genome_bases(genome.lab.fasta, "chr1", pos), "A")
        for pos in MINI_TAGS
    )
    monkeypatch.setattr(
        pipeline, "TAG_ALLELES", tuple((c, p, r, _alt(r)) for c, p, r, _ in tags)
    )
    run_id = _run_genome(genome)
    rows = _statements(genome, run_id)
    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)
    coeliac = rows["hla:coeliac"]
    assert (coeliac["kind"], coeliac["exclusion"]) == ("non_finding", True)
    assert json.loads(coeliac["claim"])["confirm"] == CONFIRM_DQ
    assert _flagged(
        {s: r for s, r in rows.items() if r["source"] in SLICE3F_TOOLS}
    ) == {"hla:coeliac"}
    assert genome.pgx.runs["optitype"] == genome.pgx.runs["t1k"] == 1
    assert {line.split("\t")[8] for line in genome.pgx.vcf} == {"GT:PS"}
    assert (inputs["pgx"]["phase"], inputs["pgx"]["ugt1a1_28_trusted"]) == (None, True)
    assert inputs["slice3f"]["reason"] is None and inputs["slice3f"]["table"]
    assert not any(
        inputs["steps"][s]["reused"] for s in ("hla_reads", "optitype", "t1k")
    )


def test_a_gene_whose_phase_is_withheld_stays_unphased(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """BR-265: the slice 3f table withholds phase in one drug gene: PharmCAT's heterozygous
    positions there get no phase set, those of another gene do, and the run says which gene
    and why; the gene's own result says what its phase was measured on."""
    path = positions_path(genome.lab.paths.lab)
    pos, rows = BRCA1_HET[1], ""
    for at, gene in (
        (pos, "TPMT"),
        (CGD_RECESSIVE[1], "CYP2C19"),
        (SECOND_RECESSIVE[1], "CYP2C19"),
    ):
        ref = genome_bases(genome.lab.fasta, "chr1", at)
        rows += f"chr1\t{at}\t.\t{ref}\t{_alt(ref)}\t.\tPASS\tPX={gene}\tGT\t0/0\n"
    path.write_bytes(gzip.compress(gzip.decompress(path.read_bytes()) + rows.encode()))
    # The mini genome's genes lie closer than the margin round a real one.
    spans = partial(pharmcat.gene_regions, margin=10)
    monkeypatch.setattr(pipeline, "gene_regions", spans)
    said: dict[str, str] = {}
    seen: dict[str, tuple[str, dict[str, str]]] = {}
    for gene in ("CYP2C19", "TPMT"):
        write_slice3f(
            genome.lab, phase_trusted=True, withheld={f"phase:{gene}": "1 of 9 pairs"}
        )
        run_id = _run_genome(genome)
        with connect(genome.store) as con:
            told = _inputs_json(con, run_id)["pgx"]
        assert told["phase"] is None
        fields = next(f for f in map(_fields, genome.pgx.vcf) if f[1] == str(pos))
        seen[gene] = fields[9], told["phase_withheld"]
        said[gene] = str(_statements(genome, run_id)["pharmcat:CYP2C19"]["reason"])
    assert "the reads were wrong there (1 of 9 pairs)" in said["CYP2C19"]
    assert "checked on no pair of sites in this gene" in said["TPMT"]
    assert seen["CYP2C19"] == ("0|1:1", {"CYP2C19": "1 of 9 pairs"})
    assert seen["TPMT"][0].startswith("0/1")
    assert seen["TPMT"][1] == {"TPMT": "1 of 9 pairs"}


def _fields(line: str) -> list[str]:
    return line.split("\t")


def test_a_whatshap_failure_leaves_the_pairs_unphased(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """WhatsHap failing on the candidate pairs is said and recorded, and the run goes on:
    each pair is a finding with its phase unknown, as without reads, never in trans; the
    next run calls WhatsHap again."""

    def fail(*_a: Any, **_kw: Any) -> None:
        raise tools.ToolFailed(1, ["whatshap"], "", "no such contig")

    with monkeypatch.context() as patch:
        patch.setattr(phasing, "run_container", fail)
        run_id = _run_genome(genome)
    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)
        pair = [_row(con, run_id, c[0]) for c in (CGD_RECESSIVE, SECOND_RECESSIVE)]
    phased = inputs["phased_pairs"]
    assert "WhatsHap failed" in phased.pop("failed")
    assert phased == {"in_trans": 0, "in_cis": 0, "unphased": 1}
    assert "phases" not in inputs["steps"]
    assert "candidate pairs left unphased: WhatsHap failed" in capsys.readouterr().err
    for row in pair:
        assert row["kind"] == "finding" and IN_TRANS_REASON not in row["reason"]
        assert COMPOUND_HET_REASON in row["reason"]
    again = _run_genome(genome)
    with connect(genome.store) as con:
        phased = _inputs_json(con, again)["phased_pairs"]
    assert phased == {"in_trans": 1, "in_cis": 0, "unphased": 0}


def test_a_run_from_a_bam_stores_the_rows_of_its_fastq_run(
    genome: Genome, tmp_path: Path
) -> None:
    """`genokeeper run --reads`: a BAM of the pair's alignment, read back by `reads_step`
    and run, is aligned again (its FASTQ are other files, so the align step's key is new)
    and stores every statement and every call of the FASTQ run."""
    first = _run_genome(genome)
    bam = tmp_path / "delivered.bam"
    aligned = _step(genome, first, "align")["path"]
    pysam.view(
        "-b", "-T", str(genome.lab.fasta), "-o", str(bam), aligned, catch_stdout=False
    )
    fastq1, fastq2 = pipeline.reads_step(genome.lab.paths, bam, None, threads=2)
    again = replace(genome, lab=replace(genome.lab, fastq1=fastq1, fastq2=fastq2))
    second = _run_genome(again)
    assert second != first
    assert not _step(genome, second, "align")["reused"]

    def rows(run_id: str) -> dict[str, list[tuple[Any, ...]]]:
        found: dict[str, list[tuple[Any, ...]]] = {}
        with connect(genome.store) as con:
            for table in ("statement", "call"):
                cursor = con.execute(
                    f"SELECT * FROM {table} WHERE run_id = ?", [run_id]
                )
                names = [d[0] for d in cursor.description]
                found[table] = sorted(
                    (
                        tuple(
                            v for n, v in zip(names, row, strict=True) if n != "run_id"
                        )
                        for row in cursor.fetchall()
                    ),
                    key=repr,
                )
        return found

    stored = rows(first)
    assert stored["statement"] and stored["call"]
    assert rows(second) == stored


# --- the second fine reference's step --------------------------------------------------------

PLACED = {
    "distances": {"A": 0.1, "B": 0.5},
    "repeat_spread": 0.01,
    "groups": {"A": {"n": 30, "spread": 0.2}, "B": {"n": 40, "spread": 0.2}},
    "sites": 100,
}
FINE_GATE = {
    "named": True,
    "held_out": [200, 200],
    "reference_people": 278,
    "others": [0, 4016],
    "sites": 34727,
}


def _fine_references(
    g: Genome, monkeypatch: pytest.MonkeyPatch, *, second: bool
) -> AncestryFineTable:
    """A slice 3f table, main's fine reference and, with `second`, the second one (the files
    a step's key hashes, its manifest with a gate that names the group), a current
    `ancestry_fine` table, and the
    tools that place a person faked."""
    write_slice3f(g.lab)
    lab = g.lab.paths.lab
    folders = [fine_reference_dir(lab), *([extended.reference_dir(lab)] * second)]
    for folder in folders:
        for name in pipeline.FINE_REFERENCE_FILES:
            (folder / name).parent.mkdir(parents=True, exist_ok=True)
            (folder / name).write_text(f"{folder.name} {name}\n")
    if second:
        record = {"gate": FINE_GATE, "gate_under": extended.gate_versions()}
        (extended.reference_dir(lab) / "manifest.json").write_text(json.dumps(record))
    table = AncestryFineTable(
        folds=5, seed=1, n_pc=20, replicates=10, sites=100, accuracy={}, clear={},
        clear_factor=2.0, outlier_scaled=3.0, small={},
    )  # fmt: skip
    write_calibration_table(
        lab,
        ancestry_fine.NAME,
        lambda staging: ancestry_fine.write_ancestry_fine(staging, table),
        ancestry_fine.versions(lab),
    )
    monkeypatch.setattr(pipeline, "to_bed", lambda _vcf, out, **_kw: out)
    monkeypatch.setattr(
        pipeline.fine_closest, "project_person", lambda *_: dict(PLACED)
    )
    monkeypatch.setattr(pipeline.fine_closest, "genotyped_share", lambda _vcf: 0.95)
    return table


def _closest_row(g: Genome, run_id: str) -> tuple[str, dict[str, Any], str]:
    row = _statements(g, run_id)["ancestry:closest"]
    return row["kind"], json.loads(row["claim"]), row["reason"]


def _mains_row(table: AncestryFineTable) -> tuple[str, dict[str, Any], str]:
    """`ancestry:closest` as the run writes it from main's reference alone."""
    fields, reasons, _ = closest_claim(PLACED | {"genotyped": 0.95}, table)
    assert fields is not None
    return (
        "finding",
        {"schema": CLAIM_SCHEMA, "type": "ancestry_closest", **fields},
        "; ".join([*reasons, INFORMATION_NOTE, ANCESTRY_NOTE]),
    )


def test_the_extended_step_is_absent_without_its_manifest(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    table = _fine_references(genome, monkeypatch, second=False)
    asked: list[Path] = []
    monkeypatch.setattr(
        pipeline.fine_closest, "nearest_person", lambda bed, *_: asked.append(bed)
    )
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        steps = _inputs_json(con, run_id)["steps"]
    assert "closest" in steps and "closest-extended" not in steps
    assert asked == []
    assert _closest_row(genome, run_id) == _mains_row(table)


def test_a_gate_measured_under_other_settings_is_not_read_and_the_run_says_so(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    table = _fine_references(genome, monkeypatch, second=True)
    manifest = extended.reference_dir(genome.lab.paths.lab) / "manifest.json"
    found = {"first": extended.GROUP}
    monkeypatch.setattr(pipeline.fine_closest, "nearest_person", lambda *_: dict(found))
    said = "the second fine reference is not read"
    for record in ({"gate": FINE_GATE, "gate_under": ["other"]}, {"sites": 1}):
        manifest.write_text(json.dumps(record))
        capsys.readouterr()
        assert _closest_row(genome, _run_genome(genome)) == _mains_row(table)
        assert said in capsys.readouterr().err
    manifest.write_text(
        json.dumps({"gate": FINE_GATE, "gate_under": extended.gate_versions()})
    )
    row = _closest_row(genome, _run_genome(genome))
    assert row[1]["independent_check"]["status"] == "confirmed"
    assert said not in capsys.readouterr().err


def test_its_failure_leaves_the_closest_statement_as_it_was(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The second reference's step failing is no reason to withhold `ancestry:closest`: the
    statement is main's, and a rerun builds the step."""
    table = _fine_references(genome, monkeypatch, second=True)
    second = extended.reference_dir(genome.lab.paths.lab)
    asked: list[Path] = []

    def broken(_bed: Path, ref: Path, _out: Path) -> dict[str, object]:
        asked.append(ref)
        raise tools.ToolFailed(1, ["docker", "plink2"], "", "plink2 crashed\n")

    monkeypatch.setattr(pipeline.fine_closest, "nearest_person", broken)
    run_id = _run_genome(genome)
    with connect(genome.store) as con:
        steps = _inputs_json(con, run_id)["steps"]
    assert asked == [second]
    assert "closest" in steps and "closest-extended" not in steps
    assert _closest_row(genome, run_id) == _mains_row(table)

    found = {"first": "B"}
    monkeypatch.setattr(pipeline.fine_closest, "nearest_person", lambda *_: dict(found))
    again = _run_genome(genome)
    with connect(genome.store) as con:
        steps = _inputs_json(con, again)["steps"]
    assert steps["closest"]["reused"] and not steps["closest-extended"]["reused"]
    written = Path(steps["closest-extended"]["path"])
    assert json.loads(written.read_text()) == found | {"genotyped": 0.95}
    assert written.name == "closest_extended.json"

    # The step is keyed on the second reference's own files, not on the main one's.
    (second / pipeline.FINE_REFERENCE_FILES[0]).write_text("rebuilt\n")
    third = _run_genome(genome)
    with connect(genome.store) as con:
        steps = _inputs_json(con, third)["steps"]
    assert steps["closest"]["reused"] and not steps["closest-extended"]["reused"]


def test_a_confirmed_person_gets_the_second_references_sentence_through_the_run(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The step's own code places the person (plink2's container is the stand-in), the run
    hands its result to the statement, and a crashed container leaves main's statement."""
    table = _fine_references(genome, monkeypatch, second=True)
    second = extended.reference_dir(genome.lab.paths.lab)
    n_pc = pipeline.fine_closest.N_PC
    (second / pipeline.fine_closest.CENTROIDS).write_text(
        json.dumps(
            {
                extended.GROUP: {"n": 278, "center": [0.5] * n_pc, "spread": 1.0},
                "Other": {"n": 30, "center": [9.0] * n_pc, "spread": 1.0},
            }
        )
    )
    crashed = [True]

    def plink2(_name: str, _args: list[str], **kwargs: Any) -> None:
        if crashed[0]:
            raise tools.ToolFailed(1, ["docker", "plink2"], "", "plink2 crashed\n")
        (out,) = (path for path, mount, _ in kwargs["mounts"] if mount == "/out")
        (out / "score.sscore").write_text(
            "#FID\tIID\tALLELE_CT\tNAMED_ALLELE_DOSAGE_SUM\t"
            + "\t".join(f"PC{k}_AVG" for k in range(1, n_pc + 1))
            + "\n0\tperson\t10\t10\t"
            + "\t".join("0.5" for _ in range(n_pc))
            + "\n"
        )

    monkeypatch.setattr(pipeline.fine_closest, "run_container", plink2)
    assert _closest_row(genome, _run_genome(genome)) == _mains_row(table)

    crashed[0] = False
    kind, claim, reason = _closest_row(genome, _run_genome(genome))
    mains_kind, mains_claim, mains_reason = _mains_row(table)
    check = {"group": extended.GROUP, "status": "confirmed"}
    assert (kind, claim) == (mains_kind, mains_claim | {"independent_check": check})
    sentence = S1.format(group=extended.GROUP, **FINE_GATE)
    assert reason.replace(sentence + "; ", "") == mains_reason


# --- Illumina's reads -----------------------------------------------------------------------

ILLUMINA_BOUNDS = IlluminaBounds(
    x_het_min=0.4,
    y_absent_max=0.05,
    min_het_vaf=0.3,
    min_allele_reads=5,
    calibrated_on="a test",
)
ASK_ILLUMINA = "not calibrated: run `genokeeper calibrate --platform illumina`"
T7_NAME = re.compile(rb"@E\w+?L1C(\d+)R(\d+)/")


def _as_illumina(genome: Genome) -> None:
    """The lab's FASTQ under a NovaSeq's read names."""
    for path in (genome.lab.fastq1, genome.lab.fastq2):
        text = gzip.decompress(path.read_bytes())
        named = T7_NAME.sub(rb"@A00123:8:HABCDXX:1:\1:\2:1000/", text)
        assert named != text
        path.write_bytes(gzip.compress(named))


@pytest.fixture
def novaseq(genome: Genome, tmp_path: Path) -> Genome:
    """The mini lab, its T7 tables current, with Illumina's reads and small-variant table."""
    _as_illumina(genome)
    with calibrate.using(ILLUMINA):
        write_calibration(genome.lab, tmp_path / "illumina-scratch")
    return genome


def _illumina_run(genome: Genome, bounds: IlluminaBounds = ILLUMINA_BOUNDS) -> str:
    return _run_genome(genome, grading=replace(_grading(), illumina=bounds))


def test_illumina_s_reads_are_refused_while_their_bounds_are_unset(
    novaseq: Genome,
) -> None:
    """As before this support, whatever tables the lab holds; no step starts."""
    said = (
        r"Illumina reads \(instrument A00123, a NovaSeq\): not supported yet, see #75"
    )
    for grading in (_grading(), None):
        with pytest.raises(RunRefused, match=said):
            _run_genome(novaseq, grading=grading)
    others = replace(ILLUMINA_BOUNDS, min_het_vaf=None)
    with pytest.raises(RunRefused, match=said):
        _illumina_run(novaseq, others)
    assert not (novaseq.lab.paths.reports / "work" / "align").exists()


def test_illumina_s_reads_are_refused_before_aligning_without_their_table(
    genome: Genome,
) -> None:
    """The T7's current table beside it is not taken."""
    _as_illumina(genome)
    with pytest.raises(RunRefused, match=re.escape(ASK_ILLUMINA)):
        _illumina_run(genome)
    assert not (genome.lab.paths.reports / "work" / "align").exists()
    assert calibrate.platform == DNBSEQ


def test_an_illumina_run_grades_with_illumina_s_tables_alone(novaseq: Genome) -> None:
    """Called with the image's own model and graded by Illumina's one table; what the T7's
    other tables would grade is unassessed, naming Illumina's command."""
    run_id = _illumina_run(novaseq)
    assert calibrate.platform == DNBSEQ
    (args,) = [a for a in novaseq.deepvariant.args if "--model_type=WGS" in a]
    assert not any("customized_model" in a for a in args)
    with connect(novaseq.store) as con:
        inputs = _inputs_json(con, run_id)
        measured = con.execute(
            "SELECT count(*) FROM call WHERE run_id = ? AND p_wrong IS NOT NULL",
            [run_id],
        ).fetchone()
    assert measured is not None and measured[0] > 0
    assert inputs["platform"]["kind"] == ILLUMINA
    home = novaseq.lab.paths.lab / "calibration" / ILLUMINA
    assert inputs["calibration"]["path"] == str(home / "small_variants")
    assert {name.split("/")[0] for name in inputs["tables"]} == {ILLUMINA}
    for part in (inputs["stage3"], inputs["deletions"], inputs["slice3f"]):
        assert part == {"table": None, "reason": ASK_ILLUMINA}
    for part in ("cnv", "insertions", "paralogs"):
        assert inputs["slice3d"][part]["reason"] == ASK_ILLUMINA
    assert _statements(novaseq, run_id)[DOSAGE_STATEMENT]["reason"] == ASK_ILLUMINA
    assert _tools(novaseq, run_id)["platform"] == ILLUMINA


def _illumina_dosage(genome: Genome, monkeypatch: pytest.MonkeyPatch) -> None:
    """Illumina's stage 3 and foundation tables, and one X copy measured in the run."""
    with calibrate.using(ILLUMINA):
        write_stage3(genome.lab, {})
        _dosage_at(genome, monkeypatch, ONE_X)


def test_each_unset_illumina_bound_withholds_what_it_decides(
    novaseq: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The T7's bounds are in the grading and never stand in for them."""
    _illumina_dosage(novaseq, monkeypatch)
    only = IlluminaBounds(min_het_vaf=0.3, calibrated_on="a test")
    run_id = _illumina_run(novaseq, only)
    rows = _statements(novaseq, run_id)
    dosage = rows[DOSAGE_STATEMENT]
    assert (dosage["kind"], dosage["reason"]) == ("unassessed", BOUND_UNSET)
    loci = [f"expansionhunter:{gene}" for gene in load_grading().repeats.loci]
    assert {(rows[i]["kind"], rows[i]["reason"]) for i in loci} == {
        ("unassessed", BOUND_UNSET)
    }
    run_id = _illumina_run(novaseq, replace(only, min_allele_reads=5))
    rows = _statements(novaseq, run_id)
    assert rows["expansionhunter:HTT"]["kind"] == "non_finding"
    assert {rows[i]["reason"] for i in X_LINKED} == {BOUND_UNSET}
    rows = _statements(novaseq, _illumina_run(novaseq))
    assert rows[DOSAGE_STATEMENT]["kind"] == "non_finding"
    assert rows["expansionhunter:AFF2"]["kind"] == "non_finding"


def test_illumina_s_own_read_number_moves_its_repeat_table_alone(
    novaseq: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Under it the table measured with `[repeats]`'s is stale, one measured with it is
    current, and the loci are graded by it; the T7's versions hold `[repeats]`'s own."""
    _illumina_dosage(novaseq, monkeypatch)
    sixes = replace(_grading(), illumina=replace(ILLUMINA_BOUNDS, min_allele_reads=6))
    rows = _statements(novaseq, _run_genome(novaseq, grading=sixes))
    stale = f"stale: repeats changed; {ASK_ILLUMINA.removeprefix('not calibrated: ')}"
    assert rows["expansionhunter:HTT"]["reason"] == stale
    with calibrate.using(ILLUMINA):
        write_stage3(novaseq.lab, {}, grading=sixes)
    source = _spy(monkeypatch, "RepeatSource")
    rows = _statements(novaseq, _run_genome(novaseq, grading=sixes))
    assert rows["expansionhunter:HTT"]["kind"] == "non_finding"
    assert source[0][1]["min_allele_reads"] == 6
    lab, sha = novaseq.lab.paths.lab, "f" * 64
    assert stage3_versions(lab, sha, sixes) == stage3_versions(lab, sha, _grading())


def _calibration_lab(genome: Genome, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Every library aligned and called as this platform's pipeline would, the truths and
    the tools there, and what scores the calls replaced by invented counts."""
    lab = genome.lab.paths.lab
    where = layout(lab)
    beds = [hg002_truth(lab)[1], where["truth"] / BENCH_BED, masked_bed(lab)]
    truths = [hg002_truth(lab)[0], where["truth"] / TRUTH_VCF, rtg_path(lab)]
    for path in (*beds, *truths, Path(f"{truths[0]}.tbi")):
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text("chr1\t0\t1000\n")
    where["sdf"].mkdir(exist_ok=True)
    fasta, checkpoint = pipeline.calling_inputs(lab, calibrate.platform)
    for key in calibrate_records.RECORDED:
        folder = calibrate_records.library_dir(lab, key)
        folder.mkdir(parents=True, exist_ok=True)
        ids = folder / pipeline.IDENTITIES
        sex = library_sex(key)
        sha = sha256_cached(fasta, ids)
        called = pipeline.call_key("k", sha, checkpoint, ids, sex, load_grading())
        cram = folder / "align" / "k" / "sample.cram"
        gvcf = folder / "call" / called / "sample.g.vcf.gz"
        for path in (cram, gvcf):
            path.parent.mkdir(parents=True)
            path.write_bytes(b"")
        metrics = {"total_bases": 8e4, "mean_depth": 30.0}
        reference = reference_sha256(lab)
        record = Record(
            str(cram), "k", metrics, str(gvcf), reference, True, 0.995, None
        )
        write_record(lab, key, record)
    counts = {("genotype", CellKey("variant", "snv", "easy", 50)): Counts(2, 1000, 3e4)}
    monkeypatch.setattr(
        calibrate_build,
        "count_cells",
        lambda *_a, **_k: ({"chr1": counts}, {"snp": 0.9971}),
    )
    monkeypatch.setattr(
        hg002_cells,
        "measure",
        lambda *_a, versions, **_k: CalibrationTable.from_counts(counts, versions),
    )
    ratios = {"pcrfree": 0.0, "hg003": 0.0, "hg004": 0.6}
    f = calibrate_foundation
    monkeypatch.setattr(f, "true_het_vafs", lambda *_a, **_k: [0.5])
    monkeypatch.setattr(
        f,
        "x_het_share",
        lambda vcf, **_k: next(
            (r, 9)
            for k, r in ratios.items()
            if vcf.is_relative_to(calibrate_records.library_dir(lab, k))
        ),
    )
    monkeypatch.setattr(
        f,
        "measure_ratios",
        lambda cram, *_a, **_k: (1.0, 0.0) if "hg004" in str(cram) else ONE_X,
    )
    monkeypatch.setattr(calibrate_build, "truth_repeats", lambda *_a, **_k: None)
    monkeypatch.setattr(calibrate_build, "load_paths", lambda: genome.lab.paths)
    return lab


@pytest.mark.parametrize("platform", [DNBSEQ, ILLUMINA])
def test_a_run_takes_the_tables_the_builders_wrote(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, platform: str
) -> None:
    """By the real builders and the run's own openers; the other tables' round trips are in
    test_calibrate_build_slice3d, test_calibrate_slice3f and test_closest."""
    if platform == ILLUMINA:
        _as_illumina(genome)
    with calibrate.using(platform):
        lab = _calibration_lab(genome, monkeypatch)
        for name in ("small_variants", "hg002_cells", "stage3", "foundation"):
            shutil.rmtree(tables.folder(lab, name), ignore_errors=True)
            tables.TABLES[name].build(lab, 1)
            assert isinstance(tables.judge(lab, name), tables.Current), name
        part = CalibrationTable.read(tables.folder(lab, "hg002_cells") / HAPLOID)
    # The T7's as they always were: a table made before this one stays current.
    named = {"platform"} if platform == ILLUMINA else set[str]()
    assert part.versions.keys() == {*VERSION_KEYS} | named
    monkeypatch.setattr(pipeline, "measure_ratios", lambda *_a, **_k: ONE_X)
    run_id = _illumina_run(genome)
    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)
    assert "reason" not in inputs["calibration"]["hg002_cells"]
    assert inputs["stage3"]["table"] is not None
    dosage = _statements(genome, run_id)[DOSAGE_STATEMENT]
    assert dosage["kind"] == "non_finding"


def test_illumina_s_repeat_table_is_measured_again_from_the_kept_steps(
    genome: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Under another number of its own: no caller runs, whatever the CRAMs hold by then."""
    sixes = replace(_grading(), illumina=replace(ILLUMINA_BOUNDS, min_allele_reads=6))
    with calibrate.using(ILLUMINA):
        lab = _calibration_lab(genome, monkeypatch)
        build = tables.TABLES["stage3"].build
        build(lab, 1)
        monkeypatch.setattr(calibrate_build, "load_grading", lambda: sixes)
        assert isinstance(tables.judge(lab, "stage3"), tables.Stale)
        for tool in ("run_expansionhunter", "run_smn_caller", "run_yleaf"):
            monkeypatch.setattr(pipeline, tool, lambda *_a, **_k: pytest.fail("ran"))
        monkeypatch.setattr(pipeline, "parascopy_cn", lambda *_a, **_k: pytest.fail())
        measured = _spy(monkeypatch, "measure_repeat_rules", calibrate_build)
        build(lab, 1)
        assert measured[0][1]["min_allele_reads"] == 6
        assert isinstance(tables.judge(lab, "stage3"), tables.Current)


def _spy(
    monkeypatch: pytest.MonkeyPatch, name: str, module: Any = pipeline
) -> list[tuple[Any, Any]]:
    """The arguments of each call of `module`'s `name`, which still runs."""
    seen: list[tuple[Any, Any]] = []
    real = getattr(module, name)

    def spy(*args: Any, **kw: Any) -> Any:
        seen.append((args, kw))
        return real(*args, **kw)

    monkeypatch.setattr(module, name, spy)
    return seen


def test_illumina_s_dosage_bounds_decide_alone(
    novaseq: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The dosage statement, the X-linked loci's Y and the sex of one-sex scores."""
    _illumina_dosage(novaseq, monkeypatch)
    sources = _spy(monkeypatch, "DosageSource")
    x_dosage = _spy(monkeypatch, "XDosage")
    sexes = _spy(monkeypatch, "score_sex")
    # The run's Y ratio, 0.5, is above the T7's bound and below this one.
    own = replace(ILLUMINA_BOUNDS, x_het_min=0.41, y_absent_max=0.6)
    _illumina_run(novaseq, own)
    bounds = [sources[0][1]["thresholds"], sexes[0][0][2]]
    assert [(t.x_het_min, t.y_absent_max) for t in bounds] == [(0.41, 0.6)] * 2
    assert x_dosage[0][0][2] is False
    _illumina_run(novaseq, replace(own, x_het_min=None, y_absent_max=None))
    assert (len(x_dosage), len(sexes)) == (1, 1)  # unset: neither is decided


def test_the_typing_steps_follow_illumina_s_bounds(
    novaseq: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    with calibrate.using(ILLUMINA):
        write_slice3f(novaseq.lab)
    seen = _spy(monkeypatch, "typing_steps")
    for bound in (0.3, 0.3, 0.31):
        _illumina_run(novaseq, replace(ILLUMINA_BOUNDS, min_het_vaf=bound))
    first, again, other = [kw["calls_key"] for _, kw in seen]
    assert first == again != other


def test_illumina_s_own_bound_guards_the_heterozygotes(
    novaseq: Genome, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: set[float] = set()
    guard = pipeline.guard_allele_fraction

    def spy(*args: Any, bound: float, **kw: Any) -> Any:
        seen.add(bound)
        return guard(*args, bound=bound, **kw)

    monkeypatch.setattr(pipeline, "guard_allele_fraction", spy)
    _illumina_run(novaseq)
    assert seen == {0.3}


@pytest.mark.parametrize("first", [DNBSEQ, ILLUMINA])
def test_a_working_folder_holds_one_sequencer_s_runs(
    genome: Genome, tmp_path: Path, first: str
) -> None:
    """By the store and by the snapshots alone; nothing of the first run is lost."""
    with calibrate.using(ILLUMINA):
        write_calibration(genome.lab, tmp_path / "illumina-scratch")
    kept = [p.read_bytes() for p in (genome.lab.fastq1, genome.lab.fastq2)]
    if first == ILLUMINA:
        _as_illumina(genome)
    _illumina_run(genome)
    if first == ILLUMINA:
        for path, text in zip(
            (genome.lab.fastq1, genome.lab.fastq2), kept, strict=True
        ):
            path.write_bytes(text)
    else:
        _as_illumina(genome)
    names = {DNBSEQ: "DNBSEQ-T7 reads", ILLUMINA: "Illumina reads"}
    second = ILLUMINA if first == DNBSEQ else DNBSEQ
    said = f"runs built from {names[first]}; run the {names[second]} from another"
    with pytest.raises(RunRefused, match=said):
        _illumina_run(genome)
    genome.store.rename(tmp_path / "aside.duckdb")
    with pytest.raises(RunRefused, match=said):
        _illumina_run(genome)


# --- the ready-made tables ------------------------------------------------------------------


def _machine(monkeypatch: pytest.MonkeyPatch, *, amd64: bool) -> None:
    monkeypatch.setattr(containers, "AMD64", amd64)
    for name, image in containers.tables(amd64=amd64)[0].items():
        monkeypatch.setitem(containers.IMAGES, name, image)


def test_a_mac_runs_on_the_ready_made_tables_and_says_so(
    genome: Genome, monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    """Every table measured on Linux and packed; on a Mac without records, truth VCFs or tables
    of its own the pack is enough: each is current, for `calibrate` too, and the run is marked."""
    lab = genome.lab.paths.lab
    home = lab / "calibration"
    with monkeypatch.context() as linux:
        linux.setattr(containers, "AMD64", False)
        write_calibration(genome.lab, tmp_path / "scratch")
        with pytest.raises(
            ValueError, match="small_variants was not measured on Linux"
        ):
            pack.build(lab, tmp_path / "mac.tar.gz")
        _machine(linux, amd64=True)
        write_calibration(genome.lab, tmp_path / "scratch")
        write_stage3(genome.lab)
        write_deletions(genome.lab)
        (bench := hg002_truth(lab)[1]).parent.mkdir(parents=True)
        bench.write_text("chr1\t0\t1000\n")
        write_slice3f(genome.lab)
        shutil.copytree(home / "hg002" / "pcrfree", home / "hg002" / "pcr")
        regions = {part: [("chr1", 0, 1000)] for part in (HAPLOID, ONLY, SHARED)}
        versions = calibrate_build.hg002_cells_versions(lab)
        write_calibration_table(
            lab,
            "hg002_cells",
            lambda s: write_cells(s, dict.fromkeys(regions, genome.table), regions),
            versions,
        )
        write_slice3d(genome.lab)
        versions = calibrate_foundation.foundation_versions(lab)
        write_calibration_table(lab, "foundation", lambda _: None, versions)
        archive = tmp_path / "dnbseq.tar.gz"
        pack.build(lab, archive)
    _machine(monkeypatch, amd64=False)
    genome.nextflow.image = containers.IMAGES["pgsc_plink2"]
    shutil.rmtree(home)
    home.mkdir()
    for folder in ("HG002-v5.0q", "HG003-v4.2.1", "HG004-v4.2.1"):
        shutil.rmtree(lab / "giab" / f"{folder}-GRCh38")
    pack.install(lab, archive)
    assert tables.stale_tables(lab) == []
    monkeypatch.setattr(pipeline, "measure_ratios", lambda *_a, **_k: ONE_X)
    run_id = _run_genome(genome)
    marked = _tools(genome, run_id)["rates_from_linux"].split(", ")
    assert set(marked) == set(pack.SHIPPED)
