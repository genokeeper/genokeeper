"""A run built from a gVCF (`run_genome(calls=...)`) on the mini GRCh38 lab: what it states
without reads, and what it never starts.

The gVCF is the mini lab's invented person as another DeepVariant wrote it; no personal data.
"""

import json
import re
import shutil
from collections.abc import Callable, Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any

import duckdb
import pytest
from fixtures import gvcf_dragen as dragen
from fixtures.genome_mini import bases as genome_bases
from fixtures.genome_mini import variant as genome_variant
from fixtures.genome_mini import write_slice3f
from fixtures.grch38_mini import CONTIGS as GRCH38_CONTIGS
from fixtures.gvcf_mini import HEADER
from fixtures.medlineplus_mini import gene as summary
from fixtures.medlineplus_mini import write_medlineplus
from test_pipeline_invariants import (
    BLOCK,
    BRCA1_HET,
    CGD_RECESSIVE,
    CHRM_CLAIM,
    DRUG,
    IN_BLOCK,
    NO_RECORD,
    REFCALL,
    SECOND_RECESSIVE,
    Genome,
    _assert_part_unassessed,
    _cli,
    _grading,
    _inputs_json,
    _row,
    _run_genome,
    _statements,
    _tools,
    genome,  # noqa: F401  (the fixture)
)

from genokeeper import (
    calls,
    carrier,
    changes,
    cli,
    coverage,
    dashboard,
    explain,
    pipeline,
)
from genokeeper.calibrate import tables
from genokeeper.calibrate.deletions import deletions_dir
from genokeeper.calibrate.stage3 import stage3_dir
from genokeeper.calls import NEEDS_READS
from genokeeper.deletions.exons import Exon
from genokeeper.evidence.medlineplus import MEDLINEPLUS_FILE
from genokeeper.genotype.reliability import StrataIndex
from genokeeper.pipeline import SEX_FROM_CALLS, RunRefused
from genokeeper.store.db import OLD_STORE_NAME, STORE_NAME, connect

pytestmark = pytest.mark.tools

WARNING = "not calibrated: called by DeepVariant 1.10.0 outside this pipeline"
COLUMNS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tNA00000"
LOOSEST = ("--min-reliability", "low", "--min-validity", "conflicting")
# The sources whose every statement needs reads.
READS_ONLY = {
    "haplogrep3",
    "smn",
    "yleaf",
    "deletions",
    "cnv",
    "insertions",
    "lpa",
    "hla",
    "hla_association",
    "hhv6",
    "dosage",
}


@pytest.fixture(autouse=True)
def tiny_genome(monkeypatch: pytest.MonkeyPatch) -> None:
    """The mini person's calls cover a sliver of the mini chr1: the whole-genome floor is
    lifted, as `MINI_QC` lifts the alignment's."""
    monkeypatch.setattr(calls, "MIN_AUTOSOME_COVERED", 0.0)


def _gvcf(
    g: Genome,
    folder: Path,
    rewrite: Callable[[str], str] = lambda record: record,
    more: Sequence[str] = (),
    header: str = HEADER,
) -> Path:
    """The lab's person as a gVCF another DeepVariant wrote, each record through
    `rewrite`, with `more` records."""
    order = list(GRCH38_CONTIGS)
    records = sorted(
        (rewrite(r) for r in [*g.deepvariant.records, *more]),
        key=lambda r: (order.index(r.split("\t")[0]), int(r.split("\t")[1])),
    )
    contigs = "".join(
        f"##contig=<ID={c},length={n}>\n" for c, n in GRCH38_CONTIGS.items()
    )
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "person.g.vcf"
    path.write_text(
        header + contigs + COLUMNS + "\n" + "".join(f"{r}\n" for r in records)
    )
    return path


def _run_calls(g: Genome, gvcf: Path, **kw: Any) -> str:
    accepted = pipeline.checked_calls(g.lab.paths, gvcf)
    return pipeline.run_genome(
        g.lab.paths,
        foreign=accepted,
        clinvar38=g.clinvar38,
        sex=kw.pop("sex", "male"),
        grading=kw.pop("grading", _grading()),
        gene_validity=g.lab.gene_validity,
        cgd=g.lab.cgd,
        threads=2,
        **kw,
    )


def _bounds_asked(monkeypatch: pytest.MonkeyPatch) -> set[int]:
    """The bounds on a GQ in a difficult region a run grades with, filled as it runs."""
    asked: set[int] = set()
    grade = pipeline.grade_foreign

    def spy(*args: Any, **kw: Any) -> Any:
        asked.add(kw["hard_gq"])
        return grade(*args, **kw)

    monkeypatch.setattr(pipeline, "grade_foreign", spy)
    return asked


def test_every_call_is_graded_without_a_rate_and_never_high(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    asked = _bounds_asked(monkeypatch)
    run_id = _run_calls(genome, _gvcf(genome, tmp_path / "in"))

    assert asked == {0}

    with connect(genome.store) as con:
        stored = con.execute(
            "SELECT dosage, level, p_wrong, p_wrong_lo, p_wrong_hi, warnings FROM call"
            " WHERE run_id = ?",
            [run_id],
        ).fetchall()
        het, block, missing, chrm = (
            _row(con, run_id, claim[0])
            for claim in (BRCA1_HET, IN_BLOCK, NO_RECORD, CHRM_CLAIM)
        )
    assert stored
    assert {row[2:5] for row in stored} == {(None, None, None)}
    assert "high" not in {row[1] for row in stored}
    for dosage, _, _, _, _, warnings in stored:
        assert (WARNING in warnings) == (dosage != "unknown")
    # A carried variant is a finding on the caller's genotype, at medium on its GQ 50.
    assert (het["kind"], het["dosage"], het["level"]) == ("finding", "1", "medium")
    # A position inside a reference block is two reference copies on the block's GQ.
    assert (block["kind"], block["dosage"], block["row_type"], block["level"]) == (
        "non_finding",
        "0",
        "ref_block",
        "medium",
    )
    # A position the file has no record for is unknown, as in a run from reads.
    assert (missing["kind"], missing["dosage"]) == ("unassessed", "unknown")
    # chrM is mutserve's in a run from reads: unknown here, and why.
    assert (chrm["kind"], chrm["dosage"], chrm["level"]) == (
        "unassessed",
        "unknown",
        "low",
    )
    assert chrm["warnings"] == [NEEDS_READS]


def test_what_needs_reads_is_unassessed_and_says_so(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    run_id = _run_calls(genome, _gvcf(genome, tmp_path / "in"))

    statements = _statements(genome, run_id)
    # A locus a source names as not covered keeps that reason in every run.
    reads_only = [
        s
        for s in statements.values()
        if s["source"] in READS_ONLY and not s["reason"].startswith("not covered:")
    ]
    assert {s["source"] for s in reads_only} == READS_ONLY
    assert {(s["kind"], s["reason"]) for s in reads_only} == {
        ("unassessed", NEEDS_READS)
    }
    for part in ("cnv", "insertions", "paralogs"):
        _assert_part_unassessed(statements, part, NEEDS_READS)
    graded_repeats = [
        s
        for s in statements.values()
        if s["source"] == "expansionhunter"
        and not s["reason"].startswith("not covered:")
    ]
    assert graded_repeats
    assert {(s["kind"], s["reason"]) for s in graded_repeats} == {
        ("unassessed", NEEDS_READS)
    }
    # No MITOMAP variant is stated carried or not: the accounting says why.
    with connect(genome.store) as con:
        mitomap = con.execute(
            "SELECT input_rows, dropped FROM accounting WHERE run_id = ?"
            " AND tool = 'mitomap'",
            [run_id],
        ).fetchone()
    assert mitomap is not None
    assert json.loads(mitomap[1]) == {NEEDS_READS: mitomap[0]}
    # The genes an outside caller types from reads are unresolved for the same reason.
    for gene in ("CYP2D6", "HLA-A", "HLA-B"):
        assert statements[f"pharmcat:{gene}"]["kind"] == "unassessed", gene
        assert statements[f"pharmcat:{gene}"]["reason"].endswith(
            f"gene call unresolved: {NEEDS_READS}"
        ), gene


def test_a_run_from_a_file_scores_a_man_by_the_sex_it_was_given(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    """A file has no depths to measure, so nothing can contradict the run's sex (BR-251)."""
    run_id = _run_calls(genome, _gvcf(genome, tmp_path / "in"), sex="male")

    assert _statements(genome, run_id)["pgsc_calc:PGS005240"]["kind"] == "finding"


SURFACES = (
    ("dashboard",),
    ("dashboard", "--lang", "ru"),
    ("query",),
    ("query", *LOOSEST),
    ("query", *LOOSEST, "--json"),
    ("query", *LOOSEST, "--list-unassessed"),
    ("query", *LOOSEST, "--list-unassessed", "--json"),
    ("genotype", "--gene", "BRCA1"),
    ("genotype", "--gene", "BRCA1", "--json"),
    ("genotype", "--gene", "MT-TL1"),
    ("show", "pharmcat:CYP2D6"),
    ("show", "pharmcat:CYP2D6", "--json"),
    ("explain", "--dry-run"),
    ("changes", "--all", *LOOSEST),
    ("changes", "--all", *LOOSEST, "--json"),
)


@pytest.mark.parametrize("masked", [True, False], ids=["masked", "unmasked"])
def test_every_command_that_reads_a_store_opens_one_built_from_a_file(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    masked: bool,
) -> None:
    """Two runs, so that `changes` compares; chrM claims have validity limited in the mini
    ClinVar and strong here, so the default filters meet one too."""
    gvcf = _gvcf(genome, tmp_path / "in")
    if not masked:
        mask = [("chr1", REFCALL[1] - 1, REFCALL[1])]
        monkeypatch.setattr(calls, "load_mask", lambda: mask)
        shared = [("chr1", BRCA1_HET[1] - 100, BRCA1_HET[1] + 100)]
        monkeypatch.setattr(pipeline, "load_correct_copies", lambda: shared)
    for _ in range(2):
        _run_calls(genome, gvcf)
    with connect(genome.store) as con:
        con.execute(
            "UPDATE statement SET validity = 'strong' WHERE vid LIKE 'GRCh38:chrM:%'"
        )
    for module in (changes, dashboard, explain):
        monkeypatch.setattr(module, "load_paths", lambda: genome.lab.paths)
    summaries = genome.lab.paths.lab / "medlineplus" / "20261020" / MEDLINEPLUS_FILE
    write_medlineplus(summaries, summary("HFE", "x"))
    for command in SURFACES:
        args = [*command]
        if command[0] != "changes":
            args += ["--db", str(genome.store)]
        if command[0] == "dashboard":
            args += ["--out", str(tmp_path / "page.html")]
        assert cli.main(args) == 0, (command, capsys.readouterr().err)


# A sentence that speaks of a screen, or of who assessed something, and what makes it say
# that nobody looked. A new sentence about a screen that denies nothing fails below.
SPEAKS = re.compile(
    r"screen|assessed by|a Parascopy model|24 loci|скрин|провер|модели Parascopy|24 локус"
)
DENIES = re.compile(r"\b(not|no|none|whether|не|ни)\b")
NAMES = {"id", "type", "schema", "source", "source_id", "statement_id", "versions"}
GENES = ("BRCA1", "HBA1", "SLC37A4", "SMN1", "HTT", "STRC", "GBA1")


def _claims(value: Any, skip: set[str] = NAMES) -> list[str]:
    """Each sentence `value` holds that speaks of a screen and denies nothing."""
    if isinstance(value, dict):
        return [x for k, v in value.items() if k not in skip for x in _claims(v, skip)]
    if isinstance(value, list | tuple):
        return [x for v in value for x in _claims(v, skip)]
    parts = re.split(r"; |\n", value) if isinstance(value, str) else []
    return [x for x in parts if SPEAKS.search(x) and not DENIES.search(x)]


def _said(g: Genome, run_id: str, capsys: pytest.CaptureFixture[str]) -> list[str]:
    """What the statements of `run_id` and the commands that print them claim to have
    looked at. A `<tool>:screen` claim's `not_covered` is the method's own scope, beside
    its reason."""
    said: list[str] = []
    for row in _statements(g, run_id).values():
        said += _claims(
            [row["reason"], json.loads(row["claim"])], {*NAMES, "not_covered"}
        )
    here = ["--run", run_id, "--db", str(g.store)]
    for gene in GENES:
        for command in (
            ["genotype", "--gene", gene],
            ["genotype", "--gene", gene, "--json"],
            ["query", "--gene", gene, *LOOSEST, "--list-unassessed", "--json"],
        ):
            capsys.readouterr()
            assert cli.main([*command, *here]) == 0
            out = capsys.readouterr().out
            said += _claims(
                json.loads(out) if "--json" in command else out,
                {*NAMES, "claim"},
            )
    with connect(g.store) as con:
        for lang in ("en", "ru"):
            page = dashboard.payload(con, run_id, g.store.parent / "none")
            said += _claims([page[k] for k in ("not_covered", "excluded", "screened")])
            lines = page["not_covered"][lang]["all"]
            russian = [bool(re.search("[а-я]{3}", line)) for line in lines]
            assert russian == [lang == "ru"] * len(lines)
            for key in ("none_in_run", "no_exclusions"):
                assert re.search("assessed|оцен", page["messages"][lang][key]), (
                    key,
                    lang,
                )
    return said


def _gene(g: Genome, run_id: str, gene: str) -> dict[str, Any]:
    with connect(g.store) as con:
        found = carrier.genotype(con, run_id, gene=gene).gene
    assert found is not None
    return found


COUNTS = ("deletions", "copy_number", "insertions", "possible_carriers")


def test_a_run_from_a_file_never_says_a_screen_looked(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Deletions, depth, insertions, repeats and paralogs need reads: no statement, count
    or list of a run built from a file says that any was looked for."""
    run_id = _run_calls(genome, _gvcf(genome, tmp_path / "in"))

    assert _said(genome, run_id, capsys) == []
    summary = _gene(genome, run_id, "BRCA1")
    assert [summary[k] for k in COUNTS] == [None] * 4
    text = "\n".join(carrier._gene_lines("BRCA1", summary))
    assert "None" not in text and "each needing" not in text
    missing = {text for _, text in carrier.SCREENS.values()}
    assert missing <= set(summary["not_covered"])


def test_a_run_from_reads_says_only_what_its_own_screens_did(
    genome: Genome,  # noqa: F811
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Two runs of one store: the screens of the first ran, the second has no table for
    any of them. Each run's answers follow its own record."""
    cds = {
        gene: [Exon(gene, "NM_000001.1", 1, "chr1", 1000, 2000)]
        for gene in ("SMN1", "HTT", "AR")
    }
    monkeypatch.setattr(coverage, "load_cds", lambda: cds)
    lab = genome.lab.paths.lab
    ran = _run_genome(genome)
    for folder in (stage3_dir(lab), deletions_dir(lab)):
        shutil.rmtree(folder)
    for name in ("cnv", "insertions", "paralogs"):
        shutil.rmtree(tables.folder(lab, name))
    failed = _run_genome(genome)

    assert _said(genome, failed, capsys) == []
    for gene in ("SMN1", "HTT"):
        note = _gene(genome, failed, gene)["coverage"]["note"]
        assert note.startswith("not reliably assessed"), gene
    assert [_gene(genome, failed, "BRCA1")[k] for k in COUNTS] == [None] * 4
    # The first run's own answers still say what it looked at, and where it could not.
    summary = _gene(genome, ran, "SLC37A4")
    assert all(isinstance(summary[k], int) for k in COUNTS)
    assert [text for text, _ in carrier.SCREENS.values()] == [
        x for x in summary["not_covered"] if x not in carrier.NOT_COVERED
    ]
    for tool in ("deletions", "cnv", "insertions"):
        assert "SLC37A4" in carrier.SCREENS[tool][0], tool
    # The table withholds AR's locus: its tool ran and states HTT, but nothing of AR.
    notes = {
        g: _gene(genome, ran, g)["coverage"]["note"] for g in ("SMN1", "HTT", "AR")
    }
    assert notes.pop("AR").startswith("not reliably assessed: ")
    assert notes == {"SMN1": "assessed by smn", "HTT": "assessed by expansionhunter"}
    for command in ("query", "genotype"):
        capsys.readouterr()
        args = [command, "--gene", "AR", "--run", ran, "--db", str(genome.store)]
        assert cli.main(args) == 0
        out = capsys.readouterr().out
        assert "not reliably assessed: " in out and "assessed by" not in out


def test_no_step_that_reads_a_cram_starts(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    run_id = _run_calls(genome, _gvcf(genome, tmp_path / "in"))

    with connect(genome.store) as con:
        steps = set(_inputs_json(con, run_id)["steps"])
    assert not steps & {
        "align",
        "qc",
        "sex",
        "mito",
        "haplocheck",
        "haplogroup",
        "bcyrius",
        "aldy",
        "hla_reads",
        "optitype",
        "t1k",
        "pgx_phases",
        "coverage",
        "dosage",
        "hhv6",
        "phases",
    }
    assert {"call", "call_qc", "genotypes", "pharmcat", "pgsc", "vep"} <= steps
    assert genome.deepvariant.calls == 0
    assert genome.verifybamid.calls == 0
    assert genome.mutserve.runs == 0
    assert genome.whatshap.sites == []
    assert genome.stage3.runs == {}
    assert genome.deletions.runs == {}
    assert genome.slice3d.runs == {}
    assert not (genome.lab.paths.reports / "work" / "align").exists()


def test_the_run_records_the_file_it_was_built_from(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    gvcf = _gvcf(genome, tmp_path / "in")
    run_id = _run_calls(genome, gvcf)

    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)
    tools = _tools(genome, run_id)
    assert inputs["kind"] == "calls"
    assert "fastq1" not in inputs and "platform" not in inputs
    vcf = inputs["vcf"]
    assert (vcf["path"], vcf["size"]) == (str(gvcf), gvcf.stat().st_size)
    assert (vcf["caller"], vcf["version"], vcf["contigs"]) == (
        "DeepVariant",
        "1.10.0",
        "chr",
    )
    # The sample's name is the file author's text, and nothing reads it: not recorded.
    assert "NA00000" not in json.dumps(inputs)
    assert len(vcf["sha256"]) == 64
    assert 0 < vcf["autosome_covered"] < 0.01
    assert vcf["made_no_call"] == 0
    assert inputs["calibration"] == {"present": False, "reason": NEEDS_READS}
    assert inputs["haplocheck"]["status"] == "not run"
    assert inputs["sex"] == {"value": "male", "decided_by": "given"}
    assert inputs["pgx"]["phase"] == NEEDS_READS
    assert inputs["pgx"]["ugt1a1_28_trusted"] is False
    assert inputs["stage3"] == {"table": None, "reason": NEEDS_READS}
    assert inputs["deletions"] == {"table": None, "reason": NEEDS_READS}
    assert inputs["coverage"] == {"failed": NEEDS_READS}
    assert inputs["dosage"] == {"failed": NEEDS_READS}
    assert tools["calls_from"] == "DeepVariant 1.10.0"
    assert "deepvariant" not in tools


def test_a_second_run_on_the_file_builds_no_step_again(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    gvcf = _gvcf(genome, tmp_path / "in")
    _run_calls(genome, gvcf)
    run_id = _run_calls(genome, gvcf)

    with connect(genome.store) as con:
        steps = _inputs_json(con, run_id)["steps"]
    assert {name for name, step in steps.items() if not step["reused"]} == set()


def test_a_store_holds_runs_of_one_kind(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    gvcf = _gvcf(genome, tmp_path / "in")
    _run_calls(genome, gvcf)

    with pytest.raises(RunRefused) as refused:
        _run_genome(genome)
    assert str(refused.value) == (
        "this working folder holds runs built from a VCF; run the reads from another"
        " working folder, which may share the lab"
    )
    assert genome.deepvariant.calls == 0


def test_a_store_of_runs_from_reads_refuses_a_vcf(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    _run_genome(genome)

    with pytest.raises(RunRefused) as refused:
        _run_calls(genome, _gvcf(genome, tmp_path / "in"))
    assert str(refused.value) == (
        "this working folder holds runs built from reads; run a VCF from another"
        " working folder, which may share the lab"
    )
    assert not (genome.lab.paths.reports / "work" / "calls").exists()


@pytest.mark.parametrize("gone", [STORE_NAME, "snapshots"])
@pytest.mark.parametrize("first", ["reads", "calls"])
def test_the_folders_kind_outlives_its_store_and_its_snapshots(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    first: str,
    gone: str,
) -> None:
    """A run's record is kept in the store and in its snapshot. `StoreTooOld` tells the
    person to move the store aside, which leaves the snapshots `changes` compares; a
    snapshots folder removed leaves the store, whose runs the next run exports again."""
    gvcf = _gvcf(genome, tmp_path / "in")
    runs: dict[str, Callable[[], str]] = {
        "reads": lambda: _run_genome(genome),
        "calls": lambda: _run_calls(genome, gvcf),
    }
    runs.pop(first)()
    reports = genome.lab.paths.reports
    (reports / gone).rename(tmp_path / "aside")
    before = sorted(p.name for p in reports.iterdir())

    with pytest.raises(RunRefused, match="this working folder holds runs built from"):
        next(iter(runs.values()))()
    assert sorted(p.name for p in reports.iterdir()) == before


@pytest.mark.parametrize("kind", ["reads", "calls"])
def test_a_store_file_without_a_table_is_a_new_store(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    kind: str,
) -> None:
    """A run killed between creating the store file and its schema leaves this; the
    next run gives the file its schema and goes on, from reads as from a VCF."""
    store = genome.lab.paths.reports / STORE_NAME
    store.parent.mkdir(parents=True, exist_ok=True)
    duckdb.connect(str(store)).close()

    if kind == "reads":
        run_id = _run_genome(genome)
    else:
        run_id = _run_calls(genome, _gvcf(genome, tmp_path / "in"))

    with connect(store) as con:
        assert con.execute("SELECT run_id FROM run").fetchall() == [(run_id,)]


def test_a_run_goes_into_the_store_under_the_old_name(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Never into a second store beside it, also where the old one is a link to a disk not
    mounted; with both there, a run says which one it uses."""
    gvcf = _gvcf(genome, tmp_path / "in")
    new = genome.lab.paths.reports / STORE_NAME
    old = new.with_name(OLD_STORE_NAME)
    first = _run_calls(genome, gvcf)
    new.rename(old)
    second = _run_calls(genome, gvcf)
    assert not new.exists()
    with connect(old) as con:
        rows = con.execute("SELECT run_id FROM run").fetchall()
    assert {r for (r,) in rows} == {first, second}

    old.rename(tmp_path / "aside")
    old.symlink_to(tmp_path / "gone" / "store.duckdb")
    with pytest.raises(RunRefused):
        _run_calls(genome, gvcf)
    assert not new.exists() and "using" not in capsys.readouterr().err

    connect(new).close()
    _run_calls(genome, gvcf)
    assert capsys.readouterr().err.count(f"using {new}, not {old}") == 1


def test_phase_written_in_the_file_is_not_this_runs(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    """A caller that phases (PacBio's DeepVariant) writes `0|1`: the dosage is read, the
    phase is not passed on as read-backed, and the pair it would settle stays unphased."""
    pair = {str(CGD_RECESSIVE[1]), str(SECOND_RECESSIVE[1])}

    def phased(record: str) -> str:
        fields = record.split("\t")
        if fields[1] in pair:
            fields[9] = fields[9].replace("0/1", "0|1", 1)
        return "\t".join(fields)

    run_id = _run_calls(genome, _gvcf(genome, tmp_path / "in", phased))

    with connect(genome.store) as con:
        rows = [_row(con, run_id, c[0]) for c in (CGD_RECESSIVE, SECOND_RECESSIVE)]
        inputs = _inputs_json(con, run_id)
    assert [(r["gt"], r["dosage"]) for r in rows] == [("0/1", "1"), ("0/1", "1")]
    assert inputs["phased_pairs"] == {"in_trans": 0, "in_cis": 0, "unphased": 1}
    assert genome.whatshap.sites == []
    written = Path(inputs["steps"]["pharmcat"]["path"]).parent
    assert "|" not in "".join(p.read_text() for p in written.glob("*.vcf"))


def test_a_file_without_allele_depths_needs_the_sex(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    def without_ad(record: str) -> str:
        fields = record.split("\t")
        names = fields[8].split(":")
        if "AD" in names:
            at = names.index("AD")
            values = fields[9].split(":")
            fields[8] = ":".join(n for i, n in enumerate(names) if i != at)
            fields[9] = ":".join(v for i, v in enumerate(values) if i != at)
        return "\t".join(fields)

    gvcf = _gvcf(genome, tmp_path / "in", without_ad)

    with pytest.raises(RunRefused, match="give --sex male or --sex female"):
        _run_calls(genome, gvcf, sex=None)
    run_id = _run_calls(genome, gvcf)
    with connect(genome.store) as con:
        het = _row(con, run_id, BRCA1_HET[0])
        drug = _row(con, run_id, DRUG[0])
    assert (het["dosage"], het["ad"], het["level"]) == ("1", None, "medium")
    assert drug["dosage"] == "2"


def test_calls_that_are_not_a_whole_genome_are_refused(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.setattr(calls, "MIN_AUTOSOME_COVERED", 0.8)
    gvcf = _gvcf(genome, tmp_path / "in")

    with pytest.raises(RunRefused, match="not one whole germline genome") as refused:
        _run_calls(genome, gvcf)
    assert str(refused.value).startswith(f"{gvcf}: its calls cover 0.")
    assert not genome.store.exists()


def _only_a_gvcf_in_raw(g: Genome) -> Path:
    """The lab's delivery folder holding the person's gVCF and no reads."""
    raw = g.lab.paths.raw
    for reads in [*raw.glob("*.fq.gz"), *raw.glob("*.fastq.gz")]:
        reads.unlink()
    return _gvcf(g, raw)


def test_the_gvcf_in_raw_is_what_a_run_with_no_flag_and_a_refresh_read(
    genome: Genome,  # noqa: F811
) -> None:
    """`default_input` is what `genokeeper refresh` runs on: a store built from a VCF
    is refreshed from the same file, with no reads."""
    gvcf = _only_a_gvcf_in_raw(genome)

    given = pipeline.default_input(genome.lab.paths)

    assert (given.fastq1, given.fastq2) == (None, None)
    assert given.foreign is not None and given.foreign.path == gvcf


def test_a_plain_vcf_in_raw_is_refused_by_the_gate(
    genome: Genome,  # noqa: F811
) -> None:
    gvcf = _only_a_gvcf_in_raw(genome)
    plain = gvcf.with_name("person.vcf")
    plain.write_text(
        "".join(
            line
            for line in gvcf.read_text().splitlines(keepends=True)
            if "<*>\t0\t" not in line
        )
    )
    gvcf.unlink()

    with pytest.raises(RunRefused, match="lists only variant sites"):
        pipeline.default_input(genome.lab.paths)


@pytest.mark.parametrize("named", [True, False])
def test_the_run_command_builds_a_run_from_a_gvcf(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    named: bool,
) -> None:
    """Named with `--gvcf`, or the one VCF in the delivery folder with no reads there."""
    if named:
        flags = ["--gvcf", str(_gvcf(genome, tmp_path / "in"))]
    else:
        _only_a_gvcf_in_raw(genome)
        flags = []

    assert cli.main([*_cli(genome, monkeypatch), *flags]) == 0

    out = capsys.readouterr().out
    with connect(genome.store) as con:
        (run_id,) = con.execute("SELECT run_id FROM run").fetchall()[0]
        inputs = _inputs_json(con, run_id)
    assert inputs["kind"] == "calls"
    assert (
        out.count(
            "built from a VCF called by DeepVariant 1.10.0: genotypes carry no measured"
            " error rate, and results that need reads are not assessed. Whether the"
            " file was merged, normalised or lifted over after its caller wrote it"
            " cannot be checked\n"
        )
        == 1
    )
    assert f"coverage: not measured: {NEEDS_READS}\n" in out
    # Counts only: no genotype or position of the person's. The run's id holds the time and
    # the report's path a hash: digits of their own.
    said = "".join(x for x in out.splitlines() if "report: " not in x)
    said = said.replace(run_id, "")
    assert "0/1" not in said and str(BRCA1_HET[1]) not in said
    # No record of this file was under another filter: nothing is said of it.
    assert "read as no-calls" not in out


def test_the_run_says_how_many_records_it_read_as_no_calls(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """A variant record under a filter the reader does not know is read as a no-call: the
    run says how many, and nothing of the filter's name, which is the file author's text."""

    def under_a_filter(record: str) -> str:
        if not record.startswith(f"chr1\t{BRCA1_HET[1]}\t"):
            return record
        assert "\tPASS\t" in record
        return record.replace("\tPASS\t", "\tLowQual\t", 1)

    gvcf = _gvcf(genome, tmp_path / "in", under_a_filter)

    assert cli.main([*_cli(genome, monkeypatch), "--gvcf", str(gvcf)]) == 0
    assert (
        cli.main([*_cli(genome, monkeypatch), "--gvcf", str(gvcf)]) == 0
    )  # all cached

    out = capsys.readouterr().out
    line = (
        "records under another filter than PASS, RefCall and NoCall, read as"
        " no-calls (genotype unknown): 1\n"
    )
    assert out.count(line) == 2 and "LowQual" not in out
    with connect(genome.store) as con:
        run_id = con.execute(
            "SELECT run_id FROM run ORDER BY started_at DESC LIMIT 1"
        ).fetchall()[0][0]
        het = _row(con, run_id, BRCA1_HET[0])
        assert _inputs_json(con, run_id)["vcf"]["made_no_call"] == 1
    assert het["dosage"] == "unknown"


@pytest.mark.parametrize("reference", ["unmasked", "masked"])
def test_a_file_called_without_the_mask_states_no_genotype_where_reads_were_shared(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    reference: str,
) -> None:
    """GRCh38 falsely duplicates a few regions. A caller on the reference without the
    mask shares the reads of each true copy with its false one, so a variant there can
    be written as reference: no genotype of such a file is stated there, a block's
    reference among them. A file called on the masked reference is graded there as
    anywhere. The file is told by what it holds on the masked bases, here a record with
    a real base at the stand-in for a masked one."""
    if reference == "unmasked":
        mask = [("chr1", REFCALL[1] - 1, REFCALL[1])]
        monkeypatch.setattr(calls, "load_mask", lambda: mask)
    shared = [("chr1", BRCA1_HET[1] - 100, BRCA1_HET[1] + 100), ("chr1", *BLOCK)]
    monkeypatch.setattr(pipeline, "load_correct_copies", lambda: shared)
    gvcf = _gvcf(genome, tmp_path / "in")

    assert cli.main([*_cli(genome, monkeypatch), "--gvcf", str(gvcf)]) == 0

    out = capsys.readouterr().out
    with connect(genome.store) as con:
        run_id = con.execute("SELECT run_id FROM run").fetchall()[0][0]
        inputs = _inputs_json(con, run_id)
        het, block, drug = (
            _row(con, run_id, claim[0]) for claim in (BRCA1_HET, IN_BLOCK, DRUG)
        )
    left_out = "records on bases the reference masks as GRCh38's false duplications,"
    not_assessed = (
        "the file was called on a reference without that mask: genotypes in the 2"
        " regions whose reads it shares with a false copy (CBS, KCNE1, SIK1, PRODH"
        " among their genes) are not assessed from this file; a run from DNBSEQ-T7"
        " reads assesses them\n"
    )
    assert inputs["vcf"]["reference"] == reference
    assert drug["dosage"] == "2"  # outside the two regions, in either file
    if reference == "masked":
        assert inputs["vcf"]["in_mask"] == 0
        assert left_out not in out and not_assessed not in out
        assert (het["kind"], het["dosage"]) == ("finding", "1")
        assert (block["kind"], block["dosage"]) == ("non_finding", "0")
        return
    assert inputs["vcf"]["in_mask"] == 1
    assert f"{left_out} left out: 1\n" in out and not_assessed in out
    for row in (het, block):
        assert (row["kind"], row["dosage"]) == ("unassessed", "unknown")
        assert row["warnings"] == [calls.UNMASKED_REASON]


@pytest.mark.parametrize(
    ("ad", "sex"),
    [([15, 15], "female"), ([0, 30], "male")],
)
def test_the_sex_not_given_is_read_from_the_calls_on_chrx(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    ad: list[int],
    sex: str,
) -> None:
    """Allele-balanced SNVs on chrX show two X; one X leaves none. The mini chrX holds a
    handful of sites, so the least number of sites is lowered to it."""
    fasta = genome.lab.fasta
    sites = [
        genome_variant(fasta, "chrX", pos, ["A"], gt="0/1", gq=40, ad=ad)
        for pos in range(1000, 1300, 20)
        if genome_bases(fasta, "chrX", pos) != "A"
    ]
    grading = _grading()
    few = replace(grading, dosage=replace(grading.dosage, min_x_sites=5))

    run_id = _run_calls(
        genome, _gvcf(genome, tmp_path / "in", more=sites), sex=None, grading=few
    )

    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)
    assert inputs["sex"] == {"value": sex, "decided_by": SEX_FROM_CALLS}


@pytest.mark.parametrize(
    ("share", "decided"),
    [
        (calls.X_SHARE_MALE_MAX, "male"),
        (calls.X_SHARE_MALE_MAX + 0.01, None),
        (calls.X_SHARE_FEMALE_MIN - 0.01, None),
        (calls.X_SHARE_FEMALE_MIN, "female"),
    ],
)
def test_the_sex_of_calls_is_decided_by_the_two_measured_bounds(
    genome: Genome,  # noqa: F811
    monkeypatch: pytest.MonkeyPatch,
    share: float,
    decided: str | None,
) -> None:
    """A share between the bounds is neither sex: the run names `--sex`."""
    monkeypatch.setattr(pipeline, "x_het_share", lambda *_, **__: (share, 20_000))
    read = lambda: pipeline.sex_of_calls(
        genome.lab.paths.lab / "unread.vcf.gz",
        lab=genome.lab.paths.lab,
        grading=_grading(),
    )

    if decided is None:
        with pytest.raises(RunRefused, match="--sex"):
            read()
    else:
        assert read() == decided


def test_with_the_typing_table_what_calls_give_is_typed_and_what_reads_give_is_not(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    """The slice 3f table lets a run type from its calls (blood groups, ancestry) but earns
    nothing for a file's phase or UGT1A1*28, and HLA and HHV-6 read the CRAM."""
    write_slice3f(genome.lab, phase_trusted=True, ugt1a1_trusted=True)

    run_id = _run_calls(genome, _gvcf(genome, tmp_path / "in"))

    rows = _statements(genome, run_id)
    with connect(genome.store) as con:
        inputs = _inputs_json(con, run_id)
    assert inputs["slice3f"]["reason"] is None and inputs["slice3f"]["table"]
    assert (inputs["pgx"]["phase"], inputs["pgx"]["ugt1a1_28_trusted"]) == (
        NEEDS_READS,
        False,
    )
    assert {line.split("\t")[8] for line in genome.pgx.vcf} == {"GT"}
    assert not {"hla_reads", "optitype", "t1k", "hhv6"} & set(inputs["steps"])
    assert not {"optitype", "t1k"} & set(genome.pgx.runs)
    for sid in ("hla:coeliac", "hhv6:ici"):
        assert (rows[sid]["kind"], rows[sid]["reason"]) == ("unassessed", NEEDS_READS)
    assert {"bloodgroups", "admixture"} <= set(inputs["steps"])
    assert genome.typing.runs["rbceq2"] == 1
    assert rows["ancestry:admixture"]["kind"] == "finding"


def test_a_failed_import_is_refused_without_the_files_text(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The gate reads the first records; a record out of order after them stops the
    import. bcftools quotes the file in what it says, so the refusal names the import's
    own command and its status, and blames neither the file nor the disk alone."""
    monkeypatch.setattr(calls, "SAMPLE", len(genome.deepvariant.records))
    gvcf = _gvcf(genome, tmp_path / "in")
    with gvcf.open("a") as f:
        f.write(
            "chr1\t5\t.\tA\t<*>\t0\t.\tEND=6\tGT:GQ:MIN_DP:PL\t0/0:50:17:0,51,509\n"
        )

    with pytest.raises(RunRefused) as refused:
        _run_calls(genome, gvcf)

    assert re.fullmatch(
        re.escape(f"{gvcf}: could not be imported: bcftools ")
        + r"(annotate|query|filter|reheader|index|view) failed \(exit status \d+\)"
        + re.escape(
            ". The file may be cut short, damaged or out of order past its first"
            " records, or the working folder's disk full"
        ),
        str(refused.value),
    )
    assert not genome.store.exists()


# --- DRAGEN's gVCF ----------------------------------------------------------------------


def _as_dragen(record: str) -> str:
    """A DeepVariant record as DRAGEN writes one: its symbol, a block under PASS, no VAF
    or PL, and no RefCall."""
    fields = record.replace("<*>", "<NON_REF>").split("\t")
    fields[6] = {".": "PASS", "RefCall": "DRAGENSnpHardQUAL"}.get(fields[6], fields[6])
    kept = [
        (key, value)
        for key, value in zip(fields[8].split(":"), fields[9].split(":"), strict=True)
        if key not in ("VAF", "PL")
    ]
    fields[8:] = [":".join(part) for part in zip(*kept, strict=True)]
    return "\t".join(fields)


def test_a_dragen_files_calls_are_graded_as_any_other_callers(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    asked = _bounds_asked(monkeypatch)
    # The mini genome grades no indel: one is added to the sites a run reads.
    base = genome_bases(genome.lab.fasta, "chr1", BRCA1_HET[1])
    indel = ("chr1", BRCA1_HET[1], base, f"{base}A")
    sites = (*pipeline.TRAIT_ALLELES, indel)
    monkeypatch.setattr(pipeline, "TRAIT_ALLELES", sites)
    gvcf = _gvcf(genome, tmp_path / "in", _as_dragen, header=dragen.HEADER)
    run_id = _run_calls(genome, gvcf)

    assert asked == {0, calls.DRAGEN_HARD_GQ}
    with connect(genome.store) as con:
        stored = con.execute(
            "SELECT dosage, level, p_wrong, warnings FROM call WHERE run_id = ?",
            [run_id],
        ).fetchall()
        het = _row(con, run_id, BRCA1_HET[0])
        vcf = _inputs_json(con, run_id)["vcf"]
        assert _tools(genome, run_id)["calls_from"] == "DRAGEN 4.4.7"
    warning = "not calibrated: called by DRAGEN 4.4.7 outside this pipeline"
    assert {row[2] for row in stored} == {None}
    assert "high" not in {row[1] for row in stored}
    assert all((warning in row[3]) == (row[0] != "unknown") for row in stored)
    assert (het["kind"], het["dosage"], het["level"]) == ("finding", "1", "medium")
    assert (vcf["caller"], vcf["version"]) == ("DRAGEN", "4.4.7")


@pytest.mark.parametrize("hard", [True, False])
@pytest.mark.parametrize("gq", [39, 40])
@pytest.mark.parametrize("older", [True, False])
def test_a_single_letter_call_without_machine_learning_needs_gq_40_where_it_is_difficult(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    older: bool,
    gq: int,
    hard: bool,
) -> None:
    pos = BRCA1_HET[1]

    def as_dragen(record: str) -> str:
        fields = _as_dragen(record).split("\t")
        if fields[:2] == ["chr1", str(pos)]:
            sample = fields[9].split(":")
            sample[fields[8].split(":").index("GQ")] = str(gq)
            fields[9] = ":".join(sample)
        return "\t".join(fields)

    where = [("chr1", pos - 1, pos)] if hard else []
    strata = StrataIndex.from_intervals("segdup", where)
    monkeypatch.setattr(pipeline.StrataIndex, "from_beds", lambda _: strata)
    header = dragen.HEADER.replace(dragen.ML, "") if older else dragen.HEADER
    run_id = _run_calls(
        genome, _gvcf(genome, tmp_path / "in", as_dragen, header=header)
    )

    with connect(genome.store) as con:
        het = _row(con, run_id, BRCA1_HET[0])
    low = older and hard and gq == 39
    assert (het["dosage"], het["level"]) == ("1", "low" if low else "medium")


@pytest.mark.parametrize("older", [True, False])
def test_the_typing_steps_key_holds_the_bound_of_a_file_without_machine_learning(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    older: bool,
) -> None:
    """These steps keep graded calls, so another bound builds them again; a file with
    machine learning keeps the steps it has."""
    write_slice3f(genome.lab)
    keys: list[str] = []
    typing_steps = pipeline.typing_steps

    def spy(*args: Any, **kw: Any) -> Any:
        keys.append(kw["calls_key"])
        return typing_steps(*args, **kw)

    monkeypatch.setattr(pipeline, "typing_steps", spy)
    header = dragen.HEADER.replace(dragen.ML, "") if older else dragen.HEADER
    gvcf = _gvcf(genome, tmp_path / "in", _as_dragen, header=header)
    _run_calls(genome, gvcf)
    monkeypatch.setattr(calls, "DRAGEN_HARD_GQ", 50)
    _run_calls(genome, gvcf)

    assert len(keys) == 2
    assert (keys[0] != keys[1]) is older


def test_a_dragen_file_needs_the_sex(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
) -> None:
    gvcf = _gvcf(genome, tmp_path / "in", _as_dragen, header=dragen.HEADER)

    with pytest.raises(RunRefused) as refused:
        _run_calls(genome, gvcf, sex=None)

    assert str(refused.value) == (
        f"{gvcf}: a DRAGEN gVCF needs --sex male or --sex female: the check that reads the"
        " sex from the calls was measured on DeepVariant files only"
    )
    assert not (genome.lab.paths.reports / "work" / "calls").exists()


@pytest.mark.parametrize("older", [True, False])
def test_the_run_says_when_dragens_file_was_made_without_machine_learning(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    older: bool,
) -> None:
    """An easy region's grades are the same; the run says it, and records it. A refresh
    takes no `--sex`: it runs on the one this run was given."""
    header = dragen.HEADER.replace(dragen.ML, "") if older else dragen.HEADER
    raw = genome.lab.paths.raw
    for fastq in raw.glob("*.fq.gz"):
        fastq.unlink()
    gvcf = _gvcf(genome, tmp_path / "in", _as_dragen, header=header)
    gvcf.replace(raw / "person.vcf")

    command = [*_cli(genome, monkeypatch), "--sex", "male"]
    assert cli.main(command) == 0

    out = capsys.readouterr().out
    assert (calls.OLDER_SCALE_NOTE in out) is older
    assert " NoCall, or reference blocks with no evidence (GQ 0), read as" in out
    with connect(genome.store) as con:
        run_id = con.execute("SELECT run_id FROM run").fetchall()[0][0]
        het = _row(con, run_id, BRCA1_HET[0])
    assert _tools(genome, run_id).get("calls_scale") == (
        calls.OLDER_SCALE if older else None
    )
    assert (het["dosage"], het["level"]) == ("1", "medium")


@pytest.mark.parametrize("sex", ["male", "female"])
def test_a_refresh_of_a_dragen_store_runs_on_the_sex_its_newest_run_was_given(
    genome: Genome,  # noqa: F811
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    sex: str,
) -> None:
    """`genokeeper refresh` has no `--sex` to be asked for. With no run that was given
    one, nothing is guessed: the run is refused, naming the flag."""
    raw = genome.lab.paths.raw
    for fastq in raw.glob("*.fq.gz"):
        fastq.unlink()
    gvcf = _gvcf(genome, tmp_path / "in", _as_dragen, header=dragen.HEADER)
    gvcf.replace(raw / "person.vcf")
    assert pipeline.default_input(genome.lab.paths).sex is None
    other = {"male": "female", "female": "male"}[sex]
    for given in (other, sex):
        assert cli.main([*_cli(genome, monkeypatch), "--sex", given]) == 0

    found = pipeline.default_input(genome.lab.paths)

    assert found.foreign is not None and found.sex == sex
    # Another file can be another person's: its sex is not known from that run.
    with (raw / "person.vcf").open("a") as f:
        f.write((raw / "person.vcf").read_text().splitlines()[-1] + "\n")
    assert pipeline.default_input(genome.lab.paths).sex is None
