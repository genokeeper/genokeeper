"""Slice 3f's calibration table (`genokeeper.calibrate.slice3f`): each measure at its edge,
the versions it is measured under, and the table written whole and read back. Every input is
synthetic: the calibration itself runs on the trio's data, never in a test."""

import gzip
import hashlib
import json
import shutil
from collections.abc import Callable, Mapping
from dataclasses import replace
from pathlib import Path
from typing import Any

import pysam
import pytest
from fixtures.genome_mini import write_placeholder

from genokeeper import calibrate, cli, containers, masking, pipeline
from genokeeper.align import DNBSEQ, ILLUMINA
from genokeeper.ancestry.archaic import ArchaicShare
from genokeeper.bloodgroups import Rbceq2Positions, SystemCall
from genokeeper.calibrate import (
    BENCH_BED,
    TRUTH_VCF,
    build,
    hg004_truth,
    layout,
    records,
    slice3f,
    tables,
)
from genokeeper.calibrate.records import Record, library_dir, write_record
from genokeeper.calibrate.slice3f import (
    ARCHAIC_KEY,
    CHRM_KEY,
    DQ_KEY,
    HHV6_KEY,
    LIBRARIES,
    ROH_KEY,
    SPIKE,
    Slice3fTable,
    grid_step,
    measure_archaic,
    measure_bloodgroups,
    measure_chrm_floor,
    measure_haplocheck,
    measure_hhv6,
    measure_hla,
    measure_phase,
    measure_roh,
    measure_ugt1a1,
    mixture_level,
    open_slice3f,
    phase_bound,
    phase_notes,
    phase_report,
    slice3f_versions,
    write_slice3f,
)
from genokeeper.calibrate.stage3 import hg002_truth
from genokeeper.calibrate.tables import (
    Current,
    open_table,
    stale_tables,
    write_table,
)
from genokeeper.checksum import bgzf_text_sha256_cached, sha256_cached, sha256_file
from genokeeper.config import (
    Hhv6Thresholds,
    RohThresholds,
    grch38_fasta,
    load_grading,
    load_paths,
)
from genokeeper.containers import IMAGES, DockerUnavailable
from genokeeper.genotype.gvcf import Allele, Called
from genokeeper.haplocheck import Haplocheck
from genokeeper.hhv6 import Hhv6Call
from genokeeper.masking import masked_bed
from genokeeper.mito import MitoCall
from genokeeper.pgx.hla import HlaCall, t1k_index
from genokeeper.pgx.hla_typing import TAG_RSIDS, load_hg002_truth
from genokeeper.pgx.pharmcat import UGT1A1_28, positions_path
from genokeeper.pipeline import RunRefused, TypingResults, _Step
from genokeeper.roh import Run
from genokeeper.store.db import Kind, Level, RowType
from genokeeper.tools import ToolFailed
from genokeeper.typing_files import typing_files, write_af_file

TRUTH = load_hg002_truth()
GOOD_TAGS = dict.fromkeys(TAG_RSIDS, True)


# --- HLA ----------------------------------------------------------------------------------


def _hg002_calls() -> tuple[dict[str, HlaCall], dict[str, HlaCall]]:
    """OptiType's and T1K's calls on HG002 matching its published types (maternal first);
    T1K's maternal DQA1 is the full-sequence name, one of the truth's two."""
    optitype = {gene: TRUTH[gene] for gene in ("HLA-A", "HLA-B", "HLA-C")}
    t1k = {**optitype, "HLA-DQA1": ("*01:05", "*03:01")}
    t1k |= {gene: TRUTH[gene] for gene in ("HLA-DQB1", "HLA-DRB1")}
    return optitype, t1k


def _parent(side: int, other: str) -> tuple[dict[str, HlaCall], dict[str, HlaCall]]:
    """A parent's calls: carrying HG002's allele from that side (0 maternal, 1 paternal),
    with `other` as its second allele at every gene."""
    optitype, t1k = _hg002_calls()

    def carry(calls: dict[str, HlaCall]) -> dict[str, HlaCall]:
        return {gene: (call[side], other) for gene, call in calls.items()}

    return carry(optitype), carry(t1k)


def _trio() -> dict[str, tuple[dict[str, HlaCall], dict[str, HlaCall]]]:
    return {
        "pcrfree": _hg002_calls(),
        "hg003": _parent(1, "*02:01"),
        "hg004": _parent(0, "*02:01"),
    }


def _tags(**libraries: Mapping[str, bool | None]) -> dict[str, dict[str, bool | None]]:
    return {lib: dict(libraries.get(lib, GOOD_TAGS)) for lib in LIBRARIES}


def test_hla_withheld_on_truth_mismatch() -> None:
    """HG002's calls matching the published types withhold nothing; OptiType's HLA-B off
    by one allele withholds HLA-B alone, and T1K's DQB1 off withholds DQB1 (class II read by
    T1K alone)."""
    assert measure_hla(_trio(), TRUTH, _tags()) == {}
    calls = _trio()
    optitype, t1k = calls["pcrfree"]
    calls["pcrfree"] = ({**optitype, "HLA-B": ("*35:01", "*38:01")}, t1k)
    withheld = measure_hla(calls, TRUTH, _tags())
    assert list(withheld) == ["HLA-B"]
    assert withheld["HLA-B"].startswith("not covered: OptiType")
    calls = _trio()
    optitype, t1k = calls["pcrfree"]
    calls["pcrfree"] = (optitype, {**t1k, "HLA-DQB1": ("*05:01", "*03:01")})
    assert list(measure_hla(calls, TRUTH, _tags())) == ["HLA-DQB1"]
    # Equivalent names that span the truth and another allele do not match.
    calls["pcrfree"] = (optitype, {**t1k, "HLA-DQB1": ("*05:01", "*03:02,*03:01")})
    assert list(measure_hla(calls, TRUTH, _tags())) == ["HLA-DQB1"]


def test_hla_trio_inconsistency_withholds() -> None:
    """HG004 not carrying HG002's maternal HLA-A (by either caller) withholds HLA-A, even
    with HG002's own call right; a parent's gene left uncalled withholds too."""
    calls = _trio()
    optitype, t1k = calls["hg004"]
    calls["hg004"] = ({**optitype, "HLA-A": ("*02:01", "*03:01")}, t1k)
    withheld = measure_hla(calls, TRUTH, _tags())
    assert list(withheld) == ["HLA-A"]
    assert "HG004" in withheld["HLA-A"]
    calls = _trio()
    optitype, t1k = calls["hg003"]
    calls["hg003"] = (optitype, {g: c for g, c in t1k.items() if g != "HLA-DQA1"})
    assert list(measure_hla(calls, TRUTH, _tags())) == ["HLA-DQA1"]


def test_hla_dq_tags_graded_only_inside_a_benchmark() -> None:
    """R2: a tag SNP called differently from a truth withholds DQ; a tag no library's
    benchmark covers with a matching call (rs2187668 and rs4639334 in v5.0q's gap) withholds
    DQ naming it, unless another library's benchmark grades it."""
    gap = {**GOOD_TAGS, "rs2187668": None, "rs4639334": None}
    graded_by_parents = _tags(pcrfree=gap)
    assert measure_hla(_trio(), TRUTH, graded_by_parents) == {}
    nowhere = _tags(pcrfree=gap, hg003=gap, hg004={**GOOD_TAGS, "rs2187668": None})
    withheld = measure_hla(_trio(), TRUTH, nowhere)
    assert list(withheld) == [DQ_KEY]
    assert "rs2187668" in withheld[DQ_KEY]
    assert "rs4639334" not in withheld[DQ_KEY]
    wrong = measure_hla(_trio(), TRUTH, _tags(hg003={**GOOD_TAGS, "rs7454108": False}))
    assert list(wrong) == [DQ_KEY]
    assert "rs7454108" in wrong[DQ_KEY]


# --- UGT1A1*28 and phase ------------------------------------------------------------------


def test_ugt1a1_outside_benchmark_not_trusted() -> None:
    """Review Focus 4: every library agreeing with a truth that carries TA7 is trusted, but
    not when one library's site lies outside its benchmark."""
    ours = {"pcrfree": "TA6/TA6", "hg003": "TA7/TA6", "hg004": "TA6/TA6"}
    truth = {"pcrfree": "TA6/TA6", "hg003": "TA6/TA7", "hg004": "TA6/TA6"}
    inside = dict.fromkeys(LIBRARIES, True)
    assert measure_ugt1a1(ours, truth, inside) is True
    assert measure_ugt1a1(ours, truth, {**inside, "hg004": False}) is False
    assert measure_ugt1a1({**ours, "hg003": None}, truth, inside) is False
    assert measure_ugt1a1({**ours, "hg003": "TA6/TA6"}, truth, inside) is False


def test_ugt1a1_reference_only_truth_not_trusted() -> None:
    """Every library and truth TA6/TA6, all agreeing: a measure that saw no TA7 proves
    nothing about it."""
    same = dict.fromkeys(LIBRARIES, "TA6/TA6")
    assert measure_ugt1a1(same, same, dict.fromkeys(LIBRARIES, True)) is False


def test_phase_needs_twenty_pairs() -> None:
    assert measure_phase({"DPYD": (15, 0), "CYP2C9": (5, 0)}) == (True, {})
    assert measure_phase({"DPYD": (19, 0)}) == (False, {})
    assert measure_phase({}) == (False, {})


def test_a_phase_disagreement_withholds_its_gene_and_many_withhold_all() -> None:
    """BR-265: a wrong pair has its cause at its place, so its gene is withheld and the
    others stand on their own pairs; the whole goes when the rate may be higher than twenty
    pairs with none wrong leave possible."""
    trusted, withheld = measure_phase({"DPYD": (20, 0), "CYP2C9": (50, 1)})
    assert trusted and set(withheld) == {"phase:CYP2C9"}
    assert "1 of 51" in withheld["phase:CYP2C9"]
    trusted, withheld = measure_phase(
        {"DPYD": (351, 1), "CYP2C9": (71, 1), "RYR1": (90, 0)}
    )
    assert trusted and set(withheld) == {"phase:CYP2C9", "phase:DPYD"}
    assert measure_phase({"DPYD": (20, 0), "CYP2C9": (5, 1)}) == (False, {})
    assert measure_phase({"DPYD": (90, 0), "CYP2C9": (30, 30)}) == (False, {})


def test_a_phase_bound_says_how_little_a_few_pairs_show() -> None:
    """The highest error rate that gives no more wrong pairs than seen one time in 20."""
    assert phase_bound(2) == pytest.approx(0.776, abs=0.001)
    assert phase_bound(74) == pytest.approx(0.0397, abs=0.0001)
    assert phase_bound(351, 1) == pytest.approx(0.0134, abs=0.0001)
    assert phase_bound(0) == 1.0
    assert 0.29 < phase_bound(1200, 500) < 0.32  # too many pairs for a float's range


# --- chrM ---------------------------------------------------------------------------------

EXPECTED = frozenset({100, 200})


def _mixed(level: float, called: float | None = None) -> list[MitoCall]:
    """A mixture's calls at the expected positions, each at `called` (default `level`)."""
    at = level if called is None else called
    return [MitoCall(pos, "A", "G", at, 2000) for pos in sorted(EXPECTED)]


def _grid(missing_at: float = 0.02) -> dict[float, list[MitoCall]]:
    """Mixtures at levels near the grid; the one at `missing_at` misses position 200."""
    levels = (0.021, 0.049, 0.098, 0.203)
    found = {level: _mixed(level) for level in levels}
    low = next(level for level in levels if grid_step(level) == missing_at)
    found[low] = _mixed(low)[:1]
    return found


def test_chrm_floor_raised_by_false_heteroplasmy() -> None:
    """Every expected position called from the 0.05 mixture gives 0.05; a false
    heteroplasmy at 0.06 in an unmixed library raises it to the step above, 0.10. A call
    outside half to twice its mixture's level does not count."""
    assert measure_chrm_floor(_grid(), EXPECTED, []) == 0.05
    assert measure_chrm_floor(_grid(), EXPECTED, [0.03, 0.06]) == 0.10
    off = _grid()
    off[0.049] = _mixed(0.049, called=0.11)
    assert measure_chrm_floor(off, EXPECTED, []) == 0.10


def test_chrm_floor_none_above_grid() -> None:
    """A false heteroplasmy at 0.25 (or at 0.20) leaves no floor; so does no mixture
    passing."""
    assert measure_chrm_floor(_grid(), EXPECTED, [0.25]) is None
    assert measure_chrm_floor(_grid(), EXPECTED, [0.20]) is None
    none_pass = {level: calls[:1] for level, calls in _grid().items()}
    assert measure_chrm_floor(none_pass, EXPECTED, []) is None
    assert measure_chrm_floor(_grid(), frozenset(), []) is None  # nothing to measure


def test_mixture_level_from_counts() -> None:
    assert mixture_level(9_000, 1_000) == pytest.approx(0.10)


def test_grid_step_of_level() -> None:
    assert grid_step(0.093) == 0.10
    assert grid_step(0.07) == 0.05
    assert grid_step(0.012) is None


def _flag(contaminated: bool) -> Haplocheck:
    return Haplocheck(contaminated, 0.1 if contaminated else None, "H1", "H2")


def test_haplocheck_missed_mixture_withholds() -> None:
    """At floor 0.10 the 0.10 mixture unflagged withholds the heteroplasmies; only the 0.05
    mixture unflagged (below the floor) withholds nothing."""
    missed = {0.049: _flag(False), 0.098: _flag(False), 0.203: _flag(True)}
    reason = measure_haplocheck(missed, 0.10)
    assert reason == "not covered: haplocheck missed a 0.10 mixture in calibration"
    low_only = {0.049: _flag(False), 0.098: _flag(True), 0.203: _flag(True)}
    assert measure_haplocheck(low_only, 0.10) is None


# --- HHV-6, ROH and the archaic share ------------------------------------------------------


def test_hhv6_background_ceiling() -> None:
    """The highest background ratio times `background_factor`: 0.004–0.01 gives 0.03; one
    library at 0.2 gives 0.6, at or above `min_ratio`, which withholds HHV-6."""
    grading = Hhv6Thresholds()
    ceiling, why = measure_hhv6(
        {"pcrfree": 0.004, "hg003": 0.01, "hg004": 0.006}, grading
    )
    assert (ceiling, why) == (pytest.approx(0.03), None)
    ceiling, why = measure_hhv6(
        {"pcrfree": 0.004, "hg003": 0.2, "hg004": 0.006}, grading
    )
    assert ceiling == pytest.approx(0.6)
    assert why is not None and why.startswith("not covered:")


MB = 1_000_000
ROH = RohThresholds()
CHROM, START, END = SPIKE


def _run(start: int, length: int, chrom: str = "chr5") -> Run:
    return Run(chrom, start, start + length - 1, length, 80.0)


def _spiked() -> dict[str, list[Run]]:
    return {lib: [_run(START, END - START + 1, CHROM)] for lib in LIBRARIES}


def _roh(ours: Mapping[str, list[Run]], truth: Mapping[str, list[Run]]) -> str | None:
    return measure_roh(ours, truth, _spiked(), SPIKE, ROH)


def test_roh_false_long_run() -> None:
    """A run of ours of `min_run` or more that no truth run of 1 Mb or more overlaps by half
    its length withholds ROH; one a truth run covers by half keeps it."""
    truth = {lib: [_run(10 * MB, 4 * MB)] for lib in LIBRARIES}
    covered = {lib: [_run(9 * MB, 6 * MB)] for lib in LIBRARIES}
    assert _roh(covered, truth) is None
    false = {**covered, "hg004": [_run(40 * MB, 6 * MB)]}
    why = _roh(false, truth)
    assert why is not None and "hg004" in why.lower() and "false" in why


def test_roh_missed_truth_run() -> None:
    """A truth run of 6 Mb with no run of ours withholds ROH."""
    truth = {lib: [_run(10 * MB, 6 * MB)] for lib in LIBRARIES}
    ours = {lib: [_run(10 * MB, 6 * MB)] for lib in LIBRARIES}
    assert _roh(ours, truth) is None
    why = _roh({**ours, "hg003": []}, truth)
    assert why is not None and "missed" in why


def test_roh_spike_missed() -> None:
    """The spiked calls' longest run covering 80% of the 12 Mb spike withholds ROH; one
    covering it whole keeps it."""
    nothing: dict[str, list[Run]] = {lib: [] for lib in LIBRARIES}
    assert measure_roh(nothing, nothing, _spiked(), SPIKE, ROH) is None
    short = {**_spiked(), "pcrfree": [_run(START - 2_400_000, 12 * MB, CHROM)]}
    why = measure_roh(nothing, nothing, short, SPIKE, ROH)
    assert why is not None and "spike" in why
    assert ROH_KEY == "ROH"


def test_archaic_outside_published_band() -> None:
    """Published 0.015: 0.016 is kept, 0.030 and 0.007 are each withheld."""
    assert measure_archaic({"pcrfree": 0.016, "hg003": 0.015}, 0.015) is None
    for off in (0.030, 0.007):
        why = measure_archaic({"pcrfree": 0.016, "hg004": off}, 0.015)
        assert why is not None and "hg004" in why.lower()
    assert ARCHAIC_KEY == "neanderthal"


# --- blood groups ---------------------------------------------------------------------------


def test_bloodgroup_system_mismatch_withheld() -> None:
    """A system any library calls differently from RBCeq2 on its truth is withheld; one
    measured nowhere (None: a no-call position on either side) is withheld too, and so is
    one neither side typed anywhere; agreeing systems are not."""
    a, o = SystemCall("ABO*A1.01/ABO*O.01.01", "A"), SystemCall("ABO*O/ABO*O", "O")
    fy, untyped = SystemCall("FY*02/FY*02", "Fy(a-b+)"), SystemCall(None, None)
    ours = {lib: {"ABO": a, "FY": fy, "KEL": None, "LU": untyped} for lib in LIBRARIES}
    truth = {lib: {"ABO": a, "FY": fy, "KEL": None, "LU": untyped} for lib in LIBRARIES}
    truth["hg003"] = {**truth["hg003"], "ABO": o}
    withheld = measure_bloodgroups(ours, truth)
    assert sorted(withheld) == ["ABO", "KEL", "LU"]
    assert "HG003" in withheld["ABO"] and withheld["KEL"].startswith("not covered")
    assert withheld["LU"] == "not covered: LU not typed in calibration"


# --- the table and its versions -------------------------------------------------------------


def make_lab(lab: Path) -> Path:
    """A lab with every input `slice3f_versions` reads, each a tiny file, and the three
    called libraries' records (HG002 PCR-free, HG003, HG004) on its FASTA."""
    fasta = grch38_fasta(lab)
    files = [
        fasta,
        t1k_index(lab),
        positions_path(lab),
        *typing_files(lab).required(),
        *hg002_truth(lab),
        layout(lab)["truth"] / TRUTH_VCF,
        layout(lab)["truth"] / BENCH_BED,
        *hg004_truth(lab),
    ]
    for path in files:
        write_placeholder(path)
    masked_bed(lab).write_text("")
    for key in LIBRARIES:
        folder = library_dir(lab, key)
        cram, gvcf = (
            folder / "lib.cram",
            folder / "call" / f"c-{key}" / "sample.g.vcf.gz",
        )
        gvcf.parent.mkdir(parents=True, exist_ok=True)
        cram.write_text("cram\n")
        gvcf.write_text("gvcf\n")
        write_record(
            lab,
            key,
            Record(
                cram=str(cram),
                key=f"align-{key}",
                metrics={"mean_depth": 30.0},
                gvcf=str(gvcf),
                reference_sha256=sha256_file(fasta),
                accepted=True,
                snp_f1=0.995 if key == "hg004" else None,
                replaced=None,
            ),
        )
    return lab


def test_versions_cover_every_resource_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The versions name the images, the FASTA, each library's CRAM and calls keys, each
    truth file and the [hhv6], [roh] and [mito] floor values; a new file under
    `resources/hla/` or a changed `[hhv6] background_factor` changes them."""
    lab = make_lab(tmp_path / "lab")
    resources = tmp_path / "resources"
    for name in slice3f.RESOURCE_DIRS:
        (resources / name).mkdir(parents=True)
        (resources / name / "a.tsv").write_text(f"{name}\n")
    monkeypatch.setattr(slice3f, "RESOURCES", resources)
    grading = load_grading()
    first = slice3f_versions(lab, grading)
    assert first["pcrfree:cram"] == "align-pcrfree"
    assert first["hg004:calls"] == "c-hg004"
    assert "pcr:cram" not in first
    assert {"optitype", "t1k", "hmmix", "fasta", "[hhv6]", "[roh]"} <= set(first)
    assert "resources/hla/a.tsv" in first
    (resources / "hla" / "b.tsv").write_text("new\n")
    assert slice3f_versions(lab, grading) != first
    (resources / "hla" / "b.tsv").unlink()
    assert slice3f_versions(lab, grading) == first
    more = replace(grading, hhv6=Hhv6Thresholds(background_factor=4.0))
    assert slice3f_versions(lab, more) != first
    floor = replace(grading, mito=replace(grading.mito, heteroplasmy_floor=0.2))
    assert slice3f_versions(lab, floor) != first
    homoplasmy = replace(grading, mito=replace(grading.mito, min_homoplasmy=0.8))
    assert slice3f_versions(lab, homoplasmy) != first
    assert slice3f_versions(lab, replace(grading, p_low=0.05)) != first


def test_run_reads_no_calibration_file(tmp_path: Path) -> None:
    """Ruling R22: once the table is written, a library's CRAM and gVCF and a truth file
    removed leave the run's table current (record keys, recorded truth digests), and
    `calibrate` agrees; a truth file that is there is still compared."""
    lab = make_lab(tmp_path / "lab")
    grading = load_grading()
    table = Slice3fTable({}, True, True, 0.05, 0.03)
    versions = slice3f_versions(lab, grading)
    write_table(lab, "slice3f", lambda s: write_slice3f(s, table), versions)
    for path in library_dir(lab, "hg003").rglob("*"):
        if path.suffix in (".cram", ".gz"):
            path.unlink()
    truth = slice3f.truths(lab)["hg004"][0]
    truth.unlink()
    assert open_slice3f(lab, grading) == (versions, table, None)
    assert isinstance(open_table(lab, "slice3f"), Current)
    truth.write_text("another")
    assert not isinstance(open_table(lab, "slice3f"), Current)


_INDEX = {"A*01": "ACGT", "B*07": "GGCA", "C*04": "TTAG"}


def _fasta_of(alleles: Mapping[str, str]) -> str:
    return "".join(f">{name} 1 0 3\n{seq}\n" for name, seq in alleles.items())


def test_another_build_of_the_t1k_index_keeps_the_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """BR-261: T1K writes the same alleles in another order at every build. A table measured
    on Linux stays current on a Mac that built its own index."""
    lab = make_lab(tmp_path / "lab")
    grading = load_grading()
    table = Slice3fTable({}, True, True, 0.05, 0.03)

    def machine(amd64: bool) -> None:
        monkeypatch.setattr(containers, "AMD64", amd64)
        images, _ = containers.tables(amd64=amd64)
        for name in slice3f.SLICE3F_IMAGES:
            monkeypatch.setitem(IMAGES, name, images[name])

    machine(amd64=True)
    t1k_index(lab).write_text(_fasta_of(_INDEX))
    versions = slice3f_versions(lab, grading)
    write_table(lab, "slice3f", lambda s: write_slice3f(s, table), versions)
    t1k_index(lab).write_text(_fasta_of(dict(reversed(_INDEX.items()))))
    assert open_slice3f(lab, grading) == (versions, table, None)
    assert "slice3f" not in stale_tables(lab)
    machine(amd64=False)
    assert open_slice3f(lab, grading)[1:] == (table, None)


@pytest.mark.parametrize(
    "other",
    [
        _fasta_of({**_INDEX, "B*07": "GGCC"}),  # one base
        _fasta_of({**_INDEX, "B*07": "ACGT", "A*01": "GGCA"}),  # names exchanged
        _fasta_of(_INDEX).replace("B*07 1 0 3", "B*07 1 0 2"),  # an exon's place
        _fasta_of({k: v for k, v in _INDEX.items() if k != "C*04"}),  # one allele fewer
        _fasta_of(_INDEX) + _fasta_of({"A*01": "ACGT"}),  # one twice
        _fasta_of(_INDEX)[:-2],  # cut short inside the last allele
        "",
    ],
)
def test_another_or_a_damaged_t1k_index_makes_the_table_stale(
    tmp_path: Path, other: str
) -> None:
    lab = make_lab(tmp_path / "lab")
    grading = load_grading()
    table = Slice3fTable({}, True, True, 0.05, 0.03)
    t1k_index(lab).write_text(_fasta_of(_INDEX))
    versions = slice3f_versions(lab, grading)
    write_table(lab, "slice3f", lambda s: write_slice3f(s, table), versions)
    t1k_index(lab).write_text(other)
    reason = open_slice3f(lab, grading)[2]
    assert reason is not None and reason.startswith("stale: t1k_index changed")
    t1k_index(lab).unlink()
    reason = open_slice3f(lab, grading)[2]
    assert reason is not None and reason.startswith("slice 3f not run: ")
    assert t1k_index(lab).name in reason


def _with_an_af_file(tmp_path: Path) -> tuple[Path, Path, bytes]:
    """A lab with a slice 3f table, its African frequency file real and of several BGZF
    blocks, that file and its text."""
    lab = make_lab(tmp_path / "lab")
    af = typing_files(lab).af_file("AFR")
    afreq = tmp_path / "in.afreq"
    afreq.write_text(
        "#CHROM\tID\tREF\tALT\tALT_FREQS\tPOS\n"
        + "".join(f"1\t.\tA\tG\t0.{n * 7919 % 10**6:06}\t{n}\n" for n in range(1, 9000))
    )
    write_af_file(afreq, af)
    table = Slice3fTable({}, True, True, 0.05, 0.03)
    versions = slice3f_versions(lab, load_grading())
    write_table(lab, "slice3f", lambda s: write_slice3f(s, table), versions)
    with gzip.open(af) as f:
        return lab, af, f.read()


def test_other_compression_of_the_frequency_files_keeps_the_table(
    tmp_path: Path,
) -> None:
    """BR-263: another zlib writes the same rows as other bytes, and its index then holds
    other offsets."""
    lab, af, text = _with_an_af_file(tmp_path)
    index = af.with_name(f"{af.name}.tbi")
    before = af.read_bytes(), index.read_bytes()
    with pysam.BGZFile(str(af), "w1") as out:  # type: ignore[no-untyped-call]
        out.write(text)
    pysam.tabix_index(str(af), seq_col=0, start_col=1, end_col=1, force=True)  # type: ignore[no-untyped-call]
    assert af.read_bytes() != before[0] and index.read_bytes() != before[1]
    assert open_slice3f(lab, load_grading())[2] is None


def test_a_digest_of_the_files_bytes_is_not_taken_for_its_texts(tmp_path: Path) -> None:
    """A lab of an earlier release remembers the frequency files' bytes in the same cache
    (BR-263): the two digests keep names of their own, whichever came first."""
    lab, af, text = _with_an_af_file(tmp_path)
    of_text, of_bytes = hashlib.sha256(text).hexdigest(), sha256_file(af)
    assert of_text != of_bytes
    for digests in (
        (sha256_cached, bgzf_text_sha256_cached),
        (bgzf_text_sha256_cached, sha256_cached),
    ):
        cache = tmp_path / f"{digests[0].__name__}.json"
        for digest in digests * 2:
            wanted = of_bytes if digest is sha256_cached else of_text
            assert digest(af, cache) == wanted
    cache = layout(lab)["fastq"].parents[1] / slice3f.IDENTITIES
    cache.unlink()
    sha256_cached(af, cache)
    assert open_slice3f(lab, load_grading())[2] is None


def test_other_or_damaged_frequency_files_do_not_keep_the_table(tmp_path: Path) -> None:
    """Another row makes the table stale; a file or index cut anywhere (at a block's end and
    without the end marker alone too), with a flipped bit, empty or gone is named."""
    lab, af, text = _with_an_af_file(tmp_path)
    index = af.with_name(f"{af.name}.tbi")
    whole = af.read_bytes()
    with pysam.BGZFile(str(af), "w") as out:  # type: ignore[no-untyped-call]
        out.write(text.replace(b"0.007919", b"0.007918", 1))
    reason = open_slice3f(lab, load_grading())[2]
    assert reason is not None
    assert reason.startswith("stale: typing:roh/af.AFR.tsv.gz changed")
    af.write_bytes(whole)
    assert open_slice3f(lab, load_grading())[2] is None
    for path in (af, index):
        good = path.read_bytes()
        first_block = int.from_bytes(good[16:18], "little") + 1
        assert first_block <= len(good) - 28
        flipped = bytearray(good)
        flipped[40] ^= 1
        for bad in (
            good[:first_block],
            good[:-28],
            good[: len(good) // 2],
            bytes(flipped),
            b"",
        ):
            path.write_bytes(bad)
            reason = open_slice3f(lab, load_grading())[2]
            assert reason is not None and reason.startswith("slice 3f not run: ")
            assert path.name in reason
            assert "slice3f" in stale_tables(lab)
        path.unlink()
        reason = open_slice3f(lab, load_grading())[2]
        assert reason is not None and path.name in reason
        path.write_bytes(good)
        assert open_slice3f(lab, load_grading())[2] is None


def test_a_change_to_the_traits_makes_the_table_stale(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The run, `genokeeper calibrate` and the refresh plan read one rule."""
    lab = make_lab(tmp_path / "lab")
    grading = load_grading()
    table = Slice3fTable({}, True, True, 0.05, 0.03)
    versions = slice3f_versions(lab, grading)
    write_table(lab, "slice3f", lambda s: write_slice3f(s, table), versions)
    assert "slice3f" not in stale_tables(lab)
    changed = tmp_path / "changed" / "resources"
    shutil.copytree(slice3f.RESOURCES, changed)
    with (changed / "traits" / "traits.tsv").open("a", encoding="utf-8") as f:
        f.write("# one more line\n")
    monkeypatch.setattr(slice3f, "RESOURCES", changed)
    reason = open_slice3f(lab, grading)[2]
    assert reason is not None
    assert reason.startswith("stale: resources/traits/traits.tsv")
    assert "slice3f" in stale_tables(lab)


def test_table_round_trip(tmp_path: Path) -> None:
    """Written through `tables.write_table` and read back unchanged; other versions make
    it stale."""
    lab = tmp_path / "lab"
    table = Slice3fTable(
        withheld={CHRM_KEY: "not covered: x", HHV6_KEY: "not covered: y"},
        ugt1a1_trusted=True,
        phase_trusted=False,
        chrm_floor=None,
        hhv6_background=None,
        report={"phase": {"agree": 3, "disagree": 0}},
    )
    assert Slice3fTable.from_json(table.to_json()) == table
    versions = {"fasta": "f", "t1k": "t"}
    write_table(lab, "slice3f", lambda s: write_slice3f(s, table), versions)
    found = open_table(lab, "slice3f", versions=versions)
    assert isinstance(found, Current)
    assert Slice3fTable.from_json((found.folder / "table.json").read_text()) == table
    stale = open_table(lab, "slice3f", versions={**versions, "fasta": "g"})
    assert not isinstance(stale, Current) and stale.reason.startswith("stale: fasta")


# --- Task 16: the typing steps, build_slice3f and the registration ---------------------------

HG002_FIXTURES = Path(__file__).parent / "fixtures" / "hg002"
HMMIX_HEADER = (
    "chrom\tstart\tend\tlength\tstate\tmean_prob\tsnps\tadmixpopvariants"
    "\tAltaiNeandertal\tChagyrskaya-Phalanx\tDenisova\tVindija33.19\n"
)
ABO_ALLELE = ("chr9", 10, "C", "CA")


def _ref_call(_allele: object = None) -> Called:
    return Called("0/0", "0", RowType.PASS, 50, 30, None, None, ())


def _rbceq2_tables(_vcf: Path, out: Path) -> Path:
    out.mkdir(parents=True, exist_ok=True)
    for suffix in ("_geno.tsv", "_pheno_alphanumeric.tsv", "_pheno_numeric.tsv"):
        shutil.copy(
            HG002_FIXTURES / f"hg002.rbceq2{suffix}.txt", out / f"rbceq2{suffix}"
        )
    return out


def _fake_typing_tools(monkeypatch: pytest.MonkeyPatch) -> None:
    """Every tool `typing_steps` runs, faked at its wrapper in the pipeline's namespace:
    each writes what its reader takes."""

    def write(path: Path, text: str) -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    def reads(_cram: Path, _fasta: Path, out: Path) -> tuple[Path, Path]:
        return write(out / "unmapped_1.fq", "@r\n"), write(
            out / "unmapped_2.fq", "@r\n"
        )

    def hla_reads(_cram: Path, _fasta: Path, out: Path) -> tuple[Path, Path]:
        return write(out / "hla_1.fq", "@r\n"), write(out / "hla_2.fq", "@r\n")

    def optitype(_fq1: Path, _fq2: Path, out: Path) -> dict[str, HlaCall]:
        write(
            out / "optitype_result.tsv",
            "\tA1\tA2\tB1\tB2\tC1\tC2\tReads\tObjective\n"
            "0\tA*01:01\tA*26:01\tB*35:08\tB*38:01\tC*04:01\tC*12:03\t9\t9.0\n",
        )
        return {}

    def t1k(_fq1: Path, _fq2: Path, out: Path, *, index: Path) -> dict[str, HlaCall]:
        write(
            out / "t1k_genotype.tsv",
            "HLA-DQB1\t2\tHLA-DQB1*05:01:01\t9\t60\tHLA-DQB1*03:02:01\t9\t60\n",
        )
        return {}

    def coverage(_bam: Path, out: Path) -> Path:
        return write(
            out,
            "#rname\tstartpos\tendpos\tnumreads\tcovbases\tcoverage\tmeandepth\n"
            "NC_001664.4\t8090\t151288\t0\t0\t0\t0.0\nNC_000898.1\t8794\t153321\t1\t1\t0\t0.15\n",
        )

    def hmmix(_vcf: Path, _files: Path, out: Path) -> Path:
        return write(
            out / "decoded.diploid.txt",
            HMMIX_HEADER
            + "chr1\t0\t1000000\t1000000\tArchaic\t0.9\t9\t9\t9\t1\t1\t1\n",
        )

    for name, fake in {
        "extract_hla_reads": hla_reads,
        "run_optitype": optitype,
        "run_t1k": t1k,
        "extract_unmapped": reads,
        "align_viral": lambda _a, _b, _f, out, threads: write(out, "bam"),
        "viral_coverage": coverage,
        "sites_vcf": lambda _g, _af, _fa, out, **_kw: write(out, "sites"),
        "run_roh": lambda _v, _af, out: write(
            out, "RG\tsample\tchr1\t100\t6000100\t6000001\t50\t80.0\n"
        ),
        "rbceq2_positions": lambda _fasta: Rbceq2Positions(
            alleles=(ABO_ALLELE,),
            systems={ABO_ALLELE[:2]: frozenset({"ABO"})},
            unchecked={"FY": ("chr1:159205735:193bp>T",)},
        ),
        "calls_at": lambda _g, alleles, **_kw: {a: _ref_call() for a in alleles},
        "run_rbceq2": _rbceq2_tables,
        "pruned_alleles": lambda _bim: [("chr1", 100, "A", "G")],
        "to_bed": lambda _vcf, out: write(out, "bed"),
        "read_groups": lambda _path: ("AFR", "CSA", "EAS", "EUR", "MID"),
        "run_projection": lambda _b, _p, _k, _o: (
            dict.fromkeys(("AFR", "CSA", "EAS", "MID"), 0.0) | {"EUR": 1.0}
        ),
        "run_hmmix": hmmix,
    }.items():
        monkeypatch.setattr(pipeline, name, fake)


def _typing(lab: Path, work: Path) -> tuple[TypingResults, dict[str, _Step]]:
    gvcf = lab / "calls" / "sample.g.vcf.gz"
    gvcf.parent.mkdir(parents=True, exist_ok=True)
    for path in (gvcf, gvcf.with_name("sample.vcf.gz")):
        path.write_text("calls\n")
    return pipeline.typing_steps(
        work,
        cram=lab / "lib.cram",
        cram_key="align-key",
        fasta=grch38_fasta(lab),
        fasta_sha="fasta-sha",
        vcf=gvcf.with_name("sample.vcf.gz"),
        gvcf=gvcf,
        calls_key="calls-key",
        mean_depth=30.0,
        population="EUR",
        male=True,
        lab=lab,
        grading=load_grading(),
        threads=2,
        table=None,
        level=lambda _a, _c: Level.HIGH,
        tools={"samtools": "1.22", "bwa": "0.7.19"},
    )


def test_typing_step_keys(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """Each tool is one cached step, its results parsed; changing RBCeq2's image changes
    the blood-group step's key alone, and a rebuilt panel reference (fastmixture's P file)
    the admixture step's alone. The HLA steps are keyed as `outside_steps` keys them."""
    lab = make_lab(tmp_path / "lab")
    _fake_typing_tools(monkeypatch)
    work = tmp_path / "work"
    results, steps = _typing(lab, work)
    assert results.failed == {}
    assert set(steps) == {
        "hla_reads",
        "optitype",
        "t1k",
        "hhv6",
        "roh_sites",
        "roh",
        "bloodgroups",
        "admixture",
        "archaic",
    }
    assert results.optitype is not None and results.optitype["HLA-B"] == (
        "*35:08",
        "*38:01",
    )
    assert results.t1k == {"HLA-DQB1": ("*05:01", "*03:02")}
    assert results.hhv6 is not None and results.hhv6.ratio == pytest.approx(0.01)
    assert results.roh is not None and results.roh[0].length == 6_000_001
    assert results.bloodgroups is not None and results.bloodgroups["ABO"].genotype
    assert results.bloodgroup_unchecked == {"FY": ("chr1:159205735:193bp>T",)}
    assert results.admixture is not None and results.admixture["EUR"] == 1.0
    assert results.archaic is not None and results.archaic.neanderthal_bp == 1_000_000
    keys = {name: step.key for name, step in steps.items()}
    reads_key = pipeline._key(  # pyright: ignore[reportPrivateUsage]
        "hla_reads",
        pipeline.HLA_READS_STEP_VERSION,
        "align-key",
        "1.22",
        "fasta-sha",
        json.dumps(pipeline.MHC_REGION),
    )
    assert keys["hla_reads"] == reads_key
    monkeypatch.setitem(IMAGES, "rbceq2", "genomelab/rbceq2:rebuilt")
    _, again = _typing(lab, work)
    changed = {name for name, step in again.items() if step.key != keys[name]}
    assert changed == {"bloodgroups"}
    monkeypatch.setitem(IMAGES, "rbceq2", IMAGES["rbceq2"])
    typing_files(lab).reference_p().write_text("a rebuilt panel reference\n")
    _, rebuilt = _typing(lab, work)
    changed = {name for name, step in rebuilt.items() if step.key != again[name].key}
    assert changed == {"admixture"}


def test_t1k_s_step_follows_the_alleles_not_their_order(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """BR-267: T1K reads the index in one order, so a build in another order keeps its
    result, a result of an earlier release, keyed by the file's bytes, is not taken, and
    another allele runs it again."""
    lab = make_lab(tmp_path / "lab")
    _fake_typing_tools(monkeypatch)

    def key(alleles: Mapping[str, str]) -> str:
        t1k_index(lab).write_text(_fasta_of(alleles))
        return _typing(lab, tmp_path / "work")[1]["t1k"].key

    first = key(_INDEX)
    assert key(dict(reversed(_INDEX.items()))) == first
    assert key({**_INDEX, "B*07": "GGCC"}) != first
    key(_INDEX)
    reads = _typing(lab, tmp_path / "work")[1]["hla_reads"].key
    for version in ("1", pipeline.T1K_STEP_VERSION):
        parts = [reads, IMAGES["t1k"], sha256_file(t1k_index(lab))]
        assert first != pipeline._key("t1k", version, *parts)  # pyright: ignore[reportPrivateUsage]


def test_typing_step_failure_kept(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A tool that fails is in `failed` with its line and its field None; the others run.
    Docker not running refuses."""
    lab = make_lab(tmp_path / "lab")
    _fake_typing_tools(monkeypatch)

    def broken(_vcf: Path, _out: Path) -> Path:
        raise ToolFailed(3, ["rbceq2"], "", "bad VCF\n")

    monkeypatch.setattr(pipeline, "run_rbceq2", broken)
    results, steps = _typing(lab, tmp_path / "work")
    assert results.failed == {"RBCeq2": "exit 3: bad VCF"}
    assert results.bloodgroups is None and "bloodgroups" not in steps
    assert results.admixture is not None

    def down(*_args: object, **_kwargs: object) -> None:
        raise DockerUnavailable("Docker is not running")

    monkeypatch.setattr(pipeline, "run_hmmix", down)
    with pytest.raises(RunRefused, match="Docker is not running"):
        _typing(lab, tmp_path / "work2")


def test_slice3f_registered(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    """`TABLES["slice3f"]` needs nothing; `genokeeper calibrate --only slice3f` builds it
    once (its builder faked), with no flag of 3f's own."""
    assert tables.TABLES["slice3f"].needs == ()
    seen: list[tuple[Path, int | None]] = []

    def fake(lab: Path, *, grading: object = None, threads: int | None = None) -> Path:
        seen.append((lab, threads))
        return lab

    lab = tmp_path / "lab"
    monkeypatch.setattr(build, "build_slice3f", fake)
    monkeypatch.setattr(build, "load_paths", lambda: replace(load_paths(), lab=lab))
    assert cli.main(["calibrate", "--only", "slice3f", "--threads", "2"]) == 0
    assert seen == [(lab, 2)]


def _good_typing(key: str) -> TypingResults:
    optitype, t1k = _trio()[key]
    return TypingResults(
        optitype=optitype,
        t1k=t1k,
        hhv6=Hhv6Call("HHV-6B", 0.01, Kind.NON_FINDING),
        roh=[],
        bloodgroups={"ABO": SystemCall("ABO*O.01.01/ABO*O.01.01", "O")},
        bloodgroup_uncovered={},
        bloodgroup_unchecked={},
        admixture={"EUR": 0.9, "MID": 0.1},
        archaic=ArchaicShare(60_000_000, 2_000_000, 0.0118),
        failed={},
    )


def _fake_build(
    lab: Path, monkeypatch: pytest.MonkeyPatch, typed: list[str]
) -> dict[str, list[str]]:
    """The tools `build_slice3f` runs, faked in its namespace, and its library reads
    spied on; returns the keys each read was asked for."""
    read: dict[str, list[str]] = {"aligned": [], "called": []}

    def spy[T](kind: str, real: Callable[[Path, str], T]) -> Callable[[Path, str], T]:
        def wrapped(lab: Path, key: str) -> T:
            read[kind].append(key)
            return real(lab, key)

        return wrapped

    monkeypatch.setattr(build, "read_aligned", spy("aligned", records.read_aligned))
    monkeypatch.setattr(build, "read_called", spy("called", records.read_called))

    def typing_steps(
        work: Path, **kwargs: Any
    ) -> tuple[TypingResults, dict[str, _Step]]:
        assert kwargs["with_fine"] is False  # the fine reference never gates this table
        key = next(k for k in LIBRARIES if library_dir(lab, k) == work)
        typed.append(key)
        sites = work / "sites.vcf.gz"
        sites.write_text("sites\n")
        return _good_typing(key), {"roh_sites": _Step(f"sites-{key}", sites, False)}

    def write(path: Path, text: str = "x\n") -> Path:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text)
        return path

    hg003_homoplasmy = MitoCall(16_000, "C", "T", 0.99, 2000)
    noise = MitoCall(300, "A", "G", 0.012, 2000)

    def chrm(source: Path, _fasta: Path, out: Path, **_kw: object) -> list[MitoCall]:
        out.mkdir(parents=True, exist_ok=True)
        if "hg003" in str(source):
            return [hg003_homoplasmy]
        if source.name.startswith("mix"):
            level = float(source.name.removeprefix("mix").removesuffix(".bam"))
            return [replace(hg003_homoplasmy, level=level)]
        return [noise]

    def samtools(args: list[str]) -> str:
        if args[1:3] == ["view", "-c"]:
            name = Path(args[3]).name
            if name.startswith("hg002"):
                return "9000"
            if name.startswith("hg003"):
                return "10000"
            target = float(name.removeprefix("mix").split(".hg003")[0])
            return str(round(9000 * target / (1 - target)))
        return ""

    fakes: dict[str, Any] = {
        "typing_steps": typing_steps,
        "genome_tool_versions": lambda: {"samtools": "1.22", "bwa": "0.7.19"},
        "calls_at": lambda _g, alleles, **_kw: {a: _ref_call() for a in alleles},
        "truth_calls": lambda _v, _b, alleles, **_kw: {a: _ref_call() for a in alleles},
        "truth_ta": lambda _vcf: "TA6/TA6",
        "inside": lambda _v, _b, out: write(out),
        "truth_sites_vcf": lambda _t, _b, _af, out: write(out),
        "spike": lambda _v, _region, out: write(out),
        "run_roh": lambda _v, _af, out: write(out, ""),
        "rbceq2_positions": lambda _fasta: Rbceq2Positions((ABO_ALLELE,), {}, {}),
        "run_rbceq2": _rbceq2_tables,
        "call_chrm": chrm,
        "run_haplocheck": lambda vcf, _out: Haplocheck(
            "mix" in str(vcf), None, "H1", None
        ),
        "run_tool": samtools,
        "het_snvs": lambda _vcf, _regions, **_kw: set(),
        "gene_regions": lambda _path: [],
        "phase_sites": lambda *_args, **_kw: {},
        "truth_haplotypes": lambda _v, _b, _sites: {},
        "trio_haplotypes": lambda _sites, **_kw: {},
    }
    for name, fake in fakes.items():
        monkeypatch.setattr(build, name, fake)
    return read


@pytest.mark.parametrize("platform", [DNBSEQ, ILLUMINA])
def test_build_measures_three_libraries(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, platform: str
) -> None:
    """With the tools faked, `build_slice3f` reads HG002 PCR-free, HG003 and HG004 (never
    HG002's PCR library), runs the typing steps on each, and writes a table the run's own
    versions open."""
    monkeypatch.setattr(calibrate, "platform", platform)
    monkeypatch.setattr(records, "called_here", lambda *_a: True)  # tools faked
    lab = make_lab(tmp_path / "lab")
    for vcf, bench in slice3f.truths(lab).values():
        Path(f"{vcf}.tbi").write_text("index\n")
        bench.write_text("chr2\t0\t242000000\nchr6\t0\t171000000\n")
    typed: list[str] = []
    read = _fake_build(lab, monkeypatch, typed)
    folder = build.build_slice3f(lab, grading=load_grading(), threads=2)
    assert typed == list(LIBRARIES)
    assert set(read["aligned"]) == set(read["called"]) == set(LIBRARIES)
    _, table, why = open_slice3f(lab)
    assert why is None and table is not None
    assert folder == tables.folder(lab, "slice3f")
    assert (folder / "report.txt").is_file()
    # HG002's HLA and every tag match; TA6 alone is never trusted; no phase pair.
    assert not any(k.startswith("HLA-") or k == DQ_KEY for k in table.withheld)
    assert (table.ugt1a1_trusted, table.phase_trusted) == (False, False)
    assert table.hhv6_background == pytest.approx(0.03)
    assert table.chrm_floor == 0.02
    assert table.report["population"].startswith("EUR")


def test_roh_leaves_the_correct_copies_out_of_the_v4_truths(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """HG003's and HG004's ROH truth loses the correct copies, and is read again when they
    change; HG002's v5.0q benchmark is copied as it is and is not."""
    monkeypatch.setattr(records, "called_here", lambda *_a: True)  # tools faked
    lab = make_lab(tmp_path / "lab")
    whole = "chr2\t0\t242000000\nchr21\t44100000\t44300000\nchr6\t0\t171000000\n"
    for vcf, bench in slice3f.truths(lab).values():
        Path(f"{vcf}.tbi").write_text("index\n")
        bench.write_text(whole)
    _fake_build(lab, monkeypatch, [])
    scored: list[tuple[str, str]] = []
    real = build.truth_sites_vcf

    def spy(truth: Path, bench: Path, af: Path, out: Path) -> Path:
        library = next(k for k in LIBRARIES if library_dir(lab, k) in bench.parents)
        scored.append((library, bench.read_text()))
        return real(truth, bench, af, out)

    monkeypatch.setattr(build, "truth_sites_vcf", spy)
    build.build_slice3f(lab, grading=load_grading(), threads=2)
    without = whole.replace(
        "chr21\t44100000\t44300000\n", "chr21\t44253497\t44300000\n"
    )
    assert dict(scored) == {"pcrfree": whole, "hg003": without, "hg004": without}
    scored.clear()
    other = tmp_path / "other.tsv"
    other.write_text("chrom\tstart\tend\n")
    monkeypatch.setattr(masking, "CORRECT_COPY_RESOURCE", other)
    build.build_slice3f(lab, grading=load_grading(), threads=2)
    assert dict(scored) == {"hg003": whole, "hg004": whole}


def test_roh_compares_three_files_cut_to_one_benchmark(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`ours` and `spiked` come from the sites cut to the bed the truth is cut to, and each
    `bcftools roh` reads its own file (BR-034)."""
    monkeypatch.setattr(records, "called_here", lambda *_a: True)  # tools faked
    lab = make_lab(tmp_path / "lab")
    for vcf, bench in slice3f.truths(lab).values():
        Path(f"{vcf}.tbi").write_text("index\n")
        bench.write_text("chr2\t0\t242000000\n")
    _fake_build(lab, monkeypatch, [])
    calls: dict[str, list[tuple[Any, ...]]] = {}

    def record(name: str) -> None:
        real = getattr(build, name)

        def spy(*args: Any) -> Any:
            calls.setdefault(name, []).append(args)
            return real(*args)

        monkeypatch.setattr(build, name, spy)

    for name in ("inside", "truth_sites_vcf", "spike", "run_roh"):
        record(name)
    build.build_slice3f(lab, grading=load_grading(), threads=2)
    assert len(calls["inside"]) == len(LIBRARIES)
    read: list[Path] = []
    for (sites, bed, ours), truth, spiked in zip(
        calls["inside"], calls["truth_sites_vcf"], calls["spike"], strict=True
    ):
        assert sites != ours
        assert truth[1] == bed
        assert spiked[0] == ours
        read += [ours, truth[3], spiked[2]]
    assert [args[0] for args in calls["run_roh"]] == read


def test_build_slice3f_refuses_missing_library(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A library 3c has not called is refused with 3c's own line naming the command that
    supplies it, before any tool runs; no table is written."""
    monkeypatch.setattr(records, "called_here", lambda *_a: True)  # tools faked
    lab = make_lab(tmp_path / "lab")
    typed: list[str] = []
    _fake_build(lab, monkeypatch, typed)
    gvcf = records.read_record(lab, "hg004")
    assert gvcf is not None and gvcf.gvcf is not None
    Path(gvcf.gvcf).unlink()
    with pytest.raises(
        RunRefused,
        match=(
            r"^HG004 is not called; move \S+/hg004/pcrfree/aligned\.json aside, then run "
            r"`python -m genokeeper\.calibrate\.hg002 align hg004`$"
        ),
    ):
        build.build_slice3f(lab, grading=load_grading(), threads=2)
    assert typed == []
    assert not tables.folder(lab, "slice3f").exists()


def test_truth_readers(tmp_path: Path) -> None:
    """The calibration's truth side: an allele's copies inside the benchmark (none where
    the truth calls nothing, unknown outside), the UGT1A1 TA repeat from a truth's own
    spelling (C>CAT is TA7) and from our calls at PharmCAT's three ALTs, the phased
    truth's haplotypes, and cis/trans compared between neighbours of one phase set."""
    text = (
        "##fileformat=VCFv4.2\n##contig=<ID=chr2>\n##contig=<ID=chr6>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG003\n"
        "chr2\t233760233\t.\tC\tCAT\t.\tPASS\t.\tGT\t0|1\n"
        "chr6\t32638107\t.\tC\tT\t.\tPASS\t.\tGT\t1|0\n"
        "chr6\t32713706\t.\tT\tC\t.\tPASS\t.\tGT\t0/1\n"
    )
    plain = tmp_path / "truth.vcf"
    plain.write_text(text)
    vcf = Path(pysam.tabix_index(str(plain), preset="vcf", force=True))
    bed = tmp_path / "bench.bed"
    bed.write_text("chr2\t0\t242000000\nchr6\t32600000\t32700000\n")
    dq25, dq8, absent = (
        ("chr6", 32638107, "C", "T"),
        ("chr6", 32713706, "T", "C"),
        ("chr6", 32650000, "A", "G"),
    )
    found = build.truth_calls(
        vcf, bed, [dq25, dq8, absent], haploid=lambda _c, _p: False
    )
    assert [found[a].dosage for a in (dq25, dq8, absent)] == ["1", "unknown", "0"]
    assert build.truth_ta(vcf) == "TA6/TA7"

    def at(dosages: tuple[str, str, str]) -> dict[Allele, Called]:
        return {
            a: replace(_ref_call(), dosage=d)
            for a, d in zip(UGT1A1_28, dosages, strict=True)
        }

    assert build.ours_ta(at(("0", "1", "0"))) == "TA6/TA7"
    assert build.ours_ta(at(("2", "1", "0"))) is None
    assert build.ours_ta(at(("unknown", "0", "0"))) is None
    assert build.truth_haplotypes(vcf, bed, [dq25, dq8]) == {dq25: 0}
    a, b, c = (("chr6", p, "A", "G") for p in (100, 200, 300))
    ours = {a: (1, 0), b: (1, 1), c: (2, 0)}
    assert build.compare_phase(ours, {a: 0, b: 1, c: 0}) == (1, 0)
    assert build.compare_phase(ours, {a: 0, b: 0, c: 0}) == (0, 1)


def test_phase_compares_every_snv_of_the_genes(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """BR-036: PharmCAT's own positions gave one pair on HG002. Every heterozygous SNV of
    its genes is compared, but CYP2D6's, which PharmCAT takes from outside alone, and with the
    truth's own phase: here ours alternates, and the truth differs at the last SNV and does
    not phase the one before it. One more SNV lies past the benchmark's end, where the truth
    says nothing for certain: not compared."""
    gvcf = tmp_path / "sample.g.vcf.gz"
    gvcf.write_bytes(b"calls")
    positions = positions_path(tmp_path)
    positions.parent.mkdir(parents=True)
    with gzip.open(positions, "wt") as out:
        for chrom, pos, gene in (("chr1", 5000, "DPYD"), ("chr22", 9000, "CYP2D6")):
            out.write(f"{chrom}\t{pos}\t.\tA\tG\t.\tPASS\tPX={gene}\tGT\t0/0\n")
    snvs: list[Allele] = [("chr1", 5000 + n, "A", "G") for n in range(23)]

    def het(
        _vcf: Path, regions: list[tuple[str, int, int]], *, p_low: float
    ) -> set[Allele]:
        assert p_low == 0.01
        assert regions == [("chr1", 4000, 6000)]
        return set(snvs)

    def phase(*args: Any, p_low: float) -> dict[Allele, tuple[int, int]]:
        assert args[3] == snvs
        return {site: (1, n % 2) for n, site in enumerate(snvs)}

    monkeypatch.setattr(build, "het_snvs", het)
    monkeypatch.setattr(build, "phase_sites", phase)
    genotypes = ["0|1" if n % 2 else "1|0" for n in range(23)]
    genotypes[20], genotypes[21] = "0/1", "1|0"
    truth = tmp_path / "t.vcf"
    truth.write_text(
        "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n"
        + "".join(
            f"chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t{gt}\n"
            for (_, pos, _, _), gt in zip(snvs, genotypes, strict=True)
        )
    )
    vcf = Path(pysam.tabix_index(str(truth), preset="vcf", force=True))
    bench = tmp_path / "t.bed"
    bench.write_text("chr1\t0\t5021\n")
    phased = build._phased_genes(
        tmp_path,
        "pcrfree",
        (tmp_path / "s.cram", "key", {}, gvcf),
        fasta_sha="f",
        p_low=0.01,
    )
    assert set(phased) == {"DPYD"}
    truth_of = build.truth_haplotypes(vcf, bench, list(phased["DPYD"]))
    assert build.compare_phase(phased["DPYD"], truth_of) == (19, 1)


def test_the_trio_phases_a_parent(tmp_path: Path) -> None:
    """BR-265: HG003's and HG004's truth holds no phase. Where a parent is heterozygous,
    the child's copies less what the other parent can have given leave the allele passed on;
    those of two sites came on one copy. Unknown where all three are heterozygous, where a
    genotype is outside a benchmark, and where the three cannot be a family's."""
    cases = {  # parent, other parent, child, the haplotype ALT is on (0: the one passed on)
        100: ("0/1", "0/0", "0/1", 0),
        110: ("0/1", "0/0", "0/0", 1),
        120: ("0/1", "1/1", "1/1", 0),
        130: ("0/1", "1/1", "0/1", 1),
        140: ("0/1", "0/1", "1/1", 0),
        150: ("0/1", "0/1", "0/0", 1),
        160: ("0/1", "0/1", "0/1", None),
        170: ("0/1", "0/0", "1/1", None),
        180: ("1/1", "0/0", "0/1", None),
        300: ("0/1", "0/0", "0/1", None),  # past the benchmark's end
    }
    bench = tmp_path / "b.bed"
    bench.write_text("chr1\t0\t200\n")
    truths = []
    for n in range(3):
        rows = [
            f"chr1\t{pos}\t.\tA\tG\t.\tPASS\t.\tGT\t{case[n]}\n"
            for pos, case in cases.items()
            if case[n] != "0/0"
        ]
        plain = tmp_path / f"{n}.vcf"
        plain.write_text(
            "##fileformat=VCFv4.2\n##contig=<ID=chr1>\n"
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts\n" + "".join(rows)
        )
        truths.append((Path(pysam.tabix_index(str(plain), preset="vcf")), bench))
    parent, other, child = truths
    sites: list[Allele] = [("chr1", pos, "A", "G") for pos in cases]
    found = build.trio_haplotypes(sites, parent=parent, other=other, child=child)
    assert found == {
        ("chr1", pos, "A", "G"): case[3]
        for pos, case in cases.items()
        if case[3] is not None
    }


def test_a_drug_gene_says_what_its_phase_was_measured_on() -> None:
    """Where the reads put two or more of a person's variants of a gene on its copies, the
    result says on how many pairs that was checked in this gene, or that none was; a withheld
    gene says why. One variant, or two in different phase sets, rests on no phase."""
    table = Slice3fTable(
        withheld={"phase:DPYD": "1 of 9 pairs of sites phased against the truth"},
        ugt1a1_trusted=True,
        phase_trusted=True,
        chrm_floor=None,
        hhv6_background=None,
        report={
            "phase": phase_report(
                {
                    "pcrfree": {"DPYD": (8, 1), "CYP2C9": (0, 0), "NUDT15": (0, 0)},
                    "hg003": {"DPYD": (0, 0), "CYP2C9": (11, 0), "NUDT15": (0, 0)},
                    "hg004": {"DPYD": (0, 0), "CYP2C9": (63, 0), "NUDT15": (0, 0)},
                }
            )
        },
    )
    genes = [
        ("CYP2C9", "chr10", 1, 99), ("DPYD", "chr1", 1, 99), ("NUDT15", "chr13", 1, 99),
        ("TPMT", "chr6", 1, 99), ("CFTR", "chr7", 1, 99),
    ]  # fmt: skip
    het: list[Allele] = [
        (chrom, pos, "A", "G") for _, chrom, _, _ in genes for pos in (10, 20)
    ]
    het.append(("chr10", 30, "A", "G"))  # a third variant of CYP2C9, not placed
    phases = {a: (10, 0) for a in het[:-1] if a[0] in ("chr10", "chr13")}
    phases |= {a: (a[1], 0) for a in het if a[0] == "chr6"}
    notes = phase_notes(table, genes, het, phases)
    assert set(notes) == {"CYP2C9", "DPYD", "NUDT15"}
    assert "74 pairs of sites in this gene, none wrong" in notes["CYP2C9"]
    assert "up to 4.0%" in notes["CYP2C9"]
    assert "for 2 of the gene's 3 heterozygous" in notes["CYP2C9"]
    assert "for 2 of the gene's 2 heterozygous" in notes["NUDT15"]
    assert "not joined" not in notes["CYP2C9"]
    four: list[Allele] = [("chr10", pos, "A", "G") for pos in (10, 20, 30, 40)]
    apart = phase_notes(table, genes, four, {a: (a[1] // 30, 0) for a in four})
    assert "for 4 of the gene's 4 heterozygous" in apart["CYP2C9"]
    assert "in 2 groups not joined to each other" in apart["CYP2C9"]
    assert "no pair of sites in this gene" in notes["NUDT15"]
    assert "83 pairs in other genes, 1 wrong" in notes["NUDT15"]
    assert "1 of 9 pairs" in notes["DPYD"]


def test_the_phase_report_keeps_hg002_alone_beside_the_trio() -> None:
    """The old rule's counts (HG002's pairs, no gene told apart) stay in the report, each
    gene's pairs by library, and the genes without one."""
    counts = {
        "pcrfree": {"DPYD": (190, 0), "CYP2C9": (0, 0), "F2": (0, 0)},
        "hg003": {"DPYD": (100, 0), "CYP2C9": (11, 0), "F2": (0, 0)},
        "hg004": {"DPYD": (99, 0), "CYP2C9": (62, 1), "F2": (0, 0)},
    }
    report = phase_report(counts)
    assert report["hg002_alone"] == {"agree": 190, "disagree": 0, "trusted": True}
    assert report["genes"]["CYP2C9"] == {
        "pcrfree": [0, 0], "hg003": [11, 0], "hg004": [62, 1], "error_at_most": 0.0625,
    }  # fmt: skip
    assert report["genes"]["DPYD"]["error_at_most"] == pytest.approx(
        phase_bound(389), abs=1e-4
    )
    assert report["no_pair"] == ["F2"]


def test_a_damaged_frequency_file_refuses_the_calibration(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """In words that name the file, before anything runs (BR-263)."""
    monkeypatch.setattr(records, "called_here", lambda *_a: True)  # tools faked
    lab = make_lab(tmp_path / "lab")
    for vcf, _ in slice3f.truths(lab).values():
        Path(f"{vcf}.tbi").write_text("index\n")
    af = typing_files(lab).af_file("EUR")
    af.write_bytes(af.read_bytes()[:-28])
    with pytest.raises(RunRefused, match=r"af\.EUR\.tsv\.gz is damaged.*bootstrap\.sh"):
        build.build_slice3f(lab, grading=load_grading(), threads=2)
