"""Illumina's calling path and calibration, chosen by platform, beside DNBSEQ's, whose
arguments, keys and folders stay as they were."""

import hashlib
import json
import shutil
from dataclasses import asdict, replace
from datetime import UTC, datetime
from functools import partial
from pathlib import Path

import pytest
from fixtures.genome_mini import GenomeLab, write_calibration, write_lab

from genokeeper import align as align_module
from genokeeper import calibrate, containers, pipeline, refresh
from genokeeper.align import DNBSEQ, ILLUMINA
from genokeeper.calibrate import build, hg002, records, tables
from genokeeper.calibrate import sample as calibrate_sample
from genokeeper.call.deepvariant import CHECKPOINT_FILES, deepvariant_args
from genokeeper.checksum import sha256_file
from genokeeper.config import GRADING_FILE, IlluminaBounds, load_grading
from genokeeper.containers import IMAGES
from genokeeper.history import Snapshot
from genokeeper.pipeline import RunRefused

FASTQ_SHAS: dict[str, str] = dict.fromkeys(("fastq1", "fastq2", "fasta"), "0" * 64)
WGS = "the DeepVariant image's WGS model"
# Every table but the one that uses no reads, which both platforms share.
MEASURED_ON_READS = [name for name in tables.TABLES if name != "ancestry_fine"]
ASK = "run `genokeeper calibrate --platform illumina`"


@pytest.fixture
def mini(tmp_path: Path) -> GenomeLab:
    """The mini GRCh38 lab with a DNBSEQ small-variant table of its own pipeline."""
    lab = write_lab(tmp_path)
    write_calibration(lab, tmp_path / "scratch")
    return lab


@pytest.fixture
def illumina(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(calibrate, "platform", ILLUMINA)


# --- the calling path ----------------------------------------------------------------------


def _align_key(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, platform: str | None
) -> tuple[str, str]:
    """The align step's key, and the platform its read group gets."""
    got: list[str] = []

    def align(*args: Path, platform: str, **_k: object) -> Path:
        got.append(platform)
        args[3].write_text("")
        return args[3]

    monkeypatch.setattr(pipeline, "align", align)
    step = partial(
        pipeline.align_step, **({} if platform is None else {"platform": platform})
    )(
        tmp_path / f"work-{platform}",
        fastq1=tmp_path,
        fastq2=tmp_path,
        fasta=tmp_path,
        shas=FASTQ_SHAS,
        versions={"bwa": "1", "samtools": "1"},
        threads=1,
    )
    return step.key, got[0]


def test_the_alignment_s_key_holds_only_another_platform(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    # The key of these inputs before the platform was a choice: kept alignments stay valid.
    before = "595fec1009aaf2f5c503b9810b9bb6833c4c3eaca7ce7e5f9021d3e74a71053c"
    assert _align_key(tmp_path, monkeypatch, None) == (before, DNBSEQ)
    assert _align_key(tmp_path, monkeypatch, DNBSEQ) == (before, DNBSEQ)
    key, platform = _align_key(tmp_path, monkeypatch, ILLUMINA)
    assert key != before and platform == ILLUMINA


@pytest.mark.parametrize(
    ("platform", "group"), [(DNBSEQ, "PL:DNBSEQ"), (ILLUMINA, "PL:ILLUMINA")]
)
def test_the_read_group_names_the_platform(platform: str, group: str) -> None:
    assert align_module.read_group("s", platform) == f"@RG\\tID:s\\tSM:s\\t{group}"


def test_deepvariant_s_model_is_the_platform_s(tmp_path: Path) -> None:
    def args(checkpoint: Path | None) -> list[str]:
        return deepvariant_args(
            tmp_path / "sample.cram",
            tmp_path / "ref.fa",
            tmp_path,
            checkpoint=checkpoint,
            male=False,
            par_bed=tmp_path / "par38.bed",
            threads=6,
        )

    dnbseq = [
        "/opt/deepvariant/bin/run_deepvariant",
        "--model_type=WGS",
        "--customized_model=/model/weights-51-0.995354.ckpt",
        "--ref=/ref/ref.fa",
        "--reads=/reads/sample.cram",
        "--output_vcf=/out/sample.vcf.gz",
        "--output_gvcf=/out/sample.g.vcf.gz",
        "--num_shards=6",
        "--make_examples_extra_args=gvcf_gq_binsize=1",
        "--intermediate_results_dir=/out/intermediate",
    ]
    assert args(tmp_path / "weights-51-0.995354.ckpt") == dnbseq
    assert args(None) == [a for a in dnbseq if "customized_model" not in a]


def test_the_call_s_key_holds_the_model(tmp_path: Path) -> None:
    for name in CHECKPOINT_FILES:
        (tmp_path / name).write_text("placeholder\n")
    sha = hashlib.sha256(b"placeholder\n").hexdigest()
    checkpoint = tmp_path / "weights-51-0.995354.ckpt"
    t7, own = (
        pipeline.call_key("k", "f", c, tmp_path / "ids", "female", load_grading())
        for c in (checkpoint, None)
    )

    def key(model: str) -> str:
        parts = ["k", IMAGES["deepvariant"], "f", model, "female", "{}"]
        return pipeline._key("call", pipeline.CALL_STEP_VERSION, *parts)

    assert t7 == key(pipeline._key(*(f"{name}:{sha}" for name in CHECKPOINT_FILES)))
    assert own == key(WGS)


# --- the tables ----------------------------------------------------------------------------


def test_a_t7_table_is_refused_for_illumina_reads(mini: GenomeLab) -> None:
    lab = mini.paths.lab
    versions = {
        platform: pipeline.calibration_versions(
            lab,
            tools=pipeline.genome_tool_versions(),
            identities=mini.paths.repo / "ids.json",
            platform=platform,
        )
        for platform in (DNBSEQ, ILLUMINA)
    }
    assert "platform" not in versions[DNBSEQ]  # no table of today goes stale
    assert versions[ILLUMINA] == versions[DNBSEQ] | {
        "platform": ILLUMINA,
        "checkpoint_md5": WGS,
    }
    assert pipeline.open_calibration(lab, versions[DNBSEQ]) is not None
    with pytest.raises(RunRefused, match="stale: checkpoint_md5, platform changed"):
        pipeline.open_calibration(lab, versions[ILLUMINA])


def test_each_platform_s_samples_and_tables_lie_apart(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def places() -> list[Path]:
        return [
            *(records.library_dir(tmp_path, key) for key in records.RECORDED),
            *(tables.folder(tmp_path, name) for name in MEASURED_ON_READS),
        ]

    dnbseq = places()
    root = tmp_path / "calibration"
    assert dnbseq[0] == root / "hg002" / "pcrfree"
    monkeypatch.setattr(calibrate, "platform", ILLUMINA)
    assert places() == [root / ILLUMINA / p.relative_to(root) for p in dnbseq]
    assert tables.folder(tmp_path, "ancestry_fine") == root / "ancestry_fine"


# --- the libraries -------------------------------------------------------------------------


def test_illumina_s_libraries_take_the_same_places(illumina: None) -> None:
    """The same four keys, so every table's builder reads them as it reads DNBSEQ's."""
    chosen = hg002.libraries()
    assert tuple(chosen) == records.RECORDED
    for key, library in chosen.items():
        assert library.name == key and library.sample == records.label(key)[:5]
        assert library.sex == ("female" if key == "hg004" else "male")
        assert library.calls == (key != "pcr")
        assert all(len(md5) == 32 for md5 in library.md5s)
        assert min(library.sizes) > 35_000_000_000
    assert len({u for x in chosen.values() for u in x.urls}) == 8
    assert hg002.library_sex("hg003") == "male"


def test_only_illumina_s_hg003_is_fetched_here(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    monkeypatch.setattr(calibrate, "platform", DNBSEQ)  # restored after the test
    got: list[tuple[str, Path]] = []
    monkeypatch.setattr(hg002, "check_first_reads", lambda _library: None)
    monkeypatch.setattr(
        hg002,
        "fetch",
        lambda lab, library, **_k: got.append(
            (library.urls[0], hg002.downsampled_pair(lab, library.name)[0].parent)
        ),
    )
    assert hg002.main(["fetch", "hg003"]) == 2
    assert "--with-calibration" in capsys.readouterr().err
    assert hg002.main(["--platform", "illumina", "fetch", "hg003"]) == 0
    ((url, folder),) = got
    assert "HG003.novaseq.pcr-free" in url
    # Where the small-variant table's builder looks for HG003's cut-down pair.
    assert folder == calibrate.layout(tmp_path / "lab")["downsampled"]
    assert folder.is_relative_to(tmp_path / "lab" / "calibration" / ILLUMINA)


def test_a_hint_names_the_platform(illumina: None, tmp_path: Path) -> None:
    with pytest.raises(RunRefused, match="hg002 --platform illumina align pcrfree"):
        records.read_aligned(tmp_path, "pcrfree")


@pytest.mark.parametrize("platform", [DNBSEQ, ILLUMINA])
def test_a_calibration_sample_is_aligned_and_called_as_its_platform(
    mini: GenomeLab, monkeypatch: pytest.MonkeyPatch, platform: str
) -> None:
    """From the platform gate to the caller: what each step of a sample is given."""
    monkeypatch.setattr(calibrate, "platform", platform)
    got: dict[str, object] = {}

    def gate(_fastq: Path, *, names: bool, wanted: str) -> None:
        got["gate"] = wanted

    def aligned(work: Path, *, platform: str, **_k: object) -> pipeline._Step:
        got["align"] = platform
        return pipeline._Step(key="k", path=work / "sample.cram", reused=True)

    def called(work: Path, *, checkpoint: Path | None, **_k: object) -> pipeline._Step:
        got["own model"] = checkpoint is None
        return pipeline._Step(key="c", path=work / "sample.g.vcf.gz", reused=True)

    def step(content: str):
        def write(work: Path, **_k: object) -> pipeline._Step:
            path = work / f"{len(content)}.json"
            path.write_text(content)
            return pipeline._Step(key="s", path=path, reused=True)

        return write

    monkeypatch.setattr(calibrate_sample, "check_platform", gate)
    monkeypatch.setattr(calibrate_sample, "align_step", aligned)
    monkeypatch.setattr(calibrate_sample, "call_step", called)
    monkeypatch.setattr(calibrate_sample, "qc_step", step("{}"))
    monkeypatch.setattr(calibrate_sample, "call_qc_step", step("{ }"))
    monkeypatch.setattr(calibrate_sample, "sex_step", step('{"sex": "male"}'))
    monkeypatch.setattr(calibrate_sample, "qc_gate", lambda *_a: None)
    run = calibrate_sample.run_sample(
        mini.paths,
        name="hg003",
        fastq1=mini.fastq1,
        fastq2=mini.fastq2,
        sex="male",
        threads=1,
    )
    assert got == {
        "gate": platform,
        "align": platform,
        "own model": platform == ILLUMINA,
    }
    assert (ILLUMINA in run.cram.parts) == (platform == ILLUMINA)


def test_calibrate_takes_the_platform(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from genokeeper.cli import main

    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    monkeypatch.setattr(calibrate, "platform", DNBSEQ)
    seen: list[Path] = []
    monkeypatch.setattr(
        build,
        "calibrate",
        lambda lab, **_k: seen.append(calibrate.calibration_dir(lab)) or 0,
    )
    assert main(["calibrate"]) == 0
    assert main(["calibrate", "--platform", "illumina"]) == 0
    root = tmp_path / "lab" / "calibration"
    assert seen == [root, root / ILLUMINA]


# --- the tables ----------------------------------------------------------------------------


@pytest.mark.parametrize("name", MEASURED_ON_READS)
@pytest.mark.parametrize(("made", "read"), [(DNBSEQ, ILLUMINA), (ILLUMINA, DNBSEQ)])
def test_a_table_in_the_other_platform_s_folder_is_stale(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, name: str, made: str, read: str
) -> None:
    """A folder copied by hand: each table names Illumina itself, and DNBSEQ's stay as
    they were."""
    monkeypatch.setattr(containers, "AMD64", False)
    monkeypatch.setattr(calibrate, "platform", made)
    table = tables.write_table(tmp_path, name, lambda _s: None, {"v": "1"})
    recorded = json.loads((table / tables.VERSIONS).read_text())
    assert recorded == {"v": "1"} | ({} if made == DNBSEQ else {"platform": made})
    current = tables.open_table(tmp_path, name, versions={"v": "1"})
    assert isinstance(current, tables.Current)
    monkeypatch.setattr(calibrate, "platform", read)
    shutil.copytree(table, tables.folder(tmp_path, name))
    found = tables.open_table(tmp_path, name, versions={"v": "1"})
    command = ASK if read == ILLUMINA else tables.RUN
    assert found == tables.Stale(f"stale: platform changed; {command}")


def test_illumina_does_not_measure_the_ancestry_table_again(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """It uses no reads, so the one beside DNBSEQ's tables serves both."""
    monkeypatch.setattr("genokeeper.ancestry.build_fine.has_reference", lambda _: True)
    assert "ancestry_fine" in tables.wanted_tables(tmp_path)
    monkeypatch.setattr(calibrate, "platform", ILLUMINA)
    assert "ancestry_fine" not in tables.wanted_tables(tmp_path)
    assert len(tables.wanted_tables(tmp_path)) == len(tables.TABLES) - 1


def test_both_platforms_read_the_one_ancestry_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    for made, read in ((DNBSEQ, ILLUMINA), (ILLUMINA, DNBSEQ)):
        monkeypatch.setattr(calibrate, "platform", made)
        tables.write_table(tmp_path, "ancestry_fine", lambda _s: None, {"v": made})
        monkeypatch.setattr(calibrate, "platform", read)
        found = tables.open_table(tmp_path, "ancestry_fine", versions={"v": made})
        assert isinstance(found, tables.Current)
    # One an earlier version made for Illumina names it.
    path = tables.folder(tmp_path, "ancestry_fine") / tables.VERSIONS
    path.write_text(json.dumps({"v": "1", "platform": ILLUMINA}))
    found = tables.open_table(tmp_path, "ancestry_fine", versions={"v": "1"})
    assert isinstance(found, tables.Current)


def test_the_files_a_run_records_are_its_platform_s(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    for platform in (DNBSEQ, ILLUMINA):
        monkeypatch.setattr(calibrate, "platform", platform)
        for name in ("stage3", "ancestry_fine"):
            tables.write_table(tmp_path, name, lambda _s: None, {"v": "1"})
    shared = "ancestry_fine/versions.json"
    assert set(tables.table_files(tmp_path)) == {
        shared,
        "illumina/stage3/versions.json",
    }
    monkeypatch.setattr(calibrate, "platform", DNBSEQ)
    assert set(tables.table_files(tmp_path)) == {shared, "stage3/versions.json"}


def test_a_missing_table_names_the_platform_s_command(
    illumina: None, tmp_path: Path
) -> None:
    found = tables.open_table(tmp_path, "stage3")
    assert found == tables.Stale(f"not calibrated: {ASK}")


# --- the bounds ----------------------------------------------------------------------------


def test_illumina_s_bounds_are_unset_and_never_the_t7_s() -> None:
    grading = load_grading()
    assert grading.illumina == IlluminaBounds()
    assert set(asdict(grading.illumina).values()) == {None, ""}
    assert grading.illumina.dosage(grading.dosage) is None


def _grading_file(tmp_path: Path, bounds: str) -> Path:
    text = GRADING_FILE.read_text()
    unset = 'calibrated_on = ""\n'
    assert text.count(unset) == 1
    path = tmp_path / "grading.toml"
    path.write_text(text.replace(unset, f"{bounds}\n"))
    return path


def test_illumina_s_bounds_are_read_once_measured(tmp_path: Path) -> None:
    grading = load_grading(
        _grading_file(
            tmp_path,
            'x_het_min = 0.4\ny_absent_max = 0.02\nmin_het_vaf = 0.3\ncalibrated_on = "a day"',
        )
    )
    bounds = grading.illumina
    assert (bounds.min_het_vaf, bounds.min_allele_reads) == (0.3, None)
    dosage = bounds.dosage(grading.dosage)
    assert dosage == replace(
        grading.dosage, x_het_min=0.4, y_absent_max=0.02, calibrated_on="a day"
    )
    assert grading.dosage == load_grading().dosage


@pytest.mark.parametrize(
    ("bounds", "said"),
    [
        ("min_het_vaf = 0.3", "calibrated_on"),
        ('min_het_vaf = 0.6\ncalibrated_on = "d"', "min_het_vaf"),
        ('min_allele_reads = 0\ncalibrated_on = "d"', "min_allele_reads"),
        ('x_het_min = 0.4\ncalibrated_on = "d"', "y_absent_max"),
        (
            'x_het_min = 0.4\ny_absent_max = 0.4\ncalibrated_on = "d"',
            "y_absent_max",
        ),
        ("tolerance = 0.1", "unknown keys"),
    ],
)
def test_a_wrong_illumina_bound_is_an_error(
    tmp_path: Path, bounds: str, said: str
) -> None:
    with pytest.raises(ValueError, match=said):
        load_grading(_grading_file(tmp_path, bounds))


# --- the refresh ---------------------------------------------------------------------------


def test_a_refresh_compares_the_tables_of_the_run_s_platform(tmp_path: Path) -> None:
    """A table of the other sequencer, built or changed, makes no run due."""

    def snapshot(kind: str) -> Snapshot:
        with calibrate.using(kind):
            files = {
                name: {"path": str(path), "sha256": sha256_file(path)}
                for name, path in tables.table_files(tmp_path).items()
            }
        inputs = {"platform": {"kind": kind}, "tables": files}
        return Snapshot("r", datetime.now(UTC), {"analyser": "a"}, inputs)

    def write(kind: str, version: str) -> None:
        with calibrate.using(kind):
            tables.write_table(tmp_path, "stage3", lambda _s: None, {"v": version})

    write(DNBSEQ, "1")
    write(ILLUMINA, "1")
    runs = {kind: snapshot(kind) for kind in (DNBSEQ, ILLUMINA)}
    assert not any(refresh.run_needed(tmp_path, run, "a") for run in runs.values())
    write(ILLUMINA, "2")
    assert not refresh.run_needed(tmp_path, runs[DNBSEQ], "a")
    assert refresh.run_needed(tmp_path, runs[ILLUMINA], "a")
    assert calibrate.platform == DNBSEQ
