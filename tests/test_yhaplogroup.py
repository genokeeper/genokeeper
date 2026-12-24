"""The Y haplogroup from Yleaf (`genokeeper.yhaplogroup`): its HG002 output
(tests/fixtures/hg002) as the grading reads it, and its container run, replaced by a stub that
checks the arguments and writes the fixture into the output directory."""

import shutil
from pathlib import Path

import pytest

from genokeeper import yhaplogroup
from genokeeper.yhaplogroup import (
    YHaplogroup,
    derived_markers,
    read_yleaf,
    run_yleaf,
)

FIXTURES = Path(__file__).parent / "fixtures" / "hg002"
PREDICTION = FIXTURES / "hg002.yleaf.hg_prediction.txt"
OUT_FILE = FIXTURES / "hg002.yleaf.out.txt"


def test_read_yleaf_hg002() -> None:
    assert read_yleaf(PREDICTION) == YHaplogroup("J-C134621", "C134621", 1.0, 170393)
    # The haplogroup HG002 is in is J-L816: its L816 marker is read derived.
    assert "L816" in derived_markers(OUT_FILE)


def test_derived_markers_are_the_derived_state_only() -> None:
    derived = derived_markers(OUT_FILE)
    ancestral = [
        row.split("\t")[2]
        for row in OUT_FILE.read_text().splitlines()[1:]
        if row.split("\t")[10] == "A"
    ]
    assert ancestral and not derived & set(ancestral)
    assert "L816" in derived and "FGC24756" not in derived


def test_read_yleaf_refuses_a_table_cut_anywhere(tmp_path: Path) -> None:
    """Yleaf writes a row for each sample it finished, so a header alone is no answer."""
    path, whole = tmp_path / "hg_prediction.hg", PREDICTION.read_bytes()
    for n in range(len(whole)):
        path.write_bytes(whole[:n])
        with pytest.raises(ValueError, match="hg_prediction.hg"):
            read_yleaf(path)


def test_read_yleaf_refuses_a_damaged_column_name(tmp_path: Path) -> None:
    path = tmp_path / "hg_prediction.hg"
    path.write_text(PREDICTION.read_text().replace("\tHg\t", "\tHx\t"))
    with pytest.raises(ValueError, match="hg_prediction.hg"):
        read_yleaf(path)


def test_read_yleaf_na_none(tmp_path: Path) -> None:
    header = PREDICTION.read_text().splitlines()[0]
    path = tmp_path / "hg_prediction.hg"
    path.write_text(header + "\nsample\tNA\tNA\t0\t0\tNA\tNA\tNA\tNA\n")
    assert read_yleaf(path) is None


def test_read_yleaf_two_samples_refuses(tmp_path: Path) -> None:
    text = PREDICTION.read_text()
    path = tmp_path / "hg_prediction.hg"
    path.write_text(text + text.splitlines()[1] + "\n")
    with pytest.raises(ValueError, match="one sample"):
        read_yleaf(path)


# What Yleaf 4.1.6 left, exiting 0, when a step of its own failed: its prediction's rows, the
# files in the sample's folder and its log. `.info` is what it writes last for a sample.
KILLED = """\
DEBUG 04:53:15.0 (0.0 s) - Started running the following command: samtools view -b x.cram
ERROR 04:53:15.1 (0.1 s) - Call: 'samtools view -b x.cram' failed. Reason given: 'Killed
'
WARNING 04:53:15.2 (0.1 s) - Skipping x.cram: Failed command execution
"""
WARNED = """\
ERROR 04:53:37.0 (2.5 s) - Call: 'samtools view -b x.cram' failed. Reason given: '[W::x] an old index
[E::x] truncated file
'
INFO 04:53:37.2 (2.7 s) - Done!
"""
CUT_SHORT = """\
WARNING 04:53:35.0 (0.0 s) - --ref-fasta /ref/g.fa: skipping build validation.
WARNING 04:53:37.1 (2.6 s) - Skipping x.cram: [Errno 28] No space left on device
INFO 04:53:37.2 (2.7 s) - Done!
"""


@pytest.mark.parametrize(
    ("log", "rows", "left", "said"),
    [
        (KILLED, 0, ["x.chr"], "Call: 'samtools view -b x.cram' failed"),
        (WARNED, 0, ["x.chr"], "an old index ... [E::x] truncated file"),
        # A markers file cut short: Yleaf predicts from it, wrongly and with a QC of 1.
        (CUT_SHORT, 1, ["x.chr", "x.out"], "No space left on device"),
        (None, 0, [], "x.cram"),
    ],
)
def test_run_yleaf_refuses_a_sample_yleaf_did_not_finish(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    log: str | None,
    rows: int,
    left: list[str],
    said: str,
) -> None:
    def fake(*_: object, **__: object) -> None:
        sample = tmp_path / "yleaf" / "x"
        sample.mkdir(parents=True)
        for name in left:
            (sample / name).write_text("")
        lines = PREDICTION.read_text().splitlines(keepends=True)
        (sample.parent / "hg_prediction.hg").write_text("".join(lines[: 1 + rows]))
        if log is not None:
            (sample.parent / "run.log").write_text(log)

    monkeypatch.setattr(yhaplogroup, "run_container", fake)
    with pytest.raises(RuntimeError, match="Yleaf did not finish") as refused:
        run_yleaf(Path("/a/x.cram"), Path("/b/g.fa"), tmp_path, threads=1)
    assert said in str(refused.value)


def test_run_yleaf_args(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    cram, fasta, out = (
        tmp_path / "in" / "x.cram",
        tmp_path / "ref" / "g.fa",
        tmp_path / "out",
    )
    for path in (cram, fasta):
        path.parent.mkdir()
        path.write_bytes(b"")
    out.mkdir()
    calls: list[tuple[str, list[str], list[tuple[Path, str, bool]], str | None]] = []

    def fake(
        name: str,
        args: list[str],
        *,
        mounts: list[tuple[Path, str, bool]],
        platform: str | None = None,
        label: str | None = None,
    ) -> None:
        calls.append((name, list(args), list(mounts), label))
        # Yleaf 4.1.6 prompts (and dies on the closed stdin) when `-o` exists.
        target = args[args.index("-o") + 1]
        assert target.startswith("/out/"), f"-o {target} is the mount root"
        folder = out / target.removeprefix("/out/")
        assert not folder.exists(), f"-o {target} already exists"
        folder.mkdir()
        shutil.copy(PREDICTION, folder / "hg_prediction.hg")
        (folder / "x").mkdir()
        (folder / "x" / "x.info").write_text("Total of mapped reads: 1\n")

    monkeypatch.setattr(yhaplogroup, "run_container", fake)
    result = run_yleaf(cram, fasta, out, threads=3)
    assert result == out / "yleaf" / "hg_prediction.hg"
    assert read_yleaf(result) is not None
    ((name, args, mounts, label),) = calls
    assert (name, label) == ("yleaf", "dna:yleaf")
    assert args[0] == "Yleaf"
    assert args[args.index("-cram") + 1] == "/cram/x.cram"
    assert args[args.index("-cr") + 1] == "/ref/g.fa"
    assert args[args.index("--ref-fasta") + 1] == "/ref/g.fa"
    assert args[args.index("-rg") + 1] == "hg38"
    assert args[args.index("-o") + 1] == "/out/yleaf"
    assert args[args.index("-t") + 1] == "3"
    assert "--no-update-check" in args
    assert {(t, ro) for _, t, ro in mounts} == {
        ("/cram", True),
        ("/ref", True),
        ("/out", False),
    }
    with pytest.raises(FileExistsError, match="yleaf"):
        run_yleaf(cram, fasta, out, threads=3)
    assert len(calls) == 1
