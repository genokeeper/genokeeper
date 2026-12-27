"""What a calibration table is measured with and who may read it: the target depth and the
libraries' bases beside each table, a table measured on Linux read on a Mac, the reads and the
sampler checked before hours of work, and keys that hold no path."""

import gzip
import json
import stat
from collections.abc import Callable
from pathlib import Path

import pytest

from genokeeper import containers, pipeline
from genokeeper.calibrate import TARGET_BASES, hg002, sample, tables
from genokeeper.calibrate.records import Record, write_record
from genokeeper.calibrate.tables import (
    BASES,
    Current,
    Stale,
    library_bases,
    open_table,
    write_table,
)
from genokeeper.pipeline import RunRefused


def _record(lab: Path, key: str, bases: float) -> None:
    write_record(
        lab,
        key,
        Record(
            cram=f"{lab}/x.cram",
            key="k",
            metrics={"total_bases": bases},
            gvcf=None,
            reference_sha256=None,
            accepted=True,
            snp_f1=None,
            replaced=None,
        ),
    )


# --- the depth ------------------------------------------------------------------------------


def test_the_target_is_public_and_below_every_library() -> None:
    assert TARGET_BASES == 120_000_000_000
    for library in hg002.SAMPLE_LIBRARIES.values():
        assert library.bases is None or library.bases > TARGET_BASES


def test_fetch_cuts_to_the_target_without_a_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    got: list[int] = []

    def fetched(*_a: object, target_bases: int, **_k: object) -> None:
        got.append(target_bases)

    monkeypatch.setattr(hg002, "fetch", fetched)
    monkeypatch.setattr(hg002, "check_first_reads", lambda _library: None)
    assert hg002.main(["fetch", "pcrfree"]) == 0
    assert got == [TARGET_BASES]


def test_a_table_carries_its_libraries_bases(tmp_path: Path) -> None:
    """Beside the versions, not among them: another depth is a warning, never a rebuild."""
    _record(tmp_path, "pcrfree", 119_999_999_850.0)
    _record(tmp_path, "pcr", 120_000_000_135.0)
    target = write_table(tmp_path, "deletions", lambda _s: None, {"v": "1"})
    assert json.loads((target / BASES).read_text()) == {
        "pcr": 120_000_000_135,
        "pcrfree": 119_999_999_850,
    }
    assert library_bases(target) == {
        "pcr": 120_000_000_135,
        "pcrfree": 119_999_999_850,
    }
    assert isinstance(
        open_table(tmp_path, "deletions", versions={"v": "1"}), tables.Current
    )


def test_a_table_of_an_earlier_release_names_no_bases(tmp_path: Path) -> None:
    target = write_table(tmp_path, "stage3", lambda _s: None, {"v": "1"})
    assert not (target / BASES).exists() and library_bases(target) == {}


def test_every_table_names_the_libraries_it_reads() -> None:
    trio = ("pcrfree", "pcr", "hg003", "hg004")
    assert {n: t.libraries for n, t in tables.TABLES.items()} == {
        "small_variants": ("hg003",),
        "hg002_cells": ("pcrfree",),
        "stage3": trio,
        "deletions": ("pcrfree", "pcr"),
        "cnv": trio,
        "insertions": ("pcrfree", "pcr"),
        "paralogs": trio,
        "foundation": trio,
        "slice3f": ("pcrfree", "hg003", "hg004"),
        "ancestry_fine": (),
    }


@pytest.mark.parametrize(
    ("ours", "far"),
    [(120, False), (126, False), (97, False), (149, False), (95, True), (151, True)],
)
def test_a_far_depth_is_named(ours: int, far: bool) -> None:
    said = pipeline.depth_note(ours * 10**9, 120 * 10**9)
    assert (said is not None) == far
    if said is not None:
        assert said == (
            f"error rate measured at another depth: {ours} billion bases here, 120 in"
            " the calibration sample"
        )


def test_no_depth_is_judged_without_a_recorded_one() -> None:
    assert pipeline.depth_note(90 * 10**9, None) is None


# --- a Linux table on a Mac -----------------------------------------------------------------


def _linux_table(lab: Path, **extra: str) -> dict[str, str]:
    """A stage 3 table measured with the Linux builds; the versions a Mac computes."""
    names = ("yleaf", "reviewer")
    linux = {n: containers.AMD64_IMAGES[n] for n in names} | {"fasta": "f"} | extra
    write_table(lab, "stage3", lambda _s: None, linux)
    return {n: containers.ARM64_IMAGES[n] for n in names} | {"fasta": "f"}


def test_a_mac_refuses_a_linux_table_until_the_comparison_passed(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(containers, "AMD64", False)
    assert tables.LINUX_TABLES_ON_A_MAC == frozenset()
    mac = _linux_table(tmp_path)
    found = open_table(tmp_path, "stage3", versions=mac)
    assert isinstance(found, Stale) and "reviewer, yleaf changed" in found.reason


def test_a_mac_reads_a_linux_table_once_it_is_named(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(containers, "AMD64", False)
    monkeypatch.setattr(tables, "LINUX_TABLES_ON_A_MAC", frozenset({"stage3"}))
    mac = _linux_table(tmp_path)
    assert isinstance(open_table(tmp_path, "stage3", versions=mac), Current)
    # Only the two builds of one pin pair up: another version, another file, or a Linux
    # machine reading a Mac's table stays stale.
    for other in ({**mac, "yleaf": "genomelab/yleaf:9"}, {**mac, "fasta": "g"}):
        assert isinstance(open_table(tmp_path, "stage3", versions=other), Stale)
    monkeypatch.setattr(containers, "AMD64", True)
    assert isinstance(open_table(tmp_path, "stage3", versions=mac), Stale)
    monkeypatch.setattr(containers, "AMD64", False)
    write_table(
        tmp_path, "cnv", lambda _s: None, {"x": containers.AMD64_IMAGES["delly"]}
    )
    found = open_table(
        tmp_path, "cnv", versions={"x": containers.ARM64_IMAGES["delly"]}
    )
    assert isinstance(found, Stale)  # a table nobody named


# --- the reads and the sampler ----------------------------------------------------------------


def _served(tmp_path: Path, name: Callable[[int], str]) -> hg002.Library:
    quality = "".join(chr(40 + i % 40) for i in range(100))
    text = "".join(f"{name(n)}\n{'A' * 100}\n+\n{quality}\n" for n in range(30_000))
    first = tmp_path / "lib_1.fq.gz"
    # Two gzip members, as an archive may serve.
    half = len(text) // 2
    first.write_bytes(
        gzip.compress(text[:half].encode()) + gzip.compress(text[half:].encode())
    )
    url = first.as_uri()
    return hg002.Library("pcr", "SRRX", (url, url), ("a", "b"), (1, 1), bases=1000)


def _file_curl(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(hg002, "_CURL", ["curl", "-fsS"])


def test_first_reads_of_the_right_platform_pass(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    _file_curl(monkeypatch)
    hg002.check_first_reads(
        _served(tmp_path, lambda n: f"@SRR1.{n} E250162788L1C001R0030{n:07d}/1")
    )


def test_first_reads_of_another_platform_stop_the_download(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    _file_curl(monkeypatch)
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    wrong = _served(tmp_path, lambda n: f"@A00744:46:HV3C3DSXX:2:1101:{n}:1000 1:N:0:A")
    monkeypatch.setitem(hg002.SAMPLE_LIBRARIES, "pcr", wrong)

    def refuse(*_a: object, **_k: object) -> None:
        raise AssertionError("downloaded reads of another platform")

    monkeypatch.setattr(hg002, "fetch", refuse)
    assert hg002.main(["fetch", "pcr"]) == 2
    assert "Illumina read names" in capsys.readouterr().err


def test_a_sampler_that_keeps_other_reads_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    fake = tmp_path / "bin" / "seqtk"
    fake.parent.mkdir()
    fake.write_text("#!/bin/sh\nhead -n 40\n")
    fake.chmod(fake.stat().st_mode | stat.S_IXUSR)
    monkeypatch.setenv("PATH", f"{fake.parent}:/usr/bin:/bin")
    with pytest.raises(RunRefused, match="seqtk .*keeps other reads"):
        sample.check_sampler()


@pytest.mark.tools
def test_the_installed_sampler_keeps_the_tested_reads() -> None:
    sample.check_sampler()


# --- a lab at another path --------------------------------------------------------------------


def test_a_moved_lab_keeps_the_record_s_key() -> None:
    """The typing steps' key holds what the calibration is, not where it lies (BR-166)."""

    def record(home: str, digest: str) -> dict[str, object]:
        return {
            "path": f"{home}/small_variants",
            "manifest_sha256": digest,
            "benchmark": {"path": f"{home}/b.bed", "sha256": "2"},
            "hg002_cells": {"only": {"path": f"{home}/only", "regions_sha256": "3"}},
        }

    assert pipeline.record_key(record("/a", "1")) == pipeline.record_key(
        record("/b", "1")
    )
    assert pipeline.record_key(record("/a", "1")) != pipeline.record_key(
        record("/a", "9")
    )
    assert "/a" not in pipeline.record_key(record("/a", "1"))
