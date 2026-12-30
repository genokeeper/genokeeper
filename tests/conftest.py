"""Shared test setup. Every VCF, BAM, CRAM and FASTA a test reads is built by `fixtures` at
test time, in the test's tmp_path; none is committed, except the public HG002 tools' outputs
under `fixtures/hg002/` (ExpansionHunter's VCF is there as `.vcf.txt`)."""

import os
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

from genokeeper import align, containers, env, explain, tools


def pytest_collection_modifyitems(items: list[pytest.Item]) -> None:
    """Where `GENOKEEPER_TESTS_NO_DOCKER=1` says there is no Docker (ci.yml's `macos` job),
    the tests marked `docker` are skipped. Anywhere else they run, and fail without it."""
    if os.environ.get("GENOKEEPER_TESTS_NO_DOCKER") != "1":
        return
    for item in items:
        if item.get_closest_marker("docker"):
            item.add_marker(
                pytest.mark.skip(reason="needs Docker, and there is none here")
            )


@pytest.fixture(autouse=True)
def no_old_variables(monkeypatch: pytest.MonkeyPatch) -> None:
    """A shell that still sets a variable under its name before the rename
    (`GENOMELAB_HOME`, ...) reaches no test: it would stop every command (`genokeeper.env`)."""
    for name in [n for n in os.environ if n.startswith(env.OLD_PREFIX)]:
        monkeypatch.delenv(name)


@pytest.fixture(autouse=True)
def ample_free_disk(monkeypatch: pytest.MonkeyPatch) -> None:
    """Every test sees a disk with 1 TB free: `shutil.disk_usage` is the probe
    `calibrate.records.need_space` reads, and a test that downloads or re-aligns must not pass
    or fail with the free space of the machine running it. A test of the refusal stubs a
    low value itself."""
    usage = SimpleNamespace(total=2 * 10**12, used=10**12, free=10**12)
    monkeypatch.setattr(shutil, "disk_usage", lambda _path: usage)


@pytest.fixture(autouse=True)
def ample_memory(monkeypatch: pytest.MonkeyPatch) -> None:
    """Every test's alignment sees a machine with 64 GiB: `align` refuses one below about
    11 GiB, and a test that aligns a tiny invented genome must not pass or fail with the RAM
    of the machine running it (the macOS runner has 7 GiB). A test of the refusal stubs
    `memory_limit` itself; a test of the real reading puts `machine_memory` back."""
    monkeypatch.setattr(align, "machine_memory", lambda: 64 * 2**30)


@pytest.fixture(autouse=True)
def no_machine_gate(monkeypatch: pytest.MonkeyPatch) -> None:
    """Every subprocess a test starts inherits a gate path that does not exist, and the
    tests' own process uses it too (`genokeeper.tools.GATE`, read at import, before this
    runs), so nothing queues behind the machine's core budget."""
    monkeypatch.setenv("GENOKEEPER_GATE", "/nonexistent-gate")
    monkeypatch.setattr(tools, "GATE", Path("/nonexistent-gate"))


@pytest.fixture(autouse=True)
def appends_checked(monkeypatch: pytest.MonkeyPatch) -> None:
    """Docker's shared folders count as tested (`containers.check_appends`), so no test's
    stubbed Docker sees the check's container; a test of the check clears it."""
    monkeypatch.setattr(containers, "_appends_checked", True)


@pytest.fixture(autouse=True)
def model_programs(monkeypatch: pytest.MonkeyPatch) -> None:
    """`claude` and `codex` count as installed (`explain.announce`); no test calls them."""
    monkeypatch.setattr(explain, "which", lambda name: name)


@pytest.fixture(scope="session")
def wheel(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """The package's wheel, built once per session (per worker under xdist)."""
    out = tmp_path_factory.mktemp("wheel")
    repo = Path(__file__).resolve().parents[1]
    command = ["uv", "build", "--wheel", "--out-dir", str(out)]
    subprocess.run(command, cwd=repo, check=True, capture_output=True)
    (built,) = out.glob("*.whl")
    return built
