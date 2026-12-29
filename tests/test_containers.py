import os
import re
import shutil
import stat
import subprocess
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import pytest

from genokeeper import containers, tools
from genokeeper.containers import (
    AMD64_DIR,
    AMD64_IMAGES,
    ARM64_IMAGES,
    ARM64_PLATFORMS,
    BUILT,
    DOCKER_DIR,
    IMAGES,
    PLATFORM,
    DockerUnavailable,
    build_command,
    build_inputs_digest,
    delete_shared,
    docker_memory,
    run_container,
    shared_folder,
)
from genokeeper.tools import ToolFailed

# Logs each call's arguments, one per line, then `--`; `info` fails when $DOCKER_DOWN is set,
# hangs for 3 s when $DOCKER_HANG is set; `run` exits with $DOCKER_RUN_EXIT (default 0) after
# writing to stderr.
FAKE_DOCKER = """#!/usr/bin/env bash
printf '%s\\n' "$@" -- >> "$DOCKER_LOG"
case "$1" in
  info) [ -z "${DOCKER_HANG:-}" ] || exec sleep 3
    [ -z "${DOCKER_DENIED:-}" ] ||
      { echo "permission denied while trying to connect to the docker API" >&2; exit 1; }
    [ -z "${DOCKER_DOWN:-}" ] || exit 1
    case "${3:-}" in
      *SecurityOptions*) echo "${DOCKER_SECURITY:-[]}" ;;
      *MemTotal*) echo 18833149952 ;;
    esac ;;
  run) echo "container said no" >&2; exit "${DOCKER_RUN_EXIT:-0}" ;;
  *) exit 1 ;;
esac
"""


def _executable(path: Path, text: str) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return path


@pytest.fixture
def docker(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A stub `docker` first on PATH; returns its log. No gate."""
    _executable(tmp_path / "bin" / "docker", FAKE_DOCKER)
    log = tmp_path / "docker.log"
    monkeypatch.setenv("PATH", f"{tmp_path / 'bin'}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("DOCKER_LOG", str(log))
    monkeypatch.setattr(tools, "GATE", tmp_path / "no-gate")
    monkeypatch.setattr(containers, "LINUX", False)  # as on a Mac, whatever the host
    return log


def _calls(log: Path) -> list[list[str]]:
    calls: list[list[str]] = [[]]
    for line in log.read_text().splitlines():
        if line == "--":
            calls.append([])
        else:
            calls[-1].append(line)
    return calls[:-1]


def test_container_always_offline_and_pinned(docker: Path, tmp_path: Path) -> None:
    ref, out = tmp_path / "ref", tmp_path / "out"
    # Arguments after the image are the tool's: a `--network host` there changes nothing.
    run_container(
        "verifybamid2",
        ["verifybamid2", "--network", "host"],
        mounts=[(ref, "/ref", True), (out, "/out", False)],
        platform=PLATFORM,
    )
    info, run = _calls(docker)
    assert info == ["info"]
    image = run.index(IMAGES["verifybamid2"])
    assert run[:image] == [
        "run",
        "--rm",
        "--network",
        "none",
        "--pull",
        "never",
        "--platform",
        "linux/amd64",
        "--mount",
        f"type=bind,source={ref.resolve()},target=/ref,readonly",
        "--mount",
        f"type=bind,source={out.resolve()},target=/out",
    ]
    assert run[image + 1 :] == ["verifybamid2", "--network", "host"]
    assert "@sha256:" in run[image]


def _append_docker(monkeypatch: pytest.MonkeyPatch, *, lose: int) -> list[list[str]]:
    """Stands in for `run_tool`: the check's script runs here on the mounted folder, then the
    last file loses its last `lose` bytes; returns the commands run."""
    commands: list[list[str]] = []

    def run(args: list[str]) -> str:
        commands.append(args)
        if "--entrypoint" in args:
            mount = args[args.index("--mount") + 1]
            folder = Path(mount.split("source=")[1].split(",")[0])
            script = args[-1].replace("/check", str(folder))
            subprocess.run(["/bin/sh", "-c", script], check=True)
            last = folder / str(containers.APPEND_FILES)
            data = last.read_bytes()
            last.write_bytes(data[: len(data) - lose])
        return ""

    monkeypatch.setattr(containers, "run_tool", run)
    monkeypatch.setattr(containers, "_appends_checked", False)
    return commands


def test_a_docker_that_loses_appended_bytes_is_refused_before_the_step(
    docker: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Docker Desktop's shared folder dropped bytes of a file a container appended to, and
    the tool that wrote it reported success."""
    commands = _append_docker(monkeypatch, lose=1)
    mounts = [(tmp_path, "/out", False)]
    for _ in range(2):  # a refusal is not remembered as a pass
        with pytest.raises(
            DockerUnavailable, match="Apple Virtualization framework"
        ) as refused:
            run_container("verifybamid2", ["tool"], mounts=mounts)
        assert len(str(refused.value).splitlines()) == 1
    assert all("--entrypoint" in c for c in commands)  # the step never started
    assert not list(tmp_path.glob(".append-*"))


def test_appends_are_checked_once_on_the_first_writable_mount(
    docker: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    commands = _append_docker(monkeypatch, lose=0)
    ref, out = tmp_path / "ref", tmp_path / "out"
    ref.mkdir()
    out.mkdir()
    run_container("verifybamid2", ["tool"], mounts=[(ref, "/ref", True)])
    for _ in range(2):
        run_container(
            "verifybamid2",
            ["tool"],
            mounts=[(ref, "/ref", True), (out, "/out", False)],
            platform=PLATFORM,
        )
    read_only, check, step, again = commands
    assert "--entrypoint" not in [*read_only, *step, *again]
    assert f"source={out.resolve()}" in check[check.index("--mount") + 1]
    assert check[:7] == [
        "docker",
        "run",
        "--rm",
        "--network",
        "none",
        "--pull",
        "never",
    ]
    # Its own native image: an emulated one, as this step's is, did not show the fault.
    assert IMAGES["pgsc_zstd"] in check


def test_the_append_check_opens_its_files_again_for_every_append(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The fault follows a file's last close: on one Mac that has it, a file held open while
    it was appended to came out whole, and one opened again for each line did not (BR-055)."""
    commands = _append_docker(monkeypatch, lose=0)
    monkeypatch.setattr(containers, "LINUX", False)
    containers.check_appends(tmp_path)
    ((*_, script),) = commands
    assert script.endswith(">> /check/$f || exit 3; done; done")


def _failing_check(monkeypatch: pytest.MonkeyPatch, code: int, said: str) -> None:
    """The check's container ends with `code`, having said `said`."""

    def run(args: list[str]) -> str:
        raise ToolFailed(code, args, "", said + "\n")

    monkeypatch.setattr(containers, "run_tool", run)
    monkeypatch.setattr(containers, "_appends_checked", False)
    monkeypatch.setattr(containers, "LINUX", False)


@pytest.mark.parametrize(
    "error", ["No space left on device", "Resource temporarily unavailable"]
)
def test_an_append_that_fails_is_refused_with_its_own_error(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, error: str
) -> None:
    """A full disk and Docker VMM both make an append fail: the message quotes the error and
    names what to look at, and claims no damage, for no file was compared."""
    said = f"/bin/sh: 1: cannot create /check/7: {error}"
    _failing_check(monkeypatch, 3, said)
    for _ in range(2):  # not remembered as a pass
        with pytest.raises(DockerUnavailable) as refused:
            containers.check_appends(tmp_path)
        message = str(refused.value)
        assert said in message
        assert "damages" not in message
        assert message.index(f"free space in {tmp_path}") < message.index("Docker VMM")
        assert len(message.splitlines()) == 1


@pytest.mark.parametrize("staging", [".building-1a2b", ".qc-1a2b", ".phase-1a2b"])
def test_a_failed_append_names_a_folder_that_stays(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, staging: str
) -> None:
    """A step's staging folder is deleted when the step fails, so the message names the
    folder above it."""
    folder = tmp_path / "work" / "delly" / staging / "out"
    folder.mkdir(parents=True)
    _failing_check(monkeypatch, 3, "No space left on device")
    with pytest.raises(DockerUnavailable) as refused:
        containers.check_appends(folder)
    assert f"free space in {tmp_path / 'work' / 'delly'} first" in str(refused.value)


def test_a_check_that_did_not_run_is_no_failed_append(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """`docker run` ends with 1 when it cannot reach Docker."""
    _failing_check(monkeypatch, 1, "failed to connect to the docker API")
    with pytest.raises(ToolFailed):
        containers.check_appends(tmp_path)


def test_the_append_checks_script_ends_with_3_when_a_write_is_refused(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    commands = _append_docker(monkeypatch, lose=0)
    monkeypatch.setattr(containers, "LINUX", False)
    containers.check_appends(tmp_path)
    (tmp_path / "2").mkdir()  # a file no append can open
    script = commands[0][-1].replace("/check", str(tmp_path))
    assert subprocess.run(["/bin/sh", "-c", script], check=False).returncode == 3


def test_native_linux_has_no_shared_folder_to_check(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    commands = _append_docker(monkeypatch, lose=1)
    monkeypatch.setattr(containers, "LINUX", True)
    containers.check_appends(tmp_path)
    assert not commands


def test_docker_not_running_names_docker(
    docker: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("DOCKER_DOWN", "1")
    with pytest.raises(DockerUnavailable, match="Docker"):
        run_container("verifybamid2", ["true"], mounts=[])
    assert _calls(docker) == [["info"]]  # nothing run


def test_image_missing_asks_docker(
    docker: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An image is missing only when Docker runs and lacks it (the stub knows none)."""
    assert containers.image_missing("haplocheck")
    assert _calls(docker)[-1] == ["image", "inspect", IMAGES["haplocheck"]]
    monkeypatch.setenv("DOCKER_DOWN", "1")
    assert not containers.image_missing("haplocheck")


def test_a_hung_docker_is_unavailable(
    docker: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("DOCKER_HANG", "1")
    monkeypatch.setattr(containers, "DOCKER_INFO_TIMEOUT", 0.5)
    with pytest.raises(DockerUnavailable, match="did not answer"):
        run_container("verifybamid2", ["true"], mounts=[])
    # Nothing run. On a busy machine the stub is stopped before it logs even `info`.
    assert not docker.exists() or _calls(docker) == [["info"]]


def test_docker_memory_is_the_vms_memtotal(
    docker: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    assert docker_memory() == 18833149952
    assert _calls(docker) == [["info", "--format", "{{.MemTotal}}"]]
    monkeypatch.setenv("DOCKER_DOWN", "1")
    with pytest.raises(DockerUnavailable, match="Docker"):
        docker_memory()


@pytest.mark.parametrize(
    ("limit", "linux", "docker_is", "given"),  # GiB, on a machine of 64
    [
        (16, True, "[name=rootless]", 11),
        (6, True, "[name=rootless]", 3),
        (64, True, "[name=rootless]", None),  # no limit of its own
        (16, True, "[]", None),  # rootful: the containers lie outside the limit
        (16, False, "[]", None),
    ],
)
def test_the_runs_limit_counts_where_it_holds_the_containers(
    docker: Path,
    monkeypatch: pytest.MonkeyPatch,
    limit: int,
    linux: bool,
    docker_is: str,
    given: int | None,
) -> None:
    """BR-181: the memory planned for and the advice follow what bounds the containers, the
    run's own limit or Docker's memory, never the platform alone."""
    monkeypatch.setattr(containers, "machine_memory", lambda: 64 * 2**30)
    monkeypatch.setattr(containers, "memory_limit", lambda: limit * 2**30)
    monkeypatch.setattr(containers, "LINUX", linux)
    monkeypatch.setenv("DOCKER_SECURITY", docker_is)
    memory = docker_memory()
    advice = containers.more_memory(memory)
    if given is None:
        assert memory == 18833149952 and "Docker Desktop (Settings" in advice
    else:
        assert memory == given * 2**30 and "limit this run is under" in advice
        assert "Docker Desktop" not in advice and "21 GiB" in advice


def test_failed_container_raises_with_its_stderr(
    docker: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("DOCKER_RUN_EXIT", "137")
    with pytest.raises(ToolFailed, match="container said no") as failed:
        run_container("verifybamid2", ["true"], mounts=[])
    assert failed.value.returncode == 137
    # Docker's own failure (125: an image missing, among others): nothing ran.
    monkeypatch.setenv("DOCKER_RUN_EXIT", "125")
    with pytest.raises(DockerUnavailable, match="could not start.*container said no"):
        run_container("verifybamid2", ["true"], mounts=[])


def test_one_gate_wraps_the_container(
    docker: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    gate_log = tmp_path / "gate.log"
    gate = _executable(
        tmp_path / "coreslot-gate",
        f'#!/usr/bin/env bash\necho "$1 $2" >> "{gate_log}"\nshift 2\nexec "$@"\n',
    )
    monkeypatch.setattr(tools, "GATE", gate)
    run_container("verifybamid2", ["true"], mounts=[], label="dna:qc")
    assert gate_log.read_text().splitlines() == ["dna:qc --"]
    assert [call[0] for call in _calls(docker)] == ["info", "run"]


def test_docker_s_own_error_is_quoted_behind_a_gate(
    docker: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A gate's notice comes first on stderr; the message quotes Docker's `docker:` line,
    not the notice and not Docker's closing `--help` hint."""
    gate = _executable(
        tmp_path / "coreslot-gate",
        "#!/usr/bin/env bash\n"
        "echo 'label dna:qc is not in the weight file' >&2\n"
        "echo 'docker: Error response from daemon: No such image: x' >&2\n"
        "echo >&2\n"
        "echo \"Run 'docker run --help' for more information\" >&2\n"
        "exit 125\n",
    )
    monkeypatch.setattr(tools, "GATE", gate)
    with pytest.raises(DockerUnavailable) as refused:
        run_container("verifybamid2", ["true"], mounts=[], label="dna:qc")
    assert "(docker: Error response from daemon: No such image: x)" in str(
        refused.value
    )


def test_a_mount_source_docker_would_misread_is_refused(docker: Path) -> None:
    with pytest.raises(ValueError, match="comma"):
        run_container("verifybamid2", ["true"], mounts=[(Path("/a,b"), "/x", True)])


def test_built_images_named_by_their_inputs() -> None:
    """An image built here (no BioContainers image for its pinned version) is named by the
    sha256 of its Dockerfile and the lists it copies (a list's comment lines aside): an
    edited Dockerfile or pin names another image, which the bootstrap builds. Every file
    under docker/ is such an input, and every base image is pinned by digest."""
    inputs: set[str] = set()
    for name, files in BUILT.items():
        assert files[0] == f"{name}.Dockerfile"
        repository, tag = ARM64_IMAGES[name].split(":", 1)
        # The namespace from before the rename: a new one would rebuild every image.
        assert repository == f"genomelab/{name}"
        assert tag.endswith(f"-{build_inputs_digest(name, amd64=False)}")
        assert len(tag) <= 128  # Docker's limit
        inputs.update(files)
        froms = [
            line.split()[1]
            for line in (DOCKER_DIR / files[0]).read_text().splitlines()
            if line.startswith("FROM ")
        ]
        assert froms and all("@sha256:" in image for image in froms)
    assert {p.name for p in DOCKER_DIR.iterdir()} == inputs | {AMD64_DIR.name}
    assert build_command("aldy") == [
        "docker",
        "build",
        "--tag",
        IMAGES["aldy"],
        "--file",
        str(DOCKER_DIR / "aldy.Dockerfile"),
        str(DOCKER_DIR),
    ]


def test_inputs_digest_moves_with_any_installed_input(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    for name in BUILT["bcyrius"]:
        (tmp_path / name).write_bytes((DOCKER_DIR / name).read_bytes())
    monkeypatch.setattr(containers, "DOCKER_DIR", tmp_path)
    before = build_inputs_digest("bcyrius", amd64=False)
    assert before == ARM64_IMAGES["bcyrius"].rsplit("-", 1)[1]
    (tmp_path / "bcyrius.requirements.txt").write_text("numpy==1\n")
    assert build_inputs_digest("bcyrius", amd64=False) != before
    # A conda lock's md5 follows a `#` inside its line: an edit to it names another image.
    for name in BUILT["delly"]:
        (tmp_path / name).write_bytes((DOCKER_DIR / name).read_bytes())
    lock = tmp_path / "delly.lock"
    before = build_inputs_digest("delly", amd64=False)
    assert before == ARM64_IMAGES["delly"].rsplit("-", 1)[1]
    lock.write_text(lock.read_text().replace(".conda#", ".conda#0", 1))
    assert build_inputs_digest("delly", amd64=False) != before


def test_a_build_from_other_inputs_is_refused(
    docker: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """An edited pin would build another image under the pinned name, which
    `image_pinned` then trusts after the file is reverted."""
    inputs = tmp_path / "docker"
    for name in BUILT["bcyrius"]:
        _executable(inputs / name, (DOCKER_DIR / name).read_text())
    monkeypatch.setattr(containers, "DOCKER_DIR", inputs)
    containers.main(["build", "bcyrius"])
    assert [call[0] for call in _calls(docker)] == ["build"]
    (inputs / "bcyrius.requirements.txt").write_text("numpy==1\n")
    assert containers.main(["build", "bcyrius"]) == 1
    assert [call[0] for call in _calls(docker)] == ["build"]  # no second build


@pytest.mark.parametrize("amd64", [False, True])
@pytest.mark.parametrize("name", ["spliceai", "hmmix"])
def test_a_comment_only_lock_edit_keeps_the_image(
    docker: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    name: str,
    amd64: bool,
) -> None:
    """A lock file's comment lines and blank lines install nothing: editing them builds the
    pinned image as it is, so no step keyed on its name runs again; a pin edit is refused."""
    inputs = tmp_path / "docker"
    shutil.copytree(DOCKER_DIR, inputs)
    monkeypatch.setattr(containers, "DOCKER_DIR", inputs)
    monkeypatch.setattr(containers, "AMD64", amd64)
    monkeypatch.setattr(containers, "IMAGES", containers.tables(amd64=amd64)[0])
    lock = (inputs / "amd64" if amd64 else inputs) / BUILT[name][-1]
    pins = lock.read_text()
    lock.write_text(f"# reworded header\n\n{pins.replace('# ', '#  ')}")
    containers.main(["build", name])
    assert [call[0] for call in _calls(docker)] == ["build"]
    pin = next(line for line in pins.splitlines() if "==" in line and "#" not in line)
    lock.write_text(pins.replace(pin, pin.replace("==", "==9")))
    assert containers.main(["build", name]) == 1
    assert [call[0] for call in _calls(docker)] == ["build"]  # no second build


def _lock_lines(lock: str, package: str) -> list[str]:
    """The lines of docker/`lock` for the conda package named `package` (name-version-build)."""
    return [
        line
        for line in (DOCKER_DIR / lock).read_text().splitlines()
        if line.rsplit("/", 1)[-1].startswith(f"{package}.")
    ]


def _assert_conda_image_pinned(name: str, platform: str, packages: list[str]) -> None:
    assert name in BUILT and name in IMAGES
    assert ARM64_IMAGES[name].endswith(f"-{build_inputs_digest(name, amd64=False)}")
    assert ARM64_PLATFORMS[name] == platform
    assert BUILT[name] == (f"{name}.Dockerfile", f"{name}.lock")
    lock = (DOCKER_DIR / f"{name}.lock").read_text().splitlines()
    assert lock[0] == "@EXPLICIT"
    for package in packages:
        (line,) = _lock_lines(f"{name}.lock", package)
        assert re.fullmatch(r"https://\S+#[0-9a-f]{32}", line)


def test_smncaller_image_pinned() -> None:
    _assert_conda_image_pinned(
        "smncaller", "linux/arm64", ["smncopynumbercaller-1.1.2-py312h7e72e81_1"]
    )


def test_parascopy_image_pinned() -> None:
    _assert_conda_image_pinned(
        "parascopy", "linux/arm64", ["parascopy-1.19.0-py312haa49b00_0"]
    )


def test_yleaf_image_pinned() -> None:
    _assert_conda_image_pinned(
        "yleaf",
        "linux/arm64",
        ["samtools-1.24-h391949c_1", "python-3.12.15-h94ad73b_2_cpython"],
    )
    dockerfile = (DOCKER_DIR / "yleaf.Dockerfile").read_text()
    assert re.search(r"genid/Yleaf\.git#[0-9a-f]{40}\b", dockerfile)
    assert "ENV YLEAF_NO_UPDATE_CHECK=1" in dockerfile


def test_expansionhunter_image_pinned() -> None:
    """ExpansionHunter is built here from Illumina's source at the last Apache-2.0 commit,
    the one with the RFC1 motif analysis, not taken from bioconda's 5.0.0."""
    name = "expansionhunter"
    assert name in BUILT and name in IMAGES
    assert ARM64_IMAGES[name].startswith("genomelab/expansionhunter:9e93322f4a-")
    assert ARM64_IMAGES[name].endswith(f"-{build_inputs_digest(name, amd64=False)}")
    assert ARM64_PLATFORMS[name] == "linux/arm64"
    assert BUILT[name] == ("expansionhunter.Dockerfile", "expansionhunter.lock")
    dockerfile = (DOCKER_DIR / "expansionhunter.Dockerfile").read_text()
    lines = dockerfile.replace("\\\n", " ").splitlines()  # a backslash joins its lines
    assert (
        "github.com/Illumina/ExpansionHunter.git"
        "#9e93322f4ae72d450a277c43fc6dd54e5b610a95" in dockerfile
    )
    adds = [
        line
        for line in lines
        if re.match(r"ADD --checksum=sha256:[0-9a-f]{64}\b", line)
    ]
    assert len(adds) == 5
    hosts = [
        urlparse(url).hostname
        for line in adds
        for url in re.findall(r"https://\S+", line)
    ]
    assert hosts.count("archives.boost.io") == 1
    assert not any("jfrog" in (host or "") for host in hosts)
    offline = [line for line in lines if line.startswith("RUN --network=none")]
    assert any("cmake" in line and "make" in line for line in offline)
    assert any("RFC1MotifAnalysis" in line for line in offline)
    # The lab's CRAMs are 3.1, which htslib reads from 1.12 on: the commit's own 1.10.2 aborts.
    assert "htslib-1.22.1" in dockerfile
    # The commit's 1.10.2 URL stays only as the sed pattern that finds it in CMakeLists.txt, and
    # is replaced by the local 1.22.1 file; nothing fetches or names it otherwise.
    code = [x for x in lines if not x.startswith("#")]
    pattern = "https://github.com/samtools/htslib/releases/download/1.10.2/htslib-1.10.2.tar.bz2"
    assert not any("1.10.2" in x.replace(pattern + "|", "") for x in code)
    assert f"{pattern}|/opt/eh-deps/htslib-1.22.1.tar.bz2|" in " ".join(code)
    cram31 = [line for line in offline if "test_view" in line and "VERSION=3.1" in line]
    assert len(cram31) == 1 and "-C" in cram31[0] and "-D" in cram31[0]
    assert any("grep" in line and "1.22.1" in line for line in offline)
    # Two stages on one pinned base: the final one carries the binary and its conda
    # libraries, and checks offline that it runs.
    froms = [line for line in lines if line.startswith("FROM ")]
    assert len(froms) == 2 and froms[0].endswith(" AS build")
    assert froms[0].removesuffix(" AS build") == froms[1]
    assert re.fullmatch(r"FROM \S+@sha256:[0-9a-f]{64}", froms[1])
    final = lines[lines.index(froms[1]) :]
    assert "COPY --from=build /tmp/eh/ /opt/eh/" in final
    assert not any(line.startswith(("ADD", "COPY expansionhunter")) for line in final)
    checks = [line for line in final if line.startswith("RUN --network=none")]
    assert len(checks) == 1 and "ExpansionHunter --help" in checks[0]
    assert all(
        line.startswith("RUN --network=none") for line in final if "RUN" in line[:3]
    )
    lock = (DOCKER_DIR / "expansionhunter.lock").read_text().splitlines()
    assert lock[0] == "@EXPLICIT"
    assert all(re.fullmatch(r"https://\S+#[0-9a-f]{32}", line) for line in lock[1:])
    names = [line.rsplit("/", 1)[-1] for line in lock[1:]]
    assert sum(n.startswith("gxx_linux-aarch64-10.") for n in names) == 1
    assert sum(n.startswith("cmake-3.31.") for n in names) == 1
    assert not any(n.startswith("expansionhunter-") for n in names)


def test_reviewer_image_pinned() -> None:
    _assert_conda_image_pinned("reviewer", "linux/arm64", ["reviewer-0.2.7-h739925f_0"])


def test_delly_image_pinned() -> None:
    _assert_conda_image_pinned("delly", "linux/arm64", ["delly-2.7.0-ha658904_0"])
    dockerfile = (DOCKER_DIR / "delly.Dockerfile").read_text()
    assert re.search(r"dellytools/delly/[0-9a-f]{40}/excludeTemplates/", dockerfile)
    assert re.search(r"--checksum=sha256:[0-9a-f]{64}\b", dockerfile)


def test_dysgu_image_pinned() -> None:
    _assert_conda_image_pinned("dysgu", "linux/arm64", ["dysgu-1.10.0-py312hed307a4_0"])


def test_truvari_image_pinned() -> None:
    _assert_conda_image_pinned(
        "truvari",
        "linux/arm64",
        [
            "truvari-5.5.0-pyhdfd78af_1",
            "bcftools-1.25-he84ed4f_0",
            "htslib-1.24-h190289e_0",
        ],
    )


def _first_comment(name: str) -> str:
    return (DOCKER_DIR / f"{name}.Dockerfile").read_text().split("\nFROM ", 1)[0]


def test_cnvpytor_image_pinned() -> None:
    _assert_conda_image_pinned(
        "cnvpytor", "linux/arm64", ["cnvpytor-1.3.2-pyhdfd78af_0"]
    )
    dockerfile = (DOCKER_DIR / "cnvpytor.Dockerfile").read_text()
    assert "3adc56fc6433ab8d76db1f151720cc4a4e487f20" in dockerfile
    assert len(re.findall(r"--checksum=sha256:[0-9a-f]{64}\b", dockerfile)) == 2
    assert "MIT" in _first_comment("cnvpytor")


def test_insurveyor_image_pinned() -> None:
    _assert_conda_image_pinned(
        "insurveyor", "linux/arm64", ["insurveyor-1.1.3-h1e84f2d_2"]
    )
    comment = _first_comment("insurveyor")
    assert "GPL-3.0" in comment and "run, never redistributed" in comment


def test_scramble_image_pinned() -> None:
    _assert_conda_image_pinned(
        "scramble",
        "linux/arm64",
        [
            "htslib-1.25-h190289e_0",
            "r-base-4.4.3-h269e6ae_11",
            "bioconductor-biostrings-2.74.0-r44h59b44dc_1",
            "bioconductor-pwalign-1.2.0-r44h59b44dc_0",
            "bioconductor-rblast-1.2.0-r44hdfd78af_0",
            "blast-2.16.0-h6a93c2d_5",
        ],
    )
    dockerfile = (DOCKER_DIR / "scramble.Dockerfile").read_text()
    comment = _first_comment("scramble")
    assert "CC BY-NC-SA 4.0" in comment and "run, never redistributed" in comment
    assert re.search(r"GeneDx/scramble\.git#[0-9a-f]{40}\b", dockerfile)


def test_gauchian_image_pinned() -> None:
    _assert_conda_image_pinned(
        "gauchian",
        "linux/arm64",
        ["python-3.12.16-h94ad73b_0_cpython", "pysam-0.24.1-py312hfd8969c_0"],
    )
    dockerfile = (DOCKER_DIR / "gauchian.Dockerfile").read_text()
    assert re.search(r"Illumina/Gauchian\.git#[0-9a-f]{40}\b", dockerfile)
    assert "GPLv3" in _first_comment("gauchian")


def test_kilda_image_pinned() -> None:
    _assert_conda_image_pinned(
        "kilda",
        "linux/arm64",
        ["kmer-jellyfish-2.3.1-py312pl5321h42fd94b_6", "samtools-1.25-h391949c_0"],
    )
    dockerfile = (DOCKER_DIR / "kilda.Dockerfile").read_text()
    assert re.search(r"HCL-HUBL/KILDA\.git#[0-9a-f]{40}\b", dockerfile)
    assert "AGPL-3.0" in _first_comment("kilda")
    assert "kmer-jellyfish-2.3.1" in (DOCKER_DIR / "kilda.lock").read_text()


def _assert_hashed_pip_image_pinned(name: str, platform: str) -> None:
    assert name in BUILT and name in IMAGES
    assert ARM64_IMAGES[name].endswith(f"-{build_inputs_digest(name, amd64=False)}")
    assert ARM64_PLATFORMS[name] == platform
    assert BUILT[name][:2] == (f"{name}.Dockerfile", f"{name}.requirements.txt")


def _pinned_lines(requirements: str) -> list[str]:
    return [
        line
        for line in (DOCKER_DIR / requirements).read_text().splitlines()
        if line and not line.startswith("#")
    ]


def test_haplocheck_image_pinned() -> None:
    _assert_conda_image_pinned("haplocheck", "linux/arm64", [])
    (line,) = [
        line
        for line in (DOCKER_DIR / "haplocheck.lock").read_text().splitlines()
        if "/haplocheck-1.3.3-" in line
    ]
    assert re.fullmatch(r"https://\S+/haplocheck-1\.3\.3-\S+#[0-9a-f]{32}", line)


def test_rbceq2_image_pinned() -> None:
    _assert_hashed_pip_image_pinned("rbceq2", "linux/arm64")
    lines = _pinned_lines("rbceq2.requirements.txt")
    assert all("--hash=sha256:" in line for line in lines)
    assert (
        "rbceq2==2.4.5 --hash=sha256:"
        "5087bab3c3de10f1b4d2ab6017ccd7429336ca585cf50bbd079c2692b0da6287"
    ) in lines
    dockerfile = (DOCKER_DIR / "rbceq2.Dockerfile").read_text()
    assert re.search(
        r"^LABEL rbceq2\.db=\S+/rbceq2/resources/db\.tsv$", dockerfile, re.MULTILINE
    )


def test_fastmixture_image_pinned() -> None:
    _assert_hashed_pip_image_pinned("fastmixture", "linux/arm64")
    dockerfile = (DOCKER_DIR / "fastmixture.Dockerfile").read_text()
    assert "GPL-3.0: run, never\n# redistributed" in dockerfile
    assert re.search(
        r"ADD --checksum=sha256:[0-9a-f]{64} \\\s+\S+/fastmixture-1\.3\.0\.tar\.gz",
        dockerfile,
    )
    assert all(
        "--hash=sha256:" in line
        for line in _pinned_lines("fastmixture.requirements.txt")
    )


def test_hmmix_image_pinned() -> None:
    assert "hmmix" in BUILT and "hmmix" in IMAGES
    assert ARM64_IMAGES["hmmix"].endswith(
        f"-{build_inputs_digest('hmmix', amd64=False)}"
    )
    assert ARM64_PLATFORMS["hmmix"] == "linux/arm64"
    assert BUILT["hmmix"] == (
        "hmmix.Dockerfile",
        "hmmix.lock",
        "hmmix.requirements.txt",
    )
    for package in ("python-3.10.", "bcftools-1.25-", "vcftools-0.1.17-"):
        (line,) = [
            line
            for line in (DOCKER_DIR / "hmmix.lock").read_text().splitlines()
            if f"/{package}" in line
        ]
        assert re.fullmatch(r"https://\S+#[0-9a-f]{32}", line)
    lines = _pinned_lines("hmmix.requirements.txt")
    assert all("--hash=sha256:" in line for line in lines)
    assert any(line.startswith("hmmix==0.9.2 --hash=sha256:") for line in lines)
    dockerfile = (DOCKER_DIR / "hmmix.Dockerfile").read_text()
    assert "run, never\n# redistributed" in dockerfile
    assert "vcftools --version" in dockerfile


# --- Linux x86_64 -------------------------------------------------------------------------


@pytest.fixture
def linux(docker: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """A native Linux host, user 1000:1001, with the stub `docker`; returns its log."""
    monkeypatch.setattr(containers, "LINUX", True)
    monkeypatch.setattr(containers.os, "getuid", lambda: 1000)
    monkeypatch.setattr(containers.os, "getgid", lambda: 1001)
    return docker


def test_the_mac_s_table_is_the_arm64_one() -> None:
    """Apple silicon keeps every image name and platform it had: only Linux x86_64 takes
    the other table."""
    assert containers.uses_amd64("linux", "x86_64")
    for system, machine in (("darwin", "arm64"), ("linux", "aarch64")):
        assert not containers.uses_amd64(system, machine)
    images, platforms = containers.tables(amd64=False)
    assert (images, platforms) == (ARM64_IMAGES, ARM64_PLATFORMS)


def test_every_image_runs_natively_on_linux_x86_64() -> None:
    """No linux/arm64 image is left in the x86_64 table: none runs under qemu."""
    images, platforms = containers.tables(amd64=True)
    assert images.keys() == ARM64_IMAGES.keys()
    assert "linux/arm64" not in platforms.values()
    assert platforms.keys() == ARM64_PLATFORMS.keys()
    # An image published or built for the host's platform keeps the one name.
    assert {n for n in images if images[n] == ARM64_IMAGES[n]} == {
        n for n in ARM64_IMAGES if ARM64_PLATFORMS.get(n) != "linux/arm64"
    }
    assert images.keys() - AMD64_IMAGES.keys() == {
        n for n in ARM64_IMAGES if ARM64_PLATFORMS.get(n) != "linux/arm64"
    }


AMD64_BUILT = sorted(set(AMD64_IMAGES) & set(BUILT))


@pytest.mark.parametrize("name", AMD64_BUILT)
def test_an_amd64_image_is_named_by_its_own_inputs(name: str) -> None:
    """Same tool version as the arm64 image, another inputs' digest; its lists come from
    docker/amd64/, each line pinned, none for aarch64."""
    version, digest = AMD64_IMAGES[name].rsplit("-", 1)
    assert version == ARM64_IMAGES[name].rsplit("-", 1)[0]
    assert digest == build_inputs_digest(name, amd64=True)
    assert digest != build_inputs_digest(name, amd64=False)
    for file in BUILT[name][1:]:
        text = (AMD64_DIR / file).read_text()
        pins = [x for x in text.splitlines() if x.strip() and not x.startswith("#")]
        assert not any("aarch64" in x for x in pins), file
        if file.endswith(".lock"):
            assert pins[0] == "@EXPLICIT"
            assert all(re.fullmatch(r"https://\S+#[0-9a-f]{32}", x) for x in pins[1:])
        else:
            assert text.count("==") >= 1 and "--hash=sha256:" in text


# The packages whose version the x86_64 solve could not keep, each with its reason.
VERSION_DIFFERS = {
    # bioconda's one linux-64 build of Parascopy 1.19.0 needs htslib 1.23 or newer; its
    # linux-aarch64 build runs on 1.21.
    "parascopy": {"htslib", "samtools", "libdeflate"},
}


def _lock_versions(path: Path) -> dict[str, str]:
    versions: dict[str, str] = {}
    for line in path.read_text().splitlines():
        if line.startswith("https://"):
            file = re.sub(r"\.(conda|tar\.bz2)#.*$", "", line).rsplit("/", 1)[1]
            name, version, _ = file.rsplit("-", 2)
            versions[re.sub(r"linux-(64|aarch64)", "linux", name)] = version
    return versions


@pytest.mark.parametrize("name", [n for n in AMD64_BUILT if f"{n}.lock" in BUILT[n]])
def test_an_amd64_lock_keeps_the_arm64_versions(name: str) -> None:
    arm = _lock_versions(DOCKER_DIR / f"{name}.lock")
    amd = _lock_versions(AMD64_DIR / f"{name}.lock")
    differs = {n for n in arm.keys() & amd.keys() if arm[n] != amd[n]}
    assert differs <= VERSION_DIFFERS.get(name, set())
    assert not arm.keys() - amd.keys() - {"libpsl"}


def test_docker_amd64_holds_build_inputs_alone() -> None:
    inputs = {file for name in AMD64_BUILT for file in BUILT[name]}
    held = {p.name for p in AMD64_DIR.iterdir()}
    assert held <= inputs
    # Only these Dockerfiles name the compiler or a build string of one platform.
    assert {x for x in held if x.endswith(".Dockerfile")} == {
        f"{n}.Dockerfile" for n in ("expansionhunter", "insurveyor", "scramble")
    }
    for file in held:
        if file.endswith(".Dockerfile"):
            assert "aarch64-conda" not in (AMD64_DIR / file).read_text()


@pytest.mark.parametrize("folder", [DOCKER_DIR, AMD64_DIR], ids=["arm64", "amd64"])
@pytest.mark.parametrize(
    ("answers", "installed"),
    [
        (("whole", "whole"), ["bioconductor.org"]),
        # A server that sends some bytes and stalls: curl leaves it, and the next is asked.
        (("stalls", "whole"), ["bioconductor.org", "depot.galaxyproject.org"]),
        (("another file", "whole"), ["bioconductor.org", "depot.galaxyproject.org"]),
        (("stalls", "stalls"), None),
    ],
)
def test_scramble_fetches_its_r_data_from_the_next_address(
    tmp_path: Path, folder: Path, answers: tuple[str, str], installed: list[str] | None
) -> None:
    """BR-087: the step that fetches GenomeInfoDbData is run here as written, with stand-ins
    for curl, sha256sum and R: each address in turn, and a failed step without the file."""
    text = (folder / "scramble.Dockerfile").read_text()
    (step,) = re.findall(
        r"^RUN (f=/tmp/GenomeInfoDbData.*?[^\\])\n", text, re.MULTILINE | re.DOTALL
    )
    assert "--speed-time 30" in step and "--max-time 900" in step
    lock = (folder / "scramble.lock").read_text()
    assert "genomeinfodbdata" not in lock and "bioconductor-data-packages" not in lock
    tools = tmp_path / "bin"
    tools.mkdir()
    for name, body in {
        "curl": """
            while [ $# -gt 1 ]; do [ "$1" = --output ] && out=$2; shift; done
            echo "$1" >> asked
            answer=$(sed -n "$(wc -l < asked | tr -d ' ')p" answers)
            echo "$answer" > "$out"
            [ "$answer" != stalls ]""",
        "sha256sum": """
            read -r digest file
            [ ${#digest} = 64 ] && [ "$(cat "$file")" = whole ]""",
        "R": 'cp "$3" installed',
    }.items():
        (tools / name).write_text(f"#!/bin/sh\n{body}\n")
        (tools / name).chmod(0o755)
    (tmp_path / "answers").write_text("\n".join(answers) + "\n")
    ran = subprocess.run(
        ["/bin/sh", "-c", step.replace("/tmp/", f"{tmp_path}/")],
        check=False,
        cwd=tmp_path,
        env={"PATH": f"{tools}:/usr/bin:/bin"},
        capture_output=True,
        text=True,
    )
    asked = (tmp_path / "asked").read_text().splitlines()
    if installed is None:
        assert ran.returncode == 1 and "no address gave" in ran.stderr
        assert len(asked) == 2 and not (tmp_path / "installed").exists()
        return
    assert ran.returncode == 0, ran.stderr
    assert [url.split("/")[2] for url in asked] == installed
    assert (tmp_path / "installed").read_text() == "whole\n"


def test_the_amd64_build_reads_its_own_lists() -> None:
    """A shared Dockerfile is built with docker/amd64/ as its context, where `COPY
    delly.lock` finds the x86_64 lock."""
    assert build_command("delly", amd64=True) == [
        "docker",
        "build",
        "--platform",
        "linux/amd64",
        "--tag",
        AMD64_IMAGES["delly"],
        "--file",
        str(DOCKER_DIR / "delly.Dockerfile"),
        str(AMD64_DIR),
    ]
    scramble = build_command("scramble", amd64=True)
    assert scramble[-2:] == [str(AMD64_DIR / "scramble.Dockerfile"), str(AMD64_DIR)]
    assert build_command("aldy", amd64=True) == build_command("aldy", amd64=False)


@pytest.mark.parametrize(
    ("options", "user"),
    [("[name=seccomp,profile=builtin]", "1000:1001"), ("[name=rootless]", "0:0")],
)
def test_a_linux_container_writes_as_the_user(
    linux: Path, monkeypatch: pytest.MonkeyPatch, options: str, user: str
) -> None:
    """Native Docker keeps the container's user on a mounted file, where Docker Desktop
    maps it: the container runs as the caller, or as root under rootless Docker, whose root
    is the caller. It stays offline and pinned."""
    monkeypatch.setenv("DOCKER_SECURITY", options)
    run_container("verifybamid2", ["true"], mounts=[])
    run = _calls(linux)[-1]
    image = run.index(IMAGES["verifybamid2"])
    assert run[:image] == [
        *("run", "--rm", "--network", "none", "--pull", "never"),
        *("--user", user, "--env", "HOME=/tmp"),
    ]


def test_linux_messages_name_no_docker_desktop_step(
    linux: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setenv("DOCKER_DOWN", "1")
    with pytest.raises(DockerUnavailable, match="systemctl start docker"):
        docker_memory()
    monkeypatch.setenv("DOCKER_DENIED", "1")
    with pytest.raises(DockerUnavailable, match="may not use Docker.*rootless"):
        docker_memory()


def test_dependabot_leaves_every_image_list_alone() -> None:
    # A bump renames the image, which re-runs steps and voids the calibration. `directory`
    # names one folder, so each folder that holds a pip list has to be listed.
    config = (Path(__file__).parents[1] / ".github/dependabot.yml").read_text()
    entry = next(
        e for e in config.split("- package-ecosystem: ")[1:] if e.startswith("pip\n")
    )
    listed = set(re.findall(r"^\s*(?:directory:|-) (/docker\S*)$", entry, re.MULTILINE))
    held = {
        f"/docker/{path.parent.relative_to(DOCKER_DIR)}".removesuffix("/.")
        for path in DOCKER_DIR.rglob("*requirements.txt")
    }
    assert listed == held
    assert 'dependency-name: "*"' in entry
    assert "open-pull-requests-limit: 0" in entry


# --- deleting what a container used -----------------------------------------------------------


@pytest.fixture
def held() -> Iterator[Callable[[Path], int]]:
    """Opens a file as Docker's virtual machine keeps it: its size on the disk, after any
    deletion, is what `os.fstat` of the returned descriptor says."""
    opened: list[int] = []

    def hold(path: Path) -> int:
        opened.append(os.open(path, os.O_RDONLY))
        return opened[-1]

    yield hold
    for fd in opened:
        os.close(fd)


def _size(fd: int) -> int:
    return os.fstat(fd).st_size


def _file(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("reads")
    return path


def test_a_deleted_folder_holds_no_space_while_its_files_are_open(
    tmp_path: Path, held: Callable[[Path], int]
) -> None:
    files = [_file(tmp_path / "work" / n) for n in ("a", "sub/b", "sub/deep/c")]
    fds = [held(f) for f in files]
    delete_shared(tmp_path / "work")
    assert [_size(fd) for fd in fds] == [0, 0, 0]
    assert list(tmp_path.iterdir()) == []


def test_a_temporary_shared_folder_holds_no_space_after_it(
    tmp_path: Path, held: Callable[[Path], int]
) -> None:
    """Also when the step in it fails; a file moved out of it is a result and stays whole."""
    with shared_folder(tmp_path, ".work-") as work:
        assert work.parent == tmp_path and work.name.startswith(".work-")
        fds = [held(_file(work / "sub" / "a"))]
        result = _file(work / "result").rename(tmp_path / "result")
    with (
        pytest.raises(RuntimeError, match="step"),
        shared_folder(tmp_path, ".work-") as work,
    ):
        fds.append(held(_file(work / "a")))
        raise RuntimeError("step")
    assert [_size(fd) for fd in fds] == [0, 0]
    assert list(tmp_path.iterdir()) == [result] and result.read_text() == "reads"


def test_what_a_link_in_the_folder_points_to_is_untouched(tmp_path: Path) -> None:
    """Nextflow links the lab's panel and the user's calls into its tasks' folders."""
    panel, calls = _file(tmp_path / "lab" / "panel"), _file(tmp_path / "calls")
    work = tmp_path / "work"
    (work / "task").mkdir(parents=True)
    (work / "task" / "calls").symlink_to(calls)
    (work / "task" / "lab").symlink_to(panel.parent)
    (work / "gone").symlink_to(tmp_path / "absent")
    delete_shared(work)
    assert not work.exists()
    assert panel.read_text() == calls.read_text() == "reads"


def test_a_file_with_a_second_name_keeps_its_content(tmp_path: Path) -> None:
    other, work = _file(tmp_path / "other"), tmp_path / "work"
    work.mkdir()
    (work / "same").hardlink_to(other)
    delete_shared(work)
    assert not work.exists() and other.read_text() == "reads"


def test_a_file_that_cannot_be_opened_is_deleted_all_the_same(
    tmp_path: Path, held: Callable[[Path], int], capfd: pytest.CaptureFixture[str]
) -> None:
    shut, plain = _file(tmp_path / "work" / "a"), _file(tmp_path / "work" / "b")
    os.mkfifo(tmp_path / "work" / "pipe")  # opening one to write waits for a reader
    fds = [held(shut), held(plain)]
    shut.chmod(0)
    delete_shared(tmp_path / "work")
    assert [_size(fd) for fd in fds] == [5, 0]
    assert list(tmp_path.iterdir()) == []
    assert capfd.readouterr() == ("", "")


def test_a_folder_that_is_a_link_or_gone_is_refused_as_rmtree_does(
    tmp_path: Path,
) -> None:
    inside = _file(tmp_path / "real" / "a")
    link = tmp_path / "work"
    link.symlink_to(inside.parent)
    with pytest.raises(OSError):
        delete_shared(link)
    delete_shared(link, ignore_errors=True)
    assert inside.read_text() == "reads"
    with pytest.raises(FileNotFoundError):
        delete_shared(tmp_path / "gone")
    delete_shared(tmp_path / "gone", ignore_errors=True)


def test_a_file_gone_meanwhile_does_not_stop_the_deletion(
    tmp_path: Path, held: Callable[[Path], int], monkeypatch: pytest.MonkeyPatch
) -> None:
    fds = [held(_file(tmp_path / "work" / n)) for n in ("a", "b")]
    real, gone = os.open, list[str]()

    def opening(path: Any, flags: int, *args: Any, **kwargs: Any) -> int:
        if path in ("a", "b") and not gone:
            gone.append(path)
            (tmp_path / "work" / path).unlink()
        return real(path, flags, *args, **kwargs)

    monkeypatch.setattr(os, "open", opening)
    delete_shared(tmp_path / "work")
    assert gone and sorted(_size(fd) for fd in fds) == [0, 5]
    assert list(tmp_path.iterdir()) == []
