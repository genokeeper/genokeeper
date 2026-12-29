"""`genokeeper demo`: the HG002 store downloaded from the demo's release, checked against its
manifest, and written into a folder Claude Code or Codex can work in."""

import hashlib
import html
import json
import re
import shlex
import shutil
import tomllib
from pathlib import Path

import duckdb
import pytest
from fixtures.demo_site import RUN1, RUN2, packaged, serve

import genokeeper
from genokeeper import cli, refresh_log
from genokeeper.config import DEMO_MARKER, skill_resource
from genokeeper.demo import MANIFEST, REFRESH_LOG_FILE, STORE_FILE
from genokeeper.demo import install as inst
from genokeeper.demo.frame import FRAME, FRAME_SUMMARY, TERMS
from genokeeper.demo.install import QUESTIONS, DemoRefused, install
from genokeeper.store.db import OLD_STORE_NAME, SCHEMA_VERSION


@pytest.fixture(scope="module")
def site(tmp_path_factory: pytest.TempPathFactory) -> Path:
    return packaged(tmp_path_factory.mktemp("site"))


def _copy(site: Path, tmp_path: Path) -> Path:
    """A copy of the site a test may tamper with."""
    return Path(shutil.copytree(site, tmp_path / "site"))


def _files(folder: Path) -> list[str]:
    return sorted(str(p.relative_to(folder)) for p in folder.rglob("*"))


def _pin(monkeypatch: pytest.MonkeyPatch, site: Path, base: str) -> None:
    """`genokeeper demo` pinned to `site`'s manifest at `base`."""
    sha256 = hashlib.sha256((site / MANIFEST).read_bytes()).hexdigest()
    monkeypatch.setattr(inst, "pinned", lambda: (base, sha256))


CHECKED = "genokeeper demo: checked, the manifest and both files match their sha256"


@pytest.mark.parametrize("changed", [MANIFEST, STORE_FILE, REFRESH_LOG_FILE])
def test_a_failed_check_never_says_checked(
    site: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    changed: str,
) -> None:
    served = _copy(site, tmp_path)
    with (served / changed).open("ab") as f:
        f.write(b"\n")
    with serve(served) as base:
        _pin(monkeypatch, site, base)
        assert cli.main(["demo", "--dir", str(tmp_path / "d")]) == 2
    err = capsys.readouterr().err
    assert "sha256" in err and "checked" not in err


def test_the_package_pins_a_release_and_its_manifest() -> None:
    base, sha256 = inst.pinned()
    assert base.startswith(
        "https://github.com/genokeeper/hg002-demo/releases/download/"
    )
    assert base.endswith("/") and re.fullmatch(r"[0-9a-f]{64}", sha256)


def test_a_demo_packaged_before_1_0_installs(site: Path, tmp_path: Path) -> None:
    """Its store is published under the old name (the pinned release's is), and a folder
    that holds one keeps that name."""
    served = _copy(site, tmp_path)
    (served / STORE_FILE).rename(served / OLD_STORE_NAME)
    manifest = json.loads((served / MANIFEST).read_text())
    manifest["files"][OLD_STORE_NAME] = manifest["files"].pop(STORE_FILE)
    (served / MANIFEST).write_text(json.dumps(manifest))
    reports = tmp_path / "d" / "reports"
    with serve(served) as base:
        install(tmp_path / "d", base=base)
        assert (reports / STORE_FILE).is_file()
        (reports / STORE_FILE).rename(reports / OLD_STORE_NAME)
        install(tmp_path / "d", base=base)
    assert (reports / OLD_STORE_NAME).is_file() and not (reports / STORE_FILE).exists()


def test_a_manifest_the_package_does_not_pin_is_refused(
    site: Path, tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A release whose assets were replaced: the manifest's own sha256 is not the pin."""
    folder = tmp_path / "d"
    with serve(site) as base:
        monkeypatch.setattr(inst, "pinned", lambda: (base, "0" * 64))
        assert cli.main(["demo", "--dir", str(folder)]) == 2
    assert not folder.exists()


def test_install_writes_folder(site: Path, tmp_path: Path) -> None:
    with serve(site) as base:
        folder = install(tmp_path / "d", base=base)
    assert folder == tmp_path / "d"
    assert json.loads((folder / DEMO_MARKER).read_text()) == json.loads(
        (site / MANIFEST).read_text()
    )
    reports = folder / "reports"
    assert (reports / STORE_FILE).read_bytes() == (site / STORE_FILE).read_bytes()
    assert sorted(p.name for p in (reports / "snapshots").iterdir()) == [RUN1, RUN2]
    log = folder / "lab" / "refresh" / refresh_log.LOG
    assert log.read_bytes() == (site / REFRESH_LOG_FILE).read_bytes()
    page = (folder / "dashboard.html").read_text(encoding="utf-8")
    assert html.escape(FRAME_SUMMARY) in page and html.escape(FRAME) in page
    assert html.escape(TERMS) in page
    project = tomllib.loads((folder / "pyproject.toml").read_text())
    assert project["project"]["dependencies"] == [
        f"genokeeper=={genokeeper.__version__}"
    ]
    assert project["project"]["requires-python"] == ">=3.14,<3.15"
    assert "build-system" not in project
    for agent in (".claude", ".agents"):
        skill = folder / agent / "skills" / "genome-ask" / "SKILL.md"
        assert skill.read_bytes() == skill_resource().read_bytes()
    agents = (folder / "AGENTS.md").read_text(encoding="utf-8")
    assert FRAME in agents and "explanations are not generated here" in agents
    claude = (folder / "CLAUDE.md").read_text(encoding="utf-8")
    assert claude.splitlines()[1:] == ["@AGENTS.md"]
    codex = tomllib.loads((folder / ".codex" / "config.toml").read_text())
    assert codex == {"web_search": "disabled"}
    assert not list(tmp_path.rglob("*.part"))


def test_a_second_install_leaves_the_users_own_files(
    site: Path, tmp_path: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    """0.4.0 wrote neither `AGENTS.md` nor `.codex/`: one found there is the user's."""
    own = ("AGENTS.md", ".codex/config.toml")
    with serve(site) as base:
        folder = install(tmp_path / "d", base=base)
        assert "left your own" not in capsys.readouterr().err
        for name in own:
            (folder / name).write_text("my own\n")
        install(folder, base=base)
    err = capsys.readouterr().err
    for name in own:
        assert (folder / name).read_text() == "my own\n"
        assert f"left your own {name} as it is" in err
    # `AGENTS.md` is not ours to import, so `CLAUDE.md` says it all itself.
    assert FRAME in (folder / "CLAUDE.md").read_text(encoding="utf-8")


@pytest.mark.parametrize(
    ("link", "target"), [("AGENTS.md", "CLAUDE.md"), ("CLAUDE.md", "AGENTS.md")]
)
def test_install_never_writes_through_a_link(
    site: Path, tmp_path: Path, link: str, target: str
) -> None:
    outside = tmp_path / "skill"
    outside.mkdir()
    (outside / "SKILL.md").write_text("name: genome-ask, my edit")
    with serve(site) as base:
        folder = install(tmp_path / "d", base=base)
        (folder / link).unlink()
        (folder / link).symlink_to(target)
        shutil.rmtree(folder / ".agents" / "skills" / "genome-ask")
        (folder / ".agents" / "skills" / "genome-ask").symlink_to(outside)
        install(folder, base=base)
    for name in (link, target):
        assert FRAME in (folder / name).read_text(encoding="utf-8")
    assert (folder / link).is_symlink()
    assert (outside / "SKILL.md").read_text() == "name: genome-ask, my edit"


def test_install_refuses_sha_mismatch(site: Path, tmp_path: Path) -> None:
    served = _copy(site, tmp_path)
    with (served / STORE_FILE).open("ab") as f:
        f.write(b"\0")
    with serve(served) as base, pytest.raises(DemoRefused, match="sha256"):
        install(tmp_path / "d", base=base)
    assert not (tmp_path / "d" / "reports" / STORE_FILE).exists()
    assert not list(tmp_path.rglob("*.part"))


@pytest.mark.parametrize(
    "plant",
    [
        "CREATE VIEW extra AS SELECT content FROM read_text('{secret}')",
        "CREATE MACRO plus_one(x) AS x + 1",
    ],
)
def test_install_refuses_a_store_that_runs_sql(
    site: Path, tmp_path: Path, plant: str
) -> None:
    """A store and manifest swapped on the release: the sha256 matches, the catalog does not."""
    secret = tmp_path / "secret.txt"
    secret.write_text("the user's own file")
    served = _copy(site, tmp_path)
    with duckdb.connect(str(served / STORE_FILE)) as con:
        con.execute(plant.format(secret=secret))
    manifest = json.loads((served / MANIFEST).read_text())
    store = (served / STORE_FILE).read_bytes()
    manifest["files"][STORE_FILE] = hashlib.sha256(store).hexdigest()
    (served / MANIFEST).write_text(json.dumps(manifest))
    folder = tmp_path / "d"
    with serve(served) as base, pytest.raises(DemoRefused, match="views or macros"):
        install(folder, base=base)
    assert not (folder / "reports" / STORE_FILE).exists()
    assert not list(folder.rglob("*.part"))
    for f in (p for p in folder.rglob("*") if p.is_file()):
        assert b"the user's own file" not in f.read_bytes(), f


def test_install_takes_a_folder_finder_touched(site: Path, tmp_path: Path) -> None:
    folder = tmp_path / "d"
    folder.mkdir()
    for name in (".DS_Store", ".localized", "._notes"):
        (folder / name).write_bytes(b"finder")
    with serve(site) as base:
        install(folder, base=base)
    assert (folder / "reports" / STORE_FILE).is_file()


def test_refused_download_keeps_the_earlier_marker(site: Path, tmp_path: Path) -> None:
    folder = tmp_path / "d"
    with serve(site) as base:
        install(folder, base=base)
    earlier = (folder / DEMO_MARKER).read_bytes()
    served = _copy(site, tmp_path)
    manifest = json.loads((served / MANIFEST).read_text())
    manifest["version"] = "9.9.9"  # a newer release whose store comes in cut
    (served / MANIFEST).write_text(json.dumps(manifest))
    with (served / STORE_FILE).open("ab") as f:
        f.write(b"x")
    with serve(served) as base, pytest.raises(DemoRefused, match="sha256"):
        install(folder, base=base)
    assert (folder / DEMO_MARKER).read_bytes() == earlier


def test_install_refuses_schema_mismatch(site: Path, tmp_path: Path) -> None:
    served = _copy(site, tmp_path)
    manifest = json.loads((served / MANIFEST).read_text())
    manifest["schema_version"] = SCHEMA_VERSION + 1
    (served / MANIFEST).write_text(json.dumps(manifest))
    with serve(served) as base, pytest.raises(DemoRefused, match="upgrade genokeeper"):
        install(tmp_path / "d", base=base)
    assert not (tmp_path / "d").exists()


@pytest.mark.parametrize("marker", [None, '{"name": "a project of its own"}'])
def test_install_refuses_foreign_folder(
    site: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    marker: str | None,
) -> None:
    folder = tmp_path / "d"
    folder.mkdir()
    (folder / "notes.txt").write_text("mine")
    if marker is not None:  # a `demo.json` that is not a demo manifest
        (folder / DEMO_MARKER).write_text(marker)
    with serve(site) as base:
        with pytest.raises(DemoRefused, match=r"not a demo folder \(no demo\.json\)"):
            install(folder, base=base)
        _pin(monkeypatch, site, base)
        assert cli.main(["demo", "--dir", str(folder)]) == 2
    assert _files(folder) == sorted(["notes.txt", *([DEMO_MARKER] if marker else [])])
    assert (folder / "notes.txt").read_text() == "mine"
    err = capsys.readouterr().err.splitlines()
    assert len(err) == 1 and "not a demo folder" in err[0]


def test_install_updates_demo_folder(site: Path, tmp_path: Path) -> None:
    folder = tmp_path / "d"
    with serve(site) as base:
        install(folder, base=base)
        (folder / ".venv").mkdir()
        (folder / ".venv" / "pyvenv.cfg").write_text("kept")
        (folder / "notes.md").write_text("mine")
        install(folder, base=base)
    assert (folder / ".venv" / "pyvenv.cfg").read_text() == "kept"
    assert (folder / "notes.md").read_text() == "mine"
    assert (folder / "reports" / STORE_FILE).read_bytes() == (
        site / STORE_FILE
    ).read_bytes()


def test_install_cut_download_leaves_no_store(site: Path, tmp_path: Path) -> None:
    folder = tmp_path / "d"
    with (
        serve(site, cut_store_at=4096) as base,
        pytest.raises(DemoRefused, match="sha256"),
    ):
        install(folder, base=base)
    assert not (folder / "reports" / STORE_FILE).exists()
    assert not list(tmp_path.rglob("*.part"))
    with serve(site) as base:
        install(folder, base=base)
    assert (folder / "reports" / STORE_FILE).read_bytes() == (
        site / STORE_FILE
    ).read_bytes()


def test_install_prints_next_steps(
    site: Path,
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """The dashboard's path, how to start an agent and three questions, last on stdout;
    the size line on stderr, no progress line without a terminal, no bootstrap to run."""
    folder = tmp_path / "d"
    with serve(site) as base:
        _pin(monkeypatch, site, base)
        assert cli.main(["demo", "--dir", str(folder)]) == 0
    out, err = capsys.readouterr()
    lines = out.splitlines()
    assert [line.strip() for line in lines[-3:]] == [
        f"{n}. {q}" for n, q in enumerate(QUESTIONS, 1)
    ]
    cd = lines.index(f"  cd {shlex.quote(str(folder))} && uv sync")
    assert all(word in lines[cd + 1] for word in ("claude", "codex", "trust"))
    assert any(str(folder / "dashboard.html") in line for line in lines[:cd])
    agents = (folder / "AGENTS.md").read_text(encoding="utf-8")
    assert FRAME_SUMMARY in agents and TERMS in agents
    assert all(q in agents for q in QUESTIONS)
    size = (site / STORE_FILE).stat().st_size
    said = [line for line in err.splitlines() if line.startswith("genokeeper demo: ")]
    assert f"{size / 1e6:.1f} MB" in said[0]
    # One line before each long step, so that a first run never sits silent.
    assert said[1] == CHECKED
    assert [line.split(": ")[1].split(",")[0] for line in said[2:]] == [
        "writing the store's snapshots",
        "writing the dashboard",
    ]
    assert "\r" not in err and "bootstrap" not in err
