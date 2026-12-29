"""What docs/stable-interface.md promises: the commands and options, the JSON fields and
words, the exit codes, and that files and settings under the project's old name are found
or named."""

import argparse
import json
import subprocess
from collections.abc import Callable
from pathlib import Path

import pytest
from fixtures.contract import key_paths
from fixtures.store_mini import Row, seed, seed_coverage

from genokeeper import check, cli, config, env, refresh, schedule
from genokeeper.ancestry import build_fine
from genokeeper.calibrate import hg002
from genokeeper.carrier import Answer
from genokeeper.demo import install as demo
from genokeeper.exits import Exit
from genokeeper.history import ChangeKind
from genokeeper.store.db import (
    OLD_STORE_NAME,
    STORE_NAME,
    Kind,
    Level,
    Topic,
    Validity,
    connect,
    store_path,
)

PAGE = Path(__file__).parents[1] / "docs" / "stable-interface.md"
_FILTERS = "--gene --marker --text --min-reliability --min-validity"
# Every promised command with its promised options.
COMMANDS = {
    "run": "--fastq1 --fastq2 --reads --reference --sex --threads --genotypes --clinvar38",
    "query": f"--topic {_FILTERS} --list-unassessed --run --db --json",
    "show": "--run --db --json",
    "genotype": "--gene --marker --run --db --json",
    "changes": f"--base --run --all {_FILTERS} --json",
    "dashboard": "--run --db --out --lang",
    "explain": "--dry-run --lang --run --db --min-reliability --min-validity",
    "refresh": "--explain",
    "check-updates": "--notify",
    "schedule": "",
    "demo": "--dir",
    "calibrate": "",
}
OPEN_COMMANDS = {"build-faf", "build-fine-panel"}
# The promised fields of one result, in `query`, `show` and `genotype`.
RESULT = {
    *("id", "kind", "topic", "gene", "marker", "genotype", "reliability", "validity"),
    *("effect", "actionable", "sources", "gene_call", "dates", "claim"),
    *("marker.rsid", "marker.grch38", "genotype.gt", "genotype.dosage"),
    *("genotype.allele", "reliability.level", "reliability.p_wrong"),
    *("reliability.p_wrong_ci", "reliability.gq", "reliability.flags"),
    *("reliability.warnings", "reliability.row_type", "validity.level"),
    *("validity.source_level", "validity.reason", "claim.type", "claim.condition"),
    *("claim.classification", "claim.gene", "claim.drugs", "claim.withheld"),
}
QUERY = {
    *("format", "run_id", "versions", "findings", "hidden", "unassessed", "coverage"),
    *("unassessed_sites", "unassessed.total", "unassessed.by_gene"),
    *(f"unassessed.by_gene.{k}" for k in ("sites", "withheld", "topics", "reasons")),
}
SHOW = {"format", "run_id", "statement"}
ANSWERS = "carrier not_a_carrier probably_not_a_carrier unknown needs_confirmation"
ANSWERS += " possible_carrier information"
GENOTYPE = {
    *("format", "run_id", "assessed", "sites", "gene"),
    *("answer", "classification", "condition", "not_a_finding_because"),
}
CHANGES = {
    *("format", "base", "run", "refresh", "failed", "check", "changes", "research"),
    "note",
}


def _parsers() -> dict[str, argparse.ArgumentParser]:
    (subparsers,) = (
        a
        for a in cli.build_parser()._actions
        if isinstance(a, argparse._SubParsersAction)
    )
    return dict(subparsers.choices)


@pytest.fixture
def home(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """An empty working folder with an empty lab, as an installed genokeeper has it."""
    monkeypatch.setattr(config, "_REPO", tmp_path / "no-checkout")
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path / "lab"))
    monkeypatch.chdir(tmp_path)
    return tmp_path


def test_the_promised_commands_and_options_are_there() -> None:
    parsers = _parsers()
    assert set(parsers) == set(COMMANDS) | OPEN_COMMANDS
    page = PAGE.read_text()
    for name, options in COMMANDS.items():
        there = {o for a in parsers[name]._actions for o in a.option_strings}
        assert set(options.split()) <= there, name
        assert f"`{name}`" in page or f"`{name} " in page, name
        assert [o for o in options.split() if f"`{o}`" not in page] == [], name


def _claims() -> list[Row]:
    claim = {"type": "x", "condition": "c", "classification": "p", "gene": "BRCA1"}
    claim |= {"drugs": [], "withheld": []}
    return [
        Row("x:1", claim=claim),
        Row(
            "clinvar:2",
            kind="unassessed",
            dosage="unknown",
            level="low",
            pos=1002,
            warnings=["genotype unknown: no-call"],
        ),
    ]


def test_the_promised_json_is_printed(
    home: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    def printed(*argv: str) -> set[str]:
        assert cli.main([*argv, "--json"]) == 0
        document = json.loads(capsys.readouterr().out)
        assert next(iter(document)) == "format" and document["format"] == 1
        return key_paths(document)

    with connect(home / "reports" / STORE_NAME) as con:
        seed(con, _claims())
        seed_coverage(con, "BRCA1", 1.0)
    page = PAGE.read_text()
    for argv, promised in {
        ("query", "--gene", "BRCA1", "--list-unassessed"): QUERY | RESULT,
        ("show", "x:1"): SHOW | RESULT,
        ("genotype", "--gene", "BRCA1"): GENOTYPE | RESULT,
        ("changes",): CHANGES,
    }.items():
        assert sorted(promised - printed(*argv)) == [], argv
        named = {p.rsplit(".", 1)[-1] for p in promised}
        assert sorted(n for n in named if f"`{n}`" not in page) == [], argv


def test_the_promised_words() -> None:
    """A word may be added; none of these goes or is renamed."""
    page = PAGE.read_text()
    for words, promised in {
        Kind: "finding watch non_finding unassessed",
        Topic: "risks carrier drugs traits wellness ancestry research",
        Level: "high medium low",
        Validity: "strong moderate limited conflicting",
        ChangeKind: "entered left level new gone details publications",
        Answer: ANSWERS,
    }.items():
        assert set(promised.split()) <= {str(w) for w in words}
        assert [w for w in promised.split() if f"`{w}`" not in page] == []


# --- exit codes -----------------------------------------------------------------------------


def _busy(home: Path, monkeypatch: pytest.MonkeyPatch) -> list[str]:
    def refused(*_a: object, **_k: object) -> None:
        raise refresh.RefreshRefused("another refresh")

    monkeypatch.setattr(refresh, "refresh_lock", refused)
    return ["refresh"]


def _no_notifier(home: Path, monkeypatch: pytest.MonkeyPatch) -> list[str]:
    monkeypatch.setattr(schedule.sys, "platform", "darwin")
    monkeypatch.setattr(schedule.shutil, "which", lambda _name: None)
    return ["schedule", "install"]


def _notifier_fails(home: Path, monkeypatch: pytest.MonkeyPatch) -> list[str]:
    monkeypatch.setattr(check, "run", lambda *_a, **_k: ({"sources": []}, Exit.PARTLY))
    return ["check-updates", "--notify"]


def _foreign_folder(home: Path, monkeypatch: pytest.MonkeyPatch) -> list[str]:
    (home / "mine").mkdir()
    (home / "mine" / "notes.txt").write_text("mine")
    monkeypatch.setattr(demo, "_download", None)
    return ["demo", "--dir", str(home / "mine")]


def _panel_fails(home: Path, monkeypatch: pytest.MonkeyPatch) -> list[str]:
    def fails(_lab: Path) -> Path:
        raise ValueError("no download")

    monkeypatch.setattr(build_fine, "build_fine_panel", fails)
    return ["build-fine-panel"]


type _Argv = list[str] | Callable[[Path, pytest.MonkeyPatch], list[str]]
# One way each command cannot do what was asked, and its code.
CODES: dict[str, tuple[_Argv, Exit]] = {
    "run": (["run"], Exit.REFUSED),
    "query": (["query"], Exit.REFUSED),
    "show": (["show", "clinvar:1"], Exit.REFUSED),
    "genotype": (["genotype", "--gene", "BRCA1"], Exit.REFUSED),
    "changes": (["changes", "--base", "nope"], Exit.REFUSED),
    "dashboard": (["dashboard"], Exit.REFUSED),
    "explain": (["explain", "--dry-run"], Exit.REFUSED),
    "refresh": (_busy, Exit.REFUSED),
    "check-updates": (_notifier_fails, Exit.PARTLY),
    "schedule": (_no_notifier, Exit.REFUSED),
    "calibrate": (["calibrate", "--only", "hg002_cells"], Exit.REFUSED),
    "build-faf": (["build-faf"], Exit.REFUSED),
    "demo": (_foreign_folder, Exit.REFUSED),
    "build-fine-panel": (_panel_fails, Exit.FAILED),
}


def test_every_command_has_its_code() -> None:
    assert set(CODES) == set(_parsers())


@pytest.mark.parametrize("name", sorted(CODES))
def test_a_command_that_cannot_ends_with_its_code(
    name: str,
    home: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    argv, code = CODES[name]
    argv = argv if isinstance(argv, list) else argv(home, monkeypatch)
    assert cli.main(argv) is code
    captured = capsys.readouterr()
    assert name == "check-updates" or captured.err
    assert not (home / "reports" / STORE_NAME).exists()


def test_a_code_outside_the_table_is_a_bug(monkeypatch: pytest.MonkeyPatch) -> None:
    def register(subparsers: cli.Subparsers) -> None:
        subparsers.add_parser("x").set_defaults(handler=lambda _args: 7)  # pyright: ignore[reportUnknownLambdaType]

    monkeypatch.setattr(cli, "REGISTRARS", (register,))
    with pytest.raises(ValueError, match="7"):
        cli.main(["x"])


# --- the old name ---------------------------------------------------------------------------


def _store(path: Path, statement: str) -> None:
    with connect(path) as con:
        seed(con, [Row(statement)])


def test_a_store_under_the_old_name_is_used_and_not_renamed(
    home: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    reports = home / "reports"
    assert store_path(reports) == reports / STORE_NAME  # a new one gets the new name
    _store(reports / OLD_STORE_NAME, "clinvar:1")
    assert store_path(reports) == reports / OLD_STORE_NAME
    assert cli.main(["show", "clinvar:1"]) == 0
    assert capsys.readouterr().err == ""
    assert not (reports / STORE_NAME).exists()


def test_of_two_stores_the_new_name_is_read_and_the_other_is_named(
    home: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    reports = home / "reports"
    _store(reports / OLD_STORE_NAME, "clinvar:1")
    _store(reports / STORE_NAME, "clinvar:2")
    assert cli.main(["show", "clinvar:2"]) == 0
    (line,) = capsys.readouterr().err.splitlines()
    assert OLD_STORE_NAME in line and "--db" in line
    old = str(reports / OLD_STORE_NAME)
    assert cli.main(["show", "clinvar:1", "--db", old]) == 0
    assert capsys.readouterr().err == ""


def test_an_old_lab_variable_stops_every_command(
    home: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """Going on would read, or fill, another lab folder than the user's."""
    env.say_old.cache_clear()
    monkeypatch.delenv("GENOKEEPER_HOME")
    monkeypatch.setenv("GENOMELAB_HOME", str(home / "lab"))
    for command in (cli.main, hg002.main):  # the second as `python -m` runs it
        with pytest.raises(SystemExit) as stopped:
            command(["query"] if command is cli.main else ["layout"])
        assert stopped.value.code == Exit.REFUSED
    err = capsys.readouterr().err
    assert "GENOMELAB_HOME is no longer read" in err and "GENOKEEPER_HOME" in err
    assert "no findings store" not in err
    monkeypatch.setenv("GENOKEEPER_HOME", str(home / "lab"))
    assert cli.main(["query"]) is Exit.REFUSED
    assert "no findings store" in capsys.readouterr().err


# --- the gVCF option ------------------------------------------------------------------------


def test_vcf_is_a_hidden_name_of_gvcf(
    home: Path, capsys: pytest.CaptureFixture[str]
) -> None:
    said: list[str] = []
    for flag in ("--gvcf", "--vcf"):
        assert cli.main(["run", flag, "none.g.vcf.gz"]) is Exit.REFUSED
        said.append(capsys.readouterr().err)
    assert said[0] == said[1]
    text = _parsers()["run"].format_help()
    assert "--gvcf" in text and "--vcf" not in text


def test_experimental_parts_say_so() -> None:
    for name, option in (
        ("run", "--gvcf"),
        ("explain", "--model"),
        ("calibrate", "--platform"),
    ):
        (action,) = (a for a in _parsers()[name]._actions if option in a.option_strings)
        assert "experimental" in str(action.help), option


def test_the_bootstrap_stops_on_the_old_lab_variable(tmp_path: Path) -> None:
    script = Path(__file__).parents[1] / "scripts" / "bootstrap.sh"
    done = subprocess.run(
        ["bash", str(script), "--check"],
        env={"PATH": "/usr/bin:/bin", "HOME": str(tmp_path), "GENOMELAB_HOME": "/old"},
        capture_output=True,
        text=True,
        check=False,
    )
    assert done.returncode == 1
    assert "GENOKEEPER_HOME" in done.stderr
    assert not (tmp_path / "genome-lab").exists()
