"""ci.yml's `changes` job: which pull requests skip the checks."""

import re
import subprocess
import textwrap
from pathlib import Path

import pytest

WORKFLOW = Path(__file__).parents[1] / ".github/workflows/ci.yml"


def _decision() -> str:
    """The shell of the step that decides, as the workflow has it."""
    step = re.search(r"id: decide\n +run: \|\n((?: {10}.*\n)+)", WORKFLOW.read_text())
    assert step, "ci.yml has no step `decide`"
    return textwrap.dedent(step[1])


def _git(repo: Path, *arguments: str) -> None:
    identity = ("-c", "user.name=t", "-c", "user.email=t@example.invalid")
    quiet = ("-c", "core.hooksPath=/dev/null", "-c", "commit.gpgsign=false")
    subprocess.run(
        ["git", *identity, *quiet, *arguments],
        cwd=repo,
        check=True,
        capture_output=True,
    )


def _write(repo: Path, name: str, text: str) -> None:
    path = repo / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)


def _run(repo: Path) -> tuple[int, str]:
    """The step's exit status and what it wrote to GITHUB_OUTPUT, run as the runner runs bash."""
    output = repo.parent / "output"
    output.write_text("")
    done = subprocess.run(
        ["bash", "--noprofile", "--norc", "-eo", "pipefail", "-c", _decision()],
        cwd=repo,
        env={"PATH": "/usr/bin:/bin", "GITHUB_OUTPUT": str(output)},
        capture_output=True,
        check=False,
    )
    return done.returncode, output.read_text()


@pytest.fixture
def repo(tmp_path: Path) -> Path:
    repo = tmp_path / "repo"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main")
    _write(repo, "src/a.py", "a = 1\n")
    _write(repo, "docs/a.md", "a\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "base")
    return repo


def _merge_of(repo: Path, *names: str) -> None:
    """Check out what a pull request changing `names` is tested on, its base having moved on."""
    _git(repo, "switch", "-qc", "change")
    for name in names:
        _write(repo, name, "changed\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "change")
    _git(repo, "switch", "-q", "main")
    _write(repo, "src/other.py", "code merged into the base meanwhile\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-qm", "base moves")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge", "change")


@pytest.mark.parametrize(
    ("names", "code"),
    [
        (("README.md", "docs/a.md", "docs/images/a.png", "src/deep/notes.md"), "false"),
        (("LICENSE", "NOTICE", "CITATION.cff"), "false"),
        ((".github/ISSUE_TEMPLATE/bug_report.yml", ".github/FUNDING.yml"), "false"),
        ((".github/pull_request_template.md", ".claude/skills/x/SKILL.md"), "false"),
        (("README.md", "src/a.py"), "true"),
        ((".github/workflows/ci.yml",), "true"),
        (("src/docs/a.py",), "true"),
        (("src/LICENSE",), "true"),
        (("uv.lock",), "true"),
    ],
)
def test_only_a_change_to_text_skips_the_checks(
    repo: Path, names: tuple[str, ...], code: str
) -> None:
    _merge_of(repo, *names)
    assert _run(repo) == (0, f"code={code}\n")


def test_code_moved_into_docs_is_a_change_to_code(repo: Path) -> None:
    _git(repo, "switch", "-qc", "change")
    _git(repo, "mv", "src/a.py", "docs/a.py")
    _git(repo, "commit", "-qm", "move")
    _git(repo, "switch", "-q", "main")
    _git(repo, "merge", "-q", "--no-ff", "-m", "merge", "change")
    assert _run(repo) == (0, "code=true\n")


def test_a_decision_that_fails_says_nothing(repo: Path) -> None:
    """The base commit is missing: no answer, which is not the plain "no" that skips `checks`."""
    status, output = _run(repo)
    assert status != 0
    assert output == ""


@pytest.mark.parametrize("name", ["checks", "macos"])
def test_only_a_plain_no_skips_the_checks(name: str) -> None:
    """Without `!cancelled()` GitHub skips `checks` when `changes` fails or is skipped, and a
    skipped job satisfies a required check."""
    job = re.search(
        rf"\n  {name}:\n    needs: changes\n(?:    #.*\n)*    if: >-\n((?: {{6}}.*\n)+)",
        WORKFLOW.read_text(),
    )
    assert job, f"ci.yml has no `{name}` with `needs: changes` and a condition"
    condition = " ".join(job[1].split())
    assert condition.startswith(
        "${{ !cancelled() && needs.changes.outputs.code != 'false' && ("
    )
    assert condition.endswith(") }}")


def test_a_push_and_a_pull_request_ignore_the_same_paths() -> None:
    block = re.search(r"paths-ignore:\n((?: +- .*\n)+)", WORKFLOW.read_text())
    assert block
    push = [
        line.strip().removeprefix("- ").strip('"') for line in block[1].splitlines()
    ]
    assert re.findall(r"':\(exclude,glob\)(.+?)'", _decision()) == push
