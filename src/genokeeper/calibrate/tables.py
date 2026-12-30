"""The calibration tables and the one command that rebuilds them (`genokeeper calibrate`).

Every table is a row of `TABLES`: its name, the tables it needs built first, the versions it
is measured under (`versions(lab)`, the run's own computation) and its builder
(`build(lab, threads)`, which raises `RunRefused` naming a missing input and the command
that supplies it). A table lives in `folder(lab, name)`, written whole or not at all by
`write_table` with a `versions.json` beside what its writer left (and the writer's optional
`report.txt`). `open_table` is the one staleness check: no folder or no `versions.json` is
`NOT_CALIBRATED`, a versions key that differs is "stale: <key>, ... changed; run `genokeeper
calibrate`". `judge` also reads a current one: `calibrate` builds a table no run can read
(`Damaged`) once a copy of it is kept beside it, and leaves one the disk refuses (`Refused`). `calibrate` builds each stale table, every table before those that need it.

3c's rows are `small_variants` (2b's HG003 table), `hg002_cells` (needing it), `stage3`
(3a), `deletions` (3b) and `foundation` (`calibrate.foundation`); 3d's are `cnv`, `insertions`
and `paralogs`, none needing another. Their versions and builders are
`genokeeper.calibrate.build.ROWS`, reached here only when called, because `build` imports
the pipeline, which imports this module. A later slice adds its rows there, never a command
or a flag.

The check's anchor comes from the versions each row computes from what the lab runs, which
a table measured under others cannot move because `open_table` never reads the expected
versions from the table it judges.
"""

import json
import os
import secrets
import shutil
import sys
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path

from genokeeper import calibrate as calibrate_package
from genokeeper import containers
from genokeeper.align import DNBSEQ
from genokeeper.calibrate import calibration_dir
from genokeeper.calibrate.table import PLATFORM_KEY
from genokeeper.checksum import sha256_file
from genokeeper.exits import Exit

VERSIONS = "versions.json"
REPORT = "report.txt"
BASES = "bases.json"  # each library's bases, beside the versions and in none of them
RUN = "run `genokeeper calibrate`"
NOT_CALIBRATED = f"not calibrated: {RUN}"
# Measured on no reads: one table, beside DNBSEQ's, serves every platform.
SHARED = frozenset({"ancestry_fine"})
# The mark of the machine in `versions.json`, which only a table made on Linux x86_64 carries:
# a Mac's, and every table of an earlier release, has none and stays valid.
MACHINE = "machine"
FROM_LINUX = "measured on Linux, not compared with a Mac"


def run_calibrate(name: str = "") -> str:
    """`RUN` for the platform this process works on, and its table `name`."""
    platform = calibrate_package.platform
    if platform == DNBSEQ or name in SHARED:
        return RUN
    return f"run `genokeeper calibrate --platform {platform}`"


@dataclass(frozen=True)
class Table:
    """A calibration table: its name, the tables it needs, its versions and its builder."""

    name: str
    needs: tuple[str, ...]
    versions: Callable[[Path], dict[str, str]]
    build: Callable[[Path, int], None]
    # False for a table whose optional input the lab lacks: it is then left out of the
    # default `calibrate`, of `stale_tables` and of the counts, so an optional table never
    # changes what the command does on a lab that did not ask for it. `--only` still runs it.
    wanted: Callable[[Path], bool] = lambda lab: True
    # The calibration libraries (`records.RECORDED`) it is measured on.
    libraries: tuple[str, ...] = ()


@dataclass(frozen=True)
class Current:
    """A table measured under the versions asked for, in `folder`."""

    folder: Path
    versions: dict[str, str]


@dataclass(frozen=True)
class Stale:
    """A table that is missing or measured under other versions, and why."""

    reason: str


class Damaged(Stale):
    """One whose files were read and make no table."""


class Refused(Stale):
    """One with a file the disk does not give; it says nothing of the table, which stays."""


class Outdated(Stale):
    """A ready-made one measured with another version of a tool than this machine's."""


# What reading a file that is no table of ours raises: cut, another format, another shape.
DAMAGE = (LookupError, ValueError, TypeError, AttributeError)


def _row(
    name: str,
    libraries: tuple[str, ...],
    needs: tuple[str, ...] = (),
    wanted: Callable[[Path], bool] = lambda lab: True,
) -> Table:
    def versions(lab: Path) -> dict[str, str]:
        from genokeeper.calibrate import build  # it imports the pipeline

        path = folder(lab, name) / VERSIONS
        try:
            return build.ROWS[name][0](lab)
        except FileNotFoundError:
            if name not in build.WITHOUT_TRUTHS or not path.is_file():
                raise
            return build.WITHOUT_TRUTHS[name](lab, json.loads(path.read_text()))

    def build(lab: Path, threads: int) -> None:
        from genokeeper.calibrate.build import ROWS

        ROWS[name][1](lab, threads)

    return Table(name, needs, versions, build, wanted, libraries)


def _has_fine_reference(lab: Path) -> bool:
    from genokeeper.ancestry.build_fine import has_reference

    # `SHARED`: measured beside DNBSEQ's tables, not again for another platform.
    return calibrate_package.platform == DNBSEQ and has_reference(lab)


_HG002 = ("pcrfree", "pcr")
_TRIO = (*_HG002, "hg003", "hg004")
TABLES: dict[str, Table] = {
    table.name: table
    for table in (
        _row("small_variants", ("hg003",)),
        _row("hg002_cells", ("pcrfree",), needs=("small_variants",)),
        _row("stage3", _TRIO),
        _row("deletions", _HG002),
        _row("cnv", _TRIO),
        _row("insertions", _HG002),
        _row("paralogs", _TRIO),
        _row("foundation", _TRIO),
        _row("slice3f", ("pcrfree", "hg003", "hg004")),
        _row("ancestry_fine", (), wanted=_has_fine_reference),
    )
}


def folder(lab: Path, name: str) -> Path:
    """Where the table `name` lives."""
    return (lab / "calibration" if name in SHARED else calibration_dir(lab)) / name


def table_files(lab: Path) -> dict[str, Path]:
    """Every file of each table that exists but its text report and hidden files (Finder's
    `.DS_Store`), by its path under `calibration/`. A run records their sha256s
    (`run.inputs["tables"]`) and a refresh runs again when one differs on disk: a table built
    again under the same versions can hold something else."""
    root = lab / "calibration"
    return {
        path.relative_to(root).as_posix(): path
        for name in TABLES
        if (folder(lab, name) / VERSIONS).is_file()
        for path in sorted(folder(lab, name).rglob("*"))
        if path.is_file() and path.name != REPORT and path.name[0] != "."
    }


def library_bases(table: Path) -> dict[str, int]:
    """The bases of each library the table in the folder `table` was measured on; empty for
    a table an earlier release wrote."""
    path = table / BASES
    return json.loads(path.read_text()) if path.is_file() else {}


def _recorded_bases(lab: Path, name: str) -> dict[str, int]:
    from genokeeper.calibrate.records import read_record  # it imports the pipeline

    found = {
        key: read_record(lab, key)
        for key in (TABLES[name].libraries if name in TABLES else ())
    }
    return {
        key: int(record.metrics["total_bases"])
        for key, record in found.items()
        if record is not None and "total_bases" in record.metrics
    }


def _platform_mark(name: str) -> dict[str, str]:
    """The sequencer in the versions of every table of another platform than DNBSEQ."""
    platform = calibrate_package.platform
    return {} if platform == DNBSEQ or name in SHARED else {PLATFORM_KEY: platform}


def _marks(name: str) -> dict[str, str]:
    """What `write_table` adds to the versions of the table `name` made here."""
    return _platform_mark(name) | (
        {MACHINE: containers.PLATFORM} if containers.AMD64 else {}
    )


def made_elsewhere(recorded: Mapping[str, str]) -> bool:
    """Whether versions were `recorded` on Linux x86_64 and this is another machine."""
    return MACHINE in recorded and not containers.AMD64


def from_linux(lab: Path, names: Iterable[str]) -> list[str]:
    """Those of the tables `names` that were `made_elsewhere`."""
    paths = {n: p for n in names if (p := folder(lab, n) / VERSIONS).is_file()}
    return [n for n, p in paths.items() if made_elsewhere(json.loads(p.read_text()))]


def ready_list(lab: Path) -> Path:
    """What `genokeeper.calibrate.pack` wrote: its archive's sha256 and each file's, by path."""
    return lab / "calibration" / f"ready-{calibrate_package.platform}.json"


def ready_files(lab: Path) -> dict[str, str]:
    path = ready_list(lab)
    return json.loads(path.read_text())["files"] if path.is_file() else {}


def is_ready(lab: Path, path: Path) -> bool:
    """Whether the file at `path` is the one the ready-made tables' pack wrote."""
    shipped = ready_files(lab).get(path.relative_to(lab).as_posix())
    return shipped is not None and shipped == sha256_file(path)


def write_table(
    lab: Path, name: str, write: Callable[[Path], None], versions: Mapping[str, str]
) -> Path:
    """`write(staging)` into a hidden staging folder beside the table's folder, then
    `versions.json` and the libraries' bases (`BASES`), swapped in whole: a reader sees the old table or the new one, never
    half of one, and a writer that fails leaves the old one. Returns the folder."""
    target = folder(lab, name)
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = target.with_name(f".{name}.{secrets.token_hex(4)}")
    staging.mkdir()
    try:
        write(staging)
        if bases := _recorded_bases(lab, name):
            (staging / BASES).write_text(json.dumps(bases, indent=1, sort_keys=True))
        (staging / VERSIONS).write_text(
            json.dumps({**versions, **_marks(name)}, indent=1, sort_keys=True)
        )
        old = target.with_name(f".{name}.old-{secrets.token_hex(4)}")
        if target.exists():
            os.replace(target, old)
        os.replace(staging, target)
        shutil.rmtree(old, ignore_errors=True)
    finally:
        shutil.rmtree(staging, ignore_errors=True)
    return target


def _one_line(error: BaseException) -> str:
    return " ".join(str(error).split())


def _linux_build(recorded: str, ours: str) -> bool:
    """Whether `recorded` is the Linux x86_64 build of the image this machine runs as `ours`:
    they count as equal, and a run on such a table is marked (`from_linux`)."""
    return not containers.AMD64 and any(
        (recorded, ours) == (linux, containers.ARM64_IMAGES[image])
        for image, linux in containers.AMD64_IMAGES.items()
    )


# A recorded version that measures what today's does: key -> today's -> the recorded one, for
# the run, `calibrate` and the refresh plan alike (`open_table`).
SAME_MEASURE = {
    # Two versions with the same output on public HG002 (2026-12-27): samtools' fixmate, sort
    # and markdup on 7,123,543 reads, stats, collate with fastq, bedcov, coverage, `view -L`
    # and faidx; mosdepth on chr20. Not compared: samtools' merge, `view -N`, `view -c`,
    # index, head, dict and quickcheck. Either version may have been installed first.
    "samtools": {"1.25": "1.24", "1.24": "1.25"},
    "mosdepth": {"0.3.15": "0.3.14", "0.3.14": "0.3.15"},
}


def differing(recorded: Mapping[str, str], versions: Mapping[str, str]) -> list[str]:
    """The keys whose `recorded` version is not today's of `versions`, sorted; one
    `SAME_MEASURE` pairs with today's counts as today's."""
    return sorted(
        key
        for key in {*recorded, *versions}
        if recorded.get(key) != versions.get(key)
        and (
            key not in recorded
            or recorded[key] != SAME_MEASURE.get(key, {}).get(versions.get(key, ""))
        )
    )


def open_table(
    lab: Path, name: str, *, versions: Mapping[str, str] | None = None
) -> Current | Stale:
    """The table `name` when it was measured under `versions` (default: its row's,
    `TABLES[name].versions(lab)`; a run passes the ones it computed itself); otherwise why
    not. Versions that cannot be computed (an input missing) make it stale with the cause;
    what `SAME_MEASURE` pairs with today's counts as today's (`differing`)."""
    target = folder(lab, name)
    try:
        recorded = json.loads((target / VERSIONS).read_text())
        if not isinstance(recorded, dict):
            raise TypeError("not a JSON object")
    except FileNotFoundError as e:
        if target.is_symlink() or (target / VERSIONS).is_symlink():  # to nothing
            return Refused(
                f"unreadable {VERSIONS} ({_one_line(e)}); {run_calibrate(name)}"
            )
        return Stale(f"not calibrated: {run_calibrate(name)}")
    except OSError as e:
        return Refused(f"unreadable {VERSIONS} ({_one_line(e)}); {run_calibrate(name)}")
    except DAMAGE as e:
        return Damaged(f"unreadable {VERSIONS} ({_one_line(e)}); {run_calibrate(name)}")
    if versions is None:
        try:
            versions = TABLES[name].versions(lab)
        except (RuntimeError, OSError, ValueError) as e:  # RuntimeError: RunRefused
            return Stale(
                f"versions not computed ({_one_line(e)}); {run_calibrate(name)}"
            )
    versions = {**versions, **_platform_mark(name)}
    differ = [
        key
        for key in differing(recorded, versions)
        if key != MACHINE
        and not (key == PLATFORM_KEY and name in SHARED)
        and not _linux_build(recorded.get(key, ""), versions.get(key, ""))
    ]
    brewed = {"bwa", "samtools", "mosdepth"}  # Homebrew updates them on its own
    if differ and brewed.issuperset(differ) and is_ready(lab, target / VERSIONS):
        had = " and ".join(f"{key} {recorded.get(key)}" for key in differ)
        return Outdated(
            f"stale: {', '.join(differ)} changed; update Genokeeper or install {had}"
        )
    if differ:
        return Stale(f"stale: {', '.join(differ)} changed; {run_calibrate(name)}")
    return Current(target, {k: v for k, v in recorded.items() if k != MACHINE})


def judge(lab: Path, name: str) -> Current | Stale:
    """`open_table`, a current table read as a run reads it. A file that is gone is damage; a link
    to nothing is the disk's refusal, as its disk may not be connected."""
    from genokeeper.calibrate.build import READERS

    found = open_table(lab, name)
    if isinstance(found, Stale) or name not in READERS:
        return found
    try:
        READERS[name](found.folder)
    except (*DAMAGE, OSError) as e:
        gone = (
            isinstance(e, FileNotFoundError) and not Path(e.filename or "").is_symlink()
        )
        refused = isinstance(e, OSError) and not gone
        kind = Refused if refused else Damaged
        return kind(f"unreadable ({type(e).__name__}: {_one_line(e)})")
    return found


def _ordered(names: set[str]) -> list[str]:
    """`names` with every table before those that need it, registry order breaking ties."""
    ordered: list[str] = []
    left = [name for name in TABLES if name in names]
    while left:
        ready = next(
            (
                name
                for name in left
                if all(n in ordered or n not in names for n in TABLES[name].needs)
            ),
            None,
        )
        if ready is None:
            raise ValueError(f"calibration tables need each other: {', '.join(left)}")
        ordered.append(ready)
        left.remove(ready)
    return ordered


def wanted_tables(lab: Path) -> list[str]:
    """The tables this lab asks for: every one but an optional table whose input is absent."""
    return [name for name, table in TABLES.items() if table.wanted(lab)]


def stale_tables(lab: Path) -> list[str]:
    """The stale tables' names among `wanted_tables`, every table before those that need
    it."""
    return _ordered(
        {name for name in wanted_tables(lab) if isinstance(judge(lab, name), Stale)}
    )


def _needed(name: str) -> list[str]:
    """Every table `name` needs, directly or through another, in registry order."""
    found: set[str] = set()
    todo = list(TABLES[name].needs)
    while todo:
        need = todo.pop()
        if need not in found:
            found.add(need)
            todo += TABLES[need].needs
    return [n for n in TABLES if n in found]


def _report(lab: Path, name: str) -> None:
    path = folder(lab, name) / REPORT
    if path.is_file():
        print(path.read_text(), end="")


def _set_aside(lab: Path, name: str) -> Path:
    """A copy of the damaged table, named by its own date: a refused build leaves the table there."""
    from genokeeper.pipeline import RunRefused

    old = folder(lab, name)
    kept = old.with_name(f"{name}.unreadable-{(old / VERSIONS).stat().st_mtime_ns}")
    try:
        shutil.copytree(old, kept, dirs_exist_ok=True)
    except OSError as e:
        raise RunRefused(f"the damaged table cannot be copied to {kept}: {e}") from e
    return kept


def calibrate(lab: Path, *, only: str | None, report: bool, threads: int) -> int:
    """Build each stale table, every table before those that need it (with `only`, that
    table alone, refused while a table it needs is stale); a table whose builder refuses, or
    with a file the disk refuses, is skipped with one line, and so is every table that needs it. A current table prints
    "<name>: current". With `report`, each built table's report is printed (with `only`,
    a current one's too). Returns `Exit.REFUSED` when a table was refused, `PARTLY`
    where another was built."""
    from genokeeper.pipeline import RunRefused  # the pipeline imports this module

    if only is not None:
        if only not in TABLES:
            print(
                f"genokeeper calibrate: no table {only}; one of {', '.join(TABLES)}",
                file=sys.stderr,
            )
            return 2
        behind = [n for n in _needed(only) if isinstance(judge(lab, n), Stale)]
        if behind:
            print(
                f"genokeeper calibrate: {only} needs {', '.join(behind)}, which is not"
                f" current; {run_calibrate()}",
                file=sys.stderr,
            )
            return 2
        names = [only]
    else:
        names = list(_ordered(set(wanted_tables(lab))))
    judged = {name: judge(lab, name) for name in names}
    skipped: set[str] = set()
    refused = built = False
    for name in names:
        if name in skipped:
            continue
        found = judged[name]
        if isinstance(found, Current):
            mark = ""
            if from_linux(lab, [name]):
                mark = f" ({FROM_LINUX}); to measure your own, move {found.folder} away"
            print(f"{name}: current{mark}")
            if report and only is not None:
                _report(lab, name)
            continue
        why = found.reason.removesuffix(f"; {run_calibrate(name)}")
        try:
            if isinstance(found, Refused):
                raise RunRefused(
                    f"{why}; the disk refuses it, so it is neither built again nor removed: make"
                    " the file readable, connect its disk, or move the table away"
                )
            if isinstance(found, Outdated):
                raise RunRefused(why)
            if isinstance(found, Damaged):
                kept = _set_aside(lab, name)
                print(
                    f"genokeeper calibrate: {name}: {why}; building it again, which can take"
                    f" hours; the old one: {kept}",
                    file=sys.stderr,
                    flush=True,
                )
            TABLES[name].build(lab, threads)
        except RunRefused as e:
            dependents = [n for n in TABLES if name in _needed(n)]
            skipped |= set(dependents)
            said = f"; skipped {', '.join(dependents)}" if dependents else ""
            print(
                f"genokeeper calibrate: {name}: {_one_line(e)}{said}", file=sys.stderr
            )
            refused = True
            continue
        built = True
        if report:
            _report(lab, name)
    if refused:
        return Exit.PARTLY if built else Exit.REFUSED
    return Exit.DONE
