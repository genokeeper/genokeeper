"""The further splits of the extended model (spec 7.1 item 3): the same cleaned cohort split by
each of `extended.FURTHER_SEEDS`, the extended reference and its table rebuilt on each split,
and every test of the main split judged again (`extended.assess`).

One folder per seed under `root` (`seed-<value>`): its own `gse/` (the cohort's files copied,
its own `split.json`; ids stay there), `ref/` (the reference, `table.json`), `keep/` (the table's
kept files) and, last, `result.json` and `verdicts.json` (the pass or fail of each test, written
whole and renamed). A stage whose output exists is not run again: the reference, the table, each
fold's outcomes, each P file and each finished projection. Leave-one-out is skipped (the label is
named by check (a), so its count is not needed); the figures that depend on it differ from the
main run's only in that count and in the label's entry in the accuracy table.
"""

import argparse
import json
import os
import shutil
import sys
from collections.abc import Sequence
from pathlib import Path

from genokeeper.ancestry import closest, extended, fine_admixture, gse23636
from genokeeper.calibrate import ancestry_fine as af
from genokeeper.config import load_paths


def prepare_work(main: Path, folder: Path, seed: int) -> Path:
    """`folder/gse`: the cohort's files copied from `main` (the container mounts a folder,
    not a link) and a `split.json` of the main one's cleaned people split by `seed`."""
    work = folder / "gse"
    work.mkdir(parents=True, exist_ok=True)
    for ext in (".bed", ".bim", ".fam"):
        target = work / f"{gse23636.COHORT}{ext}"
        if not target.is_file():
            shutil.copy(main / f"{gse23636.COHORT}{ext}", target)
    path = work / "split.json"
    if not path.is_file():
        cleaned = json.loads((main / "split.json").read_text())["cleaned"]
        parts = gse23636.split(cleaned, seed)
        if parts is None:
            raise ValueError("the cleaned cohort is too small to split")
        tmp = path.with_suffix(".tmp")
        tmp.write_text(
            json.dumps(
                {
                    "seed": seed,
                    "cleaned": cleaned,
                    "parts": {"reference": parts[0], "test": parts[1]},
                },
                indent=1,
            )
        )
        tmp.replace(path)
    return work


def _write(path: Path, text: str) -> None:
    tmp = path.with_suffix(".tmp")
    tmp.write_text(text)
    tmp.replace(path)


def run_seed(
    lab: Path, main: Path, root: Path, seed: int, full_table: Path | None
) -> Path:
    """The seed's `verdicts.json` (finished earlier, or made now)."""
    folder = root / f"seed-{seed}"
    done = folder / extended.SEED_FILE
    if done.is_file():
        return done
    work = prepare_work(main, folder, seed)
    out = folder / "ref"
    if not (out / "pruned.bed").is_file():
        extended.build_reference(lab, work, out)
    table_file = out / "table.json"
    if table_file.is_file():
        table = af.AncestryFineTable.from_json(table_file.read_text())
    else:
        table = af.build_table(out)
        _write(out / "report.txt", af.report(table) + "\n")
        _write(table_file, table.to_json())
    result = extended.assess(work, out, table, lab, full_table)
    _write(folder / "result.json", json.dumps(result, indent=1))
    _write(done, json.dumps({"seed": seed, "tests": result["tests"]}, indent=1))
    return done


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="the further seeds of the extended model"
    )
    parser.add_argument("work", type=Path, help="the main split's work folder")
    parser.add_argument("root", type=Path, help="where the seeds' folders go")
    parser.add_argument("--threads", type=int, default=fine_admixture.THREADS)
    parser.add_argument("--full-table", type=Path)
    parser.add_argument("--only", type=int, help="one seed instead of all five")
    args = parser.parse_args(argv)
    fine_admixture.THREADS = closest.PLINK_THREADS = args.threads
    seeds = [args.only] if args.only else list(extended.FURTHER_SEEDS)
    lab = load_paths().lab
    os.environ[af.SKIP_SMALL_ENV] = "1"
    for seed in seeds:
        os.environ[af.KEEP_ENV] = str(args.root / f"seed-{seed}" / "keep")
        print(
            f"seed {seed}: {run_seed(lab, args.work, args.root, seed, args.full_table)}"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
