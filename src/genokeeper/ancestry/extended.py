"""The extended model (PR 4): the fine reference plus the reference part of GSE23636's Ashkenazi
cohort, at the sites the two share, judged under the rule fixed in `gse23636`'s docstring.

`build_reference` writes `out/pruned.{bed,bim,fam}`: the lab's reference people (its sites are
the shared ones) and the cohort's reference part, all labelled `GROUP`, and the PCA and centres
(`closest.write_reference`). `measure` runs the whole `ancestry_fine` table on it (folds,
labels chosen by recovery, mixtures), then projects the held-out test part once: on the PCA
(what the production rule tells each person) and on the final P file (the share of each label).
Everything it prints is a count; the ids of `split.json` stay in the work folder.
"""

import argparse
import json
import os
import sys
from collections import Counter
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from genokeeper.ancestry import (
    build_fine,
    closest,
    fine_admixture,
    panel_fine,
    recoverable,
)
from genokeeper.ancestry.gse23636 import COHORT
from genokeeper.calibrate import ancestry_fine as af
from genokeeper.config import load_paths

GROUP = "Jew_Ashkenazi.HO"
_BYTES = tuple(tuple((b >> (2 * k)) & 3 for k in range(4)) for b in range(256))
_MAGIC = b"\x6c\x1b\x01"


def _ids(bim: Path) -> list[str]:
    return [line.split()[1] for line in bim.read_text().splitlines()]


def _rows(bed: Path, n_people: int, n_sites: int) -> list[bytes]:
    data = bed.read_bytes()
    width = (n_people + 3) // 4
    if data[:3] != _MAGIC or len(data) != 3 + width * n_sites:
        raise ValueError(f"{bed}: not a SNP-major bed of {n_people} x {n_sites}")
    return [data[3 + v * width : 3 + (v + 1) * width] for v in range(n_sites)]


def merge_beds(
    ref_bed: Path, cohort_bed: Path, wanted: Sequence[str], out_bed: Path
) -> list[tuple[str, str]]:
    """`out_bed`: the people of `ref_bed`, then those people of `cohort_bed` whose id is in
    `wanted` (in the cohort's order), at the reference's sites (the cohort's are matched by id
    and must be the same set); the fam rows (group, id), the cohort's under `GROUP`."""
    ref_fam = panel_fine.read_fam(ref_bed.with_suffix(".fam"))
    cohort_fam = panel_fine.read_fam(cohort_bed.with_suffix(".fam"))
    sites = _ids(ref_bed.with_suffix(".bim"))
    cohort_sites = _ids(cohort_bed.with_suffix(".bim"))
    if sorted(sites) != sorted(cohort_sites):
        raise ValueError(
            f"the cohort has {len(cohort_sites)} sites, the reference {len(sites)}: not the same set"
        )
    at = {v: i for i, v in enumerate(cohort_sites)}
    take = [k for k, (_, iid) in enumerate(cohort_fam) if iid in set(wanted)]
    ref_rows = _rows(ref_bed, len(ref_fam), len(sites))
    cohort_rows = _rows(cohort_bed, len(cohort_fam), len(sites))
    n = len(ref_fam) + len(take)
    pad = [1] * ((n + 3) // 4 * 4 - n)
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    with out_bed.open("wb") as handle:
        handle.write(_MAGIC)
        for v, site in enumerate(sites):
            theirs = [c for byte in cohort_rows[at[site]] for c in _BYTES[byte]]
            codes = [c for byte in ref_rows[v] for c in _BYTES[byte]][: len(ref_fam)]
            codes += [theirs[k] for k in take] + pad
            handle.write(
                bytes(
                    a | b << 2 | c << 4 | d << 6
                    for a, b, c, d in zip(
                        codes[0::4], codes[1::4], codes[2::4], codes[3::4], strict=True
                    )
                )
            )
    rows = [*ref_fam, *((GROUP, cohort_fam[k][1]) for k in take)]
    out_bed.with_suffix(".bim").write_text(ref_bed.with_suffix(".bim").read_text())
    out_bed.with_suffix(".fam").write_text(
        "".join(f"{g} {i} 0 0 0 -9\n" for g, i in rows)
    )
    return rows


def build_reference(lab: Path, work: Path, out: Path) -> Path:
    """The extended reference in `out` (see the module docstring)."""
    parts = json.loads((work / "split.json").read_text())["parts"]
    if parts is None:
        raise ValueError("the cleaned cohort is too small to split")
    merge_beds(
        lab / build_fine.FOLDER / "pruned.bed",
        work / f"{COHORT}.bed",
        parts["reference"],
        out / "pruned.bed",
    )
    closest.write_reference(out)
    return out / "pruned.bed"


def _verdicts(
    table: af.AncestryFineTable, out: Path, test_bed: Path, work: Path, n: int
) -> dict[str, Any]:
    rule = af.Rule(
        table.clear_factor, table.outlier_scaled, tuple(table.gated), table.clear
    )
    nameable = set(table.accuracy) | table.named_small()
    cents = closest.read_centroids(out)
    sites = len(_ids(out / "pruned.bim"))
    pca = out / closest.PCA_DIR
    coords = closest.project(test_bed, pca, work / "test-pca")
    reps = []
    for r, ids in enumerate(closest.block_subsets(out / "pruned.bim")):
        listing = work / f"test-sites{r}.txt"
        listing.write_text("".join(f"{v}\n" for v in ids))
        reps.append(
            closest.project(test_bed, pca, work / f"test-rep{r}", extract=listing)
        )
    told: Counter[str] = Counter()
    nearest: Counter[str] = Counter()
    for iid, x in coords.items():
        o = af._outcome(  # pyright: ignore[reportPrivateUsage]
            GROUP, -1, x, [r[iid] for r in reps], cents, nameable, sites
        )
        told[af.judge(o, rule)] += 1
        nearest[o.first_named] += 1
    return {
        "people": n,
        "told": dict(told),
        "nearest named group is the Ashkenazi group": nearest[GROUP],
        "nearest named group otherwise": {
            g: c for g, c in sorted(nearest.items(), key=lambda t: -t[1]) if g != GROUP
        },
    }


def _shares(
    table: af.AncestryFineTable, out: Path, test_bed: Path, work: Path
) -> dict[str, Any]:
    if not table.merged:
        return {"labels": "none: fewer than two labels recovered"}
    rows = fine_admixture.project(test_bed, out / fine_admixture.P_DIR, work / "test-q")
    mine = table.merged.get(GROUP, "")
    own = [r.get(mine, 0.0) for r in rows]
    top: Counter[str] = Counter(max(r, key=r.__getitem__) for r in rows)
    return {
        "the Ashkenazi group's label": mine,
        "its share, mean": round(sum(own) / len(own), 4),
        "its share, people above 0.5": sum(x > 0.5 for x in own),
        "its share, people above 0.8": sum(x > 0.8 for x in own),
        "label with the largest share": dict(top.most_common()),
    }


def measure(work: Path, out: Path) -> dict[str, Any]:
    """The table on the extended reference `out`, then the test part projected once."""
    parts = json.loads((work / "split.json").read_text())["parts"]
    table = af.build_table(out)
    (out / "table.json").write_text(table.to_json())
    (out / "report.txt").write_text(af.report(table) + "\n")
    test_bed = work / "test" / "pruned.bed"
    merge_beds(
        out / "pruned.bed",
        work / f"{COHORT}.bed",
        parts["test"],
        work / "with-test" / "pruned.bed",
    )
    test_fam = panel_fine.read_fam(work / "with-test" / "pruned.fam")
    keep = [line for line in test_fam if line[1] in set(parts["test"])]
    keep_file = work / "test-keep.txt"
    keep_file.write_text("".join(f"{g}\t{i}\n" for g, i in keep))
    closest.subset_bed(
        work / "with-test" / "pruned.bed", keep_file, test_bed.with_suffix("")
    )
    result: dict[str, Any] = {
        "table": {
            "reference people": len(panel_fine.read_fam(out / "pruned.fam")),
            "ashkenazi group size": table.accuracy.get(GROUP, [0, 0])[1],
            "accuracy": table.accuracy.get(GROUP),
            "factor kept": table.clear_factor,
            "claims out of fold (nested)": table.nested,
            "ranges held": table.range_coverage,
            "labels at the kept threshold": table.recovery,
        },
        "test part": _verdicts(table, out, test_bed, work, len(parts["test"])),
        "shares of the test part": _shares(table, out, test_bed, work),
    }
    kept = os.environ.get(af.KEEP_ENV)
    if kept:
        held = recoverable.held_out(
            out,
            Path(kept) / "sim-p",
            Path(kept) / "sim-keep.txt",
            Path(kept) / "sim-held",
        )
        result["recovery before merging"] = recoverable.describe(held)
    return result


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="the extended model of PR 4")
    parser.add_argument(
        "work", type=Path, help="gse23636's work folder (split.json, cohort.bed)"
    )
    parser.add_argument("out", type=Path, help="the extended reference's folder")
    parser.add_argument("--threads", type=int, default=fine_admixture.THREADS)
    args = parser.parse_args(argv)
    fine_admixture.THREADS = closest.PLINK_THREADS = args.threads
    lab = load_paths().lab
    if not (args.out / "pruned.bed").is_file():
        build_reference(lab, args.work, args.out)
    print(json.dumps(measure(args.work, args.out), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
