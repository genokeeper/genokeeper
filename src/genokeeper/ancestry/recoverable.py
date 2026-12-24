"""Which merged labels a percentage can honestly be shown for: the ones whose held-out
individuals are recovered by the projection (second fine-scale statement, step 2 of the
design's amendment of 2026-12-23).

The rule, fixed before any held-out projection was run:

- Held-out pure individuals (the fold the mixture test draws its donors from, never in the
  P file's training set) are projected on that P file, once, no bootstraps.
- A label's *recovery* is the mean, over its held-out individuals, of the share the projection
  gives the individual's own label. A label PASSES at threshold `t` when its recovery is at
  least `t` and it has at least one held-out individual. Beside it the share of its
  individuals whose own share exceeds 0.5 is reported, so a mean carried by a few shows.
- A failing label is merged with the label of largest mutual leakage: the mean share its
  individuals give the other label plus the mean share the other's individuals give it. The
  merged label's own share is the sum of its members' shares, its individuals are pooled, and
  the test is repeated until every label passes or one is left. Ties go to the sorted names.
- The thresholds reported are `THRESHOLDS`; the mixture test's gate (the shown ranges hold the
  true share in at least `COVERAGE_MIN` of donor cases) is unchanged and is run at 0.8 only.
"""

import json
import os
import random
import shutil
import sys
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from genokeeper.ancestry import closest, fine_admixture, panel_fine

THRESHOLDS = (0.6, 0.7, 0.8, 0.9)
OWN_HALF = 0.5
SEPARATOR = " + "

Shares = Mapping[str, float]  # label -> share
Person = tuple[str, Shares]  # (own label, the projection's shares)


@dataclass(frozen=True)
class Part:
    """A merged label: its fine labels, its held-out individuals, the mean own share and the
    share of individuals above `OWN_HALF`."""

    members: tuple[str, ...]
    n: int
    recovery: float
    above_half: float


def _score(members: frozenset[str], people: Sequence[Person]) -> Part:
    own = [
        sum(s.get(m, 0.0) for m in members) for label, s in people if label in members
    ]
    n = len(own)
    return Part(
        tuple(sorted(members)),
        n,
        sum(own) / n if n else 0.0,
        sum(x > OWN_HALF for x in own) / n if n else 0.0,
    )


def _leak(a: frozenset[str], b: frozenset[str], people: Sequence[Person]) -> float:
    """Mean share the individuals of `a` give `b`, plus the reverse."""
    total = 0.0
    for src, dst in ((a, b), (b, a)):
        rows = [sum(s.get(m, 0.0) for m in dst) for label, s in people if label in src]
        total += sum(rows) / len(rows) if rows else 0.0
    return total


def merge_path(people: Sequence[Person], threshold: float) -> list[Part]:
    """The parts after merging until each passes `threshold` (see the module docstring)."""
    parts = {frozenset([label]) for label, _ in people} | {
        frozenset([m]) for _, s in people for m in s
    }
    while len(parts) > 1:
        scored = {p: _score(p, people) for p in parts}
        failing = sorted(
            (p for p, sc in scored.items() if sc.n == 0 or sc.recovery < threshold),
            key=sorted,
        )
        if not failing:
            break
        best = max(
            ((a, b) for a in failing for b in parts if a != b),
            key=lambda ab: (
                _leak(ab[0], ab[1], people),
                [-ord(c) for c in " ".join(sorted(ab[0] | ab[1]))],
            ),
        )
        parts -= set(best)
        parts.add(best[0] | best[1])
    return sorted((_score(p, people) for p in parts), key=lambda x: x.members)


def held_out(
    ref: Path,
    p_dir: Path,
    train_keep: Path,
    work: Path,
    *,
    reuse: bool = True,
    fixed: Path | None = None,
) -> list[Person]:
    """The reference's individuals that are not in `train_keep` (the P file's training set)
    and whose group is one of `p_dir`'s labels, projected on `p_dir` (one container, one
    thread); (own label, shares) each. `fixed`: a `held-keep.txt` of an earlier run, whose
    individuals are used instead (those of them that `ref` has), so two references are judged
    on the same people."""
    spec = json.loads((p_dir / fine_admixture.GROUPS_FILE).read_text())
    label_of = {g: label for label in spec["groups"] for g in label.split(SEPARATOR)}
    here = panel_fine.read_fam(ref / "pruned.fam")
    if fixed is not None:
        wanted = {
            line.split("\t")[1] for line in fixed.read_text().splitlines() if line
        }
        test = [(g, i) for g, i in here if i in wanted and g in label_of]
    else:
        trained = {
            line.split("\t")[1] for line in train_keep.read_text().splitlines() if line
        }
        test = [(g, i) for g, i in here if i not in trained and g in label_of]
    keep = work / "held-keep.txt"
    work.mkdir(parents=True, exist_ok=True)
    keep.write_text("".join(f"{g}\t{i}\n" for g, i in test))
    bed = work / "held" / "pruned.bed"
    if not bed.is_file():
        closest.subset_bed(ref / "pruned.bed", keep, bed.with_suffix(""))
    order = panel_fine.read_fam(bed.with_suffix(".fam"))
    rows = fine_admixture.project(bed, p_dir, work / "held-out", reuse=reuse)
    return [(label_of[g], row) for (g, _), row in zip(order, rows, strict=True)]


def rebuild(
    ref: Path, labels_dir: Path, train_keep: Path, held_keep: Path, work: Path
) -> tuple[list[Person], dict[str, int]]:
    """The same measurement on another reference (other sites): P built on `ref` from the
    individuals of `train_keep` (those of them `ref` has) with the labels of `labels_dir`'s
    groups.json, then the held-out individuals of `held_keep` projected on it. Also the number
    of training individuals per label."""
    spec = json.loads((labels_dir / fine_admixture.GROUPS_FILE).read_text())
    merged = {g: label for label in spec["groups"] for g in label.split(SEPARATOR)}
    ids = {line.split("\t")[1] for line in train_keep.read_text().splitlines() if line}
    train_rows = [
        (g, i) for g, i in panel_fine.read_fam(ref / "pruned.fam") if i in ids
    ]
    keep = work / "train-keep.txt"
    work.mkdir(parents=True, exist_ok=True)
    keep.write_text("".join(f"{g}\t{i}\n" for g, i in train_rows))
    p_dir = work / "p"
    if not fine_admixture.p_ready(p_dir):
        closest.subset_bed(ref / "pruned.bed", keep, work / "train" / "pruned")
        fine_admixture.build_p(work / "train", merged, p_dir, keep_q=True)
    sizes: dict[str, int] = {}
    for g, _ in train_rows:
        if g in merged:
            sizes[merged[g]] = sizes.get(merged[g], 0) + 1
    return held_out(ref, p_dir, keep, work, fixed=held_keep), sizes


def split_half(
    ref: Path,
    labels_dir: Path,
    train_keep: Path,
    held_keep: Path,
    work: Path,
    *,
    seed: int = 20261223,
) -> tuple[list[Person], dict[str, int]]:
    """The control for what a recovery figure means: the largest label's individuals (training
    and held-out alike) are dealt at random into two fake labels, `HALF_A` and `HALF_B`, which
    are one population; `rebuild` then builds P and projects as for any other reference. Two
    labels that are one population cannot do better than about half each; the figure is the
    floor for a label that has one neighbour it cannot be told from."""
    spec = json.loads((labels_dir / fine_admixture.GROUPS_FILE).read_text())
    here = panel_fine.read_fam(ref / "pruned.fam")
    sizes: dict[str, int] = {}
    label_of = {g: label for label in spec["groups"] for g in label.split(SEPARATOR)}
    for g, _ in here:
        if g in label_of:
            sizes[label_of[g]] = sizes.get(label_of[g], 0) + 1
    big = max(sizes, key=sizes.__getitem__)
    members = sorted(i for g, i in here if label_of.get(g) == big)
    rng = random.Random(seed)
    rng.shuffle(members)
    half = {i: "HALF_A" if k % 2 == 0 else "HALF_B" for k, i in enumerate(members)}
    ref2 = work / "ref"
    ref2.mkdir(parents=True, exist_ok=True)
    for name in ("pruned.bed", "pruned.bim"):
        (ref2 / name).unlink(missing_ok=True)
        try:  # a file inside the folder that is mounted: a link to one outside points at nothing
            os.link(ref / name, ref2 / name)
        except OSError:  # another file system
            shutil.copyfile(ref / name, ref2 / name)
    fam = (ref / "pruned.fam").read_text().splitlines()
    (ref2 / "pruned.fam").write_text(
        "".join(
            " ".join([half.get(f.split()[1], f.split()[0]), *f.split()[1:]]) + "\n"
            for f in fam
            if f.strip()
        )
    )
    labels2 = work / "labels"
    labels2.mkdir(parents=True, exist_ok=True)
    groups = {k: v for k, v in spec["groups"].items() if k != big}
    groups |= {"HALF_A": len(groups) + 1, "HALF_B": len(groups) + 2}
    (labels2 / fine_admixture.GROUPS_FILE).write_text(
        json.dumps({"K": len(groups), "groups": groups})
    )
    return rebuild(ref2, labels2, train_keep, held_keep, work / "run")


def describe(
    people: Sequence[Person], trained: Mapping[str, int] | None = None
) -> dict[str, object]:
    """Per-label recovery (and the label's training individuals when known) and, per
    threshold, the parts (group names only, no individuals)."""
    trained = trained or {}
    return {
        "individuals": len(people),
        "labels": [
            {
                **_score(frozenset([label]), people).__dict__,
                "trained": trained.get(label),
            }
            for label in sorted({p[0] for p in people})
        ],
        "by threshold": {
            str(t): [p.__dict__ for p in merge_path(people, t)] for t in THRESHOLDS
        },
    }


def main(argv: Sequence[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if args[:1] == ["--threads"] and len(args) > 2:
        fine_admixture.THREADS = closest.PLINK_THREADS = int(args[1])
        args = args[2:]
    if args[:1] == ["split-half"] and len(args) == 6:
        ref, labels, keep, held, work = (Path(a) for a in args[1:])
        people, trained = split_half(ref, labels, keep, held, work)
        print(json.dumps(describe(people, trained), indent=1))
        return 0
    if args[:1] == ["rebuild"] and len(args) == 6:
        ref, labels, keep, held, work = (Path(a) for a in args[1:])
        people, trained = rebuild(ref, labels, keep, held, work)
        print(json.dumps(describe(people, trained), indent=1))
        return 0
    if len(args) != 4:
        print(
            "usage: recoverable [--threads N] REF P_DIR TRAIN_KEEP WORK\n"
            "       recoverable rebuild REF LABELS_DIR TRAIN_KEEP HELD_KEEP WORK\n"
            "       recoverable split-half REF LABELS_DIR TRAIN_KEEP HELD_KEEP WORK",
            file=sys.stderr,
        )
        return 2
    ref, p_dir, keep, work = (Path(a) for a in args)
    print(json.dumps(describe(held_out(ref, p_dir, keep, work)), indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
