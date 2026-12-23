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
    ref: Path, p_dir: Path, train_keep: Path, work: Path, *, reuse: bool = True
) -> list[Person]:
    """The reference's individuals that are not in `train_keep` (the P file's training set)
    and whose group is one of `p_dir`'s labels, projected on `p_dir` (one container, one
    thread); (own label, shares) each."""
    spec = json.loads((p_dir / fine_admixture.GROUPS_FILE).read_text())
    label_of = {g: label for label in spec["groups"] for g in label.split(SEPARATOR)}
    trained = {
        line.split("\t")[1] for line in train_keep.read_text().splitlines() if line
    }
    test = [
        (g, i)
        for g, i in panel_fine.read_fam(ref / "pruned.fam")
        if i not in trained and g in label_of
    ]
    keep = work / "held-keep.txt"
    work.mkdir(parents=True, exist_ok=True)
    keep.write_text("".join(f"{g}\t{i}\n" for g, i in test))
    bed = work / "held" / "pruned.bed"
    if not bed.is_file():
        closest.subset_bed(ref / "pruned.bed", keep, bed.with_suffix(""))
    order = panel_fine.read_fam(bed.with_suffix(".fam"))
    rows = fine_admixture.project(bed, p_dir, work / "held-out", reuse=reuse)
    return [(label_of[g], row) for (g, _), row in zip(order, rows, strict=True)]


def describe(people: Sequence[Person]) -> dict[str, object]:
    """Per-label recovery and, per threshold, the parts (group names only, no individuals)."""
    return {
        "individuals": len(people),
        "labels": [
            _score(frozenset([label]), people).__dict__
            for label in sorted({p[0] for p in people})
        ],
        "by threshold": {
            str(t): [p.__dict__ for p in merge_path(people, t)] for t in THRESHOLDS
        },
    }


def main(argv: Sequence[str] | None = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) != 4:
        print("usage: recoverable REF P_DIR TRAIN_KEEP WORK", file=sys.stderr)
        return 2
    ref, p_dir, keep, work = (Path(a) for a in args)
    print(json.dumps(describe(held_out(ref, p_dir, keep, work)), indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
