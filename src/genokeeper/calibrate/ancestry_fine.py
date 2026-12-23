"""The `ancestry_fine` calibration table: what the fine reference can say about people whose
group is known, measured on its own individuals, and so which statements `ancestry:closest`
may make.

Held-out measurement (`measure`): the reference's individuals are split into `FOLDS` parts at
random (`SEED`); for each part, the PCA and the centroids are rebuilt without it and its
individuals (those of a group with at least `MIN_GROUP` individuals) are projected, with
`REPLICATES` half-block repeats each. Per group: how often the nearest centroid is the
group's own. Per factor of `CLEAR_FACTORS`: of the claims "clearly closest" it would make (gap
above the factor times the repeat spread), how many name the wrong group; the table keeps the
smallest factor whose wrong share is at most `WRONG_CLAIM_MAX` over at least `MIN_CLAIMS`
claims, or none. The outlier distance is the 99th percentile of a held-out individual's
distance to its own centroid in units of that group's spread.

A small group (`SMALL_GROUPS`, fewer than `MIN_GROUP` individuals) is named only through the
leave-one-out check: each of its individuals is projected against a reference without it, and
the group is named when at most one of them is not nearest to it. That is a count of a few
trials, reported as a count. Check (a) of the design, a held-out independent set, is a later
change.

Adversary and anchor: the table stops a statement the reference cannot support (a group named
with a confidence the held-out people do not show). Its anchor is the reference's own
individuals and the versions in `versions.json` (the panel manifest's sha256, the plink2
image and this module's design constants), which a run recomputes and never reads from the
table it judges.
"""

import json
import math
import random
import tempfile
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from genokeeper.ancestry import closest
from genokeeper.ancestry.closest import MIN_CENTROID, MIN_GROUP, REPLICATES, Centroid
from genokeeper.ancestry.panel_fine import read_fam
from genokeeper.calibrate import tables
from genokeeper.calibrate.tables import Current

NAME = "ancestry_fine"
TABLE = "table.json"
FORMAT = 1
FOLDS = 5
SEED = 20261223
CLEAR_FACTORS = (2.0, 3.0, 4.0, 6.0, 8.0)
WRONG_CLAIM_MAX = 0.05
MIN_CLAIMS = 30
SMALL_GROUPS = ("Jew_Ashkenazi.HO",)
# Of the small group's individuals, how many may miss and the group still be named.
SMALL_MISSES = 1
DESIGN = "1"


@dataclass(frozen=True)
class Outcome:
    """One held-out individual: its group, the group the reference ranks first, the gap to
    the second, the first's repeat spread and its distance to its own centroid over that
    centroid's spread."""

    group: str
    first: str
    gap: float
    repeat_spread: float
    own_scaled: float


@dataclass(frozen=True)
class AncestryFineTable:
    """The measures `ancestry:closest` reads: per-group held-out accuracy ([right, total]),
    the factor for "clearly closest" (None: none qualified) with each factor's [claims,
    wrong], the outlier distance and each small group's leave-one-out count."""

    folds: int
    seed: int
    n_pc: int
    replicates: int
    sites: int
    accuracy: dict[str, list[int]]
    clear: dict[str, list[int]]
    clear_factor: float | None
    outlier_scaled: float
    small: dict[str, dict[str, Any]]
    report: dict[str, Any] = field(default_factory=dict[str, Any])

    def named_small(self) -> set[str]:
        """The small groups whose leave-one-out check passed."""
        return {g for g, v in self.small.items() if v["named"]}

    def to_json(self) -> str:
        return json.dumps({"format": FORMAT, **asdict(self)}, indent=1, sort_keys=True)

    @staticmethod
    def from_json(text: str) -> AncestryFineTable:
        data = json.loads(text)
        if data.pop("format", None) != FORMAT:
            raise ValueError(f"ancestry_fine table format is not {FORMAT}")
        return AncestryFineTable(**data)


def p99(values: Sequence[float]) -> float:
    """The 99th percentile by the nearest-rank rule."""
    ordered = sorted(values)
    return ordered[max(0, math.ceil(0.99 * len(ordered)) - 1)]


def summarise(
    outcomes: Sequence[Outcome],
    small: Mapping[str, tuple[int, int, int]],
    *,
    sites: int,
) -> AncestryFineTable:
    """The table from the held-out `outcomes` and each small group's (individuals, nearest to
    their own group, tested) leave-one-out count."""
    accuracy: dict[str, list[int]] = {}
    for o in outcomes:
        row = accuracy.setdefault(o.group, [0, 0])
        row[0] += o.first == o.group
        row[1] += 1
    clear: dict[str, list[int]] = {}
    chosen = None
    for factor in CLEAR_FACTORS:
        claims = [o for o in outcomes if o.gap > factor * o.repeat_spread]
        wrong = sum(o.first != o.group for o in claims)
        clear[str(factor)] = [len(claims), wrong]
        if (
            chosen is None
            and len(claims) >= MIN_CLAIMS
            and wrong <= WRONG_CLAIM_MAX * len(claims)
        ):
            chosen = factor
    return AncestryFineTable(
        folds=FOLDS,
        seed=SEED,
        n_pc=closest.N_PC,
        replicates=REPLICATES,
        sites=sites,
        accuracy=dict(sorted(accuracy.items())),
        clear=clear,
        clear_factor=chosen,
        outlier_scaled=p99([o.own_scaled for o in outcomes]),
        small={
            g: {
                "n": n,
                "right": right,
                "tested": tested,
                "named": tested == n and right >= tested - SMALL_MISSES,
            }
            for g, (n, right, tested) in small.items()
        },
    )


# --- the measurement (plink2 in a container) ------------------------------------------------


def _write_keep(path: Path, rows: Sequence[tuple[str, str]]) -> Path:
    path.write_text("".join(f"{g}\t{i}\n" for g, i in rows))
    return path


def _cents(
    coords: Mapping[str, Sequence[float]],
    group_of: Mapping[str, str],
    train: set[str],
    groups: set[str],
) -> dict[str, Centroid]:
    own = {i: x for i, x in coords.items() if i in train}
    return {
        g: c
        for g, c in closest.centroids(own, group_of, minimum=MIN_CENTROID).items()
        if g in groups
    }


def measure(ref: Path, work: Path) -> AncestryFineTable:
    """The table for the reference in `ref`, its scratch files under `work`. Containers:
    plink2 in pgsc_calc's image."""
    bed = ref / "pruned.bed"
    fam = read_fam(ref / "pruned.fam")
    group_of = {iid: g for g, iid in fam}
    sizes = Counter(g for g, _ in fam)
    big = {g for g, n in sizes.items() if n >= MIN_GROUP}
    order = [iid for _, iid in fam]
    random.Random(SEED).shuffle(order)
    fold_of = {iid: k % FOLDS for k, iid in enumerate(order)}
    subsets = closest.block_subsets(ref / "pruned.bim")
    sites = sum(1 for _ in (ref / "pruned.bim").open())
    outcomes: list[Outcome] = []
    for k in range(FOLDS):
        scratch = work / f"fold{k}"
        scratch.mkdir(parents=True)
        test = [(g, i) for g, i in fam if fold_of[i] == k and g in big]
        train = {i for _, i in fam if fold_of[i] != k}
        train_file = _write_keep(
            scratch / "train.txt", [(g, i) for g, i in fam if i in train]
        )
        test_file = _write_keep(scratch / "test.txt", test)
        closest.run_pca(bed, scratch / "pca", keep=train_file)
        coords = closest.project(bed, scratch / "pca", scratch / "all")
        cents = _cents(coords, group_of, train, big)
        reps = []
        for r, ids in enumerate(subsets):
            listing = scratch / f"sites{r}.txt"
            listing.write_text("".join(f"{v}\n" for v in ids))
            reps.append(
                closest.project(
                    bed,
                    scratch / "pca",
                    scratch / f"rep{r}",
                    keep=test_file,
                    extract=listing,
                )
            )
        for g, iid in test:
            outcomes.append(
                _outcome(g, coords[iid], [r[iid] for r in reps], cents, sites)
            )
    return summarise(
        outcomes, _small_groups(bed, fam, group_of, big, work), sites=sites
    )


def _outcome(
    group: str,
    x: Sequence[float],
    replicates: Sequence[Sequence[float]],
    cents: Mapping[str, Centroid],
    sites: int,
) -> Outcome:
    found = closest.measure(x, replicates, cents, sites)
    order = sorted(found.distances.values())
    first = min(found.distances, key=found.distances.__getitem__)
    own = found.distances[group] / cents[group].spread
    return Outcome(group, first, order[1] - order[0], found.repeat_spread, own)


def _small_groups(
    bed: Path,
    fam: Sequence[tuple[str, str]],
    group_of: Mapping[str, str],
    big: set[str],
    work: Path,
) -> dict[str, tuple[int, int, int]]:
    """Each of `SMALL_GROUPS` present in the reference: leave one of its individuals out,
    rebuild the PCA, and see whether it is nearest to its own group."""
    found = {}
    for group in SMALL_GROUPS:
        members = [i for g, i in fam if g == group]
        if not members:
            continue
        right = 0
        for m, iid in enumerate(members):
            scratch = work / f"loo-{group}-{m}"
            scratch.mkdir(parents=True)
            train = {i for _, i in fam if i != iid}
            train_file = _write_keep(
                scratch / "train.txt", [(g, i) for g, i in fam if i in train]
            )
            closest.run_pca(bed, scratch / "pca", keep=train_file)
            coords = closest.project(bed, scratch / "pca", scratch / "all")
            cents = _cents(coords, group_of, train, big | {group})
            right += closest.ranked(coords[iid], cents)[0][0] == group
        found[group] = (len(members), right, len(members))
    return found


def build_table(ref: Path) -> AncestryFineTable:
    """`measure` under a scratch folder inside the reference's folder."""
    with tempfile.TemporaryDirectory(dir=ref, prefix=".measure-") as tmp:
        return measure(ref, Path(tmp))


# --- the file, the versions, the report -----------------------------------------------------


def write_ancestry_fine(folder: Path, table: AncestryFineTable) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    (folder / TABLE).write_text(table.to_json())
    (folder / tables.REPORT).write_text(report(table) + "\n")


def open_ancestry_fine(lab: Path) -> tuple[AncestryFineTable | None, str | None]:
    """The lab's table, or None and why: not built, stale or unreadable."""
    found = tables.open_table(lab, NAME)
    if not isinstance(found, Current):
        return None, found.reason
    try:
        return AncestryFineTable.from_json((found.folder / TABLE).read_text()), None
    except (OSError, ValueError, KeyError, TypeError) as e:
        return (
            None,
            f"ancestry_fine table unreadable ({' '.join(str(e).split())}); {tables.RUN}",
        )


def report(table: AncestryFineTable) -> str:
    right = sum(v[0] for v in table.accuracy.values())
    total = sum(v[1] for v in table.accuracy.values())
    lines = [
        (
            f"held-out nearest group is the individual's own: {right} of {total}"
            f" ({len(table.accuracy)} groups, {table.folds} folds, {table.n_pc} components,"
            f" {table.sites} sites)"
        ),
        "clearly-closest claims by factor [claims, wrong]: "
        + ", ".join(f"{f}: {v}" for f, v in table.clear.items()),
        f"factor kept: {table.clear_factor}",
        f"outlier distance (own centroid, in spreads, 99th percentile): {table.outlier_scaled:.2f}",
    ]
    for group, v in table.small.items():
        lines.append(
            f"{group}: {v['right']} of {v['tested']} leave-one-out nearest to it;"
            f" {'named' if v['named'] else 'not named'}"
        )
    return "\n".join(lines)


def versions(lab: Path) -> dict[str, str]:
    """What the table is measured under: the reference's manifest (its panel checksums,
    counts and sites), the plink2 image, and this module's design and constants. `OSError`
    without the manifest (`tables.open_table` reads that as stale)."""
    from genokeeper.ancestry.build_fine import MANIFEST, reference_dir
    from genokeeper.checksum import sha256_file
    from genokeeper.containers import IMAGES

    return {
        "panel": sha256_file(reference_dir(lab) / MANIFEST),
        "plink2": IMAGES["pgsc_plink2"],
        "design": DESIGN,
        "constants": json.dumps(
            [closest.N_PC, MIN_GROUP, MIN_CENTROID, REPLICATES, closest.KEEP_FRACTION,
             closest.BLOCK, closest.SEED, FOLDS, SEED, list(CLEAR_FACTORS),
             WRONG_CLAIM_MAX, MIN_CLAIMS, list(SMALL_GROUPS), SMALL_MISSES]
        ),
    }  # fmt: skip
