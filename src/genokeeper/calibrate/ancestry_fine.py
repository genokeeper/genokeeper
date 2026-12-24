"""The `ancestry_fine` calibration table: what the fine reference can say about people whose
group is known, measured on its own individuals, and so which statements `ancestry:closest`
may make.

Held-out measurement (`measure`): the reference's individuals are split into `FOLDS` parts at
random (`SEED`); for each part, the PCA and the centres are rebuilt without it and every one of
its individuals, whatever its group, is projected with `REPLICATES` half-block repeats. The
nearest centre is taken over every group with a centre, nameable or not, as a run does. A
"clearly closest" claim (the nearest centre can be named, is not an outlier, and the gap to
the second exceeds the factor times the repeat spread) is wrong when the individual's group is
another. `select` takes the smallest factor of `CLEAR_FACTORS` whose claims over all held-out
individuals are wrong at most `SELECT_MARK` of the time over at least `MIN_CLAIMS` claims, after
gating the groups whose own claims are too often wrong; `summarise` also judges each fold by a
rule chosen on the other folds and keeps the factor only if those claims are wrong at most
`WRONG_CLAIM_MAX` of the time. The outlier distance is the 99th percentile of a held-out
individual's distance to its own centre in units of that group's spread.

A small group (`SMALL_GROUPS`, fewer than `MIN_GROUP` individuals) is named only through the
leave-one-out check: each of its individuals is projected against a reference without it, and
the group is named when at most one of them is not nearest to it. That is a count of a few
trials, reported as a count; a held-out independent set would be a stronger check and is
not built.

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
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from typing import Any

from genokeeper.ancestry import closest
from genokeeper.ancestry.closest import MIN_CENTROID, MIN_GROUP, REPLICATES, Centroid
from genokeeper.ancestry.panel_fine import read_fam
from genokeeper.calibrate import tables
from genokeeper.calibrate.tables import Current

NAME = "ancestry_fine"
TABLE = "table.json"
FORMAT = 2
FOLDS = 5
SEED = 20261223
CLEAR_FACTORS = (2.0, 3.0, 4.0, 6.0, 8.0)
WRONG_CLAIM_MAX = 0.05  # what a "clearly closest" claim promises, measured out of fold
# The factor is chosen under a stricter mark so the promise survives a choice made on the
# same people; a group's claims are gated when they are wrong more often than the promise.
SELECT_MARK = 0.04
MIN_CLAIMS = 30
GATE_MIN_CLAIMS = 10
SMALL_GROUPS = ("Jew_Ashkenazi.HO",)
# Of the small group's individuals, how many may miss and the group still be named.
SMALL_MISSES = 1
DESIGN = "2"


@dataclass(frozen=True)
class Outcome:
    """One held-out individual, of any group: its group, its fold, the group whose centre is
    nearest (of every group with a centre, nameable or not), whether that group can be named,
    the gap to the second nearest centre, the repeat spread of the first's distance, the
    first's distance in units of its spread, and the individual's distance to its own centre
    in units of that centre's spread (None for a group with no centre)."""

    group: str
    fold: int
    first: str
    first_nameable: bool
    gap: float
    repeat_spread: float
    first_scaled: float
    own_scaled: float | None


@dataclass(frozen=True)
class Rule:
    """What `select` keeps from a set of outcomes: the factor ("clearly closest" needs a gap
    above factor times repeat spread; None: never), the outlier distance and the groups whose
    own claims were too often wrong, and each factor's [claims, wrong]."""

    factor: float | None
    outlier: float
    gated: tuple[str, ...]
    clear: dict[str, list[int]]


@dataclass(frozen=True)
class AncestryFineTable:
    """The measures `ancestry:closest` reads. `accuracy`: per nameable group, of its held-out
    individuals how many have its own centre nearest of all centres ([right, total]). `rule`
    fields: the factor for "clearly closest" (None: never), the outlier distance, the groups
    whose "clearly closest" claims were too often wrong (`gated`: never called clear) and
    each factor's [claims, wrong] over every held-out individual. `nested`: [claims, wrong]
    when each fold is judged by a rule chosen on the other folds only. `told`: what each kind
    of held-out individual is told under the kept rule. `small`: each small group's
    leave-one-out count. `extended`: the second reference's gate
    (`ancestry.extended.measure_gate`), None where that reference is not built."""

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
    gated: list[str] = field(default_factory=list[str])
    nested: list[int] = field(default_factory=lambda: [0, 0])
    told: dict[str, dict[str, int]] = field(default_factory=dict[str, dict[str, int]])
    # The 5th, 25th, 50th, 75th and 95th percentile of the held-out individuals' repeat
    # spread: where a person's own repeat spread sits among them.
    repeat_spread: list[float] = field(default_factory=list[float])
    extended: dict[str, Any] | None = None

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


def _quantile(ordered: Sequence[float], q: float) -> float:
    return ordered[min(len(ordered) - 1, int(q * len(ordered)))]


def claims(o: Outcome, factor: float, outlier: float) -> bool:
    """Whether the run would call `o` "clearly closest" under `factor` and `outlier`, before
    the per-group gate: its nearest centre is nameable, not beyond the outlier distance, and
    the gap to the second centre exceeds the factor times the repeat spread."""
    return (
        o.first_nameable
        and o.first_scaled <= outlier
        and o.gap > factor * o.repeat_spread
    )


def select(outcomes: Sequence[Outcome]) -> Rule:
    """The smallest factor of `CLEAR_FACTORS` whose claims, over every individual in
    `outcomes` whatever its group and after gating the groups whose claims are wrong more
    often than `WRONG_CLAIM_MAX` (at least `GATE_MIN_CLAIMS` of them), are wrong for at most
    `SELECT_MARK` of at least `MIN_CLAIMS`; none if no factor qualifies. A claim naming a
    group other than the individual's own is wrong."""
    outlier = p99([o.own_scaled for o in outcomes if o.own_scaled is not None])
    clear: dict[str, list[int]] = {}
    chosen: tuple[float, tuple[str, ...]] | None = None
    for factor in CLEAR_FACTORS:
        made = [o for o in outcomes if claims(o, factor, outlier)]
        by_group: dict[str, list[int]] = {}
        for o in made:
            row = by_group.setdefault(o.first, [0, 0])
            row[0] += 1
            row[1] += o.first != o.group
        gated = tuple(
            sorted(
                g
                for g, (n, wrong) in by_group.items()
                if n >= GATE_MIN_CLAIMS and wrong > WRONG_CLAIM_MAX * n
            )
        )
        kept = [o for o in made if o.first not in gated]
        wrong = sum(o.first != o.group for o in kept)
        clear[str(factor)] = [len(kept), wrong]
        if (
            chosen is None
            and len(kept) >= MIN_CLAIMS
            and wrong <= SELECT_MARK * len(kept)
        ):
            chosen = (factor, gated)
    factor, gated = chosen if chosen else (None, ())
    return Rule(factor, outlier, gated, clear)


def judge(o: Outcome, rule: Rule) -> str:
    """What the kept `rule` tells `o`: "far" (no reference group is close), "clear" (clearly
    closest), "unnamed" (a centre that cannot be named is the nearest) or "listed" (the
    nearest nameable groups, not ranked)."""
    if o.first_scaled > rule.outlier:
        return "far"
    if not o.first_nameable:
        return "unnamed"
    if (
        rule.factor is not None
        and o.first not in rule.gated
        and o.gap > rule.factor * o.repeat_spread
    ):
        return "clear"
    return "listed"


def summarise(
    outcomes: Sequence[Outcome],
    small: Mapping[str, tuple[int, int, int]],
    *,
    sites: int,
    nameable: set[str],
) -> AncestryFineTable:
    """The table from the held-out `outcomes` (every individual of every group), the
    `nameable` groups and each small group's (individuals, nearest to their own group,
    tested) leave-one-out count. The factor is also tried out of fold: each fold is judged by
    the rule `select` makes from the others, and the factor is kept only if those claims are
    wrong for at most `WRONG_CLAIM_MAX`."""
    accuracy: dict[str, list[int]] = {}
    for o in outcomes:
        # A small group's folds could not always give it a centre: its count is the
        # leave-one-out one in `small`.
        if o.group in nameable and o.group not in small:
            row = accuracy.setdefault(o.group, [0, 0])
            row[0] += o.first == o.group
            row[1] += 1
    rule = select(outcomes)
    nested = [0, 0]
    for k in range(FOLDS):
        other = select([o for o in outcomes if o.fold != k])
        for o in outcomes:
            if o.fold == k and judge(o, other) == "clear":
                nested[0] += 1
                nested[1] += o.first != o.group
    if rule.factor is not None and nested[1] > WRONG_CLAIM_MAX * nested[0]:
        rule = Rule(None, rule.outlier, (), rule.clear)
    told: dict[str, dict[str, int]] = {}
    for o in outcomes:
        kind = "own group nameable" if o.group in nameable else "other groups"
        row = told.setdefault(
            kind,
            {
                "people": 0,
                "far": 0,
                "clear": 0,
                "clear_wrong": 0,
                "unnamed": 0,
                "listed": 0,
            },
        )
        verdict = judge(o, rule)
        row["people"] += 1
        row[verdict] += 1
        row["clear_wrong"] += verdict == "clear" and o.first != o.group
    return AncestryFineTable(
        folds=FOLDS,
        seed=SEED,
        n_pc=closest.N_PC,
        replicates=REPLICATES,
        sites=sites,
        accuracy=dict(sorted(accuracy.items())),
        clear=rule.clear,
        clear_factor=rule.factor,
        outlier_scaled=rule.outlier,
        small={
            g: {
                "n": n,
                "right": right,
                "tested": tested,
                "named": tested == n and right >= tested - SMALL_MISSES,
            }
            for g, (n, right, tested) in small.items()
        },
        gated=list(rule.gated) if rule.factor is not None else [],
        nested=nested,
        told=told,
        repeat_spread=[
            round(_quantile(sorted(o.repeat_spread for o in outcomes), q), 5)
            for q in (0.05, 0.25, 0.5, 0.75, 0.95)
        ],
    )


# --- the measurement (plink2 in a container) ------------------------------------------------


def _write_keep(path: Path, rows: Sequence[tuple[str, str]]) -> Path:
    path.write_text("".join(f"{g}\t{i}\n" for g, i in rows))
    return path


def _cents(
    coords: Mapping[str, Sequence[float]],
    group_of: Mapping[str, str],
    train: set[str],
) -> dict[str, Centroid]:
    """The centres of every group with `MIN_CENTROID` training individuals, as a run has."""
    own = {i: x for i, x in coords.items() if i in train}
    return closest.centroids(own, group_of, minimum=MIN_CENTROID)


def assign_folds(fam: Sequence[tuple[str, str]]) -> dict[str, int]:
    """Each individual's fold: the fam's order shuffled by `SEED`, dealt into `FOLDS`."""
    order = [iid for _, iid in fam]
    random.Random(SEED).shuffle(order)
    return {iid: k % FOLDS for k, iid in enumerate(order)}


def measure(ref: Path, work: Path) -> AncestryFineTable:
    """The table for the reference in `ref`, its scratch files under `work`. Containers:
    plink2 in pgsc_calc's image."""
    bed = ref / "pruned.bed"
    fam = read_fam(ref / "pruned.fam")
    group_of = {iid: g for g, iid in fam}
    sizes = Counter(g for g, _ in fam)
    big = {g for g, n in sizes.items() if n >= MIN_GROUP}
    small = _small_groups(bed, fam, group_of, work)
    nameable = big | {
        g
        for g, (n, right, tested) in small.items()
        if tested == n and right >= tested - SMALL_MISSES
    }
    fold_of = assign_folds(fam)
    subsets = closest.block_subsets(ref / "pruned.bim")
    sites = sum(1 for _ in (ref / "pruned.bim").open())
    outcomes: list[Outcome] = []
    for k in range(FOLDS):
        scratch = work / f"fold{k}"
        scratch.mkdir(parents=True)
        test = [(g, i) for g, i in fam if fold_of[i] == k]
        train = {i for _, i in fam if fold_of[i] != k}
        train_file = _write_keep(
            scratch / "train.txt", [(g, i) for g, i in fam if i in train]
        )
        test_file = _write_keep(scratch / "test.txt", test)
        closest.run_pca(bed, scratch / "pca", keep=train_file)
        coords = closest.project(bed, scratch / "pca", scratch / "all")
        cents = _cents(coords, group_of, train)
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
                _outcome(
                    g, k, coords[iid], [r[iid] for r in reps], cents, nameable, sites
                )
            )
    return summarise(outcomes, small, sites=sites, nameable=nameable)


def _outcome(
    group: str,
    fold: int,
    x: Sequence[float],
    replicates: Sequence[Sequence[float]],
    cents: Mapping[str, Centroid],
    nameable: set[str],
    sites: int,
) -> Outcome:
    found = closest.measure(x, replicates, cents, sites)
    order = sorted(found.distances.values())
    first = min(found.distances, key=found.distances.__getitem__)
    own = found.distances[group] / cents[group].spread if group in cents else None
    return Outcome(
        group,
        fold,
        first,
        first in nameable,
        order[1] - order[0],
        found.repeat_spread,
        order[0] / cents[first].spread,
        own,
    )


def _small_groups(
    bed: Path,
    fam: Sequence[tuple[str, str]],
    group_of: Mapping[str, str],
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
            cents = _cents(coords, group_of, train)
            right += closest.ranked(coords[iid], cents)[0][0] == group
        found[group] = (len(members), right, len(members))
    return found


def build_table(ref: Path, lab: Path | None = None) -> AncestryFineTable:
    """`measure` under a scratch folder inside the reference's folder, with the gate of
    `lab`'s second reference where that one is built (it has its manifest)."""
    from genokeeper.ancestry import extended  # it imports this module

    with tempfile.TemporaryDirectory(dir=ref, prefix=".measure-") as tmp:
        table = measure(ref, Path(tmp))
    second = extended.reference_dir(lab) if lab else None
    if second is None or not (second / extended.MANIFEST).is_file():
        return table
    with tempfile.TemporaryDirectory(dir=second, prefix=".measure-") as tmp:
        return replace(table, extended=extended.measure_gate(second, Path(tmp)))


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
            f"held-out individuals of nameable groups whose own centre is the nearest of all:"
            f" {right} of {total} ({len(table.accuracy)} groups, {table.folds} folds,"
            f" {table.n_pc} components, {table.sites} sites)"
        ),
        "clearly-closest claims over every held-out individual, by factor"
        " [claims, wrong]: " + ", ".join(f"{f}: {v}" for f, v in table.clear.items()),
        f"factor kept: {table.clear_factor}; groups never called clear: "
        + (", ".join(table.gated) or "none"),
        (
            f"claims judged by a rule chosen on the other folds: {table.nested[0]},"
            f" wrong {table.nested[1]}"
        ),
        f"outlier distance (own centre, in spreads, 99th percentile): {table.outlier_scaled:.2f}",
    ]
    for kind, v in table.told.items():
        lines.append(
            f"{kind}: {v['people']} held-out individuals told: clearly closest {v['clear']}"
            f" (wrong {v['clear_wrong']}), nearest groups listed {v['listed']},"
            f" a group too small to name is nearest {v['unnamed']},"
            f" no group close {v['far']}"
        )
    for group, v in table.small.items():
        lines.append(
            f"{group}: {v['right']} of {v['tested']} leave-one-out nearest to it;"
            f" {'named' if v['named'] else 'not named'}"
        )
    if table.extended is None:
        lines.append("second reference: not built")
    else:
        lines += [
            f"second reference, {k}: {v}"
            + (" (the verdict is from the unrounded values)" if k == "batch" else "")
            for k, v in table.extended.items()
        ]
    return "\n".join(lines)


def versions(lab: Path) -> dict[str, str]:
    """What the table is measured under: the reference's manifest (its panel checksums,
    counts and sites), the second reference's manifest (or that it is absent), the plink2
    image, and this module's design and constants with the gate's. `OSError` without the
    main manifest (`tables.open_table` reads that as stale)."""
    from genokeeper.ancestry import extended
    from genokeeper.ancestry.build_fine import MANIFEST, reference_dir
    from genokeeper.checksum import sha256_file
    from genokeeper.containers import IMAGES

    second = extended.reference_dir(lab) / extended.MANIFEST
    return {
        "panel": sha256_file(reference_dir(lab) / MANIFEST),
        "extended": sha256_file(second) if second.is_file() else "absent",
        "plink2": IMAGES["pgsc_plink2"],
        "design": DESIGN,
        "constants": json.dumps(
            [closest.N_PC, MIN_GROUP, MIN_CENTROID, REPLICATES, closest.KEEP_FRACTION,
             closest.BLOCK, closest.SEED, FOLDS, SEED, list(CLEAR_FACTORS),
             WRONG_CLAIM_MAX, SELECT_MARK, MIN_CLAIMS, GATE_MIN_CLAIMS,
             list(SMALL_GROUPS), SMALL_MISSES, extended.NAMING_SHARE,
             extended.NAMING_WILSON, extended.BATCH_D_MAX, extended.BATCH_INFLATION_MAX]
        ),
    }  # fmt: skip
