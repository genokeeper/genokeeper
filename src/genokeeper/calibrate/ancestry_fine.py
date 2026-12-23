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
import shutil
import tempfile
from collections import Counter
from collections.abc import Mapping, Sequence
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from genokeeper.ancestry import closest, fine_admixture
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
WRONG_CLAIM_MAX = 0.05
MIN_CLAIMS = 30
SMALL_GROUPS = ("Jew_Ashkenazi.HO",)
# Of the small group's individuals, how many may miss and the group still be named.
SMALL_MISSES = 1
DESIGN = "2"
# Simulated mixtures (spec 7, case 3): the weights per kind, how many of each.
MIXTURES = {"90:10": (0.9, 0.1), "70:30": (0.7, 0.3), "50:50": (0.5, 0.5), "50:30:20": (0.5, 0.3, 0.2)}  # fmt: skip
PER_KIND = 25
CHUNK = 20  # mixtures per fastmixture projection
COVERAGE_MIN = 0.85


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
    merged: dict[str, str] = field(default_factory=dict[str, str])
    merged_accuracy: dict[str, list[int]] = field(default_factory=dict[str, list[int]])
    mixtures: dict[str, dict[str, Any]] = field(
        default_factory=dict[str, dict[str, Any]]
    )
    bootstraps: int = 0
    range_coverage: list[int] = field(default_factory=lambda: [0, 0])
    range_ok: bool = False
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
    merged: Mapping[str, str] | None = None,
    mixtures: Mapping[str, Mapping[str, Any]] | None = None,
) -> AncestryFineTable:
    """The table from the held-out `outcomes`, each small group's (individuals, nearest to
    their own group, tested) leave-one-out count, the merged labels (`fine_admixture.
    merge_groups`) and the simulated mixtures' per-kind results (`simulate`)."""
    merged = merged or {g: g for g in {o.group for o in outcomes}}
    mixtures = {k: dict(v) for k, v in (mixtures or {}).items()}
    cases = sum(v["cases"] for v in mixtures.values())
    covered = sum(v["covered"] for v in mixtures.values())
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
        merged=dict(sorted(merged.items())),
        merged_accuracy={
            k: [r, t]
            for k, (r, t) in sorted(
                fine_admixture.accuracy_by_label(
                    [(o.group, o.first) for o in outcomes], merged
                ).items()
            )
        },
        mixtures=mixtures,
        bootstraps=fine_admixture.BOOTSTRAPS,
        range_coverage=[covered, cases],
        range_ok=cases > 0 and covered >= COVERAGE_MIN * cases,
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
    sizes = closest.read_centroids(ref)
    merged = fine_admixture.merge_groups(
        [(o.group, o.first) for o in outcomes],
        {g: c.center for g, c in sizes.items()},
        {g: c.n for g, c in sizes.items()},
    )
    return summarise(
        outcomes,
        _small_groups(bed, fam, group_of, big, work),
        sites=sites,
        merged=merged,
        mixtures=simulate(ref, merged, fam, fold_of, work),
    )


def _mix(
    donors: Sequence[Sequence[int | None]], weights: Sequence[float], rng: random.Random
) -> fine_admixture.Dosages:
    """One genome drawn from `donors`: at each site each of its two alleles comes from a
    donor chosen by `weights`, and is that donor's ALT with probability dosage / 2; a site
    where a chosen donor is missing is missing."""
    picks = range(len(donors))
    out: fine_admixture.Dosages = []
    for site in zip(*donors, strict=True):
        copies: int | None = 0
        for j in rng.choices(picks, weights, k=2):
            if site[j] is None:
                copies = None
                break
            copies += rng.random() < site[j] / 2
        out.append(copies)
    return out


def _judge(
    found: Mapping[str, Mapping[str, float]], truth: Mapping[str, float]
) -> dict[str, float]:
    """One mixture's result: donor shares inside their shown range, how many were shown
    wider than `MAX_WIDTH`, the mean absolute error of their point estimates and the
    groups shown that are no donor."""
    floor = fine_admixture.FLOOR
    covered = wide = 0
    error = 0.0
    for label, weight in truth.items():
        r = found[label]
        error += abs(r["share"] - weight)
        if r["share"] >= floor and r["low"] - 1e-9 <= weight <= r["high"] + 1e-9:
            covered += 1
        wide += r["high"] - r["low"] > fine_admixture.MAX_WIDTH + 1e-9
    false = sum(v["share"] >= floor for k, v in found.items() if k not in truth)
    return {"covered": covered, "wide": wide, "error": error, "false": false}


def simulate(
    ref: Path,
    merged: Mapping[str, str],
    fam: Sequence[tuple[str, str]],
    fold_of: Mapping[str, int],
    work: Path,
) -> dict[str, dict[str, Any]]:
    """Spec 7, case 3: mixtures of held-out individuals of different merged groups at known
    weights (`MIXTURES`, `PER_KIND` of each), projected with their `BOOTSTRAPS` copies on a
    P file built without those individuals. Per kind: mixtures, donor-label cases, the cases
    whose true share lies inside the shown range, those shown wider than the width limit,
    the mean absolute error of the point estimates and the groups shown that are no donor."""
    rows = {iid: i for i, (_, iid) in enumerate(fam)}
    donors = [(g, iid) for g, iid in fam if fold_of[iid] == 0 and g in merged]
    train = work / "sim-train"
    keep = _write_keep(
        work / "sim-keep.txt", [(g, i) for g, i in fam if fold_of[i] != 0]
    )
    closest.subset_bed(ref / "pruned.bed", keep, train / "pruned")
    p_dir = work / "sim-p"
    fine_admixture.build_p(train, merged, p_dir)
    dosages = fine_admixture.read_dosages(
        ref / "pruned.bed", len(fam), [rows[i] for _, i in donors]
    )
    by_label: dict[str, list[fine_admixture.Dosages]] = {}
    for g, iid in donors:
        by_label.setdefault(merged[g], []).append(dosages[rows[iid]])
    rng = random.Random(SEED)
    bim = ref / "pruned.bim"
    found: dict[str, dict[str, Any]] = {}
    for kind, weights in MIXTURES.items():
        mixes = []
        for m in range(PER_KIND):
            labels = rng.sample(sorted(by_label), len(weights))
            parts = [rng.choice(by_label[label]) for label in labels]
            mixes.append(
                (f"{kind}.{m}", dict(zip(labels, weights)), _mix(parts, weights, rng))
            )
        total: Counter[str] = Counter()
        for c in range(0, len(mixes), CHUNK):
            chunk = mixes[c : c + CHUNK]
            samples: dict[str, fine_admixture.Dosages] = {}
            for name, _, genome in chunk:
                samples |= fine_admixture.bootstrap_samples(name, genome, bim)
            bed = fine_admixture.write_bed(
                work / f"mix-{kind}-{c}" / "s.bed", bim, samples
            )
            shares = fine_admixture.project(
                bed, p_dir, work / f"mix-{kind}-{c}" / "out"
            )
            # Rows come back in the order written: each mixture's own, then its copies.
            step = 1 + fine_admixture.BOOTSTRAPS
            for k, (_, truth, _) in enumerate(chunk):
                got = fine_admixture.ranges(shares[k * step : (k + 1) * step])
                total.update(_judge(got, truth))
            shutil.rmtree(work / f"mix-{kind}-{c}")
        cases = PER_KIND * len(weights)
        found[kind] = {
            "mixtures": PER_KIND,
            "cases": cases,
            "covered": int(total["covered"]),
            "wide": int(total["wide"]),
            "mean_error": round(total["error"] / cases, 4),
            "false_groups": int(total["false"]),
        }
    return found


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
        table = measure(ref, Path(tmp))
    fine_admixture.build_p(ref, table.merged, ref / fine_admixture.P_DIR)
    return table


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
    merged = {
        k: [g for g, m in table.merged.items() if m == k]
        for k in set(table.merged.values())
    }
    joined = sorted(k for k, v in merged.items() if len(v) > 1)
    lines.append(
        f"merged groups: {len(table.merged)} groups into {len(merged)}"
        f" ({len(joined)} of them joined: {'; '.join(joined) or 'none'})"
    )
    for kind, v in table.mixtures.items():
        lines.append(
            f"mixture {kind}: {v['covered']} of {v['cases']} true shares inside their range,"
            f" {v['wide']} ranges wider than the limit, mean error {v['mean_error']},"
            f" {v['false_groups']} groups shown that were not donors"
        )
    got, of = table.range_coverage
    lines.append(
        f"ranges held the true share in {got} of {of} cases:"
        f" {'enough' if table.range_ok else 'not enough'}"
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
            [fine_admixture.BOOTSTRAPS, fine_admixture.THREADS, fine_admixture.ACCURACY_MIN, PER_KIND,
             list(MIXTURES.values()), COVERAGE_MIN, closest.N_PC, MIN_GROUP, MIN_CENTROID, REPLICATES, closest.KEEP_FRACTION,
             closest.BLOCK, closest.SEED, FOLDS, SEED, list(CLEAR_FACTORS),
             WRONG_CLAIM_MAX, MIN_CLAIMS, list(SMALL_GROUPS), SMALL_MISSES]
        ),
    }  # fmt: skip
