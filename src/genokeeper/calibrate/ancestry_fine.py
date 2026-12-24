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
import os
import random
import shutil
import tempfile
from collections import Counter
from collections.abc import Collection, Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from genokeeper.ancestry import closest, fine_admixture, recoverable
from genokeeper.ancestry.closest import MIN_CENTROID, MIN_GROUP, REPLICATES, Centroid
from genokeeper.ancestry.panel_fine import read_fam
from genokeeper.calibrate import tables
from genokeeper.calibrate.tables import Current

NAME = "ancestry_fine"
TABLE = "table.json"
FORMAT = 3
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
DESIGN = "5"
LABEL_THRESHOLD = 0.8  # a label stays when its held-out individuals recover this share (recoverable.py)
SELECT_FOLD = 0  # the fold whose individuals choose the labels
DONOR_FOLD = (
    1  # the fold the mixtures' donors come from: no step that chooses labels reads it
)
# Simulated mixtures (case 3 of the design): the weights per kind, how many of each.
MIXTURES = {"90:10": (0.9, 0.1), "70:30": (0.7, 0.3), "50:50": (0.5, 0.5), "50:30:20": (0.5, 0.3, 0.2)}  # fmt: skip
MIN_CASES = 30  # cases of its own a label needs before its coverage is judged
MAX_PER_KIND = 100  # the cap on mixtures of one kind
CHUNK = 20  # mixtures per fastmixture projection
COVERAGE_MIN = 0.85


@dataclass(frozen=True)
class Outcome:
    """One held-out individual, of any group: its group, its fold, the group whose centre is
    nearest (of every group with a centre, nameable or not), whether that group can be named,
    the gap to the second nearest centre, the repeat spread of the first's distance, the
    first's distance in units of its spread, and the individual's distance to its own centre
    in units of that centre's spread (None for a group with no centre). `first_named` is the
    nearest of the groups that can be named only: the percentages' merged groups are judged
    by it, since a group that cannot be named is not one of them."""

    group: str
    fold: int
    first: str
    first_nameable: bool
    gap: float
    repeat_spread: float
    first_scaled: float
    own_scaled: float | None
    first_named: str = ""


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
    """The measures `ancestry:closest` reads. `accuracy`: per group of 20 or more individuals, of its held-out
    individuals how many have its own centre nearest of all centres ([right, total]). `rule`
    fields: the factor for "clearly closest" (None: never), the outlier distance, the groups
    whose "clearly closest" claims were too often wrong (`gated`: never called clear) and
    each factor's [claims, wrong] over every held-out individual. `nested`: [claims, wrong]
    when each fold is judged by a rule chosen on the other folds only. `told`: what each kind
    of held-out individual is told under the kept rule. `small`: each small group's
    leave-one-out count. `label_cases`: per merged label, the simulated mixtures'
    cases it was a component of, how many of them its shown range held the true share, and
    the distinct donors behind them (`recovery` has its recovery, held-out people included)."""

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
    merged: dict[str, str] = field(default_factory=dict[str, str])
    merged_accuracy: dict[str, list[int]] = field(default_factory=dict[str, list[int]])
    mixtures: dict[str, dict[str, Any]] = field(
        default_factory=dict[str, dict[str, Any]]
    )
    bootstraps: int = 0
    range_coverage: list[int] = field(default_factory=lambda: [0, 0])
    range_ok: bool = False
    recovery: dict[str, list[float]] = field(default_factory=dict[str, list[float]])
    recovery_threshold: float = 0.0
    label_cases: dict[str, dict[str, int]] = field(
        default_factory=dict[str, dict[str, int]]
    )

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
    merged: Mapping[str, str] | None = None,
    mixtures: Mapping[str, Mapping[str, Any]] | None = None,
    recovery: Mapping[str, Sequence[float]] | None = None,
    label_cases: Mapping[str, Mapping[str, int]] | None = None,
) -> AncestryFineTable:
    """The table from the held-out `outcomes` (every individual of every group), the
    `nameable` groups and each small group's (individuals, nearest to their own group,
    tested) leave-one-out count, the merged labels (`fine_admixture.merge_groups`) and the
    simulated mixtures' per-kind results (`simulate`). The factor is also tried out of fold:
    each fold is judged by the rule `select` makes from the others, and the factor is kept
    only if those claims are wrong for at most `WRONG_CLAIM_MAX`."""
    merged = merged or {g: g for g in nameable}
    mixtures = {k: dict(v) for k, v in (mixtures or {}).items()}
    cases = sum(v["cases"] for v in mixtures.values())
    covered = sum(v["covered"] for v in mixtures.values())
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
        kind = "own group can be named" if o.group in nameable else "other groups"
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
        merged=dict(sorted(merged.items())),
        merged_accuracy={
            k: [r, t]
            for k, (r, t) in sorted(
                fine_admixture.accuracy_by_label(
                    [(o.group, o.first_named) for o in outcomes], merged
                ).items()
            )
        },
        mixtures=mixtures,
        bootstraps=fine_admixture.BOOTSTRAPS,
        range_coverage=[covered, cases],
        range_ok=cases > 0 and covered >= COVERAGE_MIN * cases,
        recovery={k: list(v) for k, v in sorted((recovery or {}).items())},
        recovery_threshold=LABEL_THRESHOLD if recovery else 0.0,
        label_cases={
            label: {"cases": 0, "covered": 0, "donors": 0}
            | dict((label_cases or {}).get(label, {}))
            for label in sorted(recovery or {})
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
) -> dict[str, Centroid]:
    """The centres of every group with `MIN_CENTROID` training individuals, as a run has."""
    own = {i: x for i, x in coords.items() if i in train}
    return closest.centroids(own, group_of, minimum=MIN_CENTROID)


def step_one_pairs(
    outcomes: Sequence[Outcome], nameable: set[str]
) -> list[tuple[str, str]]:
    """What the first merge reads: (own group, group ranked first) of every held-out
    individual of a nameable group, except those of `DONOR_FOLD`, so the donors of the
    simulated mixtures had no part in choosing the labels they are donors of."""
    return [
        (o.group, o.first_named)
        for o in outcomes
        if o.group in nameable and o.fold != DONOR_FOLD
    ]


def measure(ref: Path, work: Path, keep_files: bool = False) -> AncestryFineTable:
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
    order = [iid for _, iid in fam]
    random.Random(SEED).shuffle(order)
    fold_of = {iid: k % FOLDS for k, iid in enumerate(order)}
    subsets = closest.block_subsets(ref / "pruned.bim")
    sites = sum(1 for _ in (ref / "pruned.bim").open())
    outcomes: list[Outcome] = []
    for k in range(FOLDS):
        scratch = work / f"fold{k}"
        scratch.mkdir(parents=True, exist_ok=True)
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
    sizes = closest.read_centroids(ref)
    merged = fine_admixture.merge_groups(
        step_one_pairs(outcomes, nameable),
        {g: c.center for g, c in sizes.items()},
        {g: c.n for g, c in sizes.items()},
    )
    merged, recovery = select_labels(ref, merged, fam, fold_of, work, keep_files)
    if len(set(merged.values())) < 2:
        merged, recovery = {}, {}
    mixtures, label_cases = (
        simulate(ref, merged, fam, fold_of, work, keep_files, workers())
        if merged
        else ({}, {})
    )
    return summarise(
        outcomes,
        small,
        sites=sites,
        nameable=nameable,
        merged=merged,
        mixtures=mixtures,
        recovery=recovery,
        label_cases=label_cases,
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


def holds(r: Mapping[str, float], weight: float) -> bool:
    """Whether a shown range holds the true share: the share is shown (at least `FLOOR`)
    and the range contains the weight."""
    return (
        r["share"] >= fine_admixture.FLOOR
        and r["low"] - 1e-9 <= weight <= r["high"] + 1e-9
    )


def _judge(
    found: Mapping[str, Mapping[str, float]], truth: Mapping[str, float]
) -> dict[str, float]:
    """One mixture's result: donor shares inside their shown range, how many were shown
    wider than `MAX_WIDTH`, the mean absolute error of their point estimates and the
    groups shown that are no donor."""
    covered = wide = 0
    error = 0.0
    for label, weight in truth.items():
        r = found[label]
        error += abs(r["share"] - weight)
        covered += holds(r, weight)
        wide += r["high"] - r["low"] > fine_admixture.MAX_WIDTH + 1e-9
    false = sum(
        v["share"] >= fine_admixture.FLOOR for k, v in found.items() if k not in truth
    )
    return {"covered": covered, "wide": wide, "error": error, "false": false}


def select_labels(
    ref: Path,
    merged: Mapping[str, str],
    fam: Sequence[tuple[str, str]],
    fold_of: Mapping[str, int],
    work: Path,
    keep_files: bool = False,
) -> tuple[dict[str, str], dict[str, list[float]]]:
    """The labels a percentage may be shown for (`recoverable`): a P file built without
    `SELECT_FOLD` on `merged`, that fold's individuals projected on it once, and labels merged
    until each recovers `LABEL_THRESHOLD` of its own share. group -> new label, and per new
    label [recovery, share of individuals above half, individuals]; measured on the fold that
    chose the labels, so optimistic: the mixtures use another fold."""
    keep = _write_keep(
        work / "sim-keep.txt", [(g, i) for g, i in fam if fold_of[i] != SELECT_FOLD]
    )
    train = work / "sim-train"
    p_dir = work / "sim-p"
    if not (keep_files and fine_admixture.p_ready(p_dir)):
        closest.subset_bed(ref / "pruned.bed", keep, train / "pruned")
        fine_admixture.build_p(train, merged, p_dir, keep_q=keep_files)
    people = recoverable.held_out(ref, p_dir, keep, work / "sim-held", reuse=keep_files)
    labels: dict[str, str] = {}
    recovery: dict[str, list[float]] = {}
    sizes = Counter(g for g, _ in fam)
    for part in recoverable.merge_path(people, LABEL_THRESHOLD, sizes, MIN_GROUP):
        groups = sorted(g for m in part.members for g in m.split(recoverable.SEPARATOR))
        label = recoverable.SEPARATOR.join(groups)
        labels |= dict.fromkeys(groups, label)
        recovery[label] = [round(part.recovery, 4), round(part.above_half, 4), part.n]
    return labels, recovery


def draw_plan(labels: Sequence[str], rng: random.Random) -> list[tuple[str, list[str]]]:
    """The mixtures to simulate, as (kind, component labels): kinds take turns, and each mixture
    takes the labels with the fewest cases so far (ties by the seeded `rng`), until every label
    has `MIN_CASES` cases or each kind has `MAX_PER_KIND` mixtures. A kind with more components
    than there are labels is left out."""
    cases = dict.fromkeys(sorted(labels), 0)
    kinds = {k: w for k, w in MIXTURES.items() if len(cases) >= len(w)}
    plan: list[tuple[str, list[str]]] = []
    for _ in range(MAX_PER_KIND):
        for kind, weights in kinds.items():
            if cases and min(cases.values()) >= MIN_CASES:
                return plan
            order = sorted(cases, key=lambda lab: (cases[lab], rng.random()))
            chosen = order[: len(weights)]
            for lab in chosen:
                cases[lab] += 1
            plan.append((kind, chosen))
    return plan


def simulate(
    ref: Path,
    merged: Mapping[str, str],
    fam: Sequence[tuple[str, str]],
    fold_of: Mapping[str, int],
    work: Path,
    keep_files: bool = False,
    workers: int = 1,
    candidates: Collection[str] | None = None,
) -> tuple[dict[str, dict[str, Any]], dict[str, dict[str, int]]]:
    """Case 3 of the design (`keep_files`: leave each chunk's inputs and outputs in `work`): mixtures of held-out individuals of different merged groups at known
    weights (`MIXTURES`, drawn by `draw_plan` from `candidates`, default every label with donors), projected with their `BOOTSTRAPS` copies on a
    P file built without those individuals. Per kind: mixtures, donor-label cases, the cases
    whose true share lies inside the shown range, those shown wider than the width limit,
    the mean absolute error of the point estimates and the groups shown that are no donor."""
    rows = {iid: i for i, (_, iid) in enumerate(fam)}
    donors = [(g, iid) for g, iid in fam if fold_of[iid] == DONOR_FOLD and g in merged]
    train = work / "mix-train"
    keep = _write_keep(
        work / "mix-keep.txt", [(g, i) for g, i in fam if fold_of[i] != DONOR_FOLD]
    )
    closest.subset_bed(ref / "pruned.bed", keep, train / "pruned")
    p_dir = work / "mix-p"
    if not (keep_files and fine_admixture.p_ready(p_dir)):
        fine_admixture.build_p(train, merged, p_dir, keep_q=keep_files)
    dosages = fine_admixture.read_dosages(
        ref / "pruned.bed", len(fam), [rows[i] for _, i in donors]
    )
    by_label: dict[str, list[tuple[str, fine_admixture.Dosages]]] = {}
    for g, iid in donors:
        by_label.setdefault(merged[g], []).append((iid, dosages[rows[iid]]))
    definitions: dict[str, dict[str, Any]] = {}
    rng = random.Random(SEED)
    bim = ref / "pruned.bim"
    # Every mixture is drawn first, in this order, so the rng does not depend on how the
    # projections below are scheduled.
    jobs: list[tuple[str, int, list[tuple[str, dict[str, float]]]]] = []
    plan = draw_plan(sorted(set(by_label) & set(candidates or by_label)), rng)
    made: dict[str, list[tuple[str, dict[str, float], fine_admixture.Dosages]]] = {}
    donors_of: dict[str, set[str]] = {}
    for kind, labels in plan:
        weights = MIXTURES[kind]
        parts = [rng.choice(by_label[label]) for label in labels]
        name = f"{kind}.{len(made.setdefault(kind, []))}"
        truth = dict(zip(labels, weights))
        for label, (iid, _) in zip(labels, parts):
            donors_of.setdefault(label, set()).add(iid)
        definitions[name] = {"weights": truth, "donors": [iid for iid, _ in parts]}
        made[kind].append((name, truth, _mix([d for _, d in parts], weights, rng)))
    for kind, mixes in made.items():
        for c in range(0, len(mixes), CHUNK):
            chunk = mixes[c : c + CHUNK]
            samples: dict[str, Sequence[int | None]] = {}
            for name, _, genome in chunk:
                samples |= fine_admixture.bootstrap_samples(name, genome, bim)
            fine_admixture.write_bed(work / f"mix-{kind}-{c}" / "s.bed", bim, samples)
            jobs.append((kind, c, [(n, t) for n, t, _ in chunk]))

    # Each projection is one container on one thread with the same seed and P file, so the
    # numbers do not depend on how many run at once.
    def run(job: tuple[str, int, list[tuple[str, dict[str, float]]]]):
        folder = work / f"mix-{job[0]}-{job[1]}"
        return fine_admixture.project(
            folder / "s.bed", p_dir, folder / "out", reuse=keep_files
        )

    with ThreadPoolExecutor(max_workers=workers) as pool:
        projected = list(pool.map(run, jobs))
    found: dict[str, dict[str, Any]] = {}
    per_label: dict[str, dict[str, int]] = {
        label: {"cases": 0, "covered": 0} for label in donors_of
    }
    step = 1 + fine_admixture.BOOTSTRAPS
    for kind, mixes in made.items():
        weights = MIXTURES[kind]
        total: Counter[str] = Counter()
        for (k, c, chunk), shares in zip(jobs, projected):
            if k != kind:
                continue
            # Rows come back in the order written: each mixture's own, then its copies.
            for n, (_, truth) in enumerate(chunk):
                got = fine_admixture.ranges(shares[n * step : (n + 1) * step])
                total.update(_judge(got, truth))
                for label, weight in truth.items():
                    per_label[label]["cases"] += 1
                    per_label[label]["covered"] += holds(got[label], weight)
            if not keep_files:
                shutil.rmtree(work / f"mix-{k}-{c}")
        cases = len(mixes) * len(weights)
        found[kind] = {
            "mixtures": len(mixes),
            "cases": cases,
            "covered": int(total["covered"]),
            "wide": int(total["wide"]),
            "mean_error": round(total["error"] / cases, 4),
            "false_groups": int(total["false"]),
        }
    (work / "mixtures.json").write_text(
        json.dumps(definitions, indent=1, sort_keys=True)
    )
    for label, donors in donors_of.items():
        per_label[label]["donors"] = len(donors)
    return found, dict(sorted(per_label.items()))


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
        min(
            (g for g in found.distances if g in nameable),
            key=found.distances.__getitem__,
            default="",
        ),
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
            scratch.mkdir(parents=True, exist_ok=True)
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


KEEP_ENV = "GENOKEEPER_ANCESTRY_FINE_WORK"
WORKERS_ENV = "GENOKEEPER_ANCESTRY_FINE_WORKERS"
MAX_WORKERS = 8


def workers() -> int:
    """How many projections of the simulation run at once: `WORKERS_ENV`, else the machine's
    thread count up to `MAX_WORKERS` (the result does not depend on it)."""
    default = min(MAX_WORKERS, os.cpu_count() or 1)
    return max(1, int(os.environ.get(WORKERS_ENV, default)))


def build_table(ref: Path) -> AncestryFineTable:
    """`measure` under a scratch folder inside the reference's folder. With `KEEP_ENV` set
    to a folder that does not exist yet, the scratch files stay there instead (each fold's
    PCA and projections, the mixtures' definitions and inputs, the builds' P and Q files),
    so a reviewer can recompute the table from them."""
    kept = os.environ.get(KEEP_ENV)
    if kept:
        table = measure(ref, Path(kept), keep_files=True)
    else:
        with tempfile.TemporaryDirectory(dir=ref, prefix=".measure-") as tmp:
            table = measure(ref, Path(tmp))
    if table.merged:
        fine_admixture.build_p(
            ref, table.merged, ref / fine_admixture.P_DIR, keep_q=bool(kept)
        )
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
            f"held-out individuals of the groups with 20 or more individuals whose own centre is the nearest of all:"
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
    merged = {
        k: [g for g, m in table.merged.items() if m == k]
        for k in set(table.merged.values())
    }
    joined = sorted(k for k, v in merged.items() if len(v) > 1)
    lines.append(
        f"merged groups: {len(table.merged)} groups into {len(merged)}"
        f" ({len(joined)} of them joined: {'; '.join(joined) or 'none'})"
    )
    for label, (rec, half, n) in table.recovery.items():
        lines.append(
            f"label {label}: recovers {rec} of its own share (share of people above half {half}, {n} held-out)"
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
            [fine_admixture.BOOTSTRAPS, fine_admixture.THREADS, fine_admixture.ACCURACY_MIN, MIN_CASES, MAX_PER_KIND,
             list(MIXTURES.values()), COVERAGE_MIN, closest.N_PC, MIN_GROUP, MIN_CENTROID, REPLICATES, closest.KEEP_FRACTION,
             closest.BLOCK, closest.SEED, FOLDS, SEED, list(CLEAR_FACTORS),
             WRONG_CLAIM_MAX, SELECT_MARK, MIN_CLAIMS, GATE_MIN_CLAIMS,
             list(SMALL_GROUPS), SMALL_MISSES]
        ),
    }  # fmt: skip
