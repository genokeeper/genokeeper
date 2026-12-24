"""The extended model (PR 4): the fine reference plus the reference part of GSE23636's Ashkenazi
cohort, at the sites the two share, judged under the rule fixed in `gse23636`'s docstring and by the design's checks (section 7 and
7.1 of the spec, `2026-12-22-fine-ancestry-design.md`).

`build_reference` writes `out/pruned.{bed,bim,fam}`: the lab's reference people (its sites are
the shared ones) and the cohort's reference part, all labelled `GROUP`, and the PCA and centres
(`closest.write_reference`). `measure` runs the whole `ancestry_fine` table on it (folds,
labels chosen by recovery, mixtures), then projects the held-out test part once: on the PCA
(what the production rule tells each person) and on the final P file (the share of each label).
Everything it prints is a count; the ids of `split.json` stay in the work folder.

The Ashkenazi label is named by the design's check (a), not by its leave-one-out count: at
least `NAMING_SHARE` of the held-out people have it as their nearest group, the Wilson 95%
interval's lower end is at least `NAMING_WILSON`, and the chip batch check (7.1 item 5) passes.
The leave-one-out count (the full-panel model's check (b), written for 7 people) is only
reported. `report` repeats the cheap stages from a finished `table.json`.
"""

import argparse
import csv
import json
import math
import os
import random
import statistics
import sys
from collections import Counter
from collections.abc import Mapping, Sequence
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from genokeeper.ancestry import (
    build_fine,
    closest,
    fine_admixture,
    panel_fine,
    recoverable,
    trio,
)
from genokeeper.ancestry.gse23636 import COHORT, read_missing
from genokeeper.calibrate import ancestry_fine as af
from genokeeper.config import load_paths

GROUP = "Jew_Ashkenazi.HO"
# The design's numbers (spec section 7, check (a); 7.1 items 5 and 6); none is chosen here.
NAMING_SHARE = 0.90
NAMING_WILSON = 0.85
WILSON_Z = 1.96
BATCH_COMPONENTS = 10
BATCH_D_MAX = 1.2
BATCH_INFLATION_MAX = 1.3
ROW_LARGEST = 0.90
ROW_MEDIAN = 0.70
ROW_MIN_PEOPLE = 15
CHI2_MEDIAN = (
    0.4549364231195724  # the median of a chi-square variable of one degree of freedom
)
# Parameters of the label's row tests (spec 7.1 item 6 iii and iv) and of the stability seeds
# (item 3), fixed on 2026-12-23 before the extended run's outcomes were read; none is tuned later.
#
# (iii) The neighbouring labels, by the spec's words "Southern European, Levantine and Middle
# Eastern groups with at least 20 panel individuals": a label of the reference with at least
# `NEIGHBOUR_MIN` individuals whose most common `Country` in the panel's .janno is one of
# `NEIGHBOUR_COUNTRIES`: the United Nations geoscheme's (M49) Southern Europe and Western Asia
# (the latter holds the Levant and the Arabian peninsula), and Iran and Egypt, which M49 leaves
# out (Southern Asia, Northern Africa) and an ordinary definition of the Middle East holds.
# France (Basque, modal country) and Algeria (Mozabite) stay out. On the lab's reference it
# gives 14 labels, 567 individuals: BedouinA 25, Druze 39, Georgian 23, Greek 20, Iran_Zoroastrian
# 24, Iranian 38, Italian_North 39, Italian_South 21, Palestinian 34, Sardinian 25, Spanish 172,
# Turkish 50, Yemeni_Highlands 29, Yemeni_Northwest
# 28 (all `.HO`; the one label with Egypt as modal country, Egyptian, has 18 and is under the
# minimum); the report prints the labels and counts it resolves. The test: of the
# neighbouring labels' individuals of the mixtures' donor fold (never in the P file they are
# projected on), at least `NEIGHBOUR_SPECIFIC` have under `NEIGHBOUR_SHARE_MAX` of their share
# on the Ashkenazi label.
NEIGHBOUR_MIN = 20
NEIGHBOUR_SHARE_MAX = 0.10
NEIGHBOUR_SPECIFIC = 0.90
NEIGHBOUR_COUNTRIES = frozenset(
    {
        # Southern Europe
        "Albania", "Andorra", "Bosnia and Herzegovina", "Croatia", "Greece", "Italy",
        "Malta", "Montenegro", "North Macedonia", "Portugal", "San Marino", "Serbia",
        "Slovenia", "Spain", "Holy See",
        # Western Asia
        "Armenia", "Azerbaijan", "Bahrain", "Cyprus", "Georgia", "Iraq", "Israel",
        "Jordan", "Kuwait", "Lebanon", "Oman", "Palestine", "Qatar", "Saudi Arabia",
        "Syria", "Turkey", "United Arab Emirates", "Yemen",
        # Middle East by the ordinary definition, outside the two M49 regions
        "Iran", "Egypt",
    }
)  # fmt: skip
# (iv) Mixtures of a held-out person of the label with a neighbouring individual, as the
# table's mixtures are drawn (`ancestry_fine.simulate`): the ratios of its first three kinds,
# the label's person taking the first weight; `MIX_PER_RATIO` of each, from `random.Random(
# ancestry_fine.SEED)` with, per mixture, the neighbouring merged label drawn first (from the
# sorted ones, never the label's own merged label), then its individual, then the label's
# person (from the sorted test part), then the genome (`ancestry_fine._mix`); the donors of
# the neighbouring side come from the donor fold; projected with the bootstrap copies on the
# P file built without that fold (`mix-p`); judged on the label's own share only: its mean
# absolute error over the mixtures of all three ratios at most `MIX_ERROR_MAX`, and its range
# holding the true share (as `_judge`) in at least `ancestry_fine.COVERAGE_MIN` of them.
MIX_RATIOS = ("90:10", "70:30", "50:50")
MIX_PER_RATIO = 25
MIX_ERROR_MAX = 0.08
# Item 3: the five further splits of the cleaned cohort, `gse23636.split` seeds, each judged
# by every test of the main split; a test that passes on the main seed and fails on two or
# more of these five is unstable and counts as failed.
FURTHER_SEEDS = tuple(20261223 + k for k in range(1, 6))
# Reported, never gated (7.1 item 5's third figure and the section 7 condition on the model).
CALL_RATE_MIN = 0.98
ACCURACY_GAP_POINTS = 3.0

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


def wilson_low(k: int, n: int) -> float:
    """The lower end of the Wilson 95% interval of `k` out of `n`."""
    if n == 0:
        return 0.0
    p, z2 = k / n, WILSON_Z**2
    centre = (p + z2 / (2 * n)) / (1 + z2 / n)
    half = WILSON_Z * math.sqrt(p * (1 - p) / n + z2 / (4 * n * n)) / (1 + z2 / n)
    return centre - half


def naming_gate(near: int, n: int, batch_ok: bool) -> dict[str, Any]:
    """The design's check (a): of `n` held-out people `near` have the label as their nearest
    group; named only if that is at least `NAMING_SHARE`, the Wilson lower end at least
    `NAMING_WILSON`, and the batch check passed."""
    share, low = (near / n if n else 0.0), wilson_low(near, n)
    return {
        "people": n,
        "nearest group is the Ashkenazi group": near,
        "share": round(share, 4),
        "Wilson 95% lower end": round(low, 4),
        "share at least 0.90": share >= NAMING_SHARE,
        "lower end at least 0.85": low >= NAMING_WILSON,
        "batch check passed": batch_ok,
        "named": batch_ok and share >= NAMING_SHARE and low >= NAMING_WILSON,
    }


def batch_distances(
    panel: Sequence[Sequence[float]], held: Sequence[Sequence[float]]
) -> list[float]:
    """Per component of the first `BATCH_COMPONENTS`: the distance between the panel people's
    mean and the held-out people's mean, in held-out standard deviations (7.1 item 5)."""
    return [
        abs(
            statistics.fmean(p[k] for p in panel) - statistics.fmean(h[k] for h in held)
        )
        / statistics.stdev(h[k] for h in held)
        for k in range(BATCH_COMPONENTS)
    ]


def inflation(
    panel: Sequence[Sequence[int | None]], part: Sequence[Sequence[int | None]]
) -> float:
    """The genomic-control inflation of the allele-frequency difference between two groups of
    people: the median over sites of (p1 - p2)^2 / (p (1 - p) (1/2n1 + 1/2n2)), over the
    median of a chi-square of one degree of freedom."""
    stats: list[float] = []
    for v in range(len(panel[0])):
        a = [x for d in panel if (x := d[v]) is not None]
        b = [x for d in part if (x := d[v]) is not None]
        if not a or not b:
            continue
        p = (sum(a) + sum(b)) / (2 * (len(a) + len(b)))
        if p <= 0 or p >= 1:
            continue
        diff = sum(a) / (2 * len(a)) - sum(b) / (2 * len(b))
        stats.append(diff**2 / (p * (1 - p) * (1 / (2 * len(a)) + 1 / (2 * len(b)))))
    return statistics.median(stats) / CHI2_MEDIAN


def _batch(out: Path, work: Path, parts: dict[str, list[str]]) -> dict[str, Any]:
    """7.1 item 5, from coordinates and allele frequencies only: the panel's own people of the
    label against the held-out people, on the extended PCA, and against the reference part."""
    fam = panel_fine.read_fam(out / "pruned.fam")
    in_part = set(parts["reference"])
    panel_rows = [k for k, (g, i) in enumerate(fam) if g == GROUP and i not in in_part]
    part_rows = [k for k, (_, i) in enumerate(fam) if i in in_part]
    coords = closest.project(
        out / "pruned.bed", out / closest.PCA_DIR, work / "ref-pca"
    )
    held = closest.read_scores(work / "test-pca" / "score.sscore")
    d = batch_distances([coords[fam[k][1]] for k in panel_rows], list(held.values()))
    dosages = fine_admixture.read_dosages(
        out / "pruned.bed", len(fam), [*panel_rows, *part_rows]
    )
    lam = inflation([dosages[k] for k in panel_rows], [dosages[k] for k in part_rows])
    ok = all(x <= BATCH_D_MAX for x in d) and lam < BATCH_INFLATION_MAX
    return {
        "panel people of the label": len(panel_rows),
        "reference part people": len(part_rows),
        "distance per component (first 10)": [round(x, 3) for x in d],
        "largest distance": round(max(d), 3),
        "all at most 1.2": all(x <= BATCH_D_MAX for x in d),
        "inflation": round(lam, 3),
        "inflation under 1.3": lam < BATCH_INFLATION_MAX,
        "passed": ok,
    }


def _nameable(table: af.AncestryFineTable) -> set[str]:
    """The groups the held-out people may be told: the table's, and the label, whatever its
    leave-one-out count (that count is not its gate here)."""
    return set(table.accuracy) | {GROUP}


def five_fold(out: Path, kept: Path) -> list[int]:
    """[right, total]: the label's people, each in its own fold's kept projection, nearest to
    their own group's centre of the other folds."""
    fam = panel_fine.read_fam(out / "pruned.fam")
    group_of = {i: g for g, i in fam}
    fold_of = af.assign_folds(fam)
    right = total = 0
    for k in range(af.FOLDS):
        coords = closest.read_scores(kept / f"fold{k}" / "all" / "score.sscore")
        cents = af._cents(  # pyright: ignore[reportPrivateUsage]
            coords, group_of, {i for _, i in fam if fold_of[i] != k}
        )
        for iid in (i for g, i in fam if g == GROUP and fold_of[i] == k):
            total += 1
            right += closest.ranked(coords[iid], cents)[0][0] == GROUP
    return [right, total]


def _verdicts(
    table: af.AncestryFineTable, out: Path, test_bed: Path, work: Path, n: int
) -> dict[str, Any]:
    rule = af.Rule(
        table.clear_factor, table.outlier_scaled, tuple(table.gated), table.clear
    )
    nameable = _nameable(table)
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
    first: Counter[str] = Counter()
    nearest: Counter[str] = Counter()
    scaled: list[float] = []
    gaps: list[float] = []
    for iid, x in coords.items():
        o = af._outcome(  # pyright: ignore[reportPrivateUsage]
            GROUP, -1, x, [r[iid] for r in reps], cents, nameable, sites
        )
        scaled.append(o.first_scaled)
        gaps.append(o.gap)
        told[af.judge(o, rule)] += 1
        first[o.first] += 1
        nearest[o.first_named] += 1
    return {
        "people": n,
        "told": dict(told),
        "nearest group is the Ashkenazi group": first[GROUP],
        "nearest group otherwise": {
            g: c for g, c in sorted(first.items(), key=lambda t: -t[1]) if g != GROUP
        },
        "nearest named group is the Ashkenazi group": nearest[GROUP],
        "first group's distance in its spreads (median, min, max)": _spread(scaled),
        "gap to the second group (median, min, max)": _spread(gaps),
    }


def _spread(values: Sequence[float]) -> list[float]:
    """[median, min, max] of `values`, rounded; empty for none."""
    if not values:
        return []
    return [
        round(statistics.median(values), 3),
        round(min(values), 3),
        round(max(values), 3),
    ]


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
        "its share, median": round(statistics.median(own), 4),
        "its share, people above 0.5": sum(x > 0.5 for x in own),
        "its share, people above 0.8": sum(x > 0.8 for x in own),
        "label with the largest share": dict(top.most_common()),
    }


def neighbours(out: Path, janno: Path) -> dict[str, int]:
    """The neighbouring labels and their individuals (see `NEIGHBOUR_COUNTRIES`); the Ashkenazi
    label is not its own neighbour."""
    with janno.open(newline="") as handle:
        country = {
            r["Poseidon_ID"]: r["Country"]
            for r in csv.DictReader(handle, delimiter="\t")
        }
    by: dict[str, list[str]] = {}
    for g, i in panel_fine.read_fam(out / "pruned.fam"):
        by.setdefault(g, []).append(i)
    found: dict[str, int] = {}
    for g, ids in by.items():
        if g == GROUP or len(ids) < NEIGHBOUR_MIN:
            continue
        top = Counter(country.get(i, "") for i in ids).most_common(1)[0][0]
        if top in NEIGHBOUR_COUNTRIES:
            found[g] = len(ids)
    return dict(sorted(found.items()))


def _donor_people(
    out: Path, near: Mapping[str, int]
) -> tuple[list[tuple[str, str]], list[tuple[str, str]]]:
    """(the reference's fam, the neighbouring labels' people of the donor fold)."""
    fam = panel_fine.read_fam(out / "pruned.fam")
    fold_of = af.assign_folds(fam)
    return fam, [(g, i) for g, i in fam if g in near and fold_of[i] == af.DONOR_FOLD]


def specificity(
    table: af.AncestryFineTable,
    out: Path,
    kept: Path,
    work: Path,
    near: Mapping[str, int],
) -> dict[str, Any]:
    """7.1 item 6 (iii): the neighbouring labels' people of the donor fold, projected on the P
    file built without them (`mix-p`); their share on the Ashkenazi label."""
    mine = table.merged.get(GROUP, "")
    _, people = _donor_people(out, near)
    if not mine or not people:
        return {
            "computed": False,
            "why": "no label for the group or no neighbouring people",
        }
    keep = work / "neigh-keep.txt"
    keep.write_text("".join(f"{g}\t{i}\n" for g, i in people))
    bed = work / "neigh" / "pruned.bed"
    closest.subset_bed(out / "pruned.bed", keep, bed.with_suffix(""))
    order = panel_fine.read_fam(bed.with_suffix(".fam"))
    rows = fine_admixture.project(bed, kept / "mix-p", work / "neigh-q", reuse=True)
    per: dict[str, list[int]] = {}
    for (g, _), row in zip(order, rows, strict=True):
        cell = per.setdefault(g, [0, 0])
        cell[0] += row.get(mine, 0.0) < NEIGHBOUR_SHARE_MAX
        cell[1] += 1
    under, total = sum(c[0] for c in per.values()), sum(c[1] for c in per.values())
    return {
        "computed": True,
        "neighbouring labels and their individuals": dict(near),
        "of the donor fold, under 0.10 on the label [under, people]": [under, total],
        "share": round(under / total, 4),
        "at least 0.90": under / total >= NEIGHBOUR_SPECIFIC,
        "per label [under, people]": per,
        "merged into the Ashkenazi label": [
            g for g in near if table.merged.get(g) == mine
        ],
    }


def draw_mixtures(
    by_label: Mapping[str, Sequence[tuple[str, Sequence[int | None]]]],
    test: Mapping[str, Sequence[int | None]],
    rng: random.Random,
) -> list[tuple[str, str, str, str, fine_admixture.Dosages]]:
    """(ratio, neighbouring label, its individual, the label's person, genome): per ratio
    `MIX_PER_RATIO`, each drawn in the order the parameters' comment gives."""
    drawn = []
    for ratio in MIX_RATIOS:
        weights = af.MIXTURES[ratio]
        for _ in range(MIX_PER_RATIO):
            label = rng.choice(sorted(by_label))
            iid, dosage = rng.choice(by_label[label])
            pid = rng.choice(sorted(test))
            drawn.append(
                (ratio, label, iid, pid, af._mix([test[pid], dosage], weights, rng))
            )  # pyright: ignore[reportPrivateUsage]
    return drawn


def mixtures(
    table: af.AncestryFineTable,
    out: Path,
    kept: Path,
    work: Path,
    near: Mapping[str, int],
    parts: dict[str, list[str]],
) -> dict[str, Any]:
    """7.1 item 6 (iv): `draw_mixtures` projected with their bootstrap copies on `mix-p`,
    judged on the Ashkenazi label's share only."""
    mine = table.merged.get(GROUP, "")
    fam, people = _donor_people(out, near)
    by_label: dict[str, list[tuple[str, fine_admixture.Dosages]]] = {}
    rows = {i: k for k, (_, i) in enumerate(fam)}
    dosages = fine_admixture.read_dosages(
        out / "pruned.bed", len(fam), [rows[i] for _, i in people]
    )
    for g, i in people:
        if table.merged.get(g, "") not in ("", mine):
            by_label.setdefault(table.merged[g], []).append((i, dosages[rows[i]]))
    if not mine or not by_label:
        return {
            "computed": False,
            "why": "no label for the group or no separate neighbour",
        }
    test_bed = work / "test" / "pruned.bed"
    test_fam = panel_fine.read_fam(test_bed.with_suffix(".fam"))
    got = fine_admixture.read_dosages(
        test_bed, len(test_fam), list(range(len(test_fam)))
    )
    test = {i: got[k] for k, (_, i) in enumerate(test_fam)}
    drawn = draw_mixtures(by_label, test, random.Random(af.SEED))
    bim = out / "pruned.bim"
    jobs: list[tuple[str, int, list[tuple[str, float]]]] = []
    for ratio in MIX_RATIOS:
        mine_share = af.MIXTURES[ratio][0]
        mixes = [
            (f"{ratio}.{n}", d[4])
            for n, d in enumerate(x for x in drawn if x[0] == ratio)
        ]
        for c in range(0, len(mixes), af.CHUNK):
            samples: dict[str, Sequence[int | None]] = {}
            for name, genome in mixes[c : c + af.CHUNK]:
                samples |= fine_admixture.bootstrap_samples(name, genome, bim)
            fine_admixture.write_bed(
                work / f"row-mix-{ratio}-{c}" / "s.bed", bim, samples
            )
            jobs.append(
                (ratio, c, [(n, mine_share) for n, _ in mixes[c : c + af.CHUNK]])
            )

    def run(job: tuple[str, int, list[tuple[str, float]]]):
        folder = work / f"row-mix-{job[0]}-{job[1]}"
        return fine_admixture.project(
            folder / "s.bed", kept / "mix-p", folder / "out", reuse=True
        )

    with ThreadPoolExecutor(max_workers=af.workers()) as pool:
        projected = list(pool.map(run, jobs))
    step = 1 + fine_admixture.BOOTSTRAPS
    per: dict[str, Counter[str]] = {r: Counter() for r in MIX_RATIOS}
    for (ratio, _, chunk), shares in zip(jobs, projected, strict=True):
        for n, (_, w) in enumerate(chunk):
            found = fine_admixture.ranges(shares[n * step : (n + 1) * step])
            per[ratio].update(af._judge(found, {mine: w}))  # pyright: ignore[reportPrivateUsage]
    cases = MIX_PER_RATIO * len(MIX_RATIOS)
    covered = sum(c["covered"] for c in per.values())
    error = sum(c["error"] for c in per.values()) / cases
    return {
        "computed": True,
        "per ratio [covered, mean error]": {
            r: [int(c["covered"]), round(c["error"] / MIX_PER_RATIO, 4)]
            for r, c in per.items()
        },
        "covered": [covered, cases],
        "mean absolute error": round(error, 4),
        "coverage at least 0.85": covered >= af.COVERAGE_MIN * cases,
        "error at most 0.08": error <= MIX_ERROR_MAX,
    }


def flag_sites(
    panel: Mapping[str, float], cohort: Mapping[str, float]
) -> dict[str, Any]:
    """The share of the sites with a call rate under `CALL_RATE_MIN` (a missing share above
    its complement) in the panel's people, in the cohort, or in either."""
    limit = 1 - CALL_RATE_MIN
    sites = sorted(set(panel) | set(cohort))
    low_panel = {v for v in sites if panel.get(v, 0.0) > limit}
    low_cohort = {v for v in sites if cohort.get(v, 0.0) > limit}
    either = low_panel | low_cohort
    return {
        "shared sites": len(sites),
        "call rate under 0.98 in the panel's people": len(low_panel),
        "in the cohort": len(low_cohort),
        "in either": len(either),
        "fraction in either": round(len(either) / len(sites), 4) if sites else 0.0,
    }


def chip_failure(out: Path, work: Path, parts: dict[str, list[str]]) -> dict[str, Any]:
    """`flag_sites` from plink2's per-site missingness of the panel's people (the reference
    without the cohort's reference part) and of the whole cohort, at the reference's sites."""
    in_part = set(parts["reference"])
    keep = work / "chip-keep.txt"
    keep.write_text(
        "".join(
            f"{g}\t{i}\n"
            for g, i in panel_fine.read_fam(out / "pruned.fam")
            if i not in in_part
        )
    )
    folder = work / "chip"
    folder.mkdir(parents=True, exist_ok=True)
    closest._plink2(  # pyright: ignore[reportPrivateUsage]
        ["--bfile", "/bed/pruned", "--keep", "/keep/chip-keep.txt", "--missing",
         "variant-only", "--out", "/out/panel"],
        [(out, "/bed", True), (keep.parent, "/keep", True), (folder, "/out", False)],
    )  # fmt: skip
    closest._plink2(  # pyright: ignore[reportPrivateUsage]
        [
            "--bfile",
            f"/bed/{COHORT}",
            "--missing",
            "variant-only",
            "--out",
            "/out/cohort",
        ],
        [(work, "/bed", True), (folder, "/out", False)],
    )
    return flag_sites(
        read_missing(folder / "panel.vmiss"), read_missing(folder / "cohort.vmiss")
    )


def accuracy_gap(
    full: af.AncestryFineTable, ext: af.AncestryFineTable
) -> dict[str, Any]:
    """The two models' top-1 accuracy pooled over the groups of 20 or more individuals that
    both tables hold, and whether they are within `ACCURACY_GAP_POINTS` points."""
    groups = sorted(set(full.accuracy) & set(ext.accuracy))
    f = [sum(full.accuracy[g][k] for g in groups) for k in (0, 1)]
    e = [sum(ext.accuracy[g][k] for g in groups) for k in (0, 1)]
    gap = 100 * (e[0] / e[1] - f[0] / f[1]) if f[1] and e[1] else 0.0
    return {
        "groups in both": len(groups),
        "full-panel model [right, total]": f,
        "extended model [right, total]": e,
        "difference, extended minus full, in points": round(gap, 2),
        "within 3 points": abs(gap) <= ACCURACY_GAP_POINTS,
    }


def _row(table: af.AncestryFineTable, shares: dict[str, Any], n: int) -> dict[str, Any]:
    """What the label's own percentage row further needs: the rule of `gse23636`'s docstring
    and 7.1 item 6 (i) and (ii); (iii) and (iv) are `specificity` and `mixtures`."""
    mine = shares.get("the Ashkenazi group's label", "")
    rec = table.recovery.get(mine, [0.0, 0.0, 0.0])
    largest = shares.get("label with the largest share", {}).get(mine, 0)
    median = shares.get("its share, median", 0.0)
    return {
        "recovery of the label, held-out people": [round(rec[0], 4), int(rec[2])],
        "recovers at least 0.8 at 15 or more people": rec[0] >= af.LABEL_THRESHOLD
        and rec[2] >= ROW_MIN_PEOPLE,
        "mixture ranges hold the true share": table.range_coverage,
        "mixture ranges enough": table.range_ok,
        "label is the largest component, of the test part": [largest, n],
        "largest component at least 0.90": n > 0 and largest / n >= ROW_LARGEST,
        "median share at least 0.70": median >= ROW_MEDIAN,
        "row verdict": "",
    }


TESTS: tuple[str, ...] = (
    "naming gate (a)",
    "batch check",
    "recovery at 15 or more people",
    "mixture ranges",
    "largest component",
    "median share",
    "specificity (iii)",
    "mixtures (iv)",
)
SEED_FILE = "verdicts.json"


def split_verdicts(result: Mapping[str, Any]) -> dict[str, bool]:
    """The pass or fail of each test of one split, from `assess`'s result (a test that was not
    computed has failed)."""
    row, spec = result["row"], result.get("row (iii) specificity", {})
    mix = result.get("row (iv) mixtures with neighbours", {})
    return {
        "naming gate (a)": result["naming gate (spec 7, check a)"]["named"] is True,
        "batch check": result["batch check (spec 7.1 item 5)"]["passed"] is True,
        "recovery at 15 or more people": row[
            "recovers at least 0.8 at 15 or more people"
        ]
        is True,
        "mixture ranges": row["mixture ranges enough"] is True,
        "largest component": row["largest component at least 0.90"] is True,
        "median share": row["median share at least 0.70"] is True,
        "specificity (iii)": spec.get("at least 0.90") is True,
        "mixtures (iv)": mix.get("coverage at least 0.85") is True
        and mix.get("error at most 0.08") is True,
    }


def load_seed_verdicts(root: Path) -> dict[int, dict[str, bool]]:
    """The finished further seeds under `root` (`seed-<value>/verdicts.json`)."""
    found: dict[int, dict[str, bool]] = {}
    for seed in FURTHER_SEEDS:
        path = root / f"seed-{seed}" / SEED_FILE
        if path.is_file():
            found[seed] = json.loads(path.read_text())["tests"]
    return found


def stability(
    main: Mapping[str, bool], seeds: Mapping[int, Mapping[str, bool]]
) -> dict[str, Any]:
    """7.1 item 3: a test that passes on the main seed and fails on two or more of the further
    seeds is unstable and counts as failed. Complete only with every further seed in."""
    tests: dict[str, Any] = {}
    for name, ok in main.items():
        failed = sum(not v.get(name, False) for v in seeds.values())
        unstable = ok and failed >= 2
        tests[name] = {
            "main seed": ok,
            "failed on the further seeds": failed,
            "unstable": unstable,
            "counts as passed": ok and not unstable,
        }
    return {
        "further seeds in": f"{len(seeds)} of {len(FURTHER_SEEDS)}",
        "complete": len(seeds) == len(FURTHER_SEEDS),
        "tests": tests,
    }


def _row_verdict(stable: dict[str, Any] | None) -> str:
    if stable is None:
        return "not decided: the stability seeds of 7.1 item 3 have not run"
    if not stable["complete"]:
        return f"not decided: provisional, stability pending ({stable['further seeds in']} further seeds in)"
    failed = [t for t, v in stable["tests"].items() if not v["counts as passed"]]
    return "shown" if not failed else f"not shown: failed {', '.join(failed)}"


def assess(
    work: Path,
    out: Path,
    table: af.AncestryFineTable,
    lab: Path,
    full_table: Path | None = None,
    seeds: Path | None = None,
) -> dict[str, Any]:
    """The table's figures, then the held-out test part projected once and judged."""
    parts = json.loads((work / "split.json").read_text())["parts"]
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
    verdicts = _verdicts(table, out, test_bed, work, len(parts["test"]))
    batch = _batch(out, work, parts)
    shares = _shares(table, out, test_bed, work)
    result: dict[str, Any] = {
        "table": {
            "reference people": len(panel_fine.read_fam(out / "pruned.fam")),
            "ashkenazi group size": sum(
                1 for g, _ in panel_fine.read_fam(out / "pruned.fam") if g == GROUP
            ),
            "factor kept": table.clear_factor,
            "claims out of fold (nested)": table.nested,
            "ranges held": table.range_coverage,
            "labels at the kept threshold": table.recovery,
            "leave-one-out count of the label (individuals, nearest, tested)": table.small.get(
                GROUP
            ),
        },
        "naming gate (spec 7, check a)": naming_gate(
            verdicts["nearest group is the Ashkenazi group"],
            len(parts["test"]),
            bool(batch["passed"]),
        ),
        "batch check (spec 7.1 item 5)": batch,
        "test part": verdicts,
        "shares of the test part": shares,
        "row": _row(table, shares, len(parts["test"])),
        "chip-specific failure (7.1 item 5, reported only)": chip_failure(
            out, work, parts
        ),
        "accuracy against the full-panel model (spec 7)": accuracy_gap(
            af.AncestryFineTable.from_json(full_table.read_text()), table
        )
        if full_table
        else "not computed: no --full-table",
    }
    kept = os.environ.get(af.KEEP_ENV)
    if kept:
        janno = lab / build_fine.FOLDER / "source" / f"{panel_fine.PACKAGE}.janno"
        near = neighbours(out, janno)
        result["row (iii) specificity"] = specificity(
            table, out, Path(kept), work, near
        )
        result["row (iv) mixtures with neighbours"] = mixtures(
            table, out, Path(kept), work, near, parts
        )
        held = recoverable.held_out(
            out,
            Path(kept) / "sim-p",
            Path(kept) / "sim-keep.txt",
            Path(kept) / "sim-held",
        )
        result["recovery before merging"] = recoverable.describe(held)
        result["five-fold count of the label [right, total]"] = five_fold(
            out, Path(kept)
        )
    result["tests"] = split_verdicts(result)
    stable = stability(result["tests"], load_seed_verdicts(seeds)) if seeds else None
    if stable:
        result["stability (7.1 item 3)"] = stable
    result["row"]["row verdict"] = _row_verdict(stable)
    return result


def measure(
    work: Path,
    out: Path,
    lab: Path,
    full_table: Path | None = None,
    seeds: Path | None = None,
) -> dict[str, Any]:
    """The table on the extended reference `out`, then `assess`."""
    table = af.build_table(out)
    (out / "table.json").write_text(table.to_json())
    (out / "report.txt").write_text(af.report(table) + "\n")
    return assess(work, out, table, lab, full_table, seeds)


# --- figures added after the first outcome was read (labelled so in the report; no verdict
# --- reads them) ---------------------------------------------------------------------------


def false_naming(out: Path, kept: Path, near: Mapping[str, int]) -> dict[str, Any]:
    """The people of every other group, each held out in its own fold's kept projection: how
    many have the Ashkenazi group as their nearest group (of every group with a centre, the
    centres of the other folds' people). Per group [named, tested] for the neighbours, for
    every other Jewish group (`Jew_`, the nearest competitors) and for every group with one or more."""
    fam = panel_fine.read_fam(out / "pruned.fam")
    group_of = {i: g for g, i in fam}
    fold_of = af.assign_folds(fam)
    tested: Counter[str] = Counter()
    named: Counter[str] = Counter()
    for k in range(af.FOLDS):
        coords = closest.read_scores(kept / f"fold{k}" / "all" / "score.sscore")
        cents = af._cents(  # pyright: ignore[reportPrivateUsage]
            coords, group_of, {i for _, i in fam if fold_of[i] != k}
        )
        for g, iid in fam:
            if fold_of[iid] == k and iid in coords:
                tested[g] += 1
                named[g] += closest.ranked(coords[iid], cents)[0][0] == GROUP
    others = [g for g in tested if g != GROUP]
    return {
        "people of other groups": sum(tested[g] for g in others),
        "with the Ashkenazi group nearest": sum(named[g] for g in others),
        "per group [named, tested]": {
            g: [named[g], tested[g]]
            for g in sorted(others)
            if named[g] or g in near or g.startswith("Jew_")
        },
        "positive control, the Ashkenazi group's own held-out people [named, tested]": [
            named[GROUP],
            tested[GROUP],
        ],
    }


def label_alone(held: Sequence[recoverable.Person], top: int = 6) -> dict[str, Any]:
    """The Ashkenazi label before any merging: its held-out people's mean share on each label
    (the largest few) and how many have each label as their largest share."""
    shares = [s for label, s in held if label == GROUP]
    if not shares:
        return {"people": 0}
    mean = Counter[str]()
    largest = Counter[str]()
    for s in shares:
        mean.update(s)
        largest[max(s, key=s.__getitem__)] += 1
    return {
        "people": len(shares),
        "mean share per label": {
            g: round(v / len(shares), 4) for g, v in mean.most_common(top)
        },
        "largest share per label (people)": dict(largest.most_common(top)),
    }


def trio_scores(
    table: af.AncestryFineTable,
    out: Path,
    work: Path,
    lab: Path,
    members: Sequence[trio.TrioMember] | None = None,
    name: str = "trio",
) -> dict[str, Any]:
    """GIAB's HG002, HG003 and HG004 (public, whole genome, not from the cohort's chip),
    their benchmark genotypes at the reference's sites, projected on the extended PCA and
    judged by the production rule: sites with a genotype, nearest group, nearest named group
    and what the person would be told."""
    members = [
        m
        for m in (trio.trio_members(lab) if members is None else members)
        if m.vcf.is_file() and m.bed.is_file()
    ]
    if not members:
        return {"computed": False, "why": "the benchmark sets are not in the lab"}
    sites = trio.read_sites(out / "pruned.bim")
    code = {"0/0": 0, "0/1": 1, "1/1": 2}
    samples = {
        m.sample: [code.get(g) for g in trio.genotypes(m, sites)] for m in members
    }
    folder = work / name
    bed = fine_admixture.write_bed(folder / "s.bed", out / "pruned.bim", samples)
    rule = af.Rule(
        table.clear_factor, table.outlier_scaled, tuple(table.gated), table.clear
    )
    cents = closest.read_centroids(out)
    pca = out / closest.PCA_DIR
    coords = closest.project(bed, pca, folder / "pca")
    reps = [
        closest.project(bed, pca, folder / f"rep{r}", extract=_listing(folder, r, ids))
        for r, ids in enumerate(closest.block_subsets(out / "pruned.bim"))
    ]
    nameable = _nameable(table)
    found: dict[str, Any] = {}
    for m in members:
        o = af._outcome(  # pyright: ignore[reportPrivateUsage]
            GROUP,
            -1,
            coords[m.sample],
            [r[m.sample] for r in reps],
            cents,
            nameable,
            len(sites),
        )
        dist = closest.measure(
            coords[m.sample], [r[m.sample] for r in reps], cents, len(sites)
        ).distances
        second = sorted(dist, key=dist.__getitem__)[1]
        called = sum(d is not None for d in samples[m.sample])
        found[m.sample] = {
            "sites with a genotype": called,
            "fraction of the sites": round(called / len(sites), 4),
            "nearest group": o.first,
            "nearest named group": o.first_named,
            "told": af.judge(o, rule),
            "first group's distance in its spreads": round(o.first_scaled, 3),
            "gap to the second group": round(o.gap, 3),
            "second group": second,
            "repeat spread": round(o.repeat_spread, 3),
        }
    return {"computed": True, "sites": len(sites), "people": found}


def _listing(folder: Path, r: int, ids: Sequence[str]) -> Path:
    path = folder / f"sites{r}.txt"
    path.write_text("".join(f"{v}\n" for v in ids))
    return path


def added_after(
    work: Path, out: Path, table: af.AncestryFineTable, lab: Path
) -> dict[str, Any]:
    """The three figures asked for after the first report was read."""
    result: dict[str, Any] = {"trio (out-of-batch)": trio_scores(table, out, work, lab)}
    controls = trio_scores(table, out, work, lab, trio.control_members(lab), "controls")
    if controls.get("computed"):
        for line in controls["people"].values():
            line["failed"] = line["nearest group"] == GROUP or line["told"] == "far"
    result["controls, not Ashkenazi (HG001, HG005)"] = {
        "failure, fixed before any number existed": (
            "either sample has the Ashkenazi group as nearest group, or is told far; "
            "listed among north-west European groups for HG001 is the expected shape"
        ),
        "regions": (
            "the plain benchmark regions (`_benchmark.bed`); the `_noinconsistent` files "
            "exist for the trios' members only"
        ),
        **controls,
    }
    kept = os.environ.get(af.KEEP_ENV)
    if kept:
        janno = lab / build_fine.FOLDER / "source" / f"{panel_fine.PACKAGE}.janno"
        result["false naming"] = false_naming(out, Path(kept), neighbours(out, janno))
        held = recoverable.held_out(
            out,
            Path(kept) / "sim-p",
            Path(kept) / "sim-keep.txt",
            Path(kept) / "sim-held",
        )
        result["the label alone, before merging"] = label_alone(held)
    return result


def report(
    work: Path,
    out: Path,
    lab: Path,
    full_table: Path | None = None,
    seeds: Path | None = None,
) -> dict[str, Any]:
    """`assess` on a finished run's `table.json`: the cheap stages again, none of the
    table's (leave-one-out, folds, mixtures), whose files stay where `KEEP_ENV` kept them."""
    table = af.AncestryFineTable.from_json((out / "table.json").read_text())
    result = assess(work, out, table, lab, full_table, seeds)
    result["added after the outcome (reported only, no verdict reads it)"] = (
        added_after(work, out, table, lab)
    )
    return result


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="the extended model of PR 4")
    parser.add_argument(
        "work", type=Path, help="gse23636's work folder (split.json, cohort.bed)"
    )
    parser.add_argument("out", type=Path, help="the extended reference's folder")
    parser.add_argument("--threads", type=int, default=fine_admixture.THREADS)
    parser.add_argument(
        "--full-table",
        type=Path,
        help="the full-panel model's table.json, for the accuracy comparison",
    )
    parser.add_argument(
        "--seeds", type=Path, help="the further seeds' folder (see `ancestry.seeds`)"
    )
    parser.add_argument(
        "--report",
        action="store_true",
        help="read out/table.json instead of building the table",
    )
    args = parser.parse_args(argv)
    fine_admixture.THREADS = closest.PLINK_THREADS = args.threads
    lab = load_paths().lab
    if not (args.out / "pruned.bed").is_file():
        build_reference(lab, args.work, args.out)
    done = report if args.report else measure
    print(
        json.dumps(
            done(args.work, args.out, lab, args.full_table, args.seeds), indent=1
        )
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
