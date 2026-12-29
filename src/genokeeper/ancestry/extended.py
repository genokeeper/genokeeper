"""The second ("extended") reference, under `<lab>/ancestry-fine-extended/`: the fine panel
at the sites it shares with GSE23636 (`ancestry.gse23636`), pruned among those, with part of
that cohort added to the one group `GROUP`; the rest of the cohort is held out in `test.bed`.

The gate (`measure_gate`, measured by the build and kept in this reference's manifest with
what it was measured under; `read_gate` gives it only while that still holds): the group is
named on this reference only if the held-out part is nearest to it often enough and a chip
batch check passes. The batch check stops a chip artefact from being read as a population
match; its anchors are the held-out people's coordinates, compared with those of the panel's
own people of the group, and the allele frequencies of those own people, compared with the
cohort's added part.
"""

import hashlib
import json
import math
import os
import shutil
import statistics
import tempfile
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from genokeeper.ancestry import build_fine, closest, gse23636, panel_fine
from genokeeper.calibrate import ancestry_fine
from genokeeper.checksum import sha256_file
from genokeeper.containers import IMAGES

GROUP = "Jew_Ashkenazi.HO"
FOLDER = "ancestry-fine-extended"
MANIFEST = "manifest.json"
SPLIT = "split.json"  # the ids of both parts; never read into a report

# The gate's numbers, the design's: none is tuned.
NAMING_SHARE = 0.90
NAMING_WILSON = 0.85
WILSON_Z = 1.96
BATCH_COMPONENTS = 10
BATCH_D_MAX = 1.2
BATCH_INFLATION_MAX = 1.3
CHI2_MEDIAN = 0.4549364231195724  # of a chi-square variable of one degree of freedom

_BYTES = tuple(tuple((b >> (2 * k)) & 3 for k in range(4)) for b in range(256))
_MAGIC = b"\x6c\x1b\x01"
_DOSAGE = (2, None, 1, 0)  # by the bed's two-bit code


def reference_dir(lab: Path) -> Path:
    return lab / FOLDER


def read_test(ref: Path) -> Path:
    """The bed of the cohort's held-out part, at the reference's sites."""
    return ref / "test.bed"


def _ids(bim: Path) -> list[str]:
    return [line.split()[1] for line in bim.read_text().splitlines()]


def _rows(bed: Path, n_people: int, n_sites: int) -> list[bytes]:
    data = bed.read_bytes()
    width = (n_people + 3) // 4
    if data[:3] != _MAGIC or len(data) != 3 + width * n_sites:
        raise ValueError(f"{bed}: not a SNP-major bed of {n_people} x {n_sites}")
    return [data[3 + v * width : 3 + (v + 1) * width] for v in range(n_sites)]


def merge_beds(
    ref_bed: Path,
    cohort_bed: Path,
    wanted: Sequence[str],
    out_bed: Path,
    *,
    panel: bool = True,
) -> list[tuple[str, str]]:
    """`out_bed`: the people of `ref_bed` (none with `panel` false), then those people of
    `cohort_bed` whose id is in `wanted` (in the cohort's order), at the reference's sites
    (the cohort's are matched by id); the fam rows (group, id), the
    cohort's under `GROUP`."""
    ref_fam = panel_fine.read_fam(ref_bed.with_suffix(".fam"))
    cohort_fam = panel_fine.read_fam(cohort_bed.with_suffix(".fam"))
    sites = _ids(ref_bed.with_suffix(".bim"))
    cohort_sites = _ids(cohort_bed.with_suffix(".bim"))
    at = {v: i for i, v in enumerate(cohort_sites)}
    chosen = set(wanted)
    take = [k for k, (_, iid) in enumerate(cohort_fam) if iid in chosen]
    ref_rows = _rows(ref_bed, len(ref_fam), len(sites))
    cohort_rows = _rows(cohort_bed, len(cohort_fam), len(sites))
    kept = ref_fam if panel else []
    rows = [*kept, *((GROUP, cohort_fam[k][1]) for k in take)]
    pad = [1] * (-len(rows) % 4)
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    with out_bed.open("wb") as handle:
        handle.write(_MAGIC)
        for v, site in enumerate(sites):
            theirs = [c for byte in cohort_rows[at[site]] for c in _BYTES[byte]]
            codes = [c for byte in ref_rows[v] for c in _BYTES[byte]][: len(kept)]
            codes += [theirs[k] for k in take] + pad
            handle.write(
                bytes(
                    a | b << 2 | c << 4 | d << 6
                    for a, b, c, d in zip(
                        codes[0::4], codes[1::4], codes[2::4], codes[3::4], strict=True
                    )
                )
            )
    out_bed.with_suffix(".bim").write_text(ref_bed.with_suffix(".bim").read_text())
    out_bed.with_suffix(".fam").write_text(
        "".join(f"{g}\t{i}\t0\t0\t0\t-9\n" for g, i in rows)
    )
    return rows


def _assert_held_out(ref: Path) -> None:
    """`ValueError` when the reference's fam holds a person of `SPLIT`'s test part."""
    test = set(json.loads((ref / SPLIT).read_text())["test"])
    leaked = [i for _, i in panel_fine.read_fam(ref / "pruned.fam") if i in test]
    if leaked:
        raise ValueError(
            f"the second reference holds {len(leaked)} people of the held-out part"
        )


def build(lab: Path, *, opener: panel_fine.Opener = panel_fine.open_url) -> Path:
    """Build the second reference beside the finished main one; the path of its manifest.
    It is built in a hidden folder inside the reference's own and moved in when finished, its
    manifest last: a failure leaves the downloads and an earlier reference as they were. What a
    killed build left is removed first."""
    ref = reference_dir(lab)
    ref.mkdir(parents=True, exist_ok=True)
    for left in (*ref.glob(".build-*"), *ref.glob(".measure-*")):
        shutil.rmtree(left, ignore_errors=True)
    source = gse23636.fetch_cohort(ref / "source", opener=opener)
    with tempfile.TemporaryDirectory(dir=ref, prefix=".build-") as tmp:
        built = _build(lab, Path(tmp), source, opener)
        (ref / MANIFEST).unlink(missing_ok=True)
        for part in built.parent.iterdir():
            if part != built:
                if part.is_dir():
                    shutil.rmtree(ref / part.name, ignore_errors=True)
                os.replace(part, ref / part.name)
        os.replace(built, ref / MANIFEST)
    return ref / MANIFEST


def _build(
    lab: Path, out: Path, source: dict[str, Path], opener: panel_fine.Opener
) -> Path:
    main_manifest = sha256_file(build_fine.reference_dir(lab) / build_fine.MANIFEST)
    with tempfile.TemporaryDirectory(dir=out, prefix=".build-") as tmp:
        work = Path(tmp)
        counts = gse23636.shared_sites(lab, source, work)
        panel = work / "panel"
        build_fine.build_fine_panel(
            lab, opener=opener, only_sites=work / "shared_sites.txt", out=panel
        )
        cohort = gse23636.write_cohort(panel, work)
        people = [i for _, i in panel_fine.read_fam(cohort.with_suffix(".fam"))]
        parts = gse23636.split(people)
        if parts is None:
            raise ValueError(f"a cohort of {len(people)} people is too small to split")
        reference, test = parts
        merge_beds(panel / "pruned.bed", cohort, reference, out / "pruned.bed")
        merge_beds(panel / "pruned.bed", cohort, test, read_test(out), panel=False)
    (out / SPLIT).write_text(json.dumps({"reference": reference, "test": test}))
    _assert_held_out(out)
    closest.write_reference(out)
    with tempfile.TemporaryDirectory(dir=out, prefix=".measure-") as tmp:
        gate = measure_gate(out, Path(tmp))
    data = {
        "gate": gate,
        "gate_under": gate_versions(),
        "cohort": {pin.name: pin.sha256 for pin in gse23636.PINS},
        "sites": len(_ids(out / "pruned.bim")),
        **counts,
        "reference_part": len(reference),
        "test_part": len(test),
        "split_seed": gse23636.SPLIT_SEED,
        "ids_digest": hashlib.sha256("\n".join(sorted(people)).encode()).hexdigest(),
        "main_manifest": main_manifest,
    }
    return panel_fine.write_manifest(out / MANIFEST, data)


# --- the gate -------------------------------------------------------------------------------


def gate_versions() -> list[object]:
    """What a gate is measured under, beside the reference's own files: its numbers, the
    folds and the plink2 image."""
    return [
        NAMING_SHARE, NAMING_WILSON, WILSON_Z, BATCH_COMPONENTS, BATCH_D_MAX,
        BATCH_INFLATION_MAX, ancestry_fine.FOLDS, ancestry_fine.SEED, closest.N_PC,
        IMAGES["pgsc_plink2"],
    ]  # fmt: skip


def read_gate(lab: Path) -> dict[str, Any] | None:
    """The gate of the lab's second reference; None without that reference's manifest, with
    one that cannot be read, or with a gate measured under anything but `gate_versions`."""
    try:
        data = json.loads((reference_dir(lab) / MANIFEST).read_text())
    except OSError, ValueError:
        return None
    current = isinstance(data, dict) and data.get("gate_under") == gate_versions()
    return data.get("gate") if current else None


def wilson_low(k: int, n: int) -> float:
    """The lower end of the Wilson 95% interval of `k` out of `n`."""
    if n == 0:
        return 0.0
    p, z2 = k / n, WILSON_Z**2
    centre = (p + z2 / (2 * n)) / (1 + z2 / n)
    half = WILSON_Z * math.sqrt(p * (1 - p) / n + z2 / (4 * n * n)) / (1 + z2 / n)
    return centre - half


def batch_distances(
    panel: Sequence[Sequence[float]], held: Sequence[Sequence[float]]
) -> list[float]:
    """Per component of the first `BATCH_COMPONENTS`: the distance between the panel people's
    mean and the held-out people's mean, in held-out standard deviations."""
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


def _batch(ref: Path, work: Path, held: Sequence[Sequence[float]]) -> dict[str, Any]:
    """The panel's own people of `GROUP` against the held-out part on the reference's PCA,
    and against the cohort's reference part by allele frequency."""
    fam = panel_fine.read_fam(ref / "pruned.fam")
    part = set(json.loads((ref / SPLIT).read_text())["reference"])
    own = [k for k, (g, i) in enumerate(fam) if g == GROUP and i not in part]
    theirs = [k for k, (_, i) in enumerate(fam) if i in part]
    coords = closest.project(ref / "pruned.bed", ref / closest.PCA_DIR, work / "own")
    largest = max(batch_distances([coords[fam[k][1]] for k in own], held))
    rows = _rows(ref / "pruned.bed", len(fam), len(_ids(ref / "pruned.bim")))
    lam = inflation(
        *(
            [[_DOSAGE[_BYTES[row[k // 4]][k % 4]] for row in rows] for k in people]
            for people in (own, theirs)
        )
    )
    return {
        "largest": round(largest, 3),
        "inflation": round(lam, 3),
        "passed": largest <= BATCH_D_MAX and lam < BATCH_INFLATION_MAX,
    }


def fold_counts(ref: Path, work: Path) -> dict[str, list[int]]:
    """Per group [people whose nearest centre is `GROUP`, people]: each person of the
    reference held out in its fold (`ancestry_fine.assign_folds`), the PCA and the centres
    from the other folds' people only."""
    bed = ref / "pruned.bed"
    fam = panel_fine.read_fam(ref / "pruned.fam")
    group_of = {i: g for g, i in fam}
    fold_of = ancestry_fine.assign_folds(fam)
    found: dict[str, list[int]] = {}
    for k in range(ancestry_fine.FOLDS):
        scratch = work / f"fold{k}"
        scratch.mkdir(parents=True)
        train = [(g, i) for g, i in fam if fold_of[i] != k]
        keep = scratch / "train.txt"
        keep.write_text("".join(f"{g}\t{i}\n" for g, i in train))
        closest.run_pca(bed, scratch / "pca", keep=keep)
        coords = closest.project(bed, scratch / "pca", scratch / "all")
        cents = closest.centroids({i: coords[i] for _, i in train}, group_of)
        for g, i in fam:
            if fold_of[i] == k:
                row = found.setdefault(g, [0, 0])
                row[0] += closest.ranked(coords[i], cents)[0][0] == GROUP
                row[1] += 1
    return found


def measure_gate(ref: Path, work: Path) -> dict[str, Any]:
    """Whether the second reference in `ref` may name `GROUP`, and the counts a statement and
    the build's closing lines cite; scratch files under `work`. Containers: plink2."""
    cents = closest.read_centroids(ref)
    held = list(
        closest.project(read_test(ref), ref / closest.PCA_DIR, work / "test").values()
    )
    near = sum(closest.ranked(x, cents)[0][0] == GROUP for x in held)
    batch = _batch(ref, work, held)
    folds = fold_counts(ref, work)
    own_folds = folds.pop(GROUP)
    return {
        "named": batch["passed"]
        and near / len(held) >= NAMING_SHARE
        and wilson_low(near, len(held)) >= NAMING_WILSON,
        "held_out": [near, len(held)],
        "reference_people": cents[GROUP].n,
        "others": [
            sum(v[0] for v in folds.values()),
            sum(v[1] for v in folds.values()),
        ],
        "own_folds": own_folds,
        "batch": batch,
        "sites": len(_ids(ref / "pruned.bim")),
    }
