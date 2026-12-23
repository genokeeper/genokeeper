"""Closest reference populations (fine-scale genetic similarity).

The reference is `panel_fine`'s pruned bed. plink2 (pgsc_calc's image, offline, behind the
`dna:ancestry` gate) computes its PCA (`N_PC` components) and the allele weights; every
person, reference or user, is projected through the same `--score` call, so their
coordinates are comparable and nothing here re-implements the projection. A group's centroid
is the mean of its individuals' coordinates and its spread their root-mean-square distance
to it.

The distance to a group is the Euclidean distance to its centroid; the group's spread is
shown beside it and scales the outlier test, not the ranking.

Repeat spread: the user's genotypes are projected again `REPLICATES` times on a random half
of the 1 Mb blocks of sites; the standard deviation of the first group's distance over those
projections is how far a repeat of the measurement moves it. "Clearly closest" needs the gap
to the second group above `clear_factor` times it, a factor the calibration table
(`calibrate.ancestry_fine`) measures; with none measured nothing is called clear.
"""

import gzip
import json
import math
import random
import statistics
import tempfile
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

from genokeeper.ancestry.panel_fine import read_fam
from genokeeper.containers import PLATFORMS, run_container
from genokeeper.typing_files import LABEL

N_PC = 20
MIN_GROUP = (
    20  # reference individuals a group needs to be named without the small-group gate
)
MIN_CENTROID = 5  # fewer individuals than this and a group has no centroid at all
REPLICATES = 10
BLOCK = 1_000_000
KEEP_FRACTION = 0.5
SEED = 1
NEAREST = 3
# The share of the reference's sites our calls must genotype for a person to be placed. A
# design threshold, not measured: the table's held-out individuals have every site.
MIN_OVERLAP = 0.75
PCA_PREFIX = "pca"
# A fixed thread count and workspace, not a cap: plink2 takes every core and half the memory
# otherwise, so a run depends on the machine. Fixed, every machine runs the same; measured
# byte-identical at 1, 8 and the default thread count on Linux x86_64. On a machine with fewer
# than 8 cores plink2 still runs 8 threads.
PLINK_THREADS = 8
PLINK_MEMORY_MB = 6000

# What a result's step key holds besides the reference's files: the settings above.
DESIGN = f"closest-1:{N_PC}:{REPLICATES}:{BLOCK}:{KEEP_FRACTION}:{SEED}"

Coordinates = dict[str, list[float]]  # individual id -> N_PC coordinates


def _plink2(args: Sequence[str], mounts: Sequence[tuple[Path, str, bool]]) -> None:
    run_container(
        "pgsc_plink2",
        [
            "plink2",
            "--threads",
            str(PLINK_THREADS),
            "--memory",
            str(PLINK_MEMORY_MB),
            *args,
        ],
        mounts=mounts,
        platform=PLATFORMS["pgsc_plink2"],
        label=LABEL,
    )


def subset_bed(bed: Path, keep: Path, out: Path) -> Path:
    """`bed` restricted to the individuals in `keep` (`FID IID` rows), written by plink2 as
    `out`.bed/.bim/.fam."""
    out.parent.mkdir(parents=True, exist_ok=True)
    _plink2(
        [
            "--bfile", f"/bed/{bed.stem}", "--keep", f"/keep/{keep.name}",
            "--make-bed", "--out", f"/out/{out.stem}",
        ],
        [(bed.parent, "/bed", True), (keep.parent, "/keep", True), (out.parent, "/out", False)],
    )  # fmt: skip
    return out.with_suffix(".bed")


def run_pca(bed: Path, out: Path, *, keep: Path | None = None) -> None:
    """The PCA of `bed` (`keep`: a file of `FID IID` rows to use, in a folder the call
    mounts) into `out`: the allele counts and the allele weights `project` reads."""
    out.mkdir(parents=True, exist_ok=True)
    mounts = [(bed.parent, "/bed", True), (out, "/out", False)]
    extra: list[str] = []
    if keep is not None:
        mounts.append((keep.parent, "/keep", True))
        extra = ["--keep", f"/keep/{keep.name}"]
    _plink2(
        [
            "--bfile", f"/bed/{bed.stem}", *extra, "--freq", "counts",
            "--pca", str(N_PC), "allele-wts", "--out", f"/out/{PCA_PREFIX}",
        ],
        mounts,
    )  # fmt: skip


def read_scores(sscore: Path) -> Coordinates:
    """plink2's `.sscore` as individual id -> its `N_PC` averaged scores."""
    lines = sscore.read_text().splitlines()
    header = lines[0].lstrip("#").split()
    cols = [header.index(f"PC{k}_AVG") for k in range(1, N_PC + 1)]
    return {
        f[1]: [float(f[c]) for c in cols] for f in (line.split() for line in lines[1:])
    }


def project(
    bed: Path,
    pca: Path,
    out: Path,
    *,
    keep: Path | None = None,
    extract: Path | None = None,
) -> Coordinates:
    """Everyone in `bed` (`keep`, `extract`: files of individuals or variant ids, in
    folders the call mounts) projected on the PCA in `pca`, as `run_pca` wrote it."""
    out.mkdir(parents=True, exist_ok=True)
    mounts = [(bed.parent, "/bed", True), (pca, "/pca", True), (out, "/out", False)]
    extra: list[str] = []
    for flag, path, mount in (
        ("--keep", keep, "/keep"),
        ("--extract", extract, "/extract"),
    ):
        if path is not None:
            mounts.append((path.parent, mount, True))
            extra += [flag, f"{mount}/{path.name}"]
    _plink2(
        [
            "--bfile", f"/bed/{bed.stem}", *extra,
            "--read-freq", f"/pca/{PCA_PREFIX}.acount",
            "--score", f"/pca/{PCA_PREFIX}.eigenvec.allele", "2", "6", "header-read",
            "no-mean-imputation", "variance-standardize",
            "--score-col-nums", f"7-{6 + N_PC}", "--out", "/out/score",
        ],
        mounts,
    )  # fmt: skip
    return read_scores(out / "score.sscore")


# --- groups ---------------------------------------------------------------------------------


@dataclass(frozen=True)
class Centroid:
    """A group's reference individuals' count, mean coordinates and spread."""

    n: int
    center: tuple[float, ...]
    spread: float


def centroids(
    coords: Mapping[str, Sequence[float]],
    group_of: Mapping[str, str],
    *,
    minimum: int = MIN_CENTROID,
) -> dict[str, Centroid]:
    """Each group of `group_of` with at least `minimum` individuals in `coords`."""
    members: dict[str, list[Sequence[float]]] = {}
    for iid, x in coords.items():
        members.setdefault(group_of[iid], []).append(x)
    found = {}
    for group, rows in members.items():
        if len(rows) < minimum:
            continue
        center = tuple(sum(col) / len(rows) for col in zip(*rows, strict=True))
        spread = math.sqrt(sum(math.dist(x, center) ** 2 for x in rows) / len(rows))
        found[group] = Centroid(len(rows), center, spread)
    return found


def distances(x: Sequence[float], cents: Mapping[str, Centroid]) -> dict[str, float]:
    return {g: math.dist(x, c.center) for g, c in cents.items()}


def ranked(
    x: Sequence[float], cents: Mapping[str, Centroid]
) -> list[tuple[str, float]]:
    """(group, distance) nearest first."""
    return sorted(distances(x, cents).items(), key=lambda kv: kv[1])


# --- repeats --------------------------------------------------------------------------------


def block_subsets(
    bim: Path, n: int = REPLICATES, *, seed: int = SEED
) -> list[list[str]]:
    """`n` lists of variant ids: each the sites in a random `KEEP_FRACTION` of the bim's
    `BLOCK`-wide blocks (a block is a contig and a position range)."""
    sites = [line.split("\t") for line in bim.read_text().splitlines()]
    blocks: dict[tuple[str, int], list[str]] = {}
    for chrom, vid, _cm, pos, _a1, _a2 in sites:
        blocks.setdefault((chrom, int(pos) // BLOCK), []).append(vid)
    keys = sorted(blocks)
    rng = random.Random(seed)
    return [
        [
            v
            for k in sorted(rng.sample(keys, round(len(keys) * KEEP_FRACTION)))
            for v in blocks[k]
        ]
        for _ in range(n)
    ]


def repeat_spread(first: str, replicates: Sequence[Mapping[str, float]]) -> float:
    """The standard deviation of `first`'s distance over the replicate projections' distances
    (0.0 for fewer than two)."""
    values = [d[first] for d in replicates]
    return statistics.stdev(values) if len(values) > 1 else 0.0


@dataclass(frozen=True)
class Measured:
    """One person's projection against the reference: every group's distance, the first
    group's repeat spread and the number of sites that went into it."""

    distances: dict[str, float]
    repeat_spread: float
    sites: int


def measure(
    x: Sequence[float],
    replicate_coords: Sequence[Sequence[float]],
    cents: Mapping[str, Centroid],
    sites: int,
) -> Measured:
    """`x` ranked against `cents`, with the spread of the first group's distance over the
    replicate projections `replicate_coords`."""
    main = distances(x, cents)
    first = min(main, key=main.__getitem__)
    spread = repeat_spread(first, [distances(r, cents) for r in replicate_coords])
    return Measured(main, spread, sites)


# --- the reference's files and a person's result -------------------------------------------

CENTROIDS = "centroids.json"
PCA_DIR = "pca"


def write_reference(ref: Path) -> None:
    """`ref/pca/` (the PCA of `ref/pruned.bed`) and `ref/centroids.json` (each group's
    count, centre and spread; no individual's coordinates are kept)."""
    bed = ref / "pruned.bed"
    run_pca(bed, ref / PCA_DIR)
    group_of = {iid: group for group, iid in read_fam(ref / "pruned.fam")}
    with tempfile.TemporaryDirectory(dir=ref, prefix=".project-") as tmp:
        coords = project(bed, ref / PCA_DIR, Path(tmp))
    for unread in ("pca.eigenvec", "pca.log"):
        (ref / PCA_DIR / unread).unlink(missing_ok=True)
    cents = centroids(coords, group_of)
    (ref / CENTROIDS).write_text(
        json.dumps(
            {
                g: {"n": c.n, "center": c.center, "spread": c.spread}
                for g, c in sorted(cents.items())
            },
            indent=1,
        )
        + "\n"
    )


def read_centroids(ref: Path) -> dict[str, Centroid]:
    data = json.loads((ref / CENTROIDS).read_text())
    return {
        g: Centroid(v["n"], tuple(v["center"]), v["spread"]) for g, v in data.items()
    }


def project_person(bed: Path, ref: Path, out: Path) -> dict[str, object]:
    """The one individual in `bed` (the user's calls at `ref`'s sites) against `ref`: the
    distance to every centroid, the repeat spread of the first group's distance over
    `REPLICATES` half-block projections and the group sizes and spreads beside them."""
    cents = read_centroids(ref)
    pca = ref / PCA_DIR
    ((iid, main),) = project(bed, pca, out / "main").items()
    replicates = []
    for k, ids in enumerate(block_subsets(ref / "pruned.bim")):
        listing = out / "subsets" / f"{k}.txt"
        listing.parent.mkdir(parents=True, exist_ok=True)
        listing.write_text("".join(f"{v}\n" for v in ids))
        replicates.append(project(bed, pca, out / f"rep{k}", extract=listing)[iid])
    found = measure(
        main, replicates, cents, sites=sum(1 for _ in (ref / "pruned.bim").open())
    )
    return {
        "distances": found.distances,
        "repeat_spread": found.repeat_spread,
        "groups": {g: {"n": c.n, "spread": c.spread} for g, c in cents.items()},
        "sites": found.sites,
    }


def genotyped_share(vcf: Path) -> float:
    """The share of `vcf`'s rows (the user's calls at the reference's sites, one site per
    row) that carry a genotype: the rest are `./.`."""
    total = called = 0
    with gzip.open(vcf, "rt") as handle:
        for line in handle:
            if not line.startswith("#"):
                total += 1
                called += not line.rstrip("\n").endswith("\t./.")
    return called / total if total else 0.0
