"""Percentages over merged reference groups, with ranges (the second fine-scale statement).

A reference group the panel cannot tell from its neighbours is merged into the nearest one
(`merge_groups`: while a group's held-out accuracy is under `ACCURACY_MIN`, the worst joins its
nearest neighbour, accuracies recomputed on the merged labels). fastmixture's supervised run
over the reference with the merged labels gives the frequency (P) file (`build_p`); a group
with fewer than `MIN_GROUP` reference individuals has no label (0, estimated, never a
percentage group). The person is projected on that P file (`project`), once on all sites and
`BOOTSTRAPS` more times on random halves of the 1 Mb blocks (`closest.block_subsets`); the range
shown for a group is the 5th to 95th percentile of those projections, widened to the nearest
ten points (`ranges`). The table (`calibrate.ancestry_fine`) measures on simulated mixtures
how often the true share falls inside it.

Genotypes here are ALT dosages (0, 1, 2 or None) in the reference bim's order; a `.bed` of
many samples is written directly (`write_bed`), the only way a thousand projections cost one
container start.
"""

import json
import math
from collections.abc import Mapping, Sequence
from pathlib import Path

from genokeeper.ancestry import closest
from genokeeper.containers import PLATFORMS, run_container
from genokeeper.typing_files import LABEL, SEED

ACCURACY_MIN = 0.9
FLOOR = 0.05
MAX_WIDTH = 0.30
MIXED_BELOW = 0.60
MAX_SHOWN = 4
BOOTSTRAPS = 100
# The supervised build over ~4,000 individuals and K groups takes hours on one thread (measured:
# K 29 still running after an hour); the thread count is fixed so a repeat run is identical.
THREADS = 8
LOW_PERCENTILE, HIGH_PERCENTILE = 0.05, 0.95
STEPS = 10  # ranges are widened to tenths
UNLABELLED = 0
P_DIR = "fine-p"
GROUPS_FILE = "groups.json"

Dosages = list[int | None]  # ALT copies per site: 0, 1, 2 or None

# The coarse superpopulations (HGDP+1kGP's) each panel group may sit in, by geography: used
# only by the cross-check against `ancestry:admixture`. A group that straddles two is in both.
COARSE: dict[str, frozenset[str]] = {
    g: frozenset(s.split("/"))
    for g, s in {
        "Adygei.HO": "EUR/MID", "Akha.HO": "EAS", "Altaian.HO": "EAS/CSA",
        "Balochi.HO": "CSA/MID", "Bashkir.HO": "EUR/EAS/CSA", "Basque.HO": "EUR",
        "BedouinA.HO": "MID", "Biaka.HO": "AFR", "Brahui.HO": "CSA/MID",
        "Burusho.HO": "CSA", "Buryat.HO": "EAS", "Chukchi.HO": "EAS", "Dong.HO": "EAS",
        "Druze.HO": "MID", "Faza_Bajun.HO": "AFR/MID", "French.HO": "EUR",
        "Georgian.HO": "EUR/MID", "Greek.HO": "EUR", "Han.HO": "EAS", "Hungarian.HO": "EUR",
        "Iran_Zoroastrian.HO": "MID/CSA", "Iranian.HO": "MID/CSA",
        "Italian_North.HO": "EUR", "Italian_South.HO": "EUR", "Japanese.HO": "EAS",
        "Makrani.HO": "CSA/MID/AFR", "Mongol.HO": "EAS", "Mordovian.HO": "EUR",
        "Mozabite.HO": "MID/AFR", "Nganasan.HO": "EAS", "Palestinian.HO": "MID",
        "Qiang.HO": "EAS", "Russian.HO": "EUR", "Sardinian.HO": "EUR",
        "Selkup.HO": "EAS/EUR", "Spanish.HO": "EUR", "Tajik.HO": "CSA/MID",
        "Tibetan.HO": "EAS", "Tubalar.HO": "EAS/CSA", "Turkish.HO": "MID/EUR",
        "Tuvinian.HO": "EAS", "Ulchi.HO": "EAS", "Uzbek.HO": "CSA/EAS", "YRI.HO": "AFR",
        "Yakut.HO": "EAS", "Yemeni_Highlands.HO": "MID", "Yemeni_Northwest.HO": "MID",
        "Yoruba.HO": "AFR",
    }.items()
}  # fmt: skip
TOLERANCE = 0.15  # design value: points the coarse result may lie outside what the fine one allows


# --- merging --------------------------------------------------------------------------------


def accuracy_by_label(
    pairs: Sequence[tuple[str, str]], label_of: Mapping[str, str]
) -> dict[str, tuple[int, int]]:
    """Per merged label: held-out individuals of it ranked (right, total), `pairs` being
    (own group, group ranked first)."""
    found: dict[str, list[int]] = {}
    for own, first in pairs:
        if own not in label_of:
            continue
        row = found.setdefault(label_of[own], [0, 0])
        row[0] += label_of.get(first, first) == label_of[own]
        row[1] += 1
    return {k: (v[0], v[1]) for k, v in found.items()}


def merge_groups(
    pairs: Sequence[tuple[str, str]],
    centers: Mapping[str, Sequence[float]],
    sizes: Mapping[str, int],
) -> dict[str, str]:
    """group -> merged label for the groups in `pairs` (held-out own group, group ranked
    first): while a merged group's accuracy is under `ACCURACY_MIN`, the one with the lowest
    accuracy joins the merged group whose centre (the size-weighted mean of its groups'
    centres) is nearest. A label is its members' names, sorted, joined with ` + `; a group
    that never merges keeps its own name."""
    members: dict[str, list[str]] = {g: [g] for g in sorted({p[0] for p in pairs})}
    while len(members) > 1:
        label_of = {g: k for k, ms in members.items() for g in ms}
        acc = accuracy_by_label(pairs, label_of)
        worst = min(
            (k for k in members if acc[k][1]),
            key=lambda k: (acc[k][0] / acc[k][1], k),
        )
        if acc[worst][0] / acc[worst][1] >= ACCURACY_MIN:
            break

        def center(k: str) -> list[float]:
            ms = members[k]
            total = sum(sizes[g] for g in ms)
            dim = len(centers[ms[0]])
            return [
                sum(sizes[g] * centers[g][d] for g in ms) / total for d in range(dim)
            ]

        here = center(worst)
        nearest = min(
            (k for k in members if k != worst),
            key=lambda k: (math.dist(here, center(k)), k),
        )
        members[nearest] += members.pop(worst)
    return {g: " + ".join(sorted(ms)) for ms in members.values() for g in ms}


def label_numbers(merged: Mapping[str, str]) -> dict[str, int]:
    """Merged label -> 1..K, in label order."""
    return {label: i for i, label in enumerate(sorted(set(merged.values())), start=1)}


# --- the supervised reference ---------------------------------------------------------------


def write_labels(ref: Path, merged: Mapping[str, str], out: Path) -> dict[str, int]:
    """`out/labels.txt` in `ref/pruned.fam`'s order (a group not in `merged` is
    `UNLABELLED`) and `out/groups.json`; label -> number."""
    out.mkdir(parents=True, exist_ok=True)
    numbers = label_numbers(merged)
    lines = []
    for line in (ref / "pruned.fam").read_text().splitlines():
        group = line.split()[0]
        lines.append(f"{numbers[merged[group]] if group in merged else UNLABELLED}\n")
    (out / "labels.txt").write_text("".join(lines))
    (out / GROUPS_FILE).write_text(
        json.dumps({"K": len(numbers), "groups": numbers}, indent=1) + "\n"
    )
    return numbers


def p_ready(p_dir: Path) -> bool:
    """Whether `p_dir` holds a finished `build_p` result."""
    try:
        k = int(json.loads((p_dir / GROUPS_FILE).read_text())["K"])
    except OSError, ValueError, KeyError:
        return False
    return (p_dir / f"reference.K{k}.s{SEED}.P").is_file()


def build_p(
    ref: Path, merged: Mapping[str, str], out: Path, *, keep_q: bool = False
) -> Path:
    """fastmixture's supervised run over `ref/pruned.bed` with the merged labels
    (`write_labels`): the P file in `out`. One container, offline, gated `LABEL`."""
    numbers = write_labels(ref, merged, out)
    k = len(numbers)
    run_container(
        "fastmixture",
        [
            "fastmixture", "--bfile", "/ref/pruned", "--K", str(k), "--seed", str(SEED),
            "--threads", str(THREADS), "--supervised", "/out/labels.txt", "--out", "/out/reference",
        ],
        mounts=[(ref, "/ref", True), (out, "/out", False)],
        platform=PLATFORMS["fastmixture"],
        label=LABEL,
    )  # fmt: skip
    p_file = out / f"reference.K{k}.s{SEED}.P"
    if not p_file.is_file():
        raise ValueError(f"fastmixture wrote no {p_file.name}")
    for extra in (*out.glob("reference.*.Q"), *out.glob("reference.*.log")):
        if not keep_q:
            extra.unlink()
    return p_file


# --- genotypes as dosages, and a bed of many samples ----------------------------------------

_DECODE = (2, None, 1, 0)  # a bed's two bits (A1 = ALT first) -> ALT copies
_ENCODE = {2: 0, None: 1, 1: 2, 0: 3}


def read_dosages(
    bed: Path, n_individuals: int, wanted: Sequence[int]
) -> dict[int, Dosages]:
    """The ALT dosages of the individuals at row numbers `wanted` of the SNP-major `bed`,
    one per site of its bim; `n_individuals` is its fam's length."""
    n_sites = sum(1 for _ in bed.with_suffix(".bim").open())
    width = (n_individuals + 3) // 4
    data = bed.read_bytes()
    if data[:3] != b"\x6c\x1b\x01":
        raise ValueError(f"{bed}: not a SNP-major bed")
    if len(data) != 3 + width * n_sites:
        raise ValueError(f"{bed}: {len(data)} bytes, not {3 + width * n_sites}")
    found: dict[int, Dosages] = {i: [] for i in wanted}
    for v in range(n_sites):
        base = 3 + v * width
        for i in wanted:
            found[i].append(_DECODE[(data[base + i // 4] >> (2 * (i % 4))) & 3])
    return found


class _Masked(Sequence[int | None]):
    """`dosages` with the sites whose `shown` byte is 0 read as missing: one byte a site
    instead of a list of 8-byte cells, so a thousand copies of one genome stay small."""

    def __init__(self, dosages: Sequence[int | None], shown: bytes) -> None:
        self._dosages, self._shown = dosages, shown

    def __len__(self) -> int:
        return len(self._shown)

    def __getitem__(self, i: int) -> int | None:  # pyright: ignore[reportIncompatibleMethodOverride]
        return self._dosages[i] if self._shown[i] else None

    def __iter__(self):
        return (
            d if s else None for d, s in zip(self._dosages, self._shown, strict=True)
        )


def write_bed(
    path: Path, bim: Path, samples: Mapping[str, Sequence[int | None]]
) -> Path:
    """A SNP-major bed of `samples` (name -> ALT dosage per site) with `bim` copied beside
    it and a fam of the names."""
    path.parent.mkdir(parents=True, exist_ok=True)
    names = list(samples)
    columns = [samples[n] for n in names]
    width = (len(names) + 3) // 4
    pad = [1] * (width * 4 - len(names))  # 1 = missing
    with path.open("wb") as handle:
        handle.write(b"\x6c\x1b\x01")
        for row in zip(*columns, strict=True):
            codes = [_ENCODE[d] for d in row] + pad
            handle.write(
                bytes(
                    a | b << 2 | c << 4 | d << 6
                    for a, b, c, d in zip(
                        codes[0::4], codes[1::4], codes[2::4], codes[3::4], strict=True
                    )
                )
            )
    path.with_suffix(".bim").write_text(bim.read_text())
    path.with_suffix(".fam").write_text("".join(f"0 {n} 0 0 0 -9\n" for n in names))
    return path


def bootstrap_samples(
    name: str, dosages: Sequence[int | None], bim: Path, n: int = BOOTSTRAPS
) -> dict[str, Sequence[int | None]]:
    """`name` itself and `n` copies of it with the sites outside a random half of the
    blocks set missing (the seed of `closest.block_subsets`)."""
    ids = [line.split()[1] for line in bim.read_text().splitlines()]
    own = list(dosages)
    out: dict[str, Sequence[int | None]] = {name: own}
    for k, keep in enumerate(closest.block_subsets(bim, n)):
        kept = set(keep)
        out[f"{name}.b{k}"] = _Masked(own, bytes(v in kept for v in ids))
    return out


# --- projection and ranges ------------------------------------------------------------------


def read_q_rows(path: Path, groups: Sequence[str]) -> list[dict[str, float]]:
    """fastmixture's Q file: one row per sample, column k the k-th of `groups`."""
    rows = [line.split() for line in path.read_text().splitlines() if line.strip()]
    if any(len(r) != len(groups) for r in rows):
        raise ValueError(f"{path}: a row is not {len(groups)} columns wide")
    return [dict(zip(groups, map(float, r), strict=True)) for r in rows]


def project(
    bed: Path, p_dir: Path, out: Path, *, reuse: bool = False
) -> list[dict[str, float]]:
    """Every sample of `bed` projected on the P file in `p_dir`: one row of shares per
    sample, keyed by merged label. `reuse`: an `out` that already holds the answer (its Q
    file) is read, not computed again."""
    spec = json.loads((p_dir / GROUPS_FILE).read_text())
    k = int(spec["K"])
    groups = sorted(spec["groups"], key=spec["groups"].__getitem__)
    p_file = p_dir / f"reference.K{k}.s{SEED}.P"
    out.mkdir(parents=True, exist_ok=True)
    q = out / f"projection.K{k}.s{SEED}.Q"
    if reuse and q.is_file():
        return read_q_rows(q, groups)
    run_container(
        "fastmixture",
        [
            "fastmixture", "--bfile", f"/in/{bed.stem}", "--K", str(k),
            "--seed", str(SEED), "--threads", "1",
            "--projection", f"/ref/{p_file.name}", "--out", "/out/projection",
        ],
        mounts=[(bed.parent, "/in", True), (p_dir, "/ref", True), (out, "/out", False)],
        platform=PLATFORMS["fastmixture"],
        label=LABEL,
    )  # fmt: skip
    if not q.is_file():
        raise RuntimeError(f"fastmixture wrote no {q.name}")
    return read_q_rows(q, groups)


def widen(low: float, high: float) -> tuple[float, float]:
    """`[low, high]` widened outward to tenths, within 0 and 1."""
    return (
        max(0, math.floor(low * STEPS + 1e-9)) / STEPS,
        min(STEPS, math.ceil(high * STEPS - 1e-9)) / STEPS,
    )


def ranges(rows: Sequence[Mapping[str, float]]) -> dict[str, dict[str, float]]:
    """For each label: the first row's share (`share`) and the widened 5th to 95th
    percentile over the others (`low`, `high`). `rows[0]` is the person on every site."""
    found = {}
    for label, share in rows[0].items():
        values = sorted(r[label] for r in rows[1:])
        lo = values[round(LOW_PERCENTILE * (len(values) - 1))]
        hi = values[round(HIGH_PERCENTILE * (len(values) - 1))]
        low, high = widen(min(lo, share), max(hi, share))
        found[label] = {"share": share, "low": low, "high": high}
    return found


def person_ranges(
    dosages: Sequence[int | None], ref: Path, p_dir: Path, work: Path
) -> dict[str, dict[str, float]]:
    """The person's shares and ranges (`ranges`) against the reference in `ref` and the P
    file in `p_dir`; the person's genotypes and their copies are written under `work`."""
    samples = bootstrap_samples("person", dosages, ref / "pruned.bim")
    bed = write_bed(work / "samples" / "s.bed", ref / "pruned.bim", samples)
    return ranges(project(bed, p_dir, work / "projection"))


# --- what is shown --------------------------------------------------------------------------


def shown(found: Mapping[str, Mapping[str, float]]) -> dict[str, object]:
    """The statement's fields from `ranges`' result: up to `MAX_SHOWN` groups with a share
    of at least `FLOOR` (a range, or "present, amount uncertain" when it spans more than
    `MAX_WIDTH`), the others as not distinguished, and whether the person reads as mixed."""
    order = sorted(found, key=lambda k: -found[k]["share"])
    groups: list[dict[str, object]] = []
    for label in order:
        r = found[label]
        if r["share"] < FLOOR or len(groups) == MAX_SHOWN:
            continue
        wide = r["high"] - r["low"] > MAX_WIDTH + 1e-9
        groups.append(
            {
                "group": label,
                "low": None if wide else round(100 * r["low"]),
                "high": None if wide else round(100 * r["high"]),
                "amount_uncertain": wide,
            }
        )
    return {
        "groups": groups,
        "mixed": found[order[0]]["share"] < MIXED_BELOW,
        "not_distinguished": sum(found[k]["share"] < FLOOR for k in found),
    }


# --- the person's genotypes, and the check against the coarse result ------------------------


def person_dosages(bed: Path, ref_bim: Path) -> Dosages:
    """The one individual in `bed`, as ALT dosages in `ref_bim`'s order (a site the bed lacks,
    or whose alleles are not the reference's, is missing). plink2 writes the VCF's ALT as A1,
    so a dosage counts ALT; the ids are the reference's (`closest.project_person` names the
    contigs as the reference does)."""
    found: dict[str, tuple[int, str, str]] = {}
    for i, line in enumerate(bed.with_suffix(".bim").read_text().splitlines()):
        _chrom, vid, _cm, _pos, a1, a2 = line.split()
        found[vid] = (i, a1, a2)
    got = read_dosages(bed, 1, [0])[0]
    out: Dosages = []
    for line in ref_bim.read_text().splitlines():
        _chrom, vid, _cm, _pos, a1, a2 = line.split()
        hit = found.get(vid)
        out.append(got[hit[0]] if hit and hit[1:] == (a1, a2) else None)
    return out


def coarse_bounds(
    found: Mapping[str, Mapping[str, float]],
) -> dict[str, tuple[float, float]]:
    """Per coarse superpopulation: the least and the most the fine shares allow it. A merged
    label whose every group sits in only that superpopulation counts in both, one with a
    group that may sit there counts in the most only."""
    bounds = {}
    for pop in sorted({p for ps in COARSE.values() for p in ps}):
        low = high = 0.0
        for label, r in found.items():
            sets = [COARSE[g] for g in label.split(" + ") if g in COARSE]
            if not sets:
                continue
            low += r["share"] * all(ps == {pop} for ps in sets)
            high += r["share"] * any(pop in ps for ps in sets)
        bounds[pop] = (low, high)
    return bounds


def coarse_disagreements(
    found: Mapping[str, Mapping[str, float]], coarse: Mapping[str, float]
) -> list[str]:
    """The coarse superpopulations (`ancestry:admixture`) whose share lies more than
    `TOLERANCE` outside what the fine shares allow (`coarse_bounds`)."""
    bad = []
    for pop, (low, high) in coarse_bounds(found).items():
        share = coarse.get(pop)
        if share is not None and not low - TOLERANCE <= share <= high + TOLERANCE:
            bad.append(pop)
    return bad
