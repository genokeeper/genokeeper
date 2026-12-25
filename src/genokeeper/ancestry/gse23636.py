"""GSE23636, 471 Ashkenazi controls genotyped on Affymetrix 6.0 (hg18; public, GEO), for the
second reference (`ancestry.extended`): the pinned download, the sites the cohort shares with
the fine reference (`shared_sites`), its genotypes at a reference's sites (`write_cohort`)
and the split into the part that joins the reference and the part held out (`split`). plink2
(pgsc_calc's image, offline) reads the genotypes.
"""

import gzip
import random
import shutil
from collections import Counter
from collections.abc import Mapping, Sequence
from pathlib import Path

from pyliftover import LiftOver

from genokeeper.ancestry import build_fine, closest, panel_fine
from genokeeper.config import grch38_fasta

_GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE23nnn/GSE23636/suppl/"
STEM = "GSE23636_AJ_471_732k"
CHAIN_NAME = "hg18ToHg38.over.chain.gz"
# The cohort's cleaning (call rate, kinship inside the cohort, to the panel's group and to the
# GIAB trio) was run on exactly these files on 2026-12-23 and dropped none of the 471, so the
# build does not repeat it. Another file needs it run again before its pin replaces one here.
PINS = (
    panel_fine.Pinned(
        f"{STEM}.map.gz",
        _GEO + f"{STEM}.map.gz",
        "e537f65f22fad5889b2e3e7d523ac2b15c3d2e678711d7c799ff228f7abd693d",
    ),
    panel_fine.Pinned(
        f"{STEM}.ped.gz",
        _GEO + f"{STEM}.ped.gz",
        "7af77067fddb07814ac8eff457ccb4b35aeeae50ea7aef4dbccd022ad9392324",
    ),
    panel_fine.Pinned(
        CHAIN_NAME,
        "https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/" + CHAIN_NAME,
        "5dce497acbdaee42ba03e00726bec895e69c5f22a15b7f2522e87d04d852f9aa",
    ),
)
# A site not genotyped in more than this share of the cohort is left out.
MAX_MISSING = 0.05
_COMPLEMENT = str.maketrans("ACGT", "TGCA")
# Rows of cohort id, site id, contig, position, REF, flipped (0 or 1).
SHARED_TABLE = "shared_sites.tsv"
COHORT = "cohort"
SPLIT_SEED = 20261223
TEST_MAX = 200
TEST_SHARE = 0.45
MIN_PART = 100


def _plink2(args: Sequence[str], work: Path) -> None:
    closest._plink2(args, [(work, "/work", False)])  # pyright: ignore[reportPrivateUsage]


def fetch_cohort(
    source: Path, *, opener: panel_fine.Opener = panel_fine.open_url
) -> dict[str, Path]:
    """The files of `PINS` in `source` (name -> path), as `panel_fine.fetch` gets them."""
    try:
        return panel_fine.fetch(source, opener=opener, pins=PINS)
    except panel_fine.PinMismatch as e:
        raise ValueError(
            f"{e}; the cohort's cleaning was done on the pinned files only and must be run"
            " again before a pin may change"
        ) from e


def read_frequencies(afreq: Path) -> dict[str, tuple[str, str]]:
    """plink2's `.afreq`: variant id -> (REF, ALT)."""
    rows = [line.split("\t") for line in afreq.read_text().splitlines()]
    head = [c.lstrip("#") for c in rows[0]]
    ref, alt, vid = head.index("REF"), head.index("ALT"), head.index("ID")
    return {r[vid]: (r[ref], r[alt]) for r in rows[1:]}


def read_missing(vmiss: Path) -> dict[str, float]:
    """plink2's `.vmiss`: variant id -> share of the cohort not genotyped."""
    rows = [line.split("\t") for line in vmiss.read_text().splitlines()]
    head = [c.lstrip("#") for c in rows[0]]
    vid, rate = head.index("ID"), head.index("F_MISS")
    return {r[vid]: float(r[rate]) for r in rows[1:]}


def compare(
    cohort: dict[str, tuple[str, str]],
    lifted: dict[str, tuple[str, int, str]],
    panel: dict[tuple[str, int], panel_fine.Site],
    missing: dict[str, float],
) -> tuple[list[tuple[str, panel_fine.Site, bool]], Counter[str]]:
    """The sites the cohort shares with the panel as (cohort id, the panel's site, whether
    the cohort's alleles are the complement of the panel's), and the sites lost per cause.
    `lifted`: the cohort's variant id -> (GRCh38 contig, position, strand of the lift)."""
    lost = Counter[str]()
    kept: list[tuple[str, panel_fine.Site, bool]] = []
    for vid, (contig, pos, strand) in lifted.items():
        site = panel.get((contig, pos))
        if site is None:
            lost["not a site of the reference"] += 1
            continue
        ref, alt = cohort.get(vid, (".", "."))
        if alt == "." or ref == ".":
            lost["not variable in the cohort"] += 1
            continue
        if missing.get(vid, 1.0) > MAX_MISSING:
            lost[f"missing in more than {MAX_MISSING:.0%} of the cohort"] += 1
            continue
        alleles = {ref, alt}
        flipped = {a.translate(_COMPLEMENT) for a in alleles}
        # The array's strand and the lift's are separate questions: either orientation of
        # a non-palindromic pair names the reference's two alleles.
        if {site.ref, site.alt} not in (alleles, flipped):
            lost["alleles differ"] += 1
            continue
        kept.append((vid, site, {site.ref, site.alt} != alleles))
    return kept, lost


def lift_cohort_map(
    map_file: Path, chain: Path
) -> tuple[dict[str, tuple[str, int, str]], Counter[str]]:
    """The cohort's autosomal sites on GRCh38: variant id -> (contig, position, strand).
    Sites that do not lift once, or leave the autosomes, or share a position are dropped
    and counted."""
    lifter = LiftOver(str(chain), use_web=False, write_cache=False)
    dropped = Counter[str]()
    seen = Counter[tuple[str, int]]()
    out: dict[str, tuple[str, int, str]] = {}
    with gzip.open(map_file, "rt") as handle:
        for line in handle:
            chrom, vid, _cm, pos = line.split()[:4]
            hits = lifter.convert_coordinate(f"chr{chrom}", int(pos) - 1) or []
            if len(hits) != 1:
                dropped["unmapped or multiply mapped"] += 1
                continue
            target, zero_based, strand, _score = hits[0]
            if not panel_fine._autosome(target):  # pyright: ignore[reportPrivateUsage]
                dropped["maps off the autosomes"] += 1
                continue
            out[vid] = (target, zero_based + 1, strand)
            seen[(target, zero_based + 1)] += 1
    shared = [v for v, (c, p, _) in out.items() if seen[(c, p)] > 1]
    for v in shared:
        del out[v]
    if shared:
        dropped["shared position"] = len(shared)
    return out, dropped


def shared_sites(
    lab: Path, source: Mapping[str, Path], work: Path
) -> dict[str, object]:
    """Compare the cohort (`source`, from `fetch_cohort`) with the sites of `lab`'s panel
    before pruning. Writes `work/shared_sites.txt` (the shared sites' ids, one per line),
    `work/shared_sites.tsv` (`SHARED_TABLE`) and the cohort as `work/gse.{pgen,pvar,psam}`;
    returns the number shared and the cohort's sites lost per cause."""
    reference = build_fine.reference_dir(lab) / "source"
    sites, _ = panel_fine.lift_sites(
        reference / f"{panel_fine.PACKAGE}.bim",
        reference / panel_fine.CHAIN_NAME,
        grch38_fasta(lab),
    )
    panel = {(s.chrom, s.pos): s for s in sites}
    lifted, dropped = lift_cohort_map(source[f"{STEM}.map.gz"], source[CHAIN_NAME])
    for ext in ("ped", "map"):
        with (
            gzip.open(source[f"{STEM}.{ext}.gz"], "rb") as src,
            (work / f"gse.{ext}").open("wb") as out,
        ):
            shutil.copyfileobj(src, out)
    _plink2(
        ["--pedmap", "/work/gse", "--freq", "--missing", "variant-only",
         "--make-pgen", "--out", "/work/gse"],
        work,
    )  # fmt: skip
    (work / "gse.ped").unlink()
    kept, lost = compare(
        read_frequencies(work / "gse.afreq"),
        lifted,
        panel,
        read_missing(work / "gse.vmiss"),
    )
    (work / "shared_sites.txt").write_text("".join(f"{s.id}\n" for _, s, _ in kept))
    (work / SHARED_TABLE).write_text(
        "".join(
            f"{v}\t{s.id}\t{s.chrom}\t{s.pos}\t{s.ref}\t{int(f)}\n" for v, s, f in kept
        )
    )
    return {"shared_before_pruning": len(kept), "lost": dict(dropped + lost)}


def write_cohort(ref: Path, work: Path) -> Path:
    """`work/cohort.{bed,bim,fam}`: the cohort (`shared_sites` wrote it in `work`) at the
    sites of the reference in `ref`, as that reference writes them (GRCh38 ids and
    positions, A2 the FASTA's base), its alleles complemented where the array read the other
    strand."""
    ref_ids = {
        line.split("\t")[1] for line in (ref / "pruned.bim").read_text().splitlines()
    }
    rows = [
        line.split("\t")
        for line in (work / SHARED_TABLE).read_text().splitlines()
        if line.split("\t")[1] in ref_ids
    ]
    (work / "keep_rs.txt").write_text("".join(f"{r[0]}\n" for r in rows))
    (work / "rename.txt").write_text("".join(f"{r[0]}\t{r[1]}\n" for r in rows))
    (work / "chr.txt").write_text(
        "".join(f"{r[1]}\t{r[2].removeprefix('chr')}\n" for r in rows)
    )
    (work / "pos.txt").write_text("".join(f"{r[1]}\t{r[3]}\n" for r in rows))
    (work / "ref.txt").write_text("".join(f"{r[1]}\t{r[4]}\n" for r in rows))
    steps = (
        ["--pfile", "/work/gse", "--extract", "/work/keep_rs.txt", "--make-pgen", "--out", "/work/c1"],
        ["--pfile", "/work/c1", "--update-name", "/work/rename.txt", "--make-pgen", "--out", "/work/c2"],
        ["--pfile", "/work/c2", "--update-chr", "/work/chr.txt", "2", "1",
         "--update-map", "/work/pos.txt", "2", "1", "--sort-vars", "--make-pgen", "--out", "/work/c3"],
        ["--pfile", "/work/c3", "--update-alleles", "/work/flip.txt", "--make-pgen", "--out", "/work/c4"],
        ["--pfile", "/work/c4", "--ref-allele", "/work/ref.txt", "2", "1",
         "--make-bed", "--out", f"/work/{COHORT}"],
    )  # fmt: skip
    for step in steps:
        if step[-1] == "/work/c4":
            _write_complements(
                work / "c3.pvar", {r[1] for r in rows if r[5] == "1"}, work / "flip.txt"
            )
        _plink2(step, work)
    _assert_alleles(ref / "pruned.bim", work / f"{COHORT}.bim")
    return work / f"{COHORT}.bed"


def _assert_alleles(ref_bim: Path, cohort_bim: Path) -> None:
    """`ValueError` unless the cohort's bim has every site of the reference's with the same
    two allele columns: the genotypes are joined by site id alone, so a site whose alleles
    plink2 left the other way round would be read inverted."""
    theirs = {
        f[1]: f[4:6]
        for line in cohort_bim.read_text().splitlines()
        if (f := line.split())
    }
    ours = [line.split() for line in ref_bim.read_text().splitlines()]
    differ = sum(theirs.get(f[1]) != f[4:6] for f in ours)
    if differ:
        raise ValueError(
            f"the cohort's alleles differ from the reference's at {differ} of"
            f" {len(ours)} sites"
        )


def _write_complements(pvar: Path, ids: set[str], out: Path) -> None:
    """plink2's `--update-alleles` lines (id, REF, ALT, new REF, new ALT) that rename each
    of `ids`' alleles to the other strand's (plink2 2.00a5 has no `--flip`)."""
    lines = []
    for row in pvar.read_text().splitlines():
        if row.startswith("#"):
            continue
        _chrom, _pos, vid, ref, alt = row.split("\t")[:5]
        if vid in ids:
            c = _COMPLEMENT
            lines.append(
                f"{vid}\t{ref}\t{alt}\t{ref.translate(c)}\t{alt.translate(c)}\n"
            )
    out.write_text("".join(lines))


def split(
    people: Sequence[str], seed: int = SPLIT_SEED
) -> tuple[list[str], list[str]] | None:
    """(reference part, test part) of the cohort: the test part is
    min(`TEST_MAX`, floor(`TEST_SHARE` of them)) people drawn by `seed`; None when either
    part would be under `MIN_PART`."""
    ordered = sorted(people)
    n_test = min(TEST_MAX, int(TEST_SHARE * len(ordered)))
    if n_test < MIN_PART or len(ordered) - n_test < MIN_PART:
        return None
    test = set(random.Random(seed).sample(ordered, n_test))
    return [p for p in ordered if p not in test], sorted(test)
