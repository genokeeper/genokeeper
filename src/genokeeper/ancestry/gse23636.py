"""GSE23636's overlap with the fine reference: which of its 732,218 Affymetrix 6.0 sites
(hg18) are sites of the reference, with the same two alleles.

The cohort (471 Ashkenazi controls) is used for validation only, never as reference. This
module answers the question that comes first: how many sites the two share once both are on
GRCh38 and the alleles agree. The sites it keeps are written one id per line
(`chr1:817186:G:A`, `panel_fine.Site.id`) for `build-fine-panel --only-sites`. Public data
from GEO; plink2 (pgsc_calc's image, offline) reads the genotype file.
"""

import argparse
import gzip
import json
import shutil
import sys
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

from pyliftover import LiftOver

from genokeeper.ancestry import build_fine, panel_fine
from genokeeper.config import grch38_fasta, load_paths
from genokeeper.containers import PLATFORMS, run_container
from genokeeper.typing_files import LABEL

_GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE23nnn/GSE23636/suppl/"
STEM = "GSE23636_AJ_471_732k"
CHAIN_NAME = "hg18ToHg38.over.chain.gz"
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
# A site genotyped in fewer than this share of the cohort is left out.
MAX_MISSING = 0.05
_COMPLEMENT = str.maketrans("ACGT", "TGCA")
SHARED_TABLE = (
    "shared_sites.tsv"  # cohort id, site id, contig, position, REF, flipped (0 or 1)
)


def _plink2(args: Sequence[str], work: Path) -> None:
    run_container(
        "pgsc_plink2",
        ["plink2", *args],
        mounts=[(work, "/work", False)],
        platform=PLATFORMS["pgsc_plink2"],
        label=LABEL,
    )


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
    the cohort's alleles are the complement of the panel's), and the sites lost per cause. `lifted`: the
    cohort's variant id -> (GRCh38 contig, position, strand of the lift)."""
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


def overlap(lab: Path, work: Path) -> dict[str, object]:
    """Fetch GSE23636, compare it with the sites of the reference in `lab`'s source
    folder and write `work/shared_sites.txt`; the counts."""
    source = panel_fine.fetch(work / "source", pins=PINS)
    package = panel_fine.PACKAGE
    reference = lab / build_fine.FOLDER / "source"
    sites, _ = panel_fine.lift_sites(
        reference / f"{package}.bim",
        reference / panel_fine.CHAIN_NAME,
        grch38_fasta(lab),
    )
    panel = {(s.chrom, s.pos): s for s in sites}
    lifted, dropped = lift_cohort_map(source[f"{STEM}.map.gz"], source[CHAIN_NAME])
    ped = work / "gse.ped"
    with gzip.open(source[f"{STEM}.ped.gz"], "rb") as src, ped.open("wb") as out:
        shutil.copyfileobj(src, out)
    with gzip.open(source[f"{STEM}.map.gz"], "rb") as src:
        (work / "gse.map").write_bytes(src.read())
    # The cohort's ids are its rs numbers; every other file of plink2 stays in `work`.
    _plink2(
        [
            "--pedmap",
            "/work/gse",
            "--freq",
            "--missing",
            "variant-only",
            "--make-pgen",
            "--out",
            "/work/gse",
        ],
        work,
    )
    ped.unlink()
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
    pruned = lab / build_fine.FOLDER / "pruned.bim"
    inside = None
    if pruned.is_file():
        ids = {line.split("\t")[1] for line in pruned.read_text().splitlines()}
        inside = len(ids & {s.id for _, s, _ in kept})
    return {
        "cohort sites lifted": len(lifted),
        "cohort sites dropped": dict(dropped),
        "reference sites (lifted, before pruning)": len(sites),
        "shared with the same alleles": len(kept),
        "lost": dict(lost),
        "of the reference's pruned sites, shared": inside,
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="GSE23636's overlap with the fine reference"
    )
    parser.add_argument(
        "work", type=Path, help="folder for the downloads and the outputs"
    )
    args = parser.parse_args(argv)
    args.work.mkdir(parents=True, exist_ok=True)
    print(json.dumps(overlap(load_paths().lab, args.work), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
