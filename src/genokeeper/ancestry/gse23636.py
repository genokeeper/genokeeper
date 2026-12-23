"""GSE23636's overlap with the fine reference: which of its 732,218 Affymetrix 6.0 sites
(hg18) are sites of the reference, with the same two alleles.

The cohort (471 Ashkenazi controls) is split: after cleaning (`prepare`), a reference part
joins the Ashkenazi label of an extended model and a test part is held out and only projected.
The split (seed 20261223; test = min(200, 45% of the cleaned cohort), each part at least 100)
and the pass rule below were fixed on 2026-12-23, before any held-out individual was
projected:

- the extended model's closest-group half is judged by the production rule unchanged (a factor
  kept out of fold, with at least 30 claims and at most 5% of them wrong); it never replaces
  the main model's closest-group half, which stays on the main model's own sites;
- its percentage half (an Ashkenazi row) is shown only if the label recovers at least 0.8 of
  its own share at 15 or more held-out individuals (`recoverable`) and the mixture test's
  ranges hold the true share in at least 85% of donor cases, as for every other label;
- nothing is tuned after the test part has been seen.

This module answers the question that comes first: how many sites the two share once both are on
GRCh38 and the alleles agree. The sites it keeps are written one id per line
(`chr1:817186:G:A`, `panel_fine.Site.id`) for `build-fine-panel --only-sites`. Public data
from GEO; plink2 (pgsc_calc's image, offline) reads the genotype file.
"""

import argparse
import gzip
import json
import random
import shutil
import sys
from collections import Counter
from collections.abc import Sequence
from pathlib import Path

from pyliftover import LiftOver

from genokeeper.ancestry import build_fine, panel_fine, trio
from genokeeper.ancestry import fine_admixture as fa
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


# --- the cohort at a reference's sites, its cleaning and the split --------------------------

MIN_CALL_RATE = 0.97
SPLIT_SEED = 20261223
TEST_MAX = 200
TEST_SHARE = 0.45
MIN_PART = 100
PANEL_GROUP = "Jew_Ashkenazi.HO"
COHORT = "cohort"


def _read_table(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().splitlines()
    head = [c.lstrip("#") for c in lines[0].split()]
    return [dict(zip(head, line.split())) for line in lines[1:]]


def write_cohort(lab: Path, work: Path) -> Path:
    """`work/cohort.{bed,bim,fam}`: the cohort at the sites of `lab`'s (pruned) reference, as
    that reference writes them (GRCh38 ids and positions, A2 the FASTA's base), the
    cohort's alleles complemented where `overlap` found the other strand."""
    ref_ids = {
        line.split("\t")[1]
        for line in (lab / build_fine.FOLDER / "pruned.bim").read_text().splitlines()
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
    return work / f"{COHORT}.bed"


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


def drop_one_of_each_pair(
    pairs: Sequence[tuple[str, str, float]],
    call_rate: dict[str, float],
    threshold: float,
) -> set[str]:
    """One person of every pair above `threshold`, the one with the lower call rate (then
    the later id), and never a person already dropped."""
    gone: set[str] = set()
    for a, b, kinship in sorted(pairs, key=lambda p: (-p[2], p[0], p[1])):
        if kinship <= threshold or a in gone or b in gone:
            continue
        gone.add(min((a, b), key=lambda i: (call_rate[i], i)))
    return gone


def split(
    people: Sequence[str], seed: int = SPLIT_SEED
) -> tuple[list[str], list[str]] | None:
    """(reference part, test part) of the cleaned cohort: the test part is
    min(`TEST_MAX`, floor(`TEST_SHARE` of them)) people drawn by `seed`; None when either
    part would be under `MIN_PART`."""
    ordered = sorted(people)
    n_test = min(TEST_MAX, int(TEST_SHARE * len(ordered)))
    if n_test < MIN_PART or len(ordered) - n_test < MIN_PART:
        return None
    test = set(random.Random(seed).sample(ordered, n_test))
    return [p for p in ordered if p not in test], sorted(test)


def prepare(lab: Path, work: Path) -> dict[str, object]:
    """Clean the cohort and split it, from `work`'s `overlap` files and `lab`'s reference;
    writes `work/split.json` (ids; keep it out of any report) and returns the counts. A
    person is dropped for a call rate under `MIN_CALL_RATE` at the reference's sites, for
    being one of a pair above KING's `trio.KINSHIP` inside the cohort, and for kinship above
    `trio.FIRST_DEGREE` to a panel individual of `PANEL_GROUP` or to a GIAB trio member."""
    bed = write_cohort(lab, work)
    _plink2(
        ["--bfile", f"/work/{COHORT}", "--missing", "sample-only", "--out", "/work/cm"],
        work,
    )
    rates = {r["IID"]: 1.0 - float(r["F_MISS"]) for r in _read_table(work / "cm.smiss")}
    _plink2(
        ["--bfile", f"/work/{COHORT}", "--make-king-table", "--king-table-filter",
         str(trio.KINSHIP), "--out", "/work/king"],
        work,
    )  # fmt: skip
    inside = trio.read_kin0(work / "king.kin0")
    # The panel's own people of the group, at the same sites, in one bed with the cohort.
    reference = lab / build_fine.FOLDER
    cohort_fam = [
        line.split()[1] for line in (work / f"{COHORT}.fam").read_text().splitlines()
    ]
    cohort_ids = [
        line.split("\t")[1]
        for line in (work / f"{COHORT}.bim").read_text().splitlines()
    ]
    panel_site = {
        line.split("\t")[1]: n
        for n, line in enumerate((reference / "pruned.bim").read_text().splitlines())
    }
    panel_fam = [
        line.split() for line in (reference / "pruned.fam").read_text().splitlines()
    ]
    rows_of_group = [n for n, f in enumerate(panel_fam) if f[0] == PANEL_GROUP]
    members = [panel_fam[n] for n in rows_of_group]
    group = fa.read_dosages(reference / "pruned.bed", len(panel_fam), rows_of_group)
    cohort_dosages = fa.read_dosages(bed, len(cohort_fam), list(range(len(cohort_fam))))
    together: dict[str, fa.Dosages] = {
        cohort_fam[n]: cohort_dosages[n] for n in range(len(cohort_fam))
    }
    for n in rows_of_group:
        together[panel_fam[n][1]] = [group[n][panel_site[i]] for i in cohort_ids]
    fa.write_bed(work / "both.bed", work / f"{COHORT}.bim", together)
    _plink2(
        ["--bfile", "/work/both", "--make-king-table", "--king-table-filter",
         str(trio.KINSHIP), "--out", "/work/kingboth"],
        work,
    )  # fmt: skip
    panel_ids = {m[1] for m in members}
    across = [
        (a, b, k)
        for a, b, k in trio.read_kin0(work / "kingboth.kin0")
        if (a in panel_ids) != (b in panel_ids)
    ]
    related_to_group = {
        (b if a in panel_ids else a) for a, b, k in across if k > trio.FIRST_DEGREE
    }
    members_trio = trio.trio_members(lab)
    if all(m.vcf.is_file() and m.bed.is_file() for m in members_trio):
        related_to_trio = set(trio.kinship_to_trio(bed, members_trio)[0])
        trio_check = "run"
    else:
        related_to_trio, trio_check = set(), "not run: no GIAB sets in the lab"
    low = {i for i, r in rates.items() if r < MIN_CALL_RATE}
    left = {i: r for i, r in rates.items() if i not in low}
    paired = drop_one_of_each_pair(
        [p for p in inside if p[0] in left and p[1] in left], rates, trio.KINSHIP
    )
    kept = sorted(set(left) - paired - related_to_group - related_to_trio)
    parts = split(kept)
    (work / "split.json").write_text(
        json.dumps(
            {
                "seed": SPLIT_SEED,
                "cleaned": kept,
                "parts": None
                if parts is None
                else {"reference": parts[0], "test": parts[1]},
            },
            indent=1,
        )
    )
    return {
        "cohort individuals": len(rates),
        "sites": len((work / f"{COHORT}.bim").read_text().splitlines()),
        "call rate under 0.97": len(low),
        "pairs above 0.0442 inside the cohort (before cleaning)": len(inside),
        "pairs above 0.177 inside the cohort": sum(
            k > trio.FIRST_DEGREE for _, _, k in inside
        ),
        "panel group individuals": len(members),
        "cohort-panel pairs above 0.0442": len(across),
        "cohort-panel pairs above 0.177": sum(
            k > trio.FIRST_DEGREE for _, _, k in across
        ),
        "dropped as one of a related pair": len(paired),
        "dropped as related to the panel group": len(related_to_group),
        "trio check": trio_check,
        "dropped as related to the trio": len(related_to_trio),
        "cleaned": len(kept),
        "split": None
        if parts is None
        else {"reference": len(parts[0]), "test": len(parts[1])},
        "seed": SPLIT_SEED,
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="GSE23636's overlap with the fine reference"
    )
    parser.add_argument(
        "work", type=Path, help="folder for the downloads and the outputs"
    )
    parser.add_argument(
        "--prepare",
        action="store_true",
        help="instead of the overlap: clean the cohort at the lab's reference sites and split it",
    )
    args = parser.parse_args(argv)
    args.work.mkdir(parents=True, exist_ok=True)
    lab = load_paths().lab
    done = prepare(lab, args.work) if args.prepare else overlap(lab, args.work)
    print(json.dumps(done, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
