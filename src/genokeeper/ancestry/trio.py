"""The GIAB trio against the fine reference: which reference individuals are related to
HG002, HG003 or HG004 (KING kinship above `KINSHIP`, third degree or closer).

The trio's genotypes at the reference's sites come from GIAB's public benchmark sets under
`<lab>/giab/` (NIST's files, not anyone's own data): at a site, a called variant's
genotype; a site inside the benchmark regions with no variant is homozygous reference;
anywhere else the genotype is missing. plink2 (pgsc_calc's image, offline) merges them with
the reference and writes the KING table for the pairs that include a trio member.

Adversary and anchor: the one this stops is a reference that holds a trio member's relative
(the calibration would then judge the trio against its own kin). Its anchor is the trio's
public benchmark genotypes and the reference's own genotypes, which neither a run nor a
user's data can move.
"""

import gzip
import tempfile
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import pysam

from genokeeper.calibrate import (
    BENCH_BED,
    HG004_BENCH_BED,
    HG004_TRUTH_VCF,
    TRUTH_VCF,
)
from genokeeper.calibrate.stage3 import HG002_BENCH_BED, HG002_TRUTH_VCF
from genokeeper.containers import PLATFORMS, run_container
from genokeeper.typing_files import LABEL

# KING's lower bound of third degree (kinship 0.0442; second degree starts at 0.0884, first at
# 0.177): Manichaikul et al. 2010, Bioinformatics 26:2867, the inference table.
KINSHIP = 0.0442
# KING's lower bound of first degree, and the trio's names.
FIRST_DEGREE = 0.177
TRIO = ("HG002", "HG003", "HG004")


@dataclass(frozen=True)
class TrioMember:
    """A trio member's id and its benchmark: the truth VCF and the confident-region BED."""

    sample: str
    vcf: Path
    bed: Path


def trio_members(lab: Path) -> list[TrioMember]:
    """HG002's v5.0q and HG003's and HG004's v4.2.1 benchmark sets in the lab."""
    giab = lab / "giab"
    return [
        TrioMember(
            "HG002",
            giab / "HG002-v5.0q-GRCh38" / HG002_TRUTH_VCF,
            giab / "HG002-v5.0q-GRCh38" / HG002_BENCH_BED,
        ),
        TrioMember(
            "HG003",
            giab / "HG003-v4.2.1-GRCh38" / TRUTH_VCF,
            giab / "HG003-v4.2.1-GRCh38" / BENCH_BED,
        ),
        TrioMember(
            "HG004",
            giab / "HG004-v4.2.1-GRCh38" / HG004_TRUTH_VCF,
            giab / "HG004-v4.2.1-GRCh38" / HG004_BENCH_BED,
        ),
    ]


def control_members(lab: Path) -> list[TrioMember]:
    """GIAB's HG001 (Utah, north-west European) and HG005 (Chinese) v4.2.1 GRCh38 benchmark
    sets, as published under `release/NA12878_HG001/NISTv4.2.1/GRCh38/` and
    `release/ChineseTrio/HG005_NA24631_son/NISTv4.2.1/GRCh38/` (the confident-region BED is
    `_benchmark.bed` there, there is no `_noinconsistent` one)."""
    giab = lab / "giab"
    return [
        TrioMember(
            name,
            giab
            / f"{name}-v4.2.1-GRCh38"
            / f"{name}_GRCh38_1_22_v4.2.1_benchmark.vcf.gz",
            giab / f"{name}-v4.2.1-GRCh38" / f"{name}_GRCh38_1_22_v4.2.1_benchmark.bed",
        )
        for name in ("HG001", "HG005")
    ]


Site = tuple[str, int, str, str]  # (chr<N>, position, REF, ALT)


def read_sites(bim: Path) -> list[Site]:
    """The reference's sites in its bim's order: plink2 wrote ALT as A1 and REF as A2."""
    sites = []
    for line in bim.read_text().splitlines():
        chrom, _id, _cm, pos, a1, a2 = line.split()
        sites.append((f"chr{chrom.removeprefix('chr')}", int(pos), a2, a1))
    return sites


def _regions(bed: Path) -> dict[str, tuple[list[int], list[int]]]:
    """The BED's intervals per contig as sorted starts and ends (0-based, half-open)."""
    spans: dict[str, list[tuple[int, int]]] = {}
    for line in bed.read_text().splitlines():
        fields = line.split("\t")
        if len(fields) >= 3:
            spans.setdefault(fields[0], []).append((int(fields[1]), int(fields[2])))
    return {
        c: ([s for s, _ in sorted(v)], [e for _, e in sorted(v)])
        for c, v in spans.items()
    }


def _inside(
    regions: dict[str, tuple[list[int], list[int]]], chrom: str, pos: int
) -> bool:
    import bisect

    starts, ends = regions.get(chrom, ([], []))
    i = bisect.bisect_right(starts, pos - 1) - 1
    return i >= 0 and pos - 1 < ends[i]


def genotypes(member: TrioMember, sites: Sequence[Site]) -> list[str]:
    """One VCF genotype per site: `0/0`, `0/1` or `1/1` as ALT copies, `./.` when the
    benchmark has no answer. A variant record at the position whose REF is the site's and
    whose called alleles are the site's REF and ALT only gives its genotype; a record with
    other alleles, or another REF, gives `./.`; no record inside the benchmark regions is
    `0/0`."""
    regions = _regions(member.bed)
    out = []
    with pysam.VariantFile(str(member.vcf)) as vcf:
        for chrom, pos, ref, alt in sites:
            records = [r for r in vcf.fetch(chrom, pos - 1, pos) if r.pos == pos]
            if not records:
                out.append("0/0" if _inside(regions, chrom, pos) else "./.")
                continue
            out.append(_dosage(records[0], ref, alt))
    return out


def _dosage(record: pysam.VariantRecord, ref: str, alt: str) -> str:
    sample = next(iter(record.samples.values()))
    alleles = [a for a in sample["GT"] if a is not None]
    if record.ref != ref or len(alleles) != 2 or len(sample["GT"]) != 2:
        return "./."
    names = [record.alleles[i] if record.alleles else None for i in alleles]
    if any(n not in (ref, alt) for n in names):
        return "./."
    return {0: "0/0", 1: "0/1", 2: "1/1"}[names.count(alt)]


def add_trio(
    reference_vcf: Path,
    columns: Mapping[str, Sequence[str]],
    sites: Sequence[Site],
    out: Path,
) -> Path:
    """`reference_vcf` (plink2's export of the reference, one row per `sites` entry, in its
    order) with one more genotype column per `columns` entry, gzipped to `out`. plink2's
    `--pmerge` of two filesets with the same sites and other individuals is not built yet
    (2.00a5), so the columns are appended here. `ValueError` for a row that is not its
    site."""
    with (
        gzip.open(reference_vcf, "rt") as src,
        gzip.open(out, "wt", compresslevel=1) as dst,
    ):
        row = 0
        for line in src:
            if line.startswith("##"):
                dst.write(line)
            elif line.startswith("#"):
                dst.write(line.rstrip("\n") + "".join(f"\t{n}" for n in columns) + "\n")
            else:
                fields = line.split("\t", 5)
                if (
                    f"chr{fields[0].removeprefix('chr')}",
                    int(fields[1]),
                    fields[3],
                    fields[4],
                ) != sites[row]:
                    raise ValueError(
                        f"{reference_vcf}: row {row} is not site {sites[row]}"
                    )
                added = "".join(f"\t{c[row]}" for c in columns.values())
                dst.write(line.rstrip("\n") + added + "\n")
                row += 1
    if row != len(sites):
        raise ValueError(f"{reference_vcf}: {row} rows for {len(sites)} sites")
    return out


def read_kin0(kin0: Path) -> list[tuple[str, str, float]]:
    """(IID1, IID2, KINSHIP) per row of a plink2 `.kin0` table."""
    lines = kin0.read_text().splitlines()
    header = lines[0].lstrip("#").split()
    i1, i2, k = (header.index(c) for c in ("IID1", "IID2", "KINSHIP"))
    return [(f[i1], f[i2], float(f[k])) for f in (line.split() for line in lines[1:])]


def related(
    rows: Sequence[tuple[str, str, float]], trio: Sequence[str]
) -> dict[str, float]:
    """The reference individuals (not trio members) whose kinship to a trio member in
    `rows` is above `KINSHIP`: id -> the highest kinship."""
    found: dict[str, float] = {}
    for a, b, kin in rows:
        if kin > KINSHIP and (a in trio) != (b in trio):
            other = b if a in trio else a
            found[other] = max(found.get(other, kin), kin)
    return found


def check_sees_itself(rows: Sequence[tuple[str, str, float]]) -> dict[str, float]:
    """The trio's own pairs in `rows` (`HG002-HG003`, `HG002-HG004`, `HG003-HG004`: kinship),
    and `ValueError` unless HG002's two parent-child pairs read as first degree
    (`FIRST_DEGREE`). A table that cannot see the trio's own kin could not see their
    relatives in the reference either: this is what stops a silent pass on genotypes that
    were never built."""
    pairs = {f"{a}-{b}": k for a, b, k in rows if a in TRIO and b in TRIO}
    pairs |= {f"{b}-{a}": k for a, b, k in rows if a in TRIO and b in TRIO}
    for parent in ("HG003", "HG004"):
        if pairs.get(f"HG002-{parent}", 0.0) < FIRST_DEGREE:
            raise ValueError(
                f"KING does not read HG002 and {parent} as parent and child: {pairs}"
            )
    return {
        k: v
        for k, v in pairs.items()
        if k in ("HG002-HG003", "HG002-HG004", "HG003-HG004")
    }


def kinship_to_trio(
    reference_bed: Path, members: Sequence[TrioMember], *, work: Path | None = None
) -> tuple[dict[str, float], dict[str, float], dict[str, float]]:
    """The reference individuals related to the trio (id -> kinship), each member's
    genotype call rate at the reference's sites and the trio's own kinships (`check_sees_itself`). The reference is read, not changed."""
    sites = read_sites(reference_bed.with_suffix(".bim"))
    columns = {m.sample: genotypes(m, sites) for m in members}
    rates = {n: sum(g != "./." for g in c) / max(len(c), 1) for n, c in columns.items()}
    with tempfile.TemporaryDirectory(dir=work, prefix=".trio-") as tmp:
        scratch = Path(tmp)
        names = list(columns)
        (scratch / "trio.txt").write_text("".join(f"0\t{n}\n" for n in names))
        mounts = [(reference_bed.parent, "/ref", True), (scratch, "/work", False)]

        def plink2(*args: str) -> None:
            run_container(
                "pgsc_plink2",
                ["plink2", *args],
                mounts=mounts,
                platform=PLATFORMS["pgsc_plink2"],
                label=LABEL,
            )

        plink2(
            "--bfile", f"/ref/{reference_bed.stem}", "--export", "vcf", "bgz",
            "id-paste=iid", "--out", "/work/ref",
        )  # fmt: skip
        add_trio(scratch / "ref.vcf.gz", columns, sites, scratch / "all.vcf.gz")
        plink2(
            "--vcf", "/work/all.vcf.gz", "--const-fid", "0", "--make-king-table",
            "--king-table-require", "/work/trio.txt", "--king-table-filter", str(KINSHIP),
            "--out", "/work/king",
        )  # fmt: skip
        kin0 = scratch / "king.kin0"
        rows = read_kin0(kin0)
        return related(rows, names), rates, check_sees_itself(rows)
