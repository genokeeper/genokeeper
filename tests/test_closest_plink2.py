"""The closest step's plink2 path, run for real on an invented reference and person: the
variant ids, contig names and allele order the reference and the person's bed must share.
Skipped when Docker or plink2's pinned image is absent (these tests need no network)."""

import random
import shutil
import subprocess
from pathlib import Path

import pytest

from genokeeper.ancestry import closest
from genokeeper.ancestry.admixture import to_bed
from genokeeper.containers import IMAGES, PLATFORMS, run_container


def _image_present() -> bool:
    if shutil.which("docker") is None:
        return False
    found = subprocess.run(
        ["docker", "image", "inspect", IMAGES["pgsc_plink2"]],
        capture_output=True,
        check=False,
    )
    return found.returncode == 0


pytestmark = pytest.mark.skipif(
    not _image_present(), reason="docker or plink2's pinned image is not available"
)

SITES = 120
GROUPS = ("North", "South", "East")
PER_GROUP = 20  # plink2 wants at least 50 samples for allele frequencies


def _vcf(path: Path, people: dict[str, list[int]]) -> Path:
    """An invented VCF: contig `chr1`, REF A, ALT G, one column per person."""
    lines = [
        "##fileformat=VCFv4.2",
        f"##contig=<ID=chr1,length={SITES * 1_000_000 + 1_000_000}>",
    ]
    lines.append('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    lines.append(
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(people)
    )
    gt = {0: "0/0", 1: "0/1", 2: "1/1"}
    for site in range(SITES):
        row = [gt[g[site]] for g in people.values()]
        lines.append(
            f"chr1\t{1_000_000 * (site + 1)}\t.\tA\tG\t.\t.\t.\tGT\t" + "\t".join(row)
        )
    path.write_text("\n".join(lines) + "\n")
    return path


def _genotypes(rng: random.Random, freqs: list[float]) -> list[int]:
    return [sum(rng.random() < f for _ in range(2)) for f in freqs]


def test_the_person_projects_onto_the_reference_it_shares_ids_with(
    tmp_path: Path,
) -> None:
    rng = random.Random(7)
    base = [rng.uniform(0.1, 0.9) for _ in range(SITES)]
    freqs = {
        g: [min(0.95, max(0.05, b + rng.uniform(-0.3, 0.3))) for b in base]
        for g in GROUPS
    }
    people = {
        f"{g}{k}": _genotypes(rng, freqs[g]) for g in GROUPS for k in range(PER_GROUP)
    }
    (tmp_path / "ref").mkdir()
    ref_vcf = _vcf(tmp_path / "ref" / "ref.vcf", people)
    run_container(
        "pgsc_plink2",
        [
            "plink2", "--vcf", "/in/ref.vcf", "--output-chr", "chr26",
            "--set-all-var-ids", "@:#:$r:$a", "--make-bed", "--out", "/out/pruned",
        ],
        mounts=[(ref_vcf.parent, "/in", True), (tmp_path / "ref", "/out", False)],
        platform=PLATFORMS["pgsc_plink2"],
        label="test",
    )  # fmt: skip
    ref = tmp_path / "ref"
    ref_ids = [
        line.split()[1] for line in (ref / "pruned.bim").read_text().splitlines()
    ]
    assert ref_ids[0] == "chr1:1000000:A:G"  # the reference's ids carry `chr`
    (ref / "pruned.fam").write_text(
        "".join(f"{name.rstrip('0123456789')} {name} 0 0 0 -9\n" for name in people)
    )
    closest.write_reference(ref)

    person = _genotypes(rng, freqs["East"])
    (tmp_path / "t").mkdir()
    target = _vcf(tmp_path / "t" / "target.vcf", {"me": person})
    bed = to_bed(target, tmp_path / "bed" / "target.bed", output_chr="chr26")
    bim = [line.split() for line in bed.with_suffix(".bim").read_text().splitlines()]
    assert [row[1] for row in bim] == ref_ids  # same ids, same order
    assert {row[4] for row in bim} == {"G"} and {row[5] for row in bim} == {
        "A"
    }  # A1 is ALT

    found = closest.project_person(bed, ref, tmp_path / "proj")
    distances: dict[str, float] = found["distances"]  # type: ignore[assignment]
    assert min(distances, key=distances.__getitem__) == "East"
    assert found["sites"] == SITES and found["repeat_spread"] >= 0  # type: ignore[operator]


def test_without_chr26_the_ids_do_not_match_the_reference(tmp_path: Path) -> None:
    """The defect this guards: plink2's default writes `1:1000000:A:G`, not `chr1:1000000:A:G`."""
    (tmp_path / "t").mkdir()
    target = _vcf(tmp_path / "t" / "target.vcf", {"me": [1] * SITES})
    bed = to_bed(target, tmp_path / "bed" / "target.bed")
    first = bed.with_suffix(".bim").read_text().splitlines()[0].split()[1]
    assert first == "1:1000000:A:G"
