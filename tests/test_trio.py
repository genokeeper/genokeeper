"""The trio's relatives in the fine reference (`genokeeper.ancestry.trio`), on a fixture
built here: three tiny benchmark VCFs and BEDs, and a plink2 stand-in."""

import gzip
from collections.abc import Sequence
from pathlib import Path

import pysam
import pytest

from genokeeper.ancestry import trio
from genokeeper.ancestry.trio import TrioMember

HEADER = (
    "##fileformat=VCFv4.2\n##contig=<ID=chr1,length=1000>\n"
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
)


def _member(tmp_path: Path, name: str, records: Sequence[str], bed: str) -> TrioMember:
    plain = tmp_path / f"{name}.vcf"
    plain.write_text(HEADER + "".join(r + "\n" for r in records))
    pysam.tabix_index(str(plain), preset="vcf", force=True)  # type: ignore[no-untyped-call]
    bed_path = tmp_path / f"{name}.bed"
    bed_path.write_text(bed)
    return TrioMember(name, Path(f"{plain}.gz"), bed_path)


def test_genotypes_by_record_and_region(tmp_path: Path) -> None:
    member = _member(
        tmp_path,
        "HG002",
        [
            "chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1",
            "chr1\t200\t.\tA\tG\t.\t.\t.\tGT\t1|1",
            "chr1\t300\t.\tA\tC\t.\t.\t.\tGT\t0/1",  # another alt than the site's
            "chr1\t400\t.\tAT\tA\t.\t.\t.\tGT\t0/1",  # a deletion with another REF
        ],
        "chr1\t0\t500\n",
    )
    sites = [
        ("chr1", 100, "A", "G"),
        ("chr1", 200, "A", "G"),
        ("chr1", 300, "A", "G"),
        ("chr1", 400, "A", "G"),
        ("chr1", 450, "A", "G"),  # no record, inside the benchmark
        ("chr1", 600, "A", "G"),  # no record, outside it
    ]
    assert trio.genotypes(member, sites) == [
        "0/1", "1/1", "./.", "./.", "0/0", "./.",
    ]  # fmt: skip


def test_related_reads_only_pairs_with_a_trio_member(tmp_path: Path) -> None:
    kin0 = tmp_path / "king.kin0"
    kin0.write_text(
        "#FID1\tIID1\tFID2\tIID2\tNSNP\tHETHET\tIBS0\tKINSHIP\n"
        "0\tHG002\tG\tX1\t100\t0.1\t0.0\t0.25\n"
        "0\tHG002\tG\tX2\t100\t0.1\t0.0\t0.04\n"
        "G\tX3\t0\tHG004\t100\t0.1\t0.0\t0.09\n"
        "0\tHG002\t0\tHG003\t100\t0.1\t0.0\t0.25\n"
    )
    assert trio.related(trio.read_kin0(kin0), ["HG002", "HG003", "HG004"]) == {
        "X1": 0.25,
        "X3": 0.09,
    }


def test_add_trio_appends_columns_and_checks_the_rows(tmp_path: Path) -> None:
    ref = tmp_path / "ref.vcf.gz"
    with gzip.open(ref, "wt") as f:
        f.write(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tK1\n"
            "1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/0\n1\t200\t.\tC\tT\t.\t.\t.\tGT\t0/1\n"
        )
    sites = [("chr1", 100, "A", "G"), ("chr1", 200, "C", "T")]
    out = trio.add_trio(ref, {"HG002": ["0/1", "./."]}, sites, tmp_path / "all.vcf.gz")
    with gzip.open(out, "rt") as f:
        lines = f.read().splitlines()
    assert lines[1].endswith("\tK1\tHG002")
    assert lines[2].endswith("\t0/0\t0/1") and lines[3].endswith("\t0/1\t./.")
    with pytest.raises(ValueError, match="not site"):
        trio.add_trio(
            ref, {"HG002": ["0/1", "./."]}, sites[::-1], tmp_path / "b.vcf.gz"
        )


def test_kinship_to_trio_exports_appends_and_reads_the_table(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    ref = tmp_path / "ref"
    ref.mkdir()
    (ref / "pruned.bim").write_text("1\tchr1:100:A:G\t0\t100\tG\tA\n")
    members = [
        _member(tmp_path, n, ["chr1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/1"], "chr1\t0\t500\n")
        for n in ("HG002", "HG003", "HG004")
    ]
    seen: list[list[str]] = []

    def fake(
        name: str,
        args: Sequence[str],
        *,
        mounts: Sequence[tuple[Path, str, bool]],
        **_: object,
    ) -> None:
        seen.append(list(args))
        scratch = next(h for h, t, _ in mounts if t == "/work")
        if "--export" in args:
            with gzip.open(scratch / "ref.vcf.gz", "wt") as f:
                f.write(
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tK1\n"
                    "1\t100\t.\tA\tG\t.\t.\t.\tGT\t0/0\n"
                )
        if "--make-king-table" in args:
            (scratch / "king.kin0").write_text(
                "#FID1\tIID1\tFID2\tIID2\tNSNP\tHETHET\tIBS0\tKINSHIP\n"
                "0\tHG003\t0\tK1\t1\t0\t0\t0.2\n"
                "0\tHG002\t0\tHG003\t1\t0\t0\t0.25\n"
                "0\tHG002\t0\tHG004\t1\t0\t0\t0.24\n"
                "0\tHG003\t0\tHG004\t1\t0\t0\t0.0\n"
            )

    monkeypatch.setattr(trio, "run_container", fake)
    found, rates, own = trio.kinship_to_trio(ref / "pruned.bed", members, work=tmp_path)
    assert found == {"K1": 0.2}
    assert own == {"HG002-HG003": 0.25, "HG002-HG004": 0.24, "HG003-HG004": 0.0}
    assert rates == {"HG002": 1.0, "HG003": 1.0, "HG004": 1.0}
    assert "--export" in seen[0] and "--make-king-table" in seen[1]
    assert not list(tmp_path.glob(".trio-*"))


def test_a_table_that_cannot_see_the_trio_is_refused() -> None:
    blind = [("HG002", "HG003", 0.0), ("HG002", "HG004", 0.24)]
    with pytest.raises(ValueError, match="parent and child"):
        trio.check_sees_itself(blind)
