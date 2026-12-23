"""The extended reference: the cohort's reference part appended to the panel's people."""

from pathlib import Path

from genokeeper.ancestry import extended
from genokeeper.ancestry import fine_admixture as fa


def _bed(
    path: Path, names: list[str], ids: list[str], seed: int
) -> dict[str, list[int]]:
    data = {
        n: [(k * 7 + i * 3 + seed) % 3 for k in range(len(ids))]
        for i, n in enumerate(names)
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    bim = path.with_suffix(".src.bim")
    bim.write_text("".join(f"1\t{v}\t0\t{k + 1}\tA\tG\n" for k, v in enumerate(ids)))
    fa.write_bed(path, bim, data)
    bim.unlink()
    return data


def test_the_cohort_people_join_the_reference_at_the_reference_sites(
    tmp_path: Path,
) -> None:
    ids = [f"v{i}" for i in range(9)]
    ref = _bed(tmp_path / "ref" / "pruned.bed", ["p1", "p2", "p3"], ids, 0)
    # the cohort lists the same sites in another order
    order = list(reversed(range(9)))
    cohort_ids = [ids[i] for i in order]
    cohort = _bed(
        tmp_path / "gse" / "cohort.bed", ["c1", "c2", "c3", "c4", "c5"], cohort_ids, 1
    )
    rows = extended.merge_beds(
        tmp_path / "ref" / "pruned.bed",
        tmp_path / "gse" / "cohort.bed",
        ["c2", "c5"],
        tmp_path / "out" / "pruned.bed",
    )
    assert [i for _, i in rows] == ["p1", "p2", "p3", "c2", "c5"]
    assert {g for g, i in rows if i.startswith("c")} == {extended.GROUP}
    got = fa.read_dosages(tmp_path / "out" / "pruned.bed", 5, [0, 3, 4])
    assert got[0] == ref["p1"]
    assert got[3] == [cohort["c2"][order.index(i)] for i in range(9)]
    assert got[4] == [cohort["c5"][order.index(i)] for i in range(9)]
    assert (tmp_path / "out" / "pruned.bim").read_text() == (
        tmp_path / "ref" / "pruned.bim"
    ).read_text()
