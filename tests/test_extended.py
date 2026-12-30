"""`ancestry.extended`: the second reference's build and its gate. The cohort, the panel and
the genotypes are made up here; plink2's calls are stand-ins that write the files it would."""

import gzip
import json
import statistics
from collections.abc import Callable, Sequence
from pathlib import Path

import pytest

from genokeeper.ancestry import build_fine, closest, extended, gse23636, panel_fine
from genokeeper.calibrate import ancestry_fine, tables
from genokeeper.tools import ToolFailed

Genotypes = dict[str, list[int]]  # person -> the bed's two-bit code per site


def _bed(path: Path, names: Sequence[str], ids: Sequence[str], seed: int) -> Genotypes:
    """A bed of made-up codes, its bim and its fam (family id `G`)."""
    data = {
        n: [(k * 7 + i * 3 + seed) % 4 for k in range(len(ids))]
        for i, n in enumerate(names)
    }
    path.parent.mkdir(parents=True, exist_ok=True)
    body = bytearray(b"\x6c\x1b\x01")
    for k in range(len(ids)):
        row = bytearray((len(names) + 3) // 4)
        for i, n in enumerate(names):
            row[i // 4] |= data[n][k] << (2 * (i % 4))
        body += row
    path.write_bytes(body)
    path.with_suffix(".bim").write_text(
        "".join(f"1\t{v}\t0\t{v.split(':')[1]}\tA\tG\n" for v in ids)
    )
    path.with_suffix(".fam").write_text(
        "".join(f"G\t{n}\t0\t0\t0\t-9\n" for n in names)
    )
    return data


def _read(bed: Path) -> Genotypes:
    people = [i for _, i in panel_fine.read_fam(bed.with_suffix(".fam"))]
    width, body = (len(people) + 3) // 4, bed.read_bytes()[3:]
    return {
        n: [
            body[v * width + i // 4] >> (2 * (i % 4)) & 3
            for v in range(len(body) // width)
        ]
        for i, n in enumerate(people)
    }


def test_the_cohort_people_join_the_reference_at_the_reference_sites(
    tmp_path: Path,
) -> None:
    ids = [f"chr1:{i}:G:A" for i in range(9)]
    ref = _bed(tmp_path / "ref" / "pruned.bed", ["p1", "p2", "p3"], ids, 0)
    # The cohort lists the same sites in the other order.
    cohort_bed = tmp_path / "gse" / "cohort.bed"
    cohort = _bed(cohort_bed, ["c1", "c2", "c3", "c4", "c5"], ids[::-1], 1)
    out = tmp_path / "out" / "pruned.bed"
    rows = extended.merge_beds(
        tmp_path / "ref" / "pruned.bed", cohort_bed, ["c2", "c5"], out
    )
    assert rows == [
        *(("G", p) for p in ("p1", "p2", "p3")),
        *((extended.GROUP, c) for c in ("c2", "c5")),
    ]
    assert panel_fine.read_fam(out.with_suffix(".fam")) == rows
    assert _read(out) == {
        **ref, "c2": cohort["c2"][::-1], "c5": cohort["c5"][::-1],
    }  # fmt: skip
    assert (
        out.with_suffix(".bim").read_text()
        == (tmp_path / "ref" / "pruned.bim").read_text()
    )


# --- the build ------------------------------------------------------------------------------

SITES = [panel_fine.Site(p, "chr1", p, "G", "A", "A", "G") for p in (10, 20, 30, 40)]
PRUNED = [s.id for s in SITES[:2]]  # the panel's pruning keeps these two


def _stub(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, people: Sequence[str]
) -> tuple[Path, dict[str, Genotypes], Callable[[], list[bool]]]:
    """A lab with main's reference and stand-ins for the download and plink2: the lab, the
    genotypes by bed, and whether a manifest was there at each projection."""
    lab = tmp_path / "lab"
    main = build_fine.reference_dir(lab)
    main.mkdir(parents=True)
    (main / build_fine.MANIFEST).write_text("{}")
    genotypes: dict[str, Genotypes] = {}
    manifest_there: list[bool] = []

    def fetch(folder: Path, **_kw: object) -> dict[str, Path]:
        folder.mkdir(parents=True, exist_ok=True)
        texts = {
            f"{gse23636.STEM}.map.gz": "".join(
                f"1 rs{s.pos} 0 {s.pos}\n" for s in SITES
            ),
            f"{gse23636.STEM}.ped.gz": "genotypes\n",
            gse23636.CHAIN_NAME: "chain 9 chr1 99 + 0 99 chr1 99 + 0 99 1\n99\n\n",
        }
        for name, text in texts.items():
            # A fixed stamp: a second download has the same bytes, whatever the clock says.
            (folder / name).write_bytes(gzip.compress(text.encode(), mtime=0))
        return {name: folder / name for name in texts}

    def panel(_lab: Path, *, only_sites: Path, out: Path, **_kw: object) -> Path:
        shared = only_sites.read_text().split()
        kept = [v for v in PRUNED if v in shared]
        genotypes["panel"] = _bed(out / "pruned.bed", ["p1", "p2"], kept, 0)
        return out / build_fine.MANIFEST

    def plink2(args: Sequence[str], work: Path) -> None:
        step = args[-1]
        if step == "/work/gse":
            # rs40 is not variable in the cohort; the others are shared.
            (work / "gse.afreq").write_text(
                "#CHROM\tID\tREF\tALT\n"
                + "".join(f"1\trs{p}\tG\tA\n" for p in (10, 20, 30))
                + "1\trs40\tG\t.\n"
            )
            (work / "gse.vmiss").write_text(
                "#CHROM\tID\tF_MISS\n" + "".join(f"1\trs{s.pos}\t0\n" for s in SITES)
            )
        elif step == "/work/c3":
            (work / "c3.pvar").write_text("#CHROM\tPOS\tID\tREF\tALT\n")
        elif step == "/work/cohort":
            ids = [
                r.split("\t")[1]
                for r in (work / "rename.txt").read_text().split("\n")
                if r
            ]
            genotypes["cohort"] = _bed(work / "cohort.bed", people, ids[::-1], 1)

    def project(bed: Path, _pca: Path, _out: Path) -> closest.Coordinates:
        manifest_there.append((bed.parent / extended.MANIFEST).exists())
        fam = panel_fine.read_fam(bed.with_suffix(".fam"))
        return {iid: [0.0] * closest.N_PC for _, iid in fam}

    monkeypatch.setattr(panel_fine, "fetch", fetch)
    monkeypatch.setattr(panel_fine, "lift_sites", lambda *_a: (SITES, None))
    monkeypatch.setattr(build_fine, "build_fine_panel", panel)
    monkeypatch.setattr(gse23636, "_plink2", plink2)
    monkeypatch.setattr(closest, "run_pca", lambda _bed, out: out.mkdir(exist_ok=True))

    def gate(ref: Path, work: Path) -> dict[str, object]:
        # Measured on the finished files, in a scratch folder of the reference's own.
        assert (ref / closest.CENTROIDS).is_file() and work.parent == ref
        manifest_there.append((ref / extended.MANIFEST).exists())
        return {"named": True}

    monkeypatch.setattr(closest, "project", project)
    monkeypatch.setattr(extended, "measure_gate", gate)
    return lab, genotypes, lambda: manifest_there


COHORT = [f"person{k:03d}" for k in range(230)]


def test_the_manifest_is_written_last_and_holds_no_id(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    lab, genotypes, manifest_there = _stub(tmp_path, monkeypatch, COHORT)
    path = extended.build(lab)
    ref = extended.reference_dir(lab)
    assert path == ref / extended.MANIFEST
    text = path.read_text()
    assert "person" not in text
    data = json.loads(text)
    digest = data.pop("ids_digest")
    assert data == {
        "gate": {"named": True},
        "gate_under": extended.gate_versions(),
        "cohort": {p.name: p.sha256 for p in gse23636.PINS},
        "sites": 2,
        "shared_before_pruning": 3,
        "lost": {"not variable in the cohort": 1},
        "reference_part": 127,
        "test_part": 103,
        "split_seed": 20261223,
        "main_manifest": (
            "44136fa355b3678a1146ad16f7e8649e94fb4fc21fe77e8310c060f61caaff8a"
        ),
    }
    # Every person of the cohort is in one part, with their own genotypes in site order.
    merged, held = _read(ref / "pruned.bed"), _read(extended.read_test(ref))
    assert set(merged) - {"p1", "p2"} | set(held) == set(COHORT)
    cohort = {n: codes[::-1] for n, codes in genotypes["cohort"].items()}
    assert held == {n: cohort[n] for n in held}
    assert merged == {
        **genotypes["panel"],
        **{n: cohort[n] for n in cohort if n not in held},
    }
    assert {p.name for p in ref.iterdir()} == {
        "source", "pca", "centroids.json", "split.json", "manifest.json",
        *(f"{stem}.{ext}" for stem in ("pruned", "test") for ext in ("bed", "bim", "fam")),
    }  # fmt: skip
    # A second build takes the finished one's manifest away before it touches a file.
    monkeypatch.setattr(gse23636, "_plink2", _renaming(gse23636._plink2))  # pyright: ignore[reportPrivateUsage]
    again = json.loads(extended.build(lab).read_text())
    assert again["ids_digest"] != digest
    assert manifest_there() == [False, False, False, False]
    assert extended.read_gate(lab) == {"named": True}


def _renaming(
    plink2: Callable[[Sequence[str], Path], None],
) -> Callable[[Sequence[str], Path], None]:
    """`plink2`, with one person of the cohort under another id."""

    def run(args: Sequence[str], work: Path) -> None:
        plink2(args, work)
        fam = work / "cohort.fam"
        if fam.exists():
            fam.write_text(fam.read_text().replace("person000", "personXXX"))

    return run


def test_a_test_part_person_in_the_reference_fails_the_build(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    lab, _, _ = _stub(tmp_path, monkeypatch, COHORT)
    monkeypatch.setattr(gse23636, "split", lambda _people: (COHORT[:120], COHORT[118:]))
    with pytest.raises(ValueError, match="2 people of the held-out part") as refused:
        extended.build(lab)
    assert "person" not in str(refused.value)
    assert _left(lab) == ["source"]
    assert (build_fine.reference_dir(lab) / build_fine.MANIFEST).is_file()


def _left(lab: Path) -> list[str]:
    return sorted(p.name for p in extended.reference_dir(lab).iterdir())


def test_a_failed_rebuild_keeps_the_downloads_and_the_earlier_reference(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    lab, _, _ = _stub(tmp_path, monkeypatch, COHORT)
    ref = extended.build(lab).parent
    # What a killed build left, with the cohort's genotypes unpacked in it.
    (ref / ".build-1").mkdir()
    before = {p: p.read_bytes() for p in ref.rglob("*") if p.is_file()}

    def interrupted(_ref: Path, _work: Path) -> dict[str, object]:
        raise KeyboardInterrupt

    with monkeypatch.context() as m:
        m.setattr(extended, "measure_gate", interrupted)
        with pytest.raises(KeyboardInterrupt):
            extended.build(lab)
    assert {p: p.read_bytes() for p in ref.rglob("*") if p.is_file()} == before
    assert extended.read_gate(lab) == {"named": True}
    extended.build(lab)  # over the earlier one
    assert not list(ref.glob(".*"))


def test_a_failed_fetch_leaves_no_reference(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    lab, _, _ = _stub(tmp_path, monkeypatch, COHORT)

    def cut_short(folder: Path, **_kw: object) -> dict[str, Path]:
        folder.mkdir(parents=True)
        (folder / "half").write_text("x")
        raise OSError("disk full")

    monkeypatch.setattr(panel_fine, "fetch", cut_short)
    with pytest.raises(OSError, match="disk full"):
        extended.build(lab)
    assert _left(lab) == ["source"]
    assert (build_fine.reference_dir(lab) / build_fine.MANIFEST).is_file()


def test_a_gate_that_cannot_be_measured_costs_the_second_reference_alone(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The main reference and its calibration table are as they were, and the table is
    still current: the gate is no part of it."""
    lab, _, _ = _stub(tmp_path, monkeypatch, COHORT)
    main = build_fine.reference_dir(lab) / build_fine.MANIFEST
    measured = ancestry_fine.versions(lab)
    tables.write_table(lab, ancestry_fine.NAME, lambda _staging: None, measured)

    def broken(_ref: Path, _work: Path) -> dict[str, object]:
        raise ToolFailed(137, ["plink2"])

    monkeypatch.setattr(extended, "measure_gate", broken)
    with pytest.raises(ToolFailed):
        extended.build(lab)
    assert _left(lab) == ["source"] and extended.read_gate(lab) is None
    assert main.read_text() == "{}" and ancestry_fine.versions(lab) == measured
    assert isinstance(tables.open_table(lab, ancestry_fine.NAME), tables.Current)


# --- the gate -------------------------------------------------------------------------------


def test_wilson_lower_end_at_the_designs_numbers() -> None:
    assert extended.wilson_low(200, 200) == pytest.approx(200 / (200 + 1.96**2))
    assert round(extended.wilson_low(200, 200), 4) == 0.9812
    assert round(extended.wilson_low(180, 200), 4) == 0.8506
    assert extended.wilson_low(0, 0) == 0.0


def test_batch_distance_is_in_held_out_standard_deviations() -> None:
    held = [[float(k % 2)] * 10 for k in range(10)]  # mean 0.5, sd 0.527
    panel = [[0.5 + 0.527046] * 10] * 3
    d = extended.batch_distances(panel, held)
    assert len(d) == 10 and d[0] == pytest.approx(1.0, abs=1e-4)
    assert extended.batch_distances([[0.5] * 10], held) == [0.0] * 10


def test_inflation_is_the_median_chi_square_over_its_expectation() -> None:
    same = [[0, 1, 2], [2, 1, 0]]
    assert extended.inflation(same, same) == 0.0
    # panel all 2, part all 0: p1 = 1, p2 = 0, p = 0.5, chi2 = 1 / (0.25 * (1/4 + 1/4)) = 8
    assert extended.inflation([[2, 2], [2, 2]], [[0, 0], [0, 0]]) == pytest.approx(
        8 / extended.CHI2_MEDIAN
    )
    # a missing call is left out, and a site with no variation is skipped
    assert extended.inflation([[2, None, 0]], [[0, 0, 0]]) == pytest.approx(
        (1.0 / (0.25 * (1 / 2 + 1 / 2))) / extended.CHI2_MEDIAN
    )


OWN = [f"own{k}" for k in range(5)]  # the panel's own people of the group
PART = [f"part{k}" for k in range(6)]  # the cohort's reference part
FAR = [f"far{k}" for k in range(5)]
DOSAGE = (2, None, 1, 0)  # by the bed's two-bit code


def _held(near: int, people: int) -> list[list[float]]:
    """Held-out coordinates: `near` people around the group's centre, the rest on `Far`'s."""
    rows = [[1.0 if k % 2 else -1.0] * closest.N_PC for k in range(people)]
    for row in rows[near:]:
        row[0] = 50.0
    return rows


def _gate(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    held: Sequence[Sequence[float]],
    *,
    shift: float = 0.0,
    lam: float = 1.0,
) -> dict[str, object]:
    """`measure_gate` over a made-up second reference whose held-out part projects to `held`.
    The panel's own people sit on the held-out mean, moved by `shift` held-out standard
    deviations on one component; the allele-frequency inflation is `lam`."""
    ref = tmp_path / "ref"
    ids = [f"chr1:{i}:G:A" for i in range(6)]
    people = [*OWN, *PART, *FAR]
    codes = _bed(ref / "pruned.bed", people, ids, 0)
    (ref / "pruned.fam").write_text(
        "".join(
            f"{'Far' if n in FAR else extended.GROUP}\t{n}\t0\t0\t0\t-9\n"
            for n in people
        )
    )
    names = [f"t{k}" for k in range(len(held))]
    _bed(extended.read_test(ref), names, ids, 1)
    (ref / extended.SPLIT).write_text(json.dumps({"reference": PART, "test": names}))
    rest = [0.0] * (closest.N_PC - 1)
    (ref / closest.CENTROIDS).write_text(
        json.dumps(
            {
                extended.GROUP: {"n": 11, "center": [0.0, *rest], "spread": 2.0},
                "Far": {"n": 5, "center": [50.0, *rest], "spread": 1.0},
            }
        )
    )
    own_at = [statistics.fmean(col) for col in zip(*held, strict=True)]
    own_at[3] += shift * statistics.stdev(row[3] for row in held)
    asked: list[object] = []

    def project(bed: Path, pca: Path, _out: Path) -> closest.Coordinates:
        assert pca == ref / closest.PCA_DIR
        if bed == extended.read_test(ref):
            return {n: list(x) for n, x in zip(names, held, strict=True)}
        return {n: own_at for n in people}

    def inflation(panel: object, part: object) -> float:
        asked.append((panel, part))
        return lam

    monkeypatch.setattr(closest, "project", project)
    monkeypatch.setattr(extended, "inflation", inflation)
    monkeypatch.setattr(
        extended,
        "fold_counts",
        lambda _ref, _work: {
            extended.GROUP: [9, 11],
            "Far": [1, 5],
            "Farther": [0, 30],
        },
    )
    gate = extended.measure_gate(ref, tmp_path / "work")
    # The frequencies compared are the panel's own people's and the reference part's.
    assert asked == [
        tuple([[DOSAGE[c] for c in codes[n]] for n in part] for part in (OWN, PART))
    ]
    return gate


def test_the_gate_needs_all_three(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    def gate(name: str, near: int, people: int = 200, **kw: float) -> dict[str, object]:
        return _gate(tmp_path / name, monkeypatch, _held(near, people), **kw)

    assert gate("all", 200) == {
        "named": True,
        "held_out": [200, 200],
        "reference_people": 11,
        "others": [1, 35],
        "own_folds": [9, 11],
        "batch": {"largest": 0.0, "inflation": 1.0, "passed": True},
        "sites": 6,
    }
    moved = gate("moved", 200, shift=1.3)
    assert moved["held_out"] == [200, 200] and moved["named"] is False
    assert moved["batch"] == {"largest": 1.3, "inflation": 1.0, "passed": False}
    inflated = gate("inflated", 200, lam=1.3)
    assert inflated["held_out"] == [200, 200] and inflated["named"] is False
    assert inflated["batch"] == {"largest": 0.0, "inflation": 1.3, "passed": False}
    # 180 of 200 is a share of exactly 0.90 with a lower end of 0.8506; 179 is 0.895.
    edge = gate("edge", 180)
    assert edge["held_out"] == [180, 200] and edge["named"] is True
    under = gate("under", 179)
    assert under["held_out"] == [179, 200] and under["named"] is False
    assert under["batch"] == edge["batch"] and edge["batch"]["passed"] is True  # type: ignore[index]
    # 18 of 20 is a share of 0.90 too, but its lower end is far under 0.85.
    few = gate("few", 18, 20)
    assert few["held_out"] == [18, 20] and few["named"] is False
    assert few["batch"] == edge["batch"]
    # 890 of 1000 has a lower end of 0.869 and a share under 0.90: the share is its own bar.
    many = gate("many", 890, 1000)
    assert many["held_out"] == [890, 1000] and many["named"] is False


def test_fold_counts_use_only_the_other_folds_centres(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    ref = tmp_path / "ref"
    ref.mkdir()
    fam = [
        *(("A", f"a{k}") for k in range(15)),
        *(("B", f"b{k}") for k in range(15)),
        *((extended.GROUP, f"g{k}") for k in range(6)),
    ]
    (ref / "pruned.fam").write_text("".join(f"{g}\t{i}\t0\t0\t0\t-9\n" for g, i in fam))
    fold_of = ancestry_fine.assign_folds(fam)
    ours = [fold_of[i] for g, i in fam if g == extended.GROUP]
    # Six people in five folds: a fold that holds two of them leaves the group four people,
    # fewer than a centre needs, so those two cannot be right.
    alone = sum(ours.count(k) == 1 for k in ours)
    assert closest.MIN_CENTROID == 5 and 0 < alone < 6
    # One person of A sits on the group's centre, held out in a fold where it has a centre.
    stray = next(i for g, i in fam if g == "A" and ours.count(fold_of[i]) < 2)
    at = {"A": [0.0, 0.0], "B": [10.0, 0.0], extended.GROUP: [0.0, 10.0]}
    coords = {i: at[g] for g, i in fam} | {stray: at[extended.GROUP]}
    kept: list[set[str]] = []
    projected: list[Path] = []

    def run_pca(_bed: Path, _out: Path, *, keep: Path) -> None:
        kept.append({line.split()[1] for line in keep.read_text().splitlines()})

    def project(_bed: Path, pca: Path, _out: Path) -> closest.Coordinates:
        projected.append(pca)
        return coords

    monkeypatch.setattr(closest, "run_pca", run_pca)
    monkeypatch.setattr(closest, "project", project)
    assert extended.fold_counts(ref, tmp_path / "work") == {
        "A": [1, 15],
        "B": [0, 15],
        extended.GROUP: [alone, 6],
    }
    assert kept == [{i for i in fold_of if fold_of[i] != k} for k in range(5)]
    assert len(set(projected)) == 5 == len(projected)
