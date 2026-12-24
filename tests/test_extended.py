"""`ancestry.extended`: the second reference's build. The cohort, the panel and the genotypes
are made up here; plink2's calls are stand-ins that write the files it would."""

import gzip
import json
from collections.abc import Callable, Sequence
from pathlib import Path

import pytest

from genokeeper.ancestry import build_fine, closest, extended, gse23636, panel_fine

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
            with gzip.open(folder / name, "wt") as handle:
                handle.write(text)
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
    monkeypatch.setattr(closest, "project", project)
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
    assert manifest_there() == [False, False]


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
    assert not extended.reference_dir(lab).exists()
    assert (build_fine.reference_dir(lab) / build_fine.MANIFEST).is_file()


def test_a_failed_fetch_leaves_no_folder(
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
    assert not extended.reference_dir(lab).exists()
    assert (build_fine.reference_dir(lab) / build_fine.MANIFEST).is_file()
