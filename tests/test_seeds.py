"""The further seeds of the extended model: their splits and the stability rule."""

import json
from pathlib import Path

import pytest

from genokeeper.ancestry import extended, seeds
from genokeeper.ancestry.gse23636 import COHORT


def _all(**changed: bool) -> dict[str, bool]:
    return {t: True for t in extended.TESTS} | {
        k.replace("_", " "): v for k, v in changed.items()
    }


def _main(tmp_path: Path, n: int = 300) -> Path:
    main = tmp_path / "gse"
    main.mkdir(parents=True)
    for ext in (".bed", ".bim", ".fam"):
        (main / f"{COHORT}{ext}").write_text(ext)
    names = [f"c{k:03d}" for k in range(n)]
    (main / "split.json").write_text(json.dumps({"seed": 1, "cleaned": names}))
    return main


def test_each_seed_splits_the_same_cleaned_people_its_own_way(tmp_path: Path) -> None:
    main = _main(tmp_path)
    a = seeds.prepare_work(main, tmp_path / "s1", extended.FURTHER_SEEDS[0])
    b = seeds.prepare_work(main, tmp_path / "s2", extended.FURTHER_SEEDS[1])
    pa, pb = (json.loads((w / "split.json").read_text()) for w in (a, b))
    assert pa["seed"] == extended.FURTHER_SEEDS[0]
    for p in (pa, pb):
        assert sorted(p["parts"]["reference"] + p["parts"]["test"]) == p["cleaned"]
        assert not set(p["parts"]["reference"]) & set(p["parts"]["test"])
    assert pa["parts"]["test"] != pb["parts"]["test"]
    assert (a / f"{COHORT}.bed").read_text() == ".bed"  # copied, not linked
    again = seeds.prepare_work(main, tmp_path / "s1", extended.FURTHER_SEEDS[0])
    assert json.loads((again / "split.json").read_text()) == pa
    with pytest.raises(ValueError, match="too small"):
        seeds.prepare_work(_main(tmp_path / "x", 40), tmp_path / "s3", 5)


def test_a_test_that_passes_on_the_main_seed_and_fails_on_two_further_ones_is_unstable() -> (
    None
):
    main = dict.fromkeys(extended.TESTS, True) | {"median share": False}
    further = {s: dict.fromkeys(extended.TESTS, True) for s in extended.FURTHER_SEEDS}
    further[extended.FURTHER_SEEDS[0]]["batch check"] = False  # one failure: stable
    further[extended.FURTHER_SEEDS[0]]["mixtures (iv)"] = False
    further[extended.FURTHER_SEEDS[1]]["mixtures (iv)"] = False  # two: unstable
    got = extended.stability(main, further)
    assert got["complete"] is True
    tests = got["tests"]
    assert tests["batch check"]["counts as passed"] is True
    assert tests["mixtures (iv)"]["unstable"] is True
    assert tests["mixtures (iv)"]["counts as passed"] is False
    assert tests["median share"]["counts as passed"] is False  # failed on the main seed
    partial = extended.stability(
        main, {extended.FURTHER_SEEDS[0]: further[extended.FURTHER_SEEDS[0]]}
    )
    assert partial["complete"] is False and partial["further seeds in"] == "1 of 5"


def test_the_row_verdict_waits_for_every_seed(tmp_path: Path) -> None:
    verdict = extended._row_verdict  # pyright: ignore[reportPrivateUsage]
    assert "have not run" in verdict(None)
    main = _all()
    partial = extended.stability(main, {})
    assert "provisional, stability pending (0 of 5" in verdict(partial)
    full = extended.stability(main, {s: dict(main) for s in extended.FURTHER_SEEDS})
    assert verdict(full) == "shown"
    bad = {
        s: dict(main) | {"specificity (iii)": False} for s in extended.FURTHER_SEEDS[:2]
    }
    rest = {s: dict(main) for s in extended.FURTHER_SEEDS[2:]}
    assert (
        verdict(extended.stability(main, bad | rest))
        == "not shown: failed specificity (iii)"
    )
    for s in extended.FURTHER_SEEDS:
        folder = tmp_path / f"seed-{s}"
        folder.mkdir()
        (folder / extended.SEED_FILE).write_text(json.dumps({"seed": s, "tests": main}))
    assert set(extended.load_seed_verdicts(tmp_path)) == set(extended.FURTHER_SEEDS)
