"""The percentages over merged reference groups: merging, ranges, what is shown, and the
statement's reasons for withholding."""

import json
import os
import random
from pathlib import Path
from typing import Any

import pytest

from genokeeper.ancestry import fine_admixture as fa
from genokeeper.calibrate.ancestry_fine import AncestryFineTable, _judge, _mix
from genokeeper.sources.ancestry import fine_admixture_claim

CENTERS = {"A": [0.0, 0.0], "B": [0.1, 0.0], "C": [5.0, 5.0]}
SIZES = {"A": 20, "B": 20, "C": 20}


def _pairs(own: str, first: str, right: int, wrong: int) -> list[tuple[str, str]]:
    return [(own, own)] * right + [(own, first)] * wrong


def test_a_group_below_the_accuracy_bound_joins_its_nearest_neighbour() -> None:
    pairs = _pairs("A", "B", 5, 15) + _pairs("B", "A", 10, 10) + _pairs("C", "C", 20, 0)
    merged = fa.merge_groups(pairs, CENTERS, SIZES)
    assert merged == {"A": "A + B", "B": "A + B", "C": "C"}


def test_groups_above_the_bound_stay_apart() -> None:
    pairs = _pairs("A", "B", 19, 1) + _pairs("B", "A", 18, 2)
    assert fa.merge_groups(pairs, CENTERS, SIZES) == {"A": "A", "B": "B"}


def test_merging_recomputes_accuracy_on_the_merged_labels() -> None:
    # B is often ranked A, which stops counting as a miss once they are one group.
    pairs = _pairs("A", "B", 5, 15) + _pairs("B", "A", 5, 15)
    merged = fa.merge_groups(pairs, CENTERS, SIZES)
    assert merged["A"] == merged["B"]
    assert fa.accuracy_by_label(pairs, merged) == {"A + B": (40, 40)}


def test_widen_goes_outward_to_tens() -> None:
    assert fa.widen(0.23, 0.41) == (0.2, 0.5)
    assert fa.widen(0.3, 0.4) == (0.3, 0.4)
    assert fa.widen(0.0, 1.0) == (0.0, 1.0)


def test_ranges_use_the_5th_to_95th_percentile_of_the_repeats() -> None:
    repeats = [{"X": i / 100, "Y": 1 - i / 100} for i in range(40, 61)]
    found = fa.ranges([{"X": 0.5, "Y": 0.5}, *repeats])
    assert found["X"]["share"] == 0.5
    assert (found["X"]["low"], found["X"]["high"]) == (0.4, 0.6)


def test_shown_hides_small_shares_marks_wide_ranges_and_mixed() -> None:
    found = {
        "A": {"share": 0.55, "low": 0.4, "high": 0.7},
        "B": {"share": 0.40, "low": 0.1, "high": 0.6},
        "C": {"share": 0.03, "low": 0.0, "high": 0.1},
    }
    out = fa.shown(found)
    assert out["mixed"] is True
    assert out["not_distinguished"] == 1
    groups: Any = out["groups"]
    assert [g["group"] for g in groups] == ["A", "B"]
    assert (groups[0]["low"], groups[0]["high"]) == (40, 70)
    assert groups[1] == {
        "group": "B",
        "low": None,
        "high": None,
        "amount_uncertain": True,
    }


def test_shown_lists_at_most_four_groups() -> None:
    found = {str(i): {"share": 0.1, "low": 0.0, "high": 0.2} for i in range(8)}
    assert len(fa.shown(found)["groups"]) == fa.MAX_SHOWN  # type: ignore[arg-type]


def test_bed_round_trips_dosages_with_missing(tmp_path: Path) -> None:
    bim = tmp_path / "ref.bim"
    bim.write_text("".join(f"1\tv{i}\t0\t{i + 1}\tA\tG\n" for i in range(5)))
    samples = {"a": [0, 1, 2, None, 1], "b": [2, 2, None, 0, 0], "c": [1] * 5}
    bed = fa.write_bed(tmp_path / "s" / "s.bed", bim, samples)
    got = fa.read_dosages(bed, 3, [0, 1, 2])
    assert [got[0], got[1], got[2]] == list(samples.values())
    assert bed.with_suffix(".fam").read_text().splitlines()[1].split()[1] == "b"


def test_bootstrap_samples_blank_half_the_blocks(tmp_path: Path) -> None:
    bim = tmp_path / "ref.bim"
    bim.write_text("".join(f"1\tv{i}\t0\t{i * 600_000 + 1}\tA\tG\n" for i in range(20)))
    out = fa.bootstrap_samples("p", [1] * 20, bim, n=3)
    assert list(out) == ["p", "p.b0", "p.b1", "p.b2"]
    assert out["p"] == [1] * 20
    kept = [sum(d is not None for d in out[f"p.b{k}"]) for k in range(3)]
    assert all(0 < n < 20 for n in kept)


def test_person_dosages_match_by_id_and_alleles(tmp_path: Path) -> None:
    ref = tmp_path / "ref.bim"
    ref.write_text(
        "1\tchr1:1:A:G\t0\t1\tG\tA\n1\tchr1:2:A:G\t0\t2\tG\tA\n1\tchr1:3:A:G\t0\t3\tG\tA\n"
    )
    got = tmp_path / "t" / "t.bed"
    got.parent.mkdir()
    got.with_suffix(".bim").write_text(
        "1\tchr1:1:A:G\t0\t1\tG\tA\n1\tchr1:2:A:G\t0\t2\tA\tG\n"
    )
    fa.write_bed(got, got.with_suffix(".bim"), {"me": [2, 1]})
    # Site 2's alleles are swapped, site 3 is absent: both missing.
    assert fa.person_dosages(got, ref) == [2, None, None]


def test_coarse_bounds_and_disagreements() -> None:
    found = {
        "Greek.HO": {"share": 0.6},
        "Han.HO": {"share": 0.2},
        "Druze.HO + Greek.HO": {"share": 0.2},
    }
    low, high = fa.coarse_bounds(found)["EUR"]
    assert (low, high) == pytest.approx((0.6, 0.8))
    assert fa.coarse_disagreements(found, {"EUR": 0.75, "EAS": 0.2}) == []
    assert fa.coarse_disagreements(found, {"EUR": 0.3, "AFR": 0.0}) == ["EUR"]
    assert fa.coarse_disagreements(found, {"EAS": 0.5}) == ["EAS"]


def test_mix_follows_the_weights_and_keeps_missing() -> None:
    n = 4000
    ones, zeros = [2] * n, [0] * n
    got = _mix([ones, zeros], [0.7, 0.3], random.Random(1))
    assert sum(d or 0 for d in got) / (2 * n) == pytest.approx(0.7, abs=0.03)
    assert None in _mix([[None] * 50, zeros * 1][0:1] * 2, [0.5, 0.5], random.Random(1))


def test_judge_counts_covered_wide_error_and_false_groups() -> None:
    found = {
        "A": {"share": 0.7, "low": 0.6, "high": 0.8},
        "B": {"share": 0.2, "low": 0.0, "high": 0.5},
        "C": {"share": 0.1, "low": 0.0, "high": 0.2},
    }
    got = _judge(found, {"A": 0.7, "B": 0.3})
    assert got["covered"] == 2  # both donors' true shares are inside their ranges
    assert got["wide"] == 1 and got["false"] == 1
    assert got["error"] == pytest.approx(0.1)


def _table(**kw: Any) -> AncestryFineTable:
    base: dict[str, Any] = {
        "folds": 5, "seed": 1, "n_pc": 20, "replicates": 10, "sites": 100,
        "accuracy": {}, "clear": {}, "clear_factor": 2.0, "outlier_scaled": 3.0,
        "small": {}, "range_coverage": [9, 10], "range_ok": True,
    }  # fmt: skip
    return AncestryFineTable(**{**base, **kw})


def _result(**kw: Any) -> dict[str, Any]:
    base: dict[str, Any] = {
        "ranges": {
            "Greek.HO": {"share": 0.7, "low": 0.6, "high": 0.8},
            "Han.HO": {"share": 0.3, "low": 0.2, "high": 0.4},
        },
        "genotyped": 0.95,
    }
    return {**base, **kw}


def test_claim_is_shown_with_ranges() -> None:
    fields, reasons, why = fine_admixture_claim(
        _result(), None, {"EUR": 0.7, "EAS": 0.3}, _table()
    )
    assert why is None and fields is not None
    assert [g["group"] for g in fields["groups"]] == ["Greek.HO", "Han.HO"]  # type: ignore[index]
    assert reasons[-1].startswith("This describes similarity")


@pytest.mark.parametrize(
    ("result", "closest", "coarse", "table", "words"),
    [
        (_result(genotyped=0.5), None, None, _table(), "genotyped"),
        (
            _result(),
            {"no_close_group": True},
            None,
            _table(),
            "no reference group is close",
        ),
        (
            _result(),
            None,
            None,
            _table(range_ok=False, range_coverage=[5, 10]),
            "5 of 10",
        ),
        (_result(), None, {"EUR": 0.0, "EAS": 1.0}, _table(), "disagrees"),
    ],
)
def test_claim_is_withheld_with_its_reason(
    result: dict[str, Any],
    closest: dict[str, Any] | None,
    coarse: dict[str, float] | None,
    table: AncestryFineTable,
    words: str,
) -> None:
    fields, _, why = fine_admixture_claim(result, closest, coarse, table)
    assert fields is None and why is not None and words in why


def _simulation(tmp_path: Path, monkeypatch: pytest.MonkeyPatch, workers: int):
    """`simulate` on a tiny reference with the containers stubbed: projections answer from a
    hash of the sample's name and count how many run at once."""
    import hashlib
    import threading
    import time

    from genokeeper.calibrate import ancestry_fine as af

    tmp_path = tmp_path / f"run{workers}"
    ref = tmp_path / "ref"
    ref.mkdir(parents=True)
    sites = 40
    bim = ref / "pruned.bim"
    bim.write_text("".join(f"1\ts{i}\t0\t{i * 600_000}\tA\tG\n" for i in range(sites)))
    groups = {"A": "x", "B": "x", "C": "y", "D": "z"}
    fam = [(g, f"{g}{i}") for g in groups for i in range(8)]
    fa.write_bed(
        ref / "pruned.bed",
        bim,
        {i: [(len(i) + s) % 3 for s in range(sites)] for _, i in fam},
    )
    (ref / "pruned.fam").write_text("".join(f"{g} {i} 0 0 0 -9\n" for g, i in fam))
    fold_of = {i: af.DONOR_FOLD for _, i in fam}
    labels = sorted(set(groups.values()))
    live = {"now": 0, "most": 0}
    lock = threading.Lock()

    def build_p(ref_: Path, merged: object, out: Path, *, keep_q: bool = False) -> Path:
        out.mkdir(parents=True, exist_ok=True)
        (out / fa.GROUPS_FILE).write_text(
            json.dumps({"K": 3, "groups": {k: n for n, k in enumerate(labels)}})
        )
        return out

    def project(bed: Path, p_dir: Path, out: Path, *, reuse: bool = False):
        with lock:
            live["now"] += 1
            live["most"] = max(live["most"], live["now"])
        time.sleep(0.05)
        with lock:
            live["now"] -= 1
        names = [
            line.split()[1] for line in bed.with_suffix(".fam").read_text().splitlines()
        ]
        rows = []
        for n in names:
            h = hashlib.sha256(n.encode()).digest()
            raw = [h[0] + 1, h[1] + 1, h[2] + 1]
            rows.append({k: v / sum(raw) for k, v in zip(labels, raw)})
        return rows

    monkeypatch.setattr(fa, "build_p", build_p)
    monkeypatch.setattr(fa, "project", project)
    monkeypatch.setattr(af.closest, "subset_bed", lambda *a, **k: None)
    monkeypatch.setattr(af, "MIN_CASES", 3)
    monkeypatch.setattr(af, "MAX_PER_KIND", 3)
    monkeypatch.setattr(af, "CHUNK", 2)
    work = tmp_path / "work"
    work.mkdir()
    result, per_label = af.simulate(ref, groups, fam, fold_of, work, False, workers)
    return (result, per_label), live["most"], work


def test_simulation_projections_may_run_side_by_side_with_the_same_numbers(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    one, most_one, _ = _simulation(tmp_path, monkeypatch, 1)
    four, most_four, _ = _simulation(tmp_path, monkeypatch, 4)
    assert one == four
    kinds, per_label = one
    assert sum(v["cases"] for v in per_label.values()) == sum(
        v["cases"] for v in kinds.values()
    )
    assert sum(v["covered"] for v in per_label.values()) == sum(
        v["covered"] for v in kinds.values()
    )
    assert all(
        0 < v["donors"] <= 8 and v["covered"] <= v["cases"] for v in per_label.values()
    )
    assert most_one == 1
    assert most_four > 1


def test_labels_are_chosen_by_recovery_on_one_fold_and_named_by_their_groups(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from genokeeper.ancestry import recoverable as rec
    from genokeeper.calibrate import ancestry_fine as af

    ref = tmp_path / "ref"
    ref.mkdir()
    fam = [(g, f"{g}{i}") for g in "xyz" for i in range(3)]
    fold_of = {i: (0 if i.endswith("0") else 1) for _, i in fam}
    people: list[rec.Person] = [
        *[("x", {"x": 0.5, "y": 0.4, "z": 0.1})] * 4,
        *[("y", {"x": 0.4, "y": 0.5, "z": 0.1})] * 4,
        *[("z", {"z": 1.0})] * 4,
    ]
    monkeypatch.setattr(af, "MIN_GROUP", 3)
    monkeypatch.setattr(fa, "build_p", lambda *a, **k: tmp_path)
    monkeypatch.setattr(af.closest, "subset_bed", lambda *a, **k: None)
    monkeypatch.setattr(af.recoverable, "held_out", lambda *a, **k: people)
    labels, recovery = af.select_labels(
        ref, {"x": "x", "y": "y", "z": "z"}, fam, fold_of, tmp_path
    )
    assert labels == {"x": "x + y", "y": "x + y", "z": "z"}
    assert recovery["x + y"][2] == 8 and recovery["z"][0] == 1.0
    trained = {
        line.split()[1] for line in (tmp_path / "sim-keep.txt").read_text().splitlines()
    }
    assert trained == {i for _, i in fam if fold_of[i] != af.SELECT_FOLD}


def test_masked_bootstrap_copies_are_the_lists_they_replace(tmp_path: Path) -> None:
    bim = tmp_path / "ref.bim"
    bim.write_text("".join(f"1\tv{i}\t0\t{i * 600_000 + 1}\tA\tG\n" for i in range(20)))
    genome = [(None, 0, 1, 2)[i % 4] for i in range(20)]
    out = fa.bootstrap_samples("p", genome, bim, n=4)
    ids = [f"v{i}" for i in range(20)]
    for k, keep in enumerate(fa.closest.block_subsets(bim, 4)):
        want = [d if ids[i] in set(keep) else None for i, d in enumerate(genome)]
        assert list(out[f"p.b{k}"]) == want
        assert len(out[f"p.b{k}"]) == 20 and out[f"p.b{k}"][3] == want[3]
    # the written bed holds exactly what the lists would have written
    mine = fa.write_bed(tmp_path / "a" / "s.bed", bim, out)
    lists = {n: list(v) for n, v in out.items()}
    ref = fa.write_bed(tmp_path / "b" / "s.bed", bim, lists)
    assert mine.read_bytes() == ref.read_bytes()


def test_simulation_workers_default_to_the_threads_up_to_eight(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    from genokeeper.calibrate import ancestry_fine as af

    monkeypatch.delenv(af.WORKERS_ENV, raising=False)
    for cpus, expected in ((None, 1), (2, 2), (8, 8), (64, 8)):
        monkeypatch.setattr(af.os, "cpu_count", lambda c=cpus: c)
        assert af.workers() == expected
    monkeypatch.setenv(af.WORKERS_ENV, "3")
    assert af.workers() == 3
    monkeypatch.setenv(af.WORKERS_ENV, "0")
    assert af.workers() == 1


def test_draw_plan_is_balanced_capped_and_deterministic() -> None:
    import collections
    import random

    from genokeeper.calibrate import ancestry_fine as af

    labels = [f"L{i:02d}" for i in range(12)]
    plan = af.draw_plan(labels, random.Random(5))
    assert plan == af.draw_plan(labels[::-1], random.Random(5))
    assert plan != af.draw_plan(labels, random.Random(6))
    cases = collections.Counter(lab for _, parts in plan for lab in parts)
    assert set(cases) == set(labels)
    assert min(cases.values()) >= af.MIN_CASES
    assert max(cases.values()) - min(cases.values()) <= 2
    for kind, parts in plan:
        assert len(set(parts)) == len(parts) == len(af.MIXTURES[kind])
    # stops as soon as every label has enough cases
    assert len(plan) < 4 * af.MAX_PER_KIND


def test_draw_plan_cap_leaves_a_label_short_when_there_are_too_many() -> None:
    import collections
    import random

    from genokeeper.calibrate import ancestry_fine as af

    labels = [f"L{i:03d}" for i in range(400)]
    plan = af.draw_plan(labels, random.Random(5))
    per_kind = collections.Counter(k for k, _ in plan)
    assert max(per_kind.values()) <= af.MAX_PER_KIND
    cases = collections.Counter(lab for _, parts in plan for lab in parts)
    assert min(cases.get(lab, 0) for lab in labels) < af.MIN_CASES


def test_merge_does_not_depend_on_the_hash_seed() -> None:
    import subprocess
    import sys

    code = (
        "from genokeeper.ancestry import fine_admixture as fa\n"
        "pairs = [('P','P')]*17 + [('P','Q')]*3 + [('Q','Q')]*17 + [('Q','P')]*3 + [('R','R')]*20\n"
        "print(sorted(set(fa.merge_groups(pairs, {'P':[0.0],'Q':[1.0],'R':[1.5]},"
        " {'P':20,'Q':20,'R':20}).values())))\n"
    )

    def run(seed: str) -> str:
        return subprocess.run(
            [sys.executable, "-c", code],
            env={**os.environ, "PYTHONHASHSEED": seed},
            capture_output=True,
            text=True,
            check=True,
        ).stdout

    outputs = {run(seed) for seed in ("0", "1", "2", "3", "4", "5")}
    assert len(outputs) == 1


def test_the_first_merge_does_not_read_the_donor_fold() -> None:
    from genokeeper.calibrate import ancestry_fine as af

    def outcome(fold: int, group: str = "A") -> af.Outcome:
        return af.Outcome(group, fold, "B", True, 0.0, 0.0, 0.0, None, "B")

    outs = [outcome(f) for f in range(af.FOLDS)] + [outcome(af.DONOR_FOLD, "Z")]
    pairs = af.step_one_pairs(outs, {"A"})
    assert len(pairs) == af.FOLDS - 1
    assert set(pairs) == {("A", "B")}
