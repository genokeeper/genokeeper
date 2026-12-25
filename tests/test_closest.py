"""Closest reference populations: the projection's pure parts (`ancestry.closest`), the
held-out table's summary (`calibrate.ancestry_fine`) and what the statement says of a
result (`sources.ancestry.closest_claim`). plink2 is a recording stand-in; the measured
table is built by `genokeeper calibrate --only ancestry_fine`."""

import gzip
import json
import math
from dataclasses import replace
from pathlib import Path

import pytest

from genokeeper.ancestry import build_fine, closest, extended
from genokeeper.ancestry.closest import MIN_GROUP, MIN_OVERLAP, Centroid
from genokeeper.calibrate import ancestry_fine, tables
from genokeeper.calibrate.ancestry_fine import (
    SMALL_GROUPS,
    AncestryFineTable,
    Outcome,
    Rule,
    judge,
    p99,
    report,
    summarise,
)
from genokeeper.sources.ancestry import (
    ANCESTRY_NOTE,
    S1,
    S2,
    TOO_FEW,
    AncestrySource,
    closest_claim,
)


def test_centroid_is_the_mean_and_the_spread_the_rms_distance() -> None:
    coords = {f"i{k}": [float(k), 0.0] for k in range(5)} | {"x": [0.0, 9.0]}
    group_of = {f"i{k}": "A" for k in range(5)} | {"x": "B"}
    found = closest.centroids(coords, group_of, minimum=5)
    assert set(found) == {"A"}  # B has one individual
    assert found["A"].n == 5 and found["A"].center == (2.0, 0.0)
    assert found["A"].spread == pytest.approx(math.sqrt((4 + 1 + 0 + 1 + 4) / 5))


def test_ranking_is_by_raw_distance() -> None:
    cents = {
        "wide": Centroid(30, (1.0, 0.0), 10.0),
        "tight": Centroid(30, (2.0, 0.0), 0.1),
    }
    assert [g for g, _ in closest.ranked([0.0, 0.0], cents)] == ["wide", "tight"]


def test_repeat_spread_is_the_sd_of_the_first_groups_distance() -> None:
    reps = [{"A": 1.0, "B": 9.0}, {"A": 3.0, "B": 0.0}, {"A": 2.0, "B": 5.0}]
    assert closest.repeat_spread("A", reps) == pytest.approx(1.0)
    assert closest.repeat_spread("A", reps[:1]) == 0.0


def test_block_subsets_keep_whole_blocks_and_are_seeded(tmp_path: Path) -> None:
    rows = [
        f"{chrom}\tv{chrom}_{pos}\t0\t{pos}\tA\tG"
        for chrom in (1, 2)
        for pos in range(0, 8_000_000, 1_000_000)
    ]
    bim = tmp_path / "r.bim"
    bim.write_text("\n".join(rows) + "\n")
    first = closest.block_subsets(bim, 3)
    assert first == closest.block_subsets(bim, 3)
    assert len(first) == 3 and all(len(s) == 8 for s in first)  # half of 16 blocks
    assert len({tuple(s) for s in first}) > 1


def test_genotyped_share_counts_missing_calls(tmp_path: Path) -> None:
    vcf = tmp_path / "t.vcf.gz"
    with gzip.open(vcf, "wt") as f:
        f.write("##x\n#CHROM\tPOS\n")
        for gt in ("0/1", "./.", "1/1", "0/0"):
            f.write(f"chr1\t1\t.\tA\tG\t.\tPASS\t.\tGT\t{gt}\n")
    assert closest.genotyped_share(vcf) == 0.75


def test_project_runs_one_score_call_with_the_pcas_files(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: list[list[str]] = []

    def fake(name: str, args: list[str], **kwargs: object) -> None:
        seen.append(args)
        (tmp_path / "out" / "score.sscore").write_text(
            "#FID\tIID\tALLELE_CT\tNAMED_ALLELE_DOSAGE_SUM\t"
            + "\t".join(f"PC{k}_AVG" for k in range(1, closest.N_PC + 1))
            + "\n"
            + "0\ta\t10\t10\t"
            + "\t".join("0.5" for _ in range(closest.N_PC))
            + "\n"
        )

    monkeypatch.setattr(closest, "run_container", fake)
    (tmp_path / "bed").mkdir()
    (tmp_path / "pca").mkdir()
    coords = closest.project(
        tmp_path / "bed" / "x.bed", tmp_path / "pca", tmp_path / "out"
    )
    assert coords == {"a": [0.5] * closest.N_PC}
    args = seen[0]
    assert "--read-freq" in args and "/pca/pca.acount" in args
    assert "/pca/pca.eigenvec.allele" in args
    assert args[args.index("--score-col-nums") + 1] == f"7-{6 + closest.N_PC}"


def test_nearest_person_reads_one_projection(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    (tmp_path / closest.CENTROIDS).write_text(
        json.dumps(
            {
                "near": {"n": 30, "center": [1.0, 0.0], "spread": 0.5},
                "far": {"n": 30, "center": [9.0, 0.0], "spread": 0.1},
            }
        )
    )
    calls: list[tuple[tuple[object, ...], dict[str, object]]] = []

    def one(*args: object, **kwargs: object) -> dict[str, list[float]]:
        calls.append((args, kwargs))
        return {"me": [1.0, 2.0]}

    monkeypatch.setattr(closest, "project", one)
    bed, out = tmp_path / "target.bed", tmp_path / "out"
    found = closest.nearest_person(bed, tmp_path, out)
    assert found == {"first": "near"}
    assert calls == [((bed, tmp_path / closest.PCA_DIR, out), {})]  # no site subset


# --- the table ------------------------------------------------------------------------------


def test_p99_is_nearest_rank() -> None:
    assert p99(list(map(float, range(1, 101)))) == 99.0
    assert p99([5.0]) == 5.0


def _o(
    group: str = "A",
    first: str = "A",
    *,
    gap: float = 9.0,
    fold: int = 0,
    nameable: bool = True,
    own: float | None = 1.0,
    first_scaled: float = 1.0,
) -> Outcome:
    return Outcome(group, fold, first, nameable, gap, 1.0, first_scaled, own)


def _people(
    right: int, wrong: int, gap: float, *, other: bool = False
) -> list[Outcome]:
    """Held-out people of group A, `right` of them with A nearest and `wrong` with B; folds
    cycle so each of the five holds some. `other`: their group is not nameable."""
    group = "Z" if other else "A"
    made = [_o(group, "A", gap=gap) for _ in range(right)] + [
        _o(group, f"B{k}", gap=gap, own=5.0)
        for k in range(wrong)  # a different group each
    ]
    return [replace(o, fold=k % 5) for k, o in enumerate(made)]


def _summary(
    outcomes: list[Outcome], small: dict[str, tuple[int, int, int]] | None = None
) -> AncestryFineTable:
    return summarise(outcomes, small or {}, sites=100, nameable={"A", "B"})


def test_select_keeps_the_smallest_factor_with_few_wrong_claims() -> None:
    # 100 held-out people, gap 3: above factor 2 only; 3 of 100 wrong is under the 4% mark.
    table = _summary(_people(97, 3, 3.0))
    assert table.clear["2.0"] == [100, 3]
    assert table.clear["3.0"] == [0, 0]
    assert table.clear_factor == 2.0
    assert table.accuracy == {"A": [97, 100]}
    assert table.outlier_scaled == 5.0


def test_a_claim_of_a_person_from_an_unnameable_group_counts_as_wrong() -> None:
    # 60 people of a group that cannot be named read A with a wide gap: every claim is wrong.
    assert _summary(_people(60, 0, 9.0, other=True)).clear_factor is None
    table = _summary(_people(97, 3, 3.0) + _people(20, 0, 3.0, other=True))
    assert table.clear_factor is None  # A's claims are now wrong 20 times in 117


def test_no_factor_when_claims_are_wrong_or_too_few() -> None:
    assert _summary(_people(30, 10, 9.0)).clear_factor is None
    assert _summary(_people(10, 0, 9.0)).clear_factor is None


def test_a_factor_that_fails_out_of_fold_is_not_kept() -> None:
    # Fold 0's people are wrong whenever fold 0 is judged by a rule from the others.
    ok = [replace(o, fold=1 + k % 4) for k, o in enumerate(_people(120, 0, 3.0))]
    bad = [_o("A", "B", gap=3.0, fold=0, own=2.0) for _ in range(12)]
    table = _summary(ok + bad)
    assert table.nested == [132, 12]
    assert table.clear_factor is None  # 9% wrong out of fold


def test_a_group_whose_own_claims_are_wrong_is_never_called_clear() -> None:
    right_a = [_o("A", "A") for _ in range(60)]
    right_b = [_o("B", "B") for _ in range(40)]
    strangers = [_o("Z", "B", own=None) for _ in range(14)]  # B claims about a stranger
    people = [
        replace(o, fold=k % 5) for k, o in enumerate(right_a + right_b + strangers)
    ]
    table = _summary(people)
    assert table.gated == ["B"]
    assert table.clear_factor == 2.0
    assert table.clear["2.0"] == [60, 0]
    assert table.nested == [60, 0]


def test_judge_tells_each_kind_of_person() -> None:
    rule = Rule(4.0, 3.0, ("G",), {})
    assert judge(_o(first_scaled=4.0), rule) == "far"
    assert judge(_o(nameable=False), rule) == "unnamed"
    assert judge(_o("G", "G", gap=9.0), rule) == "listed"  # G is gated
    assert judge(_o("A", "A", gap=9.0), rule) == "clear"
    assert judge(_o(gap=0.5), rule) == "listed"
    assert judge(_o(gap=9.0), replace(rule, factor=None)) == "listed"


def test_small_group_is_named_after_at_most_one_miss() -> None:
    small = {"S": (7, 6, 7), "T": (7, 5, 7), "U": (7, 7, 6)}
    table = _summary(_people(97, 3, 3.0), small)
    assert table.named_small() == {"S"}  # T misses twice; U left one out of the test
    assert SMALL_GROUPS == ("Jew_Ashkenazi.HO",)


def test_table_round_trips_through_json() -> None:
    table = _summary(_people(97, 3, 3.0), {"S": (7, 6, 7)})
    assert AncestryFineTable.from_json(table.to_json()) == table
    bad = json.loads(table.to_json()) | {"format": 99}
    with pytest.raises(ValueError, match="format"):
        AncestryFineTable.from_json(json.dumps(bad))


# --- the second reference's gate in the table -----------------------------------------------

GATE: dict[str, object] = {"named": True, "held_out": [200, 200]}


def _lab(tmp_path: Path, *, second: str | None) -> Path:
    """A lab with main's reference's manifest and, with `second`, the second one's."""
    for folder, text in (
        (build_fine.reference_dir(tmp_path), "{}"),
        (extended.reference_dir(tmp_path), second),
    ):
        if text is not None:
            folder.mkdir(parents=True, exist_ok=True)
            (folder / "manifest.json").write_text(text)
    return tmp_path


def test_a_table_without_the_field_still_opens() -> None:
    table = _summary(_people(97, 3, 3.0))
    before = json.loads(table.to_json())
    del before["extended"]
    assert AncestryFineTable.from_json(json.dumps(before)) == table
    assert table.extended is None
    gated = replace(table, extended=GATE)
    assert AncestryFineTable.from_json(gated.to_json()) == gated


def test_the_table_is_stale_when_the_second_reference_changes(tmp_path: Path) -> None:
    lab = _lab(tmp_path, second=None)
    assert ancestry_fine.versions(lab)["extended"] == "absent"
    measured = ancestry_fine.versions(_lab(tmp_path, second='{"sites": 1}'))
    assert len(measured["extended"]) == 64
    # The gate's four numbers are part of what the table was measured under.
    assert json.loads(measured["constants"])[-4:] == [0.9, 0.85, 1.2, 1.3]
    tables.write_table(lab, ancestry_fine.NAME, lambda _staging: None, measured)
    assert isinstance(tables.open_table(lab, ancestry_fine.NAME), tables.Current)
    _lab(tmp_path, second='{"sites": 2}')
    stale = tables.open_table(lab, ancestry_fine.NAME)
    assert isinstance(stale, tables.Stale) and "extended changed" in stale.reason


def test_the_gate_is_measured_only_where_the_second_reference_is_built(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    lab = _lab(tmp_path, second=None)
    ref, second = build_fine.reference_dir(lab), extended.reference_dir(lab)
    asked: list[Path] = []

    def gate(folder: Path, work: Path) -> dict[str, object]:
        assert work.parent == folder
        asked.append(folder)
        return GATE

    monkeypatch.setattr(ancestry_fine, "measure", lambda _ref, _work: _table())
    monkeypatch.setattr(extended, "measure_gate", gate)
    assert ancestry_fine.build_table(ref, lab).extended is None
    second.mkdir()  # an unfinished build: no manifest
    assert ancestry_fine.build_table(ref, lab).extended is None
    _lab(tmp_path, second="{}")
    assert ancestry_fine.build_table(ref).extended is None
    assert asked == []
    assert ancestry_fine.build_table(ref, lab).extended == GATE
    assert asked == [second]


def test_the_calibration_row_measures_the_gate_of_its_lab(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    from genokeeper.calibrate import build

    lab = _lab(tmp_path, second="{}")
    asked: list[tuple[Path, ...]] = []
    monkeypatch.setattr(build, "has_fine_reference", lambda _lab: True)
    monkeypatch.setattr(
        build, "build_fine_table", lambda *a: asked.append(a) or _table(extended=GATE)
    )
    build._ancestry_fine(lab, 1)  # pyright: ignore[reportPrivateUsage]
    assert asked == [(build_fine.reference_dir(lab), lab)]
    table, why = ancestry_fine.open_ancestry_fine(lab)
    assert table is not None and table.extended == GATE and why is None


def test_the_report_names_the_gate_or_its_absence() -> None:
    assert report(_table()).splitlines()[-1] == "second reference: not built"
    assert report(_table(extended=GATE)).splitlines()[-2:] == [
        "second reference, named: True",
        "second reference, held_out: [200, 200]",
    ]
    batch = {"largest": 1.2, "inflation": 1.3, "passed": False}
    assert report(_table(extended={"batch": batch})).splitlines()[-1] == (
        f"second reference, batch: {batch} (the verdict is from the unrounded values)"
    )


# --- the statement --------------------------------------------------------------------------


def _table(**kw: object) -> AncestryFineTable:
    base: dict[str, object] = {
        "folds": 5, "seed": 1, "n_pc": 20, "replicates": 10, "sites": 100,
        "accuracy": {"A": [8, 10]}, "clear": {}, "clear_factor": 2.0,
        "outlier_scaled": 3.0, "small": {},
    }  # fmt: skip
    return AncestryFineTable(**{**base, **kw})  # type: ignore[arg-type]


def _result(**kw: object) -> dict[str, object]:
    base: dict[str, object] = {
        "distances": {"A": 0.1, "B": 0.5, "C": 0.9},
        "repeat_spread": 0.05,
        "groups": {
            "A": {"n": 30, "spread": 0.2},
            "B": {"n": 40, "spread": 0.2},
            "C": {"n": 50, "spread": 0.2},
        },
        "sites": 100,
        "genotyped": 0.95,
    }
    return {**base, **kw}


def test_a_gap_above_the_measured_factor_is_clearly_closest() -> None:
    fields, reasons, why = closest_claim(_result(), _table())
    assert why is None and fields is not None
    assert fields["clearly_closest"] is True and fields["no_close_group"] is False
    assert [g["group"] for g in fields["closest"]] == ["A", "B", "C"]  # type: ignore[index]
    assert any("held out, 8 of the 10" in r for r in reasons)


def test_a_small_gap_lists_groups_without_calling_one_clear() -> None:
    fields, reasons, _ = closest_claim(_result(repeat_spread=0.5), _table())
    assert fields is not None and fields["clearly_closest"] is False
    assert any(r.startswith("not clearly closest") for r in reasons)


def test_without_a_measured_factor_nothing_is_clear() -> None:
    fields, _, _ = closest_claim(_result(), _table(clear_factor=None))
    assert fields is not None and fields["clearly_closest"] is False


def test_a_far_person_has_no_close_group() -> None:
    far = _result(distances={"A": 2.0, "B": 2.5, "C": 3.0})  # 2.0 / 0.2 = 10 > 3
    fields, reasons, _ = closest_claim(far, _table())
    assert fields is not None and fields["no_close_group"] is True
    assert fields["closest"] == [] and fields["clearly_closest"] is False
    assert any("no reference group is close" in r for r in reasons)


def test_low_overlap_is_unassessed_with_the_numbers() -> None:
    fields, _, why = closest_claim(_result(genotyped=MIN_OVERLAP - 0.01), _table())
    assert fields is None and why is not None and "74%" in why and "75%" in why


def test_a_small_group_is_never_named_unless_the_table_names_it() -> None:
    result = _result(
        distances={"S": 0.05, "A": 0.1, "B": 0.5},
        groups={
            "S": {"n": 7, "spread": 0.2},
            "A": {"n": 30, "spread": 0.2},
            "B": {"n": 40, "spread": 0.2},
        },
    )
    fields, reasons, _ = closest_claim(result, _table())
    assert fields is not None
    assert next(g["group"] for g in fields["closest"]) == "A"  # type: ignore[index]
    assert any("too few samples to name is as close or closer" in r for r in reasons)
    small = {"S": {"n": 7, "right": 6, "tested": 7, "named": True}}
    fields, reasons, _ = closest_claim(result, _table(small=small))
    assert fields is not None
    assert next(g["group"] for g in fields["closest"]) == "S"  # type: ignore[index]
    assert any("6 of 7 held-out" in r and "not confirmed" in r for r in reasons)
    assert TOO_FEW not in reasons
    assert 7 < MIN_GROUP


def test_a_nearer_centre_that_cannot_be_named_stops_a_clear_claim() -> None:
    result = _result(
        distances={"S": 0.05, "A": 0.5, "B": 0.9},
        groups={
            "S": {"n": 7, "spread": 0.2},
            "A": {"n": 30, "spread": 0.2},
            "B": {"n": 40, "spread": 0.2},
        },
    )
    fields, reasons, _ = closest_claim(result, _table())
    assert fields is not None
    assert fields["clearly_closest"] is False and fields["nearer_unnamed_group"] is True
    assert [g["group"] for g in fields["closest"]] == ["A", "B"]  # type: ignore[index]
    assert any("too few samples to name is as close or closer" in r for r in reasons)


def test_a_gated_group_is_listed_not_called_clear() -> None:
    fields, reasons, _ = closest_claim(_result(), _table(gated=["A"]))
    assert fields is not None and fields["clearly_closest"] is False
    assert any("often wrong" in r for r in reasons)


def test_the_gap_is_to_the_second_centre_of_any_group() -> None:
    # B is nameable and far; an unnameable S sits just behind A: the gap is to S.
    result = _result(
        distances={"A": 0.1, "S": 0.12, "B": 0.9},
        groups={
            "A": {"n": 30, "spread": 0.2},
            "S": {"n": 7, "spread": 0.2},
            "B": {"n": 40, "spread": 0.2},
        },
    )
    fields, _, _ = closest_claim(result, _table())
    assert fields is not None and fields["clearly_closest"] is False


def test_the_source_is_unassessed_without_a_table_or_a_result(tmp_path: Path) -> None:
    from fixtures.run_context import run_context

    def row(source: AncestrySource) -> dict[str, object]:
        rows = source.collect(run_context(tmp_path)).rows
        return next(
            r.statement
            for r in rows
            if r.statement["statement_id"] == "ancestry:closest"
        )

    no_table = row(
        AncestrySource(None, None, None, {}, {}, closest=_result(), fine_table=None)
    )
    assert no_table["kind"] == "unassessed" and "ancestry_fine" in str(
        no_table["reason"]
    )
    missing = row(
        AncestrySource(None, None, None, {"closest": "not run: no fine reference"}, {})
    )
    assert missing["reason"] == "not run: no fine reference"
    done = row(
        AncestrySource(None, None, None, {}, {}, closest=_result(), fine_table=_table())
    )
    assert done["kind"] == "finding" and done["validity"] == "limited"
    assert done["actionable"] is False and done["exclusion"] is False
    # The table's own reason wins over the generic one when a result exists but no table does.
    why = "no current ancestry_fine table: its inputs changed"
    stale = row(
        AncestrySource(None, None, None, {"closest": why}, {}, closest=_result())
    )
    assert stale["reason"] == why
    # Every finding ends with the fixed sentence; an unassessed one does not claim it.
    assert str(done["reason"]).endswith(ANCESTRY_NOTE)
    assert ANCESTRY_NOTE not in str(no_table["reason"])


def test_a_named_small_group_shows_its_leave_one_out_count_only() -> None:
    result = _result(
        distances={"S": 0.05, "A": 0.5, "B": 0.9},
        groups={
            "S": {"n": 7, "spread": 0.2},
            "A": {"n": 30, "spread": 0.2},
            "B": {"n": 40, "spread": 0.2},
        },
    )
    small = {"S": {"n": 7, "right": 7, "tested": 7, "named": True}}
    _, reasons, _ = closest_claim(
        result, _table(small=small, accuracy={"A": [8, 10], "S": [4, 7]})
    )
    assert not any("held out, " in r for r in reasons)
    assert any("7 of 7 held-out" in r for r in reasons)


def test_the_too_few_samples_note_is_not_added_where_a_sentence_says_it_or_no_group_is_close() -> (
    None
):
    groups = {
        "S": {"n": 7, "spread": 0.2},
        "A": {"n": 30, "spread": 0.2},
        "B": {"n": 40, "spread": 0.2},
    }
    near_unnamed = _result(distances={"S": 0.05, "A": 0.5, "B": 0.9}, groups=groups)
    _, reasons, _ = closest_claim(near_unnamed, _table())
    assert TOO_FEW not in reasons
    far = _result(distances={"A": 2.0, "B": 2.5, "S": 3.0}, groups=groups)
    _, reasons, _ = closest_claim(far, _table())
    assert any("no reference group is close" in r for r in reasons)
    assert TOO_FEW not in reasons


def test_the_too_few_samples_note_is_added_to_an_unranked_statement_with_a_small_group() -> (
    None
):
    groups = {
        "S": {"n": 7, "spread": 0.2},
        "A": {"n": 30, "spread": 0.2},
        "B": {"n": 40, "spread": 0.2},
    }
    close = _result(distances={"A": 0.1, "B": 0.12, "S": 0.9}, groups=groups)
    fields, reasons, _ = closest_claim(close, _table())
    assert fields is not None and fields["clearly_closest"] is False
    assert TOO_FEW in reasons


def test_the_too_few_samples_note_is_not_added_to_a_clear_claim() -> None:
    result = _result(
        groups={
            "A": {"n": 30, "spread": 0.2},
            "B": {"n": 40, "spread": 0.2},
            "S": {"n": 7, "spread": 0.2},
        },
        distances={"A": 0.1, "B": 0.5, "S": 0.9},
    )
    fields, reasons, _ = closest_claim(result, _table())
    assert fields is not None and fields["clearly_closest"] is True
    assert TOO_FEW not in reasons


# --- the second reference's rule -------------------------------------------------------------

G = extended.GROUP
NAMING = {
    "named": True,
    "held_out": [200, 200],
    "reference_people": 278,
    "others": [0, 4016],
    "sites": 34727,
}
SAID_1 = S1.format(group=G, **NAMING)
SAID_2 = S2.format(group=G, n=7, reference_people=278)
ON_IT = {"first": G, "genotyped": 0.95}
ELSEWHERE = {"first": "B", "genotyped": 0.95}


def _gated(**kw: object) -> AncestryFineTable:
    """A table whose leave-one-out check names the group and whose gate names it."""
    small = {G: {"n": 7, "right": 7, "tested": 7, "named": True}}
    return _table(**{"small": small, "extended": NAMING, **kw})


def _with_group(first: float = 0.05, **kw: object) -> dict[str, object]:
    """Main's result with the group at distance `first`, A and B behind it."""
    return _result(
        distances={G: first, "A": 0.5, "B": 0.9},
        groups={
            G: {"n": 7, "spread": 0.2},
            "A": {"n": 30, "spread": 0.2},
            "B": {"n": 40, "spread": 0.2},
        },
        **kw,
    )


def _loo(reasons: list[str]) -> list[str]:
    return [r for r in reasons if "supported by" in r]


def test_the_rule_returns_mains_claim_without_a_gate() -> None:
    table = _gated(extended=None)
    mains = closest_claim(_with_group(), table)
    assert mains[0] is not None and mains[0]["clearly_closest"] is True
    assert closest_claim(_with_group(), table, ON_IT) == mains


def test_the_rule_returns_mains_claim_with_a_failed_gate() -> None:
    table = _gated(extended=NAMING | {"named": False})
    assert closest_claim(_with_group(), table, ON_IT) == closest_claim(
        _with_group(), table
    )


def test_the_rule_returns_mains_claim_without_a_step_result() -> None:
    fields, reasons, why = closest_claim(_with_group(), _gated())
    assert closest_claim(_with_group(), _gated(), None) == (fields, reasons, why)
    assert fields is not None and "independent_check" not in fields
    assert fields["clearly_closest"] is True and len(_loo(reasons)) == 1


def test_the_rule_returns_mains_claim_under_the_overlap() -> None:
    low = ON_IT | {"genotyped": MIN_OVERLAP - 0.01}
    assert closest_claim(_with_group(), _gated(), low) == closest_claim(
        _with_group(), _gated()
    )
    at = closest_claim(_with_group(), _gated(), ON_IT | {"genotyped": MIN_OVERLAP})
    assert at[0] is not None and "independent_check" in at[0]


def test_the_rule_confirmed_replaces_the_leave_one_out_sentence() -> None:
    mains_fields, mains_reasons, _ = closest_claim(_with_group(0.45), _gated())
    fields, reasons, why = closest_claim(_with_group(0.45), _gated(), ON_IT)
    assert why is None and fields is not None and mains_fields is not None
    assert fields == mains_fields | {
        "independent_check": {"group": G, "status": "confirmed"}
    }
    (loo,) = _loo(mains_reasons)
    assert reasons == [SAID_1 if r == loo else r for r in mains_reasons]
    assert SAID_1 == (
        f"{G} is your nearest group in a second reference with 278 people of that group,"
        " most of them genotyped on an array (34727 sites); of 200 further such people"
        " held out, 200 had it as their nearest group, and 0 of 4016 held-out people of"
        " other groups did. The added people were genotyped on an array, not sequenced."
    )


def test_the_rule_confirmed_when_main_does_not_list_the_group() -> None:
    mains_fields, mains_reasons, _ = closest_claim(_result(), _gated())
    fields, reasons, _ = closest_claim(_result(), _gated(), ON_IT)
    assert fields is not None and mains_fields is not None
    assert fields == mains_fields | {
        "independent_check": {"group": G, "status": "confirmed"}
    }
    assert fields["clearly_closest"] is True  # A's, by main's reference
    assert reasons == [*mains_reasons, SAID_1]


def test_the_rule_adds_nothing_where_main_finds_no_group_close() -> None:
    far = _result(distances={"A": 2.0, "B": 2.5, "C": 3.0})
    mains = closest_claim(far, _gated())
    assert mains[0] is not None and mains[0]["no_close_group"] is True
    assert closest_claim(far, _gated(), ON_IT) == mains
    assert closest_claim(far, _gated(), ELSEWHERE) == mains


def test_the_rule_confirmed_is_never_clearly_closest() -> None:
    fields, reasons, _ = closest_claim(_with_group(), _gated(), ON_IT)
    assert fields is not None and fields["clearly_closest"] is False
    assert [g["group"] for g in fields["closest"]] == [G, "A", "B"]  # type: ignore[index]
    assert not any(r.startswith("clearly closest") for r in reasons)
    assert "not clearly closest: the nearest groups are listed, not ranked" in reasons
    assert SAID_1 in reasons and _loo(reasons) == []


def test_the_rule_reads_the_nearest_group_and_no_distance() -> None:
    """Confirmed is the nearest group alone: a distance bound measured on array genotypes
    did not carry to sequenced ones. A table or a step result written with the old keys is
    read, and the keys are ignored."""
    plain = closest_claim(_result(), _gated(), ON_IT)
    assert plain[0] is not None
    assert plain[0]["independent_check"] == {"group": G, "status": "confirmed"}
    old_table = _gated(extended=NAMING | {"outlier_scaled": 0.5})
    old_step = ON_IT | {"first_scaled": 99.0}
    assert closest_claim(_result(), old_table, old_step) == plain


def test_the_rule_never_says_not_nearest_of_a_person_nearest_to_the_group() -> None:
    """Whatever main's reference gives, a step result whose nearest group is the group never
    prints the not-nearest sentence or the not-confirmed status."""
    mains = [
        _result(),
        _with_group(),
        _with_group(0.45),
        _result(distances={"A": 2.0, "B": 2.5, "C": 3.0}),
    ]
    for main in mains:
        fields, reasons, _ = closest_claim(main, _gated(), ON_IT)
        assert fields is not None and SAID_2 not in reasons
        check = fields.get("independent_check", {"status": "confirmed"})
        assert check["status"] == "confirmed"  # type: ignore[index]


def test_the_rule_not_confirmed_keeps_the_group_listed_with_its_sentence() -> None:
    mains_fields, mains_reasons, _ = closest_claim(_with_group(0.45), _gated())
    fields, reasons, _ = closest_claim(_with_group(0.45), _gated(), ELSEWHERE)
    assert fields is not None and mains_fields is not None
    assert fields == mains_fields | {
        "independent_check": {"group": G, "status": "not_confirmed"}
    }
    (loo,) = _loo(mains_reasons)
    assert reasons == [SAID_2 if r == loo else r for r in mains_reasons]
    assert SAID_2 == (
        f"{G} is among the nearest groups by the panel's own 7 individuals, but in a"
        " second reference with 278 people of that group it is not your nearest group:"
        " not confirmed."
    )
    # Nearest in main's reference and not confirmed: listed, never clearly closest.
    fields, reasons, _ = closest_claim(_with_group(), _gated(), ELSEWHERE)
    assert fields is not None and fields["clearly_closest"] is False
    assert SAID_2 in reasons and not any(
        r.startswith("clearly closest") for r in reasons
    )


def test_the_rule_not_confirmed_and_not_listed_changes_nothing() -> None:
    assert closest_claim(_result(), _gated(), ELSEWHERE) == closest_claim(
        _result(), _gated()
    )


def test_the_calibration_row_refuses_without_the_reference(tmp_path: Path) -> None:
    from genokeeper.calibrate import build
    from genokeeper.pipeline import RunRefused

    assert "ancestry_fine" in build.ROWS
    with pytest.raises(RunRefused, match="build-fine-panel"):
        build._ancestry_fine(tmp_path, 1)  # pyright: ignore[reportPrivateUsage]


def test_to_bed_can_name_contigs_as_the_reference_does(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Without `--output-chr chr26` plink2 writes variant ids as `1:817186:G:A`, which a
    reference whose ids read `chr1:817186:G:A` does not match: every site is skipped."""
    from genokeeper.ancestry import admixture

    seen: list[list[str]] = []

    def fake(name: str, args: list[str], **kwargs: object) -> None:
        seen.append(args)
        (tmp_path / "out" / "t.bed").write_text("")

    monkeypatch.setattr(admixture, "run_container", fake)
    (tmp_path / "in").mkdir()
    (tmp_path / "in" / "t.vcf.gz").write_text("")
    admixture.to_bed(
        tmp_path / "in" / "t.vcf.gz", tmp_path / "out" / "t.bed", output_chr="chr26"
    )
    admixture.to_bed(tmp_path / "in" / "t.vcf.gz", tmp_path / "out" / "t.bed")
    assert seen[0][seen[0].index("--output-chr") + 1] == "chr26"
    assert "--output-chr" not in seen[1]


def test_plink2_runs_under_a_thread_and_memory_limit(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    seen: list[list[str]] = []
    monkeypatch.setattr(
        closest, "run_container", lambda name, command, **kw: seen.append(command)
    )
    closest._plink2(["--bfile", "/x"], [])  # pyright: ignore[reportPrivateUsage]
    assert seen == [["plink2", "--threads", "8", "--memory", "6000", "--bfile", "/x"]]
