"""The extended reference: the cohort's reference part appended to the panel's people."""

import random
from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest

from genokeeper.ancestry import closest, extended
from genokeeper.ancestry import fine_admixture as fa
from genokeeper.calibrate import ancestry_fine as af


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


def test_wilson_lower_end_and_the_naming_gate_at_the_designs_numbers() -> None:
    assert extended.wilson_low(200, 200) == pytest.approx(200 / (200 + 1.96**2))
    assert extended.wilson_low(0, 0) == 0.0
    # 180 of 200 is exactly 0.90 and its lower end (0.8505) clears 0.85
    assert extended.naming_gate(180, 200, True)["named"] is True
    assert extended.naming_gate(179, 200, True)["named"] is False  # 0.895
    # 18 of 20 is 0.90 but its lower end is far under 0.85
    gate = extended.naming_gate(18, 20, True)
    assert gate["share at least 0.90"] and not gate["lower end at least 0.85"]
    assert gate["named"] is False
    assert extended.naming_gate(199, 200, False)["named"] is False  # batch check failed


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


def _table(small_named: bool) -> af.AncestryFineTable:
    return af.AncestryFineTable(
        folds=5,
        seed=1,
        n_pc=20,
        replicates=10,
        sites=1,
        accuracy={"Other": [9, 10]},
        clear={},
        clear_factor=None,
        outlier_scaled=0.0,
        small={extended.GROUP: {"named": small_named}},
    )


def test_the_label_is_told_whatever_its_leave_one_out_count() -> None:
    assert extended._nameable(_table(False)) == {"Other", extended.GROUP}  # pyright: ignore[reportPrivateUsage]
    assert extended._nameable(_table(True)) == {"Other", extended.GROUP}  # pyright: ignore[reportPrivateUsage]


def test_five_fold_count_reads_the_kept_projections(tmp_path: Path) -> None:
    out, kept = tmp_path / "out", tmp_path / "keep"
    out.mkdir()
    people = [(extended.GROUP, f"a{i}") for i in range(20)] + [
        ("B", f"b{i}") for i in range(20)
    ]
    (out / "pruned.fam").write_text("".join(f"{g} {i} 0 0 0 -9\n" for g, i in people))
    header = "#FID IID " + " ".join(f"PC{k}_AVG" for k in range(1, closest.N_PC + 1))
    rows = [header]
    for g, i in people:
        x = 0.0 if g == extended.GROUP and i != "a0" else 10.0  # a0 sits with B
        rows.append(f"{g} {i} {x} " + " ".join(["0"] * (closest.N_PC - 1)))
    for k in range(af.FOLDS):
        folder = kept / f"fold{k}" / "all"
        folder.mkdir(parents=True)
        (folder / "score.sscore").write_text("\n".join(rows) + "\n")
    assert extended.five_fold(out, kept) == [19, 20]


def test_the_parameters_of_the_row_tests_are_the_ones_fixed_before_the_run() -> None:
    assert extended.NEIGHBOUR_MIN == 20
    assert extended.NEIGHBOUR_SHARE_MAX == 0.10 and extended.NEIGHBOUR_SPECIFIC == 0.90
    assert {"Italy", "Israel", "Yemen", "Turkey", "Georgia", "Spain", "Greece"} <= (
        extended.NEIGHBOUR_COUNTRIES
    )
    assert {"Iran", "Egypt"} <= extended.NEIGHBOUR_COUNTRIES
    assert not {"France", "Algeria", "Pakistan"} & extended.NEIGHBOUR_COUNTRIES
    assert extended.MIX_RATIOS == ("90:10", "70:30", "50:50")
    assert set(extended.MIX_RATIOS) <= set(af.MIXTURES)
    assert (extended.MIX_PER_RATIO, extended.MIX_ERROR_MAX) == (25, 0.08)
    assert extended.FURTHER_SEEDS == (
        20261224, 20261225, 20261226, 20261227, 20261228,
    )  # fmt: skip


def test_neighbours_are_labels_of_twenty_in_the_regions_by_modal_country(
    tmp_path: Path,
) -> None:
    people = (
        [("Italian_North.HO", f"i{k}", "Italy") for k in range(20)]
        + [("Few.HO", f"f{k}", "Spain") for k in range(19)]  # under 20
        + [("Iranian.HO", f"r{k}", "Iran") for k in range(30)]  # Iran is in the rule
        + [("Basque.HO", f"b{k}", "France") for k in range(20)]
        + [("Basque.HO", f"s{k}", "Spain") for k in range(9)]  # modal France
        + [("Georgian.HO", f"g{k}", "Georgia") for k in range(10)]
        + [("Georgian.HO", f"t{k}", "Turkey") for k in range(10)]
        + [(extended.GROUP, f"a{k}", "Israel") for k in range(25)]  # never its own
        + [(extended.GROUP, f"c{k}", "n/a") for k in range(5)]  # the cohort's people
    )
    out = tmp_path / "out"
    out.mkdir()
    (out / "pruned.fam").write_text(
        "".join(f"{g} {i} 0 0 0 -9\n" for g, i, _ in people)
    )
    janno = tmp_path / "x.janno"
    janno.write_text(
        "Poseidon_ID\tCountry\n" + "".join(f"{i}\t{c}\n" for _, i, c in people)
    )
    assert extended.neighbours(out, janno) == {
        "Georgian.HO": 20,
        "Iranian.HO": 30,
        "Italian_North.HO": 20,
    }


def test_the_mixtures_are_drawn_in_the_order_the_parameters_give() -> None:
    by_label = {
        "N1": [("n1a", [0, 1, 2, 1]), ("n1b", [2, 2, 0, 1])],
        "N2": [("n2a", [1, 1, 1, 1])],
    }
    test = {"t1": [2, 0, 0, 1], "t2": [0, 2, 1, 0]}
    drawn = extended.draw_mixtures(by_label, test, random.Random(af.SEED))
    assert [d[0] for d in drawn] == [
        r for r in extended.MIX_RATIOS for _ in range(extended.MIX_PER_RATIO)
    ]
    assert extended.draw_mixtures(by_label, test, random.Random(af.SEED)) == drawn
    rng = random.Random(af.SEED)
    label = rng.choice(sorted(by_label))
    iid, dosage = rng.choice(by_label[label])
    pid = rng.choice(sorted(test))
    first = af._mix([test[pid], dosage], af.MIXTURES["90:10"], rng)  # pyright: ignore[reportPrivateUsage]
    assert drawn[0] == ("90:10", label, iid, pid, first)
    assert {d[1] for d in drawn} <= set(by_label)


def test_sites_with_a_call_rate_under_98_percent_in_either_source() -> None:
    got = extended.flag_sites(
        {"a": 0.0, "b": 0.03, "c": 0.02, "d": 0.0},
        {"a": 0.0, "b": 0.0, "c": 0.0, "d": 0.5},
    )
    assert got["shared sites"] == 4
    assert (
        got["call rate under 0.98 in the panel's people"] == 1
    )  # b; 0.02 is not under
    assert got["in the cohort"] == 1 and got["in either"] == 2
    assert got["fraction in either"] == 0.5


def test_accuracy_gap_pools_the_groups_both_tables_hold() -> None:
    full, ext = _table(False), _table(False)
    full = replace(full, accuracy={"A": [90, 100], "B": [10, 20], "C": [1, 1]})
    ext = replace(ext, accuracy={"A": [88, 100], "B": [11, 20], "D": [0, 9]})
    got = extended.accuracy_gap(full, ext)
    assert got["groups in both"] == 2
    assert got["full-panel model [right, total]"] == [100, 120]
    assert got["extended model [right, total]"] == [99, 120]
    assert got["difference, extended minus full, in points"] == -0.83
    assert got["within 3 points"] is True
    far = replace(ext, accuracy={"A": [80, 100], "B": [11, 20]})
    assert extended.accuracy_gap(full, far)["within 3 points"] is False


def test_false_naming_counts_other_groups_people_whose_nearest_group_is_the_label(
    tmp_path: Path,
) -> None:
    out, kept = tmp_path / "out", tmp_path / "keep"
    out.mkdir()
    people = (
        [(extended.GROUP, f"a{i}") for i in range(20)]
        + [("B", f"b{i}") for i in range(20)]
        + [("C", f"c{i}") for i in range(20)]
        + [("Jew_Q.HO", f"q{i}") for i in range(20)]
    )
    (out / "pruned.fam").write_text("".join(f"{g} {i} 0 0 0 -9\n" for g, i in people))
    header = "#FID IID " + " ".join(f"PC{k}_AVG" for k in range(1, closest.N_PC + 1))
    rows = [header]
    for g, i in people:
        x = {extended.GROUP: 0.0, "B": 10.0, "C": 20.0, "Jew_Q.HO": 30.0}[g]
        if i == "b0":
            x = 0.1  # one B person sits on the Ashkenazi group
        rows.append(f"{g} {i} {x} " + " ".join(["0"] * (closest.N_PC - 1)))
    for k in range(af.FOLDS):
        folder = kept / f"fold{k}" / "all"
        folder.mkdir(parents=True)
        (folder / "score.sscore").write_text("\n".join(rows) + "\n")
    got = extended.false_naming(out, kept, {"C": 20})
    assert got["people of other groups"] == 60
    assert got["with the Ashkenazi group nearest"] == 1
    assert got["per group [named, tested]"] == {
        "B": [1, 20],
        "C": [0, 20],
        "Jew_Q.HO": [0, 20],
    }
    # the positive control: the same function counts the Ashkenazi group's own people, and
    # agrees with the five-fold figure computed from the same files
    own = got[
        "positive control, the Ashkenazi group's own held-out people [named, tested]"
    ]
    assert own == [20, 20] == extended.five_fold(out, kept)
    assert got["with the Ashkenazi group nearest"] > 0  # the count can leave zero


def test_the_label_alone_reports_where_its_people_s_shares_went() -> None:
    held = [
        (extended.GROUP, {extended.GROUP: 0.6, "X": 0.4}),
        (extended.GROUP, {extended.GROUP: 0.2, "X": 0.8}),
        ("Y", {"Y": 1.0}),
    ]
    got = extended.label_alone(held)
    assert got["people"] == 2
    assert got["mean share per label"] == {extended.GROUP: 0.4, "X": 0.6}
    assert got["largest share per label (people)"] == {extended.GROUP: 1, "X": 1}
    assert extended.label_alone([("Y", {"Y": 1.0})]) == {"people": 0}


def test_the_trio_is_not_scored_without_its_benchmark_sets(tmp_path: Path) -> None:
    got = extended.trio_scores(_table(True), tmp_path / "out", tmp_path / "w", tmp_path)
    assert got["computed"] is False


def test_the_controls_are_hg001_and_hg005_under_their_published_names(
    tmp_path: Path,
) -> None:
    from genokeeper.ancestry import trio

    members = {m.sample: m for m in trio.control_members(tmp_path)}
    assert set(members) == {"HG001", "HG005"}
    assert members["HG001"].vcf == (
        tmp_path / "giab/HG001-v4.2.1-GRCh38/HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
    )
    assert members["HG005"].bed.name == "HG005_GRCh38_1_22_v4.2.1_benchmark.bed"
    for m in trio.trio_members(
        tmp_path
    ):  # the trio's files exist, the controls' do not
        m.vcf.parent.mkdir(parents=True, exist_ok=True)
        m.vcf.touch()
        m.bed.touch()
    got = extended.trio_scores(
        _table(True), tmp_path / "out", tmp_path / "w", tmp_path, list(members.values())
    )
    assert got["computed"] is False  # the given samples are scored, not the trio


def test_the_spread_figures_are_median_min_max_and_empty_for_none() -> None:
    assert extended._spread([3.0, 1.0, 2.0, 10.0]) == [2.5, 1.0, 10.0]  # pyright: ignore[reportPrivateUsage]
    assert extended._spread([]) == []  # pyright: ignore[reportPrivateUsage]


# --- the scored people, with the projections replaced by known coordinates -------------------


def _scored_reference(tmp_path: Path) -> Path:
    """A reference folder of six sites and four centres on the first axis: the label at 0
    (spread 1), X at 1 (spread 2), Y at 5 and Z at 3 (a group that cannot be named)."""
    import json

    out = tmp_path / "ref"
    out.mkdir()
    (out / "pruned.bim").write_text(
        "".join(f"1\tv{k}\t0\t{k + 1}\tG\tA\n" for k in range(6))
    )
    center = [0.0] * closest.N_PC

    def at(x: float) -> list[float]:
        return [x, *center[1:]]

    (out / closest.CENTROIDS).write_text(
        json.dumps(
            {
                extended.GROUP: {"n": 20, "center": at(0.0), "spread": 1.0},
                "X": {"n": 20, "center": at(1.0), "spread": 2.0},
                "Y": {"n": 20, "center": at(5.0), "spread": 1.0},
                "Z": {"n": 20, "center": at(3.0), "spread": 1.0},  # cannot be named
            }
        )
    )
    return out


def _fake_projection(monkeypatch, where: dict[str, float], seen: dict) -> None:
    """`closest.project` answers from `where` (the first axis of each person), the repeats
    shifted a little, and records the dosages of the bed it is given."""

    def at(x: float) -> list[float]:
        return [x, *([0.0] * (closest.N_PC - 1))]

    def project(bed, pca, out, *, keep=None, extract=None):
        names = [
            line.split()[1] for line in bed.with_suffix(".fam").read_text().splitlines()
        ]
        if extract is None and bed.is_file():
            seen["dosages"] = dict(
                zip(names, fa.read_dosages(bed, len(names), range(len(names))).values())
            )
            seen["order"] = names
        shift = (
            0.0
            if extract is None
            else 0.01
            * int(extract.stem.removeprefix("sites").removeprefix("test-sites") or 0)
        )
        return {n: at(where[n] + shift) for n in names}

    monkeypatch.setattr(closest, "project", project)
    monkeypatch.setattr(
        closest,
        "block_subsets",
        lambda bim, n=10: [["v0", "v1"], ["v2", "v3"], ["v4", "v5"]],
    )


def test_trio_scores_scores_the_given_people_as_the_benchmark_gives_them(
    tmp_path: Path, monkeypatch
) -> None:
    from genokeeper.ancestry import trio

    out = _scored_reference(tmp_path)
    here = []
    for name in ("P1", "P2", "P3"):
        m = trio.TrioMember(name, tmp_path / f"{name}.vcf.gz", tmp_path / f"{name}.bed")
        if name != "P3":  # P3's files are absent
            m.vcf.touch()
            m.bed.touch()
        here.append(m)
    genotypes = {
        "P1": ["0/0", "0/1", "1/1", "./.", "0/0", "1/1"],
        "P2": ["0/1"] * 6,
        "P3": ["./."] * 6,
    }
    asked: list[Any] = []

    def fake_genotypes(member, sites):
        asked.append(sites)
        return genotypes[member.sample]

    monkeypatch.setattr(trio, "genotypes", fake_genotypes)
    monkeypatch.setattr(
        trio, "trio_members", lambda lab: pytest.fail("the given people were not used")
    )
    seen: dict = {}
    _fake_projection(monkeypatch, {"P1": 0.2, "P2": 3.4, "P3": 9.0}, seen)
    table = replace(
        _table(True), outlier_scaled=99.0, accuracy={"X": [9, 10], "Y": [9, 10]}
    )
    got = extended.trio_scores(table, out, tmp_path / "w", tmp_path, here, "t")
    people = got["people"]
    assert set(people) == {"P1", "P2"}  # P3 is left out, not scored as all missing
    assert asked[0][0] == ("chr1", 1, "A", "G")  # REF is the bim's second allele
    assert seen["dosages"]["P1"] == [0, 1, 2, None, 0, 2]
    assert seen["dosages"]["P2"] == [1] * 6
    p1, p2 = people["P1"], people["P2"]
    assert (p1["sites with a genotype"], p1["fraction of the sites"]) == (5, 0.8333)
    assert (p2["sites with a genotype"], p2["fraction of the sites"]) == (6, 1.0)
    assert (p1["nearest group"], p1["second group"]) == (extended.GROUP, "X")
    assert (p2["nearest group"], p2["second group"]) == ("Z", "Y")
    assert (p1["nearest named group"], p2["nearest named group"]) == (
        extended.GROUP,
        "Y",
    )
    assert p2["told"] == "unnamed"
    assert p1["first group's distance in its spreads"] == 0.2
    assert p1["gap to the second group"] == 0.6
    # without a list the trio's own members are read
    monkeypatch.setattr(trio, "trio_members", lambda lab: [here[1]])
    assert set(
        extended.trio_scores(table, out, tmp_path / "w2", tmp_path)["people"]
    ) == {"P2"}


def test_read_sites_names_the_bims_second_allele_the_reference(tmp_path: Path) -> None:
    from genokeeper.ancestry import trio

    bim = tmp_path / "r.bim"
    bim.write_text("1\tv\t0\t5\tG\tA\n")
    assert trio.read_sites(bim) == [("chr1", 5, "A", "G")]


def test_the_scale_figures_are_over_the_people_not_over_one_persons_repeats(
    tmp_path: Path, monkeypatch
) -> None:
    out = _scored_reference(tmp_path)
    where = {"a": 0.2, "b": -0.4, "c": 0.1, "d": 0.3}
    _fake_projection(monkeypatch, where, {})
    table = replace(_table(True), outlier_scaled=99.0, accuracy={"X": [9, 10]})
    (tmp_path / "w").mkdir()
    (tmp_path / "test.fam").write_text("".join(f"0 {n} 0 0 0 -9\n" for n in where))
    got = extended._verdicts(  # pyright: ignore[reportPrivateUsage]
        table, out, tmp_path / "test.bed", tmp_path / "w", 4
    )
    assert got["first group's distance in its spreads (median, min, max)"] == [
        0.25,
        0.1,
        0.4,
    ]
    assert got["gap to the second group (median, min, max)"] == [0.7, 0.4, 1.0]
    assert got["nearest group is the Ashkenazi group"] == 4


def test_false_naming_uses_each_folds_own_centres(tmp_path: Path) -> None:
    """The label's people of fold 0 sit far out, so the centre built without fold 0 and the
    centre built without another fold differ: one person is the label's nearest only by the
    latter."""
    out, kept = tmp_path / "out", tmp_path / "keep"
    out.mkdir()
    people = (
        [(extended.GROUP, f"a{i}") for i in range(20)]
        + [("B", f"b{i}") for i in range(20)]
        + [("D", f"d{i}") for i in range(20)]
    )
    (out / "pruned.fam").write_text("".join(f"{g} {i} 0 0 0 -9\n" for g, i in people))
    fold_of = af.assign_folds(people)
    special = next(i for g, i in people if g == "B" and fold_of[i] != 0)
    where: dict[str, float] = {}
    for g, i in people:
        where[i] = {extended.GROUP: 0.0, "B": 10.0, "D": -8.0}[g]
        if g == extended.GROUP and fold_of[i] == 0:
            where[i] = -20.0
    where[special] = -6.0
    header = "#FID IID " + " ".join(f"PC{k}_AVG" for k in range(1, closest.N_PC + 1))
    rows = [header] + [
        f"{g} {i} {where[i]} " + " ".join(["0"] * (closest.N_PC - 1)) for g, i in people
    ]
    for k in range(af.FOLDS):
        folder = kept / f"fold{k}" / "all"
        folder.mkdir(parents=True)
        (folder / "score.sscore").write_text("\n".join(rows) + "\n")
    got = extended.false_naming(out, kept, {})

    def brute(train_fold_of_k) -> int:
        n = 0
        for k in range(af.FOLDS):
            train = {i for _, i in people if fold_of[i] != train_fold_of_k(k)}
            mean = {}
            for grp in (extended.GROUP, "B", "D"):
                xs = [where[i] for g, i in people if g == grp and i in train]
                mean[grp] = sum(xs) / len(xs)
            for g, i in people:
                if g != extended.GROUP and fold_of[i] == k:
                    n += (
                        min(mean, key=lambda m: abs(where[i] - mean[m]))
                        == extended.GROUP
                    )
        return n

    expected = brute(lambda k: k)
    assert got["with the Ashkenazi group nearest"] == expected
    assert expected != brute(
        lambda k: 0
    )  # the first fold's centres would give another count
