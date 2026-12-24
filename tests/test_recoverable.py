"""The recoverability rule: labels that leak into each other merge until each passes."""

from genokeeper.ancestry import recoverable as r


def _people() -> list[r.Person]:
    out: list[r.Person] = []
    for _ in range(4):
        out.append(
            ("A", {"A": 0.5, "B": 0.4, "C": 0.1})
        )  # A and B leak into each other
        out.append(("B", {"A": 0.4, "B": 0.5, "C": 0.1}))
        out.append(("C", {"A": 0.0, "B": 0.0, "C": 1.0}))
    return out


def test_leaking_labels_merge_and_the_clean_one_stays() -> None:
    parts = r.merge_path(_people(), 0.8)
    assert [p.members for p in parts] == [("A", "B"), ("C",)]
    assert all(p.recovery >= 0.8 for p in parts)
    assert parts[0].n == 8 and parts[1].above_half == 1.0


def test_a_low_threshold_merges_nothing() -> None:
    assert [p.members for p in r.merge_path(_people(), 0.4)] == [("A",), ("B",), ("C",)]


def test_a_label_without_held_out_individuals_cannot_pass() -> None:
    people: list[r.Person] = [("A", {"A": 0.9, "Z": 0.1})] * 3
    assert [p.members for p in r.merge_path(people, 0.8)] == [("A", "Z")]


def test_rebuild_trains_on_the_old_people_and_projects_the_old_held_out(
    tmp_path, monkeypatch
) -> None:
    import json

    from genokeeper.ancestry import fine_admixture as fa

    ref = tmp_path / "ref"
    ref.mkdir()
    fam = [("A", "a1"), ("A", "a2"), ("B", "b1"), ("B", "b2"), ("A", "new")]
    (ref / "pruned.fam").write_text("".join(f"{g} {i} 0 0 0 -9\n" for g, i in fam))
    labels = tmp_path / "labels"
    labels.mkdir()
    (labels / "groups.json").write_text(
        json.dumps({"K": 2, "groups": {"A": 1, "B": 2}})
    )
    train = tmp_path / "train.txt"
    train.write_text("A\ta1\nB\tb1\n")
    held = tmp_path / "held.txt"
    held.write_text("A\ta2\nB\tb2\n")
    built: dict[str, object] = {}

    def subset(bed, keep, out):
        rows = [line.split("\t") for line in keep.read_text().splitlines()]
        out.parent.mkdir(parents=True, exist_ok=True)
        out.with_suffix(".fam").write_text(
            "".join(f"{g} {i} 0 0 0 -9\n" for g, i in rows)
        )
        built.setdefault("kept", []).append([i.strip() for _, i in rows])  # type: ignore[union-attr]

    monkeypatch.setattr(r.closest, "subset_bed", subset)

    def build_p(_ref, merged, out, **_kw):
        built["p"] = merged
        out.mkdir(parents=True, exist_ok=True)
        (out / "groups.json").write_text(
            json.dumps({"K": 2, "groups": {"A": 1, "B": 2}})
        )

    monkeypatch.setattr(fa, "build_p", build_p)
    monkeypatch.setattr(fa, "p_ready", lambda d: False)
    monkeypatch.setattr(
        fa, "project", lambda *a, **k: [{"A": 0.9, "B": 0.1}, {"A": 0.2, "B": 0.8}]
    )
    people, sizes = r.rebuild(ref, labels, train, held, tmp_path / "w")
    assert built["kept"] == [["a1", "b1"], ["a2", "b2"]]  # "new" is in neither list
    assert [p[0] for p in people] == ["A", "B"] and sizes == {"A": 1, "B": 1}


def test_split_half_deals_the_largest_label_into_two_fake_labels(
    tmp_path, monkeypatch
) -> None:
    import json

    ref = tmp_path / "ref"
    ref.mkdir()
    (ref / "pruned.bed").write_bytes(b"x")
    (ref / "pruned.bim").write_text("")
    fam = [("A", f"a{i}") for i in range(6)] + [("B", f"b{i}") for i in range(2)]
    (ref / "pruned.fam").write_text("".join(f"{g} {i} 0 0 0 -9\n" for g, i in fam))
    labels = tmp_path / "labels"
    labels.mkdir()
    (labels / "groups.json").write_text(
        json.dumps({"K": 2, "groups": {"A": 1, "B": 2}})
    )
    seen: dict[str, object] = {}

    def fake(ref2, labels2, train, held, work):
        # the container mounts this folder alone: nothing in it may point outside it
        for name in ("pruned.bed", "pruned.bim", "pruned.fam"):
            assert (ref2 / name).resolve().parent == ref2.resolve(), name
        seen["fam"] = (ref2 / "pruned.fam").read_text().splitlines()
        seen["groups"] = json.loads((labels2 / "groups.json").read_text())["groups"]
        return [], {}

    monkeypatch.setattr(r, "rebuild", fake)
    r.split_half(ref, labels, tmp_path / "t", tmp_path / "h", tmp_path / "w")
    assert (ref / "pruned.bed").read_bytes() == b"x"  # the original is untouched
    assert sorted(seen["groups"]) == ["B", "HALF_A", "HALF_B"]  # type: ignore[arg-type]
    firsts = [line.split()[0] for line in seen["fam"]]  # type: ignore[union-attr]
    assert firsts.count("HALF_A") == 3 and firsts.count("HALF_B") == 3
    assert firsts[6:] == ["B", "B"]


def test_split_half_copies_when_a_hard_link_is_refused(tmp_path, monkeypatch) -> None:
    import json
    import os

    ref = tmp_path / "ref"
    ref.mkdir()
    (ref / "pruned.bed").write_bytes(b"x")
    (ref / "pruned.bim").write_text("v\n")
    (ref / "pruned.fam").write_text("A a0 0 0 0 -9\nA a1 0 0 0 -9\n")
    labels = tmp_path / "labels"
    labels.mkdir()
    (labels / "groups.json").write_text(json.dumps({"K": 1, "groups": {"A": 1}}))

    def refuse(src, dst):
        raise OSError("cross-device link")

    monkeypatch.setattr(os, "link", refuse)
    got: dict[str, bytes] = {}

    def fake(ref2, labels2, train, held, work):
        got["bed"] = (ref2 / "pruned.bed").read_bytes()
        assert not (ref2 / "pruned.bed").is_symlink()
        return [], {}

    monkeypatch.setattr(r, "rebuild", fake)
    r.split_half(ref, labels, tmp_path / "t", tmp_path / "h", tmp_path / "w")
    assert got["bed"] == b"x"
