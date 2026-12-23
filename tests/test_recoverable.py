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
