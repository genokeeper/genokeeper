"""`ancestry.gse23636`: which of the cohort's sites the reference shares, and why the rest
do not (plink2's files are read as text; no container runs)."""

from pathlib import Path

from genokeeper.ancestry import gse23636
from genokeeper.ancestry.panel_fine import Site


def _site(pos: int, ref: str, alt: str) -> Site:
    return Site(pos, "chr1", pos, ref, alt, alt, ref)


def test_a_site_is_shared_when_the_alleles_agree_in_either_orientation() -> None:
    panel = {
        ("chr1", p): _site(p, r, a)
        for p, r, a in [
            (1, "G", "A"),
            (2, "G", "A"),
            (3, "G", "A"),
            (4, "G", "A"),
            (5, "G", "A"),
            (6, "G", "A"),
        ]
    }
    lifted = {f"rs{p}": ("chr1", p, "+") for p in range(1, 8)}
    cohort = {
        "rs1": ("A", "G"),  # the same pair
        "rs2": ("T", "C"),  # the other strand
        "rs3": ("A", "C"),  # a different pair
        "rs4": (".", "."),  # one allele only
        "rs5": ("A", "G"),  # too many missing
        "rs6": ("G", "A"),
    }
    missing = {"rs1": 0.0, "rs2": 0.01, "rs3": 0.0, "rs5": 0.5, "rs6": 0.05}
    kept, lost = gse23636.compare(cohort, lifted, panel, missing)
    assert [(s.pos, flipped) for _, s, flipped in kept] == [
        (1, False),
        (2, True),
        (6, False),
    ]
    assert lost["alleles differ"] == 1
    assert lost["not variable in the cohort"] == 1
    assert lost["not a site of the reference"] == 1  # rs7
    assert sum(lost.values()) == 4


def test_plink2_tables_are_read_by_column_name(tmp_path: Path) -> None:
    afreq = tmp_path / "a.afreq"
    afreq.write_text(
        "#CHROM\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n1\trs1\tA\tG\t0.3\t942\n"
    )
    vmiss = tmp_path / "a.vmiss"
    vmiss.write_text("#CHROM\tID\tMISSING_CT\tOBS_CT\tF_MISS\n1\trs1\t4\t942\t0.004\n")
    assert gse23636.read_frequencies(afreq) == {"rs1": ("A", "G")}
    assert gse23636.read_missing(vmiss) == {"rs1": 0.004}


def test_one_person_of_each_related_pair_goes_the_one_with_fewer_calls() -> None:
    rates = {"a": 0.99, "b": 0.98, "c": 0.995, "d": 0.99}
    pairs = [("a", "b", 0.25), ("b", "c", 0.2), ("c", "d", 0.01)]
    assert gse23636.drop_one_of_each_pair(pairs, rates, 0.0442) == {"b"}


def test_the_split_is_seeded_and_sized_by_the_design() -> None:
    people = [f"p{i:03d}" for i in range(400)]
    reference, test = gse23636.split(people) or ([], [])
    assert len(test) == 180 and len(reference) == 220
    assert set(reference).isdisjoint(test)
    assert gse23636.split(list(reversed(people))) == (reference, test)
    assert gse23636.split(people[:150]) is None  # a part under 100
    reference, test = gse23636.split([f"q{i}" for i in range(471)]) or ([], [])
    assert len(test) == 200 and len(reference) == 271


def test_the_command_line_has_a_prepare_option(monkeypatch, tmp_path) -> None:
    seen: list[str] = []
    monkeypatch.setattr(
        gse23636, "prepare", lambda lab, work: seen.append("prepare") or {}
    )
    monkeypatch.setattr(
        gse23636, "overlap", lambda lab, work: seen.append("overlap") or {}
    )
    monkeypatch.setattr(
        gse23636, "load_paths", lambda: type("P", (), {"lab": tmp_path})()
    )
    assert gse23636.main([str(tmp_path / "w"), "--prepare"]) == 0
    assert gse23636.main([str(tmp_path / "w")]) == 0
    assert seen == ["prepare", "overlap"]
