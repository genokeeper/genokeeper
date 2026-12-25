"""`ancestry.gse23636`: the pinned download, which of the cohort's sites the reference
shares and why the rest do not, and the split (plink2's files are read as text; no
container runs)."""

import gzip
import io
from pathlib import Path

import pytest

from genokeeper.ancestry import closest, gse23636, panel_fine
from genokeeper.ancestry.panel_fine import Site

CHAIN = """\
chain 1000 chr1 100 + 0 50 chr1 100 + 10 60 1
50

chain 900 chr2 100 + 0 50 chr2 100 - 0 50 2
50

chain 800 chr3 100 + 0 20 chrX 100 + 0 20 3
20

chain 700 chr4 100 + 0 20 chr1 100 + 10 30 4
20

"""


def _site(pos: int, ref: str, alt: str) -> Site:
    return Site(pos, "chr1", pos, ref, alt, alt, ref)


def test_a_file_that_is_not_the_pinned_one_is_refused_until_the_cleaning_is_rerun(
    tmp_path: Path,
) -> None:
    source = tmp_path / "source"
    source.mkdir()
    (source / gse23636.PINS[0].name).write_bytes(b"tampered")
    with pytest.raises(ValueError, match="cleaning.*must be run again before a pin"):
        gse23636.fetch_cohort(source, opener=lambda _url: io.BytesIO(b"tampered"))
    assert not list(source.glob("*.part"))

    def offline(_url: str) -> io.BytesIO:
        raise OSError("no route")

    with pytest.raises(ValueError, match="cannot download") as refused:
        gse23636.fetch_cohort(tmp_path / "other", opener=offline)
    assert "cleaning" not in str(refused.value)


def test_fetch_takes_other_pins(tmp_path: Path) -> None:
    pin = panel_fine.Pinned("other.gz", "https://example.test/other.gz", "0" * 64)
    with pytest.raises(ValueError, match=r"other\.gz: its sha256 is not the pinned"):
        panel_fine.fetch(tmp_path, opener=lambda _url: io.BytesIO(b"x"), pins=(pin,))
    assert list(tmp_path.iterdir()) == []


def test_a_site_is_shared_when_the_alleles_agree_in_either_orientation() -> None:
    panel = {("chr1", p): _site(p, "G", "A") for p in range(1, 7)}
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


def test_the_cohort_map_is_lifted_and_each_lost_site_counted(tmp_path: Path) -> None:
    chain, sites = tmp_path / "x.chain", tmp_path / "x.map.gz"
    chain.write_text(CHAIN)
    with gzip.open(sites, "wt") as handle:
        handle.write(
            "1 rs1 0 5\n"
            "1 rs2 0 7\n4 rs3 0 7\n"  # both land on chr1:17
            "2 rs4 0 21\n"  # the reverse strand
            "3 rs5 0 5\n"  # onto chrX
            "1 rs6 0 90\n"  # outside every chain
        )
    lifted, dropped = gse23636.lift_cohort_map(sites, chain)
    assert lifted == {"rs1": ("chr1", 15, "+"), "rs4": ("chr2", 80, "-")}
    assert dropped == {
        "shared position": 2,
        "maps off the autosomes": 1,
        "unmapped or multiply mapped": 1,
    }


def test_only_the_flipped_sites_get_the_other_strands_alleles(tmp_path: Path) -> None:
    pvar, out = tmp_path / "c.pvar", tmp_path / "flip.txt"
    pvar.write_text("#CHROM\tPOS\tID\tREF\tALT\n1\t5\ta\tT\tC\n1\t6\tb\tG\tA\n")
    gse23636._write_complements(pvar, {"a"}, out)  # pyright: ignore[reportPrivateUsage]
    assert out.read_text() == "a\tT\tC\tA\tG\n"


def test_the_split_is_seeded_and_refuses_small_parts() -> None:
    people = [f"p{k}" for k in range(471)]
    reference, test = gse23636.split(people) or ([], [])
    assert (len(reference), len(test)) == (271, 200)
    assert set(reference) | set(test) == set(people)
    assert gse23636.split(list(reversed(people))) == (reference, test)
    assert gse23636.split(people, seed=1) != (reference, test)
    assert gse23636.split(people[:180]) is None  # a test part of 81


def test_plink2_runs_under_the_shared_thread_and_memory_limit(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: list[list[str]] = []
    monkeypatch.setattr(
        closest, "run_container", lambda _name, command, **_kw: seen.append(command)
    )
    gse23636._plink2(["--x"], tmp_path)  # pyright: ignore[reportPrivateUsage]
    assert seen == [["plink2", "--threads", "8", "--memory", "6000", "--x"]]


def test_the_cohort_is_written_on_the_references_strand_and_reference_allele(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The two plink2 steps that make the cohort's alleles the reference's: the complement of
    the sites the array read on the other strand, then REF set to the FASTA's base."""
    ref, work = tmp_path / "ref", tmp_path / "work"
    ref.mkdir()
    work.mkdir()
    (ref / "pruned.bim").write_text(
        "1\tchr1:10:G:A\t0\t10\tA\tG\n1\tchr1:20:C:T\t0\t20\tT\tC\n"
    )
    (work / gse23636.SHARED_TABLE).write_text(
        "rs1\tchr1:10:G:A\tchr1\t10\tG\t0\n"
        "rs2\tchr1:20:C:T\tchr1\t20\tC\t1\n"
        "rs3\tchr1:30:C:T\tchr1\t30\tC\t1\n"  # not a site of this reference
    )
    seen: list[list[str]] = []
    written = [(ref / "pruned.bim").read_text()]  # what the last step leaves as the bim

    def plink2(args: list[str], _work: Path) -> None:
        seen.append(list(args))
        if args[-1] == "/work/c3":
            (work / "c3.pvar").write_text(
                "#CHROM\tPOS\tID\tREF\tALT\n"
                "1\t10\tchr1:10:G:A\tG\tA\n1\t20\tchr1:20:C:T\tG\tA\n"
            )
        if args[-1] == "/work/cohort":
            (work / "cohort.bim").write_text(written[0])

    monkeypatch.setattr(gse23636, "_plink2", plink2)
    assert gse23636.write_cohort(ref, work) == work / "cohort.bed"
    flip, to_ref = seen[3], seen[4]
    assert flip[flip.index("--update-alleles") + 1] == "/work/flip.txt"
    assert (work / "flip.txt").read_text() == "chr1:20:C:T\tG\tA\tC\tT\n"
    assert to_ref[to_ref.index("--ref-allele") + 1 :][:3] == ["/work/ref.txt", "2", "1"]
    assert (work / "ref.txt").read_text() == "chr1:10:G:A\tG\nchr1:20:C:T\tC\n"
    assert to_ref[0:2] == ["--pfile", "/work/c4"] and flip[-1] == "/work/c4"
    # What plink2 wrote is compared with the reference's alleles at every site: a site left
    # the other way round, or left out, refuses the cohort.
    swapped = "1\tchr1:10:G:A\t0\t10\tA\tG\n1\tchr1:20:C:T\t0\t20\tC\tT\n"
    for text, differ in ((swapped, 1), ("1\tchr1:10:G:A\t0\t10\tA\tG\n", 1), ("", 2)):
        written[0] = text
        with pytest.raises(ValueError, match=f"differ .* at {differ} of 2 sites"):
            gse23636.write_cohort(ref, work)
