"""The fine reference's build (`genokeeper.ancestry.panel_fine`): the pinned download, the
individuals kept, the lift to GRCh38 and the FASTA's allele check, on a fixture built here
(a 100-base genome and two chain files); plink2 is a recording stand-in."""

import hashlib
import io
from collections.abc import Sequence
from pathlib import Path
from typing import IO, Any

import pysam
import pytest

from genokeeper.ancestry import panel_fine
from genokeeper.ancestry.panel_fine import Individual, Pinned

# chr1: 100 bases, 0-based 9 = A, 19 = G, 29 = C, 39 = T, 49 = A; the rest T.
SEQ = {
    "chr1": "T" * 9
    + "A"
    + "T" * 9
    + "G"
    + "T" * 9
    + "C"
    + "T" * 9
    + "T"
    + "T" * 9
    + "A"
    + "T" * 50
}
SEQ["chr2"] = "A" * 30 + "G" * 70
CHAIN = """\
chain 1000 chr1 100 + 0 40 chr1 100 + 0 40 1
40

chain 900 chr2 100 + 0 50 chr2 100 - 0 50 2
50

chain 800 chr3 100 + 0 20 chrUn_x 100 + 0 20 3
20

chain 700 chr4 100 + 0 20 chr4 100 + 0 20 4
20

chain 600 chr4 100 + 0 20 chr4 100 + 30 50 5
20

"""


def _fasta(tmp_path: Path) -> Path:
    path = tmp_path / "ref.fa"
    path.write_text(
        "".join(f">{c}\n{s}\n" for c, s in SEQ.items())
        + ">chr3\n"
        + "A" * 100
        + "\n>chr4\n"
        + "C" * 100
        + "\n"
    )
    pysam.faidx(str(path))  # type: ignore[attr-defined]
    return path


def _bim(tmp_path: Path, rows: Sequence[str]) -> Path:
    path = tmp_path / "x.bim"
    path.write_text("".join(r.replace(" ", "\t") + "\n" for r in rows))
    return path


def test_lift_sites_counts_each_cause(tmp_path: Path) -> None:
    chain = tmp_path / "x.chain"
    chain.write_text(CHAIN)
    bim = _bim(
        tmp_path,
        [
            "1 a 0 10 A G",  # forward: pos 10 is A on chr1 -> ref A, alt G
            "1 b 0 20 C G",  # palindromic
            "1 c 0 30 A T",  # palindromic
            "1 d 0 60 A G",  # unmapped: chain ends at 40
            "1 e 0 40 G C",  # palindromic
            "1 f 0 35 A G",  # base T is neither allele
            "1 g 0 11 AT G",  # not a plain SNV
            "23 h 0 11 A G",  # not autosomal
            "2 i 0 21 T C",  # reverse strand: 21 -> 100-1-20 = 79 (0-based) -> pos 80, G; alleles A, G
            "3 j 0 5 A G",  # maps to chrUn_x
            "4 k 0 5 C A",  # two chains cover it: multiply mapped
            "1 l 0 10 A C",  # shares position 10 with the first row
        ],
    )
    sites, dropped = panel_fine.lift_sites(bim, chain, _fasta(tmp_path))
    assert [(s.chrom, s.pos, s.ref, s.alt, s.a1, s.a2) for s in sites] == [
        ("chr2", 80, "G", "A", "A", "G"),
    ]
    assert dict(dropped) == {
        "palindromic (A/T or C/G)": 3,
        "unmapped": 1,
        "reference base not an allele": 1,
        "not a plain SNV": 1,
        "not autosomal": 1,
        "maps off the autosomes": 1,
        "multiply mapped": 1,
        "shared position": 2,
    }
    assert sites[0].index == 8 and sites[0].id == "chr2:80:G:A"


def test_lift_sites_keeps_a_forward_site(tmp_path: Path) -> None:
    chain = tmp_path / "x.chain"
    chain.write_text(CHAIN)
    sites, dropped = panel_fine.lift_sites(
        _bim(tmp_path, ["1 a 0 10 G A", "1 b 0 20 G A"]), chain, _fasta(tmp_path)
    )
    assert not dropped
    assert [(s.pos, s.ref, s.alt) for s in sites] == [(10, "A", "G"), (20, "G", "A")]


def test_write_lifted_bim_keeps_every_row(tmp_path: Path) -> None:
    chain = tmp_path / "x.chain"
    chain.write_text(CHAIN)
    bim = _bim(tmp_path, ["1 a 0 10 G A", "1 b 0 60 A G"])
    sites, _ = panel_fine.lift_sites(bim, chain, _fasta(tmp_path))
    out = panel_fine.write_lifted_bim(bim, sites, tmp_path / "lifted.bim")
    assert out.read_text().splitlines() == [
        "1\tchr1:10:A:G\t0\t10\tG\tA",
        "0\tdropped1\t0\t0\tA\tG",
    ]


# --- individuals ----------------------------------------------------------------------------


def _package(tmp_path: Path, rows: Sequence[tuple[str, str, str]]) -> tuple[Path, Path]:
    fam, janno = tmp_path / "x.fam", tmp_path / "x.janno"
    fam.write_text("".join(f"{g}\t{i}\t0\t0\t1\t0\n" for g, i, _ in rows))
    janno.write_text(
        "Poseidon_ID\tGroup_Name\tAADR_Assessment\n"
        + "".join(f"{i}\t{g}\t{a}\n" for g, i, a in rows)
    )
    return fam, janno


def test_select_drops_by_the_first_cause(tmp_path: Path) -> None:
    fam, janno = _package(
        tmp_path,
        [
            ("Jew_Ashkenazi.HO", "A1.HO", "PASS"),
            ("Ignore_Tubalar.HO", "T1.HO", "PASS"),
            ("Foo-QCremove.HO", "F1.HO", "PASS"),
            ("Bar.HO", "B1.HO", "QUESTIONABLE"),
            ("Bar.HO", "NA24385.HO", "PASS"),
            ("Bar.HO", "hg003_x.HO", "PASS"),
            ("HG002_grp.HO", "Z1.HO", "PASS"),
            ("English.HO", "HG00233.HO", "PASS"),  # a 1000 Genomes sample, not the trio
            ("English.HO", "SHG002.AG", "PASS"),
        ],
    )
    kept, dropped = panel_fine.select(panel_fine.read_individuals(fam, janno))
    assert [p.iid for p in kept] == ["A1.HO", "HG00233.HO", "SHG002.AG"]
    assert dict(dropped) == {
        "ignored label": 2,
        "assessment not PASS": 1,
        "GIAB trio id": 3,
    }


def test_read_individuals_refuses_mismatched_files(tmp_path: Path) -> None:
    fam, janno = _package(tmp_path, [("G", "A", "PASS"), ("G", "B", "PASS")])
    fam.write_text("G\tB\t0\t0\t1\t0\nG\tA\t0\t0\t1\t0\n")
    with pytest.raises(ValueError, match="same individuals"):
        panel_fine.read_individuals(fam, janno)


def test_assert_trio_absent(tmp_path: Path) -> None:
    fam = tmp_path / "pruned.fam"
    fam.write_text("G\tA1\t0\t0\t0\t-9\nG\tB1\t0\t0\t0\t-9\n")
    panel_fine.assert_trio_absent(fam)
    with pytest.raises(ValueError, match="relative"):
        panel_fine.assert_trio_absent(fam, ["B1"])
    fam.write_text("G\tNA24143_x\t0\t0\t0\t-9\n")
    with pytest.raises(ValueError, match="trio"):
        panel_fine.assert_trio_absent(fam)


# --- the download ---------------------------------------------------------------------------


def _opener(files: dict[str, bytes]) -> panel_fine.Opener:
    def opener(url: str) -> IO[bytes]:
        return io.BytesIO(files[url])

    return opener


def test_fetch_checks_each_sha256(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    good = b"genotypes"
    pin = Pinned(
        "a.bed", "https://example.test/a.bed", hashlib.sha256(good).hexdigest()
    )
    monkeypatch.setattr(panel_fine, "PINNED", (pin,))
    got = panel_fine.fetch(tmp_path / "s", opener=_opener({pin.url: good}))
    assert got["a.bed"].read_bytes() == good
    # Present and matching: no second download.
    assert panel_fine.fetch(tmp_path / "s", opener=_opener({}))["a.bed"] == got["a.bed"]
    # A wrong download is refused and leaves nothing.
    with pytest.raises(ValueError, match="pinned"):
        panel_fine.fetch(tmp_path / "t", opener=_opener({pin.url: b"tampered"}))
    assert list((tmp_path / "t").iterdir()) == []


def test_pins_are_the_researched_ones() -> None:
    by_name = {p.name: p for p in panel_fine.PINNED}
    assert (
        by_name[f"{panel_fine.PACKAGE}.bed"].sha256
        == "9c828ffc78a94aa384c4f474c2da215ddc9fc05f0b16b9b9bf693604c7a96529"
    )
    assert all(len(p.sha256) == 64 for p in panel_fine.PINNED)


# --- the reference --------------------------------------------------------------------------


def test_build_reference_runs_plink2_three_times(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    calls: list[list[str]] = []

    def fake(name: str, args: Sequence[str], **_kw: object) -> None:
        assert name == "pgsc_plink2"
        calls.append(list(args))
        out = tmp_path / "out"
        for ext in ("bed", "bim", "fam", "log"):
            for stem in (".all", "pruned"):
                (out / f"{stem}.{ext}").write_text("x")
        (out / ".prune.prune.in").write_text("x")

    monkeypatch.setattr(panel_fine, "run_container", fake)
    source = {
        f"{panel_fine.PACKAGE}.bed": tmp_path / "s" / "x.bed",
        f"{panel_fine.PACKAGE}.bim": tmp_path / "s" / "x.bim",
    }
    (tmp_path / "s").mkdir()
    source[f"{panel_fine.PACKAGE}.bim"].write_text("1\ta\t0\t10\tG\tA\n")
    chain = tmp_path / "x.chain"
    chain.write_text(CHAIN)
    sites, _ = panel_fine.lift_sites(
        source[f"{panel_fine.PACKAGE}.bim"], chain, _fasta(tmp_path)
    )
    people = [Individual("G", "A1", "PASS"), Individual("G", "B1", "PASS")]
    out = tmp_path / "out"
    bed = panel_fine.build_reference(source, people, sites, out)
    assert bed == out / "pruned.bed"
    first, second, third = calls
    assert "--ref-allele" in first and "--chr" in first and "--sort-vars" in first
    assert "--indep-pairwise" in second
    assert "--extract" in third
    assert not list(out.glob(".*"))


def test_the_default_opener_streams_a_file_through_curl(tmp_path: Path) -> None:
    import http.server
    import threading

    (tmp_path / "f.bin").write_bytes(b"chain bytes")

    class Quiet(http.server.SimpleHTTPRequestHandler):
        def __init__(self, *a: Any, **k: Any) -> None:
            super().__init__(*a, directory=str(tmp_path), **k)

        def log_message(self, format: str, *args: Any) -> None:
            pass

    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), Quiet)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    try:
        url = f"http://127.0.0.1:{server.server_address[1]}/f.bin"
        with panel_fine.open_url(url) as response:
            assert response.read() == b"chain bytes"
        with (
            pytest.raises(ValueError, match=r"^cannot download from 127\.0\.0\.1: .*"),
            panel_fine.open_url(url + ".missing") as response,
        ):
            response.read()
    finally:
        server.shutdown()


def test_a_missing_curl_is_one_line(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setattr(panel_fine, "CURL", ["curl-that-does-not-exist"])
    with pytest.raises(ValueError, match=r"hgdownload\.example: curl is not installed"):
        panel_fine.open_url("https://hgdownload.example/x")


def test_the_download_command_line_never_weakens_verification() -> None:
    assert panel_fine.CURL[0] == "curl"
    at = panel_fine.CURL.index("--proto-redir")
    assert panel_fine.CURL[at : at + 2] == ["--proto-redir", "=https"]
    assert not {"-k", "--insecure", "--proxy-insecure"} & set(panel_fine.CURL)
