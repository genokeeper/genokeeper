"""The lab's typing inputs (`genokeeper.typing_files`): where the bootstrap puts them, and the
two that are built from the HGDP+1kGP panel (the supervised-admixture reference and the
per-superpopulation allele frequencies for ROH)."""

import io
import json
import os
import tarfile
import tracemalloc
from collections.abc import Iterator, Sequence
from compression import zstd  # noqa: F401  (tarfile's "w:zst" needs it)
from pathlib import Path
from typing import Any

import pysam
import pytest

from genokeeper import typing_files
from genokeeper.calibrate import tables
from genokeeper.containers import IMAGES, PLATFORMS
from genokeeper.prs.pgsc import PANEL_NAME, panel_path
from genokeeper.typing_files import (
    HHV6_UNIQUE,
    build_panel_reference,
    build_roh_af,
)
from genokeeper.typing_files import (
    typing_files as layout_of,
)

PREFIX = "GRCh38_HGDP+1kGP_ALL"
POPS = ("AFR", "AMR", "CSA", "EAS", "EUR", "MID")
HMMIX_HELPERS = (
    "hg38_Outgroup_1000g_HGDP.txt",
    "hg38_ancestral.tar.gz",
    "hg38_strick_callability_mask.bed",
    "hg38_mutationrate.bed",
)


def _psam() -> str:
    """Twelve samples, two per superpopulation, as the panel's psam lays them out."""
    rows = ["#IID\tSEX\tSuperPop\tPopulation\tProject"]
    for i, pop in enumerate(POPS):
        rows += [
            f"{pop}{i}a\t1\t{pop}\tpop{i}\tHGDP",
            f"{pop}{i}b\t2\t{pop}\tpop{i}\t1kG",
        ]
    return "\n".join(rows) + "\n"


def _panel(path: Path) -> Path:
    members = {
        "GRCh37_HGDP+1kGP_ALL.psam": b"not this one",
        f"{PREFIX}.pgen": b"pgen",
        f"{PREFIX}.psam": _psam().encode(),
        f"{PREFIX}.pvar.zst": b"pvar",
        "GRCh38_HGDP+1kGP.king.cutoff.out.id": b"king",
    }
    with tarfile.open(path, mode="w:zst") as tar:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return path


@pytest.fixture
def held() -> Iterator[list[int]]:
    """Descriptors a test opens: a file deleted while open, as Docker's virtual machine
    leaves it on a Mac, holds the size `os.fstat` gives."""
    fds: list[int] = []
    yield fds
    for fd in fds:
        os.close(fd)


def _hold(fds: list[int], folder: Path) -> None:
    fds += [os.open(p, os.O_RDONLY) for p in sorted(folder.rglob("*")) if p.is_file()]


# --- the layout -----------------------------------------------------------------------------


def test_layout_lists_required(
    tmp_path: Path,
    capsys: pytest.CaptureFixture[str],
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    files = layout_of(tmp_path)
    assert files.hhv6_fasta == tmp_path / "hhv6" / "hhv6.fa"
    assert files.hmmix == tmp_path / "hmmix" / "0.9.2"
    assert files.panel_ref == tmp_path / "ancestry"
    assert files.roh_af == tmp_path / "roh"
    required = files.required()
    assert len(required) == len(set(required))
    fasta = files.hhv6_fasta
    assert required[0] == fasta
    assert [p.name for p in required[1:6]] == [
        f"hhv6.fa.{ext}" for ext in ("amb", "ann", "bwt", "pac", "sa")
    ]
    assert all(p.parent == fasta.parent for p in required[:6])
    for name in HMMIX_HELPERS:
        assert files.hmmix / name in required
    archaic = [p for p in required if p.parent == files.hmmix / "archaic"]
    assert sorted(p.name for p in archaic) == sorted(
        f"individuals_highcov.{c}.bcf{ext}"
        for c in range(1, 23)
        for ext in ("", ".csi")
    )
    # K is the labelled groups: the six superpopulations less AMR, which is label 0.
    assert files.panel_ref / "reference.K5.s1.P" in required
    for name in ("pruned.bed", "pruned.bim", "pruned.fam", "labels.txt", "groups.json"):
        assert files.panel_ref / name in required
    for pop in POPS:
        assert files.roh_af / f"af.{pop}.tsv.gz" in required
        assert files.roh_af / f"af.{pop}.tsv.gz.tbi" in required
    assert len(required) == 6 + 4 + 44 + 1 + 5 + 2 * len(POPS)
    assert not any(" " in str(p) for p in required)  # one per line for the bootstrap
    monkeypatch.setenv("GENOKEEPER_HOME", str(tmp_path))
    assert typing_files.main(["layout"]) == 0
    assert capsys.readouterr().out.splitlines() == [str(p) for p in required]


def test_hhv6_unique_regions() -> None:
    assert HHV6_UNIQUE == {"NC_001664.4": (8090, 151288), "NC_000898.1": (8794, 153321)}


# --- ROH allele frequencies ----------------------------------------------------------------

AFREQ = (
    "#CHROM\tPOS\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n"
    "{c}\t30\trs3\tT\tC\t0.125\t12\n"
    "{c}\t10\trs1\tA\tG\t0.25\t12\n"
    "{c}\t20\trs2\tC\tT\tnan\t0\n"
    "{c}\t40\trs4\tG\tA\t1\t12\n"
)


@pytest.mark.parametrize("contig", ["1", "chr1"])
def test_roh_af_format(tmp_path: Path, contig: str) -> None:
    """bcftools' AF file: `chr1<TAB>pos<TAB>REF,ALT<TAB>alt frequency`, by position,
    bgzipped and indexed, whether the panel names its contigs `1` or `chr1`; a site with no
    frequency is left out."""
    afreq = tmp_path / "freq.EUR.afreq"
    afreq.write_text(AFREQ.format(c=contig))
    out = typing_files.write_af_file(afreq, tmp_path / "af.EUR.tsv.gz")
    assert out == tmp_path / "af.EUR.tsv.gz"
    with pysam.BGZFile(str(out)) as f:  # type: ignore[no-untyped-call]
        lines = f.read().decode().splitlines()
    assert lines == [
        "chr1\t10\tA,G\t0.25",
        "chr1\t30\tT,C\t0.125",
        "chr1\t40\tG,A\t1",
    ]
    with pysam.TabixFile(str(out)) as tbx:
        assert list(tbx.contigs) == ["chr1"]
        assert [r for r in tbx.fetch("chr1", 25, 35)] == ["chr1\t30\tT,C\t0.125"]


def _af_lines_by_sorting_whole(afreq_text: str) -> list[str]:
    """The AF file's lines as the conversion wrote them when it sorted a whole file in
    memory: the order every later version has to reproduce."""
    rows = []
    for line in afreq_text.splitlines()[1:]:
        chrom, pos, _, ref, alt, freq, _ = line.split("\t")
        if freq.lower() not in ("nan", "", "."):
            rows.append((int(chrom.removeprefix("chr")), int(pos), ref, alt, freq))
    return [f"chr{c}\t{p}\t{r},{a}\t{f}" for c, p, r, a, f in sorted(rows)]


def _afreq_text(rows: int) -> str:
    """A frequency file out of position order, with sites that share a position and sites
    with no frequency, over two contigs."""
    lines = ["#CHROM\tPOS\tID\tREF\tALT\tALT_FREQS\tOBS_CT"]
    for i in range(rows):
        j = (i * 7919) % rows  # a fixed shuffle
        freq = "nan" if j % 11 == 0 else f"0.{j % 97:02d}"
        lines.append(
            f"{1 + j % 2}\t{1000 + j // 3}\trs{j}\t{'ACGT'[j % 4]}\tT\t{freq}\t12"
        )
    return "\n".join(lines) + "\n"


def test_roh_af_sorted_in_pieces_is_the_same_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Sorting a frequency file a few rows at a time writes the lines that sorting it whole
    wrote, ties at one position and rows across the pieces included (BR-159)."""
    monkeypatch.setattr(typing_files, "SORT_ROWS", 7)
    text = _afreq_text(200)
    afreq = tmp_path / "freq.AFR.afreq"
    afreq.write_text(text)
    out = typing_files.write_af_file(afreq, tmp_path / "af.AFR.tsv.gz")
    with pysam.BGZFile(str(out)) as f:  # type: ignore[no-untyped-call]
        assert f.read().decode().splitlines() == _af_lines_by_sorting_whole(text)
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "af.AFR.tsv.gz",
        "af.AFR.tsv.gz.tbi",
        "freq.AFR.afreq",
    ]


def test_roh_af_ties_inside_one_piece(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Rows of one position that land in one piece come out by REF, ALT and frequency, as
    the whole sort put them, and positions are compared as numbers (BR-159)."""
    monkeypatch.setattr(typing_files, "SORT_ROWS", 8)
    text = "#CHROM\tPOS\tID\tREF\tALT\tALT_FREQS\tOBS_CT\n" + "".join(
        f"1\t{pos}\t.\t{ref}\t{alt}\t{freq}\t12\n"
        for pos, ref, alt, freq in [
            (100, "T", "A", "0.5"),
            (9, "G", "T", "0.25"),
            (100, "G", "C", "0.5"),
            (100, "G", "A", "0.75"),
            (100, "G", "A", "0.5"),
            (10, "A", "C", "0.125"),
        ]
    )
    afreq = tmp_path / "freq.AFR.afreq"
    afreq.write_text(text)
    out = typing_files.write_af_file(afreq, tmp_path / "af.AFR.tsv.gz")
    with pysam.BGZFile(str(out)) as f:  # type: ignore[no-untyped-call]
        lines = f.read().decode().splitlines()
    assert lines == _af_lines_by_sorting_whole(text)
    assert lines[2:] == [
        "chr1\t100\tG,A\t0.5",
        "chr1\t100\tG,A\t0.75",
        "chr1\t100\tG,C\t0.5",
        "chr1\t100\tT,A\t0.5",
    ]


def test_roh_af_memory_does_not_grow_with_the_file(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The conversion holds `SORT_ROWS` rows at a time, not the file: a real frequency file
    is 2.8 GB, and read whole it took more than 16 GiB (BR-159). Read whole, this file takes
    over eight times its size; in pieces, the rows of one piece and a read buffer for each."""
    monkeypatch.setattr(typing_files, "SORT_ROWS", 5000)
    afreq = tmp_path / "freq.AFR.afreq"
    afreq.write_text(_afreq_text(100_000))
    size = afreq.stat().st_size
    tracemalloc.start()
    try:
        typing_files.write_af_file(afreq, tmp_path / "af.AFR.tsv.gz")
        _, peak = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert peak < 2 * size, f"{peak} bytes for a {size} byte file"


def test_roh_af_one_file_per_category(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, held: list[int]
) -> None:
    panel = _panel(tmp_path / PANEL_NAME)
    seen: list[dict[str, Any]] = []

    def fake(
        name: str,
        args: Sequence[str],
        *,
        mounts: Sequence[tuple[Path, str, bool]],
        platform: str | None = None,
        label: str | None = None,
    ) -> None:
        (_, _, read_only), (out, _, _) = mounts
        seen.append(
            {"name": name, "args": list(args), "platform": platform, "label": label}
        )
        assert read_only
        prefix = args[args.index("--out") + 1].rsplit("/", 1)[1]
        for pop in POPS:
            (out / f"{prefix}.{pop}.afreq").write_text(AFREQ.format(c="1"))
        _hold(held, mounts[0][0])

    monkeypatch.setattr(typing_files, "run_container", fake)
    out_dir = tmp_path / "roh"
    written = build_roh_af(panel, out_dir)
    assert written == [out_dir / f"af.{pop}.tsv.gz" for pop in POPS]
    assert all(Path(f"{p}.tbi").exists() for p in written)
    (call,) = seen
    assert (call["name"], call["platform"], call["label"]) == (
        "pgsc_plink2",
        PLATFORMS["pgsc_plink2"],
        "dna:ancestry",
    )
    args = " ".join(call["args"])
    assert "--loop-cats SuperPop" in args
    assert "--freq cols=chrom,pos,ref,alt,altfreq,nobs" in args
    assert "--autosome" in args and "--max-alleles 2" in args
    # Only the AF files remain beside each other: no extracted panel, no plink2 output.
    assert sorted(p.name for p in out_dir.iterdir()) == sorted(
        [f"af.{pop}.tsv.gz{ext}" for pop in POPS for ext in ("", ".tbi")]
    )
    # Their space is given back: the panel's four files and the six frequency files.
    assert [os.fstat(fd).st_size for fd in held] == [0] * 10


def test_roh_af_frees_each_group_before_the_next(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, held: list[int]
) -> None:
    """Six files of 2.7 GB: each goes when its table is written, not all at the end."""
    sizes: list[list[int]] = []

    def fake(
        *_: object, mounts: Sequence[tuple[Path, str, bool]], **__: object
    ) -> None:
        for pop in POPS:
            (mounts[1][0] / f"freq.{pop}.afreq").write_text(AFREQ.format(c="1"))
        _hold(held, mounts[1][0])

    def table(afreq: Path, dest: Path) -> Path:
        sizes.append([os.fstat(fd).st_size for fd in held])
        return dest

    monkeypatch.setattr(typing_files, "run_container", fake)
    monkeypatch.setattr(typing_files, "write_af_file", table)
    build_roh_af(_panel(tmp_path / PANEL_NAME), tmp_path / "roh")
    assert [s.count(0) for s in sizes] == [0, 1, 2, 3, 4, 5]


def test_roh_af_two_builds_at_once_do_not_share_frequencies(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Nothing locks the build: one that ends must not empty or delete what another reads."""
    panel, out_dir = _panel(tmp_path / PANEL_NAME), tmp_path / "roh"
    started: list[Path] = []

    def fake(
        _: str,
        args: Sequence[str],
        *,
        mounts: Sequence[tuple[Path, str, bool]],
        **__: object,
    ) -> None:
        out = mounts[1][0]
        prefix = args[args.index("--out") + 1].rsplit("/", 1)[1]
        for pop in POPS:
            (out / f"{prefix}.{pop}.afreq").write_text(AFREQ.format(c="1"))
        started.append(out)
        if len(started) == 1:
            build_roh_af(panel, out_dir)

    monkeypatch.setattr(typing_files, "run_container", fake)
    written = build_roh_af(panel, out_dir)
    assert len(started) == 2 and all(p.stat().st_size for p in written)


# --- the supervised-admixture reference -----------------------------------------------------


def test_panel_reference_commands(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, held: list[int]
) -> None:
    """plink2 prunes and writes a bed in pgsc_calc's image, then fastmixture runs
    `--supervised` in its own: both offline, gated `dna:ancestry`; AMR is label 0 and K is
    the number of labelled groups; the label file follows the bed's `.fam` order."""
    panel = _panel(tmp_path / PANEL_NAME)
    calls: list[dict[str, Any]] = []
    fam_order = [f"{pop}{i}{s}" for i, pop in enumerate(POPS) for s in "ab"][::-1]

    def fake(
        name: str,
        args: Sequence[str],
        *,
        mounts: Sequence[tuple[Path, str, bool]],
        platform: str | None = None,
        label: str | None = None,
    ) -> None:
        calls.append(
            {
                "name": name,
                "args": list(args),
                "mounts": mounts,
                "platform": platform,
                "label": label,
            }
        )
        out = next(host for host, target, ro in mounts if target == "/out" and not ro)
        if name == "pgsc_plink2" and "--indep-pairwise" in args:
            _hold(held, mounts[0][0])
            (out / "prune.prune.in").write_text("rs1\n")
        elif name == "pgsc_plink2":
            assert "--extract" in args and "--make-bed" in args
            (out / "pruned.bed").write_bytes(b"bed")
            (out / "pruned.bim").write_text("1\trs1\t0\t10\tA\tG\n")
            (out / "pruned.fam").write_text(
                "".join(f"0\t{iid}\t0\t0\t0\t-9\n" for iid in fam_order)
            )
        else:
            k, seed = args[args.index("--K") + 1], args[args.index("--seed") + 1]
            (out / f"reference.K{k}.s{seed}.P").write_text("0.5\n")
            (out / f"reference.K{k}.s{seed}.Q").write_text("1\n")

    monkeypatch.setattr(typing_files, "run_container", fake)
    out_dir = tmp_path / "ancestry"
    p_file = build_panel_reference(panel, out_dir, threads=3)
    assert p_file == out_dir / "reference.K5.s1.P"
    prune, bed, fast = calls
    assert [c["name"] for c in calls] == ["pgsc_plink2", "pgsc_plink2", "fastmixture"]
    assert all(c["label"] == "dna:ancestry" for c in calls)
    assert [c["platform"] for c in calls] == [
        PLATFORMS["pgsc_plink2"],
        PLATFORMS["pgsc_plink2"],
        PLATFORMS["fastmixture"],
    ]
    assert {"pgsc_plink2", "fastmixture"} <= IMAGES.keys()
    pruning = " ".join(prune["args"])
    assert "--indep-pairwise 1000 50 0.1 --maf 0.01 --autosome" in pruning
    assert f"--pfile /panel/{PREFIX} vzs" in pruning
    assert "--remove /panel/GRCh38_HGDP+1kGP.king.cutoff.out.id" in pruning
    assert "--extract /out/prune.prune.in" in " ".join(bed["args"])
    assert "--out /out/pruned" in " ".join(bed["args"])
    args = fast["args"]
    assert args[0] == "fastmixture"
    for option, value in (
        ("--bfile", "/out/pruned"),
        ("--supervised", "/out/labels.txt"),
        ("--seed", "1"),
        ("--K", "5"),
        ("--threads", "3"),
        ("--out", "/out/reference"),
    ):
        assert args[args.index(option) + 1] == value
    # Labels follow the .fam order; AMR is 0 and the other five groups are 1..5.
    groups = json.loads((out_dir / "groups.json").read_text())
    assert groups == {
        "K": 5,
        "groups": {"AFR": 1, "CSA": 2, "EAS": 3, "EUR": 4, "MID": 5},
        "unlabelled": ["AMR"],
    }
    by_pop = {"AMR": 0, **groups["groups"]}
    labels = (out_dir / "labels.txt").read_text().splitlines()
    assert labels == [str(by_pop[iid.rstrip("0123456789ab")]) for iid in fam_order]
    assert sorted(p.name for p in out_dir.iterdir()) == sorted(
        [
            "pruned.bed",
            "pruned.bim",
            "pruned.fam",
            "labels.txt",
            "groups.json",
            "reference.K5.s1.P",
            "reference.K5.s1.Q",
        ]
    )
    assert [os.fstat(fd).st_size for fd in held] == [0] * 4  # the panel's files
    # The ready-made tables' own P file is kept: their versions name it.
    listed = {"ancestry/reference.K5.s1.P": tables.sha256_file(p_file)}
    tables.ready_list(tmp_path).parent.mkdir()
    tables.ready_list(tmp_path).write_text(json.dumps({"files": listed}))
    assert build_panel_reference(panel, out_dir, threads=3) == p_file
    assert [c["name"] for c in calls[3:]] == ["pgsc_plink2", "pgsc_plink2"]


def test_panel_reference_refuses_other_groups(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A panel whose superpopulations are not the six this module names is refused before
    anything runs."""
    panel = tmp_path / PANEL_NAME
    members = {
        f"{PREFIX}.pgen": b"pgen",
        f"{PREFIX}.psam": b"#IID\tSEX\tSuperPop\nx\t1\tAFR\ny\t1\tOCE\n",
        f"{PREFIX}.pvar.zst": b"pvar",
        "GRCh38_HGDP+1kGP.king.cutoff.out.id": b"king",
    }
    with tarfile.open(panel, mode="w:zst") as tar:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))

    def boom(*args: object, **kwargs: object) -> None:
        raise AssertionError("ran a container")

    monkeypatch.setattr(typing_files, "run_container", boom)
    with pytest.raises(ValueError, match="superpopulations"):
        build_panel_reference(panel, tmp_path / "ancestry", threads=1)


def test_cli_builds_from_the_labs_panel(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    seen: list[tuple[str, Path, Path]] = []
    monkeypatch.setattr(
        typing_files,
        "build_panel_reference",
        lambda panel, out, *, threads: seen.append(("panel", panel, out)) or out,
    )
    monkeypatch.setattr(
        typing_files,
        "build_roh_af",
        lambda panel, out: seen.append(("af", panel, out)) or [],
    )
    assert typing_files.main(["build-panel", str(tmp_path)]) == 0
    assert typing_files.main(["build-af", str(tmp_path)]) == 0
    assert seen == [
        ("panel", panel_path(tmp_path), tmp_path / "ancestry"),
        ("af", panel_path(tmp_path), tmp_path / "roh"),
    ]
    assert typing_files.main(["nonsense"]) == 2
