"""pgsc_calc on our calls (`genokeeper.prs.pgsc`): the panel's ancestry positions, the
target VCF, the config, the run and its containment check, and its results."""

import gzip
import io
import json
import os
import re
import shutil
import tarfile
from collections.abc import Iterable, Sequence
from compression import zstd
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import duckdb
import pysam
import pytest
from fixtures.faf_mini import write_faf_table
from fixtures.pgsc_mini import (
    CONTAINED,
    DELETION,
    INSERTION,
    PAIRING_HEAD,
    PINNED,
    REVERSED,
    SNV,
    write_pairing,
    write_results,
    write_task,
)

from genokeeper import containers, pipeline, tools
from genokeeper.config import load_grading
from genokeeper.containers import IMAGES, PLATFORMS, DockerUnavailable
from genokeeper.evidence.frequency import FafTable
from genokeeper.genelists import load_gene_lists
from genokeeper.genotype.gvcf import OTHER_ALLELE_WARNING as OTHER
from genokeeper.genotype.gvcf import Allele, Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.panel.build import Claim
from genokeeper.phasing import Phase
from genokeeper.prs import pgsc
from genokeeper.prs.pgsc import APOE_E2, APOE_E4, ScoreResult
from genokeeper.prs.scores import (
    ResearchScore,
    load_research_scores,
    load_scores,
)
from genokeeper.query import Filters, query
from genokeeper.sex import Sex
from genokeeper.sources import RunContext, Source, write_collected
from genokeeper.sources.prs import (
    DECILE_REASON,
    LAB_MARK,
    PRS_RESEARCH_TOOL,
    RESEARCH_REASON,
    RESEARCH_SOURCE_LEVEL,
    SEX_UNDETERMINED,
    WEAK_REASON,
    WITHHELD_SIGNIFICANCE,
    PrsSource,
    ResearchScoreSource,
    _unreadable,  # pyright: ignore[reportPrivateUsage]
    decile,
    prs_validity,
)
from genokeeper.store.db import (
    Level,
    RowType,
    Topic,
    Validity,
    connect,
    start_run,
    transaction,
)
from genokeeper.store.writer import StoreWriter
from genokeeper.variants.key import make_vid


@pytest.fixture(autouse=True)
def _dockers_own_user(monkeypatch: pytest.MonkeyPatch) -> None:
    """As on a Mac: `container_user` asks the test machine's Docker on Linux."""
    monkeypatch.setattr(pgsc, "container_user", lambda: None)


def _tar_zst(path: Path, members: dict[str, bytes]) -> Path:
    with tarfile.open(path, mode="w:zst") as tar:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return path


def test_ancestry_positions_filtered_from_the_panels_grch38_members(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Only the panel's GRCh38 genotypes are extracted, and plink2 in pgsc_calc's own image
    keeps the unrelated samples' autosomal biallelic SNPs at 5% or more, the reference
    filter pgsc_calc's ancestry step applies (its FILTER_VARIANTS defaults)."""
    prefix = "GRCh38_HGDP+1kGP_ALL"
    panel = _tar_zst(
        tmp_path / pgsc.PANEL_NAME,
        {
            "meta.txt": b"v0.1",
            "GRCh37_HGDP+1kGP_ALL.pgen": b"37",
            f"{prefix}.pgen": b"pgen",
            f"{prefix}.psam": b"psam",
            f"{prefix}.pvar.zst": b"pvar",
            "GRCh38_HGDP+1kGP.king.cutoff.out.id": b"king",
        },
    )
    seen: dict[str, Any] = {}
    fds: list[int] = []

    def fake(
        name: str,
        args: Sequence[str],
        *,
        mounts: Sequence[tuple[Path, str, bool]],
        platform: str | None = None,
        label: str | None = None,
    ) -> None:
        (work, _, read_only), (out, _, _) = mounts
        fds.extend(os.open(p, os.O_RDONLY) for p in sorted(work.iterdir()))
        seen.update(
            name=name,
            args=list(args),
            files=sorted(p.name for p in work.iterdir()),
            read_only=read_only,
            platform=platform,
            label=label,
        )
        (out / "GRCh38_HGDP+1kGP_ancestry.pvar.zst").write_bytes(b"kept")

    monkeypatch.setattr(pgsc, "run_container", fake)
    out = pgsc.ancestry_positions(panel, tmp_path / "ancestry")
    assert out.read_bytes() == b"kept"
    assert (out.parent / pgsc.PANEL_PVAR_NAME).read_bytes() == b"pvar"  # every variant
    assert seen["files"] == sorted(
        [f"{prefix}.pgen", f"{prefix}.psam", f"{prefix}.pvar.zst"]
        + ["GRCh38_HGDP+1kGP.king.cutoff.out.id"]
    )
    assert (seen["name"], seen["read_only"], seen["label"]) == (
        "pgsc_plink2",
        True,
        "dna:prs",
    )
    assert seen["platform"] == PLATFORMS["pgsc_plink2"]
    args = " ".join(seen["args"])
    for option in (
        f"--pfile /panel/{prefix} vzs",
        "--remove /panel/GRCh38_HGDP+1kGP.king.cutoff.out.id",
        "--autosome",
        "--max-alleles 2",
        "--snps-only just-acgt",
        "--maf 0.05",
        "--make-just-pvar zs",
    ):
        assert option in args
    assert "pgsc_plink2" in IMAGES
    # Nothing else of the extraction is left beside the positions.
    assert sorted(p.name for p in out.parent.iterdir()) == sorted(
        [out.name, pgsc.PANEL_PVAR_NAME]
    )
    # Held open, as Docker's virtual machine does: the panel's space is given back, and the
    # variant file that is kept is whole. In name order: king, pgen, psam, pvar.
    assert [os.fstat(fd).st_size for fd in fds] == [0, 0, 0, len(b"pvar")]
    for fd in fds:
        os.close(fd)


# --- the target VCF --------------------------------------------------------------------------


def _called(
    dosage: str, gt: str, row_type: RowType = RowType.PASS, *warnings: str
) -> Called:
    return Called(
        gt=gt,
        dosage=dosage,
        row_type=row_type,
        gq=40,
        dp=30,
        ad=None,
        vaf=None,
        warnings=warnings,
    )


def test_target_vcf_has_ref_rows(tmp_path: Path) -> None:
    """Every target position is a row: a reference call is an explicit `0/0`, an unknown
    or low-graded call `./.` (the rule PharmCAT's input follows), and the ALTs of one
    position share its row."""
    sites = [
        (("chr1", 100, "A", "G"), _called("1", "0/1"), Level.HIGH),
        (("chr1", 200, "C", "T"), _called("0", "0/0", RowType.REF_BLOCK), Level.HIGH),
        (("chr1", 300, "G", "A"), _called("unknown", "./.", RowType.NOCALL), None),
        (("chr1", 400, "T", "C"), _called("1", "0/1"), Level.LOW),
        (("chr2", 500, "A", "C"), _called("1", "0/1"), Level.MEDIUM),
        (
            ("chr2", 500, "A", "G"),
            _called("0", "0/1", RowType.PASS, OTHER),
            Level.MEDIUM,
        ),
    ]
    out = pgsc.write_target_vcf(sites, tmp_path / "target.vcf.gz")
    with gzip.open(out, "rt") as handle:
        lines = handle.read().splitlines()
    header = [line for line in lines if line.startswith("#")]
    assert header[0] == "##fileformat=VCFv4.2"
    assert header[-1] == "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE"
    rows = [line.split("\t") for line in lines if not line.startswith("#")]
    assert [(r[0], r[1], r[3], r[4], r[8], r[9]) for r in rows] == [
        ("chr1", "100", "A", "G", "GT", "0/1"),
        ("chr1", "200", "C", "T", "GT", "0/0"),
        ("chr1", "300", "G", "A", "GT", "./."),
        ("chr1", "400", "T", "C", "GT", "./."),
        ("chr2", "500", "A", "C,G", "GT", "0/1"),
    ]


def test_write_target_vcf_one_row_per_alt(tmp_path: Path) -> None:
    """Each allele keeps its own row and its own dosage, as `pruned.bim` lists them; a
    carrier of the position's other ALT is `./.` on this one's row."""
    other = _called("0", "0/1", RowType.PASS, OTHER)
    sites = [
        (("chr1", 100, "A", "G"), _called("1", "0/1"), Level.HIGH),
        (("chr1", 100, "A", "T"), other, Level.HIGH),
        (("chr1", 200, "C", "T"), _called("2", "1/1"), Level.HIGH),
    ]
    out = pgsc.write_target_vcf(sites, tmp_path / "t.vcf.gz", one_row_per_alt=True)
    with gzip.open(out, "rt") as handle:
        rows = [r.split("\t") for r in handle.read().splitlines() if r[0] != "#"]
    assert [(r[1], r[3], r[4], r[9]) for r in rows] == [
        ("100", "A", "G", "0/1"),
        ("100", "A", "T", "./."),
        ("200", "C", "T", "1/1"),
    ]


def test_a_no_call_has_no_row_in_the_scores_target(tmp_path: Path) -> None:
    """pgsc_calc scores a no-call as one copy of the effect allele (BR-220): an unknown call,
    a low one, and both rows of a person with two ALTs are left out, while a carrier of one
    ALT keeps that ALT's row and a reference call its `0/0`. Other writers keep the rows."""
    other = _called("0", "0/1", RowType.PASS, OTHER)
    sites = [
        (("chr1", 100, "A", "G"), _called("unknown", "./.", RowType.NOCALL), None),
        (("chr1", 200, "C", "T"), _called("1", "0/1"), Level.LOW),
        (("chr1", 300, "A", "G"), _called("1", "1/2"), None),
        (("chr1", 300, "A", "T"), _called("1", "1/2"), None),
        (("chr1", 400, "A", "G"), _called("1", "0/1"), Level.HIGH),
        (("chr1", 400, "A", "T"), other, Level.HIGH),
        (("chr1", 500, "C", "T"), _called("0", "0/0", RowType.REF_BLOCK), Level.HIGH),
    ]

    def written(**kept: bool) -> list[tuple[str, str, str]]:
        out = pgsc.write_target_vcf(
            sites, tmp_path / "t.vcf.gz", one_row_per_alt=True, **kept
        )
        with gzip.open(out, "rt") as handle:
            rows = [r.split("\t") for r in handle.read().splitlines() if r[0] != "#"]
        return [(r[1], r[4], r[9]) for r in rows]

    assert written(no_calls=False) == [("400", "G", "0/1"), ("500", "T", "0/0")]
    assert len(written()) == len(sites)


def test_a_two_alt_heterozygote_is_a_no_call_on_each_score_row(tmp_path: Path) -> None:
    """`1/2` on a row of one ALT is no REF copy: `0/1` would say it is. Only the score
    runs read it so: the other targets' cached steps keep their bytes (BR-040)."""
    genotypes = tmp_path / "genotypes.json.gz"
    with gzip.open(genotypes, "wt", encoding="utf-8") as handle:
        for alt in "GT":
            handle.write(json.dumps(["chr1", 300, "A", alt, {}]) + "\n")
    called = _called("1", "1/2")

    def grade(allele: object, data: object) -> tuple[Called, SimpleNamespace]:
        return called, SimpleNamespace(level=Level.HIGH)

    def written(sites: Iterable[tuple[Allele, Called, Level | None]]) -> list[str]:
        out = pgsc.write_target_vcf(sites, tmp_path / "t.vcf.gz", one_row_per_alt=True)
        with gzip.open(out, "rt") as handle:
            return [r.split("\t")[9] for r in handle.read().splitlines() if r[0] != "#"]

    assert written(pipeline._prs_sites(genotypes, grade)) == ["./.", "./."]  # type: ignore[arg-type]
    others = [(("chr1", 300, "A", alt), called, Level.HIGH) for alt in "GT"]
    assert written(others) == ["0/1", "0/1"]


@pytest.mark.parametrize("gt", ["0/1", "1/1", "1/2"])
def test_an_allele_no_score_names_is_never_a_reference_copy(
    tmp_path: Path, gt: str
) -> None:
    """The person carries an ALT that has no row: the row of the ALT a score names is a
    no-call there, not `0/0`."""
    genotypes = tmp_path / "genotypes.json.gz"
    with gzip.open(genotypes, "wt", encoding="utf-8") as handle:
        handle.write(json.dumps(["chr1", 300, "A", "G", {}]) + "\n")
    called = _called("0", gt, RowType.PASS, OTHER)

    def grade(allele: object, data: object) -> tuple[Called, SimpleNamespace]:
        return called, SimpleNamespace(level=Level.HIGH)

    sites = pipeline._prs_sites(genotypes, grade)  # type: ignore[arg-type]
    out = pgsc.write_target_vcf(sites, tmp_path / "t.vcf.gz", one_row_per_alt=True)
    with gzip.open(out, "rt") as handle:
        rows = [r.split("\t") for r in handle.read().splitlines() if r[0] != "#"]
    assert [(r[4], r[9]) for r in rows] == [("G", "./.")]


def test_target_positions_take_their_reference_from_the_fasta(tmp_path: Path) -> None:
    """A scoring file names an effect and another allele, the panel a REF and an ALT: the
    one the GRCh38 FASTA has at the position is the REF. Autosomes only; an allele pair the
    FASTA has neither of is no position."""
    sequence = "ACGTACGTAC" * 10
    fasta = tmp_path / "ref.fa"
    fasta.write_text(f">chr1\n{sequence}\n>chrX\n{sequence}\n")
    pysam.faidx(str(fasta))

    def base(pos: int) -> str:
        return sequence[pos - 1]

    def other(pos: int, k: int = 0) -> str:
        return [b for b in "ACGT" if b != base(pos)][k]

    def flip(b: str) -> str:
        return {"A": "T", "C": "G", "G": "C", "T": "A"}[b]

    columns = "rsID\teffect_allele\tother_allele\teffect_weight\thm_chr\thm_pos"
    rows = [
        f"rs1\t{base(10)}\t{other(10)}\t0.1\t1\t10",  # effect is the REF
        f"rs2\t{other(20)}\t{base(20)}\t0.1\t1\t20",  # other is the REF
        f"rs3\t{other(30)}\t{other(30, 2)}\t0.1\t1\t30",  # neither, A/T: dropped
        # Reported on the reverse strand: its complement is the REF; pgsc_calc flips it.
        f"rs6\t{flip(other(30))}\t{flip(base(30))}\t0.1\t1\t30",
        f"rs4\t{base(40)}\t{other(40)}\t0.1\tX\t40",  # not an autosome
        f"rs5\t{base(50)}\t{other(50)}\t0.1\t\t",  # not harmonised
    ]
    scoring = tmp_path / "PGS000001_hmPOS_GRCh38.txt.gz"
    scoring.write_bytes(
        gzip.compress(f"#pgs_id=PGS000001\n{columns}\n{chr(10).join(rows)}\n".encode())
    )
    inferred = tmp_path / "PGS000002_hmPOS_GRCh38.txt.gz"
    inferred.write_bytes(
        gzip.compress(
            "effect_allele\thm_chr\thm_pos\thm_inferOtherAllele\n"
            f"{other(60)}\t1\t60\t{other(60, 1)}/{base(60)}\n".encode()
        )
    )
    pvar = tmp_path / "ancestry.pvar.zst"
    pvar.write_bytes(
        zstd.compress(
            "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n"
            f"1\t20\tv1\t{base(20)}\t{other(20)}\n"  # also a score's: one position
            f"1\t70\tv2\t{base(70)}\t{other(70, 2)}\n"
            f"1\t80\tv3\t{other(80)}\t{base(80)}\n"  # the FASTA's base as ALT
            f"1\t90\tv4\t{other(90)}\t{other(90, 1)}\n".encode()  # neither
        )
    )
    assert next(pgsc.read_pvar(pvar)) == ("chr1", 20, base(20), other(20))
    assert pgsc.target_positions([scoring, inferred], pvar, fasta=fasta) == [
        ("chr1", 10, base(10), other(10)),
        ("chr1", 20, base(20), other(20)),
        ("chr1", 30, base(30), other(30)),
        ("chr1", 60, base(60), other(60)),
        ("chr1", 70, base(70), other(70, 2)),
        ("chr1", 80, base(80), other(80)),
    ]


def test_an_inferred_allele_is_a_target_only_where_nothing_names_one(
    tmp_path: Path,
) -> None:
    """A harmonised file that lists several possible other alleles names none of them. Beside
    an allele a score or the panel names at the position, the rest of such a list is no
    target (BR-196); where nothing names one, the whole list stays. One inferred allele is
    a named one, a name on the reverse strand is one too, and a pair the reference has both
    alleles of (BR-221) says nothing of the SNV at its first base."""
    sequence = "A" * 100
    fasta = tmp_path / "ref.fa"
    fasta.write_text(f">chr1\n{sequence}\n>chr2\n{sequence}\n")
    pysam.faidx(str(fasta))

    def scoring(name: str, column: str, rows: Sequence[tuple[int, str, str]]) -> Path:
        path = tmp_path / f"{name}_hmPOS_GRCh38.txt.gz"
        lines = [f"effect_allele\thm_chr\thm_pos\t{column}"]
        lines += [f"{effect}\t1\t{pos}\t{other}" for pos, effect, other in rows]
        path.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode()))
        return path

    guessed = [
        (10, "A", "C/G/T"),
        (20, "A", "C/G/T"),
        (30, "A", "C/G"),
        (40, "A", "C/G"),
        (50, "A", "C/G"),
        (60, "A", "C/G"),
        (70, "T", "C/G"),  # on the reverse strand: A against G/C
    ]
    inferred = scoring("PGS000001", "hm_inferOtherAllele", guessed)
    names = [(20, "G", "A"), (40, "T", "A"), (60, "AA", "A"), (70, "G", "T")]
    named = scoring("PGS000002", "other_allele", names)
    single = scoring("PGS000003", "hm_inferOtherAllele", [(50, "A", "T")])
    pvar = tmp_path / "ancestry.pvar.zst"
    pvar.write_bytes(
        zstd.compress(b"#CHROM\tPOS\tID\tREF\tALT\n1\t10\tv1\tA\tC\n2\t10\tv2\tA\tG\n")
    )
    positions = pgsc.target_positions([inferred, named, single], pvar, fasta=fasta)
    assert positions == [
        ("chr1", 10, "A", "C"),  # the panel names it
        ("chr1", 20, "A", "G"),  # a score names it
        ("chr1", 30, "A", "C"),  # nothing does: the list stays
        ("chr1", 30, "A", "G"),
        ("chr1", 40, "A", "T"),  # a score names one outside the list
        ("chr1", 50, "A", "T"),  # a list of one is a name
        ("chr1", 60, "A", "C"),  # the named pair is undecided: the list stays
        ("chr1", 60, "A", "G"),
        (
            "chr1",
            70,
            "A",
            "C",
        ),  # a score names it, on the reverse strand as the list is
        ("chr2", 10, "A", "G"),  # every chromosome's
    ]
    files = [single, named, inferred]  # their order decides nothing
    assert pgsc.target_positions(files, pvar, fasta=fasta) == positions


def test_a_pair_the_reference_has_both_alleles_of_is_no_target(tmp_path: Path) -> None:
    """A scoring file does not say which of its two alleles is the reference. At `TACG`,
    `T` and `TACG` are a deletion or a second copy of `ACG`: whichever allele is the
    effect, and whoever names the pair the other way round, it is left out (BR-221)."""
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\nGGGTACGCCAAAAGG\n")
    pysam.faidx(str(fasta))

    def scoring(name: str, rows: Sequence[tuple[int, str, str]]) -> Path:
        path = tmp_path / f"{name}_hmPOS_GRCh38.txt.gz"
        lines = ["effect_allele\tother_allele\thm_chr\thm_pos"]
        lines += [f"{effect}\t{other}\t1\t{pos}" for pos, effect, other in rows]
        path.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode()))
        return path

    first = scoring(
        "PGS000001",
        [
            (4, "T", "TACG"),  # a deletion, or a copy
            (10, "AA", "A"),  # in a repeat
            (4, "TGG", "T"),  # only T is here: an insertion
            (8, "C", "CT"),  # the same, its reference the effect
            (6, "CG", "CA"),  # one length: one of them is here
        ],
    )
    second = scoring("PGS000002", [(4, "TACG", "T"), (10, "A", "AA")])
    pvar = tmp_path / "ancestry.pvar.zst"
    pvar.write_bytes(zstd.compress(b"#CHROM\tPOS\tID\tREF\tALT\n1\t1\tv1\tG\tC\n"))
    for files in ([first], [first, second], [second, first]):
        assert pgsc.target_positions(files, pvar, fasta=fasta) == [
            ("chr1", 1, "G", "C"),
            ("chr1", 4, "T", "TGG"),
            ("chr1", 6, "CG", "CA"),
            ("chr1", 8, "C", "CT"),
        ]


def test_a_scores_effect_allele_is_a_target_whoever_names_the_others(
    tmp_path: Path,
) -> None:
    """The effect allele is no guess: where the reference is among the guessed others, it is
    written beside the ALT the panel names, and only the guesses are left out."""
    fasta = tmp_path / "ref.fa"
    fasta.write_text(">chr1\n" + "A" * 60 + "\n")
    pysam.faidx(str(fasta))
    scoring = tmp_path / "PGS000001_hmPOS_GRCh38.txt.gz"
    scoring.write_bytes(
        gzip.compress(
            b"effect_allele\thm_chr\thm_pos\thm_inferOtherAllele\nG\t1\t10\tA/C/T\n"
        )
    )
    pvar = tmp_path / "ancestry.pvar.zst"
    pvar.write_bytes(zstd.compress(b"#CHROM\tPOS\tID\tREF\tALT\n1\t10\tv1\tA\tC\n"))
    assert pgsc.target_positions([scoring], pvar, fasta=fasta) == [
        ("chr1", 10, "A", "C"),
        ("chr1", 10, "A", "G"),
    ]


# --- pgsc_calc's run and its containment -----------------------------------------------------


def test_config_keeps_arm_options_and_adds_network_none(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Our config is the arm profile's `docker.runOptions` plus `--network none`, and pins
    each of pgsc_calc's container labels (conf/modules.config) to its digest."""
    monkeypatch.setitem(PLATFORMS, "pgsc_plink2", "linux/arm64")
    text = pgsc.nextflow_config(PINNED, 16 * 2**30)
    assert (
        "docker.runOptions = '-u $(id -u):$(id -g) --platform=linux/arm64 --network none'"
        in text.splitlines()
    )
    assert (
        "    withName: '.*' {\n"
        "        errorStrategy = { task.exitStatus in ((130..145) + 104)"
        " ? 'retry' : 'terminate' }\n"
        "    }\n"
    ) in text
    assert set(pgsc.PGSC_LABELS) == {
        "pgscatalog_utils",
        "plink2",
        "zstd",
        "report",
        "pyyaml",
        "fraposa",
    }
    for label, ref in PINNED.items():
        assert f"    withLabel: {label} {{\n        container = '{ref}'\n    }}" in text
    with pytest.raises(ValueError, match="plink2"):
        pgsc.nextflow_config(
            PINNED | {"plink2": "ghcr.io/pgscatalog/plink2:2.00a5.10"}, 16 * 2**30
        )


def test_config_runs_as_the_user_whose_files_the_mounts_hold(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Under rootless Docker the container's root is the caller, and any other id cannot
    write to pgsc_calc's task folders."""
    monkeypatch.setattr(pgsc, "container_user", lambda: "0:0")
    text = pgsc.nextflow_config(PINNED, 16 * 2**30)
    assert "docker.runOptions = '-u 0:0 --platform=" in text


@pytest.mark.parametrize(
    ("platform", "profile"),
    [("linux/arm64", "docker,arm"), ("linux/amd64", "docker")],
)
def test_pgsc_calc_runs_for_its_images_platform(
    monkeypatch: pytest.MonkeyPatch, platform: str, profile: str
) -> None:
    """The profile and the containers' platform are those of the pinned images: pgsc_calc's
    arm profile would ask Docker for arm64 images on an x86_64 host."""
    monkeypatch.setitem(PLATFORMS, "pgsc_plink2", platform)
    assert pgsc.profile() == profile
    assert (
        f"docker.runOptions = '-u $(id -u):$(id -g) --platform={platform} --network none'"
        in pgsc.nextflow_config(PINNED, 16 * 2**30).splitlines()
    )


def test_config_schedules_by_dockers_memory() -> None:
    """Nextflow adds up its tasks' requests against this machine's memory unless told
    otherwise; the containers share Docker's, which is smaller."""
    text = pgsc.nextflow_config(PINNED, 16 * 2**30)
    assert "executor.memory = '16384 MB'" in text.splitlines()


def test_containment_refuses_unpinned_task(tmp_path: Path) -> None:
    """Every task Nextflow ran must have launched its container with `--network none` and a
    pinned digest, or the run's results are refused; a work dir with no task, a task with
    no launcher or no docker line verifies nothing and is refused too."""
    work = tmp_path / "work"
    write_task(work, PINNED["plink2"], n=1)
    write_task(work, PINNED["pgscatalog_utils"], n=2)
    (work / "ancestry" / "ref_extracted").mkdir(parents=True)  # a storeDir, not a task
    pgsc.check_containment(work)
    other = "ghcr.io/pgscatalog/plink2@sha256:" + "0" * 64
    for options, image, why in (
        ("-u $(id -u):$(id -g) --platform=linux/arm64", PINNED["plink2"], "network"),
        (f"{CONTAINED} --network host", PINNED["plink2"], "network"),
        (CONTAINED, "ghcr.io/pgscatalog/plink2:2.00a5.10", "pinned"),
        (CONTAINED, other, "pinned"),
    ):
        bad = tmp_path / why / options.replace(" ", "")[-12:] / image[-8:]
        write_task(bad, image, options)
        with pytest.raises(pgsc.ContainmentRefused, match=why):
            pgsc.check_containment(bad)
    empty = tmp_path / "empty"
    empty.mkdir()
    with pytest.raises(pgsc.ContainmentRefused, match="no task"):
        pgsc.check_containment(empty)
    no_launcher = tmp_path / "no-launcher"
    (write_task(no_launcher) / ".command.run").unlink()
    with pytest.raises(pgsc.ContainmentRefused, match=r"\.command\.run"):
        pgsc.check_containment(no_launcher)
    local = tmp_path / "local"
    (write_task(local) / ".command.run").write_text(
        "#!/bin/bash\n/bin/bash -ue .command.sh\n"
    )
    with pytest.raises(pgsc.ContainmentRefused, match="docker"):
        pgsc.check_containment(local)


def test_parse_results_reads_rates_percentiles_and_the_closest_population(
    tmp_path: Path,
) -> None:
    write_results(tmp_path, {"PGS000018": 0.9, "PGS000903": 0.6})
    results = pgsc.parse_results(tmp_path)
    assert results == {
        "PGS000018": pgsc.ScoreResult("PGS000018", 90.0, 1.28, "EUR", False, 0.9),
        "PGS000903": pgsc.ScoreResult("PGS000903", 90.0, 1.28, "EUR", False, 0.6),
    }


@pytest.mark.parametrize(
    ("flag", "low"), [("True", True), ("False", False), ("", False)]
)
def test_low_confidence_read_as_pandas_writes_it(
    tmp_path: Path, flag: str, low: bool
) -> None:
    """pgscatalog-utils writes the flag with pandas: a bool, or empty when pgsc_calc gave
    no p-value threshold (v2.3.0 gives none); any other spelling is refused, never read as
    confident."""
    write_results(tmp_path / flag, {"PGS000018": 0.9}, low=flag)
    assert pgsc.parse_results(tmp_path / flag)["PGS000018"].low_confidence is low
    write_results(tmp_path / "other", {"PGS000018": 0.9}, low="true")
    with pytest.raises(pgsc.PgscFailed, match="low-confidence flag 'true'"):
        pgsc.parse_results(tmp_path / "other")


def test_a_pairing_of_the_same_variants_passes(tmp_path: Path) -> None:
    write_pairing(tmp_path, [SNV, INSERTION])
    pgsc.check_pairing(tmp_path)


@pytest.mark.parametrize(
    ("rows", "said"),
    [
        ([SNV, REVERSED, INSERTION], "1:200:T:TA"),  # an insertion against a deletion
        ([SNV, INSERTION, DELETION], "1:300:C:CG"),  # a score row fits either
        ([], "no pair"),
    ],
)
def test_a_pairing_of_other_variants_is_refused(
    tmp_path: Path, rows: list[str], said: str
) -> None:
    """pgsc_calc pairs our variants with the panel's by their two alleles, whatever their
    direction, and its own SAME_REF is always true: its table is read again (BR-221). The
    refusal does not name the variant: it is the user's."""
    write_pairing(tmp_path, rows)
    with pytest.raises(pgsc.PgscFailed) as refused:
        pgsc.check_pairing(tmp_path)
    if rows:
        assert "BR-221" in str(refused.value) and said not in str(refused.value)
    else:
        assert said in str(refused.value)


def test_a_pairing_table_that_verifies_nothing_is_refused(tmp_path: Path) -> None:
    with pytest.raises(pgsc.PgscFailed, match="no pair"):
        pgsc.check_pairing(tmp_path)
    write_pairing(tmp_path, [SNV], head=PAIRING_HEAD.replace("REF_TARGET", "TARGET"))
    with pytest.raises(pgsc.PgscFailed, match="REF_TARGET"):
        pgsc.check_pairing(tmp_path)


@pytest.mark.parametrize("damage", ["cut", "short row", "not gzip"])
def test_a_damaged_pairing_table_is_refused(tmp_path: Path, damage: str) -> None:
    table = write_pairing(
        tmp_path, [SNV, "1:100:A:G"] if damage == "short row" else [SNV]
    )
    if damage != "short row":
        table.write_bytes(table.read_bytes()[:-9] if damage == "cut" else b"not gzip")
    with pytest.raises(pgsc.PgscFailed, match="unreadable"):
        pgsc.check_pairing(tmp_path)


def _scoring_file(path: Path, variants: int) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = "".join(f"rs{n}\tA\n" for n in range(variants))
    path.write_bytes(gzip.compress(f"#pgs_id\nrsID\teffect_allele\n{rows}".encode()))
    return path


def test_score_batches_fit_dockers_memory_by_their_variants(tmp_path: Path) -> None:
    """Consecutive files share a batch while their variants, not their number, fit the
    memory; every file is in exactly one batch, in the order given."""
    files = [
        _scoring_file(tmp_path / f"{i}.txt.gz", n)
        for i, n in enumerate((4, 4, 1, 9, 2))
    ]
    kb = pgsc.BYTES_PER_VARIANT
    assert pgsc.score_batches(files, 10 * kb) == [files[:3], files[3:4], files[4:]]
    assert pgsc.score_batches(files, 20 * kb) == [files]


@pytest.mark.parametrize("limited", [True, False])
def test_a_scoring_file_too_big_for_docker_runs_alone_and_is_named(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
    limited: bool,
) -> None:
    memory = 10 * pgsc.BYTES_PER_VARIANT
    monkeypatch.setattr(
        containers, "limited_memory", lambda: memory if limited else None
    )
    files = [
        _scoring_file(tmp_path / f"{name}.txt.gz", n)
        for name, n in (("small", 2), ("huge", 30), ("last", 2))
    ]
    batches = pgsc.score_batches(files, memory)
    assert batches == [[f] for f in files]
    warned = capsys.readouterr().err
    assert "huge.txt.gz" in warned and "30 variants" in warned
    assert ("Docker Desktop (Settings, Resources)" in warned) is not limited
    assert ("limit this run is under" in warned) is limited
    assert "small.txt.gz" not in warned and "last.txt.gz" not in warned


def test_a_large_docker_gives_the_batches_of_16_gib(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]
) -> None:
    """pgsc_calc's own first request is 16 GiB, whatever Docker has (BR-076). A variant
    stands for 1 GiB here."""
    monkeypatch.setattr(pgsc, "BYTES_PER_VARIANT", 2**30)
    files = [
        _scoring_file(tmp_path / f"{i}.txt.gz", n)
        for i, n in enumerate((9, 6, 2, 7, 3, 20))
    ]
    at_16 = [files[:2], files[2:5], files[5:]]
    for gib in (16, 31.29, 64):
        assert pgsc.score_batches(files, int(gib * 2**30)) == at_16
        # Named only when Docker itself is too small for it: a retry gets all it has.
        assert ("5.txt.gz" in capsys.readouterr().err) is (gib < 20)
    less = [files[:1], files[1:3], files[3:5], files[5:]]
    assert pgsc.score_batches(files, 10 * 2**30) == less


def _batched_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, image: Sequence[str]
) -> tuple[Path, list[set[str]]]:
    """`run_pgsc_calc` on three scores that need two batches, batch N launched with
    `image[N]`; its results and the scores of each Nextflow run."""
    lab = tmp_path / "lab"
    rates = {"PGS000018": 0.9, "PGS000903": 0.6, "PGS000134": 0.8}
    scores = [_scoring_file(pgsc.scoring_file(lab, i), 4) for i in rates]
    ran: list[set[str]] = []
    works: set[str] = set()

    def nextflow(
        args: list[str], *, env: dict[str, str] | None = None, cwd: Path | None = None
    ) -> str:
        given = Path(args[args.index("--scorefile") + 1])
        ids = {p.name[:9] for p in given.parent.glob(given.name)}
        works.add(args[args.index("-w") + 1])
        write_task(Path(args[args.index("-w") + 1]), image[len(ran)], n=len(ran))
        write_results(
            Path(args[args.index("--outdir") + 1]), {i: rates[i] for i in ids}
        )
        ran.append(ids)
        return ""

    monkeypatch.setattr(pgsc, "run_tool", nextflow)
    monkeypatch.setattr(pgsc, "docker_memory", lambda: 8 * pgsc.BYTES_PER_VARIANT)
    target = tmp_path / "target.vcf.gz"
    out = tmp_path / "step"
    out.mkdir()
    results = pgsc.run_pgsc_calc(target, scores, pgsc.panel_path(lab), out, lab=lab)
    assert len(works) == 1  # what pgsc_calc stores there of the panel is built once
    return results, ran


def test_batches_merge_into_what_one_run_gives(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    results, ran = _batched_run(tmp_path, monkeypatch, [PINNED["plink2"]] * 2)
    assert ran == [{"PGS000018", "PGS000903"}, {"PGS000134"}]
    single = tmp_path / "single"
    write_results(single, {"PGS000018": 0.9, "PGS000903": 0.6, "PGS000134": 0.8})
    assert pgsc.parse_results(results) == pgsc.parse_results(single)
    assert pgsc.parse_similarity(results) == pgsc.parse_similarity(single)


def test_every_batch_passes_the_containment_check(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The last batch's unpinned task refuses the whole run."""
    images = [PINNED["plink2"], "ghcr.io/pgscatalog/plink2:2.00a5.10"]
    with pytest.raises(pgsc.ContainmentRefused, match="pinned"):
        _batched_run(tmp_path, monkeypatch, images)


def test_a_docker_that_damages_appends_is_refused_before_pgsc_calc(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """pgsc_calc's relabel step appends to its outputs, in containers Nextflow starts, so
    `run_container` never sees them: the check has to come from here."""

    def refuse(folder: Path) -> None:
        assert folder == tmp_path / "step"
        raise DockerUnavailable("Docker damages files")

    monkeypatch.setattr(pgsc, "check_appends", refuse)
    with pytest.raises(DockerUnavailable, match="damages"):
        _batched_run(tmp_path, monkeypatch, [])  # no image: a run would fail on it


def test_a_wrong_pairing_is_refused_after_the_first_batch(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The table holds no score, so the first batch's is every batch's: the next ones, an
    hour each, are not run (`image` has one: a second run would fail on it)."""
    real = pgsc.check_containment

    def check(work: Path) -> None:
        real(work)
        write_pairing(work, [REVERSED])

    monkeypatch.setattr(pgsc, "check_containment", check)
    with pytest.raises(pgsc.PgscFailed, match="BR-221"):
        _batched_run(tmp_path, monkeypatch, [PINNED["plink2"]])


@pytest.mark.parametrize("read", [pgsc.parse_results, pgsc.parse_similarity])
def test_batches_that_place_the_sample_differently_are_refused(
    tmp_path: Path, read: Any
) -> None:
    """Every batch projects the same genotypes on the same panel: a difference is a fault,
    and no batch's answer is picked over another's."""
    write_results(tmp_path / "batch-01", {"PGS000018": 0.9})
    write_results(tmp_path / "batch-02", {"PGS000903": 0.9}, population="MID")
    with pytest.raises(pgsc.PgscFailed, match="batches disagree"):
        read(tmp_path)


def test_run_pgsc_calc_offline_on_local_files_inside_its_step(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
    capsys: pytest.CaptureFixture[str],
) -> None:
    """Nextflow runs from the step's own directory, its work dir and outdir inside it, on
    the local scoring files (never `--pgs_id`), offline, with our config and the arm
    profile, scoring every score whatever its overlap, with pgsc_calc's default for
    multi-allelic matches and NXF_TEMP created; the results are kept only after the
    containment check passed. Docker with less than its memory floor warns, naming the
    user's setting, and the run goes on; no task asks for more than Docker has."""
    lab = tmp_path / "lab"
    scores = [pgsc.scoring_file(lab, i) for i in ("PGS000018", "PGS000903")]
    for path in scores:
        _scoring_file(path, 2)
    target = tmp_path / "step" / "input" / "target.vcf.gz"
    target.parent.mkdir(parents=True)
    target.write_bytes(b"vcf")
    out = tmp_path / "step"
    seen: dict[str, Any] = {}

    def nextflow(
        args: list[str], *, env: dict[str, str] | None = None, cwd: Path | None = None
    ) -> str:
        seen.update(args=args, env=env, cwd=cwd)
        assert env is not None and Path(env["NXF_TEMP"]).is_dir()
        write_task(Path(args[args.index("-w") + 1]), seen["image"])
        rates = {"PGS000018": 0.9, "PGS000903": 0.9}
        write_results(Path(args[args.index("--outdir") + 1]), rates)
        return ""

    monkeypatch.setattr(pgsc, "run_tool", nextflow)
    gate = tmp_path / "coreslot-gate"
    gate.touch()
    monkeypatch.setattr(tools, "GATE", gate)
    monkeypatch.setattr(pgsc, "docker_memory", lambda: int(14.9 * 2**30))
    monkeypatch.setattr(containers, "limited_memory", lambda: None)
    seen["image"] = PINNED["plink2"]
    results = pgsc.run_pgsc_calc(target, scores, pgsc.panel_path(lab), out, lab=lab)
    warned = capsys.readouterr().err
    assert "14.9 GiB" in warned and "Docker Desktop (Settings, Resources)" in warned
    assert set(pgsc.parse_results(results)) == {"PGS000018", "PGS000903"}
    args = seen["args"]
    assert args[args.index("--") + 1 :][:3] == [
        str(pgsc.nextflow_path(lab)),
        "run",
        str(pgsc.pgsc_calc_dir(lab) / "main.nf"),
    ]
    assert args[: args.index("--")] == [
        str(gate),
        pgsc.LABEL,
    ]  # one gate, the whole run
    joined = " ".join(args)
    assert (
        f"-profile {pgsc.profile()} -c" in joined and "--target_build GRCh38" in joined
    )
    assert f"--run_ancestry {pgsc.panel_path(lab)}" in joined
    assert "--min_overlap 0" in joined and "--keep_multiallelic" not in joined
    assert f"--max_memory {int(14.9 * 1024)}.MB" in joined
    assert "--pgs_id" not in joined and "--efo_id" not in joined
    assert seen["env"]["NXF_OFFLINE"] == "true"
    assert seen["env"]["NXF_HOME"] == str(pgsc.nxf_home(lab))
    assert seen["env"]["NXF_JAVA_HOME"] == str(pgsc.java_home(lab))
    # Everything the run writes is inside its step's directory.
    assert seen["cwd"] == out and Path(seen["env"]["NXF_TEMP"]).is_relative_to(out)
    for option in ("-w", "--outdir", "-c", "--input", "--scorefile"):
        assert Path(args[args.index(option) + 1]).is_relative_to(out), option
    # A task launched without the pinned image: the results are refused.
    seen["image"] = "ghcr.io/pgscatalog/plink2:2.00a5.10"
    other = tmp_path / "other"
    other.mkdir()
    with pytest.raises(pgsc.ContainmentRefused):
        pgsc.run_pgsc_calc(target, scores, pgsc.panel_path(lab), other, lab=lab)


# --- the source: a finding per score, APOE ---------------------------------------------------

CAD = next(s for s in load_scores() if s.pgs_id == "PGS000018")  # EUR, AFR, AMR, MID
SINGLE = "criteria_provided,_single_submitter"


def _context(tmp_path: Path, run_id: str) -> RunContext:
    return RunContext(
        run_id=run_id,
        lists=load_gene_lists(),
        grading=load_grading(),
        curations={},
        gene_level={},
        faf=FafTable.open(write_faf_table(tmp_path / "faf")),
        ba1_exceptions=frozenset(),
        inheritance={},
        male=True,
        haploid=lambda chrom, pos: False,
        source_version="20261011",
    )


def _store(tmp_path: Path, source: Source) -> tuple[duckdb.DuckDBPyConnection, str]:
    con = connect(tmp_path / "genomelab.duckdb")
    run_id = start_run(con, {}, {"pgsc_calc": pgsc.PGSC_CALC_VERSION})
    collected = source.collect(_context(tmp_path, run_id))
    with transaction(con):
        write_collected(StoreWriter(con, tmp_path / "work"), con, run_id, [collected])
    return con, run_id


def _statement(con: duckdb.DuckDBPyConnection, statement_id: str) -> dict[str, Any]:
    cursor = con.execute(
        "SELECT * FROM statement WHERE statement_id = ?", [statement_id]
    )
    row = cursor.fetchone()
    assert row is not None, statement_id
    return dict(zip([c[0] for c in cursor.description], row, strict=True))


def _result(rate: float, population: str = "EUR", low: bool = False) -> ScoreResult:
    # pgsc_calc runs with --min_overlap 0: a percentile whatever the rate.
    return ScoreResult(CAD.pgs_id, 90.0, 1.28, population, low, rate)


def test_low_overlap_unassessed(tmp_path: Path) -> None:
    """A score whose variants our target matches below 0.75 is unassessed with its rate:
    neither vid nor gene, its reason the overlap (schema 6), counted under that reason."""
    source = PrsSource(scores=[CAD], results={CAD.pgs_id: _result(0.6)}, apoe=())
    con, run_id = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert (row["kind"], row["vid"], row["gene"]) == ("unassessed", None, None)
    assert row["reason"] == "score overlap 0.60, below 0.75"
    assert json.loads(row["effect"])["score"] == {
        "percentile": None,
        "z": None,
        "population": "EUR",
        "match_rate": 0.6,
        "z_norm2": None,
        "decile": None,
    }
    result = query(con, run_id, Filters(min_validity=Validity.LIMITED))
    assert result.unassessed["by_gene"][""]["reasons"] == {
        "score overlap 0.60, below 0.75": 1
    }
    # The APOE result needs both ClinVar claims: none here, one input row dropped.
    (accounting,) = con.execute(
        "SELECT input_rows, unassessed, dropped FROM accounting WHERE tool = 'pgsc_calc'"
    ).fetchall()
    assert accounting[:2] == (2, 1)
    assert json.loads(accounting[2]) == {"apoe_no_clinvar_claim": 1}


def test_no_percentile_at_a_passing_rate_says_so(tmp_path: Path) -> None:
    result = ScoreResult(CAD.pgs_id, None, None, "EUR", False, 0.82)
    source = PrsSource(scores=[CAD], results={CAD.pgs_id: result}, apoe=())
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert (row["kind"], row["reason"]) == (
        "unassessed",
        "pgsc_calc gave no percentile",
    )


@pytest.mark.parametrize(
    ("population", "low", "validity", "reason"),
    [
        ("EUR", False, "moderate", None),
        ("MID", False, "moderate", None),
        (
            "EAS",
            False,
            "limited",
            (
                "the evaluations listed for it are in AFR, AMR, EUR, MID, none in EAS, where"
                " it is likely less accurate"
            ),
        ),
        ("EUR", True, "limited", "closest population EUR assigned with low confidence"),
    ],
)
def test_validity_by_ancestry_match(
    tmp_path: Path, population: str, low: bool, validity: str, reason: str | None
) -> None:
    """Moderate with an evaluation in the population pgsc_calc finds the user closest to,
    limited otherwise; the percentile and Z are against that population."""
    result = _result(0.9, population, low)
    source = PrsSource(scores=[CAD], results={CAD.pgs_id: result}, apoe=())
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert (row["kind"], row["topic"], row["validity"], row["reason"]) == (
        "finding",
        "risks",
        validity,
        "; ".join(r for r in (reason, DECILE_REASON) if r),
    )
    assert json.loads(row["effect"]) == {
        "relative": None,
        "absolute": None,
        "score": {
            "percentile": 90.0,
            "z": 1.28,
            "population": population,
            "match_rate": 0.9,
            "z_norm2": None,
            "decile": 10,
        },
    }
    claim = json.loads(row["claim"])
    assert (claim["type"], claim["pgs_id"], claim["condition"]) == (
        "pgs",
        "PGS000018",
        "coronary artery disease",
    )
    assert claim["evaluations"] == [list(e) for e in CAD.evaluations]
    assert (claim["weak"], claim["unfavourable"]) == (False, None)
    # https://medlineplus.gov/hdlthegoodcholesterol.html : "With HDL cholesterol, higher
    # numbers are better", so the claim of a score flagged so says its low end is the
    # unfavourable one.
    hdl = replace(CAD, low_unfavourable=True)
    source = PrsSource(scores=[hdl], results={CAD.pgs_id: _result(0.9)}, apoe=())
    con, _ = _store(tmp_path / "hdl", source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert json.loads(row["claim"])["unfavourable"] == "low"


def test_weak_score_carries_the_reason(tmp_path: Path) -> None:
    """A weak score keeps its validity and kind; only its reason (after the decile's) and
    claim say weak."""
    weak = replace(CAD, weak=True)
    source = PrsSource(scores=[weak], results={CAD.pgs_id: _result(0.9)}, apoe=())
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert (row["kind"], row["validity"], row["reason"]) == (
        "finding",
        "moderate",
        f"{DECILE_REASON}; {WEAK_REASON}",
    )
    assert json.loads(row["claim"])["weak"] is True


def test_a_caution_ends_the_reason_of_a_scored_row(tmp_path: Path) -> None:
    score = replace(CAD, caution="a rare disease")
    source = PrsSource(scores=[score], results={CAD.pgs_id: _result(0.9)}, apoe=())
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert row["reason"] == f"{DECILE_REASON}; a rare disease"


def test_a_score_evaluated_only_in_mixed_samples_says_so() -> None:
    score = replace(CAD, evaluations=(("PPM000001", "mixed"),))
    assert prs_validity(score, _result(0.9, "EUR"))[1] == (
        "the evaluations listed for it are in samples of mixed ancestry, none in EUR alone"
    )


@pytest.mark.parametrize(
    ("built_on", "population", "end"),
    [
        (
            "GWAS EUR 96.2%, EAS 3.5%, NR 0.3%",
            "EUR",
            "the ancestry it was mostly built on",
        ),
        (
            "GWAS EUR 96.2%, EAS 3.5%, NR 0.3%",
            "EAS",
            "where it is likely less accurate",
        ),
        ("GWAS SAS 100%", "CSA", "the ancestry it was mostly built on"),
        ("GWAS EUR 50%, EAS 50%", "EUR", "the ancestry it was mostly built on"),
        ("GWAS EUR 49.9%, EAS 50.1%", "EUR", "where it is likely less accurate"),
        ("GWAS MAE 100%", "EUR", "where it is likely less accurate"),
    ],
)
def test_a_score_is_not_called_less_accurate_in_the_ancestry_it_was_built_on(
    built_on: str, population: str, end: str
) -> None:
    score = replace(
        CAD, evaluations=(("PPM000001", "AMR"),), development_ancestry=built_on
    )
    assert prs_validity(score, _result(0.9, population)) == (
        Validity.LIMITED,
        f"the evaluations listed for it are in AMR, none in {population}, {end}",
    )


@pytest.mark.parametrize("rate", [0.9, 0.6])
def test_a_score_for_a_laboratory_test_says_first_that_it_is_none(
    rate: float, tmp_path: Path
) -> None:
    """The mark comes before the overlap and everything else, scored or not, and the claim
    carries `lab_test`."""
    score = replace(CAD, lab_test=True)
    source = PrsSource(scores=[score], results={CAD.pgs_id: _result(rate)}, apoe=())
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert row["reason"].startswith(f"{LAB_MARK}; ")
    assert json.loads(row["claim"])["lab_test"] is True


@pytest.mark.parametrize("rate", [0.9, 0.6])
def test_a_research_score_for_a_laboratory_test_says_so_first_too(
    rate: float, tmp_path: Path
) -> None:
    """The skill knows these rows by the claim's `lab_test`; the mark comes before an overlap
    under the limit."""
    score = next(s for s in load_research_scores() if s.condition == "total bilirubin")
    result = ScoreResult(score.pgs_id, 50.0, 0.0, "AFR", False, rate, 0.0)
    source = ResearchScoreSource(scores=[score], results={score.pgs_id: result})
    (row,) = source.collect(_context(tmp_path, "r1")).rows
    reason = str(row.statement["reason"])
    assert reason.startswith(f"{LAB_MARK}; ")
    assert ("score overlap 0.60, below 0.75" in reason) == (rate < 0.75)
    assert "22% of African" in reason and "none in AFR" not in reason
    assert json.loads(str(row.statement["claim"]))["lab_test"] is True


# Words that would read as a verdict on a blood value, and the units of one.
_VERDICT = re.compile(
    r"\b(high|low|higher|lower|raised|reduced|elevated|normal|abnormal|deficien\w+)\b"
    r"|\b[mµun]?(mol|g|IU|U)/(L|l|dL|mol)\b",
    re.IGNORECASE,
)


def test_no_laboratory_row_gives_a_verdict_on_the_blood_value(tmp_path: Path) -> None:
    """Every packaged one, at the top decile: its reason opens with the mark, and nothing
    in it says that the blood value is high or low, or gives a value or a unit."""
    chosen = [s for s in load_scores() if s.lab_test]
    research = [s for s in load_research_scores() if s.lab_test]
    results = {
        s.pgs_id: ScoreResult(s.pgs_id, 99.0, 2.3, "EUR", False, 0.9, 2.3)
        for s in (*chosen, *research)
    }
    sources = (
        PrsSource(scores=chosen, results=results, apoe=()),
        ResearchScoreSource(scores=research, results=results, sex="male"),
    )
    ctx = _context(tmp_path, "r1")
    rows = {
        str(row.statement["statement_id"]): str(row.statement["reason"])
        for source in sources
        for row in source.collect(ctx).rows
    }
    rows.pop("apoe:APOE", None)
    assert len(rows) == len(results) > 0
    for statement_id, reason in rows.items():
        assert reason.startswith(f"{LAB_MARK}; "), statement_id
        assert _VERDICT.search(reason) is None, reason


def test_weak_score_below_overlap_keeps_both_reasons(tmp_path: Path) -> None:
    weak = replace(CAD, weak=True)
    source = PrsSource(scores=[weak], results={CAD.pgs_id: _result(0.6)}, apoe=())
    con, run_id = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    reason = "score overlap 0.60, below 0.75; " + WEAK_REASON
    assert (row["kind"], row["reason"]) == ("unassessed", reason)
    result = query(con, run_id, Filters(min_validity=Validity.LIMITED))
    assert result.findings == []
    assert result.unassessed["by_gene"][""]["reasons"] == {reason: 1}


PROSTATE = replace(CAD, condition="prostate cancer", sex="male")


def test_a_score_for_the_other_sex_is_not_applicable(tmp_path: Path) -> None:
    """A woman gets no percentile for prostate cancer, not even a withheld one, and the
    reason says why; it stays findable by its condition (BR-238)."""
    source = PrsSource([PROSTATE], {CAD.pgs_id: _result(0.9)}, apoe=(), sex="female")
    con, run_id = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert (row["kind"], row["reason"]) == (
        "unassessed",
        "not applicable: this score is for men, and the run's sex is female",
    )
    score = json.loads(row["effect"])["score"]
    assert {score[k] for k in ("percentile", "decile", "z", "z_norm2")} == {None}
    claim = json.loads(row["claim"])
    assert claim["sex"] == "male"
    assert "withheld" not in claim
    result = query(con, run_id, Filters(min_validity=Validity.LIMITED, text="prostate"))
    assert result.unassessed["by_gene"][""]["reasons"] == {row["reason"]: 1}


def test_a_score_for_one_sex_needs_the_sex(tmp_path: Path) -> None:
    source = PrsSource([PROSTATE], {CAD.pgs_id: _result(0.9)}, apoe=(), sex=None)
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert (row["kind"], row["reason"]) == ("unassessed", SEX_UNDETERMINED)
    assert "withheld" not in json.loads(row["claim"])


@pytest.mark.parametrize("sex", ["male", None])
def test_a_score_for_ones_own_sex_or_for_anyone_is_scored(
    tmp_path: Path, sex: Sex | None
) -> None:
    score = CAD if sex is None else PROSTATE
    source = PrsSource([score], {CAD.pgs_id: _result(0.9)}, apoe=(), sex=sex)
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert (row["kind"], row["reason"]) == ("finding", DECILE_REASON)
    assert ("sex" in json.loads(row["claim"])) == (sex is not None)


FAULT = "row 3: effect_weight 'NA'"


def test_a_score_whose_file_cannot_be_read_is_unassessed_alone(tmp_path: Path) -> None:
    other = replace(CAD, pgs_id="PGS000001", condition="gout")
    source = PrsSource(
        [CAD, other], {"PGS000001": _result(0.9)}, apoe=(), faults={CAD.pgs_id: FAULT}
    )
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert (row["kind"], row["validity"], row["effect"], row["reason"]) == (
        "unassessed",
        "limited",
        None,
        f"the scoring program cannot read this score's file ({FAULT})",
    )
    assert _statement(con, "pgsc_calc:PGS000001")["kind"] == "finding"


def test_a_weak_or_laboratory_score_with_a_broken_file_still_says_what_is_more_exact(
    tmp_path: Path,
) -> None:
    told = {"exact_test": "the more exact test: a scan"}
    marked = {"lab_test": True}
    unread = f"the scoring program cannot read this score's file ({FAULT})"
    for has, said in ((told, told["exact_test"]), (marked, LAB_MARK)):
        chosen = PrsSource(
            [replace(CAD, weak=True, **has)], {}, apoe=(), faults={CAD.pgs_id: FAULT}
        )
        score = replace(_ADHD, **has)
        for source in (
            chosen,
            ResearchScoreSource([score], {}, faults={_ADHD.pgs_id: FAULT}),
            ResearchScoreSource([score], {}, failed="no Docker"),
        ):
            row = source.collect(_context(tmp_path, "r1")).rows[0]
            reason = str(row.statement["reason"])
            assert said in reason
            assert reason.startswith((unread, "research run failed: no Docker"))


def test_a_broken_files_own_text_stays_one_short_line_of_the_reason() -> None:
    said = _unreadable("unknown column " + "say this\n" * 500)
    assert "\n" not in said and len(said) < 200


def test_a_group_with_only_a_small_evaluation_reads_its_size() -> None:
    score = replace(
        CAD,
        evaluations=(("PPM000001", "EUR"),),
        uncounted_evaluations=(("PPM000002", "CSA", "only 30 cases"),),
    )
    small = "; the one in CSA does not count for the grade: only 30 cases"
    validity, why = prs_validity(score, _result(0.9, "CSA"))
    assert validity is Validity.LIMITED and (why or "").endswith(small)
    assert small not in (prs_validity(score, _result(0.9, "EAS"))[1] or "")
    assert prs_validity(score, _result(0.9, "EUR")) == (Validity.MODERATE, None)


def test_a_score_without_a_counted_evaluation_says_so(tmp_path: Path) -> None:
    score = replace(
        CAD,
        evaluations=(),
        uncounted_evaluations=(("PPM000002", "EUR", "why"),),
        development_ancestry="GWAS EUR 100%",
    )
    none = "no evaluation listed for it counts for the grade"
    small = "; the one in EUR does not count for the grade: why"
    assert prs_validity(score, _result(0.9, "EUR")) == (
        Validity.LIMITED,
        f"{none}, and EUR is the ancestry it was mostly built on{small}",
    )
    assert prs_validity(score, _result(0.9, "AFR")) == (
        Validity.LIMITED,
        f"{none}, and AFR is where it is likely less accurate",
    )
    source = PrsSource([score], {CAD.pgs_id: _result(0.9)}, apoe=())
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert row["source_level"] == "no PGS Catalog evaluation that counts"


def test_a_weak_scores_row_says_the_more_exact_test(tmp_path: Path) -> None:
    said = "the more exact test: a scan"
    weak = replace(CAD, weak=True, exact_test=said)
    source = PrsSource([weak], {CAD.pgs_id: _result(0.9)}, apoe=())
    con, _ = _store(tmp_path, source)
    assert said in _statement(con, f"pgsc_calc:{CAD.pgs_id}")["reason"].split("; ")
    research = replace(_ADHD, exact_test=said)
    result = ScoreResult(_ADHD.pgs_id, 90.0, 1.28, "EUR", False, 0.9, 0.4)
    for found in (
        ResearchScoreSource([research], {_ADHD.pgs_id: result}),
        ResearchScoreSource([research], {}, failed="no Docker"),
        ResearchScoreSource([research], {}, faults={_ADHD.pgs_id: FAULT}),
    ):
        (row,) = found.collect(_context(tmp_path, "r1")).rows
        assert said in str(row.statement["reason"]).split("; ")


def test_a_score_without_its_heaviest_variant_says_so_and_keeps_its_grade(
    tmp_path: Path,
) -> None:
    score = replace(CAD, heaviest_unread=60)
    source = PrsSource([score], {CAD.pgs_id: _result(0.9)}, apoe=())
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert (row["kind"], row["validity"]) == ("finding", "moderate")
    said = "its heaviest variant was not read, 60% of the score's weight"
    assert row["reason"].startswith(said)
    research = replace(_ADHD, heaviest_unread=17, low_unfavourable=True)
    result = ScoreResult(_ADHD.pgs_id, 90.0, 1.28, "EUR", False, 0.9, 0.4)
    source = ResearchScoreSource([research], {_ADHD.pgs_id: result})
    (found,) = source.collect(_context(tmp_path, "r1")).rows
    assert "was not read, 17% of" in str(found.statement["reason"])
    assert json.loads(str(found.statement["claim"]))["unfavourable"] == "low"


def _apoe_claim(
    allele: tuple[str, int, str, str], variation_id: int, stars: str
) -> Claim:
    chrom, pos, ref, alt = allele
    return Claim(
        variation_id=variation_id,
        gene="APOE",
        clnsig="drug_response",
        clnrevstat=stars,
        disease_ids="",
        condition="APOE allele",
        chrom=chrom,
        pos=pos,
        ref=ref,
        alt=alt,
        vid=make_vid(chrom, pos, ref, alt),
        rsid=None,
    )


def _graded(
    claim: Claim, dosage: str, level: Level
) -> tuple[Claim, Called, Reliability]:
    gt = {"0": "0/0", "1": "0/1", "2": "1/1"}.get(dosage, "./.")
    return claim, _called(dosage, gt), Reliability(None, level, (), (), None)


def test_apoe_e3e4(tmp_path: Path) -> None:
    """APOE from rs429358 (C, ε4) and rs7412 (T, ε2): one copy of rs429358's C alone is
    ε3/ε4, a gene-level finding under risks with its gene call at the weaker call's level;
    its validity is the weaker of the two SNPs' ClinVar claims, each SNP's strongest."""
    assert pgsc.apoe_genotype({APOE_E4: "1", APOE_E2: "0"}) == "ε3/ε4"
    assert pgsc.apoe_genotype({APOE_E4: "0", APOE_E2: "0"}) == "ε3/ε3"
    assert pgsc.apoe_genotype({APOE_E4: "2", APOE_E2: "0"}) == "ε4/ε4"
    assert pgsc.apoe_genotype({APOE_E4: "0", APOE_E2: "1"}) == "ε2/ε3"
    assert pgsc.apoe_genotype({APOE_E4: "unknown", APOE_E2: "0"}) is None
    # A double heterozygote is ε2/ε4 in trans, ε1/ε3 in cis, unknown unphased.
    double = {APOE_E4: "1", APOE_E2: "1"}
    assert pgsc.apoe_genotype(double, Phase.IN_TRANS) == "ε2/ε4"
    assert pgsc.apoe_genotype(double, Phase.IN_CIS) == "ε1/ε3"
    assert pgsc.apoe_genotype(double, Phase.UNPHASED) is None
    assert pgsc.apoe_genotype(double) is None
    # rs429358: a 3★ P (strong) and a drug response; rs7412: a drug response only.
    # A drug-response record says nothing of the diplotype's disease: neither limits it.
    strong = replace(
        _apoe_claim(APOE_E4, 17864, "reviewed_by_expert_panel"), clnsig="Pathogenic"
    )
    apoe = (
        _graded(strong, "1", Level.HIGH),
        _graded(_apoe_claim(APOE_E4, 17865, ""), "1", Level.HIGH),
        _graded(_apoe_claim(APOE_E2, 17848, SINGLE), "0", Level.MEDIUM),
    )
    con, _ = _store(tmp_path, PrsSource(scores=[], results={}, apoe=apoe))
    row = _statement(con, "apoe:APOE")
    assert (row["kind"], row["gene"], row["vid"], row["topic"]) == (
        "finding",
        "APOE",
        None,
        "risks",
    )
    assert (row["validity"], row["source_id"]) == ("strong", "17864")
    assert json.loads(row["claim"])["diplotype"] == "ε3/ε4"
    gene_call = con.execute(
        "SELECT diplotype, level FROM gene_call WHERE gene = 'APOE'"
    ).fetchone()
    assert gene_call == ("ε3/ε4", "medium")
    # Unphased, the double heterozygote is unassessed and says why; no gene call.
    con.close()
    shutil.rmtree(tmp_path / "work", ignore_errors=True)
    (tmp_path / "genomelab.duckdb").unlink()
    unphased = (apoe[0], _graded(apoe[2][0], "1", Level.MEDIUM))
    con, _ = _store(tmp_path, PrsSource(scores=[], results={}, apoe=unphased))
    row = _statement(con, "apoe:APOE")
    assert (row["kind"], row["reason"]) == (
        "unassessed",
        "ε2/ε4 or ε1/ε3: phase unknown",
    )
    assert con.execute("SELECT count(*) FROM gene_call").fetchone() == (0,)
    # Drug responses alone at both SNPs: no claim on the diplotype, dropped as without one.
    con.close()
    shutil.rmtree(tmp_path / "work", ignore_errors=True)
    (tmp_path / "genomelab.duckdb").unlink()
    con, _ = _store(tmp_path, PrsSource(scores=[], results={}, apoe=apoe[1:]))
    assert con.execute("SELECT count(*) FROM statement").fetchone() == (0,)
    [(dropped,)] = con.execute(
        "SELECT dropped FROM accounting WHERE tool = 'pgsc_calc'"
    ).fetchall()
    assert json.loads(dropped) == {"apoe_no_clinvar_claim": 1}


# --- slice 3f: the population similarity, and Z_norm2 ---------------------------------------

HG002 = Path(__file__).parent / "fixtures" / "hg002"


def _hg002_results(results: Path) -> Path:
    """HG002's pgsc_calc tables (Task 5's fixtures, sampleset `genomelab`) where
    `parse_results` and `parse_similarity` look, with a match summary for its one score."""
    score = results / pgsc.SAMPLESET / "score"
    match = results / pgsc.SAMPLESET / "match"
    score.mkdir(parents=True)
    match.mkdir(parents=True)
    for name in ("pgs", "popsimilarity"):
        text = (HG002 / f"hg002.{name}.txt").read_bytes()
        (score / f"genomelab_{name}.txt.gz").write_bytes(gzip.compress(text))
    (match / "genomelab_summary.csv").write_text(
        "dataset,accession,match_status,count\n"
        "genomelab,PGS000903_hmPOS_GRCh38,matched,1506\n"
        "genomelab,PGS000903_hmPOS_GRCh38,unmatched,299\n"
    )
    return results


def test_parse_similarity_hg002(tmp_path: Path) -> None:
    """The sampleset's row of the population similarity: the closest population, its
    low-confidence flag, and every `RF_P_<POP>` as a probability."""
    similarity = pgsc.parse_similarity(_hg002_results(tmp_path))
    assert similarity == pgsc.PopSimilarity(
        population="EUR",
        low_confidence=False,
        probabilities={
            "AFR": 0.0,
            "AMR": 0.12,
            "CSA": 0.01,
            "EAS": 0.01,
            "EUR": 0.65,
            "MID": 0.21,
        },
    )


def test_z_norm2_parsed_hg002(tmp_path: Path) -> None:
    """pgsc_calc's default normalisation writes `Z_norm2`, read by its column name."""
    (result,) = pgsc.parse_results(_hg002_results(tmp_path)).values()
    assert (result.pgs_id, result.percentile) == ("PGS000903", 31.18440779610195)
    assert result.z_norm2 == pytest.approx(-0.6061704546590493)
    assert result.match_rate == pytest.approx(1506 / 1805)


def test_z_norm2_absent_is_none(tmp_path: Path) -> None:
    write_results(tmp_path, {"PGS000018": 0.9})
    assert pgsc.parse_results(tmp_path)["PGS000018"].z_norm2 is None


@pytest.mark.parametrize(
    ("percentile", "expected"),
    [(0.0, 1), (9.99, 1), (10.0, 2), (50.0, 6), (99.9, 10), (100.0, 10)],
)
def test_decile_bounds(percentile: float, expected: int) -> None:
    """Review Focus 6: a percentile of 100.0 or 0.0 is decile 10 or 1, never 11 or 0."""
    assert decile(percentile) == expected


def test_scored_pgs_shows_decile_and_z_norm2(tmp_path: Path) -> None:
    """A scored statement's effect carries the decile and `Z_norm2` beside the percentile
    (kept for the change feed), and its reason says why deciles are shown."""
    result = ScoreResult(CAD.pgs_id, 91.5, 1.37, "EUR", False, 0.9, z_norm2=1.2)
    con, _ = _store(tmp_path, PrsSource([CAD], {CAD.pgs_id: result}, apoe=()))
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    score = json.loads(row["effect"])["score"]
    assert (score["percentile"], score["decile"], score["z_norm2"]) == (91.5, 10, 1.2)
    assert row["reason"] == DECILE_REASON
    assert DECILE_REASON == (
        "shown in deciles: one genome's score is less precise than its percentile"
        " (Ding et al., Nat Genet 2022)"
    )


# --- a low overlap's computed values, kept for the agent (`sources.withheld`) ----------------


def test_low_overlap_keeps_what_was_computed_under_withheld(tmp_path: Path) -> None:
    """The computed decile, percentile, match rate and population go under the claim's
    `withheld`: the statement stays unassessed, with nothing else moved."""
    source = PrsSource(scores=[CAD], results={CAD.pgs_id: _result(0.6)}, apoe=())
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert (row["kind"], row["reason"]) == (
        "unassessed",
        "score overlap 0.60, below 0.75",
    )
    assert json.loads(row["effect"])["score"]["percentile"] is None
    assert json.loads(row["claim"])["withheld"] == [
        {
            "reliability": "low",
            "reason": "score overlap 0.60, below 0.75",
            "value": {
                "decile": 10,
                "percentile": 90.0,
                "match_rate": 0.6,
                "population": "EUR",
            },
            "would_be": "finding",
            "significance": WITHHELD_SIGNIFICANCE,
            "confirm": None,
        }
    ]
    (accounting,) = con.execute(
        "SELECT input_rows, findings, unassessed FROM accounting"
        " WHERE tool = 'pgsc_calc'"
    ).fetchall()
    assert accounting == (2, 0, 1)  # the score and APOE, which is dropped


@pytest.mark.parametrize(
    "result",
    [
        _result(0.9),  # a passing rate: a finding, nothing withheld
        ScoreResult(CAD.pgs_id, None, None, "EUR", False, 0.6),  # nothing computed
    ],
)
def test_nothing_is_withheld_without_a_computed_low_overlap_value(
    tmp_path: Path, result: ScoreResult
) -> None:
    source = PrsSource(scores=[CAD], results={CAD.pgs_id: result}, apoe=())
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:{CAD.pgs_id}")
    assert "withheld" not in json.loads(row["claim"])


# --- the research layer ----------------------------------------------------------------------

_ADHD = ResearchScore(
    pgs_id="PGS002746",
    evaluations=(("PPM014922", "EUR"),),
    condition="ADHD",
    trait_efo="MONDO_0007743",
    topic=Topic.RISKS,  # a statement's topic is research, whatever the trait's
    publication="Lahey BB et al., J Psychiatr Res 2022, doi:10.1016/j.x",
    development_ancestry="GWAS EUR 96.2%",
    licence="the catalog's",
    why="evaluated only on behaviour scales",
)


def _research(rate: float, percentile: float | None = 90.0) -> ResearchScoreSource:
    result = ScoreResult(_ADHD.pgs_id, percentile, 1.28, "EUR", False, rate, 0.4)
    return ResearchScoreSource(scores=[_ADHD], results={_ADHD.pgs_id: result})


def test_a_research_score_is_one_labelled_statement(tmp_path: Path) -> None:
    """Its id, a limited validity, a source level naming the failed rule, a reason with
    its `why`, the deciles wording and that it says little about one person; topic
    research, never actionable, its score in `effect`."""
    con, _ = _store(tmp_path, _research(0.9))
    row = _statement(con, f"pgsc_calc:research:{_ADHD.pgs_id}")
    assert {
        k: row[k]
        for k in (
            "kind",
            "vid",
            "gene",
            "validity",
            "source_level",
            "topic",
            "actionable",
            "source",
            "source_id",
            "source_version",
        )
    } == {
        "kind": "finding",
        "vid": None,
        "gene": None,
        "validity": "limited",
        "source_level": RESEARCH_SOURCE_LEVEL,
        "topic": "research",
        "actionable": False,
        "source": PRS_RESEARCH_TOOL,
        "source_id": _ADHD.pgs_id,
        "source_version": pgsc.PGSC_CALC_VERSION,
    }
    assert row["reason"].split("; ") == [_ADHD.why, DECILE_REASON, RESEARCH_REASON]
    assert json.loads(row["effect"]) == {
        "relative": None,
        "absolute": None,
        "score": {
            "percentile": 90.0,
            "z": 1.28,
            "population": "EUR",
            "match_rate": 0.9,
            "z_norm2": 0.4,
            "decile": 10,
        },
    }
    claim = json.loads(row["claim"])
    assert claim["type"] == "pgs_research"
    assert (claim["condition"], claim["why"]) == ("ADHD", _ADHD.why)
    assert "withheld" not in claim
    (accounting,) = con.execute(
        "SELECT input_rows, findings, unassessed FROM accounting WHERE tool = ?",
        [PRS_RESEARCH_TOOL],
    ).fetchall()
    assert accounting == (1, 1, 0)


def test_a_research_score_below_the_overlap_is_shown_with_it(tmp_path: Path) -> None:
    """Nothing is hidden from the agent: a low overlap only says so, first in the reason."""
    con, _ = _store(tmp_path, _research(0.6))
    row = _statement(con, f"pgsc_calc:research:{_ADHD.pgs_id}")
    assert row["kind"] == "finding"
    assert row["reason"].split("; ")[0] == "score overlap 0.60, below 0.75"
    assert json.loads(row["effect"])["score"]["percentile"] == 90.0


def test_a_research_score_pgsc_calc_could_not_score_is_unassessed(
    tmp_path: Path,
) -> None:
    con, _ = _store(tmp_path, _research(0.9, percentile=None))
    row = _statement(con, f"pgsc_calc:research:{_ADHD.pgs_id}")
    assert (row["kind"], row["validity"]) == ("unassessed", "limited")
    assert row["reason"].startswith("pgsc_calc gave no percentile")
    assert json.loads(row["effect"])["score"]["decile"] is None


def test_a_research_score_states_a_low_confidence_population(tmp_path: Path) -> None:
    """As a chosen score's reason does (`prs_validity`), in the same place."""
    result = ScoreResult(_ADHD.pgs_id, 90.0, 1.28, "EUR", True, 0.9, 0.4)
    source = ResearchScoreSource(scores=[_ADHD], results={_ADHD.pgs_id: result})
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:research:{_ADHD.pgs_id}")
    assert row["reason"].split("; ") == [
        "closest population EUR assigned with low confidence",
        _ADHD.why,
        DECILE_REASON,
        RESEARCH_REASON,
    ]


def test_a_research_score_for_the_other_sex_is_not_applicable(tmp_path: Path) -> None:
    score = replace(_ADHD, sex="female")
    result = ScoreResult(_ADHD.pgs_id, 90.0, 1.28, "EUR", False, 0.9, 0.4)
    source = ResearchScoreSource([score], {_ADHD.pgs_id: result}, sex="male")
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:research:{_ADHD.pgs_id}")
    assert (row["kind"], row["effect"], row["reason"]) == (
        "unassessed",
        None,
        "not applicable: this score is for women, and the run's sex is male",
    )


def test_a_research_score_whose_file_cannot_be_read_is_unassessed(
    tmp_path: Path,
) -> None:
    source = ResearchScoreSource([_ADHD], {}, faults={_ADHD.pgs_id: FAULT})
    (row,) = source.collect(_context(tmp_path, "r1")).rows
    assert row.statement["kind"] == "unassessed"
    assert str(row.statement["reason"]).split("; ") == [
        f"the scoring program cannot read this score's file ({FAULT})",
        _ADHD.why,
        RESEARCH_REASON,
    ]


def test_a_research_score_that_could_not_run_is_unassessed_with_what_failed(
    tmp_path: Path,
) -> None:
    source = ResearchScoreSource(scores=[_ADHD], results={}, failed="exit status 1")
    con, _ = _store(tmp_path, source)
    row = _statement(con, f"pgsc_calc:research:{_ADHD.pgs_id}")
    assert {
        k: row[k] for k in ("kind", "validity", "topic", "actionable", "effect")
    } == {
        "kind": "unassessed",
        "validity": "limited",
        "topic": "research",
        "actionable": False,
        "effect": None,
    }
    assert row["reason"].split("; ") == [
        "research run failed: exit status 1",
        _ADHD.why,
        RESEARCH_REASON,
    ]
