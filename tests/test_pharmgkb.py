"""PharmGKB's clinical annotations (the ClinPGx download): levels 1B, 2A and 2B on drugs
PharmCAT's report does not name, each located at its rsID's allele in the run's ClinVar GRCh38 release and
graded on the user's call there, as findings under drugs when carried. No annotation text,
and so no dosing text, is read.

The downloads here are `fixtures.pharmgkb_mini`'s, built per test; no ClinPGx data is
committed.
"""

import json
import zipfile
from compression import zstd
from dataclasses import replace
from pathlib import Path

import pysam
import pytest
from fixtures.clinvar_mini import write_clinvar
from fixtures.faf_mini import write_faf_table
from fixtures.grch38_mini import write_reference
from fixtures.pharmgkb_mini import Ann, Layout, write_annotations

from genokeeper.config import load_grading
from genokeeper.evidence.clinvar import (
    APART_CLINPGX_REASON,
    NO_CLINPGX_REASON,
    NO_CONCLUSION,
)
from genokeeper.evidence.frequency import FafTable
from genokeeper.evidence.pharmgkb import (
    DOWNLOADS,
    LESS,
    MORE,
    RESEARCH_LEVEL,
    ClinicalAnnotations,
    beside,
    by_vid,
    clinvar_alleles,
    directions,
    genotype_label,
    in_words,
    left_by_drug,
    left_by_pharmcat,
    locate,
    panel_frequencies,
    read_clinical_annotations,
)
from genokeeper.genelists import load_gene_lists
from genokeeper.genotype.gvcf import NOCALL_REASON, Called
from genokeeper.genotype.reliability import Reliability
from genokeeper.panel.build import Claim, ClaimSet
from genokeeper.pgx.pharmcat import DOSING, PHARMCAT_GENES
from genokeeper.pipeline import CallMismatch, check_calls
from genokeeper.query import Filters, query, unassessed_reason
from genokeeper.sources import RunContext, write_collected
from genokeeper.sources.panel import ClaimsSource, grade_claim
from genokeeper.sources.pharmgkb import (
    DIRECTION_UNREAD,
    NO_LABEL,
    NO_TEXT,
    PHARMGKB_RESEARCH_TOOL,
    PHARMGKB_TOOL,
    RESEARCH_REASON,
    PharmGkbSource,
    genotype_share,
)
from genokeeper.store.db import (
    Level,
    RowType,
    Validity,
    connect,
    start_run,
    transaction,
)
from genokeeper.store.writer import StoreWriter

TNF = Ann("655384799", "rs1800629", "TNF", "2B", ("AA", "AG", "GG"), worse=("AA", "AG"))
VKORC1 = Ann("655385028", "rs8050894", "VKORC1", "1B", ("CC", "CG", "GG"))
SCN1A = Ann(
    "613978931", "rs3812718", "SCN1A", "2B", category="Dosage", drugs="carbamazepine"
)
LEVEL_1A = Ann("1449309937", "rs1065852", "MTHFR", "1A")
LEVEL_3 = Ann("655384602", "rs951439", "RGS4", "3")
HAPLOTYPES = Ann("1139506787", "CYP2A6*1, CYP2A6*2", "CYP2A6", "1B", ("*1/*1",))
CHRNA5 = Ann(
    "981204902",
    "rs16969968",
    "CHRNA5",
    "1B",
    ("AA", "AG", "GG"),
    category="Toxicity;Dosage",
    drugs="nicotine",
    phenotypes="Tobacco Use Disorder",
    worse=("AA", "AG"),
)
# ClinPGx's own words, https://www.clinpgx.org/clinicalAnnotation/1446905691 (CC BY-SA 4.0).
_ANEMIA = (
    "Patients with the rs1127354 {} genotype and chronic hepatitis C may have {} risk of"
    " anemia {} when treated with peginterferon alfa-2b and ribavirin. However, conflicting"
    " evidence has been reported."
)
ITPA = Ann(
    "1446905691",
    "rs1127354",
    "ITPA",
    "2B",
    ("AA", "AC", "CC"),
    category="Toxicity",
    drugs="ribavirin",
    phenotypes="Anemia",
    texts=(
        _ANEMIA.format(
            "AA", "a decreased", "when compared to patients with the CC genotype"
        ),
        _ANEMIA.format(
            "AC", "a decreased", "when compared to patients with the CC genotype"
        ),
        _ANEMIA.format(
            "CC", "an increased", "as compared to patients with the AA or AC genotype"
        ),
    ),
)


def _download(
    tmp_path: Path, annotations: list[Ann], layout: Layout = "summary"
) -> Path:
    name = DOWNLOADS[0] if layout == "summary" else DOWNLOADS[1]
    return write_annotations(tmp_path / layout / name, annotations, layout=layout)


def _graded(read: ClinicalAnnotations) -> tuple[object, ...]:
    """Everything a download's reading gives the grading: the annotations kept (id,
    variant, gene, level, categories, drugs, phenotypes, genotypes), how many rows there
    were and where the others went."""
    return (read.annotations, read.input_rows, read.dropped, read.created)


def test_level_1a_ignored(tmp_path: Path) -> None:
    """1A restates a guideline and is never used; levels 3 and 4 are not either. Every
    row is counted: kept, or dropped by its level."""
    path = _download(tmp_path, [LEVEL_1A, LEVEL_3, TNF, CHRNA5])
    read = read_clinical_annotations(path)
    assert [a.annotation_id for a in read.annotations] == [TNF.id, CHRNA5.id]
    assert read.input_rows == 4
    assert {k: v for k, v in read.dropped.items() if v} == {"level_1a": 1, "level_3": 1}
    assert read.created == "20250705"
    (tnf, chrna5) = read.annotations
    assert (tnf.variant, tnf.gene, tnf.level, tnf.genotypes) == (
        "rs1800629",
        "TNF",
        "2B",
        ("AA", "AG", "GG"),
    )
    assert chrna5.drugs == ("nicotine",)
    assert chrna5.phenotypes == ("Tobacco Use Disorder",)


def test_the_live_download_comes_first() -> None:
    assert DOWNLOADS == ("summaryAnnotations.zip", "clinicalAnnotations.zip")


def test_reads_the_live_summary_layout(tmp_path: Path) -> None:
    """The live download (`summary_annotations.tsv` keyed by `Summary Annotation ID`) is
    read as the frozen one was: the same columns, the id kept as the annotation's id."""
    path = _download(tmp_path, [LEVEL_1A, LEVEL_3, TNF, CHRNA5], "summary")
    read = read_clinical_annotations(path)
    assert [a.annotation_id for a in read.annotations] == [TNF.id, CHRNA5.id]
    assert read.input_rows == 4
    assert {k: v for k, v in read.dropped.items() if v} == {"level_1a": 1, "level_3": 1}
    assert read.created == "20250705"
    (tnf, chrna5) = read.annotations
    assert (tnf.variant, tnf.gene, tnf.level, tnf.genotypes) == (
        "rs1800629",
        "TNF",
        "2B",
        ("AA", "AG", "GG"),
    )
    assert (chrna5.categories, chrna5.drugs) == (("Toxicity",), ("nicotine",))


def test_still_reads_the_frozen_clinical_layout(tmp_path: Path) -> None:
    """An older dated folder holds the frozen download (`clinical_annotations.tsv` keyed by
    `Clinical Annotation ID`); it is still read."""
    path = _download(tmp_path, [LEVEL_1A, TNF, CHRNA5], "clinical")
    assert path.name == "clinicalAnnotations.zip"
    read = read_clinical_annotations(path)
    assert [a.annotation_id for a in read.annotations] == [TNF.id, CHRNA5.id]
    assert read.input_rows == 3
    assert read.dropped["level_1a"] == 1


def test_same_grades_for_ids_in_both_layouts(tmp_path: Path) -> None:
    """The same rows in either layout give the same annotations, counts and ids, so a
    statement (`pharmgkb:<id>`) is graded alike across the switch."""
    rows = [LEVEL_1A, LEVEL_3, TNF, VKORC1, SCN1A, HAPLOTYPES, CHRNA5]
    old = read_clinical_annotations(_download(tmp_path, rows, "clinical"))
    new = read_clinical_annotations(_download(tmp_path, rows, "summary"))
    assert old.annotations
    assert _graded(old) == _graded(new)


def test_a_zip_with_neither_layout_names_both(tmp_path: Path) -> None:
    path = tmp_path / "other.zip"
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("CREATED_2026-10-05.txt", "Created.\n")
        z.writestr("annotations.tsv", "x\n")
    with pytest.raises(
        ValueError, match="summary_annotations.tsv.*clinical_annotations.tsv"
    ):
        read_clinical_annotations(path)


def test_a_zip_mixing_the_layouts_is_refused(tmp_path: Path) -> None:
    """A table of one layout beside the other's allele table is neither download."""
    path = tmp_path / "mixed.zip"
    with zipfile.ZipFile(path, "w") as z:
        z.writestr("CREATED_2026-10-05.txt", "Created.\n")
        z.writestr("summary_annotations.tsv", "x\n")
        z.writestr("clinical_ann_alleles.tsv", "x\n")
    with pytest.raises(ValueError, match="not the ClinPGx"):
        read_clinical_annotations(path)


# PharmCAT's drugs in one report, each under its gene and from its source: atorvastatin
# (SLCO1B1), efavirenz (CYP2B6), quetiapine (CYP3A4), tacrolimus (CYP3A5), warfarin (CYP2C9,
# CYP4F2, VKORC1), acenocoumarol (VKORC1 alone, DPWG's) and peginterferon (IFNL3).
REPORTED = {
    ("SLCO1B1", "atorvastatin", "CPIC"),
    ("CYP2B6", "efavirenz", "CPIC"),
    ("CYP3A4", "quetiapine", "DPWG"),
    ("CYP3A5", "tacrolimus", "CPIC"),
    ("CYP3A5", "tacrolimus", "DPWG"),
    ("CYP2C9", "warfarin", "CPIC"),
    ("CYP4F2", "warfarin", "CPIC"),
    ("VKORC1", "warfarin", "CPIC"),
    ("VKORC1", "acenocoumarol", "DPWG"),
    ("IFNL3", "peginterferon alfa-2a", "CPIC"),
}


@pytest.mark.parametrize(
    ("gene", "drugs", "left"),
    [
        ("VKORC1", "warfarin", False),
        ("CYP4F2", "warfarin", False),
        (
            "CYP3A4",
            "tacrolimus",
            True,
        ),  # named under CYP3A5, not CYP3A4: kept beside it
        ("CYP2C9", "acenocoumarol", True),  # named under VKORC1 only
        ("VKORC1", "acenocoumarol", False),
        ("VKORC1", "Acenocoumarol", False),
        ("CYP2B6", "nevirapine;efavirenz", False),  # one of its drugs, for its gene
        ("CYP2B6", "efavirenz", False),
        ("CYP3A4", "efavirenz", True),  # a drug PharmCAT names under another gene
        ("SLCO1B1", "HMG-CoA reductase inhibitors", False),  # the class of atorvastatin
        ("CYP3A4", "HMG-CoA reductase inhibitors", True),  # not SLCO1B1's statin
        ("CYP3A4", "fentanyl", True),
        ("CYP2B6", "nevirapine", True),
        ("F5", "hormonal contraceptives for systemic use", True),
        ("TNF", "warfarin", True),  # no gene of PharmCAT's
        ("CYP2C9;VKORC1", "warfarin", False),  # both its genes have it
        (
            "CYP2C9;VKORC1",
            "acenocoumarol",
            True,
        ),  # only VKORC1 has it: CYP2C9's part is ClinPGx's
        (
            "IFNL3;IFNL4",
            "peginterferon alfa-2a",
            False,
        ),  # IFNL4 is no gene PharmCAT calls
    ],
)
def test_pharmcat_answers_a_drug_only_for_the_gene_it_names_it_under(
    tmp_path: Path, gene: str, drugs: str, left: bool
) -> None:
    """A 1B-2B annotation is PharmCAT's to answer only where its report names one of the
    annotation's drugs under the annotation's own gene, and under each gene of it that
    PharmCAT calls; a drug it names under another gene leaves the annotation beside that
    result, which is another gene's."""
    assert {"VKORC1", "CYP3A4", "CYP2B6", "SLCO1B1", "F5", "IFNL3"} <= PHARMCAT_GENES
    row = Ann("1451985380", "rs2242480", gene, "2A", drugs=drugs)
    read = read_clinical_annotations(_download(tmp_path, [row]))
    assert read.dropped["pharmcat_gene"] == 0
    kept, answered = left_by_drug(read.annotations, REPORTED)
    assert (len(kept), answered) == ((1, 0) if left else (0, 1))


def test_the_statin_class_is_kept_without_a_statin(tmp_path: Path) -> None:
    """The class is PharmCAT's only through a member the report names for the gene."""
    row = Ann(
        "981345382", "rs4149056", "SLCO1B1", "2A", drugs="HMG-CoA reductase inhibitors"
    )
    read = read_clinical_annotations(_download(tmp_path, [row]))
    kept, answered = left_by_drug(read.annotations, REPORTED - {REPORTED_STATIN})
    assert (kept, answered) == (read.annotations, 0)


REPORTED_STATIN = ("SLCO1B1", "atorvastatin", "CPIC")


def test_a_kept_annotation_names_the_result_beside_it(tmp_path: Path) -> None:
    """No result of ClinPGx's stands beside a PharmCAT result on the same drug without both
    sources named: the note says which gene, which source and the drug."""
    rows = [
        Ann("1", "rs2242480", "CYP3A4", "2A", drugs="tacrolimus"),
        Ann("2", "rs1", "CYP2C9", "2A", drugs="acenocoumarol"),
        Ann("3", "rs2", "CYP2B6", "2A", drugs="nevirapine"),
        Ann("4", "rs3", "CYP3A4", "2A", drugs="tacrolimus;warfarin"),
        Ann("5", "rs4", "VKORC1", "2A", drugs="warfarin"),
    ]
    read = read_clinical_annotations(_download(tmp_path, rows))
    notes = {a.annotation_id: beside(a, REPORTED) for a in read.annotations}
    end = ": a separate result, for another gene"
    assert notes["1"] == (
        "PharmCAT's report for this run also gives tacrolimus under CYP3A5 (CPIC, DPWG)"
        + end
    )
    assert notes["2"] == (
        "PharmCAT's report for this run also gives acenocoumarol under VKORC1 (DPWG)"
        + end
    )
    assert notes["3"] is None  # PharmCAT names none of its drugs
    # two genes with different sources stay apart
    split = Ann("6", "rs5", "CYP3A4", "2A", drugs="allopurinol")
    (six,) = read_clinical_annotations(_download(tmp_path, [split])).annotations
    two = {("ABCG2", "allopurinol", "DPWG"), ("HLA-B", "allopurinol", "CPIC")}
    assert beside(six, two) == (
        "PharmCAT's report for this run also gives allopurinol under ABCG2 (DPWG) and"
        " allopurinol under HLA-B (CPIC)" + end
    )
    assert notes["4"] == (
        "PharmCAT's report for this run also gives tacrolimus under CYP3A5 (CPIC, DPWG)"
        " and warfarin under CYP2C9, CYP4F2, VKORC1 (CPIC)" + end
    )
    # its own gene's result answers the fifth: it is not left, so it has no note to carry
    left, _ = left_by_drug(read.annotations, REPORTED)
    assert [a.annotation_id for a in left] == ["1", "2", "3", "4"]


LINK = (
    "This allele has been shown to be in linkage disequilibrium with the HLA-B*58:01 allele"
    " in some populations, which has a strong association with allopurinol-induced SCARs."
)


def test_a_note_does_not_call_a_linked_result_separate(tmp_path: Path) -> None:
    """HLA-A and allopurinol: ClinPGx's own text says the allele is linked to HLA-B*58:01,
    PharmCAT's result, so the note gives that sentence and not "a separate result"."""
    texts = tuple(
        f"Patients with the {g} genotype may have an increased risk. {LINK}"
        for g in ("CC", "CT", "TT")
    )
    row = Ann("1", "rs1", "HLA-A", "2A", drugs="allopurinol", texts=texts)
    (read,) = read_clinical_annotations(_download(tmp_path, [row])).annotations
    note = beside(read, {("HLA-B", "allopurinol", "CPIC")})
    assert note is not None
    assert "also gives allopurinol under HLA-B (CPIC)" in note
    assert "separate" not in note and LINK in note


@pytest.mark.parametrize(
    ("gene", "drug", "reported", "note"),
    [
        (
            "HLA-B",
            "antiepileptics",
            {
                ("HLA-B", "carbamazepine", "CPIC"),
                ("HLA-B", "phenytoin", "CPIC"),
                ("HLA-B", "abacavir", "CPIC"),
            },
            (
                "PharmCAT's report for this run also gives carbamazepine, phenytoin under HLA-B"
                " (CPIC): ClinPGx's antiepileptics is a class that holds carbamazepine, phenytoin,"
                " a related result, not the same one"
            ),
        ),
        (
            "UGT1A1",
            "SN-38",
            {("UGT1A1", "irinotecan", "CPIC"), ("UGT1A1", "atazanavir", "CPIC")},
            (
                "PharmCAT's report for this run also gives irinotecan under UGT1A1 (CPIC):"
                " ClinPGx's SN-38 is the active form of irinotecan,"
                " a related result, not the same one"
            ),
        ),
    ],
)
def test_a_class_or_a_metabolite_stands_beside_pharmcats_result_for_the_same_gene(
    tmp_path: Path, gene: str, drug: str, reported: set[tuple[str, str, str]], note: str
) -> None:
    row = Ann("1", "rs1", gene, "2A", drugs=drug)
    (read,) = read_clinical_annotations(_download(tmp_path, [row])).annotations
    assert beside(read, reported) == note
    assert (
        beside(read, {(gene, "somedrug", "CPIC")}) is None
    )  # another drug of the gene


def test_a_gene_pharmcat_does_not_call_gets_the_note_too(tmp_path: Path) -> None:
    """CES1 and clopidogrel (and APOE, HLA-C, SCN1A): such an annotation is always left, and
    stands beside PharmCAT's result on the drug under its own gene, so it says so."""
    row = Ann("1", "rs1", "CES1", "2B", drugs="clopidogrel")
    (read,) = read_clinical_annotations(_download(tmp_path, [row])).annotations
    assert "CES1" not in PHARMCAT_GENES
    note = beside(read, {("CYP2C19", "clopidogrel", "CPIC")})
    assert note is not None and "clopidogrel under CYP2C19 (CPIC)" in note


def test_a_located_statement_beside_pharmcats_names_both_sources(
    tmp_path: Path,
) -> None:
    row = Ann("1", "rs2242480", "CYP3A4", "2A", drugs="tacrolimus", worse=("TT",))
    read = read_clinical_annotations(_download(tmp_path, [row]))
    (kept,) = read.annotations
    note = beside(kept, REPORTED)
    assert note is not None
    allele = ("chr7", 99763843, "C", "T")
    for notes, expected in (({"1": note}, True), ({}, False)):
        source = PharmGkbSource(
            [(kept, allele, _called("2"), RELIABLE)],
            1,
            {},
            read.created,
            beside=notes,
        )
        (out,) = source.collect(_context(tmp_path)).rows
        s = out.statement
        assert s["source_level"] == "ClinPGx level 2A"
        assert (note in str(s["reason"])) is expected


def test_a_download_without_its_tables_is_refused(tmp_path: Path) -> None:
    path = tmp_path / "clinicalAnnotations.zip"
    path.write_bytes(b"<html>maintenance</html>")
    with pytest.raises(ValueError, match="not the ClinPGx clinical annotations"):
        read_clinical_annotations(path)


@pytest.mark.tools
def test_annotations_located_at_their_clinvar_allele(tmp_path: Path) -> None:
    """An rsID's allele comes from the run's ClinVar GRCh38 release, normalised; it is kept
    only where its REF and ALT are both among the annotation's genotype bases (both on the
    plus strand), and only one allele may match."""
    fasta = write_reference(tmp_path / "ref.fa")
    with pysam.FastaFile(str(fasta)) as f:
        base = {pos: f.fetch("chr1", pos - 1, pos) for pos in (100, 200, 300, 400)}

    def other(b: str, skip: str = "") -> str:
        return next(x for x in "ACGT" if x not in (b, skip))

    flip = str.maketrans("ACGT", "TGCA")
    alt = {pos: other(b) for pos, b in base.items()}
    records = [
        ("1", 100, 1, base[100], alt[100], {"CLNSIG": "drug_response", "RS": "100"}),
        ("1", 200, 2, base[200], alt[200], {"CLNSIG": "Benign", "RS": "200"}),
        ("1", 300, 3, base[300], alt[300], {"CLNSIG": "Benign", "RS": "300"}),
        ("1", 300, 4, base[300], other(base[300], alt[300]), {"RS": "300"}),
        ("1", 400, 5, base[400], f"{alt[400]}A", {"RS": "400"}),
    ]
    clinvar = write_clinvar(tmp_path / "clinvar.vcf.gz", "GRCh38", records)

    def labels(pos: int, *, flipped: bool = False) -> tuple[str, ...]:
        r, a = base[pos], alt[pos]
        if flipped:
            r, a = r.translate(flip), a.translate(flip)
        return (r + r, r + a, a + a)

    annotations = [
        Ann("1", "rs100", "GENEA", "2A", labels(100)),
        Ann("2", "rs200", "GENEB", "2B", labels(200, flipped=True)),
        Ann("3", "rs300", "GENEC", "2B", (base[300] * 2, alt[300] + base[300])),
        Ann("4", "rs400", "GENED", "2B", labels(400)),
        Ann("5", "rs999", "GENEE", "2B"),
        HAPLOTYPES,
    ]
    read = read_clinical_annotations(_download(tmp_path, annotations))
    index = clinvar_alleles(clinvar, {a.variant for a in read.annotations}, fasta=fasta)
    assert index["rs100"] == [("chr1", 100, base[100], alt[100])]
    located, dropped = locate(read.annotations, index)
    assert [(a.annotation_id, allele) for a, allele in located] == [
        ("1", ("chr1", 100, base[100], alt[100])),
        ("3", ("chr1", 300, base[300], alt[300])),
    ]
    assert {k: v for k, v in dropped.items() if v} == {
        "alleles_differ": 1,  # the minus-strand bases of rs200
        "not_a_snv": 1,  # rs400 is an insertion
        "rsid_not_in_clinvar": 1,
        "not_an_rsid": 1,
    }


def _context(tmp_path: Path) -> RunContext:
    return RunContext(
        run_id="run-1",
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
        cpic_levels={("CHRNA5", "nicotine"): "B"},
    )


def _called(dosage: str) -> Called:
    gt = {"0": "0/0", "1": "0/1", "2": "1/1", "unknown": "./."}[dosage]
    warnings = (NOCALL_REASON,) if dosage == "unknown" else ()
    row = RowType.NOCALL if dosage == "unknown" else RowType.PASS
    return Called(gt, dosage, row, 40, 30, None, None, warnings)


RELIABLE = Reliability(p_wrong=1e-6, level=Level.HIGH, flags=(), warnings=())


def test_carried_annotation_is_finding(tmp_path: Path) -> None:
    """The genotype the source calls worse: a finding under drugs; unknown, or a text that
    speaks of a dose: unassessed. 1B is strong, 2A and 2B moderate. The claim holds no
    dosing word: such a text and a category naming dose are left out."""
    read = read_clinical_annotations(
        _download(tmp_path, [TNF, CHRNA5, SCN1A, Ann("9", "rs9", "GENEX", "2A")])
    )
    tnf, chrna5, scn1a, genex = read.annotations
    rows = [
        (chrna5, ("chr15", 78590583, "G", "A"), _called("2"), RELIABLE),
        (tnf, ("chr6", 31575254, "G", "A"), _called("1"), RELIABLE),
        (scn1a, ("chr2", 166078000, "C", "T"), _called("0"), RELIABLE),
        (genex, ("chr1", 1000, "C", "T"), _called("unknown"), RELIABLE),
    ]
    source = PharmGkbSource(
        rows,
        input_rows=6,
        dropped={"level_1a": 2},
        version=read.created,
        frequencies={("chr15", 78590583, "G", "A"): 0.2},
    )
    collected = source.collect(_context(tmp_path))
    assert collected.tool == PHARMGKB_TOOL == "pharmgkb"
    by_id = {r.statement["statement_id"]: r for r in collected.rows}
    chr15 = by_id[f"pharmgkb:{chrna5.annotation_id}"]
    s = chr15.statement
    assert (s["kind"], s["topic"], s["validity"]) == ("finding", "drugs", "strong")
    assert (s["source"], s["source_id"], s["source_version"]) == (
        "pharmgkb",
        chrna5.annotation_id,
        "20250705",
    )
    assert s["source_level"] == "ClinPGx level 1B"
    assert s["gene"] == "CHRNA5" and s["vid"] == "GRCh38:chr15:78590583:G:A"
    assert s["actionable"] is True  # CPIC level B for (CHRNA5, nicotine)
    assert chr15.variant == {
        "run_id": "run-1",
        "vid": "GRCh38:chr15:78590583:G:A",
        "rsid": "rs16969968",
    }
    assert chr15.call is not None and chr15.call["dosage"] == "2"
    claim = json.loads(str(s["claim"]))
    assert claim == {
        "schema": "genokeeper.claim/1",
        "type": "pharmgkb_clinical_annotation",
        "annotation_id": chrna5.annotation_id,
        "gene": "CHRNA5",
        "category": "Toxicity",
        "condition": "Tobacco Use Disorder",
        "drugs": [{"drug": "nicotine"}],
        "genotype_label": "AA",
        "direction": "less favourable",
        "text": CHRNA5.text("AA"),
        "genotype_share": 0.04,
    }
    tnf_row = by_id[f"pharmgkb:{tnf.annotation_id}"].statement
    assert (tnf_row["kind"], tnf_row["validity"], tnf_row["actionable"]) == (
        "finding",
        "moderate",
        False,
    )
    scn1a_row = by_id[f"pharmgkb:{scn1a.annotation_id}"].statement
    assert (scn1a_row["kind"], scn1a_row["reason"]) == ("unassessed", NO_TEXT)
    scn1a_claim = json.loads(str(scn1a_row["claim"]))
    assert (scn1a_claim["category"], scn1a_claim["text"]) == (None, None)
    assert (scn1a_claim["genotype_label"], scn1a_claim["genotype_share"]) == (
        "CC",
        None,
    )
    assert by_id[f"pharmgkb:{genex.annotation_id}"].statement["kind"] == "unassessed"
    for row in collected.rows:
        text = json.dumps(row.statement)
        assert not DOSING.search(text), text
    assert (collected.input_rows, collected.dropped) == (6, {"level_1a": 2})


def _kinds(tmp_path: Path, ann: Ann, ref: str, alt: str) -> list[object]:
    """The kinds of `ann` at no, one and two copies of `alt`."""
    (read,) = read_clinical_annotations(_download(tmp_path, [ann])).annotations
    rows = [(read, ("chr1", 1000, ref, alt), _called(d), RELIABLE) for d in "012"]
    collected = PharmGkbSource(rows, 3, {}, "20261205").collect(_context(tmp_path))
    return [r.statement["kind"] for r in collected.rows]


def test_the_sources_own_words_decide_which_genotype_is_a_finding(
    tmp_path: Path,
) -> None:
    """ITPA rs1127354: the reference homozygote is the one at "an increased risk of
    anemia"; before, the carriers of the protective allele were the finding."""
    assert _kinds(tmp_path, ITPA, "C", "A") == ["finding", "non_finding", "non_finding"]


def test_the_runs_check_reads_the_genotype_from_the_call(tmp_path: Path) -> None:
    """A finding on two reference copies passes where the source calls that genotype the
    worse; a kind or a genotype the call does not give is refused. An unread text is
    unassessed on a known call, and says why."""
    read = read_clinical_annotations(_download(tmp_path, [ITPA, SCN1A])).annotations
    sites = [("chr20", 3213196, "C", "A"), ("chr2", 166078000, "C", "T")]
    source = PharmGkbSource(
        [(a, s, _called("0"), RELIABLE) for a, s in zip(read, sites, strict=True)],
        2,
        {},
        "20261205",
    )
    con = connect(tmp_path / "genomelab.duckdb")
    run_id = start_run(con, {}, {"pharmgkb": "20261205"})
    ctx = replace(_context(tmp_path), run_id=run_id)
    with transaction(con):
        write_collected(
            StoreWriter(con, tmp_path / "work"), con, run_id, [source.collect(ctx)]
        )
    check_calls(con, run_id)
    (site,) = query(con, run_id, Filters(), list_unassessed=True).to_json()[
        "unassessed_sites"
    ]
    assert (site["gene"], unassessed_reason(site)) == ("SCN1A", NO_TEXT)

    itpa = "WHERE statement_id = 'pharmgkb:1446905691'"
    con.execute("BEGIN")
    con.execute("UPDATE call SET dosage = 'unknown' WHERE vid LIKE '%:3213196:%'")
    with pytest.raises(CallMismatch, match="1 ClinPGx annotations"):
        check_calls(con, run_id)
    con.execute("ROLLBACK")
    for change in (
        "kind = 'non_finding'",
        "vid = 'GRCh38:chr9:1:C:A'",  # no call there
        "claim = replace(CAST(claim AS VARCHAR), '\"CC\"', '\"AC\"')",
    ):
        con.execute("BEGIN")
        con.execute(f"UPDATE statement SET {change} {itpa}")
        with pytest.raises(CallMismatch, match="1 ClinPGx annotations"):
            check_calls(con, run_id)
        con.execute("ROLLBACK")


BY_DISEASE = (
    "{} risk for aspirin sensitivity but patients with chronic urticaria may have {} risk"
    " for aspirin sensitivity"
)
BETWEEN = (
    "a decreased risk of harm as compared to patients with the AA genotype, but an"
    " increased risk"
)
_SAID = "Patients with the {} genotype may have {} as compared to patients with the {} genotype"


@pytest.mark.parametrize(
    ("category", "texts", "read"),
    [
        pytest.param(
            # https://www.clinpgx.org/clinicalAnnotation/655385102, salmeterol
            "Efficacy",
            [("a decreased response", "GG"), ("an increased response", "AA")]
            + [("an increased response", "AA")],
            {"AA": LESS, "AG": MORE, "GG": MORE},
            id="the heterozygote with the better",
        ),
        pytest.param(
            "Toxicity",
            [("an increased risk of harm", "AG or GG")]
            + [(BETWEEN, "GG")]
            + [("a decreased risk of harm", "AA or AG")],
            {"AA": LESS, "AG": LESS, "GG": MORE},
            id="between the two: worse than one",
        ),
        pytest.param(
            # https://www.clinpgx.org/clinicalAnnotation/981237713, cisplatin
            "Toxicity",
            [("a decreased risk for drug toxicity and a decreased response", "GG")] * 2
            + [("an increased risk for drug toxicity and an increased response", "AA")],
            {},
            id="two outcomes",
        ),
        pytest.param(
            # https://www.clinpgx.org/clinicalAnnotation/982030805, clopidogrel
            "Metabolism/PK",
            [("increased exposure to clopidogrel", "GG")] * 2
            + [("decreased exposure to clopidogrel", "AA")],
            {},
            id="an outcome not judged",
        ),
        pytest.param(
            "Toxicity",
            [("an increased response", "GG")] * 2 + [("a decreased response", "AA")],
            {},
            id="a response to a poison",
        ),
        pytest.param(
            "Efficacy",
            [("an increased response", "GG")] * 2 + [("an increased response", "AA")],
            {},
            id="texts that contradict each other",
        ),
        pytest.param(
            "Efficacy",
            [("an increased response (decreased survival)", "GG")] * 2
            + [("a decreased response", "AA")],
            {},
            id="a bracket that disagrees",
        ),
        pytest.param(
            "Efficacy",
            [("an increased response if treated early", "GG")] * 2
            + [("a decreased response", "AA")],
            {},
            id="a condition",
        ),
        pytest.param(
            # https://www.clinpgx.org/clinicalAnnotation/1043858680, aspirin
            "Toxicity",
            [(BY_DISEASE.format("an increased", "a decreased"), "AG or GG")]
            + [(BY_DISEASE.format("a decreased", "an increased"), "AA")] * 2,
            {},
            id="opposite statements by disease",
        ),
        pytest.param(
            "Toxicity",
            [("an increased risk of harm", "GG or GG")]
            + [("an increased risk of harm", "GG")]
            + [("a decreased risk of harm", "AA")],
            {},
            id="a genotype named twice",
        ),
        pytest.param(
            "Toxicity",
            [("an increased risk and severity of harm", "GG")] * 2
            + [("a decreased risk and severity of harm", "AA")],
            {},
            id="a second outcome after the first",
        ),
        pytest.param(
            "Toxicity",
            [("an increased risk of harm", "GG when part of a haplotype")] * 2
            + [("a decreased risk of harm", "AA")],
            {},
            id="another variant's allele",
        ),
        pytest.param(
            "Toxicity",
            [("an increased risk of harm", "GG, however the evidence is contradictory")]
            * 2
            + [("a decreased risk of harm", "AA")],
            {},
            id="evidence that contradicts itself",
        ),
    ],
)
def test_a_direction_is_read_only_by_the_rule(
    category: str, texts: list[tuple[str, str]], read: dict[str, str]
) -> None:
    said = {
        g: _SAID.format(g, what, others) + ". Other factors may also play a part."
        for g, (what, others) in zip(("AA", "AG", "GG"), texts, strict=True)
    }

    assert directions(said, [category], ["a drug"], ["A disease"]) == read


@pytest.mark.parametrize(
    "who",
    [
        "Male patients with the {} genotype",  # clinicalAnnotation/1450812333
        "Pediatric patients with the {} genotype",  # clinicalAnnotation/1183704238
        "Patients with the {} genotype and who carry the HLA-B*13:01 allele",
        "Patients who receive a donor liver with the {} genotype",
        "Patients with the {} genotype and decreased renal function",
    ],
)
def test_a_text_about_some_people_is_not_read(who: str) -> None:
    """The verdict would be given to everyone with the genotype; a donor's genotype is not
    the person's at all."""

    def said(who: str) -> dict[str, str]:
        worse = (
            " may have an increased risk of harm as compared to patients with the GG"
        )
        better = (
            " may have a decreased risk of harm as compared to patients with the AA"
        )
        return {
            g: f"{who.format(g)}{worse if g != 'GG' else better} genotype."
            for g in ("AA", "AG", "GG")
        }

    assert directions(said(who), ["Toxicity"], [], []) == {}
    everyone = said("Patients with the {} genotype and asthma")
    assert len(directions(everyone, ["Toxicity"], [], [])) == 3


@pytest.mark.parametrize(
    ("drugs", "conditions", "read"),
    [
        (["etanercept"], ["Psoriasis"], True),
        # https://www.clinpgx.org/clinicalAnnotation/1450812333: "an increased response to
        # nicotine (assessed by nicotine reward, perception, mood ...)"
        (["nicotine"], ["Tobacco Use Disorder"], False),
        (["Ethanol"], ["Alcohol abuse"], False),
        (["morphine", "nortriptyline"], ["Pain"], False),
        # A provocation test: more response is a worse asthma.
        (["methacholine"], ["Asthma"], False),
        (["etanercept"], [], False),
    ],
)
def test_more_response_is_better_only_to_a_treatment_of_the_condition(
    drugs: list[str], conditions: list[str], read: bool
) -> None:
    said = {g: TNF.text(g) for g in ("AA", "AG", "GG")}

    assert bool(directions(said, ["Efficacy"], drugs, conditions)) is read


@pytest.mark.parametrize(
    "texts",
    [
        # Two genotypes each worse than the other, the third better than one of them.
        {
            "AA": ("increased", "GG"),
            "AG": ("decreased", "AA"),
            "GG": ("increased", "AA"),
        },
        # Each worse than the next, round in a ring: no pair disagrees, and none is better.
        {
            "AA": ("increased", "AG"),
            "AG": ("increased", "GG"),
            "GG": ("increased", "AA"),
        },
    ],
)
def test_three_texts_that_do_not_agree_are_not_read(
    texts: dict[str, tuple[str, str]],
) -> None:
    said = {
        g: _SAID.format(g, f"an {c} risk of harm", o) for g, (c, o) in texts.items()
    }
    assert directions(said, ["Toxicity"], [], []) == {}


def test_a_direction_with_no_genotype_after_it_is_not_read() -> None:
    whole = {
        "AA": _SAID.format("AA", "an increased risk of harm", "GG"),
        "AG": _SAID.format("AG", "an increased risk of harm", "GG"),
        "GG": _SAID.format("GG", "a decreased risk of harm", "AA"),
    }
    assert len(directions(whole, ["Toxicity"], [], [])) == 3
    ended = {g: f"{t} and a decreased risk of harm" for g, t in whole.items()}
    assert directions(ended, ["Toxicity"], [], []) == {}


def test_two_texts_of_three_are_not_enough() -> None:
    said = {
        "AA": _SAID.format("AA", "a decreased response", "GG"),
        "GG": _SAID.format("GG", "an increased response", "AA"),
    }
    assert directions(said, ["Efficacy"], ["a drug"], ["A disease"]) == {}


def test_a_text_on_how_much_of_a_drug_is_needed_is_not_kept(tmp_path: Path) -> None:
    """https://www.clinpgx.org/clinicalAnnotation/1450373514: "may have lower morphine
    requirements" speaks of a dose without the word."""
    text = "Postoperative patients with the {} genotype may have lower morphine requirements"
    labels = ("AA", "AG", "GG")
    il1b = Ann("1450373514", "rs1143634", "IL1B", "2B", labels, drugs="morphine")
    il1b = replace(il1b, texts=tuple(text.format(g) for g in labels))
    (read,) = read_clinical_annotations(_download(tmp_path, [il1b])).annotations

    assert read.texts == {}


def test_an_annotation_without_a_verdict_says_the_true_reason(tmp_path: Path) -> None:
    """The text and the page stay where the call, not the text, is the cause."""
    unread = replace(
        ITPA, texts=tuple(f"Of {g} little is known." for g in ITPA.genotypes)
    )
    site = ("chr20", 3213196, "C", "A")
    said = {}
    for ann in (ITPA, unread, SCN1A):
        folder = tmp_path / str(len(said))
        folder.mkdir()
        (read,) = read_clinical_annotations(_download(folder, [ann])).annotations
        for gt, dosage in (("0/0", "0"), ("0/2", "0"), ("./.", "unknown")):
            called = replace(_called(dosage), gt=gt)
            source = PharmGkbSource(
                [(read, site, called, RELIABLE)],
                1,
                {},
                "20261205",
                frequencies={site: 0.1},
            )
            (row,) = source.collect(_context(tmp_path)).rows
            claim = json.loads(str(row.statement["claim"]))
            assert claim["annotation_id"] == ann.id
            assert claim["genotype_share"] == (0.81 if gt == "0/0" else None)
            said[ann.gene, len(said), gt] = row.statement["reason"]

    assert list(said.values()) == [
        *(None, NO_LABEL, None),
        *(DIRECTION_UNREAD, NO_LABEL, None),
        *(NO_TEXT, NO_LABEL, None),
    ]


def test_a_text_about_another_genotype_is_not_read() -> None:
    said = {g: TNF.text(g) for g in ("AA", "AG", "GG")}
    assert directions(said, ["Efficacy"], ["a drug"], ["A disease"]) == {
        "AA": LESS,
        "AG": LESS,
        "GG": MORE,
    }

    assert (
        directions({**said, "AG": said["AA"]}, ["Efficacy"], ["a drug"], ["A disease"])
        == {}
    )


def test_a_tumours_variant_is_no_statement(tmp_path: Path) -> None:
    """https://www.clinpgx.org/clinicalAnnotation/981475450: "Patients with the somatic
    rs121434569 CT genotype"."""
    text = "Patients with the somatic rs121434569 {} genotype may have resistance."
    labels = ("CC", "CT", "TT")
    egfr = Ann("981475450", "rs121434569", "EGFR", "2B", labels)
    egfr = replace(egfr, texts=tuple(text.format(g) for g in labels))
    read = read_clinical_annotations(_download(tmp_path, [egfr]))

    located, dropped = locate(
        read.annotations, {"rs121434569": [("chr7", 55181378, "C", "T")]}
    )
    assert (located, dropped["somatic"]) == ([], 1)


@pytest.mark.parametrize(
    ("gt", "dosage", "label"),
    [
        ("0/0", "0", "CC"),
        ("1|0", "1", "AC"),
        ("1/1", "2", "AA"),
        ("1", "1", None),  # one X in a man
        ("0/2", "0", None),  # another allele
        ("1/2", "1", None),
        ("./.", "unknown", None),
    ],
)
def test_the_sources_label_of_a_call(gt: str, dosage: str, label: str | None) -> None:
    assert genotype_label("C", "A", gt, dosage) == label


def test_how_common_a_genotype_is_comes_from_the_panel(tmp_path: Path) -> None:
    pvar = tmp_path / "panel.pvar.zst"
    pvar.write_bytes(
        zstd.compress(
            b"##header\n#CHROM\tPOS\tID\tREF\tALT\tFILTER\tINFO\n"
            b"20\t3213196\tx\tC\tA\tPASS\tAC=1;AF=0.1;AF_afr=0.5\n"
            b"20\t3213196\ty\tC\tG\tPASS\tAF=0.3\n"
            b"X\t100\tz\tC\tA\tPASS\tAF=0.3\n"
        )
    )
    here, lacking = ("chr20", 3213196, "C", "A"), ("chr20", 3213197, "C", "A")

    on_x = ("chrX", 100, "C", "A")
    assert panel_frequencies(pvar, [here, lacking, on_x]) == {here: 0.1}
    assert [genotype_share(0.1, d) for d in "012"] == [0.81, 0.18, 0.01]
    assert genotype_share(None, "0") is None


# --- slice 3f: level 3 as a research layer ------------------------------------------------

RESEARCH = Ann(
    "655384602",
    "rs951439",
    "RGS4",
    "3",
    ("CC", "CT", "TT"),
    category="Efficacy;Dosage",
    drugs="risperidone",
    phenotypes="Schizophrenia",
    worse=("CT", "TT"),
)


def test_level_3_is_research(tmp_path: Path) -> None:
    """A level-3 row is not the `pharmgkb` tool's statement (still counted `level_3`
    there) but is carried to the research layer: a `pharmgkb_research` finding under
    research, limited, never actionable, with its own reason and source level."""
    read = read_clinical_annotations(_download(tmp_path, [RESEARCH, TNF]))
    assert RESEARCH_LEVEL == "3"
    assert [a.annotation_id for a in read.annotations] == [TNF.id]
    assert [a.annotation_id for a in read.research] == [RESEARCH.id]
    assert read.dropped["level_3"] == 1
    [rgs4] = read.research
    source = PharmGkbSource(
        [(rgs4, ("chr1", 163150000, "C", "T"), _called("1"), RELIABLE)],
        input_rows=1,
        dropped={},
        version=read.created,
        tool=PHARMGKB_RESEARCH_TOOL,
    )
    collected = source.collect(_context(tmp_path))
    assert collected.tool == PHARMGKB_RESEARCH_TOOL == "pharmgkb_research"
    [row] = collected.rows
    s = row.statement
    assert s["statement_id"] == f"pharmgkb_research:{RESEARCH.id}"
    assert (s["kind"], s["topic"], s["validity"], s["actionable"]) == (
        "finding",
        "research",
        "limited",
        False,
    )
    assert (s["reason"], s["source_level"]) == (RESEARCH_REASON, "ClinPGx level 3")
    assert (s["source"], s["source_id"]) == ("pharmgkb_research", RESEARCH.id)
    assert RESEARCH_REASON == "one study or an unconfirmed association"


def test_level_3_dropped_in_pharmcat_gene_and_dosing(tmp_path: Path) -> None:
    """In a gene PharmCAT gives a drug, a level-3 row is PharmCAT's (`pharmcat_gene`)
    whatever its own drug; its dosing category is left out as a 1B–2B one's is."""
    cyp2c19 = Ann("1043999", "rs12248560", "CYP2C19", "3", category="Dosage;Toxicity")
    read = read_clinical_annotations(_download(tmp_path, [cyp2c19, RESEARCH]))
    left, answered = left_by_pharmcat(read.research, {"CYP2C19"})
    assert [a.annotation_id for a in left] == [RESEARCH.id]
    assert answered == 1
    by_id = {a.annotation_id: a for a in read.research}
    assert by_id[cyp2c19.id].categories == ("Toxicity",)
    assert by_id[RESEARCH.id].categories == ("Efficacy",)
    for a in read.research:
        assert not any(DOSING.search(x) for x in (*a.categories, *a.drugs))


def test_level_4_still_dropped(tmp_path: Path) -> None:
    level_4 = Ann("655384999", "rs4", "GENE4", "4")
    read = read_clinical_annotations(_download(tmp_path, [level_4, TNF]))
    assert [a.annotation_id for a in read.annotations] == [TNF.id]
    assert read.research == []
    assert {k: v for k, v in read.dropped.items() if v} == {"level_4": 1}


def test_research_accounting_balances(tmp_path: Path) -> None:
    """Each tool's statements plus its drops are its input rows: `pharmgkb` counts the
    level-3 row as `level_3`, `pharmgkb_research` its level-3 rows by where they went."""
    cyp2c19 = Ann("1043999", "rs12248560", "CYP2C19", "3")
    unlocated = Ann("1043998", "rs999", "GENEZ", "3")
    read = read_clinical_annotations(
        _download(tmp_path, [RESEARCH, cyp2c19, unlocated, TNF, LEVEL_1A])
    )
    alleles = {
        "rs951439": [("chr1", 163150000, "C", "T")],
        "rs1800629": [("chr6", 31575254, "G", "A")],
    }
    sources = []
    for annotations, tool, input_rows, drops in (
        (read.annotations, PHARMGKB_TOOL, read.input_rows, read.dropped),
        (read.research, PHARMGKB_RESEARCH_TOOL, len(read.research), {}),
    ):
        left, answered = left_by_pharmcat(annotations, {"CYP2C19"})
        located, dropped = locate(left, alleles)
        dropped["pharmcat_gene"] += answered
        sources.append(
            PharmGkbSource(
                [(a, allele, _called("1"), RELIABLE) for a, allele in located],
                input_rows=input_rows,
                dropped={r: drops.get(r, 0) + dropped[r] for r in dropped},
                version=read.created,
                tool=tool,
            )
        )
    con = connect(tmp_path / "genomelab.duckdb")
    run_id = start_run(con, {}, {"pharmgkb": read.created})
    ctx = replace(_context(tmp_path), run_id=run_id)
    with transaction(con):
        write_collected(
            StoreWriter(con, tmp_path / "work"),
            con,
            run_id,
            [s.collect(ctx) for s in sources],
        )
    rows = con.execute(
        "SELECT tool, input_rows, findings, dropped FROM accounting ORDER BY tool"
    ).fetchall()
    tallies = {
        tool: (n, found, {k: v for k, v in json.loads(d).items() if v})
        for tool, n, found, d in rows
    }
    assert tallies == {
        "pharmgkb": (5, 1, {"level_1a": 1, "level_3": 3}),
        "pharmgkb_research": (
            3,
            1,
            {"pharmcat_gene": 1, "rsid_not_in_clinvar": 1},
        ),
    }


def test_aldh2_rs671_reaches_drugs(tmp_path: Path) -> None:
    """Slice 3f, "Traits": ALDH2 rs671 is in ClinPGx at 2B (annotation 1450810451,
    ethanol, Toxicity), outside PharmCAT's genes, so the existing path already gives a
    statement under drugs; the trait (`trait:ALDH2`) is about breaking alcohol down. The
    source calls GG the worse."""
    aldh2 = Ann(
        "1450810451",
        "rs671",
        "ALDH2",
        "2B",
        ("AA", "AG", "GG"),
        category="Toxicity",
        drugs="ethanol",
        phenotypes="Alcohol abuse",
        worse=("GG",),
    )
    read = read_clinical_annotations(_download(tmp_path, [aldh2]))
    (kept,) = read.annotations
    left, answered = left_by_drug(read.annotations, set())
    assert (left, answered) == ([kept], 0)
    located, _ = locate(left, {"rs671": [("chr12", 111803962, "G", "A")]})
    source = PharmGkbSource(
        [(a, allele, _called("0"), RELIABLE) for a, allele in located],
        input_rows=1,
        dropped={},
        version=read.created,
    )
    (row,) = source.collect(_context(tmp_path)).rows
    s = row.statement
    assert (s["statement_id"], s["kind"], s["topic"], s["validity"]) == (
        "pharmgkb:1450810451",
        "finding",
        "drugs",
        "moderate",
    )
    assert s["gene"] == "ALDH2" and s["vid"] == "GRCh38:chr12:111803962:G:A"


def test_one_row_per_variant_on_clinpgx(tmp_path: Path) -> None:
    """Owner's ruling A3s: a ClinVar drug_response claim at an rsID with a kept ClinPGx
    annotation points to it, so the variant has one row at its ClinPGx level. ClinVar's
    record names no genotype, so it draws no conclusion there, at any genotype: ClinPGx's own
    statements do, each for its drugs. A claim at another allele of the rsID is not touched."""
    labels = ("AA", "AG", "GG")
    drugs = "methotrexate"
    mthfr = Ann(
        "1000000002", "rs900002", "MTHFR", "2A", labels, drugs=drugs, worse=("AA",)
    )
    weaker = Ann(
        "1000000001", "rs900002", "MTHFR", "2B", labels, drugs=drugs, worse=("AA",)
    )
    read = read_clinical_annotations(_download(tmp_path, [weaker, mthfr]))
    allele = ("chr1", 11796321, "G", "A")
    ctx = replace(
        _context(tmp_path),
        clinpgx=by_vid((a, allele) for a in read.annotations),
    )
    named = "1000000002 (level 2A: methotrexate), 1000000001 (level 2B: methotrexate)"
    assert {v: in_words(f) for v, f in ctx.clinpgx.items()} == {
        "GRCh38:chr1:11796321:G:A": named
    }
    kept = next(a for a in read.annotations if a.level == "2A")
    rows = (
        PharmGkbSource([(kept, allele, _called("1"), RELIABLE)], 1, {}, read.created)
        .collect(ctx)
        .rows
    )
    claim = Claim(
        variation_id=3520,
        gene="MTHFR",
        clnsig="drug_response",
        clnrevstat="reviewed_by_expert_panel",
        disease_ids="",
        condition="methotrexate response",
        chrom="chr1",
        pos=11796321,
        ref="G",
        alt="A",
        vid="GRCh38:chr1:11796321:G:A",
        rsid="rs900002",
    )
    assert [r.statement["validity"] for r in rows] == ["moderate"]
    for dosage in "012":
        grade = grade_claim(claim, _called(dosage), ctx, None)
        assert (grade.kind, grade.level, grade.reason) == (
            "unassessed",
            Validity.LIMITED,
            f"{NO_CONCLUSION}{named}",
        )
    other = replace(claim, alt="T", vid="GRCh38:chr1:11796321:G:T")
    alone = grade_claim(other, _called("1"), ctx, None)
    assert (alone.kind, alone.reason) == ("finding", NO_CLINPGX_REASON)
    # Level 3 is named after the others, and only the first five are.
    many = [
        (replace(kept, annotation_id=f"30{i}", level="3"), allele) for i in range(5)
    ]
    text = in_words(by_vid([*many, (kept, allele)])[claim.vid])
    assert text.startswith("1000000002 (level 2A: methotrexate), 300 (level 3: ")
    assert text.endswith("303 (level 3: methotrexate) and 1 more")


@pytest.mark.parametrize("dosage", ["0", "1", "2"])
def test_clinvars_record_draws_no_conclusion_where_clinpgx_gives_none(
    tmp_path: Path, dosage: str
) -> None:
    """https://www.clinpgx.org/clinicalAnnotation/1444672766 (F2 rs1799963) compares also
    with people who take no contraceptives, and is not read. A ClinVar drug-response record
    at such an allele is neither a finding nor "not a finding", carried or not; it says why
    and where to read, through the run's check, the query and the carrier view."""
    text = (
        "Patients with the rs1799963 {} genotype who are taking oral contraceptives (OCs) may"
        " have {} risk for deep vein thrombosis (DVT), as compared to patients with the {}"
        " genotype or those who are not taking oral contraceptives."
    )
    f2 = Ann(
        "1444672766",
        "rs1799963",
        "F2",
        "2B",
        ("AA", "AG", "GG"),
        drugs="contraceptives",
        category="Toxicity",
        texts=(
            text.format("AA", "an increased", "GG"),
            text.format("AG", "an increased", "GG"),
            text.format("GG", "a decreased", "AA"),
        ),
    )
    (read,) = read_clinical_annotations(_download(tmp_path, [f2])).annotations
    allele = ("chr11", 46739505, "G", "A")
    called = _called(dosage)
    con = connect(tmp_path / "genomelab.duckdb")
    run_id = start_run(con, {}, {})
    ctx = replace(
        _context(tmp_path),
        run_id=run_id,
        clinpgx=by_vid([(read, allele)]),
    )
    claim = Claim(
        variation_id=13310,
        gene="F2",
        clnsig="drug_response",
        clnrevstat="reviewed_by_expert_panel",
        disease_ids="",
        condition="contraceptives response",
        chrom="chr11",
        pos=46739505,
        ref="G",
        alt="A",
        vid="GRCh38:chr11:46739505:G:A",
        rsid="rs1799963",
    )
    sources = [
        ClaimsSource(ClaimSet([claim], 1, {}), [(claim, called, RELIABLE)]),
        PharmGkbSource([(read, allele, called, RELIABLE)], 1, {}, "20261205"),
    ]
    with transaction(con):
        write_collected(
            StoreWriter(con, tmp_path / "work"),
            con,
            run_id,
            [s.collect(ctx) for s in sources],
        )

    check_calls(con, run_id)
    every = Filters(min_validity=Validity.LIMITED)
    listed = query(con, run_id, every, list_unassessed=True).to_json()
    said = {s["id"]: unassessed_reason(s) for s in listed["unassessed_sites"]}
    assert said["pharmgkb:1444672766"] == DIRECTION_UNREAD
    assert said["clinvar:13310"].startswith(f"{NO_CONCLUSION}1444672766 (level 2B: ")
    con.execute(
        "UPDATE statement SET reason = NULL WHERE statement_id = 'clinvar:13310'"
    )
    with pytest.raises(CallMismatch, match="1 unassessed claims on a known call"):
        check_calls(con, run_id)


def _carried_record(condition: str, gene: str, vid: str) -> Claim:
    chrom, pos, ref, alt = vid.split(":")[1:]
    return Claim(
        variation_id=16899,
        gene=gene,
        clnsig="drug_response",
        clnrevstat="criteria_provided,_multiple_submitters,_no_conflicts",
        disease_ids="",
        condition=condition,
        chrom=chrom,
        pos=int(pos),
        ref=ref,
        alt=alt,
        vid=vid,
        rsid="rs4244285",
    )


@pytest.mark.parametrize(
    ("annotation_drug", "annotation_gene", "same"),
    [
        ("clopidogrel", "CYP2C19", True),
        ("phenytoin", "CYP2C19", False),  # another medicine: it takes nothing
        ("clopidogrel", "CYP2C9", False),  # the same medicine in another gene
        ("HMG-CoA reductase inhibitors", "CYP2C19", False),
    ],
)
def test_only_a_clinpgx_annotation_on_the_same_medicine_and_gene_takes_a_clinvar_record(
    tmp_path: Path, annotation_drug: str, annotation_gene: str, same: bool
) -> None:
    """CYP2C19 rs4244285 and clopidogrel (CPIC level A), carried: a ClinPGx annotation at the
    allele about phenytoin neither makes the record unassessed nor takes its flag. PR 226's
    ruling: the same medicine AND the same gene."""
    ann = Ann("1448615589", "rs4244285", annotation_gene, "3", drugs=annotation_drug)
    (read,) = read_clinical_annotations(_download(tmp_path, [ann])).research
    allele = ("chr10", 94781859, "G", "A")
    vid = "GRCh38:chr10:94781859:G:A"
    claim = _carried_record(
        "not_provided|Clopidogrel_response|MEPHENYTOIN", "CYP2C19", vid
    )
    ctx = replace(
        _context(tmp_path),
        clinpgx=by_vid([(read, allele)]),
        cpic_levels={("CYP2C19", "clopidogrel"): "A"},
    )
    grade = grade_claim(claim, _called("1"), ctx, None)
    (row,) = (
        ClaimsSource(ClaimSet([claim], 1, {}), [(claim, _called("1"), RELIABLE)])
        .collect(ctx)
        .rows
    )
    if same:
        assert grade.kind == "unassessed"
        assert row.statement["actionable"] is False
        assert str(row.statement["reason"]).count("1448615589") == 1
    else:
        assert grade.kind == "finding"
        assert row.statement["actionable"] is True
        assert row.statement["reason"] == (
            f"{APART_CLINPGX_REASON}1448615589 (level 3, {annotation_gene}:"
            f" {annotation_drug})"
        )


# Real records of ClinVar 2026-12-08 beside real annotations of ClinPGx 2026-12-05 (id, level,
# gene, drug): none at the allele, ones about other medicines, one under another gene's name,
# and one that takes the record over.
REAL_RECORDS = [
    (
        635267,
        "DPYD",
        "Dihydropyrimidine_dehydrogenase_deficiency|fluorouracil_response_-_Other",
        "GRCh38:chr1:97079071:C:A",
        [],
        ("finding", NO_CLINPGX_REASON),
    ),
    (
        828226,
        "UGT2B7",
        "Tramadol_response",
        "GRCh38:chr4:69098620:T:C",
        [
            ("1446903007", "3", "UGT2B7", "codeine"),
            ("1451124486", "3", "UGT2B7", "morphine"),
        ],
        (
            "finding",
            f"{APART_CLINPGX_REASON}1446903007 (level 3, UGT2B7: codeine)"
            + ", 1451124486 (level 3, UGT2B7: morphine)",
        ),
    ),
    (
        810732,
        "UGT1A",
        "irinotecan_response_-_Toxicity|Gilbert_syndrome",
        "GRCh38:chr2:233757136:G:A",
        [("982030836", "2A", "UGT1A1", "irinotecan")],
        (
            "finding",
            f"{APART_CLINPGX_REASON}982030836 (level 2A, UGT1A1: irinotecan)",
        ),
    ),
    (
        29671,
        "CYP2B6",
        "efavirenz_response_-_Toxicity|nevirapine_response_-_Metabolism/PK",
        "GRCh38:chr19:41006936:G:T",
        [
            ("981202294", "2A", "CYP2B6", "nevirapine"),
            ("1183491044", "3", "CYP2B6", "mitotane"),
        ],
        ("unassessed", f"{NO_CONCLUSION}981202294 (level 2A: nevirapine)"),
    ),
]


@pytest.mark.parametrize(
    ("variation_id", "gene", "condition", "vid", "annotations", "expected"),
    REAL_RECORDS,
)
def test_a_drug_response_record_says_what_clinpgx_holds_at_its_variant(
    tmp_path: Path,
    variation_id: int,
    gene: str,
    condition: str,
    vid: str,
    annotations: list[tuple[str, str, str, str]],
    expected: tuple[str, str],
) -> None:
    chrom, pos, ref, alt = vid.split(":")[1:]
    allele = (chrom, int(pos), ref, alt)
    made = [
        Ann(ann_id, "rs900001", of_gene, level, drugs=drug)
        for ann_id, level, of_gene, drug in annotations
    ]
    located = []
    if made:
        read = read_clinical_annotations(_download(tmp_path, made))
        located = [(a, allele) for a in (*read.annotations, *read.research)]
    claim = replace(_carried_record(condition, gene, vid), variation_id=variation_id)
    ctx = replace(_context(tmp_path), clinpgx=by_vid(located))
    grade = grade_claim(claim, _called("1"), ctx, None)
    assert (grade.kind, grade.reason) == expected
