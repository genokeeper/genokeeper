"""Statements held against the outside source they speak of. Every expected value here is
copied from that source (its URL beside it, read 2026-12-25), never from this code, so a
test cannot pass by repeating a belief the code already holds."""

import csv
import re
from importlib import resources

from genokeeper.config import load_grading
from genokeeper.genelists import DPYD_NOTE
from genokeeper.pgx.hla_typing import load_hla_alleles
from genokeeper.prs.scores import load_research_scores, load_scores
from genokeeper.sex import Dosage, karyotype
from genokeeper.sources.traits import load_traits
from genokeeper.store.db import Topic

SKILL = resources.files("genokeeper.resources") / "skills" / "genome-ask" / "SKILL.md"

# https://www.pgscatalog.org/rest/score/PGS002768 : trait_reported "Osteoporosis",
# trait_additional "PGS for bone mineral density (BMD), with high PRS indicating low BMD";
# https://www.pgscatalog.org/rest/performance/PPM014968 : OR 1.31 for osteoporosis. In the
# GRCh38 harmonised file, rs3736228 has effect_allele C, other_allele T, weight -0.01032524.
PGS002768_HIGH_MEANS = "lower bone"

# https://api.clinpgx.org/v1/data/clinicalAnnotation/<id>?view=max , each allele's phenotype
# text: the direction of the risk it gives the allele's carriers.
CLINPGX_DIRECTION = {
    ("1183681792", "*13:01"): "increased",
    ("1451704000", "*13:01"): "increased",
    ("1451704000", "*38:02"): "increased",
    ("1183693378", "*40:01"): "decreased",  # "a decreased, but not absent, risk"
    ("1184997207", "*59:01"): "increased",
    ("1183701210", "*33:03"): "increased",
    ("1184654139", "*03:02"): "increased",
    ("1449156175", "*04:01"): "increased",
    ("1444706709", "*01:02"): "increased",
    ("1451703980", "*06:02"): "increased",
    ("1451703980", "*07:27"): "increased",
    ("1451703980", "*08:01"): "increased",
}


def test_the_osteoporosis_score_reads_high_as_the_risk() -> None:
    (score,) = [s for s in load_scores() if s.pgs_id == "PGS002768"]
    assert "osteoporosis" in score.condition
    assert f"high percentile means {PGS002768_HIGH_MEANS}" in score.condition
    assert "low percentile" not in score.condition
    skill = SKILL.read_text(encoding="utf-8")
    assert "LOW percentile is the risk" not in skill
    assert re.search(r"PGS002768[^.]*HIGH percentile[^.]*lower bone", skill)


def test_a_score_whose_low_end_is_the_unfavourable_one_says_so_in_its_claim() -> None:
    # https://medlineplus.gov/hdlthegoodcholesterol.html : "With HDL cholesterol, higher
    # numbers are better"; https://medlineplus.gov/vitaminddeficiency.html : "Vitamin D
    # deficiency can lead to a loss of bone density". The PGS Catalog's scores for them
    # (PGS004156 "HDL cholesterol", PGS000882 "25-hydroxyvitamin D") count upwards, as do
    # hand grip strength (PGS002143), fat-free mass and the two physical-activity scores.
    # PGS003862 counts up in FEV1/FVC, which COPD lowers (GOLD: below 0.7 after a
    # bronchodilator): every weight in its file is negative, each on a lowering allele.
    low = {
        s.pgs_id
        for s in (*load_scores(), *load_research_scores())
        if s.low_unfavourable
    }
    assert {"PGS004156", "PGS000882", "PGS002143", "PGS003862"} <= low and len(low) == 7
    # The osteoporosis score is built high = risk, so it is not one of them.
    assert "PGS002768" not in low
    skill = re.sub(r"\s+", " ", SKILL.read_text(encoding="utf-8"))
    assert "`claim.unfavourable` is `low`" in skill
    assert "is the one where a LOW percentile" not in skill
    assert re.search(r"`claim.unfavourable` is `low` \([^)]*FEV1/FVC", skill)


def test_the_chronotype_score_says_which_way_it_counts() -> None:
    # https://www.pgscatalog.org/rest/score/PGS002209 : name
    # "portability-ldpred2_more_evening", trait "Morning/evening person (chronotype)".
    (score,) = [s for s in load_research_scores() if s.pgs_id == "PGS002209"]
    assert "a high percentile means more of an evening person" in score.condition


def test_every_drug_allele_is_one_its_annotation_gives_a_higher_risk() -> None:
    drugs = [a for a in load_hla_alleles() if a.topic is Topic.DRUGS]
    assert len(drugs) == 10
    for allele in drugs:
        ids = re.findall(r"\b\d{10}\b", allele.source)
        assert ids, allele
        for annotation in ids:
            direction = CLINPGX_DIRECTION[annotation, allele.allele]
            assert direction == "increased", (allele.gene, allele.allele, annotation)


def test_two_mc1r_variants_are_not_worded_as_likely_red_hair() -> None:
    # Morgan et al. 2018, https://europepmc.org/article/PMC/PMC6288091 : red hair is "only
    # 15% of people who carry two MC1R variants"; "most individuals with two MC1R variants
    # have blonde or light brown hair".
    two = {t.wordings[2] for t in load_traits() if t.gene == "MC1R"}
    assert len(two) == 1
    (wording,) = two
    assert "likely" not in wording.split(",")[0]
    assert "not certain" in wording


def test_cyp1a2_heterozygotes_read_close_to_the_low_genotype() -> None:
    # Sachse et al. 1999, https://pubmed.ncbi.nlm.nih.gov/10233211/ : in smokers the mean
    # ratio "was 1.37 in carriers of the A/A genotype, 0.88 in heterozygotes and 0.82 in
    # carriers of C/C".
    ratios = {"A/A": 1.37, "A/C": 0.88, "C/C": 0.82}
    assert ratios["A/C"] - ratios["C/C"] < (ratios["A/A"] - ratios["A/C"]) / 5
    (trait,) = [t for t in load_traits() if t.gene == "CYP1A2"]
    assert "intermediate" not in trait.wordings[1]
    assert "close to C/C" in trait.wordings[1]


def test_one_x_and_no_y_says_depth_cannot_tell_it_from_loss_of_y() -> None:
    t = load_grading().dosage
    # The Y ratio just above and just under the cut-off is the same biology to depth.
    above = karyotype(Dosage(0.5, t.y_absent_max + 0.005, 0.0, 2000), t)
    under = karyotype(Dosage(0.5, t.y_absent_max, 0.0, 2000), t)
    assert (above.label, under.label) == ("possible mosaic loss of Y", "45,X")
    # https://pubmed.ncbi.nlm.nih.gov/31748747/ : "we estimate that 20% of the male
    # population represented in the UK Biobank study (n = 205,011) has detectable LOY":
    # detectable at any level, so nothing is said of how common a near-complete loss is.
    assert (
        "cannot tell this from a man whose blood cells have nearly all" in under.reason
    )
    assert "detectable in 20% of UK Biobank men, PMID 31748747" in under.reason
    assert "common with age" not in under.reason
    assert "karyotype" in under.reason


def _resource_rows(name: str) -> list[dict[str, str]]:
    text = (resources.files("genokeeper.resources") / name).read_text(encoding="utf-8")
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    return list(csv.DictReader(lines, delimiter="\t"))


def test_msh2_starts_where_ncbi_gene_puts_it() -> None:
    # https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id=4436 :
    # NC_000002.12, chrstart 47402968 and chrstop 47709829 (0-based), so 1-based
    # 47402969 to 47709830.
    rows = _resource_rows("bs1_gene_spans.tsv")
    (msh2,) = [r for r in rows if "MSH2" in r.values()]
    assert {"47402969", "47709830"} <= set(msh2.values())


def test_the_dpyd_note_names_the_bodies_that_do_advise_a_test() -> None:
    # Amstutz et al. 2018 (CPIC), https://pmc.ncbi.nlm.nih.gov/articles/PMC5760397/ : the
    # guidelines "consider the situation of patients for which genotype data are already
    # available". https://pmc.ncbi.nlm.nih.gov/articles/PMC10947784/ : "CPIC does not
    # provide testing recommendations"; "DPWG considers DPYD genetic testing essential prior
    # to starting fluoropyrimidine treatment"; the EMA "recommends DPD testing prior to
    # systemic fluoropyrimidine treatment".
    assert "CPIC advises testing" not in DPYD_NOTE
    assert "EMA" in DPYD_NOTE and "DPWG" in DPYD_NOTE
    assert "CPIC's guideline is for a genotype already known" in DPYD_NOTE


def test_the_grading_key_is_the_released_one() -> None:
    """The run keys its typing steps by a sha256 over every grading value
    (`pipeline._grading_key`), so one changed value makes each person's next run repeat
    them: the sites for the runs of homozygosity alone took 73 to 102 minutes on public
    HG002. ATXN7's in-between range moved it last (2026-12-28; v0.3.1 to v0.5.0 had another). A value changed on purpose
    moves it; say in the changelog what the next run repeats. A wording has no place in
    that file (the ATXN3 sentence is `sources.repeats.SOURCES_DIFFER`)."""
    from genokeeper.pipeline import _grading_key

    released = "f6cc79732d5aa105d8e521fb9d01f4bc05ea6f42b55cad5d94996e98d6d347ce"
    assert _grading_key(load_grading()) == released
