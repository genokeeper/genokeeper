import subprocess
import sys
from collections import Counter
from importlib.resources import files

import pytest

from genokeeper.genelists import (
    DPYD_NOTE,
    SCREEN_COLUMNS,
    carrier_genes,
    load_gene_lists,
    load_screen_genes,
    parse_screen_genes,
    screen_overrides,
)


def test_acmg_sf_has_84_genes() -> None:
    sf = load_gene_lists()["acmg_sf"]
    assert len(sf.genes) == 84
    assert {"PLN", "ABCD1", "CYP27A1"} <= set(sf.genes)
    assert sf.version == "3.3"
    assert sf.source.startswith("https://")


def test_carrier_tier3_has_113_genes() -> None:
    tier3 = load_gene_lists()["carrier_tier3"]
    assert len(tier3.genes) == 113
    assert Counter(tier3.genes.values()) == {"AR": 97, "XL": 16}


def test_every_inheritance_is_known() -> None:
    for gene_list in load_gene_lists().values():
        assert set(gene_list.genes.values()) <= {"AD", "AR", "XL"}, gene_list.name


def test_screen_genes_loaded() -> None:
    """The structural screen's genes off both ACMG lists: DPYD and CHEK2 (slice 3d, R4 and
    R7) and those the file's rule adds, without the genes no exon of which is unique; DPYD's placement overrides the gene gate (A4). The module stays a leaf: it imports
    no source and no evidence module, which import it (C23)."""
    screen = load_screen_genes()
    lists = load_gene_lists()
    assert not set(screen) & (
        set(lists["acmg_sf"].genes) | set(lists["carrier_tier3"].genes)
    )
    assert {"NF1", "ATM", "SPAST", "PKD1", "PRKN", "NPHP1", "DMD"} <= set(screen) | set(
        lists["carrier_tier3"].genes
    )
    assert not {"STRC", "SDHA", "SBDS", "SHANK3"} & set(screen)
    # Dominant genes ClinGen's dosage file has no score 3 for.
    lost = {g.gene for g in screen.values() if g.placement == "dominant_loss"}
    assert {"PAX6", "EHMT1", "RUNX2", "EPCAM", "SERPING1"} <= lost
    # ClinGen's "semidominant": one lost copy is enough, or two are needed.
    assert {"OPA1", "SERPINC1", "PROS1", "COL4A3", "COL4A4"} <= lost
    assert screen["ABCC6"].inheritance == "AR"
    assert (screen["DPYD"].inheritance, screen["DPYD"].placement) == (
        "AR",
        "drug_response",
    )
    assert (screen["CHEK2"].inheritance, screen["CHEK2"].placement) == ("AD", "lof")
    assert all(g.reason for g in screen.values())
    # The disease of two lost copies, asked of the genes where one is enough.
    two = {g.gene for g in screen.values() if g.two_copies}
    assert two < lost and {"COL4A3", "IFT140", "IMPG1", "LZTR1", "SLC4A1"} <= two
    assert screen_overrides() == {"DPYD": ("drug_response", DPYD_NOTE)}
    code = (
        "import sys, genokeeper.genelists;"
        "print([m for m in sys.modules"
        " if m.startswith(('genokeeper.sources', 'genokeeper.evidence'))])"
    )
    out = subprocess.run(
        [sys.executable, "-c", code], capture_output=True, text=True, check=True
    )
    assert out.stdout.strip() == "[]"


def test_each_counted_screen_gene_names_its_clinvar_records() -> None:
    """BR-256: a recessive gene, or a dominant one ClinGen gives no dosage score 3, is
    screened for two or more deletions on its exons, each a ClinVar record that
    `screen_genes_evidence.tsv` names with the count it rests on: the VCF, else the web
    search, else one of each. A gene there with fewer is not screened, nor is a dominant one
    without a source that one lost copy is enough; RUNX2 and CCM2 are taken by name."""
    folder = files("genokeeper").joinpath("resources", "genelists")
    lines = folder.joinpath("screen_genes_evidence.tsv").read_text().splitlines()
    head, *rows = [line.split("\t") for line in lines if not line.startswith("#")]
    assert head == ["gene", "rests_on", "vcf", "web", "lost_copy"]
    counts: dict[str, int] = {}
    lost_copy: dict[str, set[str]] = {}
    for gene, rests_on, vcf, web, verdict in rows:
        in_vcf, in_web = set(vcf.split()) - {"-"}, set(web.split()) - {"-"}
        counts[gene] = len(in_vcf | in_web)
        lost_copy.setdefault(verdict.partition(";")[0], set()).add(gene)
        assert rests_on == (
            "vcf" if len(in_vcf) > 1
            else "web" if len(in_web) > 1
            else "both" if counts[gene] > 1
            else "too few"
        ), gene  # fmt: skip
    by_name = {"RUNX2", "CCM2"}
    screen = {
        g.gene: g for g in load_screen_genes().values() if "score 3" not in g.reason
    }
    counted = {g for g, n in counts.items() if n > 1} | by_name
    assert set(screen) - counted == {"DPYD", "CHEK2", "NPHP1"}
    not_screened = counted - set(screen)
    assert not_screened <= lost_copy["altered protein"] | lost_copy["unclear"]
    placed: dict[str, set[str]] = {}
    for gene in counted & set(screen):
        placed.setdefault(screen[gene].placement, set()).add(gene)
    assert placed["dominant_loss"] == lost_copy["one lost copy"]
    assert placed["recessive_only"] == lost_copy["two lost copies"] | (
        lost_copy["unclear"] - not_screened
    )
    for gene in placed["lof"]:
        assert int(screen[gene].reason.split()[1]) == counts[gene], gene
    # Their second record lies in an intron, where the exon screen cannot find it.
    assert not {"GNE", "PTS"} & set(screen)


def test_screen_genes_refuse_an_unknown_placement() -> None:
    head = "# source: x\n# version: 1\n" + "\t".join(SCREEN_COLUMNS) + "\n"
    with pytest.raises(ValueError, match="unknown placement"):
        parse_screen_genes(head + "DPYD\tAR\tdrugs\twhy\t-\t-\n")
    with pytest.raises(ValueError, match="unknown inheritance"):
        parse_screen_genes(head + "DPYD\tAD/AR\tlof\twhy\t-\t-\n")
    with pytest.raises(ValueError, match="has no reason"):
        parse_screen_genes(head + "DPYD\tAR\tlof\t\t-\t-\n")


def test_tier4_list_loaded() -> None:
    """ClinGen's AR and XL curations at Definitive or Strong with no AD or SD curation at
    Moderate or above (2026-12-29 export): 1,332 genes; `carrier_genes` is Tier 3 and
    Tier 4 together, Tier 3's inheritance winning."""
    lists = load_gene_lists()
    tier4 = lists["carrier_tier4"]
    assert len(tier4.genes) == 1332
    assert Counter(tier4.genes.values()) == {"AR": 1182, "XL": 150}
    assert not {"ATM", "PKD1", "RYR1", "F5", "WNK1"} & set(tier4.genes)
    assert tier4.version == "2026-12-29"
    assert tier4.source.startswith("https://search.clinicalgenome.org/")
    carrier = carrier_genes(lists)
    tier3 = lists["carrier_tier3"].genes
    assert all(carrier[g] == mode for g, mode in tier3.items())
    assert set(tier4.genes) <= set(carrier)
    assert set(carrier) == set(tier3) | set(tier4.genes)
    assert carrier["ABCA4"] == "AR" and "ABCA4" not in tier3
