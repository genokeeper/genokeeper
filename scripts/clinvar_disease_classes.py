"""Print `src/genokeeper/resources/clinvar_disease_classes.tsv` as ClinVar has it now
(CONTRIBUTING.md, "Releasing"):

    uv run python scripts/clinvar_disease_classes.py CLINVAR_VCF > /tmp/classes.tsv

The candidates are the VCF's records of the whole class `drug_response` that also name a
disease by a MONDO ID; the class per disease (an RCV record) is read from ClinVar's VCV
records over E-utilities, about 70 of them in batches. No request holds anything but public
ClinVar variation IDs.
"""

import re
import sys
import time
import xml.etree.ElementTree as ET
from datetime import date
from importlib.resources import files

import pysam

from genokeeper import net
from genokeeper.evidence.clinvar import clnsig_class, stars
from genokeeper.panel.build import DISEASE_CLASSES_FILE

URL = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=clinvar&rettype=vcv&is_variationid&id="
)


def candidates(vcf: str) -> dict[str, dict[str, tuple[str, str]]]:
    """Per candidate's variation ID, its diseases by MedGen ID: MONDO ID and name."""
    found: dict[str, dict[str, tuple[str, str]]] = {}
    for rec in pysam.VariantFile(vcf):
        if rec.info.get("CLNSIG") != ("drug_response",):
            continue
        ids = ",".join(rec.info.get("CLNDISDB") or ()).split("|")
        names = ",".join(rec.info.get("CLNDN") or ()).split("|")
        for part, name in zip(ids, names, strict=True):
            mondo = re.search(r"MONDO:(MONDO:\d+)", part)
            medgen = re.search(r"MedGen:(\w+)", part)
            # "Warfarin_response", never "Cone_dystrophy_with_supernormal_rod_response".
            drug = re.fullmatch(r"[^_]+_response|.+_response_-_.+", name)
            if mondo and medgen and not drug:
                found.setdefault(str(rec.id), {})[medgen[1]] = (mondo[1], name)
    return found


def tumour_only(record: ET.Element, medgen: str) -> bool:
    """Whether every submission on the disease is of a change found in a tumour: such a class
    says nothing of a person born with the variant."""
    said = {
        m.get("ClinicalAssertionID")
        for m in record.iter("TraitMapping")
        if any(g.get("CUI") == medgen for g in m.iter("MedGen"))
    }
    origins = {
        o.text
        for a in record.iter("ClinicalAssertion")
        if a.get("ID") in said
        for o in a.iter("Origin")
    }
    return origins == {"somatic"}


def rows(record: ET.Element, diseases: dict[str, tuple[str, str]]) -> list[str]:
    """The record's lines: of its pathogenic classes for one named disease at two stars or
    more the most stars, then the most submissions; without any, each class of fewer stars;
    none with a conflicting one. A class of tumours alone is left out (`tumour_only`)."""
    found: list[tuple[int, int, str]] = []
    for rcv in record.iter("RCVAccession"):
        said = rcv.find(".//GermlineClassification/Description")
        ids = [c.get("ID", "") for c in rcv.iter("ClassifiedCondition")]
        named = [diseases.get(medgen) for medgen in ids]
        if said is None or not any(named):
            continue
        clnsig = (said.text or "").replace("; ", "|").replace(" ", "_")
        status = rcv.findtext(".//GermlineClassification/ReviewStatus", "")
        status = status.replace(" ", "_")
        if clnsig_class(clnsig) == "conflicting":
            return []
        if clnsig_class(clnsig) != "pathogenic":
            continue
        if len(named) == 1 and named[0] and not tumour_only(record, ids[0]):
            gene = record.find(".//Gene")
            fields = [
                record.get("VariationID"),
                "" if gene is None else gene.get("Symbol"),
            ]
            fields += [rcv.get("Accession"), clnsig, status, *named[0]]
            fields += [f"{record.get('Accession')}.{record.get('Version')}"]
            line = "\t".join(str(f) for f in fields)
            key = (stars(status), int(said.get("SubmissionCount", "0")), line)
            found.append(key)
    if found and max(found)[0] > 1:
        found = [max(found)]
    return [line for *_, line in found]


def main() -> None:
    wanted = candidates(sys.argv[1])
    lines: list[str] = []
    ids = sorted(wanted, key=int)
    read = 0
    for start in range(0, len(ids), 10):
        with net.urlopen(URL + ",".join(ids[start : start + 10]), timeout=60) as reply:
            for record in ET.fromstring(reply.read()).iter("VariationArchive"):
                read += 1
                lines += rows(record, wanted[record.get("VariationID", "")])
        time.sleep(1)
    if read != len(ids):
        sys.exit(f"ClinVar gave {read} of {len(ids)} records")
    text = files("genokeeper").joinpath("resources", DISEASE_CLASSES_FILE).read_text()
    head = "".join(x for x in text.splitlines(True) if x[0] in "#v")
    release = re.search(r"##fileDate=(\S+)", str(pysam.VariantFile(sys.argv[1]).header))
    if release is None:
        sys.exit(f"{sys.argv[1]}: no ##fileDate")
    dates = f"VCF of {release[1]}, read {date.today()}"
    head, changed = re.subn(r"VCF of [\d-]+, read [\d-]+", dates, head)
    if changed != 1:
        sys.exit(f"{DISEASE_CLASSES_FILE}: no line with its dates")
    print(head, end="")
    print(
        "\n".join(
            sorted(lines, key=lambda x: (x.split("\t")[1], int(x.split("\t")[0])))
        )
    )


if __name__ == "__main__":
    main()
