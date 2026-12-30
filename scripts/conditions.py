"""Print `src/genokeeper/resources/checks/conditions.tsv` as ClinGen and GenCC have it now
(CONTRIBUTING.md, "Releasing"):

    uv run python scripts/conditions.py CLINGEN_CSV GENCC_TSV > /tmp/conditions.tsv

The rule. Genes: ACMG SF, ACMG carrier Tier 3 and the repeat loci; those ClinGen's Hereditary
Cancer and Monogenic Diabetes panels rate Definitive or Strong; the familiar tests' (`checks.tsv`);
and `genes.tsv` beside it, each line with its reason. Conditions: every one ClinGen rates
Definitive or Strong for such a gene, with all the genes it rates so; for a gene with none, those
two or more GenCC submitters rate so and none disputes (a gene that joins ClinGen's condition so
makes its source "ClinGen, GenCC"). A label over more than `WIDE` genes names
a field of medicine, not a condition, and counts as none, and so does one of `FIELDS`; hearing
loss stays, as people ask for it.

The Russian name and the area are written by hand in the packaged file, and carried over by
MONDO ID; a new condition prints `?` for both, which the tests refuse.
"""

import csv
import re
import sys
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

from genokeeper.config import load_grading
from genokeeper.evidence.clingen import gene_validity_date
from genokeeper.evidence.gencc import gencc_date
from genokeeper.genelists import LISTED, load_gene_lists

ROOT = Path(__file__).parents[1]
CONDITIONS = ROOT / "src/genokeeper/resources/checks/conditions.tsv"
CHECKS = ROOT / "src/genokeeper/resources/checks/checks.tsv"
GENES = ROOT / "src/genokeeper/resources/checks/genes.tsv"
COLUMNS = ("area", "genes", "mondo", "name", "name_ru", "source")
CHECK_COLUMNS = ("name", "name_ru", "genes", "blind", "blind_ru", "better", "better_ru")
GENE_COLUMNS = ("genes", "mondo", "name", "reason")
AREAS = {"blood", "bones_skin", "cancer", "development", "eyes", "hearing", "heart"}
AREAS |= {"hormones", "immunity", "kidneys", "liver", "lungs", "metabolism", "muscles"}
AREAS |= {"nerves"}
PANELS = ("Hereditary Cancer ", "Monogenic Diabetes ")
WIDE = 25
HEARING_LOSS = "MONDO:0019497"  # nonsyndromic genetic hearing loss
# Names of a field that the sources rate one listed gene for: "checked" would speak of that
# gene alone. "Hearing loss disorder" (GJB2) and "congenital myopathy" (CACNA1S).
FIELDS = frozenset({"MONDO:0005365", "MONDO:0019952"})
RATED = frozenset({"Definitive", "Strong"})
AGAINST = frozenset({"Disputed Evidence", "Refuted Evidence"})

type Row = Mapping[str, str]


@dataclass
class Condition:
    name: str
    source: str
    genes: set[str] = field(default_factory=set[str])


def table(path: Path, columns: tuple[str, ...]) -> list[dict[str, str]]:
    """The rows of a tab-separated file whose `#` lines are notes; another header is refused."""
    text = [x for x in path.read_text("utf-8").splitlines() if x[:1] not in ("", "#")]
    if tuple(text[0].split("\t")) != columns:
        raise ValueError(f"{path}: expected the columns {columns}")
    return [dict(zip(columns, x.split("\t"), strict=True)) for x in text[1:]]


def familiar_genes() -> set[str]:
    return {g for x in table(CHECKS, CHECK_COLUMNS) for g in x["genes"].split()}


def panel_genes(clingen: Iterable[Row]) -> set[str]:
    return {
        r["GENE SYMBOL"]
        for r in clingen
        if r["CLASSIFICATION"] in RATED and r["GCEP"].startswith(PANELS)
    }


def conditions(
    clingen: Sequence[Row], gencc: Sequence[Row], genes: set[str]
) -> dict[str, Condition]:
    """The conditions of `genes` by MONDO ID (the module's rule)."""
    rated: dict[str, Condition] = {}
    for r in clingen:
        if r["CLASSIFICATION"] in RATED:
            # MONDO retires a term and ClinGen keeps its label: "obsolete Birt-Hogg-Dube".
            name = r["DISEASE LABEL"].removeprefix("obsolete ")
            own = rated.setdefault(r["DISEASE ID (MONDO)"], Condition(name, "ClinGen"))
            own.genes.add(r["GENE SYMBOL"])
    wide = {m for m, x in rated.items() if len(x.genes) > WIDE} - {HEARING_LOSS}
    wide |= FIELDS
    found = {m: x for m, x in rated.items() if m not in wide and x.genes & genes}
    without = genes - {g for x in found.values() for g in x.genes}
    names: dict[str, str] = {}
    submitters: dict[tuple[str, str], set[str]] = {}
    disputed: set[tuple[str, str]] = set()
    for r in gencc:
        gene, mondo, said = (
            r["gene_symbol"],
            r["disease_curie"],
            r["classification_title"],
        )
        if gene not in without or mondo in wide:
            continue
        names[mondo] = r["disease_title"]
        if said in RATED:
            submitters.setdefault((gene, mondo), set()).add(r["submitter_title"])
        elif said in AGAINST:
            disputed.add((gene, mondo))
    for (gene, mondo), who in submitters.items():
        if len(who) > 1 and (gene, mondo) not in disputed:
            own = found.setdefault(mondo, Condition(names[mondo], "GenCC"))
            own.genes.add(gene)
            if own.source == "ClinGen":  # which does not rate this gene for it
                own.source = "ClinGen, GenCC"
    return found


def lines(
    found: Mapping[str, Condition], written: Mapping[str, tuple[str, str]]
) -> list[str]:
    """The file's rows, by area, genes and name, with the hand-written `(name_ru, area)`."""
    rows: list[tuple[str, ...]] = []
    for mondo, x in found.items():
        name_ru, area = written.get(mondo, ("?", "?"))
        rows.append((area, " ".join(sorted(x.genes)), mondo, x.name, name_ru, x.source))
    return [
        "\t".join(r) for r in sorted(rows, key=lambda r: (r[0], r[1], r[3].lower()))
    ]


def main() -> None:
    clingen_file, gencc_file = Path(sys.argv[1]), Path(sys.argv[2])
    with clingen_file.open(newline="", encoding="utf-8") as f:
        read = csv.reader(f)
        head = next(r for r in read if "GENE SYMBOL" in r)
        clingen = [
            dict(zip(head, r, strict=True)) for r in read if r and r[0][:1] != "+"
        ]
    with gencc_file.open(newline="", encoding="utf-8") as f:
        gencc = list(csv.DictReader(f, delimiter="\t"))
    lists, added = load_gene_lists(), table(GENES, GENE_COLUMNS)
    genes = {g for name in LISTED for g in lists[name].genes}
    genes |= set(load_grading().repeats.loci) | panel_genes(clingen) | familiar_genes()
    genes |= {g for x in added if not x["mondo"] for g in x["genes"].split()}
    found = conditions(clingen, gencc, genes)
    for x in added:
        if x["mondo"]:
            found[x["mondo"]] = Condition(x["name"], "named", set(x["genes"].split()))
    held = {g for x in found.values() for g in x.genes}
    missing = genes - held
    if missing:
        sys.exit(
            f"no condition for {', '.join(sorted(missing))}: name one in {GENES.name}"
        )
    dates = (
        f"ClinGen {gene_validity_date(clingen_file)}, GenCC {gencc_date(gencc_file)}"
    )
    text = CONDITIONS.read_text("utf-8")
    top, changed = re.subn(r"ClinGen \d{8}, GenCC \d{8}", dates, text, count=1)
    if changed != 1:
        sys.exit(f"{CONDITIONS.name}: no line with its dates")
    print("\n".join(x for x in top.splitlines() if x.startswith("#")))
    print("\t".join(COLUMNS))
    written = {
        r["mondo"]: (r["name_ru"], r["area"]) for r in table(CONDITIONS, COLUMNS)
    }
    print("\n".join(lines(found, written)))


if __name__ == "__main__":
    main()
