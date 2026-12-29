"""PharmGKB's clinical annotations, from the ClinPGx download (track design, slice 1b,
"PharmGKB clinical annotations").

The download (`DOWNLOADS`, fetched whole by the bootstrap's step_pharmgkb into
`<lab>/pharmgkb/<its CREATED date>/`) holds one row per annotation (its variant, gene,
level of evidence, category, drugs and phenotypes) and one row per genotype of it. ClinPGx
serves it in two layouts of the same columns, read alike: the live `summaryAnnotations.zip`
(`summary_annotations.tsv`, `summary_ann_alleles.tsv`, keyed by `Summary Annotation ID`)
and the frozen `clinicalAnnotations.zip`, which an older bootstrap fetched
(`clinical_annotations.tsv`, `clinical_ann_alleles.tsv`, keyed by `Clinical Annotation
ID`); an id has the same grades in both. An annotation is kept
(`read_clinical_annotations`):

- at levels 1B, 2A and 2B only: 1A restates a guideline, which PharmCAT reports, and 3 and 4
  fall below the bar. 1B is strong validity, 2A and 2B moderate (`validity`), in ClinPGx's
  own words (clinpgx.org/page/clinAnnLevels, read 2026-11-13: 1B "a high level of
  evidence", 2A and 2B "a moderate level of evidence"; owner's ruling A3s). Level 3 (one
  study or an unconfirmed association) is kept apart (`ClinicalAnnotations.research`), read
  and filtered alike, for the research layer (slice 3f), which grades it limited; the
  `level_3` count still says where those rows went from the 1B–2B statements' tally;
- in a gene PharmCAT calls (`pharmcat.PHARMCAT_GENES`), a 1B-2B one only when PharmCAT's
  report for the run names none of its drugs under the annotation's own gene (`left_by_drug`,
  BR-232): that drug and gene have PharmCAT's verdict, and a second one is not shown beside
  it. A drug it names under another gene (tacrolimus under CYP3A5, not CYP3A4; acenocoumarol
  under VKORC1, not CYP2C9) is that gene's result: the annotation is shown, and its reason
  says which result stands beside it (`beside`). A level-3 one only when the report gives its
  gene no drug at all (`left_by_pharmcat`: F2, F5 and IFNL3 on 3.5.1).

Every other row is counted by why (`PHARMGKB_DROP_REASONS`); `pharmcat_gene` once the
report is read.

The download names no position, so an annotation is located (`locate`) at its rsID's allele
in the run's ClinVar GRCh38 release (`clinvar_alleles`), normalised as every claim's allele
is (`panel.build.normalise_records`) (builder's call). Single-base variants only: the
annotation's genotypes (`AG`) must hold both the allele's REF and ALT, which, PharmGKB
writing them on GRCh38's plus strand, also refuses an allele read on the other strand; and
exactly one of the rsID's alleles must match. An annotation of haplotypes (`CYP2A6*1,
CYP2A6*2`, an HLA allele) is not located: in a gene PharmCAT calls it is matched to PharmCAT's
diplotype instead (`evidence.star_alleles`, BR-231); in any other it is counted.

An annotation holds one text per genotype (`Annotation Text`), and which genotype it calls
the worse one is its own: often the reference homozygote (ITPA rs1127354: "CC ... increased
risk of anemia"). `directions` reads it by a rule that would rather not read. The first
sentence must say that this genotype "may have" (or "be at") one increased or decreased
risk, likelihood or response as compared to named genotypes, and nothing else: a second
outcome, a direction that no genotype follows, another comparing, conditional or negative
word, a bracket that disagrees, a likelihood outside Toxicity alone, or three texts that
contradict each other leave the annotation unread. So does a sentence that speaks of some
people alone (`_GROUP`: a sex, an age, an ancestry, carriers of another variant) or of a
donor's genotype; a disease does not, being the claim's condition. More risk is less
favourable. More response is more favourable only where the drug treats: the category is
Efficacy alone, a condition is named, and no drug is one that people take for its own effect
or that tests them (`NOT_A_TREATMENT`). Exposure, survival or platelet aggregation is not
judged. The words `LESS` and `MORE` are this rule's, not ClinPGx's, and `LESS` is worse than
at least one other genotype, so two of the three can be.
An annotation of a tumour's variant ("somatic") says nothing of an inherited genotype and is
left out (`somatic`).

No dosing text is kept: a genotype's text that speaks of a dose (`pharmcat.DOSING`), or of
how much of a drug a person requires (`_AMOUNT`), is neither kept nor read, and a category, drug or phenotype that does (the `Dosage` category
among them) is left out. The level override's note is not read.
"""

import csv
import io
import re
import zipfile
from collections.abc import Collection, Iterable, Mapping, Sequence
from compression import zstd
from dataclasses import dataclass, field
from pathlib import Path

import pysam

from genokeeper.genotype.gvcf import Allele
from genokeeper.panel.build import is_primary, normalise_records
from genokeeper.pgx.pharmcat import DOSING, PHARMCAT_GENES
from genokeeper.store.db import Validity
from genokeeper.variants.key import make_vid, ucsc_contig

# The live download first, then the frozen one an older bootstrap fetched.
DOWNLOADS = ("summaryAnnotations.zip", "clinicalAnnotations.zip")
# The member naming the day ClinPGx built the download: `CREATED_2025-07-05.txt`.
_CREATED = re.compile(r"CREATED_(\d{4})-(\d{2})-(\d{2})\.txt")
# The columns read; no other is.
_VARIANT, _GENE, _LEVEL = "Variant/Haplotypes", "Gene", "Level of Evidence"
_CATEGORY, _DRUGS, _PHENOTYPES = "Phenotype Category", "Drug(s)", "Phenotype(s)"
_GENOTYPE, _TEXT = "Genotype/Allele", "Annotation Text"


@dataclass(frozen=True)
class _Layout:
    """One download layout: its two tables and the column keying them."""

    annotations: str
    alleles: str
    id: str


# The two layouts, the live one first; the members present choose.
_LAYOUTS = (
    _Layout(
        "summary_annotations.tsv", "summary_ann_alleles.tsv", "Summary Annotation ID"
    ),
    _Layout(
        "clinical_annotations.tsv", "clinical_ann_alleles.tsv", "Clinical Annotation ID"
    ),
)
LEVELS = {"1B": Validity.STRONG, "2A": Validity.MODERATE, "2B": Validity.MODERATE}
# ClinPGx's own words for what a level says (clinpgx.org/page/clinAnnLevels, read 2026-11-13).
LEVEL_WORDS = {
    "1B": "a high level of evidence",
    "2A": "a moderate level of evidence",
    "2B": "a moderate level of evidence",
}
# The level the research layer reads (slice 3f); limited, as every research association is.
RESEARCH_LEVEL = "3"
# ClinPGx's name for the statins as a class, and those PharmCAT 3.5.1 names one by one.
_STATIN_CLASS = "hmg-coa reductase inhibitors"
_STATINS = frozenset({
    "atorvastatin", "fluvastatin", "lovastatin", "pitavastatin", "pravastatin",
    "rosuvastatin", "simvastatin",
})  # fmt: skip
# How many annotations of an allele `by_vid` names; the file has up to 89 at one.
NAMED = 5
# Where every annotation that is no statement went.
PHARMGKB_DROP_REASONS = (
    "level_1a",
    "level_3",
    "level_4",
    "other_level",
    "pharmcat_gene",
    "not_an_rsid",
    "rsid_not_in_clinvar",
    "not_a_snv",
    "alleles_differ",
    "multiallelic",
    "somatic",
)
_LEVEL_DROPS = {"1A": "level_1a", "3": "level_3", "4": "level_4"}
_RSID = re.compile(r"rs\d+")
_SNV_GENOTYPE = re.compile(r"[ACGT]{2}")
_BASES = re.compile(r"[ACGT]+")

LESS, MORE = "less favourable", "more favourable"
_UP = frozenset({"increased", "higher", "greater", "better", "improved"})
_CHANGE = "|".join(sorted(_UP | {"decreased", "lower", "reduced", "poorer", "worse"}))
_ABSENT = ", but not absent,"
_FIRST = re.compile(r"(?<=[a-zA-Z)])\. (?=[A-Z])")
_SAYS = re.compile(
    r"[A-Z][^.()]*?\b(?:with|and) (?:the )?(?:rs\d+ )?(?P<genotype>[ACGT]{2}) genotype"
    rf"(?P<before>.*?) may (?:have|be at|experience)(?: an?)? (?P<change>{_CHANGE})"
    rf"(?:{_ABSENT})? (?P<outcome>risk|likelihood|response)\b(?! and\b)(?P<rest>.*)"
)
_NEXT = re.compile(
    rf"\b(?P<change>{_CHANGE})\b(?:{_ABSENT})?(?: (?P<outcome>\w+))?|\b(?P<genotype>[ACGT]{{2}})\b"
)
# A word that compares, conditions or denies, and is none of the rule's own.
_OTHER = re.compile(
    r"\b(?:more|less|fewer|smaller|larger|longer|shorter|faster|slower|earlier|later"
    r"|increas(?:e|es|ing)|decreas(?:e|es|ing)|reduc(?:e|es|ing|tions?)|if|unless|only"
    r"|except|although|however|contradict\w*|not|no|without|similar|same|somatic)\b",
    re.IGNORECASE,
)
# A word, outside brackets, that limits the sentence to some people, or to a donor's genotype.
_GROUP = re.compile(
    r"\b(?:males?|females?|men|women|boys?|girls?|child|children|p(?:a)?ediatric|infants?"
    r"|newborns?|neonates?|adolescents?|adults?|elderly|older|younger|\w*pregnan\w*"
    r"|\w*menopausal|healthy|caucasians?|whites?|blacks?|africans?|asians?|europeans?"
    r"|americans?|hispanics?|chinese|japanese|koreans?|ethnic\w*|carry|carriers?|alleles?"
    r"|haplotypes?|donors?|recipients?)\b",
    re.IGNORECASE,
)
# An amount of a drug that a person requires: "lower morphine requirements".
_AMOUNT = re.compile(
    r"\brequirements\b|\brequires? an? (?:fewer|greater) number of\b", re.IGNORECASE
)
# Drugs whose response is not a treatment's, by the names ClinPGx gives them. First the
# substances whose use ICD-10 classes as a disorder of its own (WHO, F10-F19: alcohol, opioids,
# cannabinoids, sedatives and hypnotics, cocaine, other stimulants with caffeine,
# hallucinogens, tobacco), a medicine among them too, since the file does not say which use a
# text means; then the agents of ATC group V04, diagnostic, that provoke what they test for.
NOT_A_TREATMENT = frozenset({
    "ethanol", "alfentanil", "buprenorphine", "butorphanol", "codeine", "dihydrocodeine",
    "fentanyl", "heroin", "hydrocodone", "hydromorphone", "levomethadone", "meperidine",
    "methadone", "morphine", "nalbuphine", "opioid anesthetics", "opioids",
    "opium alkaloids and derivatives", "oxycodone", "oxymorphone", "ethylmorphine",
    "o-desmethyltramadol", "pentazocine", "remifentanil", "sufentanil", "tapentadol", "tramadol",
    "cannabidiol", "cannabinoids", "cannabis", "dronabinol", "nabilone", "tetrahydrocannabinol",
    "alprazolam", "barbiturates", "benzodiazepine derivatives", "clobazam", "clonazepam",
    "diazepam", "flunitrazepam", "lorazepam", "midazolam", "oxazepam", "phenazepam",
    "phenobarbital", "methylphenobarbital", "temazepam", "triazolam", "zolpidem", "zopiclone",
    "cocaine", "amphetamine", "caffeine", "dexmethylphenidate", "dextroamphetamine",
    "lisdexamfetamine", "mdma", "3,4-methylenedioxymethamphetamine", "methamphetamine",
    "methylphenidate", "modafinil", "ketamine", "esketamine", "lysergide", "psilocybin",
    "nicotine", "tobacco", "histamine", "methacholine",
})  # fmt: skip


@dataclass(frozen=True)
class Annotation:
    """One clinical annotation: its id, variant (an rsID, or haplotypes), first gene, its
    genes PharmCAT calls, level of evidence, its categories, drugs and phenotypes (none
    speaking of a dose), the labels of its genotypes (`AG`), the text of each that speaks of
    no dose, and which are `LESS` or `MORE` favourable (`directions`; empty: not read), both
    by the label's sorted letters; and whether it is about a tumour's variant."""

    annotation_id: str
    variant: str
    gene: str
    pharmcat_genes: frozenset[str]
    level: str
    categories: tuple[str, ...]
    drugs: tuple[str, ...]
    phenotypes: tuple[str, ...]
    genotypes: tuple[str, ...]
    texts: Mapping[str, str] = field(default_factory=dict)
    directions: Mapping[str, str] = field(default_factory=dict)
    somatic: bool = False


@dataclass(frozen=True)
class ClinicalAnnotations:
    """The annotations kept, how many rows the download holds, where the others went, the
    date ClinPGx built it (YYYYMMDD), the statements' source version, and the level-3
    annotations kept for the research layer (also counted `level_3` in `dropped`)."""

    annotations: list[Annotation]
    input_rows: int
    dropped: dict[str, int]
    created: str
    research: list[Annotation]


def _listed(text: str) -> tuple[str, ...]:
    """A `;`-joined field's items, each that speaks of a dose left out."""
    items = (part.strip() for part in text.split(";"))
    return tuple(item for item in items if item and not DOSING.search(item))


def _label(genotype: str) -> str:
    return "".join(sorted(genotype))


def _compared(
    genotype: str, text: str, categories: Sequence[str], *, treats: bool
) -> tuple[str, dict[str, bool]] | None:
    """The outcome the `text` of `genotype` compares and, for each genotype it names,
    whether this one is the worse; None where the rule (the module docstring) does not read
    it. `treats`: the drugs treat the condition named, so that a response is good."""
    sentence = _FIRST.split(text)[0].rstrip(".")
    said = _SAYS.fullmatch(sentence)
    if (
        said is None
        or _label(said["genotype"]) != genotype
        or _OTHER.search(sentence.replace(_ABSENT, ","))
        or _GROUP.search(re.sub(r"\([^)]*\)", "", sentence))
        or re.search(rf"\b(?:{_CHANGE})\b", said["before"])
    ):
        return None
    outcome, change = said["outcome"], said["change"]
    only = {"response": "Efficacy", "likelihood": "Toxicity"}.get(outcome)
    if only is not None and list(categories) != [only]:
        return None
    if outcome == "response" and not treats:
        return None
    brackets = " ".join(re.findall(r"\([^)]*\)", said["rest"]))
    for word in re.findall(rf"\b(?:{_CHANGE})\b", brackets):
        if (word in _UP) != (change in _UP):
            return None
    worse: dict[str, bool] = {}
    open_ended = True  # a direction no genotype has followed yet
    for found in _NEXT.finditer(re.sub(r"\([^)]*\)", "", said["rest"])):
        if found["genotype"] is None:
            change = found["change"]
            if open_ended or found["outcome"] != outcome:
                return None
            open_ended = True
        elif (other := _label(found["genotype"])) in worse:
            return None
        else:
            worse[other] = (change in _UP) != (outcome == "response")
            open_ended = False
    return None if open_ended else (outcome, worse)


def directions(
    texts: Mapping[str, str],
    categories: Sequence[str],
    drugs: Sequence[str],
    phenotypes: Sequence[str],
) -> dict[str, str]:
    """`LESS` or `MORE` for each genotype of `texts` (its sorted label -> its text), from
    its own text: less favourable when it is said to be worse than any other. Empty unless
    three texts are read, compare one outcome among themselves and agree with each other."""
    treats = bool(phenotypes) and NOT_A_TREATMENT.isdisjoint(d.lower() for d in drugs)
    read = [
        (g, _compared(g, text, categories, treats=treats)) for g, text in texts.items()
    ]
    said = {g: r[1] for g, r in read if r is not None}
    if len(read) != 3 or len(said) != 3 or len({r[0] for _, r in read if r}) != 1:
        return {}
    for a, named in said.items():
        for b, worse in named.items():
            if b == a or b not in said or said[b].get(a, not worse) == worse:
                return {}
    found = {g: LESS if any(named.values()) else MORE for g, named in said.items()}
    return found if len(set(found.values())) == 2 else {}


def genotype_label(ref: str, alt: str, gt: str | None, dosage: str) -> str | None:
    """The source's label of a single-base genotype (`AG`) from the call at `ref`>`alt`; None
    where the call is not two copies of those two alleles (one X in a man, another allele)."""
    copies = re.split(r"[/|]", gt or "")
    if dosage not in {"0", "1", "2"} or len(copies) != 2:
        return None
    if copies.count("0") + int(dosage) != 2:
        return None
    return _label(alt * int(dosage) + ref * copies.count("0"))


def panel_frequencies(pvar: Path, alleles: Collection[Allele]) -> dict[Allele, float]:
    """The ALT's frequency (INFO `AF`) at each autosomal allele of `alleles` the HGDP+1kGP
    panel's variant file `pvar` holds: a worldwide mixture of 3,380 people (its `AN` is up to
    6,760 alleles, two a person)."""
    wanted = {
        (c.removeprefix("chr"), str(p), r, a): (c, p, r, a) for c, p, r, a in alleles
    }
    places = {key[:2] for key in wanted if key[0].isdigit()}
    found: dict[Allele, float] = {}
    with zstd.open(pvar, "rt", encoding="utf-8") as lines:
        for line in lines:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 5)
            if (fields[0], fields[1]) not in places:
                continue
            allele = wanted.get((fields[0], fields[1], fields[3], fields[4].rstrip()))
            af = re.search(r"\bAF=([\d.eE+-]+)", fields[-1])
            if allele is not None and af is not None:
                found[allele] = float(af[1])
    return found


def _rows(
    z: zipfile.ZipFile, name: str, columns: Iterable[str]
) -> list[dict[str, str]]:
    text = z.read(name).decode("utf-8")
    reader = csv.DictReader(io.StringIO(text), delimiter="\t", quoting=csv.QUOTE_NONE)
    missing = [c for c in columns if c not in (reader.fieldnames or [])]
    if missing:
        raise ValueError(f"{name} has no column {', '.join(missing)}")
    return list(reader)


def read_clinical_annotations(path: Path) -> ClinicalAnnotations:
    """The download at `path`, in either layout, read as the module docstring says. A file
    that is not the download (not a zip, or without the two tables of one layout and a
    CREATED member) is refused (`ValueError`)."""
    try:
        with zipfile.ZipFile(path) as z:
            names = set(z.namelist())
            created = [m for n in names if (m := _CREATED.fullmatch(n))]
            layout = next(
                (x for x in _LAYOUTS if {x.annotations, x.alleles} <= names), None
            )
            if len(created) != 1 or layout is None:
                tables = " or ".join(f"{x.annotations} + {x.alleles}" for x in _LAYOUTS)
                raise ValueError(f"no tables ({tables}) or CREATED date")
            id_column = layout.id
            rows = _rows(
                z,
                layout.annotations,
                (id_column, _VARIANT, _GENE, _LEVEL, _CATEGORY, _DRUGS, _PHENOTYPES),
            )
            genotypes: dict[str, list[tuple[str, str]]] = {}
            for row in _rows(z, layout.alleles, (id_column, _GENOTYPE, _TEXT)):
                genotypes.setdefault(row[id_column], []).append(
                    (row[_GENOTYPE].strip(), row[_TEXT].strip())
                )
    except (zipfile.BadZipFile, KeyError, UnicodeDecodeError, ValueError) as e:
        raise ValueError(
            f"{path}: not the ClinPGx clinical annotations download ({e})"
        ) from e
    dropped: dict[str, int] = dict.fromkeys(PHARMGKB_DROP_REASONS, 0)
    kept: list[Annotation] = []
    research: list[Annotation] = []
    for row in rows:
        level = row[_LEVEL].strip()
        genes = [g.strip() for g in row[_GENE].split(";") if g.strip()]
        if level not in LEVELS:
            dropped[_LEVEL_DROPS.get(level, "other_level")] += 1
        if level in LEVELS or level == RESEARCH_LEVEL:
            said = genotypes.get(row[id_column], [])
            texts = {
                (g if g.startswith("*") else _label(g)): t  # sorted, *10 would read *01
                for g, t in said
                if not DOSING.search(t) and not _AMOUNT.search(t)
            }
            categories = _listed(row[_CATEGORY])
            drugs, phenotypes = _listed(row[_DRUGS]), _listed(row[_PHENOTYPES])
            (kept if level in LEVELS else research).append(
                Annotation(
                    annotation_id=row[id_column].strip(),
                    variant=row[_VARIANT].strip(),
                    gene=genes[0] if genes else "",
                    pharmcat_genes=PHARMCAT_GENES.intersection(genes),
                    level=level,
                    categories=categories,
                    drugs=drugs,
                    phenotypes=phenotypes,
                    genotypes=tuple(g for g, _ in said),
                    texts=texts,
                    directions=directions(texts, categories, drugs, phenotypes),
                    somatic=any("somatic" in t.lower() for _, t in said),
                )
            )
    year, month, day = created[0].groups()
    return ClinicalAnnotations(
        kept, len(rows), dropped, f"{year}{month}{day}", research
    )


# What PharmCAT's report gives: a drug, under a gene, from a source (`CPIC`, `DPWG`, ...).
Reported = tuple[str, str, str]  # (gene, drug, source)


def _named_by_gene(reported: Collection[Reported]) -> dict[str, set[str]]:
    """Each gene's drugs in PharmCAT's report (lowercase), the statin class among them where
    the gene has a statin."""
    named: dict[str, set[str]] = {}
    for gene, drug, _ in reported:
        named.setdefault(gene, set()).add(drug.lower())
    return {gene: _with_class(drugs) for gene, drugs in named.items()}


def _with_class(drugs: set[str]) -> set[str]:
    """`drugs`, the statin class added where one of them is a statin."""
    return drugs | {_STATIN_CLASS} if drugs & _STATINS else drugs


def _names_one(annotation: Annotation, named: set[str]) -> bool:
    """Whether one of the annotation's drugs is among `named`: the comparison that makes two
    results about the same medicine, for PharmCAT's report (`left_by_drug`) and for ClinVar's
    record (`on_the_medicine`)."""
    return bool(named.intersection(d.lower() for d in annotation.drugs))


def left_by_drug(
    annotations: Sequence[Annotation], reported: Collection[Reported]
) -> tuple[list[Annotation], int]:
    """The `annotations` PharmCAT's report leaves to PharmGKB, and how many it answers
    (`pharmcat_gene`). It answers one only for the same drug and the same gene: the report
    gives one of the annotation's drugs under each gene of the annotation that PharmCAT calls
    (a statin stands for its class). A drug it gives under another gene (tacrolimus under
    CYP3A5, acenocoumarol under VKORC1) is that gene's result, and the annotation stays
    beside it (`beside`); an annotation in no gene of PharmCAT's is always left."""
    named = _named_by_gene(reported)
    left = [
        a
        for a in annotations
        if not a.pharmcat_genes
        or not all(_names_one(a, named.get(gene, set())) for gene in a.pharmcat_genes)
    ]
    return left, len(annotations) - len(left)


# A ClinPGx "drug" that is a class or an active form of drugs PharmCAT names under the same gene:
# what it is, and the drugs of PharmCAT's it holds.
_RELATED = {
    "antiepileptics": (
        "a class that holds",
        frozenset({"carbamazepine", "fosphenytoin", "oxcarbazepine", "phenytoin"}),
    ),
    "sn-38": ("the active form of", frozenset({"irinotecan"})),
}
_LINKED = re.compile(r"[^.]*linkage disequilibrium[^.]*\.")


def _sources(found: dict[str, set[str]]) -> list[str]:
    """`gene (sources)` groups of a drug's genes, genes of the same sources together."""
    by_sources: dict[tuple[str, ...], list[str]] = {}
    for gene, sources in sorted(found.items()):
        by_sources.setdefault(tuple(sorted(sources)), []).append(gene)
    return [
        f"{', '.join(genes)} ({', '.join(src)})" for src, genes in by_sources.items()
    ]


def beside(annotation: Annotation, reported: Collection[Reported]) -> str | None:
    """The note of an annotation left beside PharmCAT's result, naming the drug, the genes
    and the sources (None where there is none), so that the two results are never read as
    one: on one of its drugs under another gene; or, in its own gene, on the drugs of which
    ClinPGx's drug is the class or the active form (`_RELATED`). Where ClinPGx's text links
    its allele to the other gene's, the note gives the source's sentence, not "separate"."""
    drugs = {d.lower() for d in annotation.drugs}
    found: dict[str, dict[str, set[str]]] = {}  # drug -> gene -> sources
    for gene, drug, source in reported:
        if drug.lower() in drugs and gene not in annotation.pharmcat_genes:
            found.setdefault(drug.lower(), {}).setdefault(gene, set()).add(source)
    parts = [
        f"{drug} under {where}"
        for drug, genes in sorted(found.items())
        for where in _sources(genes)
    ]
    notes: list[str] = []
    if parts:
        link = next(
            (
                m.group().strip()
                for t in annotation.texts.values()
                if (m := _LINKED.search(t))
            ),
            None,
        )
        end = (
            ": a separate result, for another gene"
            if link is None
            else f", for another gene; ClinPGx's text says of this one: \u201c{link}\u201d"
        )
        notes.append(
            f"PharmCAT's report for this run also gives {', '.join(parts[:-1])}"
            f"{' and ' if len(parts) > 1 else ''}{parts[-1]}{end}"
        )
    for drug in annotation.drugs:
        relation = _RELATED.get(drug.lower())
        if relation is None:
            continue
        phrase, members = relation
        for gene in sorted(annotation.pharmcat_genes):
            named: dict[str, set[str]] = {}
            for g, d, source in reported:
                if g == gene and d.lower() in members:
                    named.setdefault(d.lower(), set()).add(source)
            if named:
                sources = sorted({x for v in named.values() for x in v})
                names = ", ".join(sorted(named))
                notes.append(
                    f"PharmCAT's report for this run also gives {names} under {gene}"
                    f" ({', '.join(sources)}): ClinPGx's {drug} is {phrase} {names},"
                    " a related result, not the same one"
                )
    return "; ".join(notes) or None


def left_by_pharmcat(
    annotations: Sequence[Annotation], drugged: Collection[str]
) -> tuple[list[Annotation], int]:
    """The `annotations` PharmCAT's report leaves to PharmGKB, those in none of the genes it
    gives a drug in this run (`drugged`), and how many it answers (`pharmcat_gene`)."""
    left = [a for a in annotations if not a.pharmcat_genes & set(drugged)]
    return left, len(annotations) - len(left)


_NO_RECOMMENDATION = re.compile(
    r"no recommendation|not clinically actionable", re.IGNORECASE
)


def says_no_recommendation(annotation: Annotation) -> bool:
    """Whether one of the annotation's own texts says CPIC or DPWG gives no recommendation
    for the pair ("not clinically actionable"). Its rows are never actionable, whatever
    CPIC's level for the gene and medicine."""
    return any(_NO_RECOMMENDATION.search(t) for t in annotation.texts.values())


def validity(level: str) -> Validity:
    """An annotation's validity: strong for 1B, moderate for 2A and 2B, limited for 3."""
    return Validity.LIMITED if level == RESEARCH_LEVEL else LEVELS[level]


def by_vid(located: Iterable[tuple[Annotation, Allele]]) -> dict[str, list[Annotation]]:
    """The `located` annotations at each allele, keyed by its vid, the strongest level first."""
    at: dict[str, list[Annotation]] = {}
    for a, allele in sorted(located, key=lambda p: (p[0].level, p[0].annotation_id)):
        at.setdefault(make_vid(*allele), []).append(a)
    return at


def on_the_medicine(
    found: Sequence[Annotation], gene: str, condition: str
) -> list[Annotation]:
    """Of the annotations `found` at an allele, those about the gene and the medicine that
    ClinVar's drug_response record there names in its `condition`: PR 226's rule, the same
    medicine AND the same gene (a statin stands for its class). An annotation about another
    medicine at the allele neither makes the record unassessed nor takes its flag."""
    text = condition.lower().replace("_", " ")

    def in_text(drug: str) -> bool:  # a word of it: "phenytoin" is not in "mephenytoin"
        return re.search(rf"(?<![a-z]){re.escape(drug)}(?![a-z])", text) is not None

    named = {d.lower() for a in found for d in a.drugs if in_text(d.lower())}
    named |= {s for s in _STATINS if in_text(s)}
    named = _with_class(named)
    return [a for a in found if gene in a.gene.split(";") and _names_one(a, named)]


def in_words(found: Sequence[Annotation], *, genes: bool = False) -> str:
    """Annotations in words for the reason of ClinVar's drug_response record: the strongest
    `NAMED` (1B, 2A, 2B, 3), each with its level, drugs and, with `genes`, its gene, and how
    many more."""
    text = ", ".join(
        f"{a.annotation_id} (level {a.level}{f', {a.gene}' if genes and a.gene else ''}:"
        f" {', '.join(a.drugs)})"
        for a in found[:NAMED]
    )
    return text + (f" and {len(found) - NAMED} more" if len(found) > NAMED else "")


def _rs_numbers(value: object) -> set[str]:
    if value is None:
        return set()
    parts = value if isinstance(value, tuple) else (value,)
    return {n for p in parts for n in str(p).split(",") if n}


def clinvar_alleles(
    clinvar38: Path, rsids: Collection[str], *, fasta: Path
) -> dict[str, list[Allele]]:
    """Each of `rsids`' alleles in the ClinVar GRCh38 release `clinvar38` (its INFO `RS`),
    on the primary contigs of `fasta`, normalised against it (an allele whose REF the FASTA
    does not have is left out), in the release's order; an rsID ClinVar does not name has
    none."""
    wanted = {r.removeprefix("rs") for r in rsids if _RSID.fullmatch(r)}
    with pysam.FastaFile(str(fasta)) as f:
        contigs = set(f.references)
    raw: list[tuple[str, Allele]] = []
    with pysam.VariantFile(str(clinvar38)) as vcf:
        for rec in vcf:
            hits = _rs_numbers(rec.info.get("RS")) & wanted
            chrom = ucsc_contig(rec.chrom)
            if not hits or rec.ref is None or not is_primary(rec.chrom):
                continue
            if chrom not in contigs:
                continue
            ref = rec.ref.upper()
            for alt in rec.alts or ():
                if _BASES.fullmatch(ref) and _BASES.fullmatch(alt.upper()):
                    raw += [
                        (f"rs{n}", (chrom, rec.pos, ref, alt.upper())) for n in hits
                    ]
    normalised = normalise_records([allele for _, allele in raw], fasta=fasta)
    found: dict[str, list[Allele]] = {}
    for i, (rsid, _) in enumerate(raw):
        allele = normalised.get(i)
        if allele is not None and allele not in found.setdefault(rsid, []):
            found[rsid].append(allele)
    return found


def _snv(allele: Allele) -> bool:
    return len(allele[2]) == 1 and len(allele[3]) == 1


def locate(
    annotations: Sequence[Annotation], alleles: Mapping[str, Sequence[Allele]]
) -> tuple[list[tuple[Annotation, Allele]], dict[str, int]]:
    """Each annotation at its rsID's one matching allele of `alleles`
    (`clinvar_alleles`), and where the others went (see the module docstring)."""
    located: list[tuple[Annotation, Allele]] = []
    dropped: dict[str, int] = dict.fromkeys(PHARMGKB_DROP_REASONS, 0)
    for a in annotations:
        found = alleles.get(a.variant, ())
        snvs = [allele for allele in found if _snv(allele)]
        labels = [g for g in a.genotypes if g]
        bases = {b for g in labels for b in g}
        if a.somatic:
            reason = "somatic"
        elif not _RSID.fullmatch(a.variant):
            reason = "not_an_rsid"
        elif not found:
            reason = "rsid_not_in_clinvar"
        elif not snvs or not labels or not all(map(_SNV_GENOTYPE.fullmatch, labels)):
            reason = "not_a_snv"
        else:
            matching = [s for s in snvs if {s[2], s[3]} <= bases]
            if len(matching) == 1:
                located.append((a, matching[0]))
                continue
            reason = "multiallelic" if matching else "alleles_differ"
        dropped[reason] += 1
    return located, dropped
