"""What a run says about each medicine: the dashboard's Medicines tab.

A medicine is listed when CPIC pairs it with a gene PharmCAT calls (`resources/drugs.tsv`) or
when a statement of the run names it, and nothing is said of any other. The index is needed
because PharmCAT names a medicine only where it has something to say: without it a medicine
whose gene was not read would be missing.

A statement counts when its claim lists drugs: PharmCAT's gene results, ClinPGx's annotations
and the HLA alleles. ClinVar's drug records do not, since they are graded on these or have no
review, nor does the research layer (ClinPGx level 3). What is on the closed topic (`labels.sensitive`) is left out, opened or not."""

import json
import re
from collections.abc import Collection, Iterable, Iterator, Mapping
from enum import StrEnum
from functools import cache
from importlib.resources import files
from math import inf
from typing import Any

import duckdb

from genokeeper.evidence.clinvar import parse_clnsig
from genokeeper.labels import Audience
from genokeeper.store.db import Kind, Level, Topic

# The closed list of what can leave a typical gene typical (`_doubt`): a variant's record that
# was read, and a gene's own statement that found nothing. PharmCAT's result is no witness
# beside itself.
_VARIANT = ("clinvar_germline", "gwas_association", "mitomap", "pharmgkb_clinical_annotation")  # fmt: skip
_FOUND_NOTHING = ("hla_allele", "hla_association", "repeat_expansion")
_OWN_RESULT = "pharmcat_gene"
# The screens for long deletions, insertions and copy-number changes, one statement each.
_SCREENS = ("copy_number_screen", "deletion_screen", "insertion_screen")
# How far beside a gene a change still counts: the promoter, and every position PharmCAT reads
# outside a gene's body (rs9923231 of VKORC1 at 1.6 kb, IFNL3's at 2.9). None in mitochondria,
# whose genes stand side by side under a promoter of their own.
_BESIDE = 3_000
# The words by which a GWAS trait is about a medicine: a response, a reaction, a dose. The
# catalog says "response to" of exercise or a diet too, and those count with the rest.
_MEDICINE_WORDS = re.compile(
    r"\brespons(e|iveness) to\b|\badverse\b|\bside effects?\b|\bhypersensitivity\b"
    r"|(?<!natural cyto)toxicity\b|\btoxic epidermal\b|stevens-johnson"
    r"|\b(drug|medication|medicine|antibiotic|chemotherapy|treatment|therapy|asparaginase|heparin|statin)"
    r"[- ](induced|related|allergy|reaction|resistan\w+|toleran\w+|metabolite|measurement|level|concentration)"
    r"|\banti-drug\b|\bpharmaco\w+|\bdos(e|es|age|ing)\b|\btreatment\b|\w*therap(y|ies|eutic)\b",
    re.IGNORECASE,
)  # fmt: skip
# A trait that is only the taking of a medicine says who has the disease, not how it works.
_USE = re.compile(r"\buse measurement$", re.IGNORECASE)


class State(StrEnum):
    """What is known, of one gene and of the medicine; the medicine's is the first of these
    that a gene of its has, except that it is `NOT_READ` only when no gene was read."""

    MATTERS = "matters"
    NOTE = "note"
    PARTLY = "partly"
    NOT_READ = "not_read"
    TYPICAL = "typical"


@cache
def _index() -> dict[str, tuple[str, tuple[str, ...]]]:
    """Each medicine's Russian name and genes."""
    text = files("genokeeper").joinpath("resources", "drugs.tsv").read_text("utf-8")
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    rows = [line.split("\t") for line in lines[1:]]
    return {name: (name_ru, tuple(genes.split())) for name, name_ru, genes in rows}


def russian_names() -> dict[str, str]:
    """Each medicine of the index with its Russian name."""
    return {name: name_ru for name, (name_ru, _) in _index().items()}


class Doubt(StrEnum):
    """Why a gene is not typical though PharmCAT's result is."""

    UNREAD = "unread"  # something of the gene was not read
    UNSETTLED = "unsettled"  # something else is there, unconfirmed or of unknown effect
    UNSCREENED = "unscreened"  # no screen for long changes ran, as in a run from a VCF


type Doubts = Mapping[str, Collection[Doubt]]


def _claim(value: Any) -> dict[str, Any]:
    return value if isinstance(value, dict) else {}


def _gene_state(row: dict[str, Any], doubted: Doubts) -> State:
    """The state of a PharmCAT gene result: typical when it is an ordinary one, called whole,
    and nothing else the run holds on the gene is a doubt (`doubted`)."""
    call = row["gene_call"] or {}
    if row["kind"] == Kind.UNASSESSED:
        return State.NOT_READ
    unclear = (call.get("phenotype") or "").startswith("Indeterminate")
    if call.get("level") == Level.LOW or unclear:
        return State.PARTLY
    if not row["typical"]:
        return State.MATTERS
    return State.PARTLY if doubted.get(row["gene"]) else State.TYPICAL


def _state(row: dict[str, Any]) -> State:
    """The state of an annotation or an HLA allele that names its medicines."""
    if row["kind"] == Kind.UNASSESSED or row["reliability"]["level"] == Level.LOW:
        return State.PARTLY
    return State.MATTERS if row["audience"] == Audience.PRESCRIBER else State.NOTE


@cache
def _spans() -> dict[str, tuple[str, int, int]]:
    """Where each gene PharmCAT calls lies on GRCh38 (`resources/drug_gene_spans.tsv`)."""
    path = files("genokeeper").joinpath("resources", "drug_gene_spans.tsv")
    lines = path.read_text("utf-8").splitlines()
    rows = [line.split("\t") for line in lines if not line.startswith("#")][1:]
    return {gene: (chrom, int(lo), int(hi)) for gene, chrom, lo, hi in rows}


def _whole(value: Any, otherwise: float) -> float:
    return value if isinstance(value, int) else otherwise


def _places(value: Any) -> Iterator[tuple[str, float, float]]:
    """Every place a claim names, at any depth (a withheld event is inside a list); an end
    that is missing or no number is the chromosome's."""
    if isinstance(value, dict):
        if isinstance(value.get("chrom"), str):
            yield value["chrom"], _whole(value.get("start"), 0), _whole(value.get("end"), inf)  # fmt: skip
        for inner in value.values():
            yield from _places(inner)
    elif isinstance(value, list):
        for inner in value:
            yield from _places(inner)


def _over(chrom: str, start: float, end: float) -> set[str]:
    """The drug genes a place lies on, or beside (`_BESIDE`)."""
    beside = 0 if chrom == "chrM" else _BESIDE
    return {
        gene
        for gene, (at, lo, hi) in _spans().items()
        if at == chrom and start <= hi + beside and end >= lo - beside
    }


@cache
def _medicine_names() -> re.Pattern[str]:
    """The index's medicines, and the thiopurines as a class, as the words of a trait."""
    names = {part for name in _index() for part in name.split(" / ")} | {"thiopurine"}
    return re.compile(rf"\b({'|'.join(map(re.escape, sorted(names)))})\b", re.IGNORECASE)  # fmt: skip


def _about_a_medicine(trait: Any) -> bool:
    """Whether a GWAS association's mapped trait is a response to a medicine, a reaction to
    it, its level or its dose. The store holds the trait as the catalog's own terms, joined by
    commas; one that names none could be any trait, so it counts."""
    if not isinstance(trait, str) or not trait.strip():
        return True
    said = ", ".join(term for term in trait.split(", ") if not _USE.search(term))
    return bool(_MEDICINE_WORDS.search(said) or _medicine_names().search(said))


def _doubt(
    kind: str, claim: dict[str, Any], dosage: str | None, level: str | None
) -> Doubt | None:
    """Why a statement that belongs to a drug gene stops "typical"; None only for one known to
    be ordinary: PharmCAT's own, a variant that was read and is not carried, or that ClinVar
    calls benign, a GWAS association whose trait is not about a medicine, read or not, and a
    gene's own statement that found nothing. A claim type that this version does not know is
    a doubt."""
    about = claim.get("type")
    if about == _OWN_RESULT:
        return None
    if about == "gwas_association" and not _about_a_medicine(claim.get("condition")):
        return None
    if about in _VARIANT:
        if (
            kind == Kind.UNASSESSED
            or dosage not in ("0", "1", "2")
            or level in (None, Level.LOW)
        ):
            return Doubt.UNREAD
        said = str(claim.get("classification") or "")
        benign = about == "clinvar_germline" and parse_clnsig(said).cls == "benign"
        return None if dosage == "0" or benign else Doubt.UNSETTLED
    if about in _FOUND_NOTHING and kind == Kind.NON_FINDING:
        return None
    unread = kind == Kind.UNASSESSED and not any(_places(claim))
    return Doubt.UNREAD if unread else Doubt.UNSETTLED


def doubted(con: duckdb.DuckDBPyConnection, run_id: str) -> dict[str, set[Doubt]]:
    """The drug genes that are not typical whatever PharmCAT says, each with why. A statement
    belongs to a gene by its place, its variant's or one its claim names, and by the gene it
    names: ClinVar files variants of UGT1A1 under UGT1A, and of G6PD under IKBKG."""
    spans = _spans()
    found: dict[str, set[Doubt]] = {gene: set() for gene in spans}
    rows = con.execute(
        "WITH s AS (SELECT gene, kind, claim, vid, claim->>'type' AS about,"
        " split_part(vid, ':', 2) AS chrom,"
        " TRY_CAST(split_part(vid, ':', 3) AS BIGINT) AS pos,"
        " length(split_part(vid, ':', 4)) AS n FROM statement WHERE run_id = $run)"
        " SELECT s.gene, s.kind, s.claim, s.chrom, s.pos, s.pos + s.n - 1,"
        " c.dosage, c.level FROM s"
        " LEFT JOIN call AS c ON c.run_id = $run AND c.vid = s.vid"
        # Of the many variants' records, only a drug gene's.
        " WHERE coalesce(s.about, '') NOT IN (SELECT unnest($variant::VARCHAR[]))"
        " OR s.gene IN (SELECT unnest($genes::VARCHAR[]))"
        " OR EXISTS (SELECT 1 FROM (SELECT unnest($chroms::VARCHAR[]) AS name,"
        " unnest($lows::BIGINT[]) AS lo, unnest($highs::BIGINT[]) AS hi)"
        " WHERE name = s.chrom AND s.pos <= hi AND s.pos + s.n > lo)",
        {
            "run": run_id,
            "variant": list(_VARIANT),
            "genes": list(spans),
            "chroms": [chrom for chrom, _, _ in spans.values()],
            "lows": [lo - _BESIDE for _, lo, _ in spans.values()],
            "highs": [hi + _BESIDE for _, _, hi in spans.values()],
        },
    ).fetchall()
    screened = set()
    for gene, kind, text, chrom, start, end, dosage, level in rows:
        claim = _claim(json.loads(text) if text else {})
        about = claim.get("type")
        places = list(_places(claim)) + ([(chrom, start, end)] if start else [])
        over = {name for place in places for name in _over(*place)}
        if about in _SCREENS and kind == Kind.NON_FINDING:
            screened.add(about)
        elif about == "hla_table":
            # One statement for every HLA gene; a gene that was typed has its alleles.
            genes = claim.get("genes")
            typed = map(_claim, genes if isinstance(genes, list) else [])
            named = [x.get("gene") for x in typed if x.get("alleles")]
            for name in spans:
                if name.startswith("HLA-") and name not in named:
                    found[name].add(Doubt.UNREAD)
            continue
        elif gene in spans:
            over.add(gene)
        if over and (why := _doubt(kind, claim, dosage, level)):
            for name in over:
                found[name].add(why)
    poorly = con.execute(
        "SELECT gene FROM coverage WHERE run_id = ? AND NOT reliable", [run_id]
    ).fetchall()
    for (gene,) in poorly:
        if gene in found:
            found[gene].add(Doubt.UNREAD)
    if len(screened) < len(_SCREENS):
        for why in found.values():
            why.add(Doubt.UNREAD if screened else Doubt.UNSCREENED)
    return {gene: why for gene, why in found.items() if why}


def _drugs(claim: dict[str, Any]) -> Iterator[str]:
    """The medicines a claim lists, in lower case; an entry that names none is passed over."""
    drugs = claim.get("drugs")
    for drug in drugs if isinstance(drugs, list) else []:
        name = drug.get("drug") if isinstance(drug, dict) else drug
        if isinstance(name, str) and name:
            yield name.lower()


def medicines(
    statements: Iterable[dict[str, Any]], doubted: Doubts
) -> list[dict[str, Any]]:
    """Each medicine with its Russian name (None: not in the index), its state and, by gene,
    what each statement says of it (`id`; None: the run holds none), by state then name; a gene
    has `doubts` when they alone keep it from being typical.
    `statements` are the run's findings and unassessed claims in `genokeeper.query`'s shape;
    `doubted` is `doubted`'s."""
    rows = [r for r in statements if r["topic"] == Topic.DRUGS and not r["sensitive"]]
    called: dict[str, dict[str, Any]] = {}
    found: dict[str, dict[tuple[str, str | None], State]] = {n: {} for n in _index()}
    for row in rows:
        claim = _claim(row["claim"])
        whole_gene = claim.get("type") == _OWN_RESULT
        if whole_gene:
            called[row["gene"]] = row
        state = _gene_state(row, doubted) if whole_gene else _state(row)
        for name in _drugs(claim):
            found.setdefault(name, {})[row["gene"], row["id"]] = state
    for name, (_, genes) in _index().items():
        for gene in genes:
            row = called.get(gene)
            state = _gene_state(row, doubted) if row else State.NOT_READ
            found[name][gene, row["id"] if row else None] = state
    # What each doubted gene that PharmCAT calls ordinary is held back by.
    held = {
        row["id"]: sorted(doubted.get(gene, ()))
        for gene, row in called.items()
        if _gene_state(row, {}) is State.TYPICAL
    }
    order = list(State)
    listed = []
    for name, lines in found.items():
        states = set(lines.values())
        if not states:
            continue
        first = min(states, key=order.index)
        if first is State.NOT_READ and len(states) > 1:
            first = State.PARTLY
        listed.append(
            {
                "name": name,
                "name_ru": _index().get(name, (None,))[0],
                "state": first,
                "genes": [
                    {
                        "gene": gene,
                        "id": sid,
                        "state": state,
                        "doubts": held.get(sid, []),
                    }
                    for (gene, sid), state in sorted(
                        lines.items(), key=lambda kv: (kv[0][0], kv[0][1] or "")
                    )
                ],
            }
        )
    return sorted(listed, key=lambda m: (order.index(m["state"]), m["name"]))
