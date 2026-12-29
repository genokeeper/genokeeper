"""What a run says about each medicine: the dashboard's Medicines tab.

A medicine is listed when a CPIC or DPWG guideline that PharmCAT carries speaks of it
(`genokeeper.guidelines`), when CPIC pairs it with a gene PharmCAT calls
(`resources/drugs.tsv`), or when a statement of the run names it; nothing is said of any other.

A medicine's state starts from its guideline: the genes and alleles that one goes by, whether
the run read them, and what it asks for by their results. A gene has no state of its own: its
result can matter for one medicine and change nothing for another. What else the run holds on
a gene is counted beside it, by kind and without a judgement (`held`). What is on the closed
topic (`labels.sensitive`) is left out, opened or not."""

import json
import re
from collections.abc import Iterable, Iterator, Mapping
from enum import StrEnum
from functools import cache
from importlib.resources import files
from math import inf
from typing import Any, NamedTuple

import duckdb

from genokeeper import guidelines
from genokeeper.evidence.clinvar import parse_clnsig
from genokeeper.evidence.pgx import MISSING
from genokeeper.guidelines import Asks
from genokeeper.labels import Audience, sensitive, value_aside
from genokeeper.sources.pharmgkb import HLA_CALLERS_DIFFER, NO_DIPLOTYPE
from genokeeper.store.db import Kind, Level, Topic, Validity

_OWN_RESULT, _GAP = "pharmcat_gene", "pharmcat_gap"
# The claim types that say nothing more of a drug gene: PharmCAT's own, and what only holds a
# place over it (a stretch of equal copies) or lists every HLA gene.
_SILENT = (_OWN_RESULT, _GAP, "roh_summary", "hla_table")
_VARIANTS = ("clinvar_germline", "gwas_association", "mitomap", "panelapp_variant",
             "pharmgkb_clinical_annotation", "predicted_variant")  # fmt: skip
_LONG = ("copy_number", "copy_number_gain", "copy_number_loss", "copy_number_screen", "deletion",
         "deletion_screen", "insertion", "insertion_screen", "large_copy_number")  # fmt: skip
# How far beside a gene a result still counts: the promoter, and every position PharmCAT reads
# outside a gene's body (rs9923231 of VKORC1 at 1.6 kb, IFNL3's at 2.9). None in mitochondria,
# whose genes stand side by side under a promoter of their own.
_BESIDE = 3_000
# The rows of one kind that the page holds for a gene; it says how many more there are.
SHOWN = 50
# The words by which a GWAS trait is about a medicine: a response, a reaction, a dose. The
# catalog says "response to" of exercise or a diet too, and those count with the rest.
_MEDICINE_WORDS = re.compile(
    r"\brespons(e|iveness) to\b|\badverse\b|\bside effects?\b|\bhypersensitivity\b"
    r"|(?<!natural cyto)toxicity\b|\btoxic epidermal\b|stevens-johnson"
    r"|\b(drug|medication|medicine|antibiotic|chemotherapy|treatment|therapy|asparaginase|heparin|statin)"
    r"[- ](induced|related|allergy|reaction|resistan\w+|toleran\w+|metabolite|measurement|level|concentration)"
    r"|\banti-drug\b|\bpharmaco\w+|\bdos(e|es|age|ing)\b|\btreatment\b|\w*therap(y|ies|eutic)\b"
    # In the names of what the body makes of them too (`S-7-hydroxywarfarin`).
    r"|acetaminophen|clozapine|warfarin|\bthiopurine\b",
    re.IGNORECASE,
)  # fmt: skip
# A trait that is only the taking of a medicine says who has the disease, not how it works.
_USE = re.compile(r"\buse measurement$", re.IGNORECASE)


class State(StrEnum):
    """What is known of a medicine: the first of these that fits."""

    MATTERS = "matters"
    ADVICE = "advice"  # by the guideline no other dose or medicine, but advice
    PARTLY = "partly"
    NOT_READ = "not_read"
    NOTE = "note"
    NO_CHANGE = "no_change"
    NO_RECOMMENDATION = "no_recommendation"
    NO_GUIDELINE = "no_guideline"


# The state by what the guidelines ask for, where every gene they go by was read whole.
_WHOLE = {
    Asks.ADVICE: State.ADVICE,
    Asks.NONE: State.NO_CHANGE,
    Asks.SILENT: State.NO_RECOMMENDATION,
}
# The states of a line that say nothing of the medicine's: a gene's result as it was read, an
# annotation whose text gives no direction, and one that speaks of a dose or a clearance.
READ, UNSETTLED, DOSE = "read", "unsettled", "dose"


class Beside(StrEnum):
    """What else a run holds on a drug gene."""

    WEAK = "weak"  # a weak or unconfirmed note about a medicine
    MISREAD = "misread"  # a disease-causing variant, read with low reliability
    UNREAD = "unread"  # a site whose genotype was not read
    UNSETTLED = "unsettled"  # carried, and its effect is not settled
    LONG = "long"  # an unconfirmed long deletion, insertion or copy-number change
    OTHER = "other"  # any other kind, one that this version does not know included


class Held(NamedTuple):
    """What a run holds on the drug genes beside PharmCAT's results: by gene, the statements
    that bear on its medicines (id, state and the medicines it names; None: every one of the
    gene's), and the others by kind, each with its count and its first rows."""

    bearing: dict[str, list[tuple[str, State, set[str] | None]]]
    others: dict[str, dict[str, dict[str, Any]]]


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


def _claim(value: Any) -> dict[str, Any]:
    return value if isinstance(value, dict) else {}


def _state(row: dict[str, Any], claim: dict[str, Any]) -> str:
    """The state of an annotation or an HLA allele that names its medicines. An unassessed one
    was not read where its genotype was not; elsewhere its source gives no direction, or
    speaks of a dose or a clearance, which is not graded."""
    if row["reliability"]["level"] == Level.LOW:
        return State.PARTLY
    if row["kind"] == Kind.UNASSESSED:
        dosage = (row["genotype"] or {}).get("dosage")
        reason = row["validity"]["reason"] or ""
        unread = dosage == "unknown" or str(claim.get("type")).startswith("hla_")
        unread |= any(why in reason for why in (NO_DIPLOTYPE, HLA_CALLERS_DIFFER))
        dose = {"Dosage", "Metabolism/PK"} >= set(str(claim.get("category")).split("; "))  # fmt: skip
        return State.PARTLY if unread else DOSE if dose else UNSETTLED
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


def _over(chrom: str, start: float, end: float, beside: int = _BESIDE) -> set[str]:
    """The drug genes a place lies on, or up to `beside` from."""
    beside = 0 if chrom == "chrM" else beside
    return {
        gene
        for gene, (at, lo, hi) in _spans().items()
        if at == chrom and start <= hi + beside and end >= lo - beside
    }


@cache
def _medicine_names() -> re.Pattern[str]:
    names = {part for name in _index() for part in name.split(" / ")}
    return re.compile(rf"\b({'|'.join(map(re.escape, sorted(names)))})\b", re.IGNORECASE)  # fmt: skip


def _about_a_medicine(trait: Any) -> bool:
    """Whether a GWAS association's mapped trait is a response to a medicine, a reaction to
    it, its level or its dose. The store holds the trait as the catalog's own terms, joined by
    commas; one that names none could be any trait, so it counts."""
    if not isinstance(trait, str) or not trait.strip():
        return True
    said = ", ".join(term for term in trait.split(", ") if not _USE.search(term))
    return bool(_MEDICINE_WORDS.search(said) or _medicine_names().search(said))


def _harmful(claim: dict[str, Any]) -> bool:
    said = str(claim.get("classification") or "")
    return claim.get("type") == "mitomap" or parse_clnsig(said).cls == "pathogenic"


def _drug_response(claim: dict[str, Any]) -> bool:
    return "drug_response" in str(claim.get("classification")).split("|")


def _bears(row: dict[str, Any], claim: dict[str, Any]) -> tuple[State, set[str] | None] | None:  # fmt: skip
    """What a finding of ClinVar or MITOMAP says of the medicines of its gene: one that causes
    disease changes the gene's work, whatever the medicine, and is a note where it is one copy
    for a recessive disease; a carried drug-response record names its own. None for any other."""
    low = row["level"] == Level.LOW
    known = claim.get("type") in ("clinvar_germline", "mitomap")
    if known and row["kind"] == Kind.FINDING and not low and _harmful(claim):
        firm = row["validity"] in (Validity.STRONG, Validity.MODERATE)
        matters = firm and row["topic"] != Topic.CARRIER
        return (State.MATTERS if matters else State.NOTE), None
    if _drug_response(claim) and row["dosage"] in ("1", "2"):
        said = str(claim.get("condition")).replace("_", " ")
        names = {name.lower() for name in _medicine_names().findall(said)}
        return (State.PARTLY if low else State.NOTE, names) if names else None
    return None


def _beside(row: dict[str, Any], claim: dict[str, Any]) -> Beside | None:
    """The kind a statement on a drug gene is counted under; None for one that adds nothing:
    PharmCAT's own, read and not carried, carried and stated harmless, a common trait's
    association, or a medicine's own annotation, which has its line."""
    about, kind, dosage = claim.get("type"), row["kind"], row["dosage"]
    if about in _SILENT or (row["topic"] == Topic.DRUGS and claim.get("drugs")):
        return None
    if about in _LONG:
        return Beside.LONG
    if about not in _VARIANTS:
        found_nothing = str(about).startswith(("hla_", "repeat_"))
        return None if found_nothing and kind == Kind.NON_FINDING else Beside.OTHER
    if about == "gwas_association" and not _about_a_medicine(claim.get("condition")):
        return None
    if row["vid"] and dosage not in ("0", "1", "2"):
        return Beside.UNREAD
    # A GWAS association can be about the reference allele, so its kind says what is carried.
    if about in ("gwas_association", "pharmgkb_clinical_annotation"):
        return {Kind.FINDING: Beside.WEAK, Kind.UNASSESSED: Beside.UNSETTLED}.get(kind)
    if dosage == "0":
        return None
    if _drug_response(claim):
        return Beside.WEAK
    if kind == Kind.FINDING and row["level"] == Level.LOW and _harmful(claim):
        return Beside.MISREAD
    said = str(claim.get("classification") or "")
    harmless = about == "clinvar_germline" and parse_clnsig(said).cls == "benign"
    return None if harmless else Beside.UNSETTLED


def _shown(row: dict[str, Any], claim: dict[str, Any], place: str) -> dict[str, Any]:  # fmt: skip
    """A counted statement as its list on the page names it, a disease of the closed topic
    never."""
    claim = value_aside(claim)
    named = ", ".join(_drugs(claim)) or claim.get("condition") or claim.get("type")
    return {
        "id": row["statement_id"],
        "name": place or str(named or ""),
        "says": claim.get("classification") or row["source_level"],
        "marker": row["rsid"] or (row["vid"] or "").removeprefix("GRCh38:") or None,
        "reason": value_aside(row["reason"]),
    }


def held(con: duckdb.DuckDBPyConnection, run_id: str) -> Held:
    """What the run holds on the drug genes. A statement belongs to a gene by its place, its
    variant's or one its claim names, and by the gene it names: ClinVar files variants of
    UGT1A1 under UGT1A, and of G6PD under IKBKG."""
    spans = _spans()
    found = con.execute(
        "WITH s AS (SELECT *, claim->>'type' AS about, split_part(vid, ':', 2) AS chrom,"
        " TRY_CAST(split_part(vid, ':', 3) AS BIGINT) AS pos,"
        " length(split_part(vid, ':', 4)) AS n FROM statement WHERE run_id = $run)"
        " SELECT s.statement_id, s.gene, s.kind, s.topic, s.claim, s.vid, s.validity,"
        " s.source, s.source_level, s.reason, s.chrom, s.pos, s.n, c.dosage, c.level, v.rsid"
        " FROM s LEFT JOIN call AS c ON c.run_id = $run AND c.vid = s.vid"
        " LEFT JOIN variant AS v ON v.run_id = $run AND v.vid = s.vid"
        # Of the many variants' records, only a drug gene's.
        " WHERE coalesce(s.about, '') NOT IN (SELECT unnest($variants::VARCHAR[]))"
        " OR s.gene IN (SELECT unnest($genes::VARCHAR[]))"
        " OR EXISTS (SELECT 1 FROM (SELECT unnest($chroms::VARCHAR[]) AS name,"
        " unnest($lows::BIGINT[]) AS lo, unnest($highs::BIGINT[]) AS hi)"
        " WHERE name = s.chrom AND s.pos <= hi AND s.pos + s.n > lo)"
        " ORDER BY s.statement_id",
        {
            "run": run_id,
            "variants": list(_VARIANTS),
            "genes": list(spans),
            "chroms": [chrom for chrom, _, _ in spans.values()],
            "lows": [lo - _BESIDE for _, lo, _ in spans.values()],
            "highs": [hi + _BESIDE for _, _, hi in spans.values()],
        },
    )
    columns = [name for name, *_ in found.description or ()]
    bearing: dict[str, list[tuple[str, State, set[str] | None]]] = {}
    # By gene and kind, each row once: a site several records name, or an event that is
    # stored for every gene it covers, is one.
    others: dict[str, dict[str, dict[str, dict[str, Any]]]] = {}
    for values in found.fetchall():
        row = dict(zip(columns, values, strict=True))
        claim = _claim(json.loads(row["claim"]) if row["claim"] else {})
        places = list(_places(claim))
        over = {name for place in places for name in _over(*place)}
        if row["pos"]:
            over |= _over(row["chrom"], row["pos"], row["pos"] + row["n"] - 1)
        if row["gene"] in spans:
            over.add(row["gene"])
        if not over or sensitive(row["gene"], row["source"], claim, row["rsid"]):
            continue
        if bears := _bears(row, claim):
            # A neighbour's disease is not the gene's: its own name, or a place on its body.
            at = (row["chrom"], row["pos"], row["pos"] + row["n"] - 1, 0) if row["pos"] else None  # fmt: skip
            for gene in over & ({row["gene"]} | (_over(*at) if at else set())):
                bearing.setdefault(gene, []).append((row["statement_id"], *bears))
            continue
        kind = _beside(row, claim)
        for gene in over if kind else ():
            own = [p for p in places if kind is Beside.LONG and gene in _over(*p)]
            place = "; ".join(dict.fromkeys(f"{c}:{lo:,}-{hi:,}" for c, lo, hi in own))
            key = place or row["vid" if kind is Beside.UNREAD else "statement_id"]
            rows = others.setdefault(gene, {}).setdefault(str(kind), {})
            rows.setdefault(key, _shown(row, claim, place))
    counted = {
        gene: {
            str(kind): {"n": len(rows), "rows": list(rows.values())[:SHOWN]}
            for kind in Beside
            if (rows := kinds.get(kind))
        }
        for gene, kinds in others.items()
    }
    return Held(bearing, counted)


def searched(con: duckdb.DuckDBPyConnection, run_id: str) -> dict[str, Any]:
    """In which drug genes the run looked for long deletions: `state` is `none` where the
    screen did not run (a run from a VCF has no reads), `unrecorded` where the run kept no
    list of the genes it searched, else `listed`, with the `genes`."""
    listed, ran = con.execute(
        "SELECT CAST(inputs->'$.screened_genes' AS VARCHAR[]), EXISTS (SELECT 1 FROM"
        " statement AS s WHERE s.run_id = run.run_id AND s.kind = ?"
        " AND (s.claim->>'type') = 'deletion_screen') FROM run WHERE run_id = ?",
        [str(Kind.NON_FINDING), run_id],
    ).fetchall()[0]
    state = "none" if not ran else "unrecorded" if listed is None else "listed"
    genes = sorted(_spans().keys() & set(listed or ())) if state == "listed" else []
    return {"state": state, "genes": genes, "n": len(_spans())}


def _drugs(claim: dict[str, Any]) -> Iterator[str]:
    """The medicines a claim lists, in lower case; an entry that names none is passed over."""
    drugs = claim.get("drugs")
    for drug in drugs if isinstance(drugs, list) else []:
        name = drug.get("drug") if isinstance(drug, dict) else drug
        if isinstance(name, str) and name:
            yield name.lower()


# By gene, and by a statement on it where the run holds one: how it was read, or what it says.
type _Lines = dict[tuple[str, str | None], str]


def _reading(row: dict[str, Any] | None, gaps: set[str]) -> tuple[str, set[str]]:
    """How far PharmCAT read a gene, and the results its call answers to; none where it is not
    known what the call means. `gaps`: the genes PharmCAT cannot call whole."""
    if row is None or row["kind"] == Kind.UNASSESSED:
        return State.NOT_READ, set()
    call = row["gene_call"] or {}
    said = guidelines.results(call, _claim(row["claim"])) if call.get("level") != Level.LOW else set()  # fmt: skip
    part = MISSING in (row["validity"]["reason"] or "") or row["gene"] in gaps
    return (READ if said and not part else State.PARTLY), said


def _by_guideline(
    name: str, called: Mapping[str, dict[str, Any]], gaps: set[str]
) -> tuple[State, list[str], _Lines, dict[str, str]]:
    """What the guidelines on a medicine say of the run: the state, the sources it rests on, a
    line for every gene they go by, and of each HLA gene the results for the alleles they name."""
    readings = {gene: _reading(row, gaps) for gene, row in called.items()}
    asked = guidelines.asks(name, {gene: said for gene, (_, said) in readings.items() if said})  # fmt: skip
    used = guidelines.used(name)
    genes = set(used or _index().get(name, ("", ()))[1])
    for what, by in asked.values():
        genes |= by if what is Asks.CHANGE else set()
    lines: _Lines = {}
    shown: dict[str, str] = {}
    for gene in genes:
        state, said = readings.get(gene, (State.NOT_READ, set()))
        lines[gene, called[gene]["id"] if gene in called else None] = state
        if said and (alleles := used.get(gene)):
            typed = {result.split()[0]: result for result in said}
            shown[gene] = "; ".join(typed[a] for a in sorted(alleles & typed.keys()))
            lines |= {(gene + a, None): State.NOT_READ for a in alleles - typed.keys()}
    by = {asks: sorted(s for s, (what, _) in asked.items() if what is asks) for asks in Asks}  # fmt: skip
    states = set(lines.values())
    if by[Asks.CHANGE]:
        return State.MATTERS, by[Asks.CHANGE], lines, shown
    if not used:
        return State.NO_GUIDELINE, [], lines, shown
    if states == {READ} and asked:
        what = next(asks for asks in _WHOLE if by[asks])
        return _WHOLE[what], by[what], lines, shown
    return (State.NOT_READ if states == {State.NOT_READ} else State.PARTLY), [], lines, shown  # fmt: skip


def medicines(
    statements: Iterable[dict[str, Any]],
    bearing: Mapping[str, list[tuple[str, State, set[str] | None]]],
) -> list[dict[str, Any]]:
    """Each medicine with its Russian name (None: not in the index), its state, the guidelines
    that one rests on, and by gene what each statement says of it (`id`; None: the run holds
    none; `alleles`: of an HLA result, those the guideline names), by state then name.
    `statements` are the run's findings and unassessed claims in `genokeeper.query`'s shape;
    `bearing` is `held`'s."""
    rows = [
        (r, _claim(r["claim"]))
        for r in statements
        if r["topic"] == Topic.DRUGS and not r["sensitive"]
    ]
    gaps = {row["gene"] for row, claim in rows if claim.get("type") == _GAP}
    called = {r["gene"]: r for r, claim in rows if claim.get("type") == _OWN_RESULT}
    listed = guidelines.covered() | {n for n, (_, genes) in _index().items() if genes}
    own: dict[str, _Lines] = {name: {} for name in listed}
    for row, claim in rows:
        for name in _drugs(claim):
            lines = own.setdefault(name, {})
            if claim.get("type") != _OWN_RESULT:
                lines[row["gene"], row["id"]] = _state(row, claim)
            elif row["gene"] not in guidelines.used(name) and name not in listed:
                lines[row["gene"], row["id"]] = _reading(row, gaps)[0]
    for gene, found in bearing.items():
        for sid, state, names in found:
            for name in names or ():
                own.setdefault(name, {})[gene, sid] = state
    told = []
    order = list(State)
    for name, lines in own.items():
        state, by, genes, alleles = _by_guideline(name, called, gaps)
        lines |= {
            (gene, sid): says
            for gene in {gene for gene, _ in genes | lines}
            for sid, says, names in bearing.get(gene, ())
            if names is None
        }
        first = min([state, *(State(s) for s in lines.values() if s in order)], key=order.index)  # fmt: skip
        told.append(
            {
                "name": name,
                "name_ru": _index().get(name, (None,))[0],
                "state": first,
                "guidelines": by if first is state else [],
                "genes": [
                    {
                        "gene": gene,
                        "id": sid,
                        "state": says,
                        "alleles": alleles.get(gene),
                    }
                    for (gene, sid), says in sorted(
                        (genes | lines).items(),
                        key=lambda kv: (kv[0][0], kv[0][1] or ""),
                    )
                ],
            }
        )
    return sorted(told, key=lambda m: (order.index(m["state"]), m["name"]))
