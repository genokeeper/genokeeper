"""ClinPGx's annotations of star alleles and HLA types, matched to the diplotype PharmCAT
reported (BR-231, BR-258).

A text keyed by one allele (`*5`) speaks of pairs ("one copy of the *5 allele in combination
with any of the *5, *6, *7, *14, or *16 allele"), so it is never looked up by one allele. What
a text says about which pairs is not parsed: the texts are a closed set, each read by hand,
twice, the second time from the text alone, into `resources/clinpgx/allele_texts.tsv` (the
format: docs/reference.md#clinpgx-alleles). A text is found by `digest`, the first 16 hex
digits of its SHA-256, and its sentences are shown by number, so none of ClinPGx's text is
stored here. An annotation is read whole or not at all: it is `unread` unless its keys and
texts, counted as the file holds them, are exactly the table's for that annotation and the
table has a row for every type its variant names. An unread annotation gives no verdict, and
never "you do not carry the HLA type". Where a text speaks of function classes ("another
normal function allele"), the classes are CPIC's (`allele_function.tsv`); an allele with no
class there (unknown or uncertain function) leaves the pair undecided, never typical.
"""

import csv
import hashlib
import re
from dataclasses import dataclass
from functools import cache
from pathlib import Path

from genokeeper.evidence.pharmgkb import LESS, MORE, Annotation

RESOURCES = Path(__file__).resolve().parents[1] / "resources" / "clinpgx"
_DIRECTIONS = {"less": LESS, "more": MORE, "none": None}
CLASSES = ("normal", "decreased", "no", "increased")
_COPIES = re.compile(r"x(\d+|≥\d+)$")
_SENTENCES = re.compile(r"(?<=\.)\s+(?=[A-Z])")


@dataclass(frozen=True)
class Row:
    """A group of pairs one sentence is about (`about`: key allele, partner), the direction
    it gives (`LESS`, `MORE`, None) and the numbers of the sentences to show."""

    about: tuple[tuple[str, str], ...]
    direction: str | None
    sentences: tuple[int, ...]


@dataclass(frozen=True)
class PairReading:
    """The sentences of ClinPGx's text that are about a pair (with their caveats, joined),
    and `LESS` or `MORE` favourable where they give one direction, else None."""

    text: str
    direction: str | None


def digest(text: str) -> str:
    return hashlib.sha256(text.encode()).hexdigest()[:16]


# The sentences that limit a whole result: pharmacokinetics only, no CPIC or DPWG recommendation.
_LIMITS = re.compile(
    r"only covers the pharmacokinetic|no recommendation|not clinically actionable",
    re.IGNORECASE,
)


def split_sentences(text: str) -> list[str]:
    return _SENTENCES.split(text)


def parse_row(about: str, direction: str, sentences: str) -> Row:
    pairs = [pair.split("+") for pair in about.split(";") if pair]
    return Row(
        tuple((key, partner) for key, partner in pairs),
        _DIRECTIONS[direction],
        tuple(int(i) for i in sentences.split(",") if i),
    )


def _tsv(name: str) -> list[dict[str, str]]:
    with (RESOURCES / name).open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


@cache
def readings() -> dict[str, list[Row]]:
    """The table: each text's digest, its rows."""
    found: dict[str, list[Row]] = {}
    for r in _tsv("allele_texts.tsv"):
        row = parse_row(r["about"], r["direction"], r["sentences"])
        found.setdefault(r["text"], []).append(row)
    return found


@cache
def members() -> dict[str, frozenset[tuple[str, str]]]:
    """Each annotation's id, the keys and digests of the texts the table holds for it."""
    found: dict[str, set[tuple[str, str]]] = {}
    for r in _tsv("allele_texts.tsv"):
        found.setdefault(r["annotation"], set()).add((r["key"], r["text"]))
    return {k: frozenset(v) for k, v in found.items()}


@cache
def functions() -> dict[tuple[str, str], str]:
    """PharmCAT 3.5.1's function class of an allele, by gene and name."""
    return {
        (r["gene"], r["allele"]): r["function"] for r in _tsv("allele_function.tsv")
    }


def is_star(annotation: Annotation) -> bool:
    """Whether the annotation is of a gene PharmCAT calls and is keyed by alleles, not an
    rsID, and is not about a tumour."""
    return (
        bool(annotation.pharmcat_genes)
        and not annotation.somatic
        and not re.fullmatch(r"rs\d+", annotation.variant)
    )


def _named(annotation: Annotation) -> set[str]:
    """The alleles the annotation's variant names (`CYP2D6*1, CYP2D6*4`: `*1`, `*4`); a
    name that is not an allele stays whole, so no row can match it."""
    return {
        name[name.index("*") :] if "*" in name else name
        for name in (n.strip() for n in annotation.variant.split(","))
    }


def unread(annotation: Annotation) -> bool:
    """Whether the annotation, as the file holds it, is not exactly what the table holds
    for it: one text unknown, dropped for a dose, doubled, missing, added or under another
    key, or one type its variant names with no row, and the annotation is not read, whatever
    the callers saw."""
    held = {(key, digest(text)) for key, text in annotation.texts.items()}
    return (
        len(annotation.genotypes) != len(annotation.texts)
        or held != members().get(annotation.annotation_id, frozenset())
        or not _named(annotation) <= {key for key, _ in held}
    )


def _is_key(name: str, key: str) -> bool:
    # a text for `*1xN` is about every copy number from two up
    return name == key or (key.endswith("xN") and _COPIES.sub("xN", name) == key)


def unclassified(annotation: Annotation, names: tuple[str, str]) -> bool:
    """Whether a text of the annotation speaks of function classes and one of the two
    alleles has none (unknown or uncertain function) and is not named by a text itself (a
    key): the pair is then undecided. A named allele needs no class, since its own sentence
    asks one only of its partner."""
    speaks = any(
        partner in CLASSES
        for text in annotation.texts.values()
        for row in readings().get(digest(text), ())
        for _, partner in row.about
    )
    return speaks and any(
        (annotation.gene, name) not in functions()
        and not any(_is_key(name, key) for key in annotation.texts)
        for name in names
    )


def alleles(annotation: Annotation) -> list[str]:
    """The key alleles of the rows of the annotation's texts."""
    rows = (r for text in annotation.texts.values() for r in readings()[digest(text)])
    return sorted({key for r in rows for key, _ in r.about})


def _about(gene: str, names: tuple[str, str], key: str, partner: str) -> bool:
    def fits(name: str) -> bool:
        return partner in ("*", name) or functions().get((gene, name)) == partner

    return (_is_key(names[0], key) and fits(names[1])) or (
        _is_key(names[1], key) and fits(names[0])
    )


def read_pair(annotation: Annotation, names: tuple[str, str]) -> PairReading | None:
    """The sentences of the annotation's texts that the table says are about the pair
    `names` (the two halves of PharmCAT's diplotype label), None where none is; the
    annotation's texts must not be `unread`."""
    shown: list[str] = []
    directions: list[str | None] = []
    for text in annotation.texts.values():
        sentences = split_sentences(text)
        for row in readings().get(digest(text), ()):
            if any(_about(annotation.gene, names, *pair) for pair in row.about):
                shown += [s for i in row.sentences if (s := sentences[i]) not in shown]
                directions.append(row.direction)
    if not directions:
        return None
    # what limits the whole result stands after every allele's sentence, not between them
    ordered = [s for s in shown if not _LIMITS.search(s)] + [
        s for s in shown if _LIMITS.search(s)
    ]
    return PairReading(
        " ".join(ordered), directions[0] if len(set(directions)) == 1 else None
    )
