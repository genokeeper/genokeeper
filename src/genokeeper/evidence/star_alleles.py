"""ClinPGx's annotations of star alleles and HLA types, matched to the diplotype PharmCAT
reported (BR-231, BR-258).

A text keyed by one allele (`*5`) speaks of pairs ("one copy of the *5 allele in combination
with any of the *5, *6, *7, *14, or *16 allele"), so it is never looked up by one allele. What
a text says about which pairs is not parsed: the texts are a closed set, each read by hand,
twice, the second time from the text alone, into `resources/clinpgx/allele_texts.tsv` (the
format: docs/reference.md#clinpgx-alleles). A text is found by `digest`, the first 16 hex
digits of its SHA-256, and its sentences are shown by number, so none of ClinPGx's text is
stored here. A text not in the table (a refresh changed one) is `unread`: it gives no verdict,
and never "you do not carry the HLA type". The texts of the release of 2026-12-05 without a row
are CYP2D6's and CYP2C9's, whose function classes follow activity values.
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
def members() -> dict[str, frozenset[str]]:
    """Each annotation's id, the digests of the texts the table holds for it."""
    found: dict[str, set[str]] = {}
    for r in _tsv("allele_texts.tsv"):
        found.setdefault(r["annotation"], set()).add(r["text"])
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


def unread(annotation: Annotation) -> bool:
    """Whether the annotation's texts, as the file holds them, are not exactly those the
    table holds for it: one text unknown, dropped for a dose, doubled or missing, and the
    annotation is not read, whatever the callers saw."""
    held = {digest(text) for text in annotation.texts.values()}
    return len(annotation.genotypes) != len(annotation.texts) or held != members().get(
        annotation.annotation_id, frozenset()
    )


def alleles(annotation: Annotation) -> list[str]:
    """The key alleles of the rows of the annotation's texts."""
    rows = (r for text in annotation.texts.values() for r in readings()[digest(text)])
    return sorted({key for r in rows for key, _ in r.about})


def _about(gene: str, names: tuple[str, str], key: str, partner: str) -> bool:
    def fits(name: str) -> bool:
        return partner in ("*", name) or functions().get((gene, name)) == partner

    return (names[0] == key and fits(names[1])) or (names[1] == key and fits(names[0]))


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
    return PairReading(
        " ".join(shown), directions[0] if len(set(directions)) == 1 else None
    )
