"""ClinPGx's annotations of star alleles and HLA types, matched to the diplotype PharmCAT
reported (BR-231).

ClinPGx keys such an annotation's texts by one allele (`*5`), but a text speaks of a pair
("one copy of the *5 allele in combination with any of the *5, *6, *7, *14, or *16
allele"), so a text is never looked up by one allele. `read_pair` keeps the sentences
("Patients ... may ...") whose subject, by a closed grammar, is the person's pair, the
alleles being the two halves of PharmCAT's diplotype label:

    [carrying | with] [two copies of | one copy of | at least one copy of | one or two copies of]
    [the] ALLELE [allele] [in combination with | in addition to PARTNER], joined by `or`

PARTNER is allele names and filler words ending in `allele`; anything else (a function
class such as "a normal function allele", a donor, an age) makes the sentence apply to
nobody: the grammar would rather not read. A direction is the sentence's own: one outcome,
a `risk`, increased (`LESS` favourable) or decreased (`MORE`); two sentences that disagree
give none. What is shown is the applicable sentences and the caveats ("However, conflicting
evidence has been reported.") of their texts. All 113 texts of the 15 annotations of the
2026-12-05 release were read by eye (BR-231).
"""

import re
from collections.abc import Sequence
from dataclasses import dataclass

from genokeeper.evidence.pharmgkb import LESS, MORE, Annotation

_NAME = r"(?:[A-Za-z][A-Za-z0-9-]*)?(?P<n>\*[0-9][0-9A-Za-z:]*)"
_SUBJECT = re.compile(
    rf"(?:(?:carrying|with|carry|that carry)\s+)?(?:tuberculosis and (?:with )?)?"
    r"(?:(?P<c>two copies of|one copy of|at least one copy of|one or two copies of)\s+)?"
    rf"(?:the\s+)?{_NAME}(?:\s+allele)?"
    r"(?:\s+in\s+(?:combination|addition)\s+(?:with|to)\s+(?P<p>.+))?"
)
_ALTERNATIVES = re.compile(
    r"(?<!\bone)\s+or\s+(?=(?:one copy of|two copies of|at least one copy of))"
)
_TREATED = re.compile(r"\s+who are treated with [\w/ ]+$")
_PATIENTS = re.compile(
    r"(?:However, )?[Pp]atients (?P<s>.+?) may (?:have|be at|experience) "
)
_FILLER = {"another", "a", "an", "the", "any", "of", "one", "copy", "allele", "alleles"}
_FILLER |= {"or", "and", "with"}
_RISK = re.compile(
    r"\bmay (?:have|be at|experience) (?:an? )?(?P<change>increased|decreased|higher|lower"
    r"|reduced|greater) risk\b"
)
_CHANGE = re.compile(
    r"\b(?:increased|decreased|higher|lower|reduced|greater)\b(?!\s+function)"
)
_UP = frozenset({"increased", "higher", "greater"})
_SENTENCES = re.compile(r"(?<=\.)\s+(?=[A-Z])")
_BRACKETS = re.compile(r"\([^)]*\)")
# The sentence that follows a statement and doubts it.
_CAVEAT = re.compile(r"However, (?:conflicting|contradictory|a number of)\b")


@dataclass(frozen=True)
class PairReading:
    """The sentences of ClinPGx's text that are about a pair (with their caveats, joined),
    and `LESS` or `MORE` favourable where they give one direction, else None."""

    text: str
    direction: str | None


def is_star(annotation: Annotation) -> bool:
    """Whether the annotation is of a gene PharmCAT calls and is keyed by alleles, not an
    rsID, and is not about a tumour."""
    return (
        bool(annotation.pharmcat_genes)
        and not annotation.somatic
        and not re.fullmatch(r"rs\d+", annotation.variant)
    )


def _partner(text: str) -> set[str] | None:
    """The allele names of a partner phrase, None where it holds anything else."""
    if not re.search(r"\balleles?$", text.strip()):
        return None
    words = re.findall(r"\*[0-9][0-9A-Za-z:]*|[A-Za-z]+", text.replace(",", " "))
    names = {w for w in words if w[0] == "*"}
    other = {w.lower() for w in words if w[0] != "*"}
    return names if names and other <= _FILLER else None


def _applies(subject: str, names: Sequence[str]) -> bool:
    """Whether a subject (one or more clauses) is the pair `names`."""
    for clause in _ALTERNATIVES.split(_TREATED.sub("", subject)):
        found = _SUBJECT.fullmatch(clause.strip())
        if found is None or found["n"] not in names:
            continue
        if found["c"] == "two copies of":
            if names[0] == names[1]:
                return True
        elif found["p"] is None:
            return True
        else:
            other = list(names)
            other.remove(found["n"])
            partner = _partner(found["p"])
            if partner is not None and other[0] in partner:
                return True
    return False


def _direction(sentence: str) -> str | None:
    """`LESS` or `MORE` where the sentence has one outcome and it is a risk."""
    plain = sentence.replace(", but not absent,", "")
    if len(_CHANGE.findall(plain)) != 1:
        return None
    risk = _RISK.search(plain)
    return None if risk is None else LESS if risk["change"] in _UP else MORE


def read_pair(annotation: Annotation, names: Sequence[str]) -> PairReading | None:
    """The reading of `annotation` for the pair `names` (the two halves of PharmCAT's
    diplotype label); None where no sentence is about the pair."""
    if len(names) != 2:
        return None
    shown: list[str] = []
    directions: list[str | None] = []
    for text in annotation.texts.values():
        sentences = _SENTENCES.split(text)
        about = [
            s
            for s in sentences
            if (m := _PATIENTS.match(_BRACKETS.sub("", s))) and _applies(m["s"], names)
        ]
        if not about:
            continue
        caveats = [s for s in sentences if s not in about and _CAVEAT.match(s)]
        shown += [s for s in [*about, *caveats] if s not in shown]
        directions += [_direction(_BRACKETS.sub("", s)) for s in about]
    if not shown:
        return None
    unique = set(directions)
    return PairReading(" ".join(shown), unique.pop() if len(unique) == 1 else None)
