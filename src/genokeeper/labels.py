"""Three labels of a statement, computed from its query shape and stored nowhere, so that an
older run has them too: `audience`, whom a finding is for; `typical`, the usual result by
its source's words, which the dashboard folds (known only for a drug gene, a repeat and APOE; false
elsewhere says nothing); `sensitive`, a topic a reader may not want to meet unasked
(`resources/sensitive.tsv`). The query and the dashboard both take them from here.

`sensitive` is a convenience for whoever shows the result, not a control: the statement is
printed in full beside it. It goes by the disease the claim names, so that a result a doctor
can act on stays in view beside it. What such a record says of the topic is taken out of it
by `aside`, the one place that says what may be shown of a record while the topic is closed."""

import re
import unicodedata
from enum import StrEnum
from functools import cache
from importlib.resources import files
from typing import Any

from genokeeper import guidelines
from genokeeper.evidence.clinvar import (
    BOTH_COPIES_NOTE,
    DOMINANT_NOTE,
    ENOUGH_NOTE,
    HEMIZYGOUS_REASON,
    INHERITANCE_REASON,
    MAY_NOT_LOSE_NOTE,
    NOT_RULED_OUT_NOTE,
    ONE_COPY_NOTE,
    PASSED_NOTE,
    X_LINKED_NOTE,
    parse_clnsig,
)
from genokeeper.phasing import IN_TRANS_REASON
from genokeeper.repeats.loci import RepeatClass
from genokeeper.sources.promote import COMPOUND_HET_REASON
from genokeeper.sources.repeats import REPEATS_TOOL, SECOND_UNSETTLED
from genokeeper.store.db import Kind, Topic

SENSITIVE_FILE = "sensitive.tsv"
# A typical result: each `; `-joined part of a PharmCAT phenotype is CPIC's standard term
# for a typical gene (an HLA allele's "negative"), or a repeat's class is `RepeatClass.NORMAL`.
_TYPICAL = re.compile(
    r"(\*\S+ )?(Normal( Metabolizer| Function)?|negative"
    r"|normal risk of aminoglycoside-induced hearing loss)"
)
# CPIC's terms for a gene with no variant of note, and `<drugs> response` for one CPIC gives
# no phenotype (VKORC1), typical only at a reference diplotype: beside a variant they are not.
_TYPICAL_AT_REFERENCE = re.compile(
    r"Uncertain Susceptibility|ivacaftor non-responsive in CF patients|.+ response"
)
_REFERENCE_ALLELE = re.compile(r"Reference|\*1|rs\d+ reference \(\w+\)")
# ClinVar's condition names that name no disease, as read: `_` a space.
_NO_DISEASE = re.compile(
    r"|not provided|not specified|see cases|none provided|not applicable"
    r"|inborn genetic diseases|\S+[- ](related|associated) (disorder|condition)s?",
    re.IGNORECASE,
)
# What parts the names of a claim or of DOMINANT_NOTE, a reason's parts and sentences.
_BETWEEN = re.compile(r"(\|| / |; |\n|(?<=[.!?])\s+)")
# The signs a text may write in more than one way: the hyphens and dashes, the apostrophe.
_PLAIN = str.maketrans(dict.fromkeys("‐‑‒–—−", "-") | {"’": "'"})
# The reasons that hold names of diseases, in the order they are looked for: each keeps the
# names that may be shown (after the first two DOMINANT_NOTE says how many more).
_NAMING = {
    template: re.compile(
        re.escape(template).replace(re.escape("{}"), r"(.*?)( and \d+ more)?")
        + r"(?=; |$)"
    )
    for template in (
        DOMINANT_NOTE,
        NOT_RULED_OUT_NOTE,
        MAY_NOT_LOSE_NOTE,
        ENOUGH_NOTE,
        ONE_COPY_NOTE,
        BOTH_COPIES_NOTE,
        PASSED_NOTE,
    )
}
# APOE's commonest genotype, which a little over half of people have.
_APOE_TYPICAL = "ε3/ε3"


class Audience(StrEnum):
    DOCTOR = "doctor"
    PRESCRIBER = "prescriber"
    FAMILY = "family"
    INTEREST = "interest"
    TYPICAL = "typical"


@cache
def _listed() -> dict[str, frozenset[str]]:
    """The packaged list's values by kind."""
    text = files("genokeeper").joinpath("resources", SENSITIVE_FILE).read_text("utf-8")
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    rows = [line.split("\t") for line in lines[1:]]
    return {
        kind: frozenset(value for k, value, _disease in rows if k == kind)
        for kind in ("site", "gene", "repeat", "condition", "other")
    }


def _typical(statement: dict[str, Any], claim: dict[str, Any]) -> bool:
    call = statement["gene_call"] or {}
    if statement["kind"] not in (Kind.FINDING, Kind.NON_FINDING):
        return False
    if claim.get("type") == "repeat_expansion":
        return claim.get("class") == RepeatClass.NORMAL
    if claim.get("type") == "apoe_diplotype":
        return claim.get("diplotype") == _APOE_TYPICAL
    phenotype = call.get("phenotype")
    if claim.get("type") != "pharmcat_gene" or phenotype is None:
        return False
    alleles = (call.get("diplotype") or "").split("/")
    reference = all(_REFERENCE_ALLELE.fullmatch(a) for a in alleles)
    if reference and _TYPICAL_AT_REFERENCE.fullmatch(phenotype):
        return True
    if not all(_TYPICAL.fullmatch(part) for part in phenotype.split("; ")):
        return False
    # What a guideline asks for comes before the term: a normal CYP3A5 needs more tacrolimus.
    asked = guidelines.of_gene(statement["gene"], call, claim)
    return guidelines.Asks.CHANGE not in asked


@cache
def _any(kind: str) -> re.Pattern[str]:
    return re.compile("|".join(sorted(_listed()[kind], key=len, reverse=True)))


def on_topic(text: str) -> bool:
    """Whether a text names a disease of the listed topic: the one question asked of a name, a
    list, a note or a sentence. The names of other diseases that hold the same words are taken
    out first, so a name is answered the same whatever stands around it."""
    said = " ".join(unicodedata.normalize("NFKC", text).replace("_", " ").split())
    said = said.lower().translate(_PLAIN)
    return bool(_any("condition").search(_any("other").sub("·", said)))


def diseases(claim: dict[str, Any]) -> list[str]:
    """The diseases a claim names, as read, without the names that name none."""
    # ClinVar separates the diseases of a record with `|`, MITOMAP with ` / `.
    read = (claim.get("condition") or "").replace("_", " ")
    named = re.split(r"\|| / ", read)
    return [part for part in named if not _NO_DISEASE.fullmatch(part)]


def copies_mean(finding: dict[str, Any]) -> str | None:
    """What the copies of a ClinVar finding usually mean, as `grade_clinvar` and the promotion
    of a pair placed it (a key of the page's `sheet_means`); None where they say nothing: no
    disease-causing or risk class, a medicine's row, a mitochondrial variant."""
    claim, topic = finding["claim"] or {}, finding["topic"]
    dosage = (finding["genotype"] or {}).get("dosage")
    if (
        claim.get("type") != "clinvar_germline"
        or topic not in (Topic.RISKS, Topic.CARRIER)
        or dosage not in ("1", "2")
        or (finding["gene"] or "").startswith("MT-")
    ):
        return None
    cls = parse_clnsig(claim.get("classification") or "").cls
    if cls == "risk":
        return "raises_risk"
    if cls != "pathogenic":
        return None
    reason = finding["validity"]["reason"] or ""
    if HEMIZYGOUS_REASON in reason:
        return "only_copy"
    if dosage == "2":
        return "both"
    if IN_TRANS_REASON in reason:
        return "pair"
    if COMPOUND_HET_REASON in reason:
        return "pair_unknown"
    if INHERITANCE_REASON in reason:
        return "unknown"
    if X_LINKED_NOTE in reason:
        return "x_linked"
    if topic == Topic.RISKS:
        return "one_enough"
    return "carrier_or_ill" if DOMINANT_NOTE.split("{}")[0] in reason else "carrier"


def named_conditions(claim: dict[str, Any]) -> str:
    """Every disease a claim names, `|`-separated: its `condition`, then on a row about one
    copy those that need two (`sources.panel.TWO_COPIES`)."""
    both = (claim.get("condition"), claim.get("two_copies_condition"))
    return "|".join(filter(None, both))


def sensitive(
    gene: str | None, source: str | None, claim: dict[str, Any], rsid: str | None
) -> bool:
    """Whether a statement on `gene` from `source`, at `rsid`, is about the listed topic."""
    listed = _listed()
    if rsid in listed["site"]:
        return True
    if gene in listed["repeat"] and source == REPEATS_TOOL:
        return True
    named = diseases({"condition": named_conditions(claim)})
    about = [on_topic(part) for part in named]
    if gene in listed["gene"]:
        return not named or any(about)
    return bool(named) and all(about)


def text_aside(text: str) -> str | None:
    """A text without what it says of the topic: the names of a list, the parts of a reason and
    the sentences that are on it. A reason that names diseases (`_NAMING`) keeps the others, or
    goes when it has none. None when nothing is left."""
    if not on_topic(text):
        return text
    for template, form in _NAMING.items():

        def note(found: re.Match[str], template: str = template) -> str:
            kept = text_aside(found[1])
            return template.format(kept + (found[2] or "")) if kept else ""

        text = form.sub(note, text)
    parts = _BETWEEN.split(text)
    # Every second one is what parts the names around it.
    kept = [i for i in range(0, len(parts), 2) if parts[i] and not on_topic(parts[i])]
    return "".join((parts[i - 1] if n else "") + parts[i] for n, i in enumerate(kept)) or None  # fmt: skip


def value_aside(value: Any) -> Any:
    """`text_aside` of every text a stored value holds, at any depth, so that a field nobody
    thought of is asked too; a list loses the texts that have nothing left."""
    if isinstance(value, str):
        return text_aside(value)
    if isinstance(value, dict):
        return {key: value_aside(held) for key, held in value.items()}
    if isinstance(value, list):
        shown = [(held, value_aside(held)) for held in value]
        return [new for held, new in shown if new is not None or held is None]
    return value


def aside(finding: dict[str, Any]) -> dict[str, Any]:
    """The finding as it may be shown while the topic is closed: without the topic's diseases
    in any of its texts. A finding wholly on the topic (`sensitive`) is not shown at all then,
    so it is returned as it is."""
    return finding if finding["sensitive"] else value_aside(finding)


def own_condition(finding: dict[str, Any]) -> bool:
    """Whether a finding is about the person's own condition: one under risks (an expanded
    dominant repeat, no SMN1 copy, both alleles of a recessive repeat), or a repeat whose
    second allele is not settled, which may be. Never a word about carrying."""
    reason = finding["validity"]["reason"] or ""
    return finding["topic"] == Topic.RISKS or SECOND_UNSETTLED in reason


def _audience(
    statement: dict[str, Any], claim: dict[str, Any], typical: bool
) -> Audience | None:
    """Whom a finding is for, by the first rule that fits; None for any other kind."""
    if statement["kind"] != Kind.FINDING:
        return None
    if typical:
        return Audience.TYPICAL
    if statement["topic"] == Topic.DRUGS:
        # Below level 1 ClinPGx's text often describes the commonest genotype.
        level = statement["validity"]["source_level"] or ""
        note = claim.get("type") == "pharmgkb_clinical_annotation"
        first = level.startswith("ClinPGx level 1")
        return Audience.INTEREST if note and not first else Audience.PRESCRIBER
    # A score and a single research association place nobody among the ill.
    research = claim.get("type") in ("pgs", "gwas_association")
    if own_condition(statement) and not research:
        return Audience.DOCTOR
    return Audience.FAMILY if statement["topic"] == Topic.CARRIER else Audience.INTEREST


def labels(statement: dict[str, Any]) -> dict[str, Any]:
    """The labels of a statement in `genokeeper.query`'s shape."""
    claim = statement["claim"] if isinstance(statement["claim"], dict) else {}
    typical = _typical(statement, claim)
    # Only on a disputed claim whose reason names the topic, also where the record's own
    # diseases do not (GLE1: ClinGen's bad rating there is of ALS).
    told = claim.get("disputed") or ""
    named = {"disputed_sensitive": True} if text_aside(told) != told and told else {}
    return {
        "audience": _audience(statement, claim, typical),
        "typical": typical,
        "sensitive": sensitive(
            statement["gene"],
            statement["sources"][0]["source"],
            claim,
            statement["marker"]["rsid"],
        ),
        **named,
    }
