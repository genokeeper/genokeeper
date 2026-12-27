"""Three labels of a statement, computed from its query shape and stored nowhere, so that an
older run has them too: `audience`, whom a finding is for; `typical`, a result most people
have, which the dashboard folds; `sensitive`, a topic a reader may not want to meet unasked
(`resources/sensitive.tsv`). The query and the dashboard both take them from here.

`sensitive` is a convenience for whoever shows the result, not a control: the statement is
printed in full beside it."""

import re
from enum import StrEnum
from functools import cache
from importlib.resources import files
from typing import Any

from genokeeper.repeats.loci import RepeatClass
from genokeeper.sources.repeats import REPEATS_TOOL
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
_NO_CONDITION = frozenset({"", "not provided", "not specified"})


class Audience(StrEnum):
    DOCTOR = "doctor"
    PRESCRIBER = "prescriber"
    FAMILY = "family"
    INTEREST = "interest"
    TYPICAL = "typical"


@cache
def _listed() -> dict[str, frozenset[str]]:
    """The packaged list's values by kind: `gene`, `repeat` and `condition`."""
    text = files("genokeeper").joinpath("resources", SENSITIVE_FILE).read_text("utf-8")
    lines = [line for line in text.splitlines() if not line.startswith("#")]
    rows = [line.split("\t") for line in lines[1:]]
    return {
        kind: frozenset(value for k, value, _disease in rows if k == kind)
        for kind in ("gene", "repeat", "condition")
    }


def _typical(claim: dict[str, Any], call: dict[str, Any]) -> bool:
    if claim.get("type") == "repeat_expansion":
        return claim.get("class") == RepeatClass.NORMAL
    phenotype = call.get("phenotype")
    if claim.get("type") != "pharmcat_gene" or phenotype is None:
        return False
    if all(_TYPICAL.fullmatch(part) for part in phenotype.split("; ")):
        return True
    alleles = (call.get("diplotype") or "").split("/")
    reference = all(_REFERENCE_ALLELE.fullmatch(a) for a in alleles)
    return reference and _TYPICAL_AT_REFERENCE.fullmatch(phenotype) is not None


def _sensitive(statement: dict[str, Any], claim: dict[str, Any]) -> bool:
    listed, gene = _listed(), statement["gene"]
    if gene in listed["gene"]:
        return True
    if gene in listed["repeat"] and statement["sources"][0]["source"] == REPEATS_TOOL:
        return True
    named = (claim.get("condition") or "").lower().replace("_", " ").split("|")
    named = [part for part in named if part not in _NO_CONDITION]
    return bool(named) and all(
        any(word in part for word in listed["condition"]) for part in named
    )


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
    if statement["topic"] == Topic.CARRIER:
        return Audience.FAMILY
    if statement["topic"] == Topic.RISKS and claim.get("type") != "pgs":
        return Audience.DOCTOR
    return Audience.INTEREST


def labels(statement: dict[str, Any]) -> dict[str, Any]:
    """The labels of a statement in `genokeeper.query`'s shape."""
    claim = statement["claim"] if isinstance(statement["claim"], dict) else {}
    typical = _typical(claim, statement["gene_call"] or {})
    return {
        "audience": _audience(statement, claim, typical),
        "typical": typical,
        "sensitive": _sensitive(statement, claim),
    }
