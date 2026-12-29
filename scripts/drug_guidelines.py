"""Write `src/genokeeper/resources/clinpgx/guidelines.tsv` from the pinned PharmCAT image.

Usage: uv run python scripts/drug_guidelines.py

PharmCAT carries every CPIC, DPWG and FDA text on a medicine with the gene results it is
for, and says of each whether it asks for another dose, another medicine or gives other
advice. The table keeps those answers and no text. It is read again when the pin moves;
`tests/test_guidelines.py` compares it with the image where Docker has it."""

import io
import json
import re
import subprocess
import zipfile
from pathlib import Path
from typing import Any

from genokeeper.containers import IMAGES
from genokeeper.guidelines import CHANGE_ONLY, TABLE, Asks
from genokeeper.pgx.pharmcat import PHARMCAT_GENES

MEMBER = "org/pharmgkb/pharmcat/reporter/prescribing_guidance.json"
HEADER = """\
# What each guideline in PharmCAT 3.5.1 asks for by gene result, without its text (scripts/drug_guidelines.py).
# asks: change (another dose or medicine), advice (neither, but other guidance), silent (it gives no recommendation), none (no change). Of the FDA's only the changes.
# result: every gene the guideline uses with PharmCAT's own word for its result; a pair of alleles stands sorted.
# By hand: ivacaftor at a CFTR without a variant it works on is advice, where PharmCAT flags a change: it is only for people with cystic fibrosis who carry one.
# Adapted from ClinPGx (https://www.clinpgx.org), CC BY-SA 4.0; the CPIC content is CC0 1.0.
source\tasks\tresult\tmedicines
"""
# The answers that are not PharmCAT's own, each with its reason in the header.
BY_HAND = {("CPIC", "CFTR=ivacaftor non-responsive in CF patients", "ivacaftor"): Asks.ADVICE}  # fmt: skip
# PharmCAT flags nothing both where a text keeps the dose and where it gives no answer.
_SILENT = re.compile("no recommendation|not provide a recommendation|not a valid input", re.IGNORECASE)  # fmt: skip


def pinned() -> dict[str, Any] | None:
    """The image's guidance; None where Docker or the image is not here."""
    copy = ["docker", "run", "--rm", "--network", "none", "--pull", "never", "--entrypoint", "cat"]  # fmt: skip
    try:
        done = subprocess.run([*copy, IMAGES["pharmcat"], "/pharmcat/pharmcat.jar"], check=False, capture_output=True, timeout=120)  # fmt: skip
    except OSError, subprocess.TimeoutExpired:
        return None
    if done.returncode:
        return None
    return json.loads(zipfile.ZipFile(io.BytesIO(done.stdout)).read(MEMBER))


def _result(value: str | dict[str, float]) -> str:
    if isinstance(value, str):
        return value
    return "/".join(sorted(a for a, n in value.items() for _ in range(int(n))))


def table(guidance: dict[str, Any]) -> str:
    asked: dict[tuple[str, str, str], Asks] = {}
    # Of two groups of patients, the one that the text answers.
    order = [Asks.CHANGE, Asks.ADVICE, Asks.NONE, Asks.SILENT]
    for entry in guidance["guidelines"]:
        source = entry["guideline"]["source"]
        for told in entry["recommendations"]:
            said = (
                f"{(told['classification'] or {}).get('term')} {told['text']['html']}"
            )
            other = Asks.SILENT if _SILENT.search(said) else Asks.NONE
            other = Asks.ADVICE if told["otherPrescribingGuidance"] else other
            new = told["dosingInformation"] or told["alternateDrugAvailable"]
            asks = Asks.CHANGE if new else other
            if source in CHANGE_ONLY and asks is not Asks.CHANGE:
                continue
            for key in told["lookupKey"]:
                genes = sorted(key.keys() & PHARMCAT_GENES)
                result = ";".join(f"{gene}={_result(key[gene])}" for gene in genes)
                for drug in told["relatedChemicals"] if genes else ():
                    at = (source, result, drug["name"].lower())
                    asked[at] = min(asks, asked.get(at, asks), key=order.index)
    assert BY_HAND.keys() <= asked.keys()
    asked |= BY_HAND
    # An FDA text on a gene that a guideline on the medicine goes by adds nothing.
    by = {
        (drug, part.split("=")[0])
        for source, result, drug in asked
        if source not in CHANGE_ONLY
        for part in result.split(";")
    }
    asked = {
        (source, result, drug): asks
        for (source, result, drug), asks in asked.items()
        if source not in CHANGE_ONLY
        or not any((drug, part.split("=")[0]) in by for part in result.split(";"))
    }
    rows: dict[tuple[str, str, str], list[str]] = {}
    for (source, result, drug), asks in sorted(asked.items()):
        rows.setdefault((source, str(asks), result), []).append(drug)
    lines = ["\t".join((*row, "; ".join(drugs))) for row, drugs in sorted(rows.items())]
    return HEADER + "\n".join(lines) + "\n"


if __name__ == "__main__":
    guidance = pinned()
    if guidance is None:
        raise SystemExit("the pinned PharmCAT image is not here")
    Path(str(TABLE)).write_text(table(guidance), encoding="utf-8")
