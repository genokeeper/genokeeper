"""Ancestry as a source (`AncestrySource`; slice 3f, "Admixture"). Tool `ancestry`, three
statements under ancestry, each a finding of information at validity limited, never
actionable, never flagged `exclusion`, its source level the tool and its version:

- `ancestry:similarity`: pgsc_calc's random-forest similarity to the HGDP+1kGP
  superpopulations (`pgsc.parse_similarity`), `SIMILARITY`;
- `ancestry:admixture`: fastmixture's projection on the panel's superpopulations
  (`ancestry.admixture.run_projection`), `ADMIXTURE`;
- `ancestry:neanderthal`: hmmix's archaic share (`ancestry.archaic.archaic_share`),
  `ARCHAIC` (R6);
- `ancestry:closest`: the reference groups nearest in the fine reference's principal
  components (`ancestry.closest`), gated by `calibrate.ancestry_fine`'s table: without a
  current one, or with too few of the sites genotyped, it is unassessed with the reason.

Each carries `INFORMATION_NOTE`: none of them is checked against a reference genome here.
A result missing, a step in `not_run` or in `withheld` (keyed `similarity`, `admixture`,
`neanderthal`, `closest`) leaves its statement unassessed with the reason.
"""

import json
from collections.abc import Mapping
from dataclasses import dataclass
from typing import Any

from genokeeper.ancestry.archaic import ARCHAIC_GENOME_BP, ArchaicShare
from genokeeper.ancestry.closest import MIN_GROUP, MIN_OVERLAP, NEAREST
from genokeeper.ancestry.fine_admixture import TOLERANCE, coarse_disagreements, shown
from genokeeper.calibrate.ancestry_fine import COVERAGE_MIN, AncestryFineTable
from genokeeper.prs.pgsc import PGSC_CALC_VERSION, PopSimilarity
from genokeeper.sources import INFORMATION_NOTE, Collected, Fields, Row, RunContext
from genokeeper.sources.panel import CLAIM_SCHEMA
from genokeeper.store.db import Kind, Topic, Validity
from genokeeper.typing_files import HMMIX_VERSION

ANCESTRY_TOOL = "ancestry"
FASTMIXTURE_VERSION = "1.3.0"
SIMILARITY = "similarity to the HGDP+1kGP populations, not ancestry proportions"
ADMIXTURE = (
    "proportions against the panel's superpopulations; country-level ancestry needs"
    " other panels"
)
ARCHAIC = "every non-African genome carries some; about 1–2% by this method"
CLOSEST = "genetic similarity to reference samples (AADR Human Origins), by distance in principal components"
ANCESTRY_NOTE = (
    "This describes similarity of your DNA to reference samples. It says nothing about"
    " religion, identity or nationality, and it does not change any health result."
)
TOO_FEW = (
    "a reference group with too few samples may also be close; this panel cannot tell"
)
LOW_CONFIDENCE = "closest population assigned with low confidence"
NOT_RUN = "not run"
_TOOLS = {
    "similarity": f"pgsc_calc {PGSC_CALC_VERSION}",
    "admixture": f"fastmixture {FASTMIXTURE_VERSION}",
    "neanderthal": f"hmmix {HMMIX_VERSION}",
    "closest": "plink2 2.00a5 (AADR v62 Human Origins)",
    "fine-admixture": "fastmixture 1.3.0, plink2 2.00a5 (AADR v62 Human Origins)",
}


def closest_claim(
    result: Mapping[str, Any], table: AncestryFineTable
) -> tuple[dict[str, object] | None, list[str], str | None]:
    """The claim's fields, its reasons and, when nothing can be said, why: `(None, [],
    reason)`. Only groups with `MIN_GROUP` reference individuals, or a small group the
    table named after its leave-one-out check, are ranked; a group with fewer is never the
    answer, and the statement says so."""
    genotyped = float(result["genotyped"])
    if genotyped < MIN_OVERLAP:
        return (
            None,
            [],
            (
                f"not assessed: {genotyped:.0%} of the reference's sites are genotyped in"
                f" your calls, below the {MIN_OVERLAP:.0%} needed"
            ),
        )
    groups: Mapping[str, Mapping[str, float]] = result["groups"]
    named_small = table.named_small()

    def nameable(g: str) -> bool:
        return groups[g]["n"] >= MIN_GROUP or g in named_small

    # Every group with a centre competes, nameable or not: the table measured it so.
    ranked = sorted((float(d), g) for g, d in result["distances"].items())
    spread = float(result["repeat_spread"])
    first_d, first = ranked[0]
    reasons = [CLOSEST]
    far = first_d / groups[first]["spread"] > table.outlier_scaled
    unnamed = not nameable(first)
    clear = (
        not far
        and not unnamed
        and table.clear_factor is not None
        and first not in table.gated
        and len(ranked) > 1
        and ranked[1][0] - first_d > table.clear_factor * spread
    )
    nearest: list[dict[str, object]] = [
        {
            "group": g,
            "n": int(groups[g]["n"]),
            "distance": round(d, 5),
            "spread": round(groups[g]["spread"], 5),
        }
        for d, g in [r for r in ranked if nameable(r[1])][:NEAREST]
    ]
    if not nearest:
        return None, [], "not assessed: no reference group can be named"
    if far:
        reasons.append(
            "no reference group is close: the distance to the nearest is beyond what 99%"
            " of held-out reference individuals show to their own group"
        )
        nearest = []
    elif clear:
        reasons.append(
            f"clearly closest: the gap to the second group is more than"
            f" {table.clear_factor:g} times how far a repeat of the measurement moves it"
        )
    elif unnamed:
        reasons.append(
            "a reference group with too few samples to name is as close or closer than"
            " the groups listed: they are listed, not ranked"
        )
    elif first in table.gated:
        reasons.append(
            f"not clearly closest: on held-out reference individuals, claims of {first} as"
            " clearly closest were often wrong; the nearest groups are listed, not ranked"
        )
    else:
        reasons.append("not clearly closest: the nearest groups are listed, not ranked")
    # A small group's folds could not always give it a centre, so its held-out count is not
    # shown: its leave-one-out count is, below.
    held = None if first in named_small else table.accuracy.get(first)
    if not far and held:
        reasons.append(
            f"held out, {held[0]} of the {held[1]} reference individuals of {first} had"
            " it as their nearest group"
        )
    for entry in nearest:
        if (
            entry["group"] in named_small
            and groups[str(entry["group"])]["n"] < MIN_GROUP
        ):
            v = table.small[str(entry["group"])]
            reasons.append(
                f"{entry['group']} has few reference individuals ({v['n']}): supported by"
                f" {v['right']} of {v['tested']} held-out reference individuals; not"
                " confirmed on an independent set"
            )
    if (
        not clear
        and not far
        and not unnamed
        and any(v["n"] < MIN_GROUP and g not in named_small for g, v in groups.items())
    ):
        reasons.append(TOO_FEW)
    fields: dict[str, object] = {
        "closest": nearest,
        "clearly_closest": clear,
        "no_close_group": far,
        "nearer_unnamed_group": unnamed and not far,
        "repeat_spread": round(spread, 5),
        "genotyped": round(genotyped, 4),
        "reference_sites": int(result["sites"]),
    }
    return fields, reasons, None


FINE_ADMIXTURE = (
    "genetic similarity to reference samples (AADR Human Origins), shares of merged"
    " reference groups by supervised fastmixture; each range is the 5th to 95th percentile of"
    " 100 repeats on random halves of the 1 Mb blocks, widened to the nearest 10 points"
)
NOT_DISTINGUISHED = "shares under 5% are not distinguished"


def fine_admixture_claim(
    result: Mapping[str, Any],
    closest: Mapping[str, Any] | None,
    coarse: Mapping[str, float] | None,
    table: AncestryFineTable,
) -> tuple[dict[str, object] | None, list[str], str | None]:
    """The percentages claim's fields, reasons and, when nothing can be said, why. Withheld
    when too few sites are genotyped, the person is beyond every reference group (the
    closest statement's `far` rule), the table's simulated mixtures did not hold the ranges
    to their coverage, or the coarse result disagrees with the fine shares by more than
    `TOLERANCE`; a range wider than `MAX_WIDTH` reads "present, amount uncertain"."""
    genotyped = float(result["genotyped"])
    if genotyped < MIN_OVERLAP:
        return (
            None,
            [],
            (
                f"not assessed: {genotyped:.0%} of the reference's sites are genotyped in"
                f" your calls, below the {MIN_OVERLAP:.0%} needed"
            ),
        )
    if closest is not None and closest.get("no_close_group"):
        return (
            None,
            [],
            "not assessed: no reference group is close, so shares would mislead",
        )
    if not table.range_ok:
        got, of = table.range_coverage
        return (
            None,
            [],
            (
                f"not assessed: on simulated mixtures the shown ranges held the true share"
                f" in {got} of {of} cases, below the {COVERAGE_MIN:.0%} required"
            ),
        )
    found: Mapping[str, Mapping[str, float]] = result["ranges"]
    if coarse is not None:
        bad = coarse_disagreements(found, coarse)
        if bad:
            return (
                None,
                [],
                (
                    "not assessed: the coarse result disagrees with the fine shares for "
                    + ", ".join(bad)
                    + f" by more than {TOLERANCE * 100:g} points"
                ),
            )
    fields = shown(found)
    return fields, [FINE_ADMIXTURE, NOT_DISTINGUISHED, ANCESTRY_NOTE], None


@dataclass(frozen=True)
class AncestrySource:
    """The run's similarity, admixture proportions and archaic share (each None when it
    has none), why a step was not run, and the calibration's withholding reasons."""

    similarity: PopSimilarity | None
    admixture: Mapping[str, float] | None
    archaic: ArchaicShare | None
    not_run: Mapping[str, str]
    withheld: Mapping[str, str]
    tool: str = ANCESTRY_TOOL
    closest: Mapping[str, Any] | None = None
    fine_admixture: Mapping[str, Any] | None = None
    fine_table: AncestryFineTable | None = None

    def _closest(self) -> tuple[dict[str, object] | None, list[str], str | None]:
        """The closest statement's fields, reasons and why it is unassessed."""
        if self.closest is None:
            return None, [], None
        if self.fine_table is None:
            return None, [], "no current ancestry_fine table: run genokeeper calibrate"
        return closest_claim(self.closest, self.fine_table)

    def _fine(self) -> tuple[dict[str, object] | None, list[str], str | None]:
        """The percentages statement's fields, reasons and why it is unassessed."""
        if self.fine_admixture is None:
            return None, [], None
        if self.fine_table is None:
            return None, [], "no current ancestry_fine table: run genokeeper calibrate"
        closest = self._closest()[0] if self.closest is not None else None
        return fine_admixture_claim(
            self.fine_admixture, closest, self.admixture, self.fine_table
        )

    def _results(self) -> dict[str, tuple[dict[str, object] | None, list[str]]]:
        """Per statement: its claim's own fields (None without a result) and its
        reasons."""
        sim, admix, arch = self.similarity, self.admixture, self.archaic
        closest_fields, closest_reasons, _ = self._closest()
        fine_fields, fine_reasons, _ = self._fine()
        return {
            "similarity": (
                None
                if sim is None
                else {
                    "population": sim.population,
                    "low_confidence": sim.low_confidence,
                    "probabilities": sim.probabilities,
                },
                [SIMILARITY]
                + ([LOW_CONFIDENCE] if sim is not None and sim.low_confidence else []),
            ),
            "admixture": (
                None if admix is None else {"proportions": dict(admix)},
                [ADMIXTURE],
            ),
            "neanderthal": (
                None
                if arch is None
                else {
                    "neanderthal_bp": arch.neanderthal_bp,
                    "denisovan_bp": arch.denisovan_bp,
                    "share": arch.share,
                    "genome_bp": ARCHAIC_GENOME_BP,
                },
                [ARCHAIC],
            ),
            "closest": (closest_fields, closest_reasons),
            "fine-admixture": (fine_fields, fine_reasons),
        }

    def collect(self, ctx: RunContext) -> Collected:
        """The three statements."""
        rows: list[Row] = []
        for name, (fields, reasons) in self._results().items():
            kind, reason = (
                Kind.FINDING,
                "; ".join([*reasons, INFORMATION_NOTE, ANCESTRY_NOTE]),
            )
            if name in self.not_run:
                kind, reason = Kind.UNASSESSED, self.not_run[name]
            elif name in self.withheld:
                kind, reason = Kind.UNASSESSED, self.withheld[name]
            elif name == "closest" and self._closest()[2] is not None:
                kind, reason = Kind.UNASSESSED, str(self._closest()[2])
            elif name == "fine-admixture" and self._fine()[2] is not None:
                kind, reason = Kind.UNASSESSED, str(self._fine()[2])
            elif fields is None:
                kind, reason = Kind.UNASSESSED, NOT_RUN
            claim = {
                "schema": CLAIM_SCHEMA,
                "type": f"ancestry_{name.replace('-', '_')}",
                **(fields if kind is Kind.FINDING and fields is not None else {}),
            }
            statement: Fields = {
                "run_id": ctx.run_id,
                "statement_id": f"{ANCESTRY_TOOL}:{name}",
                "kind": str(kind),
                "vid": None,
                "gene": None,
                "claim": json.dumps(claim, ensure_ascii=False),
                "validity": str(Validity.LIMITED),
                "source_level": _TOOLS[name],
                "reason": reason,
                "effect": None,
                "actionable": False,
                "topic": str(Topic.ANCESTRY),
                "source": ANCESTRY_TOOL,
                "source_id": name,
                "source_version": _TOOLS[name],
                "points": None,
                "exclusion": False,
            }
            rows.append(Row(None, None, statement, fields))
        return Collected(
            tool=self.tool, rows=rows, extra={}, input_rows=len(rows), dropped={}
        )
