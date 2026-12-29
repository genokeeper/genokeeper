"""ClinPGx's annotations keyed by a star allele or an HLA type, matched to the diplotype
PharmCAT reported through a table of texts read by hand (`evidence.star_alleles`,
`sources.pharmgkb`, BR-231, BR-258).

The table is keyed by the hash of a text. These tests give it invented texts, so that no
ClinPGx text is committed; `clinpgx_star_texts.tsv` holds only the hashes of the pinned
release (2026-12-05) and says which of its texts the table has no entry for.
"""

import csv
import json
import re
import shutil
import subprocess
from dataclasses import replace
from pathlib import Path

import pytest
from fixtures.pharmgkb_mini import Ann
from test_pharmgkb import _context, _download

from genokeeper.evidence import star_alleles
from genokeeper.evidence.pgx import cpic_actionable, load_cpic_levels
from genokeeper.evidence.pharmgkb import (
    LESS,
    MORE,
    Annotation,
    read_clinical_annotations,
)
from genokeeper.evidence.star_alleles import (
    digest,
    is_star,
    parse_row,
    read_pair,
    readings,
    unread,
)
from genokeeper.pgx.hla import hla_outside
from genokeeper.pgx.outside import OutsideCall
from genokeeper.pgx.pharmcat import GeneResult
from genokeeper.pipeline import check_calls
from genokeeper.query import Filters, query, unassessed_reason
from genokeeper.sources import Collected, write_collected
from genokeeper.sources.pharmgkb import (
    ALLELE_NO_CLASS,
    HLA_CALLERS_DIFFER,
    NO_DIPLOTYPE,
    NO_PAIR_TEXT,
    NO_TEXT,
    NOT_CARRIED,
    NOT_CONCLUDED,
    PAIR_NO_DIRECTION,
    TEXT_NOT_READ,
    PharmGkbSource,
)
from genokeeper.store.db import Kind, connect, start_run, transaction
from genokeeper.store.writer import StoreWriter

CAVEAT = "However, conflicting evidence has been reported."
OTHER = "Other genetic factors may also matter."


def _text(*sentences: str) -> str:
    return " ".join([*sentences, OTHER])


# Invented sentences, one per kind of reading.
CARRIER = _text(
    "Patients with one or two copies of the HLA-B*99:01 allele may have an increased risk"
    " of rash as compared to patients with no HLA-B*99:01 alleles.",
    CAVEAT,
)
PAIR = _text(
    "Patients with one copy of the NAT2*5 allele in combination with the *6 allele may have"
    " an increased risk of rash as compared to patients with the *4 allele.",
    CAVEAT,
)
HANDLING = _text(
    "Patients with the CYP2C19*1 allele in combination with another normal function allele"
    " may have increased clearance of the drug as compared to patients with two no function"
    " alleles.",
    CAVEAT,
)
# A text for every copy number from two up of an allele, as ClinPGx writes CYP2D6's.
COPIES = _text(
    "Patients with the CYP2D6*1xN allele in combination with a normal function allele may"
    " have increased clearance of the drug as compared to patients with two normal function"
    " alleles."
)
# A text that names an allele of unknown function itself, and asks a class of its partner.
NAMED = _text(
    "Patients with the CYP2B6*22 allele in combination with a normal function allele may"
    " have decreased clearance of the drug as compared to patients with two normal function"
    " alleles."
)
LOWER = _text("Patients with the NAT2*5 allele may have a decreased risk of rash.")
# One annotation of three HLA types, as ClinPGx writes sulfamethoxazole/trimethoprim.
TYPES = {
    t: _text(
        f"Patients with one or two copies of the HLA-B*99:0{t} allele may have an increased"
        f" risk of rash as compared to patients with no HLA-B*99:0{t} alleles."
    )
    for t in "123"
}
# The annotation each invented text belongs to, in the invented table.
IDS = {PAIR: "7", CARRIER: "8", HANDLING: "9", LOWER: "11", COPIES: "13", NAMED: "14"}


def _ann(
    gene: str, key: str, text: str, category: str = "Toxicity", id: str = ""
) -> Ann:
    id = id or IDS.get(text, "7")
    return Ann(id, f"{gene}{key}", gene, "2A", (key,), category=category, texts=(text,))


def _types(*rows: tuple[str, str]) -> Ann:
    """The three-type annotation as the file holds it: a row (key, text) each, and its
    variant naming the three types."""
    return Ann(
        "12",
        "HLA-B*99:01, HLA-B*99:02, HLA-B*99:03",
        "HLA-B",
        "2A",
        tuple(k for k, _ in rows),
        category="Toxicity",
        texts=tuple(t for _, t in rows),
    )


def _read(ann: Ann, tmp_path: Path) -> Annotation:
    (read,) = read_clinical_annotations(_download(tmp_path, [ann])).annotations
    return read


@pytest.fixture(autouse=True)
def table(monkeypatch: pytest.MonkeyPatch) -> None:
    """A table with a row for each invented text, and CYP2C19's functions."""
    found = {
        digest(CARRIER): [parse_row("*99:01+*", "less", "0,1")],
        digest(PAIR): [parse_row("*5+*6;*5+*5", "less", "0,1")],
        digest(HANDLING): [parse_row("*1+normal", "none", "0,1")],
        digest(LOWER): [parse_row("*5+*6", "more", "0")],
        digest(COPIES): [parse_row("*1xN+normal", "none", "0")],
        digest(NAMED): [parse_row("*22+normal", "none", "0")],
    }
    found |= {
        digest(t): [parse_row(f"*99:0{k}+*", "less", "0")] for k, t in TYPES.items()
    }
    members = {
        "7": {("*5", digest(PAIR))},
        "8": {("*99:01", digest(CARRIER))},
        "9": {("*1", digest(HANDLING))},
        "10": {("*5", digest(PAIR)), ("*4", digest(LOWER))},
        "11": {("*5", digest(LOWER))},
        "13": {("*1xN", digest(COPIES))},
        "14": {("*22", digest(NAMED))},
        "12": {(f"*99:0{k}", digest(t)) for k, t in TYPES.items()},
    }
    monkeypatch.setattr(star_alleles, "readings", lambda: found)
    monkeypatch.setattr(star_alleles, "members", lambda: members)
    monkeypatch.setattr(
        star_alleles,
        "functions",
        lambda: {
            ("CYP2C19", "*1"): "normal",
            ("CYP2C19", "*2"): "no",
            ("CYP2D6", "*1"): "normal",
            ("CYP2D6", "*1x2"): "increased",
            ("CYP2D6", "*1x≥3"): "increased",
            ("CYP2B6", "*1"): "normal",  # *22 has no class
        },
    )


# --- the table's rows ------------------------------------------------------------------


@pytest.mark.parametrize(
    ("names", "matched"),
    [
        (("*5", "*6"), True),
        (("*6", "*5"), True),  # the order of a diplotype is not the sentence's
        (("*5", "*5"), True),  # two copies
        (("*5", "*4"), False),  # *4 is not *5's partner here
        (("*6", "*6"), False),
    ],
)
def test_a_row_names_the_pairs_its_sentence_is_about(
    tmp_path: Path, names: tuple[str, str], matched: bool
) -> None:
    reading = read_pair(_read(_ann("NAT2", "*5", PAIR), tmp_path), names)
    assert (reading is not None) is matched
    if reading is not None:
        assert reading.direction == LESS
        assert reading.text.endswith(CAVEAT) and OTHER not in reading.text


@pytest.mark.parametrize(
    ("names", "matched"),
    [
        (("*99:01", "*35:08"), True),  # one copy, either order
        (("*35:08", "*99:01"), True),
        (("*99:01", "*99:01"), True),
        (("*35:08", "*38:01"), False),
    ],
)
def test_one_or_two_copies_of_an_hla_type_is_any_pair_that_holds_it(
    tmp_path: Path, names: tuple[str, str], matched: bool
) -> None:
    read = _read(_ann("HLA-B", "*99:01", CARRIER), tmp_path)
    assert (read_pair(read, names) is not None) is matched


@pytest.mark.parametrize(
    ("names", "matched"),
    [
        (("*1", "*1"), True),  # *1 is a normal function allele
        (("*1", "*2"), False),  # *2 has no function
        (("*1", "*17"), False),  # an allele with no function entry is not read
    ],
)
def test_a_function_class_is_read_from_the_functions_of_the_alleles(
    tmp_path: Path, names: tuple[str, str], matched: bool
) -> None:
    read = _read(_ann("CYP2C19", "*1", HANDLING, "Metabolism/PK"), tmp_path)
    reading = read_pair(read, names)
    assert (reading is not None) is matched
    if reading is not None:
        assert reading.direction is None and "increased clearance" in reading.text


def test_rows_that_disagree_give_no_direction_and_both_sentences(
    tmp_path: Path,
) -> None:
    ann = Ann("10", "NAT2*5", "NAT2", "2A", ("*5", "*4"), texts=(PAIR, LOWER))
    reading = read_pair(_read(ann, tmp_path), ("*5", "*6"))
    assert reading is not None and reading.direction is None
    assert "increased risk" in reading.text and "decreased risk" in reading.text


def test_a_text_that_is_not_in_the_table_is_unread(tmp_path: Path) -> None:
    changed = CARRIER.replace("increased", "greatly increased")
    assert unread(_read(_ann("HLA-B", "*99:01", changed, id="8"), tmp_path))
    assert not unread(_read(_ann("HLA-B", "*99:01", CARRIER), tmp_path))


def test_a_known_text_under_a_new_key_or_a_type_with_no_row_is_unread(
    tmp_path: Path,
) -> None:
    """L1 of the delta review of PR 214: the keys and the variant are held to the table
    too, so a carrier of a type the table has no row for is never 'not carried'."""
    rows = [(f"*99:0{k}", t) for k, t in TYPES.items()]
    assert not unread(_read(_types(*rows), tmp_path))
    first = TYPES["1"]
    assert unread(_read(_types(*rows[:2], ("*99:04", first)), tmp_path))  # a new key
    named = replace(_types(*rows), variant="HLA-B*99:01, HLA-B*99:02, HLA-B*99:04")
    assert unread(_read(named, tmp_path))  # a type named, no row


def test_a_dose_gives_the_same_reason_whether_it_takes_one_text_or_all(
    tmp_path: Path,
) -> None:
    """L3: the reason of an annotation whose only text, or one of three, speaks of a dose."""
    dose = (
        "Patients given a dose of 5 mg per kg of the drug may have an increased risk."
    )
    one = _types(("*99:01", dose))
    some = _types(("*99:01", TYPES["1"]), ("*99:02", TYPES["2"]), ("*99:03", dose))
    for ann in (one, some):
        s = _statement(
            tmp_path,
            ann,
            _result("HLA-B", "*38:01/*07:02", "*15:02 negative"),
            _hla("*38:01/*07:02", "*38:01/*07:02"),
        )
        assert TEXT_NOT_READ in str(s["reason"]) and NO_TEXT not in str(s["reason"])


def test_keys_of_star_alleles_are_kept_as_written(tmp_path: Path) -> None:
    """Sorting a key's characters, as for `AG`, would turn *10 into *01 and make *12 and
    *21 one key."""
    ann = Ann(
        "1",
        "NAT2*12",
        "NAT2",
        "2A",
        ("*10", "*12", "*21", "*13:01"),
        category="Toxicity",
    )
    assert set(_read(ann, tmp_path).genotypes) == {"*10", "*12", "*21", "*13:01"}


def test_which_annotations_are_keyed_by_alleles(tmp_path: Path) -> None:
    download = _download(
        tmp_path,
        [
            _ann("NAT2", "*5", PAIR),
            Ann("2", "rs1", "NAT2", "2A"),
            Ann("3", "CYP2A6*1, CYP2A6*2", "CYP2A6", "2A", ("*1/*1",)),
        ],
    )
    read = read_clinical_annotations(download).annotations
    assert [is_star(a) for a in read] == [True, False, False]  # CYP2A6: not called here


# --- the statements ---------------------------------------------------------------------


def _result(
    gene: str,
    diplotype: str | None,
    phenotype: str | None = "Intermediate Metabolizer",
    source: str = "MATCHER",
) -> GeneResult:
    return GeneResult(gene, diplotype, phenotype, None, source, (), ())


def _hla(optitype: str, t1k: str) -> OutsideCall:
    """HLA-B's outside call from two callers' diplotypes (`*38:01/*07:02`), as the run makes it."""

    def call(text: str) -> tuple[str, str]:
        first, second = text.split("/")
        return first, second

    found = hla_outside({"HLA-B": call(optitype)}, {"HLA-B": call(t1k)})
    return next(c for c in found if c.gene == "HLA-B")


def _statement(
    tmp_path: Path, ann: Ann, result: GeneResult, outside: OutsideCall | None = None
) -> dict[str, object]:
    source = PharmGkbSource(
        [],
        input_rows=1,
        dropped={},
        version="20261205",
        star=[(_read(ann, tmp_path), result, outside)],
    )
    (row,) = source.collect(_context(tmp_path)).rows
    assert row.variant is None and row.call is None
    return dict(row.statement)


CARRIER_ANN = _ann("HLA-B", "*99:01", CARRIER, id="8")
AGREE = _hla("*99:01/*38:01", "*99:01/*38:01")


def test_a_gene_level_statement_beside_pharmcats_names_both_sources(
    tmp_path: Path,
) -> None:
    """A carrier's ClinPGx finding where PharmCAT reports the drug for another gene: its
    reason says so, with ClinPGx's own level."""
    note = "PharmCAT's report for this run also gives somedrug under HLA-B (CPIC): a separate result"
    read = _read(CARRIER_ANN, tmp_path)
    source = PharmGkbSource(
        [],
        input_rows=1,
        dropped={},
        version="20261205",
        star=[
            (read, _result("HLA-B", "*99:01/*38:01", "*15:02 negative"), AGREE),
        ],
        beside={read.annotation_id: note},
    )
    (row,) = source.collect(_context(tmp_path)).rows
    reason = str(row.statement["reason"])
    assert row.statement["kind"] == "finding"
    assert note in reason and "ClinPGx level 2A" in reason


def test_a_carried_hla_type_is_a_finding_in_the_sources_words(tmp_path: Path) -> None:
    s = _statement(
        tmp_path,
        CARRIER_ANN,
        _result("HLA-B", "*99:01/*38:01", "*15:02 negative"),
        AGREE,
    )
    assert (s["kind"], s["vid"], s["topic"], s["validity"]) == (
        "finding",
        None,
        "drugs",
        "moderate",
    )
    assert (s["statement_id"], s["source_level"]) == ("pharmgkb:8", "ClinPGx level 2A")
    assert "a moderate level of evidence" in str(s["reason"])
    claim = json.loads(str(s["claim"]))
    assert claim["genotype_label"] == "*99:01/*38:01"
    assert claim["direction"] == "less favourable"
    assert claim["text"].startswith(
        "Patients with one or two copies of the HLA-B*99:01"
    )
    assert claim["genotype_share"] is None


def test_an_hla_type_not_carried_is_a_quiet_non_finding(tmp_path: Path) -> None:
    s = _statement(
        tmp_path,
        CARRIER_ANN,
        _result("HLA-B", "*35:08/*38:01", "*15:02 negative"),
        _hla("*35:08/*38:01", "*35:08/*38:01"),
    )
    assert s["kind"] == "non_finding" and NOT_CARRIED in str(s["reason"])
    claim = json.loads(str(s["claim"]))
    assert (claim["direction"], claim["text"]) == (None, None)


def test_an_hla_text_that_is_not_read_is_never_a_type_not_carried(
    tmp_path: Path,
) -> None:
    """BR-258: a carrier whose text the table does not hold (one word changed by a
    refresh) must not be told they do not carry the type."""
    ann = _ann(
        "HLA-B", "*99:01", CARRIER.replace("increased", "greatly increased"), id="8"
    )
    s = _statement(
        tmp_path, ann, _result("HLA-B", "*99:01/*38:01", "*15:02 negative"), AGREE
    )
    assert s["kind"] == "unassessed"
    assert TEXT_NOT_READ in str(s["reason"]) and NOT_CARRIED not in str(s["reason"])


@pytest.mark.parametrize(
    ("optitype", "t1k"),
    [
        ("*38:01/*07:02", "*99:01/*07:02"),  # OptiType: not carried, T1K: carried
        ("*99:01/*07:02", "*38:01/*07:02"),  # the other way
        ("*13:02/*07:02", "*99:01,*13:02/*07:02"),  # T1K cannot tell which of two
        ("*38:01/*07:02", "*38:01/?"),  # T1K dropped an allele
    ],
)
def test_an_hla_verdict_needs_both_callers_to_agree_on_the_type(
    tmp_path: Path, optitype: str, t1k: str
) -> None:
    """OptiType and T1K must agree only at the types PharmCAT reads (`PGX_HLA`); a type
    ClinPGx's text is about may be one they differ on, and then there is no verdict."""
    outside = _hla(optitype, t1k)
    assert outside.unresolved_reason is None  # the gene itself is resolved
    s = _statement(
        tmp_path, CARRIER_ANN, _result("HLA-B", optitype, "*15:02 negative"), outside
    )
    assert s["kind"] == "unassessed" and HLA_CALLERS_DIFFER in str(s["reason"])
    assert HLA_CALLERS_DIFFER in NOT_CONCLUDED
    assert json.loads(str(s["claim"]))["text"] is None


def test_an_hla_verdict_is_unassessed_where_the_run_has_no_outside_call(
    tmp_path: Path,
) -> None:
    result = _result("HLA-B", "*99:01/*38:01", "*15:02 positive")
    s = _statement(tmp_path, CARRIER_ANN, result)
    assert s["kind"] == "unassessed" and HLA_CALLERS_DIFFER in str(s["reason"])


def test_an_unresolved_outside_call_is_no_diplotype(tmp_path: Path) -> None:
    outside = OutsideCall(
        "HLA-B",
        "*99:01/*38:01",
        None,
        None,
        {"OptiType": "*99:01/*38:01", "T1K": "*35:08/*38:01"},
        False,
        "callers disagree",
    )
    s = _statement(
        tmp_path,
        CARRIER_ANN,
        _result("HLA-B", "*99:01/*38:01", "*15:02 positive", "OUTSIDE"),
        outside,
    )
    assert s["kind"] == "unassessed" and NO_DIPLOTYPE in str(s["reason"])


def test_a_sentence_on_how_a_drug_is_handled_is_shown_with_no_direction(
    tmp_path: Path,
) -> None:
    ann = _ann("CYP2C19", "*1", HANDLING, "Metabolism/PK")
    s = _statement(tmp_path, ann, _result("CYP2C19", "*1/*1", "Normal Metabolizer"))
    assert s["kind"] == "unassessed" and PAIR_NO_DIRECTION in str(s["reason"])
    assert "a moderate level of evidence" in str(s["reason"])
    claim = json.loads(str(s["claim"]))
    assert claim["direction"] is None and claim["genotype_label"] == "*1/*1"
    assert claim["text"].startswith("Patients with the CYP2C19*1 allele")
    assert claim["text"].endswith(CAVEAT)


@pytest.mark.parametrize(
    ("diplotype", "matched"),
    [
        ("*1x2/*1", True),  # two copies of *1, with a normal function allele
        ("*1/*1x≥3", True),  # three or more
        ("*1/*1", False),  # one copy each: the text is about *1xN
        ("*1x2/*1x2", False),  # no normal function allele in the pair
    ],
)
def test_a_text_for_xn_is_about_every_copy_number_of_two_or_more(
    tmp_path: Path, diplotype: str, matched: bool
) -> None:
    read = _read(_ann("CYP2D6", "*1xN", COPIES, "Metabolism/PK"), tmp_path)
    first, second = diplotype.split("/")
    assert (read_pair(read, (first, second)) is not None) is matched


def test_an_allele_with_no_function_class_leaves_the_pair_undecided(
    tmp_path: Path,
) -> None:
    """An allele of unknown or uncertain function is not 'typical': where the sentences speak
    of classes the pair is not read, which is not 'no sentence is about your pair'."""
    ann = _ann("CYP2D6", "*1xN", COPIES, "Metabolism/PK")
    unknown = _statement(tmp_path, ann, _result("CYP2D6", "*1/*12"))
    assert unknown["kind"] == "unassessed"
    assert (
        ALLELE_NO_CLASS in str(unknown["reason"]) and ALLELE_NO_CLASS in NOT_CONCLUDED
    )
    known = _statement(tmp_path, ann, _result("CYP2D6", "*1/*1"))
    assert NO_PAIR_TEXT in str(known["reason"])
    # an annotation whose rows name alleles, not classes, has nothing to leave undecided
    named = _statement(tmp_path, _ann("NAT2", "*5", PAIR), _result("NAT2", "*7/*7"))
    assert NO_PAIR_TEXT in str(named["reason"])


def test_an_allele_the_text_names_itself_needs_no_class(tmp_path: Path) -> None:
    """CYP2B6 *22 has uncertain function, but ClinPGx's text names it and asks a class only
    of its partner: *1/*22 is read; another allele with no class and no row is not."""
    ann = _ann("CYP2B6", "*22", NAMED, "Metabolism/PK")
    named = _statement(tmp_path, ann, _result("CYP2B6", "*1/*22"))
    assert ALLELE_NO_CLASS not in str(named["reason"])
    assert PAIR_NO_DIRECTION in str(named["reason"])
    assert json.loads(str(named["claim"]))["text"].startswith("Patients with the")
    other = _statement(tmp_path, ann, _result("CYP2B6", "*1/*12"))
    assert ALLELE_NO_CLASS in str(other["reason"])


@pytest.mark.parametrize(
    ("text", "kind", "direction"),
    [(PAIR, "finding", "less favourable"), (LOWER, "non_finding", "more favourable")],
)
def test_the_verdict_comes_from_the_rows_direction(
    tmp_path: Path, text: str, kind: str, direction: str
) -> None:
    s = _statement(tmp_path, _ann("NAT2", "*5", text), _result("NAT2", "*5/*6"))
    assert (s["kind"], s["validity"]) == (kind, "moderate")
    assert json.loads(str(s["claim"]))["direction"] == direction


@pytest.mark.parametrize(
    ("result", "ann", "why"),
    [
        (_result("NAT2", None, None, "NONE"), _ann("NAT2", "*5", PAIR), NO_DIPLOTYPE),
        (_result("NAT2", "*5/*6 or *6/*6"), _ann("NAT2", "*5", PAIR), NO_DIPLOTYPE),
        (_result("NAT2", "*5/*6", None), _ann("NAT2", "*5", PAIR), NO_DIPLOTYPE),
        (_result("NAT2", "*7/*7"), _ann("NAT2", "*5", PAIR), NO_PAIR_TEXT),
        (_result("NAT2", "*5/*6"), _ann("NAT2", "*5", _text("New.")), TEXT_NOT_READ),
        (
            _result("NAT2", "*5/*6"),
            Ann("7", "NAT2*5", "NAT2", "2A", ("*5",)),
            TEXT_NOT_READ,
        ),
    ],
)
def test_where_no_pair_is_matched_it_says_why(
    tmp_path: Path, result: GeneResult, ann: Ann, why: str
) -> None:
    s = _statement(tmp_path, ann, result)
    assert s["kind"] == "unassessed"
    assert why in str(s["reason"]) and why in NOT_CONCLUDED
    claim = json.loads(str(s["claim"]))
    assert (claim["direction"], claim["text"]) == (None, None)
    assert claim["genotype_label"] == result.diplotype


DOSE = "Patients with one or two copies of the HLA-B*99:03 allele may require a decreased dose."


@pytest.mark.parametrize(
    "rows",
    [
        # a dose in one text, which the reader drops before the table is asked
        [("*99:01", TYPES["1"]), ("*99:02", TYPES["2"]), ("*99:03", DOSE)],
        # a text removed from the file
        [("*99:01", TYPES["1"]), ("*99:02", TYPES["2"])],
        # a text added, for a type the table does not know
        [(f"*99:0{k}", t) for k, t in [*TYPES.items(), ("4", _text("New."))]],
        # a second text under a key the file already has
        [
            ("*99:01", TYPES["1"]),
            ("*99:01", TYPES["1"]),
            ("*99:02", TYPES["2"]),
            ("*99:03", TYPES["3"]),
        ],
    ],
)
@pytest.mark.parametrize(
    ("optitype", "t1k"),
    [
        ("*38:01/*07:02", "*38:01/*07:02"),  # both callers give no type of the three
        ("*38:01/*07:02", "*38:01/*99:03"),  # only T1K gives the third type
    ],
)
def test_not_carried_is_said_only_where_every_text_of_the_annotation_was_read(
    tmp_path: Path,
    rows: list[tuple[str, str]],
    optitype: str,
    t1k: str,
) -> None:
    """BR-258, B1 of the review of PR 214: one text dropped (a dose), missing, added or
    doubled makes the whole annotation not read, whatever the callers saw."""
    s = _statement(
        tmp_path,
        _types(*rows),
        _result("HLA-B", optitype, "*15:02 negative"),
        _hla(optitype, t1k),
    )
    assert s["kind"] == "unassessed"
    assert TEXT_NOT_READ in str(s["reason"]) and NOT_CARRIED not in str(s["reason"])


def test_an_annotation_whose_every_text_was_read_is_not_carried_where_no_type_is_held(
    tmp_path: Path,
) -> None:
    rows = [(f"*99:0{k}", t) for k, t in TYPES.items()]
    s = _statement(
        tmp_path,
        _types(*rows),
        _result("HLA-B", "*38:01/*07:02", "*15:02 negative"),
        _hla("*38:01/*07:02", "*38:01/*07:02"),
    )
    assert s["kind"] == "non_finding" and NOT_CARRIED in str(s["reason"])


def test_the_store_and_the_runs_check_take_a_gene_level_statement(
    tmp_path: Path,
) -> None:
    """A statement with no variant has no call to check; an unassessed one on a gene PharmCAT
    called says its own reason, not that the store is inconsistent."""
    sources = [
        (_ann("NAT2", "*5", PAIR), _result("NAT2", "*7/*7")),  # no sentence: unassessed
        (
            CARRIER_ANN,
            _result("HLA-B", "*99:01/*38:01", "*15:02 positive"),
        ),  # a finding
    ]
    star = [
        (_read(a, tmp_path), r, AGREE if r.gene == "HLA-B" else None)
        for a, r in sources
    ]
    source = PharmGkbSource([], 2, {}, "20261205", star=star)
    called = Collected(
        tool="pharmcat",
        rows=[],
        extra={
            "gene_call": [
                {
                    "run_id": "run-1",
                    "gene": r.gene,
                    "diplotype": r.diplotype,
                    "phenotype": r.phenotype,
                    "activity_score": None,
                    "callers": "{}",
                    "agreed": None,
                    "level": "medium",
                    "warnings": [],
                }
                for _, r in sources
            ]
        },
        input_rows=0,
        dropped={},
    )
    con = connect(tmp_path / "genomelab.duckdb")
    run_id = start_run(con, {}, {"pharmgkb": "20261205"})
    ctx = replace(_context(tmp_path), run_id=run_id)
    with transaction(con):
        write_collected(
            StoreWriter(con, tmp_path / "work"),
            con,
            run_id,
            [called, source.collect(ctx)],
        )
    check_calls(con, run_id)
    result = query(con, run_id, Filters(), list_unassessed=True).to_json()
    (site,) = result["unassessed_sites"]
    assert (site["gene"], unassessed_reason(site)) == ("NAT2", NO_PAIR_TEXT)
    assert [f["gene"] for f in result["findings"]] == ["HLA-B"]


# --- the table and the pinned release -----------------------------------------------------

PINNED = Path(__file__).parent / "fixtures" / "clinpgx_star_texts.tsv"


def _pinned() -> list[dict[str, str]]:
    with PINNED.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_the_pinned_release_has_an_entry_for_every_text_but_the_unread(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The texts of the release of 2026-12-05 that are keyed by alleles all have an entry
    in the table: a text a refresh adds is unread, not 'not carried'."""
    monkeypatch.undo()  # the table itself, not the invented one
    pinned = _pinned()
    assert len({p["text"] for p in pinned}) == len(pinned) == 129
    assert {p["text"] for p in pinned} == set(readings())
    assert len(readings()) == 129


def test_the_table_holds_each_annotation_as_the_pinned_release_does(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """An annotation is read only where the table holds every one of its texts: the
    manifest's keys and texts of each annotation are exactly the table's."""
    monkeypatch.undo()
    by_id: dict[str, set[tuple[str, str]]] = {}
    for p in _pinned():
        by_id.setdefault(p["id"], set()).add((p["key"], p["text"]))
    assert {k: set(v) for k, v in star_alleles.members().items()} == by_id
    assert len(by_id) == 24


def test_the_function_table_is_of_the_pharmcat_this_build_runs() -> None:
    from genokeeper.pgx.pharmcat import PHARMCAT_VERSION

    rows = star_alleles._tsv("allele_function.tsv")  # pyright: ignore[reportPrivateUsage]
    assert rows and {r["pharmcat"] for r in rows} == {PHARMCAT_VERSION}


def test_every_gene_of_the_function_table_names_its_source_and_version() -> None:
    rows = star_alleles._tsv("allele_function.tsv")  # pyright: ignore[reportPrivateUsage]
    sources = {
        r["gene"]: r
        for r in star_alleles._tsv("allele_function_sources.tsv")  # pyright: ignore[reportPrivateUsage]
    }
    assert set(sources) == {r["gene"] for r in rows}
    assert {r["function"] for r in rows} <= set(star_alleles.CLASSES)
    for gene in ("CYP2C9", "CYP2D6"):  # read from CPIC's own table
        assert "CPIC" in sources[gene]["source"] and sources[gene]["retrieved"]
        assert "PharmCAT 3.5.1" in sources[gene]["version"]


def _pinned_pharmcat_alleles(gene: str) -> dict[str, str] | None:
    """PharmCAT's named alleles and their function values, from the jar of the pinned
    image; None where Docker or the image is not here."""
    from genokeeper.containers import IMAGES

    image = IMAGES["pharmcat"]
    if (
        shutil.which("docker") is None
        or subprocess.run(
            ["docker", "image", "inspect", image], capture_output=True, check=False
        ).returncode
    ):
        return None
    jar = subprocess.run(
        ["docker", "run", "--rm", "--entrypoint", "unzip", image, "-p"]
        + ["/pharmcat/pharmcat.jar", f"org/pharmgkb/pharmcat/phenotype/{gene}.json"],
        capture_output=True,
        text=True,
        check=True,
    ).stdout
    return {a["name"]: a["functionValue"] for a in json.loads(jar)["namedAlleles"]}


@pytest.mark.parametrize(
    "gene", ["CYP2B6", "CYP2C19", "CYP2C9", "CYP2D6", "CYP3A5", "UGT1A1"]
)
def test_the_function_table_is_what_the_pinned_pharmcat_says(gene: str) -> None:
    """Locally, where the pinned image is: every allele PharmCAT 3.5.1 names has the class
    it gives it in the table, and one of unknown or uncertain function is not in it."""
    named = _pinned_pharmcat_alleles(gene)
    if named is None:
        pytest.skip("the pinned PharmCAT image is not here")
    classes = {
        "Normal function": "normal",
        "Decreased function": "decreased",
        "No function": "no",
        "Increased function": "increased",
    }
    ours = {
        r["allele"]: r["function"]
        for r in star_alleles._tsv("allele_function.tsv")  # pyright: ignore[reportPrivateUsage]
        if r["gene"] == gene
    }
    theirs = {n: classes[f] for n, f in named.items() if f in classes}
    # CPIC's table, which the CYP2D6 rows are read from, has no allele *68x2
    assert ours == {n: c for n, c in theirs.items() if (gene, n) != ("CYP2D6", "*68x2")}


def test_the_two_odd_rows_are_as_the_source_has_them(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.undo()
    rows = star_alleles._tsv("allele_texts.tsv")  # pyright: ignore[reportPrivateUsage]
    (hla,) = (
        r for r in rows if r["annotation"] == "1183701210" and r["key"] == "*33:03"
    )
    assert hla["sentences"] == "0,1"  # the allopurinol text's second sentence, too
    (nat2,) = (r for r in rows if r["annotation"] == "982030222" and r["key"] == "*39")
    assert "*14" in nat2["note"]  # the source's own slip, kept and said


def test_the_tables_rows_are_well_formed(monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.undo()
    names = {name for rows in readings().values() for r in rows for name, _ in r.about}
    assert names and all(n.startswith("*") for n in names)
    for rows in readings().values():
        for r in rows:
            assert r.direction in (LESS, MORE, None)
            assert (r.about == ()) == (
                r.sentences == ()
            )  # a text about someone else shows none
    assert set(star_alleles.functions().values()) == {
        "normal",
        "no",
        "decreased",
        "increased",
    }


LAB = Path.home() / "genome-lab" / "pharmgkb" / "20261205" / "summaryAnnotations.zip"


@pytest.mark.skipif(
    not LAB.is_file(), reason="the pinned ClinPGx release is not in the lab"
)
def test_the_table_reads_the_release_it_was_made_from(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Every row's sentences exist in its text and name the row's allele, and the pairs
    HG002's calls name get the sentences and directions read by hand."""
    monkeypatch.undo()
    annotations = [a for a in read_clinical_annotations(LAB).annotations if is_star(a)]
    texts = {digest(t): t for a in annotations for t in a.texts.values()}
    assert {p["text"] for p in _pinned()} == set(texts)
    for h, rows in readings().items():
        sentences = star_alleles.split_sentences(texts[h])
        for r in rows:
            shown = " ".join(sentences[i] for i in r.sentences)
            assert all(key in shown for key, _ in r.about)
    by_id = {a.annotation_id: a for a in annotations}
    assert {k for k, a in by_id.items() if not star_alleles.unread(a)} == set(
        star_alleles.members()
    )  # the file's own texts, as it holds them, are what the table was made from

    def read(annotation: str, pair: tuple[str, str]) -> star_alleles.PairReading | None:
        return read_pair(by_id[annotation], pair)

    isoniazid = read("1451241420", ("*4", "*6"))  # NAT2's toxic liver disease
    assert isoniazid is not None and isoniazid.direction == MORE
    assert isoniazid.text.startswith(
        "Patients with tuberculosis and with at least one copy"
    )
    assert read("982030222", ("*4", "*6")) is None  # NAT2's metabolism: no sentence
    for annotation in (
        "1444695339",
        "1183629373",
        "1451208740",
    ):  # clobazam, rabeprazole, SN-38
        reading = read(annotation, ("*1", "*1"))
        assert reading is not None and reading.direction is None
    assert read("1445421156", ("*2", "*5")) is None  # CYP2B6, bupropion
    assert read("1448104189", ("*2", "*5")) is None  # CYP2B6, methadone
    assert all(
        read(a, ("*35:08", "*38:01")) is None for a in ("1451809140", "1184997207")
    )
    carrier = read("1451809140", ("*15:02", "*38:01"))
    assert carrier is not None and carrier.direction == LESS
    # CYP2C9 and acenocoumarol (CPIC's classes: *1 normal, *2 decreased, *3 no function)
    bleeding = by_id["1449269868"]
    for pair, direction in (
        (("*1", "*1"), MORE),
        (("*1", "*2"), LESS),
        (("*2", "*3"), LESS),
        (("*3", "*3"), LESS),
    ):
        reading = read_pair(bleeding, pair)
        assert reading is not None and reading.direction == direction
        assert "However, conflicting evidence has been reported." in reading.text
    assert star_alleles.unclassified(bleeding, ("*1", "*7"))  # *7: function not known
    assert not star_alleles.unclassified(bleeding, ("*1", "*3"))
    # an allele a text names itself needs no class (CYP2B6 *22, bupropion)
    bupropion = by_id["1445421156"]
    assert not star_alleles.unclassified(bupropion, ("*1", "*22"))
    assert read_pair(bupropion, ("*1", "*22")) is not None
    # CYP2D6 and oxycodone: *1xN covers *1x2; a normal and a no function allele is no pair
    oxycodone = by_id["1183617979"]
    copies = read_pair(oxycodone, ("*1x2", "*1"))
    assert copies is not None and copies.direction is None
    assert copies.text.startswith("Patients carrying the CYP2D6*1xN allele")
    assert read_pair(oxycodone, ("*1", "*4")) is None
    assert read_pair(oxycodone, ("*4", "*5")) is not None
    # the pharmacokinetic texts give no direction, whatever the evidence level
    assert all(
        r.direction is None
        for a in ("1183617979", "1183619154", "1184756979", "1184757151")
        for t in by_id[a].texts.values()
        for r in readings()[digest(t)]
    )


@pytest.mark.skipif(
    not LAB.exists(), reason="the ClinPGx download is not on this machine"
)
def test_a_row_shows_every_sentence_that_qualifies_its_text(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """A text that says it covers pharmacokinetics only, or that CPIC or DPWG gives no
    recommendation, says so on every row made from it: a sentence of that kind that no row
    shows fails, whatever the medicine."""
    monkeypatch.undo()
    qualifying = re.compile(
        r"only covers the pharmacokinetic|no recommendation|not clinically actionable",
        re.IGNORECASE,
    )
    annotations = {
        a.annotation_id: a for a in read_clinical_annotations(LAB).annotations
    }
    rows = star_alleles._tsv("allele_texts.tsv")  # pyright: ignore[reportPrivateUsage]
    assert rows
    for row in rows:
        text = annotations[row["annotation"]].texts[row["key"]]
        shown = {int(i) for i in row["sentences"].split(",") if i}
        if not row["about"]:
            assert not shown  # a row that speaks of no pair shows no text at all
            continue
        for i, sentence in enumerate(star_alleles.split_sentences(text)):
            if qualifying.search(sentence):
                assert i in shown, (row["annotation"], row["key"], sentence)


# --- what "actionable" says -------------------------------------------------------------

NO_REC = (
    " This drug-variant pair has been assigned a “no recommendation” by DPWG, as it was"
    " determined to be not clinically actionable."
)
KINDS = (Kind.FINDING, Kind.NON_FINDING, Kind.UNASSESSED)
CPIC_PAIRS = Path.home() / "genome-lab" / "cpic" / "20261213" / "cpic_pairs.json"


def _flag(
    tmp_path: Path,
    annotation: Annotation,
    kind: Kind,
    levels: dict[tuple[str, str], str],
) -> object:
    source = PharmGkbSource([], input_rows=0, dropped={}, version="20261205")
    ctx = replace(_context(tmp_path), cpic_levels=levels)
    return source._statement(ctx, annotation, kind, None, "{}", [])["actionable"]  # pyright: ignore[reportPrivateUsage]


def test_a_row_is_actionable_only_where_a_guideline_tells_the_prescriber_something(
    tmp_path: Path,
) -> None:
    """A finding in a CPIC level A or B pair is actionable; a typical pair or an unassessed
    one is not, nor is a row whose own text says CPIC or DPWG gives no recommendation."""
    levels = {("HLA-B", "somedrug"): "B"}
    plain = _read(CARRIER_ANN, tmp_path)
    assert _flag(tmp_path, plain, Kind.FINDING, levels) is True
    assert _flag(tmp_path, plain, Kind.NON_FINDING, levels) is False
    assert _flag(tmp_path, plain, Kind.UNASSESSED, levels) is False
    texts = {k: t + NO_REC for k, t in plain.texts.items()}
    said = replace(plain, texts=texts)
    assert all(_flag(tmp_path, said, k, levels) is False for k in KINDS)
    assert _flag(tmp_path, plain, Kind.FINDING, {("HLA-B", "somedrug"): "C"}) is False


@pytest.mark.skipif(
    not (LAB.exists() and CPIC_PAIRS.exists()),
    reason="the ClinPGx download or CPIC's pair list is not on this machine",
)
def test_no_row_with_a_no_recommendation_sentence_is_actionable(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """Over the whole release: whatever the pair and CPIC's level for gene and medicine, an
    annotation one of whose texts says no recommendation, or not clinically actionable, is
    never actionable, and nothing but a finding is."""
    monkeypatch.undo()
    levels = load_cpic_levels(CPIC_PAIRS)
    says = re.compile(r"no recommendation|not clinically actionable", re.IGNORECASE)
    annotations = read_clinical_annotations(LAB).annotations
    said = [a for a in annotations if any(says.search(t) for t in a.texts.values())]
    assert {a.annotation_id for a in said} >= {"1449269868", "1449188570", "1183617979"}
    for a in annotations:
        for kind in KINDS:
            flag = _flag(tmp_path, a, kind, levels)
            if a in said or kind is not Kind.FINDING:
                assert flag is False, (a.annotation_id, kind)
            else:
                assert flag == cpic_actionable(a.gene, "; ".join(a.drugs), levels)
    # CPIC's list does give CYP2C9 and acenocoumarol a level; DPWG's own sentence wins
    assert levels[("CYP2C9", "acenocoumarol")] in ("A", "B")
    (acenocoumarol,) = (a for a in annotations if a.annotation_id == "1449269868")
    source = PharmGkbSource(
        [],
        input_rows=1,
        dropped={},
        version="20261205",
        star=[(acenocoumarol, _result("CYP2C9", "*1/*2"), None)],
    )
    ctx = replace(_context(tmp_path), cpic_levels=levels)
    (row,) = source.collect(ctx).rows
    assert row.statement["kind"] == "finding" and row.statement["actionable"] is False


PK = "This annotation only covers the pharmacokinetic relationship between CYP2D6 and the drug and does not include evidence about clinical outcomes."


def test_the_qualifying_sentences_stand_after_both_alleles_sentences_once(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """A pair that takes two texts reads: one allele's sentence, the other's, then the
    source's pharmacokinetics-only sentence, once; not in the middle, as if it limited the
    first allele alone."""
    first = f"Patients with the CYP2D6*1 allele may have increased clearance of the drug. {PK}"
    second = f"Patients with the CYP2D6*2 allele may have increased clearance of the drug. {PK}"
    found = {
        digest(first): [parse_row("*1+*", "none", "0,1")],
        digest(second): [parse_row("*2+*", "none", "0,1")],
    }
    monkeypatch.setattr(star_alleles, "readings", lambda: found)
    ann = Ann(
        "20", "CYP2D6*1, CYP2D6*2", "CYP2D6", "2A", ("*1", "*2"), texts=(first, second)
    )
    monkeypatch.setattr(
        star_alleles,
        "members",
        lambda: {"20": {("*1", digest(first)), ("*2", digest(second))}},
    )
    (read,) = read_clinical_annotations(_download(tmp_path, [ann])).annotations
    reading = read_pair(read, ("*1", "*2"))
    assert reading is not None
    one, two = (
        "Patients with the CYP2D6*1 allele may have increased clearance of the drug.",
        "Patients with the CYP2D6*2 allele may have increased clearance of the drug.",
    )
    assert reading.text == f"{one} {two} {PK}"


@pytest.mark.skipif(
    not LAB.exists(), reason="the ClinPGx download is not on this machine"
)
def test_the_tacrolimus_and_acenocoumarol_annotations_that_give_no_verdict(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Three annotations speak of a dose, which is not kept, so they hold no text and are
    unread; the fourth (CYP3A4 and tacrolimus) says only that metabolism is faster or
    slower, so none of its rows has a direction."""
    monkeypatch.undo()
    by_id = {a.annotation_id: a for a in read_clinical_annotations(LAB).annotations}
    for dose in ("982033279", "1451251080", "1184661194"):
        assert not by_id[dose].texts, dose
    assert star_alleles.unread(by_id["982033279"])
    assert star_alleles.unread(by_id["1451251080"])
    rows = [
        r
        for r in star_alleles._tsv("allele_texts.tsv")  # pyright: ignore[reportPrivateUsage]
        if r["annotation"] == "1183689931"
    ]
    assert len(rows) == 4 and {r["direction"] for r in rows} == {"none"}
