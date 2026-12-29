"""ClinPGx's annotations keyed by a star allele or an HLA type, matched to the diplotype
PharmCAT reported through a table of texts read by hand (`evidence.star_alleles`,
`sources.pharmgkb`, BR-231, BR-258).

The table is keyed by the hash of a text. These tests give it invented texts, so that no
ClinPGx text is committed; `clinpgx_star_texts.tsv` holds only the hashes of the pinned
release (2026-12-05) and says which of its texts the table has no entry for.
"""

import csv
import json
from dataclasses import replace
from pathlib import Path

import pytest
from fixtures.pharmgkb_mini import Ann
from test_pharmgkb import _context, _download

from genokeeper.evidence import star_alleles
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
from genokeeper.store.db import connect, start_run, transaction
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
IDS = {PAIR: "7", CARRIER: "8", HANDLING: "9", LOWER: "11"}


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
    }
    found |= {
        digest(t): [parse_row(f"*99:0{k}+*", "less", "0")] for k, t in TYPES.items()
    }
    members = {
        "7": {digest(PAIR)},
        "8": {digest(CARRIER)},
        "9": {digest(HANDLING)},
        "10": {digest(PAIR), digest(LOWER)},
        "11": {digest(LOWER)},
        "12": {digest(t) for t in TYPES.values()},
    }
    monkeypatch.setattr(star_alleles, "readings", lambda: found)
    monkeypatch.setattr(star_alleles, "members", lambda: members)
    monkeypatch.setattr(
        star_alleles,
        "functions",
        lambda: {("CYP2C19", "*1"): "normal", ("CYP2C19", "*2"): "no"},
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
        (_result("NAT2", "*5/*6"), Ann("7", "NAT2*5", "NAT2", "2A", ("*5",)), NO_TEXT),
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
# The annotations of the pinned release whose texts the table has no entry for, and why.
UNREAD = {
    "1183617979": "CYP2D6 oxycodone",
    "1183619154": "CYP2D6 mirtazapine",
    "1184756979": "CYP2D6 debrisoquine",
    "1184757151": "CYP2D6 dextromethorphan",  # CYP2D6's function classes follow its activity values
    "1449269868": "CYP2C9 acenocoumarol (bleeding)",
    "1449188570": "CYP2C9 acenocoumarol (over-anticoagulation)",  # CYP2C9's, too
}


def _pinned() -> list[dict[str, str]]:
    with PINNED.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def test_the_pinned_release_has_an_entry_for_every_text_but_the_unread(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """The texts of the release of 2026-12-05 that are keyed by alleles and have no entry
    in the table, by annotation: a text a refresh adds shows here as unread, not as 'not
    carried'."""
    monkeypatch.undo()  # the table itself, not the invented one
    pinned = _pinned()
    assert len({p["text"] for p in pinned}) == len(pinned) == 129
    without = {p["id"] for p in pinned if p["text"] not in readings()}
    assert without == set(UNREAD)
    assert set(readings()) <= {
        p["text"] for p in pinned
    }  # no row for a text that is gone
    assert len(readings()) == 58


def test_the_table_holds_each_annotation_as_the_pinned_release_does(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """An annotation is read only where the table holds every one of its texts: the
    manifest's texts of each covered annotation are exactly the table's, and those of the
    unread annotations are in no part of it."""
    monkeypatch.undo()
    by_id: dict[str, set[str]] = {}
    for p in _pinned():
        by_id.setdefault(p["id"], set()).add(p["text"])
    covered = {k: v for k, v in by_id.items() if k not in UNREAD}
    assert {k: set(v) for k, v in star_alleles.members().items()} == covered
    assert not set(star_alleles.members()) & set(UNREAD)


def test_the_function_table_is_of_the_pharmcat_this_build_runs() -> None:
    from genokeeper.pgx.pharmcat import PHARMCAT_VERSION

    rows = star_alleles._tsv("allele_function.tsv")  # pyright: ignore[reportPrivateUsage]
    assert rows and {r["pharmcat"] for r in rows} == {PHARMCAT_VERSION}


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
