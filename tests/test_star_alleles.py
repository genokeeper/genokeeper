"""ClinPGx's annotations keyed by a star allele or an HLA type, matched to the diplotype
PharmCAT reported (`evidence.star_alleles`, `sources.pharmgkb`).

The sentences are ClinPGx's own (clinical annotations 1451241420, 1451809140 and 1451704000,
release of 2026-12-05, CC BY-SA 4.0, https://www.clinpgx.org/clinicalAnnotation/<id>); the
tests build downloads from them in `tmp_path`, as `test_pharmgkb` does.
"""

import json
from dataclasses import replace
from pathlib import Path

import pytest
from fixtures.pharmgkb_mini import Ann
from test_pharmgkb import _context, _download

from genokeeper.evidence.pharmgkb import (
    LESS,
    MORE,
    Annotation,
    read_clinical_annotations,
)
from genokeeper.evidence.star_alleles import is_star, read_pair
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
    NOT_CARRIED,
    NOT_CONCLUDED,
    PAIR_NO_DIRECTION,
    PAIR_NOT_READ,
    PharmGkbSource,
)
from genokeeper.store.db import connect, start_run, transaction
from genokeeper.store.writer import StoreWriter

_TAIL = (
    " However, conflicting evidence has been reported. Other genetic and clinical factors"
    " may also affect risk of developing toxic liver disease."
)
_SLOW = "any of the *5, *6, *7, *14, or *16 allele"
_ISONIAZID = {
    "*1": "Patients with tuberculosis and with at least one copy of the NAT2*1 allele (formerly"
    " *12A, B, C) may be at a decreased risk of developing toxic liver disease when treated"
    f" with isoniazid regimens as compared to patients with any two of the {_SLOW[7:]}."
    + _TAIL,
    "*4": "Patients with tuberculosis and with at least one copy of the NAT2*4 allele (*13A"
    " now also mapped under *4) may be at a decreased risk of developing toxic liver disease"
    f" when treated with isoniazid regimens as compared to patients with any two of the"
    f" {_SLOW[7:]}." + _TAIL,
    "*5": "Patients with tuberculosis and two copies of the NAT2*5 allele or one copy of the"
    f" *5 allele in combination with {_SLOW} may be at an increased risk of developing toxic"
    " liver disease when treated with isoniazid regimens as compared to patients with at"
    " least one copy of the *1 or *4 allele." + _TAIL,
    "*6": "Patients with tuberculosis and two copies of the NAT2*6 allele or one copy of the"
    f" *6 allele in combination with {_SLOW} may be at an increased risk of developing toxic"
    " liver disease when treated with isoniazid regimens as compared to patients with at"
    " least one copy of the *1 or *4 allele." + _TAIL,
}
ISONIAZID = Ann(
    "1451241420",
    "NAT2*1, NAT2*4, NAT2*5, NAT2*6",
    "NAT2",
    "1B",
    tuple(_ISONIAZID),
    category="Toxicity",
    drugs="Drugs For Treatment Of Tuberculosis;isoniazid",
    phenotypes="Toxic liver disease;Tuberculosis",
    texts=tuple(_ISONIAZID.values()),
)
_SCAR = (
    "Patients with one or two copies of the HLA-B*{t} allele may have an increased risk of"
    " developing severe cutaneous adverse reactions when treated with antiepileptics as"
    " compared to patients with no HLA-B*{t} alleles or negative for the HLA-B*{t} test."
    " However, conflicting evidence has been reported."
)
ANTIEPILEPTICS = Ann(
    "1451809140",
    "HLA-B*15:02",
    "HLA-B",
    "2A",
    ("*15:02",),
    category="Toxicity",
    drugs="antiepileptics",
    phenotypes="Stevens-Johnson Syndrome",
    texts=(_SCAR.format(t="15:02"),),
)
# One annotation for two HLA types, neither of them one PharmCAT reads itself.
COTRIMOXAZOLE = Ann(
    "1451704000",
    "HLA-B*13:01, HLA-B*38:02",
    "HLA-B",
    "2A",
    ("*13:01", "*38:02"),
    category="Toxicity",
    drugs="sulfamethoxazole / trimethoprim",
    phenotypes="Stevens-Johnson Syndrome",
    texts=(_SCAR.format(t="13:01"), _SCAR.format(t="38:02")),
)
# The same texts without the word "risk" are about how a drug is handled.
CLOBAZAM = Ann(
    "1444695339",
    "CYP2C19*1, CYP2C19*2",
    "CYP2C19",
    "2A",
    ("*1", "*2"),
    category="Metabolism/PK",
    drugs="clobazam;norclobazam",
    phenotypes="Epilepsy",
    texts=(
        (
            "Patients with the *1 allele in combination with another normal function allele may"
            " have increased clearance of norclobazam as compared to patients with two no"
            " function alleles."
        ),
        (
            "Patients with the *2 allele in combination with another no function allele may"
            " have decreased clearance of norclobazam as compared to patients with two normal"
            " function alleles."
        ),
    ),
)


def _read(ann: Ann, tmp_path: Path) -> Annotation:
    (read,) = read_clinical_annotations(_download(tmp_path, [ann])).annotations
    return read


@pytest.mark.parametrize(
    ("names", "direction"),
    [
        (("*4", "*6"), MORE),  # at least one *4: a decreased risk
        (
            ("*1", "*5"),
            MORE,
        ),  # at least one *1 beats the *5 clause, whose partner is slow
        (("*5", "*6"), LESS),  # one *5 with one of the slow alleles
        (("*7", "*7"), None),  # *7 has no row here: no sentence is about it
        (("*5", "*5"), LESS),  # two copies
        (("*1", "*4"), MORE),  # both clauses agree
    ],
)
def test_a_sentence_applies_to_the_pair_it_is_about(
    tmp_path: Path, names: tuple[str, str], direction: str | None
) -> None:
    reading = read_pair(_read(ISONIAZID, tmp_path), names)
    if direction is None:
        assert reading is None
    else:
        assert reading is not None and reading.direction == direction


def test_a_pair_is_never_looked_up_by_one_allele(tmp_path: Path) -> None:
    """*5 with *4 is not *5's pair (its partner must be a slow allele): only *4's sentence
    speaks of it; and *5 with *14, which has no row, is *5's."""
    annotation = _read(ISONIAZID, tmp_path)
    reading = read_pair(annotation, ("*5", "*4"))
    assert reading is not None and reading.direction == MORE
    assert "NAT2*4 allele" in reading.text and "NAT2*5" not in reading.text
    reading = read_pair(annotation, ("*5", "*14"))
    assert reading is not None and reading.direction == LESS


def test_what_is_shown_is_the_sources_words_with_its_caveat(tmp_path: Path) -> None:
    reading = read_pair(_read(ISONIAZID, tmp_path), ("*4", "*6"))
    assert reading is not None
    assert reading.text.startswith(
        "Patients with tuberculosis and with at least one copy"
    )
    assert reading.text.endswith("However, conflicting evidence has been reported.")
    assert "Other genetic and clinical factors" not in reading.text


@pytest.mark.parametrize(
    ("names", "carried"),
    [
        (("*15:02", "*35:08"), True),
        (("*15:02", "*15:02"), True),
        (("*35:08", "*38:01"), False),
    ],
)
def test_one_or_two_copies_of_an_hla_type_is_one_copy_or_two(
    tmp_path: Path, names: tuple[str, str], carried: bool
) -> None:
    reading = read_pair(_read(ANTIEPILEPTICS, tmp_path), names)
    assert (reading is not None) is carried
    if reading is not None:
        assert reading.direction == LESS


def test_two_outcomes_in_one_sentence_give_no_direction(tmp_path: Path) -> None:
    both = Ann(
        "1",
        "NAT2*4",
        "NAT2",
        "2A",
        ("*4",),
        category="Toxicity",
        texts=(
            (
                "Patients with at least one copy of the NAT2*4 allele may have an increased"
                " risk of rash as compared to patients with two copies of the *5 allele and a"
                " decreased risk of rash as compared to patients with the *6 allele."
            ),
        ),
    )
    reading = read_pair(_read(both, tmp_path), ("*4", "*6"))
    assert reading is not None and reading.direction is None
    assert "increased risk of rash" in reading.text


def test_two_sentences_that_disagree_are_both_shown_and_give_no_direction(
    tmp_path: Path,
) -> None:
    opposite = Ann(
        "1",
        "NAT2*4",
        "NAT2",
        "2A",
        ("*4",),
        category="Toxicity",
        texts=(
            (
                "Patients with at least one copy of the NAT2*4 allele may have an increased risk"
                " of rash as compared to patients with the *5 allele. However, patients with at"
                " least one copy of the NAT2*4 allele may have a decreased risk of rash as"
                " compared to patients with the *6 allele."
            ),
        ),
    )
    reading = read_pair(_read(opposite, tmp_path), ("*4", "*7"))
    assert reading is not None and reading.direction is None
    assert "increased risk" in reading.text and "decreased risk" in reading.text


@pytest.mark.parametrize(
    "subject",
    [
        # a function class is not an allele name: the grammar reads names only
        "carrying the *1 allele in combination with another normal function allele",
        # a partner that does not end in "allele"
        "with the *1 allele in combination with one of the *5, *6",
        # something the grammar does not know
        "with the *1 allele in combination with a donor allele",
        "with the *1 allele who are 65 years or older",
    ],
)
def test_a_subject_the_grammar_does_not_know_applies_to_nobody(
    tmp_path: Path, subject: str
) -> None:
    ann = Ann(
        "1",
        "NAT2*1",
        "NAT2",
        "2A",
        ("*1",),
        category="Toxicity",
        texts=(
            f"Patients {subject} may have an increased risk of rash as compared to others.",
        ),
    )
    assert read_pair(_read(ann, tmp_path), ("*1", "*5")) is None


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
            ISONIAZID,
            ANTIEPILEPTICS,
            Ann("2", "rs1", "NAT2", "2A"),
            Ann("3", "CYP2A6*1, CYP2A6*2", "CYP2A6", "2A", ("*1/*1",)),
        ],
    )
    read = read_clinical_annotations(download).annotations
    assert [is_star(a) for a in read] == [
        True,
        True,
        False,
        False,
    ]  # CYP2A6: not called here


# --- the statements -------------------------------------------------------------------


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
    tmp_path: Path,
    ann: Ann,
    result: GeneResult,
    outside: OutsideCall | None = None,
) -> dict[str, object]:
    annotation = _read(ann, tmp_path)
    source = PharmGkbSource(
        [],
        input_rows=1,
        dropped={},
        version="20261205",
        star=[(annotation, result, outside)],
    )
    (row,) = source.collect(_context(tmp_path)).rows
    assert row.variant is None and row.call is None
    return dict(row.statement)


def test_a_carried_hla_type_is_a_finding_in_the_sources_words(tmp_path: Path) -> None:
    s = _statement(
        tmp_path,
        ANTIEPILEPTICS,
        _result("HLA-B", "*15:02/*38:01", "*15:02 positive"),
        _hla("*15:02/*38:01", "*15:02/*38:01"),
    )
    assert (s["kind"], s["vid"], s["topic"], s["validity"]) == (
        "finding",
        None,
        "drugs",
        "moderate",
    )
    assert (s["statement_id"], s["source_level"], s["gene"]) == (
        "pharmgkb:1451809140",
        "ClinPGx level 2A",
        "HLA-B",
    )
    assert "a moderate level of evidence" in str(s["reason"])
    claim = json.loads(str(s["claim"]))
    assert claim["genotype_label"] == "*15:02/*38:01"
    assert claim["direction"] == "less favourable"
    assert claim["text"].startswith(
        "Patients with one or two copies of the HLA-B*15:02"
    )
    assert claim["genotype_share"] is None
    assert claim["drugs"] == [{"drug": "antiepileptics"}]


def test_an_hla_type_not_carried_is_a_quiet_non_finding(tmp_path: Path) -> None:
    s = _statement(
        tmp_path,
        ANTIEPILEPTICS,
        _result("HLA-B", "*35:08/*38:01", "*15:02 negative"),
        _hla("*35:08/*38:01", "*35:08/*38:01"),
    )
    assert s["kind"] == "non_finding"
    assert NOT_CARRIED in str(s["reason"])
    claim = json.loads(str(s["claim"]))
    assert (claim["genotype_label"], claim["direction"], claim["text"]) == (
        "*35:08/*38:01",
        None,
        None,
    )


@pytest.mark.parametrize(
    ("diplotype", "kind", "direction"),
    [
        ("*4/*6", "non_finding", "more favourable"),
        ("*5/*6", "finding", "less favourable"),
    ],
)
def test_the_verdict_comes_from_the_sentence_for_the_pair(
    tmp_path: Path, diplotype: str, kind: str, direction: str
) -> None:
    s = _statement(tmp_path, ISONIAZID, _result("NAT2", diplotype))
    assert s["kind"] == kind
    assert s["validity"] == "strong" and "a high level of evidence" in str(s["reason"])
    assert json.loads(str(s["claim"]))["direction"] == direction


@pytest.mark.parametrize(
    ("result", "ann", "why"),
    [
        (_result("NAT2", None, None, "NONE"), ISONIAZID, NO_DIPLOTYPE),
        (_result("NAT2", "*4/*6 or *5/*6"), ISONIAZID, NO_DIPLOTYPE),
        (_result("NAT2", "*4/*6", None), ISONIAZID, NO_DIPLOTYPE),  # no phenotype
        (_result("NAT2", "*7/*7"), ISONIAZID, NO_PAIR_TEXT),
        (_result("CYP2C19", "*1/*2"), CLOBAZAM, PAIR_NOT_READ),
    ],
)
def test_where_no_pair_is_matched_it_says_why(
    tmp_path: Path, result: GeneResult, ann: Ann, why: str
) -> None:
    s = _statement(tmp_path, ann, result)
    assert s["kind"] == "unassessed"
    assert why in str(s["reason"]) and why in NOT_CONCLUDED
    assert "direction unclear" in why
    claim = json.loads(str(s["claim"]))
    assert (claim["direction"], claim["text"]) == (None, None)
    assert claim["genotype_label"] == result.diplotype


def test_an_unresolved_outside_call_is_no_diplotype(tmp_path: Path) -> None:
    outside = OutsideCall(
        "HLA-B",
        "*15:02/*38:01",
        None,
        None,
        {"OptiType": "*15:02/*38:01", "T1K": "*35:08/*38:01"},
        False,
        "callers disagree",
    )
    s = _statement(
        tmp_path,
        ANTIEPILEPTICS,
        _result("HLA-B", "*15:02/*38:01", "*15:02 positive", "OUTSIDE"),
        outside,
    )
    assert s["kind"] == "unassessed" and NO_DIPLOTYPE in str(s["reason"])


def test_sentences_with_no_one_direction_are_shown_and_unclear(tmp_path: Path) -> None:
    ann = Ann(
        "1",
        "NAT2*4",
        "NAT2",
        "2A",
        ("*4",),
        category="Toxicity",
        texts=(
            (
                "Patients with at least one copy of the NAT2*4 allele may have an increased risk"
                " of rash as compared to patients with the *5 allele and a decreased risk of rash"
                " as compared to patients with the *6 allele."
            ),
        ),
    )
    s = _statement(tmp_path, ann, _result("NAT2", "*4/*6"))
    assert (s["kind"], PAIR_NO_DIRECTION in str(s["reason"])) == ("unassessed", True)
    assert "increased risk of rash" in str(json.loads(str(s["claim"]))["text"])


def test_the_store_and_the_runs_check_take_a_gene_level_statement(
    tmp_path: Path,
) -> None:
    """A statement with no variant has no call to check; an unassessed one on a gene PharmCAT
    called says its own reason, not that the store is inconsistent."""
    sources = [
        (ISONIAZID, _result("NAT2", "*7/*7")),  # no sentence: unassessed
        (
            ANTIEPILEPTICS,
            _result("HLA-B", "*15:02/*38:01", "*15:02 positive"),
        ),  # a finding
    ]
    star = [
        (
            _read(a, tmp_path),
            r,
            _hla("*15:02/*38:01", "*15:02/*38:01") if r.gene == "HLA-B" else None,
        )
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


@pytest.mark.parametrize(
    ("optitype", "t1k"),
    [
        ("*38:01/*07:02", "*38:02/*07:02"),  # OptiType: not carried, T1K: carried
        ("*38:02/*07:02", "*38:01/*07:02"),  # the other way
        ("*13:02/*07:02", "*13:01,*13:02/*07:02"),  # T1K cannot tell which of two
        ("*38:01/*07:02", "*38:01/?"),  # T1K dropped an allele
    ],
)
def test_an_hla_verdict_needs_both_callers_to_agree_on_the_type(
    tmp_path: Path, optitype: str, t1k: str
) -> None:
    """OptiType and T1K must agree only at the types PharmCAT reads (`PGX_HLA`); a type
    ClinPGx's text is about may be one they differ on, and then there is no verdict."""
    result = _result("HLA-B", optitype, "*15:02 negative")
    outside = _hla(optitype, t1k)
    assert outside.unresolved_reason is None  # the gene itself is resolved
    s = _statement(tmp_path, COTRIMOXAZOLE, result, outside)
    assert s["kind"] == "unassessed"
    assert (
        HLA_CALLERS_DIFFER in str(s["reason"]) and HLA_CALLERS_DIFFER in NOT_CONCLUDED
    )
    claim = json.loads(str(s["claim"]))
    assert (claim["direction"], claim["text"]) == (None, None)


def test_an_hla_verdict_is_unassessed_where_the_run_has_no_outside_call(
    tmp_path: Path,
) -> None:
    s = _statement(
        tmp_path,
        ANTIEPILEPTICS,
        _result("HLA-B", "*15:02/*38:01", "*15:02 positive"),
    )
    assert s["kind"] == "unassessed" and HLA_CALLERS_DIFFER in str(s["reason"])


@pytest.mark.parametrize(
    ("diplotype", "kind"),
    [("*38:02/*07:02", "finding"), ("*38:01/*07:02", "non_finding")],
)
def test_an_hla_verdict_is_given_where_both_callers_agree(
    tmp_path: Path, diplotype: str, kind: str
) -> None:
    result = _result("HLA-B", diplotype, "*15:02 negative")
    s = _statement(tmp_path, COTRIMOXAZOLE, result, _hla(diplotype, diplotype))
    assert s["kind"] == kind
