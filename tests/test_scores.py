"""The polygenic score list (`genokeeper.prs.scores`): one score per condition of the track
design's slice 1d, each with its PGS Catalog evaluations, licence and topic."""

import csv
import math
import re
from pathlib import Path

import pytest

from genokeeper.prs.scores import (
    MIXED,
    POPULATIONS,
    load_research_scores,
    load_scores,
    parse_research_scores,
    parse_scores,
    topic_for,
)
from genokeeper.store.db import Topic

FIXTURES = Path(__file__).parent / "fixtures"

# Track design, slice 1d "Scores" (design decision 2026-10-19): heart and vessels,
# metabolism, cancer, neuro.
CONDITIONS = (
    "coronary artery disease",
    "atrial fibrillation",
    "hypertension",
    "type 2 diabetes",
    "LDL cholesterol",
    "body mass index",
    "prostate cancer",
    "colorectal cancer",
    "melanoma",
    "Alzheimer's disease",
    "Parkinson's disease",
    # Closing design, "Slice 3g" (design decision 2026-10-30): every candidate condition with a
    # score that passes the rule read strictly.
    "ischaemic stroke",
    "heart failure",
    "abdominal aortic aneurysm",
    "peripheral artery disease",
    "venous thromboembolism",
    "primary open-angle glaucoma",
    "chronic kidney disease",
    "gout",
    "osteoporosis (a bone-density score built so that a high percentile means lower bone mineral density, a higher osteoporosis risk)",
    "triglycerides",
    "HDL cholesterol",
    "age-related macular degeneration",
    "lung cancer",
    "pancreatic cancer",
    "thyroid cancer",
    "type 1 diabetes",
    "rheumatoid arthritis",
    "systemic lupus erythematosus",
    "multiple sclerosis",
    "Crohn's disease",
    "ulcerative colitis",
    "hypothyroidism",
    "asthma",
    "atopic dermatitis",
    "COPD",
    "gallstones",
    "diverticular disease",
    "chronic lymphocytic leukaemia",
    "multiple myeloma",
    "testicular cancer",
    "depression",
    "schizophrenia",
    "height",
    "vitamin D",
    # Added on 2026-12-27 by the same rule.
    "hip osteoarthritis",
    "knee osteoarthritis",
    "idiopathic pulmonary fibrosis",
    "actinic keratosis",
    "pelvic organ prolapse",
)

# Closing design, "Slice 3g", "Weak predictive power": tier 3, or a weak qualifying European
# evaluation.
WEAK = {
    "PGS004885",
    "PGS000134",
    "PGS002724",
    "PGS001790",
    "PGS002378",
    "PGS019980",
    "PGS019973",
    "PGS002755",
    "PGS001791",
}


_SCORE = (
    '[[score]]\npgs_id = "PGS000001"\ncondition = "c"\ntrait_efo = "EFO_1"\n'
    'publication = "p"\ndevelopment_ancestry = "d"\nlicence = "l"\n'
    'evaluations = [["PPM000001", "EUR"]]\n'
)


def test_every_condition_has_one_score() -> None:
    scores = load_scores()
    assert sorted(s.condition for s in scores) == sorted(CONDITIONS)
    assert len({s.pgs_id for s in scores}) == len(scores)
    assert all(re.fullmatch(r"PGS\d{6}", s.pgs_id) for s in scores)


def test_evaluation_ids_recorded() -> None:
    for score in load_scores():
        assert score.evaluations or score.uncounted_evaluations, score.pgs_id
        for ppm, ancestry in score.evaluations:
            assert re.fullmatch(r"PPM\d{6}", ppm), (score.pgs_id, ppm)
            assert ancestry in (*POPULATIONS, MIXED), (score.pgs_id, ancestry)
        assert score.evaluation_ancestry == {a for _, a in score.evaluations}
    # PGS Catalog's own ancestry words are not pgsc_calc's population codes: refused.
    text = (
        '[[score]]\npgs_id = "PGS000001"\ncondition = "c"\ntrait_efo = "EFO_1"\n'
        'publication = "p"\ndevelopment_ancestry = "d"\nlicence = "l"\n'
        'evaluations = [["PPM000001", "European"]]\n'
    )
    with pytest.raises(ValueError, match="European"):
        parse_scores(text)
    # None listed is allowed only beside one that is named with why it does not count.
    none = _SCORE.replace('[["PPM000001", "EUR"]]', "[]")
    with pytest.raises(ValueError, match="PGS000001"):
        parse_scores(none)
    (score,) = parse_scores(
        none + 'uncounted_evaluations = [["PPM000001", "EUR", "w"]]\n'
    )
    assert score.evaluation_ancestry == set()


def _rows(name: str) -> list[dict[str, str]]:
    lines = (FIXTURES / name).read_text().splitlines()
    return list(
        csv.DictReader((x for x in lines if not x.startswith("#")), delimiter="\t")
    )


_NO_EFFECT = {"ratio": 1.0, "AUROC": 0.5, "beta": 0.0, "z": 0.0}


def _too_small(row: dict[str, str]) -> bool:
    if row["cases"]:
        return int(row["cases"]) < 100
    if row["measure"] == "ratio":
        # No case count: the fewest cases an interval this narrow can come from.
        width = math.log(float(row["high"]) / float(row["low"]))
        return (2 * 1.96 / width) ** 2 < 100
    return int(row["people"]) < 1000


def _shows_no_effect(row: dict[str, str]) -> bool:
    """Whether the 95% interval includes no effect."""
    assert row["source"] != "none", f"no interval to judge by: {row}"
    return float(row["low"]) <= _NO_EFFECT[row["measure"]] <= float(row["high"])


def test_an_evaluation_that_fails_one_of_the_three_rules_cannot_lift_a_grade() -> None:
    """BR-264, BR-278, BR-290: enough people, a clear effect, and in each group at least one
    evaluation that is known or reasoned to be independent of the score. On the numbers of
    every evaluation of a chosen score: a new one needs its row in the fixture."""
    rows = {
        (r["pgs_id"], r["ppm"], r["ancestry"]): r for r in _rows("pgs_evaluations.tsv")
    }
    counted = {(s.pgs_id, *e) for s in load_scores() for e in s.evaluations}
    uncounted = {
        (s.pgs_id, *e[:2]): e[2] for s in load_scores() for e in s.uncounted_evaluations
    }
    assert set(rows) == counted | set(uncounted)
    known = {"cohorts", "paper", "reasoned"}
    assert {r["independent"] for r in rows.values()} <= {*known, "not known", "shared"}
    assert all(r["because"] for r in rows.values())
    weak = {k for k, r in rows.items() if _too_small(r) or _shows_no_effect(r)}
    clear = {(k[0], k[2]) for k in set(rows) - weak if rows[k]["independent"] in known}
    exact_test = {s.pgs_id: s.exact_test for s in load_scores()}
    for key, row in rows.items():
        alone = (key[0], key[2]) not in clear
        assert (key in weak or alone) == (key in uncounted), row
        assert row["independent"] != "shared" or key in uncounted, row
        if key in weak:
            size = f"{int(row['cases'] or row['people']):,}"
            assert size in uncounted[key], row
            if row["source"] != "none":
                unclear = "shows no clear effect" in uncounted[key]
                assert unclear == _shows_no_effect(row), row
        elif alone:
            assert "took part in building the score" in uncounted[key], row
            assert uncounted[key].endswith("is not known"), row
            assert exact_test[key[0]], row


def test_only_an_evaluation_with_enough_people_raises_the_grade() -> None:
    """BR-264: listed from 100 cases (1,000 people for a measured trait) on; another one leaves
    the group without a listed one."""
    listed = {
        (s.condition, *evaluation)
        for s in load_scores()
        for evaluation in s.evaluations
    }
    assert listed >= {
        ("ischaemic stroke", "PPM014745", "EAS"),
        ("systemic lupus erythematosus", "PPM001919", "EAS"),
        ("diverticular disease", "PPM020790", "CSA"),
        ("diverticular disease", "PPM020791", "AFR"),
        ("height", "PPM015527", "CSA"),
        ("height", "PPM015529", "EAS"),
    }
    uncounted = {
        (s.condition, group)
        for s in load_scores()
        for _, group, _ in s.uncounted_evaluations
    }
    assert uncounted == {
        ("hypertension", "EUR"),
        ("type 2 diabetes", "EAS"),
        ("atrial fibrillation", "CSA"),
        ("prostate cancer", "CSA"),
        ("prostate cancer", "AFR"),
        ("Parkinson's disease", "CSA"),
        ("ischaemic stroke", "AMR"),
        ("peripheral artery disease", "CSA"),
        ("peripheral artery disease", "MID"),
        ("peripheral artery disease", "EAS"),
        ("gout", "AFR"),
        ("triglycerides", "EAS"),
        ("type 1 diabetes", "CSA"),
        ("vitamin D", "MID"),
    }
    for score in load_scores():
        assert (
            not {g for _, g, _ in score.uncounted_evaluations}
            & score.evaluation_ancestry
        )
    with pytest.raises(ValueError, match="South Asian"):
        parse_scores(
            _SCORE
            + 'uncounted_evaluations = [["PPM000002", "South Asian", "9 cases"]]\n'
        )


def test_the_scores_that_lose_their_heaviest_variant() -> None:
    """BR-268: the share of the squared weights it holds, in percent, read from the files."""
    unread = {
        s.condition: s.heaviest_unread
        for s in (*load_scores(), *load_research_scores())
        if s.heaviest_unread is not None
    }
    assert unread == {
        "gallstones": 60,
        "chronic lymphocytic leukaemia": 40,
        "sex hormone-binding globulin (SHBG)": 75,
        "psoriasis": 68,
        "hair colour, light brown": 40,
        "MASLD (fatty liver disease)": 28,
        "endometrial cancer": 28,
        "prostate-specific antigen (PSA)": 18,
        "vitiligo": 17,
        "total protein": 10,
        "aspartate aminotransferase (AST)": 8,
        "creatinine": 7,
        "omega-3 fatty acids": 4,
    }
    for wrong in ("0", "101", '"60"', "true"):
        with pytest.raises(ValueError, match="PGS000001: heaviest_unread"):
            parse_scores(_SCORE + f"heaviest_unread = {wrong}\n")


def test_a_weak_score_names_the_more_exact_test_or_says_there_is_none() -> None:
    """Every research score and weak chosen one, but those for a laboratory test, whose mark
    already sends the reader to the laboratory."""
    research = load_research_scores()
    for score in (*(s for s in load_scores() if s.weak), *research):
        if score.lab_test:
            assert score.exact_test is None, score.condition
            continue
        told = score.exact_test or ""
        assert told.startswith(("the more exact test: ", "there is no ")), score.pgs_id
    tests = {s.condition: s.exact_test or "" for s in research}
    for condition, test in {
        "coeliac disease": "while still eating gluten",
        "MASLD (fatty liver disease)": "can miss a small amount",
        "intracranial aneurysm": "MR or CT angiography",
        "uterine fibroids": "ultrasound",
        "hearing loss": "hearing test",
        "years of education": "there is no",
    }.items():
        assert test in tests[condition], condition
    # A scan or biopsy is never offered to a healthy person because of a score.
    for condition in ("glioma", "intracranial aneurysm", "endometrial cancer"):
        assert "not for a score" in tests[condition], condition
    assert not [s.pgs_id for s in research if "exact test" in s.why]
    (coeliac,) = (s.why for s in research if s.condition == "coeliac disease")
    assert coeliac.startswith("Genokeeper's HLA-DQ result goes first")
    assert "most of these people never get the disease" in coeliac
    with pytest.raises(ValueError, match="PGS000001: exact_test"):
        parse_scores(_SCORE + 'exact_test = " "\n')


def test_licence_recorded() -> None:
    for score in load_scores():
        assert score.licence.strip(), score.pgs_id
        assert score.publication.strip() and score.development_ancestry.strip()


def test_topic_mapping_falls_back_to_research() -> None:
    assert topic_for("EFO_9999999") is Topic.RESEARCH
    assert topic_for("MONDO_0005010") is Topic.RISKS  # coronary artery disorder
    # Every chosen score's trait is mapped: a disease under risks, a measurement under
    # wellness, height under traits.
    topics = {s.trait_efo: s.topic for s in load_scores()}
    assert set(topics.values()) == {Topic.RISKS, Topic.WELLNESS, Topic.TRAITS}
    assert topics["EFO_0004340"] is Topic.WELLNESS  # body mass index
    assert topics["OBA_VT0001253"] is Topic.TRAITS  # body height
    assert topics["EFO_0009270"] is Topic.WELLNESS  # heel bone mineral density


def test_weak_scores_are_the_spec_list() -> None:
    scores = load_scores()
    assert {s.pgs_id for s in scores if s.weak} == WEAK
    assert all(s.weak is False for s in scores if s.pgs_id not in WEAK)


def test_a_score_names_the_one_sex_it_is_for() -> None:
    """The conditions of an organ only one sex has, and male-pattern baldness, whose score
    was built and tested in men; every other score is for anyone."""
    sexed = {s.condition: s.sex for s in load_scores() if s.sex is not None}
    assert sexed == {
        "prostate cancer": "male",
        "testicular cancer": "male",
        "pelvic organ prolapse": "female",
    }
    research = {s.condition: s.sex for s in load_research_scores() if s.sex is not None}
    assert research == {
        "male-pattern baldness": "male",
        "endometriosis": "female",
        "endometrial cancer": "female",
        "prostate-specific antigen (PSA)": "male",
        "benign prostatic hyperplasia": "male",
        "uterine fibroids": "female",
    }
    with pytest.raises(ValueError, match="PGS000001: sex 'men'"):
        parse_scores(_SCORE + 'sex = "men"\n')


def test_weak_must_be_boolean() -> None:
    assert parse_scores(_SCORE + "weak = true\n")[0].weak is True
    with pytest.raises(ValueError, match="PGS000001"):
        parse_scores(_SCORE + 'weak = "yes"\n')


def test_a_score_can_carry_a_caution() -> None:
    """What a decile cannot say by itself: a rare disease, or one that mostly comes from the
    sun, says so in the row and not only in the skill."""
    cautions = {s.condition: s.caution for s in load_scores() if s.caution}
    assert set(cautions) == {"idiopathic pulmonary fibrosis", "actinic keratosis"}
    assert "rare" in cautions["idiopathic pulmonary fibrosis"]
    assert "sun" in cautions["actinic keratosis"]
    with pytest.raises(ValueError, match="PGS000001: caution"):
        parse_scores(_SCORE + 'caution = " "\n')


# The substances a laboratory measures in blood, by the score's list.
LAB_TESTS = {"LDL cholesterol", "HDL cholesterol", "triglycerides", "vitamin D"}
RESEARCH_LAB_TESTS = {
    *("urate", "apolipoprotein B", "apolipoprotein A1", "calcium", "phosphate"),
    *("alanine aminotransferase (ALT)", "aspartate aminotransferase (AST)"),
    *("alkaline phosphatase (ALP)", "gamma-glutamyl transferase (GGT)"),
    *("total bilirubin", "albumin", "total protein", "C-reactive protein (CRP)"),
    *("creatinine", "glucose", "glycated haemoglobin (HbA1c)"),
    *("sex hormone-binding globulin (SHBG)", "thyroid-stimulating hormone (TSH)"),
    *("prostate-specific antigen (PSA)", "red blood cell count"),
    *("white blood cell count", "lymphocyte count", "monocyte count"),
    *("neutrophil count", "eosinophil count", "omega-3 fatty acids"),
    *("resistin", "cathepsin D", "galectin-3", "lipoprotein(a)"),
}


def test_the_scores_for_a_laboratory_test_are_marked() -> None:
    """Every score for what a laboratory measures in blood; no disease, no body measure."""
    chosen, research = load_scores(), load_research_scores()
    assert {s.condition for s in chosen if s.lab_test} == LAB_TESTS
    assert {s.condition for s in research if s.lab_test} == RESEARCH_LAB_TESTS
    with pytest.raises(ValueError, match="PGS000001: lab_test"):
        parse_scores(_SCORE + 'lab_test = "yes"\n')


_PEOPLE = {
    "EUR": "European",
    "CSA": "South Asian",
    "AFR": "African",
    "EAS": "East Asian",
    "AMR": "Hispanic or Latin American",
    "mixed": "mixed",
}


def test_a_laboratory_score_gives_each_ancestry_its_own_published_share() -> None:
    """The share in a row's text is the published one of the ancestry it names, and that
    evaluation is listed under that ancestry: a person is never given another group's
    accuracy as theirs, nor told that the catalog has no evaluation where it has one."""
    text = (FIXTURES / "pgs_lab_shares.tsv").read_text()
    table = (line for line in text.splitlines() if not line.startswith("#"))
    published = list(csv.DictReader(table, delimiter="\t"))
    scores = {s.pgs_id: s for s in load_research_scores() if s.lab_test}
    # Urate and apolipoprotein B name R2, not a share; TSH's range is its paper's abstract's.
    without = {"PGS004161", "PGS003492", "PGS012585"}
    assert {r["pgs_id"] for r in published} == set(scores) - without
    for r in published:
        score, people = scores[r["pgs_id"]], _PEOPLE[r["ancestry"]]
        assert (r["ppm"], r["ancestry"]) in score.evaluations, r
        value = float(r["value"])
        share = 100 * (value**2 if r["metric"] == "r" else value)
        shown = f"{share:.0f}" if share >= 2 else f"{share:.1f}".removesuffix(".0")
        first = re.search(r"about ([\d.]+)%", score.why)
        others = {
            name: number
            for number, name in re.findall(
                r"([\d.]+)% of (South Asian|African|East Asian|Hispanic or Latin American)",
                score.why,
            )
        }
        assert first is not None, score.why
        if r["ancestry"] in ("EUR", "mixed"):
            assert (first[1], people in score.why) == (shown, True), score.why
        else:
            assert others[people] == shown, score.why


# --- the research layer: scores outside the chosen set ---------------------------------------

_RESEARCH = """
[[score]]
pgs_id = "PGS000001"
condition = "chosen"
trait_efo = "EFO_1"
publication = "p"
development_ancestry = "d"
evaluations = [["PPM1", "EUR"]]
licence = "l"

[[research_score]]
pgs_id = "PGS000002"
condition = "ADHD"
trait_efo = "EFO_2"
publication = "p"
development_ancestry = "d"
evaluations = [["PPM2", "AMR"]]
licence = "l"
why = "evaluated only on behaviour scales"

[[research_score]]
pgs_id = "PGS000003"
condition = "ADHD"
trait_efo = "EFO_2"
publication = "p"
development_ancestry = "d"
evaluations = [["PPM3", "EUR"]]
licence = "l"
why = "evaluated only on questionnaires"
"""


def test_a_condition_can_hold_several_research_scores() -> None:
    research = parse_research_scores(_RESEARCH)
    assert [(s.pgs_id, s.condition) for s in research] == [
        ("PGS000002", "ADHD"),
        ("PGS000003", "ADHD"),
    ]
    assert research[0].why == "evaluated only on behaviour scales"
    assert research[0].evaluations == (("PPM2", "AMR"),)


@pytest.mark.parametrize(
    ("text", "match"),
    [
        (re.sub(r'why = "evaluated only on behaviour scales"\n', "", _RESEARCH), "why"),
        (_RESEARCH.replace('"evaluated only on behaviour scales"', '"  "'), "why"),
        (_RESEARCH.replace("PGS000002", "PGS000001"), "chosen"),
        (_RESEARCH.replace("PGS000003", "PGS000002"), "duplicate"),
        (_RESEARCH.replace('"PPM2", "AMR"', '"PPM2", "Hispanic"'), "ancestry"),
    ],
)
def test_a_wrong_research_score_is_refused(text: str, match: str) -> None:
    with pytest.raises(ValueError, match=match):
        parse_research_scores(text)


def test_the_research_list_is_separate_from_the_chosen_one() -> None:
    assert [s.pgs_id for s in parse_scores(_RESEARCH)] == ["PGS000001"]
    assert parse_research_scores("") == ()


def test_the_shipped_research_scores() -> None:
    """Every `[[research_score]]` of the packaged list parses (`why` included) and none
    repeats a chosen score."""
    research = load_research_scores()
    assert len(research) == 93
    chosen = {s.pgs_id for s in load_scores()}
    assert not {s.pgs_id for s in research} & chosen
    assert all(s.why.strip() and s.evaluations for s in research)
    assert sum(s.condition == "ADHD" for s in research) == 2  # several per condition
    assert {s.condition for s in research} >= {
        "autism spectrum disorder",
        "intelligence quotient",
        "years of education",
        "hand grip strength",
        "overweight and obesity",
    }
