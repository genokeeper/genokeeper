"""The polygenic score list (`genokeeper.prs.scores`): one score per condition of the track
design's slice 1d, each with its PGS Catalog evaluations, licence and topic."""

import csv
import re
from pathlib import Path

import pytest

from genokeeper.prs.scores import (
    MIXED,
    POPULATIONS,
    NotCovered,
    load_not_covered,
    load_research_scores,
    load_scores,
    parse_not_covered,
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

# Closing design, "Slice 3g", "Not covered", in its order.
NOT_COVERED = (
    ("urate", Topic.WELLNESS),
    ("apolipoprotein B", Topic.WELLNESS),
    ("migraine", Topic.RISKS),
    ("anxiety", Topic.RISKS),
    ("insomnia", Topic.RISKS),
    ("bipolar disorder", Topic.RISKS),
    ("chronotype", Topic.TRAITS),
    ("neuroticism", Topic.TRAITS),
    ("risk tolerance", Topic.TRAITS),
    ("educational attainment", Topic.TRAITS),
)

_SCORE = (
    '[[score]]\npgs_id = "PGS000001"\ncondition = "c"\ntrait_efo = "EFO_1"\n'
    'publication = "p"\ndevelopment_ancestry = "d"\nlicence = "l"\n'
    'evaluations = [["PPM000001", "EUR"]]\n'
)


def _not_covered(condition: str, topic: str = "risks") -> str:
    return f'[[not_covered]]\ncondition = "{condition}"\ntopic = "{topic}"\nwhy = "w"\n'


def test_every_condition_has_one_score() -> None:
    scores = load_scores()
    assert sorted(s.condition for s in scores) == sorted(CONDITIONS)
    assert len({s.pgs_id for s in scores}) == len(scores)
    assert all(re.fullmatch(r"PGS\d{6}", s.pgs_id) for s in scores)


def test_evaluation_ids_recorded() -> None:
    for score in load_scores():
        assert score.evaluations, score.pgs_id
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


def test_chosen_scores_list_their_independent_evaluations_in_other_ancestries() -> None:
    """BR-264: listed where the people tested took no part in building the score and the
    result is clear of chance; the two that fail it stay out, and with them "moderate"."""
    listed = {
        (s.condition, *evaluation)
        for s in load_scores()
        for evaluation in s.evaluations
    }
    assert listed >= {
        ("prostate cancer", "PPM022683", "CSA"),
        ("ischaemic stroke", "PPM014745", "EAS"),
        ("type 1 diabetes", "PPM030677", "CSA"),
        ("systemic lupus erythematosus", "PPM001919", "EAS"),
        ("diverticular disease", "PPM020790", "CSA"),
        ("diverticular disease", "PPM020791", "AFR"),
        ("height", "PPM015527", "CSA"),
        ("height", "PPM015529", "EAS"),
    }
    ancestries = {s.condition: s.evaluation_ancestry for s in load_scores()}
    # AUROC 0.55 (0.495 to 0.61); 194 people, on 4% of the score's variants.
    assert "AFR" not in ancestries["prostate cancer"]
    assert "MID" not in ancestries["vitamin D"]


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


def test_not_covered_list() -> None:
    entries = load_not_covered()
    assert [(e.condition, e.topic) for e in entries] == list(NOT_COVERED)
    assert all(e.why.strip() for e in entries)


def test_not_covered_never_names_a_chosen_condition() -> None:
    """A condition with a chosen score is never also not covered: refused, not written
    twice."""
    assert parse_not_covered(_SCORE + _not_covered("d")) == (
        NotCovered("d", Topic.RISKS, "w"),
    )
    with pytest.raises(ValueError, match="^c: a chosen score names it"):
        parse_not_covered(_SCORE + _not_covered("c"))
    crohn = _SCORE.replace('"c"', '"Crohn\'s disease"')
    with pytest.raises(ValueError, match="chosen score names it"):
        parse_not_covered(crohn + _not_covered("crohn's disease"))
    chosen = {s.condition for s in load_scores()}
    assert not chosen & {e.condition for e in load_not_covered()}


def test_not_covered_ids_are_unique_slugs() -> None:
    assert NotCovered("lipoprotein(a)", Topic.WELLNESS, "w").slug == "lipoprotein-a"
    assert NotCovered("Crohn's disease", Topic.RISKS, "w").slug == "crohn-s-disease"
    slugs = [e.slug for e in load_not_covered()]
    assert len(set(slugs)) == len(slugs) == 10
    assert all(re.fullmatch(r"[a-z0-9]+(-[a-z0-9]+)*", slug) for slug in slugs)
    with pytest.raises(ValueError, match="duplicate"):
        parse_not_covered(_not_covered("Hair colour") + _not_covered("hair-colour"))


def test_not_covered_unknown_topic_refused() -> None:
    with pytest.raises(ValueError, match="health"):
        parse_not_covered(_not_covered("d", topic="health"))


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
