"""One copy of a ClinVar variant placed by its own diseases' inheritance: each record's
conditions and MONDO ids are ClinVar's (GRCh38 release of 2026-12-08), each mode ClinGen's or
GenCC's (exports of 2026-12-13). No genotype here is a person's."""

from dataclasses import replace
from pathlib import Path
from typing import Any

import pytest
from fixtures.faf_mini import write_faf_table

from genokeeper.config import load_grading
from genokeeper.evidence.clingen import Curation
from genokeeper.evidence.clinvar import (
    BOTH_COPIES_NOTES,
    DOMINANT_NOTE,
    ENOUGH_NOTE,
    GENOTYPE_REASON,
    INHERITANCE_REASON,
    MATERNAL_REASON,
    NOT_BY_LOSS_NOTE,
    NOT_RULED_OUT_NOTE,
    ONE_COPY_NOTE,
    ONE_LOST_COPY_NOTES,
    PASSED_NOTE,
    X_LINKED_NOTE,
    ValidityGrade,
    grade_clinvar,
)
from genokeeper.evidence.disease import (
    DISPUTED_EITHER,
    DISPUTED_NOTE,
    DISPUTED_ONE_COPY,
    DISPUTED_UNKNOWN,
    Dominance,
    _disputed_copy,
    dominance,
    dominant_names,
    parse_clndisdb,
)
from genokeeper.evidence.frequency import FafTable
from genokeeper.genelists import load_gene_lists
from genokeeper.genotype.gvcf import Called
from genokeeper.genotype.reliability import Level, Reliability
from genokeeper.panel.build import Claim, ClaimSet
from genokeeper.phasing import Phase
from genokeeper.sources import RunContext
from genokeeper.sources.panel import ClaimsSource, grade_claim
from genokeeper.sources.promote import candidate_pairs, promote_compound_hets
from genokeeper.store.db import RowType

LISTS = load_gene_lists()
CLINVAR = "https://www.ncbi.nlm.nih.gov/clinvar/variation"
TWO = "criteria_provided,_multiple_submitters,_no_conflicts"


def _cur(mondo: str, *modes: str, word: str = "Definitive") -> Curation:
    return Curation(mondo, word, frozenset(modes))


CURATIONS = {
    "GJB2": [
        _cur("MONDO:0019497", "AR"),
        _cur("MONDO:0009076", "AR"),
        _cur("MONDO:0011103", "AD", word="Strong"),
        _cur("MONDO:0007852", "AD"),
    ],
    "HBB": [_cur("MONDO:0054801", "AD"), _cur("MONDO:0013517", "AR")],
    "HNRNPU": [_cur("MONDO:0033362", "AD")],
}
# GJB2 R75W (17011) and 35delG (17004): both name dominant and recessive deafness.
MIXED_IDS = (
    "MONDO:MONDO:0019497|MONDO:MONDO:0011103|MONDO:MONDO:0009076|MONDO:MONDO:0007852|."
)
MIXED_NAMES = (
    "Non-syndromic_genetic_hearing_loss|Autosomal_dominant_nonsyndromic_hearing_loss_3A"
    "|Autosomal_recessive_nonsyndromic_hearing_loss_1A"
    "|Palmoplantar_keratoderma_with_deafness_syndrome|not_provided"
)


def _of(gene: str, ids: str, names: str) -> Dominance:
    return dominance(parse_clndisdb(ids), names, CURATIONS.get(gene, []))


def _grade(gene: str, dosage: str = "1", **kw: Any) -> ValidityGrade:
    given: dict[str, Any] = {
        "clnsig": "Pathogenic",
        "clnrevstat": TWO,
        "gene_validity": "Definitive",
        "validity_matched": True,
        "lists": LISTS,
        "faf_grpmax": None,
        "grading": load_grading(),
    }
    return grade_clinvar(gene=gene, dosage=dosage, **(given | kw))


@pytest.mark.parametrize(
    ("gene", "ids", "names", "inheritance", "was"),
    [
        # {CLINVAR}/15322/: familial erythrocytosis 6, dominant; HBB is on Tier 3 as AR.
        (
            "HBB",
            "MedGen:C1|MONDO:MONDO:0054801",
            "not_provided|Erythro",
            None,
            "carrier",
        ),
        # {CLINVAR}/559858/: a dominant epilepsy; CGD calls HNRNPU recessive.
        ("HNRNPU", "MONDO:MONDO:0033362|.", "DEE_54|not_provided", "AR", None),
    ],
)
def test_one_copy_for_a_dominant_disease_is_a_risk(
    gene: str, ids: str, names: str, inheritance: str | None, was: str | None
) -> None:
    before = _grade(gene, inheritance=inheritance)
    assert (before.topic and str(before.topic)) == was
    grade = _grade(gene, inheritance=inheritance, dominance=_of(gene, ids, names))
    assert (str(grade.kind), str(grade.topic)) == ("finding", "risks")
    assert (str(grade.level), grade.reason) == ("strong", None)


def test_a_mixed_record_stays_carrier_and_names_the_dominant_disease() -> None:
    """The commonest recessive deafness allele, 35delG, and the dominant R75W cannot be
    told apart by their records, so neither becomes a risk."""
    grade = _grade("GJB2", dominance=_of("GJB2", MIXED_IDS, MIXED_NAMES))
    assert (str(grade.kind), str(grade.topic)) == ("finding", "carrier")
    names = (
        "Autosomal dominant nonsyndromic hearing loss 3A /"
        " Palmoplantar keratoderma with deafness syndrome"
    )
    assert grade.reason == DOMINANT_NOTE.format(names)
    # 35delG truncates, and ClinGen does not call one lost copy of GJB2 enough (BR-216).
    cut = replace(_of("GJB2", MIXED_IDS, MIXED_NAMES), loses=True)
    short = _grade("GJB2", dominance=cut)
    assert replace(short, reason=grade.reason) == grade
    assert short.reason == f"{grade.reason}; {NOT_BY_LOSS_NOTE}"
    scored = _grade("GJB2", dominance=replace(cut, enough=("deafness",)))
    assert NOT_BY_LOSS_NOTE not in str(scored.reason)
    assert (
        _grade("GJB2", "2", dominance=_of("GJB2", MIXED_IDS, MIXED_NAMES)).reason
        is None
    )


ENOUGH = Dominance(enough=("cancer",), scored=True, loses=True)


@pytest.mark.parametrize(
    ("dominance", "dosage", "reason"),
    [
        (Dominance(names=("b", "a", "c")), "1", ONE_COPY_NOTE.format("a / b and 1 more")),
        # The record's own disease comes first; ClinGen's score names none.
        (replace(ENOUGH, names=("a",)), "1", ONE_COPY_NOTE.format("a")),
        (ENOUGH, "1", ENOUGH_NOTE.format("a disease")),
        (replace(ENOUGH, enough=()), "1", ENOUGH_NOTE.format("a disease")),
        # Nothing is known where the variant may not lose the copy, or no source says enough.
        (replace(ENOUGH, loses=False), "1", INHERITANCE_REASON),
        (Dominance(loses=True), "1", INHERITANCE_REASON),
        (Dominance(), "1", INHERITANCE_REASON),
        # It is of one copy alone.
        (Dominance(names=("a",)), "2", INHERITANCE_REASON),
        (Dominance(names=("a",)), "unknown", f"{INHERITANCE_REASON}; {GENOTYPE_REASON}"),
    ],
)  # fmt: skip
def test_a_gene_of_no_one_inheritance_says_what_is_known_of_one_copy(
    dominance: Dominance, dosage: str, reason: str
) -> None:
    before = _grade("ATM", dosage)
    grade = _grade("ATM", dosage, dominance=dominance)
    assert grade.reason == reason
    assert (grade.kind, grade.topic, grade.level) == (before.kind, before.topic, before.level)  # fmt: skip


def test_a_mitochondrial_variant_keeps_its_reason() -> None:
    grade = _grade("MT-TL1", dominance=Dominance(names=("a",)))
    assert grade.reason == MATERNAL_REASON


def test_dominance_needs_every_named_disease() -> None:
    dominant = _cur("MONDO:1", "AD")
    gene = [dominant, _cur("MONDO:2", "AD", "AR"), _cur("MONDO:3", "SD")]
    gene.append(_cur("MONDO:4", "AD", word="Limited"))

    def of(*ids: int) -> tuple[bool, tuple[str, ...]]:
        text = "|".join(f"MONDO:MONDO:{i}" for i in ids)
        found = dominance(parse_clndisdb(text), "|".join(f"d{i}" for i in ids), gene)
        return found.only, found.names

    assert of(1) == (True, ("d1",))
    assert of(1, 2) == (False, ("d1", "d2"))
    assert of(1, 3) == (False, ("d1", "d3"))
    assert of(1, 9) == (False, ("d1",))  # a disease nobody gives a mode
    assert of(4) == (False, ())  # Limited: no curation to rest a mode on
    assert dominance(parse_clndisdb("."), "not_provided", gene) == Dominance()


def test_no_disease_clingen_rates_badly_is_named_dominant() -> None:
    """HBA2 15645 and TCAP 3752172: GenCC rates familial erythrocytosis 7 and hypertrophic
    cardiomyopathy 25 Strong and dominant; ClinGen rates the first Limited, and disputes
    hypertrophic cardiomyopathy for TCAP."""
    ery = Curation("MONDO:0054802", "Limited", frozenset({"AD"}), "erythrocytosis 7")
    hcm = Curation("MONDO:0005045", "Disputed", frozenset({"AD"}), "cardiomyopathy")
    form = Curation(
        "MONDO:0011843", "Strong", frozenset({"AD"}), "hypertrophic cardiomyopathy 25"
    )
    # TBC1D24: Limited for all of "nonsyndromic genetic hearing loss", number 65 included.
    loss = Curation(
        "MONDO:0019497",
        "Limited",
        frozenset({"AR"}),
        "nonsyndromic genetic hearing loss",
    )
    name65 = "autosomal dominant nonsyndromic hearing loss 65"
    n65 = Curation("MONDO:0014470", "Strong", frozenset({"AD"}), name65)
    pairs = ((ery, replace(ery, classification="Strong")), (hcm, form), (loss, n65))
    for rated, gencc in pairs:
        ids = [frozenset({gencc.mondo})]
        assert dominance(ids, "x", [rated, gencc], [rated]) == Dominance()
        assert dominance(ids, "x", [gencc]).only


def test_a_disease_called_recessive_is_not_dominant() -> None:
    """PNPT1 1705644: a submitter lists recessive hearing loss 70 as dominant."""
    ids = [frozenset({"MONDO:0013978"})]
    name = "Autosomal_recessive_nonsyndromic_hearing_loss_70"
    known = [Curation("MONDO:0013978", "Strong", frozenset({"AD"}))]
    assert dominance(ids, name, known) == Dominance()


def test_a_general_name_is_not_dominant_where_a_form_of_it_is_recessive() -> None:
    """TMC1 2735281, N467del, and 3895770 name "Non-syndromic genetic hearing loss" alone.
    ClinGen curates TMC1 for it once, as dominant; GenCC holds TMC1's recessive deafness 7,
    which is what the submissions describe."""
    general = Curation(
        "MONDO:0019497",
        "Definitive",
        frozenset({"AD"}),
        "nonsyndromic genetic hearing loss",
    )
    form = "autosomal {} nonsyndromic hearing loss {}"
    dominant = Curation(
        "MONDO:0011708", "Strong", frozenset({"AD"}), form.format("dominant", 36)
    )
    seven = Curation(
        "MONDO:0010967", "Definitive", frozenset({"AR"}), form.format("recessive", 7)
    )
    ids, known = [frozenset({"MONDO:0019497"})], [general, dominant, seven]
    assert not dominance(ids, "x", known, [general]).only
    # The dominant form by its own name; and the general one without a recessive form, or
    # with one held as both (DEPDC5's focal epilepsies).
    assert dominance([frozenset({"MONDO:0011708"})], "x", known, [general]).only
    assert dominance(ids, "x", [general, dominant], [general]).only
    both = replace(seven, modes=frozenset({"AD", "AR"}))
    assert dominance(ids, "x", [general, both], [general]).only


def test_the_note_names_two_diseases_at_most() -> None:
    names = ("c", "a", "b", "d")
    grade = _grade("GJB2", dominance=Dominance(names=names))
    assert grade.reason == DOMINANT_NOTE.format("a / b and 2 more")


@pytest.mark.parametrize(
    ("gene", "consequence", "topic"),
    [
        # {CLINVAR}/2133553/, A1133fs: SCN4A's periodic paralysis is a gain of function;
        # a lost copy is recessive myopathy's (PMID 26700687). ClinGen scores no lost copy.
        ("SCN4A", "SO:0001589|frameshift_variant", "carrier"),
        # {CLINVAR}/5906/: a missense follows its record's disease.
        ("SCN4A", "SO:0001583|missense_variant", "risks"),
        # A gene ClinGen scores 3, one lost copy is enough.
        ("HNRNPU", "SO:0001587|nonsense", "risks"),
    ],
)
def test_a_lost_copy_is_a_dominant_risk_only_where_clingen_says_so(
    tmp_path: Path, gene: str, consequence: str, topic: str
) -> None:
    disease = Curation("MONDO:0008224", "Definitive", frozenset({"AD"}), "paralysis")
    grade = _one_copy(tmp_path, gene, consequence, [disease], [disease])
    assert (str(grade.kind), str(grade.topic)) == ("finding", topic)
    assert ("also names a dominant" in str(grade.reason)) == (topic == "carrier")


@pytest.mark.parametrize(
    ("gene", "consequence", "kind", "topic"),
    [
        # {CLINVAR}/50819/ and 405 more: CGD calls DEPDC5 recessive, ClinGen scores it 3.
        ("DEPDC5", "SO:0001587|nonsense", "finding", "risks"),
        # A missense need not be a lost copy.
        ("DEPDC5", "SO:0001583|missense_variant", "non_finding", "None"),
        # No score 3; and a gene on ACMG's carrier list keeps the list's word.
        ("ALG9", "SO:0001587|nonsense", "non_finding", "None"),
        ("ABCB4", "SO:0001587|nonsense", "finding", "carrier"),
    ],
)
def test_a_lost_copy_clingen_calls_enough_is_a_risk_whatever_the_record_names(
    tmp_path: Path, gene: str, consequence: str, kind: str, topic: str
) -> None:
    """BR-254: the record names no disease anybody rates."""
    grade = _one_copy(tmp_path, gene, consequence, [], [])
    assert (str(grade.kind), str(grade.topic)) == (kind, topic)


FOCAL = Curation("MONDO:0005384", "Definitive", frozenset({"AD"}), "focal epilepsy")
LOST, MISSENSE = "SO:0001587|nonsense", "SO:0001583|missense_variant"
WITH_ENOUGH = ("ABCB4", "DEPDC5", "HNRNPU")


def _told(
    tmp_path: Path,
    gene: str,
    *variants: str,
    phase: Phase | None = None,
    dosages: str = "",
) -> list[tuple[str, str]]:
    """(topic, reason) of each of a woman's `variants` in `gene` as the run stores them:
    graded one by one, then placed by their pairs, all in `phase` (None: unphased)."""
    ctx = _context(tmp_path, gene, [FOCAL] if gene == "DEPDC5" else [], [])
    claims = [
        replace(
            _claim(gene, consequence),
            variation_id=n,
            pos=n,
            vid=f"GRCh38:chr17:{n}:A:G",
        )
        for n, consequence in enumerate(variants, 1)
    ]
    sure = Reliability(p_wrong=1e-5, level=Level.HIGH, flags=(), warnings=())
    graded = [
        (claim, replace(HET, dosage=dosage), sure)
        for claim, dosage in zip(claims, dosages or "1" * len(claims), strict=True)
    ]
    collected = [ClaimsSource(ClaimSet(claims, len(claims), {}), graded).collect(ctx)]
    given = (LISTS, ctx.inheritance, ctx.haploid)
    phases = dict.fromkeys(candidate_pairs(collected, *given), phase) if phase else {}
    (out,) = promote_compound_hets(collected, *given, phases)
    return [(str(r.statement["topic"]), str(r.statement["reason"])) for r in out.rows]


def _single(gene: str) -> str:
    """The last words of what one lost copy of `gene` means."""
    disease = "focal epilepsy" if gene == "DEPDC5" else "disease"
    return ONE_LOST_COPY_NOTES.get(gene) or ENOUGH_NOTE.format(disease)


def test_one_lost_copy_names_the_disease_and_who_falls_ill(tmp_path: Path) -> None:
    """BR-269: ClinVar 817281's condition is "not provided"; ClinGen names the disease."""
    ((topic, reason),) = _told(tmp_path, "DEPDC5", LOST)
    enough = ENOUGH_NOTE.format("focal epilepsy")
    assert topic == "risks"
    assert reason.endswith(f"{enough}; {ONE_LOST_COPY_NOTES['DEPDC5']}")
    # No source we hold says that a carrier of a lost HNRNPU may stay well.
    ((_, reason),) = _told(tmp_path, "HNRNPU", LOST)
    assert reason.endswith(ENOUGH_NOTE.format("disease"))
    # A badly rated disease is not named.
    badly = replace(FOCAL, classification="Limited", name="another epilepsy")
    assert dominant_names([FOCAL, badly]) == ("focal epilepsy",)


def test_a_variant_that_may_not_lose_the_copy_does_not_rule_the_disease_out(
    tmp_path: Path,
) -> None:
    """BR-269: ClinVar 934987, a missense in DEPDC5, stays no finding."""
    ((topic, reason),) = _told(tmp_path, "DEPDC5", MISSENSE)
    assert topic == "None"
    assert reason.endswith(NOT_RULED_OUT_NOTE.format("focal epilepsy"))
    # ALG9 has no score 3.
    ((_, reason),) = _told(tmp_path, "ALG9", MISSENSE)
    assert "one lost copy" not in reason


def test_one_lost_copy_of_abcb4_is_not_only_carrier_status(tmp_path: Path) -> None:
    ((topic, reason),) = _told(tmp_path, "ABCB4", LOST)
    assert (topic, reason.endswith(_single("ABCB4"))) == ("carrier", True)
    ((topic, reason),) = _told(tmp_path, "ABCB4", MISSENSE)
    assert (topic, "one lost copy" in reason) == ("carrier", False)


@pytest.mark.parametrize("gene", WITH_ENOUGH)
def test_two_lost_copies_are_never_told_what_one_means(
    tmp_path: Path, gene: str
) -> None:
    """In trans, as ClinVar 4846553 and 4846462 in ABCB4; two copies of one variant beside
    another are both copies too, whatever the phase."""
    for told in (
        _told(tmp_path, gene, LOST, LOST, phase=Phase.IN_TRANS),
        _told(tmp_path, gene, LOST, MISSENSE, phase=Phase.IN_TRANS),
        _told(tmp_path, gene, LOST, LOST, dosages="12"),
    ):
        for _, reason in told:
            assert "one lost copy" not in reason and "never fall ill" not in reason
            assert "does not rule" not in reason and "not known whether" not in reason
        assert BOTH_COPIES_NOTES.get(gene, "what losing both") in told[0][1]


@pytest.mark.parametrize("gene", WITH_ENOUGH)
def test_an_unknown_phase_says_what_one_and_both_copies_mean(
    tmp_path: Path, gene: str
) -> None:
    for told in (
        _told(tmp_path, gene, LOST, LOST),
        _told(tmp_path, gene, LOST, MISSENSE),
    ):
        assert [topic for topic, _ in told] == ["risks", "risks"]
        reason = told[0][1]
        frame, _, meant = reason.partition("; if one: ")
        assert frame.endswith("it is not known whether one or both copies are hit")
        one, _, both = meant.partition("; if both: ")
        assert one.endswith(_single(gene))
        assert BOTH_COPIES_NOTES.get(gene, "what losing both") in both
        assert all("does not rule" not in reason for _, reason in told)


@pytest.mark.parametrize("gene", WITH_ENOUGH)
def test_two_variants_on_one_copy_read_as_one_lost_copy(
    tmp_path: Path, gene: str
) -> None:
    told = _told(tmp_path, gene, LOST, MISSENSE, phase=Phase.IN_CIS)
    ((topic, _),) = _told(tmp_path, gene, LOST)
    assert (told[0][0], told[0][1].endswith(_single(gene))) == (topic, True)
    assert "if both" not in told[0][1]


def test_clingens_bad_rating_reaches_the_claims_dominance(tmp_path: Path) -> None:
    """HBA2's familial erythrocytosis 7: Limited by ClinGen, Strong and dominant by GenCC.
    One copy stays carrier status, and no text calls the disease dominant."""
    strong = Curation("MONDO:0008224", "Strong", frozenset({"AD"}), "erythrocytosis 7")
    limited = replace(strong, classification="Limited")
    grade = _one_copy(
        tmp_path, "HBA2", "SO:0001583|missense_variant", [limited], [limited, strong]
    )
    assert str(grade.topic) == "carrier"
    assert "dominant" not in str(grade.reason)


# {CLINVAR}/60763/ (PIK3R1, missense, an expert panel's), cut to three of its diseases.
AGM7 = Curation(
    "MONDO:0014083",
    "Limited",
    frozenset({"AR"}),
    "agammaglobulinemia 7, autosomal recessive",
)
SHORT = Curation("MONDO:0010026", "Definitive", frozenset({"AD"}), "SHORT syndrome")


def test_a_disease_clingen_rates_badly_does_not_speak_against_a_dominant_one() -> None:
    """Its supported diseases say what one copy means; one nobody rates still leaves the
    record undecided, and the badly rated one alone says nothing."""
    names = "SHORT_syndrome|Agammaglobulinemia_7,_autosomal_recessive|other"
    named = [frozenset({SHORT.mondo}), frozenset({AGM7.mondo})]
    known = [AGM7, SHORT]
    passed = ("Limited for agammaglobulinemia 7, autosomal recessive",)
    assert dominance(named, names, known, [AGM7]) == Dominance(
        True, ("SHORT syndrome",), passed
    )
    unrated = [*named, frozenset({"MONDO:0014222"})]
    assert not dominance(unrated, names, known, [AGM7]).only
    assert dominance(named[1:], names, known, [AGM7]) == Dominance()
    # Recessive by a source ClinGen does not contradict: a mixed record, as before.
    supported = replace(AGM7, classification="Strong")
    assert not dominance(named, names, [supported, SHORT], [SHORT]).only


@pytest.mark.parametrize(
    ("consequence", "kind"),
    [
        ("SO:0001583|missense_variant", "finding"),
        # {CLINVAR}/1452339/: ClinGen scores no lost copy of PIK3R1 (BR-194's limit).
        ("SO:0001587|nonsense", "non_finding"),
    ],
)
def test_one_copy_beside_a_badly_rated_disease_follows_the_supported_one(
    tmp_path: Path, consequence: str, kind: str
) -> None:
    grade = _one_copy(
        tmp_path,
        "PIK3R1",
        consequence,
        [AGM7],
        [AGM7, SHORT],
        named=(SHORT.mondo, AGM7.mondo),
    )
    assert str(grade.kind) == kind
    assert "ClinGen rates the gene Limited for agammaglobulinemia 7" in str(
        grade.reason
    )
    assert ("also names a dominant" in str(grade.reason)) == (kind == "non_finding")


PI3K = Curation(
    "MONDO:1060136",
    "Definitive",
    frozenset({"AD"}),
    "PIK3R1-related immunodeficiency and SHORT syndrome",
)
PANEL = "reviewed_by_expert_panel"


@pytest.mark.parametrize(
    ("clnrevstat", "named", "kind"),
    [
        # {CLINVAR}/3767319/, nonsense: the panel weighed what losing the end of it does.
        (PANEL, (SHORT.mondo, PI3K.mondo), "finding"),
        ("practice_guideline", (SHORT.mondo, PI3K.mondo), "finding"),
        (TWO, (SHORT.mondo, PI3K.mondo), "non_finding"),
        # {CLINVAR}/3385344/ names a disease no source gives a mode.
        (PANEL, ("MONDO:0018338", PI3K.mondo), "non_finding"),
    ],
)
def test_an_expert_panel_says_a_lost_copy_is_a_dominant_risk(
    tmp_path: Path, clnrevstat: str, named: tuple[str, ...], kind: str
) -> None:
    """Of a record whose diseases are all dominant (design decision, 2026-12-27)."""
    grade = _one_copy(
        tmp_path,
        "PIK3R1",
        "SO:0001587|nonsense",
        [AGM7, PI3K],
        [AGM7, PI3K, SHORT],
        named=named,
        clnrevstat=clnrevstat,
    )
    assert str(grade.kind) == kind


def test_a_risk_says_which_disease_was_passed_over(tmp_path: Path) -> None:
    """{CLINVAR}/60763/ names a disease ClinGen supports, so no other lifted it. One that
    was lifted says it already, and says it once."""
    note = PASSED_NOTE.format("Limited for agammaglobulinemia 7, autosomal recessive")
    missense = "SO:0001583|missense_variant"
    named = (AGM7.mondo, PI3K.mondo)
    rated = [AGM7, PI3K]
    grade = _one_copy(tmp_path, "PIK3R1", missense, rated, rated, named=named)
    assert (str(grade.kind), str(grade.level)) == ("finding", "strong")
    assert grade.reason == note
    lifted = _one_copy(
        tmp_path, "PIK3R1", missense, [AGM7], [AGM7, SHORT], (AGM7.mondo, SHORT.mondo)
    )
    assert str(lifted.reason).count("agammaglobulinemia 7") == 1


def test_a_rating_of_gencc_alone_still_leaves_a_record_undecided(
    tmp_path: Path,
) -> None:
    """{CLINVAR}/438050/, KLHL7, which ClinGen does not curate: GenCC's one "Supportive"
    for retinitis pigmentosa is no bad rating by ClinGen, so the disease counts."""
    rp42 = Curation("MONDO:0013052", "Strong", frozenset({"AD"}), "RP 42")
    rp = Curation("MONDO:0019200", "Limited", frozenset(), "retinitis pigmentosa")
    grade = _one_copy(
        tmp_path,
        "KLHL7",
        "SO:0001583|missense_variant",
        [rp42, rp],
        [rp42, rp],
        named=(rp42.mondo, rp.mondo),
        validity_source={"KLHL7": "GenCC"},
    )
    assert str(grade.kind) == "non_finding"


HET = Called("0/1", "1", RowType.PASS, 50, 30, (15, 15, 0), 0.5, ())


def _claim(gene: str, consequence: str) -> Claim:
    return Claim(
        variation_id=2133553,
        gene=gene,
        clnsig="Pathogenic",
        clnrevstat=TWO,
        disease_ids="MONDO:MONDO:0008224",
        condition="disease",
        chrom="chr17",
        pos=63_944_000,
        ref="A",
        alt="G",
        vid="GRCh38:chr17:63944000:A:G",
        rsid=None,
        consequence=consequence,
    )


def _context(
    tmp_path: Path,
    gene: str,
    rated: list[Curation],
    known: list[Curation],
    validity_source: dict[str, str] | None = None,
) -> RunContext:
    return RunContext(
        run_id="20261020T000000Z-abcdef",
        lists=LISTS,
        grading=load_grading(),
        curations={gene: rated},
        gene_level={gene: "Definitive"},
        faf=FafTable.open(write_faf_table(tmp_path / "faf")),
        ba1_exceptions=frozenset(),
        inheritance={gene: "AR"},
        male=False,
        haploid=lambda chrom, pos: False,
        source_version="20261208",
        diseases={gene: known},
        validity_source=validity_source or {},
        haploinsufficient=frozenset({"HNRNPU", "DEPDC5", "ABCB4"}),
    )


def _one_copy(
    tmp_path: Path,
    gene: str,
    consequence: str,
    rated: list[Curation],
    known: list[Curation],
    named: tuple[str, ...] = ("MONDO:0008224",),
    validity_source: dict[str, str] | None = None,
    clnrevstat: str = TWO,
) -> ValidityGrade:
    """One copy, in a woman, of a variant whose diseases are `named`, graded as a run grades it: `rated` ClinGen's curations of the gene, `known` both sources'."""
    claim = replace(
        _claim(gene, consequence),
        clnrevstat=clnrevstat,
        disease_ids="|".join(f"MONDO:{mondo}" for mondo in named),
        condition="|".join(["disease"] * len(named)),
    )
    ctx = _context(tmp_path, gene, rated, known, validity_source)
    return grade_claim(claim, HET, ctx, None)


@pytest.mark.parametrize(("gene", "level"), [("POLG", "strong"), ("CLCN2", "limited")])
def test_only_a_carrier_gene_passes_over_a_rating_of_another_disease(
    tmp_path: Path, gene: str, level: str
) -> None:
    """BR-203: ClinGen's one Limited rating is of a disease the record does not name. CLCN2,
    on no carrier list, keeps it."""
    leigh = Curation("MONDO:0009723", "Limited", frozenset({"AR"}), "Leigh syndrome")
    alpers = Curation("MONDO:0008758", "Definitive", frozenset({"AR"}), "Alpers")
    ctx = _context(tmp_path, gene, [leigh], [leigh, alpers])
    ctx = replace(ctx, gene_level={gene: "Limited"})
    claim = replace(
        _claim(gene, "SO:0001583|missense_variant"),
        disease_ids=f"MONDO:{alpers.mondo}",
    )
    two_copies = replace(HET, gt="1/1", dosage="2")
    assert str(grade_claim(claim, two_copies, ctx, None).level) == level


ONE_COPY = {
    ("AR",): DISPUTED_ONE_COPY,
    ("AD",): "",
    ("AD", "AR"): DISPUTED_EITHER,  # GJA1 2628335, one disease in both forms
    ("AD SD AR",): DISPUTED_EITHER,
    ("AR", ""): DISPUTED_UNKNOWN,  # CLCN2: its dominant disease has no mode in GenCC
    ("AD", ""): "",
}


@pytest.mark.parametrize(("modes", "told"), ONE_COPY.items())
def test_one_disputed_copy_needs_a_second_only_where_every_disease_is_recessive(
    modes: tuple[str, ...], told: str
) -> None:
    ids = [f"MONDO:{n}" for n in range(len(modes))]
    known = [Curation(i, "Definitive", frozenset(m.split()), i) for i, m in zip(ids, modes, strict=True)]  # fmt: skip
    assert _disputed_copy(known, frozenset(ids)) == told
    other = Curation("MONDO:9", "Definitive", frozenset({"AD"}), "not named")
    assert _disputed_copy([*known, other], frozenset(ids)) == told


@pytest.mark.parametrize("mode", ["AR", "AD"])
def test_a_claim_held_back_by_another_diseases_rating_alone_is_disputed(
    tmp_path: Path, mode: str
) -> None:
    """RASA1: ClinGen disputes Noonan syndrome there and rates nothing else. Its grade, and
    that of one copy in a recessive gene, no finding, stay."""
    noonan = Curation("MONDO:0018997", "Disputed", frozenset({"AD"}), "Noonan")
    own = Curation("MONDO:0008224", "Definitive", frozenset({mode}), "own disease")
    ctx = _context(tmp_path, "RASA1", [noonan], [noonan, own])
    ctx = replace(ctx, gene_level={"RASA1": "Disputed"}, inheritance={"RASA1": mode})
    claim = _claim("RASA1", "SO:0001583|missense_variant")
    note = DISPUTED_NOTE.format("own disease", "Noonan", "Disputed")
    two = replace(HET, gt="1/1", dosage="2")
    one, both = (grade_claim(claim, call, ctx, None) for call in (HET, two))
    recessive = mode == "AR"
    assert one.disputed == (f"{note}; {DISPUTED_ONE_COPY}" if recessive else note)
    assert both.disputed == note
    assert str(one.kind) == ("non_finding" if recessive else "finding")
    assert str(both.level) == "conflicting"
    # Not where something else holds it back too, nor at a copy nobody carries or read.
    unlike = [
        (replace(claim, clnsig="Conflicting_classifications_of_pathogenicity"), two, None),
        (replace(claim, clnrevstat="no_assertion_criteria_provided"), two, None),
        (claim, two, 0.2),
        (claim, replace(HET, gt="0/0", dosage="0"), None),
        (claim, replace(HET, gt="./.", dosage="unknown"), None),
    ]  # fmt: skip
    for other, call, faf in unlike:
        assert grade_claim(other, call, ctx, faf).disputed is None


def test_a_single_copy_that_is_no_finding_carries_the_note_too() -> None:
    """ALG9, on no carrier list: the skill explains the note there as well."""
    grade = _grade("ALG9", inheritance="AR", dominance=Dominance(names=("cysts",)))
    assert (str(grade.kind), grade.reason) == (
        "non_finding",
        DOMINANT_NOTE.format("cysts"),
    )


def test_a_recessive_sf_gene_keeps_the_lists_mode() -> None:
    """ACMG SF reports two variants there: one copy must not become its finding."""
    grade = _grade("MUTYH", dominance=Dominance(only=True, names=("x",)))
    assert str(grade.topic) == "carrier"


@pytest.mark.parametrize("gene", ["GLA", "OTC"])
def test_a_womans_copy_acmg_sf_reports_is_a_risk(gene: str) -> None:
    """ACMG SF v3.3, Table 1, footnote a (PMC12318660): heterozygous females are reported
    for Fabry disease and OTC deficiency."""
    grade = _grade(gene, male=False)
    assert (str(grade.kind), str(grade.topic)) == ("finding", "risks")
    assert grade.reason == X_LINKED_NOTE


@pytest.mark.parametrize("gene", ["DMD", "ABCD1", "CDKL5"])
def test_a_womans_other_x_linked_copy_is_carrier_with_a_note(gene: str) -> None:
    grade = _grade(gene, male=False)
    assert (str(grade.topic), grade.reason) == ("carrier", X_LINKED_NOTE)
    assert _grade(gene, "2", male=False).reason is None
    man = _grade(gene, male=True, haploid=True)
    assert X_LINKED_NOTE not in str(man.reason)


def test_a_chrm_claim_says_maternal() -> None:
    """m.3243A>G (`{CLINVAR}/9589/`): mitochondrial inheritance, "also known as maternal"
    (https://medlineplus.gov/genetics/understanding/inheritance/inheritancepatterns/)."""
    grade = _grade("MT-TL1", "2")
    assert grade.reason == MATERNAL_REASON
    assert _grade("NO_SUCH_GENE").reason == INHERITANCE_REASON
