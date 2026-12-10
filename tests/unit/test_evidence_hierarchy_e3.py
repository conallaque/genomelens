# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P0-3): one evidence hierarchy for every recommendation the report prints.

The report spoke in one confident voice: "Discuss autoimmune disease screening with your doctor" for PTPN22 R620W, though the
program's own record says no guideline ties an action to that allele; COMT, caffeine and diet lines beside the same record. Now
every recommendation line carries a rung of one hierarchy (clinical guideline: "Discuss with clinician"; established clinical
association: "Potentially relevant finding"; observational association: "Informational"; preliminary research: "Exploratory";
insufficient coverage: "Cannot assess"), assigned from a tier or source the program already records, never from the text and never
from a constant typed per item. The curated text is unchanged (the project's rows are deliberate); the grade stands beside it.

Each test fails on the code at batch 1 (0f5603ad), where no line carried a grade. Synthetic inputs only (the committed chip)."""
from __future__ import annotations

import contextlib
import io
import re
from pathlib import Path

import pytest

from core import evidence_hierarchy as eh
from core.evidence_hierarchy import ESTABLISHED, GUIDELINE, INSUFFICIENT, OBSERVATIONAL, PRELIMINARY

ROOT = Path(__file__).resolve().parents[2]

REVIEWER_PHRASES = ("Discuss with clinician", "Potentially relevant finding", "Informational", "Exploratory", "Cannot assess")


def test_the_five_rungs_carry_the_reviewers_phrases_in_order():
    assert eh.PHRASES == REVIEWER_PHRASES
    assert [r.rank for r in eh.RUNGS] == [1, 2, 3, 4, 5]
    assert len({r.key for r in eh.RUNGS}) == 5 and all(r.meaning for r in eh.RUNGS)


# ── the translation covers every tier the program records ────────────────────────────────────────────────────────────────
def test_every_recorded_supplement_tier_has_a_rung():
    from wellness import supplement_dashboard as dash
    from wellness import supplement_safety as safety
    from wellness import supplements as sup
    recorded = set(dash._EVIDENCE)                                                  # the dashboard's own vocabulary
    recorded |= {ev["evidence_tier"] for ev in sup.RULE_EVIDENCE.values()}          # every single-SNP rule's tier
    recorded |= {safety.EV_GUIDELINE, safety.EV_CASE_SERIES, safety.EV_CASE_REPORTS, sup.EV_ASSOCIATION, sup.EV_NO_ASSOCIATION,
                 sup.EV_TRIAL}
    missing = recorded - set(eh.RECORDED_TIERS["supplement"])
    assert not missing, f"a recorded evidence tier with no rung: {sorted(missing)}"
    stale = set(eh.RECORDED_TIERS["supplement"]) - recorded
    assert not stale, f"a rung for a tier nothing records: {sorted(stale)}"


@pytest.mark.parametrize("tier, rung", [
    ("guideline", GUIDELINE), ("measured_deficiency", GUIDELINE), ("measured_excess", GUIDELINE), ("measured_borderline", GUIDELINE),
    ("trial_supported", ESTABLISHED), ("association_only", OBSERVATIONAL),
    ("no_established_association", PRELIMINARY), ("case_series", PRELIMINARY), ("case_reports", PRELIMINARY),
    ("expert_review", PRELIMINARY)])
def test_a_supplement_tier_maps_to_its_rung(tier, rung):
    assert eh.grade_supplement({"evidence_tier": tier, "decision": "genotype_suggested"}).rung is rung


def test_an_unrecorded_or_unknown_tier_is_never_guessed_upward():
    for card in ({}, {"evidence_tier": ""}, {"evidence_tier": "strong"}, {"evidence_tier": "A_proven"}):
        g = eh.grade_supplement(card)
        assert g.rung is INSUFFICIENT and "no evidence tier" in g.basis


def test_a_measurement_in_the_persons_own_labs_is_a_clinical_result():
    g = eh.grade_supplement({"basis": "measured_lab", "evidence_tier": "measured_deficiency", "decision": "recommended_by_measurement"})
    assert g.rung is GUIDELINE and "your bloodwork" in g.basis
    # a product's "essential" label is a priority, not an evidence tier: it never raises the rung
    assert eh.grade_supplement({"tier": "essential", "evidence_tier": "association_only"}).rung is OBSERVATIONAL


# ── the variant lines ────────────────────────────────────────────────────────────────────────────────────────────────────
def _row(gene, significance="high", **kw):
    return {"gene": gene, "variant_name": "v", "significance": significance, "risk_copies": 1, "recommendation": "Discuss this.", **kw}


def test_a_gene_with_a_pharmacogenomic_guideline_for_the_phenotype_is_discuss_with_clinician():
    g = eh.grade_variant(_row("CYP2C19"), pgx_genes={"CYP2C19": "clopidogrel"})
    assert g.rung is GUIDELINE and "clopidogrel" in g.basis and "CYP2C19" in g.basis


def test_the_curated_significance_never_raises_a_rung():
    for sig in ("high", "moderate", "low"):
        assert eh.grade_variant(_row("LCT", sig)).rung is OBSERVATIONAL
        assert eh.grade_variant(_row("COMT", sig), no_guideline_action=True).rung is OBSERVATIONAL


def test_clinvar_pathogenic_raises_a_rung_only_on_that_record():
    assert eh.grade_variant(_row("BRCA2"), clinvar_genes=["BRCA2"], acmg_genes=["BRCA2"]).rung is GUIDELINE
    assert eh.grade_variant(_row("MEFV"), clinvar_genes=["MEFV"], acmg_genes=["BRCA2"]).rung is ESTABLISHED
    assert eh.grade_variant(_row("BRCA2")).rung is OBSERVATIONAL                      # no ClinVar record in this run


def test_a_locus_the_program_could_not_read_cleanly_cannot_be_assessed():
    g = eh.grade_variant(_row("CFTR", unresolved=True, unresolved_reason="an insertion or deletion cannot be counted"))
    assert g.rung is INSUFFICIENT and "insertion" in g.basis


@pytest.fixture(scope="module")
def chip():
    """The committed synthetic chip (data/test_genome.txt, not a person), read as the pipeline reads it."""
    with contextlib.redirect_stdout(io.StringIO()):
        from pipeline.common import parse_dna_file
        return (parse_dna_file(str(ROOT / "data" / "test_genome.txt")),)


# ── supplements ──────────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def stack(chip):
    from wellness import supplements as sup
    with contextlib.redirect_stdout(io.StringIO()):
        return sup.build_supplement_stack(snps_df=chip[0])


def _products(stack):
    from wellness import supplements as sup
    return [r for t in sup.POSITIVE_TIERS for r in stack["tiers"].get(t, [])]


def test_every_supplement_product_is_graded_from_its_recorded_tier(stack):
    prods = _products(stack)
    assert prods, "the synthetic chip yields supplement products"
    for r in prods:
        g = eh.grade_supplement(r)
        assert g.rung is not INSUFFICIENT, (r.get("name"), r.get("evidence_tier"))


def test_the_supplement_surfaces_show_the_grade_beside_every_product(stack):
    from wellness import supplement_dashboard as dash
    from wellness import supplements as sup
    n = len(_products(stack))
    classic = sup.render_classic_report_section(stack)
    compact = dash.render_report_section(stack)
    for name, html in (("classic report section", classic), ("compact report section", compact)):
        assert html.count('data-evidence="') >= n, (name, html.count('data-evidence="'), n)
        assert all(f">{p}<" in html or p not in REVIEWER_PHRASES[3:] for p in REVIEWER_PHRASES[2:3]), name
    # an association-only product (COMT, caffeine, ...) reads Informational, whatever its "essential" label says
    assert 'data-evidence="observational"' in compact and ">Informational<" in compact


def test_a_supplement_the_stack_calls_essential_on_an_association_is_still_informational(stack):
    essential = [r for r in stack["tiers"].get("essential", []) if r.get("evidence_tier") == "association_only"]
    for r in essential:
        assert eh.grade_supplement(r).rung is OBSERVATIONAL




# ── the priority word follows the grade ──────────────────────────────────────────────────────────────────────────────────
def _card(**kw) -> dict:
    return {"name": "Test product", "dose": "1 capsule", "timing": "daily", "form": "capsule", "category": "Mood", "snps": [],
            "monthly_cost_usd": 10, "reasoning": "r", "product_id": "p", "decision": "genotype_suggested", **kw}


@pytest.mark.parametrize("tier", ["essential", "recommended", "optional"])
def test_an_association_never_reads_as_a_priority_word(tier):
    """The review: 'essential' beside a COMT magnesium product that rests on an association. The word shown is Candidate."""
    for evidence in ("association_only", "no_established_association", "case_series", ""):
        g = eh.grade_supplement({"tier": tier, "evidence_tier": evidence})
        assert eh.display_priority(tier, tier.title(), g) == eh.CANDIDATE, (tier, evidence)


@pytest.mark.parametrize("tier", ["essential", "recommended", "optional"])
def test_a_measured_or_trial_supported_product_keeps_its_rules_word(tier):
    for card in ({"basis": "measured_lab", "evidence_tier": "measured_deficiency"}, {"evidence_tier": "trial_supported"},
                 {"evidence_tier": "guideline"}):
        assert eh.display_priority(tier, tier.title(), eh.grade_supplement({"tier": tier, **card})) == tier.title(), (tier, card)


def test_only_the_three_positive_priority_words_are_restated():
    """A safety tier (avoid, caution, indicated) or an informational note says what it is whatever its evidence: never a Candidate."""
    weak = eh.grade_supplement({"evidence_tier": "association_only"})
    for tier in ("avoid", "caution", "indicated", "informational", "chip_gap"):
        assert eh.display_priority(tier, "Label", weak) == "Label"


def test_the_dashboard_cards_row_and_counters_use_the_graded_word_and_the_payload_tier_is_unchanged():
    from wellness import supplement_dashboard as dash
    assoc = _card(name="Magnesium glycinate", tier="essential", basis="genotype", evidence_tier="association_only")
    lab = _card(name="Vitamin D3", tier="essential", basis="measured_lab", evidence_tier="measured_deficiency",
                decision="recommended_by_measurement", product_id="d")
    result = {"status": "ok", "tiers": {"essential": [assoc, lab], "recommended": [], "optional": [], "informational": [], "avoid": [],
                                        "caution": [], "indicated": []}}
    assert assoc["tier"] == "essential" and lab["tier"] == "essential"
    badge_assoc, badge_lab = dash._tier_badge("essential", assoc), dash._tier_badge("essential", lab)
    assert ">Candidate<" in badge_assoc and ">Essential<" not in badge_assoc
    assert ">Essential<" in badge_lab and "Candidate" not in badge_lab
    assert dash._tier_badge("essential") == badge_lab                       # a caller that passes no card is unchanged
    counts, candidates = dash._priority_counts(result)
    assert dict((label, n) for label, n, _c in counts) == {"Essential": 1, "Recommended": 0, "Optional": 0} and candidates == 1
    assert dash._priority_word("essential", assoc) == "Candidate" and dash._priority_word("essential", lab) == "Essential"
    html = dash.render_report_section(result)
    row = re.sub(r"<[^>]+>", " ", html[html.index("Magnesium glycinate"):html.index("Vitamin D3")])
    assert "Candidate" in row and "Essential" not in row                    # the compact row: the word follows the grade
    assert "Essential" in re.sub(r"<[^>]+>", " ", html[html.index("Vitamin D3"):])
    assert assoc["tier"] == "essential"                                     # rendering never rewrites the record


def test_a_group_of_only_candidates_is_headed_as_candidates_a_mixed_group_keeps_its_word():
    from wellness import supplement_dashboard as dash
    assoc = _card(name="Magnesium glycinate", tier="essential", basis="genotype", evidence_tier="association_only", product_id="m")
    lab = _card(name="Vitamin D3", tier="recommended", basis="measured_lab", evidence_tier="measured_deficiency",
                decision="recommended_by_measurement", product_id="d")
    result = {"status": "ok", "tiers": {"essential": [assoc], "recommended": [lab], "optional": [], "informational": [], "avoid": [],
                                        "caution": [], "indicated": []}}
    html = dash._sec_products(result)[1]
    assert "Candidates, essential priority (1)" in html
    assert "Recommended (1)" in html


def test_the_classic_report_row_shows_candidate_for_an_association_and_keeps_the_word_for_a_measurement():
    from wellness import supplements as sup
    assoc = _card(tier="essential", basis="genotype", evidence_tier="association_only")
    lab = _card(tier="recommended", basis="measured_lab", evidence_tier="measured_deficiency", decision="recommended_by_measurement")
    assert sup._priority_word("essential", assoc) == "Candidate"
    assert sup._priority_word("recommended", lab) == "recommended"
    assert sup._priority_word("informational", assoc) == "informational"
