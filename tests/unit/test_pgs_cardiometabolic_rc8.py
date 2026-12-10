# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC8 batch 1: the twelve cardiometabolic and liver scores are registered, licensed, validated by the Catalog's own evaluations, turned into a labeled
absolute risk only where a printed baseline and a per-SD effect exist, and each carries the priced test that would act on it. Offline: reads the
committed provenance files and module only."""
from __future__ import annotations

import contextlib
import io
import re
from math import exp, log

import pytest

with contextlib.redirect_stdout(io.StringIO()):
    from risk import pgs_catalog as P
from core import pgs_policy
from risk import pgs_cardiometabolic as C
from risk import pgs_quality as Q

WANTED = {"hyperlipidemia", "myocardial_infarction", "peripheral_artery_disease", "abdominal_aortic_aneurysm", "heart_failure", "venous_thromboembolism",
          "type_1_diabetes", "fatty_liver", "gallstones", "gout", "hypothyroidism", "osteoporosis"}


def test_the_twelve_conditions_are_registered_once_each_with_their_own_score():
    assert set(C.CARDIOMETABOLIC_CONDITIONS) == WANTED
    ids = [c["pgs_id"] for c in C.CARDIOMETABOLIC_CONDITIONS.values()]
    assert len(set(ids)) == 12
    for slug, c in C.CARDIOMETABOLIC_CONDITIONS.items():
        assert P.CONDITIONS[slug] is c and c["label"] and c["short"] and c["population_lifetime_risk"]


def test_no_new_score_replaces_an_existing_condition_and_mi_is_not_cad():
    others = {k for k in P.CONDITIONS if k not in C.CARDIOMETABOLIC_CONDITIONS}
    assert {"coronary_artery_disease", "type_2_diabetes"} <= others and not others & WANTED
    cad = P.CONDITIONS["coronary_artery_disease"]
    assert C.CARDIOMETABOLIC_CONDITIONS["myocardial_infarction"]["pgs_id"] != cad["pgs_id"]
    assert Q.label_trait_mismatch(cad["pgs_id"], cad["label"]) is None


def test_each_score_has_a_license_row_and_its_label_matches_its_catalog_trait():
    lic = pgs_policy.registry()
    for slug, c in C.CARDIOMETABOLIC_CONDITIONS.items():
        assert c["pgs_id"] in lic, slug
        assert Q.label_trait_mismatch(c["pgs_id"], c["label"]) is None, (slug, lic[c["pgs_id"]]["trait"])
        assert pgs_policy.decide(c["pgs_id"], commercial=False).allowed
        assert not pgs_policy.decide(c["pgs_id"], commercial=True).allowed


def test_the_rejected_cardiac_mri_scores_are_not_used():
    assert not {c["pgs_id"] for c in C.CARDIOMETABOLIC_CONDITIONS.values()} & {"PGS018409", "PGS018410", "PGS018412", "PGS000024"}


@pytest.mark.parametrize("slug", sorted(WANTED))
def test_the_effect_per_sd_is_the_catalogs_european_median(slug):
    c = C.CARDIOMETABOLIC_CONDITIONS[slug]
    perf = Q._performance().get(c["pgs_id"]) or {}
    if c.get("effect_label") == "Estimated":
        assert perf.get("effect_per_sd_median") is None and "Estimated from AUC" in c["sd_source"]
    else:
        assert perf["effect_per_sd_median"] == pytest.approx(c["effect_per_sd"], abs=0.01)


def test_validation_levels_follow_the_evaluations():
    high = {s for s, c in C.CARDIOMETABOLIC_CONDITIONS.items() if Q.validation_level(c["pgs_id"], 10_000)["validated"]}
    assert high == {"myocardial_infarction", "peripheral_artery_disease", "abdominal_aortic_aneurysm", "venous_thromboembolism", "type_1_diabetes",
                    "gallstones", "gout", "hypothyroidism"}


def test_the_absolute_risk_is_the_odds_scaled_by_the_per_sd_effect():
    r = C.absolute_lifetime_risk("venous_thromboembolism", 1.0)
    base, per = 0.081, 1.30
    odds = base / (1 - base) * exp(log(per))
    assert r["lifetime_risk"] == pytest.approx(odds / (1 + odds), abs=1e-5) and "Bell 2016" in r["basis"]
    assert C.absolute_lifetime_risk("venous_thromboembolism", 0.0)["lifetime_risk"] == pytest.approx(base, abs=1e-5)


def test_a_sex_specific_baseline_needs_the_sex_and_a_missing_one_gives_no_figure():
    assert C.absolute_lifetime_risk("myocardial_infarction", 0.0, "male")["lifetime_risk"] == pytest.approx(0.424, abs=1e-5)
    assert C.absolute_lifetime_risk("myocardial_infarction", 0.0, "female")["lifetime_risk"] == pytest.approx(0.249, abs=1e-5)
    assert C.absolute_lifetime_risk("myocardial_infarction", 0.0) is None
    for slug in ("hyperlipidemia", "abdominal_aortic_aneurysm", "type_1_diabetes"):
        assert C.absolute_lifetime_risk(slug, 1.5, "female") is None, slug


@pytest.mark.parametrize("slug", sorted(WANTED))
def test_every_condition_carries_a_priced_test_with_its_cms_source_and_no_drug(slug):
    d = C.CARDIOMETABOLIC_CONDITIONS[slug]["decision"]
    assert d["usd"] > 0 and d["year"] == 2026 and re.fullmatch(r"\d{5}", d["cpt"]) and "CMS" in d["schedule"]
    assert not re.search(r"statin|allopurinol|levothyroxine|bisphosphonate|anticoagul|insulin|dose|mg\b", d["test"], re.I)


def test_conditions_with_no_screening_test_say_so():
    for slug in ("venous_thromboembolism", "gallstones"):
        assert "no screening test is recommended" in C.CARDIOMETABOLIC_CONDITIONS[slug]["decision"]["test"]


def test_finish_panel_attaches_the_absolute_risk_only_to_a_calibrated_score():
    panel = {**C.CARDIOMETABOLIC_CONDITIONS["venous_thromboembolism"], "result": {"status": "computed", "z_score": 1.0, "confidence": "high"}}
    Q.finish_panel(panel, "female")
    assert panel["result"]["batch_absolute_risk"]["label"] == "Calculated from published data"
    # a dense score no null covers (a made-up ID) keeps its LD flag, so no absolute risk is attached to its uncalibrated z
    flagged = {**C.CARDIOMETABOLIC_CONDITIONS["gout"], "pgs_id": "PGS999999", "result": {"status": "computed", "z_score": 4.0,
               "range_flags": ["this score's 762,594 variants lie largely in linkage disequilibrium ..."], "coverage": {"total": 762_621}}}
    Q.finish_panel(flagged, "male")
    assert "batch_absolute_risk" not in flagged["result"]


def test_the_card_prints_the_labeled_risk_and_the_priced_test():
    from report.pages.polygenic import build_expanded_pgs_html
    panel = {**C.CARDIOMETABOLIC_CONDITIONS["venous_thromboembolism"],
             "result": {"status": "computed", "z_score": 1.0, "tier": "Elevated", "tier_class": "tier-elevated", "percentile": 84.1, "confidence": "high"}}
    Q.finish_panel(panel, "female")
    h = build_expanded_pgs_html({"available": True, "panels": {"venous_thromboembolism": panel}})
    assert "Estimated risk at this score" in h and "Calculated from published data" in h
    assert "$10.18" in h and "CPT 85379" in h and "no screening test is recommended" in h


def test_a_cancer_card_prints_its_absolute_risk_once():
    # the cancer card's own block prints the absolute risk (risk/pgs_cancers.py); the cardiometabolic line must not print a second one
    from report.pages.polygenic import build_expanded_pgs_html
    from risk.pgs_cancers import CANCER_CONDITIONS
    panel = {**CANCER_CONDITIONS["colorectal_cancer"],
             "result": {"status": "computed", "z_score": 1.0, "tier": "Elevated", "tier_class": "tier-elevated", "percentile": 84.1, "confidence": "high"}}
    Q.finish_panel(panel, "female")
    h = build_expanded_pgs_html({"available": True, "panels": {"colorectal_cancer": panel}})
    assert "Estimated risk at this score" not in h and "5.3%" not in h
    assert h.count("Absolute lifetime risk:") == 1 and "5.27%" in h


def test_the_card_prices_are_audited_true_prices_and_the_section_stays_in_scope():
    """Coordinator, 2026-12-03: no section exemption (it could hide a mismatch like E-10's). The test prices are on the audit's price allowlist,
    each with its CPT code, and the polygenic section stays in the audited scope."""
    from tools.audit.econ_parity import NON_ECONOMIC_SECTIONS, price_allowlist
    assert "expanded-pgs" not in NON_ECONOMIC_SECTIONS
    allow = price_allowlist({})
    for c in C.CARDIOMETABOLIC_CONDITIONS.values():
        assert float(round(c["decision"]["usd"])) in allow, c["label"]          # matched by rounded amount, as the audit matches


def test_every_dollar_figure_on_the_cards_equals_the_panel_data_to_the_cent():
    """The HTML and the result JSON the cards are drawn from cannot disagree: every $ figure in the section is a panel's own `decision` price,
    and every panel's price is printed."""
    from report.pages.polygenic import build_expanded_pgs_html
    panels = {}
    for slug, c in C.CARDIOMETABOLIC_CONDITIONS.items():
        p = {**c, "result": {"status": "computed", "z_score": 0.5, "tier": "Average", "tier_class": "tier-average", "percentile": 69.1,
                             "confidence": "high"}}
        Q.finish_panel(p, "female")
        panels[slug] = p
    h = build_expanded_pgs_html({"available": True, "panels": panels})
    shown = sorted(float(x.replace(",", "")) for x in re.findall(r"\$([0-9][0-9,]*\.[0-9]{2})", h))
    assert shown == sorted(float(p["decision"]["usd"]) for p in panels.values())


def test_fatty_liver_takes_an_effect_estimated_from_its_auc():
    """Coordinator, 2026-12-03 ("estimate, don't refuse"): binormal d = sqrt(2) x probit(AUC), OR per SD = e^d, labeled Estimated."""
    from math import sqrt
    from statistics import NormalDist
    c = C.CARDIOMETABOLIC_CONDITIONS["fatty_liver"]
    # score-only AUC 0.60 for any NAFLD (Fig. 6a), not the Catalog's 0.76 (severity, a covariate model)
    assert c["effect_per_sd"] == pytest.approx(exp(sqrt(2) * NormalDist().inv_cdf(0.60)), abs=0.01) and c["effect_label"] == "Estimated"
    assert "AUC 0.60" in c["sd_source"] and "not used" in c["sd_source"]
    panel = {**c, "result": {"status": "computed", "z_score": 1.0}}
    Q.finish_panel(panel, None)
    ar = panel["result"]["batch_absolute_risk"]
    assert ar["label"] == "Estimated" and ar["population_lifetime_risk"] == pytest.approx(0.371)


def test_the_vte_card_never_contradicts_the_factor_v_leiden_and_prothrombin_rows():
    """E-544: the score holds F5/F2 region variants but not rs6025 or rs1799963, which the report reads as single variants. The card says the
    two readings add, and never that the score includes them or that a low score offsets them."""
    c = C.CARDIOMETABOLIC_CONDITIONS["venous_thromboembolism"]
    note = c["single_variant_note"]
    assert "does not include factor V Leiden" in note and "rs6025" in note and "rs1799963" in note and "does not offset it" in note
    assert "this score includes" not in (c["population_lifetime_risk"] + note).lower()
    from report.pages.polygenic import build_expanded_pgs_html
    panel = {**c, "result": {"status": "computed", "z_score": -2.0, "tier": "Low", "tier_class": "tier-low", "percentile": 2.3, "confidence": "high"}}
    Q.finish_panel(panel, "female")
    assert "does not offset it" in build_expanded_pgs_html({"available": True, "panels": {"venous_thromboembolism": panel}})


def test_the_four_low_validation_cards_say_so_with_their_citation():
    for slug in ("hyperlipidemia", "heart_failure", "osteoporosis", "fatty_liver"):
        note = C.CARDIOMETABOLIC_CONDITIONS[slug]["validation_note"]
        assert note.startswith("Low validation (1 evaluation)") and "PMID" in note, slug
        assert not Q.validation_level(C.CARDIOMETABOLIC_CONDITIONS[slug]["pgs_id"], 10_000)["headline_eligible"], slug


def test_the_null_covers_all_twelve_scores_and_merges_beside_the_base_file():
    doc = Q._empirical_null()
    for c in C.CARDIOMETABOLIC_CONDITIONS.values():
        n = doc["scores"][c["pgs_id"]]
        assert n["n_genomes"] == 503 and n["sd"] > 0, c["pgs_id"]
    assert "PGS000014" in doc["scores"]                      # the base file's genome-wide five are still there


def test_leave_one_out_on_three_null_members_lands_near_their_truth():
    """E-547: NA12878, HG00096 and NA20502, scored from their own 1000G genotypes, against the other 502: within 0.15 SD on all twelve scores."""
    import json
    from pathlib import Path
    fx = json.loads((Path(__file__).resolve().parents[1] / "fixtures" / "pgs_empirical_null_cardiometabolic_members.json").read_text())
    assert set(fx["members"]) == {"NA12878", "HG00096", "NA20502"}
    for s, panels in fx["members"].items():
        assert len(panels) == 12, s
        for pid, m in panels.items():
            r = {"status": "computed", "raw_score_exact": m["raw"], "expected_mean": m["expected_mean"], "z_score": 0.0}
            Q.apply_empirical_null(r, pid, doc={"scores": {pid: {"mean": 0.0, "sd": m["sd_loo"], "n_genomes": 502}}})
            assert abs(r["z_score"] - m["truth_z"]) < 0.15, (s, pid, r["z_score"], m["truth_z"])


def test_a_sequencing_callset_reads_eleven_scores_near_truth_and_mi_is_held_low():
    """E-548: NA12878's DRAGEN 30x gVCF, scored at its own build, lands within 0.20 SD of its leave-one-out truth on eleven of twelve scores; MI
    (PGS000710) reads 0.48 SD off, so it keeps its calibrated z but is held at low confidence and out of the headline, and the basis says why."""
    doc = Q._empirical_null()
    assert "within 0.20 SD on eleven of twelve" in doc["scores"]["PGS004871"]["validation"]
    mi = {"status": "computed", "confidence": "high", "coverage": {"total": 183_566}, "raw_score_exact": 1.0, "expected_mean": 0.9, "z_score": 0.0}
    Q.apply_empirical_null(mi, "PGS000710")
    Q.cap_by_validation(mi, "PGS000710")
    assert mi["confidence"] == "low" and not mi["validation"]["headline_eligible"] and "E-548" in mi["validation"]["basis"]
    gout = {"status": "computed", "confidence": "high", "coverage": {"total": 762_621}, "raw_score_exact": 0.0, "expected_mean": 0.0, "z_score": 0.0}
    Q.apply_empirical_null(gout, "PGS004871")
    Q.cap_by_validation(gout, "PGS004871")
    assert gout["validation"]["headline_eligible"] and "30x sequencing callset" in gout["validation"]["basis"]
