# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A withheld expanded-PGS result shows what it still holds, flagged (hidden values HV-23, HV-42, HV-43, HV-48; the project's ruling of 2026-11-29: "fix ALL hidden values that are calculated").

The engine computed a z-score and a percentile at every gate and then dropped them: below the coverage gate (HV-23), at the informative-missingness gate (HV-42, where the decided display is a bracket between the two bounds),
and at a panel's own minimum coverage (keratoconus, HV-43, which also holds a population prior and an absolute risk). Each is shown beside the reason, labeled research tier, cited to the score's own paper, readable without hover,
and in no tier, headline or total (ruling c). A computed card prints how close its score sat to the informative-missingness gate and where its frequencies came from (HV-48). SYNTHETIC genotypes only.
"""
from __future__ import annotations

import re
from math import sqrt

import pandas as pd
import pytest

from report.pages.polygenic import build_expanded_pgs_html
from risk import pgs_catalog as P


def _variants(n=100, weight=0.1, af=0.3):
    return [{"rsid": f"rs{i}", "chrom": "1", "pos": str(i), "effect_allele": "A", "other_allele": "G", "weight": weight, "af": af} for i in range(n)]


def _frame(genotypes: dict[str, str]) -> pd.DataFrame:
    return pd.DataFrame({"genotype": list(genotypes.values())}, index=list(genotypes))


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", re.sub(r"<style.*?</style>", " ", html, flags=re.S)))


# ── HV-23: below the coverage gate ───────────────────────────────────────────

def test_a_score_below_the_coverage_gate_holds_its_partial_estimate_and_still_has_no_percentile_of_its_own():
    variants = _variants()
    r = P.calculate_pgs(_frame({f"rs{i}": ("AG" if i % 5 < 3 else "GG") for i in range(20)}), variants)      # 20% callable
    assert r["status"] == "insufficient_data" and "percentile" not in r and "tier" not in r and "tier_class" not in r
    pe = r["partial_estimate"]
    raw = sum(0.1 * (1 if i % 5 < 3 else 0) for i in range(20))
    mean, var = 20 * 0.1 * 0.6, 20 * 0.01 * 2 * 0.3 * 0.7
    assert pe["z"] == pytest.approx((raw - mean) / sqrt(var), abs=1e-3) and 0 <= pe["percentile"] <= 100
    assert (pe["n_used"], pe["total"], pe["pct_callable"]) == (20, 100, 20.0)
    assert "Calculated from published data" in pe["flag"] and "not in any tier, headline or total" in pe["flag"]
    assert "tier" not in pe and "tier_class" not in pe, "an estimate is never given a tier"


# ── HV-42: the bracket between the two bounds ────────────────────────────────

def test_a_score_withheld_for_informative_missingness_holds_a_bracket_between_its_two_bounds():
    variants = _variants()
    r = P.calculate_pgs(_frame({f"rs{i}": "AG" for i in range(60)}), variants)      # 60 found, each carrying one copy: 1.0 against the 0.6 the frequencies predict
    assert r["informative_missingness"] is True and r["dose_ratio"] == pytest.approx(1.667, abs=1e-3) and "percentile" not in r
    br = r["bracket"]
    raw, mean_found, var_found = 6.0, 60 * 0.1 * 0.6, 60 * 0.01 * 2 * 0.3 * 0.7
    mean_all, var_all = 100 * 0.1 * 0.6, 100 * 0.01 * 2 * 0.3 * 0.7
    assert br["high"]["z"] == pytest.approx((raw - mean_found) / sqrt(var_found), abs=1e-3) and br["high"]["percentile"] > 99
    assert br["low"]["z"] == pytest.approx((raw - mean_all) / sqrt(var_all), abs=1e-3) and br["low"]["percentile"] == pytest.approx(50.0, abs=0.1)
    assert br["low"]["percentile"] <= br["high"]["percentile"] and "not found" in br["low"]["basis"] and "only the variants that were found" in br["high"]["basis"]
    assert (br["n_found"], br["total"], br["gate"]) == (60, 100, P.PGS_INFORMATIVE_MISSINGNESS_RATIO) and "tier" not in br and "not in any tier, headline or total" in br["flag"]


# ── HV-43: the panel's own minimum coverage, and the keratoconus prior ───────

KC = {"label": "Keratoconus", "absolute_risk_model": "keratoconus", "min_coverage_pct": 90}


def test_a_score_below_its_panels_own_minimum_keeps_its_partial_estimate_and_the_keratoconus_risk_at_it():
    computed = {"status": "computed", "z_score": 0.8, "percentile": 78.8, "n_variants_used": 20, "coverage": {"total": 36, "pct_callable": 55.6}, "tier": "Average", "tier_class": "tier-average"}
    out = P._enforce_min_coverage(computed, KC)
    assert out["status"] == "insufficient_data" and "percentile" not in out and "tier" not in out
    assert (out["partial_estimate"]["z"], out["partial_estimate"]["percentile"], out["partial_estimate"]["n_used"], out["partial_estimate"]["total"]) == (0.8, 78.8, 20, 36)
    risk = out["partial_absolute_risk"]
    assert 0 < risk["lifetime_risk"] < 0.05 and risk["validated_in"] == "European ancestry only" and "not in any tier" in risk["flag"]
    assert "partial_absolute_risk" not in P._enforce_min_coverage(computed, {"label": "x", "min_coverage_pct": 90}), "only the keratoconus score has an absolute-risk model"


def test_the_keratoconus_population_prior_is_the_value_and_range_the_program_holds_with_its_source():
    pp = P.keratoconus_population_prior()
    assert pp["lifetime_risk"] == pytest.approx(0.00138) and pp["low"] < pp["lifetime_risk"] < pp["high"] and pp["one_in"] == 725
    assert "PMID 31498247" in pp["source"] and pp["validated_in"] == "European ancestry only"


# ── the scoring file's own citation ──────────────────────────────────────────

def test_the_citation_is_read_from_the_scoring_files_header_and_is_empty_when_it_names_none(tmp_path):
    f = tmp_path / "PGS999999_hmPOS_GRCh37.txt"
    f.write_text("###PGS CATALOG SCORING FILE\n#pgs_id=PGS999999\n#citation=Doe J et al. J Test (2020). doi:10.1000/test\nchr_name\tchr_position\n", encoding="utf-8")
    assert P.pgs_citation(f) == "Doe J et al. J Test (2020). doi:10.1000/test"
    g = tmp_path / "PGS999998.txt"
    g.write_text("#pgs_id=PGS999998\nchr_name\tchr_position\n", encoding="utf-8")
    assert P.pgs_citation(g) == "" and P.pgs_citation(tmp_path / "missing.txt") == ""


# ── the page ─────────────────────────────────────────────────────────────────

CITE = "Doe J et al. J Test (2020). doi:10.1000/test"


def _epgs(result: dict, **panel) -> dict:
    return {"available": True, "headline_findings": [], "panels": {"x": {"label": "Test condition", "short": "TC", "pgs_id": "PGS999999", "citation": CITE, "population_lifetime_risk": "~1% lifetime",
                                                                          "result": result, **panel}}}


def test_the_page_prints_the_bracket_beside_the_reason_with_its_flag_and_source_in_text_not_on_hover():
    r = P.calculate_pgs(_frame({f"rs{i}": "AG" for i in range(60)}), _variants())
    html = build_expanded_pgs_html(_epgs(r))
    text = _text(html)
    assert "Calculated from published data" in text and "Percentile between 50th" in text and "and above the 99th" in text
    assert "1.67 times what the allele frequencies predict" in text and "a score above 1.5 is withheld" in text
    assert "not in any tier, headline or total" in text.replace("Not clinically supported; ", "") or "Not clinically supported; not in any tier, headline or total" in text
    assert f"PGS999999: {CITE}" in text
    assert 'title="' not in html.split('class="prs-estimate"')[1].split("</div>")[0], "readable without hover"
    assert 'class="prs-tier' not in html and "prs-card-na" in html, "no tier pill on a withheld card"


def test_the_page_prints_the_partial_percentile_of_a_card_below_the_coverage_gate_and_none_of_it_reaches_a_headline():
    r = P.calculate_pgs(_frame({f"rs{i}": ("AG" if i % 5 < 3 else "GG") for i in range(20)}), _variants())
    epgs = _epgs(r)
    epgs["headline_findings"] = [("x", epgs["panels"]["x"])]               # the module's own headline filter skips a result with no tier class; the section's does too
    html = build_expanded_pgs_html(epgs)
    text = _text(html)
    assert "Percentile about" in text and "from the 20 of 100 variants that could be read (20%)" in text and "Calculated from published data" in text
    assert "Elevated / High PGS Catalog findings" not in text


def test_the_page_prints_the_keratoconus_prior_and_the_risk_at_a_partial_percentile_where_the_score_was_withheld():
    prior = _epgs({"status": "insufficient_data", "reason": "None of the 36 scoring-file variants could be looked up.", "confidence": "none", "coverage": {"pct_callable": 0.0},
                   "population_prior": P.keratoconus_population_prior()}, min_coverage_pct=90)
    text = _text(build_expanded_pgs_html(prior))
    assert "Published PMID 31498247" in text and "Population prevalence about 0.14% (1.38 per 1,000; 1 in 725; published range 0.05% to 0.27%; European ancestry only)" in text
    assert "your score could not be computed (0% of loci read; 90% needed)" in text and "population figure, not yours" in text and "PMID 31498247" in text
    computed = {"status": "computed", "z_score": 1.2, "percentile": 88.6, "n_variants_used": 20, "coverage": {"total": 36, "pct_callable": 55.6}}
    kept = _epgs(P._enforce_min_coverage(computed, KC), min_coverage_pct=90)
    t2 = _text(build_expanded_pgs_html(kept))
    assert "Percentile about 89th" in t2 and "absolute lifetime risk would be" in t2 and "Not priced; not in any total" in t2


def test_a_computed_card_prints_how_close_it_sat_to_the_gate_where_its_frequencies_came_from_and_the_variants_used():
    variants = _variants(40)
    variants[0]["af"] = None                                                     # one with no frequency: left out, never a default (RC7 D-A-401)
    variants[1]["af"], variants[1]["af_source"] = 0.25, "gnomAD v4.1 nfe sidecar (PGS999999)"
    r = P.calculate_pgs(_frame({f"rs{i}": ("AG" if i % 2 else "GG") for i in range(40)}), variants)
    assert r["status"] == "computed" and r["af_provenance"] == {"the scoring file": 38, "gnomAD v4.1 nfe sidecar (PGS999999)": 1}
    assert r["n_without_frequency"] == 1
    text = _text(build_expanded_pgs_html(_epgs(r)))
    assert f"Carried dose: {r['dose_ratio']:.2f} times the frequency prediction (a score above 1.5 is withheld)" in text
    assert "38 from the scoring file" in text and "from the default" not in text
    assert "Variants used (39)" in text and f"PGS999999: {CITE}" in text      # the one with no frequency is left out
