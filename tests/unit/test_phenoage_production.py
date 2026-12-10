# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PhenoAge through the real production path, not a helper.

WHAT FAILED IN PRODUCTION. A complete, correctly-united nine-marker panel
produced no biological age. The value was present and right; the field was
called `lymphocyte_pct`, and the hardcoded alias list at the call site knew
`lymphocyte_percent` / `lymph_pct` / `lymphocytes_percent` and not that. The
report then said "lymphocyte % was not supplied" while listing
`lymphocyte_pct` under `unrecognized` -- two halves of one answer, neither
pointing at the other. And because PhenoAge was the only composite index,
the section that would have explained the refusal was itself gated behind
`available`, so the reader saw nothing at all.

Everything here runs through `compare_bloodwork` and
`render_bloodwork_html` -- the functions `pipeline.py` imports -- reading a
real JSON file from disk. A unit test on `_phenoage_core` would have passed
throughout the outage.
"""
from __future__ import annotations

import json
import math
import os
import re

import pytest

from wellness import phenoage_inputs as pai
from wellness.bloodwork import (_phenoage_core, compare_bloodwork,
                                render_bloodwork_html)

#: A complete, physiologically ordinary panel in canonical units. Synthetic:
#: no participant's values appear here.
PANEL = {
    "albumin": 4.4, "creatinine": 1.12, "fasting_glucose": 90.0,
    "crp": 0.26, "lymphocyte_pct": 38.0, "mcv": 87.0, "rdw": 13.4,
    "alp": 62.0, "wbc": 5.3,
}
AGE = 26.0


def _run(tmp_path, labs, age=AGE, meta=None):
    fp = tmp_path / "labs.json"
    fp.write_text(json.dumps(labs))
    m = {"age": age}
    m.update(meta or {})
    return compare_bloodwork(str(fp), None, None, m)


def _bio(result):
    return ((result.get("clinical") or {}).get("advanced") or {}).get(
        "biological_age")


def _gap(result):
    return ((result.get("clinical") or {}).get("advanced") or {}).get(
        "biological_age_unavailable") or {}


def _rendered_age(html):
    m = re.search(r"biological age is <strong>([\d.]+)</strong>", html)
    return float(m.group(1)) if m else None


# ── the independent oracle ──────────────────────────────────────────────

def _oracle(albumin_gdl, creatinine_mgdl, glucose_mgdl, crp_mgL,
            lymph_pct, mcv, rdw, alp, wbc, age):
    """Levine et al., Aging 2018, doi:10.18632/aging.101414.

    Transcribed from the published equation, independently of the
    production function. Production converts US clinical units to the SI
    units the coefficients use; this does the same conversion from the
    paper's own statement of it, so a conversion error in production
    shows up as a mismatch rather than canceling out.
    """
    alb = albumin_gdl * 10.0            # g/dL -> g/L
    creat = creatinine_mgdl * 88.4017   # mg/dL -> umol/L
    glu = glucose_mgdl / 18.0182        # mg/dL -> mmol/L
    crp = crp_mgL / 10.0                # mg/L -> mg/dL
    xb = (-19.9067
          - 0.0336 * alb + 0.0095 * creat + 0.1953 * glu
          + 0.0954 * math.log(crp) - 0.0120 * lymph_pct + 0.0268 * mcv
          + 0.3306 * rdw + 0.00188 * alp + 0.0554 * wbc + 0.0804 * age)
    g = 0.0076927
    m = 1.0 - math.exp(-math.exp(xb) * (math.exp(120 * g) - 1.0) / g)
    pheno = 141.50225 + math.log(-0.00553 * math.log(1.0 - m)) / 0.090165
    return xb, m, pheno


VECTORS = [
    ("healthy 40", (4.5, 1.00, 90, 0.5, 30, 90, 13.0, 65, 5.5, 40)),
    ("adverse 40", (4.0, 1.10, 130, 5.0, 20, 92, 15.5, 120, 9.0, 40)),
    ("panel", (4.4, 1.12, 90, 0.26, 38, 87, 13.4, 62, 5.3, 26.0)),
    ("elderly 75", (3.8, 1.30, 110, 3.0, 22, 94, 14.8, 95, 7.5, 75)),
    ("low crp", (4.6, 0.80, 82, 0.1, 35, 88, 12.5, 50, 4.5, 30)),
    ("high crp", (3.5, 2.00, 200, 50.0, 10, 100, 17.0, 200, 15.0, 65)),
]


@pytest.mark.parametrize("name,v", VECTORS, ids=[n for n, _v in VECTORS])
def test_production_matches_an_independent_oracle(name, v) -> None:
    _xb, m_oracle, pheno_oracle = _oracle(*v)
    pheno_prod, m_prod = _phenoage_core(*v)
    assert pheno_prod == pytest.approx(pheno_oracle, abs=1e-9), name
    assert m_prod == pytest.approx(m_oracle, abs=1e-12), name


def test_the_intercept_is_the_published_value() -> None:
    """Production carried -19.907; the paper gives -19.9067. The rounding
    biased every result by a constant +0.0033 years, and the test that
    should have caught it carried the same rounding."""
    v = VECTORS[0][1]
    assert _phenoage_core(*v)[0] == pytest.approx(_oracle(*v)[2], abs=1e-9)


# ── the CRP transformation, applied exactly once ────────────────────────

def test_crp_enters_as_a_natural_log_of_mg_per_dL() -> None:
    """Doubling CRP must move xb by 0.0954*ln(2), not by 0.0954*2 and not
    by ln(ln(...)). This pins the transformation without re-deriving it."""
    base = list(VECTORS[0][1])
    doubled = list(base)
    doubled[3] = base[3] * 2.0
    xb_b, _m, _p = _oracle(*base)
    xb_d, _m2, _p2 = _oracle(*doubled)
    assert xb_d - xb_b == pytest.approx(0.0954 * math.log(2.0), abs=1e-12)
    # and production agrees, via the resulting age
    pb, _ = _phenoage_core(*base)
    pd_, _ = _phenoage_core(*doubled)
    assert pd_ > pb


# ── the production path, end to end ─────────────────────────────────────

def test_a_complete_panel_computes_through_the_real_entrypoint(tmp_path):
    """THE ORIGINAL FAILURE. `lymphocyte_pct` is the canonical id; it was
    not in the call site's alias list."""
    bio = _bio(_run(tmp_path, PANEL))
    assert bio is not None, "a complete panel produced no biological age"
    assert bio["phenoage"] == pytest.approx(20.3, abs=0.1)


def test_the_canonical_id_that_failed_is_accepted(tmp_path) -> None:
    assert "lymphocyte_pct" in pai.ALIAS_TO_ID
    assert pai.ALIAS_TO_ID["lymphocyte_pct"] == "lymphocyte_pct"


@pytest.mark.parametrize("spelling", [
    "lymphocyte_pct", "lymph_pct", "lymphocyte_percent",
    "lymphocytes_percent", "Lymphocyte %", "LYMPH_PCT",
])
def test_every_accepted_spelling_reaches_the_model(tmp_path, spelling) -> None:
    labs = {k: v for k, v in PANEL.items() if k != "lymphocyte_pct"}
    labs[spelling] = PANEL["lymphocyte_pct"]
    bio = _bio(_run(tmp_path, labs))
    assert bio is not None, f"{spelling!r} did not reach the model"
    assert bio["phenoage"] == pytest.approx(20.3, abs=0.1)


def test_the_rendered_report_carries_the_value(tmp_path) -> None:
    html = render_bloodwork_html(_run(tmp_path, PANEL))
    assert _rendered_age(html) == pytest.approx(20.3, abs=0.1)


# ── fail closed ─────────────────────────────────────────────────────────

@pytest.mark.parametrize("drop", sorted(PANEL))
def test_any_missing_marker_refuses(tmp_path, drop) -> None:
    labs = {k: v for k, v in PANEL.items() if k != drop}
    res = _run(tmp_path, labs)
    assert _bio(res) is None, f"dropping {drop} still produced an age"
    assert _gap(res)["reason_code"] == pai.UNAVAILABLE_MISSING_INPUT


def test_a_missing_age_refuses(tmp_path) -> None:
    res = _run(tmp_path, PANEL, age=None)
    assert _bio(res) is None
    assert _gap(res)["reason_code"] == pai.UNAVAILABLE_MISSING_INPUT


@pytest.mark.parametrize("bad", [float("nan"), float("inf"), "abc", None])
def test_a_non_numeric_or_non_finite_value_refuses(tmp_path, bad) -> None:
    labs = dict(PANEL)
    labs["crp"] = bad
    res = _run(tmp_path, labs)
    assert _bio(res) is None, f"{bad!r} produced an age"


def test_a_non_numeric_value_does_not_abort_the_whole_panel() -> None:
    """It used to raise TypeError inside classify_clinical and take the
    entire clinical analysis with it -- one stray cell, no report.

    Driven at `analyze_clinical_bloodwork`, which is where a raw value can
    reach the classifier. `compare_bloodwork`'s JSON loader coerces first,
    so it cannot reproduce this and a test routed through it would pass
    while the defect stood.
    """
    from wellness.bloodwork import analyze_clinical_bloodwork
    labs = dict(PANEL)
    labs["crp"] = "abc"
    labs["age"] = AGE
    out = analyze_clinical_bloodwork(labs)          # must not raise
    assert any(u["id"] == "crp" for u in out.get("unparseable") or []), \
        out.get("unparseable")
    adv = out.get("advanced") or {}
    assert adv.get("biological_age") is None


@pytest.mark.parametrize("marker,value,why", [
    ("albumin", 44.0, "g/L read as g/dL"),
    ("lymphocyte_pct", 0.38, "a proportion read as a percentage"),
    ("creatinine", 99.0, "umol/L read as mg/dL"),
    ("mcv", 8.7, "implausible for a red cell"),
])
def test_a_unit_error_refuses_rather_than_producing_a_plausible_age(
        tmp_path, marker, value, why) -> None:
    """PhenoAge is most dangerous when a unit error yields a believable
    number. Lymphocyte 0.38 gave 25.3 instead of 20.3 -- a five-year
    error from a representation choice, with nothing to flag it."""
    labs = dict(PANEL)
    labs[marker] = value
    res = _run(tmp_path, labs)
    assert _bio(res) is None, f"{marker}={value} ({why}) produced an age"
    assert _gap(res)["reason_code"] == pai.UNAVAILABLE_INVALID_INPUT


def test_a_declared_si_unit_is_converted_not_refused(tmp_path) -> None:
    labs = dict(PANEL)
    labs["albumin"] = 44.0            # g/L
    res = _run(tmp_path, labs, meta={"units": {"albumin": "g/L"}})
    bio = _bio(res)
    assert bio is not None, "a declared SI unit should convert"
    assert bio["phenoage"] == pytest.approx(20.3, abs=0.6)


def test_an_undeclared_unconvertible_unit_refuses(tmp_path) -> None:
    labs = dict(PANEL)
    res = _run(tmp_path, labs, meta={"units": {"albumin": "furlongs"}})
    assert _bio(res) is None
    assert _gap(res)["reason_code"] == pai.UNAVAILABLE_UNIT


def test_a_severe_but_real_value_is_still_analysed(tmp_path) -> None:
    """The guards catch representation errors, not biological extremes."""
    labs = dict(PANEL)
    labs["lymphocyte_pct"] = 1.5      # severe lymphopenia, genuine
    assert _bio(_run(tmp_path, labs)) is not None


# ── stale-result leakage ────────────────────────────────────────────────

def test_a_failed_run_carries_no_value_from_a_successful_one(
        tmp_path) -> None:
    ok = render_bloodwork_html(_run(tmp_path, PANEL))
    value = _rendered_age(ok)
    assert value is not None

    labs = {k: v for k, v in PANEL.items() if k != "crp"}
    failed = render_bloodwork_html(_run(tmp_path, labs))
    assert _rendered_age(failed) is None
    assert f"{value}" not in failed, "the previous PhenoAge leaked"


def test_a_failed_run_explains_itself_in_the_report(tmp_path) -> None:
    """The banner was gated behind `available`, which is False when
    PhenoAge is the only index -- so the refusal it exists to explain was
    dropped with everything else and the reader saw nothing."""
    labs = {k: v for k, v in PANEL.items() if k != "crp"}
    html = render_bloodwork_html(_run(tmp_path, labs))
    assert "not calculated" in html
    assert "hs-CRP" in html


# ── provenance ──────────────────────────────────────────────────────────

def test_the_contract_records_units_and_conversions() -> None:
    labs = dict(PANEL)
    labs["albumin"] = 44.0
    norm = pai.normalize(labs, AGE, units={"albumin": "g/L"})
    assert norm["status"] == pai.AVAILABLE
    alb = next(p for p in norm["provenance"] if p["input"] == "albumin")
    assert alb["declared_unit"] == "g/l"
    assert alb["canonical_unit"] == "g/dL"
    assert "g/dL" in alb["conversion"] and "0.1" in alb["conversion"]
    assert alb["value"] == pytest.approx(4.4)


def test_the_model_names_itself_and_its_source() -> None:
    norm = pai.normalize(PANEL, AGE)
    assert norm["model"] == "Levine 2018 PhenoAge"
    assert "10.18632/aging.101414" in norm["model_source"]


def test_the_contract_covers_exactly_the_ten_levine_inputs() -> None:
    assert len(pai.PHENOAGE_INPUTS) == 10
    assert {i.canonical_id for i in pai.PHENOAGE_INPUTS} == {
        "albumin", "creatinine", "fasting_glucose", "crp", "lymphocyte_pct",
        "mcv", "rdw", "alp", "wbc", "age"}


def test_no_alias_is_claimed_by_two_inputs() -> None:
    """Enforced at import; asserted here so the reason is recorded."""
    seen = {}
    for spec in pai.PHENOAGE_INPUTS:
        for a in spec.aliases:
            k = a.strip().lower().replace(" ", "_").replace("-", "_")
            assert seen.setdefault(k, spec.canonical_id) == spec.canonical_id
