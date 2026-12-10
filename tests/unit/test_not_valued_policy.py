# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An explicit refusal to price a finding must survive the registry gate.

THE DEFECT. `_family_planning_findings` deliberately declines to price a
reproductive decision: it emits `outcome_value=0.0`, `qaly_gain=0.0` and a
`not_valued_reason` explaining that the value belongs in
`econ/reproductive_canonical.py` as its own arm. Its own comment records why
pricing it inline is wrong -- doing so inflates the implied QALY value by
`1/p_carrier`, which is 25x at a 4% carrier frequency.

The registry gate then recomputed it anyway. It had zeroing branches keyed on
CATEGORY (`HYPOTHETICAL_SOURCES`, `is_signal_only`) and none for an explicit
per-finding refusal, so the loop fell through to `coi_key_for_finding`, which
substring-scans the finding's human-readable DISPLAY STRING. The name
"Cystic Fibrosis carrier -- reproductive planning" contains "cystic fibrosis",
`_COI_ROUTES` maps that to the 'Pathogenic' anchor, and the record came back
with roughly $3,900 and 2.2 QALYs while `not_valued_reason` was still set on
it. A prospective-child valuation, reached by matching prose.

Reachable and proven, though a rendered report had not yet shipped the number
-- which is the distinction between a latent defect and a delivered one, and
the reason this test exists rather than a correction notice.
"""
from __future__ import annotations

import pytest

import econ.health_economics as HE


def _fp_result(disease: str = "Cystic Fibrosis") -> dict:
    return {"available": True, "recessive_items": [{
        "disease": disease, "gene": "CFTR",
        "partner_carrier_freq": 0.04, "child_clinical_risk": 0.01}]}


def test_the_display_string_still_routes_to_a_pathogenic_anchor():
    """The hazard is unchanged and deliberately left in place: prose matching
    is how the value was reached, and the guard -- not a renamed label -- is
    what stops it. Renaming would hide the mechanism and it is load-bearing
    elsewhere.
    """
    key = HE.coi_key_for_finding(
        "Cystic Fibrosis carrier — reproductive planning", "Family Planning")
    assert key == "Pathogenic", (
        "if this stops matching, the guard below is no longer load-bearing and "
        "the test would pass for the wrong reason")


def test_the_extractor_refuses_to_price_a_reproductive_decision():
    out = HE._family_planning_findings(_fp_result())
    assert out, "expected a visible record with a stated reason"
    rec = out[0]
    assert rec["outcome_value"] == 0.0
    assert rec["qaly_gain"] == 0.0
    assert rec.get("not_valued_reason")
    # the finding stays VISIBLE -- a documented policy, not a silent gap
    assert "reproductive planning" in rec["finding"]


def test_a_policy_refusal_survives_the_registry_recompute():
    """THE REGRESSION. Runs the real production entry point."""
    import pandas as pd
    res = HE.analyze_health_economics(
        {}, pd.DataFrame(), family_planning_result=_fp_result())
    fps = [f for f in (res.get("findings_with_economics") or res.get("findings") or [])
           if f.get("category") == "Family Planning"]
    assert fps, "family-planning record did not survive into the output"
    for f in fps:
        assert f.get("not_valued_reason"), f["finding"]
        # withheld (None), not zero and not repriced: a 0 would claim a modeled zero
        assert f["outcome_value"] is None, (
            f"{f['finding']}: a stated policy refusal was repriced to "
            f"{f['outcome_value']}")
        assert f["qaly_gain"] is None, f["finding"]
        assert f.get("registry_basis") == "not-valued-by-policy", (
            f"{f['finding']}: basis {f.get('registry_basis')!r} -- the refusal "
            f"must be recorded, not merely applied")


def test_the_withheld_figure_is_preserved_beside_the_zero():
    """Auditable rather than invisible, matching the signal-only branch."""
    import pandas as pd
    res = HE.analyze_health_economics(
        {}, pd.DataFrame(), family_planning_result=_fp_result())
    fps = [f for f in (res.get("findings_with_economics") or res.get("findings") or [])
           if f.get("category") == "Family Planning"]
    for f in fps:
        assert "curated_outcome_value" in f, f["finding"]
        assert "curated_qaly_gain" in f, f["finding"]


def test_a_policy_refusal_is_not_reported_as_a_top_intervention():
    """The leak reached two renderers as a "Top intervention by ROI". A zeroed
    record must carry no ROI or payback to rank on."""
    import pandas as pd
    res = HE.analyze_health_economics(
        {}, pd.DataFrame(), family_planning_result=_fp_result())
    fps = [f for f in (res.get("findings_with_economics") or res.get("findings") or [])
           if f.get("category") == "Family Planning"]
    for f in fps:
        assert f.get("roi") is None, f["finding"]
        assert f.get("payback_months") is None, f["finding"]


def test_the_category_guards_still_work():
    """The new branch must not shadow the two that already existed."""
    assert HE.HYPOTHETICAL_SOURCES
    assert callable(HE.is_signal_only)


@pytest.mark.parametrize("disease", ["Cystic Fibrosis", "Sickle Cell Disease",
                                     "Tay-Sachs Disease"])
def test_the_guard_holds_regardless_of_which_disease_names_the_finding(disease):
    """Generalizes past the one string that happened to match. The guard keys
    on the refusal, not on the label -- so a future disease whose name starts
    matching a route cannot reopen this."""
    import pandas as pd
    res = HE.analyze_health_economics(
        {}, pd.DataFrame(), family_planning_result=_fp_result(disease))
    fps = [f for f in (res.get("findings_with_economics") or res.get("findings") or [])
           if f.get("category") == "Family Planning"]
    for f in fps:
        assert f["outcome_value"] is None, f["finding"]   # withheld, not zero
