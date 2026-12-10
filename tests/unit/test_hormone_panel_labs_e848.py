# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""LH, FSH, prolactin and measured free and bioavailable testosterone are interpreted, and the "not used" wording is true (E-797). SYNTHETIC LABS ONLY."""
from __future__ import annotations

import json

from wellness import bloodwork as bw
from wellness import hormone_panel_labs as hp

MALE = {"testosterone": 180, "shbg": 30, "lh": 14, "fsh": 20, "prolactin": 22, "testosterone_free": 50.0, "testosterone_bioavailable": 60}


def _panel(labs, **meta):
    return bw.analyze_clinical_bloodwork(labs, meta=meta)["hormone_panel"]


def _row(p, cid):
    return next(r for r in p["rows"] if r["id"] == cid)


def test_the_five_names_are_interpreted_not_listed_as_unrecognized():
    r = bw.analyze_clinical_bloodwork(MALE, meta={"sex": "M", "age": 52})
    assert not set(hp.IDS) & set(r["unrecognized"]) and r["hormone_panel"]["available"]
    assert [x["id"] for x in r["hormone_panel"]["rows"]] == list(hp.IDS)


def test_a_man_is_classified_against_the_published_intervals_with_their_source():
    p = _panel(MALE, sex="M", age=52)
    assert (_row(p, "lh")["status"], _row(p, "lh")["interval"]) == ("above", "1.3–9.6 IU/L")
    assert (_row(p, "fsh")["status"], _row(p, "prolactin")["status"]) == ("above", "above")
    assert _row(p, "testosterone_free")["status"] == "within" and _row(p, "testosterone_free")["interval"] == "4.06–15.6 ng/dL"      # 50 pg/mL = 5.0 ng/dL
    assert _row(p, "testosterone_bioavailable")["interval"] == "50–190 ng/dL"
    assert all("Mayo Clinic Laboratories" in r["interval_source"] for r in p["rows"]) and p["rows"][0]["url"].startswith("https://www.mayocliniclabs.com/")


def test_the_decisions_state_only_what_the_published_sources_say():
    p = _panel(MALE, sex="M", age=52)
    ids = {d["id"]: d["text"] for d in p["decisions"]}
    assert set(ids) == {"prolactin_high", "gonadal_axis_pattern"}
    assert "primary (testicular) failure" in ids["gonadal_axis_pattern"] and "PMID 29562364" in ids["gonadal_axis_pattern"] and "not a diagnosis" in ids["gonadal_axis_pattern"]
    assert "PMID 21296991" in ids["prolactin_high"] and "clinician" in ids["prolactin_high"]
    low = _panel({**MALE, "lh": 3, "fsh": 4}, sex="M", age=52)
    assert "secondary or tertiary" in next(d["text"] for d in low["decisions"] if d["id"] == "gonadal_axis_pattern")
    assert "gonadal_axis_pattern" not in {d["id"] for d in _panel({**MALE, "testosterone": 500}, sex="M", age=52)["decisions"]}


def test_a_woman_is_not_classified_where_the_interval_depends_on_cycle_phase():
    p = _panel({"lh": 5, "fsh": 6, "prolactin": 10, "testosterone_free": 0.5}, sex="F", age=30)
    assert _row(p, "lh")["status"] == "no_interval" and "cycle phase" in _row(p, "lh")["note"]
    assert _row(p, "prolactin")["status"] == "within" and _row(p, "prolactin")["interval"] == "4.8–23.3 ng/mL"
    assert not p["decisions"]


def test_a_direct_free_testosterone_is_not_compared_with_the_calculated_interval_and_the_labs_own_interval_wins():
    from core.marker_provenance import MarkerValue, Provenance
    m = MarkerValue(canonical_id="prolactin", original_label="Prolactin", value=18.0, unit="ng/mL", provenance=Provenance.MEASURED, original_value=18.0, original_unit="ng/mL",
                    reference_low=3.0, reference_high=20.0)
    row = hp.build({"prolactin": 18.0}, sex="M", age=40, markers={"prolactin": m})["rows"][0]
    assert row["status"] == "within" and "laboratory's own interval" in row["interval_source"]       # Mayo's 15.2 would have called it high
    d = MarkerValue(canonical_id="testosterone_free", original_label="Free testosterone direct", value=8.0, unit="ng/dL", provenance=Provenance.MEASURED, original_value=8.0,
                    original_unit="ng/dL", assay_method="direct")
    r2 = hp.build({"testosterone_free": 8.0}, sex="M", age=40, markers={"testosterone_free": d})["rows"][0]
    assert r2["status"] == "no_interval" and "different quantity" in r2["note"]


def test_the_measured_free_testosterone_is_kept_beside_the_calculated_one():
    chk = _panel(MALE, sex="M", age=52)["check"]
    assert chk["measured_ng_dl"] == 5.0 and chk["calculated_ng_dl"] > 0 and "never converted" in chk["text"]


def test_the_two_names_that_are_used_say_what_uses_them():
    r = bw.analyze_clinical_bloodwork({"lymphocyte_pct": 34.4, "bmi": 27.0, "zzz_unknown": 1.0}, meta={"sex": "M", "age": 40})
    assert r["used_elsewhere"] == {"lymphocyte_pct": "used by the PhenoAge biological-age calculation", "bmi": "used by the METS-IR insulin-resistance index"}
    assert r["unrecognized"] == ["zzz_unknown"]


def test_the_page_prints_the_panel_and_the_corrected_sentence(tmp_path):
    f = tmp_path / "labs.json"
    f.write_text(json.dumps({**MALE, "lymphocyte_pct": 34.4, "bmi": 27.0, "zzz_unknown": 1.0}))
    res = bw.compare_bloodwork(str(f), None, meta={"sex": "M", "age": 52})
    html = bw.render_bloodwork_html(res)
    assert "Measured hormone panel" in html and "Mayo Clinic Laboratories" in html and "primary (testicular) failure" in html
    assert "another calculation uses: lymphocyte_pct (used by the PhenoAge biological-age calculation)" in html
    assert "not recognized as biomarkers: zzz_unknown" in html and "lh" not in html.split("not recognized as biomarkers:")[1][:80]
