# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The highest defensible scenario: an envelope, each decision once, never a total."""
import pytest

from econ import modeled_total as MT

WTP = 100_000.0


def test_the_scenario_counts_one_decision_once_across_ledgers():
    """Bennette's MH value (conditional) and the genome-first anesthesia
    chain (expected) are one decision: the envelope takes the higher, never
    the sum."""
    # an EMHG-listed variant: the MH value needs one (closure pass 2026-09-28)
    row = {"kind": "coi", "gene": "RYR1", "label": "RYR1 pathogenic", "hgvs": "c.7300G>A",
           "clinical_state": "", "econ_inert": False, "coi_key": "Pathogenic"}
    out = MT.build(disease_rows=[row], fwe_rows=[], pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                   alt_wtp=None, sex="male", age=45)
    cond = {c["decision"]: c["value_if_context"] for c in out["conditional"]}
    exp = {d["decision"]: d["nmb"] for d in out["decisions"]}
    sh = out["scenario_high"]
    assert len(sh["components"]) == 1
    best = max(cond["carrier_mh_b45"], exp["ryr1_anesthesia"], 0.0)
    assert sh["components"][0]["value"] == pytest.approx(best)
    assert sh["uplift"] == pytest.approx(best - exp["ryr1_anesthesia"])


def test_the_envelope_is_rendered_anchored_and_badged():
    from report import econ_anchor as EA
    from report.renderers import render_modeled_total_section
    # an EMHG-listed variant: the MH value needs one (closure pass 2026-09-28)
    row = {"kind": "coi", "gene": "RYR1", "label": "RYR1 pathogenic", "hgvs": "c.7300G>A",
           "clinical_state": "", "econ_inert": False, "coi_key": "Pathogenic"}
    mt = MT.build(disease_rows=[row], fwe_rows=[], pgx_table={},
                  evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                  alt_wtp=None, sex="male", age=45)
    payload = {"modeled_total": mt}
    keys = {e.key: e for e in EA.modeled_total_entities(payload)}
    top = keys["d:MODELED_SCENARIO_UPLIFT"]
    assert top.state == "UNRESOLVED" and top.value == pytest.approx(mt["scenario_high"]["uplift"])
    html = render_modeled_total_section(payload)
    # renamed in the IP fixes (9d015ae): "Alternative-scenario uplift"
    i = html.index("Alternative-scenario uplift (over the expected rows)</strong>")
    # a scenario is never evidence: it rests on each alternative's stated
    # assumption, so its badge is the assumption-driven one, literally
    assert "ASSUMPTION-DRIVEN SCENARIO" in html[i:i + 200]
    assert "EVIDENCE-QUALIFIED" not in html[i:i + 400]
    assert 'data-econ-key="d:MODELED_SCENARIO_UPLIFT"' in html
    # an uplift, never a grand total of evidence and research values
    assert "value" not in mt["scenario_high"] and mt["scenario_high"]["uplift"] > 0
