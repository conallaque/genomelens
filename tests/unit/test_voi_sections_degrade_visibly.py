# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A section of the value-of-information analysis that fails is reported, and the rest of the analysis is untouched.

`analyze_value_of_information` runs each extended section (health capital, real options, EVPI, the Markov model, the
pooled reference case, the decision layer and so on) inside its own handler: a section that raises is named in
`degraded_components`, the result says the analysis was not fully computed, and the other sections are unchanged.
Before these tests no test made a section fail, so nothing held that promise. Each case makes one section raise and
checks that exactly that section is named and that exactly the expected parts of the result change, compared by
fingerprint against a normal run (with a fixed seed, so the normal run is deterministic). The expected parts are the
section itself and the blocks built from it; a change anywhere else is a section failing more widely than it should.
"""
import sys

import pytest

from econ import value_of_information as voi
from tools.dev.connections_trace import fingerprint

BOOKKEEPING = {"degraded_components", "fully_computed"}


def _econ():
    """One priced cancer pathway (its own p_event, RRR and QALY anchor), one PGx pathway and one polygenic finding."""
    return {"findings_with_economics": [
        {"finding": "BRCA2 pathogenic", "category": "Genotype", "confidence": "high", "coi_key": "BreastOvarian"},
        {"finding": "CYP2C19 intermediate", "category": "pgx", "confidence": "high"},
        {"finding": "CAD PRS high", "category": "prs", "confidence": "moderate", "qaly_gain": 1.5},
    ]}


def _run():
    return voi.analyze_value_of_information(_econ(), input_type="chip", n_mc=200, seed=7)


#: (the name its handler records, the module holding the function its section calls, that function, the result keys
#: that change when it fails: its own block and the blocks built from it)
SECTIONS = [
    ("health_capital", "econ.voi.value_of_information", "analyze_health_capital", {"health_capital"}),
    ("real_option", "econ.voi.value_of_information", "analyze_real_option", {"real_option"}),
    # utility and the behavioral view both read the risk-adjusted standard deviation.
    ("risk_adjusted", "econ.voi.value_of_information", "_risk_adjusted", {"risk_adjusted", "utility", "behavioral"}),
    # the pooled case reconciles its own EVPI against this one.
    ("evpi", "econ.voi.value_of_information", "analyze_evpi", {"evpi", "pooled_economics"}),
    ("utility", "econ.voi.value_of_information", "analyze_utility", {"utility"}),
    ("markov", "econ.methods.markov", "markov_cost_effectiveness", {"markov", "budget_impact"}),
    ("welfare", "econ.voi.value_of_information", "analyze_welfare_comparison", {"welfare"}),
    ("information_economics", "econ.voi.value_of_information", "analyze_insurance_economics",
     {"information_economics"}),
    ("evppi", "econ.voi.value_of_information", "analyze_evppi", {"evppi"}),
    ("behavioral", "econ.voi.value_of_information", "analyze_behavioral", {"behavioral"}),
    ("longevity", "risk.genomic_statistics", "longevity_sensitivity", {"longevity"}),
    ("genomic_corrections", "risk.genomic_statistics", "summarise_genomic_corrections", {"genomic_corrections"}),
    ("carrier_panel_prior", "econ.voi.value_of_information", "assess_carrier_panel_prior", {"carrier_panel_prior"}),
    # the modeled total is built inside the pooled block, so it is not reached.
    ("pooled_economics", "econ.voi.value_of_information", "_pool_haircut", {"pooled_economics", "modeled_total"}),
    # these three write into the pooled case.
    ("decision_layer", "econ.methods.decision", "analyze_decision_layer", {"pooled_economics"}),
    ("plain_summary", "econ.output.plain", "build_plain_summary", {"pooled_economics"}),
    ("hema_uncertainty", "econ.methods.uncertainty_register", "load", {"pooled_economics"}),
    # it stamps a voi_state on each derived block.
    ("voi_derived_state", "econ.qualification.qualified_surface", "voi_state",
     {"risk_adjusted", "utility", "real_option", "welfare", "information_economics", "behavioral"}),
]
NAMED = {"markov": {"markov", "budget_impact"}}         # the Markov handler reports its budget impact too


def _planted(name):
    def fail(*args, **kwargs):
        raise RuntimeError(f"planted failure in {name}")
    return fail


def _changed(base: dict, r: dict) -> set[str]:
    return {k for k in base.keys() | r.keys() if k not in BOOKKEEPING and fingerprint(base.get(k)) != fingerprint(r.get(k))}


@pytest.fixture(scope="module")
def baseline():
    return _run()


def test_the_baseline_has_no_failed_section_and_is_deterministic(baseline):
    # It is not "fully computed" all the same: the polygenic finding's "prs" category has no mapping, an oversight
    # that the flag counts too. So the flag cannot tell these cases apart; the named components and the changes can.
    assert baseline["degraded_components"] == [] and baseline["unmapped_categories"] == ["prs"]
    assert fingerprint(_run()) == fingerprint(baseline)


@pytest.mark.parametrize("component, module, function, changes", SECTIONS, ids=[s[0] for s in SECTIONS])
def test_a_failing_section_is_named_and_nothing_else_changes(monkeypatch, baseline, component, module, function,
                                                             changes):
    __import__(module)
    monkeypatch.setattr(sys.modules[module], function, _planted(function))
    r = _run()
    assert {d["component"] for d in r["degraded_components"]} == NAMED.get(component, {component})
    assert all(f"planted failure in {function}" in d["error"] for d in r["degraded_components"])
    assert _changed(baseline, r) == changes


def test_a_failing_employer_view_is_named_and_nothing_else_changes(monkeypatch, baseline):
    real = voi._classify_category

    def fail_in_the_analyzer(*args, **kwargs):
        # `_collect` classifies every finding first; only the analyzer's own call, in the employer view, fails. That
        # call sits in a generator expression, whose frame is between this one and the analyzer's.
        caller = sys._getframe(1)
        if caller.f_code.co_name == "<genexpr>":
            caller = caller.f_back
        if caller.f_code.co_name == "analyze_value_of_information":
            raise RuntimeError("planted failure in the employer view")
        return real(*args, **kwargs)
    monkeypatch.setattr(voi, "_classify_category", fail_in_the_analyzer)
    r = _run()
    assert {d["component"] for d in r["degraded_components"]} == {"employer_value"}
    assert r["employer_value"]["available"] is False and "planted failure" in r["employer_value"]["reason"]
    assert _changed(baseline, r) == {"employer_value"}


def test_a_failing_modeled_total_is_reported_on_the_result_alone(monkeypatch, baseline):
    # Its handler reports the failure on the block itself rather than in degraded_components.
    from econ.totals import modeled_total
    monkeypatch.setattr(modeled_total, "build", _planted("modeled_total.build"))
    r = _run()
    assert r["modeled_total"]["available"] is False
    assert "planted failure in modeled_total.build" in r["modeled_total"]["error"]
    assert _changed(baseline, r) == {"modeled_total"}
