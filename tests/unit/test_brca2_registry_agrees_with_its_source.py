# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A registered number agrees with the source it cites: `brca2_penetrance_population` (A23, 2026-11-24; the coordinator's ruling).

THE DEFECT. The registry said `brca2_penetrance_population` was 0.55, tier `published`, from Kuchenbaecker 2017 (JAMA, PMID 28632866),
"the ascertainment-corrected starting point". The paper's abstract prints 69% (95% CI 61 to 77) for BRCA2 breast cancer to age 80,
and says its carriers were found through family clinics (94%) and population-based studies (6%): a clinic-ascertained figure, not
a corrected one. So the value was not the source's, the note said something the source does not, and the code applied
`ascertainment_shrinkage` to it as if it were uncorrected (decision.wgs_marginal_value), which the note's own words contradicted.
The reference-case decision rested on it: the generic stand-in for one actionable monogenic finding.

THE REPAIR. The record carries the printed figure and the printed interval, says the figure is clinic-ascertained and uncorrected, and
says the engine applies the registered shrinkage once. The effective figure (0.69 x 0.60 = 0.414) is a derived, labeled default.

THE GUARD. `PRINTED` lists the registered parameters whose cited source's printed figure has been READ (the depth is stated), and the test
requires each to equal it. A parameter is added here when its figure is read, so the list grows by reading, not by assertion.
Synthetic inputs and published figures only.
"""
from __future__ import annotations

import pytest

from econ import params as ep
from econ.methods import decision as D

#: registered parameter -> what its cited source prints, and how much of the source was read
PRINTED = {
    "brca2_penetrance_population": {
        "value": 0.69, "interval": (0.61, 0.77), "pmid": "28632866",
        "what": "cumulative breast cancer risk to age 80, BRCA2 carriers (Kuchenbaecker 2017)",
        "read": "abstract, 2026-11-24 (PubMed Central sends no full text)"},
}


@pytest.mark.parametrize("key", sorted(PRINTED))
def test_a_registered_value_is_the_figure_its_source_prints(key):
    want, p = PRINTED[key], ep.PARAMS[key]
    assert want["pmid"] in p.citation, key
    assert p.value == pytest.approx(want["value"]), f"{key}: registered {p.value}, the source prints {want['value']} ({want['what']})"
    assert (p.low, p.high) == pytest.approx(want["interval"]), f"{key}: the sensitivity range is the source's printed interval"
    assert p.tier == "published"


def test_the_note_says_what_the_source_says_about_how_the_carriers_were_found():
    note = ep.PARAMS["brca2_penetrance_population"].note
    for phrase in ("CLINIC-ascertained", "94%", "NOT corrected", "ascertainment_shrinkage", "once"):
        assert phrase in note, phrase
    assert "ascertainment-corrected starting point" not in note       # the sentence the source does not support


def test_the_shrinkage_is_applied_to_it_once_and_the_decision_reads_the_registered_figure():
    """`wgs_marginal_value` multiplies the registered figure by the registered shrinkage, and nothing else, so the stand-in is 0.414."""
    eff = ep.value("brca2_penetrance_population") * ep.value("ascertainment_shrinkage")
    assert eff == pytest.approx(0.414)
    base = D.wgs_marginal_value()["value_per_finding"]
    with ep.overridden({"brca2_penetrance_population": 0.55}):
        old = D.wgs_marginal_value()["value_per_finding"]
    assert base > old                                                    # a larger penetrance values a finding more
    # linear in the penetrance up to the fixed intervention cost: the two values bracket the registered change
    cost = ep.restated("intervention_cost_monogenic")
    assert (base + cost) / (old + cost) == pytest.approx(0.69 / 0.55, rel=1e-3)


def test_the_prospective_decision_is_still_worth_it_and_the_change_is_the_penetrance_alone():
    """The headline this moves (the A23 entry in the Lane A notes quotes its figures at the time: value per finding and net expected value
    per person rise, the number needed to sequence does not). Relations, not literals, so an unrelated change to a cost or a price
    index does not fail it."""
    new = D.wgs_marginal_value()
    with ep.overridden({"brca2_penetrance_population": 0.55}):
        old = D.wgs_marginal_value()
    assert new["net_expected_value"] > old["net_expected_value"] > 0
    assert new["value_per_finding"] > old["value_per_finding"] > 0
    assert old["worth_it"] and new["worth_it"] and old["number_needed_to_sequence"] == new["number_needed_to_sequence"]
