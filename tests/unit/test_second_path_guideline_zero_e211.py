# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A second-path finding whose label names a guideline gene carries that guideline's zero as its one verdict (E-211).

The personal sheet reports a wellness finding no upstream row values with the reason "Not priced: no economic model covers this finding,
and no figure is assigned in its place", while the projected table gave the same row ("Stress Resilience (BDNF) — BDNF Met carrier —
reduced activity-dependent BDNF", 13 of the 50 rc14 genomes) a computed zero under ISPG 2019. A zero is a figure, so both cannot be the one
verdict. The modeled total's one table governs (`NO_CHANGE_IN_CARE`, read by `per_finding_reconcile._row_genes`: a gene named only in a
label is that gene, one gene, one verdict): the row's reason is now the guideline zero in the reconcile layer's words for a static route,
both state tables read it as a zero, and the projected table says the same zero with or without a modeled-total row. Every other
second-path finding is unchanged. Synthetic inputs only.
"""
from __future__ import annotations

from econ.qualification.monetization_state import classify_legacy
from econ.qualification.per_finding_reconcile import state_of
from econ.totals import health_economics as he
from econ.totals import projected_value as PV

_BDNF = {"category": "Stress & Mood", "trait": "Stress Resilience (BDNF)",
         "result": "BDNF Met carrier — reduced activity-dependent BDNF",
         "action": "Aerobic exercise robustly boosts BDNF; mindfulness practice; novel learning."}
_OTHER = {"category": "Aging", "trait": "Oxidative Stress Defense", "result": "reduced antioxidant capacity", "action": "Antioxidant-rich diet."}


def _second_path_rows(*preds) -> list[dict]:
    out: list[dict] = []
    he._personal_phewas_wellness_paths(None, {"predictions": list(preds)},
                                       lambda *a: he._second_path_unvalued(out, *a))
    return out


def test_the_bdnf_wellness_row_carries_the_guideline_zero():
    [r] = _second_path_rows(_BDNF)
    assert r["finding"].startswith("Stress Resilience (BDNF)"), "anti-vacuity: no upstream row values it, so it reaches here"
    assert r["reason"].startswith("Valued at zero: the genotype does not change care. ISPG 2019")
    assert classify_legacy(r).value == "ZERO_DECISION_DELTA" and state_of(r["reason"]) == "ZERO_DECISION_DELTA"


def test_the_projected_table_says_the_same_zero_with_or_without_a_modeled_total_row():
    [r] = _second_path_rows(_BDNF)
    row = {"finding": r["finding"], "gene": "", "category": "Wellness Genetics", "not_valued_reason": r["reason"]}
    mt = {"no_change_in_care": [{"gene": "BDNF", "reason": "ISPG 2019: common psychiatric risk variants are individually of no clinical "
                                                           "significance and should not be tested for"}]}
    for m in (mt, {}):
        e = PV.entry_for(row, m)
        assert e["state"] == PV.COMPUTED_ZERO and e["sound_value"] == 0.0 and e["why"] == r["reason"]


def test_a_finding_with_no_guideline_gene_stays_not_priced():
    [r] = _second_path_rows(_OTHER)
    assert r["reason"] == "Not priced: no economic model covers this finding, and no figure is assigned in its place."
    assert PV.entry_for({"finding": r["finding"], "not_valued_reason": r["reason"]}, {})["state"] != PV.COMPUTED_ZERO


def test_the_reason_is_the_one_tables_route_text():
    from econ.totals.modeled_total import resolve_gene_route
    assert he._second_path_reason("Stress Resilience (BDNF) — x") == resolve_gene_route("BDNF")[1]
