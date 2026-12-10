# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""R3 (Herrera-Mullar et al., Genet Med 2023;25:100937, PMID 37466057): POT1 is a dominant gene at RESEARCH tier.

A POT1 pathogenic call is a dominant-gene risk finding that carries the paper's own printed odds ratios, labeled panel-cohort and not penetrance, and is unpriced: no value is
assigned and no management guideline is claimed. SYNTHETIC rows only; no genome is read."""
from __future__ import annotations

import contextlib
import dataclasses
import io

import econ.totals.health_economics as he
import econ.voi.value_of_information as voi
from report.payload import build_report_payload
from risk.clinical_variants import _CURATED_DOMINANT, _RESEARCH_TIER_NOTES, _classify
from tests.unit.test_audit_regressions_round7 import _cv
from tests.unit.test_recessive_gene_symbols import _money_on_rows


def test_a_pot1_call_is_a_dominant_risk_finding_at_research_tier_with_the_papers_printed_figures():
    assert "POT1" in _CURATED_DOMINANT and "POT1" in _RESEARCH_TIER_NOTES
    (f,) = _classify([_cv("POT1")], 1000, "female")["findings"]
    assert f["inheritance"] == "AD" and f["category"] == "dominant_risk" and f["acmg_secondary"] is False
    s = f["interpretation"]
    for needle in ("Research tier", "unpriced", "7.03", "4.70-10.50", "6.62", "3.15-13.89", "2.24", "1.13-4.41", "2.4, 1.14-5.06", "13.22% against 2.12%", "3.52% against 0.55%",
                   "panel-cohort odds ratios, not penetrance", "Herrera-Mullar, Genet Med 2023, Table 1, PMID 37466057", "227", "13,315"):
        assert needle in s, needle
    assert "lifetime risk" in s and "guideline" in s and s.startswith("P/LP in a dominant gene")


def test_other_dominant_genes_are_unchanged():
    (f,) = _classify([_cv("EPCAM")], 1000, "female")["findings"]
    assert "Research tier" not in f["interpretation"] and f["interpretation"].endswith("genetic counseling advised.")


def test_a_pot1_finding_gains_no_money_anywhere_on_the_path():
    cvr = _classify([_cv("POT1")], 1000, "female")
    person = {"sex": "female", "age": 45}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)
        pers = he.analyze_personal_economics(econ, clinical_variants_result=cvr)
        p = build_report_payload(econ, r, pers, {}, metadata={"is_synthetic": True, "input_label": "POT1"})
    assert not _money_on_rows(r, ("POT1",)) and not _money_on_rows(dataclasses.asdict(p), ("POT1",))
