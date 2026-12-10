# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 G7, the coordinator's ruling of 2026-12-03: the economics ledger shows a reader a plain name and keeps the raw id in a `data-econ-id` attribute on the same cell.

Before: the ledger table printed `benefit:modeled:clopidogrel_stroke`, `prospective_child` and "(marginal_cost_fraction)" as text, which is the code's vocabulary and not a reader's. Now the cell reads "Clopidogrel stroke (modeled)", "Prospective child (reproductive)",
"Marginal-cost share", and `data-econ-id` carries the id for anything that must match on it (the parity checks read attributes: the row anchor `data-econ-key` already did).
"""
from __future__ import annotations

import re

from report.econ_names import plain_id


def _ledger_html_for(bid: str) -> str:
    from econ.double_counting import (
        AggregationRole,
        EconomicConstruct,
        EconomicIdentity,
        IdentitySource,
        Perspective,
    )
    from econ.economic_result import DimensionStatus
    from econ.economic_result import EconomicResultGateway as G
    from econ.qualified_surface import QualifiedEconomics, Surface
    from report.renderers import build_qualified_economics_html
    ident = EconomicIdentity(economic_pathway_id=bid, intervention_id="i", clinical_outcome_id="o", economic_construct=EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
                             aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR)
    r = G.build("NMB", 700.0, "USD", dimensions=[DimensionStatus(d, True, "published", "fixture") for d in G.required_dimensions("NMB")], benefit_id=bid, arm="individual_health",
                beneficiary="individual", economic_identity=ident, identity_source=IdentitySource.AUTHORITATIVE_REGISTRY)
    return build_qualified_economics_html(QualifiedEconomics((r,), (Surface.PGX_FINDINGS,), ()))


def test_plain_names_for_the_ids_the_scan_found():
    assert plain_id("benefit:modeled:clopidogrel_stroke") == "Clopidogrel stroke (modeled)"
    assert plain_id("modeled:prostate_prs") == "Prostate PRS (modeled)"
    assert plain_id("prospective_child") == "Prospective child (reproductive)"
    assert plain_id("marginal_cost_fraction") == "Marginal-cost share"
    assert plain_id("benefit:prevent:ascvd_primary_prevention") == "ASCVD primary prevention (prevent)"
    assert plain_id("benefit:t:booked") == "Booked (t)"
    assert plain_id("") == "—" and plain_id(None) == "—"


def test_no_raw_key_survives_in_a_plain_name():
    for raw in ("benefit:modeled:cyp2c19_clopidogrel", "modeled:hba2_triplication", "benefit:compound:HFE+HFE", "some_unknown_key"):
        n = plain_id(raw)
        assert "_" not in n and "benefit:" not in n and "modeled:" not in n, (raw, n)


def test_the_ledger_cells_show_the_name_and_carry_the_id():
    html = _ledger_html_for("benefit:modeled:clopidogrel_stroke")
    assert 'data-econ-raw-id="benefit:modeled:clopidogrel_stroke"' in html and "Clopidogrel stroke (modeled)" in html
    assert not re.search(r"<td[^>]*>benefit:modeled:clopidogrel_stroke</td>", html)


def test_an_input_still_to_validate_is_named_in_words():
    from report.pages.economics.summary import _inputs
    html = _inputs([{"name": "marginal-cost fraction applied to the averted event cost", "value": 0.6, "ref": "marginal_cost_fraction"}])
    assert "marginal_cost_fraction" not in html and "Marginal-cost share" in html and "to validate" in html
