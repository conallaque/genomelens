# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HLA_B5701_ABACAVIR_PARAMETERS_UNSOURCED: the p_rx the two surfaces carry, declared and pinned.

The production table (`health_economics.PGX_ECONOMICS`) and the value-of-
information table (`value_of_information.PGX_CEA`) carry a different `p_rx` for
five decisions, by the project's decision of 2026-10-15: the sourced ten-year
values would print most whole-dollar production rows as $0, and syncing is his
call. A comment claimed "the same value in every table"; it was wrong, and so
was a pointer to a test that does not pin the value-of-information table.

Nothing here syncs anything. These tests make the divergence a declared fact
read live from both tables (`pgx_cea_resolution.p_rx_divergences`), so syncing
either table forces a deliberate edit of the declaration below, and they pin the
printed consequence that decision rests on, with the numbers.

Synthetic inputs only.
"""
from __future__ import annotations

import pytest

from econ import pgx_pathways as pp
from econ.exposure_semantics import PROPOSED_TEN_YEAR_P_RX
from econ.health_economics import PGX_ECONOMICS
from econ.parameters.currency import usd
from econ.pgx_cea_resolution import KEYS, audit, p_rx_divergences, priceable
from econ.value_of_information import PGX_CEA

#: key -> (production p_rx, value-of-information p_rx, ratio). Edit this ONLY when the
#: owner syncs (or deliberately re-rounds) a table, and say so in the commit.
DECLARED = {
    "HLA-B*57:01/abacavir": (0.02, 0.0004, 50.0),
    "CYP2C19/clopidogrel": (0.10, 0.02, 5.0),
    "TPMT-NUDT15/thiopurine": (0.03, 0.006, 5.0),
    "DPYD/fluoropyrimidine": (0.03, 0.005, 6.0),
    "SLCO1B1/simvastatin": (0.20, 0.04, 5.0),
}


def test_the_divergence_is_exactly_the_declared_one():
    got = {k: (v["production_p_rx"], v["value_of_information_p_rx"], v["ratio"])
           for k, v in p_rx_divergences().items()}
    assert got == DECLARED


def test_each_side_is_what_it_says_it_is():
    """The value-of-information side is the derived ten-year default; the
    production side is the registered round number, which is also the pathway
    registry's `population_p_rx` (a third table the divergence does not touch)."""
    pathway = {"HLA-B*57:01/abacavir": "abacavir", "CYP2C19/clopidogrel": "clopidogrel",
               "TPMT-NUDT15/thiopurine": "thiopurines_azathioprine_6_mercaptopurine",
               "DPYD/fluoropyrimidine": "fluoropyrimidine_toxicity",
               "SLCO1B1/simvastatin": "simvastatin_myopathy_avoidance"}
    registry = {p.gene: p.population_p_rx for p in pp.DRUG_GENE_PATHWAYS}
    for key, (prod, voi, _ratio) in DECLARED.items():
        d = p_rx_divergences()[key]
        assert PGX_CEA[key]["p_rx"] == voi == PROPOSED_TEN_YEAR_P_RX[pathway[key]]
        assert PGX_ECONOMICS[d["production_gene"]]["p_rx"] == prod
        if d["production_gene"] in registry:
            assert registry[d["production_gene"]] == prod, key


def test_the_audit_carries_the_divergence():
    assert audit()["p_rx_divergences"] == p_rx_divergences()


def test_the_printed_consequence_the_decision_rests_on():
    """The project's reason for not syncing: whole-dollar rows would print $0.
    Measured: it holds for thiopurines and not for abacavir, which prints $1."""
    d = p_rx_divergences()
    # Schackman's $2,918.89 is a 2024 figure, in the price year's dollars now ($3,067.60: x1.05095), so the row prints $29
    # (was $28) and the synced value is 0.0004 x 0.479 x 1.0 x $3,067.60 = 0.5878 (was 0.5593).
    abacavir_event_cost = usd(2_918.89, 2024)
    assert d["HLA-B*57:01/abacavir"]["prints_as_production"] == 29 == round(0.02 * 0.479 * 1.0 * abacavir_event_cost)
    assert d["HLA-B*57:01/abacavir"]["prints_as_if_synced"] == 1
    assert d["HLA-B*57:01/abacavir"]["value_per_carrier_if_synced"] == pytest.approx(
        0.0004 * 0.479 * 1.0 * abacavir_event_cost, abs=1e-4)
    assert d["HLA-B*57:01/abacavir"]["value_per_carrier_if_synced"] == pytest.approx(0.5878, abs=1e-4)
    assert d["TPMT-NUDT15/thiopurine"]["prints_as_production"] == 1
    assert d["TPMT-NUDT15/thiopurine"]["prints_as_if_synced"] == 0
    printing_zero = sorted(k for k, v in d.items() if v["prints_as_if_synced"] == 0)
    assert printing_zero == ["TPMT-NUDT15/thiopurine"]


def test_the_confirmatory_test_booking_moves_with_p_rx():
    """`_booking[g] * p_rx` for the one pathway whose typing is bought only when the drug is prescribed."""
    cost = PGX_ECONOMICS["HLA-B*57:01"]["cost"]
    # The CY2025 fee $169.90 in the price year's dollars (x1.02149): $173.55, so $3.47 (was $3.40) at p_rx 0.02.
    assert cost == usd(169.90, 2025) == 173.55
    assert round(cost * 0.02, 2) == 3.47 and round(cost * 0.0004, 2) == 0.07


@pytest.mark.parametrize("key", ["HLA-B*57:01/abacavir", "TPMT-NUDT15/thiopurine"])
def test_a_priceable_key_prices_on_the_value_of_information_p_rx(key, monkeypatch):
    """Two keys price on the derived default, so the divergence is live in what the
    value-of-information surface reports: linear in p_rx, so the health value
    it reports is `ratio` times smaller than the production p_rx would give."""
    import econ.value_of_information as voi
    assert priceable(key)[0], "vacuous: this key no longer prices"
    f = {"kind": "pgx", "pgx_key": key, "confidence": "moderate", "horizon": 20,
         "intervention": 100.0}
    dq_voi = voi._finding_nmb(f, 100_000.0, 0.03)[2]
    d = p_rx_divergences()[key]
    monkeypatch.setitem(voi.PGX_CEA, key,
                        {**PGX_CEA[key], "p_rx": d["production_p_rx"]})
    dq_prod = voi._finding_nmb(f, 100_000.0, 0.03)[2]
    assert dq_prod / dq_voi == pytest.approx(d["ratio"])


def test_no_surface_claims_the_tables_agree():
    """The sentence that was wrong, and the pointer that did not pin what it named."""
    import inspect

    import econ.exposure_semantics as es
    import econ.health_economics as he
    import econ.value_of_information as voi
    for mod in (es, he, voi):
        text = " ".join(inspect.getsource(mod).split())
        assert "the same value in every table" not in text, mod.__name__
        assert "they are the same in every table" not in text, mod.__name__
    he_text = " ".join(inspect.getsource(he).split())
    assert "test_pgx_payoff_identity.py pins the divergence" not in he_text


def test_every_pgx_cea_key_with_a_production_row_is_covered():
    """A key added to `PGX_CEA` for a gene the production table prices must be
    declared here, not left to drift."""
    covered = set(DECLARED)
    for key in PGX_CEA:
        if key in KEYS and key != "PGx-generic":
            assert key in covered, key
