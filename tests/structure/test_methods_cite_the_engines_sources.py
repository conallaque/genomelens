# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The printed methods list names the sources the engine uses (HEOR-RWE review 2026-11-18, L2-04).

It was a frozen list: it cited Neumann 2014 for the threshold range (the registry retired that convention for Vanness 2021's
interval), and Kazi 2014, Deenen 2016 and CPIC for the PGx values (the curated table's own notes say none of them can source a
value). The bullets are now built from the registry and the curated table, and each named PGx source must appear in it."""
from __future__ import annotations

from econ.parameters import params
from econ.totals.health_economics import PGX_ECONOMICS
from econ.voi import value_of_information as voi


def _methods() -> str:
    return " ".join(voi._methods(0.03, params.value("wtp_per_qaly"), params.value("cost_wgs"), "wgs"))


def test_every_named_pgx_source_is_one_the_curated_table_uses():
    srcs = " ".join(str(e.get("src") or "") for e in PGX_ECONOMICS.values())
    missing = [t for t in voi.PGX_METHOD_SOURCES if t not in srcs]
    assert not missing, f"the methods list names sources no PGX_ECONOMICS entry cites: {missing}"
    text = _methods()
    assert all(t in text for t in voi.PGX_METHOD_SOURCES)


def test_no_retired_source_is_cited():
    text = _methods()
    for retired in ("Neumann", "Kazi", "Deenen", "(illustrative)"):
        assert retired not in text, retired


def test_the_threshold_interval_is_the_registrys():
    lam = params.get("wtp_per_qaly")
    text = _methods()
    assert f"registered interval ${lam.low:,.0f}–${lam.high:,.0f}" in text
    assert "display grid" in text


def test_the_cost_of_illness_sources_are_the_registrys():
    text = _methods()
    coi = [params.get(k) for k in params.PARAMS if k.startswith("coi_")]
    for q in coi:
        if q.sourced:
            assert voi._author_year(q) in text, q.key
    assert f"{sum(1 for q in coi if not q.sourced)} of {len(coi)} are declared assumptions" in text
