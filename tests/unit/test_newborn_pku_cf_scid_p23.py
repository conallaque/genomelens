# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The newborn PKU, CF and SCID models (P2.3, 2026-12-01): labels, the published checks and the arms. No person, no genome."""
from __future__ import annotations

import pytest

from core import provenance_labels as pl
from econ.program import newborn_cf as C
from econ.program import newborn_pku as K
from econ.program import newborn_scid as S

MODS = [K, C, S]
LABELS = (pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED)


@pytest.mark.parametrize("mod", MODS, ids=["pku", "cf", "scid"])
def test_every_input_is_labeled_cited_and_no_proxy_is_published(mod):
    words = ("proxy", "proxies", "stand in", "stand-in", "stands in", "not printed", "estimate", "read as")
    for i in mod.inputs():
        assert i.provenance in LABELS, i.key
        if i.section != "Frame":
            assert i.cite, i.key
        if i.provenance == pl.ESTIMATED and i.section != "Frame":
            assert i.flag, i.key
        assert not (i.provenance == pl.PUBLISHED and any(w in i.flag.lower() for w in words)), i.key


@pytest.mark.parametrize("mod", MODS, ids=["pku", "cf", "scid"])
def test_screening_gains_and_a_genome_on_top_adds_little(mod):
    c = mod.run()["comparisons"]
    assert c["A1_vs_A0"]["delta_qalys"] > 0
    assert c["A3_vs_A1"]["delta_qalys"] < 0.1 * c["A1_vs_A0"]["delta_qalys"]


def test_pku_state_shares_and_the_late_scenario():
    for k in ("shares_screen", "shares_late", "shares_genome"):
        assert sum(K.val(k)) == pytest.approx(1.0)
    base = K.run()["comparisons"]["A1_vs_A0"]
    grosse = K.compare(K.arm("A1", {"shares_late": (0.0, 0.70, 0.30)}), K.arm("A0", {"shares_late": (0.0, 0.70, 0.30)}))
    assert grosse["delta_qalys"] < base["delta_qalys"]


def test_cf_reproduces_van_der_ploegs_cost_and_life_years_roughly():
    v = C.vdp_check()
    assert v["additional_cost_keur"] == pytest.approx(C.VDP_PRINTED["additional_cost_keur_irt_dna"], rel=0.05)
    assert v["life_years_gained"] == pytest.approx(C.VDP_PRINTED["life_years_gained_irt_dna"], rel=0.15)


def test_scid_is_consistent_with_bessey():
    b = S.bessey_check()
    assert b["icer_gbp"] == pytest.approx(S.BESSEY_PRINTED["icer_gbp"], rel=0.10)
    assert b["deaths"]["A1"] < b["deaths"]["A0"]


def test_the_formulas_document_has_the_three_conditions():
    from tools.dev import newborn_conditions_formulas as F
    t = F.render()
    for h in ("## Phenylketonuria", "## Cystic fibrosis", "## Severe combined immunodeficiency"):
        assert h in t


def test_cf_a3_false_positives_are_the_screens_plus_the_genomes_e348():
    a1, a3 = C.arm("A1"), C.arm("A3")
    assert a3["false_positives"] - a1["false_positives"] == pytest.approx((C.N - a3["cases"]) * C.val("genome_fp"))
