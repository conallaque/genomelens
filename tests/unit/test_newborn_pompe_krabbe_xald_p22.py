# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The newborn Pompe, Krabbe and X-ALD models (P2.2, 2026-11-30): labels, the published checks, the arms and where a genome adds or loses
value. No person, no genome."""
from __future__ import annotations

import pytest

from core import provenance_labels as pl
from econ.program import newborn_krabbe as K
from econ.program import newborn_pompe as P
from econ.program import newborn_xald as X

MODS = [P, K, X]
LABELS = (pl.PUBLISHED, pl.DERIVED_FROM_PUBLISHED, pl.CALCULATED_FROM_PUBLISHED, pl.ESTIMATED)


@pytest.mark.parametrize("mod", MODS, ids=["pompe", "krabbe", "xald"])
def test_every_input_is_labeled_cited_and_no_proxy_is_published(mod):
    words = ("proxy", "proxies", "stand in", "stand-in", "stands in", "not printed", "estimate", "read as")
    for i in mod.inputs():
        assert i.provenance in LABELS, i.key
        if i.section != "Frame":
            assert i.cite, i.key
        if i.provenance == pl.ESTIMATED and i.section != "Frame":
            assert i.flag, i.key
        assert not (i.provenance == pl.PUBLISHED and any(w in i.flag.lower() for w in words)), i.key


@pytest.mark.parametrize("mod", MODS, ids=["pompe", "krabbe", "xald"])
def test_the_arms(mod):
    c = mod.run()["comparisons"]
    assert c["A1_vs_A0"]["delta_qalys"] > 0, "screening gains QALYs"
    assert c["A3_vs_A1"]["delta_qalys"] < 0.2 * c["A1_vs_A0"]["delta_qalys"], "a genome on top of a near-complete screen adds little"


def test_pompe_carries_richardsons_per_case_results():
    r = P.richardson_check()
    assert r["delta_qalys"] == pytest.approx(P.PRINTED["qalys_gained"], abs=1.0)
    assert r["icer"] == pytest.approx(P.PRINTED["icer_health_sector"], rel=0.01)
    assert P.arm("A1")["cases"] == pytest.approx(1.0), "40 IOPD per 4 million births"


def test_pompe_genome_case_lies_between_the_screen_and_clinical_diagnosis():
    q = P._per_case("cmp", "genome", {})[0]
    assert P.PRINTED["qaly"][("cmp", "clinical")] < q < P.PRINTED["qaly"][("cmp", "screen")]


def test_krabbe_reproduces_reams_counts_and_the_genome_misses_the_transplant_window():
    r = K.ream_check()
    for k in ("transplanted_screen", "hsct_deaths", "transplanted_none"):
        assert r[k] == pytest.approx(r["printed"][k], abs=0.01), k
    c = K.run()["comparisons"]
    assert c["A2_vs_A1"]["delta_qalys"] < -0.8 * c["A1_vs_A0"]["delta_qalys"]
    rapid = K.compare(K.arm("A2", {"genome_in_time": 0.9}), K.arm("A1", {"genome_in_time": 0.9}))
    assert rapid["delta_qalys"] > c["A2_vs_A1"]["delta_qalys"]


def test_xald_consistency_with_bessey_and_the_cerebral_share_drives_it():
    b = X.bessey_check()
    assert b["boys"] == pytest.approx(X.BESSEY_PRINTED["boys_found_per_year"], rel=0.05)
    assert 60 < b["qalys_gained"] < 110
    base, low = X.run()["comparisons"]["A1_vs_A0"], X.compare(X.arm("A1", {"p_ccald": 0.10}), X.arm("A0", {"p_ccald": 0.10}))
    assert low["icer"]["value"] > 3 * base["icer"]["value"]


def test_the_formulas_document_has_the_three_conditions():
    from tools.dev import newborn_conditions_formulas as F
    t = F.render()
    for h in ("## Pompe disease (infantile onset)", "## Krabbe disease (infantile)", "## X-linked adrenoleukodystrophy (boys)"):
        assert h in t
    for mod in MODS:
        assert mod.run()["comparisons"]["A1_vs_A0"]["icer"]["text"] in t


def test_xald_drs34_share_enters_once_e345():
    """Bessey's rule: an early transplant's ALD-DRS 3-4 share follows the untreated course and the rest keeps a normal life; with no transplant
    mortality, a screened CCALD boy's QALYs are (1 - s) x V_ok + s x V_untreated (Lane E's E-345: the share was applied twice)."""
    r = X.val("discount_rate")
    for s in (0.1, 0.3):
        p = {"p_ccald": 1.0, "m_hsct": 0.0, "drs": (1 - s, 0.0, 0.0, s), "p_hsct_screen": 1.0}
        v_ok = X._transplanted({**p, "drs": (1.0, 0.0, 0.0, 0.0)}, r)[0]
        v_untr = X._untreated(p, r)[0]
        assert X._transplanted(p, r)[0] == pytest.approx((1 - s) * v_ok + s * v_untr)


def test_xald_all_outcomes_drs34_is_the_untreated_course_e347():
    r = X.val("discount_rate")
    p = {"m_hsct": 0.0, "drs": (0.0, 0.0, 0.0, 1.0)}
    q, c = X._transplanted(p, r)
    q_u, c_u = X._untreated(p, r)
    assert q == pytest.approx(q_u) and c == pytest.approx(X.val("c_hsct") * (1 + r) ** -X.val("age_onset")[0] + c_u)
