# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ancestry calibration as `risk/prs.py` applies it (X1): the calibrated percentile and tier when it can be made, the European values kept beside it, and the old values and a reason when it cannot. SYNTHETIC reference
genotypes and coordinates, NOT REAL PEOPLE; the panel is the real atrial fibrillation panel (3 variants), scored on a synthetic genotype frame.
"""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pandas as pd

from ancestry import pc_projection as PP
from pipeline.stages.wellness import _prs_summary
from risk import prs
from risk import prs_calibration as C

AF = prs.PRS_PANELS["Atrial Fibrillation"]
RSIDS = [v["rsid"] for v in AF["variants"]]


def _frame(dosages):
    """A frame holding the panel's variants at the given effect-allele dosages (letters: the effect allele, then any other)."""
    rows = {}
    for v, d in zip(AF["variants"], dosages, strict=True):
        other = "A" if v["effect_allele"] != "A" else "C"
        rows[v["rsid"]] = v["effect_allele"] * d + other * (2 - d)
    return pd.DataFrame({"genotype": list(rows.values())}, index=pd.Index(list(rows), name="rsid"))


def _ctx(person_pcs, n=600, seed=5, k=40):
    rng = np.random.default_rng(seed)
    pcs = rng.normal(0, 1, (n, 6))
    g = rng.integers(0, 3, (n, 3)).astype(np.int8)
    # the reference stores ALT counts: make the first and third effect alleles the ALT, the second the REF
    ref = np.array([("C" if v["effect_allele"] != "C" else "A") for v in AF["variants"]])
    alt = np.array([v["effect_allele"] for v in AF["variants"]])
    panel = SimpleNamespace(prs={"rsid": np.array(RSIDS), "ref": ref, "alt": alt, "genotypes": g})
    reference = C.make_reference(pcs, ["EUR"] * n, [f"S{i}" for i in range(n)], k=k, n_pcs=3)
    return {"available": True, "panel": panel, "ref": reference, "pcs": np.asarray(person_pcs, dtype=float), "regression_pcs": pcs[:, :6], "n_snps_read": 25_000, "n_snps_in_panel": 30_000, "build": "grch37"}


def test_with_the_calibration_the_percentile_z_tier_and_basis_are_the_calibrated_ones_and_the_european_values_are_kept():
    frame = _frame([2, 1, 2])
    plain = prs._score_panel(frame, AF)
    ctx = _ctx(np.zeros(6))
    got = prs._score_panel(frame, AF, cal=ctx)
    want = C.calibrate_score(ctx["panel"].prs, ctx["ref"], got["used"], got["raw_score"], ctx["pcs"], None, ctx["regression_pcs"])
    assert want["applied"] and got["calibration"]["applied"] is True
    assert got["percentile"] == round(want["percentile"], 1) and got["z_score"] == round(want["z"], 3)
    assert got["percentile_eur_hwe"] == plain["percentile"] and got["z_eur_hwe"] == plain["z_score"], "the European model's values are kept for audit"
    assert got["raw_score"] == plain["raw_score"] and got["n_used"] == plain["n_used"]
    expected_tier = "High" if got["percentile"] >= 95 else "Elevated" if got["percentile"] >= 80 else "Average" if got["percentile"] >= 20 else "Below Average" if got["percentile"] >= 5 else "Low"
    assert got["tier"] == expected_tier
    assert got["percentile_basis"].startswith("within-ancestry: the person's rank among the 40 nearest of 600 unrelated 1000 Genomes reference people")
    assert got["calibration"]["n_snps_read"] == 25_000 and got["calibration"]["build"] == "grch37" and got["calibration"]["neighbor_groups"] == {"EUR": 40}


def test_without_a_calibration_everything_is_as_before_and_the_panel_says_none_was_made():
    frame = _frame([1, 1, 1])
    got = prs._score_panel(frame, AF)
    assert got["calibration"] == {"applied": False, "reason": "no ancestry calibration was attempted"}
    assert got["percentile"] == got["percentile_eur_hwe"] and got["z_score"] == got["z_eur_hwe"] and got["percentile_basis"] == prs.PERCENTILE_BASIS


def test_a_person_nobody_in_the_reference_is_near_keeps_the_european_values_and_the_reason():
    got = prs._score_panel(_frame([2, 2, 2]), AF, cal=_ctx(np.full(6, 90.0)))
    assert got["calibration"]["applied"] is False and "nobody in the reference is close enough" in got["calibration"]["reason"]
    assert got["percentile"] == got["percentile_eur_hwe"] and got["percentile_basis"] == prs.PERCENTILE_BASIS


def test_a_calibration_that_is_unavailable_is_reported_with_its_reason_on_every_panel(monkeypatch):
    monkeypatch.setattr(prs, "_calibration_context", lambda df: {"available": False, "reason": "the ancestry reference panel is not installed"})
    out = prs.analyze_polygenic_scores(_frame([1, 1, 1]), sex="female")
    computed = [p["result"] for p in out["panels"].values() if p["result"].get("status") == "computed"]
    assert computed and all(r["calibration"] == {"applied": False, "reason": "the ancestry reference panel is not installed"} for r in computed)


def test_the_context_is_unavailable_with_the_reason_when_the_person_has_no_coordinates(monkeypatch):
    monkeypatch.setattr(PP, "person_pcs", lambda df, n_pcs=PP.DEFAULT_PCS, panel_path=None: PP.PersonPcs(False, "the file holds none of the reference panel's SNPs"))
    assert prs._calibration_context(_frame([1, 1, 1])) == {"available": False, "reason": "the file holds none of the reference panel's SNPs"}


def test_a_failure_inside_the_calibration_never_stops_a_score(monkeypatch):
    def boom(df, n_pcs=PP.DEFAULT_PCS, panel_path=None):
        raise RuntimeError("broken")
    monkeypatch.setattr(PP, "person_pcs", boom)
    ctx = prs._calibration_context(_frame([1, 1, 1]))
    assert ctx["available"] is False and "RuntimeError: broken" in ctx["reason"]


def test_the_saved_summary_says_whether_a_panels_percentile_was_calibrated():
    applied = {"Atrial Fibrillation": {"result": {"tier": "Elevated", "percentile": 85.0, "z_score": 1.0, "calibration": {"applied": True}}}}
    not_applied = {"Atrial Fibrillation": {"result": {"tier": "Elevated", "percentile": 85.0, "z_score": 1.0, "calibration": {"applied": False, "reason": "x"}}}}
    bare = {"Atrial Fibrillation": {"result": {"tier": "Elevated", "percentile": 85.0, "z_score": 1.0}}}
    assert _prs_summary({"panels": applied})["Atrial Fibrillation"]["calibrated"] is True
    assert _prs_summary({"panels": not_applied})["Atrial Fibrillation"]["calibrated"] is False
    assert _prs_summary({"panels": bare})["Atrial Fibrillation"]["calibrated"] is False


def test_the_economics_does_not_place_a_calibrated_percentile_in_a_groups_table_a_second_time():
    from econ.totals.health_economics import _prs_findings
    cad = "Coronary Artery Disease"
    base = {"tier": "Elevated", "percentile": 85.0, "percentile_basis": "within-ancestry: the person's rank among the 100 nearest of 2,575 unrelated 1000 Genomes reference people in ancestry", "z_score": 0.2}
    kept = _prs_findings({cad: {**base, "calibrated": True}}, ancestry="EUR")
    assert len(kept) == 1 and kept[0]["prs_percentile"] == 85.0 and kept[0]["prs_percentile_basis"] == base["percentile_basis"]
    replaced = _prs_findings({cad: {**base, "calibrated": False}}, ancestry="EUR")
    assert not replaced or replaced[0]["prs_percentile"] != 85.0 or replaced[0]["prs_percentile_basis"] != base["percentile_basis"], "without the flag the old placement runs, as before"
