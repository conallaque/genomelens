# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ROH founder tier on sequence input (coordinator, 2026-12-03): NA12877, NA12878 and HG006 all read 'founder' ($694.74 per couple).

The 0.020 total-F_ROH threshold was calibrated on dense arrays (11 PGP genomes, runs from 1 Mb). Sequence input is read on the 168,832-
marker backbone by bcftools roh (risk/roh_hmm.py), where many 1-2 Mb runs pass: on 1000 Genomes EUR genomes scored that way, 60-89% of
every outbred group clears 0.020. Calibrated on those 503 genomes (data/provenance/roh_founder_calibration_1kg_eur.json), the sequence
path reads F_ROH from runs of at least 1.5 Mb against that file's threshold: 10% of outbred EUR genomes clear it, half the Finns. The
array path keeps its own calibration. SYNTHETIC runs -- NOT A REAL PERSON.
"""
from __future__ import annotations

import json
from pathlib import Path

from econ.voi.value_of_information import ROH_FOUNDER_F_THRESHOLD, assess_carrier_panel_prior

ROOT = Path(__file__).resolve().parents[2]
CAL = json.loads((ROOT / "data" / "provenance" / "roh_founder_calibration_1kg_eur.json").read_text())
DENOM = 2875.0


def _seq(lengths_mb: list[float]) -> dict:
    runs = [{"chrom": "1", "start_bp": 0, "end_bp": 1, "length_mb": v} for v in lengths_mb]
    tot = sum(lengths_mb)
    return {"runs": runs, "n_runs": len(runs), "total_roh_mb": tot, "f_roh": tot / DENOM, "f_roh_long": 0.0, "n_long": 0,
            "long_roh_mb": 0.0, "scanned_autosomal_mb": DENOM, "denominator_complete": True, "context_tier": "x",
            "parameters": {"method": "bcftools_roh"}}


def test_a_typical_outbred_sequence_profile_is_not_founder_tier():
    # NA12878 on the production path: 100.3 Mb total (F_ROH 0.0348), mostly 1-2 Mb runs; a few 2-8 Mb runs
    r = _seq([1.2] * 56 + [3.0] * 8)
    assert r["f_roh"] >= ROH_FOUNDER_F_THRESHOLD
    assert assess_carrier_panel_prior(r)["tier"] == "none"


def test_a_founder_sized_burden_of_long_enough_runs_is_founder_tier():
    need = CAL["threshold"] * DENOM
    r = _seq([1.2] * 20 + [3.0] * int(need / 3.0 + 2))
    out = assess_carrier_panel_prior(r)
    assert out["tier"] == "founder" and out["f_roh_ge_1_5mb"] >= CAL["threshold"]


def test_the_array_path_keeps_its_own_calibration():
    r = {"runs": [], "n_runs": 30, "total_roh_mb": 70.0, "f_roh": 70.0 / 2881.0, "f_roh_long": 0.0, "n_long": 0, "long_roh_mb": 0.0,
         "context_tier": "x", "parameters": {"min_snps": 50}}
    assert assess_carrier_panel_prior(r)["tier"] == "founder"


def test_the_calibration_says_what_the_old_rule_did_on_outbred_genomes():
    assert CAL["metric"] == "F_ROH from runs of at least 1.5 Mb" and 0.010 < CAL["threshold"] < 0.020
    assert all(v > 0.5 for p, v in CAL["old_rule"]["share_above"].items() if p != "FIN")
    assert CAL["share_above"]["outbred_eur"] <= 0.11 and CAL["share_above"]["fin"] >= 0.45
