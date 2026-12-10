# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Keratoconus as a PGS Catalog panel (2026-10-13): PGS002292, the frequency sidecar, the coverage gate, the absolute-risk line."""
from __future__ import annotations

import gzip
import json
import math
import pathlib

import pandas as pd
import pytest

from core import pgs_policy
from econ import keratoconus_wgs as K
from risk import pgs_catalog as P

ROOT = pathlib.Path(__file__).resolve().parents[2]
SIDECAR = json.loads((ROOT / "data" / "pgs_af" / "PGS002292_nfe_af.json").read_text(encoding="utf-8"))
REAL = P.PGS_DIR / "PGS002292_hmPOS_GRCh38.txt.gz"


def _scoring_file(tmp_path, rows, header_id="PGS002292"):
    f = tmp_path / "PGS002292_hmPOS_GRCh38.txt.gz"
    lines = ["###PGS CATALOG SCORING FILE", f"#pgs_id={header_id}", "rsID\teffect_allele\tother_allele\teffect_weight\thm_chr\thm_pos"]
    lines += ["\t".join(str(x) for x in r) for r in rows]
    with gzip.open(f, "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    return f


def test_the_panel_is_registered_in_the_catalog_setup_and_licence_registry():
    info = P.CONDITIONS["keratoconus"]
    assert info["pgs_id"] == "PGS002292" and info["min_coverage_pct"] == 90 and info["absolute_risk_model"] == "keratoconus"
    assert "PGS002292" in (ROOT / "setup.py").read_text(encoding="utf-8")
    from risk.pgs_cancers import (
        CANCER_CONDITIONS as _RC8_BATCHES,  # each RC8 batch's own entries are counted by its own test (tests/unit/test_pgs_cancers_rc8.py)
    )
    from risk.pgs_cardiometabolic import (
        CARDIOMETABOLIC_CONDITIONS as _RC8_BATCH1,  # counted by tests/unit/test_pgs_cardiometabolic_rc8.py
    )
    assert P.CONDITIONS and len(P.CONDITIONS) - len(_RC8_BATCHES) - len(_RC8_BATCH1) == 14     # two wrong-trait scores left out (RC7 D-A-400)
    # research builds may use it; commercial builds fail closed until its terms are read
    assert pgs_policy.decide("PGS002292", commercial=False).allowed
    d = pgs_policy.decide("PGS002292", commercial=True)
    assert not d.allowed and d.reason_code == pgs_policy.LICENSE_UNREVIEWED


def test_the_sidecar_holds_frequencies_and_never_weights():
    assert SIDECAR["pgs_id"] == "PGS002292" and len(SIDECAR["variants"]) == 36
    for rs, row in SIDECAR["variants"].items():
        assert rs.startswith("rs") and 0.0 < row["af"] < 1.0 and row["nfe_an"] > 10_000 and row["gnomad_variant"], rs
        # the row's fields are exactly these: an allele, a frequency and where it came from; no effect size of any kind
        assert set(row) == {"effect_allele", "af", "gnomad_variant", "nfe_ac", "nfe_an"}, (rs, set(row))
    assert set(SIDECAR) == {"pgs_id", "build", "population", "quantity", "no_weights", "variants"}


def test_a_missing_frequency_is_filled_from_the_sidecar_and_a_files_own_wins(tmp_path):
    rs = "rs4894414"                                              # effect allele T, frequency from the sidecar
    ea = SIDECAR["variants"][rs]["effect_allele"]
    other = "C" if ea == "T" else "T"
    f = _scoring_file(tmp_path, [(rs, ea, other, 0.3, 3, 172279709), ("rs6669560", "T", "C", 0.156, 1, 175024486)])
    v = {x["rsid"]: x for x in P.parse_pgs_scoring_file(f)}
    assert v[rs]["af"] == pytest.approx(SIDECAR["variants"][rs]["af"]) and "sidecar" in v[rs]["af_source"]
    # the effect allele written the other way round flips the frequency
    f2 = _scoring_file(tmp_path, [(rs, other, ea, 0.3, 3, 172279709)])
    assert P.parse_pgs_scoring_file(f2)[0]["af"] == pytest.approx(1.0 - SIDECAR["variants"][rs]["af"])
    # an allele that is neither leaves the frequency unset rather than guessed
    f3 = _scoring_file(tmp_path, [(rs, "G", "A", 0.3, 3, 172279709)])
    assert P.parse_pgs_scoring_file(f3)[0]["af"] is None
    # another score's file is untouched
    f4 = _scoring_file(tmp_path, [(rs, ea, other, 0.3, 3, 172279709)], header_id="PGS999999")
    assert P.parse_pgs_scoring_file(f4)[0]["af"] is None


@pytest.mark.skipif(not REAL.exists(), reason="the approved PGS002292 scoring file is kept locally in reference/pgs_scores, never in git")
def test_the_real_file_agrees_with_the_published_per_sd_odds_ratio():
    vs = P.parse_pgs_scoring_file(REAL)
    assert len(vs) == 36 and all(v["af"] is not None for v in vs)
    var = sum(v["weight"] ** 2 * 2 * v["af"] * (1 - v["af"]) for v in vs)
    implied = math.exp(math.sqrt(var))
    # published odds ratio per SD: 2.14 to 2.86 (econ/keratoconus_wgs.py); an independent check on the frequency table
    assert K.INPUTS["or_per_sd"].low <= implied <= K.INPUTS["or_per_sd"].high and 2.0 < implied < 2.4
    assert {v["rsid"] for v in vs} == set(SIDECAR["variants"])


def _typical_person(vs):
    rows = {}
    for v in vs:
        d = round(2 * v["af"])
        rows[v["rsid"]] = {"genotype": v["effect_allele"] * d + v["other_allele"] * (2 - d), "source": "chip", "r2": 1.0}
    return pd.DataFrame.from_dict(rows, orient="index")


def test_a_typical_genome_scores_near_the_middle_and_carries_an_absolute_risk(tmp_path):
    rows = [(rs, r["effect_allele"], "N", w, 1, 1000 + i) for i, (rs, r, w) in
            enumerate(zip(SIDECAR["variants"], SIDECAR["variants"].values(), [0.2, -0.15, 0.3, 0.1] * 9))]
    rows = [(rs, ea, ("C" if ea != "C" else "T"), w, c, p) for rs, ea, _o, w, c, p in rows]
    vs = P.parse_pgs_scoring_file(_scoring_file(tmp_path, rows))
    assert all(v["af"] is not None for v in vs)
    res = P.calculate_pgs(_typical_person(vs), vs)
    assert res["status"] == "computed" and 20 <= res["percentile"] <= 80 and res["coverage"]["pct_callable"] == 100.0
    ar = P._keratoconus_absolute_risk(res)
    assert ar["relative_to_average"] < 1.5 and ar["lifetime_risk"] < 0.01 and ar["validated_in"] == "European ancestry only"
    assert "about age 40" in ar["window_note"]


def test_the_absolute_risk_rises_with_the_percentile_and_stays_small():
    lo, mid, hi = (P._keratoconus_absolute_risk({"percentile": p}) for p in (3, 50, 99.9))
    assert lo["lifetime_risk"] < mid["lifetime_risk"] < hi["lifetime_risk"] < 0.02
    ext = P._keratoconus_absolute_risk({"percentile": 100.0})           # clamped: a percentile is a rank, never a probability of 1
    assert ext["percentile_used"] == 99.9 and ext["lifetime_risk"] == hi["lifetime_risk"]


def test_a_short_score_is_withheld_when_too_few_loci_could_be_read():
    info = P.CONDITIONS["keratoconus"]
    computed = lambda pct: {"status": "computed", "percentile": 77.7, "coverage": {"total": 36, "pct_callable": pct}}
    assert P._enforce_min_coverage(computed(100.0), info)["status"] == "computed"
    assert P._enforce_min_coverage(computed(91.7), info)["status"] == "computed"
    out = P._enforce_min_coverage(computed(50.0), info)
    assert out["status"] == "insufficient_data" and "percentile" not in out and "90%" in out["reason"] and "variant-only" in out["reason"]
    # a panel without the setting is never gated
    assert P._enforce_min_coverage(computed(10.0), {"label": "x"})["status"] == "computed"
    assert P._enforce_min_coverage({"status": "insufficient_data"}, info)["status"] == "insufficient_data"


def test_the_card_shows_the_absolute_risk_beside_the_percentile():
    from report.renderers import _absolute_risk_html
    assert _absolute_risk_html(None) == ""
    html = _absolute_risk_html(P._keratoconus_absolute_risk({"percentile": 97.0}))
    assert "Absolute lifetime risk" in html and "1 in" in html and "European ancestry only" in html and "earlier detection" in html
