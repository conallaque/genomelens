# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The full PCA path's confidence label follows the measure, not the existence of a reference file (`ancestry/pca.py`, D20a, 2026-11-24).

It used to say "high" for every call. On 1,250 public founders who were not used to choose the markers, a call with a margin of 0.15 or more matched the recorded group
for 98.5% to 98.8% of people with 390 or more markers and for 92.3% to 97.3% with 100 to 200; a call with a smaller margin matched for 57.2% to 86.8%
(`docs/evidence/ANCESTRY-PANEL-EXPERIMENT.json` and `-250KB.json`). The numbers in the label's note are tied to those files below."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from ancestry import pca

EVIDENCE = Path(__file__).resolve().parents[2] / "docs" / "evidence"


@pytest.mark.parametrize("n_aims, ambiguous, label", [(800, False, "high"), (400, False, "high"), (399, False, "moderate"), (100, False, "moderate"),
                                                     (800, True, "low"), (100, True, "low")])
def test_the_label_is_low_for_a_small_margin_high_for_a_clear_one_from_400_markers_and_moderate_otherwise(n_aims, ambiguous, label):
    got, note = pca.full_pca_confidence(n_aims, ambiguous)
    assert got == label
    assert f"{n_aims} reference AIMs" in note and "ANCESTRY-PANEL-EXPERIMENT" in note and "research panel" in note


def _measured() -> dict[str, tuple[float, float]]:
    """The lowest and highest share right, as a percent with one decimal, for each label's group of calls, over the two committed runs."""
    groups: dict[str, list[float]] = {"high": [], "moderate": [], "low": []}
    for name in ("ANCESTRY-PANEL-EXPERIMENT.json", "ANCESTRY-PANEL-EXPERIMENT-250KB.json"):
        run = json.loads((EVIDENCE / name).read_text(encoding="utf-8"))
        for size in run["sizes"]:
            flag = run["results"][str(size)]["by_ambiguous_flag"]
            clear, small = flag["not ambiguous"], flag["ambiguous"]
            groups["low"].append(round(100 * small["k"] / small["n"], 1))
            groups["high" if size >= 390 else "moderate"].append(round(100 * clear["k"] / clear["n"], 1))
    return {k: (min(v), max(v)) for k, v in groups.items()}


def test_the_numbers_in_the_note_are_the_ones_the_committed_evidence_gives():
    assert _measured() == pca.FULL_PCA_MEASURED
    for ambiguous, n in ((True, 800), (False, 800), (False, 200)):
        label, note = pca.full_pca_confidence(n, ambiguous)
        lo, hi = pca.FULL_PCA_MEASURED[label]
        assert f"{lo}% to {hi}%" in note


def _reference(tmp_path, n_markers: int, per_group: int = 40, seed: int = 5):
    rng = np.random.default_rng(seed)
    groups = pca.SUPERPOPS
    freq = {g: np.clip(rng.beta(0.6, 0.6, n_markers), 0.02, 0.98) for g in groups}
    X = np.vstack([rng.binomial(2, freq[g], size=(per_group, n_markers)) for g in groups]).astype(float)
    labels = [f"1:{1000 + i}:A:G" for i in range(n_markers)]
    ref = tmp_path / "ancestry"
    ref.mkdir()
    np.savez(ref / "kgp_aims.npz", X=X, rsids=np.array(labels), effect_alleles=np.array(["G"] * n_markers), superpop=np.array([g for g in groups for _ in range(per_group)]))
    return ref, labels, freq


def _person(labels, dose):
    rows = [{"rsid": lab, "genotype": "A" * (2 - int(d)) + "G" * int(d), "chrom": "1", "pos": 1000 + i} for i, (lab, d) in enumerate(zip(labels, dose, strict=True))]
    df = pd.DataFrame(rows).set_index("rsid")
    df.attrs["build"] = "grch37"
    return df


@pytest.fixture
def no_figures(monkeypatch):
    monkeypatch.setitem(sys.modules, "matplotlib", None)         # the path skips its plot when matplotlib is absent


def test_through_the_programs_own_path_a_clear_call_from_few_markers_is_moderate_and_a_call_between_two_groups_is_low(tmp_path, monkeypatch, no_figures):
    pytest.importorskip("sklearn")
    ref, labels, freq = _reference(tmp_path, 150)
    monkeypatch.setattr(pca, "REF_DIR", ref)
    monkeypatch.setattr(pca, "_log", lambda *_a, **_k: None)
    rng = np.random.default_rng(11)
    clear = pca._try_full_pca(_person(labels, rng.binomial(2, freq["EAS"])))
    assert clear is not None and clear["primary_population"] == "EAS" and clear["ambiguous"] is False
    assert (clear["confidence"], clear["n_aims_used"]) == ("moderate", 150), "a clear call from 150 markers is below the 400 the measure needs for high"
    half = np.where(np.arange(150) % 2 == 0, rng.binomial(2, freq["EUR"]), rng.binomial(2, freq["AFR"]))
    between = pca._try_full_pca(_person(labels, half))
    assert between is not None and between["ambiguous"] is True and between["confidence"] == "low" and "lean, not a result" in between["confidence_note"]


def test_with_400_markers_a_clear_call_is_high(tmp_path, monkeypatch, no_figures):
    pytest.importorskip("sklearn")
    ref, labels, freq = _reference(tmp_path, 420)
    monkeypatch.setattr(pca, "REF_DIR", ref)
    monkeypatch.setattr(pca, "_log", lambda *_a, **_k: None)
    res = pca._try_full_pca(_person(labels, np.random.default_rng(3).binomial(2, freq["SAS"])))
    assert res is not None and res["primary_population"] == "SAS" and (res["confidence"], res["ambiguous"]) == ("high", False)
    assert "98.5% to 98.8%" in res["confidence_note"]
