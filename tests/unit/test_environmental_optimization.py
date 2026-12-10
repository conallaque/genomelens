# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Unit tests for environmental_optimization.py."""

from __future__ import annotations

import pandas as pd

from wellness import environmental_optimization as eo


def _df(g: dict) -> pd.DataFrame:
    return pd.DataFrame({"genotype": g})


def test_circadian_evening_type_gets_morning_light_protocol() -> None:
    r = eo.analyze_environmental_optimization(_df({"rs1801260": "GG"}))  # 3111C/C, plus strand
    c = r["circadian"]
    assert "Evening" in c["lean"]
    assert any("light within" in p.lower() or "bright light" in p.lower()
               for p in c["protocol"])


def test_circadian_morning_type() -> None:
    r = eo.analyze_environmental_optimization(_df({"rs1801260": "AA"}))  # 3111T/T, plus strand
    assert "Morning" in r["circadian"]["lean"]


def test_exercise_power_lean_from_actn3_rr_plus_ace_dd() -> None:
    r = eo.analyze_environmental_optimization(_df({"rs1815739": "CC", "rs4343": "GG"}))
    assert "Power" in r["exercise"]["lean"]
    assert r["exercise"]["power_score"] > r["exercise"]["endurance_score"]


def test_exercise_endurance_lean_from_actn3_xx() -> None:
    r = eo.analyze_environmental_optimization(_df({"rs1815739": "TT", "rs4343": "AA"}))
    assert "Endurance" in r["exercise"]["lean"]


def test_vitamin_d_latitude_drives_months() -> None:
    high = eo.analyze_environmental_optimization(_df({}), latitude=55.0)
    low = eo.analyze_environmental_optimization(_df({}), latitude=10.0)
    assert "October" in high["vitamin_d"]["protocol"][0] or high["vitamin_d"]["supplement_months"]
    # tropical latitude → little/no supplementation from latitude alone
    assert "not needed" in low["vitamin_d"]["supplement_months"].lower()


def test_vitamin_d_tendency_higher_with_low_alleles() -> None:
    r = eo.analyze_environmental_optimization(
        _df({"rs2282679": "GG", "rs10741657": "AA", "rs12785878": "GG", "rs2228570": "AA"}),
        latitude=43.0)
    assert "Higher" in r["vitamin_d"]["tendency"]


def test_available_true_even_with_no_genotypes_due_to_latitude_guidance() -> None:
    r = eo.analyze_environmental_optimization(_df({}), latitude=43.0)
    # vitamin-D latitude guidance always available
    assert r["available"] is True
    assert r["vitamin_d"] is not None


def test_a_failed_analyser_is_recorded_not_reported_as_no_findings(monkeypatch):
    """A crash and an absence of findings are different states.

    `suppress(Exception)` around each sub-analysis collapsed them: both
    left the value None, `available` went False, and the reader was told
    there was nothing to report when in fact the analyser had died. This
    drives a real exception rather than asserting on the happy path,
    because the happy path passed before the field existed.
    """
    import pandas as pd

    import wellness.environmental_optimization as E

    def _boom(*a, **k):
        raise ValueError("synthetic analyser failure")

    monkeypatch.setattr(E, "analyze_circadian_light", _boom)
    out = E.analyze_environmental_optimization(
        pd.DataFrame(columns=["rsid", "chrom", "pos", "genotype"]))

    assert "circadian" in out["failed_analyses"], out["failed_analyses"]
    assert "synthetic analyser failure" in out["failed_analyses"]["circadian"]
    assert out["circadian"] is None
    # the siblings must still have run
    assert "exercise" not in out["failed_analyses"]
    assert "vitamin_d" not in out["failed_analyses"]


# ── NOTE ON VERIFYING THE GUARD ABOVE ────────────────────────────────────
# The test above was positive-controlled against the PRE-FIX code, and the
# first attempt at that control was worthless in a way worth recording,
# because the mistake looks like diligence while it is running.
#
# The check was `git checkout wellness/environmental_optimization.py`, then
# re-run the test and confirm it fails. It passed, which reads as "the guard
# is decorative". It was not: the fix had already been COMMITTED, so the
# checkout restored the fixed file and the control compared the new code
# against itself. A clean tree makes `git checkout` a no-op, and a no-op
# control always agrees with you.
#
# The control that actually discriminates names the commit before the fix:
#
#     git show 95ab0e4:wellness/environmental_optimization.py > <the file>
#     python3 -m pytest tests/unit/test_environmental_optimization.py \
#         -k failed_analyser        # -> KeyError: 'failed_analyses'
#
# Against that version the three `contextlib.suppress(Exception)` blocks are
# present, `failed_analyses` does not exist, and the test fails as it should.
# The general rule: a positive control must restore the defect, and once the
# fix is committed the working tree is no longer where the defect lives.
