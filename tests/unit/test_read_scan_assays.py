# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Replacement-cost claims for the read-level scans: priced from the CMS CLFS file, claimed only for what the run answered. 2026-11-07."""
from __future__ import annotations

from types import SimpleNamespace

from core.repeat_calls import RepeatCall
from core.repeat_calls import RepeatCallStatus as S
from econ.pathways.testing import test_substitution as ts


def _scan(*pairs):
    calls = tuple(RepeatCall("L", g, st, allele_1_repeat_count=(20 if st.carries_a_count else None)) for g, st in pairs)
    return SimpleNamespace(usable=True, calls=calls)


def test_the_rate_table_is_the_cms_file_and_covers_every_claimable_code():
    doc = ts.read_assay_rates()
    assert "PUF_CLFS_CY2026_Q3V1" in doc["source"]
    for code in set(ts.REPEAT_DETECT_CPT.values()) | set(ts.REPEAT_CONFIRM_CPT.values()) | {ts.MITO_SEQUENCE_CPT}:
        assert doc["codes"][code]["rate_usd"] > 0
    assert doc["codes"]["81271"]["rate_usd"] == 137.00 and doc["codes"]["81460"]["rate_usd"] == 1287.00 and doc["codes"]["81243"]["rate_usd"] == 57.04


def test_nothing_new_is_claimed_unless_a_scan_answered_it():
    base = ts.substitution_value(input_type="wgs", has_reads=True)
    assert base["total_usd"] == 990.60 and base["n_tests"] == 5                                   # unchanged for a run with no repeat or mtDNA scan
    claimed = ts.substitution_value(input_type="wgs", has_reads=True, performed={"81271"})
    assert claimed["total_usd"] == round(990.60 + 137.00, 2)
    row = next(t for t in claimed["tests"] if t["cpt"] == "81271")
    assert "PUF_CLFS_CY2026_Q3V1" in row["source"] and row["requires_reads"]
    assert ts.substitution_value(input_type="wgs", has_reads=False, performed={"81271"})["total_usd"] == 990.60   # a read-level assay needs the reads
    assert ts.substitution_value(input_type="chip", performed={"81271"})["total_usd"] == 0.0


def test_only_usable_calls_and_a_deep_enough_mito_scan_are_claimed():
    rep = _scan(("HTT", S.DIRECT_REPEAT_CALL), ("FMR1", S.OUTSIDE_CALLER_RANGE), ("FXN", S.DIRECT_REPEAT_CALL_LOW_CONFIDENCE),
                ("DMPK", S.UNRESOLVED), ("C9orf72", S.DIRECT_REPEAT_CALL))
    assert ts.performed_from_scans(rep, None) == {"81271", "81243"}                                  # low confidence, unresolved, and a gene with no code claim nothing
    deep = SimpleNamespace(usable=True, mean_depth=900.0)
    thin = SimpleNamespace(usable=True, mean_depth=40.0)
    assert ts.performed_from_scans(None, deep) == {"81460"} and ts.performed_from_scans(None, thin) == set()
    assert ts.performed_from_scans(SimpleNamespace(usable=False, calls=()), SimpleNamespace(usable=False, mean_depth=900.0)) == set()


def test_no_characterization_code_and_no_deletion_code_is_ever_claimed():
    claimable = set(ts.REPEAT_DETECT_CPT.values()) | {ts.MITO_SEQUENCE_CPT}
    assert not claimable & set(ts.REPEAT_CONFIRM_CPT.values()) and "81465" not in claimable
    assert ts.confirmation_cost("HTT")["rate_usd"] == 274.83 and ts.confirmation_cost("C9orf72") is None
