# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read-backed phase covers single-base sites only; a repeat count or an indel is left to the pair estimate (ledger E-905, 2026-12-05). SYNTHETIC genome.

Lane D measured read phase from a REPEAT-count site (UGT1A1 *80 against the TA repeat) on 93 development genomes against the trio-aware 3,202 panel: 111 pairs, 8 phased, 4 of the 8 wrong (stutter, 3 to 6 fragments each); single-base pairs phase at 0.32 percent error. So a
sequence site never reaches the read-backed group, the pairs stay listed, and the estimate ranks them, labeled Estimated and never "Phased from your reads". Single-base phasing keeps its own tests (tests/unit/test_pgx_phasing_e834.py).
"""
from __future__ import annotations

import pytest

from core import read_phasing as RP
from pgx import definition_calls as C

pytest.importorskip("pysam")


def _reader(tmp_path, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return synthetic_reader(tmp_path, "UGT1A1", a, b, "ugt" + "".join(ch for ch in f"{a}{b}" if ch.isalnum()))


def test_a_repeat_site_is_never_sent_to_read_backed_phasing(tmp_path, monkeypatch):
    def boom(*a, **k):
        raise AssertionError("a repeat-count site must not be phased from reads")
    monkeypatch.setattr(RP, "phase_alleles", boom)
    C.set_alignment("/nonexistent/read.bam", None)
    C.set_ancestry("EUR")
    try:
        got = C.call_gene("UGT1A1", None, _reader(tmp_path, "*1", "*80+*28"))
    finally:
        C.set_alignment(None, None)
        C._ANCESTRY.update(set=False, superpopulation=None)
    assert got["pairs"] == ["*1/*80+*28", "*28/*80"] and "phased_from_reads" not in got and not got.get("resolved_by_phasing")
    est = got["estimated_pair"]
    assert est["pair"] == "*1/*80+*28" and est["label"] == "Estimated" and "phased population haplotypes" in est["statement"]      # ranked by the panel, labeled as an estimate


def test_a_clean_insertion_never_reaches_read_backed_phasing_either(tmp_path, monkeypatch):
    """CYP3A5 *7 is a one-base insertion (a sequence-kind site): with it and a single-base change both heterozygous, only single-base pairs may be sent to read phasing, and the insertion never is."""
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    ins_pos = 99652771
    seen = []

    def fake_pair(path, a, b, reference=None):
        seen.append((a.pos, b.pos))
        return RP.PhaseCall(status="unknown", reason="stub")

    def boom(*a, **k):
        raise AssertionError("an indel must not be phased from reads")
    monkeypatch.setattr(RP, "phase_pair", fake_pair)
    monkeypatch.setattr(RP, "phase_alleles", boom)
    C.set_alignment("/nonexistent/read.bam", None)
    try:
        got = C.call_gene("CYP3A5", None, synthetic_reader(tmp_path, "CYP3A5", "*3", "*7", "cyp3a5indel"))
    finally:
        C.set_alignment(None, None)
    assert got["n_positions_read"] > 0
    assert all(ins_pos not in pair for pair in seen), seen          # the insertion never reached the read-phasing function
    assert "phased_from_reads" not in got
