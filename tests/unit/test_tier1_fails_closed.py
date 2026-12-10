# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The curated-row checks fail closed when the GRCh38 coordinate registry cannot be read.

`curated_row_is_orientable`, `curated_letter_countable` and `curated_rsid_is_distinct` used to return `(True, "")`
when the registry failed to load, so every row passed unchecked, including the reference-equal rows the orientation
check exists to stop (a homozygous-reference genome would score two pathogenic copies). Since 2026-11-15 they refuse
the row with a reason instead, and the run log says so once. A row the registry simply does not place still passes.
"""
import pytest

from core import rsid_coordinates, tier1


@pytest.fixture
def unreadable_registry(monkeypatch):
    def broken(_rsid):
        raise OSError("registry file missing")
    monkeypatch.setattr(rsid_coordinates, "lookup", broken)
    monkeypatch.setattr(tier1, "_REGISTRY_WARNED", False)


def test_each_check_refuses_with_a_reason(unreadable_registry):
    checks = {
        "orientable": tier1.curated_row_is_orientable("rs63750449", "A"),
        "countable": tier1.curated_letter_countable("rs1800562", "A"),
        "distinct": tier1.curated_rsid_is_distinct("rs699", {"rs699": {"gene": "AGT"}}),
    }
    for name, (ok, why) in checks.items():
        assert ok is False, f"{name} let a row through with the registry unreadable"
        assert "coordinate registry could not be read" in why and "OSError" in why, (name, why)


def test_the_run_log_warns_once(unreadable_registry, capsys):
    for rsid in ("rs1800562", "rs1799945", "rs80357906"):
        tier1.curated_letter_countable(rsid, "A")
    out = capsys.readouterr().out
    assert out.count("coordinate registry could not be read") == 1


def test_a_row_the_registry_does_not_place_still_passes(monkeypatch):
    monkeypatch.setattr(rsid_coordinates, "lookup", lambda _rsid: None)
    assert tier1.curated_letter_countable("rs_not_placed", "A") == (True, "")
    assert tier1.curated_rsid_is_distinct("rs_not_placed", {}) == (True, "")
