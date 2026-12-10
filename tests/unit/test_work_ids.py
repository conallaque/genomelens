# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Opaque model-facing identity, driven by the 16 real Run-02 failures.

Every one of those failures was the model echoing a canonical finding id with
the trailing human-readable annotation stripped. These tests replay all 16
against the new contract, then attack the contract adversarially.
"""
from __future__ import annotations

import pytest

from interpret.work_ids import (WorkIdError, WorkIdMap, is_work_id, make_work_id,
                                normalize)

# The exact ids the model was asked about in Run 02, paired with what it
# actually returned. Parsed from manifest.json coverage.failures.
RUN02_IDENTITY_FAILURES = [
    ("small:CHRNA3:rs1051730:rs1051730 (nicotine)",
     "small:CHRNA3:rs1051730:rs1051730"),
    ("small:CYP1A2:rs762551:*1F (rapid caffeine metabolizer)",
     "small:CYP1A2:rs762551:*1F"),
    ("small:CYP2C9:rs1799853:*2 (reduced function)",
     "small:CYP2C9:rs1799853:*2"),
    ("small:DRD4:rs1800955:C521T (exon 3 promoter)",
     "small:DRD4:rs1800955:C521T"),
    ("small:FGFR2:rs2981582:rs2981582 (breast cancer risk)",
     "small:FGFR2:rs2981582:rs2981582"),
    ("small:GC:rs7041:D416E (Vitamin D binding protein)",
     "small:GC:rs7041:D416E"),
    ("small:HERC2:rs12913832:rs12913832 (eye color)",
     "small:HERC2:rs12913832:rs12913832"),
    ("small:SMAD7:rs4939827:rs4939827 (colorectal cancer risk)",
     "small:SMAD7:rs4939827:rs4939827"),
    ("small:SRD5A2:rs523349:V89L (rs523349)",
     "small:SRD5A2:rs523349:V89L"),
    ("small:TF:rs7385804:rs7385804 (Transferrin)",
     "small:TF:rs7385804:rs7385804"),
    ("small:TOX3:rs3803662:rs3803662 (breast cancer risk)",
     "small:TOX3:rs3803662:rs3803662"),
    ("small:8q24 (MYC enhancer region):rs6983267:rs6983267 (colorectal)",
     "small:8q24 (MYC enhancer region):rs6983267:rs6983267"),
]


@pytest.mark.parametrize("canonical,stripped", RUN02_IDENTITY_FAILURES)
def test_run02_identity_failures_cannot_recur(canonical, stripped) -> None:
    """The model never sees the display string, so it cannot mangle it."""
    m = WorkIdMap([canonical])
    wid = m.to_work(canonical)
    assert wid == "F0001"
    assert canonical not in wid and "(" not in wid
    # the model returns the opaque token; mapping back is exact
    assert m.to_finding(wid) == canonical
    # and the OLD failure mode -- returning a mangled display string -- is
    # now a clean protocol error rather than a lost finding
    with pytest.raises(WorkIdError):
        m.to_finding(stripped)


def test_display_label_may_change_without_moving_identity() -> None:
    """Identity is positional-in-sorted-order over canonical ids, so a batch
    with the same canonical set always maps the same way."""
    ids = ["small:A:rs1:label one", "small:B:rs2:label two"]
    a = WorkIdMap(ids)
    b = WorkIdMap(list(reversed(ids)))
    assert a.to_work(ids[0]) == b.to_work(ids[0])
    assert a.to_work(ids[1]) == b.to_work(ids[1])


# ── adversarial: punctuation and shape cannot move identity ──────────────

@pytest.mark.parametrize("fid", [
    "small:GENE:rs1:has spaces",
    "small:GENE:rs2:has (parentheses)",
    "small:GENE:rs3:has:extra:colons",
    "small:GENE:rs4:has/slashes",
    "small:GENE:rs5:unicode — em dash ε4",
    "small:GENE:rs6:" + "x" * 400,
    "small:GENE:rs7:trailing space ",
])
def test_hostile_labels_round_trip(fid) -> None:
    m = WorkIdMap([fid])
    assert m.to_finding(m.to_work(fid)) == fid


def test_repeated_rsid_in_different_findings_do_not_collide() -> None:
    a = "small:GENEA:rs1801133:variant"
    b = "small:GENEB:rs1801133:variant"
    m = WorkIdMap([a, b])
    assert m.to_work(a) != m.to_work(b)
    assert m.to_finding(m.to_work(a)) == a
    assert m.to_finding(m.to_work(b)) == b


def test_nearly_identical_labels_do_not_collide() -> None:
    a = "small:TYR:rs1042602:Ser192Tyr"
    b = "small:TYR:rs1042602:Ser192Tyr "
    c = "small:TYR:rs1042602:Ser192Tyr(x)"
    m = WorkIdMap([a, b, c])
    assert len({m.to_work(x) for x in (a, b, c)}) == 3


def test_long_label_cannot_truncate_into_another_identity() -> None:
    base = "small:GENE:rs1:" + "y" * 200
    other = base[:120]
    m = WorkIdMap([base, other])
    assert m.to_work(base) != m.to_work(other)


# ── adversarial: invalid tokens fail CLOSED ──────────────────────────────

@pytest.mark.parametrize("bad", [
    "", "   ", None, "F", "F1", "F999", "G0001", "0001",
    "rs1051730", "small:CHRNA3:rs1051730", "F0001x", "F0001 F0002",
])
def test_invalid_tokens_are_rejected(bad) -> None:
    m = WorkIdMap(["small:A:rs1:x"])
    with pytest.raises(WorkIdError):
        m.to_finding(bad)


def test_unissued_but_well_formed_id_is_rejected() -> None:
    """An invented token of the right SHAPE must still fail."""
    m = WorkIdMap(["small:A:rs1:x"])
    with pytest.raises(WorkIdError):
        m.to_finding("F0099")


def test_case_and_whitespace_are_tolerated_but_nothing_else() -> None:
    m = WorkIdMap(["small:A:rs1:x"])
    assert m.to_finding(" f0001 ") == "small:A:rs1:x"


def test_duplicate_returned_ids_fail() -> None:
    m = WorkIdMap(["small:A:rs1:x", "small:B:rs2:y"])
    with pytest.raises(WorkIdError):
        m.resolve_all(["F0001", "F0001"])


def test_missing_ids_are_reported_not_silently_dropped() -> None:
    m = WorkIdMap(["small:A:rs1:x", "small:B:rs2:y", "small:C:rs3:z"])
    resolved, missing = m.resolve_all(["F0002"])
    assert resolved == {"F0002": "small:B:rs2:y"}
    assert missing == ["F0001", "F0003"]


def test_reordered_responses_still_map_correctly() -> None:
    ids = ["small:A:rs1:x", "small:B:rs2:y", "small:C:rs3:z"]
    m = WorkIdMap(ids)
    resolved, missing = m.resolve_all(["F0003", "F0001", "F0002"])
    assert missing == []
    assert resolved["F0003"] == "small:C:rs3:z"


def test_no_fuzzy_matching_whatsoever() -> None:
    """A near-miss must never resolve. Attaching an interpretation to the
    wrong variant is worse than failing the batch."""
    m = WorkIdMap(["small:A:rs1:x"])
    for near in ("F0002", "F00011", "F001", "FO001"):
        with pytest.raises(WorkIdError):
            m.to_finding(near)


def test_helpers() -> None:
    assert make_work_id(1) == "F0001" and make_work_id(1234) == "F1234"
    assert is_work_id("F0001") and is_work_id(" f0002 ")
    assert not is_work_id("rs123") and not is_work_id("F12")
    assert normalize(" f0001 ") == "F0001"
