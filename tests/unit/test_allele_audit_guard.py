# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The allele validator must not report all-clear when it cannot see.

WHY. `load_truth()` originally returned `{}` when data/dbsnp_alleles.tsv was
absent. `audit()` then emitted only UNRESOLVED_IN_DBSNP and `critical()`
returned an empty list, so a test asserting "no critical findings" PASSED on
any checkout where the ground-truth cache had never been built. A guard that
silently says all-clear when blind is worse than no guard at all -- it converts
a missing dependency into a false assurance, which is the same shape as the
defect this module exists to catch.
"""
from __future__ import annotations

import pytest

from core.allele_audit import (SEVERITY, Truth, TruthUnavailable, audit,
                              collect_stored, critical, load_truth, summarize)


def test_missing_ground_truth_raises_instead_of_reporting_all_clear():
    with pytest.raises(TruthUnavailable) as e:
        load_truth("/nonexistent/dbsnp_alleles.tsv")
    assert "refusing to report an all-clear" in str(e.value).lower()


def test_empty_or_headerless_ground_truth_also_raises(tmp_path):
    empty = tmp_path / "empty.tsv"
    empty.write_text("")
    with pytest.raises(TruthUnavailable):
        load_truth(empty)

    wrong = tmp_path / "wrong.tsv"
    wrong.write_text("some\tother\tcolumns\nfoo\tbar\tbaz\n")
    with pytest.raises(TruthUnavailable):
        load_truth(wrong)

    # Header present but every row unusable -> still blind, still raises.
    hollow = tmp_path / "hollow.tsv"
    hollow.write_text("rsid\tchrom\tpos_grch38_1based\tref\talts\n"
                      "rs1\t\t\t\t\n")
    with pytest.raises(TruthUnavailable):
        load_truth(hollow)


def test_opting_out_is_explicit_and_deliberate(tmp_path):
    """A caller may proceed without truth, but only by saying so."""
    assert load_truth(tmp_path / "nope.tsv", required=False) == {}


def test_the_real_cache_loads_and_is_not_trivially_small():
    """Guards against a truncated or half-written cache passing as valid."""
    truth = load_truth()
    assert len(truth) > 500, (
        f"only {len(truth)} ground-truth rows; the cache covers ~643 rsIDs, "
        f"so this looks truncated")
    t = truth.get("rs28940579")
    assert t is not None
    assert (t.chrom, t.pos, t.ref) == ("16", 3_243_310, "A")
    assert set(t.alts) == {"C", "G", "T"} and t.multiallelic


def test_ref_as_pathogenic_outranks_every_other_defect_class():
    """Ordering is load-bearing: it is the only class that can invent a
    positive rather than hide one."""
    assert SEVERITY["ALLELE_EQUALS_REF"] == 0
    assert all(SEVERITY["ALLELE_EQUALS_REF"] < v
               for k, v in SEVERITY.items() if k != "ALLELE_EQUALS_REF")


def test_the_audit_detects_a_planted_ref_as_pathogenic_row():
    """The validator must fire on a synthetic defect, not merely run."""
    from core.allele_audit import StoredAllele
    truth = {"rsX": Truth("rsX", "1", 100, "A", ("G",))}
    planted = [StoredAllele("rsX", "test", "risk_allele", "A", "GENE V1")]
    f = audit(planted, truth)
    assert len(f) == 1 and f[0].kind == "ALLELE_EQUALS_REF"
    assert critical(f) == f
    assert "reference base" in f[0].detail

    # and a correct row must produce nothing
    ok = [StoredAllele("rsX", "test", "risk_allele", "G", "GENE V1")]
    assert audit(ok, truth) == []


def test_the_audit_detects_a_planted_sibling_alt_at_a_multiallelic_site():
    from core.allele_audit import StoredAllele
    truth = {"rsY": Truth("rsY", "1", 200, "A", ("C", "G", "T"))}
    # 'C' is a registered ALT here, so this is a real-but-wrong target rather
    # than a non-existent allele: the row screens for a sibling substitution.
    f = audit([StoredAllele("rsY", "test", "risk_allele", "C", "G V2")], truth)
    assert len(f) == 1
    assert f[0].kind == "MULTIALLELIC_UNVERIFIED"


def test_normal_allele_is_checked_against_ref_not_alt():
    from core.allele_audit import StoredAllele
    truth = {"rsZ": Truth("rsZ", "1", 300, "C", ("G",))}
    assert audit([StoredAllele("rsZ", "t", "normal_allele", "C")], truth) == []
    f = audit([StoredAllele("rsZ", "t", "normal_allele", "G")], truth)
    assert len(f) == 1 and f[0].suggested == "C"


def test_summarize_counts_every_finding():
    f = audit(collect_stored(), load_truth())
    s = summarize(f)
    assert sum(s.values()) == len(f)


# ── an unaudited allele must not yield a confident clinical verdict ─────────

def test_unresolved_identity_is_surfaced_not_swallowed():
    """An rsID with no ground truth must appear as a finding.

    The failure mode being blocked: `audit()` quietly skipping assertions it
    cannot check, so a clean report means "nothing was checkable" rather than
    "nothing is wrong".
    """
    from core.allele_audit import StoredAllele
    truth = {"rsKnown": Truth("rsKnown", "1", 10, "A", ("G",))}
    stored = [StoredAllele("rsKnown", "t", "risk_allele", "G"),
              StoredAllele("rsMystery", "t", "risk_allele", "G")]
    f = audit(stored, truth)
    kinds = {x.kind for x in f}
    assert "UNRESOLVED_IN_DBSNP" in kinds
    unresolved = [x for x in f if x.kind == "UNRESOLVED_IN_DBSNP"]
    assert [x.rsid for x in unresolved] == ["rsMystery"]


def test_every_clinically_claiming_assertion_has_ground_truth():
    """INTENTIONALLY RED until the unresolved rsIDs are dealt with.

    Sources that can assert carrier or affected status are held to a higher
    bar than trait tables: an allele nobody can verify must not be able to
    produce a confident positive or negative. Eight rsIDs have no usable
    GRCh38 placement in dbSNP (five withdrawn, one with no record, two placed
    only on unplaced scaffolds), so any clinical claim resting on them is
    unfalsifiable.

    The fix is NOT to delete this test. It is either to retire those rows from
    the clinical path or to mark them explicitly unresolved so no verdict is
    emitted.
    """
    CLINICAL_SOURCES = {"carrier", "carrier_coordinates"}
    truth = load_truth()
    offenders = sorted({
        (s.rsid, s.source, s.label)
        for s in collect_stored()
        if s.source in CLINICAL_SOURCES
        and s.value.upper() not in ("", "-", "NONE")
        and s.rsid not in truth})
    assert not offenders, (
        "clinical assertions with no verifiable genomic identity — each can "
        "emit a carrier/affected verdict that cannot be checked against any "
        "assembly:\n  " + "\n  ".join(f"{r} ({src}) {lbl}"
                                      for r, src, lbl in offenders))
