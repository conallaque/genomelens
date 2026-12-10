# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D15 - the PRODUCTION headline is keyed on a stable identity.

`econ/qualified_surface.QualifiedEconomics.total` is the number a
reader sees, reached from both the JSON payload and the HTML renderer.
These tests pin the two defects found in its dedup key.

Contract: docs/evidence/D15-AGGREGATION-SPEC.md
"""
from __future__ import annotations

import pytest

from econ.pgx_pathways import SECONDARY_BENEFIT_IDS
from econ.qualified_surface import UNKEYED, from_pgx_rows, headline_key


def _row(gene, drug, value, *, kind="pgx", bid=""):
    return {"kind": kind, "gene": gene, "canonical_benefit_id": bid,
            "outcome_value": value, "finding": f"{gene} ({drug})",
            "comparator": "usual care", "provenance_basis": "synthetic",
            "result_qualification_reason": "synthetic fixture"}


# ── The warfarin double-count ─────────────────────────────────────────

def test_cyp2c9_and_vkorc1_resolve_to_one_warfarin_decision():
    """THE LIVE DEFECT. Two genes inform ONE warfarin dose. Keying on
    the gene symbol gave them two ids, and two ids are two economic
    credits for one averted bleed."""
    rows = [_row("CYP2C9", "warfarin", 120.0),
            _row("VKORC1", "warfarin", 120.0)]
    keys = {r.benefit_id for r in from_pgx_rows(rows)}
    assert keys == {"benefit:pgx:warfarin_dosing"}, keys


def test_the_registry_the_fix_relies_on_still_maps_both_genes():
    """If someone removes either mapping, the double-count returns
    silently. Asserted on the registry, not on the code that reads it."""
    assert SECONDARY_BENEFIT_IDS["CYP2C9"] == "benefit:pgx:warfarin_dosing"
    assert SECONDARY_BENEFIT_IDS["VKORC1"] == "benefit:pgx:warfarin_dosing"


def test_a_gene_symbol_is_not_used_where_a_decision_id_exists():
    rows = [_row("CYP2C9", "warfarin", 120.0)]
    bid = from_pgx_rows(rows)[0].benefit_id
    assert "cyp2c9" not in bid.lower()
    assert not bid.startswith("provisional:")


def test_an_explicit_canonical_id_still_wins():
    """The decision registry is a FALLBACK. A row that already carries
    a canonical id must not be re-keyed by gene lookup."""
    rows = [_row("CYP2C9", "warfarin", 120.0, bid="benefit:pgx:explicit")]
    assert from_pgx_rows(rows)[0].benefit_id == "benefit:pgx:explicit"


def test_distinct_drug_decisions_are_not_collapsed():
    """The fix must not over-merge. Two genes on two different drug
    decisions stay two credits."""
    rows = [_row("CYP2C9", "warfarin", 120.0),
            _row("UGT1A1", "irinotecan", 120.0)]
    keys = {r.benefit_id for r in from_pgx_rows(rows)}
    assert keys == {"benefit:pgx:warfarin_dosing",
                    "benefit:pgx:irinotecan_dosing"}


def test_a_non_pgx_finding_in_a_pgx_gene_is_not_given_a_drug_id():
    """The registry maps a gene to the DRUG DECISION it informs. A
    monogenic finding in the same gene is not that decision."""
    rows = [_row("CYP2C9", "n/a", 120.0, kind="monogenic")]
    bid = from_pgx_rows(rows)[0].benefit_id
    assert bid != "benefit:pgx:warfarin_dosing"


# ── The fail-open dedup key ───────────────────────────────────────────

class _Bare:
    """A result-shaped object carrying no benefit id."""
    benefit_id = ""


def test_an_unkeyed_row_has_no_key_rather_than_a_synthetic_one():
    """A memory address is unique by construction, so an unkeyed row
    was GUARANTEED never to collide and therefore always contributed.
    The guard read as a deduplication and behaved as a bypass."""
    assert headline_key(_Bare()) is UNKEYED


def test_two_unkeyed_rows_do_not_get_two_distinct_keys():
    a, b = _Bare(), _Bare()
    assert headline_key(a) is headline_key(b) is UNKEYED
    assert id(a) != id(b)   # distinct objects, deliberately


def test_whitespace_is_not_an_identity():
    class _WS:
        benefit_id = "   "
    assert headline_key(_WS()) is UNKEYED


def test_a_real_id_is_returned_unchanged():
    class _Keyed:
        benefit_id = "benefit:pgx:warfarin_dosing"
    assert headline_key(_Keyed()) == "benefit:pgx:warfarin_dosing"


def test_the_key_helper_has_exactly_one_definition():
    """Two copies of this expression is how the headline and its five
    buckets drifted apart before."""
    import pathlib
    src = pathlib.Path("econ/qualification/qualified_surface.py").read_text()
    assert src.count("def headline_key") == 1
    # The old fallback must not reappear anywhere but the comment that
    # explains why it is gone.
    code = [ln for ln in src.splitlines()
            if "anon:{id" in ln and not ln.lstrip().startswith("#")]
    assert code == [], code


def test_both_summation_paths_call_the_shared_helper():
    import pathlib
    src = pathlib.Path("econ/qualification/qualified_surface.py").read_text()
    assert src.count("headline_key(r)") >= 2


def test_every_total_suffixed_key_in_bucket_is_a_number():
    """A consumer is entitled to sum every `*_total` key in this dict.
    A row LIST under a `_total` name breaks that silently for anyone
    who does not happen to type-check, and it broke exactly one
    existing test rather than all of them."""
    from econ.qualified_surface import QualifiedEconomics
    bucket = QualifiedEconomics(results=()).bucket()
    for k, v in bucket.items():
        if k.endswith("_total"):
            # None is now legitimate and meaningful: nothing qualified,
            # which is NOT the same statement as qualifying to zero. A
            # list or dict under a `_total` name is still a defect.
            assert v is None or isinstance(v, (int, float)), (k, type(v))
        if k.endswith("_count"):
            assert isinstance(v, int), (k, type(v))


def test_an_empty_headline_is_null_and_not_zero():
    """A `0` here asserts a measured portfolio value of zero dollars.
    Nothing-qualified and qualified-to-zero are different findings and a
    reader cannot tell them apart from a `0`."""
    from econ.qualified_surface import QualifiedEconomics
    b = QualifiedEconomics(results=()).bucket()
    assert b["evidence_qualified_total"] is None
    assert b["evidence_qualified_total"] != 0
    assert b["headline_available"] is False
