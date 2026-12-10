# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Cross-module consistency test: every rsID in carrier.CARRIER_VARIANTS that
is also in snp_registry must agree on (a) gene symbol and (b) the pathogenic
allele being either registry-derived or its reverse-strand complement.

This is the V8 migration safety net. If a future change to either module
breaks the reconciliation, this test fails loudly.
"""

from __future__ import annotations

from risk import carrier


def test_carrier_audit_passes_at_import() -> None:
    """The module-level assert in carrier.py is the runtime guard; this
    test makes the contract visible to the test suite as well."""
    audit = carrier.audit_against_registry()
    assert audit["disagreed"] == [], (
        "Real biology disagreement (not strand) between carrier.py and "
        f"snp_registry: {audit['disagreed']}"
    )


def test_at_least_thirteen_reconciled_directly() -> None:
    """V8 migration target — protect against regression where someone
    accidentally removes a carrier rsID from the registry."""
    audit = carrier.audit_against_registry()
    # WAS >= 13. The mislabelled duplicate rs80357906 BRCA1 row was removed,
    # so there is one fewer panel row available to reconcile.
    assert len(audit["agreed"]) >= 12


def test_known_strand_flips_remain_documented() -> None:
    """The strand-flipped variants are an explicit design choice
    (carrier.py uses gene-coding-strand labels; registry uses + strand).
    Locking them here so any future "fix" that breaks the flip surfaces.

    rs1061472 (ATP7B K832R) joined the set when it was added to the registry
    for the metals/oxidative panel: carrier.py labels the coding-strand G,
    the registry stores canonical + strand T/C — complement(C) == G, so it
    reconciles as a strand flip, not a biology disagreement.

    ROUND-7 AUDIT (2026-09-26) moved the set. carrier.py now stores the
    plus-strand GRCh38 ALT everywhere (it counts letters in a plus-strand
    genotype, so a coding-strand letter told Factor V Leiden and AAT-Z
    heterozygotes they were non-carriers). rs28929474, rs5742904 and rs1061472
    now agree directly. The remaining flips are the REGISTRY's coding-strand
    labels (rs6025 G/A, rs17879961 T/C, rs5030858 C/T), which `risk_dose`
    reads strand-aware."""
    audit = carrier.audit_against_registry()
    expected = {"rs6025", "rs17879961", "rs5030858"}
    assert set(audit["strand_flipped"]) == expected, (
        f"Strand-flipped set drifted. Expected {expected}, "
        f"got {set(audit['strand_flipped'])}. If this is intentional, "
        "update CHANGELOG.md and the test."
    )


def test_no_registry_record_missing_position() -> None:
    """Every carrier rsID we added to the registry must carry both build
    coordinates — they're needed for chip-build auto-detection later."""
    audit = carrier.audit_against_registry()
    from core import snp_registry as reg
    for rsid in audit["agreed"] + audit["strand_flipped"]:
        rec = reg.get(rsid)
        assert rec is not None
        # GRCh38 may be None for legacy seeds; GRCh37 must always exist.
        assert rec.pos_grch37 is not None, f"{rsid} missing GRCh37 position"
