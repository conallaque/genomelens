# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What binds is the license on the version consumed, not on HEAD."""

from core.caller_licensing import (DEPENDENCIES, REFERENCE_DATA,
                                   LicenceBucket, audit, blocked,
                                   hazardous_upgrades)


def test_five_callers_lose_commercial_rights_on_upgrade():
    """A routine dependency bump past the relicense commit converts a
    permissive dependency into one that cannot be shipped at all. The
    license at HEAD is the wrong unit of analysis."""
    assert audit()["relicensed_after_release"] == 5
    assert set(hazardous_upgrades()) == {
        "cyrius", "expansion_hunter", "expansion_hunter_denovo",
        "manta", "smn_copy_number_caller"}
    for k in hazardous_upgrades():
        d = DEPENDENCIES[k]
        assert d.pinned_version, f"{k} is hazardous and unpinned"
        assert d.bucket_at_pin.shippable_commercially
        assert not d.bucket_at_default_branch.shippable_commercially


def test_the_restrictive_licence_bars_derivatives_for_everyone():
    """It is not merely non-commercial: the grant excludes distribution
    and derivative works for research users too."""
    d = DEPENDENCIES["cyrius"]
    assert "PolyForm Strict" in d.licence_at_default_branch
    assert "including noncommercial ones" in d.note


def test_the_clinical_use_bar_is_recorded_separately_from_commercial():
    """One caller is blocked three independent ways, and the clinical
    and service-bureau bars would bind even a non-commercial deployment."""
    d = DEPENDENCIES["aldy"]
    assert d.bucket_at_pin is LicenceBucket.RESTRICTED
    assert "diagnostic purposes" in d.note
    assert "data processing services" in d.note
    assert d.commercial_route and "no obligation" in d.commercial_route


def test_a_permissive_alternative_exists_for_the_blocked_caller():
    """Both blocked CYP2D6 callers have a permissive third option, so
    the pathway is not gated on a license negotiation."""
    assert "aldy" in blocked()
    assert DEPENDENCIES["stellarpgx"].bucket_at_pin \
        is LicenceBucket.PERMISSIVE
    assert DEPENDENCIES["stellarpgx"].purpose == \
        DEPENDENCIES["aldy"].purpose


def test_unverified_is_not_treated_as_permitted():
    """An unread license is a risk, not a permission."""
    assert not LicenceBucket.UNVERIFIED.shippable_commercially
    assert audit()["reference_data_unverified"] == ["pharmvar"]


def test_the_open_reference_database_forbids_derivatives():
    """The intuition inverts: it GRANTS commercial use and FORBIDS
    derivatives, so a reformatted internal index is the risk, not the
    commercial deployment."""
    r = REFERENCE_DATA["imgt_hla"]
    assert r.commercial_use is True
    assert r.bucket is LicenceBucket.RESTRICTED
    assert "NoDerivs" in r.licence
    assert "COMMERCIAL USE IS GRANTED and derivatives are NOT" \
        in r.redistribution_note


def test_the_variant_archive_cannot_grant_what_it_never_held():
    r = REFERENCE_DATA["clinvar_dbsnp"]
    assert "cannot grant rights it never held" in r.redistribution_note
