# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every bundled production asset has a reviewed usage basis, enforced at runtime.

A license recorded in a document is a license nobody checks. The question
"may this build use this asset?" has to be answerable by the pipeline, or a
restricted asset ships in a commercial product and the first person to notice
is a lawyer.

The three entries here deliberately reach three different conclusions, which
is why they must not be generalized from one another: ClinPGx forbids
commercial sale outright; IPD-IMGT/HLA permits commercial use but forbids
distributing a modified derivative; ExpansionHunter permits everything at one
tag and nothing on master.
"""

import pathlib

import pytest

from core.data_licence import (ASSETS, CommercialUse, DataAsset, unreviewed,
                               usable)


def test_unreviewed_assets_are_named_rather_than_hidden():
    """UNREVIEWED is a legitimate state and must be VISIBLE.

    An earlier version asserted the list was empty, which would have forced
    a guess the moment a genuinely unsettled asset appeared. The PGS Catalog
    is exactly that case: it publishes no blanket license and defers to each
    score's authors, so 'reviewed and permitted' would be a fabrication and
    'forbidden' would be equally unsupported. The honest state is unreviewed,
    which fails closed, and the release gate reads this list.
    """
    assert unreviewed() == ["grch37_gene_lift", "grch37_pharmcat_lift", "kgp_pca_panel", "pgs_catalog_scores", "top_prescribed_drugs", "y_phylogeny"]
    assert usable("pgs_catalog_scores", commercial=True)[0] is False


def test_pgs_weights_are_never_redistributed():
    """STRUCTURAL, not a policy note. The redistribution question is the one
    that attaches an obligation to a shipped artifact, and it does not arise
    because no weight file has ever been tracked."""
    import subprocess
    tracked = subprocess.run(
        ["git", "ls-files", "reference/pgs_scores"],
        capture_output=True, text=True,
        cwd=pathlib.Path(__file__).resolve().parents[2]).stdout.strip()
    assert tracked == "", f"PGS weight files are tracked in git: {tracked[:200]}"


def test_the_pgs_entry_defers_to_the_per_score_policy():
    """A blanket answer would be wrong in both directions, and the earlier
    disposition here was wrong in a specific way: USER_SUPPLIED_ONLY
    treated one answer as three. It settles BUNDLING and says nothing
    about whether the model may be OPERATED commercially."""
    a = ASSETS["pgs_catalog_scores"]
    assert "PER SCORE" in a.licence
    assert a.disposition.startswith("DO_NOT_BUNDLE")
    assert "pgs_policy" in a.disposition
    assert "PGS000014" in a.notes


def test_the_collapsed_disposition_is_not_reachable_from_this_entry():
    """The asset-level registry must not be able to authorize a score. The
    three axes live in core/pgs_policy.py and the commercial answer there
    is per score."""
    from core.pgs_policy import decide
    assert ASSETS["pgs_catalog_scores"].runtime_loaded is True
    assert decide("PGS000014", commercial=True).allowed is False


def test_an_unknown_asset_fails_closed():
    """The default answer to 'may we ship this?' is no."""
    ok, why = usable("something_nobody_registered", commercial=True)
    assert ok is False
    assert "LICENSE_UNREVIEWED" in why


def test_unreviewed_is_treated_as_forbidden_not_permitted():
    a = DataAsset("x", "x", "x", "x", CommercialUse.UNREVIEWED, "", "", False,
                  "", "", "", False)
    assert a.usable_in(commercial=True) is False
    assert a.usable_in(commercial=False) is True


# ── the three assets reach three different conclusions ────────────────────

def test_clinpgx_is_forbidden_commercially():
    ok, why = usable("clinpgx", commercial=True)
    assert ok is False
    assert "LICENSE_DISABLED" in why
    assert ASSETS["clinpgx"].disposition == "DO_NOT_BUNDLE"


def test_clinpgx_records_the_clause_that_actually_binds():
    """CC BY-SA 4.0 alone permits commercial use. The binding sentence is
    the publisher's additional no-sale clause, and recording only the CC
    license would make the asset look usable."""
    notes = ASSETS["clinpgx"].notes
    assert "not in CC BY-SA at all" in notes
    assert "sold for other's private or commercial use" in notes


def test_clinpgx_records_that_the_runtime_scope_is_one_file():
    """442 tracked files, one loaded. The disposition depends on it."""
    assert ASSETS["clinpgx"].path.endswith("clinicalVariants.tsv")
    assert "only ONE is loaded at runtime" in ASSETS["clinpgx"].notes


def test_clinpgx_warns_against_conflating_four_different_publishers():
    """CPIC guidelines, ClinPGx data, PharmVar definitions and FDA labels
    have different terms; an FDA label is a public-domain US government work."""
    notes = ASSETS["clinpgx"].notes
    assert "DO NOT CONFLATE" in notes
    assert "public domain" in notes


def test_ipd_imgt_permits_commercial_use_but_forbids_derivatives():
    """The opposite conclusion to ClinPGx, from the same kind of source.
    Generalizing one to the other would be wrong in both directions."""
    ok, _ = usable("ipd_imgt_hla", commercial=True)
    assert ok is True
    assert "NoDerivs" in ASSETS["ipd_imgt_hla"].redistribution
    assert ASSETS["ipd_imgt_hla"].disposition == "FETCH_OR_USER_SUPPLIED"


def test_ipd_imgt_carries_its_required_citation():
    assert "Barker" in ASSETS["ipd_imgt_hla"].attribution


def test_expansionhunter_permission_depends_on_the_pinned_version():
    """The version IS the license. An unpinned dependency that upgrades past
    v5.0.0 moves this build from permitted to forbidden with no code change."""
    a = ASSETS["expansionhunter"]
    assert usable("expansionhunter", commercial=True)[0] is True
    assert "v5.0.0" in a.version
    assert "PolyForm Strict" in a.licence
    assert a.disposition == "PIN_TAG_ONLY"


# ── the Feist boundary ────────────────────────────────────────────────────

def test_factual_content_does_not_unlock_a_restricted_asset():
    """Feist is not a license override, asserted BEHAVIORALLY.

    A first version of this test scanned the module docstring for a phrase
    and failed on a line wrap -- a brittle string scanner testing prose
    rather than behavior. What actually matters is that an asset whose
    contents are plainly factual (rsID-to-gene-to-drug associations, which
    Feist would place outside copyright) is STILL refused, because the
    refusal comes from the terms accepted on download and not from
    copyright at all.
    """
    clinpgx = ASSETS["clinpgx"]
    assert "annotations" in clinpgx.name.lower()
    assert usable("clinpgx", commercial=True)[0] is False, (
        "a factual dataset must still be refused when its license forbids "
        "commercial sale -- copyrightability is not the operative question")


def test_share_alike_is_tracked_separately_from_commercial_use():
    """Two independent obligations. An asset can permit commercial use and
    still force a derivative to carry its license, and collapsing them
    would lose whichever one is not checked."""
    assert ASSETS["clinpgx"].share_alike is True
    assert ASSETS["ipd_imgt_hla"].share_alike is False


def test_a_research_build_may_use_everything():
    """Anti-vacuity: the gate must discriminate on build kind, not refuse
    unconditionally."""
    for key in ASSETS:
        assert usable(key, commercial=False)[0] is True


def test_both_clinpgx_readers_ask_the_same_licence_question():
    """REGRESSION: one ClinPGx file was gated and the other was not.

    `pgx/pharmgkb.py` refused `cpic_data/clinicalVariants.tsv` on a
    commercial build. `pgx/top_drugs.py::_load_pgkb` read
    `cpic_data/drugs.tsv` -- same publisher, same CC BY-SA-plus-no-sale
    terms, same DO_NOT_BUNDLE disposition -- with no gate at all, and
    `report/renderers.py` printed the evidence levels it returned.

    The registry names ONE path, so it could not govern two files. The
    asymmetry is the defect: a declared restriction that half the readers
    honor is a note, not a gate.
    """
    import os

    import pgx.top_drugs as td

    def _levels(build: str | None) -> int:
        saved = os.environ.get("GENOMELENS_BUILD")
        try:
            if build is None:
                os.environ.pop("GENOMELENS_BUILD", None)
            else:
                os.environ["GENOMELENS_BUILD"] = build
            td._CACHE.clear()
            return len(td._load_pgkb())
        finally:
            td._CACHE.clear()
            if saved is None:
                os.environ.pop("GENOMELENS_BUILD", None)
            else:
                os.environ["GENOMELENS_BUILD"] = saved

    assert _levels("research") > 0, "a research build may read the data"
    assert _levels("commercial") == 0, "a commercial build may not"
    # The default must be the restricted one. `_commercial_build` defaults to
    # True precisely because the failure of the other default is silent.
    assert _levels(None) == 0, "an unset build must default to restricted"


def test_the_licence_file_is_tracked_alongside_the_data():
    """The `*.txt` rule ate cpic_data/LICENSE.txt while the READMEs were
    force-added, so the tree was redistributed with the publisher's READMEs
    kept and its license dropped -- the inverse of the attribution condition.
    """
    import pathlib
    import subprocess

    root = pathlib.Path(__file__).resolve().parents[2]
    tracked = subprocess.run(
        ["git", "ls-files", "cpic_data/"], cwd=root,
        capture_output=True, text=True).stdout.split()
    if not any(f.startswith("cpic_data/") for f in tracked):
        import pytest
        pytest.skip("cpic_data is not tracked in this checkout")
    licences = [f for f in tracked if f.endswith("LICENSE.txt")]
    assert licences, "data is tracked without its license file"
    # One beside every directory that holds a payload the publisher shipped.
    for d in ("cpic_data", "cpic_data/clinicalVariants", "cpic_data/drugs"):
        assert f"{d}/LICENSE.txt" in licences, f"{d} has no tracked license"


def test_the_grch37_lift_table_is_unreviewed_so_a_commercial_build_leaves_it_out_and_a_personal_one_keeps_it():
    """The table moves GRCh37 positions to GRCh38 for the rare-variant list. It is derived from a UCSC chain file whose terms are free for non-commercial use only; whether 61 derived rows follow those terms is not addressed, so the
    honest state is UNREVIEWED, which fails closed."""
    a = ASSETS["grch37_gene_lift"]
    assert a.commercial_use is CommercialUse.UNREVIEWED and a.runtime_loaded is True and a.disposition.startswith("DO_NOT_BUNDLE")
    assert a.usable_in(commercial=False) and not a.usable_in(commercial=True)
    ok, why = usable("grch37_gene_lift", commercial=True)
    assert ok is False and "LICENSE_DISABLED" in why
    assert usable("grch37_gene_lift", commercial=False) == (True, "")
    root = pathlib.Path(__file__).resolve().parents[2]
    assert a.bundle_paths == (a.path,) and (root / a.path).exists(), "what the commercial export drops is the file the lifter reads"
    assert "non-commercial" in a.licence and "UCSC" in a.owner
