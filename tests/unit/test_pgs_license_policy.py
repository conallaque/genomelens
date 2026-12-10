# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PGS licensing: three questions, three answers, none inferred from another.

BUNDLING, RUNTIME USE AND COMMERCIAL USE ARE INDEPENDENT. An earlier
disposition recorded USER_SUPPLIED_ONLY as though it settled all three. It
settles bundling. That an end user downloaded the weights themselves
establishes nothing about whether this software may operate the model
commercially, and using it that way would be a workaround for a permission
requirement rather than a resolution of one.

PER SCORE, NOT PER CATALOG. The Catalog publishes no blanket license and
defers to each score's authors. Three of fifteen carry a materially
different license -- the Khera scores say in terms that they are free for
academic research and that commercial users should contact the Broad.

A LICENSING REFUSAL IS NOT A SCIENTIFIC ONE. A score withheld under build
policy must never read as a score the genome could not support.
"""

import json
import pathlib
import subprocess

import pytest

from core.pgs_policy import (COMMERCIAL_PERMISSION_REQUIRED,
                             LICENSE_UNREVIEWED, NOT_IN_REGISTRY, decide,
                             registry, restricted_ids, verify_weights)

_ROOT = pathlib.Path(__file__).resolve().parents[2]
_KHERA = ("PGS000014", "PGS000016", "PGS000027")


def test_the_registry_covers_every_score_the_pipeline_names():
    import re
    named = set(re.findall(r"PGS\d{6}", (_ROOT / "setup.py").read_text()))
    assert named
    assert named <= set(registry()), sorted(named - set(registry()))


@pytest.mark.parametrize("pgs_id", _KHERA)
def test_the_khera_scores_require_commercial_permission(pgs_id):
    """Read verbatim from the Catalog's own REST record, not inferred."""
    row = registry()[pgs_id]
    assert "commercial purposes" in row["license_text"]
    assert "broadinstitute" in (row["commercial_contact"] or "")
    assert row["commercial_use"] == "permission_required"


@pytest.mark.parametrize("pgs_id", _KHERA)
def test_a_commercial_build_refuses_them_with_the_right_code(pgs_id):
    d = decide(pgs_id, commercial=True)
    assert d.allowed is False
    assert d.reason_code == COMMERCIAL_PERMISSION_REQUIRED


@pytest.mark.parametrize("pgs_id", _KHERA)
def test_a_research_build_may_use_them(pgs_id):
    """Their license grants academic research use explicitly. This is read
    from the license text, NOT inferred from the user being an individual."""
    assert decide(pgs_id, commercial=False).allowed is True
    assert registry()[pgs_id]["academic_research_use"] == "allowed"


def test_user_supplied_does_not_authorise_commercial_use():
    """THE CONFLATION THIS FILE EXISTS TO PREVENT."""
    row = registry()["PGS000014"]
    assert row["user_supplied_allowed"] is True
    assert row["bundled_by_genomelens"] is False
    assert decide("PGS000014", commercial=True).allowed is False


def test_the_catalog_default_is_unreviewed_not_permitted():
    """The other twelve defer to author restrictions without stating any.
    That is an absence of information, and absence is not permission."""
    d = decide("PGS000004", commercial=True)
    assert d.allowed is False
    assert d.reason_code == LICENSE_UNREVIEWED


def test_an_unregistered_score_fails_closed_commercially():
    d = decide("PGS999999", commercial=True)
    assert d.allowed is False
    assert d.reason_code == NOT_IN_REGISTRY


def test_the_two_restricted_groups_carry_different_reason_codes():
    """Anti-vacuity: if one global policy were applied, the codes would be
    identical and the per-score table would be pointless."""
    codes = {decide(p, commercial=True).reason_code for p in registry()}
    assert len(codes) >= 2


def test_a_refusal_says_it_is_policy_not_evidence():
    d = decide("PGS000014", commercial=True)
    assert d.is_licensing_refusal is True
    assert "not for want of genomic evidence" in d.reason


def test_research_builds_are_not_blanket_refused():
    """Anti-vacuity in the other direction: a policy that refused
    everything everywhere would pass every test above and be useless."""
    assert restricted_ids(commercial=False) == []
    assert len(restricted_ids(commercial=True)) == len(registry())


# ── user-supplied weight verification ─────────────────────────────────────

def test_a_matching_file_verifies():
    assert verify_weights("PGS000014", header_id="PGS000014",
                          variant_count=6_917_436).ok


def test_a_filename_is_not_provenance():
    """Accepting a file because its name matches would let any content be
    scored under any score's identity, carrying that score's published
    performance claims with it."""
    r = verify_weights("PGS000014", header_id="PGS000027",
                       variant_count=100)
    assert not r.ok
    assert any("header declares" in p for p in r.problems)
    assert any("variant count" in p for p in r.problems)


def test_harmonisation_drift_is_tolerated_but_a_different_score_is_not():
    """Lift-over legitimately drops a few variants; the tolerance must not
    be so wide that another score slips through."""
    n = registry()["PGS000014"]["variants_number"]
    assert verify_weights("PGS000014", header_id="PGS000014",
                          variant_count=int(n * 0.99)).ok
    assert not verify_weights("PGS000014", header_id="PGS000014",
                              variant_count=int(n * 0.5)).ok


# ── the packaging safeguard ───────────────────────────────────────────────

def _distributable_paths() -> list[str]:
    """Everything a build would ship: tracked files plus packaging inputs."""
    tracked = subprocess.run(["git", "ls-files"], capture_output=True,
                             text=True, cwd=_ROOT).stdout.split()
    return tracked


def test_no_pgs_weight_file_is_tracked():
    assert not [p for p in _distributable_paths()
                if "pgs_scores" in p or p.endswith("_hmPOS_GRCh38.txt.gz")]


def test_no_packaging_manifest_would_sweep_the_weights_in():
    """GIT STATUS IS NOT ENOUGH. Weights can still reach a wheel, an sdist,
    a container image or a release archive through a recursive include. If
    a packaging manifest ever appears, it must not pull reference/ in."""
    for name in ("MANIFEST.in", "pyproject.toml", "setup.cfg", "Dockerfile",
                 ".dockerignore"):
        f = _ROOT / name
        if not f.exists():
            continue
        text = f.read_text()
        assert "pgs_scores" not in text, f"{name} references pgs_scores"
        if name == "MANIFEST.in":
            assert "recursive-include reference" not in text, (
                "MANIFEST.in would sweep reference/ into an sdist")
        if name == "Dockerfile":
            assert not any(
                line.strip().startswith("COPY .") and "reference" not in text
                for line in text.splitlines()), (
                "a bare COPY . would copy reference/ into the image unless "
                ".dockerignore excludes it")


def test_the_gitignore_still_excludes_the_weights_directory():
    assert "reference/" in (_ROOT / ".gitignore").read_text()
