# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The disclosure scanner must be able to say BLOCKED, not only CLEAN.

A scanner is only evidence if it has been shown to fire. Every test here that
asserts the real artifact is clean is paired with a positive control that
plants the corresponding offense and asserts the scanner catches it.
"""

from __future__ import annotations

import pytest

from econ.partner_summary import build_partner_summary, partner_safe
from econ.report_payload import build_payload
from report import partner_report as pr
from tools import partner_disclosure_scan as scan


@pytest.fixture(scope="module")
def artifact():
    return pr.render_partner_report(
        build_partner_summary(build_payload()),
        mode=pr.SHAREABLE_SYNTHETIC_PARTNER_DEMO)


# ── the vocabulary is real ────────────────────────────────────────────────

def test_the_private_vocabulary_is_derived_and_non_empty():
    """Anti-vacuity: a scanner with an empty word list passes everything."""
    paths = scan.private_module_paths()
    assert len(paths) > 40, f"only {len(paths)} private module paths found"
    assert "core/locus_resolution.py" in paths
    assert "econ.health_economics" in paths
    assert scan.private_data_files(), "no private data files enumerated"


def test_the_vocabulary_tracks_the_tree_rather_than_a_hand_list():
    """Every name comes off disk, so renaming a module cannot leave a stale
    entry silently passing."""
    from pathlib import Path
    on_disk = {f"econ/{f.name}" for f in (scan.REPO_ROOT / "econ").glob("*.py")
               if f.name != "__init__.py"}
    assert on_disk <= scan.private_module_paths()


# ── trade-secret firewall ─────────────────────────────────────────────────

def test_the_real_artifact_discloses_no_private_implementation(artifact):
    found = scan.scan_trade_secrets(artifact)
    assert not found, "\n".join(str(f) for f in found)


@pytest.mark.parametrize("planted", [
    "core/locus_resolution.py",
    "econ.attribution_model",
    "CANONICAL_REGISTRY",
    "allele_dose",
    "P_MANAGEMENT_CHANGES",
])
def test_a_planted_private_reference_is_caught(artifact, planted):
    """POSITIVE CONTROL. Each of these is a real internal name."""
    dirty = artifact.replace("</body>", f"<p>{planted}</p></body>")
    assert dirty != artifact, "the control planted nothing"
    found = scan.scan_trade_secrets(dirty)
    assert any(planted in f.token or f.token in planted for f in found), (
        f"scanner did not catch {planted!r}")


def test_a_private_reference_hidden_in_an_attribute_is_still_caught(artifact):
    """The trade-secret pass reads raw HTML, not just visible text, because a
    leak in a title or data- attribute is still a leak."""
    dirty = artifact.replace("<body>", '<body data-src="core/snp_registry.py">')
    assert dirty != artifact
    assert scan.scan_trade_secrets(dirty)


def test_provenance_a_partner_is_entitled_to_is_not_flagged(artifact):
    """NEGATIVE CONTROL. A build hash and the serialized payload name are
    provenance, not mechanism; flagging them would make the scanner useless."""
    ok = artifact.replace(
        "</body>",
        "<p>Build 6a27581 · economics-payload.json · expected present value "
        "· trigger probability · discount rate 3%</p></body>")
    assert not scan.scan_trade_secrets(ok), "scanner flagged legitimate provenance"


# ── commercial-claim firewall ─────────────────────────────────────────────

def test_the_real_artifact_makes_no_unsupported_commercial_claim(artifact):
    found = scan.scan_commercial_claims(artifact)
    assert not found, "\n".join(str(f) for f in found)


@pytest.mark.parametrize("claim", [
    "a $12 billion addressable market",
    "the total addressable market for WGS",
    "delivers 10x ROI for sequencing providers",
    "guaranteed savings on every genome",
    "the market-leading economic layer",
    "the best platform for genomic economics",
    "proven ROI across every cohort",
    "GenomeLens will save $4,000 per patient",
    "clinically validated across 40,000 genomes",
])
def test_a_planted_commercial_claim_is_caught(artifact, claim):
    """POSITIVE CONTROL."""
    dirty = artifact.replace("</body>", f"<p>{claim}</p></body>")
    assert dirty != artifact
    assert scan.scan_commercial_claims(dirty), f"not caught: {claim!r}"


def test_the_claim_pass_ignores_stylesheets(artifact):
    """A CSS rule cannot make a market claim. Scanning raw HTML for these
    patterns produced noise that buried the real findings."""
    dirty = artifact.replace("</style>", ".best-platform{color:red}</style>")
    assert dirty != artifact
    assert not scan.scan_commercial_claims(dirty)


# ── redaction preserves meaning ───────────────────────────────────────────

def test_redaction_replaces_module_references_without_gutting_the_sentence():
    raw = ("This pipeline reaches HLA-B*57:01 by TAG PROXY rather than direct "
           "typing, and `core.hla_state` records the tag disagreement between "
           "routes (rs763035 vs rs2395029).")
    out = partner_safe(raw)
    assert "core.hla_state" not in out
    assert "an internal consistency check" in out
    # the substance survives: a partner still learns WHY it was refused
    assert "TAG PROXY" in out and "disagreement" in out


def test_redaction_is_applied_to_every_refusal_reason():
    summary = build_partner_summary(build_payload())
    assert summary.refusals, "vacuous: no refusals"
    joined = " ".join(r["reason"] for r in summary.refusals)
    assert not scan.scan_trade_secrets(joined), "a refusal reason leaked"


def test_redaction_would_have_been_needed(monkeypatch):
    """Anti-vacuity: prove the raw payload really does cite an internal module,
    so the redaction above is doing work rather than passing by luck."""
    payload = build_payload()
    raw = " ".join(str(f.get("blocked") or "") for f in payload.frontier)
    assert scan.scan_trade_secrets(raw), (
        "no internal reference in raw refusal prose; redaction is untested")
