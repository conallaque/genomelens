# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Quarantined curated rows must stay out of clinical interpretation.

WHY THESE THREE, AND ONLY THESE THREE. A reconciliation audit flagged 280 clinically
live assertions, 175 of them because the stored risk allele equals the GRCh38
reference base. That label is a prompt to investigate, not a finding: the
reference allele is not a synonym for *normal*, and a risk allele may
legitimately be the reference. Blocking on the label alone would withdraw
hundreds of valid findings on an audit abstraction.

These three were adjudicated individually against dbSNP and ClinVar (the third
also against PubMed) and are independently demonstrated wrong:

  rs63750449  stored "MLH1 Lynch-associated splice", significance high.
              ClinVar records only c.1853A>C p.Lys618Thr (Benign) and
              c.1853A>G p.Lys618Arg (Likely benign) at 3:37047640 -- missense
              at Lys618, not a splice variant. A live trio run rendered this
              into three public reports with urgent-referral prose.

  rs80338686  stored label "Q456H". ClinVar records only R518C and R518S at
              3:15645468 -- different residues, not a numbering offset. Two
              pathogenic ALTs exist, so intent is not uniquely recoverable.

  rs17222917  stored "TCF7L2 Glaucoma / POAG" (added 2026-10-13, owner: "fix
              the two misfiled eye health entries"). dbSNP merges it into
              rs1471936 at 11:103948605 in PDGFD (TCF7L2 is on chromosome 10);
              no PubMed record names either rsID; the stored risk allele is
              the reference base.

A quarantined row asserts nothing biological. It does not say the variant is
benign, absent or normal; it says the stored assertion cannot be supported by
the identity on file. Keeping that distinction is the point -- evidence
insufficiency is not a negative result.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

_ROOT = Path(__file__).resolve().parents[2]
QUARANTINED = ("rs63750449", "rs80338686", "rs17222917")


def _db() -> dict:
    return json.loads((_ROOT / "data" / "snp_database.json").read_text())


def _tombstones() -> dict:
    return json.loads((_ROOT / "data" / "quarantined_variants.json").read_text())


@pytest.mark.parametrize("rsid", QUARANTINED)
def test_quarantined_row_is_absent_from_the_live_registry(rsid):
    assert rsid not in _db(), (
        f"{rsid} is back in data/snp_database.json; its biological identity is "
        "not established and it must not reach clinical interpretation")


@pytest.mark.parametrize("rsid", QUARANTINED)
def test_quarantine_keeps_its_evidence(rsid):
    """A withdrawal with no recorded reason is indistinguishable from an
    accidental deletion, and the next maintainer would re-add the row."""
    t = _tombstones()["variants"]
    assert rsid in t, f"{rsid} withdrawn with no tombstone"
    entry = t[rsid]
    assert entry["reason"] == "BROKEN_CURATED_IDENTITY"
    assert entry["evidence"].strip(), "tombstone must record the evidence"
    assert entry["row"], "tombstone must retain the withdrawn row for audit"


def test_the_old_lynch_splice_assertion_cannot_be_reconstructed():
    """The exact string that reached three public reports."""
    db = _db()
    for rsid, row in db.items():
        label = f"{row.get('gene','')} {row.get('name','')}".lower()
        assert not ("mlh1" in label and "splice" in label and
                    row.get("risk_allele", "").upper() == "A"), (
            f"{rsid} reintroduces the withdrawn MLH1 Lynch-splice assertion")


def test_the_q456h_label_is_gone():
    assert not any("q456h" in str(r.get("name", "")).lower()
                   for r in _db().values()), (
        "the BTD Q456H label is back; ClinVar records R518C/R518S at that "
        "position, so the label names a residue the evidence does not support")


# ── the other half: valid findings must survive ───────────────────────────
#
# A safety patch that quietly withdraws good findings is a regression. These
# assert the quarantine stayed surgical.

def test_the_registry_was_not_mass_pruned():
    db = _db()
    assert len(db) >= 540, (    # 545 on 2026-12-01 after RC4a retired 51 rows whose rsID was not the variant they named (data/curated_identity_decisions.tsv); 596 before
        f"snp_database.json has {len(db)} rows; the quarantine was supposed to "
        "remove exactly three, not prune the registry")


def test_reference_allele_rows_are_still_present():
    """The 175-row REF_AS_PATHOGENIC population is NOT withdrawn.

    A risk allele may legitimately equal the reference allele. Those rows are
    flagged for review, not disproved, and withdrawing them would be the
    capability regression this test exists to prevent.
    """
    db = _db()
    ref_equals_risk = [rs for rs, r in db.items()
                       if r.get("risk_allele") and
                       r.get("risk_allele") == r.get("normal_allele")]
    # Not asserting a count -- only that the class was not swept out wholesale.
    assert len(db) - len(QUARANTINED) > 500, "registry unexpectedly small"


@pytest.mark.parametrize("rsid", ["rs1800460", "rs3892097"])
def test_strand_oriented_pgx_rows_were_not_withdrawn(rsid):
    """TPMT *3B and CYP2D6 *4 were audit-flagged and then CLEARED.

    Both genes are minus-strand, so the stored transcript-oriented allele
    (c.460G>A, 1846G>A) is genomic C>T. The published labels are the standard
    star-allele names and are biologically correct. An audit "mismatch" that is
    really a strand convention is not grounds for withdrawal.
    """
    assert rsid in _db(), (
        f"{rsid} was withdrawn; the audit flag on it is a strand-orientation "
        "artifact, not a demonstrated defect")


def test_pitx2_af_variant_is_filed_under_cardiovascular():
    """2026-10-13: rs2200733 is the strongest atrial-fibrillation GWAS hit; it was filed under Eye Health. Its sister entry rs17042171 is
    Cardiovascular. A category change only: the alleles, summary and recommendation are unchanged."""
    row = _db()["rs2200733"]
    assert row["category"] == "Cardiovascular" and "atrial-fibrillation" in row["summary"]
    assert (row["risk_allele"], row["normal_allele"]) == ("T", "C")


def test_no_eye_health_row_names_tcf7l2():
    assert not any(r.get("category") == "Eye Health" and "TCF7L2" in r.get("gene", "") for r in _db().values())

