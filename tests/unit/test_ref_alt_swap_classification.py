# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The REF_ALT_SWAPPED population, classified semantically rather than swapped.

WHY THIS IS NOT A SWAP-AND-GO. "Stored REF and ALT look transposed" is one
syntactic observation with several distinct biological causes, and the remedy
differs for each. Two facts, both measured, decide how this population must be
handled:

  1. **All 187 rows are `snp_database.normal_allele`.** Not one is
     `risk_allele`, and `normal_allele` has no production consumer -- so none of
     them can produce a clinical finding today. An earlier pass of the
     classifier routed them through ALT-side logic and labeled 183 of them
     FALSE_PATHOGENIC, which overstated the problem by two orders of magnitude.

  2. **The field contract is ambiguous.** `tests/unit/test_cftr_panel.py`
     asserts `normal_allele == canonical REF`, but in practice the field holds
     the NON-RISK allele. For the ~151 variants where the reference base
     legitimately IS the risk allele, the non-risk allele IS the alternate --
     so `normal_allele` holding an ALT is correct and the *contract* is what is
     wrong. Nothing in this population is safe to auto-correct until that
     contract is decided, which is why the safe count is zero by construction.
"""
from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent.parent
TABLE = ROOT / "data" / "ref_alt_swap_classification.tsv"
TOOL = ROOT / "tools" / "audit" / "classify_ref_alt_swaps.py"

DISPOSITIONS = {"TRUE_REF_ALT_SWAP", "REFERENCE_IS_RISK", "SIBLING_ALT_ERROR",
                "STRAND_REPRESENTATION", "COORDINATE_ERROR",
                "IDENTITY_AMBIGUOUS", "RETIRE_VARIANT"}

needs_table = pytest.mark.skipif(
    not TABLE.exists(), reason="classification table not generated")


def _rows():
    with open(TABLE, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


@needs_table
def test_every_row_carries_one_of_the_declared_dispositions():
    rows = _rows()
    assert rows
    for r in rows:
        assert r["disposition"] in DISPOSITIONS, r


@needs_table
def test_no_row_is_marked_safe_while_the_field_contract_is_undecided():
    """The gate that prevents a mechanical swap.

    `normal_allele` is asserted to be the plus-strand REF in one place and
    used as the non-risk allele in another. Until that is settled, a
    "correction" could be the defect.
    """
    unsafe = [r for r in _rows()
              if r["safe_for_automatic_correction"] not in ("NO", "")]
    assert not unsafe, (
        f"{len(unsafe)} rows marked auto-correctable before the normal_allele "
        f"contract is defined")


@needs_table
def test_normal_allele_rows_are_not_attributed_clinical_harm():
    """`normal_allele` has no production consumer, so however wrong it is it
    cannot itself emit a finding. Clinical harm at these rsIDs belongs to the
    paired `risk_allele` row, audited separately -- except where the pair is a
    genuine transposition, which means `risk_allele` holds the REF."""
    for r in _rows():
        if r["field"] != "normal_allele":
            continue
        if r["disposition"] == "TRUE_REF_ALT_SWAP":
            continue          # risk_allele holds the REF; harm is real
        assert r["harm"] == "COSMETIC", (
            f"{r['rsid']} {r['field']} attributed harm {r['harm']} despite "
            f"having no production consumer")


@needs_table
def test_mlh1_is_no_longer_a_live_transposition_because_it_was_withdrawn():
    """rs63750449 WAS the one row where `risk_allele` held the reference base,
    so a homozygous-reference genotype scored two pathogenic copies.

    It is no longer classified TRUE_REF_ALT_SWAP, and the reason matters: the
    swap hypothesis said "set risk_allele to the intended ALT C". Adjudication
    against ClinVar refuted that -- 3:37047640 C is `c.1853A>C` p.Lys618Thr,
    classified **Benign**, so applying the swap fix would have asserted a benign
    missense as a high-significance Lynch finding. The row's identity is broken
    at a deeper level than allele orientation: the stored label describes a
    splice variant and the rsID does not.

    The row is therefore withdrawn from `data/snp_database.json` entirely (see
    `test_quarantined_variants.py`), which is why the classifier can no longer
    read a label or a risk allele for it and reports IDENTITY_AMBIGUOUS. The
    harm this test was written to catch is gone because the assertion is gone,
    not because it was reclassified.
    """
    rows = {r["rsid"]: r for r in _rows()}
    m = rows.get("rs63750449")
    if m is not None:
        assert m["disposition"] != "TRUE_REF_ALT_SWAP", (
            "rs63750449 is classifiable as a live REF/ALT transposition again, "
            "which means the withdrawn curated row is back in the registry")
        assert m["harm"] != "FALSE_PATHOGENIC"

    import json
    from pathlib import Path
    db = json.loads((ROOT / "data" / "snp_database.json").read_text())
    assert "rs63750449" not in db, (
        "the withdrawn MLH1 row is back in the live registry")


@needs_table
def test_reference_is_risk_rows_record_the_contract_question():
    """These must not read as defects. The note has to say why."""
    ref_risk = [r for r in _rows() if r["disposition"] == "REFERENCE_IS_RISK"]
    assert ref_risk, "expected a REFERENCE_IS_RISK population"
    for r in ref_risk[:20]:
        assert "contract" in r["note"].lower(), r["rsid"]
        assert r["harm"] == "COSMETIC", r["rsid"]


@needs_table
def test_per_alt_intent_is_only_claimed_with_per_alt_evidence():
    """HIGH confidence requires a ClinVar record whose own clinical name
    matches the row's variant name. Matching on gene alone produced LOW
    confidence for 184 of 187 rows, which is the honest answer."""
    for r in _rows():
        if r["confidence"] == "HIGH":
            assert r["intent_basis"] == "clinvar_per_alt_clinical_name", r["rsid"]
            assert r["intended_alt"], r["rsid"]
        if not r["intent_basis"]:
            assert r["confidence"] == "LOW", r["rsid"]


@needs_table
def test_chek2_intent_resolves_to_the_allele_its_label_names():
    """Independent reproduction: rs17879961 is labeled I157T, and the ALT
    whose ClinVar record says p.Ile157Thr is G -- not the C or T the two
    stored fields hold."""
    rows = {r["rsid"]: r for r in _rows()}
    c = rows.get("rs17879961")
    if c is None:
        # Repaired 2026-09-26 (strand sweep): the curated row now stores the
        # plus-strand I157T ALT G as risk_allele and the GRCh38 REF A as
        # normal_allele, so it has left the REF/ALT-swapped population. The
        # intent the classifier resolved is now what the row stores.
        import json
        db = json.loads((ROOT / "data" / "snp_database.json").read_text())
        assert db["rs17879961"]["name"] == "I157T"
        assert db["rs17879961"]["risk_allele"] == "G"
        assert db["rs17879961"]["normal_allele"] == "A"
        return
    assert c["variant_name"] == "I157T"
    assert c["intended_alt"] == "G"
    assert c["confidence"] == "HIGH"


@needs_table
def test_the_classifier_is_reproducible():
    """A classification nobody can regenerate is an opinion, not evidence."""
    before = TABLE.read_text()
    r = subprocess.run([sys.executable, str(TOOL)], cwd=str(ROOT),
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-800:]
    assert TABLE.read_text() == before, "regeneration is not byte-identical"
