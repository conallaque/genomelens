# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""rs8176719 distinguishes the common O1 deletion, not every O allele.

A prior version of this reasoning concluded that a dosage of 2 meant "no O
allele" and therefore A/A, A/B or B/B. That is wrong. O2 is defined by
c.802G>A (p.G268R, rs41302905) on an otherwise A-like exon 7 backbone and
RETAINS the G at c.261; O3 likewise retains it. Neither is typed by this
panel, so both present at this locus exactly as an A or B allele does.

The failure that matters: an A/O2 individual called `A/A` at high confidence.
The phenotype prediction is right, the genotype claim is not, and nothing in
the output looks unusual -- which is why the confidence cap and the explicit
limitation exist rather than a comment.
"""

import pandas as pd
import pytest

from wellness.blood_type import (_ABO_DIPLOID, _NON_O1_O_ALLELES_EXCLUDED,
                                 _UNTYPED_O_DISCRIMINATORS, analyze_abo)


def _frame(rows):
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype",
                                     "source", "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "wgs"
    return df


def _abo(o_dose, a_b=("GG", "CC")):
    rows = [("rs8176719", "9", 133257521, None, "wgs", o_dose)]
    if a_b:
        rows += [("rs8176746", "9", 133256264, a_b[0], "wgs", 0),
                 ("rs8176747", "9", 133256205, a_b[1], "wgs", 0)]
    return analyze_abo(_frame(rows))


# ── the polarity invariant, stated as what it actually counts ─────────────

@pytest.mark.parametrize("dose,o1_copies", [(0, 2), (1, 1), (2, 0)])
def test_dosage_counts_copies_of_the_c261_g_present_state(dose, o1_copies):
    """ploidy - dosage = copies of the COMMON O1 deletion. Nothing more."""
    assert _ABO_DIPLOID - dose == o1_copies
    assert _abo(dose)["common_o1_deletion_copies"] == o1_copies


def test_the_canonical_key_says_what_is_measured():
    """`o_allele_dose` reads as a count of O alleles, which this locus
    cannot establish. Both keys carry the same number; only one is honest
    about what the number is."""
    r = _abo(1)
    assert r["common_o1_deletion_copies"] == r["o_allele_dose"] == 1


# ── the scope limit ───────────────────────────────────────────────────────

def test_non_o1_o_alleles_are_not_excluded():
    assert _NON_O1_O_ALLELES_EXCLUDED is False
    assert "rs41302905" in _UNTYPED_O_DISCRIMINATORS


def test_the_untyped_discriminator_is_named_with_its_consequence():
    note = _UNTYPED_O_DISCRIMINATORS["rs41302905"]
    assert "c.802G>A" in note
    assert "c.261" in note


def test_zero_o1_copies_does_not_claim_an_unqualified_homozygous_genotype():
    """THE DEFECT. This previously returned genotype 'A/A' at HIGH
    confidence, which misreports an A/O2 individual."""
    r = _abo(2, a_b=("GG", "CC"))
    assert r["phenotype"] == "A"
    assert r["genotype"] != "A/A"
    assert "non-O1 O" in r["genotype"]
    assert r["confidence"] != "high"
    assert "not typed by this panel" in r["confidence_limited_by"]


def test_the_same_holds_for_a_b_backbone():
    r = _abo(2, a_b=("TT", "GG"))
    assert r["phenotype"] == "B"
    assert "non-O1 O" in r["genotype"]
    assert r["confidence"] != "high"


def test_an_ab_call_is_still_high_confidence():
    """Anti-vacuity, and biologically correct: A and B backbones both
    present means two functional alleles, and an O2 allele cannot be hiding
    behind both. The cap must not be applied indiscriminately."""
    r = _abo(2, a_b=("GT", "CG"))
    assert r["phenotype"] == "AB"
    assert r["confidence"] == "high"


def test_two_o1_copies_is_group_o_at_high_confidence():
    """Unaffected by the O2 caveat: two c.261 deletions is O regardless of
    what else exists, because the deletion truncates the enzyme."""
    r = _abo(0)
    assert r["phenotype"] == "O"
    assert r["confidence"] == "high"


def test_one_o1_copy_flags_a_hidden_o():
    r = _abo(1)
    assert r["carries_hidden_O"] is True


def test_an_unresolved_locus_says_why():
    r = analyze_abo(_frame([("rs8176746", "9", 133256264, "GG", "wgs", 0)]))
    assert r["common_o1_deletion_copies"] is None
    assert r["confidence_limited_by"]


def test_the_result_carries_the_untyped_discriminators():
    """A consumer must be able to read the limitation off the payload, not
    infer it from prose."""
    assert "rs41302905" in _abo(2)["untyped_o_discriminators"]


# ── ABO*O.02 typed when the file resolves rs41302905 (project-approved 2026-10-14) ──

def _abo_o2(o_dose, o2_gt, a_b=("GG", "CC")):
    rows = [("rs8176719", "9", 133257521, None, "wgs", o_dose), ("rs41302905", "9", 133255929, o2_gt, "wgs", None)]
    if a_b:
        rows += [("rs8176746", "9", 133256264, a_b[0], "wgs", 0),
                 ("rs8176747", "9", 133256205, a_b[1], "wgs", 0)]
    return analyze_abo(_frame(rows))


def test_an_unread_o2_locus_keeps_the_caveat():
    r = _abo(2)
    assert r["o2_copies"] is None and "rs41302905" in r["untyped_o_discriminators"]


def test_o2_typed_absent_narrows_the_caveat_to_o3():
    r = _abo_o2(2, "CC")
    assert r["o2_copies"] == 0 and "rs41302905" not in r["untyped_o_discriminators"]
    assert r["phenotype"] == "A" and "O3" in r["confidence_limited_by"] and "O2 is typed here" in r["confidence_limited_by"]
    assert r["non_o1_o_alleles_excluded"] is False


def test_a_with_one_o2_is_group_a_with_a_hidden_o():
    r = _abo_o2(2, "CT")
    assert (r["phenotype"], r["genotype"], r["carries_hidden_O"]) == ("A", "A/O2", True)


def test_b_backbone_heterozygous_with_one_o2_is_group_b():
    """O2 reads as an A backbone, so a heterozygous backbone plus one O2 is B/O2."""
    r = _abo_o2(2, "CT", a_b=("GT", "CG"))
    assert (r["phenotype"], r["genotype"]) == ("B", "B/O2")


def test_o1_with_o2_is_group_o():
    r = _abo_o2(1, "CT")
    assert (r["phenotype"], r["genotype"], r["confidence"]) == ("O", "O1/O2", "high")


def test_two_o2_copies_is_group_o():
    r = _abo_o2(2, "TT")
    assert (r["phenotype"], r["genotype"]) == ("O", "O2/O2")


def test_too_many_o_alleles_is_inconclusive():
    r = _abo_o2(0, "CT")
    assert r["phenotype"] == "inconclusive"
