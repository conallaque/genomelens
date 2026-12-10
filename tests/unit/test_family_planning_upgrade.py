# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Unit tests for the V35 analyze_family_planning() upgrade."""

from __future__ import annotations

from risk import family_planning as fp


def _carrier(gene, variant, disease, inheritance, status="carrier"):
    return {"gene": gene, "variant": variant, "disease": disease,
            "inheritance": inheritance, "dosage": 1 if status == "carrier" else 2}


HFE = _carrier("HFE", "C282Y", "Hereditary Hemochromatosis (HH, type 1)",
               "autosomal recessive (incomplete penetrance)")
F5 = _carrier("F5", "Factor V Leiden (R506Q)",
              "Venous Thromboembolism (VTE) Susceptibility",
              "autosomal dominant (incomplete penetrance)")
FLG = _carrier("FLG", "R501X",
               "Atopic Dermatitis / Ichthyosis Vulgaris (filaggrin deficiency)",
               "semi-dominant")


def test_recessive_hardy_weinberg_math() -> None:
    r = fp.analyze_family_planning({"carriers": [HFE], "affected": []})
    it = next(x for x in r["recessive_items"] if x["gene"] == "HFE")
    # European HFE carrier freq 0.11 × 0.25 = 0.0275
    assert abs(it["child_two_copy_risk"] - 0.0275) < 1e-6
    # clinical = two-copy × penetrance (0.25, 0.60)
    lo, hi = it["child_clinical_risk"]
    assert abs(lo - 0.0275 * 0.25) < 1e-6
    assert abs(hi - 0.0275 * 0.60) < 1e-6


def test_dominant_transmission_and_penetrance_kept_separate() -> None:
    r = fp.analyze_family_planning({"carriers": [F5], "affected": []})
    it = next(x for x in r["dominant_items"] if x["gene"] == "F5")
    assert it["transmission"] == 0.50
    # penetrance is a separate descriptor, never merged into transmission
    assert "penetrance" in it["penetrance_text"].lower()


def test_mtdna_sex_gated_male_does_not_transmit() -> None:
    r = fp.analyze_family_planning({"carriers": [], "affected": []},
                                   inferred_sex="M")
    assert "not" in r["mtdna"]["transmission_note"].lower()
    assert r["mtdna"]["sex"] == "M"


def test_mtdna_sex_gated_female_transmits_all() -> None:
    r = fp.analyze_family_planning({"carriers": [], "affected": []},
                                   inferred_sex="F")
    assert "all" in r["mtdna"]["transmission_note"].lower()
    assert r["mtdna"]["sex"] == "F"


def test_semidominant_is_recessive_branch() -> None:
    r = fp.analyze_family_planning({"carriers": [FLG], "affected": []})
    it = next(x for x in r["recessive_items"] if x["gene"] == "FLG")
    assert it["semidominant"] is True
    assert it["child_two_copy_risk"] is not None


def test_hereditary_cancer_flags_mutyh_as_partner_relevant() -> None:
    r = fp.analyze_family_planning({"carriers": [], "affected": []})
    mutyh = next(c for c in r["hereditary_cancer"] if "MUTYH" in c["genes"])
    assert mutyh["partner_relevance"] == "HIGH"
    brca = next(c for c in r["hereditary_cancer"] if "BRCA1" in c["genes"])
    assert brca["partner_relevance"] == "low"


def test_affected_parent_uses_half_transmission() -> None:
    aff = _carrier("HFE", "C282Y", "Hereditary Hemochromatosis (HH, type 1)",
                   "autosomal recessive (incomplete penetrance)", status="affected")
    r = fp.analyze_family_planning({"carriers": [], "affected": [aff]})
    it = next(x for x in r["recessive_items"] if x["gene"] == "HFE")
    # affected parent: child two-copy = partner_freq × 0.5 = 0.11 × 0.5
    assert abs(it["child_two_copy_risk"] - 0.055) < 1e-6


# ── the assay named in a gap must be the assay that produced it ──────────
def test_a_sequencing_run_is_not_told_its_gaps_are_chip_gaps():
    """Carrier wording drives a decision about confirmatory testing.

    The reproductive summary was hard-coded to chip vocabulary: a 30x
    whole-genome user read "No reproductive-relevant carrier findings
    detected on this chip" and "This is chip-based and far from a complete
    carrier screen", naming an assay they did not run. In this section the
    reader's next step is whether to order a clinical panel, so describing
    sequencing as a chip misstates what was already ruled out.

    `risk/carrier.py` stamps the assay onto its result because this module
    only ever receives that dict, never the frame.
    """
    import risk.family_planning as F

    wgs = F.analyze_family_planning(carrier_result={"assay": "wgs",
                                                    "carriers": [],
                                                    "affected": [],
                                                    "untested": []})
    text = wgs["summary"]
    assert "chip" not in text.lower(), text
    assert "sequencing" in text.lower(), text

    chip = F.analyze_family_planning(carrier_result={"assay": "chip",
                                                     "carriers": [],
                                                     "affected": [],
                                                     "untested": []})
    assert "chip" in chip["summary"].lower(), chip["summary"]

    # Unstamped input must not guess an assay in either direction.
    unknown = F.analyze_family_planning(carrier_result={"carriers": [],
                                                        "affected": [],
                                                        "untested": []})
    low = unknown["summary"].lower()
    assert "chip" not in low and "sequencing" not in low, unknown["summary"]


def test_the_rendered_caveat_and_summary_name_the_same_assay():
    """The HTML caveat was hard-coded "Chip-based" and could contradict the
    summary directly above it once the summary learned the assay.

    Also pins the mtDNA screening note. It used to read "consumer chips test
    very few ... that needs dedicated mtDNA sequencing", which misdescribes a
    30x run twice: a whole genome covers chrM at high depth, and the reason a
    clear result does not rule out mtDNA disease is the size of the panel
    GenomeLens screens, which is true on either assay.
    """
    import report.renderers as R
    import risk.family_planning as F

    base = {"carriers": [], "affected": [], "untested": []}
    wgs = R.build_family_planning_html(
        F.analyze_family_planning(carrier_result={**base, "assay": "wgs"}))
    assert "This sequencing is far from a complete carrier screen" in wgs
    assert "Chip-based and far from" not in wgs
    assert "GenomeLens screens only a small subset" in wgs
    # Scope note: the STATIC condition rows still say "consumer chips do
    # not reliably detect ..." for specific variants. Those are left
    # deliberately -- the claim is true of chips and its conclusion
    # (clinical-grade panel sequencing is required) holds for a research
    # 30x run too, so rewriting them risks false reassurance. Only the
    # generated summary, caveat and screening note are assay-aware.
    assert "detected in this sequencing" in wgs

    chip = R.build_family_planning_html(
        F.analyze_family_planning(carrier_result={**base, "assay": "chip"}))
    assert "This chip is far from a complete carrier screen" in chip
    assert "A consumer chip also assays very few" in chip
