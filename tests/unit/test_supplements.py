# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Unit tests for `supplements.py`.

The critical correctness invariants here:

  1. `_risk_dose` returns the right count regardless of which strand a chip
     reports on. The previous `count("T") + count("A")` antipattern would
     double-count and falsely flag a hypothetical "AT" genotype as homozygous.
  2. Chip gaps are surfaced explicitly — a missing rsID produces a `_chip_gap`
     placeholder, not a silent skip.
  3. Bloodwork-driven refinements bump matching supplements up a tier when
     measured labs confirm the genetic prediction.
"""

from __future__ import annotations

import pandas as pd
import pytest

from wellness import supplements as sup

# ── _risk_dose strand-awareness ──────────────────────────────────────────────

@pytest.mark.parametrize("genotype,expected", [
    # MTHFR C677T:  + strand uses C/T, − strand uses G/A
    ("TT", 2),    # homozygous risk on + strand
    ("AA", 2),    # homozygous risk on − strand
    ("CT", 1),    # heterozygous on + strand
    ("GA", 1),    # heterozygous on − strand
    ("CC", 0),    # homozygous ancestral on + strand
    ("GG", 0),    # homozygous ancestral on − strand
])
def test_risk_dose_strand_invariant(genotype: str, expected: int) -> None:
    """Dose is correct regardless of which strand the chip reports."""
    df = pd.DataFrame({"genotype": [genotype]}, index=["rs1801133"])
    assert sup._risk_dose(df, "rs1801133", risk_allele="T", ref_allele="C") == expected


def test_risk_dose_missing_rsid_returns_none() -> None:
    df = pd.DataFrame({"genotype": ["TT"]}, index=["rs999999"])
    assert sup._risk_dose(df, "rs1801133", risk_allele="T", ref_allele="C") is None


def test_risk_dose_no_call_returns_none() -> None:
    df = pd.DataFrame({"genotype": ["--"]}, index=["rs1801133"])
    assert sup._risk_dose(df, "rs1801133", risk_allele="T", ref_allele="C") is None


def test_risk_dose_ambiguous_falls_back_to_plus_strand() -> None:
    """If the genotype contains alleles from neither strand cleanly (rare noise),
    fall back to the + strand interpretation rather than crash."""
    df = pd.DataFrame({"genotype": ["TG"]}, index=["rs1801133"])
    # G is the − strand complement of C; T is + strand risk.
    # Ambiguous → counts T on + strand → 1
    assert sup._risk_dose(df, "rs1801133", risk_allele="T", ref_allele="C") == 1


# ── Strand-aware rules produce equivalent output across strands ──────────────

def test_mthfr_rule_strand_equivalence() -> None:
    """A user genotyped GG vs CC (same biological state, different strand) must
    produce the SAME supplement output. MTHFR is a minus-strand gene, so the
    GRCh38 PLUS-strand ancestral homozygote is GG and the coding-strand
    spelling is CC."""
    df_plus = pd.DataFrame({"genotype": ["GG"]}, index=["rs1801133"])
    df_minus = pd.DataFrame({"genotype": ["CC"]}, index=["rs1801133"])
    assert sup._rule_mthfr(df_plus) == sup._rule_mthfr(df_minus)
    # Both should produce nothing (ancestral homozygous)
    assert sup._rule_mthfr(df_plus) == []


@pytest.mark.parametrize("gt", ["AA", "GA", "TT", "CT", "GG"])
def test_mthfr_genotype_generates_no_supplement(gt) -> None:
    """Round 9, P7: ACMG advises against MTHFR testing and folic acid is the
    form with the neural-tube evidence, so no genotype produces a methylfolate
    recommendation (either strand)."""
    df = pd.DataFrame({"genotype": [gt]}, index=["rs1801133"])
    assert sup._rule_mthfr(df) == []
    df2 = pd.DataFrame({"genotype": [gt]}, index=["rs1801131"])
    assert sup._rule_mthfr_a1298c(df2) == []


def test_no_mthfr_text_steers_away_from_folic_acid() -> None:
    """Ratchet: nowhere may MTHFR advice say "not folic acid"."""
    import json
    import pathlib
    root = pathlib.Path(__file__).resolve().parents[2]
    bad = ("instead of folic acid", "not folic acid", "replace any folic-acid",
           "rather than plain folic acid", "methylfolate form is preferable",
           "methylfolate preferred")
    texts = [root.joinpath(f).read_text().lower() for f in (
        "wellness/core.py", "wellness/supplements.py", "wellness/bloodwork.py")]
    db = json.loads(root.joinpath("data/snp_database.json").read_text())
    texts += [json.dumps(db[r]).lower() for r in ("rs1801133", "rs1801131")]
    for t in texts:
        for b in bad:
            assert b not in t.replace("\n", " "), b


# ── Chip-gap surfacing ───────────────────────────────────────────────────────

def test_chip_gaps_surface_missing_rsids() -> None:
    """A near-empty input should produce a gap entry for every key rule SNP."""
    df = pd.DataFrame({"genotype": ["TT"]}, index=["rs1801133"])
    result = sup.build_supplement_stack(snps_df=df)
    assert result["n_chip_gaps"] >= 14   # we have 16 tracked; this input has 1
    # Each gap must still name its rsID and say the locus was not evaluated,
    # in whatever vocabulary the assay warrants.
    for g in result["chip_gaps"]:
        assert g["snps"][0].startswith("rs")
        assert "not " in g["snps"][0].lower()
    assert {g["gap_kind"] for g in result["chip_gaps"]} == {"assay_coverage"}


def test_chip_gap_card_renders_with_grey_style() -> None:
    """Gaps surface in the HTML rather than being silently dropped."""
    from core import assay
    df = pd.DataFrame({"genotype": ["TT"]}, index=["rs1801133"])
    result = sup.build_supplement_stack(snps_df=assay.stamp(df, assay.ARRAY))
    html = sup.render_supplements_html(result)
    # An ARRAY genuinely has chip gaps, and that wording must survive the
    # whole-genome fix -- "not tested on this chip" is TRUE for a chip.
    assert "Chip gaps" in html
    assert "sp-chip_gap" in html
    assert "[Not tested]" in html


def test_wgs_gap_card_does_not_claim_a_chip() -> None:
    """The same near-empty input, stamped as whole-genome, must not blame a
    chip for loci that were sequenced or simply absent from the callset."""
    from core import assay
    df = pd.DataFrame({"genotype": ["TT"]}, index=["rs1801133"])
    result = sup.build_supplement_stack(snps_df=assay.stamp(df, assay.WGS))
    html = sup.render_supplements_html(result)
    assert result["n_chip_gaps"] >= 14          # non-vacuous
    assert "sp-chip_gap" in html                # still surfaced, not dropped
    assert "[Not evaluated]" in html
    for phrase in ("chip gap", "chip gaps", "not tested on this chip"):
        assert phrase not in html.lower()


def test_no_chip_gaps_when_all_rules_typed(synthetic_snps_df) -> None:
    """The synthetic chip fixture covers every key rule SNP."""
    result = sup.build_supplement_stack(snps_df=synthetic_snps_df)
    assert result["n_chip_gaps"] == 0
    assert result["chip_gaps"] == []


# ── HFE / iron interaction ──────────────────────────────────────────────────

def test_hfe_h63d_carrier_gets_no_iron_product_and_no_avoid_card() -> None:
    """Replaces the carrier-only heuristic (which told every HFE carrier, H63D
    included, to avoid iron). One H63D copy is not regarded as disease-causing,
    so it produces no avoid card; and TMPRSS6 must still not produce an iron
    PRODUCT in any positive tier. The C282Y-homozygous avoid lives in the
    whole-gene layer (tests/unit/test_supplement_safety.py)."""
    df = pd.DataFrame(
        {"genotype": ["AA"]},
        index=["rs855791"],  # TMPRSS6 low-iron allele
    )
    carrier = {
        "affected": [],
        "carriers": [{
            "gene": "HFE", "rsid": "rs1799945", "variant": "H63D",
            "pathogenic_allele": "G", "dosage": 1,
        }],
    }
    result = sup.build_supplement_stack(snps_df=df, carrier_result=carrier)
    positive = [r for t in sup.POSITIVE_TIERS for r in result["tiers"][t]]
    assert not [r for r in positive if "iron" in r["name"].lower()]
    assert not [r for r in result["avoid"] if "iron" in r["name"].lower()]
    assert result["safety"]["HFE"]["state"] == "refused"      # no C282Y reading at all: refused, never clear
    assert [r["rule_id"] for r in result["informational"]] == ["tmprss6"]


# ── Bloodwork-driven escalation ─────────────────────────────────────────────

def test_high_crp_does_not_promote_any_product(synthetic_snps_df) -> None:
    """Replaces the CRP escalation that moved curcumin to Essential: no trial
    supports curcumin chosen by IL6 genotype or by a measured CRP, so the
    measurement is reported as a note and promotes nothing. Since 2026-10-10 the
    IL6 genotype shows its labeled curcumin product again (project decision); a
    high CRP must leave every tier exactly as it was without the measurement."""
    bw = {
        "status": "ok",
        "rows": [{
            "trait": "C-Reactive Protein", "predicted": 1.8, "actual": 4.6,
            "unit": "mg/L", "delta_sd": 1.87, "actual_tier": "Above average",
            "verdict": "Diverged", "interpretation": "test",
        }],
    }
    base = sup.build_supplement_stack(snps_df=synthetic_snps_df)
    result = sup.build_supplement_stack(
        snps_df=synthetic_snps_df, bloodwork_result=bw,
    )
    tiers = lambda res: {r["name"]: t for t in sup.POSITIVE_TIERS for r in res["tiers"][t]}
    assert tiers(result) == tiers(base) and result["n_essential"] == base["n_essential"]
    cur = [r for t in sup.POSITIVE_TIERS for r in result["tiers"][t] if r.get("rule_id") == "il6"]
    assert cur, "expected the IL6 curcumin product (non-vacuity)"
    assert cur[0]["tier"] == sup.TIER_RECOMMENDED and cur[0]["basis"] == sup.BASIS_GENOTYPE
    assert any("CRP" in n for n in result["bloodwork_notes"])


# ── Aggregator behavior ─────────────────────────────────────────────────────

def test_status_no_data_when_no_input() -> None:
    result = sup.build_supplement_stack(snps_df=None)
    assert result["status"] == "no_data"
    assert result["n_supplements"] == 0


def test_monthly_cost_is_non_negative(synthetic_snps_df) -> None:
    result = sup.build_supplement_stack(snps_df=synthetic_snps_df)
    assert result["total_estimated_cost_usd_monthly"] >= 0
