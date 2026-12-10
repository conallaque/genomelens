# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A homozygous-reference locus on a variant-only WGS VCF has NO row.

THE DEFECT THIS PINS. Most wellness, risk and pharmacogenomic modules opened
with `if rsid not in snps_df.index: return None`, which is correct on an array
(no row, no probe) and wrong on a variant-only whole-genome callset, where the
absence of a row is the ordinary representation of homozygous reference and a
producer-vouched callable-region mask is its evidence. Measured on the public
HG002 benchmark: 814 curated rsIDs read by those modules, 322 had a row, 745
resolved -- so 423 loci the genome had sequenced were reported "not tested".

THE OTHER HALF IS EQUALLY LOAD-BEARING. Without a mask, outside the mask, for
an indel, or for a no-call, the answer must stay "no evidence": silence is
reference only where a producer has said so.
"""
import pandas as pd
import pytest

import core.locus_resolution as lr
from core import assay
from core.callable_regions import CallableRegionMask, use_mask

# real curated loci, GRCh38 plus-strand reference base in brackets
URO = "rs1799945"      # chr6:26090951 [C]  (HFE H63D, pathogenic allele G)
FVL = "rs6025"         # chr1:169549811 [C] (pathogenic allele T)

_CHROMS = [str(c) for c in range(1, 23)]
FULL = CallableRegionMask.from_intervals(
    [(c, 0, 300_000_000) for c in _CHROMS], name="test full", assembly="GRCh38")
NARROW = CallableRegionMask.from_intervals(
    [("1", 1, 100)], name="test narrow", assembly="GRCh38")


def _frame(rows=()):
    df = pd.DataFrame(list(rows), columns=["rsid", "chrom", "pos", "genotype",
                                           "source"]).set_index("rsid")
    df.attrs["build"] = "grch38"
    assay.stamp(df, assay.WGS)
    return df


# ── the shared accessors ────────────────────────────────────────────────
def test_genotype_or_reference_resolves_absent_locus_under_mask():
    with use_mask(FULL):
        assert lr.genotype_or_reference(_frame(), FVL) == "CC"


@pytest.mark.parametrize("mask", [None, NARROW], ids=["no-mask", "outside-mask"])
def test_genotype_or_reference_is_none_without_evidence(mask):
    with use_mask(mask):
        assert lr.genotype_or_reference(_frame(), FVL) is None


def test_genotype_or_reference_leaves_explicit_rows_untouched():
    df = _frame([(FVL, "1", 169549811, "ct", "wgs")])
    with use_mask(FULL):
        assert lr.genotype_or_reference(df, FVL) == "CT"
    df = _frame([(FVL, "1", 169549811, "NN", "wgs")])
    with use_mask(FULL):
        # a recorded no-call is legacy-visible and is NOT overridden by the mask
        assert lr.genotype_or_reference(df, FVL) == "NN"


def test_nocall_row_blank_genotype_is_not_reference():
    df = _frame([(FVL, "1", 169549811, None, "wgs")])
    with use_mask(FULL):
        assert lr.genotype_or_reference(df, FVL) is None


def test_allele_dose_under_mask_is_oriented_against_the_reference():
    with use_mask(FULL):
        alt = lr.allele_dose(_frame(), FVL, "T")
        ref = lr.allele_dose(_frame(), FVL, "C")
    assert (alt.dose, alt.callable, alt.source) == (0, True, lr.CONFIDENT_REGION)
    assert ref.dose == 2 and ref.callable


@pytest.mark.parametrize("mask", [None, NARROW])
def test_allele_dose_without_evidence_stays_unresolved(mask):
    with use_mask(mask):
        d = lr.allele_dose(_frame(), FVL, "T")
    assert d.dose is None and not d.callable
    assert d.reason == lr.REASON_NOT_IN_CALLSET


def test_allele_string_reaches_the_mask():
    with use_mask(FULL):
        assert lr.allele_string(_frame(), FVL) == "CC"
    with use_mask(None):
        assert lr.allele_string(_frame(), FVL) is None


def test_risk_dose_from_df_reaches_the_mask():
    from core import snp_registry
    with use_mask(FULL):
        d = snp_registry.risk_dose_from_df(_frame(), URO, risk_allele="G",
                                           ref_allele="C")
    assert d == 0
    with use_mask(None):
        assert snp_registry.risk_dose_from_df(
            _frame(), URO, risk_allele="G", ref_allele="C") is None


# ── the module-private readers that used to guard on the index ────────────
@pytest.mark.parametrize("modpath", [
    "wellness.urologic", "wellness.detox", "wellness.gut_health",
    "wellness.addiction_genetics", "wellness.environmental_optimization",
    "wellness.bloodwork", "risk.polygenic_traits",
])
def test_module_gt_reads_a_masked_reference_locus(modpath):
    import importlib
    mod = importlib.import_module(modpath)
    with use_mask(FULL):
        assert mod._gt(_frame(), URO) == "CC"
    with use_mask(None):
        assert mod._gt(_frame(), URO) is None


@pytest.mark.parametrize("modpath", [
    "wellness.supplements", "wellness.blood_type", "risk.traits",
    "wellness.neurochemistry", "wellness.immunogenetics",
])
def test_resolver_calling_module_gt_is_reachable_under_mask(modpath):
    import importlib
    mod = importlib.import_module(modpath)
    with use_mask(FULL):
        assert mod._gt(_frame(), URO) == "CC"
    with use_mask(None):
        assert mod._gt(_frame(), URO) is None


# ── carrier panel ─────────────────────────────────────────────────────────
def test_carrier_masked_reference_is_a_negative_not_untested():
    from risk.carrier import _dose_and_reason
    with use_mask(FULL):
        assert _dose_and_reason(_frame(), FVL, "T") == (0, "called")
    with use_mask(None):
        assert _dose_and_reason(_frame(), FVL, "T") == (None, "not_in_callset")
    with use_mask(NARROW):
        assert _dose_and_reason(_frame(), FVL, "T") == (None, "not_in_callset")


def test_carrier_indel_needs_a_mask_that_vouches_for_indels():
    from risk.carrier import _dose_and_reason
    chroms = [(str(c), 0, 300_000_000) for c in range(1, 23)]
    vouching = CallableRegionMask.from_intervals(
        chroms, name="t", assembly="GRCh38", vouches_for_indels=True)
    with use_mask(FULL):        # SNV-only mask: never excludes an indel
        assert _dose_and_reason(_frame(), "rs113993960", "INDEL")[0] is None
    with use_mask(vouching):
        assert _dose_and_reason(_frame(), "rs113993960", "INDEL") == (0, "called")
    with use_mask(None):
        assert _dose_and_reason(_frame(), "rs113993960", "INDEL")[0] is None


# ── end to end: a whole panel stops being "not tested" ────────────────────
def test_urologic_panel_covers_masked_loci():
    from wellness.urologic import analyze_urologic
    with use_mask(None):
        before = analyze_urologic(_frame())["n_findings"]
    with use_mask(FULL):
        after = analyze_urologic(_frame())["n_findings"]
    assert before == 0
    assert after > 0, "a fully-masked reference genome must yield findings"


def test_array_frames_are_unchanged():
    """Legacy behavior on a chip: no row stays no result, with or without a mask."""
    df = _frame()
    df.attrs["genomelens_assay"] = assay.ARRAY
    with use_mask(None):
        assert lr.genotype_or_reference(df, FVL) is None
        assert lr.allele_dose(df, FVL, "T").dose is None


# ── the build must survive VCF enrichment ─────────────────────────────────
def test_a_frame_without_a_build_refuses_every_mask_lookup():
    """The mechanism of the production failure, stated as a test.

    `.attrs` does not survive the concat inside VCF enrichment. A frame with
    no build makes `resolve_locus` refuse the mask for every locus
    (MASK_BUILD_UNSUPPORTED), which is correct behavior for the resolver and
    is exactly why the pipeline must restore the build it already detected.
    """
    df = _frame()
    df.attrs.pop("build")
    with use_mask(FULL):
        obs = lr.resolve_locus(df, FVL)
    assert obs.state == lr.MASK_BUILD_UNSUPPORTED
    assert lr.genotype_or_reference(df, FVL) is None


def test_pipeline_restamps_the_build_after_enrichment():
    """PIN, not a behavioral test: running the pipeline needs the PGS panels
    (minutes). The behavioral evidence is the HG002 before/after run in
    docs/WGS_COVERAGE.md. This keeps the restamp from being deleted as
    'redundant' next to the assay restamp it sits beside."""
    import inspect

    import pipeline
    # The run's code: run_pipeline is a loop over its stage functions, in run order.
    src = "".join(inspect.getsource(stage) for stage in pipeline._STAGES)
    enrich = src.index("enrich_and_profile_vcf")
    tail = src[enrich:enrich + 2500]
    # the assay is restamped by the same decision as at intake (sequence unless the header or the declaration says array), not unconditionally whole-genome
    assert '_assay2.stamp_from_path(snps_df, args.dna_file, declared=getattr(args, "assay_scope", None))' in tail
    assert 'snps_df.attrs["build"] = detected_build' in tail


# ── a risk allele that IS the reference base is counted by orientation ───
def test_a_reference_equal_risk_allele_is_two_copies_on_a_reference_genome():
    """IRF6 rs642961: A is both the cleft-associated allele and the GRCh38
    reference base. An ALT-count reading would call a hom-reference genome zero
    copies; the orientation-aware path calls it two."""
    from risk.carrier import (ADJUDICATED_REFERENCE_RISK_ALLELES,
                              _dose_and_reason)
    r = "rs642961"
    assert r in ADJUDICATED_REFERENCE_RISK_ALLELES
    def fr(gt, src="wgs", dose=None):
        df = pd.DataFrame([(r, gt, src, dose)],
                          columns=["rsid", "genotype", "source", "alt_dosage"]
                          ).set_index("rsid")
        df.attrs["build"] = "grch38"
        assay.stamp(df, assay.WGS)
        return df
    assert _dose_and_reason(fr("AA"), r, "A") == (2, "called")
    assert _dose_and_reason(fr("AG"), r, "A") == (1, "called")
    assert _dose_and_reason(fr("GG"), r, "A") == (0, "called")
    assert _dose_and_reason(fr(None, "wgs_refblock", 0), r, "A") == (2, "called")


def test_retired_rows_are_excluded_with_a_reason_not_counted_untested():
    import pandas as pd
    from risk.carrier import analyze_carriers
    df = pd.DataFrame(columns=["genotype"]); df.index.name = "rsid"
    res = analyze_carriers(df)
    ex = {e["rsid"]: e for e in res["excluded"]}
    assert {"rs63750449", "rs763035", "rs121909001"} <= set(ex)
    assert ex["rs63750449"]["carrier_state"] == "excluded"
    assert "Benign" in ex["rs63750449"]["reason"]
    assert not {e["rsid"] for e in res["untested"]} & set(ex)


def test_the_six_former_unresolved_rows_each_have_an_outcome():
    from risk.carrier import CARRIER_VARIANTS
    by = {e["rsid"]: e for e in CARRIER_VARIANTS}
    assert by["rs1800546"]["pathogenic_allele"] == "G"     # ALDOB A150P
    assert by["rs80338685"]["pathogenic_allele"] == "C"    # BTD Q456H, re-keyed
    assert "rs80338686" not in by                          # stays quarantined
    assert by["rs642961"]["pathogenic_allele"] == "A"      # IRF6, reference-equal
    for rs in ("rs63750449", "rs763035"):
        assert by[rs]["panel_status"] == "retired_identity"
    assert by["rs121909001"]["panel_status"] == "redundant_representation"
