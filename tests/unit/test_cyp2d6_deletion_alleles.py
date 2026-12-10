# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2D6 *3 and *6: two no-function frameshift deletions a genome can type.

DEFECT D1 (found 2026-10-03). The CYP2D6 defining-variant list had no *3 and
no *6, so the public HG001 genome -- GeT-RM *3/(*68)+*4, a Poor Metabolizer
with activity score 0 -- was called Intermediate with score 1.0 although its
*3 deletion (chr22:42128241 CT>C, 0/1, PASS) was sitting in the VCF. The
phenotype is the one that gates codeine, tramadol and several antidepressants,
and the error is in the unsafe direction for a pro-drug.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. The HG001 end-to-end result
(PM, activity score 0.0) was reproduced from the public GIAB HiFi DeepVariant
VCF and is recorded in docs/WGS_COVERAGE.md.
"""
from __future__ import annotations

import pandas as pd

import pgx.core as pc
from core import assay
from core.callable_regions import CallableRegionMask, use_mask

STAR3, STAR6 = "rs35742686", "rs5030655"
SNV_SITES = {"rs3892097": "CC", "rs1065852": "GG", "rs28371725": "CC",
             "rs16947": "GG", "rs1135840": "CC"}


def _frame(rows: dict, *, wgs: bool, indels: dict | None = None):
    data = {k: {"genotype": v, "source": "wgs" if wgs else "chip"}
            for k, v in rows.items()}
    for rsid, dose in (indels or {}).items():
        # the shape the coordinate back-fill writes for a matched registry indel
        data[rsid] = {"genotype": None, "source": "wgs", "alt_dosage": dose}
    df = pd.DataFrame.from_dict(data, orient="index")
    df.index.name = "rsid"
    df.attrs["build"] = "grch38"
    if wgs:
        assay.stamp(df, assay.WGS)
    return df


def _call(df):
    return pc._analyze_gene("CYP2D6", pc.GENES["CYP2D6"], df)


def test_both_deletions_are_defining_no_function_variants():
    byid = {v["rsid"]: v for v in pc.GENES["CYP2D6"]["variants"]}
    for rs, star in ((STAR3, "*3"), (STAR6, "*6")):
        assert byid[rs]["star_allele"] == star
        assert byid[rs]["function_impact"] == -1.0
        assert byid[rs].get("indel") is True


def test_the_hg001_shape_is_a_poor_metabolizer_with_activity_zero():
    """*3 het + *4 het (+ the *10 tag that *4 subsumes) = AS 0, PM."""
    snv = {**SNV_SITES, "rs3892097": "CT", "rs1065852": "GA", "rs28371725": "CC"}
    r = _call(_frame(snv, wgs=True, indels={STAR3: 1.0, STAR6: 0.0}))
    assert r["activity_score"] == 0.0
    assert r["phenotype_code"] == "PM"


def test_the_same_genome_without_the_deletions_was_the_old_wrong_answer():
    snv = {**SNV_SITES, "rs3892097": "CT", "rs1065852": "GA", "rs28371725": "CC"}
    r = _call(_frame(snv, wgs=True))                    # no indel rows at all
    assert r["activity_score"] == 1.0 and r["phenotype_code"] == "IM"


def test_star6_alone_is_intermediate_and_star3_star6_is_poor():
    r = _call(_frame(SNV_SITES, wgs=True, indels={STAR3: 0.0, STAR6: 1.0}))
    assert (r["activity_score"], r["phenotype_code"]) == (1.0, "IM")
    r = _call(_frame(SNV_SITES, wgs=True, indels={STAR3: 1.0, STAR6: 1.0}))
    assert (r["activity_score"], r["phenotype_code"]) == (0.0, "PM")


# ── a genome's Normal call is never withheld; unread sites are NOTED ────
def test_wgs_normal_is_kept_and_notes_the_unread_deletion_sites():
    r = _call(_frame(SNV_SITES, wgs=True))
    assert r["phenotype_code"] == "NM"
    assert r["call_status"] == pc.CALL_COMPLETE
    assert set(r["unread_deletion_sites"]) == {STAR3, STAR6}
    assert STAR3 in r["deletion_site_note"] and STAR6 in r["deletion_site_note"]


def test_wgs_normal_has_no_note_when_both_deletion_sites_are_resolved():
    r = _call(_frame(SNV_SITES, wgs=True, indels={STAR3: 0.0, STAR6: 0.0}))
    assert r["phenotype_code"] == "NM"
    assert r["unread_deletion_sites"] == []
    assert r["deletion_site_note"] == ""


def test_array_results_are_unchanged():
    """A genotyping array has no probe for these deletions; the requirement
    is a whole-genome one, so a chip normal call is exactly what it was."""
    r = _call(_frame(SNV_SITES, wgs=False))
    assert r["phenotype_code"] == "NM"
    assert r["call_status"] == pc.CALL_COMPLETE
    assert r["unread_deletion_sites"] == [] and r["deletion_site_note"] == ""


# ── the indel dose path ──────────────────────────────────────────────────
def test_a_reference_block_does_not_exclude_a_deletion():
    df = _frame({"rs3892097": "CC"}, wgs=True)
    df.loc[STAR3] = {"genotype": None, "source": "wgs_refblock", "alt_dosage": 0}
    assert pc._indel_dosage(df, STAR3) is None


def test_an_unreconciled_overlap_is_not_a_negative():
    df = _frame({"rs3892097": "CC"}, wgs=True)
    df.loc[STAR3] = {"genotype": None, "source": "wgs_unreconciled"}
    assert pc._indel_dosage(df, STAR3) is None


def test_absent_row_resolves_only_under_an_indel_vouching_mask():
    chroms = [(str(c), 0, 300_000_000) for c in range(1, 23)]
    snv_only = CallableRegionMask.from_intervals(chroms, name="t", assembly="GRCh38")
    vouching = CallableRegionMask.from_intervals(
        chroms, name="t", assembly="GRCh38", vouches_for_indels=True)
    df = _frame({}, wgs=True)
    with use_mask(None):
        assert pc._indel_dosage(df, STAR3) is None
    with use_mask(snv_only):
        assert pc._indel_dosage(df, STAR3) is None
    with use_mask(vouching):
        assert pc._indel_dosage(df, STAR3) == 0


def test_deletion_coordinates_are_the_fasta_verified_grch38_sites():
    from core.rsid_coordinates import lookup
    a, b = lookup(STAR3), lookup(STAR6)
    assert (a.chrom, int(a.pos), a.ref, a.alt) == ("22", 42128242, "T", "")
    assert (b.chrom, int(b.pos), b.ref, b.alt) == ("22", 42129084, "A", "")
