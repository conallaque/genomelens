# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""APOE E4/E4 and E2/E2 on a genotyping array must not be reported as E3/E3.

THE DEFECT (found while reconciling ACCESSOR_LAYER_BYPASSES_THE_CALLABLE_MASK, 2026-10-21). `analyze.tier1_lookup` resolved
APOE with `registry=core.snp_registry`, a module whose records carry no reference base; `resolve_apoe`'s own default was
`registry=None`, which also meant no base. With no base, `resolve_locus` cannot tell a homozygous-reference genotype from a
homozygous-alternate one and labels any two identical letters EXPLICIT_HOM_REF, which `determine_apoe_state` counts as zero risk
alleles. On a frame with no `alt_dosage` (every chip export): rs429358 CC + rs7412 CC (E4/E4) came back
`determined E3/E3, e4_count 0`; TT + TT (E2/E2) came back E3/E3. Heterozygotes and E3/E3 were unaffected, so nothing noticed.
A VCF carries `alt_dosage` and was never affected.

Synthetic genotypes only.
"""
from __future__ import annotations

import pandas as pd
import pytest

from analyze import tier1_lookup
from core import assay
from core.apoe_state import resolve_apoe

#: (rs429358, rs7412) -> diplotype, on the GRCh38 plus strand every real input uses (reference T / C).
_DIPLOTYPES = {
    "E2/E2": ("TT", "TT"),
    "E2/E3": ("TT", "CT"),
    "E3/E3": ("TT", "CC"),
    "E3/E4": ("CT", "CC"),
    "E4/E4": ("CC", "CC"),
    "E2/E4": ("CT", "CT"),
}


def _chip(g429358, g7412, *, dose=None):
    rows = [("rs429358", "19", 44908684, g429358, "chip_23andme", dose[0] if dose else None),
            ("rs7412", "19", 44908822, g7412, "chip_23andme", dose[1] if dose else None)]
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype", "source", "alt_dosage"]).set_index("rsid")
    df.attrs["build"] = "grch38"
    assay.stamp(df, assay.ARRAY)
    return df


@pytest.mark.parametrize("expected,gts", list(_DIPLOTYPES.items()))
def test_the_production_path_reports_every_diplotype_correctly_on_a_chip(expected, gts):
    _, state = tier1_lookup(_chip(*gts), {})
    assert state.determined and state.genotype == expected, (gts, state.genotype)


@pytest.mark.parametrize("expected,gts", list(_DIPLOTYPES.items()))
def test_the_default_resolver_is_correct_without_being_handed_a_registry(expected, gts):
    state = resolve_apoe(_chip(*gts))
    assert state.determined and state.genotype == expected


def test_the_two_homozygous_alternate_cases_are_the_ones_that_used_to_read_e3_e3():
    """Named, so the failure message says what broke: e4_count and e2_count must be 2, not 0."""
    e4 = resolve_apoe(_chip("CC", "CC"))
    e2 = resolve_apoe(_chip("TT", "TT"))
    assert (e4.e4_count, e4.is_e4_carrier) == (2, True)
    assert e2.e2_count == 2 and e2.e4_count == 0


def test_a_vcf_style_frame_carrying_alt_dosage_is_unchanged():
    """The control: rows with `alt_dosage` were always right, and still are."""
    df = _chip("CC", "CC", dose=(2, 0))
    assert resolve_apoe(df).genotype == "E4/E4"


def test_a_no_call_is_still_not_e3_e3():
    """Guard against the fix over-reaching: the neighboring defect (NN read as hom-ref) stays closed."""
    state = resolve_apoe(_chip("NN", "NN"))
    assert not state.determined


def test_a_caller_supplied_registry_is_still_honoured():
    class _Rec:
        def __init__(self, ref):
            self.ref = ref

    class _Reg:
        @staticmethod
        def get(rsid):
            return {"rs429358": _Rec("T"), "rs7412": _Rec("C")}.get(rsid)

    assert resolve_apoe(_chip("CC", "CC"), registry=_Reg).genotype == "E4/E4"


# ── the same defect through the gVCF path, which the first reading of it missed ────────────────────────────────────────
# `enrich_and_profile_vcf` back-fills explicit SNV rows with `alt_dosage = NaN` (only reference-block rows carry 0), so a
# homozygous-alternate explicit row reached `resolve_locus` with no dose and, under the old registry argument, no reference
# base. Built from a synthetic gVCF through the real enrichment, not a hand-made frame.
_GVCF_HEADER = [
    "##fileformat=VCFv4.2", "##contig=<ID=chr19,length=58617616,assembly=GRCh38>",
    '##INFO=<ID=END,Number=1,Type=Integer,Description="end">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="d">',
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="q">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]


def _enriched(tmp_path, rows):
    from core.genome_input import enrich_and_profile_vcf
    p = tmp_path / "apoe.g.vcf"
    p.write_text("\n".join(_GVCF_HEADER + rows) + "\n")
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    empty.index.name = "rsid"
    df, _ = enrich_and_profile_vcf(empty, str(p), "grch38", log=lambda *_: None)
    df.attrs["build"] = "grch38"
    assay.stamp(df, assay.WGS)
    return df


def test_a_gvcf_e4_e4_is_not_reported_as_e3_e3(tmp_path):
    df = _enriched(tmp_path, [
        "chr19\t44908000\t.\tA\t<NON_REF>\t.\t.\tEND=44908683\tGT:DP:GQ\t0/0:30:99",
        "chr19\t44908684\trs429358\tT\tC,<NON_REF>\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99",
        "chr19\t44908685\t.\tG\t<NON_REF>\t.\t.\tEND=44909000\tGT:DP:GQ\t0/0:30:99"])
    assert pd.isna(df.loc["rs429358"].get("alt_dosage")), "premise: the explicit row carries no dose"
    state = resolve_apoe(df)
    assert state.determined and state.genotype == "E4/E4" and state.e4_count == 2


def test_a_gvcf_e2_e2_is_not_reported_as_e3_e3(tmp_path):
    df = _enriched(tmp_path, [
        "chr19\t44908000\t.\tA\t<NON_REF>\t.\t.\tEND=44908821\tGT:DP:GQ\t0/0:30:99",
        "chr19\t44908822\trs7412\tC\tT,<NON_REF>\t50\tPASS\t.\tGT:DP:GQ\t1/1:30:99",
        "chr19\t44908823\t.\tA\t<NON_REF>\t.\t.\tEND=44909000\tGT:DP:GQ\t0/0:30:99"])
    state = resolve_apoe(df)
    assert state.determined and state.genotype == "E2/E2" and state.e2_count == 2


def test_a_gvcf_heterozygote_is_unchanged(tmp_path):
    """The control the defect hid behind: het rows were always right."""
    df = _enriched(tmp_path, [
        "chr19\t44908000\t.\tA\t<NON_REF>\t.\t.\tEND=44908683\tGT:DP:GQ\t0/0:30:99",
        "chr19\t44908684\trs429358\tT\tC,<NON_REF>\t50\tPASS\t.\tGT:DP:GQ\t0/1:30:99",
        "chr19\t44908685\t.\tG\t<NON_REF>\t.\t.\tEND=44909000\tGT:DP:GQ\t0/0:30:99"])
    assert resolve_apoe(df).genotype == "E3/E4"
