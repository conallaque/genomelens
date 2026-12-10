# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Neurochemistry: block-aware typing, and no claim the genetics cannot carry.

Two defects. `_gt` read the raw `genotype` column, which a block-compressed
WGS callset leaves empty at every homozygous-reference locus, so a fully
sequenced genome reported "Not typed" at all twelve loci. And the composite
section converted three common polymorphisms into medication response
predictions, per-dose caffeine ceilings, and named career recommendations.
"""

from __future__ import annotations

import re

import pandas as pd
import pytest

from core import assay
from core.rsid_coordinates import lookup
from wellness import neurochemistry as nc

LOCI = ("rs4680", "rs4633", "rs6265", "rs6323", "rs1800497", "rs1800955",
        "rs25531", "rs4570625", "rs6313", "rs1006737", "rs16969968",
        "rs1799971", "rs762551")


def _frame(block: bool) -> pd.DataFrame:
    rows = []
    for rsid in LOCI:
        c = lookup(rsid)
        base = {"rsid": rsid, "chrom": c.chrom, "pos": c.pos, "depth": 30}
        rows.append({**base, "genotype": None, "alt_dosage": 0,
                     "source": "wgs_refblock"} if block else
                    {**base, "genotype": c.ref.upper() * 2,
                     "alt_dosage": None, "source": "explicit"})
    return assay.stamp(pd.DataFrame(rows).set_index("rsid"),
                       assay.WGS if block else assay.ARRAY)


@pytest.fixture(scope="module")
def array_result():
    return nc.analyze_neurochemistry(_frame(block=False))


@pytest.fixture(scope="module")
def wgs_result():
    return nc.analyze_neurochemistry(_frame(block=True))


# ── every locus is in the canonical registry ──────────────────────────────

def test_every_locus_this_module_reads_is_block_resolvable():
    """A locus absent from the coordinate registry can never be resolved from
    a reference block, so it would silently stay 'not typed' on WGS."""
    missing = [r for r in LOCI if lookup(r) is None]
    assert not missing, f"not in the coordinate registry: {missing}"
    multi = [r for r in LOCI
             if (lookup(r).ref or "") and len(lookup(r).ref) != 1]
    assert not multi, f"multi-base reference, cannot resolve from a block: {multi}"


def test_the_module_reads_exactly_the_loci_this_test_covers():
    """Anti-drift: a new locus added to the module must be added here too,
    or it goes unchecked."""
    found = set(re.findall(r'_gt\(df, "(rs\d+)"\)', open(nc.__file__).read()))
    assert found <= set(LOCI), f"module reads loci this test does not cover: {found - set(LOCI)}"


# ── representation invariance ─────────────────────────────────────────────

def test_a_sequenced_genome_is_not_reported_as_not_typed(wgs_result):
    findings = wgs_result.get("findings") or []
    assert len(findings) >= 8, (
        f"only {len(findings)} findings from a fully covered WGS callset; "
        f"reference blocks are not being read")
    assert nc._gt(_frame(block=True), "rs4680") is not None


def test_array_and_block_compressed_wgs_agree(array_result, wgs_result):
    shape = lambda r: sorted((f["rsid"], f["genotype"], f["phenotype"])
                             for f in (r.get("findings") or []))
    a, w = shape(array_result), shape(wgs_result)
    assert a, "no findings produced, so equivalence proves nothing"
    assert w == a


def test_the_composite_classes_agree_across_representations(
        array_result, wgs_result):
    for key in ("comt_class", "maoa_class", "bdnf_class"):
        assert array_result["composite"][key] == wgs_result["composite"][key], key


def test_no_genotype_renders_as_the_string_none(wgs_result):
    cells = [f.get("genotype") for f in (wgs_result.get("findings") or [])]
    assert cells
    assert not [c for c in cells
                if isinstance(c, str) and c.strip().upper() == "NONE"]


# ── claims the genetics cannot carry ──────────────────────────────────────

def test_no_medication_or_dose_recommendation_is_emitted(wgs_result):
    comp = wgs_result["composite"]
    for key in ("stimulant_response", "ssri_response", "caffeine_protocol"):
        text = comp[key]
        assert "Not reported" in text, f"{key} still makes a claim: {text[:80]}"
        for banned in ("methylphenidate", "amphetamine", "titrate", "mg",
                       "start LOW", "SNRI"):
            assert banned.lower() not in text.lower(), (key, banned)


def test_no_career_or_occupational_inference_is_emitted(wgs_result):
    text = wgs_result["composite"]["career_neurotype"]
    assert "Not reported" in text
    for banned in ("entrepreneurship", "surgery", "military", "trading",
                   "suits:", "thrives in"):
        assert banned.lower() not in text.lower(), banned


def _frame_with(overrides: dict) -> pd.DataFrame:
    """A frame where named loci carry a chosen genotype, rest hom-ref."""
    rows = []
    for rsid in LOCI:
        c = lookup(rsid)
        gt = overrides.get(rsid, c.ref.upper() * 2)
        rows.append({"rsid": rsid, "chrom": c.chrom, "pos": c.pos, "depth": 30,
                     "genotype": gt, "alt_dosage": None, "source": "explicit"})
    return assay.stamp(pd.DataFrame(rows).set_index("rsid"), assay.ARRAY)


#: Genotype combinations chosen to reach every composite branch, including the
#: COMT-middle x MAOA-H one that an all-reference genome never enters.
_BRANCH_CASES = (
    {},                                                   # all reference
    {"rs4680": "GA", "rs6323": "TT"},                     # middle x MAOA-H
    {"rs4680": "AA", "rs6323": "GG"},                     # worrier x MAOA-L
    {"rs4680": "GG", "rs6265": "TT"},                     # warrior x Met/Met
    {"rs4680": "GA", "rs6265": "CT", "rs6323": "TT"},     # middle x reduced
)


@pytest.mark.parametrize("overrides", _BRANCH_CASES)
def test_no_phenotype_is_ranked_as_best(overrides):
    """Checked across genotype combinations, because the ranking language sat
    in a branch an all-reference genome never reaches."""
    comp = nc.analyze_neurochemistry(_frame_with(overrides))["composite"]
    blob = " ".join(str(v) for v in comp.values())
    for banned in ("arguably-best", "arguably best", "best combined",
                   "heterozygote advantage", "genuinely favorable",
                   "thrives in"):
        assert banned.lower() not in blob.lower(), (overrides, banned)


def test_the_branch_cases_actually_reach_different_composites():
    """Anti-vacuity: if every case produced the same composite, the sweep
    above would be one test repeated five times."""
    seen = {tuple(sorted(
        (k, str(v)) for k, v in
        nc.analyze_neurochemistry(_frame_with(o))["composite"].items()
        if k.endswith("_class")))
        for o in _BRANCH_CASES}
    assert len(seen) >= 3, f"only {len(seen)} distinct composite classes reached"


def test_the_section_declares_its_clinical_significance_unknown(wgs_result):
    comp = wgs_result["composite"]
    assert "UNKNOWN" in comp["clinical_significance"]
    assert comp["effect_size_caveat"]


def test_the_module_source_carries_no_dosing_language():
    """Source-level backstop: a branch not exercised by this fixture could
    still emit a dose. Checked on the emitted strings, not the commentary."""
    src = open(nc.__file__).read()
    body = src.split("# ── WHAT THIS MODULE WILL NOT SAY")[0] + \
        src.split("# What survives:")[-1]
    for banned in ("start LOW and titrate", "mg per dose",
                   "Suits: entrepreneurship"):
        assert banned not in body, banned
