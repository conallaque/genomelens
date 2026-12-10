# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No report section may be lost to the WGS representation alone.

PHASE 27. A section that produces output from an array export and nothing
from a whole genome has failed for one of two reasons, and the master
specification is explicit that only the first is acceptable:

    NON_GENOMIC_INPUT_REQUIRED
    SPECIALIZED_CALLER_REQUIRED
    SCIENTIFICALLY_NOT_SUPPORTED
    SUPERSEDED_BY_BETTER_WGS_METHOD

versus "the old function expects a chip genotype object", which is an
implementation defect and never a permanent explanation.

HOLDING BIOLOGY FIXED IS THE WHOLE DESIGN. Comparing against a different
genome would confound representation with content -- a section could fall
silent because the second sample lacks the variant, which says nothing
about parity. This runs the same calls twice, once as an array frame and
once block-compressed, where homozygous-reference loci are silence inside a
reference block rather than explicit rows. Only the encoding varies.
"""

import functools

import pytest

from analyze import parse_dna_file
from tools.wgs_parity import (SECTIONS, as_block_compressed, as_variant_only,
                              run)


# The harness runs the report's sections, which loads the polygenic score catalogs (millions of variants): about three minutes. It used to run when pytest IMPORTED this file,
# so every parallel worker paid it while collecting the suite, before its first test, on every run (it was 191 s of the 200 s collection). Now it runs when the first test that
# needs it asks, once per worker that gets one of these tests.
@functools.cache
def _chip():
    return parse_dna_file("data/test_genome.txt")


@functools.cache
def _rows():
    return run(_chip())


@functools.cache
def _vo_rows():
    return run(_chip(), representation="variant_only")


def test_no_section_is_lost_to_the_representation():
    """THE PHASE 27 INVARIANT."""
    lost = [f"{r.module}.{r.func}" for r in _rows() if r.status == "LOST_ON_WGS"]
    assert not lost, (
        "these sections produce output from an array frame and nothing from "
        f"the same biology block-compressed: {lost}")


def test_no_section_raises_only_on_the_wgs_representation():
    """An exception on one encoding and not the other is the chip-object
    defect in its most direct form."""
    broke = [(f"{r.module}.{r.func}", r.wgs_error)
             for r in _rows() if r.status == "WGS_ERROR"]
    assert not broke, broke


def test_the_harness_actually_exercises_the_sections():
    """Anti-vacuity. If most sections errored or were unimportable, the
    invariant above would hold emptily -- which is exactly what happened on
    the first run, when four entries were the harness's own wrong names and
    signatures rather than results."""
    both = [r for r in _rows() if r.status == "BOTH"]
    assert len(both) >= 18, f"only {len(both)} sections produced on both"
    assert not [r for r in _rows() if r.chip_error], (
        "a section that errors on the ARRAY frame is testing nothing")


def test_every_declared_section_was_importable():
    """A typo'd module name silently becomes a passing NEITHER."""
    unavailable = [f"{r.module}.{r.func}" for r in _rows()
                   if "unavailable" in r.chip_error]
    assert not unavailable, unavailable


def test_sections_silent_on_both_are_silent_for_content_not_encoding():
    """NEITHER is a legitimate outcome -- the fixture simply lacks those
    variants -- but it must be symmetric. An asymmetric silence is the
    defect this file exists to catch."""
    for r in _rows():
        if r.status == "NEITHER":
            assert r.chip_produced == r.wgs_produced is False


# ── the transform itself ──────────────────────────────────────────────────

def test_the_wgs_frame_hides_hom_ref_calls_as_reference_blocks():
    """If the transform left genotypes in place the comparison would be
    trivially equal and would prove nothing."""
    wgs = as_block_compressed(_chip())
    assert wgs.attrs["genomelens_assay"] == "wgs"
    hidden = wgs["genotype"].isna().sum()
    assert hidden > 1000, f"only {hidden} loci became reference blocks"


def test_the_transform_preserves_the_non_reference_calls():
    """Only the encoding changes; no row is dropped.

    The explicit count is SMALL -- 22 of 200,028 -- and that is a property
    of the fixture, not a fault in the transform. data/test_genome.txt is a
    synthetic 23andMe-format file whose heterozygosity is 17 calls in
    200,023, against roughly 25-30% for a real array export. A threshold
    written for a real export fails here, and the fixture is right.
    """
    wgs = as_block_compressed(_chip())
    assert len(wgs) == len(_chip()), "the transform dropped rows"
    explicit = int(wgs["genotype"].notna().sum())
    assert explicit > 0, "every call became a reference block"
    assert explicit < len(_chip()) // 2, (
        "almost nothing was block-compressed, so the comparison is close to "
        "trivially equal and proves little")


def test_the_transform_marks_provenance_on_both_row_kinds():
    wgs = as_block_compressed(_chip())
    sources = set(wgs["source"].unique())
    assert {"wgs", "wgs_refblock"} <= sources


def test_the_section_list_is_not_empty_or_tiny():
    assert len(SECTIONS) >= 20


# ── the variant-only representation (plain VCF + callable-region mask) ────


def test_no_section_is_lost_on_a_variant_only_vcf_with_a_mask():
    """THE SECOND PHASE 27 INVARIANT. A plain VCF keeps no row for a
    homozygous-reference locus, so this is the form real benchmark and
    caller-output genomes take. The block-compressed frame above cannot
    reproduce it, which is how the defect survived a green parity suite."""
    lost = [f"{r.module}.{r.func}" for r in _vo_rows()
            if r.status == "LOST_ON_WGS"]
    assert not lost, lost
    broke = [(f"{r.module}.{r.func}", r.wgs_error) for r in _vo_rows()
             if r.status == "WGS_ERROR"]
    assert not broke, broke


def test_the_variant_only_transform_really_removes_the_reference_rows():
    """Anti-vacuity: if the rows were kept this would equal the array run."""
    vo = as_variant_only(_chip())
    assert len(vo) < len(_chip()) // 2
    assert vo.attrs["build"] == "grch38"
    assert set(vo["source"].unique()) == {"wgs"}


def test_the_mask_is_what_restores_the_sections_a_variant_only_frame_hides():
    """Negative control. The same variant-only frame with NO mask must leave
    sections empty that the mask fills -- otherwise the invariant above would
    hold with or without the fix."""
    from core.callable_regions import use_mask
    import wellness.urologic as uro
    vo = as_variant_only(_chip())
    with use_mask(None):
        without = uro.analyze_urologic(vo)["n_findings"]
    from tools.wgs_parity import whole_genome_mask
    with use_mask(whole_genome_mask()):
        with_mask = uro.analyze_urologic(vo)["n_findings"]
    assert with_mask > without


def test_importing_this_module_does_not_run_the_harness(monkeypatch):
    """Collection imports every test file, in every parallel worker, before the worker's first test: the harness ran here at import and was 191 s of the 200 s the suite took to collect."""
    import importlib.util
    from pathlib import Path

    calls: list[str] = []
    monkeypatch.setattr("tools.wgs_parity.run", lambda *a, **k: calls.append("run"))
    monkeypatch.setattr("analyze.parse_dna_file", lambda *a, **k: calls.append("parse_dna_file"))
    spec = importlib.util.spec_from_file_location("_parity_import_probe", Path(__file__))
    probe = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(probe)
    assert calls == [], f"importing the module ran {calls}: that work belongs in the accessors, which the first test that needs it calls"
    assert probe._rows.cache_info().currsize == 0 and probe._vo_rows.cache_info().currsize == 0 and probe._chip.cache_info().currsize == 0
