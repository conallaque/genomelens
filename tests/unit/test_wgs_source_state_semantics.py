# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical source-state semantics for WGS and array input.

THE INVARIANT:

    an absent explicit WGS row is NOT a missing genotype

A block-compressed callset writes a row only where the caller emitted
something. A homozygous-reference locus is silence inside a reference block,
and that silence is evidence. Reading it as "untyped" is what made a fully
sequenced genome report as unassayed across whole modules.
"""

from __future__ import annotations

import pandas as pd
import pytest

from core import assay
from core import locus_resolution as lr

#: chr22, REF=G. An ordinary autosomal locus.
AUTOSOME = "rs4680"
#: chrX, REF=G. MAOA -- the ploidy case that actually occurs in this codebase.
X_LINKED = "rs6323"


def _row(rsid, chrom, pos, *, genotype=None, dosage=None,
         source="explicit", depth=30, **extra):
    return {"rsid": rsid, "chrom": chrom, "pos": pos, "depth": depth,
            "genotype": genotype, "alt_dosage": dosage, "source": source,
            **extra}


def _frame(rows, kind, sex=None):
    df = assay.stamp(pd.DataFrame(rows).set_index("rsid"), kind)
    if sex is not None:
        df.attrs["sex"] = sex
    return df


_AUTO = dict(chrom="22", pos=19963748)


# ── A-E: the five canonical states ────────────────────────────────────────

def test_A_explicit_call_is_EXPLICIT():
    df = _frame([_row(AUTOSOME, **_AUTO, genotype="GA")], assay.WGS)
    assert lr.resolve_locus(df, AUTOSOME).source_state == lr.SRC_EXPLICIT


def test_B_absent_explicit_row_with_valid_refblock_is_REFBLOCK():
    """The invariant. No genotype string, a covering block, real evidence."""
    df = _frame([_row(AUTOSOME, **_AUTO, dosage=0, source="wgs_refblock")],
                assay.WGS)
    obs = lr.resolve_locus(df, AUTOSOME)
    assert obs.source_state == lr.SRC_REFBLOCK
    assert obs.genotype == "GG", "the block did not resolve to hom-reference"
    assert obs.dosage == 0


def test_C_absent_row_with_no_refblock_is_UNRESOLVED():
    df = _frame([_row("rs1800497", chrom="11", pos=113400106, genotype="GG")],
                assay.WGS)
    obs = lr.resolve_locus(df, AUTOSOME)
    assert obs.source_state == lr.SRC_UNRESOLVED
    assert obs.genotype is None


def test_D_explicit_no_call_is_NO_CALL():
    df = _frame([_row(AUTOSOME, **_AUTO, genotype=None, source="explicit")],
                assay.WGS)
    assert lr.resolve_locus(df, AUTOSOME).source_state == lr.SRC_NO_CALL


def test_E_absent_array_marker_is_NOT_ASSAYED():
    df = _frame([_row("rs1800497", chrom="11", pos=113400106, genotype="GG")],
                assay.ARRAY)
    obs = lr.resolve_locus(df, AUTOSOME)
    assert obs.source_state == lr.SRC_NOT_ASSAYED
    assert "probe" in obs.basis


# ── F: NOT_ASSAYED must never appear on covered WGS ───────────────────────

@pytest.mark.parametrize("row_kwargs", [
    dict(genotype="GA"),                              # explicit alt
    dict(genotype="GG"),                              # explicit hom-ref
    dict(dosage=0, source="wgs_refblock"),            # block hom-ref
    dict(genotype=None, source="explicit"),           # explicit no-call
])
def test_F_not_assayed_never_leaks_into_a_covered_wgs_locus(row_kwargs):
    df = _frame([_row(AUTOSOME, **_AUTO, **row_kwargs)], assay.WGS)
    assert lr.resolve_locus(df, AUTOSOME).source_state != lr.SRC_NOT_ASSAYED


def test_F_not_assayed_never_appears_on_wgs_even_when_absent():
    """Absence on WGS is UNRESOLVED -- we had coverage machinery and it
    delivered nothing -- never NOT_ASSAYED, which is an array-only claim."""
    df = _frame([_row("rs1800497", chrom="11", pos=113400106, genotype="GG")],
                assay.WGS)
    assert lr.resolve_locus(df, AUTOSOME).source_state == lr.SRC_UNRESOLVED


def test_the_state_vocabulary_is_closed():
    """The vocabulary is closed, and grows only by deliberate amendment.

    Five states answer "what evidence does THIS FILE carry here?" and are
    reachable from ordinary ingestion alone. Two more were added for evidence
    that arrives in a SEPARATE artifact -- an external callable-region mask --
    and are unreachable unless a caller passes one explicitly. They are listed
    apart to keep that distinction visible: a state that requires opt-in
    evidence must not quietly join the set a normal run can produce.
    """
    from_the_file = {lr.SRC_EXPLICIT, lr.SRC_REFBLOCK, lr.SRC_NO_CALL,
                     lr.SRC_UNRESOLVED, lr.SRC_NOT_ASSAYED}
    from_external_evidence = {lr.SRC_CONFIDENT_REF, lr.SRC_OUTSIDE_SCOPE}
    assert from_the_file & from_external_evidence == set(), \
        "an external-evidence state must not alias an ingestion state"
    assert set(lr.SOURCE_STATES) == from_the_file | from_external_evidence


def test_external_evidence_states_are_unreachable_without_a_mask():
    """Anti-regression for the amendment above: the two added states must stay
    opt-in, or the closed-vocabulary test silently licenses new behavior in
    ordinary runs."""
    wgs = _frame([_row(AUTOSOME, **_AUTO, dosage=0, source="wgs_refblock")],
                 assay.WGS)
    obs = lr.resolve_locus(wgs, "rs_not_in_this_frame")
    assert obs.source_state not in (lr.SRC_CONFIDENT_REF, lr.SRC_OUTSIDE_SCOPE)


# ── G: equivalent biology stays equivalent ────────────────────────────────

def test_G_array_and_wgs_agree_on_the_same_biology():
    array = _frame([_row(AUTOSOME, **_AUTO, genotype="GG")], assay.ARRAY)
    wgs = _frame([_row(AUTOSOME, **_AUTO, dosage=0, source="wgs_refblock")],
                 assay.WGS)
    a, w = lr.resolve_locus(array, AUTOSOME), lr.resolve_locus(wgs, AUTOSOME)
    assert a.genotype == w.genotype == "GG"
    assert a.is_hom_ref and w.is_hom_ref
    # `dosage` is the raw alt_dosage column, which an array row legitimately
    # does not carry; the derived dose is what must agree, and it is asserted
    # in test_G_dose_is_equivalent_across_representations.
    # the SOURCE differs, which is the point -- the BIOLOGY does not
    assert a.source_state != w.source_state


def test_G_dose_is_equivalent_across_representations():
    array = _frame([_row(AUTOSOME, **_AUTO, genotype="GG")], assay.ARRAY)
    wgs = _frame([_row(AUTOSOME, **_AUTO, dosage=0, source="wgs_refblock")],
                 assay.WGS)
    for effect in ("G", "A"):
        da = lr.allele_dose(array, AUTOSOME, effect)
        dw = lr.allele_dose(wgs, AUTOSOME, effect)
        assert da.callable and dw.callable, effect
        assert da.dose == dw.dose, effect


# ── H: ploidy ─────────────────────────────────────────────────────────────

_X = dict(chrom="X", pos=43731789)


def test_H_a_male_x_locus_is_not_made_diploid():
    df = _frame([_row(X_LINKED, **_X, dosage=0, source="wgs_refblock")],
                assay.WGS, sex="male")
    obs = lr.resolve_locus(df, X_LINKED)
    assert obs.copies == 1
    assert obs.genotype == "G", f"male X synthesized as {obs.genotype!r}"


def test_H_a_female_x_locus_is_diploid():
    df = _frame([_row(X_LINKED, **_X, dosage=0, source="wgs_refblock")],
                assay.WGS, sex="female")
    obs = lr.resolve_locus(df, X_LINKED)
    assert obs.copies == 2 and obs.genotype == "GG"


def test_H_unknown_sex_defaults_to_diploid_and_says_so():
    """A default must be visible as a default, not indistinguishable from a
    determined fact."""
    df = _frame([_row(X_LINKED, **_X, dosage=0, source="wgs_refblock")],
                assay.WGS)
    obs = lr.resolve_locus(df, X_LINKED)
    assert obs.copies == 2
    assert obs.detail["ploidy_assumed"] is True


@pytest.mark.parametrize("chrom", ["MT", "M", "chrM"])
def test_H_mitochondrial_loci_are_always_haploid(chrom):
    """The mitochondrion is haploid in every sample, sex irrelevant."""
    copies, assumed = lr.expected_ploidy(chrom)
    assert copies == 1 and assumed is False, chrom


@pytest.mark.parametrize("chrom", ["Y", "chrY"])
def test_H_y_is_haploid_when_present_and_absent_otherwise(chrom):
    """Y WAS grouped with the mitochondrion as "always haploid". It is not.

    Haploid-when-present is true; haploid-always is not, because a female
    sample has no Y at all. Returning (1, False) for an undeclared sex
    asserted that the sample HAS a Y chromosome, and the resolver spelled
    one copy of the reference base from it -- a confident allele call on a
    chromosome that may not exist. Verified against the resolver before
    the change: a Y locus in a sample declaring sex=female returned
    genotype 'T'.

    Zero copies is the safe default and is flagged assumed, so the caller
    withholds the allele rather than inventing one.
    """
    assert lr.expected_ploidy(chrom, "male") == (1, False), chrom
    assert lr.expected_ploidy(chrom, "female") == (0, False), chrom
    assert lr.expected_ploidy(chrom) == (0, True), chrom


def test_H_autosomes_stay_diploid():
    for c in ("1", "7", "22", "chr13"):
        assert lr.expected_ploidy(c) == (2, False), c


# ── reference-block span validation ───────────────────────────────────────

def test_a_block_whose_span_excludes_the_locus_is_not_evidence():
    df = _frame([_row(AUTOSOME, **_AUTO, dosage=0, source="wgs_refblock",
                      block_span=(19_900_000, 19_950_000))], assay.WGS)
    obs = lr.resolve_locus(df, AUTOSOME)
    assert obs.source_state == lr.SRC_NO_CALL
    assert "does not cover" in obs.basis
    assert obs.genotype is None


def test_a_block_whose_span_covers_the_locus_resolves():
    df = _frame([_row(AUTOSOME, **_AUTO, dosage=0, source="wgs_refblock",
                      block_span=(19_963_700, 19_963_800))], assay.WGS)
    assert lr.resolve_locus(df, AUTOSOME).source_state == lr.SRC_REFBLOCK


def test_an_undeclared_span_is_not_treated_as_a_failure():
    """Most callers do not emit a span. Absence of a declaration is not a
    declaration of absence."""
    df = _frame([_row(AUTOSOME, **_AUTO, dosage=0, source="wgs_refblock")],
                assay.WGS)
    assert lr.resolve_locus(df, AUTOSOME).source_state == lr.SRC_REFBLOCK


# ── consumer migration ────────────────────────────────────────────────────

_CONSUMERS = (
    ("ABO", "wellness/blood_type.py"),
    ("neurochemistry", "wellness/neurochemistry.py"),
    ("PGx", "pgx/core.py"),
    ("PRS", "risk/prs.py"),
    ("PheWAS", "risk/phewas.py"),
    ("traits", "risk/traits.py"),
    ("supplements", "wellness/supplements.py"),
    ("biological age", "wellness/genetic_age.py"),
    ("immunogenetics", "wellness/immunogenetics.py"),
    ("curated registry", "core/snp_registry.py"),
    ("Y-DNA", "ancestry/y_haplogroup.py"),
)


@pytest.mark.parametrize("name,path", _CONSUMERS)
def test_every_audited_consumer_reaches_the_canonical_layer(name, path):
    src = open(path).read()
    assert ("resolve_locus" in src or "allele_dose" in src
            or "risk_dose_from_df" in src), f"{name} has no canonical access"


@pytest.mark.parametrize("name,path", _CONSUMERS)
def test_no_consumer_gates_a_marker_on_the_raw_genotype_column(name, path):
    """An `if not row['genotype']: continue` skips every block-resolved locus.

    `snp_registry` and `y_haplogroup` read the column FIRST and then fall back
    to the resolver, which is a documented hybrid rather than a gate; they are
    checked by behavior elsewhere and excluded here by name so this test says
    what it means.
    """
    import re
    if name in ("curated registry", "Y-DNA"):
        pytest.skip("documented raw-then-resolver hybrid")
    src = open(path).read()
    gates = re.findall(
        r'''\.loc\[[^\]]*\]\s*\.get\(\s*["']genotype["']''', src)
    assert not gates, f"{name} reads the raw genotype column: {gates}"
