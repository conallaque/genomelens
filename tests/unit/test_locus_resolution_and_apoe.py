# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""gVCF reference-block resolution, and the canonical APOE state built on it.

Run 02 of the WGS benchmark reported APOE "not determined" on a genome that
plainly determines E3/E4, then let three downstream modules reconstruct three
different answers. The cause was not a missing feature: the reference-block
back-fill in ``core/genome_input.py`` already resolved rs7412 and wrote a row
carrying ``alt_dosage=0`` / ``source="wgs_refblock"``. It deliberately left
``genotype=None`` there, because writing the reference base into a genotype
string makes ``_dose`` read a hom-reference position as HOMOZYGOUS AFFECTED --
a false positive strictly worse than the false negative it caused.

``analyze.py::tier1_lookup`` then skipped every row with an empty genotype
string, one line before the APOE collector. These tests pin the resolver that
closes that gap without reintroducing the synthesized-genotype bug.
"""
from __future__ import annotations

import pandas as pd
import pytest

from core.apoe_state import (DETERMINED, RS_E2, RS_E4, UNRESOLVED,
                             determine_apoe_state, resolve_apoe)
from core.locus_resolution import (EXPLICIT_ALT, EXPLICIT_HOM_REF,
                                   INSUFFICIENT_COVERAGE, MISSING, NO_CALL,
                                   REFERENCE_BLOCK_HOM_REF, resolve_locus)


class _Rec:
    """Minimal registry record: the resolver only needs the reference base."""

    def __init__(self, ref, chrom="19", pos=None):
        self.ref = ref
        self.chrom = chrom
        self.pos_grch38 = pos


class _Registry:
    def __init__(self, mapping):
        self._m = mapping

    def get(self, rsid):
        return self._m.get(rsid)


REG = _Registry({RS_E4: _Rec("T", pos=44908684), RS_E2: _Rec("C", pos=44908822)})


def _df(rows: dict) -> pd.DataFrame:
    return pd.DataFrame.from_dict(rows, orient="index")


def _explicit(gt, dosage=None):
    return {"genotype": gt, "alt_dosage": dosage, "source": "wgs"}


def _block(dosage=0, depth=14, source="wgs_refblock"):
    return {"genotype": None, "alt_dosage": dosage, "source": source,
            "depth": depth}


# ── the six required resolution cases ────────────────────────────────────

def test_explicit_alt_plus_explicit_hom_ref() -> None:
    df = _df({RS_E4: _explicit("CT", 1), RS_E2: _explicit("CC", 0)})
    a = resolve_locus(df, RS_E4, registry=REG)
    b = resolve_locus(df, RS_E2, registry=REG)
    assert a.state == EXPLICIT_ALT
    assert b.state == EXPLICIT_HOM_REF
    assert a.may_assert_presence and b.may_assert_absence


def test_explicit_alt_plus_spanning_reference_block() -> None:
    """The Run 02 genome: rs429358 het C, rs7412 hom-ref under a block."""
    df = _df({RS_E4: _explicit("CT", 1), RS_E2: _block()})
    b = resolve_locus(df, RS_E2, registry=REG)
    assert b.state == REFERENCE_BLOCK_HOM_REF
    assert b.is_hom_ref and b.may_assert_absence
    assert b.genotype == "CC", "reference base synthesized in the OBSERVATION"
    assert b.dosage == 0


def test_both_hom_ref_through_blocks() -> None:
    df = _df({RS_E4: _block(), RS_E2: _block()})
    for rsid in (RS_E4, RS_E2):
        o = resolve_locus(df, rsid, registry=REG)
        assert o.state == REFERENCE_BLOCK_HOM_REF
        assert o.may_assert_absence


def test_missing_second_locus() -> None:
    df = _df({RS_E4: _explicit("CT", 1)})
    b = resolve_locus(df, RS_E2, registry=REG)
    assert b.state == MISSING
    assert not b.is_observed
    assert not b.may_assert_absence, "never claim absence for an untyped site"


def test_low_coverage_block_is_not_a_negative_result() -> None:
    df = _df({RS_E2: _block(depth=3)})
    o = resolve_locus(df, RS_E2, registry=REG)
    assert o.state == INSUFFICIENT_COVERAGE
    assert not o.may_assert_absence
    assert "below floor" in o.basis


def test_block_row_without_clean_hom_ref_is_no_call() -> None:
    """An indel target inside a block: covered, not callable for that class."""
    df = _df({RS_E2: _block(dosage=None, depth=20)})
    o = resolve_locus(df, RS_E2, registry=REG)
    assert o.state == NO_CALL
    assert not o.may_assert_absence


# ── the synthesized genotype must never leak back into the frame ─────────

def test_resolver_does_not_mutate_the_frame() -> None:
    """The false-affected bug returns the moment a reference base is written
    into snps_df["genotype"]. The observation carries it; the frame must not."""
    df = _df({RS_E2: _block()})
    before = df.loc[RS_E2, "genotype"]
    o = resolve_locus(df, RS_E2, registry=REG)
    assert o.genotype == "CC"
    assert df.loc[RS_E2, "genotype"] is before is None


# ── canonical APOE state ─────────────────────────────────────────────────

def test_wgs_case_resolves_to_e3_e4() -> None:
    """The exact Run 02 case that reported "not determined"."""
    df = _df({RS_E4: _explicit("CT", 1), RS_E2: _block()})
    st = resolve_apoe(df, registry=REG)
    assert st.status == DETERMINED
    assert st.genotype == "E3/E4"
    assert st.e4_count == 1 and st.e2_count == 0
    assert st.is_e4_carrier


def test_hom_ref_at_both_sites_is_e3_e3() -> None:
    df = _df({RS_E4: _block(), RS_E2: _block()})
    st = resolve_apoe(df, registry=REG)
    assert st.status == DETERMINED and st.genotype == "E3/E3"
    assert not st.is_e4_carrier


def test_e2_call_resolves() -> None:
    df = _df({RS_E4: _block(), RS_E2: _explicit("CT", 1)})
    st = resolve_apoe(df, registry=REG)
    assert st.genotype == "E2/E3"


def test_missing_site_preserves_unresolved() -> None:
    """A single site must never be enough. This is the failure economics had:
    it read rs429358 alone and booked an e4 carrier."""
    df = _df({RS_E4: _explicit("CT", 1)})
    st = resolve_apoe(df, registry=REG)
    assert st.status == UNRESOLVED
    assert not st.is_e4_carrier
    assert not st.may_assert_absence
    assert RS_E2 in (st.reason or "")


def test_low_coverage_preserves_unresolved() -> None:
    df = _df({RS_E4: _explicit("CT", 1), RS_E2: _block(depth=2)})
    st = resolve_apoe(df, registry=REG)
    assert st.status == UNRESOLVED


def test_incompatible_allele_counts_refuse_rather_than_guess() -> None:
    """C/C at rs429358 with a T at rs7412 cannot form a diplotype."""
    df = _df({RS_E4: _explicit("CC", 2), RS_E2: _explicit("CT", 1)})
    st = resolve_apoe(df, registry=REG)
    assert st.status == UNRESOLVED
    assert "incompatible" in (st.reason or "")


def test_unresolved_is_neither_carrier_nor_cleared() -> None:
    st = determine_apoe_state(
        resolve_locus(_df({}), RS_E4, registry=REG),
        resolve_locus(_df({}), RS_E2, registry=REG))
    assert st.status == UNRESOLVED
    assert st.is_e4_carrier is False
    assert st.may_assert_absence is False


def test_state_is_serialisable_for_payloads() -> None:
    df = _df({RS_E4: _explicit("CT", 1), RS_E2: _block()})
    d = resolve_apoe(df, registry=REG).as_dict()
    assert d["status"] == DETERMINED and d["genotype"] == "E3/E4"
    assert RS_E2 in d["basis"]
