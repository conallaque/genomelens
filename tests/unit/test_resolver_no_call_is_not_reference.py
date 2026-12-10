# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A record the caller could not call is not a homozygous-reference result.

THE ROOT CAUSE, and the file already half knew it. `core/locus_resolution`
holds two answers to "is this string a genotype?": `_GT_SENTINELS` near
`allele_string` rejects `NN`, `00`, `0` and `---`, and `_clean_gt` -- the
one on `resolve_locus`'s hot path -- had its own shorter list,
`("", "NAN", "NONE", "--")`. The weaker answer guarded the canonical
resolver.

`resolve_locus` then classifies any surviving string as EXPLICIT_HOM_REF
unless something upgrades it, so a sentinel became an explicit
homozygous-reference OBSERVATION.

WHAT THAT DID AT APOE. `resolve_apoe` passes `build=None`, the registry
lookup returns no reference base, and `len(set("NN")) == 1`, so both loci
resolved EXPLICIT_HOM_REF. `determine_apoe_state` short-circuits on
`is_hom_ref` and returns 0 copies. Measured: rs429358 and rs7412 both
spelled `NN` returned **status DETERMINED, genotype E3/E3, e4_count 0**,
with basis "explicit variant record" -- the neutral Alzheimer's genotype,
on a genome where APOE was never called, citing a record for it.

An allowlist replaces the denylist, because the denylist has been wrong
three times in this one file and the next sentinel is not knowable.
"""
from __future__ import annotations

import pandas as pd
import pytest

from core import apoe_state as ap
from core.locus_resolution import (EXPLICIT_ALT, EXPLICIT_HOM_REF,
                                   NO_CALL, _HOM_REF_STATES, resolve_locus)

RSID = ap.RS_E4

#: Spellings that reached EXPLICIT_HOM_REF before this fix.
SENTINELS = ("NN", "00", "0", "??", "NA", "AN", "---", "N/A", "..")

#: Spelled by pandas rather than by a caller. These mean "no value in this
#: cell", not "the caller declined", so they legitimately fall through to
#: the reference-block and mask routes instead of terminating as an
#: explicit no-call. Held separately so the distinction is deliberate.
EMPTY_CELL = ("nan", "NaN", "None", "")

#: Indel shorthand a genotyping array really emits for the ACE I/D locus.
#: These are CALLS -- not countable by base letter, which is
#: `allele_dose`'s concern, but calls -- and an allowlist that refused
#: them would turn real indel genotypes into silence.
INDEL_SHORTHAND = ("II", "ID", "DD", "DI")


def _row(**fields) -> pd.DataFrame:
    df = pd.DataFrame({k: [v] for k, v in fields.items()}, index=[RSID])
    df.attrs["build"] = "grch38"
    return df


# ── the sentinel is not an observation ─────────────────────────────────────
@pytest.mark.parametrize("spelling", SENTINELS)
def test_a_sentinel_is_never_a_hom_ref_observation(spelling):
    o = resolve_locus(_row(genotype=spelling), RSID)
    assert o.state not in _HOM_REF_STATES, (
        f"{spelling!r} resolved to {o.state}, which asserts the reference "
        f"allele on a position that was never called")
    assert not o.is_hom_ref
    assert o.genotype is None, "an unreadable string must not be passed on"


@pytest.mark.parametrize("spelling", SENTINELS)
def test_a_sentinel_does_not_fall_through_to_a_block_or_mask(spelling):
    """The back door. An explicit no-call must not be back-filled.

    A reference block says "no variant was CALLED in this span". An `NN`
    record says "the caller reached this position and failed". Letting the
    first overwrite the second would re-enter the same defect by another
    route.
    """
    for extra in ({}, {"alt_dosage": 0}, {"depth": 30}, {"source": "gvcf"}):
        o = resolve_locus(_row(genotype=spelling, **extra), RSID)
        assert o.state == NO_CALL, (
            f"{spelling!r} with {extra} resolved to {o.state}")
        assert o.basis and "not a call" in o.basis


@pytest.mark.parametrize("spelling", EMPTY_CELL)
def test_an_empty_cell_is_absence_of_a_record_not_a_refusal(spelling):
    """A different thing, and it must stay a different thing.

    `nan` is pandas saying the cell is empty; the caller never wrote
    anything. That may legitimately be back-filled from a reference block,
    which an explicit `NN` may not. What both must never be is hom-ref
    asserted from the string itself.
    """
    o = resolve_locus(_row(genotype=spelling), RSID)
    assert o.state not in _HOM_REF_STATES
    assert o.genotype is None


# ── real calls still resolve ───────────────────────────────────────────────
def test_a_real_genotype_still_resolves():
    """Without this the resolver is satisfiable by refusing everything."""
    assert resolve_locus(_row(genotype="CT"), RSID).state == EXPLICIT_ALT
    o = resolve_locus(_row(genotype="TT"), RSID)
    assert o.state == EXPLICIT_HOM_REF and o.is_hom_ref, (
        "a genuine homozygous-reference call must still be one")


@pytest.mark.parametrize("spelling", INDEL_SHORTHAND)
def test_indel_shorthand_survives_the_allowlist(spelling):
    o = resolve_locus(_row(genotype=spelling), RSID)
    assert o.genotype == spelling, (
        f"{spelling!r} is a real array call for an I/D locus and was lost")
    assert o.state != NO_CALL


def test_a_dosage_is_still_evidence_when_the_string_is_not():
    """The false-negative direction, which is the expensive one.

    A caller that emitted `alt_dosage=1` has stated an alternate allele is
    present. Discarding the whole record because its allele string is
    unreadable would throw that away. The string is dropped; the count is
    kept.
    """
    o = resolve_locus(_row(genotype="NN", alt_dosage=1), RSID)
    assert o.state == EXPLICIT_ALT
    assert o.dosage == 1
    assert o.genotype is None, "the unreadable string must not be reported"


def test_a_zero_dosage_does_not_rescue_a_sentinel():
    """`alt_dosage=0` beside an unreadable string is not a negative result.

    It is the caller declining twice. Reading it as hom-ref is the same
    error in a different field.
    """
    o = resolve_locus(_row(genotype="NN", alt_dosage=0), RSID)
    assert o.state == NO_CALL and not o.is_hom_ref


# ── the APOE consequence ───────────────────────────────────────────────────
@pytest.mark.parametrize("spelling", ("NN", "00", "??", "NA"))
def test_apoe_does_not_report_e3_e3_on_an_uncalled_genome(spelling):
    df = pd.DataFrame({"genotype": [spelling, spelling]},
                      index=[ap.RS_E4, ap.RS_E2])
    df.attrs["build"] = "grch38"
    st = ap.resolve_apoe(df)
    assert st.status == ap.UNRESOLVED, (
        f"{spelling!r} at both APOE loci reported {st.status} "
        f"{st.genotype} -- the neutral genotype, from no data")
    assert st.genotype is None
    assert st.e4_count == 0 and not st.is_e4_carrier


def test_apoe_still_resolves_a_real_diplotype():
    df = pd.DataFrame({"genotype": ["CT", "CT"]},
                      index=[ap.RS_E4, ap.RS_E2])
    df.attrs["build"] = "grch38"
    st = ap.resolve_apoe(df)
    assert st.status == ap.DETERMINED and st.genotype == "E2/E4"


def test_apoe_still_reports_a_genuine_hom_ref_as_e3_e3():
    """E3/E3 from MEASURED reference alleles is a real, correct answer.

    The fix must remove the unearned E3/E3, not the earned one.
    """
    df = pd.DataFrame({"genotype": ["TT", "CC"]},
                      index=[ap.RS_E4, ap.RS_E2])
    df.attrs["build"] = "grch38"
    st = ap.resolve_apoe(df)
    assert st.status == ap.DETERMINED and st.genotype == "E3/E3"


# ── the two sentinel lists are now one ─────────────────────────────────────
def test_the_hot_path_is_at_least_as_strict_as_the_display_path():
    """`allele_string` rejected NN while `resolve_locus` accepted it.

    One file, two answers, and the weaker one on the path that matters.
    """
    from core.locus_resolution import _GT_SENTINELS, _clean_gt
    for s in _GT_SENTINELS:
        assert _clean_gt(s) is None, (
            f"{s!r} is a sentinel to `allele_string` and a genotype to "
            f"`resolve_locus`")


# ── the second line, now that the first line holds ─────────────────────────
#
# FIXING THE ROOT CAUSE MADE TWO DOWNSTREAM GUARDS UNREACHABLE FROM
# PRODUCTION, and the mutation gate said so by reporting both as
# survivors: `core/apoe_state._count`'s non-ACGT check and
# `wellness/metal_oxidative._dose`'s, because `resolve_locus` no longer
# hands either of them a sentinel to refuse.
#
# The two turned out to differ, and the difference is worth stating.
# `determine_apoe_state` takes `LocusObservation`s a caller may build by
# hand, so its guard IS still reachable and is exercised below --
# retargeting the mutation there kills it. `metal_oxidative._dose` takes a
# frame and resolves through `_gt`, so nothing can reach its check at all;
# that one is now listed in the gate's UNREACHABLE GUARDS section, kept in
# the code as second-line defense and counted as protection by nothing.
#
# Deleting a correct guard to make the board green would have been the
# wrong trade, and so would suppressing the survivor.


@pytest.mark.parametrize("spelling", ("NN", "00", "??", "NA", "..", "DD"))
def test_determine_apoe_state_refuses_a_sentinel_handed_to_it_directly(
        spelling):
    from core.locus_resolution import LocusObservation

    def obs(rsid):
        return LocusObservation(rsid=rsid, state=EXPLICIT_ALT,
                                genotype=spelling, build="grch38",
                                basis="hand-built for this test")

    st = ap.determine_apoe_state(obs(ap.RS_E4), obs(ap.RS_E2))
    assert st.status == ap.UNRESOLVED, (
        f"a caller passing {spelling!r} straight in got {st.genotype}")


def test_determine_apoe_state_still_counts_a_real_string_handed_to_it():
    from core.locus_resolution import LocusObservation

    def obs(rsid):
        return LocusObservation(rsid=rsid, state=EXPLICIT_ALT, genotype="CT",
                                build="grch38", basis="hand-built")

    st = ap.determine_apoe_state(obs(ap.RS_E4), obs(ap.RS_E2))
    assert st.status == ap.DETERMINED and st.genotype == "E2/E4"


@pytest.mark.parametrize("spelling", ("NN", "00", "??", "..", "NA"))
def test_metal_oxidative_dose_refuses_a_sentinel(spelling):
    """Asserts the BEHAVIOR, and cannot reach the guard that used to
    provide it.

    `_dose` reads through `_gt` -> `resolve_locus`, so the sentinel is
    gone before its own non-ACGT check runs. Mutating that check leaves
    this green, which the mutation gate now records under UNREACHABLE
    GUARDS rather than as a survivor. The test is still worth having: it
    pins the outcome a caller depends on, whichever layer delivers it.
    """
    import pandas as pd

    from wellness.metal_oxidative import _dose
    frame = pd.DataFrame({"genotype": [spelling]},
                         index=pd.Index(["rs1800562"], name="rsid"))
    frame.attrs["build"] = "grch38"
    assert _dose(frame, "rs1800562", "A") is None, (
        f"{spelling!r} was scored a dose")
