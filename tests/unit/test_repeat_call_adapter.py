# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The canonical repeat call, and the per-locus rules that interpret it.

Two failure classes are guarded here.

STATUS/COUNT COHERENCE. A status that implies a measurement may not be
recorded without one, and a status that measured nothing may not carry a
count. Collapsing "the caller found a normal allele" into "the caller was
never run" is the whole reason this representation exists.

BORROWED THRESHOLDS. There is no general repeat rule. HTT has four bands;
AR has a documented no-consensus gap at exactly 35 that no generic scheme
would reproduce; FMR1's full mutation involves methylation a count does not
measure. A locus with no researched rule returns INDETERMINATE rather than a
neighbor's boundary -- a borrowed threshold looks authoritative and is not.
"""

import pytest

from core.repeat_calls import (REPEAT_RULES, REPEAT_RULES_NOT_YET_SOURCED,
                               RepeatCall, RepeatCategory as C,
                               RepeatCallStatus as S, categorize)


# ── status semantics ──────────────────────────────────────────────────────

def test_only_a_confident_direct_call_supports_a_negative():
    supporting = [s for s in S if s.supports_negative_claim]
    assert supporting == [S.DIRECT_REPEAT_CALL]


def test_outside_caller_range_is_not_a_negative():
    """It is definitionally an under-estimate -- the expansion exceeded what
    the reads can span -- so reading it as absence inverts its meaning."""
    assert not S.OUTSIDE_CALLER_RANGE.supports_negative_claim
    assert S.OUTSIDE_CALLER_RANGE.carries_a_count


def test_a_proxy_never_carries_a_count():
    assert not S.PROXY_ONLY.carries_a_count
    assert not S.PROXY_ONLY.supports_negative_claim


def test_no_specialized_call_is_the_pipeline_default_and_claims_nothing():
    assert not S.NO_SPECIALIZED_CALL.carries_a_count
    assert not S.NO_SPECIALIZED_CALL.supports_negative_claim


# ── representation guards ─────────────────────────────────────────────────

def test_a_measuring_status_must_carry_its_measurement():
    with pytest.raises(ValueError, match="may not be recorded without"):
        RepeatCall("HTT", "HTT", S.DIRECT_REPEAT_CALL)


def test_a_non_measuring_status_may_not_carry_a_count():
    with pytest.raises(ValueError, match="did not measure one"):
        RepeatCall("HTT", "HTT", S.NO_SPECIALIZED_CALL,
                   allele_1_repeat_count=18)


def test_a_category_requires_something_to_categorise():
    with pytest.raises(ValueError, match="no count to categorize"):
        RepeatCall("HTT", "HTT", S.PROXY_ONLY,
                   pathogenicity_category=C.NORMAL)


def test_the_longer_allele_drives_interpretation():
    r = RepeatCall("HTT", "HTT", S.DIRECT_REPEAT_CALL,
                   allele_1_repeat_count=18, allele_2_repeat_count=42,
                   pathogenicity_category=C.PATHOGENIC)
    assert r.longer_allele == 42
    assert not r.may_state_no_expansion


def test_no_expansion_needs_both_a_confident_call_and_a_normal_category():
    confident_normal = RepeatCall(
        "HTT", "HTT", S.DIRECT_REPEAT_CALL, allele_1_repeat_count=18,
        allele_2_repeat_count=20, pathogenicity_category=C.NORMAL)
    low_conf_normal = RepeatCall(
        "HTT", "HTT", S.DIRECT_REPEAT_CALL_LOW_CONFIDENCE,
        allele_1_repeat_count=18, pathogenicity_category=C.NORMAL)
    assert confident_normal.may_state_no_expansion
    assert not low_conf_normal.may_state_no_expansion


def test_interruptions_absent_means_not_assessed_not_none_found():
    """ATXN2 CAA and FMR1 AGG both stabilize transmission, so the two
    answers are different and the default must be the humbler one."""
    r = RepeatCall("HTT", "HTT", S.NO_SPECIALIZED_CALL)
    assert r.repeat_interruptions is None


# ── HTT bands, from GeneReviews NBK1305 ───────────────────────────────────

@pytest.mark.parametrize("count,expected", [
    (10, C.NORMAL), (26, C.NORMAL),
    (27, C.INTERMEDIATE), (35, C.INTERMEDIATE),
    (36, C.REDUCED_PENETRANCE), (39, C.REDUCED_PENETRANCE),
    (40, C.PATHOGENIC), (85, C.PATHOGENIC),
])
def test_htt_boundaries(count, expected):
    assert categorize("HTT", count)[0] is expected


def test_the_htt_intermediate_band_is_reproductive_not_personal():
    """27-35 does not cause HD in the carrier. Reporting it as personal risk
    would be a false positive on the most serious locus in the panel."""
    assert "REPRODUCTIVE" in REPEAT_RULES["HTT"].caveat


# ── AR bands, from GeneReviews SBMA ───────────────────────────────────────

@pytest.mark.parametrize("count,expected", [
    (20, C.NORMAL), (34, C.NORMAL),
    (35, C.NO_CONSENSUS),
    (36, C.REDUCED_PENETRANCE), (37, C.REDUCED_PENETRANCE),
    (38, C.PATHOGENIC), (50, C.PATHOGENIC),
])
def test_ar_boundaries(count, expected):
    assert categorize("AR", count)[0] is expected


def test_ar_35_is_its_own_category_not_a_rounded_neighbour():
    """A documented no-consensus gap. Rounding it to 34 or 36 would invent
    an answer the literature explicitly declines to give."""
    assert categorize("AR", 35)[0] is C.NO_CONSENSUS
    assert categorize("AR", 34)[0] is C.NORMAL
    assert categorize("AR", 36)[0] is C.REDUCED_PENETRANCE


def test_ar_is_x_linked_and_says_why_that_matters():
    rule = REPEAT_RULES["AR"]
    assert rule.inheritance == "XL"
    assert "female" in rule.caveat.lower()


# ── unsourced loci ────────────────────────────────────────────────────────

@pytest.mark.parametrize("gene", sorted(REPEAT_RULES_NOT_YET_SOURCED))
def test_an_unsourced_locus_is_indeterminate_not_borrowed(gene):
    cat, why = categorize(gene, 200)
    assert cat is C.INDETERMINATE
    assert "NO SOURCED RULE" in why


def test_an_unknown_locus_is_also_indeterminate():
    assert categorize("NOT_A_GENE", 50)[0] is C.INDETERMINATE


def test_every_sourced_rule_names_its_source():
    """Two tiers since decision D-040 (tools/builders/build_repeat_rules.py): a primary source read directly (GeneReviews, or a peer-reviewed paper named by its PMID: HOXD13, E-176; HTT and AR are written here), or,
    where none could be, STRchive at a Definitive or Moderate grade, named with its paper's DOI."""
    for gene, rule in REPEAT_RULES.items():
        assert len(rule.source) > 80, gene
        if rule.tier == "strchive":
            assert rule.source.startswith("STRchive") and "10.1186/s13073-025-01454-4" in rule.source, gene
        else:
            assert ("GeneReviews" in rule.source or "PMID " in rule.source) and "read directly" in rule.source, gene
        assert "Last Update: Last" not in rule.source, gene                          # the date label is printed once
    assert {g for g, r in REPEAT_RULES.items() if r.tier == "strchive"} and {"HTT", "AR"} <= set(REPEAT_RULES)


def test_the_two_sourced_loci_do_not_share_boundaries():
    """Anti-vacuity for the whole design: if HTT and AR agreed everywhere,
    a single generic threshold would have sufficed and this module would be
    over-engineering. They disagree at 35, 36 and 38."""
    differing = [n for n in range(25, 45)
                 if categorize("HTT", n)[0] is not categorize("AR", n)[0]]
    assert len(differing) >= 5


# ── FMR1 capability may not be upgraded by documentation alone ───────────
def test_fmr1_cannot_be_declared_ready_while_it_is_an_uncalled_locus():
    """A capability claim in a doc must agree with the code's declaration.

    `REPRODUCTIVE-SCAN.md` row 2 carried FMR1 premutation as "READY
    (structure)" while `core/capability_matrix.py` recorded the repeat
    adapter as "DESIGNED, not wired" and FMR1 as returning INDETERMINATE,
    and `interpret/sections.py` listed FMR1 among the loci declared
    UNCALLED. One module refused the claim and another made it.

    This couples the two so the doc cannot drift back on its own: FMR1 may
    be called READY only once it is no longer declared uncalled in code.
    Wiring a caller and populating the threshold bands is what should
    unlock the doc change -- not an edit to the doc.

    Note the limitation is not only spanning. `core/repeat_calls.py` records
    that full-mutation status involves methylation, which a repeat count
    does not measure, so even a perfect count would not close this row.
    """
    import pathlib

    from interpret.sections import DECLARED_UNCALLED_REPEAT_LOCI

    root = pathlib.Path(__file__).resolve().parents[2]
    scan = (root / "docs" / "evidence" / "opportunities"
            / "REPRODUCTIVE-SCAN.md").read_text(encoding="utf-8")

    fmr1_uncalled = "FMR1" in DECLARED_UNCALLED_REPEAT_LOCI
    assert fmr1_uncalled, (
        "FMR1 left DECLARED_UNCALLED_REPEAT_LOCI. If a repeat caller was "
        "wired and FMR1 threshold bands populated from primary sources, "
        "update this test and the scan together -- deliberately, not "
        "incidentally.")

    # ONLY THE RANKED STATUS TABLE CARRIES A CLAIM. Its rows are numbered
    # ("| 2 | ..."). The audit table further down quotes the superseded
    # wording in its "current claim" column on purpose, and matching that
    # would make the guard fire on the very correction it is protecting.
    import re as _re
    fmr1_rows = [ln for ln in scan.split("\n")
                 if "FMR1" in ln and _re.match(r"\s*\|\s*\d+\s*\|", ln)]
    assert fmr1_rows, "the numbered FMR1 status row vanished from the scan"
    for row in fmr1_rows:
        # A HISTORICAL MENTION IS NOT A CLAIM. The corrected row records
        # "was READY (structure)" on purpose, so that the change is legible
        # rather than silent. Only an unqualified occurrence is a live
        # claim, so the qualified one is stripped before checking.
        live = row.replace("was READY (structure)", "")
        assert "READY (structure)" not in live, (
            "FMR1 is declared an uncalled locus in code but claimed READY "
            f"in the scan: {row[:160]}")
        assert "BLOCKED (analytic validity)" in row

    # and the corrected status must actually be present
    assert "BLOCKED (analytic validity)" in scan
    # the methylation limitation is the one that survives better sequencing
    assert "methylation" in scan
