# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-794: the ACE I/D breakpoint caller and the one-base indel fraction estimates (GJB2 35delG, NOD2 1007fs, MMP1 1G/2G) read their own build's coordinates, and nothing at all on a build whose coordinates they lack.

They read GRCh38 coordinates and never checked the alignment's build, so on a GRCh37 alignment the ACE breakpoints were another locus: every read that passed it whole counted as a spanning read, and the caller printed D/D for everyone. Now an alignment whose build cannot be read is
not assessed, with the reason, and a GRCh37 alignment is read at the lifted positions (`data/grch37_positions.json`, built by `tools/builders/build_grch37_estimate_loci.py`; the flanks equal on both assemblies). The stand-in fails the test if it is asked anything on a build the caller refuses.
"""
from __future__ import annotations

import pytest


class _Src:
    def __init__(self, build: str, strict: bool):
        self.build, self.asked, self.strict = build, [], strict

    def __getattr__(self, name):
        if name.startswith("__"):
            raise AttributeError(name)

        def ask(*a, **k):
            self.asked.append((name, *a))
            if self.strict:
                raise AssertionError(f"an alignment of build {self.build} was asked {name}{a}")
            raise OSError("stand-in: no reads")
        return ask


@pytest.mark.parametrize("build", ["unknown"])
def test_ace_is_not_assessed_on_a_build_it_has_no_coordinates_for(build):
    from core import ace_alu
    src = _Src(build, strict=True)
    r = ace_alu.estimate(src)
    assert r["state"] == "not_assessable" and r["call"] == "no call" and "most_likely" not in r and "posterior" not in r
    assert "could not be read" in r["reason"] and src.asked == []


def test_ace_on_grch38_still_reaches_the_alignment():
    from core import ace_alu
    src = _Src("grch38", strict=False)
    assert ace_alu.estimate(src)["state"] == "not_assessable" and src.asked          # the stand-in has no reads, but it was asked


@pytest.mark.parametrize("rsid", ["rs80338939", "rs2066847", "rs1799750"])
@pytest.mark.parametrize("build", ["unknown"])
def test_the_one_base_indel_fractions_are_not_assessed_on_another_build(rsid, build):
    from core.indel_no_call_estimates import ESTIMATED_ROWS, _fraction_estimate
    src = _Src(build, strict=True)
    r = _fraction_estimate(src, ESTIMATED_ROWS[rsid])
    assert r["state"] == "not_assessable" and "posterior" not in r and src.asked == [], (rsid, r)
    assert ESTIMATED_ROWS[rsid]["label"] in r["reason"]


def test_the_attached_rows_on_an_unreadable_build_carry_the_reason_not_a_genotype():
    from core.indel_no_call_estimates import attach_estimates_to_no_calls
    rows = [{"rsid": "rs1799752", "call_state": "no_call"}, {"rsid": "rs80338939", "call_state": "no_call"}]
    src = _Src("unknown", strict=True)
    assert attach_estimates_to_no_calls(rows, src) == 2 and src.asked == []
    for r in rows:
        e = r["read_estimate"]
        assert e["state"] == "not_assessable" and "could not be read" in e["reason"] and "posterior" not in e


def test_the_lifted_table_holds_the_ace_junctions_and_the_three_indel_rows():
    from core import grch37_positions as G37
    assert G37.ace_junctions() == {"chrom": "17", "right": 61_565_891, "left": 61_565_904}       # 13 bases apart, as on GRCh38 (63,488,530 and 63,488,543)
    assert G37.ace_junctions()["left"] - G37.ace_junctions()["right"] == 13
    got = {k: (v["chrom"], v["pos"], v["ref"], v["alt"]) for k, v in {k: G37.indel_estimate(k) for k in ("GJB2 35delG", "NOD2 1007fs", "MMP1 1G/2G")}.items()}
    assert got == {"GJB2 35delG": ("13", 20_763_685, "AC", "A"), "NOD2 1007fs": ("16", 50_763_778, "G", "GC"), "MMP1 1G/2G": ("11", 102_670_495, "TC", "T")}


def test_a_grch37_alignment_is_asked_at_the_grch37_ace_junctions_never_the_grch38_ones():
    from core import ace_alu
    src = _Src("grch37", strict=False)
    ace_alu.estimate(src)
    asked = [a for a in src.asked if a[0] in ("reads", "read_count")]
    assert asked and all(61_565_000 < x < 61_566_999 or x > 61_000_000 for a in asked for x in a[2:3] if isinstance(x, int)), asked
    assert not any(63_488_000 < x < 63_489_999 for a in src.asked for x in a[1:] if isinstance(x, int)), src.asked


def test_a_grch37_alignment_is_asked_at_the_lifted_indel_positions():
    from core.indel_no_call_estimates import ESTIMATED_ROWS, _fraction_estimate
    src = _Src("grch37", strict=False)
    with pytest.raises(OSError):                    # the stand-in has no reads; what matters is where it was asked
        _fraction_estimate(src, ESTIMATED_ROWS["rs2066847"])
    flat = [x for a in src.asked for x in a[1:] if isinstance(x, int)]
    assert 50_763_778 in flat and 50_729_867 not in flat, src.asked


_HG002 = {"grch37": __import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal/inputs/HG002.slice.grch37.bam", "grch38": __import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal/inputs38/HG002.slice.grch38.bam"}


def test_hg002_gives_the_same_ace_and_gjb2_reads_on_both_builds():
    """One public person (GIAB HG002), two alignments of the same reads, one per build: the ACE junction counts (17 spanning reads, no clips) and the GJB2 35delG read fraction (0 of 31) agree. Skipped where the public slices are not on this machine.

    NOT COVERED HERE: NOD2 1007fs and MMP1 1G/2G. The GRCh37 slice of this rehearsal holds no reads at their GRCh37 positions (it was cut at other loci), so an agreement there is not measured; their lifted positions are checked by the equal 80-base flanks the builder requires."""
    import os
    if not all(os.path.exists(p) for p in _HG002.values()):
        pytest.skip("the public HG002 slices are not on this machine")
    from core import ace_alu
    from core import grch37_positions as G37
    from core.indel_no_call_estimates import ESTIMATED_ROWS, _fraction_estimate
    from core.reads import ReadSource
    j = G37.ace_junctions()
    counts, gjb2 = {}, {}
    for b, path in _HG002.items():
        src = ReadSource(path)
        assert src.build == b
        right, left = (j["right"], j["left"]) if b == "grch37" else (ace_alu.RIGHT_JUNCTION, ace_alu.LEFT_JUNCTION)
        counts[b] = ace_alu.read_counts(src, right, left)
        gjb2[b] = _fraction_estimate(src, ESTIMATED_ROWS["rs80338939"])
    assert counts["grch37"] == counts["grch38"] and counts["grch38"]["span"] == 17 and counts["grch38"]["left_clips"] == counts["grch38"]["right_clips"] == 0
    x, y = gjb2["grch37"], gjb2["grch38"]
    assert x["state"] == y["state"] == "estimated" and (x["reads_with_event"], x["depth"]) == (y["reads_with_event"], y["depth"]) == (0, 31)
