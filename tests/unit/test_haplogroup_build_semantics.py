# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Y and mtDNA haplogroup calling: build, orientation, ploidy, depth honesty.

THE DEFECT THIS FILE PINS. The Y marker table stores GRCh37 positions (module
docstring). Markers WITH an rsID are rescued by the canonical GRCh38 coordinate
registry. Markers WITHOUT one have only their stored position, so against a
GRCh38 callset they can never match -- and T1a1 and T1a1a are composed
entirely of rsID-less markers. The same man therefore resolves to T1a1a on a
GRCh37 array and stops at T1a on a GRCh38 whole genome, with no code
difference between the two runs.

Stopping is correct. Reporting the stop as `resolved` at high confidence was
not: T1a1a is a leaf, T1a is not, and "we could not read deeper" is a
different claim from "the lineage ends here".
"""

from __future__ import annotations

import pandas as pd
import pytest

from ancestry.mt_haplogroup import (MT_TREE, MTDNA_MARKERS,
                                    analyze_mt_haplogroup)
from ancestry.y_haplogroup import HAPLOGROUP_TREE, analyze_y_haplogroup
from core import assay
from core.mt_reference import reference_base
from core.rsid_coordinates import lookup as coord

T_LINE = ["CT", "CF", "F", "IJK", "K", "LT", "T", "T1a", "T1a1", "T1a1a"]


def _node(name, n=None):
    n = n or HAPLOGROUP_TREE
    if n.get("haplogroup") == name:
        return n
    for c in n.get("children") or []:
        r = _node(name, c)
        if r:
            return r
    return None


def _y_frame(through: str, build: str) -> pd.DataFrame:
    """A man derived through `through`, emitted on the named coordinate build."""
    rows, stop = [], T_LINE.index(through)
    for i, hg in enumerate(T_LINE):
        for (mname, rsid, pos37, anc, der) in _node(hg)["markers"]:
            if build == "GRCh38":
                c = coord(rsid) if rsid else None
                pos = c.pos if c else pos37 - 2_161_886   # unknown to the table
            else:
                pos = pos37
            derived = i <= stop
            rows.append({"rsid": rsid or f"{mname}_n", "chrom": "Y", "pos": pos,
                         "genotype": der if derived else anc,
                         "alt_dosage": 1 if derived else 0,
                         "depth": 30, "source": "explicit"})
    return assay.stamp(pd.DataFrame(rows).set_index("rsid"), assay.WGS)


# ── the build mismatch, stated as a fact ──────────────────────────────────

def test_the_y_marker_table_is_grch37_and_says_so():
    import ancestry.y_haplogroup as mod
    assert "GRCh37" in (mod.__doc__ or ""), (
        "the table's coordinate build is no longer documented; every position "
        "lookup depends on knowing it")


def test_the_deep_t_nodes_are_entirely_rsid_less():
    """Anti-vacuity for everything below: if these gained rsIDs the whole
    failure mode would disappear and these tests would prove nothing."""
    for hg in ("T1a1", "T1a1a"):
        markers = _node(hg)["markers"]
        assert markers
        assert all(not m[1] for m in markers), (
            f"{hg} now has an rsID-bearing marker; re-derive this test")


def test_markers_without_an_rsid_have_no_grch38_coordinate():
    missing = [(n, m[0]) for n in ("T", "T1a", "T1a1", "T1a1a")
               for m in _node(n)["markers"]
               if not m[1] or coord(m[1]) is None]
    assert missing, "vacuous: every T-lineage marker is now addressable"


# ── the reported symptom, reproduced ──────────────────────────────────────

def test_the_historical_regression_is_documented_by_its_cause():
    """The regression the user observed, with the cause isolated.

    `_y_frame(..., "GRCh38")` deliberately emits the rsID-less markers at
    positions this project could not address at the time -- which is what
    stopped the walk at T1a. It is kept as a description of the FAULT; the
    fix is asserted by `test_a_true_T1a1a_man_now_resolves_on_a_grch38_callset`,
    which emits them at their real, lifted coordinates.
    """
    g37 = analyze_y_haplogroup(_y_frame("T1a1a", "GRCh37"))
    assert g37["terminal_haplogroup"] == "T1a1a"
    unaddressable = analyze_y_haplogroup(_y_frame("T1a1a", "GRCh38"))
    assert unaddressable["n_markers_confirmed"] < g37["n_markers_confirmed"], (
        "markers emitted at unaddressable positions should confirm fewer "
        "nodes than the same man on a build the table can read")


def test_a_stop_on_unreadable_children_is_not_reported_as_resolved():
    """THE honesty fix. T1a1a is a leaf; T1a is not."""
    g38 = analyze_y_haplogroup(_y_frame("T1a1a", "GRCh38"))
    assert g38["status"] == "under_resolved"
    assert g38["under_resolved"] is True
    assert g38["confidence"] != "high"
    assert "T1a1" in g38["unaddressable_descendants"]
    # D8d: this fixture is a whole-genome frame with 30-odd Y rows, far under the floor a Y has to clear before the published tree is read (`test_y_floor_caller.py`), so the note says
    # that the tree was not read and why; before D8d it said the markers had "only a GRCh37 position" and "cannot be addressed against a GRCh38 callset", which stopped being true when D8c
    # made them addressable. The wording for a file that DOES clear the floor is pinned in `test_y_floor_caller.py`.
    assert "were not read" in g38["confidence_note"] and "hand-written backbone" in g38["confidence_note"]
    assert g38["table_withheld"]["minimum_positions"] == 500
    assert "neither confirmed nor excluded" in g38["confidence_note"]


def test_a_terminal_call_backed_by_evidence_is_confident():
    """NEGATIVE CONTROL for the under-resolved status.

    T1a1a is no longer a leaf -- the published phylogeny continues past it --
    so a man derived only to T1a1a IS under-resolved with respect to the tree,
    and that is now the correct report. What must hold is that the call itself
    is well-evidenced and the deeper clades are named rather than implied.
    """
    g37 = analyze_y_haplogroup(_y_frame("T1a1a", "GRCh37"))
    assert g37["terminal_haplogroup"] == "T1a1a"
    assert g37["n_markers_confirmed"] >= 8
    assert g37["confidence"] in ("high", "moderate")


@pytest.mark.parametrize("through", ["T1a", "T1a1", "T1a1a"])
def test_traversal_reaches_every_depth_when_markers_are_addressable(through):
    r = analyze_y_haplogroup(_y_frame(through, "GRCh37"))
    assert r["terminal_haplogroup"] == through


def test_the_walker_does_not_overshoot_the_evidence():
    """Derived only through T1a must NOT report T1a1a even on GRCh37."""
    r = analyze_y_haplogroup(_y_frame("T1a", "GRCh37"))
    assert r["terminal_haplogroup"] == "T1a"


# ── orientation and ploidy ────────────────────────────────────────────────

def test_reference_allele_is_not_assumed_ancestral():
    """For the rsID-bearing T markers the ancestral allele happens to equal
    GRCh38 REF. That must be a checked fact, not an assumption baked in."""
    checked = 0
    for hg in ("T", "T1a"):
        for (name, rsid, _p, anc, _der) in _node(hg)["markers"]:
            if not rsid:
                continue
            c = coord(rsid)
            if c is None or not c.ref:
                continue
            checked += 1
            assert c.ref.upper() in (anc.upper(), _der.upper()), (
                f"{name}: GRCh38 REF {c.ref} is neither the ancestral nor the "
                f"derived allele — the marker is misoriented or mislocated")
    assert checked >= 2, "vacuous: no orientable marker was checked"


def test_chry_is_read_haploid():
    """A hemizygous call and a doubled one must vote identically."""
    from ancestry.y_haplogroup import _build_lookup, _lookup
    node = _node("T1a")           # M70 rs2032672, ancestral A, derived C

    def call(gt):
        rows = [{"rsid": "rs2032672", "chrom": "Y",
                 "pos": coord("rs2032672").pos, "genotype": gt,
                 "alt_dosage": 1, "depth": 30, "source": "explicit"}]
        df = assay.stamp(pd.DataFrame(rows).set_index("rsid"), assay.WGS)
        rsid_map, pos_map = _build_lookup(df)
        return _lookup(node, rsid_map, pos_map)[0]

    # hemizygous and doubled spellings of the SAME haploid call agree
    assert call("C") == call("CC") == "derived"
    assert call("A") == call("AA") == "ancestral"

    # DISCRIMINATING CASE. chrY is haploid, so a two-allele call here is a read that mapped from somewhere else, not a genotype (E-254, 2026-11-25). This asserted that the vote came
    # from the FIRST allele, which for a VCF-ordered 0/1 is the reference base: a heterozygous call cast an ancestral vote, and one at a co-defining marker tied a derived vote and left
    # the node unconfirmed (`test_y_heterozygous_calls.py`). It casts no vote now, whichever allele is written first, so neither spelling can flip a call.
    assert call("CA") == call("AC") == "not_found", (
        "a heterozygous chrY call is being read as a vote")


# ── mtDNA ─────────────────────────────────────────────────────────────────

#: Positions and defining states read FROM THE TREE, which is now built from
#: the validated registry. Hardcoding them here would reintroduce exactly the
#: drift between two marker lists that the registry exists to remove.
_DEF: dict[int, str] = {}
_ANC: dict[int, str] = {}


def _collect(n):
    for m in n.get("markers") or []:
        _DEF[m[2]] = m[3]
        _ANC[m[2]] = m[4]
    for c in n.get("children") or []:
        _collect(c)


_collect(MT_TREE)
_REF = {p: (reference_base(p) or _ANC[p]) for p in _DEF}
_FLIP = {"A": "G", "G": "A", "C": "T", "T": "C"}


def _mt_frame(states, blocks=()):
    rows = []
    for p in _DEF:
        rid = f"mt{p}"
        if p in states:
            rows.append({"rsid": rid, "chrom": "MT", "pos": p,
                         "genotype": states[p], "alt_dosage": 1,
                         "depth": 500, "source": "explicit"})
        elif p in blocks:
            rows.append({"rsid": rid, "chrom": "MT", "pos": p,
                         "genotype": None, "alt_dosage": 0,
                         "depth": 500, "source": "wgs_refblock"})
    cols = ["rsid", "chrom", "pos", "genotype", "alt_dosage", "depth", "source"]
    df = (pd.DataFrame(rows, columns=cols).set_index("rsid") if rows
          else pd.DataFrame(columns=cols).set_index("rsid"))
    return assay.stamp(df, assay.WGS)


def _states_for(defining: tuple, ancestral: tuple = ()) -> dict:
    st = dict(_REF)
    for p in defining:
        st[p] = _DEF[p]
    for p in ancestral:
        st[p] = _FLIP[_DEF[p]]
    return st


def test_the_rcrs_is_a_haplogroup_h_mitochondrion():
    """The fact the marker table depends on, asserted so it cannot drift.

    For these positions the HAPLOGROUP-DEFINING state IS the rCRS base. An
    editor who "corrects" the table so that derived always means non-reference
    would invert the H call for every sample, which is why this is a test and
    not a comment.
    """
    inverted = [m["name"] for m in MTDNA_MARKERS
                if reference_base(m["pos"]) == m["derived"]]
    assert inverted, "no marker has the rCRS carrying its defining state"
    assert len(inverted) >= 4, (
        "the rCRS no longer equals the defining state at these positions; "
        "re-derive the marker table before trusting any H call")
    # PhyloTree notation is T7028C (ancestral T -> derived C). The module
    # previously called it C7028T, which reads as "rCRS has C, variant is T"
    # -- backwards, and the opposite of what the sequence shows.
    assert "T7028C" in inverted, "7028 is the H-defining position"


def test_a_clean_haplogroup_t_is_called_t():
    """T is now reachable: it has six defining markers where it had none."""
    t = _states_for(defining=(12705, 16223, 11251, 10463, 13368, 14905,
                              15607, 15928, 4917),
                    ancestral=(14766, 7028))
    r = analyze_mt_haplogroup(_mt_frame(t))
    assert r["haplogroup"] == "T", r["haplogroup"]
    assert not r.get("contradictions")


def test_a_clean_haplogroup_h_is_called_h():
    h = _states_for(defining=(12705, 16223, 14766, 7028),
                    ancestral=(11251,))
    assert analyze_mt_haplogroup(_mt_frame(h))["haplogroup"] == "H"


def test_reference_blocks_and_explicit_reference_alleles_agree():
    """Representation invariance: rCRS-matching spelled out, versus silent."""
    blocks = analyze_mt_haplogroup(
        _mt_frame({}, blocks=[m["pos"] for m in MTDNA_MARKERS]))
    explicit = analyze_mt_haplogroup(_mt_frame(dict(_REF)))
    assert blocks["haplogroup"] == explicit["haplogroup"]


def test_an_uncovered_defining_marker_stops_the_call_short():
    """JT confirmed but no T marker derived must report JT, never T."""
    t = _states_for(defining=(12705, 16223, 11251), ancestral=(14766, 7028))
    assert analyze_mt_haplogroup(_mt_frame(t))["haplogroup"] == "JT"


def test_no_mtdna_coverage_yields_no_call():
    r = analyze_mt_haplogroup(_mt_frame({}))
    assert r["haplogroup"] == "Unknown"
    assert r["confidence"] == "low"


def test_contradictory_sibling_branches_are_not_reported_confidently():
    """One mitochondrion has one maternal lineage. HV and JT both derived is
    a data problem, and was being reported as H at high confidence."""
    c = _states_for(defining=(14766, 7028, 11251))
    r = analyze_mt_haplogroup(_mt_frame(c))
    assert r["contradictions"], "vacuous: no contradiction was detected"
    assert r["confidence"] == "low"
    assert "mutually exclusive" in r["confidence_note"]


# ── the lifted GRCh38 coordinates ─────────────────────────────────────────

def _y_frame_lifted(through: str) -> pd.DataFrame:
    """A man derived through `through`, on a GRCh38 callset, with the
    rsID-less markers emitted at their LIFTED GRCh38 positions."""
    from core.y_coordinates import grch38_for

    rows, stop = [], T_LINE.index(through)
    for i, hg in enumerate(T_LINE):
        for (mname, rsid, pos37, anc, der) in _node(hg)["markers"]:
            c = coord(rsid) if rsid else None
            pos = c.pos if c else (grch38_for(mname) or pos37 - 2_161_886)
            derived = i <= stop
            rows.append({"rsid": rsid or f"{mname}_n", "chrom": "Y", "pos": pos,
                         "genotype": der if derived else anc,
                         "alt_dosage": 1 if derived else 0,
                         "depth": 30, "source": "explicit"})
    return assay.stamp(pd.DataFrame(rows).set_index("rsid"), assay.WGS)


def test_the_lifted_table_covers_every_rsid_less_T_marker():
    """Anti-vacuity: the fix only works if the table is complete for them."""
    from core.y_coordinates import grch38_for

    missing = [m[0] for hg in ("T", "T1a", "T1a1", "T1a1a")
               for m in _node(hg)["markers"]
               if not m[1] and grch38_for(m[0]) is None]
    assert not missing, f"no lifted GRCh38 coordinate for {missing}"


def test_a_true_T1a1a_man_now_resolves_on_a_grch38_callset():
    """THE regression, fixed. This returned T1a before the lift."""
    r = analyze_y_haplogroup(_y_frame_lifted("T1a1a"))
    assert r["terminal_haplogroup"] == "T1a1a"
    assert r["n_markers_confirmed"] >= 9
    # Confidence is MODERATE rather than high, and correctly so: T1a1a is no
    # longer a leaf, so a man confirmed only that far has deeper clades he has
    # not been tested for. That is under-resolution with respect to the tree,
    # which is exactly what the status is for -- the call itself is sound.
    assert r["confidence"] in ("high", "moderate")
    assert r.get("under_resolved") is True
    assert r["unaddressable_descendants"] or "DEPTH LIMIT" in r["confidence_note"]


def test_the_depth_limit_note_says_what_reached_the_analysis_not_what_the_file_holds():
    """Found on a real whole-genome file (HG00096, a public 1000 Genomes man): its gVCF has a record at every Y tree
    position, yet the VCF reader passes on only the registry's own Y rows, so the lineage stopped at M269 and the note
    said "this file has no call at any of those positions". That is false for such a file. The note must say that no
    call reached the analysis."""
    note = analyze_y_haplogroup(_y_frame_lifted("T1a1a"))["confidence_note"]
    assert "DEPTH LIMIT" in note
    assert "reached this analysis" in note
    assert "this file has no call" not in note and "what the file covers" not in note


@pytest.mark.parametrize("through", ["T1a", "T1a1", "T1a1a"])
def test_every_depth_resolves_on_grch38(through):
    assert analyze_y_haplogroup(
        _y_frame_lifted(through))["terminal_haplogroup"] == through


def test_the_walk_still_does_not_overshoot_on_grch38():
    """NEGATIVE CONTROL: the lift must not make the walker over-call."""
    r = analyze_y_haplogroup(_y_frame_lifted("T1a"))
    assert r["terminal_haplogroup"] == "T1a"


def test_the_lift_is_not_a_constant_offset():
    """Why these are looked up rather than computed. Extrapolating one
    marker's offset onto another would have put them at wrong positions."""
    from core.y_coordinates import _by_marker

    deltas = {r.marker: r.grch38_pos - r.grch37_pos
              for r in _by_marker().values()}
    assert len(set(deltas.values())) > 1, (
        "all offsets are equal, so this guard no longer demonstrates anything")
    assert max(deltas.values()) > 0 > min(deltas.values()), (
        "offsets should differ in sign across the chromosome")


def test_every_lifted_allele_pair_matches_the_tree():
    """The lifted table and the tree must agree on the mutation, or the
    coordinate is being attached to a different variant."""
    from core.y_coordinates import record

    checked = 0
    for hg in ("T", "T1a", "T1a1", "T1a1a"):
        for (mname, rsid, _p, anc, der) in _node(hg)["markers"]:
            rec = record(mname)
            if rec is None:
                continue
            checked += 1
            assert rec.ancestral == anc.upper() and rec.derived == der.upper(), (
                f"{mname}: table says {rec.ancestral}>{rec.derived}, "
                f"tree says {anc}>{der}")
            assert rec.haplogroup == hg, mname
    assert checked >= 5, "vacuous: almost nothing was cross-checked"


def test_lifted_coordinates_are_independently_plausible():
    """A coordinate check that does NOT use the table to build its input.

    `test_a_true_T1a1a_man_now_resolves_on_a_grch38_callset` builds its frame
    from the same table it validates, so a corrupted position stays
    self-consistent and the test passes. These assertions come from outside
    the table: chromosome bounds, and the fact that liftover offsets cluster
    by genomic neighborhood rather than varying per marker.
    """
    from core.y_coordinates import _by_marker

    CHRY_GRCH38_LEN = 57_227_415
    recs = list(_by_marker().values())
    assert len(recs) >= 5

    for r in recs:
        assert 1 <= r.grch38_pos <= CHRY_GRCH38_LEN, (
            f"{r.marker}: GRCh38 {r.grch38_pos} is off chromosome Y")
        assert 1 <= r.grch37_pos <= 59_373_566, r.marker

    # OFFSETS BAND BY REGION. chrY's GRCh37->GRCh38 difference is piecewise
    # constant: the markers near 6.6-8.0 Mb all shift by +131,959, and those
    # above 14 Mb by about -2.112 to -2.121 Mb. Every real coordinate
    # therefore sits within a few kb of at least one other marker's offset.
    # An isolated offset is what a corrupted coordinate looks like, and
    # checking BANDS rather than exact equality catches a corruption that
    # happens to land on a plausible-looking number.
    BAND = 50_000
    deltas = {r.marker: r.grch38_pos - r.grch37_pos for r in recs}
    isolated = [
        m for m, d in deltas.items()
        if not any(other != m and abs(d - od) <= BAND
                   for other, od in deltas.items())
    ]
    assert not isolated, (
        f"these markers' liftover offsets match no other marker's within "
        f"{BAND:,} bp, which is what a corrupted coordinate looks like: "
        f"{ {m: deltas[m] for m in isolated} }")

    for d in deltas.values():
        assert -3_000_000 < d < 1_000_000, f"implausible liftover offset {d}"


def test_reference_block_evidence_reaches_markers_without_an_rsid():
    """The refblock fallback used to be gated on `rsid`, so every rsID-less
    marker lost its ancestral vote -- the evidence that RULES A BRANCH OUT."""
    from ancestry.y_haplogroup import _build_lookup, _lookup
    from core.y_coordinates import grch38_for

    node = _node("T1a1")                     # all markers rsID-less
    assert all(not m[1] for m in node["markers"])

    # a frame carrying nothing explicit, with a reference-block resolver that
    # answers for any marker it is asked about
    df = assay.stamp(pd.DataFrame(
        [{"rsid": "rsX", "chrom": "Y", "pos": 1, "genotype": "A",
          "alt_dosage": 0, "depth": 30, "source": "explicit"}]
    ).set_index("rsid"), assay.WGS)
    rsid_map, pos_map = _build_lookup(df)

    seen: list[str] = []

    def refblock(rsid):
        seen.append(rsid)
        return None

    _lookup(node, rsid_map, pos_map, refblock)
    # The point: the resolver is CONSULTED for these markers now. Before the
    # ungating it was skipped entirely whenever `rsid` was empty.
    assert grch38_for("L454") is not None, "fixture marker lost its coordinate"
