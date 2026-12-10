# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One Y chromosome, two file representations, one answer.

The array form spells every marker out. The block-compressed WGS form records
only non-reference calls and leaves the rest inside gVCF reference blocks.
For an R1b lineage that means 49 of 50 backbone markers are SILENT, because
GRCh38's own chrY is R1b-like and a derived allele there IS the reference.

Three separate faults had to line up for this to work, and each is pinned
below so none can quietly return:

  * the marker table is GRCh37 while the callset is GRCh38;
  * `_build_lookup` stored ``str(None) == "NONE"`` as if it were a genotype,
    which made `_lookup` read the allele "N", vote neither way, and never
    reach the reference-block fallback;
  * `y_count` counted explicit genotype strings, so a fully sequenced Y
    counted as one locus and tripped the "insufficient Y data" guard.
"""
from __future__ import annotations

import pandas as pd
import pytest

import ancestry.y_haplogroup as Y
from core.rsid_coordinates import lookup

#: The lineage the fixture encodes, root to terminal.
LINEAGE = ("CT", "CF", "F", "IJK", "K", "K2", "P", "R", "R1", "R1b", "R1b1a1b")


def _nodes(node=None, path=()):
    node = Y.HAPLOGROUP_TREE if node is None else node
    out = [(node, path + (node["haplogroup"],))]
    for child in node.get("children", []):
        out += _nodes(child, path + (node["haplogroup"],))
    return out


ALL_NODES = _nodes()


def _truth() -> dict[str, tuple]:
    """Markers on the true path are derived; every other marker is ancestral.
    Ancestral markers are what RULE BRANCHES OUT, and they are precisely the
    ones a block-compressed file does not write down."""
    t = {}
    for node, _path in ALL_NODES:
        on_path = node["haplogroup"] in LINEAGE
        for name, rsid, _pos, anc, der in node.get("markers", []):
            if rsid:
                t[rsid] = (name, (der if on_path else anc).upper())
    return t


def _frames() -> tuple[pd.DataFrame, pd.DataFrame]:
    array_rows, wgs_rows = [], []
    for rsid, (_name, allele) in _truth().items():
        c = lookup(rsid)
        if c is None:
            continue
        ref = (c.ref or "").upper()
        array_rows.append({"rsid": rsid, "chrom": "Y", "pos": c.pos,
                           "genotype": allele, "alt_dosage": 0 if allele == ref else 1,
                           "source": "array", "depth": 30})
        silent = bool(ref and allele == ref)
        wgs_rows.append({"rsid": rsid, "chrom": "Y", "pos": c.pos,
                         "genotype": None if silent else allele,
                         "alt_dosage": 0 if silent else 1,
                         "source": "wgs_refblock" if silent else "explicit",
                         "depth": 30})
    f = lambda r: pd.DataFrame(r).set_index("rsid")
    return f(array_rows), f(wgs_rows)


@pytest.fixture(scope="module")
def forms():
    return _frames()


def test_the_fixture_is_actually_block_compressed(forms) -> None:
    """Non-vacuity. If the WGS arm were mostly explicit rows it would prove
    nothing about reference-block handling."""
    _array, wgs = forms
    n_block = int((wgs["source"] == "wgs_refblock").sum())
    assert n_block >= 40, f"only {n_block} silent markers; fixture is not block-compressed"


def test_array_and_wgs_reach_the_same_terminal(forms) -> None:
    array, wgs = forms
    a = Y.analyze_y_haplogroup(array)
    w = Y.analyze_y_haplogroup(wgs)
    assert a["terminal_haplogroup"] == LINEAGE[-1]
    assert w["terminal_haplogroup"] == a["terminal_haplogroup"]
    assert w["haplogroup_path"] == a["haplogroup_path"]


def test_array_and_wgs_agree_node_for_node(forms) -> None:
    array, wgs = forms
    a = Y.analyze_y_haplogroup(array)["path"]
    w = Y.analyze_y_haplogroup(wgs)["path"]
    shape = lambda p: [(n["haplogroup"], n["support"], n["n_derived"], n["n_ancestral"])
                       for n in p]
    assert shape(w) == shape(a)


def test_no_false_descent_and_no_contradictions(forms) -> None:
    """Missing explicit rows must not invent depth or put one man on two
    mutually exclusive branches."""
    _array, wgs = forms
    w = Y.analyze_y_haplogroup(wgs)
    assert [n["haplogroup"] for n in w["path"]] == list(LINEAGE)
    for node in w["path"]:
        assert not node["contradiction"], f"{node['haplogroup']} claims {node['contradiction']}"
        assert node["support"] == Y.SUPPORT_DERIVED


def test_ancestral_votes_survive_block_compression(forms) -> None:
    """THE ROOT CAUSE METRIC. Ancestral evidence is what excludes a branch.
    Before the reference-block resolver was wired in, the whole tree returned
    zero ancestral votes on WGS input and the walk descended one-sidedly."""
    _array, wgs = forms
    rsid_map, pos_map = Y._build_lookup(wgs)

    def refblock(rsid):
        from core.locus_resolution import REFERENCE_BLOCK_HOM_REF, resolve_locus
        obs = resolve_locus(wgs, rsid)
        return obs.ref.upper() if (obs.state == REFERENCE_BLOCK_HOM_REF and obs.ref) else None

    without = sum(a for node, _ in ALL_NODES
                  for _s, _d, a, _e, _u in [Y._lookup(node, rsid_map, pos_map, None)])
    with_blocks = sum(a for node, _ in ALL_NODES
                      for _s, _d, a, _e, _u in [Y._lookup(node, rsid_map, pos_map, refblock)])
    assert without == 0, "fixture does not reproduce the zero-ancestral-vote failure"
    assert with_blocks > 0, "reference blocks did not restore any ancestral evidence"


def test_a_null_genotype_is_never_stored_as_the_allele_N(forms) -> None:
    """`str(None)` is "NONE". Storing it made `_lookup` read the allele "N",
    vote neither way, and skip the reference-block fallback entirely."""
    _array, wgs = forms
    rsid_map, pos_map = Y._build_lookup(wgs)
    for rsid, gt in rsid_map.items():
        assert set(gt) <= set("ACGT"), f"{rsid} stored the non-allele {gt!r}"
    for pos, gt in pos_map.items():
        assert set(gt) <= set("ACGT"), f"{pos} stored the non-allele {gt!r}"


def test_a_sequenced_y_is_not_called_insufficient(forms) -> None:
    """`y_count` counted explicit genotype strings, so a fully sequenced Y
    chromosome counted as one locus."""
    _array, wgs = forms
    assert Y.analyze_y_haplogroup(wgs)["status"] != "insufficient_y_data"


def test_the_grch38_registry_is_what_rescues_a_grch38_callset() -> None:
    """Mutation test. The module keeps a GRCh37 position fallback on purpose,
    so both builds resolve today. What must be pinned is that the registry
    branch is load-bearing for a GRCh38 callset -- remove it and a GRCh38
    file stops resolving, while a genuine GRCh37 file is untouched."""
    truth = _truth()
    pm38, pm37 = {}, {}
    for rsid, (_name, allele) in truth.items():
        c = lookup(rsid)
        if c is None:
            continue
        pm38[int(c.pos)] = allele
        if c.original_pos:
            pm37[int(c.original_pos)] = allele
    assert not (set(pm38) & set(pm37)), "builds must not share positions here"

    votes = lambda pm: sum(d + a for node, _ in ALL_NODES
                           for _s, d, a, _e, _u in [Y._lookup(node, {}, pm, None)])

    assert votes(pm38) > 0 and votes(pm37) > 0          # both work today
    votes_with_registry = votes(pm38)

    # THE REGISTRY IS NO LONGER THE ONLY GRCh38 ROUTE. The grafted phylogeny
    # supplies GRCh38 coordinates for its own markers, so deleting the rsID
    # registry no longer takes a GRCh38 callset to zero. What must still hold
    # is that the registry is load-bearing: removing it must COST a GRCh38
    # callset resolution, while leaving a genuine GRCh37 file untouched.
    original = Y._coord_lookup
    try:
        Y._coord_lookup = lambda rsid: None             # delete the GRCh38 branch
        without = votes(pm38)
        assert without < votes_with_registry, (
            "removing the coordinate registry cost a GRCh38 callset nothing, "
            "so this test is not measuring the registry")
        assert votes(pm37) > 0, "the GRCh37 fallback was collateral damage"
    finally:
        Y._coord_lookup = original
    assert votes(pm38) == votes_with_registry           # restored


def test_an_m269_call_from_rsid_markers_alone_is_under_resolved_and_says_why(forms) -> None:
    """The fixture carries rsID markers only, as a genotyping array does and as
    a VCF does after back-fill, so nothing below M269 can be read. With the
    M269 leaf grafting V1636's sub-tree this read as `R1b1a2`, resolved, high
    confidence. M269's own children are what is unread, and the call says so."""
    array, wgs = forms
    for frame in (array, wgs):
        r = Y.analyze_y_haplogroup(frame)
        assert r["terminal_haplogroup"] == "R1b1a1b"
        assert r["status"] == "under_resolved"
        assert r["confidence"] == "moderate"
        assert "R1b1a1b1" in r["unaddressable_descendants"]
        assert "GRCh37 position" not in r["confidence_note"]


# ── a position is read only in the file's own build ───────────────────────

def _with_coincidental_row(frame: pd.DataFrame, build: str | None) -> pd.DataFrame:
    """`frame` plus one unrelated call that happens to sit at Z13851's GRCh38
    position and carry the base the table calls derived. On a GRCh37 file that
    number names some other site: measured on public GRCh37 whole-genome files
    (about 45,000 chrY calls each), 4 to 7 calls per file sat on a GRCh38
    position of the M269 sub-tree."""
    from core import y_phylogeny as yp
    pos = yp.grch38_positions()["Z13851"]
    der = next(m[4] for m in yp.markers_by_clade()["R1b1a1b1a1a2c1a1f1a2"] if m[0] == "Z13851")
    extra = pd.DataFrame([{"rsid": "rs_unrelated", "chrom": "Y", "pos": pos, "genotype": der,
                           "alt_dosage": 1, "source": "array", "depth": 30}]).set_index("rsid")
    out = pd.concat([frame, extra])
    out.attrs.update(frame.attrs)
    if build is not None:
        out.attrs["build"] = build
    return out


def _z13851_node():
    def find(n):
        if n["haplogroup"] == "R1b1a1b1a1a2c1a1f1a2":
            return n
        for c in n.get("children") or []:
            r = find(c)
            if r:
                return r
    return find(Y.HAPLOGROUP_TREE)


def test_a_grch37_file_never_reads_a_grch38_position(forms) -> None:
    array, _wgs = forms
    r = Y.analyze_y_haplogroup(_with_coincidental_row(array, "grch37"))
    assert r["terminal_haplogroup"] == "R1b1a1b"
    assert r["status"] == "under_resolved"
    # D8d: the table's markers now have GRCh37 positions, so the note says that no call at THEIR GRCh37 positions reached the analysis (before, that they had only a GRCh38 position and the file was on GRCh37)
    assert "no call at any of their GRCh37 positions reached this analysis" in r["confidence_note"]


def test_a_grch38_file_still_reads_grch38_positions(forms) -> None:
    """The guard is about the build, not the table: the same call in a GRCh38
    file is evidence at Z13851. Only the vote is pinned here; how far the walk
    may descend on one vote is an open question, not a behavior to keep."""
    array, _wgs = forms
    df = _with_coincidental_row(array, "grch38")
    rsid_map, pos_map = Y._build_lookup(df)
    status, n_der, _n_anc, _ev, _un = Y._lookup(_z13851_node(), rsid_map, pos_map, None, "grch38")
    assert (status, n_der) == ("derived", 1)


def test_the_build_guard_is_load_bearing(forms) -> None:
    """Mutation check, the guard's fail-before. Drop the build argument and the
    GRCh37 file's one coincidental call pulls the M269 call fifteen levels deep."""
    array, _wgs = forms
    df = _with_coincidental_row(array, "grch37")
    original = Y._lookup
    try:
        Y._lookup = lambda node, rsid_map, pos_map, refblock=None, build=None, table_ok=True: original(
            node, rsid_map, pos_map, refblock)                                  # drops the build; `table_ok` (D8d) is accepted and ignored
        unguarded = Y.analyze_y_haplogroup(df)["terminal_haplogroup"]
    finally:
        Y._lookup = original
    assert unguarded == "R1b1a1b1a1a2c1a1f1a2", "the mutation did not reproduce the coincidence"
    assert Y.analyze_y_haplogroup(df)["terminal_haplogroup"] == "R1b1a1b"


def test_a_frame_without_a_build_keeps_both_lookups(forms) -> None:
    """No build on the frame (missing, "unknown" or "mixed"): both positions are
    tried, as before, so the existing fixtures do not move."""
    array, _wgs = forms
    for build in (None, "unknown", "mixed"):
        df = _with_coincidental_row(array, build)
        rsid_map, pos_map = Y._build_lookup(df)
        status, _d, _a, _e, _u = Y._lookup(_z13851_node(), rsid_map, pos_map, None, build)
        assert status == "derived", build


# ── a call that rests on one marker through unread levels ─────────────────
#
# Decided by the coordinator on the project's delegation (2026-11-23): keep following a single derived vote, and label
# the call it produces low, with the reason, rather than hiding it.

def test_one_derived_marker_through_unread_levels_is_labeled_low(forms) -> None:
    array, _wgs = forms
    r = Y.analyze_y_haplogroup(_with_coincidental_row(array, "grch38"))
    assert r["terminal_haplogroup"] == "R1b1a1b1a1a2c1a1f1a2"          # the call is kept
    assert r["confidence"] == "low"
    assert r["confidence_label"].startswith("low: one derived marker, reached through")
    assert "ONE MARKER" in r["confidence_note"] and "Z13851" in r["confidence_note"]


def test_a_call_with_more_evidence_keeps_its_confidence(forms) -> None:
    """NEGATIVE CONTROL: the rule needs both a single derived marker and unread levels above it."""
    array, _wgs = forms
    r = Y.analyze_y_haplogroup(array)
    assert (r["terminal_haplogroup"], r["confidence"], r["confidence_label"]) == ("R1b1a1b", "moderate", "moderate")


# ── backbone markers withheld, and the overlay's routes (D8) ─────────────────

def _chip_man(lineage: tuple[str, ...], overrides: dict[str, str]) -> pd.DataFrame:
    """An array-style frame: every rsID marker on `lineage` derived, every other one ancestral, then `overrides`
    (rsID -> allele), which may name an rsID the tree no longer reads."""
    alleles = {}
    for node, _path in ALL_NODES:
        on_path = node["haplogroup"] in lineage
        for _name, rsid, _pos, anc, der in node.get("markers", []):
            if rsid:
                alleles[rsid] = (der if on_path else anc).upper()
    alleles.update(overrides)
    rows = []
    for rsid, allele in alleles.items():
        c = lookup(rsid)
        if c is None:
            continue
        rows.append({"rsid": rsid, "chrom": "Y", "pos": c.pos, "genotype": allele,
                     "alt_dosage": 0 if allele == (c.ref or "").upper() else 1, "source": "array", "depth": 30})
    return pd.DataFrame(rows).set_index("rsid")


def test_an_r1b_man_off_m269_with_m228_1_ancestral_stays_on_r1b() -> None:
    """THE M228.1 DEFECT. The GRCh38 reference Y comes from an R1b man who reads M228.1 (rs9341273) ancestral. A chip
    man like him, off the M269 line, split the backbone's R1b vote 1:1 (M343 derived, M228.1 ancestral); a split node
    cannot be ended on, so he was reported at R1. With M228.1 withheld he is R1b. (He reads "resolved": a child counts
    as unreadable only when every one of its markers is unaddressable, and the routed branches carry some
    complementary pairs, which are skipped rather than counted. That rule is older than the overlay.)"""
    r = Y.analyze_y_haplogroup(_chip_man(LINEAGE[:-1], {"rs9341273": "T"}))
    assert r["terminal_haplogroup"] == "R1b"
    assert "R1b1a1b" not in r["haplogroup_path"].split(" > ")


def test_the_overlay_leaves_an_rsid_only_m269_call_as_it_was(forms, monkeypatch) -> None:
    keys = ("terminal_haplogroup", "status", "confidence", "confidence_label", "confidence_note")
    with_overlay = [Y.analyze_y_haplogroup(f) for f in forms]
    monkeypatch.setattr(Y, "HAPLOGROUP_TREE", Y.assemble_tree(use_overlay=False))
    without = [Y.analyze_y_haplogroup(f) for f in forms]
    for a, b in zip(with_overlay, without, strict=True):
        assert {k: a[k] for k in keys} == {k: b[k] for k in keys}
