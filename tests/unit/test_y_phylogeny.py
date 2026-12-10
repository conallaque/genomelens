# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The grafted Y phylogeny: topology, fail-closed rules, and real depth.

The backbone stopped at clades like T1a1a, R1b1a1b and J2 — none of which is a
leaf in the published tree. A man whose lineage continued past one of them
could not be reported past it, so a man in a deeper clade came back at a shallower one.
"""

from __future__ import annotations

import pandas as pd
import pytest

import ancestry.y_haplogroup as Y
from ancestry.y_haplogroup import HAPLOGROUP_TREE, analyze_y_haplogroup
from core import assay
from core import y_phylogeny as yp
from core.rsid_coordinates import lookup as coord
from core.y_coordinates import grch38_for


# ── topology is derived, not transcribed ──────────────────────────────────

@pytest.mark.parametrize("clade,parent", [
    ("T1a1a", "T1a1"),
    ("T1a1a1b2", "T1a1a1b"),
    ("R1b1a2", "R1b1a"),
    ("R0", "R"),
    ("J1a2a1a2d2b2b2c4", "J1a2a1a2d2b2b2c"),
    ("CT", None),
])
def test_parent_is_derived_from_the_nomenclature(clade, parent):
    assert yp.parent_of(clade) == parent


@pytest.mark.parametrize("hg", [
    # names whose last character is NOT a digit or lowercase letter: these are
    # the ones the strip pattern cannot reduce, and the only ones that can
    # return themselves if the identity guard is removed
    "CT", "IJK", "LT", "BT", "NO", "T", "A",
])
def test_parent_of_never_returns_an_unreducible_name_itself(hg):
    """A self-parent is a cycle. The strip pattern cannot reduce a name that
    ends in an uppercase letter, so without an explicit identity check those
    names return themselves and the graft recurses without bound."""
    assert yp.parent_of(hg) != hg, f"{hg} is its own parent"


def test_parent_of_never_returns_the_clade_itself_anywhere():
    for hg in yp.markers_by_clade():
        assert yp.parent_of(hg) != hg, hg


def test_the_tree_contains_no_cycle():
    seen_paths = []

    def walk(node, chain):
        hg = node["haplogroup"]
        assert hg not in chain, f"cycle: {chain[-6:]} -> {hg}"
        for c in node.get("children") or []:
            walk(c, chain + [hg])
        if not node.get("children"):
            seen_paths.append(chain + [hg])

    walk(HAPLOGROUP_TREE, [])
    assert len(seen_paths) > 100


def test_no_node_is_listed_as_its_own_child():
    """The graft's cycle filter, checked directly. It is defense in depth
    against a broken `parent_of`, so it is asserted on structure rather than
    left to depend on `parent_of` being right."""
    def walk(node):
        hg = node["haplogroup"]
        for c in node.get("children") or []:
            assert c["haplogroup"] != hg, f"{hg} is its own child"
            walk(c)

    walk(HAPLOGROUP_TREE)


# ── scale and depth ───────────────────────────────────────────────────────

def test_the_tree_is_deeper_than_the_old_backbone():
    def depth(n):
        ks = n.get("children") or []
        return 1 + (max(depth(c) for c in ks) if ks else 0)

    def count(n):
        return 1 + sum(count(c) for c in (n.get("children") or []))

    assert count(HAPLOGROUP_TREE) > 1000, "the graft did not take"
    assert depth(HAPLOGROUP_TREE) >= 20, "tree is shallower than the phylogeny"


def test_T1a1a_is_no_longer_a_leaf():
    """The specific regression: T1a1a was terminal, so nothing below it could
    ever be reported."""
    def find(n, t):
        if n["haplogroup"] == t:
            return n
        for c in n.get("children") or []:
            r = find(c, t)
            if r:
                return r

    node = find(HAPLOGROUP_TREE, "T1a1a")
    assert node is not None
    assert node.get("children"), "T1a1a is still a leaf"


# ── fail-closed rules ─────────────────────────────────────────────────────

def test_a_colliding_position_is_kept_by_one_clade_only():
    """One variant cannot define two clades. The position goes to the
    shallowest claimant; deeper ones lose it and become pass-through."""
    collisions = yp.colliding_positions()
    assert collisions, "vacuous: no collisions in the table"
    by_clade = yp.markers_by_clade()
    for pos, clades in list(collisions.items())[:200]:
        holders = [hg for hg in clades
                   if any(yp.grch38_positions().get(m[0]) == pos
                          for m in by_clade.get(hg, ()))]
        assert len(holders) <= 1, (pos, holders)
        if holders:
            assert holders[0] == min(clades, key=len)


def test_every_clade_has_an_unbroken_ancestry_chain():
    """A level with no marker of its own must still exist as a node, or
    everything beneath it is orphaned and unreachable.

    Checked as CHAIN COMPLETENESS rather than "some implicit node exists":
    the latter stays true even when the materialization loop is disabled,
    because parents of marker-bearing clades appear as keys regardless.
    """
    kids = yp._children_index()
    known = set(kids) | set(yp.markers_by_clade())
    broken = []
    for hg in list(yp.markers_by_clade())[:3000]:
        cur = yp.parent_of(hg)
        while cur and len(cur) > 1:
            if cur not in known:
                broken.append((hg, cur))
                break
            cur = yp.parent_of(cur)
    assert not broken, f"clades with a missing ancestor: {broken[:5]}"


def test_a_clade_below_a_marker_less_level_is_still_reachable():
    """T1a1a1b2b2b1a1 carries no marker of its own. Without materializing it,
    T1a1a1b2b2b1a1a and everything under it vanish from the tree."""
    def find(n, t):
        if n["haplogroup"] == t:
            return n
        for c in n.get("children") or []:
            r = find(c, t)
            if r:
                return r

    assert find(HAPLOGROUP_TREE, "T1a1a1b2b2b1a1") is not None, (
        "the marker-less intermediate was not materialized")
    assert find(HAPLOGROUP_TREE, "T1a1a1b2b2b1a1a1b2a") is not None, (
        "the clade below it is orphaned")


def test_unorientable_clades_are_reported_not_hidden():
    """A/T and C/G pairs cannot be oriented from a genotype string. Clades
    defined only by such markers can be passed through, never terminated on,
    and the limitation is named rather than looking like absent data."""
    unori = yp.unorientable_clades()
    assert unori, "vacuous: nothing is strand-ambiguous"
    comp = str.maketrans("ACGT", "TGCA")
    for hg in unori[:100]:
        markers = yp.markers_by_clade()[hg]
        assert all(a.translate(comp) == d for _n, _r, _p, a, d in markers), hg


# ── end-to-end resolution ─────────────────────────────────────────────────

def _path_to(target, n=None, chain=None):
    n = n or HAPLOGROUP_TREE
    chain = (chain or []) + [n]
    if n["haplogroup"] == target:
        return chain
    for c in n.get("children") or []:
        r = _path_to(target, c, chain)
        if r:
            return r


def _genome_for(target):
    chain = _path_to(target)
    assert chain, f"{target} is not in the tree"
    on = {n["haplogroup"] for n in chain}
    rows = {}
    pos38 = yp.grch38_positions()

    def walk(n):
        derived = n["haplogroup"] in on
        for (name, rsid, pos37, anc, der) in n.get("markers") or []:
            c = coord(rsid) if rsid else None
            pos = c.pos if c else (grch38_for(name) or pos38.get(name) or pos37)
            if not pos or (pos in rows and not derived):
                continue
            rows[pos] = {"rsid": rsid or f"{name}_n", "chrom": "Y", "pos": pos,
                         "genotype": der if derived else anc,
                         "alt_dosage": 1 if derived else 0,
                         "depth": 30, "source": "explicit"}
        for c2 in n.get("children") or []:
            walk(c2)

    walk(HAPLOGROUP_TREE)
    df = pd.DataFrame(rows.values()).drop_duplicates(subset="rsid").set_index("rsid")
    return assay.stamp(df, assay.WGS)


@pytest.mark.parametrize("target", [
    "T1a1a", "T1a1a1b2", "T1a1a1b2b2b1a1a1b2a",
    "R1b1a1b", "R1b1a1b1a1a2c1a1f", "R1a1a", "I1", "I2a1b", "J2a1",
    "E1b1b1", "G2a2b2a", "N1a1", "Q1b1a1a",
])
def test_a_lineage_resolves_to_its_exact_clade(target):
    r = analyze_y_haplogroup(_genome_for(target))
    assert r["terminal_haplogroup"] == target
    assert r["confidence"] == "high"


def test_a_deep_lineage_reports_its_full_path():
    r = analyze_y_haplogroup(_genome_for("T1a1a1b2b2b1a1a1b2a"))
    assert r["n_markers_on_path"] >= 20
    assert "T1a1a" in r["haplogroup_path"]


def test_the_walker_still_refuses_to_overshoot():
    """NEGATIVE CONTROL. Depth must come from evidence, not from the tree
    merely having somewhere deeper to go."""
    r = analyze_y_haplogroup(_genome_for("T1a1a"))
    assert r["terminal_haplogroup"] == "T1a1a"


# ── the backbone's graft roots carry the table's names ────────────────────
#
# `_graft_phylogeny` hangs the table's sub-tree under each backbone leaf BY
# NAME. A leaf named in an older nomenclature therefore grafts the wrong
# clade's sub-tree. The M269 leaf was named `R1b1a2`, which the table uses for
# V1636: every R1b-M269 man then met only V1636's descendants, read them all
# ancestral, and stopped at M269. Its table name is `R1b1a1b`.

#: An R1b man on the L151 line (M269 > L23 > M412 > L52 > L151), as the table names his clades.
L151 = "R1b1a1b1a1a"
#: The published 1000 Genomes call for HG00096 is R1b-L1335; the table's name for that clade.
L1335 = "R1b1a1b1a1a2c1a1f"
#: The deepest node the reads reached on HG00096 (October 27, 2026): Z13851.
Z13851 = "R1b1a1b1a1a2c1a1f1a2"


def _is_grafted(node) -> bool:
    """A node `core.y_phylogeny.build_subtree` made: generated description, GRCh38-only markers."""
    return (str(node.get("description", "")).startswith("Haplogroup ")
            and all(not m[1] and not m[2] for m in node.get("markers") or []))


def _backbone_leaves():
    """The hand-written nodes the table's sub-trees are grafted under."""
    out = []

    def walk(n):
        kids = [c for c in n.get("children") or [] if not _is_grafted(c)]
        if not kids:
            out.append(n)
        for c in kids:
            walk(c)

    walk(HAPLOGROUP_TREE)
    return out


def test_every_graft_root_is_named_as_the_table_places_its_markers():
    """A backbone leaf whose own marker the table files under another clade
    grafts that other clade's sub-tree. Markers the table does not carry say
    nothing either way and are not counted."""
    placed: dict[str, set] = {}
    for hg, name, _pos, _anc, _der in yp._rows():
        placed.setdefault(name, set()).add(hg)
    leaves = _backbone_leaves()
    assert len(leaves) >= 10, "vacuous: the backbone leaves were not found"
    wrong = {}
    for leaf in leaves:
        for name, *_rest in leaf["markers"]:
            where = placed.get(name)
            if where and leaf["haplogroup"] not in where:
                wrong.setdefault(leaf["haplogroup"], []).append(
                    f"{name} is {'/'.join(sorted(where))} in the table")
    assert not wrong, wrong


def test_every_graft_root_is_a_clade_the_table_knows():
    known = set(yp.markers_by_clade()) | set(yp._children_index())
    missing = [leaf["haplogroup"] for leaf in _backbone_leaves()
               if leaf["haplogroup"] not in known]
    assert not missing, missing


def test_the_m269_leaf_grafts_the_m269_subtree():
    r1b = _path_to("R1b")[-1]
    m269 = [c for c in r1b["children"] if any(m[0] == "M269" for m in c["markers"])]
    assert len(m269) == 1
    assert m269[0]["haplogroup"] == "R1b1a1b"
    below = {c["haplogroup"] for c in m269[0]["children"]}
    assert "R1b1a1b1" in below, "L23 is not under M269"
    assert not any(hg.startswith("R1b1a2") for hg in below), "V1636's sub-tree is still grafted under M269"


def _clade_chain(clade: str, stop: str = "R1b") -> list[str]:
    """`clade` and its table ancestors up to, not including, `stop`."""
    chain, cur = [], clade
    while cur and cur != stop:
        chain.append(cur)
        cur = yp.parent_of(cur)
    assert cur == stop, f"{clade} is not below {stop}"
    return chain


def _r1b_man(clade: str, *, ancestral=(), unread=()) -> pd.DataFrame:
    """A man on `clade`, built from marker NAMES and not from the tree's shape.

    Derived: every marker of the backbone path down to R1b, the backbone M269
    markers when `clade` is below M269, and the table's markers for `clade` and
    each of its ancestors below R1b. Every other marker in the tree, and in the
    table's whole R1b part, is ancestral, so the man is the same whatever the
    tree calls his nodes. `ancestral` flips named markers to ancestral (marker
    noise); `unread` leaves named markers out of the file."""
    by_clade = yp.markers_by_clade()
    derived = {m[0] for node in _path_to("R1b") for m in node["markers"]}
    for hg in _clade_chain(clade):
        derived |= {m[0] for m in by_clade.get(hg, ())}
    if clade.startswith("R1b1a1b"):
        derived |= {"M269", "PF6399"}
    derived -= set(ancestral)
    pos38 = yp.grch38_positions()
    rows: dict[int, dict] = {}

    def add(name, rsid, pos37, anc, der):
        if name in unread:
            return
        c = coord(rsid) if rsid else None
        pos = c.pos if c else (grch38_for(name) or pos38.get(name) or pos37)
        is_derived = name in derived
        if not pos or (pos in rows and not is_derived):
            return
        rows[pos] = {"rsid": rsid or f"{name}_n", "chrom": "Y", "pos": pos,
                     "genotype": der if is_derived else anc,
                     "alt_dosage": 1 if is_derived else 0,
                     "depth": 30, "source": "explicit"}

    def walk(n):
        for m in n.get("markers") or []:
            add(*m)
        for c in n.get("children") or []:
            walk(c)

    walk(HAPLOGROUP_TREE)
    for hg, markers in by_clade.items():
        if hg.startswith("R1b"):
            for m in markers:
                add(*m)
    df = pd.DataFrame(rows.values()).drop_duplicates(subset="rsid").set_index("rsid")
    return assay.stamp(df, assay.WGS)


def test_an_m269_man_resolves_below_m269():
    """THE D1 REGRESSION. Before the leaf was renamed this man stopped at the
    M269 node, then called `R1b1a2`, at high confidence."""
    r = analyze_y_haplogroup(_r1b_man(L151))
    assert r["terminal_haplogroup"] == L151
    assert r["confidence"] == "high"
    assert "R1b1a2" not in r["haplogroup_path"].split(" > ")
    assert r["haplogroup_path"].split(" > ")[-6:] == [
        "R1b", "R1b1a1b", "R1b1a1b1", "R1b1a1b1a", "R1b1a1b1a1", L151]


def test_an_l1335_man_resolves_to_his_published_clade_and_below():
    r = analyze_y_haplogroup(_r1b_man(Z13851))
    path = r["haplogroup_path"].split(" > ")
    assert L1335 in path
    assert r["terminal_haplogroup"] == Z13851


def test_a_v1636_man_is_placed_on_v1636_and_never_under_m269():
    """NEGATIVE CONTROL, now with a route (D8). V1636 (`R1b1a2` in the table) is a
    sister of M269's line, not part of it. Before the overlay the backbone had no
    route to V1636 and he stopped at R1b; now he is placed on V1636, and still
    never under M269."""
    r = analyze_y_haplogroup(_r1b_man("R1b1a2"))
    path = r["haplogroup_path"].split(" > ")
    assert r["terminal_haplogroup"] == "R1b1a2"
    assert not any(hg.startswith("R1b1a1b") for hg in path)


# ── the overlay (D8, 2026-11-23) ─────────────────────────────────────────────

#: The R1b branches the overlay routes, by table name, with a marker the table lists for each.
ROUTED = {"R1b1a1a": "Y13888", "R1b1a2": "V1636", "R1b1b": "V88", "R1b2": "PH155"}
P312 = "R1b1a1b1a1a2"
DF13 = "R1b1a1b1a1a2c1a"


def _nodes_by_name(tree) -> dict:
    return {n["haplogroup"]: n for n in Y._iter_nodes(tree)}


def _shape(tree) -> list:
    return sorted((n["haplogroup"], tuple(m[0] for m in n["markers"])) for n in Y._iter_nodes(tree))


def _l1335_noise() -> set:
    """HG00096's recorded readings: five of P312's markers, A228 at L21, and 29 of DF13's 31 read ancestral."""
    df13 = [m[0] for m in yp.markers_by_clade()[DF13]]
    return {"A433", "FGC19610", "L289", "L326", "L221", "A228", *df13[2:]}


def test_every_overlay_row_names_what_the_table_holds():
    placed = {(hg, m) for hg, m, *_rest in yp._rows()}
    backbone = {n["haplogroup"] for n in Y._iter_nodes(Y._BACKBONE)}
    rows = yp.overlay_rows()
    assert rows, "vacuous: no overlay rows"
    seen: set = set()
    for r in rows:
        assert r["evidence"].strip() and r["strength"].strip(), r
        assert r["action"] in ("exclude", "route"), r
        if r["action"] == "exclude":
            key = (r["clade"], r["marker"])
            assert key in placed, f"the table does not list {key}"
            assert key not in seen, f"{key} is listed twice"
            seen.add(key)
        else:
            assert r["parent"] in backbone and r["clade"] not in backbone, r
            assert yp.markers_by_clade().get(r["clade"]), r


def test_the_overlay_routes_and_withholds_what_it_lists():
    nodes = _nodes_by_name(HAPLOGROUP_TREE)
    assert set(ROUTED) <= {c["haplogroup"] for c in nodes["R1b"]["children"]}
    for clade, marker in yp.excluded_markers():
        assert marker not in {m[0] for m in nodes[clade]["markers"]}, (clade, marker)
    assert [m[0] for m in nodes[P312]["markers"]] == ["P312"] and nodes[P312]["snp_name"] == "P312"
    assert [m[0] for m in nodes[DF13]["markers"]] == ["S521"]


def test_the_backbone_withholds_m228_1_and_m161_in_every_build():
    """In code, not in the overlay: the commercial build drops the overlay but ships the backbone."""
    for tree in (HAPLOGROUP_TREE, Y.assemble_tree(use_overlay=False)):
        nodes = _nodes_by_name(tree)
        assert [m[0] for m in nodes["R1b"]["markers"]] == ["M343"]
        assert [m[0] for m in nodes["I"]["markers"]] == ["M170"]


def test_a_missing_overlay_file_reads_as_no_overlay(monkeypatch, tmp_path):
    monkeypatch.setattr(yp, "OVERLAY", tmp_path / "absent.tsv")
    assert yp.overlay_rows.__wrapped__() == ()


def test_with_an_empty_overlay_the_tree_is_assembled_as_without_it(monkeypatch):
    monkeypatch.setattr(yp, "routes", lambda: ())
    monkeypatch.setattr(yp, "excluded_markers", lambda: {})
    bare = Y.assemble_tree(use_overlay=False)
    assert _shape(Y.assemble_tree()) == _shape(bare)
    nodes = _nodes_by_name(bare)
    assert not set(ROUTED) & {c["haplogroup"] for c in nodes["R1b"]["children"]}
    assert "A433" in {m[0] for m in nodes[P312]["markers"]}


def test_the_ancient_dna_read_walk_keeps_the_raw_table():
    """Decided for D8a: the page's read walk reads `core.y_phylogeny` directly and is not given the overlay. It was
    checked as it is on HG00096's reads and tolerates the noise; no read data is on this machine to check a change."""
    assert "A433" in {m[0] for m in yp.markers_by_clade()[P312]}
    assert "A433" not in {m[0] for m in _nodes_by_name(HAPLOGROUP_TREE)[P312]["markers"]}


@pytest.mark.parametrize("clade", sorted(ROUTED))
def test_a_man_on_each_routed_r1b_branch_is_placed_on_it(clade):
    r = analyze_y_haplogroup(_r1b_man(clade))
    assert r["terminal_haplogroup"] == clade, ROUTED[clade]
    assert "R1b1a1b" not in r["haplogroup_path"].split(" > ")


def test_without_the_overlay_noisy_markers_stop_the_vote_at_l151(monkeypatch):
    """THE LIMITATION D1 PINNED, kept as the case the overlay fixes. On HG00096, a
    published R1b-L1335 man, five of P312's six readable markers read ancestral,
    A228 at L21, and 29 of DF13's 31. Without the overlay the majority vote rules
    P312 out, so a man like him is reported at L151: under-resolved, never put on
    U106 or any other wrong branch."""
    monkeypatch.setattr(Y, "HAPLOGROUP_TREE", Y.assemble_tree(use_overlay=False))
    r = analyze_y_haplogroup(_r1b_man(Z13851, ancestral=_l1335_noise(), unread={"M228.1", "L86.2"}))
    assert r["terminal_haplogroup"] == L151
    assert "R1b1a1b1a1a1" not in r["haplogroup_path"].split(" > "), "placed on U106"


def test_with_the_overlay_an_hg00096_shaped_man_reaches_his_published_clade():
    """MECHANISM ONLY: the fixture marks exactly the markers the overlay withholds,
    so passing shows the withholding works, not that the evidence is right. The
    evidence is in the overlay's rows."""
    r = analyze_y_haplogroup(_r1b_man(Z13851, ancestral=_l1335_noise(), unread={"M228.1", "L86.2"}))
    path = r["haplogroup_path"].split(" > ")
    assert L1335 in path and r["terminal_haplogroup"] == Z13851
    assert not r["contradictions"]


def test_a_df13_man_whose_other_markers_read_ancestral_ends_on_df13():
    """HG00096's record gives a count at DF13 (29 of 31 ancestral), not which two
    read derived. L564, the marker the count would leave over, is withheld too: if
    it read ancestral in a DF13 man, DF13 would split 1:1 and could not be ended on.
    So DF13 rests on S521, its own ISOGG name."""
    others = {m[0] for m in yp.markers_by_clade()[DF13]} - {"S521"}
    r = analyze_y_haplogroup(_r1b_man(DF13, ancestral=others))
    assert r["terminal_haplogroup"] == DF13


def _with_and_without_overlay(monkeypatch, man) -> tuple[dict, dict]:
    with_overlay = analyze_y_haplogroup(man)
    monkeypatch.setattr(Y, "HAPLOGROUP_TREE", Y.assemble_tree(use_overlay=False))
    return with_overlay, analyze_y_haplogroup(man)


@pytest.mark.parametrize("clade", [L151, "R1b1a1b1a1a1"])
def test_the_overlay_changes_nothing_for_an_m269_man_off_p312(monkeypatch, clade):
    keys = ("terminal_haplogroup", "status", "confidence", "confidence_label", "confidence_note")
    with_overlay, without = _with_and_without_overlay(monkeypatch, _r1b_man(clade))
    assert {k: with_overlay[k] for k in keys} == {k: without[k] for k in keys}


def test_on_the_l21_line_only_the_count_of_confirmed_nodes_changes(monkeypatch):
    """A228 is L21's only orientable marker in the table: L459, M529 and Z252 are
    complementary pairs, and L192.1 and BY247 share positions with J clades. With
    A228 withheld, L21 is passed through, never confirmed or ruled out, so a man
    below it keeps his call and one fewer node on his path is confirmed."""
    keys = ("terminal_haplogroup", "status", "confidence", "confidence_label")
    with_overlay, without = _with_and_without_overlay(monkeypatch, _r1b_man(Z13851))
    assert {k: with_overlay[k] for k in keys} == {k: without[k] for k in keys}
    assert with_overlay["n_markers_confirmed"] == without["n_markers_confirmed"] - 1
    l21 = next(e for e in with_overlay["path"] if e["haplogroup"] == "R1b1a1b1a1a2c1")
    assert l21["snp_status"] == "chip_gap" and l21["n_ancestral"] == 0


def test_the_reference_donor_check_finds_markers_the_donor_does_not_carry():
    from tools.research import y_reference_donor as d
    rows = [{"haplogroup": hg, "marker": m, "grch38_pos": str(pos), "ancestral": a, "derived": de}
            for hg, m, pos, a, de in (("R", "Ra", 100, "A", "G"), ("R1", "R1a", 200, "C", "T"),
                                       ("R1", "R1odd", 250, "G", "A"), ("R1a", "Off", 300, "T", "C"))]
    reference = {100: "G", 200: "T", 250: "G", 300: "T"}
    read = d.states(rows, reference.get)
    by = d.tallies(read)
    assert d.chain("R1") == ["R", "R1"] and d.children(by, "R1") == ["R1a"]
    assert by["R1"][d.DERIVED] == 1 and by["R1"][d.ANCESTRAL] == 1 and by["R1a"][d.ANCESTRAL] == 1
    odd = d.odd_markers(read, d.chain("R1"), window=1000)
    assert [(o["marker"], o["near_derived"], o["near"]) for o in odd] == [("R1odd", 1, 1)]
