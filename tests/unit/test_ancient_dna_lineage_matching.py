# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A genome's Y and mtDNA calls are matched to ancient lineages by one nomenclature, at the engine's own depth.

The ancient calls (AADR v66.p1, ISOGG notation) and the engine's Y tree (`data/y_phylogeny.tsv`) must name each
clade the same way, or a lineage comparison would silently compare different things. The name pins below come from
the reference rows themselves (2026-10-27): for example AADR's R-L47 is R1b1a1b1a1a1c2b1, which is also the engine's
name for the clade L47 defines.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

from ancestry import ancient_dna as ad
from ancestry import ancient_dna_reads as vr
from ancestry.mt_haplogroup import MT_TREE

ROOT = Path(__file__).resolve().parents[2]


def _first_clade_with_marker(marker: str) -> str:
    with open(ROOT / "data" / "y_phylogeny.tsv", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["marker"] == marker:
                return row["haplogroup"]
    raise AssertionError(f"{marker} is not in data/y_phylogeny.tsv")


@pytest.mark.parametrize("marker,clade", [
    ("M253", "I1"), ("M223", "I2a1b1"), ("M269", "R1b1a1b"), ("U106", "R1b1a1b1a1a1"),
    ("P312", "R1b1a1b1a1a2"), ("L47", "R1b1a1b1a1a1c2b1"), ("M417", "R1a1a1"), ("Z282", "R1a1a1b1a"),
    ("L550", "N1a1a1a1a1a1a"), ("M231", "N"),
])
def test_the_engine_tree_uses_the_isogg_names_the_ancient_calls_use(marker, clade):
    assert _first_clade_with_marker(marker) == clade


@pytest.mark.parametrize("call,lineage", [
    # engine backbone and grafted names
    ("I1", "I1"), ("I1a1b1", "I1"), ("I2a1b1", "I2"), ("R1b1a2", "R1b"), ("R1b1a1b1a1a2c1", "R1b"),
    ("R1a", "R1a"), ("R1a1a1b1a3a", "R1a"), ("N", "N"), ("N1a1a1a1a1a1a", "N"), ("G2a", "G"), ("J2b", "J"),
    ("E1b1b1a1b1", "E"), ("T1a2b1", "T"), ("Q2a1a2a3~", "Q"), ("L", "L"), ("O2", "O"), ("C1", "C"),
    # names that stop above the lineage level, including backbone nodes that start with a lineage letter
    ("I", None), ("R1", None), ("R", None), ("NO", None), ("LT", None), ("CT", None), ("CF", None), ("IJ", None),
    ("IJK", None), ("K2", None), ("BT", None), ("F", None), ("", None), (None, None),
])
def test_y_calls_map_to_major_lineages(call, lineage):
    assert ad.y_lineage(call) == lineage


@pytest.mark.parametrize("call,lineage", [
    ("H1a", "H"), ("H", "H"), ("HV0a", "HV"), ("HV", "HV"), ("V7", "V"), ("J1c2", "J"), ("JT", "JT"),
    ("T2b", "T"), ("K1a4a1a3", "K"), ("U5b1", "U"), ("I4a", "I"), ("W3", "W"), ("X2b", "X"), ("N1a1a1", "N"),
    ("R0a", "R"), ("M", "M"), ("A12a", "other"), ("L3", "other"), ("..", None), ("Unknown", None), ("", None),
])
def test_mtdna_calls_roll_up_to_the_engine_resolution(call, lineage):
    assert ad.mt_lineage(call) == lineage


def test_the_mtdna_parent_map_is_the_engine_tree():
    """`MT_PARENT` restates `ancestry.mt_haplogroup.MT_TREE`; this keeps the two from drifting apart."""
    parents = {}

    def walk(node, parent):
        if node["haplogroup"] != "mt-MRCA":
            parents[node["haplogroup"]] = parent
        for child in node.get("children", []):
            walk(child, node["haplogroup"] if node["haplogroup"] != "mt-MRCA" else None)
    walk(MT_TREE, None)
    assert parents == ad.MT_PARENT


def test_a_parent_clade_counts_its_sub_branches():
    assert ad.mt_within("H", "HV") and ad.mt_within("V", "HV") and ad.mt_within("HV", "HV")
    assert ad.mt_within("K", "U") and not ad.mt_within("U", "K")
    assert not ad.mt_within("J", "HV") and not ad.mt_within("other", "R")


def test_a_y_call_is_compared_at_its_lineage_with_group_context():
    res = ad.analyze_ancient_dna(None, {"status": "resolved", "terminal_haplogroup": "I1a1b1",
                                        "confidence": "high"}, None)
    assert (res["you"]["y"]["status"], res["you"]["y"]["lineage"]) == ("compared", "I1")
    p = res["panels"]["viking"]["paternal"]
    assert (p["status"], p["lineage"], p["n"], p["n_classified"]) == ("compared", "I1", 44, 142)
    assert p["by_group"] == {"Denmark": (18, 43), "Norway": (6, 15), "Sweden": (20, 84)}
    c = res["panels"]["celtic"]["paternal"]
    assert (c["n"], c["n_classified"]) == (1, 253)


def test_the_engine_m269_name_is_compared_as_r1b():
    panels = ad.analyze_ancient_dna(None, {"status": "resolved", "terminal_haplogroup": "R1b1a2"}, None)["panels"]
    assert (panels["viking"]["paternal"]["lineage"], panels["viking"]["paternal"]["n"]) == ("R1b", 44)
    assert panels["celtic"]["paternal"]["n"] == 203


@pytest.mark.parametrize("y,status", [
    ({"status": "no_y_data", "terminal_haplogroup": "Unknown"}, "not_available"),
    ({"status": "insufficient_y_data", "terminal_haplogroup": "Insufficient Y-chromosome SNPs"}, "not_available"),
    ({"status": "partial", "terminal_haplogroup": "Unknown"}, "not_available"),
    ({"status": "partial", "terminal_haplogroup": "IJK"}, "too_shallow"),
    (None, "not_available"),
])
def test_a_missing_or_shallow_y_call_is_not_compared(y, status):
    res = ad.analyze_ancient_dna(None, y, None)
    assert res["you"]["y"]["status"] == status and res["you"]["y"]["lineage"] is None
    assert all(res["panels"][k]["paternal"]["status"] == status for k in ("viking", "celtic"))


def test_a_lineage_absent_from_the_set_is_reported_as_zero_not_hidden():
    res = ad.analyze_ancient_dna(None, {"status": "pre_ct", "terminal_haplogroup": "A or B"}, None)
    for panel in ("viking", "celtic"):
        p = res["panels"][panel]["paternal"]
        assert (p["status"], p["n"]) == ("compared", 0)


def test_an_mtdna_call_is_compared_with_its_clade():
    res = ad.analyze_ancient_dna(None, None, {"status": "called", "haplogroup": "HV", "under_resolved": True})
    m = res["panels"]["viking"]["maternal"]
    assert m["members"] == ["H", "HV", "V"] and m["n"] == 114 and res["you"]["mt"]["under_resolved"]
    assert res["panels"]["celtic"]["maternal"]["n"] == 197 + 5 + 14
    res = ad.analyze_ancient_dna(None, None, {"status": "no_data", "haplogroup": "Unknown"})
    assert res["you"]["mt"]["status"] == "not_available"
    assert res["panels"]["viking"]["maternal"]["status"] == "not_available"


# ── deep Y: branch by branch ─────────────────────────────────────────────────
def test_the_engine_m269_node_is_translated_to_the_published_name():
    y = {"path": [{"haplogroup": "R1b1a2", "snp_name": "M269", "snp_status": "confirmed"}]}
    assert vr.table_clade(y) == "R1b1a1b"
    y = {"path": [{"haplogroup": "I1a1b1a4a", "snp_name": "Z74", "snp_status": "confirmed"},
                  {"haplogroup": "I1a1b1a4a1", "snp_name": "Y2561", "snp_status": "chip_gap"}]}
    assert vr.table_clade(y) == "I1a1b1a4a"            # the deepest CONFIRMED node, not an inferred one


def test_the_branch_ladder_counts_men_resolved_past_each_split():
    ladder = ad.branch_ladder("viking", "I1a1b1a4a1", "I1")
    assert [(r["clade"], r["n"], r["of"]) for r in ladder] == [
        ("I1", 44, 142), ("I1a", 20, 21), ("I1a1", 14, 20), ("I1a1b", 12, 13), ("I1a1b1", 12, 12),
        ("I1a1b1a", 11, 12), ("I1a1b1a4", 4, 11), ("I1a1b1a4a", 4, 4), ("I1a1b1a4a1", 1, 4)]
    assert [r["marker"] for r in ladder][:5] == ["M253", "S438", "Z2336", "Z2337", "L22"]


def test_the_r1b_ladder_names_the_familiar_markers():
    ladder = {r["clade"]: r for r in ad.branch_ladder("viking", "R1b1a1b1a1a2c1", "R1b")}
    assert ladder["R1b1a1b"]["marker"] == "M269" and ladder["R1b1a1b1a1a2"]["marker"] == "P312"
    assert ladder["R1b1a1b1a1a"]["marker"] == "L151" and ladder["R1b1a1b1a1a2c1"]["marker"] == "L21"
    assert (ladder["R1b1a1b1a1a2"]["n"], ladder["R1b1a1b1a1a2"]["of"]) == (21, 34)


def test_most_iron_age_britons_resolved_past_z290_carry_l21():
    """The Celtic-speaking set is dominated by southern Britain, where R1b-L21 is the common paternal line."""
    ladder = {r["marker"]: r for r in ad.branch_ladder("celtic", "R1b1a1b1a1a2c1a", "R1b")}
    assert (ladder["L21"]["n"], ladder["L21"]["of"]) == (94, 94)
    assert (ladder["Z290"]["n"], ladder["Z290"]["of"]) == (95, 136)
    assert (ladder["DF13"]["n"], ladder["DF13"]["of"]) == (37, 44)


def test_shared_branch_men_are_the_deepest_matches_first():
    men = ad.shared_branch_men("viking", "I1a1b1a4a1")
    assert men[0]["shared"] == "I1a1b1a4a1" and men[0]["country"] == "Sweden"
    assert [m["depth"] for m in men] == sorted((m["depth"] for m in men), reverse=True)
    assert all(m["shared"] != "I" for m in men)          # a bare single letter is not a shared branch


def test_the_deep_walk_follows_reads_below_the_engine_call(tmp_path):
    """Z74 confirmed by the engine; the reads show CTS2208 derived, so the walk reaches I1a1b1a4a1."""
    from tests.unit.test_ancient_dna_marker_reading import make_bam
    rs = make_bam(tmp_path, [("chrY", 8205629, "T", 60, 5),          # Z74, derived T
                             ("chrY", 12097457, "A", 60, 5)])         # CTS2208 (I1a1b1a4a1), derived A
    y = {"path": [{"haplogroup": "I1a1b1a4a", "snp_name": "Z74", "snp_status": "confirmed"}]}
    deep = vr.deep_y_walk(y, None, rs)
    assert deep["start"] == "I1a1b1a4a" and deep["terminal"] == "I1a1b1a4a1"
    # The start is the engine's own confirmed call, so only the branches below it are read: CTS2208 here.
    assert deep["bases_from_reads"] == 1 and not deep["budget_reached"]
    assert deep["path"][0]["clade"] == "I1a1b1a4a1" and deep["path"][0]["derived_markers"] == ["CTS2208"]
    res = ad.analyze_ancient_dna(None, {**y, "status": "resolved", "terminal_haplogroup": "I1a1b1a4a"}, None,
                                    read_source=rs)
    assert res["you"]["y"]["clade"] == "I1a1b1a4a1"
    assert res["panels"]["viking"]["paternal"]["ladder"][-1]["clade"] == "I1a1b1a4a1"


def _tree(name, markers=(), children=()):
    """A synthetic tree node: markers are (name, ancestral, derived) at positions given by `_POS`."""
    return {"haplogroup": name, "markers": [(m, "", 0, a, d) for m, a, d in markers], "children": list(children)}


_POS = {f"m{i}": 1000 + i for i in range(40)}


def _walk(root, reads):
    return vr._best_below(root, {_POS[m]: b for m, b in reads.items()}, _POS)


def test_a_branch_with_disagreeing_markers_is_passed_when_a_child_reads_derived():
    """HG00096's P312: one marker derived, five ancestral; its child reads derived, so the walk goes through."""
    child = _tree("C", [("m10", "A", "G"), ("m11", "C", "T")])
    p = _tree("P", [("m0", "C", "A")] + [(f"m{i}", "G", "A") for i in range(1, 6)], [child])
    path = _walk(_tree("root", [], [p]), {"m0": "A", **{f"m{i}": "G" for i in range(1, 6)}, "m10": "G", "m11": "T"})
    assert [(s["clade"], s["support"]) for s in path] == [("P", "mixed"), ("C", "derived")]
    kept, beyond = vr.split_path(path)
    assert [s["clade"] for s in kept] == ["P", "C"] and beyond == []


def test_a_branch_whose_readable_markers_are_all_ancestral_is_left():
    a = _tree("A", [("m0", "C", "T"), ("m1", "G", "A")], [_tree("A1", [("m2", "C", "T")])])
    b = _tree("B", [("m3", "C", "T")])
    path = _walk(_tree("root", [], [a, b]), {"m0": "C", "m1": "G", "m2": "T", "m3": "T"})
    assert [s["clade"] for s in path] == ["B"]            # A1's derived read does not pull the walk into A


def test_the_path_with_more_derived_markers_wins():
    x = _tree("X", [("m0", "C", "T"), ("m1", "G", "A"), ("m2", "G", "A")])
    y = _tree("Y", [("m3", "C", "T"), ("m4", "C", "T")])
    path = _walk(_tree("root", [], [x, y]), {"m0": "T", "m1": "G", "m2": "G", "m3": "T", "m4": "T"})
    assert [s["clade"] for s in path] == ["Y"]


def test_a_lone_derived_marker_outvoted_at_the_end_is_not_the_terminal():
    q = _tree("Q", [("m2", "C", "T"), ("m3", "G", "A"), ("m4", "G", "A"), ("m5", "G", "A")])
    p = _tree("P", [("m0", "C", "T"), ("m1", "C", "T")], [q])
    path = _walk(_tree("root", [], [p]), {"m0": "T", "m1": "T", "m2": "T", "m3": "G", "m4": "G", "m5": "G"})
    kept, beyond = vr.split_path(path)
    assert [s["clade"] for s in kept] == ["P"] and [s["clade"] for s in beyond] == ["Q"]


def test_unread_branches_are_passed_only_toward_a_derived_descendant():
    found = _tree("U", [("m0", "C", "T")], [_tree("V", [("m1", "C", "T")])])
    path = _walk(_tree("root", [], [found]), {"m1": "T"})
    assert [(s["clade"], s["support"]) for s in path] == [("U", "unread"), ("V", "derived")]
    deep = _tree("U", [("m0", "C", "T")], [_tree("W", [("m1", "C", "T")], [_tree("X", [("m2", "C", "T")],
                                                                                  [_tree("Z", [("m3", "C", "T")])])])])
    assert _walk(_tree("root", [], [deep]), {"m3": "T"}) == []      # more than two unread levels: not searched


def test_c_g_and_a_t_markers_count_when_read_from_reads():
    """Reads are on the plus strand, so a C/G marker is as readable as any other (a chip's strand can be unknown)."""
    node = _tree("L21", [("m0", "C", "G"), ("m1", "A", "T"), ("m2", "C", "T")])
    assert vr._y_vote(node, {_POS["m0"]: "G", _POS["m1"]: "A", _POS["m2"]: "T"}, _POS) == (2, 1, ["m0", "m2"])


def test_without_reads_the_deep_comparison_uses_the_engine_call():
    y = {"status": "resolved", "terminal_haplogroup": "R1b1a2", "confidence": "high",
         "path": [{"haplogroup": "R1b1a2", "snp_name": "M269", "snp_status": "confirmed"}]}
    res = ad.analyze_ancient_dna(None, y, None)
    assert res["you"]["y"]["deep"] is None and res["you"]["y"]["clade"] == "R1b1a1b"
    assert res["panels"]["viking"]["paternal"]["ladder"][-1]["clade"] == "R1b1a1b"


def test_mtdna_subclades_inside_the_call_come_from_the_reference_labels():
    m = ad.analyze_ancient_dna(None, None, {"status": "called", "haplogroup": "H"})["panels"]["viking"]["maternal"]
    labels = {s["label"]: s["n"] for s in m["subclades"]}
    assert labels["H1"] == 39 and sum(labels.values()) == 100


def test_the_y_header_no_longer_explains_an_older_name_for_m269():
    """The main report now names the M269 node R1b1a1b, as the published tree does (lane D's D1), so the page's note about
    the older "R1b1a2" can no longer be true; it is gone (2026-11-23), whatever call reaches the page."""
    from report.pages.ancient_dna import _y_head
    for call in ("R1b1a2", "R1b1a1b"):
        y = {"status": "resolved", "terminal_haplogroup": call, "confidence": "high",
             "path": [{"haplogroup": call, "snp_name": "M269", "snp_status": "confirmed"}]}
        head = _y_head(ad.analyze_ancient_dna(None, y, None)["you"]["y"])
        assert "older ISOGG name" not in head and "M269" in head, call

