# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mitochondrial panel must not call a J-lineage person M (D17, 2026-11-24).

T489C is carried by haplogroup M and also by J (and by the odd U), so on its own it cannot confirm M. The panel's M node used to be confirmed by
any one of its two markers, and a person with J's 489C and the ancestral C at 10400 was called M, an Asian macro-lineage, for a European lineage.
Found by running the engine's panel on the 2,495 public 1000 Genomes founders against the program's own HaploGrep 3 (50 of 50 J founders). The
fixtures below are the 20 panel bases of real public founders (1000 Genomes phase 3 mitochondrial calls), in position order, with their
HaploGrep 3 haplogroup; nobody's own data."""
from __future__ import annotations

import pandas as pd
import pytest

from ancestry import mt_haplogroup as M
from core import assay

POSITIONS = (489, 4580, 4917, 6221, 7028, 8994, 9055, 10398, 10400, 10463, 11251, 12308, 12705, 13368, 13708, 14766, 14905, 15607, 15928, 16223)
#: sample, HaploGrep 3 haplogroup, the base at each of POSITIONS
FOUNDERS = {
    "J": ("HG00101", "J1c3g", "CGATTGAGCTGACGATGAGC"),
    "M": ("HG00403", "M7b1a1d", "CGATTGGGTTAATGGTGAGT"),
    "H": ("HG00096", "H16a1", "TGATCGGACTAACGGCGAGC"),
    "T": ("HG00097", "T2f1a1", "TGGTTGGACCGACAGTAGAC"),
    "U": ("HG00109", "U4a2", "TGATTGGACTAGCGGTGAGC"),
    "K": ("HG00121", "K1a4g", "TGATTGAGCTAGCGGTGAGC"),
    "L": ("HG00554", "L1b1a3", "TGATTGGGCTAATGGTGAGT"),
}


def table(bases: str, drop: tuple[int, ...] = ()) -> pd.DataFrame:
    rows = [{"rsid": f"MT{p}", "chrom": "MT", "pos": p, "genotype": b, "source": "explicit", "depth": 30}
            for p, b in zip(POSITIONS, bases, strict=True) if p not in drop]
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype", "source", "depth"]).set_index("rsid")
    df.attrs["build"] = "grch38"
    return assay.stamp(df, assay.WGS)


def swap(bases: str, pos: int, base: str) -> str:
    i = POSITIONS.index(pos)
    return bases[:i] + base + bases[i + 1:]


@pytest.mark.parametrize("lineage,expected", [("J", "J"), ("M", "M"), ("H", "H"), ("T", "T"), ("U", "U"), ("K", "K"), ("L", "Unknown")])
def test_each_public_founder_is_called_as_their_own_lineage_and_an_african_one_is_not_called_at_all(lineage, expected):
    _sample, _hg, bases = FOUNDERS[lineage]
    got = M.analyze_mt_haplogroup(table(bases))
    assert got["haplogroup"] == expected, (lineage, got["haplogroup"], got["haplogroup_path"])


def test_a_j_lineage_with_489c_and_the_ancestral_10400_is_not_m_and_its_path_runs_through_jt():
    got = M.analyze_mt_haplogroup(table(FOUNDERS["J"][2]))
    assert got["haplogroup"] != "M" and "M" not in got["haplogroup_path"].split(" > ")
    assert got["haplogroup_path"].split(" > ")[-3:] == ["R", "JT", "J"]


def test_m_needs_its_own_marker_489c_alone_is_not_m():
    j = FOUNDERS["J"][2]
    assert j[POSITIONS.index(489)] == "C" and j[POSITIONS.index(10400)] == "C"
    assert M.analyze_mt_haplogroup(table(j))["haplogroup"] != "M"
    # the same 489C with 10400 not read at all: the panel cannot tell J from M, so it does not call M
    got = M.analyze_mt_haplogroup(table(FOUNDERS["M"][2], drop=(10400,)))
    assert got["haplogroup"] != "M"
    assert M.analyze_mt_haplogroup(table(FOUNDERS["M"][2]))["haplogroup"] == "M"


def test_m_is_still_called_from_10400t_when_489_reads_ancestral():
    m = swap(FOUNDERS["M"][2], 489, "T")
    got = M.analyze_mt_haplogroup(table(m))
    assert got["haplogroup"] == "M"


def test_the_requirement_names_markers_the_node_really_has():
    node = next(n for n in M._tree_nodes(M.MT_TREE) if n["haplogroup"] == "M")
    names = {m[0] for m in node["markers"]}
    for haplogroup, required in M.NODE_REQUIRES.items():
        n = next(x for x in M._tree_nodes(M.MT_TREE) if x["haplogroup"] == haplogroup)
        assert set(required) <= {m[0] for m in n["markers"]}, f"{haplogroup} requires a marker it does not carry"
    assert "T489C" in names and "C10400T" in names


# ── the committed check supports the rule, and shows what it changed ───────────────────────────────────────────────────────────────────

def _committed(name: str) -> dict:
    import json
    from pathlib import Path
    return json.loads((Path(__file__).resolve().parents[2] / "docs" / "evidence" / name).read_text(encoding="utf-8"))


def test_the_committed_check_supports_each_required_marker_and_shows_why_the_other_is_not_enough():
    r = _committed("MT-PANEL-CHECK.json")
    assert r["founders_compared"] == 2495
    assert set(r["required_markers"]) == set(M.NODE_REQUIRES) == {"M", "R"}
    for node, required in M.NODE_REQUIRES.items():
        d = r["required_markers"][node]
        for marker, m in d["markers"].items():
            if marker in required:
                # the clade carries it (all but a rare back mutation) and almost nobody outside does
                assert m["clade_carrying_it"] >= 0.99 * d["clade_founders"], f"{node} {marker}"
                assert m["outside_carrying_it"] <= 0.002 * d["founders_outside"], f"{node} {marker}"
        others = [m for m in d["markers"].values() if not m["required"]]
        assert any(m["outside_carrying_it"] >= 10 * max(1, d["markers"][next(iter(required))]["outside_carrying_it"]) for m in others), \
            f"{node}: no other marker is carried outside the clade much more than the required one, so the requirement would not be needed"


def test_the_committed_check_supports_each_exclusion_marker():
    r = _committed("MT-PANEL-CHECK.json")
    assert set(r["exclusion_markers"]) == set(M.NODE_EXCLUDED_BY)
    for node, excluded_by in M.NODE_EXCLUDED_BY.items():
        d = r["exclusion_markers"][node]
        for marker in excluded_by:
            m = d["markers"][marker]
            assert m["clade_carrying_it"] == 0, f"{node} lineages carry {marker}, which excludes the node"
            assert m["african_carrying_it"] >= 0.95 * d["african_founders"], f"{marker} is not carried by the African trunk"


def test_the_committed_before_and_after_show_what_each_step_changed():
    def pairs(r):
        return {(p["whole_genome_lineage"], p["panel_call"]): p["founders"] for p in r["result"]["wrong_clade_pairs"]}
    d17, d18, now = _committed("MT-PANEL-CHECK-BEFORE-D17.json"), _committed("MT-PANEL-CHECK-BEFORE-D18.json"), _committed("MT-PANEL-CHECK.json")
    # D17: a J lineage was called M (50 of 50); the engine's own comparison found 54 founders inconsistent, and 3 after the fix
    assert pairs(d17)[("J", "M")] == 50 and ("J", "M") not in pairs(d18) and ("J", "M") not in pairs(now)
    assert d17["result"]["all"]["within_false"]["k"] == 54 and d18["result"]["all"]["within_false"]["k"] == 3
    # D18: an African lineage was called X, R or W; 109 of the 127 African founders the panel named were wrong, and 6 of 23 after
    assert (pairs(d18)[("L", "X")], pairs(d18)[("L", "R")], pairs(d18)[("L", "W")]) == (101, 12, 4)
    def africans(r):
        return r["result"]["by_superpopulation"]["AFR"]["clade_wrong_of_the_called"]
    assert (africans(d18)["k"], africans(d18)["n"]) == (109, 127) and (africans(now)["k"], africans(now)["n"]) == (6, 23)
    def wrong(r):
        return r["result"]["all"]["clade_wrong_of_the_called"]
    assert (wrong(d18)["k"], wrong(d18)["n"]) == (126, 1759) and (wrong(now)["k"], wrong(now)["n"]) == (13, 1645)
    # what it cost: one correct call became no call (a U6 lineage with a back mutation at 12705), and 113 wrong calls became no call
    def ok(r):
        return r["result"]["all"]["clade_consistent"]["k"]
    assert ok(d18) - ok(now) == 1
    assert now["result"]["all"]["clade_no_call"]["k"] - d18["result"]["all"]["clade_no_call"]["k"] == 114


def test_the_committed_markdown_is_what_the_tool_renders_from_the_committed_numbers():
    from pathlib import Path

    from tools.benchmark import validate_mt_panel as T
    evidence = Path(__file__).resolve().parents[2] / "docs" / "evidence"
    for stem in ("MT-PANEL-CHECK", "MT-PANEL-CHECK-BEFORE-D18", "MT-PANEL-CHECK-BEFORE-D17"):
        assert T.render_markdown(_committed(f"{stem}.json")) == (evidence / f"{stem}.md").read_text(encoding="utf-8"), stem


# ── the African trunk (D18): X, R and W each rested on one marker that the L trunk carries ──────────────────────────────────────────────

#: a public founder whose whole-genome haplogroup is African (L) and whom the panel used to name X, R or W, with the call the panel should make now
TRUNK = {
    "L3e1e2, was X": ("HG01095", "TGACTGGGCTAATGGTGAGT"),
    "L2d1, was R": ("HG02545", "TGATTGGGCTAATGGTGAGC"),
    "L2e1a, was W": ("HG03367", "TGATTAGGCTAATGATGAGT"),
}
#: founders the new rules must leave alone: real X and W lineages, and B and F lineages inside R
KEPT = {"X": ("HG00100", "X2b8", "TGACTGGACTAATGATGAGT"), "W": ("HG00148", "W5a2", "TGATTAGACTAATGGTGAGT"),
        "R": ("HG00542", "B5a1c1a", "TGATTGGGCTAACGGTGAGC")}


@pytest.mark.parametrize("case", sorted(TRUNK))
def test_an_african_lineage_is_not_named_x_r_or_w_from_one_marker_the_trunk_carries(case):
    _sample, bases = TRUNK[case]
    got = M.analyze_mt_haplogroup(table(bases))
    assert got["haplogroup"] == "Unknown", (case, got["haplogroup"], got["haplogroup_path"])


@pytest.mark.parametrize("call", sorted(KEPT))
def test_a_real_x_w_and_r_lineage_is_still_named(call):
    _sample, _hg, bases = KEPT[call]
    assert M.analyze_mt_haplogroup(table(bases))["haplogroup"] == call


def test_r_needs_its_own_marker_12705c_and_the_homoplasic_16223c_alone_does_not_make_r():
    _s, _hg, b = KEPT["R"]
    assert b[POSITIONS.index(12705)] == "C" and b[POSITIONS.index(16223)] == "C"
    assert M.analyze_mt_haplogroup(table(b))["haplogroup"] == "R"
    assert M.analyze_mt_haplogroup(table(swap(b, 12705, "T")))["haplogroup"] != "R", "12705 reads ancestral: not R, whatever 16223 says"
    assert M.analyze_mt_haplogroup(table(b, drop=(12705,)))["haplogroup"] != "R", "12705 not read: 16223C alone cannot make R"
    # and an R-clade person whose input lacks 12705 still reaches a descendant by the descendant's own markers
    assert M.analyze_mt_haplogroup(table(FOUNDERS["H"][2], drop=(12705,)))["haplogroup"] == "H"


@pytest.mark.parametrize("call", ["X", "W"])
def test_x_and_w_are_excluded_by_the_trunks_a10398g_which_neither_lineage_carries(call):
    _s, _hg, b = KEPT[call]
    assert b[POSITIONS.index(10398)] == "A"
    assert M.analyze_mt_haplogroup(table(b))["haplogroup"] == call
    assert M.analyze_mt_haplogroup(table(swap(b, 10398, "G")))["haplogroup"] != call


def test_the_exclusions_name_markers_the_panel_carries_and_stay_off_the_nodes_they_do_not_apply_to():
    flat = {m["name"] for m in M.MTDNA_MARKERS}
    for haplogroup, excluded_by in M.NODE_EXCLUDED_BY.items():
        assert haplogroup in {n["haplogroup"] for n in M._tree_nodes(M.MT_TREE)}
        assert set(excluded_by) <= flat, f"{haplogroup} is excluded by a marker the panel does not carry"
    assert set(M.NODE_EXCLUDED_BY) == {"X", "W"}, "J carries 10398G itself, so no rule may exclude J, JT or R by it"
