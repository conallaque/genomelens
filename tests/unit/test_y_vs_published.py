# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Y caller measured against the published haplogroups of the 1000 Genomes males (`tools/benchmark/y_vs_published.py`, D27).

The comparison is by the published man's most derived SNP and not by clade name (names change between nomenclature versions; SNP names do not). These tests hold the pieces: the published file's format, how a call stands to a SNP in a tree (on the path, below the
terminal clade, elsewhere, not in the tree, no call), the counts, and the driver that builds a small VCF for each man. Synthetic files and a synthetic tree only; the page's numbers are the run on the public files.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest

from tools.benchmark import y_vs_published as P

PUBLISHED = """HG00001 GBR R1b-M269       R1b    | R1b1a2a1a1
HG00002 YRI E1b-M215       E1b    | E1b1a1a1a
HG00003 CHB O3-M122        O3     | O3a2c1a
HG00004 FIN N-M231         N      | N1c1a1a1
this line is not a record
HG00005 GBR R1b-L21        R1b    | R1b1a2a1a2c1
"""

TREE = {"haplogroup": "ROOT", "markers": [], "children": [
    {"haplogroup": "R1", "markers": [("M173", "", 1, "A", "C")], "children": [
        {"haplogroup": "R1b", "markers": [("M343", "", 2, "A", "C")], "withheld_markers": ["M999"], "children": [
            {"haplogroup": "R1b1a", "markers": [("M269", "", 3, "A", "C")], "children": [
                {"haplogroup": "R1b1a1", "markers": [("L21", "", 4, "A", "C")], "children": []}]}]}]},
    {"haplogroup": "E", "markers": [("M96", "", 5, "A", "C")], "children": [
        {"haplogroup": "E1b", "markers": [("M215", "", 6, "A", "C")], "children": []}]},
]}


def _call(path, status="resolved"):
    return {"sample": "S", "path": path, "terminal": path.split(" > ")[-1], "status": status}


@pytest.fixture()
def index():
    return P.TreeIndex(TREE)


def test_the_published_table_is_read_by_its_columns_and_a_line_that_is_not_a_record_is_skipped(tmp_path):
    f = tmp_path / "pub.txt"
    f.write_text(PUBLISHED, encoding="utf-8")
    got = P.parse_published(f)
    assert sorted(got) == ["HG00001", "HG00002", "HG00003", "HG00004", "HG00005"]
    assert got["HG00001"] == {"pop": "GBR", "snp": "M269", "snp_clade_name": "R1b", "high": "R1b", "granular": "R1b1a2a1a1"}
    assert got["HG00003"]["snp"] == "M122" and got["HG00003"]["high"] == "O3", "the published name is kept as it is; the comparison does not use it"


def test_a_marker_belongs_to_its_clade_and_a_withheld_one_still_does(index):
    assert index.marker_clades["M269"] == {"R1b1a"} and index.marker_clades["M999"] == {"R1b"}
    assert index.below("R1") == {"R1b", "R1b1a", "R1b1a1"} and index.below("R1b1a1") == frozenset() and index.below("ROOT") >= {"E1b", "R1b1a1"}


@pytest.mark.parametrize("path,status,snp,expected", [
    ("ROOT > R1 > R1b > R1b1a", "resolved", "M269", "reached_or_deeper"),            # the SNP's clade is the terminal
    ("ROOT > R1 > R1b > R1b1a > R1b1a1", "under_resolved", "M269", "reached_or_deeper"),  # the call goes below it
    ("ROOT > R1 > R1b > R1b1a", "resolved", "L21", "shallower"),                      # the SNP's clade lies below the terminal
    ("ROOT > R1 > R1b", "resolved", "L21", "shallower"),
    ("ROOT > E > E1b", "resolved", "M269", "disagrees_other_lineage"),               # another lineage altogether
    ("ROOT > R1 > R1b > R1b1a", "resolved", "M215", "disagrees_other_lineage"),
    ("ROOT > R1 > R1b > R1b1a > R1b1a1", "resolved", "M343X", "disagrees_same_lineage"),   # a sibling branch of the same major lineage (added below)
    ("ROOT > R1 > R1b > R1b1a", "resolved", "Z9999", "snp_not_in_tree"),
    ("ROOT > R1 > R1b > R1b1a", "partial", "M269", "no_call"),
    ("", "resolved", "M269", "no_call"),
    ("ROOT > R1 > R1b", "resolved", "M999", "reached_or_deeper"),                     # a withheld marker still names its clade
])
def test_how_a_call_stands_to_the_published_snp(index, path, status, snp, expected):
    if snp == "M343X":
        index.marker_clades["M343X"] = {"R1c"}          # a clade of the same major lineage that is neither on the path nor below it
    assert P.relate(index, _call(path, status), snp) == expected


def test_a_name_the_tree_files_under_another_lineage_than_the_published_table_gives_it_is_a_conflict_of_names_and_not_of_calls(index):
    """S211 is R1b in the published table and a clade of I1 in the engine's table: the name is used for two SNPs. A man's call is not judged by it."""
    index.marker_clades["S211"] = {"I1a2"}
    index.children["ROOT"].append("I1a2")
    assert P.relate(index, _call("ROOT > R1 > R1b > R1b1a"), "S211", "R1b") == "snp_name_conflict"
    assert P.relate(index, _call("ROOT > R1 > R1b > R1b1a"), "S211") == "disagrees_other_lineage", "without the published clade the name is taken at its word"
    index.marker_clades["S211"] = {"I1a2", "R1b1a"}     # a name that is also an R1b marker is judged by the R1b one
    assert P.relate(index, _call("ROOT > R1 > R1b > R1b1a"), "S211", "R1b") == "reached_or_deeper"


def test_a_man_without_a_published_row_or_with_an_error_is_left_out_and_the_rest_are_classified(index):
    published = {"HG00001": {"pop": "GBR", "snp": "M269", "snp_clade_name": "R1b", "high": "R1b", "granular": "x"}, "HG00002": {"pop": "YRI", "snp": "M215", "snp_clade_name": "E1b", "high": "E1b", "granular": "y"}}
    calls = [{"sample": "HG00001", "path": "ROOT > R1 > R1b > R1b1a", "status": "resolved"}, {"sample": "HG00002", "path": "ROOT > R1 > R1b", "status": "resolved"},
             {"sample": "HG00099", "path": "ROOT > E", "status": "resolved"}, {"sample": "HG00001", "error": "boom"}]
    rows = P.classify(calls, published, index)
    assert [(r["sample"], r["relation"]) for r in rows] == [("HG00001", "reached_or_deeper"), ("HG00002", "disagrees_other_lineage")]


def test_the_summary_counts_by_relation_and_by_published_group():
    rows = [{"high": "R1b", "relation": "reached_or_deeper"}, {"high": "R1b", "relation": "shallower"}, {"high": "E1b", "relation": "disagrees_same_lineage"}, {"high": "R1b", "relation": "reached_or_deeper"}]
    s = P.summarize(rows)
    assert s["men"] == 4 and s["relations"] == {**dict.fromkeys(P.RELATIONS, 0), "reached_or_deeper": 2, "shallower": 1, "disagrees_same_lineage": 1}
    assert list(s["by_group"]) == ["R1b", "E1b"] and s["by_group"]["R1b"] == {"men": 3, **dict.fromkeys(P.RELATIONS, 0), "reached_or_deeper": 2, "shallower": 1}


def test_a_table_marker_names_its_clade_when_the_clade_is_a_node_and_is_ignored_when_it_is_not(index):
    idx = P.TreeIndex(TREE, [("E", "M96X"), ("E1b", "M215X"), ("NOT_A_NODE", "M1X")])
    assert idx.marker_clades["M96X"] == {"E"} and idx.marker_clades["M215X"] == {"E1b"} and "M1X" not in idx.marker_clades
    assert P.relate(idx, _call("ROOT > E > E1b"), "M96X") == "reached_or_deeper" and P.relate(idx, _call("ROOT > E"), "M215X") == "shallower"


def test_the_engines_own_tree_and_table_hold_the_published_snps_the_comparison_depends_on():
    from ancestry import y_haplogroup as Y
    from core import y_phylogeny
    idx = P.TreeIndex(Y.HAPLOGROUP_TREE, ((hg, m) for hg, m, _p, _a, _d in y_phylogeny.position_rows()))
    assert len(idx.marker_clades) > 50_000
    for snp in ("M269", "M343", "M96", "M122", "M231"):
        assert idx.marker_clades.get(snp), snp


# ── the driver ───────────────────────────────────────────────────────────────

def _phase3(tmp_path) -> Path:
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tm1\tm2\tm3\n"
    rows = [("100", "A", "C", ["1", "0", "."]), ("200", "G", "T", ["0", "0", "1"]), ("300", "A", "AT", ["1", "1", "1"]), ("400", "C", "G,T", ["1", "0", "0"]), ("500", "T", "G", ["0", "1", "0"])]
    body = "".join(f"Y\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t" + "\t".join(g) + "\n" for p, r, a, g in rows)
    path = tmp_path / "p3.vcf.gz"
    with gzip.open(path, "wt", encoding="ascii") as fh:
        fh.write(head + body)
    return path


def _stub(calls):
    def call(path, build):
        text = Path(path).read_text(encoding="ascii")
        calls.append((Path(path).name, build, [[f[1], f[3], f[4], f[9].split(":")[0]] for f in (ln.split("\t") for ln in text.splitlines() if ln and not ln.startswith("#"))]))
        return {"terminal": "T", "path": "ROOT > T", "status": "resolved"}
    return call


def test_the_driver_writes_each_man_his_single_base_calls_and_calls_him(tmp_path, monkeypatch):
    from tools.benchmark import validate_y_grch37 as V
    seen: list = []
    monkeypatch.setattr(V, "call", _stub(seen))
    out = tmp_path / "men.jsonl"
    assert P.run_men(_phase3(tmp_path), out, tmp_path / "tmp", "with_ref", batch=2) == 3
    by_man = {name: rows for name, _b, rows in seen}
    assert by_man["m1.vcf"] == [["100", "A", "C", "1"], ["200", "G", "T", "0"], ["500", "T", "G", "0"]], "the indel and the multi-allelic site are skipped; a missing genotype is skipped; a reference call is kept"
    assert by_man["m2.vcf"] == [["100", "A", "C", "0"], ["200", "G", "T", "0"], ["500", "T", "G", "1"]]
    assert by_man["m3.vcf"] == [["200", "G", "T", "1"], ["500", "T", "G", "0"]]
    assert {b for _n, b, _r in seen} == {"grch37"}
    assert [json.loads(line)["sample"] for line in out.read_text().splitlines()] == ["m1", "m2", "m3"]
    left = list((tmp_path / "tmp").glob("*"))
    assert not [f for f in left if f.name.endswith("vcf")], "each man's file is deleted after the call"


def test_the_alt_only_driver_keeps_only_the_alt_calls_and_a_rerun_skips_the_men_already_called(tmp_path, monkeypatch):
    from tools.benchmark import validate_y_grch37 as V
    seen: list = []
    monkeypatch.setattr(V, "call", _stub(seen))
    out = tmp_path / "men.jsonl"
    p3 = _phase3(tmp_path)
    assert P.run_men(p3, out, tmp_path / "tmp", "alt_only", batch=5, limit=2) == 2
    assert {name: rows for name, _b, rows in seen}["m1.vcf"] == [["100", "A", "C", "1"]]
    seen.clear()
    assert P.run_men(p3, out, tmp_path / "tmp", "alt_only", batch=5) == 1 and [n for n, _b, _r in seen] == ["m3.vcf"]


def test_a_man_whose_call_fails_is_recorded_with_the_error_and_the_others_go_on(tmp_path, monkeypatch):
    from tools.benchmark import validate_y_grch37 as V

    def call(path, build):
        if Path(path).name == "m2.vcf":
            raise ValueError("bad frame")
        return {"terminal": "T", "path": "ROOT > T", "status": "resolved"}
    monkeypatch.setattr(V, "call", call)
    out = tmp_path / "men.jsonl"
    P.run_men(_phase3(tmp_path), out, tmp_path / "tmp")
    rows = [json.loads(line) for line in out.read_text().splitlines()]
    assert [r["sample"] for r in rows] == ["m1", "m2", "m3"] and rows[1]["error"].startswith("ValueError") and "error" not in rows[0]


# ── the backbone scan and the page ───────────────────────────────────────────

PUB = {"a": {"snp": "M269", "snp_clade_name": "R1b", "pop": "GBR", "high": "R1b", "granular": "x"},
       "b": {"snp": "M343", "snp_clade_name": "R1b", "pop": "GBR", "high": "R1b", "granular": "x"},
       "c": {"snp": "M96", "snp_clade_name": "E", "pop": "YRI", "high": "E", "granular": "x"},
       "d": {"snp": "NOPE", "snp_clade_name": "R1b", "pop": "GBR", "high": "R1b", "granular": "x"}}


def test_a_man_is_under_the_clade_of_his_published_snp_and_every_clade_above_it(index):
    parent = P.parents(TREE)
    assert parent == {"R1": "ROOT", "R1b": "R1", "R1b1a": "R1b", "R1b1a1": "R1b1a", "E": "ROOT", "E1b": "E"}
    idx = P.TreeIndex(TREE, [("E", "M96")])
    under = P.members(PUB, {"a", "b", "c", "d"}, idx, parent)
    assert under["R1b1a"] == {"a"} and under["R1b"] == {"a", "b"} and under["R1"] == {"a", "b"} and under["ROOT"] == {"a", "b", "c"}
    assert under["E"] == {"c"} and "d" not in set().union(*under.values()), "a published SNP the tree does not hold places no man"
    assert P.members(PUB, {"a"}, idx, parent)["ROOT"] == {"a"}, "only the men of the call set"


def _scan_vcf(tmp_path) -> Path:
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\n"
    rows = [("100", "A", "C", ["1", "1", "0"]),            # M1: derived (C) in a and b
            ("200", "G", "T", ["0", "0", "0"]),            # M2: ancestral (G) in a and b
            ("300", "T", "G", ["1", ".", "0"])]            # M4: derived in a, missing in b
    body = "".join(f"Y\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t" + "\t".join(g) + "\n" for p, r, a, g in rows)
    path = tmp_path / "scan.vcf.gz"
    with gzip.open(path, "wt", encoding="ascii") as fh:
        fh.write(head + body)
    return path


def test_the_backbone_scan_reads_each_marker_in_the_men_of_its_node_and_a_missing_site_reads_the_reference(tmp_path):
    under = {"R1": {"a", "b"}, "R1b": {"a", "b"}, "E": {"c"}}
    backbone = [{"node": "R1", "marker": "M1", "pos": 100, "ancestral_allele": "A", "derived_allele": "C"},
                {"node": "R1", "marker": "M2", "pos": 200, "ancestral_allele": "G", "derived_allele": "T"},
                {"node": "R1b", "marker": "M3", "pos": 250, "ancestral_allele": "T", "derived_allele": "C"},        # no record in the call set; the reference base is the derived one
                {"node": "R1b", "marker": "M4", "pos": 300, "ancestral_allele": "T", "derived_allele": "G"},
                {"node": "E", "marker": "M5", "pos": 400, "ancestral_allele": "A", "derived_allele": "G"}]            # no record; the reference base is the ancestral one
    bases = {250: "C", 400: "A"}
    scan = {(s["node"], s["marker"]): s for s in P.scan_backbone(under, backbone, _scan_vcf(tmp_path), lambda pos: bases.get(pos, "N"))}
    assert (scan[("R1", "M1")]["derived"], scan[("R1", "M1")]["ancestral"], scan[("R1", "M1")]["no_record"]) == (2, 0, False)
    assert (scan[("R1", "M2")]["derived"], scan[("R1", "M2")]["ancestral"]) == (0, 2)
    assert (scan[("R1b", "M3")]["derived"], scan[("R1b", "M3")]["no_record"], scan[("R1b", "M3")]["hg19_base"]) == (2, True, "C")
    assert (scan[("R1b", "M4")]["derived"], scan[("R1b", "M4")]["missing"]) == (1, 1)
    assert (scan[("E", "M5")]["derived"], scan[("E", "M5")]["ancestral"], scan[("E", "M5")]["no_record"]) == (0, 1, True)
    assert [(s["node"], s["marker"]) for s in P.flagged(list(scan.values()), minimum_men=1)] == [("E", "M5"), ("R1", "M2")], "derived in under half of the men of the node"
    assert [(s["node"], s["marker"]) for s in P.flagged(list(scan.values()), minimum_men=2)] == [("R1", "M2")], "a node of one man is not judged at a minimum of two"


EVIDENCE = json.loads(P.JSON_PATH.read_text(encoding="utf-8"))


def test_the_page_is_the_rendering_of_the_committed_json():
    assert P.MD_PATH.read_text(encoding="utf-8") == P.render_markdown(EVIDENCE)
    assert P.main(["--check"]) == 0


def test_the_committed_counts_add_up():
    assert EVIDENCE["sources"]["phase3"]["file"].startswith("ALL.chrY.phase3") and len(EVIDENCE["sources"]["published"]["sha256"]) == 64
    for run in EVIDENCE["runs"]:
        s = run["summary"]
        assert sum(s["relations"].values()) == s["men"] == sum(g["men"] for g in s["by_group"].values()) == 1233
        for k in P.RELATIONS:
            assert s["relations"][k] == sum(g[k] for g in s["by_group"].values()), k
        assert run["judged"] == sum(s["relations"][k] for k in ("reached_or_deeper", "shallower", "disagrees_same_lineage", "disagrees_other_lineage"))
        for rel in P.LISTED:
            assert len(run["listed"][rel]) == s["relations"][rel], rel
    bs = EVIDENCE["backbone_scan"]
    assert bs["markers"] == len(bs["all"]) == 74
    assert [s for s in bs["all"] if s["men"] >= 4 and s["derived"] < 0.5 * s["men"]] == bs["flagged"] and all(s["derived"] + s["ancestral"] + s["other"] + s["missing"] == s["men"] for s in bs["all"])


def test_a_group_no_judged_man_of_which_reaches_the_published_snp_is_named_with_where_the_caller_stops_them():
    base = {"men": 6, **dict.fromkeys(P.RELATIONS, 0)}
    run = {"tree": "T", "judged": 6, "summary": {"men": 6, "relations": {**dict.fromkeys(P.RELATIONS, 0), "shallower": 6}, "by_group": {"R1a": {**base, "shallower": 6}}},
           "listed": {**{rel: [] for rel in P.LISTED}, "shallower": [{"published_group": "R1a", "terminal": "R1", "sample": f"m{i}", "pop": "X", "published_snp": "S", "published_granular": "g", "status": "resolved", "confidence": "high"} for i in range(6)]}}
    e = {"lane": "Lane D", "date": "d", "milestone": "D27", "variant": "with_ref", "runs": [run, run],
         "sources": {"published": {"file": "p", "bytes": 1, "sha256": "0" * 64}, "phase3": {"file": "v", "bytes": 1, "sha256": "1" * 64}, "hg19": {"file": "h", "bytes": 1, "sha256": "2" * 64}},
         "backbone_scan": {"markers": 0, "flagged": [], "all": []}}
    page = P.render_markdown(e)
    assert "No judged man of R1a reaches the published SNP (6 of 6): the caller stops them at R1 (6)." in page
    assert "## The same men, called by more than one version of the code" in page
