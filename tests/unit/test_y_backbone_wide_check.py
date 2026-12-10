# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The wider check of E-258's six withheld votes (`tools/benchmark/y_backbone_wide_check.py`, `docs/evidence/Y-BACKBONE-WIDE-CHECK.md`).

The sites it reads are the caller's; a man is placed by the table and never by one of the six markers under test; the readers count what they say; the page is the rendering of the JSON; and the committed result says what E-258
relies on: no man of a node is derived at a marker the caller withholds there, while the markers it keeps separate the nodes.

Synthetic files only. The real ones are read when `GENOMELENS_PHASE3_CHRY`, `GENOMELENS_Y_STRICT_MASK` and `GENOMELENS_HG19_CHRY` name them.
"""
from __future__ import annotations

import gzip
import json
import os
from pathlib import Path

import pytest

from ancestry import y_haplogroup as Y
from tools.benchmark import y_backbone_wide_check as W

EVIDENCE = json.loads(W.JSON_PATH.read_text(encoding="utf-8"))
WITHHELD = {("E", "M66"), ("E", "M155"), ("E", "M156"), ("J", "M280"), ("J", "M289"), ("O", "M297")}


def test_the_sites_are_the_callers_six_withheld_votes_and_the_nodes_other_markers():
    roles = {(s["node"], s["marker"]): s["role"] for s in W.sites()}
    assert {k for k, role in roles.items() if role == "withheld"} == WITHHELD == {k for k in Y._BACKBONE_EXCLUDED if k[0] in W.GROUPS}
    assert {k for k, role in roles.items() if role == "control"} == {("J", "M304"), ("O", "M1530")}
    for s in W.sites():
        literal = next(m for n in Y._iter_nodes(Y._BACKBONE) if n["haplogroup"] == s["node"] for m in n["markers"] if m[0] == s["marker"])
        assert (s["grch37"], s["ancestral"], s["derived"]) == (int(literal[2]), literal[3].upper(), literal[4].upper())


def test_four_of_the_six_markers_are_independently_placed_by_dbsnp_at_the_backbones_own_position_and_two_are_not():
    """The coordinate the check reads is the backbone's. dbSNP gave four of the rsIDs a GRCh37 position of its own (the registry's `original_pos`); it equals the backbone's. M155 and M156 have no rsID: only the literal places them."""
    by_marker = {s["marker"]: s for s in W.sites()}
    for m in ("M66", "M280", "M289", "M297", "M304"):
        assert by_marker[m]["rsid"] and by_marker[m]["dbsnp_grch37"] == by_marker[m]["grch37"], m
    for m in ("M155", "M156", "M1530"):
        assert by_marker[m]["rsid"] is None and by_marker[m]["dbsnp_grch37"] is None, m


def test_the_table_places_men_and_none_of_the_six_markers_under_test_is_a_table_position():
    groups = W.table_groups()
    assert all(len(groups[g]) > 100 for g in W.GROUPS)
    assert all(len(d) == 1 and d in "ACGT" for g in W.GROUPS for derived in groups[g].values() for d in derived)
    for s in W.sites():
        in_table = [g for g in W.GROUPS if s["grch37"] in groups[g]]
        assert in_table == ([] if s["role"] == "withheld" else [s["node"]]), s


@pytest.mark.parametrize("hits,expected", [
    ({"E": 300, "J": 2, "O": 1}, "E"), ({"E": 0, "J": 120, "O": 5}, "J"), ({"E": 1, "J": 0, "O": 60}, "O"),
    ({"E": 9, "J": 0, "O": 0}, "other"), ({"E": 0, "J": 0, "O": 0}, "other"),
    ({"E": 10, "J": 2, "O": 0}, "E"), ({"E": 10, "J": 3, "O": 0}, "mixed"), ({"E": 100, "J": 90, "O": 0}, "mixed")])
def test_a_man_is_placed_by_the_clade_with_the_most_table_markers_and_only_when_it_is_clear(hits, expected):
    assert W.place(hits) == expected


GROUPS = {"E": {100: frozenset("A"), 200: frozenset("C")}, "J": {300: frozenset("G")}, "O": {}}
WATCHED = [{"marker": "MX", "node": "E", "role": "withheld", "grch37": 500, "ancestral": "T", "derived": "C"},
           {"marker": "MY", "node": "J", "role": "control", "grch37": 600, "ancestral": "A", "derived": "G"},
           {"marker": "MZ", "node": "O", "role": "withheld", "grch37": 700, "ancestral": "A", "derived": "G"},
           {"marker": "MW", "node": "O", "role": "withheld", "grch37": 800, "ancestral": "A", "derived": "G"}]


def _line(pos, ref, alt, genotype, fmt="GT:DP"):
    return f"Y\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\t{fmt}\t{genotype}\n"


def test_one_genome_homozygous_calls_at_table_positions_count_and_heterozygous_ones_do_not():
    lines = [_line(100, "G", "A", "1/1:30"), _line(200, "T", "C", "0/1:30"), _line(300, "A", "G", "1", fmt="GT"),
             _line(500, "T", "C", "0/1:30"), _line(600, "A", "G", "0/0:30"), _line(700, "A", "C", "1/1:30"), _line(800, "A", "G", "./.:0"),
             "short line\n"]
    got = W.scan_genome(lines, GROUPS, WATCHED)
    assert got["hits"] == {"E": 1, "J": 1, "O": 0}, "100 (homozygous) and 300 (haploid, a bare GT) count; 200 is heterozygous"
    assert got["reads"] == {"MX": "derived (het)", "MY": "ancestral", "MZ": "other", "MW": "no record"}
    assert got["y_records"] == 7


def test_one_genome_multiallelic_sites_count_the_allele_the_table_names():
    got = W.scan_genome([_line(100, "G", "T,A", "2/2:30"), _line(100, "G", "T,A", "1/1:30")], GROUPS, WATCHED)
    assert got["hits"] == {"E": 1, "J": 0, "O": 0}


def _write_gz(path: Path, text: str) -> Path:
    with gzip.open(path, "wt", encoding="ascii") as fh:
        fh.write(text)
    return path


def _phase3(tmp_path) -> Path:
    head = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tm1\tm2\tm3\tm4\n"
    rows = [("100", "G", "A", ["1", "1", "0", "0"]), ("200", "T", "C", ["1", "0", "0", "0"]), ("300", "A", "G", ["0", "0", "1", "0"]),
            ("400", "C", "T", ["0", "0", "0", "0"]), ("500", "T", "C", ["1", "0", ".", "0"]), ("600", "A", "G", ["0", "0", "1", "0"]), ("650", "A", "G", ["0", "0", "0", "0"])]
    body = "".join(f"Y\t{p}\t.\t{r}\t{a}\t.\tPASS\t.\tGT\t" + "\t".join(g) + "\n" for p, r, a, g in rows)
    return _write_gz(tmp_path / "p3.vcf.gz", head + body)


def test_the_phase_3_reader_counts_hits_per_man_and_reads_each_watched_site(tmp_path):
    scan = W.scan_phase3(_phase3(tmp_path), GROUPS, WATCHED)
    assert scan["names"] == ["m1", "m2", "m3", "m4"]
    assert scan["hits"] == {"E": [2, 1, 0, 0], "J": [0, 0, 1, 0], "O": [0, 0, 0, 0]}
    assert scan["reads"]["MX"] == ["derived", "ancestral", "no record", "ancestral"], "a missing genotype is not a read"
    assert scan["reads"]["MY"] == ["ancestral", "ancestral", "derived", "ancestral"]
    assert scan["reads"]["MZ"] == ["no record"] * 4 and scan["records"]["MZ"] == [] and len(scan["records"]["MX"]) == 1
    assert scan["positions"] == [100, 200, 300, 400, 500, 600, 650]


def test_the_phase_3_facts_say_what_the_mask_the_reference_and_the_neighbors_say(tmp_path, monkeypatch):
    monkeypatch.setattr(W, "MINIMUM_HITS", 1)
    mask = "P" * 1000
    mask = mask[:690] + "N" + mask[691:]                       # a base the mask excludes, beside position 700
    ref = ["A"] * 1000
    ref[499] = "T"                                             # position 500
    mask_path = _write_gz(tmp_path / "mask.fa.gz", ">Y\n" + mask + "\n")
    ref_path = _write_gz(tmp_path / "ref.fa.gz", ">chrY\n" + "".join(ref) + "\n")
    facts = W.phase3_facts(_phase3(tmp_path), mask_path, ref_path, GROUPS, WATCHED)
    assert facts["call_set_sites"] == 7
    assert facts["summary"]["E"]["men"] == 2 and facts["summary"]["J"]["men"] == 1 and facts["summary"]["other"]["men"] == 1
    mx, mz = facts["positions"]["MX"], facts["positions"]["MZ"]
    assert (mx["records"], mx["mask"], mx["mask_window_all_pass"], mx["reference_base"]) == (1, "P", True, "T")
    assert mx["men"]["E"] == {"derived": 1, "ancestral": 1, "other": 0, "no record": 0} and mx["men"]["other"]["ancestral"] == 1
    assert (mz["records"], mz["mask"], mz["mask_window_all_pass"], mz["reference_base"]) == (0, "P", False, "A")
    assert mx["call_set_sites_within_1kb"] == 7 and mx["table_position_of"] == []


def test_the_genome_aggregate_places_each_genome_and_counts_the_reads_by_group():
    records = [{"name": f"g{i}", "y_records": 10, "hits": h, "reads": r} for i, (h, r) in enumerate([
        ({"E": 50, "J": 0, "O": 0}, {"MX": "no record", "MY": "no record", "MZ": "no record", "MW": "no record"}),
        ({"E": 0, "J": 40, "O": 1}, {"MX": "no record", "MY": "derived", "MZ": "no record", "MW": "no record"}),
        ({"E": 1, "J": 0, "O": 0}, {"MX": "no record", "MY": "no record", "MZ": "no record", "MW": "no record"}),
        ({"E": 0, "J": 0, "O": 0}, {"MX": "no record", "MY": "derived (het)", "MZ": "no record", "MW": "no record"})])]
    facts = W.genomes_facts(records, WATCHED)
    assert facts["summary"]["E"] == {"men": 1, "hits_min": 50, "hits_max": 50} and facts["summary"]["other"]["men"] == 2
    assert facts["genomes_with_y_records"] == 4
    my = facts["positions"]["MY"]["men"]
    assert my["J"]["derived"] == 1 and my["other"]["derived"] == 1, "a heterozygous derived read counts as derived: the check leans against the claim"


def test_the_committed_json_names_the_callers_sites_and_the_page_is_its_rendering():
    assert EVIDENCE["sites"] == W.sites()
    assert W.MD_PATH.read_text(encoding="utf-8") == W.render_markdown(EVIDENCE)
    assert W.main(["--check"]) == 0


def test_the_committed_summaries_add_up_and_the_placing_threshold_is_nowhere_near_a_man():
    for key in ("phase3", "genomes"):
        s = EVIDENCE[key]["summary"]
        assert sum(s[g]["men"] for g in (*W.GROUPS, "other")) + s["mixed"] == s["men"], key
        assert s["mixed"] == 0, "no man is between two clades"
        assert s["other_most_hits"] < W.MINIMUM_HITS and s["placed_largest_second"] * W.RATIO <= min(s[g]["hits_min"] for g in W.GROUPS), key
    assert EVIDENCE["phase3"]["summary"]["men"] == 1233 and EVIDENCE["genomes"]["summary"]["men"] == 114
    assert EVIDENCE["genomes"]["genomes_with_y_records"] == 114 and EVIDENCE["cohort"]["other_genomes_with_a_y_contig"] == 0 and EVIDENCE["cohort"]["genomes"] == EVIDENCE["cohort"]["pgp_genomes"] + EVIDENCE["cohort"]["other_genomes"]


def test_no_committed_man_is_derived_at_a_withheld_marker_and_the_kept_markers_separate_their_node():
    """What E-258 relies on. If a new run of the public files breaks it, the withheld votes need another look, and this test says so."""
    for key in ("phase3", "genomes"):
        positions, summary = EVIDENCE[key]["positions"], EVIDENCE[key]["summary"]
        for s in W.sites():
            men = positions[s["marker"]]["men"]
            if s["role"] == "withheld":
                assert all(c["derived"] == 0 for c in men.values()), (key, s["marker"])
            else:
                assert men[s["node"]]["derived"] == summary[s["node"]]["men"], (key, s["marker"])
                assert all(c["derived"] == 0 for g, c in men.items() if g != s["node"]), (key, s["marker"])
    for s in W.sites():
        f = EVIDENCE["phase3"]["positions"][s["marker"]]
        assert f["reference_base"] == s["ancestral"], "the reference carries the marker's ancestral allele, so no record is an ancestral read"
        if s["role"] == "withheld":
            assert f["records"] == 0 and f["mask"] == "P" and f["mask_window_all_pass"] and f["call_set_sites_within_1kb"] >= 3, s["marker"]


_VARS = ("GENOMELENS_PHASE3_CHRY", "GENOMELENS_Y_STRICT_MASK", "GENOMELENS_HG19_CHRY")


@pytest.mark.skipif(not all(os.environ.get(v) for v in _VARS), reason="set GENOMELENS_PHASE3_CHRY, GENOMELENS_Y_STRICT_MASK and GENOMELENS_HG19_CHRY to the public files to re-derive the phase 3 block")
def test_the_phase_3_block_is_what_the_public_files_give():
    phase3, mask, hg19 = (Path(os.environ[v]) for v in _VARS)
    for key, path in (("phase3", phase3), ("mask", mask), ("hg19", hg19)):
        assert W.sha256(path) == EVIDENCE["sources"][key]["sha256"] and path.stat().st_size == EVIDENCE["sources"][key]["bytes"], key
    assert W.phase3_facts(phase3, mask, hg19) == EVIDENCE["phase3"]
