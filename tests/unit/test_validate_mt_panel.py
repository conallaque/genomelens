# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mtDNA panel check (`tools/benchmark/validate_mt_panel.py`, D17): reading a file that writes some variants as multi-base records, the independent
clade test, the comparison with the read scan, and the command. Synthetic files only; no public file is read here and HaploGrep is not run."""
from __future__ import annotations

import gzip
import json

import pytest

from tools.benchmark import validate_mt_panel as T


def _vcf(path, samples: list[str], records: list[tuple[int, str, str, list[str]]]):
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=MT,length=16569,assembly=b37>",
             "\t".join(["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT", *samples])]
    for pos, ref, alt, gts in records:
        lines.append("\t".join(["MT", str(pos), ".", ref, alt, "100", "fa", ".", "GT", *gts]))
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    return path


def test_a_multi_base_record_is_read_at_the_panel_position_it_covers_and_an_indel_leaves_the_anchor(tmp_path):
    rcrs = T.rcrs_bases()
    pos = T.panel_positions()
    assert {10398, 14766, 16223, 7028} <= set(pos)
    vcf = _vcf(tmp_path / "mt.vcf.gz", ["S1", "S2", "S3"], [
        (10397, "AA", "GG,GA", ["0", "1", "2"]),       # the first base differs for S2 (A to G at 10397, and G at 10398 too), only 10397 for S3
        (14766, "CT", "TT,TC", ["0", "1", "2"]),       # C to T at 14766 for S2 and S3, the second base never changes the panel
        (7028, "CT", "C", ["0", "1", "0"]),            # a deletion anchored at 7028: the base at 7028 is unchanged
    ])
    _samples, bases, check = T.read_panel_bases(vcf, pos, rcrs)
    assert bases["S1"][10398] == rcrs[10398] and bases["S1"][14766] == rcrs[14766]
    assert bases["S2"][10398] == "G" and bases["S3"][10398] == "A" == rcrs[10398], "GA leaves the second base, 10398, as it was"
    assert bases["S2"][14766] == "T" and bases["S3"][14766] == "T"
    assert bases["S2"][7028] == rcrs[7028], "an indel leaves its anchor base as it was"
    assert check["positions_with_a_multi_base_record"] == 3 and check["reference_base_disagreements"] == []
    assert len(bases["S1"]) == len(pos), "a position no record touches is the rCRS base, because every sample is called everywhere"


def test_two_different_bases_at_one_position_leave_the_sample_out_and_are_counted(tmp_path):
    rcrs = T.rcrs_bases()
    ref489 = rcrs[489]
    other = "G" if ref489 != "G" else "A"
    third = "C" if ref489 != "C" and other != "C" else "T"
    vcf = _vcf(tmp_path / "mt.vcf.gz", ["S1", "S2"], [
        (489, ref489, other, ["0", "1"]),
        (488, "A" + ref489, "A" + third, ["0", "1"]),     # a record that starts one base earlier and says something else at 489 for S2
    ])
    _s, bases, check = T.read_panel_bases(vcf, T.panel_positions(), rcrs)
    assert 489 in bases["S1"] and 489 not in bases["S2"]
    assert check["samples_with_two_different_bases_at_a_position"] == {489: 1}


def test_a_file_whose_reference_base_disagrees_with_the_engines_table_says_so(tmp_path):
    rcrs = T.rcrs_bases()
    wrong = "A" if rcrs[489] != "A" else "C"
    vcf = _vcf(tmp_path / "mt.vcf.gz", ["S1"], [(489, wrong, "G", ["0"])])
    _s, _b, check = T.read_panel_bases(vcf, T.panel_positions(), rcrs)
    assert check["reference_base_disagreements"] == [{"position": 489, "file": [wrong], "engine_table": rcrs[489]}]


@pytest.mark.parametrize("name,top", [("H16a1", "H"), ("HV0a", "HV"), ("R0a'b", "R"), ("L3e2", "L"), ("JT", "JT"), ("U5b1", "U"), ("M7b1a1", "M"), ("B4a", "B")])
def test_the_top_level_lineage_of_a_haplogrep_name(name, top):
    assert T.top_level(name) == top


@pytest.mark.parametrize("panel,full,verdict", [
    ("M", "J1c3g", "wrong"), ("M", "D4", "consistent"), ("M", "L3e2", "wrong"),
    ("R", "B4a1a1", "consistent"), ("R", "R0a", "consistent"), ("R", "H16a1", "consistent"), ("R", "A2", "wrong"),
    ("HV", "H1", "consistent"), ("HV", "V", "consistent"), ("HV", "R0a", "wrong"),
    ("U", "K1a", "consistent"), ("K", "U5b1", "wrong"), ("N", "X2b", "consistent"), ("N", "H2a", "consistent"), ("N", "M7", "wrong"),
    ("X", "L3e2", "wrong"), ("JT", "T2f", "consistent"), ("J", "T2f", "wrong"),
    ("Unknown", "H", "no call"), (None, "H", "no call"), ("Q", "H", "no call"),
])
def test_the_independent_clade_verdict(panel, full, verdict):
    assert T.clade_verdict(panel, full) == verdict


def test_every_clade_the_engines_panel_can_name_is_in_the_clade_table():
    from ancestry import mt_haplogroup as M
    named = {n["haplogroup"] for n in M._tree_nodes(M.MT_TREE)} - {"mt-MRCA"}
    assert named <= set(T.CLADE), f"the panel can name {sorted(named - set(T.CLADE))}, which the clade table does not hold"


def test_haplogrep_s_table_is_read_with_its_quotes_and_only_the_first_rank(tmp_path):
    f = tmp_path / "hg3.txt"
    f.write_text('"SampleID"\t"Haplogroup"\t"Rank"\t"Quality"\n"S1"\t"H16a1"\t"1"\t"0.9539"\n"S1"\t"H16a"\t"2"\t"0.91"\n"S2"\t"U5"\t"1"\t"x"\n')
    assert T.read_haplogrep(f) == {"S1": ("H16a1", 0.9539), "S2": ("U5", None)}


def test_the_read_scan_is_compared_with_the_consensus_and_what_is_left_out_is_counted(tmp_path):
    hg = {"S1": ("H16a1", 0.95), "S2": ("U5b1", 0.99), "S3": ("J1c", 0.97)}
    scans = tmp_path / "scans.jsonl"
    scans.write_text("\n".join(json.dumps(r) for r in [
        {"sample": "S1", "status": "called", "haplogroup": "H16a1", "mean_depth": 9000.0},
        {"sample": "S2", "status": "called", "haplogroup": "U5b2", "mean_depth": 12000.5},
        {"sample": "S4", "status": "called", "haplogroup": "T2", "mean_depth": 15000.0},       # not in the consensus file
        {"sample": "S5", "status": "not_assessed"},
    ]) + "\n\n")
    r = T.compare_reads(T.read_scans(scans), hg)
    assert (r["scan_rows"], r["called_by_the_read_scan"], r["not_assessed_by_the_read_scan"]) == (4, 3, 1)
    assert (r["called_and_in_the_consensus_file"], r["called_but_not_in_the_consensus_file"]) == (2, 1)
    assert (r["identical_haplogroup"]["k"], r["identical_haplogroup"]["n"]) == (1, 2)
    assert (r["same_top_level_lineage"]["k"], r["same_top_level_lineage"]["n"]) == (2, 2), "U5b2 and U5b1 are both U"
    assert r["differing"] == [{"sample": "S2", "from_reads": "U5b2", "from_consensus": "U5b1", "consensus_quality": 0.99, "mean_depth": 12000.5}]
    assert r["mean_depth_range"] == [9000.0, 12000.5]


def test_the_support_a_required_marker_has_is_counted_inside_and_outside_the_clade():
    positions = T.panel_positions()
    m_base = {p: T.rcrs_bases()[p] for p in positions}
    bases = {"M1": {**m_base, 489: "C", 10400: "T"}, "M2": {**m_base, 489: "T", 10400: "T"}, "J1": {**m_base, 489: "C", 10400: m_base[10400]},
             "H1": {**m_base, 489: "T", 10400: m_base[10400]}}
    hg = {"M1": ("M7b", 1.0), "M2": ("D4", 1.0), "J1": ("J1c", 1.0), "H1": ("H2a", 1.0)}
    superpop = dict.fromkeys(bases, "EAS")
    out = T.node_marker_support(bases, hg, superpop)["M"]
    assert (out["clade_founders"], out["founders_outside"]) == (2, 2)
    assert out["markers"]["T489C"] == {"position": 489, "derived_base": "C", "required": False, "clade_carrying_it": 1, "outside_carrying_it": 1}
    assert out["markers"]["C10400T"] == {"position": 10400, "derived_base": "T", "required": True, "clade_carrying_it": 2, "outside_carrying_it": 0}


def test_the_command_writes_both_reports_and_includes_the_read_scan_only_when_it_is_given(tmp_path):
    rcrs = T.rcrs_bases()
    ref489, ref10400 = rcrs[489], rcrs[10400]
    alt489 = "C" if ref489 != "C" else "T"
    alt10400 = "T" if ref10400 != "T" else "C"
    vcf = _vcf(tmp_path / "mt.vcf.gz", ["F1", "F2", "KID"], [(489, ref489, alt489, ["1", "0", "1"]), (10400, ref10400, alt10400, ["1", "0", "1"])])
    ped = tmp_path / "ped.txt"
    ped.write_text("FamilyID SampleID FatherID MotherID Sex Population Superpopulation\nA F1 0 0 2 X EAS\nB F2 0 0 2 X EUR\nA KID 0 F1 1 X EAS\n")
    hgt = tmp_path / "hg3.txt"
    hgt.write_text('"SampleID"\t"Haplogroup"\t"Rank"\t"Quality"\n"F1"\t"M7b1"\t"1"\t"0.98"\n"F2"\t"H1"\t"1"\t"0.97"\n"KID"\t"M7b1"\t"1"\t"0.98"\n')
    out = tmp_path / "out"
    assert T.main(["--vcf", str(vcf), "--pedigree", str(ped), "--out", str(out), "--haplogrep-table", str(hgt)]) == 0
    report = json.loads((out / T.OUTPUT_NAMES[0]).read_text())
    assert report["founders_compared"] == 2 and "from_reads" not in report and "not a measure of the panel's accuracy" in report["what"]
    assert report["result"]["all"]["clade_wrong"]["k"] == 0
    md = (out / T.OUTPUT_NAMES[1]).read_text()
    assert "independent test" in md and "The read scan against" not in md
    scans = tmp_path / "scans.jsonl"
    scans.write_text(json.dumps({"sample": "F1", "status": "called", "haplogroup": "M7b1", "mean_depth": 5000}) + "\n")
    out2 = tmp_path / "out2"
    assert T.main(["--vcf", str(vcf), "--pedigree", str(ped), "--out", str(out2), "--haplogrep-table", str(hgt), "--scans", str(scans)]) == 0
    assert json.loads((out2 / T.OUTPUT_NAMES[0]).read_text())["from_reads"]["identical_haplogroup"]["k"] == 1
    assert "The read scan against the consensus sequence" in (out2 / T.OUTPUT_NAMES[1]).read_text()
    with pytest.raises(SystemExit):
        T.main(["--vcf", str(vcf), "--pedigree", str(ped)])


def test_the_committed_check_holds_the_read_scan_result_the_notes_cite():
    from pathlib import Path
    r = json.loads((Path(__file__).resolve().parents[2] / "docs" / "evidence" / "MT-PANEL-CHECK.json").read_text(encoding="utf-8"))["from_reads"]
    assert (r["called_and_in_the_consensus_file"], r["identical_haplogroup"]["k"], r["same_top_level_lineage"]["k"]) == (43, 43, 43)
    assert r["differing"] == [] and r["mean_depth_range"][0] > 8000
