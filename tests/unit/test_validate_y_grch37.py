# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The GRCh37 versus GRCh38 Y comparison tool (`tools/benchmark/validate_y_grch37.py`, D8d). Synthetic files only; the 18 public men it was run on are in `docs/evidence/Y-GRCH37-LIFT.md`."""
from __future__ import annotations

import pytest

from core import y_reference
from tools.benchmark import validate_y_grch37 as V


def _call(path: str, status: str = "resolved") -> dict:
    return {"terminal": path.split(" > ")[-1], "path": path, "status": status}


def test_two_calls_on_one_path_agree_and_the_deeper_is_named():
    a, b = _call("CT > CF > F > K > R"), _call("CT > CF > F > K > R > R1")
    assert V.compare(a, a) == "same"
    assert V.compare(b, a) == "a_deeper" and V.compare(a, b) == "b_deeper"


def test_two_calls_whose_paths_split_are_a_disagreement():
    assert V.compare(_call("CT > CF > F > K > R"), _call("CT > CF > F > K > Q")) == "diverge"
    assert V.compare(_call("CT > E"), _call("CT > CF")) == "diverge"


def test_a_call_that_is_not_a_lineage_is_no_call_unless_both_sides_say_the_same():
    none = {"terminal": "Insufficient Y-chromosome SNPs", "path": None, "status": "insufficient_y_data"}
    partial = {"terminal": "Unresolved", "path": "Unresolved (defining markers not on chip)", "status": "partial"}
    assert V.compare(none, _call("CT > E")) == "no_call" and V.compare(_call("CT > E"), None) == "no_call"
    assert V.compare(partial, _call("CT > E")) == "no_call"
    assert V.compare(none, dict(none)) == "same"


def _vcf(tmp_path, rows: list[str], samples=("A", "B")):
    path = tmp_path / "p3.vcf"
    header = ["##fileformat=VCFv4.2", "##contig=<ID=Y,length=59373566>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">',
              "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    path.write_text("\n".join(header + rows) + "\n")
    return path


def test_a_mans_column_gives_alt_calls_and_reference_calls_of_single_base_snvs_only(tmp_path):
    rows = ["Y\t100\t.\tA\tG\t.\t.\t.\tGT\t1\t0", "Y\t200\t.\tC\tT\t.\t.\t.\tGT\t0\t1", "Y\t300\t.\tA\tAT\t.\t.\t.\tGT\t1\t1",
            "Y\t400\t.\tG\tA,C\t.\t.\t.\tGT\t1\t2", "Y\t500\t.\tG\tT\t.\t.\t.\tGT\t.\t1"]
    path = _vcf(tmp_path, rows)
    alt_a, full_a = V.phase3_records(path, "A")
    assert [ln.split("\t")[1] for ln in alt_a] == ["100"] and [ln.split("\t")[1] for ln in full_a] == ["100", "200"]
    assert full_a[1].endswith("GT:DP\t0:30") and full_a[0].endswith("GT:DP\t1:30")
    alt_b, full_b = V.phase3_records(path, "B")
    assert [ln.split("\t")[1] for ln in alt_b] == ["200", "500"] and [ln.split("\t")[1] for ln in full_b] == ["100", "200", "500"]


def test_the_reference_man_called_through_both_builds_is_the_same_lineage(tmp_path):
    """The hg19 reference man on GRCh37 (his reference calls at the lifted table positions) against the GRCh38 reference man (one block over the whole Y): the same lineage, through the engine's own reader."""
    offered = y_reference.positions("grch37")
    rows = []
    for pos in sorted(offered):
        yp = offered[pos]
        alt = yp.ancestral if yp.ref == yp.derived else yp.derived              # the allele the reference does not carry (the donor's own markers read derived on the reference)
        if yp.ref in "ACGT" and alt in "ACGT" and alt != yp.ref:
            rows.append(f"Y\t{pos}\t.\t{yp.ref}\t{alt}\t.\t.\t.\tGT\t0")
    path = _vcf(tmp_path, rows, samples=("M",))
    dragen = tmp_path / "dragen" / "M"
    dragen.mkdir(parents=True)
    (dragen / "M.chrY.gvcf").write_text("\n".join([
        "##fileformat=VCFv4.2", "##contig=<ID=chrY,length=57227415>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
        "chrY\t2781480\t.\tN\t<NON_REF>\t.\t.\tEND=56887902\tGT:DP:MIN_DP\t0/0:30:30"]) + "\n")
    (row,) = V.run(path, tmp_path / "dragen", ["M"])
    assert row["grch37_with_reference_calls"]["terminal"] == row["grch38_gvcf"]["terminal"] == "R1b1a1b1a1a2"
    assert row["vs_grch38_grch37_with_reference_calls"] == "same" and row["reference_records"] == len(rows)
    assert V.summarize([row])["grch37_with_reference_calls"] == {"same": 1}
    assert "| M |" in V.render_markdown([row])


def test_the_tool_needs_a_phase3_file_and_samples():
    with pytest.raises(SystemExit):
        V.main([])
