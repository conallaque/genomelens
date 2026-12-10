# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Clonal hematopoiesis from the reads: the clonal filters, the driver rule and the honest "not assessed" states. 2026-11-07.

Synthetic: a fabricated gene on a fabricated contig and hand-written Mutect2 lines, so no GATK, reference or BAM is needed.
"""
from __future__ import annotations

import pysam
import pytest

from core import chip_reads as cr
from core.chip_consequence import Consequence, Gene

EXON1 = "ATGAAAGGGCCCTTTTGG"
EXON2 = "CAAGAATAGTAA"
SEQ = "N" * 10 + EXON1 + "GTAAGTTTTTTT" + EXON2 + "N" * 10
GENE = Gene("TEST", "T", +1, ((11, 28), (41, 52)), "ENST_TEST")
DRIVERS = {"TEST": {"classes": ["nonsense", "frameshift", "splice"], "hotspots": [{"pos": 2, "ref": "K", "alts": ["E"]}]},
           "ONLYHOT": {"classes": [], "hotspots": [{"pos": 5, "ref": "F"}]}}


@pytest.fixture(autouse=True)
def _alignment_build_is_grch38(monkeypatch):
    """These tests build their own stand-in alignments, whose headers are not a real assembly's; the build check (core/read_build.py, RC9, ledger E-712) is tested in test_read_build_guard_rc9.py, so here the build reads as GRCh38."""
    monkeypatch.setattr("core.read_build.bam_build", lambda *a, **k: "grch38")


@pytest.fixture()
def fasta(tmp_path):
    p = tmp_path / "t.fa"
    p.write_text(">T\n" + SEQ + "\n")
    pysam.faidx(str(p))
    return pysam.FastaFile(str(p))


def line(pos, ref, alt, ad, filt="PASS", sb=None):
    sbf = ":SB" if sb else ""
    sbv = f":{sb}" if sb else ""
    return f"T\t{pos}\t.\t{ref}\t{alt}\t.\t{filt}\t.\tGT:AD{sbf}\t0/1:{ad}{sbv}\n"


def run(lines, population_af=None):
    calls = cr.parse_mutect_vcf(lines)
    return cr.classify_calls(calls, {"TEST": GENE}, DRIVERS, FASTA_HOLDER[0], population_af)


FASTA_HOLDER: list = []


@pytest.fixture(autouse=True)
def _hold(fasta):
    FASTA_HOLDER[:] = [fasta]


def test_a_truncating_variant_in_a_driver_gene_at_a_clonal_fraction_is_a_finding():
    # codon 2 AAA at 14-16: A>T at 14 is a stop. 8 of 40 reads (20%), 4 forward and 4 reverse
    findings, counts = run([line(14, "A", "T", "32,8", sb="16,16,4,4")])
    assert [(f.gene, f.consequence, f.rule) for f in findings] == [("TEST", "nonsense", "truncating")]
    assert findings[0].vaf == 0.2 and findings[0].alt_reads == 8 and findings[0].depth == 40
    assert counts["candidates"] == 1


def test_a_missense_counts_only_at_a_named_hotspot_and_alternate():
    findings, _ = run([line(14, "A", "G", "32,8", sb="16,16,4,4")])        # K2E: the declared hotspot
    assert findings and findings[0].rule == "hotspot K2" and findings[0].hgvs_p == "p.K2E"
    findings, counts = run([line(17, "G", "A", "32,8", sb="16,16,4,4")])    # codon 3 GGG G>A is G3E: not a hotspot
    assert not findings and counts["not_driver"] == 1


def test_a_call_near_half_of_the_reads_is_germline_like_and_dropped_but_counted():
    findings, counts = run([line(14, "A", "T", "21,19", sb="10,11,9,10")])  # 19 of 40 = 47.5%
    assert not findings and counts["germline_like"] == 1
    findings, counts = run([line(14, "A", "T", "10,30", sb="5,5,15,15")])   # 75%: above the clonal ceiling
    assert not findings and counts["germline_like"] == 1


def test_too_few_reads_one_strand_only_or_a_failed_filter_never_reach_the_driver_rule():
    for ln in (line(14, "A", "T", "36,4", sb="18,18,2,2"),                   # 4 alt reads: below MIN_ALT_READS
               line(14, "A", "T", "32,8", sb="16,16,8,0"),                   # all on one strand
               line(14, "A", "T", "32,8", filt="strand_bias", sb="16,16,4,4"),
               line(14, "A", "T", "398,6", sb="199,199,3,3")):               # 1.5%: below the 2% definition
        findings, counts = run([ln])
        assert not findings and counts["candidates"] == 0


def test_a_common_population_variant_is_not_a_clone_but_a_hotspot_is_exempt():
    def af(*a):
        return 0.01
    findings, counts = run([line(14, "A", "T", "32,8", sb="16,16,4,4")], population_af=af)
    assert not findings and counts["germline_like"] == 1
    findings, _ = run([line(14, "A", "G", "32,8", sb="16,16,4,4")], population_af=af)      # hotspot K2E stays
    assert findings


def test_the_driver_rule_needs_the_gene_and_the_class():
    assert cr.driver_rule("TEST", Consequence("frameshift"), DRIVERS) == "truncating"
    assert cr.driver_rule("TEST", Consequence("synonymous", 2, "K", "K"), DRIVERS) is None
    assert cr.driver_rule("ONLYHOT", Consequence("nonsense"), DRIVERS) is None
    assert cr.driver_rule("ONLYHOT", Consequence("missense", 5, "F", "L"), DRIVERS) == "hotspot F5"
    assert cr.driver_rule("NOTAGENE", Consequence("nonsense"), DRIVERS) is None


def test_binomial_half_and_target_merging():
    assert cr.binom_two_sided_half(20, 40) == 1.0
    assert cr.binom_two_sided_half(8, 40) < 0.001
    assert cr.binom_two_sided_half(0, 0) == 1.0
    ints = cr.target_intervals({"A": Gene("A", "1", 1, ((100, 200), (230, 300))), "B": Gene("B", "2", -1, ((50, 60),))}, padding=20)
    assert ints == [("1", 80, 320), ("2", 30, 80)]          # the two exons of A overlap once padded by 20, so they merge
    apart = cr.target_intervals({"A": Gene("A", "1", 1, ((100, 200), (230, 300)))}, padding=5)
    assert apart == [("1", 95, 205), ("1", 225, 305)]       # and stay separate when padded by 5


def test_a_tool_that_is_not_installed_is_not_assessed_never_negative(tmp_path):
    scan = cr.call_chip("/nonexistent.bam", tmp_path / "work", tools_root=tmp_path)
    assert scan.status == "not_assessed" and not scan.usable and scan.findings == ()
    assert "not installed" in scan.reason or "registry" in scan.reason


def test_the_consensus_rule_shapes():
    """Bick 2020 Supplementary Table 2's forms: truncations limited to named exons, missense ranges, a stop at a residue, frameshift and in-frame codons."""
    asx = {"ASX": {"classes": ["frameshift", "nonsense", "splice"], "truncating_exons": [12]}}
    assert cr.driver_rule("ASX", Consequence("nonsense", 900, "Q", "*", exon=12), asx) == "truncating (exon 12)"
    assert cr.driver_rule("ASX", Consequence("nonsense", 100, "Q", "*", exon=3), asx) is None            # a truncation outside the named exons is not counted
    tet = {"TET": {"classes": ["frameshift", "nonsense", "splice"], "missense_ranges": [[1104, 1481]]}}
    assert cr.driver_rule("TET", Consequence("missense", 1200, "H", "Y"), tet) == "missense in 1104-1481"
    assert cr.driver_rule("TET", Consequence("missense", 500, "H", "Y"), tet) is None
    braf = {"BRAF": {"hotspots": [{"pos": 603, "ref": "R", "alts": ["*"]}, {"pos": 600, "ref": "V", "alts": ["E"]}]}}
    assert cr.driver_rule("BRAF", Consequence("nonsense", 603, "R", "*"), braf) == "hotspot R603*"
    assert cr.driver_rule("BRAF", Consequence("missense", 600, "V", "K"), braf) is None                   # a listed residue, an unlisted alternate
    npm = {"NPM1": {"frameshift_positions": [288]}}
    assert cr.driver_rule("NPM1", Consequence("frameshift", 287), npm) == "frameshift at codon 287"
    assert cr.driver_rule("NPM1", Consequence("frameshift", 250), npm) is None
    flt = {"FLT3": {"inframe_positions": [835]}}
    assert cr.driver_rule("FLT3", Consequence("inframe_indel", 836), flt) == "in-frame indel at codon 836"
    assert cr.driver_rule("FLT3", Consequence("start_lost", 1), {"X": {"classes": ["frameshift", "nonsense", "splice"]}}) is None
    csf = {"CSF3R": {"classes": ["frameshift", "nonsense"], "truncating_protein_range": [741, 791]}}
    assert cr.driver_rule("CSF3R", Consequence("frameshift", 760), csf) == "truncating" and cr.driver_rule("CSF3R", Consequence("frameshift", 700), csf) is None


def test_a_consequence_carries_its_transcript_exon_number(fasta):
    g = Gene("TEST", "T", +1, ((11, 28), (41, 52)), "ENST_TEST", exon_numbers=(2, 3))     # a 5' UTR exon makes the first coding exon exon 2
    from core.chip_consequence import consequence
    assert consequence(g, fasta, 14, "A", "T").exon == 2 and consequence(g, fasta, 45, "A", "T").exon == 3
    assert consequence(g, fasta, 29, "G", "A").exon == 2                                 # a splice change borders exon 2


def test_the_shipped_driver_list_is_the_consensus_table():
    import json

    from core.paths import SCRIPT_DIR
    doc = json.loads((SCRIPT_DIR / "data" / "chip" / "chip_drivers.json").read_text())
    g = doc["genes"]
    assert "PMID 33057201" in doc["_meta"]["source"] and len(g) == 74
    assert {"pos": 882, "ref": "R", "alts": ["C", "H", "P", "S", "G"]}["pos"] in [h["pos"] for h in g["DNMT3A"]["hotspots"]]
    assert any(h["pos"] == 617 and "F" in h["alts"] for h in g["JAK2"]["hotspots"])
    assert g["ASXL1"]["table_exons"] == [11, 12] and g["ASXL1"]["truncating_exons"] == [12, 13]     # the table's older exon count, read on today's transcript
    assert g["PPM1D"]["truncating_exons"] == [5, 6] and "table_exons" not in g["PPM1D"]
    assert g["TET2"]["missense_ranges"] == [[1104, 1481], [1843, 2002]]
    assert not g["GATA3"]["classes"] and "GATA3" in doc["not_applied"]                 # a qualifier with no positions withholds the truncating rule


def test_the_asxl_exon_shift_still_matches_the_shipped_transcripts():
    """The +1 holds only while today's ASXL1/ASXL2 transcripts have 13 coding exons with a 3-base exon 3; a new transcript version must fail here, not shift silently."""
    import json

    from core.paths import SCRIPT_DIR
    drivers = json.loads((SCRIPT_DIR / "data" / "chip" / "chip_drivers.json").read_text())["genes"]
    genes = cr.load_regions()
    for name in ("ASXL1", "ASXL2"):
        x = genes[name]
        size = {n: e - s + 1 for n, (s, e) in zip(x.exon_numbers, x.cds, strict=True)}           # cds is stored in transcript order on either strand
        assert len(size) == 13 and size[3] == 3
        assert drivers[name]["truncating_exons"] == [12, 13]
    asxl1 = genes["ASXL1"]
    assert asxl1.exon_of(asxl1.positions()[645 * 3]) == 13                              # G646fs, the most common ASXL1 change in clonal hematopoiesis


# ── integration: real GATK Mutect2 on a fabricated gene, when GATK and Java are installed ────────────────────────────────────────
def _gatk_tools_root(tmp_path):
    from core.external_callers import ToolRefused, java_home, resolve_tool
    try:
        tool = resolve_tool("gatk")
    except ToolRefused:
        pytest.skip("GATK 4.7.0.0 is not installed (python3 -m tools.builders.install_pinned_tool gatk --yes)")
    if java_home() is None:
        pytest.skip("Java 17 is not installed")
    root = tmp_path / "tools"
    root.mkdir()
    (root / tool.root.name).symlink_to(tool.root)                       # the real install, seen through a private tools folder (the reference folder goes in it)
    return root


def _fabricate(tmp_path, vaf: float):
    """A 6 kb contig with one two-exon gene whose codon 40 is CAG, and ~100x of reads over it, a `vaf` share of them carrying C>T (CAG>TAG, a stop) at codon 40's first base."""
    import json
    import random
    rnd = random.Random(5)
    sense = [c for c in (a + b + d for a in "ACGT" for b in "ACGT" for d in "ACGT") if c not in ("TAA", "TAG", "TGA", "CAG")]
    codons = ["ATG"] + [rnd.choice(sense) for _ in range(147)] + ["TAA"]
    codons[39] = "CAG"
    cds = "".join(codons)                                               # 150 codons = 450 bases: exon 1 holds the first 240
    def dna(n):
        return "".join(rnd.choice("ACGT") for _ in range(n))
    seq = dna(2000) + cds[:240] + "GT" + dna(96) + "AG" + cds[240:] + dna(6000 - 2000 - 240 - 100 - 210)
    fa = tmp_path / "syn.fa"
    fa.write_text(">T\n" + seq + "\n")
    pysam.faidx(str(fa))
    target = 2000 + 117 + 1                                             # 1-based position of codon 40's first base
    assert seq[target - 1] == "C"
    reads = []
    for i in range(1500):
        start = rnd.randint(1500, 3000)
        s = list(seq[start:start + 100])
        k = target - 1 - start
        if 0 <= k < 100 and rnd.random() < vaf:
            s[k] = "T"
        reads.append((start, "".join(s), i))
    reads.sort()
    bam = tmp_path / f"syn_{vaf}.bam"
    with pysam.AlignmentFile(str(bam), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "T", "LN": len(seq)}]}) as o:
        for start, rs, i in reads:
            a = pysam.AlignedSegment(o.header)
            a.query_name, a.query_sequence, a.flag, a.reference_id = f"r{i}", rs, 0 if i % 2 else 16, 0
            a.reference_start, a.mapping_quality, a.cigar = start, 60, [(0, 100)]
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            o.write(a)
    pysam.index(str(bam))
    regions = tmp_path / "regions.json"
    regions.write_text(json.dumps({"genes": {"SYN": {"chrom": "T", "strand": 1, "transcript": "SYN1", "cds": [[2001, 2240], [2341, 2550]]}}}))
    drivers = tmp_path / "drivers.json"
    drivers.write_text(json.dumps({"genes": {"SYN": {"classes": ["truncating"], "hotspots": []}}}))
    return bam, fa, regions, drivers, target


def test_the_pinned_mutect2_finds_a_spiked_nonsense_driver_and_not_a_clean_gene(tmp_path):
    root = _gatk_tools_root(tmp_path)
    bam, fa, regions, drivers, target = _fabricate(tmp_path, 0.25)
    scan = cr.call_chip(str(bam), tmp_path / "work", reference=str(fa), tools_root=root, regions_path=regions, drivers_path=drivers, gnomad=tmp_path / "none.vcf.gz")
    assert scan.usable, scan.reason
    assert [(f.gene, f.pos, f.consequence, f.rule) for f in scan.findings] == [("SYN", target, "nonsense", "truncating")]
    assert 0.15 <= scan.findings[0].vaf <= 0.35 and scan.findings[0].alt_reads >= cr.MIN_ALT_READS
    assert scan.median_depth > 50 and scan.min_detectable_vaf < 0.1
    clean, fa2, regions2, drivers2, _ = _fabricate(tmp_path / "clean", 0.0) if (tmp_path / "clean").mkdir() is None else (None,) * 5
    scan0 = cr.call_chip(str(clean), tmp_path / "work", reference=str(fa2), tools_root=root, regions_path=regions2, drivers_path=drivers2, gnomad=tmp_path / "none.vcf.gz")
    assert scan0.usable and scan0.findings == ()
