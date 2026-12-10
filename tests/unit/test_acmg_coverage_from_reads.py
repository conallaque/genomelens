# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ACMG gene table counts what the attached alignment reads (the author, 2026-12-02: "this is all in the bam so it should be there").

THE DEFECT. "What was checked, gene by gene" counted a known pathogenic site as read only by an explicit call, a gVCF reference block or a
callable-regions BED. A variants-only VCF run with its 30x BAM therefore read "Not checked" for most of the 84 genes although the reads
cover every site.

THE RULE (risk/variant_watch.SiteCoverage.read_from_alignment, core/reads.assess_sites). A site the callset leaves unread is read from the
alignment by the rule every read-level screen here uses (`core.reads.assess_site`): at least half its reads at MQ>=50, at least 10
usable reads (MQ>=50, base quality >= 15), 20 for an insertion or deletion, and no known pathogenic allele carried by 3 or more reads
making 15% or more of them. An allele the reads show is reported and never counted as read; a thin site stays unread with its depth.

THE WHOLE PATH. A synthetic variants-only VCF and a synthetic BAM (written here with pysam, never committed) through the clinical stage
(`pipeline.stages.clinical.run`) to the row the page prints, with a made-up ClinVar table. SYNTHETIC ONLY.
"""
from __future__ import annotations

import random
from types import SimpleNamespace

import pytest

pysam = pytest.importorskip("pysam")

CHROM, LN = "chr17", 83257441                   # GRCh38's chr17 length; the header's GRCh38 chr1 votes the build
BASE = 1_000_000
random.seed(1202)
SEQ = "".join(random.choice("ACGT") for _ in range(14_000))     # the synthetic reference from BASE (1-based BASE = SEQ[0])
RUN = 1_013_000                                 # a planted 12-base A run (the MSH2 shape), flanked by C and G
SEQ = SEQ[:RUN - BASE - 1] + "C" + "A" * 12 + "G" + SEQ[RUN - BASE + 13:]


def ref_at(pos: int, n: int = 1) -> str:
    return SEQ[pos - BASE:pos - BASE + n]


def alt_of(b: str) -> str:
    return {"A": "C", "C": "G", "G": "T", "T": "A"}[b]


# the sites: (gene, pos, ref, alt), and what the reads hold there
SNV_OK = 1_001_000                              # 30 reference reads: read from the BAM
SNV_THIN = 1_003_000                            # 6 reads: stays unread, depth shown
DEL_OK = 1_005_000                              # a 1-base deletion, 30 reference reads: read (>= 20)
SNV_SEEN = 1_007_000                            # 15 of 30 reads carry the pathogenic base: reported, not read
SNV_CALLED = 1_009_000                          # the VCF has a (non-pathogenic) call here: read by the VCF
INS_NEAR = 1_011_000                            # ClinVar names a 1-base insertion; 30 reads carry a different 2-base insertion one base on
B2_A, B2_B = 1_012_000, 1_012_500               # BRCA2's two sites, both reference

TABLE_SITES = [
    ("BRCA1", SNV_OK, ref_at(SNV_OK), alt_of(ref_at(SNV_OK))),
    ("BRCA1", SNV_THIN, ref_at(SNV_THIN), alt_of(ref_at(SNV_THIN))),
    ("BRCA1", DEL_OK, ref_at(DEL_OK, 2), ref_at(DEL_OK)),
    ("BRCA1", SNV_SEEN, ref_at(SNV_SEEN), alt_of(ref_at(SNV_SEEN))),
    ("BRCA1", SNV_CALLED, ref_at(SNV_CALLED), alt_of(ref_at(SNV_CALLED))),
    ("BRCA1", INS_NEAR, ref_at(INS_NEAR), ref_at(INS_NEAR) + "G"),
    ("BRCA2", B2_A, ref_at(B2_A), alt_of(ref_at(B2_A))),
    ("BRCA2", B2_B, ref_at(B2_B), alt_of(ref_at(B2_B))),
]


def _table():
    from risk.clinical_variants import norm_key
    return {norm_key("17", p, r, a): {"sig": "Pathogenic", "stars": 2, "gene": g, "condition": "synthetic", "vc": "x", "is_vus": False,
                                       "mc": "", "genes": (), "tx_genes": (), "ev_genes": (), "attribution": "single"}
            for g, p, r, a in TABLE_SITES}


def _read(name, start, cigar=((0, 100),), seq=None):
    r = pysam.AlignedSegment()
    r.query_name, r.reference_id, r.reference_start, r.mapping_quality, r.flag = name, 0, start, 60, 0
    r.cigartuples = list(cigar)
    r.query_sequence = seq if seq is not None else SEQ[start - (BASE - 1):start - (BASE - 1) + 100]
    r.query_qualities = pysam.qualitystring_to_array("I" * len(r.query_sequence))
    return r


def _bam(tmp_path):
    reads = []

    def cover(pos, n, tag, make=None):
        for i in range(n):
            start = pos - 1 - 10 - i * 2                 # 0-based; every read covers pos with at least 10 bases on each side
            reads.append(make(f"{tag}{i}", start, i) if make else _read(f"{tag}{i}", start))

    def seen(name, start, i):                            # half the reads carry the pathogenic base
        s = SEQ[start - (BASE - 1):start - (BASE - 1) + 100]
        if i % 2 == 0:
            k = SNV_SEEN - 1 - start
            s = s[:k] + alt_of(s[k]) + s[k + 1:]
        return _read(name, start, seq=s)

    def near_ins(name, start, i):                        # a 2-base insertion after the base one on from the ClinVar anchor
        k = INS_NEAR + 1 - start                         # bases up to and including the 1-based anchor + 1
        s = SEQ[start - (BASE - 1):start - (BASE - 1) + 98]
        return _read(name, start, cigar=((0, k), (1, 2), (0, 98 - k)), seq=s[:k] + "TT" + s[k:])

    cover(SNV_OK, 30, "ok")
    cover(SNV_THIN, 6, "thin")
    cover(DEL_OK, 30, "del")
    cover(SNV_SEEN, 30, "seen", seen)
    cover(SNV_CALLED, 30, "called")
    cover(INS_NEAR, 30, "near", near_ins)
    cover(B2_A, 30, "b2a")
    cover(B2_B, 30, "b2b")
    reads.sort(key=lambda r: r.reference_start)
    path = tmp_path / "synthetic.bam"
    with pysam.AlignmentFile(str(path), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"},
                                                         "SQ": [{"SN": CHROM, "LN": LN}, {"SN": "chr1", "LN": 248956422}]}) as out:
        for r in reads:
            out.write(r)
    pysam.index(str(path))
    return path


def _vcf(tmp_path):
    p = tmp_path / "sample.vcf"
    b = ref_at(SNV_CALLED)
    other = {"A": "G", "C": "T", "G": "A", "T": "C"}[b]           # not the pathogenic base
    p.write_text("##fileformat=VCFv4.2\n" f"##contig=<ID={CHROM},length={LN}>\n"
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 f"{CHROM}\t{SNV_CALLED}\t.\t{b}\t{other}\t50\tPASS\t.\tGT\t0/1\n")
    return p


@pytest.fixture
def world(tmp_path, monkeypatch):
    from risk import clinical_variants as CV
    from risk import variant_watch as VW
    monkeypatch.setattr(CV, "load_clinvar_table", lambda build: _table())
    monkeypatch.setattr(VW, "load_watch_index", lambda build: None)
    return SimpleNamespace(vcf=_vcf(tmp_path), bam=_bam(tmp_path), tmp=tmp_path)


def _rows(cvr):
    return {r["gene"]: r for r in cvr["gene_status"]}


def _stage(world, with_bam=True):
    from core.reads import ReadSource
    from pipeline.context import RunContext
    from pipeline.stages import clinical as stage
    args = SimpleNamespace(dna_file=str(world.vcf), bam=(str(world.bam) if with_bam else None), reference=None, assay_scope="WGS",
                           commercial_safe=False, smn_calls=None)
    ctx = RunContext(args)
    ctx.detected_build, ctx.output_path, ctx.qc_result = "grch38", str(world.tmp / "report.html"), {}
    ctx.read_source = ReadSource(str(world.bam)) if with_bam else None
    ctx.sample_identity = {"verdict": "match"} if with_bam else None
    stage.analyze_gene_detection = None
    stage._intelligence_markers = lambda *a, **k: None
    stage.run(ctx)
    return ctx.clinical_variants_result


@pytest.fixture(autouse=True)
def _restore_stage(monkeypatch):
    from pipeline.stages import clinical as stage
    monkeypatch.setattr(stage, "analyze_gene_detection", stage.analyze_gene_detection)
    monkeypatch.setattr(stage, "_intelligence_markers", stage._intelligence_markers)


def test_without_the_bam_a_variants_only_file_reads_one_site(world):
    rows = _rows(_stage(world, with_bam=False))
    assert (rows["BRCA1"]["sites_read"], rows["BRCA1"]["state"]) == (1, "NOT_CHECKED") and "sites_read_bam" not in rows["BRCA1"]
    assert (rows["BRCA2"]["sites_read"], rows["BRCA2"]["state"]) == (0, "NOT_CHECKED")


def test_with_the_bam_the_reads_settle_the_silent_sites_and_say_which_source_read_each(world):
    cvr = _stage(world)
    rows = _rows(cvr)
    b2 = rows["BRCA2"]
    assert (b2["state"], b2["sites_read"], b2["sites_read_vcf"], b2["sites_read_bam"]) == ("CHECKED_NONE_FOUND", 2, 0, 2)
    assert "(VCF 0 / BAM 2)" in b2["text"]
    reads = cvr["site_coverage"]["reads"]
    assert reads["available"] and reads["positions_asked"] == 7          # every site but the one the VCF called


def test_an_allele_the_reads_show_is_reported_and_never_counted_as_read(world):
    b1 = _rows(_stage(world))["BRCA1"]
    assert b1["state"] == "READS_SHOW_ALLELE"
    (s,) = b1["reads_show_allele"]
    assert s["pos"] == SNV_SEEN and "15 of 30 usable reads" in s["alleles"][0]["reason"]
    # read: the VCF's call, the reference SNV, the deletion at 30x, and the insertion a different nearby insertion does not match
    assert (b1["sites_read"], b1["sites_read_vcf"], b1["sites_read_bam"]) == (4, 1, 3)


def test_a_thin_site_stays_unread_with_its_depth(world):
    cov = _stage(world)["site_coverage"]["genes"]["BRCA1"]
    assert cov["unread_by_reads"] == 1 and cov["unread_median_depth"] == 6.0


def test_the_batched_reading_is_assess_site_at_every_site(world):
    """`assess_sites` is a faster `assess_site`, not a second rule: the same state, depth and mapping share at each allele."""
    from core.reads import ReadSource, assess_site, assess_sites
    src = ReadSource(str(world.bam))
    items = [("17", p, [SimpleNamespace(ref=r, alt=a, vclass="")]) for _g, p, r, a in TABLE_SITES]
    got = assess_sites(src, items)
    for c, p, (rec,) in items:
        one = assess_site(src, c, p, rec, is_indel=len(rec.ref) != len(rec.alt), min_depth=10, match_indel=True)
        (b,) = got[(c, p)]
        assert (b["state"], b["effective_depth"], b["mq50_frac"]) == (one["state"], one["effective_depth"], one["mq50_frac"]), p


def test_the_page_prints_the_split_and_the_allele_the_reads_show(world):
    from report.pages.clinical import _gene_status_html
    html = _gene_status_html(_stage(world))
    assert "VCF 0 / BAM 2" in html and "Reads show an allele" in html
    assert "The reads show 1 known pathogenic allele(s) the variant file did not call" in html
    assert "where the file is silent, by the alignment given with --bam" in html


def test_the_economics_panel_carries_the_split(world):
    from report.economic_charts import coverage_html
    from report.payload import gene_coverage_from
    gc = gene_coverage_from(_stage(world))
    assert gc["reads_available"] is True
    html = coverage_html(SimpleNamespace(gene_coverage=gc))
    assert "Reads show an allele the callset did not call" in html and "VCF 1 / BAM 3" in html


def _run_bam(tmp_path, del_col0, n_del=30):
    """30 reads, the first `n_del` deleting the base after 0-based column `del_col0` (pileup shows a deletion at the base before it)."""
    reads = []
    for i in range(30):
        start = RUN - 40 - i
        k = del_col0 + 1 - start
        s_ = SEQ[start - (BASE - 1):start - (BASE - 1) + 101]
        reads.append(_read(f"r{i}", start, cigar=((0, k), (2, 1), (0, 100 - k)), seq=s_[:k] + s_[k + 1:]) if i < n_del else _read(f"r{i}", start))
    path = tmp_path / f"run{del_col0}_{n_del}.bam"
    with pysam.AlignmentFile(str(path), "wb", header={"HD": {"VN": "1.6", "SO": "coordinate"},
                                                         "SQ": [{"SN": CHROM, "LN": LN}, {"SN": "chr1", "LN": 248956422}]}) as out:
        for r in sorted(reads, key=lambda r: r.reference_start):
            out.write(r)
    pysam.index(str(path))
    return path


@pytest.mark.parametrize("clinvar_anchor,state", [
    (RUN - 2, "screened_negative"),           # ClinVar deletes the C before the run; the reads delete an A of it: not this allele
    (RUN + 1, "alternate_observed"),          # ClinVar deletes an A inside the run: the same haplotype, placed elsewhere
])
def test_a_deletion_counts_only_when_it_deletes_the_same_sequence(tmp_path, monkeypatch, clinvar_anchor, state):
    """The MSH2 lesson (NA12878, 2026-12-02): a one-base change in the length of an A run read as ClinVar deletions of a G and a T
    beside it, because the reads were matched on deletion length alone."""
    from core.reads import ReadSource, assess_site
    src = ReadSource(str(_run_bam(tmp_path, RUN - 2)))       # the reads delete the run's first A (1-based RUN)
    monkeypatch.setattr(src, "reference_bases", lambda c, a, b: SEQ[a - (BASE - 1):b - (BASE - 1)])
    rec = SimpleNamespace(ref=ref_at(clinvar_anchor, 2), alt=ref_at(clinvar_anchor), vclass="deletion")
    assert assess_site(src, "17", clinvar_anchor, rec, is_indel=True, match_indel=True)["state"] == state


def test_with_no_reference_a_nearby_deletion_of_the_same_length_leaves_the_site_unread(tmp_path, monkeypatch):
    from core.reads import ReadSource, assess_site
    src = ReadSource(str(_run_bam(tmp_path, RUN - 2)))
    monkeypatch.setattr(src, "reference_bases", lambda c, a, b: None)
    rec = SimpleNamespace(ref=ref_at(RUN - 2, 2), alt=ref_at(RUN - 2), vclass="deletion")
    got = assess_site(src, "17", RUN - 2, rec, is_indel=True, match_indel=True)
    assert got["state"] == "not_assessable" and "no reference genome" in got["reason"]


@pytest.mark.parametrize("n_del,state", [(0, "screened_negative"), (2, "not_assessable"), (4, "not_assessable"), (5, "alternate_observed")])
def test_an_exact_indel_in_a_few_reads_is_never_read_as_absent(tmp_path, monkeypatch, n_del, state):
    """A long insertion or deletion is often soft-clipped, so a heterozygote can show it in only a few reads (NA12878, 2026-12-02: five
    Platinum indels at 3 or 4 of 27-35 reads). Below the threshold the site stays unread; with none it is a negative; at 3 reads and 15%
    it is seen."""
    from core.reads import ReadSource, assess_site
    src = ReadSource(str(_run_bam(tmp_path, RUN - 2, n_del)))
    monkeypatch.setattr(src, "reference_bases", lambda c, a, b: SEQ[a - (BASE - 1):b - (BASE - 1)])
    rec = SimpleNamespace(ref=ref_at(RUN - 1, 2), alt=ref_at(RUN - 1), vclass="deletion")       # deletes the run's first A, as the reads do
    assert assess_site(src, "17", RUN - 1, rec, is_indel=True, match_indel=True)["state"] == state
