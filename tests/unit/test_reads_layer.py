# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read-layer input tests: format detection, build assertion, and the gate.

Two kinds of test live here. The synthetic-BAM tests cover the API surface and
the refusals -- things that need no real data. The real-slice tests at the
bottom cover the numbers, and skip when the local GIAB slice is absent, because
a synthetic BAM cannot produce a genuine mapping-quality distribution and a
test that pretended otherwise would be worse than no test.
"""

from __future__ import annotations

import os

import pytest

from core.reads import (MIN_MQ_CONFIDENT, AlleleCounts, Mappability,
                        ReadSource, ReadSourceError, _bare, looks_like_bam)

pysam = pytest.importorskip("pysam")

# A real slice of GIAB HG002 (NIST novoalign 300x GRCh38). An OPTIONAL
# EXTERNAL BENCHMARK, not a shipped fixture: 13 MB of reads is never
# committed. Resolved through `core.benchmarks`, which consults an explicit
# path, then $GENOMELENS_BENCHMARK_DIR, then benchmarks/fixtures/ — and then
# stops. It does not search the filesystem for BAMs.
from core.benchmarks import (UnverifiedPublicProvenance,
                             resolve_public_benchmark)

_SLICE = resolve_public_benchmark("giab-hg002-slices")
REAL_SLICE = str(_SLICE.path) if _SLICE.available else ""
needs_real = pytest.mark.skipif(not _SLICE.available,
                                reason=_SLICE.skip_reason)

GRCH38_CHR1 = 248956422
GRCH37_CHR1 = 249250621


def _write_bam(path: str, chr1_len: int = GRCH38_CHR1, *,
               chr_prefix: bool = True, mito: str = "chrM",
               reads: tuple = ((1_000_000, 60), (1_000_100, 60))) -> str:
    """A minimal indexed BAM. Contig *lengths* carry the build; names carry
    only the naming convention."""
    name1 = "chr1" if chr_prefix else "1"
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": name1, "LN": chr1_len},
                     {"SN": mito, "LN": 16569}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i, (pos, mq) in enumerate(sorted(reads)):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"r{i}"
            a.query_sequence = "A" * 100
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            a.flag = 0
            a.reference_id = 0
            a.reference_start = pos
            a.mapping_quality = mq
            a.cigarstring = "100M"
            out.write(a)
    pysam.index(path)
    return path


# ── format detection ──────────────────────────────────────────────────────────
def test_looks_like_bam_reads_magic_bytes_not_the_extension(tmp_path):
    """A bgzipped VCF is also `1f 8b`, so extension-sniffing would misfile it."""
    bam = _write_bam(str(tmp_path / "x.bam"))
    assert looks_like_bam(bam) is True

    import gzip
    vcf = tmp_path / "looks-similar.vcf.gz"
    with gzip.open(vcf, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\n")
    assert looks_like_bam(str(vcf)) is False

    plain = tmp_path / "y.txt"
    plain.write_text("rsid\tchromosome\n")
    assert looks_like_bam(str(plain)) is False
    assert looks_like_bam(str(tmp_path / "absent.bam")) is False


def test_missing_index_is_refused_with_the_command_to_fix_it(tmp_path):
    bam = _write_bam(str(tmp_path / "noidx.bam"))
    os.remove(bam + ".bai")
    with pytest.raises(ReadSourceError, match="no index"):
        ReadSource(bam)


def test_cram_without_a_reference_is_refused(tmp_path):
    """CRAM is reference-compressed; decoding it without the exact FASTA it was
    written against yields wrong bases, not an error."""
    fake = tmp_path / "z.cram"
    fake.write_bytes(b"CRAM" + b"\x00" * 64)
    (tmp_path / "z.cram.crai").write_bytes(b"\x00")
    with pytest.raises(ReadSourceError, match="reference"):
        ReadSource(str(fake))


# ── build assertion ───────────────────────────────────────────────────────────
def test_build_comes_from_contig_length_not_contig_name(tmp_path):
    b38 = ReadSource(_write_bam(str(tmp_path / "b38.bam"), GRCH38_CHR1))
    assert b38.build == "grch38"
    b38.close()
    # Same names, GRCh37 lengths.
    b37 = ReadSource(_write_bam(str(tmp_path / "b37.bam"), GRCH37_CHR1))
    assert b37.build == "grch37"
    b37.close()


def test_build_conflict_with_the_vcf_is_a_hard_refusal(tmp_path):
    bam = _write_bam(str(tmp_path / "c.bam"), GRCH38_CHR1)
    with pytest.raises(ReadSourceError, match="build conflict"):
        ReadSource(bam, expect_build="grch37")
    ok = ReadSource(bam, expect_build="grch38")     # matched: fine
    ok.close()


def test_chr_prefix_difference_is_a_translation_not_a_conflict(tmp_path):
    """A provider shipping a `chr`-prefixed BAM beside an unprefixed VCF is
    routine. Refusing it would make the feature unusable, so the prefix is
    recorded and applied instead."""
    bam = _write_bam(str(tmp_path / "p.bam"), chr_prefix=True)
    rs = ReadSource(bam, expect_build="grch38")
    assert rs.uses_chr_prefix is True
    assert rs.resolve_contig("1") == "chr1"
    assert rs.resolve_contig("chr1") == "chr1"
    assert rs.header_summary()["contig_naming"] == "chr-prefixed"
    rs.close()

    bare = _write_bam(str(tmp_path / "b.bam"), chr_prefix=False, mito="MT")
    rs2 = ReadSource(bare)
    assert rs2.uses_chr_prefix is False
    assert rs2.resolve_contig("chr1") == "1"
    rs2.close()


def test_unknown_contig_is_refused_rather_than_silently_empty(tmp_path):
    rs = ReadSource(_write_bam(str(tmp_path / "u.bam")))
    with pytest.raises(ReadSourceError, match="not in"):
        rs.resolve_contig("chr99")
    rs.close()


# ── the mitochondrial naming trap ─────────────────────────────────────────────
def test_mito_folds_onto_MT_never_onto_M():
    """`genome_input._norm_chrom` maps `chrM` to `M` while the ClinVar table is
    keyed `MT`, which silently drops all 189 mitochondrial rows. `_bare` must
    not reintroduce that: every spelling folds onto `MT`."""
    for spelling in ("chrM", "M", "MT", "chrMT", "chrm", "mt"):
        assert _bare(spelling) == "MT", spelling
    assert _bare("chr1") == "1"
    assert _bare("chrX") == "X"
    assert _bare("22") == "22"


def test_mito_resolves_across_the_two_spellings(tmp_path):
    chrm = ReadSource(_write_bam(str(tmp_path / "m1.bam"), mito="chrM"))
    assert chrm.resolve_contig("MT") == "chrM"
    assert chrm.header_summary()["mito_contig"] == "chrM"
    chrm.close()

    mt = ReadSource(_write_bam(str(tmp_path / "m2.bam"), mito="MT"))
    assert mt.resolve_contig("chrM") == "MT"
    mt.close()


# ── the gate ──────────────────────────────────────────────────────────────────
def _m(**kw) -> Mappability:
    base = dict(chrom="chr5", start=0, end=1000, n_reads=9948, mean_mq=42.4,
                mq50_frac=0.322, mq0_frac=0.0, raw_depth=48.9,
                effective_depth=15.8, baseline_depth=60.0)
    base.update(kw)
    return Mappability(**base)


def test_zero_mq0f_does_not_certify_a_paralog_collapsed_locus():
    """The finding this gate exists for.

    Measured at SMN1 on GIAB HG002: MQ0F is 0.000 -- novoalign assigns
    ambiguous reads intermediate MQ rather than 0 -- while only 32% of reads
    reach MQ>=50. A gate keyed on MQ0F <= 0.05 therefore PASSES SMN1, the exact
    opposite of its purpose. The verdict must come from mq50_frac and effective
    depth.
    """
    smn1 = _m()
    assert smn1.mq0_frac == 0.0            # would satisfy any MQ0F gate
    assert smn1.verdict() == "unusable"

    clean = _m(chrom="chr22", mq50_frac=0.929, mq0_frac=0.0,
               raw_depth=215.9, effective_depth=201.3)
    assert clean.verdict() == "clean"


def test_raw_depth_alone_would_have_passed_smn1():
    """48.9x raw reads as ample coverage; 15.8x of it is confidently placed."""
    smn1 = _m()
    assert smn1.raw_depth > 40                       # looks adequate
    assert smn1.effective_depth < 20                 # is not
    assert smn1.effective_depth / smn1.raw_depth < 0.35


def test_depth_ratio_is_relative_to_the_file_not_an_absolute():
    """Absolute depth is a property of the lab. A locus at a quarter of its own
    genome's median is impaired in any file, at any sequencing depth."""
    assert _m(effective_depth=15.8, baseline_depth=60.0).depth_ratio == 0.2633
    # Same ratio, 10x the sequencing: same verdict.
    deep = _m(effective_depth=158.0, baseline_depth=600.0, mq50_frac=0.95)
    assert deep.depth_ratio == 0.2633
    # `degraded`, not `unusable`, and the distinction is deliberate: 95% of
    # these reads are confidently placed, so the aligner CAN tell where they
    # came from. A quarter of the genome's median depth is a dosage statement,
    # not a mappability one. Letting depth veto on its own condemned genes at
    # 100% MQ>=50 whose only problem was GC-driven shallowness, and every
    # X-linked gene in a male genome.
    assert deep.verdict() == "degraded"
    # Mappability failure is still unusable at any depth.
    assert _m(mq50_frac=0.32, effective_depth=158.0,
              baseline_depth=600.0).verdict() == "unusable"
    assert _m(baseline_depth=None).depth_ratio is None


def test_verdict_reports_its_inputs_not_just_a_boolean():
    """A mis-calibration on an aligner we have not seen is only visible if the
    numbers travel with the verdict."""
    d = _m().as_dict()
    for k in ("mq50_frac", "mq0_frac", "raw_depth", "effective_depth",
              "baseline_depth", "depth_ratio", "mean_mq", "n_reads", "verdict"):
        assert k in d, k
    assert d["verdict"] == "unusable"


def test_min_mq_confident_is_the_documented_threshold():
    assert MIN_MQ_CONFIDENT == 50


# ── real reads ────────────────────────────────────────────────────────────────
@needs_real
def test_real_slice_header_is_grch38_chr_prefixed():
    with ReadSource(REAL_SLICE, expect_build="grch38") as rs:
        h = rs.header_summary()
        assert h["build"] == "grch38"
        assert h["contig_naming"] == "chr-prefixed"
        assert h["mito_contig"] == "chrM"
        assert rs.resolve_contig("MT") == "chrM"


@needs_real
def test_real_slice_reproduces_the_measured_paralog_split():
    """CYP2D6 clean, SMN1 unusable -- in the same file, at the same nominal
    coverage. Tolerances are wide because the point is the separation."""
    with ReadSource(REAL_SLICE) as rs:
        cyp = rs.depth_profile("chr22", 42126499, 42130881)
        smn = rs.depth_profile("chr5", 70925030, 70953942)

        assert cyp.mq50_frac > 0.90
        assert cyp.effective_depth > 150
        assert cyp.verdict() == "clean"

        assert smn.mq50_frac < 0.50
        assert smn.effective_depth < 25
        assert smn.mq0_frac == 0.0          # and still unusable
        assert smn.verdict() == "unusable"

        # Accepting VCF-style names against this chr-prefixed BAM.
        assert rs.depth_profile("22", 42126499, 42130881).n_reads == cyp.n_reads


@needs_real
def test_real_slice_allele_counts_carry_their_gate():
    with ReadSource(REAL_SLICE) as rs:
        ac = rs.allele_counts("chr22", 42128945)
        assert isinstance(ac, AlleleCounts)
        assert ac.total > 50
        assert sum(ac.counts.values()) == ac.total
        assert ac.mappability.verdict() in ("clean", "degraded", "unusable")
        assert abs(sum(ac.fraction(b) or 0 for b in "ACGT") - 1.0) < 1e-6


@needs_real
def test_real_slice_region_extraction_round_trips(tmp_path):
    out = str(tmp_path / "htt.bam")
    with ReadSource(REAL_SLICE) as rs:
        rs.extract_region("chr4", 3070000, 3080000, out)
    assert os.path.exists(out + ".bai")
    with ReadSource(out) as sub:
        assert sub.depth_profile("chr4", 3074681, 3074750).n_reads == 375


@needs_real
def test_calibrate_refuses_a_region_restricted_alignment():
    """The slice holds four windows, so nearly every control window is empty.
    Calibration must say so rather than return a baseline built from nothing."""
    with ReadSource(REAL_SLICE) as rs:
        assert rs.baseline_depth is None        # never computed implicitly
        with pytest.raises(ReadSourceError, match="control window"):
            rs.calibrate(n_windows=40)


# ── sample identity ───────────────────────────────────────────────────────────
# This used to be a `_find_pgp_vcf()` helper that globbed `~/Desktop`,
# `~/Desktop/*` and `~` for `unverified-wgs-30x*.vcf.gz`. That is a search of a
# home directory for genome files, and it is gone: the resolver addresses one
# declared filename inside one configured directory.
# QUARANTINED -- see the note in test_evidence_layer.py.
try:
    _WGS = resolve_public_benchmark("unverified-wgs-30x")
    _WGS_QUARANTINE = ""
except UnverifiedPublicProvenance as _e:
    _WGS = None
    _WGS_QUARANTINE = f"quarantined: {_e}"
PGP_VCF = str(_WGS.path) if (_WGS and _WGS.available) else ""
needs_pgp = pytest.mark.skipif(
    not (_SLICE.available and _WGS and _WGS.available),
    reason=(_WGS_QUARANTINE
            or (_WGS.skip_reason if _WGS else "")
            or _SLICE.skip_reason
            or "benchmark unavailable"))


def _sc(concordance: float, n: int = 164) -> "object":
    from core.reads import SampleConcordance
    return SampleConcordance(n_evaluable=n, n_supported=round(concordance * n),
                             n_skipped_low_depth=0, mean_effective_depth=200.0,
                             threshold_match=0.93, threshold_mismatch=0.88)


def test_identity_thresholds_separate_the_two_measured_pairs():
    """Both bounds come from measurement, not intuition.

    Over the same four windows of the GIAB HG002 300x alignment:
      HG002 reads vs HG002 benchmark calls (same person)  0.9573 -> match
      HG002 reads vs PGP calls (unrelated)               0.8000 -> mismatch
    """
    assert _sc(0.9573).verdict() == "match"
    assert _sc(0.8000).verdict() == "mismatch"
    # The gap between them is genuinely uncertain and must say so.
    assert _sc(0.90).verdict() == "inconclusive"


def test_unrelated_concordance_is_high_so_a_guessed_threshold_would_fail():
    """0.80 for two strangers is the whole difficulty: common variants are
    shared. A threshold set near 1.0 by intuition calls every pair a mismatch;
    one set at 0.5 calls every pair a match."""
    assert _sc(0.80).concordance == pytest.approx(0.80, abs=0.002)
    assert _sc(0.80).verdict() != "match"
    assert _sc(0.60).verdict() == "mismatch"


def test_too_few_sites_is_inconclusive_not_a_pass():
    from core.reads import SampleConcordance
    thin = SampleConcordance(40, 40, 0, 200.0, 0.93, 0.88)
    assert thin.concordance == 1.0          # perfect, and still not enough
    assert thin.verdict() == "inconclusive"
    empty = SampleConcordance(0, 0, 0, 0.0, 0.93, 0.88)
    assert empty.concordance is None
    assert empty.verdict() == "inconclusive"


def _write_vcf(path: str, sites: list, sample: str = "s1") -> str:
    """A tiny bgzipped, tabix-indexed single-sample VCF."""
    h = pysam.VariantHeader()
    h.add_line(f"##contig=<ID=chr1,length={GRCH38_CHR1}>")
    h.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    h.add_sample(sample)
    with pysam.VariantFile(path, "wz", header=h) as out:
        for pos, ref, alt, gt in sites:
            rec = out.new_record(contig="chr1", start=pos - 1, stop=pos,
                                 alleles=(ref, alt))
            rec.samples[sample]["GT"] = gt
            out.write(rec)
    pysam.tabix_index(path, preset="vcf", force=True)
    return path


def _bam_with_depth(path: str, pos: int, n: int = 40, mq: int = 60) -> str:
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr1", "LN": GRCH38_CHR1}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i in range(n):
            a = pysam.AlignedSegment(out.header)
            a.query_name = f"d{i}"
            a.query_sequence = "A" * 100
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            a.flag = 0
            a.reference_id = 0
            a.reference_start = pos - 50
            a.mapping_quality = mq
            a.cigarstring = "100M"
            out.write(a)
    pysam.index(path)
    return path


def test_hom_ref_sites_are_excluded_from_the_statistic(tmp_path):
    """The trap the check exists to avoid.

    Any two humans agree at almost every hom-ref position, so counting those
    drives concordance toward 1.0 whoever the reads belong to. A VCF of nothing
    but hom-ref calls must therefore yield no evaluable sites at all -- not a
    perfect score.
    """
    bam = _bam_with_depth(str(tmp_path / "d.bam"), 1_000_000)
    vcf = _write_vcf(str(tmp_path / "homref.vcf.gz"),
                     [(1_000_000 + i, "A", "G", (0, 0)) for i in range(20)])
    with ReadSource(bam) as rs:
        sc = rs.verify_sample_identity(vcf, regions=[("chr1", 999_000, 1_001_000)])
    assert sc.n_evaluable == 0
    assert sc.concordance is None
    assert sc.verdict() == "inconclusive"


def test_reads_contradicting_every_het_call_score_zero(tmp_path):
    """The BAM carries only A; the VCF calls twenty A/G heterozygotes. Every
    site is evaluable and none is corroborated."""
    bam = _bam_with_depth(str(tmp_path / "d.bam"), 1_000_000)
    vcf = _write_vcf(str(tmp_path / "het.vcf.gz"),
                     [(1_000_000 + i, "A", "G", (0, 1)) for i in range(20)])
    with ReadSource(bam) as rs:
        sc = rs.verify_sample_identity(vcf, regions=[("chr1", 999_000, 1_001_000)])
    assert sc.n_evaluable == 20
    assert sc.n_supported == 0
    assert sc.concordance == 0.0
    assert sc.verdict() == "inconclusive"      # too few sites to be sure
    assert sc.mean_effective_depth > 30


def test_a_vcf_without_genotypes_cannot_be_checked(tmp_path):
    """Sites-only VCFs carry no sample column, so identity is unanswerable and
    the check must say so rather than return a passing score."""
    h = pysam.VariantHeader()
    h.add_line(f"##contig=<ID=chr1,length={GRCH38_CHR1}>")
    sites = str(tmp_path / "sites.vcf.gz")
    with pysam.VariantFile(sites, "wz", header=h) as out:
        rec = out.new_record(contig="chr1", start=999_999, stop=1_000_000,
                             alleles=("A", "G"))
        out.write(rec)
    pysam.tabix_index(sites, preset="vcf", force=True)
    bam = _bam_with_depth(str(tmp_path / "d.bam"), 1_000_000)
    with ReadSource(bam) as rs:
        with pytest.raises(ReadSourceError, match="no genotypes"):
            rs.verify_sample_identity(sites)


# ── which sites the identity check looks at ───────────────────────────────────
# 2026-10-20. With no regions the check used to scan the contigs in header order
# and stop at 400 sites: on a whole-genome file, the first 400 usable sites at
# the start of chr1, telomeric sequence where aligners disagree. A real
# same-person pair (a BWA-MEM alignment against the provider's DRAGEN calls)
# scored 0.868 there and was refused as a mismatch, and 0.984 over sites spread
# across the autosomes. The default now samples short windows on every autosome.
_LENGTHS = {"chr1": GRCH38_CHR1, "chr2": 242_193_529, "chr3": 198_295_559,
            "chr4": 190_214_555}


def _multi_bam(path: str, sites: list, *, contigs: dict = _LENGTHS) -> str:
    """Indexed BAM over several contigs. `sites` are (contig, pos, ref, alt,
    n_ref, n_alt): that many reads carrying the ref (or alt) base across pos."""
    names = list(contigs)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": n, "LN": contigs[n]} for n in names]}
    reads = []
    for contig, pos, ref, alt, n_ref, n_alt in sites:
        for i in range(n_ref):
            reads.append((names.index(contig), pos - 50, ref * 100, f"r{contig}_{pos}_{i}"))
        for i in range(n_alt):
            reads.append((names.index(contig), pos - 50, alt * 100, f"a{contig}_{pos}_{i}"))
    reads.sort()
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for rid, start, seq, name in reads:
            a = pysam.AlignedSegment(out.header)
            a.query_name = name
            a.query_sequence = seq
            a.query_qualities = pysam.qualitystring_to_array("I" * 100)
            a.flag = 0
            a.reference_id = rid
            a.reference_start = start
            a.mapping_quality = 60
            a.cigarstring = "100M"
            out.write(a)
    pysam.index(path)
    return path


def _multi_vcf(path: str, sites: list, *, contigs: dict = _LENGTHS,
               sample: str = "s1") -> str:
    """Indexed single-sample VCF; `sites` are (contig, pos, ref, alt, gt)."""
    h = pysam.VariantHeader()
    for n, length in contigs.items():
        h.add_line(f"##contig=<ID={n},length={length}>")
    h.add_line('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">')
    h.add_sample(sample)
    order = {n: i for i, n in enumerate(contigs)}
    with pysam.VariantFile(path, "wz", header=h) as out:
        for contig, pos, ref, alt, gt in sorted(sites, key=lambda s: (order[s[0]], s[1])):
            rec = out.new_record(contig=contig, start=pos - 1, stop=pos,
                                 alleles=(ref, alt))
            rec.samples[sample]["GT"] = gt
            out.write(rec)
    pysam.tabix_index(path, preset="vcf", force=True)
    return path


def _spread_windows(tmp_path):
    """The windows the default will use, learned from a one-read-per-contig BAM."""
    scaffold = _multi_bam(str(tmp_path / "scaffold.bam"),
                          [(c, 1_000_000, "A", "C", 1, 0) for c in _LENGTHS])
    with ReadSource(scaffold) as rs:
        return rs._spread_regions()


def test_default_identity_sample_is_spread_over_the_genome_not_the_start_of_chr1(tmp_path):
    """The failure that refused a correct BAM: 420 usable sites at the start of
    chr1 whose reads disagree with the calls, and well-supported sites
    everywhere else. Scanned from the start of chr1 the pair is a mismatch;
    sampled across the autosomes it is a match."""
    windows = _spread_windows(tmp_path)
    assert {c for c, _, _ in windows} == set(_LENGTHS)
    good = [(c, start + 500 + 40 * k, "A", "C", 0, 30)           # hom-alt, reads agree
            for c, start, _ in windows for k in range(8)]
    bad = [("chr1", 1_000_000 + 10 * k, "A", "C", 30, 0)         # hom-alt, reads all ref
           for k in range(420)]
    bam = _multi_bam(str(tmp_path / "x.bam"), good + bad)
    vcf = _multi_vcf(str(tmp_path / "x.vcf.gz"),
                     [(c, p, r, a, (1, 1)) for c, p, r, a, *_ in good + bad])
    with ReadSource(bam) as rs:
        from_the_start = rs.verify_sample_identity(
            vcf, regions=[("chr1", 0, GRCH38_CHR1)], max_sites=400)
        sc = rs.verify_sample_identity(vcf)
    assert from_the_start.verdict() == "mismatch"
    assert from_the_start.sampling == "given"
    assert sc.sampling == "spread"
    assert sc.n_contigs == len(_LENGTHS)
    assert sc.n_evaluable >= 100
    assert sc.concordance == 1.0
    assert sc.verdict() == "match"
    assert sc.as_dict()["sampling"] == "spread"


def test_spread_sampling_still_refuses_a_pair_that_disagrees_everywhere(tmp_path):
    """The fix must not make the check toothless: calls that the reads contradict
    at every window are still a mismatch."""
    windows = _spread_windows(tmp_path)
    sites = [(c, start + 500 + 40 * k, "A", "C", 30, 0)         # hom-alt, reads all ref
             for c, start, _ in windows for k in range(8)]
    bam = _multi_bam(str(tmp_path / "u.bam"), sites)
    vcf = _multi_vcf(str(tmp_path / "u.vcf.gz"),
                     [(c, p, r, a, (1, 1)) for c, p, r, a, *_ in sites])
    with ReadSource(bam) as rs:
        sc = rs.verify_sample_identity(vcf)
    assert sc.sampling == "spread"
    assert sc.concordance == 0.0
    assert sc.verdict() == "mismatch"


def test_a_region_restricted_alignment_falls_back_to_the_contiguous_scan(tmp_path):
    """A slice or an exome has no reads in most spread windows. Rather than say
    'inconclusive' for want of sites, the check scans the contigs it does hold,
    as it always did."""
    sites = [("chr1", 1_000_000 + 10 * k, "A", "C", 0, 30) for k in range(150)]
    bam = _multi_bam(str(tmp_path / "s.bam"), sites)
    vcf = _multi_vcf(str(tmp_path / "s.vcf.gz"),
                     [(c, p, r, a, (1, 1)) for c, p, r, a, *_ in sites])
    with ReadSource(bam) as rs:
        sc = rs.verify_sample_identity(vcf)
    assert sc.sampling == "contiguous"
    assert sc.n_evaluable == 150
    assert sc.verdict() == "match"


def test_spread_windows_cover_autosomes_only_and_interleave_them(tmp_path):
    """Sex chromosomes and the mitochondrion do not follow the het/hom-alt rule
    the check scores. Windows alternate between chromosomes, so a site quota
    reached early still leaves every chromosome sampled."""
    lengths = {**_LENGTHS, "chrX": 156_040_895, "chrM": 16_569}
    bam = _multi_bam(str(tmp_path / "m.bam"),
                     [(c, 1_000, "A", "C", 1, 0) for c in lengths], contigs=lengths)
    with ReadSource(bam) as rs:
        w = rs._spread_regions()
    names = [c for c, _, _ in w]
    assert "chrX" not in names and "chrM" not in names
    assert names[:4] == ["chr1", "chr2", "chr3", "chr4"]
    assert len(w) == 6 * 4
    assert all(0 <= s < e <= lengths[c] for c, s, e in w)


@needs_pgp
def test_real_unrelated_pair_is_called_a_mismatch():
    """HG002's reads against the unverified 30x genome's calls: matched build, matched
    contigs, different person. Nothing but the genotypes can tell."""
    REG = [("chr22", 42120000, 42155000), ("chr5", 70915000, 70965000),
           ("chr5", 70040000, 70090000), ("chr4", 3070000, 3080000)]
    with ReadSource(REAL_SLICE, expect_build="grch38") as rs:
        sc = rs.verify_sample_identity(PGP_VCF, regions=REG, max_sites=400)
    assert sc.n_evaluable > 100
    assert 0.70 < (sc.concordance or 0) < 0.88
    assert sc.verdict() == "mismatch"


# ── carrier callability ───────────────────────────────────────────────────────
# Third hardcoded path in this file, and the one the first pass missed: it
# named no Desktop directory, so a Desktop-only source scan did not see it.
_CARRIER = resolve_public_benchmark("giab-hg002-carrier")
CARRIER_SLICE = str(_CARRIER.path) if _CARRIER.available else ""
needs_carrier = pytest.mark.skipif(not _CARRIER.available,
                                   reason=_CARRIER.skip_reason)


@needs_carrier
def test_reads_separate_a_real_negative_from_an_unsequenced_position():
    """The distinction a callset cannot make.

    An absent row means both "reference here" and "never sequenced here", and
    the carrier panel reports both as untested -- 39 of 47 positions on a
    public 30x genome. Only reads can tell them apart, and the difference is
    economic as well as clinical: the reproductive arm scales with how many
    genes were actually assessed.
    """
    from core.reads import assess_carrier_callability
    with ReadSource(CARRIER_SLICE, expect_build="grch38") as rs:
        r = assess_carrier_callability(rs)
    assert r["n_positions"] >= 25
    c = r["counts"]
    # These reads cover most of the panel, so most positions are real negatives.
    assert c["screened_negative"] >= 20
    assert set(c) == {"screened_negative", "alternate_observed", "not_assessable", "not_covered"}
    for d in r["positions"].values():
        assert d["reason"].strip()

    # The property that matters is the DISCRIMINATION, not whether this
    # particular fixture happens to span every target. The slice was cut
    # before G542X, W1282X and N1303K joined the panel, so it has no reads
    # there -- and the layer reporting them `not_covered` rather than
    # `screened_negative` is the layer working, not failing. Reporting a
    # negative for a position with zero reads is the false reassurance this
    # whole module exists to prevent.
    #
    # Pinned by rsID so the gap cannot grow silently. Regenerating the slice
    # from the GIAB 300x source closes it; the source is not on this machine,
    # so it has NOT been regenerated.
    # rs80357914 (BRCA1 185delAG) joined on 2026-09-22, when the variant was
    # moved off rs80357906 to its own verified identity. Like the three CFTR
    # positions above it postdates the slice, so the layer reports it
    # `not_covered` -- correctly.
    FIXTURE_GAP = {"rs113993959", "rs77010898", "rs80034486", "rs80357914"}
    uncovered = {k for k, d in r["positions"].items()
                 if d["state"] == "not_covered"}
    assert uncovered <= FIXTURE_GAP, (
        f"a position outside the known fixture gap lost coverage: "
        f"{sorted(uncovered - FIXTURE_GAP)}")
    for k in uncovered:
        assert r["positions"][k]["effective_depth"] == 0.0
        assert r["positions"][k]["state"] != "screened_negative"


@needs_carrier
def test_the_gate_flags_the_locus_with_a_real_pseudogene():
    """GBA has a ~96% identical pseudogene, GBAP1, so mapping there is
    genuinely ambiguous. It is the one panel position these reads cannot
    support a call at, and it must not be reported as a negative."""
    from core.reads import assess_carrier_callability
    with ReadSource(CARRIER_SLICE, expect_build="grch38") as rs:
        r = assess_carrier_callability(rs)
    gba = r["positions"]["rs421016"]
    assert gba["gene"] == "GBA"
    assert gba["state"] == "not_assessable"
    assert gba["mq50_frac"] < 0.50
    # Depth alone would have passed it -- over 100x of reads are there.
    assert gba["effective_depth"] > 50


# ── the alternate-allele check on a covered site (2026-10-21) ─────────────────────────────────────────────────────────────────
class _Cov:
    n_reads, effective_depth, mq50_frac = 40, 30.0, 1.0

    def verdict(self):
        return "usable"


class _FakeReads:
    """A read source with scripted allele counts and indel support, for the check's own arithmetic."""

    def __init__(self, counts=None, indel=None, boom=False):
        self._c, self._i, self._boom = counts or {"A": 30, "C": 0, "G": 0, "T": 0}, indel or {"indel_reads": 0, "depth": 30}, boom

    def depth_profile(self, chrom, start, end):
        return _Cov()

    def allele_counts(self, chrom, pos):
        if self._boom:
            raise RuntimeError("x")
        from types import SimpleNamespace
        return SimpleNamespace(counts=self._c)

    def indel_support(self, chrom, pos, ref_len=1):
        if self._boom:
            raise RuntimeError("x")
        return self._i


def _assess(monkeypatch, src, rec):
    import core.genome_input as gi
    from core.reads import assess_carrier_callability
    monkeypatch.setattr(gi, "_carrier_position_map", lambda: {("1", 100): rec})
    return assess_carrier_callability(src)["positions"][rec.rsid]


def _rec(**kw):
    from core.genome_input import _CoordOnly
    d = dict(rsid="rsT", gene="G", ref="A", alt="G", vclass="snv")
    d.update(kw)
    return _CoordOnly(d["rsid"], d["gene"], d["ref"], d["alt"], d["vclass"])


def test_a_snv_with_alternate_reads_is_not_a_negative(monkeypatch):
    het = _assess(monkeypatch, _FakeReads({"A": 15, "C": 0, "G": 15, "T": 0}), _rec())
    assert het["state"] == "alternate_observed" and "15 of 30" in het["reason"]
    clean = _assess(monkeypatch, _FakeReads({"A": 29, "C": 0, "G": 1, "T": 0}), _rec())      # one error read is noise
    assert clean["state"] == "screened_negative"


def test_an_indel_with_supporting_reads_is_not_a_negative(monkeypatch):
    rec = _rec(ref="CTT", alt="C", vclass="delins")
    assert _assess(monkeypatch, _FakeReads(indel={"indel_reads": 14, "depth": 30}), rec)["state"] == "alternate_observed"
    assert _assess(monkeypatch, _FakeReads(indel={"indel_reads": 1, "depth": 30}), rec)["state"] == "screened_negative"


def test_a_check_that_cannot_run_is_never_a_negative(monkeypatch):
    assert _assess(monkeypatch, _FakeReads(boom=True), _rec())["state"] == "not_assessable"
    assert _assess(monkeypatch, _FakeReads(), _rec(alt=""))["state"] == "not_assessable"      # no alternate to look for


def test_indel_support_counts_distinct_reads_with_a_deletion(tmp_path):
    """The real pileup path on a synthetic BAM: 10 reads cover chr1:1,000,050; 4 carry a 3-base deletion there."""
    path = str(tmp_path / "d.bam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": GRCH38_CHR1}, {"SN": "chrM", "LN": 16569}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        for i in range(10):
            a = pysam.AlignedSegment(out.header)
            a.query_name, a.flag, a.reference_id, a.reference_start, a.mapping_quality = f"r{i}", 0, 0, 1_000_000, 60
            if i < 4:
                a.query_sequence = "A" * 97
                a.cigarstring = "50M3D47M"
            else:
                a.query_sequence = "A" * 100
                a.cigarstring = "100M"
            a.query_qualities = pysam.qualitystring_to_array("I" * len(a.query_sequence))
            out.write(a)
    pysam.index(path)
    rs = ReadSource(path)
    ev = rs.indel_support("chr1", 1_000_050, ref_len=4)
    rs.close()
    assert ev == {"indel_reads": 4, "depth": 10}
