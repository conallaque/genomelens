# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The sample-identity check reads a real gVCF (E-949).

Every variant record of a GATK gVCF is `G,<NON_REF>` and of a DeepVariant gVCF `G,<*>`, and a reference block carries the symbolic allele alone.
The first version of the check skipped every record with two ALTs and counted every block against its budget of records examined, so a real
gVCF gave no evaluable site and the pair read `inconclusive` whoever the reads belonged to. These fixtures have the shape of the two callers' files
(header lines, FORMAT keys, FILTER, symbolic alleles, END blocks), written as text so the shape is the file's own and not what pysam builds.
"""

from __future__ import annotations

import pytest

from core.reads import MIN_IDENTITY_SITES, ReadSource, _is_symbolic_allele

pysam = pytest.importorskip("pysam")

CHR1 = 248_956_422
FIRST = 1_000_000
STEP = 300                        # reads are 100 bases, so no two sites share a read
N_SITES = MIN_IDENTITY_SITES + 30


def _sites(n: int = N_SITES) -> list[tuple[int, str]]:
    """(position, genotype) of the person's non-reference SNVs: A>G, alternately hom-alt and het."""
    return [(FIRST + STEP * i, "0/1" if i % 2 else "1/1") for i in range(n)]


def _bam(path: str, sites: list[tuple[int, str]], *, same_person: bool = True) -> str:
    """Twenty reads over each site: ten of each allele at a het, all alternate at a hom-alt; or all reference when `same_person` is False."""
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": CHR1}]}
    with pysam.AlignmentFile(path, "wb", header=header) as out:
        k = 0
        for pos, gt in sites:
            for j in range(20):
                allele = "A" if not same_person else ("G" if gt == "1/1" or j % 2 else "A")
                seq = "A" * 50 + allele + "A" * 49
                a = pysam.AlignedSegment(out.header)
                a.query_name = f"r{k}"
                k += 1
                a.query_sequence = seq
                a.query_qualities = pysam.qualitystring_to_array("I" * 100)
                a.flag = 0
                a.reference_id = 0
                a.reference_start = pos - 51          # the base at offset 50 is position `pos`
                a.mapping_quality = 60
                a.cigarstring = "100M"
                out.write(a)
    pysam.index(path)
    return path


_GATK_HEADER = """##fileformat=VCFv4.2
##ALT=<ID=NON_REF,Description="Represents any possible alternative allele not already represented at this location by REF and ALT">
##FILTER=<ID=LowQual,Description="Low quality">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for the ref and alt alleles in the order listed">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum DP observed within the GVCF block">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification">
##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">
##INFO=<ID=END,Number=1,Type=Integer,Description="Stop position of the interval">
##GATKCommandLine=<ID=HaplotypeCaller,CommandLine="HaplotypeCaller  --emit-ref-confidence GVCF",Version="4.7.0.0",Date="December 7, 2026">
##contig=<ID=chr1,length=248956422>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	sample
"""

_DV_HEADER = """##fileformat=VCFv4.2
##FILTER=<ID=PASS,Description="All filters passed">
##FILTER=<ID=RefCall,Description="Genotyping model thinks this site is reference.">
##FILTER=<ID=LowQual,Description="Confidence in this variant being real is below calling threshold.">
##ALT=<ID=*,Description="Represents any possible alternative allele at this location">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position (for use with symbolic alleles)">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Conditional genotype quality">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">
##FORMAT=<ID=MIN_DP,Number=1,Type=Integer,Description="Minimum DP observed within the GVCF block.">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Read depth for each allele">
##FORMAT=<ID=VAF,Number=A,Type=Float,Description="Variant allele fractions.">
##FORMAT=<ID=PL,Number=G,Type=Integer,Description="Phred-scaled genotype likelihoods rounded to the closest integer">
##contig=<ID=chr1,length=248956422>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	sample
"""


def _gatk_gvcf(path: str, sites, *, blocks_per_gap: int = 0, extra: list[tuple[int, str]] = ()) -> str:
    """A GATK-shaped gVCF: variants as `G,<NON_REF>` with FILTER '.', blocks as `<NON_REF>` with END; `extra` is (position, the record's fields from REF to the sample column)."""
    rows: list[tuple[int, str]] = []
    for pos, gt in sites:
        ad = "0,31,0" if gt == "1/1" else "17,14,0"
        pl = "1051,92,0,1051,92,1051" if gt == "1/1" else "300,0,500,330,540,870"
        rows.append((pos, f"chr1\t{pos}\t.\tA\tG,<NON_REF>\t1037.06\t.\tDP=31\tGT:AD:DP:GQ:PL\t{gt}:{ad}:31:92:{pl}"))
        for b in range(blocks_per_gap):               # small blocks in the gap that follows the site
            lo = pos + 1 + b * 10
            rows.append((lo, f"chr1\t{lo}\t.\tA\t<NON_REF>\t.\t.\tEND={lo + 9}\tGT:DP:GQ:MIN_DP:PL\t0/0:30:90:28:0,90,900"))
    rows += [(p, f"chr1\t{p}\t.\t" + rest) for p, rest in extra]
    return _write(path, _GATK_HEADER, rows)


def _dv_gvcf(path: str, sites, *, blocks_per_gap: int = 0) -> str:
    """A DeepVariant-shaped gVCF: variants as `G,<*>` with FILTER PASS, blocks as `<*>` with END."""
    rows: list[tuple[int, str]] = []
    for pos, gt in sites:
        ad = "0,31" if gt == "1/1" else "17,14"
        vaf = "1" if gt == "1/1" else "0.45"
        rows.append((pos, f"chr1\t{pos}\t.\tA\tG,<*>\t40.6\tPASS\t.\tGT:GQ:DP:AD:VAF:PL\t{gt}:40:31:{ad},0:{vaf},0:49,0,40,990,990,990"))
        for b in range(blocks_per_gap):
            lo = pos + 1 + b * 10
            rows.append((lo, f"chr1\t{lo}\t.\tA\t<*>\t0\t.\tEND={lo + 9}\tGT:GQ:MIN_DP:PL\t0/0:50:28:0,90,900"))
    return _write(path, _DV_HEADER, rows)


def _write(path: str, header: str, rows: list[tuple[int, str]]) -> str:
    text = path[:-3] if path.endswith(".gz") else path
    with open(text, "w") as fh:
        fh.write(header)
        for _, line in sorted(rows, key=lambda r: r[0]):
            fh.write(line + "\n")
    pysam.tabix_compress(text, path, force=True)
    pysam.tabix_index(path, preset="vcf", force=True)
    return path


def _check(bam: str, vcf: str, **kw):
    with ReadSource(bam) as rs:
        return rs.verify_sample_identity(vcf, regions=[("chr1", FIRST - 1000, FIRST + STEP * N_SITES + 1000)], **kw)


def test_the_symbolic_alleles_a_real_gvcf_writes_are_recognised():
    for sym in ("<NON_REF>", "<*>", "*", "<DEL>", "A]chr2:321681]", "[chr2:321682[T", "", None):
        assert _is_symbolic_allele(sym), sym
    for real in ("A", "G", "TA", "ACGT"):
        assert not _is_symbolic_allele(real), real


@pytest.mark.parametrize("make, blocks", [(_gatk_gvcf, 0), (_dv_gvcf, 0), (_gatk_gvcf, 8), (_dv_gvcf, 8)], ids=["gatk", "deepvariant", "gatk-with-blocks", "deepvariant-with-blocks"])
def test_a_gvcf_of_the_same_person_as_the_reads_is_a_match(tmp_path, make, blocks):
    """Both callers' shapes: the real ALT is scored, the symbolic one is ignored, and the blocks between the sites change nothing."""
    sites = _sites()
    sc = _check(_bam(str(tmp_path / "s.bam"), sites), make(str(tmp_path / "s.g.vcf.gz"), sites, blocks_per_gap=blocks))
    assert sc.n_evaluable == len(sites)
    assert sc.n_supported == len(sites)
    assert sc.concordance == 1.0
    assert sc.verdict() == "match"


def test_a_gvcf_of_another_person_than_the_reads_is_a_mismatch(tmp_path):
    """The reads carry only the reference allele; every het and hom-alt call is contradicted. Before the fix this read `inconclusive`, the same as a match."""
    sites = _sites()
    sc = _check(_bam(str(tmp_path / "s.bam"), sites, same_person=False), _gatk_gvcf(str(tmp_path / "s.g.vcf.gz"), sites))
    assert sc.n_evaluable == len(sites)
    assert sc.n_supported == 0
    assert sc.verdict() == "mismatch"


def test_reference_blocks_do_not_use_up_the_budget_of_records_examined(tmp_path):
    """A GATK gVCF has a block every few bases. With 25 blocks after every site and `max_scan` of 500, counting blocks would stop the scan after about 20 sites;
    only the variant records count, so all of them are read (130 < 500)."""
    sites = _sites()
    vcf = _gatk_gvcf(str(tmp_path / "s.g.vcf.gz"), sites, blocks_per_gap=25)
    sc = _check(_bam(str(tmp_path / "s.bam"), sites), vcf, max_scan=500)
    assert sc.n_evaluable == len(sites)
    assert sc.verdict() == "match"


def test_the_cap_on_blocks_bounds_the_time_spent_reading_them(tmp_path):
    """`max_blocks` stops the scan when the file offers only blocks in the window: with a cap of 10 and 25 blocks before the first site nothing is evaluable."""
    sites = _sites()
    vcf = _gatk_gvcf(str(tmp_path / "s.g.vcf.gz"), sites, extra=[(FIRST - 900 + 10 * i, f"A\t<NON_REF>\t.\t.\tEND={FIRST - 891 + 10 * i}\tGT:DP:GQ:MIN_DP:PL\t0/0:30:90:28:0,90,900") for i in range(25)])
    sc = _check(_bam(str(tmp_path / "s.bam"), sites), vcf, max_blocks=10)
    assert sc.n_evaluable == 0
    assert sc.verdict() == "inconclusive"


def test_a_call_that_names_the_symbolic_allele_is_not_scored(tmp_path):
    """GT 1/2 on `G,<NON_REF>` calls the symbolic allele, which no read can carry: the record is left out, not counted as a failure."""
    sites = _sites()
    odd = [(FIRST + STEP * N_SITES + 100 * i, "A\tG,<NON_REF>\t50\t.\t.\tGT:AD:DP:GQ:PL\t1/2:0,15,15:30:99:900,500,400,500,0,900") for i in range(10)]
    sc = _check(_bam(str(tmp_path / "s.bam"), sites), _gatk_gvcf(str(tmp_path / "s.g.vcf.gz"), sites, extra=odd))
    assert sc.n_evaluable == len(sites)
    assert sc.n_supported == len(sites)


def test_a_record_with_two_real_alts_is_not_scored(tmp_path):
    """`G,T,<NON_REF>` is multiallelic once the symbolic allele is set aside: the het/hom-alt rule does not apply."""
    sites = _sites()
    multi = [(FIRST + STEP * N_SITES + 100 * i, "A\tG,T,<NON_REF>\t50\t.\t.\tGT:AD:DP:GQ:PL\t1/2:0,15,15,0:30:99:900,500,400,500,0,900,500,400,0,0") for i in range(10)]
    sc = _check(_bam(str(tmp_path / "s.bam"), sites), _gatk_gvcf(str(tmp_path / "s.g.vcf.gz"), sites, extra=multi))
    assert sc.n_evaluable == len(sites)


def test_a_filtered_gvcf_record_is_not_scored(tmp_path):
    """A DeepVariant record that did not pass (RefCall or LowQual) is left out, as it is in a variants-only file; GATK's '.' counts as unfiltered."""
    sites = _sites()
    vcf = _dv_gvcf(str(tmp_path / "s.g.vcf.gz"), sites)
    text = str(tmp_path / "s.g.vcf")
    import gzip
    with gzip.open(vcf, "rt") as fh:
        lines = fh.read().splitlines()
    out, n = [], 0
    for line in lines:
        if not line.startswith("#") and "\tPASS\t" in line and n < 20:
            line = line.replace("\tPASS\t", "\tLowQual\t")
            n += 1
        out.append(line)
    with open(text, "w") as fh:
        fh.write("\n".join(out) + "\n")
    pysam.tabix_compress(text, vcf, force=True)
    pysam.tabix_index(vcf, preset="vcf", force=True)
    sc = _check(_bam(str(tmp_path / "s.bam"), sites), vcf)
    assert sc.n_evaluable == len(sites) - 20


def test_a_haploid_reference_call_is_not_scored_and_a_haploid_alternate_call_is(tmp_path):
    """A hemizygous call (a man's X or Y, a ploidy-1 caller) has one GT index: '0' is reference and says nothing about who the reads belong to; '1' is alternate and needs the alternate allele in the reads."""
    sites = _sites()
    ref_calls = [(FIRST + STEP * N_SITES + 100 * i, "A\tG,<NON_REF>\t50\t.\t.\tGT:AD:DP:GQ:PL\t0:30,0,0:30:99:0,300,300") for i in range(10)]
    sc = _check(_bam(str(tmp_path / "s.bam"), sites), _gatk_gvcf(str(tmp_path / "s.g.vcf.gz"), sites, extra=ref_calls))
    assert sc.n_evaluable == len(sites)
    far = FIRST + STEP * N_SITES + 500
    alt = [(far, "A\tG,<NON_REF>\t50\t.\t.\tGT:AD:DP:GQ:PL\t1:0,30,0:30:99:300,0,300")]
    same = _bam(str(tmp_path / "t.bam"), [*sites, (far, "1/1")])
    sc2 = _check(same, _gatk_gvcf(str(tmp_path / "t.g.vcf.gz"), sites, extra=alt))
    assert sc2.n_evaluable == len(sites) + 1
    assert sc2.n_supported == len(sites) + 1


def test_a_variants_only_vcf_is_scored_as_before(tmp_path):
    """No symbolic allele anywhere: one ALT per record, as the earlier tests of the check write them."""
    sites = _sites()
    rows = [(pos, f"chr1\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t{gt}") for pos, gt in sites]
    sc = _check(_bam(str(tmp_path / "s.bam"), sites), _write(str(tmp_path / "v.vcf.gz"), _GATK_HEADER, rows))
    assert sc.n_evaluable == len(sites)
    assert sc.verdict() == "match"
