# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The evidence layer: what the callset says, and who said it.

WHAT THIS GUARDS. Interpretation used to run on a five-column frame whose only
statement about a locus was a two-character genotype string. Depth, allele
depths, genotype quality, FILTER, reference-block MinDP and the caller were all
present in the input and all discarded, so no locus could be assigned an
evidence state and "not covered" was indistinguishable from "covered and
nothing called".

The case that motivated it, measured on the 30x genome: F508del sits in
a reference block at chr7:117,559,480-117,562,379 with MinDP 18. Eighteen reads
minimum and nothing called -- by `bcftools mpileup`, a pileup caller with no
local reassembly. The same block at the same depth IS adequate evidence of
hom-reference for a substitution. One block, two variant classes, two states,
and the discriminating fact is a property of the caller.
"""
from __future__ import annotations

import os

import pytest

pysam = pytest.importorskip("pysam")

from core.benchmarks import (UnverifiedPublicProvenance,
                             resolve_public_benchmark)
from core.caller_profile import UNKNOWN, capability_for
from core.findings import (MIN_DP_NEGATIVE, EvidenceState, LocusEvidence,
                           assign_state, is_length_changing, variant_class_of)

# Resolved through `core.benchmarks`, never hardcoded and never searched for.
# This was `~/Desktop/unverified-wgs-30x.snp-indel.genome.vcf.gz`; when that file
# was deleted, eight tests here went from passing to skipping while the suite
# total stayed the same size, so nothing announced it.
# QUARANTINED. `unverified-wgs-30x` carries public_status "operator_attested":
# no source URL, accession, DOI, consent statement or licence, and a full
# header scan found zero public-cohort identifiers. The resolver now
# refuses it unless the caller says out loud that it is using a fixture
# whose public origin is asserted rather than established. These tests
# describe their subject as a public benchmark, so they skip instead.
try:
    _PGP = resolve_public_benchmark("unverified-wgs-30x")
    _QUARANTINE = ""
except UnverifiedPublicProvenance as _e:
    _PGP = None
    _QUARANTINE = f"quarantined: {_e}"
PUBLIC = str(_PGP.path) if (_PGP and _PGP.available) else ""
needs_public = pytest.mark.skipif(
    not (_PGP and _PGP.available),
    reason=_QUARANTINE or (_PGP.skip_reason if _PGP else "unavailable"))

HEADER = (
    "##fileformat=VCFv4.2\n"
    "##reference=GRCh38\n"
    "##contig=<ID=7,length=159345973>\n"
    '##FILTER=<ID=LowQUAL,Description="low quality">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n'
    '##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")


def _vcf(tmp_path, body: str, source_line: str = "") -> str:
    """Write a bgzipped, tabix-indexed VCF and return its path."""
    raw = tmp_path / "t.vcf"
    hdr = HEADER
    if source_line:
        hdr = HEADER.replace("##reference=GRCh38\n",
                             f"##reference=GRCh38\n{source_line}\n")
    raw.write_text(hdr + body)
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    return gz


def _reader(path):
    from core.evidence import EvidenceReader
    return EvidenceReader(path)


# ── the enum's own contract ──────────────────────────────────────────────────

def test_only_one_state_is_a_negative_claim():
    """Every other state must not read as a screened negative.

    Three of the seven arise from MISSING evidence. Collapsing them with the
    one state that asserts absence is the false-reassurance failure the whole
    module exists to prevent.
    """
    negatives = [s for s in EvidenceState if s.is_negative_claim]
    assert negatives == [EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE]
    for s in (EvidenceState.NOT_TESTED, EvidenceState.INSUFFICIENT_COVERAGE,
              EvidenceState.LOW_QUALITY, EvidenceState.UNRESOLVED,
              EvidenceState.UNSUPPORTED_BY_SHORT_READ):
        assert not s.is_negative_claim, s


@pytest.mark.parametrize("ref,alt,cls,length_changing", [
    ("G", "A", "snv", False), ("AT", "GC", "mnv", False),
    ("ATCT", "A", "del", True), ("T", "TA", "ins", True),
])
def test_variant_class_from_alleles(ref, alt, cls, length_changing):
    assert variant_class_of(ref, alt) == cls
    assert is_length_changing(cls) is length_changing


# ── caller capability ────────────────────────────────────────────────────────

def test_pileup_callers_do_not_exclude_indels_but_do_exclude_snvs():
    c = capability_for("bcftools", "1.11")
    assert c.local_assembly is False
    assert c.refblock_excludes_indels is False
    assert c.refblock_excludes_snvs is True


def test_assembly_callers_exclude_both():
    for tok in ("deepvariant", "HaplotypeCaller"):
        c = capability_for(tok)
        assert c.local_assembly is True, tok
        assert c.refblock_excludes_indels is True, tok


def test_an_unknown_caller_supports_no_negative_claim():
    """Guessing a capability is how an unexamined locus reports as negative."""
    for tok in ("", "someBrandNewCaller2031"):
        c = capability_for(tok)
        assert c.refblock_excludes_snvs is False, tok
        assert c.refblock_excludes_indels is False, tok
    ev = LocusEvidence(
        assembly="GRCh38", chrom="7", pos=100, ref="G", alt="A",
        variant_class="snv", evidence_source="reference_block",
        min_block_depth=60, capability=capability_for("someBrandNewCaller2031"))
    st, why = assign_state(ev)
    assert st is EvidenceState.NOT_TESTED
    assert not st.is_negative_claim
    assert "no negative claim" in why


# ── the seven states, from the minimum evidence that produces each ──────────

def _ev(**kw):
    base = dict(assembly="GRCh38", chrom="7", pos=100, ref="G", alt="A",
                variant_class="snv", capability=capability_for("bcftools", "1.11"))
    base.update(kw)
    return LocusEvidence(**base)


def test_positive_requires_a_call_with_quality():
    st, why = assign_state(_ev(evidence_source="variant_record", alt_dosage=1,
                               depth=30, allele_depths=(14, 16),
                               allele_fraction=16 / 30, genotype_quality=99,
                               filter_status="PASS", genotype="0/1"))
    assert st is EvidenceState.POSITIVE
    assert "DP=30" in why and "GQ=99" in why


def test_low_quality_when_gq_is_below_threshold():
    st, _ = assign_state(_ev(evidence_source="variant_record", alt_dosage=1,
                             depth=25, genotype_quality=8, filter_status="PASS"))
    assert st is EvidenceState.LOW_QUALITY
    assert not st.is_negative_claim


def test_low_quality_when_filter_is_not_pass():
    st, _ = assign_state(_ev(evidence_source="variant_record", alt_dosage=1,
                             depth=25, genotype_quality=99,
                             filter_status="LowQUAL"))
    assert st is EvidenceState.LOW_QUALITY


def test_negative_with_adequate_evidence_needs_depth_and_a_capable_caller():
    st, why = assign_state(_ev(evidence_source="reference_block",
                               min_block_depth=18, block_span=(90, 3000)))
    assert st is EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE
    # The claim must carry its own basis: depth, threshold, class, caller.
    assert "MinDP=18" in why and str(MIN_DP_NEGATIVE) in why
    assert "class=snv" in why and "bcftools" in why


def test_insufficient_coverage_below_the_threshold():
    st, why = assign_state(_ev(evidence_source="reference_block",
                               min_block_depth=MIN_DP_NEGATIVE - 1))
    assert st is EvidenceState.INSUFFICIENT_COVERAGE
    assert not st.is_negative_claim


def test_not_tested_when_nothing_spans_the_locus():
    st, why = assign_state(_ev(evidence_source="absent"))
    assert st is EvidenceState.NOT_TESTED
    assert "no record" in why


def test_a_block_with_no_depth_evidence_establishes_nothing():
    st, why = assign_state(_ev(evidence_source="reference_block",
                               min_block_depth=None, depth=None))
    assert st is EvidenceState.NOT_TESTED
    assert not st.is_negative_claim


def test_unresolved_for_an_indel_under_a_pileup_caller():
    """THE MEASURED CASE. Depth is not the problem; the caller is."""
    st, why = assign_state(_ev(ref="ATCT", alt="A", variant_class="del",
                               evidence_source="reference_block",
                               min_block_depth=18,
                               block_span=(117559480, 117562379)))
    assert st is EvidenceState.UNRESOLVED
    assert not st.is_negative_claim
    assert "caller_capability" in why
    assert "117559480-117562379" in why      # span retained
    assert "MinDP=18" in why                 # depth retained
    assert "local reassembly" in why          # the basis


def test_the_same_block_gives_an_indel_and_an_snv_different_states():
    """One reference block, two variant classes, two answers.

    G85E and 394delTT sit 4 bp apart inside the same block on the public
    genome. Any rule that keys only on the block cannot distinguish them.
    """
    block = dict(evidence_source="reference_block", min_block_depth=18,
                 block_span=(117507447, 117510257))
    snv, _ = assign_state(_ev(ref="G", alt="A", variant_class="snv", **block))
    indel, _ = assign_state(_ev(ref="CTT", alt="C", variant_class="del", **block))
    assert snv is EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE
    assert indel is EvidenceState.UNRESOLVED
    assert snv is not indel


def test_an_indel_under_an_assembly_caller_can_be_negative():
    """The indel rule is derived from capability, not hardcoded by class."""
    st, why = assign_state(_ev(ref="ATCT", alt="A", variant_class="del",
                               evidence_source="reference_block",
                               min_block_depth=30,
                               capability=capability_for("deepvariant")))
    assert st is EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE
    assert "local reassembly" in why


# ── reading a real file ──────────────────────────────────────────────────────

def test_format_fields_round_trip_from_a_variant_record(tmp_path):
    path = _vcf(tmp_path,
                "7\t100\t.\tG\tA\t500\tPASS\t.\tGT:DP:AD:GQ\t0/1:30:14,16:99\n")
    with _reader(path) as er:
        e = er.at("7", 100, "G", "A")
    assert e.evidence_source == "variant_record"
    assert e.genotype == "0/1" and e.zygosity == "het" and e.alt_dosage == 1
    assert e.depth == 30
    assert e.allele_depths == (14, 16)
    assert e.alt_depth == 16
    assert e.allele_fraction == pytest.approx(16 / 30, abs=1e-6)
    assert e.genotype_quality == 99
    assert e.filter_status == "PASS"
    assert e.state is EvidenceState.POSITIVE


def test_reference_block_mindp_and_span_are_parsed(tmp_path):
    """`END=` is consumed by pysam into `record.stop`, not left in INFO."""
    path = _vcf(tmp_path,
                "7\t90\t.\tT\t.\t.\tPASS\tEND=3000;MinDP=18\tGT:DP\t0/0:18\n")
    with _reader(path) as er:
        e = er.at("7", 500, "G", "A")
    assert e.evidence_source == "reference_block"
    assert e.min_block_depth == 18
    assert e.block_span == (90, 3000)


def test_missing_ad_and_gq_never_yields_a_negative(tmp_path):
    """Vendor VCFs often carry neither. Absent evidence is not absence."""
    path = _vcf(tmp_path, "7\t90\t.\tT\t.\t.\tPASS\tEND=3000\tGT\t0/0\n")
    with _reader(path) as er:
        e = er.at("7", 500, "G", "A")
    assert not e.state.is_negative_claim
    assert e.state is EvidenceState.NOT_TESTED


def test_a_locus_outside_every_record_is_not_tested(tmp_path):
    path = _vcf(tmp_path, "7\t100\t.\tG\tA\t500\tPASS\t.\tGT:DP:GQ\t0/1:25:99\n")
    with _reader(path) as er:
        e = er.at("7", 999_999, "G", "A")
    assert e.state is EvidenceState.NOT_TESTED


def test_a_variant_record_for_a_different_allele_is_not_a_positive(tmp_path):
    """A call at the position says nothing about the allele asked about."""
    path = _vcf(tmp_path, "7\t100\t.\tG\tC\t500\tPASS\t.\tGT:DP:AD:GQ\t0/1:30:15,15:99\n")
    with _reader(path) as er:
        e = er.at("7", 100, "G", "A")
    assert e.state is not EvidenceState.POSITIVE
    assert e.alt_dosage in (0, None)


def test_caller_is_recovered_from_the_header_not_the_vendor_string(tmp_path):
    """`##source=` precedes `##bcftoolsVersion=`, so first-wins picked the
    vendor string and reported the wrong provenance."""
    path = _vcf(tmp_path,
                "7\t100\t.\tG\tA\t500\tPASS\t.\tGT:DP:GQ\t0/1:25:99\n",
                source_line="##source=SomeVendor.com (30x WGS)\n"
                            "##bcftoolsVersion=1.11+htslib-1.11")
    from core.evidence import header_provenance
    p = header_provenance(path)
    assert p["caller_token"] == "bcftools"
    assert p["caller_version"].startswith("1.11")
    assert p["source"] == "SomeVendor.com (30x WGS)"
    with _reader(path) as er:
        assert er.capability.name == "bcftools_mpileup"
        assert er.capability.local_assembly is False


# ── against one unverified 30x genome: withheld from this release ─────────
# The tests that read one 30x genome are withheld from this release. Its public
# status could not be established (its provenance check halted on 2026-09-10),
# so no per-locus value from it is published. The resolver's refusal of that
# file stays covered in test_benchmark_resolution.py.
