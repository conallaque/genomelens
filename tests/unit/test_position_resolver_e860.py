# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-860, E-861, E-799, E-794 root: one per-build position resolver for registry loci (RC9, 2026-12-05).

Every registry table writes its positions on GRCh38. The carrier evidence lookup and the key-variant coverage check asked a GRCh37 callset at those GRCh38 positions: on a gVCF a reference block over the WRONG place reads as a confident "no variant",
and the coverage grade could be inflated by a block that belongs to another locus. `core/position_resolver.py` gives the position and alleles of the input's own build, fails closed where there is no GRCh37 entry, and complements the alleles of a strand-flipped row.
"""
from __future__ import annotations

import pysam
import pytest

from core import position_resolver as P

MTHFR38 = ("1", 11_796_321, "G", "A")


def test_grch38_passes_through_and_grch37_is_lifted():
    assert P.resolve("rs1801133", "GRCh38", MTHFR38).as_tuple() == MTHFR38
    loc = P.resolve("rs1801133", "grch37", MTHFR38)
    assert (loc.chrom, loc.pos, loc.build, loc.strand_flipped) == ("1", 11_856_378, "grch37", False) and loc.ref == "G" and loc.alt == "A"


def test_a_strand_flipped_row_gets_complement_alleles_at_its_grch37_position():
    loc = P.resolve("rs10993994", "grch37", ("10", 46_046_326, "A", "G"))
    assert loc.as_tuple() == ("10", 51_549_496, "T", "C") and loc.strand_flipped is True


@pytest.mark.parametrize("build", [None, "", "unknown", "mixed", "grch36"])
def test_an_unknown_build_resolves_nothing(build):
    assert P.resolve("rs1801133", build, MTHFR38) is None and P.lift_pairs({"rs1801133": ("1", 11_796_321)}, build) == {}


def test_a_row_with_no_grch37_entry_fails_closed_never_to_the_grch38_position():
    assert P.resolve("rs0000000000", "grch37", ("1", 123, "A", "G")) is None
    out, missing = P.resolve_many({"rs1801133": MTHFR38, "rs0000000000": ("1", 123, "A", "G")}, "grch37")
    assert list(out) == ["rs1801133"] and missing == ["rs0000000000"]
    assert P.lift_pairs({"rs0000000000": ("1", 123)}, "grch37") == {}


class _Reader:
    def __init__(self, assembly):
        self.assembly, self.asked = assembly, []

    def at(self, chrom, pos, ref, alt):
        self.asked.append((chrom, pos, ref, alt))
        raise OSError("stand-in: no records")


def test_the_carrier_evidence_lookup_asks_a_grch37_callset_at_its_own_position(monkeypatch):
    from risk import carrier
    monkeypatch.setattr(carrier, "_canonical_targets_by_rsid", lambda: {"rs1801133": MTHFR38, "rs0000000000": ("1", 123, "A", "G")})
    rd = _Reader("grch37")
    recs = [{"rsid": "rs1801133", "gene": "MTHFR"}, {"rsid": "rs0000000000", "gene": "X"}]
    carrier._attach_evidence(recs, rd)
    assert rd.asked == [("1", 11_856_378, "G", "A")]                      # the lifted position, never chr1:11,796,321
    assert "evidence lookup failed" in recs[0]["evidence_reason"]
    assert recs[1]["evidence_state"] is None and "no position for this target on the callset's build" in recs[1]["evidence_reason"]


def test_the_carrier_evidence_lookup_on_grch38_is_unchanged(monkeypatch):
    from risk import carrier
    monkeypatch.setattr(carrier, "_canonical_targets_by_rsid", lambda: {"rs1801133": MTHFR38})
    rd = _Reader("GRCh38")
    carrier._attach_evidence([{"rsid": "rs1801133", "gene": "MTHFR"}], rd)
    assert rd.asked == [MTHFR38]


def test_an_unknown_build_callset_is_not_asked_at_all(monkeypatch):
    from risk import carrier
    monkeypatch.setattr(carrier, "_canonical_targets_by_rsid", lambda: {"rs1801133": MTHFR38})
    rd = _Reader("unknown")
    recs = [{"rsid": "rs1801133", "gene": "MTHFR"}]
    carrier._attach_evidence(recs, rd)
    assert rd.asked == [] and recs[0]["evidence_state"] is None


def _gvcf_with_block_over_grch38_mthfr(tmp_path):
    body = ("##fileformat=VCFv4.2\n##contig=<ID=1,length=249250621>\n##ALT=<ID=NON_REF,Description=\"x\">\n##INFO=<ID=END,Number=1,Type=Integer,Description=\"e\">\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"g\">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"d\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
            "1\t11796000\t.\tN\t<NON_REF>\t.\tPASS\tEND=11796600\tGT:DP\t0/0:30\n")       # a block over the GRCh38 position only
    p = tmp_path / "g.vcf"
    p.write_text(body)
    pysam.tabix_compress(str(p), str(p) + ".gz", force=True)
    pysam.tabix_index(str(p) + ".gz", preset="vcf", force=True)
    return str(p) + ".gz"


def test_a_block_over_the_grch38_position_does_not_cover_the_variant_on_a_grch37_callset(tmp_path):
    from core.qc import positions_covered
    path = _gvcf_with_block_over_grch38_mthfr(tmp_path)
    wanted38 = {"rs1801133": ("1", 11_796_321)}
    assert positions_covered(path, P.lift_pairs(wanted38, "grch38")) == {"rs1801133"}
    assert positions_covered(path, P.lift_pairs(wanted38, "grch37")) == set()           # the wrong-place block no longer counts as coverage


class _Rd:
    available = True

    def __init__(self, assembly):
        self.assembly, self.asked = assembly, []

    def at(self, *a):
        self.asked.append(a)
        raise AssertionError("the reader must not be asked")


@pytest.mark.parametrize("assembly", ["grch37", "unknown", "GRCh36"])
def test_the_curated_indel_dose_is_not_read_from_a_callset_of_another_build(assembly):
    from core.evidence import indel_dose_from_evidence
    rd = _Rd(assembly)
    assert indel_dose_from_evidence("rs80338939", rd) is None and rd.asked == []


@pytest.mark.parametrize("assembly, ok", [("GRCh38", True), ("grch38", True), ("grch37", False), ("unknown", False)])
def test_the_cpic_positions_are_asked_only_of_a_grch38_reader(assembly, ok):
    from pgx.drug_phenotypes import _reader_is_grch38
    assert _reader_is_grch38(_Rd(assembly)) is ok and _reader_is_grch38(None) is False


def test_the_allergy_indel_vcf_scan_is_skipped_on_a_grch37_callset(monkeypatch):
    from risk import allergy_genetics as A
    called = []
    monkeypatch.setattr(A, "_vcf_records_at", lambda path, targets: called.append(targets) or {})
    for build in ("grch37", "unknown"):
        A.analyze_allergy_genetics(None, vcf_path="/nonexistent.vcf.gz", build=build)
    assert called == []
    A.analyze_allergy_genetics(None, vcf_path="/nonexistent.vcf.gz", build="grch38")
    assert len(called) == 1


def test_on_lane_cs_grch37_gvcf_the_carriers_are_found_and_the_wrong_place_negatives_are_gone():
    """E-863 at function level: asked at the GRCh38 positions, the GRCh37 gVCF answered 'negative with adequate evidence' for 48 of 49 targets and found no carrier (blocks at other loci); at the lifted positions the two real carriers are positive, and the target with no GRCh37 position is not asked."""
    import collections
    import os

    from core.evidence import EvidenceReader
    from risk import carrier
    path = os.path.join(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal", "inputs/HG002.lanec-depthblocks.grch37.g.vcf.gz")
    if not os.path.exists(path):
        pytest.skip("Lane C's GRCh37 gVCF is not on this machine")
    targets = carrier._canonical_targets_by_rsid()
    rd = EvidenceReader(path, assembly="grch37")
    old = collections.Counter(rd.at(*t).state.value for t in targets.values())
    recs = [{"rsid": r, "gene": ""} for r in targets]
    carrier._attach_evidence(recs, rd)
    new = collections.Counter(r.get("evidence_state") for r in recs)
    assert old.get("positive", 0) == 0 and new["positive"] == 2
    assert sum(new.values()) == len(targets)


def test_the_eleven_sites_where_the_grch37_assembly_carries_the_other_allele_resolve_with_their_hg19_base():
    """E-716's sites (CYP3A5 rs776746, rs6025, rs1135840, rs505922 and seven more) are served: GRCh37 position, the hs37d5 base as the reference, the GRCh38 reference letter as an alternate."""
    from core import grch37_positions as G37
    rd = G37._doc()["snv_ref_differs"]
    assert {"rs776746", "rs6025", "rs1135840", "rs505922"} <= set(rd) and len(rd) == 11
    loc = P.resolve("rs776746", "grch37", ("7", 99_672_916, "T", "A,C,G"))
    assert loc.as_tuple()[:3] == ("7", 99_270_539, "C") and "T" in loc.alt.split(",") and "C" not in loc.alt.split(",") and not loc.strand_flipped
    assert P.lift_pairs({"rs6025": ("1", 169_549_811)}, "grch37") == {"rs6025": ("1", 169_519_049)}


def test_factor_v_leiden_on_a_grch37_homozygote_reads_two_copies_not_no_alternate_allele():
    """E-868: Lane C's synthetic Leiden homozygote on a GRCh37 gVCF. hg19 carries the Leiden base (T) where GRCh38 carries C, so a hom-reference block is two copies of the target, and the carrier evidence says so."""
    import os

    from core.evidence import EvidenceReader
    from risk import carrier
    path = os.path.join(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data") + "/hg002-rehearsal", "inputs/HG002.lanec-spike-rs6025.grch37.g.vcf.gz")
    if not os.path.exists(path):
        pytest.skip("Lane C's synthetic GRCh37 Leiden gVCF is not on this machine")
    recs = [{"rsid": "rs6025", "gene": "F5"}]
    carrier._attach_evidence(recs, EvidenceReader(path, assembly="grch37"))
    r = recs[0]
    assert r["evidence_state"] == "positive" and r["evidence_supports_negative"] is False and "2 copies of the target allele" in r["evidence_reason"], r["evidence_reason"]


class _Rd2:
    available = True

    def __init__(self, ev):
        self.assembly, self._ev, self.asked = "grch37", ev, []

    def at(self, chrom, pos, ref, alt):
        self.asked.append((chrom, pos, ref, alt))
        return self._ev


@pytest.mark.parametrize("dose_of_other, copies, state", [(1, 1, "positive"), (2, 0, "negative_with_adequate_evidence")])
def test_a_leiden_het_and_a_non_carrier_on_grch37_are_read_from_the_other_base(dose_of_other, copies, state, monkeypatch):
    """A record at the site: T/C is one copy of the target (T), C/C none."""
    from core.findings import EvidenceState
    from risk import carrier

    class _E:
        evidence_source = "variant_record"
        alt_dosage = dose_of_other
        reason = "r"

        class state:
            value = "positive"
            is_negative_claim = False

        def as_dict(self):
            return {}
        depth = allele_fraction = genotype_quality = min_block_depth = caller = variant_class = None

        class capability:
            local_assembly = True
    monkeypatch.setattr(carrier, "_canonical_targets_by_rsid", lambda: {"rs6025": ("1", 169_549_811, "C", "T")})
    rd = _Rd2(_E())
    recs = [{"rsid": "rs6025", "gene": "F5"}]
    carrier._attach_evidence(recs, rd)
    assert rd.asked == [("1", 169_519_049, "T", "C")] and recs[0]["evidence_state"] == state, recs[0]
    assert EvidenceState is not None
