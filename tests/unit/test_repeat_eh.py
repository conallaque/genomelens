# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Repeat-expansion calls from ExpansionHunter's output: what each status may say, X-linked handling and the not-assessed states. 2026-11-07.

The translation tests use hand-written ExpansionHunter JSON (its documented fields) and need no tool. One integration test builds paired reads over the HTT locus and runs the
pinned tool when it is installed and the GRCh38 FASTA is linked; it is skipped otherwise.
"""
from __future__ import annotations

import random
from pathlib import Path

import pytest

from core import repeat_eh as eh
from core.repeat_calls import RepeatCallStatus as S
from core.repeat_calls import RepeatCategory as C

HTT = {"LocusId": "HTT", "LocusStructure": "(CAG)*CAACAG(CCG)*", "ReferenceRegion": ["4:3074876-3074933", "4:3074939-3074966"]}
FMR1 = {"LocusId": "FMR1", "LocusStructure": "(CGG)*", "ReferenceRegion": "X:147912050-147912110", "OfftargetRegions": ["X:1-100"]}
FXN = {"LocusId": "FXN", "LocusStructure": "(A)*(GAA)*", "ReferenceRegion": ["9:69037261-69037286", "9:69037286-69037304"]}


def locus(genotype, ci, span, *, unit="CAG", cov=30.0, read_len=150, vtype="Repeat", extra=None):
    var = {"Genotype": genotype, "GenotypeConfidenceInterval": ci, "CountsOfSpanningReads": span, "RepeatUnit": unit, "VariantType": vtype}
    return {"Coverage": cov, "ReadLength": read_len, "AlleleCount": 2, "Variants": {"v1": var, **(extra or {})}}


def call(entry, result, sex="female"):
    return eh.translate_locus(entry, result, sex=sex, tag="v5.0.0")


def test_two_spanned_normal_alleles_are_a_direct_call_that_may_state_no_expansion():
    c = call(HTT, locus("17/20", "17-17/20-20", "(17, 15), (20, 11)"))
    assert c.status is S.DIRECT_REPEAT_CALL and (c.allele_1_repeat_count, c.allele_2_repeat_count) == (17, 20)
    assert c.pathogenicity_category is C.NORMAL and c.may_state_no_expansion and c.read_support == 11


def test_a_spanned_allele_in_the_reduced_penetrance_band_is_called_with_its_count():
    c = call(HTT, locus("20/38", "20-20/38-38", "(20, 12), (38, 3)"))
    assert c.status is S.DIRECT_REPEAT_CALL and c.pathogenicity_category is C.REDUCED_PENETRANCE and not c.may_state_no_expansion


def test_an_allele_no_read_spans_is_a_lower_bound_and_never_normal():
    c = call(HTT, locus("20/63", "20-20/53-81", "(20, 12)"))
    assert c.status is S.OUTSIDE_CALLER_RANGE and not c.status.supports_negative_claim
    assert c.pathogenicity_category is C.PATHOGENIC and "LOWER BOUND" in c.provenance
    short = call(HTT, locus("20/62", "20-20/11-90", "(20, 12)"))          # the interval's low end (11) is normal: that must not be reported as normal
    assert short.status is S.OUTSIDE_CALLER_RANGE and short.pathogenicity_category is C.INDETERMINATE


def test_thin_support_a_wide_interval_or_low_coverage_is_low_confidence():
    assert call(HTT, locus("20/38", "20-20/38-38", "(20, 12), (38, 2)")).status is S.DIRECT_REPEAT_CALL_LOW_CONFIDENCE
    assert call(HTT, locus("20/38", "20-20/30-45", "(20, 12), (38, 9)")).status is S.DIRECT_REPEAT_CALL_LOW_CONFIDENCE
    assert call(HTT, locus("17/20", "17-17/20-20", "(17, 9), (20, 8)", cov=12.0)).status is S.DIRECT_REPEAT_CALL_LOW_CONFIDENCE


def test_no_genotype_is_unresolved_and_carries_no_count():
    c = call(HTT, {"Coverage": 30, "ReadLength": 150, "Variants": {"v": {"VariantType": "Repeat", "RepeatUnit": "CAG"}}})
    assert c.status is S.UNRESOLVED and c.allele_1_repeat_count is None and c.pathogenicity_category is None
    assert call(HTT, {}).status is S.UNRESOLVED


def test_a_male_x_linked_locus_has_one_allele_and_an_unknown_sex_is_never_a_confident_call():
    male = call(FMR1, locus("30", "30-30", "(30, 14)", unit="CGG", vtype="RareRepeat"), sex="male")
    assert male.status is S.DIRECT_REPEAT_CALL and male.allele_2_repeat_count is None
    unknown = call(FMR1, locus("30", "30-30", "(30, 14)", unit="CGG", vtype="RareRepeat"), sex=None)
    assert unknown.status is S.DIRECT_REPEAT_CALL_LOW_CONFIDENCE and "sex not determined" in unknown.provenance


def test_the_disease_motif_is_picked_where_a_locus_has_two_repeat_variants():
    extra = {"v2": {"Genotype": "7/7", "GenotypeConfidenceInterval": "7-7/7-7", "CountsOfSpanningReads": "(7, 20)", "RepeatUnit": "CCG", "VariantType": "Repeat"}}
    c = call(HTT, locus("17/20", "17-17/20-20", "(17, 15), (20, 11)", extra=extra))
    assert (c.allele_1_repeat_count, c.repeat_motif) == (17, "CAG")                          # not the CCG tract
    fxn = {"Variants": {"a": {"Genotype": "10/10", "GenotypeConfidenceInterval": "10-10/10-10", "CountsOfSpanningReads": "(10, 9)", "RepeatUnit": "A", "VariantType": "Repeat"},
                        "b": {"Genotype": "8/9", "GenotypeConfidenceInterval": "8-8/9-9", "CountsOfSpanningReads": "(8, 9), (9, 9)", "RepeatUnit": "GAA", "VariantType": "Repeat"}},
           "Coverage": 30.0, "ReadLength": 150}
    f = call(FXN, fxn)
    assert (f.allele_1_repeat_count, f.allele_2_repeat_count, f.repeat_motif) == (8, 9, "GAA")


def test_a_whole_catalog_parses_into_one_call_per_locus_and_a_rare_repeat_type_is_accepted():
    doc = {"LocusResults": {"HTT": locus("17/20", "17-17/20-20", "(17, 15), (20, 11)"),
                            "FMR1": locus("30/31", "30-30/31-31", "(30, 14), (31, 12)", unit="CGG", vtype="RareRepeat")}}
    scan = eh.parse_expansionhunter(doc, [HTT, FMR1, FXN], sex="female", tag="v5.0.0")
    assert scan.usable and [c.gene for c in scan.calls] == ["HTT", "FMR1", "FXN"]
    assert scan.by_gene()["FMR1"].status is S.DIRECT_REPEAT_CALL and scan.by_gene()["FXN"].status is S.UNRESOLVED


def test_catalog_regions_widen_loci_and_off_target_windows_and_sex_comes_from_x_depth():
    regs = eh.catalog_regions([FMR1, HTT])
    assert ("X", 147912050 - eh.LOCUS_MARGIN, 147912110 + eh.LOCUS_MARGIN) in regs
    assert ("X", 0, 100 + eh.OFFTARGET_MARGIN) in regs and ("4", 3074876 - eh.LOCUS_MARGIN, 3074933 + eh.LOCUS_MARGIN) in regs
    assert eh.sex_from_ploidy({"X": 0.5, "Y": 0.5}) == "male" and eh.sex_from_ploidy({"X": 1.0}) == "female"
    assert eh.sex_from_ploidy({}) is None and eh.sex_from_ploidy(None) is None


def test_a_tool_that_is_not_installed_is_not_assessed_never_normal(tmp_path):
    scan = eh.call_repeats("/nonexistent.bam", tmp_path / "work", tools_root=tmp_path)
    assert scan.status == "not_assessed" and not scan.usable and scan.calls == ()


# ── integration: real ExpansionHunter on simulated reads, when it is installed ───────────────────────────────────────────────────
def _simulate_htt(out: Path, cag_counts, fasta: Path, cov=30, rl=150, seed=11):
    import pysam
    rnd = random.Random(seed)
    fa = pysam.FastaFile(str(fasta))
    ch, ls = "4", 3074876
    def comp(s):
        return s.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]
    left = fa.fetch(ch, ls - 1 - 700, ls - 1).upper()
    right = fa.fetch(ch, 3074966, 3074966 + 700).upper()
    haps = [left + "CAG" * n + "CAACAG" + "CCG" * 7 + right for n in cag_counts]
    hdr = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": s, "LN": n} for s, n in zip(fa.references, fa.lengths, strict=True)]}
    cid = list(fa.references).index(ch)
    recs = []
    for hi, h in enumerate(haps):
        for i in range(int(cov * len(h) / (2 * rl) / len(haps))):
            f = rnd.randint(300, 420)
            s = rnd.randint(0, len(h) - f)
            tract = 3 * cag_counts[hi] + 6 + 21

            def refpos(k, tract=tract):
                if k < 700:
                    return ls - 1 - 700 + k
                if k >= 700 + tract:
                    return 3074966 + (k - 700 - tract)
                return ls - 1 + min(k - 700, 58)
            p1, p2 = refpos(s), refpos(s + f - rl)
            recs.append((p1, f"p{hi}_{i}", h[s:s + rl], 99, p2, f))
            recs.append((p2, f"p{hi}_{i}", comp(h[s + f - rl:s + f]), 147, p1, -f))
    recs.sort(key=lambda x: x[0])
    with pysam.AlignmentFile(str(out), "wb", header=hdr) as o:
        for pos, name, seq, flag, mpos, tlen in recs:
            a = pysam.AlignedSegment(o.header)
            a.query_name, a.query_sequence, a.flag, a.reference_id = name, seq, flag, cid
            a.reference_start, a.mapping_quality, a.cigar = pos, 60, [(0, rl)]
            a.next_reference_id, a.next_reference_start, a.template_length = cid, mpos, tlen
            a.query_qualities = pysam.qualitystring_to_array("I" * rl)
            o.write(a)
    pysam.index(str(out))


def _tool_and_reference():
    from core.external_callers import ToolRefused, resolve_tool
    try:
        resolve_tool("expansion_hunter")
    except ToolRefused:
        pytest.skip("ExpansionHunter v5.0.0 is not installed (python3 -m tools.builders.install_pinned_tool expansion_hunter --yes)")
    ref = eh.default_reference()
    if not ref.is_file():
        pytest.skip("reference/genome/GRCh38.fa is not linked")
    return ref


@pytest.mark.parametrize("counts,status,category", [((17, 20), S.DIRECT_REPEAT_CALL, C.NORMAL),
                                                    ((20, 38), S.DIRECT_REPEAT_CALL, C.REDUCED_PENETRANCE),
                                                    ((20, 60), S.OUTSIDE_CALLER_RANGE, C.PATHOGENIC)])
def test_the_pinned_tool_sizes_simulated_htt_alleles(tmp_path, counts, status, category):
    ref = _tool_and_reference()
    bam = tmp_path / "htt.bam"
    _simulate_htt(bam, counts, ref)
    scan = eh.call_repeats(str(bam), tmp_path / "work", sex="female")
    assert scan.usable, scan.reason
    htt = scan.by_gene()["HTT"]
    assert htt.status is status and htt.pathogenicity_category is category
    assert htt.allele_1_repeat_count == counts[0]
    if status is S.DIRECT_REPEAT_CALL:
        assert htt.allele_2_repeat_count == counts[1]
    else:
        assert htt.allele_2_repeat_count >= 45          # a lower-bound estimate of the 60-repeat allele, far above the normal range


def test_the_shipped_rules_come_from_a_primary_source_or_graded_strchive_and_agree_with_healthy_genomes():
    import json

    from core.paths import SCRIPT_DIR
    doc = json.loads((SCRIPT_DIR / "data" / "repeat" / "repeat_rules.json").read_text())
    for gene, r in doc["rules"].items():
        assert r["tier"] in ("primary", "strchive"), gene
        if r["tier"] == "strchive":
            assert r["verification"] in ("strchive_definitive", "strchive_moderate") and "CC BY 4.0" in r["source"]
            assert r["population_check"]["n_alleles"] >= 20 and r["population_check"]["agrees"]
        bands = r["bands"]
        assert bands[0][0] == 0 and bands[-1][1] is None                                     # contiguous from 0 to open-ended
        assert all(bands[i][1] + 1 == bands[i + 1][0] for i in range(len(bands) - 1)), gene
    for gene in ("DIP2B", "NIPA1", "RFC1", "AFF2"):
        assert gene in doc["not_applied"] and gene not in doc["rules"]                       # disputed, motif-decided, or a different span: no category
