# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PGS Catalog scores are centered on real allele frequencies, gated both ways and tiered by validation (RC7 D-A-401/402/403/406, R-02).

THE DEFECTS (risk/pgs_catalog.py, report/pages/polygenic.py, risk/prs.py):
  D-A-401  a scoring file with no frequency column gave every variant 0.30, and the null was built on it: ten scores withheld at dose
           ratios 1.5-2.7, the stroke score passed at 0.54 with an impossible z. The reason printed blamed reference blocks.
  D-A-402  "N ... homozygous reference" counted zero copies of the effect allele (an alternate homozygote where effect = REF).
  D-A-403  a bracket built on placeholder frequencies was labeled "Calculated from published data", z printed in the hundreds.
  D-A-406  confidence from coverage alone: "HIGH CONFIDENCE 3 of 3 panel variants typed"; a 15-variant score in the headline.
  R-02     no plausibility gate on z.
SYNTHETIC scores and genotypes only.
"""
from __future__ import annotations

import random

import numpy as np

from risk import pgs_catalog as P
from risk import pgs_quality as Q


def _panel(n=200, af=0.05, effect_is_ref=False, with_af=True, seed=7):
    rng = random.Random(seed)
    vs, codes_a1, codes_a2, ref = [], [], [], []
    for i in range(n):
        pos = 1_000_000 + i * 1000
        # the true genotype: Hardy-Weinberg at the effect allele's frequency
        d = sum(rng.random() < af for _ in range(2))
        e, o = ("A", "G") if not effect_is_ref else ("G", "A")       # REF is G
        vs.append({"rsid": f"rs{i}", "chrom": "1", "pos": pos, "effect_allele": e, "other_allele": o, "weight": 0.1,
                   "af": af if with_af else None})
        alleles = [e] * d + [o] * (2 - d)
        codes_a1.append(P._ALLELE_CODE[alleles[0]])
        codes_a2.append(P._ALLELE_CODE[alleles[1]])
        ref.append(P._ALLELE_CODE["G"])
    keys = np.array([P._pack("1", v["pos"]) for v in vs], dtype=np.int64)
    return vs, keys, np.array(codes_a1, dtype=np.uint8), np.array(codes_a2, dtype=np.uint8), np.array(ref, dtype=np.uint8)


def test_a_score_with_true_frequencies_is_centered_and_computed():
    vs, k, a1, a2, ref = _panel()
    r = P.calculate_pgs_by_coordinate(vs, k, a1, a2, ref_codes=ref)
    assert r["status"] == "computed" and 0.67 <= r["dose_ratio"] <= 1.5


def test_a_score_with_no_frequencies_is_never_centered_on_a_constant():
    vs, k, a1, a2, ref = _panel(with_af=False)
    r = P.calculate_pgs_by_coordinate(vs, k, a1, a2, ref_codes=ref)
    assert r["status"] == "insufficient_data" and r.get("n_without_frequency") == 200
    assert "0.30" not in r["reason"] and "spans" not in r["reason"]


def test_a_carried_dose_far_below_the_prediction_is_computed_and_flagged():
    vs, k, a1, a2, ref = _panel(af=0.05)
    for v in vs:
        v["af"] = 0.30                                     # frequencies far above the truth: carried dose far BELOW the prediction
    r = P.calculate_pgs_by_coordinate(vs, k, a1, a2, ref_codes=ref)
    assert r["status"] == "computed" and r["dose_ratio"] < 0.67          # the author: a calculated score is shown, never withheld
    assert any("below the 0.67" in f and "frequencies:" in f for f in r["range_flags"])


def test_the_withheld_high_dose_reason_states_the_counts_not_reference_blocks():
    vs, k, a1, a2, ref = _panel(af=0.05)
    for v in vs:
        v["af"] = 0.01
    r = P.calculate_pgs_by_coordinate(vs, k, a1, a2, ref_codes=ref)
    assert r["status"] == "insufficient_data" and r["dose_ratio"] > 1.5
    assert "not centered on this genome" in r["reason"] and "reference stretches" not in r["reason"]


def test_homozygous_reference_counts_reference_homozygotes_not_zero_effect_copies():
    vs, k, a1, a2, ref = _panel(af=0.05, effect_is_ref=True)    # effect allele = REF: a hom-ref site carries TWO effect copies
    for v in vs:
        v["af"] = 0.95 * 0.3                                    # mis-center it so the withheld result reports its counts
    r = P.calculate_pgs_by_coordinate(vs, k, a1, a2, ref_codes=ref)
    true_homref = int(((a1 == ref) & (a2 == ref)).sum())
    assert r["n_hom_reference"] == true_homref and r["n_zero_effect_copies"] != true_homref


def test_a_z_outside_the_reference_range_is_printed_with_a_flag_not_withheld():
    vs, k, a1, a2, ref = _panel(n=200, af=0.05)
    for i in range(len(vs)):                                    # 40% homozygous and 60% heterozygous for the effect allele
        a1[i] = P._ALLELE_CODE["A"]
        a2[i] = P._ALLELE_CODE["A"] if i % 5 < 2 else P._ALLELE_CODE["G"]
    for v in vs:
        v["af"] = 0.5        # expected dose 1.0, carried 1.4: inside the 1.5 gate, yet z = (28 - 20) / 1 = +8
    r = P.calculate_pgs_by_coordinate(vs, k, a1, a2, ref_codes=ref)
    assert r["status"] == "computed" and r["z_score"] > 6 and r["percentile"] is not None
    assert any("outside the ±6 range" in f and "frequencies:" in f for f in r["range_flags"])
    from report.pages.polygenic import _range_flags_html
    assert "outside the ±6 range" in _range_flags_html(r)


def test_a_bracket_on_placeholder_frequencies_is_not_labeled_published_and_hides_a_huge_z():
    from report.pages.polygenic import _bracket_label, _z_text
    assert "placeholder" in _bracket_label({"frequency_sources": {"a default of 0.3": 10}})
    assert _bracket_label({"frequency_sources": {"1000 Genomes phase 3 EUR (x)": 10}}) == "Calculated from published data"
    assert _z_text(312.4) == "z +312.40, outside the ±6 reference range" and _z_text(1.25) == "z +1.25"


def test_confidence_needs_validation_and_size_not_coverage_alone():
    from risk.prs import _prs_confidence
    assert _prs_confidence(3, 3)[0] != "high"
    v = Q.validation_level("PGS000037", 15)
    assert v["level"] != "high" and not v["headline_eligible"]
    assert Q.validation_level("PGS000018", 1_745_179)["level"] == "high"
    r = {"status": "computed", "confidence": "high", "coverage": {"total": 15}}
    Q.cap_by_validation(r, "PGS000037")
    assert r["confidence"] == "moderate" and "Capped" in r["confidence_note"]


def test_reference_frequencies_fill_the_rows_with_none(tmp_path, monkeypatch):
    import gzip
    monkeypatch.setattr(P, "PGS_AF_REFERENCE_DIR", tmp_path)
    with gzip.open(tmp_path / "PGS999999_af_1kg_EUR.tsv.gz", "wt") as f:
        f.write("# test\n0.12\n\n0.4\n")
    vs = [{"af": None}, {"af": None}, {"af": 0.2}]
    out = P._fill_af_from_reference(vs, "PGS999999")
    assert [v["af"] for v in out] == [0.12, None, 0.2] and out[0]["af_source"].startswith("1000 Genomes phase 3 EUR")


def test_a_dense_score_is_flagged_for_linkage_disequilibrium_and_capped_low():
    """NA12878, 2026-12-02: the 1.7-6.9 million-variant scores, every one centered (dose 0.99-1.04), gave z -2.0 to -10.6."""
    flags = Q.range_flags(-8.4, 0.995, "x", n_used=6_916_659)
    assert any("linkage disequilibrium" in f for f in flags)
    r = {"status": "computed", "confidence": "high", "coverage": {"total": 6_917_436}, "range_flags": flags}
    Q.cap_by_validation(r, "PGS000014")
    assert r["confidence"] == "low" and not r["validation"]["headline_eligible"]


def test_an_empirical_null_replaces_the_independence_z_for_a_genome_wide_score(tmp_path, monkeypatch):
    """The five genome-wide scores' spread across the 503 1000 Genomes EUR genomes calibrates them (RC7, the coordinator's GO)."""
    import json
    doc = {"label": "Calculated from published data (1000G EUR empirical distribution)", "ancestry_scope": "European",
           "scores": {"PGS000014": {"mean": 10.0, "sd": 2.0, "n_genomes": 503, "variants_matched": 6_900_000}}}
    f = tmp_path / "null.json"
    f.write_text(json.dumps(doc))
    monkeypatch.setattr(Q, "EMPIRICAL_NULL", f)
    r = {"status": "computed", "raw_score_exact": 9.0, "expected_mean": 9.5, "z_score": -8.4,
         "range_flags": ["this score's 6,916,659 variants lie largely in linkage disequilibrium ..."], "coverage": {"total": 6_917_436}}
    Q.apply_empirical_null(r, "PGS000014")
    # z = (raw - the scorer's own expected mean) / null SD = (9.0 - 9.5) / 2.0 = -0.25 (E-540)
    assert r["z_score"] == -0.25 and r["z_independence"] == -8.4 and r["tier"] == "Average"
    assert r["null_basis"]["label"].endswith("(1000G EUR empirical distribution)") and "range_flags" not in r


def test_the_calibrated_z_puts_three_1000g_members_where_the_null_does():
    """E-540: NA12878, HG00096 and NA20502 are among the 503 null genomes, so each one's own null score is the exact target. The scorer's
    own expected mean carries the same variant set as its raw score, so z = (raw - expected mean) / null SD lands within 0.1 of the truth on
    all fifteen; centering on the null's mean (the earlier formula) missed by up to 3.4 SD, because the two sets differ by a constant."""
    import json
    from pathlib import Path
    fx = json.loads((Path(__file__).resolve().parents[1] / "fixtures" / "pgs_empirical_null_members.json").read_text())
    for s, panels in fx["members"].items():
        for pid, m in panels.items():
            null = fx["null"][pid]
            r = {"status": "computed", "raw_score_exact": m["raw"], "expected_mean": m["expected_mean"], "z_score": 0.0}
            Q.apply_empirical_null(r, pid, doc={"scores": {pid: {**null, "n_genomes": 503}}})
            assert abs(r["z_score"] - m["truth_z"]) < 0.1, (s, pid, r["z_score"], m["truth_z"])


def test_a_calibrated_genome_wide_score_keeps_its_validation_level_once_e541_is_validated():
    """Coordinator, 2026-12-03: held low until a sequencing callset read the scores right (E-541); NA12878's DRAGEN gVCF now does, so the
    calibrated score keeps its validation level and may reach the headline, with the basis saying what it was checked against."""
    r = {"status": "computed", "confidence": "high", "coverage": {"total": 6_917_436}, "raw_score_exact": 55.3, "expected_mean": 55.2,
         "z_score": -8.0, "range_flags": ["this score's 6,916,659 variants lie largely in linkage disequilibrium ..."]}
    Q.apply_empirical_null(r, "PGS000014", doc={"scores": {"PGS000014": {"mean": 55.26, "sd": 0.12, "n_genomes": 503}}})
    Q.cap_by_validation(r, "PGS000014")
    assert r["null_basis"] and r["z_score"] != -8.0 and r["confidence"] == "high"
    assert r["validation"]["headline_eligible"] and "30x sequencing callset" in r["validation"]["basis"]


def test_a_sequencing_callset_of_a_null_member_lands_near_its_truth():
    """E-541: NA12878's DRAGEN 30x gVCF (GRCh38), scored as GRCh38, lands within 0.35 SD of its own place among the other 502 genomes on
    all five scores (the largest gap, 0.32 on PGS000014, is the 1000G calls' own discordance with 30x sequencing). The earlier 3 SD miss
    was the file scored as GRCh37."""
    import json
    from pathlib import Path
    fx = json.loads((Path(__file__).resolve().parents[1] / "fixtures" / "pgs_empirical_null_dragen_na12878.json").read_text())
    for pid, m in fx["panels"].items():
        r = {"status": "computed", "raw_score_exact": m["raw"], "expected_mean": m["expected_mean"], "z_score": 0.0}
        Q.apply_empirical_null(r, pid, doc={"scores": {pid: {"mean": 0.0, "sd": m["sd_loo"], "n_genomes": 502}}})
        assert abs(r["z_score"] - m["truth_z"]) < 0.35, (pid, r["z_score"], m["truth_z"])


def test_a_callset_whose_header_names_the_other_build_is_not_scored(tmp_path):
    """E-541: a GRCh38 gVCF scored at GRCh37 positions read whatever reference block sat there: a third of the sites changed dose and two
    scores moved by 3 SD, with every dose ratio near 1. The header's contig lengths name the build; a mismatch is refused, said why."""
    import gzip

    import pandas as pd

    from risk import pgs_catalog as P
    vcf = tmp_path / "g38.vcf.gz"
    with gzip.open(vcf, "wt") as fh:
        fh.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n##contig=<ID=chr2,length=242193529>\n"
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr1\t1000\t.\tA\tG\t.\tPASS\t.\tGT\t0/1\n")
    res = P.analyze_expanded_pgs(pd.DataFrame(columns=["genotype"]), vcf_path=str(vcf), build="grch37")
    assert res["panels"] and all(p["result"]["status"] == "insufficient_data" and "GRCh38" in p["result"]["reason"]
                                 for p in res["panels"].values())
    assert not res["headline_findings"]
