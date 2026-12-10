# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Sex read from a VCF's own non-PAR chrX calls when the parsed frame is
empty (whole-genome VCF without rsIDs, 2026-09-26). Synthetic files only."""
import gzip

import pandas as pd

from core import qc


def _vcf(tmp_path, x_gts, filt="PASS", y_gts=(), name="s.vcf.gz", par_hets=0):
    p = tmp_path / name
    with gzip.open(p, "wt") as f:
        f.write("##fileformat=VCFv4.2\n##reference=hg19.fa\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
        pos = 3_000_000
        for g in x_gts:
            pos += 50
            f.write(f"chrX\t{pos}\t.\tA\tG\t50\t{filt}\t.\tGT\t{g}\n")
        for k in range(par_hets):            # PAR1 hets must not count
            f.write(f"chrX\t{100_000 + k}\t.\tA\tG\t50\tPASS\t.\tGT\t0/1\n")
        for g in y_gts:
            pos += 50
            f.write(f"chrY\t{pos}\t.\tA\tG\t50\tPASS\t.\tGT\t{g}\n")
    return str(p)


def test_male_pattern_reads_male(tmp_path):
    gts = ["1/1"] * 1800 + ["0/1"] * 200            # 10% het
    s, ev = qc.sex_from_vcf(_vcf(tmp_path, gts))
    assert s == "male" and ev["fraction"] == 0.1 and ev["pass_filtered"]


def test_female_pattern_reads_female_despite_many_chrY_calls(tmp_path):
    gts = ["0/1"] * 1300 + ["1/1"] * 700            # 65% het
    s, _ = qc.sex_from_vcf(_vcf(tmp_path, gts, y_gts=["1/1"] * 5000))
    assert s == "female"


def test_the_gap_is_inconclusive_and_too_few_calls_not_determinable(tmp_path):
    s, _ = qc.sex_from_vcf(_vcf(tmp_path, ["0/1"] * 800 + ["1/1"] * 1200))   # 40%
    assert s == qc.SEX_INCONCLUSIVE
    s, _ = qc.sex_from_vcf(_vcf(tmp_path, ["1/1"] * 500, name="few.vcf.gz"))
    assert s == qc.SEX_NOT_DETERMINABLE


def test_haploid_male_calls_and_hom_ref_rows(tmp_path):
    gts = ["1"] * 1500 + ["0/0"] * 3000 + ["./."] * 100
    s, ev = qc.sex_from_vcf(_vcf(tmp_path, gts))
    assert s == "male" and ev["calls"] == 1500


def test_pass_calls_are_preferred_when_there_are_enough(tmp_path):
    p = tmp_path / "mix.vcf.gz"
    with gzip.open(p, "wt") as f:
        f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
        pos = 3_000_000
        for g, flt in [("1/1", "PASS")] * 1500 + [("0/1", "LowQual")] * 1500:
            pos += 10
            f.write(f"chrX\t{pos}\t.\tA\tG\t5\t{flt}\t.\tGT\t{g}\n")
    s, ev = qc.sex_from_vcf(str(p))
    assert s == "male" and ev["pass_filtered"] and ev["fraction"] == 0.0


def test_par_calls_do_not_make_a_man_female(tmp_path):
    s, ev = qc.sex_from_vcf(_vcf(tmp_path, ["1/1"] * 1500, par_hets=5000))
    assert s == "male" and ev["calls"] == 1500


def test_run_qc_uses_the_vcf_only_when_the_parsed_frame_cannot_decide(tmp_path):
    v = _vcf(tmp_path, ["0/1"] * 1300 + ["1/1"] * 700)
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    r = qc.run_qc(empty, filepath=v, vcf_path=v, build="grch37")
    assert r["inferred_sex"] == "female"
    assert r["sex_evidence"]["source"] == "vcf_chrX_heterozygosity"
    # a frame that already decides is not overruled
    decided = pd.DataFrame({"chrom": ["Y"] * 150, "pos": range(3_000_000, 3_000_150),
                            "genotype": ["AA"] * 150})
    r2 = qc.run_qc(decided, filepath=v, vcf_path=v, build="grch37")
    assert r2["inferred_sex"] == "male" and r2["sex_evidence"]["source"] == "parsed_calls"


def test_a_measured_vcf_sex_wins_over_a_conflicting_stated_sex(tmp_path):
    from pipeline import resolve_stated_sex
    v = _vcf(tmp_path, ["1/1"] * 1800 + ["0/1"] * 200)
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    r = qc.run_qc(empty, filepath=v, vcf_path=v, build="grch37")
    logs = []
    r = resolve_stated_sex(r, "female", log=logs.append)
    assert r["inferred_sex"] == "male" and r["sex_source"] == "measured"
    assert any("SEX CONFLICT" in m for m in logs)
