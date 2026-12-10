# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9: the sex-chromosome copy number is read from the X and Y depth, and every consumer of sex reads that one call (2026-12-04).

`ReadSource._infer_sex_ploidy` measured the X and Y depth against the autosomal median and rounded it to 0.5 or 1.0 or dropped it, so a 47,XXY genome (X about 1.0, Y about 0.5) read as "female" and the Y
signal was thrown away. These tests fail on that rounding and pass on the call `core.sex_karyotype` makes. Synthetic depth only: the X and Y depth of an XXY or X0 genome is the autosomal depth scaled by the
copy number, so the fixtures scale depth; no person's data is involved.
"""
from __future__ import annotations

import types

import pytest

from core import sex_karyotype as sk
from core.reads import ReadSource
from core.repeat_eh import sex_from_ploidy


def _source(x_ratio: float | None, y_ratio: float | None, baseline: float = 30.0, n_windows: int = 20) -> ReadSource:
    """A calibrated alignment stand-in whose X and Y windows have the given depth ratio against the autosomal baseline (None: no confidently mapped read in any window of that chromosome)."""
    rs = object.__new__(ReadSource)
    rs._baseline = baseline
    rs._alias = {"X": "X", "Y": "Y"}
    rs.contig_len = {"X": 156_000_000, "Y": 57_000_000}
    rs._sex_ploidy, rs._sex_ratio = {}, {}
    ratios = {"X": x_ratio, "Y": y_ratio}

    def mappability(hdr, s0, s1):
        r = ratios[hdr]
        return types.SimpleNamespace(n_reads=0 if r is None else 500, mq50_frac=0.0 if r is None else 0.99, effective_depth=0.0 if r is None else r * baseline)
    rs.mappability = mappability
    rs._infer_sex_ploidy(10_000, n_windows)
    return rs


# ── the old rounding is what these tests fail on ─────────────────────────────────────────────

def test_an_xxy_depth_was_called_female_by_the_rounding_and_is_xxy_male_with_two_x_copies_now():
    rs = _source(1.0, 0.5)
    assert sex_from_ploidy(rs.sex_ploidy) == "female", "the old read: X rounds to two copies, the Y ratio is not consulted"
    k = rs.karyotype()
    assert k["karyotype"] == "XXY" and k["sex"] == "male" and k["x_copies"] == 2 and k["y_copies"] == 1
    assert k["aneuploid"] and k["confidence"] == "high" and k["x_ratio"] == pytest.approx(1.0) and k["y_ratio"] == pytest.approx(0.5)


@pytest.mark.parametrize("x, y, karyotype, sex", [
    (0.5, 0.5, "XY", "male"), (1.0, None, "XX", "female"), (1.0, 0.5, "XXY", "male"), (0.5, None, "X0", "female"), (0.5, 1.0, "XYY", "male"), (1.5, None, "XXX", "female"),
])
def test_each_constitution_is_called_from_its_ratios(x, y, karyotype, sex):
    k = _source(x, y).karyotype()
    assert (k["karyotype"], k["sex"]) == (karyotype, sex) and k["confidence"] == "high"
    assert k["label"] == "Estimated" and k["basis"] and "autosomal median" in k["basis"]


def test_a_chromosome_with_no_confidently_mapped_read_is_a_measured_zero_not_a_dropped_value():
    k = _source(1.0, None).karyotype()
    assert k["y_ratio"] == 0.0 and k["y_copies"] == 0 and "Y reads absent" in k["basis"]
    assert _source(1.0, None).sex_ratios["Y"]["no_reads"] is True


def test_the_ratio_the_rounding_dropped_is_kept_and_estimated_with_its_basis():
    k = _source(0.75, None).karyotype()                      # between one and two X copies: the old code stored nothing
    assert _source(0.75, None).sex_ploidy == {} or "X" not in _source(0.75, None).sex_ploidy
    assert k["karyotype"] in ("XX", "X0") and k["confidence"] == "low" and k["mosaic_possible"] and "estimate" in k["basis"] and "mosaic" in k["basis"]
    assert k["label"] == "Estimated"


def test_no_calibrated_alignment_gives_no_depth_call_and_says_why():
    rs = object.__new__(ReadSource)
    rs._sex_ratio = {}
    k = rs.karyotype()
    assert k["karyotype"] is None and "not measured" in k["reason"]


def test_the_rounded_ploidy_the_other_consumers_read_is_unchanged():
    assert _source(0.5, 0.5).sex_ploidy == {"X": 0.5, "Y": 0.5}
    assert _source(1.0, None).sex_ploidy == {"X": 1.0}


# ── the calls alone ──────────────────────────────────────────────────────────────────────────

def test_called_y_genotypes_with_a_diploid_x_read_as_a_low_confidence_xxy_estimate():
    k = sk.from_calls(y_called=500, y_hom=480, x_called=300, x_het=90)
    assert k["karyotype"] == "XXY" and k["confidence"] == "low" and k["sex"] == "male" and k["label"] == "Estimated" and "mis-mapped" in k["basis"]
    assert sk.from_calls(5, 0, 300, 90) is None and sk.from_calls(500, 480, 300, 3) is None


# ── what the repeat caller and the X-linked reading take from the call ──────────────────────

def test_the_repeat_caller_gets_x_ploidy_from_the_copy_number():
    assert [sk.sex_for_repeats(_source(x, y).karyotype()) for x, y in ((0.5, 0.5), (1.0, 0.5), (1.0, None), (1.5, None), (0.5, None))] == ["male", "female", "female", "female", "male"]
    assert sk.sex_for_repeats(None) is None


def test_a_heterozygous_x_call_in_a_man_with_two_x_copies_is_valid_not_discordant():
    from risk.clinical_variants import _xlinked_reading
    f = {"zygosity": "heterozygous"}
    assert _xlinked_reading(f, "male", {"condition": "G"})[0] == "male_heterozygous_discordant"
    state, sentence = _xlinked_reading(f, "male", {"condition": "G"}, 2)
    assert state == "male_two_x_heterozygous" and "47,XXY" in sentence and "valid genotype" in sentence
    assert _xlinked_reading({"zygosity": "homozygous"}, "male", {}, 2)[0] == "male_two_x_homozygous"
    assert _xlinked_reading(f, "male", {}, 1)[0] == "male_heterozygous_discordant"      # one X copy: unchanged


# ── sex is resolved once, from this call ─────────────────────────────────────────────────────

def _qc(sex):
    return {"inferred_sex": sex, "sex_evidence": {"source": "parsed_calls"}}


def test_the_resolved_sex_of_an_xxy_genome_is_male_even_when_the_calls_read_female_or_inconclusive():
    from pipeline.common import resolve_stated_sex
    k = _source(1.0, 0.5).karyotype()
    for measured in ("female", "inconclusive", "not determinable"):
        qc = resolve_stated_sex(_qc(measured), None, log=lambda *_: None, karyotype=k)
        assert qc["inferred_sex"] == "male" and qc["x_copies"] == 2 and qc["sex_karyotype"]["karyotype"] == "XXY"
        assert qc["sex_context"]["source"] == "read_depth_karyotype" and qc["sex_context"]["state"].endswith("MALE") and qc["sex_source"] == "measured"


def test_an_ordinary_genome_resolves_exactly_as_before_and_carries_its_call():
    from pipeline.common import resolve_stated_sex
    for measured, (x, y) in (("female", (1.0, None)), ("male", (0.5, 0.5))):
        qc = resolve_stated_sex(_qc(measured), None, log=lambda *_: None, karyotype=_source(x, y).karyotype())
        assert qc["inferred_sex"] == measured and qc["sex_context"]["source"] == "genomic_inference" and qc["sex_karyotype"]["aneuploid"] is False
    qc = resolve_stated_sex(_qc("female"), None, log=lambda *_: None)
    assert qc["inferred_sex"] == "female" and "sex_karyotype" not in qc


def test_a_confident_depth_call_fills_a_sex_the_calls_could_not_settle():
    from pipeline.common import resolve_stated_sex
    qc = resolve_stated_sex(_qc("inconclusive"), None, log=lambda *_: None, karyotype=_source(0.5, 0.5).karyotype())
    assert qc["inferred_sex"] == "male" and qc["sex_context"]["source"] == "read_depth_karyotype"
    low = _source(0.75, None).karyotype()
    assert resolve_stated_sex(_qc("inconclusive"), None, log=lambda *_: None, karyotype=low)["inferred_sex"] == "inconclusive"


def test_call_counts_alone_resolve_an_xxy_estimate_when_no_alignment_is_attached():
    from pipeline.common import resolve_stated_sex
    qc = _qc("inconclusive")
    qc["sex_calls_counts"] = {"y_hom": 480, "y_called": 500, "x_called": 300, "x_het": 90}
    out = resolve_stated_sex(qc, None, log=lambda *_: None)
    assert out["inferred_sex"] == "male" and out["sex_karyotype"]["karyotype"] == "XXY" and out["sex_karyotype"]["confidence"] == "low"


# ── the finding and its priced confirmation ──────────────────────────────────────────────────

def test_the_confirmatory_karyotype_is_priced_from_the_clfs_with_both_cpt_codes():
    from econ.pathways.testing.test_substitution import confirmation_cost_for, read_assay_rates
    codes = read_assay_rates()["codes"]
    assert float(codes["88230"]["rate_usd"]) == 116.49 and float(codes["88262"]["rate_usd"]) == 125.49
    c = confirmation_cost_for("karyotype")
    assert c["cpt"] == "88230 + 88262" and c["rate_usd"] == 241.98 and "CY2026" in c["source"]


def test_an_aneuploid_call_becomes_a_labeled_finding_citing_the_two_papers_with_the_price():
    from econ.pathways.testing.test_substitution import confirmation_cost_for
    from risk import karyotype_finding as kf
    f = kf.build(_source(1.0, 0.5).karyotype(), confirmation_cost_for("karyotype"))
    assert f["label"] == "Estimated" and "PMID 35687092" in f["text"] and "PMID 15292313" in f["text"] and "$241.98" in f["text"] and "no total" in f["text"] and "88230 + 88262" in f["text"]
    assert kf.build(_source(0.5, 0.5).karyotype()) is None and kf.build(_source(1.0, None).karyotype()) is None and kf.build(None) is None
    xxx = kf.build(_source(1.5, None).karyotype())
    assert "PMID 35687092" not in xxx["text"] and "No published risk figure" in xxx["text"]


def test_the_finding_reaches_the_read_findings_and_the_projected_value_entries_and_prints_in_the_report():
    from econ.pathways.read_scan_value import value_read_findings
    from pipeline.read_scans import price_read_findings
    from report.pages.read_scans import render_read_scans_section
    from risk import read_findings
    scan = types.SimpleNamespace(usable=False, reason="stub", calls=(), rows=(), findings=())
    res = read_findings.build(None, None, None, None, None, None, karyotype=_source(1.0, 0.5).karyotype())
    assert res["available"] is False, "the finding rides on a run whose scans ran"
    res = {"available": True, "repeats": {"available": False, "reason": "stub", "rows": []}, "mito": {"available": False, "reason": "stub"}, "chip": {"available": False, "reason": "stub"},
           "hard_genes": {"available": False, "genes": []}, "karyotype": __import__("risk.karyotype_finding", fromlist=["x"]).build(_source(1.0, 0.5).karyotype())}
    res = price_read_findings(res)
    assert res["karyotype"]["confirmation"]["rate_usd"] == 241.98
    entries = value_read_findings(res, {"wtp": 118891.36}, {"sex": "male"})["entries"]
    (e,) = [x for x in entries if x["scan"] == "karyotype"]
    assert e["state"] == "no_model_yet" and e["projected_value"] is None and e["shown_values"][0]["label"] == "Estimated" and e["shown_values"][0]["cost_usd"] == 241.98
    html = render_read_scans_section(res, {"entries": entries})
    assert "Sex chromosomes" in html and "88230 + 88262" in html and "$241.98" in html and "no total" in html
    assert scan is not None


def test_the_public_genome_record_reads_a_normal_xy_and_a_normal_xx_from_real_gvcf_depth():
    """validation/sex_karyotype_public_*.json: HG00096 and NA12878 (public 1000 Genomes DRAGEN gVCFs), the same ratios the alignment reader measures. No aneuploid public genome exists in the set, so the XXY, XYY, XXX and X0 calls are shown on
    scaled depth above; the two real genomes show the classifier does not call a normal genome aneuploid and that the sex it implies is the one the calls already gave."""
    import json
    from pathlib import Path
    files = sorted((Path(__file__).resolve().parents[2] / "validation").glob("sex_karyotype_public_*.json"))
    assert files
    doc = json.loads(files[-1].read_text())["samples"]
    assert (doc["HG00096"]["call"]["karyotype"], doc["HG00096"]["call"]["sex"]) == ("XY", "male") and doc["HG00096"]["x_ratio"] == pytest.approx(0.5, abs=0.1)
    assert (doc["NA12878"]["call"]["karyotype"], doc["NA12878"]["call"]["sex"]) == ("XX", "female") and doc["NA12878"]["y_positions"] == 0
    assert not any(v["call"]["aneuploid"] or v["call"]["mosaic_possible"] for v in doc.values())
