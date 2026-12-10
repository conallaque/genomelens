# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A genotyping array's insertion and deletion calls ("I" and "D") are read for the panel's indels, labeled, with the chip reliability research note (lane B, phase 3; the project's ruling).

A chip writes an indel as "I" (the longer allele) and "D" (the shorter): that two-letter code IS the allele string there. The carrier screen refused every indel on a chip ("indel_not_assessable"), so a chip file's
F508del, BRCA2 6174delT or 185delAG was never screened. Now the seven panel indels that declare their chip code are read from it, only on a chip input, labeled an array indel call, with the research note on a positive and
on a negative (a chip detected a third of the pathogenic BRCA variants it assayed, so no copy read is not a clean negative). A sequence callset never writes I or D, so nothing is read that way there.
SYNTHETIC frames only: no genome is read.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from core import assay
from core import carrier_variants as cv
from risk import array_ppv as A
from risk.carrier import ARRAY_INDEL_NOTE, _dose_and_reason, analyze_carriers

ROOT = Path(__file__).resolve().parents[2]
SRC = json.loads((ROOT / "data" / "array_ppv" / "weedon_2021_bmj.json").read_text(encoding="utf-8"))["classes"]
F508 = ("rs113993960", "D")            # CFTR F508del: a deletion, so the pathogenic allele is the shorter one
INS = ("rs80357906", "I")             # BRCA1 5382insC: an insertion, so the pathogenic allele is the longer one
BRCA2 = "rs80359550"                  # BRCA2 6174delT


def chip(genotypes, kind="array"):
    df = pd.DataFrame({"chrom": ["1"] * len(genotypes), "pos": range(1, len(genotypes) + 1), "genotype": list(genotypes.values())}, index=list(genotypes))
    df.index.name = "rsid"
    assay.stamp(df, kind)
    return df


def by_rsid(result, bucket):
    return {r["rsid"]: r for r in result[bucket]}


# ── the panel says which chip code each indel uses ──────────────────────────────────────────────

def test_every_screened_indel_entry_declares_its_chip_code_consistent_with_its_kind():
    indels = [e for e in cv.CARRIER_VARIANTS if e.get("panel_status") not in cv._NOT_SCREENED_STATUSES and str(e["pathogenic_allele"]) in ("INS", "DEL", "INDEL")]
    assert len(indels) == 7, "the panel's seven screened indels"
    for e in indels:
        code = e.get("array_indel_code")
        assert code in ("I", "D"), f"{e['rsid']} {e['variant']} declares no chip code"
        name = e["variant"].lower()
        assert code == ("D" if "del" in name else "I"), f"{e['rsid']} {e['variant']}: a deletion's pathogenic allele is the shorter (D), an insertion's the longer (I)"
        assert code == {"DEL": "D", "INS": "I"}.get(e["pathogenic_allele"], code)


def test_no_single_base_entry_declares_a_chip_indel_code():
    assert not [e["rsid"] for e in cv.CARRIER_VARIANTS if len(str(e["pathogenic_allele"])) == 1 and "array_indel_code" in e]


# ── reading the call ────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("gt, want", [("DI", 1), ("ID", 1), ("DD", 2), ("II", 0), ("di", 1), ("D/I", 1)])
def test_a_deletion_is_counted_by_its_d_calls(gt, want):
    assert _dose_and_reason(chip({F508[0]: gt}), F508[0], "INDEL", "D") == (want, "array_indel_call")


@pytest.mark.parametrize("gt, want", [("II", 2), ("DI", 1), ("DD", 0)])
def test_an_insertion_is_counted_by_its_i_calls(gt, want):
    assert _dose_and_reason(chip({INS[0]: gt}), INS[0], "INS", "I") == (want, "array_indel_call")


@pytest.mark.parametrize("gt", ["--", "00", "NN", "D", "I", "DX", "AG", "", "DDD"])
def test_a_no_call_a_half_call_or_a_non_indel_code_is_not_a_dose(gt):
    assert _dose_and_reason(chip({F508[0]: gt}), F508[0], "INDEL", "D") == (None, "indel_not_assessable")


def test_a_sequence_callset_is_never_read_that_way_and_nor_is_an_entry_without_a_declared_code():
    assert _dose_and_reason(chip({F508[0]: "DI"}, kind="wgs"), F508[0], "INDEL", "D") == (None, "indel_not_assessable")
    assert _dose_and_reason(chip({F508[0]: "DI"}, kind="unknown"), F508[0], "INDEL", "D") == (None, "indel_not_assessable")
    assert _dose_and_reason(chip({F508[0]: "DI"}), F508[0], "INDEL", None) == (None, "indel_not_assessable")


def test_a_single_base_entry_never_reads_an_indel_code():
    """rs113993959 (CFTR G542X) is one letter: an I/D string there is not a genotype and counts for nothing."""
    dose, reason = _dose_and_reason(chip({"rs113993959": "DI"}), "rs113993959", "T", None)
    assert reason != "array_indel_call"


# ── on the carrier screen ───────────────────────────────────────────────────────────────────────

G = {
    "rs113993960": "DI",     # CFTR F508del: one deletion copy, a carrier
    "rs80357906": "II",      # BRCA1 5382insC: two insertion copies, affected-consistent
    "rs80359550": "II",      # BRCA2 6174delT: no deletion read, a negative
    "rs80357914": "ID",      # BRCA1 185delAG: one deletion copy, a carrier
    "rs120074118": "DD",     # SMPD1 R608del: two deletion copies
    "rs387906309": "DD",     # HEXA 1278insTATC: no insertion read, a negative
    "rs121908769": "DI",     # CFTR 394delTT: one deletion copy, a carrier
}


def test_the_screen_buckets_a_chips_indel_calls_and_labels_every_one():
    res = analyze_carriers(chip(G))
    carriers, affected, negatives = by_rsid(res, "carriers"), by_rsid(res, "affected"), by_rsid(res, "not_carriers")
    assert {r for r in carriers if r in G} == {"rs113993960", "rs80357914", "rs121908769"}
    assert {r for r in affected if r in G} == {"rs80357906", "rs120074118"}
    assert {r for r in negatives if r in G} == {"rs80359550", "rs387906309"}
    assert carriers["rs113993960"]["dosage"] == 1 and carriers["rs113993960"]["genotype"] == "DI"
    assert affected["rs80357906"]["dosage"] == 2 and negatives["rs80359550"]["dosage"] == 0
    for bucket in (carriers, affected, negatives):
        for rsid, r in bucket.items():
            if rsid in G:
                assert r["call_basis"] == "array_indel_call" and r["call_basis_note"] == ARRAY_INDEL_NOTE and r["reason"] == "array_indel_call"


def test_the_deletion_homozygote_is_affected_and_the_wild_type_deletion_row_is_a_negative():
    res = analyze_carriers(chip({"rs113993960": "DD", "rs80359550": "II"}))
    assert by_rsid(res, "affected")["rs113993960"]["dosage"] == 2
    assert by_rsid(res, "not_carriers")["rs80359550"]["dosage"] == 0


def test_a_chip_positive_carries_the_chip_reliability_note_and_the_array_label():
    res = analyze_carriers(chip({"rs80359550": "DI", "rs113993960": "DI"}))
    brca2 = by_rsid(res, "carriers")["rs80359550"]
    assert brca2["array_ppv"]["class"] == A.BRCA and brca2["array_ppv"]["tier"] == "research" and brca2["array_ppv"]["headline"] is False
    assert "4.2%" in brca2["array_ppv"]["text"] and brca2["call_basis"] == "array_indel_call"
    assert by_rsid(res, "carriers")["rs113993960"]["array_ppv"]["class"] == A.BETWEEN


def test_a_chips_negative_on_a_rare_indel_says_a_chip_misses_most_of_them_in_the_studys_own_numbers():
    res = analyze_carriers(chip({"rs80359550": "II"}))
    neg = by_rsid(res, "not_carriers")["rs80359550"]["array_negative"]
    s = SRC["very_rare"], SRC["brca_pathogenic"]["both_chips"]
    assert neg["tier"] == "research" and neg["headline"] is False and neg["class"] == "negative_of_a_rare_variant"
    assert neg["sensitivity_percent"] == {"very_rare_axiom": s[0]["axiom"]["sensitivity_percent"], "very_rare_bileve": s[0]["bileve"]["sensitivity_percent"],
                                          "brca_pathogenic_both_chips": s[1]["sensitivity_percent"]}
    for n in ("29.5%", "4.4%", "34.6%"):
        assert n in neg["text"]
    assert "not a clean negative" in neg["text"] and res["array_ppv_summary"]["negatives_annotated"] == 1


def test_no_negative_note_off_a_chip_or_for_a_negative_that_is_not_an_indel_call():
    assert "array_negative" not in by_rsid(analyze_carriers(chip({"rs80359550": "II"}, kind="wgs")), "not_carriers").get("rs80359550", {})
    res = analyze_carriers(chip({"rs1800562": "GG"}))                               # HFE C282Y, hom-reference on a chip: an ordinary single-base negative
    assert all("array_negative" not in r for r in res["not_carriers"])


def test_the_screens_other_buckets_and_counts_are_unchanged_by_the_indel_reading():
    base = {"rs75961395": "AG", "rs1800562": "GG", "rs11549407": "AG"}
    plain = analyze_carriers(chip(base))
    both = analyze_carriers(chip({**base, "rs113993960": "DI"}))
    for k in ("carriers", "affected", "not_carriers"):
        assert {r["rsid"] for r in plain[k]} <= {r["rsid"] for r in both[k]}
    assert both["n_carriers"] == plain["n_carriers"] + 1 and both["n_affected"] == plain["n_affected"]


def test_the_page_says_array_indel_call_on_the_row_and_gives_a_chip_negative_its_own_line():
    from report.pages.carrier import build_carrier_html
    html = build_carrier_html(analyze_carriers(chip({"rs80359550": "DI", "rs113993960": "II"})))
    assert "Array indel call:" in html and "Chip reliability (research):" in html
    assert "No copy read from the chip&#x27;s I/D code" in html or "No copy read from the chip's I/D code" in html
    assert "not a clean negative" in html
    plain = build_carrier_html(analyze_carriers(chip({"rs75961395": "AG"})))
    assert "Array indel call" not in plain and "No copy read from the chip" not in plain
