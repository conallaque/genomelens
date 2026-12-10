# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a genotyping array's positive result is worth for a rare variant (route 05, lane B, B18, 2026-11-24).

`risk/array_ppv.py` attaches the Weedon 2021 study's figures to the carrier panel's positives on an ARRAY input: a research value, by the study's frequency class, never a headline figure. SYNTHETIC genotype frames only:
no genome is read. The study's numbers are read from `data/array_ppv/weedon_2021_bmj.json`, so a test that quotes one quotes the data file, not a literal.
"""
from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

import pandas as pd
import pytest

from core import assay
from core.carrier_variants import CARRIER_VARIANTS
from risk import array_ppv as A
from risk.carrier import analyze_carriers

ROOT = Path(__file__).resolve().parents[2]
SRC = json.loads((ROOT / "data" / "array_ppv" / "weedon_2021_bmj.json").read_text(encoding="utf-8"))
CL = SRC["classes"]
HET, HOM = "positive_heterozygous", "positive_homozygous"


def rec(rsid, gene, state=HET):
    return {"rsid": rsid, "gene": gene, "carrier_state": state}


# ── the study's numbers are internally consistent (a typo in the data file would be a wrong figure on a report) ──

def test_the_brca_counts_add_up_to_the_published_totals():
    b = CL["brca_pathogenic"]
    ax, bi, both = b["axiom"], b["bileve"], b["both_chips"]
    assert ax["true_positives"] + ax["false_positives"] + bi["true_positives"] + bi["false_positives"] == both["positive_participants"]
    assert ax["true_positives"] + bi["true_positives"] == both["confirmed_participants"]
    assert round(100 * both["confirmed_participants"] / both["positive_participants"], 1) == both["ppv_percent"]
    assert round(100 * ax["true_positives"] / (ax["true_positives"] + ax["false_positives"]), 1) == ax["ppv_percent"]
    assert round(100 * bi["true_positives"] / (bi["true_positives"] + bi["false_positives"]), 1) == bi["ppv_percent"]


def test_the_very_rare_and_consumer_figures_are_consistent_with_their_counts():
    vr, pgp = CL["very_rare"], CL["consumer_chips_pgp"]
    assert vr["axiom"]["true_positives"] + vr["bileve"]["true_positives"] == 708 + 46
    assert vr["axiom"]["participants"] + vr["bileve"]["participants"] == vr["heterozygous_genotypes_total"] == 4757
    assert round(100 * pgp["very_rare_true_positives"] / pgp["very_rare_variants"]) == pgp["very_rare_ppv_percent"]
    assert SRC["study"]["chips"]["axiom"]["participants"] + SRC["study"]["chips"]["bileve"]["participants"] == SRC["study"]["participants"]


def test_every_interval_brackets_its_figure_and_the_source_is_cited():
    for cls in ("common", "very_rare"):
        for chip in ("axiom", "bileve"):
            f = CL[cls][chip]
            assert f["ci_percent"][0] <= f["ppv_percent"] <= f["ci_percent"][1]
    for chip in ("axiom", "bileve"):
        f = CL["brca_pathogenic"][chip]
        assert f["ci_percent"][0] <= f["ppv_percent"] <= f["ci_percent"][1]
    s = SRC["source"]
    assert s["pmid"] == "33589468" and s["doi"] == "10.1136/bmj.n214" and "CC BY-NC" in s["publisher_terms"]


# ── the frequency classes ───────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("state, af, want", [
    ("CONFIRMED_RARE", 2.0e-6, A.VERY_RARE), ("CONFIRMED_RARE", 9.99e-6, A.VERY_RARE), ("CONFIRMED_RARE", 1.0e-5, A.BETWEEN),
    ("CONFIRMED_RARE", 2.46e-5, A.BETWEEN), ("CONFIRMED_RARE", 0.0099, A.BETWEEN), ("CONFIRMED_COMMON", 0.0101, A.COMMON),
    ("CONFIRMED_COMMON", 0.552, A.COMMON),
])
def test_the_frequency_class_follows_the_studys_thresholds(state, af, want):
    assert A.frequency_class(state, af) == want


def test_the_frequency_is_folded_to_the_minor_allele_as_the_study_does():
    assert A.frequency_class("CONFIRMED_COMMON", 0.999999) == A.VERY_RARE              # a pathogenic allele that is all but fixed has a minor allele of 1 in a million
    assert A.frequency_class("CONFIRMED_COMMON", 0.9) == A.COMMON


def test_a_state_with_no_frequency_is_unclassed_and_absence_is_not_rarity():
    for state in ("ABSENT_FROM_GNOMAD", "FREQUENCY_UNRESOLVED", "NO_COORDINATE"):
        assert A.frequency_class(state, None) == A.UNCLASSED
    assert A.frequency_class("CONFIRMED_RARE", None) == A.UNCLASSED


def test_the_state_names_are_the_frequency_layers_own():
    from risk import novel_variants as nv
    assert {nv.CONFIRMED_RARE, nv.CONFIRMED_COMMON} == set(A.EVIDENCED_STATES)


def test_the_committed_class_table_covers_the_panel_and_agrees_with_the_rule():
    doc = json.loads((ROOT / "data" / "array_ppv" / "panel_frequency_classes.json").read_text(encoding="utf-8"))
    assert set(doc["variants"]) == {e["rsid"] for e in CARRIER_VARIANTS}
    for rsid, v in doc["variants"].items():
        assert v["class"] == A.frequency_class(v["state"], v["af"]), rsid
    res = doc["resource"]
    assert re.fullmatch(r"[0-9a-f]{64}", res["sha256"]) and res["bytes"] > 0 and "gnomAD" in res["name"]


# ── the value for one record ────────────────────────────────────────────────────────────────────

def test_no_value_off_an_array_or_for_a_non_positive_or_a_common_or_an_unclassed_variant():
    assert A.research_value(rec("rs75961395", "CFTR"), assay="wgs") is None
    assert A.research_value(rec("rs75961395", "CFTR"), assay="unknown") is None
    assert A.research_value(rec("rs75961395", "CFTR", state="negative"), assay="array") is None
    assert A.research_value(rec("rs1800562", "HFE"), assay="array") is None             # common: the chip agrees with sequencing there
    assert A.research_value(rec("rs6025", "F5"), assay="array") is None                 # frequency not established: nothing to ground a statement on
    assert A.research_value(rec("rs0", "NOGENE"), assay="array") is None                # not on the panel


def test_a_brca_positive_carries_the_studys_brca_figure_in_its_own_numbers():
    v = A.research_value(rec("rs80359550", "BRCA2"), assay="array")
    b = CL["brca_pathogenic"]
    assert v["class"] == A.BRCA and v["ppv_percent"] == b["both_chips"]["ppv_percent"] == 4.2
    assert v["ppv_percent_by_chip"] == {"axiom": b["axiom"]["ppv_percent"], "bileve": b["bileve"]["ppv_percent"]}
    for n in ("4.2%", "37 of 889", "16.9%", "0.7%"):
        assert n in v["text"]
    assert v["text"].startswith("Research value, not a probability for this result.") and v["text"].endswith("Confirm by clinical sequencing before acting.")
    assert v["source"]["pmid"] == "33589468" and v["heterozygous_only"] and v["applies_to_this_call"]


def test_a_homozygous_call_carries_the_class_and_says_the_study_has_no_figure_for_it():
    v = A.research_value(rec("rs80359550", "BRCA2", state=HOM), assay="array")
    assert not v["applies_to_this_call"] and A.HOM_NOTE in v["text"] and v["class"] == A.BRCA


def test_a_variant_between_the_classes_gets_a_statement_and_no_figure_of_its_own():
    v = A.research_value(rec("rs75961395", "CFTR"), assay="array")                      # CFTR G85E, gnomAD frequency about 1 in 41,000
    assert v["class"] == A.BETWEEN and v["ppv_percent"] is None and v["ppv_percent_by_chip"] == {}
    assert "about 1 in 41,000" in v["text"] and "gives no figure in between, so none is given here" in v["text"]
    assert {m for m in re.findall(r"\d+(?:\.\d+)?%", v["text"])} == {f"{CL['very_rare']['axiom']['ppv_percent']:g}%", f"{CL['common']['axiom']['ppv_percent']:g}%"}, "only the two class figures: nothing is interpolated"
    assert v["frequency"]["af"] == pytest.approx(2.462e-05, rel=1e-3) and v["frequency"]["state"] == "CONFIRMED_RARE"


def test_a_very_rare_variant_carries_the_very_rare_figures(monkeypatch):
    monkeypatch.setattr(A, "panel_classes", lambda: {"rsX": {"gene": "G", "class": A.VERY_RARE, "af": 4e-06, "state": "CONFIRMED_RARE", "panel_status": "active"}})
    v = A.research_value(rec("rsX", "G"), assay="array")
    assert v["class"] == A.VERY_RARE and v["ppv_percent_by_chip"] == {"axiom": 16.1, "bileve": 9.4}
    assert "16.1%" in v["text"] and "9.4%" in v["text"] and "about 1 in 250,000" in v["text"]


def test_every_value_is_research_tier_and_never_a_headline():
    for r in (rec("rs80359550", "BRCA2"), rec("rs75961395", "CFTR"), rec("rs80359550", "BRCA2", state=HOM)):
        v = A.research_value(r, assay="array")
        assert v["tier"] == "research" and v["headline"] is False and "not the probability that this call is real" in v["figure_for"]


# ── on the carrier screen ───────────────────────────────────────────────────────────────────────

def frame(assay_name, genotypes):
    df = pd.DataFrame({"chrom": ["1"] * len(genotypes), "pos": range(1, len(genotypes) + 1), "genotype": list(genotypes.values())}, index=list(genotypes))
    df.index.name = "rsid"
    assay.stamp(df, assay_name)
    return df


G = {"rs75961395": "AG", "rs1800562": "AG", "rs11549407": "AG"}        # CFTR G85E (between), HFE C282Y (common), HBB Q39X (between): each one risk allele


def test_the_carrier_screen_annotates_the_positives_of_a_chip_input_and_no_other():
    chip = analyze_carriers(frame("array", G))
    by = {r["rsid"]: r for r in chip["carriers"]}
    assert set(by) >= set(G)
    assert by["rs75961395"]["array_ppv"]["class"] == A.BETWEEN and by["rs11549407"]["array_ppv"]["class"] == A.BETWEEN
    assert "array_ppv" not in by["rs1800562"]
    s = chip["array_ppv_summary"]
    assert s["annotated"] == 2 and s["by_class"] == {A.BETWEEN: 2} and s["available"] and s["tier"] == "research" and s["headline"] is False
    assert "rs6025" in s["unclassed_panel_entries"] and "rs121909001" not in s["unclassed_panel_entries"]      # an entry not screened by decision is not listed
    wgs = analyze_carriers(frame("wgs", G))
    assert "array_ppv_summary" not in wgs and not any("array_ppv" in r for r in wgs["carriers"] + wgs["affected"])


def test_the_annotation_changes_no_bucket_state_or_count(monkeypatch):
    with_it = analyze_carriers(frame("array", G))
    monkeypatch.setattr("risk.array_ppv.annotate_positives", lambda result: result)
    without = analyze_carriers(frame("array", G))

    def strip(r):
        return {k: v for k, v in r.items() if k not in ("array_ppv", "array_ppv_summary")}
    assert {k: [strip(x) for x in v] if isinstance(v, list) else v for k, v in with_it.items() if k != "array_ppv_summary"} == \
           {k: [strip(x) for x in v] if isinstance(v, list) else v for k, v in without.items()}


def test_the_carrier_page_prints_the_research_value_only_where_there_is_one():
    from report.pages.carrier import build_carrier_html
    html = build_carrier_html(analyze_carriers(frame("array", G)))
    assert html.count("Chip reliability (research):") == 2 and "Research value, not a probability for this result." in html
    assert "Chip reliability" not in build_carrier_html(analyze_carriers(frame("wgs", G)))


def test_without_the_data_nothing_is_attached_and_the_result_says_so(monkeypatch):
    monkeypatch.setattr(A, "SOURCE_FILE", ROOT / "data" / "array_ppv" / "absent.json")
    A.source.cache_clear()
    try:
        assert not A.available() and A.research_value(rec("rs80359550", "BRCA2"), assay="array") is None
        s = analyze_carriers(frame("array", G))["array_ppv_summary"]
        assert s["available"] is False and s["annotated"] == 0
    finally:
        A.source.cache_clear()


# ── research tier: nothing that values or ranks may read it ─────────────────────────────────────

def test_only_the_carrier_screen_its_page_and_this_module_mention_the_research_value():
    """Research tier: no total, ranking, dollar figure or finding state may read the value. The module, the key and the summary key are named only where they are made, shown and typed."""
    tracked = subprocess.run(["git", "ls-files", "-z", "--", "*.py"], cwd=ROOT, capture_output=True, check=True).stdout.decode().split("\0")
    files = {f for f in tracked if f and not f.startswith("tests/")} | {"risk/array_ppv.py", "scripts/build_array_ppv_classes.py"}      # the working tree may hold this branch's files before they are tracked
    pattern = re.compile(r"\barray_ppv(?:_summary)?\b(?!/)")          # the module, the record key and the summary key; not the data folder's path or the registry's asset key
    mentions = {f for f in files if (ROOT / f).exists() and pattern.search((ROOT / f).read_text(encoding="utf-8", errors="replace"))}
    allowed = {"risk/array_ppv.py", "risk/carrier.py", "report/pages/carrier.py", "risk/contracts.py", "scripts/build_array_ppv_classes.py"}
    assert mentions <= allowed, sorted(mentions - allowed)
    assert {"risk/carrier.py", "report/pages/carrier.py"} <= mentions, "vacuous: the pattern finds nothing"


def test_the_contract_names_the_summary_key():
    from risk.contracts import CarrierResult
    assert "array_ppv_summary" in CarrierResult.__annotations__
