# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""DPYD is genotyped in production, and every claim it makes is derived.

WHAT CHANGED AND WHY IT WAS SAFE TO CHANGE. `validation/production_reachability
.json` classified `dpyd_fluoropyrimidine_pathway` as the one genuine instance of
`DEFENSIBLE_VALUE_LOST_TO_WIRING`: identity verified, clinical action real,
economic parameters present, and no entry in `pgx.core.GENES` -- so no genotype
behind any of it. The wiring is now in place for the alleles whose
plus-strand identity is established: three until 2026-11-23, all four EMA variants since.

THE THREE THINGS THIS FILE REFUSES TO LET DRIFT.

1. `pgx.dpyd` stays the single authority. The `GENES` entry is COMPUTED from it,
   so a second dosing table cannot appear in a gene where the wrong dose is
   fatal. These tests compare the derived entry against that module rather than
   against literals of their own, which is why they would catch a hand-edit.

2. Coverage is declared, not implied. HapB3 (rs56038477) is verified and typed, but called through its exonic TAG,
   and the cause of HapB3 and six rarer variants are not typed, so a Normal Metabolizer call on this panel is not a
   negative for reduced DPD activity. The disclosure is rendered, not merely stored.

3. The declared identity gate is consulted. `core.curated_sources.DECLARED`
   names `pgx.dpyd.audit_identity_declarations` as the gate for
   `DPYD_ALLELES`; while DPYD was unreachable nothing outside the tests called
   it. It is now on the production import path and can refuse.

WHAT IS DELIBERATELY NOT CLAIMED: any money. See
`test_wiring_dpyd_books_no_economic_value`.
"""
from __future__ import annotations

import csv
import dataclasses
import itertools
import re
from pathlib import Path

import pandas as pd
import pytest

from econ import health_economics as he
from pgx import dpyd as d
from pgx.core import (GENES, DpydIdentityRefused, _classify, _dpyd_gene_def,
                      analyze_pgx, unreachable_phenotypes)
from report.production_parity import entity_blocks
from report.renderers import build_pgx_html


def _df(gt: dict[str, str]) -> pd.DataFrame:
    return pd.DataFrame.from_dict({k: {"genotype": v} for k, v in gt.items()},
                                  orient="index")


# ── reachable at all ─────────────────────────────────────────────────────
def test_dpyd_is_genotyped_by_the_production_panel():
    assert "DPYD" in GENES
    res = analyze_pgx(_df({"rs3918290": "CT"}))
    assert "DPYD" in res["per_gene"]


def test_an_actionable_dpyd_call_reaches_the_actionable_findings_list():
    res = analyze_pgx(_df({"rs3918290": "CT"}))
    hits = [a for a in res["actionable_findings"] if a["gene"] == "DPYD"]
    assert hits, "vacuous: a *2A heterozygote produced no actionable finding"
    assert "50%" in hits[0]["recommendation"]


def test_the_dpyd_card_reaches_the_production_renderer():
    html = build_pgx_html(analyze_pgx(_df({"rs3918290": "CT"})))
    assert "DPYD" in html
    assert "Dihydropyrimidine dehydrogenase" in html


# ── derived from the single authority ────────────────────────────────────
def test_the_panel_scores_exactly_the_identity_verified_alleles():
    scored = {v["rsid"] for v in GENES["DPYD"]["variants"]}
    assert scored == set(d.verified_alleles())
    assert "rs56038477" in scored, "HapB3's identity is verified, so it is typed"


def test_every_scored_allele_matches_pgx_dpyd_field_by_field():
    """A hand-edit to either table would break this."""
    for v in GENES["DPYD"]["variants"]:
        allele = d.DPYD_ALLELES[v["rsid"]]
        assert v["effect_allele"] == allele.plus_alt
        assert v["star_allele"] == allele.star_allele
        # The scorer ADDS function_impact; dpyd SUBTRACTS the deficit.
        assert v["function_impact"] == pytest.approx(
            allele.activity_value - 1.0)


@pytest.mark.parametrize("copies", list(itertools.product(range(3), repeat=5)))   # every genotype of the five typed alleles (c.557A>G joined 2026-12-05)
def test_the_phenotype_never_disagrees_with_pgx_dpyd(copies):
    """The two scorers differ below zero -- `pgx.dpyd` floors at 0.0 and caps
    at two variant copies -- and the floor sits far below the PM edge, so the
    BAND must agree even where the raw scores do not."""
    observed = dict(zip(d.verified_alleles(), copies))
    score, _ = d.activity_score(observed)
    gd = GENES["DPYD"]
    activity = gd["baseline_activity"] + sum(
        v["function_impact"] * observed[v["rsid"]] for v in gd["variants"])
    assert _classify(round(activity, 4), gd["phenotype_bins"])[0] == \
        d.phenotype_for(score)


def test_no_declared_phenotype_band_is_unreachable():
    assert unreachable_phenotypes(GENES["DPYD"]) == []


def test_a_band_dose_is_only_stated_when_the_source_agrees(monkeypatch):
    """Anti-vacuity for the dose derivation.

    One band covers several genotypes. Reading a single key would state *2A's
    dose for a c.2846A>T carrier and would not notice a divergence.
    """
    monkeypatch.setitem(d.DPYD_DOSE_BY_GENOTYPE, "c.2846AT",
                        "75% of the normal dose")
    with pytest.raises(ValueError, match="disagree"):
        _dpyd_gene_def()


# ── coverage is declared and rendered ───────────────────────────────────
def test_a_scored_allele_without_dose_keys_is_refused_not_skipped(monkeypatch):
    """The agreement check must not silently exclude what it cannot check.

    A newly verified allele would be scored, and a skip would leave a band stating a dose that may be wrong for its genotype (HapB3's
    heterozygous dose differs between the vendored guidelines). So an allele with no per-genotype dose keys is refused.
    """
    new = dataclasses.replace(
        d.DPYD_ALLELES["rs56038477"], rsid="rs0000000", coding="c.9999G>A", chrom="1", pos_grch38=97000000, plus_ref="C", plus_alt="T",
        registered_alts=("T",), tag_of="", identity_evidence="hypothetical, for this test")
    monkeypatch.setitem(d.DPYD_ALLELES, "rs0000000", new)
    assert d.audit_identity_declarations() == [], "fixture must pass identity"
    with pytest.raises(ValueError, match="no per-genotype dose keys"):
        _dpyd_gene_def()


# ── HapB3: verified, typed, and called from a tag ───────────────────────────
def test_hapb3_identity_matches_the_repositorys_own_coordinate_table():
    """The same test the other three alleles passed: the coding-strand reference base (G for c.1236G>A) is the complement of the GRCh38
    plus-strand reference at the recorded position. Read from the coordinate table the repository carries, so the test holds on a clone
    with no reference genome; the reference FASTA was checked once, by hand, and agrees (1:97573863 is C)."""
    with open(Path(__file__).resolve().parents[2] / "data" / "rsid_grch38_coordinates.tsv", newline="") as f:
        row = next(r for r in csv.DictReader(f, delimiter="\t") if r["rsid"] == "rs56038477")
    a = d.DPYD_ALLELES["rs56038477"]
    assert (row["chrom"], int(row["pos_grch38"]), row["ref"]) == (a.chrom, a.pos_grch38, a.plus_ref) == ("1", 97573863, "C")
    assert a.plus_ref == {"G": "C"}["G"] and a.plus_alt == "T" and a.plus_alt in row["alt"].split(",") == list(a.registered_alts)
    assert a.sibling_alt_risk and a.tag_of and d.audit_identity_declarations() == []


def test_hapb3_is_typed_and_called():
    het = analyze_pgx(_df({"rs56038477": "CT"}))["per_gene"]["DPYD"]
    hom = analyze_pgx(_df({"rs56038477": "TT"}))["per_gene"]["DPYD"]
    assert (het["phenotype_code"], het["activity_score"]) == ("IM", 1.5)
    assert (hom["phenotype_code"], hom["activity_score"]) == ("IM", 1.0)            # a decreased-function allele twice scores 1.0
    both = analyze_pgx(_df({"rs3918290": "CT", "rs56038477": "CT"}))["per_gene"]["DPYD"]
    assert both["phenotype_code"] == "PM" and both["activity_score"] == 0.5          # *2A with HapB3: avoid, which a panel blind to it missed


def test_the_hapb3_dose_disagreement_is_stated_with_each_source():
    im = GENES["DPYD"]["drug_recs"][0]["IM"]
    assert im.startswith("Reduce the starting dose to 50% of the normal dose, then titrate on toxicity and clinical judgment.")
    assert "c.1236G>A (HapB3) heterozygote the sources differ" in im
    assert "AIOM/SIF: 75% of the normal dose" in im and "CPIC (November 2018 update) and AEMPS/SEFF/SEOM: 50% of the normal dose" in im
    assert d.DPYD_DOSE_DISAGREEMENTS["c.1236GA"]["AIOM/SIF"] == d.DPYD_DOSE_BY_GENOTYPE["c.1236GA"]
    pm = GENES["DPYD"]["drug_recs"][0]["PM"]
    assert pm == "Guideline recommendation: avoid fluoropyrimidines. Standard doses carry a risk of early-onset life-threatening toxicity."


def test_the_band_text_of_the_three_original_alleles_did_not_move():
    """Backward compatibility: a person with no HapB3 sees exactly the sentences they saw before."""
    r = GENES["DPYD"]["drug_recs"][0]
    assert r["NM"] == "100% of the normal dose. Standard monitoring for fluoropyrimidine toxicity."
    assert r["IM"].startswith("Reduce the starting dose to 50% of the normal dose, then titrate on toxicity and clinical judgment.")


def test_the_capability_and_the_gene_card_name_the_same_untyped_alleles():
    from pgx.state import PGX_CAPABILITY
    cap = PGX_CAPABILITY["DPYD"]
    assert cap.untested_significant_alleles == d.NOT_TYPED_DPYD_ALLELES
    cov = GENES["DPYD"]["coverage_caveat"]
    for allele in d.NOT_TYPED_DPYD_ALLELES:
        assert allele.split(",")[0] in cov
    assert not cap.may_report_normal_metabolizer


# ── coverage is declared and rendered ───────────────────────────────────
def test_the_coverage_limit_names_the_tag_and_what_is_not_typed():
    cov = GENES["DPYD"]["coverage_caveat"]
    assert cov.startswith("COVERAGE LIMIT:") and "rs56038477" in cov and "HapB3" in cov and "exonic tag" in cov
    assert "c.1129-5923C>G (rs75017182)" in cov and "does not rule out" in cov
    assert "3 of 4" not in cov and d.HAPB3_TAG_DISCLOSURE in cov


def test_the_coverage_limit_is_rendered_not_merely_stored():
    for gt in ({"rs3918290": "CT"}, {"rs4244285": "GG"}):
        html = build_pgx_html(analyze_pgx(_df(gt)))
        assert "COVERAGE LIMIT" in html
        assert "rs56038477" in html and "exonic tag" in html


def test_the_coverage_limit_travels_with_the_actionable_row_itself():
    """PER-ENTITY, not document-wide.

    THE HARM THIS WAS WRITTEN FOR. A *2A heterozygote who is ALSO HapB3 heterozygous has a true activity score of 0.5 -- a poor
    metabolizer who should avoid fluoropyrimidines. A panel blind to HapB3 scored 1.0 and recommended 50% of the dose; this one
    types HapB3, but still calls it from a tag and does not type its cause or six rarer variants. The actionable row is what a
    prescriber reads, and a caveat rendered further down the page does not reach that reader.

    Document-wide `"COVERAGE LIMIT" in html` passes even if the caveat sits
    only in the gene card, which is the wrong-local / right-global pattern
    `report.production_parity` exists to catch.
    """
    html = build_pgx_html(analyze_pgx(_df({"rs3918290": "CT",
                                           "rs4244285": "GA"})))
    blocks, duplicates = entity_blocks(html, "data-actionable-gene")
    assert "DPYD" in blocks, "vacuous: no anchored DPYD actionable row"

    # DPYD is the last gene in `GENES`, so its actionable row is the last one
    # and an anchor-to-next-anchor slice runs on to the gene cards below --
    # which contain the same caveat. That slice would pass even if the row
    # carried nothing, so the row's OWN element is what gets asserted here.
    row = re.search(r'<li data-actionable-gene="DPYD".*?</li>', html, re.S)
    assert row, "vacuous: no DPYD actionable <li> element"
    row = row.group(0)
    assert "50%" in row, "vacuous: the row carries no dose"
    assert "actionable-coverage" in row
    assert "COVERAGE LIMIT" in row
    assert "rs56038477" in row and "exonic tag" in row


def test_the_misclassification_this_disclosure_exists_for_is_real():
    """Not hypothetical: the arithmetic that made the caveat necessary, and what typing HapB3 changed.

    Scoring HapB3 moves this genotype from IM to PM, i.e. from 'reduce the dose' to 'avoid'. The panel does it now.
    """
    hapb3 = d.DPYD_ALLELES["rs56038477"]
    star2a = d.DPYD_ALLELES["rs3918290"]
    blind_score = 2.0 - (1.0 - star2a.activity_value)
    true_score = blind_score - (1.0 - hapb3.activity_value)
    assert d.phenotype_for(blind_score) == "Intermediate Metabolizer (IM)"
    assert d.phenotype_for(true_score) == "Poor Metabolizer (PM)"
    got = analyze_pgx(_df({"rs3918290": "CT", "rs56038477": "CT"}))["per_gene"]["DPYD"]
    assert got["phenotype"] == "Poor Metabolizer (PM)"


def test_a_normal_metabolizer_call_does_not_read_as_a_negative():
    """The specific harm: the cause of HapB3 and six rarer variants are untyped, so NM cannot exclude reduced activity."""
    res = analyze_pgx(_df({"rs3918290": "CC", "rs55886062": "AA",
                           "rs67376798": "TT", "rs56038477": "CC"}))
    g = res["per_gene"]["DPYD"]
    assert g["phenotype_code"] == "NM"
    assert "does not rule out" in g["coverage_caveat"]


# ── the declared identity gate is consulted in production ───────────────
def test_the_declared_identity_gate_is_consulted_on_the_production_path(
        monkeypatch):
    """`curated_sources.DECLARED` names this gate. It must be able to refuse."""
    broken = dataclasses.replace(d.DPYD_ALLELES["rs3918290"], pos_grch38=None)
    monkeypatch.setitem(d.DPYD_ALLELES, "rs3918290", broken)
    assert d.audit_identity_declarations(), "vacuous: audit found nothing"
    with pytest.raises(DpydIdentityRefused):
        _dpyd_gene_def()


def test_the_gate_passes_on_the_declarations_actually_shipped():
    assert d.audit_identity_declarations() == []


# ── what is NOT claimed ─────────────────────────────────────────────────
def test_dpyd_books_its_production_row_since_the_owner_approved_it():
    """WAS `test_wiring_dpyd_books_no_economic_value`, the premise of the honest report until 2026-10-15: wiring the genotype did not price
    it, because `PGX_ECONOMICS` had no DPYD entry and the test's own docstring said that if DPYD began booking money it must be because
    "a sourced utility and a reviewed effect were added deliberately". They were: Brooks 2022 (PMID 35668003) gives the event
    probability, the effect and, derived from the same table, the event cost and QALY loss (`econ/pgx_pathways.py`), and the author approved a
    production DPYD row. So the row books exactly p_rx x p_adr x rrr x adr_cost, for an actionable phenotype only, and a Normal call books
    nothing (the cause of HapB3 and six rarer variants are untyped, so Normal is not a negative)."""
    PM = "Poor Metabolizer (PM)"
    base = {"CYP2C9": {"phenotype": PM, "confidence": "high"}}

    def totals(summary):
        rows = he.analyze_health_economics(
            {"pgx_summary": summary}, pd.DataFrame())["findings_with_economics"]
        return (sum(r.get("outcome_value") or 0 for r in rows),
                sum(r.get("qaly_gain") or 0 for r in rows))

    e = he.PGX_ECONOMICS["DPYD"]
    expected = round(e["p_rx"] * e["p_adr"] * e["rrr"] * e["adr_cost"])
    before = totals(base)
    after = totals(dict(base, DPYD={"phenotype": PM, "confidence": "low"}))
    # 2026 dollars (D-038): was 55 (5,408.31 event cost); the event cost is restated 2024 -> price year, 5,683.88 (x1.05095): 0.03 x 0.73 x 0.466 x 5,683.88 = 58.0
    assert before[0] > 0, "vacuous: the control booked nothing"
    assert after[0] - before[0] == expected == 58 and after[1] > before[1]
    normal = totals(dict(base, DPYD={"phenotype": "Normal Metabolizer", "confidence": "high"}))
    assert normal == before, "a Normal call books nothing"
