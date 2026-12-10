# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reproductive intervals (route 09, lane B, B3, 2026-11-22).

The acceptance test for candidate 1 of docs/evidence/opportunities/REPRODUCTIVE-SCAN.md, run through the pipeline stage itself:

  * a fixture carrying SMN1 only produces a `scenario_range` with low != high, and `total_nmb_is_reference_case` is False;
  * no payload emits `total_nmb` without a sibling `total_nmb_status`;
  * the GBA/SERPINA1 ranges reflect the registered penetrance, not the midpoint. The ">= 3" clause can hold only for GBA:
    SERPINA1's registered range gives 0.70 / 0.30 = 2.33, which is reported as it is, not forced;
  * the arm's identity strings are the canonical ones.

And the guard behind it: one canonical record without a range no longer drops every gene's range.
"""
from __future__ import annotations

import argparse

import pytest

from econ.pathways.reproductive import reproductive_canonical as RC
from econ.pathways.reproductive.reproductive_value import value_carrier_findings
from pipeline.context import RunContext
from pipeline.stages import separate_arms

#: rsids are optional for every gene here except where a modifier block is the point of the test
CFTR_F508DEL_SENTINEL = "rs113993960"


def _run(genes, *, rsids=(), monkeypatch=None):
    args = argparse.Namespace(dna_file="/nonexistent/synthetic.vcf")
    ctx = RunContext(args)
    ctx.carrier_result = {"carriers": [{"gene": g, **({"rsid": r} if r else {})}
                                       for g, r in zip(genes, list(rsids) + [None] * len(genes), strict=False)]}
    ctx.ancestry_result = None
    ctx.read_source = None
    ctx.performed_from_reads = None
    logs: list[str] = []
    if monkeypatch is not None:
        monkeypatch.setattr(separate_arms, "log", logs.append)
    separate_arms.run(ctx)
    return ctx.reproductive_econ, logs


# ── acceptance ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_an_smn1_only_carrier_gets_a_range_that_is_not_a_point_and_no_reference_case():
    r, _ = _run(["SMN1"])
    rng = r["scenario_range"]
    assert rng["genes"] == ["SMN1"] and rng["low"] != rng["high"]
    assert r["total_nmb_is_reference_case"] is False and r["total_nmb_status"] == "superseded"


@pytest.mark.parametrize("genes", [["CFTR"], ["SMN1"], ["HBB"], ["PAH"], ["SERPINA1"], ["GBA"], ["HEXA"], ["SMPD1"], ["ASPA"],
                                   ["HFE"], ["MEFV"], ["GBA", "HEXA", "ASPA"], ["CFTR", "GBA"], ["SMN1", "SMPD1"]])
def test_no_payload_carries_total_nmb_without_its_status(genes):
    r, _ = _run(genes)
    assert "total_nmb" in r
    assert r.get("total_nmb_status") in ("superseded", "not_computable", "legacy_single_figure", "not_assessable",
                                         "nothing_priced"), genes
    assert r["total_nmb_is_reference_case"] is False
    if r["total_nmb_status"] != "not_assessable":
        assert r.get("total_nmb_basis"), genes


def test_a_gene_with_no_canonical_record_is_a_legacy_single_figure_now_the_averting_price_is_registered():
    r, _ = _run(["GBA"])
    assert isinstance(r["total_nmb"], float) and r["total_nmb_status"] == "legacy_single_figure"
    assert "not a reference case" in r["total_nmb_basis"]
    assert "scenario_range" not in r


def test_a_gene_with_no_canonical_record_says_its_total_cannot_be_computed_when_no_averting_price_is_registered(monkeypatch):
    import econ.pathways.reproductive.reproductive_value as rvmod
    monkeypatch.setattr(rvmod, "AVERT_COST_USD", None)
    r, _ = _run(["GBA"])
    assert r["total_nmb"] is None and r["total_nmb_status"] == "not_computable"
    assert r["total_nmb_basis"] == r["why_no_total"] and "no total" in r["why_no_total"]
    assert "scenario_range" not in r


def test_a_monitored_finding_with_a_figure_is_labeled_a_legacy_single_figure():
    r, _ = _run(["HFE"], rsids=["rs1800562"])
    assert isinstance(r["total_nmb"], float)
    assert r["total_nmb_status"] == "legacy_single_figure" and "not a reference case" in r["total_nmb_basis"]


def test_a_run_with_nothing_priced_does_not_call_its_empty_sum_a_figure():
    """MEFV has a carrier frequency but no averted-outcome magnitude, so nothing is priced and the total is an empty sum."""
    r, _ = _run(["MEFV"])
    assert r["n_valued"] == 0 and r["total_nmb"] == 0.0
    assert r["total_nmb_status"] == "nothing_priced" and "empty sum" in r["total_nmb_basis"]


def test_the_penetrance_range_reaches_the_per_gene_intervals():
    """GBA's (0.30, 0.90) gives 3.0; SERPINA1's (0.30, 0.70) gives 2.33, below the scan's 3, reported as it is."""
    r = value_carrier_findings(["GBA", "SERPINA1", "HEXA", "SMPD1", "ASPA"], ancestry="European")
    iv = r["penetrance_intervals"]
    assert set(iv) == {"GBA", "SERPINA1", "HEXA", "SMPD1", "ASPA"}
    ratio = {g: v["gross_ratio_high_to_low"] for g, v in iv.items()}
    assert ratio["GBA"] == pytest.approx(0.90 / 0.30, abs=0.002) and ratio["GBA"] >= 3.0 - 0.002
    assert ratio["SERPINA1"] == pytest.approx(0.70 / 0.30, abs=0.002) and ratio["SERPINA1"] < 3.0
    assert ratio["HEXA"] == pytest.approx(1.0 / 0.95, abs=0.002) and ratio["ASPA"] == pytest.approx(1.0 / 0.95, abs=0.002)
    assert ratio["SMPD1"] == pytest.approx(1.0 / 0.90, abs=0.002)
    # the point value is unchanged: the midpoint, inside the interval
    for f in r["findings"]:
        lo, hi = f["penetrance_range"]
        assert f["penetrance"] == pytest.approx((lo + hi) / 2)
        g = f["penetrance_interval"]["gross_benefit"]
        assert g["low"] <= f["gross_benefit"] <= g["high"]
    assert r["gross_benefit_range"]["low"] < r["gross_benefit"] < r["gross_benefit_range"]["high"]
    # every number carries its tier (decided by the coordinator on the project's delegation, 2026-11-23)
    assert r["gross_benefit_range"]["tier"] == "assumption_range"
    for g, v in iv.items():
        assert v["tier"] == "assumption_range" and "assumption range" in v["tier_note"], g
    assert "no_therapy_exists" in iv["HEXA"]["tier_note"] and "published_cost_of_illness" in iv["SERPINA1"]["tier_note"]


def test_a_monitored_finding_has_no_penetrance_interval():
    r = value_carrier_findings(["HFE"], ancestry="European", carrier_rsids=["rs1800562"])
    (f,) = r["findings"]
    assert f["pathway"] == "monitor" and f["penetrance_interval"] is None and r["penetrance_intervals"] == {}
    assert r["gross_benefit_range"]["low"] == r["gross_benefit_range"]["high"] == r["gross_benefit"]


# ── the SERPINA1 record ───────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_serpina1_record_spans_its_registered_penetrance():
    sc = RC.scenarios(RC.CANONICAL_RECORDS["SERPINA1"], ancestry="European")
    rng = sc["_range"]
    assert rng["penetrance_range"] == [0.30, 0.70]
    assert rng["low"] < rng["structure_only"]["low"] and rng["high"] > rng["structure_only"]["high"]
    assert rng["reference_case"] is None
    r, logs = _run(["SERPINA1"])
    assert r["display"]["by_gene"]["SERPINA1"] == {"low": rng["low"], "high": rng["high"]}
    assert r["display"]["penetrance_ranges"] == {"SERPINA1": [0.30, 0.70]}
    assert r["display"]["upper_basis"] != "current-treatment/list-price"        # the record holds no list price


def test_records_without_a_range_are_unchanged():
    for gene in ("CFTR", "SMN1", "HBB", "PAH"):
        rec = RC.CANONICAL_RECORDS[gene]
        assert rec.probability.penetrance_range is None
        rng = RC.scenarios(rec)["_range"]
        assert "penetrance_range" not in rng and "structure_only" not in rng


def test_a_negative_low_end_gets_no_ratio():
    rng = RC.scenarios(RC.CANONICAL_RECORDS["SERPINA1"], ancestry="East Asian")["_range"]
    assert rng["low"] < 0 and rng["ratio"] is None and rng["ratio_note"]


def test_the_upper_basis_names_a_list_price_only_where_one_is_counted():
    assert _run(["CFTR"])[0]["display"]["upper_basis"] == "current-treatment/list-price"
    assert _run(["HBB"])[0]["display"]["upper_basis"] != "current-treatment/list-price"


# ── one record without a range ────────────────────────────────────────────────────────────────────────────────────────────
def _bare(gene):
    return RC.ReproductiveRecord(
        condition="x", gene=gene, finding_class="x", economic_construct="x", basis="x",
        probability=RC.ProbabilityBasis(partner_carrier=0.01, partner_carrier_basis="t", penetrance=1.0, uptake=1.0),
        costs=(RC.CostComponent(label="only_a_list_price", one_time_usd=1000.0, tier=RC.EvidenceTier.PUBLISHED_LIST_PRICE,
                                price_basis=RC.PriceBasis.LIST),))


def test_one_record_without_a_range_does_not_drop_the_others(monkeypatch):
    monkeypatch.setitem(RC.CANONICAL_RECORDS, "GBA", _bare("GBA"))
    r, logs = _run(["CFTR", "GBA"], monkeypatch=monkeypatch)
    assert r["scenario_range"]["genes"] == ["CFTR"] and set(r["display"]["by_gene"]) == {"CFTR"}
    assert "observed cost study" in r["canonical_unavailable"]["GBA"]
    assert any("no scenario range for GBA" in line for line in logs)
    assert not any("canonical scenarios unavailable" in line for line in logs)


def test_one_record_that_fails_does_not_drop_the_others(monkeypatch):
    real = RC.scenarios

    def scen(record, **kw):
        if record.gene == "SMN1":
            raise ZeroDivisionError("synthetic failure")
        return real(record, **kw)
    monkeypatch.setattr(RC, "scenarios", scen)
    r, _ = _run(["CFTR", "SMN1"])
    assert r["scenario_range"]["genes"] == ["CFTR"]
    assert "ZeroDivisionError" in r["canonical_unavailable"]["SMN1"]


# ── identity ──────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_arm_identity_strings_are_the_canonical_ones():
    """Dedup is exact string equality over (benefit id, arm, beneficiary); a re-spelling would let two claims book."""
    from econ.qualification.qualified_surface import from_reproductive
    from econ.research.reproductive_state import REPRODUCTIVE_ARM, REPRODUCTIVE_BENEFICIARY
    r, _ = _run(["SERPINA1", "GBA"])
    assert (r["arm"], r["beneficiary"]) == (REPRODUCTIVE_ARM, REPRODUCTIVE_BENEFICIARY)
    assert all(f["beneficiary"] == REPRODUCTIVE_BENEFICIARY for f in r["findings"])
    (res,) = from_reproductive(r)
    assert res.benefit_id == "benefit:reproductive:gba_serpina1_partner_screening"
    assert (res.arm, res.beneficiary) == (REPRODUCTIVE_ARM, REPRODUCTIVE_BENEFICIARY)
