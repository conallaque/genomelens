# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Four synthetic archetypes of pediatric genomic findings, run through the
life-course toolkit. SYNTHETIC TEST FIXTURES -- NOT REAL PEOPLE.

Every number below is invented to exercise the machinery, and the ages are
arbitrary. Nothing here is evidence or a result about anyone. The archetypes
are the shapes a pediatric genomic finding takes economically:

  EARLY_DIAGNOSIS        a treatable progressive condition found before usual
                         care would find it (value from moving treatment earlier)
  PEDIATRIC_PGX          a metabolizer phenotype with no current drug exposure
                         (option value only; no money without outcome evidence)
  ASYMPTOMATIC_FINDING   a high-penetrance variant in someone without the
                         phenotype (the next step is confirmation, not treatment)
  ADULT_ONSET_IN_CHILD   an adult-onset risk found in a child (no current value;
                         deferred option value; relatives' value kept apart)

    python -m tools.demo.lifecourse_archetypes      # prints a JSON summary

Ported 2026-11-02 from the generic-pathways branch (2026-10-03), the one file of that work main did not have. The
willingness to pay and discount rate are the registry's (`econ.parameters.params`); every other number is invented.
"""
from __future__ import annotations

import json

from econ.lifecourse import confirmatory, exposure_tree, family_ledger, option_value, streams
from econ.lifecourse.diagnosis_timing import DiagnosisTiming
from econ.lifecourse.status import ValueStatus
from econ.parameters import params as ep
from econ.research import alport_lifecourse as AL

WTP, R = float(ep.value("wtp_per_qaly")), float(ep.value("discount_rate"))

SYNTHETIC_PROGRESSIVE = AL.Inputs(
    untreated_median=26.0, untreated_shape=3.5, speed_when_treated=0.7,
    hazard_ratio_when_treated=0.7 ** 3.5, late_ckd_years=5.0, u_early=0.93,
    u_late_ckd=0.80, u_dialysis=0.70, u_transplant=0.82, share_transplant=0.6,
    cost_monitoring_year=500.0, cost_drug_year=25.0, cost_late_ckd_year=15_000.0,
    cost_dialysis_year=90_000.0, cost_transplant_year=40_000.0,
    mortality_dialysis=0.06, mortality_transplant=0.03, discount_rate=R,
    price_year=2022)


def early_diagnosis(age: float = 4.0) -> dict:
    timing = DiagnosisTiming.from_quantiles({0.0: 5.0, 0.5: 11.0, 1.0: 25.0},
                                            p_never=0.05, source="synthetic",
                                            evidence_level="E scenario only")
    out = {}
    for structure in ("aft", "ph"):
        v = AL.incremental_value(age, SYNTHETIC_PROGRESSIVE, timing, lag=0.25,
                                 structure=structure, wtp=WTP)
        a = AL.to_stream(v["world_a"], age, 2022, "A")
        b = AL.to_stream(v["world_b"], age, 2022, "B")
        inc = streams.incremental(a, b)
        out[structure] = {
            "nmb": float(v["nmb"][0]), "dqaly": float(v["dqaly"][0]),
            "dcost": float(v["dcost"][0]),
            "horizons": streams.horizon_capture(inc, wtp=WTP, rate=R),
            "timing": streams.value_timing(inc, wtp=WTP, rate=R)}
    no_effect = AL.Inputs(**{**SYNTHETIC_PROGRESSIVE.__dict__, "speed_when_treated": 1.0,
                             "hazard_ratio_when_treated": 1.0})
    out["no_effect_nmb"] = float(AL.incremental_value(age, no_effect, timing, lag=0.25)["nmb"][0])
    out["status"] = ValueStatus.RESEARCH_SCENARIO.value
    return out


def pediatric_pgx(age: float = 6.0) -> dict:
    opts = [
        exposure_tree.DrugOption("drug_a", "GENE_X", "poor", "dose_change", "synthetic",
                                 "strong", p_exposure=0.04, window=(6, 18)),
        exposure_tree.DrugOption("drug_b", "GENE_X", "poor", "avoid", "synthetic",
                                 "moderate", applies_from_age=12.0, p_exposure=0.07,
                                 window=(12, 18)),
        exposure_tree.DrugOption("drug_c", "GENE_X", "poor", "no_change", "synthetic",
                                 "strong", p_exposure=0.20),
        exposure_tree.DrugOption("drug_d", "GENE_X", "poor", "dose_change", "synthetic",
                                 "optional"),
    ]
    return exposure_tree.summarize(opts, current_age=age)


def asymptomatic_finding() -> dict:
    t = confirmatory.confirmatory_threshold(test_cost=350.0, commitment_pv=250_000.0)
    rank = confirmatory.rank_information([
        confirmatory.InformationItem("phenotype assay 1", True, 60.0, "switches the decision"),
        confirmatory.InformationItem("phenotype assay 2", True, 120.0, "switches the decision"),
        confirmatory.InformationItem("history review", False, None, "context only")])
    return {"threshold": t, "ranking": rank,
            "status": ValueStatus.CLINICALLY_RELEVANT_NOT_MONETIZED.value}


def adult_onset_in_child(age: float = 1.0) -> dict:
    ov = option_value.deferred_option_value(
        value_at_activation=30_000.0, activation_age=25.0, current_age=age, rate=R,
        p_information_retained=0.8, p_acted_on=0.6, p_identified_otherwise=0.3)
    led = family_ledger.family_ledger("synthetic child", [
        family_ledger.RelativeGroup("parent_1", "parent", 1, 0.495, 0.6, 25_000.0,
                                    ValueStatus.RESEARCH_SCENARIO.value,
                                    exclusive_group="transmitting_parent"),
        family_ledger.RelativeGroup("parent_2", "parent", 1, 0.495, 0.6, None,
                                    ValueStatus.CLINICALLY_RELEVANT_NOT_MONETIZED.value,
                                    exclusive_group="transmitting_parent"),
        family_ledger.RelativeGroup("aunts_uncles", "second-degree", None, 0.25, None, None,
                                    ValueStatus.INSUFFICIENT_EVIDENCE.value)], rate=R)
    return {"current_value_status": ValueStatus.NO_CHANGE_IN_CARE.value,
            "option_value": ov, "family_ledger": led}


def run() -> dict:
    return {"synthetic": True,
            "EARLY_DIAGNOSIS": early_diagnosis(),
            "PEDIATRIC_PGX": pediatric_pgx(),
            "ASYMPTOMATIC_FINDING": asymptomatic_finding(),
            "ADULT_ONSET_IN_CHILD": adult_onset_in_child()}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, default=str))
