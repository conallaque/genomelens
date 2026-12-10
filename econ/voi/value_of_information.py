# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Value-of-Information Health-Economics Engine
============================================

The recentered, discipline-grade layer: take every actionable finding (PGx, PRS,
APOE, Phase-2 clinical variants, Phase-3 novel variants) and answer, in health-
economics terms, *what is knowing your genome worth, in expectation?*

Methodology (decision-analytic, aspiring to CHEERS 2022 reporting):
  * **Net Monetary Benefit** per finding: NMB = ΔQALY·λ + ΔCost_averted − intervention.
  * **Discounting** of BOTH future costs and QALYs at 3% (sensitivity 0/3/5%).
  * **Cost-of-Illness (COI)** per condition — lifetime direct + indirect, sourced.
  * **Pharmacogenomics economics** — expected averted-ADR value from published CEA:
    E = P(prescribed) · P(ADR|genotype) · RRR(guided) · [ADR cost + QALY loss·λ].
  * **Value of Information (VOI)** — ex-ante (EVSI-style, population prior) and
    ex-post (this genome), plus the **marginal VOI of upgrading chip → WGS**.
  * **Probabilistic Sensitivity Analysis** — seeded Monte-Carlo over uncertain
    parameters → mean, 95% CI, a Cost-Effectiveness Acceptability Curve, and a
    one-way tornado.

Everything is illustrative and probabilistic. This is NOT a formal economic
evaluation and NOT financial or medical advice. Predicted (Phase-3) findings are
down-weighted because they are computational, not confirmed.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.value_of_information` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
import json
from collections.abc import Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from econ.contracts import VoiResult
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.value_of_information"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "value_of_information", _sys.modules[__name__])

from econ.pathways.pathway import economic_refusal, refusal_is_suppressing

import math
import random
import re

from econ.methods import engine as _ee
from econ.parameters import gene_anchors as _ga
from econ.qualification import identity as _identity
from econ.parameters import params as _econ_params
from econ.parameters import penetrance_table as _pt
from econ.parameters import voi_priors as _voi_priors
from econ.parameters.currency import usd as _usd
from econ.parameters.params import DEFAULT_SEED, wtp_grid

try:
    import numpy as np
    _HAVE_NP = True
except ImportError:                     # pragma: no cover
    np = None
    _HAVE_NP = False

#: Why the pooled reference case is absent when no finding enters it. Written
#: onto the pooled block, so every consumer states this one reason rather than
#: printing the test cost as a result.
NO_POOLED_FINDING = (
    "no finding enters the pooled model: every candidate row is refused or "
    "unpriced, so there is no established benefit to set against the test "
    "cost")

# ── sourced parameters ────────────────────────────────────────────────────────
WTP = dict(zip(("low", "base", "high"), wtp_grid((0.5, 1.0, 1.5)), strict=True))   # $/QALY: the engine's display grid, half to one and a half times the threshold; the registry's own interval is Vanness 2021's (L2-04)
DISCOUNT_RATE = _econ_params.value("discount_rate")       # the registry's 2nd-panel standard (3%)


def _discount_rate() -> float:
    """The registry discount rate in force NOW, read at call time so a `params.overridden` applies everywhere.

    The module constant `DISCOUNT_RATE` stays for importers that want the import-time registry value as a default.
    """
    return float(_econ_params.value("discount_rate"))

DISCOUNT_SENSITIVITY = (0.0, 0.03, 0.05)
# TEST COST COMES FROM THE REGISTRY, NOT FROM HERE.
#
# This was `TEST_COST = {"chip": 100.0, "wgs": 300.0}` -- a module literal that
# shadowed `cost_chip` and `cost_wgs`. Both are registered with a gamma and a
# $200-$999 range, both are in `sampleable()`, and both were therefore drawn in
# every PSA iteration and then discarded, because the CEA received a scalar
# captured before the loop. `inc_cost = intervention + test_cost - cost_averted`
# adds it once, so a pinned value contributes exactly zero variance to a term
# the registry says is the most uncertain cost in the model.
#
# It also could not appear in the tornado, so no rendered surface disclosed the
# dependency. The deterministic reference case is unchanged: `cost_wgs` is
# 300.0, the same number the literal carried.
_TEST_COST_PARAM = {"chip": "cost_chip", "wgs": "cost_wgs"}



def labs_measured(labs) -> bool:
    """Whether at least one MEASURED laboratory value is present (release pass
    3, 2026-09-28). The pipeline always passes the labs dict with every key,
    None where nothing was drawn, so "the dict exists" is not "labs were
    supplied": a public genome with all-null labs has no laboratory context."""
    return any(v is not None for v in (labs or {}).values())

def test_cost_for(input_type: str) -> float:
    """Current registry value for this input type's test cost.

    Read at call time so that inside `ep.overridden(...)` -- i.e. inside a PSA
    draw -- it returns the drawn value rather than the base case.
    """
    key = _TEST_COST_PARAM.get(input_type, _TEST_COST_PARAM["wgs"])
    return float(_econ_params.value(key))

# Cost-of-Illness: lifetime, direct + indirect, present-ish value (illustrative).
# Condition anchors this module values, mapped to their registry parameters.
# Imported from the engine rather than restated so a new anchor cannot be added
# in one place and forgotten in the other.
def _coi_param_source() -> dict[str, tuple[str, str]]:
    from econ.methods.engine import COI_KEY_TO_PARAM
    return dict(COI_KEY_TO_PARAM)


_COI_PARAM_SOURCE = _coi_param_source()

# ONE SOURCE OF TRUTH. This dict predated the provenance registry and held its
# own copy of every cost-of-illness figure. Five of the twelve had already
# drifted from the registry by the time anyone checked — Alzheimer's worst, at
# $350,000 here against $200,000 there, a 75% overstatement in whichever path
# read this copy. The costs now come from the registry, so the tier, source and
# distribution travel with the value and there is only one of each number.
#
# Aligning moved three anchors UP (breast/ovarian, colorectal, generic
# pathogenic) and two DOWN, for a net of about -$105,000. The registry figure is
# the sourced one in both directions; keeping a known-too-low number to satisfy
# a "corrections must reduce" rule would be its own distortion.
COI: dict[str, dict] = {
    key: {"cost": _econ_params.restated(params[0]),   # in the price year (D-039)
          "src": f"econ.params: {params[0]} ({_econ_params.PARAMS[params[0]].tier})"}
    for key, params in _COI_PARAM_SOURCE.items()
}

# MARGINAL vs AVERAGE COST (honesty correction).
# The COI figures above are AVERAGE lifetime cost-of-illness (total system cost ÷
# cases). Averting ONE case does NOT free the average cost — it frees the *marginal*
# cost, which is lower, because a large share of average cost is fixed/capacity
# spending (hospital buildings, salaried staff, overhead) that persists when one
# case is prevented. Using average-as-marginal systematically OVERSTATES cash savings
# — the "freeing a bed doesn't save its average cost" error.
#
# So the averted-cost side is scaled by a conservative marginal-cost fraction. This is
# a DOCUMENTED ASSUMPTION, not a fitted value, and it only ever REDUCES the modeled
# saving (the honest direction). No single published ratio covers these conditions, so
# the fraction is a judgment: 0.60, varied 0.40-0.80 (beta) in the PSA, as the parameter
# registry states it. These lifetime COI figures also contain genuinely per-case-avertable
# components (long-term care, lost productivity), so 0.60 is a deliberately
# middle-conservative default. Override per your setting; do not tune it upward to
# make outputs look better.
# Ref: marginal-vs-average distinction in health-economic costing
# (Drummond et al. 2015; health-economics-metrics: marginal-vs-average-cost).
#
# READ FROM THE REGISTRY (A2, 2026-11-22): `_finding_nmb` reads the registry's
# `marginal_cost_fraction` (0.60, an assumption since D-045) at call time; this constant
# is its value at import, for importers. THE RANGE IS THE REGISTRY'S 0.40-0.80 (decided
# by the coordinator on the project's delegation, 2026-11-23). This comment used to say
# ~50-70%, which no code used. Within 0.40-0.80 the sign of the PMS2 Lynch row for women
# identified at six ages between 43 and 50, and of the MSH6 row for men at 40-41, changes.
MARGINAL_COST_FRACTION = _econ_params.value("marginal_cost_fraction")

# Pharmacogenomics cost-effectiveness (averted ADRs), from published CEA.
# p_rx = P(prescribed at least once over TEN YEARS, 2026-10-15; it said 'a lifetime' and no source stated one); p_adr = P(severe ADR | actionable genotype,
# standard dosing); rrr = relative risk reduction with genotype-guided care;
# adr_cost = cost of the ADR event; qaly = QALY loss averted.
# SYNCED 2026-10-14 to econ/pgx_pathways.py for the four pairs it shares, the
# probability, effect, event cost and utility each read from its source there
# (tests/unit/test_pgx_payoff_identity.py holds them equal). `p_rx` is now a
# DERIVED, LABELED default over ten years (docs/research/hema/prx_research.json),
# carried by THIS table and by the key records only: the production table
# `health_economics.PGX_ECONOMICS` keeps its older round p_rx on purpose (syncing it is the
# project decision, 2026-10-15), so the two surfaces disagree by 5x to 50x on the same
# decision (`pgx_cea_resolution.p_rx_divergences()`; pinned by
# tests/unit/test_pgx_p_rx_divergence.py and tests/unit/test_exposure_semantics.py). The
# keys whose effect gate passes can price on it. The
# thiopurine key carries TPMT's figures; a NUDT15 label resolves to it too, and
# NUDT15's effect is not established, so the key may not price until it is
# split. The figures it replaced are in the pathway notes ("cost-saving" was
# the inverse of Schackman's conclusion).
PGX_CEA: dict[str, dict] = {
    "HLA-B*57:01/abacavir": {"p_rx": 0.0004, "p_adr": 0.479, "rrr": 1.0,
                             "adr_cost": _usd(2_918.89, 2024), "qaly": 0.116,
                             "src": "Schackman 2008 AIDS, PMID 18784465, "
                                    "Table 1 (derived); effect PREDICT-1, "
                                    "PMID 18256392. $36,700/QALY, not "
                                    "cost-saving"},
    "CYP2C19/clopidogrel":  {"p_rx": 0.02, "p_adr": 0.059, "rrr": 0.34,
                             "adr_cost": _usd(23_847.18, 2024), "qaly": 1.9957,   # lifetime event, 2026-10-15 (was 27,840 and 0.12, one year)
                             "src": "TAILOR-PCI, PMID 32840598 (rate; HR 0.66 "
                                    "not significant); Limdi 2020, PMID "
                                    "32042096 (cost, utility)"},
    "TPMT-NUDT15/thiopurine": {"p_rx": 0.006, "p_adr": 0.229, "rrr": 0.89,
                               "adr_cost": _usd(117.53, 2024), "qaly": 0.033,
                               "src": "TPMT's: TOPIC, PMID 26072396 (rate, "
                                      "per-carrier effect); Roberts 2025, "
                                      "PMID 40548539 (utilities); event cost "
                                      "a labeled default (2024 Medicare "
                                      "unit prices, assumed counts)"},
    "DPYD/fluoropyrimidine": {"p_rx": 0.005, "p_adr": 0.73, "rrr": 0.466,
                              "adr_cost": _usd(5_408.31, 2024), "qaly": 0.179,
                              "src": "Brooks 2022, PMID 35668003, Table 1 "
                                     "(rate, effect; cost and utility "
                                     "derived). $20,506/QALY"},
    "SLCO1B1/simvastatin":  {"p_rx": 0.04, "p_adr": 0.10, "rrr": 0.50,
                             "adr_cost": _usd(401.47, 2024), "qaly": 0.01,   # a muscle-symptom event, synced with the production row 2026-10-15
                             "src": "CPIC — statin muscle symptoms; cost and utility as in PGX_ECONOMICS"},
    "PGx-generic":          {"p_rx": 0.30, "p_adr": 0.10, "rrr": 0.50,
                             "adr_cost": 8_000, "qaly": 0.08,
                             "src": "generic actionable PGx flag"},
}

# ── Grossman (1972) health-capital parameters ────────────────────────────────
# Health is modeled as a depreciating capital stock H_t: you are born with an
# endowment, it depreciates at rate δ(age), and you invest (I_t) to offset it.
# Genomic information does not add health directly — it raises the EFFICIENCY of
# investment (you target the right interventions), which is exactly why its value
# scales with remaining life-years and with how early you learn it.
GROSSMAN = {
    "delta_base": 0.015,        # baseline annual depreciation of health capital at age 20
    "delta_growth": 0.035,      # exponential growth of δ with age (Grossman: δ rises with age)
    "h_floor": 0.30,            # death/severe-morbidity threshold as a share of peak H
    "efficiency_gain": 0.06,    # ↑ in marginal efficiency of health investment when informed
    "src": "Grossman (1972), J. Polit. Econ. — demand for health as human capital",
}

# ── Real-options parameters (Dixit–Pindyck / Black–Scholes intuition) ─────────
# Sequencing is an irreversible investment under uncertainty with a timing choice:
# you may test NOW or defer. Deferring has option value (costs fall, knowledge
# improves) but forfeits information you could have acted on. This is the standard
# "option to wait" trade-off — and it can be negative, i.e. waiting destroys value.
REAL_OPTIONS = {
    "cost_decline": 0.10,       # annual real decline in sequencing price (historic trend, conservative)
    "knowledge_growth": 0.08,   # annual growth in interpretable variants (ClinVar/PGx expansion)
    "vol": 0.45,                # volatility of the modeled value (σ, from the PSA dispersion)
    "src": "Dixit & Pindyck (1994), Investment under Uncertainty",
}

# Market prices (what each test or analysis costs to *buy* separately, PRICE not value): `econ/market_prices.py`, sourced 2026 prices per category (ledger E-927); read by `_price_panel`.
#: One WGS run replaces the à-la-carte stack: the registry's genome price (`cost_wgs`), never a literal. A $300 literal sat
#: here, the promotional price the registry rejects (HEOR-RWE review 2026-11-18, L2-05). The base value, for importers;
#: `_price_panel` reads the registry at call time.
CONSOLIDATED_PRICE = float(_econ_params.value("cost_wgs"))

_DISCLAIMER = (
    "Illustrative decision-analytic model — NOT a formal economic evaluation, and "
    "NOT financial or medical advice. All figures are probabilistic estimates with "
    "wide uncertainty; population parameters may not transfer to any individual "
    "(and PRS-derived estimates are attenuated for non-European ancestries). "
    "Market price and health-economic value are different things and are reported "
    "separately.")


def _annuity_pv(years: float, rate: float) -> float:
    """Present-value annuity factor for a unit stream over `years` at `rate`
    (half-cycle-corrected). Discounts costs AND QALYs consistently."""
    years = max(0.0, float(years))
    if rate <= 0:
        return years
    n = round(years)
    if n <= 0:
        return 0.0
    # Σ 1/(1+r)^t for t=1..n, TRAPEZOIDAL correction: half weight at BOTH
    # ends, 0.5 at t=0 and -0.5·v^n at t=n.
    #
    # THE TERMINAL HALF-WEIGHT WAS MISSING. Adding 0.5 without subtracting
    # half the final discounted period is a half-correction, and it errs one
    # way: +9.3% at 5 years, +4.3% at 10, +1.3% at 25, +1.0% at 30. The
    # horizons actually passed here are 20, 25 and 30, so every discounted
    # benefit on a live path was overstated by about a percent. Small, but
    # one-directional and in a formula this repo publishes in
    # docs/METHODS.md, where a reader could reproduce it and get a different
    # number than the code.
    return (0.5
            + sum(1.0 / (1.0 + rate) ** t for t in range(1, n + 1))
            - 0.5 / (1.0 + rate) ** n)


# ── finding collection ────────────────────────────────────────────────────────

def _refusal_semantics(f: dict) -> dict:
    """Why a row is refused, as typed state, carried onto its pathway.

    Additive: nothing in the pricing reads these keys. They let the modeled
    total (econ.modeled_total) sort a refused row by what its refusal MEANS
    -- a duplicate of a finding priced on another route, a recessive
    carrier whose value belongs to the reproductive arm, an association
    with no treatment effect -- from the producer's own typed fields rather
    than from its display text.
    """
    st = f.get("econ_status") if isinstance(f, dict) else None
    return {"refusal_reason": str(economic_refusal(f) or "") if isinstance(f, dict) else "",
            "econ_status": str(getattr(st, "value", st) or ""),
            "clinical_state": str((f or {}).get("clinical_state") or ""),
            "registry_basis": str((f or {}).get("registry_basis") or "")}


#: xl_states that hand a hit to a registered X-linked per-carrier model.
_XL_CANDIDATE_STATES = ("male_hemizygous", "female_heterozygous", "sex_unresolved")


def _xlinked_registered_genes() -> frozenset:
    from econ.totals import modeled_total as _mtx
    return frozenset(g for c in _mtx.CARRIER_VALUES if c.xlinked for g in c.genes)


def _xlinked_candidates(cvr: Mapping[str, Any] | None) -> list[dict]:
    """Carrier candidates for X-linked hits whose gene has a registered
    per-carrier model, one per gene."""
    if not (cvr or {}).get("available"):
        return []
    reg = _xlinked_registered_genes()
    out, seen = [], set()
    for f in ((cvr or {}).get("buckets", {}).get("xlinked") or []):
        g = str(f.get("gene", "") or "").upper()
        if g not in reg or g in seen or f.get("xl_state") not in _XL_CANDIDATE_STATES:
            continue
        seen.add(g)
        out.append({"kind": "coi", "gene": g, "label": f"{g} pathogenic (ClinVar)",
                    "clinical_state": "pathogenic", "xl_state": f.get("xl_state"),
                    "zygosity": f.get("zygosity"),
                    "clinvar_condition": str(f.get("condition") or ""),
                    "economic_pathway_id": _identity.economic_pathway_id(
                        kind="monogenic", gene=g, drug="", condition="",
                        phenotype="", variant="")})
    return out


def _registry_values(values=None):
    """The carrier values the registry helpers read: the priced ones, or another set (modeled_total.HELD_VALUES, 2026-10-31)."""
    from econ.totals import modeled_total as _mtx
    return _mtx.CARRIER_VALUES if values is None else values


def _registry_value_genes(values=None) -> frozenset:
    """Genes with a carrier value built from the pediatric registry."""
    return frozenset(g for c in _registry_values(values) if c.key.startswith("carrier_ped_")
                     for g in c.genes)


#: ClinVar bucket -> the typed state a registry value reads (autosomal dominant
#: reads the empty/pathogenic allowlist; recessive reads recessive_affected).
_REGISTRY_BUCKET_STATE = {"dominant_risk": "pathogenic", "uncertain_inheritance": "pathogenic",
                          "affected": "recessive_affected",
                          # project decision 2026-10-13: an unphased compound heterozygote (two different P/LP alleles in one recessive gene)
                          # is priced by a RECESSIVE registry value as affected; phase is settled by the confirmation work-up (parental
                          # testing), and a genotype found to be in cis is a false positive, counted in that scenario's harms_cost
                          "possible_compound_het": "recessive_affected",
                          # a SINGLE heterozygote is read only by a registry value that prices one (SMA, 2026-10-13: a heterozygous SMN1
                          # point mutation is the visible allele of deletion/point-mutation SMA, priced in the totals when the SMN caller
                          # shows one SMN1 copy, refused at zero or two or more, conditional when no SMN1 copy number was read)
                          "carrier": "recessive_carrier"}


def _registry_carrier_genes(age=None, values=None) -> frozenset:
    """Genes whose registry value fires on a single heterozygous allele (states == {recessive_carrier}), at an age it covers: an adult
    carrier's value belongs to a prospective child (reproductive), so an adult's lone allele is not handed to a pediatric value."""
    return frozenset(g for c in _registry_values(values) if c.key.startswith("carrier_ped_")
                     and c.states == frozenset({"recessive_carrier"})
                     and (age is None or c.max_age is None or float(age) <= c.max_age) for g in c.genes)


def _registry_reads(g: str, bk: str, age=None, values=None) -> bool:
    """Whether a registry value reads this ClinVar bucket for this gene: a compound heterozygote only by a recessive value, a single
    heterozygote only by a carrier-state value, every other bucket by any registry value of the gene."""
    if bk == "possible_compound_het":
        return g in _registry_recessive_genes(values)
    if bk == "carrier":
        return g in _registry_carrier_genes(age, values)
    return True


def _registry_recessive_genes(values=None) -> frozenset:
    return frozenset(g for c in _registry_values(values) if c.key.startswith("carrier_ped_")
                     and c.states == frozenset({"recessive_affected"}) for g in c.genes)


def _registry_candidates(cvr: Mapping[str, Any] | None, age=None, values=None) -> list[dict]:
    """Carrier candidates for P/LP hits OUTSIDE the actionable bucket whose gene
    has a registry-built value, one per gene and bucket. Without this a gene the
    live inheritance map does not carry (RB1) could never reach its value."""
    if not (cvr or {}).get("available"):
        return []
    reg = _registry_value_genes(values)
    out, seen = [], {}
    for bk, state in _REGISTRY_BUCKET_STATE.items():
        for f in ((cvr or {}).get("buckets", {}).get(bk) or []):
            g = str(f.get("gene", "") or "").upper()
            if g not in reg:
                continue
            if not _registry_reads(g, bk, age, values):
                continue          # a compound heterozygote is read only by a recessive value, a lone heterozygote only by a carrier-state one
            # EVERY ALLELE OF THE GENE (groupC F1, 2026-10-09): the row is the first finding, but a value gated on the
            # allele (ABCC8 neonatal diabetes) reads each one, so a refused first allele cannot hide an activating second
            allele = {"condition": str(f.get("condition") or ""), "ref": str(f.get("ref") or ""), "alt": str(f.get("alt") or ""),
                      "mc": str(f.get("mc") or ""), "chrom": str(f.get("chrom") or ""), "pos": str(f.get("pos") or "")}
            if (g, bk) in seen:
                seen[(g, bk)]["clinvar_alleles"].append(allele)
                continue
            st = ("recessive_affected" if state == "pathogenic" and str(f.get("zygosity") or "") == "homozygous"
                  and g in _registry_recessive_genes(values) else state)   # a homozygote of a recessive registry value
            seen[(g, bk)] = {"kind": "coi", "gene": g,
                             "label": (f"{g} possible compound heterozygote (ClinVar; phase unconfirmed)" if bk == "possible_compound_het"
                                       else f"{g} pathogenic (ClinVar)"),
                             "phase_unconfirmed": bk == "possible_compound_het",
                             "clinical_state": st, "zygosity": f.get("zygosity"),
                             "clinvar_condition": allele["condition"], "ref": allele["ref"], "alt": allele["alt"], "mc": allele["mc"],
                             "chrom": allele["chrom"], "pos": allele["pos"],
                             "clinvar_alleles": [allele],
                             # the gene's copy-number call when one was read (core.smn_calls; the SMA value's dosage gate reads it)
                             **({"copy_number": dict(cvr["copy_number"][g])} if g in ((cvr or {}).get("copy_number") or {}) else {}),
                             "economic_pathway_id": _identity.economic_pathway_id(
                                 kind="monogenic", gene=g, drug="", condition="",
                                 phenotype="", variant="")}
            out.append(seen[(g, bk)])
    # A gene whose inheritance the classifier does not carry (ARSA, GALC, ACADM: bucket uncertain_inheritance) never forms a
    # possible_compound_het bucket, so two distinct P/LP alleles of a RECESSIVE registry value are read here as the same unphased
    # compound heterozygote (project decision 2026-10-13); a single heterozygous allele stays a carrier and is not priced.
    rec = _registry_recessive_genes(values)
    for (g, bk), row in seen.items():
        if (bk == "uncertain_inheritance" and g in rec and row["clinical_state"] != "recessive_affected"
                and len({(a.get("chrom"), a.get("pos"), a["ref"], a["alt"]) for a in row["clinvar_alleles"]}) >= 2):
            row.update(clinical_state="recessive_affected", phase_unconfirmed=True,
                       label=f"{g} possible compound heterozygote (ClinVar; phase unconfirmed)")
    return out


#: Pharmacogenes whose ClinVar P/LP call is itself a drug-decision genotype.
_PGX_DECISION_GENES = frozenset({"DPYD"})


def _collect_economics_findings(econ: Mapping[str, Any], unvalued: list[dict] | None, out: list[dict]) -> None:
    """Append a row for each `findings_with_economics` entry; record refused and unmapped ones in ``unvalued``."""
    for f in (econ.get("findings_with_economics") or []):
        # An extractor that declined to price this finding decides for BOTH
        # pricing paths. Enforcing it only on the curated path left the
        # parametric figure standing, which is how a reproductive action kept
        # a $2,247 canonical NMB after the curated side had already withheld
        # one — the policy held in one place and not the other.
        # A row the extractor marked hypothetical is not a zero-value
        # finding, it is an unpriced one. It reached here because the
        # refusal was expressed as `registry_basis`, a field this filter
        # did not read, while the zero it also set was the only thing
        # carrying the intent -- and a zero is exactly what the `or 0.5`
        # fallback above used to eat.
        # The previous fix read exactly ONE of the refusal bases the
        # extractor can set. There are five, they all zero `outcome_value`
        # and `qaly_gain`, and none of them sets `not_valued_reason` -- so
        # four refusals still arrived here priced. The leak was not visible
        # in the zeroed fields because this consumer does not read them: it
        # recomputes averted cost from COI[...] and an `actionable_rrr`
        # fallback, so zeroing the producer's fields never reached it.
        # Naming the set once, here, is the point -- adding a sixth basis
        # without adding it to NOT_PRICED_BASES is now the visible mistake.
        refusal = economic_refusal(f)
        suppress = refusal_is_suppressing(f)
        if refusal and not f.get("not_valued_reason"):
            f = dict(f, not_valued_reason=refusal)
        inert = False
        if f.get("not_valued_reason"):
            if unvalued is not None:
                unvalued.append({
                    "finding": f.get("finding", "genetic finding"),
                    "category": f.get("category", ""),
                    "reason": f["not_valued_reason"],
                    "intentional": True,
                })
            if suppress:
                continue
            # Reported, but it must not reach the arithmetic. Zeroing the
            # producer's fields was never enough: this consumer recomputes
            # averted cost from the cost-of-illness anchor and a relative-
            # risk fallback, so a refused finding kept earning NMB from
            # parameters its own producer had declined to stand behind.
            inert = True
        # (inert is set above; every append in this loop carries it)

        kind, coi_key = _classify_category(f.get("category"),
                                           f.get("finding", ""),
                                           gene=f.get("gene", ""),
                                           condition=f.get("condition", ""))
        label = f.get("finding", "genetic finding")
        pid = f.get("economic_pathway_id", "")
        conf = f.get("confidence", "moderate")
        if kind not in ("pgx", "coi") and unvalued is not None:
            _cat = f.get("category") or "(none)"
            _reason = _not_valued_reason(_cat)
            # the producer's typed refusal is a decision, not an oversight
            # (2026-09-27: F5/F2 heterozygotes, "a guideline recommends
            # AGAINST intervening", were logged as dropped in five samples)
            _st = str(f.get("econ_status") or "").lower()
            _act = str(f.get("actionability") or "").lower()
            if not _reason and ("not_actionable" in _st or "against" in _act):
                _reason = (f"Refused by its producer, a decision rather than a "
                           f"gap: {f.get('econ_exclusion_reason') or _st or _act}")
            unvalued.append({"label": label, "category": _cat,
                             "gene": str(f.get("gene") or ""),
                             "intentional": bool(_reason),
                             "producer_status": _st, "producer_actionability": _act,
                             "reason": _reason or
                                       "No economic mapping defined for this "
                                       "category — likely an oversight."})
        _hc = 0.0 if inert else _evidence_haircut(f.get("category"))
        if kind == "pgx":
            _append_pgx_finding(out, f, label, pid, inert, _hc, conf)
        elif kind == "coi":
            # Baseline risk, effect size and intervention cost come from the
            # registry rather than from literals here. They are the two or
            # three numbers the entire benefit side rests on; as bare
            # constants they could not be varied in sensitivity analysis and
            # never appeared in any provenance count, which made the most
            # load-bearing figures in the model also the least visible.
            _append_coi_finding(out, f, label, pid, inert, _hc, conf, coi_key)


def _append_pgx_finding(out: list[dict], f: dict, label: str, pid: str, inert: bool, _hc: float,
                        conf: str) -> None:
    """Append the economic row for one pharmacogenomic finding from the economics result."""
    # WHICH CEA ANSWERED. PGX_CEA carries five gene-drug pairs; anything
    # else falls through to the generic actionable-PGx flag, which is a
    # defensible published construct but is NOT pair-specific evidence.
    # Unlabeled, the fallback is invisible: a real whole genome
    # surfaced five distinct findings whose pairs the table lacks
    # (HLA-A*31:01/carbamazepine, CYP2D6/codeine,
    # CYP2C9/warfarin, CYP3A5/tacrolimus, UGT1A1/irinotecan), none of
    # them in the table, and all five priced at an identical $210 —
    # which reads as a constant-collapse bug rather than as the stated
    # model limitation it actually is. The pairs are not added here
    # because five pairs is twenty-five parameters and this repository
    # requires a PMID or DOI for each; guessing them would be worse
    # than naming the gap.
    _pgx_key = _match_pgx(label)
    out.append({"econ_inert": inert, **_refusal_semantics(f), "label": label, "economic_pathway_id": pid, "kind": "pgx",
                "pgx_key": _pgx_key,
                "pgx_basis": ("pair_specific" if "/" in _pgx_key
                              else "generic_fallback"),
                # AN EXPOSURE HORIZON, WITHOUT WHICH NOTHING IS
                # DISCOUNTED. `disc` is gated on this key being
                # present -- absent it, the factor collapses to 1.0
                # and the branch implicitly claims the value accrues
                # today. The COI findings alongside carry 25 and 30
                # years, so the omission was not a considered
                # difference in timing; it was no timing at all.
                #
                # 20 years is the module's own default and is used
                # rather than a longer one because a germline PGx
                # result is durable but the EXPOSURE is what is being
                # discounted, and a drug-exposure window is shorter
                # than a disease-onset window. It is a stated
                # convention, not an estimate: no source gives a
                # mean time-to-first-exposure across these pairs.
                "horizon": 20,
                "intervention": _econ_params.value(
                    "intervention_cost_pgx"),
                "intervention_basis": _DEFAULT_COST_BASIS,
                "wgs_only": False,
                "haircut": _hc, "confidence": conf,
                # Identity carried, not re-derived downstream.
                "gene": f.get("gene", ""),
                "condition": f.get("condition", ""),
                "action": f.get("clinical_benefit", ""),
                "source_category": f.get("category") or ""})


def _append_coi_finding(out: list[dict], f: dict, label: str, pid: str, inert: bool, _hc: float,
                        conf: str, coi_key: str) -> None:
    """Append the economic row for one cost-of-illness finding from the economics result."""
    out.append({"econ_inert": inert, **_refusal_semantics(f), "label": label, "economic_pathway_id": pid, "kind": "coi",
                "coi_key": coi_key,
                # Gene-specific epidemiology when the gene supplies
                # it; the registry default otherwise, recorded as a
                # default rather than applied invisibly. The curated
                # tables carry POPULATION frequencies (prev_carrier,
                # prev_affected) and no P(condition | carrier), so for
                # most sources there is genuinely nothing to substitute
                # — see `penetrance_basis` on the pathway.
                # Gene penetrance first, then the condition's own
                # measured baseline, then the generic assumption. The
                # Alzheimer special-case that used to sit here is now
                # one entry in `_BASELINE_PARAM_FOR_COI` rather than a
                # conditional expression only that condition benefits
                # from.
                "p_event": (_gene_penetrance(f.get("gene", ""))
                            or _baseline_for_condition(coi_key)
                            or _econ_params.value(
                                "baseline_event_probability")),
                # Gene anchor first, then the condition's own measured
                # effect, then the generic assumption. Each step down
                # is recorded in `rrr_basis` below.
                "rrr": (_gene_rrr(f.get("gene", ""))
                        or _rrr_for_condition(coi_key)
                        or _econ_params.value("actionable_rrr")),
                "rrr_basis": (
                    "gene_specific" if _gene_rrr(f.get("gene", ""))
                    else "condition_trial"
                    if _rrr_for_condition(coi_key)
                    else "model_default_no_measured_effect"),
                # THREE STATES, NOT TWO. A registered condition
                # baseline and the generic assumption both used to
                # report the same basis string, so a reader could not
                # tell a sourced penetrance from `baseline_event_
                # probability` -- an assumption-tier parameter carrying
                # no citation -- standing in for one.
                "penetrance_basis": (
                    "gene_specific"
                    if _gene_penetrance(f.get("gene", ""))
                    else "condition_registered_parameter"
                    if _baseline_for_condition(coi_key)
                    else "model_default_uncited_assumption"),
                # `or 0.5` COLLAPSED A DELIBERATE ZERO INTO THE
                # FALLBACK. health_economics sets qaly_gain = 0.0 on
                # every hypothetical-source row to make it contribute
                # nothing; `0.0 or 0.5` is 0.5, so the refusal became
                # the model's most confident-looking guess. Worse,
                # `qaly_explicit` below tested `is not None`, which
                # 0.0 passes -- so the fabricated 0.5 was marked as
                # SUPPLIED BY THE SOURCE and overrode the registry's
                # per-condition anchor. Falsiness is not absence.
                #
                # A REFUSED ROW CARRIES NO QALY, NOT A DEFAULT ONE
                # (2026-10-21). The registry loop now withholds a
                # refused row's value as None where it used to write
                # 0.0 (`health_economics._withheld_value`). An inert
                # row keeps the 0.0 it always priced at: the 0.5
                # fallback would reach `hypothetical_terms`, which
                # re-runs this row without its refusal, as an input
                # nobody sourced.
                "qaly": (0.0 if f.get("qaly_gain") is None and inert
                         else 0.5 if f.get("qaly_gain") is None
                         else float(f["qaly_gain"])),
                # Carried, not re-derived: which of the two QALY sources
                # priced this finding -- its own curated per-event figure
                # or the condition-level anchor.
                "qaly_basis": str(f.get("qaly_basis") or ""),
                # Whether the SOURCE supplied a QALY figure or this is
                # the 0.5 fallback. The pooling engine needs to tell
                # them apart: passing the fallback through as an
                # override would shadow the registry's per-condition
                # QALY anchors on every finding, leaving them dead.
                "qaly_explicit": (f.get("qaly_gain") is not None
                                  or inert),
                "intervention": (
                    _gene_cost(f.get("gene", ""))
                    or _econ_params.value(
                        "intervention_cost_standard")),
                "intervention_basis": (
                    "gene_specific" if _gene_cost(f.get("gene", ""))
                    else _DEFAULT_COST_BASIS),
                "horizon": 25, "wgs_only": False,
                "haircut": _hc, "confidence": conf,
                # Identity carried, not re-derived downstream.
                "gene": f.get("gene", ""),
                "condition": f.get("condition", ""),
                "action": f.get("clinical_benefit", ""),
                # the producer's typed actionability, so a refusal
                # it made is routed as a decision (2026-09-27)
                "actionability": str(f.get("actionability") or ""),
                "source_category": f.get("category") or ""})


def _left_the_list() -> frozenset[str]:
    """The genes the screen's earlier map carried that the ACMG SF v3.3 list does not (CDH1, EPCAM). They left the actionable bucket
    (2026-11-23, lane B, B7b), but what the economics says about them did not change: each still reaches the modeled total as an
    unanchored candidate, where CDH1 carries the searched-queue note ("evidence insufficient after a search"). Without this a relabeling
    would silently drop a researched statement."""
    from risk import acmg_sf
    return acmg_sf.COVERED_BEFORE_V33 - frozenset(acmg_sf.genes())


def _append_clinvar_actionable(out: list[dict], buckets: dict, _valued_genes: set[str]) -> None:
    """Append a priced row for each actionable ClinVar P/LP variant in a gene not already valued."""
    left = _left_the_list()
    handed = list(buckets.get("actionable") or []) + [f for f in (buckets.get("dominant_risk") or [])
                                                      if str(f.get("gene", "")).upper() in left]
    handed.sort(key=lambda f: -f.get("stars", 0))                    # the order the actionable bucket was sorted in
    for f in handed:
        inert = bool(economic_refusal(f))
        if str(f.get("gene", "")).upper() in _valued_genes:
            continue
        coi_key, p_lit, rrr, qaly = _gene_to_econ(f.get("gene", ""))
        # ONE BASIS PER GENE (A18, review B4). `_gene_to_econ` holds the anchor's literature figure, from clinically ascertained
        # families. The gene's tabled estimate replaces it as published (it is on a basis that already allows for how carriers
        # were found); a gene with none gets the registered ascertainment multiplier, and the row says which. This replaced a
        # constant (odds / 2.0 x 0.8, no source) applied to every gene, which the curated findings and the pooled engines did not
        # share. Family history is unknown here, which the tabled figures do not need.
        _res = _pt.resolve(f.get("gene", ""), None, p_lit)
        p = float(_res.value if _res is not None else p_lit)
        _anchor = _ga.anchor_for(f.get("gene", ""))
        out.append({"econ_inert": inert, **_refusal_semantics(f), "label": f"{f.get('gene','?')} pathogenic (ClinVar)",
                    # THE DECISION, from the gene's own anchor. Without it
                    # the payload had no action for any ClinVar finding and
                    # page 2's decision column rendered an em-dash on 42 of
                    # 43 rows — the column answering "what would I do about
                    # this" was blank for everything.
                    "action": (_anchor or {}).get("clinical_benefit", ""),
                    # Same semantic id the curated record emits, so the
                    # payload joins them as one finding priced two ways
                    # rather than two findings.
                    "economic_pathway_id": _identity.economic_pathway_id(
                        kind="monogenic", gene=f.get("gene", ""), drug="",
                        condition=coi_key, phenotype="", variant=""),
                    "gene": f.get("gene", ""), "condition": coi_key,
                    # the ClinVar condition name (CLNDN), kept beside the
                    # economic bucket so a gene shared by several
                    # conditions (SCN5A, DSP) can be told apart
                    "clinvar_condition": str(f.get("condition") or ""),
                    # the allele itself, for a value gated on it (allele_include / allele_exclude, 2026-10-13)
                    "chrom": str(f.get("chrom") or ""), "pos": str(f.get("pos") or ""), "ref": str(f.get("ref") or ""),
                    "alt": str(f.get("alt") or ""), "mc": str(f.get("mc") or ""),
                    "kind": "coi", "coi_key": coi_key, "p_event": p,
                    "penetrance_literature": round(p_lit, 4),
                    "penetrance_corrected": round(p, 4),
                    "penetrance_ascertainment": _res.basis.value if _res is not None else "",
                    "rrr": rrr, "qaly": qaly, "qaly_explicit": True,
                    "intervention": _econ_params.value(
                        "intervention_cost_monogenic"),
                    "intervention_basis": _DEFAULT_COST_BASIS,
                    "horizon": 30, "wgs_only": True, "haircut": 1.0,
                    "confidence": "high"})


def _append_clinvar_pgx_genes(out: list[dict], buckets: dict) -> None:
    """Append an unpriced row for each pathogenic pharmacogene call so the drug decision can see it."""
    # PHARMACOGENE PATHOGENIC CALLS (2026-09-26). A ClinVar P/LP variant
    # in DPYD sits in the uncertain-inheritance bucket (DPD deficiency is
    # recessive), but a heterozygous loss-of-function allele is itself the
    # CPIC-actionable fluoropyrimidine genotype. Collected as an
    # unanchored actionable finding so the drug decision can see it.
    for f in (buckets.get("uncertain_inheritance") or []):
        if str(f.get("gene", "")).upper() not in _PGX_DECISION_GENES:
            continue
        out.append({"econ_inert": bool(economic_refusal(f)),
                    **_refusal_semantics(f),
                    "label": f"{f.get('gene','?')} pathogenic (ClinVar)",
                    "gene": f.get("gene", ""), "condition": "",
                    "clinvar_condition": str(f.get("condition") or ""),
                    "kind": "coi", "coi_key": "", "p_event": 0.0,
                    "rrr": 0.0, "qaly": 0.0, "confidence": "high",
                    "clinical_state": "pathogenic",
                    "pgx_inferred_from_clinvar": True})


def reproductive_carrier_genes(clinical_variants_result: dict | None) -> list[str]:
    """The genes the reproductive arm lists for partner testing: the ClinVar carrier bucket, plus (RC7 D-A-312) one copy in a gene with a
    recessive disorder whose dominant reading put it in another bucket (BRCA2 and Fanconi anemia D1). Listed for partner testing; the
    reproductive arm shows the partner's carrier odds and a labeled cost of the child's condition, in no total."""
    return sorted({str(f.get("gene") or "").upper()
                   for b, fs in (((clinical_variants_result or {}).get("buckets") or {}).items())
                   for f in (fs or [])
                   if f.get("gene") and not economic_refusal(f)
                   and (b == "carrier" or (f.get("recessive_carrier_of") and f.get("zygosity") == "heterozygous"))})


def _log_clinvar_carriers(buckets: dict, unvalued: list[dict] | None) -> None:
    """Record each ClinVar carrier gene once in ``unvalued``: reported, never priced."""
    # Carriers. Reported, never priced — see below.
    _seen_carrier: set[str] = set()
    for f in (buckets.get("carrier") or []):
        _g = f.get("gene", "") or ""
        # ALL carriers leave a row, one per gene. A cap of six here
        # dropped the seventh carrier onward with no trace.
        if _g in _seen_carrier:
            continue
        _seen_carrier.add(_g)
        # NOT PRICED. `p_event=0.04`, `rrr=0.5` and `qaly=0.2` were
        # hardcoded literals applied to EVERY carrier gene alike, none of
        # them registered and none of them varied in the sensitivity
        # analysis. HBB beta-thalassemia trait and SERPINA1 MZ are
        # different conditions with different consequences, and both came
        # out at exactly $1,226 — the same constant-collapse that once had
        # nine unrelated findings sharing one cost-of-illness key.
        #
        # The tell was that the action could not be written honestly: the
        # row read "no action for the carrier's own health" beside a
        # four-figure value, because there was no gene-specific evidence
        # saying what the money bought. This report's rule for that case is
        # already written down — report the finding, withhold the figure,
        # invent nothing — and it is what HFE gets two rows below.
        if unvalued is not None:
            unvalued.append({
                "label": f"{_g or '?'} carrier — heterozygote health",
                "category": "Carrier Screening",
                "intentional": True,
                "reason": (
                    "Heterozygote health effects are real but not costed "
                    "per gene. Pricing them would mean applying one "
                    "generic event probability and risk reduction to every "
                    "carrier gene, which returns the same figure for "
                    "unrelated conditions. The finding is reported; no "
                    "value is invented."),
            })
        continue


def _log_clinvar_unpriced(buckets: dict, _valued_genes: set[str], unvalued: list[dict] | None) -> None:
    """Record each P/LP ClinVar variant in a bucket no priced route reads, once per gene and bucket."""
    # EVERY OTHER P/LP BUCKET WITHOUT A PRICE LEAVES A ROW. Only the
    # actionable, carrier and DPYD routes above read the ClinVar buckets,
    # so a P/LP variant in a gene with no registry anchor that landed in
    # `uncertain_inheritance`, `xlinked`, `dominant_risk`, `affected` or
    # `possible_compound_het` was dropped with no trace: no priced row and
    # no unvalued row, so the economics read as complete. A gene that is
    # anchored is priced by `_clinical_variant_findings` whatever its
    # bucket, and is skipped here.
    _seen_unpriced: set[tuple[str, str]] = set()
    for _bk in ("affected", "possible_compound_het", "xlinked",
                "dominant_risk", "uncertain_inheritance"):
        for f in (buckets.get(_bk) or []):
            _g = str(f.get("gene", "") or "").upper()
            if (not _g or _g in _valued_genes or _g in _PGX_DECISION_GENES
                    or _ga.anchor_for(_g) is not None
                    or (_g, _bk) in _seen_unpriced):
                continue
            if _bk == "dominant_risk" and _g in _left_the_list():
                continue          # handed to the modeled total with the actionable rows (_append_clinvar_actionable)
            if (_bk == "xlinked" and _g in _xlinked_registered_genes()
                    and f.get("xl_state") in _XL_CANDIDATE_STATES):
                continue          # handed to its registered model; the
                                  # modeled total prices or excludes it
            if (_g in _registry_value_genes() and _bk in _REGISTRY_BUCKET_STATE
                    and _registry_reads(_g, _bk)):
                continue          # handed to its registry-built value
            _seen_unpriced.add((_g, _bk))
            _vne = _ga.value_not_established(_g)
            if unvalued is not None and _vne:
                unvalued.append({
                    "label": f"{_g} pathogenic (ClinVar, {_bk.replace('_', ' ')})",
                    "gene": _g, "category": "Clinical Variants", "zygosity": f.get("zygosity") or "",
                    # NOT "sequencing-only": a ClinVar-curated position may
                    # well be on a genotyping array, and nothing here
                    # records array coverage. Flagging these rows wgs_only
                    # counted them as findings "an array could not have
                    # reported" and labeled them computational predictions.
                    "wgs_only": False, "wgs_only_count": 0,
                    "reason_code": "VALUE_NOT_ESTABLISHED",
                    "actionable": True,
                    "clinical_action": _vne["clinical_action"],
                    "reason": _vne["reason"], "intentional": True})
            elif unvalued is not None:
                unvalued.append({
                    "label": f"{_g} pathogenic (ClinVar, {_bk.replace('_', ' ')})",
                    "gene": _g, "category": "Clinical Variants", "zygosity": f.get("zygosity") or "",
                    "wgs_only": False, "wgs_only_count": 0,     # see above
                    "reason": (
                        "A pathogenic / likely-pathogenic ClinVar variant in "
                        "a gene with no modeled condition anchor. "
                        "It is reported in the clinical-variants section; "
                        "no value is computed, rather than pricing it off a "
                        "generic bucket."),
                    "intentional": True})


def _predicted_variant_pool(nvr: dict) -> tuple[float, list[dict], int]:
    """The predictor PPV, the damaging predictions with frequency evidence, and how many there are."""
    # THREE-PATH ROUTING. A pathogenic finding arrives with a ClinVar
    # assertion, with only a predictor's call, or in a gene nothing has
    # costed:
    #
    #   A  ClinVar-asserted     -> gene anchor at full weight (above)
    #   B  predicted, no assertion -> gene anchor x predictor PPV (here)
    #   C  no anchor for the gene  -> reported, not priced
    #
    # This block used to send EVERY predicted variant down one generic
    # route, hardcoding coi_key="Pathogenic" and qaly=0.5, so a predicted
    # BRCA1 variant and a predicted variant in an uncosted gene were worth
    # the same. The gene was known and discarded.
    _ppv = float(_econ_params.value("predictor_ppv_no_clinvar"))
    # BOTH DAMAGING BUCKETS. This read only `predicted_pathogenic_rare`,
    # so every splice-disrupting prediction was invisible to the economics
    # — and the two are summed into the single "n predicted damaging"
    # figure the log reports, which made the omission impossible to see
    # from the outside.
    # ONLY BUCKETS CARRYING POSITIVE FREQUENCY EVIDENCE ARE PRICED.
    # The old key `predicted_pathogenic_rare` also held every variant whose
    # frequency was never established -- on a machine with no gnomAD table
    # that was ALL of them -- so absence of evidence was being priced as
    # rarity. Frequency-unresolved variants are reported in their own
    # bucket and contribute no value, which is this project's standing rule:
    # unsupported is unresolved, not zero and not assumed.
    _buckets = nvr.get("buckets", {})
    _pred = list(_buckets.get("damaging_confirmed_rare") or [])
    _pred += list(_buckets.get("damaging_absent_from_gnomad") or [])
    _pred += list(_buckets.get("predicted_splice_disrupting") or [])
    _n_frequency_unresolved = len(
        _buckets.get("damaging_frequency_unresolved") or [])
    _n_pred_total = len(_pred)
    return _ppv, _pred, _n_pred_total


def _append_predicted_variants(out: list[dict], unvalued: list[dict] | None, _pred: list[dict],
                              _ppv: float) -> int:
    """Append a PPV-weighted row for each anchored prediction within the cap; return the unanchored count."""
    _n_unanchored = 0
    for f in _pred[:_PREDICTED_VARIANT_CAP]:
        inert = bool(economic_refusal(f))
        gene = f.get("gene", "") or ""
        coi_key, p_lit, rrr, qaly = _gene_to_econ(gene)
        # LOCUS IN THE LABEL, ALWAYS. Two things go wrong without it. A
        # missing gene rendered as "?", which is not a finding a reader can
        # do anything with; and `build_report_payload` deduplicates the
        # unvalued list on display name, so every identically-named row
        # after the first was dropped on the floor. On a real whole genome
        # both showed up as one "predicted-pathogenic ?" row standing in
        # for 40 distinct variants. The coordinate makes each row unique
        # and lets a reader look the variant up.
        _loc = f"{f.get('chrom', '?')}:{f.get('pos', '?')}"
        _name = (f"predicted-pathogenic {gene} ({_loc})" if gene
                 else f"predicted-pathogenic variant at {_loc}")
        if not coi_key:
            # Path C. No defensible anchor: report the finding, withhold
            # the figure, rather than pricing it off a generic bucket.
            _n_unanchored += 1
            if unvalued is not None and _n_unanchored <= _PREDICTED_REPORT_CAP:
                _log_unanchored_prediction(unvalued, _name)
            continue

        # SAME ASCERTAINMENT CORRECTION AS PATH A. Its derivation assumes a
        # confirmed variant, which is exactly why it belongs inside the
        # PPV-gated branch: PPV answers "is this real", the correction
        # answers "if real, how penetrant for someone found this way". They
        # are sequential, not alternative, and skipping it here would leave
        # an UNCONFIRMED prediction assuming higher penetrance than a
        # confirmed variant in the same gene.
        _res = _pt.resolve(gene, None, p_lit)
        p_corr = float(_res.value if _res is not None else p_lit)

        out.append({"econ_inert": inert, **_refusal_semantics(f), "label": _name,
                    # a computational prediction, never a confirmed
                    # pathogenic carrier (audit round 4): typed so a
                    # carrier value or decision fails closed on it
                    "clinical_state": "predicted_pathogenic",
                    "pathogenicity_basis": "predicted",
                    "kind": "coi", "gene": gene, "condition": coi_key,
                    "coi_key": coi_key, "p_event": p_corr, "rrr": rrr,
                    "qaly": qaly, "qaly_explicit": True,
                    "penetrance_literature": round(p_lit, 4),
                    "penetrance_corrected": round(p_corr, 4),
                    "penetrance_ascertainment": _res.basis.value if _res is not None else "",
                    "intervention": _econ_params.value(
                        "intervention_cost_predicted_variant"),
                    "intervention_basis": _DEFAULT_COST_BASIS,
                    # HORIZON STAYS 25, shorter than Path A's 30. An
                    # unconfirmed finding whose committed action is a
                    # confirmatory test is defensibly valued over a shorter
                    # window, and aligning the two would raise Path B's
                    # value — which is the wrong direction for the path
                    # that exists to be worth less.
                    "horizon": 25,
                    "wgs_only": True,
                    # THE PPV, NOT THE ALPHAMISSENSE SCORE. The score ranks
                    # pathogenicity; it is not the probability that the
                    # variant is pathogenic, and `max(0.1, am)` spent it as
                    # though it were — a per-variant gradient resting on an
                    # unsourced score-to-probability mapping. One registered
                    # assumption with a wide sensitivity range is more
                    # defensible than a fabricated gradient. `_finding_nmb`
                    # applies haircut to the averted cost AND the QALY, so
                    # the anchor must NOT also be pre-multiplied here.
                    "haircut": _ppv,
                    "predictor_ppv": _ppv,
                    "am_score": f.get("am_score"),
                    "confidence": f.get("confidence", "low"),
                    # THE ACTION THIS PATHWAY PRICES. Without it the report
                    # showed a four-figure value beside "no action mapped",
                    # which is the worst of both: a number the reader cannot
                    # act on and cannot check. It is not invented here — it
                    # is what `intervention_cost_predicted_variant` is
                    # defined to pay for, in the registry's own words: "a
                    # cautious confirmatory workup", there being no standard
                    # pathway for a computationally predicted variant.
                    "action": ("Confirm the predicted variant clinically, "
                               "then surveillance if it is real"),
                    "action_caveat": ("Predicted by sequence model, not "
                                      "observed in ClinVar — confirmation "
                                      "is the action, not treatment")})
    return _n_unanchored


def _log_unanchored_prediction(unvalued: list[dict], _name: str) -> None:
    """Record one predicted variant in a gene with no condition anchor, reported without a value."""
    unvalued.append({
        "label": _name,
        "category": "Predicted variant",
        # SEQUENCING-ONLY BY CONSTRUCTION. These come from a
        # genome-wide scan for rare missense variants; an array
        # interrogates a fixed panel weighted toward common
        # variants and does not carry them. Tested against a
        # real 23andMe manifest: 0 of 8 named variants present.
        "wgs_only": True, "wgs_only_count": 1,
        "reason": (
            "Predicted pathogenic by a sequence model in a gene "
            "with no modeled condition anchor. Reported "
            "without a value rather than priced off a generic "
            "bucket."),
        "intentional": True})


def _log_predicted_overflow(unvalued: list[dict] | None, _n_pred_total: int, _n_unanchored: int) -> None:
    """Record, as one row, the predictions past the cap and the unanchored ones not named individually."""
    # WHAT DID NOT FIT. A cap that silently discards is indistinguishable
    # from a bug: the first real genome carried 180 damaging predictions
    # against a cap of 8, and the 172 that did not fit left no trace
    # anywhere in the output. The count is reported even when nothing else
    # about them is.
    if unvalued is not None and _n_pred_total:
        _extra = max(0, _n_pred_total - _PREDICTED_VARIANT_CAP)
        _summarised = max(0, _n_unanchored - _PREDICTED_REPORT_CAP)
        if _extra or _summarised:
            unvalued.append({
                "label": (f"{_extra + _summarised} further "
                          f"predicted-damaging variant(s), not listed "
                          f"individually"),
                "wgs_only": True,
                # One row standing for many variants. The observed column
                # counts variants an array could not report, not rows.
                "wgs_only_count": _extra + _summarised,
                "category": "Predicted variant",
                "intentional": True,
                # THE COUNTS ADD UP IN THE SENTENCE (E-25, 2026-12-02: "8 + 34 = 42, but only 40 examined: 2 variants silently dropped by a cap of
                # 40"): the variants past the cap are said to be counted without being examined, apart from the unanchored ones examined but not named.
                "reason": (
                    f"This genome carries {_n_pred_total} "
                    f"predicted-damaging variants. The economics examines "
                    f"the first {_PREDICTED_VARIANT_CAP} and names up to "
                    f"{_PREDICTED_REPORT_CAP} unanchored ones. Of the "
                    f"{_extra + _summarised} summarized here, {_summarised} were examined and not named, and {_extra} lie past the cap "
                    f"of {_PREDICTED_VARIANT_CAP} and were counted without being examined (a cap on how many are priced, not a drop: "
                    f"{_n_pred_total} in all are accounted for). The cap is a method choice: a genome can carry hundreds of predictions and each "
                    f"one the pool examines enters the value-of-information model, so a bound keeps one prediction-heavy genome from swamping it. None is priced — a "
                    f"sequence model's call in a gene with no condition "
                    f"anchor is a finding, not a valuation."),
            })


def _collect(economics_result: Mapping[str, Any] | None,
             clinical_variants_result: Mapping[str, Any] | None,
             novel_variants_result: dict | None,
             unvalued: list[dict] | None = None) -> list[dict]:
    """Unify findings across sources into explicit economic parameter dicts:
    {label, kind, coi_key/pgx_key, p_event, rrr, qaly, intervention, horizon,
     wgs_only, haircut, confidence}.

    ``unvalued`` (optional, mutated in place) collects findings whose category
    string ``_classify_category`` does not recognize. Those findings carry no
    economic value here, and without this list they leave no trace at all —
    ``health_economics.py`` gains new ``source=`` labels regularly, and a label
    it emits that this module has no mapping for silently disappears from the
    model while the report still claims a complete computation.

    Reads three sources in order and appends to one list: `findings_with_economics` from
    ``economics_result`` (PGx and cost-of-illness rows), the ClinVar buckets of
    ``clinical_variants_result`` (actionable genes priced at full weight, pathogenic pharmacogene
    calls, carriers and unanchored buckets recorded in ``unvalued``), and the damaging predictions
    of ``novel_variants_result`` (anchored genes weighted by the predictor PPV, the rest recorded).
    Returns the rows in that order; a missing or unavailable source contributes nothing."""
    out: list[dict] = []

    econ = economics_result or {}
    _collect_economics_findings(econ, unvalued, out)

    # Phase-2 clinical variants (WGS-only) — actionable + carrier + affected.
    #
    # Genes already valued above are skipped. `_acmg_findings` emits an ACMG
    # gene into findings_with_economics with full identity, corrected
    # penetrance and the registry decrement; building a second pathway for the
    # same gene here made one variant carry two dollar figures. They are not a
    # curated/parametric pair to be reconciled — they are two pathways for one
    # variant, which is the double-count `_check_one_gene_one_finding` forbids.
    _valued_genes = {str(o.get("gene", "")).upper() for o in out if o.get("gene")}
    cvr = clinical_variants_result or {}
    if cvr.get("available"):
        buckets = cvr.get("buckets", {})
        _append_clinvar_actionable(out, buckets, _valued_genes)
        _append_clinvar_pgx_genes(out, buckets)
        _log_clinvar_carriers(buckets, unvalued)
        _log_clinvar_unpriced(buckets, _valued_genes, unvalued)

    # Phase-3 novel predicted variants (WGS-only) — DOWN-WEIGHTED (computational).
    nvr = novel_variants_result or {}
    if nvr.get("available"):
        _ppv, _pred, _n_pred_total = _predicted_variant_pool(nvr)
        _n_unanchored = _append_predicted_variants(out, unvalued, _pred, _ppv)
        _log_predicted_overflow(unvalued, _n_pred_total, _n_unanchored)
    return out



def _gene_penetrance(gene: str) -> float:
    """Gene-specific penetrance, or 0.0 when none is known.

    0.0 is falsy so callers can fall through to the registry default with an
    `or`, and the fall-through is recorded on the pathway as
    `penetrance_basis` rather than left invisible. An acknowledged default is
    defensible; an invisible one is what let sixteen pathways share two
    constants without anyone noticing.
    """
    a = _ga.anchor_for(gene)
    if not a:
        return 0.0
    # the same resolver as every other consumer (A18): the tabled estimate as published, else the anchor's figure times the
    # registered multiplier; this path used the anchor's figure raw while the ClinVar path corrected it
    res = _pt.resolve(gene, None, float(a["penetrance"]))
    return float(res.value) if res is not None else float(a["penetrance"])


def _gene_rrr(gene: str) -> float:
    """Gene-specific risk reduction, or 0.0 when none is known."""
    a = _ga.anchor_for(gene)
    return float(a["rrr"]) if a else 0.0


_DEFAULT_COST_BASIS = "registry_default_no_gene_specific_cost"
"""Marker for a cost of acting taken from the registry, not the gene.

Set on every pathway that charges a flat registered constant. It was
set on one of five, so the other four arrived with an empty basis and
the report could not distinguish a costed pathway from a default.
"""


def _gene_cost(gene: str) -> float:
    """Gene-specific cost of acting, or 0.0 when none is known.

    THE ANCHORS ALREADY HELD THESE AND NOTHING READ THEM. Every finding on this
    path took `intervention_cost_standard` unconditionally, so risk-reducing
    surgery for BRCA1, a statin for LDLR and passive symptom awareness for
    PTPN22 all cost $500 to act on — the same constant-collapse shape as the
    nine findings that once shared one cost-of-illness key. The anchor table
    distinguishes them ($2,000 / $500 / $3,000); the caller simply never asked.

    A gene with no anchor still falls through to the registered default, which
    is a declared, tiered parameter that the sensitivity analysis varies —
    an acknowledged default rather than an invented per-action price.
    """
    a = _ga.anchor_for(gene)
    if not a or a.get("cost") is None:
        return 0.0
    # SCALED, NOT PINNED. GENE_ANCHORS is a module literal, so returning its
    # cost directly took the largest finding's cost of acting OUT of the
    # sensitivity analysis: BRCA1 went from $100-$2,000 across 1,500 draws to
    # a fixed $2,000, `intervention_cost_standard` fell out of the tornado
    # top ten, and the 95% interval narrowed — on the page that argues a
    # narrow interval is how you spot a pinned parameter. Expressing the
    # anchor as a ratio of the registered parameter keeps the gene-level
    # differentiation and puts the uncertainty back.
    k = "intervention_cost_standard"
    scale = _econ_params.value(k) / _econ_params.base(k)
    return float(a["cost"]) * scale


# Conditions the registry can actually cost, keyed by what carrier records
# call them. Only registered anchors appear here: a carrier finding whose
# condition has no cost-of-illness entry stays in the generic bucket rather
# than being routed to an invented one.
# A DISPLAY STRING MUST NOT BE ENOUGH TO ACTIVATE A PRICED ANCHOR.
#
# This was a substring map: any condition containing "breast" resolved to the
# BreastOvarian anchor, "iron" to IronOverload, and so on. Three things went
# wrong with that, and the third was live.
#
#   1. Ordinary clinical language collided with it. "benign breast disease",
#      "breast cyst", "fibrocystic breast change" and even "breastfeeding
#      difficulty" all resolved to the monogenic breast/ovarian cancer anchor.
#   2. An UNKNOWN gene fell through to it. `_classify_category` returns early
#      only for a gene in GENE_ANCHORS or in NOT_VALUED_GENES; anything else --
#      RAD51C, say -- reached this map and inherited BRCA-family economics
#      from its label.
#   3. IT WAS MISPRICING A REAL FINDING. "Elevated breast-cancer polygenic
#      risk" matched "breast" and took the monogenic BreastOvarian anchor,
#      whose penetrance and action model describe a pathogenic-variant
#      carrier. A polygenic score is a different economic construct, and the
#      anchor it borrowed is the most valuable one in the table.
#
# Matching is now exact against a canonical vocabulary. A condition that is not
# in it gets no specific anchor -- which is the answer, not a gap.
CANONICAL_CONDITION_TO_COI: dict[str, str] = {
    "celiac disease": "Celiac",
    "celiac-permissive hla haplotype (dq2.5/dq8) — serology decision":
        "Celiac",
    "hfe c282y/c282y — hemochromatosis iron monitoring": "IronOverload",
    "hereditary hemochromatosis": "IronOverload",
    "hereditary breast and ovarian cancer syndrome": "BreastOvarian",
    "lynch syndrome": "Colorectal",
    "familial adenomatous polyposis": "Colorectal",
}

#: Constructs that must never take a monogenic anchor, whatever they are
#: called. Kept separate from the vocabulary above because the rule is about
#: the KIND of evidence, not the wording: a polygenic score, a trait
#: association and a drug-response prediction are not pathogenic-variant
#: findings, and the anchors here are all built from carrier penetrance.
NON_MONOGENIC_CONSTRUCTS = ("polygenic", "prs ", " prs", "trait ",
                            "response prediction")


def _coi_for_condition(condition: str) -> str:
    """A registered cost-of-illness bucket for a stated condition, or ''.

    Exact match against `CANONICAL_CONDITION_TO_COI` after normalizing case and
    surrounding whitespace. No substring, no nearest-neighbor, no "closest"
    anchor: an unrecognized condition returns '' and the caller decides what an
    unanchored finding is worth, which is the only place that decision belongs.
    """
    c = (condition or "").strip().lower()
    if not c:
        return ""
    if any(marker in c for marker in NON_MONOGENIC_CONSTRUCTS):
        # Checked before the lookup so a canonical name cannot be smuggled in
        # by a polygenic finding that happens to be phrased as one.
        return ""
    return CANONICAL_CONDITION_TO_COI.get(c, "")


def _classify_category(category: str | None, label: str = "",
                       gene: str = "", condition: str = "") -> tuple[str, str]:
    """Map a health-economics finding onto ('pgx'|'coi'|'', coi_key).

    THE GENE WINS WHEN THERE IS ONE. A gene symbol identifies the condition; a
    category string is a human-readable source label that happens to be nearby.
    Routing off the label sent LDLR and APOB familial hypercholesterolemia and
    MLH1 Lynch syndrome to the generic "Pathogenic" bucket — because their
    source label reads "Clinical Variant (ClinVar)" — while the same variants,
    reached through the gene-aware path, resolved correctly to CAD and
    Colorectal. One variant, two anchors, and the difference decided by which
    string a consumer happened to read.

    Consulting the gene first also supplies real penetrance instead of the
    model-wide default, because gene_anchors carries both. The two were never
    separate problems: what looked like sixteen pathways running on uniform
    p_event/rrr was in large part identity failing to arrive, not epidemiology
    being unavailable.

    ``health_economics.py`` labels findings with human-readable sources
    ("Pharmacogenomics", "Polygenic Risk", "Addiction Genetics", ...). Matching
    those with substrings — rather than exact lowercase keys — keeps the chip
    path working: a mismatch here silently drops every finding from that source
    and makes the engine report "no findings", which is exactly the bug this
    replaced. Short internal keys stay supported so either naming works.

    Every source label emitted by ``health_economics.py`` must resolve here or
    be registered in :data:`NOT_VALUED`; ``test_voi_no_silent_drops`` enforces
    that, so a new module cannot quietly fall out of the model.
    """
    cat = (category or "").strip().lower()
    text = f"{cat} {(label or '').lower()}"

    # Structured identity outranks every string match below.
    if gene:
        a = _ga.anchor_for(gene)
        if a is not None:
            return ("coi", a["coi_key"])
        if _ga.not_valued_reason(gene):
            # A gene deliberately not priced. Returning ("", "") routes it to
            # unvalued_findings with its reason, rather than to a bucket that
            # would give it a plausible figure it has no basis for.
            return ("", "")

    if not cat:
        return ("", "")

    # NOT_VALUED is authoritative and checked first. A source registered there
    # must not also resolve to a condition anchor: "Addiction Genetics" matched
    # the "addiction" token below AND its NOT_VALUED entry, so it was counted
    # twice and the coverage invariant broke. One answer per source, decided in
    # one place.
    if (category or "").strip() in NOT_VALUED:
        return ("", "")

    # ── Pharmacogenomics: anything whose decision is "change or dose-adjust a
    #    prescription" — including drug-interaction, top-drug and HLA screens,
    #    and the phase-I/II metabolizing-enzyme (detoxification) panel.
    if ("pharmaco" in cat or "pgx" in cat or cat in ("cpic",)
            or "compound interaction" in cat or "detox" in cat):
        return ("pgx", "")

    # ── Monogenic findings: ClinVar-reviewed pathogenic variants and carrier
    #    results both resolve to the high-consequence COI bucket.
    if "clinical variant" in cat or "clinvar" in cat or "carrier" in cat:
        # THE STATED CONDITION BEATS THE GENERIC BUCKET. Every carrier finding
        # returned "Pathogenic" regardless of what it was about, so PTPN22
        # (autoimmunity), CHEK2 (cancer), Factor V (thrombosis) and HLA-DQ2/DQ8
        # (celiac) were pooled as ONE liability — four unrelated conditions
        # sharing one cost of illness, and their risk reductions added to a
        # raw 220%. Each record already carried its real condition and nothing
        # read it. Only conditions the registry can cost are routed; anything
        # else stays generic rather than being given an invented anchor.
        return ("coi", _coi_for_condition(condition) or "Pathogenic")

    # ── APOE / dementia is reported under the generic "Genotype" source.
    if "apoe" in text or "alzheim" in text or "dementia" in text:
        return ("coi", "Alzheimer")

    # ── Modules wired in 2026-08-22, each onto the condition it speaks to
    #    rather than onto a cardiometabolic proxy.
    if "addiction" in cat or "substance" in cat:
        return ("coi", "SubstanceUse")
    if "neurochem" in cat or "psychiatric" in cat or "mood" in cat:
        return ("coi", "Depression")
    if "immunogenetic" in cat or "autoimmun" in cat:
        return ("coi", "Autoimmune")
    if "urolog" in cat or "renal" in cat or "kidney" in cat:
        return ("coi", "Urologic")
    if "metal" in cat or "oxidative" in cat:
        # ROUTED BY GENE, NOT BY PANEL. This returned "IronOverload" for the
        # whole metal/oxidative panel, so LRRK2 (Parkinson's), G6PD deficiency
        # and ATP7B (Wilson's disease) were pooled as one liability and priced
        # against hemochromatosis. Three unrelated conditions in a bucket
        # named after none of them.
        g = (gene or "").strip().upper()
        if g == "LRRK2":
            return ("coi", "Parkinsons")
        if g == "G6PD":
            # The decision is which drugs to avoid — primaquine, dapsone,
            # rasburicase. That is a prescribing decision, not a cost-of-illness
            # condition, and the pgx path is where prescribing decisions are
            # priced.
            return ("pgx", "")
        if g == "HFE":
            return ("coi", "IronOverload")
        # ATP7B and anything else on this panel: no condition-specific anchor
        # exists, so the generic bucket rather than a borrowed one. Wilson's
        # disease is not iron overload and must not be priced as though it were.
        return ("coi", "Pathogenic")
    # Gut health reaches the model through its one costable trait: the
    # celiac-permissive HLA haplotype, which drives a serology decision. The
    # module's other five traits are reported as signals and emit nothing, so
    # anything arriving here is the celiac record.
    if "gut" in cat or "celiac" in cat or "celiac" in cat:
        return ("coi", "Celiac")

    # ── Mendelian randomization and PheWAS biomarkers are trait-directed: route
    #    on the trait named in the finding, defaulting to the cardiometabolic
    #    bucket that dominates both panels. Evidence strength is handled by the
    #    per-category haircut in _evidence_haircut, not by exclusion.
    if "mendelian randomization" in cat or "mendelian randomization" in cat \
            or "phewas" in cat or "biomarker" in cat:
        for token, key in (("glucose", "T2D"), ("diabet", "T2D"),
                           ("hba1c", "T2D"), ("insulin", "T2D"),
                           ("depress", "Depression"), ("mood", "Depression"),
                           ("urate", "Urologic"), ("kidney", "Urologic"),
                           ("creatinine", "Urologic"), ("ferritin", "IronOverload"),
                           ("iron", "IronOverload")):
            if token in text:
                return ("coi", key)
        return ("coi", "CAD")

    # ── Polygenic and generic-wellness sources route on the TRAIT NAMED IN THE
    #    FINDING, never on the source label alone.
    #
    #    Matching "polygenic" in the category and returning CAD sent every panel
    #    to the cardiometabolic anchor. Measured across the 14 declared panels,
    #    13 resolved to CAD — only Alzheimer's escaped, through its own label
    #    substring above. So a 15-variant asthma score was priced against
    #    `coi_mace`, the cost of a myocardial infarction. CAD itself carries no
    #    registered baseline or RRR (both measure 0.0), so those findings then
    #    ran on `baseline_event_probability` 0.20 and `actionable_rrr` 0.30 —
    #    two model-wide defaults with no citation — and printed a
    #    "cost-effective at $100,000/QALY" verdict off them.
    #
    #    The comment this replaces read "Polygenic risk, lifestyle, wellness and
    #    longevity -> cardiometabolic". That was true when the panel set was
    #    CAD/T2D/BMI. It became wrong when eleven non-cardiometabolic panels were
    #    added and the mapping was never revisited — a stale mapping outgrown by
    #    its panel list, not a typo.
    #
    #    A trait with no registered anchor now returns ("", ""), routing it to
    #    unvalued_findings with its reason — the same treatment a deliberately
    #    unpriced gene gets above — rather than to a bucket that would hand it a
    #    plausible figure it has no basis for.
    if "polygenic" in cat or "prs" in cat:
        for token, key in (("alzheim", "Alzheimer"), ("celiac", "Celiac"),
                           ("coronary", "CAD")):
            if token in text:
                return ("coi", key)
        return ("", "")

    # The remaining tokens keep the cardiometabolic anchor. "cardio" and
    # "metabolic" name their own disease, so that is correct. The generic ones —
    # genotype, exercise, lifestyle, wellness — inherit the same hazard the
    # polygenic branch above was just fixed for: they are trait-agnostic labels
    # resolving to a specific disease. Left as they were on purpose. Changing
    # them alters the wellness and exercise modules' economics, which is a
    # modeling decision rather than a defect fix, and it is flagged rather than
    # taken here. Note CAD carries no registered baseline or RRR of its own
    # (both measure 0.0) — a registration gap tracked separately.
    for token in ("genotype", "exercise", "lifestyle", "cardio", "metabolic",
                  "wellness"):
        if token in cat:
            return ("coi", "CAD")
    return ("", "")


# How much of a finding's modeled value survives, by evidence strength of the
# source module. A finding routed onto a real cost-of-illness anchor can still
# rest on a weak association, and the honest treatment is to keep it in the
# model at a discount rather than either dropping it silently or letting it
# count the same as a ClinVar pathogenic variant.
#
# These are judgment calls, not published multipliers, and are labeled as such
# in the report. The ordering is what matters: hypothesis-generating panels
# (PheWAS, wellness) are worth a fraction of a curated clinical finding.
EVIDENCE_HAIRCUT: dict[str, float] = {
    "phewas biomarker":        0.10,   # typically <1% of trait variance explained
    "wellness prediction":     0.10,   # lifestyle-adjacent, largely non-clinical
    "expanded polygenic score": 0.25,  # broad panels, uneven validation
    "mendelian randomization": 0.30,   # population causal estimate, not personal effect
    "neurochemistry":          0.30,   # pathway-level, weak clinical anchoring
    "metal/oxidative":         0.35,
    "urologic/gu":             0.40,
    "addiction genetics":      0.40,   # real COI, but small per-variant effects
    "immunogenetics":          0.40,
    "detoxification":          0.50,
    "polygenic risk":          0.50,
}


def _poolable(findings: list[dict]) -> list[dict]:
    """The source findings the pooled engine may build a Finding from.

    A REFUSED ROW NEVER ENTERS THE POOL. `econ_inert` rows -- every row
    `economic_refusal` flags -- were admitted and relied on a 0.0 haircut to
    contribute nothing, which the constructor then undid; even at 0.0 they
    charged their intervention cost with no benefit set against it. On the
    synthetic whole genome fourteen refused carriers and associations entered
    the pool this way, each at the uniform p=0.2 / rrr=0.3 default.
    """
    return [f for f in findings
            if f.get("kind") == "coi" and f.get("coi_key")
            and not f.get("econ_inert")]


def _pool_haircut(f: dict) -> float:
    """The evidence weight a pooled Finding carries: the row's own, or 1.0
    when it states none. EXPLICIT None, NOT TRUTHINESS -- `haircut or 1.0`
    read a stated 0.0 as unstated and restored it to full weight."""
    h = f.get("haircut")
    return 1.0 if h is None else float(h)


def _evidence_haircut(category: str | None) -> float:
    """Fraction of modeled value retained for this source (1.0 = no discount)."""
    cat = (category or "").strip().lower()
    if cat in EVIDENCE_HAIRCUT:
        return EVIDENCE_HAIRCUT[cat]
    for k, v in EVIDENCE_HAIRCUT.items():
        if k in cat:
            return v
    return 1.0


# Categories deliberately given no dollar value, and why. Being explicit
# matters: an unlisted category is an oversight to fix, whereas one listed here
# is a decision. Findings from these sources still appear in the report — they
# are excluded from the economic model only.
NOT_VALUED: dict[str, str] = {
    "Polygenic Risk": (
        "Reported without a dollar figure. The one polygenic score with a "
        "per-person, horizon-matched, US-dollar cost-utility analysis is "
        "coronary artery disease (JAHA 2022, PMID 35699184: +0.011 QALYs and "
        "-$181 at 10 years), and that figure applies only to people already in "
        "the borderline-to-intermediate statin decision band — it reclassifies "
        "nobody at clearly low or clearly high conventional risk. This engine "
        "applies a finding to whoever owns the genome with no stratum gate, so "
        "the figure would be charged to everyone. Every other panel lacks a "
        "costed management change entirely. Pricing resumes when the stratum "
        "gate exists and the CAD parameters are registered with their citation."
    ),
    "Expanded Polygenic Score": (
        "Reported without a dollar figure, for the same reason as Polygenic "
        "Risk, plus two of its own. The percentile is computed against a "
        "synthetic null assembled from allele frequencies rather than an "
        "empirical reference population, so it does not correspond to the "
        "strata any published ICER was estimated at; and panels whose scoring "
        "file carries no allele frequencies fall back on a default, which then "
        "builds the entire null. A tier derived that way must not reach a "
        "cost-of-illness anchor."
    ),
    "Addiction Genetics": (
        "Surfaced as hypothetical / awareness, not valued. The panel was dead "
        "for a long time — three independent string mismatches meant it "
        "produced nothing while being plumbed at every layer, down to a "
        "registered condition anchor. Repairing that resurrects real findings, "
        "but most of what they support is awareness rather than a costed "
        "intervention: a CRHR1 stress-reactivity locus has no "
        "genotype-contingent action, the alcohol filter admits only "
        "susceptibility so the protective ADH1B/ALDH2 variants never qualify, "
        "and CHRNA5 cannot condition on smoking status because the module takes "
        "none. OPRM1 is the one real prescribing decision and the "
        "neurochemistry panel already prices that same rs1799971. So the "
        "findings appear, labeled, contributing nothing to any total."),
    "Top-Drugs PGx Screen": (
        "Surfaced as hypothetical / awareness, not valued. This screen is a "
        "p_rx refinement of a record the pharmacogenomics panel already emits "
        "for the same gene — it raises the assumed probability of ever being "
        "prescribed the drug, it does not find a new benefit. Valuing it "
        "separately would count one pharmacogenomic benefit twice. Knowing "
        "that a commonly-prescribed drug touches a gene already flagged is "
        "genuinely useful, and it is worth zero dollars on top."),
    "Longevity": (
        "The longevity composite is a summary of variants this module already "
        "values individually, so monetizing it counts the same genotypes "
        "twice. It also has no cost of illness to anchor against — a "
        "percentile of a composite score is not a disease — and the flat "
        "per-percentile rate previously used had no published source. On one "
        "measured genome that single line produced 54% of the entire modeled "
        "benefit. It is reported as a signal worth acting on, without a "
        "dollar figure."),
    "Family Planning": (
        "Reproductive findings are deliberately never monetized. Attaching a "
        "dollar figure to an affected birth prices a prospective child, and "
        "importing a population uptake rate would embed one set of "
        "reproductive preferences as if it were universal. The module's "
        "offspring-risk figures are reported as information, and the economic "
        "question it does raise — whether to buy an expanded carrier panel — "
        "is surfaced as a recommendation rather than a dollar value, because "
        "no published dose-response supports one."),
}


def _not_valued_reason(category: str | None) -> str:
    """Return the documented reason this category carries no economic value,
    or '' if the category is simply unmapped (i.e. an oversight)."""
    cat = (category or "").strip()
    if cat in NOT_VALUED:
        return NOT_VALUED[cat]
    low = cat.lower()
    for k, v in NOT_VALUED.items():
        if k.lower() == low:
            return v
    return ""


# ── ROH → expanded-carrier-panel prior (a tier, and since D-036 a labeled hypothetical value) ──
#
# This is the only defensible economic link from runs of homozygosity.
#
# WHY NOT A RISK-TO-CHILDREN VALUE. A person's own F_ROH describes THEIR PARENTS' relatedness,
# not their children's. If they partner outside the family their child's
# inbreeding coefficient is ~0 whatever their own F_ROH is, so the intuitive
# "high F_ROH -> higher offspring risk -> dollar value" model is simply wrong
# without partner genotype, which this tool never has.
#
# WHAT DOES SURVIVE. Autozygosity is evidence of descent from a small or
# endogamous population, and standard carrier panels are built around variants
# common in large outbred (mostly European) populations. So elevated ROH raises
# the EXPECTED YIELD of an expanded or ancestry-matched panel relative to a
# minimal one. That is a genuine decision with a genuine cost — but no published
# study maps F_ROH onto incremental panel yield, so any multiplier would be
# invented. Hence a tier and a recommendation, and, since the project's decision
# D-036 (2026-11-06: "as a health economist we are supposed to put a valuation
# behind it"), a value on that panel decision with the multiplier as a labeled
# assumption (`econ/pathways/reproductive/roh_panel_value.py`). The value is
# hypothetical and in no total.
#
# FRAMING. Consanguinity is culturally normal in many populations. Nothing here
# is phrased as a warning, and nothing scores the person. SUPERSEDED IN PART by
# decision D-037 (2026-11-06, "we need to show all of this. i am a health
# economist"): the published risk for a child of related parents (Sheridan 2013)
# is now shown beside the value, conditional on a partner's relationship and
# never derived from the person's own F_ROH.
# Total-F_ROH threshold above which a founder-background panel conversation is
# worth raising. CALIBRATED EMPIRICALLY, not taken from the literature: this
# detector reads systematically higher than published F_ROH because it counts
# runs from 1 Mb up on dense chips, so a literature cutoff would not transfer.
#
# Measured across 11 real, unrelated, openly-consented public genomes
# (Personal Genome Project Harvard; 0.29-0.32 heterozygosity, 0.56-0.96 M
# autosomal SNPs): F_ROH ranged 0.0113-0.0161, mean 0.0139, sd 0.0017, and none
# carried a single long run. An earlier 0.010 cutoff therefore fired on 11 of 11
# ordinary outbred people — the population norm, not a signal. 0.020 sits above
# the observed maximum and above mean+2sd (0.0174), so it flags genuinely
# unusual burden while staying inside the 0.01-0.03 band reported for founder
# populations.
ROH_FOUNDER_F_THRESHOLD = 0.020

# SEQUENCE INPUT HAS ITS OWN CALIBRATION (coordinator, 2026-12-03: NA12877, NA12878 and HG006 all read 'founder'). A WGS or gVCF callset is
# read on the 168,832-marker backbone by bcftools roh (risk/roh_hmm.py), where many 1-2 Mb runs pass that the array detector does not see:
# scored that way, 60-89% of every outbred 1000 Genomes EUR group clears the array's 0.020. On those 503 genomes the founder signal is the
# F_ROH of runs of at least 1.5 Mb, and the threshold is the outbred 90th percentile (data/provenance/roh_founder_calibration_1kg_eur.json):
# 10% of outbred EUR genomes clear it and half the Finns, a founder population. Calibrated on European genomes only.
ROH_SEQ_CALIBRATION = Path(__file__).resolve().parents[2] / "data" / "provenance" / "roh_founder_calibration_1kg_eur.json"
ROH_SEQ_MIN_RUN_MB = 1.5


def _seq_founder_threshold() -> float | None:
    try:
        return float(json.loads(ROH_SEQ_CALIBRATION.read_text())["threshold"])
    except (OSError, ValueError, KeyError):
        return None

ROH_PANEL_TIERS = {
    "none": ("No ROH-driven change to carrier screening",
             "Standard carrier screening is as informative for you as for "
             "anyone else; nothing in your homozygosity pattern raises the "
             "expected yield of a larger panel."),
    "founder": ("Ancestry-matched or expanded panel worth considering",
                "Your homozygosity pattern is consistent with descent from a "
                "smaller or historically endogamous population. Standard "
                "panels are built around variants common in large outbred "
                "populations, so a panel matched to your ancestry may detect "
                "variants a minimal panel would miss. This says nothing about "
                "your parents being related."),
    "recent": ("Expanded panel and genetic counseling worth discussing",
               "Long runs of homozygosity are present, which is what recent "
               "shared parental ancestry looks like. Two consequences for "
               "screening: you are more likely than average to be homozygous "
               "at a rare recessive locus yourself, and any founder variants "
               "in your background may sit outside a minimal panel. A genetic "
               "counselor can size the panel to your family history."),
}


def assess_carrier_panel_prior(roh_result: dict | None = None) -> dict:
    """Translate an ROH profile into a carrier-panel recommendation and its value.

    Returns a dict carrying a tier, a recommendation and the reasoning, plus
    ``valuation``: the labeled, hypothetical dollar value of the panel decision
    the tier informs (`econ/pathways/reproductive/roh_panel_value.py`, decision
    D-036, the project's 2026-11-06 instruction to put a value behind ROH). When
    ROH was not assessed there is no tier, and the valuation is the population
    expectation. It never returns a risk score, and the value is in no total.
    """
    from econ.pathways.reproductive.roh_panel_value import roh_panel_value
    base = {"available": False, "monetized": True,
            "valuation_note": (
                "A person's own F_ROH reflects their parents' relatedness, not "
                "their children's, so the value is placed on the panel decision "
                "it informs, not on a risk to children. No published study maps "
                "F_ROH onto incremental carrier-panel yield, so the multiplier is "
                "an assumption and the figure is hypothetical."),
            "valuation": roh_panel_value(None)}
    # SHARED PREDICATE, NOT A LOCAL COPY. This check was correct but
    # re-implemented; `report/narrative.py` had the same check missing
    # entirely and leaked "F_ROH = 0.0000" into the model prompt. One
    # predicate, consulted everywhere, is what stops a sixth surface
    # disagreeing with the other five.
    from risk.roh import was_assessed as _roh_was_assessed

    r = roh_result or {}
    if not r or not _roh_was_assessed(r):
        base["reason"] = "No ROH scan available for this input."
        return base

    f_long = float(r.get("f_roh_long") or 0.0)
    f_tot = float(r.get("f_roh") or 0.0)
    n_long = int(r.get("n_long") or 0)

    # Long ROH is the recent-ancestry signal; total burden without long runs is
    # the founder-background signal. They imply different panel conversations.
    seq = str((r.get("parameters") or {}).get("method") or "") == "bcftools_roh"
    seq_t = _seq_founder_threshold() if seq else None
    denom = float(r.get("scanned_autosomal_mb") or 0.0)
    f15 = (sum(float(x.get("length_mb") or 0.0) for x in r.get("runs") or () if float(x.get("length_mb") or 0.0) >= ROH_SEQ_MIN_RUN_MB)
           / denom) if seq and denom > 0 else None
    if n_long > 0 or f_long > 0.0:
        tier = "recent"
    elif seq_t is not None and f15 is not None:
        tier = "founder" if f15 >= seq_t else "none"
    elif f_tot >= ROH_FOUNDER_F_THRESHOLD:
        tier = "founder"
    else:
        tier = "none"

    rec, rationale = ROH_PANEL_TIERS[tier]
    base.update({
        "available": True,
        "valuation": roh_panel_value(tier),
        "tier": tier,
        "recommendation": rec,
        "rationale": rationale,
        "f_roh": round(f_tot, 5),
        "f_roh_long": round(f_long, 5),
        "n_long_runs": n_long,
        **({"f_roh_ge_1_5mb": round(f15, 5), "founder_threshold": seq_t,
            "founder_basis": ("sequence input: F_ROH of runs of at least 1.5 Mb against the 90th percentile of 404 outbred 1000 Genomes "
                              "EUR genomes scored on the same path (data/provenance/roh_founder_calibration_1kg_eur.json); calibrated on "
                              "European genomes only")} if seq_t is not None and f15 is not None else {}),
        "decision": "Whether to buy an expanded / ancestry-matched carrier "
                    "panel rather than a minimal one.",
        "src": ("Kirin et al. 2010 PLoS ONE 5:e13996 (long ROH tracks recent "
                "pedigree relatedness); ACMG/ACOG expanded carrier-screening "
                "guidance (panel composition and ancestry matching)"),
    })
    return base


def _match_pgx(label: str) -> str:
    """Map a free-text PGx finding onto a PGX_CEA gene-drug pair.

    DELEGATED, because the version here normalized the KEY and not the
    LABEL. It stripped the asterisk from ``HLA-B*57:01`` and then
    searched for ``hla-b57:01`` inside ``hla-b*57:01 positive``, which
    never matched; and ``TPMT-NUDT15`` is a compound key no single gene
    token equals. So a finding labeled with its genotype -- the normal
    form in a pharmacogenomic report -- silently took generic
    parameters, while a drug-labeled one resolved correctly. Aliases
    are now declared per key instead of derived from it.
    """
    from econ.pathways.pgx.pgx_cea_resolution import match
    return match(label)


_PREDICTED_VARIANT_CAP = 40
"""How many predicted variants the economics will look at.

Was 8, applied to one of the two damaging buckets, with the remainder dropped
without trace. A cap is right — a genome can carry hundreds of predictions and
the report cannot be a list of them — but the count that did not fit has to be
stated, which is what `_n_pred_total` carries to the aggregate row below.
"""

_PREDICTED_REPORT_CAP = 8
"""How many unanchored predictions get their own row before they are summarized."""


def _gene_to_econ(gene: str) -> tuple[str, float, float, float]:
    """(coi_key, penetrance, RRR, QALY decrement) for a gene.

    Reads :mod:`econ.gene_anchors`, the single gene→economics source, and takes
    the QALY decrement from the parameter registry via ``coi_key`` rather than
    from a per-gene literal. The literal that used to live here disagreed with
    the one in ``ACMG_GENE_ECONOMICS`` on every shared gene, because
    ``qaly_gain`` there had no stated contract and each consumer applied a
    different weighting to it.

    Returns ``("", 0.0, 0.0, 0.0)`` for a gene with no defensible anchor. That
    is a real answer: the caller must report the finding and withhold the
    value. It is deliberately NOT the old ``("Pathogenic", 0.30, 0.35, 0.8)``
    fallback, which priced every unmapped gene off one generic bucket and was
    how nine unrelated findings came to report the same averted cost.
    """
    a = _ga.anchor_for(gene)
    if a is None:
        return ("", 0.0, 0.0, 0.0)
    return (a["coi_key"], a["penetrance"], a["rrr"],
            float(_qaly_decrement_for(a["coi_key"])))


# `_BASELINE_PARAM_FOR_COI` and `_RRR_PARAM_FOR_COI` (condition anchor -> registry parameter) are defined in the engine
# (`econ/methods/engine.py`), which reads them too and must not import this module. These names are the same dicts: a test or a
# caller that changes one changes both.
_BASELINE_PARAM_FOR_COI = _ee.BASELINE_PARAM_FOR_COI
_RRR_PARAM_FOR_COI = _ee.RRR_PARAM_FOR_COI


def _baseline_for_condition(coi_key: str) -> float:
    """Measured baseline risk for a condition, or 0.0 when none is known."""
    key = _BASELINE_PARAM_FOR_COI.get(coi_key)
    return float(_econ_params.value(key)) if key else 0.0


def _rrr_for_condition(coi_key: str) -> float:
    """Measured effect of acting on this condition, or 0.0 when none is known.

    0.0 is falsy so the caller falls through to `actionable_rrr` with an `or`,
    and the fall-through is recorded on the pathway as `rrr_basis` rather than
    left invisible — the same contract `_gene_penetrance` uses.
    """
    key = _RRR_PARAM_FOR_COI.get(coi_key)
    return float(_econ_params.value(key)) if key else 0.0


def _qaly_decrement_for(coi_key: str) -> float:
    """Registry QALY decrement for a condition anchor, via COI_KEY_TO_PARAM."""
    entry = _ee.COI_KEY_TO_PARAM.get(coi_key)
    return float(_econ_params.value(entry[1])) if entry else 0.0


# ── per-finding NMB ───────────────────────────────────────────────────────────

# The fields a costed pathway must carry ITSELF. Anything missing here used to
# fall to a module-level default inside _finding_nmb, and the consequence was not
# a slightly-wrong number but an identical one: every finding that arrived
# incomplete took the same p_event, the same rrr and the same generic
# "Pathogenic" anchor, so nine findings from two different curated tables all
# reported exactly $2,579 of averted cost. The curated path valued those same
# variants at $239,149, $212,739 and $183,022 — two orders of magnitude apart,
# for the same variants, because their identity did not survive the call.
#
# Defaults are what made that invisible. One wrong finding is conspicuous; nine
# findings agreeing to the dollar looks like a working model.
#
# `intervention` WAS NOT ON EITHER LIST (PGX_TREE_SILENT_PARAMETER_DEFAULTS,
# 2026-10-21), so `_finding_nmb` priced a pathway without one at $100 (pgx) or
# $500 (coi) and the dict looked complete. Every producer in `_collect` sets it
# from the registry, so nothing changes today; a pathway that arrives without
# one is now reported unvaluable like any other incomplete pathway.
_REQUIRED_COI_FIELDS = ("p_event", "rrr", "qaly", "coi_key", "intervention")
_REQUIRED_PGX_FIELDS = ("pgx_key", "intervention")


def missing_pathway_fields(f: dict) -> list[str]:
    """Which required fields this pathway dict does not carry on its own.

    Checked at the boundary rather than inside the arithmetic so an incomplete
    pathway is reported as unvaluable instead of being priced off a constant.
    """
    required = (_REQUIRED_PGX_FIELDS if f.get("kind") == "pgx"
                else _REQUIRED_COI_FIELDS)
    gaps = [k for k in required if f.get(k) in (None, "")]
    # A key that is not a row of PGX_CEA used to fall to the generic row
    # without a word (`PGX_CEA.get(key, PGX_CEA["PGx-generic"])`). The generic
    # row is still a declared key, chosen by name; an unknown one is a gap.
    if (f.get("kind") == "pgx" and "pgx_key" not in gaps
            and f["pgx_key"] not in PGX_CEA):
        gaps.append(f"pgx_key ({f['pgx_key']!r} is not a row of PGX_CEA)")
    return gaps


def _finding_nmb(f: dict, wtp: float, rate: float, rng=None,
                 registry_draw: dict | None = None,
                 ) -> tuple[float, float, float, float]:
    """Return (nmb, dcost_averted, dqaly, intervention_cost) for one finding.

    Three ways to price a pathway:

      * neither ``rng`` nor ``registry_draw``: point estimates.
      * ``rng``: the legacy PSA, whose spreads ``_beta``/``_gamma``
        manufacture from ``_CONFIDENCE_CONC``. Nothing sources that constant,
        so a figure computed over these spreads is conditional on it.
      * ``registry_draw``: values resolved against ``econ.params`` by
        ``econ.voi_priors``, which supplies only quantities whose intervals
        carry a citation and leaves the rest at their point estimates. This
        is the route ``analyze_evpi`` and ``analyze_evppi`` take. It takes
        precedence over ``rng`` so the two spreads can never be mixed into
        one number.

    Raises ``ValueError`` if the pathway is missing a field it must supply
    itself. Callers route incomplete pathways to ``unvalued_findings`` before
    reaching here; this assertion exists so a future code path cannot reintroduce
    silent defaulting by constructing a pathway dict some other way.
    """
    if _missing := missing_pathway_fields(f):
        raise ValueError(
            f"pathway {f.get('label', '?')!r} reached _finding_nmb without "
            f"{', '.join(_missing)}; pricing it would substitute a constant for "
            f"its own economics, which is how nine unrelated findings once "
            f"reported the same averted cost. Route it to unvalued_findings "
            f"instead.")
    disc = _annuity_pv(f.get("horizon", 20), rate) / max(1e-9,
                                                          f.get("horizon", 20)) \
        if f.get("horizon") else 1.0
    _mcf = _econ_params.value("marginal_cost_fraction")     # the registry's, at call time (A2)
    haircut = f.get("haircut", 1.0)
    conf = f.get("confidence", "moderate")

    if f["kind"] == "pgx":
        c = PGX_CEA[f["pgx_key"]]
        p_rx, p_adr, rrr = c["p_rx"], c["p_adr"], c["rrr"]
        adr_cost, qaly = c["adr_cost"], c["qaly"]
        if registry_draw is not None:
            # PGX_CEA carries point estimates and a source string but no
            # intervals, and no registry parameter is mapped to its
            # quantities -- so there is nothing licensed to draw and every
            # value is held. `voi_priors.resolve` records each refusal and
            # marks the pathway SCENARIO_ONLY, so this silence is reported
            # rather than mistaken for a pathway that carries no risk.
            pass
        elif rng is not None:
            p_adr = _beta(rng, p_adr, confidence="high")
            rrr = _beta(rng, rrr, confidence="high")
            adr_cost = _gamma(rng, adr_cost)
        exp_events = p_rx * p_adr * rrr
        # DISCOUNTING AND THE MARGINAL-COST FRACTION APPLY HERE TOO. Both
        # were omitted on this branch and applied on the COI branch four
        # lines below, inside one sum. `disc` was computed for both and used
        # by only one, so the asymmetry was an oversight rather than a
        # judgment: an averted adverse drug reaction is a future event whose
        # avoided cost is marginal, exactly as an averted disease case is.
        #
        # Both omissions ran the same way, so PGx value was inflated relative
        # to COI value and the pathway MIX in the canonical total was
        # distorted -- not just its level.
        dcost = exp_events * adr_cost * _mcf * disc
        dqaly = exp_events * qaly * disc
        interv = f["intervention"] * p_rx
    else:
        coi = COI.get(f.get("coi_key"), COI["Pathogenic"])["cost"]
        p, rrr, qaly = f.get("p_event", 0.2), f.get("rrr", 0.3), f.get("qaly", 0.5)
        if registry_draw is not None:
            p = registry_draw.get("p_event", p)
            rrr = registry_draw.get("rrr", rrr)
            qaly = registry_draw.get("qaly", qaly)
            coi = registry_draw.get("coi", coi)
        elif rng is not None:
            p = _beta(rng, p, confidence=conf)
            rrr = _beta(rng, rrr, confidence=conf)
            coi = _gamma(rng, coi)
        dcost = p * rrr * coi * _mcf * disc
        dqaly = p * rrr * qaly * disc
        interv = f["intervention"]

    dcost *= haircut
    dqaly *= haircut
    if f.get("econ_inert"):
        # A refused finding stays on the report and contributes nothing.
        # Zeroing only the benefit is the asymmetry that produced a row
        # reading "$500 cost, $0 value" -- a pure negative that looks like
        # a finding. The intervention cost is not ours to charge for an
        # action we are declining to recommend.
        return 0.0, 0.0, 0.0, 0.0
    nmb = dqaly * wtp + dcost - interv
    return nmb, dcost, dqaly, interv


HYPOTHETICAL_LABEL = "Hypothetical, based on assumptions"


def hypothetical_terms(f: dict, wtp: float, rate: float) -> dict | None:
    """What a REFUSED row would be worth on the model's own assumptions (project, 2026-10-21).

    His words: "not able to monetize and then a separate category that's able to say yes, this is what it hypothetically could've
    been based on assumptions in the calculation". It is the SAME point-estimate calculation `_finding_nmb` runs, with the SAME inputs,
    minus only the final step that zeroes a refused row. Nothing new is assumed here; every input it used is listed, and the ones
    that fell back to a generic default are named.

    It is never this genome's value, never in any total, never in the pooled model, and always shown with the reason the row was
    refused (a guideline that says the genotype does not change care, a missing source, a duplicate ...). A row whose refusal means
    the figure would count something twice has no hypothetical value: that is a structural refusal, not an assumption."""
    if not f.get("econ_inert"):
        return None
    why = str(f.get("refusal_reason") or economic_refusal(f) or "")
    if "twice" in why.lower() or "double" in why.lower() or "already valued" in why.lower():
        return None
    try:
        nmb, dcost, dqaly, interv = _finding_nmb({**f, "econ_inert": False}, wtp, rate)
    except (ValueError, KeyError, TypeError):
        return None
    if dqaly == 0 and dcost == 0:
        return None            # the inputs carry no effect at all: the only "figure" would be the cost of acting, which says nothing
    if f.get("kind") == "pgx":
        key = f.get("pgx_key")
        c = PGX_CEA[key]
        inputs = [("chance of being prescribed the drug", c["p_rx"]), ("chance of the adverse reaction", c["p_adr"]),
                  ("relative risk reduction from acting on the genotype", c["rrr"]), ("cost of the reaction (USD)", c["adr_cost"]),
                  ("QALYs lost per reaction", c["qaly"]), ("cost of acting (USD, per prescription)", f["intervention"])]
        source = str(c.get("src") or "")
        defaults = [] if key in PGX_CEA else ["generic pharmacogenomic pathway inputs (no drug-specific source)"]
    else:
        key = f.get("coi_key")
        coi = COI.get(key, COI["Pathogenic"])
        inputs = [("chance of the event", f.get("p_event", 0.2)), ("relative risk reduction from acting", f.get("rrr", 0.3)),
                  ("QALYs lost per event", f.get("qaly", 0.5)), ("cost of the condition (USD)", coi["cost"]),
                  ("cost of acting (USD)", f["intervention"]), ("horizon (years)", f.get("horizon"))]
        source = str(coi.get("src") or "")
        defaults = [n for n, k in (("chance of the event", "p_event"), ("relative risk reduction", "rrr"),
                                   ("QALYs lost per event", "qaly"), ("cost of acting", "intervention")) if k not in f]
        if key not in COI:
            defaults.append("cost of the condition (generic pathogenic default)")
    return {"label": HYPOTHETICAL_LABEL, "nmb": round(nmb, 2), "dcost_averted": round(dcost, 2), "dqaly": round(dqaly, 5),
            "intervention": round(interv, 2), "wtp": wtp,
            "inputs": [{"name": n, "value": v} for n, v in inputs if v is not None],
            "defaults_used": defaults, "source": source, "why_not_counted": why}


_CONFIDENCE_CONC = {"high": 200.0, "moderate": 50.0, "low": 10.0}


def _beta(rng, mean: float, conc: float = 50.0, confidence: str = "") -> float:
    if confidence:
        conc = _CONFIDENCE_CONC.get(confidence, conc)
    mean = min(max(mean, 1e-3), 1 - 1e-3)
    a = mean * conc
    b = (1 - mean) * conc
    return float(rng.beta(a, b))


def _gamma(rng, mean: float, cv: float = 0.4) -> float:
    shape = 1.0 / (cv * cv)
    scale = mean / shape
    return float(rng.gamma(shape, scale))


# ── main ──────────────────────────────────────────────────────────────────────


def _lipid_panel_candidate(person: dict) -> dict:
    """Value of a first lipid panel, or the reason there is no number.

    EVSI is only defined for a measurement not yet observed, on a decision the
    result could change. Both halves gate: someone who already has a lipid
    panel has nothing to learn from another one, and someone with no blood
    pressure or kidney function on record cannot have their cardiovascular risk
    evaluated at all, so there is no decision for the panel to inform.

    Each refusal names which input is missing rather than collapsing to one
    "unavailable", because the two are fixed by different things -- one by a
    measurement the person already has, one by a measurement they do not.
    """
    from econ.pathways.cardio.lipid_evsi import evaluate, stratum_key

    def _blocked(status: str, blocker: str) -> dict:
        return {"test": "lipid panel (total cholesterol and HDL)",
                "evsi": None, "net_information_value": None,
                "probability_decision_changes": None,
                "economic_status": status, "blocker": blocker}

    if person.get("total_cholesterol") is not None or person.get("hdl") is not None:
        return _blocked(
            "MEASUREMENT_ALREADY_OBSERVED",
            "a lipid panel is already on record, so there is no unobserved "
            "result to value")
    _LABEL = {"age": "age", "sex": "sex",
              "sbp": "a blood-pressure reading",
              "egfr": "a kidney-function estimate"}
    missing = [k for k in ("age", "sex", "sbp", "egfr") if person.get(k) is None]
    if missing:
        # Human labels, not field names. A raw identifier in consumer prose is
        # the defect `test_econ_report` scans for, and it reads as jargon.
        return _blocked(
            "MISSING_CURRENT_INFORMATION",
            "cardiovascular risk cannot be evaluated without "
            + ", ".join(_LABEL[k] for k in missing)
            + ", so there is no decision this panel could change")
    # `stratum_key` returns None for TWO different reasons and the consumer
    # message must not confuse them. A chr1-22 callset carries no sex
    # chromosome, so QC reports sex as undeterminable rather than as male or
    # female -- and blaming that on age, when the age supplied is squarely
    # inside 30-79, sends a reader to fix the wrong input.
    _sex = str(person.get("sex") or "").strip().lower()
    if not (_sex.startswith("m") or _sex.startswith("f")):
        return _blocked(
            "MISSING_CURRENT_INFORMATION",
            "this input does not resolve sex to male or female, and both the "
            "lipid distribution and the risk model are sex-specific, so "
            "there is no population to draw a possible result from")
    if stratum_key(person["sex"], person["age"]) is None:
        return _blocked(
            "POPULATION_MISMATCH",
            "outside the age 30 to 79 range the risk model was fitted on")
    try:
        return evaluate(sex=person["sex"], age=person["age"],
                        sbp=person["sbp"], egfr=person["egfr"],
                        smoking=int(person.get("smoking") or 0),
                        diabetes=int(person.get("diabetes") or 0)).as_dict()
    except Exception as exc:                                  # pragma: no cover
        return _blocked("REFUSED_OR_ERROR", f"{type(exc).__name__}: {exc}")



def _decision_analysis(person: dict) -> dict:
    """Action value and information value per decision, never summed together.

    This layer already existed but was reachable only through
    `econ/report_payload.py`, which nothing in the pipeline calls. So the
    distinction it was built to enforce -- that an intervention's benefit and
    the value of having known to choose it are the same dollars seen twice --
    was not visible in any report a person actually receives.

    Subtotals come from `value_kind.by_kind`, which is internally additive by
    construction. `value_kind.total` is deliberately NOT used: it refuses a
    decision's own action and information value in one sum, which is correct
    and would simply raise here.
    """
    from econ.decisions.decision_registry import all_decisions
    from econ.qualification.value_kind import by_kind

    try:
        decisions = all_decisions(
            pgx_phenotypes=person.get("pgx_phenotypes") or {},
            currently_exposed=tuple(person.get("current_medications") or ()),
            sex=person.get("sex"),
            baseline_ferritin=person.get("ferritin"))
    except Exception as exc:                                  # pragma: no cover
        return {"available": False, "reason": f"{type(exc).__name__}: {exc}"}

    claims = [c for d in decisions for c in d.claims()]
    return {
        "available": True,
        "decisions": [d.as_dict() for d in decisions],
        "by_kind": by_kind(claims),
        "n_decisions": len(decisions),
        "n_priced": sum(1 for d in decisions if d.action_value is not None),
        "n_information_value_positive": sum(
            1 for d in decisions
            if d.valuation.joint_information_value not in (None, 0.0)),
        "additivity_note": (
            "Action value and information value for the same decision describe "
            "the same dollars: the benefit of acting, and the benefit of having "
            "known to act. They are shown side by side and never added."),
    }


#: The payload blocks derived from the ex-post value of information. Each is
#: stamped with `voi_state` (established, reason) at the end of the analysis.
VOI_DERIVED_BLOCKS = ("real_option", "risk_adjusted", "utility", "behavioral",
                      "welfare", "information_economics")


#: 1000 Genomes superpopulation -> `risk.genomic_statistics.PORTABILITY` key.
_SUPERPOP_TO_PORTABILITY = {"EUR": "european", "AFR": "african", "EAS": "east_asian",
                            "SAS": "south_asian", "AMR": "hispanic_latino"}


def portability_ancestry(ancestry_result: Mapping[str, object] | None) -> str | None:
    """The portability key for the ancestry section's PCA call, or None.

    None when no PCA call was made (the marker panel makes none by design), when the top two populations are too close
    to call (`ambiguous`), or when the population has no portability factor.
    """
    a = ancestry_result or {}
    if not a.get("available") or a.get("ambiguous") or a.get("ancestry_call_suppressed"):
        return None
    return _SUPERPOP_TO_PORTABILITY.get(str(a.get("primary_population") or "").upper())


def _triage_findings(findings: list[dict], _unvalued: list[dict]) -> tuple[list[dict], list[dict]]:
    """Split collected findings into the complete (priceable) ones and carrier candidates; record the rest unvalued."""
    # A pathway that cannot supply its own risk, effect and condition anchor is
    # reported, not priced. Previously these were priced off module defaults,
    # which is what collapsed unrelated findings onto one shared figure.
    _complete = []
    _carrier_candidates: list[dict] = []
    for f in findings:
        # THE EFFECT GATE HAD NO REACH INTO THIS SURFACE. It governs the
        # conditional model and the qualified surface; value-of-
        # information read `rrr` straight from the table, so a pathway
        # the gate had already refused still published a number here.
        # Routed to `_unvalued` rather than priced at zero: a zero says
        # "modeled and worth nothing", which is a different and
        # stronger claim than "its effect is not established", and the
        # totals would have summed it as real.
        if f.get("kind") == "pgx":
            from econ.pathways.pgx.pgx_cea_resolution import KEYS, priceable
            _ok, _why = priceable(f.get("pgx_key", ""))
            if not _ok:
                _rec = KEYS.get(f.get("pgx_key", ""))
                _detail = {
                    "EFFECT_REFUSED":
                        "the relative risk reduction it would be priced "
                        "on is not an established genotype-guided-"
                        "versus-usual-care effect",
                    "PATHWAY_UNREVIEWED":
                        "the effect registry has never reviewed this "
                        "pathway, and unreviewed is not supported",
                    "NO_PATHWAY":
                        "it is an averaged placeholder rather than a "
                        "pathway, so there is no specific claim to gate",
                    "PARAMETERS_UNSOURCED":
                        "its effect gate PASSES, but neither the event "
                        "cost nor the utility traces to a source that "
                        "states it -- and the two registries disagree "
                        "on them, which is the evidence that they do "
                        "not",
                    "EXPOSURE_UNSOURCED":
                        "its effect gate PASSES and its parameters trace "
                        "to sources, but the lifetime chance of being "
                        "prescribed the drug, which this surface "
                        "multiplies by, has no source",
                }.get(_why, _why)
                _unvalued.append({
                    "finding": f.get("label", "genetic finding"),
                    "category": f.get("source_category", "") or "pgx",
                    "reason": (
                        f"{_why}: {_detail}"
                        + (f" ({_rec.note.split('.')[0]})" if _rec
                           and _rec.note else "")
                        + ". Reported without a value rather than at "
                          "zero, which would read as modeled and "
                          "worth nothing."),
                    # A gate refusal is a decision, not an oversight, so
                    # it must not make the run report itself incomplete.
                    "intentional": True,
                    "effect_gate": _why,
                })
                continue
        gaps = missing_pathway_fields(f)
        if gaps:
            _unvalued.append({
                "finding": f.get("label", "genetic finding"),
                # the producer's own refusal (a guideline against
                # intervening), a decision rather than an oversight
                "producer_refusal": str(f.get("refusal_reason") or ""),
                "gene": str(f.get("gene") or ""),
                "producer_status": str(f.get("econ_status") or ""),
                "producer_actionability": str(f.get("actionability") or ""),
                "category": f.get("source_category", "") or "unmapped pathway",
                "reason": (
                    f"No standardized economic pathway: the finding reached the "
                    f"model without {', '.join(gaps)}. Valuing it would mean "
                    f"substituting a model-wide constant for its own "
                    f"epidemiology, which produces a figure that looks "
                    f"specific and is not. Reported without a value."),
                "intentional": False,
            })
            # ACTIONABLE FINDING, NO ECONOMIC ANCHOR (2026-09-26). A
            # pathogenic finding in a gene with no pooled disease anchor
            # (MYBPC3, KCNQ1, RYR1 ...) is not a carrier and not a dead end:
            # it reaches the modeled total, where a registered per-carrier
            # value or a clinical decision for its gene may price it, and is
            # otherwise listed in the monetization discovery queue. It never
            # enters a disease pool.
            if f.get("kind") == "coi" and f.get("gene"):
                _carrier_candidates.append(f)
            continue
        _complete.append(f)
    return _complete, _carrier_candidates


def _add_carrier_handovers(_carrier_candidates: list[dict], clinical_variants_result: Mapping[str, Any] | None,
                           person: dict | None) -> None:
    """Append the X-linked and registry-built carrier candidates that the modeled total prices or excludes."""
    # X-LINKED GENES WITH A REGISTERED PER-CARRIER MODEL (2026-10-01). The
    # ClinVar X-linked bucket never reaches the carrier machinery on its own
    # (no anchor, no pooled row). Where a CarrierValue is registered for the
    # gene, the hit is handed to the modeled total as a candidate, which
    # prices it for the sex and age it applies to and EXCLUDES it, with a
    # reason, otherwise. A heterozygous call in a male is not a candidate:
    # it is flagged discordant upstream and stays an unvalued row.
    for _xf in _xlinked_candidates(clinical_variants_result):
        _carrier_candidates.append(_xf)
    # REGISTRY-BUILT VALUES (2026-10-05): the same hand-over for a gene outside
    # the actionable bucket that a validated pediatric-registry slot covers.
    for _rf in _registry_candidates(clinical_variants_result, age=(person or {}).get("age")):
        _carrier_candidates.append(_rf)


def _prep_for_reference(fs, _pp_sex, _pp_age, *, report=None):
    """The rows the reference case may price, prepared for this person's sex, age and horizon; refusals go to `report`."""
    # ONE PREPARATION POINT FOR EVERY VALUE-OF-INFORMATION CONSUMER (audit
    # round 7, A1/A2/A3). The per-finding NMB table, its PSA, EVPI and EVPPI
    # read these rows raw while only the pooled block prepared them, so page
    # one ranked "PALB2 $33,951" for a man and for a woman of 80. Every
    # consumer below now reads rows prepared by econ.pool_inputs: men out of
    # breast/ovarian pools, nothing past the quoted age, risk converted to the
    # horizon from the observed age, priced over that horizon, cost of acting
    # inside the same window. A row that cannot be converted -- no verified
    # quote age, or no observed age -- is a lifetime risk that would be priced
    # as a ten-year risk; it is reported without a value here rather than
    # labeled and kept, because that is a wrong estimand, not a default.
    # The modeled total still receives the raw rows and prepares them with
    # the same function, labeling unconverted rows as research.
    from econ.methods.pool_inputs import prepare as _prepare_pool
    # The horizon is read at CALL time, so a sensitivity draw or tornado
    # arm that varies `horizon_years_personal` re-converts the risk
    # window and the window cost instead of changing only the discount
    # (audit round 8, residual: "the signature of the bug").
    _h = float(_econ_params.value("horizon_years_personal"))
    # The discount rate likewise: the module's DISCOUNT_RATE is read once, at
    # import, so the tornado's discount arms and the HEMA discount scenarios
    # (data/econ/uncertainty_register.json) discounted the pooled engine
    # at 0% or 5% while the window cost and a later protocol start were still
    # discounted here at the base 3%.
    _rate = float(_econ_params.value("discount_rate"))
    kept, excl, _unconv = _prepare_pool(fs, sex=_pp_sex, age=_pp_age,
                                        horizon=_h, rate=_rate)
    out = [r for r in kept if not r.get("pool_unconverted")]
    if report is not None:
        for e in excl:
            _w = e["reason"]
            report.append({
                "finding": e["label"], "category": "disease pool",
                "reason": (f"Not priced for this person: {_w}. Reported "
                           "without a value."),
                "intentional": True,
                "pool_refusal": (
                    "needs_observed_sex" if "no sex was observed" in _w
                    else "needs_observed_age" if "no age was observed" in _w
                    else "not_converted" if "no verified age window" in _w
                    else "no_protocol_in_window" if "protocol does not run" in _w
                    else "excluded")})
        for r in kept:
            if not r.get("pool_unconverted"):
                continue
            _no_age = r["pool_unconverted"] == "PERSON_AGE_NOT_OBSERVED"
            _no_sex = r["pool_unconverted"] == "PERSON_SEX_NOT_OBSERVED"
            report.append({
                "finding": str(r.get("label") or ""),
                "category": "disease pool",
                "reason": (
                    "Not priced for this person: a female-only risk and "
                    "no sex was observed. Reported without a value; the "
                    "modeled total carries it as research."
                    if _no_sex else
                    "Not converted to the model horizon: "
                    + ("the risk is quoted to an age and no age was "
                       "observed" if _no_age else
                       "the source quotes a lifetime risk with no "
                       "verified age window")
                    + ", so pricing it would treat a lifetime risk as a "
                      "ten-year risk and overstate the events reachable "
                      "in the window. Reported without a value; the "
                      "modeled total carries it as research."),
                "intentional": True,
                "pool_refusal": ("needs_observed_sex" if _no_sex
                                 else "needs_observed_age" if _no_age
                                 else "not_converted")})
    return out


def _priced_table_empty_reason(findings: list[dict], _unvalued: list[dict]) -> str:
    """Why the priced table is empty ("" when it is not): how many findings were reported without a value."""
    # NOTHING ARRIVED AND NOTHING SURVIVED ARE DIFFERENT FACTS. This
    # used to return `available: False` whenever the priced table came
    # out empty, which was fine while emptiness meant no input -- and
    # became wrong once the effect gate started refusing pathways,
    # because a run whose every finding was REFUSED then reported
    # itself as having found nothing, hiding the refusals it should
    # have been publishing. An empty table is a result: the totals
    # below resolve to the negative of the test cost, which is the
    # honest answer to "what was this worth" when no pathway supported
    # a monetizable benefit.
    _table_empty_reason = ""
    if not findings:
        _table_empty_reason = (
            f"{len(_unvalued)} finding(s) reported without a value"
            + (" -- every one refused by the effect gate"
               if all(u.get("effect_gate") for u in _unvalued) else ""))
    return _table_empty_reason


def _row_provenance(f: dict) -> dict:
    """A parametric row's provenance tier and its basis, resolved from the row's own signals by the one rule.

    THE TIER WAS NEVER CARRIED (A3, 2026-11-22). `_nmb_table` rebuilds each row from an explicit key list
    and had no `provenance_tier`, so every parametric finding reached the payload with an empty tier (3 of
    the 7 findings on the synthetic golden genome). `resolve_tier` never guesses: a refused row is
    `unresolved`, and a fallback or default on any basis the row records is an `assumption`.
    """
    from econ.qualification.finding_provenance import resolve_tier
    tier, basis = resolve_tier(
        source=str(f.get("source") or ""), pricing_path="voi_parametric",
        pgx_basis=str(f.get("pgx_basis") or ""),
        intervention_cost_basis=str(f.get("intervention_basis") or ""),
        not_valued_reason=str(f.get("refusal_reason") or ("refused upstream" if f.get("econ_inert") else "")),
        # the row's other bases: a default penetrance, effect or QALY makes it an assumption, never `derived`
        other_bases=tuple(str(f.get(k) or "") for k in ("penetrance_basis", "rrr_basis", "qaly_basis")))
    return {"provenance_tier": tier, "provenance_basis": basis}


def _nmb_table(findings: list[dict], wtp: float, rate: float) -> list[dict]:
    """The deterministic per-finding net-monetary-benefit table, sorted from the largest benefit down."""
    # Deterministic per-finding NMB table.
    nmb_rows = []
    for f in findings:
        nmb, dcost, dqaly, _iv = _finding_nmb(f, wtp, rate)
        nmb_rows.append({"label": f["label"],
                         # PROJECT, 2026-10-21: the refused row's figure on the model's own assumptions, kept apart (never summed)
                         "hypothetical": hypothetical_terms(f, wtp, rate),
                         "economic_pathway_id": f.get("economic_pathway_id", ""),
                         # THE REFUSAL TRAVELS WITH THE ROW. Rebuilt from an
                         # explicit key list, this table dropped it, and a
                         # refused finding's nmb of 0 then read downstream as
                         # a modeled zero.
                         "econ_inert": bool(f.get("econ_inert")),
                         "action": f.get("action", ""),
                         "action_caveat": f.get("action_caveat", ""),
                         "confidence": f["confidence"],
                         "gene": f.get("gene", ""),
                         "condition": f.get("condition", "") or f.get("coi_key", ""),
                         # The intervention THIS pathway was charged. The report
                         # took cost-to-act from a curated twin and showed $0
                         # when no twin existed, while the model had charged
                         # $500 — so a reader checking the arithmetic saw a
                         # benefit with no cost set against it.
                         "intervention_charged": round(_iv),
                         # Whether that figure is this gene's own cost of
                         # acting or the registered fallback. Without it a
                         # reader cannot tell a costed pathway from a default,
                         # and eleven findings sharing $500 looks like eleven
                         # estimates rather than one declared parameter.
                         "intervention_basis": f.get("intervention_basis", ""),
                         # Same reasoning one field up, for the benefit side.
                         # This row is rebuilt from an explicit key list, so a
                         # field added at the producer is silently dropped here
                         # unless it is named — which is exactly what happened
                         # to pgx_basis on its first outing.
                         "pgx_basis": f.get("pgx_basis", ""),
                         # THE TWO INPUTS THAT PRODUCE THE FIGURE. Every NMB on
                         # the page is baseline risk x effect size x value, and
                         # neither multiplicand was carried past this rebuild —
                         # so `event_probability` and `effect_size` arrived at
                         # the report as None on every finding of every report
                         # ever produced. The dollar figure was auditable only
                         # by rerunning the model, which is not an audit.
                         "p_event": f.get("p_event"),
                         "rrr": f.get("rrr"),
                         # WHICH TIER EACH MULTIPLICAND CAME FROM. Carrying the
                         # values without their basis lets a gene-specific
                         # penetrance and `baseline_event_probability` -- an
                         # assumption-tier default with no citation -- reach the
                         # reader as the same number with the same authority.
                         # `qaly_basis` likewise separates a finding's own
                         # curated per-event figure from the condition anchor.
                         "penetrance_basis": f.get("penetrance_basis", ""),
                         "rrr_basis": f.get("rrr_basis", ""),
                         "qaly_basis": f.get("qaly_basis", ""),
                         **_row_provenance(f),
                         "wgs_only": f["wgs_only"], "nmb": round(nmb),
                         # 5 dp, not 3. At a $100,000 threshold a QALY rounded
                         # to 0.001 carries +/- $50 of slack, and these findings
                         # gain ~0.001 QALYs each — so a reader recomputing NMB
                         # from the published payload could be 24% out on a
                         # $210 finding purely from serialization.
                         "dcost_averted": round(dcost), "dqaly": round(dqaly, 5)})
    nmb_rows.sort(key=lambda r: -r["nmb"])
    return nmb_rows


def _option_and_risk_framings(result: dict, test_cost: float, _age: float, _degraded: list) -> None:
    """Add the health-capital, real-option and risk-adjusted framings of the ex-post value to `result`."""
    # Grossman health-capital: why the same information is worth more when you're
    # younger (an efficiency gain compounds over remaining life-years).
    try:
        result["health_capital"] = analyze_health_capital(age=_age)
    except Exception as _e:
        result["health_capital"] = {"available": False}
        _degraded.append(("health_capital", repr(_e)))

    # Real options: test now vs defer, given falling prices and improving
    # interpretation — the classic option-to-wait, on a depreciating asset.
    try:
        result["real_option"] = analyze_real_option(
            voi_now=float(result.get("voi_expost_mean",
                                     result.get("voi_expost_point", 0.0))) + test_cost,
            test_cost=test_cost, age=_age)
    except Exception as _e:
        result["real_option"] = {"available": False}
        _degraded.append(("real_option", repr(_e)))

    # Risk-adjusted framings drawn from the PSA distribution.
    try:
        result["risk_adjusted"] = _risk_adjusted(result, test_cost)
    except Exception as _e:
        result["risk_adjusted"] = {"available": False}
        _degraded.append(("risk_adjusted", repr(_e)))


def _utility_markov_welfare_framings(result: dict, test_cost: float, wtp: float, _age: float,
                                     _degraded: list) -> None:
    """Add the expected-utility, Markov cohort, budget-impact, welfare and information-economics blocks to `result`."""
    # ── Expected utility / Arrow–Pratt: a risk-averse agent values variance
    #    reduction above the expected monetary value. ──
    try:
        _mean = float(result.get("voi_expost_mean", result.get("voi_expost_point", 0.0)))
        _sd = float((result.get("risk_adjusted") or {}).get("sd", 0.0))
        result["utility"] = analyze_utility(_mean, _sd)
    except Exception as _e:
        result["utility"] = {"available": False}
        _degraded.append(("utility", repr(_e)))

    # ── HEOR deliverables: Markov cohort CEA + payer budget impact ──
    try:
        from econ.methods import markov as _mk
        _mkr = _mk.markov_cost_effectiveness(start_age=_age, wtp=wtp)
        _mkr["validation"] = _mk.validate_markov(_mkr)
        result["markov"] = _mkr
        # this report's own test cost (the registry's price for the input type), never the function's default (L4-04)
        result["budget_impact"] = _mk.budget_impact(test_cost=test_cost)
    except Exception as _e:
        result["markov"] = {"available": False}
        _degraded.append(("markov", repr(_e)))
        result["budget_impact"] = {"available": False}
        _degraded.append(("budget_impact", repr(_e)))

    # ── Welfare comparison: local vs centralized analysis, conceding a capability
    #    premium to the centralized alternative so the result isn't assumed. ──
    try:
        result["welfare"] = analyze_welfare_comparison(
            voi=float(result.get("voi_expost_mean",
                                 result.get("voi_expost_point", 0.0))) + test_cost,
            test_cost=test_cost)
    except Exception as _e:
        result["welfare"] = {"available": False}
        _degraded.append(("welfare", repr(_e)))

    # ── Information economics: adverse selection, genetic discrimination, and why
    #    local-only analysis is an economic design choice. ──
    try:
        result["information_economics"] = analyze_insurance_economics(
            evpi=float((result.get("evpi") or {}).get("evpi", 0.0)),
            mean_value=float(result.get("voi_expost_mean",
                                        result.get("voi_expost_point", 0.0))))
    except Exception as _e:
        result["information_economics"] = {"available": False}
        _degraded.append(("information_economics", repr(_e)))


def _behavioral_longevity_penetrance(result: dict, findings: list[dict], test_cost: float, _age: float,
                                     _degraded: list) -> None:
    """Add the behavioral, longevity-sensitivity and penetrance-correction blocks to `result`."""
    # ── Behavioral: prospect theory + hyperbolic discounting explain the adoption
    #    gap between a positive-EV test and actual uptake. ──
    try:
        _m2 = float(result.get("voi_expost_mean", result.get("voi_expost_point", 0.0)))
        _sd2 = float((result.get("risk_adjusted") or {}).get("sd", 0.0))
        result["behavioral"] = analyze_behavioral(_m2, _sd2, test_cost)
    except Exception as _e:
        result["behavioral"] = {"available": False}
        _degraded.append(("behavioral", repr(_e)))

    # ── Longevity sensitivity: rising life expectancy raises realized genetic risk
    #    AND lengthens the payoff horizon, so it raises the value of information. ──
    try:
        from risk import genomic_statistics as _gstat
        result["longevity"] = _gstat.longevity_sensitivity(current_age=_age)
    except Exception as _e:
        result["longevity"] = {"available": False}
        _degraded.append(("longevity", repr(_e)))

    # ── Genomics-side rigor: show the ascertainment correction actually applied to a
    #    representative high-penetrance finding, so the bias is visible, not hidden. ──
    try:
        pen = [f for f in findings if f.get("coi_key") in
               ("BreastOvarian", "Colorectal") and f.get("p_event")]
        if pen:
            f0 = pen[0]
            # split() on an empty label yields [], so guard the index.
            _tokens = str(f0.get("label", "")).split()
            _gene = str(f0.get("gene") or (_tokens[0] if _tokens else ""))
            # THE LITERATURE FIGURE, NOT THE ROW'S `p_event`. `p_event` is already the resolved figure, and the card used to
            # correct it a second time (A18, review B4: "the economics page's penetrance card corrects twice")
            _lit = f0.get("penetrance_literature")
            if _lit is None:
                _lit = _gene_to_econ(_gene)[1] or float(f0.get("p_event", 0.5))
            _res = _pt.resolve(_gene, None, float(_lit))
            result["penetrance_correction"] = _penetrance_card(_res)
    except Exception as _e:
        _degraded.append(("penetrance_correction", repr(_e)))


def _genomic_corrections(result: dict, ancestry_result, genetic_age_result, person, _degraded: list):
    """Add the statistical correction chain to `result`; return the ancestry attribute it used, or None if unset."""
    _anc_attr = None
    # ── Statistical correction chain ──────────────────────────────────────
    # genomic_statistics implements three corrections that the README has always
    # listed as capabilities, and none of them had a production caller: the
    # Falconer liability-threshold conversion from percentile to absolute risk,
    # the ancestry-transferability decay of a EUR-derived score, and the
    # competing-mortality adjustment of a lifetime penetrance. Implemented,
    # tested, and never run — so the report claimed corrections it did not make.
    #
    # Every step in the chain moves the risk DOWN, which is why surfacing it is
    # the conservative direction rather than a new claim.
    try:
        from risk import genomic_statistics as _gstat
        from core.person_attribute import model_default as _pa_default
        from core.person_attribute import observed as _pa_observed
        _prs_pct, _prev = 0.90, 0.06
        _anc_attr = _pa_default(
            "ancestry", "european",
            "no ancestry was declared; this is the portability-correction "
            "default and is not a claim about this person's ancestry")
        # The ancestry section's PCA call, when it made one. This read
        # `economics_result["ancestry"]`, a key nothing writes, so the default
        # was used for everyone (found 2026-11-12).
        _anc_key = portability_ancestry(ancestry_result)
        if _anc_key:
            _anc_attr = _pa_observed(
                "ancestry", _anc_key,
                "the ancestry section's PCA estimate (its top population), "
                "used only to pick the portability factor")
        _anc = _anc_attr.value
        result["genomic_corrections"] = _gstat.summarise_genomic_corrections(
            prs_percentile=_prs_pct, prevalence=_prev,
            lifetime_penetrance=_econ_params.value("penetrance_brca2_population")
            if "penetrance_brca2_population" in _econ_params.PARAMS else 0.55,
            ancestry=_anc, current_age=_resolve_age(genetic_age_result, person=person).value)
        result["genomic_corrections"]["inputs"] = {
            "prs_percentile": _prs_pct, "prevalence": _prev, "ancestry": _anc,
            "ancestry_provenance": _anc_attr.provenance.value,
            "note": ("Illustrative inputs: a 90th-percentile score against a 6% "
                     "population prevalence. The chain shows how much each "
                     "correction moves a risk of that shape, not this person's "
                     "risk for a named disease."),
        }
    except Exception as _e:
        _degraded.append(("genomic_corrections", repr(_e)))
    return _anc_attr


def _engine_finding(f):
    """One prepared row as a pooled-engine Finding, the same constructor for the base case and every PSA draw."""
    # One constructor, used by the base case and by every PSA draw. These
    # were two copies of the same argument list, and the last time they
    # drifted the sampled parameters stayed pinned at their base values and
    # the model reported an interval far narrower than the real one.
    return _ee.Finding(
        label=f["label"], coi_key=f.get("coi_key", ""),
        p_event=float(f.get("p_event", 0.0) or 0.0),
        rrr=float(f.get("rrr", 0.0) or 0.0),
        haircut=_pool_haircut(f),
        intervention_cost=float(f.get("intervention", 0.0) or 0.0),
        confidence=f.get("confidence", "moderate"),
        source_category=f.get("source_category", ""),
        # Trial efficacy becomes real-world effectiveness here.
        adherence=_ee.adherence_for(f.get("coi_key", "")),
        # Only a QALY figure the source actually stated may
        # override the registry's per-condition anchor.
        qaly_override=(float(f["qaly"])
                       if f.get("qaly_explicit")
                       and f.get("qaly") is not None
                       else None))


def _engine_findings(fs):
    """The poolable rows of `fs` as pooled-engine Findings."""
    return [_engine_finding(f) for f in _poolable(fs)]


def _pooled_reference_case(findings: list[dict], wtp: float, test_cost: float):
    """Pool the prepared findings per condition and evaluate them: the source rows, engine findings, pools and result."""
    # PAIRED BY CONSTRUCTION. The frontier below zipped the engine findings
    # against `findings`, but `_engine_findings` filters to priceable ones — so the
    # Nth engine finding was not the Nth source finding and `wgs_only` was
    # read off the wrong record. It happened to line up while an unpriced
    # carrier padded the list, and stopped the moment that padding went.
    # ONE SET OF POOL INPUTS FOR EVERY ENGINE (audit rounds 6-7): the
    # rows were prepared once, above, for every consumer.
    _pool_rows = findings
    _src_findings = _poolable(_pool_rows)
    _ee_findings = _engine_findings(_pool_rows)
    _pools = _ee.pool_findings(_ee_findings)
    _pooled = _ee.evaluate_pools(_pools, wtp=wtp, test_cost=test_cost)
    _pooled["validation"] = _ee.validate_model(_pools, _pooled)
    _pooled["dual_perspective"] = _ee.dual_perspective(
        _pooled["cea"]["cost_averted"], _pooled["cea"]["incremental_qaly"],
        conditions=_pooled["conditions"], wtp=wtp)
    _pooled["impact_inventory"] = _ee.impact_inventory(_pooled["conditions"])
    return _src_findings, _ee_findings, _pools, _pooled


def _modeled_total_block(result: dict, _raw_findings, _carrier_candidates, economics_result,
                         clinical_variants_result, person, wtp: float, test_cost: float) -> None:
    """Build the modeled total of every finding into `result`, recording a failure on the block itself."""
    # THE MODELED TOTAL OF EVERY FINDING (project decision, 2026-09-24). A
    # separate figure beside the reference case, built by the same pooled
    # engine over a wider, reviewed set; see econ/modeled_total.py. It
    # reads the RAW complete rows and prepares them itself with the same
    # econ.pool_inputs.prepare the rows above went through, so a row the
    # reference case withholds as unconverted is there labeled research;
    # it never writes to `_pooled`.
    try:
        from econ.totals import modeled_total as _mt
        from econ.totals.health_economics import PGX_ECONOMICS as _PGX_ECON
        _mt_kwargs = dict(
            disease_rows=_raw_findings,
            carrier_candidates=_carrier_candidates,
            # HELD MODELS (decision D-006): candidates for the genes of registry models held out of the engine, read only by
            # modeled_total.held_rows, which shows each value beside its reason
            held_candidates=_registry_candidates(clinical_variants_result, age=(person or {}).get("age"),
                                                 values=_mt.HELD_VALUES),
            # recessive carriers (ClinVar carrier bucket): reproductive
            # decision information only, never priced
            # RC7 D-A-312: plus one copy in a gene with a recessive disorder whose dominant reading put it in another bucket
            # (BRCA2 and Fanconi anemia D1); listed for partner testing like any carrier, in no total
            reproductive_carriers=reproductive_carrier_genes(clinical_variants_result),
            fwe_rows=((economics_result or {})
                      .get("findings_with_economics") or []),
            pgx_table=_PGX_ECON, evidence_haircut=_evidence_haircut,
            wtp=wtp, test_cost=test_cost,
            # Observed only: a model default must not produce a
            # person-specific value (core.person_attribute's rule).
            sex=(person or {}).get("sex"),
            sex_context=(person or {}).get("sex_context"),
            pgx_called=(person or {}).get("pgx_called"),
            pgx_genotypes=(economics_result or {}).get("warfarin_genotypes"),
            # OBSERVED ONLY (--age or bloodwork via pipeline's person):
            # `_resolve_age(...).value` falls back to a model default of
            # 35, which must never price a person-specific value.
            age=(person or {}).get("age"),
            # ...and where it came from: a STATED ASSUMPTION makes every
            # age-dependent row research (econ.modeled_total.build).
            age_attribute=(person or {}).get("age_attribute"),
            # Stated at intake (--planned-drugs / --current-drugs).
            planned_drugs=(person or {}).get("planned_drugs"),
            current_drugs=(person or {}).get("current_drugs"),
            # MEASURED labs and stated facts only (genome x lab gates)
            labs=(person or {}).get("labs"))
        # THE PRODUCTION ROUTE, CAPTURED (release pass 3, 2026-09-28): with
        # GENOMELENS_DUMP_MT_INPUTS set to a directory, the exact rows this
        # call receives are written for regression tests that replay the
        # route cohort generation uses; laboratory values are never
        # written, only whether any were supplied
        import os as _os
        _dump = _os.environ.get("GENOMELENS_DUMP_MT_INPUTS")
        if _dump:
            import json as _json
            _os.makedirs(_dump, exist_ok=True)
            _sid = _os.environ.get("GENOMELENS_SAMPLE_ID") or "sample"
            _safe = {k: v for k, v in _mt_kwargs.items()
                     if k not in ("labs", "pgx_table", "evidence_haircut")}
            # whether any MEASURED value was supplied (the dict always
            # carries its keys; None where not drawn)
            _safe["labs_supplied"] = labs_measured(_mt_kwargs.get("labs"))
            # through the emission boundary, like every artifact: a
            # diagnostic capture of a declared public run's inputs
            from core import artifact_emission as _ae
            _ae.emit_json(_os.path.join(_dump, f"{_sid}.mt_inputs.json"), _safe,
                          indent=1, default=str,
                          writer_id="value_of_information.mt_inputs_capture",
                          artifact_kind=_ae.ArtifactKind.RUN_DIAGNOSTIC)
        result["modeled_total"] = _mt.build(pgx_table=_PGX_ECON,
                                            evidence_haircut=_evidence_haircut,
                                            **{k: v for k, v in _mt_kwargs.items()
                                               if k not in ("pgx_table", "evidence_haircut")})
        # THE GENOME'S SHARE, BESIDE EACH ROW'S VALUE (A18, review B4): `genomic_incremental_nmb` and the record behind it on every
        # priced row, from the usual-care registry and what the person stated at intake (`--already-known`). A failure here is
        # reported on the summary and never takes the modeled total with it.
        try:
            from econ.qualification import usual_care_attribution as _uca
            _uca.annotate(result["modeled_total"], (person or {}).get("already_known"))
        except Exception as _uc_e:
            result["modeled_total"]["usual_care"] = {"available": False, "error": f"{type(_uc_e).__name__}: {_uc_e}"}
    except Exception as _mt_e:   # reported on the payload, never silent
        result["modeled_total"] = {
            "available": False,
            "error": f"{type(_mt_e).__name__}: {_mt_e}"}


def _pool_rebuilder(economics_result, clinical_variants_result, novel_variants_result, _pp_sex, _pp_age):
    """A callable that recollects, prepares and re-pools the findings, so each PSA draw re-reads its parameters."""
    # Propagate the registry's documented uncertainty. Until this ran,
    # the distribution and range fields were documentation only and the
    # model reported a point estimate as if it were precise.
    # Rebuild the pools inside every draw. Baseline risk, effect size and
    # intervention cost are read when a Finding is constructed, so reusing
    # pools built from the base case would leave those parameters pinned
    # and report an interval far narrower than the real one.
    def _rebuild():
        _fs = _collect(economics_result, clinical_variants_result,
                       novel_variants_result, unvalued=None)
        return _ee.pool_findings(_engine_findings(_prep_for_reference(_fs, _pp_sex, _pp_age)))
    return _rebuild


def _decision_and_wgs_layers(_pooled: dict, _rebuild, _ee_findings, _src_findings, findings, _unvalued,
                             wgs_only_value, test_cost: float, wtp: float, _age: float, n_mc: int,
                             _hema_draws, _degraded: list) -> None:
    """Add the decision layer (with its efficiency frontier) and the prospective sequencing decision to the pool."""
    # Decision-analytic layer: what resolving each assumption would be
    # worth, where the conclusion flips, which strategy wins, what it does
    # to a budget, and whether it works the same across age and sex.
    try:
        from econ.methods import decision as _ed
        # Scale the two-level Monte Carlo to the caller's simulation
        # budget. EVPPI is inherently O(outer x inner); at full fidelity
        # it dominates the run, and callers that passed a small n_mc were
        # asking for a quick answer, not a slow one.
        _pooled["decision"] = _ed.analyze_decision_layer(
            _rebuild, tornado_rows=_pooled["tornado"],
            test_cost=test_cost, wtp=wtp, age=_age,
            fast=(n_mc < 1000), psa_draws=_hema_draws)
        # Build each arm from the findings that arm would actually
        # return, on the SAME net-cost basis as the CEA card above.
        #
        # This previously multiplied the chip result by 1.35 and 1.6 to
        # invent a WGS arm. Those two numbers decided which strategy the
        # report recommended, and they were typed here rather than
        # derived from anything — the precise defect this whole exercise
        # set out to remove. The costs were also gross rather than net,
        # so the frontier said the chip cost $2,100 while the card beside
        # it said the same strategy SAVED $6,440.
        def _arm(name, findings, test_cost_arm):
            pools = _ee.pool_findings(findings)
            if not pools:
                return None
            cea = _ee.evaluate_pools(pools, wtp=wtp,
                                     test_cost=test_cost_arm)["cea"]
            return {"name": name, "cost": float(cea["incremental_cost"]),
                    "qaly": float(cea["incremental_qaly"])}

        _all = _ee_findings
        _chip_only = [f for f, src in zip(_ee_findings, _src_findings,
                                          strict=True)
                      if not src.get("wgs_only")]
        _wgs_extra = len(_all) - len(_chip_only)
        _arms = [{"name": "No testing", "cost": 0.0, "qaly": 0.0}]
        _chip_arm = _arm("Genotyping chip", _chip_only, test_cost_for("chip"))
        if _chip_arm:
            _arms.append(_chip_arm)
        if _wgs_extra:
            _wgs_arm = _arm("Whole-genome sequencing", _all,
                            test_cost_for("wgs"))
            if _wgs_arm:
                _arms.append(_wgs_arm)
        _fr = _ed.efficiency_frontier(_arms, wtp=wtp)
        if not _wgs_extra:
            _fr["wgs_not_estimable"] = (
                "No whole-genome-only findings are present in this input, "
                "so a sequencing arm cannot be estimated from it — only "
                "asserted. It is left out rather than invented.")
        _pooled["decision"]["frontier"] = _fr
    except Exception as _de:
        _pooled["decision"] = {"available": False, "reason": repr(_de)}
        _degraded.append(("decision_layer", repr(_de)))

    # Is sequencing worth buying? The `marginal_chip_to_wgs` figure above
    # counts sequencing-only findings PRESENT IN THIS FILE, which for
    # array input is structurally zero and says nothing about whether
    # sequencing is worth buying. This answers that prospectively.
    try:
        # COUNT THE UNPRICED ONES TOO. This counted only `findings`, the
        # priced input list, so the genome-wide predicted variants - which
        # are exactly the findings an array cannot report - were invisible
        # to it. The observed column therefore returned 0 for every genome,
        # always: a constant presented as a measurement.
        _n_wgs = sum(1 for f in findings if f.get("wgs_only"))
        _n_wgs += sum(int(u.get("wgs_only_count", 1))
                      for u in _unvalued if u.get("wgs_only"))
        _pooled["wgs_decision"] = _ed.wgs_marginal_value(
            wgs_only_findings_value=wgs_only_value,
            n_wgs_only_findings=_n_wgs, wtp=wtp)
    except Exception as _we:
        _pooled["wgs_decision"] = {"available": False, "reason": repr(_we)}
        _degraded.append(("wgs_decision", repr(_we)))


def _pooled_summaries(_pooled: dict, _degraded: list) -> None:
    """Add the plain-language summary, assumption burden, declared assumptions and references to the pool."""
    # Plain-language layer. Everything above is defensible and unreadable
    # to anyone who has not done a health-economics course; a result
    # nobody can read is not a result.
    try:
        from econ.output import plain as _epl
        _pooled["plain"] = _epl.build_plain_summary(_pooled)
    except Exception as _pe2:
        _pooled["plain"] = {"available": False, "reason": repr(_pe2)}
        _degraded.append(("plain_summary", repr(_pe2)))

    _pooled["provenance"] = _econ_params.assumption_burden()
    _pooled["declared_assumptions"] = [
        {"key": p.key, "value": p.value, "units": p.units, "note": p.note}
        for p in _econ_params.assumptions()]
    _pooled["references"] = _econ_params.citation_list()


def _hema_uncertainty(_pooled: dict, result: dict, _pools, _rebuild, _draw_test_cost, _hema_draws,
                      test_cost: float, wtp: float, seed, input_type: str, _degraded: list) -> None:
    """Add the HEMA uncertainty outputs, computed from the pooled PSA's own draws, to the pool."""
    # HEMA UNCERTAINTY OUTPUTS (econ/hema.py), from the PSA's own draws:
    # expected net health benefit per person and per population, the
    # probability each option is best with the expected loss of choosing
    # it, EVPI on the same draws, stability, the probabilistic mean beside
    # the deterministic result, the PSA rerun inside each scenario, and
    # the uncertainty assessment. Additive: nothing above is changed, and
    # a failure here is recorded, never raised.
    try:
        from econ.methods import hema as _hema
        from econ.methods import uncertainty_register as _ureg
        if _pooled["available"] and _hema_draws:
            _reg = _ureg.load()
            _cea0 = _pooled.get("cea") or {}
            _det = {"incremental_cost": _cea0.get("incremental_cost_exact"),
                    "incremental_qaly": _cea0.get("incremental_qaly_exact"),
                    "inmb": _cea0.get("inmb_exact")}
            # Does the test cost enter incremental cost one-for-one? Probed,
            # not assumed: the zero-net-benefit price is exact only if so.
            _p0 = _ee.evaluate_pools(_pools, wtp=wtp, test_cost=float(test_cost))["cea"]
            _p1 = _ee.evaluate_pools(_pools, wtp=wtp, test_cost=float(test_cost) + 100.0)["cea"]
            _linear = (abs(float(_p1["incremental_cost_exact"]) - float(_p0["incremental_cost_exact"]) - 100.0) < 1e-6
                       and abs(float(_p1["incremental_qaly_exact"]) - float(_p0["incremental_qaly_exact"])) < 1e-12)
            _h = _hema.summarize(_hema_draws, wtp=wtp, deterministic=_det, test_cost_linear=_linear,
                                 reported_psa=_pooled.get("psa"))
            _scen = []
            _scen_draws = {}
            for _sc in _ureg.scenarios(_reg):
                with _econ_params.overridden(_sc["overrides"]):
                    _sr = _ee.run_psa(_pools, n=1500, test_cost=_draw_test_cost, wtp=wtp,
                                      rebuild=_rebuild, seed=seed, keep_draws=True)
                    _sd0 = _ee.evaluate_pools(_rebuild(), wtp=wtp, test_cost=float(test_cost))["cea"]
                _scen_draws[_sc["id"]] = _sr["_draws"]
                _scen.append({**{k: _sc[k] for k in ("id", "row", "title", "overrides")},
                              **_hema.scenario_summary(_sr["_draws"], wtp=wtp),
                              "deterministic_inmb": _sd0.get("inmb_exact")})
            _h["scenarios"] = _scen
            _h["model_average"] = _hema.model_average(_scen_draws, _reg.get("scenario_weights"), wtp=wtp)
            _rows = _ureg.complete(_reg, provenance=_pooled["provenance"],
                                   impact_inventory=_pooled.get("impact_inventory"))
            # The direction each scenario actually moved the result, measured
            # in this run rather than asserted in the register (HEMA 3.2).
            for _r in _rows:
                _obs = [s for s in _scen if s["row"] == _r["id"]]
                if _obs:
                    _r["observed"] = [{"scenario": s["id"], "title": s["title"],
                                       "change_in_mean_inmb": s["mean_inmb"] - _h["per_person"]["mean_inmb"],
                                       "option_changes": (s["option_with_highest_expected_net_benefit"]
                                                          != _h["per_person"]["option_with_highest_expected_net_benefit"])}
                                      for s in _obs]
            _h["register"] = _rows
            _h["outside_psa"] = _ureg.outside_psa(_rows)
            _h["reassessment_triggers"] = list(_reg.get("reassessment_triggers") or [])
            _h["positions"] = dict(_reg.get("positions") or {})
            _h["evpi_reconciliation"] = _evpi_reconciliation(_pooled, result)
            _tc_key = _TEST_COST_PARAM.get(input_type, _TEST_COST_PARAM["wgs"])
            _tcp = _econ_params.get(_tc_key)
            if _linear and _tcp.low is not None and _tcp.high is not None and _tcp.key not in {p.key for p in _econ_params.sampleable()}:
                _h["price_range"] = _hema.price_range(_hema_draws, wtp=wtp, param_key=_tc_key,
                                                      low=float(_tcp.low), high=float(_tcp.high))
            _h["cost_components"] = _hema.cost_components(_hema_draws)
            _correlation_bound(_h, _pools, _rebuild, _draw_test_cost, wtp, seed)
            _h["decision_menu"] = _hema.decision_menu(_h)
            _h["model_comparisons"] = _hema.model_comparisons()
            _h["minimum_reporting"] = _hema.minimum_reporting(_h)
            _h["cheers_voi"] = _hema.cheers_voi(_h)
            _h["text"] = _hema.text_strings(_h)
            _h["source"] = _hema.HEMA_SOURCE
            _pooled["hema"] = _h
        else:
            _pooled["hema"] = {"available": False,
                               "reason": _pooled.get("unavailable_reason") or "the pooled PSA did not run"}
    except Exception as _he:
        _pooled["hema"] = {"available": False, "reason": repr(_he)}
        _degraded.append(("hema_uncertainty", repr(_he)))


def _evpi_reconciliation(_pooled: dict, result: dict) -> dict:
    """Every EVPI a reader can see (the HEMA block's, the decision layer's and the per-finding one), with its basis."""
    _dev = (_pooled.get("decision") or {}).get("evpi") or {}
    _dpop = (_pooled.get("decision") or {}).get("population_evpi") or {}
    _pf = result.get("evpi") or {}
    # EVERY EVPI A READER CAN SEE, named with its value and basis
    # (HEMA 6.3: one account across pages). Three are computed:
    # this block's, the decision layer's and the per-finding one.
    return {
        "this_block": ("EVPI from the PSA's own draws, with the test cost charged in every iteration, so it "
                       "matches the PSA mean and the expected losses shown with it."),
        "decision_layer_evpi_per_person": _dev.get("evpi_per_person"),
        "decision_layer_iterations": _dev.get("n_iterations"),
        "decision_layer_population_evpi": _dpop.get("population_evpi"),
        "decision_layer_basis": (("the PSA's own draws, so it is this block's EVPI rounded to the dollar"
                                  if _dev.get("basis") == "psa_draws" else
                                  "an independent sample with the test cost held at its point value; it "
                                  "differs from this block by Monte Carlo noise and by that test-cost choice")),
        "decision_layer_where": ("the main report's value-of-information section, 'What is it worth to stop "
                                 "guessing?', in benchmark and synthetic-test runs; personal runs suppress "
                                 "that section"),
        "per_finding_evpi": _pf.get("evpi"),
        "per_finding_available": bool(_pf.get("available")),
        "per_finding_basis": _pf.get("evpi_spread_basis") or _pf.get("evpi_basis"),
        "per_finding_withheld_because": _pf.get("evpi_withheld_because"),
        "per_finding_where": ("the same section's 'Expected Value of Perfect Information' card, under the "
                              "same condition"),
        "why_they_differ": ("They answer different questions over different uncertainty: the per-finding EVPI "
                            "varies only quantities with a cited interval for each priced finding; the decision "
                            "layer and this block vary every sampled registry parameter in the pooled model."),
    }


def _correlation_bound(_h: dict, _pools, _rebuild, _draw_test_cost, wtp: float, seed) -> None:
    """Add the bound on how much correlation between parameters sharing a citation could move the PSA."""
    from econ.methods import hema as _hema
    from econ.methods import uncertainty_register as _ureg
    # CORRELATION BOUND (HEMA 4.4): the PSA draws every parameter
    # independently. Parameters that share a source citation are the
    # ones whose correlation could be estimated; coupling each such
    # group perfectly is the most that correlation could matter.
    # Common random numbers: both arms come from one uniform matrix.
    _groups = [g["parameters"] for g in _ureg.correlation_groups()]
    if _groups:
        _ind = _ee.run_psa_coupled(_pools, n=1500, seed=seed, test_cost=_draw_test_cost, wtp=wtp,
                                   rebuild=_rebuild, groups=None)
        _com = _ee.run_psa_coupled(_pools, n=1500, seed=seed, test_cost=_draw_test_cost, wtp=wtp,
                                   rebuild=_rebuild, groups=_groups)
        _h["correlation_bound"] = {
            "groups": _groups,
            "independent": _hema.scenario_summary(_ind, wtp=wtp),
            "comonotonic": _hema.scenario_summary(_com, wtp=wtp),
            "label": "a bound, not an estimate",
            "coupling_changes_nothing": (_ind["cost"] == _com["cost"] and _ind["qaly"] == _com["qaly"]),
            "basis": ("Each group of sampled parameters that share a source citation moves together perfectly in "
                      "the coupled arm and independently in the other, from one matrix of uniforms through each "
                      "parameter's fitted distribution. A shared citation is a proxy for possible joint estimation, "
                      "not evidence of it: the coupled arm is the most these groups could matter, not what they do. "
                      "The independent arm is a second sample of the PSA's distributions, so it differs from the main "
                      "PSA by Monte Carlo noise; the comparison that matters is between the two arms here."),
        }


#: The cohort re-estimate's two conversion literals. Neither has a stated basis
#: (docs/reference/models/reproductive-voi-wellness.md); they are named so the
#: label below states the values the run used.
_STRUCTURAL_INCIDENCE_DIVISOR = 25.0
_STRUCTURAL_COST_YEARS = 10.0

#: AN ILLUSTRATION, NOT A CHECK (review Q10, 2026-11-22). The cohort model runs
#: to age 100 with one utility decrement for every condition, so it answers a
#: lifetime question the pooled ten-year rows do not ask, and its disagreement
#: with them confirms or refutes nothing. It used to be labeled "the more
#: careful one". The same-decision comparison is the cross-validation (A7).
STRUCTURAL_ILLUSTRATION_TITLE = "Illustrative lifetime extrapolation (not the same decision)"


def _structural_inputs(rec: dict, pooled_horizon: float | None) -> list[str]:
    """The re-estimate's inputs in plain words, each read from the record it produced."""
    act = rec.get("act") or {}
    mort = rec.get("life_years_basis") or {}
    window = (f"{float(pooled_horizon):g}-year horizon" if isinstance(pooled_horizon, int | float)
              else "horizon")
    out = [f"Annual incidence: the pooled row's baseline risk over its {window}, divided by "
           f"{_STRUCTURAL_INCIDENCE_DIVISOR:g} (a literal with no stated basis).",
           f"Intervention cost: the pooled row's cost divided by {_STRUCTURAL_COST_YEARS:g}, charged every "
           f"year to everyone still well, for life."]
    if isinstance(rec.get("disutility_per_year"), int | float):
        out.append(f"QALY loss: {rec['disutility_per_year']:g} a year once diseased, the same for every "
                   f"condition, in place of the condition's own registered loss per case.")
    if mort.get("value") is not None:
        out.append(f"Excess mortality once diseased: {mort['value']:g} ({mort.get('tier') or 'untiered'}), "
                   f"a value in no registry." if not mort.get("evidence_qualified") else
                   f"Excess mortality once diseased: {mort['value']:g} ({mort.get('tier')}).")
    if isinstance(act.get("start_age"), int | float) and isinstance(act.get("n_cycles"), int):
        out.append(f"Horizon: yearly cycles from age {act['start_age']:g} to age "
                   f"{act['start_age'] + act['n_cycles']:g}, not the pooled {window}.")
    if act.get("integration_convention"):
        out.append(f"Within-cycle weights: {act['integration_convention']} (transcribed from darthtools "
                   f"gen_wcc; they sum to n - 2/3, not n, and are not validated).")
    return out


def _structural_reestimate(_pooled: dict, _age: float, wtp: float) -> None:
    """Add the illustrative lifetime extrapolation of the three conditions that dominate the pooled total."""
    # Cohort (Markov) runs for the conditions that dominate the total. They
    # are an illustration of event timing and competing mortality over a
    # lifetime, not a re-estimate of the pooled rows' own decision.
    _top = sorted(_pooled["conditions"],
                  key=lambda c: c.get("inmb", 0), reverse=True)[:3]
    _horizon = (_pooled.get("cea") or {}).get("horizon_years")
    _pooled["structural"] = []
    for c in _top:
        if c.get("condition") not in _ee.COI_KEY_TO_PARAM:
            continue
        rec = _ee.incremental_analysis(
            start_age=_age,
            annual_incidence=max(1e-4, float(c["baseline_risk"]) / _STRUCTURAL_INCIDENCE_DIVISOR),
            coi_key=c["condition"], rrr=float(c["combined_rrr"]),
            intervention_cost_annual=float(c["intervention_cost"]) / _STRUCTURAL_COST_YEARS,
            wtp=wtp)
        rec["illustration"] = True
        rec["title"] = STRUCTURAL_ILLUSTRATION_TITLE
        rec["inputs"] = _structural_inputs(rec, _horizon)
        _pooled["structural"].append(rec)


def _cascade_plain_text(_cascade_findings: list[dict], _n_cascade: int, _RELATIVES_TESTED_PER_POSITIVE_INDEX) -> str:
    """The plain-language sentence for the family cascade-testing proxy."""
    # Extract a representative label for the plain-language summary.
    # ClinVar labels are "GENE pathogenic (ClinVar)"; the first token
    # is the gene name. Economics-path labels vary, so fall back to
    # the full label.
    _first_label = _cascade_findings[0]["label"].split()[0]
    if _n_cascade == 1:
        _cascade_plain = (
            f"Your {_first_label} finding could inform testing for "
            f"relatives. In a measured cascade program about "
            f"{_RELATIVES_TESTED_PER_POSITIVE_INDEX} relatives per "
            f"variant-positive person actually got tested -- fewer "
            f"than the number who are eligible, because most never "
            f"present."
        )
    else:
        _others = _n_cascade - 1
        _other_word = "finding" if _others == 1 else "findings"
        _cascade_plain = (
            f"Your {_first_label} finding and {_others} other "
            f"monogenic {_other_word} could inform testing for "
            f"relatives -- about "
            f"{_RELATIVES_TESTED_PER_POSITIVE_INDEX} tested per "
            f"variant-positive person in a measured program, "
            f"each with a 50% chance of carrying the same variant."
        )
    return _cascade_plain


def _no_cascade_value(_RELATIVES_TESTED_PER_POSITIVE_INDEX) -> dict:
    """The cascade-testing block when no cascade-eligible finding was identified."""
    return {
        "n_cascade_findings": 0,
        # Renamed: it is an OBSERVED tested-relative rate
        # (PMID 28387827), not an assumed family size.
        "relatives_tested_per_positive_index":
            _RELATIVES_TESTED_PER_POSITIVE_INDEX,
        "relatives_source": "Kerr 2017, PMID 28387827",
        "cascade_multiplier": None,
        "total_cascade_value": 0,
        # Same disclaimers as the populated branch, so a consumer
        # reading `basis` gets a value on BOTH paths rather than a
        # KeyError on one. Here the 0 is a real zero -- no
        # cascade-eligible finding was identified -- which is a
        # different statement from the proxy being unavailable, and
        # `n_cascade_findings: 0` is what distinguishes them.
        "basis": "proband_nmb_scaled",
        "is_relative_arm_valuation": False,
        "additive_to_any_total": False,
        "relative_arm_status": (
            "UNRESOLVED. The relative-accruing arm is computed in "
            "econ/cascade_value.py, which declines to produce a "
            "figure while cascade uptake, P(actionable | carrier) "
            "and value per actionable relative remain unsourced."),
        "plain": ("No monogenic or carrier findings eligible for "
                  "cascade testing were identified."),
        "src": ("Hampel et al. 2016; Caswell-Jin et al. 2019 — "
                "cascade testing yields. Relative COUNT from Kerr "
                "2017 (PMID 28387827). The per-relative VALUE is "
                "not sourced; see relative_arm_status."),
    }


def _cascade_populated(_cascade_findings: list[dict], _n_cascade: int, nmb_rows: list[dict], wtp: float,
                       rate: float, _RELATIVES_TESTED_PER_POSITIVE_INDEX) -> dict:
    """The cascade-testing block for one or more cascade-eligible findings: the proband's value, scaled."""
    # Per-finding NMB for the cascade-eligible findings only.
    _nmb_by_label = {r["label"]: r["nmb"] for r in nmb_rows}
    _cascade_nmbs = [
        _nmb_by_label.get(f["label"], _finding_nmb(f, wtp, rate)[0])
        for f in _cascade_findings
    ]
    _individual_cascade_value = sum(_cascade_nmbs)
    _total_cascade_value = (
        _RELATIVES_TESTED_PER_POSITIVE_INDEX
        * _individual_cascade_value
    )
    _cascade_multiplier = (
        round(_total_cascade_value / _individual_cascade_value, 2)
        if _individual_cascade_value > 0 else None
    )

    _cascade_plain = _cascade_plain_text(_cascade_findings, _n_cascade,
                                         _RELATIVES_TESTED_PER_POSITIVE_INDEX)
    # The multiplier is n_relatives * p_relative by construction
    # (1.5 at default values); it is not a fitted parameter.
    return {
        "n_cascade_findings": _n_cascade,
        # Renamed: it is an OBSERVED tested-relative rate
        # (PMID 28387827), not an assumed family size.
        "relatives_tested_per_positive_index":
            _RELATIVES_TESTED_PER_POSITIVE_INDEX,
        "relatives_source": "Kerr 2017, PMID 28387827",
        "cascade_multiplier": _cascade_multiplier,
        "total_cascade_value": round(_total_cascade_value),
        # WHAT THIS NUMBER IS, STATED ON THE RECORD.
        #
        # It is the PROBAND's own NMB scaled by the tested-relative
        # rate. It is NOT a valuation of relatives' outcomes, and the
        # difference is not cosmetic: the proband's NMB embeds the
        # proband's intervention costs and the proband's event
        # probabilities, whereas a relative's value depends on their
        # cascade uptake, their P(actionable | carrier) and the value
        # per actionable relative -- all three of which
        # `econ/cascade_value.py` holds as UNSOURCED and refuses to
        # default.
        #
        # So this answers "what would 1.33 more people like the
        # proband be worth", which is a proxy for the relative arm
        # and not the arm itself. Labeled rather than deleted,
        # because a proxy a reader can identify is more useful than a
        # silence -- but it must never be added to anything.
        "basis": "proband_nmb_scaled",
        "is_relative_arm_valuation": False,
        "additive_to_any_total": False,
        "relative_arm_status": (
            "UNRESOLVED. The relative-accruing arm is computed in "
            "econ/cascade_value.py, which declines to produce a "
            "figure while cascade uptake, P(actionable | carrier) "
            "and value per actionable relative remain unsourced. "
            "This proxy does not close that gap."),
        "plain": _cascade_plain,
        "src": ("Hampel et al. 2016; Caswell-Jin et al. 2019 — "
                "cascade testing yields. Relative COUNT from Kerr "
                "2017 (PMID 28387827). The per-relative VALUE is "
                "not sourced; see relative_arm_status."),
    }


def _cascade_value(result: dict, findings: list[dict], nmb_rows: list[dict], wtp: float, rate: float,
                   _degraded: list) -> None:
    """Add the family cascade-testing proxy (the proband's value scaled by tested relatives) to `result`."""
    # ── Family cascade testing value ─────────────────────────────────────────
    # One pathogenic/monogenic finding implies a 50% probability for each
    # first-degree relative. The cascade testing literature (Hampel 2016,
    # Caswell-Jin 2019) shows family value at multiples of individual value.
    try:
        _CASCADE_COI_KEYS = {"BreastOvarian", "Colorectal", "Pathogenic"}
        # OBSERVED UPTAKE, NOT ASSUMED RELATIVES.
        #
        # This was `_n_relatives = 3` ("first-degree relatives assumed")
        # times `_p_relative = 0.5`, so cascade value came out at 1.5x the
        # proband's own NMB. Two separate errors.
        #
        # The count was invented, and `econ/cascade_value.py` REFUSES to
        # default the same quantity -- calling it "the link that makes every
        # cascade model look generous" -- so the two modules contradicted
        # each other on the one number that drives the arm.
        #
        # And multiplying by the inheritance probability answers "how many
        # relatives CARRY it". The economics need "how many get TESTED",
        # which is far smaller, because most relatives never present for
        # testing at all.
        #
        # Kerr 2017 (PMID 28387827) measured it in an FH cascade program:
        # 1.33 tested relatives per mutation-positive index case, and 0.31
        # per tested index case including negatives, against NICE's
        # projected 3.2. Cascade proceeds only from a positive index, so
        # 1.33 is the applicable figure -- and it is 2.4x smaller than the
        # 3.2 a guideline-based model would have used.
        #
        # No interval is attached: the source reports a program mean, not
        # a distribution, and inventing a range here would be the same class
        # of error as the constant it replaces.
        #
        # Independent corroboration that this arm must stay small: removing
        # cascade entirely moved a published population-HBOC ICER only
        # $87,700 -> $92,600 per QALY (PMID 33119106). Any parameterization
        # that makes FAMILY_CASCADE large is wrong on its face.
        _RELATIVES_TESTED_PER_POSITIVE_INDEX = 1.33  # PMID 28387827

        # A REFUSED ROW INFORMS NO RELATIVE. Counted by condition key alone,
        # the chip fixture's only "cascade finding" was PTPN22 -- refused on
        # identity -- and on the synthetic genome 11 of 12 were refused
        # carriers and susceptibility alleles, each cited as a reason to
        # test relatives.
        _cascade_findings = [
            f for f in findings
            if f.get("coi_key") in _CASCADE_COI_KEYS
            and not f.get("econ_inert")
        ]
        _n_cascade = len(_cascade_findings)

        if _n_cascade > 0:
            result["cascade_value"] = _cascade_populated(_cascade_findings, _n_cascade, nmb_rows, wtp, rate,
                                                         _RELATIVES_TESTED_PER_POSITIVE_INDEX)
        else:
            result["cascade_value"] = _no_cascade_value(_RELATIVES_TESTED_PER_POSITIVE_INDEX)
    except Exception as _ce:
        result["cascade_value"] = {"available": False, "reason": repr(_ce)}
        _degraded.append(("cascade_value", repr(_ce)))


def _employer_value(_pgx_count: int, findings: list[dict], nmb_rows: list[dict], total_expost: float,
                    test_cost: float) -> dict:
    """The employer and insurer framing of the engine's own total, both sides of it kept."""
    _mono_count = sum(1 for f in findings if f.get("coi_key") in {"BreastOvarian", "Colorectal", "Pathogenic"})
    # THE NUMBER SHOWN TO THE PARTY WHO PAYS MUST NOT BE THE MOST
    # FAVORABLE ONE COMPUTED. This previously summed max(nmb, 0),
    # so every pathway that COST money contributed zero, and it
    # omitted the test cost that the engine's own total subtracts.
    # Both errors pushed the same way, and the result was then
    # described to an employer as mapping to avoidable claims.
    # Consume the engine's total rather than recomputing it: a
    # second formula for one quantity is how the two drift.
    _gross_benefit = sum(r["nmb"] for r in nmb_rows if r["nmb"] > 0)
    _gross_cost = sum(r["nmb"] for r in nmb_rows if r["nmb"] < 0)
    _n_negative = sum(1 for r in nmb_rows if r["nmb"] < 0)
    # The part an employer could actually see in claims: averted
    # cost only, with the monetized health stripped out.
    _cost_component = sum(r["dcost_averted"] for r in nmb_rows) - test_cost
    _total_nmb = total_expost

    _employer_items = []
    if _pgx_count:
        _employer_items.append(
            f"{_pgx_count} pharmacogenomic finding(s) reduce adverse drug "
            f"reaction risk — fewer sick days and lower treatment costs."
        )
    if _mono_count:
        _employer_items.append(
            f"{_mono_count} monogenic finding(s) enable early surveillance — "
            f"catching disease at a stage where treatment costs a fraction "
            f"of late-stage care."
        )
    if _n_negative:
        _employer_items.append(
            f"{_n_negative} pathway(s) model a NET COST, totaling "
            f"${abs(_gross_cost):,.0f}. This is included in the figure "
            f"below rather than floored at zero."
        )
    if _total_nmb > 0:
        _employer_items.append(
            f"Modeled net monetary benefit: ${_total_nmb:,.0f} per employee "
            f"tested, net of the ${test_cost:,.0f} test. This is NOT "
            f"recoverable cash: it values health gained at the "
            f"willingness-to-pay threshold. Only the cost component "
            f"(${_cost_component:,.0f}, net of test) bears on claims."
        )
    else:
        _employer_items.append(
            f"Modeled net monetary benefit is ${_total_nmb:,.0f} per "
            f"employee tested — NEGATIVE once the ${test_cost:,.0f} test "
            f"is charged. Reported rather than suppressed."
        )
    return {
        "available": bool(_employer_items),
        "pgx_findings": _pgx_count,
        "monogenic_findings": _mono_count,
        "total_nmb": round(_total_nmb),
        # Both sides kept, so a one-sided total cannot reappear
        # without the components visibly disagreeing with it.
        "gross_benefit": round(_gross_benefit),
        "gross_cost": round(_gross_cost),
        "n_negative_pathways": _n_negative,
        "cost_component_net_of_test": round(_cost_component),
        "test_cost": test_cost,
        "equals_engine_total": True,
        "items": _employer_items,
        "plain": (" ".join(_employer_items) if _employer_items
                  else "No employer-relevant findings identified."),
    }


def _record_finding_routes(result: dict, _unvalued: list[dict]) -> None:
    """Record, on each unvalued finding and in the modeled total, the route that accounts for it."""
    # ONE RECORDED ROUTE FOR EVERY FINDING (2026-09-27). The parametric
    # pathway cannot price a finding that arrives without its own
    # epidemiology, but the modeled total values it by the decision it
    # changes or lists it with its reason, and a producer's refusal (a
    # guideline against intervening) is a decision. Each is recorded as the
    # finding's route; only a finding no surface accounts for stays an
    # oversight. The gate once failed on eight such findings (RYR1, KCNQ1,
    # TSC2, and five F5/F2 heterozygotes) that were all accounted for.
    _mtr = result.get("modeled_total") or {}
    _mt_excl = {str(e.get("label") or ""): e for e in _mtr.get("excluded") or ()}
    _refused = []

    def _against(u):
        # a guideline recommends AGAINST intervening at this genotype
        return ("not_actionable" in str(u.get("producer_status") or "").lower()
                or "against" in str(u.get("producer_actionability") or "").lower()
                or "against" in str(u.get("producer_refusal") or "").lower())
    for u in _unvalued:
        _lab = str(u.get("finding") or u.get("label") or "")
        if (_against(u) and _lab and _lab not in _mt_excl
                and "excluded" in _mtr):
            # THE REFUSAL IS A LEDGER ROW (audit 6b, 2026-09-27): F5/F2
            # heterozygotes were stated on the per-finding surface only
            _refused.append({
                "label": _lab, "genes": [u["gene"]] if u.get("gene") else [],
                "method": "ZERO_DECISION_DELTA",
                # the producer's own refusal sentence when it gave one; never
                # its internal status token
                "reason": ("valued at zero: a guideline recommends against "
                           "intervening at this genotype, so care does not "
                           "change"
                           + (f" ({u['producer_refusal']})"
                              if str(u.get("producer_refusal") or "").strip()
                              and "econ_" not in str(u.get("producer_refusal")) else ""))})
            _mt_excl[_lab] = _refused[-1]
        if u.get("intentional"):
            continue
        _e = _mt_excl.get(str(u.get("finding") or u.get("label") or ""))
        if _e is not None:
            from econ.qualification.monetization_state import classify_exclusion as _ce
            _st = _ce(_e).value
            u.update(intentional=True, route=_st,
                     reason=(f"Routed in the modeled total ({_st}): "
                             f"{_e.get('reason') or ''}").rstrip(": "))
        elif u.get("producer_refusal"):
            u.update(intentional=True, route="PRODUCER_REFUSAL",
                     reason=("Refused by its producer, a decision rather than "
                             "a gap: " + u["producer_refusal"]))
        elif ("not_actionable" in str(u.get("producer_status") or "").lower()
              or "against" in str(u.get("producer_actionability") or "").lower()):
            # the gateway's typed refusal (a guideline recommends against
            # intervening on this genotype: the F5/F2 heterozygote rows)
            u.update(intentional=True, route="PRODUCER_REFUSAL",
                     reason=("Refused by its producer, a decision rather than "
                             "a gap: not actionable at this genotype ("
                             + str(u["producer_status"]) + ")"))
    if _refused:
        from econ.qualification import monetization_state as _ms6b
        _mtr["excluded"] = list(_mtr.get("excluded") or ()) + _refused
        _inv = _ms6b.inventory(_mtr)
        _mtr["monetization"] = {k: v for k, v in _inv.items() if k != "rows"}
        _mtr["monetization"]["rows"] = _inv.get("rows")
        _mtr["assessment"] = _ms6b.assessment(_mtr, _inv)


def _stamp_voi_state(result: dict, _degraded: list) -> None:
    """Stamp each framing derived from the ex-post value with the value-of-information state it was derived under."""
    # ── THE STATE OF EVERY FRAMING DERIVED FROM THE EX-POST VOI ───────────────
    # `real_option`, `risk_adjusted`, `utility`, `behavioral`, `welfare` and
    # `information_economics` restate the ex-post value (and the test cost
    # against it) as option value, risk-adjusted value, utility, adoption,
    # welfare and insurance figures. With nothing priced they restate the test
    # cost against nothing, and a machine reader of the payload took them for
    # results: no artifact renders them (`build_voi_html` is gated on the
    # state), but the figures sat in the payload with no state beside them.
    # Each now carries the value-of-information state it was derived under, the
    # one `voi_state` states for every other consumer. Stated, not withheld:
    # these blocks are read by the AI prompt and the report builders.
    try:
        from econ.qualification.qualified_surface import voi_state as _voi_state
        _vs = _voi_state(result)
        for _k in VOI_DERIVED_BLOCKS:
            _blk = result.get(_k)
            if isinstance(_blk, dict) and _blk.get("available", True) is not False:
                _blk["voi_state"] = {"established": _vs["established"],
                                     "reason": _vs["reason"]}
    except Exception as _e:
        _degraded.append(("voi_derived_state", repr(_e)))


def _close_bookkeeping(result: dict, _degraded: list, _unvalued: list[dict], _table_empty_reason: str,
                       log) -> None:
    """Write the degraded components, unvalued findings and completeness flags to `result`, and log the failures."""
    # Surface any degradation rather than letting a failed sub-analysis disappear.
    result["degraded_components"] = [{"component": k, "error": e} for k, e in _degraded]
    # A finding dropped for an unrecognized category is a real gap in the model,
    # so it counts against fully_computed exactly as a crashed component does.
    result["unvalued_findings"] = _unvalued
    result["n_unvalued"] = len(_unvalued)
    # An intentional exclusion (documented in NOT_VALUED) is a modeling
    # decision, not an incomplete computation. Only genuinely unmapped
    # categories count against fully_computed.
    _oversights = [u for u in _unvalued if not u["intentional"]]
    result["n_unvalued_intentional"] = len(_unvalued) - len(_oversights)
    result["unmapped_categories"] = sorted({u["category"] for u in _oversights})
    # AN EMPTY PRICED TABLE IS REPORTED, NOT TREATED AS A FAILURE.
    # Routing it through `_degraded` would have made every all-refused
    # run look like a broken one, which inverts the meaning of a gate:
    # refusing to publish an unsupported number is the system working.
    result["priced_table_empty_reason"] = _table_empty_reason
    result["fully_computed"] = not _degraded and not _oversights
    if _degraded and log:
        for k, e in _degraded:
            log(f"  WARNING: value-of-information component '{k}' failed: {e}")
    if _oversights and log:
        log(f"  WARNING: {len(_oversights)} finding(s) dropped from the economic "
            f"model — unmapped category/categories: "
            f"{', '.join(result['unmapped_categories'])} "
            f"[{'; '.join(str(u.get('finding') or u.get('label') or '?') + ' status=' + str(u.get('producer_status')) + ' actionability=' + str(u.get('producer_actionability')) for u in _oversights)}]")


def _person_inputs(result: dict, _age_attr, _anc_attr) -> None:
    """Add the provenance of the person attributes (age, wealth, ancestry) that reach rendered pages."""
    # ── person-attribute provenance ─────────────────────────────────────────
    # WHAT THIS BLOCK IS FOR. Age, wealth and ancestry all reach rendered
    # pages. Each of them can be a value the MODEL chose rather than anything
    # the person supplied, and once separated from that fact they print
    # indistinguishably from an observation. Publishing them here, with
    # provenance attached, is what lets a renderer or a downstream artifact
    # refuse to state a default as a fact about someone.
    try:
        from core.person_attribute import model_default as _pa_md
        _wealth_attr = _pa_md(
            "wealth", float(WEALTH_REFERENCE),
            "reference wealth for the constant-relative-risk-aversion "
            "calculation; a modeling reference agent, not this person's "
            "wealth, and it does not enter net monetary benefit")
        result["person_inputs"] = {
            "age": _age_attr.as_dict(),
            "wealth": _wealth_attr.as_dict(),
            "ancestry": (_anc_attr.as_dict() if _anc_attr is not None
                         else {"value": None, "provenance": "unknown",
                               "is_observation": False, "note": ""}),
            "_note": ("Any entry whose is_observation is false was chosen by "
                      "the model and must not be displayed as an attribute of "
                      "the sequenced person."),
        }
    except (ImportError, AttributeError, TypeError, ValueError):
        result["person_inputs"] = {}


def analyze_value_of_information(economics_result: Mapping[str, Any] | None = None,
                                 clinical_variants_result: Mapping[str, Any] | None = None,
                                 novel_variants_result: dict | None = None,
                                 genetic_age_result: dict | None = None,
                                 roh_result: dict | None = None,
                                 ancestry_result: Mapping[str, object] | None = None,
                                 input_type: str = "chip",
                                 n_mc: int = 5000, seed: int | None = None,
                                 person: dict | None = None,
                                 log=None) -> VoiResult:
    """Price every actionable finding and answer what knowing this genome is worth, in expectation.

    Stage: the value-of-information step of the economics stage, run after the health-economics findings, the
    clinical and novel variant calls, the genetic-age estimate, ROH and ancestry are available.

    Inputs: `economics_result` (its `findings_with_economics`), `clinical_variants_result` (its ClinVar buckets),
    `novel_variants_result`, `genetic_age_result`, `roh_result` and `ancestry_result`; `input_type` ("chip" or
    "wgs") picks the test cost; `n_mc` sizes the per-finding PSA and `seed` seeds every draw (None means
    `DEFAULT_SEED`); `person` carries the observed sex, age, drugs and labs; `log` receives warnings.

    Output: a `VoiResult` (`econ/contracts.py`): the per-finding NMB table and ex-post totals in dollars, the PSA,
    the extended framings, the pooled reference case, the modeled total, cascade and employer views, the unvalued
    findings with their reasons, and `degraded_components` naming every sub-analysis that failed. With nothing to
    model it returns `available: False` with the candidate information and decision analysis only.
    """
    # Records any sub-analysis that failed, so a crashing extension degrades
    # VISIBLY instead of silently vanishing from the report. A silent
    # {"available": False} is exactly how the chip-input bug stayed hidden.
    _degraded: list[tuple[str, str]] = []

    # ── candidate information: what a measurement not yet taken would be worth
    candidate_information = [_lipid_panel_candidate(person or {})]
    # ── decision-level economics: what was decided, and what knowing changed
    decision_analysis = _decision_analysis(person or {})

    _unvalued: list[dict] = []
    findings = _collect(economics_result, clinical_variants_result,
                        novel_variants_result, unvalued=_unvalued)

    findings, _carrier_candidates = _triage_findings(findings, _unvalued)

    _add_carrier_handovers(_carrier_candidates, clinical_variants_result, person)

    _pp_sex, _pp_age = (person or {}).get("sex"), (person or {}).get("age")
    _pp_h = float(_econ_params.value("horizon_years_personal"))

    _raw_findings = findings
    findings = _prep_for_reference(findings, _pp_sex, _pp_age, report=_unvalued)

    if not findings and not _unvalued and not _carrier_candidates:
        # The candidate entry survives this path deliberately. What a lipid
        # panel would be worth does not depend on whether the genome produced
        # any findings -- a person with none still faces the same
        # cardiovascular decision, and dropping the entry here would have hidden
        # the only EVSI this engine can currently compute from exactly the
        # people most likely to see this branch.
        return {"available": False,
                "reason": "No economically-modellable findings yet "
                          "(add --bloodwork and/or a VCF for the full model).",
                "candidate_information": candidate_information,
                "decision_analysis": decision_analysis,
                "disclaimer": _DISCLAIMER}

    _table_empty_reason = _priced_table_empty_reason(findings, _unvalued)

    wtp = float(WTP["base"])
    rate = _discount_rate()
    test_cost = test_cost_for(input_type)

    nmb_rows = _nmb_table(findings, wtp, rate)

    total_expost = sum(r["nmb"] for r in nmb_rows) - test_cost
    wgs_only_value = sum(r["nmb"] for r in nmb_rows if r["wgs_only"])
    chip_value = sum(r["nmb"] for r in nmb_rows if not r["wgs_only"]) - test_cost_for("chip")

    # Undiscounted comparison (shows discounting actually bites).
    undisc = sum(_finding_nmb(f, wtp, 0.0)[0] for f in findings) - test_cost

    result = {
        "available": True,
        # Seed provenance. `requested_seed` is what the caller asked for (None
        # when the caller did not ask); `effective_seed` is what actually
        # initialized the draws. Recorded because a stochastic result that
        # cannot name its seed cannot be reproduced or shown to be stable.
        "requested_seed": seed,
        "effective_seed": DEFAULT_SEED if seed is None else seed,
        # What a measurement NOT yet taken would be worth. Distinct from every
        # other figure here, which prices information the person already holds.
        "candidate_information": candidate_information,
        "decision_analysis": decision_analysis,
        "input_type": input_type,
        "wtp_base": wtp, "wtp_range": (WTP["low"], WTP["high"]),
        "discount_rate": rate, "test_cost": test_cost,
        "n_findings": len(findings),
        "nmb_rows": nmb_rows,
        "voi_expost_point": round(total_expost),
        "voi_expost_undiscounted": round(undisc),
        "marginal_chip_to_wgs": round(wgs_only_value),
        "chip_value_point": round(chip_value),
        "price": _price_panel(),
        "methods": _methods(rate, wtp, test_cost, input_type),
        "disclaimer": _DISCLAIMER,
    }

    if _HAVE_NP:
        result.update(_psa(findings, test_cost, n_mc, seed))
    else:
        result["psa_available"] = False

    # ── Extended economic framings ───────────────────────────────────────────
    _age_attr = _resolve_age(genetic_age_result, person=person)
    _age = _age_attr.value
    _option_and_risk_framings(result, test_cost, _age, _degraded)

    # ── Decision-theoretic ceiling: EVPI (what ANY further research could be worth) ──
    try:
        result["evpi"] = analyze_evpi(findings, test_cost, seed=seed)
    except Exception as _e:
        result["evpi"] = {"available": False}
        _degraded.append(("evpi", repr(_e)))

    _utility_markov_welfare_framings(result, test_cost, wtp, _age, _degraded)

    # ── EVPPI: which single parameter is worth resolving (research prioritization) ──
    try:
        result["evppi"] = analyze_evppi(findings, seed=seed)
    except Exception as _e:
        result["evppi"] = {"available": False}
        _degraded.append(("evppi", repr(_e)))

    _behavioral_longevity_penetrance(result, findings, test_cost, _age, _degraded)
    _anc_attr = _genomic_corrections(result, ancestry_result, genetic_age_result, person, _degraded)

    # ROH -> carrier-panel prior. Deliberately qualitative: it names a decision
    # and a direction, contributes nothing to any dollar total, and is kept out
    # of the NMB table entirely so it cannot be mistaken for a valued finding.
    try:
        result["carrier_panel_prior"] = assess_carrier_panel_prior(roh_result)
    except Exception as _e:
        result["carrier_panel_prior"] = {"available": False, "monetized": False}
        _degraded.append(("carrier_panel_prior", repr(_e)))

    # ── Pooled cost-effectiveness (the double-counting correction) ────────
    # The NMB table above still treats every finding as its own line, which is
    # the right shape for EVPI/EVPPI — those ask which PARAMETER is worth
    # resolving. It is the wrong shape for "what is this genome worth", because
    # eight of the report's finding sources route onto the same cardiometabolic
    # anchor and summing them prevents the same heart attack eight times. The
    # pooled result below combines findings per condition on the risk scale and
    # charges one cost of illness, and reports the difference so the size of the
    # correction is visible rather than quietly banked.
    try:
        from econ.methods import engine as _ee
        _age = _resolve_age(genetic_age_result, person=person).value
        _src_findings, _ee_findings, _pools, _pooled = _pooled_reference_case(findings, wtp, test_cost)
        _modeled_total_block(result, _raw_findings, _carrier_candidates, economics_result,
                             clinical_variants_result, person, wtp, test_cost)
        # NO SECOND CHECKLIST HERE (A4, 2026-11-22): CHEERS 2022 is answered once, from the payload, by report/economic_cheers.py
        _rebuild = _pool_rebuilder(economics_result, clinical_variants_result, novel_variants_result,
                                   _pp_sex, _pp_age)

        # Callable, not scalar: resolved per draw, so whatever value is in force
        # is the one charged. Since 2026-10-14 the list prices are held fixed
        # in the PSA (HEMA 3.6.4), and a price scenario reaches the draws
        # through this call.
        _draw_test_cost = lambda: test_cost_for(input_type)
        if _pooled["available"]:
            _pooled["psa"] = _ee.run_psa(_pools, n=1500,
                                         test_cost=_draw_test_cost, wtp=wtp,
                                         rebuild=_rebuild, seed=seed,
                                         keep_draws=True)
            # The exact draws feed the HEMA outputs below and are not stored:
            # the PSA summary every consumer reads is unchanged.
            _hema_draws = _pooled["psa"].pop("_draws", None)
            _pooled["ceac"] = _ee.ceac(_pools, n=1500,
                                       test_cost=_draw_test_cost,
                                       rebuild=_rebuild, seed=seed)
            _pooled["tornado"] = _ee.tornado(_pools, test_cost=_draw_test_cost,
                                             wtp=wtp, rebuild=_rebuild)
        else:
            _hema_draws = None
            # AN EMPTY POOL IS NOT A RESULT. With every candidate row
            # refused, evaluate_pools still returns a CEA -- the test cost
            # with nothing set against it -- and sampling it would publish the
            # uncertainty of the test price as the strategy's ("cost-effective
            # in 0 of 1,500 simulations"). The benefit side is unestablished,
            # not zero, so there is no distribution to report.
            _pooled["unavailable_reason"] = NO_POOLED_FINDING
            _pooled["psa"] = {"available": False, "reason": NO_POOLED_FINDING}
            _pooled["ceac"] = []
            _pooled["tornado"] = []
        _decision_and_wgs_layers(_pooled, _rebuild, _ee_findings, _src_findings, findings, _unvalued,
                                 wgs_only_value, test_cost, wtp, _age, n_mc, _hema_draws, _degraded)
        _pooled_summaries(_pooled, _degraded)
        _hema_uncertainty(_pooled, result, _pools, _rebuild, _draw_test_cost, _hema_draws,
                          test_cost, wtp, seed, input_type, _degraded)
        _structural_reestimate(_pooled, _age, wtp)
        result["pooled_economics"] = _pooled
    except Exception as _e:
        result["pooled_economics"] = {"available": False, "reason": repr(_e)}
        _degraded.append(("pooled_economics", repr(_e)))

    _cascade_value(result, findings, nmb_rows, wtp, rate, _degraded)

    # ── Employer / insurer value proposition ────────────────────────────────
    # Reframes the individual economics as an employer-benefit or insurer-benefit
    # case: PGx reduces medication errors, monogenic findings enable early
    # intervention, and the total NMB maps to avoidable claims.
    try:
        _pgx_count = sum(1 for f in findings if _classify_category(f.get("category"), f.get("finding", ""))[0] == "pgx")
        result["employer_value"] = _employer_value(_pgx_count, findings, nmb_rows, total_expost, test_cost)
    except Exception as _ev:
        result["employer_value"] = {"available": False, "reason": repr(_ev)}
        _degraded.append(("employer_value", repr(_ev)))

    _record_finding_routes(result, _unvalued)
    _stamp_voi_state(result, _degraded)
    _close_bookkeeping(result, _degraded, _unvalued, _table_empty_reason, log)
    _person_inputs(result, _age_attr, _anc_attr)
    # WHAT THE PERSON SAYS THEY ALREADY KNOW (A18): the person's own statement, an observation and not a model choice; it makes the
    # genome's share of a matching finding a resolved zero (`usual_care_attribution`)
    _ak = [str(x) for x in ((person or {}).get("already_known") or ()) if str(x).strip()]
    if _ak and isinstance(result.get("person_inputs"), dict):
        result["person_inputs"]["already_known"] = {
            "value": _ak, "provenance": "stated_by_the_person_at_intake", "is_observation": True,
            "note": ("findings the person already knows: the genome adds nothing to knowing them, so its share of those rows is zero; "
                     "the rows' own values are unchanged")}

    return result


#: Horizon age used when the person supplied none. It is a modeling choice,
#: not a guess about anyone: every discounted quantity needs a horizon.
DEFAULT_HORIZON_AGE = 35.0


def _resolve_age(genetic_age_result: dict | None,
                 default: float = DEFAULT_HORIZON_AGE, *, person=None):
    """Age for the horizon, CARRYING WHERE IT CAME FROM.

    Returns a `PersonAttribute`, not a bare float. The float alone was the
    defect: age sets the horizon of every discounted quantity, so a defaulted
    age silently conditions every dollar in the report -- and having parted
    company with its provenance by the time it reached a renderer, it printed
    as "chronological 35" for a genome that never supplied an age.

    THE RUN'S OWN AGE FIRST (2026-09-27). `--age` never reached this
    function: it read only the aging module, so a run stating age 45 priced
    the modeled total at 45 while person_inputs said "no age was supplied
    ... 35". The pipeline's `person["age_attribute"]` (--age, --age-source or
    the bloodwork) now precedes everything, with its provenance intact.

    Callers that need the number use `.value`; callers that display it use
    `.display()`, which cannot render a default as a fact.
    """
    from core.person_attribute import (AttributeProvenance, PersonAttribute,
                                       model_default, observed)

    pa = (person or {}).get("age_attribute") or {}
    if isinstance(pa.get("value"), int | float) and 0 < float(pa["value"]) < 120:
        return PersonAttribute("age", float(pa["value"]),
                               AttributeProvenance(pa.get("provenance")
                                                   or "user_supplied"),
                               str(pa.get("note") or ""))
    g = genetic_age_result or {}
    for key in ("chronological_age", "chronological", "age_used", "age"):
        v = g.get(key)
        if isinstance(v, int | float) and 0 < float(v) < 120:
            return observed("age", float(v), f"resolved from the aging module ({key})")
    clinical = g.get("clinical") if isinstance(g.get("clinical"), dict) else {}
    v = clinical.get("age_used")
    if isinstance(v, int | float) and 0 < float(v) < 120:
        return observed("age", float(v), "resolved from clinical context")
    return model_default(
        "age", float(default),
        "no age was supplied by the genome, the aging module or --age; this "
        "is the modeling horizon, not an estimate of anyone's age")


def _risk_adjusted(result: dict, test_cost: float) -> dict:
    """Portfolio-style risk-adjusted summaries of the modeled value distribution.

    * **Return on investment** — modeled value per dollar of test cost.
    * **Sharpe-style ratio** — mean value per unit of its own standard deviation
      (a reward-to-variability ratio; here there is no risk-free asset, so it is a
      *relative* dispersion measure, not a true Sharpe ratio).
    * **Certainty equivalent** under CRRA/mean-variance risk aversion — what a
      risk-averse person would accept for sure instead of the uncertain payoff.
    """
    mean = float(result.get("voi_expost_mean", result.get("voi_expost_point", 0.0)))
    lo = float(result.get("voi_ci_low", mean))
    hi = float(result.get("voi_ci_high", mean))
    # Recover an approximate SD from the 95% interval (±1.96σ).
    sd = max(1e-9, (hi - lo) / 3.92)
    roi = (mean / test_cost) if test_cost else None
    sharpe = mean / sd if sd else None
    # Mean-variance certainty equivalent: CE = μ − (γ/2)·σ²/μ  (scaled, γ = 2).
    gamma = 2.0
    ce = mean - 0.5 * gamma * (sd ** 2) / max(abs(mean), 1.0)
    return {
        "available": True,
        "roi_multiple": round(roi, 1) if roi is not None else None,
        "sd": round(sd),
        "reward_to_variability": round(sharpe, 2) if sharpe is not None else None,
        "certainty_equivalent": round(ce),
        "risk_aversion_gamma": gamma,
        "note": ("Reward-to-variability is Sharpe-style but has no risk-free "
                 "benchmark, so it measures dispersion, not excess return. The "
                 "certainty equivalent uses a mean-variance approximation with "
                 "γ = 2 (moderate risk aversion)."),
    }


def _psa(findings: list[dict], test_cost: float, n: int, seed: int) -> dict:
    """Seeded Monte-Carlo PSA. Effects/costs are sampled per draw; λ is varied
    deterministically for the CEAC via NMB(λ) = NMB_base + ΔQALY·(λ − λ_base)."""
    seed = DEFAULT_SEED if seed is None else seed
    rng = np.random.default_rng(seed)
    base = float(WTP["base"])
    totals = np.zeros(n)     # NMB at λ_base, net of test cost
    dqalys = np.zeros(n)     # ΔQALY
    netcosts = np.zeros(n)   # incremental cost (intervention − averted); neg = saving
    # Shared cost-environment multiplier per draw: all findings within
    # one MC iteration share the same cost environment (if hospitalization
    # is expensive in draw k, it's expensive for all findings in draw k).
    cost_env = rng.lognormal(0.0, 0.15, n)
    for i in range(n):
        tot = dq = dc = iv = 0.0
        for f in findings:
            nmb, c, q, interv = _finding_nmb(f, base, _discount_rate(), rng=rng)
            c *= cost_env[i]
            interv *= cost_env[i]
            nmb = q * base + c - interv
            tot += nmb
            dq += q
            dc += c
            iv += interv
        totals[i] = tot - test_cost
        dqalys[i] = dq
        netcosts[i] = iv - dc
    lam_grid = list(wtp_grid([k / 10 for k in range(21)]))
    ceac = [{"lam": lam, "prob": float(np.mean(totals + dqalys * (lam - base) > 0))}
            for lam in lam_grid]
    step = max(1, n // 200)

    # Left-tail risk (financial-economics risk measures, applied to health value):
    # VaR_95 = the 5th-percentile outcome ("how bad could this reasonably go?");
    # CVaR_95 (expected shortfall) = the mean of everything AT OR BELOW that point
    # ("given it does go that badly, how bad on average?"). CVaR is coherent
    # (subadditive) where VaR alone is not — the standard reason risk management
    # prefers it for tail risk, and it directly quantifies the "left-tail risk"
    # this tool's own framing promises to address.
    var_95 = float(np.percentile(totals, 5))
    tail = totals[totals <= var_95]
    cvar_95 = float(np.mean(tail)) if tail.size else var_95

    return {
        "psa_available": True,
        "voi_expost_mean": round(float(np.mean(totals))),
        "voi_ci_low": round(float(np.percentile(totals, 2.5))),
        "voi_ci_high": round(float(np.percentile(totals, 97.5))),
        "prob_cost_effective": round(float(np.mean(totals > 0)), 3),
        "var_95": round(var_95),
        "cvar_95": round(cvar_95),
        "ceac": ceac,
        "ce_plane": [[round(float(netcosts[i])), round(float(dqalys[i]), 3)]
                     for i in range(0, n, step)],
        "tornado": _tornado(findings, test_cost),
    }


def _tornado(findings: list[dict], test_cost: float) -> list[dict]:
    """One-way sensitivity: swing WTP and discount rate to their extremes."""
    base = sum(_finding_nmb(f, float(WTP["base"]), _discount_rate())[0]
               for f in findings) - test_cost
    rows = []
    for name, lo_kw, hi_kw in [("WTP ($/QALY)", ("wtp", WTP["low"]), ("wtp", WTP["high"])),
                               ("Discount rate", ("rate", 0.05), ("rate", 0.0))]:
        def _tot(kind, val):
            w = val if kind == "wtp" else float(WTP["base"])
            r = val if kind == "rate" else _discount_rate()
            return sum(_finding_nmb(f, w, r)[0] for f in findings) - test_cost
        lo = _tot(*lo_kw)
        hi = _tot(*hi_kw)
        rows.append({"param": name, "low": round(lo), "high": round(hi),
                     "base": round(base), "swing": round(abs(hi - lo))})
    rows.sort(key=lambda r: -r["swing"])
    return rows


def analyze_health_capital(age: float = 35.0, horizon: int = 50,
                           informed_efficiency_gain: float | None = None) -> dict:
    """**Grossman (1972) health-capital model.**

    Health is a durable capital stock that depreciates with age and is replenished
    by investment. Genomic information doesn't add health directly — it raises the
    *marginal efficiency* of health investment (you spend effort on what actually
    matters for you). Two consequences fall out of the model, and both are reported:

      * **Value rises with remaining life-years** — an efficiency gain compounds over
        the years you have left, so the same information is worth more at 30 than 70.
      * **Depreciation accelerates with age** — δ(a) = δ₀·e^(g·(a−20)) — so the
        undiscounted health-capital stock is convex-decreasing in age.

    Returns the informed vs uninformed health-capital trajectories, the discounted
    lifetime difference in health-capital-years, and the implied age at which the
    stock crosses the morbidity floor.
    """
    d0 = GROSSMAN["delta_base"]
    g = GROSSMAN["delta_growth"]
    floor = GROSSMAN["h_floor"]
    eff = (GROSSMAN["efficiency_gain"] if informed_efficiency_gain is None
           else float(informed_efficiency_gain))

    def _delta(a: float) -> float:
        return d0 * math.exp(g * max(0.0, a - 20.0))

    uninformed, informed = [], []
    h_u = h_i = 1.0
    pv_gap = 0.0
    cross_u = cross_i = None
    for t in range(horizon + 1):
        a = age + t
        uninformed.append({"age": round(a, 1), "h": round(h_u, 4)})
        informed.append({"age": round(a, 1), "h": round(h_i, 4)})
        if cross_u is None and h_u <= floor:
            cross_u = a
        if cross_i is None and h_i <= floor:
            cross_i = a
        # discounted gap in health-capital-years (the "extra healthy stock" held)
        pv_gap += (h_i - h_u) / ((1.0 + _discount_rate()) ** t)
        d = _delta(a)
        # Gross investment is a roughly constant effort (I), which offsets less and
        # less as δ(a) accelerates — so the stock declines, slowly at first then
        # steeply. Informed investment buys (1+eff) more health per unit of effort.
        invest = 0.012
        h_u = max(0.0, h_u * (1.0 - d) + invest)
        h_i = max(0.0, h_i * (1.0 - d) + invest * (1.0 + eff))

    return {
        "available": True,
        "age": age, "horizon": horizon,
        "efficiency_gain": eff,
        "delta_at_age": round(_delta(age), 4),
        "delta_at_end": round(_delta(age + horizon), 4),
        "pv_health_capital_gain": round(pv_gap, 3),
        "monetized_gain": round(pv_gap * float(WTP["base"]) * 0.10),
        "morbidity_floor": floor,
        "floor_age_uninformed": cross_u,
        "floor_age_informed": cross_i,
        "years_floor_deferred": (round(cross_i - cross_u, 1)
                                 if (cross_i and cross_u) else None),
        "trajectory_uninformed": uninformed[::max(1, horizon // 25)],
        "trajectory_informed": informed[::max(1, horizon // 25)],
        "src": GROSSMAN["src"],
        "note": ("Illustrative Grossman-style stock-and-flow model, not a fitted "
                 "biological model. It shows the DIRECTION and shape of the effect — "
                 "information compounds over remaining life-years — not a clinical "
                 "prediction of your health trajectory."),
    }


def analyze_real_option(voi_now: float, test_cost: float, age: float = 35.0,
                        defer_years: int = 5) -> dict:
    """**Real-options / optimal-timing analysis (Dixit–Pindyck).**

    Sequencing is an irreversible purchase under uncertainty with a timing choice.
    The naive "option to wait" says defer: the test gets cheaper and interpretation
    improves. But two features of *this* asset reverse the usual logic:

      1. **The data is a permanent asset.** Sequence once and you can re-analyze for
         free forever, so interpretation growth (k) accrues to the early tester too —
         it is *not* a reason to wait.
      2. **The underlying asset depreciates.** Every deferred year is a year you
         cannot act on a finding, permanently forfeiting the T/H share of the
         benefit stream.

    So the comparison reduces to: does the price decline (c) outrun the forfeited
    protection?

        Defer T yrs:  [VOI·(1 − T/H) − C·(1−c)^T] / (1+r)^T

    For an actionable genome the answer is no — **option value of waiting ≈ 0, test
    now**. The model still says "defer" when value is low relative to price, which is
    the honest result in that case (often: don't buy at all).
    """
    c = REAL_OPTIONS["cost_decline"]
    k = REAL_OPTIONS["knowledge_growth"]
    r = _discount_rate()

    value_now = voi_now - test_cost
    rows = []
    best_T, best_v = 0, value_now
    # The value stream is consumed over the remaining horizon; deferring T years
    # forfeits the T/H share of it outright (you cannot act on what you don't know),
    # and that forfeited benefit is the dominant term — this is what makes waiting
    # expensive for a depreciating asset.
    # Crucially, sequencing once buys a PERMANENT asset: the data can be re-analyzed
    # for free as interpretation improves. So knowledge growth (k) accrues to the
    # early tester too — it is NOT a reason to wait. Deferring therefore captures
    # only the price decline, while forfeiting the T/H share of the benefit stream.
    horizon = max(1.0, 85.0 - age)
    value_now = voi_now * ((1.0 + k) ** 0) - test_cost
    best_v = value_now
    for T in range(0, defer_years + 1):
        share_lost = min(1.0, T / horizon)            # benefit years permanently lost
        # Both branches enjoy the same knowledge growth over the horizon; the deferrer
        # simply starts later and loses the intervening years of protection.
        gross = voi_now * (1.0 - share_lost)
        cost_T = test_cost * ((1.0 - c) ** T)
        v = (gross - cost_T) / ((1.0 + r) ** T)
        rows.append({"defer_years": T, "net_value": round(v),
                     "test_cost_then": round(cost_T),
                     "interpretable_value_then": round(gross)})
        if v > best_v:
            best_T, best_v = T, v

    option_value = best_v - value_now
    return {
        "available": True,
        "value_test_now": round(value_now),
        "optimal_defer_years": best_T,
        "value_at_optimum": round(best_v),
        "option_value_of_waiting": round(option_value),
        "recommendation": ("test now — waiting forfeits more value than the price "
                           "decline recovers" if best_T == 0 else
                           f"deferring ~{best_T} year(s) is modeled as marginally better"),
        "assumed_cost_decline": c,
        "assumed_knowledge_growth": k,
        "schedule": rows,
        "src": REAL_OPTIONS["src"],
        "note": ("Illustrative timing model. Assumes today's price trend and "
                 "interpretation-growth rate persist; it ignores the option to "
                 "re-analyze an existing genome for free, which further favors "
                 "sequencing earlier."),
    }


def analyze_evpi(findings: list[dict], test_cost: float, n: int = 4000,
                 seed: int | None = None) -> dict:
    """**Expected Value of Perfect Information (EVPI)** — the formal ceiling.

    EVPI is the canonical VOI quantity in decision theory (Raiffa & Schlaifer 1961):
    the difference between the value of deciding *after* uncertainty resolves and the
    value of deciding *now* under uncertainty.

        EVPI = E_θ[max_a NB(a, θ)]  −  max_a E_θ[NB(a, θ)]

    Because you must choose one action per finding under uncertainty, but a clairvoyant
    would pick the best action state-by-state, EVPI ≥ 0 always. Interpretation:

      * **EVPI is an upper bound on what ANY further research is worth** — but only
        over the uncertainty actually represented. That qualifier carries the weight
        here. Quantities whose intervals carry no citation are held at their point
        estimate (see ``econ.voi_priors``), and holding a quantity fixed removes
        decision reversals rather than ruling them out. So a small EVPI from this
        routine does **not** license "more information is not worth buying"; under
        partial coverage it is a floor, and the honest reading is under-determined.
        ``registry_coverage`` in the payload says how much is represented.
      * The genome's realized VOI should be read *against* this ceiling: a test capturing
        a large share of EVPI is doing most of the work information can do.
      * Reported ahead of the dollar figure is a distribution-free result: whether each
        pathway keeps the same recommended action across its *entire* cited interval
        box. That one needs no prior and no Monte Carlo, and it is the durable claim.
    """
    if not _HAVE_NP or not findings:
        return {"available": False}
    seed = DEFAULT_SEED if seed is None else seed
    wtp = float(WTP["base"])

    resolutions = [_voi_priors.resolve(f) for f in findings]
    cov = _voi_priors.coverage(resolutions)

    # ---- The distribution-free result comes first, because it is the durable one.
    # Net monetary benefit is multilinear and strictly increasing in every quantity
    # the registry supplies, so its extremes over the cited interval box are attained
    # at corners. Two evaluations therefore settle "could the recommended action
    # change anywhere the evidence licenses?" exactly -- no distribution assumed, no
    # Monte Carlo error, nothing to tune. The dollar figures below are the fragile
    # ones and are subordinated to this deliberately.
    lo = [_finding_nmb(f, wtp, _discount_rate(),
                       registry_draw=_voi_priors.corner_overrides(r, bound="low"))[0]
          for f, r in zip(findings, resolutions)]
    hi = [_finding_nmb(f, wtp, _discount_rate(),
                       registry_draw=_voi_priors.corner_overrides(r, bound="high"))[0]
          for f, r in zip(findings, resolutions)]
    unstable = sorted(r.label for r, a, b in zip(resolutions, lo, hi)
                      if (a > 0.0) != (b > 0.0))

    # A REFUSED PATHWAY IS NOT A STABLE ONE. `_finding_nmb` returns all zeros
    # for an `econ_inert` row -- correctly, since the report declines to price
    # it -- so both corners are 0.0, the sign never flips, and the row fell out
    # of `unstable` and into the stable count by construction. The headline
    # then read as a robustness result manufactured out of a refusal: on a
    # document whose only finding was refused, `sign_stable_pathways` reported
    # 1, claiming that one pathway's recommendation holds everywhere the
    # evidence licenses, about a pathway with no recommendation and no
    # evidence. Sign stability is a statement about a decision, and a refused
    # row is the absence of one; it belongs in neither the numerator nor the
    # denominator.
    n_refused = sum(1 for f in findings if f.get("econ_inert"))
    n_assessed = len(findings) - n_refused

    # ---- Dollar figures, computed once per licensed interval shape.
    by_shape: dict[str, dict] = {}
    for shape in _voi_priors.SHAPES:
        rng = random.Random(seed)
        per = np.array([[
            _finding_nmb(f, wtp, _discount_rate(),
                         registry_draw=_voi_priors.draw_overrides(rng, r, shape=shape))[0]
            for f, r in zip(findings, resolutions)] for _ in range(n)])
        means = per.mean(axis=0)
        act_now = means > 0.0
        nb_cur = float(per[:, act_now].sum(axis=1).mean()) if act_now.any() else 0.0
        nb_perf = float(np.maximum(per, 0.0).sum(axis=1).mean())
        # Paired per draw, so the large common net-benefit level cancels inside
        # each draw instead of between two separately estimated means. Reported
        # because EVPI here is a rare-event quantity -- the decision turns over in
        # a few draws in ten thousand -- so at a few thousand draws the estimate
        # is mostly determined by whether the tail was sampled at all. Without a
        # standard error beside it, a reader would take a noise realization for a
        # measurement, which is the mistake this whole change exists to stop.
        paired = (np.maximum(per, 0.0).sum(axis=1)
                  - per[:, act_now].sum(axis=1) if act_now.any()
                  else np.maximum(per, 0.0).sum(axis=1))
        by_shape[shape] = {
            "evpi": max(0.0, nb_perf - nb_cur),
            "mcse": float(paired.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan"),
            "nb_current": nb_cur,
            "nb_perfect": nb_perf,
            "prob_reversal": float(np.mean(np.any((per > 0.0) != act_now[None, :],
                                                  axis=1))),
        }

    base = by_shape["registry"]
    evpi, nb_current, nb_perfect = (base["evpi"], base["nb_current"],
                                    base["nb_perfect"])
    capture = (nb_current / nb_perfect) if nb_perfect > 0 else None
    # The registry licenses bounds, not shapes, so a figure is only reportable while
    # every licensed shape rounds to it. Where they disagree the quantity is
    # set-identified and no point value is published.
    rounded = {round(v["evpi"]) for v in by_shape.values()}
    shape_invariant = len(rounded) == 1
    resolvable = all(v["evpi"] > 2.0 * v["mcse"] for v in by_shape.values())
    # "Small" used to be `evpi < 0.02 * nb_current`. That 0.02 was an unsourced
    # dial of exactly the kind this routine just stopped depending on, and with
    # EVPI now measured in pennies against a six-figure net benefit it evaluated
    # True unconditionally -- deciding nothing while looking like it decided
    # something. It is replaced by two facts already computed here: whether the
    # estimate separates from zero at this sample size, and whether it survives
    # rounding to the whole dollars the payload reports.
    small = (not resolvable) or round(evpi) == 0
    return {
        "available": True,
        "evpi": round(evpi) if shape_invariant else None,
        "evpi_basis": "REGISTRY_INTERVALS",
        "evpi_is_shape_invariant": shape_invariant,
        "evpi_by_shape": {k: {"evpi": round(v["evpi"], 4),
                              "mcse": round(v["mcse"], 4),
                              "resolvable": v["evpi"] > 2.0 * v["mcse"]}
                          for k, v in by_shape.items()},
        "evpi_is_resolvable": resolvable,
        "evpi_withheld_because": (
            None if shape_invariant else
            "the licensed interval shapes disagree at reporting precision "
            f"({sorted(rounded)}), so EVPI is set-identified rather than "
            "estimated; see evpi_by_shape"),
        # Retired: spreads are no longer manufactured, so the figure no longer
        # scales with _CONFIDENCE_CONC. The flag stays as a key so consumers that
        # learned to check it keep working, and reads False rather than vanishing.
        "evpi_spread_is_stipulated": False,
        "evpi_spread_basis": (
            "Spreads are drawn from cited low/high intervals in econ.params, "
            "gated on tier != 'assumption'. Quantities without a citable "
            "interval are held at their point estimate and reported as refused "
            f"({cov['quantities_licensed']} of {cov['quantities_total']} "
            "licensed). Pinning cannot create a decision reversal, so this "
            "figure understates what fuller evidence would support."),
        "registry_coverage": cov,
        "scenario_only_pathways": cov["scenario_only_labels"],
        "sign_stable_pathways": n_assessed - len(unstable),
        "sign_unstable_pathways": unstable,
        "sign_stability_pathways_assessed": n_assessed,
        "sign_stability_pathways_refused": n_refused,
        "sign_stability_basis": (
            "Exact over the full cited interval box: net benefit is multilinear "
            "and monotone in each registry quantity, so its extremes are at "
            "corners. No distributional assumption is involved. Counted over "
            f"the {n_assessed} pathway(s) this report prices; the "
            f"{n_refused} it declines to price are excluded, because a "
            "pathway with no recommendation cannot have a stable one."),
        "nb_current_information": round(nb_current),
        "nb_perfect_information": round(nb_perfect),
        "share_of_information_captured": round(capture, 3) if capture else None,
        "prob_decision_reversal": round(base["prob_reversal"], 3),
        # Still withheld, but for a different reason than before. The verdict used
        # to be withheld because it tracked an unsourced constant. It is withheld
        # now because a near-zero EVPI under partial coverage is ambiguous: it
        # cannot distinguish "the decision is robust" from "the evidence that would
        # unsettle it has not been gathered".
        "decision_robust": None,
        "decision_robust_withheld_because": (
            f"only {cov['quantities_licensed']} of {cov['quantities_total']} "
            "decision-relevant quantities carry a citable interval; pinning the "
            "rest removes decision reversals rather than ruling them out, so a "
            "small EVPI here means under-determined, not robust"),
        "_small_by_threshold": bool(small),
        "interpretation": (
            "EVPI is the maximum ANY further research could be worth. It is "
            "computed here over cited intervals only. " +
            (f"{len(findings) - len(unstable)} of {len(findings)} pathways keep "
             "the same recommended action across their entire cited interval box"
             + (f"; {', '.join(unstable)} does not" if unstable else "") + ". " ) +
            ("The figure is near zero, which under partial coverage is NOT a "
             "robustness result: quantities without citable intervals are pinned, "
             "and pinning can only remove reversals. Read it as a floor."
             if small else
             "It is material, meaning the recommended actions are sensitive to "
             "uncertainty the evidence base actually documents.")),
        "src": "Raiffa & Schlaifer (1961); Claxton (1999), J. Health Econ.",
    }


def analyze_evppi(findings: list[dict], n: int = 3000, seed: int | None = None, *,
                  decision: dict | None = None) -> dict:
    """**EVPPI — Expected Value of *Partial* Perfect Information.**

    EVPI tells you what resolving *all* uncertainty is worth. EVPPI answers the more
    useful research-prioritization question: **which single parameter is worth
    resolving?** For parameter subset φ:

        EVPPI(φ) = E_φ[ max_a E_{θ|φ}[NB(a,θ)] ] − max_a E_θ[NB(a,θ)]

    WHERE IT IS ESTIMATED (L1-04, 2026-11-19): by regression on the pooled PSA's own
    draws, for every sampled registry parameter (`econ.methods.evppi`, Strong and
    Oakley 2013), in the decision layer, beside the EVPI of the same draws. Given the
    decision layer's output (`decision`, as the payload passes it for
    `uncertainty.evppi`), this returns that result. Without it, it states why the
    per-finding level gives none. `n` and `seed` are kept for callers; nothing here
    samples.

    Interpretation: a parameter with high EVPPI is where the decision is genuinely
    fragile — that is where a confirmatory test or a better study actually pays.
    Parameters with ~zero EVPPI can be left uncertain without regret, which is a
    *cost-saving* conclusion, not a gap.
    """
    s = (decision or {}).get("evppi_summary") or {}
    if s.get("available"):
        rows = [r for r in (decision or {}).get("evppi") or () if r.get("sampled")]
        top = rows[0] if rows else None
        zero = all(not r.get("evppi_per_person") for r in rows)
        return {
            "available": True,
            "method": s.get("method"),
            "n_draws": s.get("n_draws"), "n_bootstrap": s.get("n_bootstrap"),
            "n_sampled": s.get("n_sampled"), "n_registry": s.get("n_registry"),
            "by_parameter": [{"parameter": r["parameter"], "evppi": r["evppi_per_person"], "se": r.get("se"),
                              "share_of_evpi": r.get("share_of_evpi"), "within_evpi": r.get("within_evpi")}
                             for r in rows],
            # held fixed by the PSA: listed as not sampled, never as $0
            "not_sampled": [{"parameter": r["parameter"], "status": r.get("status"), "scenarios": r.get("scenarios") or []}
                            for r in (decision or {}).get("evppi") or () if not r.get("sampled")],
            "highest_value_parameter": (top["parameter"] if top and (top.get("evppi_per_person") or 0) > 0 else None),
            "decision_insensitive": zero,
            "bound_holds": s.get("bound_holds"),
            "groups": s.get("groups"),
            "interpretation": (
                "EVPPI ranks parameters by how much resolving that one alone would improve the decision, estimated by "
                f"regression on the pooled PSA's own {s.get('n_draws') or 0:,} draws for each of the {s.get('n_sampled')} "
                f"sampled registry parameters (of {s.get('n_registry')}), with a bootstrap standard error. By construction "
                "0 <= EVPPI <= EVPI; " + ("every estimate here is within EVPI plus one standard error. "
                                          if s.get("bound_holds") else
                                          "an estimate above EVPI by more than its standard error is noise, read as such. ")
                + "Parameters the PSA holds fixed are listed as not sampled, never as $0. "
                + ("Every sampled parameter scores zero to the dollar: no single input's uncertainty changes the decision."
                   if zero else
                   "The top-ranked parameter is where resolving one input would most improve the decision.")),
            "src": s.get("source"),
        }
    if not _HAVE_NP or not findings:
        return {"available": False}

    # WILLINGNESS TO PAY IS NOT A RESEARCHABLE PARAMETER, and ranking it as
    # one was the worst line this payload shipped. EVPPI answers "what would
    # it be worth to resolve this uncertainty about the world before
    # deciding". Lambda is not a fact about the world -- it is the decision
    # maker's own threshold, and no study can resolve it. Reporting it as
    # the highest-value parameter directed a reader to fund research on
    # their own willingness to pay.
    #
    # It was also the ONLY entry, so the surrounding language -- "every
    # parameter returns ~zero, buying more precision on any of them would be
    # wasted spend" -- generalized from a survey of one. The parameters that
    # actually drive this model (baseline_event_probability, actionable_rrr;
    # tornado swings $6,056 and $5,622 against a $3,593 base) are sampled
    # inside `_finding_nmb` and are unreachable at this level.
    #
    # So this level reports NOTHING rather than something misleading, and names
    # where the real computation lives: regression on the pooled PSA's own draws
    # (L1-04), which records the parameter values each iteration sampled. The
    # per-finding loop that drew willingness to pay only to refuse it, and the
    # binning code after that refusal that never ran, are gone.
    return {
        "available": False,
        "reason_code": "NOT_A_RESEARCHABLE_PARAMETER",
        "by_parameter": [],
        "highest_value_parameter": None,
        "decision_insensitive": None,
        "interpretation": (
            "EVPPI is not reported here. The per-finding valuation samples its "
            "parameters inside each finding's value, so the only quantity this "
            "level could stratify on is willingness-to-pay, which is a decision "
            "threshold rather than an uncertain fact about the world -- no study "
            "resolves it, so its EVPPI is meaningless by construction. EVPPI over "
            "the sampled registry parameters is computed by regression on the "
            "pooled PSA's own draws (econ.methods.evppi) and reported with the "
            "decision layer where a pooled model ran."),
    }


def analyze_behavioral(mean: float, sd: float, test_cost: float,
                        horizon_years: int = 30) -> dict:
    """**Behavioral economics: prospect theory and hyperbolic discounting.**

    Expected-utility theory says people maximize E[u(w)]. They demonstrably don't, and
    both deviations matter here because they explain the *adoption gap* — why a test
    with strongly positive expected value still goes unbought.

    **1. Prospect theory** (Kahneman & Tversky 1979). Value is assessed on *gains and
    losses from a reference point*, with a concave gain limb, a steeper convex loss
    limb (λ ≈ 2.25 loss aversion), and probability weighting that overweights small
    probabilities:

        v(x) = x^α  (x ≥ 0);   −λ(−x)^β  (x < 0)
        w(p) = p^γ / (p^γ + (1−p)^γ)^{1/γ}

    Consequence: the **certain, immediate** cost of a test is felt roughly 2.25× more
    heavily than an equivalently sized *probabilistic, distant* health gain. That is a
    behavioral reason to make the test cheap and the framing concrete — not a reason
    to inflate the value estimate.

    **2. Hyperbolic discounting** (Laibson 1997). People discount quasi-hyperbolically,
    δ^t with an extra present-bias factor β on everything not-now:

        D(t) = 1 for t = 0;  β·δ^t for t > 0

    Prevention pays off decades away, so present bias suppresses it far more than the
    exponential 3% used in the base case. Reporting both is honest: the exponential
    number is the *normative* value; the hyperbolic one predicts *actual* uptake.
    """
    alpha, beta_pt, lam, gamma_pw = 0.88, 0.88, 2.25, 0.61

    def w(p: float) -> float:
        return (p ** gamma_pw) / (((p ** gamma_pw) + (1 - p) ** gamma_pw) ** (1 / gamma_pw))

    # Treat the payoff as: certain immediate loss (test cost) + probabilistic gain.
    p_gain = 0.5 if sd <= 0 else float(min(0.95, max(0.05, mean / (mean + sd))))
    v_gain = (max(0.0, mean)) ** alpha
    v_loss = -lam * (max(0.0, test_cost) ** beta_pt)
    pt_value = w(p_gain) * v_gain + v_loss
    # Convert back to dollars for comparability (invert the gain limb).
    pt_dollars = (max(0.0, pt_value)) ** (1 / alpha) if pt_value > 0 else -((-pt_value) ** (1 / alpha))

    # Quasi-hyperbolic vs exponential present value of a level benefit stream.
    beta_hyp, delta = 0.7, 1.0 / (1.0 + _discount_rate())
    per_year = mean / max(1, horizon_years)
    pv_exp = sum(per_year * (delta ** t) for t in range(1, horizon_years + 1))
    pv_hyp = sum(per_year * beta_hyp * (delta ** t) for t in range(1, horizon_years + 1))
    return {
        "available": True,
        "prospect_theory_value": round(pt_dollars),
        "loss_aversion_lambda": lam,
        "probability_weight_applied": round(w(p_gain), 3),
        "pv_exponential": round(pv_exp),
        "pv_hyperbolic": round(pv_hyp),
        "present_bias_beta": beta_hyp,
        "adoption_gap": round(pv_exp - pv_hyp),
        "interpretation": (
            "Under prospect theory the certain, up-front test cost is felt ~2.25x more "
            "than an equivalent uncertain future health gain, and present bias further "
            "discounts prevention that pays off decades away. Together these explain "
            "why a test with clearly positive expected value still goes unbought — an "
            "adoption problem, not a valuation problem."),
        "src": "Kahneman & Tversky (1979); Tversky & Kahneman (1992); Laibson (1997)",
    }


#: Reference wealth for the risk-aversion panel. A modeling reference agent,
#: never a claim about the person -- it does not enter net monetary benefit.
WEALTH_REFERENCE = 60_000.0


def analyze_utility(mean: float, sd: float,
                    wealth: float = WEALTH_REFERENCE) -> dict:
    """**Expected-utility / Arrow–Pratt risk preferences.**

    A risk-averse agent does not value an uncertain payoff at its mean. Under CRRA
    utility u(w) = w^(1−γ)/(1−γ), the certainty equivalent solves u(CE) = E[u(w+X)].
    We report CE across γ ∈ {1, 2, 4} (log, moderate, high risk aversion) and the
    implied **risk premium** — the amount a person would pay to remove the variance.

    Why it matters here: health information is a *variance-reducing* asset. A
    risk-averse individual values it strictly more than its expected monetary value,
    which is precisely why insurance markets exist (Arrow 1963).
    """
    out = {"available": True, "mean": round(mean), "sd": round(sd),
           "wealth_base": wealth,
           "wealth_basis": "model_reference_agent",
           "by_gamma": [],
           "src": "Arrow (1963); Pratt (1964) — risk aversion in the small and large"}
    for gamma in (1.0, 2.0, 4.0):
        # Mean-variance (Arrow–Pratt second-order) approximation of the CE:
        #   CE ≈ μ − ½·γ·σ²/(W+μ)  — relative risk aversion scales by wealth.
        denom = max(1.0, wealth + mean)
        ce = mean - 0.5 * gamma * (sd ** 2) / denom
        out["by_gamma"].append({
            "gamma": gamma,
            "certainty_equivalent": round(ce),
            "risk_premium": round(mean - ce),
            "label": {1.0: "log utility (mild)", 2.0: "moderate",
                      4.0: "high risk aversion"}[gamma],
        })
    return out


def analyze_welfare_comparison(voi: float, test_cost: float,
                               capability_premium: float = 0.15,
                               p_breach_annual: float = 0.02,
                               horizon_years: int = 40,
                               loss_given_breach: float = 25_000.0,
                               participation_local: float = 0.85,
                               participation_central: float = 0.60,
                               participation_source: str = "Miller & Tucker (2018)") -> dict:
    """**Welfare comparison: local vs centralized genomic analysis.**

    The economic case for local-only analysis, stated as a surplus comparison rather
    than a privacy slogan. For an individual:

        S_local   = B_L − C_test
        S_central = B_C − C_test − E[L_privacy]

    The naive claim "local wins because it has no privacy cost" is *trivially* true and
    therefore uninteresting: it assumes B_L = B_C. This function concedes the harder
    case — centralized platforms may deliver a **higher gross benefit** (larger reference
    panels, curated pipelines, expert review), captured by ``capability_premium`` so
    B_C = B_L·(1+π). The comparison then has real content:

        **Local is preferred  ⟺  E[L_privacy] > B_C − B_L = π·B_L**

    i.e. local wins only when the expected privacy cost exceeds the capability gap.
    The function reports the **break-even breach probability** at which a rational agent
    is indifferent — the number that actually decides the argument.

    **Expected privacy cost.** A genome is non-revocable: unlike a password it cannot be
    re-keyed after disclosure, so exposure is a *permanent* state, and the hazard applies
    every year the data sits in a third-party system:

        E[L_privacy] = L · [1 − (1 − p)^T]   (discounted)

    **Social surplus adds a participation channel (RE-AIM).**
    Framework: RE-AIM (Glasgow et al. 1999) — population impact = reach x
    effectiveness. An intervention that reaches more people can beat a better
    one that reaches fewer, which is why the access channel below can dominate
    the per-person effect. See docs/METHODS.md section 22.
 Disclosure risk deters testing
    altogether (Akerlof-style unravelling): people who decline forfeit the *entire* VOI.
    Social surplus is therefore participation-weighted, and local analysis can dominate
    on access even where per-person benefit is identical.

    **The participation gap is empirically grounded, not assumed.** Miller & Tucker
    (2018, *Management Science* 64(10):4648–4668) exploit state-level variation in US
    genetic-privacy law and find that regimes granting patients **control** over their
    genetic data raise testing incidence by **+83%**, while regimes that merely notify
    people of privacy risk and ask them to consent — *without* granting control — lower
    testing by **−69%**. That contrast is close to the local-vs-cloud distinction here:
    local analysis is the maximal-control regime; uploading under a terms-of-service
    consent is the notice-without-control regime. Survey evidence agrees on direction:
    NORC finds ~80% of Americans hold privacy concerns about DNA testing, ~17% of
    non-testers name privacy as the reason they abstain, and four in five non-testers
    say they would be more willing if privacy were assured.

    The defaults used here (0.85 vs 0.60, a 1.42× ratio) are **deliberately more
    conservative than the literature**, whose implied ratio between the control and
    notice-only regimes is far larger.
    """
    B_L = float(voi)
    B_C = B_L * (1.0 + float(capability_premium))          # concede the capability gap
    r = _discount_rate()

    # Cumulative probability the data is exposed at least once over the horizon,
    # with the loss discounted to present value at the mid-point of the horizon.
    p_any = 1.0 - (1.0 - float(p_breach_annual)) ** int(horizon_years)
    disc_mid = 1.0 / ((1.0 + r) ** (horizon_years / 2.0))
    e_loss = p_any * float(loss_given_breach) * disc_mid

    s_local = B_L - test_cost
    s_central = B_C - test_cost - e_loss
    capability_gap = B_C - B_L

    # Break-even annual breach probability: solve p_any·L·disc = capability_gap.
    if loss_given_breach * disc_mid > 0:
        p_any_star = min(1.0, capability_gap / (loss_given_breach * disc_mid))
        # invert 1-(1-p)^T = p_any_star
        p_star = 1.0 - (1.0 - p_any_star) ** (1.0 / max(1, horizon_years)) \
            if p_any_star < 1.0 else 1.0
    else:
        p_star = None

    # Social surplus: participation-weighted (the chilling-effect channel).
    soc_local = participation_local * s_local
    soc_central = participation_central * s_central
    access_gain = (participation_local - participation_central) * max(0.0, s_local)

    return {
        "available": True,
        "benefit_local": round(B_L),
        "benefit_central": round(B_C),
        "capability_premium_assumed": capability_premium,
        "capability_gap": round(capability_gap),
        "expected_privacy_cost": round(e_loss),
        "prob_exposure_over_horizon": round(p_any, 4),
        "surplus_local": round(s_local),
        "surplus_central": round(s_central),
        "surplus_advantage_local": round(s_local - s_central),
        "local_preferred": bool(s_local > s_central),
        "breakeven_annual_breach_prob": (round(p_star, 5) if p_star is not None else None),
        "participation_local": participation_local,
        "participation_central": participation_central,
        "participation_evidence": (
            "Miller & Tucker (2018, Management Science): US state privacy regimes "
            "granting patient CONTROL raise genetic-testing incidence +83%; regimes "
            "with notice-and-consent but no control lower it -69%. NORC: ~80% hold "
            "privacy concerns, ~17% of non-testers cite privacy as the reason, 4 in 5 "
            "would be more willing under assured privacy. The 1.42x ratio used here is "
            "conservative relative to that evidence."),
        "social_surplus_local": round(soc_local),
        "social_surplus_central": round(soc_central),
        "access_channel_gain": round(access_gain),
        "interpretation": (
            "Local analysis is preferred when the expected privacy cost exceeds the "
            "capability gap conceded to centralized platforms. Because a genome cannot "
            "be revoked, its exposure hazard compounds over the whole horizon, so even "
            "a low annual breach probability accumulates. A second, larger channel is "
            "access: disclosure risk deters testing entirely, and a non-tester forfeits "
            "100% of the value — so local analysis raises social surplus mainly by "
            "letting more people participate at all."),
        "caveat": ("Illustrative welfare arithmetic with assumed parameters, not an "
                   "empirical estimate. The capability premium is deliberately set in "
                   "favor of the centralized alternative so the comparison is not "
                   "assumed true by construction."),
        "src": "Akerlof (1970); Posner (1981) economics of privacy; Acquisti et al. (2016) JEL",
    }


def analyze_insurance_economics(evpi: float, mean_value: float) -> dict:
    """**Information economics of genomic testing** — asymmetric information.

    Genomic results create a classic Akerlof/Rothschild–Stiglitz problem: if the
    individual knows their risk and the insurer does not, the insurance market faces
    **adverse selection**; if the insurer knows and can price on it, individuals face
    **genetic discrimination** and may rationally *decline* testing — a welfare loss
    where valuable information goes un-acquired.

    This is not a number the tool can compute for you; it is a structural caveat that
    belongs in any honest valuation, and it is the reason GenomeLens is built to run
    locally: **keeping the result private preserves the individual's option value
    without triggering the market failure.**
    """
    return {
        "available": True,
        "adverse_selection_note": (
            "Private knowledge of elevated risk without insurer knowledge creates "
            "adverse selection (Akerlof 1970; Rothschild–Stiglitz 1976)."),
        "discrimination_note": (
            "Where insurers can underwrite on genotype, the fear of discrimination "
            "suppresses testing — information that is socially valuable goes "
            "unacquired. In the US, GINA (2008) restricts health-insurance and "
            "employment use but NOT life, disability, or long-term-care insurance."),
        "privacy_as_economic_design": (
            "Local-only analysis is an economic design choice, not just a privacy "
            "one: it lets the individual capture the decision value of the "
            "information without disclosing it into a market that would price "
            "against them."),
        "chilling_effect_cost": (
            "If disclosure risk deters testing, the social loss is on the order of "
            "the foregone value of information — here modeled at "
            f"${mean_value:,.0f} per person, with a research ceiling (EVPI) of "
            f"${evpi:,.0f}."),
        "src": "Akerlof (1970); Rothschild & Stiglitz (1976); GINA (2008)",
    }


def _penetrance_card(res) -> dict:
    """The economics page's penetrance card: the figure used for a gene, its basis and its source (A18). Keeps the keys the card and
    the payload already carry (`prior_literature_penetrance`, `population_corrected`, `posterior_penetrance`, `shrinkage_factor`)."""
    if res is None:
        return {"available": False}
    lit = res.literature
    return {
        "available": True, "gene": res.gene,
        "prior_literature_penetrance": None if lit is None else round(float(lit), 4),
        "population_corrected": round(res.value, 4), "posterior_penetrance": round(res.value, 4),
        "shrinkage_factor": None if not lit else round(res.value / float(lit), 3),
        "ascertainment_basis": res.basis.value, "tabled": res.tabled, "citation": res.citation, "pmid": res.pmid,
        "note": res.note,
        "src": res.citation or "the registered ascertainment multiplier (`ascertainment_shrinkage`)",
    }


def analyze_penetrance_posterior(prior_penetrance: float, gene: str = "",
                                 family_history: bool = False,
                                 ascertainment_inflation: float = 2.0) -> dict:
    """**Bayesian penetrance with ascertainment correction** (the genomics-side rigor).

    The single biggest error in consumer genomic risk estimates is using penetrance
    figures derived from **clinically ascertained families** — cohorts selected
    *because* they were densely affected. Applied to an unselected person
    found by screening (not because of symptoms or family history), as in this tool, those figures overstate
    risk substantially: population-based BRCA1 penetrance estimates run far below the
    classic linkage-study numbers (Begg 2002; Gabai-Kapara 2014).

    Two corrections are applied:

      1. **Ascertainment de-biasing** — shrink the literature penetrance toward the
         population estimate by the inflation factor observed for family-based designs.
      2. **Bayesian updating on family history** — an unselected carrier *without*
         family history is further down-weighted; *with* it, partially restored.

    The corrected posterior is applied in ``_collect`` at the point a ClinVar
    actionable finding's penetrance enters the model, so the NMB is computed on the
    de-biased value rather than the raw ascertained one. Both figures are retained on
    the finding (``penetrance_literature`` / ``penetrance_corrected``) so the size of
    the correction stays auditable. Winner's-curse shrinkage is applied separately to
    polygenic effect sizes (see ``shrink_effect_size``).
    """
    p = max(1e-6, min(0.999, float(prior_penetrance)))
    # 1) de-bias: family-ascertained estimates inflate risk by ~ascertainment_inflation.
    #    Work in odds space so the correction is well-behaved at the boundaries.
    odds = p / (1.0 - p)
    odds_pop = odds / max(1.0, ascertainment_inflation)
    p_pop = odds_pop / (1.0 + odds_pop)
    # 2) family history as a Bayes factor on the population posterior.
    bf = 2.5 if family_history else 0.8
    odds_post = odds_pop * bf
    p_post = odds_post / (1.0 + odds_post)
    return {
        "available": True,
        "gene": gene,
        "prior_literature_penetrance": round(p, 4),
        "population_corrected": round(p_pop, 4),
        "posterior_penetrance": round(p_post, 4),
        "ascertainment_inflation": ascertainment_inflation,
        "family_history": family_history,
        "shrinkage_factor": round(p_post / p, 3),
        "note": ("Literature penetrance from clinically ascertained families "
                 "overstates risk for a carrier found by screening (not because of symptoms or family history); the "
                 "economic model is computed on the corrected posterior (applied in "
                 "_collect, not display-only)."),
        "src": "Begg (2002) JNCI; Gabai-Kapara (2014) PNAS; ACMG incidental-findings guidance",
    }


def shrink_effect_size(beta_hat: float, se: float, threshold_z: float = 5.45) -> dict:
    """**Winner's-curse correction for GWAS effect sizes.**

    Effect sizes at variants discovered *because* they crossed genome-wide
    significance (p < 5×10⁻⁸, |z| > 5.45) are upward-biased: the discovery sample's
    noise had to point the right way for the variant to be found at all. Using raw
    discovery betas inflates every downstream polygenic risk estimate — and therefore
    every dollar figure built on it.

    Applies a conditional-likelihood shrinkage (Zhong & Prentice 2008): the estimate
    is pulled toward zero by an amount that grows as |z| approaches the discovery
    threshold, and vanishes for very large |z|.
    """
    if se <= 0:
        return {"available": False}
    z = beta_hat / se
    az = abs(z)
    if az <= threshold_z:
        # Below threshold the correction is undefined (variant wouldn't be reported).
        shrunk = beta_hat * 0.5
        factor = 0.5
    else:
        # Excess over the selection threshold is the credible signal.
        factor = max(0.35, (az - threshold_z * 0.55) / az)
        shrunk = beta_hat * factor
    return {
        "available": True,
        "beta_reported": round(beta_hat, 5),
        "z": round(z, 2),
        "beta_shrunk": round(shrunk, 5),
        "shrinkage_factor": round(factor, 3),
        "note": ("GWAS discovery effect sizes are upward-biased by selection; "
                 "unshrunk betas inflate polygenic risk and every dollar value "
                 "derived from it."),
        "src": "Zhong & Prentice (2008), Biostatistics — winner's curse correction",
    }


def _price_panel() -> dict:
    """The market-price comparison: every category's typical price and range (`econ/market_prices.py`), the three totals, and the registry's one-genome price. Prices, never values; the commercial-cost section prints them."""
    from econ import market_prices as _mp
    t = _mp.totals()
    return {"a_la_carte_total": float(t["typical_sum"]), "consolidated": float(_econ_params.value("cost_wgs")),
            "items": [{"name": c["name"], "price": float(c["typical"]), "low": float(c["low"]), "high": float(c["high"]), "offerings": c["offerings"],
                       "price_year": c["price_year"], "note": c["note"], "flags": list(c["flags"]), "id": c["id"]} for c in _mp.categories()],
            "totals": {"typical_sum": float(t["typical_sum"]), "conservative_typical": float(t["conservative_typical"]), "conservative_low": float(t["conservative_low"]),
                       "conservative_high": float(t["conservative_high"]), "range_low": float(t["range_low"]), "range_high": float(t["range_high"]),
                       "alternative_typical": float(t["alternative_typical"]), "overlap_removed_sum": float(t["overlap_removed"]["sum"]),
                       "overlap_removed": [{"category": r["category"], "name": r["name"], "price": float(r["typical"]), "reason": r["reason"]} for r in t["overlap_removed"]["removed"]]},
            "flag_texts": _mp.flag_texts(), "researched": t["researched"], "method": t["method"], "overlap_rule": t["overlap_rule"], "alternative_note": t["alternative_note"],
            "note": "MARKET PRICE (what these cost to buy) — distinct from the health-economic VALUE above."}


def _author_year(p) -> str:
    """A registry entry's first author (or corporate author) and year, as a methods list names it."""
    head = re.split(r"[.,]", p.source or "")[0].strip()
    words = head.split()
    name = words[0] if len(words) >= 2 and re.fullmatch(r"[A-Z]{1,3}", words[1]) else head
    return f"{name} {p.year}" if name and p.year else p.key


#: The studies the curated PGx table takes its rates, effects and costs from, as the methods list names them. Each token must
#: appear in a `PGX_ECONOMICS` source string (tests/structure/test_methods_cite_the_engines_sources.py): the list named Kazi
#: 2014, Deenen 2016 and CPIC, which the table itself says cannot source its values (HEOR-RWE review 2026-11-18, L2-04).
PGX_METHOD_SOURCES = ("GIFT", "TAILOR-PCI", "TOPIC", "Roberts", "Hulshof", "Brooks", "Schackman", "Limdi", "MS-DRG")


def _methods(rate: float, wtp: float, test_cost: float, input_type: str) -> list[str]:
    """The methods list, built from the registry and the curated tables so it cannot cite a source the engine has dropped."""
    lam = _econ_params.get("wtp_per_qaly")
    coi = [_econ_params.get(k) for k in _econ_params.PARAMS if k.startswith("coi_")]
    coi_sources = list(dict.fromkeys(_author_year(q) for q in coi if q.sourced))
    n_assumed = sum(1 for q in coi if not q.sourced)
    return [
        "Perspective: individual lifetime; decision-analytic net monetary benefit.",
        f"Willingness-to-pay λ = ${wtp:,.0f}/QALY ({_author_year(lam)}; registered interval ${lam.low:,.0f}–${lam.high:,.0f}). "
        f"The threshold sweep spans the engine's display grid, half to one and a half times λ "
        f"(${WTP['low']:,.0f}–${WTP['high']:,.0f}), not a cited range.",
        f"Discounting: {rate:.0%} on both costs and QALYs (sensitivity 0/3/5%).",
        f"Test cost modeled: ${test_cost:,.0f} ({input_type}).",
        f"Cost-of-illness anchors: {', '.join(coi_sources)}, in {_econ_params.price_year_label()} from the price year each "
        f"source states (as typed where it states none); {n_assumed} of {len(coi)} are declared assumptions, listed with the "
        "provenance.",
        "PGx averted-event values: event rates and effects from GIFT, TAILOR-PCI, TOPIC, Roberts 2025, Hulshof 2022, Brooks "
        "2022 and Schackman 2008, event costs from CY2024 Medicare MS-DRG payments and Limdi 2020. The CPIC and DPWG "
        "guidelines set the dosing action and source no value; the exposure probabilities are assumptions.",
        "Uncertainty via seeded Monte-Carlo PSA (Beta on probabilities, Gamma on "
        "costs); the WTP threshold λ is swept deterministically for the CEAC.",
        "Left-tail risk: VaR_95 (5th-percentile outcome) and CVaR_95 / expected "
        "shortfall (mean of the outcomes at or below VaR_95) — standard risk-"
        "management measures, applied here to health-economic value.",
        "Phase-3 predicted variants down-weighted by predictor confidence.",
        "Health-capital framing: Grossman (1972) — health as a depreciating capital "
        "stock; information raises the marginal efficiency of health investment, so "
        "its value compounds over remaining life-years.",
        "Timing: real-options (Dixit & Pindyck 1994) — test now vs defer, given "
        "falling sequencing prices and improving interpretation.",
        "Risk-adjusted views: ROI multiple, reward-to-variability (Sharpe-style, no "
        "risk-free benchmark), and a mean-variance certainty equivalent (γ = 2).",
        "EVPI (Raiffa & Schlaifer 1961; Claxton 1999): the decision-theoretic ceiling "
        "on the value of any further research, with the probability that perfect "
        "information would reverse the recommended action.",
        "Expected utility (Arrow 1963; Pratt 1964): certainty equivalents and risk "
        "premia under CRRA risk aversion, γ ∈ {1, 2, 4}.",
        "Penetrance is ascertainment-corrected before entering the economic model "
        "(family-ascertained literature estimates overstate risk for carriers "
        "found by screening, not because of symptoms or family history; Begg 2002, Gabai-Kapara 2014), and GWAS effect sizes "
        "are winner's-curse shrunk (Zhong & Prentice 2008).",
        "Information-economics caveats: adverse selection (Akerlof 1970; "
        "Rothschild–Stiglitz 1976) and genetic-discrimination chilling effects "
        "(GINA 2008 does not cover life/disability/long-term-care insurance).",
        "Reporting follows the CHEERS 2022 checklist in spirit; illustrative only.",
    ]
