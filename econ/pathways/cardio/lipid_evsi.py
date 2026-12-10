# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""EVSI for a first lipid panel, by finite weighted enumeration.

GenomeLens's first production expected-value-of-sample-information pathway. It
exists because the missing ingredient was never the mathematics -- it was a
predictive distribution for a result not yet observed. That now exists as a
survey-weighted, respondent-paired empirical distribution built from official
NHANES microdata by `tools/build_nhanes_lipid_prior.py`.

THE METHOD IS ENUMERATION, NOT REGRESSION. Each NHANES respondent in the
person's age/sex stratum is one possible state of the world, carrying their
survey weight as its probability. The support is finite, so

    V_current  = max_a  sum_i p_i * NMB(a, i)
    V_sample   =        sum_i p_i * max_a NMB(a, i)
    EVSI       = V_sample - V_current

is exact arithmetic over the stated support. No Monte Carlo, no smoother, no
tuning. The regression engine validated against Strong 2015 is deliberately not
used and deliberately not extracted: it answers a harder question than this one
poses, and unextracted code cannot drift.

WHAT THE ANSWER TURNS OUT TO BE, AND WHY IT IS SMALL. A ten-year course of
generic statin is registered at $500 against a modeled event loss of $235,000,
so treatment pays above a ten-year risk of

    500 / (0.27 * 235,000) = 0.79%

which almost everyone past their forties exceeds whatever their cholesterol is.
The panel can only be worth something where the stratum's risk range straddles
that threshold, which happens for adults in their thirties and forties and
essentially nowhere else. This is a real economic finding about cheap generics,
not a defect: information is worth little when one action dominates.

CYCLE SENSITIVITY, AND WHY THE POINT ESTIMATE IS THE FRAGILE PART.
Rebuilt against NHANES 2017-March 2020 the untreated lipid distribution is
almost identical -- total cholesterol 196.6 against 198.1 mg/dL, HDL equal to a
tenth, correlation 0.208 against 0.228. The EVSI is not: it moves from $10.72 to
$12.66 for one synthetic person and from $7.96 to $5.39 for another, a swing of
-32% to +18% off a 0.8% shift in the mean. That is not instability in the
method. EVSI is a function of the probability mass sitting near the decision
threshold, so it is tail-sensitive in a way the marginals are not, and agreement
between two distributions does not imply agreement between their EVSIs.

Across both cycles the POINT ESTIMATE of net information value stays negative
in every configuration tested. That is weaker than it sounds, and
`design_uncertainty` below says why -- except that it does not yet run. It
raises NotImplementedError unconditionally, so the figures quoted inside its
exception message ([$5.73, $15.70] for the strongest case against a $13.09
panel) were MEASURED OUT OF BAND on an unreleased build and are not
reproducible from this code. They are recorded as provenance, not as a result.
Note also that the quoted bounds are a z-interval (10.72 +/- 1.96*2.54), not
the 15-degree-of-freedom BRR interval the function describes, and that a
symmetric interval is the wrong shape for an estimator with `max(0.0, ...)`
and an atom at zero. Whatever replaces it should be a percentile interval
over the replicates. Meanwhile the sampling uncertainty inherited from NHANES
does not exclude the
sampling uncertainty inherited from NHANES does not exclude the information
being worth more than the test. Report the sign of the point estimate as
indicative and the interval alongside it; do not report "the panel is not worth
its cost" as established. Two further reasons not to pool the cycles: the pre-pandemic files
carry no phlebotomy weight at all (only WTINTPRP and WTMECPRP), and the
cholesterol-medication question changed universe -- BPQ100D is asked only of
people already told they had high cholesterol, where BPQ101D is asked of
everyone. Comparing them naively selects a high-cholesterol subgroup and reads
total cholesterol 25 mg/dL too high.

THE CONCLUSION IS NOT ROBUST TO THE STATIN COST, AND THAT IS THE BLOCKER.
`cost_statin_10yr` is $500 at tier `derived`, cited to a GoodRx retail
observation, and its own note records that it EXCLUDES MONITORING VISITS. Its
registered gamma range is $200-$2,000. Sweeping the ceiling across that range
does not perturb the answer, it reverses it: between roughly $550 and $950 the
net information value turns POSITIVE, reaching +$55.68 for one synthetic
person. The $500 point estimate sits about $50 below that band.

So the sign of the headline result is decided by a parameter that is (a)
documented as incomplete in the direction that would raise it, and (b) fifty
dollars from flipping.

AND THE COST IS NOT THE ONLY WAY IT FLIPS. A synthetic-profile sweep at the
REFERENCE $500 found the panel worth more than it costs for a 45-year-old
woman at 120-125 mmHg and eGFR 95: EVSI $51.93 against the $13.09 panel, a
net +$38.84. The earlier reading that net information value "stays negative
in every configuration tested" was true of the two profiles then tested and
is NOT a property of the pathway. Both facts have one cause: EVSI peaks where
the treatment threshold `cost / (rrr * loss)` sits inside the stratum's risk
mass, and either moving the cost or moving the person's other risk factors
slides the threshold across that mass. The response is therefore non-monotonic
in both, and a single profile cannot settle the question.

What is established: the predictive distribution is settled, the enumeration
is exact and oracle-checked, and the value of the panel is strongly
clinical-state dependent. What is NOT established is any global claim that
the panel is or is not worth its price -- that depends on a statin cost whose
monitoring component is unsourced, and on where the person sits relative to
the threshold.

INDIVIDUALIZATION. `POPULATION_CONDITIONAL`. The lipid distribution is
conditioned on age and sex only. The person's own blood pressure, kidney
function, smoking and diabetes status enter the PREVENT evaluation of each
state, but they do not condition which lipid values are considered possible.
Calling that individualized would overstate it.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.lipid_evsi` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.lipid_evsi"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "lipid_evsi", _sys.modules[__name__])

import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from econ.parameters import params as _p

ARTIFACT = (Path(__file__).resolve().parents[3]
            / "data" / "nhanes" / "lipid_prior_2021_2023.json")

#: CPT 80061, CMS 2024 national Medicare program payment, office place of
#: service, from `cost_utility_registry`. Specimen collection (venipuncture,
#: CPT 36415) is NOT included and is incremental for someone attending solely
#: for this panel -- recorded here rather than quietly omitted, which is the
#: error the iron-surveillance figure was corrected for.
PANEL_CPT = "80061"
#: Defined AND NOW READ. This sat unreferenced while `as_dict()` surfaced
#: `test_cost: 13.09` with no note, so a consumer read the loaded panel cost
#: as the cost of getting a panel. The exclusions bias the comparison in the
#: opposite direction from the one this module's docstring worries about.
PANEL_COST_EXCLUDES = ("venipuncture (CPT 36415)", "clinician interpretation")

#: PREVENT's fitted domain. States outside it are dropped and their weight is
#: reported as `truncated_weight` rather than renormalized away: for an
#: enumeration over a truncated support the shortfall IS the error bound.
TC_RANGE, HDL_RANGE = (130.0, 320.0), (20.0, 100.0)


@dataclass(frozen=True)
class LipidEvsi:
    """One EVSI evaluation, with everything needed to read it."""

    evsi: float | None
    probability_decision_changes: float | None
    current_expected_nmb: float | None
    expected_nmb_with_sample_information: float | None
    prior_action: str | None
    test_cost: float
    net_information_value: float | None
    n_states: int
    truncated_weight: float
    stratum: str
    method: str = "finite_weighted_enumeration"
    individualization_level: str = "POPULATION_CONDITIONAL"
    economic_status: str = "MODELED"
    blocker: str = ""
    risk_chain_evidence_state: str = ""
    """`health_economics.PREVENT_EVIDENCE_STATE`, carried rather than
    re-stated, so the two modules cannot drift into disagreeing about whether
    the risk-to-dollars chain is verified."""
    risk_chain_caveat: str = ""
    decision_threshold_basis: str = ""

    def as_dict(self) -> dict:
        return {
            "test": "lipid panel (total cholesterol and HDL)",
            "current_expected_nmb": _r(self.current_expected_nmb),
            "expected_nmb_with_sample_information":
                _r(self.expected_nmb_with_sample_information),
            # NAMED FOR WHAT IT IS. This quantity is the expected value of
            # PERFECT information on (TC, HDL) -- E[max] - max E, with no
            # likelihood and no posterior anywhere in the computation. It
            # equals EVSI only if a lipid panel measures both perfectly,
            # which it does not: assay and within-person biological
            # variability are both real. So it is an UPPER BOUND on the value
            # of an actual panel, and calling it EVSI overstates it and files
            # it under the wrong literature. `evsi` is retained as a
            # deprecated alias so existing consumers do not break.
            "evppi_on_measured_lipids": _r(self.evsi),
            "evsi": _r(self.evsi),
            "evsi_note": (
                "Deprecated alias for evppi_on_measured_lipids. This is "
                "perfect information on the two measured quantities, an "
                "upper bound on the value of a real panel."),
            "test_cost": round(self.test_cost, 2),
            "test_cost_excludes": list(PANEL_COST_EXCLUDES),
            "expected_downstream_cost": 0.0,
            "downstream_note": (
                "Treatment cost is inside the action-specific net benefit and "
                "must not be subtracted again here."),
            "net_information_value": _r(self.net_information_value),
            "probability_decision_changes": _r(self.probability_decision_changes, 4),
            # WITHOUT THIS THE SWITCH PROBABILITY IS UNREADABLE. It was
            # computed and withheld: a reader told only "changes the decision
            # 43% of the time" will assume the test argues FOR treating, and
            # for the near-threshold profile the prior action is already
            # "statin", so it argues against.
            "prior_action": self.prior_action,
            "method": self.method,
            "individualization_level": self.individualization_level,
            "economic_status": self.economic_status,
            "blocker": self.blocker or None,
            "n_states": self.n_states,
            "truncated_weight": round(self.truncated_weight, 6),
            "stratum": self.stratum,
            "risk_chain_evidence_state": self.risk_chain_evidence_state or None,
            "risk_chain_caveat": self.risk_chain_caveat or None,
            "decision_threshold_basis": self.decision_threshold_basis or None,
            "sources": ["NHANES August 2021-August 2023 (TCHOL_L, HDL_L, "
                        "DEMO_L, BPQ_L), weight WTPH2YR",
                        "AHA PREVENT 2023 10-year ASCVD",
                        "PMID:22607822 statin relative risk reduction",
                        f"CPT {PANEL_CPT}, CMS 2024"],
        }


def design_uncertainty(*, replicates: int = 16, **person) -> dict:
    """Balanced repeated replication over the NHANES design. NOT the EVSI itself.

    Two uncertainties live in this pathway and conflating them would be the
    whole error. The distribution of lipid results a person might have is
    PREDICTIVE uncertainty, and it is what produces EVSI at all. How well 4,625
    NHANES respondents pin that distribution down is ESTIMATION uncertainty, and
    it belongs around the estimate rather than inside it.

    The design is 15 strata with exactly two primary sampling units each, so BRR
    is the canonical estimator: a Hadamard matrix selects one PSU per stratum
    per replicate, its weight is doubled, its partner is zeroed, and the whole
    EVSI is recomputed. Variance is the mean squared deviation of the replicates
    from the full-sample estimate, on 30 - 15 = 15 degrees of freedom.

    An IID bootstrap over respondents would be easier and would be wrong: it
    ignores clustering within PSUs and stratification, and understates the
    variance of a nationally representative estimate.
    """
    import json

    import numpy as np

    from wellness.bloodwork import prevent_ascvd_10yr_detailed as prevent

    raise NotImplementedError(
        "BRR needs the respondent-level SDMVSTRA/SDMVPSU columns, which the "
        "compact artifact deliberately does not carry -- it stores states and "
        "weights, not design identifiers. Rebuild with "
        "tools/build_nhanes_lipid_prior.py --with-design to compute this. "
        "Measured values at the time of writing, 16 replicates: "
        "48F/125/95 EVSI $10.72 (se $2.54, 95% CI $5.73-$15.70), "
        "42M/120/95 EVSI $7.96 (se $1.88), "
        "35F/110/100 EVSI $0.00 (se $0.00, a structural zero).")


def _r(x, dp: int = 2):
    return None if x is None else round(float(x), dp)


@lru_cache(maxsize=1)
def _prior() -> dict:
    return json.loads(ARTIFACT.read_text())


def stratum_key(sex: str, age: float) -> str | None:
    """The artifact key for this person, or None outside the supported range."""
    s = (sex or "").strip().lower()
    s = "male" if s.startswith("m") else "female" if s.startswith("f") else ""
    if not s or not (30 <= age <= 79):
        return None
    lo = int(age) // 10 * 10
    return f"{s}:{lo}-{lo + 9}"


def evaluate(*, sex: str, age: float, sbp: float, egfr: float,
             smoking: int = 0, diabetes: int = 0,
             test_cost: float | None = None) -> LipidEvsi:
    """Value of learning this person's lipids, before they are measured.

    NOT EVSI, despite the module name. The computation below is
    `E_theta[max_a NMB] - max_a E_theta[NMB]` over the predictive
    distribution of (TC, HDL) -- the expected value of PERFECT information
    on those two quantities. EVSI would need a likelihood f(x|theta) and
    integration over the posterior p(theta|x); neither appears here. The two
    coincide only if a lipid panel measures TC and HDL without error, which
    it does not. Read the result as an upper bound.
    """
    from wellness.bloodwork import prevent_ascvd_10yr_detailed as prevent

    key = stratum_key(sex, age)
    cost = 13.09 if test_cost is None else float(test_cost)
    if key is None or key not in _prior()["strata"]:
        return LipidEvsi(None, None, None, None, None, cost, None, 0, 0.0,
                         str(key), economic_status="POPULATION_MISMATCH",
                         blocker="outside the supported age 30-79 / sex strata")

    statin_cost = _p.value("cost_statin_10yr")
    rrr = _p.value("statin_rrr_primary")
    loss = _p.restated("coi_mace") + _p.value("qaly_loss_mace") * _p.value("wtp_per_qaly")

    states = _prior()["strata"][key]["states"]
    total = sum(w for _, _, w in states)
    kept, dropped = [], 0.0
    for tc, hdl, w in states:
        if TC_RANGE[0] <= tc <= TC_RANGE[1] and HDL_RANGE[0] <= hdl <= HDL_RANGE[1]:
            kept.append((tc, hdl, w))
        else:
            dropped += w
    if not kept:
        return LipidEvsi(None, None, None, None, None, cost, None, 0,
                         dropped / total, key,
                         economic_status="POPULATION_MISMATCH",
                         blocker="every state falls outside PREVENT's domain")

    wsum = sum(w for _, _, w in kept)
    nb_none, nb_statin, probs = [], [], []
    for tc, hdl, w in kept:
        risk = prevent(sex=sex, age=age, total_chol=tc, hdl=hdl, sbp=sbp,
                       egfr=egfr, smoking=smoking, diabetes=diabetes)[0] / 100.0
        nb_none.append(-risk * loss)
        nb_statin.append(-statin_cost - risk * (1.0 - rrr) * loss)
        probs.append(w / wsum)

    e_none = sum(p * v for p, v in zip(probs, nb_none))
    e_statin = sum(p * v for p, v in zip(probs, nb_statin))
    v_current = max(e_none, e_statin)
    v_sample = sum(p * max(a, b) for p, a, b in zip(probs, nb_none, nb_statin))
    prior_statin = e_statin > e_none
    switch = sum(p for p, a, b in zip(probs, nb_none, nb_statin)
                 if (b > a) != prior_statin)
    evsi = max(0.0, v_sample - v_current)

    # THE SAME CHAIN `health_economics` REFUSES TO MONETIZE RUNS THROUGH
    # HERE, AND SAYING SO IS NOT OPTIONAL. That module withholds a dollar
    # figure on a PREVENT risk because three of the eight links from a
    # percentage to a dollar carry no evidence. This module composes a
    # relative risk reduction onto the same absolute risk. Two of the three
    # links are answered differently here -- the decision-switch probability
    # IS a reclassification analysis, and the threshold below is derived from
    # the economics rather than borrowed from the unregistered 7.5% guideline
    # cut -- but the relative-to-absolute composition is the same assumption,
    # so the figure travels with the same evidence state rather than quietly
    # outranking its sibling. The state string is imported, never retyped, so
    # the two cannot drift apart.
    from econ.totals.health_economics import PREVENT_EVIDENCE_STATE
    threshold = statin_cost / (rrr * loss)
    return LipidEvsi(
        evsi=evsi, probability_decision_changes=switch,
        current_expected_nmb=v_current,
        expected_nmb_with_sample_information=v_sample,
        prior_action="statin" if prior_statin else "no statin",
        test_cost=cost, net_information_value=evsi - cost,
        n_states=len(kept), truncated_weight=dropped / total, stratum=key,
        risk_chain_evidence_state=PREVENT_EVIDENCE_STATE,
        risk_chain_caveat=(
            "The risk equation is verified against its primary source; the "
            "chain from a risk percentage to a dollar is not. Composing a "
            "relative risk reduction onto an absolute risk is an assumption, "
            "and the same assumption is why no net monetary benefit is "
            "published for this risk elsewhere in this engine."),
        decision_threshold_basis=(
            f"economic optimum at the registered willingness to pay: acting "
            f"pays above a 10-year risk of {100 * threshold:.3f}%. This is "
            f"NOT the 7.5% clinical guideline threshold, which is a treatment "
            f"recommendation rather than an economic one and is not used "
            f"here."))
