# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Propagate the uncertainty that is published, and refuse to invent any.

THE RESULT OF THIS MODULE IS UNCOMFORTABLE AND IS THE POINT. The two
pathways carrying a defensible monetary value publish NO component
uncertainty -- one reports only a probability of dominance, the other
only a ratio. The pathways that DO publish intervals are the ones the
monetization gates rejected as null. So a probabilistic analysis can be
run precisely where there is nothing to report, and cannot be run where
there is.

That inversion is worth stating plainly rather than papering over,
because the obvious move -- assume a standard error, sample it, and
publish a credible interval -- would decorate the exact figures whose
dispersion nobody measured. A simulated interval around an invented
standard error is not uncertainty analysis; it is a picture of an
assumption.

THE FITTING RULES ARE CONVENTIONS, NOT FINDINGS, and are labeled so.
Beta for probabilities and utilities because both are bounded on the
unit interval; Gamma for costs because they are positive and
right-skewed; log-normal for ratios because a ratio is positive and its
logarithm is roughly symmetric; Normal for a difference that can take
either sign. Each is a defensible default and none is an empirical
claim about these parameters.

WHERE AN INTERVAL CROSSES ONE, SAMPLING DOES NOT RESCUE IT. A relative
risk whose interval spans unity will produce simulated draws on both
sides of no-effect, and the fraction favoring the intervention is a
restatement of the original p-value, not new information.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.psa_eligibility` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.psa_eligibility"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "psa_eligibility", _sys.modules[__name__])

import math
from dataclasses import dataclass
from enum import Enum

Z_95 = 1.959963984540054


class Family(str, Enum):
    """Which distribution, and why it is the default for that quantity."""

    BETA = "beta"
    GAMMA = "gamma"
    LOGNORMAL = "lognormal"
    NORMAL = "normal"

    @property
    def rationale(self) -> str:
        return {
            "beta": "bounded on the unit interval, as probabilities and "
                    "utilities are",
            "gamma": "positive and right-skewed, as costs are",
            "lognormal": "positive with a roughly symmetric logarithm, "
                         "as ratios are",
            "normal": "unbounded in either direction, as a difference "
                      "between two arms is",
        }[self.value]

    @property
    def is_a_convention(self) -> bool:
        """Always. These are defensible defaults, not measurements."""
        return True


@dataclass(frozen=True)
class Fitted:
    family: Family
    parameters: dict[str, float]
    derived_from: str

    def summary(self) -> str:
        ps = ", ".join(f"{k}={v:.6g}" for k, v in self.parameters.items())
        return f"{self.family.value}({ps})"


def se_from_ci(lo: float, hi: float) -> float:
    """Standard error of a NORMAL quantity from its 95% interval."""
    return (hi - lo) / (2.0 * Z_95)


def fit_lognormal_from_ratio(point: float, lo: float, hi: float) -> Fitted:
    """A ratio and its interval. Sigma comes from the LOG interval.

    Taking the arithmetic width would be the classic error: a ratio's
    interval is asymmetric on the natural scale and symmetric on the log
    scale, which is the whole reason the log-normal is used.
    """
    if min(point, lo, hi) <= 0:
        raise ValueError("a ratio and its bounds must be positive")
    sigma = (math.log(hi) - math.log(lo)) / (2.0 * Z_95)
    return Fitted(Family.LOGNORMAL,
                  {"mu": math.log(point), "sigma": sigma},
                  f"95% interval {lo} to {hi} on the log scale")


def fit_normal_from_ci(point: float, lo: float, hi: float) -> Fitted:
    return Fitted(Family.NORMAL, {"mean": point, "sd": se_from_ci(lo, hi)},
                  f"95% interval {lo} to {hi}")


def fit_beta_from_mean_se(mean: float, se: float) -> Fitted:
    """Method of moments. Fails loudly when the variance is impossible.

    A Beta cannot have a variance at or above mean x (1 - mean), and a
    reported standard error that large means the quantity was not
    really a bounded proportion -- silently clamping it would hide that.
    """
    if not 0.0 < mean < 1.0:
        raise ValueError("a Beta mean must lie strictly inside (0, 1)")
    var = se ** 2
    ceiling = mean * (1.0 - mean)
    if var >= ceiling:
        raise ValueError(
            f"variance {var:.6g} is at or above the Beta ceiling "
            f"{ceiling:.6g}; this quantity is not a bounded proportion")
    alpha = mean * (ceiling / var - 1.0)
    return Fitted(Family.BETA, {"alpha": alpha,
                                "beta": alpha * (1.0 - mean) / mean},
                  "method of moments from a mean and standard error")


def fit_gamma_from_mean_se(mean: float, se: float) -> Fitted:
    """Method of moments. Costs are positive, so the mean must be."""
    if mean <= 0 or se <= 0:
        raise ValueError("a Gamma mean and standard error must be positive")
    var = se ** 2
    return Fitted(Family.GAMMA, {"shape": mean ** 2 / var,
                                 "scale": var / mean},
                  "method of moments from a mean and standard error")


def interval_crosses_no_effect(lo: float, hi: float,
                               null_value: float = 1.0) -> bool:
    """True when sampling would straddle no-effect in both directions."""
    return lo < null_value < hi


@dataclass(frozen=True)
class PsaEligibility:
    """Whether a pathway can carry a probabilistic analysis at all."""

    pathway: str
    has_published_component_uncertainty: bool
    has_effect_interval: bool
    effect_crosses_no_effect: bool | None
    verdict: str

    @property
    def can_run_honestly(self) -> bool:
        return self.has_published_component_uncertainty


ELIGIBILITY: dict[str, PsaEligibility] = {
    "clopidogrel": PsaEligibility(
        "clopidogrel", False, True, True,
        "MONETIZED BUT NOT ANALYSABLE. The economic evaluation reports a "
        "probability of dominance and no interval on either component, "
        "so there is nothing to sample. Its effect evidence does carry "
        "an interval, and that interval crosses one."),
    "abacavir": PsaEligibility(
        "abacavir", False, False, None,
        "MONETIZED BUT NOT ANALYSABLE. Only a ratio is published, with "
        "no dispersion on cost or on health."),
    "thiopurines_azathioprine_6_mercaptopurine": PsaEligibility(
        "thiopurines_azathioprine_6_mercaptopurine", True, True, True,
        "ANALYSABLE AND ALREADY NULL. Both components publish intervals "
        "that straddle zero, so a simulation would restate the null it "
        "was given rather than resolve it."),
    "codeine_antidepressant_metabolism": PsaEligibility(
        "codeine_antidepressant_metabolism", True, False, None,
        "ANALYSABLE AND ALREADY NULL. The health difference publishes an "
        "interval straddling zero at both timepoints."),
    "warfarin_dosing": PsaEligibility(
        "warfarin_dosing", False, True, False,
        "EFFECT ONLY. The trial effect has an interval excluding one, "
        "but no economic evaluation supplies components to attach it to."),
}


def audit() -> dict:
    e = ELIGIBILITY
    return {
        "pathways_examined": len(e),
        "analysable": sorted(k for k, v in e.items() if v.can_run_honestly),
        "monetised_but_not_analysable": sorted(
            k for k, v in e.items()
            if not v.can_run_honestly and "MONETIZED" in v.verdict),
        "analysable_but_already_null": sorted(
            k for k, v in e.items()
            if v.can_run_honestly and "NULL" in v.verdict),
        "families_are_conventions": all(f.is_a_convention for f in Family),
        "psa_would_add_information": False,
        "why": ("the pathways with published dispersion are already null, "
                "and the pathways carrying a value publish none; "
                "simulating the latter would decorate an invented "
                "standard error"),
    }
