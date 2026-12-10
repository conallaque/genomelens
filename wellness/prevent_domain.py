# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The input domain AHA PREVENT was fitted on, and refusal outside it.

VERIFIED AGAINST THE AUTHORITATIVE IMPLEMENTATION, not assumed. Every bound
below was read out of `AHAprevent` v1.0.0 -- the R package written by the
paper's own authors (Krishnan, Petito, Huang, Khan) -- at the lines cited per
row. That package returns `NA` rather than a number outside these ranges,
and this module implements the same semantics.

WHY THIS EXISTS. The repository verified all 40 PREVENT coefficients against
Khan et al.'s supplemental Table S12.A and then went on computing a risk
percentage for a 25-year-old with an SBP of 260. A verified equation
extrapolated outside its derivation cohort is still an extrapolation, and it
was indistinguishable in the output from an in-domain estimate.

THE COUNT MATTERED. A previous pass recorded three constrained inputs -- total
cholesterol, HDL-C, SBP. Reading the source found TEN, and two surprises:

  * eGFR is constrained to `> 0`, not to the 60/90 spline knots. The knots
    are a functional form, not a domain.
  * BMI's 18.5-40 bound applies ONLY to the heart-failure model. It does not
    constrain ASCVD, and enforcing it here would refuse valid estimates.
    (`AHA_prevent_equations.R:388` sets only the HF outputs to NA.)

REFUSAL IS NOT CLIPPING. This module never substitutes a boundary value, clips,
or extrapolates. The published source does not specify such handling, so
inventing it would be a silent model change. The offending field and its
value are always named.

Layer: wellness, beside the PREVENT equation in `wellness/bloodwork.py` that it guards. Moved from
`econ/pathways/cardio/` on 2026-11-15; `econ.pathways.cardio.prevent_domain` and `econ.prevent_domain` are aliases.
"""
from __future__ import annotations
from dataclasses import dataclass, field

from core.unestablished import Unestablished

#: Continuous bounds, inclusive, as enforced by `AHAprevent` v1.0.0 for the
#: 10-year ASCVD base model. `(low, high, source_line)`.
CONTINUOUS_BOUNDS: dict[str, tuple[float, float, str]] = {
    "age": (30.0, 79.0, "AHA_prevent_equations.R:356-361"),
    "total_chol": (130.0, 320.0, "AHA_prevent_equations.R:364"),
    "hdl": (20.0, 100.0, "AHA_prevent_equations.R:367"),
    "sbp": (90.0, 200.0, "AHA_prevent_equations.R:370"),
}

#: eGFR is bounded below only, and strictly: `is.na(egfr) | egfr <= 0`.
EGFR_SOURCE = "AHA_prevent_equations.R:379"

#: Inputs the source requires to be numeric and in {0, 1}.
BINARY_INPUTS: dict[str, str] = {
    "diabetes": "AHA_prevent_equations.R:373",
    "smoking": "AHA_prevent_equations.R:376",
    "bp_treated": "AHA_prevent_equations.R:382",
    "statin": "AHA_prevent_equations.R:385",
}

#: Accepted sex encodings. The source takes numeric {0, 1} (0 = male,
#: 1 = female, `AHA_prevent_equations.R:60-63, 99`); this repository's public
#: signature takes "F"/"M". Both are accepted, nothing else is.
SEX_CODES: dict[str, str] = {"F": "F", "M": "M", "0": "M", "1": "F",
                             "FEMALE": "F", "MALE": "M"}

#: BMI constrains the HF model only. Recorded so the omission is deliberate
#: and greppable rather than looking like an oversight.
BMI_BOUNDS_HF_ONLY = (18.5, 40.0, "AHA_prevent_equations.R:388")

#: Values inside a field's type but impossible for a living human. Separated
#: from OUT_OF_DOMAIN because the remedy differs: out-of-domain means the
#: model does not apply, impossible means the datum is wrong.
IMPOSSIBLE: dict[str, tuple[float, float]] = {
    "age": (0.0, 130.0),
    "total_chol": (0.0, 2000.0),
    "hdl": (0.0, 500.0),
    "sbp": (0.0, 400.0),
    "egfr": (0.0, 300.0),
}


@dataclass(frozen=True)
class DomainViolation:
    """One refused input. Machine-readable, with the value named."""

    field_name: str
    value: object
    reason: Unestablished
    detail: str
    source: str = ""

    def as_dict(self) -> dict:
        return {"field": self.field_name, "value": _safe(self.value),
                "reason": self.reason.value, "detail": self.detail,
                "source": self.source}


def _safe(v) -> object:
    """Never let an un-serialisable input into a payload."""
    return v if isinstance(v, (int, float, str, bool, type(None))) else repr(v)


@dataclass(frozen=True)
class DomainCheck:
    """The verdict for one candidate PREVENT call."""

    violations: tuple[DomainViolation, ...] = field(default_factory=tuple)
    normalised_sex: str = ""

    @property
    def ok(self) -> bool:
        return not self.violations

    @property
    def worst_reason(self) -> Unestablished | None:
        """The reason to report. Missing data outranks an out-of-domain
        value: if the datum was never supplied, that is the first thing to
        say about it."""
        if not self.violations:
            return None
        order = (Unestablished.INVALID_TYPE,
                 Unestablished.BIOLOGICALLY_IMPOSSIBLE,
                 Unestablished.MISSING, Unestablished.UNKNOWN,
                 Unestablished.OUT_OF_DOMAIN)
        for r in order:
            if any(v.reason is r for v in self.violations):
                return r
        return self.violations[0].reason

    @property
    def refusal_detail(self) -> str:
        return "; ".join(
            f"{v.field_name}={_safe(v.value)} ({v.reason.value}: {v.detail})"
            for v in self.violations)

    def as_dict(self) -> dict:
        return {"ok": self.ok,
                "reason": self.worst_reason.value if self.worst_reason
                else None,
                "detail": self.refusal_detail,
                "violations": [v.as_dict() for v in self.violations],
                "normalised_sex": self.normalised_sex,
                "rule": ("AHA PREVENT is not calculated outside the domain "
                         "it was fitted on. Inputs are never clipped, "
                         "extrapolated or replaced by a boundary value: the "
                         "published source specifies no such handling.")}


def _numeric(name, value, out: list) -> float | None:
    """Separate MISSING from UNKNOWN from INVALID_TYPE, per §8."""
    if value is None:
        out.append(DomainViolation(name, value, Unestablished.MISSING,
                                   "not supplied"))
        return None
    if isinstance(value, bool):
        # bool is an int in Python; for a continuous field it is a type error
        out.append(DomainViolation(name, value, Unestablished.INVALID_TYPE,
                                   "boolean supplied for a numeric field"))
        return None
    if isinstance(value, str):
        s = value.strip()
        if s.lower() in ("", "unknown", "unk", "n/a", "na", "not reported"):
            out.append(DomainViolation(name, value, Unestablished.UNKNOWN,
                                       "supplied as an explicit unknown"))
            return None
        try:
            return float(s)
        except ValueError:
            out.append(DomainViolation(
                name, value, Unestablished.INVALID_TYPE,
                "not parseable as a number"))
            return None
    if not isinstance(value, (int, float)):
        out.append(DomainViolation(name, value, Unestablished.INVALID_TYPE,
                                   f"{type(value).__name__} is not numeric"))
        return None
    f = float(value)
    if f != f:  # NaN
        out.append(DomainViolation(name, value, Unestablished.UNKNOWN,
                                   "NaN"))
        return None
    return f


def check_domain(*, sex, age, total_chol, hdl, sbp, egfr,
                 diabetes=0, smoking=0, bp_treated=0, statin=0) -> DomainCheck:
    """Verify every input against the domain `AHAprevent` v1.0.0 enforces."""
    v: list[DomainViolation] = []

    # ── sex: numeric {0,1} in the source, "F"/"M" in this repo ──────────
    norm = ""
    if sex is None:
        v.append(DomainViolation("sex", sex, Unestablished.MISSING,
                                 "not supplied", "AHA…R:99"))
    else:
        key = str(sex).strip().upper()
        if key in SEX_CODES:
            norm = SEX_CODES[key]
        else:
            # The old code did `(sex or "").upper()[:1]`, so "Fnord" became
            # "F" and was silently scored as female. A prefix match on an
            # unrecognized token is a guess, not a normalization.
            v.append(DomainViolation(
                "sex", sex, Unestablished.INVALID_TYPE,
                f"unrecognized; accepted: {sorted(set(SEX_CODES))}",
                "AHA_prevent_equations.R:99"))

    # ── continuous inputs ───────────────────────────────────────────────
    vals: dict[str, float | None] = {}
    for name, raw in (("age", age), ("total_chol", total_chol),
                      ("hdl", hdl), ("sbp", sbp), ("egfr", egfr)):
        vals[name] = _numeric(name, raw, v)

    for name, (lo, hi) in IMPOSSIBLE.items():
        f = vals.get(name)
        if f is not None and not (lo <= f <= hi):
            v.append(DomainViolation(
                name, f, Unestablished.BIOLOGICALLY_IMPOSSIBLE,
                f"outside {lo}-{hi}, impossible for a living human"))
            vals[name] = None  # do not also report it as out-of-domain

    for name, (lo, hi, src) in CONTINUOUS_BOUNDS.items():
        f = vals.get(name)
        if f is not None and not (lo <= f <= hi):
            v.append(DomainViolation(
                name, f, Unestablished.OUT_OF_DOMAIN,
                f"PREVENT was fitted on {lo}-{hi}", src))

    egfr_f = vals.get("egfr")
    if egfr_f is not None and egfr_f <= 0:
        v.append(DomainViolation(
            "egfr", egfr_f, Unestablished.OUT_OF_DOMAIN,
            "the source requires egfr > 0", EGFR_SOURCE))

    # ── binary inputs ───────────────────────────────────────────────────
    for name, raw in (("diabetes", diabetes), ("smoking", smoking),
                      ("bp_treated", bp_treated), ("statin", statin)):
        src = BINARY_INPUTS[name]
        if raw is None:
            v.append(DomainViolation(name, raw, Unestablished.MISSING,
                                     "not supplied", src))
            continue
        if isinstance(raw, bool):
            continue  # True/False are unambiguously 1/0
        try:
            f = float(raw)
        except (TypeError, ValueError):
            v.append(DomainViolation(name, raw, Unestablished.INVALID_TYPE,
                                     "not numeric", src))
            continue
        if f not in (0.0, 1.0):
            v.append(DomainViolation(
                name, raw, Unestablished.INVALID_TYPE,
                "the source requires a value in {0, 1}", src))

    return DomainCheck(tuple(v), norm)
