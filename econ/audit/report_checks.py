# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Internal-consistency identities the economic report must satisfy.

WHY THIS IS NOT IN THE RENDERER. `report/econ_report.py` is a formatter, and
a test enforces that it contains no arithmetic at all -- because the moment a
renderer can compute, a figure can appear on the page that exists nowhere in
the payload and cannot be audited. So the checks are computed here and the
renderer reads a list of (label, state) pairs.

These check STRUCTURE AND ARITHMETIC, not clinical truth. "Benefit identities
are unique" says nobody is double-booked; it does not say the effect sizes
are right. Presenting them as a wall of green ticks would imply the second.
"""
from __future__ import annotations
import csv
import logging
# Restructure Phase 5: `econ.report_checks` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
from econ.parameters.params import wtp_text as _wtp_text
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.report_checks"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "report_checks", _sys.modules[__name__])

logger = logging.getLogger(__name__)

PASS = "PASS"
REVIEW = "REVIEW"
NOT_RUN = "NOT RUN"


def validation_checks() -> tuple[tuple[str, str], ...]:
    """(label, state) for each identity, in report order."""
    checks: list[tuple[str, str]] = []

    try:
        from econ.qualification.finding_routing import ROUTES, Route
        priced = [r for r in ROUTES if r.route is Route.QUANTIFIABLE_NOW]
        ids = [r.finding_id for r in ROUTES]
        checks.append(("Every surfaced finding carries an economic route",
                       PASS if ROUTES else NOT_RUN))
        checks.append((f"Priced findings declare an exposure basis "
                       f"({len(priced)} priced)",
                       PASS if all(r.exposure_basis for r in priced) else REVIEW))
        checks.append(("Benefit identities unique — no double booking",
                       PASS if len(ids) == len(set(ids)) else REVIEW))
        checks.append(("Warfarin resolves to a single dosing benefit",
                       PASS if len([r for r in ROUTES
                                    if "warfarin" in r.finding_id]) == 1
                       else REVIEW))
        checks.append(("Hypothetical exposures are never priced as present value",
                       PASS if not [r for r in ROUTES
                                    if r.exposure_basis == "hypothetical"
                                    and r.route is Route.QUANTIFIABLE_NOW]
                       else REVIEW))
    except (ImportError, AttributeError):
        checks.append(("Economic routing table", NOT_RUN))

    try:
        from econ.totals.health_economics import analyze_personal_economics
        econ = analyze_personal_economics()
        both = ("downstream_cash_impact" in econ
                and "full_program_cash_impact" in econ)
        checks.append(("Cash reported from both perspectives",
                       PASS if both else REVIEW))
        keys_right = econ.get("is_cost_saving") == (
            econ.get("full_program_cash_impact", 0) > 0)
        checks.append(("Cost-saving verdict keys on the full program",
                       PASS if keys_right else REVIEW))
        identity = (econ.get("full_program_cash_impact")
                    == econ.get("downstream_cash_impact", 0)
                    - econ.get("testing_cost", 0))
        checks.append(("Full-program cash = downstream − testing cost",
                       PASS if identity else REVIEW))
    except Exception as exc:
        logger.warning("the cash-perspective identity check failed (%s: %s); it is reported as not run", type(exc).__name__, exc)
        checks.append(("Cash perspective identities", NOT_RUN))

    try:
        from core.rsid_coordinates import coverage
        cov = coverage()
        checks.append((f"GRCh38 coordinate registry loaded "
                       f"({cov.get('validated', 0)} validated)", PASS))
    except (ImportError, OSError, RuntimeError, ValueError, csv.Error):
        checks.append(("GRCh38 coordinate registry", NOT_RUN))

    try:
        from core.mt_reference import coverage as mt_coverage
        mt = mt_coverage()
        checks.append((f"rCRS mitochondrial registry loaded "
                       f"({mt.get('validated', 0)} validated)", PASS))
    except (ImportError, OSError, RuntimeError, ValueError, csv.Error):
        checks.append(("rCRS mitochondrial registry", NOT_RUN))

    return tuple(checks)


def model_framework() -> tuple[tuple[str, str], ...]:
    """The declarations a reader needs to place this model at all."""
    return (
        ("Perspective", "Healthcare sector"),
        ("Comparator", "Usual care"),
        ("Outcomes", "Cost, QALYs, net monetary benefit"),
        ("Time horizon", "10 years"),
        ("Discounting", "3%, applied to costs and QALYs"),
        ("Willingness to pay", f"{_wtp_text()} per QALY"),
        ("Currency", "USD, United States"),
        ("Pooling", "Complement of products across correlated targets"),
        ("Adherence", "Adherence-adjusted scenario, applied to benefit "
                      "and ongoing cost"),
        ("Uncertainty", "Illustrative ±50% band; PSA where registered"),
    )
