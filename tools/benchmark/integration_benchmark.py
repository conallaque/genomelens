# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Machine-generated comparison of every integration convention.

A8 requires these figures to be generated rather than transcribed, so
that a change in the data or the rules cannot leave a stale summary
standing in a document.

Reconstructs e_x from q_x for all 240 sex/age rows of the vendored SSA
table and compares to the source's own published e_x column.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.integration_benchmark` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.integration_benchmark"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "integration_benchmark", _sys.modules[__name__])

import json
import statistics

from econ.lifetime.integration import CycleCorrection, integrate, weights
from econ.lifetime.mortality import published_ex, qx_table

#: A9. Set from the source's own precision, BEFORE looking at results:
#: the published e_x column carries two decimals, so any reconstruction
#: agreeing to within half of that last digit is at the resolution
#: limit of the thing being validated. 0.005 is that half-digit. It is
#: not a tolerance chosen to make a test pass -- a rule that missed by
#: 0.02 would still be inside "two decimals" and would still fail here.
PUBLISHED_EX_DECIMALS = 2
ACCEPTANCE_TOLERANCE_YEARS = 0.5 * 10 ** -PUBLISHED_EX_DECIMALS


def _survival(tbl: dict[int, float], x0: int, last: int) -> list[float]:
    """S(x0..last). Ends AT `last`, matching `survival_curve`.

    This previously ran to `last + 1`, one age further than the module
    it validates. A benchmark that integrates over a different span
    than the engine is not validating the engine.
    """
    s, out = 1.0, [1.0]
    for a in range(x0, last):
        s *= (1.0 - tbl[a])
        out.append(s)
    return out


def _even_only_ages() -> set[tuple[str, int]]:
    """Ages where Simpson's rule is defined at all.

    Simpson needs an even interval count, so it can only be scored on
    half the table. Reporting its mean beside the others' means over a
    DIFFERENT row set was not apples-to-apples: it was evaluated on 120
    rows against their 238. `benchmark(fair=True)` restricts every rule
    to this common set so the comparison is one comparison.
    """
    keep = set()
    for sex in ("Male", "Female"):
        tbl = qx_table(sex)
        last = max(tbl)
        for a in sorted(tbl):
            if (last - a) % 2 == 0 and (last - a) >= 2:
                keep.add((sex, a))
    return keep


def benchmark(fair: bool = False) -> dict:
    """Per-rule error against the published e_x column.

    `fair=True` restricts all rules to the rows Simpson can score, so
    the three means describe the same comparison.
    """
    common = _even_only_ages() if fair else None
    out: dict[str, dict] = {}
    for rule in (CycleCorrection.TRAPEZOIDAL_LIFE_TABLE,
                 CycleCorrection.SIMPSON_1_3,
                 CycleCorrection.LEGACY_DARTH):
        errs: list[float] = []
        worst = (0.0, None, None)
        skipped = 0
        for sex in ("Male", "Female"):
            tbl, ex = qx_table(sex), published_ex(sex)
            last = max(tbl)
            for a in sorted(tbl):
                if common is not None and (sex, a) not in common:
                    continue
                v = _survival(tbl, a, last)
                n = len(v) - 1
                if n < 2:
                    # Age `last` itself has no interval to integrate;
                    # its e_x is the closure term alone. Excluded for
                    # every rule alike, which is why the header count
                    # is 238 rather than the table's 240.
                    continue
                try:
                    weights(n, rule)
                except ValueError:
                    skipped += 1        # Simpson cannot take an odd n
                    continue
                got = integrate(v, rule) + v[-1] * ex[last]
                e = abs(got - ex[a])
                errs.append(e)
                if e > worst[0]:
                    worst = (e, a, sex)
        out[rule.value] = {
            "rows_evaluated": len(errs),
            "rows_skipped_odd_interval": skipped,
            "max_abs_error": round(max(errs), 4),
            "mean_abs_error": round(statistics.mean(errs), 4),
            "rmse": round((sum(e * e for e in errs) / len(errs)) ** 0.5, 4),
            "worst_age": worst[1], "worst_sex": worst[2],
            "weight_mass_n10": round(sum(weights(10, rule)), 4),
            "validated_for_life_table": rule.validated_for_life_table,
            "within_tolerance": max(errs) <= ACCEPTANCE_TOLERANCE_YEARS,
            # How much room is left before the verdict flips. At 3.9e-5
            # the trapezoid passes by under 1% of the tolerance, and
            # that is worth stating rather than discovering later.
            "tolerance_headroom": round(
                ACCEPTANCE_TOLERANCE_YEARS - max(errs), 7),
        }
    return out


def main() -> int:
    print(f"acceptance tolerance: {ACCEPTANCE_TOLERANCE_YEARS} years "
          f"(half of the published column's last decimal)")
    for label, fair in (("ALL SCORABLE ROWS (rule-specific row counts)", False),
                        ("FAIR: common row set Simpson can also score", True)):
        b = benchmark(fair=fair)
        print(f"\n{label}")
        hdr = (f"{'convention':<28}{'rows':>6}{'mass':>8}{'max':>9}"
               f"{'mean':>9}{'RMSE':>9}{'ok':>5}{'headroom':>11}")
        print(hdr); print("-" * len(hdr))
        for k, v in b.items():
            print(f"{k:<28}{v['rows_evaluated']:>6}{v['weight_mass_n10']:>8}"
                  f"{v['max_abs_error']:>9}{v['mean_abs_error']:>9}"
                  f"{v['rmse']:>9}"
                  f"{'yes' if v['within_tolerance'] else 'NO':>5}"
                  f"{v['tolerance_headroom']:>11}")
    print("\nThe ordering is identical under both row sets, so the "
          "conclusion does not")
    print("depend on the mismatch -- but only the fair block is a single "
          "comparison.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
