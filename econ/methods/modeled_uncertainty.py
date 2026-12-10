# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Row-level uncertainty for the modeled total, from ranges the SOURCES print.

Overnight audit brief, 2026-09-26: represent uncertainty rather than hide it.
Every range below was extracted with its location in
~/cleanroom-review/headline-rework/research/uncertainty_by_row.md: 95% credible
ranges, PSA standard errors, printed one-way ranges, or (graded C/D there) the
range a printed input implies. Units: carrier rows per carrier identified,
cost net of the test in the source's currency year; decision rows per patient
tested before any carrier-share division; ryr1_anesthesia and
carbamazepine_b1502 give the QALY term as a multiplier on the point.

METHOD. Each draw rescales a row's published value by value(draw) /
value(point), value = QALY x WTP - cost x price factor, so exposure, carrier
share, discounting and uptake cancel and the row keeps its own structure:
they are held at their points, and each ranged row lists what it holds
(`held`). QALY and cost are drawn from triangular(low, point, high), the
point as the mode; clopidogrel's QALY and cost share one quantile
(`_CORRELATED`), every other decision draws them independently. ONE DRAW PER
DECISION PER ITERATION: every window of a decision (the next 10 years and
the years after) takes the same quantiles, pushed through its own range, so
the two halves of one value move together (L1-01, 2026-11-19). Decisions are
independent; the Lynch rows draw through their own model on their own
stream. A row with no printed range is held at its point and listed, with
the share of each tier's value such rows carry. Each tier reports its
probabilistic mean beside its point (they differ where a printed range is
asymmetric about its point, and the ranges that cause it are named) and
batch-means Monte Carlo standard errors of its 5th and 95th percentiles.
Deterministic: a fixed seed. Parameter uncertainty only; structural
uncertainty (estimand, transfer, horizon) is carried by each row's status.
"""
from __future__ import annotations

# Restructure Phase 5: `econ.modeled_uncertainty` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.modeled_uncertainty"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "modeled_uncertainty", _sys.modules[__name__])

import math
import random
import statistics

from econ.parameters.params import wtp_grid

RANGES: dict = {
 "abacavir": {
  "cost": [
   42.0,
   16.0,
   131.0
  ],
  "qaly": [
   0.00333,
   0.0027,
   0.0045
  ]
 },
 "allopurinol": {
  "cost": [
   60.0,
   30.0,
   120.0
  ],
  "qaly": [
   0.001,
   0.00063,
   0.00144
  ]
 },
 "antidepressant_long_horizon": {
  "cost": [
   0.0,
   0.0,
   0.0
  ],
  "qaly": [
   0.381,
   0.023,
   0.662
  ]
 },
 "antidepressant_selection": {
  "cost": [
   0.0,
   0.0,
   0.0
  ],
  "qaly": [
   0.01,
   -0.086,
   0.106
  ]
 },
 "carbamazepine_b1502": {
  "cost": [
   -927.0,
   -3240.0,
   -300.0
  ],
  "qaly": [
   1.0,
   0.4,
   2.5
  ]
 },
 "carrier_arvc_b45": {
  "cost": [
   169500.0,
   60000.0,
   253000.0
  ],
  "qaly": [
   0.55,
   0.0,
   0.83
  ]
 },
 "carrier_fh": {
  "by_age": {
   "20": {
    "cost": [
     227.0,
     -9770.0,
     10230.0
    ],
    "qaly": [
     0.278,
     0.218,
     0.773
    ]
   },
   "35": {
    "cost": [
     -860.0,
     -10860.0,
     9140.0
    ],
    "qaly": [
     0.21,
     0.158,
     0.583
    ]
   }
  }
 },
 "carrier_hboc": {
  "by_age": {
   "30": {
    "cost": [
     8081.0,
     0.0,
     18182.0
    ],
    "qaly": [
     0.524,
     0.303,
     0.768
    ]
   },
   "45": {
    "cost": [
     10101.0,
     2020.0,
     18182.0
    ],
    "qaly": [
     0.141,
     0.0,
     0.283
    ]
   }
  }
 },
 "carrier_hboc_b45": {
  "cost": [
   -5300.0,
   -8965.0,
   -1635.0
  ],
  "qaly": [
   0.189,
   0.097,
   0.281
  ]
 },
 "carrier_hcm_b45": {
  "cost": [
   65500.0,
   43000.0,
   88000.0
  ],
  "qaly": [
   1.85,
   1.41,
   1.85
  ]
 },
 "carrier_hh_male": {
  "by_age": {
   "30": {
    "cost": [
     0.0,
     0.0,
     0.0
    ],
    "qaly": [
     1.275,
     0.722,
     1.629
    ]
   }
  }
 },
 "carrier_hh_male_degraaff": {
  "by_age": {
   "30": {
    "cost": [
     0.0,
     0.0,
     0.0
    ],
    "qaly": [
     1.6,
     1.02,
     1.64
    ]
   }
  }
 },
 "carrier_lqt_b45": {
  "cost": [
   91900.0,
   40000.0,
   200000.0
  ],
  "qaly": [
   0.35,
   0.21,
   0.49
  ]
 },
 "carrier_lynch": {
  "cost": [
   11333.0,
   -3000.0,
   26700.0
  ],
  "qaly": [
   0.509,
   0.335,
   0.708
  ]
 },
 "carrier_lynch_b45": {
  "cost": [
   3500.0,
   1785.0,
   5215.0
  ],
  "qaly": [
   0.95,
   0.48,
   1.42
  ]
 },
 "carrier_mh_b45": {
  "cost": [
   -900.0,
   -3600.0,
   -90.0
  ],
  "qaly": [
   0.09,
   0.009,
   0.36
  ]
 },
 "carrier_msh6_gyn": {
  "cost": [
   -4006.0,
   -14054.0,
   6042.0
  ],
  "qaly": [
   0.77,
   -0.17,
   1.71
  ]
 },
 "carrier_pms2_gyn": {
  "cost": [
   -207.0,
   -2167.0,
   1753.0
  ],
  "qaly": [
   0.22,
   0.0,
   0.44
  ]
 },
 "clopidogrel": {
  "cost": [
   352.0,
   -3568.0,
   4272.0
  ],
  "qaly": [
   0.011,
   -0.018,
   0.04
  ]
 },
 "clopidogrel_stroke": {
  "cost": [
   -593.35,
   -863.16,
   -94.61
  ],
  "qaly": [
   0.0357,
   0.0209,
   0.0473
  ]
 },
 "dpyd": {
  "cost": [
   -96.42,
   -290.0,
   0.0
  ],
  "qaly": [
   0.0038,
   0.0003,
   0.0073
  ]
 },
 "prs_cad_statin": {
  "cost": [
   -56.6,
   -98.1,
   -15.2
  ],
  "qaly": [
   0.00344,
   0.00092,
   0.00596
  ]
 },
 "ryr1_anesthesia": {
  "cost": [
   0.0,
   0.0,
   0.0
  ],
  "qaly": [
   1.0,
   0.034,
   4.8
  ]
 },
 "warfarin": {
  "cost": [
   -238.0,
   -388.0,
   -238.0
  ],
  "qaly": [
   0.003,
   -0.0005,
   0.0065
  ]
 }
}

#: Rows whose QALY and cost must be drawn jointly (research/uncertainty_by_
#: row.md: Limdi's CEAC is reproduced only with rho ~0.95): one shared
#: quantile for both (audit round 4).
_CORRELATED = {"clopidogrel"}


def _tri_ppf(u, lo, mode, hi):
    lo, hi = min(lo, hi), max(lo, hi)
    mode = min(max(mode, lo), hi)
    if hi - lo < 1e-15:
        return mode
    c = (mode - lo) / (hi - lo)
    if u < c:
        return lo + ((hi - lo) * (mode - lo) * u) ** 0.5
    return hi - ((hi - lo) * (hi - mode) * (1 - u)) ** 0.5


#: Rows whose QALY range is a multiplier on the point.
_MULTIPLIER = {"ryr1_anesthesia", "carbamazepine_b1502"}


def _range_for(row: dict, age):
    key = row.get("decision_base") or row.get("decision")
    r = RANGES.get(key)
    if r is None:
        return key, None
    if "by_age" in r:
        ages = sorted(int(a) for a in r["by_age"])
        a0 = row.get("age_at_identification")
        a0 = float(a0) if a0 is not None else (float(age) if age is not None
                                               else float(ages[-1]))
        pick = min(ages, key=lambda a: abs(a - a0))
        if abs(pick - a0) > 5.0:          # audit round 3 (U4): no borrowing
            return key, None
        return key, r["by_age"][str(pick)]
    return key, r


def _factor(row: dict) -> float:
    for i in row.get("inputs") or ():
        if str(i.get("name", "")).startswith("medical-care price index"):
            return float(i.get("value") or 1.0)
    return 1.0


def _value(key, q, c, wtp, f, dqaly_point):
    if key in _MULTIPLIER:
        q = q * dqaly_point
    return q * wtp - c * f


def _draw(rng, lo, mode, hi):
    lo, hi = min(lo, hi), max(lo, hi)
    if hi - lo < 1e-15:
        return mode
    return rng.triangular(lo, hi, min(max(mode, lo), hi))


#: THE ACCEPTABILITY CURVE's willingness-to-pay grid (US dollars per QALY), and the Lynch rows' held parameters
_CEAC_WTP = wtp_grid([k / 10 for k in range(21)])
_LYNCH_HELD = ("baseline colorectal-cancer risk by age (Kang 2022 Table S3, printed as fitted point estimates)",
               "case fatality (Kastrinos 2021, a ratio of two printed lifetime figures)",
               "adherence (Kang 2022 Table S8)", "quality-adjusted life expectancy (NCHS life table x EQ-5D norms)",
               "colonoscopy price (2019 Medicare)")


def _lynch_spec(row: dict, age):
    """The sampling plan of an engine-built Lynch lifetime row (F6, 2026-10-23), or None. THREE parameters carry a printed or registered
    interval and are sampled, independently, triangular: the surveillance hazard ratio (from Jarvinen's 0.387, the larger effect, to Kang
    2022's own reduced-effect fit, Table S12), the cost of illness per cancer and the marginal cost fraction (their registry intervals,
    `econ.params`). Everything else is held at its point value and listed: no interval is invented."""
    import re
    m = re.fullmatch(r"carrier_lynch_(mlh1|msh2|msh6|pms2)_(male|female)", str(row.get("decision") or ""))
    a0 = row.get("age_at_identification")
    a0 = float(a0) if a0 is not None else (float(age) if age is not None else None)
    if not m or a0 is None:
        return None
    from econ.parameters import params as _ep
    from econ.pathways.cancer import lynch_surveillance as _ls
    gene = m.group(1).upper()
    coi, mcf = _ep.get("coi_colorectal"), _ep.get("marginal_cost_fraction")
    return {"gene": gene, "sex": m.group(2), "age": a0,
            "hr": _ls.hazard_ratio_range(gene, _ls.OPTIMAL[gene].interval_years),
            # the registry's interval and point, restated from the source's price year like the point (D-039)
            "coi": (_ep.restate(coi.low, "coi_colorectal"), float(_ep.restated_base("coi_colorectal")),
                    _ep.restate(coi.high, "coi_colorectal")),
            "mcf": (float(mcf.low), float(_ep.base("marginal_cost_fraction")), float(mcf.high))}


def _lynch_nmb(sp: dict, wtp: float, **over) -> tuple:
    """(NMB, QALYs gained, cost incl. disclosure) of the Lynch row's own model at the given parameter values (default: the point)."""
    from econ.pathways.cancer import lynch_surveillance as _ls
    from econ.totals import modeled_total as _mt
    kw = _mt._lynch_kwargs(sp["gene"])
    kw["cost_per_case"] = over.get("coi", sp["coi"][1])
    kw["marginal_cost_fraction"] = over.get("mcf", sp["mcf"][1])
    r = _ls.lifetime_value(sp["gene"], sp["sex"], sp["age"], hr=over.get("hr", sp["hr"][1]),
                           scope_cost_factor=_mt.price_factor(2019), **kw)
    dc = r["dcost"] + _mt._BENNETTE_COUNSEL * _mt.price_factor(2013)
    return r["dqaly"] * wtp - dc, r["dqaly"], dc


def _held(row: dict, key: str) -> list:
    """WHAT A RANGED ROW HOLDS AT ITS POINT (L1-01, 2026-11-19), as `_LYNCH_HELD` lists for the Lynch rows: a draw rescales the row
    by its printed QALY and cost alone, so the chance the decision arises, the source model's carrier share, the medical-care price
    factor and the marginal-cost fraction stay at their points. Each is listed only where the row uses it."""
    from econ.totals import modeled_total as _mt
    d = _mt.DECISIONS.get(key)
    names = [str(i.get("name") or "") for i in row.get("inputs") or () if isinstance(i, dict)]
    out = []
    if isinstance(row.get("exposure"), int | float):
        out.append("exposure probability (the chance the decision arises)")
    if d is not None and d.carrier_share is not None:
        out.append(f"carrier share ({d.carrier_share.name})")
    pf = next((x for x in names if x.startswith("medical-care price index")), None)
    if pf:
        out.append(f"price factor ({pf})")
    mcf = next((x for x in names if "marginal-cost fraction" in x or "marginal cost fraction" in x), None)
    if mcf or (d is not None and d.marginal_fraction and d.dcost_usd):
        out.append("marginal-cost fraction" + (f" ({mcf})" if mcf else ""))
    return out


def _shifts(spec, v: float, wtp: float) -> list:
    """(term, shift): how far each printed range moves the row's expected value off its point. The triangular's mean is (low + mode +
    high) / 3, so a range asymmetric about its point shifts the mean by that, through the same arithmetic the draws use (`_value`)."""
    key, r, f, dq, v0, _n = spec
    out = []
    for term, k in (("QALY", "qaly"), ("cost", "cost")):
        p, lo, hi = r[k][0], min(r[k][1], r[k][2]), max(r[k][1], r[k][2])
        d = (lo + min(max(p, lo), hi) + hi) / 3.0 - p
        dv = d * (dq if key in _MULTIPLIER else 1.0) * wtp if k == "qaly" else -d * f
        out.append((term, v * dv / v0))
    return out


def _tornado(plan_item, wtp: float) -> list:
    """ONE-WAY SENSITIVITY: each sampled parameter moved alone between its printed ends, the rest at the point; sorted by swing."""
    tier, v, spec = plan_item
    out = []
    if spec[0] == "__lynch__":
        sp = spec[1]
        from econ.parameters import params as _ep
        cite = lambda k: f"the parameter registry's interval, {_ep.get(k).citation}"
        for name, key, src in (("surveillance hazard ratio (first colorectal cancer)", "hr",
                                "Jarvinen 2000 (0.387, a larger effect than this report counts as a defensible alternative) to Kang 2022 Table S12 (reduced-effect fit)"),
                               ("cost of illness per colorectal cancer, USD", "coi", cite("coi_colorectal")),
                               ("marginal cost fraction of that cost", "mcf", cite("marginal_cost_fraction"))):
            lo, mode, hi = sp[key]
            a, b = _lynch_nmb(sp, wtp, **{key: lo})[0], _lynch_nmb(sp, wtp, **{key: hi})[0]
            out.append({"parameter": name, "low": lo, "high": hi, "point": mode, "nmb_at_low": round(a, 2), "nmb_at_high": round(b, 2),
                        "swing": round(abs(a - b), 2), "source": src})
    else:
        key, r, f, dq, v0, _n = spec
        for name, qv, cv in (("QALYs gained, over the source's printed range", r["qaly"], None),
                             ("incremental cost, over the source's printed range", None, r["cost"])):
            ends = []
            for k in (1, 2):                                   # the printed low and high ends
                q = qv[k] if qv else r["qaly"][0]
                c = cv[k] if cv else r["cost"][0]
                ends.append(v * _value(key, q, c, wtp, f, dq) / v0)
            rng_ = qv or cv
            out.append({"parameter": name, "low": rng_[1], "high": rng_[2], "point": rng_[0], "nmb_at_low": round(ends[0], 2),
                        "nmb_at_high": round(ends[1], 2), "swing": round(abs(ends[0] - ends[1]), 2),
                        "source": "the range the source prints, rescaled to a per-carrier value where it prints another unit"})
    return sorted(out, key=lambda t: -t["swing"])


def summarize(rows, *, wtp: float, age=None, evidence=frozenset(),
              research=frozenset(), n: int = 2000, seed: int = 20260926,
              charged: float = 0.0, not_summed=frozenset()) -> dict:
    """90% intervals of the evidence-supported and research values, P(the
    evidence-supported value > 0), and each ranged row's interval.

    Each tier also carries its probabilistic mean beside its point, whether
    they differ materially and which asymmetric ranges move the mean
    (`mean_vs_point`), batch-means Monte Carlo standard errors (`mcse`) and
    the share of its value held at its point (`share_held`); each ranged row
    its mean and what it holds (`held`).

    `not_summed`: the tiers ("evidence", "research") whose total the additivity
    guard refused (`econ.additivity`). Their interval is None: a distribution
    over a sum that is not published would be an interval on a figure that
    does not exist. Each ranged ROW's own interval is unaffected."""
    from econ.methods.hema import MATERIAL_DIFFERENCE, N_BATCHES
    from econ.totals import modeled_total as _mt
    rng = random.Random(seed)
    plan: list = []
    unranged: list = []
    meta: dict[int, tuple[str, list | None]] = {}      # plan index -> (label, what the row holds at its point)
    base_label: dict[str, str] = {}                     # decision -> its own label (a window's label names the window)
    for row in rows:
        v = float(row.get("nmb") or 0.0)
        tier = ("evidence" if row.get("status") in evidence else
                "research" if row.get("status") in research else None)
        if str(row.get("cost_price_year")) == "unknown":
            tier = None      # nominal: in no constant-dollar draw (2026-09-28)
        if tier is None or not v:
            continue
        lsp = _lynch_spec(row, age)
        if lsp is not None:
            meta[len(plan)] = (str(row.get("label") or row.get("decision")), None)
            base_label[str(row.get("decision"))] = meta[len(plan)][0]
            plan.append((tier, v, ("__lynch__", lsp, None, None, None, str(row.get("decision")))))
            continue
        key, r = _range_for(row, age)
        if r is None:
            unranged.append(str(row.get("label") or key))
            plan.append((tier, v, None))
            continue
        d = _mt.DECISIONS.get(key)
        dq = float(d.dqaly) if d is not None else 1.0
        f = _factor(row)
        v0 = _value(key, r["qaly"][0], r["cost"][0], wtp, f, dq)
        if abs(v0) < 1e-9:
            unranged.append(str(row.get("label") or key))
            plan.append((tier, v, None))
            continue
        meta[len(plan)] = (str(row.get("label") or key), _held(row, key))
        if key not in base_label or row.get("decision") == key:      # the decision's own label, not a later window's
            base_label[key] = meta[len(plan)][0]
        plan.append((tier, v, (key, r, f, dq, v0, str(row.get("decision")))))
    # each tier's point (the value the draws take as their mode) and the absolute value of its rows: all, and held at their point
    point = {"evidence": -float(charged), "research": 0.0}
    size = {"evidence": [0.0, 0.0], "research": [0.0, 0.0]}
    for tier, v, spec in plan:
        point[tier] += v
        size[tier][0] += abs(v)
        size[tier][1] += abs(v) if spec is None else 0.0
    sums = {"evidence": [], "research": []}
    row_draws, row_qc = {}, {}
    rng_l = random.Random(seed + 7)                       # the Lynch rows' own stream: no other row's draws depend on them
    for _ in range(n):
        tot = {"evidence": -float(charged), "research": 0.0}
        u_of = {}       # ONE DRAW PER DECISION PER ITERATION: (QALY, cost) quantiles, shared by every window of the decision
        for idx, (tier, v, spec) in enumerate(plan):
            if spec is None:
                tot[tier] += v
                continue
            key, r, f, dq, v0, _name = spec
            if key == "__lynch__":
                sp = r
                nmb_, q_, c_ = _lynch_nmb(sp, wtp, hr=_draw(rng_l, sp["hr"][0], sp["hr"][1], sp["hr"][2]),
                                          coi=_draw(rng_l, sp["coi"][0], sp["coi"][1], sp["coi"][2]),
                                          mcf=_draw(rng_l, sp["mcf"][0], sp["mcf"][1], sp["mcf"][2]))
                tot[tier] += nmb_
                row_draws.setdefault(idx, []).append(nmb_)
                row_qc.setdefault(idx, []).append((q_, c_))
                continue
            if key not in u_of:     # `key` is the decision (decision_base or decision): its windows share these quantiles
                u = rng.random()
                # clopidogrel's QALY and cost share one quantile (_CORRELATED); every other decision draws the two apart
                u_of[key] = (u, u) if key in _CORRELATED else (u, rng.random())
            q = _tri_ppf(u_of[key][0], r["qaly"][1], r["qaly"][0], r["qaly"][2])
            c = _tri_ppf(u_of[key][1], r["cost"][1], r["cost"][0], r["cost"][2])
            x = v * _value(key, q, c, wtp, f, dq) / v0
            tot[tier] += x
            row_draws.setdefault(idx, []).append(x)
            row_qc.setdefault(idx, []).append(((q * dq) if key in _MULTIPLIER else q, c * f))
        for t in tot:
            sums[t].append(tot[t])

    def _pct(xs, p):
        xs = sorted(xs)
        return round(xs[min(len(xs) - 1, max(0, int(p * (len(xs) - 1))))], 2)

    def _mcse(xs):
        """Batch-means Monte Carlo standard errors, `econ.methods.hema.stability`'s convention: each statistic's spread over
        N_BATCHES consecutive batches of draws, over the square root of their number (the mean's from all draws)."""
        k = len(xs) // N_BATCHES
        if k < 20:
            return None
        bs = [xs[b * k:(b + 1) * k] for b in range(N_BATCHES)]

        def se(vals):
            return round(statistics.stdev(vals) / math.sqrt(len(vals)), 2) + 0.0
        return {"p05": se([_pct(b, 0.05) for b in bs]), "p95": se([_pct(b, 0.95) for b in bs]), "mean": se(xs),
                "batches": N_BATCHES, "batch_size": k}

    def _vs_point(t, mean):
        """Whether the tier's probabilistic mean differs from its point by more than HEMA's 5% (`hema.MATERIAL_DIFFERENCE`), and
        the asymmetric printed ranges that move it that way: per decision (its windows summed) and term, largest first, each at
        least a quarter of the largest (a Lynch row: the inputs its own model samples)."""
        diff = mean - point[t]
        by = {}
        for idx, (tier, v, spec) in enumerate(plan):
            if tier != t or spec is None:
                continue
            if spec[0] == "__lynch__":
                xs = row_draws.get(idx) or [v]
                by[(spec[-1], "model inputs")] = by.get((spec[-1], "model inputs"), 0.0) + sum(xs) / len(xs) - v
            else:
                for term, s in _shifts(spec, v, wtp):
                    by[(spec[0], term)] = by.get((spec[0], term), 0.0) + s
        terms = sorted(((k, s) for k, s in by.items() if abs(s) >= 0.005 and s * diff > 0), key=lambda x: -abs(x[1]))[:3]
        terms = [(k, s) for k, s in terms if abs(s) >= 0.25 * abs(terms[0][1])]
        return {"material": bool(abs(diff) > MATERIAL_DIFFERENCE * abs(point[t]) if point[t] else abs(diff) >= 0.5),
                "relative": round(diff / abs(point[t]), 4) if point[t] else None,
                "asymmetric_ranges": [{"decision": k[0], "label": base_label.get(k[0], k[0]), "term": k[1], "shift": round(s, 2)}
                                      for k, s in terms]}

    out = {"draws": n, "seed": seed, "method": "source-printed ranges, "
           "triangular, one draw per decision; parameter uncertainty only",
           "unranged_rows": sorted(set(unranged))}
    for t, xs in sums.items():
        mean = sum(xs) / len(xs)
        out[t] = (None if t in not_summed else
                  {"p05": _pct(xs, 0.05), "p50": _pct(xs, 0.50),
                   "p95": _pct(xs, 0.95),
                   # THE PROBABILISTIC MEAN BESIDE THE POINT (HEMA 6.6 item 2): the draws take the point as their mode
                   "mean": round(mean, 2) + 0.0, "point": round(point[t], 2) + 0.0,
                   "mean_vs_point": _vs_point(t, mean), "mcse": _mcse(xs),
                   # the share of the tier's value (the sum of its rows' absolute values) carried by rows held at their point
                   "share_held": round(size[t][1] / size[t][0], 4) if size[t][0] else None})
    ev = sums["evidence"]
    out["p_evidence_positive"] = (None if "evidence" in not_summed else
                                  round(sum(1 for x in ev if x > 0) / len(ev), 3))
    out["not_summed"] = sorted(not_summed)
    out["rows"] = {}
    for idx, xs in row_draws.items():
        tier, v, spec = plan[idx]
        qc = row_qc[idx]
        rec = {"point": round(v, 2), "p05": _pct(xs, 0.05), "p95": _pct(xs, 0.95), "mean": round(sum(xs) / len(xs), 2) + 0.0,
               # THE ACCEPTABILITY CURVE: the share of draws in which acting is worth its cost at each willingness to pay
               "ceac": [[w_, round(sum(1 for q_, c_ in qc if w_ * q_ - c_ > 0) / len(qc), 4)] for w_ in _CEAC_WTP],
               "tornado": _tornado(plan[idx], wtp)}
        if spec[0] == "__lynch__":
            rec["sampled"] = ["surveillance hazard ratio", "cost of illness per colorectal cancer", "marginal cost fraction"]
            rec["held"] = list(_LYNCH_HELD)
        else:
            rec["held"] = meta[idx][1]
        out["rows"][spec[-1]] = rec
    return out
