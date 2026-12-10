# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The inputs a disease pool may use, prepared ONCE for every engine.

Audit round 6 (2026-09-26, F6): the modeled total and the pooled reference
case priced the same rows with different rules -- the reference case kept a
raw lifetime penetrance as a ten-year risk and valued men from breast/ovarian
pools, so a PALB2 man, or a woman past 70, was shown a "DOMINANT" figure the
modeled total refused. One function now prepares pool rows for both.

Audit round 7 (2026-09-26) found three consumers it still did not reach, and
a cost on a different horizon from the benefit:
  A1  the per-finding NMB table, its PSA, EVPI and EVPPI read the raw rows, so
      page one showed "PALB2 $33,951" for a man and for a woman of 80;
  A2  a gene with no verified quote age kept its lifetime risk as a ten-year
      risk at any age (BRCA1 at 80: $28,640 DOMINANT);
  A3  the Lynch and breast costs were lifetime protocol totals set against ten
      years of benefit (MLH1 woman of 40: -$22,787 at $779k/QALY).
Now every value-of-information consumer reads the prepared rows, an
unconverted row is flagged for the caller to keep out of a priced table, and
the cost of acting is the protocol's own cost inside the same window.

For each coi row:
  - a man is never valued from a breast/ovarian pool (female baseline risk);
  - the baseline risk is the gene's ONE penetrance (A18, econ.parameters.penetrance_table.resolve): its chosen published
    estimate for the person's sex as published (it is on a basis that already allows for how carriers were found, so it is not
    corrected again), else the row's literature figure times the registered ascertainment multiplier; the row says which
    (`penetrance_ascertainment`);
  - it is converted to the horizon from the OBSERVED age
    (penetrance_horizon.to_horizon); past the quoted age there is nothing to
    price; with no window or no observed age the row is returned flagged
    `pool_unconverted` for the caller to label or withhold;
  - a row whose risk is not a gene's penetrance (a condition baseline, a
    declared default) passes through unconverted and uncorrected;
  - a converted row is priced over the horizon it was converted to, and its
    cost of acting is the protocol's scheduled procedures inside that window
    (`window_cost`) where the protocol is sourced.
Rows are copied; the caller's list is never mutated. A row already prepared
(`pool_prepared`) passes through unchanged, so preparing twice is harmless.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pool_inputs` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pool_inputs"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pool_inputs", _sys.modules[__name__])


#: Genes priced by their own natural-history pathway, never by a disease
#: pool, in EVERY engine (2026-09-26): the pool's generic risk x effect x
#: cost chain would price the same outcome a second, cruder way.
NATURAL_HISTORY_OWNED = {
    "PALB2": ("priced by its own natural-history pathway (PALB2 MRI "
              "surveillance, econ/palb2_surveillance), not a disease pool"),
    # LYNCH (2026-09-26 adjudication, docs/public_demo/LYNCH_PMS2_MSH6_
    # ADJUDICATION_2026-09-26.md): the ten-year pool starts from a risk
    # measured under surveillance and takes the surveillance effect off it
    # again, over the program's least favorable decade, so it is not a
    # valid estimand for surveillance; every engine reads the per-carrier
    # values instead (the reference case priced PMS2 at -$2,109 beside the
    # modeled total's lifetime value)
    **{g: ("priced per carrier identified (the lifetime surveillance model, "
           "at the person's age; Bennette 2015 and "
           "Guzauskas 2022 are alternative models for MLH1 and MSH2), not a "
           "ten-year disease pool")
       for g in ("MLH1", "MSH2", "MSH6", "PMS2")},
}
_LYNCH_OWNED = frozenset({"MLH1", "MSH2", "MSH6", "PMS2"})


def refusal_reason(gene: str, coi_key: str, sex=None, age=None) -> str:
    """Why a disease row must not be priced for this person, or "".

    ONE refuse-or-price rule for the producer (health_economics) and
    `prepare` (audit round 8, F): a row withheld from the reference case was
    still priced through its curated twin, because this function knew only
    two of the five reasons. A gene's lifetime penetrance can be priced over
    the horizon only with a verified quote age AND an observed age; a
    female-only risk only for an observed woman.
    """
    from econ.methods.penetrance_horizon import PENETRANCE_WINDOWS
    g = str(gene or "").split(",")[0].strip()
    sx = str(sex or "").strip().lower()
    if str(coi_key or "") == "BreastOvarian":
        if sx.startswith("m"):
            return "a female breast/ovarian risk; no published value for men"
        if not sx.startswith("f"):
            return ("a female breast/ovarian risk and no sex was observed; "
                    "pricing it as a woman's would be an assumption about "
                    "the person")
    # a natural-history pathway owns its gene outright, except that for the
    # Lynch genes the age reasons below come first: past the quoted age no
    # per-carrier value applies either (audit round 9, P8)
    if g.upper() in NATURAL_HISTORY_OWNED and g.upper() not in _LYNCH_OWNED:
        return NATURAL_HISTORY_OWNED[g.upper()]
    if not _gene_specific(g):
        return NATURAL_HISTORY_OWNED.get(g.upper(), "")
    w = PENETRANCE_WINDOWS.get(g)
    if w is None or w.to_age is None:
        return ("the source quotes a lifetime risk with no verified age "
                "window, so pricing it over ten years would treat a lifetime "
                "risk as a ten-year risk")
    if age is None:
        return ("the risk is quoted to an age and no age was observed, so it "
                "cannot be placed in the model horizon")
    if float(age) >= float(w.to_age):
        return ("past the age the penetrance is quoted to; nothing left to "
                "price")
    return NATURAL_HISTORY_OWNED.get(g.upper(), "")


def protocol_span(gene: str) -> tuple[float, float] | None:
    """[first, last+1) ages the sourced protocol runs, or None if unsourced."""
    from econ.pathways.cancer import lynch_surveillance as _ls
    g = str(gene or "").split(",")[0].strip()
    if g in _ls.OPTIMAL:
        return float(_ls.OPTIMAL[g].start_age), 200.0
    if g in ("BRCA1", "BRCA2", "PALB2"):
        # THE MRI YEARS ONLY (audit round 9, P10). From 50 the charged
        # schedule is mammography alone, which average-risk women are already
        # offered, so the gene adds no charged action -- yet the curated 0.45
        # "screening + risk-reducing surgery" effect was still credited, and
        # the value PEAKED there (BRCA1 $8,411 DOMINANT at 50-60). Where the
        # enhanced action is the one charged, the value is priced; after it,
        # nothing is.
        return 30.0, 50.0
    return None


def window_cost(gene: str, age, horizon: float = 10.0,
                rate: float = 0.03) -> tuple[float | None, str]:
    """The protocol's scheduled cost inside [age, age + horizon), discounted.

    Only where the schedule AND the unit price are sourced in this repository:
      - Lynch genes: colonoscopy every `interval_years` from `start_age`
        (Kastrinos 2021 cost-effective protocol per gene), each at the 2019
        Medicare with-polypectomy rate from the same model;
      - BRCA1, BRCA2, PALB2: annual breast MRI 30-49 and annual mammography
        40-69 (the NICE familial arm recorded from Wei 2024) at CMS 2024 office
        rates -- the schedule `gene_anchors.BREAST_SURVEILLANCE_FLOOR` prices
        over a lifetime.
    The full protocol is charged, not the increment over average-risk
    screening. The benefit is priced over the same years (`prepare`), so a
    window the protocol does not reach carries neither cost nor benefit
    (audit round 8, W1). Scaled by the registered `intervention_cost_standard`
    draw so the probabilistic analysis varies it rather than pinning it (W2).
    Returns (None, reason) for any other gene or with no observed age.
    """
    if age is None:
        return None, "no observed age"
    g = str(gene or "").split(",")[0].strip()
    a0, a1 = float(age), float(age) + float(horizon)

    try:
        from econ.parameters import params as _econ_params
        k = "intervention_cost_standard"
        scale = float(_econ_params.value(k)) / float(_econ_params.base(k))
    except (ImportError, KeyError, TypeError, ValueError, ZeroDivisionError):
        scale = 1.0

    def pv(ages_units):
        return round(scale * sum(u / (1.0 + rate) ** (a - a0)
                                 for a, u in ages_units if a0 <= a < a1), 2)

    from econ.pathways.cancer import lynch_surveillance as _ls
    if g in _ls.OPTIMAL:
        o = _ls.OPTIMAL[g]
        # Every scope at the WITH-POLYPECTOMY rate, not the plain $979.14:
        # the protocol total per carrier implies more than a plain scope a
        # year, and a cost floor here would raise the NMB.
        unit = _ls.COLONOSCOPY_WITH_POLYPECTOMY_COST
        scopes = [(float(o.start_age + k * o.interval_years), unit)
                  for k in range(0, 120)]
        c = pv(scopes)
        # the rate as charged ("3%" at the base case), so a sensitivity arm's
        # note states the rate it was discounted at
        return c, (f"colonoscopy every {o.interval_years}y from "
                   f"{o.start_age} (Kastrinos 2021 protocol), each at the "
                   f"${unit:,.2f} with-polypectomy 2019 Medicare rate, inside "
                   f"ages {a0:g}-{a1:g}, {rate * 100:g}% discounted; gynecologic "
                   f"surveillance and aspirin not charged")
    if g in ("BRCA1", "BRCA2", "PALB2"):
        from econ.parameters.cost_utility_registry import COSTS
        mri = float(COSTS["breast_mri_office"].value)
        mam = float(COSTS["screening_mammography_office"].value)
        sched = ([(float(x), mri) for x in range(30, 50)]
                 + [(float(x), mam) for x in range(40, 70)])
        c = pv(sched)
        return c, (f"annual breast MRI 30-49 and mammography 40-69 at CMS "
                   f"2024 office rates, inside ages {a0:g}-{a1:g}, {rate * 100:g}% "
                   f"discounted; imaging only (a floor)")
    return None, "no sourced protocol schedule for this gene"


def prepare(rows, *, sex=None, age=None, horizon: float = 10.0,
            rate: float = 0.03):
    """(kept rows, excluded [{label, reason}], labels left unconverted)."""
    from econ.methods.penetrance_horizon import to_horizon
    from econ.parameters import penetrance_table as _pt
    kept, excluded, unconverted = [], [], []
    for r0 in rows or ():
        r = dict(r0)
        label = str(r.get("label") or "")
        if r.get("pool_prepared"):
            kept.append(r)
            if r.get("pool_unconverted"):
                unconverted.append(label)
            continue
        if r.get("kind") != "coi" or r.get("econ_inert"):
            kept.append(r)
            continue
        gene = str(r.get("gene") or "").split(",")[0].strip()
        why = refusal_reason(gene, str(r.get("coi_key") or ""), sex, age)
        if why and gene in NATURAL_HISTORY_OWNED and r.get("pathogenicity_basis") == "predicted":
            # A SEQUENCE-MODEL PREDICTION IS NOT PRICED ELSEWHERE (final audit, HG01378 PMS2): the per-carrier pathway values confirmed
            # carriers only, so "priced per carrier identified" was false for it and the ledger could not classify the row
            why = ("predicted pathogenic by a sequence model, not a ClinVar classification: the per-carrier pathway prices confirmed "
                   "carriers only and the ten-year pool is not a valid estimand for this gene, so it is not priced until confirmed")
        if why:
            excluded.append({"label": label, "reason": why})
            continue
        if not _gene_specific(gene):
            # NOT A GENE'S LIFETIME PENETRANCE. A condition-level baseline or
            # a declared default is what it is; converting it, or correcting
            # it for family ascertainment (a BRCA-derived factor), would be
            # the wrong operation (audit round 7, A4 latent). It passes
            # through unchanged and is still named as not converted, so the
            # modeled total keeps its label.
            r["pool_prepared"] = True
            kept.append(r)
            unconverted.append(label)
            continue
        # ONE BASIS PER GENE, in every consumer (A18): the gene's tabled estimate as published, else the literature figure times the
        # registered multiplier. The literature figure is the row's own when it carries one (a ClinVar row's `p_event` is already
        # corrected, and correcting it again is the defect this replaced), else its `p_event`, which is an anchor's raw figure.
        lit = r.get("penetrance_literature")
        res = _pt.resolve(gene, sex, literature=float(lit if lit is not None else (r.get("p_event") or 0.0)))
        p0 = res.value
        r["penetrance_ascertainment"] = res.basis.value
        r["pool_prepared"] = True
        # THE BENEFIT RUNS ONLY WHILE THE PROTOCOL DOES (audit round 8, W1).
        # The cost is the procedures scheduled inside the window; crediting
        # the risk of years with no procedure gave benefit with no cost
        # (BRCA1 woman 70: $8,940 DOMINANT; MSH6 man 25: +$339).
        a0, a1 = float(age), float(age) + float(horizon)
        span = protocol_span(gene)
        if span is not None:
            a0, a1 = max(a0, span[0]), min(a1, span[1])
            if a1 <= a0:
                excluded.append({"label": label, "reason": (
                    "the guideline protocol does not run in these ten years, "
                    "so there is no action to price"
                    + ("; from 50 the schedule is mammography, which "
                       "average-risk women already receive"
                       if gene in ("BRCA1", "BRCA2", "PALB2") and age >= 50
                       else ""))})
                continue
        p_h, why = to_horizon(gene, p0, a1 - a0, a0)
        if p_h is not None:
            # a protocol that starts later in the window: its events are
            # discounted to the start
            p_h = round(p_h / (1.0 + rate) ** (a0 - float(age)), 6)
            r["p_event"] = p_h
            r["horizon"] = float(horizon)
            r["penetrance_note"] = (f"cumulative risk {p0:.3f} to the quoted age, "
                                    f"{p_h:.3f} over ages {a0:g}-{a1:g} (the "
                                    f"protocol's years inside the {float(horizon):g}"
                                    f"-year window from age {float(age):g})")
            c, cnote = window_cost(gene, age, horizon, rate)
            if c is not None:
                r["intervention_lifetime"] = r.get("intervention")
                r["intervention"] = c
                r["intervention_basis"] = "protocol_schedule_in_window"
                r["intervention_note"] = cnote
            kept.append(r)
        elif why == "PAST_PENETRANCE_WINDOW":
            excluded.append({"label": label, "reason": "past the age the "
                             "penetrance is quoted to; nothing left to price"})
        else:
            r["p_event"] = p0
            r["pool_unconverted"] = why or "not converted"
            kept.append(r)
            unconverted.append(label)
    return kept, excluded, unconverted


def _gene_specific(gene: str) -> bool:
    """True when the row's risk is a gene's cumulative penetrance to an age
    (a gene anchor or a verified window), the only quantity converted here."""
    from econ.parameters.gene_anchors import anchor_for
    from econ.methods.penetrance_horizon import PENETRANCE_WINDOWS
    return bool(gene) and (gene in PENETRANCE_WINDOWS
                           or anchor_for(gene) is not None)
