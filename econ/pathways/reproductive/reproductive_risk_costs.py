# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A cost on every reproductive risk the carrier screen identifies. 2026-10-21.

PROJECT, 2026-10-21: "make it so all reproductive risks that are identified in a person show the cost, even if it's assumption, but
label it as such". The rows are the same carrier and affected findings the report's Reproductive section lists
(risk/reproductive.analyze_reproductive iterates `carriers + affected`), one row each, so no identified risk goes without a figure.

WHAT EACH ROW STATES, per pregnancy:
  * the chance of a child who has the condition (recessive: P(partner carries) x 1/4 x penetrance, or x 1/2 when the person has two
    copies; dominant: 1/2 that the child inherits, 1 when the person has two copies; X-linked: by the person's sex);
  * the cost of that child's condition, from the first source the engine holds, and the rung it came from:
      1. econ/reproductive_value.AVERTED_OUTCOMES (documented list prices or claims costs, PV over the stated years);
      2. econ/reproductive_value.MONITOR_PATHWAYS (hemochromatosis: the registry's payer cost and QALYs per boy identified);
      3. FOREIGN_CONDITION_COSTS below, a condition's lifetime cost from another health system's published model, converted to the
         price year by econ/parameters/currency.py (the project's rule of 2026-10-15: a US price first, else a converted foreign price,
         else a labeled default; added 2026-11-28 for maple syrup urine disease, E-174);
      4. a modeled pediatric-registry row for the gene (the payer cost and QALYs of identifying an affected child early, NOT the
         condition's full lifetime cost, and said so on the row);
      5. econ/health_economics.CARRIER_ECONOMICS, the curated placeholder (a child with one copy of a dominant susceptibility allele
         takes the carrier figures, a child with two copies the affected figures);
      6. none: no cost of the child's condition is registered, and none is invented. The row still carries a cost, the test that
         resolves the risk;
  * the expected cost of the child's condition per pregnancy (chance x healthcare cost) and the same with the health loss valued at
    $100,000 per QALY;
  * the test that resolves the risk: the partner's carrier test for a recessive or X-linked risk (CFTR CPT 81220, HFE CPT 81256,
    otherwise the Schofield 2023 panel cost converted at the assumed exchange rate), or a known-variant test of the pregnancy or the
    child for a dominant or undeclared one (CPT 81403, CY2026 CLFS).

LABEL. A row is "Hypothetical, based on assumptions" when any input is an assumption, a placeholder, a fallback or a converted price;
the assumptions are listed on the row. Every row here is a consequence for a prospective child: none is the sequenced person's value,
none is added to any total. The reproductive arm publishes a net figure that charges a sourced upper bound for acting (`ivf_pgt_cost`, since
2026-11-24; before then it refused, as econ/reproductive_value.AVERT_COST_UNSOURCED explains). This module prices the RISK; it does not price acting on it.
"""
from __future__ import annotations

# Restructure Phase 5: `econ.reproductive_risk_costs` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.reproductive_risk_costs"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "reproductive_risk_costs", _sys.modules[__name__])

import functools
import json
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from econ.parameters import currency as _currency
from econ.parameters.params import value as _param_value, wtp_text as _wtp_text

HYPOTHETICAL_LABEL = "Hypothetical, based on assumptions"
SOURCED_LABEL = "Sourced inputs"
WTP = _param_value("wtp_per_qaly")
RATE = _param_value("discount_rate")  # the registry's discount_rate (3%)
GENERIC_PARTNER_FREQ = 0.01        # risk/reproductive.py's own fallback when no frequency is registered
KNOWN_VARIANT_TEST = (185.20, "CPT 81403 (molecular pathology tier 2, used here as the price of a known-variant test), CY2026 Medicare "
                              "Clinical Laboratory Fee Schedule, as recorded in econ/pediatric_models.CMS26")
REGISTRY = Path(__file__).resolve().parents[3] / "data" / "pediatric_registry" / "registry.json"

#: the pipeline's ancestry labels (pipeline._resolve_ancestry) where the carrier-frequency table spells them differently
_ANCESTRY_ALIASES = {"Ashkenazi": "Ashkenazi Jewish", "African": "African American"}

#: CARRIER_ECONOMICS keys by the panel's disease strings that name the same condition differently
_CE_ALIASES = {"Celiac Disease Susceptibility (second-most-common allele)": "Celiac Disease Susceptibility"}


@dataclass(frozen=True)
class ForeignCostPart:
    """One cost of a published model, as the paper prints it, with the paper's own interval."""
    label: str
    amount: float
    interval: tuple[float, float] | None   # the printed 95% credibility interval, in the same currency; None for a part rebuilt from unit costs


@dataclass(frozen=True)
class ForeignConditionCost:
    """A condition's lifetime cost from another health system's published model (rung 3 of `_child_cost`).

    THE PROJECT'S RULE (2026-10-15): a US price first, else a converted foreign price, else a labeled default. THE PROJECT'S RULE OF 2026-11-28: an
    uncertain figure uses the paper's printed value and interval, is flagged, and carries a small citation (author, journal, year, table,
    PMID or DOI). So the amounts below are typed as the paper prints them (or, for MSUD since 2026-11-30, rebuilt from the paper's printed unit costs
    at the engine's rate, `_msud_rebuilt`), in the paper's currency and price year, and are moved to the
    engine's price year only by `econ.parameters.currency.to_usd` (the source year's Federal Reserve G.5A market rate, then CPI-U medical care);
    the PPP figure travels with the result, and the intervals are never combined."""
    condition: str
    parts: tuple[ForeignCostPart, ...]
    currency: str
    price_year: int
    country: str
    cite: str                  # the full citation, with the table
    short_cite: str            # author, journal, year, table, PMID: what is printed beside the figure
    tag: str                   # author, year, table: what is printed under the figure
    perspective: str
    discount_rate: float
    arm_note: str
    searched_us: str           # what was looked for first: a US figure
    #: what the figure counts, printed as the row's meaning
    meaning: str = "lifetime health and social care cost of the condition"
    #: what the source's perspective and rate mean for the engine; "" prints the default sentence (a printed total counting social care)
    perspective_note: str = ""
    #: further flags printed on the row (a rebuild's check against the printed totals, a cost shown and not counted)
    notes: tuple[str, ...] = ()


def _msud_rebuilt() -> ForeignConditionCost:
    """Maple syrup urine disease, rebuilt at the engine's rate from Bessey's supplementary cost tables (`msud_lifetime_cost`, 2026-11-30).

    E-174, 2026-11-28: a PubMed search that day (maple syrup urine disease with cost, economic burden, hospitalization, health care
    expenditure; inborn errors of metabolism with medical food cost, insurance or lifetime cost of illness) found no US lifetime or annual cost
    of illness for it, so the figure is the UK model of Bessey et al. It was Table 1's printed total (GBP 432,070 + GBP 531,328, screened
    cohort, 2012 pounds, 1.5%, NHS and personal social services); the project's decision of 2026-11-30 ("include papers") supplied the
    supplement, so it is now rebuilt from Tables S2f, S3a and S3b at 3%, to the health-care sector, with Table 1's figure kept beside it for
    reference. The paper's QALYs (24.73 screened, 14.17 unscreened over a lifetime) are not a loss against a healthy child, so no QALY loss
    is registered."""
    from econ.pathways.reproductive import msud_lifetime_cost as _m
    c = _m.screened_child(RATE)
    chk = _m.table1_check()
    printed = " and ".join(f"{_m.CURRENCY} {v:,.0f} for {k}" for k, v in _m.PRINTED_TABLE1.items())
    return ForeignConditionCost(
        condition="Maple syrup urine disease",
        parts=(ForeignCostPart("diagnosis and lifelong management (Table S2f)", c["diagnosis"] + c["management"], None),
               ForeignCostPart("preventive emergency admissions to age 12 (Tables S3a and S3b)", c["preventive_admissions"], None)),
        currency=_m.CURRENCY, price_year=_m.PRICE_YEAR, country=_m.COUNTRY,
        cite=(_m.SOURCE + ", supplementary Tables S2f, S3a and S3b (maple syrup urine disease), rebuilt by the engine at its discount rate, "
              "screen-detected case mix"),
        short_cite=("Bessey et al., Int J Neonatal Screen 2020;6:93, supplementary Tables S2f, S3a and S3b, MSUD, rebuilt at "
                    f"{RATE:.0%}, PMID 33233828, doi:10.3390/ijns6040093"),
        tag=f"Bessey 2020, Tables S2f and S3a-S3b, rebuilt at {RATE:.0%}",
        perspective="UK National Health Service (the health-care sector; personal social services left out)",
        discount_rate=RATE,
        arm_note=("the screened cohort is costed because US newborn screening already covers the condition, with the screen-detected case "
                  "mix of the newborn model (Mengler 2024: 22 classic, 11 variant) and Bessey's Table 2 outcome shares and first-month mortality"),
        searched_us=("a PubMed search of 28 November 2026 found no US lifetime or annual cost of illness for this condition, so the UK "
                     "model's unit costs stand in for it"),
        meaning="lifetime health-care cost of the condition (a lower bound)",
        perspective_note=(f"the rebuild counts the UK NHS's costs of diagnosis, management and preventive admissions at the engine's {RATE:.0%}, "
                          "on the engine's survival table; it leaves out the yearly health and social care cost of developmental delay "
                          f"(Table S3c, the PSSRU autism proxy: {_m.CURRENCY} {c['disability_care_not_counted']:,.0f} on the same basis, "
                          "health and social care in one figure, so shown here and not counted) and any encephalopathic crisis in a "
                          "screen-detected child (Table S3a prices one; no frequency is printed), so it is a LOWER BOUND for the health-care sector"),
        notes=(f"for reference, the paper's Table 1 prints {printed} (2012 pounds, 1.5%, NHS and personal social services, the screened "
               "cohort; its unscreened cohort GBP 585,845 and GBP 445,933); the figure here replaces it",
               f"rebuilt at the paper's own 1.5%, management comes to {chk['management_ratio']:.2f} and the long-term impact to "
               f"{chk['impact_ratio']:.2f} times Table 1's figures: NOT reproduced (Bessey's life table and horizon are not printed), so "
               "this is a structure on the paper's unit costs, not a reproduction of its totals",
               "two printed cells are not their components and the components are used: Table S2f's 1-5 band (GBP 11,645, printed "
               "11,654) and Table S3b's first-year cost for a dystonic child (4 x GBP 3,181, printed 3,391)",
               "which children are dystonic (Table S3b's second column) is not stated: the moderate and severe long-term states are taken as "
               "dystonic, an assumption"),
    )


#: keyed by the carrier panel's disease string (E-174, 2026-11-28; rebuilt 2026-11-30, `_msud_rebuilt`)
FOREIGN_CONDITION_COSTS: dict[str, ForeignConditionCost] = {
    "Maple Syrup Urine Disease": _msud_rebuilt(),
}


def _klass(entry: dict) -> str:
    inh = str(entry.get("inheritance") or "").lower()
    if "x-linked" in inh:
        return "x-linked"
    if "codominant" in inh or "semi-dominant" in inh or "semidominant" in inh or "recessive" in inh:
        return "recessive"            # a child's risk is two copies, as risk/family_planning treats semi-dominant
    if "dominant" in inh:
        return "dominant"
    return "undeclared"


#: the registry statuses whose child-cost outputs the reproductive arm reads: wired and modeled. "modelled_not_wired" is deliberately not among them.
REPRODUCTIVE_REGISTRY_STATUSES = frozenset({"modeled"})


@functools.lru_cache(maxsize=1)
def _registry_rows() -> dict:
    """gene -> (registry id, condition, payer cost, QALY) for modeled rows."""
    out = {}
    try:
        conds = json.loads(REGISTRY.read_text())["conditions"]
    except (OSError, ValueError, KeyError):
        return out
    for c in conds:
        k = c.get("calculation") or {}
        o = k.get("outputs") or {}
        # BY STATUS, NOT BY SPELLING (RC9 M-06): the reproductive arm prices the registry's wired rows only, and the 21 computed-and-not-wired rows
        # ("modelled_not_wired", spelled with two l's) were excluded because `startswith("modeled")` happened not to match them. The exclusion is now
        # the status set it was meant to be; those rows are shown by `econ.totals.row_estimates.pediatric_unwired_estimates`, labeled, not priced here.
        if str(k.get("status") or "") not in REPRODUCTIVE_REGISTRY_STATUSES or o.get("payer_cost") is None:
            continue
        for g in c.get("genes") or ():
            out.setdefault(g, (c["id"], c.get("condition") or "", float(o["payer_cost"]), float(o.get("incremental_qaly") or 0.0),
                               str(k.get("status"))))
    return out


def _partner_frequency(entry: dict, ancestry: str) -> tuple[float, str, bool]:
    """(frequency, basis, assumed). Registered table first, then the panel's own frequency text, then the generic fallback."""
    from risk.family_planning import _RECESSIVE_CARRIER_FREQ as FREQ
    from risk.reproductive import _parse_frequency_string
    spec = FREQ.get(entry.get("gene"))
    ancestry = _ANCESTRY_ALIASES.get(ancestry, ancestry)
    if spec:
        f = spec["freq"]
        if ancestry in f:
            return float(f[ancestry]), f"registered carrier frequency for {ancestry} ancestry", False
        if "European" in f:
            return float(f["European"]), (f"registered carrier frequency for European ancestry, used because none is registered for "
                                          f"{ancestry}"), True
    parsed = _parse_frequency_string(str(entry.get("carrier_frequency") or ""))
    if parsed:
        pop = next((p for p in parsed if p.lower() in ancestry.lower() or ancestry.lower() in p.lower()), next(iter(parsed)))
        return float(parsed[pop]), f"the panel's stated frequency for {pop} ({entry.get('carrier_frequency')})", pop.lower() not in ancestry.lower()
    return GENERIC_PARTNER_FREQ, "generic 1 in 100 partner carrier frequency (no frequency registered for this gene)", True


def _penetrance(entry: dict) -> tuple[float, str, bool]:
    from risk.family_planning import _RECESSIVE_CARRIER_FREQ as FREQ
    spec = FREQ.get(entry.get("gene"))
    if spec and spec.get("penetrance"):
        lo, hi = spec["penetrance"]
        return (float(lo) + float(hi)) / 2.0, f"penetrance midpoint of the registered range {lo:g} to {hi:g}", lo != hi
    return 1.0, "full penetrance assumed (none registered)", True


LOSS = "loss"        # the QALYs are lost to the condition; the value is cost + health loss
GAIN = "gain"        # the QALYs are gained by identifying the child early; the value is health gain less the payer cost


def _not_a_disease_allele(entry: dict) -> str:
    """Why this allele cannot make an affected child, or "". Read from the engine's clinical catalog: every canonical variant of the rsID is
    of uncertain significance or modifier-dependent (CFTR R117H without its poly-T reading), so it cannot complete an affected genotype."""
    from risk import carrier_clinical as CC
    ids = CC.RSID_TO_CANONICAL.get(str(entry.get("rsid") or ""), ())
    ok = (CC.SignificanceState.PATHOGENIC, CC.SignificanceState.LIKELY_PATHOGENIC, CC.SignificanceState.MILD_OR_MODIFYING)
    if not ids or any(CC.BIOLOGICAL_VARIANTS[i].significance in ok for i in ids):
        return ""
    v = CC.BIOLOGICAL_VARIANTS[ids[0]]
    sig = v.significance.name.replace("_", " ").lower()
    # A COMMON POLYMORPHISM IS NAMED ONE (final correction, 2026-10-23): another page of the same report calls this allele benign in ClinVar,
    # so "uncertain significance" alone read as a contradiction; the carrier catalog's own note says it is commonly reported as a polymorphism
    what = ("commonly reported as a polymorphism rather than a disease allele (classified as " + sig + " in the carrier catalog)"
            if "polymorphism" in str(getattr(v, "het_meaning", "")).lower() else "classified as " + sig)
    return (f"this allele is {what}: it cannot complete an affected genotype, so neither a chance of an affected "
            f"child nor a cost of the child's condition is stated"
            + ("; there is no risk for a partner's test to resolve, so none is priced" if _no_risk_to_resolve(entry) else "; only the test is priced"))


def _no_risk_to_resolve(entry: dict) -> bool:
    """True when the carrier catalog reports this allele as a common polymorphism (not a pathogenic, likely pathogenic or modifier-dependent
    allele): no affected child is possible, so a partner's test resolves nothing and none is priced in the reports (second reading, 2026-10-23:
    the genomics summary offered a partner a $387 test for ATP7B K832R, a benign polymorphism, beside the person's own row that calls it benign)."""
    from risk import carrier_clinical as CC
    ids = CC.RSID_TO_CANONICAL.get(str(entry.get("rsid") or ""), ())
    ok = (CC.SignificanceState.PATHOGENIC, CC.SignificanceState.LIKELY_PATHOGENIC, CC.SignificanceState.MILD_OR_MODIFYING)
    if not ids or any(CC.BIOLOGICAL_VARIANTS[i].significance in ok for i in ids):
        return False
    return "polymorphism" in str(getattr(CC.BIOLOGICAL_VARIANTS[ids[0]], "het_meaning", "")).lower()


def _foreign_child_cost(fc: ForeignConditionCost) -> dict:
    """The cost of the child's condition from another health system's model, in price-year dollars by the engine's own conversion, with each
    thing the project's rules ask to be flagged (a transfer, not a US price; the source's perspective and discount rate; the printed intervals;
    no QALY loss where the paper prints none) and the citation beside the figure."""
    conv = _currency.to_usd(sum(p.amount for p in fc.parts), fc.currency, fc.price_year, country=fc.country)
    parts = " plus ".join(f"{fc.currency} {p.amount:,.0f} for {p.label}" for p in fc.parts)
    intervals = " and ".join(f"{fc.currency} {p.interval[0]:,.0f} to {p.interval[1]:,.0f} for {p.label}" for p in fc.parts if p.interval)
    return {"cost": conv.value, "cost_high": None, "qaly": None, "sense": LOSS, "condition": fc.condition, "rung": "converted_foreign_cost",
            "meaning": (f"{fc.meaning}, {fc.price_year} {fc.currency} converted to {conv.target_year} "
                        f"dollars: a transfer, not a US price ({fc.tag})"),
            "basis": f"{fc.short_cite}; {parts}, {fc.price_year} prices, discounted at {fc.discount_rate:.1%}",
            "assumptions": [
                conv.label,
                fc.searched_us[:1].upper() + fc.searched_us[1:],
                (fc.perspective_note[:1].upper() + fc.perspective_note[1:] if fc.perspective_note else
                 f"the source counts costs to the {fc.perspective}, which includes care for the disability the condition can cause, and "
                 f"discounts them at {fc.discount_rate:.1%}; the engine counts a payer's costs and discounts at {RATE:.0%}, so this figure "
                 f"includes social care a US payer does not bear and is discounted less"),
                fc.arm_note[:1].upper() + fc.arm_note[1:],
                *([f"the paper's printed 95% credibility intervals are {intervals}; they are not combined"] if intervals else
                  ["No interval: the figure is rebuilt from unit costs the paper prints without one"]),
                *(n[:1].upper() + n[1:] for n in fc.notes),
                ("no QALY loss is stated: the paper prints lifetime QALYs for a screened and an unscreened cohort, not a loss against a "
                 "healthy child, and none is derived here"),
            ]}


def _child_cost(gene: str, disease: str, child_copies: int, _is_c282y: bool = True) -> dict | None:
    """The cost of the child's condition and the rung it came from, or None when nothing is registered."""
    from econ.pathways.reproductive.reproductive_canonical import (
        CANONICAL_RECORDS,
        all_known_labels,
        conservative_labels,
    )
    from econ.pathways.reproductive.reproductive_value import (
        AVERTED_OUTCOMES,
        MONITOR_PATHWAYS,
        _monitor_row,
        averted_value,
    )
    from econ.totals.health_economics import CARRIER_ECONOMICS as CE
    if child_copies >= 2 and gene in CANONICAL_RECORDS:
        rec = CANONICAL_RECORDS[gene]
        lo = rec.evaluate(wtp=WTP, include=conservative_labels(rec))
        hi = rec.evaluate(wtp=WTP, include=all_known_labels(rec))
        srcs = sorted({s for c in rec.costs for s in c.source_ids})
        return {"cost": lo["cost_pv_per_case"], "cost_high": (hi["cost_pv_per_case"] if hi["cost_pv_per_case"] != lo["cost_pv_per_case"]
                                                             else None),
                "qaly": hi["qaly_pv_per_case"], "sense": LOSS, "condition": rec.condition, "rung": "canonical_record",
                "meaning": "lifetime healthcare cost of the condition, present value",
                "basis": "the registered reproductive-cost record: " + "; ".join(srcs),
                "assumptions": ["the low figure counts only components from published cost studies; the high adds every known "
                                "component at US list price, an upper bound (the registered record names no reference case)"]
                               + (["the QALY term is assumption-tier"] if hi["qaly_pv_per_case"] else [])}
    if child_copies >= 2 and gene in AVERTED_OUTCOMES:
        av = averted_value(gene, wtp=WTP, rate=RATE)
        o = AVERTED_OUTCOMES[gene]
        years = (f"{o.therapy_years} years of therapy" if o.annual_therapy_usd else "one-time therapy" if o.one_time_therapy_usd
                 else "no therapy cost")
        return {"cost": av["therapy_cost_pv"], "qaly": av["qaly_loss_pv"], "sense": LOSS, "condition": av["condition"],
                "rung": "averted_outcomes", "meaning": "lifetime healthcare cost of the condition, present value",
                "basis": f"{av['cost_tier'].replace('_', ' ')}: {o.cost_src}",
                "assumptions": [f"{years} and {o.years_lost} years of health loss at {o.qaly_per_year_lost:g} QALY a year, "
                                f"discounted at 3%" + ("; list price, an upper bound on what a payer pays"
                                                      if o.cost_tier == "published_list_price" else "")]}
    if child_copies >= 2 and gene in MONITOR_PATHWAYS and not (gene == "HFE" and not _is_c282y):
        mp = MONITOR_PATHWAYS[gene]
        row = _monitor_row(mp["registry_id"])
        if row is not None:
            return {"cost": float(row["payer_cost"]), "qaly": float(row["qaly"]), "sense": GAIN, "condition": mp["condition"],
                    "rung": "monitor_pathway", "meaning": "payer cost of identifying and monitoring an affected boy",
                    "basis": mp["src"], "p_valued_sex": mp["p_valued_sex"],
                    "assumptions": [f"the condition's own lifetime cost is not registered; {mp['p_valued_sex_basis']}"]}
    fc = FOREIGN_CONDITION_COSTS.get(disease)
    if child_copies >= 2 and fc is not None:
        return _foreign_child_cost(fc)
    reg = _registry_rows().get(gene) if not (gene == "HFE" and not _is_c282y) else None
    if child_copies >= 2 and reg is not None:
        rid, cond, cost, qaly, status = reg
        return {"cost": cost, "qaly": qaly, "sense": GAIN, "condition": cond, "rung": "pediatric_registry",
                "meaning": "payer cost of identifying and treating an affected child early",
                "basis": f"pediatric registry row {rid} ({status})",
                "assumptions": [f"registry {rid} models identifying an affected child early; the condition's full lifetime cost "
                                f"is not registered"]}
    ce = CE.get(_CE_ALIASES.get(disease, disease))
    if ce is not None:
        two = child_copies >= 2
        return {"cost": float(ce["outcome_affected" if two else "outcome_carrier"]),
                "qaly": float(ce["qaly_affected" if two else "qaly_carrier"]), "sense": LOSS,
                "condition": disease, "rung": "carrier_economics_placeholder",
                "meaning": f"curated outcome cost for a child with {'two copies' if two else 'one copy'}",
                "basis": ce.get("src", ""),
                "assumptions": [f"the engine's curated {'affected' if two else 'one-copy'} outcome figure for this condition, a "
                                f"placeholder with no derivation"]}
    return None


#: (price, year, source): the Medicare Clinical Laboratory Fee Schedule rate for genetic testing for severe inherited conditions (15 or more genes)
US_EXPANDED_PARTNER_PANEL = (2448.56, 2026, "CMS Clinical Laboratory Fee Schedule 2026, CPT 81443")


def _test_cost(gene: str, klass: str) -> tuple[float, str, str, bool]:
    """(price, what is tested, basis, assumed)."""
    from econ.pathways.reproductive.reproductive_information import PARTNER_TEST_PRICE
    from econ.pathways.reproductive.reproductive_value import MONITOR_PATHWAYS
    if klass in ("recessive", "x-linked"):
        if gene in PARTNER_TEST_PRICE:
            price, year, src = PARTNER_TEST_PRICE[gene]
            return float(price), "the partner's carrier test", f"{src} ({year})", False
        if gene in MONITOR_PATHWAYS:
            return float(MONITOR_PATHWAYS[gene]["partner_test_usd"]), "the partner's carrier test", MONITOR_PATHWAYS[gene]["partner_test_src"], False
        # A US PRICE FIRST (the project's 2026-10-15 rule; D-A-122): the CMS fee schedule has a code for an expanded carrier panel, so the partner's
        # test is priced there and not from a converted foreign panel. The converted Schofield 2023 cost stays on the reproductive value path.
        return (US_EXPANDED_PARTNER_PANEL[0], "the partner's carrier test (expanded panel)", f"{US_EXPANDED_PARTNER_PANEL[2]} ({US_EXPANDED_PARTNER_PANEL[1]})", False)
    return KNOWN_VARIANT_TEST[0], "a known-variant test of the pregnancy or the child", KNOWN_VARIANT_TEST[1], True


def _at_most(p: float, cost: float, cost_high: float | None) -> dict:
    """THE UPPER BOUND, KEPT AND SHOWN (project, 2026-11-29: "fix ALL hidden values that are calculated"; inventory HV-30): the chance a child
    inherits the allele times the cost of the condition if it develops is the cost at full penetrance, so it is the most a pregnancy could cost on
    this source. It is not the expected cost, which stays withheld, and the report says so beside it."""
    return {"expected_cost_at_most": round(p * cost, 2), "expected_cost_at_most_high": None if cost_high is None else round(p * cost_high, 2)}


def risk_row(entry: dict, *, status: str, ancestry: str, ancestry_assumed: bool, sex: str) -> dict:
    gene, disease = str(entry.get("gene") or ""), str(entry.get("disease") or "")
    klass = _klass(entry)
    two = status == "affected" or entry.get("dosage") == 2
    assumptions: list[str] = []
    if ancestry_assumed:
        assumptions.append(f"partner ancestry taken as {ancestry} (a model default, not declared)")
    terms: list[str] = []
    child_copies = 2
    if klass == "recessive":
        pf, pf_basis, pf_assumed = _partner_frequency(entry, ancestry)
        pen, pen_basis, pen_assumed = _penetrance(entry)
        mend = 0.5 if two else 0.25
        p = pf * mend * pen
        terms = [f"partner carrier frequency {pf:.4g} ({pf_basis})", f"{'1/2' if two else '1/4'} Mendelian", pen_basis]
        assumptions += ([pf_basis] if pf_assumed else []) + ([pen_basis] if pen_assumed else [])
    elif klass == "x-linked":
        s = (sex or "").upper()[:1]
        if s == "F" and two:
            p, terms = 0.5, ["1/2 of children are sons", "every son inherits an X carrying the variant"]
        elif s == "F":
            p, terms = 0.5 * 0.5, ["1/2 of children are sons", "1/2 of sons inherit the X carrying the variant"]
        else:
            pf, pf_basis, pf_assumed = _partner_frequency(entry, ancestry)
            p = pf * 0.5 * 0.5
            terms = [f"partner carrier frequency {pf:.4g} ({pf_basis})", "a daughter receives the father's X",
                     "1/2 that she also receives the partner's variant X"]
            assumptions += [pf_basis] if pf_assumed else []
            if s != "M":
                assumptions.append("sex not determined: the male route is used")
    elif klass == "dominant":
        child_copies = 1
        p = 1.0 if two else 0.5
        terms = ["every child inherits a copy" if two else "1/2 that a child inherits the variant"]
    else:
        p = 0.5
        terms = ["inheritance not declared for this finding: 1/2 that a child inherits the variant"]
        assumptions.append("the finding's inheritance is not declared, so only transmission is stated")
    # the HFE registry row prices a C282Y/C282Y child; an H63D or S65C carrier cannot pass that genotype on (final audit M7)
    cc = _child_cost(gene, disease, child_copies, _is_c282y=(gene != "HFE" or str(entry.get("rsid") or "") in ("", "rs1800562")))
    no_affected = _not_a_disease_allele(entry) if klass in ("recessive", "x-linked") else ""
    if no_affected:
        cc = None
    if cc is not None and cc.get("p_valued_sex"):
        p *= cc["p_valued_sex"]
        terms.append(f"x {cc['p_valued_sex']:g} (the cost applies to boys)")
    test_price, test_what, test_basis, test_assumed = _test_cost(gene, klass)
    if test_assumed:
        assumptions.append("a known-variant test priced at the CPT 81403 rate")
    p_meaning = ("chance of an affected child per pregnancy" if klass in ("recessive", "x-linked")
                 else "chance a child inherits the variant, per pregnancy (penetrance not applied)")
    row = {"gene": gene, "p_meaning": p_meaning, "variant": str(entry.get("variant") or ""), "disease": disease, "inheritance": str(entry.get("inheritance") or ""),
           "inheritance_class": klass, "status": status, "p_child": round(p, 6), "p_terms": terms,
           "test_cost": round(test_price, 2), "test_what": test_what, "test_basis": test_basis,
           "beneficiary": "prospective_child", "additive_to_any_total": False}
    if no_affected and _no_risk_to_resolve(entry):
        row["no_risk_to_resolve"] = True            # the reports print no partner-test price for it: there is no risk for the test to resolve
        # NOT A CARRIER FINDING (R6 H4, 2026-10-24): the row printed "Wilson Disease (variable) carrier (uncertain)" for a ClinVar-benign
        # polymorphism; the status says what the allele is, so the row cannot be read as a carrier of the disease
        row["status"] = "common polymorphism, not a disease allele"
    if no_affected:
        # THE ENGINE'S OWN RULE (risk/carrier_clinical.resolve_sample): an allele of uncertain significance or a modifier-dependent one
        # cannot complete an affected genotype, so no chance of an affected child and no cost of the child's condition is stated
        # (final audit, 2026-10-22: ATP7B K832R, a common polymorphism, was priced as a Wilson-disease child in 8 of 10 public couples)
        row.update(p_child=None, p_meaning="chance of an affected child: not stated", p_terms=[no_affected])
    if cc is None:
        row.update(child_cost=None, child_cost_high=None, child_qaly=None, expected_cost_per_pregnancy=None,
                   expected_cost_per_pregnancy_high=None, expected_value_per_pregnancy=None, cost_rung="none", cost_basis="",
                   child_cost_missing=(no_affected or f"no cost of the child's condition is registered for {gene}; only the test that resolves "
                                       f"the risk is priced"))
    else:
        assumptions += cc["assumptions"]
        hi = cc.get("cost_high")
        q = cc["qaly"]               # None where the source prints no QALY loss: stated as missing, never as zero
        val = None if q is None else (cc["cost"] + q * WTP) if cc["sense"] == LOSS else (q * WTP - cc["cost"])
        row.update(child_cost=round(cc["cost"], 2), child_cost_high=(None if hi is None else round(hi, 2)),
                   child_cost_meaning=cc["meaning"], child_qaly=(None if q is None else round(q, 4)),
                   child_qaly_meaning=("no QALY loss is registered for this condition" if q is None
                                       else "QALYs lost to the condition" if cc["sense"] == LOSS
                                       else "QALYs gained by identifying the child early"),
                   child_condition=cc["condition"], cost_rung=cc["rung"], cost_basis=cc["basis"],
                   expected_cost_per_pregnancy=round(p * cc["cost"], 2),
                   expected_cost_per_pregnancy_high=(None if hi is None else round(p * hi, 2)),
                   expected_value_per_pregnancy=(None if val is None else round(p * val, 2)),
                   value_meaning=("the cost alone: no QALY loss is registered for this condition" if q is None
                                  else f"the cost and the health loss, at {_wtp_text()} per QALY" if cc["sense"] == LOSS
                                  else f"the health gained by identifying the child early, at {_wtp_text()} per QALY, less the payer cost"))
    if klass in ("dominant", "undeclared") and cc is not None:
        # A DOMINANT SUSCEPTIBILITY ALLELE HAS NO REGISTERED PENETRANCE (final audit, 2026-10-21, finding C2): half of the children
        # inherit it, but most carriers never develop the condition, so "chance x cost of the condition" would overstate it by the
        # inverse of a penetrance this engine does not hold. The transmission chance, the outcome cost if the condition develops
        # and the test are stated; the expected cost is withheld, and says why.
        row.update(expected_cost_per_pregnancy=None, expected_cost_per_pregnancy_high=None, expected_value_per_pregnancy=None,
                   **_at_most(p, cc["cost"], hi), expected_withheld=("no penetrance is registered for this allele, and most carriers never develop the condition, "
                                      "so no expected cost per pregnancy is stated"))
    row["assumptions"] = assumptions
    row["label"] = HYPOTHETICAL_LABEL if assumptions else SOURCED_LABEL
    row["assumption_based"] = bool(assumptions)
    return row


def reproductive_risk_costs(carrier_result: Mapping[str, Any] | None, *, ancestry: str = "European", ancestry_provenance: str = "model_default",
                            sex: str = "") -> dict:
    """One costed row per identified reproductive risk (the report's Reproductive section's list)."""
    cr = carrier_result or {}
    entries = [(e, "carrier") for e in cr.get("carriers") or ()] + [(e, "affected") for e in cr.get("affected") or ()]
    assumed = str(ancestry_provenance or "") != "observed"
    rows = [risk_row(e, status=s, ancestry=ancestry, ancestry_assumed=assumed, sex=sex) for e, s in entries]
    return {"label": HYPOTHETICAL_LABEL, "rows": rows, "n_identified": len(entries), "ancestry": ancestry,
            "ancestry_provenance": ancestry_provenance, "wtp": WTP, "additive_to_any_total": False,
            "why_separate": ("each figure is a consequence for a prospective child, per pregnancy, not the sequenced person's value; "
                             "none is added to any total, and the reproductive arm's net figure stays unpublished because the cost "
                             "of acting on a risk is not sourced")}
