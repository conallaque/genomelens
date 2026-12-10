# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A labeled expected-burden figure for a ClinVar pathogenic finding in a gene with no modeled condition (RC2b, 2026-12-01).

Layer: L1 economics (totals). Consumer: `econ.totals.row_estimates.shown_for`, which shows the figure beside a NO_MODEL_YET row, never in a total.
Inputs: `data/econ/gene_inheritance.json` (each gene's ClinGen gene-disease relationships with their inheritance and classification, built by
`tools/builders/build_gene_inheritance.py`) and `data/econ/rare_disease_defaults.json` (the three labeled constants: penetrance by class, the
cost of illness per patient per year, the utility decrement, each with its source and range).

THE RULE THAT DECIDES EVERYTHING IS INHERITANCE. A carrier of one pathogenic copy of a recessive gene is healthy, so such a row is $0 to the
person (its reproductive meaning is information, in the reproductive rows); pricing it as affected would be wrong. A figure is formed only
where a ClinGen relationship classed Definitive, Strong or Moderate says the gene causes a disease by a mode in which one pathogenic copy (or
one X chromosome in a man, or a mitochondrial variant) can cause it.

    chance-weighted burden = penetrance(class) x [ annual medical cost x annuity(years, rate) + lambda x utility decrement x annuity(years, rate) ]

This is an chance-weighted BURDEN, not an averted cost: no action is attached to the row. Where the relationships disagree about inheritance (a gene
with both a dominant and a recessive disease, or an undetermined mode) the figure is a RANGE from the carrier $0 to the affected burden, never
one number. A gene ClinGen classes only Limited, or does not list, gets no figure and the reason is named.
"""
from __future__ import annotations

import json
import re
from functools import cache
from pathlib import Path
from typing import Any

from core import provenance_labels as pl

ROOT = Path(__file__).resolve().parents[2]
INHERITANCE_PATH = ROOT / "data" / "econ" / "gene_inheritance.json"
DEFAULTS_PATH = ROOT / "data" / "econ" / "rare_disease_defaults.json"
ESTABLISHED = ("Definitive", "Strong", "Moderate")
ONE_COPY = ("AD", "SD", "MT")                  # one pathogenic copy can cause disease
_NAME = re.compile(r"^([A-Z0-9-]+) PATHOGENIC \(CLINVAR")


@cache
def _load(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def gene_of(row: dict) -> str | None:
    """The gene a ClinVar pathogenic row names, from the row's own finding ("PRSS1 pathogenic (ClinVar, ...)")."""
    m = _NAME.match(str(row.get("finding") or "").strip().upper())
    return m.group(1) if m else None


def _none_or_dollars(v: float) -> str:
    """A dollar figure, or the word for none: the zero of a carrier is "zero", never a printed "$0" (the report's zero-rendering gate)."""
    return "zero" if round(v) == 0 else f"${v:,.0f}"


def annuity(years: float, rate: float) -> float:
    return years if rate == 0 else (1.0 - (1.0 + rate) ** -years) / rate


def classify(gene: str, table: dict) -> dict[str, Any]:
    """What ClinGen says of the gene: the diseases, their inheritance modes at an established classification, and which mode classes apply."""
    rels = (table.get("genes") or {}).get(gene.upper(), [])
    est = [r for r in rels if r["classification"] in ESTABLISHED]
    modes = sorted({r["moi"] for r in est})
    return {"gene": gene.upper(), "listed": bool(rels), "established": est, "modes": modes,
            "diseases": sorted({r["disease"] for r in est})[:3], "limited_only": bool(rels) and not est}


def burden(defaults: dict, wtp: float, cls: str) -> float:
    """The chance-weighted burden for one inheritance class: penetrance x (cost + lambda x utility decrement) over the discounted years of illness."""
    a = annuity(float(defaults["years_of_illness"]["value"]), float(defaults["discount_rate"]))
    from econ.parameters import currency as _currency
    cost = defaults["annual_medical_cost_usd"]
    per_year = float(_currency.usd(float(cost["value"]), int(cost["year"]))) + wtp * float(defaults["utility_decrement"]["value"])
    return float(defaults["penetrance"][cls]["value"]) * per_year * a


#: the weight on the dominant-class burden for a gene ClinGen classes Limited (an assumption, flagged on the row; D-A-101)
LIMITED_WEIGHT = 0.1

#: T-cell-receptor and immunoglobulin variable, diversity, joining and constant segments: rearranged, duplicated loci with no Mendelian disease
_PARALOG_LOCUS = re.compile(r"^(?:TR[ABDG][VDJC]|IG[HKL][VDJCAEGM])\d*[A-Z]?(?:-\d+)*(?:\*\d+)?$")


def estimate(gene: str, table: dict, defaults: dict, wtp: float, zygosity: str | None = None) -> dict[str, Any] | None:
    """The labeled shown value for a gene, or a no-figure reason item (never None for a named gene: the reason is the answer)."""
    c = classify(gene, table)
    try:                       # a gene the clinical-variant policy keeps at research tier is UNPRICED by that policy: no money, whatever its inheritance
        from risk.clinical_variants import _RESEARCH_TIER_NOTES as _research
    except ImportError:
        _research = {}
    if c["gene"] in _research:
        return {"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": None, "estimate": "unanchored_variant", "flag": "research tier: unpriced by policy",
                "text": (f"No figure: {c['gene']} is kept at research tier (a printed odds ratio from a panel cohort, not a penetrance), so no value "
                         "is assigned"),
                "basis": "the clinical-variant policy for this gene (its own interpretation carries the paper's figures); no money is attached to a research-tier call. Not in any total"}
    src = (f"ClinGen gene-disease validity ({table.get('source', 'ClinGen')}); penetrance, annual cost and utility decrement defaults: "
           f"{defaults.get('sources', 'see data/econ/rare_disease_defaults.json')}")
    flag = "chance-weighted burden, not an averted cost; defaults are labeled estimates"
    if not c["listed"]:
        # NOT CURATED (the coordinator, 2026-12-01, kept 2026-12-02): ClinGen has not classified the gene, so its inheritance is unknown. The
        # research-tier figure is a RANGE from the carrier's $0 (a recessive gene) to the dominant burden, never one number, and never a recessive
        # carrier priced as affected. A T-cell-receptor, immunoglobulin or other paralog locus carries the same range under a flag that a call
        # there is more likely a read-mapping artifact than a disease variant (D-A-101).
        top = burden(defaults, wtp, "dominant")
        artifact = bool(_PARALOG_LOCUS.match(c["gene"]))
        lead = (f"{c['gene']} is a T-cell-receptor, immunoglobulin or other segmental-duplication paralog locus, where predictor calls are commonly "
                "mapping artifacts and no Mendelian disease is established; it is also " if artifact else f"{c['gene']} is ")
        return {"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": round(top, 2), "estimate": "unanchored_variant",
                "flag": "likely mapping artifact" if artifact else "not curated by ClinGen",
                "text": (f"{lead}not curated by ClinGen, so its inheritance is unknown: from zero (a recessive gene, one copy is a carrier) "
                         f"to about ${top:,.0f} chance-weighted burden (a dominant gene)"),
                "basis": (f"{src}. The upper end is the dominant-class burden: penetrance x (annual medical cost + lambda x utility decrement) over "
                          f"{defaults['years_of_illness']['value']:g} discounted years at {defaults['discount_rate']:.0%}; the lower end is a "
                          "recessive carrier. FLAG: a research-tier range for a gene with no curated disease relationship; no action is attached"
                          + ("; a call at a paralog locus is more likely a read-mapping artifact than a disease variant" if artifact else "")
                          + ". Not in any total")}
    if c["limited_only"]:
        # LIMITED (D-A-101, 2026-12-02): ClinGen classes the relationship Limited, so it has some evidence but little. It carries a labeled ESTIMATE,
        # the dominant-class burden weighted down for that evidence (an assumption, flagged), never the full figure and never a bare refusal.
        top = burden(defaults, wtp, "dominant") * LIMITED_WEIGHT
        return {"label": pl.ESTIMATED, "value_usd": round(top, 2), "estimate": "unanchored_variant", "flag": "ClinGen: Limited evidence only",
                "text": (f"ClinGen classes the {c['gene']} gene-disease relationship Limited: about ${top:,.0f} chance-weighted burden if the relationship "
                         f"is real, weighted {LIMITED_WEIGHT:g} for how little evidence supports it"),
                "basis": (f"{src}. The dominant-class burden (penetrance x (annual medical cost + lambda x utility decrement) over "
                          f"{defaults['years_of_illness']['value']:g} discounted years) times {LIMITED_WEIGHT:g}. FLAG: the weight is an assumption "
                          "(no published share of Limited relationships that later prove causal is registered here); the inheritance is unknown and "
                          "the person's own zygosity is not read; no action is attached. Not in any total")}
    modes, dis = set(c["modes"]), "; ".join(c["diseases"])
    one = bool(modes & set(ONE_COPY))
    xl = "XL" in modes
    ar = "AR" in modes
    parts: list[str] = []
    top = 0.0
    if one:
        v = burden(defaults, wtp, "dominant")
        top = max(top, v)
        parts.append(f"if one copy can cause {dis} (dominant, semidominant or mitochondrial): about ${v:,.0f} chance-weighted burden")
    if xl:
        v = burden(defaults, wtp, "x_linked_male")
        top = max(top, v)
        parts.append(f"X-linked: about ${v:,.0f} for a man; a woman with one copy is a carrier (zero, reproductive information)")
    if ar and not one:
        v = burden(defaults, wtp, "recessive_two_copies")
        parts.append(f"recessive: zero as a carrier of one copy; about ${v:,.0f} only with two pathogenic copies")
    if not parts:
        return {"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": None, "estimate": "unanchored_variant", "flag": "inheritance undetermined",
                "text": f"No figure: ClinGen records the inheritance of the {c['gene']} relationship as undetermined",
                "basis": f"{src}. Not in any total"}
    if ar and one:
        parts.append("its recessive disease needs two pathogenic copies")
    low = 0.0 if (ar or xl) else top
    rng = f" (a range from {_none_or_dollars(low)} to {_none_or_dollars(top)})" if top and low != top else ""
    out = {"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": round(top, 2), "estimate": "unanchored_variant", "flag": flag,
           "text": f"{c['gene']} ({dis}): " + "; ".join(parts) + rng,
           "basis": (f"{src}. Penetrance by inheritance class, annual medical cost and utility decrement over {defaults['years_of_illness']['value']:g} "
                     f"discounted years at {defaults['discount_rate']:.0%}, lambda = the engine's willingness to pay; no action is attached. "
                     f"FLAG: the person's own zygosity is not read here, and the defaults are rare-disease averages, not this gene's. "
                     "Not in any total")}
    return _by_zygosity(out, {"one": one, "ar": ar, "xl": xl}, defaults, wtp, zygosity)


def _copies(zygosity: str | None) -> str | None:
    """"one", "two" or "hemizygous" for a call's zygosity word; None when the call does not say."""
    z = str(zygosity or "").strip().lower()
    return "two" if z.startswith(("hom", "biallelic")) else "one" if z.startswith(("het", "mono")) else "hemizygous" if z.startswith("hemi") else None


def _by_zygosity(out: dict[str, Any], cls: dict[str, bool], defaults: dict, wtp: float, zygosity: str | None) -> dict[str, Any]:
    """The figure that applies to the person's own copy number, with the range kept as context (E-23, 2026-12-02: "the person's own zygosity is not
    read here" beside the report's own call). One copy of a dominant gene carries the dominant burden; one copy of a recessive gene is a carrier
    (zero); two copies carry the recessive burden (or the dominant one where that is larger); a man's one X carries the X-linked burden and a
    woman's one X is a carrier. A call that does not say its copies keeps the range."""
    n = _copies(zygosity)
    if n is None:
        return out
    dom = burden(defaults, wtp, "dominant") if cls["one"] else 0.0
    rec = burden(defaults, wtp, "recessive_two_copies") if cls["ar"] else 0.0
    xlv = burden(defaults, wtp, "x_linked_male") if cls["xl"] else 0.0
    v, why = {"two": (max(dom, rec, xlv), "two copies"), "one": (dom, "one copy"), "hemizygous": (max(dom, xlv), "one X in a man")}[n]
    carrier = v == 0.0 and (cls["ar"] or cls["xl"])
    what = ("a carrier of one copy of a recessive or X-linked gene: zero" if carrier else f"about ${v:,.0f} chance-weighted burden")
    return {**out, "value_usd": round(v, 2),
            "text": f"Your call is {why}: {what}. For any zygosity: " + str(out["text"]),
            "basis": str(out["basis"]).replace("FLAG: the person's own zygosity is not read here, and the defaults",
                                               f"FLAG: the figure is read for the call's zygosity ({why}); the defaults")}


#: the base-case cell of a recessive carrier's own-health row (coordinator, 2026-12-03)
CARRIER_ZERO_CELL = "$0 (a carrier of one copy; no effect expected)"
_CARRIER = re.compile(r"^([A-Z0-9-]+) CARRIER . HETEROZYGOTE HEALTH")
_TRAIT = re.compile(r"(EXTREME PREDICTION|SLOW-WAVE SLEEP)")
_MODIFIER = re.compile(r"CARRIER -- (MODIFIER_ALLELE|CODOMINANT_INTERMEDIATE|UNCERTAIN)")


def carrier_or_trait(row: dict, table: dict, defaults: dict | None = None) -> dict[str, Any] | None:
    """The shown value for the two other kinds of no-model row: a recessive-gene carrier's "heterozygote health", and a predicted trait value.

    A heterozygous carrier of a recessive gene is healthy for the recessive disease, so the figure is $0 (the carrier's own small effects are
    real but not costed per gene: one generic event rate would give every carrier gene the same number); its reproductive meaning is in the
    reproductive rows. A trait prediction (a lipid, heart-rate, blood-count or sleep value at an extreme) is not a condition: no cost attaches
    to a predicted trait value itself, and the diseases it bears on are priced under their own rows where the program has them."""
    name = str(row.get("finding") or "").strip().upper()
    m = _CARRIER.match(name)
    if m:
        c = classify(m.group(1), table)
        mode = (f"ClinGen lists {', '.join(c['modes'])} inheritance for {m.group(1)}" if c["modes"] else
                f"ClinGen has no established relationship for {m.group(1)}")
        # $0, SAID SO (coordinator, 2026-12-03): where every ClinGen curation of the gene is autosomal recessive, the evidence says a carrier
        # of one copy is unaffected, so the base-case cell prints the zero with its kind instead of "Not estimable"
        unaffected = c["modes"] == ["AR"]
        return {"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0, "estimate": "carrier_health", "flag": "a carrier's small effects are not costed per gene",
                "carrier_unaffected": unaffected, **({"cell": CARRIER_ZERO_CELL} if unaffected else {}),
                "text": (f"About zero as a carrier of one copy of {m.group(1)}: a recessive disease needs two copies, and a carrier's own health "
                         "effects, where any are published, are not costed per gene"),
                "basis": (f"{mode} (ClinGen gene-disease validity, CC0). The reproductive meaning (a partner who also carries) is in the "
                          "reproductive rows. FLAG: a heterozygote's small published effects are real but a generic event rate would give every "
                          "carrier gene one number; none is invented. Not in any total")}
    if str(row.get("category") or "").strip().upper() == "WELLNESS GENETICS":
        return {"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0, "estimate": "trait_prediction", "flag": "a wellness trait, not a condition",
                "text": "About zero: a wellness trait is not a condition, and no cost attaches to the trait itself",
                "basis": ("a wellness-genetics result (for example reduced antioxidant enzyme efficiency) describes a tendency with no disease "
                          "attached and no action the evidence supports, so no cost is formed; the diseases it might bear on are priced under their "
                          "own rows where the program has them. FLAG: a judgment from the evidence class, not a measured null. Not in any total")}
    mm = _MODIFIER.search(name)
    if mm:
        what = {"MODIFIER_ALLELE": "a modifier allele: it changes another finding's risk and has no disease of its own",
                "CODOMINANT_INTERMEDIATE": "an intermediate codominant genotype: its small effect is not separately costed",
                "UNCERTAIN": "an allele whose effect the evidence does not establish"}[mm.group(1)]
        return {"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0, "estimate": "modifier_allele", "flag": "no value of its own",
                "text": f"About zero: {what}",
                "basis": (f"the program's one-verdict rule: {what}, so no figure is formed for the allele itself; any effect on a related "
                          "finding is priced on that finding's row. FLAG: a judgment from the evidence classes, not a measured null. "
                          "Not in any total")}
    if _TRAIT.search(name):
        return {"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0, "estimate": "trait_prediction", "flag": "a predicted trait, not a condition",
                "text": "About zero: a predicted trait value is not a condition, and no cost attaches to the value itself",
                "basis": ("a lipid, heart-rate, blood-count or sleep prediction at an extreme describes a measurable trait; the diseases it bears "
                          "on are priced under their own rows (polygenic and Mendelian-randomization rows) where the program has them, and no "
                          "action is attached to the prediction. Not in any total")}
    return None


# RC2c (2026-12-02): a PREDICTED-damaging variant (a sequence model's call, no ClinVar assertion) in a gene no condition model anchors.
ALPHAMISSENSE_PRECISION = 0.90     # precision of the likely-pathogenic class (score above 0.564) on the paper's ClinVar benchmark (Cheng 2023, PMID 37733863)
_PREDICTED = re.compile(r"^PREDICTED-PATHOGENIC ([A-Z0-9-]+) \(")
_FURTHER = re.compile(r"^(\d+) FURTHER PREDICTED-DAMAGING VARIANT")
_PRED_SRC = ("AlphaMissense (Cheng J et al., Science 2023, PMID 37733863): the likely-pathogenic class (score above 0.564) was set for 90% precision "
             "on its ClinVar benchmark")


def _screening_ppv() -> float:
    """The program's own screening-prior weight for a predictor call with no ClinVar assertion (registry parameter, an assumption)."""
    from econ.parameters import params as _params
    return float(_params.value("predictor_ppv_no_clinvar"))


def predicted_estimate(gene: str, table: dict, defaults: dict, wtp: float) -> dict[str, Any]:
    """A predicted-pathogenic variant's labeled range: the inheritance-aware burden times the chance the call is real, never priced as affected for
    a recessive carrier. The chance runs from the program's screening prior (the low weight) to AlphaMissense's published benchmark precision (the
    high weight); both are stated, and the benchmark precision overstates a screening setting (ClinVar-enriched), which is why it is the ceiling."""
    base = estimate(gene, table, defaults, wtp)
    lo_w, hi_w = _screening_ppv(), ALPHAMISSENSE_PRECISION
    if base is None or base.get("value_usd") is None:
        why = (base or {}).get("text") or f"No figure for {gene}"
        return {**(base or {}), "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": None, "estimate": "predicted_variant",
                "text": f"{why}; the variant is a sequence-model prediction, not a ClinVar assertion",
                "basis": f"{(base or {}).get('basis', '')}. {_PRED_SRC}. Not in any total"}
    c = classify(gene, table)
    one = bool(set(c["modes"]) & set(ONE_COPY)) or not c["listed"]
    top = float(base["value_usd"])
    low_zero = (not one) or ("AR" in c["modes"]) or ("XL" in c["modes"]) or not c["listed"]
    hi_v = hi_w * top
    lo_v = 0.0 if low_zero else lo_w * top
    dis = "; ".join(c["diseases"]) or "a disease not curated by ClinGen"
    return {"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": round(hi_v, 2), "estimate": "predicted_variant",
            "flag": "research tier: a prediction, not an assertion; chance-weighted burden, not an averted cost",
            "text": (f"{gene} predicted pathogenic by a sequence model (no ClinVar assertion), {dis}: from {_none_or_dollars(lo_v)} to about "
                     f"${hi_v:,.0f} chance-weighted burden (the one-copy burden of ${top:,.0f} weighted by the chance the call is real, "
                     f"{lo_w:.0%} to {hi_w:.0%}; zero where the gene is recessive and the person carries one copy)"),
            "basis": (f"{base['basis'].replace('Not in any total', '').strip()} Weight on the call: the low end is the program's screening prior "
                      f"({lo_w:.0%}, an assumption: a predictor call outside ClinVar-enriched benchmarks is far less likely to be real); the high end is "
                      f"{_PRED_SRC}, so {hi_w:.0%} is a ceiling. A splice-disruption prediction is weighted the same here. Research tier, not in any total")}


def further_predicted(n: int, defaults: dict, wtp: float) -> dict[str, Any]:
    """The summary row of predicted-damaging variants not listed one by one: no sum (the genes are not kept on the row), a per-variant reference."""
    top = ALPHAMISSENSE_PRECISION * burden(defaults, wtp, "dominant")
    return {"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": None, "estimate": "predicted_variant_group",
            "flag": "research tier: a count of predictions, not a sum",
            "text": (f"No sum for these {n} variants: their genes are not kept on this row. Each is valued like a named one (see the listed "
                     f"predicted-pathogenic rows): zero for a recessive-gene carrier or a gene without an established disease, at most about ${top:,.0f} "
                     "chance-weighted burden per variant where one copy can cause disease"),
            "basis": (f"Per-variant ceiling = the dominant-class burden (penetrance x (annual medical cost + lambda x utility decrement) over "
                      f"{defaults['years_of_illness']['value']:g} discounted years at {defaults['discount_rate']:.0%}) x {ALPHAMISSENSE_PRECISION:.0%}, "
                      f"{_PRED_SRC}. FLAG: summing needs each variant's gene, which this row does not keep; most predicted variants are in genes "
                      "where one copy causes no disease, so the sum is far below N times the ceiling. Research tier, not in any total")}


def predicted_shown(row: dict, wtp: float) -> list[dict[str, Any]]:
    """The shown value for a predicted-damaging row: one named variant, or the "N further" summary."""
    name = str(row.get("finding") or row.get("label") or "").strip().upper()
    table, defaults = _load(INHERITANCE_PATH), _load(DEFAULTS_PATH)
    if not defaults:
        return []
    m = _PREDICTED.match(name)
    if m and table:
        return [predicted_estimate(m.group(1), table, defaults, wtp)]
    m = _FURTHER.match(name)
    if m:
        return [further_predicted(int(m.group(1)), defaults, wtp)]
    if name.startswith("PREDICTED-PATHOGENIC VARIANT AT"):
        return [{"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": None, "estimate": "predicted_variant", "flag": "no gene",
                 "text": "No figure: the variant lies in no annotated gene, so no inheritance or disease can be assigned",
                 "basis": f"{_PRED_SRC}. Not in any total"}]
    return []


def shown_for(row: dict, wtp: float) -> list[dict[str, Any]]:
    """The shown value for a ClinVar pathogenic row that names a gene (empty for any other row, or when the tables are missing)."""
    predicted = predicted_shown(row, wtp)
    if predicted:
        return predicted
    gene = gene_of(row)
    table, defaults = _load(INHERITANCE_PATH), _load(DEFAULTS_PATH)
    other = carrier_or_trait(row, table or {})
    if other is not None:
        return [other]
    if gene is None or not table or not defaults:
        return []
    out = estimate(gene, table, defaults, wtp, zygosity=row.get("zygosity"))
    return [out] if out else []


__all__ = ["ALPHAMISSENSE_PRECISION", "DEFAULTS_PATH", "INHERITANCE_PATH", "annuity", "burden", "carrier_or_trait", "classify", "estimate",
           "further_predicted", "gene_of", "predicted_estimate", "predicted_shown", "shown_for"]
