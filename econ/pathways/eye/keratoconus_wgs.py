# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Keratoconus from whole-genome sequencing alone: what a WGS result can say, and what it is worth (2026-10-13).

The program had no keratoconus test (no gene, SNP, registry condition or pathway). This module is the analysis the author asked for, restricted to
what a genome supplies: common-variant risk (a polygenic score) and rare variants in the genes linked to the cornea. It prices NOTHING into the
person's total; it reports the absolute risk a result implies, the most a perfect early-detection program could be worth, and the break-even.

WHAT THE LITERATURE SUPPORTS (every number below carries its PMID; docs/research/keratoconus/kc_inputs.json has the verbatim quotes, 80 of 80
checked against the abstract or open full text):
  * Common variants: 36 loci, 12.5% of heritability (Hardcastle 2021, PMID 33649486); a PRS has AUC 0.70 to 0.76 (He 2022, PMID 35446358; Hardcastle
    0.737 with sex; He 2025 0.72 with age and sex, OR 2.28 per SD, PMID 39535071). Top-decile odds ratio 3.85 (95% CI 1.21-12.22) for incident,
    imaging-defined keratoconus in young adults (Lee 2024, PMID 38740237).
  * Rare variants: no ClinGen-curated keratoconus gene. VSX1 is Moderate (one GenCC submitter) or Limited (three); DOCK9 Limited; no GenCC keratoconus
    entry for SOD1, LOX, ZEB1, TGFBI, COL5A1, ZNF469, MIR184. Unselected cases show no enrichment (Lucas 2018, PMID 29924831; Yao 2025 WGS of 830
    cases, PMID 39762938). Only MIR184 (EDICT), ZNF469 (brittle cornea) and the Ehlers-Danlos genes are validated, and for SYNDROMIC disease.
  * Action: corneal cross-linking (CXL) halts progression (Cochrane RR 0.03 for a 2-diopter rise at 36 months, very-low-quality evidence, PMID
    25803325; 7-year RCT follow-up, no treated eye progressed, PMID 26307513). Its lifetime value among diagnosed patients is published (Lindstrom
    2021: dominant, +1.88 QALY, -$8,677, PMID 33210975; Rapuano 2025: +2.97 QALY, -$38,897, PMID 40981503), both industry-authored. NO trial
    compares early with late CXL, and NO analysis values genetic, polygenic or family screening for keratoconus.

THE METHOD IS A CEILING, NOT A POINT ESTIMATE. The benefit of finding a case earlier than usual care does is not measured anywhere, so no base case is
invented. The ceiling assumes surveillance catches every case inside its window and recovers the full per-patient CXL gain for every case that would
otherwise present with severe disease (81.8%, PMID 42540651); every assumption favors the program. If the ceiling does not cover the program's
cost, no efficacy assumption could. Otherwise the break-even is the share of that ceiling the program must achieve.

THE POLYGENIC MODEL is a normal score with a logistic risk, r(z) = expit(a + b z), b = ln(OR per SD), a solved so that the mean risk equals the
prevalence. Its implied AUC and top-decile odds ratio are returned beside the published ones as a consistency check.

WHERE IT RUNS. The polygenic score is a panel of the program's Expanded PGS section (risk/pgs_catalog.py, PGS002292): scored by position on a whole genome,
with European frequencies from data/pgs_af/, and withheld below 90% locus coverage. `risk_at_percentile` turns that percentile into an absolute risk.

NOT COVERED: environmental drivers invisible to a genome (eye rubbing OR 3.09, atopy, sleep apnea); the SNV-only limit (TNXB exons 32-44 lie beside a
pseudogene); non-European ancestries (the score was validated in Europeans); a family history, which carries more risk than any score (3.3% to 9%
manifest keratoconus in first-degree relatives, PMID 10951465, PMID 32969859) but is not a WGS input.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.keratoconus_wgs` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.keratoconus_wgs"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "keratoconus_wgs", _sys.modules[__name__])

from collections.abc import Mapping
from typing import Any

from core.text_format import ordinal
from econ.parameters.params import price_year as _price_year, value as _param_value
from risk.clinical_variants import CIS_PHASE_NOTE
from risk.keratoconus_risk import (ESTIMAND_NOTE, ND, Input, _expit, _grid, calibrate,  # noqa: F401  (re-exported names)
                                   risk_at_percentile, tier_risks, INPUTS as _RISK_INPUTS)

WTP = _param_value("wtp_per_qaly")
DISCOUNT = _param_value("discount_rate")  # the registry's discount_rate (3%)




INPUTS: dict[str, Input] = {
    **_RISK_INPUTS,   # "prevalence" and "or_per_sd": the same Input objects as `risk.keratoconus_risk.INPUTS`
    "cxl_qaly": Input(
        1.88, 1.88, 2.97, "published",
        "PMID 33210975; PMID 40981503",
        "QALYs gained per keratoconus patient treated with cross-linking over a lifetime versus none: 1.88 (Lindstrom 2021, US discrete-event model, mean "
        "age 31, 3% discount) to 2.97 (Rapuano 2025); both industry-authored, abstract-only (owner-attested), no trial measures it"),
    "cxl_saving": Input(
        8677.0, 8677.0, 38897.0, "published",
        "PMID 33210975; PMID 40981503",
        "lifetime direct medical cost saved per patient by cross-linking: $8,677 (Lindstrom, 2019 USD, restated to the price year in `cxl_saving_price_year`) to "
        "$38,897 (Rapuano, 2025 USD); the saving is mostly avoided keratoplasty and contact-lens care"),
    "share_late": Input(
        0.818, 0.818, 0.818, "published",
        "PMID 42540651",
        "share of keratoconus patients with severe disease at presentation (635 of 797, US academic center, Pentacam-detected 2014-2021); a referral "
        "series that selects toward advanced disease"),
    "treatment_age": Input(
        31.0, 31.0, 31.0, "published",
        "PMID 33210975",
        "mean age at which the modeled patients are treated (Lindstrom); the CXL values are lifetime totals discounted to this age"),
    "window_end": Input(
        40.0, 40.0, 40.0, "assumption",
        "PMID 28039037",
        "last age at which surveillance can still find a case early; the mean age at diagnosis is 28.3 years (Godefrooij 2017) but no age distribution "
        "was found, so 40 is an assumption that favors the program"),
}

#: CY2026 Medicare Physician Fee Schedule non-facility national amounts (total RVU x the 33.4009 conversion factor), read from the CMS file
#: rvu26c.zip: [web:cms-pfs-2026-rvu]
CPT = {"92025": (37.07, "computerized corneal topography"),
       "92004": (149.64, "comprehensive ophthalmological exam, new patient"),
       "92014": (127.26, "comprehensive ophthalmological exam, established patient")}

#: surveillance programs: label -> (kind, whether each round carries a dedicated exam). A "once" program is done at the later of the person's age and
#: 18; a "biennial" one starts at the later of the person's age and 10 and repeats every 2 years to the end of the window.
PROGRAMS = {
    "one topography added to a routine eye exam": ("once", False),
    "one dedicated eye exam and topography": ("once", True),
    "dedicated eye exam and topography every 2 years to 40": ("biennial", True),
}


def schedule(kind: str, age_now: float, window_end: float | None = None) -> tuple:
    """Ages at which a program's rounds fall for a person of `age_now`; empty once the surveillance window has closed."""
    end = INPUTS["window_end"].value if window_end is None else window_end
    if age_now > end:
        return ()
    if kind == "once":
        return (max(age_now, 18.0),)
    start = max(age_now, 10.0)
    ages, a = [], start
    while a <= end:
        ages.append(a)
        a += 2.0
    return tuple(ages)

#: genes linked to the cornea, with the strength of the keratoconus evidence (GenCC / ClinGen as read 2026-10-13, kc_inputs.json)
RARE_GENES = {
    "VSX1": ("Moderate (one GenCC submitter) to Limited (three) for non-syndromic keratoconus", "PMID 21976959; PMID 29924831"),
    "DOCK9": ("Limited (one GenCC submitter)", ""),
    "MIR184": ("EDICT syndrome (AD, GenCC Definitive; corneal dystrophy, iris hypoplasia, congenital cataract, stromal thinning); validated for the syndrome, not for isolated keratoconus", "PMID 29111844"),
    "ZNF469": ("brittle cornea syndrome 1 (biallelic; GenCC Definitive); rare heterozygous alleles: enriched in one cohort (PMID 24895405), not in a "
               "larger one (PMID 29228253), and 0 of 4 loss-of-function carriers had keratoconus (PMID 25564447)", "PMID 18452888; PMID 33737726"),
    "PRDM5": ("brittle cornea syndrome 2 (biallelic; GenCC Definitive); some heterozygous carriers have mildly thin corneas, keratoconus or blue "
              "sclera (no penetrance published)", "PMID 21664999; PMID 24895405"),
    "COL5A1": ("classical Ehlers-Danlos syndrome (AD, GenCC Definitive); enriched in burden tests; no GenCC keratoconus entry", "PMID 33737726"),
    "COL5A2": ("classical Ehlers-Danlos syndrome (AD, GenCC Definitive); keratoconus is reported in Ehlers-Danlos syndrome", "PMID 33737726"),
    "AIPL1": ("Leber congenital amaurosis 4 (AR, GenCC Definitive): keratoconus in AIPL1 Trp278X families, and in 29% of children with LCA "
              "of any gene", "PMID 11548141; PMID 8195961"),
    "COL1A1": ("osteogenesis imperfecta / COL1A1 Ehlers-Danlos (AD, GenCC Definitive): 2 of 37 OI patients had overt keratoconus", "PMID 37074408"),
    "WNT1": ("osteogenesis imperfecta 15 (AR) and juvenile osteoporosis (AD), GenCC Definitive / Strong; keratoconus reported in OI",
             "PMID 37074408"),
    "COL2A1": ("enriched in burden tests; no GenCC keratoconus entry", "PMID 33737726"),
    "TNXB": ("Ehlers-Danlos syndrome due to tenascin-X deficiency (AR, GenCC Definitive); enriched in burden tests; exons 32-44 lie beside the TNXA pseudogene and are unreliable with short reads", "PMID 33737726"),
    "TGFBI": ("corneal dystrophies; rare keratoconus variants in research families; no GenCC keratoconus entry", "PMID 34136477"),
    "SOD1": ("no GenCC keratoconus entry", ""),
    "LOX": ("linkage-supported; no GenCC keratoconus entry", "PMID 27350955"),
    "ZEB1": ("posterior polymorphous corneal dystrophy; no GenCC keratoconus entry", ""),
}
RARE_VARIANT_NOTE = (
    "No share of unselected keratoconus cases is explained by a rare P/LP variant (null enrichment in 385 cases, PMID 29924831; no significant gene in "
    "830 cases by WGS, PMID 39762938); research families give 4.5% of families (4 of 88, PMID 34136477), an upper bound. A P/LP variant in these genes "
    "is reported as a finding of its own condition, never as a keratoconus risk.")


# The polygenic model (`_expit`, `_grid`, `calibrate`, `tier_risks`, `risk_at_percentile`) lives in
# `risk/keratoconus_risk.py` and is imported above; the economics of a program follow.


# ── the impact of a program ────────────────────────────────────────────────────────────────────────────────────────────
def _cxl_saving_price_year() -> float:
    from econ.totals.modeled_total import CPI_MEDICAL_CARE
    return INPUTS["cxl_saving"].value * CPI_MEDICAL_CARE[_price_year()] / CPI_MEDICAL_CARE[2019]


def programme_cost(ages: tuple, with_exam: bool, age_now: float, rate: float = DISCOUNT) -> float:
    """Present value, at `age_now`, of the program's rounds. The first exam is a new-patient exam, later ones are established-patient exams; a
    topography is added at every round."""
    cost, first = 0.0, True
    for a in ages:
        c = CPT["92025"][0]
        if with_exam:
            c += CPT["92004"][0] if first else CPT["92014"][0]
        cost += c * (1.0 + rate) ** -(a - age_now)
        first = False
    return cost


def ceiling_value(risk: float, age_now: float, set_: str = "lindstrom", rate: float = DISCOUNT, wtp: float = WTP) -> dict:
    """Per person, the most the program could be worth: every case caught in the window, the full per-patient CXL gain recovered for every
    case that would otherwise present with severe disease. Discounted from the treatment age to `age_now`."""
    I = INPUTS
    q = I["cxl_qaly"].low if set_ == "lindstrom" else I["cxl_qaly"].high
    s = _cxl_saving_price_year() if set_ == "lindstrom" else I["cxl_saving"].high
    t = max(I["treatment_age"].value, age_now)
    df = (1.0 + rate) ** -(t - age_now)
    per_case = I["share_late"].value * (q * wtp + s) * df
    return {"per_case": per_case, "per_person": risk * per_case, "qaly_per_person": risk * I["share_late"].value * q * df,
            "saving_per_person": risk * I["share_late"].value * s * df}


def impact(age_now: float, prevalence: float | None = None, or_per_sd: float | None = None, rate: float = DISCOUNT) -> dict:
    """The full analysis for a person of `age_now`: absolute risk by score tier, then each program's cost against the ceiling."""
    I = INPUTS
    prev = I["prevalence"].value if prevalence is None else prevalence
    orsd = I["or_per_sd"].value if or_per_sd is None else or_per_sd
    tr = tier_risks(prev, orsd)
    tiers = {"everyone": (1.0, tr["mean_risk"])}
    for k in ("top_1pct", "top_5pct", "top_10pct"):
        tiers[k] = (tr[k]["fraction"], tr[k]["risk"])
    tiers["rest_90pct"] = (0.9, tr["top_10pct"]["rest_risk"])
    window_open = age_now <= I["window_end"].value
    out = {"age": age_now, "prevalence": prev, "or_per_sd": orsd, "model": tr, "window_open": window_open,
           "window_note": (None if window_open else f"age {age_now:g} is past {I['window_end'].value:g}, the end of the surveillance window (an assumption): "
                           "a new case found now is no longer 'early'; the genome result changes nothing about screening"),
           "tiers": {}}
    for name, (frac, risk) in tiers.items():
        row = {"fraction": frac, "lifetime_risk": risk, "one_in": (1.0 / risk if risk else None), "programs": {}}
        for pname, (kind, exam) in PROGRAMS.items():
            cost = programme_cost(schedule(kind, age_now), exam, age_now, rate) if window_open else 0.0
            row["programs"][pname] = {"cost_pv": cost}
            for set_ in ("lindstrom", "rapuano"):
                cv = ceiling_value(risk, age_now, set_, rate) if window_open else {"per_person": 0.0, "qaly_per_person": 0.0, "saving_per_person": 0.0}
                be = (cost / cv["per_person"]) if cv["per_person"] > 0 and cost > 0 else None
                row["programs"][pname][set_] = {**cv, "net_at_ceiling": cv["per_person"] - cost, "break_even_share": be}
        out["tiers"][name] = row
    return out


def rare_variant_flags(clinical_variants_result: Mapping[str, Any] | None) -> list:
    """P/LP variants the classifier found in the cornea-linked genes, each with its evidence class. Reporting only, never a risk."""
    out = []
    for bucket, rows in ((clinical_variants_result or {}).get("buckets") or {}).items():
        for r in rows or ():
            g = str(r.get("gene") or "").upper()
            if g in RARE_GENES:
                ev, src = RARE_GENES[g]
                out.append({"gene": g, "bucket": bucket, "condition": r.get("condition"), "zygosity": r.get("zygosity"),
                            "keratoconus_evidence": ev, "source": src, "note": RARE_VARIANT_NOTE})
    return out


# ── the person's keratoconus assessment (2026-10-13; owner: "give risk assesment for if a person is impacted") ───────────────────────
#: brittle cornea syndrome: the one cornea genotype a genome can call as affected-consistent (recessive; GenCC Definitive for both genes)
BCS = {"ZNF469": ("brittle cornea syndrome 1", "OMIM:229200", "PMID 18452888"),
       "PRDM5": ("brittle cornea syndrome 2", "OMIM:614170", "PMID 21664999")}
BCS_ACTIONS = (
    "Protective polycarbonate spectacles to prevent ocular rupture, monitoring of vision and hearing, and assessment for skeletal "
    "complications such as developmental dysplasia of the hip are the mainstays of management (Burkitt Wright 2013, PMID 23642083).",
    "Corneal rupture may be the first sign (PMID 23642083); one case report describes corneal perforation after cross-linking in a "
    "keratoconus patient with ZNF469 variants (Zhang 2019, PMID 31107761), so an ophthalmologist should know the result before any "
    "corneal procedure.",
)
CANNOT_SAY = (
    "Whether the person has keratoconus now: that needs corneal topography or tomography, not DNA.",
    "Eye rubbing (odds ratio 3.09) and allergy, asthma or eczema (odds ratios 1.42 to 2.95), which a genome cannot see (Hashemi 2020, "
    "PMID 31498247).",
    "A family history, which carries more risk than any score: 3.3% to 9% of first-degree relatives have manifest keratoconus "
    "(PMID 10951465; PMID 32969859).",
    "Rare variants explain no measurable share of unselected keratoconus (PMID 29924831; PMID 39762938), so a normal rare-variant screen "
    "does not lower the risk.",
    "TNXB exons 32-44 lie beside a pseudogene and are unreliable with short reads; the score was validated in European ancestry only.",
)
_STATE_ORDER = {"affected": 3, "possible_compound_het": 2, "carrier": 1}


def _tier_label(pct: float) -> str:
    return ("top 1%" if pct >= 99 else "top 5%" if pct >= 95 else "top 10%" if pct >= 90 else "bottom 10%" if pct <= 10 else "middle of the range")


def _brittle_cornea(cvr: Mapping[str, Any] | None) -> dict:
    if not cvr or not cvr.get("available", True) or "buckets" not in cvr:
        return {"state": "not_screened", "genes": [], "variants": [],
                "meaning": "The ClinVar variant screen did not run on this input, so brittle cornea syndrome was not assessed."}
    hits = [r for b in ("affected", "possible_compound_het", "carrier") for r in (cvr["buckets"].get(b) or ())
            if str(r.get("gene") or "").upper() in BCS]
    if not hits:
        scope = cvr.get("assay_scope") or "UNKNOWN"
        reach = ("so this genome gives no sign of brittle cornea syndrome" if scope == "WGS" else
                 f"but this input's scope is {scope} ({cvr.get('assay_scope_note') or 'not declared'}), so a negative result covers only "
                 "the positions it contains")
        return {"state": "none_found", "genes": [], "variants": [], "assay_scope": scope,
                "meaning": ("No pathogenic or likely pathogenic ZNF469 or PRDM5 variant (1 star or more) was found, " + reach + ". A screen "
                            "against known ClinVar variants can miss a new one.")}
    worst = max(hits, key=lambda r: _STATE_ORDER.get(r.get("category"), 0))
    cat, gene = worst.get("category"), str(worst.get("gene")).upper()
    name, omim, src = BCS[gene]
    variants = [{k: r.get(k) for k in ("gene", "chrom", "pos", "ref", "alt", "zygosity", "significance", "stars", "condition")} for r in hits]
    if cat == "affected":
        state, meaning = "affected_consistent", (
            f"Two copies of a pathogenic {gene} variant: consistent with {name} ({omim}; {src}), a recessive disorder of extreme corneal "
            "thinning and fragility. This is a finding to confirm clinically (corneal thickness, blue sclerae, hearing), not a keratoconus risk.")
    elif cat == "possible_compound_het":
        state, meaning = "possible_compound_heterozygote", (
            f"Two different pathogenic {gene} variants: {name} ({omim}) IF they are on opposite copies; phase is unknown without testing the "
            f"parents or long reads. {CIS_PHASE_NOTE} Confirm clinically.")
    else:
        state, meaning = "carrier", (
            f"One pathogenic {gene} variant: a carrier of {name}, which is recessive; carriers are typically unaffected. Four ZNF469 "
            "loss-of-function carriers examined had no keratoconus (PMID 25564447); some PRDM5 carriers have mildly thin corneas or blue sclera "
            "(PMID 24895405). Relevant to a partner's results. The single-copy link to aortic disease is GenCC Limited (one submitter) and is "
            "not reported as a risk.")
    out = {"state": state, "genes": sorted({v["gene"] for v in variants}), "variants": variants, "meaning": meaning}
    if state in ("affected_consistent", "possible_compound_heterozygote"):
        out["actions"] = list(BCS_ACTIONS)
    return out


def _polygenic(expanded_pgs: dict | None, age: float | None) -> dict:
    panel = ((expanded_pgs or {}).get("panels") or {}).get("keratoconus") or {}
    res = panel.get("result") or {}
    if res.get("status") != "computed" or res.get("percentile") is None:
        why = res.get("reason") or ("the polygenic score did not run on this input" if not expanded_pgs else
                                    "the keratoconus score is not available in this build")
        return {"state": "not_assessable", "reason": why,
                "meaning": "Polygenic keratoconus risk could not be assessed from this input: " + why}
    pct = min(max(float(res["percentile"]), 0.1), 99.9)
    r = risk_at_percentile(pct)
    end = INPUTS["window_end"].value
    window_open = age is None or age <= end
    out = {"state": "assessed", "percentile": round(pct, 1), "tier": _tier_label(pct), "lifetime_risk": round(r["lifetime_risk"], 5),
           "one_in": round(r["one_in"]), "relative_to_average": round(r["relative_to_average"], 2),
           "unaffected_share": round(1 - r["lifetime_risk"], 4), "coverage": res.get("coverage"), "window_open": window_open,
           "validated_in": "European ancestry only", "estimand_note": ESTIMAND_NOTE,
           "meaning": (f"Polygenic keratoconus risk: {ordinal(pct)} percentile ({_tier_label(pct)}); lifetime risk {r['lifetime_risk'] * 100:.2f}% "
                       f"(1 in {r['one_in']:.0f}), {r['relative_to_average']:.1f} times the population prevalence of "
                       f"{INPUTS['prevalence'].value * 100:.2f}%, calibrated to the population prevalence (a lifetime risk would be higher; "
                       "see the note on the model). {(1 - r['lifetime_risk']) * 100:.1f}% of people with this score never develop "
                       "keratoconus.")}
    if age is None:
        out["window_note"] = ("Age not given: keratoconus usually presents before about 40 (mean age at diagnosis 28.3, PMID 28039037), and a "
                              "result changes screening only before then.")
    elif window_open:
        out["window_note"] = (f"At {age:g}, inside the window (to about 40, assumed) in which earlier detection is possible. The lowest-cost check "
                              f"the analysis prices is one corneal topography added to a routine eye exam (CPT 92025, ${CPT['92025'][0]:.2f}, CY2026 "
                              "Medicare); how much earlier detection improves on usual care is unmeasured.")
    else:
        out["window_note"] = (f"At {age:g}, past the age (about 40, assumed) by which keratoconus usually presents, so a genome result no longer "
                              "changes screening; an existing diagnosis is unaffected by it.")
    return out


def person_assessment(expanded_pgs: dict | None, clinical_variants: Mapping[str, Any] | None, age: float | None = None) -> dict:
    """Is this person impacted? Brittle cornea syndrome genotype (the only affected-consistent call a genome supports here), the polygenic
    keratoconus risk with its absolute lifetime risk, other cornea-gene findings, 0-star ClinVar labels seen, and what a genome cannot say.
    Reporting only: NOTHING is priced into the person's total (project decision open)."""
    bcs = _brittle_cornea(clinical_variants)
    pg = _polygenic(expanded_pgs, age)
    other = [f for f in rare_variant_flags(clinical_variants) if f["gene"] not in BCS]
    zero = [{**z, "why_not_reported": (
                "ClinVar lists this variant as pathogenic with 0 review stars (no assertion criteria), below the 1-star floor; rare variants "
                "in these genes are not an established keratoconus risk (PMID 29924831; PMID 39762938; for ZNF469 PMID 29228253)")}
            for z in ((clinical_variants or {}).get("zero_star_noted") or ())]
    if bcs["state"] == "affected_consistent":
        level, head = "affected_consistent", bcs["meaning"]
    elif bcs["state"] == "possible_compound_heterozygote":
        level, head = "possibly_affected", bcs["meaning"]
    elif pg["state"] == "assessed" and pg["percentile"] >= 90:
        level, head = "elevated_risk", pg["meaning"]
    elif pg["state"] == "assessed":
        level, head = "not_elevated", pg["meaning"]
    else:
        level, head = "not_assessable", pg["meaning"]
    if bcs["state"] == "carrier":
        head += " " + bcs["meaning"]
    return {"condition": "keratoconus and brittle cornea syndrome", "priced": False, "age": age, "level": level, "headline": head,
            "brittle_cornea": bcs, "polygenic": pg, "other_cornea_findings": other, "zero_star_noted": zero,
            "cannot_say": list(CANNOT_SAY),
            "note": ("A genome cannot diagnose keratoconus. The only affected-consistent call it supports here is a biallelic brittle cornea "
                     "syndrome genotype; keratoconus itself is reported as a risk. Nothing is priced into the person's total.")}
