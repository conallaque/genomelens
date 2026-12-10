# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Labeled, cited estimates for the report rows that would otherwise carry no figure (RC2, the project's report-completeness plan, 2026-12-01).

Layer: L1 economics (totals). Producer: `modeled_total.build` (`row_estimates`, from the same inputs the decisions use); consumer:
`projected_value.entry_for`, which shows an estimate on the row it belongs to as a `shown_values` item. An estimate is shown BESIDE the
row's verdict and is never a projected value, so no verdict, count, total or headline moves (the evidence-qualified total and the
projected total are untouched; `tests/unit/test_row_estimates_rc2.py` holds that invariant).

THE PROJECT'S RULES (2026-11-28/29, 12-01): estimate instead of refusing; an uncertain value uses the paper's printed figure, is flagged,
and carries a small citation; 2026 dollars; the evidence-qualified figure stays separate, never merged.

ESTIMATES
- Warfarin with one of CYP2C9 and VKORC1 uncalled. With both called, the program shows the testing strategy's population average
  (Meckley 2010, +0.003 QALY and +$162 per patient starting warfarin, every genotype, no result by genotype) times the ten-year chance
  of a prescription, never a personal decision value. That average does not depend on the uncalled gene, so the same figure is shown on
  the called gene's row as an estimate, flagged (the qualified verdict, "not assessable from this input", stands).
"""
from __future__ import annotations

import functools
import json
import math
import re
from pathlib import Path
from typing import Any

from core import provenance_labels as pl

WARFARIN_GENES = frozenset({"CYP2C9", "VKORC1"})
_WARFARIN_PARTIAL = "warfarin dosing needs both CYP2C9 and VKORC1 called"


def _warfarin_partial(pgx_unresolved) -> str | None:
    """The uncalled warfarin gene when the build excluded a warfarin row for it, else None."""
    for x in pgx_unresolved or ():
        reason = str(x.get("reason") or "")
        if reason.startswith(_WARFARIN_PARTIAL):
            return next((g for g in sorted(WARFARIN_GENES) if f"{g} is not called" in reason), None)
    return None


def warfarin_estimate(*, missing: str, wtp: float) -> dict[str, Any] | None:
    """The figure a genotype with BOTH genes called shows (`projected_value._population_projection`): the testing strategy's value per
    patient tested (Meckley 2010) times the sourced ten-year chance of a warfarin prescription, flagged that the partner gene is not called."""
    from econ.methods.exposure_semantics import PROPOSED_TEN_YEAR_P_RX
    from econ.totals.modeled_total import testing_strategy_value
    t = testing_strategy_value("warfarin", wtp)
    per = t.get("nmb_per_patient_tested")
    key = next((k for k in PROPOSED_TEN_YEAR_P_RX if k.startswith("warfarin")), None)
    if per is None or key is None:
        return None
    p = float(PROPOSED_TEN_YEAR_P_RX[key])
    v = float(per) * p
    called = sorted(WARFARIN_GENES - {missing})
    return {"kind": "warfarin_partial_call", "genes": sorted(WARFARIN_GENES), "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": round(v, 2),
            "per_patient_tested_usd": round(float(per), 2), "p_prescription_10y": p,
            "text": (f"Estimate of the value of genotype-guided warfarin dosing: about ${v:,.2f} (${float(per):,.2f} per patient tested x a "
                     f"{p:g} ten-year chance of a warfarin prescription)"),
            "basis": ("Meckley 2010 (PMID 20014877): +0.003 QALY and +$162 (2007 dollars, the test included) per patient starting warfarin, "
                      "genotype-guided against standard dosing, every genotype, restated to 2026 dollars; the ten-year chance of a "
                      "prescription is derived on labeled treatment-share assumptions. The figure a genotype with both genes called shows. "
                      f"FLAG: {missing} is not called in this input; the source has no result by genotype, so its average applies to the "
                      f"called {', '.join(called)} result. Not in any total"),
            "flag": f"{missing} not called"}


def warfarin_person_estimate(genotypes: dict | None, rows, *, wtp: float, ancestry: str | None = None) -> dict[str, Any] | None:
    """The person-level warfarin value for this genotype (`econ.totals.warfarin_genotype`), when the genome has a warfarin row and at least one of VKORC1 and CYP2C9 is called."""
    g = genotypes or {}
    text = " ".join(_row_text(r) for r in rows or ())
    if not g or "WARFARIN" not in text:
        return None
    from econ.totals import warfarin_genotype as W
    vk = g.get("VKORC1")
    vk = W.VKORC1_FROM_CODE.get(str(vk), vk) if vk else None
    return W.person_value(vkorc1=vk, cyp2c9=g.get("CYP2C9"), cyp4f2=g.get("CYP4F2"), ancestry=ancestry, wtp=wtp)


def _null(kind: str, genes: list[str], text: str, basis: str, flag: str, **kw: Any) -> dict[str, Any]:
    """A published null or a priced-at-zero action: the figure is zero, with what was measured and why nothing more is formed. Labeled Calculated
    from published data, never Published or Estimated: the text carries dollar figures, which the parity audit accepts only inside an
    illustration labeled as a calculation (`report.econ_anchor.ILLUSTRATIVE_BADGES`). Whether the zero follows from a printed null or is the
    program's judgment is in `flag` and `basis`."""
    kw.pop("published", None)
    return {"kind": kind, "genes": genes, "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0, "text": text,
            "basis": basis + ". Not in any total", "flag": flag, **kw}


#: the iron panel a hemochromatosis work-up orders, at the Medicare Clinical Laboratory Fee Schedule 2026 (iron 83540 $6.47, iron-binding capacity
#: 83550 $8.74, ferritin 82728 $13.63): the price D-A-122 found "not found" though it is on the schedule
IRON_PANEL_USD = 6.47 + 8.74 + 13.63
IRON_PANEL_SOURCE = "CMS Clinical Laboratory Fee Schedule 2026: iron CPT 83540 $6.47, iron-binding capacity 83550 $8.74, ferritin 82728 $13.63"


def _hfe_labs_sentence(labs: dict | None, sex: str | None) -> str:
    """What the supplied labs say about the HFE row's open flag, "a compound heterozygote with high ferritin is not priced" (D-A-122: labs were
    supplied and the row did not read them). Ferritin above 300 ng/mL in a man or 200 in a woman, with transferrin saturation above 45%, is the
    iron-overload work-up threshold of the hemochromatosis guidelines (EASL 2022, read from its summary: to be checked against the paper)."""
    ferritin, ts = (labs or {}).get("ferritin"), (labs or {}).get("transferrin_sat")
    if ferritin is None:
        return "FLAG: no ferritin was supplied to this run, so whether a compound heterozygote has high ferritin is not read, and that case is not priced"
    limit = 200.0 if str(sex or "").strip().lower()[:1] == "f" else 300.0
    high = float(ferritin) > limit and (ts is None or float(ts) > 45.0)
    seen = f"ferritin {float(ferritin):g} ng/mL" + (f" and transferrin saturation {float(ts):g}%" if ts is not None else "")
    return (f"The labs supplied are read: {seen}, " + (f"above the work-up threshold (ferritin over {limit:g}"
            + (", transferrin saturation over 45%" if ts is not None else "") + "), so a compound-heterozygote iron-overload case is not excluded and is not priced"
            if high else f"not above the iron-overload work-up threshold (ferritin over {limit:g} with transferrin saturation over 45%), so no iron-overload case is indicated"))


def disease_estimates(text: str, *, wtp: float, sex: str | None, labs: dict | None = None) -> list[dict[str, Any]]:
    """Estimates for the findings with no model, by gene (RC2): each a published null or a priced estimate, flagged and cited."""
    out: list[dict[str, Any]] = []
    if "HFE" in text:
        out.append(_null("hfe_modifier", ["HFE"], "About zero: H63D alone, or with a C282Y copy, rarely causes iron-overload disease",
                         "published: 1 of 82 C282Y/H63D compound heterozygotes had iron-overload disease by about age 65 in a population cohort "
                         "(Gurrin 2009, PMID 19554541); the 5.3% of a referred cohort is an upper bound. No action value is booked: the guideline "
                         "text read does not say whether an iron panel is recommended for this genotype. The iron panel is priced at "
                         f"${IRON_PANEL_USD:,.2f} ({IRON_PANEL_SOURCE}). " + _hfe_labs_sentence(labs, sex),
                         "no action value; iron panel priced", published=False))
    if "PALB2" in text and str(sex or "").strip().lower()[:1] == "m":
        out.append(_null("palb2_male", ["PALB2"], "Nothing from acting; for a man: about 2.8% pancreatic cancer to age 80 (RR 2.37) and no extra prostate cancer risk",
                         "published: male PALB2 carriers' pancreatic risk to age 80 is 2.8% (RR 2.37) and prostate risk is not raised (Yang 2020, "
                         "PMID 31841383); pancreatic surveillance in PALB2 carriers is not cost-effective at $100,000 per QALY (Peters 2024, PMID "
                         "38086003) and the cost-effective threshold is a lifetime risk above 10.8% (Kumar 2021, PMID 34149034); NCCN offers it "
                         "only with an affected relative. The risks are information; no surveillance value is booked. FLAG: figures read from "
                         "summaries, to be checked against the papers", "risks shown as information; no action value", published=False))
    if "MEFV" in text:
        out.append(_null("mefv_heterozygote", ["MEFV"], "About zero: a heterozygote has no clinical familial Mediterranean fever",
                         "published null: heterozygous carriers show at most subclinical acute-phase elevation; among clinic-followed children "
                         "2 of 69 started colchicine over about 3 years", "no clinical effect measured", published=True))
    if "GP9" in text:
        out.append(_null("gp9_heterozygote", ["GP9"], "About zero: carriers did not differ from wild-type relatives",
                         "published null: in the Swiss N45S Bernard-Soulier family, 24 carriers did not differ from 10 wild-type relatives in "
                         "bleeding or platelet counts", "one family", published=True))
    if "PRSS1" in text:
        out.append(_null("prss1", ["PRSS1"], "Nothing from acting; pancreatitis in about 78% (median onset 12.5 years); pancreatic cancer 2.0% by 50 and 5.9% by 60",
                         "published: penetrance 77.6%, median onset 12.5 years, pancreatic cancer 2.0% by age 50 and 5.9% by 60 (SIR 32.2) in a 2026 "
                         "French cohort (PMID 43014597); an acute pancreatitis admission costs $9,870 (2003 dollars). Surveillance has no consensus "
                         "for hereditary pancreatitis (CAPS 2020), so no action value is booked; the residual risk for an adult without pancreatitis "
                         "cannot be derived from the abstracts", "risks shown as information; no action value", published=False))
    if "HBA2" in text and _HBA2_TRIPLE(text):
        out.append(_null("hba2_triplication", ["HBA2"], "About zero alone; with beta-thalassemia trait it can cause thalassemia intermedia",
                         "published: a triplication alone had no change in blood indices in an Iranian series; with beta-thalassemia trait 63.8% "
                         "had thalassemia intermedia in a referred Indian series; one in four children of a carrier couple with a beta-trait "
                         "partner has both (reproductive). FLAG: the compound case is unpriced", "alone null; compound unpriced", published=False))
    return out


def _row_text(r: dict) -> str:
    return " ".join(str(r.get(k) or "") for k in ("gene", "finding", "label", "drug") if r.get(k)).upper()


#: the age the HLA-A*31:01 estimate assumes carbamazepine is started at, for the remaining life of a death avoided (D-A-104; an assumption, flagged)
_HLA_START_AGE = 40.0


def hla_a3101_estimate(*, wtp: float) -> dict[str, Any]:
    """HLA-A*31:01 and carbamazepine, per carrier who starts it (an avoid-the-drug decision, E = 1 under the project's rule): the SJS/TEN
    admission avoided, less the alternative drug's year. Japanese risks and drug prices (the only printed ones) with US admission
    prices: a mixed-jurisdiction estimate, flagged."""
    risk_carrier, risk_non = 0.0007 * 33.9, 0.0007          # SJS/TEN: 0.07% in non-carriers, HR 33.9 in carriers (PMID 41282954)
    d_risk = risk_carrier - risk_non
    admit = 58_954.0                                            # US SJS/TEN overlap admission, NIS 2009-2012, inflation-adjusted, price year NOT STATED (Hsu 2016, PMID 27039263)
    alt_year = (37.8 - 7.03) * 12.0                              # levetiracetam over carbamazepine, USD 2024 (PMID 41282954)
    avoided = d_risk * admit
    q_state = d_risk * (0.94 - 0.31) / 12.0                      # one month in the SJS/TEN state against seizure-free (PMID 41282954)
    deaths = d_risk * 0.194                                      # US adjusted SJS/TEN mortality (PMID 27039263)
    # D-A-104: the deaths avoided carry their remaining quality-adjusted life, discounted at the report's rate over the US life table from the age
    # the drug is started (an assumption: no US start age is published), and the whole QALY gain is valued at the engine's willingness to pay
    from econ.parameters import params
    rate, u = float(params.value("discount_rate")), float(params.value("utility_healthy"))
    life = _remaining_life_discount(_HLA_START_AGE, rate)
    q_death = deaths * (life[1] * u if life else 0.0)
    q = q_state + q_death
    v = avoided - alt_year + q * wtp
    return {"kind": "hla_a3101_carbamazepine", "genes": ["HLA-A*31:01"], "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": round(v, 2),
            "qaly": round(q, 5), "qaly_from_deaths_avoided": round(q_death, 5), "deaths_avoided_per_carrier": round(deaths, 5),
            "text": (f"If carbamazepine is started: about ${v:,.0f} per carrier (${avoided:,.0f} of SJS/TEN admission avoided, less ${alt_year:,.0f} for the "
                     f"alternative drug, plus {q:.4f} QALY valued at the willingness to pay, {q_death:.4f} of it from deaths avoided: one death "
                     f"avoided per {1 / deaths:,.0f} carriers)"),
            "basis": ("avoiding the drug takes E = 1 (the owner's avoid-the-drug rule). SJS/TEN risk 0.07% in non-carriers and a hazard ratio "
                      "of 33.9 in carriers, SJS/TEN utility 0.31 against 0.94, drug prices (Maruyama, PMID 41282954: Japanese, 2024 dollars); "
                      "US SJS/TEN admission $58,954 (2009-2012, inflation-adjusted, price year not stated, so not restated) and mortality 19.4% (Hsu 2016, PMID 27039263). "
                      f"Each death avoided is credited the remaining life of a person of {_HLA_START_AGE:g} (the age is an assumption), from the US life table, "
                      f"discounted at {rate:.0%} at full health utility. CPIC (PMID 29392710) "
                      "names no safe aromatic alternative, so the alternative's cost is a levetiracetam-like substitution. FLAG: mixed "
                      "jurisdictions, and no US chance of starting carbamazepine is published, so this is a value if the drug is started, "
                      "never a per-person expectation. Not in any total"),
            "flag": "value if carbamazepine is started"}


#: what the printed trial leaves open, said beside the estimate (E-886): appended to the basis, so the basis sentence above stays as it was
_TRICYCLIC_ADDENDUM = ("ALSO: the abstract does not say whether the trial enrolled every genotype or only those that change the tricyclic dose, so for a genotype that does change it the "
                       "figure may understate the value; no result by phenotype exists for failure or discontinuation (the nearest phenotype result is a side-effect risk score in 50 people "
                       "on amitriptyline, 12.1% with two functional CYP2D6 alleles against 76.5% with one, Steimer 2005, PMID 15590749, which is not used here)")


def amitriptyline_estimate(*, wtp: float) -> dict[str, Any]:
    """CYP2D6 and CYP2C19 with a tricyclic, per patient started, from the one printed trial result (the arm pools CYP2D6 and CYP2C19). The same figure is the value on a CYP2D6 row and on a
    CYP2C19 row of the same prescribing decision (E-886: the CYP2D6 amitriptyline row had none), one figure per decision."""
    from econ.parameters import currency as c
    saving = float(c.to_usd(521.0, "EUR", 2022, country="NLD").value)
    q = 0.0012
    v = saving + q * wtp
    est = {"kind": "tricyclic_genotype_informed", "genes": ["CYP2C19", "CYP2D6"], "drug": "AMITRIPTYLINE", "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": round(v, 2),
            "qaly": q,
            "text": (f"If a tricyclic antidepressant is prescribed: about ${v:,.0f} per patient over 26 weeks (a ${saving:,.0f} health-care saving "
                     f"plus {q:g} QALY)"),
            "basis": ("Ter Hark 2025 (PMID 40769295), a trial of genotype-informed against usual tricyclic dosing (n = 111, Dutch, 2022 "
                      "euros): saving EUR 521 and +0.0012 QALY (95% CI -0.0491 to 0.0574) at 26 weeks, restated to 2026 dollars at the "
                      "market rate and CPI-U medical care; QALYs at the engine's willingness to pay. FLAG: the arm pools CYP2D6 and CYP2C19, "
                      "with no result by gene; the QALY interval crosses zero; the 13-week result and the societal perspective have the "
                      "opposite sign; no US chance of an amitriptyline prescription is published. A value if prescribed, never annualized. "
                      "Not in any total"),
            "flag": "pooled CYP2D6/CYP2C19 trial arm, no result by gene or phenotype; interval crosses zero"}
    est["basis"] = est["basis"][: -len("Not in any total")] + _TRICYCLIC_ADDENDUM + ". Not in any total"
    return est


#: CYP2D6 phenotype shares for a European population (CPIC API gene_result, consensus, retrieved 2026-12-06): poor 6.5%, intermediate 38.3%
_D6_POOR, _D6_INTERMEDIATE = 0.065, 0.383
#: Steimer 2005 (PMID 15590749; 50 Caucasian inpatients on a fixed amitriptyline dose): side-effect risk (DOTES sum score of 5 or more) 12.1% with two functional CYP2D6 alleles, 76.5% with one
_STEIMER_TWO_FUNCTIONAL, _STEIMER_ONE_FUNCTIONAL = 0.121, 0.765
_D6_NAMES = (("ultra", "ultrarapid"), ("poor", "poor"), ("intermediate", "intermediate"), ("normal", "normal"))


def _d6_phenotype(rows) -> str | None:
    """The CYP2D6 phenotype a tricyclic row names, by the row's own `phenotype` (or its finding text): poor, intermediate, ultrarapid or normal; None when the rows name none."""
    for r in rows or ():
        t = " ".join(str(r.get(k) or "") for k in ("phenotype", "finding", "label")).lower()
        if ("cyp2d6" in t.replace("-", "") or str(r.get("gene") or "").upper() == "CYP2D6") and _tricyclic_row(_row_text(r)):
            for word, name in _D6_NAMES:
                if word in t:
                    return name
    return None


def tricyclic_phenotype_estimate(*, wtp: float, phenotype: str) -> dict[str, Any] | None:
    """The tricyclic trial's pooled value (`amitriptyline_estimate`) ALLOCATED to a CYP2D6 intermediate or poor metabolizer by the published side-effect risk (E-886, owner: "estimate, don't refuse").

    No study prints a result by phenotype. The trial's per-patient value is for a population in which only the people whose CYP2D6 function is reduced have a side-effect excess to avoid
    (Steimer 2005: 76.5% with one functional allele against 12.1% with two, an excess of 64.4 points); the value is divided over the population share with that excess (intermediate plus poor,
    44.8%), so the average over everyone is the trial's figure. Poor is given the intermediate group's excess (the abstract reports no poor group: a lower bound). The interval is the trial's own
    QALY interval carried through. Ultrarapid and normal get no allocation (no measured excess) and keep the pooled figure."""
    if phenotype not in ("intermediate", "poor"):
        return None
    from econ.parameters import currency as c
    saving = float(c.to_usd(521.0, "EUR", 2022, country="NLD").value)
    q, q_lo, q_hi = 0.0012, -0.0491, 0.0574
    excess = _STEIMER_ONE_FUNCTIONAL - _STEIMER_TWO_FUNCTIONAL
    share = _D6_POOR + _D6_INTERMEDIATE
    weight = excess / (share * excess)             # = 1 / share: the whole average lands on the people who have an excess to avoid
    v, lo, hi = ((saving + x * wtp) * weight for x in (q, q_lo, q_hi))
    return {"kind": "tricyclic_phenotype", "genes": ["CYP2C19", "CYP2D6"], "drug": "AMITRIPTYLINE", "label": pl.ESTIMATED, "value_usd": round(v, 2), "interval_usd": [round(lo, 2), round(hi, 2)],
            "weight": round(weight, 3), "phenotype": phenotype,
            "text": (f"Estimated, low confidence: if a tricyclic antidepressant is prescribed to a CYP2D6 {phenotype} metabolizer, about ${v:,.0f} per patient over 26 weeks "
                     f"(interval ${lo:,.0f} to ${hi:,.0f}): the trial's pooled value allocated by phenotype"),
            "basis": (f"Estimated, low confidence: an allocation of a pooled trial effect by a published side-effect ratio; no study prints a result by phenotype. Pooled value: Ter Hark 2025 "
                      f"(PMID 40769295; genotype-informed against usual tricyclic dosing, n = 111, 2022 euros): saving EUR 521 and +0.0012 QALY (95% CI -0.0491 to 0.0574) at 26 weeks, restated to 2026 "
                      f"dollars, QALYs at the engine's willingness to pay. Allocation: side-effect risk 76.5% with one functional CYP2D6 allele against 12.1% with two (Steimer 2005, PMID 15590749, "
                      f"50 people on amitriptyline), so only reduced-function CYP2D6 carries an excess to avoid; the pooled value is divided over their {share:.1%} population share (CYP2D6 poor "
                      f"{_D6_POOR:.1%} and intermediate {_D6_INTERMEDIATE:.1%} in Europeans, CPIC) and so multiplied by {weight:.2f}; the interval is the trial's QALY interval carried through. FLAG: "
                      "a poor metabolizer is given the intermediate group's excess (Steimer reports no poor group), so it is a lower bound; exposure ratios published for SSRIs are not transferred to "
                      "tricyclics; the abstract does not say whether the trial enrolled every genotype; the interval crosses zero, so the sign is not established; the 13-week and societal results have "
                      "the opposite sign; European frequencies stand in when ancestry is not stated. A value if prescribed, never annualized. Not in any total"),
            "flag": "allocation of a pooled trial effect by a published side-effect ratio; interval crosses zero"}


#: the OPTN/SRTR 2023 Annual Data Report's summary: "over 45,000" transplants in 2023, every solid organ (D-A-105: the chance counted kidney
#: transplants only, 28,142, though tacrolimus is the maintenance drug after liver, heart, lung and pancreas transplants as well)
_SOLID_ORGAN_TRANSPLANTS_2023 = 45_000


def tacrolimus_estimate(*, wtp: float) -> dict[str, Any]:
    """CYP3A5 and tacrolimus: the usual-care comparator named, the chance of facing the decision, and why a dollar figure is not formed."""
    p10 = 1.0 - (1.0 - _SOLID_ORGAN_TRANSPLANTS_2023 / 267_010_990) ** 10
    return {"kind": "cyp3a5_tacrolimus", "genes": ["CYP3A5"], "drug": "TACROLIMUS", "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0,
            "text": (f"About zero: a {p10:.2%} ten-year chance of a solid-organ transplant (1 in {1 / p10:,.0f}), and no published per-patient "
                     "cost or QALY difference between CYP3A5-guided and standard tacrolimus dosing"),
            "basis": ("comparator: standard weight-based tacrolimus dosing (usual care). Two trials, Thervet 2010 (PMID 20393454) and Shuker "
                      "2016 (PMID 26714287), measured time in the target range, not rejection (comparable between arms); the one US "
                      "evaluation prints only $176,667 per avoided event (Deininger 2024, PMID 38750044), which is not a per-patient cost. "
                      f"Chance of a transplant of any solid organ (tacrolimus is the maintenance drug after kidney, liver, heart, lung and pancreas transplants): "
                      f"over {_SOLID_ORGAN_TRANSPLANTS_2023:,} transplants in the United States in 2023 (OPTN/SRTR 2023 Annual Data Report summary, a "
                      "rounded lower bound; the kidney chapter alone counts 28,142, PMID 39947805) over about 267 million adults. Even a $1,000 "
                      f"per-patient difference would be worth ${1000 * p10:,.2f} per person. FLAG: priced at zero because no effect on "
                      "rejection was measured; the trials' measured null is on the mechanism endpoint (time in target), not on rejection. "
                      "Not in any total"),
            "flag": "no per-patient effect measured"}


def _g6pd_row(text: str) -> bool:
    """The oxidant-drug pharmacogenomic row, or the disease row ('G6PD Deficiency affected'): in both the decision is the same, to avoid the oxidant drugs."""
    return "G6PD" in text and ("OXIDATIVE" in text or "DEFICIENC" in text)


_DAPSONE_PATIENTS_2023 = 116_358
_G6PD_ADMISSION_CEILING_USD = 20_000


def g6pd_estimate(*, wtp: float) -> dict[str, Any]:
    """G6PD deficiency and oxidant drugs (E-847): the chance of facing the decision, and a ceiling on what avoiding the drug could be worth.
    The exposure is the one US outpatient figure that exists (dapsone patients, MEPS); no event rate or event cost among exposed deficient adults
    is published, so a dollar figure is not formed, and the ceiling assumes every exposure ends in a $20,000 admission."""
    p10 = 1.0 - (1.0 - _DAPSONE_PATIENTS_2023 / 267_010_990) ** 10
    ceiling = p10 * _G6PD_ADMISSION_CEILING_USD
    return {"kind": "g6pd_oxidant_drugs", "genes": ["G6PD"], "drug": "OXIDANT DRUGS", "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0,
            "text": (f"About zero, and at most about ${ceiling:,.0f} per person: a {p10:.2%} ten-year chance of a dapsone prescription (1 in {1 / p10:,.0f}), "
                     "the main US outpatient exposure, and no published rate of hemolytic admission among exposed deficient adults"),
            "basis": (f"Exposure: about {_DAPSONE_PATIENTS_2023:,} US dapsone patients in 2023 (Medical Expenditure Panel Survey estimate, ClinCalc DrugStats) over about "
                      "267 million adults, over ten years with no repeat users counted (an upper bound on distinct patients). Primaquine, tafenoquine, rasburicase and pegloticase are "
                      "malaria, inpatient or specialty drugs with no US per-person exposure figure found, so they are NOT counted and the estimate runs low for them. Event: severe primaquine hemolysis is 'not common' in deficient people "
                      "(Uthman 2017, PMID 28830424, low-certainty evidence); no rate or cost for dapsone or rasburicase in US adults was found, and dapsone also "
                      "causes hemolysis in people with normal G6PD (Olteanu 2012, PMID 21478917), so avoiding it is not the whole effect of the test. "
                      f"FLAG: ceiling. If every exposure ended in a ${_G6PD_ADMISSION_CEILING_USD:,} admission (an assumption, not a measurement), the cost "
                      f"would be ${ceiling:,.2f} per person. The CPIC guideline's own advice (avoid the high-risk drugs) is unchanged. Not in any total"),
            "flag": "no event rate or cost published; ceiling assumed"}


_US_ADULTS = 267_010_990
_ROSUVASTATIN_PATIENTS_2024 = 14_395_580
_SERTRALINE_PATIENTS_2024 = 10_233_568
_CLINCALC = "ClinCalc DrugStats (Medical Expenditure Panel Survey estimates, United States, 2024; read 2026-12-05)"


def _ten_year(patients_per_year: int) -> float:
    return 1.0 - (1.0 - patients_per_year / _US_ADULTS) ** 10


def efavirenz_cyp2b6_estimate(*, wtp: float) -> dict[str, Any]:
    """CYP2B6 and efavirenz (E-849): the chance of facing the decision, and why no dollar figure is formed."""
    return {"kind": "cyp2b6_efavirenz", "genes": ["CYP2B6"], "drug": "EFAVIRENZ", "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0,
            "text": ("About zero: efavirenz is no longer among the recommended initial HIV regimens, so a new prescription is unlikely, and for a person already on it the "
                     "genotype changes only the starting dose; no published per-patient cost or QALY difference"),
            "basis": ("Exposure: the US adult HIV treatment guideline's table of recommended initial regimens for most people does not list efavirenz (clinicalinfo.hiv.gov, "
                      "'What to Start: Initial Combination Antiretroviral Regimens', page dated September 24, 2026, read 2026-12-05), and the guideline cites doravirine and "
                      "dolutegravir trials against efavirenz with fewer central nervous system effects for the newer drugs; no current US count of efavirenz patients was found. "
                      "Effect: CPIC level A, a decreased starting dose of 400 or 200 mg/day for a poor metabolizer is rated Moderate in the program's CPIC table; no study prices "
                      "genotype-guided efavirenz dosing. FLAG: priced at zero because no exposure count and no per-patient effect on a clinical outcome were found. Not in any total"),
            "flag": "no current exposure count or per-patient effect found"}


def sertraline_cyp2b6_estimate(*, wtp: float) -> dict[str, Any]:
    p10 = _ten_year(_SERTRALINE_PATIENTS_2024)
    return {"kind": "cyp2b6_sertraline", "genes": ["CYP2B6"], "drug": "SERTRALINE", "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0,
            "text": (f"About zero: a {p10:.0%} ten-year chance of a sertraline prescription (1 in {1 / p10:,.1f}) at most, but CPIC grades the CYP2B6 dose advice Optional and "
                     "no published per-patient cost or QALY difference exists for it"),
            "basis": (f"Exposure: about {_SERTRALINE_PATIENTS_2024:,} US sertraline patients in 2024 ({_CLINCALC}) over about 267 million adults, ten years, no repeat users "
                      "counted (an upper bound on distinct patients). Effect: CPIC's serotonin reuptake inhibitor guideline rates the CYP2B6 poor-metabolizer advice for sertraline "
                      "(a lower starting dose, slower titration, 25% lower maintenance) Optional in the program's CPIC table; CYP2C19 carries the Moderate rows. No outcome study "
                      "was found that prices it. FLAG: priced at zero because no effect on a clinical outcome was found. Not in any total"),
            "flag": "optional CPIC grade; no per-patient effect found"}


def rosuvastatin_abcg2_estimate(*, wtp: float) -> dict[str, Any]:
    p10 = _ten_year(_ROSUVASTATIN_PATIENTS_2024)
    return {"kind": "abcg2_rosuvastatin", "genes": ["ABCG2"], "drug": "ROSUVASTATIN", "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0,
            "text": (f"Not valued: a {p10:.0%} ten-year chance of a rosuvastatin prescription (1 in {1 / p10:,.1f}) at most, but ABCG2 changes how much drug reaches the blood, "
                     "and no measured effect on muscle or cardiovascular outcomes is published to price"),
            "basis": (f"Exposure: about {_ROSUVASTATIN_PATIENTS_2024:,} US rosuvastatin patients in 2024 ({_CLINCALC}) over about 267 million adults, ten years, no repeat users "
                      "counted (an upper bound on distinct patients). Effect: ABCG2 rs2231142 is strongly associated with plasma rosuvastatin and metabolite concentrations, but "
                      "in 758 Chinese patients followed two years the concentrations did not differ between the 51 with myopathy and the 707 without (Bai 2019, PMID 29950617); "
                      "the one study reporting a large myopathy odds ratio for the T allele is a single-center 12-week trial in Pakistan (Sharif 2025, PMID 41105685; odds ratio 88 for TT), "
                      "too large to carry as a base value and not used. CPIC rates the ABCG2 poor-function dose limit (20 mg, or 10 mg with decreased SLCO1B1 function) Optional "
                      "in the program's CPIC table. The SLCO1B1 statin row, priced by its own decision, is unaffected. FLAG: not valued because no outcome effect is measured. Not in any total"),
            "flag": "no outcome effect measured; exposure only"}


def codeine_tramadol_im_estimate() -> dict[str, Any]:
    """CYP2D6 intermediate metabolizer and codeine or tramadol: a published null, priced at zero (E-888). It replaces the curated row's placeholder ($54, the lumped row's figures that its own
    comment says are "not re-sourced"). What was measured for an intermediate metabolizer: no difference in pain, a higher sedation score at 30 minutes (Seripa 2015, PMID 25989235, 90 surgical
    patients on tramadol); a randomized trial of genotype-guided against usual opioid prescribing (Thomas 2021, PMID 33420349, 260 arthroplasty patients): pain 2.6 against 2.5 (p = 0.638) and
    200 against 230 morphine milligram equivalents (p = 0.047); lower active-metabolite exposure with adequate pain control after the second dose (Neskovic 2021, PMID 33935773)."""
    return _null("codeine_tramadol_im", ["CYP2D6"],
                 "About zero: no analgesic difference was measured for a CYP2D6 intermediate metabolizer on codeine or tramadol, and the adverse-event excess cannot be priced",
                 ("Seripa 2015 (PMID 25989235; 90 surgical patients on tramadol): no pain difference between intermediate and normal metabolizers, a higher sedation score in the intermediate group at "
                  "30 minutes (p = 0.035). Thomas 2021 (PMID 33420349; randomized, 260 arthroplasty patients, genotype-guided against usual opioid prescribing): pain 2.6 against 2.5 (p = 0.638), "
                  "morphine milligram equivalents 200 against 230 (p = 0.047). Neskovic 2021 (PMID 33935773; 47 intensive-care patients): lower active-metabolite exposure in intermediate metabolizers "
                  "(95.5 against 229.6 ug h/L), pain control adequate after the second dose. Three studies pool the intermediate group with others (St Sauver 2017, PMID 28769582; Reizine 2021, PMID "
                  "34423496) or report one allele (Mahajna 2024, PMID 38440181, *10/*10: adverse events OR 6.14, 95% CI 3.18 to 11.83), so none gives an intermediate-specific effect. No US cost per opioid "
                  "adverse event or switch, and no utility loss for inadequate analgesia, was found"),
                 "priced at zero because no intermediate-specific effect on pain was measured and the sedation and adverse-event excess has no US price; the poor and ultrarapid phenotypes are a "
                 "different decision and are not valued here")


def prs_nearest_age_estimates(rows, *, sex: str | None, age: float | None) -> list[dict[str, Any]]:
    """A top-decile polygenic finding the engine does not price because the person's age is more than 10 years from the ages (40 and 55) its value is built for (E-889, owner:
    "estimate, don't refuse"): the model's own value for the NEARER of those ages, shown as the row's figure, labeled Estimated and flagged with the age gap. It is the engine's
    reference value for that decision (`modeled_total.POLYGENIC_EXPECTED`), never a new model; nothing is added to any total."""
    if age is None:
        return []
    from core.format import money
    from econ.totals import modeled_total as M
    skipped: list[dict] = []
    M.polygenic_rows(list(rows or ()), sex=sex, age=age, cad_priced=False, skipped=skipped)
    labels = {str(x.get("label") or "") for x in skipped}
    out, used = [], set()
    for r in rows or ():
        label = str(r.get("finding") or "")
        if label not in labels or label in used:
            continue
        text = " ".join(str(r.get(k) or "") for k in ("condition", "finding", "category")).lower()
        pe = next((p for p in M.POLYGENIC_EXPECTED.values() if any(w in text for w in p.keywords)), None)
        if pe is None:
            continue
        used.add(label)
        near = 40.0 if float(age) < 47.5 else 55.0
        v = float(pe.value_age40 if near == 40.0 else pe.value_age55)
        out.append({"kind": "prs_nearest_age", "genes": [], "finding_key": label.upper(), "label": pl.ESTIMATED, "value_usd": round(v, 2), "near_age": near, "age": float(age),
                    "text": f"Estimated: about {money(v)} for a top-decile score, the model's value at age {near:g}, applied at a stated age of {float(age):g}",
                    "basis": (f"{pe.decision}. The engine's reference value for this decision at age {near:g} ({money(v)}, 10 years; {'; '.join(pe.sources) or 'research polygenic table'}), the nearer of the two ages "
                              f"its evidence addresses (40 and 55). FLAG: the stated age of {float(age):g} is {abs(float(age) - near):g} years from {near:g}, outside the 10-year window the engine prices, so the "
                              "baseline risk, the years of benefit and the effect of acting differ at this age and the figure is an extrapolation; the decision is built for a person whose clinical ten-year risk is "
                              "already in the band the score lifts, which this run does not read; a polygenic score is a risk factor, not a diagnosis. "
                              "Replaces the curated placeholder as the row's figure. Not in any total"),
                    "flag": f"extrapolated {abs(float(age) - near):g} years beyond the model's age window"})
    return out


#: IRF6 MCS9.7 enhancer SNP rs642961 and cleft care (E-891, owner: "estimate, don't refuse"): the expected lifetime cleft-care cost of a CHILD who carries the genotype. The adult carrier is not
#: affected; the finding is about a child. Relative risk for cleft lip by genotype (AG 1.68, AA 2.40; Rahimov 2008, PMID 18836445), the A-allele frequency the row itself cites (0.18, 1000 Genomes),
#: Hardy-Weinberg genotype shares, the birth prevalence of clefts (1.7 per 1000 live births; Mossey 2009, PMID 19747722) and the CDC lifetime cost of a child with a cleft ($101,000, as
#: quoted by Albert 2014, PMID 25046664; price year not stated)
_IRF6_RR = {"GG": 1.0, "AG": 1.68, "AA": 2.40}
_IRF6_A_FREQ, _IRF6_PREVALENCE, _IRF6_LIFETIME_COST = 0.18, 0.0017, 101_000.0


def irf6_cleft_estimate() -> dict[str, Any]:
    from core.format import money
    a = _IRF6_A_FREQ
    share = {"GG": (1 - a) ** 2, "AG": 2 * a * (1 - a), "AA": a * a}
    mean_rr = sum(share[g] * _IRF6_RR[g] for g in share)
    cost = {g: _IRF6_PREVALENCE * _IRF6_RR[g] / mean_rr * _IRF6_LIFETIME_COST for g in share}
    avg = _IRF6_PREVALENCE * _IRF6_LIFETIME_COST
    return {"kind": "irf6_cleft_child", "genes": ["IRF6"], "label": pl.ESTIMATED, "value_usd": round(cost["AG"], 2),
            "text": (f"Estimated, low confidence: for a child who carries one copy of the A allele, about {money(cost['AG'])} of expected lifetime cleft care (two copies {money(cost['AA'])}, none "
                     f"{money(cost['GG'])}; the average child {money(avg)}). The adult carrier is not affected: this is the chance-weighted cost for a child"),
            "basis": ("Relative risk of cleft lip 1.68 for one A allele and 2.40 for two (Rahimov 2008, PMID 18836445) against the genotype shares at the A-allele frequency 0.18 (1000 Genomes, the row's own figure) "
                      "scales the birth prevalence of clefts, 1.7 per 1000 live births (Mossey 2009, PMID 19747722), to each genotype; times the lifetime cost of a child with a cleft, $101,000 (CDC estimate "
                      "quoted by Albert 2014, PMID 25046664). FLAG: the relative risks are for cleft lip and are applied to all clefts; the $101,000 has no stated price year and is not restated; the "
                      "transmission from parent to child (one half from a carrier) and the other parent's genotype are not applied, so this is for a child who carries the genotype, not for a child of this "
                      "person; no cost of the surgery avoided by any action exists because none is available. Not in any total"),
            "flag": "low confidence: cleft-lip risk ratios applied to all clefts; cost price year not stated; for a child carrying the genotype"}


#: genes whose pathogenic ClinVar row has no usable person-level evidence found (E-891): the condition, what was found and what is missing, said on the row
_NO_FIGURE = {
    "F11": ("factor XI deficiency (bleeding after surgery or trauma)",
            "bleeding occurred in 31% of 93 people with the deficiency, most heterozygous (Santacroce 2025, PMID 41009375), and in 7 of 27 in a Chinese cohort, all minor (Ren 2026, PMID 41733767); the "
            "bleeding risk does not follow the factor level (Bolton-Maggs 2013, PMID 23109366). No US cost per bleeding episode or per prophylaxis for a heterozygote, and no heterozygote-specific bleeding "
            "rate, was found"),
    "EYA1": ("branchio-oto-renal syndrome (hearing loss, branchial and renal anomalies)",
             "the syndrome is autosomal dominant with incomplete penetrance and variable expression (Kameswaran 2007, PMID 23120453), and families with an EYA1 variant can have no renal anomaly (Xing 2020, PMID "
             "32717629); the diagnostic criteria find an EYA1 variant in about 40% of people who meet them (Chang 2004, PMID 15146463). No penetrance by feature among variant carriers, and no US lifetime "
             "cost of the hearing, ear and renal care, was found"),
    "HLA-DRB1": ("the disease its ClinVar record names",
                 "an HLA-DRB1 allele raises the risk of an immune disease through its association with a tag allele, not through a pathogenic variant with a penetrance; no penetrance, and no cost per case, "
                 "attached to a ClinVar pathogenic call here was found"),
}
_NO_FIGURE_ROW = re.compile(r"^(F11|EYA1|HLA-DRB1) PATHOGENIC \(CLINVAR")


def no_figure_estimates(rows) -> list[dict[str, Any]]:
    seen, out = set(), []
    for r in rows or ():
        m = _NO_FIGURE_ROW.match(str(r.get("finding") or "").strip().upper())
        if not m or m.group(1) in seen:
            continue
        g = m.group(1)
        seen.add(g)
        cond, found = _NO_FIGURE[g]
        out.append({"kind": "no_figure_" + g.lower().replace("-", ""), "genes": [g], "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": None, "finding_key": f"{g} PATHOGENIC (CLINVAR",
                    "text": f"No figure: no usable evidence was found to price {g} against {cond}",
                    "basis": f"Searched PubMed: {found}. A figure here would rest on an assumed cost or penetrance, so none is computed. Not in any total",
                    "flag": "no usable evidence found"})
    return out


def nudt15_estimate(*, wtp: float) -> dict[str, Any] | None:
    """NUDT15 and thiopurines through the program's own thiopurine decision tree (the curated NUDT15 row): the chance of a prescription x the
    chance of the adverse reaction x the risk reduction from acting x the event cost, against the cost of acting. The effect is TOPIC's TPMT figure,
    borrowed (CPIC gives NUDT15 and TPMT intermediate metabolizers the same starting-dose reduction); the trial genotyped TPMT only."""
    from econ.totals.health_economics import PGX_ECONOMICS
    t = PGX_ECONOMICS.get("NUDT15") or {}
    try:
        p_rx, p_adr, rrr, cost, act = (float(t[k]) for k in ("p_rx", "p_adr", "rrr", "adr_cost", "cost"))
    except (KeyError, TypeError, ValueError):
        return None
    v = p_rx * p_adr * rrr * cost
    return {"kind": "nudt15_thiopurine", "genes": ["NUDT15"], "drug": "THIOPURINE", "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": round(v, 2),
            "text": (f"Estimated myelosuppression cost averted: about ${v:,.2f} (p_rx {p_rx:g} x p_adr {p_adr:g} x rrr {rrr:g} x ${cost:,.2f} per "
                     f"event), against ${act:,.0f} to act"),
            "basis": (f"the program's own thiopurine tree for NUDT15 ({t.get('src', '')}). FLAG: the risk reduction is TOPIC's TPMT figure "
                      "(Coenen 2015, PMID 26072396), borrowed because the trial genotyped TPMT only; CPIC gives NUDT15 and TPMT intermediate "
                      "metabolizers the same starting-dose reduction. The event cost and the QALY gain rest on Roberts 2025 (PMID 40548539). "
                      "Not in any total"),
            "flag": "effect borrowed from TPMT"}


def flg_estimate(*, wtp: float) -> dict[str, Any]:
    """Filaggrin (FLG) loss-of-function carrier: the chance-weighted excess burden of atopic dermatitis, from the odds ratio on the US adult
    prevalence, a yearly cost and a utility loss, over 20 discounted years. No action changes (no guideline tests or treats on genotype), so
    it is a burden, not an averted cost; a range with its central value, because the cost and utility inputs are weak."""
    prev = 0.073                                              # US adult atopic dermatitis prevalence (Chiesa Fuxench 2019, PMID 30389491)
    odds = prev / (1.0 - prev)

    def excess(orr: float) -> float:
        o = odds * orr
        return o / (1.0 + o) - prev

    a = (1.0 - 1.03 ** -20) / 0.03                            # 20 years at 3%
    low = excess(2.06) * (371.0 + wtp * 0.02) * a
    mid = excess(3.12) * (600.0 + wtp * 0.05) * a
    high = excess(3.79) * (8_936.0 + wtp * 0.088) * a
    return {"kind": "flg_carrier", "genes": ["FLG"], "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": round(mid, 2),
            "text": (f"A filaggrin loss-of-function carrier: about ${mid:,.0f} chance-weighted excess atopic dermatitis burden over 20 years "
                     f"(a range from ${low:,.0f} to ${high:,.0f}); no action changes"),
            "basis": ("excess probability of atopic dermatitis = the odds ratio 3.12 (95% CI 2.57-3.79; Rodriguez 2009, PMID 19501237; a family study "
                      "gives 2.06, Baurecht 2007, PMID 17980411) applied to the 7.3% US adult prevalence (Chiesa Fuxench 2019, PMID 30389491), x "
                      "(a yearly cost of $600 out-of-pocket, range $371 (Silverberg 2015, PMID 25738422) to $8,936 all-cause direct for clear-to-mild "
                      "disease (PMID 34949118) + the engine's willingness to pay x a utility loss of 0.05, range 0.02 to 0.088 (adults with "
                      "atopic dermatitis 0.67 against 0.72 for controls, Eckert 2017, PMID 28606711)), over 20 years at 3%. FLAG: the cost is "
                      "the weakest input (out-of-pocket stands in for medical cost; the all-cause figure is not attributable); the excess is a "
                      "prevalence, an upper bound for an adult with no dermatitis recorded, no adult incidence being found; heterozygous "
                      "ichthyosis vulgaris is mild and unpriced. Not in any total"),
            "flag": "weak cost input; an upper bound for an adult with no dermatitis"}


#: SEARCH (Link 2008, PMID 18650507, Figure 3), as printed: the cumulative risk of myopathy over five years of simvastatin 80 mg a day, by rs4149056 genotype: TT 0.6%, TC (one C allele) about 3%,
#: CC about 18%, with about 80% of it in the first year; quoted from the paper's Figure 3 by the evidence review PMID 24459608 and the NEJM Journal Watch summary. The paper's odds ratios (4.5 per C allele, 95% CI 2.6 to 7.7;
#: 16.9 for CC, 4.7 to 61.1) carry the only intervals it prints; no interval is printed for these risks. At 40 mg a day (the Heart Protection Study replication) the paper prints an odds ratio only (2.6 per allele).
SLCO1B1_PRINTED_5Y_RISK_80MG = {"decreased": 0.03, "poor": 0.18}
_ESTIMATE_CONFIDENCE = "Low confidence"


def _tree(gene: str) -> dict[str, float] | None:
    """The program's own decision parameters for a gene (chance of a prescription, of the reaction, risk reduction from acting, event cost, cost to act)."""
    from econ.totals.health_economics import PGX_ECONOMICS
    t = PGX_ECONOMICS.get(gene) or {}
    try:
        return {**{k: float(t[k]) for k in ("p_rx", "p_adr", "rrr", "adr_cost", "cost")}, "src": str(t.get("src") or ""),
                "adr_cost_label": str(t.get("adr_cost_label") or "")}
    except (KeyError, TypeError, ValueError):
        return None


def slco1b1_estimate(kind: str) -> dict[str, Any] | None:
    """SLCO1B1 and simvastatin 80 mg: the paper's PRINTED five-year cumulative myopathy risk for the genotype (no allocation), x the risk reduction from acting x the event cost, per
    patient started on 80 mg. Increased function carries no added myopathy risk: zero."""
    t = _tree("SLCO1B1")
    if t is None:
        return None
    base = {"kind": f"slco1b1_simvastatin_{kind}", "genes": ["SLCO1B1"], "drug": "SIMVASTATIN", "label": pl.ESTIMATED, "confidence": _ESTIMATE_CONFIDENCE.lower()}
    if kind == "increased":
        return {**base, "label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": 0.0,
                "text": f"{_ESTIMATE_CONFIDENCE}: about $0.00 expected myopathy cost averted, because increased OATP1B1 function raises no simvastatin myopathy risk",
                "basis": ("CPIC simvastatin and SLCO1B1 (Ramsey 2014, PMID 24918167): increased function takes the standard dose, and the SEARCH association "
                          "(Link 2008, PMID 18650507) is with the decreased-function C allele only. FLAG: a zero by the published direction of effect, not a measured "
                          "null. Not in any total"),
                "flag": "zero by direction of effect"}
    risk = SLCO1B1_PRINTED_5Y_RISK_80MG[kind]
    v = risk * t["rrr"] * t["adr_cost"]
    who = "one C allele (decreased function)" if kind == "decreased" else "two C alleles (poor function)"
    return {**base, "value_usd": round(v, 2), "risk": risk,
            "text": (f"{_ESTIMATE_CONFIDENCE}: about ${v:,.2f} expected myopathy cost averted per patient started on simvastatin 80 mg a day: SEARCH's printed cumulative myopathy risk "
                     f"of about {risk:.0%} over five years x risk reduction {t['rrr']:g} x ${t['adr_cost']:,.2f} per event"),
            "basis": (f"SEARCH (Link 2008, PMID 18650507, Figure 3): the printed cumulative risk of myopathy over five years of simvastatin 80 mg a day for {who} is about "
                      f"{risk:.0%} (0.6% for TT; about 80% of the risk falls in the first year); the risk reduction and event cost are the program's simvastatin decision "
                      f"({t['src']}). FLAG: the risk applies to 80 mg only (at 40 mg the paper prints an odds ratio, 2.6 per allele, and no absolute risk), so this is the value if 80 mg is "
                      "prescribed, with no chance of that prescription applied; no interval is printed for the risk (the odds ratios' intervals are 2.6 to 7.7 per allele and 4.7 to 61.1 for CC); "
                      "the figures were read from the evidence review PMID 24459608 and the NEJM Journal Watch summary of the paper, not from the paper's own text. Not in any total"),
            "flag": "risk is for 80 mg over five years; no interval printed; read from secondary quotes"}


def tpmt_estimate(kind: str) -> dict[str, Any] | None:
    """TPMT and thiopurines through the program's own thiopurine tree (TOPIC's rate and effect, the source the HG006 testing strategy also rests on)."""
    t = _tree("TPMT")
    if t is None:
        return None
    v = t["p_rx"] * t["p_adr"] * t["rrr"] * t["adr_cost"]
    who = "an intermediate metabolizer" if kind == "im" else "a poor metabolizer"
    return {"kind": f"tpmt_thiopurine_{kind}", "genes": ["TPMT"], "drug": "THIOPURINE", "label": pl.ESTIMATED, "confidence": _ESTIMATE_CONFIDENCE.lower(),
            "value_usd": round(v, 2),
            "text": (f"{_ESTIMATE_CONFIDENCE}: about ${v:,.2f} expected myelosuppression cost averted for {who} if a thiopurine is prescribed: p_rx {t['p_rx']:g} x "
                     f"p_adr {t['p_adr']:g} x risk reduction {t['rrr']:g} x ${t['adr_cost']:,.2f} per event, against ${t['cost']:,.0f} to act"),
            "basis": (f"the program's own thiopurine tree for TPMT ({t['src']}); the same rate and effect the testing strategy for this genome rests on. FLAG: the event cost is "
                      f"{t['adr_cost_label'] or 'a labeled default'}; the rate is TOPIC's carrier average, so a "
                      + ("poor metabolizer's higher risk is not allocated (no rate by activity score is printed in the program's source)" if kind == "pm"
                         else "genotype-specific rate is not printed") + ". Not in any total"),
            "flag": "carrier-average rate; event cost a labeled default"}


def ugt1a1_estimate() -> dict[str, Any] | None:
    """UGT1A1 poor metabolizer (*28/*28) and irinotecan through the program's irinotecan tree (Hulshof 2022: the rate of severe neutropenia and the effect of the reduced dose)."""
    t = _tree("UGT1A1")
    if t is None:
        return None
    v = t["p_rx"] * t["p_adr"] * t["rrr"] * t["adr_cost"]
    return {"kind": "ugt1a1_irinotecan_pm", "genes": ["UGT1A1"], "drug": "IRINOTECAN", "label": pl.ESTIMATED, "confidence": _ESTIMATE_CONFIDENCE.lower(), "value_usd": round(v, 2),
            "text": (f"{_ESTIMATE_CONFIDENCE}: about ${v:,.2f} expected severe-neutropenia cost averted if irinotecan is prescribed: p_rx {t['p_rx']:g} x p_adr {t['p_adr']:g} x "
                     f"risk reduction {t['rrr']:g} x ${t['adr_cost']:,.2f} per event, against ${t['cost']:,.0f} to act"),
            "basis": (f"the program's irinotecan tree for UGT1A1 ({t['src']}). FLAG: the chance of a prescription is an assumption and no interval is printed in the program's "
                      "source. Not in any total"),
            "flag": "no interval printed; prescription chance assumed"}


def build(*, pgx_unresolved, wtp: float, sex: str | None = None, rows=(), labs: dict | None = None,
          warfarin_genotypes: dict | None = None, ancestry: str | None = None, age: float | None = None) -> list[dict[str, Any]]:
    """Every estimate this genome's inputs support, each naming the genes of the rows it belongs to.

    `warfarin_genotypes`: the called genotype of each warfarin gene, {"VKORC1": "GG"|"GA"|"AA", "CYP2C9": "*1/*3", "CYP4F2": "*1/*3"} (a missing key is an uncalled gene)."""
    out = []
    text = " ".join(_row_text(r) for r in rows or ())
    out += disease_estimates(text, wtp=wtp, sex=sex, labs=labs)
    if "HLA-A*31:01" in text:
        out.append(hla_a3101_estimate(wtp=wtp))
    if _tricyclic_row(text):
        d6 = _d6_phenotype(rows)
        ph = tricyclic_phenotype_estimate(wtp=wtp, phenotype=d6) if d6 else None
        out.append(ph if ph is not None else amitriptyline_estimate(wtp=wtp))        # ONE figure per decision: the phenotype allocation where CYP2D6 is reduced, else the pooled value
    if "CYP3A5" in text and "TACROLIMUS" in text:
        out.append(tacrolimus_estimate(wtp=wtp))
    if re.search(r"\bFLG\b", text):
        out.append(flg_estimate(wtp=wtp))
    if "CYP2B6" in text and "EFAVIRENZ" in text:
        out.append(efavirenz_cyp2b6_estimate(wtp=wtp))
    if "CYP2B6" in text and "SERTRALINE" in text:
        out.append(sertraline_cyp2b6_estimate(wtp=wtp))
    if "ABCG2" in text and "ROSUVASTATIN" in text:
        out.append(rosuvastatin_abcg2_estimate(wtp=wtp))
    if _g6pd_row(text):
        out.append(g6pd_estimate(wtp=wtp))
    if "NUDT15" in text and "THIOPURINE" in text:
        n = nudt15_estimate(wtp=wtp)
        if n is not None:
            out.append(n)
    if any(_codeine_im_row(r) for r in rows or ()):
        out.append(codeine_tramadol_im_estimate())
    out += prs_nearest_age_estimates(rows, sex=sex, age=age)
    if any(re.search(r"\bIRF6\b", _row_text(r)) and ("CLEFT" in _row_text(r) or "RS642961" in _row_text(r)) and "PATHOGENIC (CLINVAR" not in _row_text(r) for r in rows or ()):
        out.append(irf6_cleft_estimate())
    out += no_figure_estimates(rows)
    out += pediatric_unwired_estimates(text)
    out = [_with_call_note(e) for e in out]
    person = warfarin_person_estimate(warfarin_genotypes, rows, wtp=wtp, ancestry=ancestry)
    missing = _warfarin_partial(pgx_unresolved)
    if person is not None:
        out.append(person)          # ONE VERDICT PER FINDING: the person-level figure replaces the population average as the row's figure
    elif missing:
        w = warfarin_estimate(missing=missing, wtp=wtp)
        if w is not None:
            out.append(w)
    out += pgx_phenotype_estimates(rows)
    return out




def pgx_phenotype_estimates(rows) -> list[dict[str, Any]]:
    """The person-level value of each actionable PGx phenotype that had no economic anchor (E-893): built once per kind, for the rows present."""
    texts = [_row_text(r) for r in rows or ()]
    out: list[dict[str, Any]] = []
    for kind, make in _PHENOTYPE_BUILDERS.items():
        if any(_RULES[kind](t) for t in texts):
            e = make()
            if e is not None:
                out.append(e)
    return out


_TRICYCLICS = ("AMITRIPTYLINE", "TRICYCLIC", "NORTRIPTYLINE", "CLOMIPRAMINE", "IMIPRAMINE", "DOXEPIN", "DESIPRAMINE", "TRIMIPRAMINE")


def _tricyclic_row(t: str) -> bool:
    """A CYP2D6 or CYP2C19 row about a tricyclic antidepressant (the genes the trial's genotype-informed dosing used)."""
    return ("CYP2C19" in t or "CYP2D6" in t) and any(w in t for w in _TRICYCLICS)


#: said beside every CYP2D6-based estimate (E-890): the row's own verdict can be "call not established: copy number not assessed", and a figure for a phenotype holds only if the call does
_CYP2D6_CALL_NOTE = ("CALL: applies if the CYP2D6 call is right; a CYP2D6 call made without a copy-number read can miss a deletion or a duplication, which changes the phenotype")
_CYP2D6_KINDS = ("tricyclic_genotype_informed", "tricyclic_phenotype", "codeine_tramadol_im")


def _with_call_note(e: dict[str, Any]) -> dict[str, Any]:
    if e.get("kind") not in _CYP2D6_KINDS:
        return e
    tail = "Not in any total"
    basis = str(e["basis"])
    if basis.endswith(tail) and _CYP2D6_CALL_NOTE not in basis:
        basis = basis[: -len(tail)] + _CYP2D6_CALL_NOTE + ". " + tail
    return {**e, "basis": basis, "flag": f"{e.get('flag', '')}; applies if the CYP2D6 call is right".lstrip("; ")}


def _codeine_im_row(r: dict) -> bool:
    """A CYP2D6 row about codeine or tramadol whose phenotype is intermediate."""
    t = " ".join(str(r.get(k) or "") for k in ("phenotype", "finding", "label")).upper()
    return str(r.get("gene") or "").upper() == "CYP2D6" and "INTERMEDIATE" in t and any(w in _row_text(r) for w in ("CODEINE", "TRAMADOL"))


def _HBA2_TRIPLE(t: str) -> bool:
    return any(w in t for w in ("TRIPLICATION", "3 COPIES", "THREE COPIES", "TRIPLE"))


#: the rule each estimate follows to reach a row, tested on THAT row's own text (never the genome's rows joined): its gene, and the words
#: that say it is the row the estimate is about. Rows of another state of the same gene (a reproductive carrier, a deletion carrier) get none.
_RULES = {
    "hfe_modifier": lambda t: "HFE" in t and ("MODIFIER" in t or "HETEROZYGOTE HEALTH" in t) and "REPRODUCTIVE" not in t,
    "palb2_male": lambda t: "PALB2" in t,
    "mefv_heterozygote": lambda t: "MEFV" in t and "HOMOZ" not in t and "COMPOUND" not in t,
    "gp9_heterozygote": lambda t: "GP9" in t and "HOMOZ" not in t,
    "prss1": lambda t: "PRSS1" in t,
    "hba2_triplication": lambda t: "HBA2" in t and _HBA2_TRIPLE(t),
    "hla_a3101_carbamazepine": lambda t: "HLA-A*31:01" in t and "CARBAMAZEPINE" in t,
    "tricyclic_genotype_informed": lambda t: _tricyclic_row(t),
    "tricyclic_phenotype": lambda t: _tricyclic_row(t),
    "codeine_tramadol_im": lambda t: "CYP2D6" in t and ("CODEINE" in t or "TRAMADOL" in t) and "INTERMEDIATE" in t,
    "cyp3a5_tacrolimus": lambda t: "CYP3A5" in t and "TACROLIMUS" in t,
    "nudt15_thiopurine": lambda t: "NUDT15" in t and "THIOPURINE" in t,
    "cyp2b6_efavirenz": lambda t: "CYP2B6" in t and "EFAVIRENZ" in t,
    "cyp2b6_sertraline": lambda t: "CYP2B6" in t and "SERTRALINE" in t,
    "abcg2_rosuvastatin": lambda t: "ABCG2" in t and "ROSUVASTATIN" in t,
    "g6pd_oxidant_drugs": lambda t: _g6pd_row(t),
    "flg_carrier": lambda t: re.search(r"\bFLG\b", t) is not None,
    "irf6_cleft_child": lambda t: re.search(r"\bIRF6\b", t) is not None and ("CLEFT" in t or "RS642961" in t) and "PATHOGENIC (CLINVAR" not in t,
    "warfarin_partial_call": lambda t: ("CYP2C9" in t or "VKORC1" in t) and "WARFARIN" in t,
    "warfarin_person": lambda t: ("CYP2C9" in t or "VKORC1" in t) and "WARFARIN" in t,
    "slco1b1_simvastatin_decreased": lambda t: re.match(r"SLCO1B1\b", t) is not None and "DECREASED FUNCTION" in t and "SIMVASTATIN" in t,
    "slco1b1_simvastatin_poor": lambda t: re.match(r"SLCO1B1\b", t) is not None and "POOR FUNCTION" in t and "SIMVASTATIN" in t,
    "slco1b1_simvastatin_increased": lambda t: re.match(r"SLCO1B1\b", t) is not None and "INCREASED FUNCTION" in t and "SIMVASTATIN" in t,
    "tpmt_thiopurine_im": lambda t: re.match(r"TPMT\b", t) is not None and "INTERMEDIATE" in t and "THIOPURINE" in t,
    "tpmt_thiopurine_pm": lambda t: re.match(r"TPMT\b", t) is not None and "POOR METABOLIZER" in t and "THIOPURINE" in t,
    "ugt1a1_irinotecan_pm": lambda t: re.match(r"UGT1A1\b", t) is not None and "POOR METABOLIZER" in t and "IRINOTECAN" in t,
}

_PHENOTYPE_BUILDERS = {
    "slco1b1_simvastatin_decreased": lambda: slco1b1_estimate("decreased"),
    "slco1b1_simvastatin_poor": lambda: slco1b1_estimate("poor"),
    "slco1b1_simvastatin_increased": lambda: slco1b1_estimate("increased"),
    "tpmt_thiopurine_im": lambda: tpmt_estimate("im"),
    "tpmt_thiopurine_pm": lambda: tpmt_estimate("pm"),
    "ugt1a1_irinotecan_pm": ugt1a1_estimate,
}
PHENOTYPE_KINDS = frozenset(_PHENOTYPE_BUILDERS)


#: the PhenoAge clock's own mortality slope per year of age (`health_economics._personal_aging_item`'s inverse of the clock) and its hazard
#: ratio per year of acceleration (Levine 2018, Aging, Table 2; Liu 2018, PLoS Med, Table 1: 1.09, 95% CI 1.08-1.10)
_PHENOAGE_SLOPE, _PHENOAGE_HR = 0.090165, 1.09
_PHENOAGE_RE = re.compile(r"BIOLOGICAL AGE\s*([+-]?\d+(?:\.\d+)?)\s*YR(?:\s*AT\s*(\d+(?:\.\d+)?))?")

#: THE ONE STATE OF A PhenoAge ROW (E-21, 2026-12-02). The row, its reason and its estimate all say the same words, from here: a clock computed
#: from placeholder or incomplete labs is NOT MEASURED (nothing is booked and the estimate says it rests on no measurement); a measured clock at
#: or below the chronological age is information only. The producer (`health_economics._personal_aging_item`) writes the phrase into the
#: row's reason and `phenoage_shown` reads it back, so the two cannot drift.
PHENOAGE_NOT_MEASURED = "PhenoAge not measured: the clock is computed from placeholder or incomplete labs, so no value is booked"
PHENOAGE_INFORMATION_ONLY = ("PhenoAge measured at or below the chronological age: information only, no action to value and no value booked")


def phenoage_label(accel: float, chronological: float | None, pts: float, *, younger: bool) -> str:
    """The row's finding text: the acceleration, the age it is read against and the 10-year mortality difference, and nothing about its state."""
    at = f" at {chronological:g}" if chronological is not None else ""
    if younger:
        return f"Biological age {accel:.1f} yr{at} — {abs(pts):.1f} pts lower 10-yr mortality risk"
    return f"Biological age +{accel:.1f} yr{at} — {pts:.1f} pts excess 10-yr mortality risk, reversible via lifestyle (assumed)"


def _remaining_life_discount(age: float, rate: float) -> tuple[float, float] | None:
    """(remaining life-years, their present value at `rate`) from the US all-cause life table, or None when the table is absent."""
    from econ.methods.engine import life_table
    lt = life_table("Total")
    if not lt:
        return None
    a0, surv, undisc, disc = int(age), 1.0, 0.0, 0.0
    for t, a in enumerate(range(a0, max(lt) + 1)):
        surv_mid = surv * math.exp(-lt.get(a, lt[max(lt)]) / 2)
        undisc += surv_mid
        disc += surv_mid / (1.0 + rate) ** (t + 0.5)
        surv *= math.exp(-lt.get(a, lt[max(lt)]))
    return (undisc, disc) if undisc > 0 else None


def phenoage_shown(row: dict, wtp: float) -> list[dict[str, Any]]:
    """A PhenoAge row's value, from the acceleration its own label states: life-years = -acceleration x ln(HR) / the clock's mortality slope,
    valued at the engine's willingness to pay per life-year and discounted at the report's rate (D-A-110): the gain is spread evenly across the
    person's remaining life (the US life table at the age the label names), so each year is discounted like every other figure; without the age
    the line says it is undiscounted. An association between the clock and mortality (all-cause), not an effect of any action: no intervention is
    attached, so it is shown beside the verdict and never in a total. The row's state is the one the producer wrote (`PHENOAGE_*` above)."""
    m = _PHENOAGE_RE.search(_row_text(row))
    if m is None:
        return []
    from econ.parameters import params
    accel = float(m.group(1))
    years = -accel * math.log(_PHENOAGE_HR) / _PHENOAGE_SLOPE
    rate = float(params.value("discount_rate"))
    life = _remaining_life_discount(float(m.group(2)), rate) if m.group(2) else None
    factor = life[1] / life[0] if life else 1.0
    v = years * wtp * factor
    more = "more" if years >= 0 else "fewer"
    reason = str(row.get("not_valued_reason") or row.get("reason") or "")
    unmeasured = PHENOAGE_NOT_MEASURED in reason
    disc = (f"discounted at {rate:.0%} over the remaining life table (the gain spread evenly across the {life[0]:.1f} expected years at age "
            f"{float(m.group(2)):g}, present value {factor:.0%} of face)" if life else "UNDISCOUNTED: the row does not state the age, so no remaining "
            "life can be tabulated")
    return [{"label": pl.CALCULATED_FROM_PUBLISHED, "value_usd": round(v, 2), "estimate": "phenoage", "flag": "an association, not the effect of an action",
             "text": (("From placeholder or incomplete labs, not a measurement: " if unmeasured else "")
                      + f"A biological age {accel:+g} years from the chronological one is associated with about {abs(years):.1f} {more} years of "
                      f"life: about ${abs(v):,.0f} {'gained' if v >= 0 else 'lost'} at the engine's willingness to pay per year, {disc.split(' (')[0]}"),
             "basis": (f"years = -acceleration x ln({_PHENOAGE_HR}) / {_PHENOAGE_SLOPE} (a hazard ratio of {_PHENOAGE_HR} per year of "
                       "PhenoAge acceleration, Levine 2018 Table 2 and Liu 2018 Table 1; the clock's own mortality slope), each life-year "
                       f"valued at the engine's willingness to pay, {disc}. FLAG: an observational association with all-cause mortality, not a "
                       "causal effect of changing the biomarkers; no action is attached; it assumes the association holds to the end of life and "
                       "counts a life-year at full quality"
                       + ("; the clock rests on labs that were not measured" if unmeasured else "") + ". Not in any total")}]


_PED_REGISTRY = Path(__file__).resolve().parents[2] / "data" / "pediatric_registry" / "registry.json"
_GENE_TOKEN = re.compile(r"\b[A-Z][A-Z0-9]{2,}\b")
_ALPHA_COPIES = re.compile(r"\b(\d+) copies? of the alpha-globin gene unit", re.IGNORECASE)


@functools.lru_cache(maxsize=1)
def _unwired_pediatric_rows() -> tuple[dict, ...]:
    """The pediatric registry's rows the engine computed and does not wire (`modelled_not_wired`: 21 of them), each with its computed outputs."""
    try:
        conds = json.loads(_PED_REGISTRY.read_text(encoding="utf-8"))["conditions"]
    except (OSError, ValueError, KeyError):
        return ()
    return tuple(c for c in conds if str((c.get("calculation") or {}).get("status") or "") == "modelled_not_wired"
                 and (c["calculation"].get("outputs") or {}).get("net_monetary_benefit") is not None)


def pediatric_unwired_estimates(text: str) -> list[dict[str, Any]]:
    """A labeled estimate for each unwired pediatric registry row whose gene this genome's rows name (RC9 M-02 / M-04: computed outputs, shown nowhere).

    The registry computed a net benefit, a QALY change and a payer cost for a child with the result; the engine does not wire it (an assumption-only
    base case, a sign that turns inside its range, or a variant class the short-variant screen cannot see: the row's own `engine_wiring.notes`). The
    figure is shown beside the finding's verdict, labeled Estimated and flagged as a research-tier pediatric person row, in no total."""
    from core.format import money
    out = []
    for c in _unwired_pediatric_rows():
        genes = sorted({t for g in c.get("genes") or () for t in _GENE_TOKEN.findall(str(g))})
        if not any(re.search(rf"\b{re.escape(g)}\b", text) for g in genes):
            continue
        o = c["calculation"]["outputs"]
        nmb, qaly, payer = float(o["net_monetary_benefit"]), float(o.get("incremental_qaly") or 0.0), o.get("payer_cost")
        notes = str((c.get("engine_wiring") or {}).get("notes") or "").split(". Written by")[0].replace("not priced: ", "").strip()
        out.append({"kind": f"ped_unwired:{c['id']}", "genes": genes, "label": pl.ESTIMATED, "value_usd": round(nmb, 2), "qaly": round(qaly, 5),
                    "payer_cost": None if payer is None else round(float(payer), 2),
                    "text": (f"{c.get('condition')}: for a child with this result the registry's model gives {qaly:+.4f} QALY"
                             + (f" at a payer cost of {money(float(payer))}" if payer is not None else "")
                             + f" and a net benefit to the individual of {money(nmb)}; the engine does not wire this row"),
                    "basis": (f"the pediatric registry's own calculation ({c['id']}, status modelled_not_wired): {notes}. FLAG: a research-tier pediatric person row, "
                              "computed and held, not priced and not clinically supported. Not in any total"),
                    "flag": "pediatric registry row computed and not wired"})
    return out


def _applies(e: dict, text: str) -> bool:
    """Whether an estimate belongs to a row: by the rule its kind has, or, for an unwired pediatric row, by a gene of its own named in the row."""
    if e.get("finding_key"):          # an estimate for exactly one named finding row
        return str(e["finding_key"]) in text.upper()
    if str(e.get("kind") or "").startswith("ped_unwired:"):
        if not any(re.search(rf"\b{re.escape(g)}\b", text) for g in e.get("genes") or ()):
            return False
        # A copy-number reading of the alpha-globin gene unit speaks only for a child with the disease (HbH or Hb Bart: one copy or none); four copies is normal, two a carrier, three a triplication (RC7 g3 stack, 2026-12-04)
        m = _ALPHA_COPIES.search(text)
        return m is None or int(m.group(1)) <= 1
    return _RULES.get(e.get("kind"), lambda _t: False)(text)


def shown_for(row: dict, estimates, wtp: float | None = None) -> list[dict[str, Any]]:
    """The estimates that belong to this row, as `shown_values` items, by the row's own text (`_RULES`)."""
    text = _row_text(row)
    out = [{"label": e["label"], "text": e["text"], "basis": e["basis"], "value_usd": e["value_usd"], "estimate": e["kind"],
            "flag": e.get("flag", "")}
           for e in estimates or () if _applies(e, text)]
    if wtp:
        from econ.totals import unanchored_variants as _uv
        # a gene with its own estimate (FLG) does not also get the generic class estimate: one figure per finding
        out += phenoage_shown(row, wtp) + ([] if out else _uv.shown_for(row, wtp))
    return out


__all__ = ["WARFARIN_GENES", "build", "shown_for", "warfarin_estimate", "warfarin_person_estimate"]
