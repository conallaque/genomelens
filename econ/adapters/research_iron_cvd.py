# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Iron, lipid and cardiovascular-risk research models: eight adapters (Phase 9 family B2).

Layer: L2 economics. What each adapter shows, and when:

- `iron_cvd.hfe_psa` (econ.research.psa, `hfe_psa` only): the interval of the HFE iron pathway's net benefit over its three published
  parameter intervals, for a C282Y/C282Y MAN. It leaves out the penetrance, the dominant uncertainty, and says so. The engine
  prices the same decision (`carrier_hh_male`) from a different model (a replication of de Graaff 2017); the adapter compares the
  two and reports which case holds. When production's value lies inside the interval the row attaches to that decision and repeats
  no dollar; when it lies outside, as it does today, the row is a second model of the decision (`alternative_to`), shown in the
  economics report only. Women are not shown: the model fixes a penetrance close to the published figure for men and more than
  twenty times the published figure for women.
- `iron_cvd.hfe_induction_course`: units of therapeutic phlebotomy to iron depletion, conditional on confirmed iron overload, no
  dollar. The run's ferritin and hemoglobin pick the published stratum and are never printed.
- `iron_cvd.confirmatory`: the cost-side threshold for a confirmatory iron-studies test. It needs a sourced unit price of a
  phlebotomy session; without one it is "not computed" and names that input.
- `iron_cvd.genome_bloodwork_view`: a model note, "ILLUSTRATION: synthetic panels, not your bloodwork", for C282Y/C282Y genomes.
- `iron_cvd.lipid_pathways`: a model note for an APOB pathogenic or likely pathogenic variant: "not a genome value: an LDL result
  decides treatment".
- `iron_cvd.absolute_risk_bridge`, `iron_cvd.prevent_chain`, `iron_cvd.prevent_chain_evidence`: readiness and refusal statements
  with no number, in the production refusal's own terms (`econ.qualification.qualified_surface.from_prevent`).

None of them reaches a total or a headline. The inputs are the run's facts only (copies); a lab value picks a stratum and is never
printed.
"""
from __future__ import annotations

import dataclasses
from collections.abc import Mapping, Sequence
from typing import Any

from econ.adapters.facts import RunFacts
from econ.adapters.rows import (
    CONDITIONAL,
    COUNT,
    DESCRIBES_MODEL,
    NMB,
    NOT_COMPUTED,
    PAYER,
    PROBABILITY,
    Adapter,
    Applicability,
    Budget,
    Detail,
    ResearchRow,
    grade,
    no_value_row,
    price_year,
    restate_usd,
    usd_text,
)

#: every econ module this family calls (`tests/structure/test_econ_reach_coverage.py` reads it)
MODULES = (
    "econ.research.absolute_risk_bridge",
    "econ.research.genome_bloodwork_view",
    "econ.research.hfe_induction_course",
    "econ.research.lipid_pathways",
    "econ.research.prevent_chain",
    "econ.research.prevent_chain_evidence",
    "econ.research.psa",
    "econ.lifecourse.confirmatory",
)
_STATUS = "econ.lifecourse.status"
_HFE = "econ.pathways.iron.hfe_iron_pathways"
_LISTS = ("decisions", "conditional", "alternatives", "held_values")
HFE_DECISION = "carrier_hh_male"
ASCVD_BENEFIT = "benefit:prevent:ascvd_primary_prevention"
_FH_GENES = ("APOB", "LDLR", "PCSK9")
_C282Y_RSID = "rs1800562"
_ILLUSTRATION = "ILLUSTRATION: synthetic panels, not your bloodwork"
_NOT_GENOME = "not a genome value: an LDL result decides treatment"
_KIND_CAD = "a coronary artery disease polygenic score"
_KIND_FH = "a familial hypercholesterolemia variant"
_KIND_PREVENT = "a PREVENT risk from the bloodwork"
_LINK_WORDS = {
    "finding_changes_calculated_risk": "the finding changes the calculated risk",
    "reclassification_crosses_treatment_threshold": "the changed risk crosses a treatment threshold",
    "threshold_crossing_changes_treatment": "crossing the threshold changes treatment",
    "treatment_change_changes_outcome": "the treatment change changes the outcome",
}
_CHAIN_WORDS = {
    "risk_equation": "the risk equation", "risk_reclassification": "risk reclassification",
    "intervention_eligibility": "the 7.5% treatment threshold", "treatment_effect": "the treatment effect",
    "absolute_risk_reduction": "composing a relative risk reduction onto an absolute risk", "qaly_effect": "the QALY loss",
    "cost_effect": "the cost of an event", "net_monetary_benefit": "the willingness-to-pay threshold"}


# ── shared helpers ───────────────────────────────────────────────────────────────────────────────────────────────────────

def _figures(texts: Sequence[str]) -> tuple[float, ...]:
    """Every money, QALY or percentage figure these texts print (`econ.lifecourse.claims`), so a row records what it shows."""
    from econ.lifecourse.claims import extract_figures
    out = []
    for f in extract_figures("\n".join(texts)):
        digits = "".join(ch for ch in f["text"] if ch.isdigit() or ch == ".").strip(".")
        if digits:
            out.append(float(digits))
    return tuple(out)


def _rows_of(lst: Any) -> list[Mapping[str, Any]]:
    return [r for r in lst or () if isinstance(r, Mapping)]


def _production_row(mt: Mapping[str, Any], key: str) -> Mapping[str, Any] | None:
    """The modeled total's own row for decision `key` (priced or held), or None."""
    for lst in _LISTS:
        for r in _rows_of(mt.get(lst)):
            if str(r.get("decision") or "") == key:
                return r
    return None


def _c282y_homozygote(facts: RunFacts) -> bool:
    """Whether this genome is C282Y/C282Y, by any route the run records: a tier-1 row with two risk copies that is not unresolved,
    the carrier screen's positive homozygous result, a homozygous ClinVar finding for C282Y, or the engine's own HFE decision."""
    for h in _rows_of(facts.tier1_hits):
        if h.get("rsid") == _C282Y_RSID and not h.get("unresolved") and h.get("risk_copies") == 2:
            return True
    for a in _rows_of((facts.carrier or {}).get("affected")):
        if a.get("rsid") == _C282Y_RSID and a.get("carrier_state") == "positive_homozygous" and a.get("dosage") == 2:
            return True
    skip = ("H63D", "S65C", "COMPOUND", "HIS63ASP", "SER65CYS", "RS1799945", "RS1800730")
    for f in _rows_of(facts.clinical_findings):
        text = " ".join(str(v) for v in f.values()).upper()
        if (f.get("gene") == "HFE" and str(f.get("zygosity") or "").lower() == "homozygous" and not f.get("is_vus")
                and ("C282Y" in text or "CYS282TYR" in text or "RS1800562" in text) and not any(t in text for t in skip)):
            return True
    return _production_row(facts.modeled_total, HFE_DECISION) is not None


def _is_plp(f: Mapping[str, Any]) -> bool:
    sig = str(f.get("significance") or "").lower()
    return (not f.get("is_vus") and "pathogenic" in sig and "conflict" not in sig and "uncertain" not in sig
            and "benign" not in sig)


def _plp_in(facts: RunFacts, genes: Sequence[str]) -> bool:
    return any(_is_plp(f) and f.get("gene") in genes for f in _rows_of(facts.clinical_findings))


def _cad_score(facts: RunFacts) -> bool:
    """Whether the run computed a coronary artery disease polygenic score."""
    for p in ((facts.prs or {}).get("panels") or {}).values():
        if (isinstance(p, Mapping) and str(p.get("trait_short") or "") == "CAD"
                and (p.get("result") or {}).get("status") == "computed"):
            return True
    return False


_PREVENT_LABS = ("total_cholesterol", "hdl", "systolic_bp", "egfr")


def _cvd_kinds(facts: RunFacts) -> list[str]:
    """The risk findings of this run that an ASCVD primary-prevention pathway would be asked about."""
    out = []
    if _cad_score(facts):
        out.append(_KIND_CAD)
    if _plp_in(facts, _FH_GENES):
        out.append(_KIND_FH)
    if all(facts.labs.get(k) is not None for k in _PREVENT_LABS):
        out.append(_KIND_PREVENT)
    return out


def _cvd_applies(facts: RunFacts) -> Applicability:
    if _cvd_kinds(facts):
        return Applicability(True)
    return Applicability(False, "this genome has no coronary polygenic score and no familial hypercholesterolemia variant, and the "
                                "run holds none of the bloodwork a PREVENT risk needs: there is no cardiovascular risk finding for "
                                "the primary-prevention pathway to be asked about")


def _evidence_applies(facts: RunFacts) -> Applicability:
    if {_KIND_CAD, _KIND_FH} & set(_cvd_kinds(facts)):
        return Applicability(True)
    return Applicability(False, "no coronary polygenic score and no familial hypercholesterolemia variant: the evidence is recorded "
                                "for those two kinds of finding")


def _note(adapter: str, model_key: str, source: str, label: str, reason: str, modules: Sequence[str], genes: Sequence[str] = (),
          details: Sequence[Detail] = ()) -> ResearchRow:
    """A model note: it describes a model and shows no value."""
    row = no_value_row(adapter=adapter, source_module=source, model_key=model_key, label=label, status=DESCRIBES_MODEL,
                       reason=reason, modules=modules, modules_used=modules, genes=genes)
    return dataclasses.replace(row, details=tuple(details))


def _production_refusal() -> str:
    """The production refusal of the PREVENT dollar, in its own words (`econ.qualification.qualified_surface.from_prevent`:
    the reason of its refused result, without the identity prefix)."""
    from econ.qualification.qualified_surface import from_prevent
    reason = str(from_prevent(None)[0].reason)
    return reason.split(": ", 1)[1] if reason.startswith("identity: ") else reason


# ── R27: the HFE PSA ─────────────────────────────────────────────────────────────────────────────────────────────────────

PSA_MODULES = ("econ.research.psa", _HFE, _STATUS)


def _psa_applies(facts: RunFacts) -> Applicability:
    if not _c282y_homozygote(facts):
        return Applicability(False, "not a C282Y/C282Y genotype: the interval is built for the iron pathway of a C282Y homozygote")
    if facts.sex != "male":
        return Applicability(False, "the interval holds the chance of iron-overload disease fixed at 0.25, close to the published "
                                    "figure for men and more than twenty times the published figure for women, and no sex-specific "
                                    "interval exists, so it is not shown for a woman or for a genome whose sex is not settled")
    return Applicability(True)


def _compare(lo: float, hi: float, prod: Mapping[str, Any] | None) -> tuple[str, str]:
    """(case, sentence): "none" when production prices no HFE decision for this genome, "consistent" when its value lies inside the
    interval, else "alternative". The sentence names no dollar value of the production row."""
    if prod is None:
        return "none", ("The engine prices no HFE decision for this genome (it prices the adult decision for a man and a "
                        "boy-specific row for a child), so there is no production value to attach the interval to.")
    nmb = prod.get("nmb")
    if not isinstance(nmb, int | float):
        return "none", "The engine's own HFE row carries no net benefit to compare with."
    if lo <= float(nmb) <= hi:
        return "consistent", ("The engine's own value for this decision (section B) lies inside this interval, so the interval is "
                              "attached to that decision.")
    side = "above the top" if float(nmb) > hi else "below the bottom"
    return "alternative", (f"The engine's own value for this decision (section B) lies {side} of this interval: the two are different "
                           "models of the same decision (the engine's is a replication of a published Markov model; this one is a "
                           "single-step ladder with the penetrance fixed), so this row is a second model, shown here only.")


def _psa_compute(facts: RunFacts, budget: Budget) -> list[ResearchRow]:
    from econ.pathways.iron import hfe_iron_pathways as hfe
    from econ.research import psa
    out = psa.hfe_psa(n=budget.draws(10_000))
    key = "research:hfe_psa"
    if out.p2_5 is None or out.p97_5 is None or out.median is None:
        return [no_value_row(adapter="iron_cvd.hfe_psa", source_module="econ.research.psa", model_key=key, label="HFE PSA",
                             status=NOT_COMPUTED, reason=out.note or "the PSA did not run", modules=PSA_MODULES, genes=("HFE",))]
    m = hfe.HFE_MODEL
    # The lab floor is a 2025 fee-schedule amount that the module subtracts as typed; every other dollar part is in the engine's
    # basis (the threshold value, 2026) or used as typed (the complication cost has no price year, D-039). Restating the floor
    # shifts every percentile by the same constant.
    shift = restate_usd(m.surveillance_cost, 2025) - m.surveillance_cost
    lo, hi, mid = out.p2_5 - shift, out.p97_5 - shift, float(out.median) - shift
    case, versus = _compare(lo, hi, _production_row(facts.modeled_total, HFE_DECISION))
    (lo_t, lo_f), (hi_t, hi_f), (mid_t, mid_f) = (usd_text(x, low=lo, high=hi) for x in (lo, hi, mid))
    caveat = ("The interval leaves out the penetrance, the dominant uncertainty: the chance that a C282Y homozygote develops iron-"
              "overload disease is held fixed at 0.25 and is not sampled, and the phlebotomy cost is left out too. It covers only "
              "the published ranges of the treatment effect, the complication cost and the QALY loss, and applies only to a C282Y "
              "homozygote man. " + versus)
    prices = ("The threshold value is in 2026 dollars; the complication cost has no price year (it is used as typed); the 2025 "
              "laboratory floor is restated, which moves every figure by about one dollar.")
    details = [Detail("Sampled over its published interval", ", ".join(out.sampled).replace("_", " ") + " (triangular)"),
               *(Detail("Not sampled", r) for r in out.refused),
               Detail("Price years", prices),
               Detail("Comparison with the engine", versus)]
    g = grade(key)
    texts = [caveat, *(d.text for d in details), f"{lo_t} to {hi_t}", mid_t]
    common: dict[str, Any] = dict(
        adapter="iron_cvd.hfe_psa", source_module="econ.research.psa", model_key=key, genes=("HFE",), quantity=NMB,
        status=CONDITIONAL, low=lo, high=hi,
        interval_kind="2.5th to 97.5th percentile over the sampled parameters, penetrance fixed",
        price_year=price_year(), perspective=PAYER, caveat=caveat, model_grade=g["line"], model_grade_level=g["level"],
        basis=f"{out.n_iterations:,} draws, fixed seed; the engine's HFE iron model at its own penetrance setting",
        sources=("PMID 8613000", "PMID 15858186", "PMID 16855125"), modules=PSA_MODULES, modules_used=PSA_MODULES,
        details=tuple(details), figures=(lo_f, hi_f, mid_f, *_figures(texts)))
    if case == "consistent":
        return [ResearchRow(label="HFE C282Y homozygote: net benefit interval over published intervals", decision_key=HFE_DECISION,
                            main_report=True, display=(("interval", f"{lo_t} to {hi_t}"),), **common)]
    alt = case == "alternative"
    return [ResearchRow(
        label=("HFE C282Y homozygote: net benefit interval, a second model of the HFE decision" if alt
               else "HFE C282Y homozygote: net benefit interval over published intervals"),
        decision_key=HFE_DECISION if alt else None, alternative_to=HFE_DECISION if alt else None, value=mid,
        display=(("value", f"median {mid_t}"), ("interval", f"{lo_t} to {hi_t}")), **common)]


# ── R11: the induction course ────────────────────────────────────────────────────────────────────────────────────────────

COURSE_MODULES = ("econ.research.hfe_induction_course", _STATUS)


def _hemoglobin_g_per_l(x: float | None) -> float | None:
    """Hemoglobin in g/L from the run's value: the bloodwork catalog reports g/dL (13.5 to 17.5), the strata are in g/L."""
    if x is None:
        return None
    return float(x) * 10.0 if float(x) < 30.0 else float(x)


def _stratum(sex: str, ferritin: float | None, hb: float | None) -> tuple[str | None, str]:
    """(stratum key or None, how it was chosen or what is missing). The labs only pick the published stratum."""
    over = ferritin is not None and ferritin > 1000.0
    if sex == "male":
        if over and hb is not None:
            return (("male_high_ferritin_high_hb" if hb >= 150.0 else "male_high_ferritin_low_hb"),
                    "chosen from this run's ferritin and hemoglobin")
        if over:
            return "male_all", ("this run's ferritin is in the loaded range, but no hemoglobin is recorded to pick the narrower "
                                "stratum")
        return "male_all", "no baseline ferritin in the loaded range is recorded, so the all-men figure is used"
    if over and hb is not None:
        return (("female_high_ferritin_high_hb" if hb >= 138.0 else "female_high_ferritin_low_hb"),
                "chosen from this run's ferritin and hemoglobin")
    missing = ("a baseline ferritin over 1,000 ug/L and a hemoglobin" if not over and hb is None else
               "a baseline ferritin over 1,000 ug/L" if not over else "a hemoglobin")
    return None, ("the published strata for women begin at a baseline ferritin over 1,000 ug/L, so the course cannot be placed "
                  f"without {missing}, and this run records none that meets it")


def _course_applies(facts: RunFacts) -> Applicability:
    if _c282y_homozygote(facts):
        return Applicability(True)
    return Applicability(False, "not a C282Y/C282Y genotype: the course length was measured in C282Y homozygotes")


def _course_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.research import hfe_induction_course as ic
    key, label = "research:hfe_induction_course", "HFE C282Y homozygote: units of phlebotomy to iron depletion"
    src, ad = "econ.research.hfe_induction_course", "iron_cvd.hfe_induction_course"
    if facts.sex not in ("male", "female"):
        return [no_value_row(adapter=ad, source_module=src, model_key=key, label=label, status=NOT_COMPUTED, genes=("HFE",),
                             modules=COURSE_MODULES, reason="the screen could not settle the sex, and the published strata differ "
                                                            "by sex")]
    sk, how = _stratum(facts.sex, facts.labs.get("ferritin"), _hemoglobin_g_per_l(facts.labs.get("hemoglobin")))
    if sk is None:
        return [no_value_row(adapter=ad, source_module=src, model_key=key, label=label, status=NOT_COMPUTED, genes=("HFE",),
                             modules=COURSE_MODULES, reason=how)]
    s = ic.STRATA[sk]
    adj = ic.guideline_adjusted_units(sk)
    conf = ic.conflation_factor(facts.sex)
    caveat = ("Conditional on confirmed iron overload: the genotype alone starts no course. These counts are an upper bound, because "
              "the cohort was brought below ferritin 50 ug/L while the current guideline stops between 50 and 100. They are units, "
              "not dollars: no per-unit price is sourced, and the net benefit of the decision does not turn on this number. "
              f"Stratum: {s.label}; {how}.")
    spread = f"standard deviation {s.sd:g}; a log-normal shape, as the source analyzed it"
    if s.observed_range:
        spread += f"; observed range {s.observed_range[0]} to {s.observed_range[1]}"
    details = [Detail("Spread", spread),
               Detail("Toward the guideline endpoint", f"about {adj:.1f} units if scaled to the guideline's target (derived: the "
                                                       "source publishes no guideline-conformant count)"),
               Detail("Why it does not move the economics", f"biochemical penetrance overstates clinical disease by about {conf:.1f} "
                                                            f"times in {facts.sex}s, so conflating the two swamps any precision here"),
               Detail("Source", ic.SOURCE)]
    g = grade(key)
    texts = [caveat, *(d.text for d in details)]
    return [ResearchRow(
        adapter=ad, source_module=src, model_key=key, label=label, genes=("HFE",), quantity=COUNT, status=CONDITIONAL,
        value=float(s.mean), units="units of therapeutic phlebotomy (about 480 mL each)",
        interval_kind="none: mean and standard deviation only", caveat=caveat, model_grade=g["line"],
        model_grade_level=g["level"], basis=f"{s.mean:g} units, standard deviation {s.sd:g}, in 196 genotype-confirmed C282Y homozygotes",
        sources=("PMID 26380265",), modules=COURSE_MODULES, modules_used=COURSE_MODULES, details=tuple(details),
        display=(("value", f"{s.mean:g} units of phlebotomy (standard deviation {s.sd:g}), if iron overload is confirmed"),),
        figures=(float(s.mean), float(s.sd), *_figures(texts)))]


# ── L3: the confirmatory test ────────────────────────────────────────────────────────────────────────────────────────────

CONFIRM_MODULES = ("econ.lifecourse.confirmatory", "econ.research.hfe_induction_course", _HFE)


def _confirm_applies(facts: RunFacts) -> Applicability:
    if _c282y_homozygote(facts):
        return Applicability(True)
    return Applicability(False, "not a C282Y/C282Y genotype: the confirmatory iron-studies question is asked of a homozygote")


#: THERAPEUTIC PHLEBOTOMY'S UNIT PRICE (RC9 M-23, 2026-12-02): CPT 99195 on the Medicare Physician Fee Schedule, calendar year 2026, July release
#: (PPRRVU2026_Jul_nonQPP): work RVU 0.00, non-facility practice expense 2.89, malpractice 0.05, total 2.94, at the conversion factor 33.4009: the
#: national amount is 2.94 x 33.4009 = $98.20, in 2026 dollars (a fee aggregator's figure is not used). It is the unit price of the bound below and is
#: NOT written into `HFE_MODEL.phlebotomy_cost`, which gates the pathway's dollar value and stays unset until that value is the project's decision.
PHLEBOTOMY_UNIT_RVU, PHLEBOTOMY_CONVERSION_FACTOR, PHLEBOTOMY_PRICE_YEAR = 2.94, 33.4009, 2026
PHLEBOTOMY_UNIT_PRICE = round(PHLEBOTOMY_UNIT_RVU * PHLEBOTOMY_CONVERSION_FACTOR, 2)
PHLEBOTOMY_SOURCE = ("CMS Medicare Physician Fee Schedule, calendar year 2026, July release: CPT 99195 (phlebotomy), 2.94 total RVUs at the "
                     "conversion factor 33.4009")


def _confirm_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    """The cost-side bound for the confirmatory iron-studies test: it pays for itself on cost grounds when the chance that no course is indicated
    exceeds the test's price over the course's price (`econ.lifecourse.confirmatory`). The course is the stratum's published count of phlebotomy
    units (an upper bound; the guideline-scaled count is the lower) at the Medicare unit price; the chance no course is indicated is one minus the
    published clinical penetrance. A bound, not a cost-effectiveness result, with no QALY."""
    from econ.lifecourse.confirmatory import confirmatory_threshold
    from econ.pathways.iron import hfe_iron_pathways as hfe
    from econ.research import hfe_induction_course as ic
    key, label = "lifecourse:confirmatory", "HFE C282Y homozygote: what the confirmatory iron-studies test is worth"
    ad, src = "iron_cvd.confirmatory", "econ.lifecourse.confirmatory"

    def refuse(why: str) -> list[ResearchRow]:
        return [no_value_row(adapter=ad, source_module=src, model_key=key, label=label, status=NOT_COMPUTED, reason=why, modules=CONFIRM_MODULES,
                             modules_used=(), genes=("HFE",))]
    if facts.sex not in ("male", "female"):
        return refuse("the screen could not settle the sex, and the published course length and the clinical penetrance differ by sex")
    sk, how = _stratum(facts.sex, facts.labs.get("ferritin"), _hemoglobin_g_per_l(facts.labs.get("hemoglobin")))
    if sk is None:
        return refuse(how)
    unit = restate_usd(PHLEBOTOMY_UNIT_PRICE, PHLEBOTOMY_PRICE_YEAR)
    st = ic.STRATA[sk]
    hi_units, lo_units = float(st.mean), float(ic.guideline_adjusted_units(sk))
    test_cost = restate_usd(float(hfe.HFE_MODEL.surveillance_cost), 2026)
    p_none = 1.0 - float(getattr(ic.CLINICAL_PENETRANCE, facts.sex))
    big = confirmatory_threshold(test_cost=test_cost, commitment_pv=hi_units * unit, p_not_indicated=p_none)
    small = confirmatory_threshold(test_cost=test_cost, commitment_pv=lo_units * unit, p_not_indicated=p_none)
    lo_thr, hi_thr = big["p_not_indicated_threshold"], small["p_not_indicated_threshold"]
    pays = p_none > hi_thr
    test_t, course_lo_t, course_hi_t = usd_text(test_cost)[0], usd_text(lo_units * unit)[0], usd_text(hi_units * unit)[0]
    caveat = ("A cost-side bound, not a cost-effectiveness result: no QALY is involved. The course is conditional on confirmed iron overload "
              "and its length is the published count of phlebotomy sessions (an upper bound: the cohort was taken below ferritin 50 ug/L while "
              "the guideline stops between 50 and 100), at the Medicare Physician Fee Schedule's national amount for one session. The test is "
              f"the iron panel at its Medicare laboratory rate. Stratum: {st.label}; {how}.")
    details = [Detail("Course", f"{lo_units:.1f} to {hi_units:.1f} sessions at {usd_text(unit)[0]} each: {course_lo_t} to {course_hi_t}"),
               Detail("Test", f"{test_t} (ferritin, iron and iron-binding capacity)"),
               Detail("Chance no course is indicated", f"{p_none:.1%} for a {facts.sex} with this genotype (one minus the clinical penetrance of "
                                                       f"{getattr(ic.CLINICAL_PENETRANCE, facts.sex):.1%}, Allen 2008, PMID 18199861)"),
               Detail("Price source", PHLEBOTOMY_SOURCE)]
    texts = [caveat, *(d.text for d in details)]
    g = grade(key)
    return [ResearchRow(
        adapter=ad, source_module=src, model_key=key, label=label, genes=("HFE",), quantity=PROBABILITY, status=CONDITIONAL, value=float(hi_thr),
        low=float(lo_thr), high=float(hi_thr), units="the chance that no course is indicated above which the test pays for itself on cost grounds",
        interval_kind="bound: the course at the guideline-scaled count against the published count", caveat=caveat, model_grade=g["line"],
        model_grade_level=g["level"],
        basis=f"{test_t} test over a {course_lo_t} to {course_hi_t} course; chance of no course {p_none:.1%}; {'it pays' if pays else 'it does not pay'} for itself",
        sources=("PMID 26380265", "PMID 18199861", "CMS MPFS CY2026 CPT 99195"), modules=CONFIRM_MODULES, modules_used=CONFIRM_MODULES,
        details=tuple(details),
        display=(("value", f"pays for itself on cost grounds if the chance no course is indicated exceeds {lo_thr:.1%} to {hi_thr:.1%}; here it is "
                           f"{p_none:.1%}, so it {'does' if pays else 'does not'}"),),
        figures=(float(lo_thr), float(hi_thr), float(p_none), round(lo_thr * 100, 1), round(hi_thr * 100, 1), round(p_none * 100, 1),
                 *_figures([*texts, f"{lo_thr:.1%} {hi_thr:.1%} {p_none:.1%}"])))]


# ── R10: the bloodwork illustration ──────────────────────────────────────────────────────────────────────────────────────

VIEW_MODULES = ("econ.research.genome_bloodwork_view",)


def _view_applies(facts: RunFacts) -> Applicability:
    if _c282y_homozygote(facts):
        return Applicability(True)
    return Applicability(False, "the illustration is built for a C282Y/C282Y genotype and is shown only to one")


def _view_compute(_facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.research import genome_bloodwork_view as gv
    rungs = gv.bloodwork_state_ladder()["rungs"]
    details = [Detail(r["labs_label"].capitalize(), r["plain"]) for r in rungs]
    reason = (f"{_ILLUSTRATION}. This model note shows how the iron ladder resolves {len(rungs)} invented lab panels for a C282Y/"
              "C282Y genotype: with no labs the biochemical state is unresolved (an unmeasured ferritin is not a normal one), and "
              "each panel moves the state without automatically creating dollars. It reads none of your labs, shows no value and "
              "is not about you.")
    return [_note("iron_cvd.genome_bloodwork_view", "research:genome_bloodwork_view", "econ.research.genome_bloodwork_view",
                  f"HFE bloodwork ladder ({_ILLUSTRATION})", reason, VIEW_MODULES, genes=("HFE",), details=details)]


# ── R13: the lipid pathway ───────────────────────────────────────────────────────────────────────────────────────────────

LIPID_MODULES = ("econ.research.lipid_pathways",)


def _lipid_applies(facts: RunFacts) -> Applicability:
    if _plp_in(facts, ("APOB",)):
        return Applicability(True)
    return Applicability(False, "no pathogenic or likely pathogenic APOB variant: the lipid-management model is built for one "
                                "(a variant of uncertain significance does not count)")


def _lipid_compute(_facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.research import lipid_pathways as lp
    spec = lp.apob_lipid_spec()
    rrr = lp.statin_rrr()
    role = spec.incremental_role.name.lower().replace("_", "-")
    reason = (f"{_NOT_GENOME[0].upper()}{_NOT_GENOME[1:]}. A markedly raised LDL indicates lipid-lowering therapy without any genomic "
              f"result, so the model declares its role {role} and computes no genomic share of the benefit. Its statin effect is a "
              f"relative risk reduction of {rrr:g} per mmol/L of LDL lowering (a published trial synthesis); the absolute risk of "
              "this person is not sourced, so no management value is computed. What the genome does add, testing relatives, is a "
              "different benefit with a different beneficiary and is valued elsewhere. This note shows no genome figure.")
    return [_note("iron_cvd.lipid_pathways", "research:lipid_pathways", "econ.research.lipid_pathways",
                  f"APOB lipid management ({_NOT_GENOME})", reason, LIPID_MODULES, genes=("APOB",))]


# ── R1, R25, R26: readiness and refusal of the ASCVD dollar ──────────────────────────────────────────────────────────────

BRIDGE_MODULES = ("econ.research.absolute_risk_bridge",)
CHAIN_MODULES = ("econ.research.prevent_chain",)
EVIDENCE_MODULES = ("econ.research.prevent_chain_evidence",)


def _bridge_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.research import absolute_risk_bridge as ab
    key, label = "research:absolute_risk_bridge", "Absolute cardiovascular risk: readiness of the vitals-to-risk bridge"
    if facts.clinical_state is None:
        return [no_value_row(adapter="iron_cvd.absolute_risk_bridge", source_module="econ.research.absolute_risk_bridge",
                             model_key=key, label=label, status=NOT_COMPUTED, modules=BRIDGE_MODULES,
                             reason="the run's clinical state was not built, so no readiness can be read")]
    r = ab.evaluate_absolute_risk_readiness(ab.CVD_EVENT_10YR_REQUIREMENT, facts.clinical_state, relative_risk_offered=True)
    missing = ", ".join(m.replace("_", " ") for m in r.missing_inputs) or "none"
    reason = (f"Readiness: {r.status.replace('_', ' ').lower()}; no absolute risk is computed and no number is shown. "
              f"Missing from the clinical record for a ten-year event risk: {missing}. "
              f"{_production_refusal()} A genomic relative risk is refused as a shortcut to an absolute risk, because no baseline "
              "that transports to this person is registered. This bridge's own registry holds no equation: the PREVENT equation is "
              "shown on the bloodwork page and is not registered here.")
    return [_note("iron_cvd.absolute_risk_bridge", "research:absolute_risk_bridge", "econ.research.absolute_risk_bridge", label,
                  reason, BRIDGE_MODULES)]


def _chain_compute(_facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.research import prevent_chain as pc
    chain = pc.prevent_chain()
    blocked = [_CHAIN_WORDS.get(n, n.replace("_", " ")) for n in chain.unverified_links]
    weakest = chain.weakest.name if chain.weakest else ""
    reason = (f"Why a risk percentage is not turned into a dollar: {_production_refusal()} The chain has {len(chain.links)} links and "
              f"is worth its weakest; the links that are not evidenced: {'; '.join(blocked)}. "
              f"Weakest link: {_CHAIN_WORDS.get(weakest, weakest)}. The risk estimate itself is unaffected and stays shown. "
              "No dollar is shown.")
    details = [Detail(_CHAIN_WORDS.get(lk.name, lk.name), lk.qualification.value.replace("_", " ")) for lk in chain.links]
    return [_note("iron_cvd.prevent_chain", "research:prevent_chain", "econ.research.prevent_chain",
                  "Cardiovascular risk to dollar: the chain, link by link", reason, CHAIN_MODULES, details=details)]


def _evidence_compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.attribution.attribution_status import verdict_for
    from econ.research import prevent_chain_evidence as pe
    have = _cvd_kinds(facts)
    parts = []
    if _KIND_FH in have:
        parts.append("For a familial hypercholesterolemia variant the chain is void, not weak: an LDL at or above the treatment "
                     "threshold begins high-intensity statin therapy without calculating a risk, so the finding changes no "
                     "decision the lipid result has not already made. Testing relatives is a different benefit.")
    if _KIND_CAD in have:
        st = pe.status_for("polygenic score")
        links = sorted({_LINK_WORDS.get(b, b) for b in st["breaks_at"]})
        parts.append(f"For a coronary polygenic score, {st['links_evidenced']} of {st['links_examined']} recorded links hold; it "
                     f"breaks at: {'; '.join(links)}.")
    verdict = verdict_for(ASCVD_BENEFIT)
    justified = "The refusal stands." if pe.refusal_is_justified() else "Every recorded link now holds, so the refusal no longer stands."
    reason = (f"Why the primary-prevention refusal stands, by link. {' '.join(parts)} {verdict.reason if verdict else ''} {justified} "
              "No value is shown.")
    return [_note("iron_cvd.prevent_chain_evidence", "research:prevent_chain_evidence", "econ.research.prevent_chain_evidence",
                  "Cardiovascular primary prevention: which links of the chain hold", reason, EVIDENCE_MODULES)]


ADAPTERS = (
    Adapter(key="iron_cvd.hfe_psa", tier="research", title="HFE net benefit interval over published intervals",
            modules=PSA_MODULES, applies=_psa_applies, compute=_psa_compute),
    Adapter(key="iron_cvd.hfe_induction_course", tier="research", title="HFE units of phlebotomy to iron depletion",
            modules=COURSE_MODULES, applies=_course_applies, compute=_course_compute),
    Adapter(key="iron_cvd.confirmatory", tier="research", title="What a confirmatory iron-studies test is worth",
            modules=CONFIRM_MODULES, applies=_confirm_applies, compute=_confirm_compute),
    Adapter(key="iron_cvd.genome_bloodwork_view", tier="research", title="HFE bloodwork ladder, synthetic panels",
            modules=VIEW_MODULES, applies=_view_applies, compute=_view_compute),
    Adapter(key="iron_cvd.lipid_pathways", tier="research", title="APOB lipid management (lab-decisive)",
            modules=LIPID_MODULES, applies=_lipid_applies, compute=_lipid_compute),
    Adapter(key="iron_cvd.absolute_risk_bridge", tier="research", title="Absolute cardiovascular risk: readiness",
            modules=BRIDGE_MODULES, applies=_cvd_applies, compute=_bridge_compute),
    Adapter(key="iron_cvd.prevent_chain", tier="research", title="Risk percentage to dollar, link by link",
            modules=CHAIN_MODULES, applies=_cvd_applies, compute=_chain_compute),
    Adapter(key="iron_cvd.prevent_chain_evidence", tier="research", title="Why the primary-prevention refusal stands",
            modules=EVIDENCE_MODULES, applies=_evidence_applies, compute=_evidence_compute),
)
