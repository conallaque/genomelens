# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Research-grade status of the pediatric economic models: a computed check, not a share.

THE PROJECT'S REQUEST (2026-10-16): label which models are research grade, by a stated rule. A share of sourced parameters cannot be the
rule: TSC was 83% sourced and still turned on its judgment inputs. So the status asks what the RESULT rests on.

THE RULE (every threshold is a named constant below, so the author can move it):

  1. DRIVERS ARE SOURCED. Rank parameters by the swing in full-cost NMB per carrier across their one-way ranges (the tornado the
     model build writes). Every parameter whose range crosses the sign of the result, and every one of the TOP_DRIVERS largest swings,
     must be sourced: tier `published` or `proxy_published`, or `derived` with a source token (a PMID or a cited web source) and not
     a labeled default. A `derived` figure whose counts are the modeler's (its basis says "labeled default") is an assumption here.
  2. EVERY COST STATES ITS PRICE YEAR, or is recorded as unstated with a reason (`PRICE_YEAR_UNSTATED`).
  3. A PROBABILISTIC SENSITIVITY ANALYSIS EXISTS at the full-cost perspective.
  4. CROSS-VALIDATION AGAINST A PUBLISHED MODEL: the model reproduces, within VALIDATION_TOLERANCE, the output of a published model it
     was NOT built from (cross validity, after Eddy et al., 2012). Reproducing the source a model was built from is verification, not
     this: it shows the code is right, not that the model predicts outcomes it was not fitted to (decision D-031). Agreement with
     OBSERVED outcomes is external validation, which no rule here asks for; the outcome-targets ledger
     (`data/validation/outcome_targets.json`) records those comparisons and moves no grade. Recorded in `VALIDATIONS`, which the ledger
     feeds only from entries marked independent (`research_grade_validations`); none is recorded yet.

  RESEARCH_GRADE              all four
  RESEARCH_GRADE_UNVALIDATED  1-3, no cross-validation against a published model yet (as for every model, none is validated against
                              observed outcomes, so the label never says "validated")
  DEVELOPMENTAL               any of 1-3 fails; the reasons name the parameters

PRICE YEARS: every input with a stated price year is restated to the models' price year (2026 since decision D-038, which extended
the index through 2026; review F17 had flagged the 2025-2026 fee-schedule prices that passed unrestated while it ended at 2024). An
input whose year the index does not cover would be counted and reported as a flag; `cost_factor` refuses such a year, so the count is 0. The discount rate (3%, the US Second Panel's
reference case, Sanders 2016 JAMA, PMID 27623463) is a CONVENTION in every model and is excluded from rule 1 in all 29 alike; the
horizon is not, because a lifetime horizon's length is a modeling choice.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.research_grade` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.research_grade"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "research_grade", _sys.modules[__name__])

import json
import pathlib
import re
from dataclasses import dataclass, field

ROOT = pathlib.Path(__file__).resolve().parents[2]
BUILT = ROOT / "data" / "pediatric_registry" / "economist_models.json"

TOP_DRIVERS = 3
SOURCED_TIERS = frozenset({"published", "proxy_published"})
CONVENTIONS = frozenset({"disc"})
_SOURCE_TOKEN = re.compile(r"PMID|\[web:|data\.cms\.gov|CMS |Medicare|CLFS|MS-DRG|NADAC|GeneReviews", re.I)
_LABELLED_DEFAULT = re.compile(r"labeled default", re.I)
_COST_NAME = re.compile(r"cost|^c_|price|fee", re.I)
VALIDATION_TOLERANCE = 0.10

#: model -> {"source": citation, "what": the quantity, "published": the published figure, "reproduce": "module:function", a function that
#: returns our model's figure for that quantity on the published inputs}. A model counts as cross-validated only when the function
#: reproduces the published figure within VALIDATION_TOLERANCE, so an entry cannot stand in for the check. READ FROM THE OUTCOME-TARGETS
#: LEDGER (A5, 2026-11-23): an entry naming a pediatric model in `research_grade_model`, which must be a cross validity check against a
#: model the model was not built from (A10, 2026-11-23; `outcome_targets.research_grade_validations` refuses any other). None does, so
#: this is empty, as decision D-031 left it: the one reproduction on record, HFE's of de Graaff 2017, reproduces the source HFE was built
#: from, and the comparator ledger finds HFE's own headline does not reproduce it (`validation_comparators.json`, CROSS_CHECK_ONLY).
def _ledger_validations() -> dict[str, dict]:
    from econ.audit.outcome_targets import research_grade_validations
    return research_grade_validations()


VALIDATIONS: dict[str, dict] = _ledger_validations()

#: What each parameter a grade can name is, in words a report reader can follow. A grade names the inputs it rests on (the unsourced
#: drivers and the ones whose range crosses the sign of the result); the raw key means nothing on a report page. A test requires every
#: key a grade names to appear here, so a new model cannot ship an unreadable label. The key stays in the appendix table.
PARAM_NAMES: dict[str, str] = {
    "adherence": "adherence to treatment started after the result",
    "annual_price": "annual drug price",
    "anxiety_qaly_loss": "QALY loss from parental anxiety and labeling",
    "avoidable": "share of vision-loss cases that annual eye exams avert",
    "avoided_cost_share": "share of seizure-related cost due to delayed treatment",
    "bcc_disutility_per_year": "annual utility loss from basal cell carcinoma",
    "bcc_early_effect": "share of basal cell carcinoma burden that early surveillance avoids",
    "c_care_other_year": "annual care cost other than visits",
    "c_counsel": "genetic counseling cost",
    "c_ndi_pv": "lifetime cost of one neurodevelopmental impairment case",
    "c_surv_labs": "annual surveillance lab cost",
    "c_undx_year": "annual cost while undiagnosed",
    "case_fatality": "share of dissections that are fatal",
    "causal_weight": "weight on the observational early-treatment effect",
    "clinic_visit_cost": "clinic visit cost",
    "colonoscopy_cost": "cost of one surveillance colonoscopy",
    "cost_elective": "hospital cost of an elective aortic root repair",
    "cost_emergency": "hospital cost of an emergency aortic dissection repair",
    "counselling_cost": "genetic counseling cost",
    "crc_death_unscreened": "colorectal cancer death risk without screening",
    "crc_treatment_cost": "colorectal cancer treatment cost",
    "d_early": "IQ gain from early treatment",
    "death_preventable_share": "share of cancer deaths that surveillance prevents",
    "dec_severe": "utility loss for severe impairment",
    "diet_support_year": "annual dietary program cost",
    "dissection_prediagnosis": "dissections before diagnosis",
    "drug_cost_year": "annual drug cost",
    "early_start_female": "share of heterozygous females treated early",
    "early_start_male": "share of males started on chronic treatment at birth",
    "echo_cost": "echocardiogram cost",
    "eeg_monitoring_cost": "cost of EEG monitoring",
    "efficacy_share": "share of the seizure-related loss that the early diet averts",
    "elective_mortality": "operative death risk of elective aortic root repair",
    "event_age": "age at the first major event",
    "extra_bev_years": "extra years of bevacizumab",
    "f_fast": "share diagnosed within about 3 weeks under usual care",
    "f_mid": "share diagnosed between 3 weeks and 6 months under usual care",
    "harm_qaly_result_anxiety": "QALY loss from anxiety over a positive result",
    "label_harm": "QALY loss from the diagnostic label",
    "lead_ad": "years of lead time that surveillance gives",
    "manifest_fraction": "share of carriers who develop the disease",
    "median_days_expert_care": "median days to expert care under usual care",
    "mri_cost_sedated": "cost of a sedated MRI",
    "n_colonoscopies": "number of surveillance colonoscopies",
    "other_benefit": "QALY gain from other earlier checks",
    "p_act": "share of infants whose care the result actually changes",
    "p_confirm": "share of reported calls confirmed by parental testing",
    "p_death_pre_dx": "probability of death before diagnosis",
    "p_nc": "share of carriers who develop the neonatal form",
    "p_onset_after_return": "share presenting after the result is returned",
    "p_overtreat": "share of children treated who never needed it",
    "p_poor_eye": "share of detached eyes with poor final vision",
    "p_present": "share of carriers who present in childhood",
    "p_rd": "share of carriers with retinal detachment",
    "p_rv_crisis": "probability that a rotavirus vaccine triggers a crisis",
    "p_subtotal_avoided": "share of infants spared a subtotal pancreatectomy",
    "p_usual_gt": "share diagnosed by genetic testing under usual care",
    "p_vloss_opg": "share of optic pathway gliomas that cause vision loss",
    "pen": "share of carriers who manifest the disease",
    "pen_adult": "probability that disease first arises in adulthood",
    "penetrance": "penetrance",
    "post_dissection_decrement": "annual utility loss after a dissection",
    "preventable_share": "share of deaths that early diagnosis prevents",
    "qaly_loss_per_enucleation": "QALY loss per enucleated eye",
    "qaly_per_dre_avoided": "QALYs per drug-resistant epilepsy avoided",
    "qaly_per_sds": "QALYs per standard deviation of adult height",
    "qaly_per_year_earlier": "QALY gain per year of earlier treatment",
    "rd_ndi": "risk difference in neurodevelopmental impairment",
    "residual_dissection": "residual dissection risk after standard care",
    "rrr": "relative risk reduction from prophylactic laser",
    "screening_qaly_harm": "one-off QALY harm from the carrier label and parental anxiety",
    "sev_share": "severe share of impairment",
    "share_attributable": "share of the height gap due to treatment timing",
    "share_classic_polyposis": "share of carriers with classic polyposis",
    "share_known_family": "share of carriers born to a known affected parent",
    "share_not_otherwise_known": "share of families not otherwise identified",
    "share_prevented": "share of the survival gap that early care closes",
    "share_recoverable_early_mgmt": "share of the utility loss that early management recovers",
    "start_age": "age at which treatment starts",
    "surveillance_cost": "surveillance cost",
    "surveillance_cost_year": "annual surveillance cost",
    "treat_disutil": "annual utility loss from daily treatment",
    "trial_weight": "weight on the trial effect estimate",
    "u_diet": "annual utility loss from the diet",
    "usual_dx_age": "age at diagnosis under usual care",
    "utility_baseline": "baseline quality of life (utility)",
    "utility_gain_per_year": "annual utility gain from earlier treatment",
    "vigabatrin_cost": "preventive vigabatrin cost",
    "visits_per_year": "visits per year",
    "w_causal": "share of the observed association treated as causal",
    "w_kasai": "weight on the effect of early Kasai surgery",
    "w_uk": "weight on the UK utility valuation set",
    "w_vf": "weight on the visual-field preservation scenario",
    "years_earlier": "years by which the result brings treatment forward",
    "yield_ptch1": "yield of PTCH1 carriers at birth",
    "yield_sufu": "yield of SUFU carriers at birth",
    "zinc_cost_year": "annual zinc cost",
}


RESEARCH_GRADE = "RESEARCH_GRADE"
UNVALIDATED = "RESEARCH_GRADE_UNVALIDATED"
DEVELOPMENTAL = "DEVELOPMENTAL"


def is_sourced(p: dict) -> bool:
    tier = p.get("tier")
    if tier in SOURCED_TIERS:
        return True
    if tier == "derived":
        basis = str(p.get("basis", ""))
        return bool(_SOURCE_TOKEN.search(basis)) and not _LABELLED_DEFAULT.search(basis)
    return False


@dataclass
class Grade:
    model: str
    level: str
    drivers: list[str]
    unsourced_drivers: list[str]
    sign_crossing: list[str]
    missing_price_year: list[str]
    unrestated_2025_2026: int
    psa: bool
    validated: bool          # rule 4 holds: cross-validated against a published model it was not built from, never externally validated
    reasons: list[str] = field(default_factory=list)
    rank: int = 0                                          # the registry condition's original_rank, which links a row to its model
    formulas: str = ""                                       # where the model's formulas are, module::function, for a reviewer
    names: dict[str, str] = field(default_factory=dict)    # plain-language name of each unsourced driver and sign-crossing input


def validation_gap(model: str) -> float | None:
    """The relative gap between our reproduction and the published figure, or None when no validation is recorded."""
    v = VALIDATIONS.get(model)
    if v is None:
        return None
    import importlib
    module, name = v["reproduce"].split(":")
    reproduced = getattr(importlib.import_module(module), name)()
    return abs(reproduced - v["published"]) / abs(v["published"])


def _built() -> dict:
    return json.loads(BUILT.read_text(encoding="utf-8"))


def _index_covers(year: int) -> bool:
    """True when the models' price index restates `year` (`cost_factor` raises for a year it does not cover)."""
    from econ.research import pediatric_models as PM
    try:
        PM.cost_factor(year)
    except ValueError:
        return False
    return True


def grade(model: str, built: dict | None = None) -> Grade:
    from econ.research import pediatric_models as PM
    built = built or _built()
    _fn, base, _rank = PM.MODELS[model]
    out = built[model]
    tornado = [t for t in out["one_way"] if t["parameter"] not in CONVENTIONS]
    swing = sorted(tornado, key=lambda t: -abs(t["nmb_at_high"] - t["nmb_at_low"]))
    top = [t["parameter"] for t in swing[:TOP_DRIVERS]]
    crossing = [t["parameter"] for t in tornado if (t["nmb_at_low"] > 0) != (t["nmb_at_high"] > 0)]
    drivers = list(dict.fromkeys(top + crossing))
    unsourced = [k for k in drivers if not is_sourced(base[k])]
    unstated = set(PM.PRICE_YEAR_UNSTATED.get(model, ()))
    missing = [k for k, p in base.items() if _COST_NAME.search(k) and isinstance(p["value"], (int, float))
               and abs(p["value"]) >= 20 and "price_year" not in p and k not in unstated]
    # inputs at a price the index cannot restate to COST_YEAR (the field keeps its name: until decision D-038 the index ended at 2024
    # and the 2025-2026 fee-schedule prices passed unrestated); a covered year is restated by `restate`, so this is 0 unless a
    # price year outside the index is ever stamped, which `cost_factor` refuses
    unrestated = sum(1 for p in base.values() if p.get("price_year") is not None and not _index_covers(p["price_year"]))
    psa = bool(out.get("psa_full_cost"))
    gap = validation_gap(model)
    validated = gap is not None and gap <= VALIDATION_TOLERANCE
    reasons = []
    if gap is not None and not validated:
        reasons.append(f"recorded validation misses by {gap:.0%}, beyond the {VALIDATION_TOLERANCE:.0%} tolerance")
    if unsourced:
        reasons.append("unsourced drivers: " + ", ".join(unsourced))
    if missing:
        reasons.append("costs with no price year: " + ", ".join(missing))
    if not psa:
        reasons.append("no full-cost PSA")
    level = DEVELOPMENTAL if reasons else (RESEARCH_GRADE if validated else UNVALIDATED)
    if level == UNVALIDATED:
        reasons.append("no cross-validation against a published model it was not built from yet")
    named = list(dict.fromkeys(unsourced + crossing))
    return Grade(model, level, drivers, unsourced, crossing, missing, unrestated, psa, validated, reasons, rank=int(_rank),
                 names={k: PARAM_NAMES.get(k, k) for k in named}, formulas=f"{_fn.__module__}::{_fn.__name__}")


def grades() -> dict[str, Grade]:
    from econ.research import pediatric_models as PM
    built = _built()
    return {m: grade(m, built) for m in PM.MODELS}


def summary() -> dict:
    g = grades()
    levels = {lv: sorted(m for m, x in g.items() if x.level == lv) for lv in (RESEARCH_GRADE, UNVALIDATED, DEVELOPMENTAL)}
    return {"counts": {k: len(v) for k, v in levels.items()}, "models": levels,
            "unrestated_2025_2026_params": sum(x.unrestated_2025_2026 for x in g.values()),
            "rule": {"top_drivers": TOP_DRIVERS, "conventions_excluded": sorted(CONVENTIONS)}}


if __name__ == "__main__":
    import sys
    for m, x in sorted(grades().items(), key=lambda kv: (kv[1].level, kv[0])):
        print(f"{x.level:28s} {m:18s} {'; '.join(x.reasons)}")
    print(json.dumps(summary()["counts"]), file=sys.stderr)
