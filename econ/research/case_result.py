# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A case result: one structured finding, run through the production engine and
reported with the figures a payer or grant reviewer asks for.

THIS ADDS NO ECONOMIC LOGIC. Every figure below is the engine's own or a
direct restatement of it:

  * the decision row (incremental QALYs, incremental cost, net monetary
    benefit, evidence status) comes from the path the pipeline takes:
    clinical-variant screen -> carrier candidate -> `modeled_total.build`;
  * the ICER is `engine.CEAResult` applied to that row's two terms, with its
    dominance rule, so a ratio is never printed in a quadrant where it means
    nothing;
  * the payer-timing table is `alport_pathway.cumulative_cost_difference`
    restated to the engine's price year and charged the engine's one-time
    counseling visit with the engine's own constants, and its lifetime row is
    reconciled to the engine's row (a mismatch is reported, never hidden);
  * the proteinuria status is a LABEL on a stated fact. The model does not
    branch on it, except that a reported proteinuria makes the value zero by
    construction (below);
  * the five-category parameter table is a presentation taxonomy. It is NOT a
    parameter tier in `econ.params` or `econ.modeled_total`: those treat any
    tier other than "assumption" as sourced (`basis_of`, `status_of`), so a
    category added there would render as VERIFIED. Nothing here is passed to
    them, and the engine's own tiers are untouched.

WHY IT EXISTS. The two documents a partner first saw (a case run and a
payer-timing demonstration) were built by scripts that are not in version
control, and their column labels appear nowhere in the code. A figure a grant
reviewer cannot trace to versioned code is a figure that cannot be checked.
This module is the versioned generator, with the engine commit and a hash of
the inputs and of the result printed on the output.

UNCERTAINTY (`uncertainty_block`). Only what the model itself supports: the two
readings of the trial's hazard ratio (the range ACROSS readings), the value at
the published bounds of the trial's own 95% interval and of the paper's
Bayesian synthesis, the model's own one-way ranges, the break-even hazard ratio
and P(HR < 1) under the trial's interval. Each is the engine's own function in
the engine's own dollars and the base reading must reproduce the headline to
the cent, or the block is withheld. NO PROBABILITY INTERVAL ON THE NET MONETARY
BENEFIT IS REPORTED, because none is established: the age usual care starts
treatment, the shape of the time to proteinuria and the carry-over of the effect
are assumptions with no source distribution, so there is nothing to propagate.
The block says so, and an interval is never inferred from the one-way ranges.

ZERO BY CONSTRUCTION. In this model usual care starts RAAS blockade at the
proteinuria stage (assumed age 15). A patient who is already proteinuric is at
that stage, so starting blockade earlier than usual care has no incremental
value: the value is zero because of how the comparator is defined, not because
an effect was estimated and found small. It is stated as such and no ratio is
printed.

SCOPE. X-linked Alport syndrome (COL4A5), the pathway
`carrier_xl_alport_early_raas`. Per identified carrier: the cost of finding the
variant (test, program) and any value to relatives are NOT in the figures,
and the output says so.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.case_result` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.case_result"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "case_result", _sys.modules[__name__])

import hashlib
import json
import math
import re
import subprocess
from dataclasses import dataclass
from enum import Enum
from pathlib import Path

from econ.pathways.kidney import alport_pathway as _ap
from econ.totals import modeled_total as _mt
from econ.methods.engine import CEAResult
from econ.parameters.params import value as _param_value, price_year as _ep_price_year

ROOT = Path(__file__).resolve().parents[2]
SCHEMA = "case-result-1.1"
PATHWAY_KEY = "carrier_xl_alport_early_raas"
SCOPE_GENE = "COL4A5"

#: The engine's standard threshold (value_of_information.WTP["base"]); a test
#: pins the two to each other so this cannot drift from the pipeline.
DEFAULT_WTP = _param_value("wtp_per_qaly")

SEXES = ("male", "female")
ZYGOSITIES = ("hemizygous", "heterozygous", "homozygous")
PROTEINURIA_STATUSES = ("not_provided", "absent", "microalbuminuria",
                        "proteinuria")
#: Clinical items a record may carry. None is a model input; they are shown so
#: that "not provided" is visible as such rather than silently treated as normal.
CLINICAL_ITEMS = {
    "hematuria": "Hematuria",
    "egfr_creatinine": "eGFR and serum creatinine",
    "blood_pressure": "Blood pressure",
    "hearing": "Hearing",
    "eyes": "Eyes",
}

#: What the engine's variant screen needs and a partner record may not carry.
#: The decision row does not depend on any of them (a test varies each).
_PLACEHOLDER = {"review_stars": 2, "chrom": "X", "pos": 100, "ref": "C",
                "alt": "T"}

#: Horizons shown in the payer-timing table, whole years from identification.
HORIZONS = (1, 3, 5, 10, 20, 30)
CHILDHOOD_END_AGE = 18


class Category(str, Enum):
    PROVIDED = "PROVIDED"
    PUBLISHED = "PUBLISHED"
    PROXY = "PROXY"
    DERIVED = "DERIVED"
    ASSUMPTION = "MODEL ASSUMPTION"
    MISSING = "MISSING · NOT IMPUTED"


# ── the record ──────────────────────────────────────────────────────────────

class RecordError(ValueError):
    """A record the module will not run: reported, never repaired."""


@dataclass(frozen=True)
class CaseRecord:
    """The facts a partner supplied about one patient. Nothing is inferred
    from a missing field."""

    label: str
    gene: str
    sex: str
    age: float
    zygosity: str
    classification: str
    hgvs: str = ""
    review_stars: int | None = None
    clinical_note: str = ""
    current_medications: tuple = ()
    proteinuria_status: str = "not_provided"
    clinical_data: tuple = ()          # ((key, text), ...), keys in CLINICAL_ITEMS
    source: str = ""

    def __post_init__(self):
        def bad(msg):
            raise RecordError(msg)
        if not str(self.label or "").strip():
            bad("label is required (an opaque name; it is never interpreted)")
        if str(self.gene or "").strip().upper() != SCOPE_GENE:
            bad(f"gene {self.gene!r}: this module reports the X-linked Alport "
                f"pathway only ({SCOPE_GENE})")
        if str(self.sex or "").strip().lower() not in SEXES:
            bad(f"sex must be one of {SEXES}, got {self.sex!r}")
        if str(self.zygosity or "").strip().lower() not in ZYGOSITIES:
            bad(f"zygosity must be one of {ZYGOSITIES}, got {self.zygosity!r}")
        try:
            age = float(self.age)
        except (TypeError, ValueError):
            bad(f"age must be a number of years, got {self.age!r}")
        if not math.isfinite(age) or not 0.0 <= age <= 120.0:
            bad(f"age {self.age!r} is not a human age in years")
        if not str(self.classification or "").strip():
            bad("classification is required (as the laboratory reported it)")
        if self.review_stars is not None and int(self.review_stars) not in range(5):
            bad(f"review_stars must be 0 to 4 or absent, got {self.review_stars!r}")
        if self.proteinuria_status not in PROTEINURIA_STATUSES:
            bad(f"proteinuria_status must be one of {PROTEINURIA_STATUSES}, "
                f"got {self.proteinuria_status!r}")
        for k, _v in self.clinical_data:
            if k not in CLINICAL_ITEMS:
                bad(f"clinical_data key {k!r} is not one of {sorted(CLINICAL_ITEMS)}")

    @classmethod
    def from_dict(cls, d: dict) -> CaseRecord:
        if not isinstance(d, dict):
            raise RecordError("a record must be a JSON object")
        known = {"label", "gene", "sex", "age", "zygosity", "classification",
                 "hgvs", "review_stars", "clinical_note", "current_medications",
                 "proteinuria_status", "clinical_data", "source"}
        extra = sorted(set(d) - known)
        if extra:
            # a misspelt field would otherwise be dropped and read as "not provided"
            raise RecordError(f"unknown field(s) {extra}; known fields: {sorted(known)}")
        cd = d.get("clinical_data") or {}
        if not isinstance(cd, dict):
            raise RecordError("clinical_data must be an object of item -> text")
        meds = d.get("current_medications") or ()
        if isinstance(meds, str):
            raise RecordError("current_medications must be a list of names")
        return cls(
            label=str(d.get("label") or ""), gene=str(d.get("gene") or ""),
            sex=str(d.get("sex") or "").strip().lower(),
            age=d.get("age"), zygosity=str(d.get("zygosity") or "").strip().lower(),
            classification=str(d.get("classification") or ""),
            hgvs=str(d.get("hgvs") or ""),
            review_stars=d.get("review_stars"),
            clinical_note=str(d.get("clinical_note") or ""),
            current_medications=tuple(str(m) for m in meds),
            proteinuria_status=str(d.get("proteinuria_status") or "not_provided"),
            clinical_data=tuple(sorted((str(k), str(v)) for k, v in cd.items())),
            source=str(d.get("source") or ""))

    def to_dict(self) -> dict:
        return {"label": self.label, "gene": self.gene.upper(), "sex": self.sex,
                "age": float(self.age), "zygosity": self.zygosity,
                "classification": self.classification, "hgvs": self.hgvs,
                "review_stars": self.review_stars,
                "clinical_note": self.clinical_note,
                "current_medications": list(self.current_medications),
                "proteinuria_status": self.proteinuria_status,
                "clinical_data": dict(self.clinical_data), "source": self.source}


# ── provenance categories for the model's parameters ────────────────────────
#
# One entry per `alport_pathway.PARAMS` key; a test requires the key sets to be
# equal, so a parameter added to the model cannot reach a partner table
# uncategorized. The category is an analyst's judgment of how far a figure
# travels from its source, stated with its reason; it is not derived from the
# model's A-E evidence level (a level-B utility is PROXY here because it is an
# adult time trade-off applied to a child).

_NOT_SUPPLIED = "no value in the supplied record"
ROLE_BASE, ROLE_SCENARIO, ROLE_UNUSED = "Base case", "Scenario only", "Not used"

_PARAM = {
    "median_age_kidney_failure_usual_care": (
        "Median age at kidney failure, usual care", Category.PROXY, ROLE_BASE,
        "a registry cohort of mixed genotypes and both sexes, not X-linked "
        "males alone"),
    "weibull_shape": (
        "Weibull shape, age at kidney failure", Category.ASSUMPTION, ROLE_BASE,
        "no source reports it"),
    "weibull_shape_progression": (
        "Weibull shape, time to proteinuria progression", Category.ASSUMPTION,
        ROLE_BASE, "no source reports it; it turns the hazard ratio into a delay"),
    "age_usual_care_start": (
        "Age at which usual care starts blockade (proteinuria stage)",
        Category.ASSUMPTION, ROLE_BASE, "not sourced for X-linked males"),
    "time_shift_years": (
        "Observed delay in dialysis, earlier vs later or no therapy",
        Category.PUBLISHED, ROLE_UNUSED,
        "documentation only: the comparator includes untreated patients"),
    "hazard_ratio_base": (
        "Hazard ratio, earlier blockade, albuminuria progression",
        Category.PUBLISHED, ROLE_BASE,
        "a trial hazard ratio for progression to the next albuminuria stage; "
        "carrying it to kidney failure is a model assumption (a surrogate "
        "transfer) that no source measures"),
    "hazard_ratio_high_benefit": (
        "Hazard ratio, blockade vs none, kidney failure (meta-analysis)",
        Category.PUBLISHED, ROLE_SCENARIO,
        "shown as a scenario only, never in the base case"),
    "share_transplanted": (
        "Share of kidney failure managed by transplant", Category.ASSUMPTION,
        ROLE_BASE, "no Alport-specific US share was found"),
    "cost_dialysis_year": (
        "In-center hemodialysis cost", Category.PUBLISHED, ROLE_BASE, ""),
    "cost_transplant_year": (
        "Kidney transplant cost", Category.PUBLISHED, ROLE_BASE, ""),
    "cost_pre_failure_year": (
        "Pre-failure CKD cost", Category.PROXY, ROLE_BASE,
        "an all-CKD Medicare fee-for-service average for age 66 and older, "
        "applied to a child"),
    "cost_ramipril_year": (
        "Ramipril 5 mg daily", Category.PUBLISHED, ROLE_BASE,
        "pharmacy acquisition cost, a later price year than the rest of the "
        "model's costs and entered without restatement"),
    "cost_monitoring_year": (
        "Monitoring of earlier treatment", Category.ASSUMPTION, ROLE_BASE,
        "omitted because no source was found, which raises the value"),
    "utility_pre_failure": (
        "Utility before kidney failure", Category.PROXY, ROLE_BASE,
        "adult CKD stage 3 to 5 time trade-off, not child- or Alport-specific"),
    "utility_dialysis": (
        "Utility on dialysis", Category.PROXY, ROLE_BASE,
        "adult time trade-off"),
    "utility_transplant": (
        "Utility with a transplant", Category.PROXY, ROLE_BASE,
        "adult time trade-off"),
    "mortality_dialysis_year": (
        "Mortality on dialysis", Category.PROXY, ROLE_BASE,
        "ages 18 to 44, applied at all ages"),
    "mortality_transplant_year": (
        "Mortality with a transplant", Category.PROXY, ROLE_BASE,
        "all ages; an 18-to-44 figure was not found"),
    "discount_rate": (
        "Discount rate", Category.ASSUMPTION, ROLE_BASE,
        "the engine standard, applied to costs and QALYs"),
}


def parameter_categories() -> dict:
    """{parameter key: (label, category, role, reason)}, for tests and renderers."""
    return dict(_PARAM)


# ── formatting of model values ──────────────────────────────────────────────

def _num(x: float) -> str:
    x = float(x)
    if abs(x) >= 1000:
        return f"{x:,.0f}"
    if abs(x) >= 1:
        return f"{x:g}"
    return f"{x:.4g}"


def _param_value(p, x: float) -> str:
    """One value of a model parameter in the units a reader expects."""
    u = p.units
    m = re.match(r"^USD/yr(?: \((.*)\))?$", u)
    if m:
        year = f" ({m.group(1)} dollars)" if m.group(1) else ""
        return f"${_num(x)} a year{year}"
    if u == "per person-year":
        return f"{x * 1000:.1f} per 1,000 a year"
    if u == "per year":
        return f"{x * 100:g}% a year"
    if u == "years":
        return f"{_num(x)} years"
    if u == "QALY weight":
        return f"{x:.2f}"
    return _num(x)


def _param_text(p) -> str:
    """"40 years (range 33 to 47)": the unit is stated once, on the value."""
    base = _param_value(p, p.value)
    if p.low is None or p.high is None:
        return base
    lo_head, _, lo_tail = _param_value(p, p.low).partition(" ")
    hi_head, _, hi_tail = _param_value(p, p.high).partition(" ")
    if lo_tail == hi_tail == base.partition(" ")[2]:
        return f"{base} (range {lo_head} to {hi_head})"
    return f"{base} (range {_param_value(p, p.low)} to {_param_value(p, p.high)})"


# ── engine access ───────────────────────────────────────────────────────────

def _carrier_value():
    for c in _mt.CARRIER_VALUES:
        if c.key == PATHWAY_KEY:
            return c
    raise RuntimeError(f"{PATHWAY_KEY} is not registered in modeled_total")


def _engine_identity() -> dict:
    """The commit and working-tree state, so a render is reproducible or says
    it is not (as tools/run_pilot does)."""
    def git(*args) -> str:
        try:
            return subprocess.run(("git", *args), capture_output=True, text=True,
                                  timeout=5, cwd=ROOT).stdout.strip()
        except (OSError, subprocess.SubprocessError, UnicodeDecodeError):
            return ""
    # An installed copy states the commit it was built from (core/build_stamp.py), not a repository the install sits in; a
    # checkout (`installed_build()` is {}) asks git, as before.
    from core.build_stamp import installed_build
    built = installed_build()
    commit = (str(built["commit"]) if built else git("rev-parse", "--short", "HEAD")) or "unknown"
    dirty = bool(built.get("dirty")) if built else bool(git("status", "--porcelain"))
    return {"commit": commit,
            "working_tree": "modified" if dirty else "clean",
            "reproducible": commit != "unknown" and not dirty,
            "note": ("" if commit != "unknown" and not dirty else
                     "produced from a modified or unversioned working tree, so "
                     "the exact code behind these figures is not recoverable "
                     "from the commit above")}


def _engine_run(record: CaseRecord, wtp: float):
    """(modeled-total output, the pathway's decision row or None). The same
    chain the pipeline runs for an X-linked hit."""
    from econ.voi import value_of_information as voi
    from risk import clinical_variants as cv
    stars = (_PLACEHOLDER["review_stars"] if record.review_stars is None
             else int(record.review_stars))
    cls = record.classification.strip()
    finding = {"chrom": _PLACEHOLDER["chrom"], "pos": _PLACEHOLDER["pos"],
               "ref": _PLACEHOLDER["ref"], "alt": _PLACEHOLDER["alt"],
               "gene": SCOPE_GENE, "condition": "Alport syndrome",
               "sig": cls, "significance": cls, "stars": stars, "vc": "snv",
               "is_vus": 1 if re.search(r"uncertain|vus", cls, re.I) else 0,
               "zygosity": record.zygosity, "allele_fraction": None, "depth": None}
    screen = cv._classify([finding], 1, record.sex)
    screen["available"] = True
    candidates = voi._xlinked_candidates(screen)
    out = _mt.build(disease_rows=[], fwe_rows=[], pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=wtp, test_cost=0.0,
                    alt_wtp=None, sex=record.sex, age=float(record.age),
                    carrier_candidates=candidates,
                    current_drugs=list(record.current_medications))
    rows = [d for d in out.get("decisions") or () if d.get("decision") == PATHWAY_KEY]
    reading = candidates[0].get("xl_state") if candidates else None
    return out, (rows[0] if rows else None), reading


def _engine_reason(out: dict, record: CaseRecord) -> tuple[str, str]:
    """The engine's own reason a row was not produced, verbatim."""
    for e in out.get("excluded") or ():
        if SCOPE_GENE in (e.get("genes") or ()) or SCOPE_GENE in str(e.get("label", "")):
            return str(e.get("reason") or ""), str(e.get("code") or "ENGINE_EXCLUSION")
    return (f"The engine produced no value for this call. It values a pathogenic "
            f"or likely pathogenic {SCOPE_GENE} call in a male carrier; the "
            f"reported classification was {record.classification!r}.",
            "NO_CANDIDATE")


# ── the ICER ────────────────────────────────────────────────────────────────

def _quadrant(dc: float, dq: float) -> str:
    if abs(dq) < 1e-9:
        return "NO_QALY_DIFFERENCE"
    if dq > 0 and dc <= 0:
        return "DOMINANT"
    if dq < 0 and dc >= 0:
        return "DOMINATED"
    return "COST_PER_QALY_GAINED" if dq > 0 else "SAVING_PER_QALY_LOST"


_QUADRANT_TEXT = {
    "NO_QALY_DIFFERENCE": "Not defined: there is no difference in QALYs, so a cost per QALY has no meaning.",
    "DOMINANT": "Dominant: more health at no greater cost, so no ratio is reported.",
    "DOMINATED": "Dominated: less health at no lower cost, so no ratio is reported.",
    "COST_PER_QALY_GAINED": "Incremental cost divided by incremental QALYs: the extra cost of each QALY gained.",
    "SAVING_PER_QALY_LOST": "Less cost and fewer QALYs: the ratio is the saving per QALY lost, not a cost per QALY gained.",
}


def icer_block(dc: float, dq: float, nmb: float, wtp: float) -> dict:
    """The ICER beside the NMB, by the engine's own `CEAResult` rule."""
    cea = CEAResult("earlier identification and RAAS blockade vs usual care",
                    inc_cost=float(dc), inc_qaly=float(dq), wtp=float(wtp))
    quad = _quadrant(dc, dq)
    ratio = cea.icer if quad in ("COST_PER_QALY_GAINED", "SAVING_PER_QALY_LOST") else None
    return {"incremental_cost_2019": float(dc), "incremental_qaly": float(dq),
            "wtp": float(wtp), "nmb": float(nmb), "icer": ratio,
            "quadrant": quad, "meaning": _QUADRANT_TEXT[quad],
            "verdict": cea.verdict,
            "scope_note": ("Per identified carrier. The cost of finding the "
                           "variant (the laboratory test, a screening program) "
                           "and any value to relatives are not in it; a "
                           "program-level ratio must add them."),
            "same_evidence_as_nmb": ("The ratio carries the same research-tier "
                                     "evidence status as the net monetary benefit.")}


# ── the payer-timing table ──────────────────────────────────────────────────

def _cum(age: float, end_age: int, **kw) -> float:
    """Cumulative cost difference from `age` to whole age `end_age`, read
    between whole-year cohorts at a fractional age as the engine reads its rows."""
    if age == int(age):
        return _ap.cumulative_cost_difference(age, int(end_age - age), **kw)
    lo, w = int(age), age - int(age)
    a0 = _ap.cumulative_cost_difference(lo, end_age - lo, **kw)
    b0 = _ap.cumulative_cost_difference(lo + 1, end_age - lo - 1, **kw)
    return a0 + w * (b0 - a0)


def payer_timing(age: float, cv=None) -> dict:
    """Cumulative health-care spending difference, earlier identification and
    blockade minus usual care, by horizon, on two conventions beside each
    other: the 3% present value the net monetary benefit uses, and the same
    annual flows undiscounted in constant dollars of the engine's price year
    (a budget-year view; the `_2019` key suffix is an old name: the values are
    in `params.price_year()` dollars).
    Both include the one-time counseling visit of a returned finding."""
    cv = cv or _carrier_value()
    factor = _mt.price_factor(cv.cost_year)
    share = cv.uptake[0] if cv.uptake else 1.0
    counsel = (_mt._BENNETTE_COUNSEL * _mt.price_factor(2013)
               if cv.charges_disclosure else 0.0)

    def restated_cost(x):
        return share * x * factor + counsel

    # A whole-year age whose years to 18 equal a standard horizon shares that
    # row ("10 years (to age 18)") rather than printing the same figure twice.
    child_h = (CHILDHOOD_END_AGE - int(age)
               if age < CHILDHOOD_END_AGE and age == int(age) else None)
    rows = []
    for h in HORIZONS:
        rows.append({"label": f"{h} year" + ("s" if h != 1 else "")
                              + (" (to age 18)" if h == child_h else ""),
                     "end_age": float(age) + h,
                     "discounted_2019": restated_cost(_ap.cumulative_cost_difference(age, h)),
                     "undiscounted_2019": restated_cost(_ap.cumulative_cost_difference(
                         age, h, discounted=False))})
    if age < CHILDHOOD_END_AGE and child_h not in HORIZONS:
        rows.append({"label": "to age 18 (end of childhood)",
                     "end_age": float(CHILDHOOD_END_AGE),
                     "discounted_2019": restated_cost(_cum(age, CHILDHOOD_END_AGE)),
                     "undiscounted_2019": restated_cost(_cum(age, CHILDHOOD_END_AGE,
                                                     discounted=False))})
    rows.sort(key=lambda r: r["end_age"])
    rows.append({"label": "lifetime (to age 100)", "end_age": 100.0,
                 "discounted_2019": restated_cost(_ap.cumulative_cost_difference(age, None)),
                 "undiscounted_2019": restated_cost(_ap.cumulative_cost_difference(
                     age, None, discounted=False))})
    return {
        "unit": f"{_ep_price_year()} US dollars (the engine's price year), not current-year dollars",
        "sign": "Positive means more spending with earlier identification and blockade than with usual care.",
        "convention": {
            "discounted": ("Present value at 3% a year, mid-year, to the age at "
                           "identification: the same discounting the net monetary "
                           "benefit uses. It is not a sum of dollars paid."),
            "undiscounted": ("The same annual flows summed without discounting, in "
                             f"constant {_ep_price_year()} dollars (no inflation projected): the "
                             "budget-year view."),
            "common": ("Both include the one-time post-test counseling and "
                       "variant-review visit in year 0."),
        },
        "costs_basis": ("Costs are US Medicare fee-for-service averages and "
                        "pharmacy acquisition prices, not a state Medicaid or "
                        "commercial schedule."),
        "not_a_saving": ("These are modeled health-care spending differences, not "
                         "savings and not a payer guarantee."),
        "rows": rows,
        "pattern": {"discounted": _pattern(rows, "discounted_2019"),
                    "undiscounted": _pattern(rows, "undiscounted_2019")},
    }


def _pattern(rows: list, key: str) -> str:
    """The sign pattern across horizons, stated from the data and nothing more."""
    runs: list[tuple[str, list[str]]] = []
    for r in rows:
        v = r[key]
        s = "more" if v > 0.5 else ("less" if v < -0.5 else "about the same")
        if runs and runs[-1][0] == s:
            runs[-1][1].append(r["label"])
        else:
            runs.append((s, [r["label"]]))

    def span(labels: list[str]) -> str:
        life = labels[-1].startswith("lifetime")
        last = "the lifetime" if life else labels[-1]
        if len(labels) == 1:
            return "over the lifetime" if life else f"at {labels[0]}"
        return f"from {labels[0]} through {last}"

    parts = [f"{s} spending{' than usual care' if i == 0 else ''} {span(labels)}"
             for i, (s, labels) in enumerate(runs)]
    return "; ".join(parts).capitalize() + "."


# ── what the model supports about uncertainty ───────────────────────────────

#: The hazard ratios the model's own methods table reports beside the base:
#: the bounds of the randomized trial's 95% interval and of the paper's
#: Bayesian synthesis, and no effect.
_HR_READINGS = (
    ("RCT hazard ratio, lower 95% bound", _ap.RCT_HR[1]),
    ("Bayesian synthesis, lower 95% bound", _ap.BAYES_HR[1]),
    ("No effect", 1.0),
    ("Bayesian synthesis, upper 95% bound (harm)", _ap.BAYES_HR[2]),
    ("RCT hazard ratio, upper 95% bound (harm)", _ap.RCT_HR[2]),
)

#: Sensitivity rows the model itself marks as scenario-only or illustrative and
#: unsourced are never carried into a range.
_NOT_A_RANGE = ("[scenario only", "[illustrative", "meta-analysis HR")


def _break_even_hr(at):
    """The hazard ratio at which the engine-dollar NMB is zero, bisected like
    `alport_pathway.threshold_hr` but in the engine's dollars (the counseling
    charge moves the root); None if the sign does not change over (0.05, 3)."""
    lo, hi = 0.05, 3.0
    if at(hr=lo) < 0 or at(hr=hi) > 0:
        return None
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if at(hr=mid) > 0 else (lo, mid)
    return round((lo + hi) / 2, 4)


def uncertainty_block(record: CaseRecord, headline: dict, *, wtp: float,
                      cv=None) -> dict:
    """What the model supports about how uncertain the headline is, and the
    list of what it does not establish. A range ACROSS READINGS and one-way
    sensitivity ranges are reported as exactly that. No probability interval on
    the net monetary benefit is reported or inferred (module docstring)."""
    cv = cv or _carrier_value()
    age = float(record.age)

    def at(**kw) -> float:
        """The NMB of a reading, in the engine's dollars, by the engine's own
        function (`modeled_total._carrier_value`)."""
        q, c = _ap.value_per_identified(age, **kw)
        return float(_mt._carrier_value(cv, (age, q, c), wtp)[0])

    base = at()
    drift = abs(base - float(headline["nmb"]))
    if drift > 0.01:
        return {"available": False,
                "reason": (f"the base reading restated in the engine's dollars "
                           f"({base:,.2f}) does not reproduce the headline "
                           f"({float(headline['nmb']):,.2f}) to the cent, so no "
                           "range is reported rather than one on a different "
                           "calculation"),
                "not_established": []}
    window = at(structure="window")
    bounds = [{"label": lab, "hazard_ratio": hr, "nmb": at(hr=hr)}
              for lab, hr in _HR_READINGS]
    be = _break_even_hr(at)
    one_way = []
    for r in _ap.sensitivity(age, wtp):
        if r["case"].startswith(_NOT_A_RANGE):
            continue
        one_way.append({"case": r["case"],
                        "nmb": float(_mt._carrier_value(
                            cv, (age, r["qaly"], r["cost"]), wtp)[0])})
    trial_lo, trial_hi = min(b["nmb"] for b in bounds), max(b["nmb"] for b in bounds)
    span = trial_lo < 0 < trial_hi
    p_rct = _ap.prob_benefit(_ap.RCT_HR)
    p_bayes = _ap.prob_benefit(_ap.BAYES_HR)
    return {
        "available": True,
        "age": age, "wtp": float(wtp),
        "units": (f"the engine's dollars ({_ep_price_year()} US dollars, with the one-time "
                  "counseling charge), the same as the headline"),
        "reproduces_headline": {"base_reading": base, "headline": float(headline["nmb"]),
                                "difference": base - float(headline["nmb"])},
        "readings": {
            "base_progression": base,
            "lower_bound_no_carry_over": window,
            "text": ("Two readings of the same trial result. The base reads the "
                     "hazard ratio as slowing progression toward proteinuria and "
                     "carries the delay to kidney failure; the lower bound applies "
                     "it only until usual care would start, with no carry-over. The "
                     "model does not choose between them: neither is measured."),
        },
        "trial_interval_one_way": {
            "rows": bounds,
            "lowest": trial_lo, "highest": trial_hi,
            "text": ("The net monetary benefit if the hazard ratio were at the "
                     "published bounds of the trial's 95% interval (0.12 to 2.20) "
                     "or of the paper's Bayesian synthesis (0.19 to 1.39), every "
                     "other input at its base value. A one-way sensitivity "
                     "analysis. It is not a confidence or credible interval on "
                     "the net monetary benefit."),
        },
        "break_even_hazard_ratio": {
            "value": be,
            "model_dollars_value": _ap.threshold_hr(age, wtp),
            "text": ("The hazard ratio at which the net monetary benefit is zero, in "
                     "the engine's dollars. The pathway's methods document gives the "
                     "same root in the model's own dollars, before the engine's "
                     "counseling charge, which is why the two differ slightly. Both "
                     "are close to no effect because the only cost set against an "
                     "earlier start is a drug at about $19 a year and one visit; "
                     "costs the model leaves out would move it.")},
        "p_hazard_ratio_below_1": {
            "trial_interval": p_rct, "bayesian_synthesis": p_bayes,
            "text": ("Under a log-normal fitted to each published interval. A "
                     "statement about the trial's statistical uncertainty on its "
                     "own endpoint (progression to the next albuminuria stage), "
                     "not about the effect on kidney failure.")},
        "sign": {
            "positive_at_base": base > 0,
            "positive_at_lower_bound": window > 0,
            "reverses_within_trial_interval": span,
            "text": (("The value is positive at the base reading and at the "
                      "no-carry-over lower bound. " if base > 0 and window > 0 else
                      "The sign of the value depends on the reading. ")
                     + ("It reverses within the trial's own interval: the "
                        f"break-even hazard ratio is {be:g} and the interval "
                        "spans it." if span and be is not None else
                        "It does not reverse within the trial's interval."))},
        "one_way_sensitivity": {
            "rows": one_way,
            "text": ("Each row varies one input over the range the model states "
                     "for it (a source's interval, or an assumption's stated "
                     "range). The ranges of assumed inputs are ranges tried, "
                     "not probability distributions.")},
        "not_established": [
            ("A probability interval on the net monetary benefit. The age at "
             "which usual care starts treatment, the shape of the time to "
             "proteinuria and the carry-over of the effect to kidney failure are "
             "assumptions with no source distribution, so there is nothing to "
             "propagate, and the trial's interval is conditional on them. The "
             "ranges above are sensitivity analyses and are never combined into "
             "an interval."),
            ("That earlier blockade changes the timing of kidney failure at all: "
             "the trial measured progression to the next albuminuria stage in 22 "
             "children, not kidney failure, and its result was not statistically "
             "significant."),
        ],
    }


# ── the proteinuria label ───────────────────────────────────────────────────

def proteinuria_block(record: CaseRecord) -> dict:
    t = _ap.PARAMS["age_usual_care_start"].value
    st = record.proteinuria_status
    if st == "not_provided":
        title = "Proteinuria status: not provided"
        age = float(record.age)
        if age < t:
            text = (f"Proteinuria status was not supplied, so the model does not use "
                    f"it. It treats the patient as pre-proteinuric because the "
                    f"patient's age ({age:g}) is below {t:g}, the age at which the "
                    f"model assumes usual care starts RAAS blockade: an assumption "
                    f"about usual care, not an observation about this patient. If "
                    f"the patient is already proteinuric, usual care would already "
                    f"be treating, and the value of an earlier start is zero by "
                    f"construction.")
        else:
            text = (f"Proteinuria status was not supplied, so the model does not use "
                    f"it. The patient's age ({age:g}) is at or past {t:g}, the age "
                    f"at which the model assumes usual care starts RAAS blockade (an "
                    f"assumption about usual care, not an observation about this "
                    f"patient), so it does not value an earlier start and computes "
                    f"no value. It does not infer that the patient is or is not "
                    f"proteinuric. If the patient is already proteinuric, usual care "
                    f"would already be treating, and the value of an earlier start "
                    f"is zero by construction.")
        effect = "none"
    elif st == "absent":
        title = "Proteinuria status: reported absent"
        text = (f"Reported absent. The model does not branch on this: it still "
                f"assumes usual care starts blockade at age {t:g}, so the figures "
                f"are the same as when the status is not provided.")
        effect = "none"
    elif st == "microalbuminuria":
        title = "Proteinuria status: microalbuminuria reported"
        text = ("Microalbuminuria reported. This is the pre-proteinuric stage the "
                "earlier-blockade pathway starts from. The model does not branch "
                "on this status: the figures are the same as when it is not "
                "provided.")
        effect = "none"
    else:
        title = "Proteinuria status: proteinuria reported"
        text = (f"Proteinuria reported. In this model usual care starts RAAS "
                f"blockade at the proteinuria stage (assumed age {t:g}), so a "
                f"patient already at that stage is treated under both strategies "
                f"and an earlier start has no incremental value. The value is "
                f"zero by construction, not by estimate, and no ratio is defined. "
                f"This is a label on the stated status, not a modeled stage.")
        effect = "zero_by_construction"
    return {"status": st, "title": title, "text": text, "effect": effect}


# ── the parameter table ─────────────────────────────────────────────────────

def _row(group, label, value, category, role, source, note="") -> dict:
    return {"group": group, "label": label, "value": value,
            "category": category.value, "role": role, "source": source,
            "note": note}


def parameter_rows(record: CaseRecord, *, engine_reading: str | None,
                   delay_years: float | None, cv=None) -> list[dict]:
    cv = cv or _carrier_value()
    rows: list[dict] = []
    G1, G2, G3 = "Patient facts", "Model inputs and assumptions", "Derived"
    src = record.source or "supplied record"

    reading = f" (the engine read this as {engine_reading.replace('_', ' ')})" if engine_reading else ""
    rows.append(_row(G1, "Sex; zygosity", f"{record.sex}; {record.zygosity}{reading}",
                     Category.PROVIDED, "Model input", src))
    rows.append(_row(G1, "Age at screening", f"{_num(record.age)} years",
                     Category.PROVIDED, "Model input", src))
    finding = f"{SCOPE_GENE} {record.hgvs}".strip() + f"; {record.classification}"
    rows.append(_row(G1, "Finding", finding, Category.PROVIDED,
                     "Gene and classification are model inputs; the variant "
                     "itself is not used (severity is pooled)", src))
    if record.clinical_note:
        rows.append(_row(G1, "Clinical state at screening", record.clinical_note,
                         Category.PROVIDED, "Recorded, not a model input", src))
    meds = ", ".join(record.current_medications) or "none reported"
    rows.append(_row(G1, "Current medications", meds, Category.PROVIDED,
                     "Model input (an ACE inhibitor or ARB at intake refuses the row)", src))
    if record.proteinuria_status == "not_provided":
        rows.append(_row(G1, "Proteinuria status", "not provided", Category.MISSING,
                         "Label and zero-by-construction rule only", _NOT_SUPPLIED,
                         "genuinely absent, not normal"))
    else:
        rows.append(_row(G1, "Proteinuria status",
                         record.proteinuria_status.replace("_", " "),
                         Category.PROVIDED,
                         "Label and zero-by-construction rule only", src))
    provided = dict(record.clinical_data)
    for key, name in CLINICAL_ITEMS.items():
        if key in provided:
            rows.append(_row(G1, name, provided[key], Category.PROVIDED,
                             "Recorded, not a model input", src))
        else:
            rows.append(_row(G1, name, "not provided", Category.MISSING,
                             "Not an input to this pathway", _NOT_SUPPLIED,
                             "genuinely absent, not normal"))

    for key, p in _ap.PARAMS.items():
        label, cat, role, why = _PARAM[key]
        rows.append(_row(G2, label, _param_text(p), cat, role, p.source, why))
    counsel = _mt._BENNETTE_COUNSEL
    rows.append(_row(G2, "Counseling and variant review, once",
                     f"${_num(counsel)} (2013 dollars)", Category.PROXY,
                     "Base case, charged once at identification",
                     "Bennette 2015 Table 1, PMID 25394171",
                     "priced for a different testing setting"))
    rows.append(_row(G2, "Mortality before kidney failure",
                     "US male, by age, 2015 period life table", Category.PROXY,
                     ROLE_BASE,
                     "Human Mortality Database, USA 2015, as vendored from a DARTH "
                     "tutorial repository (secondary provenance)",
                     "general-population mortality"))
    rows.append(_row(G2, "Uptake and persistence of ramipril",
                     "full (every family starts and keeps up daily treatment)",
                     Category.ASSUMPTION, ROLE_BASE, "not supplied; not sourced"))
    rows.append(_row(G2, "Carry-over of the effect to kidney failure",
                     "full (progression reading); none (lower bound)",
                     Category.ASSUMPTION, ROLE_BASE, "no source measures it"))
    rows.append(_row(G2, "Model structure",
                     "one pre-failure state, then dialysis or transplant; annual "
                     "cycles to age 100; mid-cycle transitions",
                     Category.ASSUMPTION, ROLE_BASE, "engine model design"))
    rows.append(_row(G2, "Threshold", f"${_num(DEFAULT_WTP)} per QALY",
                     Category.ASSUMPTION, ROLE_BASE, "engine standard"))

    f22, f13 = _mt.price_factor(cv.cost_year), _mt.price_factor(2013)
    f23 = _ap.RESTATE_TO_2022["cost_pre_failure_year"]
    rows.append(_row(G3, "Price restatement factors",
                     f"{cv.cost_year} to {_mt.PRICE_YEAR}: x{f22:.4f}; 2013 to "
                     f"{_mt.PRICE_YEAR}: x{f13:.4f}; 2023 to 2022: x{f23:.4f}",
                     Category.DERIVED, "Applied to costs", _mt._BLS))
    if delay_years is not None:
        rows.append(_row(G3, "Modeled delay in kidney failure",
                         f"{delay_years:.2f} years", Category.DERIVED, "Result",
                         "from the hazard ratio, the shape and the usual-care "
                         "start age: (start age - age) x (HR^(-1/shape) - 1)"))
    rows.append(_row(G3, "QALYs, cost, net monetary benefit and ICER", "see Result",
                     Category.DERIVED, "Result", "engine output"))
    return rows


# ── what was not computed ───────────────────────────────────────────────────

def not_computed_items(record: CaseRecord) -> list[dict]:
    median = _ap.PARAMS["median_age_kidney_failure_usual_care"].value
    return [
        {"item": "Value to relatives (cascade)", "status": "NOT COMPUTED",
         "text": ("No relatives' value is computed for this pathway. The engine "
                  "values relatives only for hereditary breast and ovarian "
                  "cancer and Lynch syndrome, kept outside the individual "
                  "figures by design. For X-linked Alport it has none, and it "
                  "computes no value for a heterozygous woman, so female "
                  "relatives who may carry the variant (a mother, sisters) are "
                  "not valued. A relatives' value would need a family structure, "
                  "the probability each relative carries the variant, uptake of "
                  "testing, and a per-relative value against usual care.")},
        {"item": "Variant-specific progression", "status": "NOT COMPUTED",
         "text": ("The engine pools variant severity: one usual-care natural "
                  f"history (median age at kidney failure {median:g}) from a registry of "
                  "mixed genotypes and both sexes applies to every variant, so "
                  "a missense variant receives the same progression curve as a "
                  "truncating one. The reported variant is not used to set a "
                  "progression band.")},
        {"item": "Cost of finding the variant", "status": "NOT IN THE FIGURES",
         "text": ("The laboratory test that produced the call has already "
                  "happened, so its price is sunk and is not charged: it does not "
                  "change whether acting on this finding is worth it. These "
                  "figures answer whether to act on a finding already in hand, "
                  "not whether finding it was worth the test, which would need "
                  "the cost of testing and the chance that a test finds a "
                  "carrier. A program-level cost or ratio must add the cost of "
                  "testing, counseling beyond the one visit, and program "
                  "delivery.")},
        {"item": "Uptake and adherence", "status": "ASSUMED",
         "text": "Full uptake and persistence of daily ramipril are assumed; none was supplied."},
        {"item": "Extra-renal outcomes", "status": "NOT MODELED",
         "text": "Hearing, eye and other extra-renal manifestations are not modeled."},
    ]


# ── the case ────────────────────────────────────────────────────────────────

def _canonical(obj) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str)


def sha256_of(obj) -> str:
    return hashlib.sha256(_canonical(obj).encode("utf-8")).hexdigest()


def run_case(record: CaseRecord, *, wtp: float = DEFAULT_WTP, identity: dict | None = None) -> dict:
    """Run one record and return the case result as a JSON-able dict.

    `identity`: the engine identity to record (commit, working tree). None, the default, asks git for it (`_engine_identity`,
    a subprocess), as the tools that build case results need; a caller inside a run passes the run's own, so no subprocess
    runs (econ/adapters/research_alport.py). It is recorded beside the hashes and changes neither."""
    cv = _carrier_value()
    prot = proteinuria_block(record)
    t_param = _ap.PARAMS["age_usual_care_start"]
    t, t_lo, t_hi = t_param.value, t_param.low, t_param.high
    result: dict = {
        "schema": SCHEMA,
        "record": record.to_dict(),
        "pathway": {
            "key": PATHWAY_KEY,
            "label": ("X-linked Alport syndrome (COL4A5), male identified before "
                      "kidney failure and not yet treated: RAAS blockade from the "
                      "hematuria or microalbuminuria stage"),
            "comparator": (f"Usual care: RAAS blockade started at the proteinuria "
                           f"stage, assumed at age {t:g} (range {t_lo:g} to {t_hi:g}); "
                           f"both strategies treat from then on."),
            "intervention": ("Ramipril 5 mg daily from identification, at the "
                             "hematuria or microalbuminuria stage."),
            "kind": "a decision model assembled from published components, not a "
                    "published cost-effectiveness result",
        },
        "proteinuria": prot,
        "headline": None, "payer_timing": None, "checks": [],
        "engine_reading": None, "uncertainty": None,
    }
    delay = None
    if prot["effect"] == "zero_by_construction":
        result.update(status="not_computed", code="PROTEINURIA_REPORTED",
                      reason=("A reported proteinuria puts the patient at the stage "
                              "where usual care starts blockade, so an earlier start "
                              "has no incremental value in this model (section 2)."),
                      headline={"nmb": 0.0, "by_construction": True,
                                "incremental_qaly": None,
                                "incremental_cost_2019": None, "icer": None,
                                "wtp": float(wtp)})
    else:
        out, row, reading = _engine_run(record, wtp)
        result["engine_reading"] = reading
        if row is None:
            reason, code = _engine_reason(out, record)
            result.update(status="not_computed", code=code, reason=reason)
        else:
            health = row.get("health") or {}
            if "dqaly" not in health or "dcost_2019" not in health:
                raise RuntimeError("the engine row carries no incremental QALY and "
                                   "cost terms; refusing to report a ratio without them")
            dq, dc, nmb = (float(health["dqaly"]), float(health["dcost_2019"]),
                           float(row["nmb"]))
            delay = _ap.progression_delay(float(record.age),
                                          _ap.PARAMS["hazard_ratio_base"].value)
            pt = payer_timing(float(record.age), cv)
            lifetime = pt["rows"][-1]["discounted_2019"]
            result.update(
                status="computed", code="", reason="",
                headline={"incremental_qaly": dq, "incremental_cost_2019": dc,
                          "nmb": nmb, "wtp": float(wtp),
                          "icer": icer_block(dc, dq, nmb, wtp),
                          "delay_years": delay,
                          "evidence_status": str(row.get("status") or ""),
                          "evidence_tier": ("research tier" if row.get("status") in _mt.RESEARCH
                                            else "evidence-supported"),
                          # None when the additivity guard refused the sum
                          # (`not_summed` says why): never read as $0
                          "evidence_supported_value": out.get("evidence_supported_value"),
                          "evidence_supported_value_not_summed":
                              (out.get("not_summed") or {}).get("evidence_supported_value"),
                          "age_at_identification": float(record.age)},
                payer_timing=pt,
                uncertainty=uncertainty_block(
                    record, {"nmb": nmb}, wtp=wtp, cv=cv),
                checks=[
                    {"name": "NMB equals the threshold times incremental QALYs minus incremental cost",
                     "ok": abs(wtp * dq - dc - nmb) <= 0.1,
                     "detail": f"{wtp:,.0f} x {dq:.6f} - {dc:,.2f} = {wtp * dq - dc:,.2f} against {nmb:,.2f}"},
                    {"name": "Lifetime row of the payer-timing table equals the engine's incremental cost",
                     "ok": abs(lifetime - dc) <= 0.02,
                     "detail": f"{lifetime:,.2f} against {dc:,.2f}"},
                ])
    result["parameters"] = parameter_rows(record, engine_reading=result["engine_reading"],
                                          delay_years=delay, cv=cv)
    result["not_computed"] = not_computed_items(record)
    body = {k: v for k, v in result.items()}
    result["hashes"] = {"inputs_sha256": sha256_of(record.to_dict()),
                        "result_sha256": sha256_of(body)}
    result["engine"] = dict(identity) if identity is not None else _engine_identity()
    return result
