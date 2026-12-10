# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Derive data/pediatric_registry/age_rules.json: for each of the 58 modeled pediatric rows, the age to which its value stands.

    python3 -m tools.build_pediatric_age_rules [--check]

The registry values are per carrier identified at BIRTH (`source_ages` {0}); the engine priced them unchanged for any child to 18 (final audit
R2 F1). Nothing here changes a registry parameter. Each rule is read from the row's OWN model:

* `lead_window` (the 39 analyst-scenario rows): `risk.pediatric_registry.scenario_results` gives a value only while
  `min(usual_age, event_age) - max(min_age, report_age) > 0`, and does not scale the benefit inside the window. A child whose age has reached
  `closes_at = min(usual_age, event_age)` gets no lead over usual care: withheld. Inside the window the value is kept and labeled "effect not
  re-estimated for the child's age".
* `model_start` (bespoke models with a stated action age): the value stands to the age the model assumes the action starts (`valued_through`);
  beyond it the modeled years are not all delivered and no age-specific effect is published: withheld as "reduced, not established". Where the
  model also states when usual care acts (`closes_at`) a child past it gets "closed".
* `newborn_only`: a model with no age parameter, built for a result at birth. `valued_through` is NEWBORN_RESULT_AGE.
* `childhood_independent`: the benefit arises at an age the model states, after childhood, and needs only that the action be in place by then
  (Marfan: dissection at 43; hemochromatosis: recall at 30): identification age before 18 does not change the QALY. Payer cost is NOT rebased.
* `existing_max_age`: TP53 and Stickler already carry their own `max_age` (registry): kept.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_pediatric_age_rules` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_pediatric_age_rules"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_pediatric_age_rules", _sys.modules[__name__])

import argparse
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from econ.research import pediatric_models as pm  # noqa: E402
from risk import pediatric_registry as pr  # noqa: E402

OUT = ROOT / "data" / "pediatric_registry" / "age_rules.json"
#: The longest result-report age any analyst scenario assumes (0.1 years, about five weeks): the age to which a value built for "a result at birth"
#: and carrying no age parameter of its own is treated as a newborn result. A convention, listed as a project decision.
NEWBORN_RESULT_AGE = 0.1

#: bespoke rows: id -> (kind, valued_through, closes_at, params read, basis). Ages are read from the model base at build time where named.
_BESPOKE = {
    "ped005": ("newborn_only", None, None, "long_qt", (), "no age parameter: beta-blocker from a result at birth, events counted to 18 and after"),
    "ped017": ("childhood_independent", None, ("marfan", "usual_dx_age"), "marfan", ("event_age", "usual_dx_age"),
               "the benefit is an aortic dissection avoided at the model's event age and needs surveillance in place by then; usual care diagnoses at the "
               "median age 19"),
    "ped018": ("model_start", ("hht", "mean_age_mri"), ("hht", "age_dx_usual_care"), "hht", ("mean_age_mri", "mean_age_ct", "mean_age_screens",
               "age_dx_usual_care"), "the first modeled action is the childhood brain MRI at its mean age; usual care diagnoses at 37"),
    "ped019": ("newborn_only", None, None, "tsc", (), "about ten EEGs and visits in the first two years from a result at birth"),
    "ped027": ("model_start", ("apc", "colonoscopy_age"), None, "apc", ("colonoscopy_age", "age_at_crc_death"),
               "the modeled action is three colonoscopies at a mean age of 14"),
    "ped035": ("newborn_only", None, None, "cpvt", (), "no age parameter: therapy from a result at birth"),
    "ped039": ("newborn_only", None, None, "dravet", ("years_earlier",), "the benefit is the years gained before the first seizures; no age parameter"),
    "ped044": ("newborn_only", None, None, "retinoblastoma", (), "exam schedule from eight weeks; no age parameter"),
    "ped048": ("model_start", ("ctx", "start_age"), ("ctx", "usual_start_age"), "ctx", ("start_age", "usual_start_age"),
               "chenodiol modeled from the start age against diagnosis at a mean of 32"),
    "ped058": ("newborn_only", None, None, "glut1", ("years_earlier",), "the diet is started before symptoms; the benefit is the diagnostic delay avoided"),
    "ped064": ("newborn_only", None, None, "wilson", ("usual_start_age",), "zinc from birth for life; usual care starts at 25"),
    "ped066": ("model_start", 2.5, ("gorlin", "usual_derm_start_age"), "gorlin", ("derm_start_age_sufu", "usual_derm_start_age"),
               "SUFU: the model discounts the surveillance MRIs from a mean age of 2.5 years (formula constant, (1+r)^-2.5), the early medulloblastoma window"),
    "ped069": ("model_start", ("rpe65", "a_s"), ("rpe65", "a_u"), "rpe65", ("a_s", "a_u"),
               "gene therapy at the model's treatment age after a result; usual care treats at the Great Ormond Street median age"),
    "ped070": ("model_start", ("vhl", "surveillance_start_age"), ("vhl", "usual_diagnosis_age"), "vhl", ("surveillance_start_age", "usual_diagnosis_age"),
               "surveillance modeled from age 5 (GeneReviews) against diagnosis at 34.5"),
    "ped093": ("model_start", ("aadc", "a_s"), ("aadc", "a_u"), "aadc", ("a_s", "a_u"),
               "gene therapy at the model's treatment age after a newborn result; symptom-led treatment at 3.8"),
    "ped099": ("newborn_only", None, None, "neonatal_diabetes", ("weeks_saved",), "no age parameter: the weeks saved between diagnosis and genetic referral"),
    "ped111": ("childhood_independent", None, ("hfe", "a_recall"), "hfe", ("a_recall", "a_overload"),
               "the benefit starts when the boy is recalled in adulthood (age 30 in the replication); a childhood result changes nothing before then"),
}


def _v(model: str, name: str) -> float:
    return float(pm.MODELS[model][1][name]["value"])


def build() -> dict:
    doc = pr.load()
    rules: dict[str, dict] = {}
    for c in doc["conditions"]:
        k = c["calculation"]
        if k["status"] != "modeled":
            continue
        cid = c["id"]
        sc = c.get("analyst_scenario")
        if cid in _BESPOKE:
            kind, through, closes, model, names, why = _BESPOKE[cid]
            params = {n: _v(model, n) for n in names if n in pm.MODELS[model][1]}
            if isinstance(through, tuple):
                through = _v(*through)
            if isinstance(closes, tuple):
                closes = _v(*closes)
            if kind == "newborn_only":
                through = NEWBORN_RESULT_AGE
            if cid == "ped066":
                params["mri_mean_age_formula_constant"] = 2.5
            tier = {"newborn_only": "convention", "childhood_independent": "model_parameter"}.get(kind, "model_parameter")
            rules[cid] = {"condition": c["condition"], "kind": kind, "valued_through": through, "closes_at": closes, "tier": tier,
                          "params": params, "basis": why, "model": model}
        elif sc:
            p = pm.scenario_params(sc)
            start, close = max(p["min_age"], p["report_age"]), min(p["usual_age"], p["event_age"])
            sourced = sorted(k_ for k_ in pm.SCEN_SOURCED.get(sc["ease_rank"], {}) if k_ in ("min_age", "report_age", "usual_age", "event_age"))
            rules[cid] = {"condition": c["condition"], "kind": "lead_window", "valued_through": None, "closes_at": close,
                          "tier": "published" if len(sourced) == 4 else "analyst_assumption",
                          "params": {n: p[n] for n in ("min_age", "report_age", "usual_age", "event_age")},
                          "window_years_at_report": round(close - start, 6),
                          "basis": "scenario_results: a value only while min(usual_age, event_age) - max(min_age, report_age) > 0; the benefit is not "
                                   "scaled inside the window", "model": "analyst_scenario"}
        elif k.get("max_age") is not None:
            rules[cid] = {"condition": c["condition"], "kind": "existing_max_age", "valued_through": float(k["max_age"]), "closes_at": None,
                          "tier": "registry", "params": {"max_age": float(k["max_age"])}, "basis": str(k.get("age_refusal_reason") or ""), "model": "registry"}
        else:
            raise SystemExit(f"{cid} ({c['condition']}) has no age rule: add it to _BESPOKE")
    return {"purpose": "per-row age to which a registry value stands (see tools/build_pediatric_age_rules.py); registry parameters are untouched",
            "newborn_result_age": NEWBORN_RESULT_AGE, "pediatric_ceiling": 18.0, "rules": rules}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="fail if the committed file differs from a fresh derivation")
    a = ap.parse_args(argv)
    text = json.dumps(build(), indent=1, sort_keys=True) + "\n"
    if a.check:
        return 0 if OUT.exists() and OUT.read_text() == text else 1
    OUT.write_text(text)
    print(f"wrote {OUT.relative_to(ROOT)}: {len(json.loads(text)['rules'])} rules")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
