# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Break each PhenoAge guard; a test must fail. Restores after each."""
# Restructure Phase 6: `tools.phenoage_mutation_gate` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.phenoage_mutation_gate"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "phenoage_mutation_gate", _sys.modules[__name__])
import pathlib, subprocess, sys
T = "tests/unit/test_phenoage_production.py tests/unit/test_phenoage_integrity.py"
CASES = [
 ("coefficient changed (RDW)", "wellness/bloodwork.py",
  "+ 0.3306 * rdw", "+ 0.3406 * rdw", T),
 ("coefficient sign reversed (albumin)", "wellness/bloodwork.py",
  "- 0.0336 * alb", "+ 0.0336 * alb", T),
 ("intercept reverted to rounded", "wellness/bloodwork.py",
  "xb = (-19.9067", "xb = (-19.907", T),
 ("CRP log removed", "wellness/bloodwork.py",
  "ln_crp = _math.log(crp)", "ln_crp = crp", T),
 ("CRP log applied twice", "wellness/bloodwork.py",
  "ln_crp = _math.log(crp)", "ln_crp = _math.log(abs(_math.log(crp)) + 1e-9)", T),
 ("CRP log base changed", "wellness/bloodwork.py",
  "ln_crp = _math.log(crp)", "ln_crp = _math.log10(crp)", T),
 ("age term removed", "wellness/bloodwork.py",
  "+ 0.0804 * age)", "+ 0.0 * age)", T),
 ("albumin unit conversion removed", "wellness/bloodwork.py",
  "alb = albumin_gdl * 10.0", "alb = albumin_gdl", T),
 ("glucose unit conversion removed", "wellness/bloodwork.py",
  "glu = glucose_mgdl / 18.0182", "glu = glucose_mgdl", T),
 ("missing-input guard bypassed", "wellness/phenoage_inputs.py",
  "    elif missing:\n        status = UNAVAILABLE_MISSING_INPUT",
  "    elif False:\n        status = UNAVAILABLE_MISSING_INPUT", T),
 ("invalid-value guard bypassed", "wellness/phenoage_inputs.py",
  "    elif invalid:\n        status = UNAVAILABLE_INVALID_INPUT",
  "    elif False:\n        status = UNAVAILABLE_INVALID_INPUT", T),
 ("unit-mismatch guard bypassed", "wellness/phenoage_inputs.py",
  "    if unit_problems:\n        status = UNAVAILABLE_UNIT",
  "    if False:\n        status = UNAVAILABLE_UNIT", T),
 ("plausible-range check removed", "wellness/phenoage_inputs.py",
  "        if not (lo <= val <= hi):", "        if False:", T),
 ("NaN guard bypassed", "wellness/phenoage_inputs.py",
  "        if not math.isfinite(val):", "        if False:", T),
 ("non-numeric crash guard removed", "wellness/bloodwork.py",
  "        if isinstance(value, bool) or not isinstance(value, (int, float)):",
  "        if False:", T),
 ("refusal banner re-gated on available", "wellness/bloodwork.py",
  "    if not advanced.get(\"available\"):", "    if False:", T),
]
print(f"{'MUTATION':40} {'RESULT'}")
print("-"*72)
surv=[]
for name, path, old, new, tests in CASES:
    p=pathlib.Path(path); orig=p.read_text()
    if old not in orig:
        print(f"{name:40} ANCHOR NOT FOUND"); continue
    p.write_text(orig.replace(old,new,1))
    r=subprocess.run([sys.executable,"-m","pytest",*tests.split(),"-q","-p","no:cacheprovider"],
                     capture_output=True,text=True)
    p.write_text(orig)
    n=r.stdout.count("FAILED")
    if not n: surv.append(name)
    print(f"{name:40} {'KILLED (%d)'%n if n else '*** SURVIVED ***'}")
print("-"*72)
print("PHENOAGE MUTATION SURVIVORS:", len(surv), surv or "")
