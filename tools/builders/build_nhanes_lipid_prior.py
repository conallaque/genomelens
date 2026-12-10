# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Rebuild the NHANES lipid predictive-distribution artifact from official files.

GenomeLens must not depend on live internet access, and this repository does not
commit multi-megabyte XPT files. So the build is a script: official CDC files in,
one compact JSON artifact out, with enough provenance recorded that the artifact
can be rebuilt and checked byte for byte.

    python3 tools/build_nhanes_lipid_prior.py --out data/nhanes/lipid_prior_2021_2023.json

WHAT THIS PRODUCES, AND WHY IT IS A PAIR
----------------------------------------
Each respondent contributes ONE state ``(total cholesterol, HDL)`` carrying their
survey weight. The pairing is the point: PREVENT consumes both values at once,
and the two are positively correlated throughout (0.03 to 0.42 depending on
stratum, rising with age). Drawing them independently would destroy that and
quietly change the risk distribution. `test_nhanes_lipid_prior` mutation-tests
exactly that by permuting HDL across respondents.

WEIGHT
------
``WTPH2YR``, the phlebotomy 2-year weight. Not a choice: the official TCHOL_L
documentation states "The phlebotomy weight should be used for analyses that use
variables derived from blood analytes, and is included in all relevant data
files." The fasting subsample weight is NOT used, because total cholesterol and
direct HDL do not require fasting.

POPULATION
----------
Ages 30 to 79, matching the fitted domain of the PREVENT implementation in
`econ/prevent_domain.py` (age 30.0-79.0, sourced to AHA_prevent_equations.R:
356-361). NHANES top-codes age at 80, which is outside that domain anyway.

TREATMENT STATUS
----------------
Restricted to respondents answering "no" to BPQ101D, currently taking prescribed
medicine for cholesterol. This is an estimand decision, not a convenience: the
person this distribution describes has no lipid panel on file, and in practice
nobody is prescribed a statin without one, so the relevant population is
statin-naive. Including treated respondents lowers mean total cholesterol from
198.3 to 192.3 mg/dL overall and much more at older ages, where 57% of 70-79s
are treated -- which would understate how often a result changes the decision.
"""

from __future__ import annotations
# Restructure Phase 6: `tools.build_nhanes_lipid_prior` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_nhanes_lipid_prior"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_nhanes_lipid_prior", _sys.modules[__name__])

import argparse
import datetime as _dt
import hashlib
import json
import urllib.request
from pathlib import Path

CYCLE = "August 2021 - August 2023"
BASE = "https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2021/DataFiles"
FILES = {"TCHOL_L": ("LBXTC", "WTPH2YR"), "HDL_L": ("LBDHDD",),
         "DEMO_L": ("RIDAGEYR", "RIAGENDR", "SDMVSTRA", "SDMVPSU"),
         "BPQ_L": ("BPQ101D",)}
AGE_MIN, AGE_MAX = 30, 79          # PREVENT fitted domain
BANDS = [(30, 39), (40, 49), (50, 59), (60, 69), (70, 79)]


def _fetch(name: str, cache: Path) -> tuple[Path, str]:
    path = cache / f"{name}.xpt"
    if not path.exists():
        urllib.request.urlretrieve(f"{BASE}/{name}.xpt", path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    return path, digest


def build(cache: Path) -> dict:
    import pandas as pd

    cache.mkdir(parents=True, exist_ok=True)
    frames, hashes = {}, {}
    for name in FILES:
        path, digest = _fetch(name, cache)
        hashes[f"{name}.xpt"] = digest
        frames[name] = pd.read_sas(path, format="xport")

    df = (frames["DEMO_L"][["SEQN", "RIDAGEYR", "RIAGENDR"]]
          .merge(frames["TCHOL_L"][["SEQN", "WTPH2YR", "LBXTC"]], on="SEQN")
          .merge(frames["HDL_L"][["SEQN", "LBDHDD"]], on="SEQN")
          .merge(frames["BPQ_L"][["SEQN", "BPQ101D"]], on="SEQN", how="left"))
    eligible = df[(df.RIDAGEYR >= AGE_MIN) & (df.RIDAGEYR <= AGE_MAX)]
    complete = eligible[eligible.LBXTC.notna() & eligible.LBDHDD.notna()
                        & eligible.WTPH2YR.notna() & (eligible.WTPH2YR > 0)]
    untreated = complete[complete.BPQ101D == 2]

    strata = {}
    for sex_code, sex in ((1, "male"), (2, "female")):
        for lo, hi in BANDS:
            cell = untreated[(untreated.RIAGENDR == sex_code)
                             & (untreated.RIDAGEYR >= lo)
                             & (untreated.RIDAGEYR <= hi)]
            w = cell.WTPH2YR.to_numpy()
            strata[f"{sex}:{lo}-{hi}"] = {
                "n": int(len(cell)),
                "sum_weight": float(w.sum()),
                "effective_n": float(w.sum() ** 2 / (w ** 2).sum()),
                # Paired states. Order is (total cholesterol, HDL, weight) and
                # the pairing must survive every transformation downstream.
                "states": [[float(tc), float(hdl), float(wt)] for tc, hdl, wt
                           in zip(cell.LBXTC, cell.LBDHDD, cell.WTPH2YR)],
            }

    return {
        "artifact": "nhanes_lipid_joint_prior",
        "schema_version": 1,
        "cycle": CYCLE,
        "source_base_url": BASE,
        "source_files": sorted(FILES),
        "source_variables": {k: list(v) for k, v in FILES.items()},
        "source_sha256": hashes,
        "accessed_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(),
        "weight_variable": "WTPH2YR",
        "weight_justification": (
            "TCHOL_L analytic notes: the phlebotomy weight should be used for "
            "analyses that use variables derived from blood analytes. Fasting "
            "subsample weights are not used because total cholesterol and "
            "direct HDL do not require fasting."),
        "inclusion": {
            "age_years": [AGE_MIN, AGE_MAX],
            "age_basis": "PREVENT fitted domain, econ/prevent_domain.py",
            "lipid_medication": "BPQ101D == 2 (not currently taking)",
            "requires": ["LBXTC", "LBDHDD", "WTPH2YR > 0"],
        },
        "counts": {
            "joined": int(len(df)),
            "age_eligible": int(len(eligible)),
            "complete_pairs": int(len(complete)),
            "untreated_complete_pairs": int(len(untreated)),
            "missing_either_lipid": int(len(eligible) - len(complete)),
        },
        "stratification": "sex x 10-year age band",
        "stratification_basis": (
            "Chosen over 5-year bands on stability: the finest scheme keeps "
            "every effective sample size above 100 and every weighted TC-HDL "
            "correlation positive. Five-year bands drop to an effective 108 "
            "and produce a negative correlation in one cell, which is "
            "sampling noise rather than biology."),
        "individualization_level": "POPULATION_CONDITIONAL",
        "individualization_note": (
            "Conditioned on age and sex only. Other PREVENT inputs are held at "
            "the individual's own values when the risk is evaluated, but they "
            "do not condition the lipid distribution itself."),
        "strata": strata,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--cache", type=Path, default=Path("/tmp/nhanes-cache"))
    args = ap.parse_args()
    artifact = build(args.cache)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(artifact, indent=1, sort_keys=True))
    c = artifact["counts"]
    print(f"wrote {args.out}  strata={len(artifact['strata'])} "
          f"untreated_pairs={c['untreated_complete_pairs']}")


if __name__ == "__main__":
    main()
