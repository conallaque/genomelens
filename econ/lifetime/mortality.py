# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A fail-closed background-mortality loader, built to be the production authority; today only tools use it.

WHY THIS EXISTS ALONGSIDE `econ/engine.py::life_table`. That function
is the canonical loader for the 2015 m_x table and stays so; this
module does not replace it and must not be mistaken for a second
survival engine. What it adds is the thing the older path could not
have: a q_x dataset whose provenance is complete, whose checksum is
pinned, and whose loader REFUSES rather than degrades.

THE DEGRADATION IT REFUSES was real and measured. The m_x loader
answers a missing file with an empty dict, and its caller then
substitutes a flat 2%/yr hazard for every age. The cost of that
substitution was 17.84 life-years against 19.12 -- a 6.7% swing
invisible to anyone reading the number. A survival claim resting on a
flat 2% is not a less precise survival claim; it is a different claim
with a real-looking answer. So production raises.

THE 2% HAD A SECOND, WORSE FORM: a per-age default, `lt.get(age,
0.02)`. A missing file is at least conspicuous once anyone looks; a
per-age fallback corrupts part of a curve whose remaining ages are
authoritative, so the output stays plausible everywhere. That is why
`qx_for_age` raises on an age it does not hold instead of returning
anything at all.

SYNTHETIC MORTALITY REMAINS AVAILABLE and must be asked for by name.
A test that wants a closed-form curve says so; production cannot
arrive at one by failing.
"""
from __future__ import annotations

import csv
import functools
import hashlib
import json
import pathlib

from econ.research.mortality_semantics import (AgeOutsideTable, MeasureType,
                                      MortalityDataset, MortalityDataUnavailable,
                                      MortalityRole, ProvenanceStatus)

_ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
_DIR = _ROOT / "data" / "econ" / "mortality"
_CSV = _DIR / "ssa_period_life_table_2023_TR2026.csv"
_PROV = _DIR / "ssa_period_life_table_2023_TR2026.provenance.json"

#: Above this age the published table stops distinguishing the sexes --
#: male and female q_x are identical from 109 up. Recorded so a result
#: can say "sex-specific to 108" rather than implying it throughout.
SEX_SPECIFIC_THROUGH_AGE = 108


def _registered():
    """The registry's entry for this file. One source of truth for role."""
    from econ.lifetime.dataset_registry import DATASETS
    return DATASETS["ssa_period_life_table_2023_TR2026"]


@functools.lru_cache(maxsize=1)
def dataset() -> MortalityDataset:
    """Describe the production table, verifying its checksum on load.

    The digest is checked HERE rather than in a test alone, because a
    test proves the file was intact when the suite last ran and this
    proves it is intact for the result being computed now.
    """
    if not _CSV.exists() or not _PROV.exists():
        raise MortalityDataUnavailable(
            f"production mortality dataset missing: expected {_CSV} and "
            f"{_PROV}. Production life-years cannot be computed. Nothing "
            f"substitutes for it -- request synthetic mortality explicitly "
            f"if that is what you want.")
    prov = json.loads(_PROV.read_text())
    digest = hashlib.sha256(_CSV.read_bytes()).hexdigest()
    if digest != prov["sha256"]:
        raise MortalityDataUnavailable(
            f"mortality dataset checksum mismatch: file {digest}, "
            f"provenance {prov['sha256']}. Refusing to compute survival "
            f"from a table that changed without its provenance changing.")
    return MortalityDataset(
        dataset_id=prov["dataset_id"],
        measure_type=MeasureType.QX_ANNUAL_PROBABILITY,
        unit=prov["unit_verbatim_from_source"],
        age_interval=prov["age_interval"],
        sex_categories=tuple(prov["sex_categories"]),
        age_min=prov["age_min"], age_max=prov["age_max"],
        row_count=prov["row_count"], data_year=prov["data_year"],
        table_type=prov["table_type"], source=prov["publication_title"],
        source_url=prov["source_url"], retrieval_date=prov["retrieval_date"],
        licence=prov["licence"], sha256=prov["sha256"],
        # READ, not asserted. The loader previously hardcoded a role
        # while the registry held a different one -- two authorities
        # disagreeing about the same file, which is the defect the
        # registry exists to prevent.
        role=(MortalityRole.PRODUCTION
              if _registered().role.value in
              ("PRODUCTION", "CURRENT_PRODUCTION_PENDING_AUDIT")
              else MortalityRole.VALIDATION_REFERENCE),
        provenance=ProvenanceStatus.COMPLETE,
        limitations=tuple(prov["caveats"]))


@functools.lru_cache(maxsize=4)
def qx_table(sex: str) -> dict[int, float]:
    """``{age: q_x}`` for one sex. Raises rather than degrading.

    Sex is NOT defaulted. A population-average column exists in other
    tables and silently selecting one is how a sex-stratified result
    becomes the mean without saying so.
    """
    ds = dataset()
    if sex not in ds.sex_categories:
        raise ValueError(
            f"sex {sex!r} is not in this dataset ({ds.sex_categories}). "
            f"This table has no population-average column, and picking "
            f"one sex would silently answer a different question.")
    out = {int(r["age"]): float(r["qx"])
           for r in csv.DictReader(_CSV.open()) if r["sex"] == sex}
    if len(out) != ds.age_max - ds.age_min + 1:
        raise MortalityDataUnavailable(
            f"mortality table incomplete for {sex}: {len(out)} ages")
    return out


@functools.lru_cache(maxsize=4)
def published_ex(sex: str) -> dict[int, float]:
    """The source's OWN life expectancy column.

    Vendored so a reconstruction can be validated against the
    publisher's answer rather than against a remembered figure. It is
    a BENCHMARK, never an input to a model.
    """
    return {int(r["age"]): float(r["ex_published"])
            for r in csv.DictReader(_CSV.open()) if r["sex"] == sex}


def qx_for_age(age: int, sex: str) -> float:
    """THE canonical lookup. One rounding rule, one failure mode.

    Ages are integers by construction: q_x is defined over exact age x
    to x+1, so a fractional age does not index this table. Callers
    holding a fractional age must decide explicitly what they mean --
    this function will not decide for them, because different callers
    rounding different directions is how two arms of one model end up
    on different mortality.
    """
    if isinstance(age, bool) or not isinstance(age, int):
        raise TypeError(
            f"age must be an int, got {type(age).__name__} ({age!r}). q_x "
            f"is defined over exact age x to x+1; rounding a fractional "
            f"age is the caller's decision to declare, not this "
            f"function's to guess.")
    tbl = qx_table(sex)
    if age not in tbl:
        raise AgeOutsideTable(
            f"age {age} is outside the mortality table "
            f"({min(tbl)}-{max(tbl)}) for {sex}. No default stands in: a "
            f"per-age fallback corrupts part of a curve whose other ages "
            f"are authoritative, leaving the result plausible everywhere.")
    return tbl[age]


def audit() -> dict:
    ds = dataset()
    return {
        "production_dataset": ds.as_dict(),
        "may_drive_production": ds.may_drive_production,
        "sex_specific_through_age": SEX_SPECIFIC_THROUGH_AGE,
        "limitation_count": len(ds.limitations),
    }
