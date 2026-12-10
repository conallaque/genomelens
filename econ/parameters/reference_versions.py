# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The exact reference-data versions an economic result relies on.

Read from each snapshot's own metadata at run time, never from a constant,
so a refreshed table cannot be reported under the old date. Attached to the
modeled total and to every pharmacogenomic row (2026-09-26 release gate:
"every PGx economic pathway must record the exact reference-data version it
relies upon"). A snapshot that is absent reports None, not a guess.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.reference_versions` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.reference_versions"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "reference_versions", _sys.modules[__name__])

import json
import os
import pathlib
from functools import lru_cache

ROOT = pathlib.Path(__file__).resolve().parents[2]


def _home() -> pathlib.Path:
    """The folder that holds `reference/`: `GENOMELENS_HOME` when it is set, else this checkout. The same rule as
    `core.paths.home()`, written out here because the engine imports nothing from the product (`tests/structure/
    test_engine_boundary.py`); `tests/unit/test_genomelens_home.py` checks that the two agree."""
    value = os.environ.get("GENOMELENS_HOME", "").strip()
    return pathlib.Path(value).expanduser() if value else ROOT


def _read(p: pathlib.Path) -> dict:
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return {}


@lru_cache(maxsize=1)
def snapshot() -> dict:
    cv = {}
    for build in ("grch37", "grch38"):
        m = _read(_home().resolve() / "reference" / "clinvar" / f"clinvar_plp_{build}.meta.json")
        cv[build] = ({"source_last_modified": m.get("source_last_modified"),
                      "distilled": m.get("distilled"), "rows": m.get("rows")}
                     if m else None)
    # the ClinPGx file's own provenance block (metadata, not ClinPGx data);
    # absent from a commercial export, so it reads as None there
    drug = _read(ROOT / "data" / "drug_database.json").get("provenance") or {}
    cc0 = _read(ROOT / "data" / "cpic_cc0" / "drug_table.json").get("provenance") or {}
    carrier = _read(ROOT / "data" / "econ" / "carrier_frequency_gnomad4.json"
                    ).get("provenance") or {}
    life = _read(ROOT / "data" / "econ" / "us_life_table.provenance.json")
    return {
        "clinvar": cv,
        "clinpgx_cpic": {"snapshot_date": drug.get("cpic_snapshot_date"),
                         "oldest_component": drug.get("cpic_oldest_component"),
                         "last_refreshed": drug.get("last_refreshed"),
                         "n_drugs": drug.get("n_drugs")} if drug else None,
        "cpic_cc0": {"date_accessed": cc0.get("date_accessed"),
                     "n_drugs": cc0.get("n_drugs"),
                     "licence": cc0.get("licence")} if cc0 else None,
        "carrier_frequencies": {"source": carrier.get("source"),
                                "retrieved": carrier.get("retrieved")}
                               if carrier else None,
        "us_life_table": ({"artifact": life.get("artifact"),
                           "sha256": life.get("sha256"),
                           "data_year": life.get("data_year")} if life else None),
        "ssa_life_table": _ssa(),
        "cpi_medical_care": "BLS CPI-U medical care, CUUR0000SAM, annual averages",
    }


def _ssa() -> dict | None:
    m = _read(ROOT / "data" / "econ" / "mortality"
              / "ssa_period_life_table_2023_TR2026.provenance.json")
    if not m:
        return None
    return {k: m.get(k) for k in ("dataset_id", "data_year", "sha256", "vintage",
                                  "source_url") if k in m} or {"present": True}


def pgx_version() -> str | None:
    """The ClinPGx/CPIC snapshot a pharmacogenomic row was read against."""
    c = snapshot().get("clinpgx_cpic") or {}
    return c.get("snapshot_date")
