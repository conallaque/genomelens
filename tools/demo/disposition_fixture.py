# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The reference qualified surface: synthetic inputs only (every PGx gene as a poor metabolizer, five
pathogenic cardiometabolic and cancer variants), no person's data.

Layer: outside the product (tools). Used by `tests/unit/test_finding_disposition_accounting.py` and
`tools/two_layer_reconciliation.py`, which used to import it from the test module (a tool importing a test).
"""
# Restructure Phase 6: `tools.disposition_fixture` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.disposition_fixture"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "disposition_fixture", _sys.modules[__name__])
from functools import lru_cache

from econ.totals import health_economics as he
from econ.totals.health_economics import PGX_ECONOMICS
from econ.qualification.qualified_surface import collect


def reference_surface():
    pgx = {g: {"phenotype": "Poor Metabolizer"} for g in PGX_ECONOMICS}
    cv = {"available": True, "findings": [
        {"gene": g, "significance": "Pathogenic", "zygosity": "heterozygous"}
        for g in ("BRCA1", "BRCA2", "LDLR", "APOB", "PCSK9")]}
    econ = he.analyze_health_economics(
        findings={"pgx_summary": pgx}, snps_df=None,
        clinical_variants_result=cv)
    return collect(
        economics_result=econ,
        voi_result={"pooled_economics": {"available": True, "cea": {
            "inmb": -1.0, "incremental_qaly": 0.1, "incremental_cost": 1.0}},
            "markov": {"incremental_life_years": 0.32,
                       "life_years_evidence_qualified": False}},
        substitution_econ={"total_usd": 1.0, "basis": "x"},
        reproductive_econ={"display": {}}, personal_econ=econ)



@lru_cache(maxsize=1)
def reference_results():
    """The surface's results, computed once per process (callers share one object, as they did when they
    imported the test module's `_RESULTS`)."""
    return reference_surface().results
