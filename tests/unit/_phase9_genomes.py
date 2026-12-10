# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Synthetic inputs for the Phase 9 research-model tests. SYNTHETIC TEST FIXTURES -- NOT A REAL PERSON.

Each genome is one hand-made ClinVar row (a gene the pediatric registry names) or one PGx phenotype, run through the production
engine (`analyze_health_economics`, then `analyze_value_of_information`) as `tests/unit/test_payer_cost_every_surface.py` does,
so the modeled total the research adapters read is the engine's own. No real genome is involved.
"""
from __future__ import annotations

import contextlib
import io
from functools import cache

import econ.health_economics as he
import econ.value_of_information as voi
from econ import modeled_total as MT
from risk import pediatric_registry as pr
from risk.clinical_variants import _classify


def _gates(key: str) -> tuple[str, str, str, str]:
    """(gene, ClinVar condition, zygosity, molecular consequence) meeting this registry row's own gates."""
    cv = next(c for c in MT.CARRIER_VALUES + MT.HELD_VALUES if c.key == key)
    rid = cv.key[len("carrier_ped_"):].split("_")[0]
    c = next(c for c in pr.load()["conditions"] if c["id"] == rid)
    k = c["calculation"]
    cond = (k["require_tokens"][0].title() if k.get("require_tokens") else c["condition"]).replace(" ", "_")
    zyg = "homozygous" if "recessive_affected" in cv.states else "heterozygous"
    gene = key.rsplit("_", 1)[1].upper() if key.count("_") > 2 else sorted(cv.genes)[0]
    return gene, cond, zyg, ("nonsense" if (cv.lof_only or cv.null_genotype_only) else "")


@cache
def _pediatric(key: str, age: float) -> tuple:
    gene, cond, zyg, mc = _gates(key)
    v = {"chrom": "1", "pos": 100, "ref": "C", "alt": "T", "gene": gene, "condition": cond, "significance": "Pathogenic",
         "stars": 3, "vc": "SNV", "is_vus": False, "zygosity": zyg, "mc": mc}
    person = {"sex": "female", "age": age}
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify([v], 1000, "female")
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)
    return econ, r


def pediatric_mt(key: str, age: float = 0.0) -> dict:
    """The modeled total of a synthetic genome that carries registry row `key` (a fresh copy)."""
    import copy
    return copy.deepcopy(_pediatric(key, float(age))[1]["modeled_total"])


@cache
def _dpyd() -> tuple:
    person = {"sex": "female", "age": 50.0}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({"pgx_summary": {"DPYD": {"phenotype": "Intermediate Metabolizer"}}}, None,
                                           person=person)
        r = voi.analyze_value_of_information(econ, None, None, input_type="wgs", n_mc=40, seed=1, person=person)
    return econ, r


def dpyd_mt() -> dict:
    """The modeled total of a synthetic DPYD intermediate metabolizer (a fresh copy)."""
    import copy
    return copy.deepcopy(_dpyd()[1]["modeled_total"])


SENTINEL = 987_654.32


def sentinel_result(**extra) -> dict:
    """A research result with one research row worth the sentinel dollar figure (and its interval) marked for the main report, one
    the engine never headlines, one alternative re-pricing and one population row, built through the real row type."""
    from econ.adapters.registry import Budget, _result
    from econ.adapters.rows import (
        NMB,
        NMB_PERSON,
        PERSON,
        POPULATION,
        ResearchRow,
        grade,
        headline_refusal,
        no_value_row,
        price_year,
        usd_text,
    )
    (t, f), (lt, lf), (ht, hf) = usd_text(SENTINEL, 1), usd_text(SENTINEL - 1000, 1), usd_text(SENTINEL + 1000, 1)
    g = grade("research:sentinel")
    common = {"source_module": "econ.research.sentinel", "price_year": price_year(), "model_grade": g["line"],
              "model_grade_level": g["level"], "modules": ("econ.research.sentinel",), "modules_used": ("econ.research.sentinel",)}
    rows = [
        ResearchRow(adapter="sentinel", model_key="research:sentinel", label="Sentinel research value", quantity=NMB, value=SENTINEL,
                    low=SENTINEL - 1000, high=SENTINEL + 1000, interval_kind="a test interval", caveat="A test row.",
                    main_report=True, display=(("value", t), ("interval", f"{lt} to {ht}")), figures=(f, lf, hf), **common),
        ResearchRow(adapter="sentinel", model_key="research:refused", decision_key="carrier_ped_ped069",
                    label="Never-headlined sentinel", quantity=NMB_PERSON, low=1000.0, high=2000.0, perspective=PERSON,
                    payer_cost=5000.0, nmb_full_cost=-4000.0, caveat="A test row the engine never headlines.",
                    headline_refused=headline_refusal("carrier_ped_ped069"), main_report=True,
                    display=(("interval", "$1,000 to $2,000"), ("payer_cost", "$5,000"), ("nmb_full_cost", "-$4,000")),
                    figures=(1000.0, 2000.0, 5000.0, 4000.0), **common),
        ResearchRow(adapter="sentinel", model_key="research:alternative", decision_key="dpyd", alternative_to="dpyd",
                    label="Alternative re-pricing", quantity=NMB, value=1234.0, caveat="Another method.",
                    display=(("value", "$1,234"),), figures=(1234.0,), **common),
        ResearchRow(adapter="sentinel", model_key="research:population", label="Per person tested", quantity=NMB, value=321.0,
                    perspective=POPULATION, caveat="A population figure.", display=(("value", "$321"),), figures=(321.0,),
                    **common),
        no_value_row(adapter="sentinel", source_module="econ.research.sentinel", model_key="research:na", label="Not applicable",
                     status="not_applicable", reason="it does not apply", modules=("econ.research.sentinel",)),
    ]
    return dict(_result(rows, [], {}, Budget(), 0.0), **extra)
