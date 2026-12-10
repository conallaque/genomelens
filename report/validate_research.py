# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The payload checks for the research models and the model audit (Phase 9), run by `report/validate.py::validate_payload`.

Layer: L3 presentation. The rows are built to keep these rules (`econ/adapters/rows.py`), and a row that breaks one is shown as
"not computed" before it reaches a payload; these checks hold the PAYLOAD to the same rules, so a row that reached it another
way blocks the PDF instead of being published. ERROR (blocks the PDF):

- RESEARCH_IN_TOTAL: a research row's key among the qualified headline's contributions, or a research value inside the modeled
  total's research, evidence-supported or scenario sums (the research rows are never in a total);
- RESEARCH_WITHOUT_CAVEAT: a research value without its own caveat, the research caveat or a model-grade line;
- RESEARCH_PRICE_YEAR: a research dollar figure not in the price year (decision D-038);
- RESEARCH_PERSON_VALUE_WITHOUT_PAYER_COST: a person-perspective dollar value without the insurer's cost and the net benefit
  at full cost beside it;
- RESEARCH_POPULATION_IN_MAIN: a population-level, non-monetary, alternative or valueless row marked for the main report.

WARNING: RESEARCH_DUPLICATES_PRODUCTION_VALUE, a research row whose value equals the production row it names.
"""
from __future__ import annotations

from typing import Any

from report.validate import Finding, Severity

#: quantities that are dollars (`econ/adapters/rows.py::USD_QUANTITIES`), and those the main report may show
_USD = frozenset({"NMB_PERSON", "NMB_FULL_COST", "NMB", "COST"})
_MAIN = _USD | {"QALY"}
_PERSON = "person (insurer's cost not netted)"
_POPULATION = "population (per person tested)"
#: the modeled total's row lists, whose rows its research, evidence-supported and scenario sums are taken over
_MT_LISTS = ("decisions", "conditional", "alternatives", "held_values", "other_beneficiaries", "excluded")


def _production_values(mt: dict[str, Any]) -> dict[str, float]:
    out = {}
    for lst in ("decisions", "conditional", "alternatives", "held_values", "other_beneficiaries"):
        for r in mt.get(lst) or ():
            if isinstance(r, dict) and r.get("decision"):
                for k in ("nmb", "value_to_person", "value_if_exposed"):
                    if isinstance(r.get(k), int | float):
                        out[str(r["decision"])] = float(r[k])
                        break
    return out


def _row_findings(r: dict[str, Any], prod: dict[str, float], year: int) -> list[Finding]:
    out: list[Finding] = []
    key = str(r.get("model_key") or "")
    has_value = any(r.get(k) is not None for k in ("value", "low", "high"))
    if has_value and not (str(r.get("caveat") or "").strip() and r.get("research_caveat") and r.get("model_grade")):
        out.append(Finding(Severity.ERROR, "RESEARCH_WITHOUT_CAVEAT", f"{key}: a research value is shown beside its reason, the "
                           "research caveat and a model-grade line", "research_models.rows"))
    if has_value and r.get("quantity") in _USD and r.get("price_year") != year:
        out.append(Finding(Severity.ERROR, "RESEARCH_PRICE_YEAR", f"{key}: a research dollar figure in {r.get('price_year')} "
                           f"dollars, not {year} (D-038)", "research_models.rows"))
    if (has_value and r.get("quantity") in _USD and r.get("perspective") == _PERSON
            and (r.get("payer_cost") is None or r.get("nmb_full_cost") is None)):
        out.append(Finding(Severity.ERROR, "RESEARCH_PERSON_VALUE_WITHOUT_PAYER_COST", f"{key}: a person-perspective value without "
                           "the insurer's cost and the net benefit at full cost", "research_models.rows"))
    if r.get("main_report") and (r.get("population") or r.get("perspective") == _POPULATION or r.get("alternative_to")
                                 or r.get("quantity") not in _MAIN or not has_value):
        out.append(Finding(Severity.ERROR, "RESEARCH_POPULATION_IN_MAIN", f"{key}: a population-level, non-monetary, alternative "
                           "or valueless research row is marked for the main report", "research_models.rows"))
    dk = r.get("decision_key")
    if dk in prod and isinstance(r.get("value"), int | float) and abs(float(r["value"]) - prod[dk]) < 0.5:
        out.append(Finding(Severity.WARNING, "RESEARCH_DUPLICATES_PRODUCTION_VALUE", f"{key}: repeats the value of the production "
                           f"row {dk}; a research row adds only what production lacks", "research_models.rows"))
    return out


def research_findings(p: Any) -> list[Finding]:
    """Every research and model-audit finding for payload `p` (empty when it carries no research rows)."""
    rm = getattr(p, "research_models", None) or {}
    if not rm:
        return []
    from econ.parameters.params import PRICE_YEAR
    mt = getattr(p, "modeled_total", None) or {}
    rows = [r for k in ("rows", "not_applicable", "not_computed", "model_notes") for r in rm.get(k) or () if isinstance(r, dict)]
    keys = {str(r.get(k)) for r in rows for k in ("model_key", "adapter") if r.get(k)}
    out: list[Finding] = []
    contrib = ((getattr(p, "qualified_economics", None) or {}).get("reconciliation") or {}).get("contributions") or ()
    inside = sorted({str(c.get(k)) for c in contrib if isinstance(c, dict) for k in ("benefit_id", "decision", "key")
                     if str(c.get(k)) in keys})
    if inside:
        out.append(Finding(Severity.ERROR, "RESEARCH_IN_TOTAL", "research rows among the qualified headline's contributions: "
                           + ", ".join(inside), "qualified_economics.reconciliation.contributions"))
    for lst in _MT_LISTS:
        for row in mt.get(lst) or ():
            if isinstance(row, dict) and str(row.get("decision") or row.get("key") or "") in keys:
                out.append(Finding(Severity.ERROR, "RESEARCH_IN_TOTAL", f"a research row inside the modeled total's {lst}, whose "
                                   "rows feed its sums", f"modeled_total.{lst}"))
    prod = _production_values(mt)
    for r in rows:
        out += _row_findings(r, prod, int(PRICE_YEAR))
    return out
