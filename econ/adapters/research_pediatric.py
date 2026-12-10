# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pediatric economist models (29 pathways), for a genome that fires one of their registry rows.

Layer: L2 economics. Phase 9 family B0. The models live in `econ/research/pediatric_models.py` (with its base, wave-1,
hemochromatosis and parameter-research modules); their probabilistic, one-way and scenario analyses are precomputed in
`data/pediatric_registry/economist_models.json` (20,000 draws per model, seed 20261005), which this adapter READS: it never runs
`pediatric_models.run()`. Before reading it, the model's base case is recomputed with `split()` and compared with the record, so a
stale record shows "not computed" instead of an old figure.

WHAT A ROW ADDS. The engine already prices 19 of these models as rows of the modeled total and shows 9 more as held rows (decision
D-006). Those rows, in section B of the economics, carry the value; a research row never repeats it. It adds only what production
lacks: the probabilistic interval of the person's value (2.5th to 97.5th percentile), the same draws at full cost, the inputs whose
ranges move the result most (with their break-evens) and the model's named scenarios, each beside the insurer's cost of the row in
section B. Applicability is production's own reading: a model applies when the modeled total carries its registry row
(`carrier_ped_ped<rank>`, or one per gene); a finding the engine excluded (an adult carrier of a newborn model, for example) is
listed with the engine's reason, so a value at birth is never shown for an older person. Per-newborn values are population figures
and are not shown. A model whose analyses describe a yield-weighted average of several genes that no row prices (Gorlin, HHT,
Stickler) attaches no interval to one gene's row. The two X-linked models (OTC, XLH) are listed as not shown: the screen has no
sex-aware reading for them (D-006). RPE65 and AADC gene therapy keep the engine's refusal to headline.
"""
from __future__ import annotations

import json
from collections.abc import Mapping, Sequence
from typing import Any

from econ.adapters.facts import RunFacts
from econ.adapters.rows import (
    COMPUTED,
    CONDITIONAL,
    DESCRIBES_MODEL,
    HELD,
    HELD_PREFIX,
    NMB_PERSON,
    NOT_APPLICABLE,
    NOT_COMPUTED,
    PERSON,
    Adapter,
    Applicability,
    Budget,
    Detail,
    ResearchRow,
    exact_usd_text,
    grade,
    headline_refusal,
    no_value_row,
    price_year,
    usd_text,
)

KEY = "pediatric"
SOURCE = "econ.research.pediatric_models"
MODULES = ("econ.research.pediatric_models", "econ.research.pediatric_models_base", "econ.research.pediatric_models_hh",
           "econ.research.pediatric_models_wave1", "econ.research.pediatric_research_2026_10_30", "econ.lifecourse.status")
#: the modeled total's lists that hold a priced or held registry row
_LISTS = ("decisions", "conditional", "alternatives", "held_values")
_TAIL = ("The engine's own row for this finding, with its value, is in section B of the economics ('What the findings are worth, by "
         "category'); this research row adds only the model's probabilistic and one-way analyses, which describe the model's stated "
         "ranges (they mostly assume a benefit exists), not evidence of benefit.")


def _applies(_facts: RunFacts) -> Applicability:
    # Each of the 29 models decides for itself in `_compute`: one that does not apply gets its own row with its reason.
    return Applicability(True)


def _fired(mt: Mapping[str, Any]) -> list[tuple[str, dict]]:
    """(list name, row) for every registry row the modeled total carries."""
    return [(lst, r) for lst in _LISTS for r in mt.get(lst) or () if isinstance(r, dict)
            and str(r.get("decision") or "").startswith("carrier_ped_")]


def _excluded(mt: Mapping[str, Any], genes: Sequence[str]) -> str:
    """The engine's reason for excluding this genome's finding in one of `genes`, or ""."""
    for r in mt.get("excluded") or ():
        if isinstance(r, dict) and set(r.get("genes") or ([r["gene"]] if r.get("gene") else [])) & set(genes):
            return str(r.get("reason") or "")
    return ""


def _stale(pm: Any, record: Mapping[str, Any], name: str) -> str:
    """Why the precomputed record no longer matches the model's base case, or ""."""
    q, c, h, payer = pm.split(name)
    rec = record.get(name) or {}
    now = {"qaly_per_carrier": round(q, 4), "cost_per_carrier": round(c, 2), "cost_to_individual": round(h, 2),
           "payer_cost": round(payer, 2), "nmb_individual": round(pm.nmb(q, h)), "nmb_per_carrier": round(pm.nmb(q, c))}
    off = sorted(k for k, v in now.items() if rec.get(k) != v)
    return ("the precomputed model record (data/pediatric_registry/economist_models.json) no longer matches the model's base case "
            f"({', '.join(off)}); rebuild it with python3 -m tools.build_pediatric_models") if off else ""


def _interval(lo: float, hi: float) -> tuple[str, tuple[float, float]]:
    mid = (lo + hi) / 2.0
    from econ.lifecourse.status import display_step
    step = display_step(mid if mid else hi, lo, hi)
    (a, fa), (b, fb) = usd_text(lo, step), usd_text(hi, step)
    return f"{a} to {b}", (fa, fb)


def _num(x: float) -> str:
    """A parameter value as a reader reads it: 510,000, not 5.1e+05."""
    return f"{x:,.0f}" if abs(x) >= 1000 else f"{x:g}"


def _drivers(rec: Mapping[str, Any]) -> list[Detail]:
    """The three inputs whose one-way ranges move the result at full cost the most, with their break-evens."""
    out = []
    for t in list(rec.get("one_way") or ())[:3]:
        (a, fa), (b, fb) = usd_text(float(t["nmb_at_low"])), usd_text(float(t["nmb_at_high"]))
        be = t.get("breakeven")
        out.append(Detail("Driver", f"{t['parameter']} ({t.get('tier') or 'tier not stated'}), from {_num(t['low'])} to "
                          f"{_num(t['high'])}: net benefit at full cost {a} to {b}; "
                          + (f"break-even at {_num(be)}" if be is not None else "the sign does not change in this range"),
                          (fa, fb)))
    return out


def _scenarios(rec: Mapping[str, Any]) -> list[Detail]:
    out = []
    for label, s in (rec.get("scenarios") or {}).items():
        (a, fa), (b, fb) = usd_text(float(s["nmb_full_cost"])), usd_text(float(s["payer_cost"]))
        figs = [fa, fb]
        icer = ""
        if s.get("icer") is not None:
            ic, fi = usd_text(float(s["icer"]))
            icer, figs = f"; cost per QALY gained {ic}", [*figs, fi]
        out.append(Detail("Scenario", f"{label}: net benefit at full cost {a}, insurer's cost {b}{icer}", tuple(figs)))
    return out


def _label(prow: Mapping[str, Any], conditions: Mapping[str, str], rank: int) -> str:
    text = str(prow.get("label") or conditions.get(f"ped{rank:03d}") or "")
    return text.split(":", 1)[0].strip() or f"Pediatric model ped{rank:03d}"


def _value_row(name: str, rank: int, lst: str, prow: Mapping[str, Any], rec: Mapping[str, Any], genes: Sequence[str],
               label: str) -> ResearchRow:
    """The research row for one fired registry row: the interval, the drivers and the scenarios, beside the row in section B."""
    key = str(prow["decision"])
    psa, full = rec.get("psa") or {}, rec.get("psa_full_cost") or {}
    shown, (lo_f, hi_f) = _interval(float(psa["p2_5"]), float(psa["p97_5"]))
    full_txt, (flo, fhi) = _interval(float(full["p2_5"]), float(full["p97_5"]))
    payer = float(prow.get("payer_cost") or 0.0)
    nmb_full = float(prow["nmb_full_cost"])
    (p_txt, p_fig), (n_txt, n_fig) = exact_usd_text(payer), exact_usd_text(nmb_full)
    held = lst == "held_values"
    reason = str(prow.get("held_reason") or "kept as research, not priced")
    caveat = (f"{HELD_PREFIX} {reason}. " if held else "") + _TAIL
    from econ.lifecourse.claims import extract_figures
    quoted = tuple(float("".join(ch for ch in f["text"] if ch.isdigit() or ch == ".").strip(".") or 0)
                   for f in extract_figures(caveat))
    details = [Detail("Same draws, net benefit at full cost", full_txt, (flo, fhi)), *_drivers(rec), *_scenarios(rec)]
    g = grade(key)
    return ResearchRow(
        adapter=KEY, source_module=SOURCE, model_key=f"pediatric:{name}" + key[len(f"carrier_ped_ped{rank:03d}"):],
        decision_key=key, label=f"{label} (pediatric model)", genes=tuple(genes), quantity=NMB_PERSON,
        status=HELD if held else (CONDITIONAL if lst == "conditional" else COMPUTED),
        low=float(psa["p2_5"]), high=float(psa["p97_5"]), units="USD per child identified at birth",
        interval_kind=(f"probabilistic sensitivity analysis: 2.5th to 97.5th percentile of {int(psa['n']):,} draws (seed "
                       f"{psa['seed']}), triangular ranges on the ranged inputs, person perspective"),
        price_year=price_year(), perspective=PERSON, payer_cost=payer, nmb_full_cost=nmb_full, caveat=caveat,
        basis=f"the precomputed record of the {name} model, checked against its base case", reason="",
        sources=tuple(str(s) for s in (prow.get("sources") or ())[:6]), model_grade=g["line"], model_grade_level=g["level"],
        headline_refused=headline_refusal(key), main_report=True, modules=MODULES, modules_used=MODULES,
        details=tuple(details),
        display=(("caption", "net benefit to the person, 2.5th to 97.5th percentile"), ("interval", shown),
                 ("payer_cost", p_txt), ("nmb_full_cost", n_txt)),
        figures=(lo_f, hi_f, p_fig, n_fig, *quoted, *(x for d in details for x in d.figures)))


def _model_rows(pm: Any, record: Mapping[str, Any], conditions: Mapping[str, str], mt: Mapping[str, Any], name: str,
                rank: int) -> list[ResearchRow]:
    meta = pm.SLOT_META.get(name, {})
    genes = tuple(meta.get("genes") or ())
    base = f"carrier_ped_ped{rank:03d}"
    label = conditions.get(f"ped{rank:03d}") or name
    common: dict[str, Any] = {"adapter": KEY, "source_module": SOURCE, "model_key": f"pediatric:{name}", "modules": MODULES,
              "modules_used": MODULES, "genes": genes}
    if meta.get("inheritance") == "XL":
        why = str(meta.get("not_wired_reason") or "X-linked: the screen has no sex-aware reading for this genotype class")
        return [no_value_row(**common, label=f"{label} (pediatric model)", status=NOT_APPLICABLE, scope="model",
                             reason=f"not shown: {why} (decision D-006)")]
    hits = [(lst, r) for lst, r in _fired(mt) if r["decision"] == base or str(r["decision"]).startswith(base + "_")]
    if not hits:
        excl = _excluded(mt, genes)
        why = (f"the engine excluded this genome's {'/'.join(genes)} finding ({excl}); the model values a child identified at birth"
               if excl else f"this genome does not fire the model's registry row (no qualifying {'/'.join(genes)} finding)")
        return [no_value_row(**common, label=f"{label} (pediatric model)", status=NOT_APPLICABLE, scope="person", reason=why)]
    stale = _stale(pm, record, name)
    if stale:
        return [no_value_row(**common, label=f"{label} (pediatric model)", status=NOT_COMPUTED, reason=stale)]
    out = []
    for lst, prow in hits:
        lab = _label(prow, conditions, rank)
        if meta.get("top_line_note"):
            out.append(no_value_row(**{**common, "model_key": f"pediatric:{name}" + str(prow["decision"])[len(base):]},
                                    label=f"{lab} (pediatric model)", status=DESCRIBES_MODEL,
                                    reason=(f"the model's probabilistic and one-way analyses describe a {meta['top_line_note']}, "
                                            "so none is attached to this genome's row; its value is the engine's own row in "
                                            "section B")))
            continue
        out.append(_value_row(name, rank, lst, prow, record[name], genes, lab))
    return out


def _compute(facts: RunFacts, _budget: Budget) -> list[ResearchRow]:
    from econ.parameters.pediatric_registry_values import load as load_registry
    from econ.research import pediatric_models as pm
    record = json.loads(pm.OUT.read_text(encoding="utf-8"))
    conditions = {str(c["id"]): str(c.get("condition") or "") for c in load_registry().get("conditions") or ()}
    rows: list[ResearchRow] = []
    for name, (_fn, _base, rank) in pm.MODELS.items():
        rows += _model_rows(pm, record, conditions, facts.modeled_total, name, int(rank))
    return rows


ADAPTERS = (
    Adapter(key=KEY, tier="research", title="Pediatric economist models", modules=MODULES, applies=_applies, compute=_compute),
)
