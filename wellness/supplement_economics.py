# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Health-economic pricing of the supplement section: test-first cost comparisons and priced safety/interaction decisions.

Two kinds of figure, kept apart because they answer different questions and must never be added together.

1. TEST FIRST OR TAKE IT BLIND (a COST COMPARISON, not a health benefit). For each genotype-selected product whose premise a
   laboratory test can check (vitamin D, B12, ferritin, omega-3 index), twelve months of the product bought blind against the
   confirming test plus the product only when the result shows a need:

       blind       = 12 x m_blind
       test_first  = test + extra_tests + p_need x 12 x m_need
       break-even  p* = (blind - test - extra_tests) / (12 x m_need)

   Test-first is the cheaper strategy while P(need) is below p*; p* at or above 1 means it is cheaper at any prevalence, p* at or
   below 0 means the test alone costs as much as a year of the product. "Need" is the line the engine itself uses for that
   family (`supplements.LAB_RULES` and the product's `requires_below`), and m_need is what the engine would then charge, so
   the comparison prices the decision the page actually makes. No QALY: no trial measured a health gain from either strategy.

2. PRICED DECISIONS (interaction and safety-layer decisions). Priced only where a measured event rate and an event cost exist,
   under the project's linked-evidence rule (2026-10-01): an AVOID decision may take E = 1 in the evidence tier when every other
   input is sourced; a dose change needs a measured E; the alternative's own cost and harm always count; refused effects stay
   refused. A row with one unsourced input is a research figure ("default assumption, not sourced"); a row with no event rate
   or no event cost at all is NOT CALCULATED, with the reason.

CONVENTIONS REUSED FROM econ/: the incremental convention of `econ.pathway.incremental_cost` (avoided costs enter the
COMPARATOR arm, never as a positive term added afterwards); the status vocabulary of `econ.modeled_total` (VERIFIED /
DERIVED - VERIFIED INPUTS are evidence-supported, DEFAULT / ASSUMPTION is research, NOT CALCULATED); decision-keyed benefit
ids (`benefit:supplement:<decision>`) as in `econ.pgx_pathways`; and the per-exposure framing of `econ.pgx_pathways`: a
decision about a drug the person has not listed is a value IF the drug is started, never weighted by a population
prescription probability.

DOLLAR YEAR. Every figure here is in the dollars of its own inputs, shown on the row: Medicare Clinical Laboratory Fee Schedule
rates are administered rates for a forward year and are not deflated (`econ.shared_cost_registry`), and the retail prices were
read in October 2026, a year the CPI-U medical-care series has no annual average for. Both strategy choices and break-even
prevalences are ratios, unchanged by any common price index. No figure in this module carries a QALY, so none is restated to
the 2019 dollars of the report's economic total, and none is added to that total or to any other sum.
"""
from __future__ import annotations

import json
from pathlib import Path

from econ.totals.modeled_total import (BASIS_DEFAULT, BASIS_DERIVED, BASIS_SOURCED, EVIDENCE_SUPPORTED, RESEARCH,
                                STATUS_DEFAULT, STATUS_DERIVED, STATUS_NOT_CALCULATED, STATUS_VERIFIED)
from econ.pathways.pathway import incremental_cost
from econ.parameters.params import price_year_label as _py_label

ROOT = Path(__file__).resolve().parent.parent
ECON_PATH = ROOT / "data" / "supplements" / "economics.json"
EVIDENCE_PATH = ROOT / "data" / "supplements" / "product_evidence.json"
PRICES_PATH = ROOT / "data" / "supplements" / "interaction_prices.json"

MONTHS = 12
POSITIVE_TIERS = ("essential", "recommended", "optional")

#: structural labels (test-enforced): every row carries one `kind`, one `status` and a `tier` derived from it
KIND_COST_COMPARISON = "cost_comparison"
KIND_DECISION = "decision_value"
TIER_EVIDENCE, TIER_RESEARCH, TIER_NOT_CALCULATED = "evidence", "research", "not_calculated"
COST_COMPARISON_LABEL = "Cost comparison only: not a health benefit (no trial measured one, so no QALY)"
RESEARCH_LABEL = "default assumption, not sourced"


def tier_of(status: str) -> str:
    if status in EVIDENCE_SUPPORTED:
        return TIER_EVIDENCE
    if status in RESEARCH:
        return TIER_RESEARCH
    return TIER_NOT_CALCULATED


def _load(path: Path) -> dict:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):     # unreadable, not UTF-8, or not JSON
        return {}


def load_tables() -> dict:
    return {"econ": _load(ECON_PATH), "products": _load(EVIDENCE_PATH).get("products", {}) or {}, "prices": _load(PRICES_PATH)}


def _num(x) -> float | None:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if v == v else None


def _r(x: float | None, nd: int = 2):
    return None if x is None else round(float(x), nd)


def _inp(name: str, value, unit: str, basis: str, source: str, price_year=None, note: str = "") -> dict:
    """One input with its basis. `source` is empty exactly when the basis is a default assumption."""
    return {"name": name, "value": value, "unit": unit, "basis": basis, "source": source if basis != BASIS_DEFAULT else "",
            "price_year": price_year, "note": note}


def _status(inputs: list[dict]) -> str:
    """The weakest input sets the row's status (as `econ.modeled_total.status_for`): any default -> DEFAULT; any derived -> DERIVED."""
    bases = {i["basis"] for i in inputs}
    if BASIS_DEFAULT in bases:
        return STATUS_DEFAULT
    if BASIS_DERIVED in bases:
        return STATUS_DERIVED
    return STATUS_VERIFIED


# ── 1. test first or take it blind ────────────────────────────────────────────────────────────────────────────────────

def compare_strategies(*, monthly_blind: float, test_cost: float, monthly_if_need: float, p_need: float | None = None,
                       extra_tests: float = 0.0, months: int = MONTHS) -> dict:
    """The arithmetic, pure. All money in the same nominal dollars; `extra_tests` is an EXPECTED cost (probability x price)."""
    blind = months * float(monthly_blind)
    fixed = float(test_cost) + float(extra_tests)
    need_cost = months * float(monthly_if_need)
    if need_cost > 0:
        p_star = (blind - fixed) / need_cost
    else:
        p_star = None                       # nothing is bought after a positive test: test-first costs `fixed` at any prevalence
    out = {"blind_cost": _r(blind), "test_and_extra_cost": _r(fixed), "cost_if_need": _r(need_cost),
           "break_even_prevalence": _r(p_star, 4), "test_first_cost": None, "cheaper": None, "saving": None,
           "break_even_test_price": None}
    if p_star is None:
        out["break_even_reading"] = ("test-first costs the tests alone; cheaper when they cost less than 12 months blind"
                                     if fixed < blind else "the tests alone cost at least 12 months blind")
    elif p_star >= 1:
        out["break_even_reading"] = "test-first is cheaper at any prevalence"
    elif p_star <= 0:
        out["break_even_reading"] = "the tests alone cost at least 12 months of the product: taking it blind is cheaper at any prevalence"
    else:
        out["break_even_reading"] = f"test-first is cheaper while P(need) is below {p_star:.1%}"
    if p_need is not None:
        tf = fixed + float(p_need) * need_cost
        out["test_first_cost"] = _r(tf)
        diff = round(blind - tf, 2)
        out["cheaper"] = "test_first" if diff > 0 else ("blind" if diff < 0 else "equal")
        out["saving"] = abs(diff)
        # the highest price of the FIRST test at which test-first still breaks even, at this prevalence
        out["break_even_test_price"] = _r(blind - float(extra_tests) - float(p_need) * need_cost)
    return out


def _price_of(product_id: str, products: dict) -> tuple[float | None, str]:
    p = (products.get(product_id) or {}).get("price") or {}
    med = _num(p.get("monthly_usd_median"))
    if p.get("sourced") and med and med > 0:
        n = len(p.get("sources") or [])
        return med, f"US retail median of {n} listing(s) for {product_id}, product_evidence.json (accessed {p.get('accessed', '2026-10-10')})"
    return None, ""


def _card_cost(card: dict) -> tuple[float | None, str, str]:
    """(monthly USD, basis, source) of a card as the stack priced it, after `attach_product_evidence`."""
    from wellness.supplements import CATALOG_COST_BASIS
    m = _num(card.get("monthly_cost_usd"))
    cb = str(card.get("cost_basis") or "")
    if m is None or m <= 0:
        return None, BASIS_DEFAULT, ""
    if cb and cb != CATALOG_COST_BASIS and cb.lower().startswith("us retail median"):
        return m, BASIS_SOURCED, cb
    return m, BASIS_DEFAULT, ""


def _test_input(code: str, econ: dict, label: str | None = None) -> dict | None:
    t = (econ.get("tests") or {}).get(code)
    if not t or _num(t.get("price_usd")) is None:
        return None
    return _inp(label or f"{t.get('name', code)} ({t.get('code_system', 'CPT')} {code})", float(t["price_usd"]), "USD",
                t.get("basis", BASIS_SOURCED), t.get("source", ""), t.get("price_year"), t.get("note", ""))


def _prevalence(spec: dict, sex: str | None, age: float | None = None) -> tuple[dict | None, str]:
    """(prevalence input or None, reason when None). A sex-split prevalence with sex unknown fails closed. An age-banded one uses
    the stated age's band, else its declared `age_unknown` entry (which says how it was chosen)."""
    prev = spec.get("prevalence") or {}
    if prev.get("by_sex"):
        s = str(sex or "").lower()
        if s not in ("male", "female"):
            return None, "the need line and its prevalence differ by sex, and sex was not determined: not assumed"
        prev = prev["by_sex"].get(s) or {}
    if prev.get("by_age"):
        a = _num(age)
        band = next((b for b in prev["by_age"] if a is not None and b.get("min", 0) <= a <= b.get("max", 200)), None)
        prev = band or prev.get("age_unknown") or {}
    v = _num(prev.get("value"))
    if v is None:
        return None, prev.get("missing_reason") or "no prevalence at this line is recorded"
    basis = prev.get("basis") or BASIS_SOURCED
    return _inp(f"P(need): {prev.get('population', '')}".strip(), v, "proportion", basis, prev.get("source", ""),
                note=prev.get("note", "")), ""


def _sensitivity(spec: dict, econ: dict, blind_m: float, test_cost: float, need_m: float, p: float, extra: float, base: dict) -> dict | None:
    """The comparison again with the `sensitivity_tests` added (a cost whose price is not sourced, e.g. the blood-draw fee): shown
    beside the figure with its basis, never in it. Says whether it changes the verdict."""
    tests = [_test_input(c, econ) for c in spec.get("sensitivity_tests") or ()]
    tests = [t for t in tests if t is not None]
    if not tests:
        return None
    add = sum(t["value"] for t in tests)
    res = compare_strategies(monthly_blind=blind_m, test_cost=test_cost + add, monthly_if_need=need_m, p_need=p, extra_tests=extra)
    return {"inputs": tests, "result": res, "verdict_changes": res.get("cheaper") != base.get("cheaper"),
            "label": "sensitivity only, not in the figure: " + "; ".join(f"{t['name']} ${t['value']:.2f} ({t['basis']})" for t in tests)}


def test_first_rows(cards: list[dict], tables: dict | None = None, sex: str | None = None, age: float | None = None) -> list[dict]:
    """One row per genotype-selected product in the stack whose premise a laboratory test checks."""
    tables = tables or load_tables()
    econ, products = tables.get("econ") or {}, tables.get("products") or {}
    specs = econ.get("test_first") or {}
    rows = []
    for c in cards:
        if c.get("basis") != "genotype_association" or c.get("tier") not in POSITIVE_TIERS:
            continue
        lc = c.get("lab_confirmation") or {}
        marker = lc.get("marker")
        if not marker:
            continue
        spec = specs.get(marker)
        row = {"kind": KIND_COST_COMPARISON, "label": COST_COMPARISON_LABEL, "decision_id": f"benefit:supplement:test_first:{marker}",
               "product": c.get("name"), "product_id": c.get("product_id"), "marker": marker, "test": lc.get("test"),
               "inputs": [], "result": None, "qaly": None, "qaly_reason": "no trial measured a health outcome of either strategy"}
        if not spec:
            rows.append({**row, "status": STATUS_NOT_CALCULATED, "reason": f"no confirming-test price is recorded for {marker}"})
            continue
        row["need_rule"] = spec.get("need_rule", "")
        if lc.get("state") not in (None, "not_measured", "unit_not_recognised"):     # an unreadable unit decided nothing
            rows.append({**row, "status": STATUS_NOT_CALCULATED,
                         "reason": f"{lc.get('test')} is already in the bloodwork ({lc.get('state')}); its result decided this card, so there is no test-first choice left to price"})
            continue
        blind_m, blind_basis, blind_src = _card_cost(c)
        if blind_m is None:
            rows.append({**row, "status": STATUS_NOT_CALCULATED, "reason": "the card carries no monthly cost"})
            continue
        inputs = [_inp("Product, bought blind (monthly)", blind_m, "USD/month", blind_basis, blind_src, "retail 2026-10")]
        tests = [_test_input(code, econ) for code in spec.get("test_codes") or ()]
        if not tests or any(t is None for t in tests):
            rows.append({**row, "inputs": inputs, "status": STATUS_NOT_CALCULATED,
                         "reason": "the confirming test has no recorded price"})
            continue
        inputs += tests
        test_cost = sum(t["value"] for t in tests)
        if spec.get("if_need_product") == "same":
            need_m, need_basis, need_src = blind_m, blind_basis, blind_src
        else:
            need_m, need_src = _price_of(spec.get("if_need_product", ""), products)
            need_basis = BASIS_SOURCED if need_m is not None else BASIS_DEFAULT
        if need_m is None:
            rows.append({**row, "inputs": inputs, "status": STATUS_NOT_CALCULATED,
                         "reason": "the product bought after a positive test has no sourced price"})
            continue
        extra = 0.0
        for x in spec.get("extra_tests") or ():
            t = _test_input(x["code"], econ, x.get("label"))
            p = _num(x.get("probability"))
            if t is None or p is None:
                rows.append({**row, "inputs": inputs, "status": STATUS_NOT_CALCULATED,
                             "reason": f"the follow-up test {x.get('code')} or the share who need it is not recorded"})
                break
            inputs += [t, _inp(x.get("probability_name", "P(follow-up test)"), p, "proportion", x.get("probability_basis", BASIS_SOURCED),
                               x.get("probability_source", ""), note=x.get("probability_note", ""))]
            # `then_product`: everyone sent for the follow-up test is counted as then buying the product (an upper bound on test-first)
            extra += p * (t["value"] + (MONTHS * need_m if x.get("then_product") else 0.0))
        else:
            inputs.append(_inp(f"Product after a test that shows a need (monthly): {spec.get('if_need_label', '')}".rstrip(": "),
                               need_m, "USD/month", need_basis, need_src, "retail 2026-10", spec.get("if_need_note", "")))
            prev, why = _prevalence(spec, sex, age)
            res = compare_strategies(monthly_blind=blind_m, test_cost=test_cost, monthly_if_need=need_m,
                                     p_need=prev["value"] if prev else None, extra_tests=extra)
            if prev is None:
                rows.append({**row, "inputs": inputs, "result": res, "status": STATUS_NOT_CALCULATED,
                             "reason": f"break-even computed; the expected cost of testing first is not, because {why}"})
                continue
            inputs.append(prev)
            st = _status(inputs)
            sens = _sensitivity(spec, econ, blind_m, test_cost, need_m, prev["value"], extra, res)
            rows.append({**row, "inputs": inputs, "result": res, "status": st, "sensitivity": sens,
                         "reason": "" if st in EVIDENCE_SUPPORTED else "one or more inputs is a " + RESEARCH_LABEL})
    for r in rows:
        r["tier"] = tier_of(r["status"])
    return rows


# ── 2. priced decisions ───────────────────────────────────────────────────────────────────────────────────────────────

def _decision(decision_id: str, title: str, kind: str, trigger: str, *, status: str, reason: str = "", inputs=None,
              cost_intervention: float | None = None, cost_comparator: float | None = None, scope: str = "",
              not_calculated_parts=(), effect=None, alternative: str = "", source_ids=()) -> dict:
    inc = None if cost_intervention is None or cost_comparator is None else round(incremental_cost(cost_intervention, cost_comparator), 2)
    return {"kind": KIND_DECISION, "decision_id": decision_id, "title": title, "decision_kind": kind, "trigger": trigger,
            "alternative": alternative, "effect": effect, "inputs": list(inputs or []), "status": status, "tier": tier_of(status),
            "reason": reason, "scope": scope, "not_calculated_parts": list(not_calculated_parts),
            "cost_intervention": _r(cost_intervention), "cost_comparator": _r(cost_comparator), "incremental_cost": inc,
            "incremental_qaly": None, "nmb": None, "source_ids": list(source_ids)}


def _k2_rows(result: dict, econ: dict, products: dict) -> list[dict]:
    """K2 with a vitamin K antagonist: an AVOID decision (keep the D3, drop the K2)."""
    from wellness.supplements import _price_at_dose
    spec = econ.get("k2_vka") or {}
    intel = result.get("intelligence") or {}
    hits = [d for d in result.get("withheld_for_drugs") or [] if d.get("id") == "k2_vka"]
    watch = [w for w in intel.get("class_watchlist") or [] if w.get("id") == "k2_vka"]
    cards = [c for t in POSITIVE_TIERS for c in ((result.get("tiers") or {}).get(t) or [])]
    if hits:
        card = next((c for c in cards if c.get("product_id") == "vitamin_d3_only"), None)
        listed = ", ".join(sorted({str(d.get("drug")) for d in hits}))
        trigger = f"you listed {listed} ({', '.join(sorted({str(d.get('listed_as', '')) for d in hits}))}): realized now"
    elif watch:
        card = next((c for c in cards if c.get("product_id") == "vitamin_d3_k2"), None)
        trigger = "no vitamin K antagonist listed: value IF one is started (per exposure; no prescription probability applied)"
    else:
        return []
    if card is None:
        return []
    iu = max([_num(n.get("high")) or 0 for n in card.get("nutrients") or [] if n.get("nutrient") == "vitamin_d"] or [0])
    k2_m, k2_src = _price_of("vitamin_d3_k2", products)
    d3_price = (products.get("lab_vitamin_d3") or {}).get("price") or {}
    at = _price_at_dose(d3_price, iu) if iu and d3_price.get("sourced") else None
    did = "benefit:supplement:k2_vka_avoidance"
    title = "Vitamin D3 without K2 for someone on a vitamin K antagonist"
    if k2_m is None or at is None:
        return [_decision(did, title, "avoid", trigger, status=STATUS_NOT_CALCULATED,
                          reason="the D3+K2 or the D3-only product price is not recorded at this dose")]
    p_ev = spec.get("p_inr_change") or {}
    n_inr = spec.get("extra_inr_tests_per_event") or {}
    inr_cost = sum(_num((econ.get("tests") or {}).get(c, {}).get("price_usd")) or 0 for c in spec.get("inr_test_codes") or ())
    inputs = [
        _inp("D3 + K2 product (monthly)", k2_m, "USD/month", BASIS_SOURCED, k2_src, "retail 2026-10"),
        _inp(f"Alternative: D3 alone at {iu:,.0f} IU/day, whole 2,000 IU units (monthly)", round(at[0], 2), "USD/month", BASIS_SOURCED,
             "US retail median of the lab_vitamin_d3 listings bought as whole units at this dose, product_evidence.json", "retail 2026-10"),
        _inp("E: share of the K2-attributable INR change removed by leaving K2 out", 1.0, "proportion", BASIS_SOURCED,
             "owner's linked-evidence rule 2026-10-01: an AVOID decision takes E = 1 (removing the substance removes its effect)"),
    ]
    p = _num(p_ev.get("value"))
    n = _num(n_inr.get("value"))
    nc = [f"clotting (thrombosis) events from an INR pushed down by K2, and bleeding after a warfarin dose raised to offset K2 and "
          f"then K2 stopped: {spec.get('clot_reason', 'not priced: no per-exposure event rate is recorded')}",
          "QALYs: " + spec.get("qaly_reason", "no measured utility for anticoagulation-monitoring attendance (shared_cost_registry.UNMEASURED_UTILITIES)")]
    if p is None or not inr_cost:
        return [_decision(did, title, "avoid", trigger, status=STATUS_NOT_CALCULATED, inputs=inputs,
                          reason="the measured share of people whose INR moves on K2, or the INR test price, is not recorded",
                          not_calculated_parts=nc, alternative="vitamin D3 alone")]
    inputs.append(_inp(p_ev.get("name", "P(INR moves | MK-7 on a VKA)"), p, "proportion", p_ev.get("basis", BASIS_SOURCED),
                       p_ev.get("source", ""), note=p_ev.get("note", "")))
    for c in spec.get("inr_test_codes") or ():
        ti = _test_input(c, econ)
        if ti is not None:
            inputs.append({**ti, "name": "INR check: " + ti["name"]})
    if n is None:
        n = _num(n_inr.get("default")) or 1.0
        inputs.append(_inp("Extra INR checks per K2-induced INR change", n, "tests", BASIS_DEFAULT, "", note=n_inr.get("missing_reason", "")))
    else:
        inputs.append(_inp("Extra INR checks per K2-induced INR change", n, "tests", n_inr.get("basis", BASIS_SOURCED), n_inr.get("source", "")))
    # one year on the product; avoided events enter the COMPARATOR arm (econ.pathway.incremental_cost); E = 1 leaves no residual
    e = 1.0
    comparator = MONTHS * k2_m + p * n * inr_cost
    intervention = MONTHS * at[0] + (1.0 - e) * p * n * inr_cost
    st = _status(inputs)
    return [_decision(did, title, "avoid", trigger, status=st, inputs=inputs, cost_intervention=intervention, cost_comparator=comparator,
                      scope="costs over one year on the product: the product price difference and the extra INR checks avoided",
                      reason="" if st in EVIDENCE_SUPPORTED else "one or more inputs is a " + RESEARCH_LABEL,
                      not_calculated_parts=nc, effect=1.0, alternative="vitamin D3 alone",
                      source_ids=spec.get("source_ids", []))]


def _withheld_rows(result: dict, econ: dict, products: dict) -> list[dict]:
    """AVOID decisions on a genotype-selected product the safety layer withheld: the HFE iron gate (carrier panel or HFE unread),
    and the whole-gene blocks (HFE, CYP24A1, G6PD, BTD and the treatable conditions). One row per decision id."""
    spec = econ.get("withheld") or {}
    genes = result.get("safety") or {}
    notes = [r for r in result.get("informational") or [] if r.get("decision") in ("withheld_by_hfe", "withheld_by_safety")]
    out: dict[str, dict] = {}
    for gene, st in genes.items():
        if (st or {}).get("state") != "triggered":
            continue
        blocks = set((st or {}).get("blocks") or ())
        mine = [r for r in notes if r.get("decision") == "withheld_by_safety" and blocks & set(r.get("removed_by") or ())]
        # a treatable condition's product is replaced by a clinician-directed treatment: its alternative is not free
        gs = {**({"alternative_priced": False, "alternative": "the clinician-directed treatment on the card"}
                 if (st or {}).get("group") == "treatable" else {}), **(spec.get(gene) or {})}
        did = gs.get("decision_id") or f"benefit:supplement:safety:{gene.lower()}"
        nc = [gs.get("harm", "the harm the block avoids: not priced; an event rate per exposure was not researched in this pass")
              + "".join(_iron_units(r, gs) for r in mine[:1])]
        model = gs.get("econ_model")
        tail = (f" The condition itself is modeled in {model}; it is not priced again here (one benefit, one booking)." if model else "")
        if not mine:
            out.setdefault(did, _decision(did, f"{gene}: whole-gene result, no product withheld", "avoid", "the whole-gene safety screen triggered",
                                          status=STATUS_NOT_CALCULATED, reason="no genotype-selected product was withheld here, so the "
                                          "decision has no cost to price." + tail, not_calculated_parts=nc))
            continue
        out.setdefault(did, _avoid_row(did, gene, mine, gs, products, "the whole-gene safety screen triggered", nc, tail))
    for r in notes:
        if r.get("decision") != "withheld_by_hfe":
            continue
        gs = spec.get("HFE") or {}
        known = r.get("hfe_basis") == "genotype"
        nc = [gs.get("harm", "the harm the gate avoids: not priced; an event rate per exposure was not researched in this pass") + _iron_units(r, gs)]
        if known:
            did = gs.get("decision_id") or "benefit:supplement:safety:hfe"
            out.setdefault(did, _avoid_row(did, "HFE", [r], gs, products, "the carrier panel reports an HFE genotype that withholds iron", nc, ""))
            continue
        did = "benefit:supplement:hfe_iron_gate_unread"
        m, src = _price_of(r.get("product_id") or "", products)
        panel = econ.get("iron_panel") or {}
        pv = _num(panel.get("price_usd"))
        inputs = []
        if m is not None:
            inputs.append(_inp("Withheld iron product (monthly)", m, "USD/month", BASIS_SOURCED, src, "retail 2026-10"))
        if pv is not None:
            inputs.append(_inp("Alternative's own cost: ferritin + iron + TIBC (the note asks for these first)", pv, "USD", BASIS_SOURCED,
                               panel.get("source", ""), panel.get("price_year")))
        out.setdefault(did, _decision(
            did, "Iron product withheld: HFE not read as clear", "avoid", "HFE was not read as clear in this file",
            status=STATUS_NOT_CALCULATED, inputs=inputs, alternative="iron panel first", not_calculated_parts=nc,
            reason=("the net value needs P(an iron-loading HFE genotype | HFE unread) and the harm per exposure; neither is measured"
                    + (f". The known parts: the iron panel costs ${pv:,.2f}; iron indices within range would let the product be taken, "
                       "so its cost is not counted as avoided" if pv is not None else ""))))
    return list(out.values())


def _iron_units(card: dict, gs: dict) -> str:
    """For a withheld iron product: the extra iron it would put in per year, in phlebotomy units, from a measured absorption
    fraction and the guideline's iron per unit. A quantity, not a price: the phlebotomy unit price is what is missing."""
    ab, per = gs.get("absorption") or {}, gs.get("iron_per_unit_mg") or {}
    a, u = _num(ab.get("value")), _num(per.get("value"))
    if card.get("family") != "iron" or a is None or not u:
        return ""
    from wellness.supplements import PRODUCTS
    mg = max([_num(n.get("high")) or 0 for n in (PRODUCTS.get(card.get("product_id") or "") or {}).get("nutrients", [])
              if n.get("nutrient") == "iron"] or [0])
    if not mg:
        return ""
    units = mg * 365 * a / u
    return (f". Derived quantity, not priced: {mg:g} mg/day x 365 x {a:.1%} absorbed ({ab.get('source', '')}) / {u:g} mg of iron per unit "
            f"of blood ({per.get('source', '')}) = about {units:.1f} extra phlebotomy units a year; {gs.get('unit_price_reason', 'the unit price is not sourced')}")


def _avoid_row(did: str, gene: str, withheld: list[dict], gs: dict, products: dict, trigger: str, nc: list[str], tail: str) -> dict:
    """Withholding a product whose alternative is simply not taking it (E = 1): cost only, sourced, the health term NOT CALCULATED.
    Where the alternative is a clinician-directed treatment with no price, the alternative's own cost is unknown and the row is
    NOT CALCULATED (the alternative's cost always counts)."""
    names = ", ".join(sorted({str(r.get("withheld_product") or r.get("name")) for r in withheld}))
    title = f"{gene}: {names} withheld"
    if gs.get("alternative_priced") is False:
        return _decision(did, title, "avoid", trigger, status=STATUS_NOT_CALCULATED, alternative=gs.get("alternative", "clinician-directed treatment"),
                         reason=(f"the alternative is {gs.get('alternative', 'a clinician-directed treatment')}: its agent, dose and route are the "
                                 "treating clinician's (the card sets no dose), and its cost was not researched in this pass (the condition notes "
                                 "record treatments, not costs); without the alternative's own cost the decision cannot be priced." + tail),
                         not_calculated_parts=nc)
    inputs, monthly = [], 0.0
    for r in withheld:
        m, src = _price_of(r.get("product_id") or "", products)
        if m is None:
            return _decision(did, title, "avoid", trigger, status=STATUS_NOT_CALCULATED,
                             reason=f"the withheld product {r.get('product_id')} has no sourced price." + tail, not_calculated_parts=nc)
        inputs.append(_inp(f"Withheld product: {r.get('withheld_product') or r.get('name')} (monthly)", m, "USD/month", BASIS_SOURCED, src, "retail 2026-10"))
        monthly += m
    inputs.append(_inp("E: share of the product's exposure removed by withholding it", 1.0, "proportion", BASIS_SOURCED,
                       "owner's linked-evidence rule 2026-10-01: an AVOID decision takes E = 1"))
    inputs.append(_inp("Alternative's own cost: " + gs.get("alternative", "the product is not taken"), 0.0, "USD", BASIS_SOURCED,
                       gs.get("alternative_source", "the withheld note: the product is not offered and nothing replaces it")))
    return _decision(did, title, "avoid", trigger, status=STATUS_VERIFIED, inputs=inputs, cost_intervention=0.0, cost_comparator=MONTHS * monthly,
                     alternative=gs.get("alternative", "the product is not taken"), effect=1.0,
                     scope="cost only: one year of the withheld product; the health term is NOT CALCULATED and would add to it" + tail,
                     not_calculated_parts=nc, source_ids=gs.get("source_ids", []))


_NOT_PRICED_SEVERITY = {
    "separate": "a timing instruction (take them hours apart): no event to price",
    "monitor": "a monitoring note: not priced in this pass (its sources were not searched for a measured event rate and an event cost)",
}


_LABEL_BASIS = {"Published": BASIS_SOURCED, "Derived from published": BASIS_DERIVED, "Estimated": BASIS_DEFAULT}


def _items_cost(items, costs: dict) -> tuple[float, list[dict]]:
    """The 2026 cost of a list of (cost key, count), each restated from its price year by CPI-U medical care, with its inputs."""
    from econ.parameters import currency as _currency
    total, inputs = 0.0, []
    for key, n in items or ():
        c = costs[key]
        usd = float(_currency.usd(float(c["usd"]), int(c["year"])))
        total += usd * float(n)
        inputs.append(_inp(f"{key} x {n:g} (restated from {c['year']})", round(usd, 2), "USD 2026", _LABEL_BASIS.get(c["label"], BASIS_DEFAULT),
                           c["source"], c["year"]))
    return total, inputs


def priced_interaction(rid: str, title: str, kind: str, trigger: str, prices: dict) -> dict | None:
    """RC2: an interaction decision priced from `interaction_prices.json`, labeled, instead of NOT CALCULATED. `expected`: E x P x the
    event cost against the cost of acting; `if_event`: E x the event cost, the value IF the event occurs; `null`/`benefit`: zero harm
    priced, the measured result named. Incremental cost = acting - the comparator's expected event cost (negative = cheaper)."""
    spec = (prices.get("prices") or {}).get(rid)
    if spec is None:
        return None
    costs, events, acts = prices.get("costs") or {}, prices.get("events") or {}, prices.get("acts") or {}
    act = acts.get(spec.get("act") or "none") or {"items": []}
    act_cost, act_inputs = _items_cost(act.get("items"), costs)
    label = spec.get("label") or "Estimated"
    srcs = list(spec.get("sources") or ())
    own = _LABEL_BASIS.get(label, BASIS_DEFAULT)
    head = f"{label}: {spec.get('basis', '')}"
    if spec["kind"] in ("null", "benefit"):
        what = "no harm measured" if spec["kind"] == "null" else "the combination helped in a trial"
        inputs = [_inp("Excess harm priced", 0.0, "USD", own, "; ".join(srcs)), *act_inputs]
        return _decision(f"benefit:supplement:interaction:{rid}", title, kind, trigger, status=_status(inputs), inputs=inputs,
                         cost_intervention=act_cost, cost_comparator=0.0, scope=f"{what}: no harm is priced; the cost of acting is shown",
                         reason=head, effect=0.0, source_ids=srcs)
    ev = events[spec["event"]]
    ev_cost, ev_inputs = _items_cost(ev.get("items"), costs)
    e = float(spec.get("e", 1.0))
    inputs = [*ev_inputs, _inp("E: share of the event acting removes", e, "proportion", _LABEL_BASIS.get(label, BASIS_DEFAULT), "; ".join(srcs))]
    if spec["kind"] == "expected":
        p = float(spec["p"])
        inputs.insert(0, _inp("P(event) per exposed course, without acting", p, "probability", _LABEL_BASIS.get(label, BASIS_DEFAULT), "; ".join(srcs)))
        comp, scope = p * e * ev_cost, f"per exposed course: {ev['basis']}"
    else:
        # no event rate is printed, so the figure rests on an unmeasured chance: a research figure whatever its other inputs
        inputs.insert(0, _inp("Chance the event occurs: not printed", None, "probability", BASIS_DEFAULT, ""))
        comp, scope = e * ev_cost, f"value IF the event occurs (no event rate is printed): {ev['basis']}"
    return _decision(f"benefit:supplement:interaction:{rid}", title, kind, trigger, status=_status(inputs + act_inputs),
                     inputs=inputs + act_inputs, cost_intervention=act_cost, cost_comparator=comp, scope=scope + "; 2026 dollars; not in any total", reason=head,
                     effect=e, source_ids=srcs)


def _interaction_rows(result: dict, econ: dict, prices: dict | None = None) -> list[dict]:
    intel = result.get("intelligence") or {}
    priced = {"k2_vka"}
    out = []
    seen = set()
    for src, rows in (("stated drug", intel.get("drug_interactions") or []), ("drug class (none listed)", intel.get("class_watchlist") or []),
                      ("nutrient pair", intel.get("nutrient_interactions") or []), ("pharmacogenomic flag", intel.get("pgx_flags") or [])):
        for d in rows:
            rid = d.get("id") or ""
            key = (rid, d.get("drug_generic") or d.get("drug_class_key") or d.get("gene") or "")
            if rid in priced or key in seen:
                continue
            seen.add(key)
            sev = d.get("severity") or ("note" if src == "pharmacogenomic flag" else "")
            reason = (econ.get("interaction_reasons") or {}).get(rid) or _NOT_PRICED_SEVERITY.get(sev) or (
                "not priced in this pass: its sources were not searched for a measured event rate and an event cost, and a figure without them would be invented, not a default")
            what = d.get("drug") or d.get("drug_class") or d.get("b") or d.get("gene") or ""
            title = f"{d.get('supplement') or d.get('a', '')} with {what}".strip()
            priced_row = priced_interaction(rid, title, sev or "note", src, prices or {})
            out.append(priced_row or _decision(f"benefit:supplement:interaction:{rid}", title, sev or "note", src,
                                               status=STATUS_NOT_CALCULATED, reason=reason))
    return out


def decision_rows(result: dict, tables: dict | None = None) -> list[dict]:
    tables = tables or load_tables()
    econ, products = tables.get("econ") or {}, tables.get("products") or {}
    return (_k2_rows(result, econ, products) + _withheld_rows(result, econ, products)
            + _interaction_rows(result, econ, tables.get("prices") or {}))


# ── entry point ───────────────────────────────────────────────────────────────────────────────────────────────────────

def price_stack(result: dict, sex: str | None = None, tables: dict | None = None, age: float | None = None) -> dict:
    """`result` is `build_supplement_stack`'s output. Never raises: a failure returns status "unavailable" with the reason."""
    try:
        tables = tables or load_tables()
        if not tables.get("econ"):
            return {"status": "unavailable", "reason": "data/supplements/economics.json could not be read"}
        cards = [c for t in POSITIVE_TIERS for c in ((result.get("tiers") or {}).get(t) or [])]
        tf = test_first_rows(cards, tables, sex=sex, age=age)
        dec = decision_rows(result, tables)
        rows = tf + dec
        count = {t: sum(1 for r in rows if r["tier"] == t) for t in (TIER_EVIDENCE, TIER_RESEARCH, TIER_NOT_CALCULATED)}
        return {"status": "ok", "test_first": tf, "decisions": dec, "counts": count,
                "dollar_year": ("each figure in the dollars of its own inputs (CLFS administered rates, not deflated; retail prices read "
                                "October 2026); no figure carries a QALY and none is restated to the report's " + _py_label()),
                "not_summed": ("Not summed: a cost comparison over a year and a per-exposure decision value are different quantities, and "
                               "none of these figures enters the report's economic total."),
                "sources": (tables["econ"].get("sources") or {})}
    except Exception as e:  # noqa: BLE001 - the supplement page must render without this block
        return {"status": "unavailable", "reason": f"supplement economics failed ({type(e).__name__}: {e})"}


def log_line(econ: dict | None) -> str:
    """One line for the run log: counts and strategy choices only, no lab values."""
    if not econ or econ.get("status") != "ok":
        return f"unavailable ({(econ or {}).get('reason', 'not run')})"
    c = econ.get("counts") or {}
    picks = []
    for r in econ.get("test_first") or []:
        res = r.get("result") or {}
        picks.append(f"{r['marker']} {res.get('cheaper') or r['status'].lower()}")
    return (f"{c.get('evidence', 0)} evidence, {c.get('research', 0)} research, {c.get('not_calculated', 0)} not calculated"
            + (f"; test-first vs blind: {', '.join(picks)}" if picks else "") + " (cost comparisons, not health benefits; not summed)")


# ── the money the section can print, for the payload (2026-10-21) ──
# The report prints these figures from the supplement result, which the economics payload does not carry, so the parity audit could
# not tell a catalog price from a figure the renderer computed (26 unmatched in report.html on HG002). The payload now carries every
# dollar amount in the result, collected by walking the result itself, so a figure the dashboard prints cannot be missing from it.
import re as _re

_MONEY_KEY = _re.compile(r"(usd|cost|price|saving|blind|test_first|monthly|per_day|incremental)", _re.I)
_DOLLARS = _re.compile(r"\$\s?(\d[\d,]*(?:\.\d+)?)")


def money_figures(result) -> list[float]:
    """Every dollar amount in a supplement result: numbers under money-named keys, and `$` amounts inside its strings."""
    out: set[float] = set()

    def walk(o, key=""):
        if isinstance(o, dict):
            for k, v in o.items():
                walk(v, str(k))
        elif isinstance(o, (list, tuple)):
            for v in o:
                walk(v, key)
        elif isinstance(o, bool):
            return
        elif isinstance(o, (int, float)):
            if _MONEY_KEY.search(key) and not key.lower().endswith(("year", "years", "days", "months", "per_cent")):
                out.add(round(abs(float(o)), 2))
        elif isinstance(o, str):
            for m in _DOLLARS.finditer(o):
                out.add(round(float(m.group(1).replace(",", "")), 2))
    walk(result)
    return sorted(out)
