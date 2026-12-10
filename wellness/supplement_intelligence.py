# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stack intelligence for the supplement section.

Reads the POSITIVE-tier cards of a stack (essential / recommended / optional; contract in
the supplement-stack schema) and returns what a pharmacist would check before handing the stack over:
summed intake against the Tolerable Upper Intake Levels, a daily schedule with the spacing rules applied, interactions
with the drugs the person stated, class interactions worth knowing with no drug stated, nutrient-nutrient interactions,
pharmacogenomic flags, a retest plan, the daily pill load and the cost per day.

PURE FUNCTIONS. The only I/O is reading the three vendored JSON tables once (data/supplements/upper_limits.json,
interactions.json, timing_rules.json); the module makes no network calls. Every row in those tables carries a source.
Every number this module invents (clock times, some spacing intervals, retest intervals) is labeled in its table as a
GenomeLens default with no source, the way supplement_safety labels its G6PD cut-point.

ABSENCE IS NOT CLEARANCE. A drug the tables do not know is listed in `unmatched_drugs` and a note, never treated as
safe. A card whose amount is not stated, or whose unit is not recognized, is listed as uncounted on its nutrient row
and that row's status says so (`not_assessed`), so a missing number can never read as "ok".

Call (from wellness/supplements.py::build_supplement_stack, after the positive tiers are final):

    analyze_stack(positive_cards, current_drugs=[...], planned_drugs=[...], pgx_result=pgx_result,
                  sex=inferred_sex, age=age, pregnant=None)
"""
from __future__ import annotations

import json
import re
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data" / "supplements"
UL_PATH = DATA_DIR / "upper_limits.json"
INTERACTIONS_PATH = DATA_DIR / "interactions.json"
TIMING_PATH = DATA_DIR / "timing_rules.json"

POSITIVE_TIERS = ("essential", "recommended", "optional")
DAYS_PER_MONTH = 30.4

STATUS_OK, STATUS_NEAR, STATUS_OVER, STATUS_NO_UL = "ok", "near", "over", "no_ul"
#: the amount, the unit or the age band needed to grade the row is missing. Never shown as ok.
STATUS_NOT_ASSESSED = "not_assessed"

SEVERITY_ORDER = {"avoid": 0, "caution": 1, "separate": 2, "monitor": 3}
ANY_SUBSTANCE = "*"


# ── tables ────────────────────────────────────────────────────────────────────────────────────────────────────────────

@lru_cache(maxsize=None)
def _load_json(path: str) -> dict:
    return json.loads(Path(path).read_text())


def load_tables() -> dict:
    """The three vendored tables, read once per process."""
    return {"ul": _load_json(str(UL_PATH)), "ix": _load_json(str(INTERACTIONS_PATH)),
            "timing": _load_json(str(TIMING_PATH))}


def _resolve_sources(table: dict, ids) -> list[dict]:
    reg = table.get("sources") or {}
    out = []
    for i in ids or ():
        s = reg.get(i)
        if s:
            out.append({"id": i, "citation": s.get("citation"), "url": s.get("url"), "pmid": s.get("pmid"),
                        "verified": bool(s.get("verified")), "kind": s.get("kind")})
    return out


def _with_sources(row: dict, table: dict, ids) -> dict:
    srcs = _resolve_sources(table, ids)
    row["source"] = srcs[0] if srcs else None
    row["sources"] = srcs
    return row


# ── small, total helpers (never raise on junk) ───────────────────────────────────────────────────────────────────────

def _key(s) -> str:
    """Normalize a nutrient / family / product key: lower case, spaces, slashes and hyphens to underscores."""
    s = str(s or "").strip().lower()
    s = re.sub(r"[\s\-/]+", "_", s)
    return re.sub(r"[^a-z0-9_]", "", s)


def _unit(u) -> str:
    u = str(u or "").strip().lower().replace("µ", "mc").replace("μ", "mc")
    u = re.sub(r"\s+", "_", u)
    return {"ug": "mcg", "micrograms": "mcg", "microgram": "mcg", "milligrams": "mg", "milligram": "mg",
            "grams": "g", "gram": "g", "international_units": "iu", "i.u.": "iu"}.get(u, u)


def _num(x) -> float | None:
    if isinstance(x, bool):
        return None
    if isinstance(x, (int, float)):
        return float(x) if x == x else None          # NaN guard
    try:
        return float(str(x).replace(",", "").strip())
    except (TypeError, ValueError):
        return None


def _round(x: float | None, nd: int = 2):
    if x is None:
        return None
    r = round(float(x), nd)
    return int(r) if r == int(r) else r


def _name(card: dict, i: int) -> str:
    n = card.get("name") if isinstance(card, dict) else None
    return str(n).strip() if n else f"Unnamed product {i + 1}"


def _text(x) -> str:
    return "" if x is None else str(x)


def _positive_cards(cards) -> list[dict]:
    """Cards the engine reads: dicts whose tier is positive (a card with no tier is kept; an avoid card is not)."""
    out = []
    for c in cards or ():
        if not isinstance(c, dict):
            continue
        tier = c.get("tier")
        if tier is not None and str(tier).lower() not in POSITIVE_TIERS:
            continue
        out.append(c)
    return out


def _norm_sex(sex) -> str | None:
    s = str(sex or "").strip().lower()
    return s if s in ("male", "female") else None


def _join(names) -> str:
    names = [n for n in names if n]
    return names[0] if len(names) == 1 else "; ".join(names)


# ── nutrients and substances: what a card contains ───────────────────────────────────────────────────────────────────

def _alias_map(ul: dict) -> dict:
    amap: dict[str, str] = {}
    for k, spec in (ul.get("nutrients") or {}).items():
        amap[_key(k)] = k
    for k, spec in (ul.get("nutrients") or {}).items():
        for a in spec.get("aliases") or ():
            amap.setdefault(_key(a), k)
    return amap


def _nutrient_key(name, ul: dict, amap: dict | None = None) -> str | None:
    k = _key(name)
    if not k:
        return None
    return (amap if amap is not None else _alias_map(ul)).get(k)


def _card_nutrients(card: dict) -> list:
    n = card.get("nutrients")
    return n if isinstance(n, list) else []


def _substances(card: dict, ix: dict, ul: dict, amap: dict | None = None) -> set[str]:
    """Substance keys a card contains, from its family, product_id, nutrient list and name markers (interactions.json
    `substances`). A vitamin D3 + K2 product is vitamin_d AND vitamin_k, whatever its family says."""
    amap = amap if amap is not None else _alias_map(ul)
    found: set[str] = set()
    fam = _key(card.get("family"))
    pid = _key(card.get("product_id"))
    name = _text(card.get("name")).lower()
    nut_keys = {k for k in (_nutrient_key(n.get("nutrient"), ul, amap) for n in _card_nutrients(card) if isinstance(n, dict)) if k}
    for sub, m in (ix.get("substances") or {}).items():
        if fam and fam in (m.get("families") or ()):
            found.add(sub)
        elif pid and any(t in pid for t in (m.get("product_id_tokens") or ())):
            found.add(sub)
        elif nut_keys & set(m.get("nutrients") or ()):
            found.add(sub)
        elif name and any(re.search(p, name) for p in (m.get("name_patterns") or ())):
            found.add(sub)
    return found


# ── upper limits ──────────────────────────────────────────────────────────────────────────────────────────────────────

def _to_unit(amount: float, unit, spec: dict, ul: dict) -> float | None:
    """`amount` in `unit` expressed in the nutrient's own unit, or None when the unit is not recognized."""
    u, cu = _unit(unit), _unit(spec.get("unit"))
    if not u:
        return None
    if u == cu:
        return amount
    conv = {_unit(k): v for k, v in (spec.get("convert") or {}).items()}
    if u in conv:
        return amount * float(conv[u])
    mass = {_unit(k): float(v) for k, v in (ul.get("mass_units_to_mcg") or {}).items()}
    if u in mass and cu in mass:
        return amount * mass[u] / mass[cu]
    return None


def _ul_value(spec: dict, age: float | None, pregnant: bool) -> tuple[float | None, str]:
    """(UL, note). Age unknown: the LOWEST adult (19+) band, so an unknown age never reads safer than it is."""
    bands = (spec.get("pregnancy_bands") if pregnant else None) or spec.get("bands") or []
    note = ""
    if pregnant and not spec.get("pregnancy_bands"):
        note = "no pregnancy-specific UL in the table: the general band is used"
    if not bands:
        return None, "no UL band in the table"
    if age is None:
        adult = [b for b in bands if (b.get("age_min") or 0) >= 19] or bands
        vals = {float(b["ul"]) for b in adult}
        ul_v = min(vals)
        if len(vals) > 1:
            note = f"age not stated: the lowest adult UL ({_round(ul_v)} {spec.get('unit')}) is used"
        return ul_v, note
    for b in bands:
        lo, hi = b.get("age_min") or 0, b.get("age_max")
        if age >= lo and (hi is None or age < hi + 1):
            return float(b["ul"]), note
    if pregnant and spec.get("bands"):
        return _ul_value(spec, age, False)[0], f"no pregnancy band for age {age:g}: the general band is used"
    return None, f"no UL band for age {age:g}: the table covers ages 14 and over"


def upper_limit_rows(cards: list[dict], tables: dict, *, age: float | None = None, pregnant: bool = False) -> tuple[list[dict], list[str]]:
    """One row per nutrient the stack supplies: summed low/high per day against the UL for this age and state."""
    ul, ix = tables["ul"], tables["ix"]
    amap = _alias_map(ul)
    specs = ul.get("nutrients") or {}
    fam_sub = ul.get("family_substances") or {}
    near = float(ul.get("near_fraction", 0.8))
    rows: dict[str, dict] = {}
    notes: list[str] = []

    def row(key: str, label=None, unit=None) -> dict:
        if key not in rows:
            spec = specs.get(key, {})
            rows[key] = {"label": label or spec.get("label") or key, "unit": spec.get("unit") or unit,
                         "low": 0.0, "high": 0.0, "n_counted": 0, "contributors": [], "uncounted": [], "known": key in specs}
        return rows[key]

    for i, card in enumerate(cards):
        name = _name(card, i)
        stated: set[str] = set()
        for n in _card_nutrients(card):
            if not isinstance(n, dict):
                continue
            raw = n.get("nutrient")
            key = _nutrient_key(raw, ul, amap)
            if key is None:
                if _key(raw):
                    r = row("unlisted:" + _key(raw), label=str(raw), unit=n.get("unit"))
                    if name not in r["contributors"]:
                        r["contributors"].append(name)
                continue
            spec = specs[key]
            r = row(key)
            stated.add(key)
            if name not in r["contributors"]:
                r["contributors"].append(name)
            lo, hi = _num(n.get("low")), _num(n.get("high"))
            lo, hi = (lo if lo is not None else hi), (hi if hi is not None else lo)
            if lo is None:
                r["uncounted"].append({"product": name, "reason": "amount not stated"})
                continue
            lo_c, hi_c = _to_unit(lo, n.get("unit"), spec, ul), _to_unit(hi, n.get("unit"), spec, ul)
            if lo_c is None or hi_c is None:
                r["uncounted"].append({"product": name, "reason": f"unit '{n.get('unit')}' not recognized for {spec.get('label')}"})
                continue
            r["low"] += min(lo_c, hi_c)
            r["high"] += max(lo_c, hi_c)
            r["n_counted"] += 1
        # A product the card does not quantify still belongs on its nutrient's row: its family, product id or name says
        # what it is. A UL nutrient with no stated amount is UNCOUNTED (never silently ok); a no-UL substance is listed.
        implied = set()
        f = fam_sub.get(_key(card.get("family")))
        if f:
            implied.add(f)
        for sub in _substances(card, ix, ul, amap):
            k = (ix.get("substances") or {}).get(sub, {}).get("ul_nutrient")
            if k:
                implied.add(k)
        for key in sorted(implied - stated):
            if key not in specs:
                continue
            r = row(key)
            if name not in r["contributors"]:
                r["contributors"].append(name)
            if not specs[key].get("no_ul"):
                r["uncounted"].append({"product": name, "reason": "the card states no amount for this nutrient"})

    out = []
    for key, r in rows.items():
        spec = specs.get(key, {})
        ul_v, band_note = None, ""
        if not r["known"]:
            status, basis = STATUS_NOT_ASSESSED, "not in the GenomeLens upper-limit table, so not graded"
        elif spec.get("no_ul"):
            status, basis = STATUS_NO_UL, spec.get("ul_basis", "no UL established")
        else:
            ul_v, band_note = _ul_value(spec, age, pregnant)
            basis = spec.get("ul_basis", "")
            if ul_v is None or r["n_counted"] == 0:
                status = STATUS_NOT_ASSESSED
            elif r["high"] > ul_v:
                status = STATUS_OVER
            elif r["high"] >= near * ul_v:
                status = STATUS_NEAR
            else:
                status = STATUS_OK
        counted = r["n_counted"] > 0
        pct = _round(100.0 * r["high"] / ul_v, 1) if (ul_v and counted) else None
        note_bits = [b for b in (band_note,) if b]
        if r["uncounted"]:
            note_bits.append("not counted: " + "; ".join(f"{u['product']} ({u['reason']})" for u in r["uncounted"]))
        if spec.get("ul_scope") == "total" and counted and status in (STATUS_OK, STATUS_NEAR):
            note_bits.append("the UL counts food too; this total is supplements only")
        if len(r["contributors"]) > 1 and r["known"]:
            note_bits.append(f"{len(r['contributors'])} products supply {spec.get('label', key)}")
        srcs = _resolve_sources(ul, spec.get("sources"))
        out.append({
            "nutrient": key if r["known"] else key.split(":", 1)[-1], "label": r["label"], "unit": r["unit"],
            "stack_low": _round(r["low"]) if counted else None, "stack_high": _round(r["high"]) if counted else None,
            "ul": _round(ul_v) if ul_v is not None else None, "ul_basis": basis, "ul_scope": spec.get("ul_scope"),
            "ul_source": srcs[0] if srcs else None, "ul_sources": srcs,
            "pct_of_ul_high": pct, "status": status, "contributors": list(r["contributors"]),
            "uncounted": list(r["uncounted"]), "reference_limit": spec.get("reference_limit"),
            "note": "; ".join(note_bits),
        })
        if status == STATUS_OVER:
            notes.append(f"{r['label']}: the stack supplies up to {_round(r['high'])} {r['unit']}/day, above the UL of "
                         f"{_round(ul_v)} {r['unit']} ({pct}% of it).")
        if r["uncounted"] and not spec.get("no_ul") and r["known"]:
            notes.append(f"{r['label']}: " + "; ".join(f"{u['product']} not counted ({u['reason']})" for u in r["uncounted"])
                         + ", so the total may be higher than shown.")
        if band_note.startswith("age not stated"):
            notes.append(f"{r['label']}: {band_note}.")
    order = {STATUS_OVER: 0, STATUS_NEAR: 1, STATUS_NOT_ASSESSED: 2, STATUS_OK: 3, STATUS_NO_UL: 4}
    out.sort(key=lambda x: (order.get(x["status"], 9), x["label"]))
    return out, notes


# ── drugs ─────────────────────────────────────────────────────────────────────────────────────────────────────────────

@lru_cache(maxsize=None)
def _drug_patterns(path: str) -> tuple:
    ix = _load_json(path)
    names = []
    for g, d in (ix.get("drugs") or {}).items():
        names.append((g.lower(), g))
        for b in d.get("brands") or ():
            names.append((str(b).lower(), g))
    names.sort(key=lambda t: -len(t[0]))
    pats = []
    for n, g in names:
        body = r"[\s\-/]+".join(re.escape(w) for w in re.split(r"[\s\-/]+", n) if w)
        pats.append((re.compile(r"(?<![a-z0-9])" + body + r"(?![a-z0-9])"), g))
    return tuple(pats)


def normalize_drugs(drugs, listed_as: str) -> list[dict]:
    """Each stated drug: the text as given and the generic(s) it names. Brand names map to generics ('Coumadin' ->
    warfarin); dose text and combination names are tolerated ('carbidopa/levodopa 25/100'). Already-normalized names
    (pipeline.intake_drugs output) pass through unchanged."""
    if isinstance(drugs, str):
        drugs = [drugs]
    pats = _drug_patterns(str(INTERACTIONS_PATH))
    out = []
    for raw in drugs or ():
        if raw is None:
            continue
        for part in re.split(r"[,;]", str(raw)):
            s = part.strip().lower()
            if not s:
                continue
            gens: list[str] = []
            for pat, g in pats:
                if g not in gens and pat.search(s):
                    gens.append(g)
            out.append({"listed": part.strip(), "generics": gens, "listed_as": listed_as})
    return out


def _merge_drugs(*lists) -> list[dict]:
    """One entry per generic (current wins the label, planned is added), plus every unmatched name."""
    by_gen: dict[str, dict] = {}
    unmatched: list[dict] = []
    for lst in lists:
        for d in lst:
            if not d["generics"]:
                if d["listed"].lower() not in {u["listed"].lower() for u in unmatched}:
                    unmatched.append(d)
                continue
            for g in d["generics"]:
                if g in by_gen:
                    if d["listed_as"] not in by_gen[g]["listed_as"]:
                        by_gen[g]["listed_as"].append(d["listed_as"])
                else:
                    by_gen[g] = {"generic": g, "listed": d["listed"], "listed_as": [d["listed_as"]]}
    return list(by_gen.values()) + [{"generic": None, "listed": u["listed"], "listed_as": [u["listed_as"]]} for u in unmatched]


def _class_label(ix: dict, c: str) -> str:
    return (ix.get("drug_classes") or {}).get(c, {}).get("label", c)


def drug_interaction_rows(subs: dict[str, list[str]], drugs: list[dict], ix: dict) -> list[dict]:
    """Rows for drugs the person listed. A row naming `drugs` beats the class row for those generics."""
    rows = []
    rules = ix.get("drug_interactions") or []
    all_names = sorted({n for names in subs.values() for n in names})
    for d in drugs:
        g = d.get("generic")
        if not g:
            continue
        classes = (ix.get("drugs") or {}).get(g, {}).get("classes") or []
        keys = list(subs) + ([ANY_SUBSTANCE] if all_names else [])
        for sub in keys:
            cands = [r for r in rules if r.get("substance") == sub and r.get("drug_class") in classes
                     and (not r.get("drugs") or g in r["drugs"])]
            specific = [r for r in cands if r.get("drugs")]
            use = specific or cands
            for r in use:
                names = all_names if sub == ANY_SUBSTANCE else subs[sub]
                rows.append(_with_sources({
                    "id": r["id"], "supplement": "all supplements in this stack" if sub == ANY_SUBSTANCE else _join(names),
                    "products": list(names), "substance": sub, "drug": d["listed"], "drug_generic": g,
                    "drug_class": _class_label(ix, r["drug_class"]), "drug_class_key": r["drug_class"],
                    "severity": r["severity"], "mechanism": r.get("mechanism", ""), "action": r.get("action", ""),
                    "separation": r.get("separation"), "interval_basis": r.get("interval_basis"),
                    "listed_as": ", ".join(d["listed_as"]),
                }, ix, r.get("sources")))
    rows.sort(key=lambda x: (SEVERITY_ORDER.get(x["severity"], 9), x["drug_generic"] or "", x["supplement"]))
    return rows


def class_watchlist_rows(subs: dict[str, list[str]], ix: dict, already: set[tuple[str, str]]) -> list[dict]:
    """Classes worth knowing about with no drug listed: one row per (substance in THIS stack, drug class), skipping
    pairs a listed drug already produced."""
    rules = [r for r in (ix.get("drug_interactions") or []) if r.get("watchlist")]
    all_names = sorted({n for names in subs.values() for n in names})
    examples: dict[str, list[str]] = {}
    for g, d in (ix.get("drugs") or {}).items():
        for c in d.get("classes") or ():
            examples.setdefault(c, []).append(g)
    groups: dict[tuple[str, str], list[dict]] = {}
    for r in rules:
        sub, c = r.get("substance"), r.get("drug_class")
        if sub != ANY_SUBSTANCE and sub not in subs:
            continue
        if sub == ANY_SUBSTANCE and not all_names:
            continue
        if (sub, c) in already:
            continue
        groups.setdefault((sub, c), []).append(r)
    out = []
    for (sub, c), rs in groups.items():
        general = [r for r in rs if not r.get("drugs")]
        pick = general[0] if general else rs[0]
        sev = min((r["severity"] for r in rs), key=lambda s: SEVERITY_ORDER.get(s, 9))
        action = pick.get("action", "")
        if not general and pick.get("drugs"):
            action = f"{', '.join(x.capitalize() for x in pick['drugs'])}: {action}"
        names = all_names if sub == ANY_SUBSTANCE else subs[sub]
        src_ids: list[str] = []
        for r in [pick] + [x for x in rs if x is not pick]:
            src_ids += [s for s in r.get("sources") or () if s not in src_ids]
        out.append(_with_sources({
            "id": pick["id"], "supplement": "all supplements in this stack" if sub == ANY_SUBSTANCE else _join(names),
            "products": list(names), "substance": sub, "drug_class": _class_label(ix, c), "drug_class_key": c,
            "examples": (pick.get("drugs") or examples.get(c, []))[:4], "severity": sev,
            "mechanism": pick.get("mechanism", ""), "action": action,
        }, ix, src_ids))
    out.sort(key=lambda x: (SEVERITY_ORDER.get(x["severity"], 9), x["drug_class"], x["supplement"]))
    return out


# ── nutrient-nutrient ─────────────────────────────────────────────────────────────────────────────────────────────────

def _ul_row(ul_rows: list[dict], nutrient: str) -> dict | None:
    return next((r for r in ul_rows if r.get("nutrient") == nutrient), None)


def nutrient_interaction_rows(subs: dict[str, list[str]], ul_rows: list[dict], ix: dict) -> list[dict]:
    out = []
    labels = {k: v.get("label", k) for k, v in (ix.get("substances") or {}).items()}
    for r in ix.get("nutrient_interactions") or []:
        if not all(s in subs for s in r.get("requires") or ()):
            continue
        qualifier = ""
        md = r.get("min_daily")
        if md:
            ur = _ul_row(ul_rows, md["nutrient"])
            hi = ur.get("stack_high") if ur else None
            if hi is not None and ur.get("unit") == md.get("unit") and hi < md["value"]:
                continue
            if hi is None:
                qualifier = f"Applies if the daily {md['nutrient']} dose is {md['value']} {md['unit']} or more (the card states no amount). "
        a, b = r["a"], r["b"]
        a_txt, b_txt = _join(subs.get(a, [])) or labels.get(a, a), _join(subs.get(b, [])) or labels.get(b, b.capitalize())
        if a_txt == b_txt:                               # one product supplies both (vitamin D3 + K2)
            a_txt, b_txt = f"{labels.get(a, a)} in {a_txt}", f"{labels.get(b, b)} in {b_txt}"
        out.append(_with_sources({
            "id": r["id"], "a": a_txt, "b": b_txt,
            "a_substance": a, "b_substance": b, "effect": qualifier + r.get("effect", ""), "action": r.get("action", ""),
        }, ix, r.get("sources")))
    return out


# ── pharmacogenomics ──────────────────────────────────────────────────────────────────────────────────────────────────

_CLASS_TO_CODE = {"pheno-pm": "PM", "pheno-im": "IM", "pheno-nm": "NM", "pheno-rm": "RM", "pheno-um": "UM"}


def _per_gene(pgx_result) -> dict:
    """pgx.analyze_pgx(...)["per_gene"], or the same shape rebuilt from `actionable_findings`; {} when absent."""
    if not isinstance(pgx_result, dict):
        return {}
    pg = pgx_result.get("per_gene")
    if isinstance(pg, dict) and pg:
        return pg
    out: dict[str, dict] = {}
    for f in pgx_result.get("actionable_findings") or ():
        if not isinstance(f, dict) or not f.get("gene"):
            continue
        code = _CLASS_TO_CODE.get(str(f.get("phenotype_class") or ""))
        if code is None:
            t = str(f.get("phenotype") or "").lower()
            code = "PM" if ("poor" in t or "high warfarin" in t) else "IM" if "intermediate" in t else None
        out.setdefault(f["gene"], {"phenotype": f.get("phenotype"), "phenotype_code": code})
    return out


def pgx_flag_rows(subs: dict[str, list[str]], pgx_result, drugs: list[dict], ix: dict) -> list[dict]:
    per_gene = _per_gene(pgx_result)
    if not per_gene:
        return []
    labels = {k: v.get("label", k) for k, v in (ix.get("substances") or {}).items()}
    vka_listed = any("vka" in (ix.get("drugs") or {}).get(d.get("generic") or "", {}).get("classes", []) for d in drugs)
    out = []
    for rule in ix.get("pgx_rules") or []:
        hits = []
        for gene in rule.get("genes") or ():
            g = per_gene.get(gene)
            if not isinstance(g, dict) or g.get("indeterminate") or g.get("phenotype_code") in (None, "IND"):
                continue
            if g.get("phenotype_code") in (rule.get("phenotype_codes") or ()):
                hits.append((gene, g.get("phenotype") or g.get("phenotype_code")))
        if not hits:
            continue
        for sub in rule.get("substances") or ():
            if sub not in subs:
                continue
            for gene, pheno in hits:
                note = rule["note"].format(gene=gene, phenotype=pheno, supplement=labels.get(sub, sub).lower())
                if vka_listed:
                    note += " You listed a warfarin-type anticoagulant, so this applies now: see the drug interactions."
                out.append(_with_sources({"id": rule["id"], "supplement": _join(subs[sub]), "substance": sub, "gene": gene,
                                          "phenotype": pheno, "note": note, "warfarin_listed": vka_listed},
                                         ix, rule.get("sources")))
    return out


# ── schedule ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def _minutes(clock: str) -> int:
    try:
        h, m = str(clock).split(":")
        return int(h) * 60 + int(m)
    except (ValueError, AttributeError):
        return 12 * 60


def _slot_for(card: dict, fam: str, timing: dict) -> tuple[str, str, list[str]]:
    """(slot, why, source ids): the card's own timing_slot, else a slot read from its timing text, else its family
    default, else any. The why is the family's sourced reason whenever the slot is the family's own."""
    slots = timing.get("slots") or {}
    frule = (timing.get("families") or {}).get(fam)
    ts = _key(card.get("timing_slot"))
    slot, origin_src = None, []
    if ts in slots or ts == "any":
        slot = ts
    else:
        t = _text(card.get("timing")).lower()
        for tr in timing.get("timing_text_rules") or ():
            if t and re.search(tr["pattern"], t):
                slot, origin_src = tr["slot"], list(tr.get("sources") or ())
                break
    if slot is None and frule:
        slot = frule["slot"]
    if slot is None:
        return "any", "No timing requirement is known for this product (GenomeLens default).", ["genomelens_default"]
    if frule and frule.get("slot") == slot:
        return slot, frule.get("why", ""), list(frule.get("sources") or ())
    why = f"Timing from the product card ({_text(card.get('timing')) or slot.replace('_', ' ')})."
    if frule:
        why += f" Usual timing for this product: {frule.get('why', '')}"
    srcs = list(frule.get("sources") or ()) if frule else []
    srcs += [s for s in origin_src if s not in srcs]
    return slot, why, srcs or ["genomelens_default"]


def _family_of(card: dict, subs_of_card: set[str], timing: dict) -> str:
    fam = _key(card.get("family"))
    fams = timing.get("families") or {}
    if fam in fams:
        return fam
    for s in sorted(subs_of_card):                    # a card with no family still schedules by what it contains
        if s in fams:
            return s
    return fam


def build_schedule(cards: list[dict], card_subs: list[set[str]], drugs: list[dict], tables: dict) -> dict:
    timing, ix = tables["timing"], tables["ix"]
    slots = timing.get("slots") or {}
    items: list[dict] = []
    for i, card in enumerate(cards):
        fam = _family_of(card, card_subs[i], timing)
        slot, why, srcs = _slot_for(card, fam, timing)
        items.append({"name": _name(card, i), "dose": _text(card.get("dose")) or "as labeled", "product_id": card.get("product_id"),
                      "family": fam, "subs": set(card_subs[i]), "slot": slot, "why": why, "sources": srcs, "fixed": False,
                      "kind": "supplement", "fallback": list(((timing.get("families") or {}).get(fam) or {}).get("fallback") or ())})
    # drug anchors (levothyroxine): fixed at the label time, so supplements move around them
    listed = {d.get("generic"): d for d in drugs if d.get("generic")}
    for g, a in (timing.get("drug_anchors") or {}).items():
        if g in listed:
            items.append({"name": a.get("name", g), "dose": a.get("dose", "as prescribed"), "product_id": None, "family": None,
                          "subs": set(), "slot": a["slot"], "why": a.get("why", ""), "sources": list(a.get("sources") or ()),
                          "fixed": True, "kind": "medicine", "generic": g, "fallback": []})
    # "any" items join an existing food or morning slot rather than adding a time of day
    used = {it["slot"] for it in items if it["slot"] != "any" and it["kind"] == "supplement"}
    order = [s for s in (timing.get("any_slot_order") or []) if s != "empty_stomach_morning"]
    target = next((s for s in order if s in used), order[0] if order else "with_breakfast")
    for it in items:
        if it["slot"] == "any":
            it["slot"] = target
            it["why"] = (it["why"] + f" Grouped with your {slots.get(target, {}).get('label', target).lower()} items so it is not a separate time of day.").strip()

    # spacing constraints: product pairs (timing_rules.separations) and listed-drug anchors (interactions with `anchor`)
    constraints = []
    for rule in timing.get("separations") or ():
        for ia in items:
            for ib in items:
                if ia is ib or rule["a"] not in ia["subs"] or rule["b"] not in ib["subs"]:
                    continue
                mover = ib if rule.get("move", "b") == "b" else ia
                constraints.append({"x": ia, "y": ib, "hours": float(rule["hours"]), "mover": mover, "why": rule.get("why", ""),
                                    "hours_basis": rule.get("hours_basis"), "src_table": timing, "sources": rule.get("sources"), "id": rule["id"]})
    for r in ix.get("drug_interactions") or ():
        anc = r.get("anchor")
        if not anc:
            continue
        anchor = next((it for it in items if it.get("generic") == anc), None)
        if anchor is None:
            continue
        for it in items:
            if it["kind"] == "supplement" and r.get("substance") in it["subs"]:
                sep = r.get("separation") or {}
                h = max(float(sep.get("drug_before_h") or 0), float(sep.get("drug_after_h") or 0))
                constraints.append({"x": anchor, "y": it, "hours": h, "mover": it, "why": r.get("action", ""),
                                    "hours_basis": r.get("interval_basis"), "src_table": ix, "sources": r.get("sources"), "id": r["id"]})

    def t(it) -> int:
        return _minutes(slots.get(it["slot"], {}).get("clock", "12:00"))

    def gap(a, b) -> int:                       # minutes apart on a 24-hour clock (bedtime to waking wraps)
        d = abs(t(a) - t(b))
        return min(d, 1440 - d)

    def ok_at(it, slot) -> bool:
        cur = it["slot"]
        it["slot"] = slot
        good = all(gap(c["x"], c["y"]) >= c["hours"] * 60 for c in constraints if it in (c["x"], c["y"]))
        it["slot"] = cur
        return good

    moved: dict[int, str] = {}
    moved_by: dict[int, str] = {}
    unresolved: set[int] = set()
    generic_fallback = ["evening", "bedtime", "with_largest_meal", "midday", "with_breakfast", "morning"]
    for _ in range(6):
        changed = False
        for c in constraints:
            if gap(c["x"], c["y"]) >= c["hours"] * 60:
                continue
            m = c["mover"]
            if m["fixed"]:
                m = c["y"] if c["x"] is m else c["x"]
            if m["fixed"]:
                unresolved.add(id(c))
                continue
            for s in [s for s in (m["fallback"] + generic_fallback) if s in slots and s != m["slot"]]:
                if ok_at(m, s):
                    moved.setdefault(id(m), m["slot"])
                    moved_by.setdefault(id(m), c["id"])
                    m["slot"] = s
                    changed = True
                    break
            else:
                unresolved.add(id(c))
        if not changed:
            break

    separations = []
    seen = set()
    for c in constraints:
        a, b = c["x"], c["y"]
        k = (c["id"], a["name"], b["name"])
        if k in seen:
            continue
        seen.add(k)
        g_h = gap(a, b) / 60.0
        status = "spaced" if g_h >= c["hours"] else "unresolved"
        mv = None
        for it in (a, b):
            if id(it) in moved and moved_by.get(id(it)) == c["id"]:
                mv = (f"{it['name']} moved from {slots.get(moved[id(it)], {}).get('label', moved[id(it)])} "
                      f"to {slots.get(it['slot'], {}).get('label', it['slot'])}")
                if status == "spaced":
                    status = "moved"
        separations.append(_with_sources({"a": a["name"], "b": b["name"], "hours": _round(c["hours"]), "why": c["why"],
                                          "hours_basis": c.get("hours_basis"), "status": status, "gap_hours": _round(g_h, 1),
                                          "moved": mv, "rule": c["id"]}, c["src_table"], c["sources"]))
    for it in items:
        if id(it) in moved:
            it["why"] = (f"Moved from {slots.get(moved[id(it)], {}).get('label', moved[id(it)]).lower()} to keep its spacing "
                         f"from other items in this stack. " + it["why"])
    # course drugs (antibiotics, bisphosphonates, orlistat): label spacing shown, not scheduled (dosing times vary)
    notes = []
    for r in drug_interaction_rows({s: [it["name"] for it in items if s in it["subs"]] for s in {x for it in items for x in it["subs"]}},
                                   drugs, ix):
        sep = r.get("separation")
        if r["severity"] == "separate" and sep and not (ix.get("drug_interactions") and any(
                x.get("id") == r["id"] and x.get("anchor") for x in ix["drug_interactions"])):
            before, after = sep.get("drug_before_h"), sep.get("drug_after_h")
            separations.append({**{k: r[k] for k in ("source", "sources")}, "a": r["drug"], "b": r["supplement"],
                                "hours": _round(max(float(before or 0), float(after or 0))),
                                "drug_before_h": before, "drug_after_h": after, "why": r["action"],
                                "hours_basis": r.get("interval_basis"), "status": "drug_timing", "gap_hours": None,
                                "moved": None, "rule": r["id"]})
            notes.append(f"{r['drug']}: {r['action']}")
    if any(x["status"] == "unresolved" for x in separations):
        notes.append("Some spacing could not be met within one day's slots; ask a pharmacist to set the times.")
    if any("iron" in it["subs"] for it in items):
        notes.append("Coffee and tea: keep them at least 2 hours after the iron (GenomeLens default interval), or move the "
                     "iron to bedtime if your coffee comes straight after waking.")
    if any("theanine" in it["subs"] for it in items):
        notes.append("L-theanine is placed with your morning coffee or tea because the studies tested it with caffeine; "
                     "without caffeine it can go any time.")

    by_slot: dict[str, list[dict]] = {}
    for it in items:
        by_slot.setdefault(it["slot"], []).append(it)
    out_slots = []
    for s in sorted(by_slot, key=lambda s: _minutes(slots.get(s, {}).get("clock", "12:00"))):
        meta = slots.get(s, {})
        out_slots.append({"slot": s, "label": meta.get("label", s), "clock": meta.get("clock"),
                          "items": [{"name": it["name"], "dose": it["dose"], "why": it["why"], "kind": it["kind"],
                                     "product_id": it["product_id"], "sources": _resolve_sources(timing, it["sources"])}
                                    for it in by_slot[s]]})
    notes.append("Clock times are a default day (waking 06:30, dinner 18:30, bed 22:30): shift them all by the same amount to fit yours.")
    return {"slots": out_slots, "separations": separations, "notes": notes}


# ── retest plan ───────────────────────────────────────────────────────────────────────────────────────────────────────

def retest_rows(cards: list[dict], card_subs: list[set[str]], ul_rows: list[dict], drugs: list[dict], tables: dict) -> list[dict]:
    timing, ix = tables["timing"], tables["ix"]
    names_by_sub: dict[str, list[str]] = {}
    for i, subs in enumerate(card_subs):
        for s in subs:
            names_by_sub.setdefault(s, []).append(_name(cards[i], i))
    listed_classes = {c for d in drugs if d.get("generic") for c in (ix.get("drugs") or {}).get(d["generic"], {}).get("classes", [])}
    out = []
    for r in timing.get("retest_rules") or ():
        related: list[str] = []
        when = r.get("when", "")
        if r.get("drug_class"):
            if r["drug_class"] not in listed_classes:
                continue
            need = r.get("substances")
            if need:
                related = sorted({n for s in need for n in names_by_sub.get(s, [])})
                if not related:
                    continue
        else:
            sub = r.get("substance")
            if sub not in names_by_sub:
                continue
            related = list(names_by_sub[sub])
            if r.get("requires_ul_over"):
                ur = _ul_row(ul_rows, r["requires_ul_over"])
                if not ur or ur.get("status") != STATUS_OVER:
                    continue
            md = r.get("min_daily")
            if md:
                ur = _ul_row(ul_rows, md["nutrient"])
                hi = ur.get("stack_high") if ur else None
                if hi is not None and hi < md["value"]:
                    continue
                if hi is None:
                    when = f"If your daily dose is {md['value']} {md['unit']} or more: " + when
        baseline = []
        for i, card in enumerate(cards):
            lc = card.get("lab_confirmation")
            if _name(card, i) in related and isinstance(lc, dict) and lc.get("state") and (lc.get("marker") in (None, r.get("marker"))):
                baseline.append(f"{_name(card, i)}: {lc['state'].replace('_', ' ')}")
        out.append(_with_sources({"id": r["id"], "marker": r.get("marker"), "test": r.get("test"), "why": r.get("why"), "when": when,
                                  "related_products": related, "optional": bool(r.get("optional")),
                                  "baseline": "; ".join(baseline) or None}, timing, r.get("sources")))
    return out


# ── pill load and cost ────────────────────────────────────────────────────────────────────────────────────────────────

def _units_per_day(card: dict, timing: dict) -> int:
    v = _num(card.get("pills_per_day"))
    if v is not None and v >= 0:
        return int(round(v))
    pl = timing.get("pill_load") or {}
    text = f"{_text(card.get('dose'))} {_text(card.get('timing'))}".lower()
    n = 1
    m = re.search(pl.get("count_pattern", r"$^"), text)
    if m:
        n = max(1, int(m.group(1)))
    if re.search(pl.get("thrice_pattern", r"$^"), text):
        n *= 3
    elif re.search(pl.get("twice_pattern", r"$^"), text):
        n *= 2
    return n


def _cost_per_day(cards: list[dict]) -> float:
    total = sum(v for v in (_num(c.get("monthly_cost_usd")) for c in cards) if v is not None and v > 0)
    return round(total / DAYS_PER_MONTH, 2)


# ── entry point ───────────────────────────────────────────────────────────────────────────────────────────────────────

def _empty_result() -> dict:
    return {
        "status": "ok",
        "upper_limits": [],
        "schedule": {"slots": [], "separations": [], "notes": []},
        "drug_interactions": [],
        "class_watchlist": [],
        "nutrient_interactions": [],
        "pgx_flags": [],
        "retest_plan": [],
        "daily_pill_load": 0,
        "cost_per_day_usd": 0.0,
        "drugs_checked": [],
        "unmatched_drugs": [],
        "notes": [],
    }


def analyze_stack(cards: list[dict] | None, *, current_drugs: list[str] | None = None,
                  planned_drugs: list[str] | None = None, pgx_result: dict | None = None,
                  sex: str | None = None, age: float | None = None, pregnant: bool | None = None) -> dict:
    """See the module docstring. Never raises on malformed cards; a broken table returns status "unavailable"."""
    out = _empty_result()
    try:
        tables = load_tables()
    except Exception as e:          # a missing or corrupt vendored table: say so, never guess
        return {**out, "status": "unavailable", "reason": f"stack tables could not be read ({type(e).__name__}: {e})"}
    try:
        return _analyze(cards, tables, out, current_drugs=current_drugs, planned_drugs=planned_drugs,
                        pgx_result=pgx_result, sex=sex, age=age, pregnant=pregnant)
    except Exception as e:          # defensive: the report must still render without this section
        return {**_empty_result(), "status": "unavailable", "reason": f"stack analysis failed ({type(e).__name__}: {e})"}


def _analyze(cards, tables, out, *, current_drugs, planned_drugs, pgx_result, sex, age, pregnant) -> dict:
    ul, ix = tables["ul"], tables["ix"]
    stack = _positive_cards(cards)
    age_v = _num(age)
    sex_n = _norm_sex(sex)
    is_preg = bool(pregnant) and sex_n != "male"
    if pregnant and sex_n == "male":
        out["notes"].append("Pregnancy was stated but sex is male; pregnancy upper limits were not applied.")
    drugs = _merge_drugs(normalize_drugs(current_drugs, "current"), normalize_drugs(planned_drugs, "planned"))
    out["drugs_checked"] = [{"listed": d["listed"], "generic": d["generic"], "listed_as": ", ".join(d["listed_as"]),
                             "classes": [_class_label(ix, c) for c in (ix.get("drugs") or {}).get(d["generic"] or "", {}).get("classes", [])]}
                            for d in drugs]
    out["unmatched_drugs"] = [d["listed"] for d in drugs if not d["generic"]]
    if out["unmatched_drugs"]:
        out["notes"].append("Not in the GenomeLens interaction table, so not checked (absence of a row is not evidence of "
                            "no interaction): " + ", ".join(out["unmatched_drugs"]) + ". Ask a pharmacist.")
    if not stack:
        return out

    amap = _alias_map(ul)
    card_subs = [_substances(c, ix, ul, amap) for c in stack]
    subs: dict[str, list[str]] = {}
    for i, s in enumerate(card_subs):
        for x in sorted(s):
            subs.setdefault(x, []).append(_name(stack[i], i))

    out["upper_limits"], ul_notes = upper_limit_rows(stack, tables, age=age_v, pregnant=is_preg)
    out["notes"].extend(ul_notes)
    out["drug_interactions"] = drug_interaction_rows(subs, drugs, ix)
    covered = {(r["substance"], r["drug_class_key"]) for r in out["drug_interactions"]}
    out["class_watchlist"] = class_watchlist_rows(subs, ix, covered)
    out["nutrient_interactions"] = nutrient_interaction_rows(subs, out["upper_limits"], ix)
    out["pgx_flags"] = pgx_flag_rows(subs, pgx_result, drugs, ix)
    out["schedule"] = build_schedule(stack, card_subs, drugs, tables)
    out["retest_plan"] = retest_rows(stack, card_subs, out["upper_limits"], drugs, tables)
    out["daily_pill_load"] = sum(_units_per_day(c, tables["timing"]) for c in stack)
    out["cost_per_day_usd"] = _cost_per_day(stack)

    fams: dict[str, list[str]] = {}
    for i, c in enumerate(stack):
        f = _key(c.get("family"))
        if f:
            fams.setdefault(f, []).append(_name(c, i))
    for f, names in fams.items():
        if len(names) > 1:
            out["notes"].append(f"{len(names)} products in the same family ({f.replace('_', ' ')}): {'; '.join(names)}. "
                                "Their amounts add up; usually one is enough.")
    if is_preg:
        out["notes"].append("Pregnancy upper limits are applied. Take supplements in pregnancy only with your prenatal clinician.")
        for pn in ix.get("pregnancy_notes") or ():
            if pn.get("substance") in subs:
                out["notes"].append(f"{_join(subs[pn['substance']])}: {pn['note']}")
    return out
