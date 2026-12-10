# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Supplement dashboard: the self-contained HTML renderer for the supplement stack (v3)
=====================================================================================

`render_dashboard_html(result)` is the standalone supplements.html page. `render_report_section(result)` is a
compact <section> to embed in report.html. Both read the `result` dict of
`wellness.supplements.build_supplement_stack` (contract: supp-v3/SCHEMA.md), including `stack_summary`,
`intelligence` (wellness/supplement_intelligence.py::analyze_stack) and the v3 per-card fields, and both degrade
gracefully: a missing key, a None, a wrong type, `status != "ok"` or an empty stack never raises.

Rules this module keeps (several are test contracts of the page it replaces):
  * Self-contained: inline CSS, inline vanilla JS, inline SVG; no external resource of any kind. The page carries a
    Content-Security-Policy that forbids every network fetch, so a stray URL cannot load either.
  * Every string from `result` is escaped with html.escape: quote=False in text (byte-identical to the old `_esc`, which
    the evidence-table test compares against), quote=True in attributes. Source URLs are printed as text, never linked.
  * JS only enhances (filters, theme, compact view, copy schedule, section highlight). With JS off every label and every
    section is present; controls that need JS carry the `hidden` attribute until the script reveals them.
  * The basis, evidence tier, dose basis and cost basis of each product are printed on the card itself, never behind JS.
  * Whole-genome vocabulary: no static string here names a "chip" gap; the gap heading comes from core.assay.gap_heading,
    so a WGS page never says a sequenced locus was "not on your chip".
  * "Not assessed" never means clear: refused safety genes are counted separately, and an empty interaction cell means
    "not in the watchlist", not "safe".
  * No module-level import of wellness.supplements: that module delegates its renderer here, and a cycle would break both.
"""

from __future__ import annotations

import html as _html
import logging
import math
import re

try:  # chip vs sequencing vocabulary; optional so a broken import never costs the page
    from core import assay as _assay
except ImportError:  # pragma: no cover - defensive
    _assay = None

log = logging.getLogger(__name__)

__all__ = ["render_dashboard_html", "render_report_section"]

POSITIVE_TIERS = ("essential", "recommended", "optional")
SAFETY_TIERS = ("avoid", "caution", "indicated")

# ── escaping and coercion ───────────────────────────────────────────────────────────────────────────────────────────


def _t(v) -> str:
    """Text-node escape (html.escape, quote=False): identical to wellness.supplements._esc."""
    return "" if v is None else _html.escape(str(v), quote=False)


def _a(v) -> str:
    """Attribute-value escape (html.escape, quote=True)."""
    return "" if v is None else _html.escape(str(v), quote=True)


def _d(x) -> dict:
    return x if isinstance(x, dict) else {}


def _l(x) -> list:
    if isinstance(x, list):
        return x
    if isinstance(x, tuple):
        return list(x)
    return []


def _f(x) -> float | None:
    """A finite number, or None (bools, NaN, junk strings are None)."""
    if x is None or isinstance(x, bool):
        return None
    if isinstance(x, (int, float)):
        v = float(x)
        return v if math.isfinite(v) else None
    if isinstance(x, str):
        s = x.strip().replace(",", "").replace("$", "")
        if not s:
            return None
        try:
            v = float(s)
        except ValueError:
            return None
        return v if math.isfinite(v) else None
    return None


def _s(x) -> str:
    if x is None:
        return ""
    if isinstance(x, float) and not math.isfinite(x):
        return ""
    return str(x)


def _pick(d, *keys, default=None):
    """The first present, non-empty value among `keys`."""
    if not isinstance(d, dict):
        return default
    for k in keys:
        v = d.get(k)
        if v is None:
            continue
        if isinstance(v, (str, list, dict, tuple)) and len(v) == 0:
            continue
        return v
    return default


def _num(v, dec: int = 2) -> str:
    x = _f(v)
    if x is None:
        return "—"
    if abs(x - round(x)) < 1e-9:
        return f"{int(round(x)):,}"
    return f"{x:,.{dec}f}".rstrip("0").rstrip(".")


def _money(v, cents: bool | None = None) -> str:
    x = _f(v)
    if x is None:
        return "—"
    sign, a = ("-" if x < 0 else ""), abs(x)       # "-$55.50", never "$-55.50" (the defect core/format.py records)
    if cents is True or (cents is None and abs(x - round(x)) > 1e-9):
        return f"{sign}${a:,.2f}"
    return f"{sign}${a:,.0f}"


def _human(key: str) -> str:
    s = _s(key).replace("_", " ").strip()
    return (s[:1].upper() + s[1:]) if s else ""


def _src_texts(src) -> list[str]:
    """Sources as printable strings: "citation PMID n", "citation url" (text only, never a link)."""
    items = [src] if isinstance(src, (str, dict)) else _l(src)
    out: list[str] = []
    for s in items:
        if isinstance(s, str):
            if s.strip():
                out.append(s.strip())
        elif isinstance(s, dict):
            cit = _s(_pick(s, "citation", "title", "name", "label", "short", "id"))
            ref = ""
            if s.get("pmid"):
                ref = f"PMID {s['pmid']}"
            elif s.get("url"):
                ref = _s(s["url"])
            elif s.get("doi"):
                ref = f"doi:{s['doi']}"
            txt = " ".join(p for p in (cit, ref) if p)
            if txt and s.get("verified") is False and s.get("kind") != "genomelens_default":
                txt += " [not verified]"
            if txt and s.get("owner_attested"):
                txt += " [owner-attested: text not opened]"
            if txt:
                out.append(txt)
    return out


def _safe(label: str, fn, *args):
    """Run one section renderer; a malformed key costs that section only, never the page (the pipeline writes no page
    at all when the renderer raises)."""
    try:
        return fn(*args)
    except Exception as e:  # noqa: BLE001 - deliberate: degrade, never raise
        log.warning("supplement dashboard: %s failed: %r", label, e)
        return ("", f'<div class="sx-unavail" role="note">{_t(label)} could not be rendered from this result '
                    f'({_t(type(e).__name__)}). The rest of the page is complete.</div>')


# ── vocabulary ──────────────────────────────────────────────────────────────────────────────────────────────────────

_TIERS = {
    "essential": ("Essential", "ess"), "recommended": ("Recommended", "rec"), "optional": ("Optional", "opt"),
    "indicated": ("Indicated under clinical care", "ind"), "avoid": ("Avoid", "avd"), "caution": ("Caution", "cau"),
    "informational": ("Genotype note", "inf"),
}

_BASIS = {
    "measured_lab": ("Measured lab", "lab",
                     "A value in your own bloodwork is below a published deficiency threshold; the dose is a cited guideline's range or, for vitamin D, computed from your level and BMI."),
    "genotype_association": ("Genotype association", "geno",
                             "A genotype associated with a biomarker or trait selected this product. No trial shows that choosing "
                             "it by genotype helps."),
}
_BASIS_UNKNOWN = ("Basis not stated", "unk", "")

_EVIDENCE = {
    "measured_deficiency": ("Measured deficiency", "lab"),
    "measured_excess": ("Measured excess", "avd"),
    "measured_borderline": ("Measured, borderline", "lab"),
    "association_only": ("Association only", "geno"),
    "no_established_association": ("No established association", "none"),
    "trial_supported": ("Genotype-guided trial", "trial"),
    "guideline": ("Guideline", "guide"),
    "expert_review": ("Expert review", "case"),
    "case_series": ("Case series", "case"),
    "case_reports": ("Case reports", "case"),
}

_LAB_STATE = {
    "not_measured": ("Not measured", "nm"),
    "low": ("Low", "low"),
    "not_deficient": ("Not deficient", "ok"),
    "borderline": ("Borderline", "low"),
    "high": ("High", "high"),
    "unit_not_recognised": ("Unit not recognized", "nm"),
    "no_test": ("No confirming test", "nt"),
}

#: whole-gene safety states (wellness/supplement_safety.py) in reader words; same text as the page this replaces
_STATE_TEXT = {"triggered": "Rule met", "caution": "Unresolved: product blocked pending a test",
               "not_triggered": "Read; rule not met", "refused": "Not assessed (refused)"}
_STATE_CLS = {"triggered": "avd", "caution": "cau", "not_triggered": "ok", "refused": "na"}
_STATE_SHORT = {"triggered": "rule met", "caution": "unresolved", "not_triggered": "read, not met", "refused": "not assessed"}
#: a treatable-condition gene (supplement_safety, group "treatable") says more than its state: how many copies, or why it is unresolved
_READING_VIEW = {
    "biallelic": ("Two pathogenic copies: clinician-directed treatment indicated", "ind", "treatable"),
    "carrier": ("Read; one pathogenic copy (carrier): reproductive note", "ok", "carrier"),
    "phase_unresolved": ("Unresolved: two variants, copies unknown; confirm before any treatment", "cau", "unresolved"),
    "limited_review": ("Unresolved: limited ClinVar review; confirm before any treatment", "cau", "unresolved"),
    "quality": ("Unresolved: call quality flags; confirm before any treatment", "cau", "unresolved"),
    "other_phenotype": ("Read; a variant that belongs to another condition was found", "ok", "other condition"),
}


def _state_view(s: dict) -> tuple[str, str, str]:
    """(reader text, css class, short label) of one safety gene: its reading when it has one, else its state."""
    v = _READING_VIEW.get(_s(s.get("reading")))
    if v:
        return v
    st = _s(s.get("state"))
    return _STATE_TEXT.get(st, st or "unknown"), _STATE_CLS.get(st, "na"), _STATE_SHORT.get(st, st or "unknown")

#: timing slots (SCHEMA.md) -> (label, default clock used only when the schedule gives none)
_SLOTS = {
    "empty_stomach_morning": ("Empty stomach, on waking", "06:30"),
    "morning": ("Morning", "07:00"),
    "with_breakfast": ("With breakfast", "07:30"),
    "midday": ("Midday", "12:30"),
    "with_largest_meal": ("With the largest meal", None),
    "evening": ("Evening", "19:00"),
    "bedtime": ("Bedtime", "22:00"),
    "any": ("Any time", None),
}

_NUTRIENT_LABEL = {
    "vitamin_d": "Vitamin D", "vitamin_k2": "Vitamin K2", "vitamin_k": "Vitamin K", "vitamin_b12": "Vitamin B12",
    "iron": "Iron", "zinc": "Zinc", "magnesium_supplemental": "Magnesium (supplemental)", "magnesium": "Magnesium",
    "epa_dha": "EPA + DHA", "curcuminoids": "Curcuminoids", "nac": "NAC", "l_theanine": "L-theanine",
    "creatine": "Creatine", "sam_e": "SAM-e", "folate": "Folate", "folic_acid": "Folic acid (DFE)",
    "vitamin_c": "Vitamin C", "calcium": "Calcium", "copper": "Copper", "selenium": "Selenium", "vitamin_a": "Vitamin A",
    "vitamin_e": "Vitamin E", "vitamin_b6": "Vitamin B6", "niacin": "Niacin", "biotin": "Biotin", "iodine": "Iodine",
}

#: severity words -> a code. The stack-intelligence engine's own scale (avoid > caution > separate > monitor, defined in
#: data/supplements/interactions.json `severity_scale`) is kept as itself rather than squeezed into high/moderate/low;
#: generic words from any other producer map to high / mod / low.
_SEV = {
    "avoid": "avoid", "contraindicated": "avoid", "do_not_combine": "avoid",
    "caution": "caution", "use_with_caution": "caution",
    "separate": "separate", "space": "separate", "spacing": "separate", "separate_doses": "separate",
    "monitor": "monitor", "monitor_closely": "monitor", "watch": "monitor",
    "high": "high", "major": "high", "severe": "high", "serious": "high", "red": "high", "critical": "high",
    "moderate": "mod", "medium": "mod", "significant": "mod", "amber": "mod", "warn": "mod", "warning": "mod",
    "low": "low", "minor": "low", "info": "low", "informational": "low", "mild": "low", "green": "low", "note": "low",
}
_SEV_LABEL = {"avoid": "Avoid", "caution": "Caution", "separate": "Separate", "monitor": "Monitor",
              "high": "High", "mod": "Moderate", "low": "Low", "unk": "Unrated"}
_SEV_RANK = {"avoid": 7, "high": 6, "caution": 5, "mod": 4, "separate": 3, "low": 2, "monitor": 1, "unk": 0}
#: the engine's scale in reader words (shown when its codes are present; the engine's own text wins if it sends one)
_SEV_SCALE = (("avoid", "do not combine unless the prescriber agrees"), ("caution", "combine only with the prescriber's knowledge"),
              ("separate", "fine on the same day, taken hours apart"), ("monitor", "no change needed; a measurement or symptom is worth watching"))


def _sev_legend(codes: set, intel: dict) -> str:
    """Badges for the severity codes in use, with the engine scale's definitions when its codes appear."""
    scale = _d(intel.get("severity_scale"))
    eng = [c for c, _ in _SEV_SCALE if c in codes]
    gen = [c for c in ("high", "mod", "low") if c in codes]
    parts = []
    for c, txt in _SEV_SCALE:
        if c in eng:
            parts.append(f'<span class="sx-sevdef"><span class="sx-badge sx-sev-{c}">{_SEV_LABEL[c]}</span> '
                         f'{_t(_s(scale.get(c)) or txt)}</span>')
    parts += [f'<span class="sx-badge sx-sev-{c}">{_SEV_LABEL[c]}</span>' for c in gen]
    if "unk" in codes:
        parts.append('<span class="sx-badge sx-sev-unk">Unrated</span>')
    return "".join(parts)


def _sev(v) -> str:
    return _SEV.get(_s(v).strip().lower().replace(" ", "_").replace("-", "_"), "unk")


def _nutrient_label(key: str) -> str:
    return _NUTRIENT_LABEL.get(_s(key), _human(key))


def _kind(result: dict) -> str:
    try:
        return _assay.normalize(result.get("assay")) if _assay else "unknown"
    except (AttributeError, TypeError, ValueError):
        return "unknown"


def _gap_heading(kind: str) -> str:
    try:
        return _assay.gap_heading(kind) if _assay else "Loci not evaluated"
    except (AttributeError, KeyError):
        return "Loci not evaluated"


def _is_wgs(kind: str) -> bool:
    return kind == (getattr(_assay, "WGS", "wgs") if _assay else "wgs")


def _is_array(kind: str) -> bool:
    return kind == (getattr(_assay, "ARRAY", "array") if _assay else "array")


_ASSAY_TEXT = {"wgs": "Whole genome (sequencing)", "array": "Genotyping array (chip)", "unknown": "Not stated"}


# ── result access ───────────────────────────────────────────────────────────────────────────────────────────────────


def _tier_cards(result: dict, tier: str) -> list[dict]:
    tiers = _d(result.get("tiers"))
    items = tiers.get(tier)
    if items is None and tier in ("avoid", "caution", "indicated", "informational"):
        items = result.get(tier)
    if items is None and tier == "chip_gap":
        items = result.get("chip_gaps")
    return [c for c in _l(items) if isinstance(c, dict)]


def _is_carrier_note(card: dict) -> bool:
    return _s(card.get("decision")) == "carrier_note"


def _positive(result: dict) -> list[dict]:
    out = []
    for t in POSITIVE_TIERS:
        for c in _tier_cards(result, t):
            out.append(c if c.get("tier") else {**c, "tier": t})
    return out


def _basis_key(card: dict) -> str:
    b = _s(card.get("basis"))
    if b in _BASIS:
        return b
    ev = _s(card.get("evidence_tier"))
    if ev == "measured_deficiency":
        return "measured_lab"
    if ev in ("association_only", "no_established_association"):
        return "genotype_association"
    return b or "unstated"


def _intel(result: dict) -> tuple[dict, str]:
    """(intelligence dict or {}, state): state is "ok", "absent" or "unavailable"."""
    raw = result.get("intelligence")
    if raw is None:
        return {}, "absent"
    if not isinstance(raw, dict):
        return {}, "unavailable"
    st = _s(raw.get("status") or "ok").lower()
    if st not in ("ok", "partial"):
        return {}, "unavailable"
    return raw, "ok"


# ── badges ──────────────────────────────────────────────────────────────────────────────────────────────────────────


def _tier_badge(tier: str, card: dict | None = None) -> str:
    label, cls = _TIERS.get(tier, (_human(tier) or "Unrated", "opt"))
    if card is not None:       # the rule's word, unless it says more than the card's evidence does (core.evidence_hierarchy.display_priority)
        from core import evidence_hierarchy as _eh
        label = _eh.display_priority(tier, label, _eh.grade_supplement(card))
    return f'<span class="sx-badge sx-tb-{cls}">{_t(label)}</span>'


def _basis_badge(card: dict) -> str:
    key = _basis_key(card)
    label, cls, _desc = _BASIS.get(key, _BASIS_UNKNOWN)
    return (f'<span class="sx-badge sx-bb-{cls}"><span class="sx-sw sx-sw-{cls}" aria-hidden="true"></span>'
            f'<span class="sx-vh">Basis: </span>{_t(label)}</span>')


def _priority_word(tier: str, card: dict) -> str:
    """The priority word shown under a product's name: its rule's word, or "Candidate" where its evidence is an association."""
    from core import evidence_hierarchy as _eh
    return _eh.display_priority(tier, _TIERS.get(tier, (_human(tier),))[0], _eh.grade_supplement(card))


def _priority_counts(result: dict) -> tuple[list[tuple[str, int, str]], int]:
    """The counters of the overview: products under each priority word the cards show, and the products shown as Candidates.

    Counts the words the cards display (`core.evidence_hierarchy.display_priority`), so a counter never reports an "Essential" product that no
    card calls essential. The three priority counters plus the candidates add up to the positive-tier products, as they did before."""
    from core import evidence_hierarchy as _eh
    counts, candidates = [], 0
    for tier, cls in (("essential", "ess"), ("recommended", "rec"), ("optional", "opt")):
        n = 0
        for c in _tier_cards(result, tier):
            if _eh.display_priority(tier, _TIERS[tier][0], _eh.grade_supplement(c)) == _eh.CANDIDATE:
                candidates += 1
            else:
                n += 1
        counts.append((_TIERS[tier][0], n, cls))
    return counts, candidates


def _grade_badge(card: dict) -> str:
    """The report-wide evidence grade (`core.evidence_hierarchy`) of one card, from the evidence tier and basis it records."""
    from core import evidence_hierarchy as _eh
    return _eh.badge_html(_eh.grade_supplement(card))


def _ev_badge(card: dict) -> str:
    ev = _s(card.get("evidence_tier"))
    if not ev:
        return '<span class="sx-badge sx-eb-none">Evidence tier not stated</span>'
    label, cls = _EVIDENCE.get(ev, (_human(ev), "none"))
    return f'<span class="sx-badge sx-eb-{cls}">Evidence: {_t(label)}</span>' + _grade_badge(card)


def _lab_tag(card: dict) -> str:
    lc = card.get("lab_confirmation")
    if isinstance(lc, dict):
        st = _s(lc.get("state"))
        label, cls = _LAB_STATE.get(st, (_human(st) or "Lab check", "nm"))
        test = _s(lc.get("test"))
        val = ""
        if _f(lc.get("value")) is not None:
            val = f" {_num(lc.get('value'))} {_s(lc.get('unit'))}".rstrip()
        bits = f"Lab: {label}" + (f" · {test}" if test and st != "no_test" else "") + val
        if st == "no_test" and test:
            bits = f"Lab: {test}"
        return f'<span class="sx-tag sx-lt-{cls}" title="{_a(lc.get("text"))}">{_t(bits)}</span>'
    m = card.get("measured")
    if isinstance(m, dict) and _f(m.get("value")) is not None:
        return f'<span class="sx-tag sx-lt-low">{_t("Lab: measured " + _num(m.get("value")) + " " + _s(m.get("unit")))}</span>'
    return '<span class="sx-tag sx-lt-nm">Lab check not stated</span>'


def _slot_tag(card: dict) -> str:
    slot = _s(card.get("timing_slot"))
    if not slot:
        return ""
    label = _SLOTS.get(slot, (_human(slot), None))[0]
    return f'<span class="sx-tag sx-slot"><span class="sx-vh">Timing slot: </span>{_ICON_CLOCK}{_t(label)}</span>'


# ── inline icons (decorative; aria-hidden) ──────────────────────────────────────────────────────────────────────────

_ICON_CLOCK = ('<svg class="sx-ic" viewBox="0 0 16 16" aria-hidden="true" focusable="false"><circle cx="8" cy="8" r="6.2" '
               'fill="none" stroke="currentColor" stroke-width="1.6"/><path d="M8 4.6V8l2.4 1.6" fill="none" '
               'stroke="currentColor" stroke-width="1.6" stroke-linecap="round"/></svg>')
_ICON_SHIELD = ('<svg class="sx-ic" viewBox="0 0 16 16" aria-hidden="true" focusable="false"><path d="M8 1.6 13.2 3.6v4.1c0 '
                '3.2-2.2 5.6-5.2 6.7-3-1.1-5.2-3.5-5.2-6.7V3.6Z" fill="none" stroke="currentColor" stroke-width="1.5" '
                'stroke-linejoin="round"/></svg>')
_ICON_FLASK = ('<svg class="sx-ic" viewBox="0 0 16 16" aria-hidden="true" focusable="false"><path d="M6 1.8h4M6.6 2v4.1L2.9 '
               '12.6a1.2 1.2 0 0 0 1 1.8h8.2a1.2 1.2 0 0 0 1-1.8L9.4 6.1V2" fill="none" stroke="currentColor" '
               'stroke-width="1.5" stroke-linejoin="round"/></svg>')
_ICON_HELIX = ('<svg class="sx-ic sx-ic-brand" viewBox="0 0 24 24" aria-hidden="true" focusable="false"><path d="M7 2c0 6 10 '
               '8 10 14v6M17 2c0 6-10 8-10 14v6M8.5 6h7M7.6 10h8.8M7.6 14h8.8M8.5 18h7" fill="none" stroke="currentColor" '
               'stroke-width="1.7" stroke-linecap="round"/></svg>')
_ICON_LINK = ('<svg class="sx-ic" viewBox="0 0 16 16" aria-hidden="true" focusable="false"><path d="M6.5 9.5 9.5 6.5M7 4.5'
              'l1.2-1.2a2.8 2.8 0 0 1 4 4L11 8.5M9 11.5l-1.2 1.2a2.8 2.8 0 0 1-4-4L5 7.5" fill="none" stroke="currentColor" '
              'stroke-width="1.5" stroke-linecap="round"/></svg>')
_ICON_WARN = ('<svg class="sx-ic" viewBox="0 0 16 16" aria-hidden="true" focusable="false"><path d="M8 2.2 14.4 13.4H1.6Z" '
              'fill="none" stroke="currentColor" stroke-width="1.5" stroke-linejoin="round"/><path d="M8 6.4v3.2M8 11.4v.2" '
              'stroke="currentColor" stroke-width="1.6" stroke-linecap="round"/></svg>')


# ── cards ───────────────────────────────────────────────────────────────────────────────────────────────────────────


def _split_interactions(card: dict) -> tuple[str, str]:
    """(warning text, sources text) from an `interactions` string of the form "<warning> Sources: <cites>."."""
    txt = _s(card.get("interactions")).strip()
    if not txt:
        return "", ""
    if txt.startswith("Sources:"):
        return "", txt[len("Sources:"):].strip()
    i = txt.find(" Sources: ")
    if i >= 0:
        return txt[:i].strip(), txt[i + len(" Sources: "):].strip()
    return txt, ""


def _nutrient_line(card: dict) -> str:
    parts = []
    for n in _l(card.get("nutrients")):
        if not isinstance(n, dict):
            continue
        lo, hi = _f(n.get("low")), _f(n.get("high"))
        unit = _s(n.get("unit"))
        if lo is None and hi is None:
            continue
        amt = _num(hi if lo is None else lo) if (lo is None or hi is None or lo == hi) else f"{_num(lo)}–{_num(hi)}"
        parts.append(f'<span class="sx-nut"><span class="sx-nut-n">{_t(_nutrient_label(n.get("nutrient")))}</span> '
                     f'<span class="sx-num">{_t(amt)}</span> {_t(unit)}</span>')
    if not parts:
        return ""
    return f'<div class="sx-nuts"><span class="sx-k">Per day</span>{"".join(parts)}</div>'


def _evidence_line(r: dict) -> str:
    """The old page's evidence line: decision and evidence tier (and sources for whole-gene cards)."""
    if not r.get("evidence_tier"):
        return ""
    dec = _s(r.get("decision")).replace("_", " ")
    srcs = _src_texts(r.get("sources"))
    tail = f' · Sources: {"; ".join(_t(x) for x in srcs)}' if srcs and not r.get("rule_id") else ""
    return (f'<div class="sp-ev">Decision: {_t(dec)} · Evidence tier: {_t(_s(r.get("evidence_tier")).replace("_", " "))}'
            f'{tail}</div>')


def _dose_block(r: dict) -> str:
    """How a computed dose was worked out (inputs, target, result, cap, cross-check, personal estimate): the lines the stack gives in
    `dose_summary`, printed on the card itself."""
    lines = [x for x in (_s(v) for v in _l(r.get("dose_summary"))) if x]
    if not lines:
        return ""
    return ('<div class="sx-dosecalc"><span class="sx-k">How the dose was computed</span><ul>'
            + "".join(f"<li>{_t(x)}</li>" for x in lines) + "</ul></div>")


def _product_card(r: dict, idx: int) -> str:
    tier = _s(r.get("tier")) or "optional"
    basis = _basis_key(r)
    name = _s(r.get("name")) or "Unnamed product"
    cat = _s(r.get("category")) or "Uncategorized"
    cost = _f(r.get("monthly_cost_usd"))
    warn, cites = _split_interactions(r)
    srcs = _src_texts(r.get("sources"))
    snps = [s for s in _l(r.get("snps")) if s]
    pid = f"sx-p-{idx}"

    facts = [("Dose", r.get("dose")), ("Timing", r.get("timing")), ("Form", r.get("form"))]
    rows = "".join(f'<div><dt>{k}</dt><dd>{_t(v) if _s(v) else "—"}</dd></div>' for k, v in facts)
    basis_label = _s(r.get("basis_label"))
    dose_basis = _s(r.get("dose_basis"))
    cost_basis = _s(r.get("cost_basis"))
    lc = r.get("lab_confirmation") if isinstance(r.get("lab_confirmation"), dict) else {}
    catalog = _f(r.get("catalog_monthly_cost_usd"))
    cost_extra = (f" (catalog estimate {_money(catalog)}/mo)" if catalog is not None and cost is not None
                  and abs(catalog - cost) > 1e-9 else "")
    labels = (
        f'<dl class="sx-labels">'
        f'<div class="sx-lbl-basis"><dt>Basis</dt><dd>{_t(basis_label) if basis_label else "<span class=sx-missing>not stated on this card</span>"}</dd></div>'
        + (f'<div class="sx-lbl-baseline"><dt>Offer</dt><dd>{_t(r.get("baseline_offer_label"))}</dd></div>'
           if _s(r.get("baseline_offer_label")) else "")
        + f'<div><dt>Dose basis</dt><dd>{_t(dose_basis) if dose_basis else "<span class=sx-missing>not stated</span>"}</dd></div>'
        f'<div><dt>Cost basis</dt><dd>{_t(cost_basis) + _t(cost_extra) if cost_basis else "<span class=sx-missing>not stated</span>"}</dd></div>'
        + (f'<div><dt>Lab check</dt><dd>{_t(lc.get("text"))}</dd></div>' if _s(lc.get("text")) else "")
        + "</dl>")
    gp = r.get("general_population_evidence") if isinstance(r.get("general_population_evidence"), dict) else {}
    gp_html = ""
    if gp.get("grade") or gp.get("summary"):
        gp_src = _src_texts(gp.get("sources"))
        gp_html = (f'<div class="sx-gp"><span class="sx-k">General-population evidence</span>'
                   + (f'<span class="sx-badge sx-eb-guide">Grade {_t(gp.get("grade"))}</span> ' if gp.get("grade") else "")
                   + _t(gp.get("summary"))
                   + (f' <span class="sx-dim">({_t(gp.get("population"))})</span>' if gp.get("population") else "")
                   + (f'<div class="sx-src">Sources: {"; ".join(_t(x) for x in gp_src)}</div>' if gp_src else "")
                   + "</div>")
    price_src = _src_texts(r.get("price_sources"))
    not_carried = (r.get("variant_carried") is False)
    search = " ".join(_s(x) for x in (name, cat, r.get("dose"), r.get("form"), basis_label, r.get("rule_id"),
                                      r.get("product_id"), r.get("family"), " ".join(_s(s) for s in snps))).lower()
    sources_line = ""
    if srcs or cites:
        sources_line = f'<div class="sx-src sx-long">Sources: {_t("; ".join(srcs) if srcs else cites)}</div>'
    return (
        f'<article class="sp-card sp-{_a(tier)} sx-card sx-prod" id="{pid}" data-tier="{_a(tier)}" data-basis="{_a(basis)}" '
        f'data-category="{_a(cat)}" data-search="{_a(search)}" aria-labelledby="{pid}-n">'
        f'<header class="sx-card-h"><div class="sx-card-t"><h4 class="sp-name" id="{pid}-n">{_t(name)}</h4>'
        f'<span class="sx-cat">{_t(cat)}</span></div>'
        f'<div class="sx-cost"><span class="sx-vh">Monthly cost </span><span class="sx-cost-v sx-num">{_t(_money(cost))}</span>'
        f'<span class="sx-cost-u">/mo</span></div></header>'
        f'<div class="sx-badges">{_tier_badge(tier, r)}{_basis_badge(r)}{_ev_badge(r)}{_lab_tag(r)}{_slot_tag(r)}'
        + ('<span class="sx-tag sx-lt-nt">Studied variant not carried</span>' if not_carried else "")
        + '</div>'
        f'<dl class="sx-facts sp-meta">{rows}</dl>'
        f'{labels}'
        f'{_dose_block(r)}'
        f'{_nutrient_line(r)}'
        + (f'<div class="sp-inter sx-warn">{_ICON_WARN}<span>{_t(warn)}</span></div>' if warn else "")
        + f'<p class="sp-reason sx-reason sx-long">{_t(r.get("reasoning"))}</p>'
        + (f'<div class="sp-snps sx-long">SNPs: {"; ".join(_t(s) for s in snps)}</div>' if snps else "")
        + gp_html
        + (f'<div class="sx-src sx-long">Price sources: {"; ".join(_t(x) for x in price_src)}</div>' if price_src else "")
        + sources_line
        + _evidence_line({**r, "sources": []})
        + "</article>")


def _alert_card(r: dict) -> str:
    """An avoid / caution / indicated card (whole-gene or lab layer): prominent, everything visible."""
    tier = _s(r.get("tier")) or "caution"
    label, cls = _TIERS.get(tier, (_human(tier), "cau"))
    warn, cites = _split_interactions(r)
    srcs = _src_texts(r.get("sources"))
    snps = [s for s in _l(r.get("snps")) if s]
    meas = r.get("measured") if isinstance(r.get("measured"), dict) else {}
    gene = _s(r.get("gene"))
    meta = [r.get("dose"), r.get("timing"), r.get("form")]
    meta_txt = " · ".join(_s(m) for m in meta if _s(m) and _s(m) != "—")
    return (
        f'<article class="sp-card sp-{_a(tier)} sx-alert sx-al-{cls}">'
        f'<div class="sx-al-ic" aria-hidden="true">{_ICON_SHIELD if tier != "indicated" else _ICON_FLASK}</div>'
        f'<div class="sx-al-b"><h4 class="sp-name">{_t(r.get("name"))}</h4>'
        f'<div class="sx-badges">{_tier_badge(tier)}'
        + (f'<span class="sx-badge sx-gene">{_t(gene)}</span>' if gene else "")
        + (_ev_badge(r) if r.get("evidence_tier") else "")
        + (_basis_badge(r) if _basis_key(r) == "measured_lab" else "")
        + (f'<span class="sx-tag sx-lt-low">Measured {_t(_num(meas.get("value")))} {_t(meas.get("unit"))}</span>'
           if _f(meas.get("value")) is not None else "")
        + f'<span class="sx-cat">{_t(r.get("category"))}</span></div>'
        + (f'<div class="sp-meta">{_t(meta_txt)}</div>' if meta_txt else "")
        + f'<p class="sp-reason">{_t(r.get("reasoning"))}</p>'
        + _dose_block(r)
        + (f'<div class="sp-snps">Variants: {"; ".join(_t(s) for s in snps)}</div>' if snps else "")
        + (f'<div class="sp-inter sx-warn">{_ICON_WARN}<span>{_t(warn)}</span></div>' if warn else "")
        + _evidence_line(r)
        + (f'<div class="sx-src">Sources: {_t("; ".join(srcs) if srcs else cites)}</div>'
           if (srcs and r.get("rule_id")) or (cites and not srcs) else "")
        + "</div></article>")


def _note_card(r: dict) -> str:
    """An informational genotype note (no product)."""
    snps = [s for s in _l(r.get("snps")) if s]
    warn, cites = _split_interactions(r)
    return (f'<article class="sp-card sp-informational sx-note">'
            f'<h4 class="sp-name">{_t(r.get("name"))} <span class="sx-cat">— {_t(r.get("category"))}</span></h4>'
            f'<div class="sx-badges">{_tier_badge("informational")}{_ev_badge(r)}</div>'
            f'<p class="sp-reason">{_t(r.get("reasoning"))}</p>'
            + (f'<div class="sp-snps">SNPs: {"; ".join(_t(s) for s in snps)}</div>' if snps else "")
            + _evidence_line(r)
            + (f'<div class="sx-src">Sources: {_t(cites)}</div>' if cites else "")
            + (f'<div class="sp-inter">{_t(warn)}</div>' if warn else "")
            + "</article>")


def _gap_card(r: dict) -> str:
    snps = [s for s in _l(r.get("snps")) if s]
    return (f'<article class="sp-card sp-chip_gap sx-gap">'
            f'<h4 class="sp-name">{_t(r.get("name"))} <span class="sx-cat">— {_t(r.get("category"))}</span></h4>'
            f'<p class="sp-reason">{_t(r.get("reasoning"))}</p>'
            + (f'<div class="sp-snps">SNPs: {"; ".join(_t(s) for s in snps)}</div>' if snps else "")
            + "</article>")


# ── sections (each returns (nav label, inner html) or ("", fallback)) ───────────────────────────────────────────────


def _label_cells(row_html: str, head: list[str]) -> str:
    """Give every cell of one <tr> its ARIA role and its column header as data-label (the stacked mobile layout prints it).
    Safe on our own markup: there are no nested tables, and every string from `result` inside a cell is escaped."""
    i = -1

    def rep(m):
        nonlocal i
        i += 1
        tag = m.group(1)
        lab = head[i] if i < len(head) else ""
        role = "rowheader" if tag == "th" else "cell"
        return f'<{tag} role="{role}" data-label="{_a(lab)}"'

    return re.sub(r"<(td|th)(?=[\s>])", rep, row_html).replace("<tr", '<tr role="row"', 1)


def _table(head: list[str], rows: list[str], label: str, cls: str = "sp-safety sx-tbl sx-stack") -> str:
    """A data table in a scroll region. On narrow screens `sx-stack` turns each row into a labeled card; the explicit
    roles keep the table semantics that a display change would otherwise drop."""
    th = "".join(f'<th scope="col" role="columnheader">{h}</th>' for h in head)
    body = "".join(rows)
    body = "".join(_label_cells(part, head) if part.startswith("<tr") else part
                   for part in re.split(r"(?=<tr[\s>])", body))
    return (f'<div class="sx-scroll" role="region" aria-label="{_a(label)}" tabindex="0">'
            f'<table class="{cls}" role="table"><thead role="rowgroup"><tr role="row">{th}</tr></thead>'
            f'<tbody role="rowgroup">{body}</tbody></table></div>')


def _safety_rows(items) -> list[str]:
    rows = []
    for g, s in items:
        s = _d(s)
        txt, cls, _short = _state_view(s)
        variants = [v for v in _l(s.get("variants")) if v]
        cond = _s(s.get("condition"))
        rows.append(f'<tr class="sx-st-row-{cls}"><th scope="row" class="sx-gene-c">{_t(g)}'
                    + (f'<div class="sx-dim sx-cond">{_t(cond)}</div>' if cond else "") + '</th>'
                    f'<td><span class="sx-state sx-st-{cls}"><span class="sx-dot" aria-hidden="true"></span>{_t(txt)}</span></td>'
                    f'<td>{_t(s.get("why"))}'
                    + (f'<div class="sp-snps">Variants: {"; ".join(_t(v) for v in variants)}</div>' if variants else "")
                    + '</td></tr>')
    return rows


def _sec_safety(result: dict) -> tuple[str, str]:
    safety = _d(result.get("safety"))
    parts = []
    if safety:
        core = [(g, s) for g, s in safety.items() if _s(_d(s).get("group")) != "treatable"]
        treat = [(g, s) for g, s in safety.items() if _s(_d(s).get("group")) == "treatable"]
        parts.append(f'<h3 class="sx-h3">Whole-gene safety screen ({len(safety)} genes)</h3>'
                     '<p class="sx-lede">Each gene is read from the whole genome by the gene-detection engine. '
                     "'Not assessed' never means clear.</p>"
                     + _table(["Gene", "State", "Why"], _safety_rows(core), "Whole-gene safety screen"))
        if treat:
            parts.append(f'<h3 class="sx-h3">Conditions a vitamin or mineral treats ({len(treat)} genes)</h3>'
                         '<p class="sx-lede">Recessive conditions in which a vitamin, mineral or cofactor is the treatment. Two pathogenic copies give a '
                         "clinician-directed card with no dose and no cost; one copy gives a reproductive note; an unresolved or unread gene "
                         "withholds nothing and is never shown as clear.</p>"
                         + _table(["Gene", "State", "Why"], _safety_rows(treat), "Treatable-condition genes"))
    blocks = [b for b in _l(result.get("safety_blocks")) if b]
    if blocks:
        parts.append('<p class="sx-blocks"><span class="sx-k">Blocked product families</span>'
                     + "".join(f'<span class="sx-badge sx-tb-avd">{_t(_human(b))}</span>' for b in blocks) + "</p>")
    for tier, label in (("avoid", "Avoid"), ("caution", "Caution"), ("indicated", "Indicated under clinical care")):
        items = _tier_cards(result, tier)
        if items:
            parts.append(f'<h3 class="sx-h3 sx-h3-{_TIERS[tier][1]}">{label} ({len(items)})</h3>'
                         f'<div class="sx-alerts">{"".join(_alert_card(r) for r in items)}</div>')
    carriers = [r for r in _tier_cards(result, "informational") if _is_carrier_note(r)]
    if carriers:
        parts.append(f'<h3 class="sx-h3">Carrier notes ({len(carriers)})</h3>'
                     f'<div class="sx-grid sx-grid-notes">{"".join(_note_card(r) for r in carriers)}</div>')
    removed = [r for r in _l(result.get("removed_by_safety")) if isinstance(r, dict)]
    if removed:
        li = "".join(f'<li><b>{_t(r.get("name"))}</b> <span class="sx-dim">removed by: '
                     f'{_t(", ".join(_human(x) for x in _l(r.get("removed_by"))) or "a safety result")}</span></li>'
                     for r in removed)
        parts.append(f'<h3 class="sx-h3">Removed by the safety screen ({len(removed)})</h3>'
                     f'<p class="sx-lede">These products would otherwise be in the stack; a result above removes them.</p>'
                     f'<ul class="sx-list">{li}</ul>')
    sup = [r for r in _l(_pick(result, "superseded_by_lab", "superseded", "superseded_products")) if isinstance(r, dict)]
    if sup:
        li = "".join(f'<li><b>{_t(r.get("name"))}</b> <span class="sx-dim">replaced by your lab result: '
                     f'{_t(r.get("superseded_by"))}</span></li>' for r in sup)
        parts.append(f'<h3 class="sx-h3">Replaced by a measurement ({len(sup)})</h3><ul class="sx-list">{li}</ul>')
    if not parts:
        return "", ""
    return "Safety", "".join(parts)


def _sec_products(result: dict) -> tuple[str, str]:
    cards = _positive(result)
    legend = _legend()
    if not cards:
        return "Products", (legend + '<p class="sx-empty">No product is in this stack. Any whole-gene result or genotype '
                                     'note for this file is shown in its own section.</p>')
    tiers_present = [t for t in POSITIVE_TIERS if any(c.get("tier") == t for c in cards)]
    bases_present = []
    for c in cards:
        b = _basis_key(c)
        if b not in bases_present:
            bases_present.append(b)
    cats = sorted({_s(c.get("category")) or "Uncategorized" for c in cards})
    tier_btn = "".join(f'<button type="button" class="sx-fbtn" data-f="tier" data-v="{_a(t)}" aria-pressed="false">'
                       f'{_t(_TIERS[t][0])}</button>' for t in tiers_present)
    basis_btn = "".join(f'<button type="button" class="sx-fbtn" data-f="basis" data-v="{_a(b)}" aria-pressed="false">'
                        f'{_t(_BASIS.get(b, _BASIS_UNKNOWN if b in ("", "unstated") else (_human(b),))[0])}</button>'
                        for b in bases_present)
    cat_opt = "".join(f'<option value="{_a(c)}">{_t(c)}</option>' for c in cats)
    filters = (
        '<div class="sx-filters" data-sx-js hidden role="search" aria-label="Filter products">'
        '<div class="sx-fg" role="group" aria-label="Filter by tier"><span class="sx-fl">Tier</span>'
        '<button type="button" class="sx-fbtn" data-f="tier" data-v="all" aria-pressed="true">All</button>'
        f'{tier_btn}</div>'
        '<div class="sx-fg" role="group" aria-label="Filter by basis"><span class="sx-fl">Basis</span>'
        '<button type="button" class="sx-fbtn" data-f="basis" data-v="all" aria-pressed="true">All</button>'
        f'{basis_btn}</div>'
        '<div class="sx-fg"><label class="sx-fl" for="sx-f-cat">Category</label>'
        f'<select id="sx-f-cat" class="sx-fsel"><option value="all">All categories</option>{cat_opt}</select></div>'
        '<div class="sx-fg sx-fg-q"><label class="sx-fl" for="sx-f-q">Search</label>'
        '<input id="sx-f-q" class="sx-fq" type="search" placeholder="Product, gene, rsID" autocomplete="off" spellcheck="false"></div>'
        '<div class="sx-fg sx-fg-act"><button type="button" id="sx-f-reset" class="sx-fbtn sx-ghost">Reset</button>'
        '<button type="button" id="sx-compact" class="sx-fbtn sx-ghost" aria-pressed="false">Compact view</button></div>'
        '<output id="sx-f-count" class="sx-fcount" aria-live="polite"></output>'
        '</div>')
    groups = []
    n = 0
    for t in POSITIVE_TIERS:
        items = [c for c in cards if c.get("tier") == t]
        if not items:
            continue
        html_cards = []
        for c in items:
            n += 1
            html_cards.append(_product_card(c, n))
        from core import evidence_hierarchy as _eh
        heading = _TIERS[t][0]
        if all(_eh.display_priority(t, heading, _eh.grade_supplement(c)) == _eh.CANDIDATE for c in items):
            heading = f"Candidates, {t} priority"      # every product here rests on an association: the group says what it is
        groups.append(f'<div class="sx-group" data-group="{_a(t)}"><h3 class="sx-h3 sx-h3-{_TIERS[t][1]}">{_t(heading)} '
                      f'({len(items)})</h3><div class="sx-grid">{"".join(html_cards)}</div></div>')
    none = '<p class="sx-empty" id="sx-f-none" hidden>No product matches these filters.</p>'
    return "Products", legend + filters + "".join(groups) + none


def _legend() -> str:
    basis = "".join(f'<li><span class="sx-badge sx-bb-{cls}"><span class="sx-sw sx-sw-{cls}" aria-hidden="true"></span>'
                    f'{_t(label)}</span> {_t(desc)}</li>' for _k, (label, cls, desc) in _BASIS.items())
    ev = ('<li><span class="sx-badge sx-eb-lab">Evidence: Measured deficiency</span> a laboratory value below a published '
          'deficiency threshold.</li>'
          '<li><span class="sx-badge sx-eb-geno">Evidence: Association only</span> the genotype is associated with a '
          'biomarker or trait; no genotype-guided supplement trial.</li>'
          '<li><span class="sx-badge sx-eb-none">Evidence: No established association</span> not even an association '
          'at genome-wide significance.</li>'
          '<li><span class="sx-badge sx-eb-lab">Evidence: Measured, borderline</span> a laboratory value in a band that '
          'cannot settle the question; the card asks for the next test instead of giving a product.</li>'
          '<li><span class="sx-badge sx-tb-rec">Candidate</span> the rule would rank the product essential, recommended or optional, '
          'but its evidence is an association or weaker: a candidate to discuss, not a priority.</li>')
    lab = "".join(f'<span class="sx-tag sx-lt-{cls}">{_t(label)}</span>' for label, cls in
                  (("Lab: Not measured", "nm"), ("Lab: Low", "low"), ("Lab: Borderline", "low"), ("Lab: Not deficient", "ok"), ("Lab: High", "high"),
                   ("No confirming test", "nt")))
    return ('<div class="sx-legend" role="note" aria-label="How to read a product card">'
            '<div class="sx-legend-col"><div class="sx-k">Basis: why the product is here</div>'
            f'<ul>{basis}</ul></div>'
            f'<div class="sx-legend-col"><div class="sx-k">Evidence tier</div><ul>{ev}</ul></div>'
            '<div class="sx-legend-col"><div class="sx-k">Lab check</div>'
            f'<p class="sx-tags">{lab}</p><p class="sx-dim">The test that confirms or rules out the premise, and its '
            'state in your bloodwork file. Every card also prints its dose basis and cost basis.</p></div></div>')


def _sec_notes(result: dict) -> tuple[str, str]:
    notes = [r for r in _tier_cards(result, "informational") if not _is_carrier_note(r)]
    parts = []
    if notes:
        parts.append(f'<h3 class="sx-h3">Genotype notes: no supplement recommended ({len(notes)})</h3>'
                     '<p class="sx-lede">These genotypes are associated with a biomarker or trait, but no trial shows that '
                     'choosing or dosing a supplement by them helps, so no product or dose is given.</p>'
                     f'<div class="sx-grid sx-grid-notes">{"".join(_note_card(r) for r in notes)}</div>')
    bw = [m for m in _l(result.get("bloodwork_notes")) if _s(m)]
    if bw:
        parts.append('<div class="sx-bw">' + "".join(f"<p class='sp-ev sx-bwnote'>{_t(m)}</p>" for m in bw) + "</div>")
    if not parts:
        return "", ""
    return "Genotype notes", "".join(parts)


def _lab_cell(r: dict) -> tuple[str, str]:
    st = _s(r.get("state"))
    val, unit = _f(r.get("value")), _s(r.get("unit"))
    thr, up = _f(r.get("threshold")), _f(r.get("upper"))
    if st == "not_measured":
        return "not in your bloodwork file", "nm"
    if st == "unit_not_recognised":
        return f"unit {_s(r.get('unit'))} not recognized: not evaluated", "nm"
    if st == "low" and val is not None:
        return f"{_num(val)} {unit}: BELOW {_num(thr)}", "low"
    if st == "high" and val is not None:
        return f"{_num(val)} {unit}: ABOVE the upper limit {_num(up)}" if up is not None else f"{_num(val)} {unit}: HIGH", "high"
    if st == "borderline" and val is not None:
        band = [b for b in (_f(x) for x in _l(r.get("band"))) if b is not None]
        span = f"{_num(band[0])}-{_num(band[1])}" if len(band) == 2 else "borderline"
        return f"{_num(val)} {unit}: in the {span} band; measure methylmalonic acid (MMA) before any product", "low"
    if st == "not_deficient" and val is not None:
        return (f"{_num(val)} {unit}: not deficient (at or above {_num(thr)}); the bloodwork page grades it against the "
                "full reference range"), "ok"
    return (_human(st) or "unknown state") + (f": {_num(val)} {unit}" if val is not None else ""), "nm"


def _sec_lab_status(result: dict) -> tuple[str, str]:
    rows_in = [r for r in _l(result.get("lab_status")) if isinstance(r, dict)]
    if not rows_in:
        return "", ""
    rows = []
    for r in rows_in:
        txt, cls = _lab_cell(r)
        label = _LAB_STATE.get(_s(r.get("state")), (_human(r.get("state")) or "Unknown", "nm"))[0]
        rows.append(f'<tr><th scope="row">{_t(_s(r.get("marker")).replace("_", " "))}</th>'
                    f'<td><span class="sx-tag sx-lt-{cls}">{_t(label)}</span></td><td>{_t(txt)}</td></tr>')
    return "Lab checks", (
        '<h3 class="sx-h3">Lab-driven checks</h3><p class="sx-lede">These are the measurements that can start (or stop) a '
        'supplement here. A card appears above for each one below its deficiency threshold, and a measured toxic-high value '
        'removes the product and adds an avoid card. The threshold is the deficiency cut-off, not the reference range, so a '
        "value can be 'not deficient' here and 'low' on the bloodwork page.</p>"
        + _table(["Marker", "State", "Your result"], rows, "Lab-driven checks"))


def _sec_suggestions(result: dict) -> tuple[str, str]:
    rows_in = [r for r in _l(result.get("genetic_suggestions")) if isinstance(r, dict)]
    if not rows_in:
        return "", ""
    rows = "".join(
        f'<tr><th scope="row">{_t(r.get("genes"))}</th><td class="sx-mono-c">{_t(r.get("your_file"))}</td>'
        f'<td>{_t(r.get("carried"))}</td><td>{_t(r.get("would_suggest"))}</td><td>{_t(r.get("confirm_with"))}</td>'
        f'<td>{_t(r.get("lab_result"))}</td><td class="sx-dim">{_t(r.get("status"))}</td></tr>' for r in rows_in)
    return "Genetic data", (
        '<h3 class="sx-h3">What the genetic data would suggest</h3><p class="sx-lede">Every genotype rule, read from your '
        'file whether it is a consumer genotyping file or a whole genome. Association only: no trial shows that choosing a '
        'supplement by these genotypes helps. Each row says what your file shows, what the rule suggests if the studied '
        'variant is carried, and the test that decides whether it is needed; a low measurement becomes a lab-driven card, '
        'and one at or above the deficiency threshold marks the genotype product optional.</p>'
        + _table(["Gene and locus", "Your file", "Result", "Genotype suggests", "Confirm with", "Your lab result", "Status"],
                 [rows], "What the genetic data would suggest"))


def _sec_evidence(result: dict) -> tuple[str, str]:
    ev_all = _d(result.get("rule_evidence"))
    if not ev_all:
        return "", ""
    rows = []
    for ev in ev_all.values():
        ev = _d(ev)
        pm = ", ".join("PMID " + _s(x.get("pmid")) for x in _l(ev.get("sources")) if isinstance(x, dict) and x.get("pmid"))
        tier = _s(ev.get("evidence_tier"))
        label, cls = _EVIDENCE.get(tier, (_human(tier), "none"))
        rows.append(f'<tr><th scope="row">{_t(ev.get("genes"))}</th>'
                    f'<td><span class="sx-badge sx-eb-{cls}">{_t(tier.replace("_", " "))}</span></td>'
                    f'<td>{_t(ev.get("former"))}</td><td>{_t(ev.get("note"))}</td><td class="sx-mono-c">{_t(pm)}</td></tr>')
    return "Evidence", (
        '<h3 class="sx-h3">Evidence tier of every single-SNP rule</h3><p class="sx-lede">A product chosen from a genotype '
        'is supported by a trial only when choosing or dosing it by genotype was shown to help. No rule below has such a '
        'trial: each rests on an association, which is why every genotype product above is labeled association-only.</p>'
        + _table(["Genes", "Evidence tier", "Earlier recommendation (before the evidence audit)", "Note", "Sources"], rows,
                 "Evidence tier of every single-SNP rule"))


def _sec_gaps(result: dict, kind: str) -> tuple[str, str]:
    gaps = [g for g in (_l(result.get("chip_gaps")) or _tier_cards(result, "chip_gap")) if isinstance(g, dict)]
    if not gaps:
        return "", ""
    heading = _gap_heading(kind)
    if _is_wgs(kind):
        n_ours = sum(1 for g in gaps if g.get("gap_kind") == "knowledge_base")
        blurb = ("These loci could not be evaluated. "
                 + (f"{n_ours} of them were sequenced but fall outside what GenomeLens can currently interpret: an "
                    "unvalidated GRCh38 coordinate, an undefined panel rule, or a variant class a reference block cannot "
                    "speak to. " if n_ours else "")
                 + "That is a limit of this tool, not of your sequencing.")
        blurb_html = _t(blurb)
    elif _is_array(kind):
        blurb_html = ("These SNPs are not on your chip, so the corresponding recommendation could not be checked. "
                      "Imputation (<code>--impute</code>) or a different chip may cover them.")
    else:
        blurb_html = ("These loci are not in the input data, so the corresponding rule could not be checked. "
                      "Imputation (<code>--impute</code>) or a different input file may cover them.")
    return _t(heading), (
        f'<h3 class="sx-h3">{_t(heading)} — couldn\'t evaluate ({len(gaps)})</h3>'
        f'<p class="sx-lede">{blurb_html}</p><div class="sx-grid sx-grid-gaps">{"".join(_gap_card(g) for g in gaps)}</div>')


# ── overview (hero) ─────────────────────────────────────────────────────────────────────────────────────────────────


def _basis_segments(result: dict, cards: list[dict]) -> list[tuple[str, float, float]]:
    """[(basis key, n items, monthly usd)] from stack_summary.by_basis, else summed from the cards."""
    known = ("measured_lab", "genotype_association")
    by = _d(_d(result.get("stack_summary")).get("by_basis"))
    if by:
        order = [k for k in known if k in by] + [k for k in by if k not in known]
        return [(k, _f(_d(by[k]).get("n")) or 0.0, _f(_pick(_d(by[k]), "monthly_usd", "monthly_total_usd", "usd")) or 0.0)
                for k in order]
    agg: dict[str, list[float]] = {}
    for c in cards:
        k = _basis_key(c)
        a = agg.setdefault(k, [0.0, 0.0])
        a[0] += 1
        a[1] += _f(c.get("monthly_cost_usd")) or 0.0
    order = [k for k in known if k in agg] + [k for k in agg if k not in known]
    return [(k, agg[k][0], agg[k][1]) for k in order]


def _numbers(result: dict, intel: dict) -> dict:
    cards = _positive(result)
    ss = _d(result.get("stack_summary"))
    n_items = _f(ss.get("n_items"))
    if n_items is None:
        n_items = _f(result.get("n_supplements"))
    if n_items is None:
        n_items = float(len(cards))
    monthly = _f(ss.get("monthly_total_usd"))
    if monthly is None:
        monthly = _f(result.get("total_estimated_cost_usd_monthly"))
    if monthly is None:
        monthly = sum(_f(c.get("monthly_cost_usd")) or 0.0 for c in cards)
    note = _s(ss.get("cost_basis_note")) or "Sum of the cards' monthly estimates; each card states its own cost basis."
    dpl = intel.get("daily_pill_load")
    pills = _f(_pick(dpl, "total", "count", "n", "pills", "units")) if isinstance(dpl, dict) else _f(dpl)
    by_slot = _d(_pick(dpl, "by_slot", "slots")) if isinstance(dpl, dict) else {}
    cpd = intel.get("cost_per_day_usd")
    per_day = _f(_pick(cpd, "total", "usd", "value", "amount")) if isinstance(cpd, dict) else _f(cpd)
    per_day_derived = False
    if per_day is None and monthly is not None and intel == {}:
        per_day, per_day_derived = monthly / 30.4, True
    return {"cards": cards, "n_items": n_items, "monthly": monthly, "note": note, "pills": pills, "by_slot": by_slot,
            "per_day": per_day, "per_day_derived": per_day_derived, "segments": _basis_segments(result, cards)}


def _basis_bar(segs: list[tuple[str, float, float]], cls_prefix: str = "sx") -> tuple[str, str]:
    """(bar html, legend html). Widths by cost, or by item count when no cost is stated."""
    total_usd = sum(s[2] for s in segs)
    total_n = sum(s[1] for s in segs)
    by_cost = total_usd > 0
    total = total_usd if by_cost else total_n
    p = cls_prefix
    if not segs or total <= 0:
        return (f'<div class="{p}-bar {p}-bar-empty" role="img" aria-label="No products, so no cost by basis">'
                f'<span class="{p}-bar-none">No products: nothing to split by basis</span></div>', "")
    pieces, legend, aria = [], [], []
    for k, n, usd in segs:
        label, cls, _desc = _BASIS.get(k, _BASIS_UNKNOWN if k in ("", "unstated") else (_human(k), "unk", ""))
        share = (usd if by_cost else n) / total * 100
        pieces.append(f'<span class="{p}-seg {p}-seg-{cls}" style="width:{share:.3f}%"></span>')
        legend.append(f'<li><span class="sx-sw sx-sw-{cls} {p}-sw-{cls}" aria-hidden="true"></span><b>{_t(label)}</b> ' +
                      (f'<span class="sx-num">{_t(_money(usd))}</span>/mo' if usd else 'no cost') + f' · {_t(_num(n))} item{"s" if n != 1 else ""} · '
                      f'<span class="sx-num">{share:.0f}%</span></li>')
        aria.append(f"{label} {_money(usd) + ' a month' if usd else 'no cost'}, {_num(n)} items, {share:.0f}%")
    basis = "cost" if by_cost else "item count (no cost stated)"
    return (f'<div class="{p}-bar" role="img" aria-label="{_a("Monthly cost by basis, widths by " + basis + ": " + "; ".join(aria))}">'
            f'<div class="{p}-bar-in">{"".join(pieces)}</div></div>',
            f'<ul class="{p}-legend-l">{"".join(legend)}</ul>')


def _sec_overview(result: dict, intel: dict, istate: str, kind: str) -> tuple[str, str]:
    num = _numbers(result, intel)
    safety = _d(result.get("safety"))
    states = [(_s(g), _s(_d(s).get("state"))) for g, s in safety.items()]
    cnt = {k: sum(1 for _g, st in states if st == k) for k in _STATE_TEXT}
    treat = {_s(g): _d(s) for g, s in safety.items() if _s(_d(s).get("group")) == "treatable"}
    t_rd = {k: sum(1 for s in treat.values() if _s(s.get("reading")) == k) for k in _READING_VIEW}
    t_unres = t_rd["phase_unresolved"] + t_rd["limited_review"] + t_rd["quality"]
    t_refused = sum(1 for s in treat.values() if _s(s.get("state")) == "refused")
    labs = [r for r in _l(result.get("lab_status")) if isinstance(r, dict)]
    measured = sum(1 for r in labs if _s(r.get("state")) not in ("not_measured", ""))
    lows = sum(1 for r in labs if _s(r.get("state")) == "low")
    highs = sum(1 for r in labs if _s(r.get("state")) == "high")
    console = (
        '<div class="sx-console" aria-label="Run summary">'
        f'<span class="sx-con-g"><span class="sx-con-k">Safety</span>{len(states)} genes · '
        f'<span class="sx-st-avd">{cnt["triggered"]} rule met</span> · <span class="sx-st-cau">{cnt["caution"]} unresolved</span> · '
        f'<span class="sx-st-na">{cnt["refused"]} not assessed</span> · <span class="sx-st-ok">{cnt["not_triggered"]} read, not met</span></span>'
        f'<span class="sx-con-g"><span class="sx-con-k">Labs</span>{len(labs)} rules · {measured} measured · {lows} low · {highs} high</span>'
        f'<span class="sx-con-g"><span class="sx-con-k">Stack</span>{_t(_num(num["n_items"]))} products · '
        f'{_t(_money(num["monthly"]))}/mo</span></div>')
    pills = num["pills"]
    pill_sub = "units a day" if pills is not None else ("not computed: no stack intelligence" if istate != "ok" else "not stated")
    if num["by_slot"]:
        pill_sub = " · ".join(f"{_SLOTS.get(_s(k), (_human(k),))[0]} {_num(v)}" for k, v in num["by_slot"].items()
                              if _f(v) is not None) or pill_sub
    per_day = num["per_day"]
    pd_sub = ("monthly ÷ 30.4 (derived here)" if num["per_day_derived"] else
              ("from the stack intelligence" if per_day is not None else "not stated"))
    kpis = (
        '<div class="sx-kpis">'
        f'<div class="sx-kpi"><div class="sx-kpi-l">Products</div><div class="sx-kpi-v sx-num">{_t(_num(num["n_items"]))}</div>'
        f'<div class="sx-kpi-s">in the stack</div></div>'
        f'<div class="sx-kpi sx-kpi-cost"><div class="sx-kpi-l">Monthly cost</div><div class="sx-kpi-v sx-num">'
        f'{_t(_money(num["monthly"]))}</div><div class="sx-kpi-s">{_t(num["note"])}</div></div>'
        f'<div class="sx-kpi"><div class="sx-kpi-l">Daily pill load</div><div class="sx-kpi-v sx-num">'
        f'{_t(_num(pills)) if pills is not None else "—"}</div><div class="sx-kpi-s">{_t(pill_sub)}</div></div>'
        f'<div class="sx-kpi"><div class="sx-kpi-l">Cost per day</div><div class="sx-kpi-v sx-num">'
        f'{_t(_money(per_day, cents=True)) if per_day is not None else "—"}</div><div class="sx-kpi-s">{_t(pd_sub)}</div></div>'
        '</div>')
    bar, legend = _basis_bar(num["segments"])
    basis_card = (f'<div class="sx-panel sx-basis"><div class="sx-k">Monthly cost by basis</div>{bar}{legend}'
                  '<p class="sx-dim sx-basis-n">Measured lab: started by a value in your bloodwork. Genotype association: '
                  'selected by a genotype, with no genotype-guided supplement trial.</p></div>')
    def _pill(g: str, st: str) -> str:
        txt, cls, short = _state_view(_d(safety.get(g)))
        return (f'<span class="sx-gpill sx-st-{cls}" title="{_a(txt)}">'
                f'<span class="sx-dot" aria-hidden="true"></span><b>{_t(g)}</b> {_t(short)}</span>')
    # the four core genes always get a pill; a treatable-condition gene gets one only when it has something to say (the group is summarized below)
    gene_pills = "".join(_pill(g, st) for g, st in states
                         if g not in treat or _s(treat[g].get("reading")) not in ("none", "refused", ""))
    treat_line = (f'<p class="sx-dim sx-basis-n">Vitamin-treatable conditions ({len(treat)} genes): {t_rd["biallelic"]} two copies · '
                  f'{t_rd["carrier"]} carrier · {t_unres} unresolved · {t_refused} not assessed · '
                  f'{len(treat) - t_rd["biallelic"] - t_rd["carrier"] - t_unres - t_refused} read, rule not met.</p>' if treat else "")
    gaps = [g for g in (_l(result.get("chip_gaps")) or _tier_cards(result, "chip_gap")) if isinstance(g, dict)]
    tiles = [("Avoid", len(_tier_cards(result, "avoid")), "avd"), ("Caution", len(_tier_cards(result, "caution")), "cau"),
             ("Indicated", len(_tier_cards(result, "indicated")), "ind")]
    safety_card = (
        '<div class="sx-panel sx-safe"><div class="sx-k">Safety layer</div><div class="sx-tiles">'
        + "".join(f'<div class="sx-tile sx-tile-{c}"><div class="sx-tile-v sx-num">{n}</div><div class="sx-tile-l">{l}</div></div>'
                  for l, n, c in tiles)
        + '</div>'
        + (f'<div class="sx-k sx-k-gap">Whole-gene safety screen</div><div class="sx-gpills">{gene_pills}</div>'
           f'<p class="sx-dim sx-basis-n">{cnt["refused"]} of {len(states)} not assessed: not assessed never means clear.</p>' + treat_line
           if states else '<p class="sx-dim">No whole-gene safety screen in this result.</p>')
        + '</div>')
    priorities, candidates = _priority_counts(result)
    counters = [*priorities,
                ("Candidates", candidates, "opt"),
                ("Genotype notes", len([r for r in _tier_cards(result, "informational") if not _is_carrier_note(r)]), "inf"),
                *([("Carrier notes", len([r for r in _tier_cards(result, "informational") if _is_carrier_note(r)]), "inf")]
                  if any(_is_carrier_note(r) for r in _tier_cards(result, "informational")) else []),
                (_gap_heading(kind), len(gaps), "gap")]
    counter_html = ('<div class="sx-counters">' + "".join(
        f'<div class="sx-ctr sx-ctr-{c}"><span class="sx-ctr-v sx-num">{n}</span><span class="sx-ctr-l">{_t(l)}</span></div>'
        for l, n, c in counters) + '</div>')
    intel_note = ""
    if istate != "ok":
        reason = _s(_d(result.get("intelligence")).get("reason")) if isinstance(result.get("intelligence"), dict) else ""
        intel_note = ('<p class="sx-unavail sx-intel-off" role="note">Schedule, upper-limit, interaction and retest checks '
                      'were not produced for this run' + (f" ({_t(reason)})" if reason else "") + '. Their absence here is not '
                      'a finding: no interaction or upper limit was checked.</p>')
    return ("Overview", console + kpis + f'<div class="sx-hero">{basis_card}{safety_card}</div>' + counter_html + intel_note
            + (_sec_intel_notes(intel) if istate == "ok" else ""))


# ── intelligence normalizers (the item shapes of supplement_intelligence are tolerated, not assumed) ────────────────


def _clock(v) -> tuple[str, int | None]:
    """("07:00", 420) from "07:00" / "7:00" / "7 am" / "19:30" / 420 (minutes); ("", None) if it is not a clock time."""
    if isinstance(v, (int, float)) and not isinstance(v, bool) and 0 <= v < 1440:
        m = int(v)
        return f"{m // 60:02d}:{m % 60:02d}", m
    s = _s(v).strip().lower()
    mt = re.match(r"^(\d{1,2})(?::(\d{2}))?\s*(am|pm|a\.m\.|p\.m\.)?$", s)
    if not mt:
        return _s(v).strip(), None
    h, mi = int(mt.group(1)), int(mt.group(2) or 0)
    ap = (mt.group(3) or "").replace(".", "")
    if ap == "pm" and h < 12:
        h += 12
    if ap == "am" and h == 12:
        h = 0
    if h > 24 or mi > 59:
        return _s(v).strip(), None
    m = min(h * 60 + mi, 1439)
    return f"{m // 60:02d}:{m % 60:02d}", m


def _names(v) -> list[str]:
    """Product / nutrient names from a string, a dict or a list of either."""
    out = []
    for it in ([v] if isinstance(v, (str, dict)) else _l(v)):
        if isinstance(it, str) and it.strip():
            out.append(it.strip())
        elif isinstance(it, dict):
            n = _s(_pick(it, "name", "product", "label", "nutrient", "product_id", "id"))
            if n:
                out.append(n)
    return out


def _norm_schedule(x) -> dict:
    slots_raw, seps_raw, notes = x, None, []
    if isinstance(x, dict):
        slots_raw = _pick(x, "slots", "timeline", "times", "items")
        if slots_raw is None:
            slots_raw = [{"slot": k, "items": v} for k, v in x.items() if k in _SLOTS]
        seps_raw = _pick(x, "separations", "separation_rules", "separation", "spacing", "rules", "constraints", "conflicts")
        notes = [n for n in ([x["notes"]] if isinstance(x.get("notes"), str) else _l(x.get("notes"))) if _s(n)]
    slots = []
    for s in _l(slots_raw):
        if not isinstance(s, dict):
            continue
        key = _s(_pick(s, "slot", "key", "id", "timing_slot"))
        label = _s(_pick(s, "label", "name", "title")) or _SLOTS.get(key, (_human(key) or "Slot",))[0]
        clock, minutes = _clock(_pick(s, "time", "clock", "at", "clock_time", "hhmm", "start"))
        items = []
        for it in _l(_pick(s, "items", "products", "supplements", "take")):
            if isinstance(it, str) and it.strip():
                items.append({"name": it.strip(), "dose": "", "note": "", "kind": ""})
            elif isinstance(it, dict):
                nm = _s(_pick(it, "name", "product", "label", "product_id"))
                if nm:
                    items.append({"name": nm, "dose": _s(_pick(it, "dose", "amount", "units_text")),
                                  "note": _s(_pick(it, "note", "why", "with", "instruction", "how", "timing")),
                                  "kind": _s(it.get("kind")).lower(), "units": _f(_pick(it, "units", "pills", "count"))})
        note = _s(_pick(s, "note", "notes", "text", "why"))
        if isinstance(s.get("notes"), list):
            note = " ".join(_s(n) for n in s["notes"] if _s(n))
        slots.append({"key": key, "label": label, "clock": clock, "min": minutes, "items": items, "note": note})
    slots.sort(key=lambda r: (r["min"] is None, r["min"] if r["min"] is not None else 0))
    seps = []
    for r in _l(seps_raw):
        if isinstance(r, str) and r.strip():
            seps.append({"a": "", "b": "", "hours": None, "text": r.strip(), "source": [], "basis": "", "status": "",
                         "gap": None, "moved": ""})
        elif isinstance(r, dict):
            pair = _names(_pick(r, "between", "pair", "products", "items", "nutrients"))
            a = " / ".join(_names(_pick(r, "a", "first", "product_a", "from"))) or (pair[0] if pair else "")
            b = " / ".join(_names(_pick(r, "b", "second", "product_b", "to", "and"))) or (" / ".join(pair[1:]) if len(pair) > 1 else "")
            seps.append({"a": a, "b": b, "hours": _f(_pick(r, "hours", "separate_hours", "min_hours", "separation_hours",
                                                              "min_gap_hours")),
                         "text": _s(_pick(r, "text", "why", "reason", "note", "message", "advice")),   # never `rule`: an id
                         "basis": _s(_pick(r, "hours_basis", "interval_basis", "basis")),
                         "status": _s(r.get("status")).lower(), "gap": _f(_pick(r, "gap_hours", "scheduled_gap_hours")),
                         "moved": _s(r.get("moved")),
                         "source": _src_texts(_pick(r, "sources", "source", "citation", "reference"))})
    return {"slots": slots, "seps": seps, "notes": [_s(n) for n in notes]}


def _norm_nutrient_ix(x) -> list[dict]:
    out = []
    for r in (_l(_pick(x, "items", "rows", "pairs")) if isinstance(x, dict) else _l(x)):
        if isinstance(r, str) and r.strip():
            out.append({"a": "", "b": "", "kind": "", "hours": None, "text": r.strip(), "source": [], "sev": "unk"})
        elif isinstance(r, dict):
            pair = _names(_pick(r, "between", "pair", "nutrients", "products", "items"))
            a = " / ".join(_names(_pick(r, "a", "first", "nutrient_a", "from"))) or (pair[0] if pair else "")
            b = " / ".join(_names(_pick(r, "b", "second", "nutrient_b", "to"))) or (" / ".join(pair[1:]) if len(pair) > 1 else "")
            out.append({"a": a, "b": b, "kind": _s(_pick(r, "kind", "type", "relation", "effect_type", "direction")),
                        "hours": _f(_pick(r, "hours", "separate_hours", "gap_hours", "separation_hours")),
                        "text": " ".join(_s(v) for v in (_pick(r, "text", "effect", "note", "mechanism", "message", "summary"),
                                                         _pick(r, "action", "advice", "management")) if _s(v)),
                        "source": _src_texts(_pick(r, "sources", "source", "citation", "reference")),
                        "sev": _sev(_pick(r, "severity", "level", "risk"))})
    return out


def _norm_ul(x) -> list[dict]:
    items = x
    if isinstance(x, dict):
        items = _pick(x, "items", "rows", "nutrients", "limits", "checks")
        if items is None:
            items = [dict(v, nutrient=v.get("nutrient", k)) for k, v in x.items() if isinstance(v, dict)]
    out = []
    for it in _l(items):
        if not isinstance(it, dict):
            continue
        ul_raw = _pick(it, "ul", "upper_limit", "limit", "tolerable_upper_intake", "ul_value", "ul_amount")
        ul_src = []
        if isinstance(ul_raw, dict):
            ul_src = _src_texts(_pick(ul_raw, "source", "sources", "citation"))
            ul = _f(_pick(ul_raw, "value", "amount", "ul"))
        else:
            ul = _f(ul_raw)
        hi = _f(_pick(it, "stack_high", "total_high", "high", "daily_high", "amount_high", "max", "total", "stack_total", "amount"))
        lo = _f(_pick(it, "stack_low", "total_low", "low", "daily_low", "amount_low", "min"))
        if hi is None and lo is not None:
            hi = lo
        pct = _f(_pick(it, "pct_of_ul_high", "pct_of_ul", "percent_of_ul", "pct", "percent"))
        if pct is None and ul and hi is not None:
            pct = hi / ul * 100
        status = _s(_pick(it, "status", "state", "level", "flag")).lower()
        if status in ("ok", "within", "below", "safe", "green", "under"):
            status = "ok"
        elif status in ("near", "approaching", "close", "amber", "warn", "warning", "near_ul"):
            status = "near"
        elif status in ("over", "above", "exceeds", "exceeded", "red", "high", "over_ul", "above_ul"):
            status = "over"
        elif status in ("no_ul", "none", "not_set", "no_limit"):
            status = "noul"
        elif status in ("not_assessed", "unassessed", "not_graded", "unknown", "n/a", "refused"):
            status = "na"                       # an amount, unit or age band was missing: never read as within the limit
        elif ul and hi is not None:
            status = "over" if hi > ul else ("near" if hi >= 0.8 * ul else "ok")
        else:
            status = "noul"
        contrib = []
        for p in _l(_pick(it, "products", "contributors", "from_products", "by_product", "sources_products")):
            if isinstance(p, str) and p.strip():
                contrib.append(p.strip())
            elif isinstance(p, dict):
                nm = _s(_pick(p, "name", "product", "product_id", "label"))
                plo, phi = _f(_pick(p, "low", "amount_low")), _f(_pick(p, "high", "amount_high", "amount"))
                amt = "" if phi is None and plo is None else (
                    _num(phi if plo is None else plo) if (plo is None or phi is None or plo == phi) else f"{_num(plo)}–{_num(phi)}")
                if nm:
                    contrib.append(nm + (f" {amt}" if amt else ""))
        out.append({"key": _s(_pick(it, "nutrient", "key", "id", "name")),
                    "label": _s(_pick(it, "label", "display", "nutrient_label", "title")) or
                    _nutrient_label(_s(_pick(it, "nutrient", "key", "id", "name"))),
                    "unit": _s(_pick(it, "unit", "units")), "lo": lo, "hi": hi, "ul": ul, "pct": pct, "status": status,
                    "source": ul_src or _src_texts(_pick(it, "ul_sources", "ul_source", "source", "sources", "citation",
                                                         "reference")),
                    "uncounted": [f'{_s(u.get("product"))} ({_s(u.get("reason"))})' if isinstance(u, dict) else _s(u)
                                  for u in _l(it.get("uncounted")) if u],
                    "reference": _ref_limit(it.get("reference_limit")),
                    "ref_val": _f(_pick(it.get("reference_limit"), "value", "amount", "limit"))
                    if isinstance(it.get("reference_limit"), dict) else None,
                    "ref_unit": _s(_d(it.get("reference_limit")).get("unit")),
                    "contrib": contrib, "note": _s(_pick(it, "note", "text", "comment", "applies_to", "caveat", "message")),
                    "ul_basis": _s(_pick(it, "ul_basis", "population", "applies", "life_stage"))})
    return out


def _ref_limit(v) -> str:
    """A reference intake shown for a nutrient with no UL (dict {value, unit, basis/source} or text)."""
    if isinstance(v, dict):
        val = _f(_pick(v, "value", "amount", "limit"))
        bits = [f"{_num(val)} {_s(v.get('unit'))}".strip() if val is not None else "",
                _s(_pick(v, "basis", "label", "note", "text")), "; ".join(_src_texts(_pick(v, "source", "sources")))]
        return " · ".join(b for b in bits if b)
    return _s(v)


def _drugs_checked(v) -> list[dict]:
    """The drugs the person listed: [{name, generic, as (current / planned), classes}] from strings or engine dicts."""
    out = []
    for d in _l(v):
        if isinstance(d, str) and d.strip():
            out.append({"name": d.strip(), "generic": "", "as": "", "classes": []})
        elif isinstance(d, dict):
            nm = _s(_pick(d, "listed", "name", "drug", "generic"))
            if nm:
                out.append({"name": nm, "generic": _s(d.get("generic")), "as": _s(_pick(d, "listed_as", "as", "status")),
                            "classes": _names(_pick(d, "classes", "drug_classes", "class"))})
    return out


def _norm_drug_ix(x, intel: dict) -> tuple[list[dict], list[dict]]:
    listed = _drugs_checked(_pick(intel, "drugs_checked", "drugs_listed", "listed_drugs", "current_drugs", "planned_drugs",
                                  "medications", "drugs"))
    items = x
    if isinstance(x, dict):
        listed = listed or _drugs_checked(_pick(x, "drugs_checked", "drugs_listed", "listed_drugs", "drugs", "medications",
                                                "current_drugs", "planned_drugs", "input_drugs"))
        items = _pick(x, "interactions", "items", "matches", "hits", "rows", "findings")
    rows = []
    for it in _l(items):
        if isinstance(it, str) and it.strip():
            rows.append({"product": "", "drug": "", "cls": "", "ckey": "", "sev": "unk", "text": it.strip(), "source": [],
                         "pid": "", "fam": "", "as": "", "sep": None, "sep_basis": ""})
        elif isinstance(it, dict):
            rows.append({"product": _s(_pick(it, "product", "product_name", "supplement", "name", "product_id")),
                         "pid": _s(it.get("product_id")), "fam": _s(it.get("family")),
                         "drug": _s(_pick(it, "drug", "medication", "drug_name", "listed_drug", "matched_drug")),
                         "cls": _s(_pick(it, "drug_class", "class", "class_name")), "ckey": _s(it.get("drug_class_key")),
                         "sev": _sev(_pick(it, "severity", "level", "risk", "grade")),
                         "text": " ".join(_s(v) for v in (_pick(it, "text", "effect", "mechanism", "summary", "message", "note"),
                                                          _pick(it, "action", "advice", "management", "recommendation")) if _s(v)),
                         "as": _s(it.get("listed_as")),
                         "sep": _f(_pick(it, "separation", "separation_hours", "hours")) if not isinstance(it.get("separation"), dict)
                         else _f(_pick(it["separation"], "hours", "before_hours", "after_hours")),
                         "sep_basis": _s(_pick(it, "interval_basis", "hours_basis")),
                         "source": _src_texts(_pick(it, "sources", "source", "citation", "reference"))})
    names = {d["name"].lower() for d in listed} | {d["generic"].lower() for d in listed if d["generic"]}
    for r in rows:
        if r["drug"] and r["drug"].lower() not in names:
            listed.append({"name": r["drug"], "generic": "", "as": r["as"], "classes": [r["cls"]] if r["cls"] else []})
            names.add(r["drug"].lower())
    return rows, listed


def _norm_watch(x) -> list[dict]:
    items = x
    if isinstance(x, dict):
        items = _pick(x, "items", "rows", "entries", "pairs", "watchlist", "matrix")
        if isinstance(items, dict) or items is None:
            src = items if isinstance(items, dict) else x
            items = []
            for k, v in src.items():
                if isinstance(v, list):
                    for e in v:
                        if isinstance(e, dict):
                            items.append({"product": k, **e})
                        elif isinstance(e, str):
                            items.append({"product": k, "drug_class": e})
                elif isinstance(v, dict):
                    for c, info in v.items():
                        items.append({"product": k, "drug_class": c, **(info if isinstance(info, dict) else {"severity": info})})
    out = []
    for it in _l(items):
        if not isinstance(it, dict):
            continue
        product = _s(_pick(it, "product", "product_name", "supplement", "name", "product_id", "family"))
        classes = _pick(it, "drug_class", "class", "class_name", "classes", "drug_classes")
        for c in ([classes] if isinstance(classes, str) else _names(classes)):
            if not c:
                continue
            out.append({"product": product, "pid": _s(it.get("product_id")), "fam": _s(it.get("family")), "cls": c,
                        "ckey": _s(it.get("drug_class_key")) if isinstance(classes, str) else "",
                        "sev": _sev(_pick(it, "severity", "level", "risk", "grade")),
                        "text": " ".join(_s(v) for v in (_pick(it, "text", "effect", "mechanism", "note", "summary", "message"),
                                                         _pick(it, "action", "advice", "management")) if _s(v)),
                        "examples": _names(_pick(it, "examples", "drugs", "example_drugs", "members")),
                        "source": _src_texts(_pick(it, "sources", "source", "citation", "reference"))})
    return out


def _norm_pgx(x) -> list[dict]:
    items = x
    if isinstance(x, dict):
        items = _pick(x, "items", "flags", "rows")
        if items is None:
            items = [dict(v, gene=v.get("gene", k)) if isinstance(v, dict) else {"gene": k, "text": _s(v)} for k, v in x.items()]
    out = []
    for it in _l(items):
        if isinstance(it, str) and it.strip():
            out.append({"gene": "", "pheno": "", "product": "", "sev": "unk", "text": it.strip(), "source": []})
        elif isinstance(it, dict):
            out.append({"gene": _s(_pick(it, "gene", "genes")),
                        "pheno": _s(_pick(it, "phenotype", "diplotype", "status", "metabolizer", "result")),
                        "product": " / ".join(_names(_pick(it, "product", "products", "supplement", "drug", "affects", "applies_to"))),
                        "sev": _sev(_pick(it, "severity", "level", "risk")),
                        "text": " ".join(_s(v) for v in (_pick(it, "text", "note", "implication", "summary", "message"),
                                                         _pick(it, "advice", "action", "recommendation")) if _s(v)),
                        "source": _src_texts(_pick(it, "sources", "source", "citation", "reference"))})
    return out


def _norm_retest(x) -> list[dict]:
    items = _pick(x, "items", "rows", "plan", "tests") if isinstance(x, dict) else x
    out = []
    for it in _l(items):
        if isinstance(it, str) and it.strip():
            out.append({"test": it.strip(), "when": "", "why": "", "for": "", "target": "", "optional": False, "baseline": "",
                        "source": []})
        elif isinstance(it, dict):
            when = _s(_pick(it, "when", "interval", "timing", "due", "after", "schedule"))
            wk, mo = _f(_pick(it, "interval_weeks", "weeks", "after_weeks")), _f(_pick(it, "interval_months", "months", "after_months"))
            if not when and wk is not None:
                when = f"after {_num(wk)} weeks"
            elif not when and mo is not None:
                when = f"after {_num(mo)} months"
            test = _s(_pick(it, "test", "lab", "name")) or _human(_s(it.get("marker")))
            out.append({"test": test, "when": when, "why": _s(_pick(it, "why", "reason", "text", "purpose", "note")),
                        "for": ", ".join(_names(_pick(it, "related_products", "products", "for", "product", "families",
                                                      "applies_to"))),
                        "target": _s(_pick(it, "target", "goal", "threshold", "target_range")),
                        "optional": it.get("optional") is True, "baseline": _s(_pick(it, "baseline", "current", "now")),
                        "source": _src_texts(_pick(it, "sources", "source", "citation", "reference"))})
    return out


def _product_lookup(cards: list[dict]) -> dict[str, str]:
    """product_id / family / lower-cased name -> display name, so intelligence rows keyed either way show the card's name."""
    m: dict[str, str] = {}
    for c in cards:
        nm = _s(c.get("name"))
        for k in (c.get("product_id"), c.get("family"), nm):
            if _s(k) and _s(k).lower() not in m:
                m[_s(k).lower()] = nm
    return m


def _display(row_product: str, pid: str, fam: str, look: dict[str, str]) -> str:
    for k in (pid, row_product, fam):
        if _s(k) and _s(k).lower() in look:
            return look[_s(k).lower()]
    return _human(row_product) if row_product and "_" in row_product and " " not in row_product else row_product


# ── intelligence sections ───────────────────────────────────────────────────────────────────────────────────────────


def _sec_schedule(intel: dict, cards: list[dict]) -> tuple[str, str]:
    sch = _norm_schedule(intel.get("schedule"))
    nix = _norm_nutrient_ix(intel.get("nutrient_interactions"))
    if not (sch["slots"] or sch["seps"] or nix):
        if not cards:
            return "", ""
        return "Schedule", '<p class="sx-empty">The stack intelligence produced no schedule for these products.</p>'
    timed = [s for s in sch["slots"] if s["min"] is not None]
    zones = (("Morning", 300, 660), ("Midday", 660, 900), ("Evening", 900, 1260), ("Night", 1260, 1440))
    def _x(m: float) -> float:
        return (min(max(m, 300), 1440) - 300) / 1140 * 100

    marks = []
    for s in timed:
        marks.append(f'<span class="sx-strip-m" style="left:{_x(s["min"]):.2f}%" title="{_a(s["clock"] + " " + s["label"] + ": " + str(len(s["items"])) + " item(s)")}">'
                     f'<span class="sx-strip-n sx-num">{len(s["items"])}</span></span>')
    clusters: list[list[dict]] = []
    for s in timed:                                 # slots within 75 min share one marker on a phone-width strip
        if clusters and s["min"] - clusters[-1][-1]["min"] <= 75:
            clusters[-1].append(s)
        else:
            clusters.append([s])
    for c in clusters:
        mid = (c[0]["min"] + c[-1]["min"]) / 2
        tip = "; ".join(f'{x["clock"]} {x["label"]}: {len(x["items"])}' for x in c)
        marks.append(f'<span class="sx-strip-c" style="left:{_x(mid):.2f}%" title="{_a(tip)}">'
                     f'<span class="sx-strip-n sx-num">{sum(len(x["items"]) for x in c)}</span></span>')
    zone_html = "".join(
        f'<span class="sx-zone" style="left:{(a - 300) / 1140 * 100:.2f}%;width:{(b - a) / 1140 * 100:.2f}%">'
        f'<span class="sx-zone-l">{z} · {sum(len(s["items"]) for s in timed if a <= s["min"] < b)}</span></span>'
        for z, a, b in zones)
    ticks = "".join(f'<span class="sx-tick sx-num" style="left:{(h * 60 - 300) / 1140 * 100:.2f}%">{h:02d}</span>'
                    for h in (6, 9, 12, 15, 18, 21, 24))
    strip = ("" if not timed else
             '<div class="sx-strip" aria-hidden="true"><div class="sx-strip-track">' + zone_html + "".join(marks) + '</div>'
             f'<div class="sx-ticks">{ticks}</div></div>')
    rows = []
    copy_lines = ["GenomeLens supplement schedule (not medical advice; confirm with a physician)", ""]
    for s in sch["slots"]:
        items_html = "".join(
            f'<li{" class=sx-tl-med" if it.get("kind") in ("medicine", "drug", "medication", "prescription") else ""}>'
            + ('<span class="sx-badge sx-medb">Your medicine</span> ' if it.get("kind") in ("medicine", "drug", "medication",
                                                                                         "prescription") else "")
            + f'<b>{_t(it["name"])}</b>' + (f' <span class="sx-dim">{_t(it["dose"])}</span>' if it["dose"] else "")
            + (f' <span class="sx-tl-in">{_t(it["note"])}</span>' if it["note"] else "") + "</li>" for it in s["items"])
        rows.append(f'<li class="sx-tl-row"><div class="sx-tl-time sx-num">{_t(s["clock"] or "Any")}</div>'
                    f'<div class="sx-tl-rail" aria-hidden="true"><span class="sx-tl-node"></span></div>'
                    f'<div class="sx-tl-body"><div class="sx-tl-slot">{_t(s["label"])}</div>'
                    + (f'<ul class="sx-tl-items">{items_html}</ul>' if items_html else '<p class="sx-dim">Nothing in this slot.</p>')
                    + (f'<p class="sx-tl-note">{_t(s["note"])}</p>' if s["note"] else "") + "</div></li>")
        copy_lines.append(f'{(s["clock"] or "Any time"):<9} {s["label"]}: '
                          + ("; ".join(it["name"] + (f' ({it["dose"]})' if it["dose"] else "") for it in s["items"]) or "nothing"))
    sep_html = ""
    if sch["seps"]:
        lis = []
        copy_lines += ["", "Separation rules:"]
        for r in sch["seps"]:
            pair = (f'<b>{_t(r["a"])}</b> <span class="sx-ix-arrow" aria-hidden="true">↔</span><span class="sx-vh"> and </span> '
                    f'<b>{_t(r["b"])}</b>') if r["a"] and r["b"] else ""
            hrs = f'{_num(r["hours"])} h' if r["hours"] is not None else "rule"
            st = r["status"]
            if st in ("spaced", "ok", "met", "satisfied"):
                st_html = ('<span class="sx-badge sx-sep-ok">Spaced'
                           + (f': {_t(_num(r["gap"]))} h apart in this schedule' if r["gap"] is not None else "") + '</span>')
            elif st:
                st_html = (f'<span class="sx-badge sx-sep-no">{_t(_human(st))}'
                           + (f': {_t(_num(r["gap"]))} h apart' if r["gap"] is not None else "") + '</span>')
            else:
                st_html = ""
            lis.append(f'<li><span class="sx-sep-h sx-num">{_t(hrs)}</span><span class="sx-sep-t">{pair}'
                       + (": " if pair and r["text"] else "") + f'{_t(r["text"])}'
                       + (f' {st_html}' if st_html else "")
                       + (f'<span class="sx-src">Moved: {_t(r["moved"])}</span>' if r["moved"] else "")
                       + (f'<span class="sx-src">Interval: {_t(r["basis"])}</span>' if r["basis"] else "")
                       + (f'<span class="sx-src"> Source: {_t("; ".join(r["source"]))}</span>' if r["source"] else "")
                       + "</span></li>")
            copy_lines.append("- " + " / ".join(p for p in (r["a"], r["b"]) if p)
                              + (f" {_num(r['hours'])} h apart" if r["hours"] is not None else "") + (f": {r['text']}" if r["text"] else ""))
        sep_html = f'<h3 class="sx-h3">Separation rules</h3><ul class="sx-seps">{"".join(lis)}</ul>'
    nix_html = ""
    if nix:
        lis = []
        for r in nix:
            pair = (f'<b>{_t(r["a"])}</b> <span class="sx-ix-arrow" aria-hidden="true">↔</span><span class="sx-vh"> and </span> '
                    f'<b>{_t(r["b"])}</b>') if r["a"] and r["b"] else ""
            kind = _human(r["kind"]) if r["kind"] else ""
            lis.append(f'<li class="sx-nix sx-sev-{r["sev"]}">'
                       + (f'<span class="sx-badge sx-kind">{_t(kind)}</span>' if kind else "")
                       + f'<span>{pair}' + (": " if pair and r["text"] else "") + f'{_t(r["text"])}'
                       + (f' <span class="sx-num sx-dim">({_num(r["hours"])} h apart)</span>' if r["hours"] is not None else "")
                       + (f'<span class="sx-src"> Source: {_t("; ".join(r["source"]))}</span>' if r["source"] else "")
                       + "</span></li>")
        nix_html = f'<h3 class="sx-h3">Nutrient interactions</h3><ul class="sx-nixs">{"".join(lis)}</ul>'
    notes = "".join(f'<p class="sx-dim sx-tl-foot">{_t(n)}</p>' for n in sch["notes"])
    copy_lines += ["", "Not medical advice. Confirm doses and timing with a physician or pharmacist."]
    copy = (f'<div class="sx-copy" data-sx-js hidden><button type="button" id="sx-copy" class="sx-fbtn">Copy schedule as text</button>'
            f'<span id="sx-copy-msg" class="sx-dim" aria-live="polite"></span></div>'
            f'<pre id="sx-copy-src" class="sx-copy-src" hidden>{_t(chr(10).join(copy_lines))}</pre>')
    body = (strip + (f'<ol class="sx-tl">{"".join(rows)}</ol>' if rows else "") + copy + sep_html + nix_html + notes)
    return "Schedule", ('<p class="sx-lede">When each product is taken across the day, with the spacing rules applied. '
                        'Clock times are defaults to adapt to your own day.</p>' + body)


def _sec_upper_limits(intel: dict, cards: list[dict]) -> tuple[str, str]:
    rows = _norm_ul(intel.get("upper_limits"))
    if not rows:
        if not cards:
            return "", ""
        return "Upper limits", ('<p class="sx-empty">No nutrient in this stack has a Tolerable Upper Intake Level to compare '
                                'against, or the stack intelligence returned none.</p>')
    notes: list[str] = []
    out = []
    for r in rows:
        hi, lo, ul = r["hi"], r["lo"], r["ul"]
        ref = r["ref_val"] if (not ul and r["ref_val"] and (not r["ref_unit"] or r["ref_unit"].lower() == r["unit"].lower())) else None
        scale = max([v for v in ((ul or 0) * 1.25, (ref or 0) * 1.25, (hi or 0) * 1.08, lo or 0) if v] or [1.0])
        fill = (hi or 0) / scale * 100
        band_l = (lo or 0) / scale * 100 if lo is not None and hi is not None and lo < hi else None
        ul_x = (ul / scale * 100) if ul else None
        refs = []
        for s in r["source"]:
            if s not in notes:
                notes.append(s)
            refs.append(notes.index(s) + 1)
        st_label = {"ok": "Within UL", "near": "Near UL", "over": "Over UL", "noul": "No UL set",
                    "na": "Not assessed"}[r["status"]]
        amount = ("—" if hi is None else (_num(hi) if lo is None or lo == hi else f"{_num(lo)}–{_num(hi)}"))
        vs = f' / UL {_num(ul)}' if ul else ""
        pct = f' · {r["pct"]:.0f}% of UL' if r["pct"] is not None and ul else ""
        aria = (f'{r["label"]}: stack {amount} {r["unit"]} a day' + (f', upper limit {_num(ul)} {r["unit"]}' if ul else ", no upper limit set")
                + (f', {r["pct"]:.0f}% of the limit' if r["pct"] is not None and ul else "") + f": {st_label}")
        tip = "; ".join(r["source"]) or "Source not stated"
        out.append(
            f'<div class="sx-ul sx-ul-{r["status"]}" role="group" aria-label="{_a(aria)}">'
            f'<div class="sx-ul-h"><span class="sx-ul-n">{_t(r["label"])}</span>'
            f'<span class="sx-ul-v sx-num">{_t(amount)}{_t(vs)} {_t(r["unit"])}<span class="sx-dim">{_t(pct)}</span></span>'
            f'<span class="sx-badge sx-ul-st">{_t(st_label)}</span></div>'
            f'<div class="sx-ul-track" title="{_a(tip)}" aria-hidden="true">'
            + (f'<span class="sx-ul-band" style="left:{band_l:.2f}%;width:{fill - band_l:.2f}%"></span>' if band_l is not None else "")
            + f'<span class="sx-ul-fill" style="width:{min(fill, 100):.2f}%"></span>'
            + (f'<span class="sx-ul-mark" style="left:{ul_x:.2f}%"><span class="sx-ul-mark-l sx-num">UL</span></span>' if ul_x is not None else "")
            + (f'<span class="sx-ul-mark sx-ul-ref" style="left:{ref / scale * 100:.2f}%"><span class="sx-ul-mark-l sx-num">REF</span></span>'
               if ref else "")
            + '</div>'
            f'<div class="sx-ul-f">'
            + (f'<span>From: {_t("; ".join(r["contrib"]))}</span>' if r["contrib"] else "")
            + (f'<span>{_t(r["ul_basis"])}</span>' if r["ul_basis"] else "")
            + (f'<span>{_t(r["note"])}</span>' if r["note"] else "")
            + (f'<span class="sx-ul-unc">Not counted: {_t("; ".join(r["uncounted"]))}</span>'
               if r["uncounted"] and "not counted" not in r["note"].lower() else "")
            + (f'<span>Reference: {_t(r["reference"])}</span>' if r["reference"] else "")
            + (f'<span class="sx-refs">Source {", ".join(f"[{i}]" for i in refs)}</span>' if refs else '<span class="sx-dim">Source not stated</span>')
            + '</div></div>')
    foot = ("" if not notes else
            '<ol class="sx-fn">' + "".join(f'<li>{_t(n)}</li>' for n in notes) + '</ol>')
    legend = ('<p class="sx-ul-legend"><span class="sx-badge sx-ul-ok-b">Within UL</span><span class="sx-badge sx-ul-near-b">Near UL</span>'
              '<span class="sx-badge sx-ul-over-b">Over UL</span><span class="sx-badge sx-ul-na-b">Not assessed</span>'
              '<span class="sx-dim">Not assessed: an amount, a unit or an age band was missing, so the row is not graded '
              '(it never reads as within the limit). Bar: the stack\'s daily amount at the high end '
              'of each dose range (the shaded band is the low-to-high range); the marker is the Tolerable Upper Intake Level. '
              'Food is not counted.</span></p>')
    return "Upper limits", ('<p class="sx-lede">Summed daily intake from every product in the stack, against the adult Tolerable '
                            'Upper Intake Level (UL).</p>' + legend + f'<div class="sx-uls">{"".join(out)}</div>' + foot)


def _sec_interactions(intel: dict, cards: list[dict]) -> tuple[str, str]:
    look = _product_lookup(cards)
    watch = _norm_watch(intel.get("class_watchlist"))
    drugs, listed = _norm_drug_ix(intel.get("drug_interactions"), intel)
    pgx = _norm_pgx(intel.get("pgx_flags"))
    unmatched = _names(_pick(intel, "unmatched_drugs", "unknown_drugs", "drugs_not_found"))
    if not (watch or drugs or pgx or listed or unmatched):
        if not cards:
            return "", ""
        return "Interactions", ('<p class="sx-empty">The class watchlist has no entry for these products and no drug was '
                                'listed. This is a screen of known classes, not a complete interaction check: ask a '
                                'pharmacist before combining a supplement with any prescription drug.</p>')
    parts = []
    # a column is "a class of a drug you listed" by the engine's class key or its name, from the interaction rows and from
    # the classes the engine resolved for each listed drug (drugs_checked)
    hit_keys = ({r["ckey"].lower() for r in drugs if r["ckey"]} | {r["cls"].lower() for r in drugs if r["cls"]}
                | {c.lower() for d in listed for c in d["classes"] if c})
    if unmatched:
        parts.append('<div class="sx-unmatched" role="note"><b>Not in the interaction tables:</b> '
                     + ", ".join(f'<span class="sx-badge">{_t(x)}</span>' for x in unmatched)
                     + ' <span>These drugs were not checked, so this page cannot clear them. Ask a pharmacist.</span></div>')
    if listed or drugs:
        lis = []
        for r in sorted(drugs, key=lambda r: -_SEV_RANK[r["sev"]]):
            prod = _display(r["product"], r["pid"], r["fam"], look)
            lis.append(f'<li class="sx-dx sx-sev-{r["sev"]}"><span class="sx-badge sx-sevb">{_t(_SEV_LABEL[r["sev"]])}</span>'
                       f'<span class="sx-dx-b"><b>{_t(prod or "Stack")}</b>'
                       + (f' <span class="sx-ix-arrow" aria-hidden="true">×</span><span class="sx-vh"> with </span> <b>{_t(r["drug"])}</b>' if r["drug"] else "")
                       + (f' <span class="sx-dim">({_t(r["cls"])})</span>' if r["cls"] else "")
                       + (f' <span class="sx-badge">{_t(r["as"])}</span>' if r["as"] else "")
                       + (f'<span class="sx-dx-t">{_t(r["text"])}</span>' if r["text"] else "")
                       + (f'<span class="sx-dx-t">Separate by {_t(_num(r["sep"]))} h'
                          + (f' ({_t(r["sep_basis"])})' if r["sep_basis"] else "") + '</span>' if r["sep"] is not None else "")
                       + (f'<span class="sx-src">Source: {_t("; ".join(r["source"]))}</span>' if r["source"] else "")
                       + "</span></li>")
        chips = " ".join(
            f'<span class="sx-badge sx-drug" title="{_a("; ".join(d["classes"]))}">{_t(d["name"])}'
            + (f' <span class="sx-dim">{_t(d["as"])}</span>' if d["as"] else "") + '</span>' for d in listed)
        classes = sorted({c for d in listed for c in d["classes"] if c})
        parts.append('<div class="sx-callout"><h3 class="sx-h3 sx-h3-avd">Drugs you listed</h3>'
                     + (f'<p class="sx-drugs">{chips}</p>' if listed else "")
                     + (f'<p class="sx-dim sx-drug-cls">Classes checked: {_t("; ".join(classes))}</p>' if classes else "")
                     + (f'<ul class="sx-dxs">{"".join(lis)}</ul>' if lis else
                        '<p class="sx-dim">No watchlist interaction was found for the drugs you listed. This is a screen of '
                        'known classes, not a complete interaction check.</p>')
                     + '</div>')
    # the matrix: the watchlist's classes plus the classes of the drugs the person listed (the engine moves a listed drug's
    # class out of the watchlist and into drug_interactions, so without these the matrix could never show what matters most)
    mx = [dict(r, listed=False, drug="") for r in watch]
    mx += [{"product": r["product"], "pid": r["pid"], "fam": r["fam"], "cls": r["cls"] or r["drug"], "ckey": r["ckey"],
            "sev": r["sev"], "text": r["text"], "examples": [], "source": r["source"], "listed": True, "drug": r["drug"]}
           for r in drugs if (r["cls"] or r["drug"]) and (r["product"] or r["pid"] or r["fam"])]
    if mx:
        prods: list[str] = []
        classes: list[str] = []
        cell: dict[tuple[str, str], dict] = {}
        ckeys: dict[str, set] = {}
        you_take: dict[str, list[str]] = {}
        for r in sorted(mx, key=lambda r: not r["listed"]):           # listed-drug classes first
            p = _display(r["product"], r["pid"], r["fam"], look) or "Stack"
            if p not in prods:
                prods.append(p)
            if r["cls"] not in classes:
                classes.append(r["cls"])
            ckeys.setdefault(r["cls"], set()).update(k for k in (r["ckey"].lower(), r["cls"].lower()) if k)
            if r["listed"] and r["drug"] and r["drug"] not in you_take.setdefault(r["cls"], []):
                you_take[r["cls"]].append(r["drug"])
            k = (p, r["cls"])
            cur = cell.get(k)
            if cur is None or (r["listed"] and not cur["listed"]) or (r["listed"] == cur["listed"] and _SEV_RANK[r["sev"]] > _SEV_RANK[cur["sev"]]):
                cell[k] = {**r, "listed": r["listed"] or bool(cur and cur["listed"]),
                           "texts": ([r["text"]] if r["text"] else []) + (cur["texts"] if cur else [])}
            elif r["text"]:
                cur["texts"].append(r["text"])
        for d in listed:                                            # a listed drug's classes, even with no row here
            for c in d["classes"]:
                for col, keys in ckeys.items():
                    if c.lower() in keys and d["name"] not in you_take.setdefault(col, []):
                        you_take[col].append(d["name"])
        hit_cols = {c for c in classes if (ckeys.get(c, set()) & hit_keys) or you_take.get(c)}
        head = "".join(f'<th scope="col" class="sx-mx-c{" sx-mx-hitcol" if c in hit_cols else ""}">'
                       f'<span class="sx-mx-cl">{_t(c)}</span>'
                       + (f'<span class="sx-mx-you">you take: {_t(", ".join(you_take[c]))}</span>' if you_take.get(c) else
                          ('<span class="sx-vh"> (a class of a drug you listed)</span>' if c in hit_cols else ""))
                       + '</th>' for c in classes)
        body = []
        notes = []   # each cell's interaction text, printed under the matrix (HV-58): the cell shows only a severity word
        for p in prods:
            tds = []
            for c in classes:
                e = cell.get((p, c))
                if e is None:
                    tds.append('<td class="sx-mx-x sx-mx-0"><span class="sx-vh">not in the watchlist</span></td>')
                    continue
                hit = " sx-mx-hit" if e["listed"] else ""
                tip = " ".join(e["texts"]) or _SEV_LABEL[e["sev"]]
                if e["texts"]:
                    notes.append(f'<li><strong>{_t(p)} with {_t(c)}</strong> ({_t(_SEV_LABEL[e["sev"]])}): {_t(" ".join(e["texts"]))}</li>')
                tds.append(f'<td class="sx-mx-x sx-sev-{e["sev"]}{hit}" title="{_a(tip)}"><span class="sx-mx-s">'
                           f'{_t(_SEV_LABEL[e["sev"]])}</span>' + ('<span class="sx-vh"> (a drug you listed)</span>' if hit else "") + '</td>')
            body.append(f'<tr><th scope="row" class="sx-mx-p">{_t(p)}</th>{"".join(tds)}</tr>')
        matrix = (f'<div class="sx-scroll sx-mx-wrap" role="region" aria-label="Interaction matrix: products by drug class" tabindex="0">'
                  f'<table class="sx-mx"><thead><tr><th scope="col" class="sx-mx-p">Product</th>{head}</tr></thead>'
                  f'<tbody>{"".join(body)}</tbody></table></div>')
        if notes:
            matrix += f'<ul class="sx-mx-notes">{"".join(notes)}</ul>'
        legend = ('<p class="sx-mx-legend">' + _sev_legend({r["sev"] for r in mx}, intel) +
                  '<span class="sx-dim">An empty cell means the pair is not in the watchlist; an empty cell never clears '
                  'a pair. A ringed cell is an interaction with a drug you listed; its column says which.</span></p>')
        parts.append('<h3 class="sx-h3">Interaction matrix</h3><p class="sx-lede">Products in this stack against the drug '
                     'classes with a known interaction: the classes of the drugs you listed first, then the watchlist of '
                     'classes worth knowing whether or not you take one.</p>' + legend + matrix)
    if watch:
        rows = []
        for r in sorted(watch, key=lambda r: (-_SEV_RANK[r["sev"]], _display(r["product"], r["pid"], r["fam"], look))):
            rows.append(f'<tr><th scope="row">{_t(_display(r["product"], r["pid"], r["fam"], look))}</th><td>{_t(r["cls"])}'
                        + (f'<div class="sx-dim">e.g. {_t(", ".join(r["examples"][:5]))}</div>' if r["examples"] else "")
                        + f'</td><td><span class="sx-badge sx-sev-{r["sev"]}">{_t(_SEV_LABEL[r["sev"]])}</span></td>'
                        f'<td>{_t(r["text"])}</td><td class="sx-src">{_t("; ".join(r["source"]))}</td></tr>')
        parts.append('<h3 class="sx-h3">Drug-class watchlist</h3>'
                     + _table(["Product", "Drug class", "Severity", "What to watch", "Source"], rows, "Drug-class watchlist details"))
    if pgx:
        lis = "".join(
            f'<li class="sx-pgx sx-sev-{r["sev"]}"><span class="sx-gene sx-badge">{_t(r["gene"] or "PGx")}</span>'
            + (f' <span class="sx-badge">{_t(r["pheno"])}</span>' if r["pheno"] else "")
            + f'<span class="sx-pgx-b">' + (f'<b>{_t(r["product"])}</b>: ' if r["product"] else "") + f'{_t(r["text"])}'
            + (f'<span class="sx-src"> Source: {_t("; ".join(r["source"]))}</span>' if r["source"] else "") + '</span></li>'
            for r in pgx)
        parts.append(f'<h3 class="sx-h3">Pharmacogenomic flags</h3><ul class="sx-pgxs">{lis}</ul>')
    return "Interactions", "".join(parts)


def _sec_retest(intel: dict, cards: list[dict]) -> tuple[str, str]:
    rows_in = _norm_retest(intel.get("retest_plan"))
    if not rows_in:
        if not cards:
            return "", ""
        return "Retest", '<p class="sx-empty">The stack intelligence set no retest for these products.</p>'
    rows = [f'<tr><th scope="row">{_t(r["test"])}' + (' <span class="sx-badge">optional</span>' if r["optional"] else "")
            + f'</th><td>{_t(r["when"]) or "—"}</td>'
            f'<td>{_t(r["for"]) or "—"}' + (f'<div class="sx-dim">Now: {_t(r["baseline"])}</div>' if r["baseline"] else "")
            + f'</td><td>{_t(r["why"])}' + (f'<div class="sx-dim">Target: {_t(r["target"])}</div>' if r["target"] else "")
            + (f'<div class="sx-src">Source: {_t("; ".join(r["source"]))}</div>' if r["source"] else "")
            + '</td></tr>' for r in rows_in]
    return "Retest", ('<p class="sx-lede">The laboratory tests that confirm a product is needed, or show it is working, and '
                      'when to take them.</p>' + _table(["Test", "When", "For", "Why"], rows, "Retest plan, test by test"))


# ── economics: test-first cost comparisons and priced decisions ─────────────────────────────────────────────────────

_ECON_TIER = {"evidence": ("Evidence: every input sourced or derived from sourced figures", "ok"), "research": ("Research: default assumption, not sourced", "low"),
              "not_calculated": ("NOT CALCULATED", "nm")}
_CHEAPER = {"test_first": "Test first", "blind": "Take it blind", "equal": "Equal"}


def _be_text(be) -> str:
    """A break-even prevalence outside 0-100% is a statement about every prevalence, not a share."""
    if not isinstance(be, (int, float)):
        return "—"
    if be >= 1:
        return "above 100% (any prevalence)"
    if be <= 0:
        return "at or below 0% (no prevalence)"
    return f"{float(be):.1%}"


def _econ_sens(r: dict) -> str:
    sv = _d(r.get("sensitivity"))
    res = _d(sv.get("result"))
    if not res.get("cheaper"):
        return ""
    return (f'<div class="sx-dim">Sensitivity ({_t(sv.get("label"))}): test first {_t(_money(res.get("test_first_cost"), cents=True))}; '
            f'{"the verdict CHANGES to " + _t(_CHEAPER.get(_s(res.get("cheaper")), "")) if sv.get("verdict_changes") else "the verdict holds"}.</div>')


def _econ_tag(r: dict) -> str:
    label, cls = _ECON_TIER.get(_s(r.get("tier")), ("Status not stated", "nm"))
    return f'<span class="sx-tag sx-lt-{cls}">{_t(label)}</span><span class="sx-dim"> {_t(r.get("status"))}</span>'


def _econ_inputs(r: dict) -> str:
    items = []
    for i in _l(r.get("inputs")):
        i = _d(i)
        v = i.get("value")
        unit = _s(i.get("unit"))
        val = (_money(v, cents=True) if unit.startswith("USD") and isinstance(v, (int, float)) else
               (f"{float(v):.1%}" if unit == "proportion" and isinstance(v, (int, float)) else _num(v)))
        tail = "/month" if unit == "USD/month" else ""
        src = _s(i.get("source"))
        yr = _s(i.get("price_year"))
        items.append(f'<li><b>{_t(i.get("name"))}</b>: {_t(val)}{_t(tail)} <span class="sx-badge sx-eb-none">{_t(i.get("basis"))}</span>'
                     + (f' <span class="sx-dim">price year {_t(yr)}</span>' if yr else "")
                     + (f'<div class="sx-src">Source: {_t(src)}</div>' if src else "")
                     + (f'<div class="sx-dim">{_t(i.get("note"))}</div>' if _s(i.get("note")) else "") + "</li>")
    return f'<ul class="sx-econ-in">{"".join(items)}</ul>' if items else ""


def _sec_economics(result: dict) -> tuple[str, str]:
    ec = _d(result.get("economics"))
    if not ec:
        return "", ""
    if ec.get("status") != "ok":
        return "Economics", f'<p class="sx-empty">The economic layer was not produced for this run ({_t(ec.get("reason"))}); its absence is not a finding.</p>'
    tf = [_d(r) for r in _l(ec.get("test_first"))]
    dec = [_d(r) for r in _l(ec.get("decisions"))]
    rows = []
    for r in tf:
        res = _d(r.get("result"))
        be = res.get("break_even_prevalence")
        rows.append(
            f'<tr><th scope="row">{_t(r.get("product"))}<div class="sx-dim">{_t(r.get("test"))}</div>'
            + (f'<div class="sx-dim">Need: {_t(_s(r.get("need_rule")).split(":")[0])}</div>' if _s(r.get("need_rule")) else "") + '</th>'
            f'<td class="sx-num">{_t(_money(res.get("blind_cost"), cents=True)) if res.get("blind_cost") is not None else "—"}</td>'
            f'<td class="sx-num">{_t(_money(res.get("test_first_cost"), cents=True)) if res.get("test_first_cost") is not None else "—"}</td>'
            f'<td>{_t(_CHEAPER.get(_s(res.get("cheaper")), "—"))}'
            + (f'<div class="sx-dim">by {_t(_money(res.get("saving"), cents=True))} a year</div>' if res.get("saving") else "") + '</td>'
            f'<td>{_t(_be_text(be))}<div class="sx-dim">{_t(res.get("break_even_reading"))}</div></td>'
            f'<td>{_econ_tag(r)}' + (f'<div class="sx-dim">{_t(r.get("reason"))}</div>' if _s(r.get("reason")) else "")
            + _econ_sens(r)
            + f'<details class="sx-econ-d"><summary>Every input and its basis</summary>'
            + (f'<p class="sx-dim">Need line: {_t(r.get("need_rule"))}</p>' if _s(r.get("need_rule")) else "")
            + f'{_econ_inputs(r)}</details></td></tr>')
    tf_html = ("" if not rows else
               '<h3 class="sx-h3">Test first, or take it blind for 12 months?</h3><p class="sx-lede">A cost comparison, not a '
               'health benefit: no trial measured a health gain from either strategy, so there is no QALY. Blind = 12 months of '
               'the product. Test first = the confirming test, plus the product only if the result shows a need (the line this '
               'page itself uses), weighted by how common that result is. The break-even prevalence is the share needing the product '
               'at which the two cost the same. Test prices are Medicare Clinical Laboratory Fee Schedule rates (a payer rate; a '
               'self-pay price is usually higher, which raises the cost of testing first).</p>'
               + _table(["Product and test", "Blind, 12 mo", "Test first, expected", "Cheaper", "Break-even P(need)", "Basis"],
                        rows, "Test first or take it blind"))
    drows = []
    for r in dec:
        inc = r.get("incremental_cost")
        nc = [x for x in _l(r.get("not_calculated_parts")) if _s(x)]
        drows.append(
            f'<tr><th scope="row">{_t(r.get("title"))}<div class="sx-dim">{_t(r.get("decision_kind"))} · {_t(r.get("trigger"))}</div></th>'
            f'<td class="sx-num">{_t(_money(inc, cents=True)) if isinstance(inc, (int, float)) else "—"}'
            + (f'<div class="sx-dim">{_t(r.get("scope"))}</div>' if _s(r.get("scope")) else "") + '</td>'
            f'<td>{_econ_tag(r)}' + (f'<div class="sx-dim">{_t(r.get("reason"))}</div>' if _s(r.get("reason")) else "")
            + (f'<div class="sx-dim">Not calculated within this row: {_t("; ".join(nc))}</div>' if nc else "")
            + (f'<details class="sx-econ-d"><summary>Every input and its basis</summary>{_econ_inputs(r)}</details>' if _l(r.get("inputs")) else "")
            + '</td></tr>')
    dec_html = ("" if not drows else
                '<h3 class="sx-h3">Priced safety and interaction decisions</h3><p class="sx-lede">Priced only where a measured '
                'event rate and an event cost exist. An avoid decision takes E = 1 (leaving the substance out removes its effect) '
                'when every other input is sourced; the alternative\'s own cost always counts. Incremental cost = the decision '
                'minus the comparator (negative = cheaper). A decision about a drug you have not listed is a value IF it is '
                'started. A row with one unsourced input is a research figure; a row without an event rate or cost is NOT '
                'CALCULATED, with the reason.</p>'
                + _table(["Decision", "Incremental cost", "Basis"], drows, "Priced safety and interaction decisions"))
    foot = f'<p class="sx-note">{_t(ec.get("not_summed"))} Dollar year: {_t(ec.get("dollar_year"))}.</p>'
    return "Economics", tf_html + dec_html + foot


def _sec_intel_notes(intel: dict) -> str:
    notes = [n for n in ([intel["notes"]] if isinstance(intel.get("notes"), str) else _l(intel.get("notes"))) if _s(n)]
    if not notes:
        return ""
    return ('<div class="sx-panel sx-intel-notes" role="note"><div class="sx-k">Stack checks: notes from the analysis</div><ul>'
            + "".join(f'<li>{_t(n if isinstance(n, str) else _pick(n, "text", "note", "message", default=n))}</li>' for n in notes)
            + "</ul></div>")


# ── page assembly ───────────────────────────────────────────────────────────────────────────────────────────────────


def _section(i: int, sid: str, title: str, body: str, cls: str = "") -> str:
    return (f'<section class="sx-sec {cls}" id="{sid}" aria-labelledby="{sid}-h">'
            f'<h2 class="sx-h2" id="{sid}-h"><span class="sx-idx" aria-hidden="true">{i:02d}</span>'
            f'<span class="sx-h2-t">{title}</span></h2>{body}</section>')


def _header(result: dict, file_label: str, kind: str) -> str:
    kv = []
    if file_label:
        kv.append(f'<span class="sx-kv"><span class="sx-kv-k">File</span><span class="sx-kv-v">{_t(file_label)}</span></span>')
    kv.append(f'<span class="sx-kv"><span class="sx-kv-k">Assay</span><span class="sx-kv-v">{_t(_ASSAY_TEXT.get(kind, kind))}</span></span>')
    kv.append('<span class="sx-kv"><span class="sx-kv-k">Network</span><span class="sx-kv-v">none: rendered locally</span></span>')
    return ('<header class="sx-top"><div class="sx-top-in">'
            f'<div class="sx-brand">{_ICON_HELIX}<span>GenomeLens</span><span class="sx-brand-sub">Supplement stack</span></div>'
            '<h1 class="sx-h1">Personalized Supplement Stack</h1>'
            f'<div class="sx-kvs">{"".join(kv)}</div>'
            '<button type="button" id="sx-theme" class="sx-theme" data-sx-js hidden aria-label="Change color theme">Theme: auto</button>'
            '</div></header>')


def _nav(items: list[tuple[str, str]]) -> str:
    links = "".join(f'<a href="#{sid}">{label}</a>' for sid, label in items if label)
    return f'<nav class="sx-nav" aria-label="Sections"><div class="sx-nav-in">{links}</div></nav>'


def _footer() -> str:
    return ('<footer class="sx-foot"><p><strong>Not medical advice.</strong> This page is generated on your computer from '
            'your own files and makes no network requests. Doses and timing are general adult ranges; each card states '
            'where its dose and its price come from, and individual response varies. Confirm a deficiency with laboratory '
            'tests before sustained supplementation, and discuss every supplement with a physician, especially if you take '
            'prescription medications. If you are pregnant, breastfeeding or under 18, do not self-supplement without '
            'clinical guidance.</p></footer>')


def render_dashboard_html(result: dict, file_label: str = "") -> str:
    """The standalone supplements.html page (full document)."""
    result = result if isinstance(result, dict) else {}
    kind = _kind(result)
    ok = result.get("status") == "ok"
    file_label = _s(file_label)
    nav: list[tuple[str, str]] = []
    secs: list[str] = []
    if not ok:
        main = ('<p class="sx-empty sx-empty-page">No supplement recommendations could be generated (insufficient genetic '
                'data).</p>')
    else:
        intel, istate = _intel(result)
        cards = _positive(result)
        live = istate == "ok"
        plan = [
            ("sx-overview", "Overview", lambda: _sec_overview(result, intel, istate, kind)),
            ("sx-safety", "Safety screen", lambda: _sec_safety(result)),
            ("sx-products", "Products", lambda: _sec_products(result)),
            ("sx-schedule", "Daily schedule", lambda: _sec_schedule(intel, cards) if live else ("", "")),
            ("sx-limits", "Upper limits", lambda: _sec_upper_limits(intel, cards) if live else ("", "")),
            ("sx-interactions", "Interactions", lambda: _sec_interactions(intel, cards) if live else ("", "")),
            ("sx-retest", "Retest plan", lambda: _sec_retest(intel, cards) if live else ("", "")),
            ("sx-econ", "Economics", lambda: _sec_economics(result)),
            ("sx-notes", "Genotype notes", lambda: _sec_notes(result)),
            ("sx-labs", "Lab checks", lambda: _sec_lab_status(result)),
            ("sx-genetic", "Genetic data", lambda: _sec_suggestions(result)),
            ("sx-evidence", "Evidence", lambda: _sec_evidence(result)),
            ("sx-gaps", "Gaps", lambda: _sec_gaps(result, kind)),
        ]
        i = 0
        for sid, title, fn in plan:
            label, body = _safe(title, fn)
            if not body:
                continue
            i += 1
            secs.append(_section(i, sid, _t(title) if sid != "sx-gaps" else label, body))
            nav.append((sid, label or _t(title)))
        main = "".join(secs)
    notes = _s(result.get("notes"))
    title = "Personalized Supplement Stack" + (f" — {file_label}" if file_label else "")
    return ("<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">"
            "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">"
            f"<meta http-equiv=\"Content-Security-Policy\" content=\"{_CSP}\">"
            "<meta name=\"referrer\" content=\"no-referrer\"><meta name=\"color-scheme\" content=\"light dark\">"
            f"<title>{_t(title)}</title><style>{_page_css()}</style></head><body>"
            '<a class="sx-skip" href="#sx-main">Skip to the dashboard</a>'
            + _header(result, file_label, kind)
            + (_nav(nav) if nav else "")
            + '<main class="sx-main" id="sx-main">'
            + (f'<p class="sx-intro">{_t(notes)}</p>' if notes else "")
            + main
            + _footer()
            + "</main>"
            + f"<script>{_JS}</script>"
            + "</body></html>")


def _safe_link(link) -> str:
    s = _s(link).strip() or "supplements.html"
    if re.match(r"^\s*(javascript|data|vbscript)\s*:", s, re.I):
        return "supplements.html"
    return s


def render_report_section(result: dict, link: str = "supplements.html") -> str:
    """A compact <section> for report.html: no <html>/<head>, no script, every CSS selector scoped under .sx-rs and every
    id prefixed sx-rs-. Colors follow the host page's custom properties (report.html: --bg2, --txt, ...) when present."""
    result = result if isinstance(result, dict) else {}
    href = _a(_safe_link(link))
    head = (f'<div class="sx-rs-head"><div class="sx-rs-titlewrap"><span class="sx-rs-kick" aria-hidden="true">Supplements</span>'
            f'<h2 class="sx-rs-title" id="sx-rs-h">Supplement stack</h2></div><a class="sx-rs-link" href="{href}">Open the full supplement dashboard '
            f'<span aria-hidden="true">&rarr;</span></a></div>')
    foot = (f'<p class="sx-rs-foot">Not medical advice. Confirm with laboratory tests and a physician; pregnant, '
            f'breastfeeding or under-18 readers should not self-supplement without clinical guidance. Every product\'s dose '
            f'basis, sources, schedule and interaction checks are on the <a href="{href}">full dashboard</a>.</p>')
    if result.get("status") != "ok":
        body = '<p class="sx-rs-empty">No supplement recommendations could be generated (insufficient genetic data).</p>'
        return (f'<section class="sx-rs" id="sx-rs-supplements" aria-labelledby="sx-rs-h"><style>{_SECTION_CSS}</style>'
                f'{head}{body}{foot}</section>')
    try:
        body = _report_body(result)
    except Exception as e:  # noqa: BLE001 - the main report must never lose its page to this section
        log.warning("supplement report section failed: %r", e)
        body = '<p class="sx-rs-empty">The supplement summary could not be rendered here; open the full dashboard.</p>'
    return (f'<section class="sx-rs" id="sx-rs-supplements" aria-labelledby="sx-rs-h"><style>{_SECTION_CSS}</style>'
            f'{head}{body}{foot}</section>')


def _report_body(result: dict) -> str:
    intel, istate = _intel(result)
    num = _numbers(result, intel)
    cards = num["cards"]
    pills = num["pills"]
    kpis = ('<div class="sx-rs-kpis">'
            f'<div class="sx-rs-kpi"><span class="sx-rs-kv sx-num">{_t(_num(num["n_items"]))}</span><span class="sx-rs-kl">products</span></div>'
            f'<div class="sx-rs-kpi"><span class="sx-rs-kv sx-num">{_t(_money(num["monthly"]))}</span><span class="sx-rs-kl">a month: '
            f'{_t(num["note"])}</span></div>'
            f'<div class="sx-rs-kpi"><span class="sx-rs-kv sx-num">{_t(_num(pills)) if pills is not None else "—"}</span>'
            f'<span class="sx-rs-kl">pills a day{"" if pills is not None else " (not computed)"}</span></div>'
            f'<div class="sx-rs-kpi"><span class="sx-rs-kv sx-num">{_t(_money(num["per_day"], cents=True)) if num["per_day"] is not None else "—"}</span>'
            f'<span class="sx-rs-kl">a day{" (monthly ÷ 30.4)" if num["per_day_derived"] else ""}</span></div></div>')
    bar, legend = _basis_bar(num["segments"], cls_prefix="sx-rs")
    alerts = []
    for tier in SAFETY_TIERS:
        for c in _tier_cards(result, tier):
            label, cls = _TIERS.get(tier, (_human(tier), "cau"))
            gene = _s(c.get("gene"))
            alerts.append(f'<li class="sx-rs-al sx-rs-al-{cls}"><span class="sx-rs-alt">{_t(label)}</span><b>{_t(c.get("name"))}</b>'
                          + (f' <span class="sx-rs-gene">{_t(gene)}</span>' if gene else "") + "</li>")
    safety = _d(result.get("safety"))
    genes = "".join(f'<span class="sx-rs-gp sx-st-{_state_view(_d(s))[1]}">'
                    f'<span class="sx-dot" aria-hidden="true"></span><b>{_t(g)}</b> {_t(_state_view(_d(s))[2])}</span>'
                    for g, s in safety.items()
                    if _s(_d(s).get("group")) != "treatable" or _s(_d(s).get("reading")) not in ("none", "refused", ""))
    n_treat = sum(1 for s in safety.values() if _s(_d(s).get("group")) == "treatable")
    if n_treat:
        n_read = sum(1 for s in safety.values() if _s(_d(s).get("group")) == "treatable" and _s(_d(s).get("reading")) in ("none", "carrier", "biallelic", "other_phenotype"))
        genes += f'<span class="sx-rs-note">{n_treat} vitamin-treatable condition genes: {n_read} read, {n_treat - n_read} not assessed or unresolved</span>'
    safety_html = ""
    if alerts or genes:
        safety_html = ('<div class="sx-rs-safety">'
                       + (f'<ul class="sx-rs-als">{"".join(alerts)}</ul>' if alerts else "")
                       + (f'<div class="sx-rs-genes"><span class="sx-rs-k">Whole-gene safety screen</span>{genes}'
                          '<span class="sx-rs-note">not assessed never means clear</span></div>' if genes else "")
                       + '</div>')
    rows = []
    for c in cards:
        tier = _s(c.get("tier"))
        slot = _s(c.get("timing_slot"))
        slot_label = _SLOTS.get(slot, (_human(slot),))[0] if slot else _s(c.get("timing"))
        bl, cb = _s(c.get("basis_label")), _s(c.get("cost_basis"))
        rows.append(
            f'<tr><th scope="row"><span class="sx-rs-pn">{_t(c.get("name"))}</span>'
            f'<span class="sx-rs-sub">{_t(_priority_word(tier, c))} · {_t(c.get("category"))}</span></th>'
            f'<td>{_t(c.get("dose")) or "—"}<span class="sx-rs-sub">{_t(slot_label)}</span>'
            + (f'<span class="sx-rs-sub">Dose basis: {_t(c.get("dose_basis_short"))}</span>' if _s(c.get("dose_basis_short")) else "")
            + f'</td>'
            f'<td>{_basis_badge(c)}{_grade_badge(c)}<span class="sx-rs-sub">{_t(bl) if bl else "basis label not stated"}</span>'
            + (f'<span class="sx-rs-sub"><b>{_t(c.get("baseline_offer_label"))}</b></span>' if _s(c.get("baseline_offer_label")) else "")
            + f'<span class="sx-rs-sub">Cost basis: {_t(cb) if cb else "not stated"}</span></td>'
            f'<td>{_lab_tag(c)}</td><td class="sx-rs-c sx-num">{_t(_money(c.get("monthly_cost_usd")))}</td></tr>')
    table = ('<p class="sx-rs-empty">No product is in this stack.</p>' if not rows else
             '<div class="sx-rs-scroll" role="region" aria-label="Products in the supplement stack" tabindex="0">'
             '<table class="sx-rs-tbl"><thead><tr><th scope="col">Product</th><th scope="col">Dose and timing</th>'
             '<th scope="col">Basis</th><th scope="col">Lab check</th><th scope="col">$/mo</th></tr></thead>'
             f'<tbody>{"".join(rows)}</tbody></table></div>')
    note = ("" if istate == "ok" else
            '<p class="sx-rs-note sx-rs-intel">Schedule, upper-limit and interaction checks were not produced for this run; '
            'their absence is not a finding.</p>')
    return kpis + f'<div class="sx-rs-basis">{bar}{legend}</div>' + safety_html + table + _report_econ(result) + note


def _report_econ(result: dict) -> str:
    """The test-first comparisons and decision counts for report.html, each with its basis; details on the dashboard."""
    ec = _d(result.get("economics"))
    if ec.get("status") != "ok":
        return ""
    items = []
    for r in (_d(x) for x in _l(ec.get("test_first"))):
        res = _d(r.get("result"))
        lab, _cls = _ECON_TIER.get(_s(r.get("tier")), ("Status not stated", "nm"))
        if res.get("cheaper"):
            txt = (f'{_CHEAPER.get(_s(res.get("cheaper")))}: blind {_money(res.get("blind_cost"), cents=True)} vs test first '
                   f'{_money(res.get("test_first_cost"), cents=True)} a year; break-even P(need) '
                   + _be_text(res.get("break_even_prevalence")))
        else:
            txt = _s(r.get("reason")) or "not calculated"
        items.append(f'<li><b>{_t(r.get("product"))}</b> ({_t(r.get("test"))}): {_t(txt)} <span class="sx-rs-sub">{_t(lab)}</span></li>')
    c = _d(ec.get("counts"))
    n_dec = len(_l(ec.get("decisions")))
    if not items and not n_dec:
        return ""
    return ('<div class="sx-rs-econ"><span class="sx-rs-k">Economics: cost comparisons, not health benefits</span>'
            + (f'<ul>{"".join(items)}</ul>' if items else "")
            + f'<p class="sx-rs-note">{_t(n_dec)} safety and interaction decision(s): {_t(c.get("evidence", 0))} evidence-tier, '
            f'{_t(c.get("research", 0))} research, {_t(c.get("not_calculated", 0))} not calculated (all rows). {_t(ec.get("not_summed"))} '
            'Every input and its basis is on the full dashboard.</p></div>')


# ── CSS / JS ────────────────────────────────────────────────────────────────────────────────────────────────────────

_CSP = ("default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; img-src data:; "
        "base-uri 'none'; form-action 'none'")

_LIGHT = {
    "bg": "#f2f5f9", "grid": "rgba(15,40,80,.055)", "surf": "#ffffff", "surf2": "#f6f8fb", "surf3": "#e9eef5",
    "ink": "#0e1726", "ink2": "#364357", "ink3": "#566377", "bd": "#d5dde8", "bd2": "#c1ccdb",
    "acc": "#0a5bc4", "on-acc": "#ffffff", "acc-soft": "rgba(10,91,196,.10)", "lab": "#08785a", "lab-soft": "rgba(8,120,90,.11)",
    "geno": "#6a3fc8", "geno-soft": "rgba(106,63,200,.11)", "unk": "#5f6b7a", "unk-soft": "rgba(95,107,122,.12)",
    "ess": "#17773a", "rec": "#8a5d00", "opt": "#556171", "avd": "#b42318", "avd-soft": "rgba(180,35,24,.075)",
    "cau": "#a14a07", "cau-soft": "rgba(161,74,7,.085)", "ind": "#1b5ea6", "ind-soft": "rgba(27,94,166,.085)",
    "ok": "#17773a", "ok-soft": "rgba(23,119,58,.10)", "near": "#a14a07", "over": "#b42318", "na": "#5f6b7a",
    "shadow": "0 1px 2px rgba(16,24,40,.06),0 6px 18px rgba(16,24,40,.05)", "glow": "0 0 0 transparent",
}
_DARK = {
    "bg": "#070b12", "grid": "rgba(120,170,255,.05)", "surf": "#0e1520", "surf2": "#121b29", "surf3": "#1a2536",
    "ink": "#e7eef8", "ink2": "#b8c4d4", "ink3": "#8e9bb0", "bd": "#223047", "bd2": "#2e4060",
    "acc": "#5aa9ff", "on-acc": "#06101f", "acc-soft": "rgba(90,169,255,.13)", "lab": "#35d0a0", "lab-soft": "rgba(53,208,160,.13)",
    "geno": "#b597ff", "geno-soft": "rgba(181,151,255,.14)", "unk": "#9aa6b6", "unk-soft": "rgba(154,166,182,.13)",
    "ess": "#43c463", "rec": "#e8b84a", "opt": "#9eabbb", "avd": "#ff6b6b", "avd-soft": "rgba(255,107,107,.09)",
    "cau": "#f3a352", "cau-soft": "rgba(243,163,82,.09)", "ind": "#6cb6ff", "ind-soft": "rgba(108,182,255,.09)",
    "ok": "#43c463", "ok-soft": "rgba(67,196,99,.11)", "near": "#f3a352", "over": "#ff6b6b", "na": "#9aa6b6",
    "shadow": "0 0 0 1px rgba(90,169,255,.04),0 10px 28px rgba(0,0,0,.38)", "glow": "0 0 22px rgba(90,169,255,.16)",
}


def _tokens(t: dict, scheme: str) -> str:
    return f"color-scheme:{scheme};" + "".join(f"--sx-{k}:{v};" for k, v in t.items())


_CSS_RULES = r"""
*,*::before,*::after{box-sizing:border-box}
[hidden]{display:none!important}
html{-webkit-text-size-adjust:100%;text-size-adjust:100%;scroll-behavior:smooth;scroll-padding-top:62px}
body{margin:0;background:var(--sx-bg);color:var(--sx-ink);font:15.5px/1.55 var(--sx-sans);-webkit-font-smoothing:antialiased;overflow-wrap:break-word}
.sx-num,.sx-mono-c,code,.sp-snps{font-family:var(--sx-mono);font-variant-numeric:tabular-nums}
code{font-size:.88em;background:var(--sx-surf3);padding:1px 5px;border-radius:5px}
a{color:var(--sx-acc)}
a:focus-visible,button:focus-visible,select:focus-visible,input:focus-visible,[tabindex]:focus-visible{outline:2px solid var(--sx-acc);outline-offset:2px;border-radius:6px}
.sx-skip{position:absolute;left:-9999px;top:0}
.sx-skip:focus{left:12px;top:12px;z-index:50;background:var(--sx-surf);color:var(--sx-ink);padding:8px 12px;border-radius:8px;box-shadow:var(--sx-shadow)}
.sx-vh{position:absolute!important;width:1px;height:1px;overflow:hidden;clip:rect(0 0 0 0);clip-path:inset(50%);white-space:nowrap}
.sx-ic{width:1em;height:1em;flex:none;vertical-align:-.14em}
.sx-dim{color:var(--sx-ink3)}
.sx-missing{color:var(--sx-ink3);font-style:italic}
.sx-k{display:block;font:600 11px/1.3 var(--sx-mono);letter-spacing:.09em;text-transform:uppercase;color:var(--sx-ink3);margin:0 0 6px}

/* header */
.sx-top{position:relative;overflow:hidden;border-bottom:1px solid var(--sx-bd);
 background:linear-gradient(var(--sx-grid) 1px,transparent 1px) 0 0/28px 28px,linear-gradient(90deg,var(--sx-grid) 1px,transparent 1px) 0 0/28px 28px,radial-gradient(900px 340px at 88% -20%,var(--sx-acc-soft),transparent 62%),radial-gradient(700px 300px at 0% 120%,var(--sx-geno-soft),transparent 60%),var(--sx-surf)}
.sx-top::after{content:"";position:absolute;left:0;right:0;bottom:0;height:2px;background:linear-gradient(90deg,transparent,var(--sx-acc) 25%,var(--sx-geno) 55%,var(--sx-lab) 80%,transparent);opacity:.75}
.sx-top-in{max-width:1180px;margin:0 auto;padding:22px 20px 20px;position:relative}
.sx-brand{display:flex;align-items:center;gap:8px;font:600 12px/1 var(--sx-mono);letter-spacing:.16em;text-transform:uppercase;color:var(--sx-ink2)}
.sx-ic-brand{width:20px;height:20px;color:var(--sx-acc)}
.sx-brand-sub{color:var(--sx-ink3);font-weight:500;padding-left:8px;border-left:1px solid var(--sx-bd2)}
.sx-h1{font-size:clamp(23px,4.2vw,32px);line-height:1.15;letter-spacing:-.02em;margin:12px 0 12px;font-weight:750}
.sx-kvs{display:flex;flex-wrap:wrap;gap:8px}
.sx-kv{display:inline-flex;align-items:stretch;border:1px solid var(--sx-bd);border-radius:7px;overflow:hidden;font:12px/1.2 var(--sx-mono);background:var(--sx-surf2);max-width:100%}
.sx-kv-k{padding:5px 8px;background:var(--sx-surf3);color:var(--sx-ink3);text-transform:uppercase;letter-spacing:.08em;font-weight:600}
.sx-kv-v{padding:5px 9px;color:var(--sx-ink);overflow-wrap:anywhere}
.sx-theme{position:absolute;top:20px;right:20px;font:600 12px/1 var(--sx-mono);color:var(--sx-ink2);background:var(--sx-surf2);border:1px solid var(--sx-bd);border-radius:999px;padding:7px 12px;cursor:pointer}
.sx-theme:hover{border-color:var(--sx-acc);color:var(--sx-acc)}

/* nav */
.sx-nav{position:sticky;top:0;z-index:20;background:var(--sx-surf);background:color-mix(in srgb,var(--sx-surf) 88%,transparent);-webkit-backdrop-filter:saturate(1.4) blur(10px);backdrop-filter:saturate(1.4) blur(10px);border-bottom:1px solid var(--sx-bd)}
.sx-nav-in{max-width:1180px;margin:0 auto;padding:0 14px;display:flex;gap:2px;overflow-x:auto;scrollbar-width:thin}
.sx-nav a{flex:none;padding:12px 10px;font:600 12.5px/1 var(--sx-sans);color:var(--sx-ink2);text-decoration:none;border-bottom:2px solid transparent;white-space:nowrap}
.sx-nav a:hover{color:var(--sx-acc)}
.sx-nav a[aria-current="true"]{color:var(--sx-acc);border-bottom-color:var(--sx-acc)}

/* main and sections */
.sx-main{max-width:1180px;margin:0 auto;padding:0 20px 40px}
.sx-intro{color:var(--sx-ink2);font-size:14.5px;margin:20px 0 6px;max-width:92ch}
.sx-sec{margin:30px 0 0}
.sx-h2{display:flex;align-items:center;gap:12px;font-size:19px;letter-spacing:-.01em;margin:0 0 14px;padding:0 0 10px;border-bottom:1px solid var(--sx-bd)}
.sx-idx{font:600 12px/1 var(--sx-mono);color:var(--sx-acc);background:var(--sx-acc-soft);border:1px solid color-mix(in srgb,var(--sx-acc) 30%,transparent);border-radius:6px;padding:5px 7px;letter-spacing:.06em}
.sx-h3{font-size:15.5px;margin:22px 0 8px;display:flex;align-items:center;gap:8px}
.sx-h3::before{content:"";width:8px;height:8px;border-radius:2px;background:var(--sx-acc);flex:none}
.sx-h3-ess::before{background:var(--sx-ess)}.sx-h3-rec::before{background:var(--sx-rec)}.sx-h3-opt::before{background:var(--sx-opt)}
.sx-h3-avd::before{background:var(--sx-avd)}.sx-h3-cau::before{background:var(--sx-cau)}.sx-h3-ind::before{background:var(--sx-ind)}
.sx-lede{color:var(--sx-ink2);font-size:14px;margin:0 0 12px;max-width:100ch}
.sx-empty{color:var(--sx-ink2);background:var(--sx-surf);border:1px dashed var(--sx-bd2);border-radius:10px;padding:14px 16px}
.sx-empty-page{margin-top:24px}
.sx-unavail{color:var(--sx-cau);background:var(--sx-cau-soft);border:1px solid var(--sx-bd);border-radius:10px;padding:10px 14px;font-size:14px}
.sx-list{margin:0;padding-left:20px}.sx-list li{margin:4px 0}

/* badges and tags */
.sx-badges{display:flex;flex-wrap:wrap;gap:6px;margin:8px 0 10px;align-items:center}
.sx-badge,.sx-tag{display:inline-flex;align-items:center;gap:5px;font:600 11.5px/1.25 var(--sx-sans);padding:3px 8px;border-radius:999px;border:1px solid var(--sx-bd);background:var(--sx-surf2);color:var(--sx-ink2);max-width:100%}
.sx-tag{font-weight:500;border-style:dashed}
.sx-sw{width:9px;height:9px;border-radius:3px;display:inline-block;flex:none}
.sx-sw-lab{background:var(--sx-lab)}.sx-sw-geno{background:var(--sx-geno)}.sx-sw-unk{background:var(--sx-unk)}
.sx-tb-ess{color:var(--sx-ess);border-color:color-mix(in srgb,var(--sx-ess) 45%,transparent);background:color-mix(in srgb,var(--sx-ess) 9%,transparent)}
.sx-tb-rec{color:var(--sx-rec);border-color:color-mix(in srgb,var(--sx-rec) 45%,transparent);background:color-mix(in srgb,var(--sx-rec) 9%,transparent)}
.sx-tb-opt{color:var(--sx-opt);border-color:color-mix(in srgb,var(--sx-opt) 45%,transparent)}
.sx-tb-avd{color:var(--sx-avd);border-color:color-mix(in srgb,var(--sx-avd) 45%,transparent);background:var(--sx-avd-soft)}
.sx-tb-cau{color:var(--sx-cau);border-color:color-mix(in srgb,var(--sx-cau) 45%,transparent);background:var(--sx-cau-soft)}
.sx-tb-ind{color:var(--sx-ind);border-color:color-mix(in srgb,var(--sx-ind) 45%,transparent);background:var(--sx-ind-soft)}
.sx-tb-inf{color:var(--sx-ink2)}
.sx-bb-lab{color:var(--sx-lab);border-color:color-mix(in srgb,var(--sx-lab) 45%,transparent);background:var(--sx-lab-soft)}
.sx-bb-geno{color:var(--sx-geno);border-color:color-mix(in srgb,var(--sx-geno) 45%,transparent);background:var(--sx-geno-soft)}
.sx-bb-unk{color:var(--sx-unk);background:var(--sx-unk-soft)}
.sx-eb-lab{color:var(--sx-lab)}.sx-eb-geno{color:var(--sx-geno)}.sx-eb-none{color:var(--sx-ink3)}.sx-eb-avd{color:var(--sx-avd)}
.sx-eb-guide{color:var(--sx-ind)}.sx-eb-case{color:var(--sx-cau)}.sx-eb-trial{color:var(--sx-ess)}
.sx-lt-nm{color:var(--sx-ink2)}.sx-lt-low{color:var(--sx-cau);border-color:color-mix(in srgb,var(--sx-cau) 50%,transparent)}
.sx-lt-ok{color:var(--sx-ok);border-color:color-mix(in srgb,var(--sx-ok) 50%,transparent)}
.sx-lt-high{color:var(--sx-avd);border-color:color-mix(in srgb,var(--sx-avd) 50%,transparent)}
.sx-lt-nt{color:var(--sx-ink3)}
.sx-slot{color:var(--sx-acc);border-color:color-mix(in srgb,var(--sx-acc) 40%,transparent)}
.sx-gene{font-family:var(--sx-mono);color:var(--sx-ink)}
.sx-cat{font-size:12.5px;color:var(--sx-ink3);font-weight:500}

/* product cards */
.sx-grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(100%,350px),1fr));gap:14px}
.sx-card{position:relative;background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:14px;padding:16px 16px 14px;box-shadow:var(--sx-shadow);min-width:0}
.sx-card::before{content:"";position:absolute;left:-1px;top:14px;bottom:14px;width:3px;border-radius:0 3px 3px 0;background:var(--sx-opt)}
.sx-card.sp-essential::before{background:var(--sx-ess)}.sx-card.sp-recommended::before{background:var(--sx-rec)}
.sx-card[data-basis="genotype_association"]{background:linear-gradient(180deg,var(--sx-geno-soft),transparent 64px),var(--sx-surf)}
.sx-card[data-basis="measured_lab"]{background:linear-gradient(180deg,var(--sx-lab-soft),transparent 64px),var(--sx-surf)}
.sx-card:hover{box-shadow:var(--sx-shadow),var(--sx-glow);border-color:var(--sx-bd2)}
.sx-card-h{display:flex;justify-content:space-between;gap:12px;align-items:flex-start}
.sx-card-t{min-width:0}
.sx-card .sp-name{margin:0;font-size:16px;line-height:1.3;letter-spacing:-.01em}
.sx-cost{text-align:right;flex:none;white-space:nowrap}
.sx-cost-v{font-size:19px;font-weight:700;color:var(--sx-ink)}
.sx-cost-u{font-size:12px;color:var(--sx-ink3);margin-left:1px}
.sx-facts,.sx-labels{display:grid;grid-template-columns:minmax(76px,max-content) 1fr;gap:4px 12px;margin:0 0 10px;font-size:13.5px}
.sx-facts>div,.sx-labels>div{display:contents}
.sx-facts dt,.sx-labels dt{font:600 11px/1.6 var(--sx-mono);text-transform:uppercase;letter-spacing:.07em;color:var(--sx-ink3);padding-top:1px}
.sx-facts dd,.sx-labels dd{margin:0;color:var(--sx-ink);min-width:0}
.sx-labels{padding:9px 10px;border-radius:10px;background:var(--sx-surf2);border:1px solid var(--sx-bd);font-size:13px}
.sx-labels dd{color:var(--sx-ink2)}
.sx-lbl-basis dd{color:var(--sx-ink);font-weight:600}
.sx-nuts{display:flex;flex-wrap:wrap;gap:6px 10px;align-items:baseline;margin:0 0 10px;font-size:13px}
.sx-nuts .sx-k{margin:0;width:100%}
.sx-nut{background:var(--sx-surf3);border-radius:6px;padding:2px 8px}
.sx-nut-n{color:var(--sx-ink2)}
.sx-warn{display:flex;gap:8px;align-items:flex-start;font-size:13px;color:var(--sx-cau);background:var(--sx-cau-soft);border-radius:9px;padding:8px 10px;margin:0 0 10px}
.sx-warn .sx-ic{margin-top:2px}
.sx-reason{font-size:13.5px;color:var(--sx-ink2);margin:0 0 8px}
.sp-snps{font-size:12px;color:var(--sx-ink3);margin:0 0 6px;overflow-wrap:anywhere}
.sx-src{font-size:12px;color:var(--sx-ink3);margin:0 0 6px;overflow-wrap:anywhere}
.sx-econ-in{margin:6px 0 0;padding-left:18px;font-size:12.5px}
.sx-econ-in li{margin:0 0 6px}
.sx-econ-d summary{cursor:pointer;font-size:12.5px;color:var(--sx-acc);margin-top:4px}
.sp-ev{font-size:12px;color:var(--sx-ink3);margin:6px 0 0}
.sx-gp{font-size:13px;margin:0 0 8px;color:var(--sx-ink2)}
.sx-dosecalc{font-size:13px;margin:0 0 10px;padding:8px 10px;border-radius:10px;border:1px dashed var(--sx-bd);color:var(--sx-ink2)}
.sx-dosecalc ul{margin:4px 0 0;padding-left:18px}
.sx-dosecalc li{margin:2px 0}
.sx-compact .sx-prod .sx-long{display:none}

/* alert cards (avoid / caution / indicated) */
.sx-alerts{display:grid;gap:12px}
.sx-alert{display:flex;gap:14px;background:var(--sx-surf);border:1px solid var(--sx-bd);border-left:5px solid var(--sx-cau);border-radius:12px;padding:14px 16px;box-shadow:var(--sx-shadow)}
.sx-al-avd{border-left-color:var(--sx-avd);background:linear-gradient(90deg,var(--sx-avd-soft),transparent 55%),var(--sx-surf)}
.sx-al-cau{border-left-color:var(--sx-cau);background:linear-gradient(90deg,var(--sx-cau-soft),transparent 55%),var(--sx-surf)}
.sx-al-ind{border-left-color:var(--sx-ind);background:linear-gradient(90deg,var(--sx-ind-soft),transparent 55%),var(--sx-surf)}
.sx-al-ic{font-size:22px;line-height:1;color:var(--sx-cau);padding-top:2px}
.sx-al-avd .sx-al-ic{color:var(--sx-avd)}.sx-al-ind .sx-al-ic{color:var(--sx-ind)}
.sx-al-b{min-width:0;flex:1}
.sx-alert .sp-name{margin:0;font-size:16px}
.sx-alert .sp-reason{font-size:14px;color:var(--sx-ink2);margin:0 0 8px}
.sx-alert .sp-meta{font-size:13px;color:var(--sx-ink2);margin:0 0 6px}
.sx-blocks{display:flex;flex-wrap:wrap;gap:6px;align-items:center;margin:12px 0}
.sx-blocks .sx-k{margin:0 6px 0 0}

/* notes and gaps */
.sx-grid-notes,.sx-grid-gaps{grid-template-columns:repeat(auto-fill,minmax(min(100%,420px),1fr))}
.sx-note,.sx-gap{background:var(--sx-surf);border:1px solid var(--sx-bd);border-left:4px solid var(--sx-bd2);border-radius:12px;padding:12px 14px;min-width:0}
.sx-note .sp-name,.sx-gap .sp-name{margin:0;font-size:14.5px}
.sx-note .sp-reason,.sx-gap .sp-reason{font-size:13.5px;color:var(--sx-ink2);margin:6px 0}
.sx-gap{background:var(--sx-surf2);color:var(--sx-ink2);font-style:italic}
.sx-bwnote{font-size:13.5px;color:var(--sx-ink2);background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:10px;padding:10px 12px;margin:10px 0}

/* tables */
.sx-scroll{position:relative;overflow-x:auto;border:1px solid var(--sx-bd);border-radius:12px;background:var(--sx-surf);max-width:100%}
.sx-tbl{border-collapse:collapse;width:100%;font-size:13.5px;margin:0}
.sx-tbl th,.sx-tbl td{text-align:left;vertical-align:top;padding:9px 12px;border-bottom:1px solid var(--sx-bd)}
.sx-tbl thead th{font:600 11px/1.3 var(--sx-mono);letter-spacing:.07em;text-transform:uppercase;color:var(--sx-ink3);background:var(--sx-surf2);white-space:nowrap}
.sx-tbl tbody tr:last-child>*{border-bottom:0}
.sx-tbl tbody th{font-weight:600}
.sx-tbl td{color:var(--sx-ink2)}
.sx-mono-c{font-size:12px;overflow-wrap:anywhere}
.sx-gene-c{font-family:var(--sx-mono);white-space:nowrap}
.sx-state{display:inline-flex;align-items:center;gap:7px;font-weight:600;white-space:nowrap}
.sx-dot{width:9px;height:9px;border-radius:50%;background:currentColor;box-shadow:0 0 0 3px color-mix(in srgb,currentColor 22%,transparent)}
.sx-st-avd{color:var(--sx-avd)}.sx-st-cau{color:var(--sx-cau)}.sx-st-ok{color:var(--sx-ok)}.sx-st-na{color:var(--sx-na)}.sx-st-ind{color:var(--sx-ind)}
.sx-cond{font-weight:400;font-size:12px;margin-top:2px}

/* legend */
.sx-legend{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,280px),1fr));gap:14px;background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:14px;padding:14px 16px;margin:0 0 14px;font-size:13px;color:var(--sx-ink2)}
.sx-legend ul{list-style:none;margin:0;padding:0}
.sx-legend li{margin:0 0 8px}
.sx-legend .sx-badge{margin-right:4px}
.sx-tags{display:flex;flex-wrap:wrap;gap:6px;margin:0 0 8px}
.sx-legend p{margin:0}

/* filters */
.sx-filters{display:flex;flex-wrap:wrap;gap:10px 18px;align-items:flex-end;background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:14px;padding:12px 14px;margin:0 0 6px;position:sticky;top:44px;z-index:10;box-shadow:var(--sx-shadow)}
.sx-fg{display:flex;flex-wrap:wrap;gap:6px;align-items:center}
.sx-fl{font:600 11px/1 var(--sx-mono);letter-spacing:.08em;text-transform:uppercase;color:var(--sx-ink3);margin-right:2px}
.sx-fbtn{font:600 12.5px/1 var(--sx-sans);color:var(--sx-ink2);background:var(--sx-surf2);border:1px solid var(--sx-bd);border-radius:999px;padding:7px 11px;cursor:pointer;min-height:32px}
.sx-fbtn:hover{border-color:var(--sx-acc);color:var(--sx-acc)}
.sx-fbtn[aria-pressed="true"]{background:var(--sx-acc);border-color:var(--sx-acc);color:var(--sx-on-acc)}
.sx-ghost{background:transparent}
.sx-fsel,.sx-fq{font:14px/1.2 var(--sx-sans);color:var(--sx-ink);background:var(--sx-surf2);border:1px solid var(--sx-bd);border-radius:9px;padding:7px 10px;min-height:34px;max-width:100%}
.sx-fq{width:220px}
.sx-fcount{font:12px/1 var(--sx-mono);color:var(--sx-ink3);margin-left:auto;align-self:center}
.sx-group[hidden],.sx-prod[hidden]{display:none}

/* overview */
.sx-console{display:flex;flex-wrap:wrap;gap:6px 18px;font:12px/1.5 var(--sx-mono);color:var(--sx-ink2);background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:10px;padding:9px 12px;margin:0 0 14px}
.sx-con-g{display:inline-flex;flex-wrap:wrap;gap:0 6px;align-items:baseline}
.sx-con-k{color:var(--sx-acc);font-weight:700;letter-spacing:.1em;text-transform:uppercase;margin-right:4px}
.sx-con-k::after{content:" \25B8"}
.sx-kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,190px),1fr));gap:12px;margin:0 0 14px}
.sx-kpi{position:relative;background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:14px;padding:14px 16px 13px;box-shadow:var(--sx-shadow);overflow:hidden;min-width:0}
.sx-kpi::before{content:"";position:absolute;inset:0 0 auto 0;height:2px;background:linear-gradient(90deg,var(--sx-acc),transparent)}
.sx-kpi-l{font:600 11px/1.2 var(--sx-mono);letter-spacing:.1em;text-transform:uppercase;color:var(--sx-ink3)}
.sx-kpi-v{font-size:34px;line-height:1.1;font-weight:700;letter-spacing:-.02em;margin:6px 0 4px;color:var(--sx-ink)}
.sx-kpi-s{font-size:12.5px;color:var(--sx-ink3);line-height:1.4}
.sx-hero{display:grid;grid-template-columns:minmax(0,1.35fr) minmax(0,1fr);gap:12px;margin:0 0 12px}
.sx-panel{background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:14px;padding:14px 16px;box-shadow:var(--sx-shadow);min-width:0}
.sx-bar{height:22px;border-radius:7px;background:var(--sx-surf3);overflow:hidden;margin:4px 0 10px;box-shadow:inset 0 0 0 1px var(--sx-bd)}
.sx-bar-in{display:flex;height:100%;transform-origin:left center;animation:sx-grow .9s cubic-bezier(.2,.8,.2,1) both}
.sx-seg{height:100%;min-width:3px}
.sx-seg-lab{background:linear-gradient(90deg,var(--sx-lab),color-mix(in srgb,var(--sx-lab) 70%,#fff))}
.sx-seg-geno{background:linear-gradient(90deg,var(--sx-geno),color-mix(in srgb,var(--sx-geno) 70%,#fff))}
.sx-seg-unk{background:var(--sx-unk)}
.sx-seg+.sx-seg{box-shadow:inset 2px 0 0 var(--sx-surf)}
.sx-bar-empty{display:flex;align-items:center;justify-content:center;height:auto;min-height:22px;padding:2px 8px}
.sx-bar-none{font-size:12px;color:var(--sx-ink3)}
.sx-legend-l{list-style:none;margin:0;padding:0;display:grid;gap:5px;font-size:13.5px;color:var(--sx-ink2)}
.sx-legend-l b{color:var(--sx-ink)}
.sx-basis-n{font-size:12.5px;margin:10px 0 0}
.sx-tiles{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:8px}
.sx-tile{border:1px solid var(--sx-bd);border-radius:10px;padding:8px 10px;background:var(--sx-surf2)}
.sx-tile-v{font-size:24px;font-weight:700;line-height:1.1}
.sx-tile-l{font-size:12px;color:var(--sx-ink3)}
.sx-tile-avd .sx-tile-v{color:var(--sx-avd)}.sx-tile-cau .sx-tile-v{color:var(--sx-cau)}.sx-tile-ind .sx-tile-v{color:var(--sx-ind)}
.sx-k-gap{margin-top:12px}
.sx-gpills{display:flex;flex-wrap:wrap;gap:6px}
.sx-gpill{display:inline-flex;align-items:center;gap:6px;font-size:12px;border:1px solid var(--sx-bd);border-radius:999px;padding:3px 9px;background:var(--sx-surf2)}
.sx-gpill b{font-family:var(--sx-mono);color:var(--sx-ink)}
.sx-gpill .sx-dot{width:7px;height:7px}
.sx-counters{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,140px),1fr));gap:8px;margin:0 0 6px}
.sx-ctr{display:flex;align-items:baseline;gap:8px;background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:10px;padding:8px 12px}
.sx-ctr-v{font-size:20px;font-weight:700}
.sx-ctr-l{font-size:12.5px;color:var(--sx-ink3)}
.sx-ctr-ess .sx-ctr-v{color:var(--sx-ess)}.sx-ctr-rec .sx-ctr-v{color:var(--sx-rec)}.sx-ctr-opt .sx-ctr-v{color:var(--sx-opt)}
.sx-ctr-gap .sx-ctr-v,.sx-ctr-inf .sx-ctr-v{color:var(--sx-ink3)}
.sx-intel-off{margin:10px 0 0}
@keyframes sx-grow{from{transform:scaleX(0)}to{transform:scaleX(1)}}

/* schedule */
.sx-strip{margin:4px 0 18px;padding:26px 0 0}
.sx-strip-track{position:relative;height:30px;border-radius:9px;border:1px solid var(--sx-bd);
 background:linear-gradient(90deg,color-mix(in srgb,var(--sx-acc) 16%,var(--sx-surf2)),color-mix(in srgb,var(--sx-rec) 14%,var(--sx-surf2)) 40%,color-mix(in srgb,var(--sx-cau) 12%,var(--sx-surf2)) 70%,color-mix(in srgb,var(--sx-geno) 18%,var(--sx-surf2)))}
.sx-zone{position:absolute;top:0;bottom:0;border-left:1px dashed var(--sx-bd2)}
.sx-zone:first-child{border-left:0}
.sx-zone-l{position:absolute;top:-22px;left:6px;font:600 11px/1 var(--sx-mono);letter-spacing:.06em;text-transform:uppercase;color:var(--sx-ink3);white-space:nowrap}
.sx-strip-m{position:absolute;top:50%;width:22px;height:22px;margin:-11px 0 0 -11px;border-radius:50%;background:var(--sx-acc);box-shadow:0 0 0 3px var(--sx-surf),0 0 14px color-mix(in srgb,var(--sx-acc) 55%,transparent);display:flex;align-items:center;justify-content:center}
.sx-strip-n{font-size:11px;font-weight:700;color:#fff}
.sx-strip-c{display:none;position:absolute;top:50%;width:22px;height:22px;margin:-11px 0 0 -11px;border-radius:50%;background:var(--sx-acc);box-shadow:0 0 0 3px var(--sx-surf),0 0 14px color-mix(in srgb,var(--sx-acc) 55%,transparent);align-items:center;justify-content:center}
.sx-ticks{position:relative;height:16px;margin-top:4px}
.sx-tick{position:absolute;transform:translateX(-50%);font-size:11px;color:var(--sx-ink3)}
.sx-tl{list-style:none;margin:0 0 12px;padding:0}
.sx-tl-row{display:grid;grid-template-columns:62px 22px minmax(0,1fr);gap:0 10px}
.sx-tl-time{font-size:15px;font-weight:700;color:var(--sx-acc);padding-top:12px;text-align:right}
.sx-tl-rail{position:relative}
.sx-tl-rail::before{content:"";position:absolute;left:50%;top:0;bottom:0;width:2px;margin-left:-1px;background:var(--sx-bd2)}
.sx-tl-row:first-child .sx-tl-rail::before{top:16px}
.sx-tl-row:last-child .sx-tl-rail::before{bottom:calc(100% - 16px)}
.sx-tl-node{position:absolute;left:50%;top:13px;width:12px;height:12px;margin-left:-6px;border-radius:50%;background:var(--sx-surf);border:3px solid var(--sx-acc);box-shadow:0 0 10px color-mix(in srgb,var(--sx-acc) 45%,transparent)}
.sx-tl-body{background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:12px;padding:10px 14px;margin:0 0 10px;min-width:0}
.sx-tl-slot{font-weight:700;font-size:14.5px;margin:0 0 4px}
.sx-tl-items{margin:0;padding-left:18px;font-size:14px}
.sx-tl-items li{margin:2px 0}
.sx-tl-in{display:block;font-size:12.5px;color:var(--sx-ink3)}
.sx-tl-note,.sx-tl-foot{font-size:12.5px;color:var(--sx-ink3);margin:6px 0 0}
.sx-copy{display:flex;flex-wrap:wrap;gap:10px;align-items:center;margin:0 0 6px}
.sx-seps,.sx-nixs,.sx-dxs,.sx-pgxs{list-style:none;margin:0;padding:0;display:grid;gap:8px}
.sx-seps li,.sx-nixs li,.sx-pgxs li{display:flex;flex-wrap:wrap;gap:6px 10px;align-items:flex-start;background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:10px;padding:9px 12px;font-size:14px}
.sx-sep-h{flex:none;font-weight:700;color:var(--sx-acc);background:var(--sx-acc-soft);border-radius:7px;padding:2px 8px;font-size:13px}
.sx-ix-arrow{color:var(--sx-ink3);font-weight:700}
.sx-kind{flex:none;color:var(--sx-acc)}
.sx-sep-t .sx-src,.sx-nixs .sx-src,.sx-pgxs .sx-src,.sx-dx-b .sx-src{display:block;margin:2px 0 0}

/* upper limits */
.sx-uls{display:grid;gap:10px}
.sx-ul{background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:12px;padding:10px 14px 9px}
.sx-ul-h{display:flex;flex-wrap:wrap;gap:4px 12px;align-items:baseline;margin:0 0 7px}
.sx-ul-n{font-weight:700;font-size:14.5px}
.sx-ul-v{font-size:13px;color:var(--sx-ink2)}
.sx-ul-st{margin-left:auto}
.sx-ul-track{position:relative;height:12px;border-radius:999px;background:var(--sx-surf3);box-shadow:inset 0 0 0 1px var(--sx-bd);overflow:visible}
.sx-ul-fill{position:absolute;left:0;top:0;bottom:0;border-radius:999px;background:var(--sx-ok);transform-origin:left center;animation:sx-grow 1s cubic-bezier(.2,.8,.2,1) both}
.sx-ul-band{position:absolute;top:-3px;bottom:-3px;border-radius:999px;background:color-mix(in srgb,var(--sx-ink3) 22%,transparent)}
.sx-ul-mark{position:absolute;top:-6px;bottom:-6px;width:2px;margin-left:-1px;background:var(--sx-ink)}
.sx-ul-mark-l{position:absolute;top:-15px;left:50%;transform:translateX(-50%);font-size:10px;font-weight:700;color:var(--sx-ink2)}
.sx-ul-near .sx-ul-fill{background:var(--sx-near)}.sx-ul-over .sx-ul-fill{background:var(--sx-over)}.sx-ul-noul .sx-ul-fill{background:var(--sx-unk)}
.sx-ul-ok .sx-ul-st,.sx-ul-ok-b{color:var(--sx-ok);border-color:color-mix(in srgb,var(--sx-ok) 45%,transparent)}
.sx-ul-near .sx-ul-st,.sx-ul-near-b{color:var(--sx-near);border-color:color-mix(in srgb,var(--sx-near) 45%,transparent);background:var(--sx-cau-soft)}
.sx-ul-over .sx-ul-st,.sx-ul-over-b{color:var(--sx-over);border-color:color-mix(in srgb,var(--sx-over) 45%,transparent);background:var(--sx-avd-soft)}
.sx-ul-over{border-color:color-mix(in srgb,var(--sx-over) 45%,var(--sx-bd))}
.sx-ul-na .sx-ul-fill{background:repeating-linear-gradient(135deg,var(--sx-unk) 0 5px,transparent 5px 9px)}
.sx-ul-na{border-style:dashed}
.sx-ul-na .sx-ul-st,.sx-ul-na-b{color:var(--sx-ink2);border-style:dashed}
.sx-ul-noul .sx-ul-st{color:var(--sx-ink3)}
.sx-ul-unc{color:var(--sx-cau)}
.sx-ul-ref{background:transparent;border-left:2px dashed var(--sx-ink3);width:0;margin-left:-1px}
.sx-ul-ref .sx-ul-mark-l{color:var(--sx-ink3)}
.sx-ul-f{display:flex;flex-wrap:wrap;gap:2px 14px;font-size:12.5px;color:var(--sx-ink3);margin:8px 0 0}
.sx-ul-legend,.sx-mx-legend{display:flex;flex-wrap:wrap;gap:6px 8px;align-items:center;font-size:12.5px;margin:0 0 10px}
.sx-fn{font-size:12.5px;color:var(--sx-ink3);margin:10px 0 0;padding-left:22px;overflow-wrap:anywhere}

/* interactions */
.sx-callout{background:linear-gradient(90deg,var(--sx-avd-soft),transparent 70%),var(--sx-surf);border:1px solid var(--sx-bd);border-left:5px solid var(--sx-avd);border-radius:12px;padding:4px 16px 14px;margin:0 0 6px}
.sx-drugs{display:flex;flex-wrap:wrap;gap:6px;margin:0 0 10px}
.sx-dx{display:flex;flex-wrap:wrap;gap:6px 10px;align-items:flex-start;font-size:14px;background:var(--sx-surf);border:1px solid var(--sx-bd);border-radius:10px;padding:9px 12px}
.sx-dx-b{min-width:0;flex:1 1 220px}
.sx-dx-t{display:block;color:var(--sx-ink2);font-size:13.5px;margin-top:2px}
.sx-sevb{flex:none}
.sx-badge.sx-sev-avoid,.sx-dx.sx-sev-avoid .sx-sevb{color:var(--sx-avd);border-color:color-mix(in srgb,var(--sx-avd) 50%,transparent);background:var(--sx-avd-soft)}
.sx-badge.sx-sev-high,.sx-dx.sx-sev-high .sx-sevb{color:var(--sx-avd);border-color:color-mix(in srgb,var(--sx-avd) 50%,transparent);background:var(--sx-avd-soft)}
.sx-badge.sx-sev-caution,.sx-dx.sx-sev-caution .sx-sevb{color:var(--sx-cau);border-color:color-mix(in srgb,var(--sx-cau) 50%,transparent);background:var(--sx-cau-soft)}
.sx-badge.sx-sev-mod,.sx-dx.sx-sev-mod .sx-sevb{color:var(--sx-cau);border-color:color-mix(in srgb,var(--sx-cau) 50%,transparent);background:var(--sx-cau-soft)}
.sx-badge.sx-sev-separate,.sx-dx.sx-sev-separate .sx-sevb{color:var(--sx-ind);border-color:color-mix(in srgb,var(--sx-ind) 50%,transparent);background:var(--sx-ind-soft)}
.sx-badge.sx-sev-low,.sx-dx.sx-sev-low .sx-sevb{color:var(--sx-ind);border-color:color-mix(in srgb,var(--sx-ind) 50%,transparent);background:var(--sx-ind-soft)}
.sx-badge.sx-sev-monitor,.sx-dx.sx-sev-monitor .sx-sevb{color:var(--sx-ok);border-color:color-mix(in srgb,var(--sx-ok) 50%,transparent);background:var(--sx-ok-soft)}
.sx-badge.sx-sev-unk,.sx-dx.sx-sev-unk .sx-sevb{color:var(--sx-ink3)}
.sx-sevdef{display:inline-flex;align-items:center;gap:5px;margin-right:10px}
.sx-mx-wrap{margin:0 0 12px}
.sx-mx{border-collapse:separate;border-spacing:0;font-size:13px;min-width:100%}
.sx-mx th,.sx-mx td{border-bottom:1px solid var(--sx-bd);border-right:1px solid var(--sx-bd);padding:8px 10px;text-align:center;vertical-align:middle}
.sx-mx thead th{background:var(--sx-surf2);font:600 12px/1.3 var(--sx-sans);letter-spacing:0;text-transform:none;color:var(--sx-ink2);min-width:96px;vertical-align:bottom}
.sx-mx .sx-mx-p{position:sticky;left:0;z-index:1;text-align:left;background:var(--sx-surf);font:600 13px/1.3 var(--sx-sans);color:var(--sx-ink);text-transform:none;letter-spacing:0;min-width:150px;max-width:220px}
.sx-mx thead .sx-mx-p{background:var(--sx-surf2);z-index:2}
.sx-mx-cl{display:inline-block;max-width:150px}
.sx-mx-you{display:block;margin-top:4px;font:600 10.5px/1.3 var(--sx-sans);letter-spacing:0;text-transform:none;color:var(--sx-avd)}
.sx-mx-x.sx-sev-avoid{background:color-mix(in srgb,var(--sx-avd) 20%,var(--sx-surf));color:var(--sx-avd);font-weight:700}
.sx-mx-x.sx-sev-high{background:color-mix(in srgb,var(--sx-avd) 18%,var(--sx-surf));color:var(--sx-avd);font-weight:700}
.sx-mx-x.sx-sev-caution{background:color-mix(in srgb,var(--sx-cau) 16%,var(--sx-surf));color:var(--sx-cau);font-weight:700}
.sx-mx-x.sx-sev-mod{background:color-mix(in srgb,var(--sx-cau) 15%,var(--sx-surf));color:var(--sx-cau);font-weight:700}
.sx-mx-x.sx-sev-separate{background:color-mix(in srgb,var(--sx-ind) 12%,var(--sx-surf));color:var(--sx-ind);font-weight:700}
.sx-mx-x.sx-sev-low{background:color-mix(in srgb,var(--sx-ind) 11%,var(--sx-surf));color:var(--sx-ind);font-weight:700}
.sx-mx-x.sx-sev-monitor{background:color-mix(in srgb,var(--sx-ok) 11%,var(--sx-surf));color:var(--sx-ok);font-weight:700}
.sx-mx-x.sx-sev-unk{background:var(--sx-surf2);color:var(--sx-ink3)}
.sx-mx-0{background:repeating-linear-gradient(135deg,transparent 0 6px,color-mix(in srgb,var(--sx-bd) 45%,transparent) 6px 7px)}
.sx-mx-hit{box-shadow:inset 0 0 0 3px var(--sx-avd)}
.sx-mx-hitcol{color:var(--sx-avd)!important;box-shadow:inset 0 -3px 0 var(--sx-avd)}
.sx-pgx-b,.sx-sep-t{min-width:0;flex:1 1 220px}
.sx-num-c{font-family:var(--sx-mono);font-size:12.5px;white-space:nowrap}
.sx-sep-ok{color:var(--sx-ok);border-color:color-mix(in srgb,var(--sx-ok) 45%,transparent)}
.sx-sep-no{color:var(--sx-cau);border-color:color-mix(in srgb,var(--sx-cau) 45%,transparent);background:var(--sx-cau-soft)}
.sx-medb{color:var(--sx-avd);border-color:color-mix(in srgb,var(--sx-avd) 45%,transparent)}
.sx-tl-med b{color:var(--sx-avd)}
.sx-drug{font-size:12.5px}
.sx-drug-cls{font-size:12.5px;margin:0 0 10px}
.sx-intel-notes{margin:12px 0 0}
.sx-intel-notes ul{margin:0;padding-left:18px;font-size:13.5px;color:var(--sx-ink2)}
.sx-intel-notes li{margin:3px 0}
.sx-unmatched{display:flex;flex-wrap:wrap;gap:6px 8px;align-items:center;font-size:13.5px;background:var(--sx-cau-soft);border:1px dashed color-mix(in srgb,var(--sx-cau) 55%,transparent);border-radius:10px;padding:9px 12px;margin:0 0 10px;color:var(--sx-ink2)}

/* footer */
.sx-foot{margin:40px 0 0;padding:16px 18px;border:1px solid var(--sx-bd);border-left:4px solid var(--sx-acc);border-radius:12px;background:var(--sx-surf);color:var(--sx-ink2);font-size:13.5px}
.sx-foot p{margin:0}

@media (max-width:720px){
 .sx-top-in{padding:18px 16px 16px}
 .sx-theme{position:static;margin-top:12px}
 .sx-main{padding:0 16px 32px}
 .sx-filters{position:static}
 .sx-fq{width:100%}
 .sx-fg-q{flex:1 1 100%}
 .sx-fcount{margin-left:0}
 .sx-alert{flex-direction:column;gap:6px}
 .sx-facts,.sx-labels{grid-template-columns:1fr;gap:0 0}
 .sx-facts dd,.sx-labels dd{margin-bottom:6px}
 .sx-hero{grid-template-columns:minmax(0,1fr)}
 .sx-kpi-v{font-size:28px}
 .sx-tl-row{grid-template-columns:50px 18px minmax(0,1fr);gap:0 6px}
 .sx-tl-time{font-size:13.5px}
 .sx-zone-l{font-size:9.5px;left:3px;letter-spacing:.02em}
 .sx-ul-st{margin-left:0}
 .sx-strip-m{display:none}
 .sx-strip-c{display:flex}
 .sx-stack thead{position:absolute;width:1px;height:1px;overflow:hidden;clip:rect(0 0 0 0);clip-path:inset(50%)}
 .sx-stack,.sx-stack tbody,.sx-stack tr,.sx-stack th,.sx-stack td{display:block;width:100%}
 .sx-stack tbody tr{padding:10px 12px;border-bottom:1px solid var(--sx-bd)}
 .sx-stack tbody tr:last-child{border-bottom:0}
 .sx-stack th,.sx-stack td{border:0!important;padding:2px 0!important}
 .sx-stack td[data-label]::before{content:attr(data-label);display:block;font:600 10.5px/1.5 var(--sx-mono);letter-spacing:.07em;text-transform:uppercase;color:var(--sx-ink3);margin-top:6px}
 .sx-stack td[data-label=""]::before{display:none}
 .sx-stack tbody th{font-size:14.5px}
 .sx-state{white-space:normal}
}
@media (max-width:420px){.sx-zone-l{display:none}.sx-strip{padding-top:4px}.sx-kpis{grid-template-columns:repeat(2,minmax(0,1fr))}.sx-kpi-v{font-size:24px}}
@media (prefers-reduced-motion:reduce){html{scroll-behavior:auto}*{animation:none!important;transition:none!important}}
"""

_PRINT_CSS = r"""
@media print{
 body{background:#fff;color:#000;font-size:10.5pt}
 .sx-nav,.sx-filters,.sx-theme,.sx-skip,[data-sx-js],.sx-copy{display:none!important}
 .sx-group[hidden],.sx-prod[hidden]{display:block!important}
 .sx-compact .sx-prod .sx-long{display:block!important}
 .sx-top{background:#fff}
 .sx-top::after{display:none}
 .sx-card,.sx-alert,.sx-note,.sx-gap,.sx-ul,.sx-tl-row,tr{break-inside:avoid}
 .sx-h2,.sx-h3{break-after:avoid}
 .sx-scroll{overflow:visible;border:0}
 .sx-card,.sx-alert,.sx-legend,.sx-scroll{box-shadow:none}
 a{color:#000}
}
"""


def _page_css() -> str:
    fonts = ('--sx-sans:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Helvetica Neue",Arial,sans-serif;'
             '--sx-mono:ui-monospace,"SF Mono",SFMono-Regular,Menlo,Consolas,"Liberation Mono",monospace;')
    light, dark = _tokens(_LIGHT, "light"), _tokens(_DARK, "dark")
    return (":root{" + fonts + light + "}"
            "@media (prefers-color-scheme: dark){:root:not([data-theme=\"light\"]){" + dark + "}}"
            ":root[data-theme=\"dark\"]{" + dark + "}"
            + _CSS_RULES + _PRINT_CSS
            + "@media print{:root,:root:not([data-theme=\"light\"]),:root[data-theme=\"dark\"]{" + light + "}}")


#: the embedded section's CSS: every selector starts with .sx-rs; colors read the host page's custom properties first
_SECTION_CSS = r"""
.sx-rs{--sxr-bg:var(--bg2,#f6f8fa);--sxr-card:var(--bg,#ffffff);--sxr-soft:var(--bg3,#eaeef2);--sxr-bd:var(--bdr,#d0d7de);--sxr-ink:var(--txt,#1f2328);--sxr-mut:var(--muted,#57606a);--sxr-acc:var(--acc,#0969da);--sxr-lab:var(--grn,#1a7f37);--sxr-geno:var(--pur,#8250df);--sxr-avd:var(--red,#cf222e);--sxr-cau:var(--ora,#9a6700);--sxr-ind:var(--blu,#0550ae);--sxr-mono:var(--mono,ui-monospace,"SF Mono",Menlo,Consolas,monospace);
 display:block;background:var(--sxr-bg);color:var(--sxr-ink);border:1px solid var(--sxr-bd);border-radius:12px;padding:20px 22px;margin:0 0 36px;font-size:14.5px;line-height:1.55;position:relative;overflow:hidden}
@media (prefers-color-scheme: dark){.sx-rs{--sxr-bg:var(--bg2,#161b22);--sxr-card:var(--bg,#0d1117);--sxr-soft:var(--bg3,#21262d);--sxr-bd:var(--bdr,#30363d);--sxr-ink:var(--txt,#e6edf3);--sxr-mut:var(--muted,#8b949e);--sxr-acc:var(--acc,#58a6ff);--sxr-lab:var(--grn,#3fb950);--sxr-geno:var(--pur,#bc8cff);--sxr-avd:var(--red,#f85149);--sxr-cau:var(--ora,#d29922);--sxr-ind:var(--blu,#58a6ff)}}
.sx-rs::before{content:"";position:absolute;left:0;right:0;top:0;height:2px;background:linear-gradient(90deg,var(--sxr-acc),var(--sxr-geno),var(--sxr-lab));opacity:.8}
.sx-rs *,.sx-rs *::before,.sx-rs *::after{box-sizing:border-box}
.sx-rs .sx-rs-head{display:flex;flex-wrap:wrap;justify-content:space-between;align-items:baseline;gap:6px 16px;margin:0 0 14px}
.sx-rs .sx-rs-titlewrap{display:flex;flex-direction:column;gap:2px}
.sx-rs h2.sx-rs-title{font-size:20px;line-height:1.25;margin:0;padding:0;border:0;color:var(--sxr-ink)}
.sx-rs .sx-rs-kick{font:600 11px/1 var(--sxr-mono);letter-spacing:.14em;text-transform:uppercase;color:var(--sxr-acc)}
.sx-rs a{color:var(--sxr-acc)}
.sx-rs .sx-rs-link{font-weight:600;font-size:13.5px;text-decoration:none;border:1px solid var(--sxr-bd);border-radius:999px;padding:6px 12px;background:var(--sxr-card)}
.sx-rs .sx-rs-link:hover{border-color:var(--sxr-acc)}
.sx-rs .sx-rs-link:focus-visible,.sx-rs .sx-rs-scroll:focus-visible{outline:2px solid var(--sxr-acc);outline-offset:2px}
.sx-rs .sx-num{font-family:var(--sxr-mono);font-variant-numeric:tabular-nums}
.sx-rs .sx-rs-kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,150px),1fr));gap:10px;margin:0 0 14px}
.sx-rs .sx-rs-kpi{background:var(--sxr-card);border:1px solid var(--sxr-bd);border-radius:10px;padding:10px 12px;display:flex;flex-direction:column;gap:2px;min-width:0}
.sx-rs .sx-rs-kv{font-size:24px;font-weight:700;line-height:1.15;color:var(--sxr-ink)}
.sx-rs .sx-rs-kl{font-size:12px;color:var(--sxr-mut);line-height:1.35}
.sx-rs .sx-rs-basis{margin:0 0 14px}
.sx-rs .sx-rs-bar{height:16px;border-radius:6px;background:var(--sxr-soft);overflow:hidden;margin:0 0 8px}
.sx-rs .sx-rs-bar-in{display:flex;height:100%}
.sx-rs .sx-rs-seg{height:100%;min-width:3px}
.sx-rs .sx-rs-seg-lab{background:var(--sxr-lab)}.sx-rs .sx-rs-seg-geno{background:var(--sxr-geno)}.sx-rs .sx-rs-seg-unk{background:var(--sxr-mut)}
.sx-rs .sx-rs-bar-empty{display:flex;align-items:center;justify-content:center;height:auto;padding:2px 8px}
.sx-rs .sx-rs-bar-none{font-size:12px;color:var(--sxr-mut)}
.sx-rs .sx-rs-legend-l{list-style:none;margin:0;padding:0;display:flex;flex-wrap:wrap;gap:4px 18px;font-size:13px;color:var(--sxr-mut)}
.sx-rs .sx-rs-legend-l b{color:var(--sxr-ink)}
.sx-rs .sx-sw{display:inline-block;width:9px;height:9px;border-radius:3px;margin-right:5px;vertical-align:0}
.sx-rs .sx-rs-sw-lab,.sx-rs .sx-sw-lab{background:var(--sxr-lab)}.sx-rs .sx-rs-sw-geno,.sx-rs .sx-sw-geno{background:var(--sxr-geno)}.sx-rs .sx-sw-unk{background:var(--sxr-mut)}
.sx-rs .sx-vh{position:absolute;width:1px;height:1px;overflow:hidden;clip:rect(0 0 0 0);white-space:nowrap}
.sx-rs .sx-rs-safety{display:grid;gap:8px;margin:0 0 14px}
.sx-rs .sx-rs-als{list-style:none;margin:0;padding:0;display:grid;gap:6px}
.sx-rs .sx-rs-al{display:flex;flex-wrap:wrap;gap:4px 10px;align-items:baseline;background:var(--sxr-card);border:1px solid var(--sxr-bd);border-left:4px solid var(--sxr-cau);border-radius:8px;padding:7px 10px}
.sx-rs .sx-rs-al-avd{border-left-color:var(--sxr-avd)}.sx-rs .sx-rs-al-ind{border-left-color:var(--sxr-ind)}
.sx-rs .sx-rs-alt{font:600 11px/1.4 var(--sxr-mono);letter-spacing:.08em;text-transform:uppercase;color:var(--sxr-cau)}
.sx-rs .sx-rs-al-avd .sx-rs-alt{color:var(--sxr-avd)}.sx-rs .sx-rs-al-ind .sx-rs-alt{color:var(--sxr-ind)}
.sx-rs .sx-rs-gene{font-family:var(--sxr-mono);font-size:12px;color:var(--sxr-mut)}
.sx-rs .sx-rs-genes{display:flex;flex-wrap:wrap;gap:6px;align-items:center}
.sx-rs .sx-rs-k{font:600 11px/1 var(--sxr-mono);letter-spacing:.08em;text-transform:uppercase;color:var(--sxr-mut);margin-right:4px}
.sx-rs .sx-rs-econ{margin:14px 0 0}
.sx-rs .sx-rs-econ ul{margin:6px 0;padding-left:18px;font-size:13px}
.sx-rs .sx-rs-gp{display:inline-flex;align-items:center;gap:5px;font-size:12px;border:1px solid var(--sxr-bd);border-radius:999px;padding:2px 9px;background:var(--sxr-card)}
.sx-rs .sx-rs-gp b{font-family:var(--sxr-mono)}
.sx-rs .sx-dot{width:7px;height:7px;border-radius:50%;background:currentColor;display:inline-block}
.sx-rs .sx-st-ind{color:var(--sxr-ind)}.sx-rs .sx-st-avd{color:var(--sxr-avd)}.sx-rs .sx-st-cau{color:var(--sxr-cau)}.sx-rs .sx-st-ok{color:var(--sxr-lab)}.sx-rs .sx-st-na{color:var(--sxr-mut)}
.sx-rs .sx-rs-note{font-size:12px;color:var(--sxr-mut)}
.sx-rs .sx-rs-scroll{position:relative;overflow-x:auto;border:1px solid var(--sxr-bd);border-radius:10px;background:var(--sxr-card);max-width:100%}
.sx-rs table.sx-rs-tbl{border-collapse:collapse;width:100%;font-size:13px;margin:0}
.sx-rs .sx-rs-tbl th,.sx-rs .sx-rs-tbl td{text-align:left;vertical-align:top;padding:8px 10px;border-bottom:1px solid var(--sxr-bd);color:var(--sxr-ink)}
.sx-rs .sx-rs-tbl thead th{font:600 11px/1.3 var(--sxr-mono);letter-spacing:.06em;text-transform:uppercase;color:var(--sxr-mut);background:var(--sxr-bg);white-space:nowrap}
.sx-rs .sx-rs-tbl tbody tr:last-child>*{border-bottom:0}
.sx-rs .sx-rs-pn{font-weight:600;display:block}
.sx-rs .sx-rs-sub{display:block;font-size:12px;color:var(--sxr-mut);font-weight:400;margin-top:2px}
.sx-rs .sx-rs-c{text-align:right;white-space:nowrap;font-weight:700}
.sx-rs .sx-badge,.sx-rs .sx-tag{display:inline-flex;align-items:center;gap:4px;font-size:11.5px;font-weight:600;line-height:1.3;padding:2px 8px;border-radius:999px;border:1px solid var(--sxr-bd);background:var(--sxr-bg);color:var(--sxr-mut);white-space:nowrap}
.sx-rs .sx-tag{border-style:dashed;font-weight:500;white-space:normal}
.sx-rs .sx-bb-lab{color:var(--sxr-lab)}.sx-rs .sx-bb-geno{color:var(--sxr-geno)}
.sx-rs .sx-lt-low{color:var(--sxr-cau)}.sx-rs .sx-lt-ok{color:var(--sxr-lab)}.sx-rs .sx-lt-high{color:var(--sxr-avd)}
.sx-rs .sx-ic{width:1em;height:1em;vertical-align:-.14em}
.sx-rs .sx-rs-empty{color:var(--sxr-mut);margin:0 0 12px}
.sx-rs .sx-rs-foot{font-size:12px;color:var(--sxr-mut);margin:14px 0 0}
.sx-rs .sx-rs-intel{margin:10px 0 0}
@media (max-width:600px){.sx-rs{padding:16px 14px}.sx-rs .sx-rs-kv{font-size:20px}}
@media print{.sx-rs{background:#fff;color:#000;border-color:#bbb}.sx-rs .sx-rs-scroll{overflow:visible}.sx-rs .sx-rs-tbl tr{break-inside:avoid}}
"""

_JS = r"""
(function () {
  "use strict";
  var d = document, root = d.documentElement;
  function one(s) { return d.querySelector(s); }
  function all(s) { return Array.prototype.slice.call(d.querySelectorAll(s)); }
  try {
    root.classList.add("sx-js");
    all("[data-sx-js]").forEach(function (el) { el.hidden = false; });

    var tb = one("#sx-theme"), KEY = "genomelens.supplements.theme";
    function setTheme(t) {
      if (t === "light" || t === "dark") { root.setAttribute("data-theme", t); } else { root.removeAttribute("data-theme"); }
      if (tb) { tb.textContent = "Theme: " + (t || "auto"); }
    }
    var saved = null;
    try { saved = window.localStorage.getItem(KEY); } catch (e) { saved = null; }
    setTheme(saved);
    if (tb) {
      tb.addEventListener("click", function () {
        var cur = root.getAttribute("data-theme");
        var sysDark = !!(window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches);
        var order = sysDark ? [null, "light", "dark"] : [null, "dark", "light"];
        var next = order[(order.indexOf(cur) + 1) % order.length];
        setTheme(next);
        try { if (next) { window.localStorage.setItem(KEY, next); } else { window.localStorage.removeItem(KEY); } } catch (e) {}
      });
    }

    var cards = all(".sx-prod"), state = { tier: "all", basis: "all" };
    var cat = one("#sx-f-cat"), q = one("#sx-f-q"), out = one("#sx-f-count");
    function apply() {
      var needle = q ? q.value.trim().toLowerCase() : "", c = cat ? cat.value : "all", shown = 0;
      cards.forEach(function (el) {
        var ok = (state.tier === "all" || el.getAttribute("data-tier") === state.tier) &&
                 (state.basis === "all" || el.getAttribute("data-basis") === state.basis) &&
                 (c === "all" || el.getAttribute("data-category") === c) &&
                 (!needle || (el.getAttribute("data-search") || "").indexOf(needle) !== -1);
        el.hidden = !ok;
        if (ok) { shown += 1; }
      });
      all(".sx-group").forEach(function (g) { g.hidden = !g.querySelector(".sx-prod:not([hidden])"); });
      if (out) { out.textContent = "Showing " + shown + " of " + cards.length + " products"; }
      var none = one("#sx-f-none");
      if (none) { none.hidden = shown !== 0; }
    }
    all(".sx-fbtn[data-f]").forEach(function (b) {
      b.addEventListener("click", function () {
        var f = b.getAttribute("data-f");
        state[f] = b.getAttribute("data-v");
        all(".sx-fbtn[data-f]").forEach(function (o) {
          if (o.getAttribute("data-f") === f) { o.setAttribute("aria-pressed", o === b ? "true" : "false"); }
        });
        apply();
      });
    });
    if (cat) { cat.addEventListener("change", apply); }
    if (q) { q.addEventListener("input", apply); }
    var reset = one("#sx-f-reset");
    if (reset) {
      reset.addEventListener("click", function () {
        state.tier = "all"; state.basis = "all";
        if (cat) { cat.value = "all"; }
        if (q) { q.value = ""; }
        all(".sx-fbtn[data-f]").forEach(function (o) {
          o.setAttribute("aria-pressed", o.getAttribute("data-v") === "all" ? "true" : "false");
        });
        apply();
      });
    }
    if (cards.length) { apply(); }

    var cp = one("#sx-compact");
    if (cp) {
      cp.addEventListener("click", function () {
        var on = cp.getAttribute("aria-pressed") !== "true";
        cp.setAttribute("aria-pressed", on ? "true" : "false");
        root.classList.toggle("sx-compact", on);
      });
    }

    var cb = one("#sx-copy"), src = one("#sx-copy-src"), msg = one("#sx-copy-msg");
    function said(t) {
      if (!msg) { return; }
      msg.textContent = t;
      window.setTimeout(function () { msg.textContent = ""; }, 3000);
    }
    function fallbackCopy(text) {
      var ta = d.createElement("textarea"), ok = false;
      ta.value = text; ta.setAttribute("readonly", "");
      ta.style.position = "fixed"; ta.style.top = "0"; ta.style.opacity = "0";
      d.body.appendChild(ta); ta.select();
      try { ok = d.execCommand("copy"); } catch (e) { ok = false; }
      d.body.removeChild(ta);
      said(ok ? "Schedule copied" : "Copy is blocked here: select the schedule text instead");
    }
    if (cb && src) {
      cb.addEventListener("click", function () {
        var text = src.textContent || "";
        if (navigator.clipboard && window.isSecureContext) {
          navigator.clipboard.writeText(text).then(function () { said("Schedule copied"); }, function () { fallbackCopy(text); });
        } else { fallbackCopy(text); }
      });
    }

    var links = all(".sx-nav a");
    if ("IntersectionObserver" in window && links.length) {
      var byId = {};
      links.forEach(function (a) { byId[(a.getAttribute("href") || "").slice(1)] = a; });
      var io = new IntersectionObserver(function (entries) {
        entries.forEach(function (e) {
          if (!e.isIntersecting) { return; }
          links.forEach(function (a) { a.removeAttribute("aria-current"); });
          var a = byId[e.target.id];
          if (a) { a.setAttribute("aria-current", "true"); }
        });
      }, { rootMargin: "-40% 0px -55% 0px" });
      Object.keys(byId).forEach(function (id) { var s = d.getElementById(id); if (s) { io.observe(s); } });
    }
  } catch (err) {
    /* enhancement only: the page is complete without the script */
  }
})();
"""
