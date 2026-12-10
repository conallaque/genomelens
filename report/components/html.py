# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Small HTML helpers the report sections share: escaping, badges, table headers, Markdown, notes.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

import logging

from core.ai_warning import warning_html as ai_warning_html
from report.components.shared import (
    re,
)

logger = logging.getLogger(__name__)


def _local_inference_sentence(model) -> str:
    """WHERE INFERENCE RAN, FROM THE VERIFIED RECORD (closure pass, 2026-09-28):
    the sentence was printed for every AI run, cloud runs included. It is
    stated only when the local-model gate verifies the model's weights."""
    try:
        from core.local_model_gate import enforce_local
        v = enforce_local(model)
        return ("running on this machine (local Ollama daemon, weights digest "
                + v["digest"][:12] + "); no genetic data was sent to any external server. ")
    except Exception as exc:
        logger.warning("verifying that model %r ran on this machine failed (%s: %s); "
                       "the report makes no claim that inference stayed local", model, type(exc).__name__, exc)
        return ("whose local execution could not be verified by the local-model gate; this "
                "report makes no claim that inference stayed on this machine. ")

def _draw_band(lo_ent, hi_ent, lo_v, hi_v, fmt, names, unranged, *, lead="between"):
    """The draws' 5th to 95th percentiles, in words (review 2026-09-28).

    A range is stated as a range; a registered range that the display
    rounding would print as one figure is printed at cents (never "X and X");
    only rows with NO registered range at this age are "held at their point"
    -- keyed on the payload's own `unranged_rows`, never on two formatted
    figures happening to agree."""
    from report import econ_anchor as _ea2
    lo_v, hi_v = float(lo_v), float(hi_v)
    if fmt(lo_v) != fmt(hi_v):
        return (f"{lead} {_ea2.anchor(lo_ent, fmt(lo_v))} and "
                f"{_ea2.anchor(hi_ent, fmt(hi_v))} (5th to 95th percentile of the draws)")
    names = [n for n in names or ()]
    if names and all(n in set(unranged or ()) for n in names):
        return (f"at {_ea2.anchor(lo_ent, fmt(lo_v))}: no uncertainty range is "
                "registered for its rows at this age, so the draws hold it at its point")
    # a value that rounds to zero cents prints "$0.00", never "$-0.00" (a negative-zero float; final audit)
    c2 = lambda v: ("$0.00" if abs(v) < 0.005 else f"-${abs(v):,.2f}" if v < 0 else f"${v:,.2f}")
    if c2(lo_v) == c2(hi_v):
        return (f"at {_ea2.anchor(lo_ent, c2(lo_v))}: the draws' 5th and 95th "
                "percentiles agree to the cent (a registered range, narrower than a cent here)")
    return (f"{lead} {_ea2.anchor(lo_ent, c2(lo_v))} and {_ea2.anchor(hi_ent, c2(hi_v))} "
            "(5th to 95th percentile of the draws; a registered range narrower than "
            "the rounding)")


def _never_false_zero(v, places=0):
    """A non-zero amount that `places` decimals would print as zero, printed
    with its digits (never "$0" or "$0.00" for a non-zero value); else None."""
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    if f and round(abs(f), places) == 0:
        from core.format import nonzero_small
        return nonzero_small(f)
    return None


def md_to_html(text: str) -> str:
    """Convert minimal markdown to HTML for embedding in the report."""
    # Code spans
    text = re.sub(r"`(.+?)`", r"<code>\1</code>", text)
    # Bold
    text = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", text)
    # Italic
    text = re.sub(r"\*(.+?)\*", r"<em>\1</em>", text)
    # H4 headers (## or ###)
    text = re.sub(
        r"^#{1,4}\s+(.+)$", r"<h4>\1</h4>", text, flags=re.MULTILINE
    )
    # Numbered list items
    text = re.sub(
        r"^\d+\.\s+(.+)$", r"<li>\1</li>", text, flags=re.MULTILINE
    )
    # Bullet list items
    text = re.sub(
        r"^[•\-\*]\s+(.+)$", r"<li>\1</li>", text, flags=re.MULTILINE
    )
    # Wrap consecutive <li> groups in <ul>
    text = re.sub(r"((<li>.*?</li>\n?)+)", r"<ul>\1</ul>", text, flags=re.DOTALL)
    # Paragraphs: lines that aren't already HTML
    lines = text.split("\n")
    out = []
    for line in lines:
        stripped = line.strip()
        if not stripped:
            continue
        if stripped.startswith("<"):
            out.append(stripped)
        else:
            out.append(f"<p>{stripped}</p>")
    return "\n".join(out)


def _cat_id(cat: str) -> str:
    """Slugify a category name to match the id used on its <details> section.

    A slug that is also a section's anchor ("Detoxification" is the category and `#detoxification` the detox section) takes a suffix, so a
    page never holds one id twice (external review, 2026-11-24, P2: `id="detoxification"` was on a <details> and on a <section>)."""
    slug = (
        cat.lower()
        .replace(" ", "-")
        .replace("/", "-")
        .replace("'", "")
        .replace("&", "")
        .replace(".", "")
    )
    # the anchors the report's own sections carry (a lazy import: assemble imports this module)
    from report.assemble import _SECTION_LINKS
    return f"{slug}-category" if f"#{slug}" in {a for a, _ in _SECTION_LINKS.values()} else slug


def _patch_ai_section_in_html(
    html: str, cat_id: str, new_inner_html: str
) -> tuple[str, bool]:
    """Replace the AI Interpretation content for a single category section in
    an existing report. Returns (new_html, success). If the category's section
    doesn't yet contain an ai-section block (e.g. the original run crashed
    before any AI text was rendered), a new one is appended inside the
    <details> block.
    """
    details_re = re.compile(
        r'(<details\b[^>]*\bid="' + re.escape(cat_id) + r'"[^>]*>)'
        r'(.*?)'
        r'(</details>)',
        re.DOTALL,
    )
    m = details_re.search(html)
    if not m:
        return html, False

    opening, body, closing = m.group(1), m.group(2), m.group(3)
    ai_re = re.compile(
        r'(<div class="ai-content">)(.*?)(</div>)',
        re.DOTALL,
    )
    if ai_re.search(body):
        new_body = ai_re.sub(
            lambda mm: mm.group(1) + new_inner_html + mm.group(3),
            body,
            count=1,
        )
    else:
        new_body = body + (
            '<div class="ai-section">'
            f'{ai_warning_html()}'
            '<div class="ai-title">AI Interpretation</div>'
            f'<div class="ai-content">{new_inner_html}</div>'
            '</div>'
        )

    return html[:m.start()] + opening + new_body + closing + html[m.end():], True


def significance_badge(sig: str) -> str:
    classes = {
        "high": "badge-high",
        "moderate": "badge-moderate",
        "low": "badge-low",
    }
    cls = classes.get(sig, "badge-low")
    return f'<span class="badge {cls}">{sig.capitalize()}</span>'


def risk_indicator(copies: int | None) -> str:
    # NONE IS NOT TWO COPIES. `risk_copies` is None where the locus could not
    # be counted from an allele string -- an insertion or deletion. Falling
    # through to the final return rendered that as "2 copies", which is the
    # most dangerous possible reading of "we could not assess this".
    if copies is None:
        return '<span class="risk-unassessed">— not assessable</span>'   # not the green of a measured zero (E-181)
    if copies == 0:
        return '<span class="risk-none">● 0 copies</span>'
    if copies == 1:
        return '<span class="risk-one">▲ 1 copy</span>'
    return '<span class="risk-two">▲▲ 2 copies</span>'


def _completeness(mt: dict) -> str:
    """The assessment-completeness sentence (2026-09-26): a quantified
    subtotal beside unquantified pathways is labeled INCOMPLETE, never left
    to read as "this genome has no further value"."""
    a = (mt or {}).get("assessment") or {}
    if a.get("state") != "INCOMPLETE_ASSESSMENT":
        return ""
    # EACH UNQUANTIFIED COUNT CARRIES THE CALCULATED VALUE OF ITS ROWS (project, 2026-12-02), labeled and in no total
    from report.calculated_total import assessment_html
    return (' <strong style="color:#8a4b00">' + (assessment_html(mt) or _esc(a.get("sentence") or ""))
            + '</strong>')


def evidence_zero(mt: dict | None) -> str | None:
    """What an evidence-supported value of exactly zero is, in the report's terms (external review, 2026-11-24).

    None when the value is not exactly zero (or is not summed); "not_established" when it is the sum of no row, so nothing was valued
    and no page may print it as $0; "measured" when evidence-supported rows exist and each is valued at zero by a trial's measured
    null or a guideline's no change in care. The kind is the modeled total's own record (`coverage.evidence_zero_kind`,
    `econ.totals.modeled_total.evidence_zero_kind`); a payload from before it kept only the counts, which say the same."""
    mt = mt or {}
    v = mt.get("evidence_supported_value", mt.get("nmb_on_sourced_parameters_only"))
    if v is None or abs(float(v)) > 1e-9:
        return None
    cov = mt.get("coverage") or {}
    kind = cov.get("evidence_zero_kind")
    if kind is None:
        n = cov.get("n_evidence_rows")
        if n is None:
            n = sum(int(cov.get(k) or 0) for k in ("n_positive_fully_sourced", "n_null", "n_negative"))
        kind = "INSUFFICIENT_EVIDENCE" if not n else "TRUE_MODELED_ZERO"
    return "not_established" if kind == "INSUFFICIENT_EVIDENCE" else "measured"


def zero_note(mt: dict | None) -> str:
    """The sentence that says which kind of zero the evidence-supported value is; "" when it is not zero."""
    kind = evidence_zero(mt)
    cov = (mt or {}).get("coverage") or {}
    if kind == "not_established":
        return ("No finding has every material input sourced, so there is no evidence-supported value to state. "
                "This is not $0: nothing was valued.")
    if kind == "measured":
        n = int(cov.get("n_null") or cov.get("n_evidence_rows") or 0)
        return (f"A measured zero: {n} finding{'s' if n != 1 else ''} valued at zero, because a trial measured no effect or a "
                'guideline leaves care unchanged (listed under "Priced at zero, and why").')
    return ""


def _th(n) -> str:
    """The ordinal suffix of a percentile as printed (rounded): 1st, 2nd, 3rd, 11th, 23rd (final audit: a 3rd percentile printed "3th")."""
    from core.text_format import ordinal_suffix
    try:
        return ordinal_suffix(format(float(n), ".0f"))
    except (TypeError, ValueError):
        return "th"


def _allele(x, keep: int = 12) -> str:
    """An allele for a variant table: a long indel allele is shortened for display, with its full length stated (final audit visual gate:
    a 98-base insertion in an unbreakable cell made Chrome shrink every page of HG003/HG004 to 5 pt). The full allele stays in the JSON."""
    x = str(x or "")
    return x if len(x) <= keep + 3 else f"{x[:keep]}… ({len(x)} bp)"


def _esc(s: str) -> str:
    """Minimal HTML escape for safety in injected strings."""
    if s is None:
        return ""
    return (str(s)
            .replace("&", "&amp;")
            .replace("<", "&lt;")
            .replace(">", "&gt;"))


_CONF_LABELS = {
    "high": "High confidence",
    "moderate": "Moderate confidence",
    "low": "Low confidence",
    "none": "Indeterminate",
    "n/a": "Not applicable",
}


def _confidence_badge(confidence: str | None, note: str = "") -> str:
    """Render a consistent confidence pill (+ optional explanatory note) used
    across every score section. Returns '' when no confidence is supplied."""
    if not confidence:
        return ""
    key = str(confidence).lower()
    label = _CONF_LABELS.get(key, f"{confidence} confidence")
    note_html = f'<span class="conf-note">{_esc(note)}</span>' if note else ""
    return (
        f'<div class="conf-row">'
        f'<span class="conf-badge conf-{_esc(key).replace("/", "")}">{_esc(label)}</span>'
        f'{note_html}'
        f'</div>'
    )


def _bar(value: float, max_value: float, color: str) -> str:
    """Simple inline SVG bar."""
    pct = max(0.0, min(100.0, 100.0 * value / max_value)) if max_value else 0
    return (
        f'<div style="height:10px;border-radius:5px;background:var(--bg3,#eef1f4);overflow:hidden">'
        f'<div style="height:100%;width:{pct:.1f}%;background:{color}"></div></div>')


def _prepend_ai_interpretation(section_html: str, ai_text: str | None) -> str:
    """Inject a local-AI interpretation callout immediately under a section's
    <h2> heading. Used for 'AI on all tiers' — every module section gets its own
    AI interpretation when AI is enabled. No-op if there's no section or no text."""
    if not section_html or not ai_text:
        return section_html
    block = (
        '<div class="ai-interp" style="border:1px solid #cdd9e5;'
        'border-left:4px solid #6f42c1;background:linear-gradient(135deg,#f7f4fc,#f1f5fb);'
        'border-radius:8px;padding:12px 16px;margin:10px 0">'
        f'{ai_warning_html()}'
        '<div style="font-weight:700;color:#6f42c1;font-size:.9em;margin-bottom:4px">'
        '🧠 AI interpretation</div>'
        f'<div style="line-height:1.6">{md_to_html(ai_text)}</div></div>')
    idx = section_html.find("</h2>")
    if idx == -1:
        return block + section_html
    return section_html[:idx + 5] + block + section_html[idx + 5:]


def _confidence_words(c) -> str:
    """ "high confidence", or "not determined from this input" for an absent level (the Rh line printed "none confidence"; final audit)."""
    c = str(c or "").strip().lower()
    return "not determined from this input" if c in ("", "none", "unknown", "n/a") else f"{c} confidence"



def _privacy_statement() -> str:
    """The privacy claim for THIS run, not a template constant.

    Run 02 rendered "All analysis runs entirely on your local machine" while
    interpretation was performed by `gpt-oss:120b-cloud`. The sentence was a
    literal in this file, so the report had no way to be right. The execution
    mode is recorded by `core.execution_provenance` and read here.
    """
    try:
        from core.execution_provenance import current_provenance
        prov = current_provenance()
    except ImportError:
        prov = None
    if prov is None:
        return ("<strong>Privacy:</strong> execution mode for this run was "
                "not recorded, so no local-only claim is made here.")
    return prov.privacy_statement


def _fmt_qaly(v) -> str:
    try:
        return f"{float(v or 0):.4f}"
    except (TypeError, ValueError):
        return "0.0000"
