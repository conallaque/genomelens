# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The "Allergies & Hypersensitivity Genetics" report section (risk/allergy_genetics.analyze_allergy_genetics -> HTML).

Reporting only. Every figure is read from the result dict, every string from it is HTML-escaped, and the mandatory warnings are printed whatever the
result holds (including when the module could not run: a missing section reads as "nothing to report", so a failure prints a stub that says it failed).
"""
from __future__ import annotations

import html as _html

from risk.allergy_genetics import CATEGORIES, CATEGORY_ORDER, MANDATORY_WARNINGS, STATE_DETECTED, STATE_NOT_ASSESSABLE, STATE_NOT_DETECTED, STATE_UNRESOLVED

_STATE_WORDS = {
    STATE_DETECTED: ("Detected", "alg-det"),
    STATE_NOT_DETECTED: ("Not detected", "alg-nd"),
    STATE_UNRESOLVED: ("Unresolved", "alg-un"),
    STATE_NOT_ASSESSABLE: ("Not assessable from this file", "alg-na"),
}

_CATEGORY_NOTES = {
    "food_allergy": "Each food is listed on its own. An association with allergy to one food does not predict allergy to another, and most food-allergy "
                    "loci are associations with food allergy in general rather than with a particular food.",
    "respiratory_allergy": "These loci are associated with allergic disease or with being sensitized in general. None predicts sensitization to a "
                           "particular pollen, mite, mold or animal.",
    "drug_hypersensitivity": "These reactions are immune-mediated (mostly T-cell, delayed), not IgE allergy. A HLA allele is read only from a HLA typing "
                             "result; it is never inferred from SNPs in this file.",
}

_CSS = """<style>
.alg-sec{margin:28px 0}.alg-sec h2{margin-bottom:6px}.alg-sec h3{margin:20px 0 6px;font-size:1.05em}
.alg-warn{border:1px solid #c9a227;background:rgba(201,162,39,.10);border-radius:8px;padding:10px 14px;margin:10px 0}
.alg-warn ul{margin:6px 0 0 18px;padding:0}.alg-sum{display:flex;gap:10px;flex-wrap:wrap;margin:10px 0}
.alg-chip{border:1px solid rgba(128,128,128,.4);border-radius:14px;padding:2px 10px;font-size:.9em}
.alg-tbl{border-collapse:collapse;width:100%;font-size:.92em;margin:6px 0 14px}.alg-tbl th,.alg-tbl td{border:1px solid rgba(128,128,128,.3);padding:5px 8px;text-align:left;vertical-align:top}
.alg-tbl td.alg-cite{overflow-wrap:anywhere}
.alg-det{color:var(--red,#b3261e);font-weight:600}.alg-nd{font-weight:600}.alg-un{color:var(--ora,#9a6700);font-weight:600}.alg-na{color:var(--muted,#57606a);font-weight:600}
.alg-tier{font-size:.82em;border:1px solid rgba(128,128,128,.4);border-radius:10px;padding:1px 7px;white-space:nowrap}
.alg-dim{color:var(--muted,#57606a);font-size:.9em}.alg-sec details{margin:8px 0}.alg-cite{font-size:.82em;color:var(--muted,#57606a)}
</style>"""


def _e(x) -> str:
    return _html.escape("" if x is None else str(x))


def _cite_text(c: dict) -> str:
    bits = []
    if c.get("guideline"):
        bits.append(_e(c["guideline"]))
    if c.get("citation"):
        bits.append(_e(c["citation"]))
    ids = []
    if c.get("pmid"):
        ids.append(f"PMID {_e(c['pmid'])}")
    if c.get("doi"):
        ids.append(f"DOI {_e(c['doi'])}")
    if ids:
        bits.append(", ".join(ids))
    if c.get("retrieved"):
        bits.append(f"retrieved {_e(c['retrieved'])}")
    if c.get("verified") is False:
        bits.append("not verified")
    return "; ".join(bits)


def _warnings_html(warnings) -> str:
    items = "".join(f"<li>{_e(w)}</li>" for w in (warnings or MANDATORY_WARNINGS))
    return f'<div class="alg-warn"><strong>Read this first.</strong><ul>{items}</ul></div>'


def _stub(reason: str) -> str:
    return (f'{_CSS}<section class="alg-sec" id="allergy-genetics"><h2>Allergies &amp; hypersensitivity genetics</h2>{_warnings_html(None)}'
            f"<p>This section could not be produced for this run ({_e(reason)}). That is not a finding about you.</p></section>")


def _finding_rows(entries: list[dict]) -> str:
    rows = []
    for x in entries:
        fu = x.get("follow_up") or {}
        follow = (f"Yes: {_e(fu.get('text'))}" if fu.get("warranted") else
                  "No follow-up is indicated by this genotype alone. Whether anything is needed depends on symptoms and history, and a clinician decides.")
        cites = "<br>".join(_cite_text(c) for c in (x.get("citations") or [])[:4])
        sig = x.get("clinical_actionability") if x.get("tier") == 1 else x.get("clinical_validity")
        note = f"<br><span class='alg-dim'>{_e(x['not_allergy_note'])}</span>" if x.get("not_allergy_note") else ""
        asy = (x.get("assay_requirements") or {}).get("blind_spots") or []
        lim = "; ".join(_e(s) for s in list(x.get("limitations") or [])[:3] + list(asy)[:2])
        rows.append(f"<tr><td><strong>{_e(x['condition'])}</strong>{('<br>' + _e(x['allergen_or_drug'])) if x.get('allergen_or_drug') else ''}{note}</td>"
                    f"<td>{_e(x['finding'])}</td><td><span class='alg-tier'>{_e(x['tier_label'])}</span></td><td>{_e(sig)}</td><td>{lim}</td>"
                    f"<td>{follow}</td><td class='alg-cite'>{cites}</td></tr>")
    return ("<table class='alg-tbl'><tr><th>Condition or medication</th><th>Genetic finding</th><th>Evidence tier</th><th>Clinical significance</th>"
            "<th>Limits of this assay</th><th>Follow-up</th><th>Citation</th></tr>" + "".join(rows) + "</table>")


def _status_rows(entries: list[dict]) -> str:
    rows = []
    for x in entries:
        word, cls = _STATE_WORDS[x["state"]]
        why = f"<br><span class='alg-dim'>{_e(x['why'])}</span>" if x.get("why") and x["state"] != STATE_DETECTED else ""
        if x["state"] == STATE_DETECTED and x.get("carrier"):
            word = "Carrier"
            why = f"<br><span class='alg-dim'>{_e(x['finding'])}</span>"
        elif x["state"] == STATE_DETECTED and x.get("common_variant"):
            word = "Risk allele carried"
            why = f"<br><span class='alg-dim'>{_e(x['finding'])}</span>"
        if x.get("read_estimate"):
            re_ = x["read_estimate"]
            why += f"<br><span class='alg-dim'><strong>{_e(re_['label'])}, not validated:</strong> {_e(re_.get('statement') or re_.get('reason', ''))}</span>"
        rows.append(f"<tr><td>{_e(x['condition'])}{('<br><span class=alg-dim>' + _e(x['allergen_or_drug']) + '</span>') if x.get('allergen_or_drug') else ''}</td>"
                    f"<td>{_e(', '.join(x.get('genes') or []))}</td><td><span class='alg-tier'>{_e(x['tier_label'])}</span></td>"
                    f"<td class='{cls}'>{_e(word)}{why}</td></tr>")
    return "<table class='alg-tbl'><tr><th>Condition</th><th>Genes</th><th>Evidence</th><th>Reading of this file</th></tr>" + "".join(rows) + "</table>"


def build_allergy_html(result: dict | None) -> str:
    """The section. `None` prints nothing (the module was not requested); an unavailable result prints a stub that says so."""
    if result is None:
        return ""
    if not result.get("available"):
        return _stub(result.get("reason") or "the module did not run")
    entries = result.get("entries") or []
    counts = result.get("counts") or {}
    inp = result.get("inputs") or {}
    chips = "".join(f'<span class="alg-chip">{_e(w)}: <strong>{counts.get(k, 0)}</strong></span>'
                    for k, (w, _) in _STATE_WORDS.items())
    assay = str(result.get("assay") or "").strip().lower()
    scope = (f"Read against registry version {_e(result.get('registry_version'))} ({result.get('n_entries')} entries) on "
             + (f"a {_e(assay)} file" if assay and assay != "unknown" else "an input of unknown type")
             + (f", build {_e(result.get('build'))}" if result.get("build") else "")
             + f". HLA allele typing {'was' if inp.get('hla_typing') else 'was not'} supplied; a validated copy-number result "
             f"{'was' if inp.get('copy_number') else 'was not'} supplied.")
    findings = [x for x in entries if x.get("reportable_finding")]
    f1 = [x for x in findings if x["tier"] == 1]
    f2 = [x for x in findings if x["tier"] == 2]
    parts = [_CSS, '<section class="alg-sec" id="allergy-genetics"><h2>Allergies &amp; hypersensitivity genetics</h2>',
             _warnings_html(result.get("warnings")),
             f'<div class="alg-sum">{chips}</div><p class="alg-dim">{scope}</p>']
    if f1:
        parts.append("<h3>Clinically actionable findings (tier 1)</h3>" + _finding_rows(f1))
    if f2:
        parts.append("<h3>Established susceptibility associations (tier 2): associations only, not a prediction for you</h3>" + _finding_rows(f2))
    if not findings:
        parts.append("<p>No tier 1 or tier 2 finding was detected in this file. Read the limits above and the table below: much of this section cannot be "
                     "answered from a variant call set, and a finding that is not detected is not an answer to whether you have or will have an allergy.</p>")
    main = [x for x in entries if x["tier"] in (1, 2)]
    if main:
        parts.append("<h3>Everything read, by category</h3>")
        for cat in CATEGORY_ORDER:
            rows = [x for x in main if x["category"] == cat]
            if rows:
                note = f"<p class='alg-dim'>{_e(_CATEGORY_NOTES[cat])}</p>" if cat in _CATEGORY_NOTES else ""
                parts.append(f"<h3 style='font-size:1em'>{_e(CATEGORIES[cat])}</h3>{note}" + _status_rows(rows))
    t3 = [x for x in entries if x["tier"] == 3]
    if t3:
        parts.append(f"<details><summary><strong>Research-grade associations (tier 3): {len(t3)} listed, never conclusions</strong></summary>"
                     "<p class='alg-dim'>Preliminary, conflicting or population-dependent. They are listed so you can see what was considered; none is used for a finding "
                     "or a recommendation.</p>" + _status_rows(t3) + "</details>")
    t4 = [x for x in entries if x["tier"] == 4]
    if t4:
        li = "".join(f"<li><strong>{_e(x['condition'])}</strong>: {_e(x.get('why') or x.get('finding'))}</li>" for x in t4)
        parts.append(f"<details><summary><strong>Looked at, with no supported genetic test (tier 4): {len(t4)}</strong></summary><ul>{li}</ul></details>")
    parts.append("<p class='alg-dim'>Every entry, its source with PMID or guideline version and retrieval date, and its limits are in allergy.json beside this report.</p></section>")
    return "".join(parts)
