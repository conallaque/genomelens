# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Render batched interpretation into report HTML. Presentation only.

WHY THIS FILE EXISTS. With `GENOMELENS_BATCHED_INTERPRETATION=1` the legacy
AI was correctly suppressed and the batched engine wrote a run directory
that nothing read, so `report.html` carried no interpretation at all. That
was the largest remaining product blocker: an architecture that controls the
path but never reaches the page.

WHAT THIS FILE MUST NOT DO, and every one of these is a rule the legacy
path broke somewhere:

  no model call. Rendering is not interpretation. If a finding has no
  interpretation, it renders as one that has none.

  no regeneration from raw findings. The structured output is the source of
  truth; re-deriving prose here would create a second interpretation with
  no audit trail.

  no parsing of free-form failure strings. `analyze.py` returns
  `*AI analysis unavailable: ...*` AS the interpretation, and the renderer
  has no way to tell that from an answer. Here a failure arrives as
  INTERPRETATION_FAILED with error metadata and is rendered from that
  state, so the prose is a VIEW of the status and never the status itself.

  no alteration of deterministic genomic state, and no economics. Genotype,
  identity and every dollar are computed elsewhere and reconciled to the
  cent; this module displays what it is handed.

A failed interpretation therefore renders as an honest
"Interpretation unavailable for this finding" while remaining structurally
INTERPRETATION_FAILED in the manifest.
"""
from __future__ import annotations

import html
import json
import re
from pathlib import Path

SECTION_TITLES = {
    "clinical_variants": "Clinical findings",
    "pharmacogenomics": "Medication findings",
    "carrier_reproductive": "Family planning findings",
    "risk_susceptibility": "Health risk findings",
    "hla": "Immune-type findings",
    "polygenic": "Polygenic scores",
    "genome_phenotype": "Genome and bloodwork",
    "module_notes": "Module notes",
    "structural_variants": "Structural variants",
    "repeat_expansions": "Repeat expansions",
    "mitochondrial": "Mitochondrial",
    "other_review": "Reported, not valued",
}

#: The marker the sink-parity tests look for. Its presence means the
#: batched engine rendered this report; its absence in legacy mode means
#: the batched path did not reach the page.
BATCHED_MARKER = "data-interpretation-source=\"batched\""

FAILED_TEXT = "Interpretation unavailable for this finding"

CSS = """
.bi{font:14px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",Arial,sans-serif}
.bi h2{font-size:19px;margin:26px 0 4px;color:#12464e}
.bi .bi-sub{font-size:12px;color:#6b7b85;margin:0 0 10px}
.bi .bi-card{border:1px solid #e3e8ea;border-radius:8px;padding:11px 14px;
  margin:8px 0;background:#fff}
.bi .bi-fid{font-family:ui-monospace,Menlo,monospace;font-size:10.5px;
  color:#8b9aa3}
.bi .bi-sum{font-weight:600;margin:2px 0 4px}
.bi .bi-kv{font-size:12.5px;color:#3d4b53;margin:2px 0}
.bi .bi-kv b{color:#6b7b85;font-weight:600;letter-spacing:.03em;
  text-transform:uppercase;font-size:10px;display:block}
.bi .bi-chip{display:inline-block;font-size:10px;letter-spacing:.06em;
  text-transform:uppercase;padding:2px 7px;border-radius:10px;
  background:#eef4f5;color:#12464e;margin-right:5px}
.bi .bi-chip.warn{background:#fdf3e3;color:#8a5a12}
.bi .bi-chip.bad{background:#fbeceb;color:#8c2f26}
.bi .bi-unsup{border-left:3px solid #c9a227;background:#fdfaf1;
  padding:9px 13px;margin:8px 0;font-size:13px}
.bi .bi-note{font-size:12px;color:#6b7b85;margin:6px 0 0}
.bi .bi-xs{border-left:3px solid #12464e;background:#f2f7f8;padding:9px 13px;
  margin:14px 0;font-size:13px}
"""


def _e(s) -> str:
    """Escape. Nothing else."""
    return html.escape(str(s if s is not None else ""))


def _chip(text: str, kind: str = "") -> str:
    cls = f"bi-chip {kind}".strip()
    return f'<span class="{cls}">{_e(text)}</span>'


def _kv(label: str, value) -> str:
    if not str(value or "").strip():
        return ""
    return f'<div class="bi-kv"><b>{_e(label)}</b>{_e(value)}</div>'


def _card(row: dict) -> str:
    """One interpretation, exactly as the engine produced it."""
    out = [f'<div class="bi-card">',
           f'<div class="bi-fid">{_e(row.get("finding_id"))}</div>',
           f'<div class="bi-sum">{_e(row.get("plain_summary"))}</div>']
    out.append(_kv("Why it matters", row.get("why_it_matters")))
    out.append(_kv("When it becomes useful", row.get("when_it_becomes_useful")))
    out.append(_kv("What could change", row.get("what_could_change")))
    out.append(_kv("Caveats", row.get("caveats")))
    conf = str(row.get("confidence") or "").lower()
    if conf:
        kind = "" if conf in ("high", "moderate") else "warn"
        out.append(_chip(f"confidence: {conf}", kind))
    out.append("</div>")
    return "".join(out)


def _failed_card(finding_id: str, error: str) -> str:
    """A failure rendered FROM its state, never parsed out of prose.

    The status stays INTERPRETATION_FAILED in the manifest; this is a view
    of it. The error text is shown because a reader who sees a gap deserves
    to know it is a gap rather than an absence of findings.
    """
    return (f'<div class="bi-card">'
            f'<div class="bi-fid">{_e(finding_id)}</div>'
            f'<div class="bi-sum">{_e(FAILED_TEXT)}</div>'
            f'{_kv("Recorded error", error)}'
            f'{_chip("interpretation failed", "bad")}'
            f'</div>')


def _excluded_card(finding_id: str, reason: str) -> str:
    """An exclusion, labeled by WHICH KIND it is.

    Two very different states were sharing one chip. "Interpreted in the
    pharmacogenomics section instead" really is excluded by design. "No
    validated tag, so it was never typed" is a GAP IN COVERAGE, and calling
    that excluded-by-design tells a reader the omission was intended --
    on, in the live case, a fatal drug-hypersensitivity allele.
    """
    gap = reason.lstrip().lower().startswith("not assessed")
    return (f'<div class="bi-card">'
            f'<div class="bi-fid">{_e(finding_id)}</div>'
            f'<div class="bi-sum">'
            + ("Not assessed -- this is a gap, not a negative result"
               if gap else "Interpreted elsewhere, not repeated here")
            + f'</div>'
            f'{_kv("Reason", reason)}'
            + (_chip("not assessed", "bad") if gap
               else _chip("excluded by design"))
            + f'</div>')


def _unsupported_block(summary: dict, reason: str) -> str:
    title = SECTION_TITLES.get(summary["section_id"], summary["section_id"])
    return (f'<div class="bi-unsup"><b>{_e(title)}: not assessed.</b> '
            f'{_e(reason)}</div>')


def render_batched_sections(result: dict, *, run_dir: str | Path | None = None
                            ) -> str:
    """The report fragment, from structured output only.

    `result` is `run_batched_interpretation`'s return value. Interpretations
    are read from the run directory's per-batch checkpoints -- the same
    files a resumed run reads -- so what renders is exactly what was
    validated and persisted, not a re-derivation.
    """
    summaries = result.get("summaries") or []
    coverage = result.get("coverage") or {}
    failures = {f["key"]: f["error"] for f in coverage.get("failures", [])}
    rows_by_section = _load_interpretations(
        run_dir or result.get("run_dir"),
        result.get("authoritative_batches"),
        failed_ids={k.split("::", 1)[-1] for k in failures})
    exclusions = {x["key"]: x["reason"]
                  for x in coverage.get("exclusions", [])}

    parts = [f'<div class="bi" {BATCHED_MARKER}>']
    parts.append(_coverage_banner(result))

    for summary in summaries:
        sid = summary["section_id"]
        title = SECTION_TITLES.get(sid, sid)
        status = summary.get("status")

        if status == "unsupported":
            reason = _unsupported_reason(sid)
            parts.append(_unsupported_block(summary, reason))
            continue

        rows = rows_by_section.get(sid, [])
        section_failures = [(k.split("::", 1)[-1], v)
                            for k, v in failures.items()
                            if k.startswith(f"{sid}::")]
        section_exclusions = [
            (k.split("::", 1)[-1], v) for k, v in exclusions.items()
            if k.startswith(f"{sid}::")]
        # An exclusion-only section must NOT be dropped. `no_units_unit`
        # exists so a reader is never left to infer a negative from an
        # absent heading, and skipping here discarded exactly that -- most
        # visibly for an untypeable HLA allele, where the section vanished
        # and the reader saw no sign that a drug-hypersensitivity locus had
        # never been assessed.
        if not rows and not section_failures and not section_exclusions:
            continue

        parts.append(f"<h2>{_e(title)}</h2>")
        sub = (f"{summary.get('interpreted', 0)} interpreted"
               f" · {summary.get('failed', 0)} unresolved"
               f" · {summary.get('excluded', 0)} excluded by design")
        parts.append(f'<p class="bi-sub">{_e(sub)}</p>')
        if not summary.get("may_report_absence", False):
            parts.append(
                '<p class="bi-note">This section cannot support a negative '
                'result: absence of a finding here does not mean absence of '
                'the condition.</p>')
        for row in rows:
            parts.append(_card(row))
        for fid, err in sorted(section_failures):
            parts.append(_failed_card(fid, err))
        for fid, why in sorted(section_exclusions):
            parts.append(_excluded_card(fid, why))

    parts.append(_synthesis_block(result.get("synthesis") or {}))
    parts.append("</div>")
    return "".join(p for p in parts if p)


def _plural(n: int, one: str, many: str) -> str:
    """`1 finding`, `2 findings`."""
    return f"{n} {one if n == 1 else many}"


def _reason_clause(reason: str) -> str:
    """One engine reason (`interpret/reconcile.py`, `SectionSummary.blocking_reasons`) as a clause of a sentence a reader can follow.

    The engine writes its reasons for the log ("accounted_for 5 != expected 7", "2 pair(s) reached no terminal state"). A reason in a form this does not know is kept as the engine wrote it, without a closing period."""
    text = str(reason).strip()
    if m := re.fullmatch(r"(\d+) pair\(s\) reached no terminal state", text):
        return f"{_plural(int(m[1]), 'finding', 'findings')} never reached an outcome"
    if m := re.fullmatch(r"accounted_for (\d+) != expected (\d+)", text):
        return (f"{_plural(int(m[1]), 'finding is', 'findings are')} accounted for where "
                f"{_plural(int(m[2]), 'was', 'were')} expected")
    if m := re.fullmatch(r"(\d+) planned batch\(es\) unresolved", text):
        return f"{_plural(int(m[1]), 'planned batch', 'planned batches')} did not finish"
    if m := re.fullmatch(r"(\d+) critical issue\(s\): (.+)", text):
        return f"{_plural(int(m[1]), 'critical issue was', 'critical issues were')} recorded ({m[2]})"
    return text.rstrip(".")


def _and_list(items: list[str]) -> str:
    """`a`, `a and b`, `a, b, and c`."""
    if len(items) < 3:
        return " and ".join(items)
    return ", ".join(items[:-1]) + ", and " + items[-1]


def _why_incomplete(result: dict) -> str:
    """Why a run is not complete, in whole sentences (E-412): one for the coverage check when it failed, then one for each section that blocks, named as the report names it.

    It used to print the engine's keys and lists as they came, "clinical_variants: accounted_for 5 != expected 7, 1 planned batch(es) unresolved; hla: ...", a key, a colon and a list run into the sentence."""
    sentences: list[str] = []
    error = str(result.get("coverage_error") or "").strip()
    if error:
        sentences.append(f"The coverage check did not pass ({error.rstrip('.')}).")
    reasons = (result.get("reconciliation") or {}).get("blocking_reasons") or {}
    for section_id, why in reasons.items():
        clauses = [_reason_clause(w) for w in ([why] if isinstance(why, str) else why) if str(w).strip()]
        if not clauses:
            continue
        title = SECTION_TITLES.get(section_id, str(section_id).replace("_", " "))
        sentences.append(f"In the {title[:1].lower() + title[1:]} section, {_and_list(clauses)}.")
    return " ".join(sentences)


def _coverage_banner(result: dict) -> str:
    """State the accounting up front, including when it did not balance."""
    c = result.get("coverage") or {}
    complete = bool(result.get("complete"))
    bits = (f"{c.get('candidates', 0)} expected · "
            f"{c.get('interpreted', 0)} interpreted · "
            f"{c.get('interpretation_failed', 0)} unresolved · "
            f"{c.get('unsupported', 0)} not assessed · "
            f"{c.get('excluded', 0)} excluded · "
            f"{c.get('unaccounted', 0)} unaccounted")
    chip = _chip("complete") if complete else _chip("incomplete", "bad")
    extra = "" if complete else _kv("Why incomplete", _why_incomplete(result))
    return (f'<div class="bi-xs">{chip}<b>Interpretation coverage.</b> '
            f'{_e(bits)}{extra}</div>')


def _synthesis_block(synth: dict) -> str:
    det = synth.get("deterministic_observations") or []
    mod = synth.get("model_observations") or []
    if not det and not mod:
        return ""
    parts = ["<h2>Across sections</h2>"]
    if synth.get("status") == "failed":
        parts.append('<p class="bi-note">Cross-section synthesis did not '
                     'complete; the relationships below are the ones derived '
                     'deterministically.</p>')
    for o in list(det) + list(mod):
        parts.append(
            f'<div class="bi-card"><div class="bi-sum">'
            f'{_e(o.get("note"))}</div>'
            f'{_kv("Kind", o.get("kind"))}'
            f'{_kv("Sections", ", ".join(o.get("section_ids") or []))}'
            f'{_kv("Findings", ", ".join(o.get("finding_ids") or []))}'
            f'{_chip("deterministic" if o.get("source") == "deterministic" else "model")}'
            f'</div>')
    return "".join(parts)


def _unsupported_reason(section_id: str) -> str:
    try:
        from interpret.sections import SECTION_SPECS, Section
        spec = SECTION_SPECS[Section(section_id)]
        return spec.unsupported_reason or "not assessed"
    except (ImportError, KeyError, ValueError):
        return "not assessed"


def _load_interpretations(run_dir, allowed=None, *, failed_ids=frozenset()
                          ) -> dict[str, list[dict]]:
    """Read validated interpretations from the run's checkpoints.

    The checkpoints are the record: they were schema-validated before being
    written. But VALIDATED-WHEN-WRITTEN is not the same as belonging to
    THIS run, and globbing the directory conflated the two.

    `allowed` is the set of batch ids the run wrote or deliberately reused.
    Filtering on it is what stops four separate ways a leftover file
    reaches the page, all of which need a batch to SPLIT on re-run so the
    old file is never overwritten:

      * a stale-rejected parent, refused at the resume layer, rendered
        anyway -- the membership guard defeated one layer down
      * a superseded split child, rendering a finding the analysis no
        longer holds, which `coverage.verify()` cannot see because the
        finding was never declared a candidate
      * a retained finding served its PREVIOUS interpretation, decided by
        filename sort order rather than by design
      * one finding rendered twice, once interpreted and once failed

    `failed_ids` is belt and braces for the last of those: a finding
    recorded as failed must never also render an interpretation.
    """
    out: dict[str, list[dict]] = {}
    if not run_dir:
        return out
    base = Path(run_dir) / "sections"
    if not base.exists():
        return out
    for p in sorted(base.rglob("*.json")):
        try:
            d = json.loads(p.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        bid = (d.get("batch") or {}).get("batch_id") or p.stem
        if allowed is not None and bid not in set(allowed):
            # a leftover from an earlier execution of this run directory
            continue
        sid = (d.get("batch") or {}).get("section_id") or p.parent.name
        for row in d.get("interpretations") or []:
            if row.get("finding_id") in failed_ids:
                # recorded as failed; it must render as a gap, never twice
                continue
            out.setdefault(sid, []).append(row)
    for sid in out:
        # stable order, and duplicates cannot double-render: the last row
        # for a finding_id wins, matching how a dict-keyed consumer reads it
        seen: dict[str, dict] = {}
        for row in out[sid]:
            fid = row.get("finding_id")
            if fid:
                seen[fid] = row
        out[sid] = [seen[k] for k in sorted(seen)]
    return out
