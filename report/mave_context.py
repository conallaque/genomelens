# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Experimental functional-assay scores from the optional MaveDB pack, as the report pages print them beside variants they already report
(`core/mave_scores.py`).

Layer: report. Every function returns "" when the pack is not installed or holds no score for the variant, so a page written without the pack is exactly
the page that was written before it existed (`tests/unit/test_mave_scores_not_installed.py`). Nothing is stored: the scores are looked up when the page is
written, and no key is added to any result the screens produce.

WHAT THE LINES ARE. For a variant a page already lists (a ClinVar finding card, a row of a gene-detection condition, a novel-variant predictor row), the
score each matching MaveDB score set gives that exact variant, with the set's URN, its license and its own publication, and, where the set's investigators
published ranges for their scores, the label of the range it falls in. Each line says it is research evidence from a laboratory assay and not a
classification. A set's title and descriptions are never printed (some name the agent an assay used); the URN finds the set on MaveDB. The lines never
classify a variant, never change a status, a headline or a value, and carry no dollar figure. The scores of different sets are never combined.
"""
from __future__ import annotations

import html as _html

from core import mave_scores as MV

#: how many score sets one variant's line lists before it says how many more there are
SHOW = 3
_STYLE = "margin:6px 0 0;padding:6px 12px;background:#f6f8fb;border-left:4px solid #b8c7d9;border-radius:0 8px 8px 0;color:#41505f;font-size:.85em"
_LINE_STYLE = "margin-top:5px;color:#5b6673;font-size:.8em;line-height:1.45"
_CAVEAT = ("Research evidence from a laboratory assay, not a classification of the variant; it changes no call, status or value in this report, "
           "and each set has its own scale.")
_TITLE = "Experimental functional-assay scores (MaveDB)"


def _e(x) -> str:
    return _html.escape("" if x is None else str(x), quote=True)


def _number(x: float) -> str:
    return format(float(x), ".3g")


def _hit_text(hit: dict) -> str:
    """One score: its value, the set's URN, license and publication, and the investigators' own range label when the set published ranges."""
    info = MV.set_info(hit["urn"]) or {}
    lic = (info.get("license") or {}).get("short") or ""
    cite = MV.citation_of(info)
    who = "; ".join(p for p in (lic, cite) if p)
    text = f"score {_e(_number(hit['score']))} in score set {_e(hit['urn'])}" + (f" ({_e(who)})" if who else "")
    label = MV.range_label(hit["urn"], hit["score"])
    if label:
        text += f", in the range its investigators published as &ldquo;{_e(label)}&rdquo;"
    return text


def _hits_text(hits: list[dict]) -> str:
    shown = "; ".join(_hit_text(h) for h in hits[:SHOW])
    more = len(hits) - SHOW
    return shown + (f"; and {more} more score set{'s' if more != 1 else ''}" if more > 0 else "")


def _dedupe(hits: list[dict]) -> list[dict]:
    seen: set[str] = set()
    out = []
    for h in sorted(hits, key=lambda h: (h["urn"], h["kind"])):
        if h["urn"] not in seen:
            seen.add(h["urn"])
            out.append(h)
    return out


def sources_html() -> str:
    """The source paragraph for a page that printed at least one score: MaveDB, the retrieval date, the licenses, what was changed, and the papers MaveDB asks
    to be cited. "" when the pack is not installed."""
    rec = MV.record()
    if rec is None:
        return ""
    licenses = sorted({(s.get("license") or {}).get("short") or "" for s in rec["sets"].values()} - {""})
    links = "; ".join(f"{_e(name)}: {_e(MV.ALLOWED_LICENSES[name][1])}" for name in licenses if name in MV.ALLOWED_LICENSES)
    return (f'<div class="mave-sources" style="margin:8px 0 0;font-size:.85em;color:#7a8594">Source of the functional-assay scores: MaveDB, {_e(MV.SITE)}, through its '
            f"public API (score sets retrieved {_e(rec.get('retrieved', ''))}); each set is used under its own license as shown ({links}) and named beside its "
            f"score by its URN, with its own publication where MaveDB lists one. Changes: {_e(MV.CHANGES)}. {_e(MV.CITATION)}</div>")


# ── beside one variant: a ClinVar finding card or a novel-variant predictor row ─────────────────────────────────────────────────────────────

def allele_html(f: dict, build: str | None) -> str:
    """The scores for one variant a card reports, matched by its exact GRCh38 allele (these cards name no protein change). "" unless the pack is installed,
    the input is GRCh38 and a nucleotide-level set scored this allele."""
    if not build:
        return ""
    hits = _dedupe(MV.allele_scores(f.get("chrom"), f.get("pos"), f.get("ref", ""), f.get("alt", ""), build))
    if not hits:
        return ""
    return (f'<div class="mave-scores" style="{_LINE_STYLE}"><strong>{_TITLE}</strong> for this exact allele: {_hits_text(hits)}. '
            f"{_e(_CAVEAT)}</div>")


# ── under a gene-detection condition ─────────────────────────────────────────────────────────────────────────────────────────────────────

def _row_hits(r: dict, transcript: str, build: str | None) -> list[dict]:
    hits = MV.protein_scores(r.get("gene", ""), r.get("hgvs_p", ""), transcript)
    hits += MV.allele_scores(r.get("chrom"), r.get("pos"), r.get("ref", ""), r.get("alt", ""), build or "")
    return _dedupe(hits)


def condition_html(c: dict, build: str | None) -> str:
    """The scores for the variants a gene-detection condition lists (the rows to look at and the other listed rows): protein-level sets matched by gene and
    protein change on the MANE Select transcript the condition names, nucleotide-level sets by the exact GRCh38 allele. "" when no listed variant has a score
    or the pack is not installed."""
    if MV.record() is None:
        return ""
    transcripts = c.get("transcripts") or {}
    rows = list(c.get("attention") or []) + [r for r in (c.get("other") or []) if not r.get("deep_intronic")]
    items = []
    for r in rows:
        hits = _row_hits(r, transcripts.get(r.get("gene"), ""), build)
        if not hits:
            continue
        name = " ".join(p for p in (r.get("gene"), r.get("hgvs_c")) if p) + (f" ({r['hgvs_p']})" if r.get("hgvs_p") else "")
        items.append(f"<li><strong>{_e(name)}</strong>: {_hits_text(hits)}</li>")
    if not items:
        return ""
    return (f'<div class="mave-scores mave-condition" style="{_STYLE}"><strong>{_TITLE}</strong> ({_e(_CAVEAT)})'
            f'<ul style="margin:3px 0 0 18px">{"".join(items)}</ul>{sources_html()}</div>')
