# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What a provider's structural-variant calls say about the ACMG SF genes, for the clinical-variants page (G3 H-08, 2026-12-03).

Layer: risk. The page said "structural and copy-number variants are not assessed" while the same run read a provider's Manta (or DRAGEN) SV file for the condition pages. `structural_summary` takes the SV files `pipeline.common._read_sv_inputs` read and returns what the page needs: the
caller, how many events passed its filter, how many did not, and which events overlap an ACMG SF gene's span (data/acmg_gene_spans.json, GRCh38). THE RULE (core/sv_identity.py): overlapping a gene is NOT being a pathogenic variant of it; an event is listed as a call to review, never as a
classified finding, and a gene it does not overlap is still "not shown to have no pathogenic change". A caller sees only events above its own size limit.
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path
from typing import Any

_PATH = Path(__file__).resolve().parents[1] / "data" / "acmg_gene_spans.json"


@lru_cache(maxsize=1)
def _spans() -> dict[str, dict[str, Any]]:
    try:
        return json.loads(_PATH.read_text())["genes"]
    except (OSError, ValueError, KeyError):
        return {}


class _Spans(dict):
    def __getitem__(self, k):
        return _spans()[k]

    def __iter__(self):
        return iter(_spans())

    def __len__(self):
        return len(_spans())

    def __contains__(self, k):
        return k in _spans()

    def keys(self):
        return _spans().keys()

    def items(self):
        return _spans().items()

    def values(self):
        return _spans().values()


SPANS: Any = _Spans()
CALLER_LIMIT = "A caller sees only events above its own size limit, so a smaller event is not excluded."


def structural_summary(sv_files) -> dict | None:
    """The summary of the SV files, or None when no file was read."""
    files = [f for f in (sv_files or ()) if f is not None]
    if not files:
        return None
    spans = _spans()
    callers = sorted({f.caller for f in files})
    hits: list[dict] = []
    n_events = n_filtered = 0
    for f in files:
        for c in f.calls:
            if not (c.is_dosage or c.svtype in ("INV", "INS", "BND", "OTHER")):
                continue
            if not c.filter_pass:
                n_filtered += 1
                continue
            n_events += 1
            if not (c.is_dosage or c.svtype == "OTHER"):
                continue                       # a breakend or insertion is a point: it matters only inside a coding exon, which the gene condition pages judge
            for gene, sp in spans.items():
                if sp["chrom"] == c.chrom and c.start <= sp["end"] and c.end >= sp["start"]:
                    hits.append({"gene": gene, "type": c.svtype, "direction": c.direction, "start": c.start, "end": c.end, "length": c.svlen, "copy_number": c.cn, "genotype": c.gt,
                                 "whole_gene": c.start <= sp["start"] and c.end >= sp["end"], "id": c.id, "imprecise": c.imprecise, "caller": f.caller})
    hits.sort(key=lambda h: (h["gene"], h["start"]))
    return {"checked": True, "callers": callers, "files": sorted({f.path.rsplit("/", 1)[-1] for f in files}), "n_events": n_events, "n_filtered": n_filtered, "hits": hits, "limit": CALLER_LIMIT}


def describe_hit(h: dict) -> str:
    what = {"loss": "a deletion", "gain": "a duplication", None: "a copy-number event"}.get(h.get("direction"), "a copy-number event")
    size = f"{h['length']:,} bases" if h.get("length") else "size not stated"
    cn = f", copy number {h['copy_number']}" if h.get("copy_number") is not None else ""
    return f"{h['gene']}: {what} {'of the whole gene' if h.get('whole_gene') else 'overlapping part of the gene'} ({size}{cn}{', imprecise' if h.get('imprecise') else ''})"
