# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The PUBLIC demonstration report: the findings-first design, rendered from an ALLOWLIST of the payload.

A public report shows what GenomeLens found and what it is worth, in the design of the private report, and nothing from which its engine
could be rebuilt. It is built by construction, not by redaction: only the sheets in `PUBLIC_SHEETS` are rendered, and the sheets that would
expose implementation are replaced (`render_cover_public`, `render_page_methods_public`) or rendered without their private columns
(`render_page_hypothetical(public=True)`: no scenario inputs, no assumptions log). Nothing here computes a figure; every number is the
payload's own.

`payload_from_json` rebuilds the payload a pipeline run wrote (economics-payload.json), so a public report is regenerated from a run's
saved results, never by re-analyzing the genome.
"""
from __future__ import annotations

import dataclasses
import enum
import typing
from html import escape as _e

from report.payload import EconomicsReportPayload


def _build(tp, v):
    """`v` (decoded JSON) as type `tp`: dataclasses, enums, Optional, list/tuple/dict of them; anything else as decoded."""
    if v is None:
        return None
    origin = typing.get_origin(tp)
    if origin is typing.Union or str(origin) == "types.UnionType" or (origin is not None and origin.__name__ == "UnionType"):
        args = [a for a in typing.get_args(tp) if a is not type(None)]
        return _build(args[0], v) if len(args) == 1 else v
    if origin in (list, tuple) and isinstance(v, list):
        args = typing.get_args(tp)
        inner = args[0] if args else typing.Any
        out = [_build(inner, x) for x in v]
        return tuple(out) if origin is tuple else out
    if origin is dict and isinstance(v, dict):
        args = typing.get_args(tp)
        inner = args[1] if len(args) == 2 else typing.Any
        return {k: _build(inner, x) for k, x in v.items()}
    if isinstance(tp, type) and issubclass(tp, enum.Enum):
        try:
            return tp(v)
        except ValueError:
            return v
    if isinstance(tp, type) and dataclasses.is_dataclass(tp) and isinstance(v, dict):
        hints = typing.get_type_hints(tp)
        kw = {f.name: _build(hints.get(f.name, typing.Any), v[f.name]) for f in dataclasses.fields(tp) if f.name in v}
        return tp(**kw)
    return v


def payload_from_json(d: dict) -> EconomicsReportPayload:
    """The payload object a run serialized (report.payload.payload_to_json), rebuilt from its JSON."""
    return _build(EconomicsReportPayload, d)


import contextvars
import re as _re

#: Set while a PUBLIC report renders (`report.findings_first.render_findings_first(p, public=True)`); the sheets that would expose
#: implementation read it and render their public form.
PUBLIC: contextvars.ContextVar = contextvars.ContextVar("genomelens_public_render", default=False)

#: Printed on the cover of every public report. Replaced at the public release (2026-12-09) to match LICENSE (GL-NCREL 1.0).
PUBLIC_NOTICE = ("Demonstration report for a public research genome. GenomeLens is © 2026 Conall R. Aque and is source-available "
                 "under GL-NCREL 1.0 for noncommercial research and education; commercial use requires a separate license (see "
                 "COMMERCIAL-LICENSING.md). This report shows results; it is not a description sufficient to reproduce the analysis.")


def is_public() -> bool:
    return bool(PUBLIC.get())


_CITE = _re.compile(r"(PMID:?\s*\d{6,9}|doi:?\s*10\.\d{4,9}/[^\s;,)]+|10\.\d{4,9}/[^\s;,)]+|https://[^\s;,)<>\"']+)", _re.I)


def public_sources(text) -> str:
    """Only the citable part of a source string (PMIDs, DOIs, https links). Everything else in it (an internal row or file name, a
    re-run note) stays private. "" when nothing citable is present."""
    return "; ".join(dict.fromkeys(m.group(0).rstrip(".") for m in _CITE.finditer(str(text or ""))))


def public_view(p: EconomicsReportPayload) -> EconomicsReportPayload:
    """The payload as a public report may show it: the same figures, with curated lifestyle directives withheld by the same source rule
    the payload builder applies to a public input (report.payload.withhold_public_donor_directives), so a saved payload written before
    that rule renders identically. A copy; the private payload is untouched."""
    from report.payload import withhold_public_donor_directives

    class _Public:
        publishable = True
    return dataclasses.replace(p, findings=withhold_public_donor_directives(list(p.findings), _Public()))
