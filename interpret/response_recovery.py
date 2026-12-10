# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Conservative recovery of a structured response from model output.

WHY THIS EXISTS. Run 02 lost 21 of 358 findings to `not JSON` errors on a 116B
model. The parser error signatures cluster tightly:

    Expecting ',' delimiter: line 10 column 4   (x17, several char offsets)
    Unterminated string:     line 5  column 23  (x3)
    Expecting value:         line 4  column 21  (x5)

Those are not random corruption. Repeated identical offsets within a gene group
mean whole responses failing the same way.

WHAT THIS IS NOT. This is not a JSON repairer. Nothing here invents clinical
text, resolves ambiguity, or picks between conflicting objects -- those are the
mechanisms by which a model's formatting accident becomes a fabricated medical
claim. Every recovery is a *structural unwrap* of content the model already
produced, and the result must still pass full schema validation, work-id
mapping and coverage accounting afterwards. When a recovery is ambiguous, this
FAILS CLOSED and the batch is recorded as failed.
"""
from __future__ import annotations

import json
import re

#: ```json ... ``` or ``` ... ```  -- exactly one fenced block, nothing else
#: of substance outside it.
_FENCE = re.compile(
    r"\A\s*```(?:json|JSON)?\s*\n(?P<body>.*?)\n?\s*```\s*\Z", re.S)

#: Ollama-style envelopes that wrap the real answer in a known field.
_ENVELOPE_FIELDS = ("response", "content", "message", "text", "output")


class RecoveryAmbiguous(Exception):
    """More than one plausible reading. Never guess -- fail the batch."""


def _try(text: str):
    try:
        return json.loads(text), True
    except (TypeError, ValueError, RecursionError):
        return None, False


def _strip_fence(text: str) -> str | None:
    """Remove exactly ONE unambiguous markdown fence."""
    m = _FENCE.match(text)
    if not m:
        return None
    if text.count("```") != 2:
        # more than one fence: which block is the answer? refuse.
        raise RecoveryAmbiguous("multiple markdown fences")
    return m.group("body")


def _unwrap_envelope(obj):
    """Unwrap a known response envelope, e.g. {"response": "[...]"}.

    Only when EXACTLY ONE recognized field carries content. An envelope with
    both `content` and `reasoning` populated is fine -- reasoning is ignored --
    but two different *content* fields is ambiguous.
    """
    if not isinstance(obj, dict):
        return None
    present = [f for f in _ENVELOPE_FIELDS
               if isinstance(obj.get(f), (str, list)) and obj.get(f)]
    if not present:
        return None
    if len(present) > 1:
        raise RecoveryAmbiguous(
            f"multiple response fields populated: {present}")
    inner = obj[present[0]]
    if isinstance(inner, list):
        return inner
    parsed, ok = _try(inner)
    return parsed if ok else None


def _isolate_single_array(text: str):
    """Pull out one complete top-level JSON array when there is exactly one.

    Handles prose before/after the answer. Refuses when several candidate
    arrays exist, because choosing between them is a clinical decision.
    """
    starts = [i for i, c in enumerate(text) if c == "["]
    if not starts:
        return None
    found = []
    for s in starts:
        depth, in_str, esc = 0, False, False
        for i in range(s, len(text)):
            c = text[i]
            if in_str:
                if esc:
                    esc = False
                elif c == "\\":
                    esc = True
                elif c == '"':
                    in_str = False
                continue
            if c == '"':
                in_str = True
            elif c == "[":
                depth += 1
            elif c == "]":
                depth -= 1
                if depth == 0:
                    parsed, ok = _try(text[s:i + 1])
                    if ok and isinstance(parsed, list) and parsed:
                        found.append(parsed)
                    break
    if not found:
        return None
    if len(found) > 1:
        # Identical repeats are the same answer emitted twice -- safe.
        first = json.dumps(found[0], sort_keys=True)
        if all(json.dumps(f, sort_keys=True) == first for f in found):
            return found[0]
        raise RecoveryAmbiguous(
            f"{len(found)} different JSON arrays in one response")
    return found[0]


def recover_json(raw: str) -> tuple[object | None, str]:
    """Return (parsed, how). `parsed` is None when nothing safe was found.

    Raises RecoveryAmbiguous when several readings are possible.
    """
    if raw is None:
        return None, "none"
    text = str(raw)
    if not text.strip():
        return None, "empty"

    parsed, ok = _try(text)
    if ok:
        inner = _unwrap_envelope(parsed)
        if inner is not None:
            return inner, "envelope"
        return parsed, "clean"

    body = _strip_fence(text)
    if body is not None:
        parsed, ok = _try(body)
        if ok:
            inner = _unwrap_envelope(parsed)
            return (inner, "fence+envelope") if inner is not None else (parsed, "fence")

    isolated = _isolate_single_array(text)
    if isolated is not None:
        return isolated, "isolated_array"

    return None, "unrecoverable"


def classify_failure(raw: str | None, error: str = "") -> str:
    """Bucket a failed response for the run manifest.

    Classification drives retry/split policy, so it must describe the SHAPE of
    the failure rather than guess at a cause.
    """
    e = (error or "").lower()
    text = str(raw or "")
    if not text.strip():
        return "empty_response"
    if "```" in text:
        return "markdown_fence"
    if "unterminated string" in e:
        return "truncated_string"
    if "expecting value" in e:
        return "prose_or_non_json"
    if "expecting ','" in e or "delimiter" in e:
        return "delimiter_or_truncated_array"
    if "extra data" in e:
        return "multiple_objects"
    if "unknown finding_id" in e or "work id" in e:
        return "identity_failure"
    if "schema" in e:
        return "schema_violation"
    return "other"
