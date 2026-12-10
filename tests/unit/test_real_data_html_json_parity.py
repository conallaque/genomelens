# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HTML must carry every analytical claim the JSON payload carries.

Run against the REAL public samples, not only synthetic fixtures. The
renderer takes the payload and nothing else, so it cannot invent a finding
-- that direction is structural. What these tests police is the other
direction: silent omission, and undeclared suppression.
"""
from __future__ import annotations

import os
import pathlib

import pytest

from report.hormone_html import render_hormone_html
from wellness.hormone_payload import SUPPRESSED_IN_HTML, build_payload

sys_path = pathlib.Path(__file__).resolve().parents[2]
CACHE = pathlib.Path(os.environ.get(
    "GENOMELENS_PUBVAL_CACHE",
    str(pathlib.Path.home() / ".cache" / "genomelens" / "pubval")))

pytest.importorskip("fitz")

import sys                                                     # noqa: E402
sys.path.insert(0, str(sys_path))
from validation.real_data_parity import (SAMPLES, build_one,   # noqa: E402
                                         parity_failures)

#: Frozen payload + HTML for each real sample, committed so this check is
#: reproducible. The live cache lives in a SESSION-SCOPED temp directory,
#: so keying the tests on it alone meant they passed once, on one machine,
#: and skipped silently everywhere else forever after -- a validated claim
#: nobody but that session could reproduce.
FROZEN = pathlib.Path(__file__).resolve().parents[2] / "validation" / "PARITY_ARTIFACTS"

_HAVE_REAL = CACHE.exists()
_HAVE_FROZEN = FROZEN.exists()
real_only = pytest.mark.skipif(
    not (_HAVE_REAL or _HAVE_FROZEN),
    reason="neither the live public cache nor the frozen parity artifacts "
           "are present")


def _payload_and_html(spec):
    """Live cohort when available, otherwise the committed artifacts."""
    import json
    if _HAVE_REAL:
        return build_one(spec)
    sid = spec["sample_id"]
    payload = json.loads((FROZEN / f"{sid}.payload.json").read_text())
    html_path = FROZEN / f"{sid}.report.html"
    # The rendered HTML half of the frozen pair was never committed: `*.html` is git-ignored, so only the
    # payloads reached the repository and these tests failed on every fresh checkout. The renderer takes the
    # payload and nothing else (see the module docstring), so the same HTML is re-rendered from the committed
    # payload when the file is absent; it equals the saved file apart from its trailing newline.
    html = html_path.read_text() if html_path.exists() else render_hormone_html(payload) + "\n"
    return payload, html


@real_only
@pytest.mark.parametrize("spec", SAMPLES, ids=[s["sample_id"] for s in SAMPLES])
def test_real_sample_html_carries_every_json_claim(spec) -> None:
    payload, html = _payload_and_html(spec)
    bad = parity_failures(payload, html)
    assert bad == [], (
        f"{spec['sample_id']}: {len(bad)} payload claim(s) missing from "
        f"HTML:\n  " + "\n  ".join(bad[:10]))


@real_only
@pytest.mark.parametrize("spec", SAMPLES, ids=[s["sample_id"] for s in SAMPLES])
def test_real_sample_html_introduces_no_new_rsid(spec) -> None:
    """HTML must not name a locus the payload does not."""
    import re
    payload, html = _payload_and_html(spec)
    known = {g["rsid"] for g in payload["genotypes"]}
    known |= {r["rsid"] for r in payload["reconciliation"]}
    rendered = set(re.findall(r"\brs\d+\b", html))
    assert rendered <= known, f"HTML invented loci: {rendered - known}"


@real_only
@pytest.mark.parametrize("spec", SAMPLES, ids=[s["sample_id"] for s in SAMPLES])
def test_real_sample_html_introduces_no_new_numeric_value(spec) -> None:
    """Every marker value shown must come from the payload."""
    import re
    payload, html = _payload_and_html(spec)
    allowed = set()
    for m in payload["measured_markers"]:
        allowed |= {str(m["value"]), str(m["reference_low"]),
                    str(m["reference_high"])}
    body = html.split("<h3>Measured markers</h3>")[1].split("</table>")[0]
    shown = set(re.findall(r">(-?\d+\.?\d*)<", body))
    assert shown <= allowed, f"HTML shows values absent from payload: {shown - allowed}"


def test_every_suppression_states_a_reason() -> None:
    assert SUPPRESSED_IN_HTML
    for key, reason in SUPPRESSED_IN_HTML.items():
        assert reason.strip(), f"{key} suppressed without a reason"


def test_partial_concordance_is_not_a_causal_claim() -> None:
    """The §6 requirement, enforced in both renderers."""
    from types import SimpleNamespace
    m = SimpleNamespace(original_label="Testosterone", value=536.0,
                        unit="ng/dL", reference_low=249.0,
                        reference_high=836.0,
                        provenance=SimpleNamespace(value="measured"),
                        source_file="f", source_page=1, parser_confidence=1.0)
    payload = build_payload(
        sample_id="X", markers={"testosterone_total": m}, genotypes={},
        reconciliation=[{"rsid": "rs1", "trait": "total testosterone",
                         "state": "PARTIALLY_CONCORDANT", "reason": "r"}],
        phenoage={"status": "PHENOAGE_UNAVAILABLE"}, subject_sex="male")
    r = payload["reconciliation"][0]
    assert "NOT evidence that the genotype produced" in r["state_meaning"]
    assert "NOT a demonstrated genetic effect" in r["interpretation_limit"]
    html = render_hormone_html(payload)
    assert "NOT evidence that the genotype produced" in html
    assert "NOT a demonstrated genetic effect" in html


# ── mis-attribution: the failure the old checker could not see ──────────
#
# `want()` used to search the WHOLE document. Every string was present in
# a swapped render, so parity held while the HTML said rs1 -> DISCORDANT
# and the JSON said rs1 -> CONCORDANT. These are the negative tests that
# would have caught it.

class _Marker:
    original_label = "Testosterone"
    value = 536.0
    unit = "ng/dL"
    reference_low = 249.0
    reference_high = 836.0
    provenance = type("P", (), {"value": "measured"})()
    source_file = "f"
    source_page = 1
    parser_confidence = 1.0


def _payload(reconciliation):
    return build_payload(
        sample_id="SWAPTEST", markers={"testosterone_total": _Marker()},
        genotypes={}, reconciliation=reconciliation,
        phenoage={"status": "PHENOAGE_UNAVAILABLE"}, subject_sex="male")


_TRUTH = [
    {"rsid": "rs1", "trait": "total testosterone",
     "state": "CONCORDANT", "reason": "measured value agrees"},
    {"rsid": "rs2", "trait": "estradiol",
     "state": "DISCORDANT", "reason": "measured value disagrees"},
]


def test_a_correct_render_has_no_parity_failures() -> None:
    p = _payload(_TRUTH)
    assert parity_failures(p, render_hormone_html(p)) == []


def test_states_swapped_between_findings_is_caught() -> None:
    """rs1 and rs2 exchange their states. Both strings still occur in the
    document, so a substring search sees nothing wrong."""
    swapped = [
        {**_TRUTH[0], "state": "DISCORDANT", "reason": _TRUTH[1]["reason"]},
        {**_TRUTH[1], "state": "CONCORDANT", "reason": _TRUTH[0]["reason"]},
    ]
    truth = _payload(_TRUTH)
    assert parity_failures(truth, render_hormone_html(_payload(swapped))), \
        "a swapped render passed parity"


def test_findings_rendered_out_of_order_is_caught() -> None:
    truth = _payload(_TRUTH)
    reordered = _payload([_TRUTH[1], _TRUTH[0]])
    assert parity_failures(truth, render_hormone_html(reordered)), \
        "a reordered render passed parity"


def test_a_reason_moved_to_the_wrong_finding_is_caught() -> None:
    moved = [
        {**_TRUTH[0], "reason": _TRUTH[1]["reason"]},
        {**_TRUTH[1], "reason": _TRUTH[0]["reason"]},
    ]
    truth = _payload(_TRUTH)
    assert parity_failures(truth, render_hormone_html(_payload(moved))), \
        "a render with reasons on the wrong findings passed parity"


def test_every_finding_block_is_addressable() -> None:
    """Scoping depends on the anchors existing."""
    import re
    html = render_hormone_html(_payload(_TRUTH))
    assert len(re.findall(r'data-id="', html)) == len(_TRUTH)
    assert len(re.findall(r'data-trait="', html)) == len(_TRUTH)
