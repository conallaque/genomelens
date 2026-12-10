# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The modeled total on the rendered report (project decision, 2026-09-24).

The modeled value of all findings leads the hero banner under its own state,
never under the qualified headline's role, and the economics section lists
every row behind it. The parity audit checks each printed copy. Synthetic
inputs only (the reference scenario with one pooled APOE finding).
"""
from __future__ import annotations

import re

import pytest

from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
from econ.parameters.params import ICER_BENCHMARK_RANGE


@pytest.fixture(scope="module")
def built():
    from tools.econ_reference_scenario import POOLED_APOE, artifacts, build
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        b = build(apoe_genotype=POOLED_APOE)
        arts = dict(artifacts(b))
    finally:
        set_active_mode(prev)
    return b, arts


def _mt(b):
    mt = getattr(b["payload"], "modeled_total", None) or {}
    assert mt.get("available"), "anti-vacuity: the scenario produces a modeled total"
    return mt


def _expected_labels(mt):
    """The badge each tile MUST carry, derived from the rows' own inputs, not
    read back from the adapter (2026-09-27). The evidence-supported value is
    evidence-qualified when every row it sums has no assumption-tier input
    (the scenario's age is observed, so none carries the stated-age input);
    the research value is assumption-driven because every row it sums has at
    least one."""
    from econ.modeled_total import EVIDENCE_SUPPORTED, RESEARCH
    rows = [r for k in ("conditions", "drug_response", "decisions")
            for r in mt.get(k) or ()]
    ev = [r for r in rows if r["status"] in EVIDENCE_SUPPORTED]
    res = [r for r in rows if r["status"] in RESEARCH]
    assert ev and res, "anti-vacuity: both tiles are populated"
    assert all(i.get("tier") != "assumption" for r in ev for i in r["inputs"])
    assert all(any(i.get("tier") == "assumption" for i in r["inputs"])
               for r in res)
    return {"d:MODELED_ON_SOURCED": ("EVIDENCE-QUALIFIED" + (
                " · TRUE ZERO" if not float(mt["evidence_supported_value"]) else "")),
            "d:MODELED_ON_DEFAULTS": "ASSUMPTION-DRIVEN SCENARIO"}


def test_the_evidence_supported_value_is_on_the_banner_with_its_state(built):
    """project evidence brief, 2026-09-25 (supersedes the 2026-09-24 'modeled
    total leads'): the banner shows the evidence-supported value, the
    research value beside it, and never their sum."""
    b, arts = built
    mt = _mt(b)
    html = arts["report.html"]
    i = html.find("Evidence-supported value of the findings")
    assert i >= 0
    tile = re.sub(r"<[^>]+>", "", html[i: i + 2000])
    # the classification its rows' inputs require (2026-09-27), not a blanket
    # "MODELED, UNRESOLVED" and not whatever the adapter happens to return
    want = _expected_labels(mt)["d:MODELED_ON_SOURCED"]
    assert want in tile
    assert "UNRESOLVED" not in tile.split("Research value")[0]
    # and it is the reconciled headline, the same number
    head = b["qualified"].reconciliation()["headline_value"]
    assert head == pytest.approx(float(mt["evidence_supported_value"]), abs=0.01)
    v = float(mt["evidence_supported_value"])
    assert f'{"-" if v < 0 else ""}${abs(v):,.0f}' in tile
    assert "Modeled value of all findings" not in tile
    assert 'data-econ-key="d:MODELED_TOTAL"' not in html


def test_the_modeled_total_never_takes_the_headline_role(built):
    _b, arts = built
    for h in arts.values():
        for m in re.finditer(r"<span ([^>]*data-econ-key=\"d:MODELED_[^\"]*\"[^>]*)>", h):
            assert 'data-econ-role="headline"' not in m.group(1)
            assert 'data-econ-he="yes"' not in m.group(1)


def test_every_modeled_anchor_is_digit_free(built):
    _b, arts = built
    keys = set()
    for h in arts.values():
        keys |= set(re.findall(r'data-econ-key="(d:MODELED_[^"]*)"', h))
    assert "d:MODELED_ON_SOURCED" in keys                # anti-vacuity
    assert not any(re.search(r"\d", k) for k in keys), keys


def test_the_section_lists_rows_and_what_was_left_out(built):
    b, arts = built
    mt = _mt(b)
    html = arts["report.html"]
    assert 'id="modeled-total"' in html
    for c in mt.get("conditions") or ():
        assert str(c["condition"]) in html
    assert "Not in the total, and why" in html


def test_parity_passes_with_the_modeled_total_on_the_page(built):
    from tools import econ_parity as ep
    b, arts = built
    a = ep.audit(b, arts)
    assert a["unmatched"] == [], a["unmatched"][:3]
    for gate in ("ENTITY_LEVEL_PARITY", "SIGN_SENSITIVE_PARITY", "RATIO_PARITY"):
        assert a["gates"][gate] == "PASS", (gate, a["failures"][:3])


def _figure_style(html, key):
    """The inline style of the element that directly holds `key`'s figure."""
    m = re.search(r'<div style="([^"]*)"><span data-econ-key="' + re.escape(key)
                  + '"', html)
    assert m, key
    return m.group(1)


def test_both_figures_sit_side_by_side_at_the_same_size(built):
    """Owner, 2026-09-25: the evidence-supported and research values are
    shown at equal size, each under its own state, in the banner and in the
    section."""
    b, arts = built
    mt = _mt(b)
    assert mt["evidence_supported_value"] and mt["research_value"], "anti-vacuity"
    html = arts["report.html"]
    m = re.search(r'<section class="econ-section" id="modeled-total".*?</section>',
                  html, re.S)
    section, hero = m.group(0), html[:m.start()] + html[m.end():]
    for part in (hero, section):
        assert (_figure_style(part, "d:MODELED_ON_SOURCED")
                == _figure_style(part, "d:MODELED_ON_DEFAULTS"))
        want = _expected_labels(mt)
        for key in ("d:MODELED_ON_SOURCED", "d:MODELED_ON_DEFAULTS"):
            row = re.search(r'data-econ-row="[^"]*' + re.escape(key)
                            + r'[^"]*">(.*?)</div></div>', part, re.S)
            # each under the state its own rows' inputs require (2026-09-27)
            text = re.sub(r"<[^>]+>", "", row.group(1)) if row else ""
            assert row and want[key] in text, (key, text[:200])
            if key == "d:MODELED_ON_DEFAULTS":
                assert "EVIDENCE-QUALIFIED" not in text


def test_no_rendered_figure_is_the_sum_of_the_two(built):
    """Every money figure on the page is anchored (the parity audit), so the
    sum can appear only as an anchored figure. The one allowed is the PREPARE
    comparison, the per-drug rows' own sum, which equals the total here only
    because this scenario's value is all per-drug."""
    b, arts = built
    mt = _mt(b)
    total = float(mt["evidence_supported_value"]) + float(mt["research_value"])
    assert mt["research_value"], "anti-vacuity: the sum differs from each part"
    printed = f'{"-" if total < 0 else ""}${abs(total):,.0f}'
    for name, h in arts.items():
        for m in re.finditer(r'<span data-econ-key="([^"]+)"[^>]*>([^<]*)</span>', h):
            if m.group(2).strip() == printed:
                assert m.group(1) == "d:MODELED_PREPARE_SUM", (name, m.group(1))


def test_the_sunk_test_figure_is_anchored_beside_the_evidence_value(built):
    b, arts = built
    mt = _mt(b)
    assert mt["sequencing_sunk"] and mt["test_cost_charged"] == 0.0
    assert mt["value_net_of_test"] == pytest.approx(
        mt["evidence_supported_value"] - mt["test_cost"], abs=0.01)
    html = arts["report.html"]
    assert html.count('data-econ-key="d:MODELED_NET_OF_TEST"') == 2


def test_the_higher_threshold_figures_sit_beside_never_instead(built):
    """Owner, 2026-09-25: $150,000 per QALY, the upper end of ICER's range (a nominal figure in current dollars, so still $150,000 in
    the 2026 price year, D-038), shown beside the engine's threshold, each figure recomputed in full, anchored, never the lead."""
    b, arts = built
    mt = _mt(b)
    alt = mt["at_alt_wtp"]
    assert alt["wtp"] == ICER_BENCHMARK_RANGE[1] == 150_000.0
    assert alt["evidence_supported_value"] > mt["evidence_supported_value"]
    html = arts["report.html"]
    assert html.count('data-econ-key="d:MODELED_ON_SOURCED_ALT"') == 2
    assert _figure_style(html, "d:MODELED_ON_SOURCED") != ""
