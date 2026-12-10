# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The expected value of sequencing is shown as its two parts, each under its provenance label (inventory HV-29).

The engine computes `gross = secondary_findings_value + pgx_incremental_value` and both parts were emitted; the pages printed only the gross
(and the pooled panel only the pharmacogenomic part, unlabeled). A reader could not tell how much of "expected value, averaged over
everyone" rests on an unsourced assumption: the pharmacogenomic part is an assumption-tier parameter with no citation. The project's ruling of
2026-11-29 ("fix ALL hidden values that are calculated"; "visible but marked") puts both parts under the gross, each with its provenance
label and, in small text, its basis. The gross, the net and every headline are unchanged: the parts only say what the gross is made of.
Synthetic reference scenario only.
"""
from __future__ import annotations

import html as _html
import json
import re

import pytest

from core import provenance_labels as pl
from econ.methods import decision as ed
from econ.parameters import params as ep
from report import renderers
from report.findings_first import render_page_seven
from report.payload import WGS_COMPONENT_PROVENANCE, payload_to_json, wgs_component_provenance
from report.validate import validate_payload


def _text(h: str) -> str:
    h = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", h, flags=re.S | re.I)
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


@pytest.fixture(scope="module")
def built():
    from tools.econ_reference_scenario import build
    return build()


def test_each_part_has_its_label_and_basis_and_the_engines_parts_make_the_gross():
    w = ed.wgs_marginal_value()
    assert "component_provenance" not in w, "the engine carries the values; the words are the report's (the engine imports nothing from the product)"
    prov = wgs_component_provenance(w)
    assert prov["secondary_findings"]["label"] == pl.CALCULATED_FROM_PUBLISHED
    assert prov["pharmacogenomics"]["label"] == pl.ESTIMATED
    for part in prov.values():
        assert pl.is_label(part["label"]) and part["basis"].strip() and "$" not in part["basis"]
    assert "unsourced" in prov["pharmacogenomics"]["basis"] and "assumption" in prov["pharmacogenomics"]["basis"]
    assert "PMID 28033366" in prov["pharmacogenomics"]["basis"]
    assert w["secondary_findings_value"] > 0 and w["pgx_incremental_value"] > 0, "anti-vacuity: both parts carry a value"
    assert abs(w["secondary_findings_value"] + w["pgx_incremental_value"] - w["gross_expected_value"]) <= 1


def test_the_pharmacogenomic_label_cannot_go_stale():
    """`Estimated` is right only while the per-person value is an unsourced assumption. If it is ever sourced this fails, and the label is
    reviewed (it would become `Calculated from published data` or `Published`) instead of going on saying the value is unsourced."""
    param = ep.get("pgx_value_per_person")
    assert param.tier == "assumption" and not param.citation
    assert WGS_COMPONENT_PROVENANCE["pharmacogenomics"]["label"] == pl.ESTIMATED


def test_the_payload_carries_the_parts_and_they_make_the_gross(built):
    t = built["payload"].testing_decision
    assert t.prospective_secondary_findings_value > 0 and t.prospective_pgx_incremental_value > 0
    assert abs(t.prospective_secondary_findings_value + t.prospective_pgx_incremental_value - t.prospective_gross_expected_value) <= 1
    assert set(t.prospective_component_provenance) == {"secondary_findings", "pharmacogenomics"}
    j = json.loads(payload_to_json(built["payload"]))["testing_decision"]
    assert j["prospective_secondary_findings_value"] == t.prospective_secondary_findings_value
    assert j["prospective_component_provenance"]["pharmacogenomics"]["label"] == "Estimated"


def test_page_seven_prints_both_parts_under_the_gross_each_beside_its_label(built):
    p = built["payload"]
    t = p.testing_decision
    html = render_page_seven(p)
    text = _text(html)
    gross, sec, pgx = (f"${round(v):,}" for v in (t.prospective_gross_expected_value, t.prospective_secondary_findings_value,
                                                    t.prospective_pgx_incremental_value))
    i_gross = text.index("Expected value, averaged over everyone")
    i_sec = text.index("from secondary findings")
    i_pgx = text.index("from pharmacogenomics")
    assert i_gross < i_sec < i_pgx < text.index("Extra cost over an array"), "the parts sit under the gross and above the cost"
    assert gross in text[i_gross:i_sec] and sec in text[i_sec:i_pgx] and pgx in text[i_pgx:text.index("Extra cost over an array")]
    # the label is on the row itself, in words, ahead of the value
    assert text.index(pl.CALCULATED_FROM_PUBLISHED, i_sec) < text.index(sec, i_sec)
    assert text.index(pl.ESTIMATED, i_pgx) < text.index(pgx, i_pgx)
    assert "unsourced per-person value of pharmacogenomic information" in text
    assert 'data-prov="computed"' in html and 'data-prov="estimated"' in html
    assert "title=" not in html and "<details" not in html


def test_the_pooled_panel_prints_the_same_two_parts_in_the_engines_words():
    w = ed.wgs_marginal_value()
    html = renderers._render_wgs_decision(w)
    text = _text(html)
    for key, name in (("secondary_findings", "of which secondary findings"), ("pharmacogenomics", "of which pharmacogenomics")):
        part = WGS_COMPONENT_PROVENANCE[key]
        i = text.index(name)
        assert part["label"] in text[i:i + 700] and part["basis"] in text, key
    assert "(mostly already on your array)" in text
    assert f"${w['secondary_findings_value']:,}" in text and f"${w['pgx_incremental_value']:,}" in text
    assert "title=" not in html and "<details" not in html


def test_a_result_built_without_the_split_prints_no_part_rows(built):
    """A payload (or an engine dict) with no provenance for the parts prints none of them: a part is never shown without its label."""
    p = built["payload"]
    saved = p.testing_decision.prospective_component_provenance
    p.testing_decision.prospective_component_provenance = {}
    try:
        assert "from secondary findings" not in _text(render_page_seven(p))
    finally:
        p.testing_decision.prospective_component_provenance = saved
    w = {k: v for k, v in ed.wgs_marginal_value().items() if k not in ("secondary_findings_value", "pgx_incremental_value")}
    assert "of which secondary findings" not in _text(renderers._render_wgs_decision(w))
    assert wgs_component_provenance({}) == {} and wgs_component_provenance(None) == {}


def test_the_validator_refuses_parts_that_do_not_add_up_to_the_gross(built):
    p = built["payload"]
    from report.validate import Severity
    assert not [e for e in validate_payload(p) if e["check"] == "Prospective WGS parts"]
    t = p.testing_decision
    saved = t.prospective_secondary_findings_value
    t.prospective_secondary_findings_value = saved + 500.0
    try:
        errs = [e for e in validate_payload(p) if e["check"] == "Prospective WGS parts"]
        assert errs and all(e["severity"] == Severity.ERROR for e in errs)
        assert "do not add up to the gross" in errs[0]["detail"]
    finally:
        t.prospective_secondary_findings_value = saved


def test_the_gross_the_net_and_the_headline_are_unchanged_by_showing_the_parts(built):
    """The parts say what the gross is made of; they add nothing to it. The gross is still the engine's, and net = gross - extra cost."""
    t = built["payload"].testing_decision
    assert abs(t.prospective_gross_expected_value - t.incremental_chip_to_wgs_cost - t.prospective_net_expected_value) <= 5


def test_page_seven_passes_payload_purity_and_the_economics_pages_pass_parity(built):
    """The two part figures are values the payload carries (the renderer computes nothing), and the labeled pooled panel is not an
    unmatched figure on the economics pages."""
    from report.findings_first import render_findings_first
    from tools import econ_parity as ep_audit
    from tools.econ_reference_scenario import artifacts
    payload = json.loads(payload_to_json(built["payload"]))
    ff = render_findings_first(built["payload"])
    pur = ep_audit.purity(payload, ff)
    assert pur["not_in_payload"] == [], pur["not_in_payload"][:3]
    arts = dict(artifacts(built))
    arts.pop("economics-findings-first.html", None)
    a = ep_audit.audit(built, arts, detail={"economics-findings-first.html": ff})
    assert a["unmatched"] == [], a["unmatched"][:3]
    for gate in ("ENTITY_LEVEL_PARITY", "SIGN_SENSITIVE_PARITY", "RATIO_PARITY"):
        assert a["gates"][gate] == "PASS", gate
