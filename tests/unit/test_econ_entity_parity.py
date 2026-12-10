# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""P6: parity matches ENTITIES, not values.

Every canonical economic figure in the rendered artifacts is anchored to one
canonical entity (`report/econ_anchor.py`), and `tools/econ_parity.py` checks
what the reader sees against that entity: value, sign, unit, quantity,
beneficiary, qualification, headline eligibility, the state badge in the
figure's own row, and every ratio and probability.

Each negative test builds a real artifact -- the §62 reference scenario, its
pooled variant, or the qualified fixture of tools/econ_gates -- applies ONE
corruption, and asserts the audit fails with that corruption's own reason and
gate. Corruptions of what the reader sees leave every `data-econ-*` attribute
intact, so a pass cannot come from the anchor agreeing with itself.
Synthetic inputs only.
"""
from __future__ import annotations

import html as _html
import re

import pytest

from report import econ_anchor as ea
from tools import econ_parity as ep

_ANCHOR = re.compile(r'<(span|tspan) (data-econ-key="[^"]*"[^>]*)>(.*?)</\1>',
                     re.S)


def _attrs(s: str) -> dict:
    return dict(re.findall(r'([\w-]+)="([^"]*)"', s))


def _anchors(html: str, **want) -> list:
    """Anchor matches whose attributes carry `want` (data_econ_q=... form)."""
    want = {k.replace("_", "-"): v for k, v in want.items()}
    return [m for m in _ANCHOR.finditer(html)
            if all(_attrs(m.group(2)).get(k) == v for k, v in want.items())]


def _set_text(html: str, m, text: str) -> str:
    """Change what the reader sees inside one anchor; attributes untouched."""
    return (html[:m.start()] + f"<{m.group(1)} {m.group(2)}>{text}"
            f"</{m.group(1)}>" + html[m.end():])


def _set_attr(html: str, m, name: str, value: str) -> str:
    a = re.sub(rf'{name}="[^"]*"', f'{name}="{value}"', m.group(2), count=1)
    return (html[:m.start()] + f"<{m.group(1)} {a}>{m.group(3)}"
            f"</{m.group(1)}>" + html[m.end():])


def _codes(a) -> set:
    return {f["code"] for f in a["failures"]}


def _gates(a) -> dict:
    return a["gates"]


def _clean(a):
    assert a["unmatched"] == [], [
        (r["artifact"], r["kind"], r.get("reason"), r["context"][40:160])
        for r in a["unmatched"]]
    assert a["failures"] == [], a["failures"][:5]
    assert a["unrendered_results"] == [] and a["unrendered_ratios"] == []
    assert set(a["gates"].values()) == {"PASS"}, a["gates"]


# ── fixtures ────────────────────────────────────────────────────────────────

@pytest.fixture(scope="module")
def ref():
    from report.findings_first import render_findings_first
    from tools.econ_reference_scenario import artifacts, build
    b = build()
    return b, artifacts(b), {
        "economics-findings-first.html": render_findings_first(b["payload"])}


@pytest.fixture(scope="module")
def pooled():
    """The scenario plus one APOE genotype, so a finding enters the pool and
    the same producers render the pooled NMB, its interval, the ICER and the
    probabilities."""
    import econ.params as _ep
    from report.findings_first import render_findings_first
    from tools.econ_reference_scenario import POOLED_GENE, artifacts, build
    # A NEGATIVE LOWER BOUND, ON PURPOSE. Since 2026-10-14 the test's list
    # price is held fixed in the PSA (HEMA 3.6.4), and at the registered list
    # price the interval no longer crosses zero. Charging the test at its
    # registered high price puts the bound back below zero, so the
    # negative-sign path below stays exercised. A registry value, not a new one.
    # In 2026 dollars (D-038) the high price alone leaves the bound at +$336, and the discount rate at its registered high end (5%)
    # still leaves +$73 now that the rate reaches the protocol's window cost as well as its benefit (2026-11-16; it gave -$137 while
    # the window cost stayed at 3%). So the personal horizon is also set to its registered high end (30 years, the uncertainty
    # register's S_HORIZON_HIGH), which gives -$3,069: registry values, not new ones.
    # A18 (2026-11-24): BRCA1's penetrance is read from the per-gene table (0.83) in place of the unsupported x0.4 shrink, which raises the
    # pooled value about 2.4 times and lifts that bound to +$946. The cancer QALY loss at its registered low end (0.8 QALYs per case,
    # against 2.5) puts it back below zero (-$2,794): a registry value again, and the only reason for it is that this fixture exists to
    # exercise the negative-sign path.
    with _ep.overridden({"cost_wgs": _ep.get("cost_wgs").high, "discount_rate": _ep.get("discount_rate").high,
                         "horizon_years_personal": _ep.get("horizon_years_personal").high,
                         "qaly_loss_cancer": _ep.get("qaly_loss_cancer").low}):
        b = build(pooled_gene=POOLED_GENE)
        # Released as a qualified pooled result would release them, so every
        # ratio is exercised; the default -- withheld -- is tested separately.
        b["payload"].uncertainty.probability_claims_qualified = True
        return b, artifacts(b), {
            "economics-findings-first.html": render_findings_first(b["payload"])}


def _qualified_page(q) -> str:
    from report.payload import build_report_payload
    from report.renderers import (build_qualified_economics_html,
                                  render_canonical_economic_summary)
    p = build_report_payload({}, {}, {}, {})
    p.qualified_economics = q.as_dict()
    return ("<html><body>" + build_qualified_economics_html(q)
            + render_canonical_economic_summary(p) + "</body></html>")


@pytest.fixture(scope="module")
def qualified():
    """tools/econ_gates' constructed qualified set: a reconciled $800
    headline, an assumption-tier row, two other-arm values and a VOI figure,
    rendered through the ledger and the canonical summary."""
    from tools.econ_gates import _qualified_fixture
    q = _qualified_fixture()
    built = {"qualified": q, "payload": {"qualified_economics": q.as_dict()}}
    return built, {"report.html": _qualified_page(q)}


def _audit(run, **arts):
    b, a, d = run
    return ep.audit(b, dict(a, **arts), detail=d)


# ── the unmodified artifacts pass, and the checks are not vacuous ──────────

def test_the_reference_artifacts_pass_every_gate(ref):
    a = _audit(ref)
    _clean(a)
    for name in ("report.html", "economic_analysis.html", "economics.html"):
        assert a["artifacts"][name]["CANONICAL"] > 0, name
    # 2026 dollars (D-038): CYP2C19's "$-154" is now "$-152" (-154.08 -> -152.17) and its "$48" cost offset "$50": the clopidogrel event cost
    # (a CY2024 Medicare figure) is restated 2024 -> 2026, x1.05095; the $200 test cost and the other terms carry no year and do not move.
    # The ledger wrote a negative as "$-152" (it was "$-154" until CYP2C19 moved to a lifetime event on 2026-10-15, and "$-5" until its
    # inputs were read from sources on 2026-10-14), which the old pattern did not see at all; it is now an anchored, sign-checked
    # figure. Since 2026-11-15 the qualified panel uses the shared formatter (core.format.money), so the ledger writes "-$152" like
    # the rest of the report and no artifact carries the "$-" spelling; test_2c keeps the auditor reading it in older artifacts.
    # Review Q10 (2026-11-22): the NPV moved to the personal sheet's 10-year convention, its benefit discounted at the 5-year
    # midpoint instead of 1.5 years, so "-$152" (-152.17) is now "-$157" (-200 + 50 / 1.03^5 = -156.87).
    b, arts, _d = ref
    rep = arts["report.html"]
    g = rep.index("G. Qualification ledger")
    assert [m for m in _anchors(rep, data_econ_q="NPV_BENEFIT_MINUS_SPEND")
            if m.start() > g and m.group(3) == "-$157"]
    assert any(f["value"] == -157.0 for f in ep.figures(rep))
    for name, h in arts.items():
        assert not re.search(r"\$-\d", h), name


def test_no_anchor_writes_a_digit_into_the_markup(ref):
    """Raw-HTML checkers (report/production_parity.py) look for a value's
    digits inside a row. An anchor must not hand them a copy."""
    b, arts, _d = ref
    for h in arts.values():
        for m in _ANCHOR.finditer(h):
            a = _attrs(m.group(2))
            for k in ("data-econ-key", "data-econ-he", "data-econ-fmt",
                      "data-econ-state", "data-econ-qual", "data-econ-unit",
                      "data-econ-arm", "data-econ-ben"):
                assert not re.search(r"\d", a.get(k, "")), (k, a.get(k))
            assert "data-econ-v" not in a


def test_the_pooled_variant_passes_and_exercises_every_ratio(pooled):
    a = _audit(pooled)
    _clean(a)
    b, arts, detail = pooled
    everything = "".join(arts.values()) + "".join(detail.values())
    shown = {_attrs(m.group(2))["data-econ-q"]
             for m in _ANCHOR.finditer(everything)}
    assert {"P_COST_EFFECTIVE", "P_COST_SAVING", "ICER", "ROI",
            "PSA_NMB_CI_LOW", "PSA_NMB_CI_HIGH", "NMB", "ΔCost",
            "ΔQALY", "ΔLY"} <= shown, shown
    fmts = {_attrs(m.group(2))["data-econ-fmt"]
            for m in _ANCHOR.finditer(everything)}
    assert {"usd", "num", "pct", "count_of", "ratio_to_one"} <= fmts
    assert a["artifacts"]["economics-findings-first.html"]["RATIO"] > 0
    # A negative canonical bound is rendered and checked with its sign.
    assert _anchors(everything, data_econ_q="PSA_NMB_CI_LOW")
    assert b["payload"].uncertainty.nmb_ci_low < 0


def test_the_qualified_headline_is_anchored_eligible_and_verified(qualified):
    built, arts = qualified
    a = ep.audit(built, arts)
    _clean(a)
    heads = _anchors(arts["report.html"], data_econ_q="HEADLINE")
    assert heads and all(_attrs(m.group(2))["data-econ-he"] == "yes"
                         and _attrs(m.group(2)).get("data-econ-role")
                         == "headline" for m in heads)
    assert _anchors(arts["report.html"], data_econ_q="RESIDUAL")


def test_the_hero_headline_tile_is_anchored(monkeypatch):
    """The main report's headline tile, released by a qualified headline."""
    import econ.qualified_surface as qs
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from report.renderers import build_html_report
    from tools.econ_gates import _qualified_fixture
    q = _qualified_fixture()
    monkeypatch.setattr(qs, "collect", lambda **_k: q)
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        html = build_html_report(
            tier1_results=[], apoe_genotype=None, ai_results={},
            exec_summary=None, dna_filepath="/synthetic/q.vcf.gz",
            no_ai=True, model="none", economics_result={},
            voi_result={"available": True,
                        "risk_adjusted": {"available": True}})
    finally:
        set_active_mode(prev)
    built = {"qualified": q, "payload": {"qualified_economics": q.as_dict()}}
    a = ep.audit(built, {"report.html": ep._economic_scope(html)})
    _clean(a)
    tile = html[html.index("Qualified personal medical value</div>"):]
    assert _anchors(tile[:600], data_econ_q="HEADLINE", data_econ_role=
                    "headline")


def test_object_and_payload_keys_agree(ref, pooled):
    """report.html anchors from result objects, the summary, sheet and
    findings-first from payload rows, and --run-dir resolves on the payload:
    one key per result either way."""
    for b, _a, _d in (ref, pooled):
        objs = list(b["qualified"].results)
        rows = b["payload"].qualified_economics["results"]
        assert len(objs) == len(rows)
        for o, r in zip(objs, rows):
            assert ea.result_entity(o).key == ea.result_entity(r).key


def test_two_distinct_entities_with_one_value_are_not_confused():
    """Two pathways at $2,550 are two entities: each anchor resolves to its
    own, and the page passes. The value-matching audit could not tell them
    apart; this one checks each figure against its own entity."""
    from econ.qualified_surface import QualifiedEconomics
    from tools.econ_gates import _qualified_fixture
    base = _qualified_fixture()
    import dataclasses
    a_, b_ = base.results[0], base.results[1]
    twins = QualifiedEconomics((
        a_, dataclasses.replace(b_, value=a_.value)),
        base.surfaces_present, ())
    page = _qualified_page(twins)
    built = {"qualified": twins,
             "payload": {"qualified_economics": twins.as_dict()}}
    a = ep.audit(built, {"report.html": page})
    _clean(a)
    keys = {_attrs(m.group(2))["data-econ-key"]
            for m in _ANCHOR.finditer(page) if m.group(3) == "$500"}
    assert len(keys) == 2


def test_the_cascade_badge_renders_as_markup():
    """Coordinator request: the family-cascade badge used to be escaped and
    printed as its own tags."""
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from report import renderers as R_
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        html = R_.build_html_report(
            tier1_results=[], apoe_genotype=None, ai_results={},
            exec_summary=None, dna_filepath="/synthetic/t.vcf.gz", no_ai=True,
            model="none", economics_result={},
            voi_result={"available": True, "cascade_value": {
                "n_cascade_findings": 1, "cascade_multiplier": 1.33,
                "plain": "cascade", "basis": "proband_nmb_scaled"}})
    finally:
        set_active_mode(prev)
    text = _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)))
    assert "DIFFERENT BENEFICIARY · UNQUALIFIED PROXY" in text
    assert "&lt;span" not in html
    # The proxy multiplier restated an input as a value ratio; it is gone,
    # and the sourced rate stays in the producer's sentence.
    assert "individual value)" not in text


def test_the_gates_tool_reports_the_entity_gates():
    from tools.econ_gates import measure
    g = measure()["scenario"]
    for k in ("ENTITY_LEVEL_PARITY", "SIGN_SENSITIVE_PARITY", "RATIO_PARITY"):
        assert g[k] == "PASS", k
    assert g["ECONOMIC_SINGLE_SOURCE_OF_TRUTH"] == "PASS"


# ── the ten negative cases ─────────────────────────────────────────────────

def _item_nets(sheet: str):
    """The two personal items' NET anchors in the sheet's table (the curated
    table only: the summary pages above it rank the modeled results in a
    table of their own, release pass 3)."""
    i = sheet.find("Additional individual-health model outputs")
    rows = re.findall(r'<tr data-econ-row="[^"]*">.*?</tr>', sheet[i:], re.S)
    nets = []
    for r in rows:
        ms = [m for m in _ANCHOR.finditer(r)
              if "data-econ-c=" not in m.group(2)]
        if ms:
            nets.append(ms[-1].group(0))
    return nets


def test_1_swapped_values_fail(ref):
    b, arts, d = ref
    sheet = arts["economic_analysis.html"]
    n1, n2 = _item_nets(sheet)
    m1, m2 = _ANCHOR.search(n1), _ANCHOR.search(n2)
    t1, t2 = m1.group(3), m2.group(3)
    assert t1 != t2
    swapped = sheet.replace(n1, "\x00").replace(n2, "\x01")
    swapped = swapped.replace("\x00", n1.replace(f">{t1}<", f">{t2}<")) \
                     .replace("\x01", n2.replace(f">{t2}<", f">{t1}<"))
    a = _audit(ref, **{"economic_analysis.html": swapped})
    assert "VALUE_MISMATCH" in _codes(a)
    assert _gates(a)["ENTITY_LEVEL_PARITY"] == "FAIL"
    assert _gates(a)["SIGN_SENSITIVE_PARITY"] == "PASS"
    assert _gates(a)["RATIO_PARITY"] == "PASS"


def test_2_opposite_sign_fails_on_sign_alone(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    npv = [m for m in _anchors(rep, data_econ_q="NPV_BENEFIT_MINUS_SPEND")
           if m.group(3) == "-$157"]            # was "-$152" (3-year NPV), "-$154" before: see the reference-artifacts test
    assert npv, "the econ table's negative NPV must be anchored"
    a = _audit(ref, **{"report.html": _set_text(rep, npv[0], "$157")})
    assert _codes(a) == {"SIGN_MISMATCH"}
    assert _gates(a) == {"ENTITY_LEVEL_PARITY": "PASS",
                         "SIGN_SENSITIVE_PARITY": "FAIL",
                         "RATIO_PARITY": "PASS"}


def test_2b_a_positive_figure_printed_negative_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    (m, *_rest) = [m for m in _anchors(rep, data_econ_q="EXPECTED_COST_OFFSET")
                   if m.group(3) == "$50"]
    a = _audit(ref, **{"report.html": _set_text(rep, m, "-$50")})
    assert _codes(a) == {"SIGN_MISMATCH"}


def test_2c_the_ledger_sign_form_is_read(ref):
    """"$-157" is how the ledger spelled a negative until 2026-11-15; artifacts written before then still carry it.
    The auditor reads it as -157 (the figure passes), and flipping it is caught."""
    b, arts, d = ref
    rep = arts["report.html"]
    g = rep.index("G. Qualification ledger")
    (m, *_rest) = [m for m in _anchors(rep, data_econ_q="NPV_BENEFIT_MINUS_SPEND")
                   if m.start() > g and m.group(3) == "-$157"]
    _clean(_audit(ref, **{"report.html": _set_text(rep, m, "$-157")}))
    a = _audit(ref, **{"report.html": _set_text(rep, m, "$157")})
    assert _codes(a) == {"SIGN_MISMATCH"}


def test_3_a_duplicated_same_valued_row_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    g = rep.index("G. Qualification ledger")
    row = re.search(r'<tr data-econ-row="[^"]*">.*?</tr>', rep[g:], re.S)
    doubled = rep[:g + row.end()] + row.group(0) + rep[g + row.end():]
    a = _audit(ref, **{"report.html": doubled})
    assert "DUPLICATE_ROW" in _codes(a)
    assert _gates(a)["ENTITY_LEVEL_PARITY"] == "FAIL"


def _econ_table_row(rep: str, finding: str) -> re.Match:
    sec = rep.index('id="health-economics"')
    return re.compile(r'<tr data-benefit-id="[^"]*" class="conf-[^"]*" '
                      r'data-econ-row="[^"]*">.*?</tr>', re.S).search(
        rep, sec) if finding is None else next(
        m for m in re.compile(r'<tr data-benefit-id="[^"]*" class="conf-[^"]*"'
                              r' data-econ-row="[^"]*">.*?</tr>',
                              re.S).finditer(rep, sec)
        if finding in m.group(0))


def test_4_a_missing_state_badge_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    m = _econ_table_row(rep, "clopidogrel")
    row = m.group(0)
    assert ">UNRESOLVED<" in row
    stripped = rep[:m.start()] + row.replace(">UNRESOLVED<", "><") \
        + rep[m.end():]
    a = _audit(ref, **{"report.html": stripped})
    assert "MISSING_STATE" in _codes(a)
    assert _gates(a)["ENTITY_LEVEL_PARITY"] == "FAIL"


def test_4b_a_wrong_declared_state_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    (m, *_rest) = _anchors(rep, data_econ_q="EXPECTED_COST_OFFSET",
                           data_econ_state="UNRESOLVED")
    a = _audit(ref, **{"report.html": _set_attr(rep, m, "data-econ-state",
                                                "QUALIFIED")})
    assert _codes(a) == {"WRONG_STATE"}


def test_5_a_wrong_beneficiary_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    (m, *_rest) = _anchors(rep, data_econ_ben="payer")
    a = _audit(ref, **{"report.html": _set_attr(rep, m, "data-econ-ben",
                                                "individual")})
    assert _codes(a) == {"WRONG_BENEFICIARY"}
    assert _gates(a)["ENTITY_LEVEL_PARITY"] == "FAIL"


def test_5b_a_payer_figure_badged_as_personal_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    li = re.search(r'<li data-econ-row="[^"]*"><strong>[^<]*</strong> '
                   r'&middot; ΔCost: <span[^>]*data-econ-ben="payer".*?</li>',
                   rep, re.S)
    body = li.group(0).replace("DIFFERENT BENEFICIARY", "UNRESOLVED")
    a = _audit(ref, **{"report.html": rep[:li.start()] + body
                       + rep[li.end():]})
    assert "MISSING_STATE" in _codes(a)


def test_6_a_wrong_benefit_id_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    (m, *_rest) = _anchors(rep, data_econ_id="benefit:pgx:clopidogrel",
                           data_econ_q="EXPECTED_COST_OFFSET")
    a = _audit(ref, **{"report.html": _set_attr(
        rep, m, "data-econ-id", "benefit:pgx:warfarin_dosing")})
    assert _codes(a) == {"WRONG_BENEFIT_ID"}
    assert _gates(a)["ENTITY_LEVEL_PARITY"] == "FAIL"


def test_7a_a_canonical_value_restated_in_an_unqualified_sentence_fails(ref):
    """The review's probe: "save you $X" beside the hero's NOT AVAILABLE
    tile. The old audit accepted it -- the value is canonical and a state
    label sat within 400 characters."""
    b, arts, d = ref
    rep = arts["report.html"]
    # planted beside the categories' headline badge (the hero's NOT
    # AVAILABLE tile is gone once a decision-model row qualifies)
    at = "A. Evidence-qualified expected value</h3>"
    plant = at + "<p>Acting could save you $7,968.</p>"
    assert at in rep
    planted = rep.replace(at, plant, 1)
    t = ep._text(planted)
    i = t.index("save you $7,968")
    assert any(s in t[i - ep.WINDOW:i + ep.WINDOW] for s in ep.STATE_LABELS)
    a = _audit(ref, **{"report.html": planted})
    got = [r for r in a["unmatched"] if r["kind"] == "UNMATCHED"
           and r["value"] == 7968.0]
    assert got and got[0]["reason"] == "UNANCHORED"
    assert _gates(a)["ENTITY_LEVEL_PARITY"] == "FAIL"


def test_7b_an_anchored_figure_moved_into_prose_fails(ref):
    """A valid, correctly attributed anchor copied out of its row."""
    b, arts, d = ref
    sheet = arts["economic_analysis.html"]
    n1 = _item_nets(sheet)[0]
    moved = sheet.replace("</body>", f"<p>You will save {n1}.</p></body>")
    a = _audit(ref, **{"economic_analysis.html": moved})
    assert "NO_ROW" in _codes(a)
    assert _gates(a)["ENTITY_LEVEL_PARITY"] == "FAIL"


def test_7c_an_anchored_figure_moved_into_another_row_fails(ref):
    b, arts, d = ref
    sheet = arts["economic_analysis.html"]
    n1, n2 = _item_nets(sheet)
    rows = re.findall(r'<tr data-econ-row="[^"]*">.*?</tr>', sheet, re.S)
    other = next(r for r in rows if n2 in r)
    moved = sheet.replace(other, other.replace("</tr>",
                                               f"<td>{n1}</td></tr>"))
    a = _audit(ref, **{"economic_analysis.html": moved})
    assert "OUTSIDE_OWN_ROW" in _codes(a)


def test_7d_unanchored_return_and_run_count_fail(ref):
    """"Modeled return 25.5x ... 89 of 100 runs" produced no unmatched
    figure at all: neither carries a "$"."""
    b, arts, d = ref
    rep = arts["report.html"]
    at = "A. Evidence-qualified expected value</h3>"
    assert at in rep
    planted = rep.replace(
        at, at + "<p>Modeled return 25.5x; worth doing in "
        "89 of 100 runs of the model.</p>", 1)
    a = _audit(ref, **{"report.html": planted})
    got = {r["text"] for r in a["unmatched"] if r.get("ratio")}
    assert {"25.5x", "89 of 100"} <= got, got
    assert _gates(a)["RATIO_PARITY"] == "FAIL"


def test_8_a_wrong_ratio_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    (m, *_rest) = _anchors(rep, data_econ_q="ROI")
    a = _audit(ref, **{"report.html": _set_text(rep, m, "9.0:1")})
    assert _codes(a) == {"RATIO_MISMATCH"}
    assert _gates(a) == {"ENTITY_LEVEL_PARITY": "PASS",
                         "SIGN_SENSITIVE_PARITY": "PASS",
                         "RATIO_PARITY": "FAIL"}


def test_8b_a_wrong_probability_fails(pooled):
    b, arts, d = pooled
    sheet = arts["economic_analysis.html"]
    (m, *_rest) = _anchors(sheet, data_econ_q="P_COST_EFFECTIVE")
    a = _audit(pooled, **{"economic_analysis.html": _set_text(
        sheet, m, "95.0%")})
    assert _codes(a) == {"RATIO_MISMATCH"}
    assert _gates(a)["RATIO_PARITY"] == "FAIL"


def test_8c_a_wrong_simulation_count_fails_on_the_detail_sheet(pooled):
    b, arts, d = pooled
    ff = d["economics-findings-first.html"]
    (m, *_rest) = _anchors(ff, data_econ_q="P_COST_EFFECTIVE",
                           data_econ_fmt="count_of")
    n = int(round(b["payload"].uncertainty.probability_cost_effective
                  * b["payload"].uncertainty.psa_iterations))
    bad = f"{n + 150:,} of {b['payload'].uncertainty.psa_iterations:,}"
    a = ep.audit(b, arts, detail={
        "economics-findings-first.html": _set_text(ff, m, bad)})
    assert _codes(a) == {"RATIO_MISMATCH"}


def test_9_a_missing_ratio_fails(ref):
    """The per-row return removed wherever it is printed."""
    b, arts, d = ref
    cut = {}
    for name in ("report.html", "economics.html"):
        h = arts[name]
        for m in reversed(_anchors(h, data_econ_q="ROI")):
            h = h[:m.start()] + "—" + h[m.end():]
        cut[name] = h
    a = _audit(ref, **cut)
    assert a["unrendered_ratios"] and a["failures"] == []
    assert _gates(a)["RATIO_PARITY"] == "FAIL"
    assert _gates(a)["ENTITY_LEVEL_PARITY"] == "PASS"


def test_9b_a_missing_probability_fails(pooled):
    b, arts, d = pooled
    cut = {}
    for name in ("economic_analysis.html", "economics.html"):
        h = arts[name]
        for m in reversed(_anchors(h, data_econ_q="P_COST_SAVING")):
            h = h[:m.start()] + "n/a" + h[m.end():]
        cut[name] = h
    a = ep.audit(b, dict(arts, **cut))
    assert [r["quantity"] for r in a["unrendered_ratios"]] == \
        ["P_COST_SAVING"]
    assert _gates(a)["RATIO_PARITY"] == "FAIL"


def test_10_a_duplicate_entity_anchor_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    m = _econ_table_row(rep, "clopidogrel")
    row = m.group(0)
    offs = [x for x in _ANCHOR.finditer(row)
            if 'data-econ-q="EXPECTED_COST_OFFSET"' in x.group(2)
            and "data-econ-c=" not in x.group(2)]
    # doubled into the same row, just before it closes (the payback cell it
    # used to replace was removed with the column, review Q10, 2026-11-22)
    assert offs, "vacuous: the row carries no cost-offset anchor to double"
    _end = row.rindex("</tr>")
    doubled = row[:_end] + offs[0].group(0) + row[_end:]
    assert doubled != row
    a = _audit(ref, **{"report.html": rep[:m.start()] + doubled
                       + rep[m.end():]})
    assert "DUPLICATE_ANCHOR" in _codes(a)
    assert _gates(a)["ENTITY_LEVEL_PARITY"] == "FAIL"


# ── the remaining dimensions the requirement names ─────────────────────────

def test_a_wrong_quantity_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    (m, *_rest) = _anchors(rep, data_econ_q="EXPECTED_COST_OFFSET")
    a = _audit(ref, **{"report.html": _set_attr(rep, m, "data-econ-q",
                                                "NMB")})
    assert _codes(a) == {"WRONG_QUANTITY"}


def test_a_wrong_unit_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    # (the pooled ΔLY is withheld when no finding enters the pool, audit
    # 2026-09-27, so the unit check mutates a USD anchor instead)
    (m, *_rest) = _anchors(rep, data_econ_q="EXPECTED_COST_OFFSET")
    a = _audit(ref, **{"report.html": _set_attr(rep, m, "data-econ-unit",
                                                "QALY")})
    assert "WRONG_UNIT" in _codes(a)
    (m, *_rest) = _anchors(rep, data_econ_q="EXPECTED_COST_OFFSET")
    a = _audit(ref, **{"report.html": _set_attr(rep, m, "data-econ-fmt",
                                                "num")})
    assert "WRONG_UNIT" in _codes(a)


def test_a_wrong_qualification_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    (m, *_rest) = _anchors(rep, data_econ_qual="unresolved")
    a = _audit(ref, **{"report.html": _set_attr(rep, m, "data-econ-qual",
                                                "evidence_qualified")})
    assert _codes(a) == {"WRONG_QUALIFICATION"}


def test_headline_eligibility_is_checked(qualified):
    built, arts = qualified
    page = arts["report.html"]
    (m, *_rest) = _anchors(page, data_econ_q="HEADLINE")
    a = ep.audit(built, {"report.html": _set_attr(page, m, "data-econ-he",
                                                  "no")})
    assert _codes(a) == {"WRONG_HEADLINE_ELIGIBILITY"}
    # A figure that is not headline-eligible, presented as THE headline.
    (m, *_rest) = _anchors(page, data_econ_q="RESIDUAL")
    promoted = page[:m.start()] + m.group(0).replace(
        "<span ", '<span data-econ-role="headline" ', 1) + page[m.end():]
    a = ep.audit(built, {"report.html": promoted})
    assert "WRONG_HEADLINE_ELIGIBILITY" in _codes(a)


def test_a_wrong_pathway_id_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    ms = [m for m in _anchors(rep, data_econ_q="EXPECTED_COST_OFFSET")
          if 'data-econ-pid="benefit:pgx:clopidogrel"' in m.group(2)]
    a = _audit(ref, **{"report.html": _set_attr(
        rep, ms[0], "data-econ-pid", "benefit:pgx:warfarin_dosing")})
    assert _codes(a) == {"WRONG_PATHWAY_ID"}
    assert _audit(ref)["pathway_ids"]["pid_verified"] > 0


def test_a_qualified_badge_beside_an_unresolved_figure_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    m = _econ_table_row(rep, "clopidogrel")
    row = m.group(0).replace("</tr>", "<td>EVIDENCE-QUALIFIED</td></tr>")
    a = _audit(ref, **{"report.html": rep[:m.start()] + row + rep[m.end():]})
    assert "CONFLICTING_STATE" in _codes(a)


def test_an_unknown_entity_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    (m, *_rest) = _anchors(rep, data_econ_q="EXPECTED_COST_OFFSET")
    a = _audit(ref, **{"report.html": _set_attr(rep, m, "data-econ-key",
                                                "e0000000000000000")})
    assert "UNKNOWN_ENTITY" in _codes(a)


def test_an_economic_block_outside_every_scope_fails(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    bare = rep.replace('<div class="econ-panel" data-econ-scope="scope">',
                       '<div class="econ-panel">', 1)
    assert bare != rep
    a = _audit(ref, **{"report.html": bare})
    # THE BLOCK ITSELF, not only the figures inside it: the panel carries
    # anchored figures, whose own UNSCOPED failure would pass this test with
    # the block-level self-check switched off.
    assert any(f["code"] == "UNSCOPED"
               and "outside every economic scope" in f.get("detail", "")
               for f in a["failures"]), _codes(a)


def test_an_anchor_may_not_wrap_a_second_figure(ref):
    b, arts, d = ref
    rep = arts["report.html"]
    (m, *_rest) = [m for m in _anchors(rep, data_econ_q="EXPECTED_COST_OFFSET")
                   if m.group(3) == "$50"]
    a = _audit(ref, **{"report.html": _set_text(rep, m, "$50, or $9,999")})
    assert "MULTIPLE_FIGURES" in _codes(a)


def test_an_anchor_may_not_hide_a_ratio_of_another_format(ref):
    """A dollar anchor wrapping "12%" would take the percentage out of the
    unanchored scan; the anchor's own figure is parsed alone."""
    b, arts, d = ref
    rep = arts["report.html"]
    (m, *_rest) = [m for m in _anchors(rep, data_econ_q="EXPECTED_COST_OFFSET")
                   if m.group(3) == "$50"]
    a = _audit(ref, **{"report.html": _set_text(rep, m, "$50 at 12%")})
    assert _codes(a) == {"MULTIPLE_FIGURES"}


def test_a_run_directory_payload_verifies_pathway_ids():
    """The run-dir audit reads the payload JSON, whose rows now carry their
    identity: a pathway id is verified there, not left unverifiable."""
    import dataclasses
    import json

    import report.econ_anchor as ea
    from tools.econ_reference_scenario import build
    rows = json.loads(json.dumps(dataclasses.asdict(build()["payload"]),
                                 default=str))["qualified_economics"]["results"]
    with_identity = [r for r in rows if r.get("identity")]
    assert with_identity                                  # anti-vacuity
    for r in with_identity:
        assert ea.result_entity(r).pathway_id == r["identity"]["pathway_id"]
    for r in rows:
        if not r.get("identity"):
            assert ea.result_entity(r).pathway_id == ""
