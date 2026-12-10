# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The five monetized/no-value contradictions, reproduced from real analyzers.

A production run flagged CCR5-delta32, OPRM1 A118G, vitamin D synthesis,
HFE H63D and MEFV as "monetized" with no value. Each is refused upstream
(signal-only, source-genre mismatch or eligibility), yet the payload's
parametric loop marked every row monetized: `_f` turns a missing NMB into
0.0, and the flag tested `is not None`, so it was a constant. The report then
printed "$0" as each one's expected NMB. Monetized is now derived from
canonical state: not refused, and a value exists.

Synthetic genotypes only.
"""
from __future__ import annotations

import pandas as pd
import pytest

import econ.health_economics as he
from econ.pathway import economic_refusal
from econ.value_of_information import analyze_value_of_information
from report.payload import build_report_payload
from report.validate import errors_in, validate_payload

GENOTYPES = [("rs333", "3", 46373453, "DI"),
             ("rs1799971", "6", 154039662, "AG"),
             ("rs10741657", "11", 14893332, "GG"),
             ("rs2282679", "4", 71742666, "AC"),
             ("rs1799945", "6", 26090951, "CG"),
             ("rs61752717", "16", 3243407, "CT")]
FIVE = ("CCR5", "OPRM1", "Vitamin D Synthesis",
        "Hemochromatosis (mild variant)", "Mediterranean Fever")


def _df(rows):
    return pd.DataFrame(rows, columns=["rsid", "chromosome", "position",
                                       "genotype"]).set_index("rsid",
                                                              drop=False)


def _chain(rows):
    from pgx.interactions import detect_interactions
    from risk.carrier import analyze_carriers
    from wellness.core import analyze_wellness
    from wellness.immunogenetics import analyze_immunogenetics
    from wellness.neurochemistry import analyze_neurochemistry
    df = _df(rows)
    mods = dict(carrier_result=analyze_carriers(df),
                interactions_result=detect_interactions(df),
                wellness_result=analyze_wellness(df),
                neurochemistry_result=analyze_neurochemistry(df),
                immunogenetics_result=analyze_immunogenetics(df))
    res = he.analyze_health_economics({}, df, **mods)
    voi = analyze_value_of_information(economics_result=res,
                                       person={"sex": "male", "age": 50},
                                       input_type="wgs", seed=1)
    return res, voi, build_report_payload(res, voi, {}, {})


@pytest.fixture(scope="module")
def chain():
    return _chain(GENOTYPES)


def _only(rows, key):
    got = [r for r in rows if key in r]
    assert len(got) == 1, (key, got)
    return got[0]


def test_each_of_the_five_is_refused_upstream(chain):
    res, _, _ = chain
    by_name = {f["finding"]: f for f in res["findings_with_economics"]}
    for key in FIVE:
        assert economic_refusal(by_name[_only(by_name, key)]), key


def test_none_of_the_five_claims_a_value(chain):
    _, _, p = chain
    by_name = {f.display_name: f for f in p.findings}
    for key in FIVE:
        f = by_name[_only(by_name, key)]
        assert f.is_monetized is False, key
        assert f.canonical_expected_nmb is None, key
        assert f.reason_not_monetized, key


def test_the_validator_finds_no_contradiction(chain):
    _, _, p = chain
    checks = [e.get("check") for e in errors_in(validate_payload(p))]
    assert "Monetized flag without a value" not in checks, checks


def test_the_findings_first_pages_print_no_zero_for_them(chain):
    import re

    from report import findings_first as ff
    _, _, p = chain
    html = "".join(fn(p) for fn in (ff.render_page_one, ff.render_page_two,
                                    ff.render_page_three))
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    for key in FIVE:
        for m in re.finditer(re.escape(key), text):
            window = text[m.start():m.start() + 160]
            assert "$0" not in window, (key, window)


def test_the_inert_flag_alone_refuses_an_unmatched_row():
    """The pathway-id join fails open for a row with no upstream twin, so
    the parametric table's own inert flag must refuse on its own."""
    voi = {"nmb_rows": [{"label": "orphan", "economic_pathway_id": "x:1",
                         "econ_inert": True, "nmb": 0, "dcost_averted": 0,
                         "dqaly": 0.0, "confidence": "moderate"}]}
    (f,) = build_report_payload({}, voi, {}, {}).findings
    assert f.is_monetized is False and f.canonical_expected_nmb is None
    assert f.reason_not_monetized


def test_a_valued_row_is_still_monetized():
    """Anti-vacuity: the derivation must not refuse everything."""
    voi = {"nmb_rows": [{"label": "valued", "economic_pathway_id": "x:2",
                         "econ_inert": False, "nmb": 250, "dcost_averted": 40,
                         "dqaly": 0.002, "confidence": "moderate"}]}
    (f,) = build_report_payload({}, voi, {}, {}).findings
    assert f.is_monetized is True and f.canonical_expected_nmb == 250


def test_a_zero_row_that_is_not_refused_does_not_claim_a_value():
    """`is not None` was true of every coerced 0.0. A row with no value in
    any field is not monetized, and the validator must not see one."""
    voi = {"nmb_rows": [{"label": "zero", "economic_pathway_id": "x:4",
                         "econ_inert": False, "nmb": 0, "dcost_averted": 0,
                         "dqaly": 0.0, "confidence": "moderate"}]}
    p = build_report_payload({}, voi, {}, {})
    (f,) = p.findings
    assert f.is_monetized is False
    checks = [e.get("check") for e in errors_in(validate_payload(p))]
    assert "Monetized flag without a value" not in checks


def test_the_upstream_refusal_alone_refuses_a_row_voi_did_not_mark():
    """The two signals coincide in production; each must hold on its own."""
    econ = {"findings_with_economics": [
        {"economic_pathway_id": "x:3", "finding": "refused upstream",
         "not_valued_reason": "declined upstream"}]}
    voi = {"nmb_rows": [{"label": "refused upstream",
                         "economic_pathway_id": "x:3", "econ_inert": False,
                         "nmb": 300, "dcost_averted": 50, "dqaly": 0.002,
                         "confidence": "moderate"}]}
    (f,) = build_report_payload(econ, voi, {}, {}).findings
    assert f.is_monetized is False and f.canonical_expected_nmb is None
    assert f.reason_not_monetized == "declined upstream"


def test_the_parametric_table_carries_the_refusal(chain):
    _, voi, _ = chain
    rows = {r["label"]: r for r in voi["nmb_rows"]}
    for key in FIVE:
        assert rows[_only(rows, key)]["econ_inert"] is True, key


def test_the_canonical_ledger_shows_no_zero_for_them(chain):
    """The payload fix did not reach the ledger: `from_pgx_rows` published
    the registry loop's 0 as the expected cost offset for every refusal
    except `cea-refuted` and HLA. It now reads the canonical predicate."""
    import re

    from econ.qualified_surface import collect
    from econ.result_qualification import ResultQualification as R
    from report.renderers import build_qualified_economics_html
    res, voi, _ = chain
    q = collect(economics_result=res, voi_result=voi)
    offsets = [r for r in q.results if r.quantity == "EXPECTED_COST_OFFSET"]
    assert offsets
    for r in offsets:
        assert r.value is None, r.benefit_id
        assert r.qualification.status is R.REFUSED, r.benefit_id
        assert r.reason
    html = build_qualified_economics_html(q)
    # every REFUSED result's own row states no zero (the headline may be a
    # measured $0 from decision-model nulls, which is a valued result)
    from report import econ_anchor as ea
    for r in offsets:
        key = ea.result_entity(r).key
        for m in re.finditer(r'<(li|tr)[^>]*data-econ-row="[^"]*' + key
                             + r'[^"]*"[^>]*>(.*?)</\1>', html, re.S):
            row = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", m.group(2)))
            assert "$0" not in row, (r.benefit_id, row)
