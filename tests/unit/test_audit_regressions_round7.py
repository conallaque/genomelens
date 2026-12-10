# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Audit round 7 (2026-09-26): ratchets through the REAL path.

ClinVar classification -> health_economics -> value_of_information ->
personal sheet -> report payload -> findings-first page one. Six rounds of
tests built rows by hand and missed that the per-finding table, its PSA,
EVPI and EVPPI never saw the pool preparation the reference case used.
"""
from __future__ import annotations

import contextlib
import io

import pytest

import econ.health_economics as he
import econ.value_of_information as voi
from econ import pool_inputs as PI
from report.findings_first import render_page_one
from report.payload import build_report_payload
from risk.clinical_variants import _classify


def _cv(gene):
    return {"chrom": "1", "pos": 100, "ref": "C", "alt": "T", "gene": gene,
            "condition": "", "significance": "Pathogenic", "stars": 2,
            "vc": "SNV", "is_vus": False, "zygosity": "heterozygous"}


def _run(gene, sex, age):
    cvr = _classify([_cv(gene)], 1000, sex)
    person = {"sex": sex, "age": age}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({}, None,
                                           clinical_variants_result=cvr,
                                           person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs",
                                             n_mc=40, seed=1, person=person)
        pers = he.analyze_personal_economics(econ, clinical_variants_result=cvr)
        p = build_report_payload(econ, r, pers, {},
                                 metadata={"is_synthetic": True,
                                           "input_label": "R7"})
    return econ, r, p


def _gene_findings(p, gene):
    return [f for f in p.findings if gene in (f.gene or f.display_name)]


@pytest.mark.parametrize("gene,sex,age", [
    ("PALB2", "male", 45),       # A1: a man valued from a female pool
    ("PALB2", "female", 80),     # A1: past the quoted age
    ("PALB2", "female", None),   # A1/A6: needs an observed age
    ("LDLR", "male", 85),        # A2: no verified window
    ("LDLR", "male", None),
])
def test_no_dollar_figure_reaches_the_payload_or_page_one(gene, sex, age):
    _, r, p = _run(gene, sex, age)
    for f in _gene_findings(p, gene):
        assert f.canonical_expected_nmb in (None, 0.0), f
        assert not f.legacy_curated_value, f
    assert not any(x["nmb"] for x in r["nmb_rows"] if x.get("gene") == gene)
    assert (p.reference_case.nmb or 0) <= 0
    html = render_page_one(p)
    assert f'<div class="gene">{gene}' not in html or "$0" in html


def test_the_refusal_is_reported_with_its_reason():
    # round 8 (F): the producer refuses by the same rule, so the reason is
    # carried from there
    econ, r, _ = _run("LDLR", "male", 85)
    rows = [f for f in econ["findings_with_economics"] if f.get("gene") == "LDLR"]
    assert rows and all("lifetime risk as a ten-year risk"
                        in f["not_valued_reason"] for f in rows)
    econ, r, _ = _run("BRCA2", "female", None)
    rows = [f for f in econ["findings_with_economics"] if f.get("gene") == "BRCA2"]
    assert rows and all("no age was observed" in f["not_valued_reason"]
                        for f in rows)


def test_the_producer_refuses_what_the_pool_refuses():
    econ, _, _ = _run("PALB2", "male", 45)
    rows = [f for f in econ["findings_with_economics"] if f.get("gene") == "PALB2"]
    assert rows and all("no published value for men" in
                        (f.get("not_valued_reason") or "") for f in rows)
    # 2026-09-26: a woman's PALB2 is refused by the producer AND the pool for
    # the same reason -- it is priced by its natural-history pathway
    econ, _, _ = _run("PALB2", "female", 45)
    rows = [f for f in econ["findings_with_economics"] if f.get("gene") == "PALB2"]
    assert rows and all("natural-history pathway" in
                        (f.get("not_valued_reason") or "") for f in rows)
    # A5: the producer converts from the observed age (a gene still pooled)
    econ, _, _ = _run("BRCA2", "female", 45)
    rows = [f for f in econ["findings_with_economics"] if f.get("gene") == "BRCA2"]
    assert rows and "over ages" in rows[0].get("penetrance_horizon_note", "")


def test_the_cost_of_acting_is_on_the_benefit_window():
    """A3: MLH1 at 40 was charged Kastrinos's lifetime protocol total
    ($40,784) against ten years of benefit: -$22,787 at $779k/QALY. The window
    cost stays the protocol's procedures inside the window; since the Lynch
    adjudication (2026-09-26) no engine prices a Lynch gene by the ten-year
    pool at all, so the reference case carries no MLH1 pool row."""
    c, _ = PI.window_cost("MLH1", 40, 10.0)
    assert 0 < c < 40_784 / 3
    _, r, _ = _run("MLH1", "female", 40)
    assert not any(x.get("nmb") for x in r["nmb_rows"] if x.get("gene") == "MLH1")


def test_before_the_protocol_starts_nothing_is_charged():
    """A9: an MLH1 girl of 8 was shown -$27,109 (benefit zeroed before onset,
    cost kept). The pool never prices a Lynch gene now; the finding says
    where it is priced instead."""
    econ, r, _ = _run("MLH1", "female", 8)
    assert not any(x["nmb"] for x in r["nmb_rows"] if x.get("gene") == "MLH1")
    rows = [f for f in econ["findings_with_economics"] if f.get("gene") == "MLH1"]
    assert rows and all("priced per carrier identified" in f["not_valued_reason"]
                        for f in rows)
    assert PI.protocol_span("MLH1")[0] == 25.0     # the protocol starts at 25


def test_every_row_is_priced_over_the_horizon_it_was_converted_to():
    _, r, _ = _run("BRCA2", "female", 45)
    row = next(x for x in r["nmb_rows"] if x.get("gene") == "BRCA2")
    assert 0 < row["p_event"] < 0.33


def test_preparing_twice_changes_nothing():
    cvr = _classify([_cv("MLH1"), _cv("PALB2")], 1000, "female")
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr)
    rows = voi._collect(econ, cvr, None)
    once = PI.prepare(rows, sex="female", age=45, horizon=10.0)
    twice = PI.prepare(once[0], sex="female", age=45, horizon=10.0)
    assert [r.get("p_event") for r in once[0]] == [r.get("p_event") for r in twice[0]]
    assert [r.get("intervention") for r in once[0]] == \
        [r.get("intervention") for r in twice[0]]


def test_palb2_uses_the_no_family_history_quote_uncorrected():
    """A4: Antoniou 2014 reports 33% by 70 for carriers with no family
    history; the overall 35% was corrected a second time to 0.177."""
    from econ.penetrance_horizon import QUOTED, QUOTE_IS_UNASCERTAINED
    assert QUOTED["PALB2"]["f"] == 0.33 and "PALB2" in QUOTE_IS_UNASCERTAINED
    rows = [{"kind": "coi", "label": "PALB2 x", "gene": "PALB2",
             "coi_key": "BreastOvarian", "p_event": 0.40}]
    # from the onset age over the whole span, the conversion returns the quote
    from econ.penetrance_horizon import to_horizon
    assert to_horizon("PALB2", 0.33, 50.0, 20)[0] == pytest.approx(0.33, abs=1e-6)
    # the pool no longer prices PALB2 (natural-history pathway, 2026-09-26)
    kept, excl, _ = PI.prepare(rows, sex="female", age=45, horizon=10.0)
    assert not kept and "natural-history" in excl[0]["reason"]


@pytest.mark.parametrize("v,ok", [("45", True), ("0", True), ("120", True),
                                  ("121", False), ("-3", False)])
def test_age_is_bounded_at_the_cli(v, ok):
    import cli
    p = cli.build_parser()
    if ok:
        assert p.parse_args(["x.vcf", "--age", v]).age == int(v)
    else:
        with pytest.raises(SystemExit):
            p.parse_args(["x.vcf", "--age", v])


def test_a_female_only_risk_needs_an_observed_sex():
    """Unobserved sex priced the female breast risk in the reference case
    exactly as for a woman (synthetic probe: $9,285 either way)."""
    econ, r, p = _run("BRCA1", None, 40)
    assert not any(x["nmb"] for x in r["nmb_rows"] if x.get("gene") == "BRCA1")
    rows = [f for f in econ["findings_with_economics"] if f.get("gene") == "BRCA1"]
    assert rows and all("no sex was observed" in f["not_valued_reason"]
                        for f in rows)
    _, r, _ = _run("BRCA1", "female", 40)
    assert any(x["nmb"] for x in r["nmb_rows"] if x.get("gene") == "BRCA1")



@pytest.mark.parametrize("gene,sex", [("MLH1", "female"), ("MSH2", "male"),
                                      ("MSH6", "male"), ("PMS2", "female"),
                                      ("PALB2", "female"), ("BRCA1", "female"),
                                      ("BRCA2", "female")])
def test_round8_w1_no_benefit_without_the_protocol_cost(gene, sex):
    """Round 8, W1: outside the protocol's years the cost was $0 and the
    benefit kept (BRCA1 woman 70: $8,940 DOMINANT; MSH6 man 25: +$339;
    MLH1 girl 15: +$1,588). Over an age grid, a row charged nothing must
    price nothing."""
    rows = [{"kind": "coi", "label": f"{gene} x", "gene": gene,
             "coi_key": ("BreastOvarian" if gene in ("PALB2", "BRCA1", "BRCA2")
                         else "Colorectal"), "p_event": 0.4,
             "intervention": 1000.0}]
    for age in range(0, 91, 1):
        kept, excl, _ = PI.prepare(rows, sex=sex, age=age, horizon=10.0)
        for r in kept:
            if r.get("intervention") == 0:
                assert r["p_event"] == 0, (gene, age)
            assert r["p_event"] >= 0


# LDLR at 35: the source's printed age (closure pass 2026-09-28: no FH value at 45)
@pytest.mark.parametrize("gene,sex,age", [("LDLR", "male", 35),
                                          # was age 8 (a CHILD priced at the adult Lynch value);
                                          # 2026-10-01: a child now gets a deferred, unpriced
                                          # exclusion (tests/unit/test_pediatric_carrier_values.py),
                                          # so the pool-refusal property is pinned at the youngest adult
                                          ("MLH1", "female", 18),
                                          ("BRCA1", "female", None)])
def test_round8_a_pool_refusal_does_not_zero_the_per_carrier_value(gene, sex, age):
    """Refusing a ten-year POOL row (no window / no protocol / no age) must
    not remove the lifetime per-carrier value (Spencer FH, Bennette,
    Guzauskas) -- the round-2 over-blocking shape, caught in round 8."""
    _, r, _ = _run(gene, sex, age)
    mt = r["modeled_total"]
    assert (mt["evidence_supported_value"] or 0) + (mt["research_value"] or 0) > 0
    assert any(gene in str(d.get("decision", "")).upper() or
               d.get("decision", "").startswith("carrier_")
               for d in mt["decisions"])
