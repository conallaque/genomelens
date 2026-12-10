# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A43 (2026-11-28): the program view for a payer: the budget impact (A12) unchanged, the value of information about adopting the program read from the source's own printed uncertainty, and the aggregate-only
public cohort as context (`econ/program/program_view.py`, `report/program_view.py`, `tools/release/build_program_view.py`).

What is checked, and against what. The expected value of perfect information of a normal net benefit equals a numerical integral written apart from the formula; a row gets a value only when the spread implied by its
printed probability lies inside what its printed intervals allow, and each way a row can fail is planted; the rows are the source's printed rows, and the states they take are held as found; a plan's value is the row's
value times the members it would test over the cohort; the budget is `payer_budget.run` untouched; the cohort file is read only when it is the aggregate-only report with a small-cell rule of 5 or more; the page and the CSV
carry the same numbers; and the label travels. Published figures and synthetic aggregates only."""
from __future__ import annotations

import csv
import io
import json
import math
import re
from statistics import NormalDist

import numpy as np
import pytest

from econ.program import payer_budget as pb
from econ.program import program_view as pv
from econ.program import tier1_panel as tp
from report.program_view import render_program_view
from tools.release import build_program_view as writer

N = NormalDist()


# ── the formula, against an integral ─────────────────────────────────────────────────────────────────────────────

def _integral(mean: float, sigma: float) -> float:
    x = np.linspace(mean - 12 * sigma, mean + 12 * sigma, 400001)
    pdf = np.exp(-0.5 * ((x - mean) / sigma) ** 2) / (sigma * math.sqrt(2 * math.pi))
    return float(np.trapezoid(np.maximum(x, 0.0) * pdf, x) - max(mean, 0.0))


@pytest.mark.parametrize("mean, sigma", [(15.6, 6.2), (-8.3, 5.0), (0.0, 3.0), (2.0, 10.0), (-30.0, 4.0), (100.0, 1.0)])
def test_evpi_of_a_normal_net_benefit_is_its_integral(mean, sigma):
    assert pv.evpi_normal(mean, sigma) == pytest.approx(_integral(mean, sigma), rel=1e-6, abs=1e-9)


def test_evpi_is_symmetric_in_the_sign_of_the_mean_largest_at_zero_and_shrinks_with_certainty():
    assert pv.evpi_normal(5.0, 2.0) == pytest.approx(pv.evpi_normal(-5.0, 2.0))
    assert pv.evpi_normal(0.0, 2.0) == pytest.approx(2.0 / math.sqrt(2 * math.pi))
    assert pv.evpi_normal(0.0, 2.0) > pv.evpi_normal(1.0, 2.0) > pv.evpi_normal(3.0, 2.0) > pv.evpi_normal(8.0, 2.0) > 0
    with pytest.raises(ValueError):
        pv.evpi_normal(1.0, 0.0)


def test_the_spread_bounds_are_the_perfectly_correlated_and_independent_cases():
    lo, hi = pv.spread_bounds(sd_cost=4e6, sd_qaly=100.0, threshold=100000.0)
    assert lo == pytest.approx(abs(1e7 - 4e6)) and hi == pytest.approx(math.hypot(1e7, 4e6))


# ── a row: the base case by hand ─────────────────────────────────────────────────────────────────────────────────

def test_the_base_case_by_hand():
    c, q, p = tp.printed("base.cost"), tp.printed("base.qalys"), tp.printed("base.probability")
    row = pv.read_row("base", "base", (c.value, c.low, c.high), (q.value, q.low, q.high), p.value)
    mean = 100000.0 * q.value - c.value * 1e6
    sigma = mean / N.inv_cdf(p.value)
    assert row["net_benefit"] == pytest.approx(mean) and row["implied_sigma"] == pytest.approx(sigma)
    lo, hi = row["spread_bounds"]
    assert lo < sigma < hi and row["computed"] and row["status"] == "computed"
    assert row["evpi_per_cohort"] == pytest.approx(sigma * (N.pdf(abs(mean) / sigma) - abs(mean) / sigma * (1 - N.cdf(abs(mean) / sigma))))
    assert row["evpi_per_cohort"] == pytest.approx(11985, abs=1.5)                     # the figure as found: about USD 12,000 per 100,000 screened
    assert N.cdf(mean / sigma) == pytest.approx(p.value)                                   # the identity the reading is built on (not a check of the source)


# ── each way a row can fail, planted ───────────────────────────────────────────────────────────────────────────────

BASE = ((33.9, 27.0, 41.1), (495.0, 401.0, 757.0))


def test_a_probability_of_exactly_one_or_zero_has_no_spread_and_is_not_zero_dollars():
    for p in (1.0, 0.0):
        row = pv.read_row("x", "x", *BASE, p)
        assert row["status"] == pv.NO_SPREAD and row["evpi_per_cohort"] is None and not row["computed"]


def test_a_probability_that_disagrees_in_sign_with_the_mean_is_refused():
    row = pv.read_row("x", "x", (60.0, 50.0, 70.0), (495.0, 401.0, 757.0), 0.9)             # mean net benefit is negative (49.5M - 60M), yet 90% cost-effective
    assert row["net_benefit"] < 0 and row["status"] == pv.SIGN_DISAGREES and row["evpi_per_cohort"] is None


def test_a_spread_the_intervals_do_not_allow_is_refused():
    wide = pv.read_row("x", "x", (33.9, 33.0, 34.8), (495.0, 490.0, 500.0), 0.7)             # tight intervals but a probability far from 1: a much wider net benefit than they allow
    assert wide["status"] == pv.NOT_NORMAL and wide["implied_sigma"] > wide["spread_bounds"][1] and wide["evpi_per_cohort"] is None
    narrow = pv.read_row("x", "x", (33.9, 5.0, 60.0), (495.0, 100.0, 900.0), 0.9999)         # wide intervals, near-certain: a spread below the correlated bound
    assert narrow["status"] == pv.NOT_NORMAL and narrow["implied_sigma"] < narrow["spread_bounds"][0]


def test_an_allowed_row_is_computed_and_its_spread_sits_between_the_bounds():
    row = pv.read_row("x", "x", *BASE, 0.99)
    lo, hi = row["spread_bounds"]
    assert row["computed"] and lo <= row["implied_sigma"] <= hi and row["evpi_per_cohort"] > 0


# ── the source's rows, as found ───────────────────────────────────────────────────────────────────────────────────

def test_the_rows_are_the_sources_printed_rows_and_the_states_they_take_are_held_as_found():
    rows = {r["key"]: r for r in pv.adoption_rows()}
    assert len(rows) == 12 and rows["base"]["label"] == tp.BASE and set(pv.scenario_keys()) == {k.split(".")[1] for k in rows if k != "base"}
    computed = {k for k, r in rows.items() if r["computed"]}
    assert computed == {"base", "scenario.societal", "scenario.no_cascade", "scenario.prior_low", "scenario.prior_high", "scenario.prevalence_low"}
    for k in ("scenario.assay_low", "scenario.adherence_high", "scenario.cascade_high", "scenario.prevalence_high"):
        assert rows[k]["status"] == pv.NO_SPREAD                                           # printed as 1.0
    assert rows["scenario.assay_high"]["status"] == pv.NOT_NORMAL                          # 44%: the row nearest the threshold the printed figures cannot value
    assert rows["scenario.adherence_low"]["status"] == pv.SIGN_DISAGREES                   # mean net benefit below 0, probability above one half
    for r in rows.values():
        assert (r["evpi_per_cohort"] is not None) == r["computed"] and r["computed"] == (r["status"] == "computed")
    assert rows["scenario.prevalence_low"]["evpi_per_cohort"] > rows["scenario.no_cascade"]["evpi_per_cohort"] > rows["base"]["evpi_per_cohort"] > rows["scenario.societal"]["evpi_per_cohort"]
    assert rows["scenario.prevalence_low"]["evpi_per_cohort"] == pytest.approx(119588, abs=3)


def test_the_figures_in_the_rows_are_the_sheets_in_the_sources_dollars():
    rows = {r["key"]: r for r in pv.adoption_rows()}
    b = rows["scenario.assay_high"]
    assert b["incremental_cost"] == pytest.approx(tp.printed("scenario.assay_high.cost").value * 1e6) and b["incremental_qalys"] == tp.printed("scenario.assay_high.qalys").value
    assert tp.SOURCE_PRICE_YEAR == 2020 and pv.THRESHOLD == 100000.0 and pv.COHORT == 100000.0


# ── the plan ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_plans_value_is_the_rows_value_times_the_members_it_would_test_over_the_cohort():
    row = {"evpi_per_cohort": 12000.0}
    assert pv.plan_value(row, 250000.0) == pytest.approx(12000.0 * 2.5) and pv.plan_value({"evpi_per_cohort": None}, 1e6) is None


def test_the_view_holds_the_budget_untouched_and_scales_by_the_members_tested():
    v = pv.view()
    assert v["budget"] == pb.run() and v["scenarios"] == pb.scenarios()
    assert v["members_tested_over_five_years"] == pytest.approx(sum(y["tests"] for y in pb.run()["years"]))
    base = next(r for r in v["adoption"] if r["key"] == "base")
    assert base["plan_value"] == pytest.approx(base["evpi_per_cohort"] * v["members_tested_over_five_years"] / 100000.0)
    smaller = pv.view({"plan_members": 100000.0})
    assert smaller["members_tested_over_five_years"] < v["members_tested_over_five_years"]
    assert v["label"] == "Hypothetical, based on assumptions" and v["price_year_of_the_value_of_information"] == 2020 and v["cohort_context"] is None


# ── the cohort aggregate, as context ─────────────────────────────────────────────────────────────────────────────────

def _aggregate(**over):
    base = {"schema_version": "cohort-aggregate-0.1", "generated": "2026-11-23", "disclosure": {"min_cell": 5, "rules": []}, "cohort": {"genomes_found": 50},
            "findings_by_category": [{"label": "Pharmacogenomics", "genomes": ">45", "of": 50}, {"label": "Carrier Screening", "genomes": 27, "of": 50},
                                     {"label": "Compound Interaction", "genomes": "<5", "of": 50}],
            "genes_in_at_least_k_genomes": [{"label": "CYP2C19", "genomes": 25, "of": 50}, {"label": "TPMT", "genomes": 5, "of": 50}],
            "decisions": [{"decision": "CYP2C19 / clopidogrel", "genomes": 23, "of": 50, "withheld": None},
                          {"decision": "HLA-B*57:01 / abacavir", "genomes": "<5", "of": 50, "withheld": "the decision is carried by fewer than 5 genomes"}]}
    base.update(over)
    return base


def _write(tmp_path, data):
    p = tmp_path / "cohort_aggregate.json"
    p.write_text(json.dumps(data))
    return p


def test_the_cohort_context_carries_the_aggregates_counts_and_its_own_suppression(tmp_path):
    ctx = pv.cohort_context(_write(tmp_path, _aggregate()))
    assert ctx["genomes"] == 50 and ctx["min_cell"] == 5
    assert [c["genomes"] for c in ctx["categories"]] == [">45", 27, "<5"]
    assert [d["genomes"] for d in ctx["decisions"]] == [23, "<5"] and ctx["decisions"][1]["withheld"]
    assert "not a sample of any population" in ctx["says"] and "no figure of this view uses it" in ctx["says"]
    assert ctx["tier1_genes_in_at_least_k"] == [] and ctx["says"].startswith("These are counts across 50 public genomes")
    assert "None of the tier 1 genes is among the genes carried by at least 5 of them" in ctx["says"]
    assert set(ctx) == {"genomes", "min_cell", "generated", "categories", "decisions", "tier1_genes_in_at_least_k", "says"}      # nothing per genome


def test_a_tier_1_gene_in_the_aggregate_changes_what_the_context_says_instead_of_being_ignored(tmp_path):
    ctx = pv.cohort_context(_write(tmp_path, _aggregate(genes_in_at_least_k_genomes=[{"label": "BRCA1", "genomes": 6, "of": 50}, {"label": "CYP2C19", "genomes": 25, "of": 50},
                                                                                  {"label": "LDLR", "genomes": 5, "of": 50}])))
    assert ctx["tier1_genes_in_at_least_k"] == ["BRCA1", "LDLR"]
    assert "BRCA1, LDLR" in ctx["says"] and "None of the tier 1 genes" not in ctx["says"] and "cannot inform" not in ctx["says"]
    assert set(pv.TIER1_GENES) == {"BRCA1", "BRCA2", "MLH1", "MSH2", "MSH6", "PMS2", "EPCAM", "LDLR", "APOB", "PCSK9"}


@pytest.mark.parametrize("over, why", [({"schema_version": "something-else"}, "not the aggregate-only report"), ({"disclosure": {"min_cell": 3}}, "below the 5"),
                                       ({"disclosure": {}}, "below the 5"), ({"cohort": {"genomes_found": 4}}, "fewer than k"),
                                       ({"genome_ids": ["a", "b"]}, "per-genome data"), ({"paths": ["/x"]}, "per-genome data")])
def test_a_file_that_is_not_the_aggregate_only_report_is_refused(tmp_path, over, why):
    with pytest.raises(pv.CohortAggregateError, match=why):
        pv.cohort_context(_write(tmp_path, _aggregate(**over)))


def test_the_context_enters_no_figure_of_the_view(tmp_path):
    p = _write(tmp_path, _aggregate())
    with_ctx, without = pv.view(cohort_aggregate=p), pv.view()
    for key in ("budget", "scenarios", "adoption", "members_tested_over_five_years"):
        assert with_ctx[key] == without[key]


# ── the page, the CSV and the writer ─────────────────────────────────────────────────────────────────────────────────

def test_the_page_and_the_csv_carry_the_same_numbers_and_the_label_travels(tmp_path):
    html = render_program_view(cohort_aggregate=_write(tmp_path, _aggregate()))
    v = pv.view()
    assert "Hypothetical, based on assumptions" in html and "2020" in html
    rows = list(csv.DictReader(io.StringIO(pv.csv_text(v))))
    assert [r["key"] for r in rows] == [r["key"] for r in v["adoption"]]
    for r, src in zip(rows, v["adoption"], strict=True):
        cell = re.search(rf'data-key="{re.escape(src["key"])}" data-col="voi">([^<]*)<', html).group(1)
        assert cell == pv.shown_money(src["evpi_per_cohort"])
        assert (r["value_of_information_per_100000_usd_2020"] == "") == (src["evpi_per_cohort"] is None)
        assert r["status"] == src["status"]
    assert "23 of 50" in html and "&lt;5 of 50" in html


def test_the_page_says_why_a_row_has_no_value_and_names_the_rows_it_cannot_value():
    html = render_program_view()
    assert "no spread to read" in html and "intervals skewed" in html and "disagree in sign" in html
    assert "the rows nearest the threshold" in html.lower() and "below the precision of what is printed" in html


def test_the_writer_writes_two_files_and_a_refusal_writes_nothing(tmp_path):
    page, table = writer.write(tmp_path / "ok")
    assert page.name == "program_view.html" and table.name == "program_view.csv" and page.read_text().startswith("<!DOCTYPE html>")
    bad = tmp_path / "bad.json"
    bad.write_text(json.dumps(_aggregate(schema_version="x")))
    assert writer.main(["--out", str(tmp_path / "refused"), "--cohort-aggregate", str(bad)]) == 2
    assert not (tmp_path / "refused").exists()
    assert writer.main(["--out", str(tmp_path / "refused2"), "--set", "no_such_key=1"]) == 2 and not (tmp_path / "refused2").exists()
    assert writer.main(["--out", str(tmp_path / "ok2"), "--set", "plan_members=200000"]) == 0 and (tmp_path / "ok2" / "program_view.html").exists()


def test_no_per_person_text_reaches_the_page():
    html = render_program_view()
    for forbidden in ("rs1", "NA12878", "HG00", "genotype", "/Users/"):
        assert forbidden not in html


def test_a_probability_printed_as_0_or_1_carries_an_upper_bound_not_nothing_e36():
    """E-36: 6 of 12 payer rows printed "no value read". A probability printed as 0 or 1 now gets the value of information's upper bound from the
    printed precision; a row with a computed value, and one that disagrees in sign, carry none."""
    row = pv.read_row("x", "x", *BASE, 1.0)
    mean = row["net_benefit"]
    z = abs(pv._N.inv_cdf(1.0 - pv.PRINT_PRECISION))
    assert row["evpi_per_cohort"] is None and row["evpi_upper_bound"] == pv.evpi_normal(mean, abs(mean) / z) > 0
    assert pv.read_row("x", "x", *BASE, 0.0)["evpi_upper_bound"] > 0
    assert "evpi_upper_bound" not in pv.read_row("x", "x", *BASE, 0.9)
    from report import program_view as page
    import inspect
    assert "at most" in inspect.getsource(page)
