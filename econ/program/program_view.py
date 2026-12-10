# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The program-level view for a payer: a plan's budget impact, the value of information about adopting the program, and the 50-genome public cohort as context (A43, 2026-11-28).

Layer: L2 economics, program level, beside `tier1_panel.py` (A6) and `payer_budget.py` (A12). It holds published figures and a plan's own inputs and reads no genome and no run; its one optional file is the
aggregate-only cohort report (`tools/research/cohort_aggregate.py`), which holds counts and medians and nothing about any one genome. `econ/` never imports it (`tests/structure/test_program_boundary.py`). The project's
wording travels with every figure: "Hypothetical, based on assumptions".

D3 (the author, 2026-11-28): the comprehensive and the professional report carry it as a section of their own, `report/program_view.py::render_program_section`, written by `report/assemble.py` and read by nothing else
in a run. It is never added to a personal total, headline or value, and no personal figure reads from it (`tests/unit/test_program_view_in_reports_d3.py` removes the section and compares what is left). The report's section
has no cohort part: that needs an aggregate file a tool writes, and a run never reads a cohort folder.

THREE PARTS, EACH SAYING WHAT IT RESTS ON.

1. Budget impact: `payer_budget.run` (A12) at the plan's inputs, with its scenario table, unchanged. Costs only; it has no health term and so no value of information.

2. The value of information about ADOPTING the program, from the source's own printed uncertainty. The tier 1 article (Guzauskas et al. 2023) prints, for its base case and each scenario, the incremental cost and QALYs per
100,000 screened with 95% uncertainty intervals, and the probability that screening is cost-effective at USD 100,000 per QALY in 5,000 simulations. Adopting is worth the net monetary benefit
`NB = threshold x QALYs - cost` against 0 for not adopting. The article does not print the spread of NB, so it is read from what it does print, under one stated assumption: that NB is normal. Then
`P(NB > 0) = Phi(mean / sigma)` and the printed probability gives `sigma = mean / z(p)`; the expected value of perfect information is
`E[max(NB, 0)] - max(mean, 0) = sigma x (phi(|z|) - |z| x (1 - Phi(|z|)))`, per 100,000 screened, and a plan's is that times the members it would test over 100,000.
THE ASSUMPTION IS CHECKED BEFORE A NUMBER IS GIVEN. The implied `sigma` must lie between what the printed intervals allow for the spread of `NB`: from `|threshold x sdQ - sdC|` (the two intervals perfectly
correlated) to `hypot(threshold x sdQ, sdC)` (independent), each interval read as 95% (`sd = (high - low) / 3.92`). A row that fails the check (the cost and QALY intervals are skewed, or the printed probability
disagrees in sign with the mean net benefit) gets NO value of information and says why; a row whose probability is printed as 0 or 1 has no spread to read and is shown as that, not as zero dollars. Dollars stay in
the source's price year (2020), because the threshold is a policy figure in that year and restating the costs alone would move the net benefit. Only the base case and the scenarios print costs and QALYs;
the age rows print a probability and an ICER only, so they carry no value of information.

3. The 50-genome public cohort, as context and never as an input. Lane D's aggregate report over the public genomes (cells under k shown as "<k", medians only, no per-genome figure) says how often each category and
each pharmacogenomic decision is carried. It cannot inform the tier 1 carrier rates (each condition is carried by fewer than k genomes), and the view says so. The loader refuses a file that is not that report.
"""
from __future__ import annotations

import json
import math
from pathlib import Path
from statistics import NormalDist
from typing import Any

from econ.program import payer_budget as pb
from econ.program import tier1_panel as tp

LABEL = tp.LABEL
THRESHOLD = tp.printed_value("frame.threshold")            # USD per QALY, in the source's 2020 dollars
COHORT = tp.printed_value("frame.cohort")                  # the people each printed result is per
SOURCE = tp.SOURCE_SHORT
CI_WIDTH = 3.92                                            # 2 x 1.96: an interval read as 95%
SIGMA_TOLERANCE = 1e-9
AGGREGATE_SCHEMA = "cohort-aggregate-0.1"
MIN_K = 5
#: the genes of the three CDC Tier 1 conditions: hereditary breast and ovarian cancer, Lynch syndrome, familial hypercholesterolemia
TIER1_GENES = ("BRCA1", "BRCA2", "MLH1", "MSH2", "MSH6", "PMS2", "EPCAM", "LDLR", "APOB", "PCSK9")
_N = NormalDist()

#: why a row has no value of information
#: how close to 0 or 1 a probability printed as 0 or 1 can be: the printed precision (two decimals, so half of 0.01); an assumption, said on the row
PRINT_PRECISION = 0.005
NO_SPREAD = "the printed probability is 0 or 1, so there is no spread to read: the value is below the precision of what is printed"
SIGN_DISAGREES = "the printed probability and the mean net benefit disagree in sign, so no normal net benefit gives both"
NOT_NORMAL = ("the printed cost and QALY intervals do not allow a normal net benefit with the printed probability "
              "(the distributions are skewed), so no value of information is read from them")


class CohortAggregateError(ValueError):
    """A file given as the cohort aggregate is not the aggregate-only report, or its disclosure rule is weaker than the one the view relies on."""


def evpi_normal(mean: float, sigma: float) -> float:
    """The expected value of perfect information of adopting (net benefit ~ Normal(mean, sigma^2)) against not adopting (0): `E[max(NB, 0)] - max(mean, 0)`."""
    if sigma <= 0:
        raise ValueError("sigma must be positive")
    z = abs(mean) / sigma
    return sigma * (_N.pdf(z) - z * (1.0 - _N.cdf(z)))


def spread_bounds(sd_cost: float, sd_qaly: float, threshold: float = THRESHOLD) -> tuple[float, float]:
    """The smallest and largest spread of `threshold x QALYs - cost` the two spreads allow: perfectly correlated, independent."""
    return abs(threshold * sd_qaly - sd_cost), math.hypot(threshold * sd_qaly, sd_cost)


def _sd(low: float, high: float) -> float:
    return (high - low) / CI_WIDTH


def read_row(key: str, label: str, cost_m: tuple[float, float, float], qalys: tuple[float, float, float], probability: float,
             threshold: float = THRESHOLD) -> dict[str, Any]:
    """One printed result (incremental cost in USD million and QALYs, each with its 95% interval, per 100,000 screened, and the probability cost-effective) read as a value of information, or as why it cannot be.

    The money in the returned row is in USD (the source's 2020 dollars), per the people the source's cohort holds."""
    cost, qaly = cost_m[0] * 1e6, qalys[0]
    mean = threshold * qaly - cost
    sd_c, sd_q = _sd(cost_m[1], cost_m[2]) * 1e6, _sd(qalys[1], qalys[2])
    lo, hi = spread_bounds(sd_c, sd_q, threshold)
    row: dict[str, Any] = {"key": key, "label": label, "incremental_cost": cost, "incremental_qalys": qaly, "probability": probability,
                           "net_benefit": mean, "spread_bounds": (lo, hi), "implied_sigma": None, "evpi_per_cohort": None, "status": "", "computed": False}
    if probability <= 0.0 or probability >= 1.0:
        row["status"] = NO_SPREAD
        # A BOUND, NOT NOTHING (E-36, 2026-12-02: "estimate, don't refuse"): a probability printed as 0 or 1 is read to the precision it is printed to
        # (two decimals, so within PRINT_PRECISION of the end), which fixes the smallest |z| and so the largest spread the normal net benefit can have;
        # the value of information is then at most the value at that spread. An upper bound, never a point value.
        if mean != 0.0:
            p_edge = (1.0 - PRINT_PRECISION) if probability >= 1.0 else PRINT_PRECISION
            z_edge = abs(_N.inv_cdf(p_edge))
            row["evpi_upper_bound"] = evpi_normal(mean, abs(mean) / z_edge)
        return row
    z = _N.inv_cdf(probability)
    if z == 0.0 or mean == 0.0 or (mean / z) <= 0.0:
        row["status"] = SIGN_DISAGREES
        return row
    sigma = mean / z
    row["implied_sigma"] = sigma
    if not (lo - SIGMA_TOLERANCE <= sigma <= hi + SIGMA_TOLERANCE):
        row["status"] = NOT_NORMAL
        return row
    row["evpi_per_cohort"] = evpi_normal(mean, sigma)
    row["status"] = "computed"
    row["computed"] = True
    return row


def _fig(key: str) -> Any:
    return tp.printed(key)


def _triple(prefix: str, name: str) -> tuple[float, float, float]:
    f = _fig(f"{prefix}.{name}")
    return float(f.value), float(f.low), float(f.high)


def scenario_keys() -> list[str]:
    """The scenario keys the sheet prints (each with cost, QALYs and a probability), in the order it prints them."""
    return [f.key.split(".")[1] for f in tp.figures() if f.key.startswith("scenario.") and f.key.endswith(".probability")]


def adoption_rows() -> list[dict[str, Any]]:
    """The base case and each printed scenario read as a value of information per 100,000 screened (USD, 2020 dollars)."""
    rows = [read_row("base", tp.BASE, _triple("base", "cost"), _triple("base", "qalys"), float(_fig("base.probability").value))]
    for k in scenario_keys():
        given = _fig(f"scenario.{k}.input")
        name = given.label.split(":")[0]
        rows.append(read_row(f"scenario.{k}", name, _triple(f"scenario.{k}", "cost"), _triple(f"scenario.{k}", "qalys"),
                             float(_fig(f"scenario.{k}.probability").value)))
        rows[-1]["changes"] = given.text or f"{given.label.split(': ', 1)[1]} {given.value:g}"
    return rows


def plan_value(row: dict[str, Any], members_tested: float) -> float | None:
    """A plan's value of information for a row: the row's value per cohort times the members it would test over the cohort size; None when the row has none."""
    if row["evpi_per_cohort"] is None:
        return None
    return row["evpi_per_cohort"] * members_tested / COHORT


def cohort_context(path: Path | str) -> dict[str, Any]:
    """The 50-genome aggregate's category counts, decision counts and the cohort size, with its own small-cell suppression, from `tools/research/cohort_aggregate.py`'s JSON.

    Refused: a file that is not that report (`schema_version`), one whose disclosure rule is weaker than k = 5, and one that carries a field the aggregate never writes."""
    data = json.loads(Path(path).read_text())
    if data.get("schema_version") != AGGREGATE_SCHEMA:
        raise CohortAggregateError(f"not the aggregate-only report: schema_version {data.get('schema_version')!r}")
    k = (data.get("disclosure") or {}).get("min_cell")
    if not isinstance(k, int) or k < MIN_K:
        raise CohortAggregateError(f"the aggregate's minimum cell is {k!r}, below the {MIN_K} this view relies on")
    n = (data.get("cohort") or {}).get("genomes_found")
    if not isinstance(n, int) or n < MIN_K:
        raise CohortAggregateError("the aggregate does not say how many genomes it covers, or covers fewer than k")
    for forbidden in ("genome_ids", "samples", "individuals", "paths", "input_hashes"):
        if forbidden in data:
            raise CohortAggregateError(f"the aggregate carries {forbidden!r}: that is per-genome data, which the report never writes")
    listed = {r["label"] for r in data.get("genes_in_at_least_k_genomes", [])}
    tier1_listed = [g for g in TIER1_GENES if g in listed]
    if tier1_listed:
        reach = (f"These tier 1 genes are among the genes carried by at least {k} of them: {', '.join(tier1_listed)}. The counts are still not a "
                 "carrier rate, and no figure of this view uses them.")
    else:
        reach = (f"None of the tier 1 genes is among the genes carried by at least {k} of them, so the cohort cannot inform the carrier rates above, "
                 "and no figure of this view uses it.")
    return {
        "genomes": n, "min_cell": k, "generated": data.get("generated"),
        "categories": [{"label": r["label"], "genomes": r["genomes"], "of": r["of"]} for r in data.get("findings_by_category", [])],
        "decisions": [{"decision": r["decision"], "genomes": r["genomes"], "of": r["of"], "withheld": r.get("withheld")} for r in data.get("decisions", [])],
        "tier1_genes_in_at_least_k": tier1_listed,
        "says": f"These are counts across {n} public genomes, not a sample of any population. " + reach,
    }


def view(overrides: dict[str, Any] | None = None, cohort_aggregate: Path | str | None = None) -> dict[str, Any]:
    """The whole view for a plan: its budget (`payer_budget.run` and its scenarios), the value of information about adopting at the members it would test, and the cohort context if a file is given."""
    budget = pb.run(overrides)
    members = float(sum(y["tests"] for y in budget["years"]))
    rows = adoption_rows()
    for r in rows:
        r["plan_value"] = plan_value(r, members)
    return {
        "label": LABEL, "source": SOURCE, "price_year_of_the_value_of_information": tp.SOURCE_PRICE_YEAR, "threshold": THRESHOLD, "cohort": COHORT,
        "budget": budget, "scenarios": pb.scenarios(overrides), "members_tested_over_five_years": members, "adoption": rows,
        "cohort_context": cohort_context(cohort_aggregate) if cohort_aggregate else None,
    }


# ── the page's words and the CSV, written here so the renderer adds none ──────────────────────────────────────────────────────

def shown_money(value: float | None) -> str:
    """Whole dollars, as the budget page prints them (`payer_budget.shown_cell`, which is `core.format.money`)."""
    return "" if value is None else pb.shown_cell(value, pb.USD)


def short_status(status: str) -> str:
    """The one-line form of a row's status, for its table cell."""
    return {"computed": "", NO_SPREAD: "no spread to read (printed as 0 or 1)", SIGN_DISAGREES: "probability and mean disagree in sign",
            NOT_NORMAL: "intervals skewed: no value read"}[status]


def plan_rows(v: dict[str, Any]) -> list[dict[str, Any]]:
    """What the hypothetical plan itself assumes: the budget's plan-and-uptake inputs, each with its tier (published, derived or assumption) and where it comes from."""
    return [{"key": r["key"], "label": r["label"], "shown": r["shown"], "tier": r["tier"], "basis": r["where"] or r["source"]}
            for r in pb.input_rows(v["budget"]) if r["group"] == pb.PLAN]


def tier_counts(v: dict[str, Any]) -> dict[str, int]:
    """How many of the budget's inputs are published, derived or assumptions of the analysis."""
    counts = {"published": 0, "derived": 0, "assumption": 0}
    for r in pb.input_rows(v["budget"]):
        counts[r["tier"]] += 1
    return counts


def limits(v: dict[str, Any]) -> tuple[tuple[str, str], ...]:
    """What this view is not, and what it cannot say: six short statements (heading, text), every number read from the view."""
    values = v["budget"]["values"]
    counts = tier_counts(v)
    coverage = values["uptake_coverage_by_year"]
    no_value = sum(1 for r in v["adoption"] if not r["computed"])
    return (
        ("Not about you", "This section is about a hypothetical health plan, not about you. It reads no genome and no result of this report, so it is the same in "
                          "every report. Nothing in it is added to any total, headline or value elsewhere in this report, and none of those takes a figure from it."),
        ("A hypothetical plan, built on assumptions",
         f"The plan is hypothetical: {values['plan_members']:,.0f} members under 65, {values['churn_per_year']:.0%} of them leaving each year, and the members aged "
         f"{values['age_from']:.0f} to {values['age_to']:.0f} tested until {coverage[0]:.0%} of those eligible have been tested by the end of year 1 and {coverage[-1]:.0%} by the end of "
         f"year {len(coverage)}, which is a convention for the maximum, not a forecast. Of its {sum(counts.values())} inputs, {counts['published']} are printed in the source article, {counts['derived']} are derived from printed figures "
         f"and {counts['assumption']} are assumptions of this analysis, because the article prints no figure. A real plan would replace them with its own."),
        ("One source, one country", "The costs, rates and effects come from one published model of screening for hereditary breast and ovarian cancer, Lynch syndrome and "
                                    "familial hypercholesterolemia in adults in the United States (" + SOURCE + "). They are only as good as that model's inputs, and no claims data "
                                    "from any plan or payer entered here."),
        ("What each part can and cannot say", "The budget covers five years, is undiscounted and counts costs only: it says what testing would add to spending, not whether the "
                                              "spending is worth it. The value of information is read from the article's printed uncertainty under one assumption, that net "
                                              f"benefit is normal. {no_value} of the {len(v['adoption'])} rows get no value because the printed figures do not allow that "
                                              "reading, and each says why."),
        ("Two price years", f"The budget is in {v['budget']['price_year']} dollars: the article's 2020 dollars restated by the medical-care price index alone. The value of information "
                            f"stays in 2020 dollars, because its threshold, USD {THRESHOLD:,.0f} per QALY, is a policy figure of that year. The two are not comparable line by line."),
        ("Not advice", "A test price here is an input to arithmetic, never a recommendation. This is not product pricing advice, and it is not a recommendation for or against "
                       "any plan adopting a screening program."),
    )


def page_text(v: dict[str, Any], cohort_part: bool = True) -> dict[str, Any]:
    """The page's prose. Every sentence that travels with the figures is written here, not in the renderer. `cohort_part` says whether the page has the third part (the 50 public genomes): the report's section has not."""
    done = [r for r in v["adoption"] if r["computed"]]
    top = max(done, key=lambda r: r["evpi_per_cohort"]) if done else None
    where = (f"The largest value read is USD {top['evpi_per_cohort']:,.0f} per {int(COHORT):,} screened ({top['label']})." if top else
             "No row of the source's table gives a value of information.")
    cohort_note = ("The 50 public genomes", "Counts across 50 public genomes, not a sample of any population, with every cell under 5 shown as '<5' and no "
                   "figure for any one genome. They are context for what a plan's members' genomes tend to carry, and no figure above uses them; the "
                   "sentence above the tables says whether any tier 1 gene reaches the aggregate's threshold.")
    return {
        "title": "A payer's view of the screening program: what it adds to a budget, and what more evidence would be worth",
        "label": LABEL,
        # the report section's badge (D3): the economics parity audit accepts a figure that is not a canonical result of the person's economics only inside a container that
        # carries one of its badge words ("HYPOTHETICAL:" is the project's, for a figure on the model's own assumptions) and is marked as an illustration; the sentence says what that
        # means here, and the section is read by nothing else
        "stamp": ("HYPOTHETICAL:", "a plan's view, not this genome's value. Every figure here rests on a published model and on the plan's own assumptions, and none is "
                                   "added to any total, headline or value in this report."),
        "limits": limits(v),
        "plan": plan_rows(v),
        "intro": ("A hypothetical plan, built from a published model's figures and the plan's own inputs, with no genome in it. The first part is the "
                  "budget impact of testing, the plan's affordability question. The second asks a different one: before deciding to adopt the program, "
                  "what would it be worth to know for certain whether it is worth adopting?"
                  + (" The third shows how often categories and pharmacogenomic decisions turn up in 50 public genomes, as context only." if cohort_part else "")),
        "notes": (
            ("What the value of information is", "The expected gain, in net monetary benefit (health valued at USD " + f"{THRESHOLD:,.0f}"
             + " per QALY, less the change in cost), of learning the true net benefit before choosing whether to adopt. It is zero when the choice "
             "would be the same whatever is learned, and largest when adopting is close to a coin toss. Per 100,000 people screened, and for a "
             "plan, that figure times the members it would test over five years divided by 100,000."),
            ("How it is read from the printed figures", "The source prints the spread of cost and QALYs and the probability that screening is "
             "cost-effective, not the spread of net benefit. This view takes net benefit as normal, reads its spread from the printed probability, "
             "and gives a value only where that spread lies between what the printed intervals allow (from the two intervals perfectly correlated "
             "to independent). The dollars are the source's 2020 dollars, because the threshold is a policy figure in that year."),
            ("Rows with no value", "Three things can stop a row: a printed probability of 0 or 1 (no spread to read: the value is below the precision "
             "of what is printed, which is not the same as zero); a probability that disagrees in sign with the mean net benefit; and intervals so "
             "skewed that no normal net benefit gives the printed probability. The rows nearest the threshold, where information would matter "
             "most, are the ones the printed figures cannot value."),
            ("What it says here", where + " Beside a program that costs tens of millions of dollars per 100,000 screened, these are small: under the "
             "source's own uncertainty the adoption decision is already well informed wherever it can be read."),
            *((cohort_note,) if v["cohort_context"] else ()),
        ),
        "source": tp.SOURCE,
    }


def _csv_line(cells: list[Any]) -> str:
    """One CSV line: a cell is quoted when it holds a comma, a quote or a line break, and a quote inside it is doubled."""
    out = []
    for c in cells:
        t = "" if c is None else str(c)
        out.append('"' + t.replace('"', '""') + '"' if any(ch in t for ch in ',"\n\r') else t)
    return ",".join(out)


def csv_text(v: dict[str, Any]) -> str:
    """The adoption rows as CSV: the page's table, from the same rows."""
    lines = [_csv_line(["key", "label", "incremental_cost_usd", "incremental_qalys", "probability_cost_effective", "net_benefit_usd", "implied_sigma_usd",
                        "sigma_lower_bound_usd", "sigma_upper_bound_usd", "value_of_information_per_100000_usd_2020", "plan_value_usd_2020", "status"])]
    for r in v["adoption"]:
        def cell(x):
            return "" if x is None else repr(float(x))
        lines.append(_csv_line([r["key"], r["label"], cell(r["incremental_cost"]), cell(r["incremental_qalys"]), cell(r["probability"]), cell(r["net_benefit"]),
                                cell(r["implied_sigma"]), cell(r["spread_bounds"][0]), cell(r["spread_bounds"][1]), cell(r["evpi_per_cohort"]),
                                cell(r.get("plan_value")), r["status"]]))
    return "\n".join(lines) + "\n"
