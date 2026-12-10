# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Lynch decisions and Kastrinos 2021 (final correction round, 2026-10-23). Kastrinos compares colonoscopy schedules among carriers who are
already known, so it is NOT the value of identifying a carrier: the decision's own value is the model of identification against no
identification that the engine's evidence ranking selects (the PRIMARY DECISION-RELEVANT COMPARISON), and Kastrinos's table is carried beside
it as the SECONDARY PUBLISHED-STRATEGY COMPARISON, recomputed from its printed totals, never in a total. A value with no published model is
labeled hypothetical. Public data only."""
from __future__ import annotations

import csv
import itertools
import os
import pathlib
import shutil
import subprocess
import sys

import pytest

from econ import currency as cx
from econ import lynch_surveillance as LS
from econ import modeled_total as MT
from econ import params as ep
from econ import validation_record as VR

ROOT = pathlib.Path(__file__).resolve().parents[2]
TABLE2 = ROOT / "tests" / "fixtures" / "published" / "kastrinos2021_table2.tsv"
WTP = float(ep.value("wtp_per_qaly"))      # the registered threshold, in the price year's dollars (2026), never typed
# Kastrinos's printed costs are 2019 USD. The net monetary benefit sets them against the threshold, which is in the price year's
# dollars, so each cost term is restated by the one CPI series (read from the data file, independent of `MT.price_factor`).
PF = cx.cpi_medical_care()[ep.price_year()] / cx.cpi_medical_care()[2019]
GENES = ("MLH1", "MSH2", "MSH6", "PMS2")


def _table():
    rows = [r for r in csv.reader((l for l in TABLE2.read_text(encoding="utf-8").splitlines() if not l.startswith("#")), delimiter="\t")][1:]
    out = []
    for gene, strat, q, _ly, inc, cost, icer in rows:
        iv, start = strat.replace("Q", "").replace("Y, Start age", "").split()
        out.append((gene, int(iv), int(start), float(q), round(float(inc.strip("%")) / 100, 4), float(cost.replace("$", "").replace(",", "")), icer))
    return out


def _build(gene, sex, age):
    row = {"kind": "coi", "gene": gene, "label": f"{gene} pathogenic", "coi_key": "Colorectal", "condition": "Colorectal", "econ_inert": False,
           "clinical_state": ""}
    return MT.build(disease_rows=[row], fwe_rows=[], pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0, alt_wtp=None,
                    sex=sex, age=age)


def _selected(mt):
    (d,) = [x for x in mt["decisions"] if x["decision_key"] == "colorectal_surveillance"]
    return d


# ── the source's table, as printed ─────────────────────────────────────────────────────────────────────────────────────────────
def test_the_transcribed_table_in_the_engine_is_the_source_table_as_printed():
    t = _table()
    assert tuple((g, iv, sa, q, inc, cost) for g, iv, sa, q, inc, cost, _ in t) == tuple(LS.KASTRINOS_TABLE2)
    assert tuple(icer for *_, icer in t) == tuple(LS.KASTRINOS_TABLE2_ICER)


# ── dominance, the frontier and the optimal strategy, from the printed totals ──────────────────────────────────────────────────
@pytest.mark.parametrize("gene", GENES)
def test_the_classification_and_the_optimal_strategy_follow_from_the_printed_totals(gene):
    c = MT.lynch_published_strategy_comparison(gene)
    assert c["reproduction"]["classification_matches_printed_column"] is True       # every 'Dominated' and '--' as the source prints them
    assert c["reproduction"]["optimal_matches_highest_nmb_at_wtp"] is True
    o = LS.OPTIMAL[gene]
    assert c["optimal_strategy"] == f"colonoscopy every {o.interval_years} years from age {o.start_age}" == c["optimal_by_nmb_at_wtp"]
    assert all(x["class"] in ("frontier", "dominated") for x in c["strategies"])    # the table has no extended dominance


def test_the_frontiers_are_the_sources():
    assert MT.lynch_published_strategy_comparison("MLH1")["frontier"] == ["colonoscopy every 2 years from age 25", "colonoscopy every 1 years from age 25"]
    assert MT.lynch_published_strategy_comparison("MSH2")["frontier"] == [f"colonoscopy every {i} years from age 25" for i in (3, 2, 1)]
    assert MT.lynch_published_strategy_comparison("MSH6")["frontier"] == ["colonoscopy every 3 years from age 35", "colonoscopy every 3 years from age 25"]
    assert MT.lynch_published_strategy_comparison("PMS2")["frontier"] == ["colonoscopy every 3 years from age 40"]


def test_extended_dominance_is_detected_when_it_occurs():
    # (name, QALYs, cost): B lies above the line from A to C, so a mix of A and C beats it
    status, hull = MT._classify([("A", 10.0, 0.0), ("B", 10.5, 1500.0), ("C", 11.0, 2000.0), ("D", 9.0, 500.0)])
    assert [status[i] for i in range(4)] == ["frontier", "extended-dominated", "frontier", "dominated"] and hull == [0, 2]


# ── net monetary benefit against each comparator: the two figures that were confused ───────────────────────────────────────────
def test_the_two_comparisons_of_mlh1_and_msh2_are_the_arithmetic_of_the_printed_rows():
    mlh1, msh2 = (MT.lynch_published_strategy_comparison(g)["comparisons"] for g in ("MLH1", "MSH2"))
    nxt, least = mlh1
    assert nxt["comparator"] == "colonoscopy every 2 years from age 25"
    assert nxt["dqaly"] == pytest.approx(29.506 - 29.433, abs=1e-9) and nxt["dcost_2019"] == pytest.approx(40783.80 - 37514.06, abs=0.005)
    assert nxt["nmb_at_wtp"] == pytest.approx(WTP * 0.073 - 3269.74 * PF, abs=0.005) == pytest.approx(4791.63, abs=0.005)      # was 4,030.26 (x F)
    assert least["comparator"] == "colonoscopy every 5 years from age 40"
    assert least["nmb_at_wtp"] == pytest.approx(WTP * (29.506 - 27.867) - (40783.80 - 102074.89) * PF, abs=0.005) == pytest.approx(267732.75, abs=0.005)   # was 225,191.09 (x F)
    nxt, least = msh2
    assert nxt["comparator"] == "colonoscopy every 3 years from age 25"
    assert nxt["nmb_at_wtp"] == pytest.approx(WTP * 0.028 - 908.26 * PF, abs=0.005) == pytest.approx(2249.12, abs=0.005)      # was 1,891.74 (x F)
    assert least["nmb_at_wtp"] == pytest.approx(WTP * (29.696 - 29.032) - (26231.66 - 51362.57) * PF, abs=0.005) == pytest.approx(108822.34, abs=0.005)   # was 91,530.91 (x F)
    # the same optimal strategy, two comparators: neither figure stands for the other
    assert nxt["optimal"] == least["optimal"] and nxt["comparator"] != least["comparator"]


@pytest.mark.parametrize("gene", ["MSH6", "PMS2"])
def test_a_reference_strategy_has_no_next_efficient_comparison(gene):
    nxt, least = MT.lynch_published_strategy_comparison(gene)["comparisons"]
    assert nxt["nmb_at_wtp"] is None and nxt["comparator"] is None and "reference" in nxt["note"]
    assert least["nmb_at_wtp"] > 0


@pytest.mark.parametrize("gene", GENES)
def test_the_nmb_of_every_printed_strategy_uses_one_comparator(gene):
    c = MT.lynch_published_strategy_comparison(gene)
    ref = next(x for x in c["strategies"] if x["class"] == "frontier")
    for x in c["strategies"]:
        assert x["nmb_vs_frontier_reference"] == pytest.approx(WTP * (x["qaly"] - ref["qaly"]) - (x["cost_2019"] - ref["cost_2019"]) * PF, abs=0.005)
    assert max(c["strategies"], key=lambda x: x["nmb_vs_frontier_reference"])["strategy"] == c["optimal_strategy"]


# ── what the printed ICERs can and cannot be used to reproduce ─────────────────────────────────────────────────────────────────
def test_three_of_four_printed_icers_reproduce_and_the_msh2_one_does_not():
    steps = {(g, x["strategy"]): x for g in GENES for x in MT.lynch_published_strategy_comparison(g)["icer_steps"]}
    assert len(steps) == 4 and sum(x["printed_reproduced"] for x in steps.values()) == 3
    bad = steps[("MSH2", "colonoscopy every 2 years from age 25")]
    assert bad["printed_reproduced"] is False and bad["icer_printed"] == 29298.71 and bad["icer_recomputed"] == pytest.approx(32437.86, abs=0.01)
    assert bad["dqaly_implied_by_printed_icer"] == pytest.approx(0.0310, abs=1e-4) and bad["dqaly"] == pytest.approx(0.028)
    assert steps[("MLH1", "colonoscopy every 1 years from age 25")]["icer_recomputed"] == pytest.approx(44790.96, abs=0.01)


def test_the_source_text_cites_a_pms2_icer_that_no_printed_pair_reproduces():
    pms2 = [r for r in LS.KASTRINOS_TABLE2 if r[0] == "PMS2"]
    opt = next(r for r in pms2 if (r[1], r[2]) == (3, 40))
    ratios = [(opt[5] - r[5]) / (opt[3] - r[3]) for r in pms2 if r is not opt]
    assert not any(abs(x - 2216.81) < 25 for x in ratios)


# ── the decision's own value (primary) and the comparison beside it (secondary) ────────────────────────────────────────────────
def test_kastrinos_is_not_a_registered_value_of_any_decision():
    assert not any(c.source == "PMID 33839100" or "Kastrinos" in str(c.label) for c in MT.CARRIER_VALUES)
    assert not hasattr(MT, "_lynch_published_cv") and not hasattr(MT, "BASIS_PUBLISHED_SCALED")


@pytest.mark.parametrize("gene,sex", list(itertools.product(GENES, ("male", "female"))))
def test_every_lynch_decision_carries_the_labeled_secondary_comparison_and_it_is_never_its_value(gene, sex):
    d = _selected(_build(gene, sex, 45))
    c = d["published_strategy_comparison"]
    assert c["label"] == "Secondary published-strategy comparison" and c["gene"] == gene and c["in_totals"] is False
    assert "NOT the value of identifying" in c["question"]
    for x in c["comparisons"]:
        assert x["nmb_at_wtp"] is None or x["nmb_at_wtp"] != pytest.approx(d["nmb"], abs=1.0)


def test_other_decisions_carry_no_such_comparison():
    row = {"kind": "coi", "gene": "BRCA1", "label": "BRCA1", "coi_key": "Breast", "condition": "Breast", "econ_inert": False, "clinical_state": ""}
    mt = MT.build(disease_rows=[row], fwe_rows=[], pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0, alt_wtp=None,
                  sex="female", age=45)
    assert not any("published_strategy_comparison" in d for d in mt["decisions"])


def test_the_primary_is_the_published_model_at_its_own_age_and_the_recomputation_elsewhere():
    d30 = _selected(_build("MSH2", "male", 30))
    assert d30["decision"] == "carrier_lynch" and d30["model_basis"] == "PUBLISHED" and d30["nmb"] == pytest.approx(47746.89, abs=0.05)
    # F6 (2026-10-23) made the engine's recomputation the primary away from 30. Decision D-045 (2026-11-19): the recomputation rests on the
    # marginal-cost fraction, now an assumption, so it is DEFAULT / ASSUMPTION and the published model is the primary at every age, carried
    # from 30 (TRANSFERRED, research tier, never evidence there); the recomputation is the alternative, shown and never added.
    # At 45: primary carrier_lynch_msh2_male (HYPOTHETICAL, RECOMPUTED, 49,468.49) -> carrier_lynch (PUBLISHED, TRANSFERRED, 47,746.89)
    m45 = _build("MSH2", "male", 45)
    d45 = _selected(m45)
    assert d45["decision"] == "carrier_lynch" and d45["model_basis"] == "PUBLISHED" and d45["age_basis"]["class"] == "TRANSFERRED"
    assert d45["nmb"] == pytest.approx(47746.89, abs=0.05) and d45["status"] not in MT.EVIDENCE_SUPPORTED
    alts = {a["decision"]: a for a in m45["alternatives"]}
    assert alts["carrier_lynch_msh2_male"]["model_basis"] == "HYPOTHETICAL"
    assert alts["carrier_lynch_msh2_male"]["nmb"] == pytest.approx(49468.49, abs=0.05)
    # D-045: the published age-30 value IS now carried to a 70-year-old (was: "not carried ... the recomputation is far smaller"). It is
    # the primary, labeled as carried and research tier; the recomputation at 70, far smaller (3,733.00), is the alternative beside it
    m70 = _build("MLH1", "male", 70)
    d70 = _selected(m70)
    assert d70["decision"] == "carrier_lynch" and d70["age_basis"]["class"] == "TRANSFERRED"      # was carrier_lynch_mlh1_male
    assert d70["status"] not in MT.EVIDENCE_SUPPORTED and "age at identification" in {i["name"] for i in d70["inputs"]}
    (r70,) = [a for a in m70["alternatives"] if a["decision"] == "carrier_lynch_mlh1_male"]
    assert r70["model_basis"] == "HYPOTHETICAL" and r70["nmb"] < 0.1 * 47746.89


@pytest.mark.parametrize("gene", ["MSH6", "PMS2"])
def test_with_no_published_identification_model_the_engine_model_is_primary_and_hypothetical(gene):
    d = _selected(_build(gene, "male", 45))
    assert d["decision"] == f"carrier_lynch_{gene.lower()}_male" and d["model_basis"] == "HYPOTHETICAL"
    assert not [a for a in _build(gene, "male", 45)["alternatives"] if a["decision"] in ("carrier_lynch", "carrier_lynch_b45")]


# ── the model-basis counts, from the final registry ────────────────────────────────────────────────────────────────────────────
def test_values_with_no_published_model_are_labeled_hypothetical():
    by = {}
    for c in MT.CARRIER_VALUES:
        by.setdefault(MT.model_basis(c), []).append(c)
    assert set(by) == {MT.BASIS_PUBLISHED, MT.BASIS_HYPOTHETICAL}
    assert all(str(c.source).startswith(("analyst scenario", "econ/pediatric_models.py", "a decision model assembled")) or c.engine_built
               for c in by[MT.BASIS_HYPOTHETICAL])
    assert not any(c.engine_built for c in by[MT.BASIS_PUBLISHED])
    assert VR.model_basis_audit()["counts"] == {k: len(v) for k, v in sorted(by.items())}
    # A19 (2026-11-24): the HFE homozygote is priced by two models of the one decision (the calibrated row that leads, and de Graaff's
    # published parameters beside it), both this engine's run of a published model: 71 hypothetical rows became 72
    assert len(MT.CARRIER_VALUES) == len(by[MT.BASIS_PUBLISHED]) + len(by[MT.BASIS_HYPOTHETICAL]) == 99
    assert (len(by[MT.BASIS_PUBLISHED]), len(by[MT.BASIS_HYPOTHETICAL])) == (27, 72)
    # the PALB2 surveillance value is built here from Lowry's outcomes and unit costs (no source prints a per-carrier figure), so it is
    # hypothetical, as the Alport model is, and so is the HFE adult value (the source prints no per-homozygote figure at any age); the 27
    # published rows are printed results (Guzauskas 3, Wright 2, UK NSC 16, Bennette 6)
    assert next(c for c in MT.CARRIER_VALUES if c.key == "carrier_palb2_surveillance").engine_built
    assert MT.model_basis(next(c for c in MT.CARRIER_VALUES if c.key == "carrier_palb2_surveillance")) == MT.BASIS_HYPOTHETICAL


def test_the_engines_own_lynch_model_is_hypothetical_for_all_four_genes():
    eng = [c for c in MT.CARRIER_VALUES if c.key.startswith("carrier_lynch_") and c.engine_built]
    assert len(eng) == 8 and all(MT.model_basis(c) == MT.BASIS_HYPOTHETICAL and "hypothetical" in c.label for c in eng)


# ── the validation record ──────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_validation_record_states_what_was_reproduced_and_what_was_not():
    b = VR.build()
    # the counts are the outcome-targets ledger's since A5 (2026-11-23): the first three unchanged, and the observed-outcome
    # comparisons recorded, three misses and one consistent, none a validation
    assert b["counts"] == {"reproduced_against_source_outputs": 2,        # A16: the HFE model, and DARTH's Sick-Sicker tutorial
                           "cross_checked_against_a_model_by_others": 2,      # Lynch against Kastrinos 2021; clopidogrel against Dong 2023 (F3, 2026-11-28)
                           "cross_checked_between_two_engine_models": 1,      # A7: the legacy cohort model against the engine's
                           "printed_arithmetic_recomputed": 1, "restated_values_inverted_to_source_terms": 8,
                           "restated_value_misses": 0,                       # E-102 (2026-11-25): the CAD in-band decision restates its 2019-dollar cost, so it inverts
                           # A19 (2026-11-24): the calibrated HFE model's untreated mortality (UK Biobank) joins the four, a fourth miss
                           "checked_against_observed_outcomes": 5, "observed_outcome_misses": 4,
                           "externally_validated_against_observed_outcomes": 0}
    (c,) = b["published_comparisons"]
    assert c["label"] == "Secondary published-strategy comparison" and c["n_strategies"] == 20
    assert c["classification_matches_printed"] and c["optimal_matches_highest_nmb"]
    assert (c["printed_icers_reproduced"], c["printed_icers_not_reproduced"]) == (3, 1) and len(c["source_notes"]) == 3
    assert "Markov model itself" in c["not_reproducible"] and "Supplemental Table S4" in c["not_reproducible"]
    assert "not the value of identifying a carrier" in c["reading"]
    assert "more conservative" in b["cross_checks"][0]["reading"] and "not adjusted" in b["cross_checks"][0]["reading"]


# ── independent implementations, from the source's table alone ─────────────────────────────────────────────────────────────────
def _fixture(tmp_path):
    fx = tmp_path / "engine.csv"
    subprocess.run([sys.executable, str(ROOT / "tools" / "benchmark" / "lynch_published_fixture.py"), str(fx)], check=True, cwd=ROOT,
                   env={**os.environ, "PYTHONPATH": str(ROOT)})
    return fx


def test_an_independent_python_implementation_agrees_with_the_engine(tmp_path):
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "benchmark" / "lynch_published_check.py"), str(TABLE2), str(_fixture(tmp_path))],
                       capture_output=True, text=True, cwd=ROOT, env={**os.environ, "PYTHONPATH": str(ROOT)})   # the tool reads the registry threshold and the CPI series, so it needs the repo on its path (as the fixture call above)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "engine figures agree with the recomputation" in r.stdout and "printed ICERs not reproduced from the printed totals: 1" in r.stdout


@pytest.mark.skipif(shutil.which("Rscript") is None, reason="Rscript is not installed")
def test_an_independent_r_implementation_agrees_with_the_engine(tmp_path):
    r = subprocess.run(["Rscript", str(ROOT / "tools" / "lynch_published_check.R"), str(TABLE2), str(_fixture(tmp_path))],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "engine figures agree with the recomputation" in r.stdout and "printed ICERs not reproduced from the printed totals: 1" in r.stdout


# ── what the reports show: the two labeled comparisons, side by side ──────────────────────────────────────────────────────────
def test_the_dossier_validation_tile_counts_every_check():
    from report import economic_editions as ee

    class _P:
        external_checks = VR.build()
    # 1 printed table recomputed + 2 reproductions (HFE; A16's Sick-Sicker) + 2 cross-checks against a model by others (Lynch against Kastrinos; clopidogrel against Dong)
    assert ee._validation_tile(_P()) == (5, "checks against sources; none is external validation")      # 1 printed table recomputed + 2 reproductions + 2 cross-checks (F3 added the clopidogrel one)


def _lynch_reports():
    import re
    import html
    from report import economic_report as er
    from report.public_export import payload_from_json
    from test_release_pass3_2026_09_28 import _mt, _pages, _payload

    def text(h):
        h = re.sub(r"<style.*?</style>", " ", h, flags=re.S)
        return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", h))).strip()
    m, ff = _pages("hu4AE0F2")
    six = text(er.render_economic_report(payload_from_json(_payload(_mt("hu4AE0F2"))), "hu4AE0F2.vcf.gz", public=True))
    return m, ff, six


def test_the_lynch_reports_label_the_primary_and_the_secondary_comparison():
    m, ff, six = _lynch_reports()
    p1 = ff[:ff.find("Page 2")]
    # decision D-045 (2026-11-19): the primary is Guzauskas 2022's row, not the engine's model, so the primary comparison is its own:
    # "colonoscopy every 2 years to 75, against no surveillance" -> "colonoscopy surveillance after identification, against family
    # history-based testing alone"; the secondary published-strategy comparison is unchanged and still apart
    assert ("Primary decision-relevant comparison: colonoscopy surveillance after identification, against family history-based "
            "testing alone") in p1
    assert "Secondary published-strategy comparison" in ff[ff.find("Page 3"):]
    assert ("Primary decision-relevant comparison: Colonoscopy surveillance after identification versus family history-based testing "
            "alone") in six
    i = six.find("Secondary published-strategy comparison.")
    assert i > 0 and "no 'not identified' arm" in six[i:] and "One schedule, two comparators" in six[i:]      # the compact form of the six-page sheet
    p3 = ff[ff.find("Page 3"):]
    assert "no 'not identified' arm" in p3 and "the figures are not interchangeable" in p3                    # the full form of the methodology page
    # both figures of the one optimal schedule appear, each beside its own comparator, in the source's own units (no dollar sign)
    assert "2,249 USD" in six[i:] and "108,822 USD" in six[i:] and "$2,249" not in six and "$108,822" not in six   # were 1,892 and 91,531 (x F)


def test_a_decision_with_no_secondary_comparison_is_not_labeled_as_one_of_two():
    import re
    import html
    from report import economic_report as er
    from report.public_export import payload_from_json
    from test_release_pass3_2026_09_28 import _mt, _payload
    h = er.render_economic_report(payload_from_json(_payload(_mt("huFE0257"))), "huFE0257.vcf.gz", public=True)
    t = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", re.sub(r"<style.*?</style>", " ", h, flags=re.S))))
    assert "Secondary published-strategy comparison" not in t and "Primary decision-relevant comparison" not in t
