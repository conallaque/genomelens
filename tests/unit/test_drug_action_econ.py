# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Acting against not acting on a drug-response finding (owner, 2026-12-13), on synthetic inputs only.

Pinned: every priced figure is recomputed here from its cited inputs by independent arithmetic; the UGT1A1 poor-metabolizer finding the
engine withheld enters the CALCULATED total at the program's labeled chance and never the evidence-qualified one; a flag the engine prices
from the genotype alone is not priced a second time; the missing inputs are named, not defaulted; the CIViC function values level A and B
only and keeps the treatment's net benefit apart from the genome's; no hidden recommendation text (the drug-table phenotype texts, the words
"avoid" and "consider", dose figures) reaches any new row or its page; and a genome that gains no new row differs only by the three
"does not apply" lines every economics page lists for a new adapter.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest
from _phase9_genomes import dpyd_mt
from test_adapters_pgx import CLOP, _engine_mt, _finding, _gene, _golden_like

from econ.adapters import registry as R
from econ.adapters import research_pgx as P
from econ.adapters.facts import facts_from_run
from econ.adapters.rows import Budget
from econ.research import drug_action_econ as D
from econ.totals import projected_value as pv

ROOT = Path(__file__).resolve().parents[2]
NEW = frozenset({"pgx.drug_action", "pgx.drug_action_gaps", "pgx.drug_drug_gene"})
WTP, RATE, P_RX = 118_891.36, 0.03, 0.0015


def _run(facts):
    return R.run_all(facts, budget=Budget(seconds=600), log=lambda s: None)


def _new_rows(res) -> list[dict]:
    return [r for k in ("rows", "not_applicable", "not_computed", "model_notes") for r in res[k] if r["adapter"] in NEW]


def _ugt1a1_facts():
    return facts_from_run(pgx_per_gene={"UGT1A1": _gene("PM", "Poor Metabolizer (PM)")},
                          pgx_actionable=[_finding("UGT1A1", "Poor Metabolizer (PM)", "Irinotecan")],
                          modeled_total=json.loads(_engine_mt("UGT1A1", "Poor Metabolizer")), input_type="wgs", ancestry="EUR",
                          available_genes={"UGT1A1"}, age=50.0)


def _ssri_facts():
    pm = "Poor Metabolizer (PM)"
    return facts_from_run(pgx_per_gene={"CYP2C19": _gene("PM", pm)},
                          pgx_actionable=[_finding("CYP2C19", pm, CLOP), _finding("CYP2C19", pm, "Citalopram")],
                          modeled_total=json.loads(_engine_mt("CYP2C19", "Poor Metabolizer")), input_type="wgs", ancestry="EUR",
                          available_genes={"CYP2C19"}, age=50.0)


def _genomes():
    return {"ugt1a1": _ugt1a1_facts(), "ssri": _ssri_facts(), "golden": _golden_like(), "dpyd": facts_from_run(modeled_total=dpyd_mt())}


# ── values recomputed from the cited inputs ──────────────────────────────────────────────────────────────────────────────

def _independent_ugt1a1(p_acting=0.065, cost=None):
    """The UGT1A1 arithmetic written out again from the cited figures (Hulshof 2022, Nafees 2008, Tai 2017, the 2024 Medicare payment)."""
    from econ.parameters.currency import usd
    cost = usd(13_282.31, 2024) if cost is None else cost
    q = 0.09002 * 9.6 / 365.25
    df = 1.0 / 1.03 ** 0.25
    dq = (0.24 - p_acting) * q * df
    dc = -(0.24 - p_acting) * cost * df
    return dq, dc, dq * WTP - dc


def test_the_ugt1a1_value_is_recomputed_from_its_cited_inputs():
    a, sc, ctx = D.ugt1a1_action_for_run()
    dq, dc, nmb = _independent_ugt1a1()
    assert sc["base"].dqaly == pytest.approx(dq, abs=1e-6) and sc["base"].dcost == pytest.approx(dc, abs=0.01)
    assert sc["base"].nmb == pytest.approx(nmb, abs=0.01)
    assert (ctx["wtp"], ctx["rate"]) == (WTP, RATE)
    assert sc["low"].nmb == pytest.approx(_independent_ugt1a1(p_acting=a.p_acting.high)[2], abs=0.01)
    assert sc["high"].nmb == pytest.approx(_independent_ugt1a1(p_acting=a.p_acting.low, cost=ctx["high_cost"])[2], abs=0.01)
    assert sc["low"].nmb < sc["base"].nmb < sc["high"].nmb
    assert sc["base"].qaly_acting - sc["base"].qaly_not_acting == pytest.approx(sc["base"].dqaly, abs=1e-6)


def test_the_effect_interval_is_the_exact_binomial_interval_for_two_of_thirty_one():
    lo, hi = D.clopper_pearson(2, 31)
    assert (round(lo, 4), round(hi, 4)) == (0.0079, 0.2142)
    from math import comb

    def cdf(x, p):
        return sum(comb(31, i) * p ** i * (1 - p) ** (31 - i) for i in range(x + 1))
    assert cdf(2, hi) == pytest.approx(0.025, abs=1e-6) and 1 - cdf(1, lo) == pytest.approx(0.025, abs=1e-6)
    assert D.clopper_pearson(0, 10)[0] == 0.0 and D.clopper_pearson(5, 5)[1] == 1.0
    with pytest.raises(ValueError):
        D.clopper_pearson(3, 2)


def test_the_row_shows_the_recomputed_figure_with_its_inputs_and_uncertainty():
    res = _run(_ugt1a1_facts())
    row = next(r for r in res["rows"] if r["model_key"] == "pgx:drug_action:ugt1a1_irinotecan")
    assert row["value"] == pytest.approx(_independent_ugt1a1()[2], abs=0.01) and row["status"] == "conditional"
    assert row["low"] < row["value"] < row["high"] and row["price_year"] == 2026 and row["alternative_to"] is None
    text = " ".join(d["text"] for d in row["details"])
    for cited in ("PMID 34998046", "PMID 18939982", "PMID 28437150", "MS-DRG 809", "0.09002", "9.6", "labeled derived default"):
        assert cited in text
    assert row["sources"] == ["PMID 34998046", "PMID 18939982", "PMID 28437150"]
    assert D.POINTER in text and D.GENERIC_ACTION in text


# ── the two totals ───────────────────────────────────────────────────────────────────────────────────────────────────────

def _projected(gene, phenotype):
    import contextlib
    import io

    import econ.health_economics as he
    import econ.value_of_information as voi
    person = {"sex": "female", "age": 50.0}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({"pgx_summary": {gene: {"phenotype": phenotype}}}, None, person=person)
        mt = voi.analyze_value_of_information(econ, None, None, input_type="wgs", n_mc=40, seed=1, person=person)["modeled_total"]
    return econ, mt


def test_the_withheld_ugt1a1_finding_enters_the_calculated_total_and_never_the_evidence_total(monkeypatch):
    econ, mt = _projected("UGT1A1", "Poor Metabolizer")
    with_hook = pv.projected_values(econ, mt)
    monkeypatch.setattr(pv, "_with_drug_action_values", lambda entries, *_a: entries)
    without = pv.projected_values(econ, mt)
    monkeypatch.undo()
    expected = round(_independent_ugt1a1()[2] * P_RX, 2)
    assert without["total"]["value"] == 0.0 and with_hook["total"]["value"] == expected
    assert with_hook["total"]["evidence_supported"] == without["total"]["evidence_supported"] == 0.0
    assert with_hook["total"]["research_rows"] == without["total"]["research_rows"]
    assert with_hook["total"]["projected_findings"] == expected and with_hook["total"]["n_projected_findings"] == 1
    e = next(x for x in with_hook["entries"] if x["gene"] == "UGT1A1")
    assert e["state"] == "conditional" and e["conditional_value"] == pytest.approx(_independent_ugt1a1()[2], abs=0.01)
    assert mt["evidence_supported_value"] == 0.0                         # the engine's own total, untouched


@pytest.mark.parametrize("gene,phenotype", [("CYP2C19", "Poor Metabolizer"), ("CYP2D6", "Intermediate Metabolizer"), ("UGT1A1", "Intermediate Metabolizer")])
def test_a_genome_without_the_new_finding_has_the_same_calculated_total(monkeypatch, gene, phenotype):
    econ, mt = _projected(gene, phenotype)
    on = pv.projected_values(econ, mt)
    monkeypatch.setattr(pv, "_with_drug_action_values", lambda entries, *_a: entries)
    assert on == pv.projected_values(econ, mt)


def test_a_failing_hook_leaves_the_entries_and_logs(monkeypatch, caplog):
    econ, mt = _projected("UGT1A1", "Poor Metabolizer")
    monkeypatch.setattr(D, "drug_action_entries", lambda *a: (_ for _ in ()).throw(RuntimeError("boom")))
    out = pv.projected_values(econ, mt)
    assert out["total"]["value"] == 0.0 and "drug-action values failed" in caplog.text


# ── unpriced findings name their missing input ───────────────────────────────────────────────────────────────────────────

def test_the_cyp2c19_antidepressant_finding_stays_unpriced_and_names_the_missing_input():
    res = _run(_ssri_facts())
    row = next(r for r in res["not_computed"] if r["model_key"] == "pgx:drug_action:cyp2c19_antidepressant")
    assert row["status"] == "not_computed" and row["value"] is None
    assert "genotype-specific effect" in row["reason"] and "PMID 35819423" in row["reason"] and D.POINTER in row["reason"]
    assert not any(r["model_key"] == "pgx:drug_action:cyp2c19_antidepressant" for r in res["rows"])


def test_no_interaction_is_priced_and_each_names_what_is_missing():
    assert all(e.p_coprescribed is None and e.citations for e in D.DDGI_TABLE)
    for e in D.DDGI_TABLE:
        if e.effect_measured == "none":
            with pytest.raises(ValueError):
                D.ddgi_expected(e, 100.0, 0.2)
    clop = next(e for e in D.DDGI_TABLE if e.key == "clopidogrel_cyp2c19_ppi")
    assert D.ddgi_expected(clop, 100.0, 0.2) == 0.0                       # a measured null
    res = _run(_ssri_facts())
    rows = {r["model_key"]: r for r in _new_rows(res) if r["adapter"] == "pgx.drug_drug_gene"}
    assert rows and all((r["value"] is None and "missing input" in r["reason"]) or r["alternative_to"] for r in rows.values())


def test_a_flag_the_engine_prices_from_the_genotype_alone_is_counted_by_that_decision():
    rows = {r["model_key"]: r for r in _new_rows(_run(_golden_like())) if r["adapter"] == "pgx.drug_drug_gene"}
    clop = rows["pgx:ddgi:clopidogrel_cyp2c19_ppi"]
    assert clop["status"] == "not_applicable" and clop["alternative_to"] == "clopidogrel" and "count the same flag twice" in clop["reason"]
    kind, _reason, held = D.ddgi_status(D.DDGI_TABLE[0], code="NM", priced_decisions=["clopidogrel"])
    assert (kind, held) == ("gap", None)


def test_the_engines_own_priced_flags_are_restated_as_alternatives_never_recomputed():
    res = _run(_golden_like())
    rows = [r for r in res["rows"] if r["adapter"] == "pgx.drug_action"]
    mt = json.loads(_engine_mt("CYP2C19", "Intermediate Metabolizer"))
    flags = {f.decision: f for f in D.production_flags(mt, wtp=WTP)}
    assert {r["alternative_to"] for r in rows} == {"clopidogrel", "clopidogrel_stroke"}
    for r in rows:
        f = flags[r["alternative_to"]]
        assert r["value"] == f.nmb and f.nmb == pytest.approx(f.dqaly * WTP - f.dcost, abs=0.01)
        assert r["main_report"] is False


# ── CIViC ────────────────────────────────────────────────────────────────────────────────────────────────────────────────

OLAPARIB = D.CivicEvidence("BRCA1", "Pathogenic germline variant", "olaparib", "A", "ovarian cancer", pmid="30345884")
CEA = D.TreatmentCea("olaparib", "ovarian cancer", 2.93, 152_545.0, None,
                     "US payer cost-effectiveness of first-line maintenance olaparib against surveillance (PMID 32951894)")


def test_civic_keeps_the_treatments_net_benefit_apart_from_the_genomes():
    v = D.civic_action_value(OLAPARIB, CEA, wtp=WTP, p_standard_care_tests=0.47)
    inmb = 2.93 * WTP - 152_545.0
    assert v.eligible and v.treatment_inmb == pytest.approx(inmb, abs=0.01) and v.favorable is True
    assert v.genome_incremental == pytest.approx(0.53 * inmb, abs=0.01) and v.genome_incremental < v.treatment_inmb
    assert v.icer == pytest.approx(152_545.0 / 2.93, abs=0.01) and any("price year" in n for n in v.notes)


def test_civic_reports_an_unfavorable_drug_honestly_and_adds_no_genome_value():
    dear = D.TreatmentCea("olaparib", "ovarian cancer", 0.20, 190_000.0, None, "a synthetic expensive result")
    v = D.civic_action_value(OLAPARIB, dear, wtp=WTP, p_standard_care_tests=0.0)
    assert v.favorable is False and v.treatment_inmb == pytest.approx(0.2 * WTP - 190_000.0, abs=0.01) and v.genome_incremental == 0.0


def test_civic_values_level_a_and_b_only_and_restates_a_stated_year():
    for level, ok in (("A", True), ("b", True), ("C", False), ("D", False), ("E", False)):
        assert D.civic_action_value(D.CivicEvidence("BRCA1", "v", "olaparib", level, "ovarian cancer"), CEA, wtp=WTP,
                                    p_standard_care_tests=0.5).eligible is ok
    assert not D.civic_action_value(D.CivicEvidence("BRCA1", "v", "olaparib", "A", "ovarian cancer", significance="RESISTANCE"), CEA, wtp=WTP,
                                    p_standard_care_tests=0.5).eligible
    assert not D.civic_action_value(D.CivicEvidence("BRCA1", "v", "niraparib", "A", "ovarian cancer"), CEA, wtp=WTP, p_standard_care_tests=0.5).eligible
    dated = D.TreatmentCea("olaparib", "ovarian cancer", 1.0, 1000.0, 2019, "x")
    v = D.civic_action_value(OLAPARIB, dated, wtp=WTP, p_standard_care_tests=0.5, to_price_year=lambda a, y: a * 2)
    assert v.treatment_dcost == 2000.0 and not any("price year" in n for n in v.notes)
    with pytest.raises(ValueError):
        D.civic_action_value(OLAPARIB, CEA, wtp=WTP, p_standard_care_tests=1.5)


# ── no hidden recommendation text, and no change to pages that gain no row ───────────────────────────────────────────────

_WORDS = re.compile(r"\b(avoid\w*|consider\w*)\b", re.I)
_DOSE = re.compile(r"\b\d+(?:\.\d+)?\s?(?:mg|mcg|µg|ug|ml|iu|units?)\b(?:/(?:kg|day|d|m2))?|\b(?:reduce|reduced|increase|increased|lower|lowered)\b[^.;]{0,30}\bdoses?\b"
                   r"|\bdoses?\b[^.;]{0,25}\d", re.I)


def _all_strings(x):
    if isinstance(x, str):
        yield x
    elif isinstance(x, dict):
        for v in x.values():
            yield from _all_strings(v)
    elif isinstance(x, list | tuple):
        for v in x:
            yield from _all_strings(v)


def _shingles(text: str, n: int = 6) -> set[tuple[str, ...]]:
    w = re.findall(r"[a-z0-9]+", text.lower())
    return {tuple(w[i:i + n]) for i in range(len(w) - n + 1)}


def _hidden_texts() -> list[str]:
    """The advice DRUG-HIDE-01 hides: every recommendation text of CPIC's drug table, and each drug's dosing line, 25 characters or longer."""
    out = []
    for d in json.loads((ROOT / "data" / "cpic_cc0" / "drug_table.json").read_text(encoding="utf-8"))["drugs"]:
        out += [str(r.get("text") or "").strip() for r in d.get("recommendations") or () if isinstance(r, dict)]
        out.append(str(d.get("dosing_recommendation") or "").strip())
    return [t for t in out if len(t) >= 25]


def _copies_hidden(text: str, shingles: set) -> bool:
    return bool(_shingles(text) & shingles)


def _new_strings(genomes) -> list[str]:
    out = []
    for facts in genomes.values():
        out += [s for r in _new_rows(_run(facts)) for s in _all_strings(r)]
    econ, mt = _projected("UGT1A1", "Poor Metabolizer")
    out += [s for e in pv.projected_values(econ, mt)["entries"] if e["gene"] == "UGT1A1" for s in _all_strings(e)
            if s not in _all_strings(e.get("shown_values"))]
    return out


def test_no_hidden_recommendation_text_reaches_a_new_row_or_entry():
    strings = _new_strings(_genomes())
    assert len(strings) > 200 and any("pgx:drug_action:ugt1a1_irinotecan" in s for s in strings)       # the scan sees the new rows
    assert any("pgx:ddgi:" in s for s in strings) and any("cyp2c19_antidepressant" in s for s in strings)
    hidden = set().union(*(_shingles(h) for h in _hidden_texts()))
    assert len(hidden) > 4_000
    for s in strings:
        assert not _WORDS.search(s), s[:200]
        assert not _DOSE.search(s), s[:200]
        assert not _copies_hidden(s, hidden), s[:200]


def test_the_scan_catches_what_it_is_meant_to_catch():
    for bad in ("Avoid the drug", "consider an alternative", "a dose of 0.5 mg/kg/day", "reduce the starting dose by 50%", "the dose is 20 mg", "lower dose 30"):
        assert _WORDS.search(bad) or _DOSE.search(bad), bad
    assert not _DOSE.search("6.5% against 24%, 9.6 days, 0.09002 QALYs") and not _WORDS.search("acting on the finding as the cited guideline describes")
    assert any("initiate with a dose" in h.lower() for h in _hidden_texts())
    assert _copies_hidden("Initiate with a dose of 0.5 mg/kg/day and if no clinical response", set().union(*(_shingles(h) for h in _hidden_texts())))


def test_the_economics_page_prints_the_pointer_and_none_of_the_hidden_text():
    from report.pages.economics.research_models import render_research_models_section
    from report.payload import research_models_section
    hidden = set().union(*(_shingles(h) for h in _hidden_texts()))
    for name, facts in _genomes().items():
        html = render_research_models_section(research_models_section(_run(facts)))
        blocks = re.findall(r'<div class="rm-row"[^>]*data-research-key="(pgx:(?:drug_action|ddgi)[^"]*)"(.*?)(?=<div class="rm-row"|<h\d|</section>)', html, re.S)
        for key, body in blocks:
            text = re.sub(r"<[^>]+>", " ", body)
            assert not _WORDS.search(text) and not _DOSE.search(text), (name, key)
            assert not _copies_hidden(text, hidden), (name, key)
        if name in ("ugt1a1", "golden"):
            assert blocks and any(D.POINTER in re.sub(r"<[^>]+>", " ", b) for _k, b in blocks), name


def test_a_genome_with_no_new_row_differs_only_by_the_three_does_not_apply_lines(monkeypatch):
    from report.pages.economics.research_models import (
        render_other_modeled_values_main,
        render_research_models_section,
    )
    from report.payload import research_models_section
    rm = "Rapid Metabolizer (RM)"
    genomes = {"no_pgx": facts_from_run(modeled_total={}), "rapid": facts_from_run(pgx_per_gene={"CYP2C19": _gene("RM", rm)},
                                                                                    pgx_actionable=[_finding("CYP2C19", rm, CLOP, "Standard dosing.")])}
    titles = [a.title for a in P.ADAPTERS if a.key in NEW]
    assert len(titles) == 3
    old = tuple(a for a in P.ADAPTERS if a.key not in NEW)
    for name, facts in genomes.items():
        res_new = _run(facts)
        assert [r for r in _new_rows(res_new) if r["status"] != "not_applicable"] == []
        html_new = render_research_models_section(research_models_section(res_new))
        main_new = render_other_modeled_values_main(res_new)
        with monkeypatch.context() as m:
            m.setattr(R, "_FAMILIES", [(fam, old if fam == "research_pgx" else ad) for fam, ad in R._FAMILIES])
            res_old = _run(facts)
            html_old = render_research_models_section(research_models_section(res_old))
            main_old = render_other_modeled_values_main(res_old)
        stripped = html_new
        for t in titles:
            stripped, n = re.subn(r"<li>\s*<b>" + re.escape(t) + r"</b>.*?</li>", "", stripped, flags=re.S)
            assert n == 1, (name, t)
        assert stripped == html_old, name
        count = re.compile(r"(\d+) research")           # the block's own count of research items includes each adapter's "does not apply" line
        assert count.sub("N research", main_new) == count.sub("N research", main_old), name
        assert int(count.search(main_new).group(1)) - int(count.search(main_old).group(1)) == 3, name
        assert {r["model_key"] for r in res_new["not_applicable"]} - {r["model_key"] for r in res_old["not_applicable"]} == NEW
