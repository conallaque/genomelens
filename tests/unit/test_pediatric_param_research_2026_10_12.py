# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Parameter research of the priced pediatric models (2026-10-12): docs/research/pediatric/param_research/."""
from __future__ import annotations

import json
import pathlib

from econ import pediatric_models as PM

ROOT = pathlib.Path(__file__).resolve().parents[2]
REG = json.loads((ROOT / "data" / "pediatric_registry" / "registry.json").read_text(encoding="utf-8"))


def _cond(cid):
    return next(c for c in REG["conditions"] if c["id"] == cid)


def test_the_registry_has_111_conditions_and_58_priced():
    # 110 conditions and 57 priced before 2026-10-13; the author added hereditary hemochromatosis (ped111), a priced researched model
    assert len(REG["conditions"]) == 111
    assert sum(c["calculation"]["status"] == "modeled" for c in REG["conditions"]) == 58


def test_every_assumption_of_a_researched_condition_says_what_was_searched_or_why_not():
    missing = [(c["id"], p["name"]) for b in PM.RESEARCH_BATCHES.values() for c in map(_cond, b)
               for p in c["calculation"]["parameters"] if p["tier"] == "assumption" and "2026-10-12" not in p["basis"]]
    assert missing == []


def test_a_sourced_scenario_parameter_is_what_the_slot_prices():
    for rank, src in PM.SCEN_SOURCED.items():
        c = next(c for c in REG["conditions"] if (c.get("analyst_scenario") or {}).get("ease_rank") == rank)
        rows = {p["name"]: p for p in c["calculation"]["parameters"]}
        p = PM.scenario_params(c["analyst_scenario"])
        q = p["p_changed"] * p["p_avoid"] * p["qaly_per_event"]
        assert c["calculation"]["outputs"]["incremental_qaly"] == round(q, 4)
        for k, v in src.items():
            row = rows[PM.SCEN_PARAM_NAMES[k]]
            assert row["value"] == v["value"] and row["replaces_analyst_value"] == c["analyst_scenario"]["parameters"][k]
            assert row["tier"] == v["tier"] != "assumption" and row["sources"] and v["low"] <= v["value"] <= v["high"]


def test_the_analyst_scenario_record_is_untouched():
    mld = _cond("ped074")
    assert mld["analyst_scenario"]["parameters"]["p_changed"] == 0.08 and mld["analyst_scenario"]["results"]["base"] == -117_520
    assert mld["calculation"]["outputs"]["uncertainty"]["analyst_results"]["base"] == -117_520


def test_mld_is_priced_on_the_sourced_late_infantile_values():
    o = _cond("ped074")["calculation"]["outputs"]
    assert o["incremental_qaly"] == 7.1181 and round(o["payer_cost"]) == 2_531_751   # harms sourced 2026-10-13 (was 2_467_022 after batch 3, 2_414_697 after batch 2); 2_409_058 before the 2026 price year (x1.0509: 2024 -> 2026 CPI)


def test_gamt_is_priced_on_its_researched_event():
    # decision D-013: the four event inputs and the action cost applied together (person $3,600, payer $705 before); sensitivity stays 0.85
    calc = _cond("ped106")["calculation"]
    o, rows = calc["outputs"], {p["name"]: p for p in calc["parameters"]}
    # 2026 dollars (D-038): the person's value x1.18891 (291,456 before), the sourced costs restated to 2026 instead of 2024 (payer
    # -91,168 before; -95,828 and 93,354.5 per 100,000 before P2.0 put 1990-2005 on the one CPI index), and the per-100,000 result at the registered threshold (80,677.6 before, at the sheet's $100,000)
    assert o["incremental_qaly"] == round(0.352 * 1.0 * 8.28, 4) and round(o["net_monetary_benefit"]) == 346_516
    assert round(o["payer_cost"]) == -95_836 and o["uncertainty"]["scenario_per_100k_births"]["base"] == 93_356.26
    assert rows[PM.SCEN_PARAM_NAMES["cost_avoided"]]["price_year"] == 2003 and rows[PM.SCEN_PARAM_NAMES["action_cost"]]["price_year"] == 2023
    assert "recompute it yearly" in rows[PM.SCEN_PARAM_NAMES["p_changed"]]["basis"]
    assert rows[PM.SCEN_PARAM_NAMES["sensitivity"]]["value"] == 0.85 and rows[PM.SCEN_PARAM_NAMES["sensitivity"]]["tier"] == "assumption"

def test_fh_is_priced_on_its_researched_event():
    # decision D-026: the four event inputs applied together (person $5,600, payer -$2,256 and full cost +$7,856 before)
    calc = _cond("ped101")["calculation"]
    o, rows = calc["outputs"], {p["name"]: p for p in calc["parameters"]}
    # 2026 dollars (D-038): person 1,627 -> 1,934, payer 2,025 -> 2,107, full cost -399 -> -173 (still negative), break-even 0.0402 -> 0.0357
    assert o["incremental_qaly"] == round(0.93 * 0.033 * 0.53, 4) and round(o["net_monetary_benefit"]) == 1_934
    assert round(o["payer_cost"]) == 2_107 and round(o["net_monetary_benefit_full_cost"]) == -173
    assert o["uncertainty"]["scenario_per_100k_births"]["required_p_avoid"] == 0.0357      # the sign turns just above the base 0.033
    assert rows[PM.SCEN_PARAM_NAMES["p_avoid"]]["range"] == [0.016, 0.25] and rows[PM.SCEN_PARAM_NAMES["cost_avoided"]]["price_year"] == 2024
    assert all(rows[PM.SCEN_PARAM_NAMES[k]]["tier"] == "derived" and "not applied" not in rows[PM.SCEN_PARAM_NAMES[k]]["basis"]
               for k in ("p_changed", "p_avoid", "qaly_per_event", "cost_avoided"))

def test_arpkd_counts_the_children_the_engine_can_report():
    # decision D-016: yield 1.74 x sensitivity 0.85 detected 1.48 per 100,000, more than the 1.03 the engine's gate admits
    calc = _cond("ped053")["calculation"]
    rows = {p["name"]: p for p in calc["parameters"]}
    y, sens = rows[PM.SCEN_PARAM_NAMES["yield_per_100k"]]["value"], rows[PM.SCEN_PARAM_NAMES["sensitivity"]]["value"]
    admitted = json.loads((ROOT / "docs" / "research" / "pediatric" / "param_research" / "harms_admitted.json").read_text(encoding="utf-8"))
    gate = next(r for r in admitted["rows"] if r["id"] == "ped053")
    assert sens == 1.0 and y == round(gate["admitted_per_100k"], 4) == 1.0338 and gate["yield_per_100k"] == y
    # 7,954.21 before D-016; 5,370.24 before the researched event inputs (D-027); -1,858.81 in 2019 dollars at $100,000 (D-038)
    assert calc["outputs"]["uncertainty"]["scenario_per_100k_births"]["base"] == -1_815.34

def test_arpkd_is_priced_on_its_researched_event():
    # decision D-027: the four event inputs applied together (person $4,800, payer -$1,004 and full cost +$5,804 before)
    calc = _cond("ped053")["calculation"]
    o, rows = calc["outputs"], {p["name"]: p for p in calc["parameters"]}
    # 2026 dollars (D-038): person 272 -> 323, payer 1,460 -> 1,456, full cost -1,189 -> -1,133, break-even 0.1051 -> 0.0912
    assert o["incremental_qaly"] == round(0.45 * 0.017 * 0.355, 4) and round(o["net_monetary_benefit"]) == 323
    assert round(o["payer_cost"]) == 1_456 and round(o["net_monetary_benefit_full_cost"]) == -1_133
    assert o["uncertainty"]["scenario_per_100k_births"]["required_p_avoid"] == 0.0912    # inside the range: the high end, 0.119, is positive
    assert rows[PM.SCEN_PARAM_NAMES["p_avoid"]]["range"] == [0.012, 0.119] and rows[PM.SCEN_PARAM_NAMES["cost_avoided"]]["price_year"] == 2024
    assert all(rows[PM.SCEN_PARAM_NAMES[k]]["tier"] == "derived" and "not applied" not in rows[PM.SCEN_PARAM_NAMES[k]]["basis"]
               for k in ("p_changed", "p_avoid", "qaly_per_event", "cost_avoided"))

def test_usher_is_valued_at_zero_with_its_costs_charged():
    # decision D-028: no late implant is avoided for a family who chooses one, so the person's value is $0 ($3,840 before); unlike MSUD's
    # priced zero (D-015), the report still starts care the insurer pays for, so the payer cost stays (full cost +$2,721 before)
    calc = _cond("ped057")["calculation"]
    o, rows = calc["outputs"], {p["name"]: p for p in calc["parameters"]}
    assert o["incremental_qaly"] == 0.0 and o["net_monetary_benefit"] == 0.0
    assert round(o["payer_cost"]) == 2_079 and round(o["net_monetary_benefit_full_cost"]) == -2_079
    p_avoid = rows[PM.SCEN_PARAM_NAMES["p_avoid"]]
    assert p_avoid["tier"] == "proxy_published" and p_avoid["range"] == [0.0, 0.0] and "unmeasured" in p_avoid["basis"]
    assert all(rows[PM.SCEN_PARAM_NAMES[k]]["value"] > 0 for k in ("confirmation_cost", "action_cost", "harms_cost"))
    assert calc["scope_note"].startswith("valued at zero:") and "The insurer still pays" in calc["scope_note"]

def test_tyrosinemia_prices_the_nitisinone_an_avoided_transplant_keeps():
    # decision D-014: the avoided transplant's net cost includes lifelong nitisinone, net of post-transplant care, at the lowest US price
    # (payer $1,853 and full cost -$819 before, with the continuation left out)
    calc = _cond("ped109")["calculation"]
    o, rows = calc["outputs"], {p["name"]: p for p in calc["parameters"]}
    net = rows[PM.SCEN_PARAM_NAMES["cost_avoided"]]
    assert net["value"] == round(111_997 + 895.81 * 17.12 - 500_774.64 * 17.12) == -8_445_929 and net["range"][0] < net["value"] < net["range"][1] < 0
    assert rows[PM.SCEN_PARAM_NAMES["action_cost"]]["value"] == 93_103.0 and "ANDA 211041" in rows[PM.SCEN_PARAM_NAMES["action_cost"]]["basis"]
    # 2026 dollars (D-038): payer 46,909 -> 49,267, full cost -45,876 -> -48,039, person 1,033 -> 1,228
    assert round(o["payer_cost"]) == 49_267 and round(o["net_monetary_benefit_full_cost"]) == -48_039 and round(o["net_monetary_benefit"]) == 1_228

def test_a_single_published_us_price_is_graded_published():
    # decision D-019: Alagille's visit price, like NF1's exam and visit prices (2026-10-30), is one CMS amount, not an assumption
    for model, name in (("alagille", "c_surv_visit"), ("nf1", "exam_cost"), ("nf1", "visit_cost")):
        p = PM.MODELS[model][1][name]
        assert p["tier"] == "published" and "[web:cms-physician-by-service-2024]" in p["basis"], (model, name)

def test_mld_prices_only_null_null_arsa_genotypes():
    # project decision 2026-10-12: only the genotype that predicts the early-onset (late-infantile) form is priced
    from econ import modeled_total as MT
    calc = _cond("ped074")["calculation"]
    assert calc["null_genotype_only"] is True and "not priced" in calc["genotypes_not_priced"] and "20571983" in calc["genotypes_not_priced"]
    cv = next(x for x in MT.CARRIER_VALUES if x.key == "carrier_ped_ped074")
    assert cv.null_genotype_only and cv.genes == frozenset({"ARSA"})
    a = lambda mc: {"ref": "C", "alt": "T", "mc": mc}
    assert MT._null_genotype({"zygosity": "homozygous", "clinvar_alleles": [a("stop_gained")]})
    assert MT._null_genotype({"zygosity": "compound_het", "clinvar_alleles": [a("stop_gained"), a("splice_acceptor_variant")]})
    assert not MT._null_genotype({"zygosity": "homozygous", "clinvar_alleles": [a("missense_variant")]})          # residual activity possible
    assert not MT._null_genotype({"zygosity": "compound_het", "clinvar_alleles": [a("stop_gained"), a("missense_variant")]})  # juvenile
    assert not MT._null_genotype({"zygosity": "heterozygous", "clinvar_alleles": [a("stop_gained")]})            # second allele unlisted
    assert not any(c.null_genotype_only for c in MT.CARRIER_VALUES if c.key != "carrier_ped_ped074")


def test_men2_keeps_the_death_scaled_p_avoid():
    # the published 0.88 is defined on non-cure, and qaly_per_event is scaled to death, so 0.88 was never applied alone. Since 2026-10-30
    # the event is MTC death before 40, and p_avoid and qaly_per_event are both sourced on it, together; the 10-12 search record stays
    assert (102, "p_avoid") in PM.SCEN_SEARCHED
    assert {"p_avoid", "qaly_per_event"} <= set(PM.SCEN_SOURCED[102])
    assert "MTC deaths before age 40" in PM.SCEN_SOURCED[102]["p_avoid"]["basis"] and PM.SCEN_SOURCED[102]["p_avoid"]["value"] < 0.88


def test_relabels_change_tiers_only():
    for model, names in PM.RESEARCHED_2026_10_12.items():
        for name, r in names.items():
            if r.get("relabel_only"):
                assert r["was"] == r["now"] == PM.MODELS[model][1][name]["value"] and r["tier"] == "published"


def test_a_missense_arsa_genotype_is_not_priced_and_a_null_one_is():
    """End to end through the engine: the same homozygous ARSA genome priced with a stop-gained and with a missense consequence."""
    import test_payer_cost_every_surface as S
    def mld(mc):
        _econ, r, _p = S._run("ARSA", "Metachromatic_leukodystrophy", 0.0, "homozygous", mc)
        mt = r["modeled_total"]
        return next((d for d in list(mt.get("decisions") or ()) + list(mt.get("conditional") or ()) if d["decision"] == "carrier_ped_ped074"), None)
    assert mld("stop_gained") is not None
    assert mld("missense_variant") is None


def test_batch2_keeps_the_branch_it_cannot_read_and_the_overstated_cost_out():
    # nephronophthisis: the scenario's branch (NPHP1 whole-gene deletion) is invisible to a short-variant screen. Since 2026-10-13 the
    # row's branch is the short-variant genotype (project: "fix ... nephronophthisis"; test_nephronophthisis_row_is_the_short_variant_genotype),
    # so its yield, p_changed and harms (0, checked against incidence) are sourced (was: nothing but assay_cost) and its sensitivity is 1 by definition, still an assumption
    # 2026-10-30: the dialysis-first event added its cost and the confirmation bundle (p_avoid and qaly_per_event are re-anchored
    # assumptions, not sourced)
    assert set(PM.SCEN_SOURCED.get(63, {})) == {"assay_cost", "yield_per_100k", "p_changed", "harms_cost", "confirmation_cost",
                                                "cost_avoided"} and (63, "sensitivity") in PM.SCEN_SEARCHED
    # SMA: the published cost offset is from untreated non-sitters and overstates a treated one, so it stays an assumption
    assert "cost_avoided" not in PM.SCEN_SOURCED[78] and (78, "cost_avoided") in PM.SCEN_SEARCHED
    # HCM and FH p_changed are valid only with an absolute per-carrier p_avoid. Since 2026-10-30 HCM has one, built from population
    # sudden-death incidence, so its p_changed, p_avoid and qaly_per_event are sourced together; FH has one since 2026-11-01, from the US
    # CVD Policy Model (decision D-026), so its four event inputs are sourced together too (its p_changed was kept out before)
    assert {"p_changed", "p_avoid", "qaly_per_event"} <= set(PM.SCEN_SOURCED[103])
    assert {"p_changed", "p_avoid", "qaly_per_event", "cost_avoided"} <= set(PM.SCEN_SOURCED[101])


def test_a_cited_cms_row_is_the_amount_the_bundle_uses():
    import csv
    rows = {r["code"]: float(r["amount_usd"]) for r in csv.DictReader(open(ROOT / "docs" / "research" / "pediatric" / "param_research" / "cms_cy2026_cited_rows.csv"))}
    assert {k: round(v, 2) for k, v in PM.CMS26.items()} == {k: rows[k] for k in PM.CMS26}


def test_batch3_sources_the_scenario_conventions():
    # assay_cost: the marginal analysis cost per condition per birth (Generation Study bioinformatics and curation, GBP 1 / 209 conditions)
    assert PM.SCEN_SOURCED[87]["assay_cost"]["value"] == round(1.3192 / 209, 4)
    assert all("assay_cost" in PM.SCEN_SOURCED[r] for r in PM.SCEN_META)
    # yield_per_100k of every researched scenario except those kept with a recorded reason
    unsourced = {r for r in PM.SCEN_RESEARCHED_RANKS if "yield_per_100k" not in PM.SCEN_SOURCED.get(r, {})}
    assert unsourced <= {63, 58, 66, 83, 61}, unsourced   # NPH branch, Waardenburg sensitivity, mitochondrial, beta-thal, SLO conceptions


def test_msud_classic_branch_is_a_priced_zero():
    # decision D-015 (held for the author before): newborn screening diagnoses classic MSUD before the report, and the row stays priced
    src = PM.SCEN_SOURCED[107]
    assert src["p_changed"]["value"] == 0.0 and src["confirmation_cost"]["value"] == 0.0
    calc = _cond("ped107")["calculation"]
    assert {p["name"]: p["tier"] for p in calc["parameters"]}[PM.SCEN_PARAM_NAMES["p_changed"]] == "derived"
    assert calc["status"] == "modeled" and calc["outputs"]["incremental_qaly"] == 0.0 and calc["outputs"]["payer_cost"] == 0.0


def _priced(variants):
    import test_payer_cost_every_surface as S  # noqa: F401  (the same pipeline the surface tests run)
    import contextlib, io
    from risk.clinical_variants import _classify
    from econ import health_economics as he, value_of_information as voi
    person = {"sex": "female", "age": 0.0}
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify(variants, 1000, "female")
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)
    mt = r.get("modeled_total") or {}     # a run with no reportable finding (a lone VUS) has no modeled total
    return {d["decision"] for d in list(mt.get("decisions") or ()) + list(mt.get("conditional") or ())}


def _v(pos, zyg, gene, cond, mc, chrom):
    return {"chrom": chrom, "pos": pos, "ref": "C", "alt": "T", "gene": gene, "condition": cond, "significance": "Pathogenic", "stars": 3,
            "vc": "SNV", "is_vus": False, "zygosity": zyg, "mc": mc}


def test_an_unphased_compound_heterozygote_is_priced_by_a_recessive_registry_value():
    # project decision 2026-10-13: two distinct P/LP alleles in a recessive gene are priced as affected (phase settled by the confirmation
    # work-up); one allele stays a carrier. Both classifier routes: a gene with known AR inheritance (CFTR: possible_compound_het) and one
    # the classifier does not carry (ACADM: uncertain_inheritance)
    cf = lambda p, z: _v(p, z, "CFTR", "Cystic_fibrosis", "", "7")
    mcad = lambda p, z: _v(p, z, "ACADM", "MCAD_deficiency", "missense_variant", "1")
    assert "carrier_ped_ped006" in _priced([cf(100, "heterozygous"), cf(200, "heterozygous")])
    assert "carrier_ped_ped006" not in _priced([cf(100, "heterozygous")])
    assert "carrier_ped_ped040" in _priced([mcad(100, "heterozygous"), mcad(200, "heterozygous")])
    assert "carrier_ped_ped040" not in _priced([mcad(100, "heterozygous")])
    # the MLD null/null gate still reads both alleles of a compound heterozygote
    mld = lambda p, mc: _v(p, "heterozygous", "ARSA", "Metachromatic_leukodystrophy", mc, "22")
    assert "carrier_ped_ped074" in _priced([mld(100, "stop_gained"), mld(200, "frameshift_variant")])
    assert "carrier_ped_ped074" not in _priced([mld(100, "stop_gained"), mld(200, "missense_variant")])


def test_no_gene_has_both_a_dominant_and_a_recessive_registry_row():
    # the compound-het reading switches a gene's finding to the affected state, which would silence a dominant row of the same gene
    from econ import modeled_total as MT
    rec, dom = set(), set()
    for c in MT.CARRIER_VALUES:
        if c.key.startswith("carrier_ped_"):
            (rec if c.states == frozenset({"recessive_affected"}) else dom).update(c.genes)
    assert not rec & dom


def test_harms_is_applied_only_where_the_gate_matches_the_branch():
    import json
    d = json.loads((ROOT / "docs" / "research" / "pediatric" / "param_research" / "harms_admitted.json").read_text())
    for r in d["rows"]:
        src = PM.SCEN_SOURCED.get(r["rank"], {})
        if PM.SCEN_GATES.get(r["rank"], {}).get("harms_zero_checked"):
            # an admitted count below an independent estimate of the branch: no false positive to charge (nephronophthisis, ARPKD); a yield
            # set to the admitted count rounded to 4 decimals (ARPKD, decision D-016) leaves a rounding residue below 1e-4
            assert src["harms_cost"]["value"] == 0.0 and r["not_branch_per_100k"] < 1e-4, r["id"]
        elif PM.SCEN_GATES.get(r["rank"], {}).get("branch_aligned"):
            # an aligned row prices every admitted genotype at the branch's expected value, so no false positive is left to charge
            assert src["harms_cost"]["value"] == 0.0 and abs(r["implied_ppv"] - 1.0) < 1e-3, r["id"]   # the aligned yield is rounded to 4 decimals
        elif "harms_cost" in src:
            assert r["implied_ppv"] is not None and r["implied_ppv"] >= 0.5 and r["yield_sourced"] and r["confirmation_sourced"], r["id"]
            assert abs(src["harms_cost"]["value"] - round(r["not_branch_per_100k"] * r["confirmation_cost"], 2)) < 0.01, r["id"]
        else:
            assert (r["rank"], "harms_cost") in PM.SCEN_SEARCHED, r["id"]


def _va(chrom, pos, ref, alt, gene, cond, zyg="heterozygous", mc="missense_variant"):
    return {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "gene": gene, "condition": cond, "significance": "Pathogenic", "stars": 3,
            "vc": "SNV", "is_vus": False, "zygosity": zyg, "mc": mc}


def test_the_seven_allele_gates_price_the_branch_and_refuse_the_rest():
    """End to end (project 2026-10-13, "fix the mis-scoped gates"): a branch genotype is priced; the same genotype carrying a published
    non-branch allele is not (record: param_research/gate_alleles.json)."""
    cf = lambda pos, ref, alt, mc="missense_variant": _va("7", pos, ref, alt, "CFTR", "Cystic_fibrosis", mc=mc)
    f508 = cf(117559590, "ATCT", "A", "inframe_deletion")
    assert "carrier_ped_ped006" in _priced([f508, cf(117587778, "G", "T", "nonsense")])  # F508del / G542X
    assert "carrier_ped_ped006" in _priced([f508, cf(117535285, "T", "G")])              # F508del / L206W (CF-causing)
    assert "carrier_ped_ped006" not in _priced([f508, cf(117548628, "GTT", "G", "intron_variant")])   # F508del / TG11-5T
    assert "carrier_ped_ped006" not in _priced([f508, cf(117530975, "G", "A")])          # F508del / R117H
    ret = lambda pos, ref, alt: _va("10", pos, ref, alt, "RET", "Multiple_endocrine_neoplasia,_type_2")
    assert "carrier_ped_ped102" in _priced([ret(43121968, "T", "C")])                     # M918T (ATA highest risk)
    assert "carrier_ped_ped102" in _priced([ret(43114501, "G", "A")])                     # C634Y (ATA high risk)
    assert "carrier_ped_ped102" not in _priced([ret(43119548, "G", "A")])                 # V804M (ATA moderate)
    assert "carrier_ped_ped078" not in _priced([_va("3", 69964940, "G", "A", "MITF", "Waardenburg_syndrome")])   # MITF E318K
    cah = lambda pos, ref, alt, mc="missense_variant": _va("6", pos, ref, alt, "CYP21A2", "21-Hydroxylase-Deficient_Congenital_Adrenal_Hyperplasia", mc=mc)
    fs = cah(32039231, "AC", "A", "frameshift_variant")
    assert "carrier_ped_ped043" in _priced([fs, cah(32039592, "T", "TA", "frameshift_variant")])
    assert "carrier_ped_ped043" not in _priced([fs, cah(32040110, "G", "T")])            # null / V282L (non-classic)
    assert "carrier_ped_ped043" not in _priced([fs, cah(32039426, "T", "A")])            # null / I173N (simple virilizing)
    gaa = lambda pos, ref, alt, mc="frameshift_variant": _va("17", pos, ref, alt, "GAA", "Glycogen_storage_disease,_type_II", mc=mc)
    assert "carrier_ped_ped062" in _priced([gaa(80097351, "AC", "A"), gaa(80104610, "CT", "C")])
    assert "carrier_ped_ped062" not in _priced([gaa(80097351, "AC", "A"), gaa(80104542, "T", "G", "intron_variant")])   # null / IVS1
    galc = lambda pos, ref, alt: _va("14", pos, ref, alt, "GALC", "Galactosylceramide_beta-galactosidase_deficiency")
    assert "carrier_ped_ped104" in _priced([galc(87945637, "G", "A"), galc(87941529, "T", "G")])      # T529M / Y567S
    assert "carrier_ped_ped104" not in _priced([galc(87945637, "G", "A"), galc(87968386, "C", "T")])  # T529M / G286D (later onset)
    ush = lambda pos, ref, alt, z="heterozygous": _va("1", pos, ref, alt, "USH2A", "Usher_syndrome_type_2A", zyg=z)
    assert "carrier_ped_ped057" in _priced([ush(216247200, "C", "T"), ush(216247300, "G", "A")])
    assert "carrier_ped_ped057" not in _priced([ush(216247118, "C", "A", "homozygous")])            # C759F homozygous (RP)


def test_every_allele_gate_names_what_it_does_not_price():
    for rank, g in PM.SCEN_GATES.items():
        if g.get("allele_exclude") or g.get("allele_include"):
            assert g["population"] and "PMID" in g["genotypes_not_priced"], rank


def test_the_flagged_gates_refuse_mild_pku_and_frequent_kcnq2_alleles():
    """Step 2 (project 2026-10-13, "fix the flagged gates too"): a classic-PKU genotype is priced, one with a mild allele (APV above 2.7)
    is not; a KCNQ2 allele too frequent for a fully penetrant encephalopathy allele is not priced."""
    pah = lambda pos, ref, alt: _va("12", pos, ref, alt, "PAH", "Phenylketonuria")
    r408w = pah(102840493, "G", "A")
    assert "carrier_ped_ped059" in _priced([{**r408w, "zygosity": "homozygous"}])
    assert "carrier_ped_ped059" not in _priced([r408w, pah(102840507, "G", "A")])          # R408W / A403V (APV 9.7)
    kq = lambda pos, ref, alt: _va("20", pos, ref, alt, "KCNQ2", "Early-infantile_DEE")
    assert "carrier_ped_ped047" in _priced([kq(63413500, "C", "T")])
    assert "carrier_ped_ped047" not in _priced([kq(63407234, "G", "A")])                    # R677W: 33 carriers, 4 tolerated


def test_an_aligned_row_spreads_the_branch_value_over_every_admitted_genotype():
    for rank in (51, 80, 58, 56, 60, 64, 65, 110):
        ppv = PM.SCEN_GATES[rank]["branch_aligned"]
        assert 0 < ppv < 0.5, rank
        sc = next(c["analyst_scenario"] for c in REG["conditions"] if (c.get("analyst_scenario") or {}).get("ease_rank") == rank)
        p = PM.scenario_params(sc)
        src = PM.SCEN_SOURCED[rank]
        assert src["harms_cost"]["value"] == 0.0 and "branch alignment" in src["yield_per_100k"]["basis"], rank
        if "p_changed" in src:
            assert "x PPV" in src["p_changed"]["basis"], rank
        else:
            assert abs(p["p_changed"] - sc["parameters"]["p_changed"] * ppv) < 1e-9, rank


def _ledgers(variants):
    import contextlib, io
    from risk.clinical_variants import _classify
    from econ import health_economics as he, value_of_information as voi
    person = {"sex": "female", "age": 0.0}
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify(variants, 1000, "female")
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        mt = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)["modeled_total"]
    return {d["decision"] for d in mt.get("decisions") or ()}, {d["decision"] for d in mt.get("conditional") or ()}


def test_sma_prices_one_visible_smn1_allele_conditionally_and_refuses_a_biallelic_call():
    """Step 3 (project 2026-10-13): the branch is a deleted SMN1 allele (invisible) in trans with a point mutation, so the row reads a lone
    heterozygote, in the conditional ledger (SMN1 copy number is not read), and refuses the paralog-prone biallelic call."""
    smn = lambda z: _va("5", 70951946, "C", "T", "SMN1", "Spinal_muscular_atrophy", zyg=z)
    dec, con = _ledgers([smn("heterozygous")])
    assert "carrier_ped_ped028" in con and "carrier_ped_ped028" not in dec
    dec, con = _ledgers([smn("homozygous")])
    assert "carrier_ped_ped028" not in con | dec
    calc = _cond("ped028")["calculation"]
    assert calc["single_heterozygote"] is True and "copy number" in calc["conditional_context"] and "32066871" in calc["genotypes_not_priced"]


def test_mitochondrial_row_is_the_polg_valproate_decision():
    calc = _cond("ped055")["calculation"]
    assert calc["genes"] == ["POLG"] and "valproate" in calc["population"] and "40893166" in calc["genotypes_not_priced"]
    src = PM.SCEN_SOURCED[66]
    assert src["p_changed"]["value"] == 0.225 and src["p_avoid"]["value"] == 0.444 and "38975049" in src["p_avoid"]["basis"]
    polg = lambda p: _va("15", p, "C", "T", "POLG", "POLG-related_spectrum_disorders")
    surf = lambda p: _va("9", p, "C", "T", "SURF1", "Leigh_syndrome")
    assert "carrier_ped_ped055" in _priced([polg(89323460), polg(89327201)])
    assert "carrier_ped_ped055" not in _priced([surf(133351000), surf(133352000)])
    # the analyst's record keeps the analyst's branch
    assert _cond("ped055")["analyst_scenario"]["branch"] == "treatable nuclear/mtDNA subgroup"


def test_nephronophthisis_row_is_the_short_variant_genotype():
    calc = _cond("ped088")["calculation"]
    assert "short-variant" in calc["population"] and "29146700" in calc["genotypes_not_priced"]
    src = PM.SCEN_SOURCED[63]
    assert src["yield_per_100k"]["high"] == 0.49 and src["p_changed"]["value"] == 0.65
    assert PM.scenario_params(_cond("ped088")["analyst_scenario"])["sensitivity"] == 1.0
    assert "sensitivity" not in src          # set by the branch definition, still an assumption


def test_an_adult_smn1_carrier_is_untouched_by_the_sma_value():
    """The carrier-state exception holds only at the ages the SMA value covers: an adult carrier's value belongs to a prospective child."""
    import contextlib, io
    from risk.clinical_variants import _classify
    from econ import health_economics as he, value_of_information as voi
    v = [_va("5", 70951946, "C", "T", "SMN1", "Spinal_muscular_atrophy")]
    person = {"sex": "female", "age": 35.0}
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = _classify(v, 1000, "female")
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        mt = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)["modeled_total"]
    assert not [e for e in mt.get("excluded") or () if "SMN1" in str(e.get("label"))]
    assert "carrier_ped_ped028" not in {d["decision"] for d in list(mt.get("decisions") or ()) + list(mt.get("conditional") or ())}


def test_smith_lemli_opitz_counts_live_births_not_conceptions():
    """2026-10-13 (project: "correct SLO to live births"): every admitted DHCR7 allele is a classic SLO allele, so no allele gate applies. The
    gnomAD genotype count is at conception; scaled to live births by the sourced birth incidence, the implied prenatal demise lies inside
    the published 42-88% (Lazarin 2017), the live-born PPV is at least 0.5 and the row is priced unaligned. A biallelic genotype is
    priced, a carrier is not."""
    src = PM.SCEN_SOURCED[61]
    assert "15480380" in src["yield_per_100k"]["basis"] and src["yield_per_100k"]["tier"] == "published"
    assert src["yield_per_100k"]["value"] == 3.7736 and "11471166" in src["yield_per_100k"]["basis"]   # Ontario (project decision)
    assert "branch_aligned" not in PM.SCEN_GATES.get(61, {}) and (61, "p_changed") not in PM.SCEN_SCALE
    d = json.loads((ROOT / "docs" / "research" / "pediatric" / "param_research" / "harms_admitted.json").read_text())
    row = next(r for r in d["rows"] if r["rank"] == 61)
    assert 0.42 <= 1 - row["live_birth_fraction"] <= 0.88 and row["conception_genotype_per_100k"] > row["admitted_per_100k"]
    assert row["implied_ppv"] >= 0.5
    conf = src["confirmation_cost"]
    assert conf["value"] == 571.85 and conf["tier"] == "derived" and "20301322" in conf["basis"]
    assert abs(conf["value"] - (24.09 + 2 * 185.20 + 177.36)) < 0.01     # 82542 + 81403 x2 + 99204 (cms_cy2026_cited_rows.csv)
    # the confirmation cost is sourced, so the harms passes the standard rule and is applied as computed
    assert abs(src["harms_cost"]["value"] - round(row["not_branch_per_100k"] * row["confirmation_cost"], 2)) < 0.01
    assert row["confirmation_sourced"]
    dh = lambda pos, ref, alt, mc="splice_acceptor_variant": _va("11", pos, ref, alt, "DHCR7", "Smith-Lemli-Opitz_syndrome", mc=mc)
    ivs8 = dh(71435840, "C", "G")                                                                    # c.964-1G>C (IVS8-1G>C)
    assert "carrier_ped_ped049" in _priced([{**ivs8, "zygosity": "homozygous"}])
    assert "carrier_ped_ped049" in _priced([ivs8, dh(71441401, "C", "T", "stop_gained")])           # IVS8-1G>C / W151X
    assert "carrier_ped_ped049" not in _priced([ivs8])                                              # a carrier


def test_smith_magenis_row_is_the_intragenic_rai1_variant():
    """2026-10-13: about 90% of SMS is the 17p11.2 deletion, which the engine does not price, so the branch is restated as the intragenic
    RAI1 variant (sensitivity 1 by definition, yield 4.0 x 0.10). The RAI1 missense alleles seen in gnomAD adults are excluded (project:
    "exclude the RAI1 missense alleles"), so the row needs no alignment. A truncating RAI1 variant is priced; an excluded missense allele
    and a RAI1 VUS are not."""
    calc = _cond("ped060")["calculation"]
    assert "intragenic RAI1" in calc["population"] and "17p11.2" in calc["genotypes_not_priced"] and "29138588" in calc["genotypes_not_priced"]
    assert PM.scenario_params(_cond("ped060")["analyst_scenario"])["sensitivity"] == 1.0
    assert "sensitivity" not in PM.SCEN_SOURCED[54]          # set by the branch definition, still an assumption
    assert "branch_aligned" not in PM.SCEN_GATES[54] and (54, "p_changed") not in PM.SCEN_SCALE
    assert PM.SCEN_GATES[54]["allele_exclude"] == ["17-17793577-C-G", "17-17793670-C-G", "17-17794722-C-T", "17-17796388-G-A",
                                                   "17-17796542-G-T", "17-17798017-G-A"]
    ra = lambda pos, ref, alt, mc="frameshift_variant", **k: {**_va("17", pos, ref, alt, "RAI1", "Smith-Magenis_syndrome", mc=mc), **k}
    assert "carrier_ped_ped060" in _priced([ra(17796044, "GC", "G")])                               # c.3103del
    assert "carrier_ped_ped060" not in _priced([ra(17796388, "G", "A", "missense_variant")])        # p.Arg1147Gln, 5 gnomAD carriers
    assert "carrier_ped_ped060" not in _priced([ra(17793577, "C", "G", "missense_variant")])        # absent from gnomAD, excluded as a class
    assert "carrier_ped_ped060" not in _priced([ra(17796101, "C", "T", "missense_variant", significance="Uncertain_significance", is_vus=True)])
    # the admitted count drops the somatic-looking RAI1 calls (every carrier below allele balance 0.3); the engine still prices them
    d = json.loads((ROOT / "docs" / "research" / "pediatric" / "param_research" / "harms_admitted.json").read_text())
    row = next(r for r in d["rows"] if r["rank"] == 54)
    assert "17-17796044-GC-G" in row["somatic_looking_dropped"] and len(row["somatic_looking_dropped"]) == 6
    assert row["implied_ppv"] >= 0.5 and PM.SCEN_SOURCED[54]["harms_cost"]["value"] == 0.0
