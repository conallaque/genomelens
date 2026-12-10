# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The fair PharmCAT/GenomeLens head-to-head: its rules on synthetic calls, and the committed result (lane E, T1 Part 1b)."""
import json
from pathlib import Path

from tools.benchmark import public_truth_fair as F
from tools.benchmark import public_truth_pharmcat as P

RES = json.loads((Path(__file__).resolve().parents[2] / "validation/public_truth/results/fair_head_to_head.json").read_text())


def opts(gene, cons):
    return P.getrm_options(cons, gene)


def test_a_tool_that_states_no_diplotype_misses():
    assert F.exact("TPMT", "*1/*1", "none", None, opts("TPMT", "*1/*1"))["outcome"] == "no_diplotype_stated"


def test_listed_alternatives_miss_and_say_whether_the_truth_was_among_them():
    r = F.exact("CYP2B6", "*1/*6", "alternatives", ["*1/*6", "*4/*9"], opts("CYP2B6", "*1/*6"))
    assert r["outcome"] == "alternatives_listed" and r["truth_among_alternatives"] is True


def test_the_same_name_aliases_apply_to_both_tools():
    assert F.exact("CYP2C19", "*1/*1", "pair", "*38/*38", opts("CYP2C19", "*1/*1"))["outcome"] == "match"
    assert F.exact("SLCO1B1", "*1B/*1B", "pair", "*37/*37", opts("SLCO1B1", "*1B/*1B"))["outcome"] == "match"
    assert F.exact("SLCO1B1", "*1B/*1B", "pair", "*1/*1", opts("SLCO1B1", "*1B/*1B"))["outcome"] == "differs"


def test_phenotype_truth_uses_cpic_activity_scores_and_genotype():
    assert F.phenotype_truth("CYP2C9", "*1/*3", opts("CYP2C9", "*1/*3"), {}) == {"IM"}
    assert F.phenotype_truth("CYP2C9", "*3/*3", opts("CYP2C9", "*3/*3"), {}) == {"PM"}
    assert F.phenotype_truth("VKORC1", "GA", set(), {}) == {"IM"}
    assert F.phenotype_truth("DPYD", "c.2846A>T het", set(), {}) == {"IM"}
    assert F.phenotype_truth("DPYD", "*1/*1", set(), {}) == {"NM"}


def test_committed_result_keeps_the_measured_head_to_head():
    s = RES["summary"]
    assert RES["samples"] >= 90 and RES["set"] == "development"
    for gene in ("CYP2C19", "CYP2C9", "CYP3A5", "TPMT", "VKORC1"):
        assert s[gene]["exact"]["pharmcat"].get("match", 0) >= s[gene]["n"] - 1           # PharmCAT's exact-diplotype ratchet
    assert s["TPMT"]["exact"]["genomelens"] == {"no_diplotype_stated": s["TPMT"]["n"]}     # the measured gap: a phenotype only, no diplotype
    assert all("cause" in r["genomelens"] for r in RES["rows"] if r["genomelens"]["outcome"] != "match" and not r.get("structural"))


def test_the_development_results_hold_no_heldout_sample_and_the_heldout_file_has_no_per_sample_rows():
    from tools.benchmark import public_truth_split as SP
    held = SP.heldout_samples()
    assert not {r["sample"] for r in RES["rows"]} & held
    h = json.loads((Path(__file__).resolve().parents[2] / "validation/public_truth/results/fair_heldout_baseline_summary.json").read_text())
    assert h["set"] == "heldout" and "rows" not in h and h["samples"] == len(held)
