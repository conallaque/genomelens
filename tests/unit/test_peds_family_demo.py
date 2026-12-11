# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pediatric and family-planning demonstration CI prints on its run page (`tools/demo/peds_family_demo.py`).
SYNTHETIC - NOT A REAL PERSON OR STUDY.

What is pinned here, at small sizes (300 draws, 1,000 couples) so the file stays fast:

- the same seed gives the same result, and another seed another one;
- the made-up child's age is a whole number from 1 to 12; the 95% interval of the draws' net monetary benefit holds its
  mean, the share of draws with a positive net benefit is a probability, and the willingness to pay is the registry's;
- the archetype's invented costs are restated from its 2022 dollars to the registry's 2026 (the year of the willingness to
  pay) before any value is computed, and the result says 2026;
- the couples are drawn over more than 1,000 recessive panel genes, less the ones the carrier-frequency file says SNV-level
  data cannot measure (SMN1, CYP21A2, HBA1, HBA2 among the recessive ones); the share who share a carrier gene is a
  probability, and the example couple's offspring distribution sums to one with a one-in-four affected genotype;
- the Markdown says the inputs are invented and that it is not the ISPOR newborn-screening study, gives the seed that
  repeats it in its own paragraph, and leaves out the example table when no couple shares a gene; `main` prints it, or the
  result as JSON;
- importing and running the demonstration loads nothing from `econ.program`.
"""
from __future__ import annotations

import ast
import json
import subprocess
import sys
from pathlib import Path

import pytest

from econ.parameters import params as ep
from econ.parameters.currency import TARGET_YEAR, inflate_usd
from tools.demo import couple_genotypes as CG
from tools.demo import peds_family_demo as D
from tools.demo.lifecourse_archetypes import SYNTHETIC_PROGRESSIVE as ARCHETYPE

ROOT = Path(__file__).resolve().parents[2]
DRAWS, COUPLES = 300, 1_000
#: the names a haplotype with no listed allele takes in a genotype (tools/demo/couple_genotypes.py)
REFERENCE_NAMES = {"ref", *CG.REF_NAME.values()}


@pytest.fixture(scope="module")
def result() -> dict:
    return D.run(7, DRAWS, COUPLES)


def test_the_same_seed_gives_the_same_result_and_another_seed_another(result):
    assert D.run(7, DRAWS, COUPLES) == result
    assert D.run(8, DRAWS, COUPLES) != result
    assert result["synthetic"] is True and result["seed"] == 7


def test_the_child_is_1_to_12_years_old_and_its_interval_holds_the_mean(result):
    assert all(type(age) is int and 1 <= age <= 12 for age in (D.child(seed, 20)["age"] for seed in range(10)))
    c = result["child"]
    low, high = c["nmb_95"]
    assert low <= c["mean_nmb"] <= high and low <= c["median_nmb"] <= high
    assert 0 <= c["p_nmb_positive"] <= 1
    assert c["draws"] == DRAWS and c["wtp_per_qaly"] == float(ep.value("wtp_per_qaly"))


def test_the_invented_costs_are_restated_to_the_price_year_of_the_willingness_to_pay(result):
    assert ARCHETYPE.price_year == 2022 and TARGET_YEAR == 2026
    restated = inflate_usd(1.0, ARCHETYPE.price_year, TARGET_YEAR)
    assert restated == pytest.approx(D.RESTATE) and restated > 1
    costs = {d.name: d for d in D.DISTS if d.kind == "cost"}
    assert set(costs) == {"cost_monitoring_year", "cost_drug_year", "cost_late_ckd_year", "cost_dialysis_year",
                          "cost_transplant_year"}
    for name, dist in costs.items():                                 # a gamma's mean is shape x scale
        shape, scale = dist.params
        assert shape * scale == pytest.approx(getattr(ARCHETYPE, name) * D.RESTATE), name
    assert result["child"]["price_year"] == TARGET_YEAR
    assert f"{TARGET_YEAR} dollars" in D.markdown(result)


def test_the_genes_the_carrier_file_says_snv_data_cannot_measure_are_left_out(result):
    data = json.loads(D.CARRIER.read_text(encoding="utf-8"))
    refused = D.refused_genes(data["provenance"])
    assert {"SMN1", "HBA1", "HBA2", "CYP21A2", "FMR1", "DMD"} <= refused
    recessive = {g for g, r in data["genes"].items() if r.get("inheritance_panel") == "AR" and float(r.get("het_freq_all") or 0) > 0}
    assert {"SMN1", "CYP21A2", "HBA1", "HBA2"} <= recessive                  # they are in the file, so leaving them out matters
    assert result["couples"]["panel_genes"] == len(recessive - refused)
    assert D.refused_genes({"not_measurable": "nothing is named here"}) == frozenset()
    seen = {D.couples(seed, 400)["example"]["gene"] for seed in range(25)
            if D.couples(seed, 400)["example"]}
    assert seen and not seen & refused


def test_the_couples_cover_the_panel_and_the_example_family_sums_to_one(result):
    f = result["couples"]
    share = f["share_couples_sharing_a_gene"]
    assert f["couples"] == COUPLES and f["panel_genes"] > 1000 and 0 <= share <= 1
    # a sharing couple's chance per pregnancy is 1 - 0.75 ** (genes shared): from one in four up to (not reaching) one
    assert share / 4 - 1e-12 <= f["risk_per_pregnancy_of_an_affected_child"] <= share + 1e-12
    example = f["example"]
    assert example is not None and 1 <= example["couple"] <= COUPLES
    assert sum(o["probability"] for o in example["offspring"]) == pytest.approx(1.0)
    affected = [o["probability"] for o in example["offspring"] if not REFERENCE_NAMES & set(o["genotype"].split("/"))]
    assert affected == [0.25]


def test_the_markdown_says_it_is_synthetic_and_not_the_ispor_study_and_gives_the_seed(result, capsys):
    md = D.markdown(result)
    assert "Synthetic demonstration: invented inputs, not a real person or study" in md
    assert "not the ISPOR newborn-screening study" in md
    assert "Seed 7:" in md and "--seed 7" in md and "Child's genotype" in md
    assert "(not the ISPOR newborn-screening study).\n\nSeed 7:" in md      # its own paragraph, not run on to the label
    args = ["--seed", "7", "--draws", str(DRAWS), "--couples", str(COUPLES)]
    assert D.main([*args, "--markdown"]) == 0 and capsys.readouterr().out == md
    assert D.main(args) == 0 and json.loads(capsys.readouterr().out) == result
    lone = D.run(1, 20, 1)                                   # one couple, who share no carrier gene
    assert lone["couples"]["example"] is None and "Child's genotype" not in D.markdown(lone)


def test_the_demonstration_imports_and_runs_nothing_from_econ_program():
    tree = ast.parse(Path(D.__file__).read_text(encoding="utf-8"))
    named = {a.name for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names}
    for n in ast.walk(tree):
        if isinstance(n, ast.ImportFrom) and n.module:
            named |= {n.module, *(f"{n.module}.{a.name}" for a in n.names)}
    assert not [m for m in named if m == "econ.program" or m.startswith("econ.program.")]
    # what it imports in turn, and anything a call loads later: a fresh interpreter (this one may hold econ.program already)
    code = ("import sys; from tools.demo import peds_family_demo as D; D.run(3, 50, 200); "
            "print([m for m in sys.modules if m == 'econ.program' or m.startswith('econ.program.')])")
    done = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip() == "[]"
