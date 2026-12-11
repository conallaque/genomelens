# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""SYNTHETIC - NOT A REAL PERSON OR STUDY. A randomized pediatric and family-planning demonstration for CI's run page.

Layer: outside the product (a demonstration). Two parts, both seeded; the seed is printed so any run can be repeated:

  child    a made-up child with a made-up progressive condition (the life-course toolkit's early-diagnosis archetype,
           tools/demo/lifecourse_archetypes.py: every input invented) at a random age from 1 to 12, valued as genome-guided
           early diagnosis against usual care over a probabilistic analysis (10,000 draws by default) of invented
           distributions around those inputs;
  couples  made-up couples (10,000 by default), each partner carrying each recessive panel gene with its published gnomAD
           v4 carrier frequency (data/econ/carrier_frequency_gnomad4.json; the genes that file says SNV-level data cannot
           measure, such as SMN1 and CYP21A2, are left out), counting the couples who share a gene, and one such couple's
           exact offspring distribution by Mendelian segregation (tools/demo/couple_genotypes.offspring).

It is not the ISPOR newborn-screening study: it runs nothing in econ/program and reads none of that study's parameters.
The willingness to pay and the discount rate are the registry's (econ.parameters.params); every other input is invented.
The archetype's invented costs are in its 2022 dollars; they are restated to the registry's price year (2026, the year of the
willingness to pay) with the registry's own index (econ.parameters.currency.inflate_usd) before any value is computed.

    python -m tools.demo.peds_family_demo [--seed N] [--draws N] [--couples N] [--markdown]
"""
from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from econ.lifecourse.diagnosis_timing import DiagnosisTiming  # noqa: E402
from econ.lifecourse.uncertainty import (  # noqa: E402
    Dist,
    beta_from_mean_se,
    draw_all,
    gamma_from_mean_se,
    summarize,
)
from econ.parameters import params as ep  # noqa: E402
from econ.parameters.currency import TARGET_YEAR, inflate_usd  # noqa: E402
from econ.research import alport_lifecourse as AL  # noqa: E402
from tools.demo import couple_genotypes as CG  # noqa: E402
from tools.demo.lifecourse_archetypes import SYNTHETIC_PROGRESSIVE as S  # noqa: E402

CARRIER = ROOT / "data" / "econ" / "carrier_frequency_gnomad4.json"
LABEL = "Synthetic demonstration: invented inputs, not a real person or study (not the ISPOR newborn-screening study)."


def _beta(name: str, mean: float, se: float, kind: str) -> Dist:
    return Dist(name, "beta", beta_from_mean_se(mean, se), kind, "invented")


def _gamma(name: str, mean: float, se: float, kind: str) -> Dist:
    return Dist(name, "gamma", gamma_from_mean_se(mean, se), kind, "invented")


#: the archetype's invented costs are 2022 dollars; the willingness to pay is the registry's 2026 value, so costs are restated to match
RESTATE = inflate_usd(1.0, S.price_year, TARGET_YEAR)

#: invented distributions around the archetype's invented point values
DISTS = (
    _gamma("untreated_median", S.untreated_median, 3.0, "years"),
    _beta("speed_when_treated", S.speed_when_treated, 0.05, "ratio"),
    _beta("u_early", S.u_early, 0.02, "utility"),
    _beta("u_late_ckd", S.u_late_ckd, 0.04, "utility"),
    _beta("u_dialysis", S.u_dialysis, 0.05, "utility"),
    _beta("u_transplant", S.u_transplant, 0.04, "utility"),
    _beta("share_transplant", S.share_transplant, 0.08, "probability"),
    _gamma("cost_monitoring_year", S.cost_monitoring_year * RESTATE, 100.0 * RESTATE, "cost"),
    _gamma("cost_drug_year", S.cost_drug_year * RESTATE, 5.0 * RESTATE, "cost"),
    _gamma("cost_late_ckd_year", S.cost_late_ckd_year * RESTATE, 3_000.0 * RESTATE, "cost"),
    _gamma("cost_dialysis_year", S.cost_dialysis_year * RESTATE, 15_000.0 * RESTATE, "cost"),
    _gamma("cost_transplant_year", S.cost_transplant_year * RESTATE, 8_000.0 * RESTATE, "cost"),
    _beta("mortality_dialysis", S.mortality_dialysis, 0.01, "probability"),
    _beta("mortality_transplant", S.mortality_transplant, 0.006, "probability"),
)


def child(seed: int, draws: int) -> dict:
    """The made-up child's value of genome-guided early diagnosis over `draws` probabilistic draws."""
    rng = np.random.default_rng(seed)
    age = int(rng.integers(1, 13))
    d = draw_all(list(DISTS), draws, seed)
    inp = AL.Inputs(**{**S.__dict__, **d, "untreated_shape": S.untreated_shape, "price_year": TARGET_YEAR,
                       "hazard_ratio_when_treated": d["speed_when_treated"] ** S.untreated_shape})
    timing = DiagnosisTiming.from_quantiles({0.0: 5.0, 0.5: 11.0, 1.0: 25.0}, p_never=0.05, source="synthetic",
                                            evidence_level="E scenario only")
    wtp = float(ep.value("wtp_per_qaly"))
    v = AL.incremental_value(float(age), inp, timing, lag=0.25, structure="aft", wtp=wtp, n=draws)
    s = summarize(np.asarray(v["nmb"], dtype=float), n=draws, seed=seed)
    return {"age": age, "draws": draws, "seed": seed, "wtp_per_qaly": wtp, "price_year": TARGET_YEAR,
            "mean_nmb": s.mean, "median_nmb": s.median, "nmb_95": [s.p025, s.p975], "p_nmb_positive": s.p_positive,
            "mean_dqaly": float(np.mean(v["dqaly"])), "mean_dcost": float(np.mean(v["dcost"]))}


def refused_genes(provenance: dict) -> frozenset[str]:
    """The genes the carrier-frequency file says SNV-level data cannot measure (its `not_measurable` note names them in brackets)."""
    note = str(provenance.get("not_measurable", ""))
    named = re.search(r"\(([A-Z0-9, ]+)\)", note)
    return frozenset(g.strip() for g in named.group(1).split(",") if g.strip()) if named else frozenset()


def couples(seed: int, n: int) -> dict:
    """`n` made-up couples drawn from the published carrier frequencies, and one sharing couple's offspring distribution."""
    data = json.loads(CARRIER.read_text(encoding="utf-8"))
    refused = refused_genes(data["provenance"])
    genes = {g: float(r["het_freq_all"]) for g, r in data["genes"].items()
             if r.get("inheritance_panel") == "AR" and float(r.get("het_freq_all") or 0) > 0 and g not in refused}
    names = sorted(genes)
    q = np.array([genes[g] for g in names])
    rng = np.random.default_rng(seed + 1)
    a = rng.random((n, len(names))) < q
    b = rng.random((n, len(names))) < q
    shared = a & b
    n_shared = shared.sum(axis=1)
    out = {"couples": n, "seed": seed, "panel_genes": len(names), "mean_carrier_genes_per_person": float((a.sum(1) + b.sum(1)).mean() / 2),
           "share_couples_sharing_a_gene": float((n_shared > 0).mean()),
           "risk_per_pregnancy_of_an_affected_child": float((1 - 0.75 ** n_shared).mean()), "example": None}
    hits = np.flatnonzero(n_shared > 0)
    if hits.size:
        i = int(hits[0])
        g = names[int(np.flatnonzero(shared[i])[0])]
        allele = {"key": f"{g} pathogenic allele", "haps": (1, 0), "phased": False}
        o = CG.offspring(g, [allele], [dict(allele)])
        out["example"] = {"couple": i + 1, "gene": g, "carrier_frequency": genes[g],
                          "offspring": [{"genotype": x["genotype"], "probability": x["probability"]} for x in o["offspring"]]}
    return out


def markdown(res: dict) -> str:
    c, f = res["child"], res["couples"]
    money = lambda x: f"-${abs(x):,.0f}" if x < 0 else f"${x:,.0f}"  # noqa: E731
    lines = ["## Pediatric and family-planning demonstration (synthetic, randomized)", "", LABEL, "",
             f"Seed {res['seed']}: run `python -m tools.demo.peds_family_demo --seed {res['seed']}` to repeat it.", "",
             "### A made-up child: early diagnosis over a probabilistic analysis", "",
             "| Result | Value |", "|---|---|",
             f"| Child's age | {c['age']} |",
             f"| Probabilistic draws | {c['draws']:,} |",
             f"| Mean net monetary benefit (at {money(c['wtp_per_qaly'])} per QALY, {c['price_year']} dollars) | {money(c['mean_nmb'])} |",
             f"| 95% interval of the draws | {money(c['nmb_95'][0])} to {money(c['nmb_95'][1])} |",
             f"| Share of draws with a positive net benefit | {c['p_nmb_positive']:.1%} |",
             f"| Mean QALYs gained | {c['mean_dqaly']:.3f} |",
             f"| Mean change in cost with early diagnosis (negative: it costs less) | {money(c['mean_dcost'])} |", "",
             "### Made-up couples: shared recessive carrier genes", "",
             "| Result | Value |", "|---|---|",
             f"| Couples simulated | {f['couples']:,} |",
             f"| Recessive panel genes (published gnomAD v4 carrier frequencies) | {f['panel_genes']:,} |",
             f"| Carrier genes per person, on average | {f['mean_carrier_genes_per_person']:.2f} |",
             f"| Couples who share a carrier gene | {f['share_couples_sharing_a_gene']:.2%} |",
             f"| Chance per pregnancy of an affected child, averaged over all couples | {f['risk_per_pregnancy_of_an_affected_child']:.3%} |"]
    ex = f.get("example")
    if ex:
        lines += ["", f"One such couple (couple {ex['couple']:,}): both partners carry a pathogenic allele in *{ex['gene']}* "
                      f"(carrier frequency {ex['carrier_frequency']:.3%}). Their child's chances:", "",
                  "| Child's genotype | Probability |", "|---|---|"]
        lines += [f"| {o['genotype']} | {o['probability']:.0%} |" for o in ex["offspring"]]
    return "\n".join(lines) + "\n"


def run(seed: int, draws: int = 10_000, n_couples: int = 10_000) -> dict:
    return {"synthetic": True, "label": LABEL, "seed": seed, "child": child(seed, draws), "couples": couples(seed, n_couples)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--seed", type=int, default=1, help="the random seed (CI passes the run number)")
    ap.add_argument("--draws", type=int, default=10_000, help="probabilistic draws for the child")
    ap.add_argument("--couples", type=int, default=10_000, help="made-up couples to simulate")
    ap.add_argument("--markdown", action="store_true", help="print the run-page summary instead of JSON")
    args = ap.parse_args(argv)
    res = run(args.seed, args.draws, args.couples)
    sys.stdout.write(markdown(res) if args.markdown else json.dumps(res, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
