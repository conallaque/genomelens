# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Shared helpers of the drug-keyed adjudication tests (external review, 2026-11-24, Lane E, P0-1). SYNTHETIC inputs only: one hand-made
PGx phenotype per scenario, run through the economics layer's own finding builder and the modeled total; no person, no genome."""
from __future__ import annotations

import re
from functools import cache

import econ.health_economics as he
from econ import modeled_total as MT
from econ import params as ep
from econ.qualification import per_finding_reconcile as PFR

WTP = float(ep.value("wtp_per_qaly"))

#: words only the SSRI / antidepressant decisions' verdicts carry
SSRI_WORDS = ("SSRI", "citalopram", "escitalopram", "sertraline", "paroxetine", "vortioxetine")
ANTIDEPRESSANT_KEYS = ("antidepressant_selection", "antidepressant_long_horizon")

#: phenotype words the economics layer treats as actionable, tried for every gene it prices
PHENOTYPES = ("Poor Metabolizer", "Intermediate Metabolizer", "Ultrarapid Metabolizer", "Rapid Metabolizer",
              "Decreased Function", "Poor Function", "Positive", "Non-expressor", "High warfarin sensitivity")


def rows_for(gene: str, phenotype: str) -> list[dict]:
    """The finding rows the economics layer builds for one synthetic PGx phenotype (one row per gene, with its economics drug)."""
    return he._pgx_findings({gene: {"phenotype": phenotype}})


def with_drugs(rows: list[dict], *drugs: str) -> list[dict]:
    """The first row repeated once per drug, as the PGx section lists several drugs for one phenotype."""
    base = rows[0]
    return [dict(base)] + [dict(base, finding=f"{base['gene']} {base['phenotype']} ({d})", drug=d) for d in drugs]


def build(rows: list[dict], sex: str = "female", age: float = 50.0) -> dict:
    return MT.build(disease_rows=[], fwe_rows=[dict(r) for r in rows], pgx_table=he.PGX_ECONOMICS,
                    evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0, alt_wtp=None, sex=sex, age=age)


@cache
def scenario(gene: str, phenotype: str, extra_drugs: tuple = ()) -> tuple[dict, dict]:
    """(economics result with its per-finding verdicts after stage 20's reconcile, the modeled total)."""
    rows = with_drugs(rows_for(gene, phenotype), *extra_drugs) if extra_drugs else rows_for(gene, phenotype)
    mt = build(rows)
    econ = {"findings_with_economics": [dict(r) for r in rows]}
    PFR.reconcile(econ, mt)
    return econ, mt


def verdict(econ: dict, label: str) -> str:
    (v,) = [f["per_finding_verdict"] for f in econ["findings_with_economics"] if f["finding"] == label]
    return v


def excluded(mt: dict, label: str) -> list[dict]:
    return [e for e in mt["excluded"] if e.get("label") == label]


def scenarios():
    """Every (gene, phenotype) the economics layer prices and finds actionable."""
    for gene in sorted(he.PGX_ECONOMICS):
        for ph in PHENOTYPES:
            if he._is_actionable_pgx(ph):
                yield gene, ph


def drug_names_of(keys) -> set[str]:
    """Every registered drug name that belongs to any of these decisions (the registry's own table, with each strategy's models)."""
    keys = set(keys)
    for k in list(keys):
        grp = MT._DECISION_GROUP.get(k)
        keys |= {x for x, v in MT._DECISION_GROUP.items() if grp and v == grp}
    names = {n for n, k in MT.DRUG_DECISION.items() if k in keys}
    for k in keys:
        d = MT.DECISIONS.get(k)
        if d is not None:
            names |= set(d.trigger_drugs) | set(d.start_drugs)
    return names


def wrong_drugs(reason: str, own_drugs: str, keys=()) -> set[str]:
    """The registered drugs a reason names that are neither the finding's own nor those of the decisions that price it. The oracle is
    the registry's own drug table (`DRUG_DECISION`, the strategy groups, the trigger and start drugs), not the routing under test."""
    text = reason.lower()
    named = {n for n in MT.DRUG_DECISION if re.search(rf"(?<![a-z0-9]){re.escape(n)}(?![a-z0-9])", text)}
    own = {x.strip() for x in re.split(r"[/(),;]", own_drugs.lower()) if x.strip()}
    # a drug phrase that CONTAINS a registered drug name belongs to that drug's decisions ("tricyclic antidepressants", the caption B17 gave the
    # CYP2D6 tricyclic row when it split "codeine / antidepressants", contains "antidepressants")
    base = {MT.DRUG_DECISION[x] for x in own if x in MT.DRUG_DECISION} | {v for x in own for k, v in MT.DRUG_DECISION.items() if k in x}
    allowed = drug_names_of(set(keys) | base)
    return {n for n in named if n not in own and n not in allowed}


def multi_drug_genes() -> set[str]:
    """Genes whose decisions fall into two or more drug groups with no drug in common (derived, never listed by hand)."""
    out = set()
    for gene, keys in MT.GENE_DECISIONS.items():
        groups: list[set[str]] = []
        for k in keys:
            names = drug_names_of({k}) or {k}
            hit = [g for g in groups if g & names]
            merged = names.union(*hit) if hit else names
            groups = [g for g in groups if g not in hit] + [merged]
        if len(groups) > 1:
            out.add(gene)
    return out
