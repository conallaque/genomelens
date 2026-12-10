# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Carrier values built from the pediatric registry (data/pediatric_registry).

Two routes, both producing `modeled_total.CarrierValue` rows for a CHILD
(`min_age` 0, so the adult default that refuses a child does not apply):

* a registry calculation slot marked `validated` (supplied numbers: QALYs and
  cost per carrier identified, with price year and source);
* the one published population model whose anchors are per birth cohort:
  TP53 (Kunst 2022). Its two departures from a QALY model (life-years counted as
  QALYs; the price year is not stated in the text read) are carried as assumed
  inputs, so the value is research, never evidence-supported.

A condition whose inheritance is not autosomal dominant or recessive is not
generated (no X-linked or mixed-inheritance reading exists for these rows) and
is listed by `skipped()` instead.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pediatric_registry_values` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pediatric_registry_values"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pediatric_registry_values", _sys.modules[__name__])

import json
import pathlib
import re

REGISTRY = pathlib.Path(__file__).resolve().parents[2] / "data" / "pediatric_registry" / "registry.json"
CHILD_MAX_AGE = 18.0
TP53_COST_YEAR_ASSUMED = 2021
_GENE = re.compile(r"^[A-Z][A-Z0-9-]{1,10}$")
# empty = the engine's dominant-carrier allowlist (production ClinVar rows carry no state)
_STATES = {"AD": frozenset(),
           "AR": frozenset({"recessive_affected"})}


def _states(calc: dict, inh: str) -> frozenset:
    """The typed states a slot's value reads. `single_heterozygote` (SMA, 2026-10-13): a recessive slot whose branch is one visible
    allele in trans with an allele short reads cannot see fires on a lone heterozygote and refuses a biallelic call."""
    return frozenset({"recessive_carrier"}) if calc.get("single_heterozygote") and inh == "AR" else _STATES[inh]


def _cn_gate(calc: dict) -> tuple:
    """(gene, copies) of a slot's dosage gate (SMA, 2026-10-13: SMN1, one copy), or () when the slot has none."""
    g = calc.get("copy_number_gate") or {}
    return (str(g["gene"]), int(g["copies"])) if g else ()


CITATIONS = REGISTRY.parent / "citations.json"
AGE_RULES = REGISTRY.parent / "age_rules.json"


def load_age_rules(path: pathlib.Path = AGE_RULES) -> dict:
    """data/pediatric_registry/age_rules.json (tools/build_pediatric_age_rules.py): condition id -> the age to which its birth value stands."""
    return json.loads(path.read_text(encoding="utf-8"))["rules"] if path.exists() else {}


def _age_limit(calc: dict, rule: dict | None) -> float:
    """The row's `max_age`. A registry `max_age` (TP53, Stickler) wins. A lead window ends at the age usual care acts (exclusive: see
    modeled_total._cv_within); a row with a stated action age stands to that age; a childhood-independent row keeps the childhood ceiling."""
    if "max_age" in calc or not rule:
        return float(calc.get("max_age", CHILD_MAX_AGE))
    k = rule["kind"]
    if k == "lead_window":
        return min(float(rule["closes_at"]), CHILD_MAX_AGE)
    if k in ("model_start", "newborn_only"):
        return min(float(rule["valued_through"]), CHILD_MAX_AGE)
    return CHILD_MAX_AGE


def load_citations(path: pathlib.Path = CITATIONS) -> dict:
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else {"pubmed": {}, "web": {}}


def _cite(cid: str, citations: dict) -> tuple:
    """(id, label, url) of one citation id: a PMID or a web:... token."""
    if cid in citations.get("pubmed", {}):
        c = citations["pubmed"][cid]
        return (f"PMID {cid}", f"{c['first_author']} {c['year']}, {c['journal']}: {c['title'][:90]}", c["url"])
    w = citations.get("web", {}).get(cid)
    return (cid, w["title"], w["url"]) if w else (cid, "UNRESOLVED CITATION", "")


def _citation_rows(calc: dict, citations: dict) -> tuple:
    ids = list(dict.fromkeys([s for p in calc.get("parameters", ()) for s in p.get("sources", ())] + list(calc.get("context_sources", ()))))
    return tuple(_cite(i, citations) for i in ids)


def _inputs(calc: dict, cited, assumed, tier_published, tier_derived, citations: dict, payer_cost: float | None = None) -> tuple:
    """One engine input per model parameter, carrying its citation: a published or derived
    parameter cites its sources; an assumption cites the reason it is assumed.
    `payer_cost`: a per-gene row passes ITS OWN payer cost; the calculation-level output is the yield-weighted mean of the genes,
    a reporting average that no row prices (it printed $2,086 beside the COL2A1 row's $1,557)."""
    out = []
    for p in calc.get("parameters", ()):
        rows = [_cite(s, citations) for s in p.get("sources", ())]
        text = "; ".join(f"{r[1]} <{r[2]}>" for r in rows)
        if p["tier"] == "proxy_published" and rows:
            # a published figure for a DIFFERENT population or condition rides the derived tier, which prints "derived": say proxy
            text = "PROXY, a published figure for a different population or condition: " + text
        if p["tier"] == "assumption" or not rows:
            out.append(assumed(p["name"], float(p["value"]), p["basis"] + (f" [context: {text}]" if text else "")))
        else:
            out.append(cited(p["name"], float(p["value"]), text, ref=rows[0][2],
                             tier=tier_published if p["tier"] == "published" else tier_derived))
    paid = calc.get("outputs", {}).get("payer_cost") if payer_cost is None else payer_cost
    if paid is not None:
        out.append(assumed("payer cost per carrier identified, USD (full insurance coverage assumed; not charged to the person)",
                           float(paid), "recorded beside the consumer's value and never netted from it"))
    return tuple(out)


def load(path: pathlib.Path = REGISTRY) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def genes_of(cond: dict) -> frozenset:
    return frozenset(g for g in cond.get("genes", []) if _GENE.match(g))


def _anchor(cond: dict, name: str):
    return next(a["value"] for a in cond["anchors"] if a["name"] == name)


def skipped(doc: dict) -> list[tuple[str, str]]:
    """Validated slots that cannot become a row, with the reason."""
    out = []
    for c in doc["conditions"]:
        if c["calculation"]["status"] != "validated":
            continue
        inh = c["calculation"].get("inheritance") or (c.get("pathway") or {}).get("inheritance")
        if inh not in _STATES:
            out.append((c["id"], f"inheritance {inh!r} has no state reading"))
    return out


def _held_on_evidence(reason) -> bool:
    """A hold the evidence decides ("kept as research, not priced"), as against one where the screen cannot read the genotype (a repeat
    expansion, an imprinting defect, a deletion, mitochondrial DNA, an X-linked gene), which no short variant may stand in for."""
    return "kept as research" in str(reason or "")


def build(CarrierValue, cited, assumed, doc: dict | None = None, adult_reasons: dict | None = None, tiers: tuple = (None, None),
          citations: dict | None = None, held: bool = False) -> tuple:
    """The registry's carrier values. `held=True` (decision D-006) builds instead the models held out of the engine on the evidence
    (status modelled_not_wired, or a gene of a priced model in gene_not_wired), each with its reason as `held_reason`: shown beside the
    reason by modeled_total.held_rows, never priced."""
    doc = load() if doc is None else doc
    age_rules = load_age_rules()
    adult_reasons = adult_reasons or {}
    citations = load_citations() if citations is None else citations
    tier_published, tier_derived = tiers
    out = []
    _why = lambda genes: next((adult_reasons[g] for g in sorted(genes) if g in adult_reasons), "")
    for c in doc["conditions"]:
        calc = c["calculation"]
        inh = calc.get("inheritance") or (c.get("pathway") or {}).get("inheritance")
        if calc["status"] in ("validated", "modeled") and inh in _STATES and calc.get("by_gene"):
            # A model whose genes are different diseases is priced PER GENE: one averaged row would price a SUFU child at the
            # PTCH1/SUFU mean (about half its payer cost). Each gene gets its own row with its own value, from the same sources.
            for gene, o in calc["by_gene"].items():
                if not _GENE.match(gene):
                    continue          # a group label (OTC's X-linked groups) is reported, never turned into a gene row
                why_held = (calc.get("gene_not_wired") or {}).get(gene)
                if (why_held is not None) != held or (held and not _held_on_evidence(why_held)):
                    continue          # a gene row the research standard does not support: reported, never priced (reason in the registry)
                modeled = calc["status"] == "modeled"
                extra = _inputs(calc, cited, assumed, tier_published, tier_derived, citations, payer_cost=float(o["payer_cost"])) if modeled else ()
                cites = _citation_rows(calc, citations) if modeled else ()
                out.append(CarrierValue(
                    key=f"carrier_ped_{c['id']}_{gene.lower()}", label=f"{c['condition']} ({gene}): variant identified in a child "
                    f"({calc['intervention']} versus {calc['comparator']})",
                    genes=frozenset({gene}), sex=calc.get("sex"), other_sex_reason=str(calc.get("other_sex_reason") or ""), states=_states(calc, inh),
                    require_tokens=tuple(calc.get("require_tokens") or ()),
                    conditional_context="; ".join(x for x in (str(calc.get("conditional_context") or ""),
                                                              str((calc.get("gene_context") or {}).get(gene) or "")) if x),
                    extra_inputs=extra,
                    modelled_reason="a first-pass economist model whose assumed inputs are listed; it is not a measured screening effect",
                    modelled_name="economist model",
                    payer_cost=float(o["payer_cost"]), perspective=str(calc.get("perspective") or ""), citations=cites,
                    exclude_tokens=tuple(calc.get("exclude_tokens") or ()), activating_only=bool(calc.get("activating_only")),
                    lof_only=bool(calc.get("lof_only")), null_genotype_only=bool(calc.get("null_genotype_only")),
                allele_exclude=frozenset(calc.get("allele_exclude") or ()), allele_include=frozenset(calc.get("allele_include") or ()),
                    routes=bool(calc.get("routes", True)), copy_number_gate=_cn_gate(calc),
                    # the same convention as a single-row model: the INDIVIDUAL is charged only what they bear (zero under full coverage),
                    # and the payer cost is carried beside it, never netted
                    rows=((0.0, float(o["incremental_qaly"]), float(o.get("cost_to_individual", 0.0))),),
                    prevalence=1.0, test_cost=0.0, source=str(calc["source"]), cost_year=int(calc["cost_year"]),
                    printed=(f"{gene}: {o['incremental_qaly']} QALY to the child; payer cost ${o['payer_cost']:,.0f} ({int(calc['cost_year'])} dollars)"
                             + (f", ${o['icer']:,} per QALY gained" if o.get("icer") else "")
                             + "; the person's value counts QALYs only, full coverage assumed",),
                    note=f"registry calculation {c['id']} ({gene}), perspective {calc['perspective']}, horizon {calc['horizon']}",
                    per_identified=True, decision_key=f"ped_{c['id']}_{gene.lower()}", min_age=0.0,
                    # a researched model whose value assumes action by a stated age says so (TP53, Stickler): as in the single-row path
                    max_age=_age_limit(calc, age_rules.get(c["id"])), age_rule=age_rules.get(c["id"]),
                    no_value_at_age_reason="; ".join(x for x in (_why(frozenset({gene})), str(calc.get("age_refusal_reason") or "")) if x),
                    requires_age=True, source_ages=frozenset({0.0}), held_reason=str(why_held or "")))
            continue
        if held and calc.get("by_gene"):
            continue                  # a held model priced per gene has no single row to show
        if ((calc["status"] == "modelled_not_wired" and _held_on_evidence(calc.get("not_wired_reason"))) if held
                else calc["status"] in ("validated", "modeled")) and inh in _STATES:
            o = calc["outputs"]
            modeled = calc["status"] == "modeled" or held
            extra = _inputs(calc, cited, assumed, tier_published, tier_derived, citations) if modeled else ()
            cites = _citation_rows(calc, citations) if modeled else ()
            paid = o.get("cost_to_individual")
            out.append(CarrierValue(
                key=f"carrier_ped_{c['id']}", label=f"{c['condition']}: variant identified in a child "
                f"({calc['intervention']} versus {calc['comparator']})",
                genes=frozenset(calc["genes"]) if calc.get("genes") else genes_of(c), sex=calc.get("sex"),
                other_sex_reason=str(calc.get("other_sex_reason") or ""), states=_states(calc, inh),
                claims_pending=bool(calc.get("claims_pending")),
                require_tokens=tuple(calc.get("require_tokens") or ()),
                conditional_context=str(calc.get("conditional_context") or ""),
                extra_inputs=extra,
                modelled_reason=("a first-pass economist model whose assumed inputs are listed; it is not a "
                                 "measured screening effect") if modeled else "",
                modelled_name="economist model" if modeled else "treatment arm",
                payer_cost=(float(o["payer_cost"]) if modeled and o.get("payer_cost") is not None else None),
                perspective=str(calc.get("perspective") or "") if modeled else "",
                citations=cites,
                exclude_tokens=tuple(calc.get("exclude_tokens") or ()), activating_only=bool(calc.get("activating_only")),
                lof_only=bool(calc.get("lof_only")), null_genotype_only=bool(calc.get("null_genotype_only")),
                allele_exclude=frozenset(calc.get("allele_exclude") or ()), allele_include=frozenset(calc.get("allele_include") or ()),
                routes=bool(calc.get("routes", True)), copy_number_gate=_cn_gate(calc),
                rows=((0.0, float(o["incremental_qaly"]), float(o["incremental_cost"] if paid is None else paid)),),
                prevalence=1.0, test_cost=0.0, source=str(calc["source"]),
                cost_year=int(calc["cost_year"]), printed=(str(calc.get("printed") or ""),),
                note=f"registry calculation {c['id']}, perspective {calc['perspective']}, "
                     f"horizon {calc['horizon']}" + (f"; {calc['scope_note']}" if calc.get("scope_note") else ""), per_identified=True,
                decision_key=str(calc.get("decision_key") or f"ped_{c['id']}"), min_age=0.0, max_age=_age_limit(calc, age_rules.get(c["id"])),
                age_rule=age_rules.get(c["id"]),
                # the adult reason leads (it classifies an adult's exclusion); a row valued at birth only adds why an older child gets none
                no_value_at_age_reason="; ".join(x for x in (_why(frozenset(calc["genes"]) if calc.get("genes") else genes_of(c)),
                                                             str(calc.get("age_refusal_reason") or "")) if x),
                requires_age=True, source_ages=frozenset({0.0}), held_reason=str(calc.get("not_wired_reason") or "") if held else ""))
    if held:
        return tuple(out)
    tp = next((c for c in doc["conditions"] if c["original_rank"] == 11), None)
    # The Kunst 2022 row is the FALLBACK for a TP53 child. Once the registry carries a researched model
    # (status modeled) or a validated slot for rank 11, that row speaks and Kunst is retired: both would price
    # the same child for the same decision, and Kunst counts life-years as QALYs and charges the test for every
    # birth. Kunst stays in the registry anchors and in the dossier as a published comparator.
    if tp is not None and tp["calculation"]["status"] not in ("validated", "modeled"):
        carriers = _anchor(tp, "carriers_detected")
        ly = _anchor(tp, "incremental_life_years")
        cost = _anchor(tp, "incremental_cost")
        yr = TP53_COST_YEAR_ASSUMED
        out.append(CarrierValue(
            key="carrier_tp53_child_kunst2022",
            label="TP53 variant identified in a child: newborn genomic screening "
                  "with Li-Fraumeni surveillance (Kunst 2022)",
            genes=frozenset({"TP53"}), sex=None, states=_STATES["AD"],
            rows=((0.0, round(ly / carriers, 4), round(cost / carriers, 2)),),
            ly_rows=((0.0, round(ly / carriers, 4)),),
            prevalence=1.0, test_cost=0.0,
            source="Kunst 2022, J Natl Cancer Inst 114(5):722 (academic.oup.com/jnci/article/114/5/722/6511444)",
            cost_year=yr,
            printed=("894 individuals with P/LP TP53 variants detected; 361 incremental life-years "
                     "(UI 191-611); $38 million incremental cost (UI $30-$48 million); $106,009 per "
                     "life-year gained; 3% discount, lifetime, health-care and non-health-care resources",),
            note=("US newborn cohort of 4,000,000 births, screening versus no screening. Per carrier "
                  "identified = the cohort totals divided by 894. The incremental cost includes the "
                  "test for every birth, which is sunk for a genome already sequenced, so the cost "
                  "is overstated for this person"),
            per_identified=True, decision_key="tp53_child_surveillance",
            modelled_reason=("the source counts life-years, not QALYs (counted here at a utility "
                             "weight of 1, which overstates QALYs), and does not state the price "
                             f"year in the text read ({yr} assumed)"),
            modelled_name="life-years counted as QALYs",
            extra_inputs=(assumed("price year of the source's costs", float(yr),
                                  "not stated in the abstract or methods text read; the paper was "
                                  "published in 2022"),),
            source_ages=frozenset({0.0}), min_age=0.0, max_age=CHILD_MAX_AGE, requires_age=True,
            no_value_at_age_reason=_why({"TP53"})))
    return tuple(out)
