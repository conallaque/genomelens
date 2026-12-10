# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The outcome-targets ledger: each comparison of a model output with a target outside the model, recomputed (A5; review Q6).

Layer: L2 audit. `data/validation/outcome_targets.json` holds one aggregate-only entry per comparison: what kind of check it
is, the quantity as a `module:function` with its arguments, the target with its interval and population, the source with
its table and retrieval date, whether that source was used to build the model, the value the model gives, and the result.
`tests/unit/test_outcome_targets_ledger.py` recomputes every entry on each run and fails when a stored value or result
differs from the recomputation, so a miss cannot grow, and a pass cannot break, without the ledger changing. A miss is a
recorded state, never an expected failure; nothing here is tuned toward its target (D-031's rule).

Kinds follow Eddy DM et al., "Model transparency and validation" (ISPOR-SMDM Modeling Good Research Practices Task Force-7,
2012): verification, cross validity (against another model), external validity (against real-world results) and predictive
validity (against prospectively observed events), plus two the engine needs: a calibration target, and a recomputation of a
source's printed arithmetic.

The validation counts the reports print (`econ.qualification.validation_record`) and the research-grade reasons
(`econ.audit.research_grade`) are computed from this ledger, not typed.
"""
from __future__ import annotations

import gzip
import json
import math
from collections import Counter
from collections.abc import Callable
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LEDGER = ROOT / "data" / "validation" / "outcome_targets.json"

VERIFICATION, CROSS_VALIDITY, EXTERNAL_VALIDITY, PREDICTIVE_VALIDITY = (
    "verification", "cross_validity", "external_validity", "predictive_validity")
CALIBRATION_TARGET, RECOMPUTATION = "calibration_target", "recomputation_of_printed_arithmetic"
KINDS = (VERIFICATION, CROSS_VALIDITY, EXTERNAL_VALIDITY, PREDICTIVE_VALIDITY, CALIBRATION_TARGET, RECOMPUTATION)

#: pass: inside the target's tolerance; miss: outside it; consistent: inside a comparator's interval when the comparator is
#: not the same construct (a ratio of cumulative incidences against a hazard ratio, say), so "pass" would overstate it.
PASS, CONSISTENT, MISS = "pass", "consistent", "miss"
RESULTS = (PASS, CONSISTENT, MISS)

REQUIRED = ("id", "kind", "model", "quantity", "target", "source", "independent", "tolerance_rule", "observed", "result")

_RECOMPUTERS: dict[str, Callable[..., dict]] = {}


def recomputer(name: str):
    """Register the function a ledger entry's `quantity.function` names."""
    def wrap(fn):
        _RECOMPUTERS[f"econ.audit.outcome_targets:{name}"] = fn
        return fn
    return wrap


def load(path: Path = LEDGER) -> list[dict]:
    """The ledger's entries, each checked for its required fields and a known kind and result."""
    entries = json.loads(path.read_text(encoding="utf-8"))["entries"]
    for e in entries:
        missing = [k for k in REQUIRED if k not in e]
        if missing:
            raise ValueError(f"ledger entry {e.get('id', '?')} lacks {missing}")
        if e["kind"] not in KINDS or e["result"] not in RESULTS:
            raise ValueError(f"ledger entry {e['id']}: kind {e['kind']!r} or result {e['result']!r} is not known")
    return entries


def recompute(entry: dict) -> dict:
    """{"observed": ..., "result": ...} for one entry, computed now from its quantity and its target."""
    fn = _RECOMPUTERS[entry["quantity"]["function"]]
    return fn(entry, **dict(entry["quantity"].get("args") or {}))


def counts(entries: list[dict] | None = None) -> dict:
    """How many entries of each kind, and how many of each result within each kind."""
    entries = load() if entries is None else entries
    by_kind = Counter(e["kind"] for e in entries)
    by_result = Counter((e["kind"], e["result"]) for e in entries)
    return {k: {"n": by_kind.get(k, 0), **{r: by_result.get((k, r), 0) for r in RESULTS}} for k in KINDS}


def _inside(x: float, lo: float, hi: float) -> bool:
    return lo <= x <= hi


def _wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


# ── HFE: the de Graaff 2017 core's untreated arm beside two population cohorts ──────────────────────────────────────────
@recomputer("hfe_untreated_symptomatic_share")
def hfe_untreated_symptomatic_share(entry: dict, *, sex: str, age_from: int, age_to: int) -> dict:
    """The share of untreated surviving homozygotes in Category 3 or 4 (early symptoms or organ damage), averaged over the
    target cohort's follow-up ages, from the source's starting age and mix (`hfe_degraaff2017`). Against the target's interval."""
    from econ.pathways.iron import hfe_degraaff2017 as h
    age0, occ = h.START[sex]
    occ, vals = list(occ), []
    for t in range(age_to - age0):
        occ = h._step(occ, sex, age0 + t, 0.0)
        if age_from <= age0 + t + 1 <= age_to:
            vals.append((occ[2] + occ[3]) / sum(occ))
    value = round(sum(vals) / len(vals), 4)
    lo, hi = entry["target"]["interval"]
    return {"observed": {"value": value}, "result": PASS if _inside(value, lo, hi) else MISS}


@recomputer("hfe_calibrated_share")
def hfe_calibrated_share(entry: dict, *, sex: str, age_from: int, age_to: int) -> dict:
    """The model's untreated symptomatic share after its Category 2 -> 3 move is scaled to the target (A19; review B3): the calibration's
    own objective, so a PASS here is by construction and is never a validation (D-031). Recorded so the factor, and what it does to the
    leading HFE row's value, are in the ledger beside the miss it answers."""
    from econ.pathways.iron import hfe_degraaff2017 as h
    target = entry["target"]["value"]
    scale = h.calibrated_p23_scale(target, sex, age_from, age_to)
    value = round(h.untreated_symptomatic_share(sex, age_from, age_to, scale), 4)
    at45 = {"leading_3pct": round(h.per_identified_qaly(sex, 45, discount=0.03, p23_scale=scale), 3),
            "published_source_5pct": round(h.per_identified_qaly(sex, 45), 3)}
    return {"observed": {"value": value, "scale": round(scale, 4), "qaly_at_45": at45},
            "result": PASS if abs(value - target) <= 0.001 else MISS}


@recomputer("hfe_untreated_death_ratio")
def hfe_untreated_death_ratio(entry: dict, *, sex: str, age_from: int, age_to: int, calibrate_to_share: float | None = None) -> dict:
    """Cumulative death from `age_from` to `age_to` among untreated homozygotes undiagnosed at `age_from`, over the same
    cumulative death from the model's own background table. Inside the comparator's interval is "consistent", not "pass":
    the comparator is a ratio of Kaplan-Meier cumulative incidences against another life table."""
    from econ.pathways.iron import hfe_degraaff2017 as h
    # `calibrate_to_share` (A19): the same death ratio for the model whose untreated Category 2 -> 3 move is scaled to that morbidity
    scale = 1.0 if calibrate_to_share is None else h.calibrated_p23_scale(calibrate_to_share)
    occ = list(h.distribution_at(sex, age_from, scale))
    alive_bg = 1.0
    for t in range(age_to - age_from):
        occ = h._step(occ, sex, age_from + t, 0.0, scale)
        alive_bg *= 1.0 - h.mortality(sex, age_from + t)
    dead, dead_bg = 1.0 - sum(occ), 1.0 - alive_bg
    value = round(dead / dead_bg, 3)
    lo, hi = entry["target"]["interval"]
    return {"observed": {"value": value, "dead": round(dead, 4), "dead_background": round(dead_bg, 4)},
            "result": CONSISTENT if _inside(value, lo, hi) else MISS}


# ── the CAD polygenic percentile against 1000 Genomes ──────────────────────────────────────────────────────────────────
def _engine_percentiles(panel: dict, rows: dict, dose: dict[str, list[int]], n: int) -> list[float]:
    """Each genome's percentile as `risk.prs` REPORTS it (A30, 2026-11-26): the genome is written as a genotype per panel variant and scored by
    the engine's own `_score_panel`, so this cannot drift from the engine the way a copy of its formula would."""
    import pandas as pd

    from risk.prs import _score_panel
    variants = panel["variants"]
    index = pd.Index([v["rsid"] for v in variants], name="rsid")
    out: list[float] = []
    for i in range(n):
        genotypes = []
        for v in variants:
            ref, alt, _ = rows[v["rsid"]]
            ea = v["effect_allele"]
            other = ref if ea == alt else alt
            genotypes.append({0: other + other, 1: ea + other, 2: ea + ea}[dose[v["rsid"]][i]])
        r = _score_panel(pd.DataFrame({"genotype": genotypes}, index=index), panel)
        if r.get("n_used") != len(variants):
            raise ValueError(f"the engine scored {r.get('n_used')} of the {len(variants)} panel variants for genome {i}: {r.get('status', 'scored')} {r.get('reason', '')}")
        out.append(float(r["percentile"]))
    return out


@recomputer("cad_percentile_shares")
def cad_percentile_shares(entry: dict, *, fixture: str, samples: str, panel: str, threshold: float, variants: list[dict] | None = None,
                          curve: str = "engine") -> dict:
    """The share of 1000 Genomes phase 3 samples, by superpopulation, that the engine's CAD score places at or above `threshold`.
    Each superpopulation passes when the target share lies inside its observed share's Wilson 95% interval.

    `curve` (A30, 2026-11-26, after E-103) says which percentile the entry measures:
      "engine"  the percentile the engine REPORTS. Every genome is scored through `risk.prs._score_panel` on the engine's panel as it is, so a
                change to how the engine reads a percentile moves what this measures and the stored value fails until it is re-recorded.
                E-103 moved the percentile from the normal curve of the z-score to the exact rank in the distribution of the score under the
                panel's own model; this recomputer copied neither formula, so it needed no change for that.
      "normal"  the engine's FORMER percentile (the normal curve of the z-score) on the entry's frozen `variants`: a record of what was
                found before E-103 on the panel as it stood. It does not follow the engine.
    `variants` (A25, 2026-11-25) is the panel the entry was recorded on, carried in the entry (rsid, effect allele, log odds ratio, allele
    frequency). It goes with `curve="normal"` and with nothing else: an entry that follows the engine carries none (it measures the panel the
    engine has), and one that carries its variants is a record, so it names the curve it recorded. The panel counted the 9p21 locus three
    times when `cad_prs_percentile_at_or_above_80` and `_95` were recorded, and counts it once since A25; those two keep their 14
    variants and the normal curve here and recompute to what was found, and the `..._locus_once` entries follow the engine."""
    if curve not in ("engine", "normal"):
        raise ValueError(f"curve is 'engine' or 'normal', not {curve!r}")
    if (curve == "normal") != (variants is not None):
        raise ValueError("an entry on the normal curve carries the variants it recorded, and an entry that follows the engine carries none")
    from risk.prs import PRS_PANELS, _norm_cdf
    engine_panel = PRS_PANELS["Coronary Artery Disease"]
    variants = variants if variants is not None else engine_panel["variants"]
    sp = {}
    with gzip.open(ROOT / panel, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] != "sample":
                sp[f[0]] = f[2]
    with gzip.open(ROOT / samples, "rt") as fh:
        ids = [s.strip() for s in fh if s.strip()]
    rows = {}
    with gzip.open(ROOT / fixture, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = (f[1], f[2], f[3:])
    n = len(ids)
    dose: dict[str, list[int]] = {}
    for v in variants:
        ref, alt, gts = rows[v["rsid"]]
        ea = v["effect_allele"]
        if ea not in (ref, alt):
            raise ValueError(f"{v['rsid']}: effect allele {ea} is neither {ref} nor {alt}")
        if len(gts) != n:
            raise ValueError(f"{v['rsid']}: {len(gts)} genotypes for {n} samples")
        counted = []
        for gt in gts:
            n_alt = sum(1 for a in gt.replace("|", "/").split("/") if a == "1")
            counted.append(n_alt if ea == alt else 2 - n_alt)
        dose[v["rsid"]] = counted
    if curve == "normal":
        mean = sum(v["log_or"] * 2 * v["af"] for v in variants)
        sd = math.sqrt(sum(v["log_or"] ** 2 * 2 * v["af"] * (1 - v["af"]) for v in variants))
        pct = [_norm_cdf((sum(v["log_or"] * dose[v["rsid"]][i] for v in variants) - mean) / sd) * 100.0 for i in range(n)]
    else:
        pct = _engine_percentiles(engine_panel, rows, dose, n)
    target = float(entry["target"]["value"])
    observed, ok = {}, True
    for pop in sorted({sp[s] for s in ids}):
        mem = [i for i, s in enumerate(ids) if sp[s] == pop]
        k = sum(1 for i in mem if pct[i] >= threshold)
        lo, hi = _wilson(k, len(mem))
        observed[pop] = {"n": len(mem), "share": round(k / len(mem), 4), "wilson_95": [round(lo, 4), round(hi, 4)]}
        ok = ok and _inside(target, lo, hi)
    return {"observed": observed, "result": PASS if ok else MISS}


@recomputer("cad_calibrated_percentile_shares")
def cad_calibrated_percentile_shares(entry: dict, *, threshold: float) -> dict:
    """The CAD score's within-ancestry percentile (A19; review B1 step 3), checked on a held-out half. The quantile table is built from
    every other sample of each 1000 Genomes superpopulation and the share at or above `threshold` is read on the samples left out,
    so the calibration is not marked on the data that fit it; the shipped table (every sample) is reported beside it as the
    in-sample share. Each superpopulation passes when the target share lies inside the held-out share's Wilson 95% interval. A
    calibration of the percentile's centering and spread within these reference groups: it is not a validation of the score against
    disease (D-031), and a group stands in for a person only as far as the person resembles it."""
    from risk import prs_ancestry as pa
    z = pa.reference_scores()
    target = float(entry["target"]["value"])
    observed, ok = {}, True
    for pop in sorted(z):
        v = z[pop]
        fit, held = v[0::2], v[1::2]
        q = pa.quantiles(fit)
        k = sum(1 for x in held if pa.percentile_in(x, q) >= threshold)
        lo, hi = _wilson(k, len(held))
        k_in = sum(1 for x in v if pa.within_ancestry_percentile(x, pop) >= threshold)
        observed[pop] = {"n_fit": len(fit), "n_held_out": len(held), "share_held_out": round(k / len(held), 4),
                         "wilson_95": [round(lo, 4), round(hi, 4)], "share_in_sample": round(k_in / len(v), 4)}
        ok = ok and _inside(target, lo, hi)
    return {"observed": observed, "result": PASS if ok else MISS}


# ── the odds the CAD panel's own published effects imply for its top fifth ───────────────────────────────
def _cad14_dosages(fixture: str, samples: str, panel: str, variants: list[dict]) -> tuple[list[str], dict[str, str], list[list[float]]]:
    """(sample ids, superpopulation by sample, effect-allele dosage by variant in the order given) from the public phase 3 fixtures. `variants` are the
    panel's published effects as the entry records them (rsid, effect_allele, log_or), so the check stays the check of the panel as it stood."""
    sp = {}
    with gzip.open(ROOT / panel, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] != "sample":
                sp[f[0]] = f[2]
    with gzip.open(ROOT / samples, "rt") as fh:
        ids = [s.strip() for s in fh if s.strip()]
    rows = {}
    with gzip.open(ROOT / fixture, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = (f[1], f[2], f[3:])
    dosage = []
    for v in variants:
        ref, alt, gts = rows[v["rsid"]]
        ea = v["effect_allele"]
        if ea not in (ref, alt):
            raise ValueError(f"{v['rsid']}: effect allele {ea} is neither {ref} nor {alt}")
        col = []
        for gt in gts:
            n_alt = sum(1 for a in gt.replace("|", "/").split("/") if a == "1")
            col.append(float(n_alt if ea == alt else 2 - n_alt))
        dosage.append(col)
    return ids, sp, dosage


def _odds_of_top_fifth(flag: list[float], truth: list[float], prevalence: float, fraction: float = 0.2) -> float:
    """The odds ratio of the top fifth of `flag` (rank-based, a tie at the boundary split fractionally) against the other four fifths,
    when the log odds of the outcome are `alpha + truth` and `alpha` makes the mean probability `prevalence`. `fraction` (A28) names another
    top share (the top 5% is 0.05) against the rest; the default is the fifth the CAD statin row's source measured."""
    n = len(truth)
    a = math.log(prevalence / (1.0 - prevalence)) - sum(truth) / n
    for _ in range(60):                                         # Newton on the mean probability, which is monotone in alpha
        ps = [1.0 / (1.0 + math.exp(-(a + x))) for x in truth]
        step = (sum(ps) / n - prevalence) / (sum(p * (1.0 - p) for p in ps) / n)
        a -= step
        if abs(step) < 1e-13:
            break
    ps = [1.0 / (1.0 + math.exp(-(a + x))) for x in truth]
    order = sorted(range(n), key=lambda i: -flag[i])
    k = fraction * n
    full = math.floor(k)
    w = [0.0] * n
    for rank, i in enumerate(order):
        w[i] = 1.0 if rank < full else (k - full if rank == full else 0.0)
    pt = sum(w[i] * ps[i] for i in range(n)) / sum(w)
    pr = sum((1.0 - w[i]) * ps[i] for i in range(n)) / sum(1.0 - w[i] for i in range(n))
    return (pt / (1.0 - pt)) / (pr / (1.0 - pr))


def _sd(x: list[float]) -> float:
    m = sum(x) / len(x)
    return math.sqrt(sum((v - m) ** 2 for v in x) / (len(x) - 1))


@recomputer("cad14_implied_top_fifth_odds")
def cad14_implied_top_fifth_odds(entry: dict, *, fixture: str, samples: str, panel: str, prevalence: float, truth: str,
                                 locus_snps: list, locus_kept: str, target_odds: float, variants: list) -> dict:
    """The odds the CAD panel's OWN published per-allele effects imply for the group its score flags (A24; review B5), by 1000 Genomes
    superpopulation, on the 2,504 public phase 3 samples. The panel's effects are taken as true (the favorable case: discovery effects
    are inflated), the log odds of CAD are `alpha + truth`, and the flagged group is the top fifth of the engine's score within the
    person's own superpopulation (the A19 percentile). `truth` is `as_counted` (every SNP adds, as the engine's score does: the three
    9p21 SNPs, `locus_snps`, are in linkage disequilibrium with r2 0.85 to 0.97 and are counted three times) or `locus_once` (the
    locus counts once, through `locus_kept`: the way the engine already counts 1p13). The result passes when the flagged group's odds
    reach `target_odds` (1.9, the top fifth of the genome-wide score the row's sources measured) in every superpopulation.
    `variants` is the panel as it stood when the check was made (its published rsid, effect allele and log odds ratio), carried in the entry so that a
    later change to the engine's panel does not change what was checked. Public genotypes and published numbers only; NO outcome is observed here,
    because 1000 Genomes has none."""
    ids, sp, dosage = _cad14_dosages(fixture, samples, panel, variants)
    rs = [v["rsid"] for v in variants]
    if truth not in ("as_counted", "locus_once") or locus_kept not in locus_snps or any(r not in rs for r in locus_snps):
        raise ValueError(f"truth {truth!r}, locus {locus_snps!r} kept {locus_kept!r}")
    drop = {r for r in locus_snps if r != locus_kept}
    s_engine = [sum(v["log_or"] * dosage[j][i] for j, v in enumerate(variants)) for i in range(len(ids))]
    s_once = [sum(v["log_or"] * dosage[j][i] for j, v in enumerate(variants) if v["rsid"] not in drop) for i in range(len(ids))]
    observed, ok = {}, True
    for pop in sorted({sp[s] for s in ids}):
        idx = [i for i, s in enumerate(ids) if sp[s] == pop]
        e, o = [s_engine[i] for i in idx], [s_once[i] for i in idx]
        t = e if truth == "as_counted" else o
        by_engine, by_once = _odds_of_top_fifth(e, t, prevalence), _odds_of_top_fifth(o, t, prevalence)
        observed[pop] = {"n": len(idx), "sd_engine_score": round(_sd(e), 4), "sd_truth": round(_sd(t), 4),
                         "odds_flagged_by_engine_score": round(by_engine, 3), "odds_flagged_by_locus_once_score": round(by_once, 3)}
        ok = ok and by_engine >= target_odds
    return {"observed": observed, "result": PASS if ok else MISS}


# ── a restated row, inverted to its source's printed ICER ──────────────────────────────────────────────────────────────
@recomputer("cad14_implied_top_fraction_odds")
def cad14_implied_top_fraction_odds(entry: dict, *, fixture: str, samples: str, panel: str, prevalence: float, fraction: float, label_odds: float,
                                    tolerance: float, variants: list) -> dict:
    """The odds of CAD that the CAD panel's OWN published effects imply for the top `fraction` of its score within each 1000 Genomes superpopulation, against what the
    panel's tier text prints for that fraction ("Top 5% PRS confers ~3-fold relative CAD risk", `risk/prs.py`; A28, 2026-11-25). As in A24 the effects are taken as true
    (the favorable case), the log odds of CAD are `alpha + the panel's own score`, and `variants` is the panel as it stood when the check was made, carried in the entry.
    It passes when the European odds reach `label_odds` less `tolerance` (a fraction of it). NO outcome is observed: 1000 Genomes carries none, so this says what the
    panel's effects imply, not what its top share carries."""
    ids, sp, dosage = _cad14_dosages(fixture, samples, panel, variants)
    score = [sum(v["log_or"] * dosage[j][i] for j, v in enumerate(variants)) for i in range(len(ids))]
    observed = {}
    for pop in sorted({sp[s] for s in ids}):
        idx = [i for i, s in enumerate(ids) if sp[s] == pop]
        z = [score[i] for i in idx]
        observed[pop] = {"n": len(idx), "odds_top_fraction": round(_odds_of_top_fifth(z, z, prevalence, fraction), 3)}
    return {"observed": observed, "result": PASS if observed["EUR"]["odds_top_fraction"] >= label_odds * (1.0 - tolerance) else MISS}


@recomputer("restated_row_icer")
def restated_row_icer(entry: dict, *, key: str, age: float, printed_icer: float, printed_to: float) -> dict:
    """The engine's restated per-carrier terms for one row (`modeled_total._carrier_value_terms`: QALYs per carrier identified,
    cost per carrier net of the test, restated to the report's price year), inverted back to the source's terms per person
    screened in its own price year: ICER = (cost restated / factor x prevalence + test cost) / (QALYs x prevalence).
    It passes when that is the source's printed ICER within the source's rounding, so a restatement applied twice, to the
    wrong year, or to the QALYs as well as the cost would fail."""
    from econ.totals import modeled_total as mt
    cv = next(c for c in mt.CARRIER_VALUES if c.key == key)
    row = next(r for r in cv.rows if float(r[0]) == float(age))
    terms = mt._carrier_value_terms(cv, row, [], wtp=118_891.36, age=float(age), _cn_input=None, _lo_hi=None)
    factor = mt.price_factor(cv.cost_year)
    h = terms.health
    cost_screened = h["dcost_2019"] / factor * cv.prevalence + cv.test_cost
    icer = cost_screened / (h["dqaly"] * cv.prevalence)
    ok = abs(icer - printed_icer) <= printed_to / 2
    return {"observed": {"icer_in_source_dollars": round(icer, 0), "price_factor": round(factor, 5),
                         "restated_cost_per_carrier": h["dcost_2019"], "qaly_per_carrier": h["dqaly"]},
            "result": PASS if ok else MISS}


@recomputer("restated_decision_terms")
def restated_decision_terms(entry: dict, *, key: str, source_year: int, printed_cost: float, printed_qaly: float,
                            test_removed: float, cost_to: float, qaly_to: float) -> dict:
    """A drug-response decision's restated per-carrier terms (`modeled_total._per_exposed_health`), inverted to the source's
    per-patient terms in the price year the SOURCE prints: cost = restated cost x carrier share / the index factor for that
    year + the test the engine removes (the sequencing is sunk), QALYs = QALYs x carrier share. A decision whose cost the
    engine never restated (no price year on the record) inverts to the wrong cost, and misses."""
    from econ.parameters import params as ep
    from econ.totals import modeled_total as mt
    d = mt.CAD_IN_BAND if key == mt.CAD_IN_BAND.key else mt.DECISIONS[key]
    mcf = float(ep.base("marginal_cost_fraction"))
    per, _ = mt._per_exposed(d, wtp=118_891.36, mcf=mcf, cost_per_exposure=0.0)
    h = mt._per_exposed_health(d, per, wtp=118_891.36, mcf=mcf, cost_per_exposure=0.0)
    share = float(d.carrier_share.value) if d.carrier_share is not None else 1.0
    cost = (h["dcost_2019"] * share / (mcf if d.marginal_fraction else 1.0) / mt.price_factor(source_year) + test_removed)
    qaly = h["dqaly"] * share
    ok = abs(cost - printed_cost) <= cost_to and abs(qaly - printed_qaly) <= qaly_to
    return {"observed": {"cost_in_source_dollars": round(cost, 2), "qaly": round(qaly, 6),
                         "record_price_year": d.cost_year, "restated_cost_per_carrier": h["dcost_2019"]},
            "result": PASS if ok else MISS}


# ── the checks the validation record already showed, recomputed here with their stated tolerances ───────────────────
@recomputer("hfe_reproduction")
def hfe_reproduction(entry: dict, *, years_abs: float, le_abs: float, rel: float) -> dict:
    """de Graaff 2017's printed untreated-cohort outputs against the rebuilt model, at the tolerances its tests state
    (tests/unit/test_hfe_degraaff2017.py): life expectancy within `le_abs` years, each state's years within `years_abs`,
    the screening analysis's QALYs per man within `rel`."""
    from econ.pathways.iron import hfe_degraaff2017 as h
    v = h.validation("male")
    pub = v["published"]
    gaps = [abs(v["population_le"] - pub["population_le"]) <= le_abs,
            abs(v["homozygote_le_untreated"] - pub["homozygote_le"]) <= years_abs]
    gaps += [abs(g - w) <= years_abs for g, w in zip(v["time_in_states_untreated"], pub["time_in_states"], strict=True)]
    q, qp = v["qaly_per_man_screened"], v["screening_cea_qaly_per_man_screened"]
    gaps.append(abs(q - qp) <= rel * abs(qp))
    worst = max([abs(g - w) for g, w in zip(v["time_in_states_untreated"], pub["time_in_states"], strict=True)])
    return {"observed": {"quantities": len(gaps), "within_tolerance": sum(gaps), "largest_state_gap_years": round(worst, 3)},
            "result": PASS if all(gaps) else MISS}


@recomputer("lynch_cross_check")
def lynch_cross_check(entry: dict) -> dict:
    """The engine's Lynch surveillance model beside Kastrinos 2021's printed base case, gene by gene. The source prints no
    interval, so the tolerance is agreement at its printed precision on the best strategy's QALY gain; the engine's model
    is built from other inputs (Kang 2022) and does not agree, so this records a miss and says which way it differs."""
    from econ.qualification.validation_record import lynch_cross_check as _lc
    g = _lc()["genes"]
    lower = sorted(k for k, v in g.items() if v["engine_dqaly_gain_same_strategy"] < v["published_dqaly_gain_best_strategy"])
    agree = sorted(k for k, v in g.items()
                   if abs(v["engine_dqaly_gain_same_strategy"] - v["published_dqaly_gain_best_strategy"]) <= 0.0005)
    return {"observed": {"genes": len(g), "agree_at_printed_precision": agree, "engine_qaly_gain_lower_in": lower},
            "result": PASS if len(agree) == len(g) else MISS}


@recomputer("clopidogrel_vs_dong_clopidogrel_scenario")
def clopidogrel_vs_dong_clopidogrel_scenario(entry: dict, *, test_cost: float, dong_dcost: float, dong_icer: float, dong_year: int,
                                             dong_psa_low_value_share: float, within_factor: float) -> dict:
    """The engine's clopidogrel decision (genotype-guided escalation against universal clopidogrel, Limdi 2020) beside Dong 2023's own
    scenario of the same comparison (everyone on clopidogrel at baseline, so testing can only escalate), each as net monetary benefit
    per patient TESTED at the report's willingness to pay and in the report's price year.

    The engine's side is its own per-carrier terms times the carrier share, the test restated like the cost (a test-inclusive figure, as
    Dong's is). Dong's side is its printed incremental cost per person restated from its price year, and its QALY difference taken from
    the printed ICER (the printed 0.0023 is rounded; the ICER pins it more finely, the convention the engine's own term follows for
    Limdi's rounded QALYs). The tolerance is the same sign and the larger within `within_factor` of the smaller. The sign of the effect
    is called established only when nothing in either record says otherwise: the engine's own note says the randomized trial did not
    establish the effect, and Dong's probabilistic analysis puts most simulations at low value."""
    from econ.parameters import params as ep
    from econ.totals import modeled_total as mt
    wtp = 118_891.36
    d = mt.DECISIONS["clopidogrel"]
    mcf = float(ep.base("marginal_cost_fraction"))
    per, _ = mt._per_exposed(d, wtp=wtp, mcf=mcf, cost_per_exposure=0.0)
    h = mt._per_exposed_health(d, per, wtp=wtp, mcf=mcf, cost_per_exposure=0.0)
    share = float(d.carrier_share.value) if d.carrier_share is not None else 1.0
    engine_qaly = h["dqaly"] * share
    engine_cost = h["dcost_2019"] * share + test_cost * mt.price_factor(d.cost_year)
    engine_nmb = wtp * engine_qaly - engine_cost
    dong_qaly = dong_dcost / dong_icer
    dong_nmb = wtp * dong_qaly - dong_dcost * mt.price_factor(dong_year)
    same_sign = engine_nmb * dong_nmb > 0
    ratio = max(abs(engine_nmb), abs(dong_nmb)) / min(abs(engine_nmb), abs(dong_nmb))
    established = not ("not established" in d.note or dong_psa_low_value_share >= 0.5)
    return {"observed": {"engine_net_benefit_per_patient_tested": round(engine_nmb, 2), "dong_net_benefit_per_patient_tested": round(dong_nmb, 2),
                         "ratio_of_the_two": round(ratio, 1), "same_sign": bool(same_sign),
                         "dong_icer_in_the_report_price_year": round(dong_icer * mt.price_factor(dong_year), 0),
                         "dong_share_of_simulations_low_value": dong_psa_low_value_share, "sign_established": established},
            "result": PASS if same_sign and ratio <= within_factor else MISS}


@recomputer("kastrinos_printed_arithmetic")
def kastrinos_printed_arithmetic(entry: dict) -> dict:
    """Kastrinos 2021's printed Table 2, recomputed from its printed totals: every strategy classified as the source classifies
    it, each gene's optimal strategy the highest net monetary benefit, and each printed ICER reproduced. One printed ICER does
    not reproduce from the printed totals (the source's own inconsistency, recorded in the validation record's source notes)."""
    from econ.qualification.validation_record import lynch_published_comparison as _lp
    c = _lp()
    ok = (c["classification_matches_printed"] and c["optimal_matches_highest_nmb"]
          and c["printed_icers_not_reproduced"] == 0)
    return {"observed": {"strategies": c["n_strategies"], "classification_matches_printed": c["classification_matches_printed"],
                         "optimal_matches_highest_nmb": c["optimal_matches_highest_nmb"],
                         "printed_icers_reproduced": c["printed_icers_reproduced"],
                         "printed_icers_not_reproduced": c["printed_icers_not_reproduced"]},
            "result": PASS if ok else MISS}


# ── two of the engine's own cohort models, on one question (A7; cross validity) ────────────────────────────────────────
def _trapezoid(values: list[float], rate: float) -> float:
    """Values at t = 0 .. n, discounted at `rate` and summed with the half-cycle trapezoid (the legacy model's weights)."""
    n = len(values) - 1
    return sum(v * (0.5 if t in (0, n) else 1.0) / (1.0 + rate) ** t for t, v in enumerate(values))


@recomputer("legacy_markov_vs_engine")
def legacy_markov_vs_engine(entry: dict, *, start_age: int, end_age: int, incidence_rate: float, rrr: float,
                            intervention_cost: float, utility_loss: float) -> dict:
    """The legacy cohort model (`econ.methods.markov.run_markov`) against the engine's (`econ.methods.engine.run_markov`) on
    one question, with the five differences the A7 brief names neutralized through inputs and never by changing either
    model: no disease cost (the legacy model charges it each year in the disease state, the engine once at onset), no
    excess mortality (an additive rate against a hazard ratio), the engine given the probability the legacy model converts
    its rate to, the cut applied to the rate in both (each engine arm run at its own rate's probability), and one horizon
    (the same ages, valued at the same points). Two differences are not inputs and stay: background mortality (a Gompertz
    curve against the US 2015 life table), which also sets the order of competing risks from Well, and the within-cycle
    weights (a half-cycle trapezoid against the engine's Simpson weights, which sum to n - 2/3). The engine's own trace is
    also valued with the trapezoid, which isolates the weights; what is left can act only through background survival, so
    each gap must be no larger than the two models' survival ratio at the horizon, less one (rule pre-registered in the A7
    note before any number was computed)."""
    from econ.methods import engine as eng
    from econ.methods import markov as mk
    from econ.parameters import params as ep
    rate, u_well = float(ep.value("discount_rate")), float(ep.value("utility_healthy"))
    n = end_age - start_age
    legacy = {arm: mk.run_markov(strategy=arm, start_age=start_age, cycles=n + 1, incidence_rate=incidence_rate,
                                 rrr_intervention=rrr, cost_intervention_annual=intervention_cost, cost_disease_annual=0.0,
                                 cost_well_annual=0.0, utility_well=u_well, utility_disease=u_well - utility_loss,
                                 excess_mortality_rate=0.0, discount_rate=rate, half_cycle=True)
              for arm in ("standard_care", "genomic_guided")}
    engine = {arm: eng.run_markov(start_age=start_age, annual_incidence=1.0 - math.exp(-r), coi_cost=0.0,
                                  disutility=utility_loss, rrr=0.0, annual_intervention_cost=c, excess_mortality_rr=1.0,
                                  sex="Total", max_age=end_age, rate=rate)
              for arm, r, c in (("standard_care", incidence_rate, 0.0),
                                ("genomic_guided", incidence_rate * (1.0 - rrr), intervention_cost))}
    lb, la = legacy["standard_care"], legacy["genomic_guided"]
    eb, ea = engine["standard_care"], engine["genomic_guided"]

    def trap_qaly(res) -> float:
        return _trapezoid([u_well * w + (u_well - utility_loss) * s for w, s, _ in res.trace], rate)

    def trap_cost(res, cost: float) -> float:
        return _trapezoid([cost * w for w, _, _ in res.trace], rate)

    dq = {"legacy": la["total_qaly_exact"] - lb["total_qaly_exact"], "engine": ea.qaly - eb.qaly,
          "engine_trapezoid": trap_qaly(ea) - trap_qaly(eb)}
    dc = {"legacy": la["total_cost_exact"] - lb["total_cost_exact"], "engine": ea.cost - eb.cost,
          "engine_trapezoid": trap_cost(ea, intervention_cost) - trap_cost(eb, 0.0)}
    dly = {"legacy": la["total_life_years_exact"] - lb["total_life_years_exact"], "engine": ea.life_years - eb.life_years}
    s_legacy = 1.0 - next(r["dead"] for r in lb["trace"] if r["cycle"] == n)
    s_engine = 1.0 - eb.trace[n][2]
    bound = abs(s_legacy / s_engine - 1.0)
    gap_q, gap_c = dq["legacy"] / dq["engine_trapezoid"] - 1.0, dc["legacy"] / dc["engine_trapezoid"] - 1.0
    ok = abs(gap_q) <= bound and abs(gap_c) <= bound
    pct = 100.0
    return {"observed": {
        "incremental_qalys": {k: round(v, 6) for k, v in dq.items()},
        "incremental_cost": {k: round(v, 2) for k, v in dc.items()},
        "incremental_life_years": {k: round(v, 6) + 0.0 for k, v in dly.items()},     # + 0.0: no "-0.0" in the record
        "background_survival_at_horizon": {"legacy": round(s_legacy, 5), "engine": round(s_engine, 5)},
        "allowed_gap_percent": round(bound * pct, 2),
        "gap_percent_with_the_same_weights": {"qalys": round(gap_q * pct, 2), "cost": round(gap_c * pct, 2)},
        "gap_percent_with_each_models_own_weights": {"qalys": round((dq["legacy"] / dq["engine"] - 1.0) * pct, 2),
                                                     "cost": round((dc["legacy"] / dc["engine"] - 1.0) * pct, 2)}},
        "result": CONSISTENT if ok else MISS}


# ── published decision models rebuilt through the cohort solver (A16; verification) ───────────────────────────────────
def _sick_sicker_observed(printed: dict, got: dict, c_trtB: float) -> dict:
    """Every printed number of a Sick-Sicker tutorial against the rebuilt model, and the result. A computed value matches when,
    rounded half away from zero to its printed precision (costs and ICERs to the dollar, QALYs and cohort shares to three
    decimals, a matrix entry to the digits printed), it equals the printed value; the result is a pass only if every printed number
    matches (rule pre-registered in the A16 note before any number was computed)."""
    from econ.audit import published_models as pm
    mismatches: list[dict] = []
    checked = 0

    def check(quantity: str, printed_value: float, computed: float, places: int) -> None:
        nonlocal checked
        checked += 1
        if pm.round_to(computed, places) != printed_value:
            mismatches.append({"quantity": quantity, "printed": printed_value, "computed": round(computed, places + 2)})

    for name, rows in (printed.get("trace") or {}).items():          # the cohort's first cycles, strategies that share a matrix
        trace = got["traces"][name]
        for t, row in enumerate(rows):
            for state, want, have in zip(pm.SICK_SICKER_STATES, row, trace[t], strict=True):
                check(f"{name} cohort share in {state} at cycle {t}", want, float(have), 3)
    first = got.get("first_matrix_soc")
    for src, row in (printed.get("first_matrix") or {}).items():     # the first-cycle matrix, printed as R's 7 significant digits
        for dst, text in row.items():
            check(f"first-cycle transition probability {src} to {dst}", float(text),
                  float(first[pm.SICK_SICKER_STATES.index(src)][pm.SICK_SICKER_STATES.index(dst)]), len(text.split(".")[1]))
    for name in pm.SICK_SICKER_STRATEGIES:
        check(f"{name}: total cost", printed["cost"][name], got["strategies"][name]["cost"], 0)
        check(f"{name}: total QALYs", printed["qaly"][name], got["strategies"][name]["qaly"], 3)
    inc = got["incremental"]
    by_strategy = {r["strategy"]: r for r in inc["increments"]}
    for want in printed["incremental"]:
        have = by_strategy.get(want["strategy"])
        if have is None or have["vs"] != want["vs"]:
            checked += 1
            mismatches.append({"quantity": f"{want['strategy']}: compared with", "printed": want["vs"],
                               "computed": None if have is None else have["vs"]})
            continue
        check(f"{want['strategy']} against {want['vs']}: incremental cost", want["cost"], have["cost"], 0)
        check(f"{want['strategy']} against {want['vs']}: incremental QALYs", want["qaly"], have["qaly"], 3)
        check(f"{want['strategy']} against {want['vs']}: ICER", want["icer"], have["icer"], 0)
    for name, want in printed["status"].items():
        checked += 1
        if inc["status"][name] != want:
            mismatches.append({"quantity": f"{name}: status", "printed": want, "computed": inc["status"][name]})
    return {"observed": {
        "treatment_B_cost_used": c_trtB, "checked": checked, "matched": checked - len(mismatches), "mismatches": mismatches,
        "model_cost": {n: round(v["cost"], 2) for n, v in got["strategies"].items()},
        "model_qaly": {n: round(v["qaly"], 5) for n, v in got["strategies"].items()},
        "model_icers": {r["strategy"]: round(r["icer"], 2) for r in inc["increments"]},
        "dominated": sorted(n for n, s in inc["status"].items() if s == "D"),
        "largest_conservation_error": float(f"{got['conservation_error']:.1e}")},
        "result": PASS if not mismatches else MISS}


@recomputer("darth_sick_sicker_intro")
def darth_sick_sicker_intro(entry: dict, *, c_trtB: float) -> dict:
    """DARTH's Sick-Sicker introductory tutorial (Alarid-Escudero et al., Med Decis Making 2023;43(1):3-20) rebuilt from its printed
    inputs through `econ.methods.cohort_solver`, against what it prints (Tables 3 to 5 and the prose). `c_trtB` is the one input the
    source disagrees with itself about: Table 2 prints 12,000, the prose and the code say 13,000."""
    from econ.audit import published_models as pm
    return _sick_sicker_observed(entry["target"]["printed"], pm.sick_sicker_intro(c_trtB=c_trtB), c_trtB)


@recomputer("darth_sick_sicker_time_dependent")
def darth_sick_sicker_time_dependent(entry: dict, *, c_trtB: float) -> dict:
    """DARTH's time-dependent Sick-Sicker tutorial (Alarid-Escudero et al., Med Decis Making 2023;43(1):21-41) rebuilt through the
    solver with the repository's life table, against Table 3 and the first-cycle transition matrix its text prints."""
    from econ.audit import published_models as pm
    return _sick_sicker_observed(entry["target"]["printed"], pm.sick_sicker_time_dependent(c_trtB=c_trtB), c_trtB)


@recomputer("pediatric_tp53_on_preempt_inputs")
def pediatric_tp53_on_preempt_inputs(entry: dict, *, carriers: int, printed_deaths_averted: float, printed_life_years: float,
                                     rel: float, settings: dict) -> dict:
    """The registry's TP53 newborn-screening model run on the source's own inputs, against the source's printed deaths averted and
    discounted life-years (A20, 2026-11-24). The model takes three terms from other sources (uptake of surveillance, usual-care
    recognition, the stage shift); `settings` puts each at the value that leaves only the terms taken from the source's Table 1, so the
    check asks whether the model's arithmetic on the source's inputs gives the source's outputs. The model's QALY term is deaths averted
    x remaining life x survivor utility x a later-cancer factor, less a harm term, so with the harm and the two factors neutral it is
    the life-years, and with the remaining life set to one year from age 0 it is the deaths averted: the model's own function is
    called, nothing is re-derived here. Each printed output is compared as the printed integer, with no allowance for its rounding."""
    import copy

    from econ.research import pediatric_models as pm
    fn, base, _rank = pm.MODELS["tp53"]

    def per_carrier(over: dict) -> float:
        p = copy.deepcopy(base)
        for k, v in {**settings, **over}.items():
            p[k]["value"] = v
        return float(fn(p)[0])

    neutral = {"utility_survivor": 1.0, "future_cancer_life_factor": 1.0, "result_anxiety_qaly": 0.0, "surveillance_disutility_year": 0.0}
    deaths = carriers * per_carrier({**neutral, "age_child_cancer_death": 0, "years_lost_child_cancer_death": 1})
    life_years = carriers * per_carrier(neutral)
    own_factor = carriers * per_carrier({**neutral, "future_cancer_life_factor": base["future_cancer_life_factor"]["value"]})
    gap_d, gap_l = deaths / printed_deaths_averted - 1.0, life_years / printed_life_years - 1.0
    return {"observed": {"deaths_averted": round(deaths, 2), "life_years": round(life_years, 1),
                         "gap_deaths_averted": round(gap_d, 3), "gap_life_years": round(gap_l, 3),
                         # the printed integers carry their own rounding: against the favorable edge of each the gaps are these
                         "gap_deaths_averted_at_the_printed_roundings_favorable_edge": round(deaths / (printed_deaths_averted + 0.5) - 1.0, 3),
                         "gap_life_years_at_the_printed_roundings_favorable_edge": round(life_years / (printed_life_years + 0.5) - 1.0, 3),
                         "life_years_at_the_models_own_later_cancer_factor": round(own_factor, 1),
                         "gap_life_years_at_the_models_own_later_cancer_factor": round(own_factor / printed_life_years - 1.0, 3)},
            "result": PASS if abs(gap_d) <= rel and abs(gap_l) <= rel else MISS}


# ── what the rest of the engine reads ──────────────────────────────────────────────────────────────────────────────────
def record_counts(entries: list[dict] | None = None) -> dict:
    """The validation record's counts, by each entry's `count_as`: a reproduction counts when it passes, an observed-outcome
    validation counts only when it passes (consistent is not validated), and every other check counts when performed."""
    entries = load() if entries is None else entries
    out = {"reproduced_against_source_outputs": 0, "cross_checked_against_a_model_by_others": 0,
           "cross_checked_between_two_engine_models": 0, "printed_arithmetic_recomputed": 0,
           "restated_values_inverted_to_source_terms": 0, "restated_value_misses": 0,
           "checked_against_observed_outcomes": 0, "observed_outcome_misses": 0,
           "externally_validated_against_observed_outcomes": 0}
    for e in entries:
        k = e.get("count_as", "")
        if k == "reproduced_against_source_outputs":
            out[k] += e["result"] == PASS
        elif k == "restated_values_inverted_to_source_terms":
            out[k] += 1
            out["restated_value_misses"] += e["result"] == MISS
        elif k == "checked_against_observed_outcomes":
            out[k] += 1
            out["observed_outcome_misses"] += e["result"] == MISS
            out["externally_validated_against_observed_outcomes"] += e["result"] == PASS
        elif k in out:
            out[k] += 1
    return out


def observed_outcome_rows(entries: list[dict] | None = None) -> list[dict]:
    """The comparisons with observed outcomes, as the dossier prints them: what was compared, the target, the model, the result."""
    entries = load() if entries is None else entries
    return [{"id": e["id"], "label": e["label"], "target": e["target"]["statement"],
             "model": e["model_format"].format(**e["observed"]), "result": e["result"], "source": e["source"]["citation"]}
            for e in entries if e.get("count_as") == "checked_against_observed_outcomes"]


def research_grade_validations(entries: list[dict] | None = None) -> dict[str, dict]:
    """`research_grade.VALIDATIONS`, from the ledger: the entries that name a pediatric model (`research_grade_model`), each a
    cross-validation of that model against a published model it was NOT built from (rule 4 of `econ/audit/research_grade.py`).
    It fails closed. An entry that names a model must be of kind `cross_validity`, must be marked `independent` (the source was
    not used to build the model), and must carry the published figure and the function that reproduces it (`published` and
    `reproduce`, "module:function"), or this raises and names the entry. A reproduction of the source a model was built from is
    verification, not this (decision D-031), so it cannot be entered. None does yet."""
    entries = load() if entries is None else entries
    out: dict[str, dict] = {}
    for e in entries:
        model = e.get("research_grade_model")
        if not model:
            continue
        missing = [k for k in ("published", "reproduce") if k not in e]
        if e["kind"] != CROSS_VALIDITY or e["independent"] is not True or missing:
            raise ValueError(
                f"ledger entry {e['id']} names research-grade model {model!r} but is not an independent cross validity check "
                f"(kind {e['kind']!r}, independent {e['independent']!r}, missing {missing}): a reproduction of the source a "
                "model was built from is verification and cannot enter research_grade.VALIDATIONS (decision D-031)")
        out[model] = e
    return out
