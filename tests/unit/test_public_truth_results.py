# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The measured public-truth results (`validation/public_truth/results/`) against their committed per-output thresholds, offline.

The results are the program's calls on public 1000 Genomes and GIAB genomes, measured once (`tools/benchmark/public_truth_*.py`) and committed with the
program commit they were measured on. This test reads them; it runs no caller on a genome. What it pins:

- every metric the report derives has a committed threshold (`validation/public_truth/thresholds.json`: a floor or a ceiling, and the basis for it),
  and every measured value meets its threshold;
- no discordance outside the known ones: each discordant GeT-RM row is listed in `known_findings.json` with its ledger row, and a listed row that
  no longer discords is reported so its entry is deleted;
- a positive control: a doctored copy of the results (a discordant row added, a Y disagreement, an HLA sensitivity collapse) fails the check;
- a replay: the production star-allele caller, run on the per-site genotypes committed with the results, gives the phenotypes committed with them. A change
  to a caller's tables that moves a phenotype turns this red: re-measure (the report tool) and review what moved.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path

import pandas as pd

from tools.benchmark import public_truth_report as R

ROOT = Path(__file__).resolve().parents[2]
TRUTH = ROOT / "validation" / "public_truth"
THRESHOLDS = json.loads((TRUTH / "thresholds.json").read_text())["thresholds"]
KNOWN = json.loads((TRUTH / "known_findings.json").read_text())["findings"]
RESULTS = R.load_results()
METRICS = R.metrics(RESULTS)


def failures(metrics: dict[str, float], thresholds: dict) -> list[str]:
    out = []
    for name, t in thresholds.items():
        if name not in metrics:
            out.append(f"{name}: not measured")
        elif "min" in t and metrics[name] < t["min"]:
            out.append(f"{name}: {metrics[name]} is below its floor {t['min']} ({t['basis']})")
        elif "max" in t and metrics[name] > t["max"]:
            out.append(f"{name}: {metrics[name]} is above its ceiling {t['max']} ({t['basis']})")
    return out


def discordant_keys(results: dict) -> set[str]:
    return {f"{r['sample']}:{r['gene']}" for r in results["pgx_getrm"]["rows"] if "discordant" in r["bucket"]}


def test_every_result_file_says_what_it_was_measured_on():
    assert set(RESULTS) >= {"pgx_getrm", "smn_getrm", "cyp2d6_getrm", "y_poznik", "hla_tags", "hg002_v5.0q"}
    for name, doc in RESULTS.items():
        assert doc["measured_on"]["program_commit"] and doc["measured_on"]["cpic_diplotype_tables_retrieved"], name


def test_every_measured_metric_has_a_threshold_and_meets_it():
    assert not [m for m in METRICS if m not in THRESHOLDS], "metrics with no threshold: " + ", ".join(sorted(m for m in METRICS if m not in THRESHOLDS))
    assert not failures(METRICS, THRESHOLDS), "\n".join(failures(METRICS, THRESHOLDS))


def test_every_threshold_names_its_basis():
    for name, t in THRESHOLDS.items():
        assert t.get("basis") and ("min" in t) != ("max" in t), name


def test_no_discordance_outside_the_known_findings():
    new = sorted(discordant_keys(RESULTS) - set(KNOWN))
    assert not new, f"a new discordance with GeT-RM (file a ledger row, then list it in known_findings.json): {new}"


def test_every_known_discordance_still_reproduces():
    gone = sorted(k for k in set(KNOWN) - discordant_keys(RESULTS) if not KNOWN[k].get("pending_fix"))
    assert not gone, f"these listed findings no longer discord; the lane that fixed them deletes their entries: {gone}"


def test_a_pending_fix_entry_is_cleared_by_the_next_measurement():
    # An entry marked pending_fix is a consensus gap that appears once a named fix lands (the committed results predate it). Until then it
    # may be absent from the results; once the results are re-measured on the fix it must discord, and the marker is deleted.
    measured = discordant_keys(RESULTS)
    stale = sorted(k for k, v in KNOWN.items() if v.get("pending_fix") and k in measured)
    assert not stale, f"these pending entries now discord in the results; delete their pending_fix marker: {stale}"


def test_every_known_finding_names_a_ledger_row_and_a_reason():
    for key, v in KNOWN.items():
        assert str(v.get("ledger", "")).startswith("E-") and v.get("reason"), key


# ── positive controls ────────────────────────────────────────────────────────

def test_a_doctored_discordance_is_caught():
    doctored = copy.deepcopy(RESULTS)
    doctored["pgx_getrm"]["rows"].append({"sample": "NA00000", "gene": "CYP2C19", "bucket": "discordant", "getrm": "*2/*17"})
    assert "NA00000:CYP2C19" in discordant_keys(doctored) - set(KNOWN)


def test_doctored_metrics_fail_their_thresholds():
    bad = copy.deepcopy(RESULTS)
    bad["y_poznik"]["summary"]["relations"]["disagrees_other_lineage"] = 3
    bad["hla_tags"]["by_allele"]["HLA-B*57:01"]["ALL"]["sensitivity"] = 0.1
    bad["smn_getrm"]["smn1_match"] = 0
    bad["hg002_v5.0q"]["mismatches"] = 2
    found = " ".join(failures(R.metrics(bad), THRESHOLDS))
    assert all(k in found for k in ("y.disagrees_other_lineage", "hla.B*57:01.sensitivity", "smn.smn1_match", "hg002.mismatches")), found


# ── replay of the production caller on the committed per-site genotypes ──────

def replay_gene(gene: str, typed: dict) -> str | None:
    from pgx import core
    rows = []
    for rsid, (genotype, dosage, called) in typed.items():
        if called and genotype is not None:
            rows.append({"rsid": rsid, "chrom": "", "pos": 0, "genotype": genotype, "source": "replay", "alt_dosage": dosage})
    frame = pd.DataFrame(rows).set_index("rsid") if rows else pd.DataFrame(columns=["chrom", "pos", "genotype", "source", "alt_dosage"]).set_index(pd.Index([], name="rsid"))
    frame.attrs["build"] = "grch38"
    return core._analyze_gene(gene, core.GENES[gene], frame).get("phenotype_code")


def test_the_production_caller_gives_the_committed_phenotypes_on_the_committed_genotypes():
    typed = RESULTS["pgx_getrm"]["typed"]
    moved = []
    for sample, genes in typed.items():
        for gene, sites in genes.items():
            if gene == "_phenotype" or gene not in ("CYP2C19", "CYP2C9", "CYP3A5", "TPMT", "NUDT15", "SLCO1B1", "DPYD", "VKORC1", "UGT1A1"):
                continue
            want = genes["_phenotype"].get(gene)
            got = replay_gene(gene, sites)
            if got != want:
                moved.append((sample, gene, want, got))
    assert not moved, f"{len(moved)} phenotype(s) differ from the measured ones, e.g. {moved[:5]}: re-measure with tools/benchmark/public_truth_report.py and review"
    assert sum(1 for g in typed.values() for k in g if k != "_phenotype") >= 800
