#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/pgx_haplotypes/dpyd_haplotypes.json: which DPYD variants sit together on one chromosome in a public phased panel (ledger E-903, 2026-12-05; owner: "lets hit 20/20 or higher" on DPYD).

    python3 -m tools.builders.build_dpyd_haplotypes --exclude FILE [FILE ...] [--write]

WHY. When a genome carries three or more DPYD variant copies, which variants share a chromosome is unknown and short reads cannot span the gene, so every split fits the letters and independent allele frequencies cannot tell them apart. A
phased population panel can: it says how often, say, c.85T>C and c.1627A>G are seen on one chromosome.

SOURCE. The 1000 Genomes high-coverage phased panel (NYGC, 3,202 samples, GRCh38, SNVs, indels and SVs, statistically phased), read by region from the public FTP over HTTPS; only the positions of CPIC's single-base DPYD alleles are fetched. Public aggregate
use of public data; no person's own file.

NO LEAKAGE. The program's test genomes are 1000 Genomes members. Every sample named in the exclusion files and every first-degree relative of one (parents, children, full siblings, from the panel's pedigree file) is left out of the counts, so no test sample's own
chromosomes, nor those of a relative who shares them, enter the table. The exclusion files used: the GeT-RM sample list and truth table, the development list, the held-out manifest (`heldout_manifest.json`) and the unseen set's assembly samples (`unseen_manifest.json`,
`assembly_samples`). An earlier build used only the GeT-RM files and the development list, and so counted 23 of the 24 unseen assembly samples (ledger E-903, corrected 2026-12-05); this one names every file it used. The file lists the excluded sample IDs (public 1000 Genomes names,
the union only, so it does not say which set a sample belongs to).

WHAT IT HOLDS. Per group (ALL, and each 1000 Genomes superpopulation EUR, AFR, EAS, SAS, AMR): the number of chromosomes, and for every distinct set of CPIC DPYD variants one chromosome carries, how many chromosomes carry exactly that set.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DEFS = ROOT / "data" / "pgx_definitions" / "allele_definitions.json"
OUT = ROOT / "data" / "pgx_haplotypes" / "dpyd_haplotypes.json"
BASE = "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage"
PANEL = f"{BASE}/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"
PED = f"{BASE}/20130606_g1k_3202_samples_ped_population.txt"


def variants() -> dict[str, list[tuple[int, str]]]:
    """CPIC's DPYD alleles that are defined by single-base changes: name -> [(GRCh38 position, alternate base)] (a haplotype allele with two sites, HapB3, needs both)."""
    g = json.loads(DEFS.read_text())["genes"]["DPYD"]
    out = {}
    for name, a in g["alleles"].items():
        if a["reference"] or not a["sites"]:
            continue
        sites = [(s["position"], s["allele"]) for s in a["sites"]]
        if all(len(b) == 1 and b in "ACGT" for _, b in sites):
            out[name] = sites
    return out


def relatives(ped: dict[str, tuple[str, str]], seed: set[str]) -> set[str]:
    """First-degree relatives of `seed` in the pedigree: parents, children, and full siblings (same two parents)."""
    out: set[str] = set()
    for s, (f, m) in ped.items():
        if s in seed:
            out |= {x for x in (f, m) if x not in ("0", "")}
        if (f in seed or m in seed) and f != "0" and m != "0":
            out.add(s)
        for t in seed:
            if t in ped and ped[t] == (f, m) and (f, m) != ("0", "0"):
                out.add(s)
    return out


def build(exclude_files: list[Path]) -> dict:
    import pysam
    seed: set[str] = set()
    for f in exclude_files:
        for line in f.read_text().splitlines():
            for tok in line.replace("\t", " ").split():
                if len(tok) >= 6 and tok[:2] in ("HG", "NA") and tok[2:].isdigit():
                    seed.add(tok)
    import urllib.request
    ped_lines = urllib.request.urlopen(PED, timeout=120).read().decode().splitlines()[1:]
    ped = {r.split()[1]: (r.split()[2], r.split()[3]) for r in ped_lines}
    pop = {r.split()[1]: r.split()[6] for r in ped_lines}
    excluded = seed | relatives(ped, seed)
    tf = pysam.TabixFile(PANEL)
    samples = next(ln for ln in tf.header if ln.startswith("#CHROM")).rstrip("\n").split("\t")[9:]
    keep = [i for i, s in enumerate(samples) if s not in excluded]
    kept_samples = [samples[i] for i in keep]
    var = variants()
    names = sorted(var)
    idx_of = {n: k for k, n in enumerate(names)}
    carried: dict[str, list[set[int]]] = {s: [set(), set()] for s in kept_samples}      # per sample, per haplotype copy, the variants carried
    sites: dict[tuple[int, str], list[str]] = defaultdict(list)
    for n in names:
        for p, b in var[n]:
            sites[(p, b)].append(n)
    seen_site: dict[tuple[int, str], bool] = {}
    partial: dict[str, dict[tuple[int, str], list[bool]]] = {}
    for (p, b), _nm in sorted(sites.items()):
        seen_site[(p, b)] = False
        for ln in tf.fetch("chr1", p - 1, p):
            c = ln.split("\t")
            if int(c[1]) != p or len(c[3]) != 1:
                continue
            alleles = [c[3], *c[4].split(",")]
            if b not in alleles:
                continue
            ai = alleles.index(b)
            seen_site[(p, b)] = True
            for i in keep:
                gt = c[9 + i].split(":")[0].replace("/", "|").split("|")
                if len(gt) != 2:
                    continue
                for h in (0, 1):
                    if gt[h] == str(ai):
                        partial.setdefault(samples[i], {}).setdefault((p, b), [False, False])[h] = True
    for s in kept_samples:
        have = partial.get(s, {})
        for n in names:
            for h in (0, 1):
                if all(have.get(ps, [False, False])[h] for ps in var[n]):
                    carried[s][h].add(idx_of[n])
    groups: dict[str, Counter] = {g: Counter() for g in ("ALL", "EUR", "AFR", "EAS", "SAS", "AMR")}
    n_chrom: Counter = Counter()
    for s in kept_samples:
        for h in (0, 1):
            key = tuple(sorted(carried[s][h]))
            for g in ("ALL", pop.get(s, "")):
                if g in groups:
                    groups[g][key] += 1
                    n_chrom[g] += 1
    return {"schema": 1, "gene": "DPYD", "build": "GRCh38", "variants": names,
            "variant_sites": {n: [[p, b] for p, b in var[n]] for n in names},
            "variant_sites_not_in_panel": sorted(n for n in names if not all(seen_site.get(ps) for ps in var[n])),
            "groups": {g: {"n_chromosomes": n_chrom[g], "combos": [[list(k), v] for k, v in sorted(c.items())]} for g, c in groups.items()},
            "provenance": {"panel": PANEL, "pedigree": PED, "panel_samples": len(samples), "kept_samples": len(kept_samples), "excluded_samples": len(samples) - len(kept_samples),
                           "excluded_rule": "every sample in the exclusion files (the GeT-RM list and truth table, the development list, the held-out manifest and the unseen set's assembly samples) and every first-degree relative of one (parents, children, full siblings) in the panel's pedigree",
                           "exclusion_files": [f.name for f in exclude_files], "seed_samples": len(seed),
                           "excluded_ids": sorted(excluded), "excluded_ids_sha256": hashlib.sha256("\n".join(sorted(excluded)).encode()).hexdigest(),
                           "builder": "tools/builders/build_dpyd_haplotypes.py", "phasing": "statistical phasing of the NYGC 3,202-sample high-coverage callset",
                           "note": "carriers are chromosomes whose phased allele equals CPIC's alternate base at every site of the allele; indels and sequence-kind alleles are not counted"}}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--exclude", nargs="+", type=Path, required=True)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    doc = build(a.exclude)
    pr = doc["provenance"]
    print(f"{len(doc['variants'])} variants, panel {pr['panel_samples']} samples, kept {pr['kept_samples']}, excluded {pr['excluded_samples']}, not in panel: {doc['variant_sites_not_in_panel']}")
    print({g: v["n_chromosomes"] for g, v in doc["groups"].items()})
    if a.write:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps(doc, indent=0, sort_keys=True) + "\n")
        print("wrote", OUT)
