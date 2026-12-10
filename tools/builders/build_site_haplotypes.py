#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/pgx_haplotypes/<gene>_site_haplotypes.json: which defining sites of a star-allele gene sit together on one chromosome in a public phased panel (ledger E-905, 2026-12-05).

    python3 -m tools.builders.build_site_haplotypes GENE [GENE ...] --exclude FILE [FILE ...] [--write]

WHY. A star allele is a set of variants (SLCO1B1 *14 is c.388A>G with c.463C>A), so an unphased genome that is heterozygous at both sites fits *1/*14 and *4/*37, and CPIC's allele frequency table, which has no row for several of the alleles
involved, cannot choose. A phased panel can: it says how often a chromosome carries 388 with 463, 463 alone, 388 alone. The table is keyed by SITE ("<GRCh38 position>:<alternate base>"), so any candidate pair of any allele set can be scored from it.

SOURCE, NO LEAKAGE and WHAT IT HOLDS: as `tools/builders/build_dpyd_haplotypes.py` (the 1000 Genomes high-coverage phased panel, 3,202 samples; every sample of the exclusion files and every first-degree relative of one left out; the excluded IDs and their
hash recorded). Per group (ALL and each superpopulation): the number of chromosomes and, for every distinct set of the gene's defining single-base sites one chromosome carries, how many chromosomes carry exactly that set. Indel and repeat sites are not counted.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import urllib.request
from collections import Counter
from pathlib import Path

from tools.builders.build_dpyd_haplotypes import BASE, DEFS, PED, ROOT, relatives

OUT_DIR = ROOT / "data" / "pgx_haplotypes"


def panel_url(chrom: str) -> str:
    return f"{BASE}/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz"


_REPEAT = re.compile(r"^([ACGT]+)\((\d+)\)$")


def sites_of(gene: str) -> tuple[str, list[tuple[int, str]], dict[int, tuple[str, int, set[int]]]]:
    """(chromosome, the gene's single-base defining sites as (GRCh38 position, alternate base), its repeat sites {position: (unit, the reference repeat count, the counts CPIC defines)}) from CPIC's definitions.
    A repeat count other than the reference's is a site too, keyed "<position>:<unit>(<count>)" (UGT1A1's TA repeat: *28 is TA(8), *36 TA(6), *37 TA(9))."""
    g = json.loads(DEFS.read_text())["genes"][gene]
    out = {(s["position"], s["allele"]) for a in g["alleles"].values() if not a["reference"] for s in a["sites"] if len(s["allele"]) == 1 and s["allele"] in "ACGT"}
    ref_rep: dict[int, tuple[str, int]] = {}
    for a in g["alleles"].values():
        if a["reference"]:
            for s in a["sites"]:
                m = _REPEAT.match(s["allele"])
                if m:
                    ref_rep[s["position"]] = (m.group(1), int(m.group(2)))
    reps: dict[int, tuple[str, int, set[int]]] = {}
    for a in g["alleles"].values():
        for s in a["sites"]:
            m = _REPEAT.match(s["allele"])
            if m and s["position"] in ref_rep and m.group(1) == ref_rep[s["position"]][0] and int(m.group(2)) != ref_rep[s["position"]][1]:
                unit, rc = ref_rep[s["position"]]
                reps.setdefault(s["position"], (unit, rc, set()))[2].add(int(m.group(2)))
    return str(g["chrom"]), sorted(out), reps


def build(gene: str, exclude_files: list[Path]) -> dict:
    import pysam
    seed: set[str] = set()
    for f in exclude_files:
        for line in f.read_text().splitlines():
            for tok in line.replace("\t", " ").split():
                if len(tok) >= 6 and tok[:2] in ("HG", "NA") and tok[2:].isdigit():
                    seed.add(tok)
    ped_lines = urllib.request.urlopen(PED, timeout=120).read().decode().splitlines()[1:]
    ped = {r.split()[1]: (r.split()[2], r.split()[3]) for r in ped_lines}
    pop = {r.split()[1]: r.split()[6] for r in ped_lines}
    excluded = seed | relatives(ped, seed)
    chrom, sites, reps = sites_of(gene)
    tf = pysam.TabixFile(panel_url(chrom))
    samples = next(ln for ln in tf.header if ln.startswith("#CHROM")).rstrip("\n").split("\t")[9:]
    keep = [i for i, s in enumerate(samples) if s not in excluded]
    carried = {samples[i]: [set(), set()] for i in keep}
    seen = set()
    for k, (p, b) in enumerate(sites):
        for ln in tf.fetch(f"chr{chrom}", p - 1, p):
            c = ln.split("\t")
            if int(c[1]) != p or len(c[3]) != 1:
                continue
            alleles = [c[3], *c[4].split(",")]
            if b not in alleles:
                continue
            ai = str(alleles.index(b))
            seen.add((p, b))
            for i in keep:
                gt = c[9 + i].split(":")[0].replace("/", "|").split("|")
                if len(gt) == 2:
                    for h in (0, 1):
                        if gt[h] == ai:
                            carried[samples[i]][h].add(k)
    rep_keys: list[str] = []
    for p, (unit, rc, counts) in sorted(reps.items()):
        keys = {c: f"{p}:{unit}({c})" for c in sorted(counts)}
        base = len(sites) + len(rep_keys)
        idx = {c: base + i for i, c in enumerate(sorted(counts))}
        rep_keys += [keys[c] for c in sorted(counts)]
        span = (rc + 4) * len(unit)
        for ln in tf.fetch(f"chr{chrom}", p - 6, p + span):
            c = ln.split("\t")
            ref = c[3]
            alleles = [ref, *c[4].split(",")]
            diffs = {i: len(a) - len(ref) for i, a in enumerate(alleles) if not a.startswith("<") and len(a) != len(ref) and (len(a) - len(ref)) % len(unit) == 0}
            if not diffs or not (p - 6 <= int(c[1]) <= p + span):
                continue
            for i in keep:
                gt = c[9 + i].split(":")[0].replace("/", "|").split("|")
                if len(gt) != 2:
                    continue
                for h in (0, 1):
                    if gt[h].isdigit() and int(gt[h]) in diffs:
                        n = rc + diffs[int(gt[h])] // len(unit)
                        if n in idx:
                            carried[samples[i]][h].add(idx[n])
    groups: dict[str, Counter] = {g: Counter() for g in ("ALL", "EUR", "AFR", "EAS", "SAS", "AMR")}
    n_chrom: Counter = Counter()
    for s, haps in carried.items():
        for h in (0, 1):
            key = tuple(sorted(haps[h]))
            for g in ("ALL", pop.get(s, "")):
                if g in groups:
                    groups[g][key] += 1
                    n_chrom[g] += 1
    return {"schema": 1, "kind": "sites", "gene": gene, "build": "GRCh38", "variants": [f"{p}:{b}" for p, b in sites] + rep_keys,
            "variant_sites_not_in_panel": [f"{p}:{b}" for p, b in sites if (p, b) not in seen],
            "groups": {g: {"n_chromosomes": n_chrom[g], "combos": [[list(k), v] for k, v in sorted(c.items())]} for g, c in groups.items()},
            "provenance": {"panel": panel_url(chrom), "pedigree": PED, "panel_samples": len(samples), "kept_samples": len(keep), "excluded_samples": len(samples) - len(keep),
                           "excluded_rule": "every sample in the exclusion files (the GeT-RM list and truth table, the development list, the held-out manifest and the unseen set's assembly samples) and every first-degree relative of one (parents, children, full siblings) in the panel's pedigree",
                           "exclusion_files": [f.name for f in exclude_files], "seed_samples": len(seed), "excluded_ids": sorted(excluded),
                           "excluded_ids_sha256": hashlib.sha256("\n".join(sorted(excluded)).encode()).hexdigest(),
                           "builder": "tools/builders/build_site_haplotypes.py", "phasing": "statistical phasing of the NYGC 3,202-sample high-coverage callset",
                           "note": "a chromosome carries a site when its phased allele equals CPIC's alternate base there; indels and sequence-kind sites are not counted"}}


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("genes", nargs="+")
    ap.add_argument("--exclude", nargs="+", type=Path, required=True)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    for gene in a.genes:
        doc = build(gene, a.exclude)
        pr = doc["provenance"]
        print(f"{gene}: {len(doc['variants'])} sites ({len(doc['variant_sites_not_in_panel'])} not in panel), kept {pr['kept_samples']}, excluded {pr['excluded_samples']}, sha {pr['excluded_ids_sha256'][:12]}")
        if a.write:
            OUT_DIR.mkdir(parents=True, exist_ok=True)
            (OUT_DIR / f"{gene.lower()}_site_haplotypes.json").write_text(json.dumps(doc, indent=0, sort_keys=True) + "\n")
