# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Validate the read-level scans on PUBLIC 1000 Genomes genomes: repeat sizes by Mendelian consistency in trios. 2026-11-07.

    python3 -m tools.benchmark.validate_read_scans repeats --ref GRCh38_full_analysis_set_plus_decoy_hla.fa --out DIR \
        [--trios 12] [--families NA12878,NA19240,HG00514] [--workers 8] [--eh-ref GRCh38.fa]
    python3 -m tools.benchmark.validate_read_scans mito --ref GRCh38_full_analysis_set_plus_decoy_hla.fa --out DIR [--trios 24]
    python3 -m tools.benchmark.validate_read_scans chip --ref GRCh38_full_analysis_set_plus_decoy_hla.fa --out DIR [--sample NA12878] [--vafs 0.05,0.1,0.2,0.3]

PUBLIC DATA ONLY. Each sample's NYGC 30x CRAM is read remotely, region by region, from the 1000 Genomes AWS mirror; only the repeat loci and their off-target windows are fetched. No person's genome is read here.

MITOCHONDRIAL DNA is inherited from the mother alone, so a child's haplogroup must match the mother's and the child's homoplasmic variants must be the mother's: the `mito` command scores that, with the
father (a different lineage) as the negative control, again without any outside truth.

CLONAL HEMATOPOIESIS has no public truth in these genomes either, so the `chip` command measures sensitivity by SPIKE-IN: it takes a real public genome's reads over a CHIP gene and changes a chosen share of the reads at a driver
position to the driver base (DNMT3A R882H, JAK2 V617F, SF3B1 K700E, a TET2 nonsense and so on), then asks the scan to find it. The share at which a driver is found, and the share below which it is not, is the scan's real detection limit at that
genome's depth. The unmodified genome is run too: anything the scan reports there is a false positive.

WHY TRIOS. There is no public truth for repeat sizes at all 31 loci in these genomes, but a child's two alleles must be one from each parent. If ExpansionHunter sizes an allele wrongly in any of the three genomes the child's genotype stops being
explainable, so the rate at which trios are consistent measures sizing accuracy without any outside truth. For an X-linked locus a son's single allele must be one of his mother's. A locus is scored only where all three calls are confident
(`DIRECT_REPEAT_CALL`); every other status is counted and left out, never forgiven. Exact agreement and agreement within one repeat unit are both reported. The run also counts confident calls in the pathogenic range: in healthy
population samples they should be almost none, and each one is listed for review rather than assumed to be an error.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from core.repeat_calls import RepeatCallStatus
from core.repeat_eh import call_repeats

PUBLIC = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "validation-public"


def pedigree(path: Path) -> dict[str, dict]:
    rows = [line.rstrip("\n").split() for line in Path(path).read_text().splitlines()]
    hdr = rows[0]
    return {r[1]: dict(zip(hdr, r, strict=False)) for r in rows[1:]}


def complete_trios(ped: dict, urls: dict) -> list[tuple[str, str, str]]:
    return [(s, r["FatherID"], r["MotherID"]) for s, r in ped.items()
            if s in urls and r["FatherID"] in urls and r["MotherID"] in urls and r["FatherID"] != "0" and r["MotherID"] != "0"]


def mendelian(child: list[int], father: list[int], mother: list[int], tol: int = 0, x_son: bool = False) -> bool:
    """Whether `child`'s alleles can be one from each parent (a son's single X allele: one of the mother's), each within `tol` repeat units."""
    def near(a, b):
        return abs(a - b) <= tol
    if x_son:
        return len(child) == 1 and any(near(child[0], m) for m in mother)
    if len(child) != 2 or not father or not mother:
        return False
    a, b = child
    return (any(near(a, f) for f in father) and any(near(b, m) for m in mother)) or (any(near(b, f) for f in father) and any(near(a, m) for m in mother))


def scan_row(scan) -> dict:
    return {"status": scan.status, "reason": scan.reason, "sex": scan.sex, "coverage": scan.coverage, "read_length": scan.read_length,
            "loci": {c.gene: {"status": c.status.value, "alleles": [n for n in (c.allele_1_repeat_count, c.allele_2_repeat_count) if n is not None],
                              "ci": c.confidence_interval, "support": c.read_support, "category": c.pathogenicity_category.value if c.pathogenicity_category else None}
                     for c in scan.calls}}


def run_repeats(args) -> int:
    urls = json.loads((PUBLIC / "cram_urls.json").read_text())
    ped = pedigree(PUBLIC / "g1k_3202_ped.txt")
    trios = [t for t in complete_trios(ped, urls)]
    if args.families:
        want = set(args.families.split(","))
        trios = [t for t in trios if t[0] in want]
    else:
        trios = trios[:: max(1, len(trios) // max(1, args.trios))][: args.trios]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    cache = out / "scans.jsonl"
    done = {r["sample"]: r for r in map(json.loads, cache.read_text().splitlines())} if cache.is_file() else {}
    work = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "eh-public-work"
    for trio in trios:
        for s in trio:
            if s in done:
                continue
            sex = {"1": "male", "2": "female"}.get(ped[s]["Sex"])
            scan = call_repeats(urls[s], work, sex=sex, slice_reference=args.ref, slice_workers=args.workers, reference=args.eh_ref or None)
            row = {"sample": s, "pedigree_sex": sex, **scan_row(scan)}
            done[s] = row
            with open(cache, "a") as f:
                f.write(json.dumps(row) + "\n")
            print(json.dumps({"sample": s, "status": scan.status, "reason": scan.reason[:80], "coverage": scan.coverage}), flush=True)
    return summarize(trios, done, ped, out)


def summarize(trios, done, ped, out: Path) -> int:
    genes: dict[str, dict] = {}
    flagged = []
    for child, father, mother in trios:
        rows = [done.get(s) for s in (child, father, mother)]
        if not all(r and r["status"] == "called" for r in rows):
            continue
        for gene in rows[0]["loci"]:
            g = genes.setdefault(gene, {"trios": 0, "evaluable": 0, "exact": 0, "within1": 0, "not_evaluable": {}})
            g["trios"] += 1
            trio_calls = [r["loci"].get(gene) for r in rows]
            if not all(x and x["status"] == RepeatCallStatus.DIRECT_REPEAT_CALL.value for x in trio_calls):
                for x in trio_calls:
                    k = (x or {}).get("status", "missing")
                    if k != RepeatCallStatus.DIRECT_REPEAT_CALL.value:
                        g["not_evaluable"][k] = g["not_evaluable"].get(k, 0) + 1
                continue
            x_son = gene in ("FMR1", "AR", "AFF2") and ped[child]["Sex"] == "1"
            ch, fa, mo = (x["alleles"] for x in trio_calls)
            g["evaluable"] += 1
            g["exact"] += mendelian(ch, fa, mo, 0, x_son)
            g["within1"] += mendelian(ch, fa, mo, 1, x_son)
        for r, s in zip(rows, (child, father, mother), strict=True):
            for gene, c in r["loci"].items():
                if c["status"] == RepeatCallStatus.DIRECT_REPEAT_CALL.value and c["category"] in ("pathogenic", "full_mutation", "premutation", "reduced_penetrance"):
                    flagged.append({"sample": s, "gene": gene, "alleles": c["alleles"], "category": c["category"], "support": c["support"]})
    tot_e = sum(g["evaluable"] for g in genes.values())
    tot_x = sum(g["exact"] for g in genes.values())
    tot_1 = sum(g["within1"] for g in genes.values())
    summary = {"trios_scored": max((g["trios"] for g in genes.values()), default=0), "locus_trios_evaluable": tot_e, "exact": tot_x, "within_one_unit": tot_1,
               "confident_calls_in_a_non_normal_band": flagged, "by_locus": genes}
    (out / "summary.json").write_text(json.dumps(summary, indent=1))
    print(f"trios scored {summary['trios_scored']}; locus-trio pairs evaluable {tot_e}: Mendelian-consistent exactly {tot_x}, within one repeat unit {tot_1}; "
          f"{len(flagged)} confident calls in a non-normal band (listed in summary.json)")
    return 0


def run_mito(args) -> int:
    """Child against mother (must agree) and against father (should not) on haplogroup and homoplasmic variants."""
    from core.mito_reads import call_mito
    urls = json.loads((PUBLIC / "cram_urls.json").read_text())
    ped = pedigree(PUBLIC / "g1k_3202_ped.txt")
    trios = complete_trios(ped, urls)
    trios = trios[:: max(1, len(trios) // max(1, args.trios))][: args.trios]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    cache = out / "mito_scans.jsonl"
    done = {r["sample"]: r for r in map(json.loads, cache.read_text().splitlines())} if cache.is_file() else {}
    work = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "mito-public-work"
    k, n = (int(x) for x in args.shard.split("/"))
    for trio in trios[k::n]:                    # one process per shard; a later run without --shard scores everything from the cache
        for s in trio:
            if s in done and done[s]["status"] == "called":       # a scan that failed is tried again (the cache keeps the last line per sample)
                continue
            scan = call_mito(urls[s], work, reference=args.ref)
            row = {"sample": s, "status": scan.status, "reason": scan.reason, "haplogroup": scan.haplogroup, "quality": scan.haplogroup_quality,
                   "contamination": scan.contamination, "mean_depth": scan.mean_depth,
                   "homoplasmic": sorted(v.name for v in scan.variants if v.homoplasmic),
                   "heteroplasmic": {v.name: v.level for v in scan.variants if not v.homoplasmic}}
            done[s] = row
            with open(cache, "a") as f:
                f.write(json.dumps(row) + "\n")
            print(json.dumps({k: row[k] for k in ("sample", "status", "haplogroup", "mean_depth")}), flush=True)
    def jac(a, b):
        return (len(set(a) & set(b)) / len(set(a) | set(b))) if (a or b) else 1.0
    scored, mother_same, father_same, macro_m, macro_f, jm, jf, het_n, contam = 0, 0, 0, 0, 0, [], [], [], 0
    for child, father, mother in trios:
        c, f, m = (done.get(x) for x in (child, father, mother))
        if not all(x and x["status"] == "called" and x["haplogroup"] for x in (c, f, m)):
            continue
        scored += 1
        mother_same += c["haplogroup"] == m["haplogroup"]
        father_same += c["haplogroup"] == f["haplogroup"]
        macro_m += c["haplogroup"][0] == m["haplogroup"][0]
        macro_f += c["haplogroup"][0] == f["haplogroup"][0]
        jm.append(jac(c["homoplasmic"], m["homoplasmic"]))
        jf.append(jac(c["homoplasmic"], f["homoplasmic"]))
        het_n += [len(c["heteroplasmic"])]
        contam += sum(1 for x in (c, f, m) if x["contamination"] == "YES")
    n = max(scored, 1)
    summary = {"trios_scored": scored, "child_haplogroup_equals_mother": mother_same, "child_haplogroup_equals_father": father_same,
               "same_first_letter_as_mother": macro_m, "same_first_letter_as_father": macro_f,
               "mean_jaccard_homoplasmic_child_vs_mother": round(sum(jm) / n, 4), "mean_jaccard_homoplasmic_child_vs_father": round(sum(jf) / n, 4),
               "median_heteroplasmic_calls_per_child": sorted(het_n)[len(het_n) // 2] if het_n else None, "samples_flagged_contaminated": contam}
    (out / "mito_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary))
    return 0


def protein_snv(gene, fasta, spec: str):
    """The single-base change that gives protein change `spec` (like R882H, K700E, Q1000*) in `gene`, as (chrom, pos, ref, alt) in genomic orientation, or None."""
    import re

    from core.chip_consequence import _CODON, _COMP
    m = re.fullmatch(r"([A-Z])(\d+)([A-Z*])", spec)
    ref_aa, n, alt_aa = m.group(1), int(m.group(2)), m.group(3)
    pos = gene.positions()[(n - 1) * 3:(n - 1) * 3 + 3]
    bases = [fasta.fetch(gene.chrom, p - 1, p).upper() for p in pos]
    codon = "".join(b.translate(_COMP) for b in bases) if gene.strand < 0 else "".join(bases)
    if _CODON.get(codon) != ref_aa:
        return None
    for k in range(3):
        for b in "ACGT":
            if b != codon[k] and _CODON.get(codon[:k] + b + codon[k + 1:]) == alt_aa:
                g_ref = bases[k]
                g_alt = b.translate(_COMP) if gene.strand < 0 else b
                return gene.chrom, pos[k], g_ref, g_alt
    return None


def spike(src_bam: Path, out_bam: Path, chrom: str, pos: int, alt: str, vaf: float, seed: int) -> dict:
    """Copy `src_bam`, changing the base at `pos` to `alt` in a random `vaf` share of the reads that cover it."""
    import random

    import pysam
    rnd = random.Random(seed)
    n_cov = n_mut = 0
    with pysam.AlignmentFile(str(src_bam), "rb") as src, pysam.AlignmentFile(str(out_bam), "wb", template=src) as out:
        for r in src.fetch(until_eof=True):
            if r.reference_name == chrom and not r.is_unmapped and r.reference_start <= pos - 1 < r.reference_end:
                qi = dict((rp, qp) for qp, rp in r.get_aligned_pairs(matches_only=True)).get(pos - 1)
                if qi is not None:
                    n_cov += 1
                    if rnd.random() < vaf:
                        q = r.query_qualities
                        seq = list(r.query_sequence)
                        seq[qi] = alt
                        r.query_sequence = "".join(seq)
                        r.query_qualities = q
                        n_mut += 1
            out.write(r)
    pysam.index(str(out_bam))
    return {"covering_reads": n_cov, "changed_reads": n_mut}


# one change per rule shape of the consensus list (hotspot, truncation limited to exons or to codons, missense range, RING-domain missense), and, marked "!",
# changes the rules must NOT report: a stop outside ASXL1's and PPM1D's named exons and a TET2 missense outside its ranges. Each was checked against GRCh38's codon.
DEFAULT_SPIKES = ("DNMT3A:R882H,JAK2:V617F,SF3B1:K700E,SRSF2:P95H,IDH2:R140Q,TP53:R248Q,ASXL1:R693*,TET2:K1001*,PPM1D:K433*,CSF3R:Q741*,TET2:F1300C,CBL:C381F,"
                  "!ASXL1:E100*,!PPM1D:E30*,!TET2:L500F")


def run_chip(args) -> int:
    import pysam

    from core.chip_reads import call_chip, load_regions
    from core.read_slices import extract_slice
    urls = json.loads((PUBLIC / "cram_urls.json").read_text())
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    fasta_path = args.eh_ref or str(Path(__file__).resolve().parents[2] / "reference" / "genome" / "GRCh38.fa")
    genes = load_regions()
    fa = pysam.FastaFile(fasta_path)
    specs = [x.lstrip("!").split(":") for x in args.spikes.split(",")]
    must_ignore = {tuple(x.lstrip("!").split(":")) for x in args.spikes.split(",") if x.startswith("!")}
    base = out / "base.bam"
    if not base.is_file():
        regions = [(genes[g].chrom, max(0, a - 400), b + 400) for g in dict.fromkeys(g for g, _ in specs) for a, b in genes[g].cds]
        extract_slice(urls[args.sample], regions, base, naming="ensembl", reference=args.ref, only_contigs=frozenset(fa.references), workers=args.workers)
    rows = []
    work = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "chip-public-work"
    targets = []
    for g, spec in specs:
        snv = protein_snv(genes[g], fa, spec)
        if snv is None:
            rows.append({"gene": g, "spec": spec, "error": "no single-base change gives this protein change at the reference codon"})
        else:
            targets.append((g, spec, *snv))
    plan = [(0.0, 0)] + [(float(v), int(sd)) for v in args.vafs.split(",") for sd in args.seeds.split(",")]
    for vaf, seed in plan:
        # every driver goes into ONE copy of the genome (they sit in different genes, so they do not interact), then the scan runs once
        cur, infos = base, {}
        for i, (g, spec, chrom, pos, _ref, alt) in enumerate(targets if vaf else []):
            nxt = out / f"step_{i}_{g}_{vaf}.bam"                          # one file per spike: a gene can carry several (TET2 here), and a step must never overwrite its own input
            infos[(g, spec)] = spike(cur, nxt, chrom, pos, alt, vaf, seed=seed)
            if cur != base:
                cur.unlink(missing_ok=True)
                Path(str(cur) + ".bai").unlink(missing_ok=True)
            cur = nxt
        scan = call_chip(str(cur), work, reference=fasta_path)
        found_keys = {(f.gene, f.pos): f for f in scan.findings}
        spiked_keys = {(g, pos) for g, _, _, pos, _, _ in targets}
        if vaf == 0.0:
            rows.append({"vaf": 0.0, "scan": scan.status, "reason": scan.reason[:120], "false_positives": [f.name for f in scan.findings], "min_detectable_vaf": scan.min_detectable_vaf,
                         "median_depth": scan.median_depth})
            print(json.dumps(rows[-1]), flush=True)
        else:
            for g, spec, chrom, pos, ref, alt in targets:
                f = found_keys.get((g, pos))
                inf = infos[(g, spec)]
                rows.append({"gene": g, "spec": spec, "expected": "ignore" if (g, spec) in must_ignore else "report", "vaf": vaf, "seed": seed,
                             "realized_share": round(inf["changed_reads"] / max(inf["covering_reads"], 1), 3),
                             "position": f"{chrom}:{pos} {ref}>{alt}", **inf, "scan": scan.status, "found": bool(f),
                             "found_vaf": f.vaf if f else None, "alt_reads": f.alt_reads if f else None, "depth": f.depth if f else None,
                             "min_detectable_vaf": scan.min_detectable_vaf, "median_depth": scan.median_depth})
                print(json.dumps({k: rows[-1].get(k) for k in ("gene", "spec", "expected", "vaf", "covering_reads", "found", "found_vaf", "alt_reads", "depth")}), flush=True)
            others = [f.name for f in scan.findings if (f.gene, f.pos) not in spiked_keys]
            if others:
                rows.append({"vaf": vaf, "unexpected_findings": others})
                print(json.dumps(rows[-1]), flush=True)
        if cur != base:
            cur.unlink(missing_ok=True)
            Path(str(cur) + ".bai").unlink(missing_ok=True)
    (out / "chip_spike.json").write_text(json.dumps(rows, indent=1))
    by = {}
    bins = ((0.0, 0.10, "under 10%"), (0.10, 0.15, "10% to 15%"), (0.15, 0.20, "15% to 20%"), (0.20, 0.35, "20% to 35%"), (0.35, 1.01, "35% and over"))
    for r in rows:
        if r.get("vaf") and r.get("expected") == "report":
            label = next(lbl for lo, hi, lbl in bins if lo <= r["realized_share"] < hi)      # what was REALLY spiked, not the nominal share
            b = by.setdefault(label, [0, 0])
            b[1] += 1
            b[0] += bool(r.get("found"))
    fp = [x for r in rows if not r.get("vaf") for x in (r.get("false_positives") or [])]
    ign = [r for r in rows if r.get("expected") == "ignore"]
    by_gene = {}
    for r in rows:
        if r.get("expected") == "report" and r["realized_share"] >= 0.15:
            b = by_gene.setdefault(f"{r['gene']} {r['spec']}", [0, 0])
            b[1] += 1
            b[0] += bool(r.get("found"))
    (out / "chip_spike_summary.json").write_text(json.dumps({
        "detected_by_realized_share": {k: f"{a}/{n}" for k, (a, n) in by.items()},
        "detected_at_15pct_or_more_by_driver": {k: f"{a}/{n}" for k, (a, n) in by_gene.items()},
        "rule_excluded_changes_not_reported": f"{sum(1 for r in ign if not r['found'])}/{len(ign)}",
        "false_positives": len(fp)}, indent=1))
    print("detected by realized share: " + ", ".join(f"{k}: {a}/{n}" for k, (a, n) in sorted(by.items())) + f"; false positives in the unmodified genome: {len(fp)}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("repeats")
    r.add_argument("--ref", required=True, help="the NYGC GRCh38 FASTA that decodes the public CRAMs")
    r.add_argument("--out", required=True)
    r.add_argument("--eh-ref", default="", help="the Ensembl-named GRCh38 FASTA ExpansionHunter reads flanks from (default: reference/genome/GRCh38.fa)")
    r.add_argument("--trios", type=int, default=12)
    r.add_argument("--families", default="", help="comma-separated child sample IDs to use instead of an even spread")
    r.add_argument("--workers", type=int, default=8)
    m = sub.add_parser("mito")
    m.add_argument("--ref", required=True)
    m.add_argument("--out", required=True)
    m.add_argument("--trios", type=int, default=24)
    m.add_argument("--shard", default="0/1", help="K/N: this process fetches trios K, K+N, ... (the cache is shared, so shards can run side by side)")
    c = sub.add_parser("chip")
    c.add_argument("--ref", required=True)
    c.add_argument("--out", required=True)
    c.add_argument("--sample", default="NA12878")
    c.add_argument("--vafs", default="0.05,0.08,0.12,0.16,0.20,0.25")
    c.add_argument("--seeds", default="7,11,13", help="random seeds: each share is spiked once per seed, so the realized share varies as it would in real reads")
    c.add_argument("--spikes", default=DEFAULT_SPIKES)
    c.add_argument("--eh-ref", default="")
    c.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    return {"repeats": run_repeats, "mito": run_mito, "chip": run_chip}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
