# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run the program's PGx callers on PUBLIC 1000 Genomes genomes, from region slices of their DRAGEN gVCFs (lane E, T1, 2026-12-04).

    python3 -m tools.benchmark.public_truth_pgx --samples HG00111 NA12878 ... --cache DIR [--full-gvcf PATH]

PUBLIC DATA ONLY. For each sample the DRAGEN 3.7.6 hg38 gVCF on the 1000 Genomes open-data bucket is read REMOTELY through its tabix
index, and only the regions the PGx callers read are copied (`bcftools view -R --regions-overlap 1`, so a reference block that starts
before a region but covers a defining site is kept). Each region is a gene's span of defining sites, padded by `PAD` bases.

WHAT RUNS is the production path, unmodified: `core.genome_input.enrich_and_profile_vcf` builds the genotype frame,
`core.evidence.EvidenceReader` (set as the active reader) supplies reference blocks, then `pgx.core.analyze_pgx` and
`pgx.drug_phenotypes.call_all`. Each sample's result is written to `<cache>/pgx/<sample>.json` as soon as it is done; a sample whose
file exists is skipped, so a stopped run resumes where it stopped. The slices stay in the cache (a few hundred kilobytes each).

`--full-gvcf PATH` runs one local, whole gVCF the same way, to show that slicing changes no call (the test compares the two).
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DRAGEN = "https://1000genomes-dragen.s3.amazonaws.com/data/dragen-3.7.6/hg38-graph-based"
PAD = 20_000


def defining_sites() -> dict[str, list[tuple[str, int]]]:
    """Every position the PGx callers read, by gene, on GRCh38: the `pgx.core.GENES` rsIDs (through the engine's own GRCh38
    coordinate table), the DPYD alleles, and every CPIC defining position `pgx.drug_phenotypes` reads."""
    from pgx import core, dpyd
    from pgx import drug_phenotypes as D
    coords = {}
    with (ROOT / "data" / "rsid_grch38_coordinates.tsv").open(encoding="utf-8") as handle:
        for r in csv.DictReader(handle, delimiter="\t"):
            if r["pos_grch38"]:
                coords[r["rsid"]] = (r["chrom"], int(r["pos_grch38"]))
    sites: dict[str, set[tuple[str, int]]] = {}
    for gene, gene_def in core.GENES.items():
        for v in gene_def["variants"]:
            if v["rsid"] in coords:
                sites.setdefault(gene, set()).add(coords[v["rsid"]])
    for a in dpyd.DPYD_ALLELES.values():
        sites.setdefault("DPYD", set()).add((str(a.chrom), int(a.pos_grch38)))
    defs = D._defs()
    for gene in D.GENES:
        for allele in defs[gene]["alleles"].values():
            for s in allele.get("sites", []):
                sites.setdefault(gene, set()).add((D.CHROM[gene], int(s["position"])))
    frozen = json.loads((ROOT / "validation" / "public_truth" / "assembly_truth_definitions.json").read_text())["genes"]
    for gene, gd in frozen.items():              # every CPIC defining position of the frozen definitions, so a slice always covers an allele the program might read
        for allele in gd["alleles"].values():
            for site in allele.get("sites", []):
                sites.setdefault(gene, set()).add((str(gd["chrom"]), int(site["position"])))
    return {g: sorted(v) for g, v in sites.items()}


def regions(sites: dict[str, list[tuple[str, int]]] | None = None, pad: int = PAD) -> list[tuple[str, int, int]]:
    """One padded span per gene, `chr`-prefixed as the DRAGEN files name contigs, 1-based inclusive."""
    out = []
    for gene_sites in (sites or defining_sites()).values():
        chrom = gene_sites[0][0]
        lo, hi = min(p for _, p in gene_sites), max(p for _, p in gene_sites)
        out.append((f"chr{chrom}", max(1, lo - pad), hi + pad))
    return sorted(out)


def bed_gaps(bed: Path, sites: dict[str, list[tuple[str, int]]]) -> dict[str, list[tuple[str, int]]]:
    """Defining sites (chrom without prefix, 1-based) that no interval of the region bed (`chr`-prefixed, 0-based half-open) covers, by gene."""
    spans: dict[str, list[tuple[int, int]]] = {}
    for line in bed.read_text().splitlines():
        if line.strip():
            c, s, e = line.split("\t")[:3]
            spans.setdefault(c.removeprefix("chr"), []).append((int(s), int(e)))
    gaps: dict[str, list[tuple[str, int]]] = {}
    for gene, pts in sites.items():
        for chrom, pos in pts:
            if not any(s < pos <= e for s, e in spans.get(str(chrom).removeprefix("chr"), [])):
                gaps.setdefault(gene, []).append((chrom, pos))
    return gaps


def assert_bed_covers(bed: Path, sites: dict[str, list[tuple[str, int]]] | None = None, what: str = "GenomeLens") -> None:
    """Fail loudly, before anything is scored, when a slice region bed leaves out a position the tool's definitions read (a stale bed once hid DPYD, SLCO1B1 and CYP2C19 sites)."""
    gaps = bed_gaps(bed, sites if sites is not None else defining_sites())
    if gaps:
        raise SystemExit(f"{what}: the region bed {bed} leaves out defining sites, so slices cut with it would read those alleles as absent: "
                         + "; ".join(f"{g} {len(v)} (e.g. {v[0][0]}:{v[0][1]})" for g, v in sorted(gaps.items())))


def pharmcat_sites(positions_vcf: Path) -> dict[str, list[tuple[str, int]]]:
    out: list[tuple[str, int]] = []
    for line in positions_vcf.read_text().splitlines():
        if line and not line.startswith("#"):
            f = line.split("\t")
            out.append((f[0], int(f[1])))
    return {"PharmCAT": out}


def slice_gvcf(source: str, out: Path, bed: Path) -> Path:
    tmp = out.with_suffix(".part.gz")
    subprocess.run(["bcftools", "view", "-R", str(bed), "--regions-overlap", "1", "-Oz", "-o", str(tmp), source],
                   check=True, cwd=out.parent, capture_output=True)
    tmp.rename(out)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(out)], check=True)
    for stray in out.parent.glob("*.hard-filtered.gvcf.gz.tbi"):
        stray.unlink()                       # htslib's copy of the remote index
    return out


def slice_alignment(url: str, out: Path, bed: Path, reference: str) -> Path:
    """The reads of every bed region from a public CRAM (read remotely) into a local BAM, with the program's own slicer (`core.read_slices.extract_slice`). Guard: reads must exist."""
    from core.read_slices import extract_slice
    regs = [(c, int(s) + 1, int(e)) for c, s, e in (ln.split("\t")[:3] for ln in bed.read_text().splitlines())]
    counts = extract_slice(url, regs, out, naming="ucsc", reference=reference, workers=1, dedupe=True)
    if not out.exists() or not any(int(v) > 0 for v in counts.values() if isinstance(v, int | float)):
        raise SystemExit(f"no reads were copied from {url}: {counts}")
    return out


def run_program(gvcf: Path, alignment: Path | None = None, reference: str | None = None) -> dict:
    """The production PGx path on one gVCF (with `alignment`, a local BAM of the same genome, read phasing is on, as `--bam` does); returns every gene's call as plain data."""
    import pandas as pd
    if not alignment:
        return _run_program(gvcf, pd)
    from pgx import definition_calls as _dc
    _dc.set_alignment(str(alignment), reference)
    try:
        return _run_program(gvcf, pd)
    finally:
        _dc.set_alignment(None, None)


def _run_program(gvcf: Path, pd) -> dict:

    from core import evidence
    from core.genome_input import enrich_and_profile_vcf
    from pgx import core
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"]).set_index(pd.Index([], name="rsid"))
    snps_df, _ = enrich_and_profile_vcf(empty, str(gvcf), "grch38")
    snps_df.attrs["build"] = "grch38"
    from core import assay
    assay.stamp_from_path(snps_df, str(gvcf))      # production stamps the assay too (core/tier1.py); unstamped, every assay-gated path reads "unknown" and refuses (found by Lane B (2), 2026-12-06)
    reader = evidence.EvidenceReader(str(gvcf), assembly="grch38")
    evidence.set_active_reader(reader)
    try:
        pgx = core.analyze_pgx(snps_df)          # includes pgx.drug_phenotypes (ABCG2, CYP2B6, G6PD, NAT2) through the active reader
    finally:
        evidence.set_active_reader(None)
        reader.close()
    genes = {}
    for gene, r in pgx["per_gene"].items():
        genes[gene] = {k: r.get(k) for k in ("phenotype", "phenotype_code", "engine_phenotype", "activity_score", "cpic_diplotype", "cpic_result",
                                            "call_status", "callable_variants", "total_variants", "indeterminate", "untested_alleles", "phased_from_reads", "diplotype_basis")}
        genes[gene]["variant_calls"] = {v["rsid"]: {"star": v.get("star_allele"), "genotype": v.get("genotype"), "dosage": v.get("dosage"),
                                                    "called": v.get("called")} for v in r.get("variant_calls") or []}
    for gene, c in (pgx.get("drug_phenotypes") or {}).items():
        genes[gene] = {k: c.get(k) for k in ("phenotype", "phenotype_code", "diplotype", "n_positions", "n_positions_read", "alleles_excluded_unread",
                                            "alternatives", "reason")}
    return genes


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--samples", nargs="*", default=[])
    ap.add_argument("--cache", required=True, type=Path)
    ap.add_argument("--full-gvcf", type=Path)
    args = ap.parse_args(argv)
    out_dir = args.cache / "pgx"
    slices = args.cache / "slices"
    out_dir.mkdir(parents=True, exist_ok=True)
    slices.mkdir(parents=True, exist_ok=True)
    bed = args.cache / "pgx_regions.bed"
    bed.write_text("".join(f"{c}\t{s - 1}\t{e}\n" for c, s, e in regions()))
    assert_bed_covers(bed)
    if args.full_gvcf:
        name = args.full_gvcf.name.split(".")[0]
        (out_dir / f"{name}.full.json").write_text(json.dumps({"sample": name, "source": str(args.full_gvcf), "genes": run_program(args.full_gvcf)}, indent=1, default=str))
        part = slice_gvcf(str(args.full_gvcf), slices / f"{name}.local.pgx.gvcf.gz", bed)
        (out_dir / f"{name}.localslice.json").write_text(json.dumps({"sample": name, "source": str(part), "genes": run_program(part)}, indent=1, default=str))
        return 0
    for sample in args.samples:
        done = out_dir / f"{sample}.json"
        if done.exists():
            continue
        url = f"{DRAGEN}/{sample}/{sample}.hard-filtered.gvcf.gz"
        try:
            part = slices / f"{sample}.pgx.gvcf.gz"
            if not part.exists():
                slice_gvcf(url, part, bed)
            genes = run_program(part)
            done.write_text(json.dumps({"sample": sample, "source": url, "genes": genes}, indent=1, default=str))
            print(f"{sample}: done", flush=True)
        except subprocess.CalledProcessError as e:
            (out_dir / f"{sample}.error.txt").write_text(f"{url}\n{e.stderr.decode(errors='replace')[-2000:] if e.stderr else e}")
            print(f"{sample}: fetch failed", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
