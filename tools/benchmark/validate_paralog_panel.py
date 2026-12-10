# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Validate the pooled gene-and-paralog readers (core/gba_reads.py, core/hba_reads.py, core/pms2_reads.py on core/paralog_pooled.py) on PUBLIC genomes. 2026-11-28.

    python3 -m tools.benchmark.validate_paralog_panel --pair GBA1_GBAP1 --ref GRCh38.chr.ucsc.fa --index 1000G_2504_high_coverage.sequence.index --out DIR [--per-pop 2] [--hg002-url URL]

PUBLIC DATA ONLY. Each genome's NYGC 30x CRAM (BWA-MEM, GRCh38) is read remotely from the 1000 Genomes AWS mirror, at the windows the pair needs and nowhere else, with the product's slicer; the slice is deleted once
counted. No person's own genome is read here. `--ref` must carry the pair's chromosome under the CRAM's own contig name ("chr1", "chr7", "chr16"): the product's GRCh38 spells them "1", "7", "16", so give it a copy
with the names the CRAMs use (the file is only read to decode). Run it from a scratch folder: htslib writes the CRAM indexes into the working directory.

WHAT IT RECORDS (--out/paralog_panel_<pair>.json, to be copied to validation/):
  * per site: the pooled fraction across the panel's genomes that read as the modal copy-number state (median, quartiles, the share more than 0.2 from 0.5), so that a polymorphic site is visible;
  * per genome: the reader's call (status, the copy numbers and the depths they come from, the pooled baseline, tracts, shifted sites) and its words;
  * HG002 (public, GIAB), read from the DeepVariant case-study BWA-MEM alignment, set beside what GIAB's benchmarks say about the locus;
  * the limits: what the panel cannot show (no genome is known to carry a pathogenic structure, and no orthogonal copy-number truth exists for these genomes).
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import shutil
import statistics
import tempfile
import time
from pathlib import Path
from typing import Any

from core import gba_reads, hba_reads, pms2_reads
from core import paralog_pooled as P
from core.read_slices import extract_slice

S3 = "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data"
HG002_URL = "https://storage.googleapis.com/deepvariant/case-study-testdata/HG002.novaseq.pcr-free.35x.dedup.grch38_no_alt.bam"
V50Q = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/AshkenazimTrio/HG002_NA24385_son/v5.0q/ (md5 of every file checked against GIAB's checksum.md5)"
#: the interpreters of each pair (the words), and what GIAB's benchmarks say about HG002 at each locus
PAIRS: dict[str, dict[str, Any]] = {
    "GBA1_GBAP1": {"interpret": gba_reads.interpret, "truth": {
        "source": V50Q, "benchmark_region": "GBA1 13,909 of 13,909 bases and GBAP1 4,507 of 4,507 (small-variant and structural-variant sets)",
        "variants": "GBA1: 24 small variants, none inside an exon (19 heterozygous SNVs, 1 homozygous SNV, 2 heterozygous deletions, 2 heterozygous insertions); GBAP1: 3 small variants, all exonic SNVs; no structural variant in either",
        "reading": "GBA1 is a wild type with two copies of each locus: it can validate the NEGATIVE behavior and nothing about a carrier"}},
    "HBA2_HBA1": {"interpret": hba_reads.interpret, "truth": {
        "source": V50Q, "benchmark_region": "HBA2 1,890 of 1,890 bases and HBA1 868 of 868 (small-variant and structural-variant sets)",
        "variants": "HBA2: 6 homozygous SNVs (1 exonic); HBA1: none; no structural variant in either gene",
        "reading": "no structural variant in either gene is consistent with the usual four copies, but the benchmark does not state a copy number: HG002 validates the negative behavior only"}},
    "PMS2_PMS2CL": {"interpret": pms2_reads.interpret, "truth": {
        "source": V50Q + "; GIAB CMRG v1.00 (md5 checked)", "benchmark_region": "NONE: neither benchmark holds a single base of PMS2 or PMS2CL",
        "variants": "the truth VCF holds records in PMS2 but they lie outside the benchmark region and are not truth",
        "reading": "HG002 is read and reported but CANNOT be scored: no public benchmark covers PMS2"}},
}


def _sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _index_rows(index: Path) -> dict[str, list[tuple[str, str]]]:
    rows: dict[str, list[tuple[str, str]]] = {}
    for line in index.read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        rows.setdefault(f[10], []).append((f[9], "/".join(f[0].split("/")[-2:])))
    return rows


def _counts(url: str, ref: str | None, pair: P.PairConfig, work: Path) -> tuple[list[P.SiteCount], P.Depths | None, int, float]:
    t = time.time()
    out = work / "slice.bam"
    extract_slice(url, pair.regions(), out, naming="ucsc", reference=ref, workers=1)
    af = P._open(str(out), None)
    try:
        return P.count_sites(af, pair), P.read_depths(af, pair), out.stat().st_size, time.time() - t
    finally:
        af.close()


def _row(pop: str, sample: str, counts: list[P.SiteCount], depths: P.Depths | None, nbytes: int, secs: float, pair: P.PairConfig, interpret: Any) -> dict[str, Any]:
    call = interpret(P.call_pair(counts, depths, pair))
    p = call.pooled
    assert p is not None
    row: dict[str, Any] = {"sample": sample, "population": pop, "status": call.status, "reason": call.reason,
                           "gene_copies_estimate": p.gene_copies and round(p.gene_copies, 2), "paralog_copies_estimate": p.paralog_copies and round(p.paralog_copies, 2),
                           "total_copies_estimate": p.total_copies and round(p.total_copies, 2), "gene_cn": p.gene_cn, "paralog_cn": p.paralog_cn, "total_cn": p.total_cn,
                           "expected_fraction": p.expected_fraction, "baseline_fraction": p.baseline_fraction, "sites_used": p.sites_used, "tracts": [t.__dict__ for t in p.tracts],
                           "shifted_sites": list(p.shifted_sites), "statements": list(call.statements), "slice_bytes": nbytes, "seconds": round(secs, 1),
                           "depth": None if depths is None else {"gene_unique": depths.gene_unique and round(depths.gene_unique, 1), "paralog_unique": depths.paralog_unique and round(depths.paralog_unique, 1),
                                                                 "block_gene": depths.block_gene and round(depths.block_gene, 1), "block_paralog": depths.block_paralog and round(depths.block_paralog, 1),
                                                                 "controls": round(depths.control, 1)}}
    if hasattr(call, "l444p"):
        row["l444p"] = call.l444p
    return row


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--pair", required=True, choices=sorted(PAIRS))
    ap.add_argument("--ref", required=True)
    ap.add_argument("--index", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pops", default="", help="comma list of populations; default every population of the index")
    ap.add_argument("--per-pop", type=int, default=2)
    ap.add_argument("--hg002-url", default=HG002_URL)
    ap.add_argument("--no-hg002", action="store_true")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    pair = P.load_pair(a.pair)
    interpret = PAIRS[a.pair]["interpret"]
    rows = _index_rows(Path(a.index))
    pops = a.pops.split(",") if a.pops else sorted(rows)
    chosen = [(pop, s, f"{S3}/{p}") for pop in pops for s, p in sorted(rows[pop])[: a.per_pop]]
    work = Path(tempfile.mkdtemp(dir=str(out), prefix="work_"))
    per_sample: list[dict[str, Any]] = []
    all_counts: dict[str, list[P.SiteCount]] = {}
    try:
        for pop, sample, url in chosen:
            try:
                counts, depths, nbytes, secs = _counts(url, a.ref, pair, work)
            except (OSError, ValueError, RuntimeError) as exc:
                per_sample.append({"sample": sample, "population": pop, "status": "not_assessed", "reason": f"the CRAM could not be read ({type(exc).__name__})"})
                continue
            all_counts[sample] = counts
            per_sample.append(_row(pop, sample, counts, depths, nbytes, secs, pair, interpret))
            r = per_sample[-1]
            print(sample, pop, r["status"], r["gene_cn"], r["paralog_cn"], r["total_cn"], "TRACTS" if r["tracts"] else "", flush=True)
        hg002 = None
        if not a.no_hg002:
            counts, depths, nbytes, secs = _counts(a.hg002_url, None, pair, work)
            hg002 = _row("GIAB", "HG002", counts, depths, nbytes, secs, pair, interpret)
            hg002["truth"] = PAIRS[a.pair]["truth"]
            print("HG002", hg002["status"], hg002["gene_cn"], hg002["paralog_cn"], hg002["total_cn"], flush=True)
    finally:
        shutil.rmtree(work, ignore_errors=True)
    called = [s for s in per_sample if s["status"] == "called"]
    states = collections.Counter((s["gene_cn"], s["paralog_cn"]) for s in called)
    modal = states.most_common(1)[0][0] if states else None
    modal_names = {s["sample"] for s in called if (s["gene_cn"], s["paralog_cn"]) == modal}
    per_site = []
    for i, site in enumerate(pair.sites):
        fx = [c[i].fraction_x for n, c in all_counts.items() if n in modal_names and c[i].n >= P.MIN_SITE_READS and c[i].fraction_x is not None]
        if not fx:
            continue
        q = statistics.quantiles(fx, n=4) if len(fx) >= 4 else [min(fx), statistics.median(fx), max(fx)]
        per_site.append({"site_id": site.site_id, "gene_pos": site.gene_pos, "used_by_the_reader": site.stable, "genomes": len(fx), "median_fraction": round(statistics.median(fx), 3),
                         "q1": round(q[0], 3), "q3": round(q[2], 3), "share_beyond_0.2": round(sum(1 for v in fx if abs(v - 0.5) > 0.2) / len(fx), 3)})
    summary = {"genomes_read": len(per_sample), "called": len(called), "no_call": sum(1 for s in per_sample if s["status"] == "no_call"), "not_assessed": sum(1 for s in per_sample if s["status"] == "not_assessed"),
               "states_gene_paralog": {f"{k[0]}/{k[1]}": v for k, v in sorted(states.items(), key=lambda kv: -kv[1])}, "modal_state": None if modal is None else list(modal),
               "genomes_in_other_states": {s["sample"]: [s["gene_cn"], s["paralog_cn"]] for s in called if (s["gene_cn"], s["paralog_cn"]) != modal},
               "genomes_with_a_tract": sum(1 for s in called if s["tracts"]), "genomes_with_shifted_sites_outside_a_tract": sum(1 for s in called if s["shifted_sites"]),
               "bytes_received_as_slices": sum(s.get("slice_bytes", 0) for s in per_sample) + (hg002 or {}).get("slice_bytes", 0)}
    if a.pair == "GBA1_GBAP1":
        summary["l444p_supported"] = [s["sample"] for s in called if s.get("l444p", {}).get("status") == "supported_one_copy"]
    record = {"record": f"paralog_panel_{a.pair.lower()}", "date": "2026-11-28", "module": {"GBA1_GBAP1": "core/gba_reads.py", "HBA2_HBA1": "core/hba_reads.py", "PMS2_PMS2CL": "core/pms2_reads.py"}[a.pair] + " on core/paralog_pooled.py",
              "engine_constants": {k: getattr(P, k) for k in ("MIN_CONTROL_DEPTH", "MIN_LOCUS_DEPTH", "CN_TOLERANCE", "MIN_SITE_READS", "OVERDISPERSION", "MIN_SHIFT", "Z_SHIFT", "MIN_TRACT_SITES", "MIN_TRACT_GAP", "TRACT_Z",
                                                                  "MAX_BASELINE_GAP", "JOINT_CN_SIGMA", "JOINT_BASELINE_SIGMA", "JOINT_MARGIN", "JOINT_MAX_DEVIATION", "JOINT_STRONG_MARGIN", "JOINT_MAX_DEVIATION_STRONG")},
              "pair": {"key": pair.key, "sites_total": len(pair.sites), "sites_used": sum(s.stable for s in pair.sites), "gene_window": pair.gene_window, "paralog_window": pair.paralog_window,
                       "gene_unique": pair.gene_unique, "paralog_unique": pair.paralog_unique, "gene_block": pair.gene_block, "paralog_block": pair.paralog_block, "controls": pair.controls},
              "data": {"samples": f"the first {a.per_pop} genomes by name of each of {len(pops)} populations from the unrelated 2,504 of the NYGC 1000 Genomes 30x collection (BWA-MEM, GRCh38; AWS mirror)",
                       "index_sha256": _sha256(Path(a.index)), "hg002_alignment": a.hg002_url},
              "summary": summary, "per_sample": per_sample, "hg002": hg002, "per_site": per_site,
              "limits": ["No genome of the panel is known to carry a pathogenic structure, so the panel shows the reader's NEGATIVE behavior, its copy-number spread and whatever variation turns up, not its sensitivity.",
                         "No orthogonal copy-number truth exists for these genomes: a copy-number call is checked against the pooled fraction it must produce, not against a laboratory result.",
                         "HG002 is read beside GIAB's benchmarks as stated in its record; where no benchmark covers the locus it is reported, not scored.",
                         "Single-base differences only; indels that tell the loci apart, variants the two share and each gene's unique half (where it has one) are read only as stated in the module."]}
    (out / f"paralog_panel_{a.pair.lower()}.json").write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
