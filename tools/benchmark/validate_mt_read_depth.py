# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""How far the mitochondrial read scan can be trusted as depth falls (D24, 2026-11-24).

The scan (`core/mito_reads.py`: mutserve, HaploGrep 3 and Haplocheck on the reads of the mitochondrial contig) was checked against a whole-genome consensus at 7,631 to
22,918 times depth (D17b: 43 of 43 agree), and its 100-times line (`MIN_DEPTH_FOR_CALLS`) was chosen by arithmetic ("one read is 1% at 100 times"), not measured. This tool
copies the reads of a public sample's chrM slice at a chosen fraction (each read name kept or dropped by a stable hash, so a pair stays together), runs the engine's own scan
on the copy, and compares each result with the same sample's scan at full depth.

    python -m tools.benchmark.validate_mt_read_depth run --bams DIR --out RUNS_DIR --samples S1 S2 ... [--tools-root DIR]
    python -m tools.benchmark.validate_mt_read_depth summarize --runs RUNS_DIR --out DIR --date D

WHAT IT MEASURES, AND WHAT IT DOES NOT. Agreement with the scan of the same reads at full depth, not accuracy: the full-depth scan is itself a call. The question is where the
answer starts to move when there are fewer reads, which is what a depth line is for. Public 1000 Genomes samples only; the slices stay outside the repository.
"""
from __future__ import annotations

import argparse
import json
import math
import re
import statistics
import sys
import tempfile
import time
import zlib
from pathlib import Path

DEPTHS = (5000, 2000, 1000, 500, 200, 100, 50, 20, 10)
SEEDS = {5000: 1, 2000: 1, 1000: 1, 500: 1, 200: 3, 100: 3, 50: 3, 20: 3, 10: 3}
HOMOPLASMIC = 0.95                                   # mutserve's own line between a homoplasmic and a heteroplasmic call (core.mito_reads)
LEVEL_BINS = ((0.01, 0.02), (0.02, 0.05), (0.05, 0.10), (0.10, 0.50), (0.50, HOMOPLASMIC))
OUTPUT_NAMES = ("MT-READ-DEPTH.json", "MT-READ-DEPTH.md")


# ── running the scan on downsampled copies ─────────────────────────────────────────────────────────────────────

def keep(read_name: str, seed: int, fraction: float) -> bool:
    """Whether a read name is kept: a stable hash of the seed and the name, so both reads of a pair stay or go together and a rerun gives the same copy."""
    return zlib.crc32(f"{seed}:{read_name}".encode()) / 2**32 < fraction


def downsample(src: Path, dst: Path, fraction: float, seed: int) -> int:
    """Write the reads of `src` that `keep` selects into `dst` (BAM, indexed); returns how many."""
    import pysam
    pysam.set_verbosity(0)
    kept = 0
    with pysam.AlignmentFile(str(src), "rb") as fin, pysam.AlignmentFile(str(dst), "wb", template=fin) as fout:
        for read in fin.fetch(until_eof=True):
            if keep(str(read.query_name), seed, fraction):
                fout.write(read)
                kept += 1
    pysam.index(str(dst))
    return kept


def plan(full_depth: float) -> list[tuple]:
    """(target depth or "full", seed, fraction of reads) for each scan of one sample: full depth, then each target below it, one seed at 500 times and above and three below."""
    return [("full", 0, 1.0)] + [(d, s, min(1.0, d / full_depth)) for d in DEPTHS if d < full_depth for s in range(SEEDS[d])]


def scan_record(sample: str, target, seed: int, fraction: float, reads: int, scan, seconds: float) -> dict:
    return {"sample": sample, "target_depth": target, "seed": seed, "fraction": round(fraction, 6), "reads_kept": reads, "status": scan.status, "reason": scan.reason,
            "mean_depth": scan.mean_depth, "haplogroup": scan.haplogroup, "quality": scan.haplogroup_quality, "contamination": scan.contamination,
            "contamination_level": scan.contamination_level, "seconds": round(seconds, 1),
            "variants": [{"name": v.name, "level": v.level, "depth": v.depth, "homoplasmic": v.homoplasmic} for v in scan.variants]}


def run_sample(sample: str, bams: Path, out_dir: Path, tools_root: Path | None, scan_fn=None, depth_fn=None, work_root: Path | None = None) -> int:
    """Scan one sample at full depth and at each planned depth, appending one JSON line per scan to `out_dir/SAMPLE.jsonl`; a scan already in the file is not repeated."""
    from core import mito_reads as M
    scan_fn = scan_fn or (lambda bam, work: M.call_mito(str(bam), work, tools_root=tools_root, threads=2))
    src = bams / f"{sample}.chrM.bam"
    full = (depth_fn or M.mean_depth)(src)
    out_dir.mkdir(parents=True, exist_ok=True)
    out = out_dir / f"{sample}.jsonl"
    done = {(r["target_depth"], r["seed"]) for r in map(json.loads, out.read_text().splitlines())} if out.exists() else set()
    n = 0
    for target, seed, fraction in plan(full):
        if (target, seed) in done:
            continue
        t0 = time.time()
        with tempfile.TemporaryDirectory(dir=work_root, prefix=f"{sample}-") as tmp:
            work = Path(tmp)
            if target == "full":
                bam, reads = src, -1
            else:
                bam = work / "downsampled.bam"
                reads = downsample(src, bam, fraction, seed)
            scan = scan_fn(bam, work / "scan")
        with open(out, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(scan_record(sample, target, seed, fraction, reads, scan, time.time() - t0)) + "\n")
        n += 1
    return n


# ── comparing each scan with the same sample's full-depth scan ────────────────────────────────────────────────────

def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    if n == 0:
        return (0.0, 1.0)
    p = k / n
    d = 1 + z * z / n
    center = (p + z * z / (2 * n)) / d
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, center - half), min(1.0, center + half))


def share(k: int, n: int) -> dict:
    lo, hi = wilson(k, n)
    return {"k": k, "n": n, "rate": round(k / n, 4) if n else None, "low": round(lo, 4), "high": round(hi, 4)}


def top_level(haplogroup: str | None) -> str:
    """The macro-lineage letters of a haplogroup name: 'T2a1b1a1b' -> 'T', 'L2b1a3' -> 'L', 'A2+(64)+@153' -> 'A', None -> ''."""
    m = re.match(r"[A-Z]+", haplogroup or "")
    return m.group(0)[:1] if m else ""


def _pct(values: list[float], q: float) -> float | None:
    if not values:
        return None
    s = sorted(values)
    return round(s[min(len(s) - 1, int(q * (len(s) - 1) + 0.5))], 4)


def compare(full: dict, scan: dict) -> dict:
    """One scan against the full-depth scan of the same sample: the haplogroup, the variants called, and the levels."""
    truth = {v["name"]: v["level"] for v in full["variants"]}
    got = {v["name"]: v["level"] for v in scan["variants"]}
    return {"called": scan["status"] == "called",
            "same_haplogroup": scan["status"] == "called" and scan["haplogroup"] == full["haplogroup"],
            "same_lineage": scan["status"] == "called" and top_level(scan["haplogroup"]) == top_level(full["haplogroup"]) != "",
            "same_contamination": scan["status"] == "called" and scan["contamination"] == full["contamination"],
            "contamination_not_determined": scan["status"] == "called" and (scan["contamination"] or "ND") == "ND",
            "homoplasmic_truth": [n for n, lv in truth.items() if lv >= HOMOPLASMIC],
            "heteroplasmic_truth": {n: lv for n, lv in truth.items() if lv < HOMOPLASMIC},
            "found": {n: got[n] for n in truth if n in got},
            "spurious": {n: lv for n, lv in got.items() if n not in truth}}


def summarize(runs: list[dict]) -> dict:
    """The agreement of each depth's scans with the full-depth scan of the same sample, pooled over samples and seeds."""
    by_sample: dict[str, list[dict]] = {}
    for r in runs:
        by_sample.setdefault(r["sample"], []).append(r)
    fulls = {s: next(r for r in rs if r["target_depth"] == "full") for s, rs in by_sample.items() if any(r["target_depth"] == "full" for r in rs)}
    rows = []
    for depth in sorted({r["target_depth"] for r in runs if r["target_depth"] != "full"}, reverse=True):
        scans = [(s, r) for s, rs in by_sample.items() if s in fulls for r in rs if r["target_depth"] == depth]
        cmp_ = [(s, r, compare(fulls[s], r)) for s, r in scans]
        n = len(cmp_)
        homo_k = homo_n = 0
        bins = {f"{lo:.2f}-{hi:.2f}": [0, 0] for lo, hi in LEVEL_BINS}
        err: list[float] = []
        spurious = []
        for _s, _r, c in cmp_:
            homo_n += len(c["homoplasmic_truth"])
            homo_k += sum(1 for name in c["homoplasmic_truth"] if name in c["found"])
            for name, lv in c["heteroplasmic_truth"].items():
                for lo, hi in LEVEL_BINS:
                    if lo <= lv < hi:
                        bins[f"{lo:.2f}-{hi:.2f}"][1] += 1
                        bins[f"{lo:.2f}-{hi:.2f}"][0] += int(name in c["found"])
            err += [abs(c["found"][name] - lv) for name, lv in {**c["heteroplasmic_truth"]}.items() if name in c["found"]]
            spurious.append(c["spurious"])
        rows.append({
            "target_depth": depth, "scans": n, "samples": len({s for s, _r, _c in cmp_}),
            "median_scan_depth": round(statistics.median([r["mean_depth"] for _s, r, _c in cmp_ if r["mean_depth"] is not None]), 0) if any(r["mean_depth"] is not None for _s, r, _c in cmp_) else None,
            "not_assessed": sum(1 for _s, _r, c in cmp_ if not c["called"]),
            "same_haplogroup": share(sum(c["same_haplogroup"] for _s, _r, c in cmp_), n),
            "same_lineage": share(sum(c["same_lineage"] for _s, _r, c in cmp_), n),
            "same_contamination_status": share(sum(c["same_contamination"] for _s, _r, c in cmp_), n),
            "contamination_not_determined": share(sum(c["contamination_not_determined"] for _s, _r, c in cmp_), n),
            "homoplasmic_recall": share(homo_k, homo_n),
            "heteroplasmic_recall_by_full_depth_level": {k: share(v[0], v[1]) for k, v in bins.items()},
            "level_error_median": _pct(err, 0.5), "level_error_p95": _pct(err, 0.95),
            "spurious_variants_per_scan": round(sum(len(s) for s in spurious) / n, 2) if n else None,
            "scans_with_a_spurious_variant_at_5_percent_or_more": share(sum(1 for s in spurious if any(lv >= 0.05 for lv in s.values())), n),
        })
    full_rows = [{"sample": s, "haplogroup": f["haplogroup"], "mean_depth": f["mean_depth"], "variants": len(f["variants"]),
                  "heteroplasmic": sum(1 for v in f["variants"] if v["level"] < HOMOPLASMIC)} for s, f in sorted(fulls.items())]
    return {"samples": full_rows, "rows": rows, "depths": [r["target_depth"] for r in rows], "detection_floor": 0.01, "engine_line": 100,
            "always_missed_at_100_and_200": always_missed(runs), "seen_only_below_full_depth": only_at_lower_depth(runs)}


def only_at_lower_depth(runs: list[dict], depths=(5000, 2000, 1000, 500, 200, 100), min_level: float = 0.05) -> list[dict]:
    """Variants a downsampled scan lists at `min_level` or more that the same sample's full-depth scan did not: for each (sample, variant), the depths and the levels it was seen at."""
    fulls = {r["sample"]: {v["name"] for v in r["variants"]} for r in runs if r["target_depth"] == "full"}
    seen: dict[tuple[str, str], dict] = {}
    for r in runs:
        if r["target_depth"] in depths and r["sample"] in fulls:
            for v in r["variants"]:
                if v["name"] not in fulls[r["sample"]] and v["level"] >= min_level:
                    e = seen.setdefault((r["sample"], v["name"]), {"sample": r["sample"], "variant": v["name"], "scans": 0, "levels": []})
                    e["scans"] += 1
                    e["levels"].append(round(v["level"], 3))
    return sorted(seen.values(), key=lambda e: (-e["scans"], e["sample"], e["variant"]))


def always_missed(runs: list[dict], depths=(200, 100), min_level: float = 0.10) -> list[dict]:
    """Variants the full-depth scan lists at `min_level` or more that were missed in EVERY scan at each of `depths`: a position the scan cannot see, whatever the depth in this range."""
    fulls = {r["sample"]: r for r in runs if r["target_depth"] == "full"}
    out = []
    for sample, full in sorted(fulls.items()):
        scans = [r for r in runs if r["sample"] == sample and r["target_depth"] in depths]
        for v in full["variants"]:
            if v["level"] >= min_level and v["level"] < HOMOPLASMIC and scans and all(v["name"] not in {x["name"] for x in r["variants"]} for r in scans):
                out.append({"sample": sample, "variant": v["name"], "level_at_full_depth": round(v["level"], 3), "scans_missed": len(scans)})
    return out


def _cell(r: dict | None) -> str:
    if not r or not r["n"]:
        return "n/a"
    return f"{r['k']}/{r['n']} ({100 * r['rate']:.0f}%)"


def render_markdown(b: dict, date: str = "") -> str:
    lines = ["# The mitochondrial read scan as depth falls", "",
             f"{('Measured ' + date + '. ') if date else ''}The reads of the mitochondrial contig of {len(b['samples'])} public 1000 Genomes samples were kept at a chosen fraction (a stable hash of the read name, so a pair "
             "stays together) and scanned by the program's own scan, then compared with the same sample's scan at full depth. This is agreement with the full-depth scan, not accuracy: that "
             "scan is itself a call. The program's own line for \"low depth\" is "
             f"{b['engine_line']} times; the detection floor is {b['detection_floor']:.0%}.", "",
             "## The samples at full depth", "", "| Sample | Haplogroup | Mean depth | Variants | Heteroplasmic |", "|---|---|---|---|---|"]
    lines += [f"| {s['sample']} | {s['haplogroup']} | {s['mean_depth']:,.0f} | {s['variants']} | {s['heteroplasmic']} |" for s in b["samples"]]
    lines += ["", "## Agreement by target depth", "",
              "| Target depth | Scans | Same haplogroup | Same macro-lineage | Same contamination status | Contamination check not determined | Homoplasmic recall | Level error, median and 95th percentile | Spurious variants per scan | Scans with a spurious variant at 5% or more |",
              "|---|---|---|---|---|---|---|---|---|---|"]
    for r in b["rows"]:
        err = "n/a" if r["level_error_median"] is None else f"{r['level_error_median']:.3f} and {r['level_error_p95']:.3f}"
        lines.append(f"| {r['target_depth']:,} | {r['scans']} | {_cell(r['same_haplogroup'])} | {_cell(r['same_lineage'])} | {_cell(r['same_contamination_status'])} | "
                     f"{_cell(r['contamination_not_determined'])} | {_cell(r['homoplasmic_recall'])} | {err} | {r['spurious_variants_per_scan']} | {_cell(r['scans_with_a_spurious_variant_at_5_percent_or_more'])} |")
    bins = list(b["rows"][0]["heteroplasmic_recall_by_full_depth_level"]) if b["rows"] else []
    lines += ["", "## Heteroplasmy: how many of the variants the full-depth scan called at each level are called again", "",
              "| Target depth | " + " | ".join(f"level {k}" for k in bins) + " |", "|---|" + "---|" * len(bins)]
    for r in b["rows"]:
        lines.append(f"| {r['target_depth']:,} | " + " | ".join(_cell(r["heteroplasmic_recall_by_full_depth_level"][k]) for k in bins) + " |")
    miss, extra = b.get("always_missed_at_100_and_200", []), b.get("seen_only_below_full_depth", [])
    lines += ["", "## Two things the totals hide", "",
              "- **Variants of 10% or more at full depth that every scan at 200 and 100 times missed** (a position the scan cannot see in this range, not a matter of chance): "
              + ("; ".join(f"{m['variant']} in {m['sample']} ({m['level_at_full_depth']:.0%}, missed in {m['scans_missed']} of {m['scans_missed']} scans)" for m in miss) if miss else "none") + ".",
              "- **Variants of 5% or more that downsampled scans list and the full-depth scan does not** (a full-depth miss, or noise): "
              + ("; ".join(f"{e['variant']} in {e['sample']} (in {e['scans']} scan{'s' if e['scans'] != 1 else ''}, levels {min(e['levels']):.0%} to {max(e['levels']):.0%})" for e in extra) if extra else "none") + "."]
    lines += ["", "## How to read this", "",
              "- The samples are few (a handful of people from different lineages) and the full-depth scan is the reference, so a rate here says how stable the scan is when reads are removed, not how right it is.",
              "- A variant is \"called again\" when the scan lists the same position and change, at any level. The level error is for the heteroplasmic variants that are called again.",
              "- \"Spurious\" means a variant the scan lists at this depth that the full-depth scan did not list: a false call that fewer reads made possible, or a real one the full-depth scan missed.", ""]
    return "\n".join(lines)


def load_runs(runs_dir: Path) -> list[dict]:
    out = []
    for f in sorted(runs_dir.glob("*.jsonl")):
        out += [json.loads(line) for line in f.read_text(encoding="utf-8").splitlines() if line.strip()]
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("run")
    a.add_argument("--bams", type=Path, required=True, help="a folder with SAMPLE.chrM.bam (and .bai) for each sample")
    a.add_argument("--out", type=Path, required=True, help="the folder the SAMPLE.jsonl files are written to")
    a.add_argument("--samples", nargs="+", required=True)
    a.add_argument("--tools-root", type=Path, default=None)
    b = sub.add_parser("summarize")
    b.add_argument("--runs", type=Path, required=True)
    b.add_argument("--out", type=Path, required=True)
    b.add_argument("--date", default="")
    args = ap.parse_args(argv)
    if args.cmd == "run":
        for s in args.samples:
            print(s, run_sample(s, args.bams, args.out, args.tools_root), "scans run")
        return 0
    report = summarize(load_runs(args.runs))
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / OUTPUT_NAMES[0]).write_text(json.dumps({"date": args.date, **report}, indent=1) + "\n", encoding="utf-8")
    (args.out / OUTPUT_NAMES[1]).write_text(render_markdown(report, args.date), encoding="utf-8")
    print(f"wrote {OUTPUT_NAMES[0]} and {OUTPUT_NAMES[1]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())


from core import release_notice as _rn  # noqa: E402  (public release: every Markdown page carries the notice)
_render_markdown_body = render_markdown


def render_markdown(*args, **kwargs) -> str:  # noqa: F811
    return _rn.apply("docs/evidence/page.md", _render_markdown_body(*args, **kwargs))
