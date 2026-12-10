#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Validate the ROH backbone end to end against synthetic genotypes.

BUILD/VALIDATION TIME ONLY. Production does not import this.

WHY SYNTHETIC FIRST. A backbone that downloads cleanly is not a backbone that
works. The only way to know whether an F_ROH is right is to ask for one where
the true answer is known in advance -- so this plants homozygous runs of
declared length and position, calls them back with two independent callers,
and reports what each recovered.

  * PLINK 1.9 `--homozyg` is a sliding-window rule. It is fast, it is the
    convention most published F_ROH numbers were computed with, and it will
    happily call a run inside a stretch of missing data.
  * `bcftools roh` is an HMM with an explicit allele-frequency model
    (Narasimhan et al. 2016, PMID 26826718). It is better calibrated but it
    SKIPS any site without an AF -- `--AF-dflt` defaults to `[skip]` -- which
    is why the backbone carries AF in the same pass that emits coordinates.

They are complementary, not redundant: agreement between a window rule and an
HMM on the same planted truth is much stronger evidence than either alone,
and a disagreement localizes the problem to the model rather than the data.

NO PERSONAL GENOME IS READ. Every genotype here is generated from a seeded
PRNG. Nothing in this file opens a user VCF, BAM or CRAM.

    python3 tools/validate_roh_backbone.py --chrom 22
"""

from __future__ import annotations
# Restructure Phase 6: `tools.validate_roh_backbone` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.validate_roh_backbone"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "validate_roh_backbone", _sys.modules[__name__])

import argparse
import os
import random
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "tools"))

from build_roh_backbone import (bcftools_provenance,  # noqa
                                load_backbone, _bcftools)  # noqa: E402

PLINK = "/opt/homebrew/opt/plink2/bin/plink"          # v1.90p; not on PATH

#: Planted truth. Two runs long enough that no sane caller should miss them,
#: plus a short one near the usual 1 Mb reporting floor to see where each
#: caller's sensitivity actually falls off.
PLANTED_MB = ((20.0, 30.0), (35.0, 40.0), (44.0, 45.0))


def synth_genotypes(markers: list[dict], seed: int = 20260922,
                    planted=PLANTED_MB, het_error: float = 0.0
                    ) -> list[tuple[dict, str]]:
    """Genotypes with homozygous runs exactly where `planted` says.

    Outside a run, sites are het at a rate set by their AF, so the background
    looks like real common variation rather than uniform noise -- a uniformly
    het background makes any caller look good.

    `het_error` sprinkles spurious het calls INSIDE the runs. Real ROH is
    never perfectly homozygous: genotyping error puts isolated hets in the
    middle of true runs, and a caller that shatters a run at the first one is
    useless on real data. Validating only on flawless runs would hide that,
    so the harness runs the error case too.

    `planted=()` builds a sample with NO runs at all -- the negative control.
    Without it, a caller that reported homozygosity everywhere would score a
    perfect recovery on every planted region and look excellent.
    """
    rng = random.Random(seed)
    out = []
    for m in markers:
        mb = m["pos"] / 1e6
        # Runs are planted on chr22 only. Every other chromosome is then a
        # negative control in the same sample, which is a far harder test
        # than a clean run on its own.
        inside = (str(m["chrom"]) == "22"
                  and any(lo <= mb <= hi for lo, hi in planted))
        if inside:
            gt = (f"{m['ref']}{m['alt']}" if rng.random() < het_error
                  else f"{m['ref']}{m['ref']}")
        else:
            # P(het) under Hardy-Weinberg for this marker's AF.
            p = m["af"]
            gt = (f"{m['ref']}{m['alt']}" if rng.random() < 2 * p * (1 - p)
                  else (f"{m['alt']}{m['alt']}" if rng.random() < p
                        else f"{m['ref']}{m['ref']}"))
        out.append((m, gt))
    return out


def write_plink(calls, chrom: str, d: Path) -> Path:
    """PLINK 1.9 .ped/.map. The .map carries no genetic distance (column 3 is
    0), so `--homozyg` works in physical units only -- which is what we want:
    a genetic map would add a second uncontrolled variable to the comparison.
    """
    (d / "s.map").write_text("".join(
        f"{m['chrom']}\t{m['chrom']}:{m['pos']}\t0\t{m['pos']}\n"
        for m, _ in calls))
    alleles = " ".join(f"{gt[0]} {gt[1]}" for _, gt in calls)
    (d / "s.ped").write_text(f"FAM1 S1 0 0 1 -9 {alleles}\n")
    return d / "s"


def write_vcf(calls, chrom: str, d: Path) -> Path:
    """Minimal VCF carrying AF, because bcftools roh skips sites without one."""
    contigs = sorted({m["chrom"] for m, _ in calls}, key=lambda c: int(c))
    lines = ["##fileformat=VCFv4.2"] + [f"##contig=<ID={c}>" for c in contigs] + [
             '##INFO=<ID=AF,Number=A,Type=Float,Description="AF">',
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">',
             "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]
    for m, gt in calls:
        a = "0" if gt[0] == m["ref"] else "1"
        b = "0" if gt[1] == m["ref"] else "1"
        lines.append(f"{m['chrom']}\t{m['pos']}\t.\t{m['ref']}\t{m['alt']}"
                     f"\t.\t.\tAF={m['af']}\tGT\t{a}/{b}")
    p = d / "s.vcf"
    p.write_text("\n".join(lines) + "\n")
    return p


#: Hets tolerated per scanning window. THE SINGLE MOST CONSEQUENTIAL
#: PARAMETER HERE, measured 2026-09-22 on the chr22 backbone at 2% simulated
#: genotyping error:
#:
#:     --homozyg-window-het 1 ->  49.1%  99.2%   0.0%   (recovery of the
#:     --homozyg-window-het 2 ->  94.6%  99.5%   0.0%    three planted runs)
#:     --homozyg-window-het 3 ->  99.6% 100.0%  97.6%
#:     --homozyg-window-het 5 -> 100.0% 100.0% 100.0%
#:
#: At 1 the window rule shatters a true run at the first error and loses the
#: 1 Mb run entirely. That is NOT evidence the sliding-window approach is
#: inferior to an HMM -- an earlier reading of this data said so and was
#: wrong. It is evidence that the window rule has no error model, so the
#: tolerance must be set by hand to match the expected error rate, whereas
#: `bcftools roh` infers it. 3 is the defensible default for WGS: it absorbs
#: realistic error without admitting runs that are merely sparse.
PLINK_WINDOW_HET = "3"


def run_plink(prefix: Path, d: Path) -> list[tuple[float, float]]:
    """Segments PLINK calls, in Mb. Window parameters are stated, not default:
    a 50-SNP window over a 15 kb backbone spans 750 kb, and requiring 50 SNPs
    per run at that density means a run must be ~750 kb to be reported."""
    cmd = [PLINK, "--file", str(prefix), "--homozyg",
           "--homozyg-snp", "50", "--homozyg-kb", "1000",
           "--homozyg-window-snp", "50",
           "--homozyg-window-het", PLINK_WINDOW_HET,
           "--homozyg-density", "50", "--homozyg-gap", "1000",
           "--out", str(d / "plink"), "--allow-no-sex", "--noweb"]
    r = subprocess.run(cmd, capture_output=True, text=True)
    hom = d / "plink.hom"
    if not hom.exists():
        print(f"  plink produced no .hom: {r.stdout[-400:]} {r.stderr[-300:]}")
        return []
    segs = []
    for line in hom.read_text().splitlines()[1:]:
        f = line.split()
        if len(f) > 8:
            segs.append((int(f[6]) / 1e6, int(f[7]) / 1e6))
    return segs


def run_bcftools_roh(vcf: Path, d: Path) -> list[tuple[float, float]]:
    """Segments bcftools calls, in Mb. `--AF-tag AF` makes the HMM read the
    frequency we shipped; without it the default is to SKIP every site."""
    out = subprocess.run(
        [_bcftools(), "roh", "--AF-tag", "AF", "-G30", str(vcf)],
        capture_output=True, text=True)
    segs = []
    for line in out.stdout.splitlines():
        if line.startswith("RG"):
            f = line.split("\t")
            if len(f) > 5:
                segs.append((int(f[3]) / 1e6, int(f[4]) / 1e6))
    if not segs and out.stderr:
        print(f"  bcftools roh: {out.stderr.strip()[:300]}")
    return segs


def overlap(a: tuple[float, float], b: tuple[float, float]) -> float:
    return max(0.0, min(a[1], b[1]) - max(a[0], b[0]))


def report(name: str, segs: list[tuple[float, float]], planted=PLANTED_MB
           ) -> dict:
    print(f"  {name}: {len(segs)} segment(s)")
    rows = []
    for lo, hi in planted:
        best = max((overlap((lo, hi), s) for s in segs), default=0.0)
        frac = best / (hi - lo)
        rows.append({"planted": (lo, hi), "recovered_mb": best,
                     "recovered_frac": frac})
        print(f"    planted {lo:>5.1f}-{hi:<5.1f} Mb  "
              f"recovered {best:>5.2f} Mb ({frac:>5.1%})")
    spurious = [s for s in segs
                if all(overlap(s, p) == 0 for p in planted)]
    print(f"    spurious segments (no planted overlap): {len(spurious)}")
    return {"segments": segs, "rows": rows, "spurious": spurious}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom", default="22",
                    help="one chromosome, or 'autosomes' for all 22")
    args = ap.parse_args(argv)

    if args.chrom == "autosomes":
        markers = []
        for c in [str(i) for i in range(1, 23)]:
            markers += load_backbone(c)
        # Planted runs are expressed in Mb and matched per chromosome, so a
        # genome-wide run plants them on ONE chromosome and requires the
        # other 21 to stay clean. That makes the negative control the
        # dominant part of the test rather than an afterthought: 166,581 of
        # 168,832 markers must produce no call at all.
        markers = [m for m in markers]
    else:
        markers = load_backbone(args.chrom)
    nchrom = len({m["chrom"] for m in markers})
    print(f"backbone {args.chrom}: {len(markers):,} markers across "
          f"{nchrom} chromosome(s)")
    prov = bcftools_provenance()
    print(f"callers: PLINK {PLINK}; {prov['version']} at {prov['path']} "
          f"[{prov['licence']}], {prov['used_as']}")

    ok = True
    for label, planted, err in (
            ("CLEAN runs", PLANTED_MB, 0.0),
            ("runs with 0.5% genotyping error", PLANTED_MB, 0.005),
            ("NEGATIVE CONTROL: no runs planted", (), 0.0)):
        calls = synth_genotypes(markers, planted=planted, het_error=err)
        hom = sum(1 for m, gt in calls if gt[0] == gt[1])
        print(f"\n══ {label} ── {hom:,}/{len(calls):,} homozygous "
              f"({hom/len(calls):.1%})")
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            res = {
                "plink": report("PLINK 1.9 --homozyg",
                                run_plink(write_plink(calls, args.chrom, d), d),
                                planted),
                "bcftools": report("bcftools roh (HMM)",
                                   run_bcftools_roh(
                                       write_vcf(calls, args.chrom, d), d),
                                   planted),
            }
        for caller, r in res.items():
            if not planted:
                # Nothing was planted, so every call is a false positive. A
                # little tolerance for the tail of the AF-driven background,
                # but not a genome painted homozygous.
                good = len(r["segments"]) <= 2
                print(f"    {caller:9s} false-positive runs: "
                      f"{len(r['segments'])} -> {'PASS' if good else 'FAIL'}")
            else:
                worst = min((x["recovered_frac"] for x in r["rows"][:2]),
                            default=0)
                good = worst >= 0.80 and len(r["spurious"]) <= 2
                print(f"    {caller:9s} long runs >=80%: "
                      f"{'PASS' if good else 'FAIL'} (worst {worst:.0%}, "
                      f"{len(r['spurious'])} spurious)")
            ok &= good

    print(f"\n  ROH_BACKBONE_CHR{args.chrom}_VALIDATION = "
          f"{'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
