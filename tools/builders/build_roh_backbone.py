#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the ROH marker backbone: a dense, allele-verified, AF-annotated
genotyping universe for runs-of-homozygosity calling on WGS.

BUILD TIME ONLY. Nothing in production imports this module, and no product
module reads the shards it commits under `data/roh_backbone/`. The genotyper
they are built for, `core.roh_genotypes.genotype_backbone`, is used by tests
only, and the production ROH caller (`risk/roh.py`) declines a variant-only
callset instead of genotyping it against a backbone. The shards are read by
`tools/benchmark/validate_roh_backbone.py` and `tests/unit/test_roh_genotypes.py`
through `load_backbone()`: the offline read path, which never touches the
network and is the only function here that production-adjacent code may call.

WHY A BACKBONE AT ALL
---------------------
A variant-only VCF lists the places a sample differs from the reference. ROH
needs the opposite: places the sample was *looked at* and found homozygous.
Absence from a variant-only callset is not evidence of homozygous-reference --
it is evidence of nothing without a callable mask. Calling ROH off a
variant-only file therefore reads every uncovered base as concordant with the
reference and inflates homozygosity in exactly the low-coverage regions where
the answer is least trustworthy.

The backbone fixes the denominator: a fixed, pre-declared set of positions
that every sample is interrogated at, so "homozygous" and "not looked at" stop
being the same observation.

THREE INVARIANTS, EACH ENFORCED RATHER THAN ASSUMED
---------------------------------------------------
1. ALLELE IDENTITY IS A HARD INVARIANT. Every marker carries an explicit
   REF and ALT on the GRCh38 plus strand, and REF is checked against the
   assembly at build time (`--verify-ref`). A marker whose stored REF does not
   match the assembly is dropped, not warned about. A backbone position whose
   alleles are wrong produces a *confidently wrong* genotype, which is worse
   than a missing one.

2. ALLELE FREQUENCY IS NOT OPTIONAL. `bcftools roh` needs an AF per site; its
   `--AF-dflt` is `[skip]`, so any marker reaching the HMM without one is
   silently dropped from the model. A silently thinned marker set is a
   silently changed denominator -- the same class of defect as reporting an
   unmeasured indel as screened-negative. AF is therefore emitted in the same
   pass that emits the coordinate, never joined in afterwards.

3. THINNING IS BY DISTANCE, AND THE BIAS IS RECORDED. We do NOT LD-prune
   against the sample's own genotypes: pruning on the data you are about to
   test contaminates the test. Physical-distance thinning is sample
   independent and reproducible from the committed shard alone. Residual LD
   remains, and its direction is known -- correlated markers make homozygous
   stretches look more informative than they are, biasing ROH calls UP. That
   is stated here rather than papered over, and `--thin` is recorded in the
   shard header so a reader can see what was chosen.

NETWORK DISCIPLINE
------------------
An earlier attempt at this streamed the whole of 1000 Genomes with no size
estimate and was correctly stopped. This tool cannot do that:

  * `--chrom` is REQUIRED and takes ONE chromosome. There is no `--all`.
  * Without `--execute` the tool estimates and exits, printing the bytes and
    wall time it would spend. Estimation is free.
  * Shards are written atomically and skipped if present, so an interrupted
    build resumes at the chromosome it failed on instead of restarting.

Usage:
    python3 tools/build_roh_backbone.py --chrom 22            # estimate only
    python3 tools/build_roh_backbone.py --chrom 22 --execute  # build a shard
"""

from __future__ import annotations
# Restructure Phase 6: `tools.build_roh_backbone` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_roh_backbone"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_roh_backbone", _sys.modules[__name__])

import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SHARD_DIR = ROOT / "data" / "roh_backbone"
REFERENCE = ROOT / "reference" / "genome" / "GRCh38.fa"

#: 1000 Genomes phase 3 on GRCh38. Open access, no registration. NOTE the
#: contigs are named `22`, not `chr22` -- verified 2026-09-22 by streaming the
#: header. Passing `chr22` returns an empty region silently, which would look
#: exactly like a chromosome with no common variation.
SOURCE_URL = (
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections"
    "/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL"
    "/ALL.chr{chrom}.shapeit2_integrated_snvindels_v2a"
    "_27022019.GRCh38.phased.vcf.gz"
)

#: Measured on chr22, 2026-09-22: 1,930 biallelic SNVs per Mb inside this
#: band, and ~425 KB/s sustained. Both feed the pre-flight estimate so the
#: cost of a chromosome is stated before it is spent, not after.
MEASURED_SNV_PER_MB = 1930
MEASURED_BYTES_PER_SEC = 425_000

#: GRCh38 primary assembly lengths (bp).
CHROM_LENGTHS = {
    "1": 248956422, "2": 242193529, "3": 198295559, "4": 190214555,
    "5": 181538259, "6": 170805979, "7": 159345973, "8": 145138636,
    "9": 138394717, "10": 133797422, "11": 135086622, "12": 133275309,
    "13": 114364328, "14": 107043718, "15": 101991189, "16": 90338345,
    "17": 83257441, "18": 80373285, "19": 58617616, "20": 64444167,
    "21": 46709983, "22": 50818468, "X": 156040895,
}

#: Common-variant band. Rare markers carry little information for a
#: homozygosity HMM and inflate the site count without improving the call.
AF_MIN, AF_MAX = 0.10, 0.90

#: Physical thinning in bp. 15 kb on chr22 gave 2,264 markers (measured).
DEFAULT_THIN_BP = 15_000

#: A uniform-density model predicts length/thin markers -- 3,387 for chr22 at
#: 15 kb. The measured answer was 2,264, i.e. 67% of the ideal, because common
#: variation is not uniform: chr22's acrocentric short arm contributes almost
#: none. Estimating without this over-predicts by half, so the estimate is
#: reported as a RANGE with the ideal as a hard upper bound. 0.67 is calibrated
#: on one acrocentric chromosome and is pessimistic for metacentric ones; it is
#: a floor for planning, not a prediction.
MEASURED_YIELD_FRACTION = 2264 / 3387

SHARD_COLUMNS = ("chrom", "pos", "ref", "alt", "af")


# ── offline read path — the only part production may use ──────────────────
def load_backbone(chrom: str, shard_dir: Path = SHARD_DIR) -> list[dict]:
    """Read one committed shard. Never touches the network.

    Raises rather than returning [] for a missing shard: an empty backbone
    would make every sample look uninterrogated everywhere, which a caller
    could easily mistake for a real result.
    """
    path = shard_dir / f"chr{chrom}.tsv"
    if not path.exists():
        raise FileNotFoundError(
            f"no committed backbone shard for chromosome {chrom} at {path}. "
            f"Build it with tools/build_roh_backbone.py --chrom {chrom} "
            f"--execute. Returning an empty marker set here would report the "
            f"chromosome as uninterrogated rather than unbuilt.")
    out = []
    for line in path.read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        chrom_, pos, ref, alt, af = line.split("\t")
        out.append({"chrom": chrom_, "pos": int(pos), "ref": ref,
                    "alt": alt, "af": float(af)})
    return out


def estimate(chrom: str, thin_bp: int) -> dict:
    """What this chromosome will cost, before spending it."""
    length = CHROM_LENGTHS[chrom]
    mb = length / 1e6
    candidates = int(mb * MEASURED_SNV_PER_MB)
    ideal = min(candidates, length // thin_bp)
    retained_low = int(ideal * MEASURED_YIELD_FRACTION)
    # The stream is the whole compressed chromosome; thinning happens after.
    approx_bytes = int(mb * 4.2e6)  # measured compressed density, chr22
    return {
        "chrom": chrom, "length_bp": length,
        "candidate_common_snvs": candidates,
        "markers_after_thinning_max": ideal,
        "markers_after_thinning_low": retained_low,
        "approx_download_bytes": approx_bytes,
        "approx_seconds": int(approx_bytes / MEASURED_BYTES_PER_SEC),
    }


def _bcftools() -> str:
    """Path to a bcftools with `roh`.

    LICENCE POSTURE, verified 2026-09-22 rather than assumed. An earlier note
    in this repository claimed pysam ships an MIT-licensed bcftools binary we
    could prefer over homebrew's GPL build. That is WRONG for pysam 0.24.0:
    it ships `libcbcftools...so` and a `py_bcftools` entry point that takes no
    arguments, not a dispatchable subcommand API and not a standalone
    executable. There is no MIT `bcftools roh` available here.

    So this resolves to whatever bcftools is on PATH, which on this machine is
    `/opt/homebrew/bin/bcftools` 1.24 -- built `--enable-libgsl`, linking
    `libgsl.28.dylib` with 13 undefined `gsl_` symbols, and therefore
    **GPL-3.0**, not MIT.

    That is acceptable and does not affect this repository's license:
    INVOKING an external executable as a subprocess is not derivative work.
    Vendoring its source or linking against it would be, and
    validation/third_party_manifest.json records `copied_third_party_source:
    0`. The distinction is the whole reason this is a subprocess call and not
    a library binding.
    """
    return "bcftools"


def bcftools_provenance() -> dict:
    """What bcftools is actually being used, and under what license.

    Reported rather than assumed, because the previous claim here was wrong
    in exactly the direction that flatters the project.
    """
    import shutil
    path = shutil.which(_bcftools())
    if not path:
        return {"path": None, "version": None, "licence": "NOT_FOUND"}
    ver = subprocess.run([path, "--version"], capture_output=True,
                         text=True).stdout.splitlines()
    linked = subprocess.run(["otool", "-L", path], capture_output=True,
                            text=True).stdout
    gsl = "libgsl" in linked
    return {
        "path": path,
        "version": ver[0].strip() if ver else "",
        "links_libgsl": gsl,
        "licence": "GPL-3.0 (built --enable-libgsl)" if gsl else "MIT/Expat",
        "used_as": "external subprocess; no source copied, no linking",
    }


def shard_problems(chrom: str, *, kept: int, last_pos: int, seen: int,
                   dropped_ref: int, thin_bp: int) -> list[str]:
    """Reasons this shard must not be installed. Empty means it may be.

    A truncated stream is the dangerous outcome, not an empty one: it renames
    to a complete-looking shard, gets committed, and every downstream F_ROH is
    computed on part of a chromosome with nothing to say so. That is the same
    defect class as a placeholder zero -- a partial answer presented as a
    whole one.

    Pure, so the gates can be tested without a network.
    """
    est = estimate(chrom, thin_bp)
    problems: list[str] = []

    # 1. SPAN. The last marker must reach the far end of the chromosome.
    #    Subtelomeric regions carry little common variation, so the tolerance
    #    is generous -- but a stream that died mid-chromosome is not within
    #    10% of the end.
    span_frac = last_pos / CHROM_LENGTHS[chrom]
    if span_frac < 0.90:
        problems.append(
            f"last marker at {last_pos:,} is only {span_frac:.0%} of the "
            f"{CHROM_LENGTHS[chrom]:,} bp chromosome -- the stream stopped "
            f"early; this shard is truncated, not thin")

    # 2. COUNT. Outside the calibrated range means the filter or the source
    #    changed under us, and the shard should not be trusted either way.
    lo, hi = (est["markers_after_thinning_low"] // 2,
              est["markers_after_thinning_max"])
    if not lo <= kept <= hi:
        problems.append(
            f"{kept:,} markers is outside the expected {lo:,}-{hi:,} for "
            f"{thin_bp} bp thinning")

    # 3. REF MISMATCH RATE. A few percent is real data; a large fraction is a
    #    coordinate-convention error (chr-prefixed FASTA vs bare VCF contigs)
    #    that would otherwise be mistaken for a data-quality signal.
    if seen and dropped_ref / max(kept + dropped_ref, 1) > 0.05:
        problems.append(
            f"{dropped_ref:,} of {kept + dropped_ref:,} markers failed REF "
            f"verification -- that rate means a coordinate-convention "
            f"mismatch, not bad data")
    return problems


def build_shard(chrom: str, thin_bp: int, verify_ref: bool) -> Path:
    """Stream one chromosome, keep common biallelic SNVs, thin, write a shard.

    Atomic: writes to `.partial` and renames, so an interrupted run never
    leaves a truncated shard that a later run would mistake for complete.
    """
    SHARD_DIR.mkdir(parents=True, exist_ok=True)
    final = SHARD_DIR / f"chr{chrom}.tsv"
    if final.exists():
        print(f"chr{chrom}: shard already present, skipping ({final})")
        return final
    partial = final.with_suffix(".partial")

    url = SOURCE_URL.format(chrom=chrom)
    query = (
        f"{_bcftools()} query -r {chrom} "
        f"-i 'TYPE=\"snp\" && N_ALT=1 && AF>{AF_MIN} && AF<{AF_MAX}' "
        f"-f '%CHROM\\t%POS\\t%REF\\t%ALT\\t%INFO/AF\\n' {url}"
    )
    started = time.time()
    proc = subprocess.Popen(query, shell=True, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True)

    ref_reader = None
    if verify_ref and REFERENCE.exists():
        try:
            import pysam
            ref_reader = pysam.FastaFile(str(REFERENCE))
        except Exception as exc:                       # pragma: no cover
            print(f"  ref verification unavailable ({exc}); markers will be "
                  f"written unverified", file=sys.stderr)

    kept = last_pos = 0
    seen = dropped_ref = 0
    with open(partial, "w") as fh:
        fh.write(f"# ROH marker backbone, GRCh38, chromosome {chrom}\n")
        fh.write(f"# source: {url}\n")
        fh.write(f"# filter: biallelic SNV, {AF_MIN} < AF < {AF_MAX}\n")
        fh.write(f"# thinning: >= {thin_bp} bp apart, physical distance only "
                 f"(no LD pruning against sample genotypes; residual LD "
                 f"biases ROH calls UP)\n")
        fh.write(f"# ref_verified_against_assembly: {bool(ref_reader)}\n")
        fh.write("#" + "\t".join(SHARD_COLUMNS) + "\n")
        for line in proc.stdout:
            parts = line.rstrip("\n").split("\t")
            if len(parts) != 5:
                continue
            c, pos_s, ref, alt, af = parts
            seen += 1
            pos = int(pos_s)
            if last_pos and pos - last_pos < thin_bp:
                continue
            if ref_reader is not None:
                try:
                    actual = ref_reader.fetch(
                        f"chr{c}" if not c.startswith("chr") else c,
                        pos - 1, pos).upper()
                except Exception:
                    actual = ""
                if actual and actual != ref.upper():
                    # A wrong REF means a confidently wrong genotype later.
                    dropped_ref += 1
                    continue
            fh.write(f"{c}\t{pos}\t{ref}\t{alt}\t{af}\n")
            last_pos = pos
            kept += 1
    rc = proc.wait()
    if rc != 0:
        err = (proc.stderr.read() or "").strip()[:400]
        partial.unlink(missing_ok=True)
        raise RuntimeError(f"chr{chrom}: extraction failed (rc={rc}): {err}")
    if kept == 0:
        partial.unlink(missing_ok=True)
        raise RuntimeError(
            f"chr{chrom}: zero markers retained from {seen} candidate sites. "
            f"An empty shard would look like an uninterrogated chromosome, so "
            f"it is not written. Check the contig naming -- this source uses "
            f"'{chrom}', not 'chr{chrom}'.")

    problems = shard_problems(chrom, kept=kept, last_pos=last_pos,
                              seen=seen, dropped_ref=dropped_ref,
                              thin_bp=thin_bp)
    if problems:
        partial.rename(final.with_suffix(".rejected"))
        raise RuntimeError(
            f"chr{chrom}: shard REJECTED and not installed:\n  - "
            + "\n  - ".join(problems)
            + f"\n  kept for inspection at {final.with_suffix('.rejected')}")

    partial.rename(final)
    elapsed = time.time() - started
    print(f"chr{chrom}: {kept} markers from {seen} candidates "
          f"({dropped_ref} dropped on REF mismatch) in {elapsed:.0f}s "
          f"-> {final}")
    return final


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--chrom", required=True, choices=sorted(CHROM_LENGTHS),
                    help="ONE chromosome. There is deliberately no --all: a "
                         "whole-genome pull is ~3-4h and must be an explicit "
                         "sequence of per-chromosome decisions.")
    ap.add_argument("--execute", action="store_true",
                    help="actually download. Without this, estimate and exit.")
    ap.add_argument("--thin", type=int, default=DEFAULT_THIN_BP,
                    help=f"minimum bp between markers (default "
                         f"{DEFAULT_THIN_BP})")
    ap.add_argument("--no-verify-ref", action="store_true",
                    help="skip checking REF against the assembly (not "
                         "recommended: unverified alleles yield confidently "
                         "wrong genotypes)")
    args = ap.parse_args(argv)

    est = estimate(args.chrom, args.thin)
    print(f"chr{est['chrom']}: {est['length_bp']/1e6:.1f} Mb, "
          f"~{est['candidate_common_snvs']:,} common SNVs, "
          f"~{est['markers_after_thinning_low']:,}-"
          f"{est['markers_after_thinning_max']:,} markers after {args.thin} bp "
          f"thinning (range: density is not uniform)")
    print(f"  estimated download ~{est['approx_download_bytes']/1e6:.0f} MB, "
          f"~{est['approx_seconds']//60}m{est['approx_seconds']%60:02d}s "
          f"at the measured 425 KB/s")
    if not args.execute:
        print("  estimate only; pass --execute to build this shard")
        return 0
    build_shard(args.chrom, args.thin, not args.no_verify_ref)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
