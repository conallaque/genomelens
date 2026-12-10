# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Runs of homozygosity for a sequence callset: its genotypes at a fixed marker backbone, read by the bcftools roh hidden Markov model
(RC7 R-10 / N-05, 2026-12-02; the coordinator's ruling: pinned bcftools roh is the WGS/gVCF path).

THE DEFECT. `risk.roh.detect_roh` is a sliding window built for an array and refuses every sequence callset ("not assessed ... needs
reference blocks or a callable-region mask"), even a gVCF that has the blocks; the ROH economics then read "not assessed" too.

THE METHOD, AS `risk/roh.py` ITSELF SAYS IT MUST BE DONE. A run of homozygosity needs this sample's genotype at a defined polymorphic
marker set, read by a hidden Markov model (BCFtools/RoH, Narasimhan et al. 2016, PMID 26826718), not every homozygous base of the
genome. So:
  1. the repository's marker backbone (`data/roh_backbone/`, GRCh38: biallelic 1000 Genomes SNVs at 0.1 < AF < 0.9, with their AF) is
     genotyped from the callset's own evidence: a PASS record at the marker with the backbone's two alleles is that genotype; a gVCF
     reference block over it at the depth floor every block reader uses (DEFAULT_MIN_BLOCK_DEPTH) is hom-reference; for a variants-only
     file, a position inside the callable-regions mask with no record is hom-reference; anything else is not genotyped and is left
     out (never guessed);
  2. those genotypes, with the backbone's AF, go to `bcftools roh -G30 --AF-tag AF` (genotypes only, at phred 30), run from the copy
     of bcftools bundled with pysam (MIT/Expat: that build has no GNU Scientific Library; the Homebrew build links GSL, which makes it
     GPL). The version is pinned (`PINNED_BCFTOOLS`); another version is refused, not run;
  3. its runs of at least 1 Mb are classed and tiered by the same code as the array detector (`risk.roh.summarize_runs`).

Validated on the public NA12878 DRAGEN 3.7.6 gVCF: see `validation/roh_bcftools_na12878.md`.

GRCh37 callsets use `data/roh_backbone_grch37/` (the same recipe on the phase 3 GRCh37 release, E-796); a build with no backbone is not assessed here, and says so.
"""
from __future__ import annotations

import bisect
import contextlib
import io
import itertools
import os
import tempfile

#: bcftools as bundled by pysam: the only build this module runs (MIT/Expat; no GSL). Another version is refused.
PINNED_BCFTOOLS = "1.23.1"
BCFTOOLS_LICENSE = "MIT/Expat (the pysam build of bcftools, compiled without the GNU Scientific Library)"
ROH_ARGS = ("-G30", "--AF-tag", "AF")
MIN_RUN_BP = 1_000_000
#: share of a chromosome's backbone markers that must be genotyped for it to enter F_ROH's denominator
MIN_CHROM_GENOTYPED = 0.5
AUTOSOMES = tuple(str(i) for i in range(1, 23))


_DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
BACKBONE_DIR = os.path.join(_DATA, "roh_backbone")
#: the same recipe on the 1000 Genomes phase 3 GRCh37 release (E-796, 2026-12-05; tools/builders/build_roh_backbone_grch37.py)
BACKBONE_DIR_GRCH37 = os.path.join(_DATA, "roh_backbone_grch37")
BACKBONES = {"grch38": BACKBONE_DIR, "grch37": BACKBONE_DIR_GRCH37}
_backbone_cache: dict[tuple[str, str], list[dict]] = {}


def load_backbone(chrom: str, build: str = "grch38") -> list[dict]:
    """One committed backbone shard of the callset's build (`data/roh_backbone/chr<N>.tsv`, built by tools/builders/build_roh_backbone.py; `data/roh_backbone_grch37/` for GRCh37); [] if absent."""
    if (build, chrom) not in _backbone_cache:
        out = []
        try:
            with open(os.path.join(BACKBONES[build], f"chr{chrom}.tsv")) as fh:
                for line in fh:
                    if line.startswith("#") or not line.strip():
                        continue
                    c, p, ref, alt, af = line.rstrip("\n").split("\t")
                    out.append({"chrom": c, "pos": int(p), "ref": ref, "alt": alt, "af": float(af)})
        except OSError:
            out = []
        _backbone_cache[(build, chrom)] = out
    return _backbone_cache[(build, chrom)]


def bcftools_version() -> str | None:
    try:
        import pysam.version as v
        return str(v.__bcftools_version__)
    except (ImportError, AttributeError):
        return None


def _open_index(vcf_path: str):
    """A TabixFile for the callset, with a temporary index when it has none (never written beside the input). (tb, tmp_dir)."""
    import pysam
    try:
        return pysam.TabixFile(str(vcf_path)), None
    except (OSError, ValueError):
        from core.qc import _open_with_temporary_index
        return _open_with_temporary_index(pysam, vcf_path)


def genotype_backbone(vcf_path: str, mask=None, build: str = "grch38") -> tuple[list[tuple], dict]:
    """(rows, counts): one (chrom, pos, ref, alt, af, (a1, a2), source) per backbone marker the callset genotypes."""
    from core.locus_resolution import DEFAULT_MIN_BLOCK_DEPTH
    tb, tmp = _open_index(vcf_path)
    if tb is None:
        raise ValueError("the callset cannot be indexed (a plain-text or non-BGZF file), so its markers cannot be looked up")
    rows: list[tuple] = []
    counts = {"backbone": 0, "record": 0, "reference_block": 0, "callable_mask": 0, "not_genotyped": 0}
    names = set(tb.contigs)
    try:
        for c in AUTOSOMES:
            contig = c if c in names else f"chr{c}" if f"chr{c}" in names else None
            for m in load_backbone(c, build):
                counts["backbone"] += 1
                p = int(m["pos"])
                gt, src, seen = None, "", False
                if contig is not None:
                    for rec in tb.fetch(contig, p - 1, p):
                        f = rec.split("\t")
                        start = int(f[1])
                        end = int(f[7].split("END=", 1)[1].split(";", 1)[0]) if "END=" in f[7] else start + len(f[3]) - 1
                        if not (start <= p <= end):
                            continue
                        seen = True
                        fmt = dict(zip(f[8].split(":"), f[9].split(":"), strict=False)) if len(f) > 9 else {}
                        g = fmt.get("GT", "./.").replace("|", "/").split("/")
                        if f[4] in ("<NON_REF>", "<*>", "."):
                            d = fmt.get("MIN_DP") or fmt.get("DP")
                            if g == ["0", "0"] and d not in (None, "", ".") and int(d) >= DEFAULT_MIN_BLOCK_DEPTH:
                                gt, src = (0, 0), "reference_block"
                        elif start == p and len(f[3]) == 1 and f[6] in ("PASS", ".") and len(g) == 2 and "." not in g:
                            alts = f[4].split(",")
                            try:
                                al = [f[3] if x == "0" else alts[int(x) - 1] for x in g]
                            except (ValueError, IndexError):
                                break
                            if all(a in (m["ref"], m["alt"]) for a in al):
                                gt, src = tuple(0 if a == m["ref"] else 1 for a in al), "record"
                        break
                if gt is None and not seen and mask is not None and mask.vouches_for_snvs and mask.covers(c, p):
                    gt, src = (0, 0), "callable_mask"
                if gt is None:
                    counts["not_genotyped"] += 1
                    continue
                counts[src] += 1
                rows.append((c, p, m["ref"], m["alt"], float(m["af"]), gt, src))
    finally:
        tb.close()
        if tmp is not None:
            import shutil
            shutil.rmtree(tmp, ignore_errors=True)
    return rows, counts


def _run_bcftools(rows: list[tuple]) -> list[tuple]:
    """bcftools roh over the genotyped markers: [(chrom, start, end, length_bp, n_markers, quality)]."""
    import pysam.bcftools as B
    d = tempfile.mkdtemp(prefix="genomelens-roh-")
    vcf, out = os.path.join(d, "markers.vcf"), os.path.join(d, "roh.txt")
    try:
        with open(vcf, "w") as fh:
            fh.write("##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID={c}>\n" for c in AUTOSOMES)
                     + '##INFO=<ID=AF,Number=A,Type=Float,Description="Backbone allele frequency">\n'
                     + '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                     + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n")
            for c, p, ref, alt, af, gt, _src in rows:
                fh.write(f"{c}\t{p}\t.\t{ref}\t{alt}\t.\tPASS\tAF={af:g}\tGT\t{gt[0]}/{gt[1]}\n")
        with contextlib.redirect_stdout(io.StringIO()):
            B.roh(*ROH_ARGS, "-O", "r", "-o", out, vcf)
        runs = []
        with open(out) as fh:
            lines = fh.read().splitlines()
        for line in lines:
            if line.startswith("RG"):
                x = line.rstrip("\n").split("\t")
                runs.append((x[2], int(x[3]), int(x[4]), int(x[5]), int(x[6]), float(x[7])))
        return runs
    finally:
        import shutil
        shutil.rmtree(d, ignore_errors=True)


def detect_roh_hmm(vcf_path: str, build: str, mask=None) -> dict | None:
    """The ROH result (`risk.roh.detect_roh`'s schema) for a sequence callset, or a stated "unavailable" when this path cannot run."""
    from risk.roh import CHROM_LENGTHS_MB, _annotate_roh_with_genes, summarize_runs
    ver = bcftools_version()

    def unavailable(reason: str, why: str) -> dict:
        return {"runs": [], "f_roh": 0.0, "n_runs": 0, "total_roh_mb": 0.0, "long_roh_mb": 0.0, "f_roh_long": 0.0,
                "short": [], "medium": [], "long": [], "n_short": 0, "n_medium": 0, "n_long": 0,
                "scanned_autosomal_mb": 0.0, "denominator_complete": False,
                "population_context": f"Runs of homozygosity were not assessed: {why}. F_ROH is unavailable, not zero, and this is not "
                                      "a statement about parental relatedness.",
                "context_tier": "unavailable", "parameters": {"method": "bcftools_roh", "reason": reason}}

    build = str(build).lower()
    if build not in BACKBONES:
        return unavailable("no_backbone_for_build", f"the marker backbone this scan genotypes is GRCh37 or GRCh38 and this callset is {build}")
    if ver != PINNED_BCFTOOLS:
        return unavailable("bcftools_not_pinned", f"bcftools {ver or 'is not available'} is not the pinned {PINNED_BCFTOOLS} (pysam's build)")
    try:
        rows, counts = genotype_backbone(vcf_path, mask=mask, build=build)
    except ValueError as e:
        return unavailable("not_indexable", str(e))
    per_chrom: dict[str, int] = {}
    for r in rows:
        per_chrom[r[0]] = per_chrom.get(r[0], 0) + 1
    scanned = [c for c in AUTOSOMES if per_chrom.get(c, 0) >= MIN_CHROM_GENOTYPED * max(1, len(load_backbone(c, build)))]
    skipped = [c for c in AUTOSOMES if c not in scanned and per_chrom.get(c)]
    if not scanned:
        return unavailable("too_few_markers_genotyped",
                           f"the file genotyped {len(rows):,} of {counts['backbone']:,} backbone markers, too few on every autosome")
    keep = set(scanned)
    from risk.roh import MAX_GAP_MB
    pos_by: dict[str, list[int]] = {}
    for r in rows:
        if r[0] in keep:
            pos_by.setdefault(r[0], []).append(r[1])
    runs = []
    for c, s, e, _ln, _n, q in _run_bcftools([r for r in rows if r[0] in keep]):
        # A RUN NEVER BRIDGES A GAP WITH NO MARKERS (the array detector's MAX_GAP_MB). The model carries its state across a stretch it
        # has no evidence in: on NA12878 it joined two runs across the chr7 centromere into one 10.1 Mb "long" run (57.2-67.3 Mb),
        # where the array detector, on the same genotypes, reads 6.5 Mb. Each run is cut where its markers are more than 1 Mb apart.
        ps = pos_by.get(c, [])
        inside = ps[bisect.bisect_left(ps, s):bisect.bisect_right(ps, e)]
        pieces, cur = [], inside[:1]
        for a_, b_ in itertools.pairwise(inside):
            if b_ - a_ > MAX_GAP_MB * 1e6:
                pieces.append(cur)
                cur = []
            cur.append(b_)
        if cur:
            pieces.append(cur)
        for piece in pieces:
            ln = piece[-1] - piece[0] + 1
            if ln >= MIN_RUN_BP:
                run = {"chrom": c, "start_bp": piece[0], "end_bp": piece[-1], "length_mb": round(ln / 1e6, 3), "n_snps": len(piece), "quality": q}
                runs.append(_annotate_roh_with_genes(run) if build == "grch38" else run)       # the disease-gene regions are GRCh38 Mb: a GRCh37 run is not given overlaps from them
    params = {"method": "bcftools_roh", "tool": f"bcftools roh {ver} (pysam)", "license": BCFTOOLS_LICENSE,
              "arguments": " ".join(ROH_ARGS), "min_run_mb": MIN_RUN_BP / 1e6, "max_gap_mb": MAX_GAP_MB, "markers": counts,
              "backbone": (f"data/roh_backbone{'_grch37' if build == 'grch37' else ''} ({build.upper().replace('GRCH', 'GRCh')}, 1000 Genomes biallelic SNVs, 0.1 < AF < 0.9)"
                           + ("; disease-gene overlaps are not annotated on GRCh37 (the gene regions are GRCh38)" if build == "grch37" else ""))}
    thresholds = (f"the bcftools roh hidden Markov model (version {ver}, genotypes at phred 30, the backbone's allele frequencies) over "
                  f"{len(rows):,} genotyped backbone markers, runs of at least {MIN_RUN_BP / 1e6:g} Mb")
    return summarize_runs(runs, sum(CHROM_LENGTHS_MB[c] for c in scanned), thresholds, params, skipped)
