#!/usr/bin/env python3
"""Build the ancestry reference panel (`reference/ancestry/kgp_pca_panel.npz`) from the PGS Catalog's 1000 Genomes reference panel (X1, 2026-11-27).

WHY THIS EXISTS. The principal-component model of ancestry (`ancestry/pc_model.py`) and the polygenic percentile's ancestry calibration (`risk/prs_calibration.py`) both need a reference: individual-level genotypes of
unrelated people of known ancestry at tens of thousands of common SNPs, with each SNP's position in both builds. The program had none (`kgp_aims.npz` was never built), so its ancestry call was suppressed and its
polygenic percentiles were centered on a European model. This is built once, offline, and read by `ancestry/pc_panel.py`.

SOURCE, public and read as data: `pgsc_1000G_v1.tar.zst` of the PGS Catalog's `pgsc_calc` (https://ftp.ebi.ac.uk/pub/databases/spot/pgs/resources/): the 1000 Genomes samples (the high-coverage release for GRCh38, 3,202
samples; phase 3 for GRCh37, 2,504) as PLINK 2 files, with each build's list of related samples to leave out (a KING cutoff). Its size, SHA-256 and the MD5 of each member are in `build-notes/lane-d.md` ("Download 15") and
in the panel's own `meta`. The variant IDs are `chrom:position:ref:alt` with no rsIDs, and the two builds are two separate callsets, so a SNP's GRCh37 position is found through the UCSC chain between the assemblies
(`hg38ToHg19.over.chain.gz`, "Download 16") and kept only where the GRCh37 callset has a SNV of the same two alleles there. The chain is free for non-commercial use only (E-269): the panel file stays in `reference/`, which is
untracked and never in a commercial export, and is registered UNREVIEWED in `core/data_licence.py`.

THE RULES, each fixed before the panel was measured (`docs/evidence/ANCESTRY-PCA-REFERENCE.md`):
  * the GRCh38 genotypes of the unrelated samples (the related ones the KING list names are removed), autosomes only;
  * biallelic SNVs, ALT frequency of at least 5% and called in at least 99% of the samples;
  * NOT A/T or C/G (a file on the other strand cannot be told apart from the right one), and no position that two SNV records share;
  * pruned for linkage disequilibrium (`plink2 --indep-pairwise 200 50 0.1`);
  * GRCh37 position through the chain, with the same two alleles in the GRCh37 callset (a SNP whose alleles are swapped there, or that the chain cannot place, is left out, not corrected);
  * outside the long-range linkage disequilibrium regions (Price et al. 2008, as listed for GRCh37 in common pipelines, and the 17q21.31 inversion), tested in GRCh37 coordinates;
  * a seeded draw of `--n-snps` of what is left (default 30,000), so the panel is the same every time.
Also extracted: the reference's genotypes at the polygenic panels' SNPs (`risk/prs.py::PRS_PANELS`), found by their GRCh38 position and alleles, with no frequency filter, in the same sample order.

Run:  python3 -m tools.builders.build_kgp_pca_panel --extracted DIR --chain hg38ToHg19.over.chain.gz --workdir DIR [--out reference/ancestry/kgp_pca_panel.npz] [--n-snps 30000] [--threads 3]
      DIR (extracted) holds GRCh38_1000G_ALL.{pgen,psam,pvar.zst}, GRCh37_1000G_ALL.pvar.zst and the two `king.cutoff.out.id` lists, in a directory of their own: the files are read as data and nothing in them is run.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import hashlib
import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT))

from ancestry import pc_model, pc_panel  # noqa: E402
from tools.builders.lift_y_positions import read_blocks  # noqa: E402

PLINK = shutil.which("plink2") or "/opt/homebrew/bin/plink2"
DEFAULT_OUT = ROOT / "reference" / "ancestry" / pc_panel.PANEL_NAME
COMPLEMENT = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
BASE = {"A": 0, "C": 1, "G": 2, "T": 3}

#: Long-range linkage disequilibrium regions in GRCh37 coordinates (chromosome, start, end): the regions of Price et al. 2008 (Am J Hum Genet 83:132) as they are listed for GRCh37 in common PLINK pipelines, and the
#: 17q21.31 inversion. A SNP inside one is left out because a principal component of such a region is the region's haplotype, not ancestry.
HIGH_LD_GRCH37 = [
    (1, 48_000_000, 52_000_000), (2, 86_000_000, 100_500_000), (2, 134_500_000, 138_000_000), (2, 183_000_000, 190_000_000), (3, 47_500_000, 50_000_000),
    (3, 83_500_000, 87_000_000), (3, 89_000_000, 97_500_000), (5, 44_500_000, 50_500_000), (5, 98_000_000, 100_500_000), (5, 129_000_000, 132_000_000),
    (5, 135_500_000, 138_500_000), (6, 25_000_000, 35_000_000), (6, 57_000_000, 64_000_000), (6, 140_000_000, 142_500_000), (7, 55_000_000, 66_000_000),
    (8, 7_000_000, 13_000_000), (8, 43_000_000, 50_000_000), (8, 112_000_000, 115_000_000), (10, 37_000_000, 43_000_000), (11, 46_000_000, 57_000_000),
    (11, 87_500_000, 90_500_000), (12, 33_000_000, 40_000_000), (12, 109_500_000, 112_000_000), (17, 40_900_000, 45_000_000), (20, 32_000_000, 34_500_000),
]


def log(msg: str) -> None:
    print(f"[build_kgp_pca_panel] {msg}", flush=True)


def run(cmd: list[str], check: bool = True) -> int:
    log("run: " + " ".join(str(c) for c in cmd))
    return subprocess.run([str(c) for c in cmd], check=check).returncode


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def pfile_prefix(extracted: Path, build: str) -> Path:
    return extracted / f"{build}_1000G_ALL"


def pfile_args(extracted: Path, build: str) -> list:
    """plink2's input arguments for a build's files: the prefix, and the `vzs` modifier when the variant table is compressed (`.pvar.zst`)."""
    prefix = pfile_prefix(extracted, build)
    return ["--pfile", prefix, "vzs"] if prefix.with_suffix(".pvar.zst").exists() and not prefix.with_suffix(".pvar").exists() else ["--pfile", prefix]


def read_pvar(path: Path, chunksize: int = 4_000_000):
    """The variant rows (chrom, pos, id, ref, alt as text) of a .pvar or .pvar.zst, in chunks. Lines starting with `#` are the header and are skipped."""
    cols = ["chrom", "pos", "id", "ref", "alt"]
    kw = dict(sep="\t", comment="#", header=None, usecols=[0, 1, 2, 3, 4], names=cols, dtype=str, chunksize=chunksize)
    if str(path).endswith(".zst"):
        proc = subprocess.Popen(["zstd", "-dc", str(path)], stdout=subprocess.PIPE)
        try:
            yield from pd.read_csv(proc.stdout, **kw)
        except pd.errors.EmptyDataError:
            return                                                       # a header and no records
        finally:
            proc.stdout.close()
            proc.wait()
    else:
        try:
            yield from pd.read_csv(path, **kw)
        except pd.errors.EmptyDataError:
            return


# ── stage A and C: plink2 ─────────────────────────────────────────────────────

def stage_filter(extracted: Path, work: Path, threads: int, memory: int) -> Path:
    """Unrelated samples, autosomal biallelic SNVs, ALT frequency of at least 5%, called in at least 99%: the candidate rows (`cand.pvar`)."""
    out = work / "cand"
    if out.with_suffix(".pvar").exists():
        return out.with_suffix(".pvar")
    run([PLINK, *pfile_args(extracted, "GRCh38"), "--remove", extracted / "GRCh38_1000G.king.cutoff.out.id", "--chr", "1-22", "--snps-only", "just-acgt",
         "--min-alleles", 2, "--max-alleles", 2, "--maf", 0.05, "--geno", 0.01, "--make-just-pvar", "--threads", threads, "--memory", memory, "--out", out])
    return out.with_suffix(".pvar")


def stage_candidates(cand_pvar: Path, work: Path) -> tuple[Path, dict]:
    """Drop A/T and C/G SNPs and every position that two SNV records share; write the ID list (`cand.snplist`)."""
    snplist = work / "cand.snplist"
    counts = {"filtered": 0, "palindromic": 0, "shared_position": 0, "kept": 0}
    df = pd.concat(list(read_pvar(cand_pvar)), ignore_index=True)
    counts["filtered"] = len(df)
    dup = df.duplicated(["chrom", "pos"], keep=False)                      # a position two SNV records share is multiallelic in the callset: all its records go
    counts["shared_position"] = int(dup.sum())
    df = df[~dup]
    pal = np.array([(r, a) in COMPLEMENT for r, a in zip(df["ref"], df["alt"], strict=True)])
    counts["palindromic"] = int(pal.sum())
    df = df[~pal]
    counts["kept"] = len(df)
    snplist.write_text("\n".join(df["id"]) + "\n", encoding="ascii")
    return snplist, counts


def stage_prune(extracted: Path, work: Path, snplist: Path, threads: int, memory: int) -> Path:
    out = work / "prune"
    keep = out.with_suffix(".prune.in")
    if keep.exists():
        return keep
    run([PLINK, *pfile_args(extracted, "GRCh38"), "--remove", extracted / "GRCh38_1000G.king.cutoff.out.id", "--extract", snplist, "--indep-pairwise", 200, 50, 0.1,
         "--threads", threads, "--memory", memory, "--out", out])
    return keep


# ── stage D: GRCh37 positions through the chain, checked against the GRCh37 callset ─────────────────────────────────────

class LiftTable:
    """GRCh38 to GRCh37 positions for one chromosome through the blocks of its same-chromosome, same-strand chains. Blocks that overlap any other block are left out entirely (an ambiguous stretch is not mapped)."""

    def __init__(self, blocks):
        blocks = sorted((b for b in blocks if b.q_strand == "+"), key=lambda b: (b.t_start, b.t_end))
        n = len(blocks)
        bad = [False] * n
        ends = [b.t_end for b in blocks]
        reach = np.maximum.accumulate(ends) if n else []
        for i, b in enumerate(blocks):
            j = i - 1
            while j >= 0 and reach[j] > b.t_start:                       # some block up to j still reaches into this one
                if ends[j] > b.t_start:
                    bad[i] = bad[j] = True
                j -= 1
        self.starts = np.array([b.t_start for b in blocks], dtype=np.int64)
        self.ends = np.array([b.t_end for b in blocks], dtype=np.int64)
        self.offset = np.array([b.q_start - b.t_start for b in blocks], dtype=np.int64)
        self.bad = np.array(bad, dtype=bool)

    def lift(self, pos: np.ndarray) -> np.ndarray:
        """1-based GRCh37 positions for 1-based GRCh38 `pos`; 0 where unmapped."""
        p0 = np.asarray(pos, dtype=np.int64) - 1
        i = np.searchsorted(self.starts, p0, side="right") - 1
        ok = i >= 0
        ii = np.where(ok, i, 0)
        ok &= (p0 < self.ends[ii]) & ~self.bad[ii]
        return np.where(ok, p0 + self.offset[ii] + 1, 0)


def lift_table(chain: Path, chrom: int) -> LiftTable:
    return LiftTable(read_blocks(chain, target=f"chr{chrom}", query=f"chr{chrom}"))


def encode(chrom, pos, ref, alt) -> np.ndarray:
    """One int64 per SNV: chromosome, position and the two alleles."""
    r = pd.Series(ref).map(BASE).to_numpy(dtype=np.int64)
    a = pd.Series(alt).map(BASE).to_numpy(dtype=np.int64)
    return (np.asarray(chrom, dtype=np.int64) << 40) | (np.asarray(pos, dtype=np.int64) << 4) | (r << 2) | a


def grch37_keys(pvar37: Path, wanted: set[tuple[int, int]]) -> np.ndarray:
    """Encoded keys of the GRCh37 callset's SNVs at the wanted (chromosome, position) pairs (the file is read once, in chunks)."""
    out = []
    want = np.array(sorted((c << 32) | p for c, p in wanted), dtype=np.int64)
    for ch in read_pvar(pvar37):
        ch = ch[ch["chrom"].isin([str(c) for c in range(1, 23)]) & ch["ref"].isin(list("ACGT")) & ch["alt"].isin(list("ACGT"))]
        c = ch["chrom"].astype(np.int64).to_numpy()
        p = ch["pos"].astype(np.int64).to_numpy()
        hit = np.isin((c << 32) | p, want)
        if hit.any():
            out.append(encode(c[hit], p[hit], ch["ref"].to_numpy()[hit], ch["alt"].to_numpy()[hit]))
    return np.concatenate(out) if out else np.array([], dtype=np.int64)


def in_high_ld(chrom: np.ndarray, pos37: np.ndarray) -> np.ndarray:
    hit = np.zeros(len(chrom), dtype=bool)
    for c, lo, hi in HIGH_LD_GRCH37:
        hit |= (chrom == c) & (pos37 >= lo) & (pos37 <= hi)
    return hit


def stage_lift(pruned_ids: Path, cand_pvar: Path, chain: Path, pvar37: Path) -> tuple[pd.DataFrame, dict]:
    """The pruned SNPs with their GRCh37 positions: lifted, present in the GRCh37 callset with the same alleles, and outside the high-LD regions."""
    keep_ids = set(pruned_ids.read_text().split())
    df = pd.concat([c[c["id"].isin(keep_ids)] for c in read_pvar(cand_pvar)], ignore_index=True)
    df["chrom"] = df["chrom"].astype(int)
    df["pos38"] = df["pos"].astype(int)
    counts = {"pruned": len(df)}
    pos37 = np.zeros(len(df), dtype=np.int64)
    for c in sorted(df["chrom"].unique()):
        sel = (df["chrom"] == c).to_numpy()
        pos37[sel] = lift_table(chain, int(c)).lift(df.loc[sel, "pos38"].to_numpy())
    df["pos37"] = pos37
    counts["lifted"] = int((pos37 > 0).sum())
    df = df[df["pos37"] > 0].copy()
    keys37 = grch37_keys(pvar37, {(int(c), int(p)) for c, p in zip(df["chrom"], df["pos37"], strict=True)})
    k = encode(df["chrom"], df["pos37"], df["ref"], df["alt"])
    df = df[np.isin(k, keys37)].copy()
    counts["same_alleles_in_grch37"] = len(df)
    ld = in_high_ld(df["chrom"].to_numpy(), df["pos37"].to_numpy())
    counts["in_high_ld_regions"] = int(ld.sum())
    df = df[~ld].reset_index(drop=True)
    counts["kept"] = len(df)
    return df[["chrom", "pos37", "pos38", "ref", "alt", "id"]], counts


def select(df: pd.DataFrame, n: int, seed: int) -> pd.DataFrame:
    """A seeded draw of `n` SNPs, in genome order."""
    if len(df) <= n:
        return df.sort_values(["chrom", "pos38"]).reset_index(drop=True)
    rng = np.random.default_rng(seed)
    pick = np.sort(rng.choice(len(df), size=n, replace=False))
    return df.iloc[pick].sort_values(["chrom", "pos38"]).reset_index(drop=True)


# ── stage F and G: export genotypes ────────────────────────────────────────────────────────────────────────────────────

def parse_traw(path: Path) -> tuple[pd.DataFrame, np.ndarray, list[str]]:
    """A PLINK 2 `--export Av` file: the variant rows (ID, counted allele, other allele), the ALT-count matrix (samples by variants, int8, -1 where missing) and the sample IDs."""
    df = pd.read_csv(path, sep="\t")
    iids = [str(c).split("_", 1)[1] if "_" in str(c) else str(c) for c in df.columns[6:]]       # the header names are FID_IID
    g = df.iloc[:, 6:].fillna(-1).to_numpy().astype(np.int8).T
    meta = df[["SNP", "COUNTED", "ALT"]].copy()
    return meta, g, iids


def stage_export(extracted: Path, work: Path, ids: list[str], alts: list[str], name: str, threads: int, memory: int) -> tuple[pd.DataFrame, np.ndarray, list[str]]:
    """The ALT-allele counts of the unrelated samples at the listed variants. plink2 counts REF alleles unless it is told which allele to count, so the ALT allele of each is named."""
    lst = work / f"{name}.ids"
    lst.write_text("\n".join(ids) + "\n", encoding="ascii")
    count = work / f"{name}.count_alt"
    count.write_text("".join(f"{i}\t{a}\n" for i, a in zip(ids, alts, strict=True)), encoding="ascii")
    out = work / name
    run([PLINK, *pfile_args(extracted, "GRCh38"), "--remove", extracted / "GRCh38_1000G.king.cutoff.out.id", "--extract", lst, "--export-allele", count, "--export", "Av",
         "--threads", threads, "--memory", memory, "--out", out])
    return parse_traw(out.with_suffix(".traw"))


def prs_snps(registry: Path, rsids: list[str]) -> pd.DataFrame:
    """The polygenic panels' SNPs with their GRCh38 position and alleles, from the repository's coordinate registry."""
    rows = {}
    with open(registry, encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["rsid"] in rsids:
                rows[r["rsid"]] = r
    return pd.DataFrame([{"rsid": k, "chrom": int(rows[k]["chrom"]), "pos38": int(rows[k]["pos_grch38"]), "ref": rows[k]["ref"], "alts": rows[k]["alt"].split(",")}
                         for k in rsids if k in rows and rows[k]["chrom"].isdigit()])


def stage_prs(extracted: Path, work: Path, registry: Path, rsids: list[str], threads: int, memory: int) -> dict:
    """The reference's genotypes at the polygenic panels' SNPs: every record of the callset at each position is listed first, and the one whose ref and alt are the registry's is exported."""
    want = prs_snps(registry, rsids)
    bed = work / "prs.bed"
    bed.write_text("".join(f"{r.chrom}\t{r.pos38 - 1}\t{r.pos38}\n" for r in want.itertuples()), encoding="ascii")
    out = work / "prs_all"
    # plink2 stops with an error when the ranges hold no variant at all; that is "none found", not a failed build
    run([PLINK, *pfile_args(extracted, "GRCh38"), "--extract", "bed0", bed, "--make-just-pvar", "--threads", threads, "--memory", memory, "--out", out], check=False)
    chunks = list(read_pvar(out.with_suffix(".pvar"))) if out.with_suffix(".pvar").exists() else []
    recs = pd.concat(chunks, ignore_index=True) if chunks else pd.DataFrame({c: pd.Series(dtype=str) for c in ("chrom", "pos", "id", "ref", "alt")})
    recs["chrom"], recs["pos"] = recs["chrom"].astype(int), recs["pos"].astype(int)
    pick, missing = [], []
    for r in want.itertuples():
        hit = recs[(recs["chrom"] == r.chrom) & (recs["pos"] == r.pos38) & (recs["ref"] == r.ref) & (recs["alt"].isin(r.alts)) & (recs["ref"].str.len() == 1) & (recs["alt"].str.len() == 1)]
        if len(hit) == 1:
            pick.append((r.rsid, hit.iloc[0]))
        else:
            missing.append({"rsid": r.rsid, "records": len(hit)})
    if not pick:
        return {"rsid": np.array([]), "genotypes": np.zeros((0, 0), dtype=np.int8), "missing": missing}
    meta, g, iids = stage_export(extracted, work, [h["id"] for _r, h in pick], [h["alt"] for _r, h in pick], "prs", threads, memory)
    by_id = {h["id"]: (r, h) for r, h in pick}
    order = [by_id[i] for i in meta["SNP"]]
    return {"rsid": np.array([r for r, _h in order]), "chrom": np.array([int(h["chrom"]) for _r, h in order], dtype=np.int8), "pos38": np.array([int(h["pos"]) for _r, h in order], dtype=np.int32),
            "ref": np.array([h["ref"] for _r, h in order]), "alt": np.array([h["alt"] for _r, h in order]), "genotypes": g, "samples": np.array(iids), "missing": missing}


# ── shrinkage ──────────────────────────────────────────────────────────────────────────────────────────────────────

def shrinkage_of(panel: pc_panel.PcPanel, n_pcs: int = 12, n_folds: int = 10, seed: int = 0) -> list[float]:
    """How much a person projected onto a basis fit without them is shrunk toward the origin, per component (1 = none), measured by leaving out each fold in turn (`pc_model.shrinkage_factors`). The runtime divides it out."""
    g = panel.genotypes.astype(np.float64)
    g[panel.genotypes < 0] = np.nan
    return [round(float(x), 4) for x in pc_model.shrinkage_factors(g, panel.superpop, n_pcs, n_folds=n_folds, seed=seed)]


def add_shrinkage(path: Path) -> list[float]:
    """Measure the shrinkage factors of the panel file at `path` and write them into its `meta` (the file is rewritten; nothing else in it changes)."""
    panel = pc_panel.load(path)
    assert panel is not None, f"no panel at {path}"
    factors = shrinkage_of(panel)
    panel.meta["shrinkage"] = factors
    pc_panel.save(panel, path)
    return factors


# ── assemble ───────────────────────────────────────────────────────────────────────────────────────────────────────

def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--extracted", type=Path, required=True)
    ap.add_argument("--chain", type=Path, required=True)
    ap.add_argument("--workdir", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--n-snps", type=int, default=30_000)
    ap.add_argument("--seed", type=int, default=20261127)
    ap.add_argument("--threads", type=int, default=3)
    ap.add_argument("--memory", type=int, default=8000, help="MB for plink2")
    ap.add_argument("--archive-sha256", default="")
    ap.add_argument("--shrinkage-only", type=Path, default=None, help="measure the shrinkage factors of an existing panel file and write them into it")
    args = ap.parse_args(argv)
    if args.shrinkage_only:
        log(f"shrinkage factors: {add_shrinkage(args.shrinkage_only)}")
        return 0
    work = args.workdir
    work.mkdir(parents=True, exist_ok=True)
    ex = args.extracted
    pvar37 = next(p for p in (ex / "GRCh37_1000G_ALL.pvar.zst", ex / "GRCh37_1000G_ALL.pvar") if p.exists())

    counts: dict[str, dict] = {}
    cand_pvar = stage_filter(ex, work, args.threads, args.memory)
    snplist, counts["candidates"] = stage_candidates(cand_pvar, work)
    log(f"candidates: {counts['candidates']}")
    pruned = stage_prune(ex, work, snplist, args.threads, args.memory)
    table, counts["lift"] = stage_lift(pruned, cand_pvar, args.chain, pvar37)
    log(f"lift: {counts['lift']}")
    chosen = select(table, args.n_snps, args.seed)
    counts["selected"] = {"n": len(chosen), "seed": args.seed}

    meta_df, g, iids = stage_export(ex, work, list(chosen["id"]), list(chosen["alt"]), "final", args.threads, args.memory)
    order = {s: i for i, s in enumerate(meta_df["SNP"])}
    chosen = chosen[chosen["id"].isin(order)].reset_index(drop=True)
    g = g[:, [order[i] for i in chosen["id"]]]
    assert (meta_df.set_index("SNP").loc[chosen["id"], "COUNTED"].to_numpy() == chosen["alt"].to_numpy()).all(), "plink2 counted something other than the ALT allele"

    psam = pd.read_csv(ex / "GRCh38_1000G_ALL.psam", sep="\t")
    psam = psam.rename(columns={"#IID": "IID"}).set_index("IID").loc[iids]
    alt_freq = np.nanmean(np.where(g < 0, np.nan, g).astype(float), axis=0) / 2.0
    keep = (alt_freq > 0.0) & (alt_freq < 1.0)
    chosen, g, alt_freq = chosen[keep].reset_index(drop=True), g[:, keep], alt_freq[keep]

    from risk.prs import PRS_PANELS
    prs_rsids = sorted({v["rsid"] for p in PRS_PANELS.values() for v in p["variants"]})
    prs = stage_prs(ex, work, ROOT / "data" / "rsid_grch38_coordinates.tsv", prs_rsids, args.threads, args.memory)
    if len(prs.get("samples", [])) and list(prs["samples"]) != list(iids):
        raise SystemExit("the polygenic SNPs' samples are not in the panel's order")
    counts["prs"] = {"found": len(prs["rsid"]), "missing": prs["missing"]}

    meta = {
        "name": "kgp_pca_panel", "built": datetime.date.today().isoformat(), "tool": "tools/builders/build_kgp_pca_panel.py", "n_snps": len(chosen), "n_samples": len(iids),
        "source": {"url": "https://ftp.ebi.ac.uk/pub/databases/spot/pgs/resources/pgsc_1000G_v1.tar.zst", "bytes": 7434464202, "sha256": args.archive_sha256 or "see build-notes/lane-d.md Download 15",
                   "genotypes": "GRCh38_1000G_ALL (3,202 samples; the KING list's related samples removed)", "samples_file_sha256": sha256(ex / "GRCh38_1000G_ALL.psam")},
        "chain": {"file": args.chain.name, "sha256": sha256(args.chain)}, "rules": {"maf": 0.05, "geno": 0.01, "prune": "--indep-pairwise 200 50 0.1", "palindromic": "dropped", "high_ld": "Price 2008 + 17q21.31, GRCh37"},
        "plink2": subprocess.run([PLINK, "--version"], capture_output=True, text=True).stdout.strip(), "counts": counts,
    }
    panel = pc_panel.PcPanel(meta=meta, chrom=chosen["chrom"].to_numpy(dtype=np.int8), pos37=chosen["pos37"].to_numpy(dtype=np.int32), pos38=chosen["pos38"].to_numpy(dtype=np.int32),
                             ref=chosen["ref"].to_numpy(dtype="U1"), alt=chosen["alt"].to_numpy(dtype="U1"), rsid=np.array([""] * len(chosen)), alt_freq=alt_freq.astype(np.float32),
                             genotypes=g.astype(np.int8), samples=np.array(iids), superpop=psam["SuperPop"].to_numpy(dtype="U8"), pop=psam["Population"].to_numpy(dtype="U8"),
                             prs={k: v for k, v in prs.items() if k not in ("missing", "samples")})
    args.out.parent.mkdir(parents=True, exist_ok=True)
    pc_panel.save(panel, args.out)
    log(f"shrinkage factors: {add_shrinkage(args.out)}")
    panel = pc_panel.load(args.out)
    log(f"wrote {args.out} ({args.out.stat().st_size / 1e6:.1f} MB): {panel.n_samples} samples, {panel.n_snps} SNPs, sha256 {sha256(args.out)}")
    (work / "build_report.json").write_text(json.dumps({"meta": panel.meta, "out_sha256": sha256(args.out)}, indent=1, sort_keys=True), encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
