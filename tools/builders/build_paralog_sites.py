# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Find the sites where a gene and its paralog differ, from the reference alone (B21, 2026-11-27): the reference-derived part of data/paralog_sites/*.tsv.

    python3 -m tools.builders.build_paralog_sites --fasta GRCh38.fa --gene 1:155230000-155246000 --paralog 1:155213000-155220500 --out sites.tsv

Clean room: the two windows come from the product's own reference and the alignment is `bwa mem` of the paralog window onto the gene window (bwa is the product's own aligner). Only the one long high-identity
block of the pair is kept (every other alignment segment of a pair like this is low-complexity noise: on GBA1 against GBAP1 a segment of 3,113 bp at 98% identity, the rest at 25%). The output is a list of
single-base differences with both loci's plus-strand bases (the paralog may lie on the other strand), the block's two intervals, and the counts. Sites the reference itself hides (a paralog whose reference
sequence carries the gene's base), whether a site is polymorphic in people, and the panel statistics are NOT here: they come from reads and are written into the committed table by hand with their source.
"""
from __future__ import annotations

import argparse
import subprocess
import tempfile
from pathlib import Path

COMP = str.maketrans("ACGTN", "TGCAN")
MIN_BLOCK = 500
MIN_IDENTITY = 0.9


def _parse(region: str) -> tuple[str, int, int]:
    chrom, span = region.split(":")
    a, b = span.replace(",", "").split("-")
    return chrom, int(a), int(b)


def find_sites(gene_seq: str, par_seq: str, gene_start: int, par_start: int, work: Path, *, min_block: int = MIN_BLOCK, min_identity: float = MIN_IDENTITY) -> dict:
    """The single-base differences inside the best alignment block of `par_seq` on `gene_seq` (1-based plus-strand coordinates of each window's contig)."""
    import pysam
    (work / "gene.fa").write_text(f">gene\n{gene_seq}\n")
    (work / "par.fa").write_text(f">par\n{par_seq}\n")
    subprocess.run(["bwa", "index", str(work / "gene.fa")], capture_output=True, check=True)
    sam = subprocess.run(["bwa", "mem", "-a", "-k", "12", "-W", "20", "-A", "1", "-B", "2", "-O", "3,3", "-E", "1,1", "-T", "30", str(work / "gene.fa"), str(work / "par.fa")],
                         capture_output=True, text=True, check=True).stdout
    (work / "aln.sam").write_text(sam)
    best: dict | None = None
    with pysam.AlignmentFile(str(work / "aln.sam"), "r") as sf:
        for a in sf:
            if a.is_unmapped:
                continue
            q = par_seq.translate(COMP)[::-1] if a.is_reverse else par_seq
            rpos, qpos = a.reference_start, 0
            sites: list[tuple[int, int, str, str]] = []
            matched = mism = indels = 0
            for op, ln in a.cigartuples:
                if op in (4, 5):
                    qpos += ln if op == 4 else 0
                elif op in (0, 7, 8):
                    for k in range(ln):
                        g, p = gene_seq[rpos + k], q[qpos + k]
                        if g == p or "N" in (g, p):
                            matched += g == p
                            continue
                        mism += 1
                        ppos = (par_start + qpos + k) if not a.is_reverse else (par_start + len(par_seq) - 1 - (qpos + k))
                        sites.append((gene_start + rpos + k, ppos, g, p))
                    rpos += ln
                    qpos += ln
                elif op == 1:
                    indels += 1
                    qpos += ln
                elif op == 2:
                    indels += 1
                    rpos += ln
            span = a.reference_end - a.reference_start
            ident = matched / max(matched + mism, 1)
            if span >= min_block and ident >= min_identity and (best is None or span > best["span"]):
                best = {"span": span, "identity": ident, "reverse": a.is_reverse, "gene_block": (gene_start + a.reference_start, gene_start + a.reference_end - 1), "sites": sites, "indels": indels,
                        "paralog_block": None}
                qs = a.query_alignment_start
                qe = a.query_alignment_end
                if a.is_reverse:
                    best["paralog_block"] = (par_start + len(par_seq) - qe, par_start + len(par_seq) - 1 - qs)
                else:
                    best["paralog_block"] = (par_start + qs, par_start + qe - 1)
    if best is None:
        raise SystemExit(f"no alignment block of at least {min_block} bp at {min_identity:.0%} identity")
    return best


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--gene", required=True, help="contig:start-end of the gene window (the contig as the FASTA names it)")
    ap.add_argument("--paralog", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--min-block", type=int, default=MIN_BLOCK, help="the shortest alignment block kept (bp)")
    ap.add_argument("--min-identity", type=float, default=MIN_IDENTITY, help="the lowest identity of a block kept (0.8 keeps the diverged stretches around a gene pair, 0.9 only its near-identical core)")
    a = ap.parse_args(argv)
    import pysam
    fa = pysam.FastaFile(a.fasta)
    gc, gs, ge = _parse(a.gene)
    pc, ps, pe = _parse(a.paralog)
    gseq, pseq = fa.fetch(gc, gs - 1, ge).upper(), fa.fetch(pc, ps - 1, pe).upper()
    with tempfile.TemporaryDirectory() as td:
        r = find_sites(gseq, pseq, gs, ps, Path(td), min_block=a.min_block, min_identity=a.min_identity)
    rev = r["reverse"]
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write(f"# block: gene {gc}:{r['gene_block'][0]}-{r['gene_block'][1]} paralog {pc}:{r['paralog_block'][0]}-{r['paralog_block'][1]} orientation {'reverse' if rev else 'same'} identity {r['identity']:.4f} "
                 f"single-base differences {len(r['sites'])} indels {r['indels']}\n")
        fh.write("gene_pos\tparalog_pos\tgene_allele\tparalog_allele\tpar_gene_like\tpar_own\n")
        for gpos, ppos, g, p in sorted(r["sites"]):
            # g, p are the bases in the GENE's orientation; at the paralog locus the plus-strand bases are their complements when the paralog lies on the other strand
            fh.write(f"{gpos}\t{ppos}\t{g}\t{p}\t{g.translate(COMP) if rev else g}\t{p.translate(COMP) if rev else p}\n")
    print(f"{len(r['sites'])} single-base differences in a {r['span']:,} bp block at {r['identity']:.2%} identity ({'reverse' if rev else 'same'} orientation); {r['indels']} indels")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
