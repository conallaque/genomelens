# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PharmCAT's positions read from a GRCh37 file and written as GRCh38, so PharmCAT can give its second opinion on a GRCh37 genome (project approval 2026-12-06). 2026-12-06.

WHAT MOVES. Only PharmCAT's own positions (`data/pharmcat/lift_grch37_pharmcat_positions.tsv.gz`, built by tools/builders/build_grch37_pharmcat_lift.py with the D28 lift's
UCSC-chain rules). GenomeLens's own calls never read this module. No chain file and no GRCh37 genome are read here: the table carries each position on both builds and both
reference bases.

THE REFERENCE-BASE TRAP (ledger E-716). At seven PharmCAT positions the two builds' reference bases differ (CYP3A5 rs776746, CYP2D6 rs16947, rs1135840 and rs1058164,
CYP2C19 rs3758581, DPYD rs1801265, F5 rs6025). A GRCh37 reference call there is NOT a GRCh38 reference call: it is the GRCh38 alternate allele. So each genotype is turned
into the bases it names, from the file's own record, and written against GRCh38's reference. Nothing is ever written as "reference" without that step.

WHAT A POSITION BECOMES, in order:
  1. a record of the file at the GRCh37 position, of the form PharmCAT reads there: its genotype's bases;
  2. a gVCF reference block covering it with a reference genotype: two copies of the GRCh37 reference base (one on a haploid call);
  3. no record, in a variants-only file: two copies of the GRCh37 reference base, COUNTED as read so, because a variants-only file does not list reference sites;
  4. no record in a gVCF (an uncovered site), a no-call, a record overlapped by another record or of another form: MISSING, listed with its reason. PharmCAT treats it as
     missing; nothing is guessed.
A position the table could not place is "not lifted" and missing, listed the same way.

THE GATE. The table is derived from the UCSC chain, whose terms allow non-commercial use only, so it is registered like the D28 table (`core/data_licence.py`,
`grch37_pharmcat_lift`, UNREVIEWED): a commercial export leaves it out and a GRCh37 file then reads "not run".
"""
from __future__ import annotations

import gzip
import re
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TABLE = ROOT / "data" / "pharmcat" / "lift_grch37_pharmcat_positions.tsv.gz"

#: The section's own label (the project's wording, 12-06).
LIFT_LABEL = "PharmCAT on positions lifted from GRCh37 (UCSC chain; personal-use lift)"

_SYMBOLIC = re.compile(r"^<.*>$|^\*$")


def table_available(path: Path = TABLE) -> bool:
    return Path(path).is_file()


def load_table(path: Path = TABLE) -> list[dict]:
    rows = []
    with gzip.open(path, "rt") as f:
        cols = None
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            if cols is None:
                cols = c
                continue
            r = dict(zip(cols, c, strict=False))
            rows.append({"chrom": r["chrom"], "pos38": int(r["pos38"]), "ref38": r["ref38"], "alts": [a for a in r["alts"].split(",") if a],
                         "rsid": r["rsid"], "gene": r["gene"], "pos37": int(r["pos37"]) if r["pos37"] else None, "ref37": r["ref37"],
                         "lifted": r["state"] == "lifted", "ref_differs": r["ref_differs"] == "1", "reason": r["reason"]})
    return rows


def _norm(contig: str) -> str:
    return contig[3:] if contig.lower().startswith("chr") else contig


@dataclass
class LiftResult:
    vcf_text: str                                   # the GRCh38 VCF PharmCAT reads
    n_positions: int = 0
    n_written: int = 0                              # positions written with a genotype
    n_absent_read_as_ref: int = 0                   # variants-only file, no record: read as the GRCh37 reference (a reading)
    n_ref_converted: int = 0                        # a GRCh37 reference base written as the GRCh38 alternate (the E-716 sites)
    missing: list[dict] = field(default_factory=list)   # {gene, rsid, reason}: missing for PharmCAT, never guessed

    def summary(self) -> dict:
        return {"n_positions": self.n_positions, "n_written": self.n_written, "n_absent_read_as_ref": self.n_absent_read_as_ref,
                "n_ref_converted": self.n_ref_converted, "missing": self.missing}


def regions_text(rows: list[dict], contig_style: str) -> str:
    """A 1-based, tab-separated regions list of the lifted positions on GRCh37, named the way the file names its contigs ("chr" or "")."""
    out = []
    for r in rows:
        if r["lifted"]:
            out.append(f"{contig_style}{_norm(r['chrom'])}\t{r['pos37']}\t{r['pos37'] + len(r['ref37']) - 1}")
    return "\n".join(out) + "\n"


def _parse(vcf_text: str) -> tuple[dict, list]:
    """Records of a (sliced) VCF: {(contig, pos): [record]} for records with a real alternate allele or a reference call at that position, and the reference blocks."""
    at: dict[tuple[str, int], list[dict]] = {}
    blocks: list[dict] = []
    for line in vcf_text.splitlines():
        if not line or line.startswith("#"):
            continue
        c = line.split("\t")
        if len(c) < 10:
            continue
        fmt, smp = c[8].split(":"), c[9].split(":")
        gt = smp[fmt.index("GT")] if "GT" in fmt else "."
        alts = [a for a in c[4].split(",") if a != "."]
        real = [a for a in alts if not _SYMBOLIC.match(a)]
        end_m = re.search(r"(?:^|;)END=(\d+)", c[7])
        rec = {"contig": _norm(c[0]), "pos": int(c[1]), "ref": c[3].upper(), "alts": [a.upper() for a in alts], "gt": gt,
               "end": int(end_m.group(1)) if end_m else int(c[1]) + len(c[3]) - 1}
        if not real and (end_m or alts):
            blocks.append(rec)                       # a gVCF reference block (symbolic ALT only)
        else:
            at.setdefault((rec["contig"], rec["pos"]), []).append(rec)
    return at, blocks


def _gt_indices(gt: str) -> tuple[list[int | None], str]:
    sep = "|" if "|" in gt else "/"
    return [None if x in (".", "") else int(x) for x in re.split(r"[/|]", gt)], sep


def lift_genotypes(rows: list[dict], vcf37_text: str, *, gvcf: bool) -> LiftResult:
    """The GRCh38 VCF of PharmCAT's positions, built from a GRCh37 file's records at them (the rules are in the module docstring)."""
    at, blocks = _parse(vcf37_text)
    res = LiftResult(vcf_text="", n_positions=len(rows))
    body = []

    def miss(r, why):                                # a position with no rsID is named by its GRCh38 position
        res.missing.append({"gene": r["gene"], "rsid": r["rsid"] if r["rsid"] not in ("", ".") else f"{r['chrom']}:{r['pos38']}", "reason": why})

    for r in rows:
        if not r["lifted"]:
            miss(r, f"not lifted: {r['reason']}")
            continue
        c37, p37, ref37, ref38 = _norm(r["chrom"]), r["pos37"], r["ref37"].upper(), r["ref38"].upper()
        span_end = p37 + len(ref37) - 1
        overl = [x for (cc, pp), recs in at.items() if cc == c37 and pp != p37 and pp <= span_end for x in recs if x["end"] >= p37]
        recs = at.get((c37, p37), [])
        if overl:
            miss(r, "another record of the file overlaps this position")
            continue
        alleles: list[str | None]
        sep = "/"
        if recs:
            rec = recs[0]
            if len(recs) > 1 or rec["ref"] != ref37:
                miss(r, "the file's record here is not of the form PharmCAT reads at this position")
                continue
            idx, sep = _gt_indices(rec["gt"])
            seqs = [rec["ref"]] + rec["alts"]
            if any(i is None for i in idx) or any(i >= len(seqs) or _SYMBOLIC.match(seqs[i]) for i in idx):
                miss(r, "no genotype at this position")
                continue
            alleles = [seqs[i] for i in idx]
            allowed = {ref38, ref37, *[a.upper() for a in r["alts"]]}
            if any(a not in allowed for a in alleles):
                miss(r, "the file's allele here is not one PharmCAT defines at this position")
                continue
        else:
            blk = next((b for b in blocks if b["contig"] == c37 and b["pos"] <= p37 and span_end <= b["end"]), None)
            if blk is not None:
                idx, sep = _gt_indices(blk["gt"])
                if any(i != 0 for i in idx):
                    miss(r, "no genotype at this position")
                    continue
                alleles = [ref37] * len(idx)
            elif gvcf:
                miss(r, "no record: the site is not covered in this gVCF")
                continue
            else:
                alleles = [ref37, ref37]
                res.n_absent_read_as_ref += 1
        if r["ref_differs"] and any(a == ref37 for a in alleles):
            res.n_ref_converted += 1
        alts38 = sorted({a for a in alleles if a != ref38})
        index = {ref38: 0, **{a: i + 1 for i, a in enumerate(alts38)}}
        codes = [index[a] for a in alleles]
        gt38 = sep.join(str(i) for i in (codes if sep == "|" else sorted(codes)))      # an unphased call is written in index order (0/1, never 1/0)
        body.append((len(r["chrom"]), r["chrom"], r["pos38"], f"{r['chrom']}\t{r['pos38']}\t{r['rsid']}\t{ref38}\t{','.join(alts38) or '.'}\t.\tPASS\t.\tGT\t{gt38}"))
        res.n_written += 1
    contigs = sorted({b[1] for b in body}, key=lambda c: (len(c), c))
    head = ["##fileformat=VCFv4.2", "##source=GenomeLens core/pharmcat_lift37.py (PharmCAT positions lifted from GRCh37)",
            *[f"##contig=<ID={c}>" for c in contigs], '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE"]
    res.vcf_text = "\n".join(head + [b[3] for b in sorted(body)]) + "\n"
    return res
