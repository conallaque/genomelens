# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Validate the CYP2D6 (Cyrius) and HLA class I (T1K) adapters on PUBLIC 1000 Genomes genomes. 2026-10-20.

    python3 -m tools.validate_hard_genes --ref GRCh38_full_analysis_set_plus_decoy_hla.fa --index 1000G_2504_high_coverage.sequence.index \
        --hla-truth 1000G_HLA_types.txt --out DIR

PUBLIC DATA ONLY. Each sample's NYGC 30x CRAM is read remotely, region by region, from the 1000 Genomes AWS mirror; only the CYP2D6
regions and the MHC are fetched. No person's genome is read here.

TRUTH. CYP2D6: the diplotypes and structures the Cyrius paper itself states for these samples (Chen et al. 2021, bioRxiv
10.1101/2020.05.05.077966, text and figures); where the paper names only a structure (a deletion, a duplication, a hybrid), only that
structure is checked. Two samples are kept as the paper's own known miscalls (HG00421, NA18565: "as did the other two callers"), so a
match there is not expected. HLA: the published 1000 Genomes HLA types (Abi-Rached et al. 2018; 1000 Genomes data collection
20181129_HLA_types_full_1000_Genomes_Project_panel.txt), compared at two fields for A, B and C.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.validate_hard_genes` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.validate_hard_genes"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "validate_hard_genes", _sys.modules[__name__])

import argparse
import csv
import json
from pathlib import Path

from core.cyp2d6_cyrius import call_cyp2d6
from core.hla_t1k import type_hla

S3 = "https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/data"

#: sample -> (kind, expectation). kind: "exact" (normalized diplotype), "any" (one of several), "has" (all tokens present),
#: "none_of" (no token present), "known_miscall" (reported, not scored)
CYP2D6_TRUTH: dict[str, tuple[str, object]] = {
    "NA12878": ("exact", "*3/*4+*68"),
    "HG03225": ("exact", "*5/*56"),
    "NA18519": ("exact", "*106/*29"),            # the paper's WGS call, which it argues over the GeT-RM *1/*29
    "NA19908": ("any", ("*1/*46", "*43/*45")),
    "HG02465": ("has", ("*5",)),                 # complete deletion
    "HG01624": ("has", ("x",)),                  # complete duplication
    "HG01161": ("has", ("*13",)),                # CYP2D7-CYP2D6 hybrid (fusion deletion)
    "HG00290": ("has", ("*13",)),                # tandem *2+*13
    "NA19982": ("has", ("*13", "*68")),          # a different hybrid on each haplotype
    "NA19239": ("none_of", ("*5", "x", "*13", "*36", "*68")),   # no structural variant
    "HG00421": ("known_miscall", "*2/*10x2"),
    "NA18565": ("known_miscall", "*10/*36x2"),
}


def norm_diplotype(d: str) -> str:
    """Order-free: the two haplotypes, and the gene copies inside a tandem haplotype. The order of copies in a tandem is a notation
    convention (the paper writes NA12878 as *3/*4+*68, Cyrius and PharmVar as *3/*68+*4), not something a short-read call asserts."""
    return "/".join(sorted("+".join(sorted(p.strip() for p in h.split("+"))) for h in str(d).split("/")))


def score_cyp2d6(sample: str, call: str | None) -> str:
    kind, exp = CYP2D6_TRUTH[sample]
    if call is None:
        return "no_call" if kind != "known_miscall" else "known_miscall"
    opts = {norm_diplotype(d) for d in str(call).split(";") if d.strip()}     # Cyrius lists equally likely diplotypes with ";"
    if kind == "known_miscall":
        # the paper's own miscall; a pinned release that now gets it right is a match, anything else stays a known miscall
        return "match" if opts == {norm_diplotype(exp)} else "known_miscall"
    c = norm_diplotype(call) if len(opts) == 1 else None
    ok = {"exact": lambda: opts == {norm_diplotype(exp)},
          "any": lambda: bool(opts) and opts <= {norm_diplotype(x) for x in exp},
          "has": lambda: all(t in call for t in exp),
          "none_of": lambda: not any(t in call for t in exp)}[kind]()
    return "match" if ok else "MISMATCH"


def hla_truth(path: Path) -> dict:
    out = {}
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            out[r["Sample ID"]] = {g: sorted(f"{g}*{r[f'HLA-{g} {i}'].strip()}" for i in (1, 2)) for g in ("A", "B", "C")}
    return out


def score_hla(truth: dict, typing) -> dict:
    res = {}
    for g in ("A", "B", "C"):
        pair = typing.genes.get(f"HLA-{g}") if typing.status == "called" else None
        got = sorted(a.allele for a in pair if a is not None) if pair else []
        res[g] = {"truth": truth[g], "called": got, "alleles_matched": sum(min(got.count(x), truth[g].count(x)) for x in set(truth[g]))}
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--ref", required=True)
    ap.add_argument("--index", required=True)
    ap.add_argument("--hla-truth", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default=",".join(CYP2D6_TRUTH))
    ap.add_argument("--workers", type=int, default=8, help="parallel range-request workers per sample")
    ap.add_argument("--download-dir", default=None, help="download each public CRAM here, process it locally, then delete it "
                    "(faster than remote slicing: Cyrius's 3,000 windows each pull a whole CRAM container)")
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    paths = {}
    for line in Path(a.index).read_text().splitlines():
        if not line.startswith("#"):
            u = line.split("\t")[0]
            paths[u.rsplit("/", 1)[-1].split(".")[0]] = "/".join(u.split("/")[-2:])
    truth = hla_truth(Path(a.hla_truth))
    report = []
    for s in a.samples.split(","):
        url = f"{S3}/{paths[s]}"
        local = None
        if a.download_dir:
            import subprocess
            dd = Path(a.download_dir)
            dd.mkdir(parents=True, exist_ok=True)
            local = dd / Path(paths[s]).name
            for suf in ("", ".crai"):
                subprocess.run(["curl", "-sf", "--retry", "5", "-o", str(local) + suf, url + suf], check=True)
            url = str(local)
        c = call_cyp2d6(url, out / "work", reference=a.ref, slice_workers=a.workers)
        h = type_hla(url, out / "work", reference=a.ref, slice_workers=a.workers)
        row = {"sample": s, "cyp2d6_status": c.status, "cyp2d6": c.diplotype, "cyp2d6_filter": c.filter, "cyp2d6_reason": c.reason,
               "cyp2d6_score": score_cyp2d6(s, c.diplotype) if c.status != "not_assessed" else "not_assessed",
               "hla_status": h.status, "hla_reason": h.reason, "hla": score_hla(truth[s], h) if s in truth else None}
        report.append(row)
        with open(out / "hard_gene_validation.jsonl", "a") as jl:   # each sample's full result as soon as it is done
            jl.write(json.dumps(row) + "\n")
        if local is not None:                                    # public file, deleted once used
            for suf in ("", ".crai"):
                Path(str(local) + suf).unlink(missing_ok=True)
        print(json.dumps({k: row[k] for k in ("sample", "cyp2d6", "cyp2d6_score", "hla_status")}), flush=True)
    (out / "hard_gene_validation.json").write_text(json.dumps(report, indent=1))
    scored = [r for r in report if r["cyp2d6_score"] in ("match", "MISMATCH", "no_call")]
    n_al = sum(v["alleles_matched"] for r in report if r["hla"] for v in r["hla"].values())
    d_al = sum(len(v["truth"]) for r in report if r["hla"] for v in r["hla"].values())
    print(f"CYP2D6: {sum(r['cyp2d6_score'] == 'match' for r in scored)}/{len(scored)} scored samples match; "
          f"HLA class I: {n_al}/{d_al} alleles match at two fields")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
