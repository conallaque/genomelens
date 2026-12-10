# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/econ/read_assay_rates.json: the CMS CLFS rate of each clinical assay the read-level scans can stand in for. 2026-11-07.

    python3 -m tools.builders.build_read_assay_rates --puf PUF_CLFS_CY2026_Q3V1.csv            # prints the table
    python3 -m tools.builders.build_read_assay_rates --puf PUF_CLFS_CY2026_Q3V1.csv --write    # writes data/econ/read_assay_rates.json

The input is the CMS Clinical Laboratory Fee Schedule public use file, read as the agency publishes it (26CLABQ3.zip, CY2026 Q3, updated for July 2026); this tool never downloads
it. Each code below was matched to its CLFS description by hand (the repeat loci carry a dedicated "abnormal alleles" or "characterization of alleles" code; a locus with none is
simply absent, and the engine claims no replacement value for it). Our own short labels are used, not the AMA's text. The rate is the CLFS national limit amount in dollars.
CPT is a registered trademark of the American Medical Association.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from core.paths import SCRIPT_DIR

OUT = SCRIPT_DIR / "data" / "econ" / "read_assay_rates.json"
SOURCE = "CMS Clinical Laboratory Fee Schedule public use file PUF_CLFS_CY2026_Q3V1.csv (26CLABQ3.zip: CY2026 Q3, updated for July 2026, CR 14476), national limit amount"

#: code -> (label, what it answers, expected words in the CLFS long description for a sanity check)
CODES = {
    "81171": ("AFF2 (FRAXE) repeat, detect abnormal alleles", "detect", "fragile X intellectual disability 2"),
    "81172": ("AFF2 (FRAXE) repeat, characterize alleles", "characterize", "fragile X intellectual disability 2"),
    "81177": ("ATN1 (DRPLA) repeat, detect abnormal alleles", "detect", "atropin 1"),
    "81178": ("ATXN1 (SCA1) repeat, detect abnormal alleles", "detect", "ataxin 1"),
    "81179": ("ATXN2 (SCA2) repeat, detect abnormal alleles", "detect", "ataxin 2"),
    "81180": ("ATXN3 (SCA3) repeat, detect abnormal alleles", "detect", "ataxin 3"),
    "81181": ("ATXN7 (SCA7) repeat, detect abnormal alleles", "detect", "ataxin 7"),
    "81182": ("ATXN8OS (SCA8) repeat, detect abnormal alleles", "detect", "ataxin 8"),
    "81183": ("ATXN10 (SCA10) repeat, detect abnormal alleles", "detect", "ataxin 10"),
    "81184": ("CACNA1A (SCA6) repeat, detect abnormal alleles", "detect", "calcium voltage-gated"),
    "81187": ("CNBP (myotonic dystrophy type 2) repeat, detect abnormal alleles", "detect", "zinc finger nucleic acid"),
    "81188": ("CSTB (EPM1) repeat, detect abnormal alleles", "detect", "cystatin B"),
    "81204": ("AR (Kennedy disease) repeat, characterize alleles", "characterize", "androgen receptor"),
    "81234": ("DMPK (myotonic dystrophy type 1) repeat, detect abnormal alleles", "detect", "DM1 protein kinase"),
    "81239": ("DMPK (myotonic dystrophy type 1) repeat, characterize alleles", "characterize", "DM1 protein kinase"),
    "81243": ("FMR1 (fragile X) repeat, detect abnormal alleles", "detect", "fragile X syndrome"),
    "81244": ("FMR1 (fragile X) repeat, characterize alleles (size and methylation)", "characterize", "fragile X syndrome"),
    "81271": ("HTT (Huntington) repeat, detect abnormal alleles", "detect", "Huntingtin"),
    "81274": ("HTT (Huntington) repeat, characterize alleles", "characterize", "Huntingtin"),
    "81284": ("FXN (Friedreich ataxia) repeat, detect abnormal alleles", "detect", "frataxin"),
    "81285": ("FXN (Friedreich ataxia) repeat, characterize alleles", "characterize", "frataxin"),
    "81312": ("PABPN1 (OPMD) repeat, detect abnormal alleles", "detect", "poly[A] binding protein nuclear 1"),
    "81343": ("PPP2R2B (SCA12) repeat, detect abnormal alleles", "detect", "protein phosphatase 2 regulatory subunit"),
    "81344": ("TBP (SCA17) repeat, detect abnormal alleles", "detect", "TATA box binding protein"),
    "81450": ("Hematolymphoid neoplasm gene panel, 5-50 genes (confirms a clonal hematopoiesis finding)", "confirm", "5-50 genes"),
    "81251": ("GBA common variants (N370S, 84GG, L444P, IVS2+1; confirms a GBA reading from the reads)", "confirm", "glucosidase, beta, acid"),
    "81257": ("HBA1/HBA2 common deletions (confirms an alpha-globin copy reading from the reads)", "confirm", "common deletions"),
    "81269": ("HBA1/HBA2 duplication/deletion variants (confirms an extra alpha-globin copy)", "confirm", "duplication/deletion"),
    "81319": ("PMS2 duplication/deletion variants (confirms a PMS2 copy reading from the reads)", "confirm", "postmeiotic segregation increased 2"),
    "88230": ("Lymphocyte tissue culture for a karyotype (with 88262, confirms a sex-chromosome copy number read from the depth)", "confirm", "Tissue culture"),
    "88262": ("Chromosome analysis, count 15-20 cells, with banding (the karyotype that confirms a sex-chromosome copy number)", "confirm", "Chromosome analysis"),
    "81460": ("Whole mitochondrial genome sequence with heteroplasmy detection", "sequence", "Test for detecting genes associated with disease, genomic sequence"),
    "81465": ("Whole mitochondrial genome, large deletions", "deletions", "whole mitochondrial genome"),
}


def build(puf: Path) -> dict:
    rows = list(csv.reader(Path(puf).read_text(encoding="latin-1").splitlines()))
    hi = next(i for i, r in enumerate(rows) if "HCPCS" in [c.strip() for c in r])
    hdr = [c.strip() for c in rows[hi]]
    body = {r[1].strip(): dict(zip(hdr, r, strict=False)) for r in rows[hi + 1:] if len(r) > 5}
    out = {}
    for code, (label, kind, words) in CODES.items():
        d = body.get(code)
        if d is None:
            raise SystemExit(f"{code} is not in the file")
        if words.lower() not in (d["LONGDESC"] + " " + d.get("EXTENDEDLONGDESC", "")).lower():
            raise SystemExit(f"{code}: the CLFS description no longer says {words!r}: {d['LONGDESC'][:100]}")
        out[code] = {"label": label, "kind": kind, "rate_usd": round(float(d["RATE"]), 2), "effective": d["EFF_DATE"].strip()}
    return {"source": SOURCE, "codes": out}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--puf", required=True)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    doc = build(Path(a.puf))
    print(json.dumps({c: v["rate_usd"] for c, v in doc["codes"].items()}))
    if a.write:
        OUT.parent.mkdir(parents=True, exist_ok=True)
        OUT.write_text(json.dumps(doc, indent=1) + "\n")
        print(f"wrote {OUT}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
