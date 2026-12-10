#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/array_ppv/panel_frequency_classes.json: which of the array study's frequency classes each carrier-panel variant belongs to. Lane B, B18, 2026-11-24.

`risk/array_ppv.py` says what a chip positive for a rare variant was worth in the Weedon 2021 study, by the variant's population frequency. The carrier panel (`core/carrier_variants.py::CARRIER_VARIANTS`) holds no frequency, so this reads each
variant's allele frequency from the gnomAD allele-frequency file installed under `reference/gnomad` (the same file and lookup `risk/novel_variants.py` uses: `frequency_for`, which returns a typed state, never a bare number), once, and records the
result with the file's size, SHA-256 and reference line, so the classes are reproducible and run time needs no gnomAD file.

COORDINATES. `data/carrier_coordinates.tsv` (GRCh38, left-aligned canonical form, which is how gnomAD writes indels) where the panel has a row; otherwise the single-base GRCh38 position in `data/rsid_grch38_coordinates.tsv`, when the panel's
pathogenic allele is one of its alternate alleles. An entry with neither is recorded `NO_COORDINATE` and is unclassed. A state that carries no frequency (absent from the file, unresolved) is unclassed: the installed file is a 2017 lift-over that omits sites
gnomAD lists (Factor V Leiden is not in it), so absence from it is not evidence of rarity.

usage:
  python3 scripts/build_array_ppv_classes.py            read reference/gnomad/gnomad.af_only.hg38.vcf.gz and write the file
  python3 scripts/build_array_ppv_classes.py --gnomad PATH
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

OUT = ROOT / "data" / "array_ppv" / "panel_frequency_classes.json"
DEFAULT_GNOMAD = ROOT / "reference" / "gnomad" / "gnomad.af_only.hg38.vcf.gz"


def _tsv(path: Path, comment: str = "#") -> dict[str, dict]:
    with path.open(encoding="utf-8") as fh:
        rows = csv.DictReader((ln for ln in fh if not ln.startswith(comment)), delimiter="\t")
        return {r["rsid"]: r for r in rows}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 24), b""):
            h.update(chunk)
    return h.hexdigest()


def _reference_line(path: Path) -> str:
    import gzip
    with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            if not ln.startswith("##"):
                break
            if ln.startswith("##reference="):
                return ln.strip()
    return ""


def build(gnomad: Path) -> dict:
    from core.carrier_variants import CARRIER_VARIANTS
    from risk import novel_variants as nv
    from risk.array_ppv import frequency_class

    predictor = next(p for p in nv._registry() if p.name == "gnomAD")
    if not predictor.resolve("grch38"):
        raise SystemExit(f"no gnomAD allele-frequency file could be opened ({gnomad})")
    carrier = _tsv(ROOT / "data" / "carrier_coordinates.tsv")
    dbsnp = _tsv(ROOT / "data" / "rsid_grch38_coordinates.tsv", comment="\0")
    out: dict[str, dict] = {}
    for e in CARRIER_VARIANTS:
        rsid, allele = e["rsid"], str(e["pathogenic_allele"])
        coord, where = None, None
        if rsid in carrier:
            r = carrier[rsid]
            coord, where = (r["chrom"], int(r["pos_grch38"]), r["ref"], r["alt"]), "data/carrier_coordinates.tsv"
        elif rsid in dbsnp and len(allele) == 1 and allele in dbsnp[rsid]["alt"].split(","):
            r = dbsnp[rsid]
            coord, where = (r["chrom"], int(r["pos_grch38"]), r["ref"], allele), "data/rsid_grch38_coordinates.tsv"
        if coord is None:
            state, af, basis = "NO_COORDINATE", None, "no GRCh38 coordinate with an oriented pathogenic allele is registered for this entry"
        else:
            ev = nv.frequency_for(predictor, *coord)
            state, af, basis = ev.state, ev.af, ev.basis
        out[rsid] = {"gene": e["gene"], "variant": e["variant"], "panel_status": e.get("panel_status", "active"),
                     "coordinate": list(coord) if coord else None, "coordinate_source": where,
                     "state": state, "af": af, "class": frequency_class(state, af), "basis": basis}
    return {
        "_comment": "Frequency class of each carrier-panel variant, for risk/array_ppv.py. Built by scripts/build_array_ppv_classes.py; never hand-edited.",
        "built": dt.date.today().isoformat(),
        "resource": {"name": "gnomAD allele-frequency file (GATK Mutect2 resource, GRCh38 lift-over), as installed under reference/gnomad",
                     "file": gnomad.name, "bytes": gnomad.stat().st_size, "sha256": _sha256(gnomad), "reference_line": _reference_line(gnomad),
                     "use": "gnomAD's frequency stands in for the study's UK Biobank frequency; a state with no frequency is unclassed"},
        "classes": {"very_rare": "minor allele frequency below 0.001%", "between_the_studys_classes": "from 0.001% to 1%", "common": "above 1%",
                    "unclassed": "frequency not established here"},
        "variants": dict(sorted(out.items())),
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--gnomad", type=Path, default=DEFAULT_GNOMAD)
    args = ap.parse_args(argv)
    if not args.gnomad.exists():
        raise SystemExit(f"{args.gnomad} is not installed; `python setup.py` fetches the gnomAD allele-frequency file")
    doc = build(args.gnomad)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    by = {}
    for v in doc["variants"].values():
        by[v["class"]] = by.get(v["class"], 0) + 1
    print(f"wrote {OUT.relative_to(ROOT)}: {len(doc['variants'])} panel entries, {by}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
