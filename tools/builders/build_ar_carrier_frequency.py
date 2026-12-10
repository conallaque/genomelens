#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Partner carrier frequencies for the ClinGen recessive genes the carrier-panel table lacks (coordinator follow-up, 2026-12-03).

WHY. Since `risk.inheritance_modes` reads each gene's mode from ClinGen, a P/LP finding in a gene ClinGen curates only as recessive (AR) is a
carrier, and its reproductive row needs the partner's carrier frequency. `data/econ/carrier_frequency_gnomad4.json` (Gruzin 2025) covers a
screening panel; 599 AR-only ClinGen genes (RBM8A, thrombocytopenia-absent radius syndrome, among them) are not on it, and their row read
"not tabulated".

METHOD. The panel table's own, as `tools/builders/build_dual_mode_carrier_frequency.py` applies it (its provenance reproduces two panel
genes to within 5%): q = the sum of gnomAD v4 joint allele frequencies over ClinVar P/LP variants with one review star or more, and the
heterozygote frequency is 2q(1 - q), pan-ancestry and per ancestry. A gene the API cannot return is left out and named in the provenance;
the reproductive row then takes the labeled default (`econ.pathways.reproductive.reproductive_information.DEFAULT_PARTNER_FREQUENCY`).

    python3 -m tools.builders.build_ar_carrier_frequency --cache DIR [--genes G1 G2 ...] [--clinvar PATH]
"""
from __future__ import annotations

import argparse
import datetime
import json
import sys
from pathlib import Path

from tools.builders.build_dual_mode_carrier_frequency import API, _clinvar, _gnomad, gene_row

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "econ" / "carrier_frequency_ar_genes.json"


def ar_genes_off_panel() -> list[str]:
    """Every gene whose counted ClinGen curations are all AR and that the carrier-panel table does not list."""
    panel = json.loads((ROOT / "data/econ/carrier_frequency_gnomad4.json").read_text())["genes"]
    cur = json.loads((ROOT / "data/clingen/inheritance_modes.json").read_text())["genes"]
    return sorted(g for g, cs in cur.items() if {c["moi"] for c in cs} == {"AR"} and g not in panel)


def main(argv=None) -> int:
    from core.paths import reference_dir
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--genes", nargs="*")
    ap.add_argument("--clinvar", type=Path, default=reference_dir() / "clinvar" / "clinvar_plp_grch38.tsv.gz")
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args(argv)
    genes = a.genes or ar_genes_off_panel()
    cv = _clinvar(a.clinvar, set(genes))
    meta_p = a.clinvar.with_name(a.clinvar.name.replace(".tsv.gz", ".meta.json"))
    meta = json.loads(meta_p.read_text()) if meta_p.is_file() else {}
    rows, failed = {}, {}
    for i, g in enumerate(genes, 1):
        try:
            rows[g] = gene_row(_gnomad(g, a.cache), cv[g])
        except Exception as e:
            failed[g] = f"{type(e).__name__}: {e}"[:200]
        if i % 25 == 0:
            print(f"{i}/{len(genes)} genes ({len(failed)} failed)", flush=True)
    doc = {"genes": rows, "provenance": {
        "method": ("per gene, q = sum of gnomAD v4 joint allele frequencies (all ancestries, and per ancestry) over ClinVar pathogenic / "
                   "likely pathogenic variants with review criteria provided (one star or more); heterozygote frequency 2q(1-q); the "
                   "method of data/econ/carrier_frequency_gnomad4.json (Gruzin 2025, PMID 40677268), as "
                   "tools/builders/build_dual_mode_carrier_frequency.py applies it (two panel genes reproduced there)"),
        "scope": "ClinGen genes whose Definitive/Strong/Moderate curations are all autosomal recessive and that the carrier-panel table lacks",
        "gnomad": f"gnomAD v4 joint (dataset gnomad_r4), public API {API}",
        "clinvar": f"{a.clinvar.name}, source last modified {meta.get('source_last_modified', 'unknown')}",
        "built": datetime.date.today().isoformat(), "n_requested": len(genes), "not_returned": failed,
        "label": "Calculated from published data (gnomAD v4 x ClinVar P/LP), the carrier-panel table's method"}}
    a.out.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(f"wrote {a.out}: {len(rows)} genes, {len(failed)} not returned")
    return 0


if __name__ == "__main__":
    sys.exit(main())
