#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Refresh data/rsid_gene_map.tsv from dbSNP.

WHY THIS EXISTS. Two registry entries were found pointing at the wrong gene
entirely -- a Tay-Sachs screen keyed to a variant of uncertain significance
instead of the Ashkenazi founder allele, and a spinal-muscular-atrophy entry
keyed to a variant in RPS6KA2 on chromosome 6. Both produced a clean
"tested, negative" for a variant that was never tested, which is the one
failure mode carrier screening cannot tolerate.

The existing audit compared the pathogenic allele and the gene symbol between
two internal tables, so an rsID that was wrong in both places agreed with
itself. This map is an EXTERNAL check: it asks dbSNP which gene each rsID
actually lies in, and the test in tests/registry compares that against what the
registry claims. Refresh it when rsIDs are added or changed.

    python tools/refresh_rsid_map.py
"""
from __future__ import annotations
# Restructure Phase 6: `tools.refresh_rsid_map` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.refresh_rsid_map"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "refresh_rsid_map", _sys.modules[__name__])
import json, sys, time, urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "rsid_gene_map.tsv"
ESUMMARY = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            "?db=snp&retmode=json&id=")


def claimed_rsids() -> dict[str, set[str]]:
    """Every rsID the repository asserts, mapped to the gene(s) it claims."""
    sys.path.insert(0, str(ROOT))
    out: dict[str, set[str]] = {}

    def add(rsid, gene):
        if not str(rsid or "").startswith("rs"):
            return
        out.setdefault(rsid, set())
        if gene:
            out[rsid].add(gene)

    from risk.carrier import CARRIER_VARIANTS
    for e in CARRIER_VARIANTS:
        add(e.get("rsid"), e.get("gene"))
    # The canonical CFTR panel, INCLUDING records excluded from screening as
    # redundant representations. The panel still asserts a gene for those
    # rsIDs, so dropping them here would shrink external verification as a
    # side effect of correctly declining to screen a duplicate twice.
    from core.cftr_panel import CFTR_PANEL, GENE as CFTR_GENE
    for v in CFTR_PANEL:
        add(v.rsid, CFTR_GENE)
    from core.snp_registry import SNPS
    for rsid, rec in SNPS.items():
        add(rsid, getattr(rec, "gene", "") or "")
    import pgx.core as pc
    from pgx import novelty_panels as _novelty
    for gene, spec in (getattr(pc, "GENES", {}) or {}).items():
        for v in spec.get("variants") or []:
            add(v.get("rsid"), gene)
    # The exploratory panels store no allele, so gene placement is the only
    # identity check `panel_variant_verdict` can make. Without them here the
    # map knew 5 of their 10 rsIDs and the rest could never be refused.
    for panel in _novelty.NOVELTY_PANELS:
        for g in panel.get("genes") or []:
            add(g.get("rsid"), g.get("gene"))
    return out


def fetch(rsids: list[str]) -> dict[str, list[str]]:
    got: dict[str, list[str]] = {}
    for i in range(0, len(rsids), 40):
        chunk = [r[2:] for r in rsids[i:i + 40]]
        try:
            payload = json.load(urllib.request.urlopen(
                ESUMMARY + ",".join(chunk), timeout=60))["result"]
        except Exception as exc:            # network is not the test's business
            print(f"  batch at {i} failed: {exc}", file=sys.stderr)
            time.sleep(2)
            continue
        for key, rec in payload.items():
            if key == "uids":
                continue
            got["rs" + key] = [g["name"] for g in (rec.get("genes") or [])
                               if g.get("name")]
        time.sleep(0.5)                     # NCBI asks for <=3 req/sec
    return got


def record_release() -> None:
    """Say which release of dbSNP the table just written reflects: NCBI's own build and last-update time, read now (`tools/builders/table_release.py`; it writes
    `data/identifier_table_releases.json` and the matching block of `data/PROVENANCE.md`). The table itself is not touched."""
    sys.path.insert(0, str(ROOT))
    from tools.builders import table_release
    release, basis = table_release.ncbi_release("snp")
    table_release.record("data/rsid_gene_map.tsv", release, basis, builder="tools/builders/refresh_rsid_map.py")
    print(f"release of the source: {release}")

def main() -> int:
    claims = claimed_rsids()
    resolved = fetch(sorted(claims))
    missing = sorted(set(claims) - set(resolved))
    lines = ["rsid\tdbsnp_genes"]
    lines += [f"{r}\t{','.join(resolved[r])}" for r in sorted(resolved)]
    OUT.write_text("\n".join(lines) + "\n")
    record_release()
    print(f"wrote {OUT.relative_to(ROOT)}: {len(resolved)} of {len(claims)} rsIDs")
    if missing:
        print(f"unresolved ({len(missing)}): {', '.join(missing[:10])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
