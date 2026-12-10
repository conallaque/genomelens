#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regenerate data/cpic_cc0/allele_frequencies.json: CPIC's per-population allele frequencies, clinical function and activity value for every
allele of the PGx genes this program calls.

WHY IT EXISTS (2026-11-29; the project's rule "show a calculated value with its label, never a refusal"). Two PGx values need population
frequencies: beside a normal call on a panel that cannot test every significant allele, the estimated chance that one of those untested alleles
is present (`pgx.frequencies.untested_chance`); and for a gene withheld as Indeterminate because a defining site was not typed, the expected
activity score weighted by how common the untyped alleles are (`pgx.frequencies.expected_activity`). A run never reaches a network, so the
frequencies are committed.

WHAT IT HOLDS. For each gene, every CPIC allele that has a frequency in at least one CPIC biogeographic group: its clinical function, its activity
value (where CPIC assigns one), and its frequency in each group, exactly as the CPIC database's `allele` endpoint reports them (the summary row of
CPIC's allele frequency table). Public aggregate data, CC0; no person's genotype.

    python3 -m tools.builders.build_cpic_allele_frequencies          # fetch and rewrite (network: api.cpicpgx.org, one request per gene)
"""
from __future__ import annotations

import datetime as _dt
import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "cpic_cc0" / "allele_frequencies.json"
SERVER = "https://api.cpicpgx.org/v1"
GENES = ("CYP2D6", "CYP2C19", "CYP2C9", "CYP3A5", "TPMT", "NUDT15", "SLCO1B1", "UGT1A1", "DPYD")


def _get(gene: str) -> list[dict]:
    url = f"{SERVER}/allele?genesymbol=eq.{gene}&select=name,clinicalfunctionalstatus,activityvalue,frequency"
    for attempt in range(5):
        req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "genomelens-builder"})
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception:                      # a rate limit or a dropped connection: wait and try again
            time.sleep(5 * (attempt + 1))
    raise SystemExit(f"CPIC did not answer for {gene} after five tries")


def build(only: tuple[str, ...] | None = None) -> dict:
    genes: dict[str, dict] = {}
    groups: set[str] = set()
    for gene in (only or GENES):
        alleles = {}
        for a in sorted(_get(gene), key=lambda x: x["name"]):
            freq = {g: round(float(f), 8) for g, f in (a.get("frequency") or {}).items() if f is not None}
            if not freq:
                continue
            groups.update(freq)
            alleles[a["name"]] = {"function": a.get("clinicalfunctionalstatus") or "",
                                  "activity": a.get("activityvalue"),
                                  "frequency": dict(sorted(freq.items()))}
        genes[gene] = alleles
    return {"provenance": {
        "source": f"{SERVER}/allele (CPIC database; the summary row of each gene's CPIC allele frequency table)",
        "license": "CC0 1.0 (CPIC data)",
        "attribution": "Clinical Pharmacogenetics Implementation Consortium (CPIC), cpicpgx.org",
        "retrieved": _dt.date.today().isoformat(),
        "groups": sorted(groups),
        "builder": "tools/builders/build_cpic_allele_frequencies.py"},
        "genes": genes}


def merge(only: tuple[str, ...]) -> dict:
    """Add (or refresh) the named genes in the file as it stands; every other gene keeps the figures it has. The date each merged gene was fetched is recorded beside the file's own."""
    old = json.loads(OUT.read_text())
    new = build(only)
    prov = dict(old["provenance"])
    prov["groups"] = sorted(set(prov.get("groups") or []) | set(new["provenance"]["groups"]))
    prov["merged_genes"] = {**(prov.get("merged_genes") or {}), **{g: new["provenance"]["retrieved"] for g in only}}
    return {"provenance": prov, "genes": {**old["genes"], **new["genes"]}}


if __name__ == "__main__":
    import sys
    only = tuple(a for a in sys.argv[1:] if not a.startswith("--"))
    data = merge(only) if only else build()          # `python3 -m tools.builders.build_cpic_allele_frequencies CYP2B6` adds one gene and leaves the others as they are
    OUT.write_text(json.dumps(data, indent=1, sort_keys=False) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)}: " + ", ".join(f"{g} {len(a)}" for g, a in data["genes"].items()))
