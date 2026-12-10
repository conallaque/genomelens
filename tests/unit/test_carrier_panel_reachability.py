# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every screened carrier-panel entry is reachable from a variant-only VCF that carries no rsIDs, or is declared unresolved (lane B, phase 3).

THE BLOCKER THIS CLOSES (open_blockers ACCESSOR_LAYER_BYPASSES_THE_CALLABLE_MASK, its "precondition that blocks a clean fix"). It said 18 of 48 panel entries had no
coordinate, so no mask, back-fill or rsID-keyed service could reach them, and a whole-genome callset without rsIDs reported them untested. The registry places the
single-base entries now (`data/rsid_grch38_coordinates.tsv`), and `data/carrier_coordinates.tsv` holds the indels' canonical keys. This pins the property, so a new
panel entry that no coordinate reaches fails here instead of silently reading "untested" on a genome. SYNTHETIC VCF: one heterozygous call at each position; no genome is read.
"""
from __future__ import annotations

import pandas as pd

from core import assay
from core import carrier_variants as cv
from core.genome_input import _carrier_position_map, enrich_and_profile_vcf
from core.rsid_coordinates import lookup
from risk.carrier import analyze_carriers

VCF_HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"


def _screened():
    return [e for e in cv.CARRIER_VARIANTS if e.get("panel_status") not in cv._NOT_SCREENED_STATUSES]


def _classify(entry):
    """How a screened entry is reached: ("registry_snv", chrom, pos, ref, alt), "indel_key", or the declared gap it is in, or None for an unreachable entry."""
    pa = str(entry["pathogenic_allele"]).upper()
    if pa == "UNRESOLVED":
        return "declared_unresolved"
    if len(pa) != 1:
        return "indel_key" if entry["rsid"] in {getattr(r, "rsid", "") for r in _carrier_position_map().values()} else None
    c = lookup(entry["rsid"])
    if not c or not c.chrom or not c.pos:
        return None
    ref = (c.ref or "").upper()
    alts = [a.strip().upper() for a in (c.alt or "").split(",") if a.strip()]
    if len(ref) == 1 and pa == ref:
        return "reference_allele_is_the_risk_allele"          # counted from a block or a genotype, never from an ALT dosage (`allele_dose`)
    if len(ref) == 1 and pa in alts:
        return ("registry_snv", str(c.chrom), int(c.pos), ref, pa)
    return None


def test_no_screened_entry_is_unreachable():
    unreachable = [f"{e['rsid']} {e['gene']} {e['variant']}" for e in _screened() if _classify(e) is None]
    assert not unreachable, f"no coordinate reaches these entries on a genome whose VCF has no rsIDs: {unreachable}"


def test_a_variant_only_vcf_without_rsids_reaches_every_registry_placed_single_base_entry(tmp_path):
    placed = {e["rsid"]: _classify(e) for e in _screened()}
    placed = {k: v for k, v in placed.items() if isinstance(v, tuple)}
    assert len(placed) >= 30, "vacuous: the registry places most of the panel's single-base entries"
    rows = sorted(v[1:] for v in placed.values())
    vcf = tmp_path / "no_rsids.vcf"
    vcf.write_text(VCF_HEAD + "".join(f"{c}\t{p}\t.\t{r}\t{a}\t50\tPASS\t.\tGT:DP\t0/1:30\n" for c, p, r, a in rows))
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    empty.index.name = "rsid"
    empty.attrs["build"] = "grch38"
    assay.stamp(empty, assay.WGS)
    frame, _profile = enrich_and_profile_vcf(empty, str(vcf), "grch38")
    result = analyze_carriers(frame)
    found = {r["rsid"] for r in result["carriers"] + result["affected"]}
    assert found == set(placed), f"written but not found as carriers: {sorted(set(placed) - found)}"
