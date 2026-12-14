# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A context line under a homozygous pathogenic finding that lies inside a long run of homozygosity, when an installed evidence pack says the condition needs two affected copies.

Layer: report. Context only: it never creates or changes a call, a status, a bucket or a headline, and carries no economic value. It returns "" unless ALL of these hold: ROH was assessed
for this input; the finding is a homozygous, non-VUS autosomal variant; it lies inside a called run of at least `LONG_ROH_MB` (the class that follows recent parental relatedness,
Kirin 2010, PMID 21085596); and Gene2Phenotype or GenCC (optional packs, `core/evidence_packs.py`) is installed and lists the gene as biallelic or autosomal recessive with no monoallelic
or dominant entry for the same gene (a gene with both kinds of entry is left alone: the finding's own condition is not matched to an entry here). Without the packs the page is the
page it was before.
"""
from __future__ import annotations

from core import evidence_packs as EP
from report.components.html import _esc
from risk.roh import CHROM_LENGTHS_MB, LONG_ROH_MB, was_assessed

_RECESSIVE_G2P = "biallelic"
_DOMINANT_G2P = "monoallelic"
_GENCC_RECESSIVE = "autosomal recessive"
_GENCC_DOMINANT = ("autosomal dominant", "semidominant", "x-linked", "y-linked")


def containing_run(roh_result: dict | None, chrom: str, pos: int) -> dict | None:
    """The longest called run of at least `LONG_ROH_MB` that holds the position, or None."""
    if not roh_result or not was_assessed(roh_result):
        return None
    c = str(chrom).removeprefix("chr")
    if c not in CHROM_LENGTHS_MB:
        return None
    hits = [x for x in roh_result.get("runs") or () if str(x.get("chrom")) == c and float(x.get("length_mb") or 0.0) >= LONG_ROH_MB
            and int(x["start_bp"]) <= int(pos) <= int(x["end_bp"])]
    return max(hits, key=lambda x: x["length_mb"]) if hits else None


def recessive_sources(gene: str) -> list[str]:
    """The installed packs that list the gene as needing two affected copies, [] when none does or any pack lists it with a monoallelic mode."""
    named: list[str] = []
    dominant = False
    if EP.installed("g2p"):
        rows = EP.g2p_for(gene)
        if any(_RECESSIVE_G2P in str(r.get("allelic_requirement", "")).lower() for r in rows):
            named.append("Gene2Phenotype")
        dominant = dominant or any(_DOMINANT_G2P in str(r.get("allelic_requirement", "")).lower() for r in rows)
    if EP.installed("gencc"):
        modes = [str(m).lower() for r in EP.gencc_for(gene) for m in r.get("moi") or ()]
        if any(_GENCC_RECESSIVE in m for m in modes):
            named.append("GenCC")
        dominant = dominant or any(d in m for m in modes for d in _GENCC_DOMINANT)
    return [] if dominant else named


def homozygous_in_roh(finding: dict, roh_result: dict | None) -> dict | None:
    """The long run that holds a homozygous, non-VUS finding in a gene the installed packs list as recessive, else None (ROH not assessed is None, never a run)."""
    if not roh_result or finding.get("zygosity") != "homozygous" or finding.get("is_vus"):
        return None
    run = containing_run(roh_result, finding.get("chrom", ""), finding.get("pos", 0))
    if run is None or not recessive_sources(str(finding.get("gene") or "")):
        return None
    return run


def family_planning_triggers(clinical_variants_result: dict | None, roh_result: dict | None) -> list[dict]:
    """The findings of this run that bear on family planning: a recessive carrier finding, or a homozygous recessive finding inside a long run of homozygosity (owner, 2026-12-13).
    Each is {"gene", "label", "kind"}; [] when the run identifies none. A carrier finding counts whether or not ROH was assessed; the homozygous-in-a-run kind needs it."""
    out: list[dict] = []
    for f in (clinical_variants_result or {}).get("findings") or ():
        if f.get("is_vus"):
            continue
        gene = str(f.get("gene") or "")
        if f.get("category") == "carrier" or (f.get("recessive_carrier_of") and f.get("zygosity") == "heterozygous"):
            out.append({"gene": gene, "label": f"a recessive carrier finding in {gene}", "kind": "carrier"})
        elif homozygous_in_roh(f, roh_result) is not None:
            out.append({"gene": gene, "label": f"a homozygous recessive finding in {gene} inside a run of homozygosity", "kind": "homozygous_in_roh"})
    return out


def homozygous_in_roh_html(finding: dict, roh_result: dict | None) -> str:
    run = homozygous_in_roh(finding, roh_result)
    if run is None:
        return ""
    sources = recessive_sources(str(finding.get("gene") or ""))
    return ('<div class="ev-pack ev-roh" style="margin-top:5px;color:#5b6673;font-size:.8em;line-height:1.45">'
            f'Both copies are affected at this position, inside a {run["length_mb"]:.1f} Mb stretch where the two copies match, which usually means both were inherited from one shared '
            f'ancestor. {_esc(" and ".join(sources))} list this gene as needing two affected copies. Context only: it does not change this finding or its status.</div>')
