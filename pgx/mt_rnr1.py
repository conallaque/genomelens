# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""MT-RNR1 and aminoglycosides: CPIC's phenotype called from the callset's mitochondrial contig (E-840, 2026-12-04).

Layer: L1 analysis (pgx). Consumer: `pgx.drug_phenotypes.call_all`, which hands every gene's call to the drug-database rows
(`report/pages/pgx.py`), so each aminoglycoside row marks CPIC's entry for this genome's phenotype; what the entry prints is the one display policy's
(`core/pgx_display_policy.py`: the pointer to the guideline by default).

WHAT THIS ADDS. The program already reads m.1555A>G, m.1494C>T and m.1095T>C from the BAM in `risk/mito_interpret.py` (a heteroplasmy-aware scan,
with its own aminoglycoside sentence, unchanged). A VCF or gVCF carries chrM too, and until now a run from a callset alone made no MT-RNR1 call.
This reads CPIC's variants from the callset and names CPIC's phenotype; it writes NO recommendation text: CPIC's own words for each phenotype are in
`data/cpic_cc0/drug_table.json` (CC0), and the display policy decides what of them the report prints.

THE RULE (CPIC MT-RNR1 diplotype table, `data/cpic_cc0/diplotype_tables.json`, McDermott 2022, PMID 34032273): a variant CPIC lists as increased risk
(m.1095T>C, m.1494C>T, m.1555A>G) gives "Increased risk of aminoglycoside-induced hearing loss"; a listed uncertain-risk variant gives "Uncertain risk";
the reference sequence or m.827A>G gives "Normal risk". Increased beats uncertain beats normal. Normal needs all three increased-risk positions READ
as reference at adequate evidence, because a position that could not be read is not a negative. Deletions CPIC lists (m.960C>del, m.961T>del) cannot be
asked of a single-base reader and are stated as not read. Positions are rCRS (GRCh38's chrM); a callset on UCSC hg19's chrM (a different sequence) is refused.
Heteroplasmy: a mitochondrial variant at a fraction below 1 is reported with its fraction; CPIC's table has no fraction threshold, so any detected
variant counts, and a low-fraction call is flagged (it may be noise or a lower dose of the variant, and the guideline does not say).
"""
from __future__ import annotations

import json
import re
from functools import lru_cache
from pathlib import Path
from typing import Any

_PATH = Path(__file__).resolve().parents[1] / "data" / "cpic_cc0" / "diplotype_tables.json"
GENE = "MT-RNR1"
METHOD = "CPIC MT-RNR1 allele table applied to the callset's mitochondrial contig"
INCREASED = "increased risk of aminoglycoside-induced hearing loss"
UNCERTAIN = "uncertain risk of aminoglycoside-induced hearing loss"
NORMAL = "normal risk of aminoglycoside-induced hearing loss"
_SNV = re.compile(r"^m\.(\d+)([ACGT])>([ACGT])$")
LOW_FRACTION = 0.5          # below this a detected variant is flagged as possibly noise or a minority population


@lru_cache(maxsize=1)
def _alleles() -> dict[str, str]:
    try:
        g = json.loads(_PATH.read_text())["genes"][GENE]["alleles"]
    except (OSError, ValueError, KeyError):
        return {}
    return {name: str(v.get("function") or "").strip().lower() for name, v in g.items()}


def cpic_snvs() -> list[dict[str, Any]]:
    """CPIC's single-base MT-RNR1 alleles as (name, rCRS position, reference, alternate, CPIC's function), and the names of those a base reader cannot ask."""
    out = []
    for name, fn in _alleles().items():
        m = _SNV.match(name)
        if m:
            out.append({"name": name, "pos": int(m.group(1)), "ref": m.group(2), "alt": m.group(3), "function": fn})
    return sorted(out, key=lambda r: r["pos"])


def unreadable() -> list[str]:
    return sorted(n for n in _alleles() if n != "Reference" and not _SNV.match(n))


def _entry(phenotype: str, code: str, **more: Any) -> dict[str, Any]:
    return {"gene": GENE, "method": METHOD, "cpic_source": "data/cpic_cc0/diplotype_tables.json", "phenotype": phenotype,
            "phenotype_code": code, "diplotype": None, **more}


def _no_call(reason: str, **more: Any) -> dict[str, Any]:
    return _entry("Indeterminate", "IND", reason=reason, **more)


def call(reader: Any) -> dict[str, Any]:
    """MT-RNR1's phenotype from the callset (an `EvidenceReader`), as a `drug_phenotypes` entry. Never raises for missing data: it says why there is no call."""
    from core.findings import EvidenceState
    snvs = cpic_snvs()
    if not snvs:
        return _no_call("CPIC's MT-RNR1 table is not available")
    if reader is None or not getattr(reader, "available", False):
        return _no_call("no callset covers the mitochondrial contig for this input (the BAM scan, where one ran, is reported separately)")
    contig = reader.resolve_contig("MT")
    if contig is None:
        return _no_call("this callset has no mitochondrial contig")
    if contig.lower().startswith("chr") and str(getattr(reader, "assembly", "")).upper() not in ("GRCH38", "HG38"):
        return _no_call("this callset's chrM is not on the rCRS sequence (UCSC hg19), so CPIC's positions do not apply")
    found, negatives, unread = [], [], []
    for r in snvs:
        ev = reader.at("MT", r["pos"], r["ref"], r["alt"])
        if ev.state == EvidenceState.POSITIVE:
            found.append({**r, "fraction": ev.allele_fraction, "genotype": ev.genotype})
        elif ev.state == EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE:
            negatives.append(r["name"])
        else:
            unread.append(r["name"])
    base = {"n_positions": len(snvs), "n_positions_read": len(snvs) - len(unread), "alleles_excluded_unread": sorted(unread + unreadable())}
    inc = [f for f in found if f["function"].startswith("increased")]
    unc = [f for f in found if f["function"].startswith("uncertain")]
    if inc or unc:
        top = inc or unc
        names = ", ".join(f"{f['name']}" + (f" (fraction {f['fraction']:.0%})" if f.get("fraction") is not None else "") for f in top)
        low = [f["name"] for f in top if f.get("fraction") is not None and f["fraction"] < LOW_FRACTION]
        res = _entry(INCREASED.capitalize() if inc else UNCERTAIN.capitalize(), "PM" if inc else "OTHER", diplotype=top[0]["name"],
                     variants=[{k: f[k] for k in ("name", "pos", "fraction", "genotype")} for f in found], **base)
        res["note"] = f"{names} read in the callset"
        if low:
            res["flag"] = (f"{', '.join(low)} seen at a fraction below {LOW_FRACTION:.0%}: CPIC's table has no fraction threshold, so it counts; "
                           "a low fraction may be noise or a minority of the cells' mitochondria")
        return res
    key_unread = [r["name"] for r in snvs if r["function"].startswith("increased") and r["name"] in unread]
    if key_unread:
        return _no_call(f"CPIC's increased-risk position(s) {', '.join(key_unread)} could not be read from this input, so a normal result cannot be stated", **base)
    return _entry(NORMAL.capitalize(), "NM", diplotype="Reference", **base,
                  note="none of CPIC's listed variants was found at the positions read; the three increased-risk positions were read as reference")


__all__ = ["GENE", "INCREASED", "NORMAL", "UNCERTAIN", "call", "cpic_snvs", "unreadable"]
