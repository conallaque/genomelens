# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""When a variants-only whole-genome VCF may be read as "no record means most likely reference" (lane B (2), ledger E-912/E-913/E-916, 2026-12-06).

A variants-only VCF writes a record only where the genome differs from the reference, so a locus with no record is most likely reference. That is an ESTIMATE: nothing in the file (no reference block,
no depth) confirms it. It is made only for a sequence-scope input (never an array, an exome, a panel or an excerpt) and only when the FILE shows genome-wide calling: autosomal records on several
chromosomes, no reference blocks, passing the caller's filter, at usable depth. The PGx estimate (`pgx/definition_calls.py`) and the report's callability sections (`core/qc.py`, `core/panel_callability.py`,
`report/pages/qc.py`) all ask this one question, so they cannot disagree.

Layer: core.
"""
from __future__ import annotations

from typing import Any

ASSUME_MIN_CONTIGS, ASSUME_CONTIG_RECORDS, ASSUME_SAMPLE_PER_WINDOW = 3, 10, 100
WINDOW_FRACTIONS = (0.0, 0.25, 0.5, 0.75)
ASSUME_MIN_PASS, ASSUME_MIN_MEDIAN_DP = 0.8, 10
NOT_WGS_SCOPES = ("WES", "PANEL", "VCF_EXCERPT")
AUTOSOMES = {str(i) for i in range(1, 23)}
_CACHE: dict[tuple, str | None] = {}


def scope_blocker(snps_df: Any) -> str | None:
    """None when the frame's assay is a whole-genome sequence callset; otherwise why not."""
    from core import assay
    if snps_df is None or assay.assay_of(snps_df) != assay.WGS:
        return "the input is not stamped as a sequencing callset"
    basis = str(getattr(snps_df, "attrs", {}).get(assay.ATTR_BASIS, "")).upper()
    if any(f"DECLARED {x}" in basis for x in NOT_WGS_SCOPES):
        return f"the declared scope is not whole-genome ({basis.lower()})"
    return None


def file_blocker(reader: Any) -> str | None:
    """None when the file itself shows genome-wide variants-only calling: autosomal records on several chromosomes, no reference blocks, passing the filter, at usable depth."""
    key = (getattr(reader, "path", id(reader)), "file")
    if key in _CACHE:
        return _CACHE[key]
    vf = getattr(reader, "_vf", None)
    out: str | None = None
    if vf is None:
        out = "the file could not be read"
    else:
        contigs, blocks, passing, total, dps = 0, 0, 0, 0, []
        try:
            for c in vf.header.contigs:
                if str(c).replace("chr", "") not in AUTOSOMES:
                    continue
                length = vf.header.contigs[c].length or 0
                seen = 0
                for frac in WINDOW_FRACTIONS:                 # windows along the chromosome, not only its telomere, where a caller's low-confidence calls crowd
                    start = int(length * frac)
                    for r in vf.fetch(str(c), start, length or None):
                        seen += 1
                        if [a for a in (r.alts or ()) if not a.startswith("<")]:
                            if "RefCall" in r.filter:         # DeepVariant's own "this site is reference" record: neither a pass nor a failure of the calling
                                continue
                            total += 1
                            passing += int(not r.filter or len(r.filter) == 0 or "PASS" in r.filter)
                            dp = r.samples[0].get("DP") if r.samples else None
                            if dp is not None:
                                dps.append(int(dp))
                        else:
                            blocks += 1
                        if seen % ASSUME_SAMPLE_PER_WINDOW == 0:
                            break
                contigs += int(seen >= ASSUME_CONTIG_RECORDS)
        except (ValueError, OSError):
            out = "the file could not be read by region"
        if out is None:
            dps.sort()
            if blocks:
                out = "the file carries reference blocks, so a site with no record was not covered"
            elif contigs < ASSUME_MIN_CONTIGS:
                out = f"records on only {contigs} autosome(s): this does not look like a whole-genome callset"
            elif passing < ASSUME_MIN_PASS * max(total, 1):
                out = "too many records in the file failed the caller's filter"
            elif dps and dps[len(dps) // 2] < ASSUME_MIN_MEDIAN_DP:
                out = f"the file's median depth {dps[len(dps) // 2]} is below {ASSUME_MIN_MEDIAN_DP}"
    _CACHE[key] = out
    return out


def blocker(reader: Any, snps_df: Any) -> str | None:
    """None when absent loci of this file may be read as most likely reference; else the reason they may not."""
    return scope_blocker(snps_df) or file_blocker(reader)
