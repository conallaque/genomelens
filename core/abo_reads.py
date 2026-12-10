# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ABO O-allele determinant (rs8176719) from the reads, when the variant file holds no record of it (P1, 2026-12-01; the project's request for ABO coverage at 4 of 4).

Layer: L1 (reads an attached alignment through `core.reads`). On GRCh37 and GRCh38 the reference carries the O (deleted) form, so an O/O person's variant file often has no record at all
here: a caller writes the functional allele, a 1-base C insertion on the plus strand, only where someone carries it. `o_allele_from_reads` counts the reads that carry exactly that
insertion at the insertion's anchor and turns the fraction into insertion copies, in bands with a gap between them:

    fraction <= 0.10  -> 0 copies (O/O)      0.25 <= fraction <= 0.75 -> 1 copy      fraction >= 0.85 -> 2 copies      anything else -> no call

It runs only when the frame holds no explicit dosage record (`core.locus_resolution.explicit_dosage_evidence`), only behind the depth and mapping-quality gates every read-level site screen
uses (`core.reads.assess_site`, twice the depth floor for an indel), and a site it cannot settle stays uncounted, with the counts as the reason. It never invents coverage.
"""
from __future__ import annotations

from types import SimpleNamespace
from typing import Any

RSID = "rs8176719"
#: the insertion's anchor (the 1-based base before the inserted C), from dbSNP's SPDI: GRCh38 NC_000009.12:133257521::C, GRCh37 NC_000009.11:136132908::C
ANCHOR = {"grch38": ("9", 133257521), "grch37": ("9", 136132908)}
INSERTED = "C"
ZERO_MAX, ONE_MIN, ONE_MAX, TWO_MIN = 0.10, 0.25, 0.75, 0.85
MIN_DEPTH = 10          # assess_site doubles it for an indel


def copies_from_fraction(fraction: float) -> int | None:
    if fraction <= ZERO_MAX:
        return 0
    if ONE_MIN <= fraction <= ONE_MAX:
        return 1
    if fraction >= TWO_MIN:
        return 2
    return None


def o_allele_from_reads(read_source: Any, snps_df, build: str | None) -> dict | None:
    """The reading at rs8176719 from the reads, or None when it is not needed (the file already answers the site) or cannot be asked (no alignment, an unknown build)."""
    from core.locus_resolution import explicit_dosage_evidence, resolve_locus
    from core.reads import assess_site
    if read_source is None or str(build or "").lower() not in ANCHOR:
        return None
    if snps_df is not None and explicit_dosage_evidence(resolve_locus(snps_df, RSID)):
        return None
    chrom, pos = ANCHOR[str(build).lower()]
    rec = SimpleNamespace(ref="N", alt="N" + INSERTED, vclass="insertion")
    st = assess_site(read_source, chrom, pos, rec, is_indel=True, min_depth=MIN_DEPTH, match_indel=True)
    out = {"rsid": RSID, "chrom": chrom, "pos": pos, "state": st["state"], "reason": st.get("reason", ""), "dosage": None,
           "effective_depth": st.get("effective_depth")}
    if st["state"] not in ("screened_negative", "alternate_observed"):
        return out
    try:
        ev = read_source.indel_support(chrom, pos, 1, expect_delta=1, expect_insert=INSERTED)
    except Exception as exc:                                  # a check that cannot run is never a reading
        out.update(state="not_assessable", reason=f"the insertion count could not run ({type(exc).__name__})")
        return out
    n, depth = int(ev["indel_reads"]), int(ev["depth"])
    if depth <= 0:
        out.update(state="not_covered", reason="no usable reads at the insertion")
        return out
    f = n / depth
    d = copies_from_fraction(f)
    out.update(insertion_reads=n, depth=depth, fraction=round(f, 3), dosage=d,
               reason=(f"{n} of {depth} reads carry the C insertion ({f:.0%}): {d} functional (non-O) allele(s)" if d is not None
                       else f"{n} of {depth} reads carry the C insertion ({f:.0%}), between the bands, so the reads do not settle it"))
    return out


def apply(snps_df, reading: dict | None):
    """The frame with the reading as rs8176719's row (source `wgs_reads`) when it settled the site; unchanged otherwise. A row already there (a reference block or an unreadable
    marker, never an explicit record, which would have stopped the reading) is replaced, not appended to."""
    import pandas as pd
    if snps_df is None or not reading or reading.get("dosage") is None:
        return snps_df
    row = pd.DataFrame({"chrom": [reading["chrom"]], "pos": [reading["pos"]], "genotype": [None], "alt_dosage": [reading["dosage"]], "source": ["wgs_reads"],
                        "depth": [reading.get("depth")]}, index=pd.Index([RSID], name=snps_df.index.name or "rsid"))
    keep = snps_df[snps_df.index != RSID]
    cols = list(dict.fromkeys(list(keep.columns) + list(row.columns)))
    out = pd.concat([keep.reindex(columns=cols), row.reindex(columns=cols)])
    out.attrs = dict(getattr(snps_df, "attrs", {}) or {})
    return out
