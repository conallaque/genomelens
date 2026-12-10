# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pooled copy number of the tryptase genes TPSAB1 and TPSB2 from read depth (G3 H-31, second half, 2026-12-03). ESTIMATED and UNVALIDATED.

Layer: core. Hereditary alpha-tryptasemia is an extra copy of the alpha-tryptase-encoding sequence at TPSAB1 (data/allergy/registry.json: it asks for ddPCR and says no validated short-read method was found). This reads what depth can say: the confidently
or not mapped reads over TPSAB1 and TPSB2 TOGETHER (the genes are near-identical, so the aligner places a read at either and only the pool is meaningful), against unique-sequence windows 2 to 8 megabases away on chromosome 16, then divided by the median ratio of eight public genomes. A usual genome has four copies of the
pool (two of each gene); each extra copy adds a quarter. The state is one of four, five, six or more, two or fewer (consistent with), inconclusive, or not assessable.

WHAT IT DOES NOT SAY. It cannot tell alpha from beta: five or more copies is consistent with an extra alpha-tryptase copy and not specific for it, and a TPSB2 deletion hides one. No public sample with a known tryptase copy number was found, so the thresholds
are the copy-number arithmetic and nothing has been checked against a truth. The registry row and its text are unchanged; this appears beside it.
"""
from __future__ import annotations

from core.gene_depth import control_density
from core.provenance_labels import ESTIMATED

#: GRCh38 gene spans (Ensembl release lookup, 2026-12-03): TPSAB1 chr16:1,239,266-1,242,555 (plus strand), TPSB2 chr16:1,227,272-1,233,725 (minus strand)
SPANS = {"TPSAB1": (1_239_266, 1_242_555), "TPSB2": (1_227_272, 1_233_725)}
CHROM = "16"
MIN_EXPECTED_READS = 1_500
#: The raw pooled ratio of an unselected genome is NOT one: on eight public genomes it ran 1.10 to 1.34 (median 1.234), because the reference holds fewer copies of this sequence than a typical genome, so reads that belong to
#: the pool pile onto it. The estimate is therefore read RELATIVE to that median (about 4 to 6% of Europeans carry an extra alpha copy, so the median is a four-copy genome). The baseline comes from the same public genomes that
#: show the spread, so it is a calibration, not a validation (validation/tryptase_pooled_depth_2026-12-03.json).
BASELINE_RATIO = 1.234
BASELINE_N = 8
VALIDATION_NOTE = "no public sample with a known copy number was found (the registry asks for ddPCR), so this is not validated against any truth; the bands are the arithmetic of one quarter per copy"
STATE_WORDS = {"two_or_fewer_consistent": "two or fewer copies", "four_copies_consistent": "four copies (the usual: two of each gene)", "five_copies_consistent": "five copies", "six_or_more_consistent": "six or more copies"}


def estimate(source, *, min_mq: int = 0) -> dict:
    """The pooled estimate for an attached alignment, or a not-assessable record that says why."""
    base = {"label": ESTIMATED, "validated": False, "validation_note": VALIDATION_NOTE, "genes": list(SPANS)}
    from core.read_build import source_refusal
    wrong_build = source_refusal(source, what="the spans and the baseline ratio are GRCh38 (the reference holds a different number of copies of this sequence on GRCh37, and no GRCh37 baseline has been measured; ledger E-790)")
    if wrong_build:
        return {**base, "state": "not_assessable", "reason": wrong_build}
    mid = sum(sum(v) for v in SPANS.values()) // (2 * len(SPANS))
    try:
        n_pool = sum(source.read_count(CHROM, lo - 1, hi, min_mq) for lo, hi in SPANS.values())
        ctl, n_ctl = control_density(source, CHROM, mid, min_mq)
    except (OSError, ValueError, KeyError, RuntimeError, AttributeError) as exc:
        return {**base, "state": "not_assessable", "reason": f"the read counts could not be made ({type(exc).__name__})"}
    span = sum(hi - lo + 1 for lo, hi in SPANS.values())
    if ctl is None:
        return {**base, "state": "not_assessable", "reason": f"only {n_ctl} usable control windows: the read depth around the genes is too thin or too uneven"}
    if ctl * span < MIN_EXPECTED_READS:
        return {**base, "state": "not_assessable", "reason": f"read depth too thin: about {ctl * span:.0f} reads expected over the two genes at four copies (at least {MIN_EXPECTED_READS} are needed)"}
    raw = (n_pool / span) / ctl
    ratio = raw / BASELINE_RATIO
    copies = 4.0 * ratio
    # bands around each whole count (one quarter per copy), with a gap between neighbors so a ratio between two counts is never rounded to one
    state = ("two_or_fewer_consistent" if ratio <= 0.625 else "four_copies_consistent" if 0.875 <= ratio <= 1.125 else "five_copies_consistent" if 1.19 <= ratio <= 1.31 else
             "six_or_more_consistent" if ratio >= 1.44 else "inconclusive")
    out = {**base, "state": state, "ratio": round(ratio, 3), "raw_ratio": round(raw, 3), "baseline": BASELINE_RATIO, "copies_estimate": round(copies, 2), "pool_reads": int(n_pool), "pool_span": span, "control_windows": n_ctl}
    if state == "inconclusive":
        out["statement"] = (f"Read depth over TPSAB1 and TPSB2 together is {ratio:.2f} of the usual for this region (raw {raw:.2f} against a median of {BASELINE_RATIO} on {BASELINE_N} public genomes), about {copies:.1f} copies of the pool: between the bands that say four or five, so no copy number is given. "
                            "The pool cannot tell alpha from beta, and the estimate is not validated.")
    else:
        out["statement"] = (f"Estimated: read depth over TPSAB1 and TPSB2 together is {ratio:.2f} of the usual for this region (raw {raw:.2f}; median {BASELINE_RATIO} on {BASELINE_N} public genomes), consistent with {STATE_WORDS[state]} of the two genes pooled. It cannot tell alpha from beta: five or more copies is consistent with "
                            "an extra alpha-tryptase copy (hereditary alpha-tryptasemia) and not specific for it, and a TPSB2 deletion would hide one. This estimate is not validated against a known copy number; a ddPCR assay settles it.")
    return out
