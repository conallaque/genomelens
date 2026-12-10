# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What the genome says at an ancestry-informative marker, asked of the canonical locus layer.

THE DEFECT THIS CLOSES (open_blockers: LOCAL_ANCESTRY_VARIANT_ONLY_REFERENCE_BIAS). Every ancestry consumer tested
`rsid in snps_df.index` and then read the row's genotype STRING. Both halves drop the same loci on a sequence callset:

  * a variant-only VCF has no row at a position where the person is homozygous reference, so the AIM is skipped;
  * a gVCF back-fills that position as a row carrying `genotype=None, alt_dosage=0`, so the AIM is skipped again --
    the row is there and has no string to count.

What survives is the set of AIMs at which the person carries an alternate allele. Ancestry is then estimated from a
subsample enriched for non-reference genotypes, and the result reads `available: True`, so it looks measured. A skipped
marker and a marker the person is reference at were indistinguishable downstream.

`core.locus_resolution.allele_dose` already separates them: an explicit string is counted, a reference block is oriented
against the canonical GRCh38 reference base, and a producer-vouched callable-region mask turns silence into evidence.
This module asks it, and adds the one thing a per-AIM answer cannot: a SYMMETRY rule for variant-only callsets.

THE SYMMETRY RULE. On a callset with no reference blocks (`attrs["variant_only_callset"]`), an AIM may enter the
estimate only if its ABSENCE would also have resolved to evidence (a coordinate the mask covers and vouches for). Without
that, a marker the person carries is kept and the same marker, had they been reference there, is dropped: the surviving
set is conditioned on carrying an alternate allele, exactly the bias being removed. So an AIM that fails the test is
excluded whether or not a row happens to be present, and the exclusion is counted. No threshold is invented: the rule is a
property of the evidence, not of how many markers are left. If none is eligible the estimate is refused.

On any other input (a genotyping array, a gVCF with reference blocks) behavior is the previous behavior plus the two
rows the old reader could not see: a reference-block AIM is read, and every AIM is accounted for in `aim_coverage`.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass

import pandas as pd


@dataclass(frozen=True)
class AimEvidence:
    rsid: str
    dose: int | None            # copies of the effect allele; None = not assessed
    source: str                 # "explicit" | "refblock" | "region_mask" | "none"
    reason: str                 # why `dose` is None; "" when assessed
    eligible: bool              # False = excluded to keep a variant-only sample symmetric
    chrom: str | None = None
    pos: int | None = None

    @property
    def usable(self) -> bool:
        return self.dose is not None and self.eligible


def is_variant_only(snps_df) -> bool:
    """True when the callset carries no reference blocks, so absence of a row is not evidence of reference."""
    try:
        return bool((getattr(snps_df, "attrs", {}) or {}).get("variant_only_callset"))
    except (AttributeError, TypeError, ValueError):
        return False


def absence_frame(snps_df) -> pd.DataFrame:
    """An empty frame carrying `snps_df`'s attrs (build, assay, sex), for asking what silence would have meant."""
    df = pd.DataFrame(columns=list(getattr(snps_df, "columns", ())))
    df.index.name = "rsid"
    try:
        df.attrs.update(dict(getattr(snps_df, "attrs", {}) or {}))
    except (TypeError, ValueError):
        pass
    return df


def _place(snps_df, rsid):
    """Chromosome and position: the row's own where it has them, else the canonical GRCh38 registry's."""
    chrom = pos = None
    if rsid in getattr(snps_df, "index", ()):
        row = snps_df.loc[rsid]
        if isinstance(row, pd.DataFrame):
            row = row.iloc[0]
        chrom, pos = row.get("chrom"), row.get("pos")
    try:
        pos = int(pos) if pos is not None and str(pos) not in ("", "nan", "None") else None
    except (TypeError, ValueError):
        pos = None
    if chrom is None or str(chrom) in ("", "nan", "None") or pos is None:
        try:
            from core.rsid_coordinates import lookup
            c = lookup(rsid)
            if c is not None:
                chrom, pos = str(c.chrom), int(c.pos)
        except (ImportError, OSError, ValueError, csv.Error):
            pass
    if chrom is None or str(chrom) in ("", "nan", "None"):
        return None, pos
    return str(chrom), pos


def resolve_aim(snps_df, rsid: str, effect_allele: str, *, explicit_dose: int | None = None,
                _absent=None) -> AimEvidence:
    """Dose of `effect_allele` at `rsid`, its evidence, and whether it may enter a variant-only estimate.

    `explicit_dose` lets a caller that already read the row's genotype STRING with its own strand logic (the chip
    heuristic) keep that reading; the evidence layer is asked only where that left no dose.
    """
    from core.locus_resolution import allele_dose

    chrom, pos = _place(snps_df, rsid)
    eligible = True
    if is_variant_only(snps_df):
        absent = _absent if _absent is not None else absence_frame(snps_df)
        eligible = bool(allele_dose(absent, rsid, effect_allele).callable)

    if explicit_dose is not None:
        return AimEvidence(rsid, int(explicit_dose), "explicit", "", eligible, chrom, pos)

    ad = allele_dose(snps_df, rsid, effect_allele)
    if ad.callable:
        return AimEvidence(rsid, int(ad.dose), str(ad.source), "", eligible, chrom, pos)
    return AimEvidence(rsid, None, "none", str(ad.reason), eligible, chrom, pos)


def summarize(evidences: list[AimEvidence], snps_df) -> dict:
    """The accounting a consumer must print: every panel AIM is assessed, excluded for symmetry, or not assessed."""
    n_panel = len(evidences)
    assessed = [e for e in evidences if e.dose is not None]
    used = [e for e in assessed if e.eligible]
    excluded = [e.rsid for e in assessed if not e.eligible]
    by_source: dict[str, int] = {}
    for e in used:
        by_source[e.source] = by_source.get(e.source, 0) + 1
    return {
        "n_panel": n_panel,
        "n_assessed": len(used),
        "n_excluded_for_symmetry": len(excluded),
        "excluded_for_symmetry": excluded,
        "n_not_assessed": n_panel - len(assessed),
        "not_assessed": {e.rsid: e.reason for e in evidences if e.dose is None},
        "assessed_by_source": by_source,
        "variant_only_callset": is_variant_only(snps_df),
        "assessable_fraction": round(len(used) / n_panel, 3) if n_panel else 0.0,
    }


def refusal_reason(summary: dict) -> str | None:
    """Why no estimate may be made, or None. Refuses only when nothing usable remains."""
    if summary["n_assessed"] > 0:
        return None
    if summary["variant_only_callset"]:
        return ("A variant-only callset records only positions where the person differs from the reference, so a "
                "marker's absence is not evidence they are reference there, and no panel marker has a coordinate that "
                "a callable-region mask covers (--callable-regions). Estimating ancestry from the markers that happen "
                "to be recorded would measure which ones carry an alternate allele, not ancestry.")
    return "No ancestry-informative marker was assessable in this file."
