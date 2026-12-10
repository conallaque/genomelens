# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Dense genotypes at backbone positions, for runs-of-homozygosity on WGS.

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

THE PROBLEM THIS SOLVES. `risk.roh.detect_roh` needs a frame of genotyped
positions. A variant-only WGS callset cannot supply one: it lists only where
the sample DIFFERS from the reference, so the homozygous-reference stretches
that a run of homozygosity is actually MADE OF are exactly the rows it omits.
Feeding it straight in produces an empty frame, every chromosome falls below
`min_snps`, and F_ROH comes back 0.0000 having scanned nothing.

The tempting fix -- treat every backbone position with no variant row as
homozygous reference -- is worse than the bug. It converts "not sequenced",
"filtered out", "in a repeat the aligner could not place" and "genuinely
reference" into the same confident call, and it does so preferentially in
low-coverage regions, which manufactures homozygosity exactly where the data
is weakest. F_ROH would then be highest for the worst-sequenced samples.

So absence is resolved against EVIDENCE, never assumed:

    variant row present                  -> that genotype, MEASURED
    absent, inside the callable mask     -> HOM_REF, DERIVED (the producer
                                            asserts confident calls here, so
                                            absence is a positive assertion)
    absent, outside the callable mask    -> MISSING. Not homozygous. Not
                                            counted in the denominator.

The third case is the one that makes F_ROH honest. A position nobody looked
at contributes to neither numerator nor denominator, so the ratio stays a
statement about what was measured.

NO MASK MEANS NO DERIVED CALLS. Without a mask every absent position is
MISSING, and the caller finds out that the run is not assessable rather than
receiving a confident zero. That is the same refusal `detect_roh` already
makes, moved to where the evidence actually lives.

PRIVACY. This module reads whatever frame and mask it is handed. It opens no
files of its own and knows nothing about where a callset came from.
"""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

#: Provenance labels, as STRING LITERALS rather than an import.
#:
#: `core.marker_provenance.Provenance` carries exactly these values, and
#: importing it would be the natural thing to do -- but that module sits
#: inside the hormone subsystem's declared boundary, which has ONE permitted
#: production consumer (`wellness/bloodwork_ingest.py`) and a test that says in
#: as many words that the exemption "is one path, not an open door". Widening
#: an architectural boundary to save an import is a bad trade, so the two
#: values are written out and `tests/unit/test_roh_genotypes.py` asserts they
#: stay identical to the enum. The test may import what production may not.
_MEASURED = "measured"
_DERIVED = "derived"

#: Genotype written for a position the mask vouches for and no variant
#: contradicts. Two identical bases, so `_is_homozygous` counts it, and the
#: REF base is carried from the backbone rather than invented.
HOM_REF_FROM_MASK = "derived_hom_ref"


@dataclass(frozen=True)
class BackboneGenotyping:
    """The frame, plus what it is made of.

    The counts are not diagnostics. A frame that is 5% measured and 95%
    derived supports a very different F_ROH claim from one that is 60%
    measured, and a consumer that cannot see the difference will treat them
    alike.
    """

    frame: pd.DataFrame
    n_backbone: int
    n_measured: int
    n_derived_hom_ref: int
    n_missing: int

    @property
    def n_genotyped(self) -> int:
        return self.n_measured + self.n_derived_hom_ref

    @property
    def callable_fraction(self) -> float:
        """Share of backbone positions that resolved to a genotype at all.

        This is the honest denominator for F_ROH: Meyermans et al. (2020)
        call the marker-covered version `F_ROH,cov` precisely because using
        assembled length when only part of it was interrogated reports a
        number for territory nobody looked at.
        """
        return self.n_genotyped / self.n_backbone if self.n_backbone else 0.0

    def summary(self) -> dict:
        return {"n_backbone": self.n_backbone, "n_measured": self.n_measured,
                "n_derived_hom_ref": self.n_derived_hom_ref,
                "n_missing": self.n_missing,
                "n_genotyped": self.n_genotyped,
                "callable_fraction": self.callable_fraction}


def genotype_backbone(backbone: list[dict],
                      variants: pd.DataFrame | None,
                      mask=None,
                      chrom: str | None = None) -> BackboneGenotyping:
    """Resolve every backbone position to MEASURED, DERIVED or MISSING.

    `variants` is a variant-only frame indexed however the caller likes, but
    carrying `chrom`, `pos` and `genotype` columns. `mask` is a
    `core.callable_regions.CallableRegionMask` or None.

    Positions are matched on (chrom, pos) and NOT on rsID: a backbone is a
    list of coordinates, most of which have no clinically interesting rsID,
    and joining on a nullable identifier would silently drop them.
    """
    by_pos: dict[tuple[str, int], str] = {}
    if variants is not None and len(variants):
        need = {"chrom", "pos", "genotype"}
        missing_cols = need - set(variants.columns)
        if missing_cols:
            raise ValueError(
                f"variant frame lacks {sorted(missing_cols)}; without them a "
                f"position cannot be matched and every row would be silently "
                f"treated as absent")
        for c, p, g in zip(variants["chrom"].astype(str),
                           variants["pos"], variants["genotype"]):
            by_pos[(str(c).removeprefix("chr"), int(p))] = g

    rows = []
    n_measured = n_derived = n_missing = 0
    for m in backbone:
        c = str(m["chrom"]).removeprefix("chr")
        if chrom is not None and c != str(chrom).removeprefix("chr"):
            continue
        pos = int(m["pos"])
        gt = by_pos.get((c, pos))
        if gt is not None:
            rows.append({"chrom": c, "pos": pos, "genotype": gt,
                         "provenance": _MEASURED})
            n_measured += 1
            continue
        # No variant row. Absence is only informative where something
        # vouches for it.
        if mask is not None and mask.covers(c, pos):
            ref = m["ref"]
            rows.append({"chrom": c, "pos": pos, "genotype": f"{ref}{ref}",
                         "provenance": _DERIVED})
            n_derived += 1
        else:
            n_missing += 1          # deliberately NOT added to the frame

    frame = pd.DataFrame(rows, columns=["chrom", "pos", "genotype",
                                        "provenance"])
    return BackboneGenotyping(
        frame=frame,
        n_backbone=n_measured + n_derived + n_missing,
        n_measured=n_measured, n_derived_hom_ref=n_derived,
        n_missing=n_missing)
