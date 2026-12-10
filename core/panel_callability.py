# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Per-panel locus callability, measured against the real panels and a real frame.

`core/panel_coverage.py` defines how to account for a panel honestly -- the
denominator is what the panel ASKED for, and an unresolved locus is typed by
WHY it is unresolved. Nothing in production called it. This is the bridge:
it walks the actual panel definitions, resolves every requested locus through
the canonical accessor, and returns one `PanelCoverage` per module.

WHY IT IS REPORTED SEPARATELY FROM QC. A sequencing-quality grade answers
"how good is this file". Panel callability answers "how much of what we
wanted to ask could this file answer". They are different questions with
different failure modes, and collapsing them is how a run reported
"QC: Excellent, callability 100%" on the same page as "not tested on this
chip". A 30x genome can be flawless input and still leave a panel half
unanswered, because the gap is in a coordinate table or a panel definition
rather than in the sequencing.
"""
from __future__ import annotations

import logging

from core.panel_coverage import LocusOutcome, PanelCoverage, Resolution

logger = logging.getLogger(__name__)

#: Maps a `core.locus_resolution` state onto a coverage Resolution.
_STATE_MAP = {
    "explicit_alt": Resolution.EXPLICIT_VARIANT,
    "explicit_hom_ref": Resolution.EXPLICIT_HOM_REF,
    "reference_block_hom_ref": Resolution.REFERENCE_BLOCK_HOM_REF,
    "mask_confident_hom_ref": Resolution.MASK_CONFIDENT_HOM_REF,
    "insufficient_coverage": Resolution.LOW_QUALITY,
    "missing": Resolution.NO_COVERAGE,
}


def _panels() -> dict[str, list[str]]:
    """Every deterministic rsID panel GenomeLens asks about.

    Built lazily and defensively: a module that fails to import must cost its
    own row, not the whole report.
    """
    out: dict[str, list[str]] = {}

    def add(name, fn):
        try:
            loci = sorted({str(r) for r in fn() if r})
            if loci:
                out[name] = loci
        except Exception as exc:     # importing a panel module can fail any way; it costs only that panel
            logger.warning("reading the %s panel's loci failed (%s: %s); that panel is left out of the "
                           "callability table", name, type(exc).__name__, exc)

    def _prs():
        from risk.prs import PRS_PANELS
        return {v["rsid"] for p in PRS_PANELS.values() for v in p["variants"]}

    def _phewas():
        from risk.phewas import PHEWAS_TRAITS
        return {r[0] for t in PHEWAS_TRAITS.values() for r in t["variants"]}

    def _pgx():
        from pgx.core import GENES
        return {v["rsid"] for g in GENES.values() for v in g["variants"]}

    def _abo():
        from wellness.blood_type import _ABO_MARKERS, _RHD_TAG_SNPS
        return set(_ABO_MARKERS) | set(_RHD_TAG_SNPS)

    def _supplements():
        from wellness.supplements import _KEY_RULE_SNPS
        return {r[0] for r in _KEY_RULE_SNPS}

    def _bioage():
        from wellness.genetic_age import LONGEVITY_VARIANTS
        return {v[0] for v in LONGEVITY_VARIANTS}

    def _ydna():
        from ancestry.y_haplogroup import HAPLOGROUP_TREE

        def walk(node):
            got = {m[1] for m in node.get("markers", []) if m[1]}
            for child in node.get("children", []):
                got |= walk(child)
            return got

        return walk(HAPLOGROUP_TREE)

    add("PGx", _pgx)
    add("PRS/PGS", _prs)
    add("PheWAS", _phewas)
    add("Y-DNA", _ydna)
    add("ABO / blood type", _abo)
    add("Supplements", _supplements)
    # NOT "Biological age". `_bioage` counts LONGEVITY GENOTYPE LOCI, and a
    # row reading "Biological age  100.0%  9/9" beside an unavailable
    # PhenoAge told the reader the clinical calculation had succeeded when
    # it had not run at all. Levine Phenotypic Age is computed from blood
    # biomarkers, not from these variants, and its completeness is reported
    # by `biological_age_unavailable` in the bloodwork result.
    add("Genetic longevity proxy", _bioage)
    return out


def _y_position_fallback(snps_df, rsid: str, obs):
    """A Y-tree marker the file answered at its POSITION (G3 D-A-518, 2026-12-03): the Y back-fill keys its rows "Y:<pos>", not by rsID, so a lookup by rsID read every such marker as "no coverage" on a genome
    whose Y haplogroup resolved from those very rows. The rsID's own position (GRCh38, and the GRCh37 original for a file in that build) is tried; the first row that answers stands."""
    from core.locus_resolution import resolve_locus
    from core.rsid_coordinates import lookup
    from core.y_reference import y_key
    c = lookup(rsid)
    if c is None or str(c.chrom).upper() not in ("Y", "24"):
        return obs
    positions = [int(c.pos or 0)] + ([int(c.original_pos or 0)] if str(getattr(c, "original_pos", "")).isdigit() else [])
    for p in positions:
        alt = resolve_locus(snps_df, y_key(p))
        if alt.state != "missing":
            return alt
    return obs


def _resolve_one(snps_df, rsid: str) -> LocusOutcome:
    from core.locus_resolution import NO_CALL, resolve_locus
    from core.rsid_coordinates import lookup

    obs = resolve_locus(snps_df, rsid)
    from_y_row = False
    if obs.state == "missing":
        _y = _y_position_fallback(snps_df, rsid, obs)
        from_y_row, obs = _y is not obs, _y

    from core.locus_resolution import explicit_dosage_evidence
    if obs.state == NO_CALL and explicit_dosage_evidence(obs):
        # AN EXPLICIT RECORD WHOSE DOSAGE IS THE CALL (P1, 2026-12-01). An indel has no allele string, so the resolver says NO_CALL; the file's own record still answered
        # the locus with an ALT count, which is what the panel's reader (ABO's O-allele frameshift, rs8176719) types from. Counted as called, as it was read.
        return LocusOutcome(locus_id=rsid,
                            resolution=(Resolution.EXPLICIT_VARIANT if int(obs.dosage) > 0 else Resolution.EXPLICIT_HOM_REF),
                            genotype=obs.genotype, source_record_type=obs.source or "",
                            detail=f"{obs.basis}; the ALT dosage ({int(obs.dosage)}) carries the call")
    if obs.state == NO_CALL:
        # A block that cannot speak to this variant class -- an indel the
        # caller was never asked about. Covered, but not answerable.
        return LocusOutcome(locus_id=rsid,
                            resolution=Resolution.UNSUPPORTED_MULTIALLELIC,
                            source_record_type=obs.source or "",
                            detail=obs.basis)

    resolution = _STATE_MAP.get(obs.state, Resolution.NO_COVERAGE)

    # A hom-reference block we cannot orient is OUR gap, not the genome's.
    # Reporting it as "no coverage" would blame the sequencing for a missing
    # coordinate table.
    # A Y row carries its own reference base (`ref_base`, written by the back-fill from the Y table), so a block row there needs no canonical registry base to be oriented.
    if ((resolution is Resolution.REFERENCE_BLOCK_HOM_REF
         and not from_y_row
         and not obs.orientation_known
         and not (getattr(obs, "detail", None) or {}).get("indel_excluded_by_caller"))
            or (resolution is Resolution.NO_COVERAGE and lookup(rsid) is None)):
        resolution = Resolution.NO_COORDINATE

    return LocusOutcome(locus_id=rsid, resolution=resolution,
                        genotype=obs.genotype,
                        source_record_type=obs.source or "",
                        detail=obs.basis)


def measure(snps_df, panel_name: str, loci, source_type: str = "") -> PanelCoverage:
    """Account for one panel against one frame."""
    if not source_type:
        from core import assay
        source_type = assay.assay_of(snps_df)
    outcomes = tuple(_resolve_one(snps_df, rsid) for rsid in loci)
    return PanelCoverage(panel_name=panel_name, source_type=source_type,
                         outcomes=outcomes)


def measure_all(snps_df, source_type: str = "") -> dict[str, PanelCoverage]:
    if not source_type:
        from core import assay
        source_type = assay.assay_of(snps_df)
    return {name: measure(snps_df, name, loci, source_type)
            for name, loci in _panels().items()}


def summarize(snps_df, source_type: str = "", likely_reference: bool = False) -> dict:
    """Report-ready per-panel callability, kept apart from the QC grade."""
    if not source_type:
        from core import assay
        source_type = assay.assay_of(snps_df)
    coverages = measure_all(snps_df, source_type)
    panels = []
    for name, cov in coverages.items():
        panels.append({
            "panel": name,
            "requested": cov.requested_loci,
            "called": cov.called,
            "callable_pct": round(100.0 * cov.callable_fraction, 1),
            "explicit": sum(1 for o in cov.outcomes if o.resolution in (
                Resolution.EXPLICIT_VARIANT, Resolution.EXPLICIT_HOM_REF)),
            "block_resolved": sum(1 for o in cov.outcomes
                                  if o.resolution is Resolution.REFERENCE_BLOCK_HOM_REF),
            "mask_resolved": sum(1 for o in cov.outcomes
                                 if o.resolution is Resolution.MASK_CONFIDENT_HOM_REF),
            "sequencing_gaps": cov.sequencing_gaps,
            # a variants-only whole-genome VCF writes nothing where the genome matches the reference: those loci are "not in file", most likely reference, not confirmed (`core/variants_only.py`)
            "not_in_file": cov.sequencing_gaps if likely_reference else 0,
            "our_gaps": sum(1 for o in cov.outcomes if o.resolution in (
                Resolution.NO_COORDINATE, Resolution.PANEL_DEFINES_NO_LOCUS)),
            "unsupported_class": sum(1 for o in cov.outcomes if o.resolution
                                     is Resolution.UNSUPPORTED_MULTIALLELIC),
        })
    panels.sort(key=lambda p: p["panel"])
    requested = sum(p["requested"] for p in panels)
    called = sum(p["called"] for p in panels)
    return {
        "panels": panels,
        "total_requested": requested,
        "total_called": called,
        # Deliberately NOT called "callability": that word is already used by
        # the QC card for a property of the FILE. This is the fraction of what
        # GenomeLens asked for that it could answer.
        "answered_pct": round(100.0 * called / requested, 1) if requested else 0.0,
        "source_type": source_type,
        "likely_reference": bool(likely_reference),
    }
