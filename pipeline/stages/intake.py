# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 2 of 29: load the genome, detect the build, apply the region mask.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    Path, load_snp_database, log, os, parse_dna_file,
)
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 2 of 29: load the genome, detect the build, apply the region mask.

    Reads: nothing from earlier stages.
    Writes: database, detected_build, file_format, read_source, snps_df.
    """
    args = ctx.args
    log("DNA Analysis Tool — Local & Private")
    log("=" * 60)
    # PUBLIC-DATA ALLOWLIST (release gate 2026-09-26): the only way out of
    # PERSONAL_LOCAL. Checked BEFORE any input is parsed; without an allowlist
    # entry for every input, a cloud model stays refused at the transport.
    _allow = os.environ.get("GENOMELENS_PUBLIC_ALLOWLIST")
    if _allow:
        from core.public_allowlist import activate as _activate_public
        from core.public_allowlist import inputs_from_args as _public_inputs
        _files, _deny = _public_inputs(args)
        _activate_public(_files, _allow, log=log, deny=_deny)

    log("Loading SNP database ...")
    database = load_snp_database()
    log(f"  {len(database)} variants loaded")

    snps_df = parse_dna_file(args.dna_file)
    from core.genome_input import looks_like_vcf as _gi_is_vcf

    # Stamp the assay ONCE, here, from the same detector the rest of this
    # file calls ad hoc twelve times. Everything downstream receives only
    # `snps_df`, so without this the wellness/PGx/supplement renderers have
    # no way to know a 30x genome from a 23andMe export and fall back to
    # array-era prose ("Chip gap", "not tested on this chip") on a genome
    # that was sequenced end to end.
    try:
        from core import assay as _assay
        _assay.stamp_from_path(snps_df, args.dna_file, declared=getattr(args, "assay_scope", None))
        if _assay.assay_of(snps_df) == _assay.ARRAY and _gi_is_vcf(args.dna_file):
            log(f"  Input is a genotyping array exported as VCF ({snps_df.attrs.get(_assay.ATTR_BASIS)}): read as a chip, not as a sequencing callset")
        if snps_df.attrs.get("genomelens_assay_conflict"):
            log(f"  WARNING: {snps_df.attrs['genomelens_assay_conflict']}; the declaration is used")
    except Exception as _e:
        log(f"  WARNING: recording the input's assay type failed ({type(_e).__name__}: {_e}); sections may describe a sequenced genome as a chip")
    file_format = ""
    try:
        # snps library exposes source on the parser; recompute for the QC card
        from snps import SNPs as _SNPs
        file_format = _SNPs(args.dna_file, assign_par_snps=False).source
    except Exception as _fe:     # third-party parser: its failure set is open, so it is logged, not narrowed
        log(f"  WARNING: identifying the input's source format failed ({type(_fe).__name__}: {_fe}); the QC card shows 'unknown'")
        file_format = "unknown"

    # Capture the detected build NOW — pandas .attrs does not survive the concat
    # in VCF enrichment (or later transforms), so read it once and thread it as a
    # plain local rather than re-reading snps_df.attrs downstream.
    detected_build = snps_df.attrs.get("build", "unknown")

    # --assume-build overrides everything; otherwise, when probe-based detection
    # couldn't resolve the build (common for rsID-less whole-genome VCFs such as
    # GIAB benchmark callsets), fall back to reading it from the VCF header.
    _assume = getattr(args, "assume_build", None)
    if _assume:
        detected_build = _assume
        log(f"  Build forced by --assume-build: {detected_build}")
    elif detected_build not in ("grch37", "grch38"):
        try:
            from core import genome_input as _gi_hdr
            if _gi_hdr.looks_like_vcf(args.dna_file):
                _hb = _gi_hdr.detect_build_from_vcf_header(args.dna_file)
                if _hb in ("grch37", "grch38"):
                    log(f"  Build resolved from VCF header (rsID probes "
                        f"insufficient): {_hb}")
                    detected_build = _hb
        except Exception as _e:
            log(f"  WARNING: header-based build detection failed: {_e}")

    # ── Build-consistency gate ──────────────────────────────────────────────
    # Detection above is sound; what was missing is anyone checking it against
    # what the file CLAIMS. When probe detection resolves, the ``##reference``
    # line is never read, so a VCF whose header says one build while its
    # coordinates are on another ran without comment — and every coordinate
    # lookup downstream (ClinVar, the predictor tables) silently answered about
    # the wrong positions. Refuse rather than score: a wrong-build lookup is not
    # a degraded answer, it is an answer about different variants.
    if not _assume:
        try:
            from core import genome_input as _gi_chk
            if _gi_chk.looks_like_vcf(args.dna_file):
                _declared = _gi_chk.declared_build_from_vcf_header(args.dna_file)
                if (_declared in ("grch37", "grch38")
                        and detected_build in ("grch37", "grch38")
                        and _declared != detected_build):
                    log("")
                    log("  BUILD MISMATCH — refusing to analyze this file.")
                    log(f"    The header declares {_declared}, but the "
                        f"coordinates are {detected_build}.")
                    log("    One of the two is wrong, and every position "
                        "lookup downstream depends on which.")
                    log(f"    Override with --assume-build {detected_build} "
                        f"if you know the coordinates are right and only the "
                        f"header is stale.")
                    log("")
                    raise SystemExit(2)
        except SystemExit:
            raise
        except Exception as _e:
            log(f"  WARNING: build-consistency check failed: {_e}")

    # ── Optional external callability evidence (--callable-regions) ───
    # A variant-only callset has no reference blocks, so absence of a row is
    # not evidence of reference. A region file from the callset's producer
    # supplies that missing evidence -- but only where the producer actually
    # vouched, so this is opt-in and its assembly is checked rather than
    # assumed. An unchecked mask is silently wrong rather than loudly wrong.
    _mask_path = getattr(args, "callable_regions", None)
    if _mask_path:
        from core.callable_regions import CallableRegionMask, set_active_mask
        _declared_asm = (getattr(args, "callable_regions_assembly", None)
                         or detected_build or "")
        _asm = str(_declared_asm).lower().replace("grch", "grch")
        if detected_build and _asm and _asm != str(detected_build).lower():
            log("")
            log("  REGION-MASK BUILD MISMATCH — refusing to analyze.")
            log(f"    The region file is declared {_declared_asm}, but the "
                f"callset is {detected_build}.")
            log("    Interval arithmetic cannot detect this, so every "
                "confident-reference call downstream would be wrong.")
            log("")
            raise SystemExit(2)
        # A MASK WITHOUT BACK-FILL IS A MASK OVER NOTHING. Position back-fill
        # only runs for grch37/grch38; on any other build every curated locus
        # is absent from the frame, so the mask would vouch for all of them at
        # once. Refuse rather than vouch for an empty frame.
        from core.callable_regions import mask_is_safe_for_build
        if not mask_is_safe_for_build(detected_build):
            log("")
            log("  REGION MASK REFUSED — build is "
                f"'{detected_build}', so coordinate back-fill does not run.")
            log("    Every curated locus would look absent, and the mask "
                "would report all of them as confidently reference.")
            log("")
            raise SystemExit(2)
        _vouch = bool(getattr(args, "callable_regions_vouch_indels", False))
        _mask = CallableRegionMask.from_bed(
            _mask_path,
            name=(getattr(args, "callable_regions_source", "") or
                  Path(_mask_path).name),
            assembly=_declared_asm or "unknown",
            source=getattr(args, "callable_regions_source", "") or _mask_path,
            vouches_for_indels=_vouch)
        set_active_mask(_mask)
        log(f"  External callability evidence: {_mask.region_count:,} regions "
            f"over {len(_mask.chromosomes)} contig(s), assembly "
            f"{_mask.assembly}, indels "
            f"{'vouched' if _vouch else 'NOT vouched'}.")
        log("    Inside these regions an absent variant is read as homozygous "
            "reference; outside them the locus is outside the region "
            "definition, not reference.")

    # ── Optional read-level input (--bam) ─────────────────────────────
    # An alignment ADDS evidence the VCF cannot carry — depth, allele balance,
    # mapping quality — so it is opened beside the calls, never in place of
    # them. Refusal is the same principle as the build gate above: a BAM on the
    # wrong assembly does not give a degraded answer, it answers about
    # different loci.
    read_source = None
    ctx.save(locals(), ("database", "detected_build", "file_format", "read_source", "snps_df",))
