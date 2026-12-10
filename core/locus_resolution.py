# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical resolution of a single curated locus from a parsed genome.

WHY THIS EXISTS. A gVCF states a hom-reference position two different ways: an
explicit ``0/0`` record, or silence inside a reference block that asserts
"everything to END is reference". ``core/genome_input.py`` already resolves the
second form -- it back-fills a row carrying ``alt_dosage=0`` and
``source="wgs_refblock"`` -- and deliberately leaves ``genotype=None`` there,
because writing the reference base into a genotype string makes ``_dose`` read
a hom-reference position as HOMOZYGOUS AFFECTED. That protection is correct and
must not be undone.

The cost of that design was a silent bypass. ``analyze.py::tier1_lookup``
skips any row whose genotype string is empty, so a locus resolved through a
reference block never reached the consumers that needed it. APOE needs BOTH
rs429358 and rs7412; rs7412 is hom-reference under a block; the haplotype call
therefore returned "not determined" on a genome that plainly determines it, and
three downstream modules then reconstructed three different answers.

The fix is not to synthesize genotypes globally. It is to give consumers that
legitimately need ALLELES a typed accessor that carries the evidence with it.
The allele string produced here exists only in the returned observation. It is
never written back into ``snps_df``, so panel scoring keeps seeing
``genotype=None`` and the false-affected bug stays fixed.
"""
from __future__ import annotations

import csv
import logging
from dataclasses import dataclass, field
from typing import Any

logger = logging.getLogger(__name__)

# ── observation states ───────────────────────────────────────────────────
EXPLICIT_ALT = "explicit_alt"
"""An explicit record carrying at least one non-reference allele."""

EXPLICIT_HOM_REF = "explicit_hom_ref"
"""An explicit record genotyped as reference/reference."""

REFERENCE_BLOCK_HOM_REF = "reference_block_hom_ref"
"""No record at the position; a gVCF reference block covers it and asserts
hom-reference with adequate evidence. A real negative result."""

NO_CALL = "no_call"
"""Covered but not callable for this class of variant -- notably an indel
inside a reference block. A block asserts no variant was CALLED, which does
not exclude a three-base deletion the caller was never asked about."""

INSUFFICIENT_COVERAGE = "insufficient_coverage"
"""Covered, but below the evidence floor. Distinct from `missing`: the
sequencing reached here and could not support a call."""

MISSING = "missing"

#: Hom-reference established by an EXTERNAL callable-region mask rather than by
#: a reference block in the file itself. Kept distinct from
#: REFERENCE_BLOCK_HOM_REF because the evidence has a different author: a block
#: is the variant caller's own statement about a span it processed, while a mask
#: is a separate artifact asserting where calls are trustworthy. An artifact
#: that cites one while holding the other is misattributing its evidence.
MASK_CONFIDENT_HOM_REF = "mask_confident_hom_ref"

#: The locus lies outside the confident regions of a mask that does describe its
#: chromosome. Not a genotype, and NOT an assertion of reference or absence --
#: it means the producer declined to vouch for calls here.
OUTSIDE_MASK = "outside_mask"

#: The mask could not be consulted because the coordinate registry does not
#: speak this genome's build. NOT a statement about the person: it is this
#: engine declining to look up a position it cannot place.
MASK_BUILD_UNSUPPORTED = "mask_build_unsupported"
"""Not present in the parsed genome at all -- never typed."""

#: States that constitute an OBSERVATION of the reference allele.
_HOM_REF_STATES = (EXPLICIT_HOM_REF, REFERENCE_BLOCK_HOM_REF)

#: States from which no allele may be asserted in either direction.
_UNRESOLVED_STATES = (NO_CALL, INSUFFICIENT_COVERAGE, MISSING)

#: Minimum depth for a reference block to count as a negative result. A block
#: is an assertion about a span, not a measurement at a point, so it needs
#: more support than an explicit call, not less.
DEFAULT_MIN_BLOCK_DEPTH = 8


@dataclass(frozen=True)
class LocusObservation:
    """What the genome actually says about one curated position."""

    rsid: str
    state: str
    genotype: str | None = None
    """Allele string. Populated for explicit records, and SYNTHESIZED for
    `reference_block_hom_ref` from the registry reference base. Never written
    back into snps_df -- see module docstring."""
    dosage: int | None = None
    depth: int | None = None
    source: str | None = None
    build: str | None = None
    chrom: str | None = None
    pos: int | None = None
    ref: str | None = None
    alt: str | None = None
    basis: str = ""
    assay: str = "unknown"
    """Which assay produced the frame, so absence can be read correctly."""
    """Human-readable provenance, e.g. "variant record" or
    "reference block 44,908,685-44,909,966"."""
    detail: dict[str, Any] = field(default_factory=dict)

    # ── evidence contract ────────────────────────────────────────────────
    @property
    def source_state(self) -> str:
        """The canonical five-state answer to "what evidence exists here?".

        The one state that cannot be read off `state` alone is absence: no row
        on an array means the locus was never interrogated (NOT_ASSAYED), and
        no row on a whole-genome callset means no evidence was delivered for
        it (UNRESOLVED). A reference block IS a row, so reaching MISSING on
        WGS means there was no covering block either.
        """
        mapped = _SOURCE_STATE_MAP.get(self.state)
        if mapped is not None:
            return mapped
        from core import assay as _assay
        return (SRC_NOT_ASSAYED if self.assay == _assay.ARRAY
                else SRC_UNRESOLVED)

    @property
    def copies(self) -> int | None:
        """Allele copies this locus carries, where the resolver established it."""
        return self.detail.get("copies")

    @property
    def is_observed(self) -> bool:
        """True when the genome made a statement about this position."""
        return self.state in (EXPLICIT_ALT,) + _HOM_REF_STATES

    @property
    def is_hom_ref(self) -> bool:
        return self.state in _HOM_REF_STATES

    @property
    def may_assert_absence(self) -> bool:
        """An absence claim requires a positive observation of reference: the caller's own (a recorded homozygous
        reference, or a reference block) or a producer-vouched callable-region mask's (`mask_confident_hom_ref`, whose
        source is labeled `confident_region` so a reader can tell the two apart).
        Never true for `missing`, `no_call`, `insufficient_coverage` or `outside_mask`.

        THE MASK CASE WAS THE ONE THIS PROPERTY GOT WRONG (open_blockers MASK_CONFIDENT_HOM_REF_CONTRACT_CONTRADICTION,
        triaged in lane B, phase 3). Every consumer already treats a vouched mask as the evidence that licenses a
        homozygous-reference call (the tier-1 lookup, the carrier screen, the PGx star-allele reader, `allele_dose`,
        the ancient-DNA reader), each labeling the source, while this property said it may not: a new consumer that
        asked it would have refused evidence the rest of the program accepts. The two are now one contract. The
        mask state is still not "observed" (`is_observed`) and not `is_hom_ref`: the PRODUCER vouches for the region,
        the genome made no statement at this position."""
        return self.state in _HOM_REF_STATES or self.state == MASK_CONFIDENT_HOM_REF

    @property
    def may_assert_presence(self) -> bool:
        return self.state == EXPLICIT_ALT

    @property
    def orientation_known(self) -> bool:
        """True when the canonical GRCh38 reference base for this locus is
        known. A reference block asserts "no variant here" whatever the
        reference base is, but naming WHICH allele the sample carries needs
        that base. Without it the honest answer is "covered, not oriented" --
        not a genotype, and not a quiet non-carrier call."""
        return bool(self.ref)

    def __str__(self) -> str:  # pragma: no cover - display only
        return f"{self.rsid}={self.state}({self.genotype or '-'})"


class _CanonicalRegistry:
    """Default reference-base source: the canonical GRCh38 rsID registry.

    `resolve_locus` took `registry=None` and NO caller ever passed one, so
    `ref_base` was always None, `synth` was always None, and every
    block-resolved locus came back with `genotype=None`. Consumers that read
    the allele string then reported a fully-sequenced locus as untested --
    this is why ABO returned "inconclusive" on a 30x genome. The registry is
    the only admissible source for the reference base: a panel's own idea of
    which allele is "normal" is exactly the assumption that produced the
    false-affected calls.
    """

    @staticmethod
    def get(rsid: str):
        from core.rsid_coordinates import lookup
        return lookup(rsid)


CANONICAL_REGISTRY = _CanonicalRegistry()


#: Characters a genotype string may contain. The four bases, plus `I` and
#: `D`: a genotyping array that typed the ACE I/D indel reports a real
#: `II`/`ID`/`DD`, and those ARE calls -- they are simply not countable by
#: base letter, which is `allele_dose`'s problem and not this function's.
_GT_ALPHABET = frozenset("ACGTID")


def _has_text(value: Any) -> bool:
    """Did the record carry SOMETHING in its genotype field?

    Distinguishes "the caller wrote a sentinel" from "there is no record",
    which decide different things: the first is an explicit no-call and
    the second may legitimately be back-filled from a reference block.
    """
    if value is None:
        return False
    s = str(value).strip()
    return bool(s) and s.lower() not in ("nan", "none")


def _clean_gt(value: Any) -> str | None:
    """The genotype string, or None when the record is not a call.

    AN ALLOWLIST, AND THIS FILE ALREADY KNEW IT SHOULD BE. `_GT_SENTINELS`
    further down rejects `NN`, `00`, `0` and `---`; this function had its
    own shorter list -- `("", "NAN", "NONE", "--")` -- and this is the one
    on `resolve_locus`'s hot path. One file, two answers to the same
    question, and the weaker answer guarding the canonical resolver.

    What that cost, measured: `resolve_locus` classifies any surviving
    string as EXPLICIT_HOM_REF unless something upgrades it, so `NN` at a
    locus with no dosage and no registry reference became an explicit
    homozygous-reference OBSERVATION. At APOE that is not a rounding
    error. rs429358 and rs7412 both spelled `NN` returned
    **status DETERMINED, genotype E3/E3, e4_count 0** -- the neutral
    Alzheimer's genotype -- with basis "explicit variant record". A genome
    where APOE was never called reported the reassuring answer and cited a
    record for it.

    An allowlist rather than a longer denylist because the denylist has
    now been wrong three times in this file alone, and the next sentinel
    spelling is not knowable in advance.
    """
    if value is None:
        return None
    s = str(value).upper().replace(" ", "").replace("-", "").strip()
    if not s or not set(s) <= _GT_ALPHABET:
        return None
    return s


def _to_int(value: Any) -> int | None:
    try:
        if value is None or str(value).lower() in ("nan", "none", ""):
            return None
        return int(float(value))
    except (TypeError, ValueError):
        return None



#: The only assembly the coordinate registry can place a variant on.
REGISTRY_BUILD = "grch38"


def _norm_build(build: Any) -> str:
    """Fold the spellings a build arrives as. Unknown stays unknown."""
    b = str(build or "").strip().lower()
    return {"hg19": "grch37", "b37": "grch37", "grch37": "grch37",
            "hg38": "grch38", "b38": "grch38", "grch38": "grch38"}.get(b, b)


def _resolve_against_mask(rsid, registry, region_mask, build, assay_kind, sex):
    """Read an external callable-region mask at a locus with no row.

    Returns None when the mask has nothing to say, leaving the caller's
    existing MISSING result untouched. Three ways it declines:

    * the registry has no coordinate, so there is no position to test;
    * the mask does not describe this chromosome at all, which is silence
      rather than an out-of-scope assertion;
    * the locus is an indel. A confident-region statement is about the
      producer's ability to call a region, and an absent row inside one does
      not exclude an indel any more than a reference block does -- the same
      rule the block path already applies.
    """
    # BUILD GATE. The registry is GRCh38-only -- `core/rsid_coordinates.py`
    # says so in its first line, and the file it loads is
    # data/rsid_grch38_coordinates.tsv. Nothing below converts a position,
    # so consulting the mask for any other build asks "is GRCh38 position P
    # callable?" of a genome whose P means a different base.
    #
    # Measured before this gate existed: 437 of 490 curated loci came back
    # mask_confident_hom_ref on a GRCh37 genome, 420 of them decided at the
    # GRCh38 coordinate. 96% of registry rsIDs differ between builds, median
    # offset 302,912 bp. analyze.py promotes this state to a tier-1 clinical
    # genotype with evidence="confident_region", so the output was a
    # confident homozygous-reference call read a third of a megabase away.
    #
    # The `build` argument was already here. It was stamped onto the result
    # and never used to choose a coordinate -- the declared-in-one-place,
    # unenforced-in-another shape this codebase keeps finding.
    # The mask declares the assembly its intervals are on. When it says so
    # and disagrees with the genome, that is a producer/consumer conflict
    # and neither answer may be trusted.
    mask_asm = _norm_build(getattr(region_mask, "assembly", "") or "")
    if mask_asm and _norm_build(build) and mask_asm != _norm_build(build):
        return LocusObservation(
            rsid=rsid, state=MASK_BUILD_UNSUPPORTED, build=build,
            assay=assay_kind,
            basis=(f"mask declares assembly {mask_asm} and the genome is "
                   f"{_norm_build(build)}; the intervals and the genome do "
                   f"not describe the same coordinate space. Unresolved, "
                   f"not reference."))

    if _norm_build(build) != REGISTRY_BUILD:
        stated = str(build).strip() if build else "an undeclared build"
        return LocusObservation(
            rsid=rsid, state=MASK_BUILD_UNSUPPORTED, build=build,
            assay=assay_kind,
            basis=(f"callable-region backfill needs a {REGISTRY_BUILD} "
                   f"coordinate and this genome is {stated}; the registry "
                   f"holds {REGISTRY_BUILD} positions only, so no locus "
                   f"here can be placed on this assembly. Unresolved, "
                   f"not reference."))

    entry = registry.get(rsid) if registry is not None else None
    chrom = getattr(entry, "chrom", None)
    pos = getattr(entry, "pos", None)
    if entry is None or chrom is None or pos is None:
        return None
    if not region_mask.has_chromosome(chrom):
        return None

    name = getattr(region_mask, "name", "external mask")
    if not region_mask.covers(chrom, pos):
        return LocusObservation(
            rsid=rsid, state=OUTSIDE_MASK, build=build, assay=assay_kind,
            chrom=str(chrom), pos=pos,
            basis=(f"outside the confident regions of {name}; the producer "
                   f"does not vouch for calls at this position"))

    from core.callable_regions import classify_registry_variant, VC_SNV  # noqa: F401

    ref_base = getattr(entry, "ref", None)
    alt_base = getattr(entry, "alt", None)
    ref_txt = str(ref_base).upper().strip() if ref_base is not None else ""
    vclass = classify_registry_variant(ref_txt, alt_base)

    if not region_mask.vouches_for(vclass):
        return LocusObservation(
            rsid=rsid, state=NO_CALL, build=build, assay=assay_kind,
            chrom=str(chrom), pos=pos, ref=ref_txt or None,
            detail={"variant_class": vclass},
            basis=(f"inside the confident regions of {name}, but that mask "
                   f"does not vouch for {vclass} variants; an absent row is "
                   f"not evidence this locus is reference"))

    ploidy, ploidy_assumed = expected_ploidy(chrom, sex, pos=pos, build=build)

    # AN ASSUMED PLOIDY MAY NOT BE SPELLED. On a sex-dependent chromosome
    # with no declared sex, expected_ploidy returns (2, True) -- two copies,
    # assumed. The reference-block path records that flag; this path
    # discarded it into `_` and spelled "CC" anyway, asserting a diploid
    # reference call for a locus whose copy number is genuinely unknown.
    # The confident-region finding is still worth recording; the genotype
    # is not, so it is withheld rather than invented.
    if ploidy < 1:
        return LocusObservation(
            rsid=rsid, state=MASK_CONFIDENT_HOM_REF, build=build,
            assay=assay_kind, chrom=str(chrom), pos=pos,
            ref=ref_txt or None, dosage=0,
            detail={"variant_class": vclass, "copies": 0,
                    "ploidy_assumed": ploidy_assumed},
            basis=(f"inside the confident regions of {name}, but {chrom} is "
                   f"absent in this sample"
                   + (" (inferred: no sex declared)" if ploidy_assumed
                      else "")
                   + ", so there is no allele to call."))

    if ploidy_assumed:
        return LocusObservation(
            rsid=rsid, state=MASK_CONFIDENT_HOM_REF, build=build,
            assay=assay_kind, chrom=str(chrom), pos=pos,
            ref=ref_txt or None, dosage=0,
            detail={"variant_class": vclass, "copies": None,
                    "ploidy_assumed": True},
            basis=(f"inside the confident regions of {name}, but {chrom} is "
                   f"sex-dependent and this sample declares no sex, so the "
                   f"copy number is unknown. Reference state recorded; the "
                   f"allele string is withheld rather than assumed diploid."))

    # A SUBSTITUTION CAN BE SPELLED; A LENGTH CHANGE CANNOT. An allele string
    # is one character per copy, so it can carry hom-reference for an SNV and
    # nothing sane for an indel -- "ATTGATTG" would read as eight bases rather
    # than two copies of one allele. For non-substitutions the evidence is
    # therefore carried by dosage=0 (zero copies of the alternate allele),
    # which is the same channel the reference-block path uses, and `genotype`
    # is left None rather than filled with a fabricated string.
    # SPELLABILITY DEPENDS ON THE REFERENCE, NOT ON THE ALTERNATES. Homozygous
    # reference is REF/REF however many alternate alleles the site has, so the
    # allele string is available whenever REF is one substitutable base.
    spellable = ref_txt in ("A", "C", "G", "T")
    # THE CLASS GATE IS LOAD-BEARING, NOT THE REF LENGTH. A deletion can have a
    # single-base REF -- rs80359550 (BRCA2) is stored `T` -> `` -- so testing
    # spellability alone fabricates "TT" for a locus whose reference state is
    # "the deletion is absent", not "two copies of T". Only a substitution may
    # be spelled; every length change is carried by dosage.
    genotype = ref_txt * ploidy if (vclass == VC_SNV and spellable) else None
    if vclass == VC_SNV and not spellable:
        return LocusObservation(
            rsid=rsid, state=NO_CALL, build=build, assay=assay_kind,
            chrom=str(chrom), pos=pos, ref=ref_txt or None,
            detail={"variant_class": vclass},
            basis=(f"inside the confident regions of {name}, but the registry "
                   f"reference base is not a single substitutable base"))

    return LocusObservation(
        rsid=rsid, state=MASK_CONFIDENT_HOM_REF, genotype=genotype,
        dosage=0, build=build, assay=assay_kind, chrom=str(chrom), pos=pos,
        ref=ref_txt or None, source="region_mask",
        detail={"variant_class": vclass},
        basis=(f"no variant record, inside the confident regions of {name}, "
               f"which vouches for {vclass} variants: absence of a call is "
               f"evidence of homozygous reference"))


def resolve_locus(snps_df, rsid: str, *, registry=CANONICAL_REGISTRY,
                  build: str | None = None,
                  min_block_depth: int = DEFAULT_MIN_BLOCK_DEPTH,
                  sex: str = "",
                  region_mask=None) -> LocusObservation:
    """Resolve one curated locus to a typed observation.

    Resolution order, most authoritative first:

    1. explicit genotype string  -> EXPLICIT_ALT / EXPLICIT_HOM_REF
    2. reference-block back-fill -> REFERENCE_BLOCK_HOM_REF (allele string
       synthesized from the registry reference base), or
       INSUFFICIENT_COVERAGE when depth is below the floor
    3. row present but uninterpretable -> NO_CALL
    4. no row                          -> MISSING, unless an external
       callable-region mask supplies the missing evidence (see below)

    `region_mask` falls back to `core.callable_regions.active_mask()` when not
    passed, which is how the pipeline installs one run-wide without every
    analysis module growing a callability parameter. That fallback is None
    unless a caller deliberately installed a mask.

    `region_mask` is OPT-IN external callability evidence, for inputs that
    carry no reference blocks -- a benchmark truth set, a filtered or exome
    callset. It is consulted ONLY where there is no row at all, so it can never
    override, soften, or contradict a real record. Omitting it leaves behavior
    exactly as it was, which is the required default: absence is only evidence
    of reference when a producer has explicitly vouched for the region.
    """
    if snps_df is None or rsid not in getattr(snps_df, "index", ()):
        # ABSENCE MEANS DIFFERENT THINGS ON DIFFERENT ASSAYS, and collapsing
        # them is the defect this branch exists to avoid. No probe on an array
        # means the locus was never interrogated. No row on a whole-genome
        # callset means the caller emitted nothing there -- and because a
        # reference block IS a row, reaching here on WGS means there was no
        # covering block either, so there is genuinely no evidence.
        from core import assay as _assay
        kind = _assay.assay_of(snps_df) if snps_df is not None else _assay.UNKNOWN
        if kind == _assay.ARRAY:
            return LocusObservation(
                rsid=rsid, state=MISSING, build=build, assay=kind,
                basis="no probe for this locus on the array")
        # THREAD THE BUILD THE SAME WAY THE MASK IS THREADED. `build`
        # defaulted to None and `core.tier1.tier1_lookup` never passes one, so the
        # gate below would have refused every backfill including a valid
        # GRCh38 one. The build is already detected and stashed by
        # core.provenance.annotate_build; it simply never reached here --
        # the same declared-in-one-place, unread-in-another shape as the
        # coordinate bug itself.
        if build is None:
            build = (getattr(snps_df, "attrs", {}) or {}).get("build")

        if region_mask is None:
            from core.callable_regions import active_mask
            region_mask = active_mask()
        if region_mask is not None:
            # RESOLVE SEX BEFORE ASKING, not after. `sex` here is the raw
            # override, usually "". `_sex_of` reads the frame's declared
            # sex and was called forty lines further down -- past the point
            # the mask path returns. So a male sample reached the mask as
            # sex-unknown, expected_ploidy("X", "") returned (2, True), and
            # a hemizygous X locus was spelled with two copies. Every rule
            # that counts letters then counted the allele twice.
            masked = _resolve_against_mask(rsid, registry, region_mask,
                                           build, kind,
                                           _sex_of(snps_df, sex))
            if masked is not None:
                return masked
        return LocusObservation(
            rsid=rsid, state=MISSING, build=build, assay=kind,
            basis=("no record and no covering reference block in the parsed "
                   "genome"))

    from core import assay as _assay
    assay_kind = _assay.assay_of(snps_df)
    sample_sex = _sex_of(snps_df, sex)

    row = snps_df.loc[rsid]
    get = row.get if hasattr(row, "get") else (lambda k, d=None: d)

    source = get("source", None)
    source = str(source) if source is not None else None
    chrom = get("chrom", None)
    pos = _to_int(get("pos", None))
    depth = _to_int(get("depth", None)) or _to_int(get("DP", None))
    dosage = _to_int(get("alt_dosage", None))
    gt_raw = get("genotype", None)
    gt = _clean_gt(gt_raw)
    # A record WHOSE GENOTYPE FIELD IS NOT A CALL is a third thing, and
    # neither of the two branches below describes it. It is not an allele
    # string, so it may not be read as one; and it is not silence, so it
    # must not fall through to the reference-block and mask routes, which
    # would let a block assert hom-reference over a position the caller
    # explicitly declined to call. Those are different claims: a block says
    # "no variant was called here", an `NN` says "the caller tried and
    # failed". Only the first supports a negative.
    gt_unreadable = gt is None and _has_text(gt_raw)

    ref_base = None
    if registry is not None:
        try:
            rec = registry.get(rsid)
            ref_base = getattr(rec, "ref", None) or getattr(rec, "ref_base", None)
            if _norm_build((getattr(snps_df, "attrs", {}) or {}).get("build")) == "grch37":
                from core.grch37_reference import reference_base as _ref37
                ref_base = _ref37(rsid, ref_base)                  # the GRCh37 assembly's base, or None where it is not known (E-716)
            if chrom is None:
                chrom = getattr(rec, "chrom", None)
            if pos is None:
                pos = _to_int(getattr(rec, f"pos_{(build or '').lower()}", None))
        except (ImportError, OSError, ValueError, csv.Error):
            ref_base = None

    # ── 1. an explicit genotype string wins outright ────────────────────
    if gt:
        state = EXPLICIT_HOM_REF
        if dosage is not None and dosage > 0:
            state = EXPLICIT_ALT
        elif (ref_base and len(str(ref_base)) == 1 and len(gt) >= 1
              and set(gt) - {str(ref_base).upper()}):
            # Letters other than the reference base are present.
            #
            # THE SINGLE-BASE GUARD IS LOAD-BEARING. `{str(ref_base).upper()}`
            # is a set holding one string, so for a multi-base REF -- rs333's
            # 35-base CCR5 deletion, F508del, the ACE insertion -- no
            # single-letter genotype can ever be a member of it. Without the
            # guard, an explicit HOMOZYGOUS-REFERENCE call at any such locus
            # subtracts to a non-empty set and is stated EXPLICIT_ALT, which
            # then makes `may_assert_presence` true: the engine reports the
            # variant as PRESENT in someone who does not carry it. A length
            # change cannot be adjudicated from an allele string at all, so
            # the comparison is simply not attempted.
            state = EXPLICIT_ALT
        elif dosage is None and ref_base is None:
            # no dosage and no reference base to compare against: the genotype
            # is real but its zygosity relative to reference is unknown.
            state = EXPLICIT_ALT if len(set(gt)) > 1 else EXPLICIT_HOM_REF
        return LocusObservation(
            rsid=rsid, state=state, genotype=gt, dosage=dosage, depth=depth,
            source=source or "genotype", build=build, chrom=chrom, pos=pos,
            ref=str(ref_base).upper() if ref_base else None,
            assay=assay_kind, basis="explicit variant record")

    if gt_unreadable:
        if dosage is not None and dosage > 0:
            # THE DOSAGE IS STILL EVIDENCE. Refusing the whole record
            # because its allele string is unreadable would discard a
            # caller's own statement that an alternate allele is present,
            # and a false negative at a pathogenic locus is the expensive
            # direction. The string is dropped; the count is kept.
            return LocusObservation(
                rsid=rsid, state=EXPLICIT_ALT, genotype=None, dosage=dosage,
                depth=depth, source=source or "genotype", build=build,
                chrom=chrom, pos=pos,
                ref=str(ref_base).upper() if ref_base else None,
                assay=assay_kind,
                basis=("explicit variant record: alternate dosage carries "
                       "the call, and the genotype field is not an allele "
                       "string"))
        return LocusObservation(
            rsid=rsid, state=NO_CALL, genotype=None, dosage=dosage,
            depth=depth, source=source or "genotype", build=build,
            chrom=chrom, pos=pos,
            ref=str(ref_base).upper() if ref_base else None,
            assay=assay_kind,
            basis=("an explicit record whose genotype field is not a call; "
                   "the position was attempted and not resolved, which is "
                   "neither a genotype nor an absence"))

    # ── 2. reference-block back-fill ────────────────────────────────────
    if source == "wgs_refblock" and dosage == 0:
        span = get("block_span", None) or get("refblock_span", None)
        basis = f"reference block {span}" if span else "gVCF reference block"

        # A DECLARED SPAN IS CHECKED AGAINST THE POSITION. `block_span` was
        # previously read only to decorate this string, so a row labeled as a
        # reference block was trusted to assert hom-reference at a coordinate
        # its own span did not contain. An undeclared span is not treated as a
        # failure -- most callers do not emit one -- but a declared span that
        # excludes the locus is, because the row is then evidence about a
        # different position.
        covers = _block_covers(span, pos)
        if covers is False:
            return LocusObservation(
                rsid=rsid, state=NO_CALL, dosage=dosage, depth=depth,
                source=source, build=build, chrom=chrom, pos=pos,
                assay=assay_kind,
                ref=str(ref_base).upper() if ref_base else None,
                basis=(f"reference block {span} does not cover position "
                       f"{pos}; it is not evidence about this locus"))

        if depth is not None and depth < min_block_depth:
            return LocusObservation(
                rsid=rsid, state=INSUFFICIENT_COVERAGE, dosage=0, depth=depth,
                source=source, build=build, chrom=chrom, pos=pos,
                assay=assay_kind,
                ref=str(ref_base).upper() if ref_base else None,
                basis=f"{basis}; depth {depth} below floor {min_block_depth}")
        ref_txt = str(ref_base).upper() if ref_base else ""
        _attrs = getattr(snps_df, "attrs", {}) or {}
        _indel_locus = False
        if _attrs.get("refblock_excludes_indels") and depth is not None and depth >= DEFAULT_MIN_BLOCK_DEPTH:
            try:
                from core.rsid_coordinates import lookup as _lookup
                from core.callable_regions import classify_registry_variant as _classify, VC_SNV as _VC_SNV
                _c = _lookup(rsid)
                _indel_locus = _c is not None and _classify(_c.ref, _c.alt) != _VC_SNV
            except (ImportError, OSError, ValueError, csv.Error):
                _indel_locus = False
        if _indel_locus:
            # A CALLER THAT REASSEMBLES LOCALLY DOES SPEAK TO INDELS IN ITS BLOCKS (core/caller_profile.py: DRAGEN, GATK HaplotypeCaller, DeepVariant, Strelka2). Its block at
            # adequate depth says no indel was called on either copy, so the evidence is zero copies of the ALT (dosage 0). No allele string is written: a length change cannot be
            # spelled one character per copy.
            return LocusObservation(
                rsid=rsid, state=REFERENCE_BLOCK_HOM_REF, genotype=None, dosage=0, depth=depth,
                source=source, build=build, chrom=chrom, pos=pos, ref=ref_txt or None, assay=assay_kind,
                basis=(f"{basis}; caller {_attrs.get('caller_name', '?')} excludes indels in its reference blocks, so no copy carries the indel"),
                detail={"indel_excluded_by_caller": True, "caller": _attrs.get("caller_name")})
        if ref_txt == "" and ref_base is not None:
            # An insertion-style registry entry (REF empty, ALT the inserted
            # base), e.g. the ABO rs8176719 frameshift. Same rule as a
            # deletion: a block does not exclude it.
            return LocusObservation(
                rsid=rsid, state=NO_CALL, dosage=dosage, depth=depth,
                source=source, build=build, chrom=chrom, pos=pos, ref=None,
                assay=assay_kind,
                basis=(f"{basis}; insertion-style reference allele — a block "
                       f"does not exclude an indel at this position"))
        if len(ref_txt) > 1:
            # THE BLOCK DOES NOT EXCLUDE A DELETION. rs333 (CCR5-delta32) is
            # stored as a 35-base REF; doubling it produced a 70-character
            # "genotype" that narrative checks like `if "T" in gt` match by
            # accident. A reference block asserts no variant was CALLED, and
            # the caller was never asked about this indel -- that is NO_CALL,
            # which is exactly what this state is documented to mean.
            return LocusObservation(
                rsid=rsid, state=NO_CALL, dosage=dosage, depth=depth,
                source=source, build=build, chrom=chrom, pos=pos, ref=ref_txt,
                assay=assay_kind,
                basis=(f"{basis}; reference allele is {len(ref_txt)} bases — a "
                       f"block does not exclude an indel at this position"))
        # PLOIDY, NOT A HARDCODED TWO. Doubling the reference base on a male
        # X, on Y, or on the mitochondrion manufactures a second allele the
        # sample does not have, and every rule that counts letters then counts
        # it twice.
        # `build` is only filled from the frame on the no-row path above, so
        # read the frame's declared build here too: without it the PAR rule
        # cannot place the position.
        copies, ploidy_assumed = expected_ploidy(
            chrom, sample_sex, pos=pos,
            build=build or (getattr(snps_df, "attrs", {}) or {}).get("build"))
        synth = (ref_txt * copies) if ref_txt else None
        if not synth:
            basis = f"{basis}; no canonical reference base, allele not oriented"
        elif copies == 1:
            basis = f"{basis}; hemizygous ({_norm_chrom_name(chrom) or '?'})"
        return LocusObservation(
            rsid=rsid, state=REFERENCE_BLOCK_HOM_REF, genotype=synth,
            dosage=0, depth=depth, source=source, build=build, chrom=chrom,
            pos=pos, ref=str(ref_base).upper() if ref_base else None,
            assay=assay_kind, basis=basis,
            detail={"synthesised_from_reference_base": bool(synth),
                    "copies": copies, "ploidy_assumed": ploidy_assumed})

    # ── 3. present but uninterpretable ──────────────────────────────────
    if source == "wgs_refblock":
        # a block row that is not a clean hom-ref assertion (e.g. an indel
        # target recorded as not-assessable)
        return LocusObservation(
            rsid=rsid, state=NO_CALL, dosage=dosage, depth=depth,
            source=source, build=build, chrom=chrom, pos=pos, assay=assay_kind,
            basis="inside a reference block, not callable for this variant class")

    return LocusObservation(
        rsid=rsid, state=NO_CALL, dosage=dosage, depth=depth, source=source,
        build=build, chrom=chrom, pos=pos, assay=assay_kind,
        basis="row present but carries no interpretable genotype")




def explicit_dosage_evidence(obs) -> bool:
    """Is this observation an explicit record whose ALT dosage is the call, where no allele string can carry it (an indel)? P1 (2026-12-01).

    One rule for every reader, so ABO typing and panel coverage cannot drift: the file's own variant record (`wgs`), a reading from the attached alignment that settled the site
    (`wgs_reads`, core/abo_reads.py) or a chip's record, carrying an integer dosage of 0 or more,
    or a reference block of a caller documented to exclude indels in its blocks (`indel_excluded_by_caller`). A plain reference block, an unreconciled marker row and a
    record with no dosage are not evidence of this kind. The resolver's own state for such a row stays NO_CALL (there is no allele string), and that is not changed here.
    """
    if obs is None:
        return False
    d = getattr(obs, "dosage", None)
    try:
        d = int(d) if d is not None else None
    except (TypeError, ValueError):
        return False
    if d is None or d < 0:
        return False
    src = str(getattr(obs, "source", "") or "")
    return src in ("wgs", "wgs_reads") or src.startswith("chip") or bool((getattr(obs, "detail", None) or {}).get("indel_excluded_by_caller"))

# ── the canonical SOURCE STATE, as a consumer should reason about it ───────
#
# WHY A SECOND VOCABULARY. `state` above records what the RESOLVER found:
# an explicit alt, an explicit hom-ref, a block-derived hom-ref, and so on.
# A consumer asking "was this locus interrogated?" needs a coarser answer,
# and needs one that depends on the ASSAY -- because the same internal state
# means different things on different inputs.
#
# THE INVARIANT THIS EXISTS TO ENFORCE:
#
#     an absent explicit WGS row is NOT a missing genotype
#
# On an array, no row means no probe: the locus was never interrogated, and
# NOT_ASSAYED is the truthful answer. On a whole-genome callset, no row means
# the caller emitted nothing there -- which is either covered by a reference
# block (REFBLOCK, hom-reference, real evidence) or genuinely without
# evidence (UNRESOLVED). Collapsing all three into one "missing" is what let
# a fully sequenced genome be reported as untyped.
SRC_EXPLICIT = "EXPLICIT"
SRC_REFBLOCK = "REFBLOCK"
SRC_NO_CALL = "NO_CALL"
SRC_UNRESOLVED = "UNRESOLVED"
SRC_NOT_ASSAYED = "NOT_ASSAYED"
SRC_CONFIDENT_REF = "CONFIDENT_REF"
SRC_OUTSIDE_SCOPE = "OUTSIDE_TRUTH_SCOPE"

SOURCE_STATES = (SRC_EXPLICIT, SRC_REFBLOCK, SRC_NO_CALL, SRC_UNRESOLVED,
                 SRC_NOT_ASSAYED, SRC_CONFIDENT_REF, SRC_OUTSIDE_SCOPE)

#: Internal resolver state -> canonical source state, for states whose
#: meaning does not depend on the assay.
_SOURCE_STATE_MAP = {
    EXPLICIT_ALT: SRC_EXPLICIT,
    EXPLICIT_HOM_REF: SRC_EXPLICIT,
    REFERENCE_BLOCK_HOM_REF: SRC_REFBLOCK,
    NO_CALL: SRC_NO_CALL,
    INSUFFICIENT_COVERAGE: SRC_NO_CALL,
    MASK_CONFIDENT_HOM_REF: SRC_CONFIDENT_REF,
    OUTSIDE_MASK: SRC_OUTSIDE_SCOPE,
}

#: Chromosomes that are haploid in every sample that has them at all.
#: Haploid in EVERY sample. The mitochondrion only -- Y was listed here
#: and it does not belong: Y is not haploid in a female sample, it is
#: absent. Treating it as haploid returned one copy of the reference base
#: for a chromosome the sample does not have, so a Y locus in a female
#: resolved to a confident allele call.
_ALWAYS_HAPLOID = frozenset({"M", "MT", "CHRM", "CHRMT"})

#: Chromosomes whose ploidy depends on the sample's sex.
_SEX_DEPENDENT = frozenset({"X", "CHRX"})

#: Present only in a sample with a Y chromosome. Zero copies otherwise.
_Y_CHROM = frozenset({"Y", "CHRY"})


def _norm_chrom_name(chrom) -> str:
    return str(chrom or "").strip().upper()


#: Pseudoautosomal regions, 1-based inclusive, per build. Source: NCBI Genome
#: Reference Consortium, "Human Genome Overview", pseudoautosomal-region
#: tables for GRCh38.p14 and GRCh37.p13 (ncbi.nlm.nih.gov/grc/human).
_PAR = {
    "grch38": {"X": ((10_001, 2_781_479), (155_701_383, 156_030_895)),
               "Y": ((10_001, 2_781_479), (56_887_903, 57_217_415))},
    "grch37": {"X": ((60_001, 2_699_520), (154_931_044, 155_260_560)),
               "Y": ((10_001, 2_649_520), (59_034_050, 59_363_566))},
}


def in_par(chrom, pos, build) -> bool:
    """True when `chrom:pos` lies in a pseudoautosomal region of `build`.

    An undeclared build answers False: the bounds differ between assemblies,
    so a position cannot be placed without one.
    """
    c = _norm_chrom_name(chrom)
    c = c[3:] if c.startswith("CHR") else c
    spans = _PAR.get(_norm_build(build), {}).get(c, ())
    try:
        p = int(pos)
    except (TypeError, ValueError):
        return False
    return any(lo <= p <= hi for lo, hi in spans)


def half_call_is_haploid(chrom, pos=None) -> bool:
    """Whether a half-missing diploid call (`.|1`, `1|.`) at `chrom:pos` should
    be read as the single copy a male carries.

    True on the mitochondrion and on X or Y OUTSIDE the pseudoautosomal
    regions. Inside a PAR a male is diploid, so the same string is a partial
    no-call there. The build is often not known where a GT is parsed, so a
    position inside EITHER build's PAR is treated as diploid: the conservative
    direction, because misreading a partial no-call as a confirmed hemizygous
    call is the expensive error. With no `pos`, X and Y are not PAR-checked.
    """
    c = _norm_chrom_name(chrom)
    c = c[3:] if c.startswith("CHR") else c
    if c in _ALWAYS_HAPLOID or c in ("M", "MT"):
        return True
    if c not in ("X", "Y"):
        return False
    if pos is None:
        return True
    return not any(in_par(c, pos, b) for b in _PAR)


def expected_ploidy(chrom, sex: str = "", *, pos=None,
                    build=None) -> tuple[int, bool]:
    """(copies, assumed) for a locus on `chrom` in a sample of `sex`.

    `assumed` is True when the answer is a default rather than a fact, so a
    consumer can tell a known hemizygous call from one that merely defaulted.

    Reference blocks previously synthesized `ref * 2` for every locus. On a
    male X, on Y, and on the mitochondrion that manufactures a second allele
    the sample does not have -- and every downstream rule that counts letters
    (`gt.count("G")`) then counts it twice.

    PSEUDOAUTOSOMAL LOCI ARE DIPLOID IN EVERY SAMPLE. A male carries the PAR
    on both X and Y and a female on both X copies, so the sex rules below do
    not apply there. ASMT lies in PAR1; without this a male hom-reference
    block spelled one base at a two-copy locus. Applied only when `pos` and
    `build` are both supplied.
    """
    c = _norm_chrom_name(chrom)
    if c in _ALWAYS_HAPLOID:
        return 1, False
    if pos is not None and in_par(c, pos, build):
        return 2, False
    if c in _Y_CHROM:
        s = str(sex or "").strip().lower()
        if s in ("m", "male", "xy"):
            return 1, False
        if s in ("f", "female", "xx"):
            # ABSENT, not haploid. Zero copies means there is no allele to
            # spell, and a caller that spells `ref * copies` gets "" rather
            # than a fabricated base.
            return 0, False
        return 0, True          # unknown sex: no Y assumed, and flagged
    if c in _SEX_DEPENDENT:
        s = str(sex or "").strip().lower()
        if s in ("m", "male", "xy"):
            return 1, False
        if s in ("f", "female", "xx"):
            return 2, False
        return 2, True          # defaulted, and flagged as such
    return 2, False


def _sex_of(snps_df, override: str = "") -> str:
    if override:
        return override
    try:
        return str(getattr(snps_df, "attrs", {}).get("sex", "") or "")
    except AttributeError:
        return ""


def _block_covers(span, pos) -> bool | None:
    """Whether a declared reference-block span actually contains `pos`.

    Returns None when no span was declared -- which is not the same as a span
    that fails to cover. `block_span` was previously read only to decorate a
    basis string, so a row labeled as a reference block was trusted to speak
    for a position its own span did not contain.
    """
    if span is None or pos is None:
        return None
    lo = hi = None
    if isinstance(span, (tuple, list)) and len(span) == 2:
        lo, hi = span
    elif isinstance(span, str):
        import re as _re
        m = _re.search(r"(\d+)\s*[-:\u2013]\s*(\d+)", span)
        if m:
            lo, hi = m.group(1), m.group(2)
    if lo is None or hi is None:
        return None
    try:
        return int(lo) <= int(pos) <= int(hi)
    except (TypeError, ValueError):
        return None


# ── orientation-aware dosage, for panels that score an effect allele ────────

# ── the canonical allele-dosage accessor ─────────────────────────────────
#: Evidence class a dose was derived from.
EXPLICIT = "explicit"
"""An explicit genotype string was present and its letters were counted."""

REFBLOCK = "refblock"
"""No genotype string; a gVCF reference block asserted hom-reference and the
dose was oriented against the canonical GRCh38 reference base."""

CONFIDENT_REGION = "region_mask"
"""No row at all; a producer-vouched callable-region mask asserted that an
absent variant is absent, and the dose was oriented against the canonical
GRCh38 reference base. Evidence authored by the callset producer, not by the
caller, so it is kept apart from `REFBLOCK`."""

UNRESOLVED = "unresolved"
"""No dose may be asserted. `AlleleDose.reason` says which barrier was hit."""

#: Typed reasons a dose is unresolved. A caller must be able to tell WHY a
#: dose is absent without parsing prose -- "we never typed this locus" and
#: "we typed it but cannot orient the effect allele" are different facts and
#: a coverage denominator that conflates them reports the wrong number.
REASON_RESOLVED = "resolved"
REASON_NO_GENOME = "no parsed genome supplied"
REASON_NOT_IN_CALLSET = "locus not present in the parsed genome"
REASON_NO_EFFECT_ALLELE = "caller declared no effect allele for this locus"
REASON_MALFORMED_GENOTYPE = "genotype string is not a two-base diploid call"
REASON_NO_CALL = "row present but neither an explicit call nor a reference block"
REASON_NO_REFERENCE_COORDINATE = (
    "hom-reference with no canonical GRCh38 reference base; the effect allele "
    "cannot be oriented"
)
REASON_NOT_SINGLE_BASE = (
    "indel or multi-base allele; dosage cannot be derived by base count"
)
#: RC7 G2 (2026-12-02): `resolve_locus` held a block row to DEFAULT_MIN_BLOCK_DEPTH and this accessor did not, so a block at 3x typed a PGx
#: site here that `resolve_locus` called insufficient. The two readers of the same row now agree.
REASON_BLOCK_BELOW_DEPTH_FLOOR = f"reference block below the depth floor ({DEFAULT_MIN_BLOCK_DEPTH}x)"
REASON_INDEL_IN_BLOCK = (
    "reference allele is multi-base; a reference block does not exclude an "
    "indel the caller was never asked about"
)

#: Reasons that mean the SEQUENCING never delivered this locus, as opposed to
#: reasons that mean GenomeLens could not interpret what it delivered. The
#: distinction drives honest coverage phrasing downstream.
_SEQUENCING_GAP_REASONS = (REASON_NOT_IN_CALLSET, REASON_NO_CALL,
                           REASON_INDEL_IN_BLOCK)


@dataclass(frozen=True)
class AlleleDose:
    """How many copies of a declared effect allele a sample carries.

    `dose` is 0, 1, 2 or None. None is never a quiet zero: `callable` is
    False and `reason` names the barrier. `orientation_verified` records
    whether the effect allele was checked against the canonical GRCh38
    alleles of the site: it is True only when the registry places the site and
    the letter is its reference base or a registered alternate (E-424). A
    block-resolved dose is only trustworthy because it was, and an explicit
    dose at a locus with no registry coordinate, or with a letter that is not
    an allele of the site, is a literal letter count that nobody has
    cross-checked for strand.
    """

    dose: int | None
    callable: bool
    source: str
    orientation_verified: bool
    reason: str
    rsid: str = ""
    effect_allele: str = ""
    reference_base: str | None = None

    def __post_init__(self) -> None:
        # A callable dose with no number, or a number presented as
        # uncallable, would let either field be read alone and mislead.
        if self.callable != (self.dose is not None):
            raise ValueError(
                f"AlleleDose for {self.rsid or '?'} is inconsistent: "
                f"callable={self.callable} but dose={self.dose!r}"
            )
        if self.callable and self.reason != REASON_RESOLVED:
            raise ValueError(
                f"AlleleDose for {self.rsid or '?'} is callable but carries "
                f"the unresolved reason {self.reason!r}"
            )
        if not self.callable and self.reason == REASON_RESOLVED:
            raise ValueError(
                f"AlleleDose for {self.rsid or '?'} is uncallable but claims "
                f"to be resolved"
            )

    @property
    def is_sequencing_gap(self) -> bool:
        """True when the genome never delivered this locus.

        False for a locus that WAS delivered and that GenomeLens could not
        interpret -- saying "not covered by your sequencing" about a locus
        we simply failed to orient is a false statement about the data.
        """
        return (not self.callable) and self.reason in _SEQUENCING_GAP_REASONS

    def __int__(self) -> int:
        if self.dose is None:
            raise TypeError(
                f"dose for {self.rsid or '?'} is unresolved ({self.reason}); "
                f"it has no integer value"
            )
        return self.dose


def _unresolved(rsid: str, allele: str, reason: str, ref: str | None = None) -> AlleleDose:
    return AlleleDose(dose=None, callable=False, source=UNRESOLVED,
                      orientation_verified=False, reason=reason,
                      rsid=rsid, effect_allele=allele, reference_base=ref)


def _letter_is_an_allele_at_site(rsid: str, want: str) -> bool:
    """True when the registry places `rsid` as a single-base substitution and `want` is its reference base or a registered alternate on the GRCh38 plus strand.

    This is what `orientation_verified` has to mean (E-424, review round R8, 2026-11-28). It used to mean only that a reference base EXISTED, so the letter T at rs143384 (a site that is A/G) was reported
    verified while no genome carries it: its dose is 0 for everyone, and a model that subtracts the expected score still adds `beta x 2 x af` for it. A letter that is the other strand's or a typo is now
    reported unverified. The dose is still counted and still callable, because the other build's letter at a site inverted between assemblies (`risk.prs._effect_allele`) is a legitimate caller choice
    that is not an allele of the GRCh38 site either; refusing it would stop GRCh37 files at those sites. The product code's own letters are pinned to be alleles of their sites by
    `tests/structure/test_effect_letters_are_alleles.py`. A site with no registry placement, or an insertion or deletion site, cannot be judged and is not verified."""
    if len(want) != 1 or want not in "ACGT":
        return False
    try:
        from core.rsid_coordinates import lookup as _coord
        coord = _coord(rsid)
    except (ImportError, OSError, ValueError, csv.Error):
        return False
    if coord is None or not coord.ref:
        return False
    ref = coord.ref.upper()
    alts = [a.upper() for a in coord.alt_alleles]
    if len(ref) != 1 or any(len(a) != 1 for a in alts):
        return False
    return want in {ref, *alts}


def _dose_without_row(snps_df, rsid: str, want: str, sex: str) -> AlleleDose:
    """Dose at a locus with NO row, which on a variant-only WGS VCF is the
    ordinary representation of homozygous reference.

    Only an external callable-region mask can turn that silence into
    evidence (`resolve_locus` owns that decision, including the build gate,
    the indel exclusion and the ploidy rules). Every other outcome -- no
    mask, outside the region, unknown coordinate -- stays the typed
    "not in the callset" gap. Silence is never read as reference by default.
    """
    obs = resolve_locus(snps_df, rsid, sex=sex)
    if obs.state != MASK_CONFIDENT_HOM_REF:
        return _unresolved(rsid, want, REASON_NOT_IN_CALLSET)
    ref = (obs.ref or "").upper()
    if len(ref) != 1:
        return _unresolved(rsid, want, REASON_INDEL_IN_BLOCK, ref or None)
    if len(want) != 1:
        return _unresolved(rsid, want, REASON_NOT_SINGLE_BASE, ref)
    if not obs.genotype:
        # ploidy unknown or the class is not a substitution: the state is
        # real but there is no allele string to count, so no dose is stated.
        return _unresolved(rsid, want, REASON_NO_CALL, ref)
    copies = len(obs.genotype)
    return AlleleDose(dose=copies if want == ref else 0, callable=True,
                      source=CONFIDENT_REGION, orientation_verified=_letter_is_an_allele_at_site(rsid, want),
                      reason=REASON_RESOLVED, rsid=rsid, effect_allele=want,
                      reference_base=ref)


def allele_dose(snps_df, rsid: str, effect_allele: str, *,
                sex: str = "") -> AlleleDose:
    """Canonical typed dosage accessor. Never raises on absent data.

    THE ORIENTATION RULE, and why this exists rather than a genotype string.
    `core/genome_input.py` deliberately writes `genotype=None, alt_dosage=0`
    for a reference-block hom-ref, and its comment says why:

        "Writing the reference base twice looks harmless and is not: `_dose`
        counts a letter inside a genotype, so any panel entry whose
        pathogenic_allele happens to equal the reference base reads a
        hom-reference position as HOMOZYGOUS AFFECTED. Four entries on this
        panel are in exactly that state, and three of them produced a false
        'affected' claim the first time this ran."

    That decision is correct and it is why every panel doing
    `genotype.count(allele)` silently dropped block-resolved loci: there is
    no genotype string to count. Restoring one would restore the false
    "affected" calls.

    So the dose is derived instead:

      * explicit genotype string -> count the effect allele in it;
      * reference-block hom-ref  -> the sample carries two REFERENCE alleles,
        so the dose is 2 when the effect allele IS the reference base and 0
        when it is not. The reference base comes from the canonical GRCh38
        registry, never from the panel's own assumption about which allele
        is "normal";
      * no registry coordinate -> unresolved. A hom-ref whose reference base
        is unknown cannot be oriented, and guessing 0 would silently score
        every such locus as a non-carrier.
    """
    want = str(effect_allele or "").strip().upper()
    if snps_df is None:
        return _unresolved(rsid, want, REASON_NO_GENOME)
    if not want:
        return _unresolved(rsid, want, REASON_NO_EFFECT_ALLELE)
    if rsid not in getattr(snps_df, "index", ()):
        return _dose_without_row(snps_df, rsid, want, sex)

    from core import assay as _assay
    assay_kind = _assay.assay_of(snps_df)
    sample_sex = _sex_of(snps_df, sex)

    row = snps_df.loc[rsid]
    get = row.get if hasattr(row, "get") else (lambda k, d=None: d)

    ref = None
    try:
        from core.rsid_coordinates import lookup as _coord
        coord = _coord(rsid)
        if coord is not None and coord.ref:
            ref = coord.ref.upper()
    except (ImportError, OSError, ValueError, csv.Error):
        ref = None
    # THE REFERENCE BASE IS THE ASSEMBLY'S OWN, FOR THE BUILD THE INPUT DECLARES (E-716). The table's base is GRCh38's; a GRCh37 input's reference blocks mean the GRCh37 base, which differs at 12 curated
    # sites (rs6025's is the Leiden allele). On a declared GRCh37 frame the base is the recorded GRCh37 one, or unknown (nothing is resolved from a block), never the GRCh38 base by default.
    if _norm_build((getattr(snps_df, "attrs", {}) or {}).get("build")) == "grch37":
        from core.grch37_reference import reference_base as _ref37
        ref = _ref37(rsid, ref)

    gt = _clean_gt(get("genotype", None))
    if gt:
        s = gt.upper().replace(" ", "").replace("-", "")
        if len(s) != 2 or s in ("NAN", "--"):
            return _unresolved(rsid, want, REASON_MALFORMED_GENOTYPE, ref)
        if len(want) != 1:
            return _unresolved(rsid, want, REASON_NOT_SINGLE_BASE, ref)
        # The letters were OBSERVED, so the count stands on its own. It is
        # only `orientation_verified` when a canonical reference base exists
        # to check the effect allele against.
        return AlleleDose(dose=s.count(want), callable=True, source=EXPLICIT,
                          orientation_verified=ref is not None and len(ref) == 1 and _letter_is_an_allele_at_site(rsid, want),
                          reason=REASON_RESOLVED, rsid=rsid,
                          effect_allele=want, reference_base=ref)

    source = str(get("source", "") or "")
    dosage = _to_int(get("alt_dosage", None))
    if "refblock" not in source and dosage != 0:
        return _unresolved(rsid, want, REASON_NO_CALL, ref)

    if "refblock" in source:
        _depth = _to_int(get("depth", None))
        if _depth is not None and _depth < DEFAULT_MIN_BLOCK_DEPTH:
            return _unresolved(rsid, want, REASON_BLOCK_BELOW_DEPTH_FLOOR, ref)
    if ref is None:
        return _unresolved(rsid, want, REASON_NO_REFERENCE_COORDINATE)
    if len(ref) != 1:
        return _unresolved(rsid, want, REASON_INDEL_IN_BLOCK, ref)
    if len(want) != 1:
        return _unresolved(rsid, want, REASON_NOT_SINGLE_BASE, ref)
    return AlleleDose(dose=2 if want == ref else 0, callable=True,
                      source=REFBLOCK, orientation_verified=_letter_is_an_allele_at_site(rsid, want),
                      reason=REASON_RESOLVED, rsid=rsid,
                      effect_allele=want, reference_base=ref)


def effect_allele_dose(snps_df, rsid: str, effect_allele: str) -> int | None:
    """Copies of `effect_allele` at `rsid`, or None when unresolvable.

    Thin projection of `allele_dose` for callers that only need the number.
    Prefer `allele_dose` in new code: it is the only form that can say WHY a
    dose is absent, which is what an honest coverage denominator needs.
    """
    return allele_dose(snps_df, rsid, effect_allele).dose


_GT_SENTINELS = frozenset(("", "NAN", "NONE", "--", "---", "NN", "00", "0"))


def allele_string(snps_df, rsid: str) -> str | None:
    """Allele string for a locus via the canonical resolver.

    The wellness and PGx panels each grew their own `_gt` that read
    `snps_df.loc[rsid]["genotype"]` straight. On a block-compressed callset
    that is wrong in one direction only: a homozygous-reference locus is
    silence inside a reference block, carries no string, and therefore read
    as never tested. `resolve_locus` rebuilds it from the canonical GRCh38
    reference base.

    NO RAW FALLBACK. The first version of this function kept one, on the
    theory that the resolver refuses non-substitutions and a genotyping
    array that typed the ACE I/D indel reports a real `II`/`ID`/`DD` that
    the panels display verbatim. Mutation-testing the fallback showed it
    never fired: `resolve_locus` returns an explicitly recorded string as
    given, sentinel alleles included, and only declines to *synthesize* one
    for a non-substitution it must reconstruct. The fallback was dead code
    shaped like a safety net, so it is gone.

    A caller that needs a *dose* must not count letters in what comes back
    here without first checking the string is two bases from {A,C,G,T} --
    `"II".count("D")` is 0, which is a fabricated negative at a locus that
    was never dose-assessable. Use `allele_dose` for that; it refuses
    non-substitutions by construction.
    """
    if snps_df is None or getattr(snps_df, "index", None) is None:
        return None
    # NO `rsid in index` GUARD. A variant-only WGS VCF carries homozygous
    # reference as silence, so a locus with no row may still be resolvable
    # through a callable-region mask; `resolve_locus` decides, and returns
    # no genotype for every state that is not established reference.
    if rsid in snps_df.index and snps_df.index.duplicated().any():
        snps_df = snps_df[~snps_df.index.duplicated(keep="first")]
    try:
        obs = resolve_locus(snps_df, rsid)
    except Exception as exc:
        logger.warning("resolving %s for its allele string failed (%s: %s); no genotype is returned for it",
                       rsid, type(exc).__name__, exc)
        return None
    if not obs.genotype:
        return None
    s = str(obs.genotype).upper().replace(" ", "").replace("-", "")
    return None if s in _GT_SENTINELS else s


def genotype_or_reference(snps_df, rsid: str, *, sex: str = "") -> str | None:
    """The module-level `_gt` contract, made safe for a variant-only WGS VCF.

    Legacy behavior is kept byte-for-byte where a row carries a genotype
    string (upper-cased, spaces and dashes removed, sentinels such as `NN`
    returned as written for the caller's own filter), so array results do not
    move. Where there is no usable string the typed resolver is asked, and ONLY
    a state that establishes homozygous reference -- a reference block or a
    producer-vouched callable region -- yields a synthesized string. A no-call,
    an out-of-region locus, thin coverage and a locus with no evidence all
    return None: unsupported is not negative. Nothing is written to the frame.

    Measured on the public HG002 benchmark: modules that opened with
    `if rsid not in snps_df.index: return None` left 423 of 814 curated loci
    (the genome had sequenced 745 of them) reported as not tested.
    """
    if snps_df is None or getattr(snps_df, "index", None) is None:
        return None
    if rsid in snps_df.index:
        if snps_df.index.duplicated().any():
            snps_df = snps_df[~snps_df.index.duplicated(keep="first")]
        row = snps_df.loc[rsid]
        raw = row.get("genotype") if hasattr(row, "get") else None
        if raw is not None:
            s = str(raw).upper().replace(" ", "").replace("-", "")
            if s and s not in ("NAN", "NONE"):
                return s
    try:
        obs = resolve_locus(snps_df, rsid, sex=sex)
    except Exception as exc:
        logger.warning("resolving %s from the genome failed (%s: %s); it is reported as having no genotype",
                       rsid, type(exc).__name__, exc)
        return None
    if (obs.is_hom_ref or obs.state == MASK_CONFIDENT_HOM_REF) and obs.genotype:
        return str(obs.genotype).upper().replace(" ", "").replace("-", "") or None
    return None
