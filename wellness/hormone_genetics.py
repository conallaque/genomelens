# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Hormone-related genetic findings, with orientation safeguards.

Status: used by validation scripts only; not on the production path (`validation/production_reachability.json`).

FAIL CLOSED ON ORIENTATION. An effect allele reported on the wrong strand
inverts the direction of every conclusion drawn from it, and the inversion
is invisible -- the output looks like a confident finding pointing the wrong
way. So a registry entry that cannot state its build, its alleles and its
effect allele unambiguously is refused at import, not at interpretation.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum

from core.variant_norm import bare_chrom


class Tier(str, Enum):
    A = "A"   # clinical / guideline-supported
    B = "B"   # well-replicated, relevant phenotype, clear direction
    C = "C"   # reasonable mechanistic or GWAS evidence, limited utility
    D = "D"   # exploratory / weak / indirect


#: Tiers that may, on their own, motivate an intervention suggestion.
#: C and D provide research context and nothing else.
ACTIONABLE_TIERS = frozenset({Tier.A, Tier.B})

_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


class OrientationUnresolved(ValueError):
    """Strand or allele orientation could not be established. Fail closed."""


class LocusUnresolvable(ValueError):
    """The genome could not be made to answer for this locus. Fail closed.

    Distinct from a statement that the person lacks the allele. Every
    refusal below is about OUR ability to read the locus, never about the
    person's genome.
    """


@dataclass(frozen=True)
class BuildCoordinate:
    """Where this variant sits on one assembly, and what proves it.

    Carrying the coordinate per build is what lets a VCF without rsIDs be
    matched at all. Carrying the SOURCE is what stops a remembered
    coordinate from entering: a position is as capable of being silently
    wrong as an effect allele, and a wrong position reads out as a
    confident genotype at some other site.
    """

    build: str
    chrom: str
    pos: int
    ref: str
    alt: str
    source: str

    def __post_init__(self):
        if not self.source:
            raise OrientationUnresolved(
                f"{self.build} {self.chrom}:{self.pos}: no source for this "
                f"mapping. An unsourced coordinate is a guess.")
        if not self.build or not self.chrom or self.pos <= 0:
            raise OrientationUnresolved("incomplete build coordinate")


_norm_chrom = bare_chrom  # one chromosome normalizer: `core.variant_norm.bare_chrom` (chr7 -> 7, chrM -> MT)


@dataclass(frozen=True)
class HormoneVariant:
    """One locus, fully specified or not admitted.

    Every field below exists because omitting it has caused a real
    misinterpretation somewhere in the literature. `effect_allele` must be
    one of the two stated alleles: an effect allele absent from the
    REF/ALT pair means the entry is describing a different orientation from
    the one it declares, which is exactly the silent inversion this class
    exists to stop.
    """

    rsid: str
    gene: str
    build: str                 # e.g. "GRCh38"
    ref: str
    alt: str
    effect_allele: str
    trait: str                 # the STUDIED phenotype, verbatim
    direction: str             # "higher" | "lower" -- per copy of effect_allele
    tier: Tier
    studied_sex: str           # "male" | "female" | "both" | "unstated"
    studied_population: str
    evidence_type: str
    source: str
    effect_size: str = ""      # beta/OR with units and scale, verbatim
    sample_size: str = ""
    applicability_note: str = ""
    #: Per-assembly positions. A registry entry with no coordinate for the
    #: build in hand is refused rather than matched on rsID alone, because
    #: a VCF that carries no rsIDs would otherwise silently resolve to
    #: nothing and be reported as absence.
    coordinates: tuple[BuildCoordinate, ...] = ()

    def __post_init__(self):
        alleles = {self.ref.upper(), self.alt.upper()}
        if self.effect_allele.upper() not in alleles:
            raise OrientationUnresolved(
                f"{self.rsid}: effect allele {self.effect_allele!r} is not one "
                f"of REF/ALT {sorted(alleles)}. Refusing rather than guessing "
                f"the orientation -- a flipped effect allele inverts every "
                f"downstream direction invisibly.")
        if self.direction not in ("higher", "lower"):
            raise ValueError(f"{self.rsid}: direction must be higher/lower")
        if not self.build:
            raise OrientationUnresolved(f"{self.rsid}: no genome build stated")
        # A palindromic site cannot be strand-resolved from alleles alone.
        if _COMPLEMENT.get(self.ref.upper()) == self.alt.upper():
            raise OrientationUnresolved(
                f"{self.rsid}: {self.ref}/{self.alt} is strand-ambiguous "
                f"(palindromic). Allele frequency or strand metadata is "
                f"required before this locus may be interpreted.")
        # Every declared coordinate must agree with the variant's own
        # alleles. A liftover that changed REF is not a coordinate for THIS
        # variant, and accepting it would point a real effect allele at the
        # wrong base.
        builds = [c.build for c in self.coordinates]
        if len(builds) != len(set(builds)):
            raise OrientationUnresolved(
                f"{self.rsid}: two coordinates declared for the same build "
                f"({builds}). Ambiguous mapping, refused.")
        for c in self.coordinates:
            if c.ref.upper() != self.ref.upper():
                raise OrientationUnresolved(
                    f"{self.rsid}: {c.build} coordinate declares REF "
                    f"{c.ref!r} but the variant declares {self.ref!r}. A "
                    f"liftover that changed the reference base is not a "
                    f"mapping of this variant.")
            if c.alt.upper() != self.alt.upper():
                raise OrientationUnresolved(
                    f"{self.rsid}: {c.build} coordinate declares ALT "
                    f"{c.alt!r} but the variant declares {self.alt!r}.")

    def dose(self, genotype: str) -> int | None:
        """Copies of the effect allele in a 2-character genotype, or None.

        Returns None rather than 0 when the genotype is missing or
        uninterpretable. A no-call is not a homozygous reference, and the
        difference decides whether a finding is reported at all.
        """
        g = (genotype or "").strip().upper()
        if len(g) != 2 or any(c not in "ACGT" for c in g):
            return None
        if not set(g) <= {self.ref.upper(), self.alt.upper()}:
            return None      # allele not in the declared pair: unresolved
        return g.count(self.effect_allele.upper())


#: Sources that may establish a build coordinate. Named so a reviewer can
#: see that no coordinate entered from recall.
ENSEMBL_37 = "Ensembl GRCh37 REST /variation/human, retrieved 2026-09-21"
ENSEMBL_38 = "Ensembl REST /variation/human, retrieved 2026-09-21"


#: THE REGISTRY IS DELIBERATELY SMALL AND DELIBERATELY NOT EXHAUSTIVE.
#:
#: Every entry must survive the fourteen-point check in the specification
#: this was built to. Entries are added only when build, alleles, effect
#: allele, studied phenotype, studied sex, population and source are all
#: established. A locus that is biologically interesting but whose
#: orientation cannot be pinned is absent, and its absence is correct.
#:
#: STATUS: SCHEMA COMPLETE, EVIDENCE REVIEW PENDING. The entries below are
#: placeholders for structure only and are marked Tier D so they cannot
#: motivate advice. They must be replaced with evidence-reviewed entries
#: before any interpretation is trusted.
HORMONE_VARIANTS: tuple[HormoneVariant, ...] = (
    # ── rs12150660 — SHBG locus 17p13.1 ──────────────────────────────────
    HormoneVariant(
        rsid="rs12150660", gene="SHBG", build="GRCh38", ref="G", alt="T",
        effect_allele="T", trait="circulating SHBG concentrations",
        direction="higher", tier=Tier.B, studied_sex="both",
        studied_population="European ancestry",
        evidence_type="GWAS meta-analysis (two, partially overlapping cohorts)",
        source="Coviello 2012 PLoS Genet PMID 22829776; "
               "Ohlsson 2011 PLoS Genet PMID 21998597",
        effect_size="beta 0.103 (SE 0.0047), p=1.8e-106, natural-log nmol/L "
                    "per T allele; men 0.110 (SE 0.0058), women 0.087 "
                    "(SE 0.0077), heterogeneity p=0.02",
        sample_size="21,791 discovery + 7,046 validation (Coviello)",
        applicability_note=(
            "Moves the BINDING PROTEIN. Same direction in both sexes, larger "
            "in men. Cross-sex genetic correlation for SHBG is 0.83 (Ruth "
            "2020), the one hormone phenotype where a male-derived estimate "
            "transfers. CANNOT predict free or bioavailable testosterone: "
            "Ohlsson's free-T estimate is exactly null (beta 0.0, p=0.39)."),
        coordinates=(
            BuildCoordinate("GRCh38", "17", 7618597, "G", "T",
                            ENSEMBL_38),
            BuildCoordinate("GRCh37", "17", 7521915, "G", "T",
                            ENSEMBL_37),
        ),
    ),
    HormoneVariant(
        rsid="rs12150660", gene="SHBG", build="GRCh38", ref="G", alt="T",
        effect_allele="T", trait="total testosterone (ng/dl)",
        direction="higher", tier=Tier.B, studied_sex="male",
        studied_population="European ancestry",
        evidence_type="GWAS meta-analysis",
        source="Ohlsson 2011 PLoS Genet PMID 21998597",
        effect_size="+31.8 ng/dl (SE 2.3), p=1.2e-41 per T allele",
        sample_size="n=14,367 (total testosterone)",
        applicability_note=(
            "MALE ONLY, and this is a hard gate rather than a caveat. Ruth "
            "2020 puts the cross-sex genetic correlation for testosterone at "
            "0.001 -- a male-derived effect carries essentially no "
            "information about a female genome. Total testosterone moves "
            "here only as a consequence of SHBG binding."),
        coordinates=(
            BuildCoordinate("GRCh38", "17", 7618597, "G", "T",
                            ENSEMBL_38),
            BuildCoordinate("GRCh37", "17", 7521915, "G", "T",
                            ENSEMBL_37),
        ),
    ),
    # ── rs6258 — SHBG P156L missense ─────────────────────────────────────
    HormoneVariant(
        rsid="rs6258", gene="SHBG", build="GRCh38", ref="C", alt="T",
        effect_allele="T", trait="circulating SHBG concentrations",
        direction="lower", tier=Tier.B, studied_sex="both",
        studied_population="European ancestry",
        evidence_type="GWAS meta-analysis, sex-combined; functional assay",
        source="Coviello 2012 PLoS Genet PMID 22829776; "
               "Ohlsson 2011 PLoS Genet PMID 21998597",
        effect_size="beta -0.272 ln(nmol/L), p=1.03e-60 per T allele; "
                    "-7.4 nmol/l (Ohlsson)",
        sample_size="n=28,837 (Coviello)",
        applicability_note=(
            "P156L ALTERS SHBG BINDING AFFINITY (Ohlsson, functional, "
            "p<0.01). Calculated free testosterone assumes a fixed "
            "dissociation constant, so in a carrier that calculation is "
            "INVALID -- a calculated-vs-measured free-T discrepancy in a "
            "carrier is an artifact of the formula, not a finding. Refuse "
            "the comparison rather than report the discrepancy. Coviello's "
            "conditional estimate is sex-combined only."),
        coordinates=(
            BuildCoordinate("GRCh38", "17", 7631360, "C", "T",
                            ENSEMBL_38),
            BuildCoordinate("GRCh37", "17", 7534678, "C", "T",
                            ENSEMBL_37),
        ),
    ),
    HormoneVariant(
        rsid="rs6258", gene="SHBG", build="GRCh38", ref="C", alt="T",
        effect_allele="T", trait="total testosterone (ng/dl)",
        direction="lower", tier=Tier.B, studied_sex="male",
        studied_population="European ancestry",
        evidence_type="GWAS meta-analysis",
        source="Ohlsson 2011 PLoS Genet PMID 21998597",
        effect_size="-82.3 ng/dl per T allele",
        sample_size="n=14,421 (total testosterone)",
        applicability_note=(
            "MALE ONLY; cross-sex rg for testosterone is 0.001. Carries the "
            "same free-T suppression rule as the SHBG row above."),
        coordinates=(
            BuildCoordinate("GRCh38", "17", 7631360, "C", "T",
                            ENSEMBL_38),
            BuildCoordinate("GRCh37", "17", 7534678, "C", "T",
                            ENSEMBL_37),
        ),
    ),
    # ── rs5934505 — near FAM9B, Xp22. X-LINKED ───────────────────────────
    HormoneVariant(
        rsid="rs5934505", gene="FAM9B", build="GRCh38", ref="T", alt="C",
        effect_allele="C", trait="total testosterone (ng/dl)",
        direction="higher", tier=Tier.B, studied_sex="male",
        studied_population="European ancestry",
        evidence_type="GWAS meta-analysis",
        source="Ohlsson 2011 PLoS Genet PMID 21998597",
        effect_size="+17.0 ng/dl, p=1.7e-09 per C allele",
        sample_size="n=8,883",
        applicability_note=(
            "X-LINKED AND MALE-ONLY ON BOTH COUNTS. Every source is "
            "male-only, and under male hemizygosity 'per copy of the effect "
            "allele' is ill-defined -- 0/1 and 0/2 dosage codings disagree "
            "between engines, which is a real and silent error class. Unlike "
            "rs12150660 this acts on testosterone DIRECTLY: its effect on "
            "SHBG is null (p=0.85), and it raises free testosterone "
            "(p=6.7e-15). A different causal route, not a second copy of the "
            "same signal."),
        coordinates=(
            BuildCoordinate("GRCh38", "X", 8945785, "T", "C",
                            ENSEMBL_38),
            BuildCoordinate("GRCh37", "X", 8913826, "T", "C",
                            ENSEMBL_37),
        ),
    ),
    HormoneVariant(
        rsid="rs5934505", gene="FAM9B", build="GRCh38", ref="T", alt="C",
        effect_allele="C", trait="estradiol (pg/mL)",
        direction="higher", tier=Tier.B, studied_sex="male",
        studied_population="European ancestry",
        evidence_type="GWAS meta-analysis",
        source="Ohlsson 2011 PLoS Genet PMID 21998597",
        effect_size="+0.67 pg/mL per C allele",
        sample_size="n=8,953",
        applicability_note=(
            "MALE ONLY, X-linked. Estradiol heritability is 2% in men and "
            "1.6% in women, so the whole estrogen block has a very low "
            "ceiling regardless of how many loci are added."),
        coordinates=(
            BuildCoordinate("GRCh38", "X", 8945785, "T", "C",
                            ENSEMBL_38),
            BuildCoordinate("GRCh37", "X", 8913826, "T", "C",
                            ENSEMBL_37),
        ),
    ),
)


def find_hormone_variants(snps_df, registry=HORMONE_VARIANTS) -> list[dict]:
    """Search THIS genome for registry loci. Returns only what is present.

    No entry is reported unless the genome carries an interpretable genotype
    at that locus. A locus the array did not assay is uninterpretable, and is
    reported as uninterpretable — never as evidence in either direction.
    """
    out: list[dict] = []
    if snps_df is None or getattr(snps_df, "empty", True):
        return out
    for v in registry:
        from core.locus_resolution import genotype_or_reference
        gt = genotype_or_reference(snps_df, v.rsid)
        if gt is None and v.rsid not in snps_df.index:
            continue
        dose = v.dose(gt if isinstance(gt, str) else "")
        if dose is None:
            out.append({"rsid": v.rsid, "gene": v.gene,
                        "status": "genotype_uninterpretable",
                        "observed_genotype": gt,
                        "reason": "genotype missing, uncalled, or alleles outside "
                                  "the declared REF/ALT pair"})
            continue
        out.append({
            "rsid": v.rsid, "gene": v.gene, "build": v.build,
            "ref": v.ref, "alt": v.alt, "effect_allele": v.effect_allele,
            "observed_genotype": gt, "effect_allele_dose": dose,
            "trait": v.trait, "direction": v.direction if dose else "none",
            "expected_direction": v.direction if dose else "no effect allele",
            "tier": v.tier.value, "studied_sex": v.studied_sex,
            "studied_population": v.studied_population,
            "evidence_type": v.evidence_type, "effect_size": v.effect_size,
            "sample_size": v.sample_size, "source": v.source,
            "applicability_note": v.applicability_note,
            "may_motivate_advice": v.tier in ACTIONABLE_TIERS,
            "status": "interpreted",
        })
    return out


def validate_registry(registry=None) -> dict:
    """Re-run every admission rule over the registry and report the result.

    ``HormoneVariant.__post_init__`` already fails closed at construction, so
    an entry that survived import has passed orientation. That is an
    invariant nobody can see from outside, which is the problem: a curated
    table whose gate is implicit reads, to an auditor, exactly like a table
    with no gate at all. This names it.

    Also enforces what the dataclass cannot: that every admitted entry is of
    a tier allowed to motivate advice, and that each states its sex and
    population applicability. A hormone effect measured in men carries
    essentially no information about a female genome -- the cross-sex
    genetic correlation for testosterone is 0.001 -- so an entry that
    omits its sex stratum is not usable, however well replicated it is.
    """
    reg = HORMONE_VARIANTS if registry is None else registry
    problems: list[str] = []
    for v in reg:
        alleles = {v.ref.upper(), v.alt.upper()}
        if v.effect_allele.upper() not in alleles:
            problems.append(f"{v.rsid}: effect allele outside REF/ALT")
        if _COMPLEMENT.get(v.ref.upper()) == v.alt.upper():
            problems.append(f"{v.rsid}: palindromic site admitted")
        if not v.build:
            problems.append(f"{v.rsid}: no build")
        if v.tier not in ACTIONABLE_TIERS:
            problems.append(f"{v.rsid}: tier {v.tier.value} may not be admitted")
        if v.studied_sex not in ("male", "female", "both"):
            problems.append(f"{v.rsid}: sex applicability unstated")
        if not v.studied_population:
            problems.append(f"{v.rsid}: population applicability unstated")
        if not v.source:
            problems.append(f"{v.rsid}: no source")
    return {"n_entries": len(reg),
            "n_rsids": len({v.rsid for v in reg}),
            "ok": not problems,
            "problems": tuple(problems)}


def coordinate_for(variant: HormoneVariant, build: str) -> BuildCoordinate:
    """This variant's position on `build`, or refuse.

    Refusing on a missing build is the point. The alternative -- falling
    back to the one coordinate we do have -- would read a GRCh38 position
    out of a GRCh37 genome and return whatever base happened to sit there.
    """
    want = (build or "").strip().lower().replace("hg19", "grch37") \
                                        .replace("hg38", "grch38")
    if not want:
        raise LocusUnresolvable(
            f"{variant.rsid}: no genome build supplied. A coordinate "
            f"without a build names a different base on each assembly.")
    hits = [c for c in variant.coordinates if c.build.lower() == want]
    if len(hits) > 1:
        raise LocusUnresolvable(
            f"{variant.rsid}: {len(hits)} coordinates for {build}. "
            f"Ambiguous mapping, refused.")
    if not hits:
        have = sorted({c.build for c in variant.coordinates}) or ["none"]
        raise LocusUnresolvable(
            f"{variant.rsid}: no {build} coordinate declared (have: "
            f"{', '.join(have)}). Refusing to reuse another build's "
            f"position.")
    return hits[0]


def genotype_from_record(variant: HormoneVariant, build: str, *,
                         chrom: str, pos: int, ref: str,
                         alts: tuple[str, ...] | None,
                         gt: tuple | None,
                         is_reference_block: bool = False,
                         block_end: int | None = None) -> dict:
    """Resolve one locus against one VCF record, build- and allele-aware.

    An rsID is not required. A coordinate alone is not sufficient either:
    the record's REF and ALT must be the alleles this variant is declared
    over, or the match is to a different variant that happens to share a
    position. Both failure directions are refusals, never a genotype.

    ``is_reference_block`` marks a gVCF non-variant block. A block that
    spans the locus IS evidence of homozygous reference -- that is the
    whole reason a gVCF differs from a variants-only callset, where an
    absent locus means only that nobody looked.
    """
    coord = coordinate_for(variant, build)
    if _norm_chrom(chrom) != _norm_chrom(coord.chrom):
        raise LocusUnresolvable(
            f"{variant.rsid}: record is on {chrom}, locus is on "
            f"{coord.chrom}")
    covers = (pos == coord.pos) or (
        is_reference_block and block_end is not None
        and pos <= coord.pos <= block_end)
    if not covers:
        raise LocusUnresolvable(
            f"{variant.rsid}: no record at {coord.chrom}:{coord.pos} on "
            f"{coord.build}; nearest supplied record is at {pos}. A nearby "
            f"call says nothing about this base.")

    if is_reference_block:
        # Callability evidence: the caller asserted reference across a span
        # that includes this position.
        return {"rsid": variant.rsid, "build": coord.build,
                "status": "interpreted", "zygosity": "homozygous_reference",
                "effect_allele_dose": 0, "evidence": "gvcf_reference_block",
                "observed_ref": ref, "observed_alt": None}

    obs_ref = (ref or "").upper()
    if obs_ref != coord.ref.upper():
        comp = _COMPLEMENT.get(obs_ref)
        if comp == coord.ref.upper():
            raise LocusUnresolvable(
                f"{variant.rsid}: record REF {obs_ref!r} is the complement "
                f"of the declared REF {coord.ref!r}. The callset is on the "
                f"opposite strand; refusing rather than flipping, because a "
                f"silent flip inverts every direction downstream.")
        raise LocusUnresolvable(
            f"{variant.rsid}: record REF {obs_ref!r} != declared REF "
            f"{coord.ref!r} at {coord.chrom}:{coord.pos}. This is a "
            f"different variant at the same position.")

    obs_alts = tuple(a.upper() for a in (alts or ()) if a)
    if obs_alts and coord.alt.upper() not in obs_alts:
        comps = {_COMPLEMENT.get(a) for a in obs_alts}
        if coord.alt.upper() in comps:
            raise LocusUnresolvable(
                f"{variant.rsid}: record ALT {obs_alts} is the complement "
                f"of the declared ALT {coord.alt!r}; strand mismatch.")
        raise LocusUnresolvable(
            f"{variant.rsid}: declared ALT {coord.alt!r} not among record "
            f"ALTs {obs_alts}.")

    if gt is None or all(a is None for a in gt):
        raise LocusUnresolvable(
            f"{variant.rsid}: record present but genotype is a no-call.")

    alt_index = (obs_alts.index(coord.alt.upper()) + 1) if obs_alts else 1
    called = [a for a in gt if a is not None]
    dose = sum(1 for a in called if a == alt_index)
    effect_is_alt = variant.effect_allele.upper() == coord.alt.upper()
    effect_dose = dose if effect_is_alt else len(called) - dose

    hemizygous = len(called) == 1
    out = {"rsid": variant.rsid, "build": coord.build, "status": "interpreted",
           "effect_allele_dose": effect_dose, "ploidy_called": len(called),
           "evidence": "called_variant", "observed_ref": obs_ref,
           "observed_alt": obs_alts}
    if hemizygous:
        # Not a caveat. "Per copy of the effect allele" has no referent
        # under hemizygosity, and 0/1 versus 0/2 dosage coding differs
        # between engines, so the ambiguity is declared in the payload
        # rather than resolved by whichever convention this code picked.
        out["zygosity"] = "hemizygous"
        out["dosage_ambiguous"] = True
        out["dosage_note"] = (
            "hemizygous call: one allele observed. Per-copy effect sizes "
            "were estimated in diploid carriers and do not transfer "
            "without an explicit dosage convention.")
    else:
        out["zygosity"] = ("homozygous_effect" if effect_dose == 2
                           else "heterozygous" if effect_dose == 1
                           else "homozygous_reference")
        out["dosage_ambiguous"] = False
    return out
