# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Canonical representation of a repeat-expansion call, and the rules that
turn a repeat COUNT into a clinical category.

WHY A CANONICAL ADAPTER. Downstream modules must never parse a caller's own
output format. The moment a wellness or economics module reads
ExpansionHunter's JSON directly, the caller's field names and its
idiosyncrasies -- how it spells a no-call, whether it reports one allele or
two, what its confidence interval means -- become part of the scientific
layer, and swapping callers becomes a rewrite rather than a configuration
change.

WHY THE THRESHOLDS ARE PER LOCUS AND NOT A FORMULA. There is no general
repeat-expansion rule. HTT has four categories with a well-established
boundary at 36 and a second at 40. AR has a documented no-consensus gap at
exactly 35 that no generic scheme would reproduce. FMR1's premutation is
defined by instability risk rather than by the carrier's own phenotype, and
its full mutation involves methylation, which a repeat count alone does not
measure. A single threshold system would have to flatten all of that, and
flattening it is how a report tells someone the wrong thing about Huntington
disease.

WHAT THIS MODULE DOES NOT DO. It does not call repeats. Nothing here reads a
BAM. It is the contract a caller's output is translated INTO, plus the
interpretation rules applied afterwards, so that both halves can be tested
without a caller present.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum


class RepeatCallStatus(Enum):
    """Outcome of asking a caller about one repeat locus.

    Separate from the COUNT, because most of these states have no count at
    all and the ones that do are not equally trustworthy. A single
    "repeat_count or None" field would collapse "the caller ran and found a
    normal allele" into "the caller was never run", which is the specific
    confusion this whole module exists to prevent.
    """

    DIRECT_REPEAT_CALL = "direct_repeat_call"
    """A repeat-aware caller ran and produced a count it is confident in."""

    DIRECT_REPEAT_CALL_LOW_CONFIDENCE = "direct_repeat_call_low_confidence"
    """A count was produced with a wide interval, low read support, or at a
    locus where the caller is known to be unreliable. Usable for a positive
    signal that prompts confirmatory testing; NOT usable for a negative."""

    PROXY_ONLY = "proxy_only"
    """A linked SNP was typed. It is evidence about linkage, not a repeat
    length, and can never be converted into a count."""

    NO_SPECIALIZED_CALL = "no_specialized_call"
    """No repeat-aware caller was run. The default state of this pipeline."""

    OUTSIDE_CALLER_RANGE = "outside_caller_range"
    """The expansion exceeds what the read or fragment length can span. The
    honest reading is "at least this long", never an exact count -- and this
    is the ordinary case for large C9orf72 and FMR1 full mutations."""

    UNRESOLVED = "unresolved"
    """The caller ran and could not decide."""

    NOT_ANALYZED = "not_analyzed"
    """The locus was not requested."""

    @property
    def carries_a_count(self) -> bool:
        return self in (RepeatCallStatus.DIRECT_REPEAT_CALL,
                        RepeatCallStatus.DIRECT_REPEAT_CALL_LOW_CONFIDENCE,
                        RepeatCallStatus.OUTSIDE_CALLER_RANGE)

    @property
    def supports_negative_claim(self) -> bool:
        """Whether "no expansion at this locus" may be stated.

        ONLY a confident direct call. A low-confidence call may raise a
        question but cannot close one; a proxy never could; and
        OUTSIDE_CALLER_RANGE is definitionally an under-estimate, so reading
        it as a negative inverts its meaning.
        """
        return self is RepeatCallStatus.DIRECT_REPEAT_CALL


class RepeatCategory(Enum):
    """Locus-appropriate clinical category. Not every locus uses every one."""

    NORMAL = "normal"
    INTERMEDIATE = "intermediate"
    REDUCED_PENETRANCE = "reduced_penetrance"
    PATHOGENIC = "pathogenic"
    FULL_MUTATION = "full_mutation"
    PREMUTATION = "premutation"
    NO_CONSENSUS = "no_consensus"
    """A count inside a documented gap where authorities do not agree. AR at
    exactly 35 is the case this exists for. It is a real finding, not a
    missing one, and must not be rounded into a neighbor."""
    INDETERMINATE = "indeterminate"


@dataclass(frozen=True)
class RepeatCall:
    """One locus, as this pipeline represents it regardless of caller.

    Fields a caller cannot genuinely provide are left None rather than
    defaulted. `read_support` and `confidence_interval` in particular are
    absent from some callers' output, and inventing them would make a weak
    call indistinguishable from a strong one.
    """

    locus: str
    gene: str
    status: RepeatCallStatus
    repeat_motif: str = ""
    caller: str = ""
    caller_version: str = ""
    reference_build: str = ""
    allele_1_repeat_count: int | None = None
    allele_2_repeat_count: int | None = None
    confidence_interval: tuple[tuple[int, int] | None,
                               tuple[int, int] | None] | None = None
    read_support: int | None = None
    repeat_interruptions: str | None = None
    """Interruptions change interpretation at several loci -- ATXN2 CAA and
    FMR1 AGG both stabilize transmission -- so "not assessed" and "none
    found" are different answers and None means the former."""
    pathogenicity_category: RepeatCategory | None = None
    threshold_source: str = ""
    provenance: str = ""

    def __post_init__(self):
        if self.status.carries_a_count and self.allele_1_repeat_count is None:
            raise ValueError(
                f"{self.status.value} asserts a count at {self.locus} and "
                "none was supplied; a status that implies measurement may "
                "not be recorded without the measurement")
        if (not self.status.carries_a_count
                and self.allele_1_repeat_count is not None):
            raise ValueError(
                f"{self.locus} carries a repeat count under status "
                f"{self.status.value}, which did not measure one")
        if (self.pathogenicity_category is not None
                and not self.status.carries_a_count):
            raise ValueError(
                f"{self.locus} is categorized {self.pathogenicity_category.value} "
                f"under status {self.status.value}, which produced no count to "
                "categorize")

    @property
    def longer_allele(self) -> int | None:
        counts = [c for c in (self.allele_1_repeat_count,
                              self.allele_2_repeat_count) if c is not None]
        return max(counts) if counts else None

    @property
    def may_state_no_expansion(self) -> bool:
        return (self.status.supports_negative_claim
                and self.pathogenicity_category is RepeatCategory.NORMAL)


# ══════════════════════════════════════════════════════════════════════════
# LOCUS-SPECIFIC INTERPRETATION RULES
#
# Each locus carries its own ordered bands and its own source. There is no
# shared formula, because the loci genuinely do not share one -- see the
# module docstring. A locus with no researched rule gets NO rule rather than
# a borrowed one.
# ══════════════════════════════════════════════════════════════════════════

@dataclass(frozen=True)
class RepeatLocusRule:
    """Ordered bands for one locus, lowest first."""

    gene: str
    motif: str
    bands: tuple[tuple[int, int | None, RepeatCategory], ...]
    """(low, high_inclusive_or_None, category). Contiguous; gaps are errors."""
    source: str
    inheritance: str = "AD"
    caveat: str = ""
    interruption_note: str = ""
    diseases: tuple[str, ...] = ()
    #: how the rule was sourced: "read_directly", "owner_attested" (a paywalled source, labeled), or "partial"
    verification: str = ""
    #: counted repeat unit as the catalog writes it, when that differs from `motif` (a rotation or the other strand)
    catalog_motif: str = ""
    #: where the bands come from: "primary" (a source read directly) or "strchive" (the curated database, tools/builders/build_repeat_rules.py); "" for the rules written here
    tier: str = ""

    def categorize(self, count: int) -> RepeatCategory:
        for lo, hi, cat in self.bands:
            if count >= lo and (hi is None or count <= hi):
                return cat
        return RepeatCategory.INDETERMINATE


#: Only loci whose thresholds were read from a primary source appear here.
#: Verified 2026-09-13.
REPEAT_RULES: dict[str, RepeatLocusRule] = {
    "HTT": RepeatLocusRule(
        gene="HTT", motif="CAG", diseases=("Huntington disease",), verification="read_directly",
        bands=((0, 26, RepeatCategory.NORMAL),
               (27, 35, RepeatCategory.INTERMEDIATE),
               (36, 39, RepeatCategory.REDUCED_PENETRANCE),
               (40, None, RepeatCategory.PATHOGENIC)),
        source=("GeneReviews, Huntington Disease (NBK1305), read directly: "
                "normal 26 or fewer; intermediate 27-35; reduced-penetrance "
                "36-39; full-penetrance 40 or more."),
        caveat=("An intermediate allele does not cause HD in the carrier but "
                "is unstable in transmission, so it is a REPRODUCTIVE finding "
                "and not a personal-risk one. Expansion occurs far more often "
                "in paternal transmission."),
    ),
    "AR": RepeatLocusRule(
        gene="AR", motif="CAG", inheritance="XL", diseases=("Spinal and bulbar muscular atrophy (Kennedy disease)",), verification="read_directly",
        bands=((0, 34, RepeatCategory.NORMAL),
               (35, 35, RepeatCategory.NO_CONSENSUS),
               (36, 37, RepeatCategory.REDUCED_PENETRANCE),
               (38, None, RepeatCategory.PATHOGENIC)),
        source=("GeneReviews, Spinal and Bulbar Muscular Atrophy "
                "(Kennedy disease), read directly: normal 34 or fewer; "
                "no consensus at exactly 35; reduced penetrance 36-37; "
                "pathogenic 38 or more."),
        caveat=("X-LINKED, and the sex handling is not cosmetic. A "
                "hemizygous male with 38+ is affected; a heterozygous female "
                "is typically asymptomatic because of lower circulating "
                "androgen. Reporting a female carrier with the male "
                "phenotype would be a direct clinical error. The band at "
                "exactly 35 is a documented no-consensus gap and must not be "
                "rounded into either neighbor."),
    ),
}

#: Loci GenomeLens declares but whose thresholds are NOT yet researched to a
#: primary source. Named so the gap is visible; deliberately NOT given
#: borrowed bands.
REPEAT_RULES_NOT_YET_SOURCED = {
    "FMR1": ("CGG. Premutation and full mutation are not a simple count "
             "question -- the full mutation involves promoter methylation, "
             "which a repeat count does not measure, and AGG interruptions "
             "change transmission risk. Requires its own research pass."),
    "DMPK": ("CTG. Congenital, classic and mild forms differ by count and "
             "by parent of origin."),
    "FXN": ("GAA, and RECESSIVE -- interpretation needs both alleles, so a "
            "single-allele rule would be wrong by construction."),
    "C9orf72": ("GGGGCC. Expansions vastly exceed short-read length, so the "
                "usual call is OUTSIDE_CALLER_RANGE rather than a count."),
    "ATXN1": ("CAG, with CAT interruptions that alter pathogenicity."),
}


def _load_sourced_rules() -> None:
    """Add the rules built from the sourced evidence (data/repeat/repeat_rules.json, tools/builders/build_repeat_rules.py) for every locus without one written above, and
    explain, in REPEAT_RULES_NOT_YET_SOURCED, each locus the builder refused to apply and why. Absent file: nothing is added."""
    import json
    from pathlib import Path
    path = Path(__file__).resolve().parents[1] / "data" / "repeat" / "repeat_rules.json"
    if not path.is_file():
        return
    doc = json.loads(path.read_text())
    for gene, r in doc.get("rules", {}).items():
        if gene in REPEAT_RULES:
            continue
        bands = tuple((int(lo), None if hi is None else int(hi), RepeatCategory(cat)) for lo, hi, cat in r["bands"])
        REPEAT_RULES[gene] = RepeatLocusRule(gene=gene, motif=r.get("catalog_motif", "").strip("()*+ ") or "", bands=bands, source=r["source"], inheritance=r["inheritance"],
                                             caveat=r.get("caveat", ""), diseases=tuple(r.get("diseases") or ()), verification=r.get("verification", ""),
                                             catalog_motif=r.get("catalog_motif", ""), tier=r.get("tier", ""))
        REPEAT_RULES_NOT_YET_SOURCED.pop(gene, None)
    for gene, why in doc.get("not_applied", {}).items():
        if gene not in REPEAT_RULES:
            REPEAT_RULES_NOT_YET_SOURCED[gene] = why


_load_sourced_rules()


def categorize(gene: str, count: int) -> tuple[RepeatCategory, str]:
    """Category plus the source that justifies it, or INDETERMINATE.

    Returns INDETERMINATE for a locus with no researched rule rather than
    falling back to a generic threshold. A borrowed boundary is worse than
    no boundary: it looks authoritative and is not.
    """
    rule = REPEAT_RULES.get(gene)
    if rule is None:
        why = REPEAT_RULES_NOT_YET_SOURCED.get(
            gene, "no interpretation rule researched for this locus")
        return RepeatCategory.INDETERMINATE, f"NO SOURCED RULE. {why}"
    return rule.categorize(count), rule.source
