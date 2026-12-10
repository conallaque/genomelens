# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pharmacogenomic state: alleles -> haplotype -> phenotype -> drug action.

WHY A SEPARATE STATE LAYER. A star allele is not a SNP. It is a phased
haplotype, and for CYP2D6 it is also a copy number and sometimes a hybrid
gene structure. A pipeline that calls a handful of defining SNPs and prints a
diplotype is asserting phase it never observed and a copy number it never
measured. The result looks identical to a real diplotype call, which is what
makes it dangerous.

THE MISTAKE NOT TO REPEAT.

    pathogenicity != pharmacogenomic relevance

ClinVar records these separately, and a coding variant classed Benign can
still define a clinically important star allele. An earlier resolver in this
repository dropped CYP2C19 *2 because a sole-PGx assertion rule overrode the
star allele's own definition, and TPMT survived only on a trailing "other"
token. A star allele is defined by PharmVar and CPIC, not by a pathogenicity
classification.

WHAT CAPABILITY MEANS HERE. Every gene declares which star alleles this
pipeline actually tests and which clinically significant ones it does not.
A gene whose untested set contains alleles that change the phenotype call is
PARTIAL, and a PARTIAL gene may not report a confident normal-metabolizer
result -- absence of a tested variant is not absence of a variant.
"""
from __future__ import annotations

from dataclasses import dataclass

from core.capabilities import CapabilityState as Support
from core.genomic_finding import (
    EvidenceStatus,
    Modality,
    PgxHaplotypePayload,
    Provenance,
    ResolvedGenomicFinding,
)
from pgx import dpyd as _dpyd
from pgx.frequencies import (  # pgx.core imports expected_activity through here
    expected_activity,
    untested_chance,
)


@dataclass(frozen=True)
class PgxGeneCapability:
    """What this pipeline can and cannot resolve for one gene."""

    gene: str
    tested_star_alleles: tuple[str, ...] = ()
    untested_significant_alleles: tuple[str, ...] = ()
    requires_phase: bool = True
    """Nearly always True: a diplotype is two haplotypes, and two
    heterozygous defining SNPs are ambiguous between *A/*B and *AB/*1."""

    requires_copy_number: bool = False
    copy_number_available: bool = False
    structural_variation_resolvable: bool = False
    identity_status: str = "identity_verified"
    detection: Support = Support.PARTIAL
    interpretation: Support = Support.PARTIAL
    notes: str = ""
    source: str = ""

    @property
    def may_report_normal_metabolizer(self) -> bool:
        """Whether a confident "normal metabolizer" call is defensible.

        False whenever significant alleles go untested: the observation is
        "none of the alleles we test were found", which is a different and
        weaker statement.
        """
        return (not self.untested_significant_alleles
                and self.detection is Support.SUPPORTED)

    @property
    def diplotype_is_inferred(self) -> bool:
        """True when phase or copy number is required and unavailable."""
        return (self.requires_phase
                or (self.requires_copy_number
                    and not self.copy_number_available))


# ── declarations ───────────────────────────────────────────────────────────
#
# `tested_star_alleles` is taken from `pgx.core.GENES`; the untested sets are
# the clinically significant alleles CPIC/PharmVar define that those defining
# SNPs cannot see.

PGX_CAPABILITY: dict[str, PgxGeneCapability] = {
    "CYP2D6": PgxGeneCapability(
        "CYP2D6",
        tested_star_alleles=("*2", "*4", "*10", "*41"),
        untested_significant_alleles=(
            "*5 (whole-gene deletion)", "*1xN/*2xN (duplication)",
            "*13/*36/*68 (hybrid structures)", "*3", "*6", "*9", "*17", "*29"),
        requires_phase=True, requires_copy_number=True,
        copy_number_available=False, structural_variation_resolvable=False,
        detection=Support.PARTIAL, interpretation=Support.PARTIAL,
        notes="THE GENE THAT MOST NEEDS THIS DECLARATION. CYP2D6 phenotype "
              "depends on gene deletions, duplications and hybrid CYP2D6-2D7 "
              "structures that a defining-SNP panel cannot see at all. An "
              "ultrarapid metabolizer arises from a DUPLICATION, so a "
              "SNP-only call can never identify one -- `pgx/core.py` already "
              "says so in its `um_caveat`, and this makes that machine-"
              "readable. A *4 heterozygote could be *4/*1, *4/*5 (which is a "
              "poor metabolizer) or *4/*2xN; the SNPs are identical.",
        source="CPIC CYP2D6 guideline (Crews 2021); PharmVar CYP2D6"),
    "CYP2C19": PgxGeneCapability(
        "CYP2C19",
        tested_star_alleles=("*2", "*17"),
        untested_significant_alleles=("*3", "*4", "*6", "*8", "*35"),
        requires_phase=True,
        detection=Support.PARTIAL, interpretation=Support.PARTIAL,
        notes="*3 is a loss-of-function allele carried at appreciable "
              "frequency in East Asian populations; untested, so a *1/*1 call "
              "in that ancestry is less informative than it looks. *2 and "
              "*17 are the highest-frequency alleles in European ancestry.",
        source="CPIC CYP2C19 guideline (Lee 2022); PharmVar CYP2C19"),
    "CYP2C9": PgxGeneCapability(
        "CYP2C9",
        tested_star_alleles=("*2", "*3", "*5"),
        untested_significant_alleles=("*6", "*8", "*11"),
        requires_phase=True,
        detection=Support.PARTIAL, interpretation=Support.PARTIAL,
        notes="*8 and *11 matter disproportionately in African ancestry; "
              "their absence is an equity issue in the phenotype call, not "
              "just a coverage statistic.",
        source="CPIC CYP2C9 guideline (Karnes 2021)"),
    "CYP3A5": PgxGeneCapability(
        "CYP3A5",
        tested_star_alleles=("*3",),
        untested_significant_alleles=("*6", "*7"),
        requires_phase=True,
        detection=Support.PARTIAL, interpretation=Support.PARTIAL,
        notes="*6 and *7 are non-expressor alleles common in African "
              "ancestry; without them a *1/*1 expressor call is unreliable in "
              "that population.",
        source="CPIC CYP3A5 / tacrolimus guideline (Birdwell 2015)"),
    "TPMT": PgxGeneCapability(
        "TPMT",
        tested_star_alleles=("*3A/*3B", "*3C"),
        untested_significant_alleles=("*2", "*4"),
        requires_phase=True,
        detection=Support.PARTIAL, interpretation=Support.PARTIAL,
        notes="*3A is itself defined by TWO variants in cis, so calling it "
              "from one tag assumes the haplotype. *3B and *3C in trans is a "
              "different genotype from *3A/*1 and the SNPs cannot distinguish "
              "them.",
        source="CPIC thiopurine guideline (Relling 2019)"),
    "NUDT15": PgxGeneCapability(
        "NUDT15",
        tested_star_alleles=("*3",),
        untested_significant_alleles=("*2", "*4", "*5", "*6"),
        requires_phase=True,
        detection=Support.PARTIAL, interpretation=Support.PARTIAL,
        notes="*3 is the predominant loss-of-function allele in East Asian "
              "and Hispanic populations; the others are untested.",
        source="CPIC thiopurine guideline (Relling 2019)"),
    "SLCO1B1": PgxGeneCapability(
        "SLCO1B1",
        tested_star_alleles=("*37", "*5/*15"),
        untested_significant_alleles=("*5 vs *15 discrimination",),
        requires_phase=True,
        detection=Support.PARTIAL, interpretation=Support.PARTIAL,
        notes="rs4149056 is the decreased-function driver and is tested; "
              "distinguishing *5 from *15 needs the *37 variant (rs2306283, "
              "formerly *1B) in phase.",
        source="CPIC statin guideline (Cooper-DeHoff 2022)"),
    "VKORC1": PgxGeneCapability(
        "VKORC1",
        tested_star_alleles=("Hap A (-1639G>A)",),
        untested_significant_alleles=(),
        requires_phase=False,
        detection=Support.SUPPORTED, interpretation=Support.SUPPORTED,
        notes="A single regulatory SNP, used directly in warfarin dosing "
              "algorithms rather than as a haplotype call -- so no phase is "
              "required and the capability is genuinely complete.",
        source="CPIC warfarin guideline (Johnson 2017)"),
    "UGT1A1": PgxGeneCapability(
        "UGT1A1",
        tested_star_alleles=("*80",),
        untested_significant_alleles=("*6 (Asian-predominant)", "*36", "*37"),
        requires_phase=True,
        identity_status="identity_partial",
        detection=Support.PARTIAL, interpretation=Support.PARTIAL,
        notes="*28 is a TA-repeat length polymorphism in the promoter. A tag "
              "SNP is a proxy for a repeat count, and *36/*37 are other "
              "lengths at the same locus -- so the tag cannot distinguish "
              "them. This is a repeat-expansion problem wearing a SNP's "
              "clothes. CPIC gives *80 itself an unknown function and assigns "
              "no phenotype to a diplotype carrying it, so a called tag is "
              "reported as Indeterminate with the phenotype it implies beside "
              "it, estimated (E-455).",
        source="CPIC atazanavir guideline (Gammal 2015); CPIC allele and diplotype tables, 2026-11-30"),
    "HLA-B*57:01": PgxGeneCapability(
        "HLA-B*57:01",
        tested_star_alleles=("B*57:01 tag",),
        untested_significant_alleles=(),
        requires_phase=False,
        identity_status="identity_partial",
        detection=Support.PARTIAL, interpretation=Support.SUPPORTED,
        notes="Interpretation is unambiguous -- a positive result "
              "contraindicates abacavir -- and DETECTION is a tag SNP, which "
              "the carrier row itself declares a proxy rather than the causal "
              "allele. High-value action on a proxy identity.",
        source="FDA abacavir label; CPIC HLA-B*57:01 guideline"),
    "DPYD": PgxGeneCapability(
        "DPYD",
        tested_star_alleles=("*2A (rs3918290)", "*13 (rs55886062)",
                             "c.2846A>T (rs67376798)",
                             "HapB3 through its exonic tag c.1236G>A (rs56038477)"),
        untested_significant_alleles=_dpyd.NOT_TYPED_DPYD_ALLELES,
        requires_phase=True,
        identity_status="identity_verified",
        detection=Support.PARTIAL, interpretation=Support.PARTIAL,
        notes="IDENTITY REPAIRED, see `pgx/dpyd.py`. All four EMA-recommended "
              "variants now have a verified plus-strand identity: the "
              "coding-strand reference base complements the GRCh38 reference "
              "at every locus, which confirms minus-strand orientation and "
              "resolves the exchanged D949V / I560S labels the reconciliation "
              "ledger recorded. Three of the four sit at multiallelic "
              "positions where the wrong complement lands on a DIFFERENT "
              "registered variant, so the intended ALT is declared "
              "explicitly.\n"
              "\n"
              "NOW GENOTYPED IN PRODUCTION. `pgx.core.GENES` carries a "
              "DPYD entry derived from `pgx/dpyd.py`, so these four alleles "
              "are called, phenotyped and rendered on a real run, and the "
              "coverage limit below travels with the actionable row rather "
              "than only with the gene card.\n"
              "\n"
              "HAPB3 IS CALLED FROM A TAG. c.1236G>A (rs56038477) is the "
              "synonymous exonic variant of the HapB3 haplotype; CPIC (January "
              "2024) names the deep-intronic c.1129-5923C>G as the likely cause, "
              "keeps the haplotype definition for tests that type only the tag, "
              "and asks that such a result say the function was inferred, "
              "because in rare cases the cause is absent despite the tag. The "
              "sentence is `pgx.dpyd.HAPB3_TAG_DISCLOSURE`. The HapB3 dose is "
              "also where the vendored guidelines differ (the Italian AIOM/SIF "
              "table 75% for a heterozygote, CPIC and the Spanish table 50%), "
              "and the recommendation says so.\n"
              "\n"
              "Still PARTIAL, not SUPPORTED: the cause of HapB3 and six rarer "
              "variants are not typed, so a Normal Metabolizer call is not a "
              "negative for them. An activity score is refused outright if an "
              "unverified allele would contribute -- DPD activity is the input "
              "to a dose decision that can be fatal if wrong.",
        source="CPIC fluoropyrimidine guideline (Amstutz 2018) and its update notes"),
}


# ── medication context ─────────────────────────────────────────────────────

@dataclass(frozen=True)
class MedicationContext:
    """Whether the drug is actually in play for this person.

    The reason this is required: a PGx result is information about a
    prescribing decision. Where no such decision is pending, the value is
    contingent on one arising, and booking it as present value assumes a
    prescription that may never be written. The existing engine handles this
    with `p_rx`, a population prescription probability -- defensible for a
    population model and NOT the same as an individual with the drug on their
    chart.
    """

    drug: str = ""
    currently_prescribed: bool = False
    prescription_anticipated: bool = False
    indication: str = ""
    source: str = ""

    @property
    def established(self) -> bool:
        return bool(self.drug) and (self.currently_prescribed
                                    or self.prescription_anticipated)


@dataclass(frozen=True)
class PgxResolution:
    """A resolved PGx state plus what it may and may not support."""

    gene: str
    diplotype: str = ""
    phenotype: str = ""
    capability: PgxGeneCapability | None = None
    diplotype_inferred: bool = True
    unmet_requirements: tuple[str, ...] = ()
    finding: ResolvedGenomicFinding | None = None

    @property
    def may_report_phenotype(self) -> bool:
        cap = self.capability
        if cap is None:
            return False
        return cap.interpretation is not Support.UNSUPPORTED

    @property
    def may_report_normal(self) -> bool:
        return bool(self.capability and self.capability.may_report_normal_metabolizer)


def resolve_pgx_state(gene: str, *, diplotype: str = "", phenotype: str = "",
                      allele_1: str = "", allele_2: str = "",
                      activity_score: float | None = None,
                      defining_rsids: tuple[str, ...] = (),
                      caller: str = "", callset: str = "") -> PgxResolution:
    """Build the canonical PGx state for one gene.

    Reports what is missing rather than filling it in. A diplotype derived
    from unphased SNPs is marked inferred, which is the difference between
    "this person is *4/*5" and "we saw a *4-defining variant".
    """
    cap = PGX_CAPABILITY.get(gene)
    unmet: list[str] = []
    if cap is None:
        return PgxResolution(gene=gene, diplotype=diplotype,
                             phenotype=phenotype, capability=None,
                             unmet_requirements=("no capability declaration "
                                                 "for this gene",))
    if cap.requires_phase:
        unmet.append("phase: the diplotype is inferred from unphased defining "
                     "variants, not observed as two haplotypes")
    if cap.requires_copy_number and not cap.copy_number_available:
        unmet.append("copy number: gene deletions and duplications are not "
                     "measured, so a duplication-driven ultrarapid phenotype "
                     "cannot be identified")
    if cap.untested_significant_alleles:
        unmet.append("untested significant alleles: "
                     + ", ".join(cap.untested_significant_alleles))

    evidence = (EvidenceStatus.NOT_ASSESSED
                if cap.detection is Support.UNSUPPORTED
                else EvidenceStatus.POSITIVE if diplotype or phenotype
                else EvidenceStatus.NOT_ASSESSED)

    finding = ResolvedGenomicFinding(
        finding_id=f"pgx:{gene}",
        modality=Modality.PGX_HAPLOTYPE,
        gene=gene, locus=gene,
        identity_status=cap.identity_status,
        evidence_status=evidence,
        provenance=Provenance(source_callset=callset, caller=caller,
                              curated_source="pgx.core.GENES",
                              identity_evidence=cap.source,
                              notes=cap.notes),
        payload=PgxHaplotypePayload(
            gene=gene, diplotype=diplotype, allele_1=allele_1,
            allele_2=allele_2, phenotype=phenotype,
            activity_score=activity_score,
            phase_known=not cap.requires_phase,
            copy_number_known=cap.copy_number_available,
            structural_variation=("unresolved"
                                  if cap.requires_copy_number
                                  and not cap.structural_variation_resolvable
                                  else ""),
            defining_rsids=tuple(defining_rsids),
            tested_alleles=cap.tested_star_alleles,
            untested_alleles=cap.untested_significant_alleles))

    return PgxResolution(gene=gene, diplotype=diplotype, phenotype=phenotype,
                         capability=cap,
                         diplotype_inferred=cap.diplotype_is_inferred,
                         unmet_requirements=tuple(unmet), finding=finding)


def capability_table() -> list[dict]:
    """One row per gene, for the capability matrix."""
    return [{
        "gene": c.gene,
        "detection": c.detection.value,
        "interpretation": c.interpretation.value,
        "identity_status": c.identity_status,
        "n_tested_alleles": len(c.tested_star_alleles),
        "n_untested_significant": len(c.untested_significant_alleles),
        "requires_phase": c.requires_phase,
        "requires_copy_number": c.requires_copy_number,
        "may_report_normal_metabolizer": c.may_report_normal_metabolizer,
        "diplotype_is_inferred": c.diplotype_is_inferred,
        "source": c.source,
    } for c in PGX_CAPABILITY.values()]


def attach_panel_limits(per_gene: dict[str, dict]) -> None:
    """HV-04: each gene result carries the clinically significant alleles its panel cannot test (`pgx.state.PGX_CAPABILITY`, from the CPIC
    and PharmVar definitions), so every edition prints them beside the phenotype; until 2026-11-29 only the partner export read them.

    Adds `untested_alleles`, `untested_line`, `untested_source` and `normal_not_confirmed` (a normal phenotype on a panel that cannot see
    every significant allele: "no tested reduced-function allele found", not a confirmed normal). A gene whose result already states its
    own coverage limit (`coverage_caveat`, DPYD) keeps that sentence and gets no second one; a read-based CYP2D6 call (copy number seen)
    keeps only the single-base alleles it still cannot see when its method says so, and none of the structural ones."""
    for gene, r in per_gene.items():
        cap = PGX_CAPABILITY.get(gene)
        if isinstance(r.get("definition_call"), dict) and r["definition_call"].get("n_positions_read") is not None:
            # E-820: a gene read at every CPIC defining position (pgx/definition_calls.py) lists the alleles THIS input did not read, not a fixed list.
            unread = list(r.get("alleles_not_read") or [])
            r["untested_alleles"] = unread
            r["untested_source"] = "CPIC allele definitions, " + str(r["definition_call"].get("source", ""))
            r["normal_not_confirmed"] = bool(unread) and not r.get("indeterminate") and r.get("phenotype_code") == r.get("normal_code", "NM")
            names = ", ".join(unread[:-1]) + " and " + unread[-1] if len(unread) > 1 else (unread[0] if unread else "")
            r["untested_line"] = (f"Not read in this file at {gene}: {names}. A result here does not rule these out"
                                  + ("; this normal result means no allele that was read changes the call" if r["normal_not_confirmed"] else "") + ".") if unread else ""
            if unread:
                r.update(untested_chance(gene, tuple(unread)))
            continue
        if cap is None or not cap.untested_significant_alleles:
            continue
        alleles = list(cap.untested_significant_alleles)
        if r.get("read_call_tool"):
            alleles = [a for a in alleles if "(" not in a]
        r["untested_alleles"] = alleles
        r["untested_source"] = cap.source
        r["normal_not_confirmed"] = (not r.get("indeterminate") and not cap.may_report_normal_metabolizer
                                     and r.get("phenotype_code") == r.get("normal_code", "NM"))
        if r.get("coverage_caveat") or not alleles:
            r["untested_line"] = ""
            continue
        names = alleles[0] if len(alleles) == 1 else ", ".join(alleles[:-1]) + " and " + alleles[-1]
        r.update(untested_chance(gene))
        r["untested_line"] = (f"Not covered by this panel at {gene}: {names}. A result here does not rule these out"
                              + ("; this normal result means no tested reduced-function allele was found" if r["normal_not_confirmed"] else "")
                              + ".")


def typed_sites_fields(gene: str, gene_def: dict, seen_as: float | None, missing: list[str]) -> dict:
    """HV-09: the fields of a gene withheld as Indeterminate for an untyped required site: the typed sites' own activity score, the untyped
    sites, and its provenance label and basis; {} when the typed sites gave no score."""
    if seen_as is None:
        return {}
    from core.provenance_labels import CALCULATED_FROM_PUBLISHED
    return {**expected_activity(gene, gene_def, seen_as, missing),
            "typed_sites_activity": seen_as,
            "typed_sites_line": f"typed sites alone: activity score {seen_as:g}; untyped: " + ", ".join(missing),
            "typed_sites_label": CALCULATED_FROM_PUBLISHED,
            "typed_sites_basis": ("CPIC activity values of the typed sites only; assumes each untyped site carries no reduced-function "
                                  "allele, which this file cannot show")}
