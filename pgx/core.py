# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Pharmacogenomic Phenotyping (CPIC-style)
----------------------------------------

Genotype-to-phenotype translation using the CPIC activity-score model:

    activity = baseline + Σ (function_impact_i × dosage_i)

Each variant contributes a function impact (e.g. LOF = -1.0 per allele,
reduced-function = -0.5, increased-function = +0.5). Summed across both
chromosomes, the resulting activity score is classified into a metabolizer
phenotype, which in turn drives drug-specific recommendations grounded in
published CPIC guidelines.

Caveats (called out in the report):
  * Star-allele calling from SNV/indel data alone is approximate — true
    pharmacogenomic testing also detects gene duplications/deletions
    (most relevant for CYP2D6 ultra-rapid metabolizers) and rare alleles.
    This is a limit of what this pipeline interprets, not of the assay: a
    whole genome contains the reads, but a SNV/indel callset does not carry
    copy number, so the caveat holds for arrays and 30x genomes alike.
  * CYP2D6 ultra-rapid status cannot be detected without CNV data.
  * Phasing (which star allele is on which chromosome) is inferred from
    activity sums and is correct for clinical purposes in nearly all cases
    but is not guaranteed.
"""

import json
import logging
from pathlib import Path
from typing import TYPE_CHECKING

import pandas as pd

from core.evidence import active_reader
from pgx import cpic_tables, definition_calls, drug_phenotypes, hla_direct, hla_drug_rows
from pgx import novelty_panels as _novelty
from pgx.cpic_rules import (
    masked_activity_fields,
    masked_increased_activity,
    phase_fields_for,
    unknown_function_result,
)
from pgx.state import attach_panel_limits, typed_sites_fields

if TYPE_CHECKING:
    from pgx.contracts import PgxResult

logger = logging.getLogger(__name__)

# .parent.parent: this module moved into the pgx package, but the data file
# it reads stays at the repository root. Left at .parent it would resolve
# inside pgx/ and the loader degrades quietly on a missing file.
_DRUG_DB_PATH = Path(__file__).resolve().parent.parent / "data/drug_database.json"
_DRUG_DB_CACHE: list[dict] | None = None


_DRUG_DB_PROVENANCE: dict | None = None


def drug_database_license_block() -> str:
    """Why the drug database may not be used in this build, or ''. Checked on
    every call, never cached: the build mode is read from the environment."""
    from core.data_licence import usable as _licence_usable
    from pgx.pharmgkb import _commercial_build
    ok, why = _licence_usable("pgx_drug_database", commercial=_commercial_build())
    return "" if ok else why


#: CPIC's own tables (CC0), built by scripts/build_cpic_cc0_tables.py. A
#: commercial build reads these instead of the ClinPGx-derived database:
#: same record shape, CPIC level A/B guidelines only.
_CC0_PATH = Path(__file__).resolve().parent.parent / "data/cpic_cc0/drug_table.json"
_CC0_CACHE: list[dict] | None = None
_CC0_PROVENANCE: dict | None = None


def _load_cc0_table() -> list[dict]:
    global _CC0_CACHE, _CC0_PROVENANCE
    if _CC0_CACHE is None:
        try:
            with open(_CC0_PATH) as fh:
                data = json.load(fh)
            _CC0_CACHE = data.get("drugs", [])
            _CC0_PROVENANCE = data.get("provenance") or None
        except (OSError, ValueError, AttributeError):
            _CC0_CACHE = []
    return _CC0_CACHE


def drug_database_source() -> str:
    """Which drug list this build reads: 'clinpgx', 'cpic_cc0', or '' (none)."""
    if not drug_database_license_block() and _load_clinpgx_database():
        return "clinpgx"
    return "cpic_cc0" if _load_cc0_table() else ""


def _load_drug_database() -> list[dict]:
    if drug_database_license_block():
        return _load_cc0_table()   # ClinPGx barred: CPIC's CC0 list instead
    return _load_clinpgx_database() or _load_cc0_table()


def _load_clinpgx_database() -> list[dict]:
    global _DRUG_DB_CACHE, _DRUG_DB_PROVENANCE
    if _DRUG_DB_CACHE is None:
        try:
            with open(_DRUG_DB_PATH) as fh:
                data = json.load(fh)
            if isinstance(data, dict):
                _DRUG_DB_CACHE = data.get("drugs", [])
                _DRUG_DB_PROVENANCE = data.get("provenance") or None
            else:
                _DRUG_DB_CACHE = list(data)
        except (OSError, ValueError, TypeError):
            _DRUG_DB_CACHE = []
    return _DRUG_DB_CACHE


def drug_database_freshness() -> dict:
    """Age and provenance of the drug database, or an explicit unknown.

    WHY THIS EXISTS. The ClinVar table tells a run when it has gone stale
    (`risk/clinical_variants.py`, 45-day threshold, read off a sidecar the
    downloader writes). The drug database did not, and the asymmetry was
    invisible in exactly the way that matters: a run printed "92 drug-database
    matches" with the same confidence at one month old and at one year old,
    because nothing looked at the date. There was no date to look at.

    The CPIC export it derives from is a MANUAL browser download -- there is
    no `setup.py --cpic` yet -- so the honest output here is an age and a
    named threshold, not a promise that anything will refresh itself.

    Returns `available: False` rather than a default age when the file has no
    provenance block. An unknown age reported as fresh is the failure this
    function is for.
    """
    import datetime as _dt

    src = drug_database_source()
    prov = _CC0_PROVENANCE if src == "cpic_cc0" else _DRUG_DB_PROVENANCE
    if not prov or not prov.get("cpic_snapshot_date"):
        return {"available": False, "stale": None, "age_days": None,
                "reason": ("the drug database carries no provenance "
                           "block, so its age is unknown. An unknown age is "
                           "not a fresh one.")}
    try:
        snap = _dt.date.fromisoformat(str(prov["cpic_snapshot_date"]))
    except (TypeError, ValueError):
        return {"available": False, "stale": None, "age_days": None,
                "reason": f"unparseable snapshot date {prov.get('cpic_snapshot_date')!r}"}
    age = (_dt.date.today() - snap).days
    threshold = int(prov.get("staleness_threshold_days") or 120)
    return {
        "available": True,
        "snapshot_date": snap.isoformat(),
        "age_days": age,
        "threshold_days": threshold,
        "stale": age > threshold,
        "n_drugs": prov.get("n_drugs"),
        "source": src,
        "refresh": prov.get("refresh") or "manual CPIC export",
        "message": (f"Drug database is {age} days old "
                    f"(CPIC snapshot {snap.isoformat()}, threshold "
                    f"{threshold}d)." if age > threshold else ""),
    }


def analyze_drug_database(snps_df: pd.DataFrame) -> list[dict]:
    from core.locus_resolution import resolve_locus
    """For every drug entry in data/drug_database.json, report a finding if the
    user has a called genotype for any of the drug's snp_markers.

    Returns one finding per drug entry that has at least one matched SNP.
    """
    findings: list[dict] = []
    drugs = _load_drug_database()
    if not drugs:
        return findings

    if snps_df is None or snps_df.empty:
        return findings
    if 'rsid' in snps_df.columns and snps_df.index.name != 'rsid':
        snps_df = snps_df.set_index('rsid')
    snps_index = snps_df.index

    for entry in drugs:
        markers = entry.get("snp_markers") or []
        matched: list[dict] = []
        for rsid in markers:
            if rsid not in snps_index:
                continue
            # CANONICAL ACCESSOR, NOT THE RAW COLUMN. A block-compressed WGS
            # callset leaves hom-reference loci without a genotype string, so
            # reading the column directly skipped every such marker and the
            # drug database saw only the non-reference subset of the genome.
            gt_str = (resolve_locus(snps_df, rsid).genotype or "").upper()
            gt_clean = gt_str.replace(" ", "").replace("-", "")
            if gt_clean in ("", "NAN", "--", "NONE"):
                continue
            matched.append({"rsid": rsid, "genotype": gt_str})

        if not matched:
            continue

        findings.append({
            "drug": entry.get("drug_name", ""),
            "genes": entry.get("genes", []) or [],
            "snp_markers": markers,
            "matched_snps": matched,
            "n_matched": len(matched),
            "n_markers": len(markers),
            "phenotypes": entry.get("phenotypes", []) or [],
            "recommendation": entry.get("dosing_recommendation", ""),
            # THE WHOLE TABLE, NOT ITS SUMMARY (E-278). `dosing_recommendation`
            # is a flattened summary capped at six phenotype lines by
            # scripts/build_cpic_cc0_tables.py, and the page re-parsed that cap
            # -- so CPIC's own row for the phenotype a person actually HAS was
            # cut from their card wherever the drug's table is large
            # (amitriptyline 27 phenotype lines, sertraline 34). The complete
            # rows sit in the same record; this is the one line that carries
            # them to the renderer. [] for the ClinPGx database, which has no
            # structured rows at all.
            "recommendations": entry.get("recommendations") or [],
            "source": entry.get("source", ""),
        })

    return findings


# ─── Helper ───────────────────────────────────────────────────────────────────
def _dosage(snps_df, rsid: str, allele: str) -> int | None:
    """Effect-allele dosage via the canonical accessor.

    This took a genotype STRING. Star-allele core SNPs that are hom-reference
    sit inside gVCF reference blocks with no string to count, so every one
    returned None and the diplotype was assembled from the explicitly-recorded
    variants alone -- losing callability on exactly the loci that establish a
    *1 (normal-function) haplotype.
    """
    from core.locus_resolution import allele_dose
    return allele_dose(snps_df, rsid, allele).dose


def _indel_dosage(snps_df, rsid: str) -> int | None:
    """Copies of a registry INDEL's alternate allele, or None when unresolved.

    A deletion cannot be counted as a letter inside a two-base genotype, so
    the evidence comes, in order, from:

      1. the ALT count the coordinate back-fill recorded when the caller's own
         record matched the curated allele on its normalized key;
      2. the callset's own evidence at the position (`core.evidence`): a
         covering reference block at adequate depth from a caller that
         performs local reassembly excludes a short indel, and a pileup caller
         or an unidentified one does not -- the caller's capability decides;
      3. with no row at all, a producer-vouched callable-region mask that
         explicitly vouches for indels (`--callable-regions-vouch-indels`).

    A record that overlapped the site without matching it, and every state
    short of those, leaves the site unresolved.
    """
    if snps_df is None:
        return None
    if rsid in snps_df.index:
        row = snps_df.loc[rsid]
        if hasattr(row, "iloc") and getattr(row, "ndim", 1) > 1:
            row = row.iloc[0]
        src = str(row.get("source") or "")
        if "unreconciled" not in src:
            try:
                d = row.get("alt_dosage")
                d = int(float(d)) if d is not None and str(d) not in ("", "nan") else None
            except (TypeError, ValueError):
                d = None
            if d is not None and 0 <= d <= 2 and "refblock" not in src:
                return d
        else:
            return None
    from core.evidence import indel_dose_from_evidence
    d = indel_dose_from_evidence(rsid)
    if d is not None:
        return d
    if rsid in snps_df.index:
        return None
    from core.locus_resolution import MASK_CONFIDENT_HOM_REF, resolve_locus
    try:
        obs = resolve_locus(snps_df, rsid)
    except Exception as exc:                                # noqa: BLE001
        logger.warning("resolving the indel locus %s failed (%s: %s); its dose is left unknown", rsid, type(exc).__name__, exc)
        return None
    if obs.state == MASK_CONFIDENT_HOM_REF and obs.dosage == 0:
        return 0
    return None


# ─── Per-gene activity-score definitions ──────────────────────────────────────
#
# Each gene config:
#   baseline_activity     — full-function diplotype score (usually 2.0)
#   variants              — list of {rsid, effect_allele, star_allele, function_impact,
#                                    name, notes}
#   phenotype_bins        — ordered list of (max_activity, phenotype, code, class)
#
# ONLY CYP2D6 AND CYP2C9 HAVE CPIC-PUBLISHED ACTIVITY-SCORE BANDS. Their bins
# are sourced to Caudle 2020 and Karnes 2021 respectively. CPIC defines every
# other gene here by DIPLOTYPE, not by an activity score -- CYP2C19, TPMT,
# NUDT15, CYP3A5, SLCO1B1 and UGT1A1 all map star-allele pairs straight onto a
# phenotype. Their bins are therefore an activity-score PROXY for a mapping
# CPIC states differently, retained because this module scores per-SNP rather
# than assigning diplotypes. tests/unit/test_pgx_cpic_diplotype_classes.py checks every typed
# diplotype against CPIC's tables (2026-11-30); where a sum cannot reproduce CPIC, a gene
# states the rule it needs instead of moving the bins (pgx/cpic_rules.py; E-336).
#   drug_recs             — list of {drug, phenotype_code → recommendation}
#   cpic_guideline        — reference URL/citation string
#

GENES: dict[str, dict] = {

    # ── CYP2D6 ────────────────────────────────────────────────────────────────
    "CYP2D6": {
        "long_name": "Cytochrome P450 2D6",
        "baseline_activity": 2.0,
        "required_for_normal": ["rs3892097", "rs1065852", "rs28371725"],
        # Single-base deletions a WHOLE-GENOME callset can type and a
        # genotyping array usually cannot. They never withhold a call: on a
        # genome the evidence is read from the file (variant record, covering
        # reference block from a local-assembly caller, or an indel-vouching
        # mask), and where it genuinely is not there the Normal result is kept
        # and CARRIES A NOTE naming the unread sites (`deletion_site_note`).
        "deletion_sites": ["rs35742686", "rs5030655"],
        "structural_unresolved": [
            "*5 whole-gene deletion", "gene duplications (xN)",
            "*13 / *36 / *68 hybrids with CYP2D7"],
        "variants": [  # legacy M33388 names; PharmVar NG_008376.4: 1846G>A g.6866G>A, 100C>T g.5119C>T, 2988G>A g.8008G>A, 2549delA g.7569delA, 1707delT g.6727delT, 2850C>T g.7870C>T, 4180G>C g.9200G>C (E-338)
            {"rsid": "rs3892097",  "effect_allele": "T", "star_allele": "*4",  "function_impact": -1.0,
             "name": "1846G>A (splice defect)", "notes": "Most common LOF in Europeans (~20%)."},
            {"rsid": "rs1065852",  "effect_allele": "A", "star_allele": "*10", "function_impact": -0.75,
             # 100C>T RIDES ON NEARLY EVERY *4. PharmVar 6.2.29's *4 core is 1846G>A alone, but 36 of its 38 suballeles
             # also carry 100C>T (all but *4.012 and *4.034, the case this rule misses beside an unphased *10; E-338), so
             # a *4 chromosome almost always carries this SNP. Scoring it independently subtracted 0.5 a second time
             # for one haplotype. `subsumed_by` makes the scorer attribute only
             # the copies NOT explained by *4 (see _effective_dose): on a
             # *4/*10 diplotype 100C>T is homozygous while 1846G>A is
             # heterozygous, so exactly one copy remains attributable to *10.
             "subsumed_by": "rs3892097",
             "name": "100C>T (P34S)", "notes": "Common reduced-function allele in East Asians."},
            {"rsid": "rs28371725", "effect_allele": "T", "star_allele": "*41", "function_impact": -0.75,
             "name": "2988G>A (intron)", "notes": "Reduced-function allele present at ~9% in Europeans."},
            # TWO NO-FUNCTION FRAMESHIFT DELETIONS, scored as single-base indels.
            # Without them a *3 or *6 chromosome scored as a normal-function
            # one: the public HG001 genome (GeT-RM *3/(*68)+*4, Poor
            # Metabolizer, activity score 0) was called Intermediate with
            # score 1.0 although its *3 deletion was in the VCF.
            #
            # Coordinates are GRCh38 plus-strand and were checked against the
            # reference FASTA: chr22:42128241 CT>C (rs35742686, deletes the T
            # at 42128242) and chr22:42129083 CA>C (rs5030655, deletes the A at
            # 42129084). CYP2D6 lies on the minus strand, so these are the
            # gene-strand 2549delA and 1707delT. `indel: True` routes dosage
            # through the resolver's ALT count, never a letter count.
            {"rsid": "rs35742686", "effect_allele": "del", "indel": True, "star_allele": "*3", "function_impact": -1.0,
             "name": "2549delA (frameshift)", "notes": "No-function allele; ~1-2% in Europeans."},
            {"rsid": "rs5030655",  "effect_allele": "del", "indel": True, "star_allele": "*6", "function_impact": -1.0,
             "name": "1707delT (frameshift)", "notes": "No-function allele; ~1% in Europeans."},
            {"rsid": "rs16947",    "effect_allele": "A", "star_allele": "*2",  "function_impact": 0.0,
             "name": "2850C>T (R296C)", "notes": "Generally normal-function tag SNP."},
            {"rsid": "rs1135840",  "effect_allele": "G", "star_allele": "*2/*4 tag", "function_impact": 0.0,
             "name": "4180G>C (S486T)", "notes": "Haplotype-defining; not independently scored."},
        ],
        # CPIC/DPWG activity-score bands (Caudle et al. 2020, Clin Transl Sci
        # 13:116-124). Both edges were wrong: PM was <=0.25, which reported
        # *4/*10 (AS 0.25 -- a genuine CPIC IM) as a Poor Metabolizer; and IM
        # capped at 1.0, which reported AS 1.25 -- also a CPIC IM -- as Normal.
        # Both errors under-called on one side and over-called on the other, so
        # neither showed up as a consistent bias.
        "phenotype_bins": [
            (0.0,  "Poor Metabolizer (PM)", "PM", "pheno-pm"),
            # AS < 1.25 (Caudle 2020 Table 3: IM is 0 < AS < 1.25, NM is
            # 1.25 <= AS <= 2.25). The classifier is "<= ceiling", so the
            # ceiling sits just under 1.25; scores are rounded to 4 places
            # before binning. 2026-10-01: AS 1.25 (*1/*10, *1/*41) is Normal.
            (1.2499, "Intermediate Metabolizer (IM)", "IM", "pheno-im"),
            (2.25, "Normal Metabolizer (NM)", "NM", "pheno-nm"),
            (10.0, "Ultrarapid Metabolizer (rapid / ultra-rapid)", "UM", "pheno-um"),
        ],
        # REWRITTEN. The previous wording said a "high activity score from SNPs
        # alone usually indicates normal metabolism", which described a score
        # this model cannot produce -- every CYP2D6 impact here is <= 0, so the
        # activity score cannot exceed the 2.0 baseline and never enters the UM
        # band at all. The honest statement is that UM is not assessed, not
        # that a high score should be read cautiously.
        "um_caveat": (
            "Ultrarapid metabolizer (UM) status is NOT ASSESSED here. It is "
            "caused by CYP2D6 gene duplication (*1xN, *2xN), which is a "
            "copy-number change and cannot be detected from SNV/indel data at "
            "any sequencing depth. A Normal Metabolizer result above therefore "
            "does not rule out ultrarapid metabolism. This matters most for "
            "codeine and tramadol, where accelerated conversion to morphine "
            "can cause respiratory depression at a standard dose."
        ),
        "drug_recs": [
            {
                "drug": "Atomoxetine (Strattera)",
                "PM": "Use 50% of standard dose. Slow titration. Monitor for cardiac/sleep side effects.",
                "IM": "Start at lower end of dose range; titrate to response.",
                "NM": "Standard dosing per label.",
                "UM": "May have reduced efficacy at standard dose; clinical monitoring matters more than dose escalation.",
            },
            {
                "drug": "Codeine, Tramadol",
                "PM": "AVOID. Pro-drugs require CYP2D6 for activation; PMs get minimal analgesia. Use morphine, hydromorphone, or non-opioid analgesics.",
                "IM": "Reduced analgesia. Consider alternatives.",
                "NM": "Standard dosing.",
                "UM": "AVOID — UMs produce dangerously high morphine levels and risk respiratory depression. Lethal in children post-tonsillectomy.",
            },
            {
                "drug": "Paroxetine, Fluoxetine, Venlafaxine (SSRIs/SNRIs)",
                "PM": "Lower starting dose or alternative (citalopram, sertraline less 2D6-dependent).",
                "IM": "Standard or modestly reduced dose; monitor side effects.",
                "NM": "Standard dosing.",
                "UM": "May need higher dose; consider non-2D6 alternative if inadequate response.",
            },
            {
                "drug": "Tamoxifen (endocrine breast cancer therapy)",
                "PM": "Major concern — PMs activate tamoxifen to endoxifen poorly. Discuss aromatase inhibitor alternative with oncologist.",
                "IM": "Possible reduced efficacy. Discuss with oncologist.",
                "NM": "Standard dosing.",
                "UM": "Standard dosing.",
            },
            {
                "drug": "Metoprolol, Carvedilol (beta-blockers)",
                "PM": "Start at lower dose; titrate cautiously (higher exposure).",
                "IM": "Start at slightly reduced dose.",
                "NM": "Standard dosing.",
                "UM": "May need higher dose for clinical response.",
            },
        ],
        "cpic_guideline": "CPIC Guideline for CYP2D6 (Crews 2021, Bell 2017, Goetz 2018).",
    },

    # ── CYP2C9 ────────────────────────────────────────────────────────────────
    "CYP2C9": {
        "long_name": "Cytochrome P450 2C9",
        "baseline_activity": 2.0,
        "variants": [
            {"rsid": "rs1799853", "effect_allele": "T", "star_allele": "*2", "function_impact": -0.5, "cpic_allele": "*2",
             "name": "R144C", "notes": "Reduced-function. ~12% European allele frequency."},
            {"rsid": "rs1057910", "effect_allele": "C", "star_allele": "*3", "function_impact": -1.0, "cpic_allele": "*3",
             "name": "I359L", "notes": "Severely reduced function. ~7% European frequency."},
            # rs9332377 WAS HERE AND IS ANNOTATED TO ARVCF/COMT ON CHROMOSOME 22;
            # CYP2C9 is on chromosome 10, so it could never have been called.
            # CPIC/PharmVar define *5 by rs28371686 (c.1080C>G, p.Asp360Glu).
            {"rsid": "rs28371686", "effect_allele": "G", "star_allele": "*5", "function_impact": -0.5, "cpic_allele": "*5",
             "name": "D360E (c.1080C>G)", "notes": "Decreased function (CPIC activity value 0.5). Mostly African ancestry, ~1% allele frequency."},
        ],
        # CPIC CYP2C9 bands (Karnes et al. 2021, Clin Pharmacol Ther
        # 109:302-309, PMID 32779747): PM = AS 0 or 0.5, IM = AS 1 or 1.5,
        # NM = AS 2. The previous 0.25/1.0/2.25 template reported a *2/*3
        # compound heterozygote -- AS 0.5, a Poor Metabolizer -- as
        # Intermediate, and *1/*2 (AS 1.5, ~20% of European chromosomes, a
        # CPIC IM) as Normal. For warfarin and phenytoin the PM-vs-IM
        # distinction changes the starting dose.
        "phenotype_bins": [
            (0.5, "Poor Metabolizer (PM)", "PM", "pheno-pm"),
            (1.5, "Intermediate Metabolizer (IM)", "IM", "pheno-im"),
            (2.0, "Normal Metabolizer (NM)", "NM", "pheno-nm"),
        ],
        "drug_recs": [
            {
                "drug": "Warfarin",
                "PM": "Substantial dose reduction (often 30–50% of typical). Genotype-guided dosing recommended.",
                "IM": "Moderate dose reduction. Genotype-guided dosing recommended.",
                "NM": "Standard initial dose, INR-guided.",
            },
            {
                "drug": "Phenytoin",
                "PM": "Reduce maintenance dose; toxicity risk at standard doses.",
                "IM": "Modest dose reduction; monitor levels.",
                "NM": "Standard dosing.",
            },
            {
                "drug": "NSAIDs (celecoxib, ibuprofen, naproxen)",
                "PM": "Lower starting dose for CYP2C9 substrates with narrow therapeutic index (celecoxib).",
                "IM": "Modest caution.",
                "NM": "Standard dosing.",
            },
            {
                "drug": "Sulfonylureas (glipizide, glyburide)",
                "PM": "Start at lowest dose; titrate carefully — hypoglycemia risk.",
                "IM": "Use lower starting dose.",
                "NM": "Standard dosing.",
            },
        ],
        "cpic_guideline": "CPIC Guideline for CYP2C9 (Karnes 2021).",
    },

    # ── CYP2C19 ───────────────────────────────────────────────────────────────
    "CYP2C19": {
        "long_name": "Cytochrome P450 2C19",
        "baseline_activity": 2.0,
        "variants": [
            {"rsid": "rs4244285",   "effect_allele": "A", "star_allele": "*2",  "function_impact": -1.0,
             "name": "681G>A (splice defect)", "notes": "Most common LOF. ~15% European frequency.", "cpic_function": "No function", "cpic_allele": "*2"},
            {"rsid": "rs12248560",  "effect_allele": "T", "star_allele": "*17", "function_impact": +0.5,
             "name": "-806C>T (promoter)", "notes": "Increased function on its own (~21% European frequency); beside a no-function allele CPIC counts the diplotype Intermediate, so this copy adds nothing to the score.", "cpic_function": "Increased function", "cpic_allele": "*17"},
        ], "no_function_masks_increased": True,  # CPIC: *2/*17 is Intermediate (pgx/cpic_rules.py, E-336)
        "phenotype_bins": [
            (0.25, "Poor Metabolizer (PM)", "PM", "pheno-pm"),
            (1.25, "Intermediate Metabolizer (IM)", "IM", "pheno-im"),
            (2.25, "Normal Metabolizer (NM)", "NM", "pheno-nm"),
            (2.75, "Rapid Metabolizer (RM)", "RM", "pheno-rm"),
            (10.0, "Ultra-rapid Metabolizer (UM)", "UM", "pheno-um"),
        ],
        "drug_recs": [
            {
                "drug": "Clopidogrel (Plavix)",
                "PM": "AVOID. Clopidogrel requires CYP2C19 activation; PMs get minimal antiplatelet effect → high stent thrombosis risk. Use prasugrel or ticagrelor.",
                "IM": "AVOID standard dose. Use prasugrel or ticagrelor unless contraindicated.",
                "NM": "Standard dosing.",
                "RM": "Standard dosing (slightly enhanced antiplatelet effect).",
                "UM": "Standard dosing; effective antiplatelet response.",
            },
            {
                "drug": "PPIs (omeprazole, esomeprazole, lansoprazole, pantoprazole)",
                "PM": "Standard or somewhat reduced dose — higher plasma levels and better acid suppression.",
                "IM": "Standard dose; good response.",
                "NM": "Standard dose.",
                "RM": "Standard dose may have reduced efficacy. Consider higher dose, twice-daily, or alternative.",
                "UM": "Standard dose often inadequate. Use higher-dose / twice-daily PPI or alternative class (e.g., H2 blocker, vonoprazan).",
            },
            {
                "drug": "Citalopram, Escitalopram (SSRIs)",
                "PM": "Reduce dose by ~50%; risk of QT prolongation at higher levels.",
                "IM": "Standard or modestly reduced dose; monitor.",
                "NM": "Standard dosing.",
                "RM": "May need higher dose or alternative SSRI.",
                "UM": "Standard dose often subtherapeutic; consider sertraline or non-2C19 antidepressant.",
            },
            {
                "drug": "Voriconazole (antifungal)",
                "PM": "[pediatrics] Choose an alternative agent that is not dependent on CYP2C19 metabolism as primary therapy in lieu of voriconazole. Such agents include liposomal amphotericin B and posaconazole. In the event that voriconazole is considered to be the most appropriate agent, based on clinical advice, for a patient with poor metabolizer genotype, voriconazole should be administered at a preferably lower than standard dosage with careful therapeutic drug monitoring. (Moderate) ; [adults] Choose an alternative agent that is not dependent on CYP2C19 metabolism as primary therapy in lieu of voriconazole. Such agents include isavuconazole, liposomal amphotericin B, and posaconazole. In the event that voriconazole is considered to be the most appropriate agent, based on clinical advice, for a patient with poor metabolizer genotype, voriconazole should be administered at a preferably lower than standard dosage with careful therapeutic drug monitoring. (Moderate)",
                "IM": "[pediatrics, adults] Initiate therapy with recommended standard of care dosing (Moderate)",
                "NM": "[pediatrics, adults] Initiate therapy with recommended standard of care dosing (Strong)",
                "RM": "[pediatrics] Initiate therapy with recommended standard of care dosing. Use therapeutic drug monitoring to titrate dose to therapeutic trough concentrations. (Moderate) ; [adults] Choose an alternative agent that is not dependent on CYP2C19 metabolism as primary therapy in lieu of voriconazole. Such agents include isavuconazole, liposomal amphotericin B, and posaconazole. (Moderate)",
                "UM": "[pediatrics] Choose an alternative agent that is not dependent on CYP2C19 metabolism as primary therapy in lieu of voriconazole. Such agents include liposomal amphotericin B and posaconazole. (Moderate) ; [adults] Choose an alternative agent that is not dependent on CYP2C19 metabolism as primary therapy in lieu of voriconazole. Such agents include isavuconazole, liposomal amphotericin B, and posaconazole. (Moderate)",
            },
        ],
        "cpic_guideline": "CPIC Guideline for CYP2C19 (Lee 2022).",
    },

    # ── CYP3A5 ────────────────────────────────────────────────────────────────
    "CYP3A5": {
        "long_name": "Cytochrome P450 3A5",
        "baseline_activity": 2.0,  # interpret as "expression units" rather than activity
        "variants": [
            {"rsid": "rs776746", "effect_allele": "C", "star_allele": "*3", "cpic_allele": "*3", "function_impact": -1.0,
             "name": "6986A>G (splice defect)", "notes": "Loss-of-function. ~85% European frequency."},
        ],
        "phenotype_bins": [
            (0.25, "Non-expressor (PM)", "PM", "pheno-pm"),
            (1.25, "Intermediate expressor (IM)", "IM", "pheno-im"),
            (2.25, "Expressor (NM)", "NM", "pheno-nm"),
        ],
        "drug_recs": [
            {
                "drug": "Tacrolimus (immunosuppressant)",
                "PM": "Start at standard dose (most Europeans are PMs / non-expressors).",
                "IM": "Increase initial dose ~1.5×; titrate to trough.",
                "NM": "Increase initial dose ~2×; expressors metabolize tacrolimus rapidly.",
            },
        ],
        "cpic_guideline": "CPIC Guideline for CYP3A5 / Tacrolimus (Birdwell 2015).",
    },

    # ── TPMT ──────────────────────────────────────────────────────────────────
    "TPMT": {
        "long_name": "Thiopurine S-methyltransferase",
        "baseline_activity": 2.0,
        "variants": [
            {"rsid": "rs1142345", "effect_allele": "C", "star_allele": "*3C", "function_impact": -1.0,
             "name": "Y240C", "notes": "Most common European LOF (~4–5% allele frequency)."},
            # SUBSUMED BY *3C (2026-09-26): *3A is ONE allele carrying both
            # A154T and Y240C. Scored independently, a *1/*3A double
            # heterozygote (the common European configuration) read as a
            # POOR metabolizer -- a ~10-fold thiopurine dose cut. Unphased,
            # *3B/*3C in trans (poor) cannot be excluded; the phase caveat
            # below says so.
            {"rsid": "rs1800460", "effect_allele": "T", "star_allele": "*3A/*3B", "function_impact": -1.0,
             "name": "A154T", "notes": "Co-occurs with *3C on the *3A haplotype.",
             "subsumed_by": "rs1142345",
             "phase_caveat": ("A154T and Y240C are both heterozygous: presumed *1/*3A "
                              "(the two changes on one chromosome, the common "
                              "configuration; intermediate metabolizer). *3B/*3C in "
                              "trans (poor metabolizer) cannot be excluded without "
                              "phase; confirm before a thiopurine is dosed.")},
        ],
        "phenotype_bins": [
            (0.25, "Poor Metabolizer (PM)", "PM", "pheno-pm"),
            (1.25, "Intermediate Metabolizer (IM)", "IM", "pheno-im"),
            (2.25, "Normal Metabolizer (NM)", "NM", "pheno-nm"),
        ],
        "drug_recs": [
            {
                "drug": "Azathioprine, 6-Mercaptopurine, Thioguanine",
                "PM": "Use ALTERNATIVE drug or 10× dose reduction with intensive CBC monitoring. Risk of life-threatening neutropenia at standard doses.",
                "IM": "Start at 30–80% of standard dose. Slow titration. Monitor CBC weekly initially.",
                "NM": "Standard starting dose. Monitor CBC.",
            },
        ],
        "cpic_guideline": "CPIC Guideline for TPMT and NUDT15 (Relling 2019).",
    },

    # ── NUDT15 ────────────────────────────────────────────────────────────────
    "NUDT15": {
        "long_name": "Nudix hydrolase 15 (thiopurine sensitivity)",
        "baseline_activity": 2.0,
        "variants": [
            {"rsid": "rs116855232", "effect_allele": "T", "star_allele": "*3", "cpic_allele": "*3", "function_impact": -1.0,
             "name": "R139C", "notes": "Critical LOF variant in East/South Asian populations (~10%)."},
        ],
        "phenotype_bins": [
            (0.25, "Poor Metabolizer (PM)", "PM", "pheno-pm"),
            (1.25, "Intermediate Metabolizer (IM)", "IM", "pheno-im"),
            (2.25, "Normal Metabolizer (NM)", "NM", "pheno-nm"),
        ],
        "drug_recs": [
            {
                "drug": "Azathioprine, 6-Mercaptopurine, Thioguanine",
                "PM": "Use ALTERNATIVE drug or ≥10× dose reduction. Severe myelosuppression risk.",
                "IM": "Start at 30–50% of standard dose. Monitor CBC weekly.",
                "NM": "Standard dosing (in the absence of TPMT variants).",
            },
        ],
        "cpic_guideline": "CPIC Guideline for TPMT and NUDT15 (Relling 2019).",
    },

    # ── SLCO1B1 ───────────────────────────────────────────────────────────────
    "SLCO1B1": {
        "long_name": "Solute carrier organic anion transporter 1B1",
        "baseline_activity": 2.0,
        "variants": [
            {"rsid": "rs4149056", "effect_allele": "C", "star_allele": "*5/*15", "function_impact": -1.0, "cpic_allele": "*5",
             "name": "V174A", "notes": "Decreased transporter function. ~15% European allele frequency."},
            {"rsid": "rs2306283", "effect_allele": "G", "star_allele": "*37", "function_impact": +0.0,
             "name": "N130D (c.388A>G; formerly *1B)", "notes": "Normal function on its own (CPIC *37); with rs4149056 it defines *15."},
        ],
        # CPIC'S OWN PHENOTYPE NAMES, NOT METABOLIZER LANGUAGE (E-456). The 2022 statin guideline names an SLCO1B1 result
        # Increased, Normal, Decreased or Poor Function (CPIC API `gene_result`, 2026-11-30); the engine had the pre-2022
        # names AND had them a tier out, so *5/*5 (CPIC Poor Function) read "Decreased Function" and *1/*5 (CPIC Decreased
        # Function) read "Intermediate Function". The codes stay PM/IM/NM, which key `drug_recs` and the econ readers.
        # Increased Function needs *14 or *20, whose second defining site (rs11045819) this panel does not type, so
        # `unreachable_phenotypes` declares the band unreachable until it does.
        "phenotype_bins": [
            (0.25, "Poor Function", "PM", "pheno-pm"),
            (1.25, "Decreased Function", "IM", "pheno-im"),
            (2.25, "Normal Function", "NM", "pheno-nm"),
            (3.25, "Increased Function", "IF", "pheno-um"),
        ],
        "drug_recs": [
            {
                "drug": "Simvastatin",
                "IF": "Prescribe desired starting dose and adjust doses based on disease-specific guidelines. (Strong)",
                "PM": "Prescribe an alternative statin depending on the desired potency (see Figure 1 of PMID: 35152405 for recommendations for alternative statins). (Strong)",
                "IM": "Prescribe an alternative statin depending on the desired potency (see Figure 1 of PMID: 35152405 for recommendations for alternative statins). If simvastatin therapy is warranted, limit dose to <20mg/day. (Strong)",
                "NM": "Prescribe desired starting dose and adjust doses based on disease-specific guidelines. (Strong)",
            },
            {
                "drug": "Atorvastatin, Pitavastatin",
                "IF": "Standard dosing.",
                "PM": "Use lower dose or switch to rosuvastatin/pravastatin (less SLCO1B1-dependent).",
                "IM": "Standard or modestly reduced dose; monitor for muscle symptoms.",
                "NM": "Standard dosing.",
            },
            {
                "drug": "Rosuvastatin, Pravastatin",
                "IF": "Standard dosing.",
                "PM": "Less SLCO1B1-dependent; usually safer choice. Still monitor for muscle symptoms.",
                "IM": "Generally well-tolerated.",
                "NM": "Standard dosing.",
            },
        ],
        "cpic_guideline": "CPIC Guideline for Statins and SLCO1B1 (Cooper-DeHoff 2022, PMID 35152405); phenotype names from CPIC `gene_result`, 2026-11-30.",
    },

    # ── VKORC1 ────────────────────────────────────────────────────────────────
    "VKORC1": {
        "long_name": "Vitamin K Epoxide Reductase Complex 1",
        "baseline_activity": 2.0,
        "variants": [
            {"rsid": "rs9923231", "effect_allele": "T", "star_allele": "Hap A (-1639 G>A)", "function_impact": -1.0,
             "name": "-1639 G>A promoter", "notes": "A allele lowers VKORC1 expression → increased warfarin sensitivity."},
        ],
        "phenotype_bins": [
            (0.25, "High Warfarin Sensitivity", "PM", "pheno-pm"),
            (1.25, "Intermediate Warfarin Sensitivity", "IM", "pheno-im"),
            (2.25, "Normal Warfarin Sensitivity", "NM", "pheno-nm"),
        ],
        "drug_recs": [
            {
                "drug": "Warfarin",
                "PM": "Substantial dose reduction (often 50–70% of standard). Combined with CYP2C9 variants requires careful genotype-guided dosing.",
                "IM": "Modest dose reduction.",
                "NM": "Standard starting dose, INR-guided.",
            },
        ],
        "cpic_guideline": "CPIC Guideline for Warfarin (Johnson 2017).",
    },

    # ── UGT1A1 ────────────────────────────────────────────────────────────────
    "UGT1A1": {
        "long_name": "UDP-glucuronosyltransferase 1A1",
        "baseline_activity": 2.0,
        "variants": [
            # CPIC gives *80 itself Unknown function and no phenotype to a diplotype carrying it, so the tag's own inference prints beside an
            # Indeterminate call rather than as a score; pgx/cpic_rules.py states the rule and its source (E-455).
            {"rsid": "rs887829", "effect_allele": "T", "star_allele": "*80", "function_impact": 0.0, "inferred_impact": -1.0, "cpic_function": "Unknown function",
             "name": "*80 (rs887829 T), a tag for *28/*37", "notes": "Unknown function on its own (CPIC); in very high linkage disequilibrium with the *28 TA7 promoter repeat that reduces UGT1A1 expression."},
        ], "unknown_function_indeterminate": True,
        "phenotype_bins": [
            (0.25, "Poor Metabolizer (PM)", "PM", "pheno-pm"),   # the panel reads the tag, not the repeat, so the label does not name *28/*28 (E-455)
            (1.25, "Intermediate Metabolizer (IM)", "IM", "pheno-im"),
            (2.25, "Normal Metabolizer (NM)", "NM", "pheno-nm"),
        ],
        "drug_recs": [
            {
                "drug": "Irinotecan (chemotherapy)",
                "PM": "Reduce dose 30–50%. Severe neutropenia and diarrhea risk at standard doses.",
                "IM": "Consider modest dose reduction. Monitor for toxicity.",
                "NM": "Standard dosing.",
            },
            {
                "drug": "Atazanavir (HIV protease inhibitor)",
                "PM": "Higher rates of clinically detectable jaundice (cosmetic). No dose change needed.",
                "IM": "Mild jaundice possible.",
                "NM": "Standard.",
            },
        ],
        "cpic_guideline": "CPIC Guideline for Atazanavir and UGT1A1 (Gammal 2015, PMID 26417955). Irinotecan is a CPIC level A pair with no CPIC guideline; the dose advice below follows the DPWG.",
    },

    # ── HLA-B*57:01 (binary, not activity-based) ──────────────────────────────
    "HLA-B*57:01": {
        "long_name": "HLA-B*57:01 (abacavir hypersensitivity allele)",
        "baseline_activity": 2.0,  # unused — we override classification below
        "binary_test": True,
        "variants": [
            # TAG REPLACED. This was rs763035, which is not an HLA-B*57:01 tag
            # at all: it sits at 6:32,427,067 in the class II region, roughly a
            # megabase from HLA-B, and dbSNP records no risk association for
            # it. The validated proxy is rs2395029 (HCP5, 6:31,464,002, risk
            # allele G) -- adjacent to HLA-B, annotated risk-factor /
            # likely-risk-allele / pathogenic, and reported ~99.9% predictive
            # in Europeans (Mallal et al. 2008 NEJM, PREDICT-1; CPIC abacavir
            # guideline, Martin et al. 2014, PMID 24561393).
            #
            # HOW THIS WAS FOUND, because it matters: correcting effect-allele
            # strand across this module flipped rs763035 from "T" to "A" on the
            # evidence that the site's alleles are G/A. That was right about the
            # strand and wrong about the entry -- it made a bogus tag CALLABLE
            # and produced a positive abacavir hypersensitivity finding, priced
            # at $520, on a genome that cannot be assessed for B*57:01 at all.
            # A strand correction is only as good as the variant it corrects.
            #
            # rs2395029 is not called in the reference input, so this test now
            # returns indeterminate -- which is the honest answer. LD for
            # rs2395029 is also unvalidated in African and Asian cohorts and at
            # least one B*57:01-positive sample has been reported SNP-negative,
            # so a positive here is screen-then-confirm, never standalone.
            {"rsid": "rs2395029", "effect_allele": "G", "star_allele": "B*57:01 tag", "function_impact": 0,
             "name": "HLA-B*57:01 proxy (HCP5)", "notes": "Validated tag SNP for HLA-B*57:01. Direct HLA typing remains the gold standard; a positive requires confirmation."},
        ],
        "phenotype_bins": [],
        "drug_recs": [
            {
                "drug": "Abacavir (HIV)",
                "POS": "CONTRAINDICATED. Severe hypersensitivity risk (5–8% of carriers; can be fatal). HLA-B*57:01 status MUST be confirmed by direct HLA typing before abacavir prescription — do not rely on SNP-array proxy alone.",
                "NEG": "Standard abacavir use; routine hypersensitivity monitoring.",
            },
        ],
        "cpic_guideline": "CPIC Guideline for HLA-B and Abacavir (Martin 2014).",
    },
}


# ─── DPYD, DERIVED RATHER THAN DECLARED ───────────────────────────────────────
# `pgx/dpyd.py` stays the single authority for DPYD allele identity, activity
# values and dosing. Hand-copying its table into a second literal here would
# create exactly the duplicate-authority defect this repository has been
# removing: two dosing tables that can drift, in a gene where the wrong dose is
# fatal. So the gene definition is COMPUTED from that module at import time.
#
# WHICH ALLELES ARE SCORED. `verified_alleles()` returns the alleles whose
# plus-strand identity is established, and only those are typed. Until 2026-11-23 that
# was three of the four EMA-recommended variants: HapB3 (rs56038477, c.1236G>A) was absent
# from the REF-verified dbSNP extract, so it could not be genotyped and was disclosed as a
# coverage limit, because a person who carried HapB3 and nothing else scored as a Normal
# Metabolizer. Its identity is now verified (`pgx/dpyd.py`), so all four are typed, and the
# limit that remains is stated: HapB3 is called through its exonic TAG, and the rarer
# variants are not typed.
class DpydIdentityRefused(Exception):
    """The declared DPYD identity gate refused; DPYD must not be offered."""


def _dpyd_gene_def() -> dict:
    """Build the DPYD activity-score definition from `pgx.dpyd`."""
    from pgx import dpyd as _d

    # THE DECLARED GATE, ACTUALLY CONSULTED. `core.curated_sources.DECLARED`
    # names `pgx.dpyd.audit_identity_declarations` as the identity gate for
    # `pgx.dpyd.DPYD_ALLELES`. While DPYD was unreachable, nothing outside the
    # tests ever called it -- a gate declared in one place and honored in none
    # of the paths it governs, which is the defect class this repository has
    # been removing. DPYD is now on the production import path, so the gate is
    # consulted here, where it can still prevent the gene being offered.
    if (_identity_problems := _d.audit_identity_declarations()):
        raise DpydIdentityRefused("; ".join(_identity_problems))

    # `pgx.dpyd.activity_score` starts both alleles at normal function and
    # subtracts (1.0 - activity_value) per variant copy. This scorer ADDS
    # function_impact, so the impact is the negated deficit.
    variants = []
    for _rs in _d.verified_alleles():
        _a = _d.DPYD_ALLELES[_rs]
        _notes = _a.identity_evidence
        if _a.mislabelled_as:
            _notes += (f". Elsewhere mislabelled as {_a.mislabelled_as}; "
                       f"identity confirmed by coordinate, not by name")
        if _a.tag_of:
            _notes += f". Called as a tag: the function is inferred from this variant, which stands in for {_a.tag_of}"
        variants.append({
            "rsid": _rs,
            "effect_allele": _a.plus_alt,
            "star_allele": _a.star_allele,
            "function_impact": _a.activity_value - 1.0,
            "name": f"{_a.coding} ({_a.protein})",
            "notes": _notes,
        })

    # Bins derived by asking `pgx.dpyd.phenotype_for` about every score this
    # panel can actually produce, so the bands cannot disagree with it. Each
    # threshold is the HIGHEST achievable score in its band, which is what
    # `_classify`'s `activity <= max_act` test consumes.
    _step = 0.5
    _lattice = [round(_i * _step, 4)
                for _i in range(0, int(2.0 / _step) + 1)]
    _bands: list[tuple[float, str]] = []
    for _s in _lattice:
        _label = _d.phenotype_for(_s)
        if _bands and _bands[-1][1] == _label:
            _bands[-1] = (_s, _label)
        else:
            _bands.append((_s, _label))
    _CSS = {"PM": "pheno-pm", "IM": "pheno-im", "NM": "pheno-nm"}
    bins = [(_max, _label, _label.split("(")[-1].rstrip(")"),
             _CSS[_label.split("(")[-1].rstrip(")")])
            for _max, _label in _bands]

    _cov = _d.coverage_caveat()

    # ONE PHENOTYPE BAND, ONE DOSE -- ONLY IF THE SOURCE AGREES. A band is a
    # set of genotypes, and a band-level dose sentence is honest only when the
    # per-genotype table gives the same dose for every genotype this panel can
    # produce in that band. Reading a single key would state *2A's dose for a
    # c.2846A>T carrier and would not notice if the two ever diverged, which is
    # a wrong-dose claim in a gene where the wrong dose is fatal.
    def _agreed(suffixes: list[str], band: str) -> str:
        doses = {_d.DPYD_DOSE_BY_GENOTYPE[k] for k in suffixes}
        if len(doses) != 1:
            raise ValueError(
                f"DPYD {band} doses disagree across covered genotypes "
                f"({sorted(doses)}); a single band sentence would misstate "
                f"at least one of them")
        return doses.pop()

    # Per-allele genotype keys for the covered alleles, in the table's own
    # notation: reference homozygote, heterozygote, variant homozygote.
    _keys = {"rs3918290": ("c.1905+1GG", "c.1905+1GA", "c.1905+1AA"),
             "rs55886062": ("c.1679TT", "c.1679TG", "c.1679GG"),
             "rs67376798": ("c.2846AA", "c.2846AT", "c.2846TT"),
             "rs56038477": ("c.1236GG", "c.1236GA", "c.1236AA"),
             "rs115232898": ("c.557AA", "c.557AG", "c.557GG")}
    # NO SILENT SKIP. A `_rs in _keys` filter here would quietly exclude any
    # newly verified allele from the agreement check -- and HapB3's het dose is
    # 75% in the AIOM table and 50% elsewhere, so the IM sentence would keep
    # claiming 50% for a genotype whose sources disagree. An allele good enough
    # to score is good enough to have its dose checked.
    _missing = [_rs for _rs in _d.verified_alleles() if _rs not in _keys]
    if _missing:
        raise ValueError(
            f"DPYD allele(s) {', '.join(_missing)} are scored but have no "
            f"per-genotype dose keys, so their band dose cannot be checked "
            f"for agreement")
    _covered = [_keys[_rs] for _rs in _d.verified_alleles()]
    _hom_ref_dose = _agreed([k[0] for k in _covered], "normal-metabolizer")
    # THE INTERMEDIATE BAND states one dose for the genotypes the table's source agrees on; a genotype the vendored guidelines DISAGREE on
    # (`pgx.dpyd.DPYD_DOSE_DISAGREEMENTS`) is named with each source and its number, never resolved by picking one.
    _het_dose = _agreed([c[1] for c in _covered if c[1] not in _d.DPYD_DOSE_DISAGREEMENTS], "intermediate-metabolizer")
    _het_exceptions = _d.het_dose_exceptions(_keys)
    # THE POOR-METABOLIZER BAND is the genotypes whose activity score is below 1.0, which only the no-function alleles reach when
    # homozygous; a decreased-function allele (c.2846A>T, HapB3) homozygous scores 1.0 and is an intermediate metabolizer.
    _hom_var_dose = _agreed([_keys[_rs][2] for _rs in _d.verified_alleles() if _d.DPYD_ALLELES[_rs].activity_value == 0.0],
                            "poor-metabolizer")

    return {
        "long_name": "Dihydropyrimidine dehydrogenase",
        "baseline_activity": 2.0,
        "variants": variants,
        "phenotype_bins": bins,
        "coverage_caveat": _cov,
        "drug_recs": [{
            "drug": "Fluorouracil (5-FU), Capecitabine",
            "NM": _hom_ref_dose.capitalize()
                  + ". Standard monitoring for fluoropyrimidine toxicity.",
            "IM": "Reduce the starting dose to " + _het_dose
                  + ", then titrate on toxicity and clinical judgment." + _het_exceptions,
            "PM": "Guideline recommendation: " + _hom_var_dose
                  + ". Standard doses carry a risk of early-onset "
                    "life-threatening toxicity.",
        }],
        "cpic_guideline": ("CPIC Guideline for DPYD and Fluoropyrimidines. "
                           + _d.DOSE_SOURCE),
    }


# FAIL CLOSED BY OMISSION, NOT BY CRASHING. If the identity gate refuses, the
# honest outcome is that this panel does not offer DPYD at all -- not that the
# whole report dies, and emphatically not that DPYD is genotyped anyway on a
# declaration the gate rejected. `DPYD_IDENTITY_REFUSAL` records why, so the
# absence is observable rather than silent.
DPYD_IDENTITY_REFUSAL: str = ""
try:
    GENES["DPYD"] = _dpyd_gene_def()
except DpydIdentityRefused as _exc:
    DPYD_IDENTITY_REFUSAL = str(_exc)


# ─── Core analysis ────────────────────────────────────────────────────────────
def _pgx_confidence(callable_variants: int, total_variants: int) -> tuple:
    """Map defining-variant coverage to an explicit confidence level.

    PGx phenotyping from a SNV/indel callset is inherently approximate (it
    cannot see gene duplications/deletions or rare alleles), so coverage maps
    to at most "high" only when every defining variant for the gene was typed.
    Returns (confidence, note).
    """
    if callable_variants == 0:
        return "none", (
            f"0 of {total_variants} defining variant(s) typed — phenotype cannot "
            "be determined and is reported as indeterminate."
        )
    pct = 100 * callable_variants / max(total_variants, 1)
    base = f"{callable_variants} of {total_variants} defining variant(s) typed"
    if pct < 50:
        return "low", (
            f"{base} (<50%). Untyped variants may carry star alleles that would "
            "change this call; treat as provisional."
        )
    if pct < 100:
        return "moderate", (
            f"{base}. Some defining variants were not typed; rare alleles on "
            "untyped sites cannot be excluded."
        )
    return "high", (
        # ASSAY-NEUTRAL ON PURPOSE. This said "SNP arrays still cannot
        # resolve gene duplications/deletions", which is a false statement
        # about a 30x whole genome -- and the limit here is not the assay at
        # all, it is that this pipeline interprets a SNV/indel callset. A
        # reference block raising SNP callability does not resolve copy
        # number, so the caveat has to survive the wording fix.
        f"{base} (full panel). Note: star-allele calling from SNV/indel data "
        "cannot resolve gene duplications or deletions, or rare alleles on "
        "sites this panel does not define."
    )


#: Drugs whose CYP2D6 recommendation INVERTS between the reachable ceiling
#: and the unreachable band above it. For a pro-drug opioid the normal-
#: metabolizer action is "standard dosing" and the ultrarapid action is
#: "AVOID -- lethal in children post-tonsillectomy". Those are not shades of
#: the same advice.
_PRODRUG_INVERSION = ("codeine", "tramadol")


def _guard_unreachable_recommendations(recs, code, unreachable, at_ceiling=True):
    """Withhold a dosing instruction the data cannot support.

    THE CONTRADICTION THIS RESOLVES. The module already discloses that an
    activity-score ceiling of 2.0 cannot reach the 2.25 ultrarapid threshold,
    so a reported "normal metabolizer" does not exclude UM. It then served the
    NM row unchanged -- "Standard dosing." for codeine and tramadol -- beside
    its own UM row reading "AVOID ... risk respiratory depression. Lethal in
    children post-tonsillectomy."

    A genuine ultrarapid metabolizer is therefore labeled NM and instructed to
    proceed, which is the most dangerous single output the gene can produce.
    The disclosure sat next to the instruction and did not change it.

    Uncertainty here is two-sided: the *5 whole-gene deletion is equally
    invisible to SNV calling, so an apparent heterozygous decreased-function
    call could also be a true poor metabolizer. The honest action is to decline
    the instruction for the affected drugs, not to soften it.
    """
    # ONLY AT THE CEILING. A poor-metabolizer call is not ambiguous with an
    # ultrarapid one -- they sit at opposite ends of the activity scale -- so a
    # PM "AVOID" must survive untouched. The ambiguity belongs solely to the
    # highest band the data can reach, which is the same condition
    # `ceiling_disclosure` uses.
    if not unreachable or not code or not at_ceiling:
        return recs
    out = []
    for r in recs:
        drug = str(r.get("drug", "")).lower()
        if code in r and any(d in drug for d in _PRODRUG_INVERSION):
            r = dict(r)
            r[code] = (
                "No dosing recommendation from this data. "
                f"{'/'.join(unreachable)} cannot be reached without gene "
                "copy-number calling, and for a pro-drug opioid that band "
                "reverses this advice rather than refining it. Resolve copy "
                "number, or use an analgesic that does not depend on CYP2D6.")
        out.append(r)
    return out


def unreachable_phenotypes(gene_def: dict) -> list[str]:
    """Phenotype codes this gene's scoring model CANNOT produce.

    THE DEFECT THIS EXPOSES. CYP2D6 carries an Ultrarapid band above activity
    score 2.25, but every one of its function impacts is <= 0 and its baseline
    is 2.0 -- so the maximum achievable score is 2.0 and UM was unreachable.
    An ultrarapid metabolizer carrying a gene duplication (*1xN, *2xN) was
    therefore reported as a NORMAL metabolizer: a false negative on the one
    CYP2D6 phenotype where a standard codeine dose can be fatal, because
    accelerated conversion to morphine causes respiratory depression (CPIC
    codeine guideline; the FDA contraindicates codeine in children partly on
    this basis).

    DERIVED, NOT DECLARED. A hardcoded list would go stale the moment a
    copy-number input adds a positive impact. This computes the ceiling from
    the model itself, so the disclosure disappears on its own once the gene can
    actually reach the band. CYP2C19 is the control: it carries *17 at +0.5, so
    it reaches 3.0 and its UM band is genuinely reachable.
    """
    bins = gene_def.get("phenotype_bins") or []
    if not bins:
        return []
    ceiling = gene_def.get("baseline_activity", 2.0) + sum(
        2 * v["function_impact"] for v in gene_def.get("variants") or []
        if v.get("function_impact", 0) > 0)
    out: list[str] = []
    for i, (_max_act, _label, code, _cls) in enumerate(bins):
        floor = bins[i - 1][0] if i else None      # band opens above the one below
        if floor is not None and ceiling <= floor:
            out.append(code)
    return out


def _classify(activity: float, bins: list) -> tuple:
    for max_act, label, code, cls in bins:
        if activity <= max_act:
            return label, code, cls
    return bins[-1][1], bins[-1][2], bins[-1][3]


def _analyze_gene_core(gene_name: str, gene_def: dict, snps_df: pd.DataFrame) -> dict:
    activity = gene_def.get("baseline_activity", 2.0)
    variant_calls: list[dict] = []
    callable_variants = 0
    total_variants = len(gene_def["variants"])

    # TWO PASSES, BECAUSE STAR ALLELES ARE HAPLOTYPES, NOT INDEPENDENT SNPS.
    # A single additive pass over per-SNP dosages double-counts any variant
    # that is a core member of another allele's haplotype. Pass 1 reads raw
    # dosages so pass 2 can subtract the copies a parent haplotype already
    # accounts for.
    from core.locus_resolution import resolve_locus

    raw: dict[str, int | None] = {}
    for v in gene_def["variants"]:
        rsid = v["rsid"]
        # NO `rsid in index` GUARD. A hom-reference locus on a variant-only
        # WGS VCF has no row; `_dosage` goes through `allele_dose`, which
        # answers None unless a reference block or a producer-vouched
        # callable-region mask establishes the reference state.
        raw[rsid] = (_indel_dosage(snps_df, rsid) if v.get("indel")
                     else _dosage(snps_df, rsid, v["effect_allele"]))

    for v in gene_def["variants"]:
        rsid = v["rsid"]
        if rsid not in snps_df.index and raw[rsid] is None:
            variant_calls.append({**v, "genotype": None, "dosage": None,
                                  "called": False, "applied_impact": 0.0})
            continue
        # DISPLAY GOES THROUGH THE CANONICAL ACCESSOR, NOT THE RAW COLUMN.
        # A block-compressed callset leaves hom-reference loci silent, so the
        # raw `genotype` cell is None there and `str(None).upper()` rendered
        # the literal string "NONE" as a genotype -- while the dosage beside
        # it, which already used the accessor, was correct. Two spellings of
        # one genome therefore produced two different reported genotypes.
        gt = resolve_locus(snps_df, rsid).genotype
        dose = raw[rsid]
        if dose is None:
            variant_calls.append({**v, "genotype": gt or None, "dosage": None,
                                  "called": False, "applied_impact": 0.0})
            continue
        effective = dose
        parent = v.get("subsumed_by")
        if parent and raw.get(parent):
            effective = max(0, dose - raw[parent])
        applied = v["function_impact"] * effective
        activity += applied
        callable_variants += 1
        variant_calls.append({
            **v,
            "genotype": (gt or "").upper() or None,
            "dosage": dose,
            # What the score actually used. Equal to `dosage` unless a parent
            # haplotype explains some copies; kept separate so the difference
            # is auditable rather than hidden inside the arithmetic.
            "effective_dosage": effective,
            "called": True,
            "applied_impact": applied,
        })

    activity = max(activity - masked_increased_activity(gene_def, variant_calls), 0.0)
    callability_pct = round(100 * callable_variants / max(total_variants, 1), 1)
    confidence, conf_note = _pgx_confidence(callable_variants, total_variants)

    # Binary tests (HLA-B*57:01) use a different classification.
    if gene_def.get("binary_test"):
        # A negative call requires the proxy SNP to actually be typed — absence
        # of data is NOT a negative result and must never be reported as one.
        if callable_variants == 0:
            return {
                "gene": gene_name,
                "long_name": gene_def["long_name"],
                "callable_variants": 0,
                "total_variants": total_variants,
                "callability_pct": 0.0,
                "confidence": "none",
                "confidence_note": conf_note,
                "indeterminate": True,
                "binary_result": "Indeterminate (proxy SNP not typed)",
                "phenotype": "Indeterminate — tag SNP not covered by this input",
                "phenotype_code": "IND",
                "phenotype_class": "pheno-indeterminate",
                "activity_score": None,
                "variant_calls": variant_calls,
                "drug_recs": gene_def["drug_recs"],
                "cpic_guideline": gene_def["cpic_guideline"],
                "is_binary": True,
            }
        positive = any(c.get("dosage", 0) and c["dosage"] > 0 for c in variant_calls)
        return {
            "gene": gene_name,
            "long_name": gene_def["long_name"],
            "callable_variants": callable_variants,
            "total_variants": total_variants,
            "callability_pct": callability_pct,
            "confidence": confidence,
            "confidence_note": conf_note,
            "indeterminate": False,
            "binary_result": "POSITIVE (proxy)" if positive else "Negative (proxy)",
            "phenotype": "POSITIVE for HLA-B*57:01 tag" if positive else "Negative for HLA-B*57:01 tag",
            "phenotype_code": "POS" if positive else "NEG",
            "phenotype_class": "pheno-pm" if positive else "pheno-nm",
            "activity_score": None,
            "variant_calls": variant_calls,
            "drug_recs": gene_def["drug_recs"],
            "cpic_guideline": gene_def["cpic_guideline"],
            "is_binary": True,
        }

    # Activity-score genes: with NO defining variant typed the activity is just
    # the untouched baseline, which would masquerade as a confident "Normal
    # Metabolizer". Report it honestly as indeterminate instead.
    if callable_variants == 0:
        return {
            "gene": gene_name,
            "long_name": gene_def["long_name"],
            "callable_variants": 0,
            "total_variants": total_variants,
            "callability_pct": 0.0,
            "confidence": "none",
            "confidence_note": conf_note,
            "indeterminate": True,
            "activity_score": None,
            "baseline_activity": gene_def.get("baseline_activity", 2.0),
            "phenotype": "Indeterminate — no defining variants typed",
            "phenotype_code": "IND",
            "phenotype_class": "pheno-indeterminate",
            "variant_calls": variant_calls,
            "drug_recs": gene_def["drug_recs"],
            "cpic_guideline": gene_def["cpic_guideline"],
            "um_caveat": gene_def.get("um_caveat", ""),
            # Panel coverage is a DIFFERENT claim from the UM caveat and
            # from callability_pct: callability counts how many of THIS
            # panel's variants were typed in this person, while this says
            # how much of the GUIDELINE the panel itself covers. A person
            # can be 100% callable on a panel that reads 3 of 4 alleles.
            "coverage_caveat": gene_def.get("coverage_caveat", ""),
            "unreachable_phenotypes": unreachable_phenotypes(gene_def),
            "is_binary": False,
        }

    # Rounded before binning. Every function_impact is currently a multiple of
    # 0.25 and therefore exact in binary floating point, but a future impact
    # that is not would make a boundary score land arbitrarily on either side
    # of a phenotype edge.
    label, code, cls = _classify(round(activity, 4),
                                 gene_def["phenotype_bins"])
    _unreachable = unreachable_phenotypes(gene_def)
    _reachable = [b[2] for b in gene_def["phenotype_bins"]
                  if b[2] not in _unreachable]
    _highest_reachable = _reachable[-1] if _reachable else ""
    return {
        "gene": gene_name,
        "long_name": gene_def["long_name"],
        "callable_variants": callable_variants,
        "total_variants": total_variants,
        "callability_pct": callability_pct,
        "confidence": confidence,
        "confidence_note": conf_note,
        "indeterminate": False,
        "activity_score": round(activity, 2),
        "baseline_activity": gene_def.get("baseline_activity", 2.0),
        "phenotype": label,
        "phenotype_code": code,
        "phenotype_class": cls,
        # Replaces the scored phenotype where CPIC assigns none, with the estimate beside it (pgx/cpic_rules.py, E-455).
        **unknown_function_result(gene_name, gene_def, variant_calls, activity, _classify),
        **masked_activity_fields(gene_def, variant_calls, gene_def.get("baseline_activity", 2.0), round(activity, 2)),  # the arithmetic of a masked score (E-272)
        "variant_calls": variant_calls,
        "drug_recs": _guard_unreachable_recommendations(
            gene_def["drug_recs"], code, _unreachable,
            at_ceiling=(code == _highest_reachable)),
        "cpic_guideline": gene_def["cpic_guideline"],
        "um_caveat": gene_def.get("um_caveat", ""),
            # Panel coverage is a DIFFERENT claim from the UM caveat and
            # from callability_pct: callability counts how many of THIS
            # panel's variants were typed in this person, while this says
            # how much of the GUIDELINE the panel itself covers. A person
            # can be 100% callable on a panel that reads 3 of 4 alleles.
            "coverage_caveat": gene_def.get("coverage_caveat", ""),
        "phase_caveat": " ".join(
            c.get("phase_caveat", "") for c in variant_calls
            if c.get("phase_caveat") and c.get("dosage") == 1
            and c.get("effective_dosage", 1) == 0).strip(), **phase_fields_for(gene_name, variant_calls),   # E-273: the published chance of each reading, beside the caveat
        # Bands the model cannot reach, so a reader is not left to infer that
        # the top reported phenotype rules out the ones above it.
        "unreachable_phenotypes": _unreachable,
        # A ceiling call is not a negative for anything above it. Only set when
        # the reported band IS the highest reachable one, so it does not
        # clutter a PM or IM result that carries no such ambiguity.
        "ceiling_disclosure": (
            f"{code} is the highest phenotype this data can produce. "
            f"{'/'.join(_unreachable)} would require gene copy-number "
            f"(deletion and duplication) calling, which SNV/indel data cannot "
            f"provide -- so this result does not exclude "
            f"{'/'.join(_unreachable)}."
            if _unreachable and code == _highest_reachable else ""),
        "is_binary": False,
    }


#: Call-status values (2026-10-01). A phenotype is only as complete as the
#: sites and structural classes the input could actually resolve.
CALL_COMPLETE = "COMPLETE_FOR_SUPPORTED_ALLELES"
CALL_PARTIAL = "PARTIAL"
CALL_NONE = "NOT_CALLABLE"
STRUCTURAL_UNRESOLVED = "CNV_UNRESOLVED"


def _analyze_gene(gene_name: str, gene_def: dict, snps_df: pd.DataFrame) -> dict:
    """`_analyze_gene_core` plus an explicit call status.

    ABSENCE OF A SUPPORTED VARIANT IS NOT A NORMAL CALL. For a gene that
    declares `required_for_normal` (the sites whose absence the normal call
    depends on), a normal result is withheld unless every one was typed: a
    callset that typed only the zero-effect tag sites read as a confident
    Normal Metabolizer. A gene that declares `structural_unresolved` also
    carries that state on EVERY result, because SNV/indel data cannot see a
    deletion, duplication or hybrid."""
    r = _analyze_gene_core(gene_name, gene_def, snps_df)
    if gene_def.get("binary_test"):
        return r
    typed = {c["rsid"] for c in r.get("variant_calls", []) if c.get("called")}
    required = list(gene_def.get("required_for_normal") or [])
    missing = [x for x in required if x not in typed]
    # Deletion sites a genome could have typed but whose evidence is absent:
    # reported on the result, never a reason to withhold it.
    try:
        from core import assay as _assay
        _wgs = _assay.assay_of(snps_df) == _assay.WGS
    except (ImportError, AttributeError):
        _wgs = False
    _unread = ([x for x in (gene_def.get("deletion_sites") or [])
                if x not in typed] if _wgs else [])
    r["unread_deletion_sites"] = _unread
    r["deletion_site_note"] = (
        "No evidence was found in this file at the CYP2D6 *3 / *6 single-base "
        "deletion site(s) (" + ", ".join(_unread) + "): no variant record, and "
        "no covering reference block from a caller that re-assembles reads. "
        "The result above reflects the sites that were typed." if _unread else "")
    if r.get("indeterminate"):
        status = CALL_NONE
    elif missing:
        status = CALL_PARTIAL
    else:
        status = CALL_COMPLETE
    r["call_status"] = status
    r["untyped_required_sites"] = missing
    # CPIC'S OWN TABLE DECIDES A PHENOTYPE GENE (P1.2). Where this panel can name the diplotype, the answer is read from
    # CPIC's diplotype table rather than re-derived from a per-SNP sum, which is CPIC's method for three genes only. The
    # gene's bins supply the wording, so nothing moves where the two agree (pgx/cpic_tables.py).
    r.update(cpic_tables.resolve(gene_name, gene_def, r, missing))
    # E-820: a gene read at every CPIC defining position names its diplotype, lists the alleles it could not read, and takes CPIC's phenotype for the pairs (pgx/definition_calls.py).
    r.update(definition_calls.card_fields(gene_name, gene_def, r, snps_df))
    if gene_def.get("structural_unresolved"):
        r["structural_status"] = STRUCTURAL_UNRESOLVED
        r["structural_unresolved"] = list(gene_def["structural_unresolved"])
    if (missing and not r.get("indeterminate")
            and r.get("phenotype_code") == r.get("normal_code", "NM")):
        # ANY normal result with a required site untyped is withheld, not only
        # the untouched baseline: *1/*10 (AS 1.25) with rs28371725 untyped is
        # also "normal" on the typed sites, and *10/*41 would be intermediate.
        _seen_as = r.get("activity_score")
        r.update(
            indeterminate=True, activity_score=None, phenotype_code="IND",
            phenotype_class="pheno-indeterminate",
            phenotype="Indeterminate — no reduced-function allele seen, but "
                      f"{len(missing)} defining site(s) were not typed",
            ceiling_disclosure="", drug_recs=gene_def["drug_recs"],
            call_status=CALL_PARTIAL, **typed_sites_fields(gene_name, gene_def, _seen_as, missing),   # HV-09: beside "Indeterminate"
            incomplete_note=("A normal result requires every defining site "
                             "to be typed; untyped: " + ", ".join(missing)
                             + (f". The typed sites alone give activity score "
                                f"{_seen_as}" if _seen_as is not None else "")))
    return r

def analyze_novelty_panels(snps_df: pd.DataFrame) -> list[dict]:
    from core.locus_resolution import resolve_locus
    """Light-touch lookup for novelty panels. Returns one dict per section
    with per-gene genotype calls (or an explicit not-covered state)."""
    sections = []
    for panel in _novelty.NOVELTY_PANELS:
        gene_results = []
        any_called = False
        for g in panel["genes"]:
            rsid = g.get("rsid")
            # IDENTITY BEFORE A CALL. `core.curated_sources` recorded these
            # 10 variants as bypassing identity validation. These entries
            # store NO allele -- only gene, rsid and a note -- so there is
            # no dosage to mis-count and the identity question is narrower
            # than the registry's: does the authority know this site at
            # all? An entry naming an rsID no authority registers is
            # asserting a locus that may not be there.
            #
            # An entry whose `rsid` is None is a DECLARED ABSENCE ("no
            # variant is defined for it on this panel"), not a claim, and
            # is left to the existing not-covered path below.
            from core.curated_identity import panel_variant_verdict
            if rsid and not panel_variant_verdict(
                    rsid, g.get("gene", "")).may_supply_a_dosage_basis:
                gene_results.append({
                    "gene": g["gene"], "rsid": rsid, "tested": False,
                    "genotype": None, "note": g["note"],
                    "identity_refused": True,
                    "state": ("identity conflict: this rsID is not "
                              "registered at the site the panel claims, so "
                              "no genotype is reported for it. Not a "
                              "negative result."),
                })
                continue
            if rsid:
                # Same reason as the drug database above: read through the
                # resolver so a reference block counts as a call. Asked for
                # absent rows too, so a confident-region mask can establish
                # hom-reference where the callset has no record; with no
                # mask the resolver returns MISSING and no genotype.
                _g = (resolve_locus(snps_df, rsid).genotype or "").upper()
                gt_str = _g if _g and _g not in ("NAN", "--", "NONE") else None
                if gt_str:
                    any_called = True
                    gene_results.append({
                        "gene": g["gene"], "rsid": rsid, "tested": True,
                        "genotype": gt_str, "note": g["note"],
                    })
                    continue
            gene_results.append({
                "gene": g["gene"], "rsid": rsid, "tested": False,
                "genotype": None, "note": g["note"],
            })
        sections.append({
            "section": panel["section"],
            "description": panel["description"],
            "any_called": any_called,
            "genes": gene_results,
        })
    return sections


def _hla_tag_calls(per_gene: dict) -> dict[str, str]:
    """The tag SNP's call for each drug-row HLA allele that has a tag (B*57:01 only): 'carried' or 'not_carried', or nothing when the tag was not read."""
    card = per_gene.get("HLA-B*57:01") or {}
    tag = card.get("tag_result") if card.get("typing_method") == "direct" else card
    code = (tag or {}).get("phenotype_code")
    return {"HLA-B*57:01": "carried" if code == "POS" else "not_carried"} if code in ("POS", "NEG") else {}


def analyze_pgx(snps_df: pd.DataFrame, cyp2d6_read_call=None, hla_direct_typing=None) -> "PgxResult":
    """Run all PGx genes. Returns a dict with per-gene phenotypes and a
    consolidated list of clinically-actionable drug findings.

    `cyp2d6_read_call` (core.cyp2d6_cyrius.Cyp2d6Call, 2026-10-20): a usable
    read-based CYP2D6 call replaces the SNV-based CYP2D6 result, so copy
    number, *5 and hybrids are seen and Ultrarapid becomes reachable; an
    unusable one changes nothing (pgx/cyp2d6_reads.py)."""
    per_gene: dict[str, dict] = {}
    for gene_name, gene_def in GENES.items():
        per_gene[gene_name] = _analyze_gene(gene_name, gene_def, snps_df)
    if cyp2d6_read_call is not None:
        from pgx.cyp2d6_reads import apply_read_call
        per_gene["CYP2D6"] = apply_read_call(per_gene["CYP2D6"], cyp2d6_read_call,
                                             GENES["CYP2D6"], lambda a, b: _classify(round(a, 4), b))
    if "HLA-B*57:01" in per_gene:     # D-A-304: a direct typing answers the card where it covers the allele; the tag call is kept beside it
        per_gene["HLA-B*57:01"] = hla_direct.apply(per_gene["HLA-B*57:01"], hla_direct_typing)
    attach_panel_limits(per_gene)   # HV-04: the alleles each panel cannot test

    # Aggregate actionable findings — phenotypes that change standard dosing
    actionable: list[dict] = []
    actionable_codes = {"PM", "IM", "UM", "RM", "POS"}
    for gene_name, result in per_gene.items():
        # E-274: A CALL CPIC WILL NOT TRANSLATE STILL GETS ITS ROW. Where the phenotype is Indeterminate but the
        # estimate beside it is actionable (a UGT1A1 *80 carrier, E-455), skipping the gene left the economics with
        # no row at all, so EXCL_UGT1A1_TAG_ONLY never fired and the finding vanished with no reason stated -- the
        # silent drop the project's rule of 2026-11-29 forbids. The row is built from the estimate and says so; its
        # phenotype stays the Indeterminate text, which is what the economics reads to state its reason.
        code = result["phenotype_code"]
        estimated = code == "IND" and result.get("estimated_phenotype_code") in actionable_codes
        if estimated:
            code = result["estimated_phenotype_code"]
        elif code not in actionable_codes:
            continue
        for drug_rec in result["drug_recs"]:
            rec_for_pheno = drug_rec.get(code)
            if not rec_for_pheno:
                continue
            actionable.append({
                "gene": gene_name,
                "phenotype": result["phenotype"],
                "phenotype_class": result["phenotype_class"],
                "drug": drug_rec["drug"],
                "recommendation": rec_for_pheno,
                "guideline": result["cpic_guideline"],
                # TRAVELS WITH THE RECOMMENDATION, not just with the gene
                # card. This is the row a prescriber reads, and on a partial
                # panel the dose it states can be the wrong one: a DPYD *2A
                # heterozygote who is ALSO HapB3 heterozygous has an activity
                # score of 0.5 and should avoid fluoropyrimidines, but a panel
                # blind to HapB3 scores 1.0 and recommends 50% of the dose.
                # A caveat further down the page does not reach that reader.
                "coverage_caveat": result.get("coverage_caveat", ""),
                # E-274: an estimated row is never silently a measured one.
                **({"estimated": True, "estimated_phenotype": result.get("estimated_phenotype", ""),
                    "estimated_basis": result.get("estimated_activity_basis", "")} if estimated else {}),
            })

    try:
        novelty_panels = analyze_novelty_panels(snps_df)
    except Exception as exc:
        logger.warning("the novelty-panel lookup failed (%s: %s); no novelty panels are reported", type(exc).__name__, exc)
        novelty_panels = []

    try:
        database_findings = analyze_drug_database(snps_df)
    except Exception as exc:
        logger.warning("the drug-database lookup failed (%s: %s); no database findings are reported", type(exc).__name__, exc)
        database_findings = []

    return {
        "per_gene": per_gene,
        "actionable_findings": actionable,
        "n_genes_tested": len(per_gene),
        "n_actionable_findings": len(actionable),
        "novelty_panels": novelty_panels,
        "database_findings": database_findings,
        "drug_database_license_block": drug_database_license_block(),
        "drug_database_source": drug_database_source(),
        "read_not_phenotyped": cpic_tables.read_sites(snps_df),   # D2: which of ABCG2-like sites this genome has a result at
        "drug_phenotypes": drug_phenotypes.call_all(snps_df, active_reader()),   # D-A-308: G6PD, CYP2B6, NAT2, ABCG2 phenotypes for the drug rows (no gene card)
        "n_database_findings": len(database_findings),
        "hla_drug_calls": hla_drug_rows.build(hla_direct_typing, _hla_tag_calls(per_gene)),   # RC9: B*57:01, B*58:01, B*15:02, A*31:01 from the T1K typing, labeled, with the tag beside it
        # Reported next to the count it qualifies. A match count is read the
        # same way at one month old and at one year old unless the age travels
        # with it, which is why this is a sibling key and not a log line.
        "drug_database_freshness": drug_database_freshness(),
    }
