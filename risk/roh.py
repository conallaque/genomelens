# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Runs of Homozygosity (ROH) Analysis
===================================

Detects contiguous stretches of homozygous genotypes across the autosomes.
Long ROH reveal population history (founder effects, drift, isolation)
and — at the longest scales — recent parental relatedness (consanguinity).

Algorithm (PLINK-like sliding window):
    1. For each autosome, walk the SNPs in physical order.
    2. Extend the run while a trailing window of `WINDOW_SNPS` SNPs holds no
       more than `max_hets` heterozygotes. The window is what slides — a het
       tolerated early does not consume the budget for the rest of the run.
    3. Break the run across any inter-SNP gap wider than `MAX_GAP_MB`, since an
       uncalled stretch (centromere, coverage hole) is absence of evidence, not
       evidence of homozygosity.
    4. Emit a run when it reaches `min_snps` SNPs AND `min_length_mb` Mb.

Output:
    * Per-run records (chr, start, end, n_snps, length_mb).
    * Classification: short (1-2 Mb), medium (2-8 Mb), long (>8 Mb).
    * F_ROH coefficient = total ROH length / autosomal genome length.
    * F_ROH_long — the same ratio over long (>8 Mb) runs only.
    * SVG ideogram visualization of ROH locations.

Population context (illustrative, not used for hard cutoffs). Note these tiers
are keyed on F_ROH_LONG, not total F_ROH: only long ROH track recent pedigree
relatedness (Kirin et al. 2010, PLoS ONE 5:e13996 — r≈0.87 for sum-of-ROH
>10 Mb). Short and medium runs largely reflect ancient shared ancestry, so
including them mislabels founder-population background as consanguinity.
    * F_ROH_long ~ 0      — no evidence of recent parental relatedness
    * F_ROH_long to 0.02  — distant relatedness or strong founder background
    * F_ROH_long to 0.05  — consistent with second-cousin parents
    * F_ROH_long > 0.05   — consistent with first-cousin or closer

Framing: consanguinity is culturally normal in many populations. This is
informational, not judgmental. The clinically relevant consequence is
elevated rare-recessive-disease risk for offspring of related parents.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

#: F_ROH denominator, in Mb. THE DEFINITION MATTERS MORE THAN THE NUMBER, and
#: this one does not match the convention the canonical literature uses.
#:
#: 2881.0 is the assembled autosomal length (chr1-22, GRCh37; GRCh38 is
#: 2875.0, a 0.2% difference and not the issue). The two canonical F_ROH
#: denominators are both "autosomal length COVERED BY MARKERS, excluding
#: centromeres": McQuillan 2008 uses 2,673,768 kb and Kirin 2010 uses
#: 2,682.410 Mb. Against those, an assembled-length denominator understates
#: F_ROH by roughly 7%, because it counts ~150 Mb of centromere and N-gap in
#: which no run can be detected.
#:
#: Meyermans 2020 names the distinction explicitly -- F_ROH,aut over assembled
#: length versus F_ROH,cov over the length where detection is actually
#: possible -- and recommends the latter. For sequence input the coherent
#: analogue is CALLABLE autosomal length, which `core/callable_regions.py`
#: already computes and this module does not consult.
#:
#: Left unchanged deliberately: switching it would move every historical
#: F_ROH without improving the underlying detector, which is the real defect.
#: Recorded so no reader mistakes this for the McQuillan convention.
AUTOSOMAL_LENGTH_MB = 2881.0
# Sliding-window width (SNPs) over which `max_hets` is enforced. PLINK's
# --homozyg-window-snp default; the het budget applies per window, not per run.
WINDOW_SNPS = 50
# Maximum tolerated distance between consecutive genotyped SNPs inside one run.
# An uncalled stretch wider than this (centromere, assay coverage hole) carries
# no homozygosity evidence, so a run must not be extended across it. PLINK's
# --homozyg-gap default is 1 Mb; 1.0 Mb is kept here for the same reason.
MAX_GAP_MB = 1.0
# Length (Mb) at or above which a run counts as "long" — the only class that
# tracks recent pedigree relatedness (Kirin 2010).
LONG_ROH_MB = 8.0
# Approximate per-chromosome lengths (Mb) for ideogram rendering
CHROM_LENGTHS_MB = {
    "1": 249.3, "2": 243.2, "3": 198.0, "4": 191.2, "5": 180.9, "6": 171.1,
    "7": 159.1, "8": 146.4, "9": 141.2, "10": 135.5, "11": 135.0, "12": 133.9,
    "13": 115.2, "14": 107.3, "15": 102.5, "16": 90.4, "17": 81.2, "18": 78.1,
    "19": 59.1, "20": 63.0, "21": 48.1, "22": 51.3,
}

# Disease-relevant gene regions (chr, start_Mb, end_Mb, gene, condition)
# Light-touch annotation so we can flag ROH overlapping known disease genes
DISEASE_GENE_REGIONS: list[tuple] = [
    ("1", 11.0, 12.0, "MTHFR", "Folate metabolism"),
    ("1", 11.6, 11.9, "PCSK9", "Lipids"),
    ("4", 88.0, 89.0, "PKD2", "Polycystic kidney disease"),
    ("4", 100.4, 100.5, "ADH1B / ALDH2 region", "Alcohol metabolism"),
    ("5", 35.8, 36.0, "IL7R", "Multiple sclerosis"),
    ("6", 26.0, 33.0, "HLA / MHC", "Immune function — broad"),
    ("6", 161.0, 161.1, "LPA", "Lp(a) / coronary disease"),
    ("7", 117.0, 117.4, "CFTR", "Cystic fibrosis"),
    ("9", 21.9, 22.2, "9p21 / CDKN2A/B", "CAD + cancer + T2D"),
    ("9", 136.1, 136.2, "ABO", "Blood group / VTE"),
    ("11", 5.2, 5.3, "HBB", "Sickle cell / beta-thalassemia"),
    ("12", 6.0, 6.1, "VWF", "von Willebrand disease"),
    ("13", 32.8, 33.0, "BRCA2", "Breast/ovarian cancer"),
    ("14", 94.3, 94.4, "SERPINA1", "Alpha-1 antitrypsin"),
    ("16", 53.7, 54.2, "FTO", "Body weight"),
    ("17", 41.1, 41.3, "BRCA1", "Breast/ovarian cancer"),
    ("19", 45.4, 45.5, "APOE", "Alzheimer's / lipids"),
    ("20", 4.6, 4.8, "PRNP", "Prion disease"),
]


#: Minimum homozygous fraction a genuinely genotyped frame can have. Derived,
#: not tuned: a genotyped frame is 1-2p(1-p) >= 0.50 under Hardy-Weinberg,
#: while a variant-only callset -- which drops every hom-ref site -- is
#: p/(2-p) <= 0.33. Anything below this is a variant list, not a genotyping.
VARIANT_ONLY_HOM_FRACTION = 0.40


def was_assessed(result: dict | None) -> bool:
    """Did the ROH scan actually run on this input?

    THE ONE PREDICATE ALL THREE SURFACES MUST SHARE. `detect_roh` refuses a
    sequence callset and returns `context_tier: "unavailable"` -- but it still
    has to carry `f_roh`, `n_runs` and `total_roh_mb`, because every consumer
    reads those keys and a missing one is a KeyError. So a refusal and a real
    zero are byte-identical in those three fields, and only `context_tier`
    tells them apart.

    The report's two renderers already checked this. The pipeline's log line
    did not, and printed

        ROH: 0 runs, total 0.0 Mb, F_ROH = 0.0 (unavailable)

    on a 30x WGS run -- three measurements that were never measured, with the
    word that negates them in parentheses at the end. A reader takes that as
    "no consanguinity", which is the claim the refusal exists to avoid making.

    Keyed off the producer's own state rather than a string match, and shared
    rather than repeated, so a fourth surface cannot quietly disagree with the
    other three.
    """
    r = result or {}
    if r.get("context_tier") == "unavailable":
        return False
    if (r.get("parameters") or {}).get("reason") == "sequence_input_unsupported":
        return False
    return True


def _is_homozygous(gt: object) -> int:
    """Return 1 if homozygous (AA, GG, CC, TT, II, DD), 0 if heterozygous,
    -1 if uninterpretable (no-call, indel, missing)."""
    if gt is None:
        return -1
    s = str(gt).upper().replace(" ", "").replace("-", "")
    if s in ("", "NAN", "--", "00") or len(s) != 2:
        return -1
    a, b = s[0], s[1]
    if a not in "ACGTID" or b not in "ACGTID":
        return -1
    return 1 if a == b else 0


def _detect_roh_one_chrom(positions: np.ndarray, hom: np.ndarray,
                          min_snps: int, min_length_mb: float,
                          max_hets: int,
                          window_snps: int = WINDOW_SNPS,
                          max_gap_mb: float = MAX_GAP_MB) -> list[dict]:
    """Detect ROH on one chromosome.

    positions: SNP positions in bp (int)
    hom: 1=hom, 0=het, -1=uncalled (same length as positions)

    The het budget is enforced over a TRAILING WINDOW of ``window_snps`` called
    SNPs, so an isolated het early in a long segment does not terminate it — the
    behavior the module docstring has always described. A whole-run counter
    instead fragments genuine IBD segments into several short runs, which both
    depresses F_ROH and moves length mass out of the long class that
    consanguinity inference depends on.

    A run also breaks across any inter-SNP gap wider than ``max_gap_mb``: an
    uncalled stretch is absence of evidence, and bridging it manufactures a
    single long run out of two unrelated homozygous stretches.
    """
    runs: list[dict] = []
    n = len(positions)
    max_gap_bp = max_gap_mb * 1e6

    def _emit(start_idx: int, end_idx: int) -> None:
        # Trim trailing non-homozygous calls so a run starts and ends on a hom.
        while end_idx > start_idx and hom[end_idx] != 1:
            end_idx -= 1
        if end_idx <= start_idx:
            return
        # COUNT CALLED SITES, NOT INDEX SPAN. `end - start + 1` counts every
        # position in the interval including uncalled ones, which neither break
        # a run nor spend the heterozygote budget. Two called homozygotes with
        # 198 no-calls between them therefore emitted a 1.99 Mb run reporting
        # `n_snps=200` -- a run supported by two observations, passing a
        # 50-marker threshold. The minimum-marker threshold exists to demand
        # evidence, so it has to count evidence.
        n_snps = int((hom[start_idx:end_idx + 1] == 1).sum())
        length_mb = int(positions[end_idx] - positions[start_idx]) / 1e6
        if n_snps >= min_snps and length_mb >= min_length_mb:
            runs.append({
                "start_bp": int(positions[start_idx]),
                "end_bp": int(positions[end_idx]),
                "length_mb": round(length_mb, 3),
                "n_snps": int(n_snps),
            })

    i = 0
    while i < n:
        if hom[i] != 1:
            i += 1
            continue
        start_idx = i
        het_idx: list[int] = []      # positions of hets inside the current run
        j = i
        while j < n:
            # Gap guard — never extend across an uncalled stretch.
            if j > start_idx and (positions[j] - positions[j - 1]) > max_gap_bp:
                break
            if hom[j] == 0:
                het_idx.append(j)
                # Enforce max_hets over the trailing window only.
                window_start = max(start_idx, j - window_snps + 1)
                if sum(1 for h in het_idx if h >= window_start) > max_hets:
                    break
            j += 1
        _emit(start_idx, j - 1)
        # Resume after the run; always advance to guarantee termination.
        i = max(j, start_idx + 1)
    return runs


def detect_roh(snps_df: pd.DataFrame,
               min_snps: int = 50,
               min_length_mb: float = 1.0,
               max_hets: int = 1) -> dict:
    """Detect ROH genome-wide. Returns aggregated results with classification."""
    # ── sequence input cannot be scanned by this detector ────────────────
    # A VARIANT-ONLY CALLSET DOES NOT REPRESENT HOMOZYGOUS-REFERENCE
    # POSITIONS, and those positions are the substance a run of homozygosity
    # is made of. On such input this scan does not merely lose sensitivity --
    # it does not run at all: a whole-genome VCF without rsIDs parses to an
    # empty frame, every chromosome falls below `min_snps`, and F_ROH is
    # reported as 0.0000 with no algorithm having executed.
    #
    # Worse, where rows do exist the array-tuned thresholds shred real
    # segments. At sequence density a 50-SNP window spans roughly 50 kb, so
    # `max_hets=1` means one heterozygote per 50 kb -- far stricter than the
    # same parameter on an array, and below the genotype error rate of
    # sequence data. A simulated 30 Mb autozygous segment fragments into
    # sub-8 Mb pieces and is reported as "no evidence of recent parental
    # relatedness", which then feeds reproductive counseling.
    #
    # The honest output is that ROH was not assessed.
    #
    # WHAT THE CORRECT INPUT ACTUALLY IS, because the obvious guess is wrong
    # in both directions. It is NOT an all-sites VCF: bcftools/RoH discards
    # reference-only rows by default -- `--include-noalt` exists but is absent
    # from the documentation -- because it wants this sample's genotype at
    # sites with a nonzero POPULATION allele frequency, not every homozygous
    # base. Feeding PLINK a true all-sites callset fails the opposite way, and
    # PLINK's author gives the reason: fifty homozygous genotypes in a row is
    # unremarkable across three billion positions and says almost nothing,
    # where on an array it is informative. The same author attributes the
    # zero-ROH result directly to "importing a VCF that has no 0/0 genotypes".
    #
    # So the requirement is a genotype at a defined polymorphic marker set --
    # a joint-called multi-sample callset, or a single sample subset to sites
    # with known allele frequencies -- consumed by a hidden Markov model
    # (BCFtools/RoH, Narasimhan 2016) rather than by a sliding window. This
    # detector is a sliding window over whatever rows it is handed, and
    # printing a zero from it is a false negative dressed as a finding.
    try:
        from core import assay as _assay
        _kind = _assay.assay_of(snps_df)
    except (ImportError, AttributeError):
        _kind = None
    if _kind is not None and _kind == getattr(_assay, "WGS", "wgs"):
        return {"runs": [], "f_roh": 0.0, "n_runs": 0, "total_roh_mb": 0.0,
                "long_roh_mb": 0.0, "f_roh_long": 0.0,
                "short": [], "medium": [], "long": [],
                "n_short": 0, "n_medium": 0, "n_long": 0,
                "population_context": (
                    "Runs of homozygosity were not assessed. This input is a "
                    "sequence callset, which does not represent "
                    "homozygous-reference positions the way this detector "
                    "requires, so ROH and F_ROH cannot be computed from it. "
                    "This is not a finding about parental relatedness."),
                "context_tier": "unavailable",
                "parameters": {"reason": "sequence_input_unsupported"}}

    if snps_df.empty or "chrom" not in snps_df.columns:
        # Schema-consistent empty result: MUST carry the same keys as the full
        # return below, or downstream (pipeline log line, build_roh_html) hits a
        # KeyError and takes the whole report down with it.
        return {"runs": [], "f_roh": 0.0, "n_runs": 0, "total_roh_mb": 0.0,
                "long_roh_mb": 0.0, "f_roh_long": 0.0,
                "short": [], "medium": [], "long": [],
                "n_short": 0, "n_medium": 0, "n_long": 0,
                "population_context": ("No autosomal genotype data available to scan "
                                       "for runs of homozygosity."),
                "context_tier": "unavailable"}

    runs_all: list[dict] = []
    # HOW MUCH OF THE AUTOSOME WAS ACTUALLY SCANNABLE. F_ROH divides by the
    # whole autosomal length, so that denominator is only valid if the whole
    # autosome was looked at. A chromosome skipped for too few markers
    # contributes zero to the numerator and its full length to the
    # denominator, which is a silent downward bias -- and when NOTHING clears
    # the bar the result was still reported as `none_detected`, a measured
    # negative produced by measuring nothing.
    scanned_mb = 0.0
    skipped_variant_only: list[str] = []
    for c in CHROM_LENGTHS_MB:
        sub = snps_df[snps_df["chrom"].astype(str) == c]
        if len(sub) < min_snps:
            continue
        # PER CHROMOSOME, not genome-wide. A frame assembled from mixed
        # sources -- an array for most of the genome, a variant-only merge
        # for one chromosome -- averages out: chr1 at 0.667 and chr7 at
        # 0.285 give a whole-frame 0.476, which clears the threshold while
        # chr7 is still structurally unable to show a run. Measured
        # 2026-09-22. Each chromosome must earn its own place in the
        # denominator, exactly as it already does for `min_snps`.
        _h = [_is_homozygous(g) for g in sub["genotype"]]
        _h = [x for x in _h if x in (0, 1)]
        if _h and (sum(_h) / len(_h)) < VARIANT_ONLY_HOM_FRACTION:
            skipped_variant_only.append(c)
            continue
        scanned_mb += CHROM_LENGTHS_MB[c]
        sub = sub.sort_values("pos")
        positions = sub["pos"].to_numpy(dtype=np.int64)
        hom = np.fromiter((_is_homozygous(g) for g in sub["genotype"]),
                          dtype=np.int8, count=len(sub))
        chrom_runs = _detect_roh_one_chrom(positions, hom, min_snps, min_length_mb, max_hets)
        for r in chrom_runs:
            r["chrom"] = c
            r = _annotate_roh_with_genes(r)
            runs_all.append(r)

    # Every chromosome that could have been scanned was rejected above, so
    # there is no genotyped territory left to report on. Checked here rather
    # than only per-chromosome because `scanned_mb > 0` can still hold when
    # SOME chromosomes passed -- that case scans what it legitimately can and
    # records the rest in `skipped_variant_only`.
    _hom_calls = [_is_homozygous(g) for g in snps_df["genotype"]] \
        if "genotype" in snps_df else []
    _hom_calls = [h for h in _hom_calls if h in (0, 1)]
    _hom_fraction = (sum(_hom_calls) / len(_hom_calls)) if _hom_calls else 0.0
    if _hom_calls and skipped_variant_only and scanned_mb <= 0.0:
        return {"runs": [], "f_roh": 0.0, "n_runs": 0, "total_roh_mb": 0.0,
                "long_roh_mb": 0.0, "f_roh_long": 0.0,
                "short": [], "medium": [], "long": [],
                "n_short": 0, "n_medium": 0, "n_long": 0,
                "scanned_autosomal_mb": 0.0, "denominator_complete": False,
                "population_context": (
                    f"Runs of homozygosity were not assessed: only "
                    f"{_hom_fraction:.1%} of genotyped positions are "
                    f"homozygous, below the {VARIANT_ONLY_HOM_FRACTION:.0%} "
                    f"that any genotyped frame exceeds. This input looks like "
                    f"a variant-only callset, which by construction omits the "
                    f"homozygous-reference positions a run of homozygosity is "
                    f"made of. F_ROH is unavailable, not zero, and this is "
                    f"not a statement about parental relatedness. Resolve the "
                    f"callset against a marker backbone and a callable mask "
                    f"(core.roh_genotypes.genotype_backbone) first."),
                "context_tier": "unavailable",
                "parameters": {"reason": "variant_only_callset",
                               "hom_fraction": round(_hom_fraction, 4),
                               "threshold": VARIANT_ONLY_HOM_FRACTION,
                               "skipped_variant_only": skipped_variant_only}}

    # NOTHING SCANNED IS NOT ZERO FOUND. No arbitrary coverage threshold is
    # invented here: this refuses only the unambiguous case where not one
    # chromosome carried enough markers to run the detector at all, which is
    # what a 10-marker frame produced while still reporting "none_detected".
    if scanned_mb <= 0.0:
        return {"runs": [], "f_roh": 0.0, "n_runs": 0, "total_roh_mb": 0.0,
                "long_roh_mb": 0.0, "f_roh_long": 0.0,
                "short": [], "medium": [], "long": [],
                "n_short": 0, "n_medium": 0, "n_long": 0,
                "scanned_autosomal_mb": 0.0, "denominator_complete": False,
                "population_context": (
                    f"Runs of homozygosity were not assessed: no autosome "
                    f"carried the {min_snps} genotyped markers this detector "
                    f"needs to open a window. F_ROH is unavailable, not zero, "
                    f"and this is not a statement about parental "
                    f"relatedness."),
                "context_tier": "unavailable",
                "parameters": {"reason": "insufficient_marker_density",
                               "min_snps": min_snps}}

    # ── A VARIANT-ONLY CALLSET IS NOT A GENOTYPED FRAME ──────────────────
    # The `scanned_mb <= 0` refusal above catches a frame too SMALL to scan.
    # It does not catch the more dangerous case: a frame with plenty of rows
    # that is structurally incapable of showing a run.
    #
    # A variant-only WGS callset lists only positions differing from the
    # reference, so the homozygous-reference stretches a run of homozygosity
    # is MADE OF are exactly the rows it omits. Measured 2026-09-22: 1,333
    # such rows on chr22, far above `min_snps`, scanned cleanly and returned
    # `n_runs=0, f_roh=0.0000, context_tier="none_detected"` for a sample
    # carrying a planted 10 Mb run. That is not low sensitivity; it is a
    # confident false negative whose confidence comes from the file format,
    # and it feeds reproductive counseling as "no evidence of recent
    # parental relatedness".
    #
    # The two input classes separate cleanly, and the separation is derived
    # rather than tuned. At a biallelic site with allele frequency p under
    # Hardy-Weinberg:
    #
    #     genotyped frame   hom fraction = 1 - 2p(1-p)   >= 0.50 (min at p=.5)
    #     variant-only file hom fraction = p / (2 - p)   <= 0.33 (max at p=.5)
    #
    # because dropping the hom-ref sites leaves only hets and hom-alts.
    # Measured: this repository's synthetic genotyped fixtures sit at 0.650
    # -0.655; a variant-only frame with a realistic hom-alt share sits at
    # 0.329; an all-het one at 0.000. The threshold sits in the gap, with
    # margin on both sides, and no genotyped frame can fall below it.
    _thresholds = (f"\u2265{min_snps} SNPs and \u2265{min_length_mb:g} Mb, "
                   f"with at most {max_hets} heterozygote(s) per "
                   f"{WINDOW_SNPS}-SNP window")
    return summarize_runs(runs_all, scanned_mb, _thresholds, {
            "min_snps": min_snps,
            "min_length_mb": min_length_mb,
            "max_hets": max_hets,
            "window_snps": WINDOW_SNPS,
            "max_gap_mb": MAX_GAP_MB,
            "skipped_variant_only": skipped_variant_only,
        }, skipped_variant_only)


def summarize_runs(runs_all: list[dict], scanned_mb: float, _thresholds: str, parameters: dict,
                   skipped_variant_only: list[str]) -> dict:
    """Classes, F_ROH, the population-context tier and the result dict, from called runs. Shared by the array detector
    (`detect_roh`) and the sequence detector (`risk.roh_hmm`), so both read the same tiers in the same words."""
    short = [r for r in runs_all if r["length_mb"] < 2.0]
    medium = [r for r in runs_all if 2.0 <= r["length_mb"] < LONG_ROH_MB]
    long_ = [r for r in runs_all if r["length_mb"] >= LONG_ROH_MB]
    total_mb = sum(r["length_mb"] for r in runs_all)
    f_roh = total_mb / AUTOSOMAL_LENGTH_MB
    # Only long ROH track recent pedigree relatedness (Kirin 2010): short and
    # medium runs are dominated by ancient shared ancestry, so blending them in
    # labels founder-population background as consanguinity.
    long_mb = sum(r["length_mb"] for r in long_)
    f_roh_long = long_mb / AUTOSOMAL_LENGTH_MB

    # Population context narrative — keyed on F_ROH_LONG, not total F_ROH.
    #
    # THE NARRATIVE MAY ONLY DESCRIBE RUNS THAT EXIST. The founder-background
    # sentence was previously appended unconditionally, so a genome with no
    # detected ROH at all was told that "the short and medium runs making up
    # the difference reflect ancient shared ancestry" -- naming runs that were
    # not there, and a difference that was zero. Prose that contradicts the
    # table above it destroys trust in both.
    n_short, n_medium = len(short), len(medium)
    if n_short and n_medium:
        _sm_phrase = "the short and medium runs"
    elif n_short:
        _sm_phrase = "the short runs" if n_short > 1 else "the single short run"
    elif n_medium:
        _sm_phrase = "the medium runs" if n_medium > 1 else "the single medium run"
    else:
        _sm_phrase = ""

    _founder_note = ""
    if _sm_phrase:
        _founder_note = (f" Total F_ROH here is {f_roh:.4f}; {_sm_phrase} making "
                         "up the difference reflect ancient shared ancestry "
                         "(common in founder populations such as Ashkenazi "
                         "Jewish, Finnish, Sardinian, French Canadian or Old "
                         "Order Amish) rather than recent parental relatedness.")

    if not runs_all:
        # F_ROH IS A FUNCTION OF THE THRESHOLDS, so a zero has to be reported
        # with them. "F_ROH = 0" means "nothing cleared this bar", never "this
        # genome contains no homozygous stretches".
        context = ("No runs of homozygosity met the detection thresholds "
                   f"({_thresholds}), so F_ROH is 0.0000 at these settings. "
                   "That is a statement about what cleared the thresholds, not "
                   "a finding that the genome contains no homozygous stretches: "
                   "shorter or sparser runs are not reported here.")
        context_tier = "none_detected"
    elif f_roh_long <= 0.0:
        context = ("No long (>8 Mb) runs of homozygosity were detected, so this "
                   "ROH analysis provides no evidence of recent parental "
                   "relatedness. It does not rule it out." + _founder_note)
        context_tier = "no_recent_relatedness"
    elif f_roh_long < 0.02:
        context = ("A small amount of long-ROH burden can reflect distant relatedness or a "
                   "strong founder-population background. It is not on its own evidence of "
                   "close parental relatedness." + _founder_note)
        context_tier = "distant_or_founder_background"
    elif f_roh_long < 0.05:
        context = ("This long-ROH burden is consistent with second-cousin parental "
                   "relatedness. Many cultures practice cousin marriage and this is "
                   "informational, not judgmental. Clinically, offspring of related parents "
                   "have elevated rare-recessive-disease risk; pre-pregnancy expanded carrier "
                   "screening can be valuable.")
        context_tier = "second_cousin"
    else:
        context = ("This long-ROH burden is consistent with first-cousin or closer parental "
                   "relatedness. Discuss with a genetic counselor — expanded carrier "
                   "screening is particularly valuable for family-planning decisions.")
        context_tier = "first_cousin_or_closer"

    return {
        "runs": runs_all,
        "n_runs": len(runs_all),
        "total_roh_mb": round(total_mb, 2),
        "f_roh": round(f_roh, 5),
        "long_roh_mb": round(long_mb, 2),
        "f_roh_long": round(f_roh_long, 5),
        "short": short,
        "medium": medium,
        "long": long_,
        "n_short": len(short),
        "n_medium": len(medium),
        "n_long": len(long_),
        "population_context": context,
        "context_tier": context_tier,
        # WHAT WAS ACTUALLY LOOKED AT. F_ROH divides by the whole autosomal
        # length, so a chromosome dropped for too few markers or for looking
        # variant-only contributes zero to the numerator and its full length
        # to the denominator -- a silent downward bias. Reporting both lets a
        # consumer see it; `denominator_complete` is the one-bit version.
        "scanned_autosomal_mb": round(scanned_mb, 1),
        "denominator_complete": not skipped_variant_only,
        "skipped_variant_only": skipped_variant_only,
        "parameters": parameters,
    }




def _annotate_roh_with_genes(roh: dict) -> dict:
    """Note any disease-relevant gene regions overlapping the ROH."""
    chrom = roh["chrom"]
    start_mb = roh["start_bp"] / 1e6
    end_mb = roh["end_bp"] / 1e6
    overlaps = []
    for c, gs, ge, gene, cond in DISEASE_GENE_REGIONS:
        if c != chrom:
            continue
        if gs < end_mb and ge > start_mb:
            overlaps.append({"gene": gene, "condition": cond,
                             "start_mb": gs, "end_mb": ge})
    if overlaps:
        roh["disease_genes"] = overlaps
    return roh


# ─── SVG ideogram rendering ──────────────────────────────────────────────────

def render_ideogram_svg(roh_runs: list[dict], width: int = 720) -> str:
    """Render a chromosome ideogram SVG with ROH bands highlighted."""
    chroms = list(CHROM_LENGTHS_MB.keys())
    n_chroms = len(chroms)
    chrom_height = 14
    chrom_gap = 8
    left_margin = 36
    right_margin = 20
    top_margin = 24
    bottom_margin = 20

    max_length = max(CHROM_LENGTHS_MB.values())
    scale = (width - left_margin - right_margin) / max_length

    height = top_margin + n_chroms * (chrom_height + chrom_gap) + bottom_margin

    rects = []
    labels = []
    for i, c in enumerate(chroms):
        y = top_margin + i * (chrom_height + chrom_gap)
        chrom_len = CHROM_LENGTHS_MB[c]
        bar_width = chrom_len * scale
        # Chromosome backbone
        rects.append(
            f'<rect x="{left_margin}" y="{y}" width="{bar_width:.1f}" '
            f'height="{chrom_height}" rx="6" fill="#e6e6e6" stroke="#bbb"/>'
        )
        labels.append(
            f'<text x="{left_margin-6}" y="{y + chrom_height - 3}" '
            f'text-anchor="end" font-size="11" font-family="sans-serif" fill="#888">{c}</text>'
        )
        # ROH overlays on this chromosome
        for run in roh_runs:
            if run["chrom"] != c:
                continue
            rx = left_margin + (run["start_bp"] / 1e6) * scale
            rw = max((run["length_mb"]) * scale, 1.0)
            # Color by ROH length tier
            if run["length_mb"] >= 8:
                fill = "#f85149"  # long — recent relatedness
            elif run["length_mb"] >= 2:
                fill = "#d29922"  # medium
            else:
                fill = "#58a6ff"  # short
            rects.append(
                f'<rect x="{rx:.1f}" y="{y}" width="{rw:.1f}" '
                f'height="{chrom_height}" fill="{fill}" fill-opacity="0.85"/>'
            )

    legend_y = top_margin - 14
    legend = (
        f'<rect x="{left_margin}" y="{legend_y}" width="10" height="10" fill="#58a6ff"/>'
        f'<text x="{left_margin+14}" y="{legend_y+9}" font-size="10" font-family="sans-serif" '
        f'fill="#666">Short (1-2 Mb)</text>'
        f'<rect x="{left_margin+110}" y="{legend_y}" width="10" height="10" fill="#d29922"/>'
        f'<text x="{left_margin+124}" y="{legend_y+9}" font-size="10" font-family="sans-serif" '
        f'fill="#666">Medium (2-8 Mb)</text>'
        f'<rect x="{left_margin+230}" y="{legend_y}" width="10" height="10" fill="#f85149"/>'
        f'<text x="{left_margin+244}" y="{legend_y+9}" font-size="10" font-family="sans-serif" '
        f'fill="#666">Long (>8 Mb, recent relatedness)</text>'
    )

    svg = (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">'
        f'{legend}'
        + "".join(rects) + "".join(labels) +
        '</svg>'
    )
    return svg
