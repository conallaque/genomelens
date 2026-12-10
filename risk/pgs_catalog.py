# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Expanded Polygenic Risk Scores via PGS Catalog
==============================================

Parses PGS Catalog harmonized scoring files (Hmpos_GRCh37 format) and applies
them to the user's genotype data (chip + imputed). For each condition:

  * Raw additive score: Σ effect_weight_i × dosage_i
  * EUR-normalized Z-score and percentile (against expected Hardy-Weinberg
    distribution using EUR allele frequencies if available, else the
    published reference distribution).
  * Tier classification: Low / Below Average / Average / Elevated / High
  * Coverage breakdown: chip vs imputed vs missing

The module expects scoring files to be present at
<GENOMELENS_HOME>/reference/pgs_scores/<PGS_ID>_hmPOS_GRCh37.txt.gz
(downloaded once via `python setup.py --pgs`).

Without these files, the module is dormant — the v2 curated PRS panels in
prs.py continue to provide a baseline.
"""

from __future__ import annotations

import gzip
import logging
from math import erf, sqrt
from pathlib import Path
from typing import TYPE_CHECKING

import pandas as pd

from core import provenance_labels as _pl

if TYPE_CHECKING:
    from collections.abc import Iterator, Mapping
    from typing import Any

logger = logging.getLogger(__name__)

# .parent.parent: moved into the risk package, but reference/ stays at the
# repository root. Left at .parent these resolve inside risk/ and every
# consumer degrades quietly on a missing directory — so nothing raises
# and the screen silently reports no findings.
from core.paths import reference_dir  # noqa: E402
from risk.pgs_cardiometabolic import CARDIOMETABOLIC_CONDITIONS  # noqa: E402
from risk.pgs_quality import (  # noqa: E402  (RC7 D-A-400 / D-A-406 checks)
    finish_panel,
    label_trait_mismatch,
    range_flags,
    refuse_other_build,
)

SCRIPT_DIR = Path(__file__).parent.parent
PGS_DIR = reference_dir() / "pgs_scores"   # under GENOMELENS_HOME (core/paths.py), this checkout unless set


# Maps condition slug -> display info. Mirrors setup.py so the report can use
# friendly names even if the scoring file is named by PGS ID.
CONDITIONS: dict[str, dict[str, str]] = {
    "coronary_artery_disease": {
        "pgs_id": "PGS000018",
        "label": "Coronary Artery Disease",
        "short": "CAD",
        "population_lifetime_risk": "~30-40% lifetime",
    },
    "type_2_diabetes": {
        "pgs_id": "PGS000014",
        "label": "Type 2 Diabetes",
        "short": "T2D",
        "population_lifetime_risk": "~30-40% lifetime",
    },
    "breast_cancer": {
        "pgs_id": "PGS000004",
        "label": "Breast Cancer",
        "short": "BC",
        "applies_to": "female",
        "population_lifetime_risk": "~12% (women)",
    },
    "prostate_cancer": {
        "pgs_id": "PGS000662",
        "label": "Prostate Cancer",
        "short": "PCa",
        "applies_to": "male",
        "population_lifetime_risk": "~12% (men)",
    },
    "alzheimers_disease": {
        "pgs_id": "PGS000334",
        "label": "Alzheimer's Disease",
        "short": "LOAD",
        "population_lifetime_risk": "~10% by 80, ~30% by 90",
    },
    "atrial_fibrillation": {
        "pgs_id": "PGS000016",
        "label": "Atrial Fibrillation",
        "short": "AFib",
        "population_lifetime_risk": "~25% lifetime over 40",
    },
    "bmi": {
        "pgs_id": "PGS000027",
        "label": "BMI / Obesity Tendency",
        "short": "BMI",
        "population_lifetime_risk": "Continuous trait",
    },
    "major_depressive_disorder": {
        "pgs_id": "PGS000145",
        "label": "Major Depressive Disorder",
        "short": "MDD",
        "population_lifetime_risk": "~17% lifetime",
    },
    # RC7 D-A-400 / R-03 (2026-12-02): four IDs printed under another trait's card (the PGS Catalog and data/provenance/pgs_licenses.json
    # agree on the true one). PGS000019 is a coronary artery disease score (Paquette 2017) shown as "Schizophrenia", and PGS000020 a type 2
    # diabetes score (Läll 2016) shown as "Inflammatory Bowel Disease": both are left out, since the CAD and T2D cards already score
    # those traits (PGS000018, PGS000014). PGS000314 (C-reactive protein, Xie 2020) and PGS000038 (stroke, Rutten-Jacobs 2018) are kept
    # under their true traits. No schizophrenia, CKD, IBD or RA score is scored here; `TRAIT_SYNONYMS` and a test hold every card's label
    # to its Catalog trait.
    "hypertension": {
        "pgs_id": "PGS000301",
        "label": "Hypertension / Systolic BP",
        "short": "HTN",
        "population_lifetime_risk": "~50% by age 60",
    },
    "stroke": {
        "pgs_id": "PGS000039",
        "label": "Ischemic Stroke",
        "short": "Stroke",
        "population_lifetime_risk": "~5-8% lifetime",
    },
    "c_reactive_protein": {
        "pgs_id": "PGS000314",
        "label": "C-Reactive Protein (blood level)",
        "short": "CRP",
        "population_lifetime_risk": "Continuous trait: a blood level, not a disease",
    },
    "asthma": {
        "pgs_id": "PGS000037",
        "label": "Asthma",
        "short": "Asthma",
        "population_lifetime_risk": "~8% prevalence",
    },
    "stroke_any": {
        "pgs_id": "PGS000038",
        "label": "Stroke (any type)",
        "short": "Stroke",
        "population_lifetime_risk": "About 25% from age 25 (GBD 2016, N Engl J Med 2018; PMID 30575491)",
    },
    # 2026-10-13: the program had no keratoconus test. PGS002292 (PRS36_KC, He 2022, PMID 35446358, 36 SNVs, European AUROC 0.705) is the only
    # keratoconus score in the Catalog; its file publishes no allele frequencies, so they come from the gnomAD sidecar (data/pgs_af/).
    # `absolute_risk_model` asks for the person's absolute lifetime risk and what it is worth (econ/keratoconus_wgs.py).
    "keratoconus": {
        "pgs_id": "PGS002292",
        "label": "Keratoconus",
        "short": "KC",
        "absolute_risk_model": "keratoconus",
        # a 36-variant score is not interpretable when more than about a tenth of its loci cannot be read (each carries about 2.8% of the
        # variance), so the percentile is withheld below this share: a judgment call, like PGS_MODERATE_COVERAGE_PCT, which suits scores of
        # thousands of variants. A variant-only public VCF reads about half of them.
        "min_coverage_pct": 90,
        "population_lifetime_risk": "~0.14% prevalence (about 1 in 725; published range 0.05% to 0.27%); the score is validated in Europeans only",
    },
}
CONDITIONS.update(__import__("risk.pgs_cancers", fromlist=["CANCER_CONDITIONS"]).CANCER_CONDITIONS)  # RC8 batch 2: the cancer scores (one line, so the 1,500-line ratchet holds)
CONDITIONS.update(CARDIOMETABOLIC_CONDITIONS)  # RC8 batch 1: cardiometabolic and liver

def _tier_for(pct: float) -> tuple[str, str]:
    """The tier and its CSS class for a percentile (the same cuts every scorer here uses)."""
    if pct >= 95:
        return "High", "tier-high"
    if pct >= 80:
        return "Elevated", "tier-elevated"
    if pct >= 20:
        return "Average", "tier-average"
    if pct >= 5:
        return "Below Average", "tier-below"
    return "Low", "tier-low"


def _norm_cdf(z: float) -> float:
    return 0.5 * (1.0 + erf(z / sqrt(2.0)))


def _z_percentile(raw: float, mean: float, var: float) -> dict | None:
    """A z-score and its normal-curve percentile, or None when the variance is not positive."""
    if var <= 0:
        return None
    z = (raw - mean) / sqrt(var)
    return {"z": round(z, 3), "percentile": round(_norm_cdf(z) * 100.0, 1)}


#: Said beside every estimate a gate withholds from the tier, the headline and every total (the project's 11-29 rules: the calculated value is shown beside its caveat, labeled by tier, never summed).
ESTIMATE_FLAG = f"{_pl.CALCULATED_FROM_PUBLISHED}: not clinically supported; not in any tier, headline or total"


def _partial_estimate(raw: float, mean: float, var: float, n_used: int, total: int, why: str) -> dict | None:
    """The z-score and percentile the callable variants give, for a score a coverage gate withholds (HV-23). A rank against the null of the variants that were read, which is a weaker claim than the whole score's."""
    zp = _z_percentile(raw, mean, var)
    if zp is None:
        return None
    return {**zp, "basis": f"the normal curve over the {n_used:,} of {total:,} scoring-file variants that could be read, against their own expected mean and variance ({why})",
            "n_used": n_used, "total": total, "pct_callable": round(100.0 * n_used / max(total, 1), 1), "flag": ESTIMATE_FLAG}


def _missingness_bracket(raw: float, mean_found: float, var_found: float, mean_all: float, var_all: float, dose_ratio: float, n_found: int, total: int) -> dict | None:
    """The two bounds on the percentile of a score withheld for informative missingness (HV-42; the project's rule: a bracket between the two bounds).
    `only_found`: the variants that were found, against a null built for them alone, the number the gate withholds because it is known to run high. `absent_as_zero`: the variants that were not found scored
    as zero copies of the effect allele, against the null of the whole score; it assumes the effect alleles of the absent sites are alternate alleles, as they are for most weights. Ordered, lower first."""
    hi = _z_percentile(raw, mean_found, var_found)
    lo = _z_percentile(raw, mean_all, var_all)
    if hi is None or lo is None:
        return None
    bounds = sorted(({**lo, "basis": "variants that were not found scored as zero copies of the effect allele, against the null of the whole score"},
                     {**hi, "basis": "only the variants that were found, against a null built for them alone"}), key=lambda b: b["percentile"])
    return {"low": bounds[0], "high": bounds[1], "dose_ratio": round(dose_ratio, 3), "n_found": n_found, "total": total,
            "gate": PGS_INFORMATIVE_MISSINGNESS_RATIO, "flag": ESTIMATE_FLAG}


def _log(msg: str) -> None:
    print(f"[pgs] {msg}", flush=True)


# ── Scoring file parsing ──────────────────────────────────────────────────────
def _scoring_rows(path: Path, holder: dict) -> Iterator[dict]:
    """The rows of a PGS Catalog harmonized scoring file, one dict each, in file order (the row rules `parse_pgs_scoring_file` has always had); `holder["pgs_id"]` is set from the header as it is read.

    The one generator both the list parser and the packed parser (`risk.pgs_packed`) consume, so a row can never mean one thing in one and another in the other."""
    opener = gzip.open if str(path).endswith(".gz") else open
    header_cols: list[str] = []
    with opener(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                if line.startswith("#pgs_id="):
                    holder["pgs_id"] = line.strip().split("=", 1)[1]
                continue
            line = line.rstrip("\n")
            if not line:
                continue
            if not header_cols:
                header_cols = line.split("\t")
                continue
            parts = line.split("\t")
            if len(parts) < len(header_cols):
                parts += [""] * (len(header_cols) - len(parts))
            row = dict(zip(header_cols, parts, strict=False))
            # PGS Catalog hm columns
            rsid = row.get("rsID") or row.get("hm_rsID") or row.get("rsid") or ""
            chrom = row.get("hm_chr") or row.get("chr_name") or ""
            pos = row.get("hm_pos") or row.get("chr_position") or ""
            ea = row.get("effect_allele") or ""
            oa = row.get("other_allele") or row.get("hm_inferOtherAllele") or ""
            weight_str = row.get("effect_weight") or row.get("OR") or ""
            # EUR-SPECIFIC FREQUENCY COLUMNS COUNT TOO. This read only the
            # plain `allelefrequency_effect`, so a file publishing
            # `allelefrequency_effect_European` — which PGS000662 does for all
            # 269 of its variants — parsed as "no frequency available" and every
            # variant fell back to the 0.30 default. Correcting only the
            # frequency source on that panel moves it from z +5.37 (100.0th) to
            # z -1.20 (11.6th). The module docstring already promises EUR
            # frequencies "if available"; they were available and unread.
            af_str = row.get("allelefrequency_effect") or ""
            if not af_str:
                for _k, _v in row.items():
                    if (_k.startswith("allelefrequency_effect")
                            and "european" in _k.lower() and _v):
                        af_str = _v
                        break
            if not af_str:
                for _k, _v in row.items():
                    if _k.startswith("allelefrequency_effect") and _v:
                        af_str = _v
                        break
            try:
                weight = float(weight_str)
            except ValueError:
                continue
            try:
                pos_i = int(pos) if pos else 0
            except ValueError:
                pos_i = 0
            try:
                af = float(af_str) if af_str else None
            except ValueError:
                af = None
            yield {
                "rsid": rsid,
                "chrom": str(chrom),
                "pos": pos_i,
                "effect_allele": ea.upper(),
                "other_allele": oa.upper(),
                "weight": weight,
                "af": af,
            }


def parse_pgs_scoring_file(path: Path) -> list[dict]:
    """Parse a PGS Catalog harmonized scoring file (Hmpos format).

    Returns a list of variant dicts:
        {rsid, chrom, pos, effect_allele, other_allele, weight, af}

    Allele frequency may not be present in older files; we tolerate that.
    """
    holder = {"pgs_id": ""}
    variants = list(_scoring_rows(path, holder))
    pgs_id = holder["pgs_id"]
    return _fill_af_from_reference(_fill_af_from_sidecar(variants, pgs_id), pgs_id)


def parse_pgs_scoring_file_packed(path: Path):
    """The same rows, fills and order as `parse_pgs_scoring_file`, held in packed arrays (`risk.pgs_packed.PackedVariants`) instead of a dict per variant: a few hundred MB for the largest score, not 5 GB (S1, 2026-12-07)."""
    from risk.pgs_packed import PackedVariants
    holder = {"pgs_id": ""}
    pv = PackedVariants()
    for row in _scoring_rows(path, holder):
        pv.append(row)
    pgs_id = holder["pgs_id"]
    from risk import pgs_packed
    pgs_packed.fill_af_from_sidecar(pv, pgs_id)
    pgs_packed.fill_af_from_reference(pv, pgs_id)
    return pv


# ── frequency sidecar ─────────────────────────────────────────────────────────
AF_SIDECAR_DIR = SCRIPT_DIR / "data" / "pgs_af"


#: reference effect-allele frequencies for scores whose files publish none (tools/builders/build_pgs_af_reference.py; not in git)
PGS_AF_REFERENCE_DIR = reference_dir() / "pgs_af"
PGS_AF_POP = "EUR"


def _fill_af_from_reference(variants: list[dict], pgs_id: str) -> list[dict]:
    """Effect-allele frequencies from 1000 Genomes phase 3 (RC7 D-A-401), one line per scoring-file row, for the rows with none of their
    own. The file is aligned to the GRCh37 harmonized file's rows; the GRCh38 file lists the same rows in the same order, so it is used
    for either when the row counts agree. A row the reference has no frequency for keeps none, and the scorer leaves it out."""
    f = PGS_AF_REFERENCE_DIR / f"{pgs_id}_af_1kg_{PGS_AF_POP}.tsv.gz"
    if not f.exists():
        return variants
    with gzip.open(f, "rt") as fh:
        col = [line.rstrip("\n") for line in fh if not line.startswith("#")]
    if len(col) != len(variants):
        logger.warning("the %s reference frequencies list %d rows and the scoring file %d; not used", pgs_id, len(col), len(variants))
        return variants
    src = f"1000 Genomes phase 3 {PGS_AF_POP} ({f.name})"
    for v, a in zip(variants, col, strict=True):
        if v["af"] is None and a:
            v["af"] = float(a)
            v["af_source"] = src
    return variants


def _fill_af_from_sidecar(variants: list[dict], pgs_id: str) -> list[dict]:
    """Give a variant the European frequency of its effect allele from `data/pgs_af/<PGS id>_nfe_af.json` when the scoring file publishes none.

    WHY. Without a frequency the scorers use 0.30 for the variant, which mis-centers and mis-scales the score; PGS002292 publishes none for any of
    its 36 variants. The sidecar holds frequencies only (gnomAD v4.1 non-Finnish European), keyed by rsID, never the weights: scoring files are
    not bundled (core/pgs_policy.py). A sidecar allele that is the variant's OTHER allele is flipped to one minus its frequency; an allele that
    is neither leaves the frequency unset rather than guessed. A file's own frequency always wins.
    """
    if not pgs_id or not any(v.get("af") is None for v in variants):
        return variants
    f = AF_SIDECAR_DIR / f"{pgs_id}_nfe_af.json"
    if not f.exists():
        return variants
    import json
    side = json.loads(f.read_text(encoding="utf-8")).get("variants", {})
    for v in variants:
        if v.get("af") is not None:
            continue
        row = side.get(v.get("rsid") or "")
        if not row or row.get("af") is None:
            continue
        ea = str(row.get("effect_allele") or "").upper()
        if ea == v["effect_allele"]:
            v["af"], v["af_source"] = float(row["af"]), f"gnomAD v4.1 nfe sidecar ({pgs_id})"
        elif v.get("other_allele") and ea == v["other_allele"]:
            v["af"], v["af_source"] = 1.0 - float(row["af"]), f"gnomAD v4.1 nfe sidecar ({pgs_id}), flipped"
    return variants


# ── Genotype-to-dosage helper ─────────────────────────────────────────────────
def _dosage(genotype: object, effect_allele: str) -> int | None:
    # One allowlist, in core.allele_calls. This matters more here than
    # anywhere else: `calculate_pgs` already reasons about informative
    # missingness, and a no-call admitted as dose 0 was never counted as
    # missing -- so the very gate built to detect a non-random callable
    # set was fed the sentinels as though they were measurements.
    from core.allele_calls import dose as _canonical_dose
    return _canonical_dose(genotype, effect_allele)


# Coverage thresholds for genome-wide PGS (often 10^2-10^6 variants). These are
# larger panels than the curated PRS, so a smaller *fraction* can still be
# usable, but very low coverage badly biases the percentile.
PGS_HIGH_COVERAGE_PCT = 80
PGS_MODERATE_COVERAGE_PCT = 40
PGS_MIN_COVERAGE_PCT = 10   # below this the percentile is not interpretable

# Ratio of carried dose to frequency-predicted dose above which the callable
# set is judged non-random. See the gate in calculate_pgs.
PGS_INFORMATIVE_MISSINGNESS_RATIO = 1.5
def _pgs_confidence(n_used: int, total: int, n_low_r2: int) -> tuple:
    """Map PGS coverage (and imputation quality) to an explicit confidence."""
    pct = 100.0 * n_used / max(total, 1)
    base = f"{n_used:,} of {total:,} scoring-file variants used ({pct:.0f}%)"
    low_r2_note = ""
    if n_used and n_low_r2 / n_used > 0.25:
        low_r2_note = (
            f" {n_low_r2:,} used variants are low-confidence imputed (r²<0.5), "
            "adding noise."
        )
    if pct < PGS_MIN_COVERAGE_PCT:
        return "low", (
            f"{base} — far too few for a reliable percentile; shown for "
            "transparency only." + low_r2_note
        )
    if pct < PGS_MODERATE_COVERAGE_PCT:
        return "low", f"{base}. Low coverage materially biases the percentile." + low_r2_note
    if pct < PGS_HIGH_COVERAGE_PCT:
        return "moderate", f"{base}. Partial coverage adds uncertainty." + low_r2_note
    return "high", f"{base}." + low_r2_note


# ── PGS calculation ───────────────────────────────────────────────────────────
def calculate_pgs(snps_df: pd.DataFrame, variants: list[dict],
                  default_af: float | None = None) -> dict:
    """Compute the raw score, expected mean & variance, z-score, percentile,
    and a coverage breakdown for a single PGS panel.

    snps_df may include both chip and imputed variants; we use whichever has
    the variant. The `source` column (chip|imputed) and `r2` column drive
    the coverage breakdown.
    """
    raw_score = 0.0
    expected_mean = 0.0
    expected_var = 0.0
    # Dose actually carried vs dose the frequencies predict — see the
    # informative-missingness gate below.
    observed_dose_sum = 0.0
    expected_dose_sum = 0.0
    n_no_rsid = 0
    n_chip = n_imputed = n_low_r2 = 0
    n_missing = 0
    used: list[dict] = []
    # The expected mean and variance over EVERY variant of the file, found or not: the null of the whole score, which bounds a score withheld for informative missingness (HV-42).
    all_mean = all_var = 0.0
    # Where each used variant's frequency came from (HV-48): the scoring file, the gnomAD sidecar, or the default.
    af_provenance: dict[str, int] = {}

    n_no_af = 0
    for v in variants:
        # NEVER A CONSTANT FREQUENCY (RC7 D-A-401): a variant with no allele frequency is left out of the score and its null, and counted.
        _af_all = v["af"] if v["af"] is not None else default_af
        if _af_all is None:
            n_no_af += 1
            continue
        all_mean += v["weight"] * 2.0 * _af_all
        all_var += (v["weight"] ** 2) * 2.0 * _af_all * (1.0 - _af_all)
        rsid = v["rsid"]
        if not rsid or rsid == ".":
            n_missing += 1
            n_no_rsid += 1
            continue
        if rsid not in snps_df.index:
            n_missing += 1
            continue
        row = snps_df.loc[rsid]
        if isinstance(row, pd.DataFrame):
            # If duplicates, take first
            row = row.iloc[0]
        gt = row.get("genotype")
        dose = _dosage(gt, v["effect_allele"])
        if dose is None:
            n_missing += 1
            continue
        # Optional: drop low-r2 imputed sites
        r2 = row.get("r2", 1.0)
        source = row.get("source", "chip")
        if source == "imputed" and isinstance(r2, int | float) and r2 < 0.5:
            n_low_r2 += 1
            # still include but flag
        beta = v["weight"]
        af = _af_all
        _src = v.get("af_source") or ("the scoring file" if v["af"] is not None else f"the default {default_af:g}")
        af_provenance[_src] = af_provenance.get(_src, 0) + 1
        raw_score += beta * dose
        observed_dose_sum += dose
        expected_dose_sum += 2.0 * af
        expected_mean += beta * 2.0 * af
        expected_var += (beta ** 2) * 2.0 * af * (1.0 - af)
        if source == "imputed":
            n_imputed += 1
        else:
            n_chip += 1
        used.append({"rsid": rsid, "dose": dose, "weight": beta, "source": source})

    total = len(variants)
    n_used = n_chip + n_imputed
    if n_used == 0 or expected_var <= 0:
        return {
            "status": "insufficient_data",
            # BLAME THE RIGHT THING. A scoring file with no rsID column — PGS000004
            # publishes coordinates and frequencies for all 313 of its variants and
            # no rsIDs — yields an empty rsid for every row, and lookup here is
            # rsID-only, so all 313 counted as "missing" and the message told the
            # reader their genome lacked the variants. It did not; this module
            # never looked them up. Coordinate matching would need a GRCh37->38
            # liftover the scoring files do not carry, so this states the real
            # cause rather than inventing a join.
            "reason": (
                f"None of the {total} scoring-file variants could be looked up."
                + ("  This scoring file publishes no rsIDs, and matching here is "
                   "rsID-only — the variants were not searched for, rather than "
                   "searched for and absent." if n_no_rsid == total and total
                   else "  Not found on chip or in imputed data.")
            ),
            "confidence": "none",
            "coverage": {
                "total": total, "chip": 0, "imputed": 0,
                "missing": n_missing, "low_r2": n_low_r2,
                "pct_callable": 0.0,
            },
        }

    confidence, confidence_note = _pgs_confidence(n_used, total, n_low_r2)

    # SUPPRESSION WAS GATED ON ZERO, NOT ON ENOUGH. The only path to
    # "insufficient_data" above is `n_used == 0` — literally none of the
    # scoring-file variants found. One variant out of 1.7 million fell through
    # and rendered a full percentile and a tier. PGS_MIN_COVERAGE_PCT existed
    # and said "below this the percentile is not interpretable", but nothing
    # ever read it except the confidence label, so the module printed a
    # percentile alongside its own text calling that percentile unreliable.
    # On a real genome that produced "High, 100th percentile" for coronary
    # artery disease off 28% coverage, beside a curated panel calling the same
    # person Average.
    #
    # The rule now matches the wording: if coverage is low enough that this
    # module would label the score low-confidence, it does not report a
    # percentile at all. JUDGMENT CALL — no enforced threshold existed in
    # either scoring module (the curated PRS gate is an absolute floor of
    # PRS_MIN_USED variants, not a percentage), so this reuses the declared
    # PGS_MODERATE_COVERAGE_PCT boundary rather than inventing a new number.
    # INFORMATIVE MISSINGNESS. Dropping absent variants is correct only when
    # absence is random, which holds for a genotyping chip. It does NOT hold for
    # a whole-genome gVCF, where rsIDs are attached only to non-reference sites:
    # absence there means homozygous reference, not "not measured". The callable
    # set is then conditioned on carrying an alt allele, every retained variant
    # scores high, and the score is compared against a null built for a random
    # sample. Measured on a real 30x genome: of 502,690 callable scoring
    # variants, ZERO were 0/0, and mean carried dose ran 1.00-1.14 against the
    # 0.60 the frequencies predict. That is the whole reason five unrelated
    # traits pinned at exactly the 100th percentile.
    #
    # This is NOT correctable from the callable set. The right value for an
    # absent variant is 2 if the effect allele is the reference allele and 0
    # otherwise; the gVCF's hom-ref records carry no rsID to look up, and the
    # scoring files are GRCh37 against a GRCh38 callset, so coordinates do not
    # join either. Scoring absent variants as 0 just produces the mirror
    # artifact — the same panels pinned at the 0th percentile instead. So the
    # percentile is withheld rather than corrected.
    #
    # JUDGMENT CALL, flagged like the coverage threshold: 1.5x. Random
    # missingness puts this ratio at ~1.0 (a chip export does not trip it);
    # the affected panels here sit at 1.7-2.3.
    dose_ratio = (observed_dose_sum / expected_dose_sum
                  if expected_dose_sum > 0 else 0.0)
    if dose_ratio > PGS_INFORMATIVE_MISSINGNESS_RATIO:
        return {
            "status": "insufficient_data",
            "n_without_frequency": n_no_af, "frequency_sources": af_provenance,
            "reason": (
                f"Carried dose is {dose_ratio:.2f}x what the allele "
                "frequencies predict, so the variants that were callable are "
                "not a random sample of the panel — on a whole-genome callset "
                "an absent variant means homozygous reference, not unmeasured. "
                "A percentile computed here would be biased upward and cannot "
                "be corrected from the callable variants alone."
            ),
            "confidence": "none",
            "informative_missingness": True,
            "dose_ratio": round(dose_ratio, 3),
            # THE BOUNDS, SHOWN BESIDE THE REASON (HV-42, the project's 2026-11-29 rule: an uncertain call shows a calculated value, its basis and a flag, never a bare refusal). The number the gate withholds
            # is known to run high; the other end scores the absent variants as zero copies. Neither is the person's percentile, and neither enters a tier, a headline or a total.
            "bracket": _missingness_bracket(raw_score, expected_mean, expected_var, all_mean, all_var, dose_ratio, n_used, total),
            "coverage": {
                "total": total, "chip": n_chip, "imputed": n_imputed,
                "missing": n_missing, "low_r2": n_low_r2,
                "pct_callable": round(100.0 * n_used / max(total, 1), 1),
            },
        }

    pct_callable = 100.0 * n_used / max(total, 1)
    if pct_callable < PGS_MODERATE_COVERAGE_PCT:
        return {
            "status": "insufficient_data",
            "reason": (
                f"Only {n_used:,} of {total:,} scoring-file variants were "
                f"callable ({pct_callable:.1f}%, minimum "
                f"{PGS_MODERATE_COVERAGE_PCT}%) — not enough for an "
                "interpretable percentile."
            ),
            "confidence": "none",
            # THE PARTIAL ESTIMATE (HV-23): what the callable variants give, flagged, instead of nothing. Before this gate the engine printed "High, 100th percentile" off 28% coverage as a finding;
            # it is a research-tier figure now and stays out of every tier, headline and total.
            "partial_estimate": _partial_estimate(raw_score, expected_mean, expected_var, n_used, total, f"below the {PGS_MODERATE_COVERAGE_PCT}% coverage this module requires for a percentile"),
            "coverage": {
                "total": total, "chip": n_chip, "imputed": n_imputed,
                "missing": n_missing, "low_r2": n_low_r2,
                "pct_callable": round(pct_callable, 1),
            },
        }

    z = (raw_score - expected_mean) / sqrt(expected_var)
    _flags = range_flags(z, dose_ratio, "; ".join(f"{n:,} from {k}" for k, n in af_provenance.items()), n_used,
                         PGS_INFORMATIVE_MISSINGNESS_RATIO)
    pct = _norm_cdf(z) * 100.0
    if pct >= 95:
        tier, cls = "High", "tier-high"
    elif pct >= 80:
        tier, cls = "Elevated", "tier-elevated"
    elif pct >= 20:
        tier, cls = "Average", "tier-average"
    elif pct >= 5:
        tier, cls = "Below Average", "tier-below"
    else:
        tier, cls = "Low", "tier-low"

    return {
        "status": "computed",
        "n_without_frequency": n_no_af,
        **({"range_flags": _flags} if _flags else {}),
        "raw_score": round(raw_score, 4),
        "expected_mean": round(expected_mean, 4),
        "z_score": round(z, 3),
        "percentile": round(pct, 1),
        "tier": tier,
        "tier_class": cls,
        "confidence": confidence,
        "confidence_note": confidence_note,
        # Recorded on scores that PASS the gate as well, so a reader can see how
        # close a surviving score sat to it. Inflammatory bowel disease clears
        # the bar and still reports the 98th percentile; without this number
        # there is no way to judge that from the outside.
        "dose_ratio": round(dose_ratio, 3),
        "missingness_gate": PGS_INFORMATIVE_MISSINGNESS_RATIO,
        "coverage": {
            "total": total,
            "chip": n_chip,
            "imputed": n_imputed,
            "low_r2": n_low_r2,
            "missing": n_missing,
            "pct_callable": round(100 * n_used / total, 1),
        },
        "n_variants_used": n_used,
        "af_provenance": af_provenance,
        # Per-variant provenance. This list was built and appended to for every
        # variant and then never placed in either return dict — a dead
        # computation. Every PGS card runs on thin coverage (9-23% callable) and
        # prints a z-score whose two inputs were withheld, so the percentile
        # could not be sanity-checked. Capped: the point is auditability, not a
        # dump of a whole scoring file.
        "used": used[:200],
        "n_used_returned": min(len(used), 200),
    }


# ── Top-level analyzer ────────────────────────────────────────────────────────
def _enforce_min_coverage(result: dict, info: dict) -> dict:
    """Withhold a computed percentile when the panel's own minimum share of loci was not read (`min_coverage_pct`, set for short scores)."""
    need = info.get("min_coverage_pct")
    if not need or result.get("status") != "computed":
        return result
    cov = result.get("coverage", {})
    got = float(cov.get("pct_callable", 0.0))
    if got >= need:
        return result
    out = {"status": "insufficient_data", "confidence": "none", "coverage": cov,
           "reason": (f"Only {got:g}% of the {cov.get('total', '?')} scoring-file loci could be read from this input; {info['label']} needs "
                      f"{need}% for a percentile, because every locus of a short score carries a large share of its variance. On a variant-only "
                      "callset an absent locus cannot be told from an unread one; a whole-genome gVCF with reference blocks reads them all.")}
    # WHAT THE WITHHELD SCORE WAS (HV-23, HV-43): the percentile and z the loci that were read give, flagged, and for the keratoconus score the risk at that percentile. Not a tier, not priced.
    if result.get("percentile") is not None and result.get("z_score") is not None:
        out["partial_estimate"] = {"z": result["z_score"], "percentile": result["percentile"], "n_used": result.get("n_variants_used"), "total": cov.get("total"),
                                   "pct_callable": got, "flag": ESTIMATE_FLAG,
                                   "basis": f"the normal curve over the {result.get('n_variants_used', '?')} of {cov.get('total', '?')} scoring-file loci that could be read, against their own expected mean and variance (below the {need}% this score needs)"}
        if info.get("absolute_risk_model") == "keratoconus":
            out["partial_absolute_risk"] = {**_keratoconus_absolute_risk(result), "flag": ESTIMATE_FLAG}
    return out


def _keratoconus_absolute_risk(result: dict) -> dict:
    """The person's absolute lifetime keratoconus risk at their percentile of the European score, and the age window in which a result could
    matter (risk/keratoconus_risk.py; the screening window is econ/keratoconus_wgs.py). A percentile is a rank, not a probability: even the top 1% is 99% unaffected."""
    from risk import keratoconus_risk as K
    pct = min(max(float(result["percentile"]), 0.1), 99.9)
    r = K.risk_at_percentile(pct)
    return {"percentile_used": pct, "lifetime_risk": round(r["lifetime_risk"], 5), "one_in": round(r["one_in"]),
            "relative_to_average": round(r["relative_to_average"], 2),
            "prevalence_basis": f"{K.INPUTS['prevalence'].value * 1e5:.0f} per 100,000 (range {K.INPUTS['prevalence'].low * 1e5:.0f} to "
                                f"{K.INPUTS['prevalence'].high * 1e5:.0f})",
            "window_note": ("A result changes screening only before about age 40 (assumed; mean age at diagnosis 28): earlier detection and "
                            "cross-linking are the action, and what early detection is worth beyond usual care is unmeasured (docs/research/keratoconus/analysis.md)."),
            "validated_in": "European ancestry only", "estimand_note": K.ESTIMAND_NOTE}


def pgs_citation(path: Path) -> str:
    """The publication a PGS Catalog scoring file names in its own header (`#citation=`), or "" when it names none or cannot be read: the source cited beside every figure computed from the file (the project's rule)."""
    opener = gzip.open if str(path).endswith(".gz") else open
    try:
        with opener(path, "rt") as f:
            for _i, line in zip(range(60), f, strict=False):
                if line.startswith("#citation="):
                    return line.strip().split("=", 1)[1].strip()
                if not line.startswith("#"):
                    break
    except OSError:
        return ""
    return ""


def keratoconus_population_prior() -> dict:
    """The population lifetime risk the program holds for keratoconus and its published range (risk/keratoconus_risk.py `INPUTS['prevalence']`), shown where the person's own score could not be computed (HV-43)."""
    from risk import keratoconus_risk as K
    p = K.INPUTS["prevalence"]
    return {"lifetime_risk": p.value, "low": p.low, "high": p.high, "one_in": round(1.0 / p.value), "source": p.source, "tier": str(p.tier),
            "validated_in": "European ancestry only", "estimand_note": K.ESTIMAND_NOTE}


def analyze_expanded_pgs(snps_df: pd.DataFrame, sex: str | None = None,
                         vcf_path: str | None = None,
                         build: str | None = None) -> dict:
    """Run all available PGS Catalog panels.

    When `vcf_path` and `build` are supplied and scoring files exist for that
    build, panels are scored by COORDINATE against the callset. That is the
    correct join for a whole genome: an absent rsID there means the site is
    homozygous reference, not unmeasured, and dropping those sites conditions
    the score on carrying an alt allele. Chip exports keep the rsID path, where
    missingness genuinely is close to random.
    """
    if not PGS_DIR.exists():
        return {
            "available": False,
            "reason": "Not scored: the PGS scoring files are not installed. Run `python setup.py --pgs` to install them.",
            "panels": {},
        }

    if (_refused := refuse_other_build(vcf_path, build, CONDITIONS)) is not None:   # E-541: a header naming the other build is not scored
        return _refused

    # ── coordinate pre-pass ──────────────────────────────────────────────
    # One read of the callset for every panel at once. Positions are collected
    # across all panels first so the file is streamed a single time rather than
    # fifteen; the per-panel arrays then index into the shared result.
    coord_ok = False
    coord_fallback_reason = ""
    block_reference: dict = {}
    needed = a1 = a2 = _ref = None
    panel_variants: dict[str, list] = {}
    parsed_from: dict[str, Path] = {}      # the scoring file each panel's variants were parsed from, so a second read of the same file is not made (E-884)
    if vcf_path and build:
        try:
            import numpy as np
            want = (build or "").lower()
            keys: set = set()
            for slug, info in CONDITIONS.items():
                f = PGS_DIR / f"{info['pgs_id']}_hmPOS_{'GRCh38' if want == 'grch38' else 'GRCh37'}.txt.gz"
                if not f.exists() or pgs_file_build(f) != want:
                    continue
                vs = parse_pgs_scoring_file_packed(f)          # packed arrays, not a dict per variant: the 40 parsed panels were 13 to 17 GB of dicts (S1, 2026-12-07)
                panel_variants[slug] = vs
                parsed_from[slug] = f
                keys.update(vs.coordinate_keys(_pack))
            if keys:
                _log(f"Coordinate join: {len(keys):,} positions across "
                     f"{len(panel_variants)} panel(s), build {want}")
                needed = np.array(sorted(keys), dtype=np.int64)
                # Reference sequence, when present, is what makes a compressed
                # hom-reference block usable: without it a block-covered
                # position cannot be scored, because "homozygous reference"
                # is only a dose once you know which base the reference is.
                # THE REFERENCE MUST BE THE CALLSET'S OWN ASSEMBLY (RC7 R-01, 2026-12-02). The only FASTA installed is GRCh38, and
                # it was read at GRCh37 positions too: at 5,000 GRCh37 positions of PGS000018 its base was one of the score's two
                # alleles 49% of the time (chance), so every block-covered position of a GRCh37 gVCF took an arbitrary dose. A
                # FASTA is now used only when its contig lengths are the build's; for GRCh37 the base comes from the same variant's
                # GRCh38 position (`grch37_reference_codes`) and only when it is one of the variant's two alleles.
                _fa = REFERENCE_FASTA if REFERENCE_FASTA.exists() else None
                _ref = None
                if _fa is not None and fasta_matches_build(_fa, want):
                    _log(f"  reading reference bases from {_fa.name}")
                    _ref = reference_bases(_fa, needed)
                    block_reference = {"source": f"{_fa.name} ({want})"}
                elif _fa is not None and want == "grch37" and fasta_matches_build(_fa, "grch38"):
                    _log(f"  reading GRCh37 reference bases through each variant's GRCh38 position in {_fa.name}")
                    _ref = grch37_reference_codes(panel_variants, needed, _fa)
                    block_reference = {"source": (f"each variant's GRCh38 position in {_fa.name}, accepted when it is one of the "
                                                  f"variant's alleles, corrected by {PGS_GRCH37_EXCEPTIONS.name} (UCSC hg19)")}
                else:
                    # THE GUARD: no FASTA of the callset's build means no block is expanded, and the reason is kept on the result.
                    block_reference = {"refused": ("no reference FASTA of this callset's build "
                                                   f"({want}) is installed" + (f"; {_fa.name} is another assembly" if _fa else "")
                                                   + ", so reference blocks are not read as reference at score positions")}
                    _log(f"  REFUSED reference-block expansion: {block_reference['refused']}")
                if _ref is not None:
                    _log(f"  {int((_ref > 0).sum()):,} of {len(needed):,} "
                         "positions have a reference base")
                from core.callable_regions import active_mask
                a1, a2 = build_coordinate_genotypes(vcf_path, needed, _ref, mask=active_mask())
                seen = int((a1 > 0).sum())
                _log(f"  {seen:,} of {len(needed):,} positions present in the "
                     f"callset ({100.0 * seen / max(len(needed), 1):.1f}%)")
                coord_ok = True
        except Exception as e:  # fall back to the rsID path
            _log(f"  WARNING: coordinate join unavailable ({e}); using rsIDs")
            coord_ok = False
            # A LOG LINE DOES NOT SURVIVE THE RUN. The fallback scores a
            # whole-genome callset through the rsID path built for arrays,
            # which is a materially weaker method, and the result carried no
            # record of that -- so a reader could not tell a full coordinate
            # join from a silent reversion to chip scoring.
            coord_fallback_reason = str(e) or e.__class__.__name__

    panels: dict[str, dict] = {}
    for slug, info in CONDITIONS.items():
        pgs_id = info["pgs_id"]
        applies_to = info.get("applies_to")
        if applies_to == "female" and sex == "male":
            panels[slug] = {
                **info,
                "result": {"status": "not_applicable", "confidence": "n/a",
                           "reason": "Female-specific score; not applicable."},
            }
            continue
        if applies_to == "male" and sex == "female":
            panels[slug] = {
                **info,
                "result": {"status": "not_applicable", "confidence": "n/a",
                           "reason": "Male-specific score; not applicable."},
            }
            continue

        _wrong = label_trait_mismatch(pgs_id, info.get("label", ""))
        if _wrong:
            panels[slug] = {**info, "result": {"status": "error", "confidence": "none", "reason": _wrong}}
            continue
        score_file = PGS_DIR / f"{pgs_id}_hmPOS_GRCh37.txt.gz"
        if not score_file.exists():
            panels[slug] = {
                **info,
                "result": {"status": "not_downloaded",
                           "reason": f"Not scored: the scoring file {score_file.name} is not installed. Run `python setup.py --pgs` to install it."},
            }
            continue

        try:
            _log(f"Loading {pgs_id} ({info['label']}) ...")
            # A GRCh37 callset's pre-pass already parsed this very file: the same list is reused rather than read and parsed again (the coordinate path only counts it).
            variants = panel_variants[slug] if (coord_ok and parsed_from.get(slug) == score_file) else parse_pgs_scoring_file_packed(score_file)
            _log(f"  {len(variants):,} weighted variants parsed")
            _by_coord = coord_ok and slug in panel_variants
            if _by_coord:
                result = calculate_pgs_by_coordinate(
                    panel_variants[slug], needed, a1, a2, ref_codes=_ref)
            else:
                result = calculate_pgs(snps_df, variants)
            result = _enforce_min_coverage(result, info)
            variants = None
            panel_variants.pop(slug, None)                       # scored: its rows are not needed again, and the next panels' are still held
            if info.get("absolute_risk_model") == "keratoconus" and result.get("status") == "computed":
                result["absolute_risk"] = _keratoconus_absolute_risk(result)
            elif info.get("absolute_risk_model") == "keratoconus":
                result["population_prior"] = keratoconus_population_prior()
            # Which method actually scored this panel, recorded on the result
            # rather than only in the log.
            panels[slug] = {
                **info, "result": result,
                "citation": pgs_citation(score_file),
                "scoring_path": "coordinate" if _by_coord else "rsid",
                "scoring_path_reason": (
                    "" if _by_coord else
                    (coord_fallback_reason
                     or "coordinate join not attempted or panel not prepared")),
            }
        except Exception as e:
            panels[slug] = {**info, "result": {"status": "error", "reason": str(e)}}

    for p in panels.values():
        finish_panel(p, sex)      # the empirical null, the validation cap, then an RC8 condition's labeled absolute risk (risk.pgs_quality)
    # Headline: a panel in Elevated or High whose score is validated and large enough to mean it (RC7 D-A-406)
    headline = [
        (slug, p) for slug, p in panels.items()
        if p.get("result", {}).get("tier") in ("Elevated", "High") and (p.get("result") or {}).get("validation", {}).get("headline_eligible")
    ]
    return {
        "available": True,
        "panels": panels,
        "headline_findings": headline,
        "n_panels": len(panels),
        # where a reference block's base came from at score positions, or why blocks were not read (RC7 R-01)
        **({"block_reference": block_reference} if block_reference else {}),
    }


# ── research-only panels: scored here, shown only where their own section says so ─────────────────────────────────
# NOT IN `CONDITIONS`, ON PURPOSE. Everything in CONDITIONS reaches `headline_findings`, the tier pill, the economics
# consumers of `expanded_pgs_result`, the curated-PRS reconciliation and the public-input cache. A research panel reaches
# none of them: `score_research_panel` reuses the parser, the coordinate join and the scorers above, then drops the tier.
# The cognitive-ability score is the project's choice (2026-11-12, "Genes + published IQ score"), rendered only inside the
# "Biological intelligence markers" section beside its "not clinically supported" caveat, never as IQ points and never
# priced. The Catalog holds no score derived from Savage 2018 or Davies 2018 under intelligence (EFO_0004337); its six
# intelligence scores are all trained on UK Biobank's fluid intelligence test. PGS001919 is the one whose 26,145 variants
# make a European frequency sidecar practical (data/pgs_af/): none of the six files publishes allele frequencies, and
# without them every variant would be centered on the 0.30 default.
RESEARCH_PANELS: dict[str, dict] = {
    "cognitive_ability": {
        "pgs_id": "PGS001919",
        "label": "a published cognitive-test polygenic score",
        "trait_reported": "Fluid intelligence score (UK Biobank)",
        "publication": "Privé F et al. Am J Hum Genet 2022;109:12-23",
        "pmid": 34995502,
        "doi": "10.1016/j.ajhg.2021.11.008",
        "method": "penalized regression (bigstatsr) on HapMap3 variants",
        "variants_number": 26145,
        "training": "UK Biobank, 391,124 people of European ancestry (UK + Ireland group)",
        # As curated by the PGS Catalog from the paper (performance records PPM010231-PPM010238): partial correlation with
        # the test score, adjusted for sex, age, birth date, deprivation index and 16 principal components, in UK Biobank
        # participants of each ancestry group (labels as the Catalog gives them). The paper's full text was not checked.
        "performance": [
            {"group": "UK (+ Ireland), held out", "n": 5092, "partial_r": 0.1628, "ci": [0.1359, 0.1895]},
            {"group": "Poland (NE Europe)", "n": 984, "partial_r": 0.0669, "ci": [0.0038, 0.1295]},
            {"group": "Italy (South Europe)", "n": 1846, "partial_r": 0.1731, "ci": [0.1282, 0.2172]},
            {"group": "India (South Asia)", "n": 653, "partial_r": 0.1605, "ci": [0.0836, 0.2354]},
            {"group": "Iran (Middle East)", "n": 158, "partial_r": 0.1171, "ci": [-0.051, 0.2788]},
            {"group": "China (East Asia)", "n": 345, "partial_r": 0.0626, "ci": [-0.0465, 0.1703]},
            {"group": "Caribbean", "n": 266, "partial_r": 0.1082, "ci": [-0.0171, 0.2302]},
            {"group": "Nigeria (West Africa)", "n": 323, "partial_r": 0.0768, "ci": [-0.0362, 0.1879]},
        ],
        "performance_source": "PGS Catalog performance metrics PPM010231-PPM010238 (Privé 2022)",
    },
}

#: Result keys a research panel never carries: a tier is a clinical-style label, and these panels have none.
_RESEARCH_DROP = ("tier", "tier_class")


def score_research_panel(key: str, snps_df: pd.DataFrame | None = None, *, vcf_path: str | None = None,
                         build: str | None = None, pgs_dir: Path | None = None) -> dict:
    """Score one RESEARCH_PANELS entry the way analyze_expanded_pgs scores a panel, without its tier.

    A whole-genome VCF is joined by coordinate on the file's build (absent sites read as homozygous reference only where
    the callset carries them); a chip export uses the rsID path. The same coverage and informative-missingness gates
    apply: a withheld score stays withheld, with its reason."""
    info = RESEARCH_PANELS[key]
    pgs_dir = pgs_dir or PGS_DIR
    pgs_id = info["pgs_id"]
    want = str(build or "").lower()
    out = {**info, "key": key}
    if vcf_path and want in ("grch37", "grch38"):
        f = pgs_dir / f"{pgs_id}_hmPOS_{'GRCh38' if want == 'grch38' else 'GRCh37'}.txt.gz"
    else:
        f = pgs_dir / f"{pgs_id}_hmPOS_GRCh37.txt.gz"
    if not f.exists():
        return {**out, "result": {"status": "not_downloaded", "confidence": "none",
                                  "reason": f"Not scored: the scoring file {f.name} is not installed. Run `python setup.py --pgs` to install it."}}
    try:
        variants = parse_pgs_scoring_file(f)
        n_af = sum(v.get("af") is not None for v in variants)
        if vcf_path and want in ("grch37", "grch38"):
            import numpy as np
            keys = sorted({_pack(v["chrom"], v["pos"]) for v in variants if v.get("pos")} - {-1})
            needed = np.array(keys, dtype=np.int64)
            ref = reference_bases(REFERENCE_FASTA, needed) if want == "grch38" and REFERENCE_FASTA.exists() else None
            a1, a2 = build_coordinate_genotypes(vcf_path, needed, ref)
            result, path = calculate_pgs_by_coordinate(variants, needed, a1, a2), "coordinate"
        else:
            if snps_df is None:
                return {**out, "result": {"status": "insufficient_data", "confidence": "none",
                                          "reason": "No genotypes were available to score."}}
            result, path = calculate_pgs(snps_df, variants), "rsid"
    except Exception as e:
        return {**out, "result": {"status": "error", "confidence": "none", "reason": f"{type(e).__name__}: {e}"}}
    result = {k: v for k, v in result.items() if k not in _RESEARCH_DROP}
    return {**out, "result": result, "scoring_path": path, "scoring_file": f.name,
            "variants_with_frequency": n_af, "variants_in_file": len(variants)}

# ── cross-module reconciliation: curated PRS vs PGS Catalog ──────────────────
# Two independent modules score the same seven conditions from the same genome
# and their answers were rendered side by side with nothing saying they
# disagreed. On a real whole genome the curated panel put this person at the
# 96th percentile for Alzheimer's (High) while the PGS Catalog panel put them
# at the 13th (Below Average) — the same trait, the same DNA, opposite ends of
# the distribution. Neither is necessarily wrong: they are different variant
# sets, different training cohorts and different coverage. But a reader given
# both numbers and no flag will assume they corroborate each other.
#
# Same posture as the economics reconciliation gate: FLAG, do not suppress and
# do not silently pick a winner. Deciding which score is right is a modeling
# question this function is not entitled to answer.
_PRS_TO_PGS: dict[str, str] = {
    "Coronary Artery Disease": "coronary_artery_disease",
    "Type 2 Diabetes": "type_2_diabetes",
    "Breast Cancer": "breast_cancer",
    "Prostate Cancer": "prostate_cancer",
    "Alzheimer's Disease (Late-onset)": "alzheimers_disease",
    "Atrial Fibrillation": "atrial_fibrillation",
    "BMI / Obesity Tendency": "bmi",
}

# A percentile gap this wide means the two scores disagree about which side of
# the distribution the person sits on, not merely by how much.
PRS_PGS_DIVERGENCE_PCT = 40.0


def reconcile_prs_pgs(prs_result: Mapping[str, Any], pgs_result: dict) -> list[dict]:
    """Compare curated-PRS and PGS-Catalog scores for conditions scored by both.

    Returns one record per condition where both modules produced a percentile,
    with `divergent` set when they disagree sharply. Conditions where either
    side was suppressed for coverage are skipped rather than compared: a
    withheld score is not a disagreement.
    """
    prs_panels = (prs_result or {}).get("panels") or {}
    pgs_panels = (pgs_result or {}).get("panels") or {}
    out: list[dict] = []
    for prs_name, pgs_slug in _PRS_TO_PGS.items():
        a = (prs_panels.get(prs_name) or {}).get("result") or {}
        b = (pgs_panels.get(pgs_slug) or {}).get("result") or {}
        if a.get("status") != "computed" or b.get("status") != "computed":
            continue
        pa, pb = a.get("percentile"), b.get("percentile")
        if pa is None or pb is None:
            continue
        gap = abs(float(pa) - float(pb))
        out.append({
            "condition": prs_name,
            "pgs_id": (pgs_panels.get(pgs_slug) or {}).get("pgs_id", ""),
            "curated_percentile": pa, "curated_tier": a.get("tier"),
            "curated_confidence": a.get("confidence"),
            "catalog_percentile": pb, "catalog_tier": b.get("tier"),
            "catalog_confidence": b.get("confidence"),
            "percentile_gap": round(gap, 1),
            "tiers_agree": a.get("tier") == b.get("tier"),
            "divergent": gap >= PRS_PGS_DIVERGENCE_PCT,
        })
    out.sort(key=lambda r: -r["percentile_gap"])
    return out


def attach_reconciliation(prs_result: Any, pgs_result: Any, rows: list[dict]) -> int:
    """Put each comparison on the two panels it compares (`reconciliation` on the curated panel and on the PGS Catalog panel), so both cards can print it (HV-25: "a check that is computed and never surfaced is
    the same defect as no check at all"). Returns how many panels were given one."""
    slug_of = dict(_PRS_TO_PGS)
    n = 0
    for r in rows:
        a = ((prs_result or {}).get("panels") or {}).get(r["condition"])
        b = ((pgs_result or {}).get("panels") or {}).get(slug_of.get(r["condition"], ""))
        for panel in (a, b):
            if isinstance(panel, dict):
                panel["reconciliation"] = dict(r)
                n += 1
    return n


def format_prs_pgs_reconciliation(rows: list[dict]) -> str:
    """One line per compared condition; divergent ones marked."""
    if not rows:
        return "No condition is scored by both the curated PRS and PGS Catalog modules."
    lines = []
    for r in rows:
        mark = "  <-- DIVERGENT" if r["divergent"] else ""
        lines.append(
            f"{r['condition']:34} curated {r['curated_percentile']:>5}th "
            f"({r['curated_tier']}) vs catalog {r['catalog_percentile']:>5}th "
            f"({r['catalog_tier']})  gap {r['percentile_gap']:>5}{mark}"
        )
    n = sum(1 for r in rows if r["divergent"])
    lines.append(f"{n} of {len(rows)} compared conditions diverge by "
                 f"{PRS_PGS_DIVERGENCE_PCT:.0f} percentile points or more.")
    return "\n".join(lines)


# ── coordinate-joined scoring (whole-genome callsets) ────────────────────────
# WHY THIS EXISTS. Lookup here was rsID-only. On a gVCF that is not a coverage
# limitation, it is a selection effect: annotators attach rsIDs only to
# non-reference sites, so every hom-reference call — 65% of records in the
# genome this was built against, and 0 of 261,114 of them carrying an rsID —
# was invisible. The scored set was therefore conditioned on carrying an alt
# allele, which is what pinned five unrelated traits at the 100th percentile.
#
# The information was never missing. It was unjoinable: hom-ref records have no
# rsID, and the shipped scoring files are GRCh37 against a GRCh38 callset, so
# coordinates did not line up either. Joining on coordinates in the SAME build
# fixes both at once — absence stops meaning "unmeasured" and starts meaning
# "homozygous reference", which is a dose, not a gap.
REFERENCE_FASTA = reference_dir() / "genome" / "GRCh38.fa" \
    if (reference_dir() / "genome" / "GRCh38.fa").exists() \
    else reference_dir() / "genome" / "GRCh38.fa.gz"
_ALLELE_CODE = {"A": 1, "C": 2, "G": 3, "T": 4}
_CODE_ALLELE = {1: "A", 2: "C", 3: "G", 4: "T"}


def _chrom_num(c: str) -> int:
    c = str(c).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c.isdigit():
        return int(c)
    return {"X": 23, "Y": 24, "M": 25, "MT": 25}.get(c.upper(), 0)


def _pack(chrom: str, pos: int) -> int:
    n = _chrom_num(chrom)
    return n * 1_000_000_000 + int(pos) if n else -1


def fasta_matches_build(fasta_path, build: str) -> bool:
    """Whether a FASTA is the named assembly: chromosome 1's length is that build's (core.reads' table, which the alignment's
    build detection uses too)."""
    try:
        import pysam

        from core.reads import _CONTIG_BUILD_LEN
        with pysam.FastaFile(str(fasta_path)) as fa:
            names = {n.replace("chr", ""): n for n in fa.references}
            if "1" not in names:
                return False
            want = _CONTIG_BUILD_LEN["1"][0 if str(build).lower() == "grch37" else 1]
            return fa.get_reference_length(names["1"]) == want
    except Exception as exc:          # an unreadable FASTA is never assumed to be the right one
        logger.warning("checking the reference FASTA's build failed (%s: %s); it is not used", type(exc).__name__, exc)
        return False


#: GRCh37 positions whose base is not the one the mapping reads (tools/builders/build_pgs_grch37_reference_exceptions.py, from UCSC hg19)
PGS_GRCH37_EXCEPTIONS = SCRIPT_DIR / "data" / "pgs_grch37_reference_exceptions.tsv.gz"


def grch37_reference_codes(panel_variants: dict, needed_packed, fasta38):
    """GRCh37 reference bases at `needed_packed`: the mapping (`_grch37_mapped_codes`), then the hg19 exceptions sidecar, which names
    each score position where the mapping's base is not hg19's (99.76% agree without it; the rest are where the reference allele
    changed between the assemblies). 0 = no base."""
    import numpy as np
    out = _grch37_mapped_codes(panel_variants, needed_packed, fasta38)
    try:
        with gzip.open(PGS_GRCH37_EXCEPTIONS, "rt") as f:
            exc = {}
            for line in f:
                if line[0] == "#" or line.startswith("packed_key"):
                    continue
                k, b = line.rstrip("\n").split("\t")
                exc[int(k)] = _ALLELE_CODE.get(b, 0)
    except OSError:
        return out
    for i, k in enumerate(np.asarray(needed_packed).tolist()):
        if int(k) in exc:
            out[i] = exc[int(k)]
    return out


def _grch37_mapped_codes(panel_variants: dict, needed_packed, fasta38):
    """GRCh37 reference bases at `needed_packed`, read through each score variant's GRCh38 position (RC7 R-01); the vectorized reader is `risk.pgs_grch37_reference` (E-884)."""
    from risk.pgs_grch37_reference import mapped_codes
    return mapped_codes(panel_variants, needed_packed, fasta38)


def reference_bases(fasta_path, needed_packed):
    """Reference base at each needed position, as allele codes.

    Read one chromosome at a time and index into the sequence rather than
    issuing one fetch per position: 7.6M individual pysam calls is minutes,
    a per-chromosome slice is seconds.
    """
    import numpy as np
    import pysam

    out = np.zeros(len(needed_packed), dtype=np.uint8)
    fa = pysam.FastaFile(str(fasta_path))
    names = {n.replace("chr", ""): n for n in fa.references}
    chrom_of = needed_packed // 1_000_000_000
    pos_of = needed_packed % 1_000_000_000
    for cnum in sorted(set(int(c) for c in chrom_of.tolist())):
        label = {23: "X", 24: "Y", 25: "MT"}.get(cnum, str(cnum))
        ref_name = names.get(label) or names.get(label.replace("MT", "M"))
        if not ref_name:
            continue
        try:
            seq = fa.fetch(ref_name).upper()
        except Exception as exc:     # pysam reading a whole chromosome: an open failure set, logged rather than narrowed
            logger.warning("reading %s from the reference FASTA failed (%s: %s); its positions get no reference base",
                           ref_name, type(exc).__name__, exc)
            continue
        sel = np.where(chrom_of == cnum)[0]
        for i in sel.tolist():
            p0 = int(pos_of[i]) - 1          # VCF is 1-based, string is 0-based
            if 0 <= p0 < len(seq):
                out[i] = _ALLELE_CODE.get(seq[p0], 0)
    fa.close()
    return out


def build_coordinate_genotypes(vcf_path, needed_packed, ref_codes=None, mask=None):
    """Read a VCF once and return allele codes at exactly the positions wanted.

    `needed_packed` is a sorted numpy int64 array of packed chrom/pos keys.
    Returns (a1, a2) uint8 arrays parallel to it; 0 means the position was not
    seen. Hom-reference records are kept — they are the whole point.
    """
    import gzip as _gz

    import numpy as np

    n = len(needed_packed)
    a1 = np.zeros(n, dtype=np.uint8)
    a2 = np.zeros(n, dtype=np.uint8)
    seen = np.zeros(n, dtype=np.uint8)
    n_block_filled = 0
    opener = _gz.open if str(vcf_path).endswith(".gz") else open
    with opener(vcf_path, "rt") as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.split("\t", 10)
            if len(f) < 10:
                continue
            ref, alt = f[3], f[4]
            # REFERENCE BLOCKS. A gVCF compresses hom-reference stretches into
            # one row spanning POS..END, so 99.8% of called positions have no
            # row of their own and a per-position match never sees them. Those
            # rows carry real information — 244,555 of 247,247 blocks in the
            # callset this was built against are confident 0/0 — so expand them
            # across the needed positions they cover. The person is homozygous
            # for whatever the reference says at each of those positions, which
            # is why this needs the reference sequence and cannot be inferred
            # from the block row (it names REF only at its start).
            if ref_codes is not None and "END=" in f[7]:
                gt0 = f[9].split(":", 1)[0].replace("|", "/")
                # THE SHARED BLOCK RULE (RC7 R-01): a block is read as reference only at the depth floor every other block
                # reader uses (DEFAULT_MIN_BLOCK_DEPTH; MIN_DP when stated), as the panel rows read it. A block with no depth
                # stated is not read.
                if gt0 in ("0/0", "0") and _block_depth_ok(f[8], f[9]):
                    try:
                        end = int(f[7].split("END=", 1)[1].split(";", 1)[0])
                    except (ValueError, IndexError):
                        end = 0
                    start_key = _pack(f[0], f[1]) if f[1].isdigit() else -1
                    if start_key > 0 and end >= int(f[1]):
                        end_key = start_key + (end - int(f[1]))
                        lo = np.searchsorted(needed_packed, start_key, "left")
                        hi = np.searchsorted(needed_packed, end_key, "right")
                        for j in range(lo, hi):
                            if a1[j] == 0 and ref_codes[j]:
                                a1[j] = a2[j] = ref_codes[j]
                                n_block_filled += 1
                continue
            key = _pack(f[0], f[1]) if f[1].isdigit() else -1
            if key < 0:
                continue
            i = np.searchsorted(needed_packed, key)
            if i >= n or needed_packed[i] != key:
                continue
            seen[i] = 1                        # a record of its own: the mask never overrides it
            if len(ref) != 1 or ref not in _ALLELE_CODE:
                continue
            gt = f[9].split(":", 1)[0].replace("|", "/")
            parts = gt.split("/")
            if len(parts) == 1:
                parts = [parts[0], parts[0]]
            if len(parts) != 2 or "." in parts:
                continue
            alts = [x for x in alt.split(",")] if alt not in (".", "") else []
            codes = []
            ok = True
            for p in parts:
                try:
                    idx = int(p)
                except ValueError:
                    ok = False
                    break
                if idx == 0:
                    seq = ref
                elif 1 <= idx <= len(alts):
                    seq = alts[idx - 1]
                else:
                    ok = False
                    break
                if len(seq) != 1 or seq.upper() not in _ALLELE_CODE:
                    ok = False
                    break
                codes.append(_ALLELE_CODE[seq.upper()])
            if ok and len(codes) == 2:
                a1[i], a2[i] = codes[0], codes[1]
    if ref_codes is not None:
        _log(f"  {n_block_filled:,} position(s) resolved from reference blocks")
        if mask is not None and getattr(mask, "vouches_for_snvs", False):
            _log(f"  {_fill_from_mask(mask, needed_packed, ref_codes, a1, a2, seen):,} position(s) resolved from the callable-regions mask")
    return a1, a2


def _fill_from_mask(mask, needed_packed, ref_codes, a1, a2, seen) -> int:
    """A CALLABLE-REGIONS MASK SPEAKS FOR A VARIANTS-ONLY FILE (RC7 G2): an absent substitution inside the producer's confident
    regions is reference there, as every other reader of the mask takes it (core.locus_resolution.MASK_CONFIDENT_HOM_REF). A
    position with a record of its own (`seen`) is never filled. Returns how many were."""
    import numpy as np
    n = 0
    for j in np.where((a1 == 0) & (seen == 0))[0].tolist():
        k = int(needed_packed[j])
        c = {23: "X", 24: "Y", 25: "MT"}.get(k // 1_000_000_000, str(k // 1_000_000_000))
        if ref_codes[j] and mask.covers(c, k % 1_000_000_000):
            a1[j] = a2[j] = ref_codes[j]
            n += 1
    return n


def _block_depth_ok(fmt: str, sample: str) -> bool:
    from core.locus_resolution import DEFAULT_MIN_BLOCK_DEPTH
    f = dict(zip(fmt.split(":"), sample.rstrip("\n").split("\t", 1)[0].split(":"), strict=False))
    for k in ("MIN_DP", "DP"):
        v = f.get(k)
        if v not in (None, "", "."):
            try:
                return int(v) >= DEFAULT_MIN_BLOCK_DEPTH
            except ValueError:
                return False
    return False


def pgs_file_build(path) -> str | None:
    """Which reference build a scoring filename declares, or None. The file's NAME only: a folder whose name happens to hold
    "grch38" (a test's temporary folder named after the test) said nothing about the file inside it."""
    low = Path(str(path)).name.lower()
    if "grch38" in low or "hg38" in low:
        return "grch38"
    if "grch37" in low or "hg19" in low:
        return "grch37"
    return None


def calculate_pgs_by_coordinate(variants: list[dict], needed_packed,
                                a1, a2, default_af: float | None = None, ref_codes=None) -> dict:
    """Score one panel from coordinate-joined genotypes.

    Absence here means "position not present in the callset" rather than
    "person carries no alt allele", so hom-reference sites contribute their real
    dose instead of being dropped.

    THE GATE STILL APPLIES. It was first written without one, on the reasoning
    that a coordinate join removes the selection effect by construction. That is
    true only if hom-reference positions actually appear as records. In a gVCF
    they often do not: reference stretches are compressed into blocks carrying
    an END= span, so a position inside a block is never its own row and cannot
    be matched by coordinate. Measured on a real 30x callset, only 2,802,753 of
    7,600,597 panel positions matched, and those matches were still
    overwhelmingly variant sites — coronary artery disease and BMI came back at
    exactly the 100th percentile, the same artifact the join was meant to
    remove. Resolving block-covered positions needs the reference base at each
    one, which neither the block record nor the scoring file supplies. So the
    same dose-ratio guard runs here, and scores stay withheld until the join can
    actually see hom-reference calls.
    """
    from math import sqrt

    import numpy as np

    raw = mean = var = 0.0
    all_mean = all_var = 0.0                  # the null of the whole score, for the bracket of a score withheld for informative missingness (HV-42)
    n_used = n_missing = n_homref = 0
    obs = exp = 0.0
    n_no_af = n_zero_copies = 0
    af_sources: dict[str, int] = {}
    for v in variants:
        # NEVER A CONSTANT FREQUENCY (RC7 D-A-401, 2026-12-02). A variant with no allele frequency (none published, none in a reference
        # sidecar) took 0.30, and the null of the whole score was built on it: ten scores were withheld at carried-dose ratios of
        # 1.5-2.7 and the stroke score passed at 0.54 with an impossible z. Such a variant is left out of the score and its null, and
        # counted; `default_af` is kept only as an explicit caller's choice.
        _af = v["af"] if v["af"] is not None else default_af
        if _af is None:
            n_no_af += 1
            continue
        all_mean += v["weight"] * 2.0 * _af
        all_var += (v["weight"] ** 2) * 2.0 * _af * (1.0 - _af)
        key = _pack(v["chrom"], v["pos"]) if v.get("pos") else -1
        if key < 0:
            n_missing += 1
            continue
        i = np.searchsorted(needed_packed, key)
        if i >= len(needed_packed) or needed_packed[i] != key or not a1[i]:
            n_missing += 1
            continue
        g = _CODE_ALLELE.get(int(a1[i]), "") + _CODE_ALLELE.get(int(a2[i]), "")
        dose = _dosage(g, v["effect_allele"])
        if dose is None:
            n_missing += 1
            continue
        af = _af
        _src = v.get("af_source") or ("the scoring file" if v["af"] is not None else f"a default of {default_af:g}")
        af_sources[_src] = af_sources.get(_src, 0) + 1
        beta = v["weight"]
        raw += beta * dose
        mean += beta * 2.0 * af
        var += (beta ** 2) * 2.0 * af * (1.0 - af)
        obs += dose
        exp += 2.0 * af
        if dose == 0:
            n_zero_copies += 1
        # HOMOZYGOUS REFERENCE MEANS BOTH ALLELES ARE THE REFERENCE BASE (RC7 D-A-402), not zero copies of the effect allele (which is an
        # alternate homozygote wherever the effect allele is the reference)
        if ref_codes is not None and ref_codes[i] and a1[i] == a2[i] == ref_codes[i]:
            n_homref += 1
        n_used += 1

    total = len(variants)
    if n_no_af == total and total:
        return {"status": "insufficient_data", "confidence": "none", "n_without_frequency": n_no_af,
                "reason": (f"None of the {total:,} scoring-file variants has an allele frequency (the file publishes none and no "
                           "reference frequencies are installed: `python setup.py --pgs-af`), so the score cannot be centered and no "
                           "percentile is computed."),
                "coverage": {"total": total, "chip": 0, "imputed": 0, "missing": total, "low_r2": 0, "pct_callable": 0.0}}
    if n_used == 0 or var <= 0:
        return {"status": "insufficient_data", "confidence": "none",
                "reason": f"None of the {total} scoring-file variants were "
                          "present in the callset at matching coordinates.",
                "coverage": {"total": total, "chip": 0, "imputed": 0,
                             "missing": n_missing, "low_r2": 0,
                             "pct_callable": 0.0}}

    dose_ratio = (obs / exp) if exp > 0 else 0.0
    _src_text = "; ".join(f"{n:,} from {k}" for k, n in sorted(af_sources.items(), key=lambda kv: -kv[1]))
    _homref_text = (f"{n_homref:,} of them homozygous for the reference base" if ref_codes is not None
                    else f"{n_zero_copies:,} of them carrying no copy of the effect allele")
    if dose_ratio > PGS_INFORMATIVE_MISSINGNESS_RATIO:
        return {
            "status": "insufficient_data", "confidence": "none",
            "informative_missingness": True,
            "dose_ratio": round(dose_ratio, 3),
            "bracket": _missingness_bracket(raw, mean, var, all_mean, all_var, dose_ratio, n_used, total),
            "n_hom_reference": n_homref if ref_codes is not None else None, "n_zero_effect_copies": n_zero_copies,
            "n_without_frequency": n_no_af, "frequency_sources": af_sources,
            "reason": (
                f"Carried dose is {dose_ratio:.2f}x what the allele frequencies predict, outside the "
                f"{1.0 / PGS_INFORMATIVE_MISSINGNESS_RATIO:.2f}-{PGS_INFORMATIVE_MISSINGNESS_RATIO:.2f} a score centered on this genome's "
                f"population gives. {n_used:,} of {total:,} scoring-file positions matched ({100.0 * n_used / max(total, 1):.1f}%), "
                f"{_homref_text}; frequencies: {_src_text or 'none'}"
                + (f"; {n_no_af:,} variants have no frequency and are left out" if n_no_af else "")
                + ". The expected mean is not centered on this genome, so no percentile is computed."
            ),
            "coverage": {"total": total, "chip": n_used, "imputed": 0,
                         "missing": n_missing, "low_r2": 0,
                         "pct_callable": round(100.0 * n_used / max(total, 1), 1)},
        }

    z = (raw - mean) / sqrt(var)
    _flags = range_flags(z, dose_ratio, _src_text, n_used, PGS_INFORMATIVE_MISSINGNESS_RATIO)
    pct = _norm_cdf(z) * 100.0
    if pct >= 95:
        tier, cls = "High", "tier-high"
    elif pct >= 80:
        tier, cls = "Elevated", "tier-elevated"
    elif pct >= 20:
        tier, cls = "Average", "tier-average"
    elif pct >= 5:
        tier, cls = "Below Average", "tier-below"
    else:
        tier, cls = "Low", "tier-low"
    pct_callable = 100.0 * n_used / max(total, 1)
    confidence, note = _pgs_confidence(n_used, total, 0)
    return {
        "status": "computed", "raw_score": round(raw, 4),
        "expected_mean": round(mean, 4), "z_score": round(z, 3),
        "percentile": round(pct, 1), "tier": tier, "tier_class": cls,
        "confidence": confidence, "confidence_note": note,
        "match_basis": "coordinate",
        "raw_score_exact": raw,
        "dose_ratio": round(dose_ratio, 3),
        "n_without_frequency": n_no_af, "frequency_sources": af_sources,
        "n_hom_reference": n_homref if ref_codes is not None else None, "n_zero_effect_copies": n_zero_copies,
        **({"range_flags": _flags} if _flags else {}),
        "missingness_gate": PGS_INFORMATIVE_MISSINGNESS_RATIO,
        "coverage": {"total": total, "chip": n_used, "imputed": 0,
                     "missing": n_missing, "low_r2": 0,
                     "pct_callable": round(pct_callable, 1)},
        "n_variants_used": n_used,
    }
