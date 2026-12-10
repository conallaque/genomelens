# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Place the CAD polygenic z-score against the person's own ancestry group (A19, 2026-11-24; review B1, step 3).

WHY. `risk/prs.py` places a CAD score at a percentile of the exact distribution of the score under the panel's own model (E-103: literature
allele frequencies under Hardy-Weinberg, SNPs independent), which is centered on European allele frequencies; until E-103 it read the percentile
off a normal curve of the z-score. On the 2,504 public 1000 Genomes phase 3 samples the normal curve of the panel as first built (14 SNPs,
the three 9p21 SNPs counted as three) put 25.8% of European-ancestry genomes and 2.7% of African-ancestry genomes at or above the 80th
percentile, against 20% in each by the meaning of a percentile; the z-scores' spread was 1.4 to 1.5 in every superpopulation but the
African (1.02), against 1 by design (ledger entries `cad_prs_percentile_at_or_above_80` and `_95`, recorded as found, which keep measuring
that curve). Counting each locus once (A25, E-061) brought the spread in European-ancestry samples to 1.0 and the share at or above the 80th
percentile to 17.5% on the exact percentile (17.3% on the normal curve; the target lies inside its interval), and the groups are still
filled very unevenly (0.8% of African-ancestry genomes, 32.3% of admixed American ones; ledger entries `..._locus_once`, which follow the
engine). The statin decision this score gates is priced for "the top fifth", so an ancestry group the percentile over- or under-fills is
mis-flagged.

WHAT THIS DOES. `data/validation/cad14_ancestry_calibration.json` (built by `tools/research/build_cad_ancestry_calibration.py`) holds, for
each superpopulation, the quantiles of the engine's OWN z-score in that population. `within_ancestry_percentile(z, population)` places
a z-score in that table, so the top fifth is the top fifth of the person's own group. It changes the centering and the spread of the
score's percentile. It does not validate the score's association with disease (the instrument-transfer assumption the CAD row carries
stays), and it is only as good as the reference group is a stand-in for the person: an admixed or ambiguous ancestry call, or none, is
left on the European-centered percentile and says so.
"""
from __future__ import annotations

import gzip
import json
import math
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TABLE = ROOT / "data" / "validation" / "cad14_ancestry_calibration.json"
FIXTURE = "data/validation/fixtures/cad14_1000g_phase3.tsv.gz"
SAMPLES = "data/validation/fixtures/cad14_1000g_phase3_samples.txt.gz"
PANEL = "data/validation/fixtures/integrated_call_samples_v3.20130502.ALL.panel.gz"
#: the percentiles the table holds (every half percentile), so the tails the thresholds read (80, 95) are resolved to a fraction of a point
GRID = [i / 2.0 for i in range(0, 201)]
SUPERPOPULATIONS = ("AFR", "AMR", "EAS", "EUR", "SAS")
CAD = "Coronary Artery Disease"
#: the tables of the other six panels (A34, 2026-11-26): the same quantiles of the engine's own z-score per superpopulation, built by `tools/research/build_prs_ancestry_tables.py`; the CAD panel keeps A19's `TABLE`
PANEL_TABLES = ROOT / "data" / "validation" / "prs_ancestry_tables.json"

# "hispanic" (A35, 2026-11-26, E-162): the pipeline's ancestry attribute names the ancestry module's Admixed American group "Hispanic" since Lane B's alias (the carrier-frequency tables use that word and
# describe US Hispanic and Latino populations, so the reading is an approximation, and a person in this group may be mostly Native American). The economics path reads the ATTRIBUTE, not the module's
# raw label, so without this entry an AMR-called genome kept the European-centered percentile, which puts 32% of AMR genomes in the top fifth, against 20%: A19's AMR table never applied to it.
_NAMES = {"eur": "EUR", "european": "EUR", "afr": "AFR", "african": "AFR", "eas": "EAS", "east asian": "EAS", "sas": "SAS",
          "south asian": "SAS", "amr": "AMR", "american": "AMR", "admixed american": "AMR", "ad mixed american": "AMR", "hispanic": "AMR"}


def normalize_population(name) -> str | None:
    """A 1000 Genomes superpopulation code from a code or a name, or None."""
    return _NAMES.get(str(name or "").strip().lower())


@lru_cache(maxsize=1)
def _table() -> dict:
    table: dict = json.loads(TABLE.read_text(encoding="utf-8"))
    return table


def reference_scores() -> dict[str, list[float]]:
    """The engine's z-score of every public 1000 Genomes phase 3 sample, by superpopulation, in sample order (the same formula as
    `risk.prs._score_panel`: literature allele frequencies under Hardy-Weinberg, SNPs independent). Public fixtures only."""
    from risk.prs import PRS_PANELS
    variants = PRS_PANELS["Coronary Artery Disease"]["variants"]
    sp: dict[str, str] = {}
    with gzip.open(ROOT / PANEL, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] != "sample":
                sp[f[0]] = f[2]
    with gzip.open(ROOT / SAMPLES, "rt") as fh:
        ids = [s.strip() for s in fh if s.strip()]
    rows = {}
    with gzip.open(ROOT / FIXTURE, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = (f[1], f[2], f[3:])
    raw = dict.fromkeys(ids, 0.0)
    mean = var = 0.0
    for v in variants:
        ref, alt, gts = rows[v["rsid"]]
        ea = v["effect_allele"]
        if ea not in (ref, alt):
            raise ValueError(f"{v['rsid']}: effect allele {ea} is neither {ref} nor {alt}")
        for sid, gt in zip(ids, gts, strict=True):
            n_alt = sum(1 for a in gt.replace("|", "/").split("/") if a == "1")
            raw[sid] += v["log_or"] * (n_alt if ea == alt else 2 - n_alt)
        mean += v["log_or"] * 2 * v["af"]
        var += v["log_or"] ** 2 * 2 * v["af"] * (1 - v["af"])
    sd = math.sqrt(var)
    out: dict[str, list[float]] = {p: [] for p in SUPERPOPULATIONS}
    for sid in ids:
        out[sp[sid]].append((raw[sid] - mean) / sd)
    return out


def quantiles(values: list[float], grid=GRID) -> list[float]:
    """Linear-interpolated quantiles of `values` at each percentile of `grid` (type 7, as numpy's default)."""
    xs = sorted(values)
    n = len(xs)
    out = []
    for p in grid:
        h = (n - 1) * p / 100.0
        lo = math.floor(h)
        hi = min(lo + 1, n - 1)
        out.append(round(xs[lo] + (h - lo) * (xs[hi] - xs[lo]), 5))
    return out


def percentile_in(z: float, q: list[float], grid=GRID) -> float:
    """The percentile (0 to 100) of `z` in a quantile table `q` over `grid`, by linear interpolation."""
    z = float(z)
    if z <= q[0]:
        return float(grid[0])
    if z >= q[-1]:
        return float(grid[-1])
    lo, hi = 0, len(q) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if q[mid] <= z:
            lo = mid
        else:
            hi = mid
    span = q[hi] - q[lo]
    frac = 0.5 if span <= 0 else (z - q[lo]) / span
    return float(grid[lo] + frac * (grid[hi] - grid[lo]))


@lru_cache(maxsize=1)
def _panel_tables() -> dict:
    """A34's file as stored (`{"grid_percentiles": [...], "panels": {panel: {"populations": {group: {"n", "quantiles", ...}}, "fingerprint": ...}}}`), or `{}` when it is absent."""
    if not PANEL_TABLES.exists():
        return {}
    tables: dict = json.loads(PANEL_TABLES.read_text(encoding="utf-8"))
    return tables


def has_table(panel: str) -> bool:
    """True when the panel can be placed within an ancestry group: the CAD panel (A19) and the six panels of A34's file."""
    return panel == CAD or panel in _panel_tables().get("panels", {})


def _entry(panel: str, pop: str) -> tuple[dict, list[float]] | None:
    if panel == CAD:
        t = _table()
        return t["populations"][pop], t["grid_percentiles"]
    tables = _panel_tables()
    p = tables.get("panels", {}).get(panel)
    return None if p is None else (p["populations"][pop], tables["grid_percentiles"])


def within_ancestry_percentile(z: float, population, panel: str = CAD) -> float | None:
    """The percentile (0 to 100) of `z` among the 1000 Genomes samples of `population`, by linear interpolation in the panel's quantile table (the CAD panel's unless `panel` names another);
    None when the population is not one of the five or the panel has no table."""
    pop = normalize_population(population)
    entry = None if pop is None else _entry(panel, pop)
    if entry is None:
        return None
    e, grid = entry
    return percentile_in(z, e["quantiles"], grid)


def reference_size(population, panel: str = CAD) -> int | None:
    pop = normalize_population(population)
    entry = None if pop is None else _entry(panel, pop)
    return None if entry is None else int(entry[0]["n"])


def usable_ancestry(ancestry_result) -> str | None:
    """The superpopulation a result names, only when it makes a call it stands behind: a primary population that is one of the five,
    not suppressed and not ambiguous. Anything else is None, and the percentile stays European-centered."""
    a = ancestry_result or {}
    if not a.get("available", True) or a.get("ancestry_call_suppressed") or a.get("ambiguous"):
        return None
    return normalize_population(a.get("primary_population"))
