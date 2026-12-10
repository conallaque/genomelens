# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The curated ancient-DNA reference data: loading, counts, allele trajectories and the marker identity gate.

Layer: L1 analysis. Runs in production (read by `ancestry/ancient_dna.py`, pipeline stage 27). Reads the tables
`tools/builders/build_ancient_dna_reference.py` builds, all from CC0 Allen Ancient DNA Resource v66.p1 data plus
present-day frequencies from Ensembl release 116 (provenance and licenses: `data/ancient_dna/README.md`):
  * `viking_people.tsv`: 259 Viking-age people from Denmark, Norway and Sweden;
  * `celtic_people.tsv`: 508 Iron Age people from places and cultures linked to Celtic speech (Iron Age Britain,
    Picts, Gaul, Celtiberians, Hallstatt, La Tene);
    each person with Y and mtDNA calls and the allele read at each panel marker on the capture panel;
  * `markers.tsv`: the 14-marker panel, plus-strand GRCh38 alleles, present-day frequencies, evidence and sources;
  * `timeline.tsv`: each marker's allele counts by period in Scandinavia and in Britain and Ireland;
  * `scandinavia_periods.tsv`, `britain_periods.tsv`: who is in the other periods;
  * `y_names.tsv` (curated): familiar Y-marker names the engine's tree lists under a synonym.
Frequencies are shares of reads: most ancient genomes here are low coverage and give one random read per person at
a site. Nothing in this module reads a genome, prices anything or makes a health claim.
"""
from __future__ import annotations

import csv
import functools
import logging
import math
from collections import Counter
from pathlib import Path

logger = logging.getLogger(__name__)

from core.paths import home  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data" / "ancient_dna"
MARKER_TABLE = DATA_DIR / "markers.tsv"
TIMELINE = DATA_DIR / "timeline.tsv"
Y_NAMES = DATA_DIR / "y_names.tsv"
DBSNP_ALLELES = ROOT / "data" / "dbsnp_alleles.tsv"
PRESENT_DAY_KEYS = ("pd_ceu", "pd_gbr", "pd_fin", "pd_ibs", "pd_gnomad_nfe")

# The two comparison sets. `groups` are the values of `group_field` the page breaks counts down by.
PANELS: dict[str, dict] = {
    "viking": {"title": "Viking-age Scandinavia", "people": DATA_DIR / "viking_people.tsv",
               "periods": DATA_DIR / "scandinavia_periods.tsv", "region": "Scandinavia", "set_period": "Viking Age",
               "group_field": "country", "groups": ("Denmark", "Norway", "Sweden"),
               "period_order": ("Mesolithic", "Neolithic", "Bronze Age", "Iron Age", "Viking Age", "Medieval")},
    "celtic": {"title": "Celtic-speaking Iron Age Europe", "people": DATA_DIR / "celtic_people.tsv",
               "periods": DATA_DIR / "britain_periods.tsv", "region": "Britain and Ireland", "set_period": "Iron Age",
               "group_field": "subgroup",
               "groups": ("Iron Age Britain", "Picts", "Gaul", "Celtiberians", "Hallstatt", "La Tene"),
               "period_order": ("Mesolithic", "Neolithic", "Beaker and Early Bronze Age",
                                "Middle and Late Bronze Age", "Iron Age", "Roman", "Early medieval", "Medieval")},
}
GROUP_LABELS = {"La Tene": "La Tène"}
# Iron Age people on the European continent, pooled for the then-and-now comparison.
CONTINENT = ("Gaul", "Celtiberians", "Hallstatt", "La Tene")


def read_tsv(path: Path) -> list[dict]:
    with open(path, newline="", encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# The marker panel, read at import so `core.curated_sources` finds it; `validate_markers` is its identity gate.
PANEL_MARKERS: tuple[dict, ...] = tuple(read_tsv(MARKER_TABLE)) if MARKER_TABLE.exists() else ()


def available() -> bool:
    files = [TIMELINE, Y_NAMES, *(p["people"] for p in PANELS.values()), *(p["periods"] for p in PANELS.values())]
    return all(f.exists() for f in files) and bool(PANEL_MARKERS)


def group_label(name: str) -> str:
    return GROUP_LABELS.get(name, name)


@functools.cache
def people(panel: str) -> tuple[dict, ...]:
    return tuple(read_tsv(PANELS[panel]["people"]))


def wilson(k: float, n: int, z: float = 1.959964) -> tuple[float, float]:
    """95% Wilson score interval for k successes in n draws."""
    if n <= 0:
        return (0.0, 1.0)
    p = k / n
    center = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return (max(0.0, center - half), min(1.0, center + half))


def marker_frequency(panel: str, rsid: str, effect: str, groups: tuple[str, ...] | None = None) -> dict:
    """Share of a set's reads at `rsid` that carry `effect`, with its 95% interval; `groups` limits the people."""
    field = PANELS[panel]["group_field"]
    reads = [row[rsid] for row in people(panel)
             if row.get(rsid) and (groups is None or row[field] in groups)]
    k = sum(r.count(effect) / len(r) for r in reads)
    lo, hi = wilson(k, len(reads))
    return {"k": round(k, 2), "n": len(reads), "freq": k / len(reads) if reads else None, "ci95": (lo, hi)}


@functools.lru_cache(maxsize=1)
def timeline() -> dict[str, dict[str, list[dict]]]:
    """region -> rsid -> one row per period (oldest first): dates, people, effect-allele reads, frequency, interval."""
    order = {p["region"]: p["period_order"] for p in PANELS.values()}
    out: dict[str, dict[str, list[dict]]] = {}
    for row in read_tsv(TIMELINE):
        k, n = float(row["effect_reads"]), int(row["reads"])
        lo, hi = wilson(k, n)
        out.setdefault(row["region"], {}).setdefault(row["rsid"], []).append({
            "period": row["period"], "start_ce": int(row["start_ce"]), "end_ce": int(row["end_ce"]),
            "mean_ce": int(row["mean_ce"]), "n_people": int(row["n_people"]), "k": k, "n": n,
            "freq": k / n if n else None, "ci95": (lo, hi)})
    for region, markers in out.items():
        for rows in markers.values():
            rows.sort(key=lambda r: order[region].index(r["period"]))
    return out


@functools.cache
def period_sizes(panel: str) -> dict[str, int]:
    """People in each period of the set's region (the set itself included), oldest first."""
    spec = PANELS[panel]
    rows = next(iter(timeline().get(spec["region"], {}).values()), [])
    return {r["period"]: r["n_people"] for r in rows}


@functools.lru_cache(maxsize=1)
def y_names() -> dict[str, str]:
    """Familiar marker name -> the engine tree's clade, for markers the tree lists under a synonym."""
    return {r["name"]: r["clade"] for r in read_tsv(Y_NAMES)}


@functools.lru_cache(maxsize=1)
def _dbsnp() -> dict[str, dict]:
    return {row["rsid"]: row for row in read_tsv(DBSNP_ALLELES)}


def _fasta_base(chrom: str, pos: int) -> str | None:
    """The GRCh38 reference base from the installed genome FASTA (`setup.py` puts it at `reference/genome/GRCh38.fa`,
    the path `core.variant_norm` reads), or None when none is installed."""
    path = home().resolve() / "reference" / "genome" / "GRCh38.fa"   # GENOMELENS_HOME (core/paths.py), else this checkout
    if not (path.exists() and path.with_name(path.name + ".fai").exists()):
        return None
    try:
        import pysam

        with pysam.FastaFile(str(path)) as fa:
            name = chrom if chrom in fa.references else f"chr{chrom}"
            if name not in fa.references:
                return None
            return fa.fetch(name, pos - 1, pos).upper()
    except Exception as exc:
        logger.warning("reading the GRCh38 reference base at %s:%s from the installed FASTA failed (%s: %s); "
                       "the base is treated as unknown", chrom, pos, type(exc).__name__, exc)
        return None


def validate_markers(markers=None, *, check_fasta: bool = True) -> list[str]:
    """Identity gate for `PANEL_MARKERS`: every row must agree with the allele records it was built from.

    Three checks, each against an independent record: Ensembl's GRCh38 allele string stored with the row (the
    reference base is its first allele, and both panel alleles must be at the site); `data/dbsnp_alleles.tsv` when
    the rsID is there; and the base of the installed GRCh38 FASTA when one is installed. Returns the problems found;
    a marker with a problem is never read from a genome.
    """
    problems = []
    for m in (PANEL_MARKERS if markers is None else markers):
        rsid, ref, eff, oth = m["rsid"], m["ref_grch38"], m["effect_allele"], m["other_allele"]
        ens = m["ensembl_alleles"].split("/")
        if ens[0] != ref:
            problems.append(f"{rsid}: reference base {ref} is not Ensembl's {ens[0]}")
        if not {eff, oth} <= set(ens) or eff == oth:
            problems.append(f"{rsid}: alleles {eff}/{oth} are not both in Ensembl's {m['ensembl_alleles']}")
        d = _dbsnp().get(rsid)
        if d is not None:
            if (d["chrom"], d["pos_grch38_1based"]) != (m["chrom"], m["pos_grch38"]):
                problems.append(f"{rsid}: position {m['chrom']}:{m['pos_grch38']} is not dbSNP's")
            if d["ref"] != ref:
                problems.append(f"{rsid}: reference base {ref} is not dbSNP's {d['ref']}")
        if check_fasta:
            base = _fasta_base(m["chrom"], int(m["pos_grch38"]))
            if base is not None and base != ref:
                problems.append(f"{rsid}: the installed GRCh38 FASTA has {base} at {m['chrom']}:{m['pos_grch38']}")
    return problems


def group_counts(panel: str) -> dict[str, int]:
    field = PANELS[panel]["group_field"]
    return dict(Counter(row[field] for row in people(panel)))
