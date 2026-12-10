# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pin the US resident population by single year of age (ages 0 to 64) from a Census Bureau file you have already downloaded.

Layer: outside the product (developer tooling). `econ/program/payer_budget.py` weights a plan's eligible members by age with the
national under-65 mix (A12, route 07), and a plan replaces it with its own counts. The source is the Census Bureau's national
estimates by sex and single year of age (`nc-est2025-agesex-res.csv`, public data; vintage 2025). This tool READS the file as data
(csv only: nothing in it is run), keeps the July 1, 2025 estimates for ages 0 to 64, and writes a derived table and its provenance
file, in the convention of `data/econ/mortality/`. The table is JSON because the repository ignores `*.csv` and lets one exact
path back in at a time (`.gitignore`); this keeps that shared file untouched. The downloaded file itself is never committed.

    python -m tools.builders.pin_census_population --source PATH/nc-est2025-agesex-res.csv [--retrieved YYYY-MM-DD]
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_DIR = ROOT / "data" / "econ" / "population"
DATASET_ID = "us_resident_population_by_age_2025"
SOURCE_URL = "https://www2.census.gov/programs-surveys/popest/datasets/2020-2025/national/asrh/nc-est2025-agesex-res.csv"
COLUMN = "POPESTIMATE2025"
AGE_MAX = 64


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_source(path: Path) -> dict[tuple[int, int], int]:
    """{(sex, age): estimate} for sex 0 (both), 1 (male), 2 (female), single years of age; the 999 row (all ages) is kept as age 999."""
    out = {}
    with path.open(newline="", encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            out[(int(r["SEX"]), int(r["AGE"]))] = int(r[COLUMN])
    return out


def derive(source: Path, retrieved: str) -> tuple[str, dict]:
    est = read_source(source)
    by_age = {}
    for a in range(0, AGE_MAX + 1):
        t, m, f = est[(0, a)], est[(1, a)], est[(2, a)]
        if t != m + f:
            raise ValueError(f"age {a}: total {t} is not male {m} plus female {f}")
        by_age[str(a)] = {"total": t, "male": m, "female": f}
    text = json.dumps({"dataset_id": DATASET_ID, "unit": "persons, July 1, 2025 estimate", "by_age": by_age}, indent=1) + "\n"
    total_all = est[(0, 999)]
    under = sum(est[(0, a)] for a in range(0, AGE_MAX + 1))
    prov = {
        "dataset_id": DATASET_ID,
        "source_agency": "US Census Bureau, Population Division",
        "publication_title": "National resident population by sex and single year of age, vintage 2025 (nc-est2025-agesex-res.csv)",
        "vintage_stamp_verbatim": COLUMN,
        "data_year": "2025",
        "source_url": SOURCE_URL,
        "retrieval_date": retrieved,
        "retrieval_method": "curl against the Census file server, which serves it to programs without a login; read as data only",
        "measure_type": "RESIDENT_POPULATION_ESTIMATE",
        "unit_verbatim_from_source": "persons, July 1, 2025 estimate (column POPESTIMATE2025)",
        "age_interval": "single year of age",
        "age_min": 0,
        "age_max": AGE_MAX,
        "row_count": AGE_MAX + 1,
        "sex_categories": ["total", "male", "female"],
        "population_all_ages": total_all,
        "population_under_65": under,
        "population_65_and_over": total_all - under,
        "license": "US Government work, public domain (17 U.S.C. 105); the file states no license of its own",
        "source_file_sha256": sha256(source),
        "source_file_bytes": source.stat().st_size,
        "sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
        "extraction_script": "tools/builders/pin_census_population.py",
        "caveats": [
            "NATIONAL, NOT A PLAN'S. A commercial plan's age mix differs from the national under-65 mix (employer plans skew "
            "toward working ages); a plan replaces it with its own member counts.",
            "ESTIMATES, REVISED EVERY YEAR. The Census Bureau revises each vintage, so the pin is this vendored file and its "
            "checksum, never the URL.",
            "AGES 65 AND OVER ARE LEFT OUT ON PURPOSE: they are Medicare ages, out of a commercial plan's budget. Their total is "
            "recorded above so the share of the whole population can be recomputed.",
        ],
    }
    return text, prov


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--source", required=True, type=Path, help="the downloaded nc-est2025-agesex-res.csv")
    ap.add_argument("--retrieved", default="2026-11-23", help="the date the file was fetched")
    a = ap.parse_args(argv)
    text, prov = derive(a.source, a.retrieved)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    (OUT_DIR / f"{DATASET_ID}.json").write_text(text, encoding="utf-8")
    (OUT_DIR / f"{DATASET_ID}.provenance.json").write_text(json.dumps(prov, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"wrote {OUT_DIR / (DATASET_ID + '.json')} ({prov['row_count']} ages) and its provenance file")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
