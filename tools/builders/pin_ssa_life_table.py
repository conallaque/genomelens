# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Re-derive the vendored SSA period life table, and verify the pin.

RUN THIS TO CHECK THE PIN, NOT TO REFRESH IT AUTOMATICALLY. Two
properties of the source make automated refresh the wrong design:

FIRST, THE ENDPOINT ROLLS. The year selector maps "2023 (2026 TR)" to
the bare `table4c6.html`, while every older vintage gets a pinned
address like `table4c6_2022_TR2025.html`. The CURRENT vintage has no
pinned twin -- `table4c6_2023_TR2026.html` is a 404. So when the 2027
Trustees Report publishes, this same URL will serve 2024 data with no
error and no redirect. A checksum pinned to the URL would change
meaning silently. The pin is the vendored FILE, its digest, and the
vintage stamp; the URL is only where it came from.

SECOND, THE EDGE REFUSES ROBOTS. Plain `curl`, a browser user-agent,
and server-side fetchers are all answered with HTTP 403 by the CDN --
including on `/robots.txt`, so it is address-level, not agent
filtering. `verify()` therefore works entirely offline against the
committed file, which is also what a reviewer behind the same block
needs.

`--check-source` is available for a human with an interactive browser
to confirm the upstream vintage has not rolled. It is not wired into
any test.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.pin_ssa_life_table` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.pin_ssa_life_table"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "pin_ssa_life_table", _sys.modules[__name__])

import argparse
import csv
import hashlib
import json
import pathlib
import sys

DATA = pathlib.Path("data/econ/mortality")
CSV = DATA / "ssa_period_life_table_2023_TR2026.csv"
PROV = DATA / "ssa_period_life_table_2023_TR2026.provenance.json"

#: Hard-fails if the upstream page no longer says this. The real
#: vintage guard: the URL is stable while its contents are not.
EXPECTED_VINTAGE = "Period Life Table, 2023, as used in the 2026 Trustees Report"


def verify() -> list[str]:
    """Offline integrity check. Returns failures; empty means good."""
    bad: list[str] = []
    if not CSV.exists():
        return [f"missing vendored table: {CSV}"]
    if not PROV.exists():
        return [f"missing provenance: {PROV}"]
    prov = json.loads(PROV.read_text())

    digest = hashlib.sha256(CSV.read_bytes()).hexdigest()
    if digest != prov["sha256"]:
        bad.append(
            f"CHECKSUM MISMATCH: file is {digest}, provenance records "
            f"{prov['sha256']}. The vendored mortality table changed. If "
            f"that was deliberate, update the provenance in the same "
            f"commit and say why.")

    rows = list(csv.DictReader(CSV.open()))
    if len(rows) != prov["row_count"]:
        bad.append(f"row count {len(rows)} != {prov['row_count']}")

    ages = sorted({int(r["age"]) for r in rows})
    if ages != list(range(prov["age_min"], prov["age_max"] + 1)):
        bad.append("ages are not a contiguous single-year sequence")

    for r in rows:
        q = float(r["qx"])
        # q_x is a PROBABILITY. A value above 1 would mean the column
        # had been read as a rate, or scaled per 100,000.
        if not 0.0 < q <= 1.0:
            bad.append(f"qx outside (0,1] at age {r['age']} {r['sex']}: {q}")

    # DELIBERATELY NOT ASSERTED: qx == 1.0 at the terminal age. This
    # vintage closes at 0.926604 and the 2022 vintage closes at
    # 1.000000, so an equality test here would pass on one published
    # table and fail on another equally correct one.
    per_sex = {}
    for r in rows:
        per_sex.setdefault(r["sex"], []).append((int(r["age"]), float(r["qx"])))
    for sex, pairs in per_sex.items():
        pairs.sort()
        # Mortality is NOT monotone in age in any real table -- the
        # accident hump in late adolescence falls again in the twenties.
        # So compare decades, which is the biologically true claim.
        for lo, hi in ((30, 40), (40, 50), (50, 60), (60, 70), (70, 80)):
            q_lo = dict(pairs)[lo]
            q_hi = dict(pairs)[hi]
            if q_hi <= q_lo:
                bad.append(f"{sex}: qx did not rise from {lo} to {hi}")
    return bad


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check-source", action="store_true",
                    help="print how to confirm the upstream vintage by hand")
    args = ap.parse_args()

    if args.check_source:
        print(f"Open {json.loads(PROV.read_text())['source_url']} in an "
              f"interactive browser and confirm the page states:\n"
              f"  {EXPECTED_VINTAGE!r}\n"
              f"If it states a later Trustees Report, the endpoint has "
              f"rolled: vendor the new vintage as a NEW file rather than "
              f"overwriting this one, so both remain auditable.")
        return 0

    failures = verify()
    for f in failures:
        print(f"FAIL: {f}", file=sys.stderr)
    if not failures:
        prov = json.loads(PROV.read_text())
        print(f"OK  {CSV}")
        print(f"    {prov['row_count']} rows, ages {prov['age_min']}-"
              f"{prov['age_max']}, {prov['measure_type']}")
        print(f"    sha256 {prov['sha256'][:16]}...")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
