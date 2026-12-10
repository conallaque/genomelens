# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run the synthetic pilot cohort and emit the manifest and artifacts.

Everything this writes is derived from the synthetic cohort. It never opens a
personal genome, never reads a path outside the output directory it is given,
and records no filename, sample identifier, or genotype.
"""

from __future__ import annotations
# Restructure Phase 6: `tools.run_pilot` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.run_pilot"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "run_pilot", _sys.modules[__name__])

import argparse
import datetime
import json
import subprocess
from pathlib import Path
from typing import Any

PILOT_ID = "SYNTHETIC-PILOT-001"
MANIFEST_VERSION = "pilot-manifest-1.0"


def _build_provenance() -> dict[str, Any]:
    """Commit and working-tree state, so a render is reproducible or says not."""
    def git(*args) -> str:
        try:
            return subprocess.run(("git", *args), capture_output=True,
                                  text=True, timeout=5,
                                  cwd=Path(__file__).resolve().parents[2]
                                  ).stdout.strip()
        except Exception:
            return ""

    short = git("rev-parse", "--short", "HEAD") or "unknown"
    dirty = bool(git("status", "--porcelain"))
    return {
        "commit": short,
        "working_tree": "modified" if dirty else "clean",
        "reproducible": not dirty,
        "note": ("" if not dirty else
                 "produced from a modified working tree, so the exact code "
                 "that generated these figures is not recoverable from the "
                 "commit above"),
    }


def build_manifest(cohort, runs) -> dict[str, Any]:
    """The pilot run manifest. Carries no genomic or personal content."""
    from core.privacy_mode import active_mode
    from econ.audit.cohort_pilot import FAILED, PARTIAL, SUCCESS
    from econ.partner.partner_export import SCHEMA_VERSION

    rec = cohort.reconciliation
    statuses = [g.analysis_status for g in cohort.genomes]
    warnings = [f"{g.study_id}: {g.status_reason}" for g in cohort.genomes
                if g.status_reason]

    return {
        "manifest_version": MANIFEST_VERSION,
        "pilot_id": cohort.pilot_id,
        "run_timestamp_utc": datetime.datetime.now(
            datetime.timezone.utc).isoformat(timespec="seconds"),
        "partner_schema_version": SCHEMA_VERSION,
        "build": _build_provenance(),
        "privacy_mode": active_mode().value,
        "data_class": "synthetic",
        "inputs": {
            "genomes_submitted": len(cohort.genomes),
            "source_types": sorted({g.source_type for g in cohort.genomes}),
            "genome_builds": sorted({g.genome_build for g in cohort.genomes}),
        },
        "results": {
            "success": statuses.count(SUCCESS),
            "partial": statuses.count(PARTIAL),
            "failed": statuses.count(FAILED),
            "distinct_pathways": cohort.aggregate("distinct_pathways").value,
            "pathway_instances": cohort.aggregate("pathway_instances").value,
        },
        "warnings": warnings,
        "validation": {
            "status_reconciles": rec["status_reconciles"],
            "pathways_reconcile": rec["pathways_reconcile"],
            "monetary_aggregates_constructed": sorted(
                k for k, a in cohort.aggregates.items() if a.is_money),
        },
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="pilot-out",
                    help="directory to write pilot artifacts into")
    ap.add_argument("--quiet", action="store_true")
    args = ap.parse_args(argv)

    from econ.audit.cohort_pilot import aggregate, analyze_genome
    from econ.partner.partner_export import genome_export, validate
    from tools.demo.synthetic_cohort import build_cohort

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)

    specs = build_cohort()
    runs = [analyze_genome(s, d) for s, d in specs]
    cohort = aggregate(runs, pilot_id=PILOT_ID)

    exports = [validate(genome_export(r)) for r in runs]
    (out / "partner-export-example.json").write_text(
        json.dumps(exports[3], indent=2, sort_keys=True), encoding="utf-8")
    (out / "partner-export-cohort.json").write_text(
        json.dumps(exports, indent=2, sort_keys=True), encoding="utf-8")

    manifest = build_manifest(cohort, runs)
    (out / "pilot-manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True), encoding="utf-8")

    from report.cohort_report import render_cohort_report
    (out / "synthetic-cohort-results.html").write_text(
        render_cohort_report(cohort), encoding="utf-8")

    if not args.quiet:
        print(f"pilot {cohort.pilot_id}: {len(runs)} genomes -> {out}")
        for k, v in manifest["results"].items():
            print(f"  {k}: {v}")
        print(f"  validation: {manifest['validation']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
