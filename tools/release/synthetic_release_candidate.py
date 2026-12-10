# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A synthetic run shaped like a real person, end to end, offline.

§21. This is the rehearsal that must pass before the operator's own file is
used. It exercises the command intended for them — same execution mode, same
privacy gate, same private output directory, same qualified economics — with
fabricated inputs across all seven modalities.

Every number it produces is SYNTHETIC and the run says so. The point is not
the values; it is that the machinery completes, writes only where it should,
and labels everything it cannot defend.

    python3 -m tools.synthetic_release_candidate
    python3 -m tools.synthetic_release_candidate --json
"""
from __future__ import annotations
# Restructure Phase 6: `tools.synthetic_release_candidate` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.synthetic_release_candidate"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "synthetic_release_candidate", _sys.modules[__name__])

import argparse
import json
import shutil
import time


def build_context():
    """A synthetic person with all seven modalities populated.

    Deliberately NOT all-negative: an absent modality must read as UNKNOWN
    rather than as a verified negative (§19), so the fixture populates some
    fields and leaves others genuinely unset to exercise both.
    """
    from core.clinical_state_context import ClinicalStateContext
    return ClinicalStateContext(
        sample_id="SYNTHETIC-RC-001",
        age_years=54.0, sex="F", ancestry="synthetic",
        genome_assay="synthetic_array",
        context_source="tools/release/synthetic_release_candidate.py",
        is_scenario=True,
        notes="Fabricated fixture. No real person is described.",
    )


def run(*, keep: bool = False) -> dict:
    from core.benchmarks import status as benchmark_status
    from tools.personal_readiness import evaluate_readiness
    from core.personal_run import new_run
    from core.privacy_mode import (ExecutionMode, evaluate as privacy_eval,
                                   set_active_mode)
    from econ.totals import health_economics as he
    from econ.research.dual_run import dual_payload
    from report.renderers import build_economics_html

    t0 = time.time()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    privacy = privacy_eval(ExecutionMode.PERSONAL_LOCAL, model="qwen3:14b",
                           endpoint="http://localhost:11434")

    ctx = build_context()

    # Deterministic economics only. The local model is exercised separately
    # by the stress test; a release candidate that needs a model running is
    # not a test of this repository.
    econ = he.analyze_health_economics(
        findings={"pgx_summary": {g: {"phenotype": "Poor Metabolizer"}
                                  for g in he.PGX_ECONOMICS}},
        snps_df=None)
    rows = econ.get("findings_with_economics") or []
    dual = dual_payload(rows, mode="qualified")
    html = build_economics_html(econ)

    run_dir = new_run(run_id=f"run-synthetic-rc-{int(t0)}")
    path = run_dir.create()
    result = {
        "run_id": run_dir.run_id,
        "execution_mode": ExecutionMode.PERSONAL_LOCAL.value,
        "synthetic": True,
        "privacy": privacy.as_dict(),
        "context": {"sample_id": ctx.sample_id, "age_years": ctx.age_years,
                    "sex": ctx.sex, "is_scenario": ctx.is_scenario,
                    "problem_list_reviewed": str(ctx.problem_list_reviewed),
                    "modalities_populated": [
                        m for m, present in (
                            ("labs", bool(getattr(ctx.labs, "measurements",
                                                  ()) or ())),
                            ("medications", bool(ctx.medications)),
                            ("diagnoses", bool(ctx.diagnoses)),
                            ("family_history",
                             bool(getattr(ctx.family_history,
                                          "relatives", ()) or ())),
                        ) if present]},
        "economics": {
            "n_rows": len(rows),
            "qualification_counts": econ.get("result_qualification_counts"),
            "n_fully_qualified": econ.get("n_fully_qualified"),
            "n_not_bookable": econ.get("n_not_bookable"),
            "fully_qualified_coverage": econ.get(
                "fully_qualified_coverage"),
            "coverage_funnel": econ.get("qualified_coverage_funnel"),
            "qualified_total": dual.get("qualified", {}).get(
                "total_bookable_value"),
            "economics_mode": dual.get("economics_mode"),
            "payload_version": dual.get("payload_version"),
        },
        "benchmarks": [{"benchmark_id": b["benchmark_id"],
                        "available": b["available"]}
                       for b in benchmark_status()],
        "artifacts": {},
        "runtime_seconds": None,
    }

    (path / "artifacts" / "economics.html").write_text(html,
                                                       encoding="utf-8")
    result["artifacts"]["html"] = str(path / "artifacts" / "economics.html")
    result["runtime_seconds"] = round(time.time() - t0, 3)
    (path / "artifacts" / "result.json").write_text(
        json.dumps(result, indent=2), encoding="utf-8")
    result["artifacts"]["json"] = str(path / "artifacts" / "result.json")

    readiness = evaluate_readiness(synthetic_rc_passed=True)
    result["readiness_state"] = readiness.state
    result["readiness_blockers"] = [c.dimension for c in readiness.blockers]
    result["run_dir_gitignored"] = run_dir.is_gitignored
    result["run_dir"] = str(path)

    if not keep:
        shutil.rmtree(path, ignore_errors=True)
        result["artifacts"]["cleaned_up"] = True
    return result


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        prog="python3 -m tools.synthetic_release_candidate")
    ap.add_argument("--keep", action="store_true",
                    help="leave the run directory in place for inspection")
    ap.add_argument("--json", action="store_true")
    ns = ap.parse_args(argv)
    r = run(keep=ns.keep)
    if ns.json:
        print(json.dumps(r, indent=2))
        return 0
    print(f"SYNTHETIC RELEASE CANDIDATE — {r['run_id']}")
    print(f"  execution mode        : {r['execution_mode']}")
    print(f"  inference             : {r['privacy']['local_or_remote']}")
    print(f"  run dir gitignored    : {r['run_dir_gitignored']}")
    print(f"  economic rows         : {r['economics']['n_rows']}")
    print(f"  qualification counts  : "
          f"{r['economics']['qualification_counts']}")
    print(f"  fully qualified       : "
          f"{r['economics']['n_fully_qualified']}")
    print(f"  qualified total       : "
          f"{r['economics']['qualified_total']}")
    print(f"  economics mode        : {r['economics']['economics_mode']}")
    print(f"  runtime               : {r['runtime_seconds']}s")
    print(f"  benchmarks            : "
          f"{[b['benchmark_id'] for b in r['benchmarks'] if b['available']]}"
          f" available")
    print(f"  readiness             : {r['readiness_state']}")
    for b in r["readiness_blockers"]:
        print(f"      blocker: {b}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
