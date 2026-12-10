# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Observed shapes of the shared stage values that have a typed contract, so the contracts can be checked.

Layer: outside the product (developer tooling). Runs the program in this process (the same wrapping as
`tools/dev/connections_trace.py`) and, after every stage, records the shape of each value in `CONTRACTS`: for a dict
its keys and the type names of their values, for a list of rows the rows' keys, for a table its columns and dtypes.
Only field names and type names are recorded, never values; a key that does not look like a field name (an rsID, a
gene symbol) is counted, not named.

The record is `validation/contract_shapes.json`, one block per run. `synthetic` is the CI genome
(`data/test_genome.txt`, `--no-ai`) and is checked by an opt-in test; other blocks come from a public genome run with
`--genome PATH --label NAME` (its outputs are written to a temporary folder and deleted). `tests/structure/
test_contracts_match_runs.py` checks every contract against every recorded block.

    python -m tools.dev.contract_shapes                                   print the synthetic shapes
    python -m tools.dev.contract_shapes --write                           record the synthetic block
    python -m tools.dev.contract_shapes --write --genome VCF --label hg002_giab_vcf   record a public-genome block
    python -m tools.dev.contract_shapes --check                           exit 1 if the synthetic block is stale
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.dev.connections_trace import GENOME, run_wrapped  # noqa: E402

RECORD = ROOT / "validation" / "contract_shapes.json"

# value passed between stages -> its contract (`package.contracts.Name`); the snps_df table's contract is a column list.
CONTRACTS = {
    "qc_result": "core.contracts.QcResult",
    "tier1_results": "core.contracts.Tier1Row",
    "snps_df": "core.contracts.SNPS_DF_COLUMNS",
    "carrier_result": "risk.contracts.CarrierResult",
    "clinical_variants_result": "risk.contracts.ClinicalVariantsResult",
    "prs_result": "risk.contracts.PrsResult",
    "family_planning_result": "risk.contracts.FamilyPlanningResult",
    "phewas_result": "risk.contracts.PhewasResult",
    "pgx_result": "pgx.contracts.PgxResult",
    "hla_result": "pgx.contracts.HlaResult",
    "interactions_result": "pgx.contracts.InteractionsResult",
    "mt_result": "ancestry.contracts.MtResult",
    "y_result": "ancestry.contracts.YResult",
    "ancestry_result": "ancestry.contracts.AncestryResult",
    "bloodwork_result": "wellness.contracts.BloodworkResult",
    "neurochemistry_result": "wellness.contracts.NeurochemistryResult",
    "immunogenetics_result": "wellness.contracts.ImmunogeneticsResult",
    "economics_result": "econ.contracts.EconomicsResult",
    "voi_result": "econ.contracts.VoiResult",
    "personal_econ": "econ.contracts.PersonalEconomics",
    "research_econ_result": "econ.contracts.ResearchEconomicsResult",
}
FIELD = re.compile(r"^[a-z_][a-z0-9_]*$")
IDENTIFIER = re.compile(r"^rs\d+$")


def type_label(x) -> str:
    """`str`, `float`, `NoneType`, `dict`, or `list[dict|str]` (a list with the type names of its elements)."""
    if isinstance(x, (list, tuple)):
        inner = sorted({type(e).__name__ for e in x})
        return f"{type(x).__name__}[{'|'.join(inner)}]" if inner else type(x).__name__
    return type(x).__name__


def shape(value) -> dict:
    import pandas as pd
    if value is None:
        return {"kind": "none"}
    if isinstance(value, pd.DataFrame):
        return {"kind": "table", "columns": {str(c): str(t) for c, t in value.dtypes.items()},
                "index": str(value.index.name)}
    if isinstance(value, dict):
        return {"kind": "dict", **_keys(value)}
    if isinstance(value, (list, tuple)):
        rows = [e for e in value if isinstance(e, dict)]
        merged: dict = {}
        for r in rows:
            _merge(merged, _keys(r))
        return {"kind": "list", "element_types": sorted({type(e).__name__ for e in value}), **merged}
    return {"kind": type(value).__name__}


def _keys(d: dict) -> dict:
    keys, other = {}, 0
    for k, v in d.items():
        if isinstance(k, str) and FIELD.match(k) and not IDENTIFIER.match(k):
            keys[k] = [type_label(v)]
        else:
            other += 1
    return {"keys": keys, "other_keys": other} if other else {"keys": keys}


def _merge(into: dict, new: dict) -> dict:
    """Union of two shapes: keys and their type names, the largest count of unnamed keys."""
    for k, v in new.items():
        if k == "keys":
            dest = into.setdefault("keys", {})
            for key, types in v.items():
                dest[key] = sorted(set(dest.get(key, [])) | set(types))
        elif k == "columns":
            into.setdefault("columns", {}).update(v)
        elif k == "other_keys":
            into["other_keys"] = max(into.get("other_keys", 0), v)
        elif k == "element_types":
            into["element_types"] = sorted(set(into.get("element_types", [])) | set(v))
        elif k == "kind":
            kinds = set(into.get("kind", "").split("|")) - {""} | {v}
            kinds.discard("none") if len(kinds) > 1 else None
            into["kind"] = "|".join(sorted(kinds))
        else:
            into[k] = v
    return into


def observe(argv: list[str]) -> dict:
    """The union, over every stage of one run, of each contracted value's shape."""
    seen: dict[str, dict] = {}

    def wrap_stage(k, stage):
        def run(ctx):
            code = stage(ctx)
            for name in CONTRACTS:
                if name in vars(ctx):
                    _merge(seen.setdefault(name, {}), shape(vars(ctx)[name]))
            return code
        return run

    run_wrapped(argv, wrap_stage)
    return {name: seen.get(name, {"kind": "absent"}) for name in sorted(CONTRACTS)}


def _json(data: dict) -> str:
    return json.dumps(data, indent=1, sort_keys=True) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--genome", help="a public genome to observe instead of the synthetic one (outputs deleted)")
    ap.add_argument("--label", help="the record block for --genome")
    args = ap.parse_args(argv)
    if bool(args.genome) != bool(args.label):
        ap.error("--genome and --label go together")
    os.chdir(ROOT)
    label = args.label or "synthetic"
    run_argv = [args.genome or GENOME, "--no-ai"]
    shapes = observe(run_argv)
    record = json.loads(RECORD.read_text(encoding="utf-8")) if RECORD.exists() else {
        "_what_this_is": "Generated by `python -m tools.dev.contract_shapes`: field names and type names of the "
                         "contracted stage values, per run. No values are recorded. Do not edit by hand.",
        "runs": {}}
    block = {"run": " ".join([Path(run_argv[0]).name, *run_argv[1:]]), "shapes": shapes}
    if args.check:
        fresh = record["runs"].get(label) == block
        print("fresh" if fresh else f"stale: rerun with --write and review the diff ({label})")
        return 0 if fresh else 1
    if args.write:
        record["runs"][label] = block
        RECORD.write_text(_json(record), encoding="utf-8")
        print(f"recorded the {label} block in {RECORD.relative_to(ROOT)}")
        return 0
    print(_json(block))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
