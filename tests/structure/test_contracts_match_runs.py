# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Each typed contract (`core/contracts.py`, `risk/`, `pgx/`, `ancestry/`, `wellness/`, `econ/contracts.py`) matches
the shapes recorded from real runs (`validation/contract_shapes.json`, written by `tools/dev/contract_shapes.py`).

For every recorded run: every key the run produced is declared, the type of every key's value is one the contract
allows (a `float` allows an `int`, as type checkers do), and no dict carries keys a TypedDict cannot name. A key the
contract declares but no run produced is allowed: producers leave keys out on some paths. Nested dicts are checked
only at the top level. A value contracted after a public-genome block was recorded is skipped for that block (and
must be present in the synthetic block) until the block is recorded again.
"""
import importlib
import json
import types
import typing
from pathlib import Path

import numpy as np
import pytest

from tools.dev import contract_shapes

ROOT = Path(__file__).resolve().parents[2]
RUNS = json.loads((ROOT / "validation" / "contract_shapes.json").read_text(encoding="utf-8"))["runs"]
CASES = [(run, value) for run in sorted(RUNS) for value in sorted(contract_shapes.CONTRACTS)]


def _contract(path: str):
    module, name = path.rsplit(".", 1)
    return getattr(importlib.import_module(module), name)


def _allowed(annotation) -> set[str] | None:
    """The type names a value of this annotation may have; None for anything."""
    if annotation is typing.Any:
        return None
    if annotation is None or annotation is type(None):
        return {"NoneType"}
    origin = typing.get_origin(annotation)
    if origin in (typing.Union, types.UnionType):
        parts = [_allowed(a) for a in typing.get_args(annotation)]
        return None if any(p is None for p in parts) else set().union(*parts)
    if typing.is_typeddict(annotation):
        return {"dict"}
    base = origin or annotation
    return {"float": {"float", "int"}}.get(getattr(base, "__name__", ""), {getattr(base, "__name__", str(base))})


def _element_allowed(annotation) -> set[str] | None:
    """For list[X] / tuple[X, ...]: the type names its elements may have."""
    origin = typing.get_origin(annotation)
    if origin in (typing.Union, types.UnionType):
        parts = [_element_allowed(a) for a in typing.get_args(annotation)]
        return None if any(p is None for p in parts) else set().union(*parts)
    args = [a for a in typing.get_args(annotation) if a is not Ellipsis]
    if origin in (list, tuple) and args:
        parts = [_allowed(a) for a in args]
        return None if any(p is None for p in parts) else set().union(*parts)
    return None


def _check_keys(hints: dict, shape: dict) -> list[str]:
    problems = []
    if shape.get("other_keys"):
        problems.append(f"{shape['other_keys']} key(s) that are not field names (a TypedDict cannot name them)")
    for key, labels in shape.get("keys", {}).items():
        if key not in hints:
            problems.append(f"undeclared key {key!r} (seen as {labels})")
            continue
        allowed, inner = _allowed(hints[key]), _element_allowed(hints[key])
        for label in labels:
            outer, _, rest = label.partition("[")
            if allowed is not None and outer not in allowed:
                problems.append(f"{key!r}: seen {label}, declared {hints[key]}")
            elif rest and inner is not None and not set(rest.rstrip("]").split("|")) <= inner:
                problems.append(f"{key!r}: elements seen as {label}, declared {hints[key]}")
    return problems


@pytest.mark.parametrize("run,value", CASES, ids=[f"{r}-{v}" for r, v in CASES])
def test_contract_matches_recorded_shape(run, value):
    shape = RUNS[run]["shapes"].get(value)
    if shape is None and run != "synthetic":
        pytest.skip(f"{value} was contracted after the {run} block was recorded; rerun tools/dev/contract_shapes.py "
                    f"--write --genome PATH --label {run} on that public genome to check it")
    assert shape is not None, f"{value} has no recorded shape in the {run} run (rerun tools/dev/contract_shapes.py)"
    contract = _contract(contract_shapes.CONTRACTS[value])
    kinds = set(shape["kind"].split("|")) - {"none", "absent"}
    if not kinds:
        return                                            # the run never made the value: nothing to check
    if value == "snps_df":
        assert kinds == {"table"}, kinds
        for column, dtype in shape["columns"].items():
            assert column in contract, f"snps_df column {column!r} is not in SNPS_DF_COLUMNS"
            assert np.dtype(dtype).kind in contract[column][0], f"snps_df.{column}: dtype {dtype}"
        return
    hints = typing.get_type_hints(contract)
    if value == "tier1_results":
        assert kinds == {"list"} and set(shape.get("element_types", [])) <= {"dict"}, shape["kind"]
    else:
        assert kinds == {"dict"}, f"{value} was seen as {shape['kind']}"
    problems = _check_keys(hints, shape)
    assert not problems, f"{value} ({run} run) does not match {contract.__name__}:\n  " + "\n  ".join(problems)
