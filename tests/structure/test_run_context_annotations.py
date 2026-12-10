# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`RunContext` names exactly the values the pipeline stages save (`validation/connections.json`), and its annotations
create no attributes (a value exists only once a stage saved it).

After a stage saves a new value or stops saving one, add or remove its annotation in `pipeline/context.py`.
"""
import argparse
import json
from pathlib import Path

from pipeline.context import RunContext

ROOT = Path(__file__).resolve().parents[2]


def test_annotations_name_the_saved_values():
    saved = set(json.loads((ROOT / "validation" / "connections.json").read_text(encoding="utf-8"))["values"])
    annotated = set(RunContext.__annotations__) - {"args"}
    assert annotated - saved == set(), f"annotated but never saved: {sorted(annotated - saved)}"
    assert saved - annotated == set(), f"saved but not annotated: {sorted(saved - annotated)}"


def test_annotations_create_no_attributes():
    ctx = RunContext(argparse.Namespace())
    assert set(vars(ctx)) == {"args"}
    assert "qc_result" not in ctx and not hasattr(ctx, "qc_result")
