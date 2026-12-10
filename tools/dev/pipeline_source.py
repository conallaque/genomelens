# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pipeline's source, in run order, for tests that check the pipeline's text or syntax tree.

Layer: outside the product (developer tooling). Before restructure Phase 3b the whole run lived in `pipeline.py`, and
many tests read that file. The run is now the `pipeline/` package; these helpers give those tests the same code in the
same order: shared code (`common.py`), `RunContext`, each stage module in run order, then `run_pipeline`.
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def run_files() -> list[Path]:
    import pipeline
    stages = [Path(sys.modules[s.__module__].__file__) for s in pipeline._STAGES]
    pkg = ROOT / "pipeline"
    return [pkg / "common.py", pkg / "context.py", *stages, pkg / "__init__.py"]


def run_source() -> str:
    return "".join(p.read_text(encoding="utf-8") for p in run_files())
