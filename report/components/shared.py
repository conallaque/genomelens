# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Imports the report sections share (moved verbatim from the top of `report/renderers.py`).

Layer: L3 presentation. The category order, APOE text and report version come from `core` (they used to come
through `analyze`, restructure Phase 6). Each section module imports from here, by name, exactly what it uses.
"""

# ruff: noqa: F401  (the section modules import these names from here)
from __future__ import annotations

from core.text_format import ordinal
import datetime
import math
import re
from pathlib import Path

from core.categories import CATEGORY_ORDER, build_category_map
from core.tier1 import APOE_INFO
from core.version import REPORT_VERSION
from core import build_stamp

try:
    from core.references import level_class
except ImportError:  # references module optional
    def level_class(_) -> str:
        return ""

try:
    from risk.roh import render_ideogram_svg
except ImportError:
    render_ideogram_svg = None  # type: ignore[assignment]

try:
    from ancestry.local import render_chromosome_painting_svg
except ImportError:
    render_chromosome_painting_svg = None  # type: ignore[assignment]


# Dosage helpers live in `report/dosage.py`, which imports nothing, so every report module can share them
# (they were kept out of the renderer when it still imported `analyze`, which imports `report.counseling`).
from report.dosage import (carries_risk_copies, dosage_sort_key,
                           unresolved_dosage_count)


#: report/econ_anchor.ILLUSTRATIVE, bound at module level for every builder
from report.econ_anchor import ILLUSTRATIVE as _ILLUSTRATIVE_ATTR  # noqa: E402
from report.gene_detection_html import build_gene_detection_html  # noqa: E402
from report.urologic_detection_html import build_urologic_detection_html  # noqa: E402


# One predicate for every claim that restates a canonical result; see
# econ.qualified_surface.claim_qualified.
from econ.qualification.qualified_surface import (  # noqa: E402,F401
    POOLED_NMB_ID, VOI_ID, claim_qualified)
