# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Render docs/pathways/EVIDENCE_LEDGER.md from data/evidence/pathway_evidence.json."""
import json, pathlib
ROOT = pathlib.Path(__file__).resolve().parent.parent
data = json.loads((ROOT / "data/evidence/pathway_evidence.json").read_text())
out = ["# Evidence ledger (rare-disease and pediatric pathways)", "",
       "Machine-readable source: `data/evidence/pathway_evidence.json`. Rendered by "
       "`scripts/render_pathway_evidence_ledger.py`; do not edit by hand.", "",
       data["note"], ""]
for s in data["sources"]:
    out.append(f"## {s['source_id']} — {s['citation']}")
    for k in ("title", "pmid", "doi", "url", "disease", "gene", "population",
              "sample_size", "study_design", "intervention", "comparator",
              "endpoint", "value", "units", "currency_year", "evidence_level",
              "model_parameter", "transformation", "limitations", "notes",
              "license_if_relevant", "verification"):
        v = s.get(k)
        if v not in ("", None):
            out.append(f"- **{k}**: {v}")
    out.append("")
import sys as _sys  # noqa: E402
_sys.path.insert(0, str(ROOT))
from core import release_notice as _rn  # noqa: E402
(ROOT / "docs/pathways/EVIDENCE_LEDGER.md").write_text(_rn.apply("docs/pathways/EVIDENCE_LEDGER.md", "\n".join(out)))
