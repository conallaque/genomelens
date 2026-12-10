# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No orphan numeric model input: every Alport parameter traces to the ledger."""
from __future__ import annotations

import json
import pathlib
import re

from econ import alport_pathway as ap

ROOT = pathlib.Path(__file__).resolve().parent.parent.parent
LEDGER = json.loads((ROOT / "data/evidence/pathway_evidence.json").read_text())["sources"]
REQUIRED = ("source_id", "citation", "title", "evidence_level", "verification",
            "model_parameter")


def test_every_entry_has_the_required_fields():
    for s in LEDGER:
        for k in REQUIRED:
            assert k in s and s[k] not in (None,), (s.get("source_id"), k)


def test_source_ids_are_unique():
    ids = [s["source_id"] for s in LEDGER]
    assert len(ids) == len(set(ids))


def test_every_pmid_is_well_formed_and_not_a_known_wrong_one():
    for s in LEDGER:
        if s["pmid"]:
            assert re.fullmatch(r"\d{7,8}", s["pmid"]), s["source_id"]
    # 22291572 is a wetlands paper, not Wyld 2012 (corrected to 22984353)
    assert "22291572" not in {s["pmid"] for s in LEDGER}


def test_unverified_claims_are_recorded_as_not_used():
    nf = [s for s in LEDGER if s["source_id"].startswith("NOT_FOUND")]
    assert nf and all(s["evidence_level"] == "not used" for s in nf)


def _ledger_text():
    return json.dumps(LEDGER)


def test_every_alport_parameter_traces_to_a_ledger_entry():
    text = _ledger_text()
    for p in ap.PARAMS.values():
        if p.source in ("assumed", "engine default", "omitted"):
            # declared assumptions and declared omissions carry no citation
            assert p.level in (ap.D, ap.C, ap.E), p.name
            continue
        pm = re.findall(r"PMID (\d+)", p.source)
        if pm:
            assert any(x in text for x in pm), (p.name, p.source)
        else:
            key = p.source.split(",")[0].split(" ")[0]    # e.g. USRDS / CMS / Zeng
            assert key.lower() in text.lower(), (p.name, p.source)


def test_the_assumed_parameters_are_labelled_assumptions():
    for name in ("weibull_shape", "share_transplanted", "hazard_ratio_base"):
        assert ap.PARAMS[name].level == ap.D


def test_the_rendered_ledger_is_current():
    import subprocess, sys
    before = (ROOT / "docs/pathways/EVIDENCE_LEDGER.md").read_text()
    subprocess.run([sys.executable, "scripts/render_pathway_evidence_ledger.py"],
                   cwd=ROOT, check=True)
    assert (ROOT / "docs/pathways/EVIDENCE_LEDGER.md").read_text() == before
