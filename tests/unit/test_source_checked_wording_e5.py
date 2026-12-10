# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External review, 2026-11-24 (Lane E, P2): "certified" is not said of pathways the program's own authors reviewed.

The model-audit appendix's validation ledger printed "38 rows certified" and "a row certified as refused is as checked as one certified as
valued": the checks were made by the program's authors against primary sources, so "certified" suggested an outside body had certified them. The
ledger's own definition is "a disposition checked against a primary source and a named terminal state", which is what "source-checked" says,
and the page now adds who made the checks. (Words that mean something else stay: a board-certified genetic counselor, a CLIA/CAP-certified
laboratory, and "may a published comparison certify this number".) Fails on batch 1 (0f5603ad)."""
from __future__ import annotations

import json

from econ.adapters import registry as R
from econ.adapters.facts import facts_from_run
from econ.adapters.rows import Budget


def _ledger_entry():
    res = R.run_all(facts_from_run(modeled_total={}), budget=Budget(), log=lambda _m: None)
    return next(a for a in res["audits"] if a["adapter"] == "audit.validation_ledger")


def test_the_validation_ledger_says_source_checked_not_certified():
    entry = _ledger_entry()
    text = json.dumps(entry).lower()
    assert "certified" not in text, text[:400]
    labels = [f["label"] for f in entry["figures"]]
    assert "rows source-checked" in labels and "rows certified" not in labels
    assert "source-checked does not mean monetized" in entry["summary"]
    assert "not by an outside reviewer" in entry["summary"]


def test_the_count_is_still_the_ledgers_own():
    from econ.audit import validation_ledger as vl
    entry = _ledger_entry()
    figs = {f["label"]: f["value"] for f in entry["figures"]}
    assert figs["rows source-checked"] == vl.certified_rows() == vl.audit()["certified"]      # the internal key stays; only the words change
