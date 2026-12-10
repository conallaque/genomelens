# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-894: a finding that shows a labeled estimate is classed and headed "Estimated (not in totals)", never "not quantified", and the monetization counter counts it as
estimated, not unpriced. Applies to every E-893 row (SLCO1B1, TPMT, UGT1A1) and to any other row that prints an estimate. SYNTHETIC: the public HG003 fixture payload
with three actionable PGx rows added to its excluded list; nothing reads a genome."""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest

from econ.qualification import monetization_state as ms
from econ.totals import projected_value as pv
from econ.totals import row_estimates as RE
from report import economic_opportunity as eo
from report.public_export import payload_from_json

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"
#: one genome carries one SLCO1B1 and one TPMT phenotype, so each set is a genome that could exist
SETS = (("TPMT Intermediate Metabolizer (IM) (thiopurines (azathioprine / 6-MP))", "SLCO1B1 Poor Function (simvastatin)", "UGT1A1 Poor Metabolizer (PM) (irinotecan)"),
        ("TPMT Poor Metabolizer (PM) (thiopurines (azathioprine / 6-MP))", "SLCO1B1 Decreased Function (simvastatin)"))
WHY = "actionable finding, person-level value not quantified: no usable economic evaluation by genotype"


def _payload(labels):
    with gzip.open(FX / "HG003.json.gz") as f:
        p = payload_from_json(json.load(f))
    mt = p.modeled_total
    mt["excluded"] = list(mt.get("excluded") or ()) + [{"label": lab, "reason": WHY, "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"} for lab in labels]
    reasons = dict((mt.get("assessment") or {}).get("reasons") or {})
    reasons["ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"] = list(reasons.get("ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR") or ()) + list(labels)
    mt["assessment"] = {**(mt.get("assessment") or {}), "reasons": reasons}
    rows = [{"gene": lab.split()[0], "finding": lab, "label": "", "drug": ""} for lab in labels]
    mt["row_estimates"] = RE.build(pgx_unresolved=[], wtp=118_891.36, rows=rows)
    er = {"findings_with_economics": [{"finding": lab, "gene": lab.split()[0], "category": "Pharmacogenomics", "outcome_value": 4, "not_valued_reason": WHY} for lab in labels]}
    p.projected_values = pv.projected_values(er, mt)
    return p, mt


@pytest.mark.parametrize("labels", SETS)
def test_every_e893_row_is_estimated_not_unquantified(labels):
    p, _mt = _payload(labels)
    items = {i["finding"]: i for i in eo.opportunity_items(p)["items"]}
    for lab in labels:
        assert items[lab]["cls"] == eo.ESTIMATED, (lab, items[lab]["cls"])
        assert items[lab]["shown"] and all(v.get("estimate") for v in items[lab]["shown"]), lab
        assert eo._value_cell(items[lab]) == "estimated, in no total"


@pytest.mark.parametrize("labels", SETS)
def test_no_row_printing_an_estimate_is_headed_or_counted_not_quantified(labels):
    p, _mt = _payload(labels)
    entries = {str(e.get("finding")): e for e in p.projected_values["entries"]}
    for i in eo.opportunity_items(p)["items"]:
        est = [v for v in (entries.get(str(i["finding"])) or {}).get("shown_values") or () if isinstance(v, dict) and v.get("estimate")]
        if i["cls"] in (eo.UNQUANTIFIED,):
            assert not est and not [v for v in i.get("shown") or () if v.get("estimate")], i["finding"]
    n = eo.opportunity_counts(eo.opportunity_items(p)["items"])
    assert n["Estimated, in no total"] >= len(labels)


@pytest.mark.parametrize("labels", SETS)
def test_the_monetization_counter_counts_them_as_estimated_not_unpriced(labels):
    _p, mt = _payload(labels)
    inv = ms.inventory(mt)
    states = {r["label"]: r["state"] for r in inv["rows"]}
    for lab in labels:
        assert states[lab] == ms.State.ESTIMATED_OUTSIDE_TOTAL.value, lab
    base = ms.inventory({**mt, "row_estimates": []})
    assert inv["n_estimated"] == len(labels) and inv["n_unpriced"] == base["n_unpriced"] - len(labels)
    assert ms.State.ESTIMATED_OUTSIDE_TOTAL in ms.VALUED_OUTSIDE_TOTAL and ms.State.ESTIMATED_OUTSIDE_TOTAL not in ms.UNPRICED


def test_a_row_with_no_estimate_stays_unquantified():
    p, mt = _payload(SETS[0])
    mt["excluded"].append({"label": "ZZZ9 Unmodeled Variant", "reason": WHY, "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR"})
    inv = ms.inventory(mt)
    assert {r["label"]: r["state"] for r in inv["rows"]}["ZZZ9 Unmodeled Variant"] == ms.State.ACTIONABLE_NO_ANCHOR.value
