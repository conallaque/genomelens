# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""R3 (Dean et al., Genet Med 2023;25:100945, PMID 37515473): NCCN finds the evidence insufficient to recommend risk-reducing surgery for CHEK2 or ATM on the gene result alone.

Three things are pinned: the finding text says so (and only for CHEK2 and ATM, never for BRCA1, where surgery is recommended); no economics path prices surgery for either gene;
and the legacy CHEK2 I157T row of `econ/totals/health_economics.py` (a curated $15,000 and 0.30 QALY for a "risk-aware screening schedule") never reaches a booked value, because the
engine's own no-change-in-care reading of that genotype wins. SYNTHETIC rows only; no genome is read."""
from __future__ import annotations

import contextlib
import dataclasses
import io
import json
import re

import pandas as pd
import pytest

import econ.totals.health_economics as he
import econ.voi.value_of_information as voi
from econ.totals import modeled_total as mt
from report.counseling import evaluate_counseling_triggers
from report.payload import build_report_payload
from risk.carrier import analyze_carriers
from risk.clinical_variants import _classify
from tests.unit.test_audit_regressions_round7 import _cv

SURGERY = re.compile(r"mastectom|oophorectom|salpingo|\bRRSO\b|\bRRM\b|\bBRRM\b|\bCRRM\b", re.I)


def _trigger(rsid: str, gene: str, name: str, stars: int = 2) -> dict | None:
    """The trigger a ClinVar-screen P/LP finding in `gene` raises (RC7 D-A-300: cancer-genetics referrals come from the screen only)."""
    from report.counseling import with_screen_triggers
    f = {"gene": gene, "chrom": "1", "pos": 1, "ref": "A", "alt": "G", "zygosity": "heterozygous", "stars": stars,
         "interpretation": f"{gene} {name}: pathogenic.", "condition": "hereditary cancer"}
    out = with_screen_triggers(evaluate_counseling_triggers([], "E3/E3", {}, {}, {}, {}), {"buckets": {"dominant_risk": [f]}}, None)
    return next((t for t in out["triggers"] if gene in t["trigger"]), None)


@pytest.mark.parametrize("rsid,gene,name", [("rs17879961", "CHEK2", "I157T"), ("rs1801516", "ATM", "D1853N")])
def test_the_chek2_and_atm_finding_text_says_nccn_finds_no_evidence_for_surgery_on_the_gene_alone(rsid, gene, name):
    t = _trigger(rsid, gene, name)
    assert t is not None
    assert "insufficient to recommend risk-reducing mastectomy" in t["reason"] and "care follows family history" in t["reason"] and "PMID 37515473" in t["reason"]


def test_the_brca1_trigger_in_the_same_block_does_not_say_it():
    t = _trigger("rs1799966", "BRCA1", "S1613G")
    assert t is not None and "insufficient" not in t["reason"]


@pytest.fixture(scope="module")
def run():
    rows = [_cv("CHEK2"), _cv("ATM")]
    cvr = _classify(rows, 1000, "female")
    person = {"sex": "female", "age": 45}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr, person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs", n_mc=40, seed=1, person=person)
        pers = he.analyze_personal_economics(econ, clinical_variants_result=cvr)
        p = build_report_payload(econ, r, pers, {}, metadata={"is_synthetic": True, "input_label": "CHEK2-ATM"})
    return econ, r, p


def _strings(obj):
    if isinstance(obj, str):
        yield obj
    elif isinstance(obj, dict):
        for v in obj.values():
            yield from _strings(v)
    elif isinstance(obj, list | tuple | set):
        for v in obj:
            yield from _strings(v)


def test_no_economics_path_prices_surgery_for_chek2_or_atm(run):
    econ, r, p = run
    for obj in (econ, r, dataclasses.asdict(p)):
        for s in _strings(json.loads(json.dumps(obj, default=str))):
            if re.search(r"CHEK2|\bATM\b", s) and SURGERY.search(s):
                raise AssertionError(f"a string names CHEK2 or ATM beside surgery: {s[:160]}")
    assert not any(g in mt.GENE_DECISIONS for g in ("CHEK2", "ATM"))         # no decision model keyed to either gene
    # the decision models that do price surgery (PALB2 surveillance) are keyed to their own genes
    from econ.pathways.cancer import palb2_surveillance as p2
    assert "CHEK2" not in vars(p2) and "ATM" not in vars(p2)


def test_the_legacy_chek2_i157t_row_books_nothing_and_the_no_change_reading_wins():
    """Audit, 2026-11-28: `CARRIER_ECONOMICS` still carries a curated $15,000 and 0.30 QALY for 'CHEK2 I157T carrier: Risk-aware screening schedule'
    (and $80,000 and 1.20 for the homozygote), beside `NO_CHANGE_IN_CARE['CHEK2']` (ACMG 2023: not at a level of actionability above population screening).
    Run through the engine, the curated figures are carried as display values only: nothing is booked, and the reason is the no-change reading."""
    assert "CHEK2" in mt.NO_CHANGE_IN_CARE and "PMID 37490054" in mt.NO_CHANGE_IN_CARE["CHEK2"][1]
    legacy = he.CARRIER_ECONOMICS["Hereditary Breast/Colon/Prostate/Kidney Cancer Susceptibility"]
    assert legacy["outcome_carrier"] == 15_000 and legacy["qaly_carrier"] == 0.30 and legacy["outcome_affected"] == 80_000
    for gt, curated in (("GA", 15_000), ("GG", 80_000)):
        with contextlib.redirect_stdout(io.StringIO()):
            cr = analyze_carriers(pd.DataFrame.from_dict({"rs17879961": {"genotype": gt}}, orient="index"))
            out = he.analyze_health_economics({}, None, carrier_result=cr)
        [rec] = [x for x in out["findings_with_economics"] if "CHEK2" in str(x.get("finding"))]
        assert rec.get("outcome_value") in (None, 0) and rec.get("qaly_gain") in (None, 0), (gt, rec.get("outcome_value"))
        assert rec["curated_outcome_value"] == curated and rec.get("not_valued_reason"), gt
        assert not SURGERY.search(json.dumps(rec, default=str))
