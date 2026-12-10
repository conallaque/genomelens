# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The external-analyst proposal ledger (benchmark pass, 2026-09-28): stable keys,
blind items, the schema gate on ingested files, deterministic classes, immutability of
the analyzed run. Synthetic run directories only; PubMed is stubbed."""
import json
import os

import pytest

from tools import proposal_ledger as L
from interpret import proposals as P


def _run(tmp_path):
    d = tmp_path / "run" / "individuals" / "huTEST01"
    d.mkdir(parents=True)
    (d / "economics-payload.json").write_text(json.dumps({"modeled_total": {
        "decisions": [{"decision": "carrier_lynch", "label": "Lynch syndrome carrier identified",
                       "genes": ["MLH1"], "nmb": 40160.1}],
        "no_change_in_care": [{"gene": "COMT", "reason": "no CPIC guideline"}],
        "excluded": [{"label": "CYP2C19 — top-drug actionable (amitriptyline)", "genes": [],
                      "method": "ZERO_DECISION_DELTA", "reason": "Valued at zero: CPIC"}]}}))
    (d / "tier1_results.json").write_text(json.dumps({"variants": [
        {"gene": "MLH1", "variant_name": "c.1A>G", "rsid": "rs1", "category": "Cancer Risk",
         "significance": "high", "risk_copies": 1},
        {"gene": "NAT2", "variant_name": "slow", "rsid": "rs2", "category": "Detoxification",
         "significance": "high", "risk_copies": 2},
        {"gene": "MTHFR", "variant_name": "C677T", "rsid": "rs3", "category": "Methylation & Folate",
         "significance": "moderate", "risk_copies": 1},          # moderate, lifestyle: not shown
        {"gene": "CYP2C19", "variant_name": "*2", "rsid": "rs4", "category": "Drug Metabolism/Pharmacogenomics",
         "significance": "moderate", "risk_copies": 0}]}))       # no risk allele: not shown
    return str(tmp_path / "run")


def test_keys_are_stable_and_items_are_blind(tmp_path):
    run = _run(tmp_path)
    items, by = L.cohort_items(run)
    items2, _ = L.cohort_items(run)
    assert set(items) == set(items2)
    kinds = {v["kind"].split(" (")[0] for v in items.values()}
    assert kinds == {"economic-record finding", "candidate variant"}
    labels = " ".join(v["label"] for v in items.values())
    assert "MTHFR" not in labels and "*2" not in labels           # the declared inclusion rule
    out = tmp_path / "ai"
    L.write_batches(items, str(out), 2)
    blob = "".join(open(p).read() for p in sorted(out.glob("items_*.json")))
    for secret in ("huTEST01", "40160", "NO_CHANGE", "PRICED", "nmb", "state"):
        assert secret not in blob


def test_a_candidate_takes_the_state_of_the_economic_unit_that_names_its_gene(tmp_path):
    items, by = L.cohort_items(_run(tmp_path))
    st = {u["label"].split(" ")[0]: u["state"] for u in by["huTEST01"] if u["kind"] == "candidate"}
    assert st["MLH1"] == P.PRICED                    # covered by the priced Lynch unit
    assert st["NAT2"] == P.NOT_SURFACED              # the economic record never listed it


def _answer(ids, **over):
    out = []
    for k in ids:
        o = {f: "" for f in P.FIELDS}
        o.update(id=k, clinical_relevance="moderate", confidence="medium", economic_model_exists="unknown",
                 evidence_leads=["CPIC guideline"], missing_evidence=[], missing_context=[], gap_types=["cost"],
                 candidate_decision="a decision", proposed_economic_pathway="finding -> decision -> outcome",
                 rationale="r")
        o.update(over.get(k, {}))
        out.append(o)
    return out


def test_ingestion_gate_and_classes(tmp_path, monkeypatch):
    run = _run(tmp_path)
    items, by = L.cohort_items(run)
    out = tmp_path / "ai"
    L.write_batches(items, str(out), 1)
    ids = [x["id"] for x in json.load(open(out / "items_batch_01.json"))]
    bad = next(k for k in ids if items[k]["label"].startswith("NAT2"))
    arr = _answer(ids, **{bad: {"rationale": "saves $1,200 per patient"}})
    (out / "proposals_batch_01.json").write_text(json.dumps(arr))
    props, problems, missing = L.load_proposals(str(out), "proposals_batch_*.json")
    assert not missing and any("states a value" in p for p in problems)
    monkeypatch.setattr(L, "verify_pmids", lambda *a, **k: {})
    rows = L.build_ledger(by, items, props, {})
    cls = {r["finding"].split(" ")[0]: r["class"] for r in rows if r["kind"] == "candidate"}
    assert cls["MLH1"] == "A"                        # the deterministic route prices it too
    assert cls["NAT2"] == "D"                        # rejected at the schema gate: it stated a value
    assert all(r["class"] not in ("C", "F") for r in rows)          # nothing is promoted


def test_an_unanswered_item_is_recorded_not_invented(tmp_path):
    run = _run(tmp_path)
    items, by = L.cohort_items(run)
    out = tmp_path / "ai"
    L.write_batches(items, str(out), 1)
    ids = [x["id"] for x in json.load(open(out / "items_batch_01.json"))]
    (out / "proposals_batch_01.json").write_text(json.dumps(_answer(ids[:-1])))
    props, problems, missing = L.load_proposals(str(out), "proposals_batch_*.json")
    assert missing == [ids[-1]]
    rows = L.build_ledger(by, items, props, {})
    r = next(r for r in rows if r["key"] == ids[-1])
    assert r["ai_decision"] == "" and r["class"] in ("B", "G")


def test_the_analysed_run_is_never_modified(tmp_path):
    run = _run(tmp_path)
    before = L.run_digest(run)
    items, by = L.cohort_items(run)
    L.write_batches(items, str(tmp_path / "ai"), 2)
    assert L.run_digest(run) == before


def test_pmid_extraction_and_reproducibility_measure():
    a = {"K1": {"evidence_leads": ["CPIC 2022 (PMID 35034351)", "PMID: 27997040"], "clinical_relevance": "high",
                "candidate_decision": "x", "proposed_economic_pathway": "p", "economic_model_exists": "yes",
                "gap_types": ["cost"]}}
    assert L.pmids_of(a["K1"]) == ["27997040", "35034351"]
    b = {"K1": dict(a["K1"], clinical_relevance="moderate")}
    r = L.reproducibility(a, b, {}, {})
    assert r["items_compared"] == 1 and r["field_agreement"]["clinical_relevance"] == 0.0
    assert r["field_agreement"]["proposes_a_pathway"] == 1.0
