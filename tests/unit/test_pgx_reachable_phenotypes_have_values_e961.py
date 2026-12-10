# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every PGx phenotype a gene can emit ends in a booked value, a registered calculated value or a typed reason; none reads "No calculated value is registered" unannounced (ledger E-961, 2026-12-07). SYNTHETIC.

THE DEFECT (E-960). A UGT1A1 call that moved from Indeterminate (the *80 tag) to Intermediate Metabolizer lost the figure it had carried ("Estimated: expected cost averted is $0.00, the DPWG
irinotecan guidance for *1/*28") and read "not valued ... No calculated value is registered", against the project's estimate-don't-refuse rule. The fix registers the sourced zero on the row.

THE SCAN. For every gene the economics prices and every phenotype label the gene's bins can emit, the whole chain runs on a summary holding that one call (the pipeline's own projection, the economics, the
value-of-information step, the page's "calculated beside" lookup). A row must be booked in the modeled total, counted in another row on purpose, or carry a calculated value beside it. The scan is STRICT (E-893): the ten gaps it first found (CYP2C9, VKORC1, SLCO1B1, TPMT, UGT1A1 PM) each now carry a labeled estimate, so no reachable phenotype is left without a value.
"""
from __future__ import annotations

import pandas as pd
import pytest

import pgx.core as pc
from econ.totals import health_economics as he
from econ.voi.value_of_information import analyze_value_of_information
from pipeline.stages import wellness
from report.calculated_total import CalculatedBeside


@pytest.fixture(scope="module")
def scan() -> dict:
    base = wellness._pgx_summary(pc.analyze_pgx(pd.DataFrame.from_dict({"rs4244285": {"genotype": "AA"}}, orient="index")))     # one priced call, so the modeled total is built
    out: dict[tuple[str, str], dict] = {}
    for gene in sorted(he.PGX_ECONOMICS):
        for label in [b[1] for b in (pc.GENES.get(gene) or {}).get("phenotype_bins", [])]:
            summary = dict(base)
            summary[gene] = {"phenotype": label, "phenotype_code": "X", "confidence": "moderate", "indeterminate": False, "activity_score": None}
            econ = he.analyze_health_economics({"pgx_summary": summary}, None)
            voi = analyze_value_of_information(economics_result=econ, n_mc=20, seed=0)
            mt = voi.get("modeled_total") or {}
            beside = CalculatedBeside(econ, mt)
            valued = {str(e.get("label")) for e in mt.get("entries") or []}
            excluded = {str(e.get("label")): e.get("method") for e in mt.get("excluded") or []}
            for r in econ.get("findings_with_economics") or []:
                if str(r.get("gene")) != gene:
                    continue
                f = str(r["finding"])
                out[(gene, label)] = {"finding": f, "booked": f in valued, "elsewhere": excluded.get(f) == "COUNTED_ELSEWHERE", "shown": beside.has_value(f), "method": excluded.get(f)}
    return out


def test_the_scan_is_not_vacuous(scan):
    assert len(scan) >= 20 and {g for g, _ in scan} >= {"UGT1A1", "CYP2C19", "DPYD", "TPMT", "CYP3A5"}


def test_a_ugt1a1_intermediate_metabolizer_carries_its_calculated_value(scan):
    row = scan[("UGT1A1", "Intermediate Metabolizer (IM)")]
    assert row["shown"] and row["method"] == "ZERO_DECISION_DELTA", row


def test_no_reachable_phenotype_reads_no_calculated_value_unannounced(scan):
    gaps = {k for k, v in scan.items() if not (v["booked"] or v["elsewhere"] or v["shown"])}
    assert not gaps, f"a reachable phenotype has no value and no labeled estimate (E-893 made this strict): {sorted(gaps)}"


def test_the_registered_zero_says_its_basis_and_labels_an_estimated_pair():
    row = he._pgx_findings({"UGT1A1": {"phenotype": "Intermediate Metabolizer (IM)", "phenotype_code": "IM", "confidence": "moderate", "phenotype_estimated": True,
                                       "estimated_pair": "*1/*28", "estimated_pair_share": 0.92}})[0]
    sv = row["shown_values"][0]
    assert sv["label"] == "Estimated" and "$0.00" in sv["text"] and "92% likely" in sv["text"] and "*1/*28" in sv["text"] and "DPWG" in sv["basis"] and "changes no dose" in sv["basis"]
    observed = he._pgx_findings({"UGT1A1": {"phenotype": "Intermediate Metabolizer (IM)", "phenotype_code": "IM", "confidence": "moderate"}})[0]["shown_values"][0]
    assert observed["label"] == "Calculated from published data" and "estimate" not in observed["basis"]


def test_the_pipeline_summary_carries_the_pair_estimate_only_for_an_estimated_call():
    r = {"phenotype": "Intermediate Metabolizer (IM)", "phenotype_estimated": True, "diplotype_estimated": True, "estimated_pair": {"pair": "*1/*28", "share": 0.92}}
    assert wellness._pair_estimate(r) == {"phenotype_estimated": True, "estimated_pair": "*1/*28", "estimated_pair_share": 0.92, "estimate_line": None}
    assert wellness._pair_estimate({"phenotype": "Normal Metabolizer"}) == {}
