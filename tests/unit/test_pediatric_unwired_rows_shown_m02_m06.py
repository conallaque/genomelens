# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9 M-02 / M-04 / M-06: the 21 pediatric registry rows the engine computed and does not wire carry outputs that were shown nowhere. They are shown,
labeled Estimated, in no total; and the reproductive arm excludes them by status, not by a spelling that happened not to match."""
import json

import pytest

from core import provenance_labels as pl
from econ.pathways.reproductive import reproductive_risk_costs as rc
from econ.totals import row_estimates as re_

REG = json.loads(re_._PED_REGISTRY.read_text(encoding="utf-8"))["conditions"]
UNWIRED = [c for c in REG if (c.get("calculation") or {}).get("status") == "modelled_not_wired"]


def test_there_are_twenty_one_unwired_rows_and_each_has_computed_outputs():
    assert len(UNWIRED) == 21 and len(re_._unwired_pediatric_rows()) == 21


@pytest.mark.parametrize("c", UNWIRED, ids=[c["id"] for c in UNWIRED])
def test_each_unwired_row_is_shown_labeled_when_its_gene_is_named(c):
    gene = sorted({t for g in c["genes"] for t in re_._GENE_TOKEN.findall(str(g))})[0]
    est = re_.pediatric_unwired_estimates(f"{gene} PATHOGENIC")
    mine = [e for e in est if e["kind"] == f"ped_unwired:{c['id']}"]
    assert mine and mine[0]["label"] == pl.ESTIMATED and mine[0]["value_usd"] == round(float(c["calculation"]["outputs"]["net_monetary_benefit"]), 2)
    assert "Not in any total" in mine[0]["basis"] and "modelled_not_wired" in mine[0]["basis"]
    shown = re_.shown_for({"finding": f"{gene} pathogenic", "gene": gene}, est)
    assert any(v["estimate"] == f"ped_unwired:{c['id']}" for v in shown)


def test_a_genome_naming_none_of_their_genes_gets_none():
    assert re_.pediatric_unwired_estimates("CFTR CARRIER BRCA2") == []


def test_the_reproductive_arm_excludes_the_unwired_rows_by_status_not_by_spelling():
    assert frozenset({"modeled"}) == rc.REPRODUCTIVE_REGISTRY_STATUSES
    rc._registry_rows.cache_clear()
    wired_ids = {v[0] for v in rc._registry_rows().values()}
    assert not wired_ids & {c["id"] for c in UNWIRED}
    # the old filter matched by spelling; it and the status set agree today, and only the set says what is meant
    assert all(str(c["calculation"]["status"]).startswith("modeled") == (c["calculation"]["status"] in rc.REPRODUCTIVE_REGISTRY_STATUSES) for c in REG)


def test_the_hba_reading_reaches_the_alpha_thalassemia_row_and_the_page_m03():
    """RC9 M-03: the HBA reader's copy number was on the page beside "no model" while the registry computes a value for alpha-thalassemia (ped030). The
    hard-gene entry carries that value, labeled Estimated, with the reader's own words about this genome's copies in front of it; the read-scan page
    prints it. A gene the registry has no row for (PMS2) gets none."""
    from econ.pathways import read_scan_value as rsv
    from report.pages.read_scans import _values
    hard = {"genes": [{"key": "HBA", "gene": "HBA2/HBA1", "findings": ["3 copies of the alpha-globin gene unit"],
                       "total_cn": 3, "reading": "3 copies of the alpha-globin gene unit (1 HBA2-like, 2 HBA1-like at the sites read)", "estimates": [],
                       "model_pointer": "a pointer"},
                      {"key": "PMS2", "gene": "PMS2", "findings": ["PMS2 1 copy"], "reading": "", "estimates": []}]}
    ents = rsv._hard_gene_entries(hard)
    hba = next(e for e in ents if e["gene"] == "HBA2/HBA1")
    (sv,) = hba["shown_values"]
    assert sv["label"] == pl.ESTIMATED and sv["estimate"] == "ped_unwired:ped030" and sv["value_usd"] == 535.01 and sv["qaly"] == 0.0045 and sv["payer_cost"] == 4808.33
    assert sv["text"].startswith("This genome reads 3 copies of the alpha-globin gene unit") and "not yet entered" in sv["text"]
    # it agrees with the reproductive alpha-globin record (three copies: a silent carrier whose child's risk depends on the partner), and does not read
    # as the person's own condition
    assert "depends on the partner" in sv["text"] and "alpha-globin record" in sv["text"]
    from econ.pathways.reproductive.alpha_globin import alpha_globin_reproductive
    rec = alpha_globin_reproductive(3, "East Asian")
    assert rec["state"] == "single_gene_deletion_carrier" and "silent in the person" in rec["statement"] and "partner" in rec["statement"]
    assert "shown_values" not in next(e for e in ents if e["gene"] == "PMS2")
    html = _values({"entries": ents}, "hard_genes")
    assert "This genome reads 3 copies of the alpha-globin gene unit" in html and 'data-prov="estimated"' in html
