# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""P1.1b (2026-11-30): the seven curated rows whose rsID or letters did not fit dbSNP, re-curated from primary sources or retired (decided under the project's standing delegation; ledger E-190).

Re-keyed: SLC26A4 rs111033195 (a MYO7A site) to rs111033313, c.919-2A>G; ABCC9 rs3781638 (an MTNR1B site) to rs11046205, flagged uncertain. Letters corrected: SLC6A2 rs36017 to the site's C/G, flagged
uncertain (two studies disagree). Retired: HJV rs2235335, ARSE rs2280073 and PRDM16 rs1448817 (no source ties a variant and allele to the row's claim) and FOXO3 rs2811222 (a duplicate of rs2802292).
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from core.tier1 import tier1_lookup

ROOT = Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))
RETIRED = ("rs111033195", "rs3781638", "rs2235335", "rs2280073", "rs1448817", "rs2811222")
KEYED = {"rs111033313": ("SLC26A4", "G", "A"), "rs11046205": ("ABCC9", "A", "G"), "rs36017": ("SLC6A2", "C", "G")}


def test_the_retired_and_replaced_rsids_are_gone_and_foxo3_keeps_its_own_row():
    assert not set(RETIRED) & set(DB)
    assert DB["rs2802292"]["gene"] == "FOXO3"


@pytest.mark.parametrize("rsid", sorted(KEYED))
def test_a_recurated_row_holds_its_plus_strand_letters_and_its_source(rsid):
    gene, risk, normal = KEYED[rsid]
    e = DB[rsid]
    assert (e["gene"], e["risk_allele"], e["normal_allele"]) == (gene, risk, normal)
    assert e["provenance_note"].startswith("P1.1b (2026-11-30")
    assert "PMID" in e["provenance_note"] or "PMID" in e.get("allele_citation", "")


@pytest.mark.parametrize("rsid", ["rs11046205", "rs36017"])
def test_an_uncertain_allele_is_flagged_and_cited(rsid):
    e = DB[rsid]
    assert e["allele_flag"].startswith("uncertain:") and "PMID" in e["allele_citation"] and "doi:" in e["allele_citation"]


@pytest.mark.parametrize("rsid", sorted(KEYED))
def test_a_recurated_row_is_counted_exactly_on_a_whole_genome_file(rsid):
    _gene, risk, normal = KEYED[rsid]
    for gt in (normal + normal, risk + normal, risk + risk):
        frame = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": [gt], "source": ["wgs"]}, index=pd.Index([rsid], name="rsid"))
        [r], _ = tier1_lookup(frame, {rsid: DB[rsid]})
        assert r["risk_copies"] == gt.count(risk) and not r.get("risk_copies_estimated"), (rsid, gt)
