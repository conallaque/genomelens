# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-341 and E-342 (2026-11-30): the urologic disease identifiers checked against the MONDO 2026-11-03 release, and the SLC7A9 inheritance label.

E-341: six records cited an obsolete or broad MONDO term where the release has the specific one their OMIM number names, and FH cited an OMIM number no
MONDO term carries. E-342: Orphanet gives Cystinuria type B (SLC7A9) as semidominant; the label a reader sees now says so, while the genotype rules keep
ClinGen's recessive class (one copy is a carrier reading, not counted as detected).
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
EVIDENCE = json.loads((ROOT / "data" / "urologic" / "gene_disease_evidence.json").read_text())["records"]
CONDITIONS = json.loads((ROOT / "data" / "gene_detection" / "conditions.json").read_text())
CONDITIONS = CONDITIONS.get("conditions", CONDITIONS)

#: (gene, a word of the disease name) -> (MONDO id, start of the OMIM phenotype field)
EXPECTED = {
    ("FLCN", "Birt-Hogg-Dube"): ("MONDO:0800445", "135150"),
    ("MYH11", "Familial thoracic"): ("MONDO:0007568", "132900"),
    ("MYLK", "Familial thoracic"): ("MONDO:0013418", "613780"),
    ("CYP7B1", "spastic"): ("MONDO:0010047", "270800"),
    ("WFS1", "Wolfram syndrome (WFS1-related"): ("MONDO:0009101", "222300"),
    ("NOTCH2", "Alagille"): ("MONDO:0012439", "610205"),
    ("FH", "leiomyomatosis"): ("MONDO:0007888", "150800"),
}
RETIRED_IDS = ("MONDO:0007607", "MONDO:0019625", "MONDO:1060107", "MONDO:0018105", "MONDO:0007318")


def _record(gene: str, word: str) -> dict:
    hits = [r for r in EVIDENCE if r["gene"].split()[0] == gene and word in r["disease"]]
    assert len(hits) == 1, (gene, word, len(hits))
    return hits[0]


@pytest.mark.parametrize("key", sorted(EXPECTED))
def test_the_record_cites_the_specific_mondo_term_and_its_omim_number(key):
    rec = _record(*key)
    mondo, omim = EXPECTED[key]
    assert rec["mondo_id"] == mondo
    assert str(rec["omim_phenotype"]).startswith(omim)
    assert "E-341" in rec["notes"]


def test_no_record_cites_an_obsolete_or_broad_term_any_more():
    cited = {r["mondo_id"] for r in EVIDENCE}
    assert not cited & set(RETIRED_IDS)
    assert not any("605839" in str(r["omim_phenotype"]).split(" ")[0] for r in EVIDENCE)


def test_slc7a9_label_names_both_patterns_and_the_rules_stay_recessive():
    rec = _record("SLC7A9", "Cystinuria type B")
    assert rec["inheritance"] == "AR"
    assert rec["inheritance_label"] == CONDITIONS["uro_slc7a9"]["inheritance"]
    assert "semidominant" in CONDITIONS["uro_slc7a9"]["inheritance"] and "recessive" in CONDITIONS["uro_slc7a9"]["inheritance"]
    rules = {r["id"]: r for r in CONDITIONS["uro_slc7a9"]["genotype_rules"]}
    assert set(rules) == {"uro_slc7a9_homozygous", "uro_slc7a9_biallelic", "uro_slc7a9_carrier"}
    assert rules["uro_slc7a9_carrier"]["counts_as_detected"] is False


def test_only_a_record_that_names_a_label_carries_one():
    assert [r["gene"] for r in EVIDENCE if "inheritance_label" in r] == ["SLC7A9"]
    assert CONDITIONS["uro_slc3a1"]["inheritance"] == "autosomal recessive"
