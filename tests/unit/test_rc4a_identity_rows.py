# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC4a (2026-12-01): no curated row is "not the variant its rsID is" when it loads, and every decision of `validation/curated_identity_decisions_rc4a.tsv` is what the table holds.

The 78 rows core.curated_name_identity flagged on main 6bf5c36b were re-keyed (the name's own variant, from dbSNP's MANE annotation, or the rsID dbSNP merged them into), relabeled (the rsID is real and a
source ties it to the row's trait; the gene label was wrong) or retired (another module reads the true variant, the rsID is withdrawn, or no source supports the row). SYNTHETIC frames only.
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pandas as pd
import pytest

from core import curated_name_identity as CI
from core.tier1 import tier1_lookup

ROOT = Path(__file__).resolve().parents[2]
DB = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))
DECISIONS = [r for r in csv.DictReader((ln for ln in (ROOT / "validation" / "curated_identity_decisions_rc4a.tsv").read_text(encoding="utf-8").splitlines() if not ln.startswith("#")), delimiter="\t")]


def _chroms():
    return CI.curated_gene_chromosomes(str(e.get("gene") or "") for e in DB.values())


def _flagged():
    return {r["rsid"]: r for r in CI.audit(DB, _chroms())}


def test_no_curated_row_is_flagged_with_the_hgnc_snapshot_alone(monkeypatch):
    monkeypatch.setattr(CI, "_clinvar_gene_tables", lambda: [])
    CI._CHROM_CACHE.clear()
    try:
        assert _flagged() == {}
    finally:
        CI._CHROM_CACHE.clear()


def test_no_curated_row_is_flagged_with_the_installed_clinvar_tables_either():
    if not CI._clinvar_gene_tables():
        pytest.skip("no ClinVar gene table installed")
    CI._CHROM_CACHE.clear()
    assert _flagged() == {}


def test_the_decision_table_covers_the_78_flagged_rows_and_the_table_follows_it():
    assert len(DECISIONS) == 78 and len({d["rsid"] for d in DECISIONS}) == 78
    for d in DECISIONS:
        assert d["reason"] and d["class"] in "ABCD" and d["review"] in ("yes", "no"), d["rsid"]
        if d["action"] == "retire":
            assert d["rsid"] not in DB, d["rsid"]
        elif d["action"] == "re-key":
            assert d["rsid"] not in DB and d["now_rsid"] in DB and d["now_rsid"] != d["rsid"], d["rsid"]
            assert "RC4a" in DB[d["now_rsid"]]["provenance_note"], d["rsid"]
        else:                                  # rename, relabel
            assert d["rsid"] in DB and "RC4a" in DB[d["rsid"]]["provenance_note"], d["rsid"]


def test_a_relabeled_row_cites_the_source_that_keeps_it():
    for d in DECISIONS:
        if d["action"] == "relabel":
            assert "PMID" in DB[d["rsid"]]["provenance_note"] and "doi:" in DB[d["rsid"]]["provenance_note"], d["rsid"]


def test_the_name_notes_are_empty_now_that_their_rows_are_fixed():
    assert CI.NAME_NOTES == {}


def _row(rsid, gt=None, dose=None):
    d = {"chrom": ["1"], "pos": [1], "genotype": [gt or "x"], "source": ["wgs" if dose is not None else "chip"]}
    if dose is not None:
        d["alt_dosage"] = [dose]
    [r], _ = tier1_lookup(pd.DataFrame(d, index=pd.Index([rsid], name="rsid")), {rsid: DB[rsid]})
    return r


@pytest.mark.parametrize("rsid", ["rs555607708", "rs80338942"])
def test_a_rekeyed_deletion_is_counted_from_a_whole_genome_dosage_and_from_chip_i_d_calls(rsid):
    """CHEK2 1100delC and GJB2 167delT: the deletion is the ALT, so the risk copies are the ALT copies; a chip's I/D call is counted as typed."""
    assert DB[rsid]["risk_allele"] == "DEL"
    assert [_row(rsid, dose=k)["risk_copies"] for k in (0, 1, 2)] == [0, 1, 2]
    assert [_row(rsid, gt=g)["risk_copies"] for g in ("II", "DI", "DD")] == [0, 1, 2]


def test_the_nod2_insertion_is_counted_from_a_whole_genome_dosage():
    assert DB["rs2066847"]["risk_allele"] == "INS"
    assert [_row("rs2066847", dose=k)["risk_copies"] for k in (0, 1, 2)] == [0, 1, 2]


def test_slc4a1_is_keyed_to_the_same_rsid_by_the_curated_row_and_the_carrier_panel():
    """dbSNP merged rs121912747 into rs121912745; both modules moved together (RC4a, the coordinator's review), so a call at the position reaches both."""
    from core.carrier_variants import CARRIER_VARIANTS
    assert "rs121912745" in DB and "rs121912747" not in DB
    assert [x["rsid"] for x in CARRIER_VARIANTS if x.get("gene") == "SLC4A1"] == ["rs121912745"]
    assert "rs121912745\t17\t44255708" in (ROOT / "data" / "carrier_coordinates.tsv").read_text(encoding="utf-8")
