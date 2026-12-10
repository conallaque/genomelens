# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The PGx card genes read at every CPIC defining position (ledger E-820, 2026-12-04; Lane E's E-733): CYP3A5 first. The measurements are on PUBLIC 1000 Genomes DRAGEN 3.7.6 hg38 gVCFs (GeT-RM samples);
the tests write SYNTHETIC gVCFs from CPIC's definitions (`tests/unit/_pgx_definition_fixtures.py`: invented values, no real person), so no genomic file is committed.

E-820. CYP3A5 was scored from one site, rs776746 (*3). GeT-RM's lab consensus names *6 (rs10264272) and *7 (rs41303343, an insertion) in 14 of 87 public genomes, and the card read
every one of them as if the allele were absent: *1/*6 and *1/*7 as *1/*1 (a different phenotype), *3/*6 and *3/*7 as *1/*3, *7/*7 as *1/*1. The card now takes its diplotype and
CPIC's phenotype from CPIC's own definitions read at every position (`pgx/definition_calls.py`, `data/pgx_definitions/allele_definitions.json`), and names any allele it could not read.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from pgx import core
from pgx import definition_calls as C

pytest.importorskip("pysam")
ROOT = Path(__file__).resolve().parents[2]


def _reader(tmp_path, a, b, gene="CYP3A5"):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return synthetic_reader(tmp_path, gene, a, b, f"{gene}_{a}_{b}".replace("*", "s").replace("/", "_"))


def test_the_definitions_file_records_its_source_license_and_each_response_hash():
    d = json.loads((ROOT / "data" / "pgx_definitions" / "allele_definitions.json").read_text())
    p = d["provenance"]
    assert p["license"].startswith("CC0") and p["retrieved"] and all(r["url"].startswith("https://api.cpicpgx.org/") and len(r["sha256"]) == 64 for r in p["requests"])
    g = d["genes"]["CYP3A5"]
    assert g["cpic_gene_version"] and {"*3", "*6", "*7"} <= set(g["alleles"]) and "99652771" in g["reference_windows"]


@pytest.mark.parametrize(("a", "b"), [("*7", "*7"), ("*1", "*6"), ("*3", "*7"), ("*3", "*3"), ("*6", "*7"), ("*1", "*7"), ("*3", "*6")])
def test_getrm_cyp3a5_diplotypes_are_named_exactly(tmp_path, a, b):
    # the consensus diplotypes GeT-RM names for 14 public genomes the card read as *1/*1 or *1/*3 before
    got = C.call_gene("CYP3A5", None, _reader(tmp_path, a, b))
    assert got["diplotype"] == f"{a}/{b}" and got["alleles_not_read"] == [], got


def test_an_insertion_written_one_base_left_by_the_caller_is_cpics_insertion(tmp_path):
    # DRAGEN writes *7 as T>TA at 99652770; CPIC writes A>AA at 99652771: the same sequence
    _ref, own, unreadable, kind = C._tokens("CYP3A5")
    assert kind[99652771] == "sequence" and "*7" not in unreadable
    reader = _reader(tmp_path, "*7", "*7")
    assert C._sequences_at(reader, "CYP3A5", 99652771, set()) == [next(iter(own["*7"][99652771]))] * 2
    assert any(r.pos == 99652770 and r.ref == "T" and r.alts[0] == "TA" for r in reader._vf.fetch("chr7", 99652760, 99652780))


@pytest.mark.parametrize(("a", "b", "code"), [("*1", "*6", "IM"), ("*7", "*7", "PM"), ("*3", "*3", "PM")])
def test_the_card_takes_the_definition_call_and_keeps_its_recommendation_rows(tmp_path, a, b, code):
    from core import evidence
    diplotype = f"{a}/{b}"
    gene_def = core.GENES["CYP3A5"]
    scored = {"gene": "CYP3A5", "phenotype": "Expressor (NM)", "phenotype_code": "NM", "variant_calls": []}
    evidence.set_active_reader(_reader(tmp_path, a, b))
    try:
        got = C.card_fields("CYP3A5", gene_def, scored)
    finally:
        evidence.set_active_reader(None)
    assert got["cpic_diplotype"] == diplotype and got["phenotype_code"] == code and got["alleles_not_read"] == [], got
    assert "drug_recs" not in got                      # the card's recommendation rows are the gene's own, untouched
    assert ("definition_call_disagreed" in got) == (code != "NM")


def test_a_position_this_input_cannot_read_names_the_alleles_that_need_it():
    import pandas as pd
    frame = pd.DataFrame({"genotype": ["TT"]}, index=pd.Index(["rs776746"], name="rsid"))
    got = C.call_gene("CYP3A5", frame, None)
    assert "*7" in got["alleles_not_read"] and got["n_positions_read"] < got["n_positions"], got


def test_a_gene_not_yet_enabled_is_left_to_its_scored_call():
    other = next(g for g in C.genes() if g not in C.ENABLED and g in core.GENES)       # the genes are enabled one per measured step; any gene not yet enabled keeps its scored call
    assert C.card_fields(other, core.GENES[other], {"phenotype_code": "NM"}) == {}


def test_cpics_indeterminate_is_stated_not_left_as_the_scored_normal():
    from pgx.definition_calls import genes
    table = genes()["TPMT"]["diplotype_phenotype"]
    assert table["*1/*32"] == "Indeterminate" and table["*1/*46"] == "Intermediate Metabolizer"


def test_the_card_lists_the_alleles_this_input_did_not_read_not_a_fixed_list(tmp_path):
    from core import evidence
    from pgx.state import attach_panel_limits
    gene_def = core.GENES["CYP3A5"]
    evidence.set_active_reader(_reader(tmp_path, "*7", "*7"))
    try:
        read_all = {"CYP3A5": {"gene": "CYP3A5", "phenotype_code": "PM", **C.card_fields("CYP3A5", gene_def, {"phenotype_code": "NM"})}}
    finally:
        evidence.set_active_reader(None)
    attach_panel_limits(read_all)
    assert read_all["CYP3A5"]["untested_alleles"] == [] and read_all["CYP3A5"]["untested_line"] == "" and not read_all["CYP3A5"]["normal_not_confirmed"]
    import pandas as pd
    frame = pd.DataFrame({"genotype": ["CC"]}, index=pd.Index(["rs776746"], name="rsid"))
    partial = {"CYP3A5": {"gene": "CYP3A5", "phenotype_code": "NM", "definition_call": C.call_gene("CYP3A5", frame, None)}}
    partial["CYP3A5"]["alleles_not_read"] = partial["CYP3A5"]["definition_call"]["alleles_not_read"]
    attach_panel_limits(partial)
    assert "*7" in partial["CYP3A5"]["untested_alleles"] and "*7" in partial["CYP3A5"]["untested_line"] and partial["CYP3A5"]["normal_not_confirmed"]


def test_several_pairs_that_fit_are_all_listed_and_none_is_picked(tmp_path):
    # CYP3A5 *3/*6 with the changes on one copy each is the only pair; a genome whose reads fit two pairs names neither (project, 2026-12-04: no tie-break, no frequency prior)
    got = C.call_gene("CYP3A5", None, _reader(tmp_path, "*3", "*6"))
    assert got["diplotype"] == "*3/*6" and "unresolved_reason" not in got
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    two = C.call_gene("CYP2C19", None, synthetic_reader(tmp_path, "CYP2C19", "*2", "*35", "tie"))
    assert two["diplotype"] is None and len(two["pairs"]) >= 2 and "nothing in this file tells them apart" in two["unresolved_reason"], two
    assert set(two["pair_results"]) == set(two["pairs"])


def test_the_card_names_one_diplotype_only_when_one_pair_fits_and_shows_each_pairs_phenotype_otherwise(tmp_path):
    from core import evidence
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    evidence.set_active_reader(synthetic_reader(tmp_path, "CYP2C19", "*2", "*35", "tie2"))
    try:
        import pgx.definition_calls as dc
        old = dc.ENABLED
        dc.ENABLED = ("CYP2C19",)
        got = dc.card_fields("CYP2C19", core.GENES["CYP2C19"], {"phenotype_code": "IM"})
    finally:
        dc.ENABLED = old
        evidence.set_active_reader(None)
    assert got["diplotype_estimated"] is True and got["cpic_diplotype"] == got["estimated_pair"]["pair"] and got["alternatives"] == list(got["alternatives_phenotypes"]) and got["phase_caveat"], got


def test_a_variant_that_defines_no_allele_inside_an_indel_site_window_does_not_unread_the_site(tmp_path):
    # E-827: real genomes carry common non-defining variants beside an insertion site; a same-length change cannot add or remove sequence, so CPIC's sequence token still matches
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    g = C.genes()["CYP3A5"]
    w = g["reference_windows"]["99652771"]
    defining = {s["position"] for a in g["alleles"].values() for s in a["sites"]}
    pos = next(p for p in range(w["start"] + 40, w["start"] + 90) if p not in defining and w["seq"][p - w["start"]] in "ACGT")
    base = w["seq"][pos - w["start"]]
    alt = "A" if base != "A" else "G"
    for gt, a, b in (("0/1", "*1", "*1"), ("1/1", "*1", "*7")):
        got = C.call_gene("CYP3A5", None, synthetic_reader(tmp_path, "CYP3A5", a, b, f"nd{gt[0]}{a[1:]}{b[1:]}", extra=[(pos, base, alt, gt)]))
        assert got["diplotype"] == f"{a}/{b}" and got["alleles_not_read"] == [], (gt, got)


def test_an_allele_the_scored_panel_could_name_but_this_input_left_unread_keeps_the_scored_call(tmp_path):
    # E-828: without a record or block at *3's site the definition read treats *3 as unread; a normal must not replace the scored call then, and the alleles not read are still listed
    from core import evidence
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    pos = next(s["position"] for s in C.genes()["CYP3A5"]["alleles"]["*3"]["sites"])
    evidence.set_active_reader(synthetic_reader(tmp_path, "CYP3A5", "*1", "*6", "skip3", skip={pos}))
    try:
        got = C.card_fields("CYP3A5", core.GENES["CYP3A5"], {"phenotype": "scored", "phenotype_code": "NM"})
    finally:
        evidence.set_active_reader(None)
    assert "*3" in got["alleles_not_read"] and "phenotype_code" not in got and "cpic_diplotype" not in got, got
