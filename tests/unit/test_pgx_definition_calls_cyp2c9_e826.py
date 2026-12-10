# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2C9 read at every CPIC defining position (ledger E-826, 2026-12-04; Lane E's E-733). SYNTHETIC gVCFs written from CPIC's definitions (`tests/unit/_pgx_definition_fixtures.py`); no real person.

E-826. The card scored CYP2C9 from three sites (*2, *3, *5) and named no diplotype, so a carrier of *6 (a one-base deletion), *8, *11, *13 or *14 read as normal where CPIC's table says
intermediate: 6 of 63 development-set phenotypes were wrong and none of the 63 had a diplotype. The card now takes the diplotype and CPIC's phenotype from CPIC's definitions read at every position.
"""
from __future__ import annotations

import pytest

from pgx import core
from pgx import definition_calls as C

pytest.importorskip("pysam")


def _reader(tmp_path, a, b):
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    return synthetic_reader(tmp_path, "CYP2C9", a, b, f"c9_{a}_{b}".replace("*", "s"))


def _card(tmp_path, a, b, scored="NM"):
    from core import evidence
    evidence.set_active_reader(_reader(tmp_path, a, b))
    try:
        return C.card_fields("CYP2C9", core.GENES["CYP2C9"], {"phenotype": "scored", "phenotype_code": scored})
    finally:
        evidence.set_active_reader(None)


@pytest.mark.parametrize(("a", "b", "result"), [
    ("*1", "*1", "Normal Metabolizer"), ("*1", "*2", "Intermediate Metabolizer"), ("*1", "*3", "Intermediate Metabolizer"), ("*2", "*3", "Poor Metabolizer"),
    ("*3", "*3", "Poor Metabolizer"), ("*2", "*2", "Intermediate Metabolizer"), ("*1", "*5", "Intermediate Metabolizer"), ("*1", "*6", "Intermediate Metabolizer"),
    ("*1", "*8", "Intermediate Metabolizer"), ("*1", "*11", "Intermediate Metabolizer"), ("*1", "*13", "Intermediate Metabolizer"), ("*2", "*8", "Intermediate Metabolizer"),
])
def test_the_diplotype_is_named_and_cpics_result_is_the_tables_own(tmp_path, a, b, result):
    got = C.call_gene("CYP2C9", None, _reader(tmp_path, a, b))
    assert got["diplotype"] == f"{a}/{b}" and got["cpic_results"] == [result], got
    assert got["alleles_not_read"] == [], got


def test_a_carrier_the_scored_panel_called_normal_is_no_longer_normal(tmp_path):
    # *6 is a one-base deletion (rs9332131); *8, *11 and *13 have no site on the old panel
    for a, b in (("*1", "*6"), ("*1", "*8"), ("*1", "*11"), ("*1", "*13")):
        card = _card(tmp_path, a, b)
        assert card["cpic_diplotype"] == f"{a}/{b}" and card["phenotype_code"] == "IM", (a, b, card)


def test_a_deletion_the_caller_writes_left_aligned_is_cpics_deletion(tmp_path):
    reader = _reader(tmp_path, "*1", "*6")
    assert any(r.ref != r.alts[0] and len(r.ref) > len(r.alts[0]) and 94949270 < r.pos < 94949290 for r in reader._vf.fetch("chr10", 94949260, 94949300)), "the synthetic caller writes the deletion as a callers do"
    assert C.call_gene("CYP2C9", None, reader)["diplotype"] == "*1/*6"


def test_a_site_this_input_did_not_read_names_the_alleles_that_need_it():
    import pandas as pd
    frame = pd.DataFrame({"genotype": ["CC"]}, index=pd.Index(["rs1799853"], name="rsid"))
    got = C.call_gene("CYP2C9", frame, None)
    assert "*3" in got["alleles_not_read"] and got["n_positions_read"] < got["n_positions"], got


def test_a_variant_that_defines_no_allele_inside_an_indel_site_window_does_not_unread_the_site(tmp_path):
    # real genomes carry common non-defining variants beside the *25 deletion site; a same-length change cannot add or remove sequence, so CPIC's sequence token still matches
    from tests.unit._pgx_definition_fixtures import synthetic_reader
    g = C.genes()["CYP2C9"]
    w = g["reference_windows"]["94942213"]
    defining = {s["position"] for a in g["alleles"].values() for s in a["sites"]}
    pos = next(p for p in range(w["start"] + 60, w["start"] + 150) if p not in defining and w["seq"][p - w["start"]] in "ACGT")
    base = w["seq"][pos - w["start"]]
    alt = "A" if base != "A" else "G"
    for gt, a, b in (("0/1", "*1", "*1"), ("1/1", "*1", "*6")):
        got = C.call_gene("CYP2C9", None, synthetic_reader(tmp_path, "CYP2C9", a, b, f"nd{gt[0]}", extra=[(pos, base, alt, gt)]))
        assert got["diplotype"] == f"{a}/{b}" and got["alleles_not_read"] == [], (gt, got)


def test_an_allele_the_scored_panel_could_name_but_this_input_left_unread_keeps_the_scored_call():
    # an array-style frame: *5's site (rs28371686) is palindromic, so its strand cannot be recovered from the genotype alone and the definition call cannot read it
    import pandas as pd
    frame = pd.DataFrame.from_dict({"rs1799853": {"genotype": "CT"}, "rs1057910": {"genotype": "AA"}, "rs28371686": {"genotype": "CC"}}, orient="index")
    got = core._analyze_gene("CYP2C9", core.GENES["CYP2C9"], frame)
    assert got["phenotype_code"] == "IM" and got["activity_score"] == pytest.approx(1.5) and "*5" in got["alleles_not_read"], got
    assert got.get("cpic_diplotype") is None
