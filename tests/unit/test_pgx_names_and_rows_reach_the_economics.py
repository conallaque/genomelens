# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A tag-only call still gets its econ row, and a table-derived call prints CPIC's own name (E-274, E-275; both S1).

Both were introduced by batch 20 and found by the integrator's smoke run on NA12877 and NA12878.

E-274: E-455 made a UGT1A1 *80 carrier read Indeterminate, which is CPIC's answer. Nothing downstream was
actionable, so `analyze_pgx` built no finding, so no row reached `technically_unresolved_pgx` and
EXCL_UGT1A1_TAG_ONLY -- the stated reason added precisely so the row would not vanish -- could never fire. Before
batch 20 the economics stated a zero with the DPWG's reason; after it, nothing at all. A silent drop.

E-275: P1.2 read CYP3A5's and CYP2C19's phenotype from CPIC's table but kept the engine's wording. The drug-database
block matches a guideline's entries on the phenotype NAME (`report/pages/pgx.py::_pheno_key`), so "Non-expressor
(PM)" and "Ultra-rapid Metabolizer (UM)" matched nothing and the reader was told no entry applied -- losing every
CYP3A5 recommendation and CYP2C19's ultrarapid one.

SYNTHETIC GENOTYPES ONLY -- hand-written frames; no genome is read.
"""
from __future__ import annotations

import re

import pandas as pd
import pytest

import pgx.core as pc
from econ.totals.modeled_total import EXCL_UGT1A1_TAG_ONLY, technically_unresolved_pgx
from report.pages.pgx import _pheno_key


def _frame(genotypes: dict[str, str]) -> pd.DataFrame:
    return pd.DataFrame.from_dict({k: {"genotype": v} for k, v in genotypes.items()}, orient="index")


def _gene(gene: str, genotypes: dict[str, str]) -> dict:
    return pc._analyze_gene(gene, pc.GENES[gene], _frame(genotypes))


# ── E-274: the row exists, and the economics states its reason ───────────────

@pytest.mark.parametrize(("genotype", "implied"), [("CT", "IM"), ("TT", "PM")], ids=["*1/*80", "*80/*80"])
def test_a_tag_only_carrier_gets_a_row_that_says_it_rests_on_an_estimate(genotype, implied):
    res = pc.analyze_pgx(_frame({"rs887829": genotype}))
    rows = [f for f in res["actionable_findings"] if f["gene"] == "UGT1A1"]
    assert rows, "no row at all is the silent drop this fixes"
    for row in rows:
        assert row["estimated"] is True and row["estimated_phenotype"]
        assert "Indeterminate" in row["phenotype"], "the economics reads this text to state its reason"
        assert row["recommendation"], "the row carries the advice the estimate points to"
    assert res["per_gene"]["UGT1A1"]["estimated_phenotype_code"] == implied


def test_the_economics_states_why_that_row_is_not_priced_instead_of_dropping_it():
    res = pc.analyze_pgx(_frame({"rs887829": "CT"}))
    row = next(dict(f, kind="pgx") for f in res["actionable_findings"] if f["gene"] == "UGT1A1")
    kept, excluded = technically_unresolved_pgx([row])
    assert kept == [] and len(excluded) == 1
    assert excluded[0]["reason"] == EXCL_UGT1A1_TAG_ONLY and "no dollar value is booked" in excluded[0]["reason"]


def test_a_genome_without_the_tag_gains_no_row():
    res = pc.analyze_pgx(_frame({"rs887829": "CC"}))
    assert [f for f in res["actionable_findings"] if f["gene"] == "UGT1A1"] == []


# ── E-275: the printed name is CPIC's, so a guideline entry matches ──────────

CYP3A5 = {"TT": ("*1/*1", "Normal Metabolizer", "expressor"),
          "TC": ("*1/*3", "Intermediate Metabolizer", "intermediate expressor"),
          "CC": ("*3/*3", "Poor Metabolizer", "non-expressor")}


@pytest.mark.parametrize(("genotype", "diplotype", "cpic", "gloss"), [(g, *v) for g, v in CYP3A5.items()], ids=list(CYP3A5))
def test_cyp3a5_prints_cpics_name_with_the_engines_wording_as_a_gloss(genotype, diplotype, cpic, gloss):
    r = _gene("CYP3A5", {"rs776746": genotype})
    assert r["cpic_diplotype"] == diplotype and r["cpic_result"] == cpic
    assert r["phenotype"] == f"{cpic} ({gloss})"
    # The gloss is kept because CPIC's direction is inverted here: its POOR metabolizer takes the STANDARD dose.
    assert _pheno_key(r["phenotype"]) == _pheno_key(cpic), "a guideline entry is matched on this name"
    assert r["engine_phenotype"] and gloss.split()[0].lower() in r["engine_phenotype"].lower()


def test_cyp2c19_ultrarapid_prints_cpics_spelling_not_the_hyphenated_one():
    # Only the NAME moves; the "(UM)" the engine already printed is kept, so no finding id that carries it changes.
    r = _gene("CYP2C19", {"rs4244285": "GG", "rs12248560": "TT"})
    assert r["cpic_diplotype"] == "*17/*17" and r["phenotype"] == "Ultrarapid Metabolizer (UM)"
    assert _pheno_key(r["phenotype"]) == _pheno_key("Ultrarapid Metabolizer")
    assert "Ultra-rapid" not in r["phenotype"], "the hyphen is what lost the guideline entry"


def test_every_table_derived_call_matches_its_guideline_entry_by_name_or_by_code():
    from pgx.cpic_tables import RESULT_CODES
    cases = [("CYP3A5", {"rs776746": g}) for g in CYP3A5]
    cases += [("CYP2C19", {"rs4244285": a, "rs12248560": b}) for a, b in (("GG", "CC"), ("GA", "CC"), ("GG", "CT"), ("GG", "TT"))]
    cases += [("SLCO1B1", {"rs4149056": g, "rs2306283": "AA"}) for g in ("TT", "TC", "CC")]
    for gene, genotypes in cases:
        r = _gene(gene, genotypes)
        entry = r["cpic_result"]
        assert _pheno_key(r["phenotype"]) == _pheno_key(entry) or RESULT_CODES.get(entry) == r["phenotype_code"], \
            f"{gene} {r['cpic_diplotype']}: {r['phenotype']!r} matches no entry named {entry!r}"


def test_the_drug_block_singles_out_an_entry_for_a_cyp3a5_non_expressor():
    from report.pages.pgx import _build_drug_database_html
    r = _gene("CYP3A5", {"rs776746": "CC"})
    finding = {"drug": "Tacrolimus", "genes": ["CYP3A5"], "matched_snps": [{"rsid": "rs776746", "genotype": "CC"}],
               "n_matched": 1, "n_markers": 1, "evidence_level": "1A", "sources": [],
               "recommendation": ("CYP3A5 Poor Metabolizer: standard starting dose | "
                                  "CYP3A5 Normal Metabolizer: 1.5 to 2 times the standard dose")}
    html = _build_drug_database_html([finding], {"CYP3A5": r})
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))
    assert "For your phenotype" in text, "the entry for this call must be singled out"
    assert "No entry uses the phenotype name" not in text
    # DRUG-HIDE-01: the singled-out entry prints the pointer to the guideline (core/pgx_display_policy.py); its label says it is this call's
    assert "For your phenotype CYP3A5 Poor Metabolizer: See the CPIC guideline for this drug and phenotype (cpicpgx.org)." in text
    assert "standard starting dose" not in text
