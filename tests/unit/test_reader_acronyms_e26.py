# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E26 (ledger E-366, from the batch integrator, 2026-11-26): the write boundary keeps acronyms and gene symbols in capitals when it puts an identity in words.

E6 and E16 put an engine identity ("benefit:prevent:ascvd_primary_prevention", "provisional:gene:monogenic:apoe") in words at the write boundary and wrote every word in lower case: "prevention: ascvd primary
prevention", "pooled analysis: incremental qaly", "provisional finding: apoe (monogenic gene)", "reproductive: cftr partner screening", where the rest of the report writes ASCVD, QALY, APOE and CFTR. The public form of the
economics page already had a table of acronyms for the same job. It now lives in `report/reader_text.py` and both use it, the gene symbol at the end of a provisional gene identity or a monogenic one is in capitals
whatever it is (the identity carries the symbol in lower case), a lettered vitamin gets its capital ("vitamin D"), and an HLA allele name keeps its own colon ("HLA-B*58:01" was printed as "HLA-B*58, 01"). A part
that is already capitalized ("HFE-mild", "HLA-B*58") is left as written. The attributes the parity tools read are untouched. Synthetic inputs only.
"""
from __future__ import annotations

import contextlib
import io
import re

import pytest

with contextlib.redirect_stdout(io.StringIO()):
    from core.tier1 import load_snp_database
    from report import reader_text as rt
    from report.pages.economics import research_models as rm
    from tools.demo.econ_reference_scenario import artifacts, build

ID = re.compile(r"\b(?:benefit|provisional):[A-Za-z0-9_.*+\-]+(?::[A-Za-z0-9_.*+\-]+)*")


@pytest.mark.parametrize("identity, words", [
    ("provisional:gene:monogenic:apoe", "provisional finding: APOE (monogenic gene)"),
    ("provisional:gene:monogenic:ccr5", "provisional finding: CCR5 (monogenic gene)"),
    ("provisional:gene:monogenic:hla-b", "provisional finding: HLA-B (monogenic gene)"),
    ("provisional:trait:wellness_trait:nutrition", "provisional finding: nutrition (wellness trait)"),
    ("provisional:trait:pgx_trait:caffeine_metabolism", "provisional finding: caffeine metabolism (pgx trait)"),
    ("benefit:prevent:ascvd_primary_prevention", "prevention: ASCVD primary prevention"),
    ("benefit:pooled:incremental_qaly", "pooled analysis: incremental QALY"),
    ("benefit:pooled:net_monetary_benefit", "pooled analysis: net monetary benefit"),
    ("benefit:reproductive:cftr_partner_screening", "reproductive: CFTR partner screening"),
    ("benefit:monogenic:apoe", "monogenic: APOE"),
    ("benefit:modeled:wellness_vitamin_d", "modeled: wellness vitamin D"),
    ("benefit:modeled:clopidogrel_stroke_after_10y", "modeled: clopidogrel stroke after 10y"),
    ("benefit:pgx:simvastatin_myopathy_avoidance", "pharmacogenomic decision: simvastatin myopathy avoidance"),
    ("benefit:meta:value_of_information", "analysis of the analysis: value of information"),
    ("benefit:hla:HLA-B*58:01:allopurinol", "HLA decision: HLA-B*58:01, allopurinol"),
    ("benefit:hla:HLA-B*15:02:carbamazepine", "HLA decision: HLA-B*15:02, carbamazepine"),
    ("benefit:ctx:HFE-mild:modifier_allele", "context: HFE-mild, modifier allele"),
    ("benefit:ctx:MEFV-fmf-M694V:recessive_carrier", "context: MEFV-fmf-M694V, recessive carrier"),
])
def test_an_identity_is_in_words_with_its_capitals(identity, words):
    assert rt.identifiers_in_words(f"<td>{identity}</td>") == f"<td>{words}</td>"
    assert rt.reader_text(f"<td>{identity}</td>").count(words) == 1


def test_the_gene_symbol_of_every_curated_row_is_in_capitals_in_both_gene_identities():
    symbols = sorted({str(r["gene"]) for r in load_snp_database().values() if re.fullmatch(r"[A-Za-z0-9\-]+", str(r.get("gene", "")))})
    assert len(symbols) >= 100, "non-vacuity: the curated table names many genes"
    wrong = []
    for gene in symbols:
        if rt.identifiers_in_words(f"provisional:gene:monogenic:{gene.lower()}") != f"provisional finding: {gene.upper()} (monogenic gene)":
            wrong.append(("provisional", gene))
        if rt.identifiers_in_words(f"benefit:monogenic:{gene.lower()}") != f"monogenic: {gene.upper()}":
            wrong.append(("benefit", gene))
    assert not wrong, wrong[:5]


def test_the_public_form_and_the_boundary_share_one_table():
    assert rm._ACRONYMS is rt.ACRONYMS and rm._ACRONYM_NEEDS_COMPANY is rt.ACRONYM_NEEDS_COMPANY and rm._words is rt.words
    assert rt.words("long_qt") == "long QT" and rt.words("cftr_partner_screening") == "CFTR partner screening" and rt.words("us") == "us" and rt.words("us_dollars") == "US dollars"


def test_the_attribute_the_parity_tools_read_keeps_the_identity():
    row = '<tr data-econ-key="benefit:prevent:ascvd_primary_prevention"><td>benefit:prevent:ascvd_primary_prevention</td></tr>'
    out = rt.identifiers_in_words(row)
    assert 'data-econ-key="benefit:prevent:ascvd_primary_prevention"' in out and "<td>prevention: ASCVD primary prevention</td>" in out


@pytest.fixture(scope="module")
def identities() -> set[str]:
    with contextlib.redirect_stdout(io.StringIO()):
        pages = artifacts(build())
    found = {m.group(0) for html in pages.values() for m in ID.finditer(html)}
    assert len(found) >= 20, "non-vacuity: the reference scenario has many identities"
    return found


#: the acronyms the table holds, taken once at import so that a test may empty the table and still know what to look for ("us", "uk" and "PGx" read as ordinary words or mixed case)
_SHOUTED = {a.upper() for a in rt.ACRONYMS.values()} - {"US", "UK", "PGX"}


def _lower_case_acronyms(text: str) -> list[str]:
    return [t for t in re.findall(r"[A-Za-z0-9]+", text) if t == t.lower() and t.upper() in _SHOUTED]


def test_no_identity_of_the_reference_scenario_has_a_lower_case_acronym_in_words(identities):
    left = {i: _lower_case_acronyms(rt.identifiers_in_words(i)) for i in sorted(identities)}
    assert not any(left.values()), {i: w for i, w in left.items() if w}


def test_the_scan_sees_them_without_the_table(identities, monkeypatch):
    """Non-vacuity: with the table emptied the same identities still have lower-case acronyms in their words."""
    monkeypatch.setattr(rt, "ACRONYMS", {})
    offenders = [i for i in identities if _lower_case_acronyms(rt.identifiers_in_words(i))]
    monkeypatch.undo()
    assert len(offenders) >= 3 and any("qaly" in i for i in offenders) and any("ascvd" in i for i in offenders), offenders
