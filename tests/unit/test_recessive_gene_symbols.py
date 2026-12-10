# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Recessive carrier genes are named as ClinVar names them (2026-10-01).

ClinVar labels Gaucher and familial dysautonomia variants GBA1 and ELP1; the
classifier listed only the retired GBA and IKBKAP, so those carriers were
reported as inheritance unknown and never reached partner testing.
Synthetic findings; no personal data."""
from __future__ import annotations

import contextlib
import dataclasses
import io
import re

import pytest

import econ.totals.health_economics as he
import econ.voi.value_of_information as voi
from econ.pathways.reproductive import reproductive_information as ri
from report.pages.economics.summary import render_modeled_total_section
from report.payload import build_report_payload
from risk.clinical_variants import _RECESSIVE_CARRIER_GENES, _classify
from tests.unit.test_audit_regressions_round7 import _cv

#: Symbols kept although the carrier table does not carry them: two retired
#: names and three genes the source panel does not include.
_OFF_TABLE = {"GBA": "retired; ClinVar uses GBA1",
              "IKBKAP": "retired; ClinVar uses ELP1",
              "MEFV": "not on the source carrier panel",
              "MUTYH": "not on the source carrier panel",
              "ZNF469": "not on the source carrier panel (brittle cornea syndrome 1, added 2026-10-13)",
              "TARS2": "not on the source carrier panel (TARS2-related mitochondrial disease, no carrier frequency reported; added 2026-11-28, Accogli 2023, PMID 37454282)"}


def test_every_recessive_symbol_is_tabulated_or_explained():
    """A new stale or misspelt symbol fails here instead of silently
    classifying nothing."""
    assert _RECESSIVE_CARRIER_GENES - set(ri._table()) == set(_OFF_TABLE)


@pytest.mark.parametrize("gene", ["GBA1", "ELP1"])
def test_a_current_symbol_heterozygote_is_a_carrier(gene):
    (f,) = _classify([_cv(gene)], 1000, "female")["findings"]
    assert f["inheritance"] == "AR" and f["category"] == "carrier"


@pytest.mark.parametrize("gene", ["EIF2AK4", "TARS2"])
def test_a_heterozygote_of_the_genetics_in_medicine_recessive_genes_is_a_carrier(gene):
    """R3, 2026-11-28: EIF2AK4 (pulmonary veno-occlusive disease; Welch 2023, PMID 37422716) and TARS2 (Accogli 2023, PMID 37454282) are recessive."""
    (f,) = _classify([_cv(gene)], 1000, "female")["findings"]
    assert f["inheritance"] == "AR" and f["category"] == "carrier"


def test_pex14_is_deliberately_unclassified_because_two_cases_of_a_dominant_negative_splice_variant_are_not_a_carrier_state():
    """Waterham 2023 (PMID 37493040): a de novo heterozygous PEX14 splice variant at c.585 caused a mild Zellweger spectrum disorder. Not recessive-carrier, and not `_DUAL_MODE` (GenCC Strong)."""
    from risk.clinical_variants import _DUAL_MODE
    assert "PEX14" not in _RECESSIVE_CARRIER_GENES and "PEX14" not in _DUAL_MODE
    (f,) = _classify([_cv("PEX14")], 1000, "female")["findings"]
    assert f["inheritance"] == "unknown" and f["category"] != "carrier"


_MONEY_KEY = re.compile(r"nmb|value|cost|price|usd", re.I)


def _money_on_rows(obj, genes, path="$"):
    hits = []
    if ".reproductive_information" in path:
        # the partner-testing decision's own prices (the test, CMS CPT 81443, and its cost per at-risk couple found) and a prospective
        # child's priced risk sit outside every total; since 2026-12-03 (coordinator) every recessive gene's test is priced. The carrier's
        # own money is what this checks.
        return hits
    if isinstance(obj, dict):
        if any(isinstance(v, str) and any(g in v for g in genes)
               for v in obj.values()):
            hits += [f"{path}.{k}={v}" for k, v in obj.items()
                     if _MONEY_KEY.search(str(k)) and not isinstance(v, bool)
                     and isinstance(v, (int, float)) and v]
        for k, v in obj.items():
            hits += _money_on_rows(v, genes, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            hits += _money_on_rows(v, genes, f"{path}[{i}]")
    return hits


@pytest.fixture(scope="module")
def run():
    rows = [{**_cv("GBA1"), "chrom": "1", "pos": 155235000},
            {**_cv("ELP1"), "chrom": "9", "pos": 108900000}, _cv("BRCA2")]
    cvr = _classify(rows, 1000, "female")
    person = {"sex": "female", "age": 45}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr,
                                           person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs",
                                             n_mc=40, seed=1, person=person)
        pers = he.analyze_personal_economics(econ, clinical_variants_result=cvr)
        p = build_report_payload(econ, r, pers, {},
                                 metadata={"is_synthetic": True,
                                           "input_label": "GBA1-ELP1"})
    return r, p


def test_both_carriers_reach_partner_testing_and_the_page(run):
    r, p = run
    repro = {x["gene"]: x for x in r["modeled_total"]["reproductive_information"]}
    for gene in ("GBA1", "ELP1"):
        assert repro[gene]["p_at_risk_couple"] == ri._table()[gene]["het_freq_all"]
    html = render_modeled_total_section(p)
    assert "<strong>GBA1</strong>" in html and "<strong>ELP1</strong>" in html


def test_neither_carrier_gains_money_anywhere_on_the_path(run):
    r, p = run
    assert not _money_on_rows(r, ("GBA1", "ELP1"))
    assert not _money_on_rows(dataclasses.asdict(p), ("GBA1", "ELP1"))
