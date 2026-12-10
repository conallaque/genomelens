# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HV-19, HV-34, HV-35: rows that were only counted or capped are named (the project's rule of 2026-11-29: every value is visible)."""
from __future__ import annotations

from report.assemble import _inferred_tag
from report.clinician_packet import _unsettled


def test_the_packet_names_every_row_the_file_could_not_settle():
    tier1 = {"variants": [
        {"gene": "COMT", "variant_name": "v1", "my_genotype": "AG", "risk_copies": None, "unresolved": False,
         "strand_estimate": {"expected_copies": 1.0, "p_plus": 0.0, "copies_if_plus": 0, "copies_if_other": 1, "reason": "the strand is unknown"}},
        {"gene": "HTT", "variant_name": "v2", "my_genotype": "CC", "risk_copies": 0, "unresolved": True, "unresolved_reason": "risk letter is the reference"},
        {"gene": "APOE", "variant_name": "v3", "my_genotype": "TT", "risk_copies": 0}]}
    html = _unsettled(tier1)
    assert "COMT" in html and "about 1.0 copies, not a call." in html and 'data-prov="estimated"' in html and "the strand is unknown" in html
    assert "HTT" in html and "risk letter is the reference" in html
    assert "APOE" not in html
    assert _unsettled({"variants": [tier1["variants"][2]]}) == ""


def test_an_inferred_genotype_says_so():
    assert "reference block: not an explicit call" in _inferred_tag({"evidence": "reference_block"})
    assert "callable-region mask: not an explicit call" in _inferred_tag({"evidence": "confident_region"})
    assert _inferred_tag({"evidence": "explicit"}) == "" and _inferred_tag({}) == ""


def test_the_recommendation_list_is_not_capped():
    import inspect

    from report import assemble
    src = inspect.getsource(assemble)
    assert "high_risk_list[:12]" not in src and "moderate_risk_list[:10]" not in src


def test_the_carrier_page_names_every_locus_with_its_depth():
    import inspect

    from report.pages import carrier
    src = inspect.getsource(carrier)
    assert "limit=6" not in src and "def summary_line(items, heading, css, limit=None" in src
    assert '[f"MinDP {d}"] if isinstance(d, int) else []' in src     # Lane B's HV-10 adds the evidence state beside the depth


def test_key_findings_name_the_clinvar_findings_apart_from_the_curated_rows():
    from report.assemble import _clinvar_key_line

    class Ctx(dict):
        __getattr__ = dict.__getitem__

    cv = {"buckets": {"actionable": [{"gene": "BRCA2", "zygosity": "heterozygous", "stars": 2}],
                      "carrier": [{"gene": "CFTR", "zygosity": "heterozygous", "stars": 3}], "affected": []}}
    line = _clinvar_key_line(Ctx(clinical_variants_result=cv))
    assert "2 ClinVar-classified findings" in line and "actionable: BRCA2 (heterozygous, 2&#9733;)" in line
    assert "carrier: CFTR (heterozygous, 3&#9733;)" in line and "counted apart from the curated variants" in line
    assert "not a diagnosis" in line and "#clinical-variants" not in line
    assert 'data-prov="published"' in line
    assert _clinvar_key_line(Ctx(clinical_variants_result={"buckets": {}})) == ""
