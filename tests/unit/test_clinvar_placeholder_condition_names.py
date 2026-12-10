# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 H-06: ClinVar's placeholder "not provided" was printed as a finding's condition name. The page now prints the submitter-named
conditions with the placeholders dropped, else the gene's ClinGen-curated disease (with its MONDO id), else "condition not named by the
submitter". The finding's own condition field, which inheritance readings match on, is unchanged. SYNTHETIC findings -- NOT A REAL PERSON.
"""
from __future__ import annotations

from report.pages.clinical import build_clinical_variants_html
from risk.clinvar_condition_names import NOT_NAMED, condition_display
from tests.unit.test_clinical_acmg_badge import _cv, _finding


def _f(gene, condition, category="actionable"):
    f = _finding(gene, category)
    f["condition"] = condition
    return f


def test_the_placeholder_never_prints_as_a_condition():
    html = build_clinical_variants_html(_cv({"actionable": [_f("BRCA1", "not provided"), _f("ZZZ9", "not_provided")],
                                             "carrier": [_f("HFE", "Hemochromatosis type 1|not provided", "carrier")]}))
    assert "not provided" not in html.lower()
    # BRCA1 is curated Definitive for a dominant and a recessive disease: both are named, each with its mode
    assert "BRCA1-related cancer predisposition (autosomal dominant, MONDO:0700268); Fanconi anemia, complementation group S (autosomal recessive" in html
    assert "ClinGen rates BRCA1 Definitive for each" in html
    assert NOT_NAMED in html and "Hemochromatosis type 1" in html


def test_named_conditions_are_kept_and_placeholders_dropped():
    assert condition_display("Hereditary_cancer-predisposing_syndrome|not_provided|not specified", "BRCA1") == "Hereditary cancer-predisposing syndrome"
    assert condition_display("see cases", "ZZZ9") == NOT_NAMED
    assert condition_display("", "ZZZ9") == NOT_NAMED
