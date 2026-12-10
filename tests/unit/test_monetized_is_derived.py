# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`is_monetized` must be decided, never inherited.

HFE C282Y reached a production report flagged monetized with
`canonical_expected_nmb=None`, after NOT_VALUED had correctly withheld its
figure: the amount was gone and the claim about it was not. Four production
sites construct a `FindingEconomics`; three decided the flag and one
inherited the dataclass default of True.

The default is NOT flipped to False. That was tried: it changes the meaning
of every existing fixture that omits the flag and alters which branch
several renderers take, breaking three tests on real behavior rather than
fixture noise. The invariant is enforced here instead -- a production site
must decide, and what it decides must follow from whether a figure exists.
"""
import ast
import re
from pathlib import Path

import pytest

PAYLOAD = Path("report/payload.py")


def _construction_sites(path: Path):
    """(lineno, set-of-keywords) for each FindingEconomics(...) call."""
    tree = ast.parse(path.read_text())
    out = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Name)
                and node.func.id == "FindingEconomics"):
            out.append((node.lineno, {kw.arg for kw in node.keywords}))
    return out


def test_every_production_site_decides_the_flag():
    """THE INVARIANT. Inheriting the default is how a withheld value came to
    be reported as priced."""
    missing = [ln for ln, kws in _construction_sites(PAYLOAD)
               if "is_monetized" not in kws]
    assert not missing, (
        f"FindingEconomics constructed without deciding is_monetized at "
        f"report/payload.py lines {missing}; the default of True would "
        f"claim a figure the finding may not carry")


def test_there_are_production_sites_to_check():
    """Vacuity guard: if the constructor is renamed, the test above passes
    by finding nothing."""
    sites = _construction_sites(PAYLOAD)
    assert len(sites) >= 4, f"expected the known sites, found {len(sites)}"


def test_the_priced_loop_derives_rather_than_asserts():
    """Site 891 is the priced-findings loop.

    This was a source-text check, and it passed while the flag was a
    constant: the derivation ended in `or nmb is not None` on a value `_f`
    never leaves None. So it now checks behavior. The same loop must produce
    both states, and the five production cases live in
    test_refused_rows_are_not_monetized.py.
    """
    from report.payload import build_report_payload
    rows = [{"label": "valued", "economic_pathway_id": "t:1",
             "econ_inert": False, "nmb": 250, "dcost_averted": 40,
             "dqaly": 0.002, "confidence": "moderate"},
            {"label": "refused", "economic_pathway_id": "t:2",
             "econ_inert": True, "nmb": 0, "dcost_averted": 0,
             "dqaly": 0.0, "confidence": "moderate"}]
    got = {f.display_name: f.is_monetized for f in
           build_report_payload({}, {"nmb_rows": rows}, {}, {}).findings}
    assert got == {"valued": True, "refused": False}


@pytest.mark.parametrize("fields,expected", [
    ({"net": 100.0, "avoided": None, "qaly_value": None}, True),
    ({"net": None, "avoided": 250.0, "qaly_value": None}, True),
    ({"net": None, "avoided": None, "qaly_value": 5000.0}, True),
    ({"net": None, "avoided": None, "qaly_value": None}, False),
    ({"net": 0.0, "avoided": 0.0, "qaly_value": 0.0}, False),
])
def test_has_value_distinguishes_a_figure_from_its_absence(fields, expected):
    """A zero is not a figure. `$0` meaning "we withheld this" and `$0`
    meaning "we measured zero" are different claims, and only the second
    should mark a finding priced."""
    from report.payload import _has_value
    assert _has_value(fields) is expected


def _payload(*findings):
    from report.payload import (EconomicsReportPayload, ReferenceCase,
                                ReportMetadata)
    return EconomicsReportPayload(
        metadata=ReportMetadata(is_synthetic=True, willingness_to_pay=100000.0),
        reference_case=ReferenceCase(wtp=100000.0, incremental_qalys=0.0,
                                     incremental_cost=0.0, nmb=0.0),
        findings=list(findings))


def test_the_validator_flags_a_monetized_finding_with_no_figure():
    """BEHAVIORAL, not source text. The first version of this test checked
    that the validator's source contained the right strings, and a mutant
    that replaced `if not has:` with `if False:` -- disabling the check
    entirely while leaving every string in place -- passed it. That is the
    same trap this file exists to close, one level up.

    Belt and braces: the per-site rule above is the producer-side fix; this
    is the independent check on the assembled payload that catches the NEXT
    construction path to forget.
    """
    from report.payload import FindingEconomics
    from report.validate import validate_payload
    bad = FindingEconomics(display_name="synthetic finding",
                           is_monetized=True)          # claims a figure...
    errs = validate_payload(_payload(bad))             # ...and carries none
    assert any(e["check"] == "Monetized flag without a value" for e in errs), (
        "a finding claiming to be priced with no figure was not flagged")


def test_the_validator_accepts_a_monetized_finding_that_has_a_figure():
    """Vacuity guard: a check that fires on everything proves nothing."""
    from report.payload import FindingEconomics
    from report.validate import validate_payload
    ok = FindingEconomics(display_name="synthetic finding", is_monetized=True,
                          canonical_expected_nmb=1234.0,
                          health_economic_value=1234.0)
    errs = validate_payload(_payload(ok))
    assert not any(e["check"] == "Monetized flag without a value"
                   for e in errs)


def test_the_validator_ignores_an_honestly_unmonetized_finding():
    from report.payload import FindingEconomics
    from report.validate import validate_payload
    none = FindingEconomics(display_name="synthetic finding",
                            is_monetized=False)
    errs = validate_payload(_payload(none))
    assert not any(e["check"] == "Monetized flag without a value"
                   for e in errs)
