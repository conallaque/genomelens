# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The public package refuses to exist if the scope claim does not hold.

Tooling-only: nothing here touches the economics or any benchmark number. The
package builder publishes a sentence of the form "Reflects N of M modeled
economic records", which is a factual claim about a denominator. These tests
lock the three regressions that would each make that sentence false, and they
exist because two of them were live in this codebase within the last day:

  1. the label "of acting on your results" published a two-variant floor as
     though it described the whole genome;
  2. a rendered ratio drifting from the payload ratio publishes arithmetic
     that does not close;
  3. a surface that omits the headline leaves something else to read as one.
     The headline every surface must state is now the QUALIFIED one
     (`qualified_economics.reconciliation.headline_value`, or NOT AVAILABLE);
     the pooled reference-case NMB, which this gate used to require as
     "canonical", is UNRESOLVED and is no longer required anywhere.

And the payload may carry no cross-item total across unqualified items: the
curated subset's total, its value per testing dollar and the per-pathway sum
are withheld at the source, so a payload that still carries one is refused.

The builder must FAIL CLOSED on each. A package that builds anyway is worse
than no package, because the provenance would vouch for it.
"""
import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))

import build_public_benchmark_package as bp  # noqa: E402
from build_public_benchmark_package import (_scope_agreement_errors,  # noqa: E402
                                            _public_safety_scan)


def _econ(n_items=2, n_not=20, n_cons=22, total=None, nmb=957.0,
          disc="Reflects 2 of 22 modeled economic records "
               "— not a person-specific total.", headline=None):
    return {
        "personal_view": {"n_items": n_items, "n_not_monetized": n_not,
                          "n_records_considered": n_cons,
                          "total_health_economic_value": total,
                          "scope_disclosure": disc},
        "reference_case": {"nmb": nmb, "incremental_cost": 367.0,
                           "incremental_qalys": 0.0132},
        "qualified_economics": {
            "reconciliation": {"headline_value": headline},
            "results": [{"benefit_id": "benefit:pooled:net_monetary_benefit",
                         "quantity": "NMB", "economic_state": "UNRESOLVED"}]},
    }


def _surface(ratio="Reflects 2 of 22 modeled economic records", nmb="957",
             canonical=True, label="", headline="NOT AVAILABLE"):
    head = (f"<div>A. Qualified personal medical value</div>"
            f"<div>{headline} &mdash; no quantity qualifies</div>"
            if canonical else "")
    return (f"<html><body>{head}<div>${nmb} net monetary benefit "
            f"<span>UNRESOLVED</span></div>"
            f"<div>{ratio} — not a person-specific total.</div>"
            f"<div>{label}</div></body></html>")


# ── the passing baseline ──────────────────────────────────────────────────────

def test_an_agreeing_package_passes():
    assert _scope_agreement_errors(_econ(), {"sheet": _surface()}) == []


# ── 1. the retired overreaching label ────────────────────────────────────────

@pytest.mark.parametrize("label", ["of acting on your results",
                                   "applied to your findings"])
def test_a_returned_overreaching_label_blocks_the_package(label):
    errs = _scope_agreement_errors(_econ(), {"sheet": _surface(label=label)})
    assert any("retired label" in e for e in errs), errs


# ── 2. denominator disagreement between JSON and HTML ────────────────────────

def test_a_denominator_mismatch_between_json_and_html_blocks_the_package():
    errs = _scope_agreement_errors(
        _econ(n_cons=22), {"sheet": _surface(ratio="Reflects 2 of 27")})
    assert any("payload says 2 of 22" in e for e in errs), errs


def test_a_numerator_mismatch_also_blocks_the_package():
    errs = _scope_agreement_errors(
        _econ(), {"sheet": _surface(ratio="Reflects 3 of 22")})
    assert any("Reflects 3 of 22" in e for e in errs), errs


def test_a_payload_whose_own_scope_does_not_close_blocks_the_package():
    errs = _scope_agreement_errors(_econ(n_items=2, n_not=20, n_cons=23),
                                   {"sheet": _surface()})
    assert any("does not close" in e for e in errs), errs


# ── 3. the qualified headline missing from a surface ────────────────────────

def test_a_missing_qualified_headline_blocks_the_package():
    errs = _scope_agreement_errors(_econ(),
                                   {"main report": _surface(canonical=False)})
    assert any("renders no qualified headline" in e for e in errs), errs


def test_a_surface_stating_another_headline_blocks_the_package():
    errs = _scope_agreement_errors(_econ(headline=800.0),
                                   {"sheet": _surface(headline="$1,234")})
    assert any("qualified headline ($800)" in e for e in errs), errs
    assert _scope_agreement_errors(_econ(headline=800.0),
                                   {"sheet": _surface(headline="$800")}) == []


def test_the_pooled_nmb_is_no_longer_required_as_canonical():
    """RETIRED CHECK. The gate used to refuse a surface that did not print the
    pooled reference-case NMB, calling it canonical. It is UNRESOLVED, and
    with every candidate row refused the pool is withheld (None) -- a figure
    the old check could not even format."""
    assert _scope_agreement_errors(_econ(nmb=957.0),
                                   {"sheet": _surface(nmb="111")}) == []
    assert _scope_agreement_errors(_econ(nmb=None),
                                   {"sheet": _surface(nmb="—")}) == []


def test_a_payload_without_a_reconciled_headline_is_refused():
    e = _econ()
    del e["qualified_economics"]
    errs = _scope_agreement_errors(e, {"sheet": _surface()})
    assert any("no reconciled qualified headline" in x for x in errs), errs


@pytest.mark.parametrize("field", bp._WITHHELD_TOTALS)
def test_a_payload_carrying_a_cross_item_total_is_refused(field):
    e = _econ()
    e["personal_view"][field] = 5937.0
    errs = _scope_agreement_errors(e, {"sheet": _surface()})
    assert any(f"personal_view.{field} is 5937.0" in x for x in errs), errs


def test_every_surface_is_checked_not_just_the_first():
    errs = _scope_agreement_errors(
        _econ(), {"sheet": _surface(),
                  "main report": _surface(canonical=False)})
    assert any("main report" in e for e in errs), errs
    assert not any("sheet:" in e for e in errs)


# ── the disclosure's own semantics ───────────────────────────────────────────

def test_a_missing_disclosure_on_a_monetized_arm_blocks_the_package():
    errs = _scope_agreement_errors(_econ(disc=""), {"sheet": _surface()})
    assert any("no scope_disclosure" in e for e in errs), errs


def test_a_disclosure_that_does_not_deny_person_specificity_blocks_it():
    errs = _scope_agreement_errors(
        _econ(disc="Reflects 2 of 22 modeled economic records."),
        {"sheet": _surface()})
    assert any("not a person-specific total" in e for e in errs), errs


def test_a_disclosure_asserting_person_specificity_blocks_it():
    """The inverted case: the words are present but the negation is gone."""
    errs = _scope_agreement_errors(
        _econ(disc="Reflects 2 of 22 records; this is a person-specific "
                   "total."),
        {"sheet": _surface()})
    assert any("without negating it" in e for e in errs), errs


def test_a_disclosure_that_calls_its_denominator_findings_blocks_it():
    """'of M findings' is a different and also-overreaching claim: the
    denominator includes withheld policy rows that are not findings."""
    errs = _scope_agreement_errors(
        _econ(disc="Reflects 2 of 22 findings — not a person-specific "
                   "total."),
        {"sheet": _surface()})
    assert any("as records" in e for e in errs), errs


@pytest.mark.parametrize("field", ["n_items", "n_not_monetized",
                                   "n_records_considered"])
def test_a_missing_scope_field_blocks_the_package(field):
    e = _econ()
    del e["personal_view"][field]
    errs = _scope_agreement_errors(e, {"sheet": _surface()})
    assert any(field in x for x in errs), errs


# ── the privacy layer is separate and still enforced ─────────────────────────

def test_the_privacy_scan_still_blocks_local_identity():
    assert _public_safety_scan("<p>/Users/someone/x</p>")
    assert _public_safety_scan("<p>clean</p>") == []


# ── the package text states the headline and no cross-item total ─────────────

_PROV = {"genomelens_commit_short": "abc1234", "worktree": "clean",
         "giab_sample": "HG002 / NA24385", "truth_set": "NIST GIAB v4.2.1",
         "reference_assembly": "GRCh38", "callable_region_policy": "enabled",
         "callable_bed_sha256": None, "truth_vcf_sha256": None,
         "run_date": "synthetic", "perspective": "healthcare sector",
         "willingness_to_pay": 100000.0, "analysis_horizon_years": 10.0,
         "discount_rate": 0.03}


@pytest.mark.parametrize("headline,shown", [(None, "NOT AVAILABLE"),
                                            (800.0, "$800")])
def test_the_summary_leads_with_the_qualified_headline(headline, shown):
    e = _econ(headline=headline)
    e["personal_view"]["canonical_total_expected_nmb"] = None
    e["uncertainty"] = {"psa_iterations": 0}   # as every payload carries
    md = bp._summary_md("HG002", e, {}, _PROV)
    assert f"**Qualified personal medical value: {shown}**" in md
    assert "Canonical expected NMB" not in md
    assert "per-pathway sum" not in md
    # The pooled figure is labeled with its canonical state, never bold.
    assert "| Reference-case NMB (pooled) | $957 (UNRESOLVED) |" in md
    assert "**$957**" not in md
    assert "They are not totaled" in md


def test_the_trio_table_carries_the_headline_not_a_pathway_sum():
    e = _econ(headline=None)
    row = ("HG002", "NA24385", 526, 100.0, 0, bp._pooled_money(e, "nmb"),
           "not defined", 5, "all 5 default-dependent", bp._headline_text(e),
           "")
    for text in (bp._trio_summary_md([row], "abc1234"),
                 bp._readme([row], [], "abc1234")):
        assert "| Qualified headline |" in text
        assert "| NOT AVAILABLE | $957 (UNRESOLVED) |" in text
        assert "Canonical expected NMB" not in text
        for stale in ("$4,127", "$3,588", "$539", "60% of its positive"):
            assert stale not in text, stale


def test_the_summary_never_prints_a_personal_total_even_if_handed_one():
    """The scope check refuses a payload carrying a withheld total before the
    summary is written; this pins the summary itself, so a total re-added
    there is caught even when the refusal is bypassed."""
    e = _econ(headline=None)
    e["personal_view"].update(total_health_economic_value=9223.0,
                              legacy_curated_total=9223.0)
    e["uncertainty"] = {"psa_iterations": 0}
    md = bp._summary_md("HG002", e, {}, _PROV)
    assert "9,223" not in md
