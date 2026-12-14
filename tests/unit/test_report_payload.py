# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The report payload and its consistency validator.

These tests are about *report drift*: the class of defect where every module
computes correctly and the assembled report still says two incompatible things.
They build payloads directly rather than running the pipeline, so a broken
invariant fails in a second rather than after a genome-scale run.

The validator's own first run against real fixture output produced a false
ERROR — it selected the budget-impact peak by absolute value, which reports a
year of maximum *savings* as the peak spend. That bug is pinned below, because a
validator that cries wolf gets switched off.
"""
from __future__ import annotations

import json

import pytest

from report.payload import (
    AnalysisBasis,
    ConditionResult,
    EconomicsReportPayload,
    FindingEconomics,
    PricingPath,
    ReferenceCase,
    ReportMetadata,
    TestingDecision,
    Uncertainty,
    build_report_payload,
    payload_to_json,
)
from report.validate import (
    Severity,
    errors_in,
    format_report,
    pdf_is_blocked,
    validate_payload,
)


def _checks(payload, name):
    return [f for f in validate_payload(payload) if f["check"] == name]


def _severities(payload, name):
    return {f["severity"] for f in _checks(payload, name)}


def _coherent() -> EconomicsReportPayload:
    """A payload that should raise no ERROR. λ·ΔQALY − ΔCost = 100000·0.032 + 4223."""
    return EconomicsReportPayload(
        metadata=ReportMetadata(is_synthetic=True, willingness_to_pay=100_000.0),
        reference_case=ReferenceCase(
            available=True,
            incremental_cost=-4223.0, incremental_qalys=0.032,
            nmb=7423.0, wtp=100_000.0, icer=None,
            icer_note="not defined — strategy dominates",
            dominance_status="dominant (more health, lower cost)"),
        uncertainty=Uncertainty(
            psa_available=True, psa_iterations=1500, psa_mean_nmb=7759.0,
            nmb_ci_low=1435.0, nmb_ci_high=20594.0,
            probability_cost_effective=0.9987, probability_cost_saving=0.956),
    )


# ── 1. schema construction ────────────────────────────────────────────────────

def test_empty_payload_constructs_and_validates():
    """Every section optional. A run that produced no economics must not crash
    the report; it must produce an empty payload that still serializes."""
    p = EconomicsReportPayload()
    assert p.findings == []
    assert p.reference_case.nmb == 0.0
    assert errors_in(validate_payload(p)) == []
    json.loads(payload_to_json(p))


def test_builder_tolerates_all_inputs_missing():
    p = build_report_payload(None, None, None)
    assert isinstance(p, EconomicsReportPayload)
    assert p.metadata.willingness_to_pay == 118_891.36    # the registered threshold in the price year, 2026 dollars (D-038); was 100,000.0


def test_payload_serialises_enums_as_strings():
    p = EconomicsReportPayload(
        findings=[FindingEconomics(display_name="x",
                                   pricing_path=PricingPath.VOI_PARAMETRIC)])
    blob = json.loads(payload_to_json(p))
    assert blob["findings"][0]["pricing_path"] == "voi_parametric"
    assert (blob["testing_decision"]["observed_basis"] == "observed_findings")


# ── 2. NMB identity ───────────────────────────────────────────────────────────

def test_nmb_identity_holds_on_coherent_payload():
    assert errors_in(validate_payload(_coherent())) == []


def test_nmb_identity_catches_a_broken_total():
    p = _coherent()
    p.reference_case.nmb = 9999.0
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "NMB identity" for e in errs), format_report(errs)


def test_nmb_identity_tolerates_engine_rounding():
    """The engine reports QALYs to four decimals; at a $100k threshold that is
    up to $5 of rounding on its own. A strict equality test would fire on
    correct arithmetic, so the tolerance has a floor."""
    p = _coherent()
    p.reference_case.nmb = 7423.0 - 4.0
    assert errors_in(validate_payload(p)) == []


def test_pdf_blocked_on_arithmetic_violation():
    """The consistency gate the README cites by name.

    The README states the renderer "blocks the PDF on any broken arithmetic
    identity". That was true — `pipeline.py` skips the export when the payload
    validates with an ERROR — but nothing asserted it, and the test name the
    README cited did not exist anywhere in the repository. The behavior was
    real and the citation was not, which is a worse failure than a missing
    feature: it invites a reviewer to check the one thing that will not
    check out.

    This pins the policy rather than the log line: a broken identity must set
    `pdf_is_blocked`, and a payload carrying only warnings must not, because a
    gate that also blocks on warnings would make the report unpublishable for
    reasons the model itself calls acceptable.
    """
    # A coherent payload publishes.
    coherent = _coherent()
    assert errors_in(validate_payload(coherent)) == []
    assert pdf_is_blocked(validate_payload(coherent)) is False

    # λ·ΔQALY − ΔCost no longer equals the reported NMB: the report would
    # publish a total that contradicts its own components.
    broken = _coherent()
    broken.reference_case.nmb = 9999.0
    findings = validate_payload(broken)
    assert any(f["check"] == "NMB identity" for f in errors_in(findings)), \
        format_report(findings)
    assert pdf_is_blocked(findings) is True

    # Warnings alone must never block. The committed sample carries five.
    warnings_only = [f for f in validate_payload(_coherent())
                     if f["severity"] != Severity.ERROR]
    warnings_only.append({"severity": Severity.WARNING, "check": "synthetic",
                          "detail": "not an error", "field": "x"})
    assert pdf_is_blocked(warnings_only) is False


def test_readme_replication_count_matches_the_sibling_repo():
    """The README's strongest external claim must match what that repo contains.

    It said "three peer-reviewed cohort state-transition models" for a long
    time. Both halves were wrong. The repo holds FOUR deterministic
    replications, and two of them are DARTH methods tutorials on a synthetic
    disease -- teaching models, not peer-reviewed clinical evidence. Nothing
    else in this suite reads the README, so the claim drifted for free: the
    sibling repo grew a fourth target and the number here never moved.

    Counted from the directory structure rather than from that repo's own
    README, so a stale count THERE cannot validate a stale count HERE.
    """
    import pathlib
    import re

    root = pathlib.Path(__file__).resolve().parents[2]
    sibling = root.parent / "heor-model-replication"
    if not (sibling / "replications").is_dir():
        pytest.skip("heor-model-replication is not checked out alongside")

    actual = sorted(d.name for d in (sibling / "replications").iterdir()
                    if d.is_dir() and not d.name.startswith(("_", ".")) and
                    (d / "model.py").is_file() and (d / "reference.py").is_file())
    readme = ((root / "README.md").read_text(encoding="utf-8") + "\n" + (root / "docs" / "OVERVIEW.md").read_text(encoding="utf-8"))

    words = {"one": 1, "two": 2, "three": 3, "four": 4, "five": 5, "six": 6}
    stated = {words[m.lower()] for m in re.findall(
        r"\b(one|two|three|four|five|six)\b(?=[^.|]{0,80}?"
        r"(?:published|peer-reviewed)[^.|]{0,40}?(?:cSTM|cohort state-transition))",
        readme, re.I)}
    assert stated, "expected the README to state a replication count"
    assert stated == {len(actual)}, (
        f"README claims {sorted(stated)} published cSTM(s); "
        f"{sibling} holds {len(actual)}: {actual}")

    # The genre error was the worse of the two and is the one a reader acts on.
    assert not re.search(r"peer-reviewed\s+cohort state-transition", readme, re.I), \
        "two of the four are DARTH methods tutorials on a synthetic disease; " \
        "'peer-reviewed cohort state-transition models' overstates the genre"


def test_readme_does_not_claim_this_engine_is_validated_against_published_models():
    """REGRESSION, and the most load-bearing README test here.

    The row claimed GenomeLens was "validated against published models" and
    called it "the one claim here that is not self-assessed". The only
    assertion inside THIS repository is a within-cycle-weight comparison
    against a second implementation -- no published target, and it skips on
    CI, which the row above it already admitted. So a reader could run this
    suite green and believe published models had been reproduced here.

    The distinction that must survive: the author has validated a DIFFERENT
    codebase against published models. This engine has not been.
    """
    import pathlib
    import re

    root = pathlib.Path(__file__).resolve().parents[2]
    readme = ((root / "README.md").read_text(encoding="utf-8") + "\n" + (root / "docs" / "OVERVIEW.md").read_text(encoding="utf-8"))
    for line in readme.splitlines():
        if not re.search(r"validated against published", line, re.I):
            continue
        assert re.search(r"not itself validated|different codebase|a separate repo",
                         line, re.I), (
            "a line claiming validation against published models must say, on "
            f"that same line, that it is another codebase: {line.strip()[:160]}")


def test_readme_cites_only_tests_that_exist():
    """Every test name the README cites must resolve to a real test.

    This is the check that would have caught
    `test_pdf_blocked_on_arithmetic_violation` being fictional. A repository
    whose argument is "the claims are checkable" cannot cite a test that does
    not exist, and the failure is invisible to every other test in the suite —
    nothing else reads the README.

    Names are accepted as either a test function (`def test_x`) or a test
    module (`test_x.py`), since the verification table cites both.
    """
    import pathlib
    import re

    root = pathlib.Path(__file__).resolve().parents[2]
    readme = ((root / "README.md").read_text(encoding="utf-8") + "\n" + (root / "docs" / "OVERVIEW.md").read_text(encoding="utf-8"))
    cited = sorted(set(re.findall(r"`(test_[A-Za-z0-9_]+)`", readme)))
    assert cited, "expected the README to cite test names"

    tests_dir = root / "tests"
    haystack = "\n".join(
        p.read_text(encoding="utf-8", errors="replace")
        for p in tests_dir.rglob("test_*.py"))
    modules = {p.stem for p in tests_dir.rglob("test_*.py")}
    defined = set(re.findall(r"^def (test_[A-Za-z0-9_]+)", haystack, re.M))

    missing = [n for n in cited if n not in defined and n not in modules]
    assert not missing, (
        f"README cites test name(s) that do not exist: {missing}. "
        f"Either add the test or remove the citation — a cited test that "
        f"is not there is the first thing a reviewer checks.")


# ── 3. dominance ──────────────────────────────────────────────────────────────

def test_dominance_requires_cheaper_and_better():
    p = _coherent()
    p.reference_case.incremental_cost = 500.0      # costs more
    p.reference_case.nmb = 100_000.0 * 0.032 - 500.0
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Dominance classification" for e in errs)


def test_dominance_rejects_dominated_label_on_a_winning_strategy():
    p = _coherent()
    p.reference_case.dominance_status = "dominated"
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Dominance classification" for e in errs)


def test_undefined_icer_without_a_note_warns():
    p = _coherent()
    p.reference_case.icer_note = ""
    assert Severity.WARNING in _severities(p, "ICER note")


# ── 4. net cash ───────────────────────────────────────────────────────────────

def test_net_cash_identity_per_finding():
    p = _coherent()
    p.findings = [FindingEconomics(
        display_name="APOE", pricing_path=PricingPath.CURATED_TABLE,
        medical_cost_averted=165.0, intervention_cost=100.0, net_cash=65.0)]
    assert errors_in(validate_payload(p)) == []

    p.findings[0].net_cash = 900.0
    errs = errors_in(validate_payload(p))
    assert any("Net-cash identity" in e["check"] for e in errs)


def test_health_economic_value_is_not_net_cash():
    """The two must stay distinct: one is money, the other includes health
    monetized at the threshold. Conflating them is the "your genome is worth $X"
    error the report is meant to avoid."""
    f = FindingEconomics(medical_cost_averted=84.0, intervention_cost=65.0,
                         net_cash=19.0, monetized_qaly_value=5607.0,
                         health_economic_value=5626.0)
    assert f.net_cash != f.health_economic_value
    assert f.health_economic_value == pytest.approx(
        f.net_cash + f.monetized_qaly_value)


# ── 5/6. pooling and the risk cap ─────────────────────────────────────────────

def test_pooling_must_reduce_never_inflate():
    p = _coherent()
    p.corrections.naive_cost_averted = 14692.0
    p.corrections.pooled_cost_averted = 5468.0
    assert errors_in(validate_payload(p)) == []

    p.corrections.pooled_cost_averted = 20000.0
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Pooling direction" for e in errs)


def test_adherence_cannot_exceed_trial_efficacy():
    p = _coherent()
    p.condition_results = [ConditionResult(
        condition="Pathogenic Carrier Screening", n_contributing_findings=3,
        naive_additive_rrr=0.94, pooled_efficacy_rrr=0.52,
        adherence_adjusted_rrr=0.36, adherence=0.65)]
    assert errors_in(validate_payload(p)) == []

    p.condition_results[0].adherence_adjusted_rrr = 0.80
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Adherence direction" for e in errs)


def test_pooled_efficacy_cannot_exceed_naive_sum():
    p = _coherent()
    p.condition_results = [ConditionResult(
        condition="X", n_contributing_findings=2, naive_additive_rrr=0.40,
        pooled_efficacy_rrr=0.55, adherence_adjusted_rrr=0.30, adherence=0.6)]
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Pooling direction" for e in errs)


def test_baseline_risk_and_adherence_must_be_probabilities():
    p = _coherent()
    p.condition_results = [ConditionResult(condition="X", baseline_risk=1.4,
                                           adherence=2.0)]
    errs = errors_in(validate_payload(p))
    assert sum(1 for e in errs if e["check"] == "Probability range") == 2


# ── 7. the WGS separation, which is the point of the exercise ─────────────────

def _wgs_payload() -> EconomicsReportPayload:
    p = _coherent()
    p.findings = [
        FindingEconomics(finding_id="a", display_name="predicted-pathogenic 17",
                         pricing_path=PricingPath.VOI_PARAMETRIC,
                         health_economic_value=2341.0, is_wgs_only=True),
        FindingEconomics(finding_id="b", display_name="predicted-pathogenic 12",
                         pricing_path=PricingPath.VOI_PARAMETRIC,
                         health_economic_value=1134.0, is_wgs_only=True),
    ]
    p.testing_decision = TestingDecision(
        incremental_chip_to_wgs_cost=200.0,
        prospective_expected_yield=0.018,
        prospective_number_needed_to_sequence=56,
        prospective_value_per_finding=25189.0,
        prospective_gross_expected_value=491.0,
        prospective_net_expected_value=291.0,
        observed_wgs_only_findings=2,
        observed_wgs_only_value=3475.0)
    return p


def test_observed_and_prospective_wgs_coexist_without_error():
    """The fixture genome is the case where both are non-zero. Neither
    suppresses the other, and the coexistence is recorded as INFO so the
    renderer is obliged to explain it."""
    p = _wgs_payload()
    assert errors_in(validate_payload(p)) == []
    assert Severity.INFO in _severities(p, "WGS basis coexistence")


def test_observed_wgs_value_must_be_a_sum_over_observed_findings():
    """The contamination guard. If a future change sources the observed figure
    from the population prior, the reconstruction stops matching and this
    fires."""
    p = _wgs_payload()
    p.testing_decision.observed_wgs_only_value = 491.0   # the prospective number
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "WGS observed value contamination" for e in errs)


def test_no_observed_findings_means_no_observed_value():
    p = _wgs_payload()
    p.findings = []
    p.testing_decision.observed_wgs_only_findings = 0
    p.testing_decision.observed_wgs_only_value = 3475.0
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "WGS observed value contamination" for e in errs)


def test_observed_count_must_match_the_findings_present():
    p = _wgs_payload()
    p.testing_decision.observed_wgs_only_findings = 5
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "WGS observed count" for e in errs)


def test_prospective_net_is_gross_minus_incremental_cost():
    p = _wgs_payload()
    p.testing_decision.prospective_net_expected_value = 450.0
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Prospective WGS identity" for e in errs)


def test_number_needed_to_sequence_matches_its_yield():
    p = _wgs_payload()
    p.testing_decision.prospective_number_needed_to_sequence = 12
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Number needed to sequence" for e in errs)


def test_wgs_basis_tags_cannot_be_swapped():
    p = _wgs_payload()
    p.testing_decision.prospective_basis = AnalysisBasis.OBSERVED_FINDINGS
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "WGS basis tagging" for e in errs)


# ── 8. budget impact ──────────────────────────────────────────────────────────

def _budget_rows():
    return [{"year": 1, "pmpm": 0.1167, "net_budget_impact": 1_400_000},
            {"year": 2, "pmpm": 0.1080, "net_budget_impact": 1_296_000},
            {"year": 3, "pmpm": -0.0133, "net_budget_impact": -160_000},
            {"year": 4, "pmpm": -0.0827, "net_budget_impact": -992_000},
            {"year": 5, "pmpm": -0.1633, "net_budget_impact": -1_960_000}]


def test_peak_budget_impact_is_the_highest_spend_not_the_largest_magnitude():
    """REGRESSION. The validator's first version selected the peak by absolute
    value and flagged correct engine output as an error: once a program turns
    cost-saving, the final year has the largest magnitude and the smallest
    budget impact. Peak means worst year for the payer."""
    p = _coherent()
    p.advanced.budget_impact = {"available": True, "rows": _budget_rows(),
                                "peak_pmpm": 0.1167, "peak_year": 1}
    assert errors_in(validate_payload(p)) == []


def test_peak_pmpm_mismatch_is_an_error():
    p = _coherent()
    p.advanced.budget_impact = {"available": True, "rows": _budget_rows(),
                                "peak_pmpm": 0.05, "peak_year": 1}
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Budget-impact peak" for e in errs)


def test_peak_year_mismatch_is_an_error():
    p = _coherent()
    p.advanced.budget_impact = {"available": True, "rows": _budget_rows(),
                                "peak_pmpm": 0.1167, "peak_year": 4}
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Budget-impact peak year" for e in errs)


# ── the Markov cross-check must not become the headline ───────────────────────

def test_markov_flagged_as_reference_case_is_an_error():
    p = _coherent()
    p.structural_crosscheck.available = True
    p.structural_crosscheck.is_reference_case = True
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Structural cross-check misclassified" for e in errs)


def test_large_markov_divergence_warns_but_does_not_block():
    p = _coherent()
    p.structural_crosscheck.available = True
    p.structural_crosscheck.markov_qaly_gain = 0.436     # 13.6x the reference
    assert errors_in(validate_payload(p)) == []
    assert Severity.WARNING in _severities(p, "Structural cross-check divergence")


# ── differences that are correct ──────────────────────────────────────────────

def test_deterministic_and_psa_nmb_differ_without_being_an_error():
    p = _coherent()
    assert p.reference_case.nmb != p.uncertainty.psa_mean_nmb
    assert errors_in(validate_payload(p)) == []
    assert Severity.INFO in _severities(p, "Deterministic vs probabilistic NMB")


def test_per_finding_and_pooled_totals_differ_without_being_an_error():
    p = _coherent()
    p.findings = [FindingEconomics(display_name="a",
                                   pricing_path=PricingPath.VOI_PARAMETRIC,
                                   canonical_expected_nmb=5626.0)]
    p.condition_results = [ConditionResult(condition="c", nmb=1516.0)]
    assert errors_in(validate_payload(p)) == []
    assert Severity.INFO in _severities(p, "Per-finding vs pooled totals")


def test_retained_curated_figure_is_reported_as_audit_not_as_a_rival_nmb():
    """After canonicalization a pathway carries ONE value. The curated figure
    survives only as an audit field, and a large divergence is INFO — worth
    explaining, not a defect, because the two quantities are different."""
    p = _coherent()
    p.findings = [FindingEconomics(
        display_name="PTPN22 R620W carrier",
        economic_pathway_id="pgx:ptpn22:screening:autoimmune",
        pathway_id_is_legacy=False,
        pricing_path=PricingPath.VOI_PARAMETRIC,
        canonical_expected_nmb=2509.0,
        economic_value_basis="parametric_expected_nmb",
        legacy_curated_value=5800.0,
        legacy_curated_value_basis="curated_prevalence_weighted_mixture")]
    assert errors_in(validate_payload(p)) == []
    assert Severity.INFO in _severities(p, "Legacy curated value diverges")


def test_canonical_records_on_legacy_identifiers_are_flagged():
    p = _coherent()
    p.findings = [FindingEconomics(
        display_name="APOE e4 carrier",
        economic_pathway_id="legacy:apoe:apoe_e4_carrier",
        pathway_id_is_legacy=True,
        pricing_path=PricingPath.VOI_PARAMETRIC,
        canonical_expected_nmb=3514.0)]
    assert errors_in(validate_payload(p)) == []
    assert Severity.WARNING in _severities(
        p, "Canonical records on legacy identifiers")


def test_unstandardized_findings_are_reported_not_hidden():
    p = _coherent()
    p.findings = [FindingEconomics(
        display_name="1 actionable wellness variant(s)", is_monetized=True,
        canonical_expected_nmb=None, legacy_curated_value=1767.0)]
    assert errors_in(validate_payload(p)) == []
    assert Severity.WARNING in _severities(
        p, "Findings without a standardized value")


# ── unmonetized, hypothetical, synthetic ──────────────────────────────────────

def test_unmonetized_findings_are_kept_not_dropped():
    p = EconomicsReportPayload(findings=[
        FindingEconomics(display_name="Reproductive genetics",
                         is_monetized=False,
                         reason_not_monetized="no proven intervention"),
        FindingEconomics(display_name="APOE", is_monetized=True,
                         health_economic_value=550.0)])
    assert len(p.unmonetized_findings) == 1
    assert p.unmonetized_findings[0].reason_not_monetized
    assert len(p.monetized_findings) == 1


def test_unmonetized_finding_contributes_no_value():
    f = FindingEconomics(display_name="x", is_monetized=False)
    assert f.health_economic_value == 0.0
    assert f.net_cash == 0.0


def test_hypothetical_findings_are_flagged_distinctly_from_unmonetized():
    """Awareness findings can carry a modeled value; not-monetized ones carry
    none. They are different states and the schema keeps them separate."""
    aware = FindingEconomics(display_name="a", is_monetized=True,
                             is_hypothetical_or_awareness=True,
                             health_economic_value=174.0)
    assert aware.is_monetized and aware.is_hypothetical_or_awareness


def test_synthetic_labelling_comes_from_metadata_not_prose():
    p = build_report_payload(None, None, None,
                             metadata={"is_synthetic": True,
                                       "input_label": "synthetic_wgs.vcf"})
    assert p.metadata.is_synthetic is True
    assert p.metadata.input_label == "synthetic_wgs.vcf"
    assert build_report_payload(None, None, None).metadata.is_synthetic is False


def test_provenance_floor_breach_is_an_error():
    # The fixture used 74.2%, which became the LIVE value when the floor moved
    # to 74% — so it stopped being a breach and the test would have passed for
    # the wrong reason. Pinned below the floor rather than at it.
    p = _coherent()
    p.provenance.registry_n_parameters = 66
    p.provenance.registry_pct_sourced = 65.0      # below the 68% floor (decision D-045; it was 70.0 under the 75% floor)
    errs = errors_in(validate_payload(p))
    assert any(e["check"] == "Registry provenance floor" for e in errs)

    # And the live value must NOT breach, or the sample cannot be published.
    # READ FROM THE REGISTRY, not copied. This held a hardcoded 74.2% / 66
    # parameters — the live values at the time — so when sourcing work moved
    # the registry to 76.1% / 71 and the floor was restored to 75%, the stale
    # copy became a breach and failed a test that was meant to assert the
    # opposite. A fixture that mirrors a live value goes stale the moment the
    # value it mirrors improves.
    from econ import params as _ep
    live = [x for x in _ep._REGISTRY]
    n_sourced = sum(1 for x in live if x.tier != "assumption")
    ok = _coherent()
    ok.provenance.registry_n_parameters = len(live)
    ok.provenance.registry_pct_sourced = round(100.0 * n_sourced / len(live), 1)
    assert not [e for e in errors_in(validate_payload(ok))
                if e["check"] == "Registry provenance floor"], (
        f"the live registry ({ok.provenance.registry_pct_sourced}% sourced) "
        f"breaches its own floor; the sample cannot be published")


def test_two_provenance_denominators_are_reported_not_merged():
    p = _coherent()
    p.provenance.registry_pct_sourced = 75.4
    p.provenance.registry_n_parameters = 65
    p.provenance.model_pct_resolvable = 46.9
    p.provenance.model_n_total_known = 382
    info = _checks(p, "Two provenance denominators")
    assert info and "65" in info[0]["detail"] and "382" in info[0]["detail"]


# ── the builder against real engine output ────────────────────────────────────

def test_builder_maps_curated_keys_that_actually_exist():
    """REGRESSION. The first builder read `value` and `cost` from the personal
    sheet; the real keys are `avoided` and `intervention`, so every per-finding
    cash figure silently came through as zero and the net-cash identity check
    passed vacuously."""
    personal = {"items": [{"category": "Carrier Screening",
                           "finding": "PTPN22 R620W carrier",
                           "avoided": 84, "qaly": 0.07, "qaly_value": 5607,
                           "intervention": 65, "net": 5626,
                           "confidence": "moderate", "adherence": 0.65,
                           "pool_target": "topic:autoimmune"}]}
    p = build_report_payload(None, None, personal)
    f = p.findings[0]
    assert f.medical_cost_averted == 84.0
    assert f.intervention_cost == 65.0
    assert f.net_cash == 19.0
    assert f.monetized_qaly_value == 5607.0
    assert f.health_economic_value == 5626.0
    assert f.pool_target == "topic:autoimmune"
    assert errors_in(validate_payload(p)) == []


# ── canonicalization: one dollar figure per pathway ───────────────────────────

def test_canonical_value_is_the_parametric_expected_nmb():
    """Registry-backed parametric NMB is canonical because it decomposes into
    explicit probabilities, effect sizes and costs, participates in the PSA, and
    responds to willingness-to-pay. The curated figure does none of those."""
    voi = {"nmb_rows": [{"label": "CYP2C19 IM (clopidogrel)",
                         "economic_pathway_id": "pgx:cyp2c19:clopidogrel:mace",
                         "confidence": "high", "nmb": 490,
                         "dcost_averted": 300, "dqaly": 0.002}]}
    personal = {"items": [{"finding": "Avoid clopidogrel non-response",
                           "economic_pathway_id": "pgx:cyp2c19:clopidogrel:mace",
                           "avoided": 23, "intervention": 100, "qaly": 0.05,
                           "qaly_value": 4529, "net": 4452,
                           "confidence": "high"}]}
    p = build_report_payload(None, voi, personal)
    assert len(p.findings) == 1, "one pathway must produce one record"
    f = p.findings[0]
    assert f.canonical_expected_nmb == 490.0
    assert f.economic_value_basis == "parametric_expected_nmb"
    assert f.legacy_curated_value == 4452.0
    assert f.legacy_curated_value_basis == "curated_prevalence_weighted_mixture"


def test_parametric_finding_splits_its_nmb_into_cash_and_monetized_health():
    """net_cash + monetized_qaly_value == canonical_expected_nmb.

    `monetized_qaly_value` was declared on FindingEconomics and assigned on the
    personal-view and curated paths only — never on the parametric one. So every
    costed finding in every report published $0 of monetized health beside an
    NMB that already contained it, and a reader adding up the printed columns
    got a different number from the printed total. Factor V Leiden, from a real
    run: $2,579 averted, $500 to act, $2,079 of cash, $2,273 of NMB — and the
    $194 gap, which is 0.00194 QALYs at the $100,000 threshold, shown as zero.

    The engine defines the row as `nmb = dqaly * wtp + dcost - interv`
    (`_finding_nmb`, econ/value_of_information.py), so this identity is exact by
    construction and the field is a decomposition, never an addition.
    """
    voi = {"wtp_base": 100_000.0,
           "nmb_rows": [{"label": "Factor V Leiden",
                         "economic_pathway_id": "clin:f5:vte",
                         "confidence": "moderate", "gene": "F5",
                         "condition": "Pathogenic",
                         "dcost_averted": 2579, "intervention_charged": 500,
                         "dqaly": 0.00194, "nmb": 2273}]}
    p = build_report_payload(None, voi, None)
    f = p.findings[0]
    assert f.pricing_path is PricingPath.VOI_PARAMETRIC
    assert f.economic_value_basis == "parametric_expected_nmb"

    # The health half is populated at the threshold the payload declares, not
    # at a constant baked in beside it.
    assert p.metadata.willingness_to_pay == 100_000.0
    assert f.monetized_qaly_value == pytest.approx(
        f.expected_qaly_gain * p.metadata.willingness_to_pay)
    assert f.monetized_qaly_value == pytest.approx(194.0, abs=1.0)

    # The identity itself. Tolerance is $2: the engine independently rounds
    # nmb, dcost_averted and intervention_charged to whole dollars and dqaly to
    # 5 dp, and 5e-6 QALYs is $0.50 at this threshold.
    assert f.net_cash == pytest.approx(2079.0)
    assert (f.net_cash + f.monetized_qaly_value) == pytest.approx(
        f.canonical_expected_nmb, abs=2.0)

    # NOTHING WAS ADDED. Both totals must be exactly what the engine reported;
    # this field names a component of a figure that was already correct, and a
    # change in either total means the decomposition was implemented as a sum.
    assert f.canonical_expected_nmb == 2273.0
    assert f.health_economic_value == 2273.0
    assert errors_in(validate_payload(p)) == []


def test_curated_value_never_carries_a_generic_economic_label():
    """It is neither a gross event value nor an expected NMB: outcome_value is
    already p_rx x p_adr x rrr x adr_cost, and the curated path then multiplies
    it — and the QALY — by genotype prevalence."""
    p = build_report_payload(
        None, {"nmb_rows": [{"label": "x", "economic_pathway_id": "pgx:a:b:c",
                             "nmb": 10}]},
        {"items": [{"finding": "y", "economic_pathway_id": "pgx:a:b:c",
                    "net": 999}]})
    basis = p.findings[0].legacy_curated_value_basis
    assert basis == "curated_prevalence_weighted_mixture"
    assert basis not in ("nmb", "net_value", "economic_value")


def test_unmapped_curated_finding_gets_null_not_an_invented_value():
    p = build_report_payload(None, None, {"items": [
        {"finding": "1 actionable wellness variant(s)", "net": 1767,
         "avoided": 362, "intervention": 105, "confidence": "low"}]})
    f = p.findings[0]
    assert f.canonical_expected_nmb is None
    assert f.economic_value_basis == "not_yet_standardized"
    assert f.legacy_curated_value == 1767.0
    assert f.display_name, "the genomic finding must still render"


def test_findings_sort_by_canonical_with_nulls_last():
    p = build_report_payload(None, {"nmb_rows": [
        {"label": "lo", "economic_pathway_id": "pgx:a:b:c", "nmb": 90,
         "confidence": "high"},
        {"label": "hi", "economic_pathway_id": "pgx:d:e:f", "nmb": 490,
         "confidence": "high"}]},
        {"items": [{"finding": "unstd", "net": 5000, "confidence": "high"}]})
    ordered = [f for _g, items in p.findings_page_groups() for f in items]
    vals = [f.canonical_expected_nmb for f in ordered]
    assert vals[0] == 490.0 and vals[1] == 90.0
    assert vals[-1] is None, "unstandardized findings sort last, never dropped"


def test_clinical_grouping_outranks_dollar_value():
    """A low-confidence finding must not outrank a high-confidence prescribing
    finding on the strength of a modeled dollar estimate."""
    p = build_report_payload(None, {"nmb_rows": [
        {"label": "CYP2C19 IM", "economic_pathway_id": "pgx:cyp2c19:c:mace",
         "nmb": 90, "confidence": "high"},
        {"label": "wellness thing", "economic_pathway_id": "well:x",
         "nmb": 9000, "confidence": "low"}]})
    groups = dict(p.findings_page_groups())
    assert "CYP2C19 IM" in [f.display_name
                            for f in groups["Medication & prescribing"]]
    assert "wellness thing" in [
        f.display_name for f in groups["Lower-confidence & exploratory"]]
    first_group = p.findings_page_groups()[0][0]
    assert first_group == "Medication & prescribing"


def test_mthfr_stays_negative_under_current_parametric_assumptions():
    p = build_report_payload(None, {"nmb_rows": [
        {"label": "Folate Metabolism (MTHFR)",
         "economic_pathway_id": "legacy:mthfr:folate", "nmb": -216,
         "dcost_averted": 219, "confidence": "low"}]}, None)
    assert p.findings[0].canonical_expected_nmb == -216.0


def test_pooled_reference_case_is_untouched_by_canonicalisation():
    voi = {"pooled_economics": {"available": True, "cea": {"inmb": 7410, "incremental_cost": -4223,
                                        "incremental_qaly": 0.0319,
                                        "wtp": 100000}},
           "nmb_rows": [{"label": "a", "economic_pathway_id": "pgx:a:b:c",
                         "nmb": 490}]}
    p = build_report_payload(None, voi, {"items": [
        {"finding": "a", "economic_pathway_id": "pgx:a:b:c", "net": 4452}]})
    assert p.reference_case.nmb == 7410.0


def test_per_finding_canonical_values_do_not_sum_to_the_reference_case():
    """Standalone expected values are not additive; the reference case pools
    overlapping signals first. No pro-rata allocation is invented to force
    agreement."""
    voi = {"pooled_economics": {"available": True, "cea": {"inmb": 7410, "wtp": 100000,
                                        "incremental_qaly": 0.0319,
                                        "incremental_cost": -4223}},
           "nmb_rows": [{"label": "a", "economic_pathway_id": "p:a", "nmb": 3514},
                        {"label": "b", "economic_pathway_id": "p:b", "nmb": 2509}]}
    p = build_report_payload(None, voi, None)
    assert sum(f.canonical_expected_nmb or 0 for f in p.findings) != p.reference_case.nmb


# ── identifiers ───────────────────────────────────────────────────────────────

def test_pathway_ids_are_semantic_not_slugified_display_text():
    from econ import identity as ident
    pid = ident.economic_pathway_id(kind="pgx", gene="CYP2C19",
                                    drug="clopidogrel", condition="mace")
    assert pid == "pgx:cyp2c19:clopidogrel:mace"
    assert ident.economic_pathway_id(
        kind="pgx", gene="SLCO1B1", drug="simvastatin",
        condition="myopathy") == "pgx:slco1b1:simvastatin:myopathy"


def test_display_wording_changes_do_not_move_a_semantic_id():
    """The whole point of not slugifying display text."""
    from econ import identity as ident
    a = ident.economic_pathway_id(kind="pgx", gene="CYP2C19",
                                  drug="clopidogrel", condition="mace")
    b = ident.economic_pathway_id(kind="pgx", gene="CYP2C19",
                                  drug="clopidogrel", condition="mace")
    assert a == b
    assert ident.finding_id(kind="pgx", gene="CYP2C19",
                            phenotype="Intermediate Metabolizer (IM)") == \
           ident.finding_id(kind="pgx", gene="CYP2C19",
                            phenotype="intermediate metabolizer")


def test_legacy_ids_are_flagged_as_such():
    from econ import identity as ident
    legacy = ident.legacy_pathway_id("Some finding text", "Category")
    assert ident.is_legacy(legacy)
    assert not ident.is_legacy("pgx:cyp2c19:clopidogrel:mace")


def test_pgx_extractor_emits_semantic_not_legacy_ids():
    from econ.health_economics import _pgx_findings
    rows = _pgx_findings({"CYP2C19": {"phenotype": "Intermediate Metabolizer (IM)"}})
    assert rows[0]["economic_pathway_id"] == "pgx:cyp2c19:clopidogrel:mace"
    assert rows[0]["pathway_id_is_legacy"] is False


# ── confidence vocabulary ─────────────────────────────────────────────────────

def test_unrecognised_confidence_is_normalized_for_display_and_flagged():
    """The novel-variants module emits "higher" for its most confident
    predictions; _CONFIDENCE_CONC has no such key, so the PSA silently gives it
    the moderate concentration."""
    p = build_report_payload(None, {"nmb_rows": [
        {"label": "predicted-pathogenic 17:7674220", "economic_pathway_id": "v:1",
         "nmb": 2341, "confidence": "higher"}]}, None)
    f = p.findings[0]
    assert f.evidence_confidence == "high"
    assert f.raw_evidence_confidence == "higher"
    assert Severity.WARNING in _severities(p, "Unrecognized confidence vocabulary")


# ── budget metric rename ──────────────────────────────────────────────────────

def test_budget_validator_reads_the_explicit_name():
    p = _coherent()
    p.advanced.budget_impact = {
        "available": True, "rows": _budget_rows(),
        "maximum_budget_burden_pmpm": 0.1167, "maximum_budget_burden_year": 1}
    assert errors_in(validate_payload(p)) == []


def test_budget_validator_still_accepts_the_legacy_name():
    p = _coherent()
    p.advanced.budget_impact = {"available": True, "rows": _budget_rows(),
                                "peak_pmpm": 0.1167, "peak_year": 1}
    assert errors_in(validate_payload(p)) == []


def test_readme_quantitative_claims_match_the_current_commit():
    """Every counted figure on the README recomputed and compared.

    Three separate figures drifted in one day: "47% of ~380" when the truth was
    41% of 317, then 41% of 317 when a table moved and it became 43.8% of 306,
    and "twenty-one finding sources" when there were twenty-two. Each was true
    when written. A number that was true three weeks ago and is not true now is
    worse than no number, because it is the claim a reviewer checks first.

    Hand-correcting them is what produced the drift. This recomputes each from
    the code and fails when the page and the model disagree, which is the only
    mechanism that survives someone adding a parameter on a Friday.
    """
    import csv
    import pathlib
    import re

    from econ import params as ep
    from econ import value_of_information as voi

    root = pathlib.Path(__file__).resolve().parents[2]
    # Whitespace-normalized: the README is hard-wrapped prose, so a figure and
    # its unit routinely straddle a line break. A drift check that fails on
    # reflow gets disabled, and a disabled check is how the figures drifted.
    readme = " ".join(((root / "README.md").read_text(encoding="utf-8") + "\n"
                       + (root / "docs" / "OVERVIEW.md").read_text(encoding="utf-8")).split())   # the front page and the full overview it links

    # 1. registry provenance: the registry the reports print the share of. `PARAMS` also indexes the cohort simulator's scenario
    # inputs (A9), which are registered apart from it and are not part of the printed share, so count from the burden itself.
    burden = ep.assumption_burden()
    n_reg, n_srcd = burden["n_parameters"], burden["n_published"] + burden["n_derived"]
    pct_reg = 100.0 * n_srcd / n_reg
    assert f"**{n_srcd} of {n_reg}**" in readme or \
           f"**{n_srcd} of {n_reg} ({pct_reg:.1f}%)**" in readme, (
        f"README registry provenance is stale: model says {n_srcd} of {n_reg} "
        f"({pct_reg:.1f}%)")
    assert f"{pct_reg:.1f}%" in readme, f"registry pct stale: {pct_reg:.1f}%"

    # 2. curated-table provenance
    a = ep.audit_curated_tables()
    assert f"{a['n_resolvable']} of {a['n_params']}" in readme, (
        f"README curated provenance is stale: model says "
        f"{a['n_resolvable']} of {a['n_params']} ({a['pct_resolvable']}%)")
    assert f"{a['pct_resolvable']}%" in readme, (
        f"curated pct stale: {a['pct_resolvable']}%")

    # 3. finding-source count, and how many route onto the cardiometabolic anchor
    he_src = (root / "econ" / "totals" / "health_economics.py").read_text(encoding="utf-8")
    cats = sorted(set(re.findall(r'source="([^"]+)"', he_src)))
    n_cad = len([c for c in cats if voi._classify_category(c, "")[1] == "CAD"])
    words = {21: "Twenty-one", 22: "Twenty-two", 23: "Twenty-three",
             24: "Twenty-four", 25: "Twenty-five"}
    assert f"{words.get(len(cats), len(cats))} finding sources" in readme, (
        f"README finding-source count is stale: {len(cats)} sources")
    nwords = {5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine"}
    assert f"{nwords.get(n_cad, n_cad)} route" in readme, (
        f"README CAD-routing count is stale: {n_cad} route onto CAD")

    # 4. CPIC drug count
    with (root / "data" / "cpic_drugs_batch1.csv").open() as fh:
        n_cpic = len(list(csv.DictReader(fh)))
    assert f"{n_cpic} drugs" in readme, f"CPIC count stale: {n_cpic}"

    # 5. the PSA sentence, against the committed payload it describes
    payload = json.loads(
        (root / "docs" / "samples" / "econ-payload-sample.json")
        .read_text(encoding="utf-8"))
    u = payload["uncertainty"]
    n_it = int(u.get("psa_iterations") or 0)
    if not n_it:   # SAMPLES-01: the committed sample ran no PSA, so the README gives the form of the sentence, not a count
        assert "in N of M" in readme, "README PSA sentence quotes a count the committed payload does not have"
        return
    n_ce = round(float(u["probability_cost_effective"]) * n_it)
    assert f"{n_ce:,} of {n_it:,} simulations" in readme, (
        f"README PSA sentence is stale: committed payload says {n_ce:,} of "
        f"{n_it:,}")


def test_curated_table_discovery_finds_a_newly_added_table():
    """A table must not be able to leave the provenance audit by moving.

    Discovery used to be name-suffix matching over `health_economics` alone.
    When the gene table moved into `econ.gene_anchors` the suffix stopped
    matching, 51 curated figures silently left the audit, and reported coverage
    ROSE — because the denominator shrank. A provenance metric that improves by
    losing sight of its own inputs is worse than no metric.

    This asserts discovery picks up a table that was not there when the
    discovery function was written.
    """
    from econ import health_economics as he
    from econ import params as ep

    found = dict(ep._curated_tables(he))
    # The relocated table is discovered from its new module.
    assert "GENE_ANCHORS" in found, (
        "gene_anchors.GENE_ANCHORS is not discovered by the provenance audit; "
        "its citations are invisible to the coverage figure")
    assert found["GENE_ANCHORS"], "GENE_ANCHORS discovered but empty"

    # A table added to health_economics after the fact is discovered too.
    sentinel = {"X": {"cost": 1, "src": "Sentinel et al. (2026) Nature"}}
    he._SENTINEL_ECONOMICS = sentinel
    try:
        assert "_SENTINEL_ECONOMICS" in dict(ep._curated_tables(he))
        assert ep.count_unregistered_parameters() > 0
    finally:
        del he._SENTINEL_ECONOMICS


def test_chip_and_wgs_summaries_are_distinguishable():
    """The chip/whole-genome contrast is a reported economic result.

    "What does sequencing add over an array" is the question page 7 answers,
    and it used to be answered with one real artifact plus a population
    average. `make_econ_sample.py --profiles` runs both committed inputs and
    reports the marginal figure directly. This pins the two quantities that a
    reader is most likely to conflate.
    """
    import importlib.util
    import pathlib

    root = pathlib.Path(__file__).resolve().parents[2]
    spec = importlib.util.spec_from_file_location(
        "_mk", root / "scripts" / "make_econ_sample.py")
    mk = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mk)

    assert hasattr(mk, "emit_profiles")
    assert hasattr(mk, "_summarise")

    # A chip payload reports no sequencing-only findings, by construction.
    chip = {"metadata": {"input_type": "chip"},
            "reference_case": {"nmb": 3367.0, "incremental_qalys": 0.0044,
                               "incremental_cost": -2931.0},
            "findings": [{"is_monetized": True}],
            "testing_decision": {"observed_wgs_only_findings": 0,
                                 "observed_wgs_only_value": 0.0}}
    s = mk._summarise(chip)
    assert s["input_type"] == "chip"
    assert s["observed_wgs_only_findings"] == 0
    assert s["observed_wgs_only_value"] == 0.0

    # And the two quantities are separate fields, so the report cannot present
    # the marginal figure as though it were the sequencing-only total.
    wgs = {"metadata": {"input_type": "wgs"},
           "reference_case": {"nmb": 21343.0, "incremental_qalys": 0.082,
                              "incremental_cost": -13146.0},
           "findings": [{"is_monetized": True}],
           "testing_decision": {"observed_wgs_only_findings": 4,
                                "observed_wgs_only_value": 6340.0}}
    w = mk._summarise(wgs)
    marginal = w["nmb"] - s["nmb"]
    assert marginal != w["observed_wgs_only_value"], (
        "the marginal value of sequencing and the sequencing-only total are "
        "different quantities; a test that let them coincide would not catch "
        "one being printed for the other")


def test_an_action_is_never_published_as_a_finding():
    """The blocker: monetized findings reappeared as unvaluable duplicates.

    `clinical_benefit` led the label precedence on the not-monetized path, so a
    record that reached the curated valuation step without prevalence/cost was
    published under the name of its own action. The sample carried 23 of these
    against 8 genuinely unvaluable findings: BRCA1 was valued at $18,808 for
    "Enhanced screening + risk-reducing surgery option" while that same string
    appeared four pages earlier as a finding the report could not value.
    """
    from report.payload import build_report_payload
    from report.validate import validate_payload

    p = build_report_payload(
        None,
        {"nmb_rows": [{"label": "BRCA1 pathogenic variant",
                       "economic_pathway_id": "clinvar:brca1:breastovarian",
                       "action": "Enhanced screening + risk-reducing surgery",
                       "confidence": "high", "gene": "BRCA1",
                       "nmb": 18808, "dcost_averted": 17412, "dqaly": 0.019,
                       "intervention_charged": 2000, "wgs_only": False}]},
        {"not_monetized": [{
            "finding": "Enhanced screening + risk-reducing surgery.",
            # Same gene: the check requires it, because the defect is one
            # source record reaching two paths. A trailing period is added
            # deliberately — exact string equality was defeated by punctuation
            # alone, so the normalization is part of what is under test.
            "gene": "BRCA1",
            "category": "Unvaluable — incomplete economics",
            "reason": "reached the valuation step without cost",
            "withheld_by_policy": False}]},
    )
    names = [f.display_name for f in p.findings]
    assert "Enhanced screening + risk-reducing surgery." in names, (
        "fixture must reproduce the defect before the check is exercised")
    errs = [f for f in validate_payload(p) if f["severity"] == "ERROR"]
    assert any("Action published as a finding" in f["check"] for f in errs), (
        f"an action published as its own finding must be an ERROR; got {errs}")


def test_an_incomplete_record_is_not_a_withheld_one():
    """A missing input is a data gap; NOT_VALUED is a policy refusal.

    Reading any stated reason as a refusal made the withheld-vs-priced check
    report four false contradictions on PGx genes, where one drug's finding is
    priced and a DIFFERENT drug's record for the same gene is incomplete.
    """
    from report.payload import build_report_payload
    from report.validate import validate_payload

    p = build_report_payload(
        None,
        {"nmb_rows": [{"label": "CYP2C19 IM (clopidogrel)",
                       "economic_pathway_id": "pgx:cyp2c19:clopidogrel",
                       "confidence": "high", "gene": "CYP2C19", "nmb": 490,
                       "dcost_averted": 500, "dqaly": 0.001,
                       "intervention_charged": 10, "wgs_only": False}]},
        {"not_monetized": [{
            "finding": "CYP2C19 — top-drug actionable (amitriptyline)",
            "gene": "CYP2C19", "economic_pathway_id": "pgx:cyp2c19",
            "reason": "reached the valuation step without cost",
            "withheld_by_policy": False}]},
    )
    errs = [f for f in validate_payload(p) if f["severity"] == "ERROR"]
    assert not any("Withheld finding priced" in f["check"] for f in errs), (
        f"an incomplete record is not a withheld one; got {errs}")


def test_an_unvaluable_row_is_named_by_its_finding_not_its_action():
    """The upstream half of the blocker, tested at the source.

    `_econ_record`'s label precedence put `clinical_benefit` first, so a record
    that reached the curated valuation step without `cost` was published under
    the name of its own action. Asserted here rather than only at the validator
    because the validator catches the contradiction while this catches the
    cause: if precedence regresses, this fails first and names the reason.
    """
    from econ.health_economics import analyze_personal_economics

    r = analyze_personal_economics({"findings_with_economics": [{
        "finding": "BRCA1 pathogenic variant (heterozygous)",
        "clinical_benefit": "Enhanced screening + risk-reducing surgery option",
        "category": "Risk & prevention", "confidence": "high",
        "outcome_value": 100_000, "prevalence": 0.001, "cost": None,
        "gene": "BRCA1", "economic_pathway_id": "clinvar:brca1:breastovarian",
    }]})
    rows = r.get("not_monetized") or []
    assert rows, "a record missing cost must be reported, not dropped"
    row = rows[0]
    assert row["finding"] == "BRCA1 pathogenic variant (heterozygous)", (
        f"named by its action instead of itself: {row['finding']!r}")
    # Identity has to travel with it, or the payload cannot tell this row and a
    # priced row apart well enough to drop the duplicate.
    assert row.get("gene") == "BRCA1"
    assert row.get("economic_pathway_id") == "clinvar:brca1:breastovarian"
    # A missing input is a data gap, not a policy refusal.
    assert row.get("withheld_by_policy") is False
