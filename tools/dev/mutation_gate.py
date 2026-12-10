# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Break each critical guard; a test must fail. Restores after each."""
# Restructure Phase 6: `tools.mutation_gate` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.mutation_gate"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "mutation_gate", _sys.modules[__name__])
import pathlib, subprocess, sys
CASES = [
 ("bloodwork PDF reopened as JSON", "wellness/bloodwork.py",
  "        if _head[:1] not in (b\"{\", b\"[\"):\n            _ing = ingest_bloodwork(str(bloodwork_path))",
  "        pass",
  "tests/unit/test_bloodwork_ingestion_boundary.py"),
 ("synthetic negation inverted", "wellness/hormone_markers.py",
  "    masked = _NEGATED_RX.sub(lambda m: \" \" * (m.end() - m.start()), text)",
  "    masked = text",
  "tests/unit/test_bloodwork_ingestion_boundary.py"),
 ("synthetic promoted to measured", "wellness/bloodwork_ingest.py",
  "    def labs(self, *, allow=CLINICAL_ORIGINS) -> dict[str, float]:",
  "    def labs(self, *, allow=tuple(Provenance)) -> dict[str, float]:",
  "tests/unit/test_bloodwork_ingestion_boundary.py"),
 ("ROH refusal printed as a measured zero", "risk/roh.py",
  '    if r.get("context_tier") == "unavailable":\n        return False',
  "    pass",
  "tests/unit/test_roh_unavailable_is_not_zero.py"),
 ("ROH insufficient density reported as none_detected", "risk/roh.py",
  "    if scanned_mb <= 0.0:", "    if False:",
  "tests/unit/test_roh_unavailable_is_not_zero.py"),
 ("ROH sequence-input guard removed", "risk/roh.py",
  '    if _kind is not None and _kind == getattr(_assay, "WGS", "wgs"):',
  "    if False:",
  "tests/unit/test_roh_unavailable_is_not_zero.py"),
 ("HLA utility restored to unsourced 0.5", "econ/totals/health_economics.py",
  '        "prevalence": 0.06, "qaly_gain": 0.116,',
  '        "prevalence": 0.06, "qaly_gain": 0.50,',
  "tests/unit/test_pgx_parameter_provenance.py"),
 ("CYP2C19 powered-for effect restored", "econ/totals/health_economics.py",
  '        "cost": 250, "p_rx": 0.1, "p_adr": 0.059, "rrr": 0.34, "adr_cost": _usd(23_847.18, 2024),',
  '        "cost": 250, "p_rx": 0.1, "p_adr": 0.059, "rrr": 0.50, "adr_cost": _usd(23_847.18, 2024),',
  "tests/unit/test_pgx_parameter_provenance.py"),
 ("shared panel cost multiplied per gene", "econ/totals/health_economics.py",
  '            f["intervention_cost"] = round(_booking[f["gene"]], 2)',
  '            f["intervention_cost"] = f.get("intervention_cost")',
  "tests/unit/test_pgx_parameter_provenance.py"),
 ("shared-cost allocation bypassed", "econ/parameters/shared_test_cost.py",
  "    shared = [g for g in ids if g not in CONFIRMATORY_REQUIRED]",
  "    shared = []",
  "tests/unit/test_pgx_parameter_provenance.py"),
 ("PGx blanket-zero guard", "econ/pathways/pgx/pgx_value_qualification.py",
  "    return status is ValueQualification.ACTUALLY_UNSUPPORTED",
  "    return True",
  "tests/unit/test_pgx_value_preservation.py"),
 ("PGx unmeasured is not refuted", "econ/pathways/pgx/pgx_value_qualification.py",
  "        return self in (EvidenceTier.MEASURED_NULL,\n                        EvidenceTier.ESTIMAND_INVALID)",
  "        return self is not EvidenceTier.RANDOMISED_CONCURRENT",
  "tests/unit/test_pgx_value_preservation.py"),
 ("PGx withheld is not zero", "econ/totals/health_economics.py",
  '            f["intervention_cost"] = 0',
  '            f["intervention_cost"] = f.get("intervention_cost")',
  "tests/unit/test_pgx_value_preservation.py"),
 ("DPYD coverage on the actionable row", "pgx/core.py",
  '                "coverage_caveat": result.get("coverage_caveat", ""),',
  '                "coverage_caveat": "",',
  "tests/unit/test_dpyd_production_wiring.py"),
 ("DPYD dose-key completeness", "pgx/core.py",
  "    if _missing:", "    if False:",
  "tests/unit/test_dpyd_production_wiring.py"),
 ("DPYD declared identity gate consulted", "pgx/core.py",
  '    if (_identity_problems := _d.audit_identity_declarations()):\n        raise DpydIdentityRefused("; ".join(_identity_problems))',
  "    pass",
  "tests/unit/test_dpyd_production_wiring.py"),
 ("DPYD band dose agreement", "pgx/core.py",
  '        if len(doses) != 1:', "        if False:",
  "tests/unit/test_dpyd_production_wiring.py"),
 ("DPYD activity impact sign", "pgx/core.py",
  '            "function_impact": _a.activity_value - 1.0,',
  '            "function_impact": 1.0 - _a.activity_value,',
  "tests/unit/test_dpyd_production_wiring.py"),

 ("wrong-build mask refusal", "core/locus_resolution.py",
  "    if _norm_build(build) != REGISTRY_BUILD:", "    if False:",
  "tests/unit/test_mask_build_gate.py"),
 ("assumed-ploidy withheld", "core/locus_resolution.py",
  "    if ploidy_assumed:", "    if False:",
  "tests/unit/test_sex_ploidy_gate.py"),
 ("Y absent in female", "core/locus_resolution.py",
  '_ALWAYS_HAPLOID = frozenset({"M", "MT", "CHRM", "CHRMT"})',
  '_ALWAYS_HAPLOID = frozenset({"Y", "CHRY", "M", "MT", "CHRM", "CHRMT"})',
  "tests/unit/test_sex_ploidy_gate.py"),
 ("sex resolved before mask", "core/locus_resolution.py",
  "                                           _sex_of(snps_df, sex))",
  "                                           sex)",
  "tests/unit/test_sex_ploidy_gate.py"),
 ("identity allowlist", "econ/pathways/pathway.py",
  "    return normalise_identity_status(identity_status) in IDENTITY_PERMITS_VALUE",
  '    return str(identity_status or "").lower() not in _NON_VERIFIED_IDENTITY',
  "tests/unit/test_econ_identity_allowlist.py"),
 ("source-genre refusal", "econ/totals/health_economics.py",
  "    if _src_declares_genre_mismatch(f):", "    if False:",
  "tests/unit/test_source_genre_mismatch_refusal.py"),
 ("PhenoAge age gate", "wellness/phenoage_provenance.py",
  '    if age is None:\n        missing.append("chronological_age")',
  "    if age is None:\n        pass",
  "tests/unit/test_phenoage_age_gate.py"),
 ("carriage gate", "econ/totals/health_economics.py",
  "        if dose is None or dose < 1:\n            continue", "        pass",
  "tests/unit/test_metal_oxidative_econ_carriage.py"),
 ("refused econ exclusion", "econ/voi/value_of_information.py",
  "        refusal = economic_refusal(f)", "        refusal = None",
  "tests/unit/test_economic_refusal_semantics.py tests/unit/test_hypothetical_not_fabricated.py"),
 ("refused row excluded from cohort", "econ/totals/health_economics.py",
  "        refusal = economic_refusal(f)", "        refusal = None",
  "tests/unit/test_cohort_refusal_invariant.py"),
 ("cohort exclusion count is the ledger", "econ/totals/health_economics.py",
  '        "n_excluded_not_valued": len(excluded),',
  '        "n_excluded_not_valued": 0,',
  "tests/unit/test_cohort_refusal_invariant.py"),
 ("refusal excluded from sign stability", "econ/voi/value_of_information.py",
  '    n_refused = sum(1 for f in findings if f.get("econ_inert"))',
  "    n_refused = 0",
  "tests/unit/test_sign_stability_excludes_refusals.py"),
 ("presence authority default is deny", "interpret/batching.py",
  "    may_report_presence: bool = False", "    may_report_presence: bool = True",
  "tests/unit/test_presence_claim_authority.py"),
 ("presence claim check wired", "interpret/reconcile.py",
  "    issues += _check_presence_claims(units or [], interpretations)",
  "    pass",
  "tests/unit/test_presence_claim_authority.py"),
 ("unknown finding id fails closed", "interpret/reconcile.py",
  "        if not authority.get(fid, False) and \\",
  "        if not authority.get(fid, True) and \\",
  "tests/unit/test_presence_claim_authority.py"),
 ("typing-method claim check", "interpret/reconcile.py",
  '        if _te.validate_typing_method_claim(method.get(fid, ""), row):',
  "        if False:",
  "tests/unit/test_presence_claim_authority.py"),
 ("direct-typing gap tolerance", "interpret/truth_envelope.py",
  'r"\\b(direct(?:ly)?(?:\\s+\\w+){0,2}\\s+typ(?:ing|ed)"',
  'r"\\b(direct(?:ly)? typ(?:ing|ed)"',
  "tests/unit/test_presence_claim_authority.py"),
 ("population frame is not a personal claim", "interpret/truth_envelope.py",
  "            if not _negated(text, m) and not _in_population_frame(text, m)]",
  "            if not _negated(text, m)]",
  "tests/unit/test_presence_claim_authority.py"),
 ("pgs no-call allowlist", "wellness/nutrition_advanced.py",
  "    if not s or not set(s) <= _BASES:", "    if not s:",
  "tests/unit/test_nutrition_pgs_absence.py"),
 ("pgs dose refuses a no-call", "wellness/nutrition_advanced.py",
  "    if not gt or not set(gt) <= _BASES:\n        return None",
  "    if not gt:\n        return 0",
  "tests/unit/test_nutrition_pgs_absence.py"),
 ("pgs denominator is typed loci", "wellness/nutrition_advanced.py",
  "    pop_mean = max_typed / 2", "    pop_mean = max_full / 2",
  "tests/unit/test_nutrition_pgs_absence.py"),
 ("allele allowlist is ACGT only", "core/allele_calls.py",
  'BASES: frozenset[str] = frozenset("ACGT")',
  'BASES: frozenset[str] = frozenset("ACGTNID0?")',
  "tests/unit/test_allele_call_allowlist.py"),
 ("no-call normalizes to None", "core/allele_calls.py",
  "    if not s or not set(s) <= BASES:\n        return None",
  "    if not s:\n        return None",
  "tests/unit/test_allele_call_allowlist.py"),
 ("dose returns None not zero", "core/allele_calls.py",
  "    gt = normalize(genotype)\n    if gt is None:\n        return None",
  "    gt = normalize(genotype)\n    if gt is None:\n        return 0",
  "tests/unit/test_allele_call_allowlist.py"),
 ("genotype alphabet allowlist", "core/locus_resolution.py",
  '_GT_ALPHABET = frozenset("ACGTID")',
  '_GT_ALPHABET = frozenset("ACGTIDN0?/.")',
  "tests/unit/test_resolver_no_call_is_not_reference.py"),
 ("unreadable genotype is not hom-ref", "core/locus_resolution.py",
  "    gt_unreadable = gt is None and _has_text(gt_raw)",
  "    gt_unreadable = False",
  "tests/unit/test_resolver_no_call_is_not_reference.py"),
 ("apoe counts through the allowlist", "core/apoe_state.py",
  "        from core.allele_calls import dose as _canonical_dose\n"
  "        return _canonical_dose(o.genotype, allele)",
  "        return (o.genotype or \"\").upper().count(allele)",
  "tests/unit/test_resolver_no_call_is_not_reference.py"),
 ("LIVE identity gate is an allowlist", "econ/pathways/pathway.py",
  "        if not identity_permits_value(self.identity_status):",
  "        if (self.identity_status or \"\").lower() in _IDENTITY_BLOCKS_VALUE:",
  "tests/unit/test_identity_gate_production_reachable.py"),
 ("absence authority is per unit", "interpret/reconcile.py",
  "        if section_permits and unit_permits.get(fid, True):",
  "        if section_permits:",
  "tests/unit/test_absence_claim_unit_authority.py"),
 ("polygenic declines absence", "interpret/candidates.py",
  "            may_report_presence=False,\n            may_report_absence=False,",
  "            may_report_presence=False,",
  "tests/unit/test_absence_claim_unit_authority.py"),
 ("pgx confidence is the producer's", "econ/totals/health_economics.py",
  '            confidence=_pgx_conf, source="Pharmacogenomics",',
  '            confidence="high", source="Pharmacogenomics",',
  "tests/unit/test_pgx_confidence_is_not_fabricated.py"),
 ("pgx confidence allowlist", "econ/totals/health_economics.py",
  '        if _pgx_conf not in ("high", "moderate", "low"):\n'
  '            _pgx_conf = "moderate"',
  '        if not _pgx_conf:\n            _pgx_conf = "high"',
  "tests/unit/test_pgx_confidence_is_not_fabricated.py"),
 ("pipeline threads pgx evidence", "pipeline/stages/wellness.py",
  '                "confidence": r.get("confidence"),',
  '                "_dropped": None,',
  "tests/unit/test_pgx_confidence_is_not_fabricated.py"),
 ("refusal reads a declared identity", "econ/pathways/pathway.py",
  "    declared_identity = finding.get(\"identity_status\")",
  "    declared_identity = None",
  "tests/unit/test_identity_assertion_coverage.py"),
 ("coverage measured after correction", "econ/totals/health_economics.py",
  '    result["identity_assertion_coverage"] = _identity_assertion_coverage(\n'
  "        econ_findings)",
  '    result["identity_assertion_coverage"] = {"n_rows": {}, '
  '"outcome_value": {}, "qaly_gain": {}, "pct_value_unasserted": 0.0, '
  '"pct_qaly_unasserted": 0.0, "note": "refus curated"}',
  "tests/unit/test_identity_assertion_coverage.py"),
 # Replaces the WHOLE two-line statement. Mutating only the first line
 # left the argument list dangling and broke the parse, which the harness
 # reported as a survivor because a collection error prints no FAILED line.
 ("snp_database identity gate wired", "core/tier1.py",
  '        orientable, refusal = curated_row_is_orientable(\n'
  '            rsid, risk_allele, entry.get("category", ""))',
  '        orientable, refusal = True, ""',
  "tests/unit/test_curated_identity_gate.py"),
 ("ref-equal allele refused", "core/tier1.py",
  "    if len(ref) == 1 and want == ref:",
  "    if False:",
  "tests/unit/test_curated_identity_gate.py"),
 ("common-GWAS categories stay ungated", "core/tier1.py",
  "    if category and category not in REF_ORIENTATION_CRITICAL_CATEGORIES:",
  "    if False:",
  "tests/unit/test_curated_identity_gate.py"),
 ("exposed-defect predicate asks production", "core/curated_identity.py",
  "    return len(stored) != 1 or stored not in BASES",
  '    return stored in ("UNRESOLVED", "", "NONE")',
  "tests/unit/test_curated_identity_gate.py"),
 ("uncertain is not promoted", "core/curated_identity.py",
  '    return UNCERTAIN, ("no structured field decides this: not adjudicated, "',
  '    return COMMON_GWAS, ("no structured field decides this: not adjudicated, "',
  "tests/unit/test_curated_identity_gate.py"),
 # THREE MUTANTS, ONE PER CLOSED BYPASS. Each bypasses that source's
 # identity gate at the consumer, so the integration test that drives the
 # real consumer must fail. Not counted as three victories if any turns
 # out equivalent.
 ("SNPS identity gate bypassed", "core/snp_registry.py",
  "        if not verdict.may_supply_a_dosage_basis:",
  "        if False:",
  "tests/unit/test_curated_source_gates_integration.py"),
 ("HLA_TAGS identity gate bypassed", "pgx/hla.py",
  "                if not tag_verdict(",
  "                if False and not tag_verdict(",
  "tests/unit/test_curated_source_gates_integration.py"),
 ("NOVELTY_PANELS identity gate bypassed", "pgx/core.py",
  '            if rsid and not panel_variant_verdict(\n'
  '                    rsid, g.get("gene", "")).may_supply_a_dosage_basis:',
  "            if False:",
  "tests/unit/test_curated_source_gates_integration.py"),
 # PRODUCTION PARITY. Four mutations, each an observable behavior change
 # rather than a formatting one.
 ("production entity anchor removed", "report/pages/economics/tables.py",
  '        _anchor = f\'data-benefit-id="{_esc(_key)}" \' if _key else ""',
  '        _anchor = ""',
  "tests/unit/test_production_html_parity.py"),
 ("parity falls back to document-wide search", "report/production_parity.py",
  "        block = blocks.get(key)\n        if block is None:",
  "        block = html\n        if False:",
  "tests/unit/test_production_html_parity.py"),
 ("duplicate-anchor detection bypassed", "report/production_parity.py",
  "        if key in seen:\n            if key not in dupes:\n"
  "                dupes.append(key)",
  "        if False:\n            if key not in dupes:\n"
  "                dupes.append(key)",
  "tests/unit/test_production_html_parity.py"),
 ("bioage stale-value check bypassed", "report/production_parity.py",
  '        if re.search(r\'class="bioage-value"\', block):',
  "        if False:",
  "tests/unit/test_production_html_parity.py"),
 # HORMONE CAPABILITY HONESTY. A mutant that edits a TEST's own assertion
 # is not a mutant -- loosening an assertion and then running that test
 # trivially passes, which is what the first attempt here did. The false
 # ACTIVE / false promotion cases are gated by
 # `test_the_honesty_rules_reject_a_planted_declaration`, which plants the
 # claim in memory, and by the predicate mutated below.
 ("capability honesty predicate bypassed",
  "tools/dev/production_reachability.py",
  '    if capability.get("status") not in PRODUCTION_STATUSES:\n        return bad',
  "    if True:\n        return bad",
  "tests/unit/test_hormone_capability_honesty.py"),
 ("derived hormone value marked measured", "core/biomarkers.py",
  '"free_testosterone"',
  '"free_testosterone_MUTATED"',
  "tests/unit/test_hormone_capability_honesty.py"),
 ("provenance allowlist veto", "core/marker_provenance.py",
  "    illegal = allow & NEVER_CLINICAL", "    illegal = frozenset()",
  "tests/unit/test_hormone_provenance.py"),
 ("hormone sex gate", "wellness/hormone_reconciliation.py",
  "    if sex != stratum:", "    if False:",
  "tests/unit/test_hormone_sex_gate.py"),
 ("PDF extraction states", "core/pdf_lab_tables.py",
  '    if total_chars == 0:', '    if False:',
  "tests/unit/test_pdf_lab_extraction_states.py"),
 ("HTML/JSON per-finding parity", "report/hormone_html.py",
  'f"<div class=\'recon\' data-id=\\"{escape(r[\'rsid\'])}\\" "',
  'f"<div class=\'recon\' data-id=\\"WRONG\\" "',
  "tests/unit/test_real_data_html_json_parity.py"),
 # A8 (2026-11-23): the model arithmetic. Each is killed by tests/unit/test_model_arithmetic_a8.py, which names the
 # arithmetic it guards, except the additivity row, whose rows the guard's own test builds.
 ('mid-horizon discount at full H', 'econ/methods/decision.py',
  '    disc = 1.0 / (1.0 + ep.value("discount_rate")) ** (horizon / 2.0)',
  '    disc = 1.0 / (1.0 + ep.value("discount_rate")) ** horizon',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('95% range read as +/-1 SE', 'econ/parameters/params.py',
  '        se = (float(param.high) - float(param.low)) / 3.92   # 95% CI -> SE',
  '        se = (float(param.high) - float(param.low)) / 1.96   # 95% CI -> SE',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('NMB sign flipped', 'econ/methods/engine.py',
  '        return self.inc_qaly * self.wtp - self.inc_cost',
  '        return self.inc_cost - self.inc_qaly * self.wtp',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('barred row in additivity subtotal', 'econ/qualification/additivity.py',
  '        if c.label in barred_why:\n            continue',
  '        if False:\n            continue',
  'tests/unit/test_additivity_guard_2026_10_08.py'),
 ('clopidogrel q and c drawn apart', 'econ/methods/modeled_uncertainty.py',
  '                u_of[key] = (u, u) if key in _CORRELATED else (u, rng.random())',
  '                u_of[key] = (u, rng.random())',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('life-table hazard used as prob', 'econ/methods/engine.py',
  '        p_die = 1.0 - math.exp(-mx)                       # rate → probability',
  '        p_die = mx                       # rate → probability',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('excess mortality on probability', 'econ/methods/engine.py',
  '        p_die_sick = 1.0 - math.exp(-mx * excess_mortality_rr)',
  '        p_die_sick = (1.0 - math.exp(-mx)) * excess_mortality_rr',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('discounting from end of year 1', 'econ/methods/engine.py',
  '    return [1.0 / (1.0 + rate) ** (t * cycle_length) for t in range(n_cycles + 1)]',
  '    return [1.0 / (1.0 + rate) ** ((t + 1) * cycle_length) for t in range(n_cycles + 1)]',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('price index inverted', 'econ/totals/modeled_total.py',
  '    return (CPI_MEDICAL_CARE[PRICE_YEAR] / CPI_MEDICAL_CARE[year]',
  '    return (CPI_MEDICAL_CARE[year] / CPI_MEDICAL_CARE[PRICE_YEAR]',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('break-even over all eligible', 'econ/lifecourse/population.py',
  '    tested = zero_price["tested"]',
  '    tested = inp.eligible_population',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('ICER inverted', 'econ/methods/engine.py',
  '        return self.inc_cost / self.inc_qaly',
  '        return self.inc_qaly / self.inc_cost',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('Simpson end points at full cycle', 'econ/methods/engine.py',
  '    w[0] = w[n] = 1.0 / 3.0',
  '    w[0] = w[n] = 1.0',
  'tests/unit/test_model_arithmetic_a8.py'),
 ('legacy half-cycle dropped', 'econ/methods/markov.py',
  '        w = 0.5 if (half_cycle and (t == 0 or t == cycles - 1)) else 1.0',
  '        w = 1.0',
  'tests/unit/test_model_arithmetic_a8.py'),
]
#: Guards that are CORRECT, KEPT, and no longer reachable from any test,
#: because a fix upstream stopped the bad input ever arriving. Listed here
#: rather than deleted from the code or quietly dropped from the gate:
#: a survivor that is expected must still be visible, and a guard that is
#: dead must be admitted to be dead rather than counted as protection.
#: NOT MUTATION-TESTABLE, and recorded rather than faked.
#:
#: `tests/unit/test_uncertain_identity_containment.py` asserts a property
#: of COMMITTED DATA -- that no unadjudicated REF-equal row carries a
#: definitive significance or sits in a REF-critical category. There is no
#: production code between the data and the claim to mutate: the test IS
#: the guard. Mutating its own constants only makes its own assertions
#: vacuous, which this harness reports as a survivor and which proves
#: nothing. That mistake was made three times in one session before the
#: pattern was named: a mutant that edits a test's own data or assertion
#: is never valid here.
NOT_MUTATION_TESTABLE = [
    ("uncertain-identity containment ratchet",
     "tests/unit/test_uncertain_identity_containment.py",
     "asserts a property of committed data; no production code sits "
     "between the data and the claim, so there is nothing to mutate. The "
     "ratchet's own ceilings are what stop the set growing."),
]

#: EQUIVALENT MUTANTS. The guard is real and reachable, and removing it
#: alone does not change observable behavior because another guard on the
#: same path produces the same refusal. Recorded rather than counted: a
#: mutant that cannot die is not a victory, and deleting it from the list
#: would hide that the coverage claim rests on a sibling guard.
EQUIVALENT_MUTANTS = [
    ("ref-allele sentinel refused", "risk/carrier.py",
     'if str(allele).upper() == "UNRESOLVED"',
     "THREE guards stand between the MLH1/BTD stored value and a dose: this "
     "sentinel check, the `len(allele) != 1` check, and "
     "`core.allele_calls.dose`'s ACGT allowlist. Measured by removing them: "
     "with the sentinel check gone the length check returns "
     "(None, 'indel_not_assessable'); with both gone the allowlist returns "
     "None. Any one is sufficient, so no single mutation is observable. "
     "Removing ALL THREE does change behavior and is what the test would "
     "catch."),
]

EXPECTED_SURVIVORS = [
    ("no-call != reference (dose)", "wellness/metal_oxidative.py",
     "`_dose` reads its genotype through `_gt` -> `resolve_locus`, whose "
     "`_clean_gt` became an ACGT allowlist. No caller can now hand `_dose` "
     "a sentinel, so its own non-ACGT check cannot be reached and a "
     "mutation of it cannot be killed. Kept as second-line defense against "
     "a future regression in the resolver; counted as protection by "
     "nothing."),
]

print(f"{'MUTATION':34} {'EXPECTED FAILING TEST':46} RESULT")
print("-"*104)
survivors=[]
missing=[]
for name, path, old, new, tests in CASES:
    p=pathlib.Path(path); orig=p.read_text()
    if old not in orig:
        print(f"{name:34} {tests.split()[0][11:]:46} ANCHOR NOT FOUND (skipped)")
        missing.append(name)
        continue
    p.write_text(orig.replace(old,new,1))
    r=subprocess.run([sys.executable,"-m","pytest",*tests.split(),"-q","-p","no:cacheprovider"],
                     capture_output=True,text=True)
    p.write_text(orig)
    killed = "failed" in r.stdout.split("\n")[-2] if r.stdout.strip() else False
    nfail = r.stdout.count("FAILED")
    verdict = f"KILLED ({nfail} failing)" if nfail else "*** SURVIVED ***"
    if not nfail: survivors.append(name)
    print(f"{name:34} {tests.split()[0][11:]:46} {verdict}")
print("-"*104)
print("CRITICAL MUTATION SURVIVORS:", len(survivors), survivors or "")
print("ANCHORS NOT FOUND (not run, so not counted as killed):", len(missing), missing or "")
if EXPECTED_SURVIVORS:
    print()
    print("UNREACHABLE GUARDS (kept, not counted as protection):")
    for name, path, why in EXPECTED_SURVIVORS:
        print(f"  {name} -- {path}")
        print(f"      {why}")
if NOT_MUTATION_TESTABLE:
    print()
    print("NOT MUTATION-TESTABLE (data assertions, no code to mutate):")
    for name, path, why in NOT_MUTATION_TESTABLE:
        print(f"  {name} -- {path}")
        print(f"      {why}")
if EQUIVALENT_MUTANTS:
    print()
    print("EQUIVALENT MUTANTS (guard real, mutation unobservable alone):")
    for name, path, anchor, why in EQUIVALENT_MUTANTS:
        print(f"  {name} -- {path} :: {anchor}")
        print(f"      {why}")
print()
print(f"SCORE: {len(CASES)} critical mutants, "
      f"{len(CASES) - len(survivors) - len(missing)} killed, {len(survivors)} survivors, "
      f"{len(missing)} not run (anchor not found), "
      f"{len(EQUIVALENT_MUTANTS)} equivalent (not counted), "
      f"{len(EXPECTED_SURVIVORS)} unreachable (not counted)")
