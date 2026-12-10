# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The value of genomic information over a life course.

The question every module here serves is not "what does this disease cost?"
but "what changes because this result is known, for whom, and when?". The
package is deliberately small and generic:

    streams            annual cost / QALY flows by age, present value, payer
                       horizons, time-to-value, temporal-causality checks
    counterfactual     World A (result known) against World B (not known);
                       identical decisions must give zero increment
    diagnosis_timing   when usual care would have found the condition,
                       as a distribution rather than one invented age
    option_value       value deferred to the age an action becomes possible
    family_ledger      relatives' value, kept apart from the index person's
    exposure_tree      pharmacogenomic option value without assumed exposure
    confirmatory       what a confirmatory test is worth to a decision
    population         per-case value -> program value, failing closed
    uncertainty        distributions, seeded draws, convergence, CEAC
    status             value statuses, kinds of zero, display precision
    claims             claim ledger, report-number tracing, language lint
    case_input         the input record for one finding, with missingness

All fixtures are synthetic.
"""
