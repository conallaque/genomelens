# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A genome the ancestry module calls Admixed American is read as the Hispanic group of the carrier-frequency tables, and says so (ledger E-162, the integrator's E-350; Lane A's conditions).

THE DEFECT. The ancestry module's label for the 1000 Genomes AMR group is "Admixed American" (`ancestry.pca.SUPERPOP_LONG`). `pipeline.common._resolve_ancestry` matched only substrings of seven labels, none of them
in "Admixed American", so a genome the module had called AMR came back as the European MODEL DEFAULT, not observed, as if no call had been made: the family-planning and reproductive-risk stages used the European carrier
frequencies, and B13's allopurinol row (the HLA-B*58:01 strata) could not choose a stratum. Seen on a real genome: a 1000 Genomes PUR genome typed B*58:01 from its reads was left unvalued. Only CFTR (0.040 to 0.022) and
SMN1 (0.021 to 0.017) register a Hispanic frequency, so two numbers move; for the other genes the label gets more honest.

THE FIX. Exactly "admixed american" (case-insensitive) is read as Hispanic, observed, with a note that names the real label and the approximation. Nothing else is broadened. SYNTHETIC ancestry results only.
"""
from __future__ import annotations

import pytest

from ancestry.pca import SUPERPOP_LONG
from econ.pathways.pgx import hla_b5801_strata as strata
from econ.pathways.reproductive.reproductive_risk_costs import _partner_frequency
from pipeline.common import _resolve_ancestry


def resolve(label, key="primary_population"):
    return _resolve_ancestry({key: label})


def test_the_ancestry_modules_own_label_for_the_amr_group_resolves_to_hispanic_observed():
    assert SUPERPOP_LONG["AMR"] == "Admixed American", "the premise: this is the label the real module produces"
    a = resolve(SUPERPOP_LONG["AMR"])
    assert a.value == "Hispanic" and a.is_observation and a.provenance.name == "OBSERVED"


def test_the_note_names_the_real_label_and_the_approximation_and_does_not_claim_the_result_said_hispanic():
    note = resolve("Admixed American").note or ""
    src = str(resolve("Admixed American").as_dict())
    assert "Admixed American" in src and "1000 Genomes AMR" in src and "'Hispanic' group of the carrier-frequency tables" in src and "approximate" in src
    assert "matched 'Hispanic' in the ancestry result" not in src and note is not None


@pytest.mark.parametrize("label", ["admixed american", "ADMIXED AMERICAN", "Admixed American (AMR)", " Admixed American "])
def test_it_is_not_case_sensitive_and_ignores_surroundings(label):
    assert resolve(label).value == "Hispanic" and resolve(label).is_observation


def test_the_population_key_is_read_when_there_is_no_primary_population():
    assert resolve("Admixed American", key="population").value == "Hispanic"


@pytest.mark.parametrize("code, want", [("EUR", "European"), ("AFR", "African"), ("EAS", "East Asian"), ("SAS", "South Asian")])
def test_the_four_labels_that_already_worked_are_unchanged(code, want):
    a = resolve(SUPERPOP_LONG[code])
    assert a.value == want and a.is_observation and f"matched '{want}' in the ancestry result" in str(a.as_dict())


@pytest.mark.parametrize("label", ["Hispanic", "Ashkenazi Jewish", "Mediterranean"])
def test_the_other_labels_the_resolver_knew_still_resolve_as_before(label):
    assert resolve(label).is_observation and resolve(label).value in label


def test_african_american_is_still_african_and_a_bare_american_is_not_hispanic():
    assert resolve("African American").value == "African" and resolve("African American").is_observation
    a = resolve("American")
    assert a.value == "European" and not a.is_observation, "a bare 'American' falls to the labeled default"


@pytest.mark.parametrize("label", ["Oceanian", "Middle Eastern", "", "unknown"])
def test_any_other_label_still_falls_to_the_labeled_default(label):
    a = resolve(label)
    assert a.value == "European" and not a.is_observation and "not a claim about this person" in str(a.as_dict())


@pytest.mark.parametrize("bad", [None, [], "Admixed American"])
def test_a_result_that_is_not_a_mapping_still_falls_to_the_default(bad):
    a = _resolve_ancestry(bad)
    assert a.value == "European" and not a.is_observation


# ── the whole path: what the resolved value does downstream ──────────────────────────────────────

def test_cftr_and_smn1_partner_frequencies_for_that_genome_are_the_hispanic_ones_and_not_assumed():
    anc = resolve("Admixed American").value
    f, basis, assumed = _partner_frequency({"gene": "CFTR"}, anc)
    assert (f, assumed) == (0.022, False) and "Hispanic" in basis
    f, basis, assumed = _partner_frequency({"gene": "SMN1"}, anc)
    assert (f, assumed) == (0.017, False)
    european = _partner_frequency({"gene": "CFTR"}, "European")[0]
    assert european == 0.040 and european != 0.022, "what the genome got before this fix"


def test_a_gene_with_no_hispanic_frequency_keeps_the_european_number_and_says_none_is_registered():
    f, basis, assumed = _partner_frequency({"gene": "HFE"}, resolve("Admixed American").value)
    assert assumed is True and "none is registered for Hispanic" in basis and f == _partner_frequency({"gene": "HFE"}, "European")[0]


def test_b13_prices_the_allopurinol_row_for_that_genome_in_the_white_and_hispanic_stratum():
    choice = strata.choose_stratum(resolve("Admixed American"))
    assert choice.stratum is not None and choice.stratum.id == "white_hispanic"
