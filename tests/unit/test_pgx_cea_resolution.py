# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The effect gate must reach value-of-information, and the matcher
must find entries the table already has.
"""
from __future__ import annotations

import pytest

from econ import value_of_information as voi
from econ.intervention_effect import may_publish
from econ.pgx_cea_resolution import (KEYS, KeyResolution, QalyProvenance,
                                     divergences, match, may_monetise_health,
                                     may_publish_effect, resolve)
from econ.value_of_information import PGX_CEA


def test_every_registry_key_has_a_record():
    """A key priced by the table with no record here would be ungated."""
    assert set(KEYS) == set(PGX_CEA)


@pytest.mark.parametrize("label,expected", [
    ("HLA-B*57:01 positive", "HLA-B*57:01/abacavir"),
    ("HLA-B*5701 carrier", "HLA-B*57:01/abacavir"),
    ("abacavir hypersensitivity risk", "HLA-B*57:01/abacavir"),
    ("TPMT intermediate", "TPMT-NUDT15/thiopurine"),
    ("TPMT poor metabolizer", "TPMT-NUDT15/thiopurine"),
    # WAS ("NUDT15 intermediate metabolizer", "TPMT-NUDT15/thiopurine"): the 'nudt15' alias was removed on 2026-10-15 when the key became
    # priceable, so a NUDT15 label no longer resolves to TPMT's key (NUDT15's effect is not established); see
    # test_a_nudt15_label_no_longer_resolves_to_the_thiopurine_key
    ("azathioprine dose reduction", "TPMT-NUDT15/thiopurine"),
    ("CYP2C19 intermediate metabolizer", "CYP2C19/clopidogrel"),
    ("SLCO1B1 decreased function", "SLCO1B1/simvastatin"),
    ("DPYD intermediate", "DPYD/fluoropyrimidine"),
])
def test_genotype_labels_resolve_to_the_entry_that_exists(label, expected):
    """REGRESSION: the key was normalized and the label was not.

    `HLA-B*57:01` had its asterisk stripped, then `hla-b57:01` was
    searched for inside `hla-b*57:01 positive` and never found; and
    `TPMT-NUDT15` is a compound key no single gene token equals. So a
    genotype-labeled finding -- the normal form in a pharmacogenomic
    report -- silently took generic parameters while a drug-labeled
    one resolved. The two pathways whose effect gates PASS were the two
    being priced generically.
    """
    assert match(label) == expected


def test_an_unknown_label_still_resolves_somewhere():
    """Unmatched findings must be reported, not dropped."""
    assert match("APOE e3/e4") == "PGx-generic"
    assert match("") == "PGx-generic"


def test_the_placeholder_is_never_matched_by_label():
    assert not KEYS["PGx-generic"].aliases


def test_the_gate_fails_closed_on_an_unknown_key():
    """"No gate exists" and "the gate passed" are opposite states."""
    assert resolve("not-a-key") is KeyResolution.NO_PATHWAY
    assert not may_publish_effect("not-a-key")
    assert not may_publish_effect("")


def test_the_placeholder_may_not_publish_an_effect():
    """Its relative risk reduction is the same round 0.50 the effect
    audit found matches no published source on any pathway."""
    assert resolve("PGx-generic") is KeyResolution.NO_PATHWAY
    assert not may_publish_effect("PGx-generic")


def test_an_unreviewed_pathway_is_distinguished_from_a_refused_one():
    """DPYD is arguably the strongest evidence base in the field and
    the registry has never reviewed it. That is a research gap, not a
    refusal -- and it still fails closed."""
    assert resolve("DPYD/fluoropyrimidine") is KeyResolution.PATHWAY_UNREVIEWED
    assert not may_publish_effect("DPYD/fluoropyrimidine")


def test_the_gate_agrees_with_the_single_authority():
    for key, rec in KEYS.items():
        if resolve(key) in (KeyResolution.EFFECT_SUPPORTED,
                            KeyResolution.EFFECT_REFUSED):
            assert may_publish_effect(key) is may_publish(rec.pathway)


def test_the_utilities_are_monetisable_only_where_a_source_gives_them():
    """D14 WAS: every utility in both registries is unsourced -- where the two
    described the same pathway every utility differed while both cited the
    same source, a cost-effectiveness analysis (which CONSUMES a utility) or
    a CPIC guideline (which has none). Since 2026-10-14 four pathways' utilities
    are read or derived from their sources and both registries carry them;
    SLCO1B1's and the placeholder's are still unsourced."""
    assert {k for k in KEYS if may_monetise_health(k)} == {
        "HLA-B*57:01/abacavir", "CYP2C19/clopidogrel",
        "TPMT-NUDT15/thiopurine", "DPYD/fluoropyrimidine"}


def test_the_divergences_are_recorded_not_reconciled():
    # WAS 1.67, 1.75 and 1.6 for abacavir, clopidogrel and the thiopurines as
    # well. Both registries now carry the utilities read from sources (0.116,
    # 0.12, 0.033), so only SLCO1B1's unsourced pair still disagrees.
    d = divergences()
    # WAS {"SLCO1B1/simvastatin": 3.0}: both tables now carry the same event-matched muscle-symptom utility (0.01, a labeled default) and
    # cost ($401.47), so no divergence remains (2026-10-15, review F4); a divergence would be recorded here, not reconciled.
    assert d == {}


# ── the gate actually reaching the surface ───────────────────────────

def _run(*labels):
    return voi.analyze_value_of_information({"findings_with_economics": [
        {"finding": s, "category": "pgx", "confidence": "high"}
        for s in labels]})


def test_a_refused_pathway_is_reported_without_a_value():
    """It must not be priced, and must not be priced at ZERO either:
    a zero says "modeled and worth nothing", and the totals would
    have summed it as real."""
    r = _run("CYP2C19 intermediate metabolizer")
    assert not r["nmb_rows"]
    assert r["n_unvalued"] == 1
    u = r["unvalued_findings"][0]
    assert u["effect_gate"] == "EFFECT_REFUSED"
    assert u["intentional"] is True


def test_an_all_refused_run_is_available_not_absent():
    """"Nothing arrived" and "nothing survived" are different facts.

    Reporting the second as the first hid the refusals the gate exists
    to publish.
    """
    r = _run("CYP2C19 intermediate metabolizer", "SLCO1B1 decreased function")
    assert r["available"] is True
    assert r["priced_table_empty_reason"]
    assert "effect gate" in r["priced_table_empty_reason"]


def test_an_empty_table_charges_the_test_rather_than_returning_zero():
    r = _run("CYP2C19 intermediate metabolizer")
    assert r["voi_expost_point"] == -r["test_cost"]


def test_a_refusal_does_not_make_the_run_report_itself_broken():
    """Refusing to publish an unsupported number is the system working."""
    assert _run("CYP2C19 intermediate metabolizer")["fully_computed"] is True


def test_a_pathway_whose_effect_passes_prices_once_its_exposure_is_sourced():
    """The strongest pathway in the portfolio. Its effect gate passes on PREDICT-1, and its utility and event cost are read from
    Schackman 2008's Table 1. What stopped it until 2026-10-15 was the EXPOSURE: this surface multiplies by the chance of being
    prescribed abacavir, and nothing sourced one. It now carries a TEN-YEAR, derived, labeled default (0.0004: abacavir's 0.16%
    five-year first exposure, Schildcrout 2012, and a lifetime HIV risk of about 1 in 120 at an assumed 0.15 abacavir share), so it
    prices -- a few dollars per person against a $100 test, which is the honest size of it."""
    r = _run("HLA-B*57:01 positive")
    assert len(r["nmb_rows"]) == 1 and not r["unvalued_findings"]
    assert 0 < r["nmb_rows"][0]["nmb"] < 10 and r["voi_expost_point"] < 0
    from econ.pgx_cea_resolution import KEYS
    assert "TEN-YEAR" in KEYS["HLA-B*57:01/abacavir"].exposure_source and "Not a measurement" in KEYS["HLA-B*57:01/abacavir"].exposure_source


def test_the_thiopurine_key_may_not_price_while_it_answers_for_nudt15():
    """It carries TPMT's figures and TPMT's measured effect, and a NUDT15 label
    resolves to it -- NUDT15's effect is not established. Promoting it before
    the two genes have separate keys would price NUDT15 on TPMT's trial."""
    from econ.pgx_cea_resolution import priceable
    if priceable("TPMT-NUDT15/thiopurine")[0]:
        assert match("NUDT15 intermediate metabolizer") != \
            "TPMT-NUDT15/thiopurine"
    from econ.value_of_information import PGX_CEA as _CEA
    assert "TPMT's" in _CEA["TPMT-NUDT15/thiopurine"]["src"]


def test_a_nudt15_label_no_longer_resolves_to_the_thiopurine_key():
    """The split: the key keeps its compound NAME but answers for TPMT only, so it may price (2026-10-15) without pricing NUDT15 on
    TPMT's trial."""
    from econ.pgx_cea_resolution import KEYS, priceable
    assert priceable("TPMT-NUDT15/thiopurine") == (True, "PRICEABLE")
    assert "nudt15" not in KEYS["TPMT-NUDT15/thiopurine"].aliases
    assert match("NUDT15 intermediate metabolizer") == "PGx-generic"


def test_only_the_pathways_whose_effect_and_exposure_are_in_hand_price():
    """WAS `test_no_pharmacogenomic_pathway_prices_anything`, asserted so that anything which started pricing had to come past it. Two keys
    do from 2026-10-15, on a ten-year derived default exposure: abacavir (effect gate passes) and the thiopurine key (TPMT's measured
    effect, split from NUDT15). Clopidogrel and simvastatin are refused on their effect (not significant; measured but uninformative)
    and DPYD on being unreviewed by the effect registry."""
    from econ.pgx_cea_resolution import KEYS, priceable
    assert sorted(k for k in KEYS if priceable(k)[0]) == ["HLA-B*57:01/abacavir", "TPMT-NUDT15/thiopurine"]
    assert priceable("CYP2C19/clopidogrel") == (False, "EFFECT_REFUSED")
    assert priceable("SLCO1B1/simvastatin") == (False, "EFFECT_REFUSED")
    assert priceable("DPYD/fluoropyrimidine") == (False, "PATHWAY_UNREVIEWED")
