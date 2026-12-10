# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The horizon conversion is CALLED, not merely available.

econ/penetrance_horizon.py was built to stop a cumulative-risk-to-an-age
figure being priced as the probability of the event over a 10-30 year
window. Nothing called it, so the defect it fixes was still live and the
module was a correct refusal nobody reached -- the same shape as the ledger
gene gate, which had a working capability and no path to it.

Wiring a refusal is not cosmetic. Uncalled, the overstatement was
invisible; called, it is on the record even when the conversion declines.
"""

import pytest

from econ.health_economics import _clinical_variant_findings


def _cv(*genes):
    return {"available": True,
            "findings": [{"gene": g, "significance": "Pathogenic",
                          "zygosity": "heterozygous"} for g in genes]}


def _by_gene(rows):
    return {r.get("gene"): r for r in rows}


def test_a_verified_window_and_a_real_age_convert():
    """PALB2's quoted age was read from Antoniou 2014 at the primary
    record, so this one converts and the number moves materially."""
    r = _by_gene(_clinical_variant_findings(_cv("PALB2"), observed_age=40))
    assert "converted to" in r["PALB2"]["penetrance_horizon_note"]
    assert "Antoniou" in r["PALB2"]["penetrance_horizon_note"]


def test_the_conversion_reduces_the_event_probability():
    """THE POINT. A lifetime figure priced over ten years claims events
    that cannot happen in the window."""
    unconv = _by_gene(_clinical_variant_findings(_cv("PALB2")))
    conv = _by_gene(_clinical_variant_findings(_cv("PALB2"), observed_age=40))
    assert conv["PALB2"]["prevalence"] < unconv["PALB2"]["prevalence"]
    assert conv["PALB2"]["prevalence"] < 0.5 * unconv["PALB2"]["prevalence"]


def test_an_unverified_window_refuses_and_says_so_on_the_record():
    """LDLR's cited sources report no gene-specific penetrance window.
    Guessing 70 or 80 would reintroduce the error; the refusal is carried
    instead. (BRCA1 was the example until Kuchenbaecker 2017's quote to 80
    was verified in round 7.)"""
    r = _by_gene(_clinical_variant_findings(_cv("LDLR"), observed_age=40))
    note = r["LDLR"]["penetrance_horizon_note"]
    assert "PENETRANCE_WINDOW_UNKNOWN" in note
    assert "overstates" in note


def test_no_observed_age_refuses_rather_than_defaulting():
    """A model-default age must not produce a person-specific risk."""
    r = _by_gene(_clinical_variant_findings(_cv("PALB2")))
    assert "PERSON_AGE_NOT_OBSERVED" in r["PALB2"]["penetrance_horizon_note"]


def test_a_refusal_leaves_the_previous_number_untouched():
    """Wiring must not silently change a figure it declined to convert."""
    no_age = _by_gene(_clinical_variant_findings(_cv("LDLR")))
    with_age = _by_gene(_clinical_variant_findings(_cv("LDLR"),
                                                   observed_age=40))
    assert no_age["LDLR"]["prevalence"] == with_age["LDLR"]["prevalence"]


def test_every_clinical_variant_row_carries_the_note_field():
    """Empty is fine; absent is not. A reader must be able to tell that
    the question was asked."""
    for r in _clinical_variant_findings(_cv("PALB2", "BRCA1", "MLH1"),
                                        observed_age=45):
        assert "penetrance_horizon_note" in r


def test_the_module_now_has_a_production_consumer():
    """The defect this file exists to close. A capability nothing calls
    changes no number, however correct it is."""
    import pathlib
    import subprocess
    root = pathlib.Path(__file__).resolve().parents[2]
    hits = subprocess.run(
        ["grep", "-rl", "--include=*.py", "to_horizon", str(root)],
        capture_output=True, text=True).stdout.split()
    production = [h for h in hits
                  if "/tests/" not in h and "penetrance_horizon.py" not in h
                  and "/.claude/" not in h]
    assert production, "to_horizon has no production consumer again"
