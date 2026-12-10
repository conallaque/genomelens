# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A35 (2026-11-26; E-162, Lane B's heads-up): a genome the ancestry module calls Admixed American reaches A19's within-ancestry percentile.

Lane B's alias (`pipeline._resolve_ancestry`, `lane-b/E162-admixed-american-alias`) reads the ancestry module's "Admixed American" group as the "Hispanic" group of the carrier-frequency tables, so the person's
ancestry ATTRIBUTE is now observed and has the value "Hispanic". The economics path reads that attribute (`health_economics._prs_superpopulation`), not the module's raw label, and
`risk.prs_ancestry.normalize_population("Hispanic")` returned None, so the CAD percentile of an AMR-called genome stayed European-centered: it puts 32% of 1000 Genomes AMR samples in the top fifth, against 20%
(ledger entry `cad_prs_percentile_at_or_above_80_locus_once`), and the AMR table A19 built for them never applied. One entry in `_NAMES` closes it. Synthetic attributes and the public 1000 Genomes table only.
Needs `lane-b/E162-admixed-american-alias` under it (the whole-path test calls the alias).
"""
from __future__ import annotations

import pytest

from core.person_attribute import model_default, observed, user_supplied
from econ.totals import health_economics as HE
from pipeline import common as C
from risk import prs_ancestry as PA

PANEL = "Coronary Artery Disease"


def test_hispanic_reads_as_the_amr_group_and_nothing_else_moved():
    assert PA.normalize_population("Hispanic") == "AMR" and PA.normalize_population(" HISPANIC ") == "AMR"
    assert {PA.normalize_population(n) for n in ("Admixed American", "american", "AMR")} == {"AMR"}
    assert [PA.normalize_population(n) for n in ("European", "African", "East Asian", "South Asian")] == ["EUR", "AFR", "EAS", "SAS"]
    for label in ("Ashkenazi", "Mediterranean", "Oceanian", "", None, "Latino"):
        assert PA.normalize_population(label) is None, label                        # a label outside the five groups is still never used, and "Latino" is not added


def test_an_amr_called_genome_reaches_the_within_ancestry_percentile_through_the_attribute():
    """The whole path: the ancestry module's label -> the pipeline's attribute (Lane B's alias) -> the economics path's superpopulation -> the CAD row's basis."""
    attribute = C._resolve_ancestry({"primary_population": "Admixed American"}).as_dict()
    assert attribute["value"] == "Hispanic" and attribute["is_observation"] is True
    group = HE._prs_superpopulation(attribute)
    assert group == "AMR"
    (row,) = HE._prs_findings({PANEL: {"tier": "High", "percentile": 99.0, "z_score": 3.5}}, ancestry=group)
    assert row["prs_percentile_basis"] == f"within-ancestry: AMR among {PA.reference_size('AMR')} 1000 Genomes phase 3 samples"
    assert PA.reference_size("AMR") == 347


def test_a_genome_with_no_usable_call_stays_european_centered():
    """A model default, an unknown attribute and a user-supplied label that is not a group are never placed within a group; the percentile then says it is the engine's."""
    assert HE._prs_superpopulation(None) is None
    assert HE._prs_superpopulation(model_default("ancestry", "European", "no population was established").as_dict()) is None
    assert HE._prs_superpopulation(observed("ancestry", "Ashkenazi", "matched").as_dict()) is None
    assert HE._prs_superpopulation(C._resolve_ancestry({"primary_population": "Oceanian"}).as_dict()) is None            # falls to the labeled European default, not an observation
    (row,) = HE._prs_findings({PANEL: {"tier": "High", "percentile": 99.0, "z_score": 3.5}}, ancestry=None)
    assert not row["prs_percentile_basis"].startswith("within-ancestry")


@pytest.mark.parametrize("label,group", [("European", "EUR"), ("African", "AFR"), ("East Asian", "EAS"), ("South Asian", "SAS"), ("Admixed American", "AMR")])
def test_each_of_the_five_real_ancestry_labels_reaches_its_own_table(label, group):
    """The five labels the ancestry module really prints: every one now resolves to its superpopulation through the attribute (before the alias, Admixed American alone did not)."""
    assert HE._prs_superpopulation(C._resolve_ancestry({"primary_population": label}).as_dict()) == group


def test_a_user_stated_hispanic_follows_the_same_rule_as_any_stated_label():
    """`is_observation` decides, as for every other label: a user-supplied value counts only if the attribute class counts it as an observation."""
    attribute = user_supplied("ancestry", "Hispanic", "self-reported").as_dict()
    assert (HE._prs_superpopulation(attribute) == "AMR") is attribute["is_observation"]
