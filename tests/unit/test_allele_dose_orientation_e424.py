# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`allele_dose` says an effect allele is orientation-verified only when it is an allele of the site (E-424, review round R8-09, 2026-11-28).

THE DEFECT. `orientation_verified` meant "a reference base exists for the site", so the letter T at rs143384 (a site whose reference base is G, with A, C and T as dbSNP alternates) was reported verified, and a letter that
is not an allele of the site at all would have been too: its dose is 0 for everyone. THE RULE. Verified means checked against the GRCh38 plus-strand alleles of the site in the coordinate registry: the letter is the reference base or
a registered alternate. The dose stays callable (the other build's letter at a site inverted between assemblies is a legitimate caller choice, `risk.prs._effect_allele`, and is not an allele of the GRCh38 site either). WHAT THIS DOES
NOT DO: it cannot see a letter that dbSNP lists as a rare alternate and no genome carries (rs143384's T); that class is pinned by the frequency tests (`test_table_frequencies_match_1000g.py`, `test_prs_allele_frequencies_a32.py`),
which every table entry passes. SYNTHETIC genotypes only.
"""
from __future__ import annotations

import pandas as pd
import pytest

from core.locus_resolution import allele_dose
from core.rsid_coordinates import lookup
from risk import mendelian_randomization as mr
from risk import phewas
from risk.prs import PRS_PANELS


def _frame(rsid, genotype=None, **row):
    base = {"genotype": genotype}
    base.update(row)
    return pd.DataFrame([base], index=pd.Index([rsid], name="rsid"))


def _site(rsid):
    c = lookup(rsid)
    assert c is not None and len(c.ref) == 1
    return c.ref.upper(), [a.upper() for a in c.alt_alleles]


def test_an_effect_letter_that_is_the_reference_base_or_a_registered_alternate_is_verified_and_counted():
    ref, alts = _site("rs429358")
    d_ref = allele_dose(_frame("rs429358", ref + alts[0]), "rs429358", ref)
    d_alt = allele_dose(_frame("rs429358", ref + alts[0]), "rs429358", alts[0])
    assert (d_ref.dose, d_ref.orientation_verified, d_ref.callable) == (1, True, True)
    assert (d_alt.dose, d_alt.orientation_verified, d_alt.callable) == (1, True, True)


def test_a_letter_that_is_not_an_allele_of_the_site_is_still_counted_but_not_called_verified():
    ref, alts = _site("rs429358")
    other = next(b for b in "ACGT" if b != ref and b not in alts)
    d = allele_dose(_frame("rs429358", ref + alts[0]), "rs429358", other)
    assert d.callable is True and d.dose == 0 and d.orientation_verified is False and d.reason == "resolved", "counted as the literal letter count it is, and not verified"


def test_a_reference_block_dose_is_verified_only_for_a_letter_that_is_an_allele_of_the_site():
    ref, alts = _site("rs429358")
    other = next(b for b in "ACGT" if b != ref and b not in alts)
    block = _frame("rs429358", None, source="wgs_refblock", alt_dosage=0)
    good, alt, bad = (allele_dose(block, "rs429358", x) for x in (ref, alts[0], other))
    assert (good.dose, good.orientation_verified) == (2, True) and (alt.dose, alt.orientation_verified) == (0, True)
    assert (bad.dose, bad.orientation_verified, bad.callable) == (0, False, True)


def test_a_site_with_no_registry_placement_is_not_verified_as_before():
    d = allele_dose(_frame("rs_not_in_any_registry", "AG"), "rs_not_in_any_registry", "A")
    assert d.callable is True and d.dose == 1 and d.orientation_verified is False


def test_every_effect_letter_of_the_three_tables_that_has_a_registry_placement_is_verified():
    """The tables' own letters verify (the structure test pins them as alleles of their sites): this is the runtime view of the same fact, through the accessor every score uses."""
    entries = [(v["rsid"], v["effect_allele"]) for p in PRS_PANELS.values() for v in p["variants"]]
    entries += [(v[0], v[1]) for d in phewas.PHEWAS_TRAITS.values() for v in d["variants"]]
    entries += [(v[0], v[1]) for m in mr.MR_LIBRARY for v in m["exposure_snps"]]
    placed = [(r, a) for r, a in entries if lookup(r) is not None and lookup(r).ref]
    assert len(entries) >= 190 and len(placed) >= len(entries) - 2, "all but the withdrawn rsID have a placement"
    unverified = [(r, a) for r, a in placed if not allele_dose(_frame(r, a.upper() * 2), r, a.upper()).orientation_verified]
    assert unverified == [], unverified


@pytest.mark.parametrize("rsid, letter", [("rs143384", "T")])
def test_the_case_review_round_r8_found_is_a_registered_alternate_so_only_the_frequency_tests_can_see_it(rsid, letter):
    """rs143384's T is a dbSNP alternate (the site is G with A, C and T seen), so no registry-based check can call it dead: it is dead because no genome carries it, which the observed European frequency shows."""
    ref, alts = _site(rsid)
    assert letter in alts and allele_dose(_frame(rsid, ref + ref), rsid, letter).orientation_verified is True
