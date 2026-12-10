# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PRS effect alleles are GRCh38 plus-strand (2026-09-26 strand sweep).

`allele_dose` counts the letter in a plus-strand genotype, so a coding-strand
effect allele scored zero for every carrier and moved the panel's percentile.
Each case: dbSNP plus-strand REF + effect allele; the carrier dose must be 1.
"""
import pandas as pd
import pytest

from risk import prs

# rsid: (plus REF, plus effect allele) from dbSNP SPDI and the named change
PLUS = {
    "rs693": ("G", "A"), "rs3803662": ("G", "A"), "rs17879961": ("A", "G"),
    "rs1799966": ("T", "C"), "rs861539": ("G", "A"), "rs2736098": ("C", "T"),
    "rs744373": ("A", "G"), "rs610932": ("G", "T"), "rs2229616": ("C", "T"),
    "rs5082": ("A", "G"), "rs6232": ("T", "C"),
}


def _v(rsid):
    return next(x for p in prs.PRS_PANELS.values() for x in p["variants"]
                if x["rsid"] == rsid)


def _df(rsid, gt):
    return pd.DataFrame({"genotype": [gt]}, index=pd.Index([rsid], name="rsid"))


@pytest.mark.parametrize("rsid", sorted(PLUS))
def test_effect_allele_is_plus_strand(rsid):
    ref, eff = PLUS[rsid]
    v = _v(rsid)
    assert v["effect_allele"] == eff
    obs = prs._dosage(_df(rsid, ref + eff), rsid, prs._effect_allele(_df(rsid, ref + eff), v))
    assert obs.callable and obs.dose == 1


@pytest.mark.parametrize("gt,dose", [("TT", 2), ("TC", 1), ("CC", 0),
                                     ("AA", 2), ("AG", 1), ("GG", 0)])
def test_msmb_reads_either_build(gt, dose):
    """chr10q11 is inverted between builds: GRCh37 T>C, GRCh38 A>G."""
    v = _v("rs10993994")
    df = _df("rs10993994", gt)
    assert prs._dosage(df, "rs10993994", prs._effect_allele(df, v)).dose == dose


# gnomAD genome frequency of the stored plus-strand effect allele (dbSNP,
# fetched 2026-09-26). A panel af that belongs to the OTHER allele shifts
# every genome's z-score (round 9, P3: CAD median percentile 16.8).
_GNOMAD = {"rs12740374": ("G", 0.779), "rs2287019": ("C", 0.835),
           "rs10086908": ("T", 0.724), "rs1476679": ("T", 0.779),
           "rs693": ("A", 0.511), "rs3803662": ("A", 0.276)}


@pytest.mark.parametrize("rsid", sorted(_GNOMAD))
def test_panel_af_is_the_frequency_of_the_counted_allele(rsid):
    v = _v(rsid)
    letter, f = _GNOMAD[rsid]
    assert v["effect_allele"] == letter
    assert abs(v["af"] - f) <= 0.15, (rsid, v["af"], f)


def test_the_1p13_locus_is_counted_once():
    cad = next(p for n, p in prs.PRS_PANELS.items() if "Coronary" in n)
    ids = {x["rsid"] for x in cad["variants"]}
    assert len(ids & {"rs646776", "rs599839", "rs12740374"}) == 1
