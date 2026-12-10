# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The height trait names the alleles that RAISE height, and the PheWAS height model's GDF5 letter is an allele a genotype can carry (ledger E-170; Lane A's independent re-run of E-164, confirmed against the GWAS Catalog on 27 November 2026).

THE DEFECTS. `risk.traits._trait_height_polygenic` averages the dose of four "tall" alleles and reads above 1.2 as an above-average height tendency, below 0.8 as below-average. Two of its letters were wrong. rs143384 (GDF5) was written T: the site is A/G on the plus strand, T is the reverse-strand
letter for A, and A LOWERS height (Yengo 2022, GCST90245843: -0.08 SD, frequency 0.58; Sakaue 2021 and Chiou 2022 have G raising it), so no genotype ever carried T, its dose was 0 for everyone and about two thirds of people read "Below-average height tendency". rs6060369 was written T, the allele that
LOWERS height (C raises it: Lettre 2008, Sanna 2008, Chiou 2022; He 2015 has T lowering it). The PheWAS height model carried the same dead T at rs143384, with a frequency (0.66) that belongs to neither allele; it now names G (+0.10, frequency 0.41, the European frequency of G in 1000 Genomes).

WHAT THIS PINS. The four letters, what the trait reads for a person with every tall allele, none and a mix, and the PheWAS entry. SYNTHETIC genotypes only.
"""
from __future__ import annotations

import pandas as pd
import pytest

from risk import phewas, traits

#: the allele that RAISES height at each site, from the catalog (rs2275035 has no catalog record: its letter is kept as it was and is not claimed here)
TALL = {"rs6060369": "C", "rs2562784": "G", "rs143384": "G", "rs2275035": "C"}
SHORT = {"rs6060369": "T", "rs2562784": "A", "rs143384": "A", "rs2275035": "T"}


def frame(genotypes):
    return pd.DataFrame({"genotype": list(genotypes.values())}, index=pd.Index(list(genotypes), name="rsid"))


def test_the_height_letters_are_the_alleles_that_raise_height():
    assert dict(traits._HEIGHT_SNPS) == TALL


@pytest.mark.parametrize("genotypes, result", [
    ({rs: a + a for rs, a in TALL.items()}, "Above-average height tendency"),
    ({rs: a + a for rs, a in SHORT.items()}, "Below-average height tendency"),
    ({rs: TALL[rs] + SHORT[rs] for rs in TALL}, "Average height tendency"),
])
def test_the_trait_reads_every_tall_allele_as_above_average_none_as_below_and_one_of_each_as_average(genotypes, result):
    """Before: the person with every tall allele read "Average" (two of the four letters were the other allele or never present) and the heterozygote at every site read "Below-average"."""
    assert traits._trait_height_polygenic(frame(genotypes))["result"] == result


def test_a_genotype_at_the_gdf5_site_always_changes_the_height_reading_with_the_g_allele():
    base = {"rs6060369": "CT", "rs2562784": "AG", "rs2275035": "CT"}
    avg = lambda gdf5: float(traits._trait_height_polygenic(frame({**base, "rs143384": gdf5}))["evidence"].split(": ")[-1])    # noqa: E731
    assert avg("GG") > avg("AG") > avg("AA")


def test_the_phewas_height_model_names_the_gdf5_allele_that_raises_height_with_its_european_frequency():
    (v,) = [v for v in phewas.PHEWAS_TRAITS["Height"]["variants"] if v[0] == "rs143384"]
    assert v[1] == "G" and v[2] == 0.10 and v[3] == 0.41
