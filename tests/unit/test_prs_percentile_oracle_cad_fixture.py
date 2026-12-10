# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The exact percentile agrees with an independent implementation of the same rule on the committed 2,504-genome CAD fixture (ledger E-103; the oracle is Lane A's `model_percentiles`, A28).

The rule, as Lane A wrote it before this function existed: the score is `sum(log_or x dose)` with every dose Binomial(2, af) (Hardy-Weinberg, variants independent), built by convolution on a grid of 1e-4 log-odds units,
each dose's contribution rounded per variant as `round(dose x log_or / 1e-4)` and summed as integers; a sample's percentile is 100 x (P(S < s) + P(S <= s)) / 2. Two separate implementations of that rule giving the
same numbers on 2,504 real genotype vectors is the check that neither has an indexing or rounding slip.

The panel below is FROZEN: the 14-variant CAD panel as it stood on main before Lane A's A25 removed two of the three 9p21 variants, so the test does not move when the panel does. The numbers are Lane A's, from
their note to Lane B of 25 November 2026 (first five samples in the fixture's order, and the share of each ancestry group at or above the 80th and 95th percentile). The fixture is public 1000 Genomes phase 3 data
(14 sites, 2,504 samples, no personal data).
"""
from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from risk.score_distribution import exact_percentile

FIXTURES = Path(__file__).resolve().parents[2] / "data" / "validation" / "fixtures"
#: (rsID, effect allele, log OR, allele frequency): main's CAD panel before A25
PANEL = [
    ("rs10455872", "G", 0.378, 0.07), ("rs3798220", "C", 0.531, 0.02), ("rs10757278", "G", 0.262, 0.5), ("rs1333049", "C", 0.247, 0.49), ("rs2383206", "G", 0.231, 0.49),
    ("rs12740374", "G", 0.148, 0.78), ("rs11591147", "T", -0.598, 0.02), ("rs11206510", "T", 0.14, 0.81), ("rs6511720", "T", -0.163, 0.1), ("rs693", "A", 0.075, 0.51),
    ("rs17465637", "C", 0.11, 0.74), ("rs7173743", "C", 0.085, 0.42), ("rs17228212", "C", 0.06, 0.3), ("rs5882", "G", -0.08, 0.32),
]
FIRST_FIVE = [2.1755, 99.8703, 55.3331, 63.6129, 74.9056]
#: group: (n, share at or above the 80th, share at or above the 95th), exact model
SHARES = {"EUR": (503, 0.2624, 0.1412), "AFR": (661, 0.0272, 0.0061), "AMR": (347, 0.3228, 0.1816), "EAS": (504, 0.3690, 0.1845), "SAS": (489, 0.2454, 0.0961)}


@pytest.fixture(scope="module")
def percentiles():
    with gzip.open(FIXTURES / "cad14_1000g_phase3_samples.txt.gz", "rt") as fh:
        ids = [s.strip() for s in fh if s.strip()]
    group = {}
    with gzip.open(FIXTURES / "integrated_call_samples_v3.20130502.ALL.panel.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] != "sample":
                group[f[0]] = f[2]
    rows = {}
    with gzip.open(FIXTURES / "cad14_1000g_phase3.tsv.gz", "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            rows[f[0]] = (f[1], f[2], f[3:])
    doses = []
    for rsid, ea, _, _ in PANEL:
        ref, alt, gts = rows[rsid]
        assert ea in (ref, alt), (rsid, ea, ref, alt)
        alt_dose = [sum(1 for x in gt.replace("|", "/").split("/") if x == "1") for gt in gts]
        doses.append(alt_dose if ea == alt else [2 - d for d in alt_dose])
    eff = [(b, af) for _, _, b, af in PANEL]
    pct = [exact_percentile(eff, [doses[j][i] for j in range(len(PANEL))]) for i in range(len(ids))]
    return ids, group, pct


def test_the_first_five_samples_get_the_oracles_percentiles(percentiles):
    _, _, pct = percentiles
    assert [round(x, 4) for x in pct[:5]] == pytest.approx(FIRST_FIVE, abs=5e-5)


@pytest.mark.parametrize("g", sorted(SHARES))
def test_each_groups_share_at_or_above_the_80th_and_95th_matches_the_oracle(percentiles, g):
    ids, group, pct = percentiles
    idx = [i for i, s in enumerate(ids) if group[s] == g]
    n, s80, s95 = SHARES[g]
    assert len(idx) == n
    assert round(sum(pct[i] >= 80 for i in idx) / n, 4) == pytest.approx(s80, abs=5e-5)
    assert round(sum(pct[i] >= 95 for i in idx) / n, 4) == pytest.approx(s95, abs=5e-5)
