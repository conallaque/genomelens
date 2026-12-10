# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9 (ledger E-720): the DQB1*06:02 tag counts the allele that marks the haplotype, T at rs3104373, and the other tag is gone (2026-12-04).

The program counted rs3104373 by its allele C, which 74 of 80 people carry, and took the maximum with rs2858884 C: 771 of 785 judged people read positive (PPV 13%). Here the table `pgx.hla.HLA_TAGS` is applied to the
recorded base counts of public 1000 Genomes genomes (tests/fixtures/hla_tags_public_genomes.json) and scored against their HLA types, which were computed by PolyPheMe from exomes and not lab-typed. The same calls are
shown for the old counted allele, and they fail the floor the fix passes.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

import pgx.hla as ph

FIX = json.loads((Path(__file__).resolve().parents[1] / "fixtures" / "hla_tags_public_genomes.json").read_text())["samples"]


def _tags(allele: str):
    return next(a for a in ph.HLA_TAGS if a["allele"] == allele)["tags"]


def _carrier(types: list[str], want: str) -> bool:
    return any(t.strip() == want for t in types)


def _score(tags, locus: str, want: str):
    tp = fp = fn = tn = 0
    for s in FIX.values():
        doses = [s["dose"][t["rsid"]][t["carrier_allele"]] for t in tags if s["dose"].get(t["rsid"], {}).get(t["carrier_allele"]) is not None]
        if not doses:
            continue
        called, truth = max(doses) > 0, _carrier(s[locus], want)
        tp, fp, fn, tn = tp + (called and truth), fp + (called and not truth), fn + (not called and truth), tn + (not called and not truth)
    return tp, fp, fn, tn


def test_the_table_counts_t_at_rs3104373_and_nothing_else_for_dqb1_0602():
    tags = _tags("HLA-DQB1*06:02")
    assert [(t["rsid"], t["carrier_allele"]) for t in tags] == [("rs3104373", "T")]


def test_the_counted_allele_finds_every_carrier_with_a_useful_positive_predictive_value_and_the_old_one_does_not():
    tp, fp, fn, tn = _score(_tags("HLA-DQB1*06:02"), "dqb1", "06:02")
    assert tp + fn >= 40 and fn == 0 and tp / (tp + fp) >= 0.75, (tp, fp, fn, tn)
    old = [{"rsid": "rs3104373", "carrier_allele": "C"}, {"rsid": "rs2858884", "carrier_allele": "C"}]       # what the program counted before
    otp, ofp, ofn, otn = _score(old, "dqb1", "06:02")
    assert otp / (otp + ofp) < 0.25, (otp, ofp, ofn, otn)


def test_the_other_tag_added_nothing_in_a_maximum():
    both = [{"rsid": "rs3104373", "carrier_allele": "T"}, {"rsid": "rs2858884", "carrier_allele": "C"}]
    tp, fp, _, _ = _score(both, "dqb1", "06:02")
    tp1, fp1, _, _ = _score(_tags("HLA-DQB1*06:02"), "dqb1", "06:02")
    assert tp == tp1 and fp > fp1, "taking rs2858884 C with T adds false positives and no carrier"


@pytest.mark.parametrize("locus, want, allele", [("drb1", "15:01", "HLA-DRB1*15:01")])
def test_the_untouched_drb1_tag_still_reads_as_before_on_the_same_genomes(locus, want, allele):
    tp, fp, fn, tn = _score(_tags(allele), locus, want)
    assert tp + fn >= 20 and tp / (tp + fp) >= 0.85
