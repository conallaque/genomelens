# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HPRC assembly truth for the GBA/HBA readers: the counting rule on synthetic hits, and the committed 9-sample result."""
import json
from pathlib import Path

from tools.benchmark import public_truth_hprc as H

RES = json.loads((Path(__file__).resolve().parents[2] / "validation/public_truth/results/hprc_paralog.json").read_text())


def hit(q, ts, te, ident=0.99, qs=0, qe=None, target="c1"):
    qlen = H.QUERIES[q][2] - H.QUERIES[q][1] + 1
    return {"query": q, "qlen": qlen, "qstart": qs, "qend": qlen if qe is None else qe, "target": target, "tstart": ts, "tend": te, "identity": ident, "strand": "+"}


def test_two_separate_locations_are_two_copies():
    assert H.count_copies([hit("HBA_block", 0, 1741), hit("HBA_block", 3800, 5541)])["HBA_block"] == 2


def test_a_duplicate_report_of_one_location_counts_once():
    assert H.count_copies([hit("HBA_block", 0, 1741), hit("HBA_block", 20, 1700)])["HBA_block"] == 1


def test_partial_or_divergent_hits_do_not_count():
    assert H.count_copies([hit("HBA_block", 0, 900, qe=900), hit("HBA_block", 3800, 5541, ident=0.9)])["HBA_block"] == 0


def test_the_committed_result_matches_truth_for_all_nine_samples_and_names_its_inputs():
    assert RES["summary"]["n"] == 9 and RES["summary"]["hba_total_match"] == 9 and RES["summary"]["gba_match"] == 9
    assert len(RES["assemblies"]) == 18 and all(a["assembly_md5_listed"] and a["assembly_url"].startswith("https://") for a in RES["assemblies"])
    assert RES["summary"]["non_normal_in_truth"] == ["NA18945"]        # an HBA triplication (5 copies): the reader called it
