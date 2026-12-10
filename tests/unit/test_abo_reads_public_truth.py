# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ABO O-allele read bands (core/abo_reads.py) against the public 1000 Genomes truth recorded in validation/abo_reads_1000g_validation.tsv (2026-12-02).

Offline: the file holds the read counts measured on the public CRAM slices, so any change to the bands is checked against every recorded sample without a download."""
from __future__ import annotations

import csv
from pathlib import Path

from core import abo_reads

TSV = Path(__file__).resolve().parents[2] / "validation" / "abo_reads_1000g_validation.tsv"


def _rows():
    with TSV.open() as f:
        return list(csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter="\t"))


def test_the_record_covers_every_class():
    rows = _rows()
    by = {c: sum(1 for r in rows if r["truth_copies"] == c) for c in ("0", "1", "2")}
    assert len(rows) == 22 and by == {"0": 6, "1": 10, "2": 6}


def test_the_bands_call_every_recorded_sample_as_its_public_truth():
    for r in _rows():
        f = int(r["insertion_reads"]) / int(r["depth"])
        assert abo_reads.copies_from_fraction(f) == int(r["truth_copies"]), r["sample"]
        assert r["call"] == r["truth_copies"] and r["concordant"] == "yes", r["sample"]


def test_each_recorded_depth_clears_the_indel_depth_floor():
    assert all(int(r["depth"]) >= 2 * abo_reads.MIN_DEPTH for r in _rows())
