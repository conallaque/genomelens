# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G3 W-02 / H-08 / H-15 / L7: whole-gene deletions are screened from read depth when an alignment is attached (2026-12-03).

The urologic section printed "deletions and rearrangements were not assessed" and "this screen cannot see" for HNF1B (the 17q12 recurrent deletion removes it), WT1 (the 11p13 WAGR deletion), DBT, LRIG2
and GREB1L even on a run with an alignment. `core.gene_depth` counts confidently mapped reads over the gene against unique-sequence control windows 2 to 8 megabases away on the same chromosome (beyond the
longest recurrent deletion, about 1.5 Mb) and says what the ratio is consistent with. It is a SCREEN: it sees a deletion of the whole gene (or more), not an exon deletion, and a ratio near one is "consistent
with two copies", not a clinical result. SYNTHETIC counts; the real-genome check is in tools/benchmark/validate_gene_depth.py.
"""
from __future__ import annotations

import pytest

from core.gene_depth import GENES, controls_for, gene_copy_state

LEN = 10_000


class _Src:
    """Reads per base: `gene_density` over the gene's own span, `control_density` elsewhere (with a little deterministic wobble)."""
    def __init__(self, gene_density, control_density, span):
        self.gd, self.cd, self.span = gene_density, control_density, span

    def read_count(self, chrom, start, end, min_mq=30):
        d = self.gd if self.span[0] - 1 <= start and end <= self.span[1] + 1 else self.cd * (1 + 0.04 * (((start // LEN) % 5) - 2) / 2)
        return int(d * (end - start))


def _state(ratio, gene="HNF1B", cd=0.05):
    lo, hi = GENES[gene]["span"]
    return gene_copy_state(_Src(cd * ratio, cd, (lo, hi)), gene)


def test_two_copies_one_copy_and_three_copies_are_told_apart():
    assert _state(1.0)["state"] == "two_copies_consistent"
    assert _state(0.5)["state"] == "one_copy_consistent"
    assert _state(1.5)["state"] == "three_copies_consistent"
    assert 0.45 < _state(0.5)["ratio"] < 0.55 and 0.95 < _state(1.0)["ratio"] < 1.05


def test_in_between_is_inconclusive_not_a_call():
    for r in (0.75, 1.25):
        assert _state(r)["state"] == "inconclusive", r


def test_thin_coverage_calls_nothing():
    s = _state(1.0, cd=0.0005)
    assert s["state"] == "not_assessable" and "depth" in s["reason"]


def test_a_gene_the_screen_does_not_know_is_not_assessable():
    assert gene_copy_state(_Src(1, 1, (0, 1)), "NOTAGENE")["state"] == "not_assessable"


def test_controls_lie_beyond_the_longest_recurrent_deletion_on_the_same_chromosome():
    lo, hi = GENES["HNF1B"]["span"]
    ctl = controls_for("HNF1B")
    assert len(ctl) >= 40 and all(c[0] == "17" for c in ctl)
    assert all(abs((s + e) / 2 - (lo + hi) / 2) >= 2_000_000 for _, s, e in ctl)
    assert all(abs((s + e) / 2 - (lo + hi) / 2) <= 8_000_000 for _, s, e in ctl)


@pytest.mark.parametrize("gene", ["HNF1B", "WT1", "DBT", "LRIG2", "GREB1L"])
def test_every_named_gene_has_coordinates_from_the_transcript_table(gene):
    assert GENES[gene]["chrom"] and GENES[gene]["span"][1] > GENES[gene]["span"][0]


# ── what the condition's headline says (risk/gene_detection/sv.py::depth_status) ────────────────────────────────────────────────────────────────────

from risk.gene_detection.sv import depth_status  # noqa: E402


def _d(gene, state, ratio):
    return {gene: {"gene": gene, "state": state, "ratio": ratio}}


def test_a_halved_gene_becomes_a_call_to_review_and_is_not_classified():
    st, head, note = depth_status("HNF1B-related disease", ["HNF1B"], "small_variants_only", "No pathogenic variant was found.", _d("HNF1B", "one_copy_consistent", 0.52))
    assert st == "structural_call" and "0.52" in head and "consistent with one copy" in head and "call to review" in head and "not a classified finding" in head


def test_two_copies_on_a_small_variants_only_condition_say_no_whole_gene_deletion_is_suggested():
    st, head, _ = depth_status("17q12", ["HNF1B"], "small_variants_only", "No pathogenic variant was found.", _d("HNF1B", "two_copies_consistent", 1.02))
    assert st == "no_deletion_called" and "consistent with two copies" in head and "whole-gene" in head and "not an exon deletion" in head


def test_other_states_and_other_statuses_change_nothing():
    for state in ("inconclusive", "not_assessable", "three_copies_consistent"):
        st, head, note = depth_status("x", ["HNF1B"], "small_variants_only", "H", _d("HNF1B", state, 0.75))
        assert st == "small_variants_only" and head == "H"
    st, head, note = depth_status("x", ["HNF1B"], "pathogenic_detected", "H", _d("HNF1B", "two_copies_consistent", 1.0))
    assert st == "pathogenic_detected" and head == "H"
    assert depth_status("x", ["BRCA1"], "small_variants_only", "H", _d("HNF1B", "one_copy_consistent", 0.5)) == ("small_variants_only", "H", "")


# ── the section prints it under the region-deletion entries ─────────────────────────────────────────────────────────────────────────────────────────

from report.urologic_detection_html import _cannot_read  # noqa: E402

ENTRY = {"id": "uro_hnf1b_17q12", "name": "17q12 recurrent deletion syndrome", "description": {"text": "d"}, "blind_spots": [{"text": "This screen cannot see this deletion."}]}


def test_the_cannot_read_block_adds_the_read_depth_line_when_a_ratio_exists():
    html = _cannot_read([ENTRY], {"HNF1B": {"gene": "HNF1B", "state": "two_copies_consistent", "ratio": 1.02}})
    assert "From the reads:" in html and "1.02" in html and "not suggested" in html and "not a clinical result" in html
    assert "This screen cannot see this deletion." in html, "the entry's own text is kept"


def test_without_a_ratio_the_block_is_exactly_what_it_was():
    plain = _cannot_read([ENTRY])
    assert plain == _cannot_read([ENTRY], None) == _cannot_read([ENTRY], {"HNF1B": {"gene": "HNF1B", "state": "not_assessable"}})
    assert "From the reads" not in plain
