# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""R8-05: the curated row's identity flag is printed where the row is.

`core/tier1.py` sets `identity_note` on a tier-1 row whose rsID is not the variant the row names (`core/curated_name_identity.py`); the report
dropped it, so a reader saw a genotype under a gene and variant it does not describe. The flag is printed, not neutralized: under the row's
summary in its category table (visible, outside the "Recommendation & context" fold) and in the recommendation line when the row is listed there."""
from __future__ import annotations

import contextlib
import copy
import io
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
NOTE = ("Flagged, not corrected: the GRCh38 coordinate registry places rs10033464 at chr4:110,799,605 (GRCh38), on chromosome 4, while ClinVar "
        "records KCNN3 only on chromosome 1. The genotype shown is the genotype at this rsID, not at the variant the row names.")


@pytest.fixture(scope="module")
def chip():
    with contextlib.redirect_stdout(io.StringIO()):
        from pipeline.common import load_snp_database, parse_dna_file, tier1_lookup
        df = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
        tier1, apoe = tier1_lookup(df, load_snp_database())
    return tier1, apoe


def _report(tier1, apoe):
    from report.assemble import build_html_report
    with contextlib.redirect_stdout(io.StringIO()):
        return build_html_report(tier1_results=tier1, apoe_genotype=apoe.genotype, ai_results={}, exec_summary=None,
                                 dna_filepath=str(ROOT / "data" / "test_genome.txt"), no_ai=True, model="none")


def test_a_flagged_row_prints_its_note_under_the_row_outside_the_fold(chip):
    tier1, apoe = copy.deepcopy(chip[0]), chip[1]
    row = next(r for r in tier1 if r["rsid"] == "rs10033464")
    row["identity_note"] = NOTE
    html = _report(tier1, apoe)
    from html import escape
    assert html.count(escape(NOTE)) >= 1
    cell = html[html.index('rel="noopener">rs10033464</a>'):]
    cell = cell[:cell.index("</tr>")]
    assert f'<span class="id-note" role="note">&#9888; {escape(NOTE)}</span>' in cell
    assert cell.index('class="id-note"') < cell.index('<details class="var-detail">'), "the flag is not folded away"


def test_a_flagged_row_in_the_recommendations_carries_its_note_there(chip):
    from html import escape

    from report.assemble import _identity_line
    tier1, apoe = copy.deepcopy(chip[0]), chip[1]
    high = next(r for r in tier1 if r.get("significance") == "high" and (r.get("risk_copies") or 0) > 0)
    high["identity_note"] = "Flagged, not corrected: a test note."
    html = _report(tier1, apoe)
    rec = html[html.index('id="recommendations"'):]
    rec = rec[:rec.index("</section>")]
    assert escape("Flagged, not corrected: a test note.") in rec
    import re
    for body in re.findall(r'<span class="rec-body">(.*?)</span></li>', rec, re.S):
        assert "<div" not in body, "a span holds inline content only: the flag is a span drawn as a block"
    assert _identity_line({}) == "" and _identity_line({"identity_note": ""}) == ""


def test_every_flag_printed_is_a_rows_own_and_every_flagged_row_is_printed(chip):
    """Holds with or without reference data installed (with it, the synthetic chip's rs10033464 is flagged by the producer itself)."""
    import re
    from html import escape, unescape
    tier1, apoe = chip
    html = _report(copy.deepcopy(tier1), apoe)
    printed = {unescape(t) for t in re.findall(r'<span class="id-note" role="note">&#9888; (.*?)</span>', html)}
    notes = {r["identity_note"] for r in tier1 if r.get("identity_note")}
    assert printed == notes
    for n in notes:
        assert escape(n) in html
