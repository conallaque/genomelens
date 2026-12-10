# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-181: a curated row tier 1 refuses reads as not assessable in its table, is counted as not assessable, and its reason is printed.

`core.tier1.tier1_lookup` returns a refused row with `risk_copies = 0` (a guard, so no sum can make it an affected call), `unresolved = True`
and its reason. The report read the 0 as a count: the Risk Alleles cell said "None", the category header and the file-counts tile left the
row out of "not assessable", and the reason sat inside the collapsed "Recommendation & context" fold. The project's rule is that a row a check
cannot settle surfaces flagged (`report/dosage.py::is_unresolved`, `report/assemble.py::_unresolved_line`)."""
from __future__ import annotations

import contextlib
import copy
import io
import re
from html import escape
from pathlib import Path

import pytest

from core.provenance_labels import COMPUTED_NOT_PUBLISHED as COMPUTED_NOT_PUBLISHED_LABEL
from report.dosage import (
    carries_risk_copies,
    dosage_sort_key,
    is_unresolved,
    unresolved_dosage_count,
)

ROOT = Path(__file__).resolve().parents[2]
REASON = ("the strand of this row is not established, so the plus-strand genotype AA at rs0 is not scored: a test reason "
          "with <angle> & ampersand")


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


def _refuse(tier1):
    """Refuse one row that tier 1 read cleanly as 0 copies, the way tier 1 refuses (0 copies kept, flag and reason set)."""
    row = next(r for r in tier1 if r.get("risk_copies") == 0 and not r.get("unresolved") and not r.get("is_cross_ref"))
    row["unresolved"], row["unresolved_reason"] = True, REASON
    return row


def _row_html(html, rsid):
    i = html.index(f'rel="noopener">{rsid}</a>')
    return html[html.rindex("<tr", 0, i):html.index("</tr>", i)]


def _section(html, row_html):
    start = html.rindex('<details class="cat-section"', 0, html.index(row_html))
    return html[start:html.index("</details>\n", html.index(row_html))]


def test_the_helpers_treat_a_refused_row_as_not_assessed():
    refused = {"rsid": "rs1", "gene": "B", "risk_copies": 0, "unresolved": True}
    indel = {"rsid": "rs2", "gene": "C", "risk_copies": None, "unresolved": True}
    zero = {"rsid": "rs3", "gene": "A", "risk_copies": 0, "unresolved": False}
    one = {"rsid": "rs4", "gene": "D", "risk_copies": 1}
    assert [is_unresolved(r) for r in (refused, indel, zero, one)] == [True, True, False, False]
    assert unresolved_dosage_count([refused, indel, zero, one]) == 2
    assert not carries_risk_copies(refused)
    # a refusal that somehow kept a count never reads as carrying, and it sorts with the unassessed rows, after every measured one
    assert not carries_risk_copies({**refused, "risk_copies": 2})
    order = [r["rsid"] for r in sorted([refused, indel, zero, one], key=dosage_sort_key)]
    assert order == ["rs4", "rs3", "rs1", "rs2"]


def _tile(h, label):
    m = re.search(rf'<div class="stat-n">(\d+)</div>\s*<div class="stat-l">{label}</div>', h)
    return int(m[1]) if m else 0


def _head_n(h, row_html, words):
    m = re.search(rf"(\d+) {words}", _section(h, row_html).split("</summary>", 1)[0])
    return int(m[1]) if m else 0


def test_a_refused_row_reads_not_interpreted_in_its_table_with_its_reason_outside_the_fold(chip):
    """A row tier 1 read and refused is "not interpreted", never "not assessable" (the author, 2026-11-29: only a no-call is missing data)."""
    tier1, apoe = copy.deepcopy(chip[0]), chip[1]
    base_html = _report(copy.deepcopy(tier1), apoe)
    row = _refuse(tier1)
    html = _report(tier1, apoe)
    tr = _row_html(html, row["rsid"])
    assert "● None" not in tr and "— not interpreted" in tr and "not assessable" not in tr
    assert "unresolved-row" in tr.split(">", 1)[0]
    note = f'<span class="unres-note" role="note"><strong>Not interpreted:</strong> {escape(REASON)}</span>'
    assert note in tr
    if '<details class="var-detail">' in tr:
        assert tr.index(note) < tr.index('<details class="var-detail">'), "the reason is not folded away"
    base_tr = _row_html(base_html, row["rsid"])
    assert _head_n(html, tr, "not interpreted") == _head_n(base_html, base_tr, "not interpreted") + 1
    assert _tile(html, "Not Interpreted") == _tile(base_html, "Not Interpreted") + 1
    assert _tile(html, "Not Assessable") == _tile(base_html, "Not Assessable")


def test_a_no_call_row_is_the_only_not_assessable_row(chip):
    tier1, apoe = copy.deepcopy(chip[0]), chip[1]
    row = _refuse(tier1)
    row.update(call_state="no_call", risk_copies=None, my_genotype="", unresolved_reason="no genotype at this position", evidence="no_call")
    html = _report(tier1, apoe)
    tr = _row_html(html, row["rsid"])
    assert "— not assessable" in tr and "<strong>Not assessable:</strong> no genotype at this position" in tr
    assert _head_n(html, tr, r"not assessable \(no genotype\)") == 1
    assert _tile(html, "Not Assessable") == 1


def test_every_unassessed_row_prints_its_reason_and_the_counts_agree(chip):
    from report.dosage import no_call_count, not_interpreted_count
    tier1, apoe = copy.deepcopy(chip[0]), chip[1]
    _refuse(tier1)
    html = _report(tier1, apoe)
    # a row is printed in its own category's table and in each table it is cross-referenced from: every printed copy carries the note
    trs = re.findall(r'<tr class="([^"]*)">(.*?)</tr>', html, re.S)
    unassessed = [body for cls, body in trs if "unresolved-row" in cls.split()]
    assert unassessed and all('<span class="unres-note" role="note">' in body for body in unassessed)
    assert len(re.findall(r'<span class="unres-note" role="note">', html)) == len(unassessed)
    assert "● None" not in "".join(_row_html(html, r["rsid"]) for r in tier1 if is_unresolved(r))
    assert _tile(html, "Not Interpreted") == not_interpreted_count(tier1) and _tile(html, "Not Assessable") == no_call_count(tier1)


# ── the project's ruling (2026-11-29): a row whose strand is not confirmed shows its expected count, as an estimate ──
EST = {"expected_copies": 0.7, "p_plus": 0.3, "copies_if_plus": 0, "copies_if_other": 1,
       "basis": "from the plus-strand allele frequencies of the site", "source": "1000 Genomes phase 3",
       "source_url": "https://www.internationalgenome.org/"}


def _estimate(tier1):
    row = next(r for r in tier1 if r.get("risk_copies") == 0 and not r.get("unresolved") and not r.get("is_cross_ref"))
    row["strand_estimate"] = dict(EST)
    return row


def test_the_helpers_count_an_estimated_row_apart_from_confirmed_and_unassessed():
    from report.dosage import estimated_dosage_count, strand_estimate_of
    est = {"rsid": "rs5", "gene": "E", "risk_copies": 0, "unresolved": False, "strand_estimate": dict(EST)}
    zero = {"rsid": "rs3", "gene": "A", "risk_copies": 0}
    refused = {"rsid": "rs1", "gene": "B", "risk_copies": 0, "unresolved": True}
    rows = [refused, est, zero]
    assert strand_estimate_of(est)["expected_copies"] == 0.7 and strand_estimate_of(zero) is None
    assert estimated_dosage_count(rows) == 1 and unresolved_dosage_count(rows) == 1
    assert not carries_risk_copies(est) and not is_unresolved(est)
    # even if the producer also marks it unresolved, an estimate is shown as an estimate
    assert not is_unresolved({**est, "unresolved": True})
    assert [r["rsid"] for r in sorted(rows, key=dosage_sort_key)] == ["rs3", "rs5", "rs1"]
    for bad in ({**EST, "p_plus": 1.5}, {**EST, "expected_copies": None}, {**EST, "copies_if_plus": True}):
        with pytest.raises((TypeError, ValueError)):
            strand_estimate_of({"strand_estimate": bad})


def test_an_estimated_row_shows_its_expected_count_flag_readings_and_source_without_hover(chip):
    tier1, apoe = copy.deepcopy(chip[0]), chip[1]
    base_html = _report(copy.deepcopy(tier1), apoe)
    row = _estimate(tier1)
    html = _report(tier1, apoe)
    tr = _row_html(html, row["rsid"])
    assert "● None" not in tr and "not assessable" not in tr
    assert "&asymp;0.7 copies (estimated)" in tr
    note = re.search(r'<span class="est-note" role="note">(.*?)</small></span>', tr, re.S)
    assert note, "the flag is printed under the row"
    text = re.sub(r"<[^>]+>", "", note[1])
    for want in ("Estimated: strand not confirmed.", "Read on the plus strand, 0 copies", "read on the other strand, 1 copy",
                 "plus-strand reading is right 0.30", escape(EST["basis"]), "0.30 &times; 0 + 0.70 &times; 1 &asymp; 0.70",
                 "An estimate, not a genotype call.", "Source: 1000 Genomes phase 3"):
        assert want in text, want
    if '<details class="var-detail">' in tr:
        assert tr.index('class="est-note"') < tr.index('<details class="var-detail">')
    head = _section(html, tr).split("</summary>", 1)[0]
    base_head = _section(base_html, _row_html(base_html, row["rsid"])).split("</summary>", 1)[0]
    assert "1 estimated" in head and head.count("not assessable") == base_head.count("not assessable")
    assert re.search(r'<div class="stat-n">1</div>\s*<div class="stat-l">Estimated</div>', html)
    # not a confirmed risk allele: the confirmed count is unchanged
    def risk(h):
        return re.search(r'<div class="stat-n">(\d+)</div>\s*<div class="stat-l">Risk Alleles Found</div>', h)[1]
    assert risk(html) == risk(base_html)


def test_lane_b_shape_risk_copies_none_reads_as_estimated_with_reason_and_carrier_probability(chip):
    """Lane B's producer shape: `risk_copies` None, `unresolved` False, `risk_copies_estimated`, `expected_risk_copies`, and the estimate."""
    from report.dosage import effective_risk_copies
    tier1, apoe = copy.deepcopy(chip[0]), chip[1]
    row = _estimate(tier1)
    row.update(risk_copies=None, unresolved=False, unresolved_reason="", risk_copies_estimated=True, expected_risk_copies=0.7)
    row["strand_estimate"].update(flag="estimated: strand not confirmed", reason="The strand of this row is not established.")
    assert effective_risk_copies(row) == 0.7 and effective_risk_copies({"risk_copies": 2}) == 2
    tr = _row_html(_report(tier1, apoe), row["rsid"])
    assert "&asymp;0.7 copies (estimated)" in tr and "not assessable" not in tr
    assert "Probable carrier (p=0.70)." in tr and "Why the strand is not confirmed: The strand of this row is not established." in tr


def test_the_start_here_and_clinician_counts_keep_an_estimated_row_as_not_settled():
    from report.clinician_packet import _counts
    rows = [{"significance": "low", "risk_copies": None, "unresolved": False, "strand_estimate": dict(EST)},
            {"significance": "low", "risk_copies": 0, "unresolved": True}]
    assert _counts({"variants": rows})["unresolved"] == 2


def test_the_markers_page_prints_an_estimate_as_one():
    from report.dosage import strand_estimate_of
    from risk.intelligence_markers import _database_row
    r = _database_row({"rsid": "rs1", "variant_name": "v", "my_genotype": "AG", "risk_allele": "A", "risk_copies": None,
                       "unresolved": False, "strand_estimate": dict(EST)})
    assert strand_estimate_of(r)["expected_copies"] == 0.7
    assert "strand_estimate" not in _database_row({"rsid": "rs2", "risk_copies": 1})


def test_a_computed_value_carries_the_owners_label_and_an_unknown_label_is_refused(chip):
    """GC rs7041-type rows: tier 1 computes a value under the site's plausible pairs, labeled with the third shared label (`core.provenance_labels.COMPUTED_NOT_PUBLISHED`, read, never typed)."""
    from core.provenance_labels import COMPUTED_NOT_PUBLISHED
    from report.dosage import strand_estimate_of, value_provenance
    tier1, apoe = copy.deepcopy(chip[0]), chip[1]
    row = _estimate(tier1)
    row.update(risk_copies=None, unresolved=False, risk_copies_estimated=True)
    row["strand_estimate"].update(provenance=COMPUTED_NOT_PUBLISHED, p_plus=0.5, expected_copies=0.5,
                                  basis="both stored letters name the site's pair A/C; equal weight", reason="the letters of this row are not established")
    tr = _row_html(_report(tier1, apoe), row["rsid"])
    assert "&asymp;0.5 copies (calculated)" in tr and "not assessable" not in tr
    assert 'data-prov="computed"' in tr and f">{escape(COMPUTED_NOT_PUBLISHED)}</span>" in tr
    text = re.sub(r"<[^>]+>", "", tr)
    for want in (f"{COMPUTED_NOT_PUBLISHED}.", "Counted with the row's stored letter, 0 copies",
                 "counted with the other letter of the site, 1 copy", "Weight given to the first 0.50",
                 "A calculated value, not a genotype call.", "Why: The letters of this row are not established."):
        assert want in text, want
    assert value_provenance({}) == "Estimated" and value_provenance({"provenance": COMPUTED_NOT_PUBLISHED}) == COMPUTED_NOT_PUBLISHED
    with pytest.raises(ValueError):
        strand_estimate_of({"strand_estimate": {**EST, "provenance": "Guessed"}})


def test_only_call_state_no_call_says_no_genotype():
    from report.assemble import _unresolved_line
    line = _unresolved_line({"risk_copies": None, "unresolved": True, "call_state": "no_call", "unresolved_reason": "no genotype at this position"})
    assert "Not assessable:</strong> no genotype at this position" in line
    other = _unresolved_line({"risk_copies": 0, "unresolved": True, "unresolved_reason": "x", "my_genotype": "--"})
    assert "Not interpreted:</strong> x" in other and "Not assessable" not in other


def test_a_row_tier_1_does_not_interpret_says_so_and_is_not_called_missing():
    from report.assemble import _risk_cell, _unresolved_line
    row = {"risk_copies": 0, "unresolved": True, "not_interpreted": True, "my_genotype": "CC",
           "unresolved_reason": "the risk letter is the reference; the genotype is shown and not interpreted"}
    assert "not interpreted" in _risk_cell(row) and "not assessable" not in _risk_cell(row)
    line = _unresolved_line(row)
    assert "<strong>Not interpreted:</strong> the risk letter is the reference" in line and "Not assessable" not in line


def _table_invariant(html, tier1):
    """In the comprehensive table, "not assessable" only on a no-call row, and "● None" only on a counted row with 0 copies."""
    from report.dosage import is_no_call
    by_rsid = {r["rsid"]: r for r in tier1}
    bad = []
    for _cls, body in re.findall(r'<tr class="([^"]*)">(.*?)</tr>', html, re.S):
        m = re.search(r'rel="noopener">([^<]+)</a>', body)
        if not m or 'class="rsid-cell"' not in body or m[1] not in by_rsid:
            continue
        r = by_rsid[m[1]]
        if "not assessable" in body.lower() and not is_no_call(r):
            bad.append((m[1], "not assessable"))
        if "● None" in body and not (r.get("risk_copies") == 0 and not r.get("unresolved") and not r.get("strand_estimate")):
            bad.append((m[1], "None"))
    return bad


def test_the_comprehensive_table_has_no_other_not_assessable_or_none_cell(chip):
    """The author (2026-11-29, "no errors lets fix it"): every curated row is counted, valued, not interpreted, or a no-call, and only the
    no-call reads "not assessable"; "● None" means a counted zero and nothing else."""
    tier1, apoe = copy.deepcopy(chip[0]), chip[1]
    free = [r for r in tier1 if r.get("risk_copies") == 0 and not r.get("unresolved") and not r.get("is_cross_ref")]
    free[0].update(risk_copies=None, unresolved=False, risk_copies_estimated=True, strand_estimate=dict(EST))
    free[1].update(risk_copies=None, unresolved=False, risk_copies_estimated=True,
                   strand_estimate={**EST, "provenance": COMPUTED_NOT_PUBLISHED_LABEL, "expected_copies": 0.0, "copies_if_other": 0})
    free[2].update(unresolved=True, not_interpreted=True, unresolved_reason="the genotype is shown and not interpreted")
    free[3].update(unresolved=True, call_state="no_call", risk_copies=None, my_genotype="", unresolved_reason="no genotype at this position")
    free[4].update(unresolved=True, unresolved_reason="an older refusal with no state")   # defensive: still "not interpreted"
    html = _report(tier1, apoe)
    assert _table_invariant(html, tier1) == []
    assert html.lower().count("— not assessable") >= 1
