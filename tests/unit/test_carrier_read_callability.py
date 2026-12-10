# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The carrier panel read from the alignment reaches the carrier result and the carrier page, never a dollar figure (lane B, phase 3; blocker ASSESS_CARRIER_CALLABILITY_IS_LOGGED_ONLY).

THE GAP. With an alignment attached the pipeline read each carrier-panel position from the reads (`assess_carrier_callability`: screened negative, alternate allele in the reads, not assessable, not covered) and
wrote the result into the run log, nowhere else. A callset cannot tell a reference position from one that was never sequenced, so the reads are the only thing that can, and a reader of the report never saw it.
Now the states ride the carrier result as `read_callability` and the carrier page shows them in a block of their own. What an assessed negative is worth is a value rule nobody has made; the answer chosen is
nothing: the reproductive figure is computed from the callset's positives alone and these states change it not at all. SYNTHETIC reads and records only; no genome is read.
"""
from __future__ import annotations

from types import SimpleNamespace

import pytest

from core.reads import assess_carrier_callability
from pipeline.context import RunContext
from pipeline.stages import separate_arms
from report.pages.carrier import build_carrier_html
from risk.carrier import _NOT_SCREENED_STATUSES, CARRIER_VARIANTS
from risk.contracts import CarrierResult


class _Cov:
    n_reads, effective_depth, mq50_frac = 40, 30.0, 1.0

    def verdict(self):
        return "usable"


class _Reads:
    """Depth everywhere; the A/C/G/T counts at every position scripted by `base`."""

    def __init__(self, base=None):
        self._base = base or {"A": 30, "C": 0, "G": 0, "T": 0}

    def depth_profile(self, chrom, start, end):
        return _Cov()

    def allele_counts(self, chrom, pos):
        return SimpleNamespace(counts=dict(self._base))

    def indel_support(self, chrom, pos, ref_len=1, **kw):
        return {"indel_reads": 0, "depth": 30}


def _stage(reads, **fields):
    """Run stage 16 on a context holding `reads` (when given) and exactly the fields passed."""
    ctx = RunContext(SimpleNamespace(dna_file="/nonexistent.vcf"))
    ctx.performed_from_reads = {}
    ctx.ancestry_result = None
    if reads is not None:
        ctx.read_source = reads
    for k, v in fields.items():
        setattr(ctx, k, v)
    separate_arms.run(ctx)
    return ctx


# ── the stage ───────────────────────────────────────────────────────────────────────────────────

def test_the_stage_puts_the_reads_states_on_the_carrier_result():
    reads = _Reads()
    ctx = _stage(reads, carrier_result={"carriers": [], "affected": [], "untested": []})
    got = ctx.carrier_result["read_callability"]
    assert got == assess_carrier_callability(reads, whole_panel=True)
    screened = sum(1 for e in CARRIER_VARIANTS if e.get("panel_status") not in _NOT_SCREENED_STATUSES)
    assert screened == 46, "the 51 panel entries less the five the panel does not screen (three retired identities, a redundant representation and ATP7B K832R, a benign polymorphism)"
    assert got["n_positions"] == screened and sum(got["counts"].values()) == screened
    assert {"screened_negative", "alternate_observed", "not_assessable", "not_covered"} == set(got["counts"])


def test_no_alignment_attaches_nothing():
    ctx = _stage(None, carrier_result={"carriers": [], "affected": [], "untested": []})
    assert "read_callability" not in ctx.carrier_result


def test_a_carrier_result_that_is_none_is_left_alone():
    """Stage 6 puts a placeholder None in the context when the carrier screen did not run; the reads are still scanned and logged, and nothing is attached to None."""
    ctx = _stage(_Reads(), carrier_result=None)
    assert ctx.carrier_result is None


def test_the_states_are_never_priced():
    """The same callset positive and two opposite sets of reads give the same reproductive figure: every position a screened negative, and every one carrying the alternate allele."""
    carriers = {"carriers": [{"gene": "CFTR", "rsid": "rs75961395", "variant": "G85E"}], "affected": [], "untested": []}
    clean = _stage(_Reads({"A": 0, "C": 0, "G": 0, "T": 0}), carrier_result={**carriers})
    loud = _stage(_Reads({"A": 15, "C": 15, "G": 15, "T": 15}), carrier_result={**carriers})
    assert clean.carrier_result["read_callability"]["counts"] != loud.carrier_result["read_callability"]["counts"], "the two scripts must actually differ"
    assert "reproductive_econ" in clean.__dict__ and clean.reproductive_econ == loud.reproductive_econ


def test_the_contract_documents_the_key():
    assert "read_callability" in CarrierResult.__annotations__


# ── the page ────────────────────────────────────────────────────────────────────────────────────

def rec(rsid, gene, variant):
    return {"rsid": rsid, "gene": gene, "variant": variant, "disease": "a condition", "inheritance": "AR", "genotype": "AG", "pathogenic_allele": "G"}


def position(state, reason, gene="GENE"):
    return {"gene": gene, "state": state, "reason": reason, "effective_depth": 30.0, "mq50_frac": 1.0}


def carrier_result(**extra):
    base = {
        "affected": [], "carriers": [rec("rs1", "CFTR", "G85E")], "not_carriers": [], "unresolved": [],
        "untestable": [rec("rs4", "HFE", "C282Y"), rec("rs5", "PAH", "R408W")], "untested": [],
    }
    return {**base, **extra}


READ = {
    "n_positions": 5,
    "counts": {"screened_negative": 2, "alternate_observed": 2, "not_assessable": 1, "not_covered": 0},
    "positions": {
        "rs1": position("alternate_observed", "12 of 30 usable reads carry the alternate allele G: the reads show the variant, whatever the callset says", "CFTR"),
        "rs2": position("alternate_observed", "9 of 30 usable reads carry the alternate allele T: the reads show the variant, whatever the callset says", "F5"),
        "rs3": position("not_assessable", "mapping quality cannot support a call here (20% of reads at MQ>=50)", "SMN1"),
        "rs4": position("screened_negative", "covered at usable depth; 0 of 30 reads carry the alternate allele G", "HFE"),
        "rs5": position("screened_negative", "covered at usable depth; 0 of 31 reads carry the alternate allele T", "PAH"),
    },
}


def test_no_read_states_means_no_block_and_the_rest_of_the_page_is_unchanged():
    plain = build_carrier_html(carrier_result())
    assert "Read from the alignment" not in plain
    assert build_carrier_html(carrier_result(read_callability={})) == plain
    assert build_carrier_html(carrier_result(read_callability={"positions": {}})) == plain


def test_the_block_is_added_to_the_page_and_nothing_else_moves():
    plain = build_carrier_html(carrier_result())
    html = build_carrier_html(carrier_result(read_callability=READ))
    start, end = html.index('<div class="carr-reads"'), html.index("\n</section>")
    assert html.replace("\n" + html[start:end], "") == plain, "taking the block (and the line it sits on) out leaves the page exactly as it was without the states"
    assert html.index('id="carrier-status"') < start < end, "the block sits inside the carrier section, after everything the callset says"


def test_a_page_without_read_states_is_byte_for_byte_the_page_it_was_before_the_block_existed():
    """The golden check found a blank line added to every report's carrier section: an empty placeholder on a line of its own. These hashes are the page as it was at the commit before the block
    (two small inputs); a run with no alignment must write exactly that. The section heading is now written in sentence case (the report's headings follow one rule), and that is the only change: with "Carrier Status & Pathogenic Variants" put back in title case, the two pages hash to the earlier values 6e36cb6e8f4f09ed3fad3a257cea3078a6f702bea19a26b09024f8461d188dfc and 5da37911b2215a35f8479330f8d43c787f5945b0ed832105cf765a9ee26d57b4."""
    import hashlib
    empty = {"affected": [], "carriers": [], "not_carriers": [], "unresolved": [], "untestable": [], "untested": []}
    assert hashlib.sha256(build_carrier_html(empty).encode("utf-8")).hexdigest() == "454c0ede1319c3f3343b061c51e455fae3b836a80ed548e73307f4fb581cb8c8"
    assert hashlib.sha256(build_carrier_html(carrier_result()).encode("utf-8")).hexdigest() == "8db6c0df850e2634f341e84c9b14f5c5315970cff108e62ceef079c9d915ffa4"


def test_the_block_says_what_each_state_means_and_that_only_a_screened_negative_is_a_negative():
    block = build_carrier_html(carrier_result(read_callability=READ))
    block = block[block.index('<div class="carr-reads"'):block.index("</section>")]
    assert "2 screened negative" in block and "2 with the alternate allele in the reads" in block and "1 not assessable" in block and "0 not covered" in block
    assert "Only the first is a negative result" in block
    assert "Not a negative result" in block                       # on the not-assessable line
    assert "SMN1 (rs3): mapping quality cannot support a call here" in block


def test_an_alternate_allele_in_the_reads_says_how_the_callset_stands_to_it():
    """Called, counted no copy, or silent are three different relations, and only the last is "the callset may have missed it"."""
    res = carrier_result(not_carriers=[rec("rs7", "MEFV", "M694V")])
    reads = {**READ, "counts": {"alternate_observed": 3}, "positions": {
        "rs1": READ["positions"]["rs1"], "rs2": READ["positions"]["rs2"], "rs7": position("alternate_observed", "8 of 30 usable reads carry the alternate allele C: the reads show the variant, whatever the callset says", "MEFV")}}
    block = build_carrier_html({**res, "read_callability": reads})

    def line(label):
        start = block.index(label)
        return block[start:block.index("</div>", start)]

    assert "CFTR G85E (rs1): 12 of 30 usable reads carry the alternate allele G" in block
    assert "Also called in the callset." in line("CFTR G85E (rs1)")
    assert "The callset is silent here</strong>: it may have missed the variant." in line("F5 (rs2)")
    assert "The callset read this position and counted no copy</strong>: the reads and the callset disagree." in line("MEFV M694V (rs7)")
    assert "may have missed" not in line("MEFV M694V (rs7)") and "may have missed" not in line("CFTR G85E (rs1)")
    assert "Confirm by clinical sequencing before acting on it." in block


def test_a_negative_the_callset_could_not_make_is_said_to_answer_what_the_callset_left_open():
    block = build_carrier_html(carrier_result(read_callability=READ))
    assert "Screened negative from the reads:</strong> HFE C282Y (rs4), PAH R408W (rs5)." in block
    assert "2 of these are listed above as not assessed, because the callset is silent about them; the reads answer it." in block
    lone = {**READ, "positions": {"rs4": READ["positions"]["rs4"]}}
    one = build_carrier_html(carrier_result(read_callability=lone, untestable=[]))
    assert "listed above as not assessed" not in one


def test_the_block_never_carries_a_dollar_figure():
    block = build_carrier_html(carrier_result(read_callability=READ))
    block = block[block.index('<div class="carr-reads"'):block.index("</section>")]
    assert "$" not in block and "No dollar value is attached to any of them." in block


def test_text_that_comes_from_the_reads_is_escaped():
    hostile = {**READ, "positions": {"rs3": position("not_assessable", "<script>alert(1)</script> & more", "<b>X</b>")}, "counts": {"not_assessable": 1}}
    html = build_carrier_html(carrier_result(read_callability=hostile))
    assert "<script>alert(1)</script>" not in html and "&lt;script&gt;alert(1)&lt;/script&gt;" in html and "<b>X</b>" not in html


@pytest.mark.parametrize("state, heading", [
    ("not_covered", "Not covered by the reads:"),
    ("not_assessable", "Not assessable from these reads:"),
    ("alternate_observed", "Alternate allele seen in the reads:"),
    ("screened_negative", "Screened negative from the reads:"),
])
def test_each_state_gets_its_own_line_only_when_a_position_is_in_it(state, heading):
    only = {"n_positions": 1, "counts": {state: 1}, "positions": {"rs9": position(state, "why")}}
    html = build_carrier_html(carrier_result(read_callability=only))
    assert heading in html
    others = {"not_covered": "Not covered by the reads:", "not_assessable": "Not assessable from these reads:", "alternate_observed": "Alternate allele seen in the reads:",
              "screened_negative": "Screened negative from the reads:"}
    for s, h in others.items():
        if s != state:
            assert h not in html
