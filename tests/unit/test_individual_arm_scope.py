# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The individual economic arm does not vary with the genome — so it must say so.

WHAT THIS LOCKS, AND WHY IT IS NOT THE OBVIOUS ASSERTION
--------------------------------------------------------
The obvious ratchet here would be "two materially different genomes must not
produce an identical individual total". This module deliberately does NOT
assert that, and the reason matters enough to state before the code.

On the GIAB Ashkenazim trio at HEAD, the individual arm returns an identical
$5,937 for HG002, HG003 and HG004 off 22, 28 and 18 economic records. That is
not a wiring bug. Every record produced by `_econ_record` — the parametric
producer behind PGx, HLA, carrier, ACMG and clinical-variant findings — is
routed to `not_monetized` by the gate in `analyze_personal_economics`, because
the curated per-condition model and the parametric one disagree by 107x-1,332x
where both can be computed, and the parametric figure is the report's answer.
That refusal is a deliberate, documented modeling decision.

So a test demanding the total vary would be unsatisfiable without inflating it
— re-enabling a pricing path the author disabled on purpose, or inventing a
per-genome multiplier. It would read as a standing invitation to make the
number move, which is the one repair nobody wants.

What was actually wrong is narrower and fixable: the sheet published that
figure under the label "of acting on your results" with no statement of how
few records it covers. So this module locks the DISCLOSURE, not the variance:

  1. The arm demonstrably sees three different genomes (`n_not_monetized`
     differs: 20 / 26 / 16) and still returns one number.
  2. Therefore the sheet must state the ratio it actually reflects.

Failure of (2) while (1) holds is the regression this file exists to catch. If
a future change makes the total genuinely genome-sensitive, (1) stops holding,
and `test_the_arm_is_still_genome_insensitive` fails loudly to say the premise
of this whole file has changed — that is a prompt to revisit these tests, not a
bug. Read that failure as good news.

Fixtures are synthesized with `_econ_record` rather than read from the 150 MB
GIAB VCFs, and reproduce the measured trio numbers exactly — $5,937 total,
$545 net cash, 0.06 QALY, n_items 2 — so this runs in CI with no data files.
See artifacts/GIAB-TRIO-BENCHMARK.md, section "Economics — the reference case
discriminates, the individual arm does not".

THE PREMISE CHANGED ON 2026-09-23. The two items behind the $5,937 were second
pricings of findings their upstream producers already emit: COMT, which the
registry loop refuses as a source-genre mismatch, and a pooled wellness row
priced off a flat per-variant assumption. They were collapsed the way the HLA
and carrier second paths were (econ/health_economics.py). So the trio's
individual total was entirely second-path value, and the arm now books nothing
for the trio and says so. The disclosure tests below lock that sentence
instead of the old ratio.
"""

from __future__ import annotations

import re
import pytest

from econ.health_economics import _econ_record, analyze_personal_economics
from report.pages.economics.personal_sheet import render_economic_analysis_html

# The measured trio, as recorded in artifacts/GIAB-TRIO-BENCHMARK.md: HG002 22
# economic records with 20 unmonetized, HG003 28 with 26, HG004 18 with 16 --
# two monetized in every case, and the same two.
#
# EXACT COUNTS DRIFT and the invariant under test does not care. A live HG003
# re-run at HEAD on 2026-09-16 produced 27 records rather than 28, because the
# record count depends on reference-data versions (the ClinVar table was 46
# days stale relative to the recorded run). All this test needs is three
# DIFFERENT counts, which is what makes it evidence that the arm saw three
# different genomes; it never asserts a count is today's.
TRIO = {"HG002": 20, "HG003": 26, "HG004": 16}

#: The figure the trio actually produced at HEAD, all three times.
MEASURED_TOTAL = 5_937


def _arm(n_genomic_records: int) -> dict:
    """The individual arm for a genome carrying `n` priced genomic findings.

    The two module-synthesized items are held constant because that is what
    was measured: all three trio members are COMT worriers with exactly one
    actionable wellness variant. Holding them fixed while the genomic record
    count varies is the whole point — it isolates the routing gate.
    """
    recs = [_econ_record(f"Finding {i}", "Act on it", cost=300,
                         outcome_value=15_000, confidence="high",
                         prevalence=0.35, qaly_gain=0.3, gene=f"GENE{i}")
            for i in range(n_genomic_records)]
    return analyze_personal_economics(
        economics_result={"findings_with_economics": recs},
        neurochemistry_result={"available": True,
                               "composite": {"comt_class": "worrier"}},
        wellness_result={"predictions": [{"result": "reduced metabolism"}]})


# ── the premise ──────────────────────────────────────────────────────────────

def test_every_parametric_finding_is_routed_away_from_the_individual_arm():
    """The mechanism, isolated: fully-costed findings in, zero dollars out.

    `_econ_record` emits the cost of acting as `intervention_cost` and never
    as `cost`, and the gate routes exactly those records to `not_monetized`.
    Twenty complete, priced findings therefore contribute nothing. If this
    ever fails, the curated pricing path has been re-enabled and the
    reconciliation disagreement it was disabled over needs re-checking BEFORE
    any total on the sheet is believed.
    """
    recs = [_econ_record(f"Finding {i}", "Act on it", cost=300,
                         outcome_value=15_000, confidence="high",
                         prevalence=0.35, qaly_gain=0.3, gene=f"GENE{i}")
            for i in range(20)]
    econ = analyze_personal_economics(
        economics_result={"findings_with_economics": recs})

    assert econ["n_items"] == 0, "no parametric finding may be priced here"
    assert econ["n_not_monetized"] == 20
    assert econ["total_net"] == 0
    assert all(not r.get("withheld_by_policy")
               for r in econ["not_monetized"]), (
        "these are withheld for reconciliation, not on policy grounds")


def test_the_arm_books_nothing_for_the_trio():
    """Three different genomes, three different record counts, no total.

    It used to be one identical $5,937 for all three, and that figure was
    two second-path items (see the module docstring). With those collapsed,
    the arm still sees three different genomes and books nothing for any.
    """
    arms = {name: _arm(n) for name, n in TRIO.items()}
    assert len({a["n_not_monetized"] for a in arms.values()}) == 3, (
        "fixtures must differ, or this proves nothing")
    assert {a["n_items"] for a in arms.values()} == {0}
    assert {a["total_net"] for a in arms.values()} == {0}


def test_the_measured_total_was_entirely_second_path_value():
    """$5,937 was COMT plus pooled wellness. Both now land in the ledger with
    the reason, rather than in the total."""
    econ = _arm(TRIO["HG002"])
    assert econ["total_net"] == 0 and econ["items"] == []
    collapsed = [n for n in econ["not_monetized"]
                 if n["category"] in ("Neurochemistry", "Wellness Genetics")]
    assert {n["category"] for n in collapsed} == {"Neurochemistry",
                                                  "Wellness Genetics"}
    for n in collapsed:
        # the reason in reader words (release review, 2026-09-28: it used to
        # narrate the removed second pricing, a development-log sentence)
        assert "no economic model covers this finding" in n["reason"]
        assert n["indicative_cost"] is None


# ── the ratchet ──────────────────────────────────────────────────────────────

@pytest.mark.parametrize("name,n_genomic", sorted(TRIO.items()))
def test_identical_individual_totals_must_disclose_their_scope(name, n_genomic):
    """Given (1), the sheet must state the ratio the total reflects.

    This is the assertion that would have caught the defect: a total covering
    2 of 22 records, published as "of acting on your results".
    """
    econ = _arm(n_genomic)
    n_considered = n_genomic + 2

    assert econ["n_records_considered"] == n_considered
    disclosure = econ["scope_disclosure"]

    # Nothing is booked, so the sentence says that with the real denominator.
    want = (f"None of the {n_considered} modeled economic records could be "
            f"monetized.")
    assert disclosure == want, disclosure

    html = render_economic_analysis_html(econ, file_label=name)
    assert want in " ".join(html.split()), (
        "the disclosure must reach the rendered sheet, not just the dict")


@pytest.mark.parametrize("name,n_genomic", sorted(TRIO.items()))
def test_the_disclosure_survives_into_the_consolidated_sheet(name, n_genomic):
    """Both sheets, not just one.

    `economics.html` is assembled by lifting the whole `<body>` out of the
    rendered `economic_analysis.html`, so the disclosure propagates -- but
    "so it propagates" is an inference about a regex, and the task named both
    sheets. Asserted rather than assumed: if that lift ever narrows to
    specific sections, the top-of-body disclaimer is exactly the kind of block
    that would be dropped silently.

    Verified against real output too: an HG003 run at HEAD carries
    "Reflects 2 of 27 modeled economic records" in both files.
    """
    from pipeline import _build_consolidated_econ_page

    econ = _arm(n_genomic)
    sheet = render_economic_analysis_html(econ, file_label=name)
    consolidated = _build_consolidated_econ_page(
        "<html><body><section id=\"health-economics\">pooled</section>"
        "</body></html>", sheet, name)

    want = (f"None of the {n_genomic + 2} modeled economic records could be "
            f"monetized.")
    assert want in " ".join(consolidated.split()), (
        "economics.html dropped the scope disclosure")
    assert "of acting on your results" not in consolidated


@pytest.mark.parametrize("name,n_genomic", sorted(TRIO.items()))
def test_the_overreaching_label_is_gone(name, n_genomic):
    """"of acting on your results" claimed the whole genome for two variants."""
    html = render_economic_analysis_html(_arm(n_genomic), file_label=name)
    assert "of acting on your results" not in html
    assert "applied to your\nfindings" not in html


def test_an_unmonetizable_genome_says_so_rather_than_printing_a_total():
    """Zero monetized records must not render as a confident $0 of value."""
    econ = analyze_personal_economics(
        economics_result={"findings_with_economics": [
            _econ_record("Finding", "Act on it", cost=300,
                         outcome_value=15_000, confidence="high",
                         prevalence=0.35, qaly_gain=0.3, gene="GENE")]})
    assert econ["n_items"] == 0
    assert econ["scope_disclosure"] == (
        "None of the 1 modeled economic records could be monetized.")


def test_the_disclosure_does_not_contradict_itself_when_nothing_was_withheld():
    """At N == M the "not a person-specific total" clause must not appear.

    It is a consequence of records having been withheld. With nothing
    withheld it does not follow from its own first half, and a disclosure
    that argues against itself is what gets the sentence deleted by someone
    later. Unreachable on a real genome -- every `_econ_record` finding lands
    in `not_monetized` -- but reachable from a hand-built input.
    """
    # One booked item and nothing withheld. The wellness row that used to
    # serve here is a collapsed second path; a flagged prediabetes value on
    # bloodwork is the one-item input that remains.
    econ = analyze_personal_economics(bloodwork_result={"clinical": {
        "advanced": {"indices": [], "biological_age": {
            "inputs": {"glucose": 110}}}, "flags": []}})

    assert econ["n_items"] == econ["n_records_considered"] == 1
    assert econ["scope_disclosure"] == (
        "Reflects 1 of 1 modeled economic records.")
    assert "not a person-specific total" not in econ["scope_disclosure"]


def test_a_profile_with_no_economic_records_at_all_says_that_instead():
    """The no-input case must not read as "0 of 0" arithmetic.

    `econ/report_checks.py` calls this with no arguments, so the empty branch
    is live in production, not just in tests.
    """
    econ = analyze_personal_economics()
    assert econ["n_records_considered"] == 0
    assert econ["scope_disclosure"] == (
        "No economic records were modeled for this profile.")


# ─────────────────────────────────────────────────────────────────────────────
# The scope statement must be arithmetically true in EVERY configuration.
#
# A published sentence of the form "Reflects N of M modeled economic records"
# is a factual claim about a denominator. If N + (withheld) ever fails to equal
# M, the sheet is printing arithmetic that does not close, which is worse than
# printing nothing. `n_records_considered` has one documented semantic --
# monetized items plus withheld records, NOT the genomic-finding count, because
# `not_monetized` also carries policy withholds that are not findings (see the
# comment at its construction in econ/health_economics.py).
#
# These were added after a reported 27-vs-28 denominator discrepancy between
# two HG003 runs turned out to be a misread test fixture rather than a real
# difference: both real runs produced 28. The investigation was wasted, but the
# invariant it was chasing was never actually enforced, so it is enforced here.
# ─────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("n_genomic", [0, 1, 2, 5, 16, 20, 25, 26, 40])
def test_the_scope_denominator_always_closes(n_genomic):
    econ = _arm(n_genomic)
    assert econ["n_items"] + econ["n_not_monetized"] == \
        econ["n_records_considered"], (
            "the published scope sentence would state arithmetic that does "
            "not close")


@pytest.mark.parametrize("n_genomic", [1, 5, 20, 26])
def test_the_disclosure_sentence_states_the_same_two_numbers_it_computed(n_genomic):
    """The prose and the fields must not be able to drift apart."""
    econ = _arm(n_genomic)
    m = re.search(r"Reflects (\d+) of (\d+)", econ["scope_disclosure"] or "")
    if econ["n_items"]:
        assert m, f"no ratio in disclosure: {econ['scope_disclosure']!r}"
        assert int(m.group(1)) == econ["n_items"]
        assert int(m.group(2)) == econ["n_records_considered"]
    else:
        assert not m, "a zero-monetized arm must not state a 'reflects' ratio"


def test_the_denominator_counts_records_not_genomic_findings():
    """The documented semantic, pinned.

    `not_monetized` carries withheld records that are not genomic findings, so
    the denominator legitimately exceeds the finding count. A future change to
    "of M findings" would be a different and also-overreaching claim.
    """
    econ = _arm(20)
    assert econ["n_records_considered"] == \
        econ["n_items"] + econ["n_not_monetized"]
    assert "modeled economic records" in (econ["scope_disclosure"] or ""), \
        "the disclosure must say 'records', not 'findings'"
