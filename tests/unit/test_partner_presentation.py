# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Guards for the partner presentation layer (Layer A).

Every test here is written to fail under a specific, named mutation. A test
that passes whether or not the code is correct is worse than no test, and this
repository has produced several of those; where a check could be satisfied
vacuously, the vacuous case is asserted against explicitly.
"""

from __future__ import annotations

import ast
import dataclasses
import re

import pytest

from econ import partner_summary as ps
from econ.report_payload import build_payload
from report import partner_report as pr


@pytest.fixture(scope="module")
def payload():
    return build_payload()


@pytest.fixture(scope="module")
def summary(payload):
    return ps.build_partner_summary(payload)


@pytest.fixture(scope="module")
def html(summary):
    return pr.render_partner_report(
        summary, mode=pr.SHAREABLE_SYNTHETIC_PARTNER_DEMO)


# ── Stage 25: headline semantics are machine-readable ──────────────────────

def test_the_summary_is_not_empty(summary):
    """Vacuity guard. Every test below iterates these collections; if they
    were empty the whole file would pass while checking nothing."""
    assert len(summary.metrics) >= 8
    assert len(summary.mechanisms) >= 5
    assert len(summary.refusals) >= 5
    assert summary.flagship is not None


def test_every_metric_carries_all_five_semantic_fields(summary):
    for key, m in summary.metrics.items():
        assert m.metric_type in ps._METRIC_TYPES, key
        assert m.beneficiary_scope in ps._SCOPES, key
        assert m.time_basis in ps._TIME_BASES, key
        assert m.realization_state in ps._STATES, key
        if m.realization_state in (ps.MODELED_EXPECTED, ps.MODELED_CONDITIONAL):
            assert m.qualification.strip(), key


@pytest.mark.parametrize("bad_type,bad_time", [
    (ps.MONEY_EXPECTED, ps.CONDITIONAL_ON_TRIGGER),   # conditional as expected
    (ps.MONEY_CONDITIONAL, ps.EXPECTED_PRESENT_VALUE),  # expected as conditional
    (ps.MONEY_REALIZED, ps.EXPECTED_PRESENT_VALUE),   # modeled as banked
])
def test_a_metric_cannot_be_mislabelled_across_time_bases(bad_type, bad_time):
    """THE mutation this layer exists to prevent: presenting a conditional
    payoff as if it were an expected present value. They differ by the
    reciprocal of the exposure probability -- here, about a hundredfold."""
    with pytest.raises(ValueError):
        ps.Metric(key="x", label="x", value=1.0, metric_type=bad_type,
                  beneficiary_scope=ps.INDIVIDUAL, time_basis=bad_time,
                  realization_state=ps.MODELED_EXPECTED, qualification="q")


def test_the_semantic_guard_survives_dataclasses_replace(summary):
    """`dataclasses.replace` re-runs __post_init__, so a metric cannot be
    laundered into a better category after construction."""
    m = summary.metric("conditional_payoff")
    with pytest.raises(ValueError):
        dataclasses.replace(m, metric_type=ps.MONEY_EXPECTED)


def test_a_modelled_metric_cannot_ship_without_a_qualification():
    with pytest.raises(ValueError):
        ps.Metric(key="x", label="x", value=1.0,
                  metric_type=ps.MONEY_CONDITIONAL,
                  beneficiary_scope=ps.MULTI_ARM,
                  time_basis=ps.CONDITIONAL_ON_TRIGGER,
                  realization_state=ps.MODELED_CONDITIONAL,
                  qualification="   ")


def test_a_count_may_not_claim_a_beneficiary():
    with pytest.raises(ValueError):
        ps.Metric(key="x", label="x", value=3, metric_type=ps.COUNT,
                  beneficiary_scope=ps.INDIVIDUAL,
                  time_basis=ps.NOT_TIME_BASED,
                  realization_state=ps.NOT_APPLICABLE, qualification="")


def test_a_money_metric_must_name_a_beneficiary():
    with pytest.raises(ValueError):
        ps.Metric(key="x", label="x", value=1.0, metric_type=ps.MONEY_REALIZED,
                  beneficiary_scope=ps.NO_BENEFICIARY,
                  time_basis=ps.REALIZED_TO_DATE,
                  realization_state=ps.REALIZED, qualification="")


# ── Stage 26: beneficiary scope governs address ───────────────────────────

def test_the_headline_total_is_multi_arm_and_forbids_second_person(summary):
    m = summary.metric("conditional_payoff")
    assert m.beneficiary_scope == ps.MULTI_ARM
    assert not m.permits_second_person


def test_phrasing_is_selected_by_scope_not_written_by_hand(summary):
    """Mutation proof: the ONLY thing that flips the address is the scope."""
    multi = summary.metric("conditional_payoff")
    solo = summary.metric("expected_individual")
    assert pr.phrase_for(multi, "your value", "value across beneficiaries") \
        == "value across beneficiaries"
    assert pr.phrase_for(solo, "your value", "value across beneficiaries") \
        == "your value"


def test_no_second_person_address_appears_anywhere_in_the_partner_report(html):
    """The reader is a sequencing company, not the sequenced person. A
    multi-arm total called "your value" is a false statement about who gets
    paid, and the partner layer never addresses an individual at all."""
    text = re.sub(r"<[^>]+>", " ", html.split("</style>")[-1])
    offenders = re.findall(r"\b(your|yours|you)\b", text, re.I)
    assert not offenders, f"second-person address in partner report: {offenders}"


def test_every_money_card_prints_its_beneficiary(summary, html):
    """Mutation proof: deleting the beneficiary line from _money_cell fails
    here. Checked per distinct scope so one label cannot cover for another."""
    from report.econ_report import _e
    money = [m for m in summary.metrics.values() if m.is_money]
    assert money, "vacuous: no money metrics"
    for m in money:
        # Compared through the escaper: the label reaches the page as HTML and
        # an apostrophe in it is entity-encoded on the way.
        assert _e(m.beneficiary_label) in html, (
            f"{m.key} rendered without naming who receives it")


def test_the_reproductive_arm_is_never_attributed_to_the_individual(summary):
    """52% of the conditional total accrues to a prospective child. The
    mechanism table must say so rather than folding it into the individual."""
    repro = [m for m in summary.mechanisms if m["mechanism"] == "reproductive"]
    assert repro, "vacuous: no reproductive mechanism in the fixture"
    assert repro[0]["beneficiary_scope"] == ps.PROSPECTIVE_CHILD


# ── Stage 27: styling derives from semantics, never from magnitude ─────────

def test_presentation_class_is_a_pure_function_of_realization_state():
    """Two metrics a thousandfold apart in the same state share a class; two
    metrics of identical value in different states do not. This is the
    mutation that catches a future dev styling by size."""
    def mk(value, mtype, time, state):
        return ps.Metric(key="k", label="l", value=value, metric_type=mtype,
                         beneficiary_scope=ps.INDIVIDUAL, time_basis=time,
                         realization_state=state, qualification="q")

    small = mk(4.55, ps.MONEY_EXPECTED, ps.EXPECTED_PRESENT_VALUE, ps.MODELED_EXPECTED)
    huge = mk(45_500.0, ps.MONEY_EXPECTED, ps.EXPECTED_PRESENT_VALUE, ps.MODELED_EXPECTED)
    assert small.css_class == huge.css_class, "class varied with magnitude"

    same_value_other_state = mk(
        4.55, ps.MONEY_CONDITIONAL, ps.CONDITIONAL_ON_TRIGGER, ps.MODELED_CONDITIONAL)
    assert small.css_class != same_value_other_state.css_class, (
        "expected and conditional values are styled identically")


def test_every_realization_state_has_a_distinct_class():
    classes = [ps.STATE_CLASS[s] for s in ps._STATES]
    assert len(set(classes)) == len(classes), "two states share a class"


def test_the_stylesheet_defines_every_state_class(html):
    css = html.split("<style>")[1].split("</style>")[0]
    for state, cls in ps.STATE_CLASS.items():
        assert f".{cls}" in css, f"{state} has no styling rule"


# ── Stage 28: the renderer computes nothing ───────────────────────────────

#: Call names that aggregate or re-scale. A formatter needs none of them.
_BANNED_CALLS = frozenset({"sum", "round", "abs", "min", "max", "pow", "divmod"})

#: Operators with no string meaning, so any use is arithmetic.
_BANNED_OPS = (ast.Sub, ast.Mult, ast.Div, ast.FloorDiv, ast.Mod, ast.Pow,
               ast.MatMult)


def _numeric_ish(node) -> bool:
    """Whether an expression plausibly denotes a payload number."""
    if isinstance(node, ast.Constant) and isinstance(node.value, (int, float)):
        return True
    if isinstance(node, ast.Attribute) and node.attr in ("value", "dose"):
        return True
    if isinstance(node, ast.Subscript) and isinstance(node.slice, ast.Constant):
        return node.slice.value in ("value", "payoff", "expected_value",
                                    "headline_value", "withheld_payoff")
    return False


def test_the_partner_renderer_contains_no_money_arithmetic():
    """Structural backstop, walked on the AST rather than the source text.

    An earlier version of this test sliced the file on triple-quote
    boundaries to skip the CSS block. That reconstruction silently dropped a
    whole region of the module, and a planted `sum()` in the dropped region
    went uncaught. Parsing removes the guesswork: string literals are never
    visited, so the CSS needs no special handling.

    `+` is deliberately still allowed between non-numeric operands -- this
    module assembles HTML by concatenation.
    """
    tree = ast.parse(open(pr.__file__).read())
    offenses = []
    for node in ast.walk(tree):
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) \
                and node.func.id in _BANNED_CALLS:
            offenses.append(f"line {node.lineno}: {node.func.id}()")
        elif isinstance(node, ast.BinOp):
            if isinstance(node.op, _BANNED_OPS):
                offenses.append(f"line {node.lineno}: {type(node.op).__name__}")
            elif isinstance(node.op, ast.Add) and (
                    _numeric_ish(node.left) or _numeric_ish(node.right)):
                offenses.append(f"line {node.lineno}: numeric Add")
    assert not offenses, f"partner renderer computes: {offenses}"


def test_the_arithmetic_guard_actually_looks_at_the_whole_module():
    """Anti-vacuity: prove the walk reaches code the old slicing lost.

    The planted call sits between the CSS block and the first function --
    exactly where the previous implementation's blind spot was."""
    src = open(pr.__file__).read()
    planted = src.replace("def _count_cell(m) -> str:",
                          "def _t(ms):\n    return sum(m.value for m in ms)\n\n\n"
                          "def _count_cell(m) -> str:", 1)
    assert planted != src, "anchor moved; this control no longer plants anything"
    found = [n for n in ast.walk(ast.parse(planted))
             if isinstance(n, ast.Call) and isinstance(n.func, ast.Name)
             and n.func.id in _BANNED_CALLS]
    assert found, "the walk cannot see the region the old guard dropped"


def test_every_dollar_figure_shown_exists_in_the_canonical_payload(payload, html):
    """Payload-mismatch mutation: a number invented in the renderer, or drifted
    from Layer B, has no counterpart in the canonical money index."""
    # Anchored so a sentence comma after "$0" is not read as a thousands
    # separator, which invented an orphan that was never on the page.
    shown = set(re.findall(r"\$(\d{1,3}(?:,\d{3})*(?:\.\d{2})?)", html))
    assert shown, "vacuous: no dollar figures rendered"
    allowed = set()
    for v in payload.money_index:
        allowed.add(f"{v:,.0f}")
        allowed.add(f"{v:,.2f}")
    orphans = sorted(s for s in shown if s not in allowed)
    assert not orphans, (
        f"figures rendered that the payload does not contain: {orphans}")


def test_layer_a_and_layer_b_report_the_same_headline(payload, summary):
    """One canonical payload, two renderers. If these ever diverge, the
    partner layer has forked the economics."""
    assert summary.metric("conditional_payoff").value == pytest.approx(
        payload.headline["conditional_payoff"])
    assert summary.reconciles is payload.headline["reconciles"]


def test_layer_b_still_renders_all_of_its_pages(payload):
    """Layer A must not have been built by dismantling Layer B."""
    from report import econ_report
    assert econ_report.render_econ_report(payload).count('class="sheet"') \
        == econ_report.PAGES


# ── Stage 9: the flagship example must be interrogable ────────────────────

def test_the_flagship_example_never_uses_a_tag_proxy_identity(payload, summary):
    """Mutation proof: a tag-proxy finding is made the LARGEST, complete with
    an expected value, so a selection that sorted by value alone would pick it
    and fail here.

    The mutation is applied explicitly. The fixture's own largest finding was
    the abacavir tag proxy until its pathway was corrected against its source
    on 2026-10-14 ($36,425 to $5,920, then $5,881 on PREDICT-1's effect, the
    alternative regimen's own cost and harm, and the confirmatory typing), and
    a proof that depends on a fixture's
    magnitudes stops proving anything when an input is corrected."""
    proxies = [f for f in payload.top_findings
               if "proxy" in str(f.get("identity", "")).lower()]
    assert proxies, "vacuous: no tag-proxy finding in the fixture to avoid"
    top = max(float(f.get("headline_value") or 0.0) for f in payload.top_findings)
    target = proxies[0]
    mutated = [dict(f, headline_value=top * 10.0,
                    expected_value=f.get("expected_value") or 1.0)
               if f is target else f for f in payload.top_findings]
    p2 = dataclasses.replace(payload, top_findings=mutated)
    biggest = max(p2.top_findings,
                  key=lambda f: float(f.get("headline_value") or 0.0))
    assert "proxy" in str(biggest["identity"]).lower()
    s2 = ps.build_partner_summary(p2)
    assert s2.flagship["identity"] == "verified"
    assert s2.flagship["gene"] != biggest["gene"]
    assert summary.flagship["identity"] == "verified"


def test_the_flagship_carries_the_conditional_to_expected_transition(summary):
    """In MAGNITUDE. The flagship is the clopidogrel pathway, whose payoff is
    negative since its inputs were read from sources (2026-10-14): counted
    with the drug-cost difference, the switch costs more than it saves."""
    f = summary.flagship
    assert f["conditional_payoff"] and f["expected_value"]
    assert abs(f["expected_value"]) < abs(f["conditional_payoff"]), (
        "an expected value at or above its conditional payoff means the "
        "trigger probability was not applied")


def test_both_flagship_figures_appear_on_the_page(summary, html):
    from report.econ_report import _money, _money2
    assert _money(summary.flagship["conditional_payoff"]) in html
    assert _money2(summary.flagship["expected_value"]) in html


# ── Stage 33: shareable mode is explicit ──────────────────────────────────

def test_an_internal_render_says_so_on_its_face(summary):
    internal = pr.render_partner_report(summary, mode=pr.INTERNAL)
    assert "INTERNAL RENDER" in internal
    assert "SYNTHETIC DEMONSTRATION" not in internal


def test_the_shareable_render_declares_its_data_as_synthetic(html):
    assert "SYNTHETIC DEMONSTRATION" in html
    assert "INTERNAL RENDER" not in html


def test_the_partner_report_is_two_pages(html):
    assert html.count('class="sheet"') == pr.PARTNER_PAGES


# ── the two-page budget is structural, not a hope ─────────────────────────

def test_the_refusal_cap_is_actually_binding(summary):
    """Anti-vacuity: a cap above the data count tests nothing."""
    assert len(summary.refusals) > ps.REFUSALS_SHOWN, (
        "the fixture has fewer refusals than the cap, so the cap is untested")


def test_the_executive_page_shows_a_bounded_number_of_refusals(summary):
    assert len(summary.refusals_shown) == ps.REFUSALS_SHOWN


def test_refusals_are_ordered_by_the_payoff_withheld(summary):
    """A partner asking what was left on the table should see the biggest
    number first, not whatever order the frontier happened to build in."""
    priced = [r["withheld_payoff"] for r in summary.refusals
              if r["withheld_payoff"] is not None]
    assert priced == sorted(priced, reverse=True)
    kinds = [r["withheld_payoff"] is None for r in summary.refusals]
    assert kinds == sorted(kinds), "unpriced refusals are not sorted last"


def test_the_capped_remainder_is_disclosed_rather_than_dropped(summary, html):
    """Silently truncating a refusal list would turn a transparency page into
    a selective one."""
    assert summary.refusals_not_shown > 0, "vacuous: nothing was capped"
    assert str(summary.refusals_not_shown) in html
    assert "further blocked pathways" in html


def test_the_rendered_pdf_is_exactly_two_a4_pages(html, tmp_path):
    """The measured constraint. Two copy edits in development each pushed the
    second sheet over the A4 content box, and nothing caught it until a PDF
    was rendered -- so the PDF is what gets asserted."""
    from core.pdf_export import chrome_binary, html_to_pdf_chrome
    if not chrome_binary():
        pytest.skip("no Chromium-based browser available to paginate")
    src = tmp_path / "partner.html"
    out = tmp_path / "partner.pdf"
    src.write_text(html)
    msg = html_to_pdf_chrome(src, out)
    assert out.exists(), msg
    pages = len(re.findall(rb"/Type\s*/Page[^s]", out.read_bytes()))
    assert pages == pr.PARTNER_PAGES, (
        f"partner report paginated to {pages} A4 pages, not {pr.PARTNER_PAGES}")


# ── the refusal predicate must match the headline ─────────────────────────

def test_the_priced_frontier_entries_are_the_headline_total(payload, summary):
    """The fact the copy has to respect.

    A priced frontier entry is either INSIDE the conditional total, or it is
    outside it because an expected present value was booked from it. It is
    never outside for no reason -- that third case is the one the copy would
    describe as money forgone, and describing a booked pathway that way is
    false.

    This test used to assert that the priced entries reproduce the headline
    to the cent, which held only while nothing priced was ever booked.
    Sourcing P(planning a pregnancy) booked the reproductive arm, it left the
    conditional total so as not to be counted twice, and the sum stopped
    matching -- correctly. The invariant is re-derived rather than relaxed:
    priced entries reconstruct the headline once the booked ones are
    accounted for, and every priced entry is accounted for one way or the
    other.

    THE BOOKED BRANCH CURRENTLY HAS NO INSTANCE, and that is a fact about
    the evidence rather than about this test. The reproductive arm was the
    only priced-and-booked entry, and it is now neither: its benefit terms
    were netted against the partner-panel cost alone, with nothing charged
    for the pathway that does the averting, so it carries no payoff to
    price and no expected value to book. The branch is kept live rather
    than deleted -- the next pathway to become bookable must not
    reintroduce the falsehood this test was written for -- and the
    anti-vacuity guard moves to what is actually exercised.
    """
    priced = [f for f in payload.frontier if f.get("payoff") is not None]
    assert priced, "vacuous: no priced frontier entries"
    in_total = [f for f in priced
                if f.get("expected_present_value") is None]
    booked = [f for f in priced
              if f.get("expected_present_value") is not None]
    assert in_total, (
        "vacuous: no priced entry sits inside the conditional total, so the "
        "headline reconstruction below proves nothing")
    assert len(in_total) + len(booked) == len(priced), (
        "a priced entry is accounted for one way or the other, never "
        "outside the total for no reason")
    assert sum(f["payoff"] for f in in_total) == pytest.approx(
        payload.headline["conditional_payoff"]), (
        "the unbooked priced frontier no longer reconstructs the headline; "
        "the refusal copy's premise must be re-derived before this test is "
        "relaxed")
    for r in summary.refusals:
        if r["withheld_payoff"] is None:
            continue
        assert (r["payoff_in_conditional_total"]
                or r["booked_expected_value"] is not None), (
            f'{r["benefit_id"]}: a payoff outside the conditional total and '
            "not booked would be described as money forgone")


def test_a_priced_refusal_is_never_described_as_money_not_claimed(html, summary):
    """MUTATION TARGET. The bug this replaced said exactly that."""
    assert any(r["payoff_in_conditional_total"] for r in summary.refusals_shown), \
        "vacuous: no priced refusal is displayed"
    banned = "was available to claim and was not claimed"
    if banned in html:
        # only permissible beside a refusal that really is outside the total
        outside = [r for r in summary.refusals_shown
                   if r["withheld_payoff"] is not None
                   and not r["payoff_in_conditional_total"]]
        assert outside, (
            "the page claims value was forgone, but every displayed payoff is "
            "already inside the headline conditional total")


#: The claim that must never attach to a payoff already inside the headline.
_FORGONE_CLAIM = "was not claimed"


def test_the_sentence_is_selected_from_the_flag_not_the_wording():
    """Mutation proof: flipping ONLY the flag changes the claim being made.

    Asserted on the semantic distinction rather than on the exact phrasing --
    a literal-string assertion here fails on every copy edit while still not
    proving the branches say different things.
    """
    base = {"withheld_payoff": 58096.68, "payoff_in_conditional_total": True}
    inside = pr._blocked_stage(base)
    outside = pr._blocked_stage({**base, "payoff_in_conditional_total": False})

    assert inside != outside, "the flag does not change what the page asserts"
    assert _FORGONE_CLAIM not in inside, (
        "a payoff inside the headline is described as money forgone")
    assert _FORGONE_CLAIM in outside, (
        "a payoff outside the headline is not described as forgone")
    # and the branch that IS in the headline must say where it went
    assert "reported" in inside


def test_a_refusal_with_no_payoff_claims_nothing():
    out = pr._blocked_stage({"withheld_payoff": None,
                             "payoff_in_conditional_total": False})
    assert "no payoff" in out.lower()
    assert "$" not in out, "a pathway with no payoff printed a figure"


def test_the_three_branches_are_pairwise_distinct():
    """Anti-vacuity: two branches collapsing to the same text would let the
    flag be ignored while the test above still passed on one comparison."""
    said = {
        "inside": pr._blocked_stage(
            {"withheld_payoff": 1.0, "payoff_in_conditional_total": True}),
        "outside": pr._blocked_stage(
            {"withheld_payoff": 1.0, "payoff_in_conditional_total": False}),
        "none": pr._blocked_stage(
            {"withheld_payoff": None, "payoff_in_conditional_total": False}),
    }
    assert len(set(said.values())) == 3, said


def test_the_blocked_count_is_not_labelled_as_unpriced(summary):
    """The count covers nine pathways, six of which ARE priced conditionally.
    Calling all nine "unpriced" was the same misstatement in count form."""
    blocked = summary.metric("pathways_blocked")
    assert "unpriced" not in blocked.label.lower()
    none_valued = summary.metric("pathways_without_any_value")
    assert none_valued.value < blocked.value, (
        "vacuous: every blocked pathway lacks a payoff, so the distinction "
        "this test checks does not arise in the fixture")


# ── the attributable share is shown against its denominator ───────────────

def test_the_genomic_figure_is_shown_against_total_management_value(summary, html):
    """A payer reading an attributable number without its denominator will
    assume GenomeLens claims the whole management benefit."""
    from report.econ_report import _money2
    mgmt = summary.metric("management_total")
    genomic = summary.metric("expected_individual")
    assert mgmt.value > genomic.value, "vacuous: nothing to compare"
    assert _money2(mgmt.value) in html
    assert _money2(genomic.value) in html
    assert "attributable share" in html
