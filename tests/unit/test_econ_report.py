# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economic report renders the engine's numbers and computes none of its
own.

Synthetic and public fixtures only. No personal genome or bloodwork is read.
"""
from __future__ import annotations

import re

import pytest

from econ.report_payload import build_payload
from report import econ_report


@pytest.fixture(scope="module")
def payload():
    return build_payload()


@pytest.fixture(scope="module")
def html(payload):
    return econ_report.render_econ_report(payload)


_MONEY = re.compile(r"\$([0-9][0-9,]*(?:\.[0-9]{1,2})?)")


def _flat(html: str) -> str:
    """Collapse whitespace before matching prose.

    Source-code line wrapping inside the f-strings puts newlines in the
    middle of sentences, so a literal substring match on a phrase that
    happens to span a wrap point fails even though the rendered text is
    correct.
    """
    return re.sub(r"\s+", " ", html)


def _sheet(html: str, heading: str) -> str:
    """The sheet carrying a given masthead. Found by heading rather than by
    index, so inserting a section does not silently retarget a test."""
    for chunk in html.split('class="sheet"')[1:]:
        if heading in chunk.split("</section>")[0]:
            return chunk.split("</section>")[0]
    raise AssertionError(f"no sheet with heading {heading!r}")


def _displayed(html: str) -> set[float]:
    return {float(m.group(1).replace(",", "")) for m in _MONEY.finditer(html)}


# ── the purity constraint ─────────────────────────────────────────────────
def test_every_displayed_dollar_exists_in_the_payload(payload, html):
    """THE LOAD-BEARING TEST.

    The renderer may round -- the brief explicitly permits formatting -- but
    it may not derive. So every dollar figure on the page must match a value
    the engine put in the payload, at full precision or rounded to the
    dollar. A figure that matches neither was computed in the renderer, which
    is the second economics engine this architecture forbids.
    """
    allowed = payload.money_index
    rounded = {round(v) for v in allowed}
    orphans = sorted(
        d for d in _displayed(html)
        if d not in allowed and d not in rounded
        and round(d, 2) not in allowed)
    assert not orphans, (
        f"these dollar figures appear in the HTML but not in the payload, so "
        f"the renderer computed them: {orphans}")


def test_the_renderer_module_contains_no_money_arithmetic():
    """Structural backstop: no arithmetic operators in the render source
    outside the CSS block and the formatter helpers."""
    import inspect
    src = inspect.getsource(econ_report)
    body = src.split('CSS = """')[0] + src.split('"""', 3)[-1]
    # sum(), +, *, / applied to payload values would appear as these
    for pattern in (r"\bsum\(", r"\bround\([^)]*\+",
                    r'payload\[[^\]]+\]\s*[-+*/]',
                    r'\["value"\]\s*[-+*/]',
                    r'_money\([^)]*[-+*/]\s*[a-z]'):
        assert not re.search(pattern, body), (
            f"renderer appears to compute: pattern {pattern!r} matched")


def test_the_only_arithmetic_on_money_is_a_bar_width(html):
    """The one documented exception, named so a reviewer finds it here first.

    _page1 divides each mechanism value by the largest to size a proportional
    bar. That IS arithmetic on payload money, and the structural test above
    does not catch it. It is permitted because it renders a CSS width and no
    number: the quantity a reader sees still comes from the payload, which is
    what test_every_displayed_dollar_exists_in_the_payload enforces. If this
    ever produces a displayed figure, that test fails, not this one.
    """
    import inspect
    src = inspect.getsource(econ_report)
    body = src.split('CSS = """')[0] + src.split('"""', 3)[-1]
    divisions = re.findall(r"100 \* \w+ / \w+", body)
    assert divisions == ["100 * v / biggest"], (
        f"new arithmetic on money values appeared: {divisions}")
    # and it reaches the page only as a width, never as text
    assert 'style="width:' in html


def test_the_headline_is_the_engines_reconciled_figure(payload, html):
    h = payload.headline
    assert h["reconciles"], "the engine must reconcile before rendering"
    assert econ_report._money(h["conditional_payoff"]) in html
    assert payload.reconciliation["cross_arm_sum"] == pytest.approx(
        payload.reconciliation["headline_conditional_payoff"])


# ── structure ─────────────────────────────────────────────────────────────
def test_the_report_has_every_declared_page(html):
    assert html.count('class="sheet"') == econ_report.PAGES


@pytest.mark.parametrize("heading", [
    "Economic summary", "Economic value map", "Pharmacogenomic economics",
    "Reproductive economics", "Individual health", "Genome × bloodwork",
    "Future testing avoided", "Family cascade", "Diagnostic value",
    "Expected future value", "Economic opportunity frontier",
    "Methods and model rigor", "Attribution appendix",
])
def test_each_section_is_present(html, heading):
    assert heading in html


# ── the five quantities are never blended ────────────────────────────────
def test_the_five_quantities_are_distinguished_on_page_one(payload, html):
    page1 = _sheet(html, "Economic summary")
    for q in payload.quantities:
        assert q["label"] in page1, q["label"]
        assert q["technical"] in page1, (
            f"{q['label']} must carry its technical name underneath")


def test_total_management_value_is_labeled_as_excluded(payload, html):
    q = next(q for q in payload.quantities
             if "Total management" in q["label"])
    assert "NOT included" in q["note"]
    assert "context only" in q["note"]


def test_the_hero_is_not_called_what_your_genome_is_worth(html):
    low = _flat(html).lower()
    assert "your genome is worth" not in low
    assert "potential economic value identified" in low
    assert "not all identified value is expected to be realized" in low


# ── beneficiary separation survives into the presentation ────────────────
def test_the_value_map_separates_beneficiary_arms(payload, html):
    rec = payload.reconciliation
    page2 = _sheet(html, "Economic value map")
    for who in rec["arms"]:
        if rec["arms"][who]["subtotal"]:
            # humanized on the page: a raw identifier is a rendering fault
            assert econ_report._who(who) in page2, who
            if "_" in who:
                assert who not in page2, (
                    f"{who!r} appears as a raw snake_case identifier on a "
                    f"consumer page")
    assert "not one person" in _flat(page2)
    assert "completeness check only" in _flat(page2)


def test_reproductive_value_is_marked_not_individual(payload, html):
    assert payload.reproductive["beneficiary"] == "prospective_child"
    assert "not included in individual-health value" in _flat(html).lower()


def test_cascade_value_names_the_relative_as_beneficiary(payload, html):
    assert payload.cascade[0]["beneficiary"] == "relative"
    assert "not you" in html


# ── no bare zeros where a reason is the honest answer ────────────────────
def test_a_zero_mechanism_is_explained_rather_than_shown_as_zero(payload,
                                                                 html):
    for m in payload.mechanism_map:
        if m["value"] is None:
            assert m["status"] in (
                "Not currently modeled", "Conditional", "Scenario only",
                "Attribution unresolved", "No qualifying pathway",
                "Expected value"), m


def test_the_diagnostic_page_states_non_applicability(payload, html):
    assert not payload.diagnostic["applies"]
    assert payload.diagnostic["message"] in html
    assert "asymptomatic" in html


# ── safety and regulatory framing ────────────────────────────────────────
def test_the_research_use_notice_is_a_running_footer():
    """CHANGED, and the change fixed a real defect.

    Each section used to end with its own footer block. A section that filled
    a page pushed that block onto the next one, so the report rendered
    near-blank pages containing nothing but a disclaimer -- while most pages
    carried no notice at all. It is now the PDF running footer, which puts it
    on every page including the ones a reviewer opens at random.
    """
    assert "not a diagnosis or medical directive" in \
        econ_report.RUNNING_FOOTER_TEXT
    assert "Synthetic and public data only" in \
        econ_report.RUNNING_FOOTER_TEXT


def test_the_psa_interval_is_qualified_wherever_it_appears(payload, html):
    assert "not a confidence interval for the full model" in _flat(html)
    assert payload.methods["psa"]["deterministic"] is None
    assert "unresolved" in html


def test_unresolved_pathways_each_name_their_missing_input(payload, html):
    assert payload.frontier
    for f in payload.frontier:
        assert f["blocked"].strip(), f["benefit_id"]
        assert f["benefit_id"] in html


# ── consumer-first terminology ───────────────────────────────────────────
def test_consumer_labels_precede_technical_terms(payload):
    for q in payload.quantities:
        assert not any(t in q["label"].lower() for t in
                       ("nmb", "counterfactual", "icer", "parameter fit")), (
            f"{q['label']} leads with a technical term")


def test_the_appendix_carries_full_traceability(payload, html):
    page13 = _sheet(html, "Attribution appendix")
    for field in ("Realization state", "Counterfactual", "Evidence quality",
                  "Sources", "Overlap exclusions"):
        assert field in page13, field
    for r in payload.ledger_rows:
        assert r["economic_benefit_id"] in page13


# ── typography and citation integrity ─────────────────────────────────────
# Every defect below reached a rendered PDF and no test caught it. The
# renderer is allowed to reformat prose; it is not allowed to make the
# engine's text look like a rendering fault.
def _visible(html: str) -> str:
    """Rendered text with tags, ids and machine columns removed.

    The appendix deliberately prints benefit ids, component ids and CPT
    codes -- that is the audit trail -- so `.mono` cells and the id columns
    are not consumer prose and are excluded here.
    """
    body = re.sub(r'<td class="mono">.*?</td>', " ", html, flags=re.S)
    body = re.sub(r"<[^>]+>", " ", body)
    return re.sub(r"\s+", " ", body)


_APPENDIX = "Attribution appendix"
_ID_TOKEN = re.compile(r"(?<![\w./:])[a-z]{2,}_[a-z]{2,}[a-z_]*(?![\w./])")


def _prose_only(body: str) -> str:
    """Visible PROSE: tags gone, and `.mono` spans removed.

    A `.mono` cell carries an identifier on purpose -- a benefit id on the
    frontier, a parameter name in the methods table -- so it is marked as
    code rather than read as a sentence, and it is not prose.
    """
    b = re.sub(r'<td class="mono">.*?</td>', " ", body, flags=re.S)
    b = re.sub(r'<span class="qt mono">.*?</span>', " ", b, flags=re.S)
    b = re.sub(r"<[^>]+>", " ", b)
    import html as _h
    return re.sub(r"\s+", " ", _h.unescape(b))


def _consumer_sheets(html: str) -> list[tuple[str, str]]:
    """Every sheet EXCEPT the audit appendix, with its section name.

    The appendix is deliberately exempt from the typography and truncation
    rules below: it prints the engine's exact strings -- identifiers,
    citations, paths, parameter notation -- because that exactness is what
    makes it auditable.
    """
    out = []
    for chunk in html.split('class="sheet"')[1:]:
        body = chunk.split("</section>")[0]
        m = re.search(r'class="sec">([^<]+)<', body)
        name = m.group(1) if m else "(continuation)"
        if _APPENDIX not in name:
            out.append((name, body))
    return out


def test_no_terminal_style_ascii_punctuation_on_consumer_pages(html):
    """Engine prose uses `--` and `->` for terminals; _prose converts the
    SPACED forms, and only on human-facing pages. Scoped rather than global
    on purpose: normalizing content inside the universal escape helper put a
    content transform on the one path every rendered value travels through,
    where it could rewrite an identifier or a citation."""
    for name, body in _consumer_sheets(html):
        vis = _prose_only(body)
        assert " -> " not in vis, f"ASCII arrow in prose on {name!r}"
        assert " -- " not in vis, f"ASCII double hyphen in prose on {name!r}"
        assert "-&gt;" not in body, f"arrow escaped before normalizing ({name})"


def test_prose_normalization_leaves_technical_tokens_alone():
    """Only the spaced forms convert, so a command-line flag, a hyphenated
    word or an arrow inside a token is never rewritten."""
    import html as _h
    for raw in ("--pdf", "x-->y", "well--known", "a->b", "CYP2C19*2",
                "cpic_data/PA166104948.json"):
        # escaped, yes; rewritten, no
        assert econ_report._prose(raw) == _h.escape(raw), raw
    assert econ_report._prose("a -- b") == "a — b"
    assert econ_report._prose("a -> b") == "a → b"


def test_the_escape_helper_never_rewrites_content():
    """_e escapes and nothing else: it carries citations, paths, benefit ids
    and the entire appendix."""
    import html as _h
    for raw in ("a -- b", "a -> b", "cpic_data/PA166104948.json",
                "benefit:pgx:cyp2c19_clopidogrel", "TYMS -- NOT DPYD"):
        assert econ_report._e(raw) == _h.escape(raw), raw


def test_no_value_is_rendered_escaped_twice(html):
    """THE DOUBLE-ESCAPE TEST.

    `_e` and `_prose` both call `html.escape`, so composing them as
    `_prose(_e(x))` escapes the escape. `model's` leaves `_e` as
    `model&#x27;s`; `_prose` then escapes that ampersand in turn and the page
    shows the literal text `model&#x27;s` instead of an apostrophe. Four
    prose cells on the decisions page did exactly this.

    Asserted against the rendered HTML rather than by grepping the source for
    `_prose(_e(`, so the guard holds however the pair is reintroduced -- a
    new composed call site, or a third helper that escapes on its way in.
    """
    for seq in ("&amp;#x27;", "&amp;amp;", "&amp;lt;", "&amp;gt;",
                "&amp;quot;"):
        assert seq not in html, f"entity escaped twice on the page: {seq}"


def test_the_double_escape_guard_is_not_vacuous(html):
    """The guard above can only bite while the fixture payload still carries
    a character that needs escaping. Assert the correctly single-escaped form
    IS on the page, so a payload that lost every apostrophe fails here rather
    than quietly turning that guard into a tautology."""
    assert "&#x27;" in html, "no escaped apostrophe left for the guard to protect"


def test_no_prose_is_rendered_as_a_bare_chopped_prefix(payload, html):
    """THE SYSTEMIC TRUNCATION TEST.

    Manual character slicing was the defect, in two layers: raw `[:n]` cuts
    in the renderer, and cuts baked into ledger rows and model fields
    upstream. The report showed a citation ending "amounts read from the
    West" and notes ending "is identit" -- broken references rather than
    shortened ones.

    Truncation is legitimate on a consumer page, but only through _clip,
    which cuts on a word boundary and marks the cut with an ellipsis. So:
    take every rendered prose node, and if the payload holds a LONGER string
    that starts with exactly that text, the node was truncated -- and it must
    say so with an ellipsis.

    Scanning in this direction on purpose. Walking payload strings and
    looking for their prefixes finds false positives, because two model
    strings here share a 63-character opening clause.
    """
    import html as _h

    def walk(o, out):
        if isinstance(o, str):
            if len(o) > 40:
                out.append(re.sub(r"\s+", " ", o))
        elif isinstance(o, dict):
            for v in o.values():
                walk(v, out)
        elif isinstance(o, (list, tuple)):
            for v in o:
                walk(v, out)
        return out

    sources = walk({k: getattr(payload, k) for k in vars(payload)}, [])
    # the prose-normalized form too, since consumer pages carry that one
    sources += [_h.unescape(econ_report._prose(t)) for t in sources]

    chopped = []
    for _name, body in _consumer_sheets(html):
        for raw_node in re.split(r"<[^>]+>", body):
            node = re.sub(r"\s+", " ", _h.unescape(raw_node)).strip()
            if len(node) < 40 or node.endswith("…"):
                continue
            for src in sources:
                if not src.startswith(node) or len(src) <= len(node) + 1:
                    continue
                # A node that stops exactly at a list separator is a clean
                # decomposition: the renderer splits a joined string into
                # one <li> per item, and each item is whole. A node that
                # stops mid-item is a chop.
                if src[len(node):len(node) + 2].lstrip().startswith(
                        (";", "\u00b7", ",")):
                    continue
                chopped.append(node[-60:])
                break
    assert not chopped, (
        "prose truncated with no ellipsis: "
        + "; ".join(f"...{t!r}" for t in chopped[:4]))


def test_consumer_prose_carries_no_raw_identifiers(html):
    """Broader visible-text QA than snake_case alone.

    Every pattern here reached a rendered page during this redesign: a raw
    beneficiary key (`prospective_child`), a catalog marker id
    (`transferrin_sat`), an enum tag leading a sentence
    (`partial_substitute:`), a parameter name read as prose
    (`action_given_event`).
    """
    for name, body in _consumer_sheets(html):
        vis = _prose_only(body)
        assert not re.search(r"\bbenefit:[a-z_]", vis), (
            f"raw benefit id in prose on {name!r}")
        assert not re.search(r"\bcomponent:[a-z_]", vis), (
            f"raw component id in prose on {name!r}")
        found = _ID_TOKEN.findall(vis)
        assert not found, f"raw snake_case in prose on {name!r}: {found}"


def test_no_dangling_or_empty_separator_is_rendered(html):
    """A blank entry joined into a list rendered a leading "; ", which reads
    as a dropped citation rather than an absent one."""
    # the actual defect is a list joined with a BLANK first entry, which
    # renders a separator with nothing before it at the start of a cell
    assert not re.search(r"<(?:td|span|div)[^>]*>\s*[;·]\s", html), (
        "a cell opens with a separator, so a list entry was blank")
    assert not re.search(r"[;·]\s*</(?:td|span|div)>", html), (
        "a cell ends with a separator, so a trailing entry was blank")


def test_the_finding_cards_sum_to_the_individual_arm_headline(payload):
    """The invariant that broke silently.

    Per-finding figures were the COMPOSITE attributable value (health plus
    the payer's avoided assay), while the headline beneath them is labeled
    "individual arm". CYP2C19 showed $77.92 = $73.37 health + $4.55 payer,
    DPYD showed $38.91 health-only because its substitution is invalid, and
    the four cards summed to neither headline. They now carry the
    individual-arm health increment and sum to it exactly.
    """
    cards = [f["expected_value"] for f in payload.top_findings
             if f["expected_value"] is not None]
    q = {r["technical"]: r["value"] for r in payload.quantities}
    headline = q["genome-attributable expected present value, individual arm"]
    assert round(sum(cards), 2) == headline, (
        f"cards sum to {sum(cards):.2f}, headline is {headline}")
    # and the payer figure is still reported, in its own arm: a MODELED zero (it was $4.55). Clopidogrel's payoff is small (+$139,
    # 2024 dollars), so the end least favorable to the genome is U = 0, where standard care orders no reactive test and none is
    # avoided. (For the few hours it was +$911 the booked end was the high uptake and the payer's avoided assay was $4.55.)
    # 2026 dollars (D-038): the payoff is +$699 (was +$139) -- the QALY term x1.18891, the costs only x1.05 -- so the booked end is again the high
    # uptake and the payer figure is the avoided assay, not a zero: $4.65, the CY2025 fee restated to 2026 ($4.55 unrestated)
    assert q["replacement-testing expected value, payer arm"] == 4.65
    item = next(r for r in payload.quantities
                if r["technical"] == "replacement-testing expected value, payer arm")
    # the figure is modeled, and its note says whose money it is ("a modeled zero" was the note only while the figure was zero)
    assert item["modeled"] is True and "accrues to the payer, not to you" in item["note"]


def test_no_raw_marker_identifier_appears_in_clinical_prose(html):
    """`transferrin_sat` and a bare `alt` are catalog keys, not laboratory
    names -- the same defect class as a raw beneficiary identifier."""
    sheet = _visible(_sheet(html, "Genome &times; bloodwork")
                     if "Genome &times; bloodwork" in html
                     else _sheet(html, "Genome × bloodwork"))
    assert "transferrin_sat" not in sheet
    assert "transferrin saturation" in sheet
    for acronym in ("ALT", "AST", "GGT"):
        assert acronym in sheet, f"{acronym} rendered lowercase"


def test_truncated_prose_is_marked_as_truncated(html):
    """A clip with no ellipsis reads as a broken renderer rather than an
    editorial cut. _clip exists for this; raw [:n] slices bypassed it."""
    # Slicing a LIST is a selection ("show the top 6"), not a truncation.
    # Only slices of string-valued fields are truncations.
    lists = {"findings", "top_findings", "rungs", "ledger_rows", "arms"}
    src = open(econ_report.__file__).read()
    body = src.split("def _page1(")[1]
    raw = [m for m in re.findall(r'\w+\["([a-z_]+)"\]\[:\d+\]', body)
           if m not in lists]
    assert not raw, f"text sliced without _clip: {raw}"


def test_the_fee_schedule_citation_is_stored_whole(payload):
    """A terminal-width cut had been baked into the LEDGER ROW itself, so the
    appendix cited a source ending "amounts read from the West". Truncating
    for display is the renderer's job; the ledger keeps the citation."""
    from econ.attribution_model import CLFS_SOURCE

    cited = [s for r in payload.ledger_rows for s in r["sources"]
             if "Clinical Laboratory Fee Schedule" in s]
    assert cited, "no ledger row cites the fee schedule"
    for s in cited:
        assert s == CLFS_SOURCE, "a ledger row stores a pre-truncated citation"


def test_no_ledger_source_is_rendered_with_a_leading_separator(html):
    """A blank entry in a sources tuple joined to a leading "; ", which reads
    as a dropped citation rather than an absent one."""
    assert not re.search(r">\s*;\s", html)


def test_the_four_box_flow_cannot_wrap(html):
    """Wrapping put MANAGEMENT on a second row and left the connector before
    it pointing into empty space."""
    assert "flex-wrap:nowrap" in html


def test_no_payload_string_is_a_truncated_copy_of_a_model_string(payload):
    """Catches truncation applied BETWEEN the model and the payload.

    The chopped-prefix test above compares rendered text to the payload, so
    it is blind to a cut baked in upstream: if the payload itself holds the
    short string, there is nothing left to compare against. That is exactly
    what happened -- `CLFS_SOURCE[:90]` was stored in a ledger row, and the
    appendix faithfully rendered a citation ending "amounts read from the
    West".

    So compare the payload against the live model objects. If the model
    holds a LONGER string that starts with a payload string, the payload
    carries a truncated copy.
    """
    from econ.attribution_model import ATTRIBUTIONS, CLFS_SOURCE

    model: set[str] = {CLFS_SOURCE}
    for a in ATTRIBUTIONS.values():
        model.update({a.substitution_note, a.delay_note,
                      a.uptake.low_basis, a.uptake.high_basis})
        for est in (a.trigger.event_probability, a.trigger.action_given_event,
                    a.counterfactual.real_world_uptake,
                    a.counterfactual.action_given_tested):
            model.update({est.source, est.note})
        model.add(a.counterfactual.guideline_source)
    model = {re.sub(r"\s+", " ", m) for m in model if m and len(m) > 60}

    def walk(o, out):
        if isinstance(o, str):
            if len(o) > 40:
                out.append(re.sub(r"\s+", " ", o))
        elif isinstance(o, dict):
            for v in o.values():
                walk(v, out)
        elif isinstance(o, (list, tuple)):
            for v in o:
                walk(v, out)
        return out

    truncated = []
    for got in walk({k: getattr(payload, k) for k in vars(payload)}, []):
        if got.endswith("…"):
            continue
        for full in model:
            if not (full.startswith(got) and len(full) > len(got) + 1):
                continue
            # A value that stops exactly at a delimiter is a deliberate
            # extraction, not a character cut: a card badge shows the first
            # clause of a citation via split(","), which is a label, and the
            # full citation is in the appendix. A cut mid-clause is the bug.
            if full[len(got):len(got) + 2].lstrip().startswith(
                    (",", ";", "\u00b7")):
                continue
            truncated.append((got[-55:], full[len(got):len(got) + 18]))
            break
    assert not truncated, (
        "payload holds a truncated copy of a model string: "
        + "; ".join(f"...{g!r} is missing {r!r}..." for g, r in truncated[:3]))


# ── pagination architecture ───────────────────────────────────────────────
def test_the_stylesheet_does_not_override_the_engines_page_margins():
    """THE PAGINATION INVARIANT, and it is one line of CSS.

    `@page{size:A4;margin:0}` overrode the PDF engine's page margins for
    LAYOUT while the engine still applied them physically. Chrome paginated
    to the full 297mm page, filled it to the bottom edge, and the engine
    then shifted that content into the band holding the running footer:
    content printed up to 35pt below the printable bottom and overprinted
    the research-use disclaimer on six pages.

    Because the cause was global it reproduced with a bare <p> and no
    wrapper at all, which is why it survived four rewrites of the appendix
    row (table rows, grid, float, inline-block) and several margin widths.
    Omitting the declaration makes the content box and the physical margins
    agree, measured at exactly 0.00pt overflow for narrative values of 1, 5,
    15, 30 and 90 lines at every offset down the page.

    A margin declaration may live in PRINT_MARGINS. It may not live in the
    stylesheet's @page rule.
    """
    assert "@page{size:A4}" in econ_report.CSS
    assert "margin:0}" not in econ_report.CSS.split("@page{")[1][:40], (
        "the @page rule sets a margin again; it will silently reintroduce "
        "footer overprinting for any content long enough to fill a page"
    )
    # and the margins the report is designed for are still declared
    assert set(econ_report.PRINT_MARGINS) == {"top", "bottom", "left", "right"}
    assert econ_report.PRINT_MARGINS["bottom"].endswith("mm")


def test_long_narrative_appendix_fields_are_not_wrapped_in_atomic_boxes(html):
    """A long value must be able to fragment.

    An unsplittable box that does not fit prints past the page boundary
    instead of moving, so narrative fields render as a label above a bare
    <p>: no inline-block, no grid or flex child, no overflow container.
    Short key/value records keep the compact two-column shape, where being
    atomic is correct because they move whole.
    """
    for field in ("Counterfactual", "Sources", "Blocked"):
        assert f'<span class="dk">{field}' in html or \
               f'<span class="dk">{field} ' in html, \
            f"{field} is no longer rendered as a narrative record"
    # the narrative container must not be a grid/flex/inline-block
    css = econ_report.CSS
    dn = css.split(".dn{")[1].split("}")[0]
    for banned in ("inline-block", "display:grid", "display:flex",
                   "overflow:hidden"):
        assert banned not in dn, f".dn must not use {banned}"
    assert "break-inside:auto" in dn


def test_no_cross_arm_composite_attribution_reaches_the_report(payload):
    """The composite figure must not appear anywhere the report can show it.

    `attributable_at()` adds the payer's avoided assay to the individual's
    health increment. Both terms are real, but summed they belong to two
    different beneficiaries, and the report's attribution columns are
    individual-arm. The composite leaked through THREE separate payload
    fields before this was caught -- top_findings, pgx and expected_future
    -- each rendering $77.92 where $73.37 belongs, so the four finding cards
    summed to neither headline.

    Asserted against the money index rather than a literal, so it holds if
    the underlying numbers change.
    """
    from econ.attribution_model import ATTRIBUTIONS

    shown = set(payload.money_index)
    leaks = []
    for a in ATTRIBUTIONS.values():
        for u in (a.uptake.low, a.uptake.high):
            composite = a.attributable_at(u)
            health = a.health_increment(u)
            if composite is None or health is None:
                continue
            if composite != health and composite in shown:
                leaks.append((a.pathway, u, composite, health))
    assert not leaks, (
        "cross-arm composite attribution is displayed: "
        + "; ".join(f"{p} at U={u}: ${c} (health is ${h})"
                    for p, u, c, h in leaks))
