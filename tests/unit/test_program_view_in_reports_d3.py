# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D3 (the author, 2026-11-28): the payer view is a section of the comprehensive and the professional report, labeled "Hypothetical, based on assumptions", never summed into a personal total or headline, stating its limits.

The view (`econ/program/program_view.py`, A43) was a page a tool writes. The author decided to put it in the two reports that carry the economics, as a section of its own and not in the summary. What is held here:

  - which reports hold it, and where: the last section of the economics part, in the professional report and the comprehensive one and not the summary;
  - the label, the limits and the plan's own assumptions come before any figure of it, and are the view's own words (`program_view.limits`, `plan_rows`), with every number in them read from the budget;
  - the section is the same in every report (it takes no argument and reads no run) and has no cohort part (that needs a file a tool writes);
  - the figures in it are the standalone page's figures, cell by cell;
  - NOTHING ELSE reads it: the document built with the section switched off is the document built with it, minus the section and its contents link, for both modes;
  - none of its large dollar figures appears anywhere else in the report.

Synthetic inputs only (the committed chip)."""
from __future__ import annotations

import contextlib
import inspect
import io
import re
from pathlib import Path
from unittest import mock

import pytest

from econ.program import payer_budget as pb
from econ.program import program_view as pv
from report import assemble
from report import program_view as page

ROOT = Path(__file__).resolve().parents[2]
LABEL = "Hypothetical, based on assumptions"
MODES_WITH = ("comprehensive", "professional")
LINK = "<a href='#program-view' class='nl'>Payer view (hypothetical)</a>"


# ── where it sits ──────────────────────────────────────────────────────────────────────────────────────────
def test_the_professional_and_the_comprehensive_report_hold_it_and_the_summary_does_not():
    assert assemble.mode_holds("comprehensive", "program_view") and assemble.mode_holds("professional", "program_view")
    assert not assemble.mode_holds("summary", "program_view")


def test_it_is_the_last_section_of_the_economics_part_under_its_own_link():
    economics = next(p for p in assemble._PARTS if p[0] == "part-economics")
    keys = [k for _label, ks in economics[3] for k in ks]
    assert keys[-1] == "program_view" and keys.count("program_view") == 1
    assert assemble._SECTION_LINKS["program_view"] == ("#program-view", "Payer view (hypothetical)")


def test_the_label_is_the_owners_wording_with_one_copy():
    assert pv.LABEL == LABEL


# ── what the section says ───────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def section() -> str:
    return page.render_program_section()


def _text(html: str) -> str:
    html = re.sub(r"<style.*?</style>", " ", html, flags=re.S)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)).replace("&#x27;", "'").replace("&amp;", "&")


def test_the_section_opens_with_its_label_the_limits_and_the_plans_assumptions_before_its_tables(section):
    assert section.count(f'<div class="pv-badge">{LABEL}</div>') == 1
    order = [section.index(m) for m in (f'<div class="pv-badge">{LABEL}</div>', '<div class="pv-lim">', "own assumptions</h3>", "<table", "1. Budget impact")]
    assert order == sorted(order) and len(set(order)) == len(order), order


def test_every_limit_the_view_states_is_in_the_section_in_its_own_words(section):
    v = pv.view(None, None)
    text = _text(section)
    limits = pv.page_text(v)["limits"]
    assert len(limits) == 6
    for heading, sentence in limits:
        assert f"{heading}. {sentence}" in text, heading
    assert [h for h, _ in limits] == ["Not about you", "A hypothetical plan, built on assumptions", "One source, one country",
                                      "What each part can and cannot say", "Two price years", "Not advice"]


def test_the_numbers_in_the_limits_are_the_budgets(section):
    v = pv.view(None, None)
    rows = pb.input_rows(v["budget"])
    by_tier = {t: sum(1 for r in rows if r["tier"] == t) for t in ("published", "derived", "assumption")}
    assert pv.tier_counts(v) == by_tier
    stated = dict(pv.limits(v))["A hypothetical plan, built on assumptions"]
    assert f"Of its {len(rows)} inputs, {by_tier['published']} are printed in the source article, {by_tier['derived']} are derived from printed figures " \
           f"and {by_tier['assumption']} are assumptions of this analysis" in stated
    values = v["budget"]["values"]
    assert f"{values['plan_members']:,.0f} members under 65, {values['churn_per_year']:.0%} of them leaving each year" in stated
    unused = [r for r in v["adoption"] if not r["computed"]]
    assert f"{len(unused)} of the {len(v['adoption'])} rows get no value" in dict(pv.limits(v))["What each part can and cannot say"]
    assert f"The budget is in {v['budget']['price_year']} dollars" in dict(pv.limits(v))["Two price years"]


def test_the_plan_table_lists_the_plan_group_of_inputs_each_with_its_tier(section):
    v = pv.view(None, None)
    plan = [r for r in pb.input_rows(v["budget"]) if r["group"] == pb.PLAN]
    assert [r["key"] for r in pv.plan_rows(v)] == [r["key"] for r in plan] and len(plan) == 5
    for r in plan:
        assert f'data-key="plan.{r["key"]}" data-col="value">{r["shown"]}<' in section
        assert f'{r["tier"]}: ' in section
    assert {r["tier"] for r in plan} == {"published", "assumption"}


def test_the_section_has_one_h2_no_h1_and_no_cohort_part(section):
    assert section.count("<h2") == 1 and "<h1" not in section
    text = _text(section)
    assert "public genomes" not in text and "cohort aggregate" not in text.lower()
    assert "data-key=\"category." not in section and "data-key=\"decision." not in section
    assert section.count('id="program-view"') == 1


def test_it_takes_no_argument_and_reads_no_run_so_it_is_the_same_in_every_report(section):
    assert not inspect.signature(page.render_program_section).parameters
    assert not inspect.signature(assemble._program_view).parameters
    assert page.render_program_section() == section


def test_its_style_is_marked_for_this_section_only(section):
    # a page built from the main report (`_build_consolidated_econ_page`) leaves every `data-section-only` style out
    assert section.startswith('<style data-section-only="program-view">') and section.count("<style") == 1


def test_the_sections_figure_cells_are_the_standalone_pages_cell_by_cell(section):
    cells = re.compile(r'<td class="[tn]" data-key="([^"]+)" data-col="([^"]+)">(.*?)</td>')
    in_section = cells.findall(section)
    in_page = cells.findall(page.render_program_view())
    assert in_section and in_section == in_page, "the section is the page's blocks with one heading level down, and no cohort part"
    keys = {k for k, _c, _t in in_section}
    assert {"budget.net", "base", "scenario.uptake_5pct.net"} <= keys or any(k.startswith("scenario.") for k in keys)


def test_the_standalone_page_carries_the_same_limits_and_plan_and_still_its_cohort_part():
    html = page.render_program_view()
    text = _text(html)
    for heading, sentence in pv.page_text(pv.view(None, None))["limits"]:
        assert f"{heading}. {sentence}" in text
    assert html.count("<h1") == 1 and "3. The 50 public genomes, as context" in html and "No cohort aggregate was given" in html


def test_the_page_says_nothing_of_the_cohort_in_its_notes_unless_a_cohort_file_was_given():
    notes = [h for h, _ in pv.page_text(pv.view(None, None))["notes"]]
    assert "The 50 public genomes" not in notes and len(notes) == 4


# ── nothing else reads it ──────────────────────────────────────────────────────────────────────────────────
@pytest.fixture(scope="module")
def documents() -> dict[str, tuple[str, str]]:
    """For the comprehensive and the professional mode, the main report of the committed synthetic chip built with the section and built with it switched off."""
    out: dict[str, tuple[str, str]] = {}
    with contextlib.redirect_stdout(io.StringIO()):
        from core import qc as qcmod
        from pgx.core import analyze_pgx
        from pipeline.common import load_snp_database, parse_dna_file, tier1_lookup
        path = str(ROOT / "data" / "test_genome.txt")
        df = parse_dna_file(path)
        db = load_snp_database()
        tier1, apoe = tier1_lookup(df, db)
        qc = qcmod.run_qc(df, filepath=path, tier1_match_count=len(tier1), file_format="23andme", db_size=len(db))
        pgx = analyze_pgx(df)
        base = dict(tier1_results=tier1, apoe_genotype=apoe.genotype, ai_results={}, exec_summary=None, dna_filepath=path, no_ai=True,
                    model="none", pgx_result=pgx, qc_result=qc, supplements_in_report=False)

        def same_minute(html: str) -> str:
            html = re.sub(r"[A-Z][a-z]+ \d{2}, \d{4} at \d{2}:\d{2}", "DATE", html)
            return re.sub(r"\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}(?:\.\d+)?(?:[+-]\d{2}:\d{2}|Z)?", "TIMESTAMP", html)

        # the synthetic chip has no priced finding, so no other section of the economics part would be listed; a stand-in keeps the part and its contents block in both builds,
        # so that the only difference between them is the payer view and its link
        stand_in = lambda ctx: '<section id="stand-in-economics"><h2>Stand-in</h2></section>'  # noqa: E731
        with mock.patch.object(assemble, "_commercial_cost", stand_in):
            for mode in (*MODES_WITH, "summary"):
                with_section = same_minute(assemble.build_html_report(**base, report_mode=mode))
                with mock.patch.object(assemble, "_program_view", lambda: ""):
                    without = same_minute(assemble.build_html_report(**base, report_mode=mode))
                out[mode] = (with_section, without)
    return out


@pytest.mark.parametrize("mode", MODES_WITH)
def test_the_document_without_the_section_is_the_document_with_it_minus_the_section_and_its_link(documents, mode):
    with_section, without = documents[mode]
    fragment = page.render_program_section()
    assert with_section.count(fragment) == 1 and without.count("program-view") == 0
    assert with_section.count(LINK) == 1
    removed = with_section.replace("\n\n" + fragment, "").replace("\n  " + LINK, "")
    assert removed == without, "something else in the report changed with the payer view: a total, a headline or a figure read it"


def test_the_summary_is_the_same_with_the_section_switched_off_or_on_and_never_names_it(documents):
    with_section, without = documents["summary"]
    assert with_section == without and "program-view" not in with_section and "Hypothetical, based on assumptions" not in with_section


@pytest.mark.parametrize("mode", MODES_WITH)
def test_the_section_is_in_the_contents_once_and_its_link_lands_on_it(documents, mode):
    html = documents[mode][0]
    assert html.count('id="program-view"') == 1 and html.count("href='#program-view'") == 1
    contents = html[html.index('<nav class="toc rc-nav"'):html.index("</nav>")]
    assert LINK in contents
    economics = contents[contents.index("2 · Economics"):contents.index("3 · Health and medicines")]
    assert economics.index("Commercial cost") < economics.index(LINK), "the payer view is listed after the commercial cost, the last section before it"


@pytest.mark.parametrize("mode", MODES_WITH)
def test_none_of_its_large_dollar_figures_appears_elsewhere_in_the_report(documents, mode):
    with_section, without = documents[mode]
    figures = sorted({m for m in re.findall(r"\$[\d,]{6,}", _text(page.render_program_section()))})
    assert len(figures) >= 10, figures
    leaked = [f for f in figures if f in _text(without)]
    assert not leaked, f"figures of the payer view that the rest of the report also prints: {leaked}"


# ── what the economics parity audit sees (ledger E-379) ─────────────────────────────────────────────────────
# On its first try the section failed 17 tests of the eight parity test files, which the lane's own run had not included: 69 dollar figures in no canonical entity's row, and a "$0" that was
# "$0.73". The section is a population view on the plan's own assumptions, so it is not made canonical (that would put hypothetical figures in the set the person's totals come from); the audit
# has a mark for exactly this, the illustration (`econ_anchor.ILLUSTRATIVE`: a cohort or payer model, in no total) with a badge word visible inside it, and the section now carries both.
@pytest.fixture(scope="module")
def reference():
    """The parity audit's own reference scenario (the one `test_econ_parity` audits): its economic artifacts and the canonical set they are held to."""
    from tools.econ_reference_scenario import artifacts, build
    built = build()
    return built, artifacts(built)


def _audit(built, arts):
    from tools.econ_parity import audit
    return audit(built, arts)


def _unmatched_with(reference, replacement: str) -> int:
    built, arts = reference
    return len(_audit(built, {**arts, "report.html": arts["report.html"].replace(page.render_program_section(), replacement)})["unmatched"])


def test_the_section_is_a_marked_illustration_that_holds_its_badge_word_inside_it(section):
    from report import econ_anchor as ea
    opening = section[section.index("<section"):section.index(">", section.index("<section")) + 1]
    assert ea.ILLUSTRATIVE.strip() in opening and 'id="program-view"' in opening
    head, sentence = pv.page_text(pv.view(None, None), cohort_part=False)["stamp"]
    assert head == "HYPOTHETICAL:" and head in ea.ILLUSTRATIVE_BADGES, "one of the audit's own badge words, the owner's for a figure on the model's own assumptions"
    assert f"<strong>{head}</strong>" in section and f"{head} {sentence}" in _text(section)
    assert "not this genome's value" in sentence and "none is added to any total, headline or value in this report" in sentence
    assert section.index(head) < section.index('<p class="pv-intro">'), "the badge comes before any figure"


def test_the_parity_audit_reads_every_dollar_figure_of_the_section_as_part_of_an_unsummed_illustration(reference):
    from tools.econ_parity import figures
    built, arts = reference
    fragment = page.render_program_section()
    assert arts["report.html"].count(fragment) == 1, "the reference report is built in the default mode, which holds the section"
    n = len(figures(fragment))
    assert n >= 60, n
    got = _audit(built, arts)
    assert got["unmatched"] == [] and got["failures"] == []
    assert got["gates"] == {"ENTITY_LEVEL_PARITY": "PASS", "SIGN_SENSITIVE_PARITY": "PASS", "RATIO_PARITY": "PASS"}
    base = _audit(built, {**arts, "report.html": arts["report.html"].replace(fragment, "")})
    here, there = got["artifacts"]["report.html"], base["artifacts"]["report.html"]
    assert here["ILLUSTRATIVE"] - there["ILLUSTRATIVE"] == n, "every one of its figures is read as an illustration's"
    assert {k: v for k, v in here.items() if k != "ILLUSTRATIVE"} == {k: v for k, v in there.items() if k != "ILLUSTRATIVE"}, "and none as a price, an input or a canonical figure"
    assert got["unrendered_results"] == base["unrendered_results"] == [] and got["unrendered_ratios"] == base["unrendered_ratios"]


def test_the_exemption_is_the_mark_and_the_badge_together_and_nothing_wider(reference):
    """Non-vacuity: the audit still fails each of the three ways this section could slip past it."""
    from report import econ_anchor as ea
    from tools.econ_parity import figures
    fragment = page.render_program_section()
    n = len(figures(fragment))
    assert _unmatched_with(reference, fragment) == 0
    assert _unmatched_with(reference, fragment.replace("HYPOTHETICAL:", "Hypothetical:")) == n, "the mark without the badge word buys nothing"
    assert _unmatched_with(reference, fragment.replace(ea.ILLUSTRATIVE, "")) == n, "the badge word without the mark buys nothing"
    assert _unmatched_with(reference, fragment + "<p>Projected lifetime saving $12,345</p>") == 1, "a figure beside the section, not inside it, is still unmatched"


def test_the_section_anchors_no_canonical_entity_and_is_in_the_report_only(reference, section):
    built, arts = reference
    assert not re.search(r"data-econ-(?:key|row|derived|id)\b", section), "no entity of the person's canonical set is anchored in it, so none of them reads from it"
    assert "program-view" not in arts["economics.html"] and "program-view" not in arts["economic_analysis.html"]
    payload = built["payload"]
    assert "program" not in {k for k in (payload if isinstance(payload, dict) else vars(payload))}, "and the payload the pages are built from has no key for it"


def test_its_figures_in_cents_are_not_read_as_a_bare_dollar_zero(section):
    from _zero_kinds_e2 import bare_zeros_without_a_kind
    assert re.search(r"\$0\.\d\d", _text(section)), "the section prints per-member-per-month figures under a dollar"
    assert not bare_zeros_without_a_kind(section), "and no true zero is in it"
