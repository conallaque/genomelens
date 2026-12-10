# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E9 (the coordinator's ruling of 2026-11-25, on the review's P0-3): a page whose lines record no evidence tier says so once, at its head.

The life-stage playbook, the exercise page, the wellness and environmental sections, the holistic synthesis, the longevity plan and the personalized plan are
general lifestyle guidance. The program records no evidence tier for their lines, so none is invented, and "Cannot assess" is not printed on each of them
(it means the input does not cover a finding, which is not what is true of these lines). Each carries one plain line right after its first heading: these are
general lifestyle guidance with no evidence grade; the graded lines are in the report's recommendation list.

The tests build every such page and section from the committed synthetic chip, check that each has advice-like lines and no grade of its own (so the line is
not decoration), that each carries the line where the pipeline writes it, that the line invents no grade, and that every page with advice-like lines has
grades or the line. The pages the wellness stages write are a closed list: a new one must be classed here. Synthetic inputs only."""
from __future__ import annotations

import contextlib
import html as htmllib
import inspect
import io
import re
from pathlib import Path

import pytest

from report import evidence_banners as eb

ROOT = Path(__file__).resolve().parents[2]
#: the words an advice line starts with (or follows a sentence end with): a page with two or more is a page of recommendation-like lines
ADVICE = re.compile(r"(?:^|[.:;•·]\s+|\s)(Keep|Aim|Limit|Avoid|Increase|Reduce|Eat|Add|Try|Take|Consider|Discuss|Ask|Prioritize|Schedule|Get|Use|Choose|"
                    r"Include|Cap|Cut|Train|Sleep|Stop|Start|Drink|Walk|Lift|Spend|Do|Maintain|Focus|Supplement|Expose|Dim|Check)\s", re.M)


def _visible(html: str) -> str:
    html = re.sub(r"<style.*?</style>|<script.*?</script>", "", html, flags=re.S)
    return htmllib.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)))


def _advice(html: str) -> int:
    return len(ADVICE.findall(_visible(html)))


@pytest.fixture(scope="module")
def built() -> dict[str, str]:
    """Each page or section as its renderer writes it, before the pipeline wraps it."""
    with contextlib.redirect_stdout(io.StringIO()):
        from pipeline.common import _render_longevity_html, parse_dna_file
        from report.pages.wellness import (
            build_environmental_optimization_html,
            build_holistic_synthesis_html,
            build_life_stage_playbook_html,
            build_wellness_html,
        )
        from report.personalized_plan import build_personalized_plan, render_plan_html
        from wellness import core as wcore
        from wellness import environmental_optimization as eo
        from wellness import exercise, holistic_synthesis, life_stage_playbook, longevity, nutrition
        df = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
        ex, nu, wl = exercise.analyze_exercise(df), nutrition.analyze_nutrition(df), wcore.analyze_wellness(df)
        envopt = eo.analyze_environmental_optimization(df, latitude=43.0)
        holistic = holistic_synthesis.analyze_holistic_synthesis(tier1_results={"apoe_genotype": "e3/e3"})
        lsp = life_stage_playbook.analyze_life_stage_playbook(age=50, holistic_synthesis_result=holistic, tier1_results={"apoe_genotype": "e3/e3"})
        integrated = longevity.integrated_longevity_plan(nu, ex)
        plan = build_personalized_plan(exercise_result=ex, nutrition_result=nu)
        return {
            "wellness": build_wellness_html(wl), "environmental-optimization": build_environmental_optimization_html(envopt),
            "life-stage-playbook": build_life_stage_playbook_html(lsp), "holistic-synthesis": build_holistic_synthesis_html(holistic),
            "exercise.html": exercise.render_exercise_html(ex, file_label="t"),
            "longevity.html": _render_longevity_html(integrated, "t"),
            "personalized_plan.html": render_plan_html(plan, file_label="t", report_link="report.html"),
            "nutrition.html": nutrition.render_nutrition_html(nu, file_label="t"),
        }


# ── the helper ───────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_line_is_the_coordinators_words_and_invents_no_grade():
    line = eb.lifestyle_line()
    text = _visible(line).strip()
    assert text == ("These are general lifestyle guidance with no evidence grade; the graded lines are in the report's recommendation list.")
    assert "data-evidence=" not in line and "Cannot assess" not in line and 'data-rec="page"' in line


def test_the_line_goes_right_after_the_first_heading_once_and_an_empty_section_stays_empty():
    section = '<section id="x"><h2>Title</h2><p>Keep it up.</p></section>'
    once = eb.with_lifestyle_line(section)
    assert once.index("</h2>") < once.index('class="evi-lifestyle"') < once.index("<p>Keep it up.")
    assert eb.with_lifestyle_line(once) == once and once.count('class="evi-lifestyle"') == 1
    assert eb.with_lifestyle_line("") == "" and eb.with_lifestyle_line("  \n") == "  \n"
    assert eb.with_lifestyle_line("<html><body><h1>T</h1></body></html>").index('class="evi-lifestyle"') > 0
    assert eb.with_lifestyle_line("<p>no heading</p>").startswith('<p class="evi-lifestyle"')


# ── the pages ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_each_page_as_its_renderer_writes_it_has_recommendation_like_lines_and_no_grade(built):
    """Non-vacuity: before the line, every one of these is advice with nothing to say how well it is supported."""
    for name, html in built.items():
        # the committed chip yields no cross-panel pattern, so its holistic synthesis has no advice line to show (it is classed all the same)
        assert _advice(html) >= 2 or name == "holistic-synthesis", (name, _advice(html))
        assert "data-evidence=" not in html and 'class="evi-lifestyle"' not in html, name


def test_each_ungraded_section_and_page_carries_the_line_right_after_its_first_heading(built):
    for name in (*eb.UNGRADED_SECTIONS, *eb.UNGRADED_PAGES):
        wrapped = eb.with_lifestyle_line(built[name])
        assert wrapped.count('class="evi-lifestyle"') == 1, name
        at = wrapped.index('<p class="evi-lifestyle"')
        assert _visible(wrapped[:at]).strip(), f"{name}: the line comes after the heading"
        after = _visible(wrapped[at:]).strip()[:160]
        assert after.startswith("These are general lifestyle guidance with no evidence grade"), (name, after)


def test_every_page_with_recommendation_like_lines_has_grades_or_the_line(built):
    wrapped = {n: eb.with_lifestyle_line(h) for n, h in built.items() if n in (*eb.UNGRADED_SECTIONS, *eb.UNGRADED_PAGES)}
    wrapped["nutrition.html"] = eb.with_nutrition_banner(built["nutrition.html"])           # graded by its own banner
    for name, html in wrapped.items():
        if _advice(html) >= 2:
            assert "data-evidence=" in html or 'class="evi-lifestyle"' in html, name


def test_the_report_builder_writes_the_line_in_each_ungraded_section_once_and_nowhere_else(built):
    """Through `build_html_report`: the four sections carry it; the recommendation list, the category tables and the supplement section do not need it."""
    from report import assemble
    with contextlib.redirect_stdout(io.StringIO()):
        from pipeline.common import parse_dna_file
        from wellness import core as wcore
        from wellness import environmental_optimization as eo
        from wellness import holistic_synthesis, life_stage_playbook
        df = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
        holistic = holistic_synthesis.analyze_holistic_synthesis(tier1_results={"apoe_genotype": "e3/e3"})
        kw = dict(wellness_result=wcore.analyze_wellness(df), environmental_optimization_result=eo.analyze_environmental_optimization(df, latitude=43.0),
                  holistic_synthesis_result=holistic,
                  life_stage_playbook_result=life_stage_playbook.analyze_life_stage_playbook(
                      age=50, holistic_synthesis_result=holistic, tier1_results={"apoe_genotype": "e3/e3"}))
        report = assemble.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
                                            no_ai=True, model="none", **kw)
    assert report.count('class="evi-lifestyle"') == len(eb.UNGRADED_SECTIONS)
    for sid in eb.UNGRADED_SECTIONS:
        section = re.search(rf'<section[^>]*\bid="{sid}"', report)
        assert section, sid
        end = report.index("</section>", section.start())
        assert 'class="evi-lifestyle"' in report[section.start():end], sid


def test_the_pipeline_wraps_the_ungraded_pages_where_it_writes_them():
    pages, dashboard = (inspect.getsource(__import__(m, fromlist=["x"])) for m in ("pipeline.stages.pages", "pipeline.stages.dashboard"))
    assert "with_lifestyle_line(render_exercise_html(" in pages
    assert "with_lifestyle_line(render_plan_html(" in dashboard and "with_lifestyle_line(_render_longevity_html(" in dashboard


#: every page the wellness stages write, and how each says how well its lines are supported (a new page must be classed here)
PAGES_OF_THE_WELLNESS_STAGES = {
    "bloodwork.html": "measured laboratory values, not lifestyle advice",
    "supplements.html": "graded product by product (core.evidence_hierarchy)",
    "nutrition.html": "graded by its banner (report.evidence_banners.nutrition_banner)",
    "exercise.html": "the lifestyle line",
    "personalized_plan.html": "the lifestyle line",
    "longevity.html": "the lifestyle line",
}


def test_the_pages_the_wellness_stages_write_are_a_closed_list_and_the_ungraded_ones_are_the_lines():
    written = set()
    for module in ("pages", "dashboard"):
        src = (ROOT / "pipeline" / "stages" / f"{module}.py").read_text(encoding="utf-8")
        written |= set(re.findall(r'["\']([a-z_]+\.html)["\']', src))
    assert written == set(PAGES_OF_THE_WELLNESS_STAGES), sorted(written ^ set(PAGES_OF_THE_WELLNESS_STAGES))
    assert {n for n, how in PAGES_OF_THE_WELLNESS_STAGES.items() if how == "the lifestyle line"} == set(eb.UNGRADED_PAGES)
