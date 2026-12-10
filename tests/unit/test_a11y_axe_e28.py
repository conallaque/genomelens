# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E28 (the ranking's B7): the axe runner groups, ranks and gates what axe reports; the accessibility page says only what is so; the main report passes axe in every mode where axe is available.

`tools/dev/a11y_axe.py` runs axe-core in Chromium over rendered pages in the light and the dark scheme. Its pure parts (which pages, grouping by rule, the impact floor and the allowlist, the printed summary, the
exit code) are tested here with invented results. `docs/ACCESSIBILITY.md` says what was and was not checked: its command and flags are the tool's, every test it names exists, and the limits register has the row that
points to it. The last test is opt-in, because axe-core is not vendored: with `GENOMELENS_AXE_JS` naming a copy it builds the main report in each mode as the pipeline writes it and requires that no rule but text
contrast fires (the regression test of E25 on real axe). Synthetic inputs only.
"""
from __future__ import annotations

import contextlib
import io
import json
import os
import re
from pathlib import Path

import pytest

with contextlib.redirect_stdout(io.StringIO()):
    from tools.dev import a11y_axe as ax

ROOT = Path(__file__).resolve().parents[2]
DOC = (ROOT / "docs" / "ACCESSIBILITY.md").read_text(encoding="utf-8")


def _run(page: str, scheme: str, *violations: tuple[str, str, int], folder: str = "run") -> dict:
    return {"page": page, "folder": folder, "scheme": scheme,
            "violations": [{"id": i, "impact": impact, "help": f"help for {i}", "nodes": n, "sample": []} for i, impact, n in violations]}


FAKE = {"runs": [
    _run("report.html", "light", ("color-contrast", "serious", 15), ("link-name", "serious", 2), ("region", "moderate", 300)),
    _run("report.html", "dark", ("color-contrast", "serious", 30), ("region", "moderate", 300)),
    _run("economics.html", "light", ("color-contrast", "serious", 2), ("heading-order", "moderate", 4)),
    _run("economics.html", "dark", ("color-contrast", "serious", 432), ("heading-order", "moderate", 4)),
    _run("start_here.html", "light"), _run("start_here.html", "dark"),
]}


# ── which pages ──────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_pages_are_the_named_files_and_the_html_files_of_each_named_folder(tmp_path):
    (tmp_path / "b.html").write_text("<p>b</p>")
    (tmp_path / "a.html").write_text("<p>a</p>")
    (tmp_path / "notes.txt").write_text("x")
    (tmp_path / "sub").mkdir()
    (tmp_path / "sub" / "deep.html").write_text("<p>deep</p>")
    other = tmp_path / "c.html"
    other.write_text("<p>c</p>")
    assert [p.name for p in ax.collect_pages([str(tmp_path / "sub")])] == ["deep.html"]
    assert [p.name for p in ax.collect_pages([str(tmp_path)])] == ["a.html", "b.html", "c.html"]
    assert [p.name for p in ax.collect_pages([str(other), str(tmp_path / "a.html")])] == ["c.html", "a.html"]


# ── grouping, ranking, gating ────────────────────────────────────────────────────────────────────────────────────────────
def test_the_summary_groups_by_rule_and_ranks_worst_impact_then_most_nodes_first():
    rows = ax.summarize(FAKE)
    assert [r["id"] for r in rows] == ["color-contrast", "link-name", "region", "heading-order"]
    contrast = rows[0]
    assert contrast["nodes"] == {"light": 17, "dark": 462} and contrast["pages"] == ["run/economics.html", "run/report.html"]
    assert rows[2]["nodes"] == {"light": 300, "dark": 300} and rows[3]["pages"] == ["run/economics.html"]


def test_a_page_with_nothing_adds_no_row():
    assert [r["id"] for r in ax.summarize({"runs": [_run("a.html", "light"), _run("a.html", "dark")]})] == []


def test_the_floor_and_the_allowlist_decide_what_fails():
    rows = ax.summarize(FAKE)
    assert [r["id"] for r in ax.failing(rows)] == ["color-contrast", "link-name"]
    assert [r["id"] for r in ax.failing(rows, allow={"color-contrast"})] == ["link-name"]
    assert [r["id"] for r in ax.failing(rows, allow={"color-contrast", "link-name"})] == []
    assert [r["id"] for r in ax.failing(rows, "moderate", {"color-contrast", "link-name"})] == ["region", "heading-order"]
    assert [r["id"] for r in ax.failing(rows, "critical")] == []


def test_the_rendering_names_each_rule_and_each_error_and_says_when_there_is_nothing():
    text = ax.render(ax.summarize(FAKE), [{"page": "x.html", "folder": "run", "scheme": "dark", "error": "TimeoutError: slow"}])
    assert re.search(r"serious\s+color-contrast\s+pages\s+2\s+nodes light\s+17\s+dark\s+462\s+help for color-contrast", text), text
    assert "ERROR run/x.html (dark): TimeoutError: slow" in text
    assert ax.render([], []) == "axe found nothing on any page"


# ── the command ─────────────────────────────────────────────────────────────────────────────────────────────────────────
@pytest.fixture()
def fake_axe(tmp_path, monkeypatch):
    axe = tmp_path / "axe.min.js"
    axe.write_text("// a stand-in")
    page = tmp_path / "p.html"
    page.write_text("<p>p</p>")

    def with_result(result):
        monkeypatch.setattr(ax, "run_axe", lambda js, pages, schemes=ax.SCHEMES: result)
        return ["--axe", str(axe), str(page)]
    return with_result


def test_the_exit_code_is_zero_when_only_allowed_rules_fire(fake_axe, capsys):
    only = {"runs": [_run("p.html", "light", ("color-contrast", "serious", 3)), _run("p.html", "dark", ("color-contrast", "serious", 9))]}
    assert ax.main([*fake_axe(only), "--allow", "color-contrast"]) == 0
    assert "color-contrast" in capsys.readouterr().out


def test_the_exit_code_is_one_for_a_serious_rule_that_is_not_allowed_and_for_an_error(fake_axe):
    assert ax.main([*fake_axe(FAKE), "--allow", "color-contrast"]) == 1
    errored = {"runs": [{"page": "p.html", "folder": "run", "scheme": "light", "error": "TimeoutError: slow"}]}
    assert ax.main(fake_axe(errored)) == 1
    assert ax.main(fake_axe({"runs": [_run("p.html", "light")]})) == 0


def test_the_raw_result_is_written_when_asked(fake_axe, tmp_path):
    out = tmp_path / "result.json"
    ax.main([*fake_axe(FAKE), "--out", str(out), "--allow", "color-contrast", "--allow", "link-name"])
    assert json.loads(out.read_text())["runs"][0]["page"] == "report.html"


def test_the_copy_of_axe_comes_from_the_flag_or_the_environment_variable(tmp_path, monkeypatch, capsys):
    page = tmp_path / "p.html"
    page.write_text("<p>p</p>")
    axe = tmp_path / "axe.min.js"
    axe.write_text("// a stand-in")
    seen = []
    monkeypatch.setattr(ax, "run_axe", lambda js, pages, schemes=ax.SCHEMES: seen.append(js) or {"runs": [_run("p.html", "light")]})
    monkeypatch.delenv(ax.AXE_ENV, raising=False)
    assert ax.main([str(page)]) == 2 and "give --axe" in capsys.readouterr().err
    monkeypatch.setenv(ax.AXE_ENV, str(axe))
    assert ax.main([str(page)]) == 0 and seen == ["// a stand-in"]
    monkeypatch.setenv(ax.AXE_ENV, str(tmp_path / "missing.js"))
    assert ax.main([str(page)]) == 2 and "is not a file" in capsys.readouterr().err
    assert ax.main(["--axe", str(axe), str(page)]) == 0, "the flag wins over a bad variable"


def test_no_pages_is_a_usage_error(tmp_path, capsys):
    axe = tmp_path / "axe.min.js"
    axe.write_text("//")
    empty = tmp_path / "empty"
    empty.mkdir()
    assert ax.main(["--axe", str(axe), str(empty)]) == 2
    assert "no HTML pages found" in capsys.readouterr().err


# ── the page ─────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_the_command_and_the_flags_the_page_gives_are_the_tools():
    flags = {opt for action in ax.build_parser()._actions for opt in action.option_strings}
    named = set(re.findall(r"`(--[a-z][a-z-]*)`", DOC)) | set(re.findall(r"\s(--[a-z][a-z-]*)[ =]", DOC))
    assert {"--axe", "--out", "--fail-on", "--allow"} <= named and named - {"--no-ai", "--pdf", "--report-mode", "--output"} <= flags, sorted(named - flags)
    assert "python -m tools.dev.a11y_axe" in DOC and (ROOT / "tools" / "dev" / "a11y_axe.py").is_file()


def test_every_test_the_page_names_exists():
    named = re.findall(r"`(tests/[A-Za-z0-9_/]+\.py)`", DOC)
    assert len(named) >= 8, "non-vacuity: the page cites its tests"
    assert [f for f in named if not (ROOT / f).is_file()] == []


def test_the_report_modes_the_page_names_are_the_programs():
    from core.report_modes import MODES
    assert all(f"`{m}`" in DOC for m in MODES)


def test_the_limits_register_has_the_row_that_points_here():
    row = next((ln for ln in (ROOT / "docs" / "LIMITATIONS.md").read_text(encoding="utf-8").splitlines() if re.match(r"\| 9 \|", ln)), "")
    assert "checked by programs, not by people" in row and "(ACCESSIBILITY.md)" in row, row


# ── axe itself, where it is available ────────────────────────────────────────────────────────────────────────────────────
@pytest.mark.parametrize("mode", ["summary", "professional", "comprehensive"])
def test_nothing_but_text_contrast_fires_on_the_main_report(mode, tmp_path):
    """The regression test of E25 on real axe (opt-in: `GENOMELENS_AXE_JS=/path/to/axe.min.js`)."""
    axe = os.environ.get(ax.AXE_ENV, "")
    if not axe or not Path(axe).is_file():
        pytest.skip(f"{ax.AXE_ENV} does not name a copy of axe-core")
    pytest.importorskip("playwright.sync_api")
    with contextlib.redirect_stdout(io.StringIO()):
        from report import assemble
        from report.reader_text import reader_text
        html = reader_text(assemble.build_html_report(tier1_results=[], apoe_genotype=None, ai_results={}, exec_summary=None, dna_filepath="/synthetic/t.vcf.gz",
                                                      no_ai=True, model="none", report_mode=mode))
    page = tmp_path / "report.html"
    page.write_text(html, encoding="utf-8")
    try:
        result = ax.run_axe(Path(axe).read_text(encoding="utf-8"), [page])
    except Exception as e:      # no browser binary on this machine
        pytest.skip(f"Chromium is not available: {e}")
    assert not any("error" in r for r in result["runs"]), result["runs"]
    fired = {r["id"] for r in ax.summarize(result)}
    assert fired <= {"color-contrast"}, sorted(fired - {"color-contrast"})
