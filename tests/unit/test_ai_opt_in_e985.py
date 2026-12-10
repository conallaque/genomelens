# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-985: the local AI interpretation is opt-in, and every AI block opens with a warning (the author, 12-09: "Yes, both").

A run without `--ai` makes no AI call; `--ai`, or an explicit `--model NAME` (the user's own command passes `--model mistral-small:latest`),
turns it on; `--no-ai` is still accepted. Each AI block's header starts with the warning, outside the AI-written text, which is unchanged."""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from core import ai_warning as W
from core import artifact_emission as ae
from core import local_model_gate as G

ROOT = Path(__file__).resolve().parents[2]
WARNING = "Local AI interpretation: unverified, may contradict this report's findings; never use it for medical decisions."
AI_TEXT = "The model wrote **this** sentence; it stays exactly as written."


def _args(*extra):
    import cli
    return cli.build_parser().parse_args(["/nonexistent/genome.txt", *extra])


def test_the_warning_is_exact():
    assert W.AI_WARNING == WARNING


@pytest.mark.parametrize("extra, ai_on, model", [
    ((), False, None),
    (("--no-ai",), False, None),
    (("--ai",), True, None),
    (("--model", "mistral-small:latest"), True, "mistral-small:latest"),
    (("--model", "mistral-small:latest", "--no-ai"), False, "mistral-small:latest"),
])
def test_the_ai_runs_only_when_asked_for(extra, ai_on, model):
    import cli
    a = _args(*extra)
    assert a.no_ai is (not ai_on)
    assert a.model == (model or cli.DEFAULT_OLLAMA_MODEL)


def test_a_default_run_has_no_ai_stage_and_never_asks_the_daemon(monkeypatch):
    from tests.unit.test_local_model_gate import _halt_if_input_is_read, _patch_run
    pipeline, Read = _halt_if_input_is_read(monkeypatch)

    def boom(*a, **k):
        raise AssertionError("a run without --ai must not ask the daemon anything")
    monkeypatch.setattr(G, "daemon_tags", boom)
    _patch_run(monkeypatch, pipeline, "log", lambda *a, **k: None)
    with pytest.raises(Read):
        pipeline.run_pipeline(_args())


@pytest.mark.parametrize("extra", [("--ai",), ("--model", "mistral-small:latest")])
def test_ai_or_an_explicit_model_turns_the_ai_stage_on(monkeypatch, extra):
    from tests.unit.test_local_model_gate import _halt_if_input_is_read, _patch_run
    pipeline, Read = _halt_if_input_is_read(monkeypatch)
    asked = []

    def tags(*a, **k):
        asked.append(True)
        raise G.NonLocalInference("stopped here by the test")
    monkeypatch.setattr(G, "daemon_tags", tags)
    _patch_run(monkeypatch, pipeline, "log", lambda *a, **k: None)
    try:
        rc = pipeline.run_pipeline(_args(*extra))
    except Read:
        rc = None
    assert asked, "the local-model preflight ran"
    assert rc == 2


def test_the_help_says_the_ai_is_off_by_default():
    import cli
    h = " ".join(cli.build_parser().format_help().split())
    assert "--ai" in h and "off by default" in h and "naming one also turns the AI on" in h


def test_every_ai_block_header_opens_with_the_warning_and_keeps_the_ai_text():
    from report.components.html import _patch_ai_section_in_html, _prepend_ai_interpretation
    module = _prepend_ai_interpretation("<section><h2>Blood type</h2><p>x</p></section>", AI_TEXT)
    assert module.index(WARNING) < module.index("AI interpretation</div>") and "this</strong> sentence" in module
    patched, ok = _patch_ai_section_in_html('<details id="cat-x"><summary>s</summary></details>', "cat-x", AI_TEXT)
    assert ok and patched.index(WARNING) < patched.index('<div class="ai-title">') and AI_TEXT in patched
    batched = W.add_to_batched('<div class="bi" data-x="1"><h2>Findings</h2><div class="bi-sum">' + AI_TEXT + "</div></div>")
    assert batched.startswith('<div class="bi" data-x="1">' + W.warning_html()) and AI_TEXT in batched
    assert W.add_to_batched(batched) == batched


def test_the_report_sections_put_the_warning_above_their_headers():
    src = (ROOT / "report" / "assemble.py").read_text(encoding="utf-8")
    for header in ("<div class=\"ai-title\">AI Interpretation</div>", "<h2>Executive Summary <span class=\"ai-pill\">AI</span></h2>",
                   "<h2>Cross-Category Interactions <span class=\"ai-pill\">AI</span></h2>"):
        lines = src.splitlines()
        i = next(n for n, line in enumerate(lines) if header in line)
        assert "ai_warning_html()" in lines[i - 1], header


def test_the_narrative_page_header_gets_the_warning_when_written(tmp_path):
    page = ('<html><body><div class="narr-wrap"><header class="narr-header"><h1 class="narr-title">Your Genetic Story</h1></header>'
            f'<div class="narr-body">{AI_TEXT}</div></div></body></html>')
    ae.reset()
    ae.establish(established_by="e985", classification=ae.DataClassification.PRIVATE_PERSONAL, private_roots=[tmp_path])
    try:
        out = ae.emit_text(tmp_path / "narrative_report.html", page, writer_id="e985",
                           artifact_kind=ae.ArtifactKind.HTML_REPORT).read_text()
    finally:
        ae.reset()
    assert out.count(WARNING) == 1
    assert out.index('<header class="narr-header">') < out.index(WARNING) < out.index("Your Genetic Story")
    assert f'<div class="narr-body">{AI_TEXT}</div>' in out
    assert W.add_to_narrative("<html><body><main>not a narrative</main></body></html>").count(WARNING) == 0


def test_no_protected_ai_text_file_carries_the_warning():
    for p in ("report/narrative.py", "report/batched_interpretation.py", "pipeline/stages/interpretation.py", "core/ollama.py"):
        assert "ai_warning" not in (ROOT / p).read_text(encoding="utf-8"), p
    assert re.search(r"add_to_narrative\(add_to_html\(text\)\)", (ROOT / "core" / "artifact_emission.py").read_text(encoding="utf-8"))
