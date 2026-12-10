# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The local page's "Quick guide" (C10, 2026-11-24; the continuation plan's 4.1, "what to do first"): `tools/run/web_page.py`. It was first called "Start here", which
is what each run's own page about its results is called (Lane D's D12), so the page had two things of that name.

A person who opens the page for the first time, and a non-expert reader in a usability test, should be told in plain words what it does, what to do
first, and what it is not. What is pinned here: a button in the header opens a dialog (the browser's own `<dialog>`, so Escape closes it and the page
behind it is inert); it opens by itself once, on a first visit, and remembers that it was shown (browser storage that may be blocked is only ever used
inside `try`); it names what the page really has (the Reference data card, Your files, the synthetic test genome, the Run button, the reports), says
that nothing is uploaded, that the result is not medical advice, where results stay and how to quit; and it loads nothing and calls nothing.
"""
from __future__ import annotations

import re

from tools.run import web_page


def _page() -> str:
    return web_page.render_page(nonce="n", token="k")


def _function(script: str, name: str) -> str:
    start = re.search(rf"(?:async )?function {name}\(", script)
    assert start, name
    rest = script[start.end():]
    end = re.search(r"\n(?:async function |function |/\* )", rest)
    return script[start.start():start.end() + (end.start() if end else len(rest))]


def test_the_header_has_a_button_that_opens_a_labeled_dialog_with_a_way_to_close_it():
    html = _page()
    assert 'id="start-open"' in html and 'id="start-close"' in html and "Got it" in html
    dialog = re.search(r'<dialog class="start" id="start-dialog" aria-labelledby="(\w[\w-]*)">(.*?)</dialog>', html, re.S)
    assert dialog, "the dialog is missing"
    assert f'id="{dialog.group(1)}"' in dialog.group(2)                                  # its label is inside it
    assert html.index('id="start-open"') < html.index('id="privacy"')                    # the button sits beside the privacy chip, in the header
    assert html.index('id="start-open"') < html.index("</header>") < html.index('id="start-dialog"')


def test_the_guide_is_called_the_quick_guide_because_each_run_has_a_start_here_page_of_its_own():
    html = _page()
    assert re.search(r'<button type="button" class="btn" id="start-open">Quick guide</button>', html) and '<h2 id="start-h">Quick guide</h2>' in html
    assert ">Start here<" not in html.split("<script")[0].replace('["start_here.html", "Start here"]', "")      # nothing in the page's own markup is named after the run's page


def test_the_guide_names_what_the_page_really_has_and_what_it_is_not():
    html = _page()
    guide = re.search(r'<dialog class="start".*?</dialog>', html, re.S).group(0)
    text = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", guide))
    for said in ("Nothing is uploaded", "there is no account", "Get the reference data, once", "Add your file", "Check the details", "Run the analysis",
                 "Read the reports", "This is not medical advice", "education and research", "a doctor or a genetic counselor",
                 "Your results stay here", "To quit", "Quit from its icon in the Dock", "Control-C"):
        assert said in text, said
    # each thing the guide points at is on the page
    for there in ('id="data-card"', "Reference data", "Your files", "Try it with the synthetic", 'id="run"', "Run analysis"):
        assert there in html, there
    assert "Private" in html and 'id="runs-root"' in html                               # "the folder named under Private at the top"
    assert not re.search(r"https?://", guide)                                           # nothing to fetch or follow


def test_it_opens_once_by_itself_remembers_that_and_never_lets_blocked_storage_break_the_page():
    html = _page()
    script = html[html.index("<script"):]
    for name in ("startSeen", "startMark"):
        body = _function(script, name)
        assert "try {" in body and "catch" in body and "localStorage" in body, name        # blocked storage (a private window) is survivable
    assert script.count("localStorage") == 2                                               # only those two functions touch it
    init = _function(script, "init")
    assert "if (!startSeen()) openStart();" in init and init.index("loadData();") < init.index("openStart()")
    wire = _function(script, "wire")
    for line in ('$("start-open").addEventListener("click", openStart)', '$("start-close").addEventListener("click", closeStart)',
                 '$("start-dialog").addEventListener("close", startMark)'):
        assert line in wire, line                                                           # Escape closes it too: the close event marks it seen
    assert "showModal" in _function(script, "openStart") and ".close()" in _function(script, "closeStart")
    for other in ("startSeen", "startMark", "openStart", "closeStart"):
        assert "api(" not in _function(script, other) and "fetch(" not in _function(script, other), other   # the guide calls nothing


def test_the_page_still_loads_nothing_from_elsewhere():
    html = _page()
    assert not re.search(r'(?:src|href)="https?://', html) and "unpkg" not in html and "@import" not in html
