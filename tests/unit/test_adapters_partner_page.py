# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`partner_summary.html` for a person's run (Phase 9, batch B5): `report/partner_report.py` in the run's wording.

Owner, Phase 9: the partner summary is a second source of truth, so it is labeled plainly as a separate model surface; it keeps the
"INTERNAL RENDER" banner, never takes the synthetic-demonstration mode, has a name and title no reader could confuse with
`economic_genomics_summary.html`, and is worded for one person's run, not a cohort. Pinned here, on synthetic summaries built by the
partner adapter: the label, the banner, the refusal of the demonstration mode, the title, third-person wording, a beneficiary on
every dollar card, no bare $0, every printed dollar figure traced to the summary, the worked example said to be the model's, the
run's export in counts and states, a clean disclosure scan, two A4 pages, and the demonstration render left as it was.

Synthetic inputs only.
"""
from __future__ import annotations

import re

import pytest

from econ.adapters import partner
from econ.adapters.facts import facts_from_run
from report import partner_report as pr


def _call(code, label, typed=2, total=2):
    return {"phenotype_code": code, "phenotype": label, "callable_variants": typed, "total_variants": total}


_RUNS = {
    "cyp2c19_im": {"CYP2C19": _call("IM", "Intermediate Metabolizer (IM)")},
    "cyp2c19_nm": {"CYP2C19": _call("NM", "Normal Metabolizer (NM)")},
    "thiopurine": {"TPMT": _call("PM", "Poor Metabolizer (PM)"), "NUDT15": _call("NM", "Normal Metabolizer (NM)")},
    "nothing": {},
}


def _summary(name):
    per_gene = _RUNS[name]
    genes = set(per_gene) | ({"HFE", "CFTR"} if name == "thiopurine" else set())
    f = facts_from_run(build="grch37", input_type="chip", pgx_per_gene=per_gene, sex="female", available_genes=genes)
    return partner.build(f).summary


@pytest.fixture(scope="module", params=sorted(_RUNS))
def run(request):
    s = _summary(request.param)
    return request.param, s, pr.render_partner_report(s, mode=pr.INTERNAL)


def _text(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html.split("</style>")[-1]))


def test_the_page_is_labeled_a_separate_model_surface_and_keeps_the_internal_banner(run):
    _, s, html = run
    assert pr.is_person_run(s)
    assert "INTERNAL RENDER" in html and "SYNTHETIC DEMONSTRATION" not in html
    assert "A separate model surface." in html and "second source of truth" in html
    assert "not this run's modeled values" in _text(html).replace("&#x27;", "'").replace("&#39;", "'")


def test_the_synthetic_demonstration_mode_is_refused_for_a_persons_run(run):
    _, s, _ = run
    with pytest.raises(ValueError, match="never rendered in the synthetic"):
        pr.render_partner_report(s, mode=pr.SHAREABLE_SYNTHETIC_PARTNER_DEMO)


def test_the_title_cannot_be_confused_with_the_genomics_partner_summary(run):
    _, _, html = run
    (title,) = re.findall(r"<title>(.*?)</title>", html)
    assert title == pr.RUN_TITLE
    assert "genomics partner summary" not in title.lower() and "summary" not in title.lower()
    assert "separate model surface" in title and "internal" in title


def test_the_wording_is_one_runs_in_the_third_person(run):
    _, _, html = run
    text = _text(html)
    assert not re.findall(r"\b(your|yours|you)\b", text, re.I)
    assert not re.findall(r"\bcohort\b", text, re.I)
    assert "this run" in text and "Economic intelligence for genome sequencing" not in text
    assert "overstating its product" not in text and "What a partner should take from this" not in text


def test_every_dollar_card_names_who_receives_it(run):
    _, s, html = run
    for k in ("conditional_payoff", "expected_individual", "expected_payer"):
        assert pr._e(s.metric(k).beneficiary_label) in html, k


def test_no_dollar_figure_is_a_bare_zero(run):
    name, s, html = run
    zeros = s.provenance["zero_words"]
    cells = re.findall(r'<div class="p-m [^"]+">.*?</div>', html)
    assert len(cells) == 3
    for cell in cells:
        v = re.search(r'<span class="v">(.*?)</span>', cell).group(1)
        assert v != "$0" or "A modeled zero." in cell, cell
    if name == "nothing":
        assert all(zeros[k]["kind"] == partner.NONE for k in ("conditional_payoff", "expected_individual", "expected_payer"))
        assert [re.search(r'<span class="v">(.*?)</span>', c).group(1) for c in cells] == ["None", "None", "None"]
        assert "For scale," not in html                       # no management figure to scale against
    assert "on this run: a modeled zero. Nothing has triggered yet." in _text(html)


def test_every_dollar_figure_printed_is_one_the_summary_holds(run):
    _, s, html = run
    held = [m.value for m in s.metrics.values() if m.is_money]
    held += [m["value"] for m in s.mechanisms if m["value"] is not None]
    held += [x for r in s.refusals for x in (r["withheld_payoff"], r["booked_expected_value"]) if x is not None]
    if s.flagship:
        held += [s.flagship["conditional_payoff"], s.flagship["expected_value"]]
    allowed = {f"{float(v):,.0f}" for v in held} | {f"{float(v):,.2f}" for v in held}
    shown = set(re.findall(r"\$(\d{1,3}(?:,\d{3})*(?:\.\d{2})?)", _text(html)))
    assert shown and shown <= allowed, sorted(shown - allowed)


def test_the_worked_example_is_said_to_be_the_models_and_whether_this_run_has_it(run):
    name, s, html = run
    text = _text(html).replace("&#x27;", "'").replace("&#39;", "'")
    assert "The partner model's worked example" in text and "Every run shows this example" in text
    if name == "cyp2c19_im":
        assert "This run's own call puts the decision in play." in text
    else:
        assert "It is not a finding of this genome" in text


def test_the_runs_export_appears_in_counts_and_states(run):
    name, s, html = run
    text = _text(html)
    r = s.provenance["run"]
    assert f"Analysis {r['status']}" in text and f"Genome build {r['genome_build']}" in text
    if name == "thiopurine":
        assert "1 decision(s) from 1 pharmacogenomic finding(s): 1 conditional on a trigger." in text
    if name == "nothing":
        assert "0 decision(s) from 0 pharmacogenomic finding(s)." in text and "no pharmacogenomic result" in text


def test_the_lede_counts_a_mechanism_with_an_expected_value_as_resolved():
    text = _text(pr.render_partner_report(_summary("cyp2c19_im"), mode=pr.INTERNAL))
    assert "Of the 7 economic mechanisms the partner model evaluates, 2 resolved to a defensible number for this run" in text


def test_the_scope_and_price_year_are_printed(run):
    _, s, html = run
    text = _text(html).replace("&#x27;", "'").replace("&#39;", "'")
    assert s.provenance["scope"] in text and "Every figure is in 2026 US dollars." in text


def test_the_page_passes_the_disclosure_scan_and_carries_no_identifier(run):
    from tools.audit import partner_disclosure_scan as scan
    _, _, html = run
    found = scan.scan(html)
    assert not found, "\n".join(str(f) for f in found)
    assert not re.search(r"\brs\d{3,}\b", html) and "test_genome" not in html and partner.STUDY_ID not in html


def test_the_page_is_two_sheets(run):
    _, _, html = run
    assert html.count('class="sheet"') == pr.PARTNER_PAGES


@pytest.mark.parametrize("name", ["thiopurine", "nothing"])
def test_the_rendered_pdf_is_exactly_two_a4_pages(name, tmp_path):
    from core.pdf_export import chrome_binary, html_to_pdf_chrome
    if not chrome_binary():
        pytest.skip("no Chromium-based browser available to paginate")
    src, out = tmp_path / "partner.html", tmp_path / "partner.pdf"
    src.write_text(pr.render_partner_report(_summary(name), mode=pr.INTERNAL))
    msg = html_to_pdf_chrome(src, out)
    assert out.exists(), msg
    pages = len(re.findall(rb"/Type\s*/Page[^s]", out.read_bytes()))
    assert pages == pr.PARTNER_PAGES, f"the run's partner page paginated to {pages} A4 pages"


def test_the_demonstration_render_is_untouched_by_the_run_mode():
    from econ.audit.report_payload import build_payload
    from econ.partner.partner_summary import build_partner_summary
    s = build_partner_summary(build_payload())
    assert not pr.is_person_run(s)
    html = pr.render_partner_report(s, mode=pr.SHAREABLE_SYNTHETIC_PARTNER_DEMO)
    assert "<title>GenomeLens &mdash; Economic intelligence for genome sequencing</title>" in html
    assert "A separate model surface" not in html and ".p-surface" not in html
