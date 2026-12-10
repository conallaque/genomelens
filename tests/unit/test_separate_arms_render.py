# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The separately-reported arms must reach the report, not just the log.

Both arms were computed and logged for several runs before they were rendered.
The figures were real and correct and effectively invisible: `$58,097` existed
only in a terminal line, and `grep -c '58,097' report.html` returned 0. A
number that is not in the report is not an output.

$58,097 is gone now -- it netted the benefit of averting an affected birth
against the cost of the partner screening panel alone, so it was never a net
figure. What replaced it in the payload is a `gross_benefit` and a
`breakeven_avert_cost`, and the leak tests below track those instead. The
breakeven especially: it is a cost ceiling, and a renderer that printed it
where the old figure went would state the opposite of what it means.
"""

from __future__ import annotations

import inspect

import pytest

from econ.reproductive_value import value_carrier_findings
from econ.test_substitution import substitution_value
from report.renderers import build_html_report, build_separate_arms_html
from tools.dev.pipeline_source import run_source


def _arms():
    return (value_carrier_findings(["CFTR", "MEFV"], ancestry="European"),
            substitution_value(input_type="wgs", has_reads=False))


def test_the_section_renders_with_its_figure():
    r, t = _arms()
    html = build_separate_arms_html(r, t)
    assert 'id="separate-arms"' in html
    # The legacy figure may appear, but only inside its superseded label --
    # never as the headline. See test_the_legacy_figure_is_labelled_superseded.
    assert "Reproductive value of carrier status" in html
    assert "Reproductive value of carrier status" in html
    assert "Replacement cost of the sequencing" in html


def test_the_page_states_why_it_is_not_added_to_the_headline():
    """A reader must not have to infer that these are separate ledgers."""
    r, t = _arms()
    html = build_separate_arms_html(r, t)
    assert "Not added to the net benefit above" in html
    assert "prospective child" in html
    # Replacement cost is a market price, not a health gain.
    assert "not an entitlement" in html


def test_sources_travel_with_the_figure():
    r, t = _arms()
    html = build_separate_arms_html(r, t)
    for pmid in ("36789890", "40240435", "37637488"):
        assert pmid in html, pmid
    assert "Fee Schedule" in html


def test_the_renderer_accepts_both_arms_as_parameters():
    """The wiring, not just the builder. A section function nothing calls is
    the same failure as no section function."""
    sig = inspect.signature(build_html_report).parameters
    assert "reproductive_econ" in sig
    assert "substitution_econ" in sig


def test_the_pipeline_passes_them_through():
    import pathlib
    src = run_source()
    assert "reproductive_econ=reproductive_econ" in src
    assert "substitution_econ=substitution_econ" in src
    # And persists them, flagged non-additive on the face of the record.
    assert "separately_reported_arms" in src
    assert "additive_to_reference_case" in src


def test_absent_arms_render_nothing_at_all():
    """No stray heading on a chip run or a genome with no carrier findings."""
    assert build_separate_arms_html(None, None) == ""
    assert build_separate_arms_html({}, {}) == ""
    chip = substitution_value(input_type="chip")
    assert "Replacement cost" not in build_separate_arms_html(None, chip)


def test_unpriced_carrier_genes_are_named_not_hidden():
    r, t = _arms()
    html = build_separate_arms_html(r, t)
    if r.get("unpriced"):
        assert "no dollar" in html
        for u in r["unpriced"]:
            assert u["gene"] in html


# ── the canonical display object is the only source the renderer reads ───────
def _arms_with_display():
    """Mirrors exactly what `pipeline` attaches, including the display object."""
    from econ.reproductive_canonical import CANONICAL_RECORDS
    from econ.reproductive_canonical import scenarios as _cscen
    r, t = _arms()
    sc = {g: _cscen(rec) for g, rec in CANONICAL_RECORDS.items()}
    lo = round(sum(v["_range"]["low"] for v in sc.values()), 2)
    hi = round(sum(v["_range"]["high"] for v in sc.values()), 2)
    r["canonical_scenarios"] = sc
    r["scenario_range"] = {"low": lo, "high": hi, "reference_case": None,
                           "genes": sorted(sc)}
    r["total_nmb_status"] = "superseded"
    r["display"] = {
        "mode": "scenario_range", "low": lo, "high": hi,
        "reference_case": None, "reference_case_status": "not_defensible",
        "upper_basis": "current-treatment/list-price",
        "qaly_evidence_tier": "exploratory",
        "by_gene": {g: {"low": v["_range"]["low"], "high": v["_range"]["high"]}
                    for g, v in sc.items()},
        "show_legacy_value": False,
    }
    return r, t


def test_public_html_shows_the_scenario_range_as_the_headline():
    r, t = _arms_with_display()
    html = build_separate_arms_html(r, t)
    lo = f"${r['display']['low']:,.0f}"
    hi = f"${r['display']['high']:,.0f}"
    assert lo in html and hi in html
    i = html.index('class="arm-figure"')
    head = html[i:i + 200]
    assert lo in head and hi in head, "the range is not the headline"


def test_public_html_states_no_reference_case_and_the_upper_basis():
    r, t = _arms_with_display()
    html = build_separate_arms_html(r, t)
    assert "No single reference case is currently defensible" in html
    assert "current-treatment/list-price" in html
    assert "published cost-of-illness" in html


def test_public_html_marks_health_components_as_not_tier_1():
    r, t = _arms_with_display()
    html = build_separate_arms_html(r, t)
    assert "not Tier 1 evidence" in html
    assert "exploratory" in html
    assert "not" in html and "authoritative" in html


def _banned_figures(r) -> list[str]:
    """Every dollar figure in the payload that must never be the headline.

    WAS just the legacy `total_nmb` ($58,097). That field is None now -- the
    cost of averting an affected birth is unsourced -- so the string it used
    to produce cannot leak. The concern did not go away with it: the payload
    still carries a `gross_benefit` and a `breakeven_avert_cost`, and both
    are MORE dangerous than the figure they replaced.

    `gross_benefit` is a benefit with no cost netted against it.
    `breakeven_avert_cost` is a COST CEILING -- printed as a value it states
    the opposite of what it means. Neither may reach a public report through
    the renderer reaching past `display`.
    """
    out = []
    for v in (r.get("total_nmb"), r.get("gross_benefit")):
        if v:
            out.append(f"${float(v):,.0f}")
    for v in (r.get("breakeven_avert_cost") or {}).values():
        if v:
            out.append(f"${float(v):,.0f}")
    for f in r.get("findings", []):
        for k in ("nmb", "gross_benefit", "breakeven_avert_cost"):
            if f.get(k):
                out.append(f"${float(f[k]):,.0f}")
    return out


def test_no_uncomponentized_figure_is_absent_from_the_public_report():
    """REQUIREMENT: none of the payload's own dollar figures may appear in a
    normal rendered report. They stay in the payload for provenance."""
    r, t = _arms_with_display()
    html = build_separate_arms_html(r, t)
    banned = _banned_figures(r)
    assert banned, "vacuous: the payload carries no figure to leak"
    for b in banned:
        assert b not in html, f"{b} leaked into the public report"


def test_the_renderer_reads_only_the_display_object():
    """Architecture rule. Strip `display` and the renderer must refuse to
    show a value rather than deriving one from legacy fields."""
    r, t = _arms_with_display()
    banned = _banned_figures(r)
    r.pop("display")
    html = build_separate_arms_html(r, t)
    for b in banned:
        assert b not in html, f"the renderer reached past `display` for {b}"
    assert "not yet componentized" in html
    # And it must not have reached into scenario_range either.
    assert f"${r['scenario_range']['low']:,.0f}" not in html


def test_the_per_gene_table_reads_display_by_gene():
    r, t = _arms_with_display()
    html = build_separate_arms_html(r, t)
    i = html.index("<tbody>")
    body = html[i:html.index("</tbody>", i)]
    g = r["display"]["by_gene"]["CFTR"]
    assert f"${float(g['low']):,.0f}" in body
    assert "Net benefit" not in html
    assert "Scenario range" in html


def test_payload_keeps_the_legacy_path_marked_superseded():
    """It may remain for provenance, but only labeled.

    The legacy single figure is a number now (since 2026-11-24 the averting price is a sourced upper bound, so it is a lower bound). It is still superseded by the scenario range, and the
    payload has to say so and not show it: a status of "superseded" with `show_legacy_value` True would put a single figure on the page beside the range that replaces it.
    """
    r, _ = _arms_with_display()
    assert r["total_nmb"] is not None and r["why_no_total"] == ""
    assert r["total_nmb_status"] == "superseded"
    assert r["display"]["show_legacy_value"] is False
    assert r["additive_to_individual_nmb"] is False
    assert r["display"]["reference_case"] is None
    # The benefit half survives and is labeled as a half.
    assert r["gross_benefit"] > 0


# ── not-assessable mode, and the replacement arm's independence ───────────────
def _arms_not_assessable():
    """What the pipeline attaches when pricing is refused for a modifier."""
    from econ.reproductive_value import value_carrier_findings
    from econ.test_substitution import substitution_value
    r = value_carrier_findings(["CFTR"], ancestry="European",
                               carrier_rsids=["rs78655421"])
    r["display"] = {"mode": "not_assessable", "blocked_genes": ["CFTR"],
                    "reference_case": None,
                    "reference_case_status": "not_assessable",
                    "show_legacy_value": False}
    r["total_nmb_status"] = "not_assessable"
    return r, substitution_value(input_type="wgs", has_reads=False)


def test_a_blocked_finding_renders_not_assessable_with_no_figure():
    r, t = _arms_not_assessable()
    html = build_separate_arms_html(r, t)
    assert "Not assessable" in html
    assert "No reproductive value is assessable" in html
    assert "modifier haplotype" in html and "cis phase" in html
    assert "haplotyping" in html or "reflex testing" in html


def test_the_invalidated_figures_cannot_render_for_this_genome():
    """$58,097 and $2,464–$60,948 were attached to the wrong variant."""
    r, t = _arms_not_assessable()
    html = build_separate_arms_html(r, t)
    for banned in ("58,097", "2,464", "60,948", "0.975", "12.74"):
        assert banned not in html, f"{banned} rendered for a blocked finding"


def test_the_replacement_cost_arm_is_unaffected_by_the_cftr_block():
    """Phase 7 separation: only the CFTR reproductive valuation is
    invalidated. Replacement cost is a fee-schedule figure with no CFTR
    dependency at all."""
    r, t = _arms_not_assessable()
    html = build_separate_arms_html(r, t)
    assert f"${t['total_usd']:,.0f}" in html
    assert "Replacement cost of the sequencing" in html
    assert t["total_usd"] == 990.60          # unchanged, 5 callset-only assays
    with_reads = build_separate_arms_html(
        r, __import__("econ.test_substitution", fromlist=["x"])
        .substitution_value(input_type="wgs", has_reads=True, performed={"81379"}))
    # 2026-10-01: was 1,776/1,777, which included the $450.91 CYP2D6 full-gene
    # (CPT 81226) replacement value. This engine has no CYP2D6 copy-number
    # caller, so it does not perform that assay and no longer claims it:
    # 990.60 callset-only + 335.38 HLA class I = 1,325.98, and since 2026-10-20 the HLA
    # assay counts only when the run typed HLA from the reads (performed={"81379"}).
    assert "1,326" in with_reads
    assert "450.91" not in with_reads and "1,776" not in with_reads


# ── what drives the spread (2026-11-23): read from the records in the range, never assumed ──────────────────────────

def _one_gene_display(gene: str):
    """The display the stage builds (`pipeline.stages.separate_arms._scenario_display`, lane B's B3) for a range of one gene,
    from its real canonical record."""
    from econ.reproductive_canonical import CANONICAL_RECORDS
    from econ.reproductive_canonical import scenarios as _cscen
    from pipeline.stages.separate_arms import _scenario_display
    sc = {gene: _cscen(CANONICAL_RECORDS[gene])}
    r, t = _arms()
    r["display"] = _scenario_display(sc, sc[gene]["_range"]["low"], sc[gene]["_range"]["high"], CANONICAL_RECORDS)
    return r, t


@pytest.mark.parametrize("gene", ["HBB", "PAH", "SERPINA1"])
def test_a_range_with_no_list_price_never_blames_a_therapy_price(gene):
    r, t = _one_gene_display(gene)
    html = build_separate_arms_html(r, t)
    assert r["display"]["upper_basis"] != "current-treatment/list-price"          # anti-vacuity: no list price here
    assert "Treatment-era therapy cost" not in html and "No list price is in this range." in html


@pytest.mark.parametrize("gene", ["CFTR", "SMN1"])
def test_a_list_priced_range_keeps_its_sentence(gene):
    r, t = _one_gene_display(gene)
    html = build_separate_arms_html(r, t)
    assert r["display"]["upper_basis"] == "current-treatment/list-price"
    assert "Treatment-era therapy cost drives most of the spread." in html and "No list price" not in html


def test_a_gene_whose_range_spans_its_penetrance_says_so():
    r, t = _one_gene_display("SERPINA1")
    ranges = r["display"].get("penetrance_ranges") or {}
    assert "SERPINA1" in ranges                                                    # anti-vacuity: B3 gave it a range
    lo, hi = ranges["SERPINA1"]
    html = build_separate_arms_html(r, t)
    assert f"SERPINA1: the range also spans its registered penetrance, {lo:.2f} to {hi:.2f}" in html

