# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A4 (2026-11-22; review Q7): one CHEERS 2022 checklist, read from the payload, and a reference-case alignment table.

Three checklists disagreed with each other and with the pages beside them: the engine's free-text list said "no
subgroup analysis" beside a rendered subgroup block and answered the project's funding and conflicts items; the static map
typed its statuses by hand. Now one module answers the 28 items, numbered and named as CHEERS 2022 prints them, from the
payload; an item is "addressed" only when the fields it reads exist; the project's five items await him.

SYNTHETIC INPUTS AND THE PUBLIC PRESENTATION FIXTURES ONLY.
"""
from __future__ import annotations

import copy
import gzip
import json
import re
from pathlib import Path

from report import economic_cheers as CH
from report import economic_editions as ed
from report import economic_report as er
from report.public_export import payload_from_json

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"

#: CHEERS 2022, table 1 (Husereau et al., 2022), as published, in American spelling.
PUBLISHED = (
    "Title", "Abstract", "Background and objectives", "Health economic analysis plan", "Study population",
    "Setting and location", "Comparators", "Perspective", "Time horizon", "Discount rate", "Selection of outcomes",
    "Measurement of outcomes", "Valuation of outcomes", "Measurement and valuation of resources and costs",
    "Currency, price date, and conversion", "Rationale and description of model", "Analytics and assumptions",
    "Characterizing heterogeneity", "Characterizing distributional effects", "Characterizing uncertainty",
    "Approach to engagement with patients and others affected by the study", "Study parameters",
    "Summary of main results", "Effect of uncertainty",
    "Effect of engagement with patients and others affected by the study",
    "Study findings, limitations, generalizability, and current knowledge", "Source of funding", "Conflicts of interest",
)


def _fixture(name: str):
    with gzip.open(FX / f"{name}.json.gz") as f:
        return payload_from_json(json.load(f))


def _full(name: str = "hu4AE0F2"):
    """A fixture with the run-level fields a real payload carries (the presentation fixtures were stripped of them)."""
    p = copy.deepcopy(_fixture(name))
    p.metadata.analysis_horizon_years = 10.0
    p.metadata.discount_rate = 0.03
    p.metadata.willingness_to_pay = 118_891.36
    p.metadata.currency = "USD"
    p.modeled_total["price_year"] = 2026
    return p


# ── the 28 items ─────────────────────────────────────────────────────────
def test_the_28_items_are_numbered_and_named_as_published():
    assert [n for n, _, _ in CH.ITEMS] == list(range(1, 29))
    assert tuple(i for _, _, i in CH.ITEMS) == PUBLISHED


def test_one_answer_per_item_with_a_known_status():
    rows = CH.checklist(_full())
    assert [r["n"] for r in rows] == list(range(1, 29))
    assert {r["status"] for r in rows} <= set(CH.STATUSES)
    assert all(r["answer"].strip() for r in rows)


def test_the_owners_five_items_carry_the_author_statements_on_every_payload():
    """Decided by the coordinator on the project's delegation (2026-11-23); the author may revise them."""
    for p in (_full(), _fixture("huFE0257")):
        rows = {r["n"]: r for r in CH.checklist(p)}
        for n in (4, 21, 25, 27, 28):
            assert rows[n]["reads"] == "author statement", n
            assert rows[n]["answer"] == CH.OWNER_STATEMENTS[n][0], n
        assert {n: rows[n]["status"] for n in (4, 21, 25, 27, 28)} == {
            4: CH.ADDRESSED, 21: CH.ADDRESSED, 25: CH.NOT_APPLICABLE, 27: CH.ADDRESSED, 28: CH.ADDRESSED}
    # the engine's old typed answers survive nowhere, and no answer prints a repository path
    html = CH.checklist_html(_full())
    assert "Unfunded personal research project" not in html and "disclosable interest" not in html
    assert "docs/" not in html and ".md" not in html


def test_addressed_only_when_the_field_it_reads_exists():
    """The stripped fixture has no horizon, rate or threshold: those items cannot say addressed."""
    stripped = {r["n"]: r for r in CH.checklist(_fixture("hu4AE0F2"))}
    full = {r["n"]: r for r in CH.checklist(_full())}
    for n in (9, 10, 11, 15):
        assert stripped[n]["status"] != CH.ADDRESSED, (n, stripped[n])
        assert "not stated in this payload" in stripped[n]["answer"], n
        assert full[n]["status"] == CH.ADDRESSED, (n, full[n])
    assert "10 years" in full[9]["answer"] and "3% a year" in full[10]["answer"]
    assert "$118,891 per QALY" in full[11]["answer"] and "2026 prices" in full[15]["answer"]


def test_each_answer_names_the_fields_it_read():
    for r in CH.checklist(_full()):
        if r["n"] in CH.OWNER_ITEMS or r["n"] in (19, 26):
            continue
        assert r["reads"], r["n"]


def test_heterogeneity_agrees_with_what_the_payload_carries():
    """The engine's list required "no subgroup analysis" beside a rendered subgroup block. The answer now follows the payload."""
    p = _full()
    p.modeled_total["sex_branches"] = {}
    none = {r["n"]: r for r in CH.checklist(p)}[18]
    assert none["status"] == CH.NOT_REPORTED and "not carried in the payload" in none["answer"]
    p.modeled_total["sex_branches"] = {"SEX_KNOWN_FEMALE": {}, "SEX_KNOWN_MALE": {}}
    two = {r["n"]: r for r in CH.checklist(p)}[18]
    assert two["status"] == CH.PARTLY and "2 sex branches" in two["answer"]


def test_distributional_effects_are_not_called_an_equity_analysis():
    row = {r["n"]: r for r in CH.checklist(_full())}[19]
    assert row["status"] == CH.NOT_REPORTED
    assert "it is not an equity analysis" in row["answer"]


def test_counts_follow_the_payload_and_cover_all_28():
    c_full, c_strip = CH.counts(_full()), CH.counts(_fixture("hu4AE0F2"))
    assert sum(c_full.values()) == sum(c_strip.values()) == 28
    assert c_full[CH.AWAITING] == c_strip[CH.AWAITING] == 0
    assert c_full[CH.NOT_APPLICABLE] == c_strip[CH.NOT_APPLICABLE] == 1
    assert c_full[CH.ADDRESSED] > c_strip[CH.ADDRESSED]


# ── the alignment table ──────────────────────────────────────────────────
def test_the_alignment_table_has_its_columns_and_reads_genomelens_from_the_payload():
    rows = CH.alignment(_full())
    assert {"element", "icer", "nice", "second_panel", "genomelens", "deviation"} <= set(rows[0])
    by = {r["element"]: r for r in rows}
    assert by["Discount rate"]["genomelens"] == "3% a year"
    assert by["Time horizon"]["genomelens"].startswith("10 years")
    assert by["Threshold"]["genomelens"].startswith("$118,891 per QALY")
    stripped = {r["element"]: r for r in CH.alignment(_fixture("hu4AE0F2"))}
    assert stripped["Discount rate"]["genomelens"] == "Not stated in this payload"


def test_every_external_cell_is_traced_or_says_not_checked():
    for r in CH.alignment(_full()):
        for k in ("icer", "nice", "second_panel"):
            assert r[k].strip(), (r["element"], k)
    html = CH.alignment_html(_full())
    for s in CH.ALIGNMENT_SOURCES:
        assert s.split(":")[0] in html
    assert "not checked" in html


# ── the surfaces ─────────────────────────────────────────────────────────
def test_the_dossier_prints_the_one_checklist_and_the_alignment_table():
    h = ed.render_heor_dossier(_full(), "hu4AE0F2")
    assert h
    assert "What this report does (read from its payload)" in h
    assert "Reference-case alignment" in h
    assert "Where these documents address it" not in h          # the static map is gone


def test_the_six_page_report_counts_from_the_payload():
    p = _full()
    c = CH.counts(p)
    sentence = CH.counts_sentence(p)
    assert (f"this report addresses {c[CH.ADDRESSED]}, addresses {c[CH.PARTLY]} in part, does not report "
            f"{c[CH.NOT_REPORTED]}, and finds {c[CH.NOT_APPLICABLE]} not applicable.") in sentence
    assert "await the owner" not in sentence
    h = er.render_economic_report(p, "hu4AE0F2")
    assert sentence in re.sub(r"\s+", " ", h)


def test_the_engine_checklist_and_the_static_map_are_gone():
    from econ.methods import engine as ee
    from report import economic_views as V
    assert not hasattr(ee, "cheers_checklist")
    assert not hasattr(V, "CHEERS") and not hasattr(V, "cheers_counts")


def test_the_pooled_section_points_to_the_one_checklist():
    from report.pages.economics.pooled import _cheers_html
    out = _cheers_html({"available": True})
    assert "HEOR technical dossier" in out and "<table" not in out
