# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pharmacist-facing pharmacogenomic cards (`report/pgx_cards.py`, D16): every decision, drug label and evidence tier the
engine holds is printed, nothing else is claimed, and a face never clips what it holds. A small fabricated result, and the engine's
own result on the committed synthetic genome."""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from core import artifact_emission as ae
from report import pgx_cards as P

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(autouse=True)
def _emission_state_is_not_left_behind():
    ae.reset()
    yield
    ae.reset()


TABLE = {"clopidogrel": {"cpic_level": "A"}, "citalopram": {"cpic_level": "A"}, "escitalopram": {"cpic_level": "A"},
         "omeprazole": {"cpic_level": "A"}, "lansoprazole": {"cpic_level": "B"}, "codeine": {"cpic_level": "A"},
         "warfarin": {"cpic_level": "A"}}


def _pgx(**over) -> dict:
    pgx = {
        "per_gene": {
            "CYP2C19": {"phenotype": "Intermediate Metabolizer (IM)", "activity_score": 1.0, "confidence": "moderate",
                        "indeterminate": False},
            "CYP2D6": {"phenotype": "Indeterminate", "activity_score": None, "confidence": "low", "indeterminate": True},
            "SLCO1B1": {"phenotype": "Normal Function", "activity_score": None, "confidence": "high", "indeterminate": False},
        },
        "actionable_findings": [
            {"gene": "CYP2C19", "phenotype": "Intermediate Metabolizer (IM)", "drug": "Clopidogrel (Plavix)",
             "recommendation": "AVOID standard dose. Use prasugrel or ticagrelor unless contraindicated.",
             "guideline": "CPIC Guideline for CYP2C19 (Lee 2022).", "coverage_caveat": "One of two defining variants typed."},
            {"gene": "CYP2C19", "phenotype": "Intermediate Metabolizer (IM)", "drug": "Citalopram, Escitalopram (SSRIs)",
             "recommendation": "Standard or modestly reduced dose; monitor.", "guideline": "CPIC Guideline for CYP2C19 (Lee 2022).",
             "coverage_caveat": ""},
            {"gene": "CYP2C19", "phenotype": "Intermediate Metabolizer (IM)", "drug": "Zzyzx (a made-up drug)",
             "recommendation": "Do something.", "guideline": "A guideline.", "coverage_caveat": ""},
        ],
        "database_findings": [
            {"drug": "clopidogrel", "genes": ["CYP2C19"], "recommendation": "CPIC guideline (CYP2C19 and Clopidogrel), CPIC level A. "
             "CYP2C19 Poor Metabolizer: Avoid clopidogrel. SECRET-PHENOTYPE-TEXT", "source": "CPIC (CC0)"},
            {"drug": "codeine", "genes": ["CYP2D6"], "recommendation": "CPIC guideline (CYP2D6 and Codeine), CPIC level A. "
             "CYP2D6 Poor Metabolizer: Avoid codeine use. SECRET-PHENOTYPE-TEXT", "source": "CPIC (CC0)"},
            {"drug": "warfarin", "genes": ["CYP2C9", "VKORC1"], "recommendation": "no level stated", "source": "CPIC (CC0)"},
        ],
    }
    pgx.update(over)
    return pgx


# ── the evidence tier ────────────────────────────────────────────────────────

def test_a_tier_comes_from_the_rows_own_text_then_from_the_table_by_every_drug_word_never_a_guess():
    assert P.tier_of("CPIC guideline (X), CPIC level B. more", "anything", TABLE) == "CPIC level B"
    assert P.tier_of("", "Clopidogrel (Plavix)", TABLE) == "CPIC level A"
    assert P.tier_of("", "Citalopram, Escitalopram (SSRIs)", TABLE) == "CPIC level A"
    assert P.tier_of("", "PPIs (omeprazole, lansoprazole)", TABLE) == "CPIC levels A and B"
    assert P.tier_of("", "Zzyzx (a made-up drug)", TABLE) == P.TIER_NOT_RECORDED
    assert P.tier_of("", "", TABLE) == P.TIER_NOT_RECORDED and P.tier_of("", "x", {}) == P.TIER_NOT_RECORDED


def test_label_tokens_are_the_words_of_the_label():
    assert P.label_tokens("PPIs (omeprazole, lansoprazole)") == ["ppis", "omeprazole", "lansoprazole"]


def test_the_cpic_table_loads_by_lower_case_drug_name():
    table = P.load_table()
    assert len(table) == 85 and table["clopidogrel"]["cpic_level"] in "ABCD"
    assert P.load_table(Path("/nonexistent/table.json")) == {}


# ── what goes on the cards ───────────────────────────────────────────────────

def test_a_gene_the_file_could_not_settle_is_not_read_well_and_never_a_normal_result():
    rows = {g.gene: g for g in P.gene_rows(_pgx())}
    assert rows["CYP2C19"].read and rows["CYP2C19"].activity == "1" and rows["CYP2C19"].confidence == "moderate"
    assert not rows["CYP2D6"].read and rows["CYP2D6"].phenotype == "not read well" and rows["CYP2D6"].activity == ""
    assert rows["SLCO1B1"].activity == ""


def test_the_engines_decisions_are_carried_verbatim_with_their_tier_and_the_database_matches_never_repeat_them():
    decisions, others = P.drug_rows(_pgx(), TABLE)
    assert [d.label for d in decisions] == ["Clopidogrel (Plavix)", "Citalopram, Escitalopram (SSRIs)", "Zzyzx (a made-up drug)"]
    d0 = decisions[0]
    assert (d0.recommendation, d0.guideline, d0.caveat, d0.result, d0.tier) == (
        P.DRUG_TEXT_POINTER, P.DRUG_TEXT_POINTER,
        "One of two defining variants typed.", "CYP2C19: Intermediate Metabolizer (IM)", "CPIC level A")
    assert decisions[2].tier == P.TIER_NOT_RECORDED
    assert [o.label for o in others] == ["codeine", "warfarin"], "clopidogrel has a decision row, so it is not listed twice"
    assert others[0].result == "CYP2D6: not read well" and others[0].tier == "CPIC level A"
    assert others[1].result == "CYP2C9: not in this result; VKORC1: not in this result" and others[1].tier == "CPIC level A"
    assert all(o.recommendation == "" for o in others), "a database row carries no recommendation text"


# ── the pharmacist list ──────────────────────────────────────────────────────

def test_every_decision_drug_and_tier_is_on_the_list_and_the_database_text_is_not():
    page = P.render_list(_pgx(), "2026-11-23", TABLE)
    for text in ("Clopidogrel (Plavix)", P.DRUG_TEXT_POINTER,
                 "Caveat: One of two defining variants typed.",
                 "Citalopram, Escitalopram (SSRIs)", "Zzyzx (a made-up drug)", "tier not recorded", "CPIC level A",
                 "codeine", "warfarin", "Drug-gene results and what published guidelines say (3)", "Other drugs the CPIC database links to a variant seen (2)"):
        assert text in page, text
    assert "SECRET-PHENOTYPE-TEXT" not in page and "Avoid codeine use" not in page
    assert "not read well: the file could not settle this gene; this is not a normal result" in page


def test_the_cards_carry_no_name_file_label_or_date_of_birth_and_the_name_line_is_blank():
    pgx = _pgx()
    pgx["file_label"] = "person-genome.txt"
    for page in (P.render_list(pgx, "", TABLE), P.render_wallet(pgx, "", TABLE)):
        assert "person-genome" not in page and re.search(r"[Nn]ame: _{6,}", page)
        assert "Screening result from a DNA file. Not a prescription." in page
        assert "A clinical test should confirm it before a medicine is changed." in page


def test_the_pages_load_nothing_from_the_web_and_escape_what_they_print():
    pgx = _pgx()
    pgx["actionable_findings"][0]["drug"] = "<script>alert(1)</script>"
    for page in (P.render_list(pgx, "", TABLE), P.render_wallet(pgx, "", TABLE)):
        assert "<script" not in page and "&lt;script&gt;" in page
        assert not re.search(r"https?://|src=|url\(|@import|<link|<img|<iframe", page, flags=re.I)


def test_an_empty_result_says_so_instead_of_printing_an_empty_table():
    page = P.render_list({"per_gene": {}, "actionable_findings": [], "database_findings": []}, "", TABLE)
    assert "No gene was read." in page and "No drug-gene result with a published guideline." in page and "<div>None.</div>" in page
    assert "No drug-gene result with a published guideline." in P.render_wallet({"per_gene": {}}, "", TABLE)


# ── the wallet card ──────────────────────────────────────────────────────────

def test_the_faces_are_the_size_of_a_credit_card_and_say_what_they_hold():
    page = P.render_wallet(_pgx(), "2026-11-23", TABLE)
    assert "width:85.6mm;height:54mm" in page and page.count('class="card"') == 2
    assert "CYP2C19" in page and "Intermediate Metabolizer (IM)" in page and "(activity 1)" in page
    assert "Not read well" in page and "CYP2D6" in page
    assert "<li>Clopidogrel (Plavix)</li>" in page and "<li>Citalopram, Escitalopram (SSRIs)</li>" in page
    assert "Made 2026-11-23." in page


def test_a_face_that_cannot_hold_everything_says_what_it_left_off_and_where_it_is():
    many = _pgx()
    many["per_gene"] = {f"GENE{i:02d}": {"phenotype": "Normal", "indeterminate": False} for i in range(11)}
    many["actionable_findings"] = [{"gene": "G", "phenotype": "p", "drug": f"Drug {i}", "recommendation": "r", "guideline": "g",
                                    "coverage_caveat": ""} for i in range(12)]
    page = P.render_wallet(many, "", TABLE)
    assert f"and {11 - P.WALLET_GENES} more" in page and "read genes: see the pharmacist list" in page
    assert f"and {12 - P.WALLET_DRUGS} more: see the pharmacist list" in page
    assert page.count("<li>Drug ") == P.WALLET_DRUGS
    fits = P.render_wallet(_pgx(), "", TABLE)
    assert "more" not in re.sub(r"<style.*?</style>", "", fits, flags=re.S).split("Ask the pharmacist")[1]


# ── writing ──────────────────────────────────────────────────────────────────

def test_both_files_go_through_the_emission_boundary_and_the_audit_finds_no_raw_write(tmp_path):
    P.write_cards(_pgx(), tmp_path / "out", date="2026-11-23")
    records = [r for r in ae.emission_records() if r.writer_id.startswith("report.pgx_cards")]
    assert {r.writer_id for r in records} == {"report.pgx_cards.wallet", "report.pgx_cards.list"}
    assert all(r.artifact_kind == "HTML_REPORT" and r.trust == "DECLARED_PRIVATE_ROOT" for r in records)
    assert (tmp_path / "out" / P.WALLET_NAME).exists() and (tmp_path / "out" / P.LIST_NAME).exists()
    assert [b for b in ae.discover_write_sites()["bypasses"] if b["file"] == "report/pgx_cards.py"] == []


def test_the_command_reads_a_result_file_and_reports_a_missing_file_and_a_refusal(tmp_path, capsys, monkeypatch):
    src = tmp_path / "pgx.json"
    src.write_text(json.dumps(_pgx()))
    assert P.main(["--pgx-json", str(src), "--out", str(tmp_path / "o"), "--date", "2026-11-23"]) == 0
    assert "wrote" in capsys.readouterr().out
    assert P.main(["--pgx-json", str(tmp_path / "nope.json"), "--out", str(tmp_path / "o2")]) == 2

    def refuse(*a, **k):
        raise ae.EmissionDenied(ae.DenialGround.EMPTY_DESTINATION, "no")
    monkeypatch.setattr(P, "emit_text", refuse)
    assert P.main(["--pgx-json", str(src), "--out", str(tmp_path / "o3")]) == 3
    assert "not written" in capsys.readouterr().out


# ── the engine's own result ──────────────────────────────────────────────────
# Which drug list the engine reads depends on the build mode in the environment (`GENOMELENS_BUILD`, default "commercial": CPIC's CC0 table; "research" or
# "personal": the ClinPGx-derived database too). Another test in the same run can leave the variable set, so each test below sets the mode it is about.

def _engine_result(monkeypatch, build: str) -> dict:
    from core.tier1 import parse_dna_file
    from pgx.core import analyze_pgx
    monkeypatch.setenv("GENOMELENS_BUILD", build)
    snps = parse_dna_file(str(ROOT / "data" / "test_genome.txt"))
    return analyze_pgx(snps[0] if isinstance(snps, tuple) else snps)


def test_on_the_engines_own_result_for_the_synthetic_genome_every_drug_and_tier_is_printed(monkeypatch):
    pgx = _engine_result(monkeypatch, "commercial")
    assert pgx["drug_database_source"] == "cpic_cc0"
    assert pgx["n_actionable_findings"] >= 1 and pgx["n_database_findings"] >= 1, "the synthetic genome must give the cards something to print"
    page, wallet = P.render_list(pgx), P.render_wallet(pgx)
    for a in pgx["actionable_findings"]:
        assert P._e(a["drug"]) in page and P._e(P.DRUG_TEXT_POINTER) in page
    for r in pgx["database_findings"]:
        assert any(w in page.lower() for w in P.label_tokens(r["drug"])), r["drug"]
    assert P.TIER_NOT_RECORDED not in page, "every row of CPIC's own table has a CPIC tier"
    assert "CPIC level A" in page
    decisions, others = P.drug_rows(pgx)
    assert len(decisions) == pgx["n_actionable_findings"]
    assert len(decisions) + len(others) <= pgx["n_actionable_findings"] + pgx["n_database_findings"], "a drug is listed once, however many rows name it"
    assert all(P._e(d.label) in wallet or f"and {len(decisions) - P.WALLET_DRUGS} more" in wallet for d in decisions)


def test_on_the_research_build_the_larger_database_is_printed_whole_and_a_missing_tier_is_said_not_guessed(monkeypatch):
    pgx = _engine_result(monkeypatch, "research")
    if pgx["drug_database_source"] != "clinpgx":
        pytest.skip("this checkout has no ClinPGx-derived drug database (a commercial or public export), so there is no larger list to print")
    assert pgx["n_database_findings"] > 35, "the research build reads more drugs than CPIC's own table does"
    page = P.render_list(pgx)
    decisions, others = P.drug_rows(pgx)
    assert len(decisions) == pgx["n_actionable_findings"]
    for a in pgx["actionable_findings"]:
        assert P._e(a["drug"]) in page and P._e(P.DRUG_TEXT_POINTER) in page
    missing = [r["drug"] for r in pgx["database_findings"] if not any(w in page.lower() for w in P.label_tokens(r["drug"]))]
    assert missing == [], f"drugs the engine matched that the page does not print: {missing}"
    assert P.TIER_NOT_RECORDED in page, "rows without a CPIC tier say so, and none is given a tier it does not have"


def test_drug_hide_01_each_result_prints_the_pointer_and_keeps_its_drug_result_and_tier():
    # DRUG-HIDE-01 (public release): the recommendation and citation of each drug-gene result print as the pointer to the guideline
    pgx = _pgx()
    page = P.render_list(pgx, "", TABLE)
    for a in pgx["actionable_findings"]:
        assert P._e(a["drug"]) in page and P._e(a["recommendation"]) not in page and P._e(a["guideline"]) not in page
    assert page.count(P._e(P.DRUG_TEXT_POINTER)) == 2 * len(pgx["actionable_findings"])
    decisions, _ = P.drug_rows(pgx, TABLE)
    assert [d.tier for d in decisions] == ["CPIC level A", "CPIC level A", P.TIER_NOT_RECORDED]
    assert [d.result for d in decisions] == ["CYP2C19: Intermediate Metabolizer (IM)"] * 3


def test_drug_hide_01_every_phenotype_line_of_every_drug_on_the_gene_cards_prints_the_pointer():
    # DRUG-HIDE-01 (public release): not only the line for the person's own phenotype. The card lists what each phenotype
    # (PM, IM, NM, UM) would mean for each drug; the program's wording of any of them, including the two lines reviewed against
    # CPIC (metoprolol IM, codeine and tramadol IM), is not printed. The drug, the phenotype code and the marked line stay.
    from core.tier1 import parse_dna_file
    from pgx.core import analyze_pgx
    from report.pages.pgx import build_pgx_html
    pgx = analyze_pgx(parse_dna_file(str(ROOT / "data" / "test_genome.txt")))
    page = build_pgx_html(pgx)
    lines = re.findall(r'<div class="pgx-rec-line ([^"]*)"><span class="pgx-rec-pheno">([^<]*)</span> <span class="pgx-rec-text">(.*?)</span>',
                       page, flags=re.S)
    assert len(lines) > 60                                           # every phenotype line of every drug on every gene card
    assert {text for _cls, _code, text in lines} == {P._e(P.DRUG_TEXT_POINTER)}
    assert {code for _cls, code, _text in lines} >= {"PM", "IM", "NM", "UM"}
    for gene in pgx["per_gene"].values():
        for rec in gene["drug_recs"]:
            assert P._e(rec["drug"]) in page                         # each drug is still named
    assert "Start at slightly reduced dose" not in page and "Consider alternatives" not in page
    assert any("pgx-rec-active" in cls or "pgx-rec-estimated" in cls for cls, _code, _text in lines)   # the person's own line stays marked


def test_drug_hide_01_a_medicine_category_variant_and_cross_reference_print_the_pointer():
    # the curated variant table: the "what to do" of a medicine category (and a cross-reference into one) is the guideline pointer
    pgx_row = {"category": "Drug Metabolism/Pharmacogenomics", "recommendation": "If prescribed clopidogrel, an alternative may be needed."}
    med_row = {"category": "Stimulant & Medication Response", "recommendation": "Critical for atomoxetine dosing."}
    xref_row = {"category": "Cardiovascular", "primary_category": "Drug Metabolism/Pharmacogenomics", "recommendation": "Statin note."}
    other = {"category": "Diet & Nutrition", "recommendation": "Eat more leafy greens."}
    assert P.variant_advice(pgx_row) == P.variant_advice(med_row) == P.variant_advice(xref_row) == P.DRUG_TEXT_POINTER
    assert P.variant_advice(other) == "Eat more leafy greens."
    assert P.variant_advice({"category": "Drug Metabolism/Pharmacogenomics"}) == "" and P.variant_advice(None) == ""
    assert P.cross_reference_advice({"category": "Drug Metabolism/Pharmacogenomics", "implication": "Affects clopidogrel."}) == P.DRUG_TEXT_POINTER
    assert P.cross_reference_advice({"category": "Cardiovascular", "implication": "Raises LDL."}) == "Raises LDL."
    rows = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))
    rows = rows if isinstance(rows, list) else (rows.get("variants") or rows.get("snps") or list(rows.values()))
    cats = {r.get("category") for r in rows if isinstance(r, dict) and r.get("recommendation")}
    assert cats >= P.DRUG_ADVICE_CATEGORIES            # both names are the curated table's own, so the rule bites


def test_drug_hide_01_every_cell_of_the_drug_gene_grid_points_to_the_guideline():
    # not only a "dosing may change" cell: a "no change listed" cell printed the program's own line for the phenotype
    from core.cyp2d6_cyrius import Cyp2d6Call
    from core.tier1 import parse_dna_file
    from pgx.core import analyze_pgx
    from report.pages.pgx import build_drug_gene_grid_html, drug_gene_cells
    pgx = analyze_pgx(parse_dna_file(str(ROOT / "data" / "test_genome.txt")), cyp2d6_read_call=Cyp2d6Call("called", "*1/*2", "PASS"))
    states = {state for _drug, cells in drug_gene_cells(pgx) for state, _code, rec in cells.values() if rec}
    assert "none" in states                             # the case that printed the program's line
    grid = build_drug_gene_grid_html(pgx)
    notes = re.findall(r"<li><strong>.*?</strong> \(([^)]*)\): (.*?)</li>", grid)
    assert notes and {text for _label, text in notes} == {P._e(P.DRUG_TEXT_POINTER)}
    assert "Standard dosing" not in grid
