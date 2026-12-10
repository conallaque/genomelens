# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A CPIC level belongs to a gene and a drug together (E-428, found by review round R8, S3).

THE DEFECT. `report/pgx_cards.py::tier_of` looked a level up by DRUG in `data/cpic_cc0/drug_table.json`, which holds one level per drug, and printed it for every gene a row listed: the pharmacist list said "sertraline (CYP2B6,
CYP2C19) CPIC level A", where CPIC's `pair_view` gives CYP2C19 with sertraline at A and CYP2B6 at B. THE FIX. `data/cpic_cc0/pair_levels.json` holds every pair (574, CPIC's own database, CC0, built by
`scripts/build_cpic_pair_levels.py`), and a card reads the level of each gene it lists with each drug of its label, printing per gene where they differ. A column named `cpic_level` is CPIC's: the two data files whose
column was another body's level (22 rows, read by nothing) now call it `guideline_level`.
"""
from __future__ import annotations

import csv
import importlib.util
import json
import re
from pathlib import Path

import pytest

from report import pgx_cards as C

ROOT = Path(__file__).resolve().parents[2]
PAIRS_FILE = ROOT / "data" / "cpic_cc0" / "pair_levels.json"
ORDER = {"A": 0, "A/B": 1, "B": 2, "B/C": 3, "C": 4, "C/D": 5, "D": 6}


@pytest.fixture(scope="module")
def pairs():
    return C.load_pairs()


def test_the_pair_table_is_cpics_whole_pair_view_and_names_where_it_came_from():
    doc = json.loads(PAIRS_FILE.read_text(encoding="utf-8"))
    assert doc["n_pairs"] == len(doc["pairs"]) == 574 and doc["license"].startswith("CC0 1.0 Universal")
    assert doc["source"].startswith("https://api.cpicpgx.org/v1/pair_view") and len(doc["raw_sha256"]["pair_view_all.json"]) == 64 and "accessed 2026-11-28" in doc["attribution"]
    levels = {p["cpic_level"] for p in doc["pairs"]}
    assert levels <= {"A", "A/B", "B", "B/C", "C", "C/D", "D", "Retired"} and len({(p["gene"], p["drug"]) for p in doc["pairs"]}) == 574


def test_the_pair_table_holds_every_level_a_pair_the_economics_reads_at_level_a():
    level_a = json.loads((ROOT / "data" / "cpic_cc0" / "level_a_pairs.json").read_text(encoding="utf-8"))["pairs"]
    table = {(p["gene"], p["drug"]): p["cpic_level"] for p in json.loads(PAIRS_FILE.read_text(encoding="utf-8"))["pairs"]}
    assert len(level_a) == 96 and all(table.get((p["gene"], p["drug"])) == "A" for p in level_a)
    assert sum(1 for v in table.values() if v == "A") == 96, "and no other pair is at level A"


def test_sertraline_is_a_with_cyp2c19_and_b_with_cyp2b6(pairs):
    assert pairs[("CYP2C19", "sertraline")] == "A" and pairs[("CYP2B6", "sertraline")] == "B"
    assert not any(v == "Retired" for v in pairs.values()), "a retired pair has no level"


def test_a_row_for_sertraline_with_both_genes_prints_each_genes_level(pairs):
    assert C.tier_of("", "sertraline", {}, ["CYP2B6", "CYP2C19"], pairs) == "CPIC levels: CYP2B6 B, CYP2C19 A"
    assert C.tier_of("", "sertraline", {}, ["CYP2C19"], pairs) == "CPIC level A"
    assert C.tier_of("", "sertraline", {}, ["CYP2B6"], pairs) == "CPIC level B"


def test_genes_at_one_level_print_one_level_and_a_gene_with_no_pair_has_no_level(pairs):
    both_a = [g for (g, d), lv in pairs.items() if d == "simvastatin" and lv == "A"]
    assert len(both_a) >= 1 and C.tier_of("", "simvastatin", {}, both_a, pairs) == "CPIC level A"
    assert C.tier_of("", "sertraline", {"sertraline": {"cpic_level": "A"}}, ["CYP3A4"], pairs) == C.TIER_NOT_RECORDED, "the drug-level table is not consulted when pairs are: a gene CPIC has no pair for has no level"
    assert C.tier_of("", "sertraline", {}, ["CYP2C19", "CYP3A4"], pairs) == "CPIC level A", "and the gene without a pair is left out"


def test_the_pair_table_wins_over_a_level_the_rows_own_text_states_and_the_text_and_the_drug_table_serve_only_a_caller_without_pairs(pairs):
    """E-377. The recommendation text of a drug-database row says "CPIC level A" for sertraline, the drug's best level, whatever gene the row lists; a row that lists CYP2B6 is for the pair CPIC rates B."""
    text = "CPIC guideline (CYP2D6, CYP2C19, CYP2B6, SLC6A4, HTR2A and Serotonin Reuptake Inhibitor Antidepressants), CPIC level A. CYP2B6 Poor Metabolizer: Consider a lower starting dose."
    assert C.tier_of(text, "sertraline", {}, ["CYP2B6", "CYP2C19"], pairs) == "CPIC levels: CYP2B6 B, CYP2C19 A"
    assert C.tier_of(text, "sertraline", {}, ["CYP2B6"], pairs) == "CPIC level B"
    assert C.tier_of("CPIC level B for this", "sertraline", {}, ["CYP2C19"], pairs) == "CPIC level A", "the pair says A; the text's B is not the pair's"
    table = {"sertraline": {"cpic_level": "A"}}
    assert C.tier_of("", "sertraline", table) == "CPIC level A", "a caller that passes no pairs keeps the drug-level lookup it asked for"
    assert C.tier_of("CPIC level B for this", "sertraline", table) == "CPIC level B", "and the level its text states"


def test_a_row_whose_drug_the_pair_table_holds_but_pairs_with_none_of_its_genes_has_no_level_and_a_drug_it_does_not_hold_keeps_the_text(pairs):
    assert C.tier_of("CPIC level A.", "sertraline", {}, ["CYP3A4"], pairs) == C.TIER_NOT_RECORDED, "CPIC rates no pair of CYP3A4 with sertraline: the drug's best level is not that gene's"
    assert not any(d == "zzyzx" for (_g, d) in pairs)
    assert C.tier_of("CPIC level B.", "Zzyzx (a made-up drug)", {}, ["CYP2C19"], pairs) == "CPIC level B", "a drug the pair table cannot speak about keeps the level its row states"
    assert C.tier_of("", "Zzyzx (a made-up drug)", {}, ["CYP2C19"], pairs) == C.TIER_NOT_RECORDED


def test_a_label_of_several_drugs_prints_their_levels_for_the_gene(pairs):
    out = C.tier_of("", "PPIs (omeprazole, esomeprazole)", {}, ["CYP2C19"], pairs)
    levels = {pairs[("CYP2C19", d)] for d in ("omeprazole", "esomeprazole") if ("CYP2C19", d) in pairs}
    assert out == (f"CPIC level {sorted(levels)[0]}" if len(levels) == 1 else "CPIC levels " + " and ".join(sorted(levels)))


def test_the_pharmacist_list_prints_per_gene_levels_for_sertraline_and_nothing_else_changes(tmp_path):
    pgx = {"per_gene": {"CYP2B6": {"phenotype": "Normal Metabolizer"}, "CYP2C19": {"phenotype": "Rapid Metabolizer"}},
           "database_findings": [{"drug": "sertraline", "genes": ["CYP2B6", "CYP2C19"], "recommendation": "see guideline"},
                                 {"drug": "clopidogrel", "genes": ["CYP2C19"], "recommendation": "see guideline"}]}
    decisions, others = C.drug_rows(pgx)
    by = {o.label: o.tier for o in others}
    assert by["sertraline"] == "CPIC levels: CYP2B6 B, CYP2C19 A"
    assert by["clopidogrel"] == "CPIC level A", "a one-gene row is the pair's level, as the drug table gave it"
    html_text = C.render_list(pgx) if hasattr(C, "render_list") else ""
    assert "CPIC levels: CYP2B6 B, CYP2C19 A" in html_text and "(CYP2B6, CYP2C19)" in html_text


def test_the_drug_tables_level_is_the_best_level_of_the_drugs_pairs_never_a_per_gene_claim(pairs):
    """`drug_table.json` holds one level per drug: the best of that drug's pairs. It is a summary of the drug, which is why a gene's level is read from the pair table."""
    table = json.loads((ROOT / "data" / "cpic_cc0" / "drug_table.json").read_text(encoding="utf-8"))["drugs"]
    by_drug: dict[str, list[str]] = {}
    for (_g, d), lv in pairs.items():
        by_drug.setdefault(d, []).append(lv)
    checked = 0
    for r in table:
        if not r.get("cpic_level"):
            continue
        levels = by_drug.get(r["drug_name"].lower())
        assert levels, r["drug_name"]
        assert r["cpic_level"] == min(levels, key=lambda x: ORDER.get(x, 9)), r["drug_name"]
        checked += 1
    assert checked >= 80


def test_a_column_named_cpic_level_is_cpics_and_the_two_files_that_held_another_bodys_level_do_not_call_it_that():
    rows = json.loads((ROOT / "data" / "drug_database.json").read_text(encoding="utf-8"))["drugs"]
    assert not any("cpic_level" in r for r in rows) and sum(1 for r in rows if "guideline_level" in r) == 22
    with open(ROOT / "data" / "cpic_drugs_batch1.csv", encoding="utf-8") as fh:
        header = next(csv.reader(fh))
    assert "cpic_level" not in header and "guideline_level" in header


def test_the_builder_refuses_a_response_that_is_not_cpic_pairs_and_keeps_every_level():
    spec = importlib.util.spec_from_file_location("build_cpic_pair_levels", ROOT / "scripts" / "build_cpic_pair_levels.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    good = json.dumps([{"genesymbol": "G1", "drugname": "d1", "cpiclevel": "B/C", "clinpgxlevel": "2A", "guidelinename": "g", "provisional": False},
                       {"genesymbol": "G2", "drugname": "d1", "cpiclevel": "Retired", "provisional": True}]).encode()
    doc = mod.build(good, "2026-11-28")
    assert [p["cpic_level"] for p in doc["pairs"]] == ["B/C", "Retired"] and doc["n_pairs"] == 2 and doc["pairs"][1]["provisional"] is True
    with pytest.raises(SystemExit):
        mod.build(json.dumps([{"genesymbol": "G", "drugname": "d", "cpiclevel": "Z"}]).encode(), "2026-11-28")
    with pytest.raises(SystemExit):
        mod.build(json.dumps([{"genesymbol": "G", "drugname": "d", "cpiclevel": "A"}, {"genesymbol": "G", "drugname": "d", "cpiclevel": "B"}]).encode(), "2026-11-28")


# ── the writers the pipeline calls (E-428b: the pair levels were built but never reached the pages they write) ──

SERTRALINE_ROW = '<div><b>sertraline</b> (CYP2B6, CYP2C19) <span class="tier">CPIC levels: CYP2B6 B, CYP2C19 A</span></div>'


def _production_recommendation(drug: str) -> str:
    """The recommendation text `pgx.core.analyze_drug_database` puts on a drug's row, read from the CPIC table it reads. It states the drug's best level ("CPIC level A" for sertraline), whatever gene the row lists (E-377)."""
    rows = json.loads((ROOT / "data" / "cpic_cc0" / "drug_table.json").read_text(encoding="utf-8"))["drugs"]
    return next(r["dosing_recommendation"] for r in rows if r["drug_name"].lower() == drug)


def _two_gene_pgx() -> dict:
    return {"per_gene": {"CYP2B6": {"phenotype": "Normal Metabolizer"}, "CYP2C19": {"phenotype": "Rapid Metabolizer"}}, "actionable_findings": [],
            "database_findings": [{"drug": "sertraline", "genes": ["CYP2B6", "CYP2C19"], "recommendation": _production_recommendation("sertraline")}]}


def test_the_text_the_drug_database_puts_on_a_row_states_the_drugs_best_level_which_is_why_it_cannot_win():
    text = _production_recommendation("sertraline")
    assert "CPIC level A" in text and C.tier_of(text, "sertraline", {}) == "CPIC level A", "the text alone says A for any gene"


def test_the_list_write_cards_ships_prints_each_genes_level_where_the_drug_tables_one_level_was_printed_for_both(tmp_path):
    """`write_cards` is what the pipeline calls. It loaded the drug table and handed it down, which keeps the by-drug lookup, so the pair levels built for E-428 never reached the file it writes."""
    _wallet, plist = C.write_cards(_two_gene_pgx(), tmp_path / "out")
    text = plist.read_text(encoding="utf-8")
    assert SERTRALINE_ROW in text
    assert '<span class="tier">CPIC level A</span>' not in text, "the drug table's one level for both genes"


def test_an_engine_decision_for_the_gene_whose_pair_is_lower_than_the_drugs_best_prints_that_pairs_level(tmp_path):
    """Sertraline's best pair is CYP2C19 at A, so the drug table says A; the engine's decision for CYP2B6 is for the pair CPIC rates B."""
    pgx = {"per_gene": {"CYP2B6": {"phenotype": "Poor Metabolizer"}}, "database_findings": [],
           "actionable_findings": [{"drug": "sertraline", "gene": "CYP2B6", "phenotype": "Poor Metabolizer", "recommendation": "Consider a lower starting dose.", "guideline": "a guideline"}]}
    _wallet, plist = C.write_cards(pgx, tmp_path / "out")
    row = next(r for r in plist.read_text(encoding="utf-8").split("<tr>") if "sertraline" in r)
    assert '<td class="tier">CPIC level B</td>' in row and "CPIC level A" not in row


def test_the_clinician_packets_list_reads_the_pair_levels_too_and_the_one_list_body_is_both_pages(tmp_path):
    from core import artifact_emission as ae
    from report import clinician_packet as packet
    folder = tmp_path / "run"
    folder.mkdir()
    (folder / "tier1_results.json").write_text(json.dumps({"file_hash": "abc", "qc_grade": "Fair", "total_matched": 1, "variants": []}), encoding="utf-8")
    ae.reset()
    ae.establish(established_by="e428b", classification=ae.DataClassification.PRIVATE_PERSONAL, private_roots=[folder])
    try:
        page = packet.write_packet(folder, _two_gene_pgx(), {}, clinical_variants={}).read_text(encoding="utf-8")
    finally:
        ae.reset()
    assert SERTRALINE_ROW in page


def test_no_code_the_program_runs_hands_the_drug_table_to_the_list_so_the_pair_levels_cannot_be_bypassed_again():
    """`drug_rows` reads both tables itself when it is given neither. A production caller that loads the drug table and passes it keeps the by-drug lookup, which is how two writers did for a day."""
    callers = sorted({str(p.relative_to(ROOT)) for folder in ("report", "pipeline") for p in (ROOT / folder).rglob("*.py")
                      if any(re.search(r"\bload_table\(", line) and not line.lstrip().startswith("#") for line in p.read_text(encoding="utf-8").splitlines())})
    assert callers == ["report/pgx_cards.py"], callers
