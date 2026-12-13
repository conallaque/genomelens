# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The one display policy for pharmacogenomic drug text (`core/pgx_display_policy.py`, DRUG-HIDE-01), tested directly.

Three things are held here:
  - The default prints the pointer to the guideline wherever there is drug text, and nothing selects another mode.
  - The off-by-default OFFICIAL_GUIDELINE mode prints CPIC's own rows verbatim, with their attribution, and never GenomeLens's
    wording. FLAG_LABEL appears only on an actionable result whose pair is CPIC level A or B.
  - The exit points the committed synthetic genome does not reach go through the policy. Those are an HLA carrier's card and
    emergency card, an HLA row typed from the reads, the mitochondrial aminoglycoside line, the CYP4F2 warfarin line and the FHIR
    bundle. `tests/unit/test_pgx_display_policy_outputs.py` checks every file of a synthetic run.
Synthetic inputs only."""
from __future__ import annotations

import ast
import contextlib
import copy
import inspect
import io
import json
from pathlib import Path

import pytest

import core.pgx_display_policy as P

ROOT = Path(__file__).resolve().parents[2]
CPIC = json.loads((ROOT / "data" / "cpic_cc0" / "drug_table.json").read_text(encoding="utf-8"))
CPIC_TEXTS = {r["text"] for d in CPIC["drugs"] for r in d.get("recommendations") or ()}
GL_TEXT = "AVOID standard dose. Use prasugrel or ticagrelor unless contraindicated."     # the program's own clopidogrel IM wording


def _rows(drug: str, *labels: str) -> list[dict]:
    """CPIC's rows for exactly these gene-phenotype labels, from the CC0 table."""
    entry = next(d for d in CPIC["drugs"] if d["drug_name"] == drug)
    return [r for r in entry["recommendations"] if sorted(r["phenotypes"]) == sorted(labels)]


# ── the default ──────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_pointer_is_the_published_wording():
    assert P.DRUG_TEXT_POINTER == "See the CPIC guideline for this drug and phenotype (cpicpgx.org)."


def test_the_default_prints_the_pointer_for_any_drug_text_and_nothing_where_there_was_none():
    assert P.display_text("CYP2C19", "Clopidogrel (Plavix)", "IM", GL_TEXT) == P.DRUG_TEXT_POINTER
    assert P.display_text("CYP2C19", "Clopidogrel (Plavix)", "IM", GL_TEXT, actionable=True) == P.DRUG_TEXT_POINTER
    assert P.display_text("", "", "", "Standard dosing.") == P.DRUG_TEXT_POINTER
    assert P.display_text("CYP2C19", "Clopidogrel (Plavix)", "IM", "") == "" and P.display_text("CYP2C19", "x", "IM", None) == ""


def test_an_unknown_mode_is_refused():
    with pytest.raises(ValueError, match="unknown display mode"):
        P.display_text("CYP2C19", "clopidogrel", "IM", GL_TEXT, mode="verbatim")


def test_nothing_selects_the_official_mode():
    """It is pending the owner's decision: the default is the pointer, the module reads no environment, and no production module
    names the mode (no CLI flag, setting or caller)."""
    assert inspect.signature(P.display_text).parameters["mode"].default == P.POINTER
    src = (ROOT / "core" / "pgx_display_policy.py").read_text(encoding="utf-8")
    assert "os.environ" not in src and "getenv" not in src and "import os" not in src
    named = []
    for top in ("core", "pgx", "report", "pipeline", "interpret", "econ", "risk", "wellness", "ancestry", "serve"):
        for p in (ROOT / top).rglob("*.py"):
            if p.name != "pgx_display_policy.py" and ("OFFICIAL_GUIDELINE" in (t := p.read_text(encoding="utf-8")) or "official_guideline" in t):
                named.append(p.relative_to(ROOT).as_posix())
    for p in ("cli.py", "analyze.py", "genomelens.py"):
        if "official_guideline" in (ROOT / p).read_text(encoding="utf-8"):
            named.append(p)
    assert not named, named


def test_the_phenotype_codes_are_the_engines():
    from pgx.cpic_tables import RESULT_CODES
    assert P.RESULT_CODES == RESULT_CODES


def test_a_curated_variant_and_a_cross_reference_print_the_pointer_only_in_a_medicine_category():
    drug = {"gene": "CYP2C19", "category": "Drug Metabolism/Pharmacogenomics", "recommendation": "If prescribed clopidogrel, ..."}
    other = {"gene": "MTHFR", "category": "Methylation & Folate", "recommendation": "Eat more leafy greens."}
    shadow = {"gene": "MTHFR", "category": "Methylation & Folate", "primary_category": "Drug Metabolism/Pharmacogenomics", "recommendation": "Take folate."}
    assert P.variant_advice(drug) == P.variant_advice(shadow) == P.DRUG_TEXT_POINTER
    assert P.variant_advice(other) == "Eat more leafy greens." and P.variant_advice({"category": "Drug Metabolism/Pharmacogenomics"}) == ""
    assert P.cross_reference_advice({"category": "Stimulant & Medication Response", "implication": "may need higher doses"}) == P.DRUG_TEXT_POINTER
    assert P.cross_reference_advice({"category": "Cardiovascular", "implication": "Raises LDL."}) == "Raises LDL."


def test_a_row_cross_referenced_into_a_medicine_category_does_not_carry_the_implication_as_its_summary():
    row = {"gene": "COMT", "summary": "Val/Val may need higher stimulant doses.", "is_cross_ref": True}
    assert P.cross_reference_summary(row, "Stimulant & Medication Response") == P.DRUG_TEXT_POINTER
    assert P.cross_reference_summary(row, "Dopamine & Mental Health") == row["summary"]
    assert P.cross_reference_summary({**row, "is_cross_ref": False}, "Stimulant & Medication Response") == row["summary"]


def test_the_written_variant_rows_are_copies_and_only_the_drug_text_changes():
    rows = [{"gene": "CYP2C19", "category": "Drug Metabolism/Pharmacogenomics", "summary": "A no-function allele.", "recommendation": "Use prasugrel.",
             "cross_references": [{"category": "Stimulant & Medication Response", "implication": "Dose up."},
                                  {"category": "Cardiovascular", "implication": "Clot risk."}]},
            {"gene": "APOE", "category": "Alzheimer's/Neurological", "recommendation": "Exercise.", "cross_references": []},
            {"gene": "X", "category": "Drug Metabolism/Pharmacogenomics", "recommendation": None}]
    before = copy.deepcopy(rows)
    out = P.displayable_variants(rows)
    assert rows == before                                                    # the economics read the originals
    assert out[0]["recommendation"] == P.DRUG_TEXT_POINTER and out[0]["summary"] == "A no-function allele."
    assert [x["implication"] for x in out[0]["cross_references"]] == [P.DRUG_TEXT_POINTER, "Clot risk."]
    assert out[1] == rows[1] and out[2] == rows[2]


def test_a_citation_is_hidden_only_when_it_is_a_drug_gene_results():
    pgx = {"actionable_findings": [{"gene": "CYP2C19", "drug": "Clopidogrel", "recommendation": GL_TEXT, "guideline": "CPIC Guideline for CYP2C19 (Lee 2022)."}]}
    cites = P.hidden_drug_text(pgx)[2]
    assert P.guideline_citation("CYP2C19", "CPIC Guideline for CYP2C19 (Lee 2022).", cites) == P.DRUG_TEXT_POINTER
    assert P.guideline_citation("TPMT", "CPIC Guideline for TPMT and NUDT15 (Relling 2019).", cites) == "CPIC Guideline for TPMT and NUDT15 (Relling 2019)."
    assert P.guideline_citation("TPMT", None, cites) == ""


def test_an_hla_alleles_drug_lines_print_the_pointer_and_its_disease_lines_do_not():
    from pgx.hla import HLA_TAGS
    b5701 = next(a for a in HLA_TAGS if a["allele"] == "HLA-B*57:01")
    for label, text in b5701["clinical"]:
        shown = P.hla_clinical_text("HLA-B*57:01", label, "carrier (heterozygous)", text)
        assert shown == (P.DRUG_TEXT_POINTER if label.startswith("Drug") else text), label


# ── OFFICIAL_GUIDELINE: off by default, tested directly ──────────────────────────────────────────────────────────────────

def test_the_flag_label_is_the_owners_wording():
    assert P.FLAG_LABEL == "FLAGGED — Discuss with your healthcare provider before acting on this finding."


def test_the_official_mode_prints_cpics_rows_verbatim_with_their_attribution():
    found = P.official_guideline("CYP2C19", "Clopidogrel (Plavix)", "Intermediate Metabolizer (IM)", actionable=True)
    assert found is not None
    want = _rows("clopidogrel", "CYP2C19 Intermediate Metabolizer")
    assert want and sorted(r.text for r in found.rows) == sorted(r["text"] for r in want)          # byte for byte
    assert {(r.population, r.strength) for r in found.rows} == {(", ".join(r["populations"]), r["classification"]) for r in want}
    assert found.issuer == "Clinical Pharmacogenetics Implementation Consortium (CPIC)"
    assert found.guideline == "CPIC guideline (CYP2C19 and Clopidogrel)" and found.level == "A"
    assert found.snapshot_date == CPIC["provenance"]["cpic_snapshot_date"] == "2026-12-01"
    assert found.url == "https://www.clinpgx.org/guideline/PA166251443" and found.flagged
    shown = P.display_text("CYP2C19", "Clopidogrel (Plavix)", "Intermediate Metabolizer (IM)", GL_TEXT, mode=P.OFFICIAL_GUIDELINE, actionable=True)
    assert all(r["text"] in shown for r in want) and shown.endswith(P.FLAG_LABEL)
    for part in ("CPIC strength: Strong", "CPIC level A", "CPIC database snapshot 2026-12-01", found.url, found.issuer, found.guideline):
        assert part in shown, part
    assert GL_TEXT not in shown and P.DRUG_TEXT_POINTER not in shown


def test_the_phenotype_may_be_the_engines_code_or_name():
    by_code = P.official_guideline("CYP2C19", "clopidogrel", "IM")
    by_name = P.official_guideline("CYP2C19", "clopidogrel", "Intermediate Metabolizer")
    assert by_code is not None and by_code == by_name
    assert P.official_guideline("SLCO1B1", "Simvastatin", "Decreased Function").rows[0].text == _rows("simvastatin", "SLCO1B1 Decreased Function")[0]["text"]


def test_the_flag_is_only_for_an_actionable_result_at_level_a_or_b(tmp_path):
    table = tmp_path / "drug_table.json"
    pairs = tmp_path / "pair_levels.json"
    table.write_text(json.dumps({"provenance": {"cpic_snapshot_date": "2026-01-02"}, "drugs": [
        {"drug_name": d, "dosing_recommendation": f"CPIC guideline (GENE1 and {d}), CPIC level X.", "guideline_urls": [f"https://example.org/{d}"],
         "recommendations": [{"phenotypes": ["GENE1 Poor Metabolizer"], "populations": ["general"], "classification": "Strong", "text": f"CPIC text for {d}."}]}
        for d in ("druga", "drugab", "drugb", "drugc", "drugnone")]}))
    pairs.write_text(json.dumps({"pairs": [{"gene": "GENE1", "drug": d, "cpic_level": lv, "guideline": f"GENE1 and {d}"}
                                           for d, lv in (("druga", "A"), ("drugab", "A/B"), ("drugb", "B"), ("drugc", "C"))]}))
    def flagged(drug: str, actionable: bool) -> bool:
        found = P.official_guideline("GENE1", drug, "PM", actionable=actionable, table=table, pairs=pairs)
        assert found is not None and found.rows[0].text == f"CPIC text for {drug}." and found.snapshot_date == "2026-01-02"
        return found.flagged
    assert flagged("druga", True) and flagged("drugab", True) and flagged("drugb", True)
    assert not flagged("drugc", True) and not flagged("drugnone", True)                  # level C, and a pair with no level
    assert not flagged("druga", False)                                                    # not an actionable result


def test_a_multi_gene_row_matches_only_when_every_gene_it_names_is_given():
    two = P.official_guideline(("CYP2C19", "CYP2D6"), "amitriptyline", ("Intermediate Metabolizer", "Poor Metabolizer"))
    want = _rows("amitriptyline", "CYP2C19 Intermediate Metabolizer", "CYP2D6 Poor Metabolizer")
    assert two is not None and want and sorted(r.text for r in two.rows) == sorted(r["text"] for r in want)
    assert two.level == "CYP2C19 A, CYP2D6 A"
    one = P.official_guideline("CYP2D6", "amitriptyline", "Poor Metabolizer")
    assert one is not None and sorted(r.text for r in one.rows) == sorted(r["text"] for r in _rows("amitriptyline", "CYP2D6 Poor Metabolizer"))


def test_without_one_cpic_row_set_the_official_mode_prints_the_pointer():
    for gene, drug, pheno in (("CYP2C19", "Citalopram, Escitalopram (SSRIs)", "IM"),      # a label that names two CPIC drugs
                              ("CYP2C19", "Vitamin C", "IM"),                              # no CPIC drug
                              ("CYP2C19", "clopidogrel", "Fast Metabolizer"),              # no such phenotype row
                              ("CYP2D6", "clopidogrel", "PM"),                             # no row names this gene for the drug
                              (("CYP2C19", "CYP2D6"), "amitriptyline", ("IM",))):          # genes and phenotypes do not pair up
        assert P.official_guideline(gene, drug, pheno) is None, (gene, drug, pheno)
        assert P.display_text(gene, drug, pheno, GL_TEXT, mode=P.OFFICIAL_GUIDELINE) == P.DRUG_TEXT_POINTER


def test_the_official_mode_never_prints_the_programs_own_wording():
    """Across every drug line of every gene card: what the mode prints is CPIC's rows and its attribution. A card line prints only
    where it is CPIC's own text word for word (the two cards the project matched to CPIC, RC7 D-A-301 and D-A-302)."""
    import pgx.core as pc
    checked = 0
    for gene, gd in pc.GENES.items():
        for rec in gd.get("drug_recs") or ():
            for code, text in rec.items():
                if code == "drug" or not text:
                    continue
                found = P.official_guideline(gene, rec["drug"], code)
                shown = P.display_text(gene, rec["drug"], code, text, mode=P.OFFICIAL_GUIDELINE)
                if found is None:
                    assert shown == P.DRUG_TEXT_POINTER
                    continue
                checked += 1
                assert all(r.text in CPIC_TEXTS for r in found.rows)
                assert text not in shown or text in CPIC_TEXTS or any(text in r.text for r in found.rows), (gene, rec["drug"], code)
    assert checked >= 10


# ── exit points the synthetic genome does not reach ──────────────────────────────────────────────────────────────────────

def _b5701_carrier() -> dict:
    from pgx.hla import HLA_TAGS
    d = next(a for a in HLA_TAGS if a["allele"] == "HLA-B*57:01")
    return {"allele": d["allele"], "status": "carrier (heterozygous)", "dosage": 1, "confidence": "high",
            "called_tags": [{"rsid": "rs2395029", "genotype": "TG", "ld_quality": "very high (r²>0.95)"}], "untested_tags": [],
            "frequency": d["frequency"], "clinical": d["clinical"]}


def _drug_lines() -> list[str]:
    from pgx.hla import HLA_TAGS
    return [t for a in HLA_TAGS for label, t in a["clinical"] if label.startswith("Drug")]


def test_an_hla_carriers_card_prints_the_pointer_for_its_drug_lines():
    import html

    from report.pages.wellness import build_hla_html
    page = html.unescape(build_hla_html({"alleles": [_b5701_carrier()], "n_carriers": 1, "n_tested": 1}))
    assert "HLA-B*57:01" in page and P.DRUG_TEXT_POINTER in page
    assert not [t for t in _drug_lines() if t in page]
    assert "over-represented among HIV elite controllers" in page                           # a disease line is not drug text


def test_the_emergency_card_prints_no_hla_drug_text_and_no_simulation_note():
    import html

    from core.emergency_card import build_emergency_card
    from pgx.simulation import DRUG_MODELS
    sim = {"available": True, "drugs": [{"drug": "Clopidogrel", "primary_gene": "CYP2C19", "combined_clearance_pct": 100,
                                          "combined_dose_factor": 0.0, "combined_ae_rr": 3.0, "ddi_notes": DRUG_MODELS["Clopidogrel"]["ddi"],
                                          "gene_findings": [{"gene": "CYP2C19", "phenotype_code": "PM", **DRUG_MODELS["Clopidogrel"]["gene_pheno"]["CYP2C19"]["PM"]}]}]}
    page = html.unescape(build_emergency_card("synthetic.txt", "0" * 64, "test", pgx_sim_result=sim, hla_result={"alleles": [_b5701_carrier()]}))
    notes = [ph["note"] for m in DRUG_MODELS.values() for gp in m["gene_pheno"].values() for ph in gp.values()]
    assert "HLA-B*57:01" in page and "Drug Contraindication" in page and "Clopidogrel" in page
    assert "AE risk 3.0×. " + P.DRUG_TEXT_POINTER in page and "dose factor" not in page.lower()     # the dose factor prints nowhere
    assert not [t for t in _drug_lines() + notes if len(t) >= 25 and t in page]


def test_the_emergency_cards_g6pd_finding_keeps_its_title_and_prints_the_pointer_for_its_avoid_list():
    import html

    from core.emergency_card import G6PD_AVOID_TEXT, build_emergency_card
    carrier = {"carriers": [{"gene": "G6PD", "variant": "A- (c.202G>A)", "disease": "G6PD deficiency", "dosage": 1}], "affected": []}
    page = html.unescape(build_emergency_card("synthetic.txt", "0" * 64, "test", carrier_result=carrier))
    assert "Hemolytic Risk (G6PD)" in page and "G6PD deficiency — A- (c.202G>A)" in page and P.DRUG_TEXT_POINTER in page
    assert G6PD_AVOID_TEXT not in page and "sulfamethoxazole" not in page


def test_no_mode_prints_the_programs_own_dose_figure():
    assert P.program_dose_figure(0.75) == P.program_dose_figure(0.0, mode=P.OFFICIAL_GUIDELINE) == ""
    with pytest.raises(ValueError, match="unknown display mode"):
        P.program_dose_figure(1.0, mode="verbatim")


def test_the_simulation_tiles_keep_clearance_and_adverse_event_risk_and_drop_the_dose_factor():
    import html
    import re

    from pgx.simulation import DRUG_MODELS
    from report.pages.pgx import build_pgx_sim_html
    sim = {"available": True, "drugs": [{"drug": "Warfarin", "primary_gene": "VKORC1", "combined_clearance_pct": 60, "combined_dose_factor": 0.35,
                                          "combined_ae_rr": 5.4, "ddi_notes": DRUG_MODELS["Warfarin"]["ddi"],
                                          "gene_findings": [{"gene": "VKORC1", "phenotype_code": "PM", **DRUG_MODELS["Warfarin"]["gene_pheno"]["VKORC1"]["PM"]},
                                                            {"gene": "CYP2C9", "phenotype_code": "PM", **DRUG_MODELS["Warfarin"]["gene_pheno"]["CYP2C9"]["PM"]}]}]}
    page = html.unescape(build_pgx_sim_html(sim))
    assert "Relative clearance" in page and "60%" in page and "Adverse-event relative risk" in page and "×5.4" in page
    assert "AE risk ×3.0" in page and "clearance 100%" in page                                   # each gene's share, less its dose
    assert page.count('class="sim-metric"') == 2 and "dose factor" not in page.lower() and not re.search(r"dose ×\d", page)
    assert "×0.35" not in page and P.DRUG_TEXT_POINTER in page


def test_the_top_drugs_fold_for_a_normal_gene_makes_no_dosing_statement():
    import html

    from report.pages.pgx import build_top_drugs_html
    row = {"generic": "sertraline", "brand": "Zoloft", "class": "SSRI", "genes": ["CYP2C19"], "cpic_level": "A",
           "gene_phenotypes": [{"gene": "CYP2C19", "phenotype": "Normal Metabolizer"}]}
    page = html.unescape(build_top_drugs_html({"available": True, "n_screened": 1, "n_with_pgx": 1, "n_actionable": 0, "actionable": [],
                                              "typed_normal": [row], "n_typed_normal": 1}))
    assert "<summary>Relevant gene typed & normal (1)</summary>" in page and "sertraline" in page
    assert "Standard dosing likely" not in page and "dosing likely" not in page


def test_an_hla_row_typed_from_the_reads_prints_the_pointer():
    from pgx import hla_drug_rows
    from report.pages.pgx import build_hla_drug_calls_html
    rows = hla_drug_rows.build({"method": "direct", "alleles": ["B*57:01", "B*07:02"], "quality_floor": "quality 1", "source": "synthetic"})
    carried = [r for r in rows if r["state"] == "carried"]
    assert carried and carried[0]["recommendation"]                                          # the engine still holds the text
    page = build_hla_drug_calls_html({"hla_drug_calls": rows})
    assert P.DRUG_TEXT_POINTER in page and carried[0]["recommendation"] not in page and "abacavir" in page.lower()


def test_the_aminoglycoside_line_prints_the_pointer_and_keeps_the_variant_and_the_evidence():
    import html

    from report.pages.read_scans import _mito
    amg = json.loads((ROOT / "data" / "mito" / "aminoglycoside.json").read_text(encoding="utf-8"))
    m = {"available": True, "caveats": [], "haplogroup": "H1", "mean_depth": 200.0, "n_variants": 30, "n_heteroplasmic": 1, "detection_floor": 0.03, "contamination": "NO", "findings": [],
         "aminoglycoside": {"carrier": True, "variants": [{"variant": "m.1555A>G", "level": 0.99}], "recommendation": amg["recommendation"],
                            "heteroplasmy_rule": amg["heteroplasmy_rule"], "maternal_note": amg["maternal_note"], "guideline": {"pmid": "34032273"}}}
    page = html.unescape(_mito(m))
    assert amg["recommendation"] not in page and "avoid." not in page and P.DRUG_TEXT_POINTER in page
    assert "m.1555A>G" in page and "CPIC guideline, strong recommendation, PMID 34032273" in page


def test_the_cyp4f2_line_keeps_the_diplotype_and_prints_the_pointer():
    from pgx import extra_genes
    from report.pages.pgx import _cyp4f2_dosing_html
    entry = {"diplotype": "*1/*3", "cpic_dosing": {"condition": extra_genes.CPIC_CYP4F2_CONDITION, "text": extra_genes.CPIC_CYP4F2_SENTENCE,
                                                   "citation": extra_genes.CPIC_CYP4F2_CITATION, "star3_copies": 1}}
    import html
    page = html.unescape(_cyp4f2_dosing_html(entry))
    assert extra_genes.CPIC_CYP4F2_SENTENCE not in page and P.DRUG_TEXT_POINTER in page and "*1/*3" in page and "1 copy of *3" in page
    assert "as printed" not in page


def test_the_fhir_bundle_carries_the_pointer_and_every_fact_of_the_call():
    from core.fhir_export import build_fhir_bundle
    from pgx.core import analyze_pgx
    from pipeline.common import parse_dna_file
    with contextlib.redirect_stdout(io.StringIO()):
        pgx = analyze_pgx(parse_dna_file(str(ROOT / "data" / "test_genome.txt")))
    assert pgx["actionable_findings"]
    bundle = build_fhir_bundle(pgx_result=pgx)["bundle"]
    obs = [e["resource"] for e in bundle["entry"] if e["resource"]["resourceType"] == "Observation"]
    drug = [o for o in obs if o["code"]["coding"][0]["code"] == "51963-7"]
    assert len(drug) == len(pgx["actionable_findings"])
    assert {o["valueString"] for o in drug} == {P.DRUG_TEXT_POINTER} and {o["note"][0]["text"] for o in drug} == {f"Guideline: {P.DRUG_TEXT_POINTER}"}
    assert {o["code"]["text"] for o in drug} == {f"{a['gene']} → {a['drug']} ({a['phenotype']})" for a in pgx["actionable_findings"]}
    text = json.dumps(bundle, ensure_ascii=False)
    hidden = {a["recommendation"] for a in pgx["actionable_findings"]} | {a["guideline"] for a in pgx["actionable_findings"]}
    assert not [t for t in hidden if t in text]
    kept = {g: r["cpic_guideline"] for g, r in pgx["per_gene"].items()
            if r.get("callable_variants") and r.get("cpic_guideline") and r["cpic_guideline"] not in hidden}
    assert kept and all(f"CPIC: {c}" in text for c in kept.values())                  # a gene with no drug-gene result keeps its citation


def test_no_exit_point_keeps_a_copy_of_the_rule():
    """The rule lives in the policy module: no other production module compares against the hidden texts or assigns the pointer."""
    offenders = []
    for top in ("core", "pgx", "report", "pipeline", "interpret", "serve"):
        for p in (ROOT / top).rglob("*.py"):
            if p.name == "pgx_display_policy.py":
                continue
            for node in ast.walk(ast.parse(p.read_text(encoding="utf-8"))):
                if isinstance(node, ast.Name) and node.id == "DRUG_TEXT_POINTER" and isinstance(node.ctx, ast.Load):
                    offenders.append(f"{p.relative_to(ROOT)}:{node.lineno}")
    assert not offenders, offenders
