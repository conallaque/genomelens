# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Lane B's hidden values (inventory of 2026-11-29): each value the engine computes reaches every edition the inventory names, with its label.

HV-04 the alleles a PGx panel cannot test; HV-09 an unread gene's typed-site activity score; HV-03 a curated row the file could not settle is
never read as "no risk allele"; HV-08 a carrier compound state and what would settle it; HV-07 the ClinVar and gene-detection calls in the
counseling triggers, the decision tiles and the start-here page.
"""
from __future__ import annotations

import contextlib
import io
from pathlib import Path

import pytest

from core.provenance_labels import CALCULATED_FROM_PUBLISHED

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def pgx():
    """The production PGx result on the committed synthetic chip (an existing fixture, not a person)."""
    with contextlib.redirect_stdout(io.StringIO()):
        from analyze import parse_dna_file
        from pgx.core import analyze_pgx
        return analyze_pgx(parse_dna_file(str(ROOT / "data" / "test_genome.txt")))


# ── HV-04 ────────────────────────────────────────────────────────────────

def test_every_gene_with_untested_alleles_carries_them(pgx):
    from pgx.definition_calls import ENABLED
    from pgx.state import PGX_CAPABILITY
    for gene, res in pgx["per_gene"].items():
        cap = PGX_CAPABILITY[gene]
        if gene in ENABLED:       # read from CPIC's definitions: the list is the alleles THIS input did not read (E-821), not a fixed declaration
            assert res["untested_alleles"] == res["alleles_not_read"], gene
            assert all(a in res["untested_line"] for a in res["untested_alleles"]) and ("does not rule these out" in res["untested_line"] or not res["untested_alleles"]), gene
            continue
        if not cap.untested_significant_alleles:
            assert not res.get("untested_line"), gene
            continue
        assert res["untested_alleles"] == list(cap.untested_significant_alleles), gene
        if res.get("coverage_caveat"):
            assert res["untested_line"] == "", f"{gene} states its own coverage sentence; no second one"
        else:
            for allele in cap.untested_significant_alleles:
                assert allele in res["untested_line"], (gene, allele)
            assert "does not rule these out" in res["untested_line"]


def test_cyp2c19_names_its_untested_alleles_in_every_edition(pgx):
    # CYP2C19 is read from CPIC's definitions, so its list is the alleles THIS input did not read (E-823); the editions print that list, whatever it holds
    from report.pages.pgx import build_pgx_html
    from report.pages.pgx_compact import _phenotype_cell
    from report.pgx_cards import list_body, render_wallet
    res = pgx["per_gene"]["CYP2C19"]
    unread = res["untested_alleles"]
    assert unread and all(a in res["untested_line"] for a in unread)
    said = unread[0] if len(unread) == 1 else ", ".join(unread[:-1]) + " and " + unread[-1]
    assert said in build_pgx_html(pgx)
    assert said in _phenotype_cell(res)         # the professional table, whose cards do not print
    table = {"clopidogrel": {"cpic_level": "A"}}
    if not res.get("indeterminate"):
        assert "Not tested by this panel: " + ", ".join(unread) in list_body(pgx, table=table)
        assert "not tested: " + ", ".join(unread) in render_wallet(pgx, table=table)


def test_normal_call_on_partial_panel_is_marked_not_confirmed():
    from pgx.state import attach_panel_limits
    per_gene = {"CYP2C19": {"phenotype_code": "NM", "indeterminate": False},
                "VKORC1": {"phenotype_code": "NM", "indeterminate": False}}
    attach_panel_limits(per_gene)
    assert per_gene["CYP2C19"]["normal_not_confirmed"] is True
    assert "no tested reduced-function allele was found" in per_gene["CYP2C19"]["untested_line"]
    assert "untested_line" not in per_gene["VKORC1"]                  # VKORC1's capability is complete


def test_read_based_cyp2d6_drops_only_structural_alleles():
    from pgx.state import attach_panel_limits
    per_gene = {"CYP2D6": {"phenotype_code": "IM", "indeterminate": False, "read_call_tool": "Cyrius"}}
    attach_panel_limits(per_gene)
    alleles = per_gene["CYP2D6"]["untested_alleles"]
    assert "*3" in alleles and not any("deletion" in a or "duplication" in a for a in alleles)


# ── HV-09 ────────────────────────────────────────────────────────────────

def test_typed_site_score_on_the_chip_and_in_each_edition(pgx):
    from report.pages.pgx import build_pgx_html
    from report.pages.pgx_compact import _phenotype_cell
    from report.pgx_cards import list_body, typed_sites_text
    shown = [g for g, r in pgx["per_gene"].items() if r.get("typed_sites_line")]
    assert "CYP2D6" in shown          # the chip types CYP2D6's tag sites but not rs1065852 / rs28371725
    for gene in shown:
        r = pgx["per_gene"][gene]
        assert r["indeterminate"] and r["activity_score"] is None
        assert r["typed_sites_line"] in build_pgx_html(pgx)
        assert r["typed_sites_line"] in list_body(pgx, table={})
        assert r["typed_sites_label"] == CALCULATED_FROM_PUBLISHED
        assert CALCULATED_FROM_PUBLISHED in _phenotype_cell(r)
        assert typed_sites_text(r).startswith(CALCULATED_FROM_PUBLISHED + ": typed sites alone: activity score")


def test_unread_gene_medication_line_says_not_read():
    from report.pages import pgx as page
    src = Path(page.__file__).read_text()
    assert "Gene not read from this file, so no phenotype to look up" in src


# ── HV-03 ────────────────────────────────────────────────────────────────

def _row(**kw):
    base = {"rsid": "rs17879961", "gene": "CHEK2", "variant_name": "I157T", "my_genotype": "AA", "risk_copies": 0, "unresolved": False,
            "significance": "high", "summary": "s"}
    return {**base, **kw}


_EST = {"expected_copies": 0.5, "p_plus": 0.75, "copies_if_plus": 0, "copies_if_other": 2, "basis": "1000 Genomes frequencies",
        "provenance": "Estimated"}

UNSETTLED = {
    "estimated": _row(risk_copies=None, risk_copies_estimated=True, expected_risk_copies=0.5, strand_estimate=_EST),
    "not_interpreted": _row(risk_copies=None, unresolved=True, not_interpreted=True, unresolved_reason="the indel cannot be matched"),
    "no_call": _row(risk_copies=None, unresolved=True, call_state="no_call", unresolved_reason="no genotype at this position", my_genotype="--"),
}


def test_unsettled_reading_for_each_state():
    from report.dosage import unsettled_reading
    assert unsettled_reading(_row()) is None                              # a measured 0 is a negative
    assert unsettled_reading(UNSETTLED["estimated"]).startswith("Estimated: about 0.5 risk copies, not a call")
    assert unsettled_reading(UNSETTLED["not_interpreted"]) == "not interpreted: the indel cannot be matched"
    assert unsettled_reading(UNSETTLED["no_call"]).startswith("no genotype at this position")


@pytest.mark.parametrize("state", sorted(UNSETTLED))
def test_ai_prompt_never_calls_an_unsettled_row_normal(state):
    from interpret.legacy.categories import _build_category_prompt
    prompt = _build_category_prompt("Cancer", [UNSETTLED[state]])
    assert "normal genotype" not in prompt and ("not a call" in prompt or "not assessed" in prompt)   # Lane D's copy_status_text
    assert "normal genotype" in _build_category_prompt("Cancer", [_row()])


@pytest.mark.parametrize("state", sorted(UNSETTLED))
def test_counseling_names_an_unsettled_trigger_locus(state):
    from report.counseling import evaluate_counseling_triggers
    from report.pages.carrier import build_counseling_html
    # TREM2 R47H: the tier-1 trigger locus left once cancer-genetics referrals moved to the ClinVar screen (RC7 D-A-300)
    trem2 = {"rsid": "rs75932628", "gene": "TREM2", "variant_name": "R47H"}
    out = evaluate_counseling_triggers([{**UNSETTLED[state], **trem2}], "E3/E3", {}, {}, {}, {})
    assert out["n_triggers"] == 0
    assert [n["rsid"] for n in out["not_assessed"]] == ["rs75932628"]
    html_ = build_counseling_html(out)
    assert "Not settled by this file (1)" in html_ and "neurology / AD-prevention counseling" in html_
    assert evaluate_counseling_triggers([_row(**trem2)], "E3/E3", {}, {}, {}, {})["not_assessed"] == []


def test_ai_candidate_unit_carries_the_row_state():
    from interpret import candidates
    src = Path(candidates.__file__).read_text()
    assert '"copy_status": copy_status_text(r)' in src                  # Lane D's version, kept by the coordinator's ruling


# ── HV-07 ────────────────────────────────────────────────────────────────

CV = {"available": True, "n_plp": 2, "buckets": {
    "actionable": [{"gene": "BRCA1", "chrom": "17", "pos": 43091983, "ref": "C", "alt": "T", "zygosity": "heterozygous", "stars": 3,
                    "condition": "Hereditary breast and ovarian cancer", "interpretation": "P/LP in a dominant gene. Confirm in an accredited lab."}],
    "carrier": [{"gene": "CFTR", "chrom": "7", "pos": 1, "ref": "A", "alt": "G", "zygosity": "heterozygous", "stars": 2}]}}
GD = {"conditions": {"lynch": {"status": "pathogenic_detected", "short": "Lynch syndrome", "name": "Lynch syndrome", "genes": ["MLH1"],
                               "headline": "1 pathogenic or likely pathogenic Lynch syndrome variant detected."},
                     "fh": {"status": "none_detected", "short": "FH"}}}


def test_screen_calls_become_counseling_triggers():
    from report.counseling import with_screen_triggers
    out = with_screen_triggers({"triggers": [], "not_assessed": [], "n_triggers": 0, "urgent_count": 0}, CV, GD)
    names = [t["trigger"] for t in out["triggers"]]
    assert len(names) == 2 and names[0].startswith("BRCA1 17:43091983 C>T (heterozygous)") and names[1].startswith("Lynch syndrome")
    assert all("ClinVar review stars, not a diagnosis" in t["reason"] for t in out["triggers"])
    assert not any("CFTR" in n for n in names)                         # a carrier stays on the carrier page
    assert with_screen_triggers(None, None, None) is None


def test_start_here_names_gene_detection_calls(tmp_path):
    import json

    from report import start_here
    (tmp_path / "tier1_results.json").write_text(json.dumps({"qc_grade": "Good", "variants": []}))
    (tmp_path / "gene_detection.json").write_text(json.dumps(GD))
    facts = start_here.facts_from_run(tmp_path)
    assert facts.screen_calls == ["Lynch syndrome"]
    assert "Lynch syndrome" in start_here.render(facts)


def test_decision_tile_counts_screen_findings_apart():
    from report import assemble
    src = Path(assemble.__file__).read_text()
    assert '"High-significance variant findings" + _screen_line(ctx)' in src
    assert "ctx.counseling_result = counseling_result" in src


# ── HV-08 / HV-06 / HV-10 ───────────────────────────────────────────────

def test_compound_state_and_what_would_settle():
    from report.pages.carrier import _compound_and_settle_html
    out = _compound_and_settle_html({
        "compound_states": [{"gene": "CFTR", "total_pathogenic_alleles": 2, "canonical_variant_ids": ["F508del", "R117H"], "phase": "unknown"}],
        "carriers": [{"gene": "G6PD", "variant": "V68M", "unmet_requirements": ["sex or ploidy"]}]})
    assert "Two variants in one gene (1)" in out and "phase unknown: affected if they are on opposite copies" in out
    assert CALCULATED_FROM_PUBLISHED in out
    assert "What would settle these calls (1)" in out and "sex or ploidy" in out
    assert _compound_and_settle_html({}) == ""


def test_acmg_partly_read_genes_named_and_table_open():
    from report.pages import clinical
    out = clinical._partly_read_html([{"gene": "BRCA1", "sites_read": 10, "pathogenic_sites": 12},
                                      {"gene": "MLH1", "sites_read": 5, "pathogenic_sites": 5}])
    assert "BRCA1 10/12" in out and "MLH1" not in out
    assert '<details class="print-open" open>' in Path(clinical.__file__).read_text()


def test_negative_loci_print_evidence_state():
    from report.pages import carrier
    # RC7 D-A-311: every item states its own state, including "Sequence evidence not assessed" for one with none
    assert "_evidence_phrase(c.get(\"evidence_state\"))[0]" in Path(carrier.__file__).read_text()
