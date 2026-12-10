# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E40: the clinician hand-off packet is the content of the run's other pages, by the same code, and names no one.

`report/clinician_packet.py` writes `clinician_packet.html`: the one-page pharmacogenomic list, the wallet card, the first two questions of the coverage block and the top findings, in one printable document. It adds no
analysis. These tests hold it to what that means: the list and the card faces in the packet are the output of the functions that write the pharmacogenomic cards (whose own pages keep their structure), the coverage rows are the
coverage block's own, the top findings are the high-significance rows the person carries (a finding, as the main report's tile and the start page count it) graded exactly as the main report grades its recommendation lines, no name, file name, file hash or date of birth is printed, the page's structure and text
pass the checks of the other pages, it prints on Letter pages with the card faces at their true size, it is written owner-only for a personal run, and the stage, the run index and the privacy guard know it. The tests that read
the page's text, structure, claims, privacy and print read the bytes `write_packet` ships (through the emission boundary and the reader-word boundary), not `render()`'s output, and a scan finds no note written for the builders
in what a reader reads. Synthetic inputs only.
"""
from __future__ import annotations

import contextlib
import html
import importlib.util
import io
import json
import os
import re
from collections import Counter
from html.parser import HTMLParser
from itertools import pairwise
from pathlib import Path

import pytest

from core import artifact_emission as ae
from core import evidence_hierarchy as eh
from report import assemble, start_here
from report import clinician_packet as P
from report import pgx_cards as cards
from report.pages import coverage
from tools.dev import privacy_guard

ROOT = Path(__file__).resolve().parents[2]
TIER1 = {
    "file_hash": "abc123def4567890", "qc_grade": "Fair", "total_matched": 7,
    "variants": [
        {"rsid": "rs1", "gene": "CYP2C19", "variant_name": "*2", "my_genotype": "GA", "significance": "high", "summary": "A non-functional allele.", "risk_copies": 1, "unresolved": False},
        {"rsid": "rs2", "gene": "BRCA1", "variant_name": "c.68_69del", "my_genotype": "AG", "significance": "high", "summary": "A founder variant.", "risk_copies": 1, "unresolved": False},
        {"rsid": "rs3", "gene": "MTHFR", "variant_name": "C677T", "my_genotype": "CT", "significance": "low", "summary": "A common variant.", "risk_copies": 1, "unresolved": False},
        {"rsid": "rs4", "gene": "COMT", "variant_name": "Val158Met", "my_genotype": "AG", "significance": "moderate", "summary": "A catechol variant.", "risk_copies": 1, "unresolved": False},
        {"rsid": "rs5", "gene": "FTO", "variant_name": "rs9939609", "my_genotype": "--", "significance": "high", "summary": "", "risk_copies": None, "unresolved": True, "unresolved_reason": "not typed"},
        {"rsid": "rs9", "gene": "TCF7L2", "variant_name": "rs7903146", "my_genotype": "CT", "significance": "high", "summary": "A common variant.", "risk_copies": 1, "unresolved": False},
        # ranked, read and found clear: no copy of the risk allele, so a finding nowhere (the report's tile and Key findings list hold none of these; E-376)
        {"rsid": "rs6", "gene": "HFE", "variant_name": "C282Y", "my_genotype": "GG", "significance": "high", "summary": "A clear row.", "risk_copies": 0, "unresolved": False},
        {"rsid": "rs7", "gene": "F5", "variant_name": "R506Q", "my_genotype": "CC", "significance": "moderate", "summary": "A clear row.", "risk_copies": 0, "unresolved": False},
        {"rsid": "rs8", "gene": "LCT", "variant_name": "C/T-13910", "my_genotype": "CC", "significance": "low", "summary": "A clear row.", "risk_copies": 0, "unresolved": False},
    ]}
QC = {"grade": "Fair", "grade_class": "qc-grade-fair", "callability_pct": 99.4, "total_snps": 640000, "grade_note": "",
      "panel_callability": {"total_requested": 250, "total_called": 31, "answered_pct": 12.4, "source_type": "array",
                            "panels": [{"panel": "PGx", "callable_pct": 12, "called": 3, "requested": 25}, {"panel": "PRS/PGS", "callable_pct": 10.6, "called": 7, "requested": 66}]}}
CLINVAR = {"findings": [{"gene": "BRCA1"}], "gene_status": [{"gene": "BRCA1"}]}


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "tests" / "unit" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    import sys
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def pgx() -> dict:
    return _load("test_pgx_cards")._pgx()


@pytest.fixture(scope="module")
def table() -> dict:
    return cards.load_table()


def _ship(folder: Path, pgx: dict, tier1: dict) -> str:
    """The packet `write_packet` ships for a finished run's folder that holds `tier1`, written as a personal run (a private root) through the emission and reader-word boundaries, and read back from the file."""
    (folder / "tier1_results.json").write_text(json.dumps(tier1), encoding="utf-8")
    ae.reset()
    ae.establish(established_by="e40", classification=ae.DataClassification.PRIVATE_PERSONAL, private_roots=[folder])
    try:
        return P.write_packet(folder, pgx, QC, clinical_variants=CLINVAR).read_text(encoding="utf-8")
    finally:
        ae.reset()


@pytest.fixture(scope="module")
def page(pgx, tmp_path_factory) -> str:
    """The packet as it ships. Every test that takes `page` reads these bytes, not `render()`'s output."""
    return _ship(tmp_path_factory.mktemp("shipped"), pgx, TIER1)


#: What marks a note written for the people who built the program (the same marks the validation page's test scans for).
BUILDER_MARKS = re.compile(r"\b[A-E]\d{2}[a-z]?\b|\b[A-Z]-\d{3}\b|lane-[a-z]\b|\bLane [A-E]\b|[A-Za-z_]+\.[A-Z][A-Z_]{2,}|\b[a-z]+_[a-z]+\b|`|\.(?:md|py|json|csv)\b|\bprotocol \d")


def _plain(markup: str) -> str:
    return html.unescape(" ".join(re.sub(r"<[^>]+>", " ", re.sub(r"<style.*?</style>", " ", markup, flags=re.S)).split()))


def test_the_list_and_the_card_faces_are_the_cards_own_output(page, pgx, table):
    genes = cards.gene_rows(pgx)
    decisions, _ = cards.drug_rows(pgx, table)
    assert cards.list_body(pgx, "", table, level=2, title=False) in page
    assert cards._wallet(genes, decisions, "", level=3) in page


def test_the_card_pages_keep_their_structure_and_hold_the_same_bodies(pgx, table):
    listing, wallet = cards.render_list(pgx, "", table), cards.render_wallet(pgx, "", table)
    assert cards.list_body(pgx, "", table) in listing and listing.count("<h1>") == 1 and '<h2 class="s">Genes read</h2>' in listing
    assert "<h2>Pharmacogenomic card</h2>" in wallet and "<h2>Ask the pharmacist to check</h2>" in wallet and wallet.count("<h1>") == 1
    genes = cards.gene_rows(pgx)
    decisions, _ = cards.drug_rows(pgx, table)
    assert cards._wallet(genes, decisions, "") in wallet, "the default level is the cards' own"


def test_the_coverage_rows_are_the_coverage_blocks_own(page):
    summary = QC["panel_callability"]
    assert coverage._quality_row(QC) in page and coverage._coverage_row(summary) in page and coverage._panel_rows(summary["panels"]) in page
    assert "31 of 250 panel loci answered" in _plain(page)
    absent = P.render({}, None, TIER1, P.grader({}, None))
    assert "The coverage record of this run was not given to the packet" in absent and "250" not in _plain(absent)


def test_the_top_findings_are_graded_the_way_the_main_report_grades_its_lines(pgx):
    class Ctx(dict):
        def __getattr__(self, key):
            return self[key]
    ctx = Ctx(pgx_result=pgx, clinical_variants_result=CLINVAR)
    main_report = assemble._recommendation_grade_of(ctx)
    mine = P.grader(pgx, CLINVAR)
    for row in TIER1["variants"]:
        assert mine(row) == main_report(row), row["gene"]
    rows, more = P.top_findings(TIER1, mine)
    carried_high = (v["gene"] for v in TIER1["variants"] if v["significance"] == "high" and v["risk_copies"])
    assert more == 0 and [v["gene"] for v, _g in rows] == sorted(carried_high, key=lambda g: (mine({"gene": g, "unresolved": False}).rung.rank, g))
    ranks = [g.rung.rank for _v, g in rows]
    assert ranks == sorted(ranks) and rows[0][1].rung is eh.GUIDELINE and rows[-1][1].rung is eh.OBSERVATIONAL


def test_the_findings_section_counts_and_caps_as_it_says(page):
    many = {"variants": [{"rsid": f"rs{i}", "gene": f"GENE{i:02d}", "variant_name": f"v{i}", "my_genotype": "AA", "significance": "high", "summary": "x", "risk_copies": 1} for i in range(P.TOP_FINDINGS + 5)]}
    text = _plain(P.render({}, None, many, P.grader({}, None)))
    assert "and 5 more high-significance findings are in the main report" in text and text.count("GENE") == P.TOP_FINDINGS
    full = _plain(page)
    assert "Not listed: 1 moderate and 1 low significance findings, and 1 the file could not settle." in full
    assert "3 high-significance variant findings, graded by the strength of their evidence" in full


def test_only_a_ranked_variant_the_person_carries_is_a_finding_in_the_packet(pgx):
    """E-376: the packet counted every row ranked high (13 on the synthetic chip, against the report's 9) and listed four rows the person does not carry. A row ranked high that was read and found clear,
    or that could not be assessed, is in neither the report's tile nor its Key findings list, so it is in neither here; the unassessed row is still surfaced, as one the file could not settle."""
    mine = P.grader(pgx, CLINVAR)
    rows, more = P.top_findings(TIER1, mine)
    assert more == 0 and sorted(v["rsid"] for v, _g in rows) == ["rs1", "rs2", "rs9"], "not the clear HFE row (no copy) and not the unassessed FTO row (no count)"
    assert P._counts(TIER1) == {"high": 3, "moderate": 1, "low": 1, "unresolved": 1}, "the clear moderate and low rows are not counted either"
    text = _plain(P.render({}, None, TIER1, mine))
    assert "3 high-significance variant findings" in text and "Not listed: 1 moderate and 1 low significance findings, and 1 the file could not settle." in text
    assert "C282Y" not in text and "R506Q" not in text, "no clear row is printed"
    # the unassessed row is named, but only among the rows the file could not settle (HV-34), never as a finding
    findings, unsettled = text.split("Variants the file could not settle", 1)
    assert "rs9939609" not in findings and "rs9939609" in unsettled and "not typed" in unsettled


@pytest.fixture(scope="module")
def synthetic_tier1() -> tuple[list, str | None]:
    """The tier-1 rows of the committed synthetic chip (data/test_genome.txt, not a person), built as the pipeline builds them, and its APOE genotype."""
    with contextlib.redirect_stdout(io.StringIO()):
        from pipeline.common import load_snp_database, parse_dna_file, tier1_lookup
        rows, apoe = tier1_lookup(parse_dna_file(str(ROOT / "data" / "test_genome.txt")), load_snp_database())
    return list(rows), apoe.genotype


def test_the_packet_counts_what_the_report_tile_and_the_start_page_count_on_the_synthetic_genome(synthetic_tier1, pgx, tmp_path):
    """E-376: the three counts were written apart and drifted (13 against 9, under the same words). From the synthetic chip's own tier-1 rows, the report's step makes its figure and its Key findings
    list, the start page reads the same rows, and the packet that ships holds the same findings; no row it lists carries zero copies. The control: rows ranked high outnumber the rows carried."""
    rows, apoe = synthetic_tier1
    ctx = assemble.ReportContext({"tier1_results": rows, "dna_filepath": "sample.txt", "apoe_genotype": apoe})
    assemble._step_categories(ctx)
    ranked_high = [r for r in rows if str(r.get("significance")).lower() == "high"]
    assert ctx.high_count > 0 and len(ranked_high) > ctx.high_count, "the synthetic chip ranks rows high that the person does not carry, so the count can drift"
    run = tmp_path / "run"
    run.mkdir()
    tier1 = {"qc_grade": "Fair", "total_matched": len(rows), "variants": rows}
    (run / "tier1_results.json").write_text(json.dumps(tier1), encoding="utf-8")
    listed, more = P.top_findings(tier1, P.grader(pgx, CLINVAR), limit=len(rows))
    assert more == 0 and len(listed) == len(start_here.facts_from_run(run).high) == ctx.high_count == len(ctx.high_risk_list)
    assert P._counts(tier1)["high"] == ctx.high_count
    assert sorted((v["gene"], v["variant_name"]) for v, _g in listed) == sorted((r["gene"], r["variant_name"]) for r in ctx.high_risk_list)
    assert all(v["risk_copies"] and v["risk_copies"] > 0 for v, _g in listed), "no listed finding has zero copies of the risk allele"
    assert f"{ctx.high_count} high-significance variant findings, graded by the strength of their evidence" in _plain(_ship(run, pgx, tier1))


def test_no_name_file_name_hash_or_date_of_birth_is_printed(page):
    text = _plain(page)
    assert TIER1["file_hash"] not in page and "file hash" not in text.lower()
    assert not re.search(r"\.(vcf|vcf\.gz|txt|csv|bam|cram|zip)\b", text, re.I) and not re.search(r"date of birth|birthday|\bDOB\b", text, re.I)
    assert "Patient name: ______________________________" in text and "Date: ______________" in text
    body = _plain(re.sub(r"<footer>.*?</footer>", " ", page, flags=re.S))      # the footer's build marker carries the build's own date, which is no one's
    assert re.search(r"\b(19|20)\d\d-\d\d-\d\d\b", body) is None, "no date is printed unless one is asked for"
    footer = _plain(re.search(r"<footer>.*?</footer>", page, re.S).group(0))
    assert footer.startswith("Every part of this packet is the content of the run's other pages. It names no one. Written by GENOMELENS-BUILD")


def test_the_structure_follows_the_other_standalone_pages(page):
    class Outline(HTMLParser):
        def __init__(self) -> None:
            super().__init__()
            self.tags, self.heads, self.ids, self.hrefs, self._in = Counter(), [], set(), [], None

        def handle_starttag(self, tag, attrs):
            a = dict(attrs)
            self.tags[tag] += 1
            if a.get("id"):
                self.ids.add(a["id"])
            if tag == "a" and a.get("href", "").startswith("#"):
                self.hrefs.append(a["href"][1:])
            if tag in ("h1", "h2", "h3", "h4"):
                self._in = tag
                self.heads.append([tag, ""])

        def handle_endtag(self, tag):
            self._in = None if tag == self._in else self._in

        def handle_data(self, data):
            if self._in:
                self.heads[-1][1] += data

    o = Outline()
    o.feed(page)
    assert o.tags["h1"] == 1 and o.tags["main"] == 1 and o.tags["header"] == 1 and o.tags["footer"] == 1 and 'lang="en"' in page
    levels = [int(h[0][1]) for h in o.heads]
    assert levels[0] == 1 and all(b - a <= 1 for a, b in pairwise(levels)), levels
    assert [h[1] for h in o.heads if h[0] == "h2"] == ["Read this first", "Medicines: genes read and drug-gene results with published guidance", "The wallet card", "Coverage: how much this file could answer", "Top findings"]
    assert all(h in o.ids for h in o.hrefs), "every in-page link has its target"
    assert page.count('class="page"') + page.count('class="page ') + page.count('section id="handoff"') == 5 and o.tags["table"] >= 5


def test_the_text_passes_the_claims_guard(page):
    claims, _disclaimed = _load("test_claims_boundary_e11").claim_sentences(page)
    assert not claims, claims
    text = _plain(page)
    for phrase in ("It is not a diagnosis and it is not a prescription", "A clinical laboratory should confirm any result", "Nothing here names the person"):
        assert phrase in text, phrase


def test_it_prints_on_letter_pages_with_the_card_faces_at_their_true_size(page, tmp_path):
    pytest.importorskip("fitz")
    sync_api = pytest.importorskip("playwright.sync_api")
    import fitz
    source = tmp_path / "packet.html"
    source.write_text(page, encoding="utf-8")
    with sync_api.sync_playwright() as pw:
        try:
            browser = pw.chromium.launch()
        except Exception as exc:
            pytest.skip(f"Chromium is not available: {exc}")
        tab = browser.new_page()
        tab.goto(source.as_uri())
        tab.emulate_media(media="print")
        faces = tab.evaluate("[...document.querySelectorAll('.card')].map(c => { const r = c.getBoundingClientRect(); return [r.width, r.height]; })")
        tab.pdf(path=str(tmp_path / "packet.pdf"), prefer_css_page_size=True, print_background=True)
        browser.close()
    mm = 96 / 25.4
    assert len(faces) == 2 and all(abs(w - 85.6 * mm) < 1.5 and abs(h - 54 * mm) < 1.5 for w, h in faces), faces
    doc = fitz.open(str(tmp_path / "packet.pdf"))
    assert abs(doc[0].rect.width - 612) < 2 and abs(doc[0].rect.height - 792) < 2, "Letter"
    assert doc.page_count >= 5 and [s for s in ("Read this first", "Medicines", "The wallet card", "Coverage", "Top findings") if s not in " ".join(p.get_text() for p in doc)] == []


def test_the_shipped_packet_holds_no_note_written_for_the_builders(page):
    text = _plain(page)
    assert not BUILDER_MARKS.findall(text), sorted({m.group(0) for m in BUILDER_MARKS.finditer(text)})
    assert BUILDER_MARKS.findall("see E-330, lane-e, `x`, mod.FOO_BAR, NOTES.md, a.json, a_b"), "non-vacuity: the scan can fail"


def test_the_shipped_packet_goes_through_the_reader_word_boundary(tmp_path, pgx):
    tier1 = json.loads(json.dumps(TIER1))
    tier1["variants"][0]["summary"] = "the detox panel's own inference"
    text = _plain(_ship(tmp_path, pgx, tier1))
    assert "detox panel" not in text and "the three-marker panel's own inference" in text, "the packet is written through `reader_text`, like every page the pipeline writes"


def test_a_personal_run_writes_it_through_the_boundary_and_a_missing_input_is_an_error(tmp_path, pgx):
    (tmp_path / "tier1_results.json").write_text(json.dumps(TIER1), encoding="utf-8")
    ae.reset()
    ae.establish(established_by="e40", classification=ae.DataClassification.PRIVATE_PERSONAL, private_roots=[tmp_path])
    old = os.umask(0o022)
    try:
        written = P.write_packet(tmp_path, pgx, QC, clinical_variants=CLINVAR)
    finally:
        os.umask(old)
        ae.reset()
    assert written == tmp_path / "clinician_packet.html" and written.read_text(encoding="utf-8").startswith("<!DOCTYPE html>")
    if hasattr(ae, "keep_owner_only"):      # the project-only modes of ledger E-324 (E36): when that change is in, a personal run's file is mode 600
        assert written.stat().st_mode & 0o777 == 0o600
    with pytest.raises(FileNotFoundError):
        P.write_packet(tmp_path / "empty", pgx, QC)


#: What `core/tier1.py` sets on a curated row whose rsID is not the variant it names (R8-05); the packet must print it where the row is.
NOTE = ("Flagged, not corrected: the GRCh38 coordinate registry places rs10033464 at chr4:110,799,605 (GRCh38), on chromosome 4, while ClinVar records KCNN3 only on chromosome 1. "
        "The genotype shown is the genotype at this rsID, not at the variant the row names.")


def _finding_rows(markup: str) -> list[str]:
    section = re.search(r'<section id="findings".*?</section>', markup, re.S).group(0)
    return [r for r in re.findall(r"<tr>(.*?)</tr>", section, re.S) if "<td" in r]


def test_a_flagged_row_prints_its_identity_note_under_its_summary(pgx, tmp_path, page):
    tier1 = json.loads(json.dumps(TIER1))
    tier1["variants"][1]["identity_note"] = NOTE                       # BRCA1, high: listed
    tier1["variants"][3]["identity_note"] = "Flagged, not corrected: a moderate row's note."      # COMT, moderate: not listed, so neither is its note
    shipped = _ship(tmp_path, pgx, tier1)
    flagged = [r for r in _finding_rows(shipped) if 'class="id-note"' in r]
    assert len(flagged) == 1 and "BRCA1" in flagged[0], "only the listed flagged row carries a note"
    cell = re.findall(r"<td[^>]*>(.*?)</td>", flagged[0], re.S)[-1]
    assert cell.startswith("A founder variant.") and f'<div class="id-note" role="note">&#9888; {html.escape(NOTE)}</div>' in cell, "under the summary, in the same cell, outside any fold"
    text = _plain(shipped)
    assert text.count("The genotype shown is the genotype at this rsID") == 1 and "a moderate row" not in text
    assert not BUILDER_MARKS.findall(text), sorted({m.group(0) for m in BUILDER_MARKS.finditer(text)})
    claims, _disclaimed = _load("test_claims_boundary_e11").claim_sentences(shipped)
    assert not claims, claims
    assert 'class="id-note"' not in page.split("</style>")[1], "control: a packet whose rows carry no flag prints none"


def test_an_identity_note_is_escaped(pgx, tmp_path):
    tier1 = json.loads(json.dumps(TIER1))
    tier1["variants"][1]["identity_note"] = "a < b & <b>c</b>"
    shipped = _ship(tmp_path, pgx, tier1)
    assert "&#9888; a &lt; b &amp; &lt;b&gt;c&lt;/b&gt;</div>" in shipped and "<b>c</b>" not in shipped


def test_the_run_knows_the_packet(table):
    stage = (ROOT / "pipeline" / "stages" / "documents.py").read_text(encoding="utf-8")
    assert "from report.clinician_packet import write_packet" in stage and "clinical_variants_result" in stage.split("Reads:")[1].split("Writes:")[0]
    from report import run_index
    assert run_index.CATALOG["clinician_packet.html"].group == "start"
    assert privacy_guard.check(["clinician_packet.html"]) and privacy_guard.check(["out/clinician_packet.pdf"])
    assert "`clinician_packet.html`" in (ROOT / "docs" / "DATA_HANDLING.md").read_text(encoding="utf-8")
