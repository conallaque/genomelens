# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E39: the validation page says what the committed validation records say, and nothing else.

`report/validation_page.py` writes `validation.html` from records kept with the program: the concordance with the GIAB truth sets, the genes called from reads, the outcome ledger, the polygenic panel fit, the change-audit record
(when a build commits one) and the limitations register. It types no figure. These tests recompute the figures from the raw records and compare them with the page, so the page cannot drift from the records; they check that the
concordance is always shown as counts of counts (never a bare percentage), that every recorded miss is one defined set, that a changed record changes the page and an absent record is named, that the page's text passes the
claims guard, that its structure is that of the other standalone pages, that it prints light from a dark browser, and that the documents stage, the run index and the privacy guard know it. The tests that read the page's text,
structure, claims and contrast read the bytes `write_page` ships (through the emission boundary and the reader-word boundary), not `render()`'s output, and a scan finds no note written for the builders in what a reader reads.
Synthetic inputs only.
"""
from __future__ import annotations

import html
import importlib.util
import json
import re
import shutil
from collections import Counter
from html.parser import HTMLParser
from itertools import pairwise
from pathlib import Path

import pytest

from core import artifact_emission as ae
from report import validation_page as V
from tools.dev import privacy_guard
from tools.research import build_giab_concordance_summary as giab_summary

ROOT = Path(__file__).resolve().parents[2]


def _load(name: str):
    spec = importlib.util.spec_from_file_location(name, ROOT / "tests" / "unit" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _text(markup: str) -> str:
    text = re.sub(r"<style.*?</style>", " ", markup, flags=re.S)
    return html.unescape(" ".join(re.sub(r"<[^>]+>", " ", text).split()))


def _section(page: str, key: str) -> str:
    return re.search(rf'<section id="{key}".*?</section>', page, re.S).group(0)


@pytest.fixture(scope="module")
def facts() -> dict:
    return V.facts()


@pytest.fixture(scope="module")
def page(tmp_path_factory) -> str:
    """The page as it ships: written by `write_page` through the emission boundary and the reader-word boundary, then read back from the file. Every test that takes `page` reads these bytes, not `render()`'s output."""
    folder = tmp_path_factory.mktemp("shipped")
    ae.reset()
    try:
        written = V.write_page(folder)
    finally:
        ae.reset()
    return written.read_text(encoding="utf-8")


#: What marks a note written for the people who built the program. It is named here on its own, apart from the page's cleaner, so a mark the cleaner stopped catching is still caught.
BUILDER_MARKS = re.compile(r"\b[A-E]\d{2}[a-z]?\b|\b[A-Z]-\d{3}\b|lane-[a-z]\b|\bLane [A-E]\b|[A-Za-z_]+\.[A-Z][A-Z_]{2,}|\b[a-z]+_[a-z]+\b|`|\.(?:md|py|json|csv)\b|\bprotocol \d")


def _prose(markup: str) -> str:
    """What a reader reads, without the file names the sources table shows in code spans."""
    return _text(re.sub(r"<code>.*?</code>", " ", markup, flags=re.S))


def _rows(markup: str, label: str) -> list[list[str]]:
    """The body rows of the table in the region named `label`, each as its cells' HTML."""
    region = re.search(rf'<div class="scroll" role="region" aria-label="{re.escape(label)}".*?</table></div>', markup, re.S).group(0)
    return [re.findall(r"<td[^>]*>(.*?)</td>", row, re.S) for row in re.findall(r"<tr>(.*?)</tr>", region, re.S) if "<td" in row]


def _heads(markup: str, label: str) -> list[str]:
    region = re.search(rf'<div class="scroll" role="region" aria-label="{re.escape(label)}".*?</table></div>', markup, re.S).group(0)
    return [html.unescape(h) for h in re.findall(r"<th(?:\s[^>]*)?>(.*?)</th>", region, re.S)]


def _chip_of(cell: str) -> str:
    return re.search(r'class="chip (pass|miss)"', cell).group(1)


def _raw(path: str):
    return json.loads((ROOT / path).read_text(encoding="utf-8"))


def test_the_concordance_is_shown_as_counts_of_counts_recomputed_from_the_records(page):
    section = _text(_section(page, "truth-sets"))
    for name in V.GIAB_NAMES:
        rec = _raw(f"data/validation/giab_concordance/{name}.json")
        gc, rc = rec["genotype_concordance"], rec["reference_callability"]
        assert f"{gc['matches']} of {gc['denominator']}" in section and f"{rc['resolver_agreed_reference']} of {rc['bed_supported_absences']}" in section, name
        run = rec["run"]
        assert f"{name}: build {run['engine_commit_short']}" in section and run["run_utc"][:10] in section
        assert (", a working tree with uncommitted changes" in section) == any(_raw(f"data/validation/giab_concordance/{n}.json")["run"]["engine_tree_dirty"] for n in V.GIAB_NAMES)
    first = _raw("data/validation/giab_concordance/hg002-current-HEAD.json")
    assert f"{first['requested_loci']} loci were requested; {first['autosomal_benchmark_eligible']} of them are autosomal and eligible" in section
    assert not re.search(r"\d\s*%", section), "the concordance is never a bare percentage: it is a count of a count"
    assert "Two configurations are shown" in section and "not a mismatch and not a success" in section and "not a population" in section and "no X, Y or mitochondrial locus" in section


def test_both_configurations_of_each_genome_are_shown_with_their_refusals(facts):
    refused = {(n.split("-", 1)[0], n.split("-", 1)[1]): r["absent_but_refused"]["n"] for n, r in facts["giab"].items()}
    assert refused[("hg002", "current-HEAD")] == 11 and refused[("hg002", "flagmatched")] == 0
    assert all(refused[(g, "flagmatched")] == 0 and refused[(g, "current-HEAD")] > 0 for g in ("hg002", "hg003", "hg004"))
    rows = re.findall(r"<tr><td>(HG00\d) \((\w+)\)</td><td>(primary|flag-matched)</td>", V.render(facts))
    assert [(g, c) for g, _role, c in rows] == [(f"HG00{n}", c) for n in (2, 3, 4) for c in ("primary", "flag-matched")]


def test_the_summaries_that_ship_equal_what_is_built_from_artifacts():
    if not (ROOT / "artifacts" / "hg002-current-HEAD" / "concordance.json").is_file():
        pytest.skip("artifacts/ is not in this copy")
    for name, built in giab_summary.build().items():
        assert json.loads((giab_summary.OUT / f"{name}.json").read_text(encoding="utf-8")) == built, name


def test_the_hard_gene_section_is_the_record(page):
    record = _raw("validation/hard_gene_validation_2026-10-20.json")
    section = _text(_section(page, "hard-genes"))
    assert f"for CYP2D6, {record['cyp2d6_diplotype_matches']} of {record['n']} genomes agree with the published truth as the record states it" in section
    assert f"{record['hla_alleles_matched']} of {record['hla_alleles']} HLA alleles match the published types" in section
    assert f"Made on {record['engine']}, dated {record['date']}, and not re-measured for the build that wrote this page" in section
    for s in record["samples"]:
        assert s["sample"] in section and V._truth(s) in section and str(s["cyp2d6_called"]) in section
    raw = _section(page, "hard-genes")
    assert raw.count('class="chip pass"') == sum(1 for s in record["samples"] if s["score"] == "match") and raw.count('class="chip miss"') == sum(1 for s in record["samples"] if s["score"] != "match") == 1
    assert record["date"] in section and "known miscall" in section and "none of: *5; x; *13; *36; *68" in section


def test_the_model_section_counts_each_kind_as_the_ledger_does(page):
    entries = _raw("data/validation/outcome_targets.json")["entries"]
    section = _text(_section(page, "models"))
    kinds = Counter(e["kind"] for e in entries)
    for kind in V.KIND_ORDER:
        results = Counter(e["result"] for e in entries if e["kind"] == kind)
        tally = ", ".join(f"{results[r]} {r}" for r in ("pass", "consistent", "miss") if results[r]) or "none filed"
        assert f"{kind.replace('_', ' ').capitalize()}: {V.KIND_WORDS[kind]} {kinds[kind]} filed: {tally}." in section, kind
    assert "No model has been externally validated against observed outcomes" in _text(page)
    assert all(V._name(e) and V.found(e) and V.found(e) in section for e in entries if e["result"] == "miss"), "every miss says what was found, and the page prints it"


def _span(share: float, interval: list) -> str:
    return f"{share * 100:.1f}% ({interval[0] * 100:.1f}% to {interval[1] * 100:.1f}%)"


def test_each_panel_is_judged_by_two_rules_and_each_rule_is_quoted_from_the_record(page):
    data = _raw("data/validation/prs_panel_fit.json")
    section = _text(_section(page, "scores"))
    total = sum(g["n"] for g in next(iter(data["panels"].values()))["groups"].values())
    assert f"Its score for each of the {total:,} public 1000 Genomes genomes" in section
    assert _heads(page, "Polygenic panel fit, by rule") == ["Panel", "Variants", "Spread of the score (1 is right)", "By the rule fixed before the measurement", "By the rule chosen afterward (post hoc)"]
    assert _heads(page, "Polygenic panel shares") == ["Panel", "80th, normal curve", "95th, normal curve", "80th, exact distribution", "95th, exact distribution"]
    verdicts = {html.unescape(r[0]): (_chip_of(r[3]), _chip_of(r[4])) for r in _rows(page, "Polygenic panel fit, by rule")}
    assert verdicts == {name: ("pass" if p["fits_europeans"] else "miss", "pass" if p["exact_model_fills_europeans"] else "miss") for name, p in data["panels"].items()}
    assert {v for pair in verdicts.values() for v in pair} == {"pass", "miss"}, "non-vacuity: the record has panels of both kinds"
    shares = {html.unescape(r[0]): r[1:] for r in _rows(page, "Polygenic panel shares")}
    for name, p in data["panels"].items():
        eur = p["groups"]["EUR"]
        assert shares[name] == [_span(eur["share_ge_80"], eur["wilson_80"]), _span(eur["share_ge_95"], eur["wilson_95"]),
                                _span(eur["exact_share_ge_80"], eur["exact_wilson_80"]), _span(eur["exact_share_ge_95"], eur["exact_wilson_95"])], name
        assert f"{eur['sd_z']:.2f}" in section
    before, after = V._clean(data["rule"]["fits_europeans"]), V._clean(data["rule"]["exact_model_fills_europeans (post-hoc)"])
    flat = re.sub(r"\s+([,.;:])", r"\1", section)       # a tag boundary reads as a space before the punctuation
    assert f'The rule fixed before the measurement, in the record\'s words: "{before}".' in flat
    assert f'The rule chosen afterward, in the record\'s words: "{after}". It was written after the first result, so it is not a test of the panels.' in flat
    assert section.index("The rule fixed before") < section.index("The rule chosen afterward") and "(post hoc)" in section and before != after


def test_a_panel_verdict_follows_its_own_field_and_the_two_are_never_swapped(tmp_path):
    root = tmp_path / "copy"
    (root / "data" / "validation").mkdir(parents=True)
    data = _raw("data/validation/prs_panel_fit.json")
    first, second = list(data["panels"])[:2]
    data["panels"][first].update({"fits_europeans": False, "exact_model_fills_europeans": True})
    data["panels"][second].update({"fits_europeans": True, "exact_model_fills_europeans": False})
    (root / "data" / "validation" / "prs_panel_fit.json").write_text(json.dumps(data), encoding="utf-8")
    rows = {html.unescape(r[0]): (_chip_of(r[3]), _chip_of(r[4])) for r in _rows(V.render(V.facts(root)), "Polygenic panel fit, by rule")}
    assert rows[first] == ("miss", "pass") and rows[second] == ("pass", "miss"), "column 4 is the rule fixed before the measurement, column 5 the one chosen after"


def test_every_recorded_miss_is_one_defined_set(facts, page):
    expected = sum(1 for e in _raw("data/validation/outcome_targets.json")["entries"] if e["result"] == "miss")
    hard = _raw("validation/hard_gene_validation_2026-10-20.json")
    expected += sum(1 for s in hard["samples"] if s["score"] != "match") + sum(1 for s in hard["samples"] if s["hla_alleles_matched"] < 6)
    panels = _raw("data/validation/prs_panel_fit.json")["panels"].values()
    expected += sum(len(p["misses"]) + len(p["exact_model_misses"]) for p in panels)
    expected += sum(1 for n in V.GIAB_NAMES if (r := _raw(f"data/validation/giab_concordance/{n}.json"))["genotype_concordance"]["mismatches"] or r["genotype_concordance"]["normalization_failures"])
    assert len(V.recorded_misses(facts)) == expected > 0
    section = _section(page, "misses")
    assert f"{expected} results outside tolerance are recorded" in _text(section) and section.count("<tr>") == expected + 1
    assert "so this counts results, not different problems" in _text(section)


def test_a_changed_record_changes_the_page_and_an_added_miss_appears(tmp_path):
    root = tmp_path / "copy"
    shutil.copytree(ROOT / "data" / "validation" / "giab_concordance", root / "data" / "validation" / "giab_concordance")
    path = root / "data" / "validation" / "giab_concordance" / "hg003-flagmatched.json"
    record = json.loads(path.read_text(encoding="utf-8"))
    base = V.render(V.facts(root))
    record["genotype_concordance"].update({"matches": record["genotype_concordance"]["denominator"] - 1, "mismatches": 1})
    path.write_text(json.dumps(record), encoding="utf-8")
    changed_facts = V.facts(root)
    changed = V.render(changed_facts)
    assert changed != base and f"{record['genotype_concordance']['denominator'] - 1} of {record['genotype_concordance']['denominator']}" in _text(changed)
    assert any(m["where"] == "reading the file against a truth set" and "1 mismatches" in m["how"] for m in V.recorded_misses(changed_facts))


def test_an_absent_record_is_named_and_never_crashes_the_page(tmp_path):
    f = V.facts(tmp_path)
    assert f["ledger"] is None and f["panels"] is None and f["hard_genes"] is None and f["limits"] is None and not any(f["giab"].values())
    text = _text(V.render(f))
    assert V.NOT_IN_INSTALL == "This record is not in this install."
    assert text.count("This record is not in this install.") >= 5 and "No miss is recorded in the records this page could read." in text
    assert "This build holds no change-audit record" in text and "The audit is a tool the builders run; it is not part of this install." in text
    assert "change_audit.py" not in text and "tools/dev" not in text, "the page names no path the install does not have"


def test_the_change_audit_record_is_shown_as_numbers_and_never_in_the_builders_words(tmp_path):
    (tmp_path / "validation").mkdir()
    (tmp_path / "validation" / "change_audit_record.json").write_text(json.dumps(
        {"format": 1, "date": "2026-11-27", "build_before": "v1.11", "build_after": "3194cd97", "genomes": 50, "differences": 38441, "explained": 38441, "unexplained": 0,
         "causes": [{"id": "A-ONE", "title": "Dollar figures restated (D-038, Lane A, `abc12345`)", "explained": 12}, {"id": "B-TWO", "title": "Another cause", "explained": 3}]}), encoding="utf-8")
    section = _text(_section(V.render(V.facts(tmp_path)), "audit"))
    assert "Builds compared v1.11 and 3194cd97" in section and "Date 2026-11-27" in section
    assert "Genomes 50" in section and "Differences 38,441" in section and "Explained 38,441" in section and "Unexplained 0" in section and "Named causes 2" in section
    assert "Dollar figures" not in section and "D-038" not in section and "A-ONE" not in section and "Another cause" not in section, "a cause is written for the builders: the page gives their number, not their wording"
    assert "so this page gives how many there are, not their wording" in section


def test_the_real_audit_record_never_puts_a_cause_title_on_the_shipped_page(page):
    record = ROOT / "validation" / "change_audit_record.json"
    if not record.is_file():
        pytest.skip("this build commits no change-audit record")
    rec = json.loads(record.read_text(encoding="utf-8"))
    text = _text(_section(page, "audit"))
    assert f"Named causes {len(rec['causes'])}" in text and f"Differences {rec['differences']:,}" in text
    assert not [c["id"] for c in rec["causes"] if c["title"][:40] in text], "no cause title is printed"
    assert not BUILDER_MARKS.findall(_prose(page)), "the whole shipped page, with the real record, holds no builder's word"


def test_the_limits_are_the_registers_rows(facts, page):
    doc = (ROOT / "docs" / "LIMITATIONS.md").read_text(encoding="utf-8")
    rows = [(c[0], c[1], c[2]) for line in doc.splitlines() if (c := [x.strip() for x in line.strip().strip("|").split("|")]) and len(c) >= 3 and re.fullmatch(r"\d+", c[0])]
    assert facts["limits"] == rows and len(rows) >= 9
    section = _text(_section(page, "limits"))
    assert all(limit in section for _n, limit, _m in rows)


def test_the_text_passes_the_claims_guard_and_says_the_honest_things(page):
    claims, disclaimed = _load("test_claims_boundary_e11").claim_sentences(page)
    assert not claims, claims
    assert disclaimed, "non-vacuity: the page uses the guarded words, only to disclaim them"
    text = _text(page)
    for phrase in ("It is not a measurement of your file", "Verified means the code does what its notes say, under tests", "It does not mean validated",
                   "A miss is shown as it came out", "Nothing here was tuned toward its target", "none of the genome-wide checks below was run on a chip file",
                   "Each record was made on the build and the date it names. None was re-measured for the build that wrote this page, except the comparisons of models, which the tests recompute from the code on every run."):
        assert phrase in text, phrase
    for key in ("truth-sets", "hard-genes", "scores"):
        assert "not re-measured for the build that wrote this page" in _text(_section(page, key)), key


def test_the_shipped_page_holds_no_note_written_for_the_builders(page):
    prose = _prose(page)
    assert not BUILDER_MARKS.findall(prose), sorted({m.group(0) for m in BUILDER_MARKS.finditer(prose)})
    assert "Written by GENOMELENS-BUILD" in prose or "Written by" not in prose


def test_the_scan_for_builders_notes_can_fail():
    bad = "see E-330 and D28c, lane-e, Lane C, `x`, mod.FOO_BAR, NOTES.md, run.py, a.json, a_b, protocol 3"
    assert {"E-330", "D28c", "lane-e", "Lane C", "`", "mod.FOO_BAR", ".md", ".py", ".json", "a_b", "protocol 3"} <= {m.group(0) for m in BUILDER_MARKS.finditer(bad)}
    assert not BUILDER_MARKS.findall("169 of 169 explicit truth records; HG002 (son); CYP2D6 and HLA-B; ClinVar; build d15231e")


def _shipped_from(tmp_path: Path, ledger: dict) -> str:
    """The page `write_page` ships for a copy of the install whose outcome ledger is `ledger`."""
    root, out = tmp_path / "copy", tmp_path / "out"
    (root / "data" / "validation").mkdir(parents=True)
    out.mkdir()
    (root / "data" / "validation" / "outcome_targets.json").write_text(json.dumps(ledger), encoding="utf-8")
    ae.reset()
    try:
        return V.write_page(out, root=root).read_text(encoding="utf-8")
    finally:
        ae.reset()


def test_a_builders_note_in_a_record_is_cleaned_before_it_reaches_the_shipped_page(tmp_path):
    ledger = _raw("data/validation/outcome_targets.json")
    miss = next(e for e in ledger["entries"] if e["result"] == "miss")
    miss["statement_name"] = "prs_panel_fit: the panel's own score (ledger E-330, Lane C)"
    miss["tolerance_rule"] = "within 5% of the source (see NOTES.md, protocol 3)"
    prose = _prose(_shipped_from(tmp_path, ledger))
    assert not BUILDER_MARKS.findall(prose), sorted({m.group(0) for m in BUILDER_MARKS.finditer(prose)})
    assert "the panel's own score" in prose and "within 5% of the source" in prose, "the reader's own words stay"


def test_a_model_key_and_a_test_file_in_a_record_are_said_in_words(tmp_path):
    ledger = _raw("data/validation/outcome_targets.json")
    miss = next(e for e in ledger["entries"] if e["result"] == "miss")
    miss["statement_name"] = "carrier_hboc at age 30 and carrier_lynch at age 45"
    miss["tolerance_rule"] = "the tolerances tests/unit/test_example.py states: 2%"
    prose = _prose(_shipped_from(tmp_path, ledger))
    assert "BRCA1/BRCA2 carriers at age 30 and Lynch syndrome variant carriers at age 45" in prose and "the tolerances its test states: 2%" in prose
    assert "carrier_" not in prose and "test_example" not in prose


def test_the_shipped_page_goes_through_the_reader_word_boundary(tmp_path):
    ledger = _raw("data/validation/outcome_targets.json")
    next(e for e in ledger["entries"] if e["result"] == "miss")["tolerance_rule"] = "the detox panel's own rule"
    prose = _prose(_shipped_from(tmp_path, ledger))
    assert "detox panel" not in prose and "the three-marker panel's own rule" in prose, "the page is written through `reader_text`, like every page the pipeline writes"


def test_the_structure_is_that_of_the_other_standalone_pages(page):
    class Outline(HTMLParser):
        def __init__(self) -> None:
            super().__init__()
            self.tags, self.headings, self.tables, self.regions = Counter(), [], 0, []
            self._in = None

        def handle_starttag(self, tag, attrs):
            a = dict(attrs)
            self.tags[tag] += 1
            if tag in ("h1", "h2", "h3"):
                self._in = tag
                self.headings.append([tag, ""])
            if tag == "table":
                self.tables += 1
            if tag == "div" and a.get("class") == "scroll":
                self.regions.append((a.get("tabindex"), a.get("role"), bool(a.get("aria-label"))))

        def handle_endtag(self, tag):
            self._in = None if tag == self._in else self._in

        def handle_data(self, data):
            if self._in:
                self.headings[-1][1] += data

    outline = Outline()
    outline.feed(page)
    assert outline.tags["h1"] == 1 and outline.tags["main"] == 1 and outline.tags["header"] == 1 and outline.tags["footer"] == 1
    levels = [int(h[0][1]) for h in outline.headings]
    assert levels[0] == 1 and all(b - a <= 1 for a, b in pairwise(levels)), "no heading level is skipped"
    assert [h[1] for h in outline.headings if h[0] == "h2"] == [
        "Before you read the numbers", "Reading the DNA file: agreement with public truth sets", "Genes that need special callers: CYP2D6 and the HLA types", "Published models and observed outcomes",
        "Polygenic scores measured on 1000 Genomes", "The change audit", "Every recorded miss", "Limits", "Where each record comes from"]
    assert outline.tables == len(outline.regions) and all(r == ("0", "region", True) for r in outline.regions), "every table sits in a keyboard-reachable named region"
    assert page.count("<caption>") == outline.tables and 'href="#truth-sets"' in page and 'id="truth-sets"' in page


def test_the_page_prints_light_from_a_dark_browser_and_reads_in_both_schemes(page):
    measure = _load("test_start_here_print_e33")._measure
    dark_print, light_print = measure(page, "print", "dark"), measure(page, "print", "light")
    assert dark_print["min"] >= 4.5 and dark_print["bodyBackground"] == [255, 255, 255], dark_print
    assert light_print["min"] >= 4.5 and light_print["bodyBackground"] == [255, 255, 255], light_print
    for scheme in ("light", "dark"):
        screen = measure(page, "screen", scheme)
        assert screen["min"] >= 4.5, (scheme, screen)


def test_the_page_is_written_through_the_boundary_and_the_run_knows_it(tmp_path):
    written = V.write_page(tmp_path)
    assert written == tmp_path / "validation.html" and written.read_text(encoding="utf-8").startswith("<!DOCTYPE html>")
    stage = (ROOT / "pipeline" / "stages" / "documents.py").read_text(encoding="utf-8")
    assert "from report.validation_page import write_page" in stage
    from report import run_index
    entry = run_index.CATALOG["validation.html"] if hasattr(run_index, "CATALOG") else None
    assert entry is None or entry.group == "start"
    assert privacy_guard.check(["validation.html"]) and privacy_guard.check(["out/validation.pdf"]), "a generated page name is refused by the guard, like every other"
