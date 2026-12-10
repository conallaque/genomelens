# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The plain-language start-here page (`report/start_here.py`, D12) and the reading-level estimate it is held to
(`report/reading_level.py`). Synthetic run folders only."""
from __future__ import annotations

import json
import re

import pytest

from core import artifact_emission as ae
from report import reading_level as R
from report import start_here as S


@pytest.fixture(autouse=True)
def _emission_state_is_not_left_behind():
    """`write` may establish the emission boundary for its process; no test leaves that behind for another."""
    ae.reset()
    yield
    ae.reset()

# ── the reading-level estimate ───────────────────────────────────────────────


@pytest.mark.parametrize("word, count", [("cat", 1), ("gene", 1), ("genes", 1), ("called", 1), ("tested", 2),
                                         ("variant", 2), ("table", 2), ("doctor", 2), ("pharmacist", 3),
                                         ("counselor", 3), ("significance", 4), ("", 0), ("42", 0)])
def test_syllables_follow_the_rule_of_thumb(word, count):
    assert R.syllables(word) == count


def test_an_easy_sentence_scores_a_known_grade_and_a_hard_one_scores_high():
    easy = R.measure("The cat sat on the mat. The dog ran to the park.")
    assert easy.words == 12 and easy.sentences == 2 and easy.grade == pytest.approx(-1.45, abs=0.05)
    hard = R.measure("Pharmacogenomic phenotypes derived from consumer genotyping arrays necessitate confirmatory clinical "
                     "laboratory verification before any therapeutic modification is contemplated by prescribing clinicians.")
    assert hard.grade > 20 and hard.ease < 0 and hard.misses()


def test_headings_and_list_items_count_as_sentences_of_their_own_and_inline_tags_do_not_break_one():
    page = ("<h1>Start here</h1><p>Your report is a <a href='x'>screening</a> tool. It is not a diagnosis.</p>"
            "<ul><li>Talk to a doctor</li><li>Bring this page</li></ul>")
    assert R.visible_text(page).splitlines() == ["Start here", "Your report is a screening tool. It is not a diagnosis.",
                                                 "Talk to a doctor", "Bring this page"]
    assert R.measure_html(page).sentences == 5


def test_script_style_comments_and_entities_are_handled():
    page = "<style>p{color:red}</style><script>var x = 'Not text. At all.';</script><!-- hidden. --><p>Fish &amp; chips.</p>"
    assert R.visible_text(page) == "Fish & chips."


def test_numbers_are_not_words_and_empty_text_is_grade_zero():
    assert R.measure("1 2 3 4. 5 6 7.").words == 0
    empty = R.measure("")
    assert (empty.words, empty.grade) == (0, 0.0)


def test_misses_name_each_target_that_fails_and_long_sentences_are_found():
    long_one = "Word " + " ".join(["word"] * 39) + "."
    level = R.measure(long_one)
    assert any("longest sentence" in m for m in level.misses()) and any("average sentence" in m for m in level.misses())
    assert R.long_sentences(f"Short one. {long_one}", 28) == [long_one]
    assert R.measure("The cat sat on the mat.").misses() == []


# ── facts from a run folder ──────────────────────────────────────────────────

def _tier1(**over) -> dict:
    data = {"qc_grade": "Fair", "total_matched": 26, "generated": "2026-11-23",
            "variants": [
                {"gene": "APOE", "variant_name": "E4 allele (rs429358)", "my_genotype": "TC", "significance": "high",
                 "risk_copies": 1, "rsid": "rs429358"},
                {"gene": "HFE", "variant_name": "H63D", "my_genotype": "CG", "significance": "high", "risk_copies": 1,
                 "rsid": "rs1799945"},
                {"gene": "MTHFR", "variant_name": "C677T", "my_genotype": "CT", "significance": "low", "risk_copies": 1,
                 "rsid": "rs1801133"},
                {"gene": "COMT", "variant_name": "Val158Met", "my_genotype": "AG", "significance": "moderate",
                 "risk_copies": 2},
                {"gene": "F5", "variant_name": "an insertion", "my_genotype": "--", "significance": "moderate",
                 "risk_copies": None, "unresolved": True},
            ],
            "pgx_summary": {"CYP2D6": {"indeterminate": True, "phenotype": "Indeterminate"},
                            "CYP2C19": {"indeterminate": False, "phenotype": "Intermediate Metabolizer"},
                            "SLCO1B1": {"indeterminate": True}}}
    data.update(over)
    return data


def _run(tmp_path, tier1: dict | None = None, sections: tuple[str, ...] = ("key-findings", "quality-control",
                                                                       "pharmacogenomics", "counseling-triggers")):
    (tmp_path / "tier1_results.json").write_text(json.dumps(tier1 if tier1 is not None else _tier1()))
    if sections:
        (tmp_path / "report.html").write_text("<html>" + "".join(f'<section id="{s}"><h2>x</h2></section>'
                                                                 for s in sections) + "</html>")
    return tmp_path


def test_facts_count_what_the_report_holds(tmp_path):
    f = S.facts_from_run(_run(tmp_path))
    assert (f.grade, f.matched, f.generated) == ("Fair", 26, "2026-11-23")
    assert [v["gene"] for v in f.high] == ["APOE", "HFE"] and (f.moderate, f.low, f.unresolved) == (1, 1, 1)
    assert f.genes_read == ["CYP2C19"] and f.genes_unread == ["CYP2D6", "SLCO1B1"]
    assert f.sections == {"key-findings", "quality-control", "pharmacogenomics", "counseling-triggers"}


def test_a_run_without_tier1_results_is_refused_plainly(tmp_path, capsys):
    with pytest.raises(FileNotFoundError, match="tier-1 results"):
        S.facts_from_run(tmp_path)
    assert S.main([str(tmp_path)]) == 2 and "error:" in capsys.readouterr().out


def test_a_run_without_a_report_still_gets_a_page_with_no_links(tmp_path):
    page = S.render(S.facts_from_run(_run(tmp_path, sections=())))
    assert "href=" not in page.replace('href="#steps"', "")
    assert "Where to find things" not in page


# ── the page ─────────────────────────────────────────────────────────────────

def _page(tmp_path, **kw) -> str:
    return S.render(S.facts_from_run(_run(tmp_path, **kw)))


def test_the_page_says_the_safety_things_first_and_in_this_order(tmp_path):
    text = R.visible_text(_page(tmp_path))
    order = ["Before you read anything", "It is not a diagnosis", "Do not start, stop or change a medicine",
             "Your report in four numbers", "What to do first", "Words you will see", "What this report cannot tell you",
             "Your privacy"]
    positions = [text.index(s) for s in order]
    assert positions == sorted(positions)


def test_four_steps_each_pointing_to_a_clinician_where_a_finding_calls_for_one(tmp_path):
    page = _page(tmp_path)
    steps = re.findall(r"<li><h3>(.*?)</h3><p>(.*?)</p></li>", page, flags=re.S)
    assert [t for t, _b in steps] == ["Check how well your file was read", "Look at the high-significance findings",
                                      "Check your medicines", "Read the rest when you are ready"]
    assert "Ask a doctor or a genetic counselor" in steps[1][1] and "pharmacist or doctor" in steps[2][1]
    assert "Do not change a dose on your own" in steps[2][1]


def test_a_weak_file_sends_the_reader_to_data_quality_first_and_a_good_one_does_not(tmp_path):
    weak = _page(tmp_path, tier1=_tier1(qc_grade="Limited"))
    assert "first. A weak read can hide results." in weak
    good_dir = tmp_path / "good"
    good_dir.mkdir()
    good = _page(good_dir, tier1=_tier1(qc_grade="Excellent"))
    assert "A weak read can hide results" not in good and "Have a look before you rely on a result" in good


def test_zero_is_said_to_be_zero(tmp_path):
    none = _tier1(variants=[], pgx_summary={})
    page = _page(tmp_path, tier1=none)
    assert "No finding is marked high significance." in page
    assert "No medicine-related gene could be read well in this file." in page
    assert "The report read" not in page


def test_links_go_only_to_sections_the_report_has(tmp_path):
    page = _page(tmp_path, sections=("key-findings", "methodology"))
    hrefs = set(re.findall(r'href="report\.html#([a-z-]+)"', page))
    assert hrefs == {"key-findings", "methodology"}
    assert "reasons to see a specialist" in page and 'href="report.html#counseling-triggers"' not in page


def test_everything_that_comes_from_the_run_is_escaped(tmp_path):
    t = _tier1(qc_grade="<b>x</b>", generated="2026-11-23<script>")
    t["variants"][0]["gene"] = "<script>alert(1)</script>"
    page = _page(tmp_path, tier1=t)
    assert "<script" not in page and "<b>x</b>" not in page
    assert "&lt;script&gt;alert(1)&lt;/script&gt;" in page


def test_the_page_loads_nothing_from_the_web_and_runs_no_script(tmp_path):
    page = _page(tmp_path)
    assert not re.search(r"https?://|src=|url\(|@import|<script|<link|<img|<iframe", page, flags=re.I)
    assert page.count("<h1>") == 1 and '<html lang="en">' in page and "color-scheme:light dark" in page
    assert 'href="#steps"' in page and 'id="steps"' in page


def test_no_figure_appears_that_the_report_does_not_hold(tmp_path):
    """The page adds no number: every figure on it is a count of something the facts list."""
    facts = S.facts_from_run(_run(tmp_path))
    text = R.visible_text(S.render(facts))
    nr, nu = len(facts.genes_read), len(facts.genes_unread)
    genes = {v["gene"] for v in facts.high}
    allowed = {str(len(facts.high)), str(nr), str(nu), str(nr + nu), str(nu + facts.unresolved), "1", "2", "3", "4",
               str(max(0, len(genes) - S.GENES_SHOWN))}
    numbers = set(re.findall(r"\b\d+\b", text))
    # "1 2 3 4" are the four numbered steps and the words "four numbers" come as words; the dates are not in the body
    assert numbers - {"2026", "11", "23"} <= allowed, numbers


def test_rendering_is_deterministic_and_writing_adds_one_file_and_changes_none(tmp_path):
    run = _run(tmp_path)
    (run / "report.html").write_text((run / "report.html").read_text() + "<!-- keep -->")
    (run / "emergency_card.html").write_text("<p>card</p>")
    before = {p.name: p.read_bytes() for p in run.iterdir()}
    out = S.write_page(run)
    after = {p.name: p.read_bytes() for p in run.iterdir()}
    assert out.name == "start_here.html"
    assert set(after) - set(before) == {"start_here.html"}
    assert all(after[k] == v for k, v in before.items()), "no existing file changed"
    assert S.render(S.facts_from_run(run)) == S.render(S.facts_from_run(run))


# ── the reading-level target holds in every branch of the wording ────────────

GRADES = ["Excellent", "Good", "Fair", "Limited", ""]


@pytest.mark.parametrize("grade", GRADES)
@pytest.mark.parametrize("n_high", [0, 1, 13])
@pytest.mark.parametrize("genes", [(0, 0), (3, 0), (0, 4), (2, 9)])
@pytest.mark.parametrize("with_sections", [True, False])
def test_every_branch_of_the_page_meets_the_reading_targets(grade, n_high, genes, with_sections, tmp_path):
    names = ["APOE", "ARMS2", "CFH", "COMT", "CYP2C19", "CYP2D6", "HFE", "LCT", "MC1R", "PTPN22", "SLCO1B1", "TCF7L2", "F5"]
    variants = [{"gene": names[i % len(names)], "variant_name": f"v{i}", "my_genotype": "AG", "significance": "high",
                 "risk_copies": 1} for i in range(n_high)]
    pgx = {f"G{i}": {"indeterminate": False} for i in range(genes[0])} | {f"U{i}": {"indeterminate": True}
                                                                           for i in range(genes[1])}
    t = _tier1(qc_grade=grade, variants=variants, pgx_summary=pgx)
    secs = tuple(s for s, _t, _l in S.WHERE) if with_sections else ()
    level = R.measure_html(_page(tmp_path, tier1=t, sections=secs))
    assert level.misses() == [], (level.misses(), level.as_dict())


def test_the_page_is_easier_to_read_than_the_main_report_it_sits_beside(tmp_path):
    """The point of the page. The target numbers are in `reading_level.TARGETS`; the main report's prose is far above them."""
    page = R.measure_html(_page(tmp_path))
    hard = R.measure("The pharmacogenomic phenotype was inferred from a partial haplotype call and carries low confidence "
                     "because several defining variants were not typed on this array, so treat it as provisional.")
    assert page.grade <= R.TARGETS["grade_max"] < hard.grade


# ── the page is written through the emission boundary ────────────────────────

def test_the_page_is_written_through_the_boundary_and_recorded(tmp_path):
    out = S.write_page(_run(tmp_path))
    records = [r for r in ae.emission_records() if r.writer_id == "report.start_here"]
    assert len(records) == 1 and records[0].artifact_kind == "HTML_REPORT" and records[0].path == str(out.resolve())
    assert records[0].trust == "DECLARED_PRIVATE_ROOT" and records[0].sensitivity == "MAY_CONTAIN_GENOMIC_OR_HEALTH"


def test_a_destination_outside_the_run_folder_is_attested_only_when_named(tmp_path, monkeypatch):
    seen = []
    real = S.emit_text

    def spy(dest, text, **kw):
        seen.append(kw.get("attested_export"))
        return real(dest, text, **kw)
    monkeypatch.setattr(S, "emit_text", spy)
    run = _sub(tmp_path, "run")
    _run(run)
    shared = _sub(tmp_path, "shared")
    assert S.write_page(run).exists() and S.write_page(run, out=run / "inside.html").exists()
    assert S.write_page(run, out=shared / "mine.html").exists()
    assert seen == [False, False, True]


def _sub(tmp_path, name):
    folder = tmp_path / name
    folder.mkdir()
    return folder


def test_the_command_reports_a_refusal_instead_of_raising_a_base_exception(tmp_path, capsys, monkeypatch):
    run = _run(tmp_path)

    def _refuse(*a, **k):
        raise ae.EmissionDenied(ae.DenialGround.EMPTY_DESTINATION, "a refusal, in words")
    monkeypatch.setattr(S, "emit_text", _refuse)
    assert S.main([str(run)]) == 3
    assert "not written: " in capsys.readouterr().out


def test_the_emission_audit_finds_no_raw_write_in_the_new_modules():
    sites = ae.discover_write_sites()
    mine = [b for b in sites["bypasses"] if b["file"] in ("report/start_here.py", "report/reading_level.py")]
    assert mine == []


def test_the_second_step_names_a_few_genes_and_counts_the_rest(tmp_path):
    many = _tier1(variants=[{"gene": f"GENE{i:02d}", "variant_name": "v", "my_genotype": "AG", "significance": "high",
                             "risk_copies": 1} for i in range(10)])
    page = _page(tmp_path, tier1=many)
    assert "The genes include GENE00, GENE01, GENE02, GENE03, GENE04, GENE05, and 4 more." in page
    few = _tier1()
    other = _sub(tmp_path, "few")
    assert "The genes include APOE, HFE." in _page(other, tier1=few)


# ── E-450: the count of findings is the report's own ─────────────────────────

def _finding(gene, name, copies, sig="high"):
    return {"rsid": f"rs-{gene}-{name}".replace(" ", "_"), "gene": gene, "variant_name": name, "category": "Cardiovascular",
            "my_genotype": "AG", "risk_copies": copies, "significance": sig, "summary": "a summary"}


#: the synthetic chip's 13 rows ranked high (E-450): nine the person carries, and four the report lists in neither its tile nor Key findings,
#: because no copy of the risk allele is carried (APOE rs7412 CC, HFE GG, CFH TT) or the locus could not be assessed (CYP2D6)
CARRIED = [_finding(g, f"{g} variant", c) for g, c in (("F5", 1), ("F2", 1), ("MTHFR", 2), ("COMT", 1), ("LPA", 1), ("PCSK9", 1),
                                                     ("ABCA4", 1), ("TCF7L2", 2), ("CFTR", 1))]
NOT_CARRIED = [_finding("APOE", "rs7412", 0), _finding("HFE", "C282Y", 0), _finding("CYP2D6", "*4", None), _finding("CFH", "Y402H", 0)]


def test_only_a_ranked_variant_the_person_carries_counts_as_a_finding(tmp_path):
    rows = CARRIED + NOT_CARRIED + [_finding("X", "carried", 1, "moderate"), _finding("X", "clear", 0, "moderate"),
                                    _finding("Y", "carried", 2, "low"), _finding("Y", "unassessed", None, "low")]
    f = S.facts_from_run(_run(tmp_path, _tier1(variants=rows)))
    assert [v["gene"] for v in f.high] == [r["gene"] for r in CARRIED], "nine, not thirteen"
    assert (f.moderate, f.low) == (1, 1)
    text = R.visible_text(S.render(f))
    assert "9 findings are marked high significance. They are listed under Key findings at a glance" in text
    assert "13" not in text and S.tiles(f)[1][0] == "9"


def test_a_ranked_variant_nobody_carries_is_not_a_finding_on_the_page_either(tmp_path):
    f = S.facts_from_run(_run(tmp_path, _tier1(variants=NOT_CARRIED)))
    assert f.high == []
    text = R.visible_text(S.render(f))
    assert "No finding is marked high significance." in text and "findings are marked" not in text and S.tiles(f)[1][0] == "0"


def test_the_page_and_the_report_count_the_same_findings_from_the_same_rows(tmp_path):
    """The two counts were written apart and drifted (13 against 9, under the same words). The report's own step makes its figure and its Key
    findings list from these rows; the page must hold the same ones."""
    from report import assemble
    rows = CARRIED + NOT_CARRIED
    ctx = assemble.ReportContext({"tier1_results": rows, "dna_filepath": "sample.txt", "apoe_genotype": None})
    assemble._step_categories(ctx)
    page = S.facts_from_run(_run(tmp_path, _tier1(variants=rows)))
    assert len(page.high) == ctx.high_count == len(ctx.high_risk_list) == 9
    assert (sorted((v["gene"], v["name"]) for v in page.high)
            == sorted((r["gene"], r["variant_name"]) for r in ctx.high_risk_list))
    assert "<strong>9 high-significance variant findings:</strong>" in assemble._key_findings(ctx)


def test_a_dosage_of_the_wrong_kind_stops_the_page_and_is_not_counted_as_none(tmp_path):
    """The report refuses it (a producer defect, `report.dosage`); a page that counted it as zero would say less than the report does."""
    bad = _finding("F5", "variant", 1)
    bad["risk_copies"] = "1"
    with pytest.raises(TypeError, match="risk_copies must be an int or None"):
        S.facts_from_run(_run(tmp_path, _tier1(variants=[bad])))
