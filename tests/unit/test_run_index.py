# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The run index (2026-11-22): `report/run_index.py`, written by stage 29 (`pipeline/stages/summary.py`).

What is pinned here:

- the catalog describes every output the pipeline names (the golden record and the stages' quoted output names), so a new
  output without a description fails here;
- only files the emission ledger authorized under the run's folder are listed, each once; a report written outside the
  folder is counted and never named; a cache is neither;
- the main report is found by the run's own name for it, first on the page whatever the write order, and a PDF takes its
  page's entry; an unknown file is listed by name under "Other files";
- the page links by relative, encoded name and escapes every name; the partner records sit under their own heading;
- end to end, on the committed synthetic genome (`data/test_genome.txt`, not a person): the manifest lists exactly the files
  in the folder, every link on the page resolves, and neither file holds the folder's path or the input's name.

Synthetic inputs only.
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from report import run_index as ri

ROOT = Path(__file__).resolve().parents[2]
_OUTPUT_NAME = re.compile(r'"([a-z0-9_\-]+\.(?:html|json|txt|pdf))"')
_HREF = re.compile(r'href="([^"]+)"')


def _rec(path: Path, kind: str = "HTML_REPORT") -> SimpleNamespace:
    return SimpleNamespace(path=str(path), artifact_kind=kind)


def _touch(path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("x")
    return path


# ── the catalog ───────────────────────────────────────────────────────────────────────────────────────────────────────────

def _pipeline_output_names() -> set[str]:
    """The names `tests/structure/test_run_outputs_stay_private.py` reads: the golden record and the stages' quoted names."""
    from tools.dev import golden
    names = set(golden.read_record())
    for stage in (ROOT / "pipeline" / "stages").glob("*.py"):
        names |= set(_OUTPUT_NAME.findall(stage.read_text()))
    return names


def test_the_catalog_describes_every_output_the_pipeline_names():
    names = _pipeline_output_names()
    assert {"ancient_dna.html", "partner_export.json", "partner_summary.html", ri.INDEX_NAME, ri.MANIFEST_NAME} <= names
    undescribed = sorted(n for n in names if ri.entry_for(n, "report.html").group == "other")
    assert not undescribed, f"add these outputs to report/run_index.py CATALOG: {undescribed}"
    assert all(e.title and e.what and e.group in dict((g, h) for g, h, _ in ri.GROUPS) for e in ri.CATALOG.values())


def test_the_stage_writes_the_names_the_module_declares():
    text = (ROOT / "pipeline" / "stages" / "summary.py").read_text()
    assert f'"{ri.INDEX_NAME}"' in text and f'"{ri.MANIFEST_NAME}"' in text
    assert (ri.INDEX_NAME, ri.MANIFEST_NAME) == ("run_index.html", "run_manifest.json")


# ── what is listed ────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_only_files_the_run_wrote_under_its_folder_are_listed_each_once(tmp_path):
    run = tmp_path / "run"
    report, plan = _touch(run / "report.html"), _touch(run / "personalized_plan.html")
    nested = _touch(run / "pdf" / "report.pdf")
    _touch(run / "someone_elses_file.html")                                  # in the folder, but not written by this run
    away = _touch(tmp_path / "Desktop" / "report.pdf")
    cache = _touch(tmp_path / "cache" / "chunk.vcf.gz")
    records = [_rec(plan), _rec(report), _rec(report), _rec(nested, "PDF_REPORT"), _rec(run / "never_written.html"),
               _rec(away, "PDF_REPORT"), _rec(cache, "ANALYSIS_CACHE"), SimpleNamespace(path="", artifact_kind="")]
    outputs, elsewhere = ri.outputs_written(run, records)
    assert outputs == [("personalized_plan.html", "HTML_REPORT"), ("report.html", "HTML_REPORT"),
                       ("pdf/report.pdf", "PDF_REPORT")]
    assert elsewhere == 1                                                    # the Desktop PDF, counted; the cache, not


def test_working_files_in_the_folder_are_never_listed_and_a_diagnostic_data_file_is(tmp_path):
    """Found on a public VCF run (hu82E689, 2026-11-22): its one-sample view of a multi-sample VCF is written under the
    output folder, then deleted when the run ends, so the index linked a file that was gone. The first fix listed only
    report kinds and so dropped `variant_watch.json`, which is written as a run diagnostic and which later runs read."""
    run = tmp_path / "run"
    report = _touch(run / "report.html")
    view = _touch(run / ".single_sample_view" / "single_sample.vcf")
    hidden_page = _touch(run / ".scratch" / "page.html")
    slice_, cache = _touch(run / "slices" / "chr22.bam"), _touch(run / "cache" / "chunk.json")
    store, ref = _touch(run / "runstore" / "batch.json"), _touch(run / "ref" / "panel.tsv")
    watch = _touch(run / "variant_watch.json")
    away_diag = _touch(tmp_path / "dump" / "mt_inputs.json")
    records = [_rec(view, "GENOTYPE_INTERMEDIATE"), _rec(report), _rec(hidden_page), _rec(slice_, "ALIGNMENT_SLICE"),
               _rec(cache, "ANALYSIS_CACHE"), _rec(store, "INTERPRETATION_RUNSTORE"), _rec(ref, "REFERENCE_DATA"),
               _rec(watch, "RUN_DIAGNOSTIC"), _rec(away_diag, "RUN_DIAGNOSTIC")]
    assert ri.outputs_written(run, records) == ([("report.html", "HTML_REPORT"), ("variant_watch.json", "RUN_DIAGNOSTIC")], 0)


def test_a_folder_reached_through_a_symlink_still_matches(tmp_path):
    real = tmp_path / "real"
    page = _touch(real / "report.html")
    link = tmp_path / "link"
    link.symlink_to(real, target_is_directory=True)
    assert ri.outputs_written(link, [_rec(page)]) == ([("report.html", "HTML_REPORT")], 0)


def _manifest(names, main="report.html", elsewhere=0):
    return ri.build_manifest([(n, "HTML_REPORT") for n in names], main_report=main, elsewhere=elsewhere,
                             report_version="9.9.9", build="GENOMELENS-BUILD: abc1234 2026-01-01T00:00:00+00:00")


def test_the_main_report_is_found_by_its_own_name_and_comes_first():
    m = _manifest(["tier1_results.json", "partner_export.json", "my genome.html", "my genome.pdf", "ancient_dna.html"],
                  main="my genome.html")
    rows = m["outputs"]
    assert [r["name"] for r in rows][:2] == ["my genome.html", "my genome.pdf"]
    assert rows[0]["title"] == "Main report" and rows[1]["title"] == "Main report (PDF)"
    assert [r["name"] for r in rows][-2:] == [ri.INDEX_NAME, ri.MANIFEST_NAME]        # the two files of this stage, last
    assert m["main_report"] == "my genome.html" and m["manifest_version"] == ri.MANIFEST_VERSION


def test_the_order_does_not_depend_on_the_write_order():
    names = ["partner_summary.html", "economics.html", "report.html", "supplements.html", "tier1_results.json"]
    assert _manifest(names) == _manifest(list(reversed(names)))


def test_a_pdf_takes_its_pages_entry_and_an_unknown_file_is_listed_by_name():
    rows = {r["name"]: r for r in _manifest(["economic_report.pdf", "notes-from-a-new-stage.json"])["outputs"]}
    assert rows["economic_report.pdf"]["title"] == "Economic report (PDF)" and rows["economic_report.pdf"]["group"] == "economics"
    assert rows["notes-from-a-new-stage.json"]["group"] == "other"
    assert rows["notes-from-a-new-stage.json"]["title"] == "notes-from-a-new-stage.json"


# ── the page ──────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_the_page_links_by_relative_encoded_name_and_escapes_every_name():
    page = ri.render_index_html(_manifest(["report.html", "a b&<c>.html", "pdf/report.pdf"]))
    hrefs = _HREF.findall(page)
    assert "a%20b%26%3Cc%3E.html" in hrefs and "pdf/report.pdf" in hrefs
    assert all(not h.startswith(("/", "http:", "https:", "file:")) for h in hrefs)
    assert "<c>" not in page and "a b&amp;&lt;c&gt;.html" in page


def test_the_partner_records_sit_under_their_own_heading_with_what_they_are():
    page = ri.render_index_html(_manifest(["report.html", "partner_export.json", "partner_summary.html"]))
    partner = page.split("<h2>Partner records</h2>", 1)[1].split("</section>", 1)[0]
    assert 'href="partner_export.json"' in partner and 'href="partner_summary.html"' in partner
    assert "No report links them" in partner and "genomelens_partner_v1" in partner
    assert page.count('href="partner_') == 2


def test_files_written_elsewhere_are_counted_on_the_page_never_named():
    page = ri.render_index_html(_manifest(["report.html"], elsewhere=2))
    assert "2 more files went outside this folder" in page and "Desktop" not in page


# ── end to end: the synthetic genome ──────────────────────────────────────────────────────────────────────────────────────

@pytest.fixture(scope="module")
def synthetic_run(tmp_path_factory) -> Path:
    """The committed synthetic genome through `analyze.py --no-ai` into a fresh folder; the console goes to a pipe, not the
    folder, so every file in it is one the run wrote."""
    out = tmp_path_factory.mktemp("run_index") / "run"
    out.mkdir()
    done = subprocess.run([sys.executable, "analyze.py", "data/test_genome.txt", "--no-ai", "--output",
                           str(out / "report.html")], cwd=ROOT, capture_output=True, text=True, timeout=900)
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-3000:]
    assert "Every file from this run:" in done.stdout
    return out


def test_the_manifest_lists_exactly_the_files_the_run_wrote(synthetic_run):
    manifest = json.loads((synthetic_run / ri.MANIFEST_NAME).read_text())
    on_disk = sorted(p.relative_to(synthetic_run).as_posix() for p in synthetic_run.rglob("*") if p.is_file())
    listed = [r["name"] for r in manifest["outputs"]]
    assert sorted(listed) == on_disk
    assert listed[0] == "report.html" and manifest["main_report"] == "report.html"
    assert {"ancient_dna.html", "partner_export.json", "partner_summary.html", ri.INDEX_NAME, ri.MANIFEST_NAME} <= set(listed)
    assert not [r for r in manifest["outputs"] if r["group"] == "other"]
    assert manifest["files_written_outside_this_folder"] == 0
    assert manifest["build"].startswith("GENOMELENS-BUILD: ") and set(manifest) == {
        "manifest_version", "report_version", "build", "main_report", "outputs", "files_written_outside_this_folder"}


def test_every_link_on_the_index_page_resolves(synthetic_run):
    page = (synthetic_run / ri.INDEX_NAME).read_text()
    from urllib.parse import unquote
    hrefs = _HREF.findall(page)
    assert len(hrefs) == len(json.loads((synthetic_run / ri.MANIFEST_NAME).read_text())["outputs"])
    assert all((synthetic_run / unquote(h)).is_file() for h in hrefs)
    assert "GENOMELENS-BUILD:" in page                                       # stamped like every page


def test_neither_file_holds_the_folders_path_or_the_inputs_name(synthetic_run):
    for name in (ri.INDEX_NAME, ri.MANIFEST_NAME):
        text = (synthetic_run / name).read_text()
        assert str(synthetic_run) not in text and str(synthetic_run.resolve()) not in text
        assert "test_genome" not in text and "/Users/" not in text
