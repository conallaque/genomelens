# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The run index: one page linking every file a run wrote, and the same list as a manifest for programs.

Layer: L3 rendering. Stage 29 (`pipeline/stages/summary.py`) writes `run_index.html` and `run_manifest.json` beside the
main report once every other stage has written its files. A run writes up to some thirty files into one folder, and the
main report links only some of them: the ancient-DNA page and the two partner records, for instance, are linked from no
report on purpose. This page is where all of them can be found.

WHAT IT LISTS. The files this process's emission ledger (`core/artifact_emission.py`) authorized under the run's output
folder and that exist there, in the order they were written, never a listing of the folder: an output path can point at
a folder that holds other things, such as the Desktop, and this page names none of them. A file written outside the
folder (a PDF copied to the Desktop) is counted, never named, and no absolute path is written. A file that something
other than the pipeline put in the folder (the local web page's `run.log`) is not listed. A write that failed after its
destination was authorized leaves an older file of the same name in place; that file carries its own build marker
(`core/build_stamp.py`), which is how a reader tells it is old.

WHAT IT SAYS ABOUT EACH FILE. A title, a group and one line from `CATALOG`, which names every output the pipeline writes
(`tests/unit/test_run_index.py` checks it against the golden record and the stages' own output names). The main report
is found by the run's output path, whatever `--output` named it. A PDF takes its page's entry. Anything else is listed
under "Other files", by name.

THE PARTNER RECORDS. `partner_export.json`, `partner_export_v2.json` and `partner_summary.html` are listed under their own heading, which says
what they are: no report, economics page or payload links them, and this index is not a report.

Nothing here is a finding: the page and the manifest hold file names, fixed descriptions, the report version and the
build marker. Both are still written beside the reports and kept out of git like them.
"""
from __future__ import annotations

import html
from collections.abc import Iterable
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

INDEX_NAME = "run_index.html"
MANIFEST_NAME = "run_manifest.json"
#: The manifest's format: its name and a minor version, as the partner contract spells its own.
MANIFEST_VERSION = "genomelens_run_manifest_v1.0"


@dataclass(frozen=True)
class Entry:
    group: str
    title: str
    what: str


#: (group, heading, note), in the order the page shows them.
GROUPS: tuple[tuple[str, str, str], ...] = (
    ("start", "Start here", ""),
    ("economics", "Economics", ""),
    ("wellness", "Wellness and labs", ""),
    ("ancestry", "Ancestry", ""),
    ("data", "Data files", "Machine-readable results, for programs rather than for reading."),
    ("partner", "Partner records",
     "Kept apart from the reports: the versioned partner contract (genomelens_partner_v1 and v2) and an internal render of the "
     "partner model. No report links them, and nothing in them is added to the reports."),
    ("other", "Other files", "Files this run wrote that have no description here yet."),
    ("run", "About this list", ""),
)

#: The entry of the main report, whatever `--output` named it.
MAIN_REPORT = Entry("start", "Main report",
                    "Every finding, section by section, ending in a plain-language plan of what to do first.")

#: Every file the pipeline writes beside the main report, by name.
CATALOG: dict[str, Entry] = {
    "start_here.html": Entry("start", "Start here",
                             "Where to begin, in plain words: what the reports are, the numbers worth knowing and what to do first."),
    "personalized_plan.html": Entry("start", "Personalized plan",
                                    "The findings that call for action, gathered into one plan."),
    "emergency_card.html": Entry("start", "Emergency card",
                                 "One printable page with only the findings an emergency clinician needs."),
    "pgx_wallet_card.html": Entry("start", "Medicine wallet card",
                                  "A card to print, cut out and show a pharmacist: the medicines this genome informs, each with its evidence level."),
    "pgx_pharmacist_list.html": Entry("start", "Medicine list for a pharmacist",
                                      "One printable page: each gene read, each medicine as labeled and the strength of the evidence behind it."),
    "clinician_packet.html": Entry("start", "Clinician hand-off packet",
                                   "The medicine list, the wallet card, the coverage and the top findings in one printable document."),
    "narrative_report.html": Entry("start", "Narrative report", "The findings told as one narrative by the local model."),
    "carrier_report.html": Entry("start", "Family-planning carrier report",
                                 "Carrier findings for family planning, ordered by severity."),
    "genome_comparison.html": Entry("start", "Genome comparison", "This genome compared with a second one."),
    "validation.html": Entry("start", "How well each part works",
                             "What the program was measured against, how each part did, and every comparison that came out wrong."),
    "economic_report.html": Entry("economics", "Economic report", "The six-page economic report."),
    "economics-findings-first.html": Entry("economics", "Findings first",
                                           "The findings and what each is worth, before the cost-effectiveness detail."),
    "economics.html": Entry("economics", "Economics", "The consolidated economics page."),
    "economic_analysis.html": Entry("economics", "Economic model record", "The economic report's full model record."),
    "economic_genomics_summary.html": Entry("economics", "Genomics summary edition",
                                            "The economic report, written for a genomics reader."),
    "economic_heor_dossier.html": Entry("economics", "Health-economics dossier edition",
                                        "The economic report, written for a health-economics reviewer."),
    "economic_payer_brief.html": Entry("economics", "Payer brief edition", "The economic report, written for a payer."),
    "economics-public.html": Entry("economics", "Public economics page",
                                   "The economics page in the form used for a public research genome."),
    "uncertainty.html": Entry("economics", "Uncertainty", "How sure each economic figure is, and what moves it."),
    "supplements.html": Entry("wellness", "Supplements", "Supplement guidance from the genome and any lab panel."),
    "nutrition.html": Entry("wellness", "Nutrition", "Nutrition guidance from the genome."),
    "exercise.html": Entry("wellness", "Exercise", "Exercise guidance from the genome."),
    "longevity.html": Entry("wellness", "Longevity plan", "The nutrition and exercise guidance as one plan."),
    "bloodwork.html": Entry("wellness", "Blood work", "The lab panel read beside the genome."),
    "ancient_dna.html": Entry("ancestry", "Ancient DNA",
                              "A for-fun comparison with Viking-age and Celtic-speaking Iron Age genomes; never priced."),
    "tier1_results.json": Entry("data", "Matched variants", "Every curated variant this genome matched."),
    "economics-payload.json": Entry("data", "Economic result", "The structured economic result."),
    "economics-reconciliation.txt": Entry("data", "Economic reconciliation", "How the economic totals reconcile."),
    "allergy.json": Entry("data", "Allergy result", "The allergy assessment."),
    "keratoconus.json": Entry("data", "Keratoconus result", "The keratoconus assessment."),
    "gene_detection.json": Entry("data", "Gene detection result", "The gene-detection screen's full result."),
    "variant_watch.json": Entry("data", "Variant watch",
                                "A dated snapshot of the classified variants found, to compare when ClinVar changes."),
    "changelog.json": Entry("data", "Changes since the earlier run", "What changed since the run it was compared with."),
    "fhir_bundle.json": Entry("data", "FHIR bundle", "The findings as an HL7 FHIR R4 bundle, for a health record."),
    "partner_export.json": Entry("partner", "Partner contract export",
                                 "This run's decisions in the versioned partner contract: no genotype, rsID or file name."),
    "partner_export_v2.json": Entry("partner", "Partner contract export, version 2",
                                    "The same decisions in version 2.0 of the partner contract, with the other clinical decisions and the carrier "
                                    "decisions added: no genotype, rsID or file name."),
    "partner_summary.html": Entry("partner", "Partner summary",
                                  "An internal render of the partner model, labeled as a separate model surface."),
    INDEX_NAME: Entry("run", "This page", "Every file this run wrote."),
    MANIFEST_NAME: Entry("run", "Output manifest", "The list on this page, for programs."),
}


def entry_for(name: str, main_report: str, report_mode: str = "comprehensive") -> Entry:
    """What the index says about one file: the main report by the run's own name for it, a PDF by its page.

    A main report that is not the comprehensive one says so in its line (external review, 2026-11-24, P1-4), PDF included."""
    from core.report_modes import NOTES
    note = NOTES.get(report_mode, "")
    if name == main_report:
        return replace(MAIN_REPORT, what=f"{MAIN_REPORT.what} {note}".strip()) if note else MAIN_REPORT
    if name in CATALOG:
        return CATALOG[name]
    stem, dot, ext = name.rpartition(".")
    if dot and ext.lower() == "pdf":
        page = f"{stem}.html"
        base = (replace(MAIN_REPORT, what=f"{MAIN_REPORT.what} {note}".strip()) if note else MAIN_REPORT) \
            if page == main_report else CATALOG.get(page)
        if base is not None:
            return Entry(base.group, f"{base.title} (PDF)", base.what)
    return Entry("other", name, "")


def outputs_written(output_dir: Path | str, records: Iterable[Any]) -> tuple[list[tuple[str, str]], int]:
    """([(name relative to the folder, artifact kind)] in write order, how many files went outside the folder).

    `records` are the emission ledger's rows (`core.artifact_emission.emission_records()`). A row counts when its file
    exists; a path authorized twice is listed once, where it was first written. A working file is never listed, even
    inside the folder: a genotype intermediate, an alignment slice, a cache, the interpretation run store or reference
    data (`_WORKING_KINDS`), and anything under a hidden folder (a VCF run's `.single_sample_view/`, which the run deletes
    once it ends). A file written as a run diagnostic stays listed: `variant_watch.json` is one, and later runs read it.
    A file outside the folder is counted, not named, and only when it is a report or a data file (`_REPORT_KINDS`)."""
    root = Path(output_dir).expanduser().resolve()
    inside: dict[str, str] = {}
    outside: set[str] = set()
    for r in records:
        path = Path(str(getattr(r, "path", "") or ""))
        kind = str(getattr(r, "artifact_kind", "") or "")
        if not str(path) or kind in _WORKING_KINDS or not path.is_file():
            continue
        try:
            name = path.resolve().relative_to(root).as_posix()
        except ValueError:
            if kind in _REPORT_KINDS:
                outside.add(str(path))
            continue
        if any(part.startswith(".") for part in name.split("/")):
            continue
        inside.setdefault(name, kind)
    return list(inside.items()), len(outside)


#: Kinds that are working files, never listed wherever they are written.
_WORKING_KINDS = frozenset({"GENOTYPE_INTERMEDIATE", "ALIGNMENT_SLICE", "ANALYSIS_CACHE", "INTERPRETATION_RUNSTORE",
                            "REFERENCE_DATA"})
#: Kinds counted when written outside the folder: outputs a reader would open (not diagnostic captures).
_REPORT_KINDS = frozenset({"HTML_REPORT", "JSON_PAYLOAD", "PDF_REPORT", "TEXT_RECONCILIATION", "TABULAR_EXPORT",
                           "CLINICAL_INTERCHANGE"})


def build_manifest(outputs: list[tuple[str, str]], *, main_report: str, elsewhere: int, report_version: str,
                   build: str, report_mode: str = "comprehensive") -> dict[str, Any]:
    """The manifest: every file listed, with its group, title and description, then this page and the manifest itself.

    `build` is the build marker (`core.build_stamp.build_stamp()["marker"]`) as one string; nothing else derived from the
    commit or the clock is written, so two runs of the same code differ only where the golden record blanks them."""
    kinds = dict(outputs)
    kinds.setdefault(INDEX_NAME, "HTML_REPORT")
    kinds.setdefault(MANIFEST_NAME, "JSON_PAYLOAD")
    rows = []
    for name in sorted(kinds, key=lambda n: _order(n, main_report)):
        e = entry_for(name, main_report, report_mode)
        rows.append({"name": name, "group": e.group, "title": e.title, "description": e.what,
                     "kind": kinds.get(name, "")})
    return {"manifest_version": MANIFEST_VERSION, "report_version": report_version, "build": build,
            "main_report": main_report, "outputs": rows, "files_written_outside_this_folder": int(elsewhere)}


_GROUP_ORDER = {key: i for i, (key, _h, _n) in enumerate(GROUPS)}
_CATALOG_ORDER = {name: i for i, name in enumerate(CATALOG)}


def _order(name: str, main_report: str) -> tuple[int, float, str]:
    """Group order, then the main report, then the catalog's order with each PDF after its page, then unknown names by name
    (the same order on every run, whatever order the stages wrote in)."""
    stem, dot, ext = name.rpartition(".")
    page = f"{stem}.html" if dot and ext.lower() == "pdf" else name
    pdf = 0.5 if page != name else 0.0
    if page == main_report:
        rank = -1.0 + pdf
    elif page in _CATALOG_ORDER:
        rank = _CATALOG_ORDER[page] + pdf
    else:
        rank = float(len(_CATALOG_ORDER))
    return _GROUP_ORDER.get(entry_for(name, main_report).group, len(GROUPS)), rank, name


_CSS = """
:root{--ink:#1f2933;--muted:#5b6876;--rule:#d9dee5;--accent:#1f5f8b;--band:#f4f6f8}
*{box-sizing:border-box}
body{max-width:920px;margin:0 auto;padding:32px 20px 48px;background:#fff;color:var(--ink);
     font:16px/1.5 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif}
h1{font-size:26px;margin:0 0 4px}
.lede{color:var(--muted);margin:0 0 24px}
section{margin:0 0 22px}
h2{font-size:15px;letter-spacing:.04em;text-transform:uppercase;color:var(--muted);margin:0 0 6px;
   border-bottom:1px solid var(--rule);padding-bottom:4px}
.note{color:var(--muted);font-size:14px;margin:4px 0 8px}
ul{list-style:none;margin:0;padding:0}
li{display:grid;grid-template-columns:minmax(180px,260px) 1fr;gap:12px;padding:7px 0;border-bottom:1px solid var(--band)}
li a{color:var(--accent);font-weight:600;text-decoration:none;overflow-wrap:anywhere}
li a:hover{text-decoration:underline}
.file{display:block;color:var(--muted);font:12px/1.4 ui-monospace,Menlo,monospace;overflow-wrap:anywhere}
.what{color:var(--ink)}
@media (max-width:600px){li{grid-template-columns:1fr;gap:2px}}
"""


def render_index_html(manifest: dict[str, Any]) -> str:
    """The page: each group with its files, linked by relative name, so the page works wherever the folder goes."""
    by_group: dict[str, list[dict[str, Any]]] = {}
    for row in manifest["outputs"]:
        by_group.setdefault(row["group"], []).append(row)
    parts = []
    for key, heading, note in GROUPS:
        rows = by_group.get(key)
        if not rows:
            continue
        items = "".join(
            f'<li><span><a href="{html.escape(_href(r["name"]), quote=True)}">{html.escape(r["title"])}</a>'
            f'<span class="file">{html.escape(r["name"])}</span></span>'
            f'<span class="what">{html.escape(r["description"])}</span></li>' for r in rows)
        note_html = f'<p class="note">{html.escape(note)}</p>' if note else ""
        parts.append(f"<section><h2>{html.escape(heading)}</h2>{note_html}<ul>{items}</ul></section>")
    n = len(manifest["outputs"])
    elsewhere = int(manifest.get("files_written_outside_this_folder") or 0)
    away = (f" {elsewhere} more file{'' if elsewhere == 1 else 's'} went outside this folder, as the run was asked; "
            "they are not listed here." if elsewhere else "")
    lede = (f"Every file this run wrote into this folder: {n}, the main report first. Open the main report to start."
            f"{away}")
    return ("<!DOCTYPE html>\n<html lang=\"en\"><head><meta charset=\"utf-8\">"
            "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">"
            f"<title>GenomeLens run index</title><style>{_CSS}</style></head><body><main>"
            f"<h1>This run's files</h1><p class=\"lede\">{html.escape(lede)}</p>{''.join(parts)}"
            f"<p class=\"note\">Report version {html.escape(str(manifest['report_version']))}.</p>"
            "</main></body></html>\n")


def _href(name: str) -> str:
    """A relative link to a file in the folder (or below it), with each path part percent-encoded."""
    from urllib.parse import quote
    return "/".join(quote(part) for part in name.split("/"))


__all__ = [
    "CATALOG",
    "GROUPS",
    "INDEX_NAME",
    "MAIN_REPORT",
    "MANIFEST_NAME",
    "MANIFEST_VERSION",
    "Entry",
    "build_manifest",
    "entry_for",
    "outputs_written",
    "render_index_html",
]
