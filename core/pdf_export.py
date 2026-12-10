# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
PDF Export
==========

Converts the generated HTML report into a paginated, print-quality PDF.
Adds:
  * Cover page with title, date, file hash, disclaimer
  * Table of contents (auto-generated from <h2> anchors in the report)
  * Page numbers in the footer
  * Print-optimized CSS that overrides the on-screen dark theme

Requires weasyprint:   pip install weasyprint
weasyprint also needs system libs (pango, cairo). On macOS:
   brew install pango libffi
"""

from __future__ import annotations

import datetime
import re
from pathlib import Path

from core import report_modes as _report_modes
from core.artifact_emission import (ArtifactKind, authorize_external_write,
                                    emit_copy, emit_text, keep_owner_only)


def weasyprint_available() -> bool:
    try:
        # The import IS the probe — it is not an unused import. An
        # unused-import autofix deleted this line, which made the function
        # return True unconditionally and turned a graceful "PDF export
        # unavailable" into a crash.
        import weasyprint  # noqa: F401
        return True
    except (ImportError, OSError):
        return False


def playwright_available() -> bool:
    try:
        from playwright.sync_api import sync_playwright  # noqa: F401
        return True
    except ImportError:
        return False


# Chromium-based browsers already installed on a normal Mac. This is the
# fallback that actually works without asking anyone to install anything:
# WeasyPrint needs Pango and Cairo through Homebrew, and Playwright needs its
# own browser download. A report that cannot become a PDF because of a system
# library is a broken feature, not a missing dependency.
_CHROME_CANDIDATES = (
    "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome",
    "/Applications/Chromium.app/Contents/MacOS/Chromium",
    "/Applications/Microsoft Edge.app/Contents/MacOS/Microsoft Edge",
    "/Applications/Brave Browser.app/Contents/MacOS/Brave Browser",
)


def chrome_binary() -> str:
    """Path to an installed Chromium-based browser, or "" if none."""
    import os
    import shutil
    for c in _CHROME_CANDIDATES:
        if os.path.isfile(c) and os.access(c, os.X_OK):
            return c
    for name in ("chromium", "chromium-browser", "google-chrome"):
        hit = shutil.which(name)
        if hit:
            return hit
    return ""


def chrome_available() -> bool:
    return bool(chrome_binary())


def html_to_pdf_chrome(
    html_path,
    pdf_path,
    file_label: str = "",
    file_hash: str = "",
    version: str = "",
    qc_grade: str = "",
) -> str:
    """Render with headless Chrome.

    Uses the file:// URL so the report's own CSS, including its print rules,
    applies exactly as it does on screen. `--no-pdf-header-footer` keeps
    Chrome's default URL/date furniture off the page, which otherwise stamps a
    local path onto every sheet of a clinical document.
    """
    import subprocess
    from pathlib import Path
    html_path, pdf_path = Path(html_path), Path(pdf_path)
    exe = chrome_binary()
    if not exe:
        return "no Chromium-based browser found"
    if not html_path.exists():
        return f"HTML not found: {html_path}"
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    cmd = [
        exe, "--headless", "--disable-gpu", "--no-sandbox",
        "--no-pdf-header-footer",
        "--export-tagged-pdf",             # the structure tree and the document language, for a screen reader (E27)
        "--generate-pdf-document-outline",     # the headings as bookmarks
        "--virtual-time-budget=20000",     # let webfonts/layout settle
        f"--print-to-pdf={pdf_path}",
        html_path.resolve().as_uri(),
    ]
    try:
        r = subprocess.run(cmd, capture_output=True, timeout=300)
    except subprocess.TimeoutExpired:
        return "chrome timed out rendering the PDF"
    except OSError as exc:
        return f"chrome failed to launch: {exc}"
    if not pdf_path.exists() or pdf_path.stat().st_size == 0:
        tail = (r.stderr or b"").decode("utf-8", "ignore").strip()[-300:]
        return f"chrome produced no PDF. {tail}"
    return (f"  PDF written via headless Chrome: {pdf_path} "
            f"({pdf_path.stat().st_size / 1e6:.1f} MB)")


def pdf_backend_available() -> bool:
    return (weasyprint_available() or playwright_available()
            or chrome_available())


# ── PDF-specific CSS overrides ────────────────────────────────────────────────
PDF_CSS = """
@page {
    size: A4;
    margin: 18mm 14mm 22mm 14mm;
    @bottom-center {
        content: counter(page) " / " counter(pages);
        font-size: 9pt;
        color: #888;
    }
    @top-right {
        content: "DNA Analysis Report — confidential";
        font-size: 8pt;
        color: #aaa;
    }
}
body {
    background: #ffffff !important;
    color: #1f2328 !important;
    font-size: 9.5pt !important;
    line-height: 1.45 !important;
}
.hdr {
    position: static !important;
    border-bottom: 2px solid #444 !important;
    background: #fff !important;
    page-break-after: avoid;
}
.toc { display: none; }
section {
    page-break-inside: avoid;
}
h2 {
    page-break-after: avoid;
    color: #111 !important;
    font-size: 15pt !important;
}
.apoe-section, .exec-section, .ydna-section, .mtdna-section,
.qc-section, .prs-section, .pgx-section, .inter-section, .carr-section,
.traits-section, .couns-section, .cross-cat-section, .ref-section,
.rec-section, .meth-section, .cat-section {
    background: #fff !important;
    border: 1px solid #d0d7de !important;
    color: #1f2328 !important;
}
.stat-n { color: #0969da !important; }
.snp-tbl, .qc-tbl, .pgx-tbl, .ref-tbl { font-size: 8pt !important; }
.snp-tbl th, .qc-tbl th, .pgx-tbl th, .ref-tbl th {
    background: #f0f0f0 !important; color: #444 !important;
}
.snp-tbl tr:hover, .qc-tbl tr:hover { background: transparent !important; }
.disc {
    border-left: 3px solid #1f2328 !important;
    background: #f6f8fa !important;
}
.ai-section { background: #f6f8fa !important; border-color: #d0d7de !important; }
.ftr { color: #888 !important; }
"""



def _document_has_its_own_cover(html: str) -> bool:
    """Whether this document already opens with a masthead of its own.

    The generic cover is written for `report.html`, which is a DNA analysis
    report and has no front page of its own. It was prepended unconditionally,
    so printing the eight-page economics report produced a stray "DNA Analysis
    Report v3.0.0" page in front of a document that has its own masthead,
    its own title, and its own page-1 design — branding it as a different
    document than the one that follows.

    Detected from the <title>, which the economics report sets to "GenomeLens
    economics"; anything self-titled that way supplies its own front matter.
    """
    import re as _re
    m = _re.search(r"<title>(.*?)</title>", html, _re.I | _re.S)
    if not m:
        return False
    t = m.group(1).lower()
    return "genomelens economics" in t or "findings-first" in t



# A document that paginates ITSELF needs the page to match its own geometry.
#
# `economics-findings-first.html` lays out fixed 960x1240px `.sheet` blocks and
# breaks between them. PDF_CSS above sets A4 with 14mm side margins, leaving
# roughly 688px of printable width — so 960px of content was being squeezed into
# it and overflowed by about 40%. Both stylesheets were individually correct:
# PDF_CSS is written for report.html, which is flowing content and wants
# margins, and the sheet geometry is right for a document that draws its own
# pages. Applying one to the other is what broke.
#
# 960 x 1240 px at 96dpi = 254mm x 328mm. Margin is zero because the sheet
# already carries its own padding (62px sides, 74px bottom); adding page margins
# on top would inset it twice.
SELF_PAGINATED_CSS = """
@page {
    size: 254mm 328mm;
    margin: 0;
}
html, body { background: #ffffff !important; margin: 0 !important; padding: 0 !important; }
.sheet { break-after: page; page-break-after: always; overflow: visible !important; }
.sheet:last-of-type { break-after: auto; page-break-after: auto; }
"""


def _is_self_paginated(html: str) -> bool:
    """Whether the document lays out its own fixed-size pages."""
    return ".sheet{" in html.replace(" ", "") or "class=\"sheet\"" in html

def _cover_tagline() -> str:
    """The run's own execution line (`core.execution_provenance`), not a constant: the cover said
    "Professional-grade local genomic analysis" on runs interpreted by a cloud model."""
    try:
        from core.execution_provenance import current_provenance
        prov = current_provenance()
    except ImportError:
        prov = None
    return prov.cover_tagline if prov is not None else "Genomic analysis (execution mode not recorded)"


def _build_cover_page(file_label: str, file_hash: str, version: str,
                      report_date: str, qc_grade: str = "", mode_note: str = "") -> str:
    return f"""
<div class="pdf-cover">
  <div class="pdf-cover-brand">DNA Analysis Report</div>
  <div class="pdf-cover-tagline">{_cover_tagline()}</div>
  {f'<div class="pdf-cover-mode">{mode_note}</div>' if mode_note else ''}
  <div class="pdf-cover-meta">
    <div><span class="pdf-cover-label">Generated:</span> {report_date}</div>
    <div><span class="pdf-cover-label">Source file:</span> {file_label}</div>
    <div><span class="pdf-cover-label">File hash (SHA-256, first 16):</span> <code>{file_hash}</code></div>
    <div><span class="pdf-cover-label">Version:</span> {version}</div>
    {f'<div><span class="pdf-cover-label">QC grade:</span> {qc_grade}</div>' if qc_grade else ''}
  </div>
  <div class="pdf-cover-disc">
    <strong>Research / Educational Use — Not a Clinical Diagnostic.</strong><br>
    This report integrates a curated variant database, CPIC-style pharmacogenomic
    phenotyping, curated polygenic risk scores, compound-heterozygosity detection,
    carrier-status analysis, trait predictions, and optional local-AI interpretation.
    Findings — especially pharmacogenomic phenotypes and pathogenic variants —
    should be confirmed by a CLIA/CAP-certified clinical laboratory before any
    medical decision is made. Always consult a qualified physician, clinical
    pharmacist, or board-certified genetic counselor.
  </div>
</div>
<style>
.pdf-cover {{
    page-break-after: always;
    padding: 24mm 20mm;
    min-height: 240mm;
    display: flex;
    flex-direction: column;
    justify-content: center;
    background: linear-gradient(135deg, #f6f8fa 0%, #eaeef2 100%);
}}
.pdf-cover-brand {{
    font-size: 32pt; font-weight: 800; letter-spacing: -.6pt;
    color: #1f2328; margin-bottom: 4pt;
}}
.pdf-cover-tagline {{
    font-size: 11pt; color: #57606a; margin-bottom: 28pt;
    font-style: italic;
}}
.pdf-cover-mode {{
    font-size: 12pt; font-weight: 700; color: #1f2328; margin: -14pt 0 22pt;
}}
.pdf-cover-meta {{
    background: #fff; border: 1px solid #d0d7de; border-radius: 6pt;
    padding: 14pt 18pt; font-size: 10pt; line-height: 1.9;
    margin-bottom: 28pt;
}}
.pdf-cover-label {{
    font-weight: 600; color: #57606a; display: inline-block;
    min-width: 60mm;
}}
.pdf-cover-disc {{
    background: #fff7e6; border-left: 4pt solid #d29922;
    padding: 12pt 16pt; font-size: 9pt; line-height: 1.7;
    color: #1f2328; border-radius: 4pt;
}}
</style>
"""


def _toc_items(html: str) -> list[tuple[str, str]]:
    """(anchor, title) for every section that opens with an <h2>, in document order."""
    pattern = re.compile(
        r'<section[^>]*id="([^"]+)"[^>]*>\s*<h2[^>]*>(.*?)</h2>',
        re.IGNORECASE | re.DOTALL,
    )
    items = []
    for m in pattern.finditer(html):
        anchor = m.group(1)
        title_raw = m.group(2)
        # strip tags
        title = re.sub(r"<[^>]+>", "", title_raw).strip()
        if title:
            items.append((anchor, title))
    return items


def _toc_page_numbers(pdf_path: Path, items: list[tuple[str, str]]) -> dict[str, int]:
    """The printed page each contents entry starts on, read back from a rendered PDF.

    Chromium does not implement target-counter(), so the contents page it prints has no
    numbers. Headings are looked up in order, each after the page of the one before, so a
    title repeated in the contents itself or in a later section is not taken for its start.
    Empty when PyMuPDF is not installed: the contents page then prints as before."""
    try:
        import fitz
    except ImportError:
        return {}
    import html as _html
    norm = lambda t: re.sub(r"\s+", " ", t).strip().lower()
    with fitz.open(str(pdf_path)) as doc:
        pages = [norm(p.get_text()) for p in doc]
    toc = next((i for i, t in enumerate(pages[:6]) if "table of contents" in t), None)
    if toc is None:
        return {}
    # The report body opens with its header, which carries the build stamp; the contents run until then.
    at = next((i for i in range(toc + 1, len(pages)) if "genomelens-build" in pages[i]), toc + 1)
    found = {}
    for anchor, title in items:
        key = norm(_html.unescape(title))[:40]
        for i in range(at, len(pages)):
            if key in pages[i]:
                found[anchor], at = i + 1, i
                break
    return found


def _build_toc(html: str) -> str:
    """Extract <h2> headings + anchor IDs and build a TOC."""
    items = _toc_items(html)
    if not items:
        return ""
    lis = "\n".join(
        f'<li><a href="#{a}">{t}</a> <span class="pdf-toc-leader"></span> '
        f'<span class="pdf-toc-page" data-href="#{a}"></span></li>'
        for a, t in items
    )
    return f"""
<div class="pdf-toc">
  <h2>Table of Contents</h2>
  <ul>{lis}</ul>
</div>
<style>
.pdf-toc {{
    page-break-after: always;
    padding: 18mm 14mm;
}}
.pdf-toc h2 {{
    font-size: 18pt; border-bottom: 2pt solid #444;
    padding-bottom: 6pt; margin-bottom: 18pt;
}}
.pdf-toc ul {{ list-style: none; padding-left: 0; }}
.pdf-toc li {{
    display: flex; align-items: baseline; gap: 6pt;
    padding: 4pt 0; font-size: 10pt;
}}
.pdf-toc a {{ color: #1f2328 !important; text-decoration: none; }}
.pdf-toc-leader {{
    flex: 1; border-bottom: 1pt dotted #999; margin: 0 6pt;
    transform: translateY(-2pt);
}}
.pdf-toc-page::before {{
    content: target-counter(attr(data-href url), page);
    color: #57606a; font-size: 9pt;
}}
</style>
"""


def html_to_pdf(
    html_path: Path,
    pdf_path: Path,
    file_label: str = "",
    file_hash: str = "",
    version: str = "",
    qc_grade: str = "",
) -> str:
    """Render the HTML report at html_path to PDF at pdf_path with cover + TOC.

    Returns a status string suitable for logging.
    """
    if not weasyprint_available():
        return ("weasyprint not installed. Install via: "
                "pip install weasyprint  (and on macOS: brew install pango libffi)")
    from weasyprint import CSS, HTML

    html = Path(html_path).read_text()
    report_date = datetime.datetime.now().strftime("%B %d, %Y at %H:%M")
    cover = "" if _document_has_its_own_cover(html) else _build_cover_page(
        file_label=file_label or "raw DNA file",
        file_hash=file_hash or "n/a",
        version=version or "v3.0.0",
        report_date=report_date,
        qc_grade=qc_grade,
        mode_note=_report_modes.note_of_page(html),
    )
    toc = _build_toc(html)

    # Insert cover + TOC right after <body>
    html_modified = re.sub(
        r"(<body[^>]*>)",
        lambda m: m.group(1) + cover + toc,
        html, count=1, flags=re.IGNORECASE,
    )

    try:
        _css = (SELF_PAGINATED_CSS if _is_self_paginated(html)
                else PDF_CSS)
        authorize_external_write(
            pdf_path, writer_id="pdf_export.weasyprint",
            artifact_kind=ArtifactKind.PDF_REPORT)
        HTML(string=html_modified, base_url=str(html_path.parent)).write_pdf(
            str(pdf_path),
            stylesheets=[CSS(string=_css)],
        )
        size = pdf_path.stat().st_size
        return f"PDF written: {pdf_path} ({size/1e6:.1f} MB)"
    except Exception as e:
        return f"PDF render failed: {e}"


def _accessible_pdf_options(page) -> dict:
    """The PDF a screen reader can use (E27, ledger E-327): `tagged` writes the structure tree and the document language, `outline` the headings as bookmarks. Playwright 1.42 and later take both;
    an older one takes neither, so only what this one accepts is passed."""
    import inspect
    accepted = inspect.signature(page.pdf).parameters
    return {name: True for name in ("tagged", "outline") if name in accepted}


def html_to_pdf_playwright(
    html_path: Path,
    pdf_path: Path,
    file_label: str = "",
    file_hash: str = "",
    version: str = "",
    qc_grade: str = "",
) -> str:
    """Render using Playwright's Chromium — works without system pango/cairo."""
    if not playwright_available():
        return ("playwright not installed. Install via: "
                "pip install playwright && python -m playwright install chromium")
    from playwright.sync_api import sync_playwright

    html = Path(html_path).read_text()
    report_date = datetime.datetime.now().strftime("%B %d, %Y at %H:%M")
    cover = "" if _document_has_its_own_cover(html) else _build_cover_page(
        file_label=file_label or "raw DNA file",
        file_hash=file_hash or "n/a",
        version=version or "v3.0.0",
        report_date=report_date,
        qc_grade=qc_grade,
        mode_note=_report_modes.note_of_page(html),
    )
    toc = _build_toc(html)
    html_modified = re.sub(
        r"(<body[^>]*>)",
        lambda m: m.group(1) + cover + toc,
        html, count=1, flags=re.IGNORECASE,
    )

    tmp_html = Path(html_path).with_suffix(".pdf_tmp.html")
    try:
        # The intermediate carries the whole report, cover and TOC
        # included. It is as sensitive as the PDF it becomes.
        emit_text(tmp_html, html_modified,
                  writer_id="pdf_export.playwright_intermediate",
                  artifact_kind=ArtifactKind.HTML_REPORT)
        authorize_external_write(
            pdf_path, writer_id="pdf_export.playwright",
            artifact_kind=ArtifactKind.PDF_REPORT)
        with sync_playwright() as p:
            browser = p.chromium.launch()
            page = browser.new_page()
            page.goto(f"file://{tmp_html.resolve()}")
            page.wait_for_load_state("networkidle")
            if _is_self_paginated(html):
                # The document draws its own 960x1240px pages. Match the paper
                # to the sheet and zero the margins, or 960px of content is
                # squeezed into A4's ~688px printable width and overflows.
                page.add_style_tag(content=SELF_PAGINATED_CSS)
                page.pdf(path=str(pdf_path), width="254mm", height="328mm",
                         print_background=True,
                         margin={"top": "0", "bottom": "0",
                                 "left": "0", "right": "0"},
                         **_accessible_pdf_options(page))
            else:
                _opts = dict(path=str(pdf_path), format="A4", print_background=True,
                             margin={"top": "18mm", "bottom": "22mm",
                                     "left": "14mm", "right": "14mm"},
                             **_accessible_pdf_options(page))
                page.pdf(**_opts)
                # Second pass: write the page numbers into the contents. The numbers fill
                # space the leader line already holds, so the pages do not move.
                _numbers = _toc_page_numbers(pdf_path, _toc_items(html)) if toc else {}
                if _numbers:
                    page.evaluate(
                        """(n) => { for (const [h, p] of Object.entries(n)) {
                            const el = document.querySelector('.pdf-toc-page[data-href="#' + h + '"]');
                            if (el) el.textContent = p; } }""", _numbers)
                    page.pdf(**_opts)
            browser.close()
        size = pdf_path.stat().st_size
        return f"PDF written: {pdf_path} ({size/1e6:.1f} MB)"
    except Exception as e:
        return f"PDF render failed (playwright): {e}"
    finally:
        tmp_html.unlink(missing_ok=True)


def smart_html_to_pdf(
    html_path: Path,
    pdf_path: Path,
    file_label: str = "",
    file_hash: str = "",
    version: str = "",
    qc_grade: str = "",
    desktop_copy: bool = False,
) -> str:
    """Try WeasyPrint first, fall back to Playwright. Optionally copy to Desktop."""
    kwargs = dict(html_path=html_path, pdf_path=pdf_path, file_label=file_label,
                  file_hash=file_hash, version=version, qc_grade=qc_grade)
    # Order is by fidelity to the report's own CSS, but each backend is tried
    # in turn: `weasyprint_available()` returns True on a bare `import` and
    # WeasyPrint still raises at render time when Pango is missing, so a
    # successful import is not a working backend. Falling through on failure is
    # what makes --pdf-desktop dependable.
    msg = ""
    for name, ok, fn in (("weasyprint", weasyprint_available, html_to_pdf),
                         ("playwright", playwright_available,
                          html_to_pdf_playwright),
                         ("chrome", chrome_available, html_to_pdf_chrome)):
        if not ok():
            continue
        try:
            msg = fn(**kwargs)
        except Exception as exc:            # a backend that raises is a miss
            msg = f"{name} failed: {exc}"
        if pdf_path.exists() and pdf_path.stat().st_size > 0:
            break
    if not (pdf_path.exists() and pdf_path.stat().st_size > 0):
        return (msg + "\n" if msg else "") + (
            "No working PDF backend. Any one of these fixes it:\n"
            "  brew install pango libffi          (repairs weasyprint)\n"
            "  pip install playwright && python -m playwright install chromium\n"
            "  install Google Chrome              (used headlessly, no config)")

    keep_owner_only(pdf_path)       # whichever backend wrote it (E36): a personal report is readable by its owner only
    if desktop_copy and pdf_path.exists():
        desktop = Path.home() / "Desktop"
        if desktop.is_dir():
            dest = desktop / pdf_path.name
            # The operator asked for this by name (--pdf-desktop), so it
            # is authorized as an attested export rather than refused.
            # It is still the largest blast radius in the inventory:
            # Desktop is outside every private root, `.gitignore` has no
            # reach there at all, and on this platform it is synced. The
            # ledger records both facts, so the run can say that a
            # personal report left the private root rather than being
            # quiet about it.
            emit_copy(pdf_path, dest, attested_export=True,
                      writer_id="pdf_export.desktop_copy",
                      artifact_kind=ArtifactKind.PDF_REPORT)
            msg += f"\n  Desktop copy: {dest}"

    return msg
