# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 23 of 29: report consistency checks; reads the written report back and fills in the canonical economics headline; PDF.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    ArtifactKind, CANONICAL_ECON_SLOT, Path, _provenance_path, emit_text, html_to_pdf, log,
    pdf_backend_available, render_canonical_economic_summary, smart_html_to_pdf, weasyprint_available,
)
from core.version import VERSION_LABEL
from pipeline.context import RunContext


def _gene_detection_values(gene_detection_result, clinical_variants_result) -> dict:
    """The gene-detection conditions' dispositions for the payload (M-01); a failure is logged by the caller's handler, never a silent absence."""
    from econ.totals.gene_detection_values import clinvar_listed_genes, dispositions
    return dispositions(gene_detection_result, clinvar_genes=clinvar_listed_genes(clinical_variants_result))


def run(ctx: RunContext):
    """Stage 23 of 29: report consistency checks; reads the written report back and fills in the canonical economics headline; PDF.

    Reads: clinical_variants_result, econ_gate_errors, econ_payload, economics_result, evidence_provenance, gene_detection_result, output_path, personal_econ, qc_result, read_scan_values, reproductive_econ, reproductive_risk_costs, research_econ_result, substitution_econ, voi_result.
    Writes: econ_gate_errors, econ_payload, msg.
    """
    args = ctx.args
    if "clinical_variants_result" in ctx:
        clinical_variants_result = ctx.clinical_variants_result
    if "econ_gate_errors" in ctx:
        econ_gate_errors = ctx.econ_gate_errors
    if "econ_payload" in ctx:
        econ_payload = ctx.econ_payload
    if "economics_result" in ctx:
        economics_result = ctx.economics_result
    if "evidence_provenance" in ctx:
        evidence_provenance = ctx.evidence_provenance
    if "output_path" in ctx:
        output_path = ctx.output_path
    if "personal_econ" in ctx:
        personal_econ = ctx.personal_econ
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "reproductive_econ" in ctx:
        reproductive_econ = ctx.reproductive_econ
    if "reproductive_risk_costs" in ctx:
        reproductive_risk_costs = ctx.reproductive_risk_costs
    if "substitution_econ" in ctx:
        substitution_econ = ctx.substitution_econ
    if "voi_result" in ctx:
        voi_result = ctx.voi_result
    read_scan_values = ctx.read_scan_values if "read_scan_values" in ctx else None
    gene_detection_result = ctx.gene_detection_result if "gene_detection_result" in ctx else None
    research_econ_result = ctx.research_econ_result if "research_econ_result" in ctx else None
    try:
        from core import build_stamp as _bs
        from core import genome_input as _gi5
        from econ.methods.frontier import cost_effectiveness_frontier
        from report.payload import build_report_payload, gene_coverage_from
        from report.validate import (
            errors_in,
            format_report,
            validate_payload,
        )

        econ_payload = build_report_payload(
            economics_result, voi_result, personal_econ,
            cost_effectiveness_frontier(),
            substitution_econ=substitution_econ,
            reproductive_econ=reproductive_econ,
            reproductive_risk_costs=reproductive_risk_costs,
            gene_coverage=gene_coverage_from(clinical_variants_result),
            read_scan_values=read_scan_values,
            # copied, not computed: the research rows and audit entries, beside (never inside) the economic result
            research_econ=research_econ_result,
            gene_detection_values=_gene_detection_values(gene_detection_result, clinical_variants_result),
            metadata={
                "build_id": _bs.build_stamp(),
                "input_type": ("wgs" if _gi5.looks_like_vcf(args.dna_file)
                               else "chip"),
                "input_label": Path(_provenance_path(args)).name,
                # DECLARED, NOT INFERRED FROM A FILENAME (core/input_provenance
                # says so; this used to match a path substring). The name hint
                # is kept as its own field and decides nothing.
                "is_synthetic": (__import__("core.input_provenance",
                                            fromlist=["x"]).current().kind
                                 == "synthetic"),
                "synthetic_name_hint": any(k in str(_provenance_path(args)).lower()
                                           for k in ("synthetic", "test_genome")),
                "assay_scope": str(getattr(args, "assay_scope", "UNKNOWN")),
                "file_sha256": (qc_result or {}).get("file_sha256", "n/a"),
                # What produced the calls, and what that supports. Recorded so
                # a negative claim can be traced to a caller with a declared
                # capability rather than resting on the absence of a row.
                "sequence_evidence": evidence_provenance,
            })
        econ_payload.report_validation = validate_payload(econ_payload)
        # The gate policy lives in report.validate.pdf_is_blocked, so a test can
        # branch on the same predicate the pipeline does rather than reproducing
        # it — see test_pdf_blocked_on_arithmetic_violation.
        econ_gate_errors = errors_in(econ_payload.report_validation)
        _w = [f for f in econ_payload.report_validation
              if f["severity"] == "WARNING"]
        log(f"  Report consistency: {len(econ_gate_errors)} error(s), "
            f"{len(_w)} warning(s)")
        if econ_gate_errors:
            log("  PDF BLOCKED — the report would publish a contradiction:")
            for _line in format_report(econ_gate_errors).splitlines():
                log(f"    {_line}")
    except Exception as _ve:
        log(f"  WARNING: report consistency check failed: {_ve}")

    # ── the genome-specific economic headline, into the MAIN report ──
    #
    # ORDERING IS THE WHOLE REASON THIS LIVES HERE:
    #
    #   build report.html -> build econ_payload -> inject here
    #   -> rewrite report.html -> generate PDF (below)
    #
    # report.html is written above, before `econ_payload` exists, so the main
    # report cannot render the reference case at build time. The PDF is
    # produced just below FROM report.html -- so the canonical block added to
    # economic_analysis.html never reached the PDF at all.
    #
    # That matters because report.pdf is the standalone public proof artifact.
    # "The PDF does not contradict the sheets" is a weaker claim than "the PDF
    # states the primary result", and a reader opening only the PDF was seeing
    # the reference-case NMB without the canonical total, the ICER or the
    # standardized-pathway count.
    #
    # Injection is at an EXPLICIT named slot in the template, not a regex over
    # generated HTML: pattern-matching `<body>` or a section tag would
    # silently relocate or duplicate the primary economic result the first
    # time the template changed. Idempotent, and asserted to appear once.
    # A report mode without the economics part (the summary) has no slot to fill, and says so rather than warning (external review, P1-4)
    from core.report_modes import DEFAULT_MODE as _DEFAULT_MODE
    from report.assemble import mode_holds as _mode_holds
    _econ_in_report = _mode_holds(getattr(args, "report_mode", None) or _DEFAULT_MODE, "economics_block")
    if not _econ_in_report:
        log("  Economics part not in this report mode: canonical headline not injected")
    if (econ_payload is not None and _econ_in_report
            and render_canonical_economic_summary is not None):
        try:
            _canon_sec = render_canonical_economic_summary(econ_payload)
            # THE FRAME OF EVERY FIGURE, IN ONE BOX (external review, 2026-11-24, P2): perspective, horizon, discount rate, value of a QALY
            try:
                from report.pages.economics.frame import build_analysis_frame_html as _frame
                _canon_sec = _frame(econ_payload) + _canon_sec
            except Exception as _fe:
                log(f"  WARNING: analysis frame not added to the main report: {_fe}")
            # THE VALUE CHART ON EVERY REPORT (project, 2026-10-21): the main
            # report and its PDF carry it beneath the economic headline
            try:
                from report.economic_opportunity import render_hypothetical_value as _rhv
                _canon_sec = _canon_sec + _rhv(econ_payload, standalone=True)
            except Exception as _hve:
                log(f"  WARNING: hypothetical value chart not added to the main report: {_hve}")
            _cur = output_path.read_text(encoding="utf-8")
            if _canon_sec.strip() and 'id="canonical-economics"' not in _cur:
                if CANONICAL_ECON_SLOT and CANONICAL_ECON_SLOT in _cur:
                    _cur = _cur.replace(CANONICAL_ECON_SLOT, _canon_sec, 1)
                    _n = _cur.count('id="canonical-economics"')
                    if _n != 1:
                        raise AssertionError(
                            f"canonical economics block appears {_n} times in "
                            "the main report; expected exactly one")
                    from report.reader_text import reader_text as _reader_text
                    emit_text(output_path, _reader_text(_cur),
                              writer_id="pipeline.main_report",
                              artifact_kind=ArtifactKind.HTML_REPORT)
                    log("  Genome-specific economic headline added to the "
                        "main report and PDF")
                else:
                    # No slot in this template: say so rather than guessing a
                    # position for the primary economic result.
                    log("  WARNING: canonical economics slot not found in the "
                        "main report; headline not injected")
        except Exception as _ce:
            log(f"  WARNING: canonical economics headline failed: {_ce}")

    # ── v3: optional PDF export ──
    _want_pdf = args.pdf or getattr(args, "pdf_desktop", False)
    _desktop_copy = getattr(args, "pdf_desktop", False)
    if _want_pdf and econ_gate_errors:
        log("  PDF skipped: report consistency errors above must be "
            "resolved first.")
    elif _want_pdf:
        if smart_html_to_pdf is not None and pdf_backend_available():
            pdf_path = output_path.with_suffix(".pdf")
            log(f"  Rendering PDF -> {pdf_path} ...")
            msg = smart_html_to_pdf(
                html_path=output_path,
                pdf_path=pdf_path,
                file_label=Path(_provenance_path(args)).name,
                file_hash=(qc_result or {}).get("file_hash", "n/a"),
                version=VERSION_LABEL,
                qc_grade=(qc_result or {}).get("grade", ""),
                desktop_copy=_desktop_copy,
            )
            log(f"  {msg}")
        elif html_to_pdf is not None and weasyprint_available():
            pdf_path = output_path.with_suffix(".pdf")
            log(f"  Rendering PDF -> {pdf_path} ...")
            msg = html_to_pdf(
                html_path=output_path,
                pdf_path=pdf_path,
                file_label=Path(_provenance_path(args)).name,
                file_hash=(qc_result or {}).get("file_hash", "n/a"),
                version=VERSION_LABEL,
                qc_grade=(qc_result or {}).get("grade", ""),
            )
            log(f"  {msg}")
        else:
            log("  PDF skipped: no PDF backend available.\n"
                "    pip install playwright && python -m playwright install chromium\n"
                "    OR: pip install weasyprint (+ brew install pango libffi)")
    ctx.save(locals(), ("econ_gate_errors", "econ_payload", "msg",))
