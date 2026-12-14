# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 24 of 29: carrier report (the hypothetical-value section is added to its text), emergency card, narrative report.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    ArtifactKind, Path, _provenance_path, _stamp_html, batched_interpretation_enabled,
    build_carrier_report, build_emergency_card, emit_text, generate_narrative_report, html_to_pdf, log,
    render_carrier_html, weasyprint_available,
)
from core.version import VERSION_LABEL
from pipeline.context import RunContext


def run(ctx: RunContext):
    """Stage 24 of 29: carrier report (the hypothetical-value section is added to its text), emergency card, narrative report.

    Reads: ancestry_result, apoe_genotype, carrier_result, clinical_variants_result, counseling_result, econ_gate_errors, econ_payload, gene_detection_result, genetic_age_result, hla_result, interactions_result, mr_result, msg, mt_result, output_path, pgx_result, pgx_sim_result, phewas_result, prs_result, qc_result, roh_result, tier1_results, traits_result, wellness_result, y_result.
    Writes: file_label.
    """
    args = ctx.args
    if "ancestry_result" in ctx:
        ancestry_result = ctx.ancestry_result
    if "apoe_genotype" in ctx:
        apoe_genotype = ctx.apoe_genotype
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "clinical_variants_result" in ctx:
        clinical_variants_result = ctx.clinical_variants_result
    if "counseling_result" in ctx:
        counseling_result = ctx.counseling_result
    if "econ_gate_errors" in ctx:
        econ_gate_errors = ctx.econ_gate_errors
    if "econ_payload" in ctx:
        econ_payload = ctx.econ_payload
    gene_detection_result = ctx.gene_detection_result if "gene_detection_result" in ctx else None
    if "genetic_age_result" in ctx:
        genetic_age_result = ctx.genetic_age_result
    if "hla_result" in ctx:
        hla_result = ctx.hla_result
    if "interactions_result" in ctx:
        interactions_result = ctx.interactions_result
    if "mr_result" in ctx:
        mr_result = ctx.mr_result
    if "msg" in ctx:
        msg = ctx.msg
    if "mt_result" in ctx:
        mt_result = ctx.mt_result
    if "output_path" in ctx:
        output_path = ctx.output_path
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "pgx_sim_result" in ctx:
        pgx_sim_result = ctx.pgx_sim_result
    if "phewas_result" in ctx:
        phewas_result = ctx.phewas_result
    if "prs_result" in ctx:
        prs_result = ctx.prs_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "roh_result" in ctx:
        roh_result = ctx.roh_result
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    if "traits_result" in ctx:
        traits_result = ctx.traits_result
    if "wellness_result" in ctx:
        wellness_result = ctx.wellness_result
    if "y_result" in ctx:
        y_result = ctx.y_result

    # ── v3: optional standalone Carrier Report ──
    if args.carrier_report:
        if build_carrier_report is None or render_carrier_html is None or carrier_result is None:
            log("  Carrier report skipped: module or carrier data unavailable")
        else:
            log("Generating standalone carrier / family planning report ...")
            cr = build_carrier_report(carrier_result)
            cr_html = render_carrier_html(
                cr,
                file_label=Path(_provenance_path(args)).name,
                version=VERSION_LABEL,
            )
            # THE VALUE CHART ON EVERY REPORT (project, 2026-10-21), the
            # reproductive risks' costs among it
            if econ_payload is not None and "</body>" in cr_html:
                try:
                    from report.economic_opportunity import render_hypothetical_value as _rhv
                    cr_html = cr_html.replace("</body>", _rhv(econ_payload, standalone=True) + "</body>", 1)
                except Exception as _hce:
                    log(f"  WARNING: hypothetical value chart not added to the carrier report: {_hce}")
            cr_path = output_path.parent / "carrier_report.html"
            emit_text(cr_path, _stamp_html(cr_html),
                      writer_id="pipeline.carrier_report",
                      artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Carrier report saved: {cr_path}")
            if (args.pdf and not econ_gate_errors and html_to_pdf is not None
                        and weasyprint_available()):
                cr_pdf = cr_path.with_suffix(".pdf")
                msg = html_to_pdf(
                    html_path=cr_path, pdf_path=cr_pdf,
                    file_label=Path(_provenance_path(args)).name,
                    file_hash=(qc_result or {}).get("file_hash", "n/a"),
                    version=VERSION_LABEL,
                )
                log(f"  Carrier PDF: {msg}")

    # ── v5: optional Emergency Card ──
    if args.emergency_card:
        if build_emergency_card is None:
            log("  Emergency card skipped: module not loaded")
        else:
            log("Generating emergency medical genetics card ...")
            # CIViC cancer-treatment evidence (an optional local pack) for a variant the gene screen read, at evidence level A or B: passed on only when something matches, so a run without
            # the pack builds the card exactly as before
            _cancer_evidence: list = []
            try:
                from report.evidence_context import card_evidence as _card_evidence
                _cancer_evidence = _card_evidence(gene_detection_result)
            except Exception as _ce:
                log(f"  WARNING: CIViC evidence for the emergency card failed: {_ce}")
            try:
                ec_html = build_emergency_card(
                    file_label=Path(_provenance_path(args)).name,
                    file_hash=(qc_result or {}).get("file_hash", "n/a"),
                    version=VERSION_LABEL,
                    apoe_genotype=apoe_genotype,
                    carrier_result=carrier_result,
                    pgx_result=pgx_result,
                    pgx_sim_result=pgx_sim_result,
                    hla_result=hla_result,
                    interactions_result=interactions_result,
                    report_link=str(output_path.name),
                    **({"cancer_treatment_evidence": _cancer_evidence} if _cancer_evidence else {}),
                )
                ec_path = output_path.parent / "emergency_card.html"
                emit_text(ec_path, _stamp_html(ec_html),
                      writer_id="pipeline.emergency_card",
                      artifact_kind=ArtifactKind.HTML_REPORT)
                log(f"  Emergency card saved: {ec_path}")
                if (args.pdf and not econ_gate_errors and html_to_pdf is not None
                        and weasyprint_available()):
                    ec_pdf = ec_path.with_suffix(".pdf")
                    msg = html_to_pdf(html_path=ec_path, pdf_path=ec_pdf,
                                      file_label=Path(_provenance_path(args)).name,
                                      file_hash=(qc_result or {}).get("file_hash", "n/a"),
                                      version=VERSION_LABEL)
                    log(f"  Emergency PDF: {msg}")
            except Exception as e:
                log(f"  WARNING: Emergency card failed: {e}")

    # ── D12: the plain-language start-here page ──
    # It reads this run's own folder (tier1_results.json, and report.html for the section ids it links to), adds no finding,
    # and is written through the emission boundary. A page that cannot be made never stops a run.
    try:
        from report.start_here import write_page as _write_start_here
        log(f"  Start-here page saved: {_write_start_here(output_path.parent)}")
    except Exception as e:
        log(f"  WARNING: Start-here page failed: {e}")

    # ── E39: how well each part works ──
    # A page of the validation records kept with the program (concordance with public truth sets, published-model comparisons, every recorded miss, the limits).
    # It reads no run data and holds none; it is written through the emission boundary. A page that cannot be made never stops a run.
    try:
        from report.validation_page import write_page as _write_validation_page
        log(f"  Validation page saved: {_write_validation_page(output_path.parent)}")
    except Exception as e:
        log(f"  WARNING: Validation page failed: {e}")

    # ── D16: pharmacist-facing pharmacogenomic cards (a wallet card and a one-page list) ──
    # From the pgx result this stage already holds: the engine's own decisions, with each drug as labeled and its evidence tier.
    # Written through the emission boundary. A page that cannot be made never stops a run.
    if pgx_result:
        try:
            from report.pgx_cards import write_cards as _write_pgx_cards
            _wallet, _plist = _write_pgx_cards(pgx_result, output_path.parent)
            log(f"  Pharmacogenomic cards saved: {_wallet.name}, {_plist.name}")
        except Exception as e:
            log(f"  WARNING: Pharmacogenomic cards failed: {e}")

    # ── E40: the clinician hand-off packet ──
    # The same content as the cards, the coverage block and the top findings, in one printable document. It runs no analysis and names no one.
    # Written through the emission boundary. A page that cannot be made never stops a run.
    if pgx_result:
        try:
            from report.clinician_packet import write_packet as _write_packet
            log(f"  Clinician packet saved: {_write_packet(output_path.parent, pgx_result, qc_result, clinical_variants=clinical_variants_result if 'clinical_variants_result' in ctx else None)}")
        except Exception as e:
            log(f"  WARNING: Clinician packet failed: {e}")

    # ── v5: optional Narrative report ──
    #
    # TWO INTERPRETATION PATHS, AND EXACTLY ONE RUNS.
    #
    # The legacy path concatenates every modality into one prompt bounded by
    # hardcoded slices (`high[:20]`, `mod[:15]`, ...). Measured: the assembled
    # prompt stays at a constant ~727 tokens whether the input holds 5
    # findings or 5,000, so 4,980 of 5,000 are discarded with no record and
    # the declared context is never approached.
    #
    # The batched path routes findings into sections, batches them against a
    # token budget, checkpoints each batch, and accounts for every
    # (section, finding) pair as interpreted / failed / unsupported /
    # explicitly excluded.
    #
    # LEGACY REMAINS THE DEFAULT until parity is demonstrated. The flag
    # selects one path; there is deliberately no mode in which both feed
    # production output, because two interpretations of one genome reaching
    # one report is worse than either alone -- nothing downstream could say
    # which it was looking at.
    # The batched engine already ran, before the report was built, so its
    # output could reach report.html. Nothing to do here in that mode: the
    # narrative artifact is the legacy path's, and the two are exclusive.
    # `not args.no_ai` matters: with --no-ai AND the flag set, no batched run
    # happened either, so claiming the batched engine "owns interpretation"
    # would be false. That case falls through to the elif, which reports the
    # real reason.
    if args.narrative and not args.no_ai and batched_interpretation_enabled():
        log("  Narrative report skipped: the batched interpretation engine "
            "owns interpretation for this run and its output is rendered "
            "into report.html")
    elif args.narrative:
        if generate_narrative_report is None:
            log("  Narrative report skipped: module not loaded")
        elif args.no_ai:
            log("  Narrative report skipped: --no-ai also set")
        else:
            log("Generating natural-language narrative report ...")
            try:
                narrative_path = output_path.parent / "narrative_report.html"
                generate_narrative_report(
                    output_path=narrative_path,
                    file_label=Path(_provenance_path(args)).name,
                    file_hash=(qc_result or {}).get("file_hash", "n/a"),
                    version=VERSION_LABEL,
                    model=args.model,
                    tier1_results=tier1_results,
                    apoe_genotype=apoe_genotype,
                    y_result=y_result, mt_result=mt_result,
                    pgx_result=pgx_result, prs_result=prs_result,
                    interactions_result=interactions_result,
                    carrier_result=carrier_result, traits_result=traits_result,
                    wellness_result=wellness_result, ancestry_result=ancestry_result,
                    hla_result=hla_result, roh_result=roh_result,
                    phewas_result=phewas_result, mr_result=mr_result,
                    genetic_age_result=genetic_age_result,
                    counseling_result=counseling_result,
                )
                log(f"  Narrative report saved: {narrative_path}")
                if (args.pdf and not econ_gate_errors and html_to_pdf is not None
                        and weasyprint_available()):
                    np_pdf = narrative_path.with_suffix(".pdf")
                    msg = html_to_pdf(html_path=narrative_path, pdf_path=np_pdf,
                                      file_label=Path(_provenance_path(args)).name,
                                      file_hash=(qc_result or {}).get("file_hash", "n/a"),
                                      version=VERSION_LABEL)
                    log(f"  Narrative PDF: {msg}")
            except Exception as e:
                log(f"  WARNING: Narrative report failed: {e}")

    # ── V6: standalone HTML outputs (supplements / exercise / nutrition / bloodwork) ──
    file_label = Path(_provenance_path(args)).name if args.dna_file else ""
    ctx.save(locals(), ("file_label",))
