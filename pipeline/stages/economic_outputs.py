# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 26 of 29: findings-first economics and the economic-impact analysis.

Layer: L4 orchestration. The stage body is unchanged from the single-function pipeline; see `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from pipeline.common import (
    ArtifactKind, _build_consolidated_econ_page, _stamp_html, emit_json, emit_text, json, log,
    render_economic_analysis_html,
)
from pipeline.context import RunContext


def _write_partner_files(pa, out_dir) -> None:
    """The partner records (`econ/adapters/partner.py`, stage 21) as their own files beside the reports, never inside the personal
    report or its payload; each in its own handler, so one that fails takes nothing with it, and one that was not built is logged
    with its reason. The export is validated again here (`econ/partner/partner_export.py::validate` fails closed), so no malformed
    record is written; the summary is always the INTERNAL render, never the synthetic-demonstration mode (project, Phase 9)."""
    if pa is None:
        log("  Partner records: none (the research-model stage did not build them)")
        return
    reason = getattr(pa, "reason", "") or "not built"
    if getattr(pa, "export_json", None) is not None:
        try:
            from econ.partner.partner_export import validate
            validate(json.loads(pa.export_json))
            emit_text(out_dir / "partner_export.json", pa.export_json, writer_id="pipeline.partner_export",
                      artifact_kind=ArtifactKind.JSON_PAYLOAD)
            log(f"  Partner export: {out_dir / 'partner_export.json'}")
        except Exception as e:      # never BaseException: EmissionDenied still propagates
            log(f"  WARNING: partner export not written ({type(e).__name__}: {e})")
    else:
        log(f"  WARNING: partner export not written ({reason})")
    if getattr(pa, "export_v2_json", None) is not None:
        try:
            from econ.partner.partner_export import validate
            validate(json.loads(pa.export_v2_json))
            emit_text(out_dir / "partner_export_v2.json", pa.export_v2_json, writer_id="pipeline.partner_export_v2",
                      artifact_kind=ArtifactKind.JSON_PAYLOAD)
            log(f"  Partner export (version 2): {out_dir / 'partner_export_v2.json'}")
        except Exception as e:      # never BaseException: EmissionDenied still propagates
            log(f"  WARNING: partner export version 2 not written ({type(e).__name__}: {e})")
    else:
        log(f"  WARNING: partner export version 2 not written ({reason})")
    if getattr(pa, "summary", None) is not None:
        try:
            from report.partner_report import INTERNAL, render_partner_report
            emit_text(out_dir / "partner_summary.html", _stamp_html(render_partner_report(pa.summary, mode=INTERNAL)),
                      writer_id="pipeline.partner_summary", artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Partner summary: {out_dir / 'partner_summary.html'}")
        except Exception as e:      # never BaseException: EmissionDenied still propagates
            log(f"  WARNING: partner summary not written ({type(e).__name__}: {e})")
    else:
        log(f"  WARNING: partner summary not written ({reason})")


def run(ctx: RunContext):
    """Stage 26 of 29: findings-first economics and the economic-impact analysis.

    Reads: econ_payload, file_label, output_path, partner_artifacts, personal_econ, reproductive_econ, substitution_econ, supplement_result.
    Writes: nothing later stages read.
    """
    if "econ_payload" in ctx:
        econ_payload = ctx.econ_payload
    if "file_label" in ctx:
        file_label = ctx.file_label
    if "output_path" in ctx:
        output_path = ctx.output_path
    partner_artifacts = ctx.partner_artifacts if "partner_artifacts" in ctx else None
    if "personal_econ" in ctx:
        personal_econ = ctx.personal_econ
    if "reproductive_econ" in ctx:
        reproductive_econ = ctx.reproductive_econ
    if "substitution_econ" in ctx:
        substitution_econ = ctx.substitution_econ
    if "supplement_result" in ctx:
        supplement_result = ctx.supplement_result

    # ── Canonical payload, findings-first report, reconciliation ──────────
    #
    # NOT GATED ON `personal_econ.available`. These are built from the
    # parametric path and the pooled reference case; `available` is a property
    # of the LEGACY curated sheet — literally `bool(items)` on that one list.
    # Coupling them meant a genome whose curated sheet happened to be empty
    # produced no payload, no findings-first report and no PDF, silently, while
    # the parametric path had twenty priced findings sitting right there. The
    # first real genome run hit exactly that: one HLA record was the only thing
    # left feeding the curated sheet, and removing it took the whole economics
    # artifact set with it.
    if econ_payload is not None:
        try:
            from report.findings_first import render_findings_first
            from report.payload import payload_to_json
            from report.reconcile import format_reconciliation, reconcile_paths

            _pj = output_path.parent / "economics-payload.json"
            # The separately-reported arms are persisted alongside the
            # cost-utility payload, under their own keys and with
            # `additive_to_reference_case` false on the face of the record, so
            # a downstream consumer cannot sum them into the headline by
            # accident. They are not folded into the payload dataclass because
            # they are not part of the reference case.
            _pdoc = json.loads(payload_to_json(econ_payload))
            _pdoc["separately_reported_arms"] = {
                "additive_to_reference_case": False,
                "why": ("Different beneficiaries and different questions. The "
                        "reproductive arm accrues to a prospective child, not "
                        "the person sequenced; replacement cost is a market "
                        "price for the same information, not a health gain. "
                        "Summing either into the reference-case NMB would "
                        "double-count."),
                "reproductive": reproductive_econ,
                "replacement_cost": substitution_econ,
                # every dollar amount the supplement section can print (wellness/supplement_economics.money_figures)
                "supplements": ({"money_figures": __import__("wellness.supplement_economics", fromlist=["x"]).money_figures(supplement_result)}
                                if supplement_result else {}),
            }
            # THE ROWS WITHOUT A FIGURE, WITH THEIR STATE (2026-09-26): the
            # "reported without a dollar figure" block as data, so why a
            # number does or does not exist is auditable from the payload.
            _pdoc["unpriced_findings"] = [
                {k: r.get(k) for k in ("finding", "gene", "condition",
                                       "decision", "state", "reason",
                                       "indicative_cost", "cost_note")}
                for r in ((personal_econ or {}).get("not_monetized") or [])]
            # ATTRIBUTION STATE, ON EVERY RUN. The contract in
            # econ/economic_attribution.py says what a number must carry
            # before anyone may read it. Emitting the counts here is what
            # makes an unattributed figure visible in the artifact rather
            # than only in a test: a reader can see how many producers
            # could not declare a perspective, and why.
            try:
                from econ.attribution.producer_attribution import (
                    curated_migration_audit, migration_audit,
                    scope_enforceability)
                _pdoc["economic_attribution"] = {
                    "producers": migration_audit(),
                    "curated_tables": curated_migration_audit(),
                    "scope_enforceability": scope_enforceability(),
                }
            except Exception as _ae:      # noqa: BLE001
                # An audit that cannot run must say so rather than be
                # absent, because absence reads as "nothing to report".
                _pdoc["economic_attribution"] = {
                    "available": False, "reason": repr(_ae)}

            from core.use_statement import add_to_json as _ruo
            if isinstance(_pdoc.get("metadata"), dict):
                _ruo(_pdoc["metadata"])          # E-983: a field of its own in the payload's metadata; no existing key changes
            _ruo(_pdoc)
            emit_json(_pj, _pdoc, indent=2, default=str,
                      writer_id="pipeline.economics_payload",
                      artifact_kind=ArtifactKind.JSON_PAYLOAD)

            _ff = output_path.parent / "economics-findings-first.html"
            emit_text(_ff, _stamp_html(render_findings_first(econ_payload)),
                      writer_id="pipeline.findings_first",
                      artifact_kind=ArtifactKind.HTML_REPORT)
            log(f"  Findings-first economics: {_ff}")
            # THE SIX-PAGE ECONOMIC REPORT (project, 2026-10-22): the presentation report, built from the payload by the same
            # classifier as every other surface; economic_analysis.html below is its complete model record. A report that cannot be
            # built says so; it never takes the other artifacts with it.
            try:
                from report.economic_report import render_economic_report
                _erh = render_economic_report(econ_payload, file_label)
                if _erh:
                    _er = output_path.parent / "economic_report.html"
                    emit_text(_er, _stamp_html(_erh), writer_id="pipeline.economic_report",
                              artifact_kind=ArtifactKind.HTML_REPORT)
                    log(f"  Six-page economic report: {_er}")
            except Exception as _ere:     # noqa: BLE001
                log(f"  WARNING: six-page economic report not written: {_ere}")
            # THE AUDIENCE EDITIONS (project, 2026-10-22): the payer brief, the HEOR technical dossier and the genomics partner summary,
            # each from the payload by the same classifier and held to the same checks. One that cannot be built says so and the rest
            # are still written.
            from report import economic_editions as _eds
            for _ed_name, _ed_fn, _ed_title in (
                    ("economic_payer_brief.html", _eds.render_payer_brief, "payer brief"),
                    ("economic_heor_dossier.html", _eds.render_heor_dossier, "HEOR technical dossier"),
                    ("economic_genomics_summary.html", _eds.render_genomics_summary, "genomics partner summary")):
                try:
                    _edh = _ed_fn(econ_payload, file_label)
                    if _edh:
                        _edp = output_path.parent / _ed_name
                        emit_text(_edp, _stamp_html(_edh), writer_id="pipeline.economic_editions",
                                  artifact_kind=ArtifactKind.HTML_REPORT)
                        log(f"  Economic {_ed_title}: {_edp}")
                except Exception as _ede:     # noqa: BLE001
                    log(f"  WARNING: economic {_ed_title} not written: {_ede}")
            # PUBLIC DEMONSTRATION REPORT (2026-10-22): the same design rendered from an allowlist (report/public_export.py), in the
            # same pass and from the same payload as the private report. Written beside it; reaching a public folder takes a separate,
            # audited export step. No build stamp: a commit is an internal identifier.
            try:
                from core.input_provenance import current as _prov
                if not _prov().publishable:
                    # a public report is never produced for a personal or undeclared input
                    raise RuntimeError("input provenance is not publishable (personal or undeclared)")
                from report.reader_text import reader_text as _reader_text
                _pub = output_path.parent / "economics-public.html"
                emit_text(_pub, _reader_text(render_findings_first(econ_payload, public=True)),
                          writer_id="pipeline.public_report", artifact_kind=ArtifactKind.HTML_REPORT)
                log(f"  Public demonstration report (allowlist): {_pub}")
            except Exception as _pe:      # noqa: BLE001
                log(f"  WARNING: public demonstration report not written: {_pe}")

            # HEMA UNCERTAINTY PAGE: the pooled reference case's uncertainty in
            # three layers (plain-language summary, decision brief, technical
            # report), from `econ_payload.uncertainty.hema`. A page that cannot
            # be built says so; it never takes the other artifacts with it.
            try:
                from report.uncertainty_report import render_uncertainty_report
                _uh = output_path.parent / "uncertainty.html"
                emit_text(_uh, _stamp_html(render_uncertainty_report(econ_payload)),
                          writer_id="pipeline.uncertainty_report",
                          artifact_kind=ArtifactKind.HTML_REPORT)
                log(f"  Economic uncertainty (HEMA layers): {_uh}")
            except Exception as _ue:      # noqa: BLE001
                log(f"  WARNING: uncertainty page not written: {_ue}")

            _rec = reconcile_paths(econ_payload)
            emit_text(output_path.parent / "economics-reconciliation.txt",
                      format_reconciliation(_rec) + "\n",
                      writer_id="pipeline.economics_reconciliation",
                      artifact_kind=ArtifactKind.TEXT_RECONCILIATION)
            # "RECONCILED" WAS THE WRONG WORD, and it manufactured a
            # contradiction. `reconcile_paths` emits a row only when a
            # pathway was priced by BOTH the curated and the parametric
            # model, so it can compare them -- it is a cross-model
            # DISAGREEMENT report. A run logging "20 findings · 0 reconciled
            # pathway(s)" beside a $5,511 headline read as "the headline has
            # no pathway behind it", when it meant "no pathway had two
            # independent models to cross-check". Those are different facts,
            # and the headline's backing is established elsewhere.
            log(f"  Economics payload saved: {_pj} "
                f"({len(econ_payload.findings)} findings · "
                f"{len(_rec)} pathway(s) priced by both models and "
                f"cross-checked)")
        except Exception as _pe:
            log(f"  WARNING: economics payload failed: {_pe}")

    # PARTNER FILES (project, Phase 9): their own files beside the reports, outside the payload block, so a payload failure cannot
    # take them along; nothing in report.html, economics.html or the payload links to them or embeds them
    _write_partner_files(partner_artifacts, output_path.parent)

    # Personal economic-impact sheet — standalone economic_analysis.html
    if personal_econ is not None and render_economic_analysis_html is not None:
        try:
            # WRITTEN WHENEVER THERE IS A PAYLOAD. Gating on personal-sheet
            # items dropped the sheet, and the consolidated page built from
            # it, for every genome without bloodwork once the second pricing
            # paths were collapsed -- and with them the canonical headline
            # and the ledger of findings reported without a figure.
            if personal_econ.get("available") or econ_payload is not None:
                econ_path = output_path.parent / "economic_analysis.html"
                emit_text(
                    econ_path,
                    # The payload carries the genome-specific reference case.
                    # It is built at build_report_payload() well above this
                    # point and was already in scope; the sheet simply never
                    # asked for it, which is why the varying figure rendered
                    # nowhere. `None` is tolerated by the renderer.
                    _stamp_html(render_economic_analysis_html(
                        personal_econ, file_label=file_label,
                        payload=econ_payload)),
                    writer_id="pipeline.economic_analysis",
                    artifact_kind=ArtifactKind.HTML_REPORT)
                # One consolidated page carrying every economic result, so
                # the pooled analysis and the individual sheet are no longer in
                # two separate artifacts a reader has to know to look for.
                try:
                    _all_econ = output_path.parent / "economics.html"
                    emit_text(_all_econ, _stamp_html(
                        _build_consolidated_econ_page(
                            output_path.read_text(encoding="utf-8"),
                            econ_path.read_text(encoding="utf-8"),
                            file_label)),
                        writer_id="pipeline.consolidated_economics",
                        artifact_kind=ArtifactKind.HTML_REPORT)
                    log(f"  Consolidated economics saved: {_all_econ}")
                except Exception as _ce:
                    log(f"  WARNING: consolidated economics page failed: {_ce}")


                # Not "modeled net benefit": that sum is a legacy, unqualified
                # total across personal-sheet items and is not the headline.
                # The qualified headline is on the canonical surface.
                _qh = (((econ_payload.qualified_economics or {})
                        .get("reconciliation") or {})
                       .get("headline_value")
                       if econ_payload is not None else None)
                log(f"  Economic-impact analysis saved: {econ_path} "
                    f"(qualified headline "
                    f"{'not available' if _qh is None else f'{_qh:,}'} · "
                    f"{personal_econ['n_items']} unqualified personal-sheet "
                    f"item(s), not totaled)")
                # NO SUM AND NO VERDICT. The log printed the cross-item total
                # the payload withholds ("legacy sum 9,223") and the verdict
                # drawn from it; a run log is read as the run's answer.
        except Exception as e:
            log(f"  WARNING: Economic-analysis HTML failed: {e}")
