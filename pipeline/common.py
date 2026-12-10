# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Shared imports and helpers for the pipeline stages.

Layer: L4 orchestration. Everything here was module level in the single-file `pipeline.py` and is unchanged: the
imports the stages use (many come through `analyze`, the historical facade), optional modules that may be missing,
and small helpers. Each stage module in `pipeline/stages/` imports from here, by name, exactly what it uses.
"""

from __future__ import annotations

import argparse
import datetime
import html as _h
import json
import os
import sys
from pathlib import Path
from typing import TYPE_CHECKING, Any, cast

from core.artifact_emission import (ArtifactKind, ArtifactSensitivity, emit_bytes,
                                    emit_json, emit_text, open_for_write)
from core import artifact_emission as _emit

from pipeline.modules import _failed as _record_import_failure  # each guard below records a failure

if TYPE_CHECKING:
    # For mypy only, as in `pipeline/modules.py`: each name a failed import below leaves as None, typed as its
    # function or None, so a call made without a None check fails the type check.
    import interpret.run
    import pgx.pharmgkb
    import pgx.top_drugs
    import report.renderers
    from core.contracts import QcResult, SexContext
    from pipeline.modules import _optional
    from risk.contracts import ClinicalVariantsResult

    run_batched_interpretation = _optional(interpret.run.run_batched_interpretation)
    render_canonical_economic_summary = _optional(report.renderers.render_canonical_economic_summary)
    analyze_pharmgkb_clinical = _optional(pgx.pharmgkb.analyze_pharmgkb_clinical)
    analyze_top_drugs = _optional(pgx.top_drugs.analyze_top_drugs)

try:
    from interpret.run import (FLAG_ENV as INTERPRETATION_FLAG_ENV,
                               batched_interpretation_enabled,
                               run_batched_interpretation)
except ImportError as _exc:  # pragma: no cover - optional subsystem
    _record_import_failure(_exc)
    INTERPRETATION_FLAG_ENV = "GENOMELENS_BATCHED_INTERPRETATION"

    def batched_interpretation_enabled() -> bool:
        return False

    run_batched_interpretation = None

# Imported from where each name is defined. Optional analysis modules come through pipeline.modules, which
# leaves a name as None when its module cannot be imported.
from core.console import log
from core.paths import SCRIPT_DIR
from core.version import REPORT_VERSION
from core.tier1 import load_snp_database, parse_dna_file, tier1_lookup
from interpret.legacy.categories import (
    cross_category_synthesis, retry_failed_categories, tier2_analysis, write_failed_categories,
)
from interpret.legacy.module_ai import _build_module_context, ai_interpret_modules
from pipeline.modules import (
    PROFESSIONAL_MODULES_LOADED, analyze_addiction_genetics, analyze_ancestral_story, analyze_ancestry,
    analyze_ancient_dna, analyze_blood_type, analyze_carriers, analyze_clinical_variants, analyze_deep_ancestry,
    analyze_detox, analyze_environmental_optimization, analyze_exercise, analyze_expanded_pgs, analyze_family_planning,
    analyze_gene_detection, analyze_genetic_age, analyze_gut_health, analyze_health_economics, analyze_hla,
    analyze_holistic_synthesis, analyze_immunogenetics, analyze_life_stage_playbook, analyze_local_ancestry,
    analyze_medications, analyze_metal_oxidative, analyze_mr, analyze_mt_haplogroup, analyze_multi_person,
    analyze_neurochemistry, analyze_novel_variants, analyze_nutrition, analyze_personal_economics,
    analyze_pgx, analyze_phewas, analyze_polygenic_scores, analyze_polygenic_traits, analyze_reproductive,
    analyze_urologic, analyze_value_of_information, analyze_wellness, analyze_y_haplogroup,
    build_carrier_report, build_emergency_card, build_personalized_plan, build_supplement_stack,
    clinical_marker_value, collect_references_used, compare_bloodwork, detect_interactions, detect_roh,
    diff_runs, evaluate_counseling_triggers, export_fhir, generate_narrative_report, html_to_pdf,
    imputation_available, impute_genotypes, pdf_backend_available, predict_traits, render_ancient_dna_html,
    render_bloodwork_html, render_carrier_html, render_diff_text, render_economic_analysis_html, render_exercise_html,
    render_multi_person_html, render_nutrition_html, render_plan_html, render_supplements_html, run_chat,
    run_qc, simulate_pgx, smart_html_to_pdf, weasyprint_available,
)

# Bulk re-export: bring every symbol the orchestration body references into
# this module's namespace. The split between "library functions" (defined in
# analyze.py) and "orchestration" (this file) is intentional — analyze.py
# remains the canonical home for the small, well-tested helpers; pipeline.py
# owns the long sequencing logic.
from report.renderers import build_html_report

try:
    # Optional so an older renderer module cannot break the pipeline; the
    # injection below is guarded on this being non-None.
    from report.renderers import (CANONICAL_ECON_SLOT,
                                  render_canonical_economic_summary)
except ImportError as _exc:  # pragma: no cover
    _record_import_failure(_exc)
    render_canonical_economic_summary = None
    CANONICAL_ECON_SLOT = ""

# Capture the module-load error for the PROFESSIONAL_MODULES_LOADED branch.
try:
    from pipeline.modules import _MODULE_LOAD_ERROR
except ImportError:
    _MODULE_LOAD_ERROR = ""

try:
    from pgx.pharmgkb import analyze_pharmgkb_clinical
except ImportError as _exc:
    _record_import_failure(_exc)
    analyze_pharmgkb_clinical = None

try:
    from pgx.top_drugs import analyze_top_drugs
except ImportError as _exc:
    _record_import_failure(_exc)
    analyze_top_drugs = None


def _render_longevity_html(integrated: dict, file_label: str = "") -> str:
    import html as _h
    def esc(s) -> str:
        return _h.escape(str(s) if s is not None else "")
    summary = integrated["executive_summary"]
    lon = integrated["longevity_composite"]
    plan = integrated["year_long_plan"]

    facts = "".join(f"<li>{esc(f)}</li>" for f in summary["key_facts"])
    actions = "".join(f"<li>{esc(a)}</li>" for a in summary["top_three_actions_this_week"])
    daily = "".join(f"<li>{esc(d)}</li>" for d in summary["non_negotiable_daily"])
    weekly = "".join(f"<li>{esc(d)}</li>" for d in summary["weekly_floors"])

    comp_rows = "".join(
        f"<tr><td>{esc(c['component'])}</td>"
        f"<td><strong>{c['score']}</strong></td>"
        f"<td>{int(c['weight']*100)}%</td></tr>"
        for c in lon["components"]
    )

    lever_rows = "".join(
        f"<tr><td><strong>{esc(lev['lever'])}</strong></td>"
        f"<td>{lev['current_score']}</td>"
        f"<td>{esc(lev['improvement_action'])}</td></tr>"
        for lev in lon["biggest_levers"]
    )

    plan_rows = "".join(
        f"<tr><td>{esc(b['mesocycle'])}</td><td>{esc(b['weeks'])}</td>"
        f"<td>{esc(b['exercise_focus'])}</td>"
        f"<td>{esc(b['nutrition_focus'])}</td>"
        f"<td>{esc('; '.join(b['labs_to_recheck']))}</td>"
        f"<td>{esc(b['goal_milestone'])}</td></tr>"
        for b in plan
    )

    return f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<title>Longevity Composite{(' — ' + esc(file_label)) if file_label else ''}</title>
<style>
body {{ font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
        color:#222; max-width:1100px; margin:24px auto; padding:0 16px; }}
h1 {{ font-size:1.6em; border-bottom:2px solid #333; padding-bottom:6px; }}
h2 {{ font-size:1.2em; margin-top:28px; padding-bottom:4px; border-bottom:1px solid #eee; }}
.card {{ background:#fcfcfd; border:1px solid #e2e2e6; border-radius:10px; padding:14px 16px; margin:10px 0; }}
.score-hero {{ font-size:3em; color:#1e6091; font-weight:600; }}
table {{ width:100%; border-collapse:collapse; }}
th,td {{ padding:8px 10px; border-bottom:1px solid #eee; text-align:left; vertical-align:top; }}
th {{ background:#f9f9f9; }}
</style></head><body>
<h1>Longevity Composite &amp; Integrated Plan</h1>

<h2>Executive Summary</h2>
<div class="card">
  <div class="score-hero">{lon['composite_score']}/100</div>
  <p><strong>{esc(lon['tier'])}</strong></p>
  <p>{esc(lon['interpretation'])}</p>
</div>

<h2>Key Facts</h2>
<div class="card"><ul>{facts}</ul></div>

<h2>Top 3 Actions This Week</h2>
<div class="card"><ol>{actions}</ol></div>

<h2>Non-Negotiable Daily / Weekly</h2>
<div class="card">
  <strong>Daily</strong><ul>{daily}</ul>
  <strong>Weekly floors</strong><ul>{weekly}</ul>
</div>

<h2>Component Breakdown</h2>
<div class="card">
  <table><tr><th>Component</th><th>Score</th><th>Weight</th></tr>{comp_rows}</table>
</div>

<h2>Biggest Improvable Levers</h2>
<div class="card">
  <table><tr><th>Lever</th><th>Current</th><th>Improvement Action</th></tr>{lever_rows}</table>
</div>

<h2>Year-Long Integrated Plan</h2>
<div class="card">
  <table style="font-size:0.88em">
    <tr><th>Mesocycle</th><th>Weeks</th><th>Exercise focus</th><th>Nutrition focus</th><th>Labs to recheck</th><th>Milestone</th></tr>
    {plan_rows}
  </table>
</div>

<p style="margin-top:30px;color:#5f6670;font-size:0.85em">
Not medical advice. The composite score integrates genetic and capacity inputs only;
actual longevity outcomes are dominated by behavior. Use this as a strategic map for
where to spend your effort over the next year.
</p>
</body></html>"""


def _stamp_html(html: str) -> str:
    """Append the build marker to a companion page before it is written.

    Every companion page lands in the same directory as the main report, and
    the pipeline does not clear that directory — deleting a user's files to
    guarantee freshness would be a worse cure than the disease. So instead each
    page says which commit produced it, and a leftover from an earlier run is
    identifiable by reading it rather than by trusting the timestamp. This is
    the write chokepoint: one place, so a page added later cannot miss it.
    """
    from core import build_stamp
    from report.reader_text import reader_text
    html = reader_text(html)
    marker = build_stamp.build_stamp()["marker"]
    if 'class="sheet"' in html:
        # A fixed-pagination document. Appending a visible block after the last
        # page box adds a blank ninth page to an eight-page report, so the
        # marker goes in as a comment: still the first thing `marker_in` finds
        # when the file is read, which is what the stamp is for. Those
        # documents already print the build id in their own audit section.
        # Marker on its own line so `marker_in` returns it clean,
        # without the comment terminator trailing behind it.
        tag = f"<!--\n{marker}\n-->"
    else:
        # the page's muted text color where it has one; on a page without that token the color is invalid and the stamp inherits the page's text color
        tag = (f'<div style="font-size:11px;color:var(--muted);margin-top:18px;'
               f'font-family:ui-monospace,Menlo,monospace">{marker}</div>')
    # inside the page's main landmark, which `reader_text` gives every page (E-326), so the stamp is not content outside a landmark
    end = html.rfind("</main>")
    if end >= 0:
        return html[:end] + tag + html[end:]
    return (html.replace("</body>", tag + "</body>", 1)
            if "</body>" in html else html + tag)


def _no_pooled_note() -> str:
    """ECON-PRINT-01: what an empty pooled section prints, and why it is empty (report/assemble.py withholds it in personal mode)."""
    from core import privacy_mode as _pm
    why = ('This is a personal run: the pooled cost-effectiveness view builds its figures outside the evidence-qualification '
           'gate, so a personal run does not print it.' if _pm.active_mode() is _pm.ExecutionMode.PERSONAL_LOCAL else
           'The value-of-information model returned no result for this run, so there was nothing to pool.')
    return f'<p class="econ-model" style="color:#48545f">No separate pooled view was produced for this run. {why}</p>'


def _build_consolidated_econ_page(report_html: str, sheet_html: str,
                                  file_label: str) -> str:
    from report.components.report_layout_css import LIGHT_TOKENS as _LIGHT_TOKENS
    """One page carrying every economic result the run produced.

    WHY THIS EXISTS. The economics were split across two artifacts: the pooled
    payer analysis, the correction banners, the CEAC, the statistical-correction
    chain and the cohort projection all rendered inside ``report.html``, while
    the individual's sheet was its own two-page ``economic_analysis.html``.
    Anyone opening the sheet saw a correct but partial picture and had no way to
    know the rest existed — a reader cannot be expected to grep a 750 KB report
    for the other half of an answer.

    Sections are LIFTED from the generated report rather than re-rendered, which
    matters: re-rendering would create a second code path that could drift from
    the report, and drift between two views of one number is the exact defect
    this project spent a long time removing. Here there is one computation and
    two presentations of it, so they cannot disagree.
    """
    import re as _re

    def _section(html: str, sec_id: str) -> str:
        m = _re.search(rf'<section[^>]*id="{_re.escape(sec_id)}"', html)
        if not m:
            return ""
        i, depth = m.start(), 0
        for t in _re.finditer(r"<section\b|</section>", html[i:]):
            depth += 1 if t.group(0).startswith("<section") else -1
            if depth == 0:
                return html[i:i + t.end()]
        return ""

    # A style marked `data-section-only` belongs to one main-report section this page does not lift (the Ancient
    # DNA section, whose novelty content stays out of every economic output); every other style comes across.
    styles = "\n".join(m.group(0) for m in
                       _re.finditer(r"<style[^>]*>.*?</style>", report_html, _re.S)
                       if "data-section-only" not in m.group(0).split(">", 1)[0])
    sheet_styles = "\n".join(m.group(0) for m in
                             _re.finditer(r"<style[^>]*>.*?</style>", sheet_html, _re.S))
    voi = _section(report_html, "value-of-information")
    econ = _section(report_html, "health-economics")
    commercial = _section(report_html, "commercial-cost")      # the retail comparison, apart from every value (external review, P2)
    body = _re.search(r"<body[^>]*>(.*)</body>", sheet_html, _re.S)
    sheet_body = body.group(1) if body else ""
    # the page holds one main landmark around everything (E-326); the lifted sheet's own <main> becomes a plain block inside it
    sheet_body = _re.sub(r"<(/?)main\b", r"<\1div", sheet_body)

    nav = """
<div style="background:#f7f9fb;border:1px solid #e3e7ec;border-radius:10px;
     padding:12px 16px;margin:16px 0">
  <strong style="color:#12467a">What is on this page</strong>
  <ol style="margin:6px 0 0 18px;padding:0;color:#48545f;line-height:1.7">
    <li><a href="#econ-personal" style="color:#12467a">Economic results by finding</a>
      &mdash; what was found, the decision each bears on, the modeled value with its
      evidence class, and what was not quantified (brief 2026-10-22: the results lead)</li>
    <li><a href="#econ-payer" style="color:#12467a">Pooled cost-effectiveness</a>
      &mdash; the payer view: findings combined once per condition, adherence
      charged, every correction shown beside the figure it replaced</li>
    <li><a href="#econ-detail" style="color:#12467a">Per-finding detail and
      cohort projection</a></li>""" + ("""
    <li><a href="#econ-commercial" style="color:#12467a">Commercial cost</a>
      &mdash; what the same testing costs to buy, apart from every value</li>""" if commercial else "") + """
  </ol>
</div>"""

    return f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Health economics &mdash; {_h.escape(str(file_label))}</title>
{styles}{sheet_styles}
<style>
  /* the page's sections write fixed light-theme colors, and the main report's light-card rules are not lifted here, so the whole page is
     drawn in the light palette whatever the browser's scheme (in dark mode its text measured 1.04 to 3.23 to 1 on near-black) */
  :root {{ {_LIGHT_TOKENS}color-scheme:light }}
  @media print {{ details > summary {{ display:none }}
    .econ-break {{ break-before:page; page-break-before:always }}
    .econ-h2 {{ break-after:avoid; page-break-after:avoid }}
    table, svg {{ break-inside:avoid }} thead {{ display:table-header-group }} }}
  .econ-h2 {{ font-size:19px; margin:20px 0 4px; padding-bottom:5px;
              border-bottom:2px solid #e3e7ec }}
</style></head>
<body class="wrap" style="max-width:1080px;margin:0 auto;padding:20px"><main id="page-main">
<h1 style="margin:0">Health economics</h1>
<div style="color:#57606a;font-size:13px;margin-top:4px">
  Every economic result from this run, in one place. Source:
  <code>{_h.escape(str(file_label))}</code></div>
{nav}
<h2 class="econ-h2" id="econ-personal">1 &middot; Economic results by finding</h2>
{sheet_body}
<div class="econ-break"></div>
<h2 class="econ-h2" id="econ-payer">2 &middot; Pooled cost-effectiveness</h2>
{voi or _no_pooled_note()}
{'<div class="econ-break"></div>' if voi else ''}
<h2 class="econ-h2" id="econ-detail">3 &middot; Per-finding detail and cohort projection</h2>
{econ}
{('<div class="econ-break"></div><h2 class="econ-h2" id="econ-commercial">4 &middot; Commercial cost</h2>' + commercial) if commercial else ""}
</main></body></html>"""


def _age_attribute(explicit_age, age_source, bloodwork_result) -> dict:
    """The run's age with its provenance, as a `PersonAttribute` dict.

    --age with --age-source: a STATED ASSUMPTION (the source says why);
    --age alone: the person's self-report; else the bloodwork's clinical age,
    an observation; else unknown. The number is the one `resolve_age` gives,
    so the value and its provenance cannot part company.
    """
    from core.person_attribute import (observed, stated_assumption, unknown,
                                       user_supplied)
    from wellness.life_stage_playbook import resolve_age as _ra
    age = _ra(explicit_age, bloodwork_result)
    if age is None:
        return unknown("age", "no age from --age or bloodwork").as_dict()
    if explicit_age is not None and str(age_source or "").strip():
        return stated_assumption(
            "age", float(age), str(age_source).strip()).as_dict()
    if explicit_age is not None:
        return user_supplied("age", float(age),
                             "self-reported with --age").as_dict()
    return observed("age", float(age),
                    "from the bloodwork's clinical context").as_dict()


_ADMIXED_AMERICAN_NOTE = ("the ancestry module's 'Admixed American' group (1000 Genomes AMR) is read as the 'Hispanic' group of the carrier-frequency tables; those tables describe US Hispanic and Latino populations, "
                          "and a person in this group may be mostly Native American, for whom they are approximate")


def _resolve_ancestry(ancestry_result):
    """Ancestry for carrier-frequency work, carrying where it came from.

    Two call sites previously wrote `ancestry="European"`: one derived it from
    the ancestry result and fell back to the literal, the other ignored the
    ancestry result entirely. Carrier frequency varies more than tenfold across
    populations, so the literal is not a harmless default -- it silently sets a
    figure the report then attributes to the person.

    Returns a `PersonAttribute` so a caller can use `.value` and a renderer can
    ask whether it may be stated as fact.
    """
    from core.person_attribute import model_default, observed
    known = ("Ashkenazi", "African", "East Asian", "South Asian",
             "Hispanic", "Mediterranean", "European")
    label = ""
    try:
        label = str((ancestry_result or {}).get("primary_population")
                    or (ancestry_result or {}).get("population") or "")
    except (AttributeError, TypeError):     # an ancestry result that is not a mapping
        label = ""
    # The ancestry module's call carries the 1000 Genomes superpopulation CODE ("EUR", "AFR", ...) in `primary_population`; the value stage reads it as a code, this resolver as a name. A bare code is the
    # name's own group, so it is read as that (the panel call of `ancestry/pc_call.py` was the first real call to carry one: before it, a code fell to the labeled European default for every person).
    from ancestry.pca import SUPERPOP_LONG
    if label.strip().upper() in SUPERPOP_LONG:
        label = SUPERPOP_LONG[label.strip().upper()]
    for cand in known:
        if cand.lower() in label.lower():
            return observed("ancestry", cand,
                            f"matched '{cand}' in the ancestry result")
    # THE ANCESTRY MODULE'S OWN NAME FOR THE 1000 GENOMES AMR GROUP (ledger E-162 and E-350; Lane A's conditions, agreed): `ancestry.pca.SUPERPOP_LONG` calls it "Admixed American", which contains none
    # of the labels above, so a genome the module had called AMR fell to the European model default as if no call had been made. The carrier-frequency tables and the HLA strata have a Hispanic group and no
    # Native American one, so the call is read as Hispanic, and the note says so and says it is approximate. Exact: "African American" is caught above as African, a bare "American" and any other label
    # (Oceanian, Middle Eastern) still fall to the labeled default.
    if "admixed american" in label.lower():
        return observed("ancestry", "Hispanic", _ADMIXED_AMERICAN_NOTE)
    return model_default(
        "ancestry", "European",
        "no population was established by the ancestry module; this is the "
        "carrier-frequency default and is not a claim about this person")


def _verified_public_source(url) -> bool:
    try:
        from core.public_allowlist import APPROVED_SOURCES, url_matches_source
    except ImportError:
        return False
    return any(url_matches_source(src, url) for src in APPROVED_SOURCES
               if src != "SYNTHETIC")


def resolve_stated_sex(qc_result: QcResult | None, stated: str | None,
                       log=print, stated_source: str | None = None, karyotype: dict | None = None) -> QcResult | None:
    """ONE PLACE WHERE SEX IS RESOLVED, right after QC, so every section that
    reads `qc_result["inferred_sex"]` (PRS, carriers, family planning, the
    economics) agrees. Precedence (2026-09-26):

      1. verified public source metadata: --sex with --sex-source on an
         approved public host (a public sample's published profile);
      2. validated genomic inference (core.qc: parsed calls, or the VCF's
         own non-PAR chrX);
      3. an operator's --sex without a verified source, only where the DNA
         did not determine sex, labeled unverified;
      4. unresolved.

    A conflict between a used and an unused source is logged and recorded,
    never silently resolved. `sex_context` carries the state
    (SEX_KNOWN_FEMALE / SEX_KNOWN_MALE / SEX_UNRESOLVED) and its source.

    THE SEX-CHROMOSOME COPY NUMBER (RC9, 2026-12-04). `karyotype` is the call `core.sex_karyotype` makes from the X and Y depth (or, without an alignment,
    the weaker call from the calls). For an aneuploid constitution (47,XXY and the others) it IS the genomic sex: a Y is present, so the person is male, though
    a genotype-only read of two X copies says female or inconclusive. For XX and XY it only fills a sex the calls could not settle. The call, with its ratios,
    confidence and basis, is kept on `qc_result["sex_karyotype"]` and the X copy number on `qc_result["x_copies"]`, which is what X-linked readings use."""
    if qc_result is None:
        return None
    from econ.totals.modeled_total import sex_state
    measured = qc_result.get("inferred_sex")
    genomic = measured if measured in ("male", "female") else None
    k = karyotype if (karyotype and karyotype.get("karyotype")) else None
    if k is None:
        _calls = qc_result.get("sex_calls_counts") or {}
        if _calls and not genomic:
            from core.sex_karyotype import from_calls
            k = from_calls(_calls.get("y_called", 0), _calls.get("y_hom", 0), _calls.get("x_called", 0), _calls.get("x_het", 0))
    karyotype_sex = None
    if k:
        qc_result["sex_karyotype"] = k
        qc_result["x_copies"] = k.get("x_copies")
        if k.get("aneuploid") or (not genomic and k.get("confidence") in ("high", "medium")):
            karyotype_sex = k.get("sex")
            if genomic and genomic != karyotype_sex:
                log(f"  Sex chromosomes: the depth reads {k['karyotype']}; the genotype calls read {genomic} because of the two X copies. Sex is {karyotype_sex} ({k['confidence']} confidence).")
            elif k.get("aneuploid"):
                log(f"  Sex chromosomes: the depth reads {k['karyotype']} ({k['confidence']} confidence; {k.get('label')}).")
            genomic = karyotype_sex
    s: str | None = str(stated or "").strip().lower()
    s = s if s in ("male", "female") else None
    ctx: SexContext = {"state": None, "source": None, "detail": None, "conflict": None}
    final: str | None
    source: str | None
    detail: Any
    if s and stated_source and _verified_public_source(stated_source):
        final, source, detail = s, "verified_public_metadata", stated_source
        if genomic and genomic != s:
            # TWO VALIDATED SOURCES DISAGREE (a sample swap or a metadata
            # error): which pathways apply is uncertain, so sex-dependent
            # pathways are WITHHELD -- shown on both branches -- not decided
            # by precedence.
            ctx["conflict"] = {"public_metadata": s, "genomic": genomic}
            final, source = None, "conflict_withheld"
            detail = {"public_metadata": stated_source,
                      "genomic": qc_result.get("sex_evidence")}
            log(f"  SEX CONFLICT — public metadata says {s}, the DNA reads "
                f"{genomic}; sex-dependent pathways withheld (SEX_UNRESOLVED)")
    elif genomic:
        final, source, detail = genomic, ("read_depth_karyotype" if karyotype_sex else "genomic_inference"), (k if karyotype_sex else qc_result.get("sex_evidence"))
        if s and s != genomic:
            ctx["conflict"] = {"stated_unverified": s, "genomic": genomic}
            log(f"  SEX CONFLICT — --sex {s} ignored; the DNA reads {genomic}")
    elif s:
        final, source, detail = s, "operator_stated_unverified", None
        log(f"  Sex: {s} (stated with --sex; the DNA did not determine sex)")
    else:
        final, source, detail = None, None, None
    if final:
        qc_result["inferred_sex"] = final
    elif source == "conflict_withheld":
        qc_result["inferred_sex"] = ("unknown — sex sources conflict (public "
                                     "metadata and the DNA disagree)")
    labels: dict[str | None, str] = {"verified_public_metadata": "public_metadata",
                                     "genomic_inference": "measured",
                                     "read_depth_karyotype": "measured",
                                     "operator_stated_unverified": "stated"}
    qc_result["sex_source"] = labels.get(source)
    ctx.update({"state": sex_state(final), "source": source, "detail": detail})
    qc_result["sex_context"] = ctx
    return qc_result


#: Brand names mapped to the generic the decisions match (audit round 5).
_BRANDS = {"plavix": "clopidogrel", "coumadin": "warfarin", "jantoven": "warfarin",
           "zyloprim": "allopurinol", "aloprim": "allopurinol",
           "tegretol": "carbamazepine", "carbatrol": "carbamazepine",
           "equetro": "carbamazepine", "ziagen": "abacavir", "epzicom": "abacavir",
           "triumeq": "abacavir", "xeloda": "capecitabine",
           "camptosar": "irinotecan", "celexa": "citalopram"}


def intake_list(value: str | None) -> list[str]:
    """A comma-separated intake list of names that are not drugs (--already-known): stripped, empty entries dropped, the person's
    own spelling kept (the economics matches gene symbols case-insensitively)."""
    return [x.strip() for x in str(value or "").split(",") if x.strip()]


def intake_drugs(value: str | None) -> list[str]:
    """A comma-separated intake list (--planned-drugs, --current-drugs),
    lower-cased and stripped, brand names mapped to generics; empty entries
    dropped."""
    out = []
    for x in str(value or "").split(","):
        x = x.strip().lower()
        if not x:
            continue
        for brand, generic in _BRANDS.items():
            if brand in x:
                x = x.replace(brand, generic)
        out.append(x)
    return out


def _provenance_path(args) -> str:
    """The file the person supplied, not the one-sample copy made for a multi-sample VCF."""
    return str(getattr(args, "original_dna_file", None) or getattr(args, "dna_file", "") or "")


def _with_original_identity(qc: QcResult, original: str, view: str, sample) -> QcResult:
    """The QC record naming the ORIGINAL input. Parsing ran on a one-sample copy, whose hash is not the person's file; the report
    and the payload carry the original file's SHA-256, and the copy's own hash and the chosen column are recorded beside it."""
    from core.qc import _file_sha256
    full = _file_sha256(original)
    out = qc.copy()
    out.update({"file_path": original, "file_sha256": full, "file_hash": (full[:16] if full != "unavailable" else full),
                "analysed_sample": {"sample_column": sample, "one_sample_copy_sha256": qc.get("file_sha256"),
                                    "note": "the original file lists several sample columns; this one was analyzed through a one-sample copy"}})
    return out


def bloodwork_meta(args, qc_result: QcResult | None) -> dict:
    """The metadata dict handed to the bloodwork path.

    CHRONOLOGICAL AGE IS AN EXPLICIT INPUT, NOT A LAB. This dict previously
    carried only `sex`, so a run invoked with `--age 24` and an otherwise
    complete panel reported "PhenoAge needs ... Chronological age". The age
    was supplied, parsed and used elsewhere in the same run -- the
    life-stage playbook highlighted the right decade -- but it never
    entered the bloodwork path, and PhenoAge looks for it only in this dict
    or in the labs themselves. The CLI value was correct and simply never
    arrived.

    Extracted from `run_pipeline` so the wiring is testable. Inline, a
    mutant that dropped the age survived the whole suite: every test called
    `compare_bloodwork` directly with its own meta and none exercised this
    construction.

    The key is set ONLY when a value exists. `compare_bloodwork` falls back
    to a file-supplied age with `if "age" not in meta`, and writing None
    here would satisfy that test and suppress the fallback.
    """
    meta: dict = {"sex": (qc_result or {}).get("inferred_sex")}
    cli_age = getattr(args, "age", None)
    if cli_age is not None:
        meta["age"] = float(cli_age)
    return meta


def stated_body_size(args) -> tuple[float | None, float | None]:
    """(--weight-kg, --height-cm) as floats, None for one not given.

    Extracted from `run_pipeline` for the reason `bloodwork_meta` is: inline, a mutant that dropped either value survived every
    test, because none of them exercised the construction of the supplement call. The values reach only the supplement dosing."""
    def one(name: str) -> float | None:
        v = getattr(args, name, None)
        try:
            return None if v is None else float(v)
        except (TypeError, ValueError):
            return None
    return one("weight_kg"), one("height_cm")


def _biological_age_summary_line(bloodwork_result, bloodwork_supplied: bool) -> str:
    """The biological-age line for the closing summary.

    WHY ABSENCE IS PRINTED TOO. Biological age is Levine PhenoAge, which needs
    nine lab markers and a chronological age; it cannot be derived from DNA.
    When no labs are supplied it is simply not computed -- and because the
    summary previously said nothing at all, a run without `--bloodwork` looked
    identical to a run where the metric had been removed. Naming the missing
    input costs one line and answers the question before it is asked.
    """
    adv = ((bloodwork_result or {}).get("clinical") or {}).get("advanced") or {}
    bio = adv.get("biological_age") or {}
    pa = bio.get("phenoage")
    if pa is None:
        if not bloodwork_supplied:
            return ("Biological age:   not computed — needs lab values "
                    "(--bloodwork); it cannot be derived from DNA")
        # NAME THE ACTUAL CAUSE. This line used to assert insufficient lab
        # coverage unconditionally, which is only one of the two ways the
        # clock goes missing. The other is that computing it RAISED -- as it
        # did on 2026-09-22, when a NameError in the bloodwork renderer
        # aborted the section and this line reported 32 successfully ingested
        # markers as a coverage gap. Diagnosing a crash as a data problem
        # sends the reader to fix their labs.
        gap = (adv or {}).get("biological_age_unavailable") or {}
        missing = gap.get("missing") or []
        if missing:
            return ("Biological age:   not computed — PhenoAge needs "
                    + ", ".join(str(m) for m in missing)
                    + " and the supplied labs did not include "
                    + ("it" if len(missing) == 1 else "them"))
        if adv:
            return ("Biological age:   not computed — labs were supplied and "
                    "the advanced-indices block was built, but it carries no "
                    "biological_age and named no missing marker. That is a "
                    "computation failure, not a coverage gap; check the run "
                    "log for a warning from the bloodwork section")
        return ("Biological age:   not computed — labs were supplied but the "
                "advanced-indices block is absent entirely, so the clock "
                "never ran. Check the run log for a bloodwork warning; this "
                "is not a statement about lab coverage")

    chron, accel = bio.get("chronological"), bio.get("accel")
    # NAME THE MODEL. "Biological age" is ambiguous across three different
    # things in this report -- a genetic longevity propensity score, this
    # clinical model, and the methylation clocks it is confused with -- so
    # the line says which one it is.
    line = f"Levine Phenotypic Age:   {pa} yr"
    if chron is not None:
        line += f" · chronological {chron:g}"
    if accel is not None:
        line += f" · {accel:+g} yr"

    # A SYNTHETIC-ASSISTED RESULT IS NOT A MEASURED ONE, and the closing
    # summary is exactly where that distinction gets lost -- a bare number
    # here reads as a clinical finding no matter what bloodwork.html says.
    syn = bio.get("synthetic_inputs") or []
    if syn or bio.get("provenance_status") == "PHENOAGE_CONDITIONAL_TEST":
        names = ", ".join(str(x) for x in syn) or "one or more inputs"
        line += (f"\n                  CONDITIONAL TEST RESULT — {names} "
                 f"{'is a' if len(syn) == 1 else 'are'} synthetic "
                 f"placeholder{'' if len(syn) == 1 else 's'}, not measured "
                 f"labs")
    conflict = bio.get("age_conflict")
    if conflict:
        line += (f"\n                  AGE CONFLICT — --age "
                 f"{conflict['cli']:g} used; the bloodwork file states "
                 f"{conflict['file']:g}")

    # NO OUTPUT-PLAUSIBILITY THRESHOLD HERE, DELIBERATELY. A phenotypic age
    # well below chronological age is a legitimate result, and a magic cutoff
    # on the OUTPUT would reject exactly the findings the measure exists to
    # surface. Correctness belongs at the INPUT: units and representation are
    # validated before the formula runs, and the calculation is withheld when
    # they are ambiguous. See wellness/bloodwork.py.
    return line


def _read_sv_inputs(args: argparse.Namespace, log) -> list:
    """The provider's CNV and SV call files: the ones named on the command line, else `<prefix>.cnv.vcf.gz` / `.sv.vcf.gz` beside the main VCF. A file that cannot be read is
    logged and skipped, never fatal; nothing is sent anywhere."""
    from core.sv_calls import read_sv_vcf, sibling_paths
    paths = {"cnv": getattr(args, "cnv_vcf", None), "sv": getattr(args, "sv_vcf", None)}
    try:
        for kind, found in sibling_paths(args.dna_file).items():
            paths[kind] = paths.get(kind) or found
    except Exception as _e:
        log(f"  WARNING: looking for CNV/SV files beside the input failed ({type(_e).__name__}: {_e}); only files named on the command line are read")
    out = []
    for kind, path in paths.items():
        if not path:
            continue
        try:
            f = read_sv_vcf(path)
            out.append(f)
            log(f"  {kind.upper()} calls: {len(f.calls)} event(s) from {f.n_records} record(s), caller {f.caller}")
        except Exception as e:
            log(f"  {kind.upper()} calls: could not be read ({type(e).__name__}: {e}) from {path}; not used")
    return out


def _write_variant_watch(cvr: ClinicalVariantsResult, build: str, qc_result, output_path, log) -> None:
    """VARIANT WATCH (2026-10-19, risk/variant_watch.py): put the gene-by-gene status and the SMN statement on the result for the report,
    and write the dated snapshot that a later `--compare` diffs against a newer ClinVar release. Beside the report, never in the
    repository; never fatal."""
    # The carried alleles and readable stretches the screen kept (B8) come off the result first, whatever happens below, so they
    # can never reach a payload or a report.
    _carried = cast("dict[str, Any]", cvr).pop("_carried_record", None)      # a private key, not part of the contract
    try:
        from risk import variant_watch as _vw
        cvr["gene_status"] = _vw.gene_status(cvr)
        cvr["smn_statement"] = _vw.smn_statement(cvr)
        snap = _vw.snapshot(cvr, build, (qc_result or {}).get("file_hash"))
        dest = Path(output_path).parent / "variant_watch.json"
        if _carried is not None:
            try:
                snap["carried_variants"] = _write_carried(_carried, dest.parent, log)
            except Exception as e:      # never at the snapshot's cost: it is written without the pointer
                log(f"  Carried variants not kept for re-checks: {e}")
        _drop_unclaimed(dest.parent, snap.get("carried_variants"), log)
        emit_json(dest, snap, indent=2, default=str, writer_id="pipeline.variant_watch",
                  artifact_kind=ArtifactKind.RUN_DIAGNOSTIC, sensitivity=ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH)
        n: dict[str, int] = {}
        for r in cvr["gene_status"]:
            n[r["state"]] = n.get(r["state"], 0) + 1
        log(f"  Variant watch: {len(snap['matches'])} classified matches snapshotted (ClinVar {snap['clinvar'].get('tag')}); "
            f"ACMG genes " + ", ".join(f"{k.lower()} {v}" for k, v in sorted(n.items())))
        home = Path.home()
        if any(str(dest.resolve()).startswith(str(home / d) + "/") for d in ("Desktop", "Documents")) and ".nosync" not in str(dest):
            log("  NOTE: this report folder is under Desktop or Documents, which iCloud may sync; keep genome results in a folder "
                "ending in .nosync if you do not want them uploaded")
    except Exception as e:
        log(f"  Variant watch not written: {e}")


def _drop_unclaimed(folder: Path, ptr: dict | None, say) -> None:
    """Remove a carried-variant or readable-interval file the snapshot does not point to: one left by another input in a reused
    folder, or one a failed write left part way. A re-check never reads it, and it is as sensitive as the genome."""
    from risk import variant_watch as _vw
    stale = ([] if ptr else [_vw.CARRIED_NAME]) + ([] if (ptr or {}).get("readable_intervals") else [_vw.READABLE_NAME])
    for name in stale:
        try:
            (folder / name).unlink(missing_ok=True)
        except OSError as e:
            say(f"  WARNING: {name} from an earlier run could not be removed: {e}")


def _write_carried(rec, folder: Path, say) -> dict:
    """CARRIED VARIANTS AND READABLE INTERVALS (2026-11-23, lane B, B8): what `risk/reanalysis.py` reads in place of the genome,
    written beside the snapshot with a header that says it is as sensitive as the genome. Returns the snapshot's pointer to them,
    with each file's SHA-256 so a re-check refuses a file that is not the one this run wrote."""
    import gzip as _gz
    import hashlib as _hl

    from risk import variant_watch as _vw
    out: dict = {"file": _vw.CARRIED_NAME, "n": rec.n_carried, "readable_intervals": None,
                 "note": "as sensitive as the genome; stays in the run folder, never committed or exported"}
    data = _gz.compress(_vw.CARRIED_HEADER.encode(), mtime=0) + rec.carried_gz
    emit_bytes(folder / _vw.CARRIED_NAME, data, writer_id="pipeline.carried_variants",
               artifact_kind=ArtifactKind.GENOTYPE_INTERMEDIATE, sensitivity=ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH)
    out["sha256"] = _hl.sha256(data).hexdigest()
    if rec.readable_gz is not None:
        bed = _gz.compress(_vw.READABLE_HEADER.format(depth=rec.min_block_depth).encode(), mtime=0) + rec.readable_gz
        emit_bytes(folder / _vw.READABLE_NAME, bed, writer_id="pipeline.carried_variants",
                   artifact_kind=ArtifactKind.GENOTYPE_INTERMEDIATE, sensitivity=ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH)
        out["readable_intervals"] = {"file": _vw.READABLE_NAME, "n": rec.n_intervals, "min_block_depth": rec.min_block_depth,
                                     "sha256": _hl.sha256(bed).hexdigest()}
    say(f"  Kept for re-checks without the genome: {rec.n_carried:,} carried alleles"
        + (f" and {rec.n_intervals:,} readable stretches" if rec.readable_gz is not None else
           " (no reference blocks, so no readable stretches)") + " (as sensitive as the genome; kept in the run folder)")
    return out


def _read_smn_input(args: argparse.Namespace, log, from_reads: dict | None = None) -> dict | None:
    """The provider's DRAGEN SMN caller call (core.smn_calls) as the engine reads it: the file named by --smn-calls, else `<prefix>.smn.tsv` /
    `.targeted.json` beside the main VCF. None when there is no file or it cannot be used (logged, never fatal); nothing is sent anywhere.

    `from_reads` is the engine's reading of the pinned SMNCopyNumberCaller run on the attached alignment (stage 3, `pipeline/read_scans.py`). It answers only when there is no
    provider file, or the file cannot be used: the person's own caller output comes first."""
    from core.smn_calls import SmnFileError, read_smn, smn_sibling_path, vcf_sample
    path = getattr(args, "smn_calls", None)
    try:
        path = path or smn_sibling_path(args.dna_file)
    except Exception as _e:
        log(f"  WARNING: looking for an SMN calls file beside the input failed ({type(_e).__name__}: {_e}); only a file named on the command line is read")
        path = None
    if not path:
        return _smn_from_reads(from_reads, log)
    try:
        call = read_smn(path, sample=vcf_sample(args.dna_file))
    except (SmnFileError, OSError, UnicodeError) as e:
        log(f"  SMN copy number: not used ({e})")
        return _smn_from_reads(from_reads, log)
    log(f"  SMN copy number ({call.file_format}): SMN1 " + ("no call" if call.smn1_cn is None else str(call.smn1_cn))
        + ", SMN2 " + ("no call" if call.smn2_cn is None else str(call.smn2_cn)))
    return call.engine_reading()


def _smn_from_reads(reading: dict | None, emit) -> dict | None:
    """The reading of the SMN caller run on the reads, logged as the file route logs its own, or None when there is none."""
    smn1 = (reading or {}).get("SMN1")
    if not isinstance(smn1, dict):
        return None
    emit(f"  SMN copy number ({smn1.get('caller')}, from the reads): SMN1 " + ("no call" if smn1.get("copies") is None else str(smn1["copies"]))
        + ", SMN2 " + ("no call" if smn1.get("smn2_copies") is None else str(smn1["smn2_copies"])))
    return reading


def _treatable_log(safety: dict) -> str:
    """One clause for the vitamin-treatable condition genes: counts per reading, then every gene with a finding or an unresolved reading."""
    t = {g: s for g, s in safety.items() if s.get("group") == "treatable"}
    if not t:
        return ""
    by: dict = {}
    for s in t.values():
        k = s.get("reading") or s["state"]
        by[k] = by.get(k, 0) + 1
    named = ", ".join(f"{g} {s['reading']}" for g, s in t.items() if s.get("reading") not in ("none", "refused", "other_phenotype", None))
    return (f"; treatable-condition genes ({len(t)}): " + ", ".join(f"{n} {k}" for k, n in sorted(by.items()))
            + (f" [{named}]" if named else ""))
