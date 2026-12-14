# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`build_html_report`: assembles the main HTML report from the section builders.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

import contextvars
from typing import TYPE_CHECKING

from core import report_modes as _modes

from report.components.shared import (
    APOE_INFO, CATEGORY_ORDER, POOLED_NMB_ID, Path, VOI_ID, build_category_map,
    build_gene_detection_html, build_stamp, build_urologic_detection_html, carries_risk_copies,
    claim_qualified, datetime, dosage_sort_key, re,
)
from report.components.html import (
    _cat_id, _completeness, _esc, _local_inference_sentence, _prepend_ai_interpretation,
    _privacy_statement, evidence_zero, md_to_html, risk_indicator, significance_badge, zero_note,
)
from core import provenance_labels as _pl
from core.ai_warning import warning_html as ai_warning_html
from report.components.provenance_label import label_html
from report.dosage import (carrier_probability, estimated_dosage_count, is_no_call, is_unresolved, no_call_count, not_interpreted_count,
                           strand_estimate_of,
                           value_provenance)
from report.evidence_banners import with_lifestyle_line
from report.pages.ancestry import (
    build_ancestral_story_html, build_ancestry_html, build_blood_type_html, build_deep_ancestry_html,
    build_local_ancestry_html,
)
from report.pages.read_scans import render_read_scans_section
from report.pages.ancient_dna import (
    render_ancient_dna_section,
)
from report.pages.carrier import (
    build_carrier_html, build_counseling_html,
)
from report.pages.clinical import (
    build_clinical_variants_html, build_imputation_html, build_keratoconus_html, build_novel_variants_html,
    build_references_html,
)
from report.pages.economics.categories import (
    economic_category_badge, person_perspective_sum_note, strict_test_label,
)
from report.pages.economics.tables import (
    build_economics_html, build_finding_routing_html, build_qualified_economics_html,
)
from report.pages.economics.voi import (
    build_voi_html,
)
from report.pages.family import (
    build_family_planning_html, build_reproductive_html, build_separate_arms_html,
)
from report.pages.haplogroups import (
    build_mtdna_html, build_ydna_html,
)
from report.pages.pgx import (
    build_interactions_html, build_medications_html, build_pgx_html, build_pgx_sim_html, build_pharmgkb_html,
    build_top_drugs_html,
)
from report.pages.polygenic import (
    build_biological_age_html, build_expanded_pgs_html, build_genetic_age_html, build_mr_html,
    build_phewas_html, build_polygenic_traits_html, build_prs_html, build_traits_html,
)
from report.pages.qc import (
    build_qc_html,
)
from report.pages.roh import (
    build_roh_html,
)
from report.pages.wellness import (
    build_addiction_genetics_html, build_detox_html, build_environmental_optimization_html, build_hla_html,
    build_holistic_synthesis_html, build_immunogenetics_html, build_life_stage_playbook_html,
    build_metal_oxidative_html, build_neurochemistry_html, build_urologic_html, build_wellness_html,
)


# ── HTML report builder ───────────────────────────────────────────────────────
from report.components.report_css import REPORT_CSS
from report.components.report_layout_css import LAYOUT_CSS
from core.tier1 import load_snp_database
from core.version import CITATION_VERSION, VERSION_LABEL

if TYPE_CHECKING:
    from collections.abc import Mapping, Sequence
    from typing import Any

    from ancestry.contracts import AncestryResult, MtResult, YResult
    from core.contracts import QcResult, Tier1Row
    from econ.contracts import (
        EconomicsResult,
        PersonalEconomics,
        ResearchEconomicsResult,
        VoiResult,
    )
    from pgx.contracts import PgxResult
    from risk.contracts import CarrierResult, ClinicalVariantsResult
    from wellness.contracts import BloodworkResult


class ReportContext:
    """Values one report-building step produces and a later step reads (see `build_html_report`).

    Starts with the arguments of `build_html_report`. A step loads a name only if it is here, and reading a name no
    step saved raises `UnboundLocalError`, so a missing value fails the same way it did in the single function.
    """

    # The main-report arguments that have a typed contract (`CONNECTIONS.md`, `*/contracts.py`); annotations only,
    # so they create no attributes.
    qc_result: QcResult | None
    carrier_result: CarrierResult | None
    pgx_result: PgxResult | None
    pharmcat_result: dict | None       # core/pharmcat_calls.py::PharmcatRun.as_dict(), display only
    mt_result: MtResult | None
    y_result: YResult | None
    clinical_variants_result: ClinicalVariantsResult | None
    bloodwork_result: BloodworkResult | None
    ancestry_result: AncestryResult | None
    economics_result: EconomicsResult | None
    voi_result: VoiResult | None
    personal_econ: PersonalEconomics | None
    research_econ_result: ResearchEconomicsResult | None
    tier1_results: list[Tier1Row]

    def __init__(self, arguments):
        self.__dict__.update(arguments)

    def __contains__(self, name):
        return name in self.__dict__

    def __getattr__(self, name):            # only called for a name no step saved
        raise UnboundLocalError(f"cannot access local variable {name!r} where it is not associated with a value")

    def save(self, scope, names):
        for name in names:
            if name in scope:
                setattr(self, name, scope[name])


def _recommendation_grade_of(ctx: ReportContext):
    """`grade(row)`: the evidence grade (`core.evidence_hierarchy.Grade`) of one curated recommendation (external review 2026-11-24, P0-3),
    from the records this run holds: a pharmacogenomic guideline for the person's phenotype, a ClinVar finding, the program's own record
    that no guideline supports an action on the genotype. Never from the line's wording; the curated text is shown as written."""
    from core import evidence_hierarchy as _eh
    from econ.totals.modeled_total import guideline_no_change as _no_guideline_action
    pgx = (ctx.pgx_result if "pgx_result" in ctx else None) or {}
    cv = (ctx.clinical_variants_result if "clinical_variants_result" in ctx else None) or {}
    pgx_genes = {a.get("gene"): a.get("drug") for a in pgx.get("actionable_findings") or [] if a.get("gene")}
    clinvar_genes = {f.get("gene") for f in cv.get("findings") or [] if f.get("gene")}
    acmg_genes = {g.get("gene") for g in cv.get("gene_status") or [] if g.get("gene")}

    def grade(r):
        return _eh.grade_variant(
            r, pgx_genes=pgx_genes, clinvar_genes=clinvar_genes, acmg_genes=acmg_genes,
            no_guideline_action=bool(_no_guideline_action(dict(r))))
    return grade


def _recommendation_grader(ctx: ReportContext):
    """`graded(row)`: the evidence-grade pill of one curated recommendation (see `_recommendation_grade_of`)."""
    from core import evidence_hierarchy as _eh
    grade = _recommendation_grade_of(ctx)

    def graded(r) -> str:
        return _eh.badge_html(grade(r))
    return graded


def _step_categories(ctx: ReportContext):
    """Step 1 of 14: expand the category map; count risk, unreadable and clear variants.

    Reads: apoe_genotype, dna_filepath, tier1_results.
    Writes: apoe_info, dna_filename, high_count, high_risk_list, moderate_risk_list, report_date, risk_variants, s,
        sorted_cats, total_matched, unresolved_dosage, estimated_dosage.
    """
    if "apoe_genotype" in ctx:
        apoe_genotype = ctx.apoe_genotype
    if "dna_filepath" in ctx:
        dna_filepath = ctx.dna_filepath
    if "tier1_results" in ctx:
        tier1_results = ctx.tier1_results
    # build_category_map expands cross-referenced SNPs into each relevant
    # category so they render in multiple sections with the appropriate
    # implication text.
    categories_map = build_category_map(tier1_results)

    sorted_cats = [
        (c, categories_map[c]) for c in CATEGORY_ORDER if c in categories_map
    ]
    for c, s in categories_map.items():
        if c not in CATEGORY_ORDER:
            sorted_cats.append((c, s))

    report_date = datetime.datetime.now().strftime("%B %d, %Y at %H:%M")
    dna_filename = Path(dna_filepath).name

    apoe_info = (
        APOE_INFO.get(
            apoe_genotype,
            {
                "risk_label": "Unknown",
                "color_class": "apoe-gray",
                "description": "Could not determine APOE genotype from available data.",
            },
        )
        if apoe_genotype
        else None
    )

    total_matched = len(tier1_results)
    high_risk_list = sorted(
        [r for r in tier1_results
         if carries_risk_copies(r) and r["significance"] == "high"],
        key=lambda x: x["category"],
    )
    moderate_risk_list = sorted(
        [r for r in tier1_results
         if carries_risk_copies(r) and r["significance"] == "moderate"],
        key=lambda x: x["category"],
    )
    risk_variants = len([r for r in tier1_results if carries_risk_copies(r)])
    # Counted separately, because a locus that could not be read is not a
    # locus found clear. Folding these into `risk_variants` as zeroes is
    # how the count came to describe loci nobody had assessed.
    unresolved_dosage = no_call_count(tier1_results)
    not_interpreted_dosage = not_interpreted_count(tier1_results)
    estimated_dosage = estimated_dosage_count(tier1_results)
    high_count = len(high_risk_list)
    ctx.save(locals(), ("apoe_info", "dna_filename", "high_count", "high_risk_list", "moderate_risk_list", "report_date", "risk_variants", "s", "sorted_cats", "total_matched", "unresolved_dosage", "estimated_dosage", "not_interpreted_dosage",))


def _step_category_sections(ctx: ReportContext):
    """Step 2 of 14: one section per category of variants.

    Reads: ai_results, no_ai, s, sorted_cats.
    Writes: cat, cat_id, cat_sections_html, snps.
    """
    if "ai_results" in ctx:
        ai_results = ctx.ai_results
    if "no_ai" in ctx:
        no_ai = ctx.no_ai
    if "s" in ctx:
        s = ctx.s
    if "sorted_cats" in ctx:
        sorted_cats = ctx.sorted_cats

    # ── Category sections ──
    graded = _recommendation_grader(ctx)
    cat_sections_html = ""
    for cat, snps in sorted_cats:
        cat_id = _cat_id(cat)

        rows = ""
        for s in sorted(snps, key=dosage_sort_key):
            xref_badge = ""
            row_classes = []
            if carries_risk_copies(s):
                row_classes.append("risk-row")
            elif strand_estimate_of(s) is not None:
                row_classes.append("estimated-row")
            elif is_unresolved(s):
                row_classes.append("unresolved-row")
            if s.get("is_cross_ref"):
                row_classes.append("xref-row")
                xref_badge = (
                    f' <span class="xref-badge" title="Cross-referenced from '
                    f'{s.get("primary_category", "")}">↗ {s.get("primary_category", "")}</span>'
                )
            row_cls = " ".join(row_classes)

            # Surface the verified per-variant context that the curated
            # database already carries but the summary column alone hid:
            # actionable recommendation, chip-coverage caveats, and the
            # cross-system implications. All author-curated text — nothing
            # is synthesized here.
            detail_bits = []
            from core.pgx_display_policy import cross_reference_advice as _xref_advice
            from core.pgx_display_policy import cross_reference_summary as _xref_summary
            from core.pgx_display_policy import variant_advice as _variant_advice
            rec = _variant_advice(s)       # DRUG-HIDE-01: a medicine category's "what to do" goes through the one display policy
            if rec:
                detail_bits.append(
                    f'<div class="rec-line" data-rec="variant"><span class="rec-label">'
                    f'What to do</span>{graded(s)} {_esc(rec)}</div>'
                )
            cov = s.get("chip_coverage_note")
            if cov:
                detail_bits.append(
                    f'<div class="rec-line rec-cov"><span class="rec-label">'
                    f'Chip coverage</span> {_esc(cov)}</div>'
                )
            xrefs = s.get("cross_references") or []
            if xrefs and not s.get("is_cross_ref"):
                xref_items = "".join(
                    f'<li><strong>{_esc(x.get("category", ""))}:</strong> '
                    f'{_esc(_xref_advice(x, s.get("gene") or ""))}</li>'
                    for x in xrefs
                    if isinstance(x, dict) and x.get("implication")
                )
                if xref_items:
                    detail_bits.append(
                        f'<div class="rec-line"><span class="rec-label">'
                        f'Related systems</span><ul class="rec-xref">'
                        f"{xref_items}</ul></div>"
                    )
            detail_html = ""
            if detail_bits:
                detail_html = (
                    '<details class="var-detail"><summary>'
                    "Recommendation &amp; context</summary>"
                    f'<div class="var-detail-body">{"".join(detail_bits)}</div>'
                    "</details>"
                )

            # Imputed calls are statistical, not measured — flag them (with R²
            # when available) so an expanded --impute run stays honest.
            imp_badge = ""
            if s.get("source") == "imputed":
                r2 = s.get("r2")
                r2txt = f" r²={r2}" if r2 is not None else ""
                imp_badge = (
                    f' <span class="imp-badge" title="Statistically imputed '
                    f'(1000G), not directly typed on the chip">imputed{r2txt}</span>'
                )
            # DRUG-HIDE-01: a row cross-referenced into a medicine category carries the cross-reference's implication as its
            # summary, so that summary goes through the one display policy as the implication does; every other summary is unchanged
            _shown_summary = _xref_summary(s, cat)
            summary_html = s["summary"] if _shown_summary == str(s["summary"] or "") else _esc(_shown_summary)
            rows += (
                f'<tr class="{row_cls}">'
                f'<td class="rsid-cell">'
                f'<a href="https://www.ncbi.nlm.nih.gov/snp/{s["rsid"]}" '
                f'target="_blank" rel="noopener">{s["rsid"]}</a></td>'
                f'<td><strong>{s["gene"]}</strong></td>'
                f'<td>{s["variant_name"]}{xref_badge}</td>'
                f'<td class="gt-cell">{s["my_genotype"]}{imp_badge}{_inferred_tag(s)}</td>'
                f'<td>{_risk_cell(s)}</td>'
                f'<td>{significance_badge(s["significance"])}</td>'
                f'<td class="sum-cell">{summary_html}{_identity_line(s)}{_estimate_line(s)}{_unresolved_line(s)}{detail_html}</td>'
                f"</tr>\n"
            )

        ai_block = ""
        if not no_ai and cat in ai_results:
            ai_html = md_to_html(ai_results[cat])
            ai_block = (
                f'<div class="ai-section">'
                f'{ai_warning_html()}'
                f'<div class="ai-title">AI Interpretation</div>'
                f'<div class="ai-content">{ai_html}</div>'
                f"</div>"
            )

        # V4: count risk-carrying variants for the section header
        n_total = len(snps)
        n_risk = sum(1 for s in snps if carries_risk_copies(s))
        n_unresolved = no_call_count(snps)
        n_not_interp = not_interpreted_count(snps)
        n_estimated = estimated_dosage_count(snps)
        n_xref = sum(1 for s in snps if s.get("is_cross_ref"))
        cat_sections_html += (
            f'<details class="cat-section" id="{cat_id}" open>'
            f'<summary class="cat-summary">'
            f'<span class="cat-h2-inline">{cat}</span> '
            f'<span class="cat-count">{n_total} variant{"s" if n_total != 1 else ""}'
            f'{f" · {n_risk} with risk allele" if n_risk else ""}'
            f'{f" · {n_estimated} estimated" if n_estimated else ""}'
            f'{f" · {n_not_interp} not interpreted" if n_not_interp else ""}'
            f'{f" · {n_unresolved} not assessable (no genotype)" if n_unresolved else ""}'
            f'{f" · {n_xref} cross-ref" if n_xref else ""}</span>'
            f'</summary>'
            f'<div class="tbl-wrap">'
            f'<table class="snp-tbl"><thead><tr>'
            f"<th>rsID</th><th>Gene</th><th>Variant</th>"
            f"<th>Genotype</th><th>Risk Alleles</th>"
            f"<th>Significance</th><th>Summary</th>"
            f"</tr></thead><tbody>{rows}</tbody></table>"
            f"</div>{ai_block}</details>\n"
        )
    ctx.save(locals(), ("cat", "cat_id", "cat_sections_html", "snps",))


def _identity_line(row: Mapping) -> str:
    """The curated row's identity flag, printed where the row is (R8-05): `core/tier1.py` sets `identity_note` when the rsID is not the variant
    the row names, and the reader must see that the genotype shown is the rsID's. Visible, never inside a fold, and it prints."""
    note = row.get("identity_note")
    out = f'<span class="id-note" role="note">&#9888; {_esc(note)}</span>' if note else ""   # a span: it also sits inside the recommendation line's span
    if row.get("allele_flag"):        # P1.1c: the risk allele's weaker source, flagged and cited in small text (the project's rule of 2026-11-28)
        out += (f'<span class="allele-flag" role="note">&#9888; {_esc(row["allele_flag"])}</span>'
                f' <small class="allele-cite">{_esc(row.get("allele_citation") or "")}</small>')
    return out


#: How a genotype that is not an explicit call was obtained (`core.tier1.tier1_lookup`, `evidence`): HV-19
_INFERRED = {"reference_block": "inferred from a reference block: not an explicit call",
             "confident_region": "inferred from the callable-region mask: not an explicit call"}


def _inferred_tag(row: Mapping) -> str:
    """A small visible tag beside a genotype tier 1 inferred as homozygous reference (HV-19), so a negative row reads as conditioned on that
    evidence, as the carrier page says of its negatives."""
    if row.get("evidence") == "reads" and row.get("read_call"):      # G3 L16: counted from the reads where the callset had no genotype; the label and the counts behind it
        return f'<small class="gt-inferred">{_esc(row["read_call"]["statement"])}</small>'
    why = _INFERRED.get(str(row.get("evidence") or ""))
    return f'<small class="gt-inferred">{why}</small>' if why else ""


def _copies(n: float) -> str:
    return f"{n:g} cop{'y' if n == 1 else 'ies'}"


def _risk_cell(row: Mapping) -> str:
    """The Risk Alleles cell: a confirmed count, a value tier 1 estimated or computed (the project's rulings of 2026-11-29: show the value,
    marked with its provenance label, never as a call), or "not assessable"."""
    est = strand_estimate_of(row)
    if est is not None:
        label = value_provenance(est)
        word = "estimated" if label == _pl.ESTIMATED else "calculated"
        # the label alone here: its basis and source are printed under the row (`_estimate_line`)
        return (f'<span class="risk-est">&asymp;{est["expected_copies"]:.1f} copies ({word})</span>'
                f'<span class="prov-tag">{label_html(label)}</span>')
    # "not assessable" is ONLY a position with no genotype (the author, 2026-11-29: "no errors lets fix it"); every other row tier 1 did not
    # count or value was read and is shown, and is "not interpreted", with its reason under the row
    if is_no_call(row):
        return '<span class="risk-unassessed">— not assessable</span>'
    if is_unresolved(row):
        return '<span class="risk-unassessed">— not interpreted</span>'
    return risk_indicator(row["risk_copies"])


def _estimate_line(row: Mapping) -> str:
    """How an estimated or computed count was reached, printed where the row is: its provenance label, the two readings, the weight and its
    basis, the arithmetic, the carrier probability, tier 1's reason, and the source as a small citation (the project's rule: an uncertain value
    carries its source on or under it). Visible, outside any fold, and it prints."""
    est = strand_estimate_of(row)
    if est is None:
        return ""
    label = value_provenance(est)
    p = float(est["p_plus"])
    pc = carrier_probability(est)
    # never a hard call: the chance of at least one copy, whatever it is
    carrier = f" Probable carrier (p={pc:.2f})." if pc > 0 else " Probably not a carrier (p of carrying 0.00)."
    reason = str(est.get("reason") or "").strip().rstrip(".")
    basis = f" ({_esc(est['basis'])})" if est.get("basis") else ""
    src = est.get("source") or "not recorded"
    url = est.get("source_url")
    cite = (f'<a href="{_esc(url)}" target="_blank" rel="noopener">{_esc(src)}</a>' if url else _esc(src))
    if label == _pl.ESTIMATED:
        head, why_lead = "Estimated: strand not confirmed.", "Why the strand is not confirmed"
        readings = (f"Read on the plus strand, {_copies(est['copies_if_plus'])}; read on the other strand, {_copies(est['copies_if_other'])}. "
                    f"Chance the plus-strand reading is right {p:.2f}")
        tail = "An estimate, not a genotype call."
    else:
        head, why_lead = f"{_esc(label)}.", "Why"
        readings = (f"Counted with the row's stored letter, {_copies(est['copies_if_plus'])}; counted with the other letter of the site, "
                    f"{_copies(est['copies_if_other'])}. Weight given to the first {p:.2f}")
        tail = "A calculated value, not a genotype call."
    why = f" {why_lead}: {_esc(reason[:1].upper() + reason[1:])}." if reason else ""
    return (f'<span class="est-note" role="note"><strong>{head}</strong> {readings}{basis}, so the expected count is '
            f'{p:.2f} &times; {est["copies_if_plus"]:g} + {1 - p:.2f} &times; {est["copies_if_other"]:g} &asymp; {est["expected_copies"]:.2f}.{carrier} '
            f'{tail}{why} <small class="est-cite">Source: {cite}</small></span>')


def _unresolved_line(row: Mapping) -> str:
    """Why a row was not counted, printed where the row is (E-181): "Not assessable: no genotype at this position" for a no-call, the only
    missing-data case; "Not interpreted: <tier 1's reason>" for every other row tier 1 read and did not interpret. Visible, never inside a
    fold or a tooltip, and it prints, so the row cannot be read as checked and clear."""
    if not is_unresolved(row):
        return ""
    if is_no_call(row):
        reads = f' {_esc(row["read_basis"])}' if row.get("read_basis") else ""
        if row.get("read_estimate"):                     # the read evidence beside the five indel no-calls (core.indel_no_call_estimates): labeled Estimated, the call unchanged
            from core.indel_no_call_estimates import estimate_text
            reads += f' {_esc(estimate_text(row["read_estimate"]))}'
        return f'<span class="unres-note" role="note"><strong>Not assessable:</strong> no genotype at this position.{reads}</span>'
    why = row.get("unresolved_reason") or "the genotype is shown and not interpreted"
    return f'<span class="unres-note" role="note"><strong>Not interpreted:</strong> {_esc(why)}</span>'


def _step_apoe(ctx: ReportContext):
    """Step 3 of 14: the APOE section.

    Reads: apoe_genotype, apoe_info.
    Writes: apoe_html.
    """
    if "apoe_genotype" in ctx:
        apoe_genotype = ctx.apoe_genotype
    if "apoe_info" in ctx:
        apoe_info = ctx.apoe_info

    # ── APOE section ──
    if apoe_genotype and apoe_info:
        apoe_html = (
            f'<section class="apoe-section {apoe_info["color_class"]}" id="apoe">'
            f'<h2>APOE genotype: <span class="apoe-gt">{apoe_genotype} </span>'
            f'<span class="apoe-rl">{apoe_info["risk_label"]}</span></h2>'
            f'<p class="apoe-desc">{apoe_info["description"]}</p>'
            f'<p class="apoe-note">Determined by combining rs429358 (E4 marker) '
            f"and rs7412 (E2 marker). APOE genotype is the strongest common "
            f"genetic predictor of late-onset Alzheimer's disease and also "
            f"influences cardiovascular and cholesterol metabolism.</p>"
            f"</section>"
        )
    else:
        apoe_html = (
            '<section class="apoe-section apoe-gray" id="apoe">'
            "<h2>APOE genotype: <span class=\"apoe-gt\">Not Determined</span></h2>"
            "<p>rs429358 and/or rs7412 were not called in your DNA file, "
            "so the APOE genotype cannot be determined. Your DNA provider may "
            "not include these SNPs, or they may have had insufficient coverage.</p>"
            "</section>"
        )
    ctx.save(locals(), ("apoe_html",))


def _step_executive_summary(ctx: ReportContext):
    """Step 4 of 14: the executive summary.

    Reads: exec_summary, no_ai.
    Writes: exec_html.
    """
    if "exec_summary" in ctx:
        exec_summary = ctx.exec_summary
    if "no_ai" in ctx:
        no_ai = ctx.no_ai

    # ── Executive summary ──
    exec_html = ""
    if not no_ai and exec_summary:
        exec_html = (
            '<section class="exec-section" id="exec-summary">'
            f'{ai_warning_html()}'
            '<h2>Executive Summary <span class="ai-pill">AI</span></h2>'
            f'<div class="exec-content">{md_to_html(exec_summary)}</div>'
            "</section>"
        )
    ctx.save(locals(), ("exec_html",))


def _step_hero_banner(ctx: ReportContext):
    """Step 5 of 14: the canonical economic set and the economics hero banner tiles.

    Reads: economics_result, personal_econ, reproductive_econ, substitution_econ, voi_result.
    Writes: _ea, _hero_ent, _hero_html, _plain, _pooled, _pooled_claims, _qualified_early, _ro, _voi, _voi_claims.
    """
    if "economics_result" in ctx:
        economics_result = ctx.economics_result
    if "personal_econ" in ctx:
        personal_econ = ctx.personal_econ
    if "reproductive_econ" in ctx:
        reproductive_econ = ctx.reproductive_econ
    if "substitution_econ" in ctx:
        substitution_econ = ctx.substitution_econ
    if "voi_result" in ctx:
        voi_result = ctx.voi_result

    # ── Recommendations section (with economics hero banner) ──
    _voi = voi_result or {}
    _pooled = _voi.get("pooled_economics") or {}
    _plain = _pooled.get("plain") or {}
    _ra = _voi.get("risk_adjusted") or {}
    _ro = _voi.get("real_option") or {}

    # THE CANONICAL SET, ONCE, BEFORE ANY ECONOMIC TILE IS BUILT. The hero
    # banner below led with a "Modeled return 25.5x" tile and an "Overall
    # verdict: Worth doing -- and it saves money" tile, both drawn from the
    # pooled model the canonical set classifies as unresolved. A headline
    # tile may only state the qualified headline.
    from econ.qualification.qualified_surface import collect as _collect_early
    _qualified_early = _collect_early(
        economics_result=economics_result, voi_result=voi_result,
        substitution_econ=substitution_econ,
        reproductive_econ=reproductive_econ, personal_econ=personal_econ)
    _headline_qualified = _qualified_early.total() is not None
    # Pooled claims (verdict, NNS, "N of 100 runs") restate the pooled NMB;
    # the return multiple and the wait-or-test line restate the value of
    # information. Each is released only by that result's own state.
    _pooled_claims = claim_qualified(_qualified_early, POOLED_NMB_ID)
    _voi_claims = claim_qualified(_qualified_early, VOI_ID)
    # P6: the entities the headline area may restate, each anchored.
    from report import econ_anchor as _ea
    _mt = _voi.get("modeled_total") or {}
    _hero_src = {"qualified_economics": _qualified_early.as_dict(),
                 "plain_language": _plain, "modeled_total": _mt}
    _hero_ent = {e.key: e for e in _ea.derived_entities(_hero_src)}
    _hq_ent = _hero_ent.get("d:HEADLINE")
    _mtd_ent = _hero_ent.get("d:MODELED_ON_DEFAULTS")
    _mts_ent = _hero_ent.get("d:MODELED_ON_SOURCED")
    # a total the additivity guard refused has no entity but still has a tile:
    # "not summed" and why, never a dollar figure and never $0 (2026-10-08)
    _hero_ns = _mt.get("not_summed") or {}
    _hero_on = _mts_ent is not None or "evidence_supported_value" in _hero_ns

    # --- Economics hero banner ---
    _hero_tiles = []

    # THE TWO FIGURES AT EQUAL SIZE, SIDE BY SIDE, NEVER SUMMED (project,
    # 2026-09-25): the evidence-supported value and the research value, each
    # in its own tile under its own state. NOT role="headline": that role is
    # reserved for the qualified ledger's figure, the authoritative total.
    if _hero_on:
        _ms = float(_mt.get("evidence_supported_value",
                            _mt.get("nmb_on_sourced_parameters_only")) or 0.0)
        _md = float(_mt.get("research_value",
                            _mt.get("nmb_resting_on_defaults")) or 0.0)
        _mtn_ent = _hero_ent.get("d:MODELED_NET_OF_TEST")
        _mts_alt = _hero_ent.get("d:MODELED_ON_SOURCED_ALT")
        _mtd_alt = _hero_ent.get("d:MODELED_ON_DEFAULTS_ALT")
        _altv = _mt.get("at_alt_wtp") or {}

        def _hero_alt(e, key):
            # A SENSITIVITY, SAID SO (project, 2026-12-02: "$150,000/QALY, but the engine's willingness to pay is $118,891.36"). $150,000 is
            # not a stale constant: it is the upper end of ICER's benchmark range (`ALT_WTP`), run as a threshold-choice sensitivity beside
            # the base case, whose lambda (D-038, 2026 dollars) is the figure above
            _base = _mt.get("wtp")
            _base_txt = (f'; base ${float(_base):,.0f}' if _base else '')
            return (f' Sensitivity at ${float(_altv["wtp"]):,.0f}/QALY (ICER upper benchmark{_base_txt}): '
                    + _ea.anchor(e, _usd0(float(_altv[key]))) + '.'
                    if e is not None else '')

        from core.format import money as _usd0  # whole dollars, never a false zero

        def _mt_tile(ents, label, fig, note):
            return ('<div style="flex:1;min-width:230px;background:#f2f6fb;'
                    'border:1.5px solid #11305c;border-radius:10px;'
                    'padding:13px 15px"' + _ea.row(*ents) + '>'
                    '<div style="font-size:.76em;color:#11305c;text-transform:'
                    f'uppercase;letter-spacing:.04em">{label}</div>'
                    '<div style="font-size:1.4em;font-weight:800;color:#11305c">'
                    + fig + '</div><div style="font-size:.76em;color:#5b6673">'
                    # the figure's own state, as the ledger derived it
                    # (2026-09-27), not a blanket "MODELED, UNRESOLVED"
                    + _esc(economic_category_badge(ents[0] if ents else None)
                           or "UNRESOLVED") + '. ' + note + '</div></div>')
        # the sunk-cost framing of the report section above: the figure net of
        # the price paid is this genome's observed findings, retrospective
        _net = (' Sequencing already happened (the test is sunk, not charged); '
                'less the $'
                f'{float(_mt.get("test_cost") or 0):,.0f} paid, these findings are '
                + _ea.anchor(_mtn_ent, _usd0(float(_mt["value_net_of_test"])))
                + '. Retrospective, not the expected value of being sequenced.'
                if _mtn_ent is not None
                and (_mt.get("monetization") or {}).get("n_priced") else '')
        _sc = _mt.get("scenario_at_stated_age") or {}
        _sce = _hero_ent.get("d:SCENARIO_AT_STATED_AGE")
        _scf = _hero_ent.get("d:SCENARIO_FURTHER_LIMITED")
        _dv = ((_qualified_early.as_dict().get("donor_value") or {})
               if _sc else {})
    if _hero_on and _sc and _sc.get("value") is None:
        # THE MODELED VALUE LEADS (brief 2026-10-22): the further-limited modeled tile first when it exists; the strict tile is labeled
        # as the strict test. Same tiles, same figures.
        if _scf is not None:
            _hero_tiles.append(_mt_tile(
                [_scf], "Other modeled value, further limitations",
                _ea.anchor(_scf, _usd0(float(_sc["further_limited_value"]))),
                "Limited by inputs besides the age; never added to the "
                "value beside it."))
        _hero_tiles.append(_mt_tile(
            [], _esc(strict_test_label(_sc)),
            "not summed" if _sc.get("not_summed") else "none supported",
            _esc(str(_sc.get("none_supported_reason") or "")).capitalize()
            + f". {_esc(str(_sc.get('title') or ''))}. "
            + (f"{_esc(str(_sc.get('calls_disclaimer')))} " if _sc.get("calls_disclaimer") else "")
            + "Donor-specific value: "
            + _esc(str(_dv.get("label") or "not established").lower()) + "."
            + _completeness(_mt)))
    elif _hero_on and _sc and _sce is not None:
        # A STANDARDIZED SCENARIO AT A STATED AGE (project, 2026-09-27): the
        # modeled NMB at the assumed age leads; what inputs besides the age
        # still limit sits beside it; the donor's own value is not stated
        _hero_tiles.append(_mt_tile(
            [_sce], _esc(strict_test_label(_sc)),
            _ea.anchor(_sce, _usd0(float(_sc.get("value") or 0))),
            "The supported calculation: every model input sourced, for a "
            f"person of the assumed age. {_esc(str(_sc.get('title') or ''))}. "
            + (f"{_esc(str(_sc.get('calls_disclaimer')))} " if _sc.get("calls_disclaimer") else "")
            + "Donor-specific value: "
            + _esc(str(_dv.get("label") or "not established").lower()) + "."
            + _completeness(_mt)))
        if _scf is not None:
            _hero_tiles.append(_mt_tile(
                [_scf], "Other modeled value, further limitations",
                _ea.anchor(_scf, _usd0(float(_sc["further_limited_value"]))),
                "Limited by inputs besides the age; never added to the "
                "value beside it."))
    elif _hero_on:
        _zk = evidence_zero(_mt)
        if _zk == "not_established":
            # THE SUM OF NO ROW IS NOT $0 (external review, 2026-11-24): no finding has every input sourced, so the tile says that
            # and prints no figure, no net of the test and no figure at another threshold
            _hero_tiles.append(_mt_tile([], "Evidence-supported value of the findings", "none supported",
                                        zero_note(_mt) + _completeness(_mt)))
        elif _mts_ent is not None:
            _hero_tiles.append(_mt_tile(
                [e for e in (_mts_ent, _mtn_ent, _mts_alt) if e is not None],
                "Evidence-supported value of the findings",
                _ea.anchor(_mts_ent, _usd0(_ms)),
                # a zero says which kind of zero it is (a measured null or a guideline's no change), never a bare $0
                (zero_note(_mt) + " " if _zk else "") + "Every material input sourced." + _net
                + _hero_alt(_mts_alt, "evidence_supported_value")
                + _completeness(_mt)))
        else:
            _hero_tiles.append(_mt_tile(
                [], "Evidence-supported value of the findings", "not summed",
                _esc(str(_hero_ns["evidence_supported_value"]))
                + " The rows are listed with their own values; no sum of them is "
                "published." + _completeness(_mt)))
        if _mtd_ent is not None and _md:
            _hero_tiles.append(_mt_tile(
                [e for e in (_mtd_ent, _mtd_alt) if e is not None],
                "Research value of the findings",
                _ea.anchor(_mtd_ent, _usd0(_md)),
                "Modeled; evidence incomplete. Never added to the "
                "evidence-supported value."
                + _hero_alt(_mtd_alt, "research_value")
                + person_perspective_sum_note(_mt)))
        elif "research_value" in _hero_ns:
            _hero_tiles.append(_mt_tile(
                [], "Research value of the findings", "not summed",
                _esc(str(_hero_ns["research_value"]))
                + " The rows are listed with their own values; no sum of them is "
                "published."))

    # The retail price comparison ("Market-price equivalent") is not a hero tile: a price beside values read as a value (external
    # review, 2026-11-24, P2). It has its own section, `report/pages/commercial_cost.py`, built by `_commercial_cost`.

    # ROI tile -- the value of information per dollar of testing, so only
    # when that value is itself qualified
    _roi = (_ra.get("roi_multiple") if _ra.get("available")
            and _voi_claims else None)
    if _roi is not None:
        try:
            _roi_f = float(_roi)
            if _roi_f > 0:
                _hero_tiles.append(
                    '<div style="flex:1;min-width:180px;background:#f7f9fb;'
                    'border:1px solid #e3e7ec;border-radius:10px;padding:13px 15px">'
                    '<div style="font-size:.76em;color:#5b6673;text-transform:uppercase;'
                    'letter-spacing:.04em">Modeled return</div>'
                    f'<div style="font-size:1.25em;font-weight:700;color:#2b3440">'
                    f'{_roi_f:.1f}×</div>'
                    '<div style="font-size:.76em;color:#5b6673">'
                    'For every $1 spent, the model estimates this much '
                    'in health-economic value</div></div>')
        except (TypeError, ValueError):
            pass

    # Verdict headline tile -- only beside a qualified headline; otherwise
    # the tile states that no quantity qualifies, which is not a verdict of
    # worthlessness.
    _verdict = _plain.get("verdict") or {} if _plain.get("available") else {}
    _headline = _verdict.get("headline") if _pooled_claims else None
    if _headline_qualified:
        _hq = float(_qualified_early.total())
        _hero_tiles.append(
            '<div style="flex:1;min-width:180px;background:#f0faf5;'
            'border:1px solid #b8e0cc;border-radius:10px;padding:13px 15px"'
            + _ea.row(_hq_ent) + '>'
            '<div style="font-size:.76em;color:#177a54;text-transform:uppercase;'
            'letter-spacing:.04em">Qualified personal medical value</div>'
            '<div style="font-size:1.1em;font-weight:700;color:#177a54">'
            + _ea.anchor(_hq_ent, f'{"-" if _hq < 0 else ""}${abs(_hq):,.0f}',
                         role="headline") + '</div>'
            '<div style="font-size:.76em;color:#5b6673">EVIDENCE-QUALIFIED '
            # a headline of exactly zero is a measured zero (each credited result is a trial's null or a guideline's no change), said so
            + ('&mdash; a measured zero, not an absence; ' if not _hq else '&mdash; ')
            + 'the reconciled headline; its contributions are listed '
            'in the economics section</div></div>')
    elif _verdict.get("headline") or _ra.get("available"):
        _hero_tiles.append(
            '<div style="flex:1;min-width:180px;background:#f7f9fb;'
            'border:1px solid #e3e7ec;border-radius:10px;padding:13px 15px">'
            '<div style="font-size:.76em;color:#5b6673;text-transform:uppercase;'
            'letter-spacing:.04em">Qualified personal medical value</div>'
            '<div style="font-size:1.1em;font-weight:700;color:#2b3440">'
            'NOT AVAILABLE</div>'
            '<div style="font-size:.76em;color:#5b6673">No quantity '
            'qualifies. The model outputs are shown in the economics section '
            'with their states.</div></div>')
    if _headline:
        _tone = _verdict.get("tone", "neutral")
        _tone_bg = {"positive": "#f0faf5", "negative": "#fdf4f4"}.get(_tone, "#f7f9fb")
        _tone_bdr = {"positive": "#b8e0cc", "negative": "#e8c4c4"}.get(_tone, "#e3e7ec")
        _tone_clr = {"positive": "#177a54", "negative": "#a33"}.get(_tone, "#2b3440")
        _hero_tiles.append(
            f'<div style="flex:1;min-width:180px;background:{_tone_bg};'
            f'border:1px solid {_tone_bdr};border-radius:10px;padding:13px 15px">'
            f'<div style="font-size:.76em;color:{_tone_clr};text-transform:uppercase;'
            f'letter-spacing:.04em">Overall verdict</div>'
            f'<div style="font-size:1.1em;font-weight:700;color:{_tone_clr}">'
            f'{_esc(_headline)}</div>'
            f'<div style="font-size:.76em;color:#5b6673">Model estimate &mdash; '
            f'not a clinical recommendation</div></div>')

    # THE CALCULATED FIGURE BESIDE THE EVIDENCE-QUALIFIED ONE (project, 2026-12-01: "even if we calculate it it should be front and center"):
    # the projected total, labeled and in no total, at the size of the tiles above (`report/calculated_total.py`)
    from report.calculated_total import tile_html as _calculated_tile
    _calc_tile = _calculated_tile(economics_result, _mt)
    if _calc_tile:
        _hero_tiles.append(_calc_tile)

    _hero_html = ""
    if _hero_tiles:
        _hero_html = (
            '<div style="display:flex;gap:12px;flex-wrap:wrap;margin:14px 0"'
            + _ea.SCOPE + '>'
            + "".join(_hero_tiles)
            + "</div>")
    ctx.save(locals(), ("_ea", "_hero_ent", "_hero_html", "_plain", "_pooled", "_pooled_claims", "_qualified_early", "_ro", "_voi", "_voi_claims",))


def _step_research_blocks(ctx: ReportContext):
    """Step 6 of 14: the "Other modeled values" block (before the qualified economics when there is no qualified headline, after
    the canonical-economics slot when there is one, decision D-042) and the model-audit appendix.

    Reads: _qualified_early, research_econ_result.
    Writes: model_audit_html, other_values_after_html, other_values_before_html.
    """
    if "_qualified_early" in ctx:
        _qualified_early = ctx._qualified_early
    research_econ_result = ctx.research_econ_result if "research_econ_result" in ctx else None
    # PROJECT, PHASE 9: every research value that applies to this genome also appears here, beside its reason, and the block is
    # always rendered, with its empty-state line when nothing applies, so "Other modeled values" leads any statement that no
    # result qualifies (D-042); with a qualified headline (a true zero counts), the headline leads and the block follows it.
    from report.pages.economics.research_models import render_other_modeled_values_main
    from report.pages.model_audit import render_model_audit_appendix
    _block = render_other_modeled_values_main(research_econ_result) if research_econ_result is not None else ""
    _no_headline = _qualified_early.total() is None
    other_values_before_html = _block if _no_headline else ""
    other_values_after_html = "" if _no_headline else _block
    model_audit_html = render_model_audit_appendix((research_econ_result or {}).get("audits"))
    ctx.save(locals(), ("model_audit_html", "other_values_after_html", "other_values_before_html",))


def _step_recommendations(ctx: ReportContext):
    """Step 7 of 14: the gene and variant recommendation list; the confidence and number-needed-to-screen block.

    Reads: _ea, _hero_ent, _plain, _pooled_claims, high_risk_list, moderate_risk_list.
    Writes: _econ_addendum, rec_items.
    """
    if "_ea" in ctx:
        _ea = ctx._ea
    if "_hero_ent" in ctx:
        _hero_ent = ctx._hero_ent
    if "_plain" in ctx:
        _plain = ctx._plain
    if "_pooled_claims" in ctx:
        _pooled_claims = ctx._pooled_claims
    if "high_risk_list" in ctx:
        high_risk_list = ctx.high_risk_list
    if "moderate_risk_list" in ctx:
        moderate_risk_list = ctx.moderate_risk_list

    # --- Gene/variant recommendation list (existing logic preserved) ---
    # F1 (Lane F, 2026-11-27): each line is a head (gene, grade, the colon) and a body (the advice), so the screen can draw it as a finding
    # row; the words and their order are unchanged, and print shows the line as before (`report_layout_css.py`)
    # EVERY LINE CARRIES ITS EVIDENCE GRADE (external review, 2026-11-24, P0-3): see `_recommendation_grader`
    _graded = _recommendation_grader(ctx)
    # DRUG-HIDE-01: a medicine category's advice goes through the one display policy
    from core.pgx_display_policy import variant_advice as _variant_advice
    rec_items = ""
    # every carried finding's line, not the first 12 high and 10 moderate (HV-35; the project's rule of 2026-11-29: every value is visible)
    for r in high_risk_list:
        rec_items += (
            f'<li data-rec="variant"><span class="rec-head"><strong>{_esc(r.get("gene", ""))}'
            f' ({_esc(r.get("variant_name", ""))})</strong>{_graded(r)}<span class="rec-colon">:</span></span>'
            f"<span class=\"rec-body\"> {_esc(_variant_advice(r))}{_identity_line(r)}</span></li>\n"
        )
    for r in moderate_risk_list:
        rec_items += (
            f'<li data-rec="variant"><span class="rec-head">{_esc(r.get("gene", ""))}'
            f' ({_esc(r.get("variant_name", ""))}){_graded(r)}<span class="rec-colon">:</span></span>'
            f"<span class=\"rec-body\"> {_esc(_variant_advice(r))}{_identity_line(r)}</span></li>\n"
        )

    # --- Confidence and NNS aggregate block ---
    _econ_addendum = ""

    # NNS aggregate. ON A POOLED RESULT THAT IS NOT EVIDENCE-QUALIFIED these claims are shown, each with the provenance label beside it
    # (project, 2026-11-29: calculated values are shown, marked, not hidden); a qualified pool needs no label.
    _p_lab = "" if _pooled_claims else _ea.probability_label_markup()
    _nns_list = ((_plain.get("number_needed_to_screen") or [])
                 if _plain.get("available") else [])
    if _nns_list:
        _nns_items = ""
        for _n in _nns_list[:5]:
            _nns_plain = _n.get("plain", "")
            if _nns_plain:
                # Released only with the pooled result's own qualification;
                # the item carries that result's state.
                _cond = re.sub(r"[^A-Za-z0-9]+", "_",
                               str(_n.get("condition") or "")).strip("_")
                _ne = _hero_ent.get(f"d:NNS:{_cond}")
                _nns_items += (
                    f'<li style="margin-bottom:4px"{_ea.row(_ne)}>'
                    f'{_ea.ratio(_ne, _esc(_nns_plain), fmt="one_in")}'
                    + (f' <span class="econ-badge">'
                       f'{_esc(_ea.state_label(_ne))}</span>' if _ne else "")
                    + (" " + _p_lab if _p_lab else "")
                    + '</li>')
        if _nns_items:
            _econ_addendum += (
                '<div style="margin:12px 0;padding:10px 14px;background:#f7f9fb;'
                'border:1px solid #e3e7ec;border-radius:10px"' + _ea.SCOPE + '>'
                '<div style="font-weight:700;color:#2b3440;font-size:.92em;'
                'margin-bottom:6px">Number needed to screen</div>'
                f'<ul style="margin:0;padding-left:18px;color:#5b6673;'
                f'font-size:.87em">{_nns_items}</ul></div>')

    # Confidence (n-in-100)
    _conf = ((_plain.get("confidence") or {})
             if _plain.get("available") else {})
    _n100 = _conf.get("n_in_100") if _conf.get("available") else None
    if _n100 is not None:
        _ce = _hero_ent.get("d:CONFIDENCE_N_IN_100")
        _econ_addendum += (
            '<div style="margin:10px 0;padding:10px 14px;background:#f7f9fb;'
            'border:1px solid #e3e7ec;border-radius:10px;font-size:.87em;'
            'color:#5b6673"' + _ea.SCOPE + _ea.row(_ce) + '>'
            f'<strong style="color:#2b3440">Confidence:</strong> '
            f'Acting on these findings was worth doing in '
            + _ea.ratio(_ce, f'<strong>{_esc(str(_n100))}</strong> of every '
                             f'100', fmt="count_of")
            + ' runs of the model.'
            + (f' <span class="econ-badge">{_esc(_ea.state_label(_ce))}'
               f'</span>' if _ce else "")
            + (" " + _p_lab if _p_lab else "")
            + '</div>')
    ctx.save(locals(), ("_econ_addendum", "rec_items",))


def _step_nudges(ctx: ReportContext):
    """Step 8 of 14: the cost-of-waiting and loss-framing notes.

    Reads: _ea, _pooled, _pooled_claims, _ro, _voi_claims.
    Writes: _loss_html, _wait_html.
    """
    if "_ea" in ctx:
        _ea = ctx._ea
    if "_pooled" in ctx:
        _pooled = ctx._pooled
    if "_pooled_claims" in ctx:
        _pooled_claims = ctx._pooled_claims
    if "_ro" in ctx:
        _ro = ctx._ro
    if "_voi_claims" in ctx:
        _voi_claims = ctx._voi_claims

    # --- Cost of Waiting nudge ---
    _wait_html = ""
    if _ro.get("available") and _voi_claims:
        _ro_rec = _ro.get("recommendation", "")
        if _ro_rec:
            _wait_html = (
                '<div style="margin:12px 0;padding:10px 14px;background:#fffaf2;'
                'border:1px solid #f0dcc0;border-radius:10px;font-size:.87em;'
                'color:#6b5330"' + _ea.SCOPE + '>'
                '<strong style="color:#8a5a00">Testing now vs. waiting:</strong> '
                f'{_esc(_ro_rec)}</div>')

    # --- Behavioral nudge: loss framing for highest-value findings ---
    _loss_html = ""
    _nmb_rows = ((_pooled.get("findings") or [])
                 if _pooled.get("available") and _pooled_claims else [])
    _top_loss = [r for r in _nmb_rows if r.get("nmb", 0) > 500][:3]
    if _top_loss:
        _loss_items = ""
        for _lf in _top_loss:
            _loss_items += (
                f'<li style="margin-bottom:4px"><strong>{_esc(_lf.get("label", ""))}'
                f'</strong>: not acting costs an estimated '
                f'<strong>${_lf["nmb"]:,.0f}</strong> in expected health value</li>')
        _loss_html = (
            '<div style="margin:12px 0;padding:10px 14px;background:#fdf4f4;'
            'border:1px solid #e8c4c4;border-radius:10px"' + _ea.SCOPE + '>'
            '<div style="font-weight:700;color:#a33;font-size:.92em;'
            'margin-bottom:6px">Cost of inaction</div>'
            f'<ul style="margin:0;padding-left:18px;color:#5b6673;'
            f'font-size:.87em">{_loss_items}</ul></div>')
    ctx.save(locals(), ("_loss_html", "_wait_html",))


def _step_family_cascade(ctx: ReportContext):
    """Step 9 of 14: the family cascade value block.

    Reads: _ea, _voi.
    Writes: _cascade_html.
    """
    if "_ea" in ctx:
        _ea = ctx._ea
    if "_voi" in ctx:
        _voi = ctx._voi

    # --- Family cascade value ---
    _cascade_html = ""
    _cascade = _voi.get("cascade_value") or {}
    if _cascade.get("n_cascade_findings", 0) > 0:
        _cascade_plain = _cascade.get("plain", "")
        _cascade_mult = _cascade.get("cascade_multiplier")
        # A DIFFERENT BENEFICIARY, AND A PROXY: stated beside the sentence.
        # NO "1.33x INDIVIDUAL VALUE". It restated the tested-relative rate
        # the sentence already gives (1.33, PMID 28387827) as a claim that
        # relatives' value is that multiple of this person's -- the arm
        # econ/cascade_value.py declines to value -- and no canonical entity
        # exists to anchor it. The badge is markup: escaping it printed its
        # own tags as text on every WGS run.
        _mult_str = (' <span class="econ-badge">DIFFERENT BENEFICIARY &middot; '
                     'UNQUALIFIED PROXY</span>' if _cascade_mult else "")
        # LABELED A PROXY, BECAUSE THAT IS WHAT IT IS. The heading read
        # "Family cascade testing" beside a multiple of individual value,
        # which presents a proband-NMB-scaled figure as a resolved valuation
        # of relatives' outcomes. `econ/value_of_information.py` now states
        # its basis on the record; this is the consumer honoring it, so the
        # disclosure reaches the reader and not only the payload.
        _is_proxy = _cascade.get("basis") == "proband_nmb_scaled"
        _arm_status = _cascade.get("relative_arm_status", "")
        _proxy_note = (
            '<div style="margin-top:6px;font-size:.92em;color:#4a5a70">'
            '<em>Scaled from this person&rsquo;s own net benefit, not '
            'measured on relatives.</em> The number of relatives tested is '
            'sourced; the value each would gain is not, so this is an '
            'indicative proxy rather than a family-arm valuation and is not '
            'added to any total.</div>') if _is_proxy else ''
        _heading = ("Family cascade testing (indicative proxy)" if _is_proxy
                    else "Family cascade testing")
        _cascade_html = (
            '<div style="margin:12px 0;padding:10px 14px;background:#f0f5fa;'
            'border:1px solid #c4d4e8;border-radius:10px;font-size:.87em;'
            'color:#2b4060"' + _ea.SCOPE + '>'
            f'<strong style="color:#1a3050">{_esc(_heading)}:</strong> '
            # The producer's sentence restates the cascade's inputs (the
            # relatives tested, their carrier probability).
            f'<span{_ea.INPUT}>{_esc(_cascade_plain)}</span>{_mult_str}'
            f'{_proxy_note}</div>')
    ctx.save(locals(), ("_cascade_html",))


def _step_value_propositions(ctx: ReportContext):
    """Step 10 of 14: employer and insurer value, retention and reanalysis value, competitive positioning.

    Reads: _cascade_html, _ea, _econ_addendum, _hero_html, _loss_html, _voi, _wait_html, rec_items.
    Writes: rec_section.
    """
    if "_cascade_html" in ctx:
        _cascade_html = ctx._cascade_html
    if "_ea" in ctx:
        _ea = ctx._ea
    if "_econ_addendum" in ctx:
        _econ_addendum = ctx._econ_addendum
    if "_hero_html" in ctx:
        _hero_html = ctx._hero_html
    if "_loss_html" in ctx:
        _loss_html = ctx._loss_html
    if "_voi" in ctx:
        _voi = ctx._voi
    if "_wait_html" in ctx:
        _wait_html = ctx._wait_html
    if "rec_items" in ctx:
        rec_items = ctx.rec_items

    # --- Employer / insurer value proposition ---
    _employer_html = ""
    _employer = _voi.get("employer_value") or {}
    from core.privacy_mode import ExecutionMode as _EMe, active_mode as _ame
    if _employer.get("available") and _ame() is _EMe.PERSONAL_LOCAL:
        # A DIFFERENT BENEFICIARY, WITH NO CANONICAL FORM. The employer view
        # prices an employer's screening program; a personal report says it
        # omits it rather than printing its figures unqualified.
        _employer_html = (
            '<p class="econ-model" style="font-size:.85em"' + _ea.SCOPE + '>'
            'The employer and '
            'insurer perspective is not shown in a personal report: it prices '
            'a screening program for an employer, not a value to this '
            'person.</p>')
    elif _employer.get("available"):
        _emp_items = _employer.get("items", [])
        if _emp_items:
            _emp_li = "".join(
                f'<li style="margin-bottom:4px">{_esc(i)}</li>' for i in _emp_items)
            _employer_html = (
                '<div style="margin:12px 0;padding:10px 14px;background:#f5f0fa;'
                'border:1px solid #d4c4e8;border-radius:10px"' + _ea.SCOPE + '>'
                '<div style="font-weight:700;color:#4a2b60;font-size:.92em;'
                'margin-bottom:6px">Employer &amp; insurer perspective</div>'
                f'<ul style="margin:0;padding-left:18px;color:#5b6673;'
                f'font-size:.87em">{_emp_li}</ul></div>')

    # --- Retention / reanalysis value ---
    _retention_html = (
        '<div style="margin:12px 0;padding:10px 14px;background:#f7f9fb;'
        'border:1px solid #e3e7ec;border-radius:10px;font-size:.85em;'
        'color:#5b6673">'
        '<strong style="color:#2b3440">Reanalysis:</strong> '
        'each run saves a dated snapshot of the ClinVar-classified variants found (<code>variant_watch.json</code>), and the weekly '
        'ClinVar refresh keeps the release it replaces. Re-running later with <code>--compare</code> on the previous '
        '<code>tier1_results.json</code> lists which variants you carry ClinVar has reclassified since, and separates those from changes '
        'in this program.</div>')

    # --- Competitive positioning footer (credence-good signaling) ---
    _footer_html = (
        '<div style="margin:14px 0;padding:10px 14px;background:#f7f9fb;'
        'border:1px solid #e3e7ec;border-radius:10px;font-size:.78em;'
        'color:#5b6673">'
        'Genomic testing is a <em>credence good</em> &mdash; quality cannot '
        'be evaluated even after consumption. This report includes '
        'cost-effectiveness analysis with probabilistic sensitivity analysis, '
        'a CHEERS 2022 reporting checklist, a parameter provenance registry '
        'that tracks sourced vs. assumption parameters, and reproducible '
        'economic models &mdash; a methodological framework not available in '
        'standard consumer genomics reports.'
        '</div>')

    rec_section = (
        '<section class="rec-section" id="recommendations">'
        "<h2>Actionable recommendations summary</h2>"
        "<p>Based on Tier 1 deterministic lookup. High-significance findings first.</p>"
        + _hero_html
        + '<p class="frame">Lifestyle notes come from the curated variant table and are general information, not personal medical advice.</p>'
        + f'<ul class="rec-list">{rec_items}</ul>'
        + _econ_addendum
        + _loss_html
        + _cascade_html
        + _wait_html
        + _employer_html
        + _retention_html
        + _footer_html
        + "</section>"
    )
    ctx.save(locals(), ("rec_section",))


def _step_toc(ctx: ReportContext):
    """Step 11 of 14: the table of contents entries.

    Reads: cat, cat_id, model, no_ai, qc_result, snps, sorted_cats.
    Writes: ai_tier_note, nav_links, qc_chip.
    """
    if "cat" in ctx:
        cat = ctx.cat
    if "cat_id" in ctx:
        cat_id = ctx.cat_id
    if "model" in ctx:
        model = ctx.model
    if "no_ai" in ctx:
        no_ai = ctx.no_ai
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "snps" in ctx:
        snps = ctx.snps
    if "sorted_cats" in ctx:
        sorted_cats = ctx.sorted_cats

    # ── TOC nav ──
    nav_links = ""
    for cat, snps in sorted_cats:
        cat_id = _cat_id(cat)           # the same slug as the category's <details> id (a second copy of the rule drifted apart once)
        # V4: variant counts inline with nav links
        nav_links += (
            f'<a href="#{cat_id}" class="nl">'
            f'{cat} <span class="nl-count">{len(snps)}</span>'
            f'</a>\n'
        )

    ai_tier_note = (
        f"Tier 1 + Tier 2 AI ({model})"
        if not no_ai
        else "Tier 1 only (--no-ai)"
    )
    qc_chip = ""
    if qc_result:
        qc_chip = (
            f' &nbsp;&middot;&nbsp; '
            f'<span class="hdr-qc {qc_result["grade_class"]}">QC: {qc_result["grade"]}</span>'
        )
    ctx.save(locals(), ("ai_tier_note", "nav_links", "qc_chip",))


def _step_module_sections(ctx: ReportContext):
    """Step 12 of 14: the haplogroup, interaction, professional, V3, V4 and V5 sections.

    Reads: addiction_genetics_result, allergy_result, ancestral_story_result, ancestry_result, ancient_dna_result,
        blood_type_result, bloodwork_result, carrier_result, clinical_variants_result, counseling_result,
        cross_cat_synthesis, deep_ancestry_result, environmental_optimization_result, expanded_pgs_result,
        family_planning_result, gene_detection_result, genetic_age_result, genome_build, hla_result, holistic_synthesis_result,
        immunogenetics_result, imputation_info, interactions_result, keratoconus_assessment,
        life_stage_playbook_result, local_ancestry_result, medications_result, module_ai, mr_result, mt_result,
        neurochemistry_result, no_ai, novel_variants_result, pgx_result, pgx_sim_result, phewas_result,
        polygenic_traits_result, prs_result, qc_result, read_findings_result, read_scan_values, references_used, reproductive_result,
        reproductive_risk_costs, roh_result, tnrc18_result, traits_result, voi_result, wellness_result, y_result,
        intelligence_markers_result.
    Writes: addiction_genetics_html, allergy_html, ancestral_story_html, ancestry_html, ancient_dna_html,
        bioage_html, blood_type_html, carrier_html, clinical_variants_html, counseling_html, cross_cat_html,
        deep_ancestry_html, environmental_optimization_html, expanded_pgs_html, family_planning_html,
        gene_detection_html, genetic_age_html, hla_html, holistic_synthesis_html, immunogenetics_html,
        imputation_html, interactions_html, keratoconus_html, life_stage_playbook_html, local_ancestry_html,
        medications_html, mr_html, mtdna_section_html, neurochemistry_html, novel_variants_html, pgx_html,
        pgx_sim_html, phewas_html, polygenic_traits_html, prs_html, qc_html, read_scans_html, references_html, reproductive_html,
        roh_html, tnrc18_html, traits_html, urologic_detection_html, voi_html, wellness_html, ydna_section_html,
        intelligence_markers_html.
    """
    if "addiction_genetics_result" in ctx:
        addiction_genetics_result = ctx.addiction_genetics_result
    if "allergy_result" in ctx:
        allergy_result = ctx.allergy_result
    if "ancestral_story_result" in ctx:
        ancestral_story_result = ctx.ancestral_story_result
    if "ancestry_result" in ctx:
        ancestry_result = ctx.ancestry_result
    ancient_dna_result = ctx.ancient_dna_result if "ancient_dna_result" in ctx else None
    read_findings_result = ctx.read_findings_result if "read_findings_result" in ctx else None
    read_scan_values = ctx.read_scan_values if "read_scan_values" in ctx else None
    if "blood_type_result" in ctx:
        blood_type_result = ctx.blood_type_result
    if "bloodwork_result" in ctx:
        bloodwork_result = ctx.bloodwork_result
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "clinical_variants_result" in ctx:
        clinical_variants_result = ctx.clinical_variants_result
    if "counseling_result" in ctx:
        counseling_result = ctx.counseling_result
    if "cross_cat_synthesis" in ctx:
        cross_cat_synthesis = ctx.cross_cat_synthesis
    if "deep_ancestry_result" in ctx:
        deep_ancestry_result = ctx.deep_ancestry_result
    if "environmental_optimization_result" in ctx:
        environmental_optimization_result = ctx.environmental_optimization_result
    if "expanded_pgs_result" in ctx:
        expanded_pgs_result = ctx.expanded_pgs_result
    if "family_planning_result" in ctx:
        family_planning_result = ctx.family_planning_result
    if "gene_detection_result" in ctx:
        gene_detection_result = ctx.gene_detection_result
    if "genetic_age_result" in ctx:
        genetic_age_result = ctx.genetic_age_result
    if "hla_result" in ctx:
        hla_result = ctx.hla_result
    if "holistic_synthesis_result" in ctx:
        holistic_synthesis_result = ctx.holistic_synthesis_result
    if "immunogenetics_result" in ctx:
        immunogenetics_result = ctx.immunogenetics_result
    if "imputation_info" in ctx:
        imputation_info = ctx.imputation_info
    if "interactions_result" in ctx:
        interactions_result = ctx.interactions_result
    if "keratoconus_assessment" in ctx:
        keratoconus_assessment = ctx.keratoconus_assessment
    if "life_stage_playbook_result" in ctx:
        life_stage_playbook_result = ctx.life_stage_playbook_result
    if "local_ancestry_result" in ctx:
        local_ancestry_result = ctx.local_ancestry_result
    if "medications_result" in ctx:
        medications_result = ctx.medications_result
    if "module_ai" in ctx:
        module_ai = ctx.module_ai
    if "mr_result" in ctx:
        mr_result = ctx.mr_result
    if "mt_result" in ctx:
        mt_result = ctx.mt_result
    if "neurochemistry_result" in ctx:
        neurochemistry_result = ctx.neurochemistry_result
    if "no_ai" in ctx:
        no_ai = ctx.no_ai
    if "novel_variants_result" in ctx:
        novel_variants_result = ctx.novel_variants_result
    if "pgx_result" in ctx:
        pgx_result = ctx.pgx_result
    if "pgx_sim_result" in ctx:
        pgx_sim_result = ctx.pgx_sim_result
    if "phewas_result" in ctx:
        phewas_result = ctx.phewas_result
    if "polygenic_traits_result" in ctx:
        polygenic_traits_result = ctx.polygenic_traits_result
    if "prs_result" in ctx:
        prs_result = ctx.prs_result
    if "qc_result" in ctx:
        qc_result = ctx.qc_result
    if "references_used" in ctx:
        references_used = ctx.references_used
    if "reproductive_result" in ctx:
        reproductive_result = ctx.reproductive_result
    if "reproductive_risk_costs" in ctx:
        reproductive_risk_costs = ctx.reproductive_risk_costs
    if "roh_result" in ctx:
        roh_result = ctx.roh_result
    if "tnrc18_result" in ctx:
        tnrc18_result = ctx.tnrc18_result
    intelligence_markers_result = None
    if "intelligence_markers_result" in ctx:
        intelligence_markers_result = ctx.intelligence_markers_result
    if "traits_result" in ctx:
        traits_result = ctx.traits_result
    if "voi_result" in ctx:
        voi_result = ctx.voi_result
    if "wellness_result" in ctx:
        wellness_result = ctx.wellness_result
    if "y_result" in ctx:
        y_result = ctx.y_result

    # ── Y-DNA section ──
    ydna_section_html = build_ydna_html(y_result) if y_result else ""

    # ── mtDNA section ──
    mtdna_section_html = build_mtdna_html(mt_result) if mt_result else ""

    # ── Cross-Category Interactions section ──
    cross_cat_html = ""
    if not no_ai and cross_cat_synthesis:
        cross_cat_html = (
            '<section class="cross-cat-section" id="cross-category">'
            f'{ai_warning_html()}'
            '<h2>Cross-Category Interactions <span class="ai-pill">AI</span></h2>'
            '<p class="cross-cat-intro">How findings from different categories '
            'compound or interact in ways that wouldn\'t be obvious from any '
            'single-category view.</p>'
            f'<div class="cross-cat-content">{md_to_html(cross_cat_synthesis)}</div>'
            "</section>"
        )

    # ── Professional-grade sections ──
    qc_html = build_qc_html(qc_result)
    prs_html = build_prs_html(prs_result)
    # the PharmCAT second opinion (report/pages/pharmcat.py): display only, inside the PGx section, after the gene cards
    from report.pages.pharmcat import build_pharmcat_html
    pharmcat_html = build_pharmcat_html(pgx_result, ctx.pharmcat_result if "pharmcat_result" in ctx else None)
    pgx_html = build_pgx_html(pgx_result, second_opinion_html=pharmcat_html)
    interactions_html = build_interactions_html(interactions_result)
    carrier_html = build_carrier_html(carrier_result)
    traits_html = build_traits_html(traits_result)
    # HV-07: the ClinVar screen and the gene detection run after the counseling stage; their specialist-level calls join the triggers here.
    from report.counseling import with_screen_triggers
    counseling_result = with_screen_triggers(counseling_result, clinical_variants_result, gene_detection_result)
    ctx.counseling_result = counseling_result          # the decision tiles and the coverage block count the same list
    counseling_html = build_counseling_html(counseling_result)
    references_html = build_references_html(references_used)
    # ── V3 sections ──
    imputation_html = build_imputation_html(imputation_info)
    expanded_pgs_html = build_expanded_pgs_html(expanded_pgs_result)
    keratoconus_html = build_keratoconus_html(keratoconus_assessment)
    from report.allergy_section import build_allergy_html
    allergy_html = build_allergy_html(allergy_result)
    ancestry_html = build_ancestry_html(ancestry_result)
    deep_ancestry_html = build_deep_ancestry_html(deep_ancestry_result)
    ancient_dna_html = render_ancient_dna_section(ancient_dna_result)
    read_scans_html = render_read_scans_section(read_findings_result, read_scan_values)
    blood_type_html = build_blood_type_html(blood_type_result)
    immunogenetics_html = build_immunogenetics_html(immunogenetics_result)
    neurochemistry_html = build_neurochemistry_html(neurochemistry_result)
    holistic_synthesis_html = with_lifestyle_line(build_holistic_synthesis_html(holistic_synthesis_result))
    addiction_genetics_html = build_addiction_genetics_html(addiction_genetics_result)
    family_planning_html = build_family_planning_html(family_planning_result, reproductive_risk_costs)
    clinical_variants_html = build_clinical_variants_html(clinical_variants_result, build=str(ctx.genome_build or "") if "genome_build" in ctx else "", roh_result=roh_result)
    from econ.totals.gene_detection_values import clinvar_listed_genes as _clinvar_genes
    from report.gene_detection_html import with_economics as _with_gd_economics
    _gd_with_econ = _with_gd_economics(gene_detection_result, _clinvar_genes(clinical_variants_result))      # RC9 M-01: each condition's value or reason
    gene_detection_html = build_gene_detection_html(_gd_with_econ)
    urologic_detection_html = build_urologic_detection_html(_gd_with_econ, clinical_variants_result)
    novel_variants_html = build_novel_variants_html(novel_variants_result)
    voi_html = build_voi_html(voi_result)
    polygenic_traits_html = build_polygenic_traits_html(polygenic_traits_result)
    try:
        from risk.tnrc18_marker import build_tnrc18_html as _build_tnrc18
        tnrc18_html = _build_tnrc18(tnrc18_result)
    except Exception as _e:
        from core.console import log
        log(f"  WARNING: building the TNRC18 section failed ({type(_e).__name__}: {_e}); it is left out of the report")
        tnrc18_html = ""
    try:
        from report.pages.intelligence_markers import build_intelligence_markers_html
        intelligence_markers_html = build_intelligence_markers_html(intelligence_markers_result)
    except Exception as _e:
        from core.console import log
        log(f"  WARNING: building the Biological intelligence markers section failed ({type(_e).__name__}: {_e}); it is left out of the report")
        intelligence_markers_html = ""
    environmental_optimization_html = with_lifestyle_line(build_environmental_optimization_html(environmental_optimization_result))
    life_stage_playbook_html = with_lifestyle_line(build_life_stage_playbook_html(life_stage_playbook_result))
    ancestral_story_html = build_ancestral_story_html(ancestral_story_result)

    # AI on all tiers — attach each module's local-AI interpretation under its heading.
    _mai = module_ai or {}
    deep_ancestry_html = _prepend_ai_interpretation(deep_ancestry_html, _mai.get("deep-ancestry"))
    blood_type_html = _prepend_ai_interpretation(blood_type_html, _mai.get("blood-type"))
    immunogenetics_html = _prepend_ai_interpretation(immunogenetics_html, _mai.get("immunogenetics"))
    neurochemistry_html = _prepend_ai_interpretation(neurochemistry_html, _mai.get("neurochemistry"))
    holistic_synthesis_html = _prepend_ai_interpretation(holistic_synthesis_html, _mai.get("holistic-synthesis"))
    clinical_variants_html = _prepend_ai_interpretation(clinical_variants_html, _mai.get("clinical-variants"))
    novel_variants_html = _prepend_ai_interpretation(novel_variants_html, _mai.get("novel-variants"))
    voi_html = _prepend_ai_interpretation(voi_html, _mai.get("value-of-information"))
    addiction_genetics_html = _prepend_ai_interpretation(addiction_genetics_html, _mai.get("addiction-genetics"))
    family_planning_html = _prepend_ai_interpretation(family_planning_html, _mai.get("family-planning"))
    polygenic_traits_html = _prepend_ai_interpretation(polygenic_traits_html, _mai.get("polygenic-traits"))
    environmental_optimization_html = _prepend_ai_interpretation(environmental_optimization_html, _mai.get("environmental-optimization"))
    medications_html = build_medications_html(medications_result, pgx_result)
    # ── V4 sections ──
    wellness_html = with_lifestyle_line(build_wellness_html(wellness_result))
    bioage_html = build_biological_age_html(bloodwork_result)
    # ── V5 sections ──
    hla_html = build_hla_html(hla_result, ancestry_result)
    roh_html = build_roh_html(roh_result, family_planning=any(e.get("model_key") == "roh_family_planning" for e in (read_scan_values or {}).get("entries") or ()))
    local_ancestry_html = build_local_ancestry_html(local_ancestry_result)
    phewas_html = build_phewas_html(phewas_result)
    mr_html = build_mr_html(mr_result)
    genetic_age_html = build_genetic_age_html(genetic_age_result)
    pgx_sim_html = build_pgx_sim_html(pgx_sim_result)
    reproductive_html = build_reproductive_html(reproductive_result, reproductive_risk_costs)
    ctx.save(locals(), ("addiction_genetics_html", "allergy_html", "ancestral_story_html", "ancestry_html", "ancient_dna_html", "read_scans_html", "bioage_html", "blood_type_html", "carrier_html", "clinical_variants_html", "counseling_html", "cross_cat_html", "deep_ancestry_html", "environmental_optimization_html", "expanded_pgs_html", "family_planning_html", "gene_detection_html", "genetic_age_html", "hla_html", "holistic_synthesis_html", "immunogenetics_html", "imputation_html", "intelligence_markers_html", "interactions_html", "keratoconus_html", "life_stage_playbook_html", "local_ancestry_html", "medications_html", "mr_html", "mtdna_section_html", "neurochemistry_html", "novel_variants_html", "pgx_html", "pgx_sim_html", "phewas_html", "polygenic_traits_html", "prs_html", "qc_html", "references_html", "reproductive_html", "roh_html", "tnrc18_html", "traits_html", "urologic_detection_html", "voi_html", "wellness_html", "ydna_section_html",))


def _step_personal_mode(ctx: ReportContext):
    """Step 13 of 14: personal mode: the one qualified economics path; the independent renderers suppressed.

    Reads: _qualified_early, economics_result, pharmgkb_result, reproductive_econ, substitution_econ,
        top_drugs_result, voi_html, voi_result.
    Writes: economics_html, pharmgkb_html, qualified_economics_html, separate_arms_html, top_drugs_html, voi_html.
    """
    if "_qualified_early" in ctx:
        _qualified_early = ctx._qualified_early
    if "economics_result" in ctx:
        economics_result = ctx.economics_result
    if "pharmgkb_result" in ctx:
        pharmgkb_result = ctx.pharmgkb_result
    if "reproductive_econ" in ctx:
        reproductive_econ = ctx.reproductive_econ
    if "substitution_econ" in ctx:
        substitution_econ = ctx.substitution_econ
    if "top_drugs_result" in ctx:
        top_drugs_result = ctx.top_drugs_result
    if "voi_html" in ctx:
        voi_html = ctx.voi_html
    if "voi_result" in ctx:
        voi_result = ctx.voi_result
    # ── PERSONAL MODE: one qualified path, the others suppressed ──────
    #
    # `voi_html` and `separate_arms_html` build their dollars and QALYs
    # independently of the qualification gate. In PERSONAL_LOCAL they are
    # replaced by a block rendered from the canonical result set, because a
    # visible unqualified figure is what this gate exists to prevent, and
    # labeling an independently-constructed number would only decorate it.
    #
    # Other modes are untouched: a benchmark or developer run keeps the
    # legacy surfaces for reconciliation.
    from core.privacy_mode import ExecutionMode as _EM, active_mode as _am
    from econ.qualification.qualified_surface import Surface as _Surf

    _personal = _am() is _EM.PERSONAL_LOCAL
    _suppress = ((_Surf.POOLED_ECONOMICS, _Surf.VALUE_OF_INFORMATION,
                  _Surf.REPLACEMENT_TESTING, _Surf.REPRODUCTIVE)
                 if _personal else ())
    # The canonical set keeps EVERY surface: the goal is to show each
    # figure WITH its qualification, not to hide numbers. What personal
    # mode suppresses is the four INDEPENDENT renderers that would emit the
    # same quantities again without a qualification beside them.
    import dataclasses as _dc

    # THE SAME ARGUMENTS AS report/payload.py. This slot used to receive
    # economics_result, so the main report's canonical set could not hold
    # the personal-sheet items the payload's set carried.
    _qualified = _qualified_early
    if _suppress:
        _qualified = _dc.replace(_qualified, surfaces_suppressed=_suppress)
    # THE TWO FIGURES AT THE HEAD OF PART 2 (project, 2026-12-01): the calculated total sits at the same size as the evidence-qualified
    # cards below it, labeled, in no total. It is added here, not inside `build_qualified_economics_html`, whose one-argument signature
    # (the canonical set only) is pinned by `test_report_qualification_bypass`.
    from report.calculated_total import by_finding_html as _by_finding_html
    from report.calculated_total import model_views_html as _model_views_html
    from report.calculated_total import tile_html as _calc_tile_html
    _calc_head = _calc_tile_html(economics_result, (voi_result or {}).get("modeled_total"))
    if _calc_head:
        _calc_head = ('<div style="display:flex;gap:12px;flex-wrap:wrap;margin:14px 0">' + _calc_head + '</div>'
                      + _by_finding_html(economics_result, (voi_result or {}).get("modeled_total")))
    from report.calculated_total import CalculatedBeside as _CalculatedBeside
    from report.pages.economics.tables import calculated_beside as _calculated_beside
    with _calculated_beside(_CalculatedBeside(economics_result, (voi_result or {}).get("modeled_total"))):
        _qualified_html = build_qualified_economics_html(_qualified)
    qualified_economics_html = (_calc_head + _qualified_html
                                + _model_views_html(voi_result, economics_result) + build_finding_routing_html())

    if _personal:
        voi_html = ""
        separate_arms_html = ""
        economics_html = build_economics_html(economics_result, (voi_result or {}).get("modeled_total"))
    else:
        separate_arms_html = build_separate_arms_html(reproductive_econ,
                                                      substitution_econ)
        economics_html = build_economics_html(economics_result, (voi_result or {}).get("modeled_total"))
    pharmgkb_html = build_pharmgkb_html(pharmgkb_result)
    top_drugs_html = build_top_drugs_html(top_drugs_result)
    ctx.save(locals(), ("economics_html", "pharmgkb_html", "qualified_economics_html", "separate_arms_html", "top_drugs_html", "voi_html",))


def _step_late_sections(ctx: ReportContext):
    """Step 14 of 14: the V9 and V10 sections.

    Reads: detox_result, metal_oxidative_result, urologic_result.
    Writes: detox_html, metal_oxidative_html, urologic_html.
    """
    if "detox_result" in ctx:
        detox_result = ctx.detox_result
    if "metal_oxidative_result" in ctx:
        metal_oxidative_result = ctx.metal_oxidative_result
    if "urologic_result" in ctx:
        urologic_result = ctx.urologic_result
    # ── V9/V10 sections ──
    detox_html = build_detox_html(detox_result)
    urologic_html = build_urologic_html(urologic_result)
    metal_oxidative_html = build_metal_oxidative_html(metal_oxidative_result)
    ctx.save(locals(), ("detox_html", "metal_oxidative_html", "urologic_html",))


# The preparation, in order. Each step is a function above.
_BUILD_STEPS = (
    _step_categories,
    _step_category_sections,
    _step_apoe,
    _step_executive_summary,
    _step_hero_banner,
    _step_research_blocks,
    _step_recommendations,
    _step_nudges,
    _step_family_cascade,
    _step_value_propositions,
    _step_toc,
    _step_module_sections,
    _step_personal_mode,
    _step_late_sections,
)


def _document_head(
        *, report_date,
) -> str:
    """Doctype, <head> and the stylesheet."""
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>DNA Analysis Report — {report_date}</title>
<style>
{REPORT_CSS}
</style>
<style data-section-only="report-layout">
{LAYOUT_CSS}
</style>
</head>
<body>

"""


def _mode_line(report_mode: str) -> str:
    """The one visible line that says which mode this report is, so nobody reads a summary as the whole analysis; none for the
    comprehensive report (it holds every section)."""
    note = REPORT_MODE_NOTES.get(report_mode)
    return f'  <div class="hdr-mode" id="report-mode"><strong>{note}</strong></div>\n' if note else ""


def _page_header(*, ai_tier_note, dna_filename, qc_chip, report_date, report_mode="comprehensive") -> str:
    """The page header (the title is the page's one `<h1>`), one line that stays on screen (the title, the date, the QC grade),
    then the source, the AI tier and the build provenance at the top of the page. It opens the `<main>` landmark, which `_document_of` closes. The build stamp must stay on the page's first screen: the PDF's
    contents find where the report body starts by it (`core/pdf_export.py::_toc_page_numbers`)."""
    n_curated = len(load_snp_database())       # the sentence below counts the table's rows; it once said 400 where the table held 609
    return f"""<header class="hdr">
<div class="hdr-inner">
  <div class="hdr-line">
    <h1 class="hdr-title">DNA Analysis Report <span class="hdr-version">{VERSION_LABEL}</span></h1>
    <div class="hdr-when">{report_date}{qc_chip}</div>
  </div>
</div>
</header>

<main class="wrap" id="report-main">
<div class="hdr-sub">
  <div class="hdr-meta">Generated: {report_date}&nbsp;&middot;&nbsp;
  Source: {dna_filename}&nbsp;&middot;&nbsp;{ai_tier_note}</div>
  <!-- Build provenance. One grep-able line naming the commit this report came
       from, so a stale artifact can never again be mistaken for a current one
       by inspection. "+dirty" means the working tree had uncommitted edits,
       i.e. this report reflects code that is in no commit. -->
  <div class="hdr-build">{build_stamp.build_stamp()["marker"]}</div>
{_mode_line(report_mode)}</div>

<div class="disc"><p class="disc-p">
<strong>&#9888;&#65039; Informational and educational use only &mdash; not a
clinical diagnostic.</strong>
This report integrates a curated variant database ({n_curated} variants), CPIC-style
pharmacogenomic phenotyping, curated polygenic risk scores, compound
heterozygosity detection, carrier-status analysis, trait predictions, and
optional local-AI interpretation. <strong>It is not a CLIA/CAP-certified
clinical laboratory result.</strong> Findings — especially pharmacogenomic
phenotypes and pathogenic variants — should be confirmed by a clinical
laboratory before any medical decision is made. Polygenic risk scores are
curated-variant approximations, not full clinical-grade PGS. Always consult
a qualified physician, clinical pharmacist, or board-certified genetic
counselor before acting on any finding in this report.</p>
<p class="disc-p"><strong>Reading the results:</strong> every score (polygenic, pharmacogenomic,
ancestry, and haplogroup) is labeled with an explicit <em>confidence</em> level
and the number of SNPs actually typed versus expected. Results marked
<em>low confidence</em> or <em>indeterminate</em> were computed on too few
markers to be reliable and should not be interpreted; they are shown only for
transparency.</p>
</div>


"""


#: The report's five parts, in reading order (C9, 2026-11-23, from the project's ideas of 2026-10-31): the summary, then the
#: economics (it is a health-economics product), health and medicines, ancestry and traits, data quality and methods. Each
#: part is (anchor, title, note, groups); a group is (label or None, section keys). `_SECTION_LINKS` names each key's anchor
#: and contents label, and `_report_sections` its HTML. Every section the report had keeps its place in one part.
#: F1 (Lane F, 2026-11-27, the external review's P1 "move overall panel coverage onto the first page"): the coverage block comes first in
#: the summary, right under the decision tiles (`_decision_tiles`, the part's lead), so how much of the file could be read is on the
#: first screen before any finding is listed.
_PARTS: tuple[tuple[str, str, str, tuple[tuple[str | None, tuple[str, ...]], ...]], ...] = (
    ("part-summary", "Summary", "What this report found, and what to do about it",
     ((None, ("coverage", "key_findings", "exec", "recommendations", "provenance")),)),
    ("part-economics", "Economics", "What the findings are worth, and how far the evidence supports it",
     ((None, ("other_values", "economics_block", "health_economics", "voi", "commercial_cost", "program_view")),)),
    ("part-health", "Health and medicines", "Variants, conditions, medicines, risk scores, family and wellness",
     (("Findings", ("supplements", "apoe", "clinical_variants", "gene_detection", "urologic_detection", "novel_variants",
                    "read_scans", "carrier", "counseling", "interactions", "keratoconus", "allergy")),
      ("Medicines", ("pgx_actionable", "pgx_compact", "pgx", "pharmgkb", "top_drugs", "medications", "pgx_sim")),
      ("Risk scores", ("prs", "expanded_pgs", "phewas", "mr", "genetic_age")),
      ("Family", ("family_planning", "reproductive", "separate_arms")),
      ("Wellness", ("wellness", "detox", "urologic", "metal_oxidative", "immunogenetics", "hla", "neurochemistry",
                    "addiction_genetics", "holistic_synthesis", "environmental_optimization", "life_stage_playbook")),
      ("By category", ("categories", "cross_cat")))),
    ("part-ancestry", "Ancestry and traits", "Where your DNA comes from, and the traits it reads",
     (("Ancestry", ("ancestry", "deep_ancestry", "ancient_dna", "ancestral_story", "ydna", "mtdna", "local_ancestry",
                    "roh")),
      ("Traits", ("blood_type", "polygenic_traits", "traits")))),
    # EXPLORATORY RESEARCH (external review, 2026-11-24): research-stage genetics sits apart from the personal medical summary. It comes before
    # the data-quality part because the methodology section is written after the last part and must follow the part that lists it.
    ("part-exploratory", "Exploratory research",
     "Research-stage genetics, kept apart from the medical summary; none of it is a clinical finding",
     ((None, ("intelligence_markers",)),)),
    ("part-quality", "Data quality and methods", "What the file let the analysis read, and how it was done",
     ((None, ("qc", "counts", "imputation", "references", "methodology", "model_audit")),)),
)

#: The part that is kept even with no section of its own: the methodology and the model-audit appendix are written after the parts and always follow it.
_ALWAYS_KEPT_PART = "part-quality"

#: Each section's link target and its label in the contents, in sentence case. The supplement section is written into the page
#: after it is built (`wellness/supplements.py::inject_report_section`), so its link is listed here when that will happen.
_SECTION_LINKS: dict[str, tuple[str, str]] = {
    "key_findings": ("#key-findings", "Key findings"), "exec": ("#exec-summary", "Executive summary"),
    "recommendations": ("#recommendations", "Actionable recommendations"),
    "provenance": ("#report-provenance", "What this report read"), "coverage": ("#coverage", "Coverage and confidence"),
    "other_values": ("#other-modeled-values", "Other modeled values"),
    "economics_block": ("#part-economics", "Reference case and modeled value"),
    "health_economics": ("#health-economics", "Health economics per finding"),
    "voi": ("#value-of-information", "Value of information"), "commercial_cost": ("#commercial-cost", "Commercial cost"),
    "program_view": ("#program-view", "Payer view (hypothetical)"),
    "supplements": ("#supplements", "Supplement stack"), "apoe": ("#apoe", "APOE genotype"),
    "clinical_variants": ("#clinical-variants", "Clinical variants"),
    "gene_detection": ("#condition-detection", "Condition detection"),
    "urologic_detection": ("#urologic-detection", "Urinary tract genetics"),
    "novel_variants": ("#novel-variants", "Novel variants"), "read_scans": ("#read-scans", "From your reads"),
    "carrier": ("#carrier-status", "Carrier status"), "counseling": ("#counseling-triggers", "Consultation triggers"),
    "interactions": ("#variant-interactions", "Variant interactions"), "keratoconus": ("#keratoconus", "Eye health: keratoconus"),
    "allergy": ("#allergy-genetics", "Allergies and hypersensitivity"), "pgx": ("#pharmacogenomics", "Pharmacogenomics"),
    "pgx_actionable": ("#pgx-actionable", "Pharmacogenomics: what applies to you"),
    "pgx_compact": ("#pharmacogenomics", "Pharmacogenomics"),
    "pharmgkb": ("#pharmgkb-clinical", "PGx variant annotations"), "top_drugs": ("#top-drugs", "Top drugs screen"),
    "medications": ("#medication-review", "Medication review"), "pgx_sim": ("#pgx-simulation", "Drug-response simulation"),
    "prs": ("#polygenic-risk-scores", "Polygenic risk scores"), "expanded_pgs": ("#expanded-pgs", "Expanded polygenic risk scores"),
    "phewas": ("#phewas", "Predicted biomarker and trait profile"), "mr": ("#mendelian-randomization", "Mendelian randomization"),
    "genetic_age": ("#genetic-age", "Genetic longevity profile"), "family_planning": ("#family-planning", "Family planning"),
    "reproductive": ("#reproductive", "Reproductive genetics simulator"), "separate_arms": ("#separate-arms", "Separate arms"),
    "wellness": ("#wellness", "Wellness"), "detox": ("#detoxification", "Detoxification"),
    "urologic": ("#urologic", "Urologic panel"), "metal_oxidative": ("#metal-oxidative", "Metal handling and oxidative defense"),
    "immunogenetics": ("#immunogenetics", "Immunogenetics"), "hla": ("#hla-immune", "Immune genotype (HLA)"),
    "neurochemistry": ("#neurochemistry", "Neurochemistry"),
    "addiction_genetics": ("#addiction-genetics", "Addiction genetics"),
    "holistic_synthesis": ("#holistic-synthesis", "Holistic synthesis"),
    "environmental_optimization": ("#environmental-optimization", "Environmental optimization"),
    "life_stage_playbook": ("#life-stage-playbook", "Life-stage playbook"),
    "cross_cat": ("#cross-category", "Cross-category interactions"), "ancestry": ("#ancestry", "Ancestry"),
    "deep_ancestry": ("#deep-ancestry", "Deep ancestry"), "ancient_dna": ("#ancient-dna", "Ancient DNA"),
    "ancestral_story": ("#ancestral-story", "Ancestral story"), "ydna": ("#y-haplogroup", "Y-DNA haplogroup"),
    "mtdna": ("#mt-haplogroup", "mtDNA haplogroup"), "local_ancestry": ("#local-ancestry", "Local ancestry"),
    "roh": ("#runs-of-homozygosity", "Runs of homozygosity"), "blood_type": ("#blood-type", "Blood type"),
    "polygenic_traits": ("#polygenic-traits", "Trait genetics"), "traits": ("#trait-predictions", "Trait predictions"),
    "intelligence_markers": ("#intelligence-markers", "Neurodevelopment and cognitive genetics"),
    "qc": ("#quality-control", "Data quality and callability"),
    "counts": ("#file-counts", "What the file contained"),
    "imputation": ("#imputation", "Imputation"), "references": ("#references", "References and evidence"),
    "methodology": ("#methodology", "Methodology"), "model_audit": ("#model-audit-appendix", "Appendix: model audit"),
}


# ── REPORT MODES (external review, 2026-11-24, P1-4) ──
# One payload, one build, one set of figures: a mode is a FILTER over the section keys of `_PARTS` (and the sections written into the page after
# it is built). It never recomputes or rewords: every section a mode keeps is byte-identical to that section in the comprehensive report, and
# `comprehensive` (every section) is the report as it was before modes existed, so it stays the default. "163 pages is too long for a default
# personal report ... keep the existing comprehensive report, just stop requiring every audience to consume it."
#: sections written into the page after `build_html_report`, which a mode may also name
INJECTED_SECTIONS = ("batched_interpretation",)
DEFAULT_REPORT_MODE = _modes.DEFAULT_MODE
#: blocks one mode alone writes, in place of a section the mode holds in another form: the summary's compact pharmacogenomics block (the drug-by-gene
#: grid that leads the section) and the professional report's compact pharmacogenomics section (the same text with a table for its lead and its folds
#: collapsed in print). The pharmacogenomics section is a third of the whole report with its folds printed open, which is too long for either.
_SUMMARY_BLOCKS = frozenset({"pgx_actionable"})
_PROFESSIONAL_BLOCKS = frozenset({"pgx_compact"})
_COMPACT_BLOCKS = _SUMMARY_BLOCKS | _PROFESSIONAL_BLOCKS
_ALL_SECTIONS = (frozenset(k for _a, _t, _n, groups in _PARTS for _l, keys in groups for k in keys) | frozenset(INJECTED_SECTIONS)) - _COMPACT_BLOCKS
_EVERY_KEY = _ALL_SECTIONS | _COMPACT_BLOCKS

#: the personal summary (target 5 to 10 pages): what was found and what to do about it, how far to trust it, and its limits. The
#: methodology is the professional report's; the summary's limits are the coverage block, the quality section and the header's disclaimer
_SUMMARY_SECTIONS = frozenset({"key_findings", "coverage", "exec", "recommendations", "counseling", "carrier", "pgx_actionable", "qc",
                               "counts", "provenance"})
#: the professional report (target 20 to 40 pages): the clinical evidence, the pharmacogenomics, the economic decision pathways and the supporting
#: references, without the wellness, ancestry, allergy and trait material. Its pharmacogenomics section is the compact one: every finding is a row of
#: its table, and the folds that hold the rest stay in the page, collapsed in print (the PharmGKB and top-drugs sections link to it)
_PROFESSIONAL_SECTIONS = (_SUMMARY_SECTIONS - _SUMMARY_BLOCKS) | _PROFESSIONAL_BLOCKS | frozenset({
    "methodology", "other_values", "economics_block", "health_economics", "voi", "commercial_cost", "program_view", "apoe", "clinical_variants",
    "gene_detection", "urologic_detection", "novel_variants", "read_scans", "interactions", "keratoconus", "pharmgkb", "top_drugs",
    "medications", "pgx_sim", "prs", "family_planning", "reproductive", "separate_arms", "references", "imputation",
    "batched_interpretation"})
REPORT_MODES: dict[str, frozenset[str]] = {"summary": _SUMMARY_SECTIONS, "professional": _PROFESSIONAL_SECTIONS,
                                           "comprehensive": _ALL_SECTIONS}
#: what the cover says of a mode that does not hold every section (the one line of `_page_header` and of the PDF cover)
REPORT_MODE_NOTES = _modes.NOTES

#: the page fields (`ReportContext` names) each section is built from, blanked when a mode leaves the section out, so that what a kept section
#: says about another ("see the pharmacogenomics section") follows the mode and a link never points at a section the mode does not hold
_SECTION_FIELDS: dict[str, tuple[str, ...]] = {
    "exec": ("exec_html", "exec_summary"), "recommendations": ("rec_section",),
    "other_values": ("other_values_before_html", "other_values_after_html"),
    "economics_block": ("qualified_economics_html", "other_values_before_html", "other_values_after_html"),
    "health_economics": ("economics_html",), "voi": ("voi_html",),
    "apoe": ("apoe_html",), "clinical_variants": ("clinical_variants_html",), "gene_detection": ("gene_detection_html",),
    "urologic_detection": ("urologic_detection_html",), "novel_variants": ("novel_variants_html",), "read_scans": ("read_scans_html",),
    "carrier": ("carrier_html",), "counseling": ("counseling_html",), "interactions": ("interactions_html",),
    "keratoconus": ("keratoconus_html",), "allergy": ("allergy_html",), "pgx": ("pgx_html",), "pharmgkb": ("pharmgkb_html",),
    "top_drugs": ("top_drugs_html",), "medications": ("medications_html",), "pgx_sim": ("pgx_sim_html",), "prs": ("prs_html",),
    "expanded_pgs": ("expanded_pgs_html",), "phewas": ("phewas_html",), "mr": ("mr_html",), "genetic_age": ("genetic_age_html",),
    "family_planning": ("family_planning_html",), "reproductive": ("reproductive_html",), "separate_arms": ("separate_arms_html",),
    "wellness": ("wellness_html", "bioage_html"), "detox": ("detox_html",), "urologic": ("urologic_html",),
    "metal_oxidative": ("metal_oxidative_html",), "immunogenetics": ("immunogenetics_html",), "hla": ("hla_html",),
    "neurochemistry": ("neurochemistry_html",), "addiction_genetics": ("addiction_genetics_html",),
    "holistic_synthesis": ("holistic_synthesis_html",), "environmental_optimization": ("environmental_optimization_html",),
    "life_stage_playbook": ("life_stage_playbook_html",), "categories": ("cat_sections_html", "nav_links"),
    "cross_cat": ("cross_cat_html",), "ancestry": ("ancestry_html",), "deep_ancestry": ("deep_ancestry_html",),
    "ancient_dna": ("ancient_dna_html",), "ancestral_story": ("ancestral_story_html",), "ydna": ("ydna_section_html",),
    "mtdna": ("mtdna_section_html", "mt_result"), "local_ancestry": ("local_ancestry_html",), "roh": ("roh_html",),
    "blood_type": ("blood_type_html",), "polygenic_traits": ("polygenic_traits_html", "tnrc18_html"), "traits": ("traits_html",),
    "intelligence_markers": ("intelligence_markers_html",), "qc": ("qc_html",), "imputation": ("imputation_html",),
    "references": ("references_html",), "model_audit": ("model_audit_html",),
}


#: The sections the document being written holds. `_render_document` sets it for the length of one build; `_table_of_contents` and
#: `_report_sections` read it, so neither signature grows an argument (the layout tests call both with every parameter filled).
_KEPT_NOW: contextvars.ContextVar[frozenset[str]] = contextvars.ContextVar("report_kept_sections", default=_EVERY_KEY)


def report_mode_sections(mode: str) -> frozenset[str]:
    """The section keys a report mode holds; ValueError for a mode that does not exist."""
    try:
        return REPORT_MODES[mode]
    except KeyError:
        raise ValueError(f"unknown report mode {mode!r}; the modes are {', '.join(REPORT_MODES)}") from None


def mode_holds(mode: str, key: str) -> bool:
    """Whether a report mode holds a section (a `_PARTS` key, or one of `INJECTED_SECTIONS`)."""
    return key in report_mode_sections(mode)


def _mode_view(ctx: ReportContext) -> ReportContext:
    """The context the document is written from: `ctx` itself for the comprehensive report, else a copy in which the fields of every section
    the mode leaves out are empty (a section that is empty is neither written nor listed in the contents)."""
    mode = ctx.report_mode if "report_mode" in ctx else DEFAULT_REPORT_MODE
    kept = report_mode_sections(mode)
    if kept == _ALL_SECTIONS:
        return ctx
    view = ReportContext(dict(ctx.__dict__))
    for key, fields in _SECTION_FIELDS.items():
        if key not in kept:
            for f in fields:
                if f in view.__dict__:
                    view.__dict__[f] = None if f == "mt_result" else ""
    return view


def _file_counts(*, high_count, risk_variants, sorted_cats, total_matched, unresolved_dosage, estimated_dosage=0,
                 not_interpreted_dosage=0) -> str:
    """What the file contained: the four counts that headed the report until C9 (2026-11-23), unchanged, now in the data
    quality part beside the QC section; the summary leads with decisions instead (`_decision_tiles`)."""
    unresolved = (f'''<div class="stat stat-unresolved" title="The file has no genotype at these curated positions. They
    were neither found to carry nor found clear, and are excluded from the count to the left rather than
    counted as zero."><div class="stat-n">{unresolved_dosage}</div>
    <div class="stat-l">Not Assessable</div></div>''' if unresolved_dosage else "")
    unresolved += (f'''<div class="stat stat-unresolved" title="These rows were read and their genotype is shown, but it is not
    interpreted (each row says why). They are excluded from the count to the left."><div class="stat-n">{not_interpreted_dosage}</div>
    <div class="stat-l">Not Interpreted</div></div>''' if not_interpreted_dosage else "")
    estimated = (f'''<div class="stat stat-estimated" title="These rows' strand could not be confirmed, so their risk-allele
    count is an expected value from population frequencies (each row says how). They are excluded from the
    confirmed count to the left."><div class="stat-n">{estimated_dosage}</div>
    <div class="stat-l">Estimated</div></div>''' if estimated_dosage else "")
    return f"""<section class="qc-counts" id="file-counts">
<h2>What the file contained</h2>
<div class="stats">
  <div class="stat"><div class="stat-n">{total_matched}</div>
    <div class="stat-l">Variants Analyzed</div></div>
  <div class="stat"><div class="stat-n">{risk_variants}</div>
    <div class="stat-l">Risk Alleles Found</div></div>
  {estimated}
  {unresolved}
  <div class="stat"><div class="stat-n">{high_count}</div>
    <div class="stat-l">High Significance</div></div>
  <div class="stat"><div class="stat-n">{len(sorted_cats)}</div>
    <div class="stat-l">Categories</div></div>
</div>
</section>
"""


def _pgx_actionable(ctx: ReportContext) -> str:
    """The compact pharmacogenomics block of the summary: the drug-by-gene grid that leads the full section (`build_drug_gene_grid_html`, its
    own block), with a pointer to the pages made for a pharmacist. The full section, with the gene cards and the drug-database matches,
    is the professional and comprehensive reports'; neither writes this block."""
    from report.pages.pgx import build_drug_gene_grid_html
    grid = build_drug_gene_grid_html(ctx.pgx_result if "pgx_result" in ctx else None)
    if not grid:
        return ""
    grid = grid.replace("(the actionable findings below)", "(the actionable findings under Key findings, above)")
    return ('<section class="pgx-section" id="pgx-actionable"><h2>Pharmacogenomics: what applies to you</h2>' + grid
            + '<p class="pgx-more">The gene-by-gene evidence, the drug-database matches and their caveats are in the comprehensive report. '
            'A list to hand a pharmacist is in <a href="pgx_pharmacist_list.html">pgx_pharmacist_list.html</a>, and a wallet card in '
            '<a href="pgx_wallet_card.html">pgx_wallet_card.html</a>.</p></section>\n')


def _pgx_compact(ctx: ReportContext) -> str:
    """The professional report's pharmacogenomics section: the full section's text with one compact table as its lead and its folds collapsed in
    print (`build_pgx_html(compact=True)`). It carries the id `pharmacogenomics`, so the sections that link to the full section land on it."""
    from report.pages.pgx import build_pgx_html
    from report.pages.pharmcat import build_pharmcat_html
    _pgx = ctx.pgx_result if "pgx_result" in ctx else None
    return build_pgx_html(_pgx, compact=True,
                          second_opinion_html=build_pharmcat_html(_pgx, ctx.pharmcat_result if "pharmcat_result" in ctx else None))


def _provenance(ctx: ReportContext) -> str:
    """What this report read (B8): the program, the input and every reference snapshot, on one table (`report/pages/provenance.py`)."""
    from econ.parameters.reference_versions import snapshot
    from report.pages.provenance import bloodwork_provenance_notes, build_provenance_html
    _bw = (ctx.bloodwork_result if "bloodwork_result" in ctx else None) or {}
    return build_provenance_html(snapshot(), version_label=VERSION_LABEL, dna_filename=ctx.dna_filename,
                                 genome_build=str(ctx.genome_build or "") if "genome_build" in ctx else "",
                                 bloodwork_notes=bloodwork_provenance_notes(_bw))


def _commercial_cost(ctx: ReportContext) -> str:
    """The commercial-cost section: the retail comparison and which test the analysis charges (external review, 2026-11-24, P2)."""
    from report.pages.commercial_cost import build_commercial_cost_html
    return build_commercial_cost_html(ctx.voi_result if "voi_result" in ctx else None)


def _program_view() -> str:
    """The payer-view section (D3, the author, 2026-11-28): a hypothetical plan's budget and the value of information about adopting the program, under "Hypothetical,
    based on assumptions". It takes no run and no genome, so it is the same in every report, and it feeds no total, headline or value: nothing else in the document reads it."""
    from report.program_view import render_program_section
    return render_program_section()


def _decision_counts(ctx: ReportContext) -> dict[str, int]:
    """The three counts of the decision tiles that name something to confirm and act on (`_decision_tiles` counts the same lists), for the
    coverage block: high-significance variant findings, drug-gene findings with a guideline recommendation (one per gene and drug), and
    reasons to see a specialist."""
    high = ctx.high_risk_list if "high_risk_list" in ctx else []
    pgx = (ctx.pgx_result if "pgx_result" in ctx else None) or {}
    pairs = {(a.get("gene"), a.get("drug")) for a in pgx.get("actionable_findings") or [] if a.get("drug")}
    couns = (ctx.counseling_result if "counseling_result" in ctx else None) or {}
    return {"variants": len(high), "drug_gene": len(pairs), "specialist": len(couns.get("triggers") or [])}


def _grade_counts(ctx: ReportContext) -> dict[str, int]:
    """How many of the recommendation lines the summary lists sit on each rung of the evidence hierarchy, by the grade each line carries."""
    from core import evidence_hierarchy as _eh
    grade = _recommendation_grade_of(ctx)
    rows = [*(ctx.high_risk_list if "high_risk_list" in ctx else []), *(ctx.moderate_risk_list if "moderate_risk_list" in ctx else [])]
    counts = {r.key: 0 for r in _eh.RUNGS}
    for r in rows:
        counts[grade(r).rung.key] += 1
    return counts


def _coverage(ctx: ReportContext) -> str:
    """The coverage block of page one (external review 2026-11-24, P1-3): input quality, analytical coverage, confidence and the need for
    clinical confirmation, side by side and never added into one score. Every number is one the run already records: the QC result, its
    panel callability, the grades of the recommendation lines, the counts of the decision tiles."""
    qc = ctx.qc_result if "qc_result" in ctx else None
    if not qc:
        return ""
    from report.pages.coverage import build_coverage_html
    return build_coverage_html(qc, grade_counts=_grade_counts(ctx), confirm=_decision_counts(ctx),
                               quality_section=bool(ctx.qc_html) if "qc_html" in ctx else False)


def _screen_line(ctx: ReportContext) -> str:
    """HV-07: the ClinVar screen's reportable findings under the curated count, counted apart from it (never added into the tile's number)."""
    cv = (ctx.clinical_variants_result if "clinical_variants_result" in ctx else None) or {}
    n = int(cv.get("n_plp") or 0)
    if not cv.get("available") or not n:
        return ""
    return f'<br><small>and {n} ClinVar-screen finding{"s" if n != 1 else ""}, counted apart (ClinVar review stars, not a diagnosis)</small>'


def _decision_tiles(ctx: ReportContext) -> str:
    """Four tiles that open the summary with what calls for a decision, each pointing to the section that reports it in
    full (C9, the project's ideas of 2026-10-31). Each counts a list the sections already show, so no tile adds a figure.

    No dollar tile, decided in Lane C on the project's delegation: the evidence-supported and research values are built
    after this page, from the stage 23 payload, and shown once, on the canonical surface in the economics part (part 2).
    A second rendering here would be a second view of one number, and on a genome with no qualified headline it would put
    a value statement ahead of "Other modeled values" (decision D-042)."""
    high = ctx.high_risk_list if "high_risk_list" in ctx else []
    pgx = (ctx.pgx_result if "pgx_result" in ctx else None) or {}
    # one per gene and drug entry, as the key findings list them (an entry may name a class, such as the PPIs)
    pairs = {(a.get("gene"), a.get("drug")) for a in pgx.get("actionable_findings") or [] if a.get("drug")}
    couns = (ctx.counseling_result if "counseling_result" in ctx else None) or {}
    qc = (ctx.qc_result if "qc_result" in ctx else None) or {}
    has = lambda key: key in ctx and bool(getattr(ctx, key))     # noqa: E731
    tiles = (
        (str(len(high)), "High-significance variant findings" + _screen_line(ctx), "#key-findings"),
        (str(len(pairs)), "Drug-gene findings with a guideline recommendation",
         "#pharmacogenomics" if has("pgx_html") or has("pgx_compact_html")
         else "#pgx-actionable" if has("pgx_actionable_html") else "#key-findings"),
        (str(len(couns.get("triggers") or [])), "Reasons to see a specialist",
         "#counseling-triggers" if has("counseling_html") else "#key-findings"),
        # F2 (a), the project's decision of 2026-11-27: the file's grade never stands alone on the first screen; the tile says how much of
        # what the analysis asked the file could answer, in the coverage block's own words (`report.pages.coverage.answered_text`)
        (_esc(str(qc.get("grade") or "not graded")), "Input file quality" + _answered_line(qc),
         "#coverage" if qc else "#part-quality"),
    )
    return ('<div class="stats dt-tiles">'
            + "".join(f'<a class="stat dt-tile" href="{href}"><div class="stat-n">{n}</div>'
                      f'<div class="dt-l">{label}</div></a>' for n, label, href in tiles)
            + "</div>\n")


def _answered_line(qc: Mapping) -> str:
    """The fourth tile's second line: the analytical coverage beside the file's grade (F2 (a))."""
    from report.pages.coverage import answered_text
    text = answered_text(qc.get("panel_callability") if qc else None)
    return f'<span class="dt-sub">Analytical coverage: {_esc(text) if text else "not measured for this run"}</span>'


def _table_of_contents(
        *, addiction_genetics_html, allergy_html, ancestral_story_html, ancestry_html, ancient_dna_html, read_scans_html,
        blood_type_html, carrier_html, clinical_variants_html, counseling_html, cross_cat_html,
        deep_ancestry_html, detox_html,
        economics_html, environmental_optimization_html, exec_summary, expanded_pgs_html, family_planning_html,
        gene_detection_html, genetic_age_html, hla_html, holistic_synthesis_html, immunogenetics_html,
        imputation_html, intelligence_markers_html, interactions_html, keratoconus_html, life_stage_playbook_html,
        local_ancestry_html, medications_html, metal_oxidative_html, mr_html, mt_result, nav_links, neurochemistry_html, no_ai,
        novel_variants_html, pgx_html, pgx_sim_html, pharmgkb_html, phewas_html, polygenic_traits_html, prs_html,
        qc_html, references_html, reproductive_html, roh_html, separate_arms_html, top_drugs_html, traits_html,
        urologic_detection_html, urologic_html, voi_html, wellness_html,
        other_values=False, model_audit=False, supplements=False, ydna=True, coverage=False,
        commercial_cost=False, pgx_actionable=False, pgx_compact=False, provenance=False, program_view=False,
) -> str:
    """The contents, part by part (`_PARTS`): a column beside the text on a laptop-wide window, a block of links above the
    summary on a narrower one (`report/components/report_layout_css.py`). It lists only the sections this report has. The
    `toc` class keeps it out of the PDF, which prints its own contents (`core/pdf_export.py`)."""
    present = {
        "key_findings": True, "coverage": coverage, "exec": bool(not no_ai and exec_summary), "recommendations": True,
        "provenance": provenance,
        "other_values": other_values, "economics_block": False, "health_economics": bool(economics_html),
        "voi": bool(voi_html), "commercial_cost": commercial_cost, "program_view": program_view, "supplements": supplements, "apoe": True, "clinical_variants": bool(clinical_variants_html),
        "gene_detection": bool(gene_detection_html), "urologic_detection": bool(urologic_detection_html),
        "novel_variants": bool(novel_variants_html), "read_scans": bool(read_scans_html), "carrier": bool(carrier_html),
        "counseling": bool(counseling_html), "interactions": bool(interactions_html), "keratoconus": bool(keratoconus_html),
        "allergy": bool(allergy_html), "pgx": bool(pgx_html), "pgx_actionable": pgx_actionable, "pgx_compact": pgx_compact,
        "pharmgkb": bool(pharmgkb_html),
        "top_drugs": bool(top_drugs_html), "medications": bool(medications_html), "pgx_sim": bool(pgx_sim_html),
        "prs": bool(prs_html), "expanded_pgs": bool(expanded_pgs_html), "phewas": bool(phewas_html), "mr": bool(mr_html),
        "genetic_age": bool(genetic_age_html), "family_planning": bool(family_planning_html),
        "reproductive": bool(reproductive_html), "separate_arms": bool(separate_arms_html), "wellness": bool(wellness_html),
        "detox": bool(detox_html), "urologic": bool(urologic_html), "metal_oxidative": bool(metal_oxidative_html),
        "immunogenetics": bool(immunogenetics_html), "hla": bool(hla_html), "neurochemistry": bool(neurochemistry_html),
        "addiction_genetics": bool(addiction_genetics_html), "holistic_synthesis": bool(holistic_synthesis_html),
        "environmental_optimization": bool(environmental_optimization_html),
        "life_stage_playbook": bool(life_stage_playbook_html), "categories": bool(nav_links),
        "cross_cat": bool(cross_cat_html), "ancestry": bool(ancestry_html), "deep_ancestry": bool(deep_ancestry_html),
        "ancient_dna": bool(ancient_dna_html), "ancestral_story": bool(ancestral_story_html), "ydna": ydna,
        "mtdna": bool(mt_result), "local_ancestry": bool(local_ancestry_html), "roh": bool(roh_html),
        "blood_type": bool(blood_type_html), "polygenic_traits": bool(polygenic_traits_html),
        "traits": bool(traits_html), "intelligence_markers": bool(intelligence_markers_html), "qc": bool(qc_html),
        "counts": True, "imputation": bool(imputation_html), "references": bool(references_html), "methodology": True,
        "model_audit": model_audit,
    }
    blocks = []
    for n, (anchor, title, _note, groups) in enumerate(_PARTS, 1):
        links = []
        for label, keys in groups:
            kept = _KEPT_NOW.get()
            shown = [k for k in keys if present.get(k) and k in kept]
            if not shown:
                continue
            if label:
                links.append(f'<span class="rc-group">{label}</span>')
            for key in shown:
                if key == "categories":                         # one link per category of the tier-1 results
                    links.append(nav_links.strip())
                    continue
                target, text = _SECTION_LINKS[key]
                # the supplement injection finds the quality-control link by its exact form and adds its own link after it when the report
                # was built without knowing the section would come (wellness/supplements.py, `_QC_NAV`, which follows this label)
                cls = "nl nl-pro" if key == "qc" else "nl"
                links.append(f"<a href='{target}' class='{cls}'>{text}</a>")
        if links:
            blocks.append(f'<div class="rc-part"><a class="rc-part-title" href="#{anchor}">{n} · {title}</a>\n  '
                          + "\n  ".join(links) + "</div>")
    return ('<nav class="toc rc-nav" aria-label="Contents">\n<h2>Contents</h2>\n<div class="toc-links">\n'
            + "\n".join(blocks) + "\n</div>\n</nav>\n")


def _report_sections(
        *, addiction_genetics_html, allergy_html, ancestral_story_html, ancestry_html, ancient_dna_html, read_scans_html,
        apoe_html, bioage_html, blood_type_html, carrier_html, cat_sections_html, clinical_variants_html,
        counseling_html, cross_cat_html,
        deep_ancestry_html, detox_html, economics_html, environmental_optimization_html, exec_html,
        expanded_pgs_html, family_planning_html, gene_detection_html, genetic_age_html, hla_html,
        holistic_synthesis_html, immunogenetics_html, imputation_html, interactions_html, keratoconus_html,
        life_stage_playbook_html, local_ancestry_html, medications_html, metal_oxidative_html, mr_html,
        mtdna_section_html, neurochemistry_html, intelligence_markers_html, novel_variants_html, pgx_html, pgx_sim_html,
        pharmgkb_html,
        phewas_html, polygenic_traits_html, prs_html, qc_html, qualified_economics_html, rec_section,
        references_html, reproductive_html, roh_html, separate_arms_html, tnrc18_html, top_drugs_html, traits_html,
        urologic_detection_html, urologic_html, voi_html, wellness_html, ydna_section_html,
        other_values_before_html="", other_values_after_html="", key_findings_html="", counts_html="", coverage_html="",
        commercial_cost_html="", pgx_actionable_html="", pgx_compact_html="", summary_lead_html="", provenance_html="", program_view_html="",
) -> str:
    """Every report section, part by part (`_PARTS`), each part under a heading of its own; a part with no section is left
    out, except the last, whose heading the methodology and the model-audit appendix always follow (`_methodology`).
    `summary_lead_html` (the decision tiles) opens the summary part, before its first section.

    The economics stay one block, in their own order (decision D-042): "Other modeled values" before the qualified
    economics when no headline qualifies, else after the canonical-economics slot, which stage 23 fills (exactly once)."""
    html_of = {
        "key_findings": key_findings_html, "coverage": coverage_html, "exec": exec_html, "recommendations": rec_section,
        "provenance": provenance_html,
        "other_values": "", "health_economics": "",
        "economics_block": (f"{other_values_before_html}{qualified_economics_html}\n<!--GENOMELENS:CANONICAL-ECON-SLOT-->\n"
                            f"{other_values_after_html}{economics_html}"),
        "voi": voi_html, "commercial_cost": commercial_cost_html, "program_view": program_view_html, "supplements": "", "apoe": apoe_html, "clinical_variants": clinical_variants_html,
        "gene_detection": gene_detection_html, "urologic_detection": urologic_detection_html,
        "novel_variants": novel_variants_html, "read_scans": read_scans_html, "carrier": carrier_html,
        "counseling": counseling_html, "interactions": interactions_html, "keratoconus": keratoconus_html,
        "allergy": allergy_html, "pgx": pgx_html, "pgx_actionable": pgx_actionable_html, "pgx_compact": pgx_compact_html, "pharmgkb": pharmgkb_html,
        "top_drugs": top_drugs_html,
        "medications": medications_html, "pgx_sim": pgx_sim_html, "prs": prs_html, "expanded_pgs": expanded_pgs_html,
        "phewas": phewas_html, "mr": mr_html, "genetic_age": genetic_age_html, "family_planning": family_planning_html,
        "reproductive": reproductive_html, "separate_arms": separate_arms_html, "wellness": wellness_html + bioage_html,
        "detox": detox_html, "urologic": urologic_html, "metal_oxidative": metal_oxidative_html,
        "immunogenetics": immunogenetics_html, "hla": hla_html, "neurochemistry": neurochemistry_html,
        "addiction_genetics": addiction_genetics_html, "holistic_synthesis": holistic_synthesis_html,
        "environmental_optimization": environmental_optimization_html, "life_stage_playbook": life_stage_playbook_html,
        "categories": cat_sections_html, "cross_cat": cross_cat_html, "ancestry": ancestry_html,
        "deep_ancestry": deep_ancestry_html, "ancient_dna": ancient_dna_html, "ancestral_story": ancestral_story_html,
        "ydna": ydna_section_html, "mtdna": mtdna_section_html, "local_ancestry": local_ancestry_html, "roh": roh_html,
        "blood_type": blood_type_html, "polygenic_traits": polygenic_traits_html + tnrc18_html, "traits": traits_html,
        "intelligence_markers": intelligence_markers_html, "qc": qc_html, "counts": counts_html,
        "imputation": imputation_html,
        "references": references_html, "methodology": "", "model_audit": "",
    }
    parts = []
    kept = _KEPT_NOW.get()
    for n, (anchor, title, note, groups) in enumerate(_PARTS, 1):
        body = "\n\n".join(h for _, keys in groups for k in keys if k in kept and (h := html_of[k]).strip())
        if anchor == "part-summary" and body.strip() and summary_lead_html:
            body = summary_lead_html + body
        if body.strip() or anchor == _ALWAYS_KEPT_PART:
            parts.append(f'<div class="part" id="{anchor}">\n<div class="part-head"><span class="part-n">Part {n}</span>'
                         f'<span class="part-title">{title}</span><span class="part-note">{note}</span></div>\n\n'
                         f"{body}\n</div>")
    return "\n\n" + "\n\n".join(parts) + "\n\n"


def _methodology(
        *, model, no_ai, appendix_html="",
) -> str:
    """The methodology section, then the model-audit appendix (`appendix_html`), the last section inside the page body."""
    return f"""<section class="meth-section" id="methodology">
<h2>Methodology</h2>
<p><strong>Tier 1 &mdash; Deterministic SNP Lookup:</strong> Your raw DNA file
was parsed using the <code>snps</code> Python library, which auto-detects
formats from 23andMe, AncestryDNA, TellmeGen, MyHeritage, and others. Each
SNP in your file was matched against a curated database of clinically and
scientifically studied variants, with risk allele counts and significance
levels based on published research.</p>
<p><strong>Tier 2 &mdash; Local AI Interpretation:</strong>
{"Results were sent in category batches to the <strong>" + model + "</strong> model "
+ _local_inference_sentence(model) +
"The AI provides educational interpretation of variant interactions, prioritization, "
"and recommendations &mdash; not diagnosis." if not no_ai else
"Tier 2 AI analysis was skipped (<code>--no-ai</code> flag). "
"Run without <code>--no-ai</code> with Ollama running (<code>ollama serve</code>) "
"to get AI interpretation."}</p>
<p><strong>APOE Determination:</strong> APOE genotype is derived by combining
rs429358 (C allele = E4-defining) and rs7412 (T allele = E2-defining), covering
all common haplotypes (E2/E2 through E4/E4).</p>
<p><strong>Y-DNA Haplogroup:</strong> Y-chromosome SNPs are filtered from the
parsed data and matched against a decision tree of haplogroup-defining markers
focused on Macro-haplogroup K and all downstream subclades (K1, K2a, K2b &rarr;
N, O, Q, P &rarr; R, R1, R1a, R1b and its European branches: U106, P312, L21,
DF27, U152). Markers are looked up by rsID first and by GRCh37 chromosome Y
position as fallback. When a defining SNP is absent from the chip, the tree
continues into children and marks the gap node as &ldquo;inferred.&rdquo; Consumer
chip Y-coverage varies significantly by provider and array version; many
deep haplogroup markers require FTDNA Big Y-700 or equivalent long-read
sequencing for resolution.</p>
<p>{_privacy_statement()}</p>
<p><strong>Polygenic Risk Scores:</strong> Each panel is a curated-variant
weighted log-OR sum normalized to an expected Hardy-Weinberg distribution
(European reference allele frequencies), translated into a Z-score and
percentile. Variants are drawn from CARDIoGRAMplusC4D, DIAGRAM, IGAP,
BCAC, PRACTICAL, AFGen, GIANT and related GWAS consortia. These are
<em>curated</em>, not full clinical PGS; effect magnitudes likely
under-estimate full polygenic burden.</p>
<p><strong>Pharmacogenomic Phenotyping:</strong> CPIC activity-score model.
Per-gene, each contributing variant's function impact is summed
(LOF = −1.0, reduced = −0.5, increased = +0.5) from baseline 2.0 to yield
an activity score, classified into Poor / Intermediate / Normal / Rapid /
Ultrarapid metabolizer phenotypes. Drug recommendations follow published
CPIC guidelines. CYP2D6 ultrarapid metabolizer status requires CNV
detection that SNP arrays cannot perform. HLA-B*57:01 calls from proxy
SNPs MUST be confirmed by direct HLA typing before any clinical use.</p>
<p><strong>Compound Heterozygosity / Variant Interactions:</strong>
Rule-based detection of clinically meaningful multi-variant patterns —
MTHFR C677T+A1298C compound, HFE C282Y/H63D, F5 Leiden + Prothrombin,
multi-locus thrombophilia, multi-9p21 + Lp(a), Crohn's polygenic
patterns, ALDH2 + ADH1B, and other compound effects.</p>
<p><strong>Carrier Status:</strong> Carrier and affected
status for selected recessive/dominant pathogenic variants. Not equivalent
to clinical carrier-screening panels (which use sequencing to cover ~250+
recessive conditions).</p>
<p><strong>Trait Predictions:</strong> Concrete genotype-based phenotype
calls for lactose persistence, alcohol flush, caffeine metabolism, bitter
taste, earwax type, eye/hair color, chronotype, short-sleeper allele,
muscle fiber composition, vitamin D synthesis efficiency, caffeine-anxiety
susceptibility, and nicotine-dependence susceptibility.</p>
<p><strong>Privacy:</strong> All analysis runs entirely on your local
machine. No genetic data is transmitted to any external service. The only
network call (if Tier 2 AI is enabled) is to <code>localhost:11434</code>
(Ollama).</p>
<p><strong>Limitations:</strong> Findings depend on chip coverage — see the
Quality Control section for callability per clinical domain. Many genetic
influences require deeper testing: rare pathogenic variants (clinical
sequencing); CYP2D6 CNVs (specialized PGx assays); full mitochondrial
sequencing (FTDNA mtFull); deep Y-DNA subclades (FTDNA Big Y-700);
clinical-grade PGS (large biobank-derived scores); imprinting, epigenetics,
and gene-environment interactions. Significance ratings reflect current
evidence, which continues to evolve.</p>
</section>
{appendix_html}

"""


#: F2 (d), decided on the project's delegation 2026-11-27: a screen-only enhancement that marks the contents link of the section on screen
#: (`aria-current="location"`, drawn by `report_layout_css.py`). Inline, no network, and it changes no text: it only sets and removes that
#: one attribute, so the page reads the same with scripts off, and print hides the contents column it marks.
WHERE_YOU_ARE_JS = """<script>
(function () {
  if (!("IntersectionObserver" in window)) return;
  var links = {}, current = null;
  document.querySelectorAll('.rc-nav a[href^="#"]').forEach(function (a) {
    var id = a.getAttribute("href").slice(1);
    if (id && document.getElementById(id) && !links[id]) links[id] = a;
  });
  function mark(id) {
    var a = links[id];
    if (!a || a === current) return;
    if (current) current.removeAttribute("aria-current");
    a.setAttribute("aria-current", "location");
    current = a;
  }
  var seen = new IntersectionObserver(function (entries) {
    entries.forEach(function (e) { if (e.isIntersecting) mark(e.target.id); });
  }, {rootMargin: "-70px 0px -70% 0px"});
  Object.keys(links).forEach(function (id) { seen.observe(document.getElementById(id)); });
})();
</script>"""


def _page_footer() -> str:
    """The footer, the screen-only contents marker (`WHERE_YOU_ARE_JS`) and the end of the document."""
    return f"""<footer class="ftr">
DNA Analysis Report &nbsp;&middot;&nbsp; Generated locally &amp; privately &nbsp;&middot;&nbsp;
Educational use only &mdash; not medical advice
<div class="ftr-cite">
  <strong>Suggested citation:</strong> Aque, C.&nbsp;R. ({datetime.datetime.now():%Y}).
  <em>GenomeLens DNA Analysis Tool</em> (Version {CITATION_VERSION}) [Computer software].
</div>
<div class="ftr-copy">Copyright &copy; {datetime.datetime.now():%Y} Conall&nbsp;R.&nbsp;Aque. All rights reserved except as expressly granted.</div>
</footer>
{WHERE_YOU_ARE_JS}
</body>
</html>"""


def _key_findings(ctx: ReportContext) -> str:
    """A short list at the top of what the report says in full further down: the high-significance
    variant findings and the actionable drug-gene findings, each pointing to its section. It repeats
    findings only; it adds no figure and no reading of its own."""
    high = ctx.high_risk_list if "high_risk_list" in ctx else []
    pgx = (ctx.pgx_result if "pgx_result" in ctx else None) or {}
    rows = []
    if high:
        names = ", ".join(f"{_esc(r.get('gene', ''))} ({_esc(r.get('variant_name', ''))})" for r in high[:6])
        more = f" and {len(high) - 6} more" if len(high) > 6 else ""
        rows.append(f'<li><strong>{len(high)} high-significance variant finding{"s" if len(high) != 1 else ""}:</strong> '
                    f'{names}{more}. <a href="#recommendations">Full list</a></li>')
    by_gene: dict = {}
    for a in pgx.get("actionable_findings") or []:
        by_gene.setdefault((a.get("gene", ""), a.get("phenotype", "")), []).append(a.get("drug", ""))
    if by_gene:
        bits = "; ".join(f"{_esc(g)} {_esc(ph)}: {_esc(', '.join(sorted(set(d))))}" for (g, ph), d in by_gene.items())
        # the link follows the report mode: the full section, the summary's block of its lead, or none where the mode holds neither
        _target = ("pharmacogenomics" if ("pgx_html" in ctx and ctx.pgx_html) or ("pgx_compact_html" in ctx and ctx.pgx_compact_html) else
                   "pgx-actionable" if "pgx_actionable_html" in ctx and ctx.pgx_actionable_html else "")
        rows.append(f'<li><strong>Drug-gene findings with a guideline recommendation:</strong> {bits}.'
                    + (f' <a href="#{_target}">Pharmacogenomics, with its caveats</a>' if _target else "") + '</li>')
    if (cv_line := _clinvar_key_line(ctx)):
        rows.append(cv_line)
    links = [(a, t) for a, t, key in (("counseling-triggers", "Consultation triggers", "counseling_html"),
                                      ("carrier-status", "Carrier status", "carrier_html"),
                                      ("recommendations", "Actionable recommendations summary", None))
             if key is None or (key in ctx and getattr(ctx, key))]
    if not rows:
        rows.append("<li>No high-significance variant finding and no drug-gene finding with a guideline "
                    "recommendation on this genome.</li>")
    return ('<section class="kf-section" id="key-findings"><h2>Key findings at a glance</h2>'
            '<p class="kf-intro">What the sections below report in full. Nothing here is new: each line points to its '
            'section, where the confidence and caveats are stated.</p>'
            f'<ul class="kf-list">{"".join(rows)}</ul>'
            '<div class="kf-links">' + " &middot; ".join(f'<a href="#{a}">{t}</a>' for a, t in links) + '</div>'
            + _companion_links(ctx) + '</section>\n')


#: The ClinVar buckets a reader should see first, in order, with the words for each (`risk.clinical_variants`)
_CLINVAR_KEY = (("actionable", "actionable"), ("affected", "consistent with being affected"),
                ("possible_compound_het", "possible compound heterozygote"), ("dominant_risk", "single-copy risk"),
                ("xlinked", "X-linked"), ("carrier", "carrier"), ("uncertain_inheritance", "inheritance not determined"))


def _clinvar_key_line(ctx: ReportContext) -> str:
    """The ClinVar-classified findings, in every edition (HV-07): they reached only the professional and comprehensive reports' own section.
    Counted apart from the curated variants above, each named with its zygosity and review stars; not a diagnosis."""
    cv = (ctx.clinical_variants_result if "clinical_variants_result" in ctx else None) or {}
    buckets = cv.get("buckets") or {}
    parts, n = [], 0
    for key, words in _CLINVAR_KEY:
        items = buckets.get(key) or []
        if not items:
            continue
        n += len(items)
        names = ", ".join(f"{_esc(f.get('gene', ''))} ({_esc(f.get('zygosity', '?'))}, {int(f.get('stars') or 0)}&#9733;)" for f in items)
        parts.append(f"{words}: {names}")
    if not n:
        return ""
    link = ' <a href="#clinical-variants">ClinVar findings, in full</a>' if ("clinical_variants_html" in ctx and ctx.clinical_variants_html) else ""
    from core import provenance_labels as _pl
    from report.components.provenance_label import label_html
    return (f'<li><strong>{n} ClinVar-classified finding{"s" if n != 1 else ""}</strong> (pathogenic or likely pathogenic in ClinVar, counted '
            f'apart from the curated variants above): {"; ".join(parts)}. ClinVar review stars, not a diagnosis; confirm in an accredited '
            f'lab. {label_html(_pl.PUBLISHED, "ClinVar classification and review status, as ClinVar records them")}{link}</li>')


#: The pages beside the report that a reader should find from its first screen (F2, the coordinator's instruction on the project's delegation,
#: 2026-11-27): (module that writes it, whether the run must hold pharmacogenomic results for it to be written, what it is). The documents
#: stage writes them AFTER this page (`pipeline/stages/documents.py`), so the report links one only when the program has its writer and the
#: run meets the writer's condition; a page the program cannot write is never linked.
_COMPANION_PAGES = (("report.validation_page", False, "how well each part of the program works"),
                    ("report.clinician_packet", True, "a printable hand-off for a clinician or a pharmacist"))


def _companion_links(ctx: ReportContext) -> str:
    """One line under the key findings naming the companion pages this run writes. The link text is the file's name, so a printed copy says
    which file to open."""
    import importlib
    has_pgx = bool(ctx.pgx_result if "pgx_result" in ctx else None)
    bits = []
    for module, needs_pgx, what in _COMPANION_PAGES:
        if needs_pgx and not has_pgx:
            continue
        try:
            name = importlib.import_module(module).PAGE_NAME
        except (ImportError, AttributeError):
            continue
        bits.append(f'<a href="{_esc(name)}">{_esc(name)}</a>, {what}')
    return f'<p class="kf-also">Also in this run: {"; ".join(bits)}.</p>' if bits else ""


def _render_document(ctx: ReportContext) -> str:
    """The whole HTML document: each part of the page, in order (the values are evaluated in the
    order of the single template this replaced). A report mode other than the comprehensive one writes the same sections
    from `_mode_view`, which holds only the sections the mode keeps."""
    mode = ctx.report_mode if "report_mode" in ctx else DEFAULT_REPORT_MODE
    ctx = _mode_view(ctx)
    token = _KEPT_NOW.set(report_mode_sections(mode))
    try:
        return _document_of(ctx, mode)
    finally:
        _KEPT_NOW.reset(token)


def _document_of(ctx: ReportContext, mode: str) -> str:
    coverage_html = _coverage(ctx) if mode_holds(mode, "coverage") else ""
    provenance_html = _provenance(ctx) if mode_holds(mode, "provenance") else ""
    commercial_cost_html = _commercial_cost(ctx) if mode_holds(mode, "commercial_cost") else ""
    program_view_html = _program_view() if mode_holds(mode, "program_view") else ""
    pgx_actionable_html = _pgx_actionable(ctx) if mode_holds(mode, "pgx_actionable") else ""
    pgx_compact_html = _pgx_compact(ctx) if mode_holds(mode, "pgx_compact") else ""
    if pgx_actionable_html:
        ctx.pgx_actionable_html = pgx_actionable_html      # `ctx` is `_mode_view`'s copy here: the key findings and the tiles link to it
    if pgx_compact_html:
        ctx.pgx_compact_html = pgx_compact_html
    return (_document_head(report_date=ctx.report_date)
            + _page_header(ai_tier_note=ctx.ai_tier_note, dna_filename=ctx.dna_filename, qc_chip=ctx.qc_chip,
                report_date=ctx.report_date, report_mode=mode)
            + _table_of_contents(addiction_genetics_html=ctx.addiction_genetics_html, allergy_html=ctx.allergy_html,
                ancestral_story_html=ctx.ancestral_story_html, ancestry_html=ctx.ancestry_html,
                ancient_dna_html=ctx.ancient_dna_html, read_scans_html=ctx.read_scans_html,
                blood_type_html=ctx.blood_type_html, carrier_html=ctx.carrier_html,
                clinical_variants_html=ctx.clinical_variants_html, counseling_html=ctx.counseling_html,
                cross_cat_html=ctx.cross_cat_html, deep_ancestry_html=ctx.deep_ancestry_html,
                detox_html=ctx.detox_html, economics_html=ctx.economics_html,
                environmental_optimization_html=ctx.environmental_optimization_html, exec_summary=ctx.exec_summary,
                expanded_pgs_html=ctx.expanded_pgs_html, family_planning_html=ctx.family_planning_html,
                gene_detection_html=ctx.gene_detection_html, genetic_age_html=ctx.genetic_age_html,
                hla_html=ctx.hla_html, holistic_synthesis_html=ctx.holistic_synthesis_html,
                immunogenetics_html=ctx.immunogenetics_html, imputation_html=ctx.imputation_html,
                intelligence_markers_html=ctx.intelligence_markers_html,
                interactions_html=ctx.interactions_html, keratoconus_html=ctx.keratoconus_html,
                life_stage_playbook_html=ctx.life_stage_playbook_html, local_ancestry_html=ctx.local_ancestry_html,
                medications_html=ctx.medications_html, metal_oxidative_html=ctx.metal_oxidative_html,
                mr_html=ctx.mr_html, mt_result=ctx.mt_result, nav_links=ctx.nav_links,
                neurochemistry_html=ctx.neurochemistry_html, no_ai=ctx.no_ai,
                novel_variants_html=ctx.novel_variants_html, pgx_html=ctx.pgx_html, pgx_sim_html=ctx.pgx_sim_html,
                pharmgkb_html=ctx.pharmgkb_html, phewas_html=ctx.phewas_html,
                polygenic_traits_html=ctx.polygenic_traits_html, prs_html=ctx.prs_html, qc_html=ctx.qc_html,
                references_html=ctx.references_html, reproductive_html=ctx.reproductive_html, roh_html=ctx.roh_html,
                separate_arms_html=ctx.separate_arms_html, top_drugs_html=ctx.top_drugs_html,
                traits_html=ctx.traits_html, urologic_detection_html=ctx.urologic_detection_html,
                urologic_html=ctx.urologic_html, voi_html=ctx.voi_html, wellness_html=ctx.wellness_html,
                other_values=bool(ctx.other_values_before_html or ctx.other_values_after_html),
                model_audit=bool(ctx.model_audit_html),
                supplements=bool(ctx.supplements_in_report) and mode_holds(mode, "supplements"),
                ydna=bool(ctx.ydna_section_html), coverage=bool(coverage_html),
                commercial_cost=bool(commercial_cost_html), pgx_actionable=bool(pgx_actionable_html),
                pgx_compact=bool(pgx_compact_html), provenance=bool(provenance_html), program_view=bool(program_view_html))
            + _report_sections(summary_lead_html=_decision_tiles(ctx), key_findings_html=_key_findings(ctx), coverage_html=coverage_html,
                provenance_html=provenance_html,
                commercial_cost_html=commercial_cost_html, pgx_actionable_html=pgx_actionable_html, pgx_compact_html=pgx_compact_html,
                program_view_html=program_view_html,
                counts_html=_file_counts(high_count=ctx.high_count, risk_variants=ctx.risk_variants,
                                         sorted_cats=ctx.sorted_cats, total_matched=ctx.total_matched,
                                         unresolved_dosage=ctx.unresolved_dosage,
                                         estimated_dosage=ctx.estimated_dosage if "estimated_dosage" in ctx else 0,
                                         not_interpreted_dosage=ctx.not_interpreted_dosage if "not_interpreted_dosage" in ctx else 0),
                addiction_genetics_html=ctx.addiction_genetics_html, allergy_html=ctx.allergy_html,
                ancestral_story_html=ctx.ancestral_story_html, ancestry_html=ctx.ancestry_html,
                ancient_dna_html=ctx.ancient_dna_html, read_scans_html=ctx.read_scans_html,
                apoe_html=ctx.apoe_html, bioage_html=ctx.bioage_html, blood_type_html=ctx.blood_type_html,
                carrier_html=ctx.carrier_html, cat_sections_html=ctx.cat_sections_html,
                clinical_variants_html=ctx.clinical_variants_html, counseling_html=ctx.counseling_html,
                cross_cat_html=ctx.cross_cat_html, deep_ancestry_html=ctx.deep_ancestry_html,
                detox_html=ctx.detox_html, economics_html=ctx.economics_html,
                environmental_optimization_html=ctx.environmental_optimization_html, exec_html=ctx.exec_html,
                expanded_pgs_html=ctx.expanded_pgs_html, family_planning_html=ctx.family_planning_html,
                gene_detection_html=ctx.gene_detection_html, genetic_age_html=ctx.genetic_age_html,
                hla_html=ctx.hla_html, holistic_synthesis_html=ctx.holistic_synthesis_html,
                immunogenetics_html=ctx.immunogenetics_html, imputation_html=ctx.imputation_html,
                intelligence_markers_html=ctx.intelligence_markers_html,
                interactions_html=ctx.interactions_html, keratoconus_html=ctx.keratoconus_html,
                life_stage_playbook_html=ctx.life_stage_playbook_html, local_ancestry_html=ctx.local_ancestry_html,
                medications_html=ctx.medications_html, metal_oxidative_html=ctx.metal_oxidative_html,
                mr_html=ctx.mr_html, mtdna_section_html=ctx.mtdna_section_html,
                neurochemistry_html=ctx.neurochemistry_html, novel_variants_html=ctx.novel_variants_html,
                pgx_html=ctx.pgx_html, pgx_sim_html=ctx.pgx_sim_html, pharmgkb_html=ctx.pharmgkb_html,
                phewas_html=ctx.phewas_html, polygenic_traits_html=ctx.polygenic_traits_html, prs_html=ctx.prs_html,
                qc_html=ctx.qc_html, qualified_economics_html=ctx.qualified_economics_html,
                rec_section=ctx.rec_section, references_html=ctx.references_html,
                reproductive_html=ctx.reproductive_html, roh_html=ctx.roh_html,
                separate_arms_html=ctx.separate_arms_html, tnrc18_html=ctx.tnrc18_html,
                top_drugs_html=ctx.top_drugs_html, traits_html=ctx.traits_html,
                urologic_detection_html=ctx.urologic_detection_html, urologic_html=ctx.urologic_html,
                voi_html=ctx.voi_html, wellness_html=ctx.wellness_html, ydna_section_html=ctx.ydna_section_html,
                other_values_before_html=ctx.other_values_before_html,
                other_values_after_html=ctx.other_values_after_html)
            + (_methodology(model=ctx.model, no_ai=ctx.no_ai, appendix_html=ctx.model_audit_html)
               if mode_holds(mode, "methodology") else "")
            + "</main>\n\n"            # the landmark `_page_header` opens, closed here for every mode (the summary holds no methodology, which used to close it)
            + _page_footer())


# Development tags ("PRO", "V5", "V6.12") that section headings carried as badges. They name the build
# a section was added in, which tells a reader nothing; badges with words ("primary", "research use
# only") stay.
_INTERNAL_BADGE = re.compile(r'\s*<span class="pro-pill">\s*(?:PRO|V\d+(?:\.\d+)*)\s*</span>')


def build_html_report(
    tier1_results: Sequence[Mapping[str, Any]],
    apoe_genotype: str | None,
    ai_results: dict[str, str],
    exec_summary: str | None,
    dna_filepath: str,
    no_ai: bool,
    model: str,
    y_result: Mapping[str, Any] | None = None,
    mt_result: Mapping[str, Any] | None = None,
    cross_cat_synthesis: str | None = None,
    qc_result: Mapping[str, Any] | None = None,
    prs_result: Mapping[str, Any] | None = None,
    pgx_result: Mapping[str, Any] | None = None,
    pharmcat_result: Mapping[str, Any] | None = None,
    interactions_result: Mapping[str, Any] | None = None,
    carrier_result: Mapping[str, Any] | None = None,
    traits_result: dict | None = None,
    counseling_result: dict | None = None,
    references_used: list[dict] | None = None,
    imputation_info: dict | None = None,
    expanded_pgs_result: dict | None = None,
    ancestry_result: Mapping[str, Any] | None = None,
    medications_result: dict | None = None,
    wellness_result: dict | None = None,
    hla_result: Mapping[str, Any] | None = None,
    roh_result: dict | None = None,
    bloodwork_result: Mapping[str, Any] | None = None,
    local_ancestry_result: dict | None = None,
    phewas_result: Mapping[str, Any] | None = None,
    mr_result: dict | None = None,
    genetic_age_result: dict | None = None,
    pgx_sim_result: dict | None = None,
    reproductive_result: dict | None = None,
    economics_result: Mapping[str, Any] | None = None,
    reproductive_econ: dict | None = None,
    reproductive_risk_costs: dict | None = None,
    substitution_econ: dict | None = None,
    personal_econ: Mapping[str, Any] | None = None,
    pharmgkb_result: dict | None = None,
    top_drugs_result: dict | None = None,
    metal_oxidative_result: dict | None = None,
    detox_result: dict | None = None,
    urologic_result: dict | None = None,
    deep_ancestry_result: dict | None = None,
    ancient_dna_result: dict | None = None,
    read_findings_result: dict | None = None,
    read_scan_values: dict | None = None,
    blood_type_result: dict | None = None,
    immunogenetics_result: Mapping[str, Any] | None = None,
    ancestral_story_result: dict | None = None,
    neurochemistry_result: Mapping[str, Any] | None = None,
    holistic_synthesis_result: dict | None = None,
    addiction_genetics_result: dict | None = None,
    family_planning_result: Mapping[str, Any] | None = None,
    polygenic_traits_result: dict | None = None,
    tnrc18_result: dict | None = None,
    intelligence_markers_result: dict | None = None,
    environmental_optimization_result: dict | None = None,
    life_stage_playbook_result: dict | None = None,
    clinical_variants_result: Mapping[str, Any] | None = None,
    keratoconus_assessment: dict | None = None,
    allergy_result: dict | None = None,
    gene_detection_result: dict | None = None,
    novel_variants_result: dict | None = None,
    voi_result: Mapping[str, Any] | None = None,
    module_ai: dict | None = None,
    research_econ_result: Mapping[str, Any] | None = None,
    supplements_in_report: bool = False,
    report_mode: str = DEFAULT_REPORT_MODE,
    genome_build: str = "",
) -> str:
    """Assemble the main HTML report from the results of every module; return the document.

    `supplements_in_report` says the supplement section will be written into the page afterward
    (`wellness/supplements.py::inject_report_section`, stage 22), so the contents list it in its part.

    `genome_build` is the build the intake stage detected for the input (`detected_build`), printed in "What this report read".

    `report_mode` ("summary", "professional" or "comprehensive", the default) says how much of the report to write: the
    sections of `REPORT_MODES[report_mode]`, each exactly as the comprehensive report has it (`report_mode_sections`).

    The work is the ordered list of steps in `_BUILD_STEPS`, then `_render_document`. Each step prepares
    part of the page; its docstring lists what it reads from earlier steps and what it saves for later
    ones. Values travel between steps in a `ReportContext`, which starts with this function's arguments.
    """
    report_mode_sections(report_mode)                      # an unknown mode fails here, before any step runs
    ctx = ReportContext(locals())
    from report.calculated_total import report_lookup
    # the ROH-adjusted family-planning value (owner 12-13) and the CIViC drug-response expected values are terms of the calculated total on every page of this report: the same entry the economics payload sums
    _roh_fp = [e for e in (read_scan_values or {}).get("entries") or () if e.get("model_key") in ("roh_family_planning", "civic_drug_action")]
    with report_lookup(economics_result, voi_result, _roh_fp):      # one set of calculated values for every page of this report
        for step in _BUILD_STEPS:
            step(ctx)
        return _INTERNAL_BADGE.sub("", _render_document(ctx))
