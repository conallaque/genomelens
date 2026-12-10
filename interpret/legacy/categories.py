# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The legacy per-category AI interpretation (tier 2), cross-category synthesis and failed-category retries.

Layer: L3 presentation. Moved verbatim from `analyze.py` (restructure Phase 6).
"""
import datetime
import json
import time
from collections import defaultdict
from pathlib import Path
from core.artifact_emission import ArtifactKind, emit_json, emit_text
from core.categories import build_category_map
from core.console import log
from core.ollama import OLLAMA_MODEL, call_ollama
from core.paths import SCRIPT_DIR, failed_categories_path
from core.tier1 import APOE_INFO


# Category-specific extra questions appended to the base AI prompt.
# Each value is a string that will be injected before the standard 6 questions.
CATEGORY_PROMPTS: dict[str, str] = {
    "Testosterone & Hormones": (
        "Focus your interpretation on:\n"
        "  • What this genotype profile implies for *natural* testosterone levels, "
        "androgen receptor sensitivity, and bioavailable (free) testosterone.\n"
        "  • DHT conversion (5-alpha reductase activity) — implications for hair "
        "loss, prostate, muscle/strength response.\n"
        "  • Aromatase activity and T:E2 ratio — implications for estrogen balance, "
        "gynecomastia susceptibility, mood/libido/bone effects.\n"
        "  • SHBG variants and how to estimate free vs total T from a lab panel.\n"
        "  • Lifestyle/training/dietary levers that meaningfully shift hormone "
        "profile: sleep, resistance training, body composition, zinc, vitamin D, "
        "magnesium, boron, alcohol, healthy fats.\n"
        "  • When the genetic context warrants discussing free T / SHBG / E2 "
        "testing with a physician.\n"
    ),
    "Male Fertility & Sperm": (
        "Focus your interpretation on:\n"
        "  • Sperm quality optimization based on this genetic profile — DNA "
        "fragmentation risk, motility, and concentration vulnerabilities.\n"
        "  • Oxidative stress impact on fertility — which antioxidants and "
        "cofactors matter most given these variants (CoQ10, vitamin E, vitamin C, "
        "NAC, selenium, zinc, glutathione precursors).\n"
        "  • Supplements with the strongest fertility evidence: zinc, CoQ10, "
        "folate (methylfolate if MTHFR), selenium, L-carnitine, omega-3.\n"
        "  • Lifestyle factors: heat exposure (hot tubs, laptops on lap, tight "
        "underwear, sauna), alcohol, smoking, sleep, body composition.\n"
        "  • When a semen analysis + reproductive endocrinology consult is "
        "appropriate given findings.\n"
    ),
    "Stimulant & Medication Response": (
        "Focus your interpretation on:\n"
        "  • Predicted response to lisdexamfetamine (Vyvanse), other amphetamines "
        "(Adderall, Dexedrine), methylphenidate (Ritalin/Concerta), and atomoxetine "
        "(Strattera) given CYP2D6, CYP2B6, CYP3A4, COMT, DRD2/4, DAT1, ADRA2A, "
        "SLC6A2, and ADHD-susceptibility variants present.\n"
        "  • Optimal dosing considerations — fast vs slow metabolism, ultra-rapid "
        "vs poor metabolizer phenotypes where determinable.\n"
        "  • Side-effect susceptibility: anxiety (COMT Met/Met, ADORA2A T/T), "
        "insomnia, appetite suppression, rebound, cardiovascular sensitivity.\n"
        "  • Which medication CLASS the genetics suggest exploring first "
        "(stimulant vs non-stimulant; amphetamine vs methylphenidate vs guanfacine).\n\n"
        "**CRITICAL DISCLAIMER**: This is genetic context for informed conversation "
        "with a psychiatrist. It is NOT medical advice and NOT prescriptive. "
        "ADHD diagnosis is clinical (DSM-5). Medication decisions — including which "
        "drug to try, at what dose, and how to titrate — must involve a licensed "
        "psychiatrist or qualified prescriber. Genetic factors are ONE input among "
        "many; clinical response and structured outcome monitoring (rating scales, "
        "follow-ups) remain primary.\n"
    ),
    "Heavy Metal & Environmental Toxin Response": (
        "Focus your interpretation on:\n"
        "  • Individual vulnerability to specific exposures: lead, mercury "
        "(methylmercury from fish, dental amalgam), arsenic (inorganic in "
        "rice/well water), cadmium (smoke, some grain), aluminum, and fluoride.\n"
        "  • Which water filtration system would matter most for this genetic "
        "profile (carbon block, reverse osmosis, distillation) and what it "
        "should target.\n"
        "  • Supplements that support detox pathways: N-acetylcysteine, "
        "selenium, zinc, glutathione precursors, sulforaphane, chlorella, "
        "vitamin C, magnesium — match the supplement to the pathway "
        "(GST, MT, GPX, methylation).\n"
        "  • Occupational/environmental considerations: smoking (cadmium, "
        "PAHs), traffic-pollution proximity, char-grilled meat, drinking-water "
        "source, fish consumption (mercury vs omega-3 trade-off).\n"
        "  • When provoked vs unprovoked heavy-metal urine testing is "
        "informative (and the risks of chelation without proper medical "
        "supervision).\n"
    ),
    "Longevity": (
        "Focus your interpretation on:\n"
        "  • What this profile suggests about pathways of healthy aging — "
        "stress resistance, inflammaging, telomere biology, lipid metabolism, "
        "FOXO/IGF-1 signaling.\n"
        "  • Evidence-based longevity levers most relevant to these variants: "
        "exercise (zone 2 + VO2max + resistance), Mediterranean / "
        "minimally-processed diet, time-restricted eating, sleep, social "
        "connection, polyphenols, stress management.\n"
        "  • Cardiovascular and dementia prevention focus areas given the "
        "genetic profile.\n"
        "  • Pitfalls — supplements/interventions with weak evidence vs "
        "strong evidence; avoid over-supplementation.\n"
    ),
    "Ancestry Informative Markers": (
        "Focus your interpretation on:\n"
        "  • What these markers suggest about continental and regional "
        "ancestry — paternal/maternal lineages (Y-DNA, mtDNA) and "
        "autosomal pigmentation/trait markers (SLC24A5, SLC45A2, EDAR, "
        "HERC2, MC1R, etc.).\n"
        "  • Migration history and population-genetic context — admixture "
        "events, founder populations, geographic distribution.\n"
        "  • Practical implications: vitamin D needs (skin pigmentation × "
        "latitude), Duffy-null neutropenia awareness, alcohol metabolism "
        "(ALDH2/ADH1B), lactase persistence.\n"
        "  • Make clear that these are population-average associations — "
        "individual ancestry is complex and not reducible to a few SNPs.\n"
    ),
}


# Categories with more than this many variants are split into sub-batches when
# sent to the local AI, to keep each request small enough to finish within the
# Ollama read-idle window. Empirically tuned for qwen3:14b in reasoning mode
# on consumer hardware — an 8-variant prompt reliably completes in ~2–4 min,
# whereas 15 variants was hitting the wall clock on large panels.
AI_BATCH_MAX = 8
AI_BATCH_MIN = 2   # never split below this


def _split_evenly(items: list[dict], max_size: int) -> list[list[dict]]:
    """Split a list into batches of at most `max_size`, sizes as equal as
    possible (so the last batch isn't a lonely small one)."""
    n = len(items)
    if n <= max_size:
        return [items]
    import math as _m
    n_batches = _m.ceil(n / max_size)
    base, extras = divmod(n, n_batches)
    out: list[list[dict]] = []
    start = 0
    for i in range(n_batches):
        size = base + (1 if i < extras else 0)
        out.append(items[start:start + size])
        start += size
    return out


def _split_into_batches(items: list[dict], target_max: int = AI_BATCH_MAX) -> list[list[dict]]:
    """Back-compat alias for :func:`_split_evenly` (identical behavior)."""
    return _split_evenly(items, target_max)


def _build_category_prompt(
    category: str,
    snps: list[dict],
    batch_idx: int | None = None,
    total_batches: int | None = None,
) -> str:
    """Build the AI prompt for one category (or one sub-batch of a category)."""
    from report.dosage import copy_status_text
    lines = []
    for s in snps:
        # HV-03: `(risk_copies or 0) == 0` told the model "normal genotype" for a row tier 1 could not read and for a strand-estimated row. The shared phrase says
        # "not assessed" or gives the expected count and carrier probability, and calls only an assessed zero normal.
        status = copy_status_text(s)
        xref_tag = ""
        if s.get("is_cross_ref"):
            xref_tag = f" [cross-referenced from {s.get('primary_category', '?')}]"
        lines.append(
            f"• {s['rsid']} | {s['gene']} {s['variant_name']}{xref_tag} | "
            f"Genotype: {s['my_genotype']} | Status: {status} | "
            f"Significance: {s['significance']}\n"
            f"    Notes: {s['summary']}"
        )

    category_focus = CATEGORY_PROMPTS.get(category, "")

    batch_note = ""
    if total_batches and total_batches > 1:
        batch_note = (
            f"NOTE: This is batch {batch_idx} of {total_batches} for this "
            f"category — the variants were split into smaller groups so each "
            f"request fits comfortably within the local model's context. "
            f"Interpret ONLY the variants shown below; other batches cover "
            f"the rest of the category.\n\n"
        )

    return (
        "You are a knowledgeable genetic counselor providing educational "
        "(non-diagnostic) information about DNA variants.\n\n"
        + batch_note
        + f"=== CATEGORY: {category} ===\n"
        "Variants found in this person's DNA:\n\n"
        + "\n".join(lines)
        + "\n\n"
        + (category_focus + "\n" if category_focus else "")
        + "Please provide:\n\n"
        "**1. Combined Interpretation**\n"
        "What do these variants mean together? Note any important "
        "gene-gene or variant-variant interactions within this category.\n\n"
        "**2. Prioritized Actionable Findings**\n"
        "Which findings are most immediately actionable and relevant to "
        "daily life? Rank them by priority.\n\n"
        "**3. Risk Interactions**\n"
        "Do any combinations amplify or reduce each other's risk? "
        "(e.g. two pro-inflammatory variants together vs. one alone)\n\n"
        "**4. Specific Recommendations**\n"
        "Concrete lifestyle, dietary, supplement, or monitoring "
        "recommendations. Be specific (e.g. '1000mg/day of X' rather "
        "than 'supplement with X').\n\n"
        "**5. Evidence Quality**\n"
        "For key findings, note: well-established (replicated in large "
        "trials) vs. emerging evidence vs. preliminary (single studies).\n\n"
        "**6. Discuss With Your Doctor**\n"
        "Specific tests, referrals, or conversations this person should "
        "have with their healthcare provider.\n\n"
        "Be focused and practical. Remind the reader this is educational, "
        "not diagnostic."
    )


def _run_category_ai_with_batching(
    category: str, snps: list[dict], model: str
) -> tuple[str, bool]:
    """Run the per-category AI interpretation, splitting into sub-batches if
    the category has more than AI_BATCH_MAX variants. On a timeout the batch
    is automatically halved and retried (down to AI_BATCH_MIN), so a single
    slow response no longer kills the entire category's output."""

    def _try_one(batch: list[dict], idx: int | None = None,
                 total: int | None = None) -> tuple[str, bool]:
        """Attempt one AI call. On TimeoutError, halve the batch and recurse
        (up to AI_BATCH_MIN). Returns (text, had_failure)."""
        try:
            t0 = time.time()
            text = call_ollama(
                _build_category_prompt(category, batch, idx, total),
                model=model,
            )
            log(f"      ✓ {len(batch)} variants in {time.time()-t0:.0f}s")
            return text, False
        except TimeoutError as te:
            if len(batch) <= AI_BATCH_MIN:
                log(f"    WARNING: {len(batch)}-variant batch timed out even at "
                    f"minimum size — recording for --retry-failed")
                return f"*AI analysis timed out for this batch: {te}*", True
            half = max(AI_BATCH_MIN, len(batch) // 2)
            log(f"    Batch of {len(batch)} timed out; auto-splitting to {half} and retrying")
            sub = _split_evenly(batch, half)
            sub_parts: list[str] = []
            any_fail = False
            for j, sb in enumerate(sub, start=1):
                t, f = _try_one(sb, j, len(sub))
                sub_parts.append(t)
                any_fail |= f
            return "\n\n".join(sub_parts), any_fail
        except Exception as e:
            log(f"    WARNING: AI call failed for {category}: {e}")
            return f"*AI analysis unavailable: {e}*", True

    batches = _split_evenly(snps, AI_BATCH_MAX)
    if len(batches) == 1:
        return _try_one(batches[0])

    sizes = ", ".join(str(len(b)) for b in batches)
    log(f"    Splitting {len(snps)} variants into {len(batches)} sub-batches ({sizes})")
    parts: list[str] = []
    had_failure = False
    offset = 0
    for i, batch in enumerate(batches, start=1):
        first = offset + 1
        last = offset + len(batch)
        log(f"    Batch {i}/{len(batches)} (variants {first}-{last}) ...")
        text, fail = _try_one(batch, i, len(batches))
        parts.append(
            f"**Batch {i} of {len(batches)} (variants {first}–{last})**\n\n{text}"
        )
        had_failure |= fail
        offset += len(batch)
        time.sleep(0.3)

    return "\n\n---\n\n".join(parts), had_failure


def tier2_analysis(
    tier1_results: list[dict], apoe_genotype: str | None, model: str,
    module_context: str = "",
) -> tuple[dict[str, str], str, list[dict]]:
    """Run per-category AI interpretation then an executive summary.

    Returns (ai_results, exec_summary, failed_categories). failed_categories
    is a list of {"category", "snps"} dicts for any categories whose AI
    analysis didn't fully succeed; callers persist this list so the user can
    re-run just those categories via --retry-failed.
    """
    categories = build_category_map(tier1_results)

    ai_results: dict[str, str] = {}
    failed_categories: list[dict] = []

    for category in sorted(categories.keys()):
        snps = categories[category]
        n = len(snps)
        suffix = ", will batch" if n > AI_BATCH_MAX else ""
        log(f"  AI analyzing: {category} ({n} variants{suffix}) ...")

        ai_text, had_failure = _run_category_ai_with_batching(category, snps, model)
        ai_results[category] = ai_text
        if had_failure:
            failed_categories.append({
                "category": category,
                "snps": list(snps),
            })

        time.sleep(0.5)

    # Executive summary
    log("  AI generating executive summary ...")

    high_risk = [
        r for r in tier1_results
        if r["significance"] == "high" and (r["risk_copies"] or 0) > 0
    ]
    moderate_risk = [
        r for r in tier1_results
        if r["significance"] == "moderate" and (r["risk_copies"] or 0) > 0
    ]

    summary_lines = []
    if apoe_genotype:
        apoe_info = APOE_INFO.get(apoe_genotype, {})
        summary_lines.append(
            f"APOE Genotype: {apoe_genotype} "
            f"({apoe_info.get('risk_label', 'see report')})"
        )
    for r in high_risk:
        summary_lines.append(
            f"HIGH SIGNIFICANCE: {r['gene']} {r['variant_name']} — "
            f"{r['risk_copies']} risk allele(s)"
        )
    for r in moderate_risk[:20]:
        summary_lines.append(
            f"MODERATE: {r['gene']} {r['variant_name']} — "
            f"{r['risk_copies']} risk allele(s)"
        )

    module_block = (
        "\n\nBeyond the SNP-level findings above, the report computed these "
        "higher-order analyses. Weave the most important of them into your "
        "summary — do not ignore them:\n\n" + module_context
        if module_context else "")

    exec_prompt = (
        "You are a genetic counselor providing an executive summary of a "
        "comprehensive DNA analysis. Based on ALL the findings below — the "
        "SNP-level findings AND the higher-order module analyses — write a "
        "5–7 paragraph executive summary that reads like one coherent picture "
        "of this whole person, not a list.\n\n"
        "Key SNP-level findings:\n"
        + "\n".join(summary_lines)
        + f"\n\nTotal variants analyzed: {len(tier1_results)}\n"
        f"Categories covered: "
        f"{', '.join(sorted(set(r['category'] for r in tier1_results)))}\n"
        + module_block
        + "\n\nYour summary should:\n"
        "1. Open with the single most important through-line about this person "
        "(use the Genome Leverage framing if present).\n"
        "2. Integrate genetics WITH measured labs where both are present "
        "(e.g. an APOE genotype next to the actual LDL; a PhenoAge result).\n"
        "3. Identify the top 3–5 highest-priority, highest-leverage actions.\n"
        "4. Note cross-domain patterns that only appear when modules combine "
        "(e.g. immunogenetics × inflammation labs; neurochemistry × addiction; "
        "ancestry-adapted diet × metabolic markers).\n"
        "5. Be balanced and grounded — neither alarmist nor dismissive; "
        "distinguish deterministic findings from probabilistic tendencies.\n"
        "6. End with clear next steps: what to prioritize, monitor, or discuss "
        "with a physician.\n\n"
        "Use plain language for a scientifically literate non-specialist. "
        "Educational information only, not a medical diagnosis."
    )

    try:
        # Larger context now that the exec summary reasons over every module.
        exec_summary = call_ollama(exec_prompt, model=model,
                                   num_ctx=16384, num_predict=2048, think=False)
    except Exception as e:
        log(f"  WARNING: Executive summary failed: {e}")
        exec_summary = f"*Executive summary unavailable: {e}*"

    return ai_results, exec_summary, failed_categories


def cross_category_synthesis(
    tier1_results: list[dict], model: str, module_context: str = "",
) -> str:
    """Generate a synthesis of how findings across categories interact.

    This is a separate AI call that focuses on cross-category compounding —
    e.g. methylation + heavy-metal detox, testosterone + fertility, dopamine +
    stimulant response — rather than within-category interpretation.
    """
    log("  AI generating Cross-Category Interactions synthesis ...")

    # Group by category, prioritize risk-carrying variants and any with cross-refs
    by_cat: dict[str, list[dict]] = defaultdict(list)
    cross_ref_pairs: list[tuple[str, str, dict]] = []
    for r in tier1_results:
        if (r["risk_copies"] or 0) > 0 or r.get("cross_references"):
            by_cat[r["category"]].append(r)
        for xref in r.get("cross_references", []) or []:
            cross_ref_pairs.append((r["category"], xref.get("category", "?"), r))

    cat_blocks = []
    for cat in sorted(by_cat.keys()):
        items = by_cat[cat]
        if not items:
            continue
        lines = []
        for s in items[:12]:  # cap per category to keep prompt reasonable
            lines.append(
                f"  • {s['gene']} {s['variant_name']} ({s['rsid']}) — "
                f"{s['risk_copies']} risk allele(s), "
                f"{s['significance']} significance"
            )
        cat_blocks.append(f"**{cat}**\n" + "\n".join(lines))

    xref_lines = []
    for primary, secondary, snp in cross_ref_pairs:
        xref_lines.append(
            f"  • {snp['gene']} {snp['variant_name']} bridges "
            f"{primary} ↔ {secondary}"
        )

    if not cat_blocks and not module_context:
        return "*No risk-carrying or cross-referenced variants were found, so no cross-category synthesis was generated.*"

    module_block = (
        "\n\nHigher-order module analyses (reason across these AND the "
        "categories above — the richest interactions bridge the two):\n\n"
        + module_context if module_context else "")

    prompt = (
        "You are a genetic counselor synthesizing findings ACROSS multiple "
        "domains of a comprehensive DNA report. Per-category interpretations "
        "have already been generated separately. Your job here is different: "
        "identify how findings from DIFFERENT domains COMPOUND or INTERACT.\n\n"
        "Findings by category (risk-carrying or cross-referenced variants only):\n\n"
        + "\n\n".join(cat_blocks)
        + "\n\nVariants that already have explicit cross-category bridges in the "
        "database:\n"
        + ("\n".join(xref_lines) if xref_lines else "  (none)")
        + module_block
        + "\n\n"
        "Please write a Cross-Category Interactions analysis covering 4–7 of the "
        "most clinically meaningful compounding patterns for this person. For "
        "each pattern:\n\n"
        "**Pattern name** (e.g. 'Methylation × Heavy-Metal Detox')\n"
        "- Which variants from which categories combine\n"
        "- What the combined biology means (mechanism in 1–2 sentences)\n"
        "- The PRACTICAL implication — what this person should prioritize that "
        "they would NOT prioritize from a single-category view\n\n"
        "Patterns to consider when present:\n"
        "  • Methylation + Heavy-Metal Detox (folate/B12 cycle drives metal excretion)\n"
        "  • Testosterone + Fertility (hormone milieu shapes spermatogenesis)\n"
        "  • Dopamine + Stimulant Response (same receptors matter for ADHD med choice)\n"
        "  • Inflammation + Cardiovascular (chronic inflammation drives atherosclerosis)\n"
        "  • Inflammation + Fertility (oxidative stress harms sperm)\n"
        "  • Detoxification + Cancer Risk (slow detox amplifies carcinogen damage)\n"
        "  • Estrogen metabolism (CYP1B1, COMT) + Cancer Risk\n"
        "  • APOE/lipids + Cognition + Cardiovascular\n"
        "  • Iron (HFE) + Heavy Metal handling (transport-pathway competition)\n"
        "  • Insulin resistance × Lipids × Inflammation (metabolic syndrome)\n"
        "  • Immunogenetics × measured inflammation labs (e.g. FUT2 non-secretor "
        "microbiome baseline vs actual hs-CRP)\n"
        "  • Neurochemistry × Addiction (dopamine/COMT/reward × alcohol/nicotine tiers)\n"
        "  • Ancestry-adapted diet (LCT / steppe / farmer) × metabolic labs\n"
        "  • Genome Leverage tier × current lab trajectory (how much environment "
        "dominates this person's outcome)\n\n"
        "Only include patterns that are actually relevant to this person's data. "
        "Be specific — name the variants/modules, name the action.\n\n"
        "Reminder: educational, not diagnostic."
    )

    # This is the largest single prompt in the pipeline — a full risk-variant
    # snapshot across every category. Cap prompt size and give it a bigger
    # context window than per-category calls (which use the default 4096).
    if len(prompt) > 48_000:
        prompt = prompt[:48_000] + "\n\n[...truncated to fit context]"
    try:
        return call_ollama(prompt, model=model,
                           num_ctx=16384, num_predict=2560, think=False)
    except Exception as e:
        log(f"  WARNING: Cross-category synthesis failed: {e}")
        return f"*Cross-category synthesis unavailable: {e}*"


FAILED_CATEGORIES_PATH = failed_categories_path()   # under GENOMELENS_HOME (core/paths.py), this checkout unless set


def write_failed_categories(
    failed: list[dict],
    model: str,
    report_path: Path,
    dna_file: str | None = None,
) -> None:
    """Persist the list of categories whose AI analysis didn't fully succeed
    so the user can re-run just those via --retry-failed. Always overwrites
    the file, so a clean run after a partial one produces an empty failed
    list rather than stale entries.
    """
    payload = {
        "timestamp": datetime.datetime.now().isoformat(),
        "model": model,
        "report_path": str(report_path),
        "dna_file": dna_file,
        "failed": failed,
    }
    emit_json(FAILED_CATEGORIES_PATH, payload, indent=2, default=str,
              writer_id="analyze.failed_categories",
              artifact_kind=ArtifactKind.RUN_DIAGNOSTIC)
    if failed:
        names = ", ".join(e["category"] for e in failed)
        log(f"  Logged {len(failed)} failed categor"
            f"{'y' if len(failed) == 1 else 'ies'} -> "
            f"{FAILED_CATEGORIES_PATH.name} ({names})")
        log("  Re-run with: python analyze.py --retry-failed")


def retry_failed_categories(model: str, override_report: Path | None = None) -> int:
    """Read failed_categories.json, re-run AI for each entry, and patch the
    new interpretations into the existing report.html. Returns a process
    exit code (0 success, non-zero if something prevented the retry).
    """
    if not FAILED_CATEGORIES_PATH.exists():
        log(f"  --retry-failed: no {FAILED_CATEGORIES_PATH.name} found in "
            f"{SCRIPT_DIR}. Nothing to retry.")
        return 1

    try:
        payload = json.loads(FAILED_CATEGORIES_PATH.read_text(encoding="utf-8"))
    except json.JSONDecodeError as e:
        log(f"  --retry-failed: failed_categories.json is malformed: {e}")
        return 1

    failed = payload.get("failed", []) or []
    if not failed:
        log("  --retry-failed: no failed categories recorded. Nothing to do.")
        return 0

    report_path = override_report or Path(payload.get("report_path") or (SCRIPT_DIR / "report.html"))
    if not report_path.exists():
        log(f"  --retry-failed: report not found at {report_path}. Aborting.")
        return 1

    html = report_path.read_text(encoding="utf-8")
    retry_model = model or payload.get("model") or OLLAMA_MODEL

    log("=" * 60)
    log(f"Retrying AI for {len(failed)} failed categor"
        f"{'y' if len(failed) == 1 else 'ies'} (model: {retry_model})")
    log(f"  Patching: {report_path}")
    log("=" * 60)

    # These renderer helpers are re-exported via this module's __getattr__ shim
    # for external callers, but bare-name lookups inside this function do not
    # trigger module __getattr__ — import them explicitly to avoid NameError.
    from report.renderers import _cat_id, _patch_ai_section_in_html, md_to_html

    still_failed: list[dict] = []
    patched = 0
    for entry in failed:
        category = entry.get("category")
        snps = entry.get("snps") or []
        if not category or not snps:
            log(f"  WARNING: skipping malformed entry: {entry!r}")
            still_failed.append(entry)
            continue

        n = len(snps)
        suffix = ", will batch" if n > AI_BATCH_MAX else ""
        log(f"  AI re-analyzing: {category} ({n} variants{suffix}) ...")

        ai_text, had_failure = _run_category_ai_with_batching(category, snps, retry_model)
        if had_failure:
            still_failed.append({"category": category, "snps": snps})

        cat_id = _cat_id(category)
        html, ok = _patch_ai_section_in_html(html, cat_id, md_to_html(ai_text))
        if ok:
            patched += 1
            log(f"    Patched '{category}' into {report_path.name}")
        else:
            log(f"    WARNING: could not locate <details id=\"{cat_id}\"> "
                f"in {report_path.name}; AI text not patched")

        time.sleep(0.5)

    emit_text(report_path, html,
              writer_id="analyze.retry_patched_report",
              artifact_kind=ArtifactKind.HTML_REPORT)

    payload["failed"] = still_failed
    payload["timestamp"] = datetime.datetime.now().isoformat()
    payload["last_action"] = "retry"
    payload["model"] = retry_model
    emit_json(FAILED_CATEGORIES_PATH, payload, indent=2, default=str,
              writer_id="analyze.failed_categories_after_retry",
              artifact_kind=ArtifactKind.RUN_DIAGNOSTIC)

    log("=" * 60)
    log(f"Retry complete. Patched {patched}/{len(failed)} categories in {report_path}.")
    if still_failed:
        names = ", ".join(e["category"] for e in still_failed)
        log(f"Still failing: {len(still_failed)} ({names}). "
            f"Re-run --retry-failed to try again.")
    else:
        log("All previously failed categories now succeeded.")
    log("=" * 60)
    return 0
