# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The legacy per-module AI interpretation: one grounded note under each module's heading.

Layer: L3 presentation. Moved verbatim from `analyze.py` (restructure Phase 6).
"""
import logging
from typing import TYPE_CHECKING

from core.ollama import AI_NUM_CTX, call_ollama

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any

logger = logging.getLogger(__name__)


def _build_module_context(
    bloodwork_result: "Mapping[str, Any] | None" = None,
    immunogenetics_result: "Mapping[str, Any] | None" = None,
    neurochemistry_result: "Mapping[str, Any] | None" = None,
    addiction_genetics_result: dict | None = None,
    deep_ancestry_result: dict | None = None,
    blood_type_result: dict | None = None,
    family_planning_result: "Mapping[str, Any] | None" = None,
    polygenic_traits_result: dict | None = None,
    environmental_optimization_result: dict | None = None,
    holistic_synthesis_result: dict | None = None,
    detox_result: dict | None = None,
    ancestry_result: "Mapping[str, Any] | None" = None,
    clinical_variants_result: "Mapping[str, Any] | None" = None,
    novel_variants_result: dict | None = None,
    voi_result: "Mapping[str, Any] | None" = None,
    y_result: "Mapping[str, Any] | None" = None,
    mt_result: "Mapping[str, Any] | None" = None,
    max_chars: int = 7000,
    per_section_chars: int = 900,
) -> str:
    """Compact, per-section-budgeted digest of the higher-order analysis
    modules — the 'whole person' beyond the tier-1 SNP category findings.

    Pure and None-safe: every section is optional and independently truncated
    to ``per_section_chars`` so no single module can crowd the others out, then
    the whole digest is capped at ``max_chars``. Shared by the executive
    summary, the cross-category synthesis, and the interactive chat assistant
    so all three reason over the same rich context.
    """
    sections: list[tuple[str, str]] = []

    def _add(title: str, lines: list[str]) -> None:
        lines = [str(x) for x in lines if x]
        if not lines:
            return
        body = "\n".join(lines)
        if len(body) > per_section_chars:
            body = body[:per_section_chars].rstrip() + " …"
        sections.append((title, body))

    # ── Clinical variants (ClinVar P/LP — highest clinical weight, goes first) ──
    try:
        clv = clinical_variants_result or {}
        if clv.get("available") and clv.get("n_plp", 0) > 0:
            ls = [f"{clv['n_plp']} ClinVar pathogenic/likely-pathogenic variant(s) "
                  f"matched: {clv.get('n_actionable',0)} actionable, "
                  f"{clv.get('n_carrier',0)} carrier, {clv.get('n_affected',0)} "
                  f"affected-consistent. (Screening, not diagnosis.)"]
            for f in (clv.get("findings") or [])[:6]:
                ls.append(f"- {f.get('gene')} [{f.get('category')}] "
                          f"{f.get('condition','')[:60]} ({f.get('stars')}★, {f.get('zygosity')})")
            _add("CLINICAL VARIANTS (ClinVar)", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Novel/rare predicted variants (computational — clearly hedged) ──
    try:
        nvr = novel_variants_result or {}
        if nvr.get("available") and nvr.get("n_predicted_damaging", 0) > 0:
            # Distinguish "looked up, no answer" from "never looked up".
            # With no gnomAD table installed the second count is simply the
            # whole set, and calling that "no frequency evidence" attributes
            # to the variants what is a property of this installation.
            if not nvr.get("frequency_screen_performed"):
                ls = [f"{nvr['n_predicted_damaging']} carried variant(s) "
                      f"predicted damaging by a missense predictor. The "
                      f"population-frequency screen was NOT performed -- no "
                      f"gnomAD table is installed -- so rarity is untested "
                      f"for all of them rather than unresolved. A predicted "
                      f"damaging variant that is common in the population is "
                      f"almost certainly not causing disease, and that filter "
                      f"has not been applied here. Protein-damage "
                      f"predictions, NOT diagnoses, and clinical "
                      f"significance is unknown."]
            else:
                ls = [f"{nvr['n_predicted_damaging']} carried variant(s) predicted "
                      f"damaging by a missense predictor: "
                      f"{nvr.get('n_rare_or_absent_with_evidence', 0)} rare or "
                      f"unobserved WITH population-frequency evidence, "
                      f"{nvr.get('n_frequency_unresolved', 0)} with no frequency "
                      f"evidence at all. Protein-damage predictions, NOT diagnoses, "
                      f"and clinical significance is unknown."]
            for f in (nvr.get("findings") or [])[:6]:
                ls.append(f"- {f.get('gene') or f.get('chrom')}:{f.get('pos')} "
                          f"[{f.get('predictor_strength')}; "
                          f"{f.get('frequency_label')}] "
                          f"{f.get('evidence', '')[:70]}")
            _add("NOVEL/RARE VARIANTS (predicted)", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Value of Information: the canonical state, never the raw mean ──
    # This printed "Expected value of the genome ≈ $-599 (95% CI $-599–$-599)"
    # for a genome with nothing priced, and the narrative guardrail passed it
    # because the number was in the source data. The model now receives the
    # statement every other artifact prints.
    try:
        v = voi_result or {}
        if v.get("available"):
            from econ.qualification.qualified_surface import voi_state
            ls = [voi_state(v)["statement"] + ". "
                  f"WTP ${v.get('wtp_base', 0):,.0f}/QALY, "
                  f"{v.get('discount_rate', 0):.0%} discount."]
            _add("VALUE OF INFORMATION (health economics)", ls)
    except Exception as exc:
        logger.warning("building the value-of-information digest failed (%s: %s); "
                       "the AI context leaves that section out", type(exc).__name__, exc)

    # ── Holistic synthesis (leverage score — highest-signal framing) ──
    try:
        hs = holistic_synthesis_result or {}
        gl = hs.get("genome_leverage") or {}
        if gl.get("tier"):
            ls = [f"Genome Leverage Score: {gl.get('score')}/100 ({gl.get('tier')}). "
                  f"{gl.get('narrative','')}"]
            for ins in (hs.get("insights") or [])[:5]:
                ls.append(f"- {ins.get('title','')}: {ins.get('explanation','')[:160]}")
            _add("HOLISTIC SYNTHESIS", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Bloodwork (biological age + flagged markers) ──
    try:
        bw = bloodwork_result or {}
        clin = bw.get("clinical") or {}
        adv = clin.get("advanced") or {}
        bio = adv.get("biological_age") or {}
        ls = []
        if bio.get("phenoage") is not None:
            accel = bio.get("accel")
            ls.append(f"PhenoAge biological age {bio.get('phenoage'):.1f} "
                      f"(accel {accel:+.1f} yr)" if accel is not None
                      else f"PhenoAge {bio.get('phenoage'):.1f}")
        prevent = adv.get("prevent") or {}
        if prevent.get("risk10_total") is not None:
            ls.append(f"PREVENT 10-yr CVD risk ~{prevent['risk10_total']:.1f}%")
        flags = clin.get("flags") or []
        for f in flags[:8]:
            nm = f.get("name") or f.get("marker") or "?"
            val = f.get("value")
            note = (f.get("note") or f.get("interpretation") or "")[:80]
            ls.append(f"- FLAG {nm}={val}: {note}")
        _add("BLOODWORK (measured labs)", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Immunogenetics ──
    try:
        ig = immunogenetics_result or {}
        if ig.get("available"):
            ls = [f"{ig.get('n_protective',0)} protective / "
                  f"{ig.get('n_susceptible',0)} susceptible pathogen findings."]
            for h in (ig.get("headlines") or [])[:4]:
                ls.append(f"- PROTECTIVE {h.get('name','')} ({h.get('gene','')} "
                          f"{h.get('genotype','')}): {h.get('verdict','')}")
            for f in [x for x in (ig.get('findings') or []) if x.get('impact')=='susceptible'][:3]:
                ls.append(f"- SUSCEPTIBLE {f.get('name','')}: {f.get('verdict','')}")
            _add("IMMUNOGENETICS", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Neurochemistry ──
    try:
        nc = (neurochemistry_result or {}).get("composite") or {}
        if nc:
            ls = [f"COMT {nc.get('comt_class')} · MAOA {nc.get('maoa_class')} · "
                  f"BDNF {nc.get('bdnf_class')}.",
                  nc.get("stress_response_profile", ""),
                  f"Stimulants: {nc.get('stimulant_response','')[:120]}",
                  f"Caffeine: {nc.get('caffeine_protocol','')[:120]}"]
            _add("NEUROCHEMISTRY", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Addiction genetics ──
    try:
        ag = (addiction_genetics_result or {}).get("composite") or {}
        if ag:
            ls = [f"Alcohol tier: {ag.get('alcohol_tier')}. Overall: {ag.get('overall_tier')}."]
            for f in (ag.get("clinical_flags") or [])[:4]:
                ls.append(f"- {f.get('title','')}: {f.get('text','')[:100]}")
            _add("ADDICTION GENETICS", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Ancestry + haplogroups ──
    try:
        ls = []
        anc = ancestry_result or {}
        props = anc.get("proportions") or {}
        if props:
            top = sorted(props.items(), key=lambda kv: -kv[1])[:3]
            ls.append("Autosomal: " + ", ".join(f"{k} {v*100:.0f}%" for k, v in top))
        cc = anc.get("haplogroup_crosscheck") or {}
        if cc.get("verdict"):
            ls.append(f"Lineage cross-check: {cc['verdict']}")
        if (y_result or {}).get("terminal_haplogroup"):
            ls.append(f"Y-DNA {y_result['terminal_haplogroup']}")
        if (mt_result or {}).get("haplogroup"):
            ls.append(f"mtDNA {mt_result['haplogroup']}")
        _add("ANCESTRY & LINEAGE", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Deep ancestry ──
    try:
        dp = deep_ancestry_result or {}
        ls = []
        n = dp.get("neanderthal") or {}
        if n.get("available"):
            ls.append(f"Neanderthal ~{n.get('approx_pct')}% ({n.get('tier')})")
        ap = dp.get("ancient_populations") or {}
        if ap.get("available"):
            ls.append("Ancient-pop: " + ", ".join(
                f"{p['short']} {p['affinity']*100:.0f}%" for p in ap.get("populations", [])[:3]))
        ea = dp.get("european_axis") or {}
        if ea.get("available"):
            ls.append(f"N-S axis: {ea.get('lean')} (index {ea.get('index')})")
        _add("DEEP ANCESTRY", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Blood type ──
    try:
        bt = blood_type_result or {}
        if bt.get("available"):
            _add("BLOOD TYPE", [
                f"{bt.get('combined') or '—'} — ABO {(bt.get('abo') or {}).get('phenotype')} "
                f"(genotype {(bt.get('abo') or {}).get('genotype')}), "
                f"Rh {(bt.get('rhd') or {}).get('status')}. "
                f"FUT2: {(bt.get('secretor') or {}).get('secretor_status')}."])
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Family planning ──
    try:
        fp = family_planning_result or {}
        if fp.get("available"):
            _add("FAMILY PLANNING", [fp.get("summary", "")[:per_section_chars]])
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Trait genetics ──
    try:
        pt = polygenic_traits_result or {}
        if pt.get("available"):
            ls = [f"{f.get('trait')}: {f.get('call')}" for f in (pt.get("findings") or [])[:8]]
            _add("TRAIT GENETICS", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Environmental optimization ──
    try:
        eo = environmental_optimization_result or {}
        if eo.get("available"):
            ls = []
            if eo.get("circadian"):
                ls.append(f"Chronotype: {eo['circadian'].get('lean')}")
            if eo.get("exercise"):
                ls.append(f"Exercise fit: {eo['exercise'].get('lean')}")
            if eo.get("vitamin_d"):
                ls.append(f"Vitamin-D: {eo['vitamin_d'].get('tendency')}")
            _add("ENVIRONMENTAL OPTIMIZATION", ls)
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    # ── Detox ──
    try:
        dt = detox_result or {}
        tier = dt.get("smoke_resilience_tier") or dt.get("tier")
        if tier:
            _add("DETOXIFICATION", [f"Smoke/xenobiotic resilience tier: {tier}"])
    except (AttributeError, KeyError, TypeError, ValueError):
        pass

    if not sections:
        return ""

    out = "\n\n".join(f"[{title}]\n{body}" for title, body in sections)
    if len(out) > max_chars:
        out = out[:max_chars].rstrip() + "\n… [context truncated to fit]"
    return out


# Per-module AI ("AI on all tiers"): each new module section gets its own local
# AI interpretation. Keys are the report section anchor ids so the renderer can
# attach each interpretation to the right section.
_MODULE_AI_SPECS: dict[str, dict[str, str]] = {
    "clinical-variants": {
        "kwarg": "clinical_variants_result", "title": "Clinical Variants (ClinVar)",
        "focus": "Explain each pathogenic/likely-pathogenic finding plainly — what "
                 "the gene/condition is, what carrier vs affected vs actionable "
                 "means here, and the ClinVar star confidence. Be careful and "
                 "non-alarmist: stress this is a screen needing accredited-lab "
                 "confirmation + genetic counseling, and that absence of findings "
                 "is not absence of risk."},
    "novel-variants": {
        "kwarg": "novel_variants_result", "title": "Novel & Rare Variants (predicted)",
        "focus": "These are COMPUTATIONAL predictions (AlphaMissense/REVEL/CADD/"
                 "SpliceAI), not clinical findings. Stress that a predicted-damaging "
                 "call is a model estimate — many predicted-damaging variants are "
                 "benign in reality — and that 'rare + predicted-damaging' is a "
                 "hypothesis to confirm in an accredited lab, never a diagnosis. "
                 "Be measured and non-alarmist."},
    "holistic-synthesis": {
        "kwarg": "holistic_synthesis_result", "title": "Holistic Synthesis",
        "focus": "Explain what the Genome Leverage Score means for how much this "
                 "person's choices (vs their genes) drive their long-term outcome, "
                 "and translate the top cross-panel insights into a short priority order."},
    "immunogenetics": {
        "kwarg": "immunogenetics_result", "title": "Immunogenetics",
        "focus": "Explain the headline protective findings and what they mean day "
                 "to day, then any susceptibilities and their vaccination/behavior "
                 "implications. Note how notable the overall combination is."},
    "neurochemistry": {
        "kwarg": "neurochemistry_result", "title": "Neurochemistry",
        "focus": "Translate the COMT/MAOA/BDNF profile into practical implications "
                 "for stress, focus, stimulant/caffeine response, and learning — as "
                 "tendencies, never as a fixed verdict on who they are."},
    "addiction-genetics": {
        "kwarg": "addiction_genetics_result", "title": "Addiction Genetics",
        "focus": "Explain the alcohol and overall susceptibility tiers plainly, and "
                 "surface the clinically-useful flags (never-smoke, naltrexone "
                 "response, opioid dosing). Stress that behavior dominates."},
    "deep-ancestry": {
        "kwarg": "deep_ancestry_result", "title": "Deep Ancestry",
        "focus": "Tell the story of the Neanderthal, ancient-population, and "
                 "North-South axis findings — where these ancestral components came "
                 "from and what they say about deep origins."},
    "blood-type": {
        "kwarg": "blood_type_result", "title": "Blood Type",
        "focus": "Explain the predicted ABO/Rh type and secretor status, what the "
                 "hidden allele means for children, and the confidence caveats."},
    "family-planning": {
        "kwarg": "family_planning_result", "title": "Family Planning",
        "focus": "Explain the reproductive-relevant findings for future children — "
                 "keeping transmission separate from disease probability — and what, "
                 "if anything, is worth discussing with a partner or counselor."},
    "polygenic-traits": {
        "kwarg": "polygenic_traits_result", "title": "Trait Genetics",
        "focus": "Interpret the single-variant trait calls (taste, chronotype, "
                 "appearance) in a light, accurate way; reinforce why no polygenic "
                 "score is given for height/cognition/personality."},
    "environmental-optimization": {
        "kwarg": "environmental_optimization_result", "title": "Environmental Optimization",
        "focus": "Turn the chronotype, exercise-modality, and vitamin-D findings into "
                 "a concise, prioritized set of concrete behavioral recommendations."},
    "value-of-information": {
        "kwarg": "voi_result", "title": "Value of Information (Health Economics)",
        "focus": "Explain the expected-value framing in plain terms: what the modeled "
                 "dollar figures mean, that they are ILLUSTRATIVE and UNCERTAIN (cite "
                 "the range, never a single point as fact), and that market price is "
                 "distinct from health-economic value. Use ONLY the numbers shown."},
}


# ── AI hallucination guardrails ───────────────────────────────────────────────
# Every local-AI interpretation is grounded ONLY in the deterministic findings we
# hand it. These guardrails (a) instruct the model to invent nothing, and (b)
# post-validate the output: any statistic/figure not present in the source data is
# flagged, and an output riddled with fabricated numbers is dropped entirely so the
# deterministic section stands alone.
# Framework: HALLUCINATION RATE AS A HARM RATE WITH A PRICE — a model's error
# rate in a health context is a safety parameter with an economic cost, not a
# cosmetic quality metric. Hence a hard post-validator, not just a prompt.
# See docs/METHODS.md section 22.
_AI_GUARDRAILS = (
    "STRICT GROUNDING RULES — follow exactly:\n"
    "1. Use ONLY the genes, variants, conditions, and numbers in the DATA block "
    "below. Introduce NO gene, rsID, statistic, percentage, dollar figure, or risk "
    "number that is not explicitly present there.\n"
    "2. Never invent studies, citations, or numeric risks. If a number is not "
    "given, do not state one.\n"
    "3. If the data does not support a claim, say it cannot be determined from the "
    "data — do not guess or fill gaps.\n"
    "4. Educational only — no diagnosis, no medical advice.\n"
)

_SAFE_NUMS = {str(i) for i in range(0, 13)}


def _extract_numbers(s: str) -> set:
    """Numeric tokens (percent/dollar/decimal/integer), normalized for comparison."""
    import re
    nums = set()
    for m in re.findall(r"\$?\d[\d,]*\.?\d*%?", s or ""):
        t = m.replace("$", "").replace(",", "").rstrip("%").rstrip(".")
        if t:
            nums.add(t)
    return nums


def _ground_ai_output(text: str, context: str) -> list[str]:
    """Return the list of numeric claims in `text` that do NOT appear in the
    grounding `context` (i.e. likely hallucinated statistics). Small integers and
    plausible years are whitelisted to avoid false positives on ordinary prose."""
    ctx = _extract_numbers(context)
    ungrounded = []
    for n in _extract_numbers(text):
        if n in ctx or n in _SAFE_NUMS:
            continue
        try:
            if 1900 <= float(n) <= 2100:      # years
                continue
        except ValueError:
            pass
        ungrounded.append(n)
    return ungrounded


def ai_interpret_modules(model: str, log=None, **results) -> dict[str, str]:
    """AI-interpret each higher-order module ('AI on all tiers'). Returns a dict
    keyed by report section-id → AI interpretation text. Each call is small and
    fully local; per-module failures are logged and skipped, never fatal."""
    _log = log or (lambda *a, **k: None)
    out: dict[str, str] = {}
    for section_id, spec in _MODULE_AI_SPECS.items():
        res = results.get(spec["kwarg"])
        if not res:
            continue
        digest = _build_module_context(**{spec["kwarg"]: res},
                                       per_section_chars=1400, max_chars=2200)
        if not digest:
            continue
        prompt = (
            f"You are a genetic counselor. Interpret the following "
            f"{spec['title']} analysis for this individual. {spec['focus']}\n\n"
            f"{_AI_GUARDRAILS}\n"
            f"DATA:\n{digest}\n\n"
            "Write 2–4 short, plain-language paragraphs. Be specific and grounded "
            "in the DATA above; distinguish strong findings from weak tendencies. "
            "Explain what the findings mean — but introduce NO new numbers. "
            "Educational only, not a medical diagnosis."
        )
        try:
            _log(f"  AI interpreting module: {spec['title']} ...")
            txt = call_ollama(prompt, model=model, num_ctx=AI_NUM_CTX,
                              num_predict=1100, think=False)
            if txt and txt.strip():
                txt = txt.strip()
                ungrounded = _ground_ai_output(txt, digest)
                if len(ungrounded) >= 4:
                    _log(f"  GUARDRAIL: dropped AI interpretation for {section_id} "
                         f"({len(ungrounded)} ungrounded figures, e.g. {ungrounded[:4]})")
                    continue
                if ungrounded:
                    _log(f"  GUARDRAIL: {section_id} — {len(ungrounded)} ungrounded "
                         f"figure(s); caution appended.")
                    txt += ("\n\n⚠️ Some figures in this AI summary were not present "
                            "in the source data — trust the deterministic findings "
                            "above over any number here.")
                out[section_id] = txt
        except Exception as e:
            _log(f"  WARNING: module AI for {section_id} failed: {e}")
    return out
