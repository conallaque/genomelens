# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Whole-gene supplement safety: the cards that tell someone NOT to take something, or to see a clinician first.

The supplement section grew up as single-SNP rules on a chip. On a whole genome the useful questions are different: is there a
Mendelian genotype that makes an ordinary supplement dangerous (CYP24A1, HFE, G6PD) or a treatable deficiency (BTD)? Those are
whole-gene questions, and the engine already answers them in `risk.gene_detection` with one ClinVar verdict, review-star gate,
sex-aware X handling and coverage checks. This module only READS that engine's output; it never re-derives a classification.

FOUR STATES PER GENE, ALWAYS ALL FOUR GENES
  triggered      the genotype meets the rule; the card says what to avoid (or that treatment is indicated)
  caution        something real was found that the rule cannot settle (phase unknown, limited ClinVar review, a female G6PD
                 heterozygote): the card blocks the product and sends the reader to the test that settles it
  not_triggered  the gene was read and the rule did not fire; the screen's own scope note travels with it
  refused        the gene could not be read, the input is a chip, or sex/zygosity cannot be established. Never shown as clear.

TREATABLE CONDITIONS. Sixteen more genes are read for Mendelian conditions in which a vitamin, mineral or cofactor is the treatment
(data/supplements/safety_conditions.json, key `supplement`). One autosomal-recessive reader serves all of them. Two pathogenic copies give an
INDICATED card (clinician-directed: no dose, no cost) and withhold the genotype product the treatment replaces; one copy gives a reproductive
note and withholds nothing; an unphased pair, a limited-review pair or a poorly supported call gives a caution and withholds nothing; an
unread gene is refused and withholds nothing.

EVIDENCE AND DECISION KIND (project policy 2026-10-01). An AVOID decision may rest on the evidence tier that supports the harm
(guideline, case series, case reports) because avoiding a non-essential supplement removes the genotype-attributable harm and
costs nothing clinically. A DOSE decision needs a measured effect; none is printed here. BTD is "indicated under clinical care":
biotin is the guideline treatment once the enzyme confirms deficiency, and the dose is the clinician's, not ours.
"""
from __future__ import annotations

import json
import re
from collections.abc import Mapping
from functools import lru_cache
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
SAFETY_PATH = ROOT / "data" / "supplements" / "safety_conditions.json"

TRIGGERED, CAUTION, NOT_TRIGGERED, REFUSED = "triggered", "caution", "not_triggered", "refused"

EV_GUIDELINE = "guideline"
EV_CASE_SERIES = "case_series"
EV_CASE_REPORTS = "case_reports"

DECISION_AVOID = "avoid"
DECISION_INDICATED = "indicated_under_clinical_care"
DECISION_CAUTION = "caution"
DECISION_CARRIER = "carrier_note"

CORE_GENES = ("CYP24A1", "HFE", "G6PD", "BTD")

#: product families a triggered or caution state removes from every positive tier and from any advice text
BLOCK_VITAMIN_D = "vitamin_d"
BLOCK_CALCIUM = "calcium"
BLOCK_IRON = "iron"
BLOCK_VITAMIN_C = "vitamin_c_supplement"          # HFE: any vitamin C supplement (AASLD rec. 12)
BLOCK_VITAMIN_C_GRAM = "vitamin_c_gram_dose"      # G6PD: 1 g/day or more. OUR cut-point (no source sets one): the lowest dose across Juneja 2022's 14 cases
BLOCK_B12 = "b12"                                 # a parenteral-B12 condition (CUBN, AMN, TCN2, MMACHC): the oral genotype B12 product is replaced
BLOCK_ZINC = "zinc"                               # acrodermatitis enteropathica: the zinc dose is the clinician's
BLOCK_FOLATE = "folate"                           # a folinic-acid condition (SLC46A1, FOLR1): a measured low folate is not met with folic acid

#: BTD c.1270G>C p.Asp424His on NM_001370658.1 is the legacy p.Asp444His partial allele (GeneReviews Table 8)
BTD_D444H = "c.1270G>C"

_CYP24A1_TRAITS = {"trait_any": [r"hypercalc", r"cyp24a1", r"renal tubulopath", r"nephrocalcin", r"nephrolith"], "trait_unspecified": True}
_BTD_TRAITS = {"trait_any": [r"biotinidase", r"\bbtd\b", r"multiple carboxylase"], "trait_unspecified": True}

_HFE_NAMED = ("c.845G>A", "c.187C>G")          # C282Y, H63D
_G6PD_DEFICIENT = ("g6pd_hemizygous_male", "g6pd_a_minus_hemizygous_male", "g6pd_med_hemizygous_male", "g6pd_homozygous_female")


@lru_cache(maxsize=None)
def load_safety() -> dict:
    return json.loads(SAFETY_PATH.read_text())


def _src(*ids: str) -> list[dict]:
    s = load_safety()["sources"]
    return [{"id": i, **s[i]} for i in ids]


def safety_registry() -> dict:
    """The registry `analyze_gene_detection(registry=...)` reads for CYP24A1 and BTD: these two conditions, the shared transcripts."""
    from risk.gene_detection.detect import _condition, load_registry
    conds = load_safety()["conditions"]
    return {"conditions": {cid: _condition(cid, c) for cid, c in conds.items()}, "transcripts": load_registry()["transcripts"]}


def screen_safety_genes(vcf_path: str, build: str, *, inferred_sex: str | None = None, assay_scope: str = "UNKNOWN",
                        log=None, **kw) -> dict:
    """Run the gene-detection engine over CYP24A1 and BTD only. HFE and G6PD come from the report's own gene-detection run."""
    from risk.gene_detection import analyze_gene_detection
    reg = safety_registry()
    return analyze_gene_detection(vcf_path, build, conditions=list(reg["conditions"]), inferred_sex=inferred_sex,
                                  assay_scope=assay_scope, registry=reg, log=log, **kw)


# ── reading rows ───────────────────────────────────────────────────────────────────────────────────────────────────────
def _rows(gene_result: dict) -> list[dict]:
    return list(gene_result.get("attention", [])) + list(gene_result.get("other", []))


def _trait_ok(req: dict, row: dict) -> bool:
    from risk.gene_detection.detect import _trait_ok as t
    return t(req, row)


def _loose(row: dict) -> bool:
    """P/LP below the review-star bar, or conflicting with a P/LP submitter: real, but not enough to act on alone."""
    return bool(row.get("plp_limited_review") or row.get("conflicting_includes_plp"))


def phase_relation(a: dict, b: dict) -> str:
    """'trans', 'cis' or 'unknown' for two heterozygous calls: the engine's own reading (risk.gene_detection.detect.phase_relation).
    Two alleles at one position (a 1/2 genotype) are on different copies; otherwise only phased calls in the SAME named phase set settle it."""
    from risk.gene_detection.detect import phase_relation as _engine_phase
    return _engine_phase(a, b)[0]


def allele_reading(rows: list[dict]) -> tuple[str, list[dict]]:
    """('biallelic' | 'phase_unresolved' | 'monoallelic' | 'zygosity_unknown' | 'none', the rows behind it) for an autosomal
    recessive gene. Two heterozygous calls are biallelic only when phase shows them on opposite copies."""
    if any(r["zygosity_class"] not in ("homozygous", "heterozygous") for r in rows):
        return "zygosity_unknown", [r for r in rows if r["zygosity_class"] not in ("homozygous", "heterozygous")]
    hom = [r for r in rows if r["zygosity_class"] == "homozygous"]
    if hom:
        return "biallelic", hom[:1]
    het = [r for r in rows if r["zygosity_class"] == "heterozygous"]
    if len(het) >= 2:
        rel = [phase_relation(het[i], het[j]) for i in range(len(het)) for j in range(i + 1, len(het))]
        if "trans" in rel:
            return "biallelic", het
        if all(x == "cis" for x in rel) and not any(r.get("quality_flags") for r in het):
            return "monoallelic", het                    # cis LIFTS a protection, so it needs clean calls (FILTER, depth, GQ)
        return "phase_unresolved", het
    if het:
        return "monoallelic", het
    return "none", []


def _variant_text(rows: list[dict]) -> list[str]:
    out = []
    for r in rows:
        c = r.get("clinvar") or {}
        out.append(f"{r['gene']} {r.get('hgvs_c') or ''} {r.get('hgvs_p') or ''} ({r['zygosity_class']}; ClinVar "
                   f"{c.get('significance_text') or c.get('significance') or 'n/a'}, {c.get('stars', 0)} star(s))".replace("  ", " "))
    return out


def _state(gene: str, state: str, why: str, *, cards=(), blocks=(), variants=(), source: str = "", sources=(), **extra) -> dict:
    """`extra` carries the treatable-condition fields (reading, group, condition, inheritance, block_reasons, coverage_note)."""
    return {"gene": gene, "state": state, "why": why, "cards": list(cards), "blocks": sorted(set(blocks)),
            "variants": list(variants), "read_by": source, "sources": list(sources), **extra}


def _card(name: str, decision: str, evidence: str, reasoning: str, sources: list[dict], *, gene: str, tier: str,
          variants=(), category: str = "Safety (whole-gene)") -> dict:
    return {"name": name, "dose": "—", "timing": "—", "form": "—", "category": category, "tier": tier,
            "reasoning": reasoning, "snps": list(variants), "monthly_cost_usd": 0, "interactions": "",
            "decision": decision, "evidence_tier": evidence, "sources": sources, "gene": gene, "safety_layer": True}


def _not_triggered_why(c: dict, gd: dict) -> str:
    """A carrier reading keeps the engine's headline; an empty gene gets only the engine's scoped negative note. This page does
    not pass interpret.reconcile, so it must not print a bare negative headline of its own."""
    note = gd.get("negative_note") or ""
    return note if c.get("status") == "none_detected" else f"{c.get('headline') or ''} {note}".strip()


def _cond(gd: dict | None, cid: str) -> dict | None:
    if not gd or not gd.get("available"):
        return None
    return (gd.get("conditions") or {}).get(cid)


def _unavailable_reason(gd: dict | None, assay: str) -> str:
    if gd is None:
        return ("whole-gene reading needs a GRCh38 VCF; this input " + ("is a genotyping array" if assay == "ARRAY" else
                "was not read by the gene-detection engine") + ", so the gene was not assessed")
    return gd.get("reason") or "the gene-detection screen did not run"


# ── CYP24A1 ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _assess_cyp24a1(extra: dict | None, assay: str) -> dict:
    g = "CYP24A1"
    if not extra or not extra.get("available") or g not in (extra.get("genes") or {}):
        return _state(g, REFUSED, _unavailable_reason(extra, assay))
    gr = extra["genes"][g]
    if not gr["coverage"]["read"]:
        return _state(g, REFUSED, "the file holds no records in CYP24A1 and no callable region or reference block covers it")
    rows = [r for r in _rows(gr) if _trait_ok(_CYP24A1_TRAITS, r)]
    strict = [r for r in rows if r["pathogenic"]]
    loose = strict + [r for r in rows if _loose(r) and not r["pathogenic"]]
    reading, used = allele_reading(strict)
    src = _src("schlingmann2011", "schlingmann2018", "molin2021", "tebben2016")
    vit_d_avoid = lambda why, ev, vs: _card(  # noqa: E731
        "AVOID vitamin D supplements", DECISION_AVOID, ev, why, src, gene=g, tier="avoid", variants=vs)
    calcium = lambda vs: _card(  # noqa: E731
        "CAUTION: calcium supplements", DECISION_CAUTION, EV_CASE_SERIES,
        "24-hydroxylase deficiency raises intestinal calcium uptake and urinary calcium. Do not start calcium supplements "
        "without a clinician measuring serum and urine calcium. A low-calcium diet is not recommended routinely (Schlingmann 2018); "
        "this is about supplements, not food.", src, gene=g, tier="caution", variants=vs)
    if reading == "zygosity_unknown":
        return _state(g, REFUSED, "a pathogenic CYP24A1 call has no readable genotype, so copy number cannot be established",
                      variants=_variant_text(used), source="gene_detection")
    if reading == "biallelic":
        vs = _variant_text(used)
        why = ("Two loss-of-function copies of CYP24A1 (pathogenic or likely pathogenic, ClinVar review of 2 stars or more). The enzyme "
               "that breaks down active vitamin D is missing; vitamin D prophylaxis has triggered symptomatic hypercalcemia "
               "(Schlingmann 2011), and affected people are advised to avoid vitamin D supplements for life (Schlingmann 2018). "
               "Ask a clinician for serum calcium, urine calcium and vitamin D metabolites. Evidence: case series and expert practice; "
               "no guideline or trial.")
        return _state(g, TRIGGERED, "biallelic CYP24A1 loss of function", source="gene_detection", variants=vs, sources=src,
                      cards=[vit_d_avoid(why, EV_CASE_SERIES, vs), calcium(vs)], blocks=(BLOCK_VITAMIN_D, BLOCK_CALCIUM))
    if reading == "phase_unresolved":
        vs = _variant_text(used)
        why = ("Two different pathogenic CYP24A1 variants, each on one copy, but this file cannot show whether they sit on the SAME copy "
               "(one working copy left) or on DIFFERENT copies (no working copy: 24-hydroxylase deficiency). Until phase is established "
               "(parental testing or a phased callset) or a clinician has checked calcium and vitamin D metabolites, do not take vitamin "
               "D supplements.")
        return _state(g, CAUTION, "two heterozygous CYP24A1 variants, phase unknown", source="gene_detection", variants=vs, sources=src,
                      cards=[vit_d_avoid(why, EV_CASE_SERIES, vs)], blocks=(BLOCK_VITAMIN_D, BLOCK_CALCIUM))
    lread, lused = allele_reading(loose)
    if lread in ("biallelic", "phase_unresolved") and len(lused) > len(used):
        vs = _variant_text(lused)
        why = ("CYP24A1 variants that could make up two non-working copies were found, but at least one carries a pathogenic "
               "classification with limited ClinVar review or conflicting submitters, so it is not read as a finding. Because the harm "
               "(hypercalcemia on vitamin D) is avoidable, do not take vitamin D supplements until a clinician has reviewed the variants.")
        return _state(g, CAUTION, "possible biallelic CYP24A1 loss of function, limited ClinVar review", source="gene_detection",
                      variants=vs, sources=src, cards=[vit_d_avoid(why, EV_CASE_SERIES, vs)], blocks=(BLOCK_VITAMIN_D,))
    if reading == "monoallelic":
        return _state(g, NOT_TRIGGERED, "one pathogenic CYP24A1 copy (carrier). Monoallelic variants have been associated with "
                      "hypercalcemia in some instances (Tebben 2016); no avoidance is recommended from one copy alone, but tell a "
                      "clinician about it if you have high calcium or kidney stones.", source="gene_detection",
                      variants=_variant_text(used), sources=src)
    return _state(g, NOT_TRIGGERED, extra.get("negative_note", ""), source="gene_detection")


# ── HFE ────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _hfe_cards(variants: list[str]) -> list[dict]:
    src = _src("aasld2011")
    why = ("Two copies of HFE C282Y, the classical hemochromatosis genotype. The AASLD guideline (2011, recommendation 12, grade 1C) says "
           "iron supplements and vitamin C supplements should be avoided by people being treated for hemochromatosis; pharmacological "
           "vitamin C speeds iron mobilization. Many C282Y homozygotes never load iron, so ask a clinician for ferritin and transferrin "
           "saturation, and avoid iron (including iron-containing multivitamins) and vitamin C supplements in the meantime.")
    return [
        _card("AVOID iron supplements", DECISION_AVOID, EV_GUIDELINE, why, src, gene="HFE", tier="avoid", variants=variants),
        _card("AVOID vitamin C supplements", DECISION_AVOID, EV_GUIDELINE, why, src, gene="HFE", tier="avoid", variants=variants),
    ]


def _assess_hfe(gd: dict | None, carrier: Mapping[str, Any] | None, snps_df, assay: str) -> dict:
    g = "HFE"
    c = _cond(gd, "hfe_hh")
    if c is not None:
        if c["status"] == "not_assessed":
            return _state(g, REFUSED, c.get("not_assessed_reason") or "HFE was not assessed", source="gene_detection")
        ids = [f["id"] for f in c["genotype_findings"]]
        vs = [f"HFE {v['hgvs_c']} ({v['zygosity']})" for f in c["genotype_findings"] for v in f["variants"]]
        if "hfe_c282y_homozygous" in ids:
            return _state(g, TRIGGERED, "HFE C282Y homozygous", cards=_hfe_cards(vs), blocks=(BLOCK_IRON, BLOCK_VITAMIN_C),
                          variants=vs, source="gene_detection", sources=_src("aasld2011"))
        if "hfe_c282y_h63d_compound" in ids or "hfe_h63d_homozygous" in ids:
            why = ("C282Y with H63D, or two copies of H63D: iron overload is uncommon with these genotypes and the guideline avoidance "
                   "applies to people being treated for hemochromatosis. Do not start iron supplements without ferritin and transferrin "
                   "saturation results.")
            return _state(g, CAUTION, "HFE compound or H63D-homozygous genotype", variants=vs, source="gene_detection",
                          sources=_src("aasld2011"), blocks=(BLOCK_IRON,),
                          cards=[_card("CAUTION: iron supplements", DECISION_CAUTION, EV_GUIDELINE, why, _src("aasld2011"),
                                       gene=g, tier="caution", variants=vs)])
        # C282Y and H63D are read by the rules above (one H63D copy alone is not regarded as disease-causing); anything else is outside them
        outside = [r for r in c["attention"] if (r["pathogenic"] or _loose(r)) and r.get("hgvs_c") not in _HFE_NAMED]
        if outside:
            vs = _variant_text(outside)
            why = ("An HFE variant with a pathogenic classification that the C282Y/H63D readings do not cover (or one with limited ClinVar "
                   "review) was found. Do not start iron supplements without ferritin and transferrin saturation results.")
            return _state(g, CAUTION, "HFE variant outside the C282Y/H63D readings", variants=vs, source="gene_detection",
                          blocks=(BLOCK_IRON,), cards=[_card("CAUTION: iron supplements", DECISION_CAUTION, EV_GUIDELINE, why,
                                                             _src("aasld2011"), gene=g, tier="caution", variants=vs)])
        return _state(g, NOT_TRIGGERED, _not_triggered_why(c, gd), variants=vs, source="gene_detection")
    # No VCF reading: the carrier panel's typed C282Y call (rs1800562) is the only HFE reading available. H63D alone never triggers.
    if carrier:
        def _c282y(lst):
            return [e for e in (carrier.get(lst) or []) if e.get("gene") == "HFE" and
                    (e.get("rsid") == "rs1800562" or str(e.get("variant", "")).upper() == "C282Y")]
        if _c282y("affected"):
            vs = ["rs1800562 (HFE C282Y) homozygous"]
            return _state(g, TRIGGERED, "HFE C282Y homozygous (carrier panel, rs1800562)", cards=_hfe_cards(vs),
                          blocks=(BLOCK_IRON, BLOCK_VITAMIN_C), variants=vs, source="carrier_panel", sources=_src("aasld2011"))
        if _c282y("carriers") or _c282y("not_carriers"):
            return _state(g, NOT_TRIGGERED, "rs1800562 (HFE C282Y) read by the carrier panel: not two copies. Only the named position "
                          "was read; rare HFE variants are outside a single-position reading.", source="carrier_panel")
    return _state(g, REFUSED, _unavailable_reason(gd, assay) + "; the carrier panel has no C282Y reading either")


# ── G6PD ───────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _g6pd_cards(variants: list[str], tier: str, lead: str) -> list[dict]:
    src = _src("juneja2022", "cpic_g6pd2023", "lee2017")
    vc = (lead + " Hemolysis after vitamin C is documented only in case reports: 14 published cases, 71% in G6PD deficiency, at doses "
          "of 1 to 200 g a day, more than half intravenous (Juneja 2022). No source sets a dose threshold: 1 g a day is this report's "
          "cut-point, the lowest dose across those 14 cases (not all of them G6PD-deficient). Avoid vitamin C at 1 g a day or more, and "
          "intravenous vitamin C, unless a clinician who knows the G6PD result prescribes it. Ordinary-dose vitamin C is not the concern: CPIC classes vitamin C "
          "low-to-no risk, and a systematic review did not find hemolysis attributed to vitamin C at therapeutic doses (Lee 2017).")
    henna = (lead + " Among herbal and dietary supplements, a systematic review found evidence of hemolysis in G6PD deficiency only for "
             "henna (Lee 2017), so henna is the only herbal product listed here.")
    return [
        _card("AVOID high-dose (1 g/day or more) and intravenous vitamin C", DECISION_AVOID, EV_CASE_REPORTS, vc, src, gene="G6PD",
              tier=tier, variants=variants),
        _card("AVOID henna", DECISION_AVOID, EV_CASE_REPORTS, henna, _src("lee2017"), gene="G6PD", tier=tier, variants=variants),
    ]


def _assess_g6pd(gd: dict | None, assay: str, sex: str | None) -> dict:
    g = "G6PD"
    c = _cond(gd, "g6pd_def")
    if c is None:
        return _state(g, REFUSED, _unavailable_reason(gd, assay))
    if c["status"] == "not_assessed":
        return _state(g, REFUSED, c.get("not_assessed_reason") or "G6PD was not assessed", source="gene_detection")
    ids = [f["id"] for f in c["genotype_findings"]]
    vs = [f"G6PD {v['hgvs_c']} ({v['zygosity']})" for f in c["genotype_findings"] for v in f["variants"]]
    if any(i in _G6PD_DEFICIENT for i in ids):
        cards = _g6pd_cards(vs, "avoid", "This genotype is a G6PD deficiency genotype (a variant on the only X of a male, or both X "
                            "chromosomes of a female).")
        return _state(g, TRIGGERED, "G6PD deficiency genotype", cards=cards, blocks=(BLOCK_VITAMIN_C_GRAM,), variants=vs,
                      source="gene_detection", sources=_src("juneja2022", "cpic_g6pd2023", "lee2017"))
    if "g6pd_heterozygous_female" in ids:
        cards = _g6pd_cards(vs, "caution", "One X of a female carries a G6PD deficiency variant; her enzyme activity can be anywhere from "
                            "normal to deficient and only an enzyme test shows which.")
        return _state(g, CAUTION, "female G6PD heterozygote: enzyme activity unknown", cards=cards, blocks=(BLOCK_VITAMIN_C_GRAM,),
                      variants=vs, source="gene_detection")
    unresolved = [r for r in c["attention"] if (r["pathogenic"] or _loose(r)) and
                  (str(r["zygosity_class"]).startswith(("sex_unresolved", "discordant")))]
    if unresolved:
        return _state(g, REFUSED, "a G6PD deficiency variant was found but the X-chromosome copy number cannot be established (sex unresolved "
                      "or a heterozygous call on a male X), so deficiency can be neither read nor excluded. An enzyme test settles it.",
                      variants=_variant_text(unresolved), source="gene_detection")
    if c["status"] in ("limited_review", "pathogenic_detected"):
        vs2 = _variant_text([r for r in c["attention"] if r["pathogenic"] or _loose(r)])
        return _state(g, CAUTION, "a G6PD variant with a pathogenic classification that no deficiency reading covers, or with limited "
                      "review; an enzyme test settles it", variants=vs2, source="gene_detection", blocks=(BLOCK_VITAMIN_C_GRAM,),
                      cards=_g6pd_cards(vs2, "caution", "A G6PD variant that may cause deficiency was found but is not read as a finding."))
    return _state(g, NOT_TRIGGERED, _not_triggered_why(c, gd), source="gene_detection")


# ── BTD ────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _btd_cards(variants: list[str], lead: str, tier: str) -> list[dict]:
    src = _src("genereviews_btd", "swango1998")
    treat = (lead + " Biotinidase deficiency is diagnosed by measuring serum biotinidase enzyme activity. GeneReviews (2026) advises that "
             "profound (<10% activity) and partial (10%-30%) deficiency be treated with oral free biotin, lifelong; treated before "
             "symptoms, development is normal. Ask a clinician for the enzyme test; the biotin dose is set by the treating clinician, "
             "not by this report.")
    lab = ("High-dose biotin, such as that used to treat biotinidase deficiency, can interfere with laboratory tests that use "
           "biotin-streptavidin technology (GeneReviews; Wolf 2019), and the FDA has received reports of falsely low troponin results. "
           "Anyone taking high-dose biotin should tell the laboratory and the clinician before blood tests.")
    return [
        _card("Biotin: indicated under clinical care if the enzyme test confirms deficiency", DECISION_INDICATED, EV_GUIDELINE, treat,
              src, gene="BTD", tier=tier, variants=variants),
        _card("CAUTION: high-dose biotin interferes with some lab tests", DECISION_CAUTION, EV_GUIDELINE, lab,
              _src("genereviews_btd", "wolf2019", "fda_biotin"), gene="BTD", tier="caution", variants=variants),
    ]


def _assess_btd(extra: dict | None, assay: str) -> dict:
    g = "BTD"
    if not extra or not extra.get("available") or g not in (extra.get("genes") or {}):
        return _state(g, REFUSED, _unavailable_reason(extra, assay))
    gr = extra["genes"][g]
    if not gr["coverage"]["read"]:
        return _state(g, REFUSED, "the file holds no records in BTD and no callable region or reference block covers it")
    rows = [r for r in _rows(gr) if _trait_ok(_BTD_TRAITS, r) or r.get("hgvs_c") == BTD_D444H]
    d444h = [r for r in _rows(gr) if r.get("hgvs_c") == BTD_D444H]
    profound = [r for r in rows if r["pathogenic"] and r.get("hgvs_c") != BTD_D444H]
    loose = profound + [r for r in rows if _loose(r) and not r["pathogenic"] and r.get("hgvs_c") != BTD_D444H]
    reading, used = allele_reading(profound)
    src = _src("genereviews_btd", "swango1998", "norrgard1998")
    if reading == "zygosity_unknown":
        return _state(g, REFUSED, "a pathogenic BTD call has no readable genotype", variants=_variant_text(used), source="gene_detection")
    if reading == "biallelic":
        vs = _variant_text(used)
        return _state(g, TRIGGERED, "two profound-deficiency BTD copies", variants=vs, source="gene_detection", sources=src,
                      cards=_btd_cards(vs, "Two copies of a BTD variant classed pathogenic (ClinVar review of 2 stars or more): a profound "
                                       "biotinidase deficiency genotype.", "indicated"))
    if reading == "phase_unresolved":
        vs = _variant_text(used)
        return _state(g, CAUTION, "two heterozygous profound BTD variants, phase unknown", variants=vs, source="gene_detection",
                      sources=src, cards=_btd_cards(vs, "Two different pathogenic BTD variants were found and this file cannot show whether "
                                                    "they are on different copies.", "caution"))
    if reading == "monoallelic" and d444h:
        rel = [phase_relation(p, d) for p in used for d in d444h if d["zygosity_class"] == "heterozygous"]
        vs = _variant_text(used + d444h)
        if d444h[0]["zygosity_class"] == "homozygous" or "trans" in rel:
            return _state(g, TRIGGERED, "partial-deficiency BTD genotype (profound allele with p.Asp444His)", variants=vs,
                          source="gene_detection", sources=src,
                          cards=_btd_cards(vs, "A profound-deficiency BTD variant with p.Asp444His on the other copy: the usual partial "
                                           "biotinidase deficiency genotype (Swango 1998).", "indicated"))
        if rel and all(x == "cis" for x in rel) and not any(r.get("quality_flags") for r in used + d444h):
            pass                                         # D444H on the profound allele's copy: one working copy remains (a carrier)
        else:
            return _state(g, CAUTION, "profound BTD variant with p.Asp444His, phase unknown", variants=vs, source="gene_detection",
                          sources=src, cards=_btd_cards(vs, "A profound-deficiency BTD variant and p.Asp444His were found; this file "
                                                        "cannot show whether they are on different copies (partial deficiency) or the same "
                                                        "copy (carrier).", "caution"))
    lread, lused = allele_reading(loose)
    if lread in ("biallelic", "phase_unresolved") and len(lused) > len(used):
        vs = _variant_text(lused)
        return _state(g, CAUTION, "possible biallelic BTD genotype, limited ClinVar review", variants=vs, source="gene_detection",
                      sources=src, cards=_btd_cards(vs, "BTD variants that could make up two non-working copies were found, but at least "
                                                    "one has limited ClinVar review or conflicting submitters.", "caution"))
    if d444h and not profound and d444h[0]["zygosity_class"] == "homozygous":
        return _state(g, NOT_TRIGGERED, "homozygous p.Asp444His only: about 45%-50% of normal biotinidase activity, which GeneReviews says "
                      "does not require biotin therapy. Other variants traveling with p.Asp444His (p.Ala171Thr in cis is a profound "
                      "allele) are not excluded by this reading.", variants=_variant_text(d444h), source="gene_detection", sources=src)
    if reading == "monoallelic":
        return _state(g, NOT_TRIGGERED, "one profound-deficiency BTD copy (carrier); carriers do not need biotin.",
                      variants=_variant_text(used), source="gene_detection", sources=src)
    return _state(g, NOT_TRIGGERED, extra.get("negative_note", ""), source="gene_detection")


# ── treatable Mendelian conditions ─────────────────────────────────────────────────────────────────────────────────────
@lru_cache(maxsize=None)
def treatable_specs() -> dict:
    """gene -> spec, for every condition in safety_conditions.json that carries a `supplement` block, in file order."""
    out = {}
    for cid, c in load_safety()["conditions"].items():
        sp = c.get("supplement")
        if sp:
            out[sp["gene"]] = {**sp, "condition_id": cid, "condition": c["name"], "inheritance": c["inheritance"]}
    return out


TREATABLE_GENES = tuple(treatable_specs())
GENES = CORE_GENES + TREATABLE_GENES


def _fill(text: str, spec: dict) -> str:
    return (text or "").replace("{gene}", spec["gene"]).replace("{condition}", spec["condition"])


def protein_position(row: dict) -> int | None:
    """The protein residue a variant touches (from p.), else the codon of its c. position (a splice or intronic variant takes its nearest coding
    base); 0 for a 5' UTR variant, a very large number for a 3' UTR one, None when the name gives no position (never guessed)."""
    m = re.search(r"p\.\(?[A-Za-z]{3}(\d+)", row.get("hgvs_p") or "")
    if m:
        return int(m.group(1))
    c = row.get("hgvs_c") or ""
    m = re.search(r"c\.(\d+)", c)
    if m:
        return (int(m.group(1)) - 1) // 3 + 1
    if "c.-" in c:
        return 0
    if "c.*" in c:
        return 10 ** 9
    return None


def _quality_flags(rows: list[dict]) -> list[str]:
    return sorted({f for r in rows for f in (r.get("quality_flags") or [])})


def _treatable_card(spec: dict, kind: str, variants: list[str], srcs: list[dict]) -> dict:
    """The one card a state prints. kind: affected | carrier | caution. Affected is INDICATED and clinician-directed: no dose, no cost."""
    tpl = load_safety()["treatable"]
    g = spec["gene"]
    if kind == "affected":
        name, tier, decision, body = spec["affected_name"], "indicated", DECISION_INDICATED, spec["affected_text"]
        text = " ".join([_fill(tpl["affected_lead"], spec), body, _fill(tpl["affected_tail"], spec)])
    elif kind == "carrier":
        name, tier, decision = _fill(tpl["carrier_name"], spec), "informational", DECISION_CARRIER
        text = " ".join([_fill(tpl["carrier_lead"], spec), spec.get("carrier_text", ""), _fill(tpl["carrier_tail"], spec)])
    else:
        name, tier, decision = _fill(tpl["caution_name"], spec), "caution", DECISION_CAUTION
        text = " ".join([_fill(tpl["caution_lead"], spec), spec.get("caution_text", "")])
    card = _card(name, decision, spec["evidence_tier"], " ".join(text.split()), srcs, gene=g, tier=tier, variants=variants,
                 category=tpl["category"])
    card.update({"condition": spec["condition"], "inheritance": spec["inheritance"], "treatable_layer": True,
                 "clinician_directed": kind == "affected", "treatment": spec.get("treatment", "") if kind == "affected" else ""})
    return card


def _assess_treatable(gene: str, spec: dict, extra: dict | None, assay: str) -> dict:
    """One autosomal-recessive gene whose condition a vitamin or cofactor treats. The reading states:
    affected (two pathogenic copies) -> TRIGGERED, an indicated card, the genotype product it replaces withheld;
    carrier (one copy)               -> NOT_TRIGGERED, reading 'carrier', a reproductive note, nothing withheld;
    unresolved (unphased pair, limited review, poor call quality) -> CAUTION, a caution card, nothing withheld;
    unread (chip, no record, thin coverage, no readable genotype) -> REFUSED, never clear."""
    meta = {"group": "treatable", "condition": spec["condition"], "inheritance": spec["inheritance"]}
    if not extra or not extra.get("available") or gene not in (extra.get("genes") or {}):
        return _state(gene, REFUSED, _unavailable_reason(extra, assay), reading="refused", **meta)
    gr = extra["genes"][gene]
    cond = (extra.get("conditions") or {}).get(spec["condition_id"]) or {}
    note = cond.get("coverage_note", "")
    rows = [r for r in _rows(gr) if _trait_ok({"trait_any": spec.get("trait_any"), "trait_unspecified": bool(spec.get("trait_unspecified", True))}, r)]
    # A variant past the last residue of the region the disease needs (CUBN after the B12-binding domain: chronic benign proteinuria, not
    # Imerslund-Grasbeck syndrome) is a finding about another phenotype and is not counted as a copy of this one.
    pmax = spec.get("max_protein_position")
    beyond = [r for r in rows if pmax and (protein_position(r) or 0) > pmax and (r["pathogenic"] or _loose(r))]
    rows = [r for r in rows if r not in beyond]
    beyond_text = _fill(spec.get("beyond_text", ""), spec) if beyond else ""
    strict = [r for r in rows if r["pathogenic"]]
    # Limited review means a pathogenic or likely pathogenic classification with fewer than 2 stars. A ClinVar "conflicting" record that merely
    # includes one such submission is not counted here: sixteen genes are screened, and the most common benign polymorphisms (VDR FokI) carry one.
    loose = strict + [r for r in rows if r.get("plp_limited_review") and not r["pathogenic"]]
    reading, used = allele_reading(strict)
    srcs = _src(*spec["sources"])
    tpl = load_safety()["treatable"]

    def st(state, why, rd, vs=(), cards=(), blocks=(), **kw):
        reasons = {b: [_fill(spec["withheld_reason"], spec)] for b in blocks}
        why = " ".join(x for x in (why, beyond_text) if x)
        return _state(gene, state, why, cards=cards, blocks=blocks, variants=vs, source="gene_detection", sources=srcs, reading=rd,
                      block_reasons=reasons, coverage_note=note, **meta, **kw)

    if reading == "zygosity_unknown":
        return st(REFUSED, _fill(tpl["why_zygosity_unknown"], spec), "refused", _variant_text(used))
    if reading == "biallelic":
        vs = _variant_text(used)
        flags = _quality_flags(used)
        if flags:
            why = _fill(tpl["why_quality"], spec).replace("{flags}", "; ".join(flags))
            return st(CAUTION, why, "quality", vs, [_treatable_card({**spec, "caution_text": why}, "caution", vs, srcs)])
        return st(TRIGGERED, _fill(tpl["why_affected"], spec), "biallelic", vs, [_treatable_card(spec, "affected", vs, srcs)],
                  blocks=tuple(spec.get("blocks", ())))
    if reading == "phase_unresolved":
        vs = _variant_text(used)
        why = _fill(tpl["why_unphased"], spec)
        return st(CAUTION, why, "phase_unresolved", vs, [_treatable_card({**spec, "caution_text": why}, "caution", vs, srcs)])
    lread, lused = allele_reading(loose)
    if lread in ("biallelic", "phase_unresolved") and len(lused) > len(used):
        vs = _variant_text(lused)
        why = _fill(tpl["why_limited_review"], spec)
        return st(CAUTION, why, "limited_review", vs, [_treatable_card({**spec, "caution_text": why}, "caution", vs, srcs)])
    if reading == "monoallelic":
        vs = _variant_text(used)
        why = " ".join([_fill(tpl["why_carrier"], spec), note]).strip()
        return st(NOT_TRIGGERED, why, "carrier", vs, [_treatable_card(spec, "carrier", vs, srcs)])
    if beyond:
        return st(NOT_TRIGGERED, "", "other_phenotype", _variant_text(beyond))
    if not gr["coverage"]["read"]:
        return st(REFUSED, _fill(tpl["why_no_records"], spec), "refused")
    if cond.get("status") == "not_assessed" or note:
        # the engine's own coverage verdict: no record, or too little of the coding exons covered at adequate depth (a thin-coverage note is set
        # even when a conflicting ClinVar record made the status "limited_review")
        return st(REFUSED, cond.get("not_assessed_reason") or note or _fill(tpl["why_not_assessed"], spec), "refused")
    return st(NOT_TRIGGERED, _not_triggered_why(cond, extra) if cond else extra.get("negative_note", ""), "none")


# ── the whole layer ────────────────────────────────────────────────────────────────────────────────────────────────────
def assess_supplement_safety(gene_detection_result: dict | None = None, safety_detection_result: dict | None = None,
                             carrier_result: Mapping[str, Any] | None = None, *, snps_df=None, assay: str = "UNKNOWN",
                             inferred_sex: str | None = None) -> dict:
    """One state per gene for CYP24A1, HFE, G6PD, BTD and the treatable-condition genes, the cards they produce and the product families
    they block (with the reason each state gives for its block)."""
    genes = {
        "CYP24A1": _assess_cyp24a1(safety_detection_result, assay),
        "HFE": _assess_hfe(gene_detection_result, carrier_result, snps_df, assay),
        "G6PD": _assess_g6pd(gene_detection_result, assay, inferred_sex),
        "BTD": _assess_btd(safety_detection_result, assay),
    }
    for g, spec in treatable_specs().items():
        genes[g] = _assess_treatable(g, spec, safety_detection_result, assay)
    blocks = sorted({b for s in genes.values() for b in s["blocks"]})
    reasons: dict[str, list[str]] = {}
    for s in genes.values():
        for b, rs in (s.get("block_reasons") or {}).items():
            for r in rs:
                if r not in reasons.setdefault(b, []):
                    reasons[b].append(r)
    cards = [c for s in genes.values() for c in s["cards"]]
    return {"genes": genes, "cards": cards, "blocks": blocks, "block_reasons": reasons,
            "n_refused": sum(s["state"] == REFUSED for s in genes.values()),
            "n_triggered": sum(s["state"] == TRIGGERED for s in genes.values())}
