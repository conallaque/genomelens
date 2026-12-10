# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report sections for polygenic scores, traits, biological and genetic age, PheWAS and Mendelian randomization.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from core.provenance_labels import CALCULATED_FROM_PUBLISHED, ESTIMATED, PUBLISHED
from report.components.html import (
    _CONF_LABELS,
    _confidence_badge,
    _esc,
    _th,
)
from report.components.provenance_label import label_html
from report.components.shared import (
    math,
    ordinal,
)

if TYPE_CHECKING:
    from wellness.contracts import BloodworkResult


def _headline_basis(result: dict) -> str:
    """What a score's card says about its reliability, carried into the headline sentence: "; Low confidence, 38% of variants". Nothing is dropped from the headline for being low confidence; it is labeled (the card's own label and coverage)."""
    conf = result.get("confidence")
    cov = (result.get("coverage") or {}).get("pct_callable")
    parts = ([_CONF_LABELS.get(str(conf).lower(), f"{conf} confidence")] if conf else []) + ([f"{cov}% of variants"] if cov is not None else [])
    return "; " + ", ".join(parts) if parts else ""


def _pmid_suffix(entry: dict) -> str:
    """" (PMID 26343387, 30309464)" after a panel's or trait's source, from the PubMed IDs its typed reference identifies (E-426); nothing when it identifies none."""
    ids = [str(i) for i in entry.get("pmids") or []]
    return f" ({'PMID ' if len(ids) == 1 else 'PMIDs '}{', '.join(_esc(i) for i in ids)})" if ids else ""


def _af_text(af) -> str:
    return f"{af:.0%}" if isinstance(af, int | float) else "—"


def _typed_sites_table(used: list[dict]) -> str:
    """The typed sites of a refused panel, open on the page (HV-24): rsID, gene, the risk allele, copies, per-allele odds ratio and frequency."""
    rows = "".join(f'<tr><td class="rsid-cell">{_esc(u.get("rsid", ""))}</td><td>{_esc(u.get("gene", ""))}</td><td>{_esc(u.get("effect_allele", ""))}</td>'
                   f'<td class="gt-cell">{_esc(u.get("genotype", ""))}</td><td>{u.get("dosage", 0)}</td><td>{math.exp(u.get("log_or", 0.0)):.2f}</td>'
                   f'<td>{_af_text(u.get("af"))}</td></tr>' for u in used)
    return ('<div class="tbl-wrap"><table class="snp-tbl"><thead><tr><th>rsID</th><th>Gene</th><th>Effect allele</th><th>Your genotype</th><th>Copies</th>'
            f'<th>Per-allele OR</th><th>Effect-allele freq</th></tr></thead><tbody>{rows}</tbody></table></div>')


def _prs_refused_html(result: dict, panel: dict) -> str:
    """What a refused curated panel still holds (HV-24): the sites that were typed, and the z and percentile they give, flagged; on a variants-only callset the sites alone, because a score there would measure ascertainment."""
    used = result.get("used") or []
    if not used:
        return ""
    src = f'{panel.get("reference", "")}{_pmid_suffix(panel)}'
    out = _typed_sites_table(used)
    if result.get("ascertainment_biased"):
        return out + ('<div class="prs-ref">Only sites carrying an alternate allele are recorded in this callset, so no percentile is computed from them: '
                      'it would measure which sites were recorded, not your polygenic burden.</div>')
    pe = result.get("partial_estimate")
    if pe:
        out += _estimate_block(f' Percentile about <strong>{_pct_text(pe["percentile"])}</strong> (z {pe["z"]:+.2f}) from {_esc(pe["basis"])}. '
                               'Not clinically supported; not in any tier, headline or total.', src)
    return out


def _reconciliation_html(rec: dict | None) -> str:
    """The comparison of the curated panel and the PGS Catalog score for one condition (HV-25), on both cards."""
    if not rec:
        return ""
    a = f'the curated panel ({_pct_text(rec["curated_percentile"])} percentile, {_esc(rec.get("curated_tier") or "")})'
    b = f'the PGS Catalog score {_esc(rec.get("pgs_id", ""))} ({_pct_text(rec["catalog_percentile"])}, {_esc(rec.get("catalog_tier") or "")})'
    if rec.get("divergent"):
        body = (f' For {_esc(rec["condition"])}, {a} and {b} disagree by {rec["percentile_gap"]:.0f} percentile points: they use different variants, cohorts and coverage, '
                'and neither is validated for you.')
    else:
        body = f' For {_esc(rec["condition"])}, {a} and {b} agree within {rec["percentile_gap"]:.0f} percentile points.'
    return _estimate_block(body, "the two scores' own sources, on their cards")


def _prs_audit_html(result: dict) -> str:
    """The audit values a computed curated card holds (HV-47): the calibration's own regression cross-check, the European model's z, and why each untyped locus is untyped."""
    out = ""
    cal = result.get("calibration") or {}
    rc = cal.get("regression_check") if cal.get("applied") else None
    if rc:
        agree = "yes" if rc.get("agrees_within_15_points") else "no"
        out += (f'<div class="prs-ref">Cross-check: a regression on ancestry components gives the {_pct_text(rc["percentile"])} percentile (z {rc["z"]:+.2f}); '
                f'within 15 points of the rank above: {agree} (Khera 2019; Khan 2022). European-model z {result.get("z_eur_hwe", 0):+.2f}.</div>')
    missing = result.get("missing") or []
    if missing:
        gaps = int(result.get("n_sequencing_gaps") or 0)
        other = len(missing) - gaps
        parts = []
        if gaps:
            parts.append(f"{gaps} not sequenced by this genome")
        if other:
            parts.append(f"{other} read but not scored (the reason is listed with each)")
        out += f'<div class="prs-ref">Of the {len(missing)} untyped loci: {", ".join(parts)}.</div>'
    return out


def build_prs_html(prs: dict | None) -> str:
    if not prs or not prs.get("panels"):
        return ""

    panel_cards = ""
    for name, panel in prs["panels"].items():
        result = panel["result"]
        status = result.get("status")
        if status == "not_applicable":
            panel_cards += (
                f'<div class="prs-card prs-card-na">'
                f'<div class="prs-name">{_esc(name)}</div>'
                f'<div class="prs-na">{_esc(result["reason"])}</div>'
                f'</div>'
            )
            continue
        if status == "insufficient_data":
            panel_cards += (
                f'<div class="prs-card prs-card-na">'
                f'<div class="prs-name">{_esc(name)}</div>'
                f'{_confidence_badge(result.get("confidence", "none"))}'
                f'<div class="prs-na">{_esc(result["reason"])}</div>'
                f'{_prs_refused_html(result, panel)}'
                f'</div>'
            )
            continue
        tier = result["tier"]
        tier_class = result["tier_class"]
        pct = result["percentile"]
        z = result["z_score"]
        callability = result["callability"]
        confidence = result.get("confidence")
        conf_badge = _confidence_badge(confidence, result.get("confidence_note"))
        low_warn = ""
        if confidence == "low":
            low_warn = (
                '<div class="prs-lowconf">⚠️ Low coverage — this percentile is '
                'unreliable and is shown for transparency only.</div>'
            )
        n_used = result.get("n_used", len(result["used"]))
        n_exp = result.get("n_expected", len(result["used"]) + len(result["missing"]))
        details = (
            f'<div class="prs-details">'
            f'<div><span class="prs-lab">Z-score:</span> <strong>{z:+.2f}</strong></div>'
            f'<div><span class="prs-lab">Percentile:</span> <strong>{pct:.0f}{_th(pct)}</strong></div>'
            f'<div><span class="prs-lab">Variants typed:</span> '
            f'{n_used}/{n_exp} '
            f'({callability}%)</div>'
            f'</div>'
        )
        # percentile track visual (0–100)
        track = (
            f'<div class="prs-track">'
            f'<div class="prs-track-fill" style="width:{pct}%"></div>'
            f'<div class="prs-track-pointer" style="left:{pct}%"></div>'
            f'</div>'
        )
        # Per-variant breakdown: which SNPs actually drove this score, with the
        # scored genotype, dosage, and published per-allele effect. All values
        # come straight from the panel definition + the sample's genotype —
        # nothing synthesized. Previously collapsed to a bare count.
        variants_detail = ""
        used = result.get("used", [])
        if used:
            vrows = ""
            for u in sorted(used, key=lambda x: -abs(x.get("log_or", 0.0))):
                lor = u.get("log_or", 0.0)
                orr = math.exp(lor)
                af = u.get("af")
                af_txt = f"{af:.0%}" if isinstance(af, int | float) else "—"
                vrows += (
                    f'<tr><td class="rsid-cell">'
                    f'<a href="https://www.ncbi.nlm.nih.gov/snp/{_esc(u.get("rsid",""))}" '
                    f'target="_blank" rel="noopener">{_esc(u.get("rsid",""))}</a></td>'
                    f'<td><strong>{_esc(u.get("gene",""))}</strong></td>'
                    f'<td>{_esc(u.get("effect_allele",""))}</td>'
                    f'<td class="gt-cell">{_esc(u.get("genotype",""))}</td>'
                    f'<td>{u.get("dosage",0)}</td>'
                    f'<td>{orr:.2f}</td>'
                    f'<td>{af_txt}</td></tr>'
                )
            missing = result.get("missing", [])
            missing_note = ""
            if missing:
                mnames = ", ".join(
                    _esc(m.get("rsid", "")) for m in missing[:20] if m.get("rsid")
                )
                extra = f" +{len(missing) - 20} more" if len(missing) > 20 else ""
                missing_note = (
                    f'<div class="prs-missing">{len(missing)} panel variant(s) '
                    f"not typed in this input: {mnames}{extra}. These are excluded "
                    f"from the score entirely (both the raw score and its expected "
                    f"mean/variance are computed over typed variants only), so a "
                    f"score built on fewer variants is a less complete estimate — "
                    f"see the coverage/confidence indicator above.</div>"
                )
            variants_detail = (
                f'<details class="prs-variants"><summary>Contributing variants '
                f"({len(used)})</summary>"
                f'<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>'
                f"<th>rsID</th><th>Gene</th><th>Effect allele</th>"
                f"<th>Your genotype</th><th>Copies</th><th>Per-allele OR</th>"
                f"<th>Effect-allele freq</th></tr></thead><tbody>{vrows}</tbody>"
                f"</table></div>{missing_note}</details>"
            )
        # WHAT THE PERCENTILE IS A PERCENTILE OF (X1): the ancestry calibration's rank among the reference people closest to this person, or the reason there is none and the European model's value instead
        cal = result.get("calibration")
        basis_note = ""
        if cal and cal.get("applied"):
            groups = ", ".join(f"{n} {g}" for g, n in list((cal.get("neighbor_groups") or {}).items())[:3])
            basis_note = (f'<div class="prs-ref">Ranked among the {cal["neighbors"]} people in the reference closest to you in ancestry ({_esc(groups)}). '
                          f'The same score read against a European model would be at the {result["percentile_eur_hwe"]:.0f}{_th(result["percentile_eur_hwe"])} percentile.</div>')
        elif cal:
            basis_note = f'<div class="prs-ref">Not calibrated for ancestry ({_esc(cal.get("reason", "no reason recorded"))}): this percentile is read against a European model.</div>'
        basis_note += _prs_audit_html(result) + _reconciliation_html(panel.get("reconciliation"))
        panel_cards += f"""
<div class="prs-card">
  <div class="prs-card-head">
    <div class="prs-name">{_esc(name)} <span class="prs-short">{_esc(panel.get("trait_short",""))}</span></div>
    <div class="prs-tier {tier_class}">{_esc(tier)}</div>
  </div>
  <div class="prs-desc">{_esc(panel["description"])}</div>
  {track}
  {conf_badge}
  {low_warn}
  {details}
  {basis_note}
  {variants_detail}
  <div class="prs-context">
    <strong>Population lifetime risk:</strong> {_esc(panel["population_lifetime_risk"])}<br>
    <strong>High-tier implication:</strong> {_esc(panel["high_tier_implication"])}
  </div>
  <div class="prs-ref"><em>Source: {_esc(panel["reference"])}{_pmid_suffix(panel)}</em></div>
</div>
"""

    headline = ""
    if prs.get("headline_findings"):
        items = "".join(
            f'<li><strong>{_esc(n)}</strong> — '
            f'<span class="prs-tier {p["result"]["tier_class"]}">'
            f'{_esc(p["result"]["tier"])}</span> '
            f'({ordinal(p["result"]["percentile"])} percentile{_esc(_headline_basis(p["result"]))})</li>'
            for n, p in prs["headline_findings"]
        )
        headline = (
            f'<div class="prs-headline">'
            f'<strong>Elevated / High polygenic findings:</strong>'
            f'<ul>{items}</ul></div>'
        )

    calibrated = any((p["result"].get("calibration") or {}).get("applied") for p in prs["panels"].values())
    scale = ("ranked among the people in a reference of unrelated 1000 Genomes samples who are closest to you in ancestry, and reported as a Z-score and percentile"
             if calibrated else
             "standardized against an expected Hardy-Weinberg distribution (European reference allele frequencies), and reported as a Z-score and percentile")
    ancestry_caveat = ("The percentile says where you stand among people of similar ancestry; the published effect sizes were mostly estimated in European-ancestry studies, so a score predicts "
                       "less well for other ancestries. " if calibrated else "Reference distribution is European — ancestry-mismatched interpretation is less reliable. ")
    return f"""
<section class="prs-section" id="polygenic-risk-scores">
<h2>Polygenic risk scores <span class="pro-pill">PRO</span></h2>
<p class="prs-intro">
Curated-variant polygenic risk scores derived from genome-wide significant,
replicated GWAS hits. Each score sums log(OR) across called variants, is
{scale}.
Tier classification: Low (&lt;5th) · Below Average (5–20th) · Average
(20–80th) · Elevated (80–95th) · High (≥95th).
</p>
<div class="prs-caveat">
<strong>Important caveats:</strong> these are <em>curated-variant</em> scores,
not full clinical-grade PGS (which use 10⁴–10⁶ SNPs). Effect magnitudes are
likely under-estimates of full PGS. {ancestry_caveat}Polygenic risk is one
input alongside family history, lifestyle, and established clinical risk
factors; not diagnostic.
</div>
{headline}
<div class="prs-grid">{panel_cards}</div>
</section>
"""


def build_traits_html(tr: dict | None) -> str:
    if not tr or not tr.get("predictions"):
        return ""
    cards = ""
    for t in tr["predictions"]:
        conf = t.get("confidence", "n/a")
        conf_class = f"conf-{conf}"
        not_tested_class = " trait-na" if conf == "n/a" else ""
        detail_html = ""
        if t.get("detail"):
            detail_html = f'<div class="trait-detail">{_esc(t["detail"])}</div>'
        if t.get("genotype_note"):
            detail_html += f'<div class="trait-detail">{_esc(t["genotype_note"])}</div>'
        if t.get("note"):
            detail_html += f'<div class="trait-detail">{_esc(t["note"])}</div>'
        cards += f"""
<div class="trait-card{not_tested_class}">
  <div class="trait-name">{_esc(t["trait"])}</div>
  <div class="trait-result">{_esc(t["result"])}</div>
  <div class="trait-evidence">{_esc(t.get("evidence",""))}</div>
  {detail_html}
  <div class="trait-conf {conf_class}">Confidence: {_esc(conf)}</div>
</div>
"""
    return f"""
<section class="traits-section" id="trait-predictions">
<h2>Trait predictions <span class="pro-pill">PRO</span></h2>
<p class="traits-intro">
Concrete genotype-based predictions for observable traits — not disease
risk. Confidence reflects both genotype clarity and the strength of the
genotype→phenotype link in the literature.
</p>
<div class="traits-grid">{cards}</div>
</section>
"""


#: The project's four provenance labels (2026-11-29: "visible but marked as computed but not based on published data if thats the case"). Lane A is putting the shared vocabulary in one module; these are its words.
def _estimate_block(body: str, source: str = "", label: str = CALCULATED_FROM_PUBLISHED) -> str:
    """One calculated value shown beside its flag (the project's 2026-11-29 rules): its provenance label (`core.provenance_labels`, rendered by `report.components.provenance_label`) and the
    sentence that says what it is, readable without hover, with its source or basis in small text."""
    return f'<div class="prs-estimate">{label_html(label, source or None)}{body}</div>'


def _pct_text(p: float) -> str:
    """A percentile in words; under 1 or over 99 it says so rather than printing "0th" or "100th" for a rank that is not at the edge."""
    if p < 1:
        return "below the 1st"
    if p > 99:
        return "above the 99th"
    return f"{p:.0f}{_th(p)}"


def _null_basis_html(result: dict) -> str:
    """Where a genome-wide score's z comes from when it is calibrated on real genomes (RC7): the 1000 Genomes EUR spread, its ancestry
    scope, and the independence z it replaces."""
    nb = result.get("null_basis")
    if not nb:
        return ""
    zi = result.get("z_independence")
    # the badge is the closed vocabulary's own label; the distribution and its size are its basis (core.provenance_labels)
    basis = f"1000G EUR empirical distribution, n={nb.get('n_genomes', 0)}"
    return (f'<div class="prs-estimate">{label_html(CALCULATED_FROM_PUBLISHED, basis)} '
            f'The spread of this score among {nb.get("n_genomes", 0):,} 1000 Genomes European genomes (SD {nb["sd"]:.4g}, '
            f'{nb.get("variants_matched") or 0:,} variants) sets the z and percentile. {_esc(nb.get("ancestry_scope", ""))}.'
            + (f' Without this calibration, summing the variants as if independent, the z would be {zi:+.2f}.' if zi is not None else "")
            + '</div>')


def _range_flags_html(result: dict) -> str:
    """A calculated score outside its reference range, printed with the reason (RC7 R-02, the author: "If it's calculated, it's not
    impossible"): the z and percentile above are shown as computed; this says what to weigh them against."""
    flags = result.get("range_flags") or []
    if not flags:
        return ""
    return "".join(f'<div class="prs-lowconf">{label_html(CALCULATED_FROM_PUBLISHED, None)} ⚠️ {_esc(f)}</div>' for f in flags)


def _z_text(z: float) -> str:
    """A z as calculated; beyond the reference range, flagged as such (RC7 D-A-403 / R-02; the author: every calculated value prints)."""
    from risk.pgs_quality import PGS_PLAUSIBLE_Z
    return f"z {z:+.2f}" if abs(z) <= PGS_PLAUSIBLE_Z else f"z {z:+.2f}, outside the ±{PGS_PLAUSIBLE_Z:g} reference range"


def _bracket_label(result: dict) -> str:
    """"Calculated from published data" only when every frequency in the null is published or a reference frequency; any placeholder
    makes it an estimate (RC7 D-A-403)."""
    srcs = result.get("frequency_sources") or {}
    if any("default" in str(k) for k in srcs):
        return f"{ESTIMATED} (placeholder allele frequency)"
    return CALCULATED_FROM_PUBLISHED


def _pgs_estimates_html(result: dict, panel: dict) -> str:
    """What a withheld expanded-PGS result still holds (HV-23, HV-42, HV-43): the bracket of a score withheld for informative missingness, the partial-coverage percentile, the keratoconus risk at it, and the population
    prior where nothing could be computed. Each is research tier, cited to the score's own paper, and none is a tier, a headline or a total."""
    cite = panel.get("citation") or ""
    cite = f"{panel.get('pgs_id', '')}: {cite}" if cite else str(panel.get("pgs_id", ""))
    out = ""
    br = result.get("bracket")
    if br:
        lo, hi = br["low"], br["high"]
        absent = max(br["total"] - br["n_found"], 0)
        out += _estimate_block(
            f' Percentile between <strong>{_pct_text(lo["percentile"])}</strong> ({_z_text(lo["z"])}) and <strong>{_pct_text(hi["percentile"])}</strong> ({_z_text(hi["z"])}). '
            f'The lower end scores the {absent:,} variants that were not found as zero copies of the effect allele; the upper end uses only the {br["n_found"]:,} that were found. '
            f'Carried dose is {br["dose_ratio"]:.2f} times what the allele frequencies predict (a score above {br["gate"]:g} is withheld). Not clinically supported; not in any tier, headline or total.', cite,
            _bracket_label(result))
    pe = result.get("partial_estimate")
    if pe:
        out += _estimate_block(
            f' Percentile about <strong>{_pct_text(pe["percentile"])}</strong> ({_z_text(pe["z"])}) from the {pe.get("n_used") or 0:,} of {pe.get("total") or 0:,} variants that could be read ({pe.get("pct_callable", 0):g}%): '
            f'{_esc(pe["basis"])}. Not clinically supported; not in any tier, headline or total.', cite, _bracket_label(result))
    par = result.get("partial_absolute_risk")
    if par:
        out += _estimate_block(
            f' At that percentile the absolute lifetime risk would be <strong>{par["lifetime_risk"] * 100:.2f}%</strong>, calibrated to the population prevalence (about 1 in {par["one_in"]:,}; {par["relative_to_average"]:.1f} times the population prevalence; {_esc(par["validated_in"])}). '
            f'{_esc(par.get("estimand_note", ""))} Not priced; not in any total.', cite, ESTIMATED)
    pp = result.get("population_prior")
    if pp:
        need = panel.get("min_coverage_pct")
        why = f"your score could not be computed ({result.get('coverage', {}).get('pct_callable', 0):g}% of loci read" + (f"; {need}% needed)" if need else ")")
        out += _estimate_block(
            f' Population prevalence about <strong>{pp["lifetime_risk"] * 100:.2f}%</strong> ({pp["lifetime_risk"] * 1000:.2f} per 1,000; 1 in {pp["one_in"]:,}; published range {pp["low"] * 100:.2f}% to {pp["high"] * 100:.2f}%; {_esc(pp["validated_in"])}), shown because {why}. '
            f'This is the population figure, not yours. {_esc(pp.get("estimand_note", ""))} Not priced.', pp.get("source", ""), PUBLISHED)
    return out


def _pgs_audit_html(result: dict) -> str:
    """The audit values a computed expanded-PGS card holds (HV-48): how close the score sat to the informative-missingness gate, and where the variants' frequencies came from."""
    out = ""
    ratio, gate = result.get("dose_ratio"), result.get("missingness_gate")
    if ratio is not None:
        out += (f'<div><span class="prs-lab">Carried dose:</span> {ratio:.2f} times the frequency prediction'
                + (f' (a score above {gate:g} is withheld)' if gate else "") + '</div>')
    prov = result.get("af_provenance") or {}
    if prov:
        parts = ", ".join(f"{n:,} from {_esc(src)}" for src, n in sorted(prov.items(), key=lambda kv: -kv[1]))
        out += f'<div><span class="prs-lab">Allele frequencies:</span> {parts}</div>'
    return out


def _pgs_used_fold(result: dict) -> str:
    used = result.get("used") or []
    if not used:
        return ""
    rows = "".join(f'<tr><td class="rsid-cell">{_esc(u.get("rsid", ""))}</td><td>{u.get("dose", "")}</td><td>{u.get("weight", 0):+.4f}</td><td>{_esc(u.get("source", ""))}</td></tr>' for u in used)
    more = result.get("n_variants_used", len(used))
    note = f" The first {len(used):,} of {more:,} are listed." if more > len(used) else ""
    return (f'<details class="prs-variants"><summary>Variants used ({more:,})</summary><div class="tbl-wrap"><table class="snp-tbl"><thead><tr><th>rsID</th><th>Copies of the effect allele</th>'
            f'<th>Weight</th><th>Source</th></tr></thead><tbody>{rows}</tbody></table></div><div class="prs-ref">{note}</div></details>')


def build_expanded_pgs_html(epgs: dict | None) -> str:
    if not epgs:
        return ""
    if not epgs.get("available"):
        return (
            '<section class="epgs-section" id="expanded-pgs">'
            '<h2>Expanded polygenic risk scores (PGS Catalog) <span class="pro-pill">V3</span></h2>'
            f'<div class="epgs-warn">{_esc(epgs.get("reason","Not available"))}</div>'
            '</section>'
        )
    cards = ""
    for slug, panel in epgs.get("panels", {}).items():
        result = panel.get("result", {})
        status = result.get("status")
        if status == "computed":
            tier = result["tier"]
            tier_cls = result["tier_class"]
            pct = result["percentile"]
            cov = result.get("coverage", {})
            confidence = result.get("confidence")
            conf_badge = _confidence_badge(confidence, result.get("confidence_note"))
            low_warn = ""
            if confidence == "low":
                low_warn = (
                    f'<div class="prs-lowconf">⚠️ Only '
                    f'{cov.get("pct_callable",0)}% of the scoring file is covered — '
                    'this percentile is unreliable and shown for transparency only.</div>'
                )
            cards += f"""
<div class="prs-card">
  <div class="prs-card-head">
    <div class="prs-name">{_esc(panel.get('label', slug))}
      <span class="prs-short">{_esc(panel.get('short',''))}</span></div>
    <div class="prs-tier {tier_cls}">{_esc(tier)}</div>
  </div>
  <div class="prs-track">
    <div class="prs-track-pointer" style="left:{pct}%"></div>
  </div>
  {conf_badge}
  {low_warn}
  {_range_flags_html(result)}
  {_null_basis_html(result)}
  <div class="prs-details">
    <div><span class="prs-lab">Percentile:</span> <strong>{pct:.0f}{_th(pct)}</strong></div>
    <div><span class="prs-lab">Z-score:</span> <strong>{result.get('z_score', 0):+.2f}</strong>{
      f' <span style="color:#8a94a3;font-size:.9em">(raw {result["raw_score"]:.3f} '
      f'vs expected {result["expected_mean"]:.3f})</span>'
      if result.get("raw_score") is not None
      and result.get("expected_mean") is not None else ""}</div>
    <div><span class="prs-lab">Coverage:</span>
      <strong>{cov.get('pct_callable',0)}%</strong>
      ({cov.get('chip',0)} chip + {cov.get('imputed',0)} imputed / {cov.get('total',0)})</div>
    {_absolute_risk_html(result.get("absolute_risk"))}
    {_batch_estimates_html(panel, result, slug)}
    {_cancer_exposure_html(slug, result)}
    {f'<div><span class="prs-lab">Low-r² imputed used:</span> {cov.get("low_r2",0):,}</div>' if cov.get('low_r2') else ''}
    {f'<div><span class="prs-lab">Not covered:</span> {cov.get("missing",0):,}</div>' if cov.get('missing') else ''}
    {_pgs_audit_html(result)}
  </div>
  <div class="prs-context">
    <strong>Lifetime context:</strong> {_esc(panel.get('population_lifetime_risk','—'))}
  </div>
  {_reconciliation_html(panel.get("reconciliation"))}
  {_pgs_used_fold(result)}
  <div class="prs-ref"><em>{_esc(panel.get('pgs_id',''))}{(': ' + _esc(panel['citation'])) if panel.get('citation') else ''}</em></div>
</div>
"""
        elif status in ("insufficient_data", "not_downloaded", "not_applicable", "error"):
            reason = result.get("reason", "")
            # WHAT THE WITHHELD RESULT STILL HOLDS, beside the reason it was withheld (HV-23, HV-42, HV-43): flagged research-tier estimates, never a tier or a headline.
            cards += (
                f'<div class="prs-card prs-card-na">'
                f'<div class="prs-name">{_esc(panel.get("label", slug))}</div>'
                f'{_confidence_badge(result.get("confidence", "none"))}'
                f'<div class="prs-na">{_esc(reason)}</div>'
                f'{_pgs_estimates_html(result, panel)}</div>'
            )

    # Section-level headline: elevated/high panels (computed by the module but
    # previously only surfaced by the curated-PRS renderer, not here).
    headline_html = ""
    hf = epgs.get("headline_findings") or []
    if hf:
        items = "".join(
            f'<li><strong>{_esc(p.get("label", slug))}</strong> — '
            f'<span class="prs-tier {p["result"]["tier_class"]}">'
            f'{_esc(p["result"]["tier"])}</span> '
            f'({ordinal(p["result"]["percentile"])} percentile{_esc(_headline_basis(p["result"]))})</li>'
            for slug, p in hf
            if p.get("result", {}).get("tier_class")
        )
        if items:
            headline_html = (
                f'<div class="prs-headline"><strong>Elevated / High PGS '
                f"Catalog findings:</strong><ul>{items}</ul></div>"
            )
    return f"""
<section class="epgs-section" id="expanded-pgs">
<h2>Expanded polygenic risk scores <span class="pro-pill">V3</span> <span class="pro-pill">PGS Catalog</span></h2>
<p class="epgs-intro">
Polygenic risk scores using full <strong>PGS Catalog</strong> scoring files —
typically hundreds of thousands to millions of weighted SNPs per condition.
These are the same scores used in clinical-grade polygenic risk assessment.
Coverage depends on chip density and imputation: <em>chip + imputed / total</em>.
</p>
<div class="prs-caveat">
<strong>Informational use only — not diagnostic.</strong> A genotyping array
typically covers only a small fraction of a PGS Catalog scoring file, so any
percentile shown here is an approximation whose reliability is bounded by the
<em>coverage</em> stat on each card. Scores flagged <em>low confidence</em>
were computed on too few variants to interpret.
<strong>A percentile is a rank, not a probability.</strong> For low-base-rate
conditions — e.g. schizophrenia (~1% lifetime) — even a high percentile implies
only a small <em>absolute</em> risk: being in the top few percent of a ~1%
condition still leaves the absolute risk in the low single digits. Read every
percentile against the "Lifetime context" figure on its card. Polygenic risk is
one input alongside family history, lifestyle, and clinical risk factors;
confirm anything actionable with a clinician.
</div>
{headline_html}
<div class="prs-grid">{cards}</div>
</section>
"""


def _batch_estimates_html(panel: dict, result: dict, slug: str = "") -> str:
    """An RC8 condition's labeled absolute risk at the calibrated z, and the test that would act on it at its CMS price (risk.pgs_quality.finish_panel,
    risk/pgs_cardiometabolic.py). Both are shown, never in a total; the price is a clinical test price quoted beside the score. A cancer card prints its
    absolute risk in its own block (`_cancer_exposure_html`), so the risk line is left out there."""
    from risk.pgs_cancers import CANCER_CONDITIONS
    out = ""
    if panel.get("validation_note"):
        out += f'<div class="prs-lowconf">{_esc(panel["validation_note"])}; shown, kept out of the headline.</div>'
    ar = result.get("batch_absolute_risk") if slug not in CANCER_CONDITIONS else None
    if ar:
        out += (f'<div class="prs-estimate">{label_html(ar.get("label") or CALCULATED_FROM_PUBLISHED, ar["basis"])} '
                f'Estimated risk at this score: <strong>{ar["lifetime_risk"] * 100:.1f}%</strong> '
                f'(population baseline {ar["population_lifetime_risk"] * 100:.1f}%, as the basis states it). Not clinically supported; in no total.</div>')
    if panel.get("single_variant_note"):
        out += f'<div class="prs-na">{_esc(panel["single_variant_note"])}</div>'
    d = panel.get("decision")
    if d:
        source = f"CPT {d['cpt']}, {d['schedule']}"
        out += (f'<div class="prs-estimate">{label_html(PUBLISHED, source)} '
                f'The test that would check this: {_esc(d["test"])}, <strong>${float(d["usd"]):,.2f}</strong> '
                f'({int(d["year"])} Medicare national price).</div>')
    return out


def _absolute_risk_html(ar: dict | None) -> str:
    """The person's absolute lifetime risk beside a percentile, for a panel that supplies one (keratoconus, 2026-10-13)."""
    if not ar:
        return ""
    return (f'<div><span class="prs-lab">Absolute lifetime risk:</span> <strong>{ar["lifetime_risk"] * 100:.2f}%</strong>, calibrated to the population prevalence '
            f'(about 1 in {ar["one_in"]:,}; {ar["relative_to_average"]:.1f} times the population prevalence; {_esc(ar["validated_in"])})</div>'
            f'<div class="prs-na">{_esc(ar.get("estimand_note", ""))}</div>'
            f'<div class="prs-na">{_esc(ar["window_note"])}</div>')


def _note_html(f: dict) -> str:
    """The heterozygote sentence a two-class trait adds (project 2026-12-03), as its own line under the existing text."""
    n = f.get("genotype_note")
    return f'\n  <div style="color:#4a5560;line-height:1.5;font-size:.88em;margin-top:3px">{_esc(n)}</div>' if n else ""


def _cancer_exposure_html(slug: str, result: dict) -> str:
    """RC8 batch 2: a cancer score's absolute lifetime risk and the first-year treatment cost at stake, each labeled calculated from published figures and left out of every total; or which published input is missing.

    The risk figure comes from the batch's own calculation (`result["batch_absolute_risk"]`, from `risk.pgs_quality.finish_panel`) so there is one source of it, and this block is the only place a cancer card prints it (the
    batch's generic line leaves out every `CANCER_CONDITIONS` slug)."""
    from risk.pgs_cancers import (
        CANCER_CONDITIONS,
        COST_OF_ILLNESS_PRICE_YEAR,
        COST_OF_ILLNESS_SOURCE,
        COST_OF_ILLNESS_TABLE_2,
        exposure_note,
    )
    if slug not in CANCER_CONDITIONS:
        return ""
    ar = result.get("batch_absolute_risk")
    if not ar:
        note = exposure_note(slug)
        return f'<div class="prs-na">{_esc(note[0].upper() + note[1:])}.</div>' if note and result.get("z_score") is not None else ""
    risk = (f'<div><span class="prs-lab">Absolute lifetime risk:</span> <strong>{ar["lifetime_risk"] * 100:.2f}%</strong> '
            f'{label_html(ar.get("label") or CALCULATED_FROM_PUBLISHED)}</div><div class="prs-na">{_esc(ar["basis"])}</div>')
    row = COST_OF_ILLNESS_TABLE_2.get(slug)
    if row is None:
        return risk + '<div class="prs-na">No first-year treatment cost is published for this cancer in the cited source, so none is shown.</div>'
    cost = (row[0] + row[1]) * 1000.0
    basis = f"{ar['lifetime_risk'] * 100:.2f}% x ${cost:,.0f} in {COST_OF_ILLNESS_PRICE_YEAR} dollars; {COST_OF_ILLNESS_SOURCE}; a first-year cost, not a lifetime cost, in no total"
    return risk + (f'<div><span class="prs-lab">First-year treatment cost at stake:</span> <strong>${ar["lifetime_risk"] * cost:,.0f}</strong> '
                   f'{label_html(CALCULATED_FROM_PUBLISHED, basis)}</div>')


def build_polygenic_traits_html(pt: dict | None) -> str:
    """Trait genetics — genotype-level single-variant calls + explicit no-score
    handling for polygenic/fraught traits."""
    if not pt or not pt.get("available"):
        return ""

    conf_color = {"high": "#1a7f37", "moderate": "#2b5f8e", "low": "#8a94a3"}

    domain_html = ""
    for cat in pt.get("categories", []):
        cards = ""
        for f in pt["by_category"].get(cat, []):
            cc = conf_color.get(f["confidence"], "#8a94a3")
            cards += f"""
<div style="border:1px solid #e3e7ec;border-radius:8px;padding:11px 13px;background:#fff;break-inside:avoid">
  <div style="display:flex;justify-content:space-between;gap:8px;align-items:baseline;flex-wrap:wrap">
    <span style="font-weight:700">{_esc(f['trait'])}</span>
    <span style="font-size:.75em;color:{cc}">{_esc(f['confidence'])}</span>
  </div>
  <div style="font-weight:600;color:#12467a;margin:3px 0">{_esc(f['call'])}</div>
  <div style="color:#4a5560;line-height:1.5;font-size:.88em">{_esc(f['detail'])}</div>{_note_html(f)}
  <div style="font-size:.74em;color:#9aa4b0;margin-top:3px">
    genotype {_esc(f['genotype'])} · {_esc(f['gene'])} {_esc(f['rsid'])} · 📖 {_esc(f['citation'])}</div>
</div>"""
        domain_html += (f'<h3 style="margin:16px 0 6px">{_esc(cat)}</h3>'
                        f'<div style="display:grid;grid-template-columns:repeat(auto-fill,minmax(300px,1fr));gap:10px">{cards}</div>')

    # No-score polygenic section (structural honesty)
    notes_html = ""
    for n in pt.get("polygenic_notes", []):
        notes_html += f"""
<div style="border:1px solid #e3e7ec;border-left:4px solid #8a94a3;border-radius:8px;
     padding:12px 14px;margin:8px 0;background:#fafbfc">
  <div style="font-weight:700;color:#41505f">{_esc(n['trait'])} — <span style="color:#b3261e">no score given</span></div>
  <div style="color:#4a5560;line-height:1.55;font-size:.9em;margin-top:4px">{_esc(n['why_no_number'])}</div>
  <div style="color:#2b5f8e;line-height:1.55;font-size:.9em;margin-top:4px"><strong>Honest take:</strong> {_esc(n['honest_statement'])}</div>
</div>"""

    return f"""
<section class="polygenic-traits-section" id="polygenic-traits">
<h2>Trait genetics <span class="pro-pill">V6.16</span></h2>
<p class="anc-intro">
Genotype-level trait calls for traits where a <em>single variant</em> genuinely
carries signal — taste, smell, hair, eye color, chronotype. {pt['n_findings']}
calls below. This section computes no polygenic percentile: multi-variant scores
are in the biomarker profile and trait predictions (small-panel marker scores)
and in the PGS Catalog section (full scoring files).
</p>
{domain_html}
<h3 style="margin:18px 0 6px">What the small-panel figures can and cannot say</h3>
<p style="color:#5b6673;font-size:.9em">Height is too polygenic to call from a
chip; cognition and personality PGS explain only a few percent of variance and
are socially fraught. For these, an explanation replaces a fabricated score —
a hard design limit, not a caveat.</p>
{notes_html}
<div class="anc-caveat" style="margin-top:12px">{_esc(pt.get('methodology_note',''))}</div>
</section>
"""


def build_biological_age_html(bloodwork_result: BloodworkResult | None) -> str:
    """Phenotypic age for the main report.

    WHY THIS IS NOT A GENOMIC RESULT. Levine PhenoAge is computed from nine
    clinical biomarkers plus chronological age. It is not derived from the
    germline genome, and it can appear in a report beside genomic findings
    without becoming one. The heading and the note say so, because a
    "biological age" printed among DNA results invites exactly that reading.

    Absent labs produce an explanatory panel rather than silence: a section
    that simply disappears is indistinguishable from a feature that was
    removed, which is how this metric came to look broken.
    """
    adv = (((bloodwork_result or {}).get("clinical") or {})
           .get("advanced") or {})
    bio = adv.get("biological_age") or {}
    pa = bio.get("phenoage")
    if pa is None:
        gap = adv.get("biological_age_unavailable") or {}
        missing = gap.get("missing") or []
        if missing:
            # Name the gap. "Not calculated" alone is why this looked removed
            # rather than one lab short.
            detail = (f'It requires all ten inputs; missing: '
                      f'<strong>{_esc(", ".join(missing))}</strong>. Add these '
                      f'to your lab file and it will be calculated.')
        else:
            detail = ('Supply measured labs with <code>--bloodwork</code> to '
                      'calculate it.')
        model_id = BIOAGE_MODEL_ID
        return f"""
<section class="bioage-section" id="biological-age"
         data-model-id="{model_id}" data-model-state="unavailable">
<h2>Phenotypic age</h2>
<p class="muted">Not calculated for this run. Phenotypic age is derived from
nine clinical biomarkers &mdash; albumin, creatinine, glucose, hs-CRP,
lymphocyte&nbsp;%, MCV, RDW, alkaline phosphatase and white blood cells &mdash;
together with chronological age. <strong>It cannot be derived from DNA.</strong>
{detail}</p>
</section>
"""
    chrono = bio.get("chronological")
    accel = bio.get("accel")
    mort = bio.get("mortality_10yr_pct")

    # accel = phenoage - chronological, so negative means phenotypically
    # younger. Stated in words as well as sign, because a bare "-19 yr" is
    # read both ways by different readers.
    if accel is None or chrono is None:
        delta = ""
    else:
        direction = "younger than" if accel < 0 else (
            "older than" if accel > 0 else "the same as")
        delta = (f'<div class="bioage-delta">{accel:+.1f} years '
                 f'&mdash; phenotypically {direction} chronological age '
                 f'({chrono:g})</div>')

    mort_html = (f'<div class="bioage-mort">Modeled 10-year all-cause '
                 f'mortality: {mort}%</div>' if mort is not None else "")

    model_id = BIOAGE_MODEL_ID
    return f"""
<section class="bioage-section" id="biological-age"
         data-model-id="{model_id}" data-model-state="calculated">
<h2>Phenotypic age</h2>
<div class="bioage-hero">
  <div class="bioage-value">{pa:.1f} <span class="bioage-unit">years</span></div>
  <div class="bioage-method">Levine PhenoAge (2018)</div>
  {delta}
  {mort_html}
</div>
<p class="muted">Calculated from nine measured clinical biomarkers plus
chronological age (Levine et&nbsp;al., <em>Aging</em> 2018,
doi:10.18632/aging.101414). This is a <strong>blood-derived</strong> measure
that predicts all-cause mortality better than chronological age alone. It is
<strong>not</strong> a genomic result and is not computed from your DNA, and it
is not a direct physical measurement of the body&rsquo;s age.</p>
</section>
"""


def build_phewas_html(p: dict | None) -> str:
    if not p:
        return ""
    by_cat = p.get("by_category", {})
    cats_html = ""
    for cat in sorted(by_cat.keys()):
        trait_names = by_cat[cat]
        rows = ""
        for tname in trait_names:
            t = p["traits"][tname]
            res = t["result"]
            if res["status"] != "ok":
                continue
            unit = t.get("unit", "")
            tier_cls = res["tier_class"]
            pct = res["percentile"]
            val = res.get("predicted_value")

            # Evidence behind the estimate: GWAS reference, the standardized
            # Z-score against the reference distribution, and the specific
            # variants that drove the score (rsID, effect allele, your dose,
            # published per-allele effect). All produced by phewas._score_trait.
            bits = []
            ref = t.get("reference")
            if t.get("source_note"):      # D-A-506: the cited GWAS does not report these variants
                bits.append(f'<div class="ph-ref"><em>Source of the variants:</em> {_esc(t["source_note"])}. Cited: {_esc(ref or "")}{_pmid_suffix(t)}</div>')
            elif ref:
                bits.append(f'<div class="ph-ref"><em>GWAS source:</em> {_esc(ref)}{_pmid_suffix(t)}</div>')
            z = res.get("z_score")
            if z is not None:
                bits.append(
                    f'<div class="ph-z"><em>Z-score:</em> {z:+.2f} '
                    f"(reference mean {t.get('mean','—')} {_esc(unit)}, "
                    f"SD {t.get('sd','—')})</div>"
                )
            uv = res.get("used_variants") or []
            if uv:
                vrows = "".join(
                    f'<tr><td class="rsid-cell">'
                    f'<a href="https://www.ncbi.nlm.nih.gov/snp/{_esc(u.get("rsid",""))}" '
                    f'target="_blank" rel="noopener">{_esc(u.get("rsid",""))}</a></td>'
                    f'<td>{_esc(u.get("effect_allele",""))}</td>'
                    f'<td>{u.get("dose",0)}</td>'
                    f'<td>{u.get("beta",0.0):+.3f}</td></tr>'
                    for u in uv
                )
                bits.append(
                    f'<div class="tbl-wrap"><table class="snp-tbl"><thead><tr>'
                    f"<th>rsID</th><th>Effect allele</th><th>Your copies</th>"
                    f"<th>Per-allele β</th></tr></thead><tbody>{vrows}</tbody>"
                    f"</table></div>"
                )
            miss = res.get("missing_variants") or []
            if miss:
                mtxt = ", ".join(_esc(m) for m in miss[:20])
                extra = f" +{len(miss) - 20} more" if len(miss) > 20 else ""
                bits.append(
                    f'<div class="ph-missing">{len(miss)} panel SNP(s) not typed '
                    f"(excluded from the score): {mtxt}{extra}.</div>"
                )
            detail = ""
            if bits:
                detail = (
                    f'<details class="ph-detail"><summary>Evidence &amp; '
                    f'contributing variants</summary>{"".join(bits)}</details>'
                )

            # Variance the panel explains of the ACTUAL trait, and the honest
            # trait-prediction percentile (regresses to the mean as the panel weakens).
            r2 = res.get("variance_explained_pct", 0.0)
            signal = res.get("signal_strength", "negligible")
            trait_pct = res.get("trait_percentile", 50.0)
            r2_cls = ("sig-modest" if signal == "modest"
                      else "sig-weak" if signal == "weak" else "sig-negligible")
            explains_cell = (f'<span class="{r2_cls}">{r2:.2f}%</span>'
                             + ('' if signal != "negligible"
                                else '<br><span style="font-size:.8em;color:var(--ora)">'
                                     'marker only — not a trait measurement</span>'))
            rows += (
                f'<tr>'
                f'<td>{_esc(tname)}{detail}</td>'
                f'<td><span class="prs-tier {tier_cls}">{_esc(res["tier"])}</span></td>'
                f'<td>{pct:.0f}{_th(pct)}</td>'
                f'<td>{explains_cell}</td>'
                f'<td class="gt-cell">{val} {_esc(unit)} '
                f'<span style="color:#8a94a3">(~{ordinal(trait_pct)})</span></td>'
                f'<td>{res["n_used"]}/{res["n_total"]}</td>'
                f'</tr>'
            )
        if not rows:
            continue
        cats_html += f"""
<details class="phewas-cat" open>
  <summary><span class="phewas-cat-name">{_esc(cat)}</span>
    <span class="phewas-cat-count">{(_n := len([t for t in trait_names if p['traits'][t]['result']['status']=='ok']))} trait{'' if _n == 1 else 's'}</span></summary>
  <div class="tbl-wrap">
  <table class="snp-tbl">
    <thead><tr><th>Trait</th><th>Marker-score tier</th><th>Marker-score %ile</th>
      <th>Explains (of real trait)</th><th>Predicted value (trait %ile)</th>
      <th>Coverage</th></tr></thead>
    <tbody>{rows}</tbody>
  </table></div>
</details>
"""

    headline_html = ""
    if p.get("headline"):
        def _hl_item(h):
            # Pull R² for this trait so an extreme MARKER score can't read as an
            # extreme TRAIT value (e.g. "99th percentile brain volume" from a single
            # SNP explaining 0.1% of it).
            res = (p.get("traits", {}).get(h["trait"], {}) or {}).get("result", {})
            r2 = res.get("variance_explained_pct")
            r2_txt = (f' · explains only {r2:.2f}% of the actual trait'
                      if r2 is not None and r2 < 5 else '')
            return (
                f'<li><strong>{_esc(h["trait"])}</strong> — '
                f'high genetic-marker score ({ordinal(h["percentile"])} percentile on the '
                f'marker panel{r2_txt})</li>')
        items = "".join(_hl_item(h) for h in p["headline"][:15])
        more = len(p["headline"]) - 15
        if more > 0:
            items += f"<li>and {more} more, each in its category table below</li>"
        headline_html = (
            f'<div class="phewas-headline"><strong>Notable marker-score extremes '
            f'(genotype ranks, not trait measurements):</strong> '
            f'{label_html(CALCULATED_FROM_PUBLISHED, "each score sums the published per-allele effects of its source (a GWAS, or the candidate-gene literature where a trait says so) over your typed variants")}'
            f'<ul>{items}</ul></div>')

    return f"""
<section class="phewas-section" id="phewas">
<h2>Predicted biomarker & trait profile <span class="pro-pill">V5</span></h2>
<p class="phewas-intro">
Phenome-wide scoring across {p['n_traits']} traits using curated GWAS effect
sizes — biomarkers (lipids, HbA1c, CRP, vitamin D, hormones), anthropometric,
hematological, behavioral. {p['n_scored']}/{p['n_traits']} traits had sufficient
SNP coverage to score.
</p>
<div class="phewas-intro" style="background:#fff8e6;border:1px solid #f0e0a8;border-radius:8px;padding:10px 14px;font-size:.88em;color:#3d3000">
<strong>How to read this — two different numbers.</strong> The <em>marker-score
percentile</em> is where your genotype ranks on each small SNP panel — a real fact
about which alleles you carry. The <em>"Explains"</em> column is how much of the
<em>actual</em> trait that panel accounts for; here it ranges from ~6% down to under
0.1%. So a high marker-score percentile does <strong>not</strong> mean a high value of
the real trait — e.g. a 99th-percentile brain-volume marker score comes from a single
variant that explains ~0.1% of actual brain size. The predicted-value column shows the
honest trait estimate (which regresses toward average precisely because these panels
are weak). These are genetic-propensity signals against a European reference, not
measurements, and not medical advice.
</div>
{headline_html}
{cats_html}
</section>
"""


def _mr_interval_html(f: dict) -> str:
    """The source's printed interval carried to the person's shift (inventory HV-32), labeled Derived from published; not a personal prediction interval."""
    from core import provenance_labels as _pl
    from report.components.provenance_label import label_html
    iv = f.get("outcome_relative_risk_interval")
    if not iv:
        return ""
    return (f' ({iv[0]:.2f} to {iv[1]:.2f}) '
            f'{label_html(_pl.DERIVED_FROM_PUBLISHED, "the source\'s own 95% interval carried to your predicted shift; not a personal prediction interval")}')


def _mr_score_html(f: dict) -> str:
    """The person's place on a withheld or unreadable entry's score, labeled; shown since the project's 2026-11-29 ruling (inventory HV-50), never as a relative risk."""
    from core import provenance_labels as _pl
    from report.components.provenance_label import label_html
    z = f.get("exposure_z")
    if not isinstance(z, int | float):
        return ""
    shift = f.get("exposure_shift_sd")
    shift_txt = f"; predicted shift in the exposure itself <strong>{shift:+.2f}</strong> SD" if isinstance(shift, int | float) else ""
    return (f'<div class="mr-explain">Your place on this entry\'s genetic score: <strong>{z:+.2f}</strong> SD of the score ({ordinal(f["exposure_percentile"])} pct){shift_txt}; '
            f'{f["n_used"]} SNP{"" if f["n_used"] == 1 else "s"} scored. '
            f'{label_html(_pl.CALCULATED_FROM_PUBLISHED, "this entry\'s variants and their published weights, read in your genotype")}</div>')


def _mr_personal_html(f: dict) -> str:
    """What the source's own result gives THIS person for an entry the program does not project (inventory HV-31, 49, 63): a figure with its provenance label and basis in small text,
    or the plain reason there is none. It is never a relative risk the program stands behind: the entry stays withheld and feeds no row or total."""
    from report.components.provenance_label import label_html
    pp = f.get("personal_projection")
    if not pp:
        return ""
    if pp.get("kind") == "none":
        return f'<div class="mr-explain">No figure for you: {_esc(pp["inability"])}</div>'

    def ci(lo, hi):
        return f' ({lo:.2f} to {hi:.2f})' if isinstance(lo, int | float) and isinstance(hi, int | float) else ""
    if pp["kind"] == "genotype":
        ref = " (the reference group)" if pp["rr"] == 1.0 and pp.get("rr_low") is None else ""
        return (f'<div class="mr-explain"><strong>For you:</strong> your {_esc(pp["rsid"])} genotype is {_esc(pp["genotype"])}: odds ratio <strong>{pp["rr"]:.2f}</strong>{ci(pp.get("rr_low"), pp.get("rr_high"))}{ref}. '
                f'{label_html(pp["label"], pp["basis"])} <small>{_esc(pp["scope"])}</small></div>')
    return (f'<div class="mr-explain"><strong>The source\'s result scaled to you (not a projection):</strong> RR ≈ <strong>{pp["rr"]:.2f}</strong>{ci(pp.get("rr_low"), pp.get("rr_high"))} '
            f'{label_html(pp["label"], pp["basis"])} <small>Shown beside the source\'s own result, not as a relative risk the program stands behind; it feeds no finding or total.</small></div>')


def _mr_burden_html(b: dict | None, burdens: dict) -> str:
    """This row's attributable burden over 10 years, labeled, with whether the economic findings carry it (inventory HV-67), or the plain reason
    there is none. An attributable burden, not an averted cost: rows of one outcome overlap; only the listed row's scenario value is a term of the
    labeled projected total, as before, and the others are in no total."""
    from core import provenance_labels as _pl
    from report.components.provenance_label import marked_html
    if not b:
        return ""
    if b.get("no_cost_row"):
        return (f'<div class="mr-explain">Attributable burden: not calculated, because the program has no cost-of-illness row for '
                f'{_esc(b["outcome"])}.</div>')
    kept = next((x for x in burdens.values() if x.get("kept") and x["outcome"] == b["outcome"]), None)
    if b.get("kept"):
        where = ("The economic findings list this row as the outcome's hypothetical figure; its scenario value is a term of the labeled projected "
                 "total, never the evidence headline.")
    elif kept is not None:
        where = (f"It overlaps the {kept['exposure']} row for {b['outcome']}, which the economic findings list; the two are not additive.")
    else:
        where = "The burden rounds to nothing at this relative risk, so no row for this outcome is listed in the economic findings."
    basis = (f"(RR - 1) x the 10-year baseline risk {b['baseline_10yr']:g} x a cost of illness of ${b['cost']:,.0f} and a QALY loss of "
             f"{b['qaly_loss']:g} ({b['src']}); an attributable burden, not an averted cost"
             + ("; not in the evidence headline" if b.get("kept") else "; in no total"))
    # the QALY loss from its unrounded terms: the row's two-decimal figure reads 0.00 for a small excess risk, a false zero
    body = (f'Attributable burden over 10 years: about <strong>${b["burden"]:,.0f}</strong> and {b["excess_risk"] * b["qaly_loss"]:.2g} QALY. '
            f'{_esc(where)}')
    return marked_html(_pl.CALCULATED_FROM_PUBLISHED, basis, body, style="margin:4px 0")


def build_mr_html(m: dict | None) -> str:
    if not m or not m.get("findings"):
        return ""
    items = ""
    sig = sorted(
        [f for f in m["findings"] if f["status"] == "ok"],
        key=lambda f: abs(f.get("outcome_shift_log_or") or 0),
        reverse=True,
    )
    # every computed row's attributable burden, and the one row per outcome the economic findings list (HV-67)
    from econ.totals.health_economics import mr_attributable_burdens
    burdens = mr_attributable_burdens(m)
    position = {id(f): i for i, f in enumerate(m["findings"])}
    for f in sig:
        rr = f["outcome_relative_risk"]
        rr_class = "tier-high" if rr > 1.20 else ("tier-low" if rr < 0.85 else "tier-average")
        pct = f["exposure_percentile"]
        # THE PROJECTION MULTIPLIES THE PUBLISHED EFFECT PER SD OF THE EXPOSURE BY THE SHIFT IN THE EXPOSURE YOUR ALLELES PREDICT (E-113), not by your z on the score (the score's own SD is
        # 0.05 to 0.2 of the exposure's): both are shown, and a result saved before E-113 has no shift to show
        shift = f.get("exposure_shift_sd")
        shift_html = (f'\n    <span>Predicted shift in the exposure itself: <strong>{shift:+.2f}</strong> SD</span>' if isinstance(shift, int | float) else "")
        pmid_html = f' (PMID {_esc(f["pmid"])})' if f.get("pmid") else ""
        items += f"""
<div class="mr-finding">
  <div class="mr-head">
    <span class="mr-exposure">{_esc(f["exposure"])}</span>
    <span class="mr-arrow">→</span>
    <span class="mr-outcome">{_esc(f["outcome"])}</span>
  </div>
  <div class="mr-stats">
    <span>Your place on the genetic score: <strong>{f["exposure_z"]:+.2f}</strong> SD of the score ({ordinal(pct)} pct)</span>{shift_html}
    <span>Causal projection: <span class="mr-rr {rr_class}">RR ≈ {rr}</span>{_mr_interval_html(f)}</span>
    <span class="mr-coverage">{f["n_used"]} SNP{'' if f["n_used"] == 1 else 's'} scored</span>
  </div>
  <div class="mr-explain">{_esc(f["explanation"])}</div>
  {_mr_burden_html(burdens.get(position[id(f)]), burdens)}
  <div class="mr-ref"><em>Source: {_esc(f["reference"])}{pmid_html} · MR β = {f["mr_beta"]:+.2f} {_esc(f["mr_unit"])}</em></div>
</div>
"""
    # A pair whose source does not support a projection is listed with what the source found and why no relative risk follows (E-114), and since 2026-11-29 with the person's own score and the figure
    # the source's result gives them, labeled (inventory HV-31, 49, 50, 59, 63); an entry whose variants could not be read is listed too (HV-59)
    held = ""
    for f in m["findings"]:
        # an entry whose variants could not be read vanished from the page with its source finding (inventory HV-59): it is listed here with what its source found and why there is no figure
        unreadable = f["status"] == "insufficient_data"
        if f["status"] != "projection_withheld" and not unreadable:
            continue
        pmid_html = f' (PMID {_esc(f["pmid"])})' if f.get("pmid") else ""
        found = f.get("source_finding") or f.get("explanation") or ""
        why = (f"none of this entry's {len(f.get('exposure_snps') or ())} variants could be read in your data" if unreadable else f["withheld_reason"])
        held += f"""
<div class="mr-finding">
  <div class="mr-head">
    <span class="mr-exposure">{_esc(f["exposure"])}</span>
    <span class="mr-arrow">→</span>
    <span class="mr-outcome">{_esc(f["outcome"])}</span>
  </div>
  <div class="mr-explain">What the source found: {_esc(found)}</div>
  {_mr_score_html(f)}
  {"" if unreadable and (f.get("personal_projection") or {}).get("kind") == "none" else _mr_personal_html(f)}
  <div class="mr-explain">Why the program does not project it: {_esc(why)}</div>
  <div class="mr-ref"><em>Source: {_esc(f["reference"])}{pmid_html}</em></div>
</div>
"""
    if held:
        held = f"""
<div class="mr-withheld">
<h3>Not projected by the program</h3>
<div class="mr-list">{held}</div>
</div>
"""
    return f"""
<section class="mr-section" id="mendelian-randomization">
<h2>Mendelian randomization — causal projections <span class="pro-pill">V5</span></h2>
<p class="mr-intro">
For key exposure → outcome pairs with published MR causal estimates,
we project the outcome shift implied by the shift in the exposure that your own alleles predict.
This is the "so what does this actually mean" layer — translating
single-trait findings into projected health implications.
</p>
<div class="mr-caveat-block">
<strong>Limitations:</strong> Population-level causal estimates may not map
one-to-one to individuals. MR assumes the instruments affect the outcome
only through the exposure. Educational only — not for clinical decisions.
</div>
<div class="mr-list">{items}</div>{held}
</section>
"""


def _ga_label_html(label: str | None, basis: str | None) -> str:
    """The provenance label and basis of the longevity years figure (D-A-512), or "" for a result that carries none."""
    if not label:
        return ""
    from report.components.provenance_label import label_html
    return label_html(label, basis)


def build_genetic_age_html(g: dict | None) -> str:
    if not g or not g.get("available"):
        return ""
    long_pct = g["longevity"]["percentile"]
    years = g.get("longevity_years_offset", 0)

    def _panel_meta(panel: dict) -> str:
        # Z-score + variant coverage as inner text. These panels are small (the
        # telomere proxy can be ≤2 variants), so coverage is essential honesty —
        # a percentile built on 1–2 SNPs is far weaker than the full panel.
        nu, nt = panel.get("n_used"), panel.get("n_total")
        z = panel.get("z")
        parts = []
        if z is not None:
            parts.append(f"Z {z:+.2f}")
        if nu is not None and nt:
            parts.append(f"{nu}/{nt} variants")
        return " · ".join(parts)

    def _meta_div(panel: dict) -> str:
        m = _panel_meta(panel)
        return f'<div class="ga-sub-meta">{m}</div>' if m else ""

    sub_blocks = ""
    if g.get("telomere"):
        sub_blocks += (
            f'<div class="ga-sub">'
            f'<div class="ga-sub-name">Telomere Length (genetic proxy)</div>'
            f'<div class="ga-sub-val">{ordinal(g["telomere"]["percentile"])} percentile</div>'
            f'{_meta_div(g["telomere"])}'
            f'</div>'
        )
    if g.get("skin_aging"):
        sub_blocks += (
            f'<div class="ga-sub">'
            f'<div class="ga-sub-name">Skin Aging</div>'
            f'<div class="ga-sub-val">{ordinal(g["skin_aging"]["percentile"])} percentile</div>'
            f'{_meta_div(g["skin_aging"])}'
            f'</div>'
        )
    return f"""
<section class="ga-section" id="genetic-age">
<h2>Genetic longevity profile <span class="pro-pill">V5</span></h2>
<div class="ga-headline">
  <div class="ga-headline-pct">{long_pct:.0f}<span class="ga-pct-th">{_th(long_pct)}</span></div>
  <div class="ga-headline-meta">
    <div>percentile genetic longevity</div>
    <div class="ga-years">{years:+.1f} years vs European mean</div>
    <div class="ga-sub-meta">{_ga_label_html(g.get("longevity_years_label"), g.get("longevity_years_basis"))} <small>{_esc(g.get("longevity_years_scope", ""))}</small></div>
    {_meta_div(g["longevity"])}
  </div>
</div>
<div class="ga-narr">{_esc(g.get("narrative",""))}</div>
<div class="ga-subs">{sub_blocks}</div>
{f'<div class="ga-sub-meta">{_esc(g["component_note"])}</div>' if g.get("component_note") else ""}
<div class="ga-disc">{_esc(g.get("disclaimer",""))}</div>
</section>
"""


#: The model the biological-age block renders. A constant rather than a
#: string literal in the markup, so the parity checker and the renderer
#: cannot drift on it.
BIOAGE_MODEL_ID = "levine-phenoage-2018"
