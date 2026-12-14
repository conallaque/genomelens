# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report section for runs of homozygosity.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from core.provenance_labels import CALCULATED_FROM_PUBLISHED
from report.components.html import (
    _esc,
)
from report.components.provenance_label import label_html
from report.components.shared import (
    render_ideogram_svg,
)


def _roh_empty_row(r: dict) -> str:
    """Empty table body. "None detected" is a result; "not assessed" is not.

    The same distinction the stat tiles make. An unassessed scan has no
    rows for the same reason it has no F_ROH -- the detector declined to
    run -- and saying "No ROH detected at default thresholds" there
    attributes the emptiness to the thresholds and the genome rather than
    to the refusal.
    """
    from risk.roh import was_assessed as _roh_was_assessed
    if not _roh_was_assessed(r):
        return ('<tr><td colspan="5">ROH was not assessed for this input, '
                'so there is nothing to list. This is not a statement that '
                'no runs exist.</td></tr>')
    return ('<tr><td colspan="5">No ROH detected at default '
            'thresholds.</td></tr>')


def _roh_stats_html(r: dict) -> str:
    """The four ROH tiles, or an explicit refusal in their place.

    NOT-ASSESSED MUST NOT RENDER AS A MEASURED ZERO. `risk/roh.py` refuses
    sequence callsets outright -- the array-tuned thresholds shred real
    segments at sequence density -- and returns `context_tier:
    "unavailable"`. It still has to carry `f_roh`, `n_runs` and the rest,
    because every consumer reads those keys and a missing one is a
    KeyError. So the numbers are present and meaningless.

    Rendered literally, that produced four confident tiles reading 0,
    0.0 Mb, 0.0000 and 0 / 0 / 0, with the refusal in prose underneath. A
    reader scanning the tiles takes F_ROH 0.0000 as "no consanguinity
    detected" when the truth is that it was never computed -- and this
    section feeds reproductive counseling. It is the same distinction the
    economics layer makes when it refuses to print $0 for an unresolved
    pathway: unresolved is not zero.
    """
    from risk.roh import was_assessed as _roh_was_assessed
    if not _roh_was_assessed(r):
        return (
            '<div class="roh-stats">'
            '<div class="roh-stat" style="flex:1">'
            '<div class="roh-n">Not assessed</div>'
            '<div class="roh-l">ROH was not computed for this input &mdash; '
            'this is not a measurement of zero</div></div>'
            '</div>')
    return (
        '<div class="roh-stats">'
        f'<div class="roh-stat"><div class="roh-n">{r["n_runs"]}</div>'
        '<div class="roh-l">Total ROH</div></div>'
        f'<div class="roh-stat"><div class="roh-n">{r["total_roh_mb"]:.1f} Mb</div>'
        '<div class="roh-l">Total ROH length</div></div>'
        f'<div class="roh-stat"><div class="roh-n">{r["f_roh"]:.4f}</div>'
        '<div class="roh-l">F_ROH coefficient</div></div>'
        f'<div class="roh-stat"><div class="roh-n">{r["n_short"]} / '
        f'{r["n_medium"]} / {r["n_long"]}</div>'
        '<div class="roh-l">Short / Med / Long</div></div>'
        + _roh_long_tile(r) +
        '</div>' + _roh_denominator_note(r))


def _roh_long_tile(r: dict) -> str:
    """The long-run F_ROH the context sentence is keyed on, beside the total (HV-26)."""
    if r.get("f_roh_long") is None:
        return ""
    return (f'<div class="roh-stat"><div class="roh-n">{r["f_roh_long"]:.4f}</div>'
            f'<div class="roh-l">Long runs (8 Mb and over): {r.get("long_roh_mb", 0):.1f} Mb; the context sentence reads this figure</div></div>')


def _roh_denominator_note(r: dict) -> str:
    """When chromosomes were skipped, F_ROH over the length actually scanned, beside the headline that divides by the whole autosome (HV-26, ruling b: the corrected value)."""
    scanned = r.get("scanned_autosomal_mb")
    if r.get("denominator_complete", True) or not scanned:
        return ""
    corrected = r["total_roh_mb"] / scanned
    skipped = ", ".join(str(c) for c in (r.get("skipped_variant_only") or (r.get("parameters") or {}).get("skipped_variant_only") or []))
    return (f'<div class="roh-context">{label_html(CALCULATED_FROM_PUBLISHED, "the run lengths found divided by the autosomal length scanned; the thresholds are listed below")} '
            f'F_ROH over the {scanned:,.0f} Mb that were scanned: <strong>{corrected:.4f}</strong>. The figure in the tile divides by the whole autosome and understates it, because '
            f'{("chromosomes " + _esc(skipped) + " were") if skipped else "some chromosomes were"} not scanned (a variant-only record there cannot show homozygosity).</div>')


def _roh_disease_runs_html(runs: list[dict]) -> str:
    """The runs that overlap a disease-relevant gene, in an open table above the full list (HV-37): the part of the table that matters is readable in the PDF too."""
    hits = [x for x in runs if x.get("disease_genes")]
    if not hits:
        return ""
    rows = "".join(
        f'<tr><td>chr{_esc(x["chrom"])}</td><td>{x["start_bp"] / 1e6:.1f}-{x["end_bp"] / 1e6:.1f} Mb</td><td>{x["length_mb"]:.2f} Mb</td>'
        f'<td>{", ".join(_esc(g["gene"]) + " (" + _esc(g["condition"]) + ")" for g in x["disease_genes"])}</td></tr>'
        for x in sorted(hits, key=lambda x: -x["length_mb"]))
    return ('<div class="roh-disease-runs"><strong>Runs that overlap a disease-relevant gene</strong>'
            '<div class="tbl-wrap"><table class="snp-tbl"><thead><tr><th>Chr</th><th>Position</th><th>Length</th><th>Genes (condition)</th></tr></thead>'
            f'<tbody>{rows}</tbody></table></div></div>')


def _roh_value_html(r: dict) -> str:
    """The ROH finding's labeled hypothetical value (decision D-036) with every input behind it (D-037), the same
    figures the economics page shows."""
    from econ.voi.value_of_information import assess_carrier_panel_prior
    from report.pages.economics.voi import _usd, roh_value_details_html
    val = (assess_carrier_panel_prior(r) or {}).get("valuation") or {}
    if not val:
        return ""
    lo, hi = val["roh_value_range"]
    what = ("the population average, because ROH was not assessed for this input"
            if not val["assessed"] else f"for the '{_esc(val['tier'])}' tier")
    zero = " (a modeled zero: it adds nothing to the case, by the model's own tiers)" if not val["roh_value"] else ""
    return (f'<div class="roh-context"><strong>Economic value:</strong> {_usd(val["roh_value"])} per couple{zero} '
            f'(range {_usd(lo)} to {_usd(hi)}), {what}: what this finding adds to the case for an expanded carrier panel '
            f'before a pregnancy; the expanded panel\'s own net value here is {_usd(val["panel_net"])}, after its extra '
            f'cost of {_usd(val["extra_panel_cost"])} per couple. <em>{_esc(val["label"])}</em>; {_esc(val["caveat"])}. '
            f'In no total.{roh_value_details_html(val)}</div>')


def _roh_relatedness_html(r: dict) -> str:
    """The carrier-panel decision revalued if a couple's own kinship equals the long-run F_ROH (`econ/pathways/reproductive/roh_relatedness_value.py`): conditional, labeled, a term of the
    calculated total and of no engine total. Shown only when the run identifies a condition or risk that bears on family planning (the caller's `family_planning`), and "" unless ROH was
    assessed over the whole autosome and long runs were found, so a report without them is unchanged."""
    from risk.roh import was_assessed as _roh_was_assessed
    f = float(r.get("f_roh_long") or 0.0)
    if not _roh_was_assessed(r) or f <= 0.0 or r.get("denominator_complete") is False:
        return ""
    from econ.pathways.reproductive import roh_relatedness_value as RV
    from report.pages.economics.voi import _usd
    v = RV.relatedness_value(f)
    q_lo, q_hi = v["qalys_gained_range"]
    n_lo, n_hi = v["net_usd_range"]
    m_lo, m_hi = v["multiplier_range"]
    cites = "; ".join(_esc(c) for c in v["citations"].values())
    return (f'<div class="roh-context"><strong>If a couple\'s own kinship equals this F_ROH ({f:.4f}):</strong> a child\'s inbreeding coefficient would be {f:.4f}, which raises the '
            f'expected yield of an expanded carrier panel over the guideline panel (CF and SMA) about {v["multiplier"]:.1f} times (range {m_lo:.1f} to {m_hi:.1f}). Per couple, '
            f'offering the expanded panel against the guideline panel is worth {v["qalys_gained"]:.4f} QALYs (range {q_lo:.4f} to {q_hi:.4f}) and a net {_usd(v["net_usd"])} '
            f'(range {_usd(n_lo)} to {_usd(n_hi)}), {_usd(v["net_added_over_unrelated_usd"])} more than for an unrelated couple. '
            f'<em>{_esc(v["label"])}</em>; an estimate, added to the calculated total and to no engine total. This F_ROH describes how related your own parents were; it does not show whether a partner is related to you, and the '
            f'chance of that is not modeled, so these figures are conditional. Range: {_esc(v["range_basis"])}. Limits: {_esc(v["limits"])}. Sources: {cites}.</div>')


def build_roh_html(r: dict | None, family_planning: bool = False) -> str:
    if not r:
        return ""
    # Degrade gracefully if the ROH analysis failed or returned a partial result
    # (e.g. a degenerate/near-empty genome, or an upstream error). Missing core
    # stats must not crash the whole report — skip the section instead.
    if r.get("available") is False or not all(
            k in r for k in ("n_runs", "total_roh_mb", "f_roh",
                             "n_short", "n_medium", "n_long")):
        return ""
    runs = r.get("runs", [])
    ideogram_svg = render_ideogram_svg(runs) if (render_ideogram_svg and runs) else ""

    rows = ""
    # The table used a flat [:25] by descending length, so 18 of 43 runs were
    # dropped by SIZE — and disease_genes renders ONLY in this table (the
    # ideogram encodes position and length as geometry and carries no gene
    # data). A short run overlapping BRCA1 or APOE therefore appeared nowhere.
    # Keep the 25 longest AND every annotated run, however short.
    # Every run is listed now (HV-37, the project's rule of 2026-11-29: every calculated value is visible), longest first; the fold prints open.
    _ordered = sorted(runs, key=lambda x: -x["length_mb"])
    _shown = _ordered
    _annotated_extra: list = []
    _n_hidden = 0
    for run in _shown + _annotated_extra:
        genes = ""
        if run.get("disease_genes"):
            genes = " · " + ", ".join(
                f'<strong>{_esc(g["gene"])}</strong> ({_esc(g["condition"])})'
                for g in run["disease_genes"]
            )
        cls = ("roh-long" if run["length_mb"] >= 8
               else ("roh-med" if run["length_mb"] >= 2 else "roh-short"))
        rows += (
            f'<tr class="{cls}">'
            f'<td>chr{_esc(run["chrom"])}</td>'
            f'<td>{run["start_bp"]/1e6:.1f}-{run["end_bp"]/1e6:.1f} Mb</td>'
            f'<td>{run["length_mb"]:.2f} Mb</td>'
            f'<td>{run["n_snps"]}</td>'
            f'<td class="sum-cell">{genes or "—"}</td>'
            f'</tr>'
        )

    return f"""
<section class="roh-section" id="runs-of-homozygosity">
<h2>Runs of homozygosity (ROH) <span class="pro-pill">V5</span></h2>
<p class="roh-intro">
Contiguous stretches of identical alleles on both chromosomes reveal
population history, geographic isolation, and at the longest scales recent
parental relatedness. {_roh_method_sentence(r)}
</p>
{_roh_stats_html(r)}
<div class="roh-context">{_esc(r.get("population_context",""))}</div>
{_roh_value_html(r)}{_roh_relatedness_html(r) if family_planning else ''}
{_roh_params_html(r.get("parameters"))}
{f'<div class="roh-ideogram">{ideogram_svg}</div>' if ideogram_svg else ''}
{_roh_disease_runs_html(runs)}
<details class="roh-table print-open">
  <summary>{_roh_table_caption(len(_shown) + len(_annotated_extra), len(runs), _n_hidden)}</summary>
  <div class="tbl-wrap">
  <table class="snp-tbl">
    <thead><tr><th>Chr</th><th>Position</th><th>Length</th><th>SNPs</th><th>Disease-relevant genes</th></tr></thead>
    <tbody>{rows or _roh_empty_row(r)}</tbody>
  </table>
  </div>
</details>
</section>
"""


def _roh_method_sentence(r: dict) -> str:
    """How the runs were found: the array scan, or (RC7 R-10) bcftools roh over a sequence callset's genotypes at the marker backbone."""
    p = r.get("parameters") or {}
    if p.get("method") != "bcftools_roh":
        return "This is detected by scanning the full chip data for extended homozygous segments."
    m = p.get("markers") or {}
    return (f"This file is a sequence callset, so the runs are found by {_esc(p.get('tool', 'bcftools roh'))}, a hidden Markov model, over "
            f"its genotypes at {m.get('backbone', 0) - m.get('not_genotyped', 0):,} of {m.get('backbone', 0):,} fixed common markers: "
            f"{m.get('record', 0):,} from its own records, {m.get('reference_block', 0):,} from its reference blocks and "
            f"{m.get('callable_mask', 0):,} from its callable-regions file. The SNPs column counts the markers in each run.")


def _roh_table_caption(n_listed: int, n_total: int, n_hidden: int) -> str:
    """Caption the run table without describing a selection that is not there.

    With zero runs the previous wording still read "the longest, plus every run
    overlapping a disease-relevant gene", which names a selection rule applied
    to nothing. Result-dependent prose has to be conditional on the result.
    """
    if n_total == 0:
        return "No ROH regions detected at the thresholds above"
    tail = (f" ({n_hidden} shorter unannotated runs not listed)"
            if n_hidden > 0 else "")
    if n_listed >= n_total:
        return f"All {n_total} ROH region{'s' if n_total != 1 else ''}, longest first"
    return (f"{n_listed} of {n_total} ROH regions \u2014 the longest, plus "
            f"every run overlapping a disease-relevant gene{tail}")


#: The detector's reason keys in words (G7 D-A-521): the page printed "reason variant_only_callset".
_REASON_WORDS = {"variant_only_callset": "the file records only where you differ from the reference, so runs of homozygosity cannot be told from missing data",
                 "insufficient_marker_density": "too few markers per megabase to call a run",
                 "sequence_input_unsupported": "this detector cannot use sequence input without homozygous-reference positions"}


def _reason_words(v) -> str:
    return _REASON_WORDS.get(str(v), str(v).replace("_", " "))


def _roh_params_html(params: dict | None) -> str:
    """The detection thresholds behind F_ROH.

    F_ROH is not a portable number: it depends entirely on the minimum run
    length, SNP density and heterozygote tolerance used to call runs. The module
    returns all of them and the report showed none, so the figure could not be
    compared against any published cohort — which is the only thing an F_ROH is
    for.
    """
    if not params:
        return ""
    order = ("min_length_mb", "min_snps", "max_het", "window_snps",
             "max_gap_mb", "min_density_snp_per_mb")
    cells = "".join(
        f'<span style="margin-right:12px"><span style="color:#8a94a3">'
        f'{_esc(k.replace("_", " "))}</span> <strong>{_esc(str(params[k]))}</strong>'
        f'</span>'
        for k in order if k in params)
    extra = "".join(
        f'<span style="margin-right:12px"><span style="color:#8a94a3">'
        f'{_esc(k.replace("_", " "))}</span> <strong>{_esc(_reason_words(v) if k == "reason" else str(v))}</strong></span>'
        for k, v in params.items() if k not in order)
    if not (cells or extra):
        return ""
    return (f'<div style="font-size:.8em;color:#5b6673;margin-top:6px">'
            f'<span style="color:#8a94a3">Detection thresholds &mdash; F_ROH is '
            f'only comparable between studies that share them:</span><br>'
            f'{cells}{extra}</div>')
