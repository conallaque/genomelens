# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Report sections for carrier screening and genetic counseling.

Layer: L3 presentation. Moved verbatim from `report/renderers.py` (restructure Phase 4a).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from report.components.html import (
    _esc,
)
from risk.carrier import PARALOG_READ_GENES

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any

    from risk.contracts import CarrierResult


# ── sequence-evidence presentation ───────────────────────────────────────────
# FOUR LAYERS, KEPT APART. Sequence evidence, variant identity, clinical
# interpretation and economic interpretation are different claims, and the
# report used to collapse the first three. A real variant call at a retired
# tag (rs763035, a megabase from HLA-B with no dbSNP gene annotation) is
# POSITIVE sequence evidence and an invalid clinical finding at the same time.
# So a positive evidence state never promotes a record out of the clinical
# bucket `_dose` put it in -- it is rendered beside it.
#
# It also replaces "Not on chip (cannot determine)", which was wrong twice
# over on a whole genome: there is no chip, and the three reasons a locus
# cannot be called are not one reason.
_EVIDENCE_LABEL = {
    "positive": ("Variant detected", "ev-pos"),
    "negative_with_adequate_evidence": (
        "No alternate allele detected, with adequate sequence evidence", "ev-neg"),
    "insufficient_coverage": ("Insufficient coverage to assess", "ev-ins"),
    "low_quality": ("Called, but below quality threshold", "ev-low"),
    "unresolved": (
        "Sequence data present, but this caller and variant class cannot "
        "support a confident result", "ev-unr"),
    "unsupported_by_short_read": (
        "Not reliably resolvable from 30x short-read data", "ev-uns"),
    "not_tested": (
        "No sufficient evidence was available to assess this target", "ev-nt"),
}


def _evidence_phrase(state: str | None) -> tuple[str, str]:
    if not state:
        return ("Sequence evidence not assessed", "ev-na")
    return _EVIDENCE_LABEL.get(str(state),
                               (f"Evidence state: {state}", "ev-na"))


#: The callers' product names as their makers write them (G7 H-26): the cell printed the lower-case key.
_CALLER_NAMES = {"dragen": "DRAGEN", "gatk": "GATK HaplotypeCaller", "deepvariant": "DeepVariant", "bcftools": "bcftools", "freebayes": "FreeBayes", "manta": "Manta", "strelka": "Strelka"}


def _depths_text(ad) -> str:
    """The allele depths with their meaning (G7 H-26): "AD 17,23,0" had an unexplained third number, which is the gVCF's <NON_REF> depth. Two or three depths read ref, alt (and other when it is not zero); anything longer is kept as listed."""
    ad = [int(x) for x in ad]
    if len(ad) == 2 or (len(ad) == 3):
        base = f"AD ref {ad[0]}, alt {ad[1]}"
        return base + (f", other {ad[2]}" if len(ad) == 3 and ad[2] else "")
    return "AD " + ",".join(str(x) for x in ad)


def _evidence_cell(c: dict) -> str:
    """Sequence evidence for one target: the state, then the numbers behind it.

    Depth and quality are shown because the negative claim is conditioned on
    them -- `NEGATIVE_WITH_ADEQUATE_EVIDENCE` is a statement about MinDP and a
    caller, not an absolute. For an unresolved indel the caller-capability
    reason is shown, since that is the whole content of the finding.
    """
    state = c.get("evidence_state")
    label, css = _evidence_phrase(state)
    out = f'<div class="ev-state {css}">{_esc(label)}</div>'
    bits = []
    if c.get("depth") is not None:
        bits.append(f'DP {c["depth"]}')
    ev = c.get("evidence") or {}
    ad = ev.get("allele_depths")
    if ad:
        bits.append(_depths_text(ad))
    if c.get("allele_fraction") is not None:
        bits.append(f'AF {c["allele_fraction"]:.3f}')
    if c.get("genotype_quality") is not None:
        bits.append(f'GQ {c["genotype_quality"]}')
    if c.get("min_block_depth") is not None and c.get("depth") is None:
        bits.append(f'MinDP {c["min_block_depth"]}')
    if bits:
        out += f'<div class="ev-nums">{_esc(" · ".join(bits))}</div>'
    if state == "unresolved" and c.get("evidence_reason"):
        out += f'<div class="ev-why">{_esc(str(c["evidence_reason"]))}</div>'
    caller = c.get("caller")
    if caller:
        out += f'<div class="ev-caller">caller: {_esc(_CALLER_NAMES.get(str(caller).lower(), caller))}</div>'
    if c.get("read_basis"):
        out += f'<div class="ev-reads">{_esc(str(c["read_basis"]))}</div>'
    return out


def _negative_basis(items: list[dict]) -> str:
    """What the negatives rest on, stated once rather than per row.

    `NEGATIVE_WITH_ADEQUATE_EVIDENCE` is a claim conditioned on a depth
    threshold, a caller and a variant class. Printing the list of names without
    that basis is how "non-carrier" came to read as an absolute.
    """
    depths = [c.get("min_block_depth") if c.get("min_block_depth") is not None
              else c.get("depth") for c in items]
    depths = [d for d in depths if isinstance(d, int)]
    callers = sorted({str(c.get("caller")) for c in items if c.get("caller")})
    thr = sorted({(c.get("evidence") or {}).get("min_dp_negative_threshold")
                  for c in items
                  if (c.get("evidence") or {}).get("min_dp_negative_threshold")})
    parts = []
    if depths:
        parts.append(f"depth MinDP {min(depths)}\u2013{max(depths)}"
                     if min(depths) != max(depths)
                     else f"depth MinDP {min(depths)}")
    if thr:
        parts.append(f"threshold {thr[0]}")
    if callers:
        parts.append("caller " + ", ".join(callers))
    if not parts:
        return (" This is a negative conditioned on sequence evidence, not an "
                "absolute.")
    return (" Basis: " + "; ".join(parts) +
            ". This is a negative conditioned on that evidence, not an "
            "absolute.")


def _alpha_globin_html(carr) -> str:
    """The alpha-globin copy number read from the alignment, as it bears on a couple's risk (G3 H-22): a block of its own, labeled Estimated, never added to a total."""
    rec = (carr or {}).get("alpha_globin_reproductive")
    if not rec:
        return ""
    rows = ""
    for s in rec.get("scenarios") or ():
        rng = s.get("partner_cis_frequency_range")
        cost = s.get("expected_cost_per_pregnancy_range")
        w = f" ({s['weight']:.0%} of people with two copies in the cited populations)" if s.get("weight") is not None and s.get("weight_range") else ""
        rows += (f"<li><strong>{_esc(s['arrangement'])}{w}</strong>: a child's {_esc(s['child_condition'])}, transmission {s['transmission']:g} with a partner who carries a two-gene deletion on one chromosome"
                 + (f"; that partner frequency {rng[0]:.3%} to {rng[1]:.3%} ({_esc(s.get('frequency_kind', 'cited'))}: {_esc(s.get('frequency_basis', ''))})" if rng else "")
                 + (f"; expected annual excess cost per pregnancy ${cost[0]:,.0f} to ${cost[1]:,.0f}" if cost else "") + f". <em>{_esc(s.get('note', ''))}</em></li>")
    ctx = "".join(f"<li>{_esc(c['group'])}: {c['partner_cis_frequency_range'][0]:.3%} to {c['partner_cis_frequency_range'][1]:.3%} ({_esc(c['kind'])})</li>" for c in rec.get("ancestry_context") or ())
    ctx_html = (f'<p style="margin:6px 0 0"><em>Other groups, for context</em> (the partner\'s two-gene cis deletion carrier frequency; this person\'s group is {_esc(rec.get("ancestry_used", ""))}):</p>'
                f'<ul style="margin:2px 0 0 18px;font-size:.9em">{ctx}</ul>') if ctx else ""
    return ('<div class="carr-ut"><strong>Alpha-globin copy number from your reads</strong> '
            f'<span class="prov-tag">{_esc(rec["label"])}</span><p>{_esc(rec["statement"])}</p>'
            + (f'<ul style="margin:4px 0 0 18px">{rows}</ul>' if rows else "")
            + (f'<p><em>{_esc(rec["flag"])}</em></p>' if rec.get("flag") else "") + ctx_html
            + f'<p style="font-size:.85em;color:#5b6673">Sources: {_esc(rec["sources_text"])}. A screen from short reads, not a clinical result; informational, not added to any total.</p></div>')


def _read_callability_html(carr: CarrierResult) -> str:
    """The carrier-panel positions read from the alignment, as a block of their own (2026-11-24, lane B, phase 3; the states were only logged before).

    A variant callset cannot tell a reference position from one that was never sequenced, so with an alignment attached each panel position is
    read directly. Only `screened_negative` is a negative result; an alternate allele seen in the reads is not one, whatever the callset says, and
    a position the reads cannot support is "not assessed", never "negative". Nothing here carries a dollar figure, and the callset-based buckets
    above are left exactly as they were: the block says, for each position the callset was silent about, what the reads add.
    """
    rc = carr.get("read_callability") or {}
    positions = rc.get("positions") or {}
    if not positions:
        return ""
    records = {c.get("rsid"): c for k in ("affected", "carriers", "not_carriers", "unresolved", "untestable") for c in carr.get(k) or []}
    called = {c.get("rsid") for k in ("affected", "carriers") for c in carr.get(k) or []}
    counted_none = {c.get("rsid") for c in carr.get("not_carriers") or []}
    silent = {c.get("rsid") for k in ("unresolved", "untestable") for c in carr.get(k) or []}

    def label(rsid: str, d: dict) -> str:
        shown = " ".join(x for x in (d.get("gene"), (records.get(rsid) or {}).get("variant")) if x) or rsid
        # RC7 D-A-310: a paralog target points to the one reader whose result counts there
        para = " [read from both gene copies by the GBA1/GBAP1 paralog reader: its result is the one that counts]" if (
            str(d.get("gene") or "").upper() in PARALOG_READ_GENES) else ""
        return f"{_esc(shown)} ({_esc(rsid)}){_esc(para)}"

    def of(state: str) -> list[tuple[str, dict]]:
        return [(r, d) for r, d in positions.items() if d.get("state") == state]

    alt, unsure, uncovered, negative = (of(s) for s in ("alternate_observed", "not_assessable", "not_covered", "screened_negative"))
    est = of("estimated")
    counts = rc.get("counts") or {}
    n = int(rc.get("n_positions") or len(positions))
    intro = (
        f'<p class="carr-intro">A variant callset cannot tell a position that is reference from one that was never sequenced, so the alignment was read '
        f'at {n} carrier-panel positions. <strong>{int(counts.get("screened_negative", len(negative)))} screened negative</strong> (covered at usable depth '
        f'with confidently placed reads and no alternate allele in them), {int(counts.get("alternate_observed", len(alt)))} with the alternate allele in the '
        f'reads, {int(counts.get("not_assessable", len(unsure)))} not assessable from these reads, {int(counts.get("not_covered", len(uncovered)))} not '
        f'covered, {int(counts.get("estimated", len(est)))} estimated from the reads placed in the gene. Only the first is a negative result. No dollar value is attached to any of them.</p>')
    parts = [intro]
    if alt:
        def versus_callset(r: str) -> str:
            if r in called:
                return "Also called in the callset."
            if r in counted_none:
                return "<strong>The callset read this position and counted no copy</strong>: the reads and the callset disagree."
            return "<strong>The callset is silent here</strong>: it may have missed the variant."

        items = "".join(f'<div>{label(r, d)}: {_esc(d.get("reason"))}. {versus_callset(r)}</div>' for r, d in alt)
        parts.append(f'<div class="carr-caveat"><strong>Alternate allele seen in the reads:</strong>{items}'
                     f'<div>Confirm by clinical sequencing before acting on it.</div></div>')
    if unsure:
        items = "; ".join(f'{label(r, d)}: {_esc(d.get("reason"))}' for r, d in unsure)
        parts.append(f'<div class="carr-ut"><strong>Not assessable from these reads:</strong> {items}. <em>Not a negative result.</em></div>')
    if est:
        items = "; ".join(f'{label(r, d)}: {_esc(d.get("reason"))}' for r, d in est)
        parts.append(f'<div class="carr-ut"><strong>Estimated from the reads placed in the gene:</strong> {items}. <em>An estimate, not a negative result.</em></div>')
    if uncovered:
        items = ", ".join(label(r, d) for r, d in uncovered)
        parts.append(f'<div class="carr-ut"><strong>Not covered by the reads:</strong> {items}. <em>Nothing is claimed about them either way.</em></div>')
    if negative:
        items = ", ".join(label(r, d) for r, d in negative)
        added = sum(1 for r, _d in negative if r in silent)
        tail = (f" {added} of these are listed above as not assessed, because the callset is silent about them; the reads answer it."
                if added else "")
        parts.append(f'<div class="carr-nc"><strong>Screened negative from the reads:</strong> {items}.{tail}</div>')
    return ('<div class="carr-reads" id="carrier-reads"><h3 class="carr-h3">Read from the alignment</h3>' + "".join(parts) + "</div>")


def build_carrier_html(carr: CarrierResult | None) -> str:
    if not carr:
        return ""

    def render_group(items, title, css_class):
        if not items:
            return ""
        rows = ""
        for c in items:
            implication = _esc(
                c.get("affected_implication") if items is carr.get("affected")
                else (c.get("carrier_implication") or "—")
            )
            # Standard carrier-report context the producer already computes:
            # ethnicity-specific carrier frequency and any chip caveat.
            freq = c.get("carrier_frequency")
            if freq:
                implication += (
                    f'<div class="carr-freq"><em>Carrier frequency:</em> {_esc(freq)}</div>'
                )
            caveat = c.get("chip_caveat")
            if caveat:
                implication += f'<div class="carr-caveat">{_esc(caveat)}</div>'
            # An indel read from a chip's I/D code, not from sequence (lane B, phase 3): said on the row, beside the chip reliability note below.
            if c.get("call_basis") == "array_indel_call":
                implication += f'<div class="carr-caveat"><em>Array indel call:</em> {_esc(c.get("call_basis_note") or "")}</div>'
            # A chip positive for a rare variant is mostly wrong (`risk/array_ppv.py`): a research value, only on a chip input, never a headline figure.
            ppv = c.get("array_ppv")
            if ppv and ppv.get("text"):
                implication += f'<div class="carr-caveat"><em>Chip reliability (research):</em> {_esc(ppv["text"])}</div>'
            rsid = c.get("rsid", "")
            rsid_cell = (
                f'<a href="https://www.ncbi.nlm.nih.gov/snp/{_esc(rsid)}" '
                f'target="_blank" rel="noopener">{_esc(rsid)}</a>'
                if rsid
                else "—"
            )
            rows += f"""
<tr>
<td class="rsid-cell">{rsid_cell}</td>
<td><strong>{_esc(c["gene"])}</strong></td>
<td>{_esc(c["variant"])}</td>
<td>{_esc(c["disease"])}</td>
<td class="gt-cell">{_esc(c.get("genotype",""))}</td>
<td class="gt-cell">{_esc(c.get("pathogenic_allele",""))}</td>
<td class="ev-cell">{_evidence_cell(c)}</td>
<td>{_esc(c["inheritance"])}</td>
<td class="sum-cell">{implication}</td>
</tr>
"""
        return f"""
<h3 class="carr-h3 {css_class}">{_esc(title)} ({len(items)})</h3>
<div class="tbl-wrap">
<table class="snp-tbl">
<thead><tr><th>rsID</th><th>Gene</th><th>Variant</th><th>Condition</th><th>Genotype</th>
<th>Pathogenic allele</th><th>Sequence evidence</th><th>Inheritance</th><th>Implication</th></tr></thead>
<tbody>{rows}</tbody></table>
</div>
"""

    affected_html = render_group(carr["affected"], "AFFECTED (homozygous / fully penetrant)", "carr-aff")
    carrier_html = render_group(carr["carriers"], "Carriers (heterozygous)", "carr-car")
    # Does this run have sequence evidence at all? The wording follows the
    # evidence actually present rather than a guess about the input type.
    _all = (carr.get("affected") or []) + (carr.get("carriers") or []) + \
           (carr.get("not_carriers") or []) + (carr.get("unresolved") or []) + \
           (carr.get("untestable") or [])
    have_evidence = any(c.get("evidence_state") for c in _all)

    def summary_line(items, heading, css, limit=None, tail=""):
        # Every locus is named, with its own depth where the evidence has one (HV-10; the project's rule of 2026-11-29: every value is
        # visible). The lists stopped at eight or six names with "+ N more".
        if not items:
            return ""
        def _name(c):
            d = c.get("min_block_depth") if c.get("min_block_depth") is not None else c.get("depth")
            # HV-10 (Lane B, on F8): the evidence state beside the depth, in the words of the evidence cell (`_evidence_phrase`).
            # RC7 D-A-311: on a run with evidence every item states its own (a stateless item had read as part of the next one's parenthesis)
            bits = ([f"MinDP {d}"] if isinstance(d, int) else []) + ([_evidence_phrase(c.get("evidence_state"))[0]]
                                                                     if c.get("evidence_state") or have_evidence else [])
            return f'{_esc(c["gene"])} {_esc(c["variant"])}' + (f" ({_esc('; '.join(bits))})" if bits else "")
        shown = items if limit is None else items[:limit]
        names = ", ".join(_name(c) for c in shown)
        more = f" + {len(items)-limit} more" if limit is not None and len(items) > limit else ""
        return (f'<div class="{css}"><strong>{heading}</strong> '
                f'{names}{more}.{tail}</div>')

    # A chip's I/D call that read no copy is not a clean negative (a chip reads rare variants poorly), so it is said on its own line, with the research note,
    # and does not sit among the negatives that rest on sequence evidence (lane B, phase 3).
    _all_negatives = carr.get("not_carriers") or []
    _chip_negatives = [c for c in _all_negatives if c.get("call_basis") == "array_indel_call"]
    _sequence_negatives = [c for c in _all_negatives if c.get("call_basis") != "array_indel_call"]
    # RC7 D-A-311: the heading asserts the evidence state, so only a target whose own evidence says so sits under it. A dose verdict of "no copy"
    # beside a different evidence state (a panel row with the variant detected, an indel a block cannot exclude) goes under its own state's heading.
    _other_negatives: dict[str, list] = {}
    if have_evidence:
        _adequate = [c for c in _sequence_negatives if c.get("evidence_state") == "negative_with_adequate_evidence"]
        for c in _sequence_negatives:
            if c.get("evidence_state") != "negative_with_adequate_evidence":
                _other_negatives.setdefault(str(c.get("evidence_state") or ""), []).append(c)
        _sequence_negatives = _adequate
    not_carrier_html = summary_line(
        _sequence_negatives,
        # The evidence-layer statement: a hom-reference block detected no
        # alternate allele at all, which is what the depth actually supports.
        # "Non-carrier" is a clinical restatement and is avoided here.
        "No alternate allele detected, with adequate sequence evidence:"
        if have_evidence else "Non-carriers for tested conditions:",
        "carr-nc",
        tail=(_negative_basis(_sequence_negatives)
              if have_evidence else ""))
    for _state, _group in _other_negatives.items():
        not_carrier_html += summary_line(
            _group, f"No copy counted, but the sequence evidence says: {_evidence_phrase(_state or None)[0]}:", "carr-ut",
            tail=" <em>Not a negative result.</em>")
    if _chip_negatives:
        _note = _esc(((_chip_negatives[0].get("array_negative") or {}).get("text")) or "")
        not_carrier_html += summary_line(
            _chip_negatives,
            "No copy read from the chip's I/D code (not from sequence), and not a clean negative:",
            "carr-nc", tail=f" <em>Chip reliability (research):</em> {_note}" if _note else "")

    # Was `untested`, a single bucket that meant three different things. Split,
    # because only one of them means the locus was absent from the data.
    if have_evidence:
        # GROUPED BY EVIDENCE STATE, NOT BY THE DOSE VERDICT.
        #
        # The two are not the same partition and the difference is the whole
        # point. Eight CFTR indel targets land in the dose bucket "untestable"
        # -- no row for them in the genotype frame -- while the sequence
        # evidence shows them inside reference blocks at MinDP 18. Heading
        # those "no evidence available" would repeat, in new words, the exact
        # error "Not on chip" made: they were sequenced, and what is missing is
        # a caller able to exclude an indel from a block, not the data.
        # A record reaches this branch because the DOSE verdict was None. The
        # sequence evidence may still be perfectly good, so the split is on
        # whether evidence exists -- not on which flavor of inconclusive.
        #
        # Three targets (ALDOB A149P, MLH1, BTD Q456H) are hom-reference at
        # adequate depth but carry an unresolved plus-strand allele definition.
        # Heading them "no evidence available" states the opposite of the
        # truth: the data is fine and the panel's annotation is not. That is
        # the same error "Not on chip" made, in new words.
        _inconclusive, _absent = [], []
        for c in (carr.get("unresolved") or []) + (carr.get("untestable") or []):
            st = c.get("evidence_state")
            if st and st != "not_tested":
                _inconclusive.append(c)
            else:
                _absent.append(c)

        unresolved_html = ""
        if _inconclusive:
            unresolved_html = (
                '<div class="carr-ut"><strong>Sequence data present but not '
                'conclusive:</strong> these targets were sequenced. Either the '
                'variant class is one this caller cannot exclude from a '
                'reference block, or the target\u2019s own allele definition '
                'is unresolved so the sequence cannot be matched against it. '
                'Each row states which. <em>Not a negative result.</em></div>'
                + render_group(_inconclusive, "Sequenced, not conclusive",
                               "carr-unr"))
        untestable_html = summary_line(
            _absent, "No evidence available to assess:", "carr-ut",
            tail=(" No usable sequence evidence was obtained for these "
                  "targets, so nothing is claimed about them either way."))
        untested_html = unresolved_html + untestable_html
    else:
        untested_html = summary_line(
            carr.get("untested") or [], "Not assessed:", "carr-ut",
            tail=(" Comprehensive carrier screening covers ~250+ recessive "
                  "conditions via clinical-grade sequencing."))

    if have_evidence:
        intro = (
            "Carrier status for conditions of family-planning and personal-health "
            "relevance, assessed against this sample\u2019s sequence evidence. Each "
            "target carries its own evidence state, depth and caller, because a "
            "negative depends on all three. <strong>This is NOT a substitute for a "
            "clinical carrier-screening panel</strong> (which covers ~250+ recessive "
            "conditions). Detection of a variant is a statement about the sequence, "
            "not by itself a valid clinical finding.")
    else:
        intro = (
            "Carrier status for conditions of family-planning and personal-health "
            "relevance, limited to the positions this input actually typed. "
            "<strong>This is NOT a substitute for clinical carrier-screening "
            "panels</strong> (which cover ~250+ recessive conditions using "
            "sequencing).")

    # A line of its own only when there is something to put on it: a run with no alignment writes exactly the page it wrote before the block existed (an empty
    # placeholder on its own line added one blank line to every report: found by the golden check, 2026-11-25).
    reads_html = _read_callability_html(carr) + _alpha_globin_html(carr)
    reads_part = f"\n{reads_html}" if reads_html else ""
    return f"""
<section class="carr-section" id="carrier-status">
<h2>Carrier status & pathogenic variants <span class="pro-pill">PRO</span></h2>
<p class="carr-intro">
{intro}
</p>
{affected_html}
{carrier_html}
{not_carrier_html}
{untested_html}{reads_part}{_compound_and_settle_html(carr)}
</section>
"""


#: Reader words for the compound state's phase (`core.clinical_state.PhaseState`).
_PHASE_WORDS = {"trans": "on opposite copies (read-backed phase): consistent with being affected",
                "cis": "on the same copy (read-backed phase): a carrier, not affected",
                "unknown": "phase unknown: affected if they are on opposite copies, a carrier if on the same one"}


def _compound_and_settle_html(carr: Mapping[str, Any]) -> str:
    """HV-08: each compound state the carrier engine resolved (`compound_states`) and, for each record, what would settle its call
    (`unmet_requirements`). Both are computed by `risk/carrier.py` and were read only by the economics and the AI until 2026-11-29. A
    compound state is one finding, never two carrier rows added together; it is labeled as the program's rule applied to published calls."""
    from core.provenance_labels import CALCULATED_FROM_PUBLISHED
    from report.components.provenance_label import label_html
    parts = []
    comps = carr.get("compound_states") or []
    if comps:
        items = "".join(
            f'<li><strong>{_esc(str(c.get("gene", "")))}</strong>: {int(c.get("total_pathogenic_alleles") or 0)} pathogenic alleles '
            f'({_esc(", ".join(str(x) for x in c.get("canonical_variant_ids") or []))}), '
            f'{_esc(_PHASE_WORDS.get(str(c.get("phase") or "unknown"), str(c.get("phase"))))}. '
            f'{label_html(CALCULATED_FROM_PUBLISHED, "the inheritance rule declared for this gene, applied to the calls above" + (f"; {c['basis']}" if str(c.get("basis") or "") not in ("", "declared") else ""))}</li>'
            for c in comps)
        parts.append(f'<div class="carr-compound"><h3>Two variants in one gene ({len(comps)})</h3><p>Read together, not as separate '
                     f'carrier results: together they may mean the condition itself.</p><ul>{items}</ul></div>')
    settle = []
    for bucket in ("affected", "carriers", "unresolved", "untestable"):
        for r in carr.get(bucket) or []:
            reqs = [str(x) for x in r.get("unmet_requirements") or [] if x]
            if reqs:
                settle.append(f'<li><strong>{_esc(str(r.get("gene", "")))} {_esc(str(r.get("variant", "")))}</strong>: '
                              f'{_esc("; ".join(reqs))}</li>')
    if settle:
        parts.append(f'<div class="carr-settle"><h3>What would settle these calls ({len(settle)})</h3><p>Inputs this file does not '
                     f'give, named by the declared rule for each variant.</p><ul>{"".join(settle)}</ul></div>')
    return ("\n" + "\n".join(parts)) if parts else ""


def build_counseling_html(c: dict | None) -> str:
    if not c or not (c.get("triggers") or c.get("not_assessed")):
        return ""
    items = ""
    for t in c["triggers"]:
        items += f"""
<div class="couns-finding">
  <div class="couns-trigger">{_esc(t["trigger"])}</div>
  <div class="couns-urgency"><strong>Urgency:</strong> {_esc(t["urgency"])}</div>
  <div class="couns-specialist"><strong>Specialist:</strong> {_esc(t["specialist"])}</div>
  <div class="couns-reason">{_esc(t["reason"])}</div>
</div>
"""
    return f"""
<section class="couns-section" id="counseling-triggers">
<h2>Professional consultation triggers <span class="pro-pill">PRO</span></h2>
<p class="couns-intro">
Findings in this report that, per ACMG / NSGC / NCCN guidance, justify
discussion with a board-certified genetic counselor or condition-specific
specialist. {c['n_triggers']} triggers identified
({c['urgent_count']} time-sensitive).
</p>
<div class="couns-list">{items}</div>{_not_assessed_html(c.get("not_assessed") or [])}
</section>
"""


def _not_assessed_html(rows: list) -> str:
    """HV-03: the trigger loci this file did not settle, each with its reading (an estimate and its label, "not interpreted", or no
    genotype) and the consultation it would have prompted, so an unanswered question is not read as a clear one."""
    if not rows:
        return ""
    items = "".join(f'<li><strong>{_esc(r["variant"])}</strong> ({_esc(r["rsid"])}): {_esc(r["reading"])}. '
                    f'A carrying result here would prompt {_esc(r["would_trigger"])}.</li>' for r in rows)
    return (f'<div class="couns-not-assessed"><p><strong>Not settled by this file ({len(rows)}):</strong> these loci would trigger a '
            f'consultation if carried, and this file does not answer them either way.</p><ul>{items}</ul></div>')
