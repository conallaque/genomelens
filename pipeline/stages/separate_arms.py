# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Stage 16 of 29: separate-arm valuation (reproductive and other non-personal arms).

Layer: L4 orchestration. `run` is the stage; the reproductive-range helpers above it were split out of it on 2026-11-22 (lane B,
B3). See `pipeline/__init__.py` for the run order."""
from __future__ import annotations

from typing import Any

from pipeline.common import (
    _resolve_ancestry, log,
)
from pipeline.context import RunContext


def _scenario_display(_sc: dict, _lo: float, _hi: float, records: dict) -> dict:
    """THE canonical display object for a scenario range (split out of `_canonical_ranges`, 2026-11-22)."""
    # THE UPPER END'S BASIS, READ FROM THE RECORDS IN THE RANGE
    # (2026-11-22, lane B, B3). It was "current-treatment/list-
    # price" for every range, but the HBB, PAH and SERPINA1
    # records hold no list price.
    _list_priced = any(
        c.is_known and c.price_basis.value == "list"
        for g in _sc for c in records[g].costs)
    _pen = {g: v["_range"]["penetrance_range"]
            for g, v in _sc.items()
            if "penetrance_range" in v["_range"]}
    from econ.pathways.reproductive.ivf_pgt_cost import DISPLAY_NOTE as _acting_note_text
    _acting_note = _acting_note_text if any(records[g].acting_costs for g in _sc) else ""
    return {
        "mode": "scenario_range",
        "low": round(_lo, 2),
        "high": round(_hi, 2),
        "reference_case": None,
        "reference_case_status": "not_defensible",
        "upper_basis": ("current-treatment/list-price"
                        if _list_priced else
                        "published-cost and assumption-tier "
                        "QALY"),
        "qaly_evidence_tier": "exploratory",
        "by_gene": {
            g: {"low": v["_range"]["low"],
                "high": v["_range"]["high"]}
            for g, v in _sc.items()
        },
        # a gene whose range also spans its registered
        # penetrance: its spread is mostly who falls ill, not
        # a therapy price
        **({"penetrance_ranges": _pen} if _pen else {}),
        # the cost of acting is charged in every scenario of a record that carries one (B11, 2026-11-24): the page says so
        **({"acting_cost_note": _acting_note} if _acting_note else {}),
        "show_legacy_value": False,
    }


def _canonical_ranges(reproductive_econ: dict, _genes: list, _anc) -> None:
    """Each priced gene's canonical scenario range and the display object built from them, with every gene that has
    a record but no range, and why (split out of `run`, 2026-11-22, to keep the stage under the long-function limit)."""
    # ── Structural uncertainty, reported as a range ────────────────
    # A single figure here would assert a precision the evidence does
    # not support. The largest cost component is a list price whose
    # net is not public, the health term is uncited, and components
    # are missing in BOTH directions. So the canonical model reports
    # scenarios and names no reference case until one is defensible.
    try:
        from econ.pathways.reproductive.reproductive_canonical import (CANONICAL_RECORDS,
                                                 scenarios as _cscen)
        # ONLY genes that actually priced. A gene whose pricing was
        # refused for an unresolved modifier must not acquire a
        # scenario range by the back door -- the range is built from
        # the canonical records, which know nothing about this
        # sample's modifier status.
        _blocked = {u.get("gene") for u in
                    (reproductive_econ.get("unpriced") or [])
                    if u.get("blocked_by")}
        _priced = {f.get("gene") for f in
                   (reproductive_econ.get("findings") or [])}
        # ANCESTRY IS PASSED, not defaulted. Carrier frequency is
        # the most ancestry-dependent term in the tree -- HBB is
        # 0.083 in African-American ancestry against 0.008 European
        # -- so evaluating every sample against a record's written-in
        # default reports the wrong expected value for everyone the
        # record was not written for.
        #
        # ONE RECORD AT A TIME (2026-11-22, lane B, B3). A record with
        # no observed cost study returns `_unavailable` instead of a
        # range; summed with the others it raised a KeyError that the
        # handler below caught, so one such record dropped EVERY
        # gene's range, CFTR's included. Each gene's range now stands
        # or falls alone, and a gene without one says why.
        _sc, _unavail = {}, {}
        for g, r in CANONICAL_RECORDS.items():
            if g not in _genes or g not in _priced or g in _blocked:
                continue
            try:
                _s = _cscen(r, ancestry=_anc)
            except Exception as _ge:
                _unavail[g] = (f"the scenarios could not be computed "
                               f"({type(_ge).__name__}: {_ge})")
                continue
            if "_range" in _s:
                _sc[g] = _s
            else:
                _unavail[g] = str((_s.get("_unavailable") or {}).get(
                    "reason") or "no scenario range")
        if _unavail:
            reproductive_econ["canonical_unavailable"] = _unavail
            for _g, _why in sorted(_unavail.items()):
                log(f"  Reproductive arm: no scenario range for {_g}: "
                    f"{_why}")
        if _sc:
            reproductive_econ["canonical_scenarios"] = _sc
            _lo = sum(v["_range"]["low"] for v in _sc.values())
            _hi = sum(v["_range"]["high"] for v in _sc.values())
            reproductive_econ["scenario_range"] = {
                "low": round(_lo, 2), "high": round(_hi, 2),
                "reference_case": None,
                "genes": sorted(_sc),
            }
            # The legacy single figure stays in the record for
            # continuity, but it must not sit here unlabeled -- an
            # unlabeled `total_nmb` beside a range is a second truth
            # source in the payload built to remove them. Say exactly
            # which scenario it is.
            # ── THE canonical display object ──────────────────
            # The renderer must not decide which reproductive value is
            # authoritative, and it must not derive a range from
            # legacy fields. That decision is made here, once, and the
            # renderer consumes this structure only.
            reproductive_econ["display"] = _scenario_display(_sc, _lo, _hi, CANONICAL_RECORDS)
            reproductive_econ["total_nmb_status"] = "superseded"
            reproductive_econ["total_nmb_basis"] = (
                "SUPERSEDED. This is the legacy single-figure path: "
                "modulator acquisition at US list price only, omitting "
                "disease management, non-modulator standard-of-care "
                "drugs, supportive care and downstream complications. "
                "It is one scenario, not a reference case. Use "
                "scenario_range.")
            reproductive_econ["total_nmb_is_reference_case"] = False
    except Exception as _se2:
        log(f"  WARNING: canonical scenarios unavailable: {_se2}")


def _label_total(reproductive_econ: dict) -> None:
    """A status beside the legacy total on every branch (see the comment below)."""
    # A STATUS ON EVERY BRANCH (2026-11-22, lane B, B3). `total_nmb`
    # was labeled only beside a canonical range or a blocked gene, so
    # a carrier of a gene with no canonical record (GBA, HEXA, SMPD1,
    # ASPA) got a bare figure, or a bare None, with nothing saying
    # what it was. It is never a reference case.
    if "total_nmb_status" not in reproductive_econ:
        if not reproductive_econ.get("n_valued"):
            reproductive_econ["total_nmb_status"] = "nothing_priced"
            reproductive_econ["total_nmb_basis"] = (
                "No carrier gene in this run has a priced reproductive "
                "figure (each is listed under `unpriced` with its "
                "reason), so the total is an empty sum, not a value "
                "computed for a finding.")
        elif reproductive_econ.get("total_nmb") is None:
            reproductive_econ["total_nmb_status"] = "not_computable"
            reproductive_econ["total_nmb_basis"] = (
                reproductive_econ.get("why_no_total")
                or "no net figure can be computed")
        else:
            reproductive_econ["total_nmb_status"] = "legacy_single_figure"
            reproductive_econ["total_nmb_basis"] = (
                "LEGACY SINGLE FIGURE, not componentized: the sum of "
                "the priced findings' net benefit at each gene's point "
                "penetrance. One figure, not a reference case; no "
                "canonical scenario range exists for these genes.")
    reproductive_econ["total_nmb_is_reference_case"] = False


def _log_range(_rng: dict, reproductive_econ: dict, _anc) -> None:
    """The log lines for a canonical scenario range."""
    log(f"Reproductive arm ({_anc}): scenario estimates "
        f"${_rng['low']:,.0f}–${_rng['high']:,.0f} across "
        f"{len(_rng['genes'])} componentized gene(s) — no single "
        f"reference case is defensible yet, so no point estimate "
        f"is given. Reported separately, never added to the "
        f"individual's net benefit, and conditional on planning a "
        f"pregnancy.")
    _disp = reproductive_econ.get("display") or {}
    if _disp.get("upper_basis") == "current-treatment/list-price":
        log("  The upper bound is the list-price scenario; the "
            "lower rests only on published cost-of-illness data. "
            "Treatment-era cost drives most of the spread.")
    else:
        log("  The upper bound counts every known published cost "
            "and the assumption-tier QALY term; the lower rests "
            "only on published cost-of-illness data. No list "
            "price is in this range.")
    for _g, _pr in sorted((_disp.get("penetrance_ranges")
                           or {}).items()):
        log(f"  {_g}: the range also spans its registered "
            f"penetrance, {_pr[0]:.2f} to {_pr[1]:.2f}, which "
            f"drives most of its spread.")


def _log_penetrance_intervals(reproductive_econ: dict, _rng) -> None:
    """One log line per gene whose registered penetrance range spreads its gross benefit, for genes without a
    canonical range."""
    for _g, _iv in sorted((reproductive_econ.get("penetrance_intervals")
                           or {}).items()):
        if _g in (_rng or {}).get("genes", ()):
            continue          # a componentized gene is reported by its canonical range
        _gb, _p = _iv["gross_benefit"], _iv["penetrance"]
        if _p[0] != _p[1]:
            log(f"  {_g}: gross benefit ${_gb['low']:,.0f}–"
                f"${_gb['high']:,.0f} across its registered "
                f"penetrance, {_p[0]:.2f} to {_p[1]:.2f}.")


def _legacy_arm_line(reproductive_econ: dict, anc, n_genes: int) -> str:
    """The run log's line for a reproductive arm with a net figure (R-09 / L10, 2026-12-02). Where the componentized scenarios exist, the line reports
    THEIR range, which prices the child's condition, and says the legacy single figure is superseded ("$0 across 0 priced of 2 carrier genes, legacy
    single-figure path" on a genome whose carrier genes the legacy path does not price); only a genome with no componentized scenario reports the
    legacy figure, as before."""
    sr = reproductive_econ.get("scenario_range") or {}
    if sr.get("low") is not None and sr.get("high") is not None:
        return (f"Reproductive arm ({anc}): componentized scenarios ${sr['low']:,.0f} to ${sr['high']:,.0f} across "
                f"{len(sr.get('genes') or ())} of {n_genes} carrier genes (the child's condition priced by component). The legacy single figure "
                f"(${reproductive_econ['total_nmb']:,.0f} across {reproductive_econ['n_valued']} priced) is superseded and kept in the record "
                f"for continuity. Reported separately, never added to the individual's net benefit.")
    return (f"Reproductive arm ({anc}): ${reproductive_econ['total_nmb']:,.0f} across {reproductive_econ['n_valued']} priced of {n_genes} carrier "
            f"genes — legacy single-figure path, not componentized. Reported separately, never added to the individual's net benefit.")


def run(ctx: RunContext):
    """Stage 16 of 29: separate-arm valuation (reproductive and other non-personal arms).

    Reads: ancestry_result, carrier_result, performed_from_reads, read_findings_result, read_source, reproductive_econ, substitution_econ.
    Writes: carrier_result, reproductive_econ, substitution_econ.
    """
    args = ctx.args
    if "ancestry_result" in ctx:
        ancestry_result = ctx.ancestry_result
    if "carrier_result" in ctx:
        carrier_result = ctx.carrier_result
    if "performed_from_reads" in ctx:
        performed_from_reads = ctx.performed_from_reads
    if "read_source" in ctx:
        read_source = ctx.read_source
    if "reproductive_econ" in ctx:
        reproductive_econ = ctx.reproductive_econ
    if "substitution_econ" in ctx:
        substitution_econ = ctx.substitution_econ
    try:
        from econ.pathways.reproductive.reproductive_value import value_carrier_findings
        from econ.pathways.testing.test_substitution import substitution_value

        # Replacement cost: what the assays this input stands in for would
        # bill at. No epidemiology, so nothing here can be wrong about
        # penetrance -- it is a fee schedule.
        _is_wgs = False
        try:
            from core import genome_input as _gi_sub
            _is_wgs = _gi_sub.looks_like_vcf(args.dna_file)
        except ImportError:     # looks_like_vcf catches its own read errors
            pass
        substitution_econ = substitution_value(
            input_type="wgs" if _is_wgs else "chip",
            has_reads=read_source is not None,
            performed=performed_from_reads)
        if substitution_econ["total_usd"]:
            log(f"Replacement cost: ${substitution_econ['total_usd']:,.0f} "
                f"across {substitution_econ['n_tests']} billable assays this "
                f"input substitutes for"
                + (f", of which ${substitution_econ['read_level_usd']:,.0f} "
                   f"needs the alignment rather than the calls"
                   if substitution_econ["read_level_usd"] else ""))

        # Callability from reads. A callset cannot separate "this position is
        # reference" from "this position was never sequenced" -- both look like
        # an absent row, and the panel calls both `untested`.
        #
        # SHOWN, NEVER PRICED (2026-11-24, lane B, phase 3; was log-only). The states go onto the carrier result as `read_callability`, and the
        # carrier page shows them in a block of their own, so a reader sees which panel positions the reads actually screened, which they could
        # not assess and which carry the alternate allele although the callset is silent. `reproductive_econ` is still computed from
        # `carrier_result["carriers"]` (the callset's positives) alone: what an assessed negative is worth is a value rule nobody has made, and
        # the answer chosen here is nothing, because absence of a variant is a result, not a dollar. An earlier version of this comment said the
        # shortfall "suppresses reproductive value"; no code does that.
        if read_source is not None:
            try:
                from core.reads import assess_carrier_callability
                _cc = assess_carrier_callability(read_source, whole_panel=True)
                _carrier = ctx.carrier_result if "carrier_result" in ctx else None
                if isinstance(_carrier, dict):
                    _carrier["read_callability"] = _cc
                    from risk.carrier import attach_read_basis
                    attach_read_basis(_carrier, _cc)
                _c = _cc["counts"]
                log(f"Carrier callability from reads: "
                    f"{_c['screened_negative']} screened negative, "
                    f"{_c.get('alternate_observed', 0)} with the alternate allele in the reads, "
                    f"{_c['not_assessable']} not assessable, {_c.get('estimated', 0)} estimated, "
                    f"{_c['not_covered']} not covered, of "
                    f"{_cc['n_positions']} positions.")
                for _rs, _d in _cc["positions"].items():
                    if _d["state"] == "not_assessable":
                        log(f"  {_d['gene']} {_rs}: {_d['reason']} — reported "
                            f"as not assessed, not as negative.")
                    elif _d["state"] in ("alternate_observed", "estimated"):
                        log(f"  {_d['gene']} {_rs}: {_d['reason']}.")
            except Exception as _ce:
                log(f"  WARNING: carrier callability failed: {_ce}")

        # G3 H-22: the alpha-globin copy number the read scan called, as an informational reproductive record beside the carrier table (labeled Estimated, in no total).
        try:
            from econ.pathways.reproductive.alpha_globin import attach_to_carrier_result
            _carrier_ag: Any = ctx.carrier_result if "carrier_result" in ctx else None
            _rfr = ctx.read_findings_result if "read_findings_result" in ctx else None
            if attach_to_carrier_result(_carrier_ag, _rfr, _resolve_ancestry(ctx.ancestry_result if "ancestry_result" in ctx else None).value):
                log(f"  Alpha-globin reproductive record: {_carrier_ag['alpha_globin_reproductive']['state'].replace('_', ' ')} (from the read copy number)")
        except (KeyError, TypeError, ValueError, AttributeError) as _age:
            log(f"  WARNING: the alpha-globin reproductive record could not be built ({type(_age).__name__})")

        # Reproductive arm: high yield, and the published economics are
        # cost-saving. Carrier frequency varies more than tenfold across
        # populations, so it is conditioned on ancestry rather than averaged.
        if carrier_result and carrier_result.get("carriers"):
            _genes = sorted({c["gene"] for c in carrier_result["carriers"]
                             if c.get("gene")})
            _anc_attr = _resolve_ancestry(ancestry_result)
            _anc = _anc_attr.value
            _rsids = sorted({c["rsid"] for c in carrier_result["carriers"]
                             if c.get("rsid")})
            reproductive_econ = value_carrier_findings(
                _genes, ancestry=_anc, carrier_rsids=_rsids,
                ancestry_provenance=_anc_attr.provenance.value)

            _canonical_ranges(reproductive_econ, _genes, _anc)


            _rng = reproductive_econ.get("scenario_range")
            if _blocked_any := {u.get("gene") for u in
                                (reproductive_econ.get("unpriced") or [])
                                if u.get("blocked_by")}:
                for _g in sorted(_blocked_any):
                    log(f"Reproductive arm: {_g} NOT ASSESSABLE — pricing "
                        f"refused because a required modifier context or cis "
                        f"phase is unresolved. Reported clinically with no "
                        f"dollar figure.")
                reproductive_econ["display"] = {
                    "mode": "not_assessable",
                    "blocked_genes": sorted(_blocked_any),
                    "reference_case": None,
                    "reference_case_status": "not_assessable",
                    "show_legacy_value": False,
                }
                reproductive_econ["total_nmb_status"] = "not_assessable"
            _label_total(reproductive_econ)
            if _rng:
                _log_range(_rng, reproductive_econ, _anc)
            elif not _blocked_any:
                # Only when nothing was blocked. Emitting this beside a
                # NOT ASSESSABLE line called a refused finding a "legacy
                # single-figure path", which contradicted the line above it.
                #
                # And `total_nmb` is None whenever the cost of ACTING on a
                # carrier result is unsourced, which is the normal case. A
                # ",.0f" on None raises, and the except below would have
                # swallowed it as "separate-arm valuation failed" -- so the
                # two states are logged separately rather than formatted
                # through one line.
                if reproductive_econ["total_nmb"] is None:
                    _be = [v for v in
                           (reproductive_econ.get("breakeven_avert_cost")
                            or {}).values() if v is not None]
                    log(f"Reproductive arm ({_anc}): NO NET FIGURE across "
                        f"{reproductive_econ['n_valued']} priced of "
                        f"{len(_genes)} carrier genes — the benefit of "
                        f"averting an affected birth is booked but the cost "
                        f"of averting one is unsourced, so no net value is "
                        f"published."
                        + (f" Breakeven: the averting pathway would have to "
                           f"cost over ${max(_be):,.0f} per use before this "
                           f"stopped paying, against a gross benefit of "
                           f"${reproductive_econ['gross_benefit']:,.0f}."
                           if _be else ""))
                else:
                    log(_legacy_arm_line(reproductive_econ, _anc, len(_genes)))
            if reproductive_econ["n_unpriced"]:
                log(f"  {reproductive_econ['n_unpriced']} carrier gene(s) "
                    f"reported clinically with no dollar figure.")
            _log_penetrance_intervals(reproductive_econ, _rng)
    except Exception as _re:
        log(f"  WARNING: separate-arm valuation failed: {_re}")
    ctx.save(locals(), ("carrier_result", "reproductive_econ", "substitution_econ",))
