# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One canonical set of qualified economic results, built before rendering.

WHAT THIS REPLACES. Measured by `sys.settrace` on `build_html_report`: nine
renderer functions in `report/renderers.py` emit money or QALYs, five fire on
a realistic input, and exactly one of those five consulted a result-level
qualification. The other four constructed their numbers independently, so
attaching a label to them afterwards would decorate a figure nobody had
qualified -- explicitly the wrong fix.

So the direction is inverted. Producer output is converted to
`EconomicResult` objects HERE, with honest dimension statuses, and the
renderers receive the finished set. A renderer that cannot consume it does
not get a label; in PERSONAL_LOCAL it gets SUPPRESSED, because a visible
unqualified dollar figure is the thing this whole tranche exists to prevent.

THE DIMENSION STATUSES ARE MEASURED, NOT FLATTERING. Most surfaces come out
UNRESOLVED, and that is the finding rather than a defect in this module:

  * pooled economics has no modeled usual-care comparator and never calls
    the attribution model;
  * VOI reports an analysis basis, not an evidence qualification;
  * replacement-testing value is a PRICE SUBSTITUTION -- a CMS fee schedule
    against a callset cost -- and carries no health effect at all, so
    `health_effect` is NOT_MODELLED by construction rather than by omission;
  * reproductive value accrues to a different beneficiary and is excluded
    from the personal medical headline by arm, not by qualification.

A truthful UNRESOLVED is the deliverable. Inventing completeness is the
failure mode.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.qualified_surface` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.qualified_surface"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "qualified_surface", _sys.modules[__name__])

import enum
from dataclasses import dataclass, field

from econ.qualification.economic_result import (Dimension, DimensionStatus, EconomicResult,
                                  EconomicResultGateway, Unestablished)
from econ.qualification.result_qualification import TIER_CEILING, ResultQualification


class Surface(enum.Enum):
    """The live user-visible economic surfaces, named by what they emit."""

    PGX_FINDINGS = "pgx_findings"
    POOLED_ECONOMICS = "pooled_economics"
    VALUE_OF_INFORMATION = "value_of_information"
    REPLACEMENT_TESTING = "replacement_testing"
    REPRODUCTIVE = "reproductive"
    PREVENT_ECONOMICS = "prevent_economics"
    DECISION_LAYER = "decision_layer"
    WGS_DECISION = "wgs_decision"
    PERSONAL_ITEMS = "personal_items"
    MODELED_TOTAL = "modeled_total"

    @property
    def renderer(self) -> str:
        return {
            Surface.PGX_FINDINGS: "report/pages/economics/tables.py::build_economics_html",
            Surface.POOLED_ECONOMICS:
                "report/pages/economics/pooled.py::_render_pooled_economics",
            Surface.VALUE_OF_INFORMATION:
                "report/pages/economics/voi.py::build_voi_html",
            Surface.REPLACEMENT_TESTING:
                "report/pages/family.py::build_separate_arms_html",
            Surface.REPRODUCTIVE: "report/pages/family.py::_repro_headline",
            Surface.PREVENT_ECONOMICS:
                "econ/health_economics.py::analyze_personal_economics",
            Surface.DECISION_LAYER:
                "report/pages/economics/pooled.py::_render_decision_layer",
            Surface.WGS_DECISION:
                "report/pages/economics/pooled.py::_render_wgs_decision",
            Surface.PERSONAL_ITEMS:
                "econ/health_economics.py::analyze_personal_economics",
            Surface.MODELED_TOTAL:
                "report/pages/economics/categories.py::render_economic_categories",
        }[self]


def _unresolved_dims(quantity: str, reason: Unestablished, detail: str,
                     *, established: dict | None = None):
    """Dimension statuses with the establishable ones filled in."""
    est = established or {}
    out = []
    for d in EconomicResultGateway.required_dimensions(quantity):
        spec = est.get(d.value)
        if spec:
            out.append(DimensionStatus(d, True, spec[0], spec[1]))
        else:
            out.append(DimensionStatus(d, False, "missing", detail,
                                       unestablished_reason=reason))
    return out


# ── per-surface converters ──────────────────────────────────────────────

#: A contribution that cannot be deduplicated.
#:
#: WHY THIS IS NOT GIVEN A SYNTHETIC KEY. Both summation paths used to
#: fall back to `f"anon:{id(r)}"` -- a CPython memory address. That is
#: unique by construction, so an unkeyed row was GUARANTEED never to
#: collide with anything and therefore always contributed. The guard
#: read as a deduplication and behaved as a bypass.
#:
#: An earlier tranche introduced that fallback to stop unkeyed rows
#: collapsing into one bucket, which was a real defect in the opposite
#: direction. Both directions are wrong. A row whose identity is
#: unknown cannot be shown either to collide or not to collide, so it
#: is excluded from the total and reported.
UNKEYED = None


def headline_key(r) -> str | None:
    """The dedup key for one result, or None when it has no identity.

    The ONE place either summation path decides what a contribution is
    keyed on. Two copies of this expression is how the headline and its
    buckets drifted apart before.
    """
    return str(getattr(r, "benefit_id", "") or "").strip() or UNKEYED


# ══════════════════════════════════════════════════════════════════════════
# IDENTITY RESOLUTION — READ, NEVER INVENT
#
# This layer is DOWNSTREAM of the producers, so it is exactly where
# inventing an identity would be most tempting and most wrong. Every
# function below either finds an authored identity in a registry or
# returns None. None means the result is excluded and reported; it never
# means "substitute the best available string".
#
# Contract: §7.1, §7.5 of docs/evidence/D15-AGGREGATION-SPEC.md
# ══════════════════════════════════════════════════════════════════════════


#: Construct names are used at every build site below; imported once.
from econ.qualification.double_counting import (  # noqa: E402
    AggregationRole, EconomicConstruct as _EC, RefusalGround)
from econ.qualification.perspective import Perspective  # noqa: E402


#: THE PERSPECTIVE A TOTAL IS IN (A17, 2026-11-23). The engine's declared reference case is the health-care sector (the Second
#: Panel's), so the headline and every bucket add the rows that state it, and the rows that state none (disclosed by the additivity
#: verdict, never counted as a second perspective). A row that states another perspective is held out of every total and listed
#: (`QualifiedEconomics.other_perspective_excluded`), as a row of another unit or beneficiary is: a societal figure contains the
#: health-care-sector one, and a person's own costs are a transfer from the payer's side, so adding either is a double count or
#: a category error. The ledger refuses such a subtotal (`MixedPerspectiveSubtotal`); this keeps a report from ever asking it to.
TOTAL_PERSPECTIVES = frozenset({Perspective.HEALTHCARE_SECTOR, Perspective.UNSTATED})


def _in_total_perspective(r) -> bool:
    """A row with no identity states no perspective (the ledger excludes it for that, and says so)."""
    ident = r.economic_identity
    return ident is None or ident.perspective in TOTAL_PERSPECTIVES


def _is_individual_health_arm(r) -> bool:
    """Whether a result belongs to the personal medical reference case.

    THE ARM CHECK NOW LIVES IN THE SUMMATION PATH, and it did not
    before. This module claimed the reproductive arm was "excluded from
    the personal medical headline by ARM rather than by qualification" --
    and that claim was false as implemented. No aggregation path read
    `arm`. The only arm test was inside `EconomicResult.headline_eligible`,
    and `bucket()` passes `headline_only=False`, which switches it off.

    What actually held the reproductive arm out was a hardcoded
    `value=None` and a hardcoded `NON_AGGREGATABLE` -- two one-line
    edits away from a family-cascade value entering a personal medical
    total, which is a category error whatever its evidence quality.
    """
    from econ.qualification.economic_result import on_personal_medical_arm
    return on_personal_medical_arm(getattr(r, "arm", ""))


def _accrues_to_individual(r) -> bool:
    """Whether a result's value accrues to the sequenced individual.

    The beneficiary counterpart of the arm check, in both summation paths.
    Neither read `beneficiary` before, so a qualified value on the
    individual-health arm that accrues to a payer entered the headline and
    the buckets; the reconciliation's counter was the only thing that saw it.
    """
    from econ.qualification.economic_result import accrues_to_the_individual
    return accrues_to_the_individual(getattr(r, "beneficiary", ""))


def _role_for_decision(decision_id: str):
    """The authored aggregation role, or the fail-closed default.

    Roles are AUTHORED UPSTREAM (§2.6). Where an adjudication exists it
    governs. Where none exists the answer is NON_AGGREGATABLE, not
    PRIMARY -- a decision nobody has adjudicated has not been shown
    creditable, and defaulting to PRIMARY would credit it for that
    absence.
    """
    from econ.qualification.double_counting import AggregationRole
    from econ.pathways.open_pathway_adjudication import adjudication
    from econ.pathways.pgx.pgx_pathways import is_lumped
    if is_lumped(decision_id):
        # A union identity deduplicates correctly but describes more
        # than one decision, so it cannot carry a single credit.
        # Spelling-robust: the portfolio registry uses a different
        # spelling of this decision, and a guard keyed on one spelling
        # is one an alternate spelling walks past.
        return AggregationRole.NON_AGGREGATABLE
    adj = adjudication(decision_id)
    if adj is not None:
        return adj.aggregation_role
    return AggregationRole.NON_AGGREGATABLE


def _pgx_identity(benefit_id: str, construct):
    """(identity, source) for one pgx/monogenic/carrier row.

    Returns `(None, <why>)` for every case where no authored identity
    exists, which today includes monogenic and carrier benefit ids: they
    are gene-keyed or state-keyed, and neither names an intervention.
    """
    from econ.qualification.double_counting import EconomicIdentity, IdentitySource
    from econ.pathways.pgx.pgx_pathways import decision_identity
    bid = (benefit_id or "").strip()
    if not bid:
        return None, IdentitySource.MISSING
    if bid.startswith("provisional:"):
        return None, IdentitySource.PROVISIONAL_LABEL_BASED
    pair = decision_identity(bid)
    if pair is None:
        return None, IdentitySource.MISSING
    role = _role_for_decision(bid)

    # THE PAIR IS ONLY ASSERTED WHEN THE DECISION MAY BE CREDITED.
    #
    # Found by a hostile ontology review, and it was a real violation of
    # this project's own rule. Four VALIDATED_REFUSAL pathways were
    # carrying an authored causal pair -- warfarin's said
    # `warfarin_major_bleeding` while its own adjudication says
    # "attaching a major-bleeding cost and utility now would monetize a
    # component the trial looked for and did not establish". The
    # identity asserted precisely the claim the evidence review refused.
    #
    # `DECISION_IDENTITY` remains the registry of NAMEABLE pairs -- it
    # holds real clinical content and a reopened adjudication will need
    # it. What changed is that naming is now conditional on the role,
    # so the two cannot drift apart: a pathway that becomes creditable
    # acquires its pair through this branch rather than having carried
    # one all along.
    if role is not AggregationRole.NON_AGGREGATABLE:
        intervention, outcome = pair
        return (EconomicIdentity(
            economic_pathway_id=bid,
            intervention_id=intervention,
            clinical_outcome_id=outcome,
            economic_construct=construct,
            aggregation_role=role,
            # the drug-gene decisions are priced from payer and provider payments (CMS rates and trial-based event costs):
            # the engine's declared reference case, the health-care sector
            perspective=Perspective.HEALTHCARE_SECTOR),
            IdentitySource.AUTHORITATIVE_REGISTRY)
    return _refusal_identity(bid, construct,
                             ground=_refusal_ground_for(bid))


#: A pathway whose causal chain was explicitly rejected has no
#: intervention and no outcome to name. §7.6 forbids inventing a pair to
#: satisfy the schema -- that would assert the very causal claim the
#: evidence review refused. This reserved value says "explicitly not
#: applicable", which is a different statement from "" (missing).
#:
#: Safe against collision: `aggregate_credits` checks uniqueness only
#: over CONTRIBUTING records, and nothing carrying NON_AGGREGATABLE ever
#: contributes, so two refusals sharing this value never meet.
NO_CAUSAL_CHAIN = "REFUSED_NO_CAUSAL_CHAIN"


def _refusal_ground_for(decision_id: str):
    """WHY this decision cannot be credited, from the adjudication.

    The ground comes from the evidence verdict, not from which
    converter happened to build the row. A single generic sentinel once
    sat on rows refused for non-transportability -- whose causal chain
    exists and is published -- which made the sentinel's own name
    false on most of its uses.
    """
    from econ.qualification.double_counting import RefusalGround
    from econ.pathways.open_pathway_adjudication import EffectVerdict, adjudication
    from econ.pathways.pgx.pgx_pathways import is_lumped
    if is_lumped(decision_id):
        return RefusalGround.NO_CAUSAL_CHAIN
    adj = adjudication(decision_id)
    if adj is None:
        return RefusalGround.NO_CREDITABLE_ADJUDICATION
    if adj.effect_verdict is EffectVerdict.EFFECT_NOT_ESTABLISHED:
        return RefusalGround.EFFECT_NOT_ESTABLISHED
    if adj.effect_verdict is EffectVerdict.EFFECT_SCENARIO_ONLY:
        return RefusalGround.NOT_TRANSPORTABLE
    return RefusalGround.NO_CREDITABLE_ADJUDICATION


def _refusal_identity(pathway_id: str, construct, *, ground=None):
    """Pathway identity for a result that may never be credited."""
    from econ.qualification.double_counting import (AggregationRole, EconomicIdentity,
                                      IdentitySource, RefusalGround,
                                      refusal_sentinel)
    g = ground or RefusalGround.NO_CAUSAL_CHAIN
    sentinel = refusal_sentinel(g, pathway_id)
    return (EconomicIdentity(
        economic_pathway_id=pathway_id,
        intervention_id=sentinel,
        clinical_outcome_id=sentinel,
        economic_construct=construct,
        aggregation_role=AggregationRole.NON_AGGREGATABLE,
        # a refusal credits nothing, so there is no money for it to be whose
        perspective=Perspective.UNSTATED),
        IdentitySource.AUTHORITATIVE_MODEL_SPEC)


def pgx_row_identity(f: dict) -> tuple[str, str]:
    """(benefit id, mechanism) for one `findings_with_economics` row.

    ONE DERIVATION, READ BY EVERY CONSUMER THAT KEYS A ROW. The canonical
    converter below and the cohort projection in `econ/health_economics.py`
    both need the id the canonical set gives a row; a second copy of this
    derivation is how a projection would come to key a finding differently
    from the ledger that decides whether it is credited.
    """
    # MECHANISM COMES FROM THE ROW, NOT FROM THIS FUNCTION'S NAME.
    #
    # `findings_with_economics` is a MIXED list: the producer emits
    # both pgx and monogenic rows into it and labels each one with
    # `kind`. This converter used to hardcode mechanism
    # "pharmacogenomic" for every row it saw, which stamped five
    # monogenic findings -- BRCA1, BRCA2, LDLR, APOB, PCSK9 -- as
    # pharmacogenomic. Their own citations gave it away: Manchanda
    # 2015 is BRCA population testing and Nherera 2011 is FH cascade
    # screening, neither of which is a pharmacogenomic source.
    #
    # It was not cosmetic. `finding_disposition._is_conditional_pgx`
    # gates on mechanism == "pharmacogenomic" and ends in a bare
    # `return True`, so all ten of those rows were classified
    # CONDITIONAL -- "value contingent on a drug not taken". The
    # carrier of a pathogenic BRCA1 variant is not waiting on a
    # prescription; nothing about that finding is contingent.
    kind = str(f.get("kind", "") or "").lower()
    mechanism = "pharmacogenomic" if kind == "pgx" else (
        "monogenic" if kind else "pharmacogenomic")

    # A MISSING BENEFIT ID MUST NOT COLLAPSE INTO ITS NEIGHBORS.
    # `unique_pathways` groups on this key, so every row that lacked
    # one landed in a single bucket and the distinct pathways behind
    # them were counted as one.
    bid = f.get("canonical_benefit_id", "") or ""
    # THE DECISION, NOT THE GENE, WHERE THE REPOSITORY ALREADY KNOWS
    # WHICH DECISION A GENE INFORMS.
    #
    # `SECONDARY_BENEFIT_IDS` exists precisely for this and maps
    # CYP2C9 and VKORC1 to ONE `benefit:pgx:warfarin_dosing`,
    # because they are one warfarin dosing decision. Fabricating an
    # id from the gene symbol instead gave them two ids, and two
    # ids are two economic credits for one averted bleed.
    #
    # Consulted only for pharmacogenomic rows: the map is keyed on
    # the drug decision a gene informs, and a non-pgx finding in the
    # same gene is not that decision.
    if not bid and mechanism == "pharmacogenomic" and f.get("gene"):
        from econ.pathways.pgx.pgx_pathways import (PATHWAYS_BY_GENE,
                                       SECONDARY_BENEFIT_IDS)
        _g = str(f["gene"]).strip().upper()
        bid = SECONDARY_BENEFIT_IDS.get(_g, "")
        if not bid:
            # BOTH registries, because a gene is in exactly one of
            # them. `SECONDARY_BENEFIT_IDS` covers genes with no
            # `DrugGenePathway`; the pathway registry covers the
            # rest. Consulting only the first silently sent TPMT,
            # NUDT15, DPYD, CYP2C19 and HLA-B down the provisional
            # branch -- including the thiopurine pair whose
            # convergence is one of the two cases this work exists
            # to keep correct.
            _pw = PATHWAYS_BY_GENE.get(_g) or PATHWAYS_BY_GENE.get(
                str(f["gene"]).strip())
            if _pw is not None:
                _first = _pw[0] if isinstance(_pw, (list, tuple)) else _pw
                bid = getattr(_first, "economic_benefit_id", "") or ""
    if not bid and f.get("gene"):
        # PROVISIONAL AND FLAGGED AS SUCH. A gene symbol is not an
        # identity -- three familial-hypercholesterolemia genes are
        # one lipid-lowering decision -- so this key can still
        # over-split. It is retained because the alternative today
        # is no key at all, and it is marked so the over-split is
        # countable rather than invisible.
        bid = f"provisional:gene:{mechanism}:{str(f['gene']).lower()}"
    if not bid and not f.get("gene") and kind == "wellness_trait" \
            and f.get("condition"):
        # A WELLNESS TRAIT HAS NO GENE, SO IT NEVER REACHED THE BRANCH ABOVE
        # and entered the ledger with an empty benefit id: three refused
        # trait rows were one unkeyed bucket, rendered as "-". The producer
        # declares the trait's category (`condition`, a stable key into
        # WELLNESS_ECONOMICS), which is the identity it has; keyed on that,
        # provisionally and counted like the gene key, so the over-split
        # risk stays a number. Scoped to wellness_trait: no other gene-less
        # producer declares a stable category.
        from econ.qualification.identity import slug as _slug
        bid = f"provisional:trait:{kind}:{_slug(f['condition'])}"
    return bid, mechanism


def _npv_note(f: dict) -> str:
    """The NPV's label, from the horizon its record states (review Q10, 2026-11-22: it was typed "3-year NPV")."""
    h = f.get("npv_horizon_years")
    return f"{float(h):g}-year NPV" if isinstance(h, int | float) and h > 0 else "NPV"


def from_pgx_rows(rows) -> list[EconomicResult]:
    """PGx rows already carry a derived qualification; reuse it verbatim.

    Deliberately does NOT re-derive: the dedup loop in
    `econ/health_economics.py` is where identity and provenance are both
    known, and a second derivation here could disagree with the one the
    payload already published.
    """
    out = []
    for f in rows or ():
        detail = f.get("result_qualification_detail") or {}
        dims = []
        for d in detail.get("dimensions", ()):
            dim = Dimension(d["dimension"])
            if d.get("established"):
                dims.append(DimensionStatus(dim, True, d.get("tier", "")))
            else:
                dims.append(DimensionStatus(
                    dim, False, d.get("tier", "missing"),
                    d.get("detail", ""),
                    unestablished_reason=Unestablished(
                        d.get("unestablished_reason") or "missing")))
        if not dims:
            dims = _unresolved_dims(
                "NMB", Unestablished.MISSING,
                "row carried no qualification detail")
        bid, mechanism = pgx_row_identity(f)

        common = dict(
            dimensions=dims,
            source_finding=str(f.get("finding") or ""),
            benefit_id=bid,
            mechanism=mechanism, arm="individual_health",
            beneficiary="individual",
            comparator=f.get("comparator", ""),
            provenance=(f.get("provenance_basis", ""),),
            reasons=(f.get("result_qualification_reason", ""),))
        # NOT "NMB", AND CALLING IT THAT WAS THE MOST SERIOUS LABELING
        # DEFECT IN THIS FILE.
        #
        # `outcome_value` is p_rx x p_adr x rrr x adr_cost. The middle
        # three terms ARE a between-arm difference in expected event
        # cost, so the figure is not gross -- an earlier comment here
        # claiming it "prices an averted event" was wrong. What it is
        # NOT is a net monetary benefit, on three counts:
        #
        #   one-sided   only the benefit side; the test cost lives in a
        #               separate field and is never subtracted
        #   mixed base  the benefit is exposure-weighted by p_rx and
        #               the cost is not, so they are not on the same
        #               footing even if someone subtracted them
        #   no health   NMB = WTP x dQALY - dCost. There is no dQALY
        #               term here at all
        #
        # A currency-denominated number is not an NMB because it is
        # denominated in currency.
        _id_off, _src_off = _pgx_identity(bid, _EC.COST_OFFSET_ONLY)
        # WITHHELD IS NOT ZERO. A pathway whose effect was measured and not
        # found has had its `outcome_value` forced to 0 upstream so that it
        # books nothing. Publishing that 0 HERE would assert that the expected
        # cost offset IS zero -- a point estimate -- when the actual state is
        # that no estimate may be published. `POLICY_REFUSAL` is the typed
        # reason for exactly this: "deliberately withheld. A statement about
        # evidence, not a gap in the data."
        #
        # The row still appears, carrying its refusal. It is the NPV below (the
        # personal-horizon one the table prints) that genuinely ceases to exist,
        # because a discounted net cash flow over a withheld benefit is not a quantity.
        # ACTIONABLE BUT UNVALUED IS NOT UNRESOLVED-WITH-A-NUMBER. The
        # producer published no value and says why; without this branch the
        # row surfaced as EXPECTED_COST_OFFSET=None carrying only the generic
        # dimension reasons, so the ledger could not say what was missing.
        # A data gap, typed MISSING -- sourcing the named inputs would change
        # it -- where `cea-refuted` below is a refusal on evidence.
        #
        # AND SO IS EVERY OTHER REFUSED ROW. The registry loop writes 0 over a
        # refused value, and this converter published that 0 as the expected
        # cost offset: CCR5, OPRM1, vitamin D, HFE H63D and MEFV reached the
        # ledger as "$0 UNRESOLVED" after the payload had been fixed to show
        # them as unvalued. The refusal is read from the canonical predicate,
        # not from one basis string; `cea-refuted` keeps its own branch below.
        from econ.pathways.pathway import EconStatus, economic_refusal
        _refused = (economic_refusal(f)
                    if f.get("registry_basis") != "cea-refuted" else None)
        if _refused:
            _why = _refused
            _gap = (str(f.get("econ_status") or "")
                    == EconStatus.ECON_MISSING_PARAMETER.value
                    or f.get("registry_basis") in ("no-declared-anchor",
                                                   "actionable-unvalued")
                    # the pool rule (econ.pool_inputs.refusal_reason): a
                    # verified window, an observed age or sex is missing --
                    # a data gap, not a refusal on principle (round 8)
                    or str(_refused).startswith("Not priced for this person"))
            _kind = Unestablished.MISSING if _gap else \
                Unestablished.POLICY_REFUSAL
            _est = {d["dimension"]: (d.get("tier", ""), d.get("detail", ""))
                    for d in detail.get("dimensions", ())
                    if d.get("established")}
            _unv = dict(common)
            _unv["reasons"] = (_why,)
            for _q, _construct, _notes in (
                    ("EXPECTED_COST_OFFSET", _EC.COST_OFFSET_ONLY, ()),
                    ("NPV_BENEFIT_MINUS_SPEND",
                     _EC.NET_CASH_FLOW_NO_HEALTH_TERM,
                     (_npv_note(f), "positive = saving",
                      "not valued"))):
                _id, _src = _pgx_identity(bid, _construct)
                _unv["dimensions"] = _unresolved_dims(
                    _q, _kind, _why, established=_est)
                out.append(EconomicResultGateway.build(
                    _q, None, "USD", economic_identity=_id,
                    identity_source=_src, notes=_notes, **_unv))
            continue
        if f.get("registry_basis") == "cea-refuted":
            _why = str(f.get("cea_reason") or
                       "the effect was measured and not found")
            _refused_common = dict(common)
            _refused_common["dimensions"] = _unresolved_dims(
                "EXPECTED_COST_OFFSET", Unestablished.POLICY_REFUSAL, _why)
            out.append(EconomicResultGateway.build(
                "EXPECTED_COST_OFFSET", None, "USD",
                economic_identity=_id_off, identity_source=_src_off,
                **_refused_common))
            # THE NPV IS A REFUSED CLAIM, NOT AN ABSENT ONE. `npv_3year` is
            # None upstream because a discounted net cash flow over a
            # withheld benefit is not a quantity -- but the CLAIM still
            # exists and is being declined, which is what the surface
            # records. Publishing 0.0 would fabricate a defined NPV;
            # dropping the row would report that the model never ran, and
            # "36/36 executed" is an invariant this repository keeps
            # deliberately: a function that refuses to publish is not a
            # function that failed.
            _id_npv, _src_npv = _pgx_identity(
                bid, _EC.NET_CASH_FLOW_NO_HEALTH_TERM)
            _npv_common = dict(common)
            _npv_common["dimensions"] = _unresolved_dims(
                "NPV_BENEFIT_MINUS_SPEND", Unestablished.POLICY_REFUSAL, _why)
            out.append(EconomicResultGateway.build(
                "NPV_BENEFIT_MINUS_SPEND", None, "USD",
                economic_identity=_id_npv, identity_source=_src_npv,
                # The sign convention belongs to the LABEL, not to the
                # value: it must be stated even when no number is published,
                # or a refused NPV becomes the one row where the two
                # conventions are not distinguished.
                notes=(_npv_note(f), "positive = saving",
                       "withheld: benefit refused"),
                **_npv_common))
            continue
        # NOT ESTABLISHED, AND NOT A REFUSAL EITHER. A pathway whose event
        # cost has no source publishes no offset and says so. Both dollar
        # quantities are emitted as typed data gaps -- MISSING, because
        # sourcing the cost would change them -- rather than the offset as a
        # bare None and the NPV dropped, which would report that the model
        # never ran. (The thiopurine reaction was the case until 2026-10-15;
        # under the project's rule that everything has a cost it now carries a
        # LABELLED_DEFAULT, which is priced below and says so on its rows.)
        if f.get("cost_offset_state") == "NOT_ESTABLISHED":
            _why = str(f.get("cost_offset_reason")
                       or "the event cost is not established")
            _est = {d["dimension"]: (d.get("tier", ""), d.get("detail", ""))
                    for d in detail.get("dimensions", ())
                    if d.get("established")}
            _gap = dict(common)
            _gap["reasons"] = (_why,)
            for _q, _construct, _notes in (
                    ("EXPECTED_COST_OFFSET", _EC.COST_OFFSET_ONLY, ()),
                    ("NPV_BENEFIT_MINUS_SPEND",
                     _EC.NET_CASH_FLOW_NO_HEALTH_TERM,
                     (_npv_note(f), "positive = saving",
                      "not valued: event cost not established"))):
                _id, _src = _pgx_identity(bid, _construct)
                _gap["dimensions"] = _unresolved_dims(
                    _q, Unestablished.MISSING, _why, established=_est)
                out.append(EconomicResultGateway.build(
                    _q, None, "USD", economic_identity=_id,
                    identity_source=_src, notes=_notes, **_gap))
            continue
        # A DEFAULT SAYS SO WHEREVER IT IS PRINTED (the project's rule: every
        # finding priced, defaults labeled). Both dollar rows carry it.
        _default = ((f"labeled default: {f.get('cost_offset_reason')}",)
                    if f.get("cost_offset_state") == "LABELLED_DEFAULT"
                    else ())
        out.append(EconomicResultGateway.build(
            "EXPECTED_COST_OFFSET", f.get("outcome_value"), "USD",
            economic_identity=_id_off, identity_source=_src_off,
            # The cost of acting, printed beside the offset in the table.
            components=(
                (("INTERVENTION_COST", float(f["intervention_cost"])),)
                if isinstance(f.get("intervention_cost"), (int, float))
                else ()),
            notes=_default, **common))

        # THE DISCOUNTED FIGURE MUST BE IN THE CANONICAL SET TOO.
        #
        # Found by running the proof §27 requires -- perturb a registered
        # parameter, then check the RENDERED qualified result changes.
        # Overriding `discount_rate` moved `npv_3year` from -559.96 to
        # -910.73 and the rendered HTML did not change one byte, because
        # this converter carried only `outcome_value`, which is not
        # discount-sensitive. So the PSA fix made to `calculate_npv` in the
        # previous tranche reached the row and stopped there.
        #
        # A sensitivity analysis over a number the reader never sees is not
        # a sensitivity analysis.
        # THE NPV THE TABLE PRINTS: the personal sheet's convention (review Q10; `npv_3year`
        # stays in the payload as the true 3-year figure, decided by the coordinator on the
        # project delegation, 2026-11-23).
        if f.get("npv_personal_horizon") is not None:
            # NOT "dCost" EITHER, AND THE SIGN IS THE REASON.
            # `calculate_npv` returns `benefit - spend`, so POSITIVE
            # means a saving. The two-arm model computes
            # `incremental_cost = test_cost - averted`, where POSITIVE
            # means costlier. Publishing both under one label put two
            # opposite conventions into the same currency bucket, where
            # a saving and a cost increase are indistinguishable and
            # partially cancel when summed.
            #
            # It is also a NET figure, not a cost: it already has the
            # benefit inside it. Named for what it is.
            _id_npv, _src_npv = _pgx_identity(
                bid, _EC.NET_CASH_FLOW_NO_HEALTH_TERM)
            out.append(EconomicResultGateway.build(
                "NPV_BENEFIT_MINUS_SPEND", float(f["npv_personal_horizon"]), "USD",
                economic_identity=_id_npv, identity_source=_src_npv,
                uncertainty="discounted at econ.params.discount_rate; "
                            "responds to PSA and tornado overrides. "
                            "SIGN: positive is a saving, opposite to "
                            "the incremental-cost convention",
                notes=(_npv_note(f), "positive = saving") + _default,
                **common))
    return out


def from_pooled_economics(voi_result) -> list[EconomicResult]:
    """ΔLY, ΔQALY, ΔCost and NMB from the pooled/structural block.

    All four are UNRESOLVED, and the reason differs by quantity: the ΔLY
    has no registered survival evidence, and the other three have no
    modeled comparator and no attribution. Naming them separately is the
    point -- a single "unresolved" would hide which claim to go fix.
    """
    pooled = ((voi_result or {}).get("pooled_economics") or {})
    # NO POOL, NO POOLED RESULT. With every candidate row refused the engine
    # still returns a CEA -- the test cost against nothing -- and copying it
    # here put a negative NMB on the canonical surface for a strategy no
    # finding entered. The three pooled quantities are withheld, not zeroed:
    # the benefit they would net against the test cost is unestablished.
    _pool_ok = bool(pooled.get("available"))
    _no_pool = str(pooled.get("unavailable_reason") or pooled.get("reason")
                   or "no pooled model was produced")
    cea = (pooled.get("cea") or {}) if _pool_ok else {}
    # THE LIFE-YEARS KEY IS NOT IN `cea`. CEAResult.to_dict emits strategy,
    # incremental_cost, incremental_qaly, icer, icer_note, inmb, wtp and
    # verdict -- and no incremental_life_years. Reading it from `cea`
    # returned None in every production run, and the reason attached to
    # that None blamed an empty survival registry, which is separately
    # true and was not why the value was absent. A converter reading a key
    # its producer never writes is a defect wearing a refusal's clothes.
    #
    # The quantity does exist, one dict away, written at econ/markov.py:276.
    # It arrives carrying its own caveat and `life_years_evidence_qualified`
    # False, so surfacing it produces a number that still cannot book --
    # which is the honest state rather than a silent None.
    _markov = (voi_result or {}).get("markov") or {}
    # NO POOL, NO LIFE-YEARS EITHER (audit 2026-09-27): the Markov arm takes
    # no finding input, so with no finding in the pool its 0.2988 was a
    # property of the age and threshold, printed on every report
    _ly = _markov.get("incremental_life_years") if _pool_ok else None
    _ly_qualified = bool(_markov.get("life_years_evidence_qualified"))
    out = []
    spec = (("ΔLY", _ly, "life-years",
             Unestablished.MISSING if _ly is None else Unestablished.NOT_MODELLED,
             (_no_pool + "; the Markov arm's life-year difference takes no "
              "finding input, so it is not shown" if not _pool_ok else
              "the pooled CEA does not produce a life-year difference at "
              "all -- CEAResult carries no such field -- and no survival "
              "evidence is registered on any pathway"
              if _ly is None else
              "life-years come from the Markov arm, which reports "
              "life_years_evidence_qualified=false: its mortality constants "
              "are unregistered, so the number is shown and not bookable. "
              "NOT GENOME-ATTRIBUTABLE: that arm takes only age and "
              "willingness to pay, never a finding, so the same "
              "life-year difference appears for every genome at this age and "
              "threshold")),
            # COMPARATOR IDENTIFIED, NOT TRANSFERABLE. These two said no
            # comparator was modeled, which read as though nobody had
            # looked. Two published costed arms exist and are now carried
            # in econ/usual_care_comparator.py -- TAILOR-PCI against
            # conventional clopidogrel, whose primary endpoint was NOT
            # significant, and POPular Genetics against universal potent
            # P2Y12, which was dominant. What stands between the published
            # figures and this model is nameable rather than unknown:
            # Dutch euros at an unstated price year, discounted 4% and
            # 1.5% against this engine's 3% and 3%.
            ("ΔQALY", cea.get("incremental_qaly"), "QALY",
             Unestablished.NOT_MODELLED if _pool_ok else Unestablished.MISSING,
             "comparator identified and not transferable as published: "
             "POPular Genetics (PMID 34490590) prices a de-escalation arm "
             "against universal potent P2Y12 at +0.00898 QALY per patient, "
             "in Dutch euros at an unstated price year discounted "
             "4%/1.5%; TAILOR-PCI (PMID 32840598) prices the MACE-aversion "
             "arm and its primary endpoint was not significant"
             if _pool_ok else _no_pool),
            ("ΔCost", cea.get("incremental_cost"), "USD",
             Unestablished.NOT_MODELLED if _pool_ok else Unestablished.MISSING,
             "comparator identified and not transferable as published: "
             "POPular Genetics reports EUR 725.55 saved per patient "
             "against universal potent P2Y12, at an unstated price year "
             "and a discount rate this engine does not use"
             if _pool_ok else _no_pool),
            ("NMB", cea.get("inmb"), "USD",
             Unestablished.NOT_MODELLED if _pool_ok else Unestablished.MISSING,
             "inherits the unresolved comparator and attribution of its "
             "ΔQALY and ΔCost inputs" if _pool_ok else _no_pool))
    # Printed beside the pooled NMB, so carried on it as components with its
    # state: the cost averted inside ΔCost, and the probabilistic mean, a
    # second estimator of the same NMB. Neither is a result of its own.
    _nmb_parts = tuple(
        (q, float(v)) for q, v in (
            ("COST_AVERTED", cea.get("cost_averted")),
            ("PSA_MEAN_NMB", (pooled.get("psa") or {}).get("mean_inmb")))
        if isinstance(v, (int, float)))
    # CANONICAL IDENTITY PER QUANTITY. These four rows entered
    # aggregation with no identity at all, which meant the fallback key
    # grouped them together purely because their metadata was missing --
    # the same collapse that once made unrelated findings look like one
    # pathway. They belong to one pooled analysis and each reports a
    # different quantity, so they share a prefix and differ by quantity.
    _pooled_ids = {
        "ΔLY": "benefit:pooled:incremental_life_years",
        "ΔQALY": "benefit:pooled:incremental_qaly",
        "ΔCost": "benefit:pooled:incremental_cost",
        "NMB": "benefit:pooled:net_monetary_benefit",
    }
    _pooled_constructs = {
        "ΔLY": _EC.HEALTH_QUANTITY_NOT_MONETISED,
        "ΔQALY": _EC.HEALTH_QUANTITY_NOT_MONETISED,
        "ΔCost": _EC.INCREMENTAL_COST_ONLY,
        "NMB": _EC.NET_MONETARY_BENEFIT_QALY_BASED,
    }
    for quantity, value, unit, reason, detail in spec:
        _pid = _pooled_ids.get(quantity, "")
        # Every pooled row derives UNRESOLVED and is published "for
        # reconciliation only; not bookable". So none carries a causal
        # pair: a comparator was identified and found not transferable
        # as published, which is a refusal, not a pending lookup.
        _pi, _psrc = (_refusal_identity(
            _pid, _pooled_constructs.get(quantity,
                                         _EC.HEALTH_QUANTITY_NOT_MONETISED))
            if _pid else (None, None))
        out.append(EconomicResultGateway.build(
            quantity, None if value is None else float(value), unit,
            economic_identity=_pi, identity_source=_psrc,
            benefit_id=_pid,
            dimensions=_unresolved_dims(quantity, reason, detail),
            arm="individual_health", beneficiary="individual",
            reasons=(detail,),
            notes=("value shown for reconciliation only; not bookable",),
            components=(_nmb_parts if quantity == "NMB" else ())))
    return out


#: The canonical results the headline area and the probability statements
#: restate. Defined here once; the renderers, the anchor helper and the
#: benchmark package import them.
POOLED_NMB_ID = "benefit:pooled:net_monetary_benefit"
VOI_ID = "benefit:meta:value_of_information"


def claim_qualified(qualified, benefit_id: str) -> bool:
    """Whether the canonical result a claim restates is itself
    evidence-qualified, with a value.

    A claim is released by its own quantity, never by another's. Gating the
    pooled model's verdict, probability of cost-effectiveness and
    number-needed-to-screen on "some headline exists" let a qualified $100
    elsewhere republish all of them, although none of them became any better
    supported.
    """
    from econ.qualification.result_qualification import ResultQualification as Q
    return any(r.benefit_id == benefit_id and r.value is not None
               and r.qualification.status is Q.EVIDENCE_QUALIFIED
               for r in getattr(qualified, "results", ()) or ())


def from_voi(voi_result) -> list[EconomicResult]:
    """Value of information.

    `testing_decision` carries `observed_basis` / `prospective_basis` --
    which population the number describes. That is an ANALYSIS BASIS, not
    an evidence qualification, and treating it as one is the specific
    confusion this conversion removes.
    """
    v = voi_result or {}
    if not v:
        return []
    _vo, _vosrc = _refusal_identity("benefit:meta:value_of_information",
                                    _EC.VALUE_OF_INFORMATION_EX_POST)
    # NOTHING PRICED IS A DIFFERENT REASON FROM UNQUALIFIED. With every row
    # refused the model's "value of the genome" is the test cost against
    # nothing -- -$599 with a zero-width interval -- which is not an
    # unqualified estimate of anything. Both are the same typed gap: the
    # model does not produce a qualified VOI.
    _why = _voi_gap(v)
    # The analysis-basis clause stays on every VOI row: it is what the
    # quantity IS, whichever reason it is absent for, and it is what types
    # the row's blocker.
    if _why != UNQUALIFIED_VOI:
        _why = f"{_why}; {UNQUALIFIED_VOI}"
    return [EconomicResultGateway.build(
        "VOI", None, "USD",
        economic_identity=_vo, identity_source=_vosrc,
        # CANONICAL, not blank. A row entering economic aggregation with
        # no identity cannot be shown not to collide with another, and
        # the fallback key groups unrelated rows purely because their
        # metadata is missing.
        benefit_id="benefit:meta:value_of_information",
        dimensions=_unresolved_dims("VOI", Unestablished.NOT_MODELLED, _why),
        arm="individual_health", beneficiary="individual",
        reasons=(f"value of information is not established: {_why}",))]


#: Why the value of information is absent when no finding is priced.
NO_PRICED_VOI = ("no finding in the value-of-information model carries a priced "
                 "value, so the only figure that model can compute is the test "
                 "cost set against nothing; rows of the modeled total, if any, "
                 "are reported on their own")
#: Why it is absent when findings are priced but none is qualified.
UNQUALIFIED_VOI = ("the VOI block reports an analysis basis, not an "
                   "evidence qualification; no comparator or attribution is "
                   "established")


def _voi_gap(v: dict) -> str:
    """The one reason a VOI is not a stated value, for both the canonical
    row and `voi_state`."""
    priced = any(not r.get("econ_inert") for r in (v.get("nmb_rows") or ()))
    return UNQUALIFIED_VOI if priced else NO_PRICED_VOI


def voi_state(voi_result) -> dict:
    """THE value-of-information state, stated once for every consumer.

    The AI prompt, the chat context, the run log, the HTML section, the
    payload and the PDF each formatted `voi_expost_mean` themselves, and so
    each printed "expected value of the genome = -$599 (95% CI -$599 to
    -$599)" for a genome with nothing priced: a figure the canonical set had
    already declined. They now print `statement`, derived from the one
    canonical VOI result. A dollar figure appears only when that result is
    evidence-qualified and carries a value; an interval only when it has
    width.
    """
    from econ.qualification.result_qualification import ResultQualification as Q
    v = voi_result or {}
    rows = from_voi(v)
    r = rows[0] if rows else None
    if (r is not None and r.value is not None
            and r.qualification.status is Q.EVIDENCE_QUALIFIED):
        lo, hi = v.get("voi_ci_low"), v.get("voi_ci_high")
        ci = ((float(lo), float(hi)) if isinstance(lo, (int, float))
              and isinstance(hi, (int, float)) and lo < hi else None)
        from core.format import money as _usd
        return {"established": True, "value": float(r.value), "ci": ci,
                "reason": "",
                "statement": ("Value of information: " + _usd(r.value)
                              + (f" (95% CI {_usd(ci[0])} to {_usd(ci[1])})"
                                 if ci else
                                 " (interval not characterized)"))}
    reason = (_voi_gap(v) if r is not None else
              str(v.get("reason") or "no value-of-information model was run"))
    return {"established": False, "value": None, "ci": None,
            "reason": reason,
            "statement": f"Value of information: not established ({reason})"}


def from_replacement_testing(substitution_econ) -> list[EconomicResult]:
    """Replacement/testing value: a PRICE substitution, not health value.

    `health_effect` is NOT_MODELLED by construction. This surface compares
    a fee schedule to a callset cost; it makes no claim about anyone's
    health, and §10 is explicit that it must not imply one.
    """
    s = substitution_econ or {}
    total = s.get("total_usd")
    # NOT APPLICABLE IS NOT ZERO. For a chip input the arm reports 0.0 with
    # an exclusion reason -- a consumer array substitutes for no clinical
    # assay -- and that 0 was published as "ΔCost: $0".
    if s.get("excluded_reason"):
        total = None
    dims = _unresolved_dims(
        "ΔCost", Unestablished.NOT_MODELLED,
        (s.get("excluded_reason") or "price substitution only"), established={
            "identity": ("definitional", "replacement testing arm"),
            "decision": ("definitional", "tests that need not be re-run"),
            "provenance": ("published", s.get("basis", "fee schedule")),
        })
    # NO CLINICAL OUTCOME EXISTS HERE, AND AUTHORING ONE WOULD BE
    # FABRICATION RATHER THAN LOOKUP. This surface compares a fee
    # schedule to a callset cost and models no health effect at all, so
    # the refusal sentinel is the honest value -- not a placeholder
    # awaiting a better answer.
    _ri, _rsrc = _refusal_identity("benefit:replace:testing",
                                   _EC.COST_OFFSET_ONLY)
    return [EconomicResultGateway.build(
        "ΔCost", None if total is None else float(total), "USD",
        economic_identity=_ri, identity_source=_rsrc,
        dimensions=dims, benefit_id="benefit:replace:testing",
        mechanism="replacement_testing", arm="replacement_testing",
        beneficiary="payer", comparator=str(s.get("basis", "")),
        provenance=(str(s.get("basis", "")),),
        reasons=((s["excluded_reason"],) if s.get("excluded_reason") else
                 ("cost substitution against a fee schedule. This is NOT a "
                  "health benefit: no health effect is modeled, so it "
                  "cannot enter a clinical-value headline.",)))]


def from_reproductive(reproductive_econ) -> list[EconomicResult]:
    """Reproductive value: separate beneficiary, separate arm.

    Excluded from the personal medical headline by ARM rather than by
    qualification, because even a perfectly evidenced reproductive value
    accrues to a prospective child and adding it to a personal medical
    total would be a category error.
    """
    r = (reproductive_econ or {})
    disp = r.get("display") or {}
    tier = str(disp.get("qaly_evidence_tier", "")).lower()
    # ITS OWN PATHWAY AND ITS OWN CONSTRUCT. The reproductive arm is a
    # cost-consequence result for a different beneficiary; carrying a
    # value-of-information identity here would have merged two unrelated
    # decisions under one id -- which is what happened when this patch
    # first matched the wrong surface, and is exactly the failure the
    # construct separation exists to prevent.
    # THE GENES THIS ARM PRICES, NOT A CONSTANT. The id was hardcoded to
    # CFTR, so an HFE or MEFV carrier's reproductive arm was published as
    # "cftr_partner_screening".
    _genes = sorted({str(f.get("gene")).lower() for f in (r.get("findings")
                                                          or ())
                     if f.get("gene")})
    _bid = ("benefit:reproductive:" + ("_".join(_genes) + "_" if _genes
                                       else "") + "partner_screening")
    _rp, _rpsrc = _refusal_identity(_bid, _EC.COST_CONSEQUENCE_UNCOMBINED)
    return [EconomicResultGateway.build(
        "NMB", None, "USD",
        economic_identity=_rp, identity_source=_rpsrc,
        dimensions=_unresolved_dims(
            "NMB", Unestablished.MISSING,
            f"reference case {disp.get('reference_case_status', 'unknown')}; "
            f"qaly evidence tier {tier or 'unstated'}"),
        benefit_id=_bid,
        mechanism="reproductive", arm="reproductive",
        beneficiary="prospective_child",
        reasons=("reproductive value accrues to a different beneficiary and "
                 "is never additive to the personal medical reference "
                 "case",),
        notes=("additive_to_reference_case=false",))]


def from_prevent(personal_econ) -> list[EconomicResult]:
    """PREVENT economics: a POLICY refusal, not a data gap.

    The risk equation is verified; the economic linkage is not, and three
    named chain links block it. Refusal rather than unresolved, because
    this is a statement about evidence rather than a missing input.
    """
    _pv = {"ΔQALY": _EC.HEALTH_QUANTITY_NOT_MONETISED,
           "ΔCost": _EC.INCREMENTAL_COST_ONLY,
           "NMB": _EC.NET_MONETARY_BENEFIT_QALY_BASED}
    # A POLICY REFUSAL, SO NO CAUSAL PAIR. The pathway is adjudicated
    # REFUTED with structurally zero incremental attribution, so naming
    # an intervention and an outcome here would assert the causal link
    # the refusal specifically rejects -- and the choice between
    # lipid-lowering and blood-pressure control would be a judgment
    # made to fill a schema field.
    _pi = {q: _refusal_identity("benefit:prevent:ascvd_primary_prevention",
                                c) for q, c in _pv.items()}
    return [EconomicResultGateway.refused(
        q, unit,
        economic_identity=_pi[q][0], identity_source=_pi[q][1],
        reason=("PREVENT risk equation is verified; its economic linkage is "
                "not. Three chain links are unevidenced: no "
                "risk-reclassification analysis exists, the 7.5% threshold "
                "is unregistered, and relative-to-absolute composition is "
                "an assumption (P0-7a/b/c)."),
        benefit_id="benefit:prevent:ascvd_primary_prevention",
        mechanism="individual_health", arm="individual_health",
        beneficiary="individual")
        for q, unit in (("ΔQALY", "QALY"), ("ΔCost", "USD"), ("NMB", "USD"))]


# ── the canonical collection and the headline rule ──────────────────────

#: The brief's economic states, in one vocabulary (§12).
ECONOMIC_STATES = ("QUALIFIED", "TRUE_ZERO", "UNRESOLVED", "REFUSED",
                   "ACTIONABLE_BUT_UNVALUED", "INFORMATION_ONLY",
                   "DIFFERENT_BENEFICIARY", "CONTEXT_CONDITIONAL",
                   "NO_ECONOMIC_PATHWAY")

#: The arm of a value that holds only once a stated clinical context is met
#: (an MH-susceptible carrier, a primary PCI in a potent-P2Y12 system): the
#: person's value, but not the person's expected value, so outside the
#: headline by arm, and CONTEXT_CONDITIONAL rather than another beneficiary's.
CONTEXT_CONDITIONAL_ARM = "context_conditional"


def economic_state(r) -> str:
    """What a canonical result IS economically. Derived, never asserted.

    Read from the qualification, the kind of gap, the arm and the value:
    no producer can declare its own state. NO_ECONOMIC_PATHWAY never arises
    here -- a finding with no pathway produces no result, and is reported in
    the not-monetized ledger instead.
    """
    from econ.qualification.result_qualification import ResultQualification as Q
    if (r.arm == CONTEXT_CONDITIONAL_ARM
            and r.beneficiary in ("", "individual")):
        return "CONTEXT_CONDITIONAL"
    if (r.arm not in ("", "individual_health")
            or r.beneficiary not in ("", "individual")):
        return "DIFFERENT_BENEFICIARY"
    if r.quantity == "VOI":
        return "INFORMATION_ONLY"
    st = r.qualification.status
    if st is Q.EVIDENCE_QUALIFIED:
        return "TRUE_ZERO" if r.value == 0 else "QUALIFIED"
    if st is Q.REFUSED:
        return "REFUSED"
    dims = {d.dimension: d for d in r.qualification.dimensions}
    decided = dims.get(Dimension.DECISION)
    if (r.value is None and decided is not None and decided.established
            and any(not d.established
                    and d.unestablished_reason is Unestablished.MISSING
                    for d in dims.values())):
        return "ACTIONABLE_BUT_UNVALUED"
    return "UNRESOLVED"


def _slug(text) -> str:
    import re
    return re.sub(r"[^a-z0-9]+", "_", str(text or "").lower()).strip("_")[:48]


def from_personal_items(personal_econ) -> list[EconomicResult]:
    """The personal sheet's booked items, in the one canonical set.

    `total_net` was summed outside every qualified surface, so the figure the
    main report printed as its individual subtotal carried no qualification
    and no benefit id. Each item is now one NMB result. Its constants carry
    no registered source, so provenance is an assumption; no usual-care
    comparator or attribution is modeled, so it is UNRESOLVED and never
    headline-eligible. An item without a declared pathway id gets a
    `legacy:` id, so the identity gap stays countable rather than hidden.
    """
    from econ.qualification.double_counting import IdentitySource
    out: list[EconomicResult] = []
    for it in (personal_econ or {}).get("items") or ():
        pid = str(it.get("economic_pathway_id") or "")
        declared = bool(pid) and not it.get("pathway_id_is_legacy", True)
        # Digits stripped from the label part: a figure inside a finding's
        # caption must not change its identity when the figure changes.
        _label = "".join(c for c in str(it.get("finding") or "")
                         if not c.isdigit())
        bid = pid if declared else (f"legacy:personal:"
                                    f"{_slug(it.get('category'))}:"
                                    f"{_slug(_label)}")
        why = ("personal-sheet item: its constants carry no registered "
               "source, and no usual-care comparator or attribution is "
               "modeled")
        dims = _unresolved_dims(
            "NMB", Unestablished.MISSING, why,
            established={
                "identity": (("derived" if declared
                              else "legacy_display_identity"),
                             "declared pathway id" if declared
                             else "label-derived id"),
                "provenance": ("assumption", "unregistered constants")})
        out.append(EconomicResultGateway.build(
            "NMB", float(it.get("net") or 0.0), "USD", dimensions=dims,
            source_finding=str(it.get("finding") or ""),
            benefit_id=bid, mechanism="personal_sheet",
            arm="individual_health", beneficiary="individual",
            provenance=(str(it.get("basis") or "")[:200],),
            reasons=(why,), economic_identity=None,
            identity_source=IdentitySource.PROVISIONAL_LABEL_BASED,
            notes=("10-year horizon", "net of the intervention cost"),
            # The parts the sheet prints beside the net figure, carried on
            # it with its state rather than as results of their own.
            components=tuple(
                (q, float(it[k])) for q, k in (
                    ("COST_AVERTED", "avoided"),
                    ("QALY_VALUE", "qaly_value"),
                    ("INTERVENTION_COST", "intervention"))
                if isinstance(it.get(k), (int, float)))))
    return out


# ══════════════════════════════════════════════════════════════════════════
# THE MODELED TOTAL (2026-09-27)
#
# `econ.modeled_total` values every finding once per clinical decision and
# was never converted: `collect()` received it inside `voi_result` and no
# converter read it, so a selected carrier decision carrying $90,492 reached
# one renderer, under a hardcoded "MODELED, UNRESOLVED" pill, while the
# canonical set -- and every page built from it -- said nothing qualified.
#
# Nothing is promoted here. Each row's dimensions are derived from what the
# row itself carries -- its inputs' tiers, its decision gap, its source's
# comparator, its authored identity (econ.modeled_identity) -- by one generic
# rule, and the weakest dimension decides. Because the row's own status was
# computed from the same inputs (`modeled_total.status_of`: any assumption
# input makes it research), a row the modeled total calls evidence-supported
# derives EVIDENCE_QUALIFIED here and a research row derives
# ASSUMPTION_DRIVEN, with its binding input named. An age stated for the run
# (`--age-source`) is such an input.
# ══════════════════════════════════════════════════════════════════════════

#: Each modeled-total list, in the ledger: (key, arm, beneficiary). Selected
#: decisions are the person's credits; an alternative is a second model or
#: strategy of the same decision, displayed and never credited; a
#: conditional value holds only in its stated context, so it sits on its own
#: arm; the cascade accrues to relatives.
MODELED_LISTS = (("decisions", "individual_health", "individual"),
                 ("alternatives", "individual_health", "individual"),
                 ("conditional", CONTEXT_CONDITIONAL_ARM, "individual"),
                 ("other_beneficiaries", "family_cascade", "relatives"))

_NOT_CALCULATED = "NOT CALCULATED"


def _modeled_value(key: str, row: dict):
    if key == "conditional":
        v = row.get("value_if_context")
    elif key == "other_beneficiaries":
        v = row.get("value")
    else:
        v = row.get("nmb")
    if row.get("today_missing") or row.get("status") == _NOT_CALCULATED:
        return None
    return None if v is None else float(v)


def _modeled_dims(key: str, row: dict, value) -> list:
    """The eight claims, from the row's own evidence. One rule for every row."""
    from econ.totals.modeled_total import (BASIS_MEASURED_NULL, BASIS_NO_CHANGE,
                                    GAP_DECISION)
    inputs = [i for i in row.get("inputs") or () if isinstance(i, dict)]
    assumed = [i for i in inputs if i.get("tier") == "assumption"]
    ident = row.get("identity") or None
    ctx = row.get("model_context") or {}
    basis = str(row.get("basis") or "")
    E = lambda d, tier, detail: DimensionStatus(d, True, tier, detail)
    M = lambda d, why, r=Unestablished.MISSING: DimensionStatus(
        d, False, "missing", why, unestablished_reason=r)
    dims = []
    dims.append(E(Dimension.IDENTITY, "definitional",
                  f"{ident['intervention_id']} / {ident['clinical_outcome_id']}"
                  f" (authored at the producer)") if ident else
                M(Dimension.IDENTITY, "no causal pair is authored for this "
                                      "decision; excluded from the ledger"))
    low = [i for i in assumed if "low confidence" in str(i.get("name"))]
    dims.append(E(Dimension.CLINICAL_STATE, "assumption",
                  "genotype called with low confidence") if low else
                E(Dimension.CLINICAL_STATE, "published",
                  "the finding's classification gates this row"))
    gap = [i for i in assumed if i.get("gap") == GAP_DECISION]
    if value is None and key in ("decisions", "alternatives"):
        dims.append(M(Dimension.DECISION, str(
            row.get("today_reason") or "the chance this decision arises is "
            "not sourced, so its expected value is not calculated")))
    elif gap:
        dims.append(E(Dimension.DECISION, "assumption", str(gap[0].get("name"))))
    else:
        dims.append(E(Dimension.DECISION, "published",
                      str(row.get("label") or row.get("decision") or "")))
    comp = ctx.get("comparator")
    # A COMPARATOR THE ROW CALLS AN ASSUMPTION IS NOT THE SOURCE'S (second reading, 2026-10-23: the dossier card marked "no surveillance" evidence
    # qualified beside the row's own assumption-tier input "comparator: no surveillance"). The row's provenance dimension was already the weakest
    # tier through that input, so this corrects the label and moves no row between qualifications.
    comp_assumed = next((i for i in assumed if str(i.get("name") or "").lower().startswith("comparator:")), None)
    dims.append(E(Dimension.COMPARATOR, "assumption", f"{comp}: an assumption of this model, not the source's comparator arm")
                if comp_assumed is not None and comp else
                E(Dimension.COMPARATOR, "published", f"{comp} (the source's "
                                                     "comparator arm)")
                if comp else
                E(Dimension.COMPARATOR, "published", "the source's comparator "
                                                     "arm")
                if row.get("sources") else
                M(Dimension.COMPARATOR, "no source names the comparator"))
    h = row.get("health") or {}
    if basis == BASIS_MEASURED_NULL:
        he = "measured null: the trial found no effect"
    elif basis == BASIS_NO_CHANGE:
        he = "guideline: no change in care"
    elif h.get("dqaly") is not None:
        he = f"ΔQALY {h['dqaly']:g} per {ctx.get('per') or 'person'}"
    else:
        he = "the source's health effect, inside its estimate"
    dims.append(E(Dimension.HEALTH_EFFECT, "published", he)
                if row.get("sources") else
                M(Dimension.HEALTH_EFFECT, "no source for the health effect"))
    dims.append(E(Dimension.ATTRIBUTION, "published",
                  "the source's comparator is the same person without the "
                  f"finding acted on (per {ctx.get('per') or 'person'})")
                if row.get("sources") else
                M(Dimension.ATTRIBUTION, "no source attributes the change"))
    if not inputs:
        dims.append(M(Dimension.PROVENANCE, "the row declares no inputs"))
    else:
        worst = min(inputs, key=lambda i: TIER_CEILING.get(
            str(i.get("tier") or "missing").lower(),
            ResultQualification.UNRESOLVED).rank)
        tier = str(worst.get("tier") or "missing").lower()
        binding = ([str(i.get("name")) for i in assumed]
                   if tier == "assumption" else [])
        dims.append(DimensionStatus(
            Dimension.PROVENANCE, True, tier,
            "; ".join(binding) if binding
            else f"every input {tier} or better"))
    return dims


def _modeled_conditions(key: str, row: dict, mt: dict) -> tuple[str, ...]:
    from econ.totals.modeled_total import AGE_STATED_INPUT
    out = []
    for i in row.get("inputs") or ():
        if isinstance(i, dict) and i.get("name") == AGE_STATED_INPUT:
            out.append(f"at the stated age of {float(i['value']):g}, assumed "
                       f"for this run, not observed")
    ctx = row.get("context") if key == "conditional" else row.get(
        "conditional_context")
    if ctx:
        out.append(f"only if {ctx}")
    if row.get("if_exposed_label"):
        lab = str(row["if_exposed_label"])
        # a carrier row whose source reports another age: the source's value,
        # held at the stated age (release review round 2: "holds at the
        # stated age of 45 ...; if identified at 30" read as a contradiction)
        import re as _re
        _m = _re.match(r"if identified at (\d+(?:\.\d+)?)$", lab)
        _st = next((float(i["value"]) for i in row.get("inputs") or ()
                    if isinstance(i, dict) and i.get("name") == AGE_STATED_INPUT), None)
        if _m and _st is not None and abs(float(_m.group(1)) - _st) > 1e-9:
            lab = f"the source's value for identification at {_m.group(1)}, held at {_st:g}"
        out.append(lab)
    return tuple(out)


from econ.totals.modeled_total import (AGE_STATED_INPUT as AGE_STATED,  # noqa: E402
                                EVIDENCE_SUPPORTED as _EVIDENCE_STATUSES)


def donor_value_state(results) -> dict:
    """Whether a donor-specific economic value is established (2026-09-27).

    NOT ESTABLISHED WITH AVAILABLE CONTEXT when any priced decision-model
    result on the person's arm depends on a context the run does not observe
    (an age stated for the run, or no age at all): that result's value for
    THIS donor is unknown, so no donor total exists -- and a ledger sum of the
    results eligible under the available context (measured nulls) must not
    stand in for one.
    A missing age never produces a $0 donor claim."""
    blocked = [r for r in results if getattr(r, "mechanism", "") == "modeled_total"
               and r.arm in ("", "individual_health") and r.value is not None
               and r.economic_identity is not None
               and r.economic_identity.aggregation_role.value == "PRIMARY"
               and str((r.context or {}).get("donor_context", "")).startswith(
                   "not established")]
    if blocked:
        return {"state": "NOT_ESTABLISHED_CONTEXT",
                "label": "Not established with available context",
                "reason": ("the donor's age is not observed, and "
                           f"{len(blocked)} priced decision(s) depend on it"),
                "context_limited": [r.benefit_id for r in blocked]}
    return {"state": "ESTABLISHED", "label": "", "reason": "",
            "context_limited": []}


def _modeled_perspective(row: dict) -> Perspective:
    """The perspective a modeled row declares, read exactly as the additivity guard reads it (`additivity.claim_of`): the row's own
    `perspective` text first (the pediatric registry's, declared per calculation), then its source context's `setting`; a row
    that declares none, or whose declaration names two, is UNSTATED, never guessed."""
    from econ.qualification import additivity as _add
    own = row.get("perspective") if isinstance(row.get("perspective"), str) else None
    for text in (own, (row.get("model_context") or {}).get("setting")):
        found = _add.perspective_of(text)
        if found is not None:
            return Perspective(found)
    return Perspective.UNSTATED


def from_modeled_total(mt) -> list[EconomicResult]:
    """Every row of the modeled total, qualified from its own inputs."""
    from econ.qualification.double_counting import (AggregationRole, EconomicIdentity,
                                      IdentitySource)
    mt = mt or {}
    if not mt.get("available"):
        return []
    unc = ((mt.get("uncertainty") or {}).get("rows") or {})
    out = []
    for key, arm, beneficiary in MODELED_LISTS:
        for row in mt.get(key) or ():
            value = _modeled_value(key, row)
            ident = row.get("identity") or None
            eid = src = None
            if ident:
                eid = EconomicIdentity(
                    economic_pathway_id=ident["pathway_id"],
                    intervention_id=ident["intervention_id"],
                    clinical_outcome_id=ident["clinical_outcome_id"],
                    economic_construct=_EC(ident["construct"]),
                    aggregation_role=AggregationRole(ident["role"]),
                    perspective=_modeled_perspective(row))
                src = IdentitySource(ident["source"])
            name = str(row.get("decision") or row.get("key") or "")
            h = row.get("health") or {}
            parts = tuple((q, float(v)) for q, v in (
                ("DELTA_QALY", h.get("dqaly")),
                ("DELTA_COST_2019_USD", h.get("dcost_2019")),
                ("DELTA_LY", h.get("dly")))
                if isinstance(v, (int, float)))
            # A PERSON-PERSPECTIVE ROW (pediatric registry): its value counts QALYs and
            # the household's own costs only, under assumed full coverage. The insurer's
            # cost it leaves out, and the same row at full cost, are parts of THIS result,
            # printed beside it on every surface (review 2026-10-09, F1); never addends
            if isinstance(row.get("payer_cost"), (int, float)):
                parts += tuple((q, float(row[k])) for q, k in (
                    ("PAYER_COST_2019_USD", "payer_cost"),
                    ("NMB_FULL_COST", "nmb_full_cost"))
                    if isinstance(row.get(k), (int, float)))
            ctx = dict(row.get("model_context") or {})
            # MODEL EVIDENCE, KEPT APART FROM THE DONOR'S CONTEXT (project,
            # 2026-09-27): whether the model's own inputs are sourced at the
            # age it was priced at, and whether that age is the donor's
            _st_at = row.get("hypothetical_status_if_age_observed")
            _ages = [str(i.get("name")) for i in row.get("inputs") or ()
                     if isinstance(i, dict) and str(i.get("name")) in (
                         AGE_STATED, "age not observed")]
            ctx.update({"hypothetical_status_if_age_observed": _st_at,
                        "model_evidence": (
                            None if _st_at is None else
                            "supported: every model input sourced at the "
                            "assumed age" if _st_at in _EVIDENCE_STATUSES
                            else "limited: not evidence-supported even at an observed age"),
                        "donor_context": (
                            "not established with available context: the "
                            "donor's age is not observed" if _ages else
                            "established")})
            # THE MODEL GRADE LINE (project, 2026-11-02): what the row's model rests on, from the one reader, printed under the value
            _mg = row.get("model_grade") or {}
            if _mg:
                ctx.update({"model_grade": _mg.get("line"), "model_grade_short": _mg.get("short"), "model_grade_level": _mg.get("level")})
            # WHAT THE DECISION IS WORTH WHEN IT ARISES (2026-09-27): a
            # drug- or procedure-dependent row states its value per exposed
            # person and the chance it arises beside its expected value, in
            # every format, never only in the report's modeled section
            if key == "decisions" and row.get("value_if_exposed") is not None:
                ctx.update({
                    "value_if_exposed": row.get("value_if_exposed"),
                    "if_exposed_status": row.get("if_exposed_status"),
                    "if_exposed_label": row.get("if_exposed_label"),
                    "health_if_exposed": row.get("health_if_exposed"),
                    "exposure": row.get("exposure"),
                    "exposure_label": row.get("exposure_label"),
                    "window": row.get("horizon"),
                    "lifetime_nmb": row.get("lifetime_nmb"),
                    "lifetime_health": row.get("lifetime_health"),
                    "lifetime_base": row.get("lifetime_base"),
                    "dcost_counted": (row.get("health") or {}).get(
                        "dcost_counted", True)})
            # an uncounted cost term is "not counted" on every list, not only
            # on decisions (review 2026-09-28: an alternative printed "$0")
            ctx.setdefault("dcost_counted", (row.get("health") or {}).get(
                "dcost_counted", True))
            if row.get("cost_price_year"):
                ctx.setdefault("cost_price_year", row.get("cost_price_year"))
            if isinstance(row.get("payer_cost"), (int, float)):
                ctx.update({"payer_cost": row.get("payer_cost"),
                            "nmb_full_cost": row.get("nmb_full_cost"),
                            "person_perspective": str(row.get("perspective") or ""),
                            **({"headline_refused": row["headline_refused"]}
                               if row.get("headline_refused") else {})})
            ctx.update({"list": key, "decision": name,
                        "label": row.get("label"),
                        "genes": list(row.get("genes") or ()),
                        "decision_key": row.get("decision_key"),
                        "strategy": row.get("strategy"),
                        "status": row.get("status"),
                        "note": row.get("note"),
                        "sources": list(row.get("sources") or ())})
            u = unc.get(name) or {}
            if "p05" in u and value is not None:
                # the draws' 5th and 95th percentiles, printed beside the
                # point: parts of this result, never results of their own
                parts += (("PSA_P05", float(u["p05"])),
                          ("PSA_P95", float(u["p95"])))
            out.append(EconomicResultGateway.build(
                "NMB", value, "USD",
                dimensions=_modeled_dims(key, row, value),
                benefit_id=f"benefit:modeled:{name}",
                mechanism="modeled_total", arm=arm, beneficiary=beneficiary,
                comparator=str(ctx.get("comparator") or ""),
                provenance=tuple(row.get("sources") or ()),
                uncertainty=(f"p05 {u['p05']:,.2f} to p95 {u['p95']:,.2f} "
                             f"({(mt.get('uncertainty') or {}).get('method')})"
                             if "p05" in u else ""),
                interval=((float(u["p05"]), float(u["p95"]))
                          if "p05" in u else None),
                reasons=((str(row.get("status") or ""),)
                         if row.get("status") else ()),
                notes=tuple(x for x in (row.get("note"),) if x),
                economic_identity=eid, identity_source=src,
                components=parts,
                source_finding=(", ".join(row.get("genes") or ())
                                or str(row.get("label") or name)),
                price_year=mt.get("price_year"), currency="USD",
                perspective=str(ctx.get("setting") or ""),
                time_horizon=str(row.get("horizon")
                                 or ctx.get("source_horizon") or ""),
                context=ctx,
                conditions=_modeled_conditions(key, row, mt)))
    return out


def modeled_coverage(mt, qualified_results) -> dict:
    """Does every priced row of the modeled total reach the canonical set?

    Every dollar of `evidence_supported_value` and `research_value` must be a
    result in exactly one qualification bucket, or a named exclusion. A row
    missing here is a value computed and hidden -- the defect this layer was
    connected to close -- so the check fails rather than reports.
    """
    from econ.totals.modeled_total import EVIDENCE_SUPPORTED, RESEARCH

    def _f(r, k):
        # a live EconomicResult, or its serialized payload row
        return r.get(k) if isinstance(r, dict) else getattr(r, k, None)

    def _qual(r):
        return (str(r.get("qualification") or "") if isinstance(r, dict)
                else r.qualification.status.value)
    mt = mt or {}
    by_id = {_f(r, "benefit_id"): r for r in qualified_results or ()
             if _f(r, "mechanism") == "modeled_total"}
    rows = [r for k in ("conditions", "drug_response", "decisions")
            for r in mt.get(k) or ()]
    missing, mismatched = [], []
    ev = res = 0.0
    for r in rows:
        name = str(r.get("decision") or r.get("condition") or "")
        st = r.get("status")
        if st not in EVIDENCE_SUPPORTED and st not in RESEARCH:
            continue
        if st in EVIDENCE_SUPPORTED:
            ev += float(r.get("nmb") or 0.0)
        else:
            res += float(r.get("nmb") or 0.0)
        q = by_id.get(f"benefit:modeled:{name}")
        if q is None:
            missing.append(name)
            continue
        got = _qual(q)
        ok = (got == ResultQualification.EVIDENCE_QUALIFIED.value) == (
            st in EVIDENCE_SUPPORTED)
        if not ok:
            mismatched.append((name, st, got))
    charged = 0.0 if mt.get("sequencing_sunk", True) else float(
        mt.get("test_cost") or 0.0)
    # A TIER THE ADDITIVITY GUARD REFUSED HAS NO FIGURE TO RECONCILE (2026-10-08):
    # it reconciles when the figure is None AND the payload says why
    # (`not_summed`); a figure missing with no stated reason is a defect, and a
    # sum of refused rows is never published here either
    ns = mt.get("not_summed") or {}

    def _tier(rows_sum, key):
        if mt.get(key) is None:
            return None, bool(ns.get(key))
        return round(rows_sum, 2), abs(rows_sum - float(mt[key])) < 0.05
    ev_sum, ok_ev = _tier(ev - charged, "evidence_supported_value")
    res_sum, ok_res = _tier(res, "research_value")
    return {"missing": missing, "mismatched": mismatched,
            "evidence_rows_sum": ev_sum, "research_rows_sum": res_sum,
            "reconciles": bool(not missing and not mismatched and ok_ev
                               and ok_res)}


@dataclass(frozen=True)
class QualifiedEconomics:
    """Every user-visible economic result for one run, plus the headline."""

    results: tuple[EconomicResult, ...] = field(default_factory=tuple)
    surfaces_present: tuple[Surface, ...] = field(default_factory=tuple)
    surfaces_suppressed: tuple[Surface, ...] = field(default_factory=tuple)

    @property
    def headline_eligible(self) -> tuple[EconomicResult, ...]:
        return tuple(r for r in self.results if r.headline_eligible)

    @property
    def unkeyed_excluded(self) -> tuple[EconomicResult, ...]:
        """Headline-eligible rows excluded for carrying no identity.

        Reported rather than silently dropped. A non-empty tuple here
        means the headline is UNDERSTATED by a knowable amount, which
        is the direction this project prefers to be wrong in and the
        only one it is willing to be wrong in silently for the length
        of one release note.
        """
        return tuple(r for r in self.headline_eligible
                     if headline_key(r) is UNKEYED)

    @property
    def provisional_gene_keyed(self) -> tuple[EconomicResult, ...]:
        """Rows keyed on a fabricated gene id, which can OVER-split.

        Counted so that the residual risk after the warfarin fix is a
        number in the output rather than a caveat in a docstring.
        """
        return tuple(r for r in self.results
                     if str(getattr(r, "benefit_id", "") or "").startswith(
                         "provisional:gene:"))

    @property
    def provisional_trait_keyed(self) -> tuple[EconomicResult, ...]:
        """Gene-less rows keyed on their declared trait category (wellness).

        Counted beside the gene-keyed rows, for the same reason: the key is
        provisional and can over- or under-split.
        """
        return tuple(r for r in self.results
                     if str(getattr(r, "benefit_id", "") or "").startswith(
                         "provisional:trait:"))

    def aggregate(self, unit: str = "USD", *,
                  headline_only: bool = True):
        """THE production aggregation call. Delegates credit to the ledger.

        THIS CLASS NO LONGER DECIDES WHAT MAY BE CREDITED. It decides
        what is QUALIFIED and what is ADMISSIBLE AS A QUANTITY; the
        canonical ledger decides identity, duplication, role and
        construct-safe subtotalling.

        ORDER IS LOAD-BEARING (§7.2). The quantity contract runs FIRST:
        an invalid NMB does not become valid because its identity is
        unique. Aggregation answers uniqueness and additivity, which is
        a different question and a later one.
        """
        from econ.qualification.double_counting import aggregate_results
        candidates = [self.results[i] for i in self._headline_candidates(unit)]
        return aggregate_results(candidates, headline_only=headline_only)

    def _headline_candidates(self, unit: str = "USD") -> list[int]:
        """Indexes of the results the headline aggregation considers.

        ONE LIST, READ BY BOTH `aggregate()` AND `_credited()`. The second
        maps each credited record back to its result, and a lookup built
        over a different list than the one aggregated is how a contribution
        came to be described by a row that never entered the ledger.
        """
        from econ.qualification.quantity_contract import is_headline_admissible
        # UNVALUED ROWS ARE PASSED THROUGH, NOT PRE-FILTERED. Dropping
        # them here made `VALUE_NOT_REGISTERED` and the `unresolved`
        # list unreachable from every production entry point -- so the
        # "excluded rather than credited zero" reasoning never reached a
        # payload, and an unresolved pathway was invisible rather than
        # reported. The ledger excludes them and says why.
        return [i for i, r in enumerate(self.results)
                if r.unit == unit
                and _is_individual_health_arm(r)
                and _accrues_to_individual(r)
                and is_headline_admissible(r.quantity)
                and _in_total_perspective(r)]

    def other_perspective_excluded(self, unit: str = "USD") -> tuple[EconomicResult, ...]:
        """The rows every other test admits to a total that state another perspective than the totals' (`TOTAL_PERSPECTIVES`).

        REPORTED, NOT DROPPED: a figure held out of a sum is not worth nothing, and a reader of the headline is told which rows are
        not in it and whose money they are.
        """
        from econ.qualification.quantity_contract import is_headline_admissible
        return tuple(r for r in self.results
                     if r.unit == unit
                     and _is_individual_health_arm(r)
                     and _accrues_to_individual(r)
                     and is_headline_admissible(r.quantity)
                     and not _in_total_perspective(r))

    def _credited(self, unit: str = "USD"):
        """The aggregation, its sole subtotal, and each credited record
        paired with the index of the result it was built from.

        KEYED ON THE CREDITED RECORD'S OWN SLOT, NOT ON ITS PATHWAY. The
        reconciliation used to read each contribution's benefit id, state,
        arm, beneficiary and comparator from the FIRST result on its
        pathway, and `additive` was the pathway id's membership in the
        credited set. One PGx row emits a cost offset and an NPV on one
        pathway; with both qualified the NPV was the headline and the cost
        offset -- a benefit component already inside it -- was marked
        additive too, and could describe the NPV's contribution.

        The slot is (identity, quantity, component id): the identity
        carries the construct, and it is the same object the credit record
        holds. A slot two candidates share maps to None, which fails closed:
        the contribution carries no benefit id, and the counters and the
        validator report it.
        """
        slots: dict = {}
        for i in self._headline_candidates(unit):
            r = self.results[i]
            if not r.aggregation_eligible:
                continue
            key = (r.economic_identity, r.quantity, r.component_id or "")
            slots[key] = None if key in slots else i
        agg = self.aggregate(unit)
        sole = agg.sole_subtotal
        pairs = []
        for c in agg.contributing:
            if sole is None or c.identity.economic_construct is not sole[0]:
                continue
            pairs.append((c, slots.get((c.identity, c.quantity,
                                        c.component_id or ""))))
        return agg, sole, pairs

    def total(self, unit: str = "USD") -> float | None:
        """THE authoritative headline, or None when there is not one.

        RETURNS None, NOT 0.0, AND THAT IS A BEHAVIOR CHANGE. This
        previously returned `0` whenever nothing qualified, which
        asserts a measured portfolio value of zero dollars. Nothing
        qualifying and qualifying-to-zero are different statements and a
        reader cannot tell them apart from a `0`.

        Returns None ALSO when more than one economic construct
        qualifies. That is not a failure: constructs may not be added
        (§2.5), so the honest answer is several numbers, and a caller
        wanting one is asking a question with no answer. Use
        `aggregate()` for the structured result.
        """
        sole = self.aggregate(unit).sole_subtotal
        return None if sole is None else round(sole[1], 2)

    # `_contributions` DELETED. It was a complete second dedup
    # implementation -- its own `best` dict keyed on `headline_key`,
    # bypassing `assert_unique_credit` -- left behind with zero callers
    # when `total()` began delegating. A second authority with no
    # caller is still a second authority: the next person needing a
    # total finds it, and it is stricter than the live path in one
    # respect and blind in another, so the two would silently disagree.

    def reconciliation(self, unit: str = "USD") -> dict:
        """THE authoritative headline, and every contribution that makes it.

        Renderers read `headline_value` from here and recompute nothing, so a
        residual cannot hide in presentation. The contributions are the
        ledger's CREDITED records -- after the quantity contract, identity
        dedup and role filtering -- not the raw eligible rows, and the
        residual is the headline minus their sum.

        When nothing qualifies the headline is None, there are no
        contributions, and the residual is 0: an absent headline is not a
        zero one, and has nothing to reconcile.
        """
        return self._reconcile(unit)[0]

    def _reconcile(self, unit: str = "USD") -> tuple[dict, frozenset]:
        """The reconciliation, and the indexes of the credited results.

        One pass, so `as_dict()` marks as additive exactly the results the
        reconciliation lists, rather than recomputing the set a second way.
        """
        _agg, sole, pairs = self._credited(unit)
        head = None if sole is None else round(sole[1], 2)
        rows = []
        for c, i in pairs:
            pid = c.identity.economic_pathway_id
            # Each contribution is described by the result it was built
            # from, never by a neighbor on the same pathway.
            r = self.results[i] if i is not None else None
            dims = ({d.dimension.value: d for d in r.qualification.dimensions}
                    if r is not None else {})
            rows.append({
                "benefit_id": r.benefit_id if r is not None else "",
                "pathway_id": pid,
                # The whole credit slot, so a reader -- and the validator --
                # can match this contribution to exactly one result row.
                "intervention_id": c.identity.intervention_id,
                "clinical_outcome_id": c.identity.clinical_outcome_id,
                "aggregation_role": c.identity.aggregation_role.value,
                "component_id": c.component_id or "",
                "quantity": c.quantity,
                "construct": c.identity.economic_construct.value,
                "perspective": c.identity.perspective.value,
                "value": c.value,
                "qualification": (r.qualification.status.value
                                  if r is not None else ""),
                "bookable": bool(r is not None and r.bookable),
                "headline_eligible": bool(c.headline_eligible),
                "additive": True,
                "arm": r.arm if r is not None else "",
                "beneficiary": r.beneficiary if r is not None else "",
                "comparator_established": bool(
                    dims.get("comparator") is not None
                    and dims["comparator"].established),
            })
        total = round(sum(x["value"] or 0.0 for x in rows), 2)
        credited = frozenset(i for _, i in pairs if i is not None)
        return {
            "headline_value": head,
            "headline_construct": sole[0].value if sole else None,
            "contributions": rows,
            "sum_of_contributions": total if head is not None else None,
            "residual": round(head - total, 2) if head is not None else 0.0,
            "n_without_benefit_id": sum(
                1 for x in rows if not x["benefit_id"]),
            "n_without_reconciled_pathway": sum(
                1 for x in rows if not x["pathway_id"]),
            "n_without_comparator": sum(
                1 for x in rows if not x["comparator_established"]),
            "n_cross_beneficiary": sum(
                1 for x in rows if x["beneficiary"] not in ("", "individual")),
            # headline-eligible rows held out for stating another perspective
            # (a disclosed exclusion, not a defect: the validator does not
            # count it as one)
            "n_other_perspective_excluded": sum(
                1 for r in self.other_perspective_excluded(unit)
                if r.headline_eligible),
        }, credited

    def bucket(self, unit: str = "USD") -> dict:
        """§13: explicit buckets, never one apparently authoritative sum."""
        def _sum(pred):
            # ONE ALGORITHM, SEVERAL EXECUTIONS -- not a second
            # algorithm. Each bucket partitions on QUALIFICATION STATUS,
            # which is a property of the result and not of the credit,
            # so a single aggregation pass cannot separate them. What
            # matters is that every pass routes through the same
            # `aggregate_results`, so a bucket cannot disagree with the
            # headline about what duplicate credit is.
            from econ.qualification.double_counting import aggregate_results
            from econ.qualification.quantity_contract import is_headline_admissible
            cands = [r for r in self.results
                     if r.unit == unit and pred(r)
                     and _is_individual_health_arm(r)
                     and _accrues_to_individual(r)
                     and is_headline_admissible(r.quantity)
                     and _in_total_perspective(r)]
            agg = aggregate_results(cands, headline_only=False)
            # SAME CROSS-CONSTRUCT RULE AS THE HEADLINE. Summing the
            # construct subtotals here would have been a cross-construct
            # addition -- exactly what §2.5 forbids -- and it would have
            # been invisible, because two admissible quantities (NMB and
            # NPV_BENEFIT_MINUS_SPEND) are different constructs with
            # OPPOSITE sign conventions. Adding them yields a number
            # that is not any quantity, and it looks reasonable.
            sole = agg.sole_subtotal
            return None if sole is None else round(sole[1], 2)

            # SAME CONTRACT AND SAME DEDUP AS THE HEADLINE. Four of the
            # five buckets previously summed every matching row, so a
            # pathway emitting two rows contributed both here even after
            # the headline was fixed -- a guard on one bucket of five.
        Q = ResultQualification
        return {
            # None, NOT 0. Serializes to JSON `null`, which is falsy --
            # so the renderer's existing early-return still fires -- and
            # is distinguishable from a measured zero, which `0` is not.
            "evidence_qualified_total": self.total(unit),
            "headline_available": self.total(unit) is not None,
            "partially_supported_total": _sum(
                lambda r: r.qualification.status is Q.PARTIALLY_SUPPORTED),
            "assumption_driven_total": _sum(
                lambda r: r.qualification.status is Q.ASSUMPTION_DRIVEN),
            "scenario_or_synthetic_total": _sum(
                lambda r: r.qualification.status is Q.SYNTHETIC),
            "legacy_unqualified_total": _sum(
                lambda r: r.qualification.status is Q.LEGACY_UNQUALIFIED),
            "unresolved_count": sum(
                1 for r in self.results
                if r.qualification.status is Q.UNRESOLVED),
            "refused_count": sum(
                1 for r in self.results
                if r.qualification.status is Q.REFUSED),
            # NOT named `*_total`: every `*_total` key in this dict is a
            # summed money figure, and a consumer that sums them all is
            # entitled to assume that. This is a row list.
            "unkeyed_excluded_rows": [
                {"quantity": r.quantity, "value": r.value,
                 "mechanism": r.mechanism}
                for r in self.unkeyed_excluded],
            "unkeyed_excluded_count": len(self.unkeyed_excluded),
            "provisional_gene_keyed_count": len(self.provisional_gene_keyed),
            "provisional_trait_keyed_count": len(self.provisional_trait_keyed),
            # Excluded by arm OR by beneficiary: a value on the
            # individual-health arm that accrues to someone else is held
            # out of the headline too, and is reported here rather than
            # dropped silently.
            "separate_arm_excluded": [
                {"benefit_id": r.benefit_id, "arm": r.arm,
                 "beneficiary": r.beneficiary}
                for r in self.results
                if r.arm not in ("", "individual_health")
                or r.beneficiary not in ("", "individual")],
            # Held out of every total for stating another perspective than the
            # totals' (A17): each with its perspective and the status it would
            # have been summed under.
            "other_perspective_excluded": [
                {"benefit_id": r.benefit_id, "quantity": r.quantity,
                 "perspective": r.economic_identity.perspective.value,
                 "qualification": r.qualification.status.value}
                for r in self.other_perspective_excluded(unit)],
        }

    def as_dict(self) -> dict:
        rec, credited = self._reconcile()

        def _row(i, r) -> dict:
            d = r.as_dict()
            # THE FOUR STATES, SEPARATELY (§12). Visible is measured, not
            # declared: tools/econ_parity.py checks each result is rendered.
            #
            # ADDITIVE MEANS THIS RESULT WAS CREDITED, not that its pathway
            # was. Keyed on the pathway id, a benefit component sharing its
            # parent's pathway read as additive beside the parent it is
            # already inside -- one saving counted twice on the page.
            d["additive"] = i in credited
            d["economic_state"] = economic_state(r)
            # THE IDENTITY, SERIALIZED. The payload carried none, so nothing
            # reading it could tell a component from its parent, a refusal
            # from a credit, or check a contribution against its own row.
            ident = r.economic_identity
            d["identity"] = None if ident is None else {
                "pathway_id": ident.economic_pathway_id,
                "intervention_id": ident.intervention_id,
                "clinical_outcome_id": ident.clinical_outcome_id,
                "construct": ident.economic_construct.value,
                "perspective": ident.perspective.value,
                "aggregation_role": ident.aggregation_role.value}
            d["identity_source"] = getattr(r.identity_source, "value", None)
            d["component_id"] = r.component_id or ""
            d["parent_result_id"] = r.parent_result_id or ""
            d["quantity_id"] = f"{r.benefit_id or 'unkeyed'}|{r.quantity}"
            d["currency"] = (r.currency or "USD") if r.unit == "USD" else None
            # Carried where the producing surface states them (the modeled
            # total does, 2026-09-27); stated as absent otherwise rather than
            # filled in to complete the schema.
            d["price_year"] = r.price_year
            d["perspective"] = r.perspective or None
            d["time_horizon"] = r.time_horizon or None
            if r.price_year is None or not r.perspective or not r.time_horizon:
                d["unstated_fields_reason"] = (
                    "price year, perspective or horizon is not carried by the "
                    "producing surface for this result")
            return d

        return {
            "results": [_row(i, r) for i, r in enumerate(self.results)],
            "surfaces_present": [s.value for s in self.surfaces_present],
            "surfaces_suppressed": [s.value for s in self.surfaces_suppressed],
            "headline": self.bucket(),
            "reconciliation": rec,
            "n_results": len(self.results),
            "n_headline_eligible": len(self.headline_eligible),
            "donor_value": donor_value_state(self.results),
            # WHAT A ZERO MEANS DEPENDS ON WHICH ZERO IT IS (external review, 2026-11-24). With credited results summing to zero it is a
            # measured zero; the sentence that every zero means "no pathway is modeled end to end" sat beside "from 1 reconciled
            # contribution ... a measured zero, not an absence" on the same page. With no credited result there is no total at all.
            "interpretation_rule": (
                "`evidence_qualified_total` admits only results deriving to "
                "EVIDENCE_QUALIFIED on the individual-health arm. "
                + ("A total of zero here is a measured zero: each credited result is valued at zero by a trial's measured null "
                   "or a guideline's no change in care "
                   if rec.get("headline_value") == 0 and rec.get("contributions") else
                   "Zero means no pathway is modeled end to end ")
                + "— NOT that no risk was found, and NOT that other categories are worth nothing."),
        }


def collect(*, economics_result=None, voi_result=None,
            substitution_econ=None, reproductive_econ=None,
            personal_econ=None, suppress: tuple = ()) -> QualifiedEconomics:
    """Build the canonical set from producer output, before rendering."""
    results: list[EconomicResult] = []
    present: list[Surface] = []
    suppressed = tuple(suppress)

    def add(surface: Surface, items):
        if surface in suppressed:
            return
        if items:
            results.extend(items)
            present.append(surface)

    rows = (economics_result or {}).get("findings_with_economics") or []
    add(Surface.PGX_FINDINGS, from_pgx_rows(rows))
    add(Surface.POOLED_ECONOMICS, from_pooled_economics(voi_result))
    add(Surface.VALUE_OF_INFORMATION, from_voi(voi_result))
    add(Surface.REPLACEMENT_TESTING,
        from_replacement_testing(substitution_econ))
    add(Surface.REPRODUCTIVE, from_reproductive(reproductive_econ)
        if reproductive_econ else None)
    add(Surface.PREVENT_ECONOMICS, from_prevent(personal_econ)
        if personal_econ else None)
    add(Surface.PERSONAL_ITEMS, from_personal_items(personal_econ)
        if personal_econ else None)
    add(Surface.MODELED_TOTAL,
        from_modeled_total((voi_result or {}).get("modeled_total")))
    return QualifiedEconomics(tuple(results), tuple(present), suppressed)
