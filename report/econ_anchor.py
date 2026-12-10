# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One machine-readable anchor for every rendered canonical economic figure.

WHY THIS EXISTS (P6). The parity audit used to match VALUES: any rendered
dollar figure whose rounded absolute value equalled any canonical value passed
if some state label sat within 400 characters. So "-$5,173" passed for
+$5,173, a canonical value restated in an unqualified sentence passed when the
hero's NOT AVAILABLE tile happened to be nearby, and "25.5x ... 89 of 100 runs"
was invisible because it carries no "$".

The audit now matches ENTITIES. Every renderer that prints a canonical figure
wraps it in `anchor()`, which states -- invisibly -- which canonical entity the
figure is, and every row, card or list item that holds such figures declares
the entities it presents with `row()`. `tools/econ_parity.py` resolves each
anchor to exactly one canonical entity and checks what the READER sees against
it: the value and its sign, the unit, and the state badge inside the same row.

ONE IMPLEMENTATION, shared by every renderer and by the audit, because two
derivations of one key is how a checker comes to agree with itself while
disagreeing with the document.

THE ENTITY KEY is a hash of (benefit_id, quantity, source_finding).
`benefit_id` plus `quantity` alone is not unique in real runs: a top-drug row
refused on the clopidogrel pathway shares both with the valued CYP2C19 row.
The finding text disambiguates them; it is hashed so no free text is written
into an attribute. The key never includes the value, the state or the arm --
those are what the audit VERIFIES, so they cannot also be what it resolves on.

Anchors change no visible text: they are attributes on a span (or a tspan in
SVG) around the figure the renderer already printed.
"""
from __future__ import annotations

import hashlib
import html as _html
import logging
import re
from dataclasses import dataclass, field

from core import provenance_labels as _pl
from report.components.provenance_label import label_html as _label_html

__all__ = [
    "BLOCK",
    "INPUT",
    "MODEL_AUDIT",
    "POOLED_NMB_ID",
    "PROBABILITY_BASIS",
    "PROBABILITY_INABILITY",
    "PROBABILITY_LABEL",
    "PROBABILITY_WITHHELD",
    "RESEARCH",
    "SCOPE",
    "STATELINE",
    "Entity",
    "anchor",
    "derived_entities",
    "entity_key",
    "headline_parts",
    "personal_item_entity",
    "pgx_row_entities",
    "pooled",
    "probability_claims_degenerate",
    "probability_claims_released",
    "probability_label_html",
    "probability_label_markup",
    "ratio",
    "ratio_released",
    "result_entity",
    "results_of",
    "roi_entity",
    "row",
    "state_label",
]

#: The pooled reference-case NMB. Every pooled ratio and interval restates it,
#: so each is tied to THIS result's state.
from econ.qualification.qualified_surface import POOLED_NMB_ID

logger = logging.getLogger(__name__)

#: Markup-only attributes, each read by `tools/econ_parity.py`.
SCOPE = ' data-econ-scope="scope"'
"""An economic container in report.html. Ratios and probabilities are
scanned inside these; the clinical sections carry fold changes and panel
counts that are not economic results."""
INPUT = ' data-econ-input="input"'
#: A generic method illustration or scenario (a cohort or payer model, a
#: life-expectancy sensitivity): its figures are not this genome's value and
#: sit in no total. Accepted by tools/econ_parity ONLY when the container's
#: own visible text carries one of ILLUSTRATIVE_BADGES (2026-09-26).
ILLUSTRATIVE = ' data-econ-illustrative="method"'
#: an ILLUSTRATIVE container whose figures are stored terms multiplied by a stated count (the payer budget-impact sketch): not results, so
#: not held to payload purity (`tools.econ_parity._strip_illustrative`), and still named as an illustration by its badge
ILLUSTRATIVE_SCALE = ' data-econ-illustrative="scale"'
#: A value labeled ESTIMATED (a figure on a curated placeholder, a held model or an unconfirmed call; RC7 E-03, 2026-12-02): shown, in no total,
#: and still CHECKED. The label is not in ILLUSTRATIVE_BADGES, so it exempts nothing; the parity audit lets a figure inside this mark stand only
#: when it equals a number the payload's own projected values or modeled total carry (`tools.audit.econ_parity._estimate_numbers`).
ESTIMATE = ' data-econ-illustrative="estimate"'


def _calculation_labels() -> tuple[str, str]:
    """The two provenance labels that name a value calculated from published data (`core.provenance_labels`), for the badge list below."""
    from core import provenance_labels as pl
    return (pl.CALCULATED_FROM_PUBLISHED, pl.DERIVED_FROM_PUBLISHED)


ILLUSTRATIVE_BADGES = ("ILLUSTRATION:", "SCENARIO:",
                       # a refused finding's figure on the model's own assumptions (project, 2026-10-21): in no total
                       "HYPOTHETICAL:",
                       # a testing strategy's average per patient tested: not
                       # this genome's value, in no total (closure pass 2026-09-28)
                       "POPULATION TESTING STRATEGY:",
                       # a research model's value for this genome, beside its reason (project, Phase 9): in no total
                       "RESEARCH MODEL, NOT CLINICALLY SUPPORTED:",
                       # a model-audit figure: describes GenomeLens's models, not the person (project, Phase 9)
                       "MODEL AUDIT:",
                       # a value the program calculates from published data, or derives from them by one stated step, under the project's
                       # provenance label (2026-11-29, `core.provenance_labels`): shown, never in a total. The mark alone buys nothing.
                       *_calculation_labels())
#: A research model's rows (report/pages/economics/research_models.py): accepted by tools/econ_parity only with the
#: "RESEARCH MODEL, NOT CLINICALLY SUPPORTED:" badge visibly inside the container; every figure in it is the payload's own.
RESEARCH = ' data-econ-illustrative="research"'
#: A model-audit figure (report/pages/model_audit.py), with the "MODEL AUDIT:" badge inside it.
MODEL_AUDIT = ' data-econ-illustrative="audit"'
"""Text that restates a model INPUT (a discount rate, a basis sentence). A
ratio inside it is an input, not a result. Dollar figures are unaffected:
they keep the price allowlist."""
BLOCK = ' data-econ-block="block"'
"""A table-like container: one entity may be anchored at most once inside
it. Tables and lists are blocks without this attribute."""
STATELINE = ' data-econ-stateline="line"'
"""A line that states the state of every figure in its enclosing row -- the
findings-first page footer. Its text counts toward that row's state even
where the line is itself the row of a figure (the headline)."""


@dataclass(frozen=True)
class Entity:
    """One canonical economic entity a figure can be anchored to."""

    key: str
    kind: str                 # "result" | "derived" | "ratio"
    benefit_id: str
    quantity: str
    unit: str
    value: float | None
    state: str                # econ.qualified_surface.economic_state
    qualification: str        # ResultQualification value
    arm: str
    beneficiary: str
    headline_eligible: bool
    #: The pathway id, or None when the source does not carry it: payload
    #: rows publish no economic identity, so a figure rendered from the
    #: payload cannot state one.
    pathway_id: str | None = None
    source_finding: str = ""
    components: tuple = ()
    #: For a probability: the number of simulations it was measured over.
    iterations: int | None = None
    #: For a derived or ratio entity: the key of the result it restates.
    describes: str = ""
    labels: tuple = field(default=(), compare=False)
    """Extra state phrases, matched case-insensitively, for derived entities
    whose row names their state in words (the qualified headline)."""


#: Hex digits spelled as letters. An anchor must not write a digit run into
#: the markup: `report/production_parity.py` searches raw row HTML for a
#: value's digits, and a key like "e3f1001" would satisfy it for $100.
_LETTERS = str.maketrans("0123456789abcdef", "ghijklmnopqrstuv")


def entity_key(benefit_id, quantity, source_finding="") -> str:
    raw = "\x1f".join(str(x or "") for x in (benefit_id, quantity,
                                               source_finding))
    return "e" + hashlib.sha1(raw.encode("utf-8")).hexdigest()[:16].translate(
        _LETTERS)


def _get(obj, name, default=None):
    if obj is None:
        return default
    if isinstance(obj, dict):
        return obj.get(name, default)
    return getattr(obj, name, default)


def result_entity(r) -> Entity:
    """The entity of one canonical result: an `EconomicResult` or its
    payload row. Both yield the same key."""
    if isinstance(r, dict):
        comps = tuple((c.get("quantity"), c.get("value"))
                      for c in r.get("components") or ())
        return Entity(
            key=entity_key(r.get("benefit_id"), r.get("quantity"),
                           r.get("source_finding")),
            kind="result", benefit_id=str(r.get("benefit_id") or ""),
            quantity=str(r.get("quantity") or ""),
            unit=str(r.get("unit") or ""), value=r.get("value"),
            state=str(r.get("economic_state") or ""),
            qualification=str(r.get("qualification") or ""),
            arm=str(r.get("arm") or ""),
            beneficiary=str(r.get("beneficiary") or ""),
            headline_eligible=bool(r.get("headline_eligible")),
            # The payload row now carries its identity, so the pathway id is
            # read the same way as from a live result: its identity's pathway,
            # or "" for a row with none. None left every pathway id in a run
            # directory unverifiable.
            pathway_id=(str((r.get("identity") or {}).get("pathway_id") or "")
                        if r.get("identity") else ""),
            source_finding=str(r.get("source_finding") or ""),
            components=comps)
    from econ.qualification.qualified_surface import economic_state
    ident = getattr(r, "economic_identity", None)
    return Entity(
        key=entity_key(r.benefit_id, r.quantity, r.source_finding),
        kind="result", benefit_id=str(r.benefit_id or ""),
        quantity=str(r.quantity or ""), unit=str(r.unit or ""),
        value=r.value, state=economic_state(r),
        qualification=r.qualification.status.value,
        arm=str(r.arm or ""), beneficiary=str(r.beneficiary or ""),
        headline_eligible=bool(r.headline_eligible),
        pathway_id=(ident.economic_pathway_id if ident is not None else ""),
        source_finding=str(r.source_finding or ""),
        components=tuple(r.components or ()))


def results_of(source) -> list:
    """Canonical results from a QualifiedEconomics, a payload (object or
    dict) or a `qualified_economics` dict."""
    if source is None:
        return []
    if hasattr(source, "results") and not isinstance(source, dict):
        return list(source.results)
    qe = _get(source, "qualified_economics")
    if qe is None and isinstance(source, dict):
        qe = source
    return list((qe or {}).get("results") or ())


def pooled(source, quantity: str = "NMB") -> Entity | None:
    """A pooled reference-case result, by quantity, or None."""
    ids = {"NMB": POOLED_NMB_ID,
           "ΔCost": "benefit:pooled:incremental_cost",
           "ΔQALY": "benefit:pooled:incremental_qaly",
           "ΔLY": "benefit:pooled:incremental_life_years"}
    bid = ids.get(quantity)
    for r in results_of(source):
        e = result_entity(r)
        if e.benefit_id == bid and e.quantity == quantity:
            return e
    return None


def pgx_row_entities(f: dict) -> dict:
    """quantity -> Entity for one producer row, via the canonical converter.

    The renderer that prints a `findings_with_economics` row does not derive
    that row's identity: it asks `from_pgx_rows`, the one converter the
    canonical set is built by, and anchors on what it answers.
    """
    from econ.qualification.qualified_surface import from_pgx_rows
    try:
        return {r.quantity: result_entity(r) for r in from_pgx_rows([f])}
    except Exception as exc:
        logger.warning("anchoring a PGx economics row to its canonical results failed (%s: %s); "
                       "the row prints without anchors", type(exc).__name__, exc)
        return {}


def personal_item_entity(item: dict) -> Entity | None:
    """The canonical NMB entity of one personal-sheet item."""
    from econ.qualification.qualified_surface import from_personal_items
    try:
        rows = from_personal_items({"items": [item]})
    except Exception as exc:
        logger.warning("anchoring a personal-sheet item to its canonical result failed (%s: %s); "
                       "the item prints without an anchor", type(exc).__name__, exc)
        return None
    return result_entity(rows[0]) if rows else None


def roi_entity(offset: Entity | None) -> Entity | None:
    """The per-row ratio the econ table prints as "N:1": the expected cost
    offset over its own intervention cost, with the offset's state."""
    if offset is None or offset.value is None:
        return None
    cost = dict(offset.components).get("INTERVENTION_COST")
    if not isinstance(cost, (int, float)) or cost <= 0:
        return None
    return Entity(
        key="d:ROI:" + offset.key, kind="ratio",
        benefit_id=offset.benefit_id, quantity="ROI", unit="ratio",
        value=float(offset.value) / float(cost), state=offset.state,
        qualification=offset.qualification, arm=offset.arm,
        beneficiary=offset.beneficiary, headline_eligible=False,
        pathway_id=offset.pathway_id, source_finding=offset.source_finding,
        describes=offset.key)


def _derived(key, quantity, value, *, unit="USD", state="QUALIFIED",
             qualification="evidence_qualified", he=False, kind="derived",
             describes="", iterations=None, labels=(), parent=None,
             benefit_id=None, components=()):
    return Entity(
        key=key, kind=kind,
        benefit_id=(parent.benefit_id if parent is not None
                    else benefit_id or "headline"),
        quantity=quantity, unit=unit,
        value=None if value is None else float(value),
        state=parent.state if parent is not None else state,
        qualification=(parent.qualification if parent is not None
                       else qualification),
        arm=parent.arm if parent is not None else "individual_health",
        beneficiary=(parent.beneficiary if parent is not None
                     else "individual"),
        headline_eligible=he, describes=describes or (
            parent.key if parent is not None else ""),
        iterations=iterations, labels=tuple(labels),
        components=tuple(components))


#: Words the qualified headline's own row uses for its state.
HEADLINE_LABELS = ("qualified personal medical value",
                   "evidence-qualified total")


#: The modeled total's own identity: never "headline", so nothing that reads
#: the qualified headline's parts can pick one of these up.
MODELED_TOTAL_ID = "modeled_total"


def _letters(i: int) -> str:
    """0 -> "a", 25 -> "z", 26 -> "aa": a digit-free position token, because
    no anchor may hand a raw-HTML checker a digit."""
    s, n = "", i + 1
    while n:
        n, r = divmod(n - 1, 26)
        s = chr(97 + r) + s
    return s


def _certain(d: dict) -> bool:
    """A decision that is certain to arise (exposure 1: a carrier value, a
    planned start), whose value if exposed is its expected value."""
    try:
        return (float(d.get("exposure")) == 1.0
                and abs(float(d.get("value_if_exposed") or 0)
                        - float(d.get("nmb") or 0)) < 0.01)
    except (TypeError, ValueError):
        return False


def modeled_row_key(kind: str, i: int) -> str:
    """THE key of the i-th published modeled row of `kind` (POOL, PGX,
    DECISION). One function for the entity and the renderer, so the two
    cannot drift; keyed by position, never by gene or drug names, which carry
    digits (CYP2C19, T2D)."""
    return f"d:MODELED_{kind}:{_letters(i)}"


def lifetime_bases(mt: dict) -> list[str]:
    """The decisions split into windows, in one fixed order, for the entity
    builder and the renderer alike (closure pass, 2026-09-28)."""
    out = []
    for d in mt.get("decisions") or ():
        b = str(d.get("lifetime_base") or "")
        if d.get("lifetime_nmb") is not None and b and b not in out:
            out.append(b)
    return out


def _modeled_qual(basis: str) -> str:
    """The canonical qualification word for a modeled figure's basis: a value
    resting on a model default is assumption-driven; a sourced or measured
    one is still unresolved, because nothing in the total has qualified."""
    return "assumption_driven" if basis == "default assumption" else "unresolved"


def selection_alternatives(mt: dict) -> list[dict]:
    """The candidates each selection record did not select that carry a
    figure, in one fixed order: the entity builder and the renderer both read
    this, so the n-th alternative is the n-th entity."""
    out = []
    for rec in mt.get("selection") or ():
        for c in rec.get("considered") or ():
            if c.get("role") == "selected":
                continue
            v = c.get("nmb") if c.get("nmb") is not None else c.get("value")
            if v:
                out.append(dict(c, _value=float(v), _decision_key=rec["decision_key"]))
    return out


def _modeled_canon(payload) -> dict:
    """benefit id -> (state, qualification) of the canonical decision-model
    results, so each modeled figure carries the state the ledger derived for
    it rather than a blanket UNRESOLVED (2026-09-27)."""
    out = {}
    for r in results_of(payload):
        e = result_entity(r)
        if e.benefit_id.startswith("benefit:modeled:"):
            out[e.benefit_id] = (e.state, e.qualification)
    return out


def payer_components(row: dict) -> tuple:
    """A person-perspective row's insurer cost and its NMB at full cost, as
    components of the row's own figure (review 2026-10-09, F1): printed beside
    it, checked by the audit, never results of their own."""
    return tuple((q, float(row[k])) for q, k in (
        ("PAYER_COST_2019_USD", "payer_cost"), ("NMB_FULL_COST", "nmb_full_cost"))
        if isinstance(row.get("payer_cost"), (int, float))
        and isinstance(row.get(k), (int, float)))


def modeled_total_entities(payload) -> list[Entity]:
    """The evidence-supported value, the research value (never summed with
    it in a headline: project evidence brief, 2026-09-25), and one entity per
    published row, per conditional value, per other-beneficiary value and
    per PREPARE-scenario figure. None headline-eligible.

    STATES ARE THE LEDGER'S (2026-09-27). Each row figure carries the state
    and qualification the canonical set derived for that row; the
    evidence-supported total is QUALIFIED exactly when it is the reconciled
    headline. Before the modeled total reached the ledger every figure here
    was UNRESOLVED, which contradicted nothing only because nothing else
    showed these values."""
    mt = _get(payload, "modeled_total") or {}
    # audit M10: gate on availability, never on the internal all-rows sum
    if not mt.get("available"):
        return []
    canon = _modeled_canon(payload)

    def _st(name, default=("UNRESOLVED", "unresolved")):
        return canon.get(f"benefit:modeled:{name}", default)
    out = []
    ev = mt.get("evidence_supported_value", mt.get("nmb_on_sourced_parameters_only"))
    head = ((_get(payload, "qualified_economics") or {}).get("reconciliation")
            or {}).get("headline_value")
    _q = (ev is not None and head is not None
          and abs(float(head) - float(ev)) < 0.01)
    # the same evidence rows less a price, or at another threshold: their
    # evidence status is the evidence-supported value's own
    _ev_st = ("QUALIFIED" if _q else "UNRESOLVED")
    _ev_q = ("evidence_qualified" if _q else "unresolved")
    if ev is not None:
        out.append(_derived("d:MODELED_ON_SOURCED", "MODELED_ON_SOURCED", ev,
                            state=(("TRUE_ZERO" if float(ev) == 0 else "QUALIFIED")
                                   if _q else "UNRESOLVED"),
                            qualification=("evidence_qualified" if _q
                                           else "unresolved"),
                            benefit_id=MODELED_TOTAL_ID,
                            labels=("evidence-supported value",)))
    # The findings' evidence-supported value less the test price paid: an
    # OBSERVED-FINDINGS figure (this genome's findings, retrospective), never
    # the prospective expected value for someone deciding whether to be
    # sequenced. The sunk test is not charged in the figure above. None when
    # the evidence-supported rows were not summed (`econ.additivity`).
    nt = mt.get("value_net_of_test")
    if nt is not None and mt.get("sequencing_sunk"):
        out.append(_derived("d:MODELED_NET_OF_TEST", "MODELED_NET_OF_TEST", nt,
                            state=_ev_st, qualification=_ev_q,
                            benefit_id=MODELED_TOTAL_ID,
                            labels=("net of the test",)))
    unc = mt.get("uncertainty") or {}
    for tier, key in (("evidence", "EV"), ("research", "RES")):
        for q, word in (("p05", "LOW"), ("p95", "HIGH")):
            v = (unc.get(tier) or {}).get(q)
            if v is not None:
                out.append(_derived(f"d:MODELED_UNC_{key}_{word}",
                                    f"MODELED_UNC_{key}_{word}", v,
                                    state="UNRESOLVED",
                                    qualification=("unresolved" if tier == "evidence"
                                                   else "assumption_driven"),
                                    benefit_id=MODELED_TOTAL_ID,
                                    labels=(f"{tier} value, {q}",)))
        # THE PROBABILISTIC MEAN BESIDE THE POINT (L1-01, 2026-11-19): the point it is compared with is a component of the same
        # figure, so the line that prints both presents one entity
        _t = unc.get(tier) or {}
        if _t.get("mean") is not None and _t.get("point") is not None:
            out.append(_derived(f"d:MODELED_UNC_{key}_MEAN", f"MODELED_UNC_{key}_MEAN", _t["mean"],
                                state="UNRESOLVED",
                                qualification=("unresolved" if tier == "evidence" else "assumption_driven"),
                                benefit_id=MODELED_TOTAL_ID, labels=(f"{tier} value, probabilistic mean",),
                                components=(("DETERMINISTIC_POINT", float(_t["point"])),)))
    alt = mt.get("at_alt_wtp") or {}
    if alt.get("evidence_supported_value") is not None:
        out.append(_derived("d:MODELED_ON_SOURCED_ALT", "MODELED_ON_SOURCED_ALT",
                            alt["evidence_supported_value"], state=_ev_st,
                            qualification=_ev_q, benefit_id=MODELED_TOTAL_ID,
                            labels=("evidence-supported value at the higher threshold",)))
    if alt.get("research_value"):
        out.append(_derived("d:MODELED_ON_DEFAULTS_ALT", "MODELED_ON_DEFAULTS_ALT",
                            alt["research_value"], state="UNRESOLVED",
                            qualification="assumption_driven",
                            benefit_id=MODELED_TOTAL_ID,
                            labels=("research value at the higher threshold",)))
    # THE STANDARDIZED SCENARIO AT A STATED AGE (project, 2026-09-27): the
    # modeled NMB at the assumed age -- a scenario, never the donor's value,
    # so assumption-driven by construction -- and what remains limited by
    # inputs other than the age
    sc = mt.get("scenario_at_stated_age") or {}
    if sc.get("value") is not None:
        # A SUPPORTED $0 THAT IS A MEASURED NULL DOES NOT DEPEND ON THE ASSUMED AGE (final review R9 M3, 2026-10-24): the same $0 was badged
        # "EVIDENCE-QUALIFIED · TRUE ZERO" as a finding and "ASSUMPTION-DRIVEN SCENARIO" as the supported calculation. When every row of the
        # supported calculation is a measured null, the box is the same true zero; any other supported value stays a scenario at the stated age.
        _stat = {str(d.get("decision")): str(d.get("status") or "") for d in mt.get("decisions") or ()}
        _rows = [str(x) for x in sc.get("rows") or ()]
        _null_only = (not float(sc["value"] or 0)) and bool(_rows) and all(_stat.get(r) == "MEASURED NULL" for r in _rows)
        out.append(_derived("d:SCENARIO_AT_STATED_AGE", "SCENARIO_AT_STATED_AGE",
                            sc["value"], state="TRUE_ZERO" if _null_only else "UNRESOLVED",
                            qualification="evidence_qualified" if _null_only else "assumption_driven",
                            benefit_id=MODELED_TOTAL_ID,
                            labels=("modeled net monetary benefit at assumed age",)))
        _su = sc.get("uncertainty") or {}
        if float(sc["value"] or 0) and _su.get("p05") is not None:
            for q, word in (("p05", "LOW"), ("p95", "HIGH")):
                out.append(_derived(f"d:SCENARIO_UNC_{word}", f"SCENARIO_UNC_{word}",
                                    _su[q], state="UNRESOLVED",
                                    qualification="assumption_driven",
                                    benefit_id=MODELED_TOTAL_ID,
                                    labels=("modeled net monetary benefit at assumed age",)))
            if _su.get("mean") is not None and _su.get("point") is not None:
                out.append(_derived("d:SCENARIO_UNC_MEAN", "SCENARIO_UNC_MEAN", _su["mean"], state="UNRESOLVED",
                                    qualification="assumption_driven", benefit_id=MODELED_TOTAL_ID,
                                    labels=("modeled net monetary benefit at assumed age",),
                                    components=(("DETERMINISTIC_POINT", float(_su["point"])),)))
    if sc.get("further_limited_value"):
        out.append(_derived("d:SCENARIO_FURTHER_LIMITED", "SCENARIO_FURTHER_LIMITED",
                            sc["further_limited_value"], state="UNRESOLVED",
                            qualification="assumption_driven",
                            benefit_id=MODELED_TOTAL_ID,
                            labels=("further limitations",)))
    rv = float(mt.get("research_value", mt.get("nmb_resting_on_defaults")) or 0.0)
    if rv:
        out.append(_derived("d:MODELED_ON_DEFAULTS", "MODELED_ON_DEFAULTS", rv,
                            state="UNRESOLVED", qualification="assumption_driven",
                            benefit_id=MODELED_TOTAL_ID,
                            labels=("research value",)))
    for i, c in enumerate(mt.get("conditions") or ()):
        out.append(_derived(modeled_row_key("POOL", i),
                            "MODELED_POOL", c.get("nmb"), state="UNRESOLVED",
                            qualification=_modeled_qual(c.get("basis", "")),
                            benefit_id=MODELED_TOTAL_ID,
                            labels=(str(c.get("condition") or ""),)))
    for i, d in enumerate(mt.get("decisions") or ()):
        if d.get("nmb"):       # a zero is stated in words, never as a bare $0
            _s, _qq = _st(d.get("decision"),
                          ("UNRESOLVED", _modeled_qual(d.get("basis", ""))))
            out.append(_derived(modeled_row_key("DECISION", i),
                                "MODELED_DECISION", d.get("nmb"),
                                state=_s, qualification=_qq,
                                benefit_id=MODELED_TOTAL_ID,
                                labels=(str(d.get("label") or ""),),
                                components=payer_components(d)))
        if (d.get("scenario") or {}).get("value") is not None:
            out.append(_derived(modeled_row_key("SCENARIO", i),
                                "MODELED_SCENARIO", d["scenario"]["value"],
                                state="UNRESOLVED",
                                qualification="assumption_driven",
                                benefit_id=MODELED_TOTAL_ID,
                                labels=(str(d.get("label") or ""),)))
        # What the decision is worth to a person for whom it comes up: a
        # conditional figure beside the expected one, never added to it --
        # and only where it differs from it: at exposure 1 (a carrier value)
        # it IS the expected value, and printing it again as "conditional on
        # the decision arising" contradicted the row (2026-09-27).
        if d.get("value_if_exposed") and not _certain(d):
            from econ.totals.modeled_total import EVIDENCE_SUPPORTED as _ES
            _hx = d.get("health_if_exposed") or {}
            out.append(_derived(modeled_row_key("IFEXPOSED", i),
                                "MODELED_IF_EXPOSED", d.get("value_if_exposed"),
                                state="CONTEXT_CONDITIONAL",
                                qualification=(
                                    "evidence_qualified"
                                    if d.get("if_exposed_status") in _ES
                                    else "assumption_driven"),
                                benefit_id=MODELED_TOTAL_ID,
                                labels=(str(d.get("label") or ""),),
                                # the ΔCost it nets, per exposed person
                                components=((("DELTA_COST_2019_USD",
                                              float(_hx["dcost_2019"])),)
                                            if isinstance(_hx.get("dcost_2019"),
                                                          (int, float))
                                            and _hx.get("dcost_counted", True)
                                            else ())))
    # ONE LIFETIME VALUE PER WINDOWED DECISION: the canonical sum of its
    # windows, carried by the producer on both window rows
    for n, base in enumerate(lifetime_bases(mt)):
        rows = [d for d in mt.get("decisions") or () if str(d.get("lifetime_base") or "") == base]
        lh = rows[0].get("lifetime_health") or {}
        out.append(_derived(modeled_row_key("LIFETIME", n), "MODELED_LIFETIME",
                            rows[0]["lifetime_nmb"], state="UNRESOLVED",
                            qualification="assumption_driven", benefit_id=MODELED_TOTAL_ID,
                            labels=(str(rows[0].get("label") or ""),),
                            components=tuple((q, float(lh[k])) for q, k in (
                                ("DELTA_QALY", "dqaly"), ("DELTA_COST_2019_USD", "dcost_2019"))
                                if isinstance(lh.get(k), (int, float)))))
    for i, p in enumerate(mt.get("drug_response") or ()):
        out.append(_derived(modeled_row_key("PGX", i),
                            "MODELED_PGX", p.get("nmb"), state="UNRESOLVED",
                            qualification=_modeled_qual(p.get("basis", "")),
                            benefit_id=MODELED_TOTAL_ID,
                            labels=(str(p.get("label") or ""),)))
    for i, o in enumerate(mt.get("other_beneficiaries") or ()):
        if o.get("value"):
            _s, _qq = canon.get(f"benefit:modeled:{o.get('key')}",
                                ("DIFFERENT_BENEFICIARY",
                                 _modeled_qual(o.get("basis", ""))))
            out.append(_derived(modeled_row_key("OTHER", i),
                                "MODELED_OTHER_BENEFICIARY", o.get("value"),
                                state=_s, qualification=_qq,
                                benefit_id=MODELED_TOTAL_ID,
                                labels=(str(o.get("label") or ""),)))
    # CONTEXT-CONDITIONAL VALUES and REPRODUCTIVE DECISION INFORMATION
    # (2026-09-26): figures shown, never summed, each its own entity.
    for i, c in enumerate(mt.get("conditional") or ()):
        _s, _qq = _st(c.get("decision"),
                      ("CONTEXT_CONDITIONAL", "assumption_driven"))
        for tag, val in (("COND", c.get("value_if_context")),
                         ("CONDUS", (c.get("us_reconstructed") or {}).get("inmb_us")),
                         ("CONDUSSC", (c.get("us_reconstructed") or {}).get("inmb_us_scaled"))):
            if val is not None:
                out.append(_derived(modeled_row_key(tag, i),
                                    "MODELED_CONDITIONAL", val,
                                    state=(_s if tag == "COND"
                                           else "CONTEXT_CONDITIONAL"),
                                    qualification=(_qq if tag == "COND"
                                                   else "assumption_driven"),
                                    benefit_id=MODELED_TOTAL_ID,
                                    labels=(str(c.get("label") or ""),),
                                    components=(payer_components(c)
                                                if tag == "COND" else ())))
    # SEX UNRESOLVED (2026-09-26): each sex's branch value, never in a total
    for i, (st, br) in enumerate(sorted((mt.get("sex_branches") or {}).items())):
        if br.get("evidence_supported_value") is not None:
            out.append(_derived(modeled_row_key("SEXBR", i), "MODELED_CONDITIONAL",
                                br["evidence_supported_value"], state="UNRESOLVED",
                                qualification="assumption_driven",
                                benefit_id=MODELED_TOTAL_ID, labels=(st,)))
    # THE HIGHEST DEFENSIBLE SCENARIO (2026-09-26): what each decision's best
    # alternative would ADD to its expected row; never a grand total
    sh = mt.get("scenario_high") or {}
    # an uplift the guard refused to sum has no figure and so no entity; the
    # components then stay unrendered with it, and the renderer says why
    if sh.get("components") and sh.get("uplift") is not None:
        out.append(_derived("d:MODELED_SCENARIO_UPLIFT", "MODELED_SCENARIO",
                            sh.get("uplift"), state="UNRESOLVED",
                            qualification="assumption_driven",
                            benefit_id=MODELED_TOTAL_ID,
                            labels=("highest defensible scenario",)))
        for i, c in enumerate(sh["components"]):
            for tag, val in (("SCEN", c.get("value")), ("SCENU", c.get("uplift"))):
                if val:
                    out.append(_derived(modeled_row_key(tag, i), "MODELED_SCENARIO",
                                        val, state="UNRESOLVED",
                                        qualification="assumption_driven",
                                        benefit_id=MODELED_TOTAL_ID,
                                        labels=(str(c.get("label") or ""),)))
    # SELECTION (2026-09-26): every candidate not selected keeps its figure,
    # with the state the ledger derived for it where it has a canonical row
    for n, c in enumerate(selection_alternatives(mt)):
        _s, _qq = _st(c.get("decision"), ("UNRESOLVED", "assumption_driven"))
        if c.get("role") == "conditional":
            _s = "CONTEXT_CONDITIONAL"
        out.append(_derived(modeled_row_key("SEL", n), "MODELED_ALTERNATIVE",
                            c["_value"], state=_s, qualification=_qq,
                            benefit_id=MODELED_TOTAL_ID,
                            labels=(str(c.get("label") or ""),)))
    for i, r in enumerate(mt.get("reproductive_information") or ()):
        for tag, val in (("REPROCOST", r.get("cost_per_at_risk_couple_identified")),
                         ("REPROPRICE", (r.get("partner_test_price") or {}).get("usd")),
                         # the child's risk, priced with the two-copy value (coordinator, 2026-12-03): a prospective child's, in no total
                         ("REPROCHILD", (r.get("child_risk") or {}).get("expected_value_per_pregnancy")),
                         ("REPROTWO", (r.get("child_risk") or {}).get("two_copy_value"))):
            if val is not None:
                out.append(_derived(modeled_row_key(tag, i),
                                    "MODELED_REPRODUCTIVE_INFORMATION", val,
                                    state="UNRESOLVED",
                                    qualification="assumption_driven",
                                    benefit_id=MODELED_TOTAL_ID,
                                    labels=(str(r.get("gene") or ""),)))
    ps = mt.get("prepare_scenario") or {}
    for name, key in (("PREPARE_TODAY", "value_today"),
                      ("PREPARE_IF", "value_if_initiating"),
                      ("PREPARE_SUM", "per_drug_rows_sum")):
        if ps.get(key):
            out.append(_derived(f"d:MODELED_{name}", f"MODELED_{name}",
                                ps.get(key), state="UNRESOLVED",
                                qualification="assumption_driven",
                                benefit_id=MODELED_TOTAL_ID,
                                labels=(str(ps.get("label") or ""),)))
    return out


def derived_entities(payload) -> list[Entity]:
    """Entities the canonical set implies but does not list as results.

    The reconciled headline and its residual; the qualification buckets; and
    the ratios and intervals of the pooled model, each tied to the state of
    the pooled NMB it restates. Read from the payload (object or dict), so a
    report rendered in-process and a run audited from disk agree.
    """
    qe = _get(payload, "qualified_economics") or {}
    rec = qe.get("reconciliation") or {}
    head = qe.get("headline") or {}
    out: list[Entity] = []
    hv = rec.get("headline_value")
    if hv is not None:
        st = "TRUE_ZERO" if hv == 0 else "QUALIFIED"
        out.append(_derived("d:HEADLINE", "HEADLINE", hv, state=st, he=True,
                            labels=HEADLINE_LABELS))
        out.append(_derived("d:RESIDUAL", "RESIDUAL",
                            rec.get("residual") or 0.0, state=st,
                            labels=HEADLINE_LABELS))
    for name, k, q, lab in (
            ("BUCKET_PARTIALLY_SUPPORTED", "partially_supported_total",
             "partially_supported", "partially supported"),
            ("BUCKET_ASSUMPTION_DRIVEN", "assumption_driven_total",
             "assumption_driven", "assumption-driven"),
            ("BUCKET_SCENARIO_OR_SYNTHETIC", "scenario_or_synthetic_total",
             "synthetic", "scenario or synthetic")):
        v = head.get(k)
        if v is not None:
            out.append(_derived(f"d:{name}", name, v, state="UNRESOLVED",
                                qualification=q, labels=(lab,)))
    # THE MODELED TOTAL OF EVERY FINDING, beside the qualified headline and
    # never mistaken for it: UNRESOLVED, not headline-eligible, so a copy
    # printed with a qualified label fails parity.
    out.extend(modeled_total_entities(payload))
    res = results_of(payload)
    ents = [result_entity(r) for r in res]
    for e in ents:
        if e.quantity == "EXPECTED_COST_OFFSET":
            roi = roi_entity(e)
            if roi is not None:
                out.append(roi)
    nmb = next((e for e in ents if e.benefit_id == POOLED_NMB_ID
                and e.quantity == "NMB"), None)
    if nmb is None or nmb.value is None:
        return out
    unc = _get(payload, "uncertainty")
    if _get(unc, "psa_available"):
        n = int(_get(unc, "psa_iterations") or 0) or None
        for name, attr in (("P_COST_EFFECTIVE", "probability_cost_effective"),
                           ("P_COST_SAVING", "probability_cost_saving")):
            v = _get(unc, attr)
            if isinstance(v, (int, float)):
                out.append(_derived(f"d:{name}", name, v, unit="probability",
                                    kind="ratio", iterations=n, parent=nmb))
        for pt in _get(unc, "ceac") or ():
            if float(pt.get("wtp", pt.get("lam", -1))) == 0:
                p0 = pt.get("p_cost_effective", pt.get("prob"))
                if isinstance(p0, (int, float)):
                    out.append(_derived("d:CEAC_AT_ZERO", "CEAC_AT_ZERO", p0,
                                        unit="probability", kind="ratio",
                                        iterations=n, parent=nmb))
                break
        for name, attr in (("PSA_NMB_CI_LOW", "nmb_ci_low"),
                           ("PSA_NMB_CI_HIGH", "nmb_ci_high")):
            v = _get(unc, attr)
            if isinstance(v, (int, float)):
                out.append(_derived(f"d:{name}", name, v, parent=nmb))
    rc = _get(payload, "reference_case")
    if _get(rc, "available") and isinstance(_get(rc, "icer"), (int, float)):
        out.append(_derived("d:ICER", "ICER", _get(rc, "icer"),
                            unit="USD/QALY", kind="ratio", parent=nmb))
    plain = _get(payload, "plain_language") or {}
    conf = plain.get("confidence") or {}
    if conf.get("available") and isinstance(conf.get("n_in_100"),
                                            (int, float)):
        # The plain-language layer's own "N of every 100 runs", carried on
        # the payload as-is: its own entity, with the pooled result's state.
        out.append(_derived("d:CONFIDENCE_N_IN_100", "CONFIDENCE_N_IN_100",
                            float(conf["n_in_100"]) / 100.0,
                            unit="probability", kind="ratio", iterations=100,
                            parent=nmb))
    for n_ in plain.get("number_needed_to_screen") or ():
        v = n_.get("number_needed_to_screen")
        if isinstance(v, (int, float)) and v > 0:
            cond = re.sub(r"[^A-Za-z0-9]+", "_", str(n_.get("condition")
                                                    or "")).strip("_")
            out.append(_derived(f"d:NNS:{cond}", "NNS", v, unit="count",
                                kind="ratio", parent=nmb))
    return out


#: Statements that are claims ABOUT the pooled result rather than restated
#: parts of it: each says how likely the pooled strategy is to be worth doing,
#: or how many must act for one to benefit.
PROBABILITY_CLAIMS = frozenset({"P_COST_EFFECTIVE", "P_COST_SAVING",
                                "CEAC_AT_ZERO", "CONFIDENCE_N_IN_100", "NNS"})


#: What a probability claim carries beside it when the pooled result it describes is NOT evidence-qualified (project, 2026-11-29, "fix ALL
#: hidden values that are calculated"; the label is one of his four provenance labels, `core.provenance_labels`). The figure is shown, marked,
#: never hidden, and never in a headline: the headline-role refusal below stands.
PROBABILITY_LABEL = _pl.CALCULATED_FROM_PUBLISHED
PROBABILITY_BASIS = ("a simulation over the model's published and assumed inputs, on a pooled result that is not evidence-qualified; "
                     "it is not a decision rule")

#: What a probability claim says in its place when the simulation it comes from varied nothing: the share of draws of a model with no
#: uncertainty is 0% or 100% by construction, so it is an inability, not a hidden value. Never 0%.
PROBABILITY_INABILITY = "not stated: the simulation varied nothing, so a share of its draws would describe no uncertainty"

#: The wording that used to replace a probability claim on an unqualified pool. Kept so a stale caller fails a test instead of printing a guess;
#: nothing renders it any more.
PROBABILITY_WITHHELD = "not stated: the pooled result it describes is unresolved"


def probability_claims_released(payload) -> bool:
    """Whether the pooled result the probability claims describe is evidence-qualified (a claim then needs no label)."""
    return bool(_get(_get(payload, "uncertainty"),
                     "probability_claims_qualified"))


def probability_claims_degenerate(payload) -> bool:
    """Whether the simulation behind the probability claims drew the same net monetary benefit every time: an interval with no width, at a
    value that is not zero. Any share of such draws is certain by construction, so the page says so in words instead of printing it.
    A zero-width interval AT ZERO is the unset default of a payload that carries no interval, not a finding about the draws."""
    unc = _get(payload, "uncertainty")
    if not _get(unc, "psa_available"):
        return False   # no simulation at all: there is no claim, and the page already says no analysis ran
    lo, hi = _get(unc, "nmb_ci_low"), _get(unc, "nmb_ci_high")
    return bool(isinstance(lo, int | float) and isinstance(hi, int | float) and not isinstance(lo, bool)
                and lo == hi and lo != 0)


def probability_label_markup() -> str:
    """The label with its basis in small text, for a caller that already knows the pool is not evidence-qualified."""
    return _label_html(PROBABILITY_LABEL, PROBABILITY_BASIS)


def probability_label_html(payload) -> str:
    """The label (with its basis in small text) that sits beside a probability claim on a pooled result that is not evidence-qualified;
    empty when the pool is qualified. The parity audit requires it in the claim's own row."""
    return "" if probability_claims_released(payload) else probability_label_markup()


def ratio_released(payload, ent: Entity) -> bool:
    """THE release rule for a ratio or probability statement.

    A ratio whose value exists is stated, with the state of the result it
    describes beside it. A probability claim about a pooled result that is
    not evidence-qualified is stated too, WITH THE PROVENANCE LABEL beside it
    (project, 2026-11-29: calculated values are shown, marked, not hidden); the
    audit requires the label in the claim's row. What is not stated is a
    claim whose simulation varied nothing (`probability_claims_degenerate`):
    an inability, said in words. The renderers call `ratio()` through this
    and the parity audit reads it to decide which ratios must be rendered,
    so the two cannot disagree about what is withheld; a withheld figure
    printed anyway comes back from `ratio()` unanchored, and the audit
    reports it.
    """
    if ent is None or ent.value is None:
        return False
    if ent.quantity in PROBABILITY_CLAIMS:
        return not probability_claims_degenerate(payload)
    return True


_DEFAULT_FMT = {"USD": "usd", "USD/QALY": "usd", "QALY": "num",
                "life-years": "num", "probability": "pct",
                "ratio": "ratio_to_one", "count": "one_in"}


def anchor(ent: Entity | None, text: str, *, component: str | None = None,
           fmt: str | None = None, tag: str = "span",
           role: str | None = None) -> str:
    """`text` wrapped in the anchor for `ent` (or one of its components).

    `text` is the already-rendered figure and is inserted as is; the caller
    has escaped it. No entity, no anchor: an unanchored figure is reported by
    the audit rather than silently matched. `role="headline"` marks the figure
    presented as THE headline, which the audit requires to be
    headline-eligible.
    """
    if ent is None:
        return text
    if component is not None:
        if component not in dict(ent.components):
            return text
        unit = "USD"
    else:
        unit = ent.unit
    attrs = [("data-econ-key", ent.key), ("data-econ-id", ent.benefit_id),
             ("data-econ-q", ent.quantity)]
    if component is not None:
        attrs.append(("data-econ-c", component))
    # NO VALUE ATTRIBUTE. The audit compares what the reader sees with the
    # canonical value it resolves the key to; a value written into the
    # markup would only give raw-HTML checkers a second copy to find.
    attrs += [("data-econ-arm", ent.arm), ("data-econ-ben", ent.beneficiary),
              ("data-econ-state", ent.state),
              ("data-econ-qual", ent.qualification),
              ("data-econ-he", "yes" if ent.headline_eligible
               and component is None else "no"),
              ("data-econ-unit", unit),
              ("data-econ-fmt", fmt or _DEFAULT_FMT.get(unit, "num"))]
    if ent.pathway_id is not None:
        attrs.append(("data-econ-pid", ent.pathway_id))
    if role:
        attrs.append(("data-econ-role", role))
    a = " ".join(f'{k}="{_html.escape(str(val), quote=True)}"'
                 for k, val in attrs)
    return f"<{tag} {a}>{text}</{tag}>"


def ratio(ent: Entity | None, text: str, *, fmt: str | None = None,
          payload=None) -> str:
    """A ratio or probability statement, anchored. THE one helper every
    P(cost-effective), P(cost-saving), "N of M", CEAC-at-zero, ICER and
    number-needed-to-screen figure goes through, so a release gate wraps one
    call site rather than seven."""
    if ent is None or not ratio_released(payload, ent):
        return text
    return anchor(ent, text, fmt=fmt)


def state_label(ent: Entity | None) -> str:
    """The badge text for an entity's state, for a row that has none."""
    if ent is None:
        return ""
    if ent.state in ("QUALIFIED", "TRUE_ZERO"):
        return "EVIDENCE-QUALIFIED"
    return ent.state.replace("_", " ")


def derived_ratio(ent: Entity | None, text: str, *, num: str = "DELTA_COST_2019_USD", den: str = "DELTA_QALY") -> str:
    """`text` (one figure: a ratio the report calculates, such as cost per QALY gained) wrapped so the audit can check it: the
    figure must equal the entity's own `num` component divided by its `den` component. No entity, or either component missing: no
    wrapper, so an unverifiable ratio is reported by the audit rather than passed."""
    if ent is None or num not in dict(ent.components) or den not in dict(ent.components):
        return text
    a = " ".join(f'{k}="{_html.escape(str(v), quote=True)}"' for k, v in (
        ("data-econ-derived", "ratio"), ("data-econ-dkey", ent.key), ("data-econ-num", num), ("data-econ-den", den)))
    return f"<span {a}>{text}</span>"


def row(*ents) -> str:
    """` data-econ-row="k1 k2"`: the entities this row, card or item presents.

    The audit requires every anchored figure to sit inside a row that lists
    it, and that row's own text to carry the figure's state.
    """
    keys: list[str] = []
    for e in ents:
        k = e if isinstance(e, str) else getattr(e, "key", None)
        if k and k not in keys:
            keys.append(k)
    if not keys:
        return ""
    return f' data-econ-row="{" ".join(keys)}"'


def headline_parts(payload) -> dict:
    """name -> Entity for the headline, the residual and the buckets."""
    return {e.quantity: e for e in derived_entities(payload)
            if e.kind == "derived" and e.benefit_id == "headline"}
