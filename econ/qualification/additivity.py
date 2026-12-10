# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""May these modeled rows be added, or would adding them count something twice?

WHY THIS EXISTS. `econ.modeled_total` published the sum of its rows with a
plain `sum()`. Nothing checked that the rows were commensurable (one at the
source's 5% discount beside rows at 3%, a genome-first screening value beside
post-sequencing values) or that no two of them claimed the same consequence.
The identity layer that can answer both (`econ.modeled_identity`,
`econ.double_counting`) was attached to the rows only AFTER the sums.

WHAT THIS IS NOT. It is not a ban on combining components. Different
diseases, different horizons, a QALY-only row beside a cost-only row, a lifetime
value split into its first 10 years and the years after: all of that is
legitimate and is added exactly as before, to the cent. A set is refused only
for a reason this module can name and show:

  OVERLAP (double credit)
    * two rows claim the same (intervention, outcome), through
      `double_counting.assert_unique_credit` -- the repository's single
      duplicate-credit authority; this module does not carry a second copy;
    * two windows of one outcome that are not a declared disjoint pair
      (`modeled_identity.DISJOINT_WINDOWS`): the same window twice, or a
      windowless row beside a windowed one. `first_10y` + `after_10y` is the
      declared pair and is NOT double credit;
    * a pool row for a disease a carrier value in the same sum owns
      (`CarrierValue.diseases`).
  ROLE / CONSTRUCT / UNITS
    * a row whose role cannot enter a subtotal (a benchmark alternate, a
      refusal, a conditional or another beneficiary's value);
    * a row that is not a QALY-based net monetary benefit (a cost offset, a
      value of information, a life-year NMB cannot be added to one);
    * a cost of unknown price year (in no constant-dollar sum).
  POPULATION
    * a value that accrues to relatives (a cascade-testing row) beside the
      person's own: another beneficiary's value is never in a personal total.
  BASIS (declared, never inferred; `BASIS_REFUSES` names the ones that refuse)
    * discount rates that the rows themselves declare and that differ;
    * perspectives that the rows themselves declare and that differ, read
      from the row's OWN `perspective` field (the pediatric registry's) and
      from its source setting, normalized to the repository's canonical
      `economic_attribution.Perspective` (a consumer's own costs beside the
      health-care sector's, a societal figure beside either);
    * a genome-first SCREENING value beside post-sequencing values (the
      project 2026-09-28 rule: never silently mixed).
  DISCLOSED, NEVER REFUSED
    * a source that did not count cost reductions (a partial cost scope, not a
      different perspective: it states what it left out);
    * every axis a row does not state, the horizons present, the ages at which
      the values are struck.

THREE-VALUED, NOT TWO. An axis a row does not state is UNSTATED. It is
disclosed with the verdict and never counted as a conflict, because refusing on
"not stated" would erase totals that are legitimate, and counting it as
compatible would be an invention. Only a declared conflict refuses.

HORIZON. Rows of different horizons are added when they are different
consequences: each is the value of one decision over the window that decision
is about. The horizons present, and the ages at which the values are struck,
are DISCLOSED. Horizons conflict only as an overlap in time on one outcome
(above).

UNVERIFIABLE ROWS. A non-zero row with no authored identity cannot be checked
for duplicate credit. The ledger refuses such a record rather than admit it
(`MissingEconomicIdentity`); `unverifiable` chooses between that and
disclosing it, and `UNVERIFIABLE_BY_TIER` says which each published figure
does. A zero row cannot double-count and is never in question.

FAIL CLOSED. A refused set has NO total: `total()` returns None, never 0.0,
and every consumer renders "not summed" with the reason. The guard never
raises into a build: a ledger exception becomes a conflict on the verdict.
What a refusal leaves visible is the legitimate part: `groups` are the
subtotals that DO exist (rows that agree on the refusing axes and do not
overlap each other), and `barred_rows` name each row that can enter none.

NUMBERS ARE UNCHANGED. For an additive set `total()` is the same expression the
model used (`sum(float(r["nmb"]) for r in rows)`, same order), so every
pre-existing figure is bit-identical.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.additivity` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.additivity"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "additivity", _sys.modules[__name__])

import re
from collections import defaultdict
from dataclasses import dataclass

from econ.qualification import double_counting as _dc
from econ.qualification import modeled_identity as _mi
from econ.attribution.economic_attribution import Perspective as _Perspective

# ── the axes ─────────────────────────────────────────────────────────────

#: THE CANONICAL PERSPECTIVES, from the repository's one authority
#: (`econ.economic_attribution.Perspective`: "intended to be the one the credit
#: layer reads"); this module carries no enum of its own. Its own words:
#: HEALTHCARE_SECTOR is "payer and provider direct medical costs" (a payer
#: perspective and a health-care-sector perspective are the same class, which
#: is why the engine already sums them); SOCIETAL "CONTAINS the healthcare-sector
#: figure; never additive with it"; PATIENT_OUT_OF_POCKET is "what the individual
#: pays at the counter ... a transfer from the payer perspective and a cost from
#: this one -- so it must not be added to a healthcare-sector arm either".
PERSPECTIVE_HEALTH_SYSTEM = _Perspective.HEALTHCARE_SECTOR.value
PERSPECTIVE_SOCIETAL = _Perspective.SOCIETAL.value
PERSPECTIVE_CONSUMER = _Perspective.PATIENT_OUT_OF_POCKET.value
PERSPECTIVE_EMPLOYER = _Perspective.EMPLOYER.value

_PERSPECTIVE_LABEL = {
    PERSPECTIVE_HEALTH_SYSTEM: "health-care sector (payer and provider costs)",
    PERSPECTIVE_SOCIETAL: "societal",
    PERSPECTIVE_CONSUMER: "consumer (the person's own costs)",
    PERSPECTIVE_EMPLOYER: "employer",
}

#: A source that states it did not count the cost reductions its intervention
#: produced. A SCOPE LIMIT of that source, not a perspective: it is disclosed
#: with the verdict and never refuses a sum.
COST_SCOPE_PARTIAL = "cost reduction not counted"

#: HOW A DECLARATION IS READ. A FIXED KEYWORD TABLE over the text a source or a
#: row states about its perspective; anything it does not match is UNSTATED
#: (None) and an ambiguous declaration is UNSTATED too: never guessed. Only the
#: HEAD of the declaration is read, the clause before its first ':' or ';',
#: because what follows is a qualifier that may name another party without
#: declaring it: the pediatric registry's "the consumer, assuming full insurance
#: coverage: ... the payer cost is reported apart and not charged" is a consumer
#: figure, and a match on the word "payer" would read it as the opposite. A
#: consumer or individual declaration is recognized at the START of the head
#: ("the consumer", "the individual"). Every setting and registry string the
#: engine carries is classified by a test, so nothing is classified silently.
_HEAD = re.compile(r"[:;]")
_CONSUMER = re.compile(r"^(the\s+)?(consumer|individual|patient|household)\b")
_PERSPECTIVE_TABLE = (
    ("societal", PERSPECTIVE_SOCIETAL),
    ("employer", PERSPECTIVE_EMPLOYER),
    ("out-of-pocket", PERSPECTIVE_CONSUMER),
    ("out of pocket", PERSPECTIVE_CONSUMER),
    ("payer", PERSPECTIVE_HEALTH_SYSTEM),
    ("government", PERSPECTIVE_HEALTH_SYSTEM),
    ("nhs", PERSPECTIVE_HEALTH_SYSTEM),
    ("health care sector", PERSPECTIVE_HEALTH_SYSTEM),
    ("health-care sector", PERSPECTIVE_HEALTH_SYSTEM),
    ("healthcare sector", PERSPECTIVE_HEALTH_SYSTEM),
    ("health system", PERSPECTIVE_HEALTH_SYSTEM),
    ("health-system", PERSPECTIVE_HEALTH_SYSTEM),
)

#: WHY DIFFERENT DECLARED PERSPECTIVES REFUSE, in the repository's own terms.
_PERSPECTIVE_WHY = ("what one counts as a cost the other counts as a transfer or "
                    "contains (a person's own costs are a transfer from the payer's "
                    "side, and a societal figure contains the health-care-sector "
                    "one), so a total would add figures that count different things "
                    "as costs")

STAGE_SCREENING = "genome-first screening"
STAGE_POST_SEQUENCING = "post-sequencing"

#: Roles that can enter a subtotal, from the ledger's own definition.
_ENTERING_ROLES = frozenset(r.value for r in _dc.AggregationRole if r.enters_subtotal)

#: The only construct that can be added to another net monetary benefit.
CONSTRUCT = _mi.CONSTRUCT

UNVERIFIABLE_REFUSE = "refuse"
UNVERIFIABLE_DISCLOSE = "disclose"

#: WHAT A ROW WITH NO AUTHORED IDENTITY DOES TO A SUM, BY TIER. The guard can
#: establish neither overlap nor its absence for such a row. The
#: EVIDENCE-SUPPORTED figure is the one a reader may rely on, so it fails
#: closed: no total over a row the ledger cannot check. The RESEARCH figure is
#: by its own label modeled and unresolved (project, 2026-09-24: every finding is
#: priced and reaches a headline), so it keeps every row it always had and
#: DISCLOSES the unverifiable ones by name; the qualified ledger already keeps
#: them out of its own headline (`QualifiedEconomics.unkeyed_excluded`).
UNVERIFIABLE_BY_TIER = {"evidence": UNVERIFIABLE_REFUSE,
                        "research": UNVERIFIABLE_DISCLOSE}

#: WHICH DECLARED BASIS DIFFERENCES REFUSE A SUM. One line to change if the
#: owner decides a difference should be disclosed instead; the verdict reports
#: a disclosed difference under `disclosed["basis_differences"]`, never silently.
BASIS_REFUSES = frozenset({"discount_rate", "perspective", "stage"})

#: The conflict kinds that bar a ROW (not a pair) from every subtotal.
_ROW_LEVEL = frozenset({"role", "construct", "price_year", "population",
                        "unverifiable_identity", "unreadable_row"})

#: The name of the input that declares a row's value is at the source's own
#: discount rate (not restated), as `modeled_total` records it.
SOURCE_DISCOUNT_INPUT = "source discount rate"


def perspective_parse(text) -> tuple[str | None, bool]:
    """(canonical perspective or None, ambiguous). The perspective a
    declaration NAMES, read from its head clause only. Ambiguous means the head
    names two different perspectives ("Healthcare sector (reference case),
    societal reported alongside" names both and states one as primary in
    prose): it is then not classified, and is reported, never guessed. No
    guess in either direction: a missed refusal and a false one are both
    worse than a disclosed gap."""
    head = _HEAD.split(str(text or "").strip().lower(), 1)[0].strip()
    found = {cls for kw, cls in _PERSPECTIVE_TABLE if kw in head}
    if _CONSUMER.match(head):
        found.add(PERSPECTIVE_CONSUMER)
    if len(found) == 1:
        return next(iter(found)), False
    return None, len(found) > 1


def perspective_of(text) -> str | None:
    """The canonical perspective a declaration states, or None."""
    return perspective_parse(text)[0]


def cost_scope_of(setting) -> str | None:
    """COST_SCOPE_PARTIAL when the source says it did not count cost
    reductions, else None (not stated)."""
    return (COST_SCOPE_PARTIAL if COST_SCOPE_PARTIAL in str(setting or "").lower()
            else None)


def stage_class_of(stage) -> str | None:
    """Genome-first screening, post-sequencing, or None when not stated."""
    if stage == _mi.STAGE_SCREENING:
        return STAGE_SCREENING
    if stage in (_mi.STAGE_RETURN, _mi.STAGE_ACTING):
        return STAGE_POST_SEQUENCING
    return None


# ── one row's claim ──────────────────────────────────────────────────────

@dataclass(frozen=True)
class Claim:
    label: str
    family: str
    nmb: float
    identity: dict | None
    context: dict | None
    discount: float | None
    discount_sources: tuple
    perspective: str | None
    stage: str | None
    horizon: str | None
    price_year_known: bool
    cost_scope: str | None = None
    age: float | None = None
    condition: str | None = None
    perspective_source: str | None = None      # "row", "context" or "engine"
    perspective_text: str | None = None        # as the row or source stated it
    perspective_ambiguous: bool = False

    @property
    def credit_key(self):
        i = self.identity
        if not i:
            return None
        return (i["intervention_id"], i["clinical_outcome_id"])

    @property
    def stem(self) -> str:
        i = self.identity or {}
        return str(i.get("clinical_outcome_id") or "").split("@")[0]

    @property
    def window(self) -> str:
        return str((self.identity or {}).get("window") or "")


def _label(row: dict) -> str:
    for k in ("label", "decision", "condition", "finding", "gene"):
        if row.get(k):
            return str(row[k])
    return "?"


def _declared_discounts(row: dict, context: dict | None):
    """(value or None, sources, disagreement). From the row's source context
    and from its own 'source discount rate' input; a disagreement between the
    two is itself a conflict (the row contradicts itself)."""
    found = {}
    if context and context.get("source_discount_rate") is not None:
        found["context"] = float(context["source_discount_rate"])
    for i in row.get("inputs") or ():
        d = i if isinstance(i, dict) else getattr(i, "as_dict", lambda: {})()
        if d.get("name") == SOURCE_DISCOUNT_INPUT and d.get("value") is not None:
            found["input"] = float(d["value"])
    vals = set(found.values())
    if not vals:
        return None, (), False
    return (sorted(vals)[0], tuple(sorted(found)), len(vals) > 1)


def claim_of(row: dict, family: str, lifetime_bases=frozenset(),
             carrier_keys=None, engine_rate=None) -> tuple[Claim, tuple]:
    """The claim one row makes, from the identity and context it carries or,
    when the sum is taken before they are attached, from the same producers
    that attach them (`modeled_identity.identity` / `.context`) with the same
    arguments. Returns (claim, the axes on which the row contradicts itself).

    THE PERSPECTIVE is read from the row's OWN `perspective` field first (the
    pediatric registry's, declared per calculation), then from its source
    context's `setting`; a row whose two declarations name different
    perspectives contradicts itself. A row that declares none is UNSTATED."""
    ident = row.get("identity") if "identity" in row else None
    if ident is None and "identity" not in row:
        ident = _mi.identity(row, "PRIMARY", lifetime_bases, carrier_keys)
    ctx = row.get("model_context") if "model_context" in row else None
    if ctx is None and "model_context" not in row:
        ctx = _mi.context(row)
    disc, dsrc, contradiction = _declared_discounts(row, ctx)
    contradictions = ["discount_rate"] if contradiction else []
    row_text = row.get("perspective") if isinstance(row.get("perspective"), str) else None
    ctx_text = (ctx or {}).get("setting")
    p_row, amb_row = perspective_parse(row_text)
    p_ctx, amb_ctx = perspective_parse(ctx_text)
    persp, psrc, ptext = ((p_row, "row", row_text) if p_row is not None else
                          (p_ctx, "context", ctx_text) if p_ctx is not None else
                          (None, None, None))
    if p_row is not None and p_ctx is not None and p_row != p_ctx:
        contradictions.append("perspective")
    ambiguous = persp is None and (amb_row or amb_ctx)
    if family == "engine":
        # the pooled engine's rows are, by the modeled-total contract, valued at
        # the engine's own discount rate and under the engine's own DECLARED
        # perspective, the health-care sector (`engine.py` methods table:
        # "Healthcare sector (reference case)"; `report_checks.model_framework`):
        # declared once there, read here, never inferred from the row
        if disc is None and engine_rate is not None:
            disc, dsrc = float(engine_rate), ("engine",)
        if persp is None:
            persp, psrc = PERSPECTIVE_HEALTH_SYSTEM, "engine"
    cpy = row.get("cost_price_year")
    age = row.get("age_at_identification")
    return (Claim(
        label=_label(row), family=family, nmb=float(row.get("nmb") or 0.0),
        identity=ident, context=ctx, discount=disc, discount_sources=dsrc,
        perspective=persp,
        stage=stage_class_of((ctx or {}).get("stage")),
        horizon=((ctx or {}).get("source_horizon") or row.get("horizon") or None),
        price_year_known=str(cpy) != "unknown",
        cost_scope=cost_scope_of((ctx or {}).get("setting")),
        age=(float(age) if isinstance(age, int | float) else None),
        condition=(str(row["condition"]) if family == "engine" and row.get("condition")
                   else None),
        perspective_source=psrc, perspective_text=ptext,
        perspective_ambiguous=bool(ambiguous)), tuple(contradictions))


# ── the verdict ──────────────────────────────────────────────────────────

def _conflict(kind: str, rows, detail: str) -> dict:
    return {"kind": kind, "rows": sorted(set(rows)), "detail": detail}


def _overlaps(claims, owners) -> list[dict]:
    """Every way two claims in one set could be crediting one consequence.
    The ONLY place overlap is decided: `assess` and the subtotals a refusal
    leaves visible both come through here."""
    conflicts: list[dict] = []
    keyed = [c for c in claims if c.family != "engine" and c.identity is not None]

    # duplicate credit: the repository's single authority
    try:
        _dc.assert_unique_credit([(c.label, c.credit_key) for c in keyed])
    except _dc.DuplicateEconomicCredit as e:
        conflicts.append(_conflict("duplicate_credit", [c.label for c in keyed], str(e)))
    except _dc.MissingEconomicIdentity as e:
        conflicts.append(_conflict("unverifiable_identity", [c.label for c in keyed], str(e)))

    # windows of one outcome: disjoint only by declaration
    by_stem: dict[tuple, list[Claim]] = defaultdict(list)
    for c in keyed:
        by_stem[(c.identity["intervention_id"], c.stem)].append(c)
    for (iv, stem), cs in sorted(by_stem.items()):
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                a, b = cs[i], cs[j]
                if a.credit_key == b.credit_key:
                    continue                        # already the duplicate-credit conflict
                if (a.window and b.window and a.window != b.window
                        and frozenset({a.window, b.window}) in _mi.DISJOINT_WINDOWS):
                    continue                        # first_10y + after_10y: legitimate
                why = ("the same window" if a.window == b.window else
                       "a windowless row beside a windowed one" if not (a.window and b.window)
                       else "windows that are not a declared disjoint pair")
                conflicts.append(_conflict(
                    "overlap", [a.label, b.label],
                    f"both claim {iv} / {stem} over {why}: one consequence would be "
                    f"credited twice"))

    # a pool row for a disease a decision in this same set owns
    for c in claims:
        if c.family == "engine" and c.condition in owners and c.nmb:
            conflicts.append(_conflict(
                "overlap", [c.label, owners[c.condition]],
                f"the pooled disease {c.condition} is owned by the carrier value "
                f"{owners[c.condition]} in the same sum: the outcome would be priced twice"))
    return conflicts


def assess(rows, **kw) -> dict:
    """The verdict on adding `rows` (see `_assess`). It NEVER raises into a
    build: an error inside the guard is itself a refusal (`guard_error`), so a
    figure the guard could not check is never a figure it published."""
    try:
        return _assess(rows, **kw)
    except Exception as e:                                   # fail closed
        return {"additive": False, "name": str(kw.get("name") or ""), "n_rows": 0,
                "sequencing_sunk": bool(kw.get("sequencing_sunk", True)),
                "conflicts": [_conflict("guard_error", [],
                                        f"the additivity check could not be completed "
                                        f"({type(e).__name__}: {e}); nothing is summed")],
                "disclosed": {}, "basis": {}, "groups": [], "barred_rows": [],
                "rule": ""}


def _assess(rows, *, families=None, lifetime_bases=frozenset(), carrier_keys=None,
            disease_owners=None, engine_rate=None, sequencing_sunk: bool = True,
            unverifiable: str = UNVERIFIABLE_REFUSE, name: str = "",
            basis_refuses=None, nominal: bool = False) -> dict:
    """The verdict on adding `rows` (dicts with `nmb`).

    `families`: {id(row): family}; a row with a `decision` is a decision, any
    other is the pooled engine's. `disease_owners`: {coi_key: decision key}
    for the carrier values IN THIS SET, so a pool row for a disease a decision
    owns is caught. `basis_refuses`: which declared basis differences refuse
    (default `BASIS_REFUSES`); the others are disclosed. `nominal`: the set is,
    by its own label, of rows whose price year is unknown, so the price-year
    rule does not apply to it (every other rule does).

    Returns {"additive", "name", "n_rows", "conflicts", "disclosed", "basis",
    "groups", "barred_rows"}; never raises."""
    families = families or {}
    refuses = BASIS_REFUSES if basis_refuses is None else frozenset(basis_refuses)
    owners = dict(disease_owners or {})
    claims: list[Claim] = []
    conflicts: list[dict] = []
    skipped_zero = 0
    for r in rows:
        v = r.get("nmb")
        if v is None or abs(float(v)) < 1e-12:
            skipped_zero += 1
            continue
        fam = families.get(id(r)) or ("decision" if r.get("decision") else "engine")
        try:
            c, contradictions = claim_of(r, fam, lifetime_bases, carrier_keys, engine_rate)
        except Exception as e:                      # a producer error is a refusal
            conflicts.append(_conflict("unreadable_row", [_label(r)], f"{type(e).__name__}: {e}"))
            continue
        claims.append(c)
        if "discount_rate" in contradictions:
            conflicts.append(_conflict(
                "discount_rate", [c.label],
                "the row declares two different discount rates (its source "
                "context and its own 'source discount rate' input)"))
        if "perspective" in contradictions:
            conflicts.append(_conflict(
                "perspective", [c.label],
                "the row declares two different perspectives (its own "
                "'perspective' field and its source context's setting)"))

    # -- unverifiable identity ---------------------------------------------
    unverifiable_rows = sorted(c.label for c in claims
                               if c.family != "engine" and c.identity is None)
    if unverifiable_rows and unverifiable == UNVERIFIABLE_REFUSE:
        conflicts.append(_conflict(
            "unverifiable_identity", unverifiable_rows,
            "a non-zero row with no authored (intervention, outcome) cannot be checked "
            "for duplicate credit, so it is refused rather than admitted"))

    # -- role, construct, price year, population: one row at a time ---------
    for c in claims:
        if c.family != "engine" and c.identity is not None:
            role = str(c.identity.get("role") or "")
            if role not in _ENTERING_ROLES:
                conflicts.append(_conflict(
                    "role", [c.label], f"role {role or 'unstated'} cannot enter a subtotal"))
            if str(c.identity.get("construct") or "") != CONSTRUCT:
                conflicts.append(_conflict(
                    "construct", [c.label],
                    f"{c.identity.get('construct')} is not a QALY-based net monetary benefit, "
                    "so it cannot be added to one"))
            if str(c.identity.get("clinical_outcome_id") or "").endswith("@relatives"):
                conflicts.append(_conflict(
                    "population", [c.label],
                    "the value accrues to the person's relatives, not to the person: another "
                    "beneficiary's value is in no personal total"))
        if not c.price_year_known and not nominal:
            conflicts.append(_conflict(
                "price_year", [c.label],
                "a cost of unknown price year is in no constant-dollar sum"))

    # -- overlap: one decision point ---------------------------------------
    conflicts += _overlaps(claims, owners)

    # -- basis: only DECLARED values can differ ----------------------------
    def _declared(attr):
        out = defaultdict(list)
        for c in claims:
            v = getattr(c, attr)
            if v is not None:
                out[v].append(c.label)
        return out

    basis_differences = []

    def _basis(kind, by, detail):
        if len(by) < 2:
            return
        rows_ = [x for v in by.values() for x in v]
        if kind in refuses:
            conflicts.append(_conflict(kind, rows_, detail))
        else:
            basis_differences.append(_conflict(kind, rows_, detail))

    disc = _declared("discount")
    _basis("discount_rate", disc,
           "rows declare different discount rates (" + ", ".join(
               f"{k:g}: {len(v)} row(s)" for k, v in sorted(disc.items())) +
           "); present values at different rates are not commensurable")
    persp = _declared("perspective")
    _basis("perspective", persp,
           "rows declare different perspectives (" + "; ".join(
               f"{_PERSPECTIVE_LABEL.get(k, k)}: {len(v)} row(s)"
               for k, v in sorted(persp.items())) + "): " + _PERSPECTIVE_WHY)
    stages = _declared("stage")
    _basis("stage", stages,
           "a genome-first screening value and post-sequencing values answer different "
           "questions and are never silently mixed (owner, 2026-09-28)")

    disclosed = {
        "horizons": sorted({str(c.horizon) for c in claims if c.horizon}),
        "windows": sorted({c.window for c in claims
                           if c.identity is not None and c.window}),
        "identification_ages": sorted({c.age for c in claims if c.age is not None}),
        "cost_scope_partial_rows": sorted(c.label for c in claims
                                          if c.cost_scope == COST_SCOPE_PARTIAL),
        # what each perspective was DECLARED as, row by row, beside its
        # canonical class (the engine's own declaration is not listed)
        "perspective_declarations": {
            cls: sorted({str(c.perspective_text)[:160] for c in claims
                         if c.perspective == cls and c.perspective_source in ("row", "context")})
            for cls in sorted({c.perspective for c in claims if c.perspective is not None})
            if any(c.perspective == cls and c.perspective_source in ("row", "context")
                   for c in claims)},
        "perspective_ambiguous_rows": sorted(c.label for c in claims
                                             if c.perspective_ambiguous),
        "basis_differences": basis_differences,
        "unstated": {
            "discount_rate": sum(1 for c in claims if c.discount is None and c.family != "engine"),
            "perspective": sum(1 for c in claims if c.perspective is None and c.family != "engine"),
            "stage": sum(1 for c in claims if c.stage is None and c.family != "engine"),
        },
        "unverifiable_rows": unverifiable_rows,
        "engine_rows": sorted(c.label for c in claims if c.family == "engine"),
        "zero_rows_skipped": skipped_zero,
    }
    verdict = {
        "additive": not conflicts, "name": name, "n_rows": len(claims),
        "sequencing_sunk": bool(sequencing_sunk),
        "conflicts": conflicts, "disclosed": disclosed,
        "basis": {"discount_rate": sorted(disc), "perspective": sorted(persp),
                  "stage": sorted(stages)},
        "rule": ("rows are added only when no two claim the same (intervention, outcome) "
                 "over overlapping time, every row is a QALY-based net monetary benefit "
                 "able to enter a subtotal for the person, and no basis they declare "
                 "differs; an axis a row does not state is disclosed, not refused"),
    }
    verdict["groups"], verdict["barred_rows"] = (
        ([], []) if not conflicts else _groups(claims, conflicts, refuses, owners))
    return verdict


_AXES = (("discount_rate", "discount"), ("perspective", "perspective"), ("stage", "stage"))


def _groups(claims, conflicts, refuses, owners):
    """When a set is refused, what is still legitimate: the rows that agree on
    the axes that refuse, partitioned, each subtotal reported only if its rows
    do not overlap each other. A row that can enter no subtotal (its role,
    construct, price year, population or identity) is named in `barred`, with
    why. Nothing is hidden by the refusal and nothing incompatible is added."""
    barred_why: dict[str, list[str]] = defaultdict(list)
    for c in conflicts:
        if c["kind"] in _ROW_LEVEL:
            for lab in c["rows"]:
                if c["kind"] not in barred_why[lab]:
                    barred_why[lab].append(c["kind"])
    by = defaultdict(list)
    for c in claims:
        if c.label in barred_why:
            continue
        by[tuple(getattr(c, attr) if axis in refuses else None
                 for axis, attr in _AXES)].append(c)
    groups = []
    for key, cs in sorted(by.items(), key=lambda kv: str(kv[0])):
        sub = {"rows": sorted(c.label for c in cs), "n_rows": len(cs),
               "value": _subtotal(cs, owners)}
        for (axis, _attr), v in zip(_AXES, key, strict=True):
            if axis in refuses:
                sub[axis] = v
        groups.append(sub)
    barred = [{"row": lab, "why": sorted(why)} for lab, why in sorted(barred_why.items())]
    return groups, barred


def _subtotal(cs, owners):
    """A subtotal of already-claimed rows, or None if they overlap each other."""
    if _overlaps(cs, owners):
        return None
    return round(sum(c.nmb for c in cs), 2)


def total(rows, verdict: dict):
    """The sum, exactly as the model has always taken it, or None when the
    verdict refuses. Never 0.0 for a refusal."""
    if not verdict["additive"]:
        return None
    return sum(float(r["nmb"]) for r in rows)


def rounded(value, ndigits: int = 2):
    """`round(value, ndigits)`, or None when `value` is a refusal (None)."""
    return None if value is None else round(value, ndigits)


def refusal_text(verdict: dict) -> str:
    """One sentence a reader can act on: why this total is not shown."""
    conflicts = verdict.get("conflicts") or []
    kinds = sorted({c["kind"] for c in conflicts})
    detail = (conflicts[0]["detail"] if conflicts else "").strip()
    detail = detail[:1].upper() + detail[1:]
    if detail and not detail.endswith("."):
        detail += "."
    more = len(conflicts) - 1
    return (f"Not summed ({', '.join(k.replace('_', ' ') for k in kinds)}). {detail}"
            + (f" {more} further conflict(s) are recorded in the payload." if more > 0 else ""))
