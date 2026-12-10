#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One synthetic person. One modality added at a time. Watch the value move.

SYNTHETIC DATA ONLY. No personal genome, bloodwork or clinical record is read.

WHAT MAKES THIS A PROOF RATHER THAN A TABLE. Six independently-constructed
contexts would demonstrate nothing -- six different people produce six
different answers and that is not news. So every layer here is applied with
`ctx.with_modality(...)` **from the immediately preceding context**, and the
harness asserts that `genomic_findings` is byte-identical on every row. The
genome is the control variable; the modality stack is the treatment.

THE COLUMN THAT MATTERS IS THE LAST ONE. "Why the result changed" is a typed
value, not a sentence someone wrote, and one of its legal values is
`state changed, economics did not`. That outcome is not a failure of the
model -- it is the honest and common case in a repository that refuses to
invent effect sizes, and building it as a fallback string would have let it
be mistaken for one.

Usage:  python3 tools/multimodal_benchmark.py [--json]
"""
from __future__ import annotations
# Restructure Phase 6: `tools.multimodal_benchmark` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.multimodal_benchmark"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "multimodal_benchmark", _sys.modules[__name__])

import json
import sys
from dataclasses import dataclass, field
from typing import Any, Callable

sys.path.insert(0, ".")

from core.clinical_measurement import (MeasurementSet,
                                       measurement_from_lab_value)
from core.clinical_state_context import (ClinicalStateContext, Diagnosis,
                                         DiagnosisStatus, FamilyHistory,
                                         FamilyHistoryEntry, Medication,
                                         MedicationStatus,
                                         PartnerTestingStatus, Relation,
                                         ReproductiveContext,
                                         ReproductivePlanning, TemporalContext)
from core.contextual_recompute import (ContextualPathway,
                                       assert_genome_untouched,
                                       recompute_contextual_state)
from core.use_context import Tristate
from econ.audit.attribution_v2 import DiscoveryModel
from econ.audit.value_transition import (TransitionResult, ValueTransition,
                                   classify_value_transition,
                                   monotonicity_audit)

ANALYSIS_DATE = "2026-09-11"
DRAWN_ON = "2026-06-01"

#: The control variable. Identical on every row, asserted at the end.
GENOME = ("HFE C282Y/C282Y (rs1800562 A/A)",
          "CYP2C19 *2/*2 (poor metabolizer)",
          "CFTR F508del heterozygous (carrier)")

BASE = ClinicalStateContext(
    sample_id="SYNTHETIC-MULTIMODAL-BENCHMARK",
    age_years=48.0, sex="M", genomic_findings=GENOME,
    genome_assay="synthetic WGS fixture",
    temporal=TemporalContext(analysis_date=ANALYSIS_DATE),
    is_scenario=True,
    context_source="synthetic benchmark bundle — not a real person")


def _labs(**markers) -> MeasurementSet:
    return MeasurementSet(
        tuple(measurement_from_lab_value(k, v, timestamp=DRAWN_ON)
              for k, v in markers.items()), sex="M")


# ══════════════════════════════════════════════════════════════════════════
# The layer machinery
# ══════════════════════════════════════════════════════════════════════════


@dataclass(frozen=True)
class Layer:
    """One modality arriving. Applied to whatever came before it."""

    name: str
    modality: str
    apply: Callable[[ClinicalStateContext], ClinicalStateContext]
    expectation: str
    """What this layer is SUPPOSED to move. Stated up front so a layer that
    silently does nothing is visible as a failed expectation rather than an
    uneventful row."""


@dataclass
class Row:
    """One line of the benchmark."""

    layer: str
    input_layers: tuple[str, ...]
    clinical_state: str = "—"
    decision: str = "—"
    comparator: str = "—"
    health_effect_status: str = "—"
    economic_status: str = "—"
    transition: TransitionResult | None = None
    why: str = ""
    notes: tuple[str, ...] = ()

    @property
    def why_changed(self) -> str:
        """Typed, not narrated. `state changed, economics did not` is a
        first-class outcome."""
        if self.transition is None:
            return self.why or "baseline"
        t = self.transition.transition
        if t is ValueTransition.PATHWAY_RESOLVED:
            return f"state changed, economics did not — {self.why}"
        if t is ValueTransition.VALUE_RETRACTED:
            return f"VALUE RETRACTED — {self.why}"
        if t is ValueTransition.STILL_UNRESOLVED:
            return f"still unresolved — {self.why}"
        if t is ValueTransition.UNCHANGED:
            return f"nothing moved — {self.why}"
        return f"{t.value} — {self.why}"

    def as_dict(self) -> dict:
        return {"layer": self.layer, "input_layers": list(self.input_layers),
                "clinical_state": self.clinical_state,
                "decision": self.decision, "comparator": self.comparator,
                "health_effect_status": self.health_effect_status,
                "economic_status": self.economic_status,
                "transition": (self.transition.as_dict() if self.transition
                               else None),
                "why_changed": self.why_changed, "notes": list(self.notes)}


def _wrap(s: str, width: int) -> list[str]:
    out, line = [], ""
    for word in str(s).split():
        if len(line) + len(word) + 1 > width:
            out.append(line)
            line = word
        else:
            line = f"{line} {word}".strip()
    out.append(line)
    return out or [""]


def render_table(rows: list[Row]) -> str:
    cols = [("INPUT LAYERS", "input_layers", 22),
            ("CLINICAL STATE", "clinical_state", 24),
            ("DECISION", "decision", 22),
            ("USUAL-CARE COMPARATOR", "comparator", 26),
            ("HEALTH EFFECT", "health_effect_status", 18),
            ("ECONOMIC STATUS", "economic_status", 22),
            ("WHY RESULT CHANGED", "why_changed", 34)]
    out = ["=" * 96,
           "GENOMELENS MULTIMODAL BENCHMARK — one genome, one modality at a time",
           "=" * 96,
           f"  genome (constant on every row): {len(GENOME)} findings",
           *[f"    · {g}" for g in GENOME],
           "  SYNTHETIC DATA. Every layer is applied to the PRECEDING context.",
           ""]
    for r in rows:
        out.append("-" * 96)
        out.append(f"▸ {r.layer}")
        for title, attr, w in cols:
            val = getattr(r, attr)
            if attr == "input_layers":
                val = " + ".join(val)
            for i, line in enumerate(_wrap(val, w + 30)):
                out.append(f"    {title if i == 0 else '':<22} {line}")
        for n in r.notes:
            out.append(f"    {'':<22} ({n})")
    out.append("-" * 96)
    return "\n".join(out)


# ══════════════════════════════════════════════════════════════════════════
# The layers
# ══════════════════════════════════════════════════════════════════════════

#: Every modality the benchmark ends up carrying. Named so the cumulative
#: test asserts against an intention rather than against itself.
MODALITIES_EXPECTED = ("genome", "labs", "medications", "diagnoses",
                       "family_history", "reproductive")

LAYERS: list[Layer] = [
    Layer("+ LABS (iron studies)", "labs",
          lambda c: c.with_modality(
              labs=_labs(ferritin=920.0, transferrin_sat=71.0)),
          "HFE expression resolves: unresolved -> biochemical expression"),
    Layer("+ MEDICATION (clopidogrel active)", "medications",
          lambda c: c.with_modality(medications=(
              Medication("clopidogrel", MedicationStatus.ACTIVE,
                         dose="75 mg", route="oral",
                         start_date="2026-02-14",
                         indication="post-PCI antiplatelet",
                         source="synthetic benchmark"),)),
          "CYP2C19 PGx becomes a CURRENT decision, not a future one"),
    Layer("+ DIAGNOSIS (hemochromatosis already known)", "diagnoses",
          lambda c: c.with_modality(diagnoses=(
              Diagnosis("hereditary hemochromatosis",
                        DiagnosisStatus.ACTIVE, onset_date="2024-03-01",
                        source="synthetic benchmark"),)),
          "usual-care discovery collapses: the condition is already known"),
    Layer("+ FAMILY HISTORY (father, hemochromatosis at 44)",
          "family_history",
          lambda c: c.with_modality(family_history=FamilyHistory(
              entries=(FamilyHistoryEntry(
                  HFE_CONDITION, Relation.FATHER,
                  age_at_diagnosis=44.0, source="synthetic benchmark"),),
              history_taken=Tristate.YES, source="synthetic benchmark")),
          "usual-care comparator improves, but by an UNREGISTERED amount — "
          "so the previously stated magnitude must be withdrawn"),
    Layer("+ REPRODUCTIVE (planning, partner untested)", "reproductive",
          lambda c: c.with_modality(reproductive=ReproductiveContext(
              planning=ReproductivePlanning.ACTIVELY_PLANNING,
              partner_testing=PartnerTestingStatus.NOT_TESTED,
              source="synthetic benchmark")),
          "CFTR carrier finding becomes a live partner-testing decision"),
    Layer("+ PARTNER NEGATIVE (on a named panel)", "reproductive",
          lambda c: c.with_modality(reproductive=ReproductiveContext(
              planning=ReproductivePlanning.ACTIVELY_PLANNING,
              partner_testing=PartnerTestingStatus.NEGATIVE_ON_PANEL,
              partner_panel="synthetic 23-variant CFTR panel",
              source="synthetic benchmark")),
          "residual risk falls — a modality that REDUCES value"),
]


#: The mandate's sequence puts DIAGNOSIS before FAMILY HISTORY. Once the
#: saturation rule landed that hides the family-history row entirely: an
#: ACTIVE diagnosis pins the discovery channel to its bound, and nothing
#: after it can move that channel. The row is correctly inert, and a
#: benchmark that only ran this order would report `contains a retraction:
#: False` and look like the retraction machinery had regressed.
#:
#: So the alternate sequence swaps the two. It is not a workaround — it is
#: the more common clinical order (a family history is usually known before
#: a diagnosis is made), and it demonstrates something the primary order
#: cannot: a magnitude WITHDRAWN by an unquantifiable modifier and then
#: RE-DETERMINED by a definitive fact.
ALT_LAYERS: list[Layer] = [LAYERS[0], LAYERS[1], LAYERS[3], LAYERS[2],
                           LAYERS[4], LAYERS[5]]


def build_contexts(layers: list[Layer] | None = None
                   ) -> list[tuple[str, ClinicalStateContext]]:
    """Apply every layer cumulatively, each to the one before it.

    The genome is never touched, and `assert_genome_untouched` is called on
    every step rather than once at the end, so the step that broke it would
    be named rather than merely detected.
    """
    layers = LAYERS if layers is None else layers
    out = [("BASE (genome only)", BASE)]
    ctx = BASE
    for layer in layers:
        nxt = layer.apply(ctx)
        assert_genome_untouched(ctx, nxt)
        changed = ctx.modality_diff(nxt)
        if changed != (layer.modality,):
            raise AssertionError(
                f"{layer.name}: expected only {layer.modality!r} to change, "
                f"got {changed}. A layer that moves two modalities at once "
                f"makes its row unattributable.")
        out.append((layer.name, nxt))
        ctx = nxt
    return out


def assert_genome_is_the_control(
        contexts: list[tuple[str, ClinicalStateContext]]) -> None:
    """THE ASSERTION THAT MAKES THIS A PROOF.

    Without it the table is six rows that could have come from six people.
    """
    genomes = {c.genomic_findings for _, c in contexts}
    if len(genomes) != 1:
        raise AssertionError(
            f"the genome is not constant across the benchmark: "
            f"{len(genomes)} distinct finding sets")
    ids = {c.sample_id for _, c in contexts}
    if len(ids) != 1:
        raise AssertionError(f"more than one person in the benchmark: {ids}")


# ══════════════════════════════════════════════════════════════════════════
# Resolving each row against the REAL production resolvers
# ══════════════════════════════════════════════════════════════════════════

HFE_CONDITION = "hereditary hemochromatosis"

#: A baseline usual-care counterfactual for the HFE pathway. SYNTHETIC: it
#: exists so the diagnosis and family-history modifiers have something to
#: modify, and every row built on it inherits that label.
HFE_BASELINE_DISCOVERY = DiscoveryModel(
    usual_care_discovery_time=10.0,
    usual_care_detection_probability=0.45)


def _hfe_row(ctx: ClinicalStateContext) -> dict:
    from econ.research.discovery_modifiers import (ModifierTarget, compose_discovery,
                                          context_modifiers)
    from econ.methods.expression_state import HFE_SPEC, resolve_expression
    ex = resolve_expression(HFE_SPEC, ctx)
    md = compose_discovery(HFE_BASELINE_DISCOVERY,
                           context_modifiers(ctx, HFE_CONDITION),
                           HFE_CONDITION)
    t = md.usual_care_discovery_time
    p = md.usual_care_detection_probability
    comparator = (f"usual care finds it in {t.value:.1f}y, p={p.value:.2f}"
                  if md.magnitude_established else
                  f"direction known (time "
                  f"{_dv(md.direction_for(ModifierTarget.USUAL_CARE_DISCOVERY_TIME))}, "
                  f"p(detect) "
                  f"{_dv(md.direction_for(ModifierTarget.USUAL_CARE_DETECTION_PROBABILITY))}), "
                  f"magnitude UNSUPPORTED")
    return {"state": ex.state.value, "comparator": comparator,
            "discovery_time": t.value if t.established else None,
            "magnitude_established": md.magnitude_established,
            "resolving_test": ex.resolving_test,
            "missing": md.missing_parameters}


def _dv(d) -> str:
    return d if isinstance(d, str) else d.value


def _pgx_row(ctx: ClinicalStateContext) -> dict:
    from econ.research.pgx_medication_context import resolve_medication_context
    r = resolve_medication_context(ctx)
    q = r.value.total_management_payoff
    return {"decision": r.decision.value,
            "category": r.value.category.value,
            "bookable": r.value.bookable_as_present_value,
            "payoff": q.value if q.established else None}


def _repro_row(ctx: ClinicalStateContext) -> dict:
    from econ.research.reproductive_state import (CFTR_REPRODUCTIVE_SPEC,
                                         resolve_reproductive_state)
    r = resolve_reproductive_state(CFTR_REPRODUCTIVE_SPEC, ctx)
    return {"state": r.state.value, "decision": r.decision.value,
            "standing": r.value.standing.value,
            "residual": r.residual_risk.direction.value}


def build_rows(contexts: list[tuple[str, ClinicalStateContext]]) -> list[Row]:
    """One row per layer, resolved through the production resolvers.

    Deliberately NOT one resolver per row: every row runs every resolver, so
    a layer that moves something it was not supposed to move is visible.
    """
    rows: list[Row] = []
    prev: dict[str, Any] = {}
    seen: list[str] = []

    for name, ctx in contexts:
        seen.append(name.replace("+ ", "").split(" (")[0])
        hfe, pgx, repro = _hfe_row(ctx), _pgx_row(ctx), _repro_row(ctx)
        row = Row(layer=name, input_layers=tuple(seen))

        row.clinical_state = (
            f"HFE {hfe['state']} | PGx {pgx['decision']} | "
            f"repro {repro['state']}")
        row.decision = f"PGx {pgx['category']} | repro {repro['decision']}"
        row.comparator = hfe["comparator"]
        row.health_effect_status = (
            "no ΔLY: no registered survival evidence on any pathway")
        payoff = ("null" if pgx["payoff"] is None
                  else f"${pgx['payoff']:,.0f}")
        row.economic_status = (f"PGx payoff {payoff}, "
                               f"bookable={pgx['bookable']} | "
                               f"repro {repro['standing']}")

        # ── what moved, and of what kind ────────────────────────────────
        if not prev:
            row.why = "baseline: genome only, every context modality absent"
        else:
            row.transition, row.why = _classify(prev, {
                "hfe": hfe, "pgx": pgx, "repro": repro}, ctx)
        notes = []
        if hfe["resolving_test"]:
            notes.append(f"a blood test would resolve HFE: "
                         f"{', '.join(hfe['resolving_test'])}")
        if hfe["missing"]:
            notes.append(f"{len(hfe['missing'])} unregistered parameter(s) "
                         f"block the usual-care magnitude")
        row.notes = tuple(notes)
        rows.append(row)
        prev = {"hfe": hfe, "pgx": pgx, "repro": repro}
    return rows


def _classify(before: dict, after: dict,
              ctx: ClinicalStateContext) -> tuple[TransitionResult, str]:
    """Which of the six transition kinds this row is.

    THE TRACKED QUANTITY IS THE GENOMIC LEAD TIME, not a dollar figure. That
    is deliberate and it is the product's thesis quantity: genomic discovery
    happens at t=0, so `usual_care_discovery_time` IS the head start, and it
    is the thing every modality here actually moves. Tracking the PGx payoff
    instead -- the harness's first attempt -- classified the row where
    usual-care discovery collapsed from 10 years to zero as UNCHANGED,
    because the payoff is constant by construction. The headline finding of
    the benchmark was being reported as nothing happening.

    An unstatable lead time is a RETRACTION, not a decrease: we said ten
    years, and we can no longer say anything.
    """
    b_val = before["hfe"]["discovery_time"]
    a_val = after["hfe"]["discovery_time"]
    withdrawn = b_val is not None and a_val is None

    why_bits = []
    if before["hfe"]["state"] != after["hfe"]["state"]:
        why_bits.append(f"HFE {before['hfe']['state']} → "
                        f"{after['hfe']['state']}")
    if before["pgx"]["decision"] != after["pgx"]["decision"]:
        why_bits.append(f"PGx decision {before['pgx']['decision']} → "
                        f"{after['pgx']['decision']}")
    if before["repro"]["state"] != after["repro"]["state"]:
        why_bits.append(f"reproductive {before['repro']['state']} → "
                        f"{after['repro']['state']}")
    if withdrawn:
        why_bits.append(
            f"genomic lead time was {b_val:.1f}y and is now UNSTATABLE: "
            f"{len(after['hfe']['missing'])} unregistered parameter(s)")
    elif b_val is None and a_val is not None:
        why_bits.append(
            f"genomic lead time was UNSTATABLE and is now {a_val:.1f}y — "
            f"re-determined by saturation: a definitive fact pinned the "
            f"channel to its bound, so the unresolved factor can no longer "
            f"change it")
    elif b_val != a_val and a_val is not None and b_val is not None:
        why_bits.append(f"genomic lead time {b_val:.1f}y → {a_val:.1f}y")
    if before["repro"]["residual"] != after["repro"]["residual"]:
        why_bits.append(f"residual risk → {after['repro']['residual']}")

    state_moved = (before["hfe"]["state"] != after["hfe"]["state"]
                   or before["repro"]["state"] != after["repro"]["state"]
                   or before["pgx"]["decision"] != after["pgx"]["decision"])
    reason = "; ".join(why_bits) or "no resolver output changed"
    return classify_value_transition(
        state_before=before["hfe"]["state"], state_after=after["hfe"]["state"],
        value_before=b_val, value_after=None if withdrawn else a_val,
        value_withdrawn=withdrawn,
        state_was_unresolved=state_moved,
        triggering_modalities=(), reason=reason), reason


def run_sequence(layers: list[Layer] | None = None) -> list[Row]:
    contexts = build_contexts(layers)
    assert_genome_is_the_control(contexts)
    return build_rows(contexts)


def _audit(rows: list[Row]) -> dict:
    return monotonicity_audit([r.transition for r in rows
                               if r.transition is not None])


def _print_audit(label: str, audit: dict) -> None:
    print(f"\n{label}")
    print(f"  increases {audit['n_increases']}   "
          f"decreases {audit['n_decreases']}   "
          f"neutral {audit['n_neutral']}")
    print(f"  contains a reduction  : {audit['contains_reduction']}")
    print(f"  contains a retraction : {audit['contains_retraction']}")
    print(f"  state-change-only rows: "
          f"{audit['contains_state_change_without_value_change']}")
    for line in _wrap(audit["verdict"], 86):
        print(f"  {line}")


def main(argv: list[str]) -> int:
    primary = run_sequence()
    alt = run_sequence(ALT_LAYERS)
    if "--json" in argv:
        print(json.dumps({
            "genome": list(GENOME),
            "primary_order": {"rows": [r.as_dict() for r in primary],
                              "monotonicity_audit": _audit(primary)},
            "family_history_first": {"rows": [r.as_dict() for r in alt],
                                     "monotonicity_audit": _audit(alt)},
        }, indent=2))
        return 0
    print(render_table(primary))
    _print_audit("MONOTONICITY AUDIT — mandate order "
                 "(diagnosis before family history)", _audit(primary))
    print("\n" + "=" * 96)
    print("ALTERNATE ORDER — family history BEFORE diagnosis")
    print("  The mandate order pins the discovery channel at the diagnosis")
    print("  row, so every later modifier is correctly inert. Swapping the")
    print("  two exposes the withdrawal, and then its re-determination.")
    print("=" * 96)
    print(render_table(alt))
    _print_audit("MONOTONICITY AUDIT — family-history-first order",
                 _audit(alt))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
