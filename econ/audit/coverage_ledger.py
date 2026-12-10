# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What "economic coverage" actually means, stage by stage.

WHY THIS EXISTS. Run 03 reported 34 economics records against 358 routed
findings, and that 9.5% was read as economic coverage. It is not. It is a
ROUTING number: how many findings reached the economics module at all. Of
those 34, only 8 carried a QALY estimate, 8 leaned on a registry default for
intervention cost, 6 were priced off a generic PGx fallback, and none carried
a usual-care counterfactual.

A single percentage cannot distinguish "we modeled this" from "a default
price was applied to it". This ledger refuses to collapse them.

The honest expectation is that coverage measured properly goes DOWN. That is
the point: a smaller defensible number is worth more than a larger one nobody
can substantiate.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.coverage_ledger` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.coverage_ledger"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "coverage_ledger", _sys.modules[__name__])

from dataclasses import dataclass, field

#: Ordered stages. Each is strictly narrower than the one above it, so the
#: counts form a funnel and any inversion is a bug.
STAGES = (
    ("findings_considered", "genomic findings produced by the pipeline"),
    ("routed_to_economics", "reached the economics module at all"),
    ("pathways_identified", "mapped to a named economic pathway"),
    ("with_clinical_state", "carry a canonical clinical state"),
    ("with_explicit_decision", "name a decision that could change"),
    ("with_comparator", "carry a usual-care discovery counterfactual"),
    ("with_qaly", "carry an established ΔQALY"),
    ("with_life_years", "carry an established ΔLY"),
    ("with_cost_model", "carry an established cost effect"),
    ("with_attribution", "separate management from genomic-incremental value"),
    ("with_complete_provenance", "every priced parameter has a tier"),
    ("fully_valued", "all of the above — a defensible genomic NMB"),
)

#: Terminal states for anything that does not reach `fully_valued`.
TERMINALS = ("unresolved", "unsupported", "refused")


@dataclass
class EconomicCoverageLedger:
    """Funnel counts plus terminal dispositions."""

    counts: dict[str, int] = field(default_factory=dict)
    terminals: dict[str, int] = field(default_factory=dict)
    notes: dict[str, str] = field(default_factory=dict)

    def set(self, stage: str, n: int, note: str = "") -> None:
        valid = {s for s, _ in STAGES}
        if stage not in valid:
            raise KeyError(f"unknown stage {stage!r}")
        self.counts[stage] = int(n)
        if note:
            self.notes[stage] = note

    def set_terminal(self, kind: str, n: int) -> None:
        if kind not in TERMINALS:
            raise KeyError(f"unknown terminal {kind!r}")
        self.terminals[kind] = int(n)

    # ── invariants ──────────────────────────────────────────────────────
    def violations(self) -> list[str]:
        out = []
        prev_name, prev = None, None
        for name, _desc in STAGES:
            if name not in self.counts:
                continue
            n = self.counts[name]
            if prev is not None and n > prev:
                out.append(
                    f"{name}={n} exceeds {prev_name}={prev}; each stage must "
                    f"be a subset of the one before it")
            prev_name, prev = name, n
        return out

    @property
    def routing_rate(self) -> float | None:
        """routed_to_economics / findings_considered; None when either is
        unset, because a stage nobody measured is not a zero."""
        c, r = self.counts.get("findings_considered"), \
            self.counts.get("routed_to_economics")
        return (r / c) if c and r is not None else None

    @property
    def true_coverage(self) -> float | None:
        """fully_valued / findings_considered. The only honest headline.
        None when either is unset, as for the routing rate."""
        c, f = self.counts.get("findings_considered"), \
            self.counts.get("fully_valued")
        return (f / c) if c and f is not None else None

    def describe(self) -> dict:
        return {
            "stages": [{"stage": s, "description": d,
                        "count": self.counts.get(s),
                        "note": self.notes.get(s, "")}
                       for s, d in STAGES],
            "terminals": dict(self.terminals),
            "routing_rate": self.routing_rate,
            "true_coverage": self.true_coverage,
            "violations": self.violations(),
            "caveat": ("`routed_to_economics / findings_considered` is a "
                       "ROUTING rate, not economic coverage. Quoting it as "
                       "coverage overstates what the engine can defend."),
        }

    def render(self) -> str:
        lines = ["ECONOMIC COVERAGE FUNNEL", "=" * 64]
        for s, d in STAGES:
            n = self.counts.get(s)
            shown = "—" if n is None else f"{n:>5}"
            lines.append(f"  {shown}  {s:<26} {d}")
            if self.notes.get(s):
                lines.append(f"         └─ {self.notes[s]}")
        if self.terminals:
            lines.append("-" * 64)
            for k in TERMINALS:
                if k in self.terminals:
                    lines.append(f"  {self.terminals[k]:>5}  {k}")
        lines.append("-" * 64)
        rr, tc = self.routing_rate, self.true_coverage
        lines.append(f"  routing rate   "
                     f"{'—' if rr is None else f'{100*rr:.1f}%'}"
                     f"   (reached economics — NOT coverage)")
        lines.append(f"  TRUE COVERAGE  "
                     f"{'—' if tc is None else f'{100*tc:.1f}%'}"
                     f"   (fully valued and defensible)")
        for v in self.violations():
            lines.append(f"  VIOLATION: {v}")
        return "\n".join(lines)


def run03_measured() -> EconomicCoverageLedger:
    """Run 03 scored against the stricter definition.

    Every number is measured from that run's economics payload except where
    marked; the zeros are real, and they are the finding.
    """
    L = EconomicCoverageLedger()
    L.set("findings_considered", 358)
    L.set("routed_to_economics", 34,
          "the number previously quoted as '9.5% coverage'")
    L.set("pathways_identified", 34)
    L.set("with_clinical_state", 0,
          "carrier records carry clinical_state upstream, but economics "
          "consumes genotype, not state")
    L.set("with_explicit_decision", 0,
          "no DecisionOpportunity object exists on the live path")
    L.set("with_comparator", 0,
          "no usual-care discovery counterfactual anywhere on the live path")
    L.set("with_qaly", 8)
    L.set("with_life_years", 0,
          "ΔLY exists at RUN level (markov cross-check, 0.3218) but no "
          "finding carries one")
    L.set("with_cost_model", 8)
    L.set("with_attribution", 0,
          "attribution kernel exists in econ/ but is not on the live path")
    L.set("with_complete_provenance", 0,
          "measured before this tranche's provenance work")
    L.set("fully_valued", 0)
    L.set_terminal("unresolved", 26)
    L.set_terminal("unsupported", 8)
    return L


if __name__ == "__main__":  # pragma: no cover
    print(run03_measured().render())
