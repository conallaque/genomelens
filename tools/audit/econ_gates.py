# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§88–§96: the final economic gates, measured rather than asserted.

Each count is computed from the §62 reference scenario -- its canonical set,
its payload and its three rendered artifacts -- and, for the headline gates,
also from a constructed qualified fixture: the scenario has no qualified
quantity, so its headline gates are zero by construction and prove little
on their own.

    python3 -m tools.econ_gates
"""
from __future__ import annotations
# Restructure Phase 6: `tools.econ_gates` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.econ_gates"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "econ_gates", _sys.modules[__name__])

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))


def _qualified_fixture():
    """Two qualified individual-arm results, one assumption-tier one, a
    qualified value on each of three other arms, and a qualified benefit
    component on the first result's pathway.

    The component is the PGx shape: one pathway carrying a net figure and a
    cost offset that the net figure already contains, in two constructs. It
    is not headline-admissible, so the headline stays 800; what it tests is
    that it is never marked as credited beside its parent."""
    from econ.qualification.double_counting import (AggregationRole, EconomicConstruct,
                                      EconomicIdentity, IdentitySource)
    from econ.qualification.economic_result import DimensionStatus, EconomicResultGateway as G
    from econ.qualification.perspective import Perspective
    from econ.qualification.qualified_surface import QualifiedEconomics, Surface

    def r(bid, v, tier="published", arm="individual_health",
          beneficiary="individual", quantity="NMB",
          construct=EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED):
        return G.build(
            quantity, v, "USD",
            dimensions=[DimensionStatus(d, True, tier, "fixture")
                        for d in G.required_dimensions(quantity)],
            benefit_id=bid, arm=arm, beneficiary=beneficiary,
            economic_identity=EconomicIdentity(
                economic_pathway_id=bid, intervention_id=f"i::{bid}",
                clinical_outcome_id=f"o::{bid}",
                economic_construct=construct,
                aggregation_role=AggregationRole.PRIMARY,
                perspective=Perspective.HEALTHCARE_SECTOR),
            identity_source=IdentitySource.AUTHORITATIVE_REGISTRY)
    return QualifiedEconomics((
        r("benefit:g:a", 500.0), r("benefit:g:b", 300.0),
        r("benefit:g:c", 9999.0, tier="assumption"),
        r("benefit:g:child", 9000.0, arm="reproductive",
          beneficiary="prospective_child"),
        r("benefit:g:payer", 7000.0, arm="replacement_testing",
          beneficiary="payer"),
        r("benefit:g:voi", 12000.0, quantity="VOI"),
        r("benefit:g:a", 450.0, quantity="EXPECTED_COST_OFFSET",
          construct=EconomicConstruct.COST_OFFSET_ONLY)),
        (Surface.PGX_FINDINGS,), ())


def _component_parent_double_count(rows) -> int:
    """Components marked as credited, or as headline candidates.

    A component is what the quantity contract calls one: a cost or benefit
    term a net benefit already contains (a cost offset, a QALY value, an
    intervention cost, an incremental cost). Only a net benefit can be
    credited, so a component flagged additive or headline-eligible is
    counted beside -- or instead of -- the parent it is already inside.
    """
    from econ.qualification.quantity_contract import AdditivityClass, contract_for
    parts = (AdditivityClass.BENEFIT_COMPONENT,
             AdditivityClass.COST_COMPONENT)
    return sum(1 for x in rows
               if (x["additive"] or x["headline_eligible"])
               and getattr(contract_for(x["quantity"]), "additivity",
                           None) in parts)


def _headline_gates(q) -> dict:
    d = q.as_dict()
    rec = d["reconciliation"]
    bookable = [x for x in d["results"] if x["bookable"]]
    return {
        "HEADLINE_WITHOUT_RECONCILED_PATHWAY":
            rec["n_without_reconciled_pathway"],
        "BOOKED_QUANTITY_WITHOUT_BENEFIT_ID": sum(
            1 for x in bookable if not x["benefit_id"]),
        "BOOKED_QUANTITY_WITHOUT_COMPARATOR": rec["n_without_comparator"],
        "HEADLINE_RECONCILIATION_RESIDUAL": rec["residual"],
        "CROSS_BENEFICIARY_DOUBLE_COUNT": rec["n_cross_beneficiary"],
        "INFORMATION_VALUE_BOOKED_AS_ACTION_VALUE": sum(
            1 for c in rec["contributions"] if c["quantity"] == "VOI"),
        "COMPONENT_PARENT_DOUBLE_COUNT":
            _component_parent_double_count(d["results"]),
        "HEADLINE_VALUE": rec["headline_value"],
    }


#: States in which an anchored zero is a VALUED zero: a measured null
#: (TRUE_ZERO) or a reconciliation that nets to zero. An anchor in any other
#: state that prints $0 is still counted.
_VALUED_ZERO_STATES = ("TRUE_ZERO", "QUALIFIED")
#: the kinds of zero an unvalued row may print as "$0" (see `_valued_zeros_out`)
_EXEMPT_ZERO_KINDS = ("measured_null", "no_change_in_care")


def _valued_zeros_out(html: str) -> str:
    """The page without the zeros that are VALUED (2026-09-27).

    UNVALUED_RENDERED_AS_ZERO counts a "$0" nobody computed. A measured null
    is computed -- a trial found no effect, and the canonical set carries it
    as TRUE_ZERO -- and the audit requires every valued canonical result to be
    anchored as a figure, so it prints as an anchored $0. Counting that would
    make the gate forbid showing a measured result. Only anchors whose own
    state is valued are removed; an unanchored $0, or one anchored to an
    unvalued state, still counts."""
    import re as _re
    pat = _re.compile(r'<(span|tspan)\b[^>]*data-econ-state="('
                      + "|".join(_VALUED_ZERO_STATES)
                      + r')"[^>]*>\s*\$0\s*</\1>')
    # A ROW THE LEDGER LEAVES UNVALUED MAY PRINT "$0" ONLY WITH ITS KIND (project, 2026-12-02: "true zeros print $0 with their kind"): the
    # evidence measured a null, or a guideline's care does not change. Those two kinds, marked at the figure, are exempt; every other "$0"
    # on an unvalued row still counts.
    kinds = _re.compile(r'<span\b[^>]*data-econ-zero-kind="(?:' + "|".join(_EXEMPT_ZERO_KINDS) + r')"[^>]*>\s*\$0\s*</span>')
    return kinds.sub(" ", pat.sub(" ", html))


def measure() -> dict:
    from report.validate import errors_in, validate_payload
    from tools.audit.econ_parity import audit, figures
    from tools.demo.econ_reference_scenario import artifacts, build
    b = build()
    arts = artifacts(b)
    par = audit(b, arts)
    errs = errors_in(validate_payload(b["payload"]))
    q = b["qualified"].as_dict()
    zeros = sum(1 for h in arts.values() for f in figures(_valued_zeros_out(h))
                if f["value"] == 0)
    return {
        "scenario": {
            # P6: every gate of the entity-level audit, not only the count of
            # unanchored figures. A figure anchored to the wrong entity, with
            # the wrong sign or beside the wrong badge fails here too.
            "ECONOMIC_SINGLE_SOURCE_OF_TRUTH": (
                "PASS" if not par["unmatched"]
                and not par["unrendered_results"]
                and not par["unrendered_ratios"]
                and set(par["gates"].values()) == {"PASS"} else "FAIL"),
            **par["gates"],
            "UNMATCHED_RENDERED_FIGURES": len(par["unmatched"]),
            "CANONICAL_RESULTS_NOT_RENDERED": len(par["unrendered_results"]),
            "RATIOS_NOT_RENDERED": len(par["unrendered_ratios"]),
            "UNVALUED_RENDERED_AS_ZERO": zeros,
            "MONETIZED_WITHOUT_CANONICAL_VALUE": sum(
                1 for e in errs
                if e["check"] == "Monetized flag without a value"),
            "VISIBLE_NON_HEADLINE_RESULTS": sum(
                1 for x in q["results"] if not x["headline_eligible"]),
            "VALIDATOR_ERRORS": len(errs),
            **_headline_gates(b["qualified"]),
        },
        "qualified_fixture": _headline_gates(_qualified_fixture()),
    }


def main() -> int:
    m = measure()
    for part, gates in m.items():
        print(f"[{part}]")
        for k, v in gates.items():
            print(f"  {k} = {v}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
