#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Phase 62 - the 36-pathway canonical credit ledger audit.

Every canonical pathway appears, whether or not it produces a number.
`pathway classified` and `numeric credit identity complete` are
different statements, and a row that is terminally adjudicated as a
refusal is complete WITHOUT a causal pair -- §7.6 forbids inventing one.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.d15_ledger_audit` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.d15_ledger_audit"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "d15_ledger_audit", _sys.modules[__name__])

import json
import sys

from econ.qualification.double_counting import AggregationRole
from econ.pathways.open_pathway_adjudication import ADJUDICATIONS
from econ.pathways.pgx.pgx_pathways import DECISION_IDENTITY, canonical_decision, is_lumped
from econ.audit.portfolio_closure import closure_rows, status


#: The portfolio registry and the PGx registry spell a decision differently
#: (`pathway:pgx:tricyclic_dosing` in the validation matrix, `benefit:pgx:tricyclic_dosing`
#: in the PGx registry). A guard keyed on one spelling is invisible to rows carrying the
#: other, so the one spelling map is `pgx_pathways.DECISION_ALIASES`: this audit kept its own
#: copy, which mapped the tricyclic decision onto the lumped id that lane B, B17, retired.
def canonical_decision_id(pathway: str) -> str:
    return canonical_decision(pathway)


def _identity_for(pathway: str):
    pair = DECISION_IDENTITY.get(canonical_decision_id(pathway))
    if pair:
        return pair[0], pair[1], "AUTHORITATIVE_REGISTRY"
    return "", "", "NOT_AUTHORED"


def rows() -> list[dict]:
    out = []
    for r in closure_rows():
        pid = r.economic_pathway_id
        adj = ADJUDICATIONS.get(pid)
        interv, outcome, src = _identity_for(pid)
        role = (adj.aggregation_role if adj
                else AggregationRole.NON_AGGREGATABLE)
        out.append({
            "pathway": pid or r.finding_id,
            "terminal_class": r.terminal_class.value,
            "numeric": bool(getattr(r, "numeric", False)),
            "intervention_id": interv or "(none: refusal or unmigrated)",
            "clinical_outcome_id": outcome or "(none: refusal or unmigrated)",
            "identity_source": src,
            "aggregation_role": role.value,
            "enters_subtotal": role.enters_subtotal,
            "lumped": is_lumped(pid),
            "adjudicated": adj is not None,
        })
    return out


def main() -> int:
    rs = rows()
    s = status()
    summary = {
        "pathways": len(rs),
        "terminal": s.terminal,
        "unresolved": s.unresolved,
        # DISTINCT PATHWAYS, NOT ROWS. `closure_rows()` has several
        # rows per economic pathway -- clopidogrel appears five times --
        # so counting rows inflated identity coverage about 2.4x and
        # double-counted the most-duplicated pathway five times. The
        # metric certifying identity coverage was itself miscounted.
        "distinct_pathways": len({x["pathway"] for x in rs}),
        "with_authored_causal_identity": len(
            {x["pathway"] for x in rs
             if x["identity_source"] == "AUTHORITATIVE_REGISTRY"}),
        "entering_a_subtotal": len(
            {x["pathway"] for x in rs if x["enters_subtotal"]}),
        "lumped_decisions": len({x["pathway"] for x in rs if x["lumped"]}),
        "rows": len(rs),
        "economic_aggregation_ready": s.economic_aggregation_ready,
        "release_ready": s.release_ready,
        "architectural_blockers": list(s.architectural_blockers),
    }
    print(json.dumps({"summary": summary, "rows": rs}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
