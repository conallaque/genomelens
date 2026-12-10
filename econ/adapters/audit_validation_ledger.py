# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The validation ledger and the validation matrix, for the main report's model-audit appendix.

Layer: L2 economics. Phase 9 family B0. Two audits that describe GenomeLens's models, not the person:
`econ/audit/validation_ledger.py` (is each pathway row's disposition checked against a primary source, or merely assigned?) and
`econ/audit/validation_matrix.py` (the master table, one row per finding). Every count printed is computed here from the modules'
own tables, never copied from their docstrings (which still say 36 rows; the tables hold 38).

NO DOLLAR FIGURE. The matrix's incremental cost and net monetary benefit are each source model's own figures in that source's
price year, never restated to the engine's price year, so they are not shown (decision D-038: every dollar in 2026 dollars, or
none and the reason). The appendix states that, and points to the matrix's own record.
"""
from __future__ import annotations

from collections import Counter
from typing import Any

from econ.adapters.facts import RunFacts
from econ.adapters.rows import (
    AUDIT_COUNT,
    Adapter,
    Applicability,
    AuditEntry,
    AuditFigure,
    AuditTable,
    Budget,
    price_year,
)

LEDGER_MODULES = ("econ.audit.validation_ledger",)
MATRIX_MODULES = ("econ.audit.validation_matrix",)
#: statuses the matrix forbids in its final table ("PARTIAL, UNKNOWN or TODO surviving into the final table")
_NOT_TERMINAL = ("PARTIAL", "UNKNOWN", "TODO")


def _models(_facts: RunFacts) -> Applicability:
    return Applicability(True)


def _ledger(_facts: RunFacts, _budget: Budget) -> list[AuditEntry]:
    from econ.audit import validation_ledger as vl
    a = vl.audit()
    certs = vl.CERTIFICATES
    rows = tuple((c.group, str(c.rows), c.disposition.replace("_", " ").lower(),
                  "yes" if c.certification.is_trustworthy else "assigned only", c.terminal_because,
                  c.what_would_change_it or "nothing named: terminal as it stands") for c in certs)
    figures = (AuditFigure(AUDIT_COUNT, "rows source-checked", a["certified"]),
               AuditFigure(AUDIT_COUNT, "rows in the ledger", a["total_rows"]),
               AuditFigure(AUDIT_COUNT, "rows with a disposition assigned but not checked", a["assigned_only"]),
               AuditFigure(AUDIT_COUNT, "groups", a["groups"]),
               AuditFigure(AUDIT_COUNT, "rows whose state could change (what would change it is named)",
                           a["rows_whose_state_could_change"]),
               AuditFigure(AUDIT_COUNT, "rows terminal regardless", a["rows_terminal_regardless"]))
    summary = (f"{a['certified']} of {a['total_rows']} pathway rows, in {a['groups']} groups, carry a disposition checked against "
               "a primary source and a named terminal state; source-checked does not mean monetized: a row source-checked as refused is "
               "as checked as one source-checked as valued. The checks were made by this program's authors against the sources, not by an outside "
               "reviewer.")
    return [AuditEntry(
        adapter="audit.validation_ledger", source_module=LEDGER_MODULES[0], title="Validation ledger: checked, or merely assigned?",
        summary=summary, figures=figures,
        table=AuditTable(columns=("Group", "Rows", "Disposition", "Checked against a source", "Why it is terminal",
                                  "What would change it"), rows=rows, caption="One row per group of pathway rows."),
        modules=LEDGER_MODULES, modules_used=LEDGER_MODULES)]


def _matrix_rows(rows: list[dict[str, Any]]) -> tuple[tuple[str, ...], ...]:
    return tuple((str(r["finding_id"]), str(r["finding"]), str(r["gene"]), str(r["finding_type"]),
                  str(r["model_type"]).replace("_", " ").lower(), str(r["final_validation_status"]).replace("_", " ").lower(),
                  str(r["external_validation"]).replace("_", " ").lower(),
                  str(r["parameter_validation"]).replace("_", " ").lower(), str(r["dedup_validation"])) for r in rows)


def _matrix(_facts: RunFacts, _budget: Budget) -> list[AuditEntry]:
    from econ.audit import validation_matrix as vm
    rows = vm.rows()
    status = Counter(str(r["final_validation_status"]) for r in rows)
    open_rows = [r for r in rows if any(t in str(r["final_validation_status"]) for t in _NOT_TERMINAL)]
    figures = (AuditFigure(AUDIT_COUNT, "rows (one per finding)", len(rows)),
               AuditFigure(AUDIT_COUNT, "findings, each expanded to its rows", len(vm.GROUPS)),
               AuditFigure(AUDIT_COUNT, "rows not yet terminal (partial, unknown or to do)", len(open_rows)),
               *(AuditFigure(AUDIT_COUNT, f"rows {k.replace('_', ' ').lower()}", n) for k, n in sorted(status.items())))
    summary = (f"{len(rows)} rows, one per finding, each with its own sources and terminal status; {len(open_rows)} "
               "are not yet terminal. A terminal status is not a favorable one: a validated refusal is a finished result. The "
               "matrix's incremental cost and net benefit columns are each source model's own figures in that source's price "
               f"year, not restated to {price_year()} dollars, so they are not shown (decision D-038).")
    return [AuditEntry(
        adapter="audit.validation_matrix", source_module=MATRIX_MODULES[0], title="Validation matrix: one row per finding",
        summary=summary, figures=figures,
        table=AuditTable(columns=("Row", "Finding", "Gene", "Type", "Model", "Final status", "External validation",
                                  "Parameters", "Duplicate check"), rows=_matrix_rows(rows),
                         caption="Each row's sources and limitations are in the matrix's own record."),
        modules=MATRIX_MODULES, modules_used=MATRIX_MODULES)]


ADAPTERS = (
    Adapter(key="audit.validation_ledger", tier="audit", title="Validation ledger", modules=LEDGER_MODULES, applies=_models,
            compute=_ledger),
    Adapter(key="audit.validation_matrix", tier="audit", title="Validation matrix", modules=MATRIX_MODULES, applies=_models,
            compute=_matrix),
)
