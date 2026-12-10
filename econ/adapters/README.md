# `econ/adapters/`: research models and model audits in the reports (Phase 9)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Every econ module that never ran in a report reaches one through an adapter here. Stage 21
(`pipeline/stages/research_economics.py`) builds one `RunFacts` for the run and calls `registry.run_all`; its result
(`econ/contracts.py::ResearchEconomicsResult`) is rendered as

- the **Research models (not clinically supported)** section of `economic_analysis.html` (and so `economics.html`),
  a counts line on page 5 of the six-page report, and two sheets of the public demonstration report;
- the main report's **Other modeled values** block (rows with `main_report=True` only);
- the main report's **Appendix: model audit** (every `AuditEntry`).

Partner records travel apart (`partner.py`, `registry.run_partner`) and are written as their own files by stage 26.

| File | What it holds |
|---|---|
| `facts.py` | `RunFacts` (deep-copied plain values), `facts_from_run`, `clinical_state_context`, `callable_genes` |
| `rows.py` | `ResearchRow`, `AuditEntry`, `AuditFigure`, `AuditTable`, `Detail`, `Applicability`, `PartnerArtifacts`, `Adapter`, `Budget`, `stub`, and the display helpers (`usd_text`, `exact_usd_text`, `grade`, `headline_refusal`, `restate_usd`, `safe_reason`) |
| `registry.py` | `ADAPTER_FILES`, the isolated runner `run_all`, `run_partner`, `counts` |
| `research_*.py`, `audit_*.py`, `partner.py` | one file per family; each batch owns exactly one or more of them |

## Adding an adapter (a batch agent's whole job)

1. Open **your** family file (already imported by `registry.py`; never edit `registry.py`). Replace the `stub(...)`
   with real `Adapter`s and keep `MODULES` listing every econ module your adapters call, libraries included.
2. Write `applies(facts) -> Applicability` (a reason when it does not apply; `scope="model"` when it cannot apply to any
   genome today) and `compute(facts, budget) -> list[ResearchRow]` (or `list[AuditEntry]` for `tier="audit"`).
3. Import your target modules **inside** `compute` (or `applies`), never at the top of the file.
4. Pass every draw count through `budget.draws(n)`, use a fixed seed, mark a slow model `heavy=True`, never call the
   network or a subprocess, and never write to `facts` (they are copies, but treat them as read-only).
5. Build rows that keep the rules in `rows.py` (a row that breaks one is shown as "not computed" with the rule):
   a value carries its own `caveat` and a `model_grade` (`grade(key)`); a dollar quantity has `price_year=price_year()`
   (restate with `restate_usd`, or show no dollar and say why); a `PERSON` dollar row carries `payer_cost` and
   `nmb_full_cost`; `display` holds the exact text shown and `figures` every number it prints; `main_report=True` only for
   an economic value of this person (never `POPULATION`, never a probability or a state, never `alternative_to`).
6. A model that re-prices a decision production already prices sets `alternative_to=<decision key>` (economics report
   only); a model that adds to a production row sets `decision_key` and leaves `value=None`.
7. Add `tests/unit/test_adapters_<family>.py`: applies true and false, every not-applicable branch, the row rules,
   isolation (monkeypatch a target to raise and expect a not-computed row and a log line) and determinism.

### Worked example

```python
# econ/adapters/research_iron_cvd.py (batch B2)
from econ.adapters.rows import (CONDITIONAL, NMB, NOT_COMPUTED, PAYER, Adapter, Applicability, ResearchRow, grade,
                                no_value_row, price_year, usd_text)

MODULES = ("econ.research.psa", "econ.lifecourse.status")


def _applies(facts):
    hits = [h for h in facts.tier1_hits if h.get("rsid") == "rs1800562" and h.get("my_genotype") == "AA"]
    return Applicability(True) if hits else Applicability(False, "not an HFE C282Y homozygote")


def _compute(facts, budget):
    from econ.research import psa
    out = psa.hfe_psa(n=budget.draws(10_000))               # a PsaResult, seeded inside the module
    if out.p2_5 is None:                                     # no interval: say why, show no figure
        return [no_value_row(adapter="iron_cvd.hfe_psa", source_module="econ.research.psa", model_key="research:hfe_psa",
                             label="HFE PSA", status=NOT_COMPUTED, reason=out.note or "the PSA did not run",
                             modules=MODULES, modules_used=MODULES)]
    # check the module's price year first: restate with restate_usd(x, year) when it is not price_year()
    lo, hi = out.p2_5, out.p97_5
    (lo_t, lo_f), (hi_t, hi_f) = usd_text(lo, low=lo, high=hi), usd_text(hi, low=lo, high=hi)
    g = grade("research:hfe_psa")
    return [ResearchRow(
        adapter="iron_cvd.hfe_psa", source_module="econ.research.psa", model_key="research:hfe_psa",
        decision_key="carrier_hh_male", label="HFE C282Y homozygote: NMB interval over published intervals",
        genes=("HFE",), quantity=NMB, status=CONDITIONAL, low=lo, high=hi, interval_kind="2.5th-97.5th percentile",
        price_year=price_year(), perspective=PAYER, caveat="The interval leaves out the penetrance, the dominant uncertainty.",
        model_grade=g["line"], model_grade_level=g["level"], main_report=True, modules=MODULES, modules_used=MODULES,
        display=(("interval", f"{lo_t} to {hi_t}"),), figures=(lo_f, hi_f))]


ADAPTERS = (Adapter(key="iron_cvd.hfe_psa", tier="research", title="HFE PSA over published intervals",
                    modules=MODULES, applies=_applies, compute=_compute),)
```

The registry runs it in its own handler: an exception becomes "not computed: <type and message>" plus a run-log warning,
`applies` False becomes a "not applicable" row with your reason, and the rest of the run is untouched.

## What never happens

Research rows never enter `qualified_economics`, the modeled total's sums, `projected_values`, the additivity guard or
any AI prompt; they never carry a headline (`econ.lifetime.outputs.headline_only` over their typed results must be
empty); a row whose `decision_key` is a production row never repeats that row's dollar value. `report/validate_research.py`
blocks the PDF if any of this is broken in the payload.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
