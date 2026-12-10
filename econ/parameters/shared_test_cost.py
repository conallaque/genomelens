# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genome acquisition is a SHARED cost. Charge it once, not per finding.

THE DEFECT THIS EXISTS TO PREVENT. Every pharmacogenomic pathway in
`PGX_ECONOMICS` carries its own `cost` -- 300 for CYP2C9, 250 for
CYP2C19, 150 for SLCO1B1, and so on. Summed across the ten registered
genes that is 2100 dollars of testing charged to one person, for
information that arrived in a single sequencing run costing a few
hundred. Each pathway's arithmetic is locally correct and the portfolio
total is wrong, which is why nothing caught it: no single model
overcharges, they overcharge collectively.

THE FIX IS TO NAME THE SITUATION, because the right answer genuinely
differs between three of them:

  GENOME_ALREADY_AVAILABLE      The sequence exists. Acting on it costs
                                interpretation and a consult, not a new
                                assay. Acquisition is sunk and belongs at
                                the portfolio level if it is charged at
                                all.
  GENETIC_TEST_REQUIRED_NOW     No sequence exists. Something must be
                                bought, and its cost is real -- but it is
                                bought ONCE and serves every pathway it
                                covers.
  CONFIRMATORY_TEST_REQUIRED    A sequence exists but this specific
                                result needs orthogonal confirmation --
                                a clinical-grade HLA type, a repeat
                                sizing. THIS one is genuinely
                                per-pathway, because the confirmation is
                                specific to the finding.

So only the third may legitimately charge per finding, and it is the
rarest. Defaulting to per-finding charging inverts that.

WHAT THIS MODULE DELIBERATELY DOES NOT DO. It does not decide whether
sequencing was worth buying. That is a portfolio question -- the value of
the whole genome against its one-time price -- and answering it inside a
single drug model is how the cost got duplicated in the first place.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.shared_test_cost` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.shared_test_cost"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "shared_test_cost", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum

from econ.parameters import params as _params


class AcquisitionContext(str, Enum):  # noqa: N801
    """Why a test cost would be charged at all."""

    GENOME_ALREADY_AVAILABLE = "GENOME_ALREADY_AVAILABLE"
    GENETIC_TEST_REQUIRED_NOW = "GENETIC_TEST_REQUIRED_NOW"
    CONFIRMATORY_TEST_REQUIRED = "CONFIRMATORY_TEST_REQUIRED"

    @property
    def is_shared_across_pathways(self) -> bool:
        """True when one purchase serves every pathway it covers."""
        return self is not AcquisitionContext.CONFIRMATORY_TEST_REQUIRED


#: One WGS run replaces the a-la-carte panel stack: the registry's genome price (`cost_wgs`), a PRICE, not a value. It was a
#: $300 literal, the promotional price the registry rejects (HEOR-RWE review 2026-11-18, L2-05). The base value, for
#: importers; `allocate` reads the registry at call time.
CONSOLIDATED_GENOME_PRICE = float(_params.value("cost_wgs"))

#: Marginal cost of ACTING on a genome that already exists: pulling the
#: relevant result and discussing it. Not a new assay.
INTERPRETATION_AND_CONSULT = 200.0


@dataclass(frozen=True)
class Allocation:
    """How a shared acquisition cost is split across pathways."""

    context: AcquisitionContext
    pathway_ids: tuple[str, ...]
    portfolio_cost: float
    per_pathway_cost: dict[str, float]
    naive_per_pathway_total: float

    @property
    def defensible_total(self) -> float:
        return self.portfolio_cost + sum(self.per_pathway_cost.values())

    @property
    def double_counted(self) -> float:
        """How much a per-finding charge would overstate the portfolio."""
        return max(0.0, self.naive_per_pathway_total - self.defensible_total)

    @property
    def is_double_counted(self) -> bool:
        return self.double_counted > 0.0


def allocate(pathway_costs: dict[str, float],
             context: AcquisitionContext) -> Allocation:
    """Split acquisition cost correctly for the situation.

    `pathway_costs` is what each pathway WOULD charge on its own. The
    naive total is retained so the size of the avoided error is
    reportable rather than silently corrected -- a fix nobody can see is
    a fix nobody can audit.
    """
    ids = tuple(sorted(pathway_costs))
    naive = float(sum(pathway_costs.values()))

    if context is AcquisitionContext.CONFIRMATORY_TEST_REQUIRED:
        # Genuinely per-pathway: the confirmation is finding-specific.
        return Allocation(context, ids, 0.0, dict(pathway_costs), naive)

    if context is AcquisitionContext.GENOME_ALREADY_AVAILABLE:
        # The assay is sunk. What remains is reading and explaining it,
        # once, however many pathways it happens to inform.
        portfolio = INTERPRETATION_AND_CONSULT
    else:
        portfolio = float(_params.value("cost_wgs"))

    return Allocation(context, ids, portfolio, {p: 0.0 for p in ids}, naive)


def audit_pgx_table() -> Allocation:
    """Run the allocator over the live PGx table, genome already held."""
    from econ.totals.health_economics import PGX_ECONOMICS
    costs = {g: float(s.get("cost", 0.0)) for g, s in PGX_ECONOMICS.items()}
    return allocate(costs, AcquisitionContext.GENOME_ALREADY_AVAILABLE)


#: Pathways whose result cannot be acted on without an orthogonal test, so
#: their acquisition cost IS genuinely per-pathway. Kept here rather than in
#: the economics table because this is the module that owns the distinction,
#: and because a per-finding charge must be justified by evidence that the
#: test is independently purchased -- which for these is stated in the
#: clinical text the report already renders.
CONFIRMATORY_REQUIRED: dict[str, str] = {
    "HLA-B*57:01": (
        "called from proxy SNPs, and production's own recommendation says "
        "the status MUST be confirmed by direct HLA typing before abacavir "
        "is prescribed -- so a clinical-grade type is bought specifically "
        "for this pathway and is not shared with any other"),
}


def pgx_booking(genes, per_gene_cost: dict[str, float],
                context: AcquisitionContext =
                AcquisitionContext.GENOME_ALREADY_AVAILABLE
                ) -> tuple[dict[str, float], Allocation]:
    """What each PGx pathway may charge, and the allocation behind it.

    THE COUNTERFACTUAL, STATED. GenomeLens reads a genome the person already
    has; the sequence is not bought in order to run this report. So acting on
    a pharmacogenomic result costs reading it and discussing it, once, however
    many pathways that one reading informs -- `GENOME_ALREADY_AVAILABLE`. The
    assay is sunk and does not belong to any single drug model.

    WHY THE SHARED COST IS ALLOCATED RATHER THAN LEFT AT PORTFOLIO LEVEL.
    `allocate` correctly returns the shared cost once, with zero per pathway.
    Booking a literal zero on each row would make `calculate_roi` return None
    for every one of them -- it declines a zero denominator -- and rows with
    no ROI sort last, so the most cost-effective pathways would rank below the
    least. The shared cost is therefore divided equally across the pathways it
    informs. The TOTAL is unchanged and is asserted against the allocation, so
    this is a booking decision and not a second cost.

    Confirmatory tests are added on top, because those are bought per pathway.
    """
    ids = sorted(set(genes))       # a gene named twice is one assay: counted twice it took two shares and booked less than the portfolio figure
    alloc = allocate({g: float(per_gene_cost.get(g, 0.0)) for g in ids},
                     context)
    shared = [g for g in ids if g not in CONFIRMATORY_REQUIRED]
    # EQUAL SHARES IN WHOLE CENTS, THE REMAINDER SPREAD ONE CENT AT A TIME. Rows carry their cost to two decimals, so an unrounded
    # share (200 / 7 = 28.5714) printed as 28.57 on every row summed to 199.99, a cent short of the portfolio figure this function
    # promises to preserve. Seven pathways shared the cost from 2026-10-15 (a DPYD row was added); with six it divided exactly.
    cents = int(round(alloc.portfolio_cost * 100)) if shared else 0
    base, extra = divmod(cents, len(shared)) if shared else (0, 0)
    shares = {g: (base + (1 if i < extra else 0)) / 100.0 for i, g in enumerate(shared)}
    booking = {g: (0.0 if g in CONFIRMATORY_REQUIRED else shares[g]) for g in ids}
    for g in ids:
        if g in CONFIRMATORY_REQUIRED:
            booking[g] += float(per_gene_cost.get(g, 0.0))
    return booking, alloc
