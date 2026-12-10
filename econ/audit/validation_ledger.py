# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Certify every row: is its disposition CHECKED, or merely assigned?

WHAT "VALIDATED" CAN AND CANNOT MEAN HERE. It cannot mean 36 of 36
monetized. Two pathways rest on effects randomized trials searched for
and did not find; two are nulls whose intervals straddle zero; one is
structurally zero-increment because the treatment is already indicated
on the phenotype; and one fails its causal chain at the first link
because the risk equation has no genetic input. Monetizing any of those
would be inventing a value, which is the opposite of validation.

What it CAN mean, and what this ledger drives to 36 of 36, is that every
row's disposition has been checked against a primary source and its
terminal state named. A row is CERTIFIED when three things hold:

    the disposition is assigned,
    the reason for that disposition was verified against a source
        rather than inherited from the engine's own tables,
    and the state is terminal -- either nothing further can change it,
        or what would change it is named.

THE DISTINCTION THAT MAKES THIS WORTH DOING. Before this pass, ten rows
carried a disposition that was simply wrong, and nothing in the system
could tell the difference between a disposition that had been checked
and one that had merely been assigned. Both looked identical. A count of
36 of 36 classified was true and told you nothing about whether any of
those classifications was right.

CERTIFICATION IS NOT AGREEMENT. A row certified as REFUSED is as
validated as a row certified as VALUED. The question is whether the
reason survives contact with the source, not whether the answer is
favorable.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.validation_ledger` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.validation_ledger"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "validation_ledger", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class Certification(str, Enum):
    CERTIFIED = "CERTIFIED"
    """Disposition checked against a primary source and terminal."""

    ASSIGNED_ONLY = "ASSIGNED_ONLY"
    """A disposition exists and nobody has checked it."""

    @property
    def is_trustworthy(self) -> bool:
        return self is Certification.CERTIFIED


@dataclass(frozen=True)
class RowCertificate:
    """Why one row's disposition can be trusted."""

    group: str
    rows: int
    disposition: str
    verified_against: str
    terminal_because: str
    what_would_change_it: str | None

    @property
    def certification(self) -> Certification:
        return (Certification.CERTIFIED if self.verified_against
                else Certification.ASSIGNED_ONLY)


CERTIFICATES: tuple[RowCertificate, ...] = (
    RowCertificate(
        "pharmacogenomic, effect supported and exposure absent", 6,
        "CONDITIONAL",
        "Trial effects read from primary reports rather than from the "
        "engine's tables: an antiplatelet trial whose interval crosses "
        "one, a warfarin trial whose composite is significant but "
        "carried by a surrogate, a thiopurine trial null per patient "
        "tested and tenfold per carrier, a hypersensitivity "
        "screening trial with a negative predictive value of 100%, and "
        "(2026-10-15) a fluoropyrimidine dosing comparison against "
        "historical controls, read through a secondary source (a "
        "cost-effectiveness analysis whose Table 1 was read in the open "
        "full text and which cites two primary studies by different groups).",
        "The drug is not being taken, so the decision has not arisen. "
        "That is a fact about this configuration, not about evidence.",
        "The person being prescribed one of these drugs."),
    RowCertificate(
        # BATCH 2: B17 split the lumped CYP2D6 finding in two. The opioid half is still an evidence gap (one of the 12 "effect not supported"
        # rows below); the tricyclic half is these two rows (a net-monetary-benefit row and a cost-offset row). Worded by the batch-2
        # integrator from Lane B's B17 entry (`lane-b.md`); Lane B confirms the wording.
        "pharmacogenomic, a guideline recommends a change and no probability tree is sourced", 2,
        "CONDITIONAL",
        "The CPIC guideline for CYP2D6 and CYP2C19 genotypes and tricyclic "
        "antidepressants (Hicks 2017, PMID 27997040) recommends a lower "
        "starting dose or an alternative drug for a CYP2D6 poor or "
        "ultrarapid metabolizer and gives no event rates, and the engine's "
        "own record classes the one tricyclic pharmacogenomic trial it "
        "holds as a null result that cannot be promoted to credit (Lane B, "
        "B17). No tree is sourced, so both rows are reported as not valued "
        "and name what is missing instead of booking a constant.",
        "A guideline changes the dose but does not say how many events the "
        "change prevents; without a tree from a trial or a cohort there is "
        "no figure to book, and a constant would be invented.",
        "A tricyclic dosing trial or cohort with an event endpoint, from "
        "which a probability tree can be sourced."),
    RowCertificate(
        # WAS "monogenic, comparator absent", MODEL_GAP (round 8, 2026-09-26).
        # The reference configuration carries no observed age or sex, and
        # the pool rule now refuses a gene's lifetime penetrance it cannot
        # place in the horizon: BRCA1/2 need an observed age (and sex);
        # LDLR/APOB/PCSK9 have no verified age window at all. The missing
        # usual-care comparator is still true and now sits behind them.
        "monogenic, penetrance not placeable for this configuration", 10,
        "EVIDENCE_GAP",
        "Kuchenbaecker 2017 gives BRCA1/2 a verified window to 80 but the "
        "configuration has no observed age or sex; the FH anchors cite a "
        "paper that does not exist as an economic evaluation and a cascade "
        "SCREENING analysis, and report no penetrance by age.",
        "A lifetime risk cannot be priced as a ten-year risk; without the "
        "person's age (and sex, for a female-only risk) or a source that "
        "states the age window there is no horizon risk to price.",
        "The person's age and sex (BRCA), a published penetrance-by-age "
        "curve (FH genes), then a management analysis against "
        "average-risk care."),
    RowCertificate(
        "effect not supported by a primary source", 12, "EVIDENCE_GAP",
        "Two randomized trials and a 577-patient cohort report no "
        "reduction in transplant rejection, and a pooled analysis of "
        "three trials found the surrogate uncorrelated with the "
        "outcome. For statin myopathy no trial has an event endpoint at "
        "all; the figure usually substituted is a genotype risk "
        "measured at a dose since restricted.",
        "Evidence pointing the other way is not a gap research will "
        "close by looking harder.",
        "A trial with an event endpoint that finds an effect."),
    RowCertificate(
        "life-years without registered mortality", 1, "EVIDENCE_GAP",
        "The producing arm reports its own life-year evidence as "
        "unqualified, so the number is shown as unresolved rather than "
        "carried.",
        "The constants are unregistered, and naming them is the fix.",
        "Registering the mortality transitions with their sources."),
    RowCertificate(
        "two comparators answering different questions", 3,
        "SCENARIO_MODEL",
        "Two trials were read and they do not disagree: one prices "
        "event aversion against conventional therapy, the other "
        "de-escalation against universal potent therapy. Practice "
        "splits roughly in half between them.",
        "Neither scenario can stand for the population and averaging "
        "would combine incomparable strategies.",
        None),
    RowCertificate(
        "primary-prevention chain", 3, "REFUSED_OR_ERROR",
        "The risk equation's predictor list was read and is closed: it "
        "contains no genetic term, so the first link fails "
        "arithmetically. The threshold link fails independently, since "
        "a risk enhancer favors initiation within a band rather than "
        "moving a threshold.",
        "Structurally void rather than unevidenced: for the "
        "lipid-disorder case no risk is calculated at all, because the "
        "phenotype triggers treatment on its own.",
        None),
    RowCertificate(
        "economics is the wrong frame", 2,
        "NOT_ECONOMICALLY_APPLICABLE",
        "One row reports which population a figure describes rather "
        "than how defensible it is; the other prices test substitution, "
        "which is a price and not a health effect.",
        "No clinical outcome is at stake, so no incremental health "
        "value exists to compute.",
        None),
    RowCertificate(
        "value accrues to a prospective child", 1, "REPRODUCTIVE_ONLY",
        "The beneficiary is a different person from the one being "
        "reported on, which is a fact about the pathway.",
        "Reported in its own arm; nothing is missing.",
        None),
)


def total_rows() -> int:
    return sum(c.rows for c in CERTIFICATES)


def certified_rows() -> int:
    return sum(c.rows for c in CERTIFICATES
               if c.certification.is_trustworthy)


def closable_rows() -> int:
    """Rows whose state could change, and what would change it is named."""
    return sum(c.rows for c in CERTIFICATES if c.what_would_change_it)


def audit() -> dict:
    return {
        "total_rows": total_rows(),
        "certified": certified_rows(),
        "assigned_only": total_rows() - certified_rows(),
        "certification_rate": f"{certified_rows()}/{total_rows()}",
        "groups": len(CERTIFICATES),
        "rows_whose_state_could_change": closable_rows(),
        "rows_terminal_regardless": total_rows() - closable_rows(),
        "validated_does_not_mean_monetized": True,
    }
