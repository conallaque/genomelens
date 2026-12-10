# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One clinical benefit, however many genomic routes found it.

THE PROBLEM. A hereditary breast/ovarian surveillance pathway can be triggered
by a BRCA1 pathogenic SNV, a BRCA1 exon deletion, or a whole-gene deletion
inside a larger CNV. Those are three genomic findings and ONE surveillance
decision, worth one benefit. As GenomeLens gains modalities, the number of
ways to reach the same clinical action grows -- so deduplication has to key on
the ACTION, not on the finding.

The same shape appears within a modality:

  * an HLA-B*57:01 tag SNP and a direct HLA type both mean "do not prescribe
    abacavir";
  * a CYP2C19 *2 call from a defining SNP and from a phased haplotype are one
    clopidogrel decision;
  * two heterozygous CFTR alleles are one affected condition, not two carrier
    findings.

WHAT NOT TO KEY ON, learned the expensive way. The previous key was
`finding["finding"].lower().split("-")[0].strip()` -- a display string. One
HFE C282Y homozygote booked $1,560 twice because the carrier table spells the
genotype "HFE C282Y homozygous" and the interaction table spells it
"HFE C282Y/C282Y". Both routed to the same cost-of-illness anchor and the keys
never collided. Modality would be no better a key: it is precisely the thing
that DIFFERS between two routes to one benefit.

So the key is `(economic_benefit_id, analysis_arm, beneficiary)`, all declared.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.cross_modal` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.cross_modal"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "cross_modal", _sys.modules[__name__])

from dataclasses import dataclass, field, replace


@dataclass(frozen=True)
class BenefitClaim:
    """One route's claim on one clinical benefit."""

    economic_benefit_id: str
    """The ACTION being valued. Two claims sharing this are one benefit."""

    clinical_pathway_id: str = ""
    analysis_arm: str = "individual_health"
    beneficiary: str = "individual"
    modality: str = ""
    detection_route: str = ""
    finding_id: str = ""
    identity_status: str = "identity_unknown"
    amount: float | None = None
    qalys: float | None = None
    eligible: bool = False
    status: str = ""
    exclusion_reason: str = ""
    supporting_findings: tuple[str, ...] = ()
    suppressed_as_duplicate_of: str = ""

    def __post_init__(self) -> None:
        from econ.qualification.benefit_identity import assert_consistent
        assert_consistent(self.economic_benefit_id,
                          arm=self.analysis_arm,
                          beneficiary=self.beneficiary,
                          source="econ/cross_modal.py::BenefitClaim")

    @property
    def dedup_key(self) -> tuple[str, str, str]:
        return (self.economic_benefit_id, self.analysis_arm, self.beneficiary)


_IDENTITY_RANK = {
    "identity_verified": 0, "identity_partial": 1,
    "identity_conflict": 2, "identity_retired": 3, "identity_unknown": 4,
}


def _rank(claim: BenefitClaim) -> tuple:
    """Order claims best-first.

    Eligibility, then identity strength, then value. Value is LAST on purpose:
    preferring the larger figure is how a duplicate wins, and that was exactly
    the old display-string tie-break.
    """
    return (0 if claim.eligible else 1,
            _IDENTITY_RANK.get(claim.identity_status.lower(), 9),
            -(claim.amount or 0.0))


@dataclass
class DeduplicationResult:
    kept: list[BenefitClaim] = field(default_factory=list)
    suppressed: list[BenefitClaim] = field(default_factory=list)
    collisions: list[dict] = field(default_factory=list)

    @property
    def n_suppressed(self) -> int:
        return len(self.suppressed)

    def total(self, arm: str = "individual_health") -> float:
        return sum(c.amount or 0.0 for c in self.kept
                   if c.analysis_arm == arm and c.eligible)


def deduplicate_benefits(claims: list[BenefitClaim]) -> DeduplicationResult:
    """Collapse claims on one benefit to a single surviving claim.

    The survivor absorbs the others' finding ids as `supporting_findings`, so
    a BRCA1 SNV and a BRCA1 exon deletion both stay visible as evidence for
    the one surveillance pathway. Detection is never discarded -- only the
    second price.
    """
    groups: dict[tuple[str, str, str], list[BenefitClaim]] = {}
    for c in claims:
        groups.setdefault(c.dedup_key, []).append(c)

    out = DeduplicationResult()
    for key, group in groups.items():
        if len(group) == 1:
            out.kept.append(group[0])
            continue
        ordered = sorted(group, key=_rank)
        winner, losers = ordered[0], ordered[1:]
        supporting = tuple(dict.fromkeys(
            list(winner.supporting_findings)
            + [x.finding_id for x in losers if x.finding_id]))
        out.kept.append(replace(winner, supporting_findings=supporting))
        for x in losers:
            out.suppressed.append(replace(
                x, eligible=False, amount=None, qalys=None,
                status="econ_duplicate_pathway",
                suppressed_as_duplicate_of=winner.finding_id or key[0],
                exclusion_reason=(
                    f"the same clinical benefit {key[0]!r} is already counted "
                    f"from {winner.modality or 'another route'}"
                    + (f" ({winner.detection_route})"
                       if winner.detection_route else "")
                    + "; this finding stays reported as supporting evidence "
                      "and contributes no second benefit")))
        out.collisions.append({
            "economic_benefit_id": key[0], "analysis_arm": key[1],
            "beneficiary": key[2],
            "kept": {"finding_id": winner.finding_id,
                     "modality": winner.modality,
                     "identity_status": winner.identity_status,
                     "amount": winner.amount},
            "suppressed": [{"finding_id": x.finding_id,
                            "modality": x.modality,
                            "withheld_amount": x.amount} for x in losers],
            "n_routes": len(group),
        })
    return out


def audit_arm_separation(claims: list[BenefitClaim]) -> list[str]:
    """Flag any attempt to pool claims across beneficiaries.

    Reproductive value accrues to a couple and a prospective child;
    family-cascade value to a relative; replacement-testing value to a payer.
    Summing them into an individual total answers a question nobody asked, and
    does it invisibly.
    """
    problems: list[str] = []
    by_arm: dict[str, set[str]] = {}
    for c in claims:
        by_arm.setdefault(c.analysis_arm, set()).add(c.beneficiary)
    for arm, beneficiaries in by_arm.items():
        if len(beneficiaries) > 1:
            problems.append(
                f"arm {arm!r} mixes beneficiaries {sorted(beneficiaries)}; "
                f"these are different questions and must not be pooled")
    return problems
