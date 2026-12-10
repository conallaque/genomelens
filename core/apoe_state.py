# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The single authoritative APOE state.

WHY THIS EXISTS. Run 02 of the WGS benchmark shipped three different APOE
answers from one genome in one run:

    deterministic pipeline : "not determined"
    FHIR bundle            : APOE=no  (no Observation emitted at all)
    economics payload      : "APOE e4 carrier", monetized at 0.01773 QALY / $1,419

Every artifact was internally consistent. Nothing compared them. The cause was
three independent reconstructions of the same claim: one required both genotype
strings and failed closed, one was gated on the same None and failed silent,
and one fell back to reading rs429358 alone and failed OPEN.

APOE is determined by two sites and only two sites:

    rs429358  C allele -> e4 haplotype
    rs7412    T allele -> e2 haplotype
    neither            -> e3

so a haplotype call needs a real observation at BOTH. A hom-reference
observation is a real observation -- that is the whole point of
``core.locus_resolution`` -- but an absent or under-covered site is not, and
UNRESOLVED must survive in that case rather than being guessed from one site.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

from core.locus_resolution import LocusObservation, resolve_locus

RS_E4 = "rs429358"
RS_E2 = "rs7412"

DETERMINED = "determined"
UNRESOLVED = "unresolved"


@dataclass(frozen=True)
class APOEState:
    """Canonical APOE state. The ONLY permitted source of APOE truth.

    No consumer may re-derive APOE from raw genotypes. Economics, FHIR, the
    report, the narrative, summaries and payloads all read this object.
    """

    status: str
    genotype: str | None = None
    """e.g. "E3/E4". None when status is UNRESOLVED."""
    e4_count: int = 0
    e2_count: int = 0
    reason: str | None = None
    basis: dict[str, str] = field(default_factory=dict)
    observations: dict[str, Any] = field(default_factory=dict)

    @property
    def determined(self) -> bool:
        return self.status == DETERMINED

    @property
    def is_e4_carrier(self) -> bool:
        """True only on a determined state. An unresolved state is NOT a
        carrier and is NOT a non-carrier."""
        return self.determined and self.e4_count > 0

    @property
    def may_assert_absence(self) -> bool:
        """Whether any artifact may state that APOE risk alleles are absent."""
        return self.determined

    def as_dict(self) -> dict:
        return {
            "status": self.status,
            "genotype": self.genotype,
            "e4_count": self.e4_count,
            "e2_count": self.e2_count,
            "reason": self.reason,
            "basis": dict(self.basis),
        }

    def __str__(self) -> str:  # pragma: no cover - display only
        return self.genotype if self.determined else f"unresolved ({self.reason})"


def determine_apoe_state(obs_e4: LocusObservation,
                         obs_e2: LocusObservation) -> APOEState:
    """Derive the canonical APOE state from two resolved observations.

    Accepts a hom-reference observation from EITHER an explicit 0/0 record or a
    gVCF reference block -- both are real observations of the reference allele.
    Preserves UNRESOLVED whenever a site was not actually observed.
    """
    basis = {RS_E4: obs_e4.basis or obs_e4.state,
             RS_E2: obs_e2.basis or obs_e2.state}
    obs = {RS_E4: obs_e4, RS_E2: obs_e2}

    unobserved = [o for o in (obs_e4, obs_e2) if not o.is_observed]
    if unobserved:
        which = ", ".join(f"{o.rsid} {o.state}" for o in unobserved)
        return APOEState(status=UNRESOLVED, reason=f"not observed: {which}",
                         basis=basis, observations=obs)

    # A hom-reference observation carries no risk allele by definition; an
    # explicit call is counted from its allele string.
    def _count(o: LocusObservation, allele: str) -> int | None:
        if o.is_hom_ref:
            return 0
        # `if not gt` ONLY CAUGHT THE EMPTY STRING. Every other spelling of
        # a no-call is truthy and counted zero copies of the risk allele,
        # and at these two loci zero copies of both is not "unknown" -- it
        # is E3/E3, the neutral genotype. Measured: rs429358 and rs7412
        # both spelled `NN` returned status DETERMINED, genotype E3/E3,
        # e4_count 0, with basis "explicit variant record". A genome where
        # APOE was never called read as the reassuring answer for
        # Alzheimer's risk, and said it had a record to back that up.
        from core.allele_calls import dose as _canonical_dose
        return _canonical_dose(o.genotype, allele)

    e4 = _count(obs_e4, "C")
    e2 = _count(obs_e2, "T")
    if e4 is None or e2 is None:
        return APOEState(status=UNRESOLVED,
                         reason="observed but no interpretable allele string",
                         basis=basis, observations=obs)

    e3 = 2 - e4 - e2
    if e3 < 0:
        # e.g. C/C at rs429358 together with a T at rs7412 -- not a valid
        # two-allele haplotype pair. Refuse rather than emit a wrong genotype.
        return APOEState(status=UNRESOLVED,
                         reason=(f"incompatible allele counts "
                                 f"(e4={e4}, e2={e2}); cannot form a diplotype"),
                         basis=basis, observations=obs)

    alleles = sorted(["E4"] * e4 + ["E2"] * e2 + ["E3"] * e3)
    if len(alleles) != 2:
        return APOEState(status=UNRESOLVED,
                         reason="allele count did not resolve to a diplotype",
                         basis=basis, observations=obs)

    return APOEState(status=DETERMINED, genotype=f"{alleles[0]}/{alleles[1]}",
                     e4_count=e4, e2_count=e2, basis=basis, observations=obs)


def resolve_apoe(snps_df, *, registry=None, build: str | None = None) -> APOEState:
    """Convenience: resolve both APOE sites and derive the canonical state.

    THE REFERENCE BASE IS NOT OPTIONAL HERE, and `registry=None` used to mean "none". `resolve_locus` can only tell a
    homozygous-REFERENCE genotype from a homozygous-ALTERNATE one by comparing the letters with the canonical GRCh38
    reference base; with no base it labels any two identical letters EXPLICIT_HOM_REF, and `determine_apoe_state` counts a
    hom-ref observation as zero risk alleles. Measured on a chip-style frame with no `alt_dosage` column: rs429358 CC with
    rs7412 CC (E4/E4) came back `determined E3/E3, e4_count 0`, and TT/TT (E2/E2) came back E3/E3 -- the neutral genotype,
    for exactly the two people for whom APOE is most informative. `analyze.tier1_lookup` made it worse by passing
    `core.snp_registry` as the registry, which carries no `ref` attribute either. Heterozygotes and E3/E3 were unaffected,
    which is why nothing noticed. `None` now means the canonical GRCh38 registry; a caller may still pass its own.
    """
    if registry is None:
        from core.locus_resolution import CANONICAL_REGISTRY
        registry = CANONICAL_REGISTRY
    return determine_apoe_state(
        resolve_locus(snps_df, RS_E4, registry=registry, build=build),
        resolve_locus(snps_df, RS_E2, registry=registry, build=build),
    )
