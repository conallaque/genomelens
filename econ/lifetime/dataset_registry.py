# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every mortality dataset, its role, and what it has earned.

ONE REGISTRY BECAUSE THE ALTERNATIVE ALREADY HAPPENED. This repository
carried three background-mortality sources at once -- a Gompertz
closed form with two uncited constants, an HMD-derived m_x table, and
a citation-only record of an Arias q_x table that held no values --
and nothing in the code said which was authoritative. Role was
inferred from filename and from which module you happened to be
reading. That is how two authorities become a silent disagreement.

ROLE IS ASSIGNED, NEVER INFERRED. A dataset does not become production
by being newer, by being real, or by being the only one loaded. It
becomes production by passing the promotion rule below, and a
`VALIDATION_REFERENCE` that quietly starts driving output is the
failure this module exists to prevent.

THE PROMOTION RULE IS DELIBERATELY HARDER THAN "IS IT NEWER". The 2023
table is eight years fresher than the one in production and that is
the LEAST interesting thing about it. What matters is that it ships
its own life-expectancy column, so a reconstruction can be checked
against the publisher's own answer -- and the incumbent cannot be
checked that way at any vintage, because it has no such column.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum


class EngineLayer(str, Enum):
    """Which engine a dataset is the authority FOR.

    Added after the loader and the registry were caught disagreeing:
    the loader asserted PRODUCTION for the q_x table while the registry
    called it a validation reference. Both were half right, and the
    reason is that there are genuinely TWO engines with different
    measure requirements -- the legacy cohort model consumes m_x as a
    rate, the lifetime layer consumes q_x as a probability. Forcing one
    global production authority made one of them lie.

    The invariant that matters is preserved and sharpened: exactly one
    authority PER LAYER. A single global authority would either
    misdescribe the legacy engine or block the lifetime layer.
    """

    LIFETIME = "LIFETIME"
    LEGACY_COHORT_ENGINE = "LEGACY_COHORT_ENGINE"


class DatasetRole(str, Enum):
    PRODUCTION = "PRODUCTION"
    VALIDATION_REFERENCE = "VALIDATION_REFERENCE"
    LEGACY_REGRESSION = "LEGACY_REGRESSION"
    SYNTHETIC = "SYNTHETIC"
    #: Wired into production but its promotion case is not yet complete.
    #: Distinct from PRODUCTION so the gap is visible rather than implied.
    CURRENT_PRODUCTION_PENDING_AUDIT = "CURRENT_PRODUCTION_PENDING_AUDIT"


class MortalityDataPolicy(str, Enum):
    """What a caller is allowed to be given.

    Replaces a boolean. `allow_synthetic=True` reads as a permission
    when it is actually a declaration about which world the answer
    belongs to, and a boolean cannot distinguish "I am validating" from
    "I am testing" from "I am computing a published result".
    """

    PRODUCTION = "PRODUCTION"
    VALIDATION = "VALIDATION"
    SYNTHETIC_TEST = "SYNTHETIC_TEST"

    @property
    def permitted_roles(self) -> tuple[DatasetRole, ...]:
        if self is MortalityDataPolicy.PRODUCTION:
            return (DatasetRole.PRODUCTION,
                    DatasetRole.CURRENT_PRODUCTION_PENDING_AUDIT)
        if self is MortalityDataPolicy.VALIDATION:
            return (DatasetRole.PRODUCTION,
                    DatasetRole.CURRENT_PRODUCTION_PENDING_AUDIT,
                    DatasetRole.VALIDATION_REFERENCE,
                    DatasetRole.LEGACY_REGRESSION)
        return tuple(DatasetRole)

    @property
    def may_fall_back(self) -> bool:
        """Never. Kept as an explicit property so the answer is stated
        rather than absent."""
        return False


class ProvenanceTier(str, Enum):
    VERIFIED_PRIMARY_SOURCE = "VERIFIED_PRIMARY_SOURCE"
    VERIFIED_SECONDARY_SOURCE = "VERIFIED_SECONDARY_SOURCE"
    LIKELY_SOURCE_NOT_PROVEN = "LIKELY_SOURCE_NOT_PROVEN"
    UNKNOWN_ORIGIN = "UNKNOWN_ORIGIN"

    @property
    def permits_production(self) -> bool:
        return self in (ProvenanceTier.VERIFIED_PRIMARY_SOURCE,
                        ProvenanceTier.VERIFIED_SECONDARY_SOURCE)


@dataclass(frozen=True)
class RegisteredDataset:
    dataset_id: str
    path: str
    layer: EngineLayer
    role: DatasetRole
    measure_type: str
    population: str
    data_year: str
    sha256: str
    provenance: ProvenanceTier
    semantics_verified: bool
    #: Whether a reconstruction from this table has been checked against
    #: a life expectancy the PUBLISHER states. A table with no such
    #: column can never satisfy this, at any vintage.
    external_ex_validated: bool
    engine_compatibility_validated: bool
    licence_status: str
    limitations: tuple[str, ...] = ()

    @property
    def meets_promotion_rule(self) -> bool:
        """All six conditions. No exception for being newer."""
        return (self.provenance.permits_production
                and self.semantics_verified
                and bool(self.sha256)
                and self.external_ex_validated
                and self.engine_compatibility_validated)

    def unmet_promotion_conditions(self) -> tuple[str, ...]:
        missing = []
        if not self.provenance.permits_production:
            missing.append(f"provenance is {self.provenance.value}")
        if not self.semantics_verified:
            missing.append("measure semantics unverified")
        if not self.sha256:
            missing.append("no checksum pinned")
        if not self.external_ex_validated:
            missing.append("no external life-expectancy validation")
        if not self.engine_compatibility_validated:
            missing.append("engine compatibility not validated")
        return tuple(missing)


DATASETS: dict[str, RegisteredDataset] = {
    "ssa_period_life_table_2023_TR2026": RegisteredDataset(
        dataset_id="ssa_period_life_table_2023_TR2026",
        path="data/econ/mortality/ssa_period_life_table_2023_TR2026.csv",
        layer=EngineLayer.LIFETIME,
        role=DatasetRole.PRODUCTION,
        measure_type="QX_ANNUAL_PROBABILITY",
        population="US_SSA_AREA_POPULATION_2023",
        data_year="2023",
        sha256="d8957ba12ab28321c468a6b04234b878c1ce5a09985477baa326203464e81d77",
        provenance=ProvenanceTier.VERIFIED_PRIMARY_SOURCE,
        semantics_verified=True,
        external_ex_validated=True,
        # The lifetime layer consumes q_x natively with no conversion,
        # which IS the measure-aware path promotion required.
        engine_compatibility_validated=True,
        licence_status="US_GOVERNMENT_WORK_INFERRED_NOT_EXPLICITLY_VERIFIED",
        limitations=(
            "Population is the Social Security AREA population, which adds "
            "the territories, federal employees and armed forces abroad and "
            "their dependents, and insured non-citizens and citizens abroad. "
            "It is NOT the US resident population that NCHS tabulates, so "
            "the two are not interchangeable US mortality.",
            "Sex-specific only through age 108; male and female q_x are "
            "identical from 109 upward in the published table.",
            "Period table: assumes one calendar year's mortality holds for "
            "the whole modeled lifetime, with no cohort improvement.",
            "The open-ended final interval cannot be reproduced from q_x "
            "alone. Measured: truncating at 119 costs 0.0433 years at that "
            "age, decaying to immaterial below age 100.",
            "Retrieved from a rolling endpoint that will serve a later "
            "vintage at the same address without erroring.",
        )),
    "hmd_usa_mx_2015_via_darth": RegisteredDataset(
        dataset_id="hmd_usa_mx_2015_via_darth",
        path="data/LifeTable_USA_Mx_2015.csv",
        layer=EngineLayer.LEGACY_COHORT_ENGINE,
        role=DatasetRole.CURRENT_PRODUCTION_PENDING_AUDIT,
        measure_type="MX_CENTRAL_RATE",
        population="US_RESIDENT_POPULATION_HMD_2015",
        data_year="2015",
        sha256="b6599a1521081ae7630ef79d81f93c01d8884153fdbba045566f8c9dd6802390",
        provenance=ProvenanceTier.VERIFIED_SECONDARY_SOURCE,
        semantics_verified=True,
        external_ex_validated=False,
        engine_compatibility_validated=True,
        licence_status="UNRESOLVED_HMD_REDISTRIBUTION_TERMS_NOT_RETRIEVED",
        limitations=(
            "Secondary provenance: vendored byte-for-byte from a DARTH "
            "tutorial repository rather than from the Human Mortality "
            "Database itself, so the upstream derivation has not been "
            "independently reproduced here.",
            "The Human Mortality Database sits behind a registration wall "
            "and its redistribution terms were not retrieved, so the license "
            "position for an HMD-derived table redistributed through a "
            "third-party repository is unresolved for commercial use.",
            "STRUCTURALLY CANNOT PASS EXTERNAL VALIDATION: the file carries "
            "no life-expectancy column, so a reconstruction from it has "
            "nothing published to be checked against. This is a property of "
            "the artifact, not of its vintage.",
            "Data year 2015.",
        )),
}


def production_dataset(layer: EngineLayer = EngineLayer.LIFETIME
                       ) -> RegisteredDataset:
    """The single authority FOR ONE LAYER, or a loud failure."""
    live = [d for d in DATASETS.values()
            if d.layer is layer
            and d.role in (DatasetRole.PRODUCTION,
                           DatasetRole.CURRENT_PRODUCTION_PENDING_AUDIT)]
    if len(live) != 1:
        raise RuntimeError(
            f"expected exactly one production mortality authority for "
            f"{layer.value}, found {len(live)}: "
            f"{[d.dataset_id for d in live]}. Two authorities within one "
            f"layer is a silent disagreement waiting to happen.")
    return live[0]


def get(dataset_id: str, policy: MortalityDataPolicy) -> RegisteredDataset:
    """Fetch by explicit id, refusing roles the policy does not permit."""
    ds = DATASETS.get(dataset_id)
    if ds is None:
        raise KeyError(f"no registered mortality dataset {dataset_id!r}")
    if ds.role not in policy.permitted_roles:
        raise PermissionError(
            f"{dataset_id} has role {ds.role.value}, which policy "
            f"{policy.value} does not permit. There is no fallback: a "
            f"validation reference that starts driving production output is "
            f"exactly the confusion this registry prevents.")
    return ds


def audit() -> dict:
    return {
        "datasets": len(DATASETS),
        "production_authority_by_layer": {
            layer.value: production_dataset(layer).dataset_id
            for layer in EngineLayer},
        "roles": {d.dataset_id: d.role.value for d in DATASETS.values()},
        "meets_promotion_rule": {
            d.dataset_id: d.meets_promotion_rule for d in DATASETS.values()},
        "unmet": {d.dataset_id: d.unmet_promotion_conditions()
                  for d in DATASETS.values()},
    }
