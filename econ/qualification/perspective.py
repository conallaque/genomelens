# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Whose money a figure is: the one canonical perspective enum (A17, 2026-11-23; route 07; MISSING-CONSTRUCTS R2).

It lived in `econ/attribution/economic_attribution.py` ("intended to be the one the credit layer reads"). The credit layer's
`EconomicIdentity` (`econ/qualification/double_counting.py`) now carries a perspective, and `economic_attribution` imports that
module, so the enum moves down here and `economic_attribution.Perspective` is this same class, re-exported: every existing import
keeps working and there is still one enum, not two. Four other spellings of the dimension remain elsewhere in the repository
(`research/shared_cost_registry.py`, `lifetime/outputs.py`, `lifetime/brca1/decision_problem.py`, a bare string on `Money`); none
reaches the credit layer.
"""
from __future__ import annotations

from enum import Enum


class Perspective(str, Enum):
    """Whose money this figure is.

    Four spellings of this dimension already exist in the repository and
    none of them reaches `EconomicIdentity`. This is intended to be the
    one the credit layer reads.
    """

    #: Payer and provider direct medical costs. The Second Panel
    #: reference case.
    HEALTHCARE_SECTOR = "HEALTHCARE_SECTOR"
    #: Healthcare sector PLUS productivity, caregiving, patient time.
    #: CONTAINS the healthcare-sector figure; never additive with it.
    SOCIETAL = "SOCIETAL"
    #: What the individual pays at the counter. A transfer from the
    #: payer perspective and a cost from this one -- so it must not be
    #: added to a healthcare-sector arm either.
    PATIENT_OUT_OF_POCKET = "PATIENT_OUT_OF_POCKET"
    #: An administered rate actually paid by a program.
    PAYER_PROGRAM_PAYMENT = "PAYER_PROGRAM_PAYMENT"
    EMPLOYER = "EMPLOYER"
    #: Not declared. Refuses.
    UNSTATED = "UNSTATED"

    @property
    def is_declared(self) -> bool:
        return self is not Perspective.UNSTATED

    def nests_with(self, other: Perspective) -> bool:
        """Does one of these contain the other?

        Societal contains healthcare sector by construction
        (`econ.methods.engine.dual_perspective` adds the societal extras to the health-care-sector cost averted). Summing a nested pair double-counts the
        inner one, and it is the most plausible-looking double-count
        available because both figures are individually correct.
        """
        pair = {self, other}
        return pair == {Perspective.SOCIETAL, Perspective.HEALTHCARE_SECTOR}
