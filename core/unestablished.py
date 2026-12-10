# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Why a value is not established, as a typed reason rather than English: missing, unknown, out of domain, invalid type,
biologically impossible, not modeled, or a policy refusal.

Layer: core (vocabulary). Moved here from `econ/qualification/economic_result.py` on 2026-11-15 so that modules below
`econ` (the PREVENT validity domain in `wellness`) can name these reasons without importing `econ`.
`econ.qualification.economic_result` re-exports it, so `economic_result.Unestablished` is this same class.
"""
from __future__ import annotations

import enum


class Unestablished(enum.Enum):
    """WHY a dimension is not established, as a value rather than English.

    §8 requires `missing`, `unknown`, `out-of-domain`, `invalid type` and
    `biologically impossible` to stay separate. Without a typed reason they
    all land in a free-text `detail` field, and a consumer wanting to branch
    on "was this absent or was it rejected?" has to parse prose -- which is
    the free-form-string identity failure this repository spent three
    passes removing from economic dedup. The discriminating question is
    whether a consumer can act on the reason without reading English.

    These are NOT interchangeable:
      MISSING                 nobody supplied it. Collectable.
      UNKNOWN                 supplied as an explicit unknown. Different
                              from MISSING: somebody looked and could not
                              say, which is information.
      OUT_OF_DOMAIN           supplied, valid, outside the range the model
                              was fitted on. Refusing is correct; the datum
                              is fine and the MODEL does not apply.
      INVALID_TYPE            not the kind of thing the field takes.
      BIOLOGICALLY_IMPOSSIBLE in range for its type, impossible for a human.
      NOT_MODELLED            the concept has no model here at all, as
                              opposed to a model with a gap.
      POLICY_REFUSAL          deliberately withheld. A statement about
                              evidence, not a gap in the data.
    """

    MISSING = "missing"
    UNKNOWN = "unknown"
    OUT_OF_DOMAIN = "out_of_domain"
    INVALID_TYPE = "invalid_type"
    BIOLOGICALLY_IMPOSSIBLE = "biologically_impossible"
    NOT_MODELLED = "not_modelled"
    POLICY_REFUSAL = "policy_refusal"

    @property
    def is_a_data_gap(self) -> bool:
        """True when supplying the datum would fix it.

        OUT_OF_DOMAIN is deliberately False: the datum was supplied and is
        correct. Telling a user to go measure their SBP again when the
        reading is 225 would be wrong -- the model is what does not apply.
        """
        return self in (Unestablished.MISSING, Unestablished.UNKNOWN)
