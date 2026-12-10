# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Registry-backed priors for value-of-information analysis.

``value_of_information`` used to manufacture its own uncertainty. ``_beta`` and
``_gamma`` spread every quantity by ``_CONFIDENCE_CONC`` -- 200 / 50 / 10 --
a constant nothing sources, chosen by a free-text ``confidence`` label rather
than by evidence. EVPI computed over those spreads is a property of the dial:
vary it alone and the number moves $0 / $12 / $208 / $411 at 200 / 50 / 10 / 5.
The module withheld its robustness verdict for that reason; what it could not
do was offer anything better. (It also carried a comment saying so, which the
commit introducing this module deleted along with the code it described -- so
do not go looking for it.)

This module is the better thing. It resolves each uncertain quantity in a
finding to a parameter in ``econ.params`` and draws from the interval that
parameter actually cites.

The gate
--------
A quantity is sampled only when its registry parameter satisfies

    ``tier != "assumption"``  and  ``low``/``high`` are both present.

That is not a new rule invented here. Across the 74-entry registry the set of
parameters at tier ``assumption`` is exactly the set whose intervals carry no
citation -- "uncited but not assumption" is empty -- so the repository's own
provenance taxonomy already encodes the gate, and this module reads it rather
than re-deriving it. ``test_voi_registry_priors`` asserts that alignment holds,
because the gate is only meaningful while it does.

What is NOT decided here
------------------------
Whether pinning an uncited parameter is better than inventing a range for it is
a genuine open disagreement -- ISPOR-SMDM Task Force 6 recommendation VI-8 is
read both ways. ``econ.params.sampleable`` states this repository's position and
its reasons. This module inherits that position and deliberately does not
relitigate it; a second venue for the same argument is how one codebase ends up
with two standards.

What pinning costs, and which direction it runs
-----------------------------------------------
Pinning a parameter removes a spread, and removing a spread cannot *create* a
case in which the recommended action changes. So a value-of-information figure
computed under this gate understates the figure that fuller evidence would
support. It is a floor, not an estimate. (``params.draw`` clamped draws to
``[low, high]`` until 2026-10-14, which made it not exactly mean-preserving; the
clamp was removed at the project's decision.)
"""

from __future__ import annotations
# Restructure Phase 5: `econ.voi_priors` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.voi_priors"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "voi_priors", _sys.modules[__name__])

from dataclasses import dataclass
from typing import Mapping

from econ.parameters import params as _params
from econ.parameters.params import PARAMS, Param

# The four uncertain quantities in a cost-of-illness pathway's net monetary
# benefit. Order is fixed so that coverage reports are stable.
COI_UNCERTAIN_FIELDS = ("p_event", "rrr", "qaly", "coi")

REGISTRY_BACKED = "REGISTRY_BACKED"
SCENARIO_ONLY = "SCENARIO_ONLY"


@dataclass(frozen=True)
class PriorResolution:
    """Which of a finding's quantities the registry licenses, and which it does not.

    ``refused`` is as much the product as ``sampled``: a reader needs to know
    that a number rests on two cited intervals and two pinned point estimates,
    not merely that a number exists.
    """

    label: str
    sampled: Mapping[str, Param]
    refused: Mapping[str, str]

    @property
    def status(self) -> str:
        return REGISTRY_BACKED if self.sampled else SCENARIO_ONLY

    @property
    def is_scenario_only(self) -> bool:
        return not self.sampled


def licensed(key: str | None) -> tuple[Param | None, str]:
    """Resolve a registry key to a samplable parameter, or say why not."""
    if not key:
        return None, "no registry parameter is mapped to this quantity"
    p = PARAMS.get(key)
    if p is None:
        return None, f"{key!r} is not in the parameter registry"
    if p.tier == "assumption":
        return None, f"{key!r} is tier 'assumption' -- its interval carries no citation"
    if p.low is None or p.high is None:
        return None, f"{key!r} cites a point estimate but no interval"
    return p, ""


def _registry_keys_for(coi_key: str | None) -> dict[str, str | None]:
    """Map a pathway's uncertain quantities onto registry keys.

    Imported lazily, as before. The maps are the engine's (A13, 2026-11-23): this module no longer
    reaches into the per-finding model, which imports it.
    """
    from econ.methods.engine import (BASELINE_PARAM_FOR_COI,
                                     COI_KEY_TO_PARAM, RRR_PARAM_FOR_COI)

    entry = COI_KEY_TO_PARAM.get(coi_key or "")
    return {
        "p_event": BASELINE_PARAM_FOR_COI.get(coi_key or ""),
        "rrr": RRR_PARAM_FOR_COI.get(coi_key or ""),
        "qaly": entry[1] if entry else None,
        "coi": entry[0] if entry else None,
    }


def resolve(finding: dict) -> PriorResolution:
    """Resolve one finding's uncertain quantities against the registry."""
    label = str(finding.get("label", finding.get("coi_key", "?")))

    if finding.get("kind") == "pgx":
        # PGX_CEA carries point estimates and a source string per entry, but no
        # intervals, and no registry parameter is mapped to its quantities. An
        # author-year attribution establishes that a figure was not invented; it
        # does not supply the spread a PSA needs. So every PGx quantity is
        # refused and the pathway is scenario-only -- not because its evidence is
        # weak, but because the interval is not in the repository to be read.
        return PriorResolution(
            label=label,
            sampled={},
            refused={f: "PGX_CEA carries no interval for this quantity and no "
                        "registry parameter is mapped to it"
                     for f in ("p_adr", "rrr", "adr_cost", "qaly")},
        )

    keys = _registry_keys_for(finding.get("coi_key"))
    sampled: dict[str, Param] = {}
    refused: dict[str, str] = {}
    for field in COI_UNCERTAIN_FIELDS:
        p, why = licensed(keys[field])
        if p is not None:
            sampled[field] = p
        else:
            refused[field] = why
    return PriorResolution(label=label, sampled=sampled, refused=refused)


def draw_overrides(rng, res: PriorResolution, *, shape: str = "registry") -> dict[str, float]:
    """One draw for each licensed quantity. Refused ones are absent.

    ``shape`` exists because the registry licenses *bounds*, not distributions.
    ``low``/``high`` is what a source printed; beta-versus-uniform on that
    interval is a modeling convention laid on top. Reporting one shape's answer
    as the answer would swap an unsourced magnitude dial for an unsourced shape
    dial, so callers evaluate both and report the range the evidence identifies.
    """
    # A dollar quantity is drawn in its source's dollars and restated to the price year, like its point (D-039).
    if shape == "registry":
        return {f: _params.restate(_params.draw(rng, p), p.key) for f, p in res.sampled.items()}
    if shape == "uniform":
        return {f: _params.restate(rng.uniform(float(p.low), float(p.high)), p.key)
                for f, p in res.sampled.items()}
    raise ValueError(f"shape must be 'registry' or 'uniform', not {shape!r}")


SHAPES = ("registry", "uniform")


def corner_overrides(res: PriorResolution, *, bound: str) -> dict[str, float]:
    """Every licensed quantity at one end of its cited interval.

    Net monetary benefit is multilinear and strictly increasing in each of
    ``p_event``, ``rrr``, ``qaly`` and ``coi``:

        nmb = p_event * rrr * disc * haircut * (qaly * wtp + coi * mcf) - interv

    so its extremes over the interval box are attained at corners, and the
    single corner with every quantity at ``low`` minimizes it. That makes the
    question "can the recommended action change anywhere the registry licenses?"
    answerable exactly, by one evaluation, with no distribution assumed -- which
    matters because the registry licenses bounds and says nothing about shape.
    """
    if bound not in ("low", "high"):
        raise ValueError(f"bound must be 'low' or 'high', not {bound!r}")
    return {field: _params.restate(float(getattr(p, bound)), p.key) for field, p in res.sampled.items()}


def coverage(resolutions: list[PriorResolution]) -> dict:
    """How much of the decision-relevant uncertainty the registry actually licenses."""
    per_field = {f: sum(1 for r in resolutions if f in r.sampled)
                 for f in COI_UNCERTAIN_FIELDS}
    n_sampled = sum(len(r.sampled) for r in resolutions)
    n_total = sum(len(r.sampled) + len(r.refused) for r in resolutions)
    return {
        "quantities_licensed": n_sampled,
        "quantities_total": n_total,
        "fraction_licensed": (n_sampled / n_total) if n_total else 0.0,
        "findings_registry_backed": sum(1 for r in resolutions if r.sampled),
        "findings_scenario_only": sum(1 for r in resolutions if not r.sampled),
        "by_quantity": per_field,
        "scenario_only_labels": sorted(r.label for r in resolutions if not r.sampled),
    }
