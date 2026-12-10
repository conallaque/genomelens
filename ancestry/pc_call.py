# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ancestry call from the installed principal-component panel (RC4b-2 / G5, 2026-12-02).

Layer: ancestry. One call: where this genome sits in the 1000 Genomes panel's component space (`ancestry/pc_projection.py`, which reads the panel's SNPs from the frame or, for a whole-genome file, from the
callset), and which superpopulation's cloud it falls in (`ancestry/pc_model.py`'s linear discriminant, equal priors). The result has the keys the report already reads from `pca.analyze_ancestry`.

THE CONFIDENCE IS MEASURED, NOT ASSERTED. `docs/evidence/ANCESTRY-PCA-REFERENCE.md` holds a ten-fold held-out test on the 2,575 unrelated reference people: at 8 components the call matched the recorded
superpopulation for 98.5%; by margin (best group against runner-up, in nats) 99.5% at 5 or more, 84.2% from 2.3 to 5, 70.8% from 1 to 2.3, 31.2% under 1. The label follows the margin, and the note
prints those figures. The reference's "AMR" is a label of the reference (admixed American cohorts), not a continental cluster: a person near it needs the margin.

NOTHING IS GUESSED. No panel, too few SNPs read, or a file whose build or reference blocks cannot be established: `None`, and the caller falls through to what it did before.
"""
from __future__ import annotations

from typing import Any

from ancestry import pc_model as M
from ancestry import pc_projection

N_PCS = pc_projection.DEFAULT_PCS
#: margin bands (nats) and the held-out accuracy measured for each at 8 components; see the evidence document
MARGIN_HIGH = 5.0
MARGIN_MODERATE = 2.3
HELD_OUT = {"overall": 98.5, "high": 99.5, "moderate": 84.2, "low_1_2.3": 70.8, "low_under_1": 31.2}
SUPERPOP_ORDER = ("EUR", "AFR", "EAS", "SAS", "AMR")


_DISC: dict[tuple[int, int], tuple[Any, M.Discriminant]] = {}


def _discriminant(panel: Any, n_pcs: int) -> M.Discriminant:
    """The discriminant for this panel object (kept with the panel so a reloaded panel is never matched to a stale one)."""
    held = _DISC.get((id(panel), n_pcs))
    if held is not None and held[0] is panel:
        return held[1]
    model = panel.model()
    disc = M.fit_discriminant(model.ref_pcs, model.labels, n_pcs)
    _DISC.clear()
    _DISC[(id(panel), n_pcs)] = (panel, disc)
    return disc


def confidence_for(margin_nats: float, n_snps: int) -> tuple[str, str, bool]:
    """(label, note, ambiguous) for a call with this margin."""
    base = f"Principal components of {n_snps:,} ancestry SNPs against 1000 Genomes (2,575 unrelated people)."
    held = (f"In a ten-fold held-out test on the reference's own people the call matched the recorded superpopulation for {HELD_OUT['overall']}% overall; "
            f"for a margin like this one ({margin_nats:.1f} nats) it matched {{pct}}.")
    if margin_nats >= MARGIN_HIGH:
        return "high", f"{base} " + held.format(pct=f"{HELD_OUT['high']}% (5 nats or more)"), False
    if margin_nats >= MARGIN_MODERATE:
        return "moderate", f"{base} " + held.format(pct=f"{HELD_OUT['moderate']}% (2.3 to 5 nats)"), False
    pct = HELD_OUT["low_1_2.3"] if margin_nats >= 1.0 else HELD_OUT["low_under_1"]
    return "low", f"{base} " + held.format(pct=f"{pct}% ({'1 to 2.3' if margin_nats >= 1.0 else 'under 1'} nats), so read it as a lean, not a result"), True


def call_from_panel(snps_df) -> dict | None:
    """The ancestry result from the panel, or None when the panel cannot place this person."""
    proj = pc_projection.person_pcs(snps_df, N_PCS)
    if not proj.available or proj.panel is None:
        return None
    disc = _discriminant(proj.panel, proj.n_pcs)
    res = M.call(disc, proj.pcs)
    props = {g: float(res["posteriors"].get(g, 0.0)) for g in SUPERPOP_ORDER}
    ranked = sorted(props.items(), key=lambda kv: -kv[1])
    conf, note, ambiguous = confidence_for(res["margin_nats"], proj.n_used)
    pcs = [float(x) for x in proj.pcs]
    return {
        "available": True,
        "method": "Principal components against 1000 Genomes superpopulations",
        "is_admixture_estimate": False,
        "is_ancestry_call": True, "ancestry_call_suppressed": False,
        "n_aims_used": proj.n_used, "n_aims_independent": proj.n_used, "n_aims_expected": proj.n_panel,
        "proportions": props, "sorted_proportions": ranked,
        "primary_population": res["best"], "runner_up_population": res["runner_up"],
        "margin_nats": float(res["margin_nats"]), "evidence_margin_nats": round(float(res["margin_nats"]), 2),
        "ambiguous": ambiguous, "confidence": conf, "confidence_note": note,
        "pc_coords": {f"PC{i + 1}": pcs[i] if i < len(pcs) else None for i in range(4)},
        "build": proj.build,
        "evidence": "docs/evidence/ANCESTRY-PCA-REFERENCE.md",
    }
