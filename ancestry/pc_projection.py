# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One person's position among the reference: their principal-component coordinates, read from the program's genotype frame (X1, 2026-11-27).

Layer: ancestry. Both the polygenic percentile's ancestry calibration (`risk/prs_calibration.py`, through `risk/prs.py`) and the ancestry call (`ancestry/pca.py`) need the same thing: where this genome sits in the reference's
principal-component space. It is computed once per frame and handed to both (`person_pcs` keeps the last result for the frame it was asked about).

WHAT IT DOES. Reads the installed panel (`ancestry/pc_panel.py`); takes the frame's genotypes at the panel's SNPs in the file's own build (when the build is not known both are tried and the one that reads more SNPs
is used); projects onto the first `DEFAULT_PCS` components by least squares on the SNPs that were read; divides out the shrinkage a projection onto a basis fit without the person has (measured by the panel's held-out test
and stored in its `meta`). It answers "not available, and why" rather than guess: no panel, too few SNPs read, or a frame with no positions.

WHAT IT DOES NOT DO. It does not fill a SNP the file does not hold from the reference, and it does not read a whole-genome file that was reduced to the curated rsIDs: such a frame holds almost none of the panel's SNPs,
so it asks the run's own callset (`ancestry/pc_callset.py`) for the panel's SNPs instead, and answers "not available" only when that cannot be read either.
"""
from __future__ import annotations

import weakref
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np

from ancestry import pc_callset, pc_panel
from ancestry import pc_model as M

#: components used for a person's coordinates: the held-out tests (`docs/evidence/ANCESTRY-PCA-REFERENCE.md`, `PRS-ANCESTRY-CALIBRATION.md`) chose it
DEFAULT_PCS = 8


@dataclass
class PersonPcs:
    available: bool
    reason: str = ""
    pcs: np.ndarray = field(default_factory=lambda: np.zeros(0))
    n_pcs: int = 0
    n_used: int = 0
    n_panel: int = 0
    build: str = ""
    panel: Any = None                                    # the PcPanel the coordinates are in
    dosage: Any = None                                   # the ALT counts read at the panel's SNPs (NaN where unread), for the local-ancestry call

    def as_dict(self) -> dict:
        d = {"available": self.available, "n_pcs": self.n_pcs, "n_snps_read": self.n_used, "n_snps_in_panel": self.n_panel, "build": self.build}
        if self.available:
            d["pcs"] = [round(float(x), 4) for x in self.pcs]
        else:
            d["reason"] = self.reason
        return d


_LAST: tuple[Any, tuple[int, int, str | None, int], PersonPcs] | None = None


def _frame_build(snps_df) -> str:
    b = str((getattr(snps_df, "attrs", None) or {}).get("build") or "").strip().lower()
    return b if b in ("grch37", "grch38") else ""


def person_pcs(snps_df, n_pcs: int = DEFAULT_PCS, panel_path: Path | None = None) -> PersonPcs:
    """The person's coordinates in the installed panel's space, or why there are none. The last answer is kept for the same frame object and settings."""
    global _LAST
    key = (id(snps_df), len(snps_df), str(panel_path) if panel_path else None, n_pcs)
    if _LAST is not None and _LAST[0]() is snps_df and _LAST[1] == key:
        return _LAST[2]
    out = _compute(snps_df, n_pcs, panel_path)
    try:
        _LAST = (weakref.ref(snps_df), key, out)
    except TypeError:
        _LAST = None
    return out


def _compute(snps_df, n_pcs: int, panel_path: Path | None) -> PersonPcs:
    panel = pc_panel.load(panel_path)
    if panel is None:
        return PersonPcs(False, "the ancestry reference panel is not installed")
    build = _frame_build(snps_df)
    best = None
    for b in ([build] if build else ["grch38", "grch37"]):
        dos = pc_panel.dosage_from_frame(panel, snps_df, b)
        n = int(np.sum(~np.isnan(dos)))
        if best is None or n > best[1]:
            best = (b, n, dos)
    b, n_read, dos = best
    if n_read < pc_callset.MIN_READ_FRACTION * panel.n_snps:
        # A whole-genome file read to the curated rsIDs holds almost none of the panel's SNPs; ask the callset itself (its reference blocks are hom-ref).
        wgs = _from_active_callset(panel)
        if wgs is not None and wgs.usable and wgs.n_read > n_read:
            b, n_read, dos = wgs.build, wgs.n_read, wgs.dosage
    if n_read == 0:
        return PersonPcs(False, "the file holds none of the reference panel's SNPs at positions of its build (a whole-genome file read to the curated rsIDs only holds almost none)", n_panel=panel.n_snps, build=b, panel=panel)
    model = panel.model()
    k = min(n_pcs, model.n_pcs)
    try:
        proj = M.project(model, dos, k, unshrink=True)
    except ValueError as exc:
        return PersonPcs(False, str(exc), n_used=n_read, n_panel=panel.n_snps, build=b, panel=panel)
    return PersonPcs(True, "", proj.pcs, k, proj.n_used, proj.n_panel, b, panel, dos)


def _from_active_callset(panel):
    """The panel's SNPs read from the run's own VCF/gVCF through the evidence layer's reader, or None when the run has no indexed callset."""
    try:
        from core.evidence import active_reader
        reader = active_reader()
        path = getattr(reader, "path", None)
        if reader is None or not path or not getattr(reader, "available", False):
            return None
        return pc_callset.callset_dosage(panel, str(path))
    except Exception as exc:       # the projection is an addition to a run; a failure here is "not available", not a crash
        import logging
        logging.getLogger(__name__).warning("reading the ancestry panel from the callset failed (%s: %s)", type(exc).__name__, exc)
        return None
