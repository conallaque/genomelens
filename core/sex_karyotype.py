# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The sex-chromosome copy number, read from the X and Y depth the alignment already measures (RC9, 2026-12-04).

Layer: core. `core.reads.ReadSource._infer_sex_ploidy` measures the median X and Y depth against the autosomal median and used to round it to one copy (0.5) or two (1.0) and drop the rest, so an XXY genome (X about 1.0, Y about 0.5) read as
"female" and the Y signal was thrown away. This module turns the measured ratios into one call: a karyotype (XX, XY, XXY, X0, XYY, XXX, or the rare XXYY and XXXY), the copy number of each chromosome, the sex it implies, a confidence
label, and the basis. Every consumer of sex reads this one call (`pipeline.common.resolve_stated_sex`).

THE MODEL. One copy of a chromosome gives a depth ratio of 0.5 against a diploid autosome, so the copy number is twice the ratio: X copies = 2 x X ratio, Y copies = 2 x Y ratio. The nearest whole number is the call; how far the ratio sits
from it is the confidence. A ratio between two whole numbers is not refused: the call is the nearest class, labeled Estimated, with the runner-up named and the distance said, and a ratio near the midpoint is flagged as a possible mosaic (a
fraction of cells with the extra or missing chromosome; 45,X/46,XX is the best-known one).

WHAT THE SEX IS. The phenotypic sex implied is "male" when a Y is present (XY, XXY, XYY, XXYY, XXXY) and "female" when it is not (XX, XXX, X0): an XXY man is male, and calling him female because his X read as two copies was the defect.
The X copy number is carried apart (`x_copies`) because it is what decides whether an X-linked genotype is hemizygous: two X copies make a heterozygous X call valid whatever the sex.

A SECOND, INDEPENDENT LINE. Where no alignment is attached, the calls alone carry a weaker signal (`from_calls`): called Y genotypes together with heterozygous non-PAR X calls at a diploid rate read as XXY. It is an estimate, never a high
confidence call.

NO ALIGNMENT, NO DEPTH. Nothing is guessed from nothing: with no measured ratio and no call evidence the result says which input was missing and returns no karyotype; it never returns a bare "unknown" where a measurement exists.
"""
from __future__ import annotations

from typing import Any

from core.provenance_labels import ESTIMATED

#: (X copies, Y copies) -> karyotype
KARYOTYPES: dict[tuple[int, int], str] = {
    (1, 0): "X0", (2, 0): "XX", (3, 0): "XXX", (1, 1): "XY", (2, 1): "XXY", (1, 2): "XYY", (2, 2): "XXYY", (3, 1): "XXXY",
}
EUPLOID = ("XX", "XY")
ANEUPLOID = ("XXY", "XYY", "XXX", "X0", "XXYY", "XXXY")
#: how far the doubled ratio may sit from a whole number for each confidence band
HIGH_TOL, MEDIUM_TOL, MOSAIC_FLOOR = 0.20, 0.35, 0.30
MIN_WINDOWS = 8
#: the heterozygous fraction of non-PAR X calls that marks two X copies in a callset (a diploid X; `core.qc.VCF_X_FEMALE_MIN` is the lower edge of the female range)
X_HET_DIPLOID_MIN = 0.20


def _copies(ratio: float) -> tuple[int, float]:
    """(nearest whole copy number, distance of twice the ratio from it)."""
    two = 2.0 * max(ratio, 0.0)
    n = max(round(two), 0)
    return n, abs(two - n)


def _runner_up(ratio: float, chosen: int) -> int:
    two = 2.0 * max(ratio, 0.0)
    return chosen + (1 if two > chosen else -1) if chosen > 0 or two > 0 else 1


def _band(dist: float) -> str:
    return "high" if dist <= HIGH_TOL else "medium" if dist <= MEDIUM_TOL else "low"


def classify(x_ratio: float | None, y_ratio: float | None, *, x_windows: int = 0, y_windows: int = 0, y_no_reads: bool = False,
             x_het_fraction: float | None = None, x_het_called: int = 0) -> dict[str, Any]:
    """The karyotype call from the measured ratios; see the module docstring.

    `y_no_reads` says the Y windows were measured and none held a confidently mapped read (a Y ratio of zero, said as such); `x_het_fraction` and `x_het_called` are the optional callset cross-check on the X copy number."""
    if x_ratio is None:
        return {"karyotype": None, "reason": "the X depth was not measured (no calibrated alignment), so no karyotype is read from depth", "label": None}
    if y_ratio is None and y_no_reads:
        y_ratio = 0.0
    if y_ratio is None:
        return {"karyotype": None, "reason": "the Y depth was not measured, so the X copy number is known but the Y copy number is not", "label": None,
                "x_ratio": round(x_ratio, 3), "x_copies": _copies(x_ratio)[0]}
    nx, dx = _copies(x_ratio)
    ny, dy = _copies(y_ratio)
    dist = max(dx, dy)
    thin = min(x_windows or MIN_WINDOWS, MIN_WINDOWS if y_no_reads else (y_windows or MIN_WINDOWS)) < MIN_WINDOWS
    conf = _band(dist)
    if thin and conf == "high":
        conf = "medium"
    kar = KARYOTYPES.get((nx, ny))
    notes: list[str] = []
    mosaic = dist >= MOSAIC_FLOOR and conf != "high"
    if kar is None:
        # a class outside the table: name the nearest one that exists and say the call is an estimate
        nx2, ny2 = min(max(nx, 1), 3), min(ny, 2)
        kar = KARYOTYPES.get((nx2, ny2), "XX" if ny2 == 0 else "XY")
        conf = "low"
        notes.append(f"the measured copies (X {nx}, Y {ny}) are not a recognized sex-chromosome constitution; the nearest is {kar}")
    corroboration = None
    if x_het_fraction is not None and x_het_called >= 10:
        diploid = x_het_fraction >= X_HET_DIPLOID_MIN
        corroboration = (diploid and nx >= 2) or ((not diploid) and nx == 1)
        notes.append(f"the callset's non-PAR X is {'' if corroboration else 'NOT '}consistent with {nx} X copies ({x_het_fraction:.0%} heterozygous of {x_het_called:,} called)")
        if not corroboration:
            conf = "low" if conf == "medium" else "medium" if conf == "high" else conf
    has_y = ny >= 1
    out: dict[str, Any] = {
        "karyotype": kar, "x_copies": nx, "y_copies": ny, "sex": "male" if has_y else "female", "aneuploid": kar in ANEUPLOID,
        "x_ratio": round(x_ratio, 3), "y_ratio": round(y_ratio, 3), "confidence": conf,
        "windows": {"X": x_windows, "Y": y_windows}, "mosaic_possible": mosaic, "x_het_corroborates": corroboration,
        "label": ESTIMATED,            # a copy number read from depth is an estimate whatever its confidence; the confidence band says how good
    }
    basis = (f"X depth is {x_ratio:.2f} and Y depth {y_ratio:.2f} of the autosomal median (one copy of a chromosome gives 0.50), "
             f"which is {nx} X and {ny} Y {'copies' if (nx != 1 or ny != 1) else 'copy each'}: {kar}"
             f"{' (Y reads absent from every mappable window)' if y_no_reads and y_ratio == 0.0 else ''}.")
    if conf != "high":
        ry = _runner_up(y_ratio if dy >= dx else x_ratio, ny if dy >= dx else nx)
        basis += (f" The ratio sits {dist:.2f} copy from the nearest whole number, so this is an estimate"
                  f" (the next nearest class changes the {'Y' if dy >= dx else 'X'} count to {ry}).")
    if mosaic:
        basis += " A ratio between two whole numbers can also mean mosaicism, a fraction of cells with an extra or missing chromosome; only a karyotype separates the two."
    if thin:
        basis += " Fewer than eight windows were usable, which widens the uncertainty."
    out["basis"] = " ".join([basis] + [n[0].upper() + n[1:] + "." for n in notes])
    return out


def from_calls(y_called: int, y_hom: int, x_called: int, x_het: int) -> dict[str, Any] | None:
    """A weaker estimate from the calls alone (no alignment): Y genotypes called AND a diploid-rate heterozygous non-PAR X read as XXY. None when the calls do not show both signals.

    The same counts `core.qc.sex_from_calls` uses (Y called genotypes, homozygous Y, called non-PAR X, heterozygous non-PAR X). Never above low confidence: heterozygous X calls in a man are also what a mapping artifact makes."""
    y_male = y_hom > 100 or (y_hom >= 20 and y_hom / max(y_called, 1) >= 0.9)
    x_frac = x_het / x_called if x_called else 0.0
    if not (y_male and x_called >= 10 and x_frac >= X_HET_DIPLOID_MIN):
        return None
    return {"karyotype": "XXY", "x_copies": 2, "y_copies": 1, "sex": "male", "aneuploid": True, "confidence": "low", "label": ESTIMATED, "mosaic_possible": False,
            "x_ratio": None, "y_ratio": None, "windows": {"X": 0, "Y": 0}, "x_het_corroborates": True, "source": "calls",
            "basis": (f"Y genotypes are called ({y_called:,}, {y_hom:,} homozygous), which a Y chromosome gives, and {x_het:,} of {x_called:,} non-PAR X calls ({x_frac:.0%}) are heterozygous, "
                      "which a single X does not give: that pattern is what 47,XXY looks like in a callset. It can also come from mis-mapped reads, so this is an estimate until an alignment's depth or a karyotype confirms it.")}


def sex_for_repeats(call: dict[str, Any] | None) -> str | None:
    """The `sex` argument ExpansionHunter takes, which sets the ploidy of the X loci: 'male' for one X copy, 'female' for two or more; None when no call was made."""
    if not call or not call.get("karyotype"):
        return None if not call or not call.get("x_copies") else ("male" if call["x_copies"] == 1 else "female")
    return "male" if call["x_copies"] == 1 else "female"
