# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Actionable-phenotype frequency by gene AND ancestry, from CPIC.

WHY A SINGLE NUMBER CANNOT WORK HERE. `PGX_ECONOMICS` gives TPMT and
NUDT15 an identical parameter vector at prevalence 0.10. That is not a
rounding choice, it is structurally impossible, because the two genes'
ancestry gradients run in OPPOSITE directions:

    NUDT15 intermediate metabolizer   European 0.0136  East Asian 0.1938
    TPMT   intermediate metabolizer   European 0.0873  East Asian 0.0398

NUDT15 rises 14.2-fold from European to East Asian; TPMT FALLS to 0.46
of its European value. A constant that is right for one gene in one
population is therefore wrong for the other gene in that same
population, and no re-tuned scalar fixes it. The correct object is a
gene-by-ancestry matrix.

Against the registered 0.10 specifically: it is within about 15% of
TPMT intermediate in Europeans, Latinos and Sub-Saharan Africans, so as
a TPMT figure for those groups it is a defensible convention. As a
NUDT15 figure it is roughly 7.3x too HIGH in Europeans and about 1.9x
too LOW in East Asians -- wrong in both directions depending on who is
being described.

ABSENT IS NOT ZERO. CPIC publishes no NUDT15 values for Near Eastern,
Sub-Saharan African or African-American/Afro-Caribbean groups. Those
keys are missing here rather than set to 0.0, because a frequency
nobody measured is not a frequency of nothing.

Source: CPIC `gene_result` endpoint, frequency field, version 3.
License NOT VERIFIED -- cpicpgx.org/license requires JavaScript and the
text could not be read. Confirm before redistributing these tables.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.phenotype_frequency` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.phenotype_frequency"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "phenotype_frequency", _sys.modules[__name__])

Ancestry = str

#: CPIC phenotype frequencies. Keys absent where CPIC reports none.
PHENOTYPE_FREQUENCY: dict[str, dict[str, dict[Ancestry, float]]] = {
    "NUDT15": {
        "intermediate_metabolizer": {
            "European": 0.013629507,
            "East Asian": 0.19375925,
            "Latino": 0.11914396,
            "Central/South Asian": 0.12932494,
        },
        "poor_metabolizer": {
            "European": 0.000047192545,
            "East Asian": 0.014580801,
            "Latino": 0.0040474297,
            "Central/South Asian": 0.004896416,
        },
    },
    "TPMT": {
        "intermediate_metabolizer": {
            "European": 0.087302946,
            "East Asian": 0.039815668,
            "Latino": 0.10138224,
            "Sub-Saharan African": 0.10365061,
            "African-American/Afro-Caribbean": 0.069424435,
            "Near Eastern": 0.06641302,
            "Central/South Asian": 0.036385097,
        },
        "poor_metabolizer": {
            "European": 0.0020956735,
            "East Asian": 0.00041297937,
            "Latino": 0.0028794738,
            "Sub-Saharan African": 0.002971174,
            "African-American/Afro-Caribbean": 0.0013917874,
            "Near Eastern": 0.0011826118,
            "Central/South Asian": 0.0003435882,
        },
    },
    # CYP3A5 is reported by its NON-expresser (*3/*3) frequency, and the
    # actionable group is the complement: expressers are the ones whose
    # dose would change. In Europeans that is about 14%, in Sub-Saharan
    # Africans about 73% -- which is exactly the population the one
    # published tacrolimus economic evaluation says evidence is missing
    # for, so the largest actionable group is the least studied.
    "CYP3A5": {
        "poor_metabolizer": {
            "European": 0.857,
            "Near Eastern": 0.771,
            "Latino": 0.684,
            "East Asian": 0.557,
            "Central/South Asian": 0.453,
            "African-American/Afro-Caribbean": 0.299,
            "Sub-Saharan African": 0.271,
        },
    },
}

#: The scalar currently registered for both thiopurine genes.
REGISTERED_THIOPURINE_PREVALENCE = 0.10


def frequency(gene: str, phenotype: str,
              ancestry: Ancestry) -> float | None:
    """Frequency, or None where CPIC reports none. Never 0.0 by default."""
    return PHENOTYPE_FREQUENCY.get(gene, {}).get(phenotype, {}).get(ancestry)


def actionable_frequency(gene: str, ancestry: Ancestry) -> float | None:
    """Fraction whose prescribing would change.

    For CYP3A5 this INVERTS the published figure, because CPIC reports
    non-expressers and the expressers are the actionable group.
    """
    table = PHENOTYPE_FREQUENCY.get(gene, {})
    if gene == "CYP3A5":
        pm = table.get("poor_metabolizer", {}).get(ancestry)
        return None if pm is None else round(1.0 - pm, 6)
    im = table.get("intermediate_metabolizer", {}).get(ancestry)
    pm = table.get("poor_metabolizer", {}).get(ancestry)
    if im is None and pm is None:
        return None
    return round((im or 0.0) + (pm or 0.0), 8)


def ancestry_span(gene: str, phenotype: str) -> tuple[float, float] | None:
    """Lowest and highest published frequency across ancestries."""
    vals = list(PHENOTYPE_FREQUENCY.get(gene, {}).get(phenotype, {}).values())
    return (min(vals), max(vals)) if vals else None


def gradients_are_inverted(gene_a: str, gene_b: str, phenotype: str,
                           low: Ancestry, high: Ancestry) -> bool:
    """True when two genes order two ancestries in opposite directions.

    The formal statement of why one scalar cannot serve both thiopurine
    genes: it is not imprecision, it is a sign disagreement.
    """
    a_lo = frequency(gene_a, phenotype, low)
    a_hi = frequency(gene_a, phenotype, high)
    b_lo = frequency(gene_b, phenotype, low)
    b_hi = frequency(gene_b, phenotype, high)
    if None in (a_lo, a_hi, b_lo, b_hi):
        return False
    return (a_hi > a_lo) != (b_hi > b_lo)


def misfit_against_registered(gene: str, ancestry: Ancestry) -> float | None:
    """How many times the registered 0.10 is off for this gene/ancestry.

    Above 1 means the scalar OVERSTATES the actionable group.
    """
    f = actionable_frequency(gene, ancestry)
    return None if not f else round(REGISTERED_THIOPURINE_PREVALENCE / f, 2)
