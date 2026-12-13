# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Ancestry and lineage.

    pca            AIM-based population inference (heuristic; the full-PCA path
                   needs a reference panel that is not vendored)
    deep           Neanderthal, ancient populations, the north-south European axis
    archaic_pack   Optional Sprime archaic-segment table (setup.py --archaic) and a person's count at it
    local          Chromosome-painting windows and ancestry-discordant segments
    story          Narrative assembly over the panels above
    y_haplogroup   Paternal lineage: tree walk, branch points, chip gaps
    mt_haplogroup  Maternal lineage: same shape, same evidence reporting

Grouped because ancestry is one subject and it was seven files deep in a flat
root. Does no work at import time.
"""
