# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which mtDNA nodes need a marker of their own, and which one a marker rules out (D17 and D18, 2026-11-24).

Layer: L1 ancestry data, imported by `ancestry/mt_haplogroup.py`, which still exposes both names. It holds no logic and imports nothing; it
was split out of that module when D18's rules took it past the 1,500-line ratchet (batch 1). The rules are measured on public data by
`tools/benchmark/validate_mt_panel.py` (`docs/evidence/MT-PANEL-CHECK.json`) and a test holds each to that file.
"""
from __future__ import annotations

# A node is normally confirmed by any one of its markers. For these nodes one marker is also carried by an unrelated lineage, so it cannot
# confirm the node alone, and the node needs the named marker (D17, 2026-11-24). M: T489C is carried outside M too (by 52 of 1,901 founders outside M
# among 2,495 public 1000 Genomes founders, 50 of them J, with the ancestral C at 10400), so a J lineage was called M on 489C alone. C10400T is M's
# own: all 594 M-lineage founders carry it and none of the 1,901 others do. `tools/benchmark/validate_mt_panel.py` measures this on public data
# (`docs/evidence/MT-PANEL-CHECK.json`, "required_markers"), and a test holds this rule to that file.
#
# R (D18, 2026-11-24): the same pattern. R had two markers, C12705T and T16223C, and either confirmed it. T16223C is carried outside R by 29 of 1,488
# founders (13 of them African L lineages); C12705T by 1 of 1,488 outside and 1,005 of the 1,007 R-clade founders. So R needs C12705T, and an African
# L lineage with 16223C and the ancestral 12705T was called R.
NODE_REQUIRES: dict[str, tuple[str, ...]] = {"M": ("C10400T",), "R": ("C12705T",)}

# A node is excluded when one of these markers reads derived (D18, 2026-11-24). X and W each rest on ONE marker (T6221C, G8994A) that the African L trunk
# carries too, so no second marker of their own can be required. What separates them in the public data is A10398G, which the L trunk carries
# (667 of 675 L founders) and the X and W lineages do not (0 of 10 X founders, 0 of 25 W founders). 101 L founders were called X and 4 W from one marker
# each. This is an empirical separator measured on 35 X and W founders, so it can miss an X or W lineage that carries 10398G; it must never be applied to
# J, JT or R, which carry 10398G themselves (a test pins that). `docs/evidence/MT-PANEL-CHECK.json` ("exclusion_markers") holds the counts.
NODE_EXCLUDED_BY: dict[str, tuple[str, ...]] = {"X": ("A10398G",), "W": ("A10398G",)}
