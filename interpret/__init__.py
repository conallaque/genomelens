# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Sectioned, batched, resumable local-model interpretation.

The governing rule: deterministic software does the high-volume computation,
and the local model interprets bounded, clinically coherent units. The model
is never asked to scan a genome; it is asked to interpret one small set of
already-normalized candidate findings at a time.

The path this replaces sent every modality's results to one model call in a
single concatenated string, capped by hardcoded slices (`high[:20]`,
`mod[:15]`, ...). Measured: the assembled prompt stayed at a CONSTANT ~727
tokens whether the input held 5 findings or 5,000 -- 4,980 of 5,000 were
discarded, unrecorded, and the declared 12,288-token context was never
approached. The engine here is not primarily about fitting more into a
window; it is about making every candidate reach the model in some batch, or
be accounted for explicitly as failed or unsupported.
"""
