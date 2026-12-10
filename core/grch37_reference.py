# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The reference base of a curated single-nucleotide locus on GRCh37, where it is known (RC9, 2026-12-04, ledger E-716).

Layer: core. The program holds each locus's reference base from its GRCh38 table. A GRCh37 input's homozygous-reference blocks mean the GRCh37 assembly's base, which differs at 12 curated sites (factor V Leiden, rs6025, among them: GRCh37 carries
the Leiden base T where GRCh38 carries C). `data/grch37_reference_bases.json` (built by `tools/builders/build_grch37_curated_reference_bases.py` from hs37d5.fa) says, for each site it covers, whether the base is the same or what the GRCh37 base is. A rsID not in
it has no known GRCh37 reference base here, and the caller resolves nothing at it: the base is never inferred from the other build. A key that is not an rsID (a positional marker such as `Y:2744386`) is left as recorded.
"""
from __future__ import annotations

import json
import re
from functools import cache
from pathlib import Path

_RSID = re.compile(r"^rs\d+$")
DATA = Path(__file__).resolve().parents[1] / "data" / "grch37_reference_bases.json"


@cache
def _doc() -> dict:
    try:
        d = json.loads(DATA.read_text())
    except (OSError, ValueError):
        return {"same": frozenset(), "differs": {}}
    return {"same": frozenset(d.get("same_as_grch38") or ()), "differs": {k: str(v["ref_grch37"]).upper() for k, v in (d.get("differs") or {}).items()}}


def reference_base(rsid: str, grch38_ref: str | None) -> str | None:
    """The GRCh37 reference base of `rsid`: its GRCh37 base where the assemblies differ, the table's own base where they agree, else None (unknown, so nothing is resolved)."""
    if not _RSID.match(str(rsid)):
        return grch38_ref                      # a positional marker key (`Y:2744386`) is keyed by its own build's coordinate, so its recorded base is already that build's, not the table's
    d = _doc()
    if rsid in d["differs"]:
        return d["differs"][rsid]
    if rsid in d["same"] and grch38_ref:
        return str(grch38_ref).upper()
    return None
