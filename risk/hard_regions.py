# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Hard-to-map regions of the reference: low mappability and segmental duplications (RC7 D-A-203).

WHY. gnomAD sites files leave out positions that failed QC or that short reads cannot place, and those cluster in segmental duplications and
paralog families. A carried variant with no gnomAD record there is not evidence that the allele is rare: gnomAD may simply have no data. The
predictor screen asks this module before it calls such a variant "not observed in gnomAD".

SOURCE. GIAB genome stratifications v3.6, `Union/<build>_alllowmapandsegdupregions.bed.gz` (all low-mappability and segmental-duplication
regions), https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/ (NIST, public domain). Installed under
`reference/giab_strat/` by `python3 -m tools.builders.fetch_giab_hard_regions`, never in git; each file is checked against GIAB's published MD5.
"""
from __future__ import annotations

import functools
import gzip
from pathlib import Path

from core.paths import reference_dir
from core.variant_norm import bare_chrom

MASK_DIR: Path = reference_dir() / "giab_strat"
SOURCE_URL = "https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6"
FILES = {"grch38": "GRCh38_alllowmapandsegdupregions.bed.gz", "grch37": "GRCh37_alllowmapandsegdupregions.bed.gz"}
#: GIAB's own MD5s (`<build>-genome-stratifications-md5s.txt`, v3.6)
MD5 = {"grch38": "b1b8a7e364aa8bc6b470b3b549e126d6", "grch37": "e5da8059f232365209d2eb9b1ebff05e"}
_ALIASES = {"hg38": "grch38", "grch38": "grch38", "hg19": "grch37", "grch37": "grch37", "b37": "grch37"}


def build_key(build: str) -> str | None:
    return _ALIASES.get(str(build or "").lower())


@functools.lru_cache(maxsize=2)
def _intervals(build: str):
    """{chrom: (starts, ends)} sorted numpy arrays (BED: 0-based start, end exclusive), or None when the mask is not installed."""
    import numpy as np
    key = build_key(build)
    path = MASK_DIR / FILES[key] if key else None
    if path is None or not path.is_file():
        return None
    by: dict[str, list[tuple[int, int]]] = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if not line or line[0] == "#" or line.startswith(("track", "browser")):
                continue
            c, s, e = line.split("\t", 3)[:3]
            by.setdefault(bare_chrom(c), []).append((int(s), int(e)))
    out = {}
    for c, iv in by.items():
        iv.sort()
        out[c] = (np.array([a for a, _ in iv], dtype=np.int64), np.array([b for _, b in iv], dtype=np.int64))
    return out


def in_hard_region(build: str, chrom: str, pos: int) -> bool | None:
    """True when the 1-based position lies in a low-mappability or segmental-duplication region, False when not, None when no mask is installed."""
    iv = _intervals(build)
    if iv is None:
        return None
    got = iv.get(bare_chrom(chrom))
    if got is None:
        return False
    import numpy as np
    starts, ends = got
    i = int(np.searchsorted(starts, pos - 1, side="right")) - 1          # the last interval starting at or before the base
    return bool(i >= 0 and pos - 1 < ends[i])
