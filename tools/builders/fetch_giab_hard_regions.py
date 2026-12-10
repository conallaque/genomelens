#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Install GIAB's low-mappability and segmental-duplication regions for the predictor screen's gnomAD-absence check (RC7 D-A-203).

    python3 -m tools.builders.fetch_giab_hard_regions [--build grch38 grch37] [--from DIR]

Downloads `Union/<build>_alllowmapandsegdupregions.bed.gz` from GIAB genome stratifications v3.6 (NIST, public domain; about 3.5 MB each) into
`reference/giab_strat/`, or copies it from `--from DIR`, and refuses a file whose MD5 is not GIAB's published one (`risk.hard_regions.MD5`).
"""
from __future__ import annotations

import argparse
import hashlib
import shutil
import sys
import urllib.request
from pathlib import Path

from risk import hard_regions as H


def _md5(p: Path) -> str:
    h = hashlib.md5()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch(build: str, src_dir: Path | None = None) -> Path:
    name = H.FILES[build]
    H.MASK_DIR.mkdir(parents=True, exist_ok=True)
    dest = H.MASK_DIR / name
    tmp = dest.with_suffix(".part")
    if src_dir is not None:
        shutil.copyfile(src_dir / name, tmp)
    else:
        url = f"{H.SOURCE_URL}/{build.replace('grch', 'GRCh')}@all/Union/{name}"
        with urllib.request.urlopen(url, timeout=300) as r, open(tmp, "wb") as w:      # a fixed https URL
            shutil.copyfileobj(r, w)
    got = _md5(tmp)
    if got != H.MD5[build]:
        tmp.unlink()
        raise SystemExit(f"{name}: MD5 {got} is not GIAB's {H.MD5[build]}; nothing installed")
    tmp.replace(dest)
    return dest


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--build", nargs="*", default=sorted(H.FILES), choices=sorted(H.FILES))
    ap.add_argument("--from", dest="src", type=Path)
    a = ap.parse_args(argv)
    for b in a.build:
        print(f"{b}: {fetch(b, a.src)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
