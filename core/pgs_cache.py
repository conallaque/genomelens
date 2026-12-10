# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A content-addressed cache of the expanded PGS panel scores, for PUBLIC
inputs only.

Scoring fifteen PGS Catalog panels by coordinate is about six of the eight
minutes a whole-genome run takes, and the result depends only on the input
file, its build, the inferred sex and the scoring code and panel files. A
cohort that is re-run to regenerate its economics therefore repeats the one
step that cannot have changed. This cache lets it reuse the score instead.

It is off unless BOTH environment variables are set, and it never touches an
input that fails the public-data allowlist check:

    GENOMELENS_PGS_CACHE             directory the cached results live in
    GENOMELENS_PGS_CACHE_ALLOWLIST   the public-data allowlist the input
                                     must pass (core.public_allowlist.check)

The key is the SHA-256 of the input bytes, the build, the sex, and a
fingerprint of the code and panel files the score reads, so a change to any
of them misses the cache rather than reusing a stale score.
"""
from __future__ import annotations

import hashlib
import os
import pickle
from pathlib import Path

ENV_DIR = "GENOMELENS_PGS_CACHE"
ENV_ALLOW = "GENOMELENS_PGS_CACHE_ALLOWLIST"
_ROOT = Path(__file__).resolve().parent.parent
#: The source the score is computed by: the panel scorer, the input reader
#: and the parser that builds the dataframe it is handed.
_CODE = ("risk/pgs_catalog.py", "core/genome_input.py", "analyze.py")


def _sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def code_fingerprint(root: Path = _ROOT) -> str:
    """SHA-256 over the scoring code and the panel files' names and sizes."""
    h = hashlib.sha256()
    for rel in _CODE:
        p = root / rel
        h.update(rel.encode())
        h.update(p.read_bytes() if p.exists() else b"<absent>")
    pgs = root / "reference" / "pgs_scores"
    if pgs.exists():
        for f in sorted(pgs.rglob("*")):
            if f.is_file():
                h.update(f"{f.relative_to(pgs)}:{f.stat().st_size}".encode())
    return h.hexdigest()


def cache_path(vcf_path: str | None, build: str | None, sex: str | None,
               log=None) -> Path | None:
    """Where this input's score is cached, or None when caching is off or the
    input is not an allowlisted public file."""
    d, allow = os.environ.get(ENV_DIR), os.environ.get(ENV_ALLOW)
    if not d or not allow or not vcf_path or not build:
        return None
    from core.public_allowlist import check
    ok, why = check([vcf_path], allow)
    if not ok:
        if log:
            log(f"  PGS cache not used: {why}")
        return None
    key = hashlib.sha256("|".join(
        (_sha256_file(vcf_path), str(build).lower(), str(sex or ""),
         code_fingerprint())).encode()).hexdigest()
    return Path(d) / f"{key}.pkl"


def load(path: Path | None):
    if path is None or not path.exists():
        return None
    with open(path, "rb") as f:
        return pickle.load(f)


def store(path: Path | None, result: dict) -> None:
    """Write through the emission boundary. `cache_path` returns a path only
    for an input the public-data allowlist passed, so the artifact is a
    public reference genome's score: no personal content, with that rationale
    recorded in the emission ledger."""
    if path is None:
        return
    from core import artifact_emission as _emit
    _emit.emit_bytes(
        path, pickle.dumps(result, protocol=pickle.HIGHEST_PROTOCOL),
        writer_id="core.pgs_cache.store",
        artifact_kind=_emit.ArtifactKind.ANALYSIS_CACHE,
        sensitivity=_emit.ArtifactSensitivity.NO_PERSONAL_CONTENT,
        rationale=("expanded PGS scores of an input that passed the public-data "
                   "allowlist (core.public_allowlist.check): a public reference "
                   "genome"))
