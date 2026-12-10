# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The expanded-PGS cache is off by default, refuses any input the public-data
allowlist does not pass, and keys on the input bytes, build, sex and code."""
import json
import os

from core import pgs_cache


def _allowlist(tmp_path, files):
    import hashlib
    entries = {}
    for f in files:
        entries[os.path.basename(f)] = {
            "sha256": hashlib.sha256(open(f, "rb").read()).hexdigest(),
            "path": str(f), "source_url": "https://example.org/public", "license": "CC0",
            "attested_by": "test"}
    doc = {"entries": entries, "public_roots": [str(tmp_path)], "written_by": "test"}
    p = tmp_path / "allow.json"
    p.write_text(json.dumps(doc))
    return str(p)


def test_off_without_both_variables(tmp_path, monkeypatch):
    vcf = tmp_path / "x.vcf.gz"
    vcf.write_bytes(b"public")
    monkeypatch.delenv(pgs_cache.ENV_DIR, raising=False)
    monkeypatch.delenv(pgs_cache.ENV_ALLOW, raising=False)
    assert pgs_cache.cache_path(str(vcf), "grch38", "male") is None
    monkeypatch.setenv(pgs_cache.ENV_DIR, str(tmp_path / "c"))
    assert pgs_cache.cache_path(str(vcf), "grch38", "male") is None


def test_refuses_an_input_the_allowlist_does_not_pass(tmp_path, monkeypatch):
    vcf = tmp_path / "x.vcf.gz"
    vcf.write_bytes(b"public")
    other = tmp_path / "y.vcf.gz"
    other.write_bytes(b"not on the list")
    monkeypatch.setenv(pgs_cache.ENV_DIR, str(tmp_path / "c"))
    monkeypatch.setenv(pgs_cache.ENV_ALLOW, _allowlist(tmp_path, [vcf]))
    said = []
    assert pgs_cache.cache_path(str(other), "grch38", "male", log=said.append) is None
    assert said and "PGS cache not used" in said[0]


def test_round_trip_and_key_changes(tmp_path, monkeypatch):
    vcf = tmp_path / "x.vcf.gz"
    vcf.write_bytes(b"public")
    monkeypatch.setenv(pgs_cache.ENV_DIR, str(tmp_path / "c"))
    monkeypatch.setenv(pgs_cache.ENV_ALLOW, str(tmp_path / "allow.json"))
    import core.public_allowlist as pa
    monkeypatch.setattr(pa, "check", lambda inputs, allow: (True, "allowlisted"))
    p = pgs_cache.cache_path(str(vcf), "grch38", "male")
    assert p is not None and p.parent == tmp_path / "c"
    assert pgs_cache.load(p) is None
    from core import artifact_emission as _emit
    _emit.establish(established_by="test_pgs_cache", private_roots=(tmp_path,))
    try:
        pgs_cache.store(p, {"available": True, "n_panels": 15})
    finally:
        _emit.reset()
    assert pgs_cache.load(p) == {"available": True, "n_panels": 15}
    assert pgs_cache.cache_path(str(vcf), "grch37", "male") != p
    assert pgs_cache.cache_path(str(vcf), "grch38", "female") != p
    vcf.write_bytes(b"public, edited")
    assert pgs_cache.cache_path(str(vcf), "grch38", "male") != p
