# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The held-out split is frozen: the manifest hashes to its committed digest, the rule picks every listed sample, and the truth has not drifted (lane E, T1)."""
import hashlib

from tools.benchmark import public_truth_split as SP


def test_the_manifest_matches_its_committed_hash_and_truth():
    doc = SP.load_manifest()
    assert SP.digest(doc) == SP.SHA_FILE.read_text().strip()
    t = SP.truth_by_sample()
    assert all(t[r["sample"]] == r["truth"] for r in doc["samples"])
    assert all(SP.is_heldout(r["sample"]) for r in doc["samples"]) and len(doc["samples"]) >= 40


def test_the_rule_is_deterministic_and_takes_about_a_third():
    ids = [f"S{i}" for i in range(3000)]
    share = sum(SP.is_heldout(i) for i in ids) / len(ids)
    assert 0.30 < share < 0.37
    assert SP.is_heldout("X") == (int(hashlib.sha256(b"getrm-heldout-v1:X").hexdigest(), 16) % 3 == 0)


def test_a_doctored_manifest_changes_the_hash():
    doc = SP.load_manifest()
    doc["samples"][0]["truth"]["CYP2C19"] = "*17/*17"
    assert SP.digest(doc) != SP.SHA_FILE.read_text().strip()


def test_sealing_is_refused_once_a_manifest_exists():
    assert SP.main(["--seal", "--candidates", "/dev/null"]) == 2
