# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A public dataset's own filename is not automatically ours to republish.

WHAT HAPPENED. `validation/public_pairs_manifest.json` and three validation
records carried a participant's own upload filename (a personal name),
as an Open Humans participant named their upload. Open Humans publishes it, so it is not a
disclosure -- but a repository restating it multiplies the places that string
is indexed, for no benefit anyone can name. `source_url` and `sha256`
identify the file exactly, which is everything a replicator needs.

It got in because a manifest builder copied the upstream filename verbatim,
and it stayed in because I twice asserted no name appeared without looking.
This guard is the part that does the looking.

SCOPE, HONESTLY STATED. This checks the working tree. The string remains in
this repository's git history and removing it from there is a separate
operation on the object store, not something a test can do.
"""
from __future__ import annotations

import pathlib
import subprocess

ROOT = pathlib.Path(__file__).resolve().parents[2]

#: Strings known to have been published by mistake. Narrow and exact on
#: purpose: a heuristic for "looks like a person's name" would fire on
#: gene names, cited authors and every `Bradford` in a protein assay, and a
#: guard that cries wolf gets deleted. New entries go here when found.
KNOWN_PARTICIPANT_STRINGS = (
)


def _tracked_files() -> list[pathlib.Path]:
    out = subprocess.run(["git", "ls-files", "-z"], cwd=ROOT,
                         capture_output=True, text=True, check=True).stdout
    return [ROOT / n for n in out.split("\0") if n]


def test_no_tracked_file_carries_a_known_participant_name():
    here = pathlib.Path(__file__).resolve()
    offenders: list[str] = []
    for path in _tracked_files():
        if path.resolve() == here or not path.is_file():
            continue
        try:
            text = path.read_text(encoding="utf-8", errors="ignore").lower()
        except OSError:
            continue
        for needle in KNOWN_PARTICIPANT_STRINGS:
            if needle in text:
                offenders.append(f"{path.relative_to(ROOT)}: {needle!r}")
    assert not offenders, (
        "a participant's own upload filename is back in the tracked tree; "
        "reference the Open Humans datafile id and SHA-256 instead:\n  "
        + "\n  ".join(offenders))


def test_the_manifest_still_identifies_the_file_it_stopped_naming():
    """Removing the name must not have removed the reproducibility.

    If the substitution had dropped the URL or the digest, the manifest
    would be private AND useless, which is not the trade being made.
    """
    import json
    manifest = json.loads(
        (ROOT / "validation/public_pairs_manifest.json").read_text())
    pairs = manifest.get("pairs") or manifest.get("samples") or []
    assert pairs, "vacuous: the manifest lists no pairs"
    for pair in pairs:
        blood = pair.get("bloodwork") or {}
        if not blood:
            continue
        assert blood.get("source_url"), f"{pair.get('sample_id')}: no source_url"
        assert len(blood.get("sha256", "")) == 64, (
            f"{pair.get('sample_id')}: no usable digest")
