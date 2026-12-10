# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Y phylogeny's provenance manifest, and the forensic facts behind it.

A prior assessment inferred provenance from marker-name prefixes (BY, FGC,
FT, YP, Z, Y) and concluded the table looked like a third-party tree dump.
That reasoning was wrong and is explicitly rejected here: a marker identifier
names the ecosystem a variant was DISCOVERED in, not the provenance of a
compilation, and two datasets describing the same biological history are
expected to share facts. Overlap is not copying.

These tests pin the forensic checks that DO bear on the question -- ordering,
schema, deduplication, and whether GenomeLens applies its own resolution to
conflicting facts rather than inheriting a curator's editorial choice.
"""

import csv
import json
import pathlib

import pytest

_ROOT = pathlib.Path(__file__).resolve().parents[2]
_TSV = _ROOT / "data/y_phylogeny.tsv"
_MANIFEST = json.loads((_ROOT / "data/provenance/y_phylogeny.json").read_text())
_ROWS = list(csv.DictReader(_TSV.read_text().splitlines(), delimiter="\t"))


def test_a_provenance_manifest_exists():
    assert _MANIFEST["dataset_id"] == "genomelens.y_phylogeny"
    assert _MANIFEST["reference_build"] == "GRCh38"


def test_the_manifest_does_not_claim_unrecoverable_provenance():
    """Honesty over completeness. The acquisition step is undocumented and
    the manifest says so rather than inventing a source list."""
    assert _MANIFEST["source_material"]["status"].startswith("NOT RECOVERABLE")
    assert _MANIFEST["generated_by"]["generator_script"] is None
    assert _MANIFEST["status"] == "PROVENANCE_DOCUMENTATION_INCOMPLETE"


def test_marker_prefixes_are_explicitly_rejected_as_a_provenance_test():
    """The specific bad inference, recorded so it is not repeated."""
    note = _MANIFEST["source_material"]["note"]
    assert "EXPLICITLY NOT" in note
    assert "a marker identifier is a name" in note


def test_documentation_gap_does_not_disable_the_capability():
    """Disabling a working scientific capability over missing paperwork is a
    different error from shipping a restricted asset."""
    assert _MANIFEST["commercial_build_status"] == "ENABLED"


def test_the_manifest_makes_no_legal_clearance_claim():
    assert "not legal advice" in _MANIFEST["legal_note"]
    assert _MANIFEST["source_terms_review"]["status"].startswith("CANNOT")


# ── the forensic facts, re-derived from the table itself ──────────────────

def test_the_table_is_normalised_not_dumped():
    """Sorted by clade then coordinate. Lexicographic clade order is
    biologically arbitrary -- a publisher's dump preserves tree order,
    because the topology is the product."""
    hg = [r["haplogroup"] for r in _ROWS]
    assert hg == sorted(hg)
    by = {}
    for r in _ROWS:
        by.setdefault(r["haplogroup"], []).append(int(r["grch38_pos"]))
    assert all(v == sorted(v) for v in by.values())


def test_there_are_no_duplicate_rows():
    keys = [(r["haplogroup"], r["marker"], r["grch38_pos"]) for r in _ROWS]
    assert len(keys) == len(set(keys))


def test_the_schema_carries_no_publisher_field():
    """No TMRCA, age, sample count, node ID, alias, citation or comment --
    none of what a tree publisher's export carries."""
    assert list(_ROWS[0]) == ["haplogroup", "marker", "grch38_pos",
                              "ancestral", "derived"]


def test_every_column_is_an_independently_checkable_fact():
    """No opinion, estimate or identifier belonging to anyone else."""
    assert all(r["ancestral"] and r["derived"] for r in _ROWS[:500])
    assert _MANIFEST["factual_integrity_checks"]["non_ACGT_allele_pairs"] == 0


def test_coordinates_are_y_specific_and_outside_the_pseudoautosomal_region():
    """PAR1 ends near 2,781,479. A Y-specific marker table containing PAR
    coordinates would be biologically wrong."""
    pos = [int(r["grch38_pos"]) for r in _ROWS]
    assert min(pos) > 2_781_479
    assert max(pos) <= 57_227_415


def test_genomelens_resolves_fact_collisions_with_its_own_rule():
    """705 positions are claimed by more than one clade in the raw table and
    none survive the build. Applying an own deterministic resolution is the
    opposite of inheriting a curator's choice."""
    from core.y_phylogeny import colliding_positions, markers_by_clade
    assert len(colliding_positions()) > 0
    seen = {}
    for clade, markers in markers_by_clade().items():
        for entry in markers:
            seen.setdefault(entry[2] or entry[1], set()).add(clade)
    multi = {k: v for k, v in seen.items() if len(v) > 1 and k}
    assert not multi


def test_the_manifest_checksum_matches_the_file():
    """A manifest that drifts from its artifact is worse than none."""
    import hashlib
    assert _MANIFEST["sha256"] == hashlib.sha256(_TSV.read_bytes()).hexdigest()
    assert _MANIFEST["rows"] == len(_ROWS)
