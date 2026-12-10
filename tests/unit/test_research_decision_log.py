# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Phase 39: every substantial change carries its reasoning.

The schema is the point. A log that records only the decision teaches
nothing; the fields that make it useful are what was believed BEFORE, what
was CONSIDERED, what CONFLICTED, and what was REJECTED -- because those are
what a future reader needs to reopen a question honestly.

Entries where a prior conclusion of mine was wrong are kept with the error
stated rather than rewritten. A log that only records successes hides the
mechanism by which the failures happened, which is the part worth keeping.
"""

import json
import pathlib

import pytest

_LOG = json.loads(
    (pathlib.Path(__file__).resolve().parents[2]
     / "docs/evidence/RESEARCH-DECISION-LOG.json").read_text())
_ENTRIES = _LOG["entries"]

_REQUIRED = ("question", "old_implementation", "sources_considered",
             "evidence", "conflicts", "decision", "why",
             "alternatives_rejected", "license_status", "tests_added")


def test_the_log_is_not_empty():
    assert len(_ENTRIES) >= 10


@pytest.mark.parametrize("field", _REQUIRED)
def test_every_entry_carries_every_required_field(field):
    missing = [e["id"] for e in _ENTRIES if not e.get(field)]
    assert not missing, f"{field} missing from: {missing}"


@pytest.mark.parametrize("entry", _ENTRIES, ids=[e["id"] for e in _ENTRIES])
def test_every_entry_names_what_it_rejected(entry):
    """The field that separates a decision from a preference. An entry with
    no rejected alternative usually means none was considered."""
    assert len(entry["alternatives_rejected"]) > 25, entry["id"]


@pytest.mark.parametrize("entry", _ENTRIES, ids=[e["id"] for e in _ENTRIES])
def test_every_entry_cites_something_it_consulted(entry):
    assert entry["sources_considered"], entry["id"]


def test_the_log_records_conclusions_that_were_wrong():
    """The HFE course length was recorded as not existing and it existed.
    Keeping that entry is the test: a log rewritten to look correct in
    hindsight is a worse artifact than no log."""
    hfe = next(e for e in _ENTRIES if e["id"] == "hfe-course-length")
    assert "wrong" in hfe["conflicts"].lower()
    assert "PMID 26380265" in hfe["evidence"]


def test_entries_record_where_a_single_source_would_have_misled():
    """ExpansionHunter is Apache at every tag and PolyForm on master, so
    either source alone gives the wrong answer. That is the reasoning worth
    preserving, not the conclusion."""
    eh = next(e for e in _ENTRIES if e["id"] == "expansionhunter-licence")
    assert "search summary" in eh["conflicts"]
    assert "master" in eh["conflicts"]


def test_two_licence_entries_reach_opposite_conclusions():
    """ClinPGx forbids commercial sale; IPD-IMGT/HLA permits it. Recording
    both stops either being generalized into a rule."""
    clin = next(e for e in _ENTRIES if e["id"] == "clinpgx-licence")
    ipd = next(e for e in _ENTRIES if e["id"] == "ipd-imgt-licence")
    assert "forbidden" in clin["license_status"].lower()
    assert "permitted" in ipd["evidence"].lower()


def test_every_entry_names_the_tests_that_hold_it():
    """A decision with no test is a comment."""
    for e in _ENTRIES:
        assert e["tests_added"], e["id"]


def test_entry_ids_are_unique():
    ids = [e["id"] for e in _ENTRIES]
    assert len(ids) == len(set(ids))
