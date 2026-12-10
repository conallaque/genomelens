# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ledger must not be able to certify rows the engine never emits."""

from collections import Counter

from econ.finding_disposition import accounting, disposition_for
from econ.validation_ledger import (CERTIFICATES, Certification, audit,
                                    certified_rows, total_rows)
from tests.unit.test_finding_disposition_accounting import _RESULTS


def test_the_ledger_reconciles_against_the_live_engine():
    """THE GUARD THAT MAKES CERTIFICATION MEAN ANYTHING.

    A hand-written ledger claiming 36 of 36 is worth nothing on its own.
    This pins it to what the engine actually produces, disposition by
    disposition, so the ledger cannot drift from the system it
    describes or certify rows that do not exist.
    """
    live = Counter(disposition_for(r).value.upper() for r in _RESULTS)
    claimed = Counter()
    for c in CERTIFICATES:
        claimed[c.disposition] += c.rows
    assert dict(claimed) == dict(live), (
        f"ledger claims {dict(claimed)} against live {dict(live)}")


def test_every_row_is_certified():
    a = audit()
    assert a["total_rows"] == 40 == total_rows()  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)
    assert a["certified"] == 40 == certified_rows()  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)
    assert a["assigned_only"] == 0
    assert a["certification_rate"] == "40/40"  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)
    assert accounting(_RESULTS)["total_findings"] == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)


def test_certification_requires_a_source_not_an_assertion():
    """A disposition checked against a primary source and one merely
    assigned look identical without this. Each certificate must name
    what it was verified against."""
    for c in CERTIFICATES:
        assert c.certification is Certification.CERTIFIED
        assert len(c.verified_against) > 80, c.group
        assert c.terminal_because


def test_certified_does_not_mean_favourable():
    """A row certified as refused is as validated as one certified as
    valued. The question is whether the reason survives the source."""
    outcomes = {c.disposition for c in CERTIFICATES}
    assert "REFUSED_OR_ERROR" in outcomes
    assert "EVIDENCE_GAP" in outcomes
    assert all(c.certification.is_trustworthy for c in CERTIFICATES)


def test_validated_is_not_monetized():
    """36 of 36 certified while 2 of 8 pathways carry a value. Letting
    the first imply the second is the error this separation prevents."""
    from econ.monetization import audit as mon_audit
    assert audit()["validated_does_not_mean_monetized"]
    assert mon_audit()["defensibly_monetized_pathways"] == 2
    assert certified_rows() == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)


def test_closable_rows_name_what_would_close_them():
    """A terminal state is only honest if it says whether anything could
    change it, and what."""
    a = audit()
    assert a["rows_whose_state_could_change"] == 31  # B17's two tricyclic rows (batch 2) name what would change them: was 29; DPYD production row 2026-10-15: was 27
    assert a["rows_terminal_regardless"] == 9
    for c in CERTIFICATES:
        if c.what_would_change_it:
            assert len(c.what_would_change_it) > 15
