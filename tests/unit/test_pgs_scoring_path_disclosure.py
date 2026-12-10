# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Which method scored a polygenic panel must survive the run.

The coordinate join is wrapped in a broad `except Exception` that falls back
to the rsID path built for arrays. That fallback is a materially weaker
method — it scores a whole-genome callset as though it were a chip — and the
only trace was a console warning. The result itself recorded nothing, so a
reader could not distinguish a full coordinate join from a silent reversion.
"""

import inspect
import pathlib

import pytest

import risk.pgs_catalog as pgs


def test_the_result_records_which_method_scored_it():
    src = inspect.getsource(pgs)
    assert '"scoring_path"' in src, \
        "each panel must record whether it was scored by coordinate or rsID"


def test_the_fallback_reason_is_preserved_not_only_logged():
    src = inspect.getsource(pgs)
    assert "coord_fallback_reason" in src
    assert '"scoring_path_reason"' in src, \
        "the reason a genome fell back must persist on the result"


def test_the_fallback_reason_comes_from_the_caught_exception():
    """It must carry what actually failed, not a generic placeholder.

    Asserted on the binding rather than on proximity in the source: the
    explanatory comment sits between the log line and the assignment, so a
    character-window test measures comment length rather than correctness.
    """
    src = inspect.getsource(pgs)
    assert "coord_fallback_reason = str(e)" in src, \
        "the fallback reason must be taken from the caught exception"


def test_both_paths_are_representable():
    """Anti-vacuity: the disclosure must be able to say 'coordinate' too."""
    src = inspect.getsource(pgs)
    assert '"coordinate" if _by_coord else "rsid"' in src
