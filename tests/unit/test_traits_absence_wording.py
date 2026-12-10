# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A sequenced locus was not "not tested".

"Not tested" is accurate for an array, where the position has no probe. On a
whole-genome callset it is false: the locus was sequenced and the gap is ours
-- an unvalidated coordinate, an undefined rule, or a variant class the
evidence cannot speak to. Blaming the genome for our limit is the same defect
`wellness/supplements.py` documents and guards against.
"""

import pandas as pd
import pytest

from risk.traits import _not_called, predict_traits


def _frame(kind):
    df = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    df.attrs["genomelens_assay"] = kind
    return df


def test_a_sequenced_locus_is_not_called_not_tested():
    assert _not_called(_frame("wgs")) == "Not evaluated"


def test_an_array_locus_without_a_probe_is_not_tested():
    """Anti-vacuity: the array wording is correct and must survive."""
    assert _not_called(_frame("array")) == "Not tested"


def test_the_label_is_decided_from_the_typed_assay_not_prose():
    """Rewording a basis string must not silently flip the classification."""
    import inspect
    src = inspect.getsource(_not_called)
    assert "assay_of" in src


def test_no_wgs_trait_row_claims_the_locus_was_not_tested():
    """The end-to-end invariant: run every trait rule on an empty WGS frame
    and assert none of them blames the assay."""
    out = predict_traits(_frame("wgs"))
    rows = (out or {}).get("predictions", [])
    assert rows, "fixture check: the trait panel produced no rows"
    offenders = [r.get("trait") for r in rows
                 if str(r.get("result", "")).strip().lower() == "not tested"]
    assert not offenders, f"these claim 'Not tested' on sequence input: {offenders}"


def test_an_array_run_still_says_not_tested():
    """Anti-vacuity for the end-to-end case."""
    out = predict_traits(_frame("array"))
    rows = (out or {}).get("predictions", [])
    assert any(str(r.get("result", "")).strip().lower() == "not tested"
               for r in rows), "the array wording disappeared entirely"
