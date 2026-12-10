# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No curated locus may disappear from the tier-1 table without an account.

Two gates dropped resolver states silently. The first skipped any locus with
no row, one line before the resolver could speak — which is why installing a
confident-region mask changed nothing in this table, even though the mask had
resolved hundreds of loci. The second accepted only reference blocks, so a
mask-derived homozygous-reference call was discarded too.
"""

import json
import pathlib

import pandas as pd
import pytest

from analyze import tier1_lookup
from core.callable_regions import CallableRegionMask, set_active_mask


@pytest.fixture
def one_entry():
    full = json.loads((pathlib.Path(__file__).resolve().parents[2]
                       / "data" / "snp_database.json").read_text())
    key = next(iter(full))
    return {key: full[key]}


@pytest.fixture
def empty_wgs():
    df = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    df.attrs["genomelens_assay"] = "wgs"
    # The mask backfill reads the genome's build; the coordinate registry
    # is GRCh38-only. These tests exercise the GRCh38 path, so the frame
    # says so rather than relying on the resolver to assume.
    df.attrs["build"] = "grch38"
    return df


@pytest.fixture(autouse=True)
def _no_leaked_mask():
    set_active_mask(None)
    yield
    set_active_mask(None)


def test_without_a_mask_an_absent_locus_stays_absent(one_entry, empty_wgs):
    """Absence is uninformative without a producer vouching for the region."""
    rows, _ = tier1_lookup(empty_wgs, one_entry)
    assert rows == []


def test_a_mask_resolved_locus_reaches_the_table(one_entry, empty_wgs):
    """The defect: these loci were skipped before the resolver ran."""
    set_active_mask(CallableRegionMask.from_intervals(
        [(str(c), 0, 10 ** 9) for c in list(range(1, 23))],
        name="t", assembly="GRCh38"))
    rows, _ = tier1_lookup(empty_wgs, one_entry)
    assert len(rows) == 1
    assert rows[0]["evidence"] == "confident_region"


def test_the_two_hom_ref_sources_are_recorded_separately(one_entry, empty_wgs):
    """A reference block is the caller's statement; a mask is the producer's.
    Same consequence for this table, different authors."""
    set_active_mask(CallableRegionMask.from_intervals(
        [(str(c), 0, 10 ** 9) for c in list(range(1, 23))],
        name="t", assembly="GRCh38"))
    rows, _ = tier1_lookup(empty_wgs, one_entry)
    assert rows[0]["evidence"] != "reference_block"


def test_dropped_states_are_counted_not_discarded():
    """Structural: the drop path must record the state it dropped."""
    src = (pathlib.Path(__file__).resolve().parents[2] / "core" / "tier1.py").read_text()
    assert "_dropped_states" in src
    assert "obs.source_state" in src
    assert "resolved to no usable call" in src, \
        "the counter must be reported, not merely collected"
