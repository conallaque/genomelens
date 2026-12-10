# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The curated clinical layer on block-compressed input, and the guard that
stops it inventing a disease.

Reading reference blocks is what makes 210 curated loci reachable on a whole
genome instead of only the handful a VCF spells out. It is also the single
change most able to cause harm, because some curated rows store a risk allele
that EQUALS the GRCh38 reference base.

`risk_copies` counts the risk allele inside a genotype. A block asserts
hom-reference, so without a guard every one of those rows fires on essentially
every whole genome -- reporting two pathogenic copies of a Lynch-syndrome
variant on an ordinary person.

WHY THE HAZARD LIST IS COMPUTED AND NOT WRITTEN DOWN. It used to be the literal
tuple (rs1800546, rs63750449, rs80338686). On 2026-09-18 rs1800546 was corrected
to its ClinVar ALT, and four tests in this file broke -- not because the guard
regressed, but because they were keyed to a defect that no longer existed. A
test that fails when the bug it guards is FIXED is pointing at the wrong thing.
So the list is now derived from the database, and shrinks as rows are repaired.

Deriving it introduces the opposite risk: when the last hazardous row is fixed
the parametrized cases below vanish and take their coverage with them. So the
guard is ALSO proved against a synthetic row that is hazardous by construction,
in `test_the_guard_refuses_a_synthetic_reference_risk_allele`. That one cannot
go quiet, and it is what keeps this file honest once the real rows are gone.
"""
from __future__ import annotations

import json
import pathlib

import pandas as pd
import pytest

import analyze as A
from analyze import curated_row_is_orientable, tier1_lookup
from core.rsid_coordinates import lookup

#: The rows the guard actually refuses right now, computed from the database.
#: Empty is a legitimate end state, not a failure -- see the module docstring.
def _live_hazard() -> tuple:
    import json as _json
    import pathlib as _pl
    db = _json.loads(
        (_pl.Path(__file__).resolve().parents[2] / "data" / "snp_database.json")
        .read_text())
    return tuple(sorted(
        rs for rs, e in db.items()
        if not curated_row_is_orientable(
            rs, e.get("risk_allele", ""), e.get("category", ""))[0]))


HAZARD = _live_hazard()

#: What the tuple held before it was computed, kept so the history is legible.
#: rs1800546 was corrected to ALT G on 2026-09-18; the other two are open
#: clinical questions recorded in tests/unit/test_hereditary_condition_
#: determinism.py, where neither has an allele fix that ClinVar supports.
HAZARD_AS_ORIGINALLY_WRITTEN = ("rs1800546", "rs63750449", "rs80338686")

#: Not new rows: rows that stored the reference base all along but had no GRCh38 coordinate, so the guard could not
#: see them until the curated database's rsIDs joined the coordinate builder's demand (2026-11-10). HTT rs362331, the one
#: such row, was refused on every file type, as the guard intends, until the author retired it on 2026-11-30 (Huntington
#: disease is read from the CAG repeat by the repeat scan).
SURFACED_BY_PLACEMENT: tuple[str, ...] = ()


@pytest.fixture(scope="module")
def db() -> dict:
    return json.loads(
        (pathlib.Path(__file__).resolve().parents[2] / "data" / "snp_database.json")
        .read_text())


def _block_frame(rsids) -> pd.DataFrame:
    """Hom-reference inside a gVCF reference block at every locus."""
    rows = []
    for rs in rsids:
        c = lookup(rs)
        if c is None:
            continue
        rows.append({"rsid": rs, "chrom": c.chrom, "pos": c.pos, "genotype": None,
                     "alt_dosage": 0, "source": "wgs_refblock", "depth": 30})
    return pd.DataFrame(rows).set_index("rsid")


# ── the layer actually reaches block-resolved loci now ──────────────────────

def test_reference_blocks_make_curated_loci_reachable(db) -> None:
    frame = _block_frame(db.keys())
    assert len(frame) > 100, "fixture resolved too few loci to prove anything"
    results, _ = tier1_lookup(frame, db)
    by_block = [r for r in results if r.get("evidence") == "reference_block"]
    assert len(by_block) > 100, (
        f"only {len(by_block)} curated loci resolved through reference blocks; "
        f"the deterministic clinical layer is still reading explicit rows only"
    )


def test_a_whole_genome_of_reference_produces_no_rare_pathogenic_finding(db) -> None:
    """THE DISCRIMINATING CHECK. Not "it did not crash" -- zero findings in
    the categories that claim a rare pathogenic variant.

    Scoped to those categories deliberately. A reference genome SHOULD carry
    reference alleles at common trait loci, and where the more common form
    is the one a panel calls "risk" -- PPARG Pro12Ala, FADS1, KCNJ11 -- two
    copies is the correct answer, not a bug. What must never happen is a
    reference genome reading as affected for hereditary fructose
    intolerance, Lynch syndrome or biotinidase deficiency.
    """
    results, _ = tier1_lookup(_block_frame(db.keys()), db)
    assert len(results) > 100, "fixture scored too few rows to prove anything"
    # `risk_copies` is None for an insertion/deletion marker, which means the
    # locus could not be counted from an allele string -- not that it was
    # counted and found clear. None is therefore not a claim of affectedness
    # and must not be compared numerically; the previous `> 0` raised on it.
    critical = [r for r in results
                if (r["risk_copies"] or 0) > 0
                and r["category"] in A.REF_ORIENTATION_CRITICAL_CATEGORIES]

    # And the unassessable rows must be visible as unassessable, not silently
    # absent: that distinction is the whole point of the change above.
    indeterminate = [r for r in results if r["risk_copies"] is None and not r.get("risk_copies_estimated")]
    # A row whose strand tier 1 could not confirm carries an expected count instead (E-182): never in a category that claims a rare pathogenic variant on a reference genome.
    estimated = [r for r in results if r.get("risk_copies_estimated")]
    assert all(r["strand_estimate"]["flag"].startswith(("estimated: ", "calculated: ")) for r in estimated)
    assert not [r for r in estimated if r["expected_risk_copies"] > 0 and r["category"] in A.REF_ORIENTATION_CRITICAL_CATEGORIES]
    assert all(r.get("unresolved") for r in indeterminate), (
        "an uncountable locus must be marked unresolved, not left looking clear")
    assert not critical, (
        "a genome that is homozygous-reference everywhere reported "
        + ", ".join(f"{r['rsid']} ({r['gene']}) x{r['risk_copies']}"
                    for r in critical[:8])
    )


def test_the_hereditary_category_is_actually_exercised(db) -> None:
    """Non-vacuity for the check above: the fixture must really contain
    hereditary-condition rows, or "no critical findings" proves nothing."""
    results, _ = tier1_lookup(_block_frame(db.keys()), db)
    hereditary = [r for r in results
                  if r["category"] in A.REF_ORIENTATION_CRITICAL_CATEGORIES]
    assert len(hereditary) >= 3, (
        f"only {len(hereditary)} hereditary-condition rows reached scoring"
    )


# ── the guard ───────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rsid", HAZARD)
def test_a_risk_allele_equal_to_the_reference_is_refused(rsid, db) -> None:
    entry = db.get(rsid)
    if entry is None:
        pytest.skip(f"{rsid} not in the curated database")
    coord = lookup(rsid)
    assert coord and entry["risk_allele"].upper() == (coord.ref or "").upper(), (
        f"{rsid} no longer stores the reference base; this test is stale"
    )
    ok, reason = curated_row_is_orientable(rsid, entry["risk_allele"],
                                           entry.get("category", ""))
    assert not ok and "reference base" in reason


@pytest.mark.parametrize("rsid", HAZARD)
def test_a_refused_row_is_returned_flagged_not_silently_dropped(rsid, db) -> None:
    """Dropping it would read as "checked, nothing found" -- a false
    reassurance about a locus GenomeLens cannot interpret."""
    entry = db.get(rsid)
    if entry is None:
        pytest.skip(f"{rsid} not in the curated database")
    results, _ = tier1_lookup(_block_frame([rsid]), {rsid: entry})
    assert len(results) == 1, f"{rsid} was dropped instead of flagged"
    row = results[0]
    assert row["risk_copies"] == 0
    assert row["unresolved"] is True
    assert row["unresolved_reason"]


def test_the_guard_is_scoped_and_does_not_delete_common_trait_rows(db) -> None:
    """76 of 295 registry-mapped rows store a risk allele equal to the
    reference, and for common traits that is correct -- lactase
    non-persistence really is the reference state. The guard must refuse the
    rare-pathogenic rows only."""
    refused = [rs for rs, e in db.items()
               if not curated_row_is_orientable(rs, e.get("risk_allele", ""),
                                                e.get("category", ""))[0]]
    assert set(refused) == set(HAZARD), f"guard scope drifted: {sorted(refused)}"
    known = set(HAZARD_AS_ORIGINALLY_WRITTEN) | set(SURFACED_BY_PLACEMENT)
    assert set(HAZARD) <= known, (
        f"a NEW row now stores the reference base as its risk allele: "
        f"{sorted(set(HAZARD) - known)}")
    for rs in ("rs4988235", "rs1426654", "rs12913832"):
        if rs in db:
            ok, _ = curated_row_is_orientable(rs, db[rs]["risk_allele"],
                                              db[rs].get("category", ""))
            assert ok, f"{rs} is a common trait variant and must not be refused"


# ── §17 mutation / negative control ─────────────────────────────────────────

def test_synthesising_refref_into_the_frame_would_be_caught(db) -> None:
    """MUTATION TEST. `core/genome_input.py` deliberately leaves
    `genotype=None` on a reference-block row rather than writing the
    reference base twice. This reproduces the naive alternative and proves
    the suite would notice: with REF/REF written into the frame, a curated
    row whose risk allele equals the reference reads as homozygous affected.

    Behavioral, not a source-text scan -- it builds the bad frame and reads
    the resulting call.
    """
    # Synthesized rather than borrowed from the database. Keying this to a
    # live defective row meant the mutation test stopped running the moment
    # that row was repaired, which is precisely backwards: the protection it
    # measures matters MORE once no real row exercises it.
    rsid = "rs1800546"
    coord = lookup(rsid)
    ref = (coord.ref or "").upper()
    assert len(ref) == 1
    entry = dict(db[rsid])
    entry["risk_allele"] = ref          # the defect, reconstructed on purpose

    # The naive synthesis: REF written twice into the genotype column.
    mutated = pd.DataFrame([{
        "rsid": rsid, "chrom": coord.chrom, "pos": coord.pos,
        "genotype": ref * 2, "alt_dosage": 0, "source": "wgs_refblock",
        "depth": 30}]).set_index("rsid")

    # Without the orientation guard, that frame is read as affected.
    unguarded = mutated.loc[rsid, "genotype"].count(entry["risk_allele"].upper())
    assert unguarded == 2, (
        "the mutation no longer reproduces the false-affected call, so this "
        "test is not measuring the protection it claims to"
    )

    # With the guard in place, the pipeline refuses to score it.
    results, _ = tier1_lookup(mutated, {rsid: entry})
    assert results and results[0]["risk_copies"] == 0, (
        f"{rsid} reported {results[0]['risk_copies'] if results else '?'} "
        f"pathogenic copies from a synthesized REF/REF genotype"
    )
    assert results[0]["unresolved"] is True


def test_the_guard_refuses_a_synthetic_reference_risk_allele(db) -> None:
    """The guard, proved without borrowing a real defect.

    Every other assertion about refusal in this file is parametrized over rows
    that happen to be broken today. When the last one is repaired those cases
    disappear and the file would still pass while testing nothing. This builds
    a hazardous row from a healthy one and checks the whole path: the guard
    refuses it, the refusal names the reason, and the pipeline returns it
    flagged rather than dropping it into silence.
    """
    rsid = "rs1800546"
    entry = dict(db[rsid])
    assert entry["category"] in A.REF_ORIENTATION_CRITICAL_CATEGORIES
    ref = (lookup(rsid).ref or "").upper()
    assert len(ref) == 1

    ok, _ = curated_row_is_orientable(rsid, entry["risk_allele"],
                                      entry["category"])
    assert ok, "the real row is healthy, so the synthetic one below is the test"

    entry["risk_allele"] = ref
    ok, reason = curated_row_is_orientable(rsid, ref, entry["category"])
    assert not ok and "reference base" in reason

    results, _ = tier1_lookup(_block_frame([rsid]), {rsid: entry})
    assert len(results) == 1, "a refused row must be flagged, never dropped"
    assert results[0]["risk_copies"] == 0
    assert results[0]["unresolved"] is True
    assert results[0]["unresolved_reason"]
