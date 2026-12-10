# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The mtDNA marker registry must agree with the rCRS sequence, or refuse.

THE DEFECT THIS REPLACES. Four markers declared allele pairs that do not occur
at their stated rCRS position, so those branches could never match a real
genome. And `A11251G` was assigned to haplogroup T when PhyloTree defines it
for JT -- while the module carried no T-defining marker at all, making
haplogroup T unreachable by construction.
"""

from __future__ import annotations

import csv

import pytest

from core import mt_markers as mm
from core.mt_reference import reference_base


@pytest.fixture(autouse=True)
def _fresh():
    mm.load.cache_clear()


def test_the_registry_is_not_empty():
    assert len(mm.load()) >= 12


def test_every_declared_reference_base_matches_the_fetched_sequence():
    """The registry's ancestral side is checked against NCBI's rCRS, not
    trusted. This is what makes the table an asset rather than a claim."""
    for m in mm.load():
        actual = reference_base(m.pos)
        if actual is None:
            continue
        assert actual == m.rcrs_base, (
            f"{m.marker}: registry says rCRS {m.rcrs_base} at {m.pos}, "
            f"sequence has {actual}")


def test_a_marker_contradicting_the_rcrs_is_refused_not_used(tmp_path,
                                                             monkeypatch):
    """Fail closed. A marker whose reference base is wrong cannot match any
    genome, so using it silently removes a branch from reach."""
    bad = tmp_path / "markers.tsv"
    rows = list(csv.DictReader(open(mm.TABLE), delimiter="\t"))
    hdr = list(rows[0].keys())
    rows[0]["rcrs_base"] = {"A": "T", "T": "A", "C": "G", "G": "C"}[rows[0]["rcrs_base"]]
    with open(bad, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    monkeypatch.setattr(mm, "TABLE", bad)
    mm.load.cache_clear()
    refused = mm.refused()
    assert refused, "a contradicting marker was accepted"
    assert refused[0].status == mm.REFUSED_REF_MISMATCH
    assert "sequence carries" in refused[0].reason
    assert refused[0] not in mm.usable()


def test_haplogroup_T_has_defining_markers():
    """THE regression that made T unreachable: the module had none."""
    t = mm.for_haplogroup("T")
    assert len(t) >= 3, f"only {len(t)} T-defining markers"
    names = {m.marker for m in t}
    assert "T10463C" in names


def test_A11251G_defines_JT_not_T():
    """PhyloTree Build 17: JT = A11251G. It was assigned to T, so a JT-level
    sample was reported as T and a real T sample could not be reached."""
    jt = {m.marker for m in mm.for_haplogroup("JT")}
    t = {m.marker for m in mm.for_haplogroup("T")}
    assert "A11251G" in jt
    assert "A11251G" not in t


def test_T4216C_defines_the_ancestor_of_JT_not_JT():
    assert {m.marker for m in mm.for_haplogroup("R2'JT")} == {"T4216C"}


@pytest.mark.parametrize("marker,pos,base", [
    ("T4216C", 4216, "T"),    # was declared A4216G
    ("G4580A", 4580, "G"),    # was declared C4580T
    ("C10400T", 10400, "C"),  # was declared A10400G
])
def test_the_previously_impossible_markers_now_match_the_reference(
        marker, pos, base):
    """Each of these declared an ancestral allele the rCRS does not carry."""
    assert reference_base(pos) == base
    m = next(x for x in mm.load() if x.marker == marker)
    assert m.usable and m.rcrs_base == base


def test_the_rcrs_defining_state_is_recorded_where_it_is_the_reference():
    """rCRS is a haplogroup-H sequence, so for H the defining state IS the
    reference base. Recorded explicitly so nobody 'corrects' it away."""
    h = next(m for m in mm.load() if m.defines == "H")
    assert h.defining_state_is_reference
    assert "T7028C" in mm.coverage()["defining_state_is_reference"]


def test_every_usable_marker_names_its_source():
    for m in mm.usable():
        assert "PhyloTree" in m.source, m.marker


def test_an_unverified_position_is_refused(tmp_path, monkeypatch):
    """A position absent from the validated rCRS table is unchecked, and
    unchecked is not the same as correct."""
    bad = tmp_path / "markers.tsv"
    rows = list(csv.DictReader(open(mm.TABLE), delimiter="\t"))
    hdr = list(rows[0].keys())
    rows[0]["pos"] = "16500"          # real position, not in the rCRS table
    with open(bad, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    monkeypatch.setattr(mm, "TABLE", bad)
    mm.load.cache_clear()
    assert any(m.status == mm.REFUSED_UNVERIFIED for m in mm.refused())


# ── the rCRS-lineage invariant ────────────────────────────────────────────

def test_no_marker_places_the_rcrs_in_an_off_lineage_haplogroup():
    """THE free correctness check. The rCRS is haplogroup H2a2a1, so its
    maternal lineage is fixed and every marker must be consistent with it."""
    from ancestry.mt_haplogroup import MT_TREE

    bad = []

    def walk(n):
        for (name, _r, pos, der, _anc) in n.get("markers") or []:
            why = mm.rcrs_lineage_violation(
                n["haplogroup"], str(der).upper(), reference_base(pos))
            if why:
                bad.append(f"{n['haplogroup']}/{name}@{pos}: {why[:60]}")
        for c in n.get("children") or []:
            walk(c)

    walk(MT_TREE)
    assert not bad, bad


def test_the_invariant_catches_a_marker_that_misplaces_the_reference():
    """POSITIVE CONTROL. T4529A declared haplogroup I's state as the rCRS
    base at 4529, so every reference-matching genome voted for I."""
    why = mm.rcrs_lineage_violation("I", "A", "A")
    assert why and "does not belong to I" in why


def test_the_invariant_also_catches_a_missing_own_lineage_state():
    why = mm.rcrs_lineage_violation("H", "T", "C")
    assert why and "own lineage" in why


def test_the_invariant_passes_a_correct_marker():
    """NEGATIVE CONTROL, both directions."""
    assert mm.rcrs_lineage_violation("H", "C", "C") == ""   # on-lineage, carried
    assert mm.rcrs_lineage_violation("T", "C", "T") == ""   # off-lineage, not carried


def test_a_lineage_violating_row_is_refused_by_the_registry(tmp_path,
                                                            monkeypatch):
    bad = tmp_path / "markers.tsv"
    rows = list(csv.DictReader(open(mm.TABLE), delimiter="\t"))
    hdr = list(rows[0].keys())
    # claim an off-lineage haplogroup whose defining state IS the reference
    row = dict(rows[0])
    row["defines"] = "T"
    row["derived"] = row["rcrs_base"]
    rows.append(row)
    with open(bad, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=hdr, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    monkeypatch.setattr(mm, "TABLE", bad)
    mm.load.cache_clear()
    assert any(m.status == mm.REFUSED_OFF_LINEAGE for m in mm.refused())


def test_haplogroup_T_is_reachable_end_to_end():
    """The user-visible regression: a genuine T mitochondrion was called H
    because the module carried no T-defining marker."""
    import pandas as pd

    from ancestry.mt_haplogroup import MT_TREE, analyze_mt_haplogroup
    from core import assay

    pos = {}

    def collect(n):
        for m in n.get("markers") or []:
            pos[m[2]] = (m[0], m[3], m[4])
        for c in n.get("children") or []:
            collect(c)

    collect(MT_TREE)
    ref = {p: (reference_base(p) or pos[p][2]) for p in pos}
    flip = {"A": "G", "G": "A", "C": "T", "T": "C"}

    states = dict(ref)
    for p in (12705, 16223, 11251, 10463, 13368, 14905, 15607, 15928, 4917):
        states[p] = pos[p][1]
    for p in (14766, 7028):
        states[p] = flip[pos[p][1]]

    rows = [{"rsid": f"mt{p}", "chrom": "MT", "pos": p, "genotype": g,
             "alt_dosage": 1, "depth": 500, "source": "explicit"}
            for p, g in states.items()]
    df = assay.stamp(pd.DataFrame(rows).set_index("rsid"), assay.WGS)
    r = analyze_mt_haplogroup(df)
    assert r["haplogroup"] == "T", r["haplogroup"]
    assert not r.get("contradictions")


def test_an_all_reference_mitochondrion_is_H_without_contradiction():
    """rCRS IS haplogroup H, so this is the correct call -- and it must not
    manufacture a contradiction with an off-lineage branch."""
    import pandas as pd

    from ancestry.mt_haplogroup import MT_TREE, analyze_mt_haplogroup
    from core import assay

    pos = {}

    def collect(n):
        for m in n.get("markers") or []:
            pos[m[2]] = (m[0], m[3], m[4])
        for c in n.get("children") or []:
            collect(c)

    collect(MT_TREE)
    rows = [{"rsid": f"mt{p}", "chrom": "MT", "pos": p,
             "genotype": reference_base(p) or pos[p][2],
             "alt_dosage": 1, "depth": 500, "source": "explicit"}
            for p in pos]
    df = assay.stamp(pd.DataFrame(rows).set_index("rsid"), assay.WGS)
    r = analyze_mt_haplogroup(df)
    assert r["haplogroup"] == "H"
    assert not r.get("contradictions")


def test_no_marker_has_the_same_ancestral_and_derived_allele():
    """A marker whose two states are identical can be CONFIRMED but never
    EXCLUDED, so its branch can only ever be voted for.

    This is not hypothetical: `ancestral` was briefly derived from the rCRS
    base, and because the rCRS carries the H-defining state at 7028, H's
    marker became C>C -- haplogroup H could be entered and never ruled out.
    """
    for m in mm.load():
        assert m.ancestral != m.derived, (
            f"{m.marker} has ancestral == derived == {m.derived}; its "
            f"haplogroup can never be excluded")


def test_the_ancestral_allele_comes_from_the_marker_notation():
    """T7028C means ancestral T, derived C -- regardless of what the rCRS
    happens to carry at that position."""
    h = next(m for m in mm.load() if m.marker == "T7028C")
    assert h.ancestral == "T"
    assert h.derived == "C"
    assert h.rcrs_base == "C"          # rCRS is H: it carries the DERIVED state
    assert h.defining_state_is_reference


def test_the_tree_receives_distinct_ancestral_and_derived_states():
    """Guards the wiring, not just the table."""
    from ancestry.mt_haplogroup import MT_TREE

    def walk(n):
        for (name, _r, _p, der, anc) in n.get("markers") or []:
            assert anc != der, f"{n['haplogroup']}/{name} cannot be excluded"
        for c in n.get("children") or []:
            walk(c)

    walk(MT_TREE)
