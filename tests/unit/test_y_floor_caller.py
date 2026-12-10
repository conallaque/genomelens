# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Y floor, applied where the published tree is read (D8d, 2026-11-25).

THE DEFECT THIS FILE PINS. D8c admitted the Y table's rows into the frame only for a file whose Y clears `core.y_reference.clears_the_floor` (500 table positions over 10 megabases). The
caller (`ancestry/y_haplogroup.py`) also reads every Y row the parser put in the frame, by position, and it never faced the floor. Giving the table's 72,000 markers a GRCh37 address (the lift)
let those rows vote. On a public woman's whole-genome VCF whose ID column carries rsIDs (42,875 chrY records, half of them heterozygous, 101 readable calls at table positions in the file and 69 in the frame) the lifted table
gave her a lineage 27 levels deep from 2 derived markers with 6 contradictions; the backbone alone had given "Unresolved". The same bypass is there on GRCh38.

THE RULE: a whole-genome frame whose readable Y calls at table positions (single-allele rows, plus reference blocks) do not clear the floor leaves the published tree unread and keeps the
hand-written backbone. A chip is not held to it (the floor was measured on sequencing callsets; a woman's chip has no Y calls to mistake) and a frame of unknown assay is read as before.
The numbers are in `docs/evidence/Y-GRCH37-LIFT.md`. Synthetic frames only.
"""
from __future__ import annotations

import pandas as pd

from ancestry import y_haplogroup as Y
from core import assay, y_phylogeny, y_reference

TARGET = "I1a2a1a1d1a1b1a"
_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _path_positions(target: str = TARGET) -> list[tuple[int, str, str]]:
    """(GRCh37 position, ancestral, derived) of every orientable marker on the way from the root of the published table to `target`, in tree order."""
    chain, cur = [], target
    while cur:
        chain.append(cur)
        cur = y_phylogeny.parent_of(cur)
    out: dict[int, tuple[str, str]] = {}
    for hg in reversed(chain):
        for _name, _rsid, pos, anc, der in y_phylogeny.markers_by_clade().get(hg, ()):
            if pos and anc in _COMP and der in _COMP and _COMP[anc] != der:
                out.setdefault(int(pos), (anc, der))
    return [(p, a, d) for p, (a, d) in out.items()]


def _frame(calls: dict[int, str], *, build: str = "grch37", kind: str | None = assay.WGS) -> pd.DataFrame:
    """A frame as the parser leaves it: one hemizygous row per call, keyed by a made-up id."""
    rows = [{"rsid": f"x{pos}", "chrom": "Y", "pos": pos, "genotype": gt, "source": "explicit"} for pos, gt in calls.items()]
    df = pd.DataFrame(rows).set_index("rsid")
    df.attrs["build"] = build
    return assay.stamp(df, kind) if kind else df


def _noisy_man() -> dict[int, str]:
    """The last 100 markers of the path to TARGET called derived: the few calls a mis-mapped or sparse callset gives, far under the floor."""
    return {p: d for p, _a, d in _path_positions()[-100:]}


def _clean_man() -> dict[int, str]:
    """The whole path derived, and an ancestral call at every 100th other table position: a Y that was really sequenced (600 or more table positions over most of the 25 megabases)."""
    calls = {p: d for p, _a, d in _path_positions()}
    for pos, yp in sorted(y_reference.positions("grch37").items())[::100]:
        if pos not in calls and len(yp.markers) == 1:
            calls[pos] = yp.ancestral
    return calls


def test_a_whole_genome_frame_with_a_few_mismapped_calls_does_not_get_a_lineage_from_the_table():
    calls = _noisy_man()
    assert len(calls) == 100 and len(calls) < y_reference.MIN_POSITIONS
    r = Y.analyze_y_haplogroup(_frame(calls))
    assert r["status"] == "partial" and r["terminal_haplogroup"] == "Unknown"
    w = r["table_withheld"]
    assert w["positions"] == 100 and w["minimum_positions"] == 500 and w["minimum_megabases"] == 10 and w["megabases"] >= 1
    assert "The published tree was not read" in r["message"] and "100" in r["message"] and "mis-mapped" in r["message"]
    assert r["confidence_note"].startswith("The published tree was not read") and "mis-mapped" in r["confidence_note"], "the report shows the note under the badge, not the message"


def test_a_whole_genome_frame_whose_y_clears_the_floor_is_read_and_says_nothing_about_a_floor():
    calls = _clean_man()
    assert len(y_reference.spoken_positions(calls, "grch37")) >= y_reference.MIN_POSITIONS
    r = Y.analyze_y_haplogroup(_frame(calls))
    assert r["terminal_haplogroup"] == TARGET and r["status"] in ("resolved", "under_resolved")
    assert "table_withheld" not in r


def test_the_floor_binds_a_grch38_frame_the_same_way():
    """The bypass was there on GRCh38 too: the table's GRCh38 positions are read by name, from any Y row the parser loaded."""
    to38 = y_phylogeny.grch38_positions()
    lift = {int(v): int(k) for k, v in y_phylogeny.grch37_lift().items()}                 # GRCh37 position -> GRCh38 position
    noisy = {lift[p]: d for p, d in _noisy_man().items() if p in lift}
    assert len(noisy) > 50 and len(to38) > 70_000
    r = Y.analyze_y_haplogroup(_frame(noisy, build="grch38"))
    assert r["status"] == "partial" and r["table_withheld"]["positions"] == len(noisy)


def test_a_chip_is_not_held_to_the_floor_and_a_frame_of_unknown_assay_is_read_as_before():
    calls = _noisy_man()
    chip = Y.analyze_y_haplogroup(_frame(calls, kind=assay.ARRAY))
    unknown = Y.analyze_y_haplogroup(_frame(calls, kind=None))
    for r in (chip, unknown):
        assert r["terminal_haplogroup"] == TARGET and "table_withheld" not in r


def test_heterozygous_calls_are_not_readable_calls_and_do_not_count_toward_the_floor():
    path = _path_positions()
    hets = {}
    for pos, yp in sorted(y_reference.positions("grch37").items())[::60]:
        hets[pos] = yp.ancestral + yp.derived                                              # a heterozygous call: a mis-mapped read on a Y
    assert len(hets) >= 1_000
    frame = _frame({**hets, **{p: d for p, _a, d in path[-60:]}})
    spoken = Y._table_withheld(frame, Y._build_lookup(frame)[1], "grch37")
    assert spoken is not None and spoken["positions"] <= 60


def test_reference_blocks_count_toward_the_floor():
    """A gVCF's blocks speak for positions with no explicit row: a frame of 600 of them, spread over the Y, clears the floor on its own."""
    table = sorted(y_reference.positions("grch37"))[::100]
    rows = [{"rsid": y_reference.y_key(p), "chrom": "Y", "pos": p, "genotype": None, "source": "wgs_refblock"} for p in table]
    frame = pd.DataFrame(rows).set_index("rsid")
    frame.attrs["build"] = "grch37"
    assay.stamp(frame, assay.WGS)
    assert len(table) >= y_reference.MIN_POSITIONS
    assert Y._table_withheld(frame, {}, "grch37") is None
    thin = frame.iloc[:200]
    assert Y._table_withheld(thin, {}, "grch37")["positions"] == 200


def test_spoken_positions_are_the_table_positions_of_the_files_build_and_both_where_it_is_not_known():
    on37 = sorted(y_reference.positions("grch37"))[:5]
    only38 = sorted(set(y_reference.positions("grch38")) - set(y_reference.positions("grch37")))[:5]
    assert y_reference.spoken_positions([*on37, 1, 2, 3], "grch37") == set(on37)
    assert y_reference.spoken_positions(only38, "grch37") == set()
    assert y_reference.spoken_positions(only38, "grch38") == set(only38)
    assert y_reference.spoken_positions(on37 + only38, "") == set(on37) | set(only38)


def test_the_backbone_is_read_whether_or_not_the_floor_is_cleared():
    """The hand-written backbone has its own markers (M168 on the root); the floor withholds the published tree's nodes only."""
    name, rsid, pos, _anc, der = Y.HAPLOGROUP_TREE["markers"][0]
    assert name == "M168" and rsid
    frame = _frame(_noisy_man())
    frame.loc[rsid] = {"chrom": "Y", "pos": pos, "genotype": der, "source": "explicit"}
    r = Y.analyze_y_haplogroup(frame)
    assert r["terminal_haplogroup"] == "CT" and r["n_markers_confirmed"] == 1
    assert r["table_withheld"]["positions"] == 100
    assert r["status"] == "under_resolved", "E-253: the call stops at CT above backbone clades the file did not test, so it is not `resolved`"
    assert "descendant branches that were not read" in r["confidence_note"] and "only the hand-written backbone was read" in r["confidence_note"], "and the note says the published tree was not read, and why"


def test_the_table_nodes_are_the_nodes_the_backbone_does_not_have():
    names = {n["haplogroup"] for n in Y._iter_nodes(Y.HAPLOGROUP_TREE)}
    assert names >= Y._BACKBONE_CLADES and len(names) > 5_000 and len(Y._BACKBONE_CLADES) > 20 and len(Y._BACKBONE_CLADES) <= 99


def test_a_file_that_clears_the_floor_and_stops_above_unread_children_keeps_the_depth_limit_wording():
    """The sentence D8d wrote for a GRCh37 file the table can address but no call reached (not the floor's): it must still be what a file that clears the floor gets."""
    parent = y_phylogeny.parent_of(TARGET)
    path = _path_positions(parent)
    calls = {p: d for p, _a, d in path}
    for pos, yp in sorted(y_reference.positions("grch37").items())[::100]:
        if pos not in calls and pos not in {p for p, _a, _d in _path_positions()} and len(yp.markers) == 1:
            calls[pos] = yp.ancestral
    r = Y.analyze_y_haplogroup(_frame(calls))
    assert "table_withheld" not in r and r["terminal_haplogroup"] == parent
    assert r["status"] == "under_resolved" and TARGET in r["unaddressable_descendants"]
    assert "no call at any of their GRCh37 positions reached this analysis" in r["confidence_note"] and "were not read" not in r["confidence_note"]
