# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A heterozygous call on the Y is a mis-mapped read, not a genotype: it casts no vote (E-254, 2026-11-25).

THE DEFECT. `_build_lookup` kept a two-letter genotype of different bases ("AG") as the marker's genotype and `_lookup` read its first character, which for a VCF-ordered `0/1` call is the reference
base. A man has one Y, so such a call is a read that mapped to the Y from somewhere else, and it voted anyway: an ancestral vote at a marker where the reference is the ancestral allele. D8c's reader
already drops these records (`_y_tree_record`: "a heterozygous call on the Y is a mis-mapped read, not a genotype"), but the rows the parser put in the frame reached the caller unfiltered. In seven public PGP whole-genome VCFs (six men and a woman) 51% to 77% of the chrY records are heterozygous (the men's 69% to 77%, the woman's 51%); at table positions 61 of 162 (the woman), 127 of 773, 119 of 533 and 104 of 1,019
(three men). One such call at a co-defining marker of the root is enough to turn a derived vote into a tie, and a tie is not a confirmed node.
"""
from __future__ import annotations

import pandas as pd

from ancestry import y_haplogroup as Y
from core import assay


def _frame(rows: list[dict], build: str = "grch37") -> pd.DataFrame:
    df = pd.DataFrame(rows).set_index("rsid")
    df.attrs["build"] = build
    return assay.stamp(df, assay.ARRAY)           # a chip: the floor of `test_y_floor_caller.py` is for whole-genome frames


def _row(rsid: str, pos: int, genotype: str) -> dict:
    return {"rsid": rsid, "chrom": "Y", "pos": pos, "genotype": genotype, "source": "explicit"}


def _filler(n: int = 12) -> list[dict]:
    """Y rows at positions no marker has, so a frame passes the ten-row minimum without voting for anything."""
    return [_row(f"filler{i}", 1_000_000 + i, "A") for i in range(n)]


def test_the_lookup_keeps_a_one_allele_call_and_drops_everything_else():
    rows = [_row("rsHemi", 100, "G"), _row("rsDoubled", 200, "TT"), _row("rsHet", 300, "AG"), _row("rsHetRev", 400, "GA"), _row("rsLong", 500, "AGT")]
    rsid_map, pos_map = Y._build_lookup(_frame(rows))
    assert rsid_map == {"rsHemi": "G", "rsDoubled": "T"} and pos_map == {100: "G", 200: "T"}


def test_a_file_whose_y_calls_are_all_heterozygous_has_no_y_data():
    r = Y.analyze_y_haplogroup(_frame([_row(f"h{i}", 1_000_000 + i, "AG") for i in range(40)]))
    assert r["status"] == "no_y_data" and r["terminal_haplogroup"] == "Unknown"


def test_one_heterozygous_call_at_a_co_defining_marker_no_longer_erases_a_derived_vote():
    """CT is defined by M168 (rs2032595, C>T) and by M5576 (G>T at GRCh37 2,744,386). Derived at M168, and a heterozygous call "GT" at M5576 (its reference first): the old reading voted the
    ancestral G, the vote tied 1 to 1, and the root was not confirmed ("Unresolved"). A heterozygous call is no vote, so the root is confirmed on M168."""
    name, rsid, pos, anc, der = Y.HAPLOGROUP_TREE["markers"][0]
    assert (name, anc, der) == ("M168", "C", "T")
    co = next(m for m in Y.HAPLOGROUP_TREE["markers"] if m[0] == "M5576")
    assert (co[2], co[3], co[4]) == (2744386, "G", "T")
    r = Y.analyze_y_haplogroup(_frame([_row(rsid, pos, der), _row("x2744386", co[2], co[3] + co[4]), *_filler()]))
    assert r["terminal_haplogroup"] == "CT" and r["n_markers_confirmed"] == 1 and r["status"] != "partial"


def test_a_homozygous_or_hemizygous_call_at_the_same_marker_still_votes():
    """Negative control: the same frame with the second marker called ancestral ("G", or the doubled "GG" a chip writes) ties the vote as before, so only the heterozygous call was dropped."""
    name, rsid, pos, anc, der = Y.HAPLOGROUP_TREE["markers"][0]
    co = next(m for m in Y.HAPLOGROUP_TREE["markers"] if m[0] == "M5576")
    for geno in ("G", "GG"):
        r = Y.analyze_y_haplogroup(_frame([_row(rsid, pos, der), _row("x2744386", co[2], geno), *_filler()]))
        assert r["status"] == "partial", geno
