# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every marker of the hand-written Y backbone can be read on GRCh38 (D8e, 2026-11-26; ledger E-257).

THE GAP. The caller finds a marker on GRCh38 by its rsID (the registry), by its name in `data/y_haplogroup_coordinates.tsv`, or by its name in the published table. Thirteen of the backbone's 74 markers had none of
the three (M5576 and M5577 at CT, M3690 at CF, M2313 and CTS11667 at NO, M1530 at O, M232 at N, P326, PF5525 and PF5531 at LT, M3242 at G, M155 and M156 at E), so nothing on a GRCh38 file could vote for or against the
nodes they sit in. On 18 public men the D8c path stopped at K2 for the three O men where the lifted GRCh37 path reached O (`docs/evidence/Y-GRCH37-LIFT.md`). The rows are made by `tools/builders/lift_y_backbone.py`
(`test_lift_y_backbone.py`); this file pins what they do.
"""
from __future__ import annotations

import pytest

from ancestry import y_haplogroup as Y
from core import y_coordinates, y_phylogeny, y_reference
from core.rsid_coordinates import lookup

THIRTEEN = {"M5576": "CT", "M5577": "CT", "M3690": "CF", "M2313": "NO", "CTS11667": "NO", "M1530": "O", "M232": "N", "P326": "LT", "PF5525": "LT", "PF5531": "LT", "M3242": "G", "M155": "E", "M156": "E"}
DERIVED_ON_THE_GRCH38_REFERENCE = {"M5576", "M5577", "M3690"}          # the donor is a CT man, so the reference carries the derived allele here as it does at his own line's markers


def _node(name):
    return next(n for n in Y._iter_nodes(Y.HAPLOGROUP_TREE) if n["haplogroup"] == name)


def test_every_backbone_marker_has_a_grch38_address():
    """The registry's coordinate for its rsID, or a row of the coordinates file, or its name in the published table: the three places the caller looks."""
    lacking = []
    for node in Y._iter_nodes(Y._BACKBONE):
        for name, rsid, _pos, _a, _d in node["markers"]:
            if not ((rsid and lookup(rsid)) or y_coordinates.grch38_for(name) is not None or name in y_phylogeny.grch38_positions()):
                lacking.append((node["haplogroup"], name))
    assert lacking == []


#: M155 and M156 have their coordinates (an address is a fact about a position) but their votes at E are withheld (E-258, `test_y_backbone_withheld.py`): E men read ancestral at them. So is CTS11667's at NO (E-260, `test_y_backbone_withheld_2.py`).
VOTING = {m: n for m, n in THIRTEEN.items() if m not in {"M155", "M156", "CTS11667"}}


@pytest.mark.parametrize("marker,node", sorted(VOTING.items()))
def test_a_derived_call_at_the_markers_grch38_position_is_read_as_derived(marker, node):
    """The behavior the gap blocked: the marker's own derived call, at its GRCh38 position, votes derived at its node."""
    rec = y_coordinates.record(marker)
    assert rec is not None and rec.haplogroup == node
    status, n_der, n_anc, _ev, _un = Y._lookup(_node(node), {}, {rec.grch38_pos: rec.derived}, None, "grch38")
    assert (n_der, n_anc) == (1, 0) and status == "derived"
    status, n_der, n_anc, _ev, _un = Y._lookup(_node(node), {}, {rec.grch38_pos: rec.ancestral}, None, "grch38")
    assert (n_der, n_anc) == (0, 1) and status == "ancestral"


def test_the_thirteen_rows_are_whole_and_say_where_they_come_from():
    rows = {m: y_coordinates.record(m) for m in THIRTEEN}
    assert all(r is not None for r in rows.values())
    assert len({r.grch38_pos for r in rows.values()}) == 13 and all(r.grch38_pos != r.grch37_pos for r in rows.values())
    assert all(r.lift_source.startswith("UCSC hg38ToHg19 chain read GRCh37 to GRCh38") and {r.ancestral, r.derived} <= set("ACGT") and r.ancestral != r.derived for r in rows.values())
    assert len(y_coordinates._by_marker()) == 20, "the seven T-lineage rows from the Ensembl lift are kept"


def test_where_the_published_table_names_the_same_position_it_agrees_with_the_lift():
    """An independent check of the inverse lift: the table has its own GRCh38 coordinate for each of its markers. Where one of them sits on a lifted position it is in the same clade with the same alleles
    (M3242 and PF2849 at G, M232 and M2188 at N, M1530 and CTS874 at O)."""
    at = {}
    for hg, marker, pos, a, d in y_phylogeny.position_rows():
        at.setdefault(int(pos), []).append((hg, marker, a, d))
    agree = []
    for marker, node in THIRTEEN.items():
        rec = y_coordinates.record(marker)
        for hg, other, a, d in at.get(rec.grch38_pos, []):
            assert (hg, a, d) == (node, rec.ancestral, rec.derived), (marker, other)
            agree.append((marker, other))
    assert sorted(agree) == [("M1530", "CTS874"), ("M232", "M2188"), ("M3242", "PF2849")]


def test_the_sidecars_list_the_three_derived_on_the_reference_and_every_position_is_offered_in_both_builds():
    for build, pos_of in (("grch38", lambda r: r.grch38_pos), ("grch37", lambda r: r.grch37_pos)):
        offered, exceptions = y_reference.positions(build), y_reference.exceptions(build)
        for marker in THIRTEEN:
            rec = y_coordinates.record(marker)
            pos = pos_of(rec)
            assert pos in offered, (build, marker)
            base = offered[pos].ref
            if marker in DERIVED_ON_THE_GRCH38_REFERENCE:
                assert base == rec.derived and exceptions[pos] == rec.derived, (build, marker)
            else:
                assert base == rec.ancestral and pos not in exceptions, (build, marker)


def test_a_reference_block_over_a_marker_whose_reference_carries_the_derived_allele_does_not_vote_ancestral():
    """M3690 (CF, A>G): the GRCh38 reference reads G, the derived allele. A block that says "same as the reference" is derived here, which is what a CT man's blocks say at his own markers."""
    rec = y_coordinates.record("M3690")
    assert y_reference.reference_base(rec.grch38_pos) == rec.derived == "G"
