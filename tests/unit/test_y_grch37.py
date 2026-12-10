# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Y tree on GRCh37: the lift, its sidecar, the reader and the caller (D8d, 2026-11-25).

WHAT WAS WRONG. `data/y_phylogeny.tsv` carries GRCh38 positions only. Since D1 the caller reads positions only in the file's own build, so a GRCh37 file could read only the hand-written
backbone, and the change audit (2026-11-25) showed seven array genomes whose Y call went from a deep one built on positions of the other build to a shallow one. D8d lifts the table's
positions through the public UCSC hg38-to-hg19 chain (72,380 of 72,407 lift, each kept only where the hg19 base is an allele of a marker there), lists the hg19 bases that differ from the
rule (428, the same donor-line markers as on GRCh38), and lets the reader and the caller use both. The real-data checks (1000 Genomes men on both builds, women's callsets, public PGP
genomes) are in `docs/evidence/Y-GRCH37-LIFT.md`; these tests pin the logic with synthetic chains and files and the committed data.
"""
from __future__ import annotations

import os
from pathlib import Path

import pandas as pd
import pytest

from ancestry import y_haplogroup as Y
from core import assay, genome_input, y_coordinates, y_phylogeny, y_reference
from tools.builders import build_y_reference_bases as B
from tools.builders import lift_y_positions as L

# ── the lifter, on a chain small enough to read ─────────────────────────────────────────────────────

CHAIN = """\
chain 1000 chrY 1000 + 0 600 chrY 2000 + 100 700 1
200 50 20
300 0 0
50

chain 500 chrY 1000 + 100 300 chrY 2000 - 0 200 2
200

chain 1000 chrY 1000 + 400 420 chrY 2000 + 900 920 3
20

chain 900 chrY 1000 + 700 710 chrY 2000 + 320 330 4
10

chain 800 chrX 1000 + 800 810 chrX 2000 + 0 10 5
10
"""


@pytest.fixture
def lifter(tmp_path):
    path = tmp_path / "t.chain"
    path.write_text(CHAIN)
    return L.Lifter(L.read_blocks(path))


def test_a_position_in_a_plus_strand_block_lifts_by_the_blocks_offset(lifter):
    assert lifter.lift(1) == (101, "")                      # target 0 in a block that starts at query 100
    assert lifter.lift(251) == (321, "")                    # after the gap of 50 in the target and 20 in the query
    assert lifter.lift(551) == (621, "")                    # the last block


def test_a_position_in_a_gap_of_its_chain_is_unmapped(lifter):
    assert lifter.lift(240)[0] is None and lifter.lift(240)[1] in ("unmapped", "other_contig_or_strand")
    assert L.Lifter([]).lift(5) == (None, "unmapped")


def test_where_chains_overlap_the_highest_score_wins_and_a_reversed_or_other_contig_block_is_never_lifted(lifter):
    assert lifter.lift(150) == (250, "")                    # chain 1 (score 1000) covers it, 49 bases into its first block (query 100); chain 2 (500, reversed) loses
    assert lifter.lift(220) == (None, "other_contig_or_strand")   # in chain 1's gap, inside chain 2's reversed block
    assert lifter.lift(801) == (None, "unmapped")           # the chain whose target is chrX is not read at all


def test_two_chains_of_equal_score_that_disagree_make_a_position_ambiguous(lifter):
    # chain 3 (score 1000) maps target 400..419 elsewhere than chain 1 (score 1000) does
    assert lifter.lift(401) == (None, "ambiguous")


def _rows(*positions):
    return [("T1", f"M{p}", p, "A", "G") for p in positions]


def test_a_lifted_position_is_kept_only_where_the_hg19_base_is_an_allele_and_two_positions_that_meet_are_both_dropped(lifter):
    seq = ["C"] * 3000
    seq[100] = "A"       # target 1 lifts to 101: hg19 base A, the ancestral allele
    seq[320] = "G"       # target 251 lifts to 321: hg19 base G, the derived allele  ... and target 701 lifts to 321 as well (chain 4)
    seq[620] = "C"       # target 551 lifts to 621: C, neither allele
    pairs, counts = L.derive(lifter, "".join(seq), rows=_rows(1, 251, 551, 701, 240, 401))
    assert pairs == [(1, 101)]
    assert counts["lifted"] == 1 and counts["neither_allele"] == 1 and counts["collision"] == 2
    assert counts["unmapped"] + counts["other_contig_or_strand"] + counts["ambiguous"] == 2


def test_a_position_whose_hg19_base_is_n_is_dropped(lifter):
    seq = ["N"] * 3000
    pairs, counts = L.derive(lifter, "".join(seq), rows=_rows(1))
    assert pairs == [] and counts["no_base"] == 1


# ── the committed lift ─────────────────────────────────────────────────────────────────────────────────

def test_the_committed_lift_is_one_to_one_and_inside_the_table():
    lift = y_phylogeny.grch37_lift()
    table = {int(r[2]) for r in y_phylogeny.position_rows()}
    assert len(lift) == 72_380 and set(lift) <= table and len(set(lift.values())) == len(lift), "one GRCh37 position per GRCh38 position, and no two meet"
    head = " ".join(ln for ln in y_phylogeny.LIFT_GRCH37.read_text().splitlines() if ln.startswith("#"))
    assert f"positions {len(table):,}" in head and "lifted 72,380" in head and "neither_allele 26" in head


def test_the_lifted_markers_sit_where_the_chromosome_offsets_the_notes_describe():
    """`core/y_coordinates` says the chrY offset between the builds is not constant: +131,959 for the markers near 6.6 to 8.0 Mb, about -2.11 to -2.12 Mb above 14 Mb."""
    deltas = [p38 - p37 for p38, p37 in y_phylogeny.grch37_lift().items()]
    assert min(deltas) < -2_000_000 or max(deltas) > 2_000_000
    assert {131_959, -2_111_880, -2_161_886} <= {p38 - p37 for p38, p37 in y_phylogeny.grch37_lift().items()}


def test_the_seven_backbone_markers_whose_grch37_positions_were_lifted_by_ensembl_lift_to_the_same_positions_through_the_chain():
    lift = y_phylogeny.grch37_lift()
    seen = [(m, r) for m, r in y_coordinates._by_marker().items() if r.grch38_pos in lift]
    assert len(seen) >= 5, "most of the seven are table positions too"
    assert all(lift[r.grch38_pos] == r.grch37_pos for _m, r in seen), [(m, lift[r.grch38_pos], r.grch37_pos) for m, r in seen if lift[r.grch38_pos] != r.grch37_pos]


def test_a_table_marker_carries_its_lifted_position_in_the_grch37_slot_and_an_unlifted_one_carries_zero():
    lift = y_phylogeny.grch37_lift()
    by_pos = {}
    for hg, marker, pos, _a, _d in y_phylogeny.position_rows():
        by_pos.setdefault(int(pos), []).append((hg, marker))
    slots = {m[0]: m[2] for markers in y_phylogeny.markers_by_clade().values() for m in markers}
    some = next(p for p in sorted(lift) if len(by_pos[p]) == 1)
    assert slots[by_pos[some][0][1]] == lift[some]
    dropped = next(p for p in sorted(by_pos) if p not in lift)
    assert all(slots.get(m, 0) == 0 for _hg, m in by_pos[dropped])
    assert y_phylogeny.grch37_positions()[by_pos[some][0][1]] == lift[some]


# ── the GRCh37 sidecar ─────────────────────────────────────────────────────────────────────────────────

def test_the_two_references_are_one_mans_y_at_414_of_431_donor_line_markers_and_differ_at_17_each_way_so_each_build_needs_its_own_sidecar():
    from core import y_coordinates
    ex37, ex38, lift = y_reference.exceptions("grch37"), y_reference.exceptions(), y_phylogeny.grch37_lift()
    forward = {**lift, **{r.grch38_pos: r.grch37_pos for r in y_coordinates._by_marker().values()}}       # the table's lift, and the backbone's own coordinates (D8e)
    inverse = {p37: p38 for p38, p37 in forward.items()}
    assert ex37 and set(ex37) <= set(inverse)
    common = {p for p in ex37 if inverse[p] in ex38}
    assert len(ex37) == 431 and len(common) == 414, "hg19 and GRCh38 carry the same derived allele at 414 markers and differ at 17 in each direction (assembly differences)"
    assert len({p for p in ex38 if p in forward}) - len(common) == 17
    assert all(ex37[p] == ex38[inverse[p]] for p in common)
    rule = y_reference.rule_base(y_reference._rows("grch37"))
    assert set(ex37) <= set(rule) and all(ex37[p] != rule[p] for p in ex37) and set(ex37.values()) <= set("ACGT")
    head = " ".join(ln for ln in y_reference.SIDECAR_GRCH37.read_text().splitlines() if ln.startswith("#"))
    assert f"{len(rule):,} distinct positions of the table (the ones that lifted) and of the backbone's coordinates (D8e); {len(ex37)} listed here" in head


def test_the_reference_carries_the_derived_allele_at_m269_on_grch37_as_it_does_on_grch38():
    m269 = y_phylogeny.grch37_lift()[20_577_481]
    assert y_reference.reference_base(m269, "grch37") == "C" == y_reference.reference_base(20_577_481)
    assert y_reference.positions("grch37")[m269].ancestral == "T"


def test_every_offered_grch37_position_has_one_base_and_a_well_formed_record():
    offered = y_reference.positions("grch37")
    assert len(offered) > 72_000
    for pos, yp in list(offered.items())[::500]:
        rec = genome_input._YTreeRecord(yp)
        assert rec.rsid == y_reference.y_key(pos) and len(rec.ref) == 1 and len(rec.alt) == 1 and rec.ref != rec.alt


def test_the_lift_and_the_sidecar_are_what_the_builders_derive_from_their_sources_when_those_are_on_the_machine():
    chain, fasta = os.environ.get("GENOMELENS_HG38TOHG19_CHAIN"), os.environ.get("GENOMELENS_HG19_CHRY_FASTA")
    if not (chain and fasta and Path(chain).exists() and Path(fasta).exists()):
        pytest.skip("set GENOMELENS_HG38TOHG19_CHAIN and GENOMELENS_HG19_CHRY_FASTA to the UCSC files to re-derive the GRCh37 tables")
    seq = L.read_fasta_sequence(Path(fasta))
    pairs, counts = L.derive(L.Lifter(L.read_blocks(Path(chain))), seq)
    assert L.render(pairs, counts, Path(chain), Path(fasta), seq) == y_phylogeny.LIFT_GRCH37.read_text(encoding="utf-8")
    assert B.render(seq, Path(fasta).name, "grch37") == y_reference.SIDECAR_GRCH37.read_text(encoding="utf-8")


def test_the_grch37_files_are_registered_with_the_table_so_a_commercial_build_drops_all_of_them():
    from core.data_licence import ASSETS
    paths = ASSETS["y_phylogeny"].bundle_paths
    assert {"data/y_positions_grch37.tsv", "data/y_reference_bases_grch37.tsv", "data/y_phylogeny.tsv"} <= set(paths)


def test_without_the_lift_file_a_grch37_file_is_read_as_before(tmp_path, monkeypatch):
    monkeypatch.setattr(y_phylogeny, "LIFT_GRCH37", tmp_path / "absent.tsv")
    for fn in (y_phylogeny.grch37_lift, y_phylogeny.grch37_positions, y_phylogeny.markers_by_clade, y_phylogeny._children_index, y_reference.positions, y_reference.exceptions):
        fn.cache_clear()
    try:
        assert y_phylogeny.grch37_lift() == {} and y_reference.positions("grch37") == {}
        assert all(m[2] == 0 for markers in y_phylogeny.markers_by_clade().values() for m in markers)
    finally:
        monkeypatch.undo()
        for fn in (y_phylogeny.grch37_lift, y_phylogeny.grch37_positions, y_phylogeny.markers_by_clade, y_phylogeny._children_index, y_reference.positions, y_reference.exceptions):
            fn.cache_clear()


# ── the reader ─────────────────────────────────────────────────────────────────────────────────────────

HEADER = ["##fileformat=VCFv4.2", "##contig=<ID=Y,length=59373566>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">',
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]


def block(start: int, end: int, dp: int = 30) -> str:
    return f"Y\t{start}\t.\tN\t<NON_REF>\t.\t.\tEND={end}\tGT:DP:MIN_DP\t0/0:{dp}:{dp}"


def snv(pos: int, ref: str, alt: str) -> str:
    return f"Y\t{pos}\t.\t{ref}\t{alt}\t50\tPASS\t.\tGT:DP\t1:30"


def read(tmp_path, records, build: str = "grch37"):
    path = tmp_path / "t.vcf"
    path.write_text("\n".join([*HEADER, *records]) + "\n")
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"]).set_index(pd.Index([], name="rsid"))
    snps, profile = genome_input.enrich_and_profile_vcf(empty, str(path), build)
    assay.stamp(snps, assay.WGS)
    snps.attrs["build"] = build
    return snps, profile


@pytest.fixture
def floor_off(monkeypatch):
    monkeypatch.setattr(y_reference, "MIN_POSITIONS", 1)
    monkeypatch.setattr(y_reference, "MIN_MEGABASES", 1)


def ordinary37(n: int):
    """(GRCh37 position, ancestral, derived) of n table positions that lifted, spread along the Y, not curated, not in the GRCh37 sidecar and not strand-ambiguous."""
    ex, comp = y_reference.exceptions("grch37"), str.maketrans("ACGT", "TGCA")
    curated = genome_input._registry_position_map("grch37")
    rule = y_reference.rule_base(y_reference._rows("grch37"))
    rows = sorted({pos: (anc, der) for pos, anc, der, _m in y_reference._rows("grch37")
                   if pos not in ex and ("Y", pos) not in curated and rule[pos] == anc and anc.translate(comp) != der and len(anc) == len(der) == 1}.items())
    step = max(1, len(rows) // n)
    return [(pos, anc, der) for pos, (anc, der) in rows[::step][:n]]


def test_a_grch37_reference_block_over_a_lifted_position_gives_a_row_with_the_hg19_base_and_the_blocks_depth_and_span(tmp_path, floor_off):
    (p1, anc1, _d1), = ordinary37(1)
    donor_pos = next(p for p in sorted(y_reference.exceptions("grch37")) if ("Y", p) not in genome_input._registry_position_map("grch37") and p > 3_000_000)
    snps, profile = read(tmp_path, [block(donor_pos - 100, donor_pos + 100, dp=40), block(p1 - 50, p1 + 50)])
    donor, plain = snps.loc[y_reference.y_key(donor_pos)], snps.loc[y_reference.y_key(p1)]
    assert (donor["source"], donor["alt_dosage"], donor["depth"], donor["block_span"]) == ("wgs_refblock", 0, 40, f"{donor_pos - 100}-{donor_pos + 100}")
    assert donor["ref_base"] == y_reference.exceptions("grch37")[donor_pos] != y_reference.rule_base(y_reference._rows("grch37"))[donor_pos]
    assert plain["ref_base"] == anc1 and profile["y_tree_refblock_rows"] >= 2


def test_an_explicit_call_on_a_grch37_file_is_read_at_the_grch37_position_and_a_grch38_number_is_not_a_row(tmp_path, floor_off):
    (p1, anc1, der1), = ordinary37(1)
    other = next(p for p in sorted(y_reference.positions("grch38")) if p not in y_reference.positions("grch37") and p > 3_000_000)
    snps, profile = read(tmp_path, [snv(p1, anc1, der1), snv(other, "A", "G")] if p1 < other else [snv(other, "A", "G"), snv(p1, anc1, der1)])
    assert snps.loc[y_reference.y_key(p1)]["y_call"] == der1 and profile["y_tree_explicit_rows"] == 1
    assert y_reference.y_key(other) not in snps.index, "a position of the other build names an unrelated site"


def test_a_grch38_file_still_gets_grch38_rows_and_no_grch37_ones(tmp_path, floor_off):
    only38 = next(p for p in sorted(y_reference.positions("grch38")) if p not in y_reference.positions("grch37") and p > 3_000_000 and y_reference.reference_base(p) in "ACGT")
    snps, _ = read(tmp_path, [block(only38 - 5, only38 + 5)], build="grch38")
    assert y_reference.y_key(only38) in snps.index


def test_a_file_with_the_few_positions_a_womans_mismapped_reads_cover_is_read_as_it_was_on_grch37_too(tmp_path):
    in_x_transposed = sum(1 for p in y_reference.positions("grch37") if 3_000_000 <= p <= 6_000_000)
    assert in_x_transposed >= 500
    snps, profile = read(tmp_path, [block(3_000_000, 6_000_000), block(11_000_000, 11_300_000)])
    assert not any(str(i).startswith("Y:") for i in snps.index)
    assert profile["y_tree_withheld"]["megabases"] < y_reference.MIN_MEGABASES and "y_tree_refblock_rows" not in profile


def test_a_grch37_file_that_covers_the_whole_y_clears_the_floor_and_its_rows_are_kept(tmp_path):
    snps, profile = read(tmp_path, [block(2_650_000, 59_000_000)])
    assert profile["y_tree_refblock_rows"] > 70_000 and "y_tree_withheld" not in profile


def test_without_the_grch37_positions_a_grch37_file_gets_no_y_tree_rows(tmp_path, monkeypatch):
    monkeypatch.setattr(y_reference, "grch37_positions", lambda: {})
    snps, profile = read(tmp_path, [block(2_650_000, 59_000_000)])
    assert not any(str(i).startswith("Y:") for i in snps.index) and not [k for k in profile if k.startswith("y_tree")]


# ── the caller ─────────────────────────────────────────────────────────────────────────────────────────

def test_a_sample_identical_to_the_grch37_reference_is_called_as_the_references_own_lineage_the_same_lineage_as_on_grch38(tmp_path, monkeypatch):
    whole = block(2_650_000, 59_000_000)
    after = Y.analyze_y_haplogroup(read(tmp_path, [whole])[0])
    monkeypatch.setattr(y_reference, "grch37_positions", lambda: {})
    before = Y.analyze_y_haplogroup(read(tmp_path, [whole])[0])
    on38 = Y.analyze_y_haplogroup(read(tmp_path, [block(2_781_480, 56_887_902)], build="grch38")[0])
    assert after["terminal_haplogroup"] == on38["terminal_haplogroup"] == "R1b1a1b1a1a2", "the same man, read through two assemblies, is the same lineage"
    assert before["terminal_haplogroup"] != after["terminal_haplogroup"] and len(before["haplogroup_path"].split(" > ")) < len(after["haplogroup_path"].split(" > "))
    assert after["contradictions"] == [] and on38["contradictions"] == []
    # Fourteen of the sixteen levels are confirmed on GRCh37 against all sixteen on GRCh38 (twelve after D8d and five before it). The two that are not are IJK and P: their markers have an rsID, the curated
    # registry's Y rows carry the GRCh38 base and are match-only on GRCh37, and the backbone's own coordinates (D8e) do not name them. CT and CF were among the four that were not until D8e gave the backbone's
    # rsID-less markers (M5576, M5577, M3690) coordinates in both builds, which is also what lets a reference block over them vote. They stay "not confirmed", which is honest; the walk reaches the same
    # terminal through the confirmed levels below them.
    # RC7 P-06 (2026-12-02): the registry's GRCh37 rows now carry their hg19 base (data/rsid_grch37_reference_bases.tsv) and are typed by
    # a block where it agrees with the registry's REF, so IJK and P are confirmed too: sixteen of sixteen, as on GRCh38.
    assert (after["n_markers_confirmed"], after["n_markers_on_path"], on38["n_markers_confirmed"], on38["n_markers_on_path"]) == (16, 16, 16, 16)
    assert [n["haplogroup"] for n in after["path"] if n["snp_status"] != "confirmed"] == []


def _table_clade(name):
    return next(m for m in y_phylogeny.markers_by_clade()[name])


def _frame_through(*clades, extra=()):
    """A GRCh37 chip-like frame, derived through the backbone to N and then through the named table clades at the positions their markers lifted to."""
    rows = []

    def find(node, hg):
        if node.get("haplogroup") == hg:
            return node
        return next((r for c in node.get("children", []) if (r := find(c, hg))), None)

    for hg in ("CT", "CF", "F", "IJK", "K", "K2", "NO", "N"):
        for name, rsid, pos, _a, der in find(Y.HAPLOGROUP_TREE, hg)["markers"]:
            if pos:
                rows.append({"rsid": rsid or f"{name}_n", "chrom": "Y", "pos": pos, "genotype": der.upper(), "source": "explicit"})
    for clade in clades:
        for marker in y_phylogeny.markers_by_clade()[clade][:3]:
            name, _rsid, pos, anc, der = marker
            if pos and anc.upper().translate(str.maketrans("ACGT", "TGCA")) != der.upper():
                rows.append({"rsid": f"{name}_t", "chrom": "Y", "pos": pos, "genotype": der.upper(), "source": "explicit"})
    frame = assay.stamp(pd.DataFrame(rows + list(extra)).set_index("rsid"), assay.ARRAY)
    frame.attrs["build"] = "grch37"
    return frame


def test_a_man_derived_through_a_table_clade_below_n_is_called_there_on_grch37_where_the_call_used_to_stop_at_n():
    """Before D8d the table's markers had no GRCh37 position, so on a GRCh37 file nothing below N could be read and the call stopped at N (the audit's hu833E7E)."""
    r = Y.analyze_y_haplogroup(_frame_through("N1"))
    assert r["terminal_haplogroup"].startswith("N1") and r["n_markers_confirmed"] >= 3
    assert r["contradictions"] == []


def test_a_grch37_walk_that_stops_above_clades_with_no_position_says_it_could_not_read_them_and_one_with_positions_says_no_call_reached_it():
    unlifted = ("ZZ1", "", 0, "A", "G")
    lifted = ("ZZ2", "", 12_345_678, "A", "G")
    assert Y._has_position(unlifted, "grch37") is False and Y._has_position(lifted, "grch37") is True
    assert Y._has_position(("NOT_IN_THE_TABLE", "", 12_345_678, "A", "G"), "grch38") is False, "a marker with no GRCh38 position cannot be read on GRCh38 however many GRCh37 ones it has"
    in_table = next(iter(y_phylogeny.grch38_positions()))
    assert Y._has_position((in_table, "", 0, "A", "G"), "grch38") is True
