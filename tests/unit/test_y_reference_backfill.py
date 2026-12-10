# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A gVCF's reference blocks and explicit calls at the Y tree's markers that carry no rsID (D8c, 2026-11-24).

Decided by the coordinator on the project's delegation: the VCF reader back-fills reference blocks at Y-tree positions on chrY, with the reference base at each (a sidecar
of the positions where the reference is not the table's ancestral allele), and the Y lookup no longer refuses a reference block for a marker without an rsID. Synthetic
VCFs written here; the table and the sidecar are the repository's own data. The real-data check (HG00096's public chrY gVCF) is in the notes, not in the test suite."""
from __future__ import annotations

import pandas as pd
import pytest

from ancestry import y_haplogroup as Y
from core import assay, genome_input, y_phylogeny, y_reference

HEADER = ["##fileformat=VCFv4.2", "##contig=<ID=chrY,length=57227415>", '##FORMAT=<ID=GT,Number=1,Type=String,Description="gt">',
          "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1"]
M269 = 20_577_481            # a curated registry marker: the donor carries the derived allele C (table: ancestral T)


def _donor_line_marker() -> tuple[int, str, str, str]:
    """(position, name, reference base, table ancestral) of a donor-line marker with no rsID: the sidecar lists it (the reference is its derived allele) and the curated registry has no row there."""
    curated = genome_input._registry_position_map("grch38")
    rule = y_reference.rule_base()
    for pos, ref in sorted(y_reference.exceptions().items()):
        names = y_reference.grch38_positions().get(pos)
        if names and ("Y", pos) not in curated and ref != rule[pos] and ref == names.derived and pos > 3_000_000:
            return pos, names.markers[0], ref, rule[pos]
    raise AssertionError("no donor-line marker without an rsID")


DONOR_POS, DONOR_MARKER, DONOR_REF, DONOR_ANC = _donor_line_marker()


def block(start: int, end: int, dp: int | None = 30, min_dp: int | None = None) -> str:
    fmt, val = ("GT:DP:MIN_DP", f"0/0:{dp}:{min_dp if min_dp is not None else dp}") if dp is not None else ("GT", "0/0")
    return f"chrY\t{start}\t.\tN\t<NON_REF>\t.\t.\tEND={end}\t{fmt}\t{val}"


def snv(pos: int, ref: str, alt: str, gt: str = "1", flt: str = "PASS") -> str:
    return f"chrY\t{pos}\t.\t{ref}\t{alt}\t50\t{flt}\t.\tGT:DP\t{gt}:30"


def read(tmp_path, records: list[str], build: str = "grch38"):
    path = tmp_path / "t.vcf"
    path.write_text("\n".join([*HEADER, *records]) + "\n")
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"]).set_index(pd.Index([], name="rsid"))
    snps, profile = genome_input.enrich_and_profile_vcf(empty, str(path), build)
    assay.stamp(snps, assay.WGS)
    snps.attrs["build"] = build
    return snps, profile


def ordinary_markers(n: int = 3) -> list[tuple[int, str, str]]:
    """(position, ancestral, derived) of the first table positions, well apart, that carry no rsID, are not in the sidecar and are not strand-ambiguous: positions where the
    reference is the ancestral allele and a record would be read by the Y-tree back-fill."""
    ex, comp = y_reference.exceptions(), str.maketrans("ACGT", "TGCA")
    curated = genome_input._registry_position_map("grch38")
    rule = y_reference.rule_base()
    out: list[tuple[int, str, str]] = []
    for _hg, _m, pos, anc, der in y_phylogeny.position_rows():
        if pos in ex or ("Y", pos) in curated or rule[pos] != anc or anc.translate(comp) == der or len(anc) != 1 or len(der) != 1:
            continue
        if pos > 3_000_000 and all(abs(pos - q) > 100_000 for q, _a, _d in out):
            out.append((pos, anc, der))
        if len(out) == n:
            return out
    raise AssertionError("not enough ordinary markers found")


@pytest.fixture
def floor_off(monkeypatch):
    """The tests about the content of a row use a few positions, so they lower the evidence floor (the floor has its own tests below, with the real numbers)."""
    monkeypatch.setattr(y_reference, "MIN_POSITIONS", 1)
    monkeypatch.setattr(y_reference, "MIN_MEGABASES", 1)


def spread_markers(n: int) -> list[tuple[int, str, str]]:
    """(position, ancestral, derived) of n table positions spread along the whole Y, none curated, none in the sidecar, none strand-ambiguous."""
    ex, comp = y_reference.exceptions(), str.maketrans("ACGT", "TGCA")
    curated = genome_input._registry_position_map("grch38")
    rule = y_reference.rule_base()
    rows = sorted({pos: (anc, der) for _hg, _m, pos, anc, der in y_phylogeny.position_rows()
                   if pos not in ex and ("Y", pos) not in curated and rule[pos] == anc and anc.translate(comp) != der and len(anc) == len(der) == 1}.items())
    step = max(1, len(rows) // n)
    return [(pos, anc, der) for pos, (anc, der) in rows[::step][:n]]


# ── the parser: what becomes a row ──────────────────────────────────────────────────────────────────────────────

def test_a_reference_block_over_a_table_position_gives_a_row_with_the_references_base_the_blocks_depth_and_its_span(tmp_path, floor_off):
    (p1, anc1, _d1), = ordinary_markers(1)
    snps, profile = read(tmp_path, [block(DONOR_POS - 100, DONOR_POS + 100, dp=40, min_dp=25), block(p1 - 50, p1 + 50, dp=30)])
    donor, plain = snps.loc[y_reference.y_key(DONOR_POS)], snps.loc[y_reference.y_key(p1)]
    assert (donor["source"], donor["alt_dosage"], donor["depth"], donor["block_span"]) == ("wgs_refblock", 0, 25, f"{DONOR_POS - 100}-{DONOR_POS + 100}")
    assert donor["ref_base"] == DONOR_REF != DONOR_ANC, f"the GRCh38 reference carries the derived allele at {DONOR_MARKER}, the donor's own line, not the table's ancestral {DONOR_ANC}"
    assert plain["ref_base"] == anc1 and plain["depth"] == 30
    assert pd.isna(donor["genotype"]) or donor["genotype"] is None, "a block writes no allele string: the dosage and the reference base carry it"
    assert profile["y_tree_refblock_rows"] == 2


@pytest.mark.parametrize("dp, min_dp", [(7, 7), (30, 5), (None, None)])
def test_a_block_below_the_depth_floor_or_with_no_depth_gives_no_row(tmp_path, dp, min_dp, floor_off):
    snps, profile = read(tmp_path, [block(DONOR_POS - 10, DONOR_POS + 10, dp=dp, min_dp=min_dp)])
    assert y_reference.y_key(DONOR_POS) not in snps.index
    assert profile.get("y_tree_refblock_rows", 0) == 0 and profile.get("y_tree_block_below_depth_floor", 0) == 1


def test_an_explicit_call_at_a_table_position_becomes_a_one_allele_row_and_a_filtered_heterozygous_or_indel_record_does_not(tmp_path, floor_off):
    (p1, anc1, der1), (p2, anc2, der2), (p3, anc3, der3), (p4, anc4, der4) = ordinary_markers(4)
    records = sorted([snv(p1, anc1, der1), snv(p2, anc2, der2, gt="0/1"), snv(p3, anc3, der3, flt="LowQual"), f"chrY\t{p4}\t.\t{anc4}\t{anc4}{der4}\t50\tPASS\t.\tGT:DP\t1:30"],
                     key=lambda r: int(r.split("\t")[1]))
    snps, profile = read(tmp_path, records)
    row = snps.loc[y_reference.y_key(p1)]
    assert (row["y_call"], row["source"]) == (der1, "wgs_ytree"), "the call is kept in `y_call`"
    assert row["genotype"] is None, "and not as a genotype, which the sex rule and every other generic reader of the frame would count"
    for p in (p2, p3, p4):
        assert y_reference.y_key(p) not in snps.index, p
    assert (profile["y_tree_explicit_rows"], profile["y_tree_unreadable_records"], profile["y_tree_filtered_records"]) == (1, 2, 1)
    assert not any(v == "wgs_unreconciled" for v in snps["source"]), "no unreconciled marker is written for a Y-tree position"


def test_a_grch37_file_gets_no_y_tree_rows_because_the_table_has_no_grch37_positions(tmp_path):
    (p1, anc1, der1), = ordinary_markers(1)
    snps, profile = read(tmp_path, [block(p1 - 50, p1 + 50), snv(DONOR_POS + 10_000, "A", "G")], build="grch37")
    assert not any(str(i).startswith("Y:") for i in snps.index)
    assert not [k for k in profile if k.startswith("y_tree")]


def test_the_curated_counter_still_counts_curated_rows_only_and_a_position_the_frame_already_holds_is_not_written_twice(tmp_path, floor_off):
    (p1, anc1, der1), = ordinary_markers(1)
    snps, profile = read(tmp_path, [snv(p1, anc1, der1), "chr1\t230710048\t.\tT\tC\t50\tPASS\t.\tGT\t0/1"])
    assert profile["backfilled"] == 1 and profile["y_tree_explicit_rows"] == 1 and snps.loc["rs699"]["genotype"] is not None
    # a frame that already holds a chrY row at that position (the rsID reader read it) is not given a second one
    held = pd.DataFrame([{"rsid": "rs_held", "chrom": "Y", "pos": p1, "genotype": der1}]).set_index("rsid")
    path = tmp_path / "again.vcf"
    path.write_text("\n".join([*HEADER, snv(p1, anc1, der1)]) + "\n")
    again, prof2 = genome_input.enrich_and_profile_vcf(held, str(path), "grch38")
    assert y_reference.y_key(p1) not in again.index and not prof2.get("y_tree_explicit_rows")


def test_a_commercial_build_without_the_table_or_the_sidecar_back_fills_nothing_on_the_y_tree(tmp_path, monkeypatch):
    monkeypatch.setattr(y_reference, "grch38_positions", lambda: {})
    snps, profile = read(tmp_path, [block(DONOR_POS - 10, DONOR_POS + 10), snv(DONOR_POS + 5_000, "A", "G")])
    assert not any(str(i).startswith("Y:") for i in snps.index) and not [k for k in profile if k.startswith("y_tree")]


# ── the Y call: what the new rows make readable ─────────────────────────────────────────────────────────────────

def _call(snps):
    return Y.analyze_y_haplogroup(snps)


def test_a_sample_identical_to_the_reference_is_called_as_the_references_own_lineage_not_as_ancestral(tmp_path, monkeypatch):
    donor = block(2_781_480, 56_887_902, dp=30)               # one block over the whole non-pseudo-autosomal Y: the reference man himself
    after = _call(read(tmp_path, [donor])[0])
    monkeypatch.setattr(y_reference, "grch38_positions", lambda: {})
    before = _call(read(tmp_path, [donor])[0])
    assert before["terminal_haplogroup"] == "R1b1a1b" and before["status"] == "under_resolved"        # only the curated registry's blocks could speak
    assert after["terminal_haplogroup"] == "R1b1a1b1a1a2" and after["contradictions"] == []
    # E-253: the donor himself stops above `R1b1a1b1a1a2b`, which the file does not settle: the table's S28 reads derived at the reference's own base (the table lists the position as `other_strand`) while L356 reads
    # ancestral, so the child is in conflict. Every other child was excluded by the reference blocks (they are not listed as not tested; before the same resolver was used for that list, all eight were).
    assert after["status"] == "under_resolved" and after["path"][-1]["untested_children"] == ["R1b1a1b1a1a2b"]
    assert [c["haplogroup"] for c in after["not_tested_branches"]] == ["R1b1a1b1a1a2b", "R1b1a1b1a1a2h"], "h has only a strand-ambiguous marker (A to T): left to the unorientable clades"
    assert (after["n_markers_confirmed"], after["n_markers_on_path"]) == (16, 16), "every level of the path is confirmed: the donor's own markers vote derived, every other one ancestral"
    assert len(after["haplogroup_path"].split(" > ")) > len(before["haplogroup_path"].split(" > "))
    assert after["y_snp_count"] > 60_000, "a reference block is a statement about every position it covers, and now it is counted as one"


def test_a_man_whose_own_calls_differ_from_the_reference_at_a_donor_line_marker_reads_ancestral_there(tmp_path, floor_off):
    # the reference carries the derived allele at a donor-line marker. A man with the ancestral one there has a variant record, and it must vote ancestral, not be lost
    snps, _ = read(tmp_path, [snv(DONOR_POS, DONOR_REF, DONOR_ANC)])
    assert snps.loc[y_reference.y_key(DONOR_POS)]["y_call"] == DONOR_ANC
    rsid_map, pos_map = Y._build_lookup(snps)
    assert pos_map[DONOR_POS] == DONOR_ANC


LINEAGE = ("CT", "CF", "F", "IJK", "K", "K2", "P", "R", "R1", "R1b", "R1b1a1b")


def _rsid_nodes(node=None):
    node = Y.HAPLOGROUP_TREE if node is None else node
    yield node
    for child in node.get("children", []):
        yield from _rsid_nodes(child)


def _array_rows() -> list[dict]:
    """The backbone's rsID'd markers as a chip would type them: derived on the R1b1a1b path, ancestral elsewhere, at the GRCh37 positions the table stores."""
    rows = []
    for node in _rsid_nodes():
        for _name, rsid, pos, anc, der in node.get("markers", []):
            if rsid and pos:
                rows.append({"rsid": rsid, "chrom": "Y", "pos": pos, "genotype": (der if node["haplogroup"] in LINEAGE else anc).upper(), "source": "explicit"})
    return rows


def test_a_chip_frame_and_a_variant_only_callset_give_the_same_y_call_with_or_without_the_new_reader(monkeypatch):
    rows = _array_rows()
    assert len(rows) >= 40
    chip = assay.stamp(pd.DataFrame(rows).set_index("rsid"), assay.ARRAY)
    chip.attrs["build"] = "grch37"
    variant_only = assay.stamp(pd.DataFrame(rows).assign(source="wgs").set_index("rsid"), assay.WGS)
    variant_only.attrs.update({"build": "grch37", "variant_only_callset": True})
    on = [_call(chip), _call(variant_only)]
    assert on[0]["status"] != "no_y_data" and on[0]["y_snp_count"] >= 40
    monkeypatch.setattr(y_reference, "grch38_positions", lambda: {})
    off = [_call(chip), _call(variant_only)]
    assert on == off


def test_an_rsidless_y_marker_reaches_the_resolver_only_through_a_row_the_reader_wrote(monkeypatch):
    seen = []
    from core import locus_resolution as L
    real = L.resolve_locus
    monkeypatch.setattr(L, "resolve_locus", lambda df, key, **kw: (seen.append(key), real(df, key, **kw))[1])
    chip = assay.stamp(pd.DataFrame(_array_rows()).set_index("rsid"), assay.ARRAY)
    chip.attrs["build"] = "grch38"
    _call(chip)
    assert not [k for k in seen if y_reference.is_y_key(k)], "no row, no resolver call, and so no callable-region mask is consulted for a Y position"


# ── the sidecar and the module that reads it ────────────────────────────────────────────────────────────────────

def test_the_sidecar_lists_only_table_positions_with_a_valid_base_and_its_header_counts_agree_with_its_rows():
    rule = y_reference.rule_base()
    ex = y_reference.exceptions()
    assert ex and set(ex) <= set(rule)
    assert set(ex.values()) <= set("ACGTN")
    assert all(ex[p] != rule[p] for p in ex), "a row is listed only where the reference is not the rule's base"
    head = [ln for ln in y_reference.SIDECAR.read_text().splitlines() if ln.startswith("#")]
    assert f"{len(rule):,} distinct positions of the table and of the backbone's coordinates (D8e); {len(ex)} listed here" in " ".join(head)


def test_the_reference_carries_the_derived_allele_at_the_donors_own_markers_and_the_ancestral_one_elsewhere():
    assert y_reference.reference_base(M269) == "C"                  # the donor is R1b: derived C, table ancestral T
    assert y_reference.reference_base(DONOR_POS) == DONOR_REF
    (p1, anc1, _d1), = ordinary_markers(1)
    assert y_reference.reference_base(p1) == anc1
    yp = y_reference.grch38_positions()[DONOR_POS]
    assert (yp.ref, yp.ancestral) == (DONOR_REF, DONOR_ANC) and DONOR_MARKER in yp.markers


def test_every_position_offered_has_one_reference_base_and_a_record_that_is_a_well_formed_snv():
    for pos, yp in list(y_reference.grch38_positions().items())[::500]:
        rec = genome_input._YTreeRecord(yp)
        assert rec.rsid == y_reference.y_key(pos) and len(rec.ref) == 1 and len(rec.alt) == 1 and rec.ref != rec.alt and rec.chrom == "Y"
    assert y_reference.is_y_key("Y:123") and not y_reference.is_y_key("rs123") and not y_reference.is_y_key("Y:") and not y_reference.is_y_key(None)


def test_the_sidecar_is_what_the_builder_derives_from_the_reference_sequence_when_that_sequence_is_on_the_machine(tmp_path):
    from pathlib import Path

    from tools.builders import build_y_reference_bases as B
    fasta = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "/nonexistent-public-data")) / "reference" / "genome" / "GRCh38.fa"
    if not (fasta.exists() and Path(str(fasta) + ".fai").exists()):
        pytest.skip("the GRCh38 reference is not on this machine")
    seq = B.read_chry(fasta)
    assert B.render(seq, fasta.name) == y_reference.SIDECAR.read_text(encoding="utf-8")
    ex = y_reference.exceptions()
    assert all(ex.get(p, base) == seq[p - 1] for p, base in y_reference.rule_base().items()), "the rule and the sidecar give the sequence's base at every table position"


def test_the_block_search_keeps_the_positions_beside_the_pairs_so_a_large_table_is_not_rebuilt_per_record():
    reg = {("Y", p): object() for p in range(1000, 200_000, 7)}
    idx = genome_input._sorted_positions_by_chrom(reg)
    assert isinstance(idx["Y"], genome_input._SortedPositions) and idx["Y"].positions == [t[0] for t in idx["Y"]]
    got = [p for p, _r in genome_input._positions_in_block(idx, "Y", 5000, 5030)]
    assert got == [p for p in range(1000, 200_000, 7) if 5000 <= p <= 5030]
    assert genome_input._positions_in_block(idx, "9", 1, 10) == ()


def test_the_sidecar_is_registered_with_the_table_so_a_commercial_build_drops_both():
    from core.data_licence import ASSETS
    asset = ASSETS["y_phylogeny"]
    assert "data/y_reference_bases.tsv" in asset.bundle_paths and "data/y_phylogeny.tsv" in asset.bundle_paths


# ── the evidence floor, and the sex rule ────────────────────────────────────────────────────────────────────────

def _positions_in(lo: int, hi: int) -> int:
    return sum(1 for p in y_reference.grch38_positions() if lo <= p <= hi)


def test_a_file_with_only_the_few_positions_a_womans_mismapped_reads_cover_is_read_as_it_was_before_the_y_tree_was_back_filled(tmp_path):
    # the X-transposed region: 3 megabases that hold hundreds of table positions, as a woman's gVCF has at depth 8 or more
    assert _positions_in(3_000_000, 6_000_000) >= 500
    snps, profile = read(tmp_path, [block(3_000_000, 6_000_000, dp=30), block(11_000_000, 11_300_000, dp=30)])
    assert not any(str(i).startswith("Y:") for i in snps.index)
    assert profile["y_tree_withheld"]["megabases"] < y_reference.MIN_MEGABASES and "y_tree_refblock_rows" not in profile
    res = _call(snps)
    assert res["status"] != "partial" and res["y_snp_count"] < 10, "what a file with no Y evidence got before the Y tree was back-filled (a few curated rows), not 'partial' on hundreds of positions"
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(y_reference, "grch38_positions", lambda: {})
        before = _call(read(tmp_path, [block(3_000_000, 6_000_000, dp=30), block(11_000_000, 11_300_000, dp=30)])[0])
    assert res == before, "and exactly that"
    # and a file with a handful of positions is withheld on the count
    few, p2 = read(tmp_path, [block(DONOR_POS - 50, DONOR_POS + 50)])
    assert not any(str(i).startswith("Y:") for i in few.index) and p2["y_tree_withheld"]["positions"] < y_reference.MIN_POSITIONS


def test_a_file_that_covers_the_whole_y_clears_the_floor_and_its_rows_are_kept(tmp_path):
    snps, profile = read(tmp_path, [block(2_781_480, 56_887_902, dp=30)])
    assert profile["y_tree_refblock_rows"] > 70_000 and "y_tree_withheld" not in profile
    assert y_reference.clears_the_floor(range(2_000_000, 27_000_000, 40_000)) and not y_reference.clears_the_floor(range(3_000_000, 6_000_000, 1000))
    assert not y_reference.clears_the_floor(range(2_000_000, 27_000_000, 1_000_000)), "25 positions spread along the Y are still too few"
    assert y_reference.MIN_POSITIONS == 500 and y_reference.MIN_MEGABASES == 10, "the numbers the notes cite: four women at 92 to 120 positions in 4 to 5 megabases, three men at 3,126 or more in 21 to 22"


def test_explicit_y_calls_never_count_as_chry_genotypes_so_a_mismapped_file_cannot_read_male_from_them(tmp_path):
    from core import qc
    markers = spread_markers(160)
    assert len(markers) == 160 and len({p // 1_000_000 for p, _a, _d in markers}) >= y_reference.MIN_MEGABASES
    snps, profile = read(tmp_path, [snv(p, anc, der) for p, anc, der in markers])
    assert y_reference.MIN_POSITIONS > 160, "these 160 calls are below the position floor on their own"
    assert profile.get("y_tree_withheld", {}).get("positions") == 160, "so the floor withholds them: the explicit rows alone are not enough Y"
    assert not any(str(i).startswith("Y:") for i in snps.index)
    snps, profile = read(tmp_path, [snv(p, anc, der) for p, anc, der in markers] + [block(2_781_480, 56_887_902, dp=30)])
    assert profile["y_tree_explicit_rows"] == 160 and profile["y_tree_explicit_rows"] > 100, "more than the 100 homozygous chrY calls the sex rule reads as male"
    hom, called, _xc, _xh = qc._sex_chrom_calls(snps)
    assert (hom, called) == (0, 0)
    assert qc.sex_from_calls(snps) not in ("male", "female"), "the sex rule gets no Y evidence from these rows, so a mismapped file cannot read male (the VCF's own X decides, as before)"
    # the Y walk still reads them
    _rsid_map, pos_map = Y._build_lookup(snps)
    assert len(pos_map) == 160 and pos_map[markers[0][0]] == markers[0][2]
