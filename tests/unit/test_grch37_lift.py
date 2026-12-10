# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The move of a GRCh37 allele to GRCh38 in the Neurodevelopment section's 38 genes, and the table behind it (D28b).

SYNTHETIC CHAINS AND GENOMES -- NOT A REAL PERSON. The user's own files are GRCh37, and the rare-variant list reads GRCh38 tables and models, so every GRCh37 allele is moved first. What is held here: the table builder keeps a stretch only where one chain
maps it one to one on the same chromosome and strand; the lifter moves an allele only when all its reference bases lie in one stretch and the GRCh38 genome holds them at the new place; an insertion or deletion is written the way gnomAD writes it; what cannot
be moved is left out and counted, never looked up at a guess; and the vendored table is the one built from the recorded chain, covers the genes' spans, and was checked against ClinVar's own two assemblies.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os
import random
from pathlib import Path

import pysam
import pytest

from risk import grch37_lift as L
from tools.builders import build_grch37_gene_lift as B
from tools.builders.lift_y_positions import Block

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "intelligence_transcripts"


def _block(q_start, q_end, t_start, score=1000, chain="1", name="chr7", strand="+", t_name="chr7"):
    return Block(t_start, t_start + (q_end - q_start), q_start, q_end, score, chain, name, strand, t_name)


# ── the builder: which stretches move ────────────────────────────────────────────────────────────────────────────────

def test_a_stretch_moves_through_one_chain_and_a_gap_in_the_chain_leaves_a_hole():
    blocks = [_block(100, 200, 130), _block(210, 300, 240)]            # an insertion of 10 bases in GRCh37 between them
    segs, out = B.resolve(blocks, "7", 100, 300)
    assert segs == [(100, 200, 30), (210, 300, 30)] and out["no_block"] == 10


def test_adjacent_stretches_with_the_same_offset_are_one_segment():
    segs, _ = B.resolve([_block(100, 200, 130), _block(200, 300, 230)], "7", 100, 300)
    assert segs == [(100, 300, 30)]


def test_where_chains_overlap_the_higher_score_wins_and_equal_scores_that_disagree_leave_the_stretch_out():
    low, high = _block(100, 300, 500, score=10, chain="a"), _block(150, 250, 700, score=99, chain="b")
    segs, _ = B.resolve([low, high], "7", 100, 300)
    assert segs == [(100, 150, 400), (150, 250, 550), (250, 300, 400)]
    tie1, tie2 = _block(100, 300, 500, score=50, chain="a"), _block(150, 250, 700, score=50, chain="b")
    segs, out = B.resolve([tie1, tie2], "7", 100, 300)
    assert segs == [(100, 150, 400), (250, 300, 400)] and out["ambiguous"] == 100
    same_place = [_block(100, 300, 500, score=50, chain="a"), _block(150, 250, 550, score=50, chain="b")]
    assert B.resolve(same_place, "7", 100, 300)[0] == [(100, 300, 400)], "two chains that agree are not a conflict"


def test_a_stretch_whose_best_chain_is_on_another_chromosome_or_the_other_strand_is_not_moved():
    other_contig = _block(100, 200, 130, t_name="chr9")
    reverse = _block(300, 400, 330, strand="-")
    segs, out = B.resolve([other_contig, reverse, _block(200, 300, 230)], "7", 100, 400)
    assert segs == [(200, 300, 30)] and out["other_contig_or_strand"] == 200
    better_elsewhere = [_block(100, 200, 130, score=10), _block(100, 200, 9000, score=99, t_name="chr9")]
    assert B.resolve(better_elsewhere, "7", 100, 200)[0] == [], "the best chain decides, even when a worse one would have moved it"


def test_the_chain_file_is_read_in_the_builders_own_form(tmp_path):
    chain = tmp_path / "c.chain.gz"
    with gzip.open(chain, "wt") as fh:
        fh.write("chain 5000 chr7 1000 + 100 360 chr7 1100 + 130 400 1\n100 10 20\n150\n\n")      # 100 matching bases, 10 extra in the target and 20 in the query, then 150
    blocks = B.read_blocks(chain, target=None, query=None)
    assert [(b.q_start, b.q_end, b.t_start, b.t_end, b.t_name, b.q_name, b.q_strand) for b in blocks] == [(130, 230, 100, 200, "chr7", "chr7", "+"), (250, 400, 210, 360, "chr7", "chr7", "+")]
    table, counts = B.derive(blocks, {"7": [(131, 300)]})
    assert table == {"7": [(130, 230, -30), (250, 300, -40)]}, table
    assert counts == {"bases_in_spans": 170, "bases_moved": 150, "no_block": 20, "other_contig_or_strand": 0, "ambiguous": 0}


def test_spans_come_from_the_markers_file_widened_merged_and_per_chromosome():
    spans = B.gene_spans()
    assert set(spans) == {"1", "2", "3", "4", "6", "7", "8", "9", "10", "11", "12", "14", "16", "17", "18", "19", "20", "22", "X"}
    for c, iv in spans.items():
        assert all(a < b for a, b in iv) and all(iv[i][1] < iv[i + 1][0] for i in range(len(iv) - 1)), c


# ── the lifter ───────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_position_moves_by_its_segments_offset_and_a_span_must_stay_inside_one_segment():
    t = L.LiftTable({"7": [(100, 200, 30), (210, 300, -5)]})
    assert t.to_grch38("7", 101) == 131 and t.to_grch38("chr7", 200) == 230, "1-based in and out; a chr prefix is read"
    assert t.to_grch38("7", 100) is None and t.to_grch38("7", 201) is None, "one base before the first and one after the last"
    assert t.to_grch38("7", 198, span=4) is None and t.to_grch38("7", 198, span=3) == 228, "a deletion's reference bases must all be inside"
    assert t.to_grch38("7", 205) is None and t.to_grch38("7", 211) == 206 and t.to_grch38("8", 150) is None and t.to_grch38("7", 150, span=0) is None


def _genome(tmp_path, contig="7", n=600, seed=3, replace=None):
    rnd = random.Random(seed)
    seq = [rnd.choice("ACGT") for _ in range(n)]
    for i, b in (replace or {}).items():
        seq[i] = b
    path = tmp_path / "GRCh38.fa"
    path.write_text(f">{contig}\n" + "".join(seq) + "\n")
    pysam.faidx(str(path))
    return path, "".join(seq)


def test_an_allele_moves_only_where_the_grch38_genome_holds_its_reference_bases(tmp_path):
    path, g = _genome(tmp_path)
    table = L.LiftTable({"7": [(40, 400, 30)]})                          # GRCh37 1-based p is GRCh38 p + 30 inside the segment
    ok = {"chrom": "7", "pos": 100, "ref": g[129], "alt": "A" if g[129] != "A" else "C", "zygosity": "heterozygous"}
    wrong_ref = {"chrom": "chr7", "pos": 101, "ref": "A" if g[130] != "A" else "C", "alt": "T", "zygosity": "homozygous"}
    outside = {"chrom": "7", "pos": 10, "ref": "A", "alt": "T", "zygosity": "heterozygous"}
    span_leaves = {"chrom": "7", "pos": 400, "ref": g[429] + g[430], "alt": g[429], "zygosity": "heterozygous"}   # its second base is past the segment
    moved, left = L.lift_alleles({"G": [ok, wrong_ref, outside, span_leaves]}, path, table)
    assert [m["pos"] for m in moved["G"]] == [100] and moved["G"][0]["grch38"] == {"chrom": "7", "pos": 130, "ref": g[129], "alt": ok["alt"]}
    assert moved["G"][0]["zygosity"] == "heterozygous" and moved["G"][0]["chrom"] == "7", "the file's own fields are kept"
    assert left == {"moved": 1, "no_segment": 2, "reference_differs": 1, "no_contig": 0}


def test_the_genome_may_name_its_chromosomes_with_or_without_chr(tmp_path):
    path, g = _genome(tmp_path, contig="chr7")
    table = L.LiftTable({"7": [(40, 400, 30)]})
    a = {"chrom": "7", "pos": 100, "ref": g[129], "alt": "T" if g[129] != "T" else "A", "zygosity": "heterozygous"}
    moved, left = L.lift_alleles({"G": [a]}, path, table)
    assert moved["G"][0]["grch38"]["chrom"] == "7" and left["moved"] == 1
    other = {"chrom": "7", "pos": 100, "ref": g[129], "alt": "C", "zygosity": "heterozygous"}
    elsewhere = tmp_path / "other"
    elsewhere.mkdir()
    path2, _ = _genome(elsewhere, contig="8")
    moved, left = L.lift_alleles({"G": [other]}, path2, table)
    assert moved["G"] == [] and left["no_contig"] == 1


def test_an_insertion_or_deletion_is_written_the_way_gnomad_writes_it_after_the_move(tmp_path):
    seq = "ACGTTTTTTGACCA" + "G" * 6 + "ATCG"
    path = tmp_path / "GRCh38.fa"
    path.write_text(">7\n" + seq + "\n")
    pysam.faidx(str(path))
    fa = pysam.FastaFile(str(path))
    # a one-base deletion in the run of six T (1-based 4..9), written right-aligned: the leftmost form takes the anchor G before the run (1-based 3)
    assert L.left_normalize(fa, "7", 8, "TT", "T") == (3, "GT", "G")
    assert L.left_normalize(fa, "7", 5, "TT", "T") == (3, "GT", "G"), "any base of the run gives the same form"
    # an insertion of one more G in the run of six G (1-based 15..20), written after its last base: the anchor is the A before the run (1-based 14)
    assert L.left_normalize(fa, "7", 20, "G", "GG") == (14, "A", "AG")
    assert L.left_normalize(fa, "7", 7, "T", "C") == (7, "T", "C"), "a substitution is returned as it is"
    assert L.left_normalize(fa, "7", 2, "CG", "C") == (2, "CG", "C"), "an allele with nothing to shift stays"
    assert L.left_normalize(fa, "7", 1, "AC", "A") == (1, "AC", "A"), "it never moves before the first base"
    fa.close()


def test_the_loader_reads_the_vendored_table_and_knows_only_the_chromosomes_of_the_genes():
    t = L.load_table()
    spans = {g["gene"]: g["span_grch37"] for g in json.loads((ROOT / "data" / "intelligence_markers.json").read_text())["genes"]}
    foxp2, kdm5c = spans["FOXP2"], spans["KDM5C"]
    assert t.to_grch38("7", (int(foxp2["start"]) + int(foxp2["end"])) // 2) is not None and t.to_grch38("chrX", (int(kdm5c["start"]) + int(kdm5c["end"])) // 2) is not None
    assert t.to_grch38("MT", 100) is None and t.to_grch38("5", 100_000_000) is None, "no gene of the 38 is on chromosome 5"


# ── the vendored table ───────────────────────────────────────────────────────────────────────────────────────────────

def _segments():
    seg: dict[str, list[tuple[int, int, int]]] = {}
    header = []
    with gzip.open(DATA / "lift_grch37_to_grch38.tsv.gz", "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                header.append(line)
            elif not line.startswith("contig"):
                c, a, b, o = line.rstrip("\n").split("\t")
                seg.setdefault(c, []).append((int(a), int(b), int(o)))
    return seg, "".join(header)


def test_the_vendored_table_says_which_chain_it_was_built_from_and_that_is_the_chain_the_notes_recorded():
    _, header = _segments()
    assert "hg38ToHg19.over.chain.gz, 1,246,411 bytes, SHA-256 14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1" in header
    assert "bases_in_spans 10,255,488, bases_moved 10,255,435, no_block 53, other_contig_or_strand 0, ambiguous 0" in header


def test_the_vendored_segments_are_sorted_do_not_overlap_and_cover_every_genes_grch37_span():
    seg, _ = _segments()
    for c, rows in seg.items():
        assert rows == sorted(rows) and all(rows[i][1] <= rows[i + 1][0] for i in range(len(rows) - 1)), c
    table = L.load_table()
    for g in json.loads((ROOT / "data" / "intelligence_markers.json").read_text())["genes"]:
        s = g["span_grch37"]
        a, b = int(s["start"]), int(s["end"])
        moved = sum(1 for p in range(a, b + 1, 997) if table.to_grch38(s["chrom"], p) is not None)
        total = len(range(a, b + 1, 997))
        assert moved / total > 0.999, (g["gene"], moved, total)
        # the gene's two spans differ by one offset or a few (GRCh37 and GRCh38 of the same gene), and the move of its first base lands inside the GRCh38 span's neighborhood
        first = table.to_grch38(s["chrom"], a + 1000)
        s38 = g["span_grch38"]
        assert first is not None and int(s38["start"]) - 50_000 <= first <= int(s38["end"]) + 50_000, g["gene"]


def test_the_move_was_checked_against_clinvars_two_assemblies_and_the_numbers_are_held_here():
    v = json.loads((DATA / "lift_validation.json").read_text())
    assert (v["in_both"], v["moved"], v["not_moved"]) == (27284, 27284, 0)
    assert v["equal_to_clinvars_grch38_allele"] == 27283 and v["different_from_clinvars_grch38_allele"] == 1
    assert v["by_kind"] == {"snv/equal": 23686, "indel/equal": 3597, "indel/different": 1}
    assert v["left_out_by_reason"] == {"no_segment": 0, "reference_differs": 0, "no_contig": 0}
    assert "CUX1" in v["the_one_difference"]


@pytest.mark.skipif(not os.environ.get("GENOMELENS_HG38TOHG19_CHAIN"), reason="set GENOMELENS_HG38TOHG19_CHAIN to the UCSC chain to re-derive the table")
def test_the_vendored_table_is_what_the_recorded_chain_gives(tmp_path):
    chain = Path(os.environ["GENOMELENS_HG38TOHG19_CHAIN"])
    assert hashlib.sha256(chain.read_bytes()).hexdigest() == "14a712e8e147d9fc8e9d87d51977b46f6f8ddb93efbe5d0843d86b6205f587b1"
    built = next(ln for ln in _segments()[1].splitlines() if ln.startswith("# Chain:")).split("Built ")[1].split(".")[0]
    out = tmp_path / "lift.tsv.gz"
    assert B.main(["--chain", str(chain), "--out", str(out), "--built", built]) == 0
    assert out.read_bytes() == (DATA / "lift_grch37_to_grch38.tsv.gz").read_bytes()
