"""The novel-variant screen on a GRCh37 genome (ledger E-873 and E-872, found by the project-input rehearsal on main aa22097fc, 2026-12-06).

E-873 (S0). The two published AlphaMissense tables spell their classes differently: the hg38 file says likely_benign / ambiguous / likely_pathogenic and the hg19 file says benign / ambiguous / pathogenic.
`_score_variant` counted only "likely_pathogenic", so every GRCh37 genome read "0 predicted damaging", and the page told the person "No carried variant was predicted damaging by the available models. Reassuring
but limited" after 3,831,406 variants were queried (GRCh38 finds 328 for the same person). The class names are now one vocabulary from the parse on (`canonical_am_class`), and a screen that could not read its
tables (a class name it does not know, no table row met by a genome-sized input, nothing queried) says so instead of reassuring.

E-872 (S3, in the same tip). On GRCh37 the screen said "no gnomAD table installed" where a GRCh38 table IS installed and was refused. It now says no GRCh37 table is installed and that the GRCh38 one was
refused; the variants stay in the "frequency not established" bucket and are never described as rare.

Synthetic tables and genomes only (a handful of rows written in each table's own dialect). The text of the "Reassuring but limited" sentence is unchanged: only the condition under which it is shown is new.
"""
from __future__ import annotations

import pytest

from risk import gene_rare_variants as G
from risk import novel_variants as nv

pysam = pytest.importorskip("pysam")

#: each table's own spelling of the three classes
DIALECT = {"hg19": {"likely_pathogenic": "pathogenic", "likely_benign": "benign", "ambiguous": "ambiguous"},
           "hg38": {"likely_pathogenic": "likely_pathogenic", "likely_benign": "likely_benign", "ambiguous": "ambiguous"}}

ROWS = [("1", 1000, "C", "T", "0.9700", "likely_pathogenic"), ("1", 2000, "G", "A", "0.9500", "likely_pathogenic"),
        ("1", 3000, "A", "C", "0.0500", "likely_benign"), ("1", 4000, "T", "G", "0.5000", "ambiguous")]
CARRIED = [("1", 1000, "C", "T", "0/1"), ("1", 2000, "G", "A", "1/1"), ("1", 3000, "A", "C", "0/1"), ("1", 4000, "T", "G", "0/1")]


def _am_table(root, rows, dialect, classes=None):
    """A tabix-indexed AlphaMissense table in `dialect` (contigs spelled chr1 as the real ones are); `classes` overrides the class spelling."""
    names = classes or DIALECT[dialect]
    d = root / "alphamissense"
    d.mkdir(parents=True, exist_ok=True)
    raw = d / f"AlphaMissense_{dialect}.tsv"
    with open(raw, "w") as f:
        f.write("# Copyright 2023 DeepMind Technologies Limited\n#CHROM\tPOS\tREF\tALT\tgenome\tuniprot_id\ttranscript_id\tprotein_variant\tam_pathogenicity\tam_class\n")
        for c, p, ref, alt, score, cls in sorted(rows, key=lambda r: (r[0], int(r[1]))):
            f.write(f"chr{c}\t{p}\t{ref}\t{alt}\t{dialect}\tU1\tT1\tp.X1Y\t{score}\t{names.get(cls, cls)}\n")
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, seq_col=0, start_col=1, end_col=1, meta_char="#", force=True)
    return d


def _gnomad38(root):
    """The GRCh38 gnomAD allele-frequency table the repository installs (named for hg38); on a GRCh37 genome the screen refuses it."""
    d = root / "gnomad"
    d.mkdir(parents=True, exist_ok=True)
    raw = d / "gnomad.af_only.hg38.vcf"
    raw.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t1000\t.\tC\tT\t.\tPASS\tAF=0.0001\n")
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)


def _vcf(root, variants, contig="1"):
    p = root / "user.vcf"
    with open(p, "w") as f:
        f.write(f"##fileformat=VCFv4.2\n##contig=<ID={contig},length=249250621>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
        for c, pos, ref, alt, gt in variants:
            f.write(f"{c}\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n")
    return str(p)


def _run(tmp_path, monkeypatch, dialect, build, rows=ROWS, carried=CARRIED, classes=None, gnomad38=True):
    _am_table(tmp_path, rows, dialect, classes)
    if gnomad38:
        _gnomad38(tmp_path)
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    return nv.analyze_novel_variants(_vcf(tmp_path, carried), build)


# ── the class names, in one vocabulary ──────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("raw,expected", [("pathogenic", "likely_pathogenic"), ("benign", "likely_benign"), ("ambiguous", "ambiguous"), ("likely_pathogenic", "likely_pathogenic"),
                                          ("likely_benign", "likely_benign"), (" Pathogenic ", "likely_pathogenic"), ("LP", "LP"), ("", ""), (None, "")])
def test_canonical_class_names(raw, expected):
    assert nv.canonical_am_class(raw) == expected


def test_each_table_dialect_gives_the_same_classes_at_parse(tmp_path):
    for dialect in ("hg19", "hg38"):
        names = DIALECT[dialect]
        rows = [["chr1", "1000", "C", "T", dialect, "U1", "T1", "p.X1Y", "0.97", names["likely_pathogenic"]],
                ["chr1", "1000", "C", "T", dialect, "U1", "T2", "p.X1Y", "0.20", names["likely_benign"]]]
        assert nv._parse_alphamissense(rows, "C", "T") == (0.97, "likely_pathogenic", "U1"), dialect          # the higher-scoring transcript row, in the one vocabulary
        assert nv._parse_alphamissense([["chr1", "1", "C", "T", dialect, "U1", "T1", "p.X1Y", "0.4", names["ambiguous"]]], "C", "T")[1] == "ambiguous"


def test_the_table_files_name_their_build():
    assert nv.table_build("AlphaMissense_hg19.tsv.gz") == "grch37" and nv.table_build("AlphaMissense_hg38.tsv.gz") == "grch38"


# ── the whole path: a GRCh37 genome and the hg19 table ──────────────────────────────────────────────────────────────────────

def test_a_grch37_genome_counts_its_pathogenic_rows_and_says_rarity_was_not_tested(tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch, "hg19", "grch37")
    assert r["n_queried"] == 4 and r["n_predicted_damaging"] == 2                                 # was 0 on every GRCh37 genome (E-873)
    assert len(r["buckets"][nv.B_UNRESOLVED]) == 2 and r["n_uncertain"] == 1
    assert r["n_confirmed_rare"] == r["n_absent_from_gnomad"] == r["n_rare_or_absent_with_evidence"] == 0       # nothing is called rare without a frequency table
    assert r["screen_counted"] is True and r["n_unrecognized_class"] == 0 and r["n_table_rows_met"] == 4
    assert {f["am_class"] for f in r["buckets"][nv.B_UNRESOLVED]} == {"likely_pathogenic"}
    for f in r["buckets"][nv.B_UNRESOLVED]:
        assert f["frequency_state"] == nv.FREQUENCY_UNRESOLVED and f["frequency_label"] == "frequency not established"
        assert "GRCh37" in f["frequency_basis"] and "no allele was looked up" in f["frequency_basis"]
    assert r["frequency_screen_performed"] is False
    assert r["frequency_screen_reason"] == "no GRCh37 gnomAD frequency table is installed (the GRCh38 gnomAD table on disk was refused: it is keyed on another build)"       # E-872
    assert [x for x in r["dropped_build_mismatch"] if x.startswith("gnomAD")]                       # the refusal is still reported


def test_with_no_gnomad_table_at_all_the_reason_does_not_mention_a_refusal(tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch, "hg19", "grch37", gnomad38=False)
    assert r["frequency_screen_reason"] == "no GRCh37 gnomAD frequency table is installed" and r["n_predicted_damaging"] == 2


def test_a_grch38_genome_is_unchanged(tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch, "hg38", "grch38", gnomad38=False)
    assert r["n_predicted_damaging"] == 2 and r["screen_counted"] is True and len(r["buckets"][nv.B_UNRESOLVED]) == 2
    assert r["frequency_screen_reason"] == "no GRCh38 gnomAD frequency table is installed"


# ── a screen that could not read its tables does not count, and does not reassure ───────────────────────────────────────────

def test_a_class_name_the_code_does_not_know_is_counted_and_the_screen_could_not_count(tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch, "hg19", "grch37", classes={"likely_pathogenic": "LP", "likely_benign": "B", "ambiguous": "VUS"}, gnomad38=False)
    assert r["n_predicted_damaging"] == 0 and r["n_unrecognized_class"] == 4 and r["screen_counted"] is False


def test_a_genome_sized_input_that_meets_no_table_row_did_not_count(tmp_path, monkeypatch):
    far = [("1", 500_000 + i, "A", "C", "0/1") for i in range(nv.MIN_QUERIED_TO_EXPECT_TABLE_ROWS)]          # none of these positions is in the table
    r = _run(tmp_path, monkeypatch, "hg19", "grch37", carried=far, gnomad38=False)
    assert r["n_queried"] == nv.MIN_QUERIED_TO_EXPECT_TABLE_ROWS and r["n_table_rows_met"] == 0 and r["screen_counted"] is False


def test_a_small_input_with_no_table_row_is_still_a_count(tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch, "hg19", "grch37", carried=[("1", 700_000, "A", "C", "0/1")], gnomad38=False)
    assert r["n_predicted_damaging"] == 0 and r["screen_counted"] is True                                     # five variants that miss the table are a result, not a failure


def test_nothing_queried_is_not_a_count(tmp_path, monkeypatch):
    r = _run(tmp_path, monkeypatch, "hg19", "grch37", carried=[("1", 1000, "CA", "C", "0/1")], gnomad38=False)      # an indel only: no SNV reached a predictor
    assert r["n_queried"] == 0 and r["screen_counted"] is False


# ── the page ───────────────────────────────────────────────────────────────────────────────────────────────────────────────

def _page(result):
    from report.pages.clinical import build_novel_variants_html
    return build_novel_variants_html(result)


def test_the_page_counts_the_variants_and_says_why_rarity_was_not_tested(tmp_path, monkeypatch):
    html = _page(_run(tmp_path, monkeypatch, "hg19", "grch37"))
    assert "<strong>2</strong> carried variants predicted damaging (2 frequency not established)" in html
    assert "Rarity was not tested:" in html and "no GRCh37 gnomAD frequency table is installed (the GRCh38 gnomAD table on disk was refused" in html
    assert "none of these is described as rare" in html and 'listed as "frequency not established"' in html
    assert "Reassuring but limited" not in html and "No carried variant was predicted damaging" not in html


def test_the_page_does_not_reassure_when_the_screen_could_not_count(tmp_path, monkeypatch):
    html = _page(_run(tmp_path, monkeypatch, "hg19", "grch37", classes={"likely_pathogenic": "LP", "likely_benign": "B", "ambiguous": "VUS"}, gnomad38=False))
    assert "The screen could not count predicted-damaging variants in this file, so no result is given." in html
    assert "4 predictor rows carried a class name this version does not recognize" in html
    assert "Reassuring but limited" not in html and "No carried variant was predicted damaging" not in html


def test_the_reassurance_is_unchanged_for_a_screen_that_counted_none(tmp_path, monkeypatch):
    benign_only = [r for r in ROWS if r[5] != "likely_pathogenic"]
    html = _page(_run(tmp_path, monkeypatch, "hg19", "grch37", rows=benign_only, carried=[c for c in CARRIED if c[1] in (3000, 4000)], gnomad38=False))
    assert "<strong>No carried variant was predicted damaging by the available models.</strong> Reassuring but limited: this is a computational screen; read the note below." in html
    assert "could not count" not in html


def test_an_older_result_without_the_new_keys_renders_as_before():
    old = {"available": True, "n_predicted_damaging": 0, "n_queried": 5, "buckets": {}, "bucket_labels": {}, "predictors_used": [], "screen_scope": "single-nucleotide missense variants"}
    html = _page(old)
    assert "Reassuring but limited" in html and "could not count" not in html and "Rarity was not tested" not in html


# ── the gene-level reader of the same table ─────────────────────────────────────────────────────────────────────────────────

def test_the_gene_level_reader_words_the_hg19_classes(tmp_path, monkeypatch):
    _am_table(tmp_path, ROWS, "hg19")
    monkeypatch.setattr(nv, "REFERENCE_DIR", tmp_path)
    p = next(x for x in nv._registry() if x.name == "AlphaMissense")
    assert p.resolve("grch37")
    assert G._alphamissense({"AlphaMissense": p}, "1", 1000, "C", "T")["words"] == "predicted to damage the protein"          # was "not classified"
    assert G._alphamissense({"AlphaMissense": p}, "1", 3000, "A", "C")["words"] == "predicted to be tolerated"
    assert G._alphamissense({"AlphaMissense": p}, "1", 4000, "T", "G")["words"] == "predicted uncertain"
