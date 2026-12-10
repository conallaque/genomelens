# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The rare-variant scan of the Neurodevelopment section's genes (`risk/gene_rare_variants.py`, D28).

SYNTHETIC TABLES AND A TOY GENE -- NOT A REAL PERSON. The scan lists, per gene, every variant the file carries that gnomAD calls rare (frequency of 1% or under) or has not seen, with its consequence on the protein, its gnomAD frequency, the scores of the
predictor tables on disk and its ClinVar status. What is held here: the frequency rule at its boundary, that a variant whose frequency could not be established is never listed as rare, that the predictor tables follow the novel-variant registry's rules
(the file's build, the license), that the consequence is the transcript model's and the protein change AlphaMissense's where there is no model, that ClinVar's status comes from the ClinVar screen's own result, and that nothing is added up.
"""
from __future__ import annotations

import hashlib
import random

import pysam
import pytest

from risk import gene_rare_variants as G
from risk import novel_variants as NV
from risk.gene_detection import seq
from risk.gene_detection.transcript import GeneModel

L = 520
EXONS = [(101, 160), (221, 280), (341, 400)]


def _toy_model() -> tuple[list[str], GeneModel]:
    rnd = random.Random(7)
    s = ["N"] + [rnd.choice("ACGT") for _ in range(L)]
    mrna_pos = [g for lo, hi in EXONS for g in range(lo, hi + 1)]
    m = [s[g] for g in mrna_pos]
    m[10:13] = list("ATG")
    for i in range(13, 157, 3):
        if "".join(m[i:i + 3]) in ("TAA", "TAG", "TGA"):
            m[i:i + 3] = list("GCT")
    m[157:160] = list("TAA")
    for i, g in enumerate(mrna_pos):
        s[g] = m[i]
    prot = seq.translate("".join(m[10:160]))[:-1]
    d = {"symbol": "TOYP", "chrom": "7", "strand": 1, "ensembl_transcript": "ENST0.1", "refseq_transcript": "NM_TOY.1", "protein_length": len(prot),
         "protein_sha256": hashlib.sha256(prot.encode()).hexdigest(), "exons": [list(e) for e in EXONS], "cds": {"start": mrna_pos[10], "end": mrna_pos[159]},
         "windows": [[1, L, "".join(s[1:])]]}
    return s, GeneModel(d)


@pytest.fixture(scope="module")
def toy():
    return _toy_model()


def _substitution(s, model, want):
    """The first single-base change in the CDS whose consequence is `want`: (pos, ref, alt)."""
    for pos in range(int(model.cds_start_g), int(model.cds_end_g) + 1):
        if not any(lo <= pos <= hi for lo, hi in EXONS):
            continue
        for alt in "ACGT":
            if alt != s[pos]:
                ann = model.annotate(pos, s[pos], alt)
                if ann and ann.consequence == want:
                    return pos, s[pos], alt
    raise AssertionError(want)


def _write_tables(root, gnomad_rows, am_rows=(), revel_rows=(), spliceai_rows=(), build_token="hg38"):
    (root / "gnomad").mkdir(parents=True, exist_ok=True)
    g = root / "gnomad" / f"gnomad.af_only.{build_token}.vcf"
    g.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n" + "".join(f"chr7\t{p}\t.\t{r}\t{a}\t.\t.\tAF={af}\n" for p, r, a, af in sorted(gnomad_rows)))
    pysam.tabix_index(str(g), preset="vcf", force=True)
    if am_rows:
        (root / "alphamissense").mkdir(parents=True, exist_ok=True)
        t = root / "alphamissense" / f"AlphaMissense_{build_token}.tsv"
        t.write_text("#CHROM\tPOS\tREF\tALT\tgenome\tuniprot_id\ttranscript_id\tprotein_variant\tam_pathogenicity\tam_class\n"
                     + "".join(f"chr7\t{p}\t{r}\t{a}\t{build_token}\tP00001\tENST0.1\t{pv}\t{sc}\t{cl}\n" for p, r, a, pv, sc, cl in sorted(am_rows)))
        pysam.tabix_index(str(t), seq_col=0, start_col=1, end_col=1, meta_char="#", force=True)
    if revel_rows:
        (root / "revel").mkdir(parents=True, exist_ok=True)
        t = root / "revel" / f"revel_{build_token}.tsv"
        t.write_text("".join(f"chr7\t{p}\t{r}\t{a}\t{v}\n" for p, r, a, v in sorted(revel_rows)))
        pysam.tabix_index(str(t), seq_col=0, start_col=1, end_col=1, force=True)
    if spliceai_rows:
        (root / "spliceai").mkdir(parents=True, exist_ok=True)
        t = root / "spliceai" / f"spliceai_{build_token}.vcf"
        t.write_text("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                     + "".join(f"chr7\t{p}\t.\t{r}\t{a}\t.\t.\tSpliceAI={a}|TOYP|{d}|0.00|0.00|0.00|1|1|1|1\n" for p, r, a, d in sorted(spliceai_rows)))
        pysam.tabix_index(str(t), preset="vcf", force=True)


def _allele(pos, ref, alt, zyg="heterozygous"):
    return {"chrom": "7", "pos": pos, "ref": ref, "alt": alt, "zygosity": zyg}


def test_the_frequency_rule_at_its_boundary_and_what_is_never_called_rare(tmp_path, monkeypatch, toy):
    s, model = toy
    rows = [(100, "A", "G", "0.0002"), (110, "C", "T", "0.2"), (120, "G", "A", "0.0099"), (130, "T", "C", "0.01"), (140, "A", "C", "0.0100001"), (150, "G", "T", "0.001")]
    _write_tables(tmp_path, rows)
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    alleles = {"TOYP": [_allele(100, "A", "G"), _allele(110, "C", "T"), _allele(120, "G", "A"), _allele(130, "T", "C"), _allele(140, "A", "C"),
                        _allele(150, "G", "A"),           # a position gnomAD has, with another alternate allele: not seen
                        _allele(160, "C", "A"),           # no gnomAD record at the position: not seen
                        _allele(150, "A", "T")]}          # a REF that disagrees with gnomAD's: unresolved, never called rare
    out = G.scan(alleles, "grch38", models={"TOYP": model})
    assert out["available"] is True
    listed = {(r["pos"], r["alt"], r["gnomad"]["state"]) for r in out["genes"]["TOYP"]["rare"]}
    assert listed == {(100, "G", "CONFIRMED_RARE"), (120, "A", "CONFIRMED_RARE"), (130, "C", "CONFIRMED_RARE"), (150, "A", "ABSENT_FROM_GNOMAD"), (160, "A", "ABSENT_FROM_GNOMAD")}
    af = {(r["pos"], r["alt"]): r["gnomad"]["af"] for r in out["genes"]["TOYP"]["rare"]}
    assert af[(100, "G")] == pytest.approx(0.0002) and af[(130, "C")] == pytest.approx(0.01) and af[(150, "A")] is None, "an unseen allele carries no frequency"


def test_without_a_gnomad_table_for_the_files_build_nothing_is_scanned_and_the_reason_is_given(tmp_path, monkeypatch, toy):
    _write_tables(tmp_path, [(100, "A", "G", "0.0002")], build_token="hg19")
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_allele(100, "A", "G")]}, "grch38")
    assert out["available"] is False and "no frequency table is available for this build" in out["reason"] and "grch37" in out["reason"].lower()
    empty = tmp_path / "empty"
    empty.mkdir()
    monkeypatch.setattr(NV, "REFERENCE_DIR", empty)
    assert "no gnomAD table is installed" in G.scan({"TOYP": [_allele(100, "A", "G")]}, "grch38")["reason"]


def test_the_consequence_is_the_transcript_models_and_the_scores_are_the_tables(tmp_path, monkeypatch, toy):
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    _write_tables(tmp_path, [(pos, ref, alt, "0.00005")], am_rows=[(pos, ref, alt, "R5G", "0.91", "likely_pathogenic")], revel_rows=[(pos, ref, alt, "0.77")], spliceai_rows=[(pos, ref, alt, "0.12")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_allele(pos, ref, alt)]}, "grch38", models={"TOYP": model})
    (row,) = out["genes"]["TOYP"]["rare"]
    ann = model.annotate(pos, ref, alt)
    assert row["consequence"] == {"term": "missense_variant", "type": "missense", "hgvs_c": ann.hgvs_c, "hgvs_p": ann.hgvs_p, "location": ann.location, "splice_region": ann.splice_region}
    assert row["alphamissense"] == {"score": 0.91, "words": "predicted to damage the protein", "protein_change": "R5G", "transcript": "ENST0.1"}
    assert row["revel"] == pytest.approx(0.77) and row["spliceai"] == pytest.approx(0.12) and G.changes_the_protein(row)
    assert {t["name"] for t in out["tables"]} == {"gnomAD", "AlphaMissense", "REVEL", "SpliceAI"} and out["not_installed"] == []


def test_a_commercial_safe_run_refuses_the_non_commercial_tables_and_says_so(tmp_path, monkeypatch, toy):
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    _write_tables(tmp_path, [(pos, ref, alt, "0.00005")], am_rows=[(pos, ref, alt, "R5G", "0.5", "ambiguous")], revel_rows=[(pos, ref, alt, "0.77")], spliceai_rows=[(pos, ref, alt, "0.12")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_allele(pos, ref, alt)]}, "grch38", commercial_safe=True, models={"TOYP": model})
    (row,) = out["genes"]["TOYP"]["rare"]
    assert row["revel"] is None and row["spliceai"] is None and row["alphamissense"]["words"] == "predicted uncertain"
    assert sorted(r.split(":")[0] for r in out["refused"]) == ["REVEL", "SpliceAI"]
    assert out["refused_tables"] == [{"name": "REVEL", "why": "it is not licensed for commercial use"}, {"name": "SpliceAI", "why": "it is not licensed for commercial use"}]
    assert {t["name"] for t in out["tables"]} == {"gnomAD", "AlphaMissense"}


def test_the_tables_that_are_not_installed_are_named_and_the_scan_still_runs(tmp_path, monkeypatch, toy):
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    _write_tables(tmp_path, [(pos, ref, alt, "0.00005")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_allele(pos, ref, alt)]}, "grch38", models={"TOYP": model})
    assert sorted(out["not_installed"]) == ["AlphaMissense", "REVEL", "SpliceAI"]
    (row,) = out["genes"]["TOYP"]["rare"]
    assert row["alphamissense"] is None and row["revel"] is None and row["spliceai"] is None and row["consequence"]["type"] == "missense"


def test_a_gene_without_a_model_is_named_by_the_protein_table_that_scored_it_and_a_non_missense_variant_has_no_consequence(tmp_path, monkeypatch, toy):
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    _write_tables(tmp_path, [(pos, ref, alt, "0.00005"), (115, "A", "T", "0.0001")], am_rows=[(pos, ref, alt, "G12D", "0.31", "likely_benign")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"NOMODEL": [_allele(pos, ref, alt), _allele(115, "A", "T")]}, "grch38", models={})
    rows = {r["pos"]: r for r in out["genes"]["NOMODEL"]["rare"]}
    assert rows[pos]["consequence"] == {"term": "missense_variant", "type": "missense", "hgvs_c": "", "hgvs_p": "p.Gly12Asp", "location": "", "splice_region": False}
    assert rows[115]["consequence"] is None and rows[pos]["alphamissense"]["words"] == "predicted to be tolerated"
    assert out["genes"]["NOMODEL"]["model"] is False


def test_alphamissenses_one_letter_change_is_written_in_three_letters_so_one_list_never_mixes_the_two_forms():
    assert G._hgvs_p("R5G") == "p.Arg5Gly" and G._hgvs_p("W1234Y") == "p.Trp1234Tyr"
    assert G._hgvs_p("B5G") == "p.B5G" and G._hgvs_p("") == "p." and G._hgvs_p("R5") == "p.R5", "a form it does not know is passed through, never guessed"


def test_the_tables_are_named_in_a_fixed_order_the_frequency_table_first(tmp_path, monkeypatch, toy):
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    _write_tables(tmp_path, [(pos, ref, alt, "0.00005")], am_rows=[(pos, ref, alt, "R5G", "0.5", "ambiguous")], revel_rows=[(pos, ref, alt, "0.77")], spliceai_rows=[(pos, ref, alt, "0.12")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    assert list(G.resolve_tables("grch38")["tables"]) == ["gnomAD", "AlphaMissense", "REVEL", "SpliceAI"]
    assert [t["name"] for t in G.scan({"TOYP": [_allele(pos, ref, alt)]}, "grch38", models={"TOYP": model})["tables"]] == ["gnomAD", "AlphaMissense", "REVEL", "SpliceAI"]


def test_an_insertion_or_deletion_is_looked_up_and_annotated_but_not_scored(tmp_path, monkeypatch, toy):
    s, model = toy
    pos = 120                                                       # a position inside exon 1
    ref, alt = s[pos] + s[pos + 1], s[pos]                          # a one-base deletion written with its anchor base
    _write_tables(tmp_path, [(pos, ref, alt, "0.00002")], am_rows=[(pos, "A", "C", "P1L", "0.5", "ambiguous")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_allele(pos, ref, alt)]}, "grch38", models={"TOYP": model})
    (row,) = out["genes"]["TOYP"]["rare"]
    assert row["gnomad"]["state"] == "CONFIRMED_RARE" and row["alphamissense"] is None and row["revel"] is None
    assert row["consequence"]["term"] == model.annotate(pos, ref, alt).consequence and G.changes_the_protein(row)


def test_the_rows_are_ordered_by_what_they_do_to_the_protein_then_by_position(tmp_path, monkeypatch, toy):
    s, model = toy
    mis = _substitution(s, model, "missense_variant")
    intron = (190, s[190], "A" if s[190] != "A" else "C")
    assert model.annotate(*intron).consequence in ("intron_variant", "splice_region_variant")
    _write_tables(tmp_path, [(intron[0], intron[1], intron[2], "0.001"), (mis[0], mis[1], mis[2], "0.001")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_allele(*intron), _allele(*mis)]}, "grch38", models={"TOYP": model})
    first, second = out["genes"]["TOYP"]["rare"]
    assert first["consequence"]["term"] == "missense_variant" and second["pos"] == 190


def test_clinvars_status_is_the_clinvar_screens_own_result_and_the_default_is_stated_as_not_listed(tmp_path, monkeypatch, toy):
    s, model = toy
    _write_tables(tmp_path, [(100, "A", "G", "0.0001"), (110, "C", "T", "0.0001"), (120, "G", "A", "0.0001"), (130, "T", "C", "0.0001")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    clinvar = {"findings": [{"chrom": "7", "pos": 100, "ref": "A", "alt": "G", "significance": "Likely pathogenic"}],
               "watchlist": {"items": [{"chrom": "7", "pos": 110, "ref": "C", "alt": "T", "kind": "U"}, {"chrom": "chr7", "pos": 120, "ref": "G", "alt": "A", "kind": "C"}]}}
    out = G.scan({"TOYP": [_allele(p, r, a) for p, r, a in ((100, "A", "G"), (110, "C", "T"), (120, "G", "A"), (130, "T", "C"))]}, "grch38", clinvar_result=clinvar, models={"TOYP": model})
    assert {r["pos"]: r["clinvar"] for r in out["genes"]["TOYP"]["rare"]} == {100: "likely pathogenic", 110: "uncertain", 120: "conflicting", 130: "not listed"}


def test_a_gene_the_scan_does_not_annotate_says_why_and_lists_nothing(tmp_path, monkeypatch):
    _write_tables(tmp_path, [(100, "A", "G", "0.0001")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"HLA-DRB1": [_allele(100, "A", "G")]}, "grch38")
    assert out["genes"]["HLA-DRB1"] == {"scanned": False, "reason": G.NOT_SCANNED["HLA-DRB1"], "rare": []}


def test_nothing_is_added_up(tmp_path, monkeypatch, toy):
    """The project's rule for the section: no gene total and no count of rare variants. The result holds the rows and no number about them."""
    s, model = toy
    _write_tables(tmp_path, [(100, "A", "G", "0.0001"), (110, "C", "T", "0.0001")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_allele(100, "A", "G"), _allele(110, "C", "T")]}, "grch38", models={"TOYP": model})
    assert set(out) == {"available", "build", "tables", "not_installed", "refused", "refused_tables", "clinvar_coverage", "lifted_from", "left_out", "genes"}
    assert set(out["genes"]["TOYP"]) == {"scanned", "rare", "model"}
    assert not any(k in (out["genes"]["TOYP"]) for k in ("n", "n_rare", "count", "total", "burden", "score"))
    assert "total" not in G.NOT_A_FINDING.lower() and "score" not in G.NOT_A_FINDING.lower().replace("the scores estimate", "")


def test_an_insertion_deletion_or_multi_base_change_the_table_has_no_record_of_is_marked_as_weak_evidence_of_rarity_and_a_single_base_change_is_not(tmp_path, monkeypatch, toy):
    """Measured on 21 public genomes (D28): 53% of the listed insertions and deletions had no gnomAD record against 9% of single-base changes, and 34% of the distinct unseen indels were carried by 3 or more of 19 unrelated people
    (single-base: 4%); left-alignment against the genome resolved none of them. So absence is evidence of rarity for a substitution and only weak evidence for an indel."""
    s, model = toy
    _write_tables(tmp_path, [(130, "TC", "T", "0.001"), (200, "G", "A", "0.0002")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    alleles = {"TOYP": [_allele(130, "TC", "T"),         # a deletion the table holds, rare
                        _allele(160, "C", "A"),          # a substitution the table has no record of
                        _allele(170, "AGT", "A"),        # a deletion the table has no record of
                        _allele(175, "A", "AGG"),        # an insertion the table has no record of
                        _allele(180, "CT", "AG")]}       # a multi-base change the table has no record of
    rows = {(r["pos"], r["alt"]): r for r in G.scan(alleles, "grch38", models={"TOYP": model})["genes"]["TOYP"]["rare"]}
    assert {k: r["gnomad"]["state"] for k, r in rows.items()} == {(130, "T"): "CONFIRMED_RARE", (160, "A"): "ABSENT_FROM_GNOMAD", (170, "A"): "ABSENT_FROM_GNOMAD", (175, "AGG"): "ABSENT_FROM_GNOMAD", (180, "AG"): "ABSENT_FROM_GNOMAD"}
    assert {k: r["gnomad"]["weak_absence"] for k, r in rows.items()} == {(130, "T"): False, (160, "A"): False, (170, "A"): True, (175, "AGG"): True, (180, "AG"): True}


def test_how_much_of_clinvar_the_screen_covered_decides_what_an_unmatched_variant_is_called(tmp_path, monkeypatch, toy):
    s, model = toy
    _write_tables(tmp_path, [(100, "A", "G", "0.0001")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    full = {"available": True, "findings": [], "watchlist": {"available": True, "items": []}}
    cases = {"full": full, "no_watch": {"available": True, "findings": [], "watchlist": {"available": False, "reason": "watch table not present"}},
             "none": None}
    assert G._clinvar_coverage(None) == "none" and G._clinvar_coverage({"available": False, "reason": "x"}) == "none"
    assert G._clinvar_coverage({**full, "clinvar_subset_only": True}) == "none", "the two-record sample subset is not a screen"
    assert G._clinvar_coverage({"findings": [], "watchlist": {"items": []}}) == "full", "a result that does not say it is unavailable is read as available"
    for name, cv in cases.items():
        out = G.scan({"TOYP": [_allele(100, "A", "G")]}, "grch38", clinvar_result=cv, models={"TOYP": model})
        assert out["clinvar_coverage"] == name
        assert [r["clinvar"] for r in out["genes"]["TOYP"]["rare"]] == [{"full": "not listed", "no_watch": "not listed as disease-causing", "none": "not checked"}[name]]


def test_a_file_on_the_other_build_or_of_unknown_build_is_refused_in_one_clause_that_says_what_to_install(tmp_path, monkeypatch):
    _write_tables(tmp_path, [(100, "A", "G", "0.0002")], build_token="hg38")
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_allele(100, "A", "G")]}, "grch37")
    assert out["available"] is False
    assert out["reason"] == ("this file is GRCh37, its positions are moved to GRCh38 and checked against the GRCh38 reference genome before anything is looked up, "
                             "and that genome is not installed (`python setup.py` installs it)"), out["reason"]
    for build in ("", "hg19", "unknown", None):
        r = G.scan({"TOYP": [_allele(100, "A", "G")]}, build)
        assert r["available"] is False and r["reason"].startswith("the file's build is not known"), build


def test_a_table_for_the_older_build_is_never_read_for_a_file_on_it_because_the_gene_models_are_for_the_newer_build(tmp_path, monkeypatch, toy):
    """A model names a variant by the position it is given, and an older-build position read against the newer build's windows is named wrongly and with confidence (E-265): the older build's own table is not used, the file's alleles are moved."""
    s, model = toy
    _write_tables(tmp_path, [(100, "A", "G", "0.0002")], build_token="hg19")
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    assert G.resolve_tables("grch37")["tables"].keys() == {"gnomAD"}, "the older build's table itself is usable by the registry"
    assert G.resolve_tables(G.MODELS_BUILD)["tables"] == {}, "but this list reads the newer build's tables only"


def test_a_table_on_disk_for_the_other_build_is_refused_with_what_installs_the_right_one(tmp_path, monkeypatch, toy):
    _write_tables(tmp_path, [(100, "A", "G", "0.0002")], build_token="hg19")
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    out = G.scan({"TOYP": [_allele(100, "A", "G")]}, "grch38")
    assert out["available"] is False
    assert out["reason"] == ("no frequency table is available for this build (the table on disk is for GRCh37 and this list reads GRCh38 tables; "
                             "`python setup.py --predictors --build grch38` installs one for GRCh38)"), out["reason"]


def test_a_ref_base_that_disagrees_with_the_vendored_sequence_names_nothing_but_the_variant_is_still_listed(tmp_path, monkeypatch, toy):
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    wrong = next(b for b in "ACGT" if b != ref and b != alt)
    _write_tables(tmp_path, [(pos, wrong, alt, "0.0001")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    assert model.annotate(pos, wrong, alt).ref_check == "mismatch"
    (row,) = G.scan({"TOYP": [_allele(pos, wrong, alt)]}, "grch38", models={"TOYP": model})["genes"]["TOYP"]["rare"]
    assert row["consequence"] is None and row["gnomad"]["state"] == "CONFIRMED_RARE", "listed with its frequency, named by nothing"


def test_the_models_build_constant_is_the_one_the_data_file_declares():
    import json
    assert json.loads(G.MODEL_PATH.read_text())["genome_build"].lower() == G.MODELS_BUILD


def test_an_allele_that_is_not_a_sequence_change_is_never_listed(tmp_path, monkeypatch, toy):
    """A spanning-deletion marker, a symbolic allele, a breakend and an N match nothing in gnomAD and would read as 'not seen': only alleles made of bases are scanned."""
    s, model = toy
    pos, ref, alt = _substitution(s, model, "missense_variant")
    _write_tables(tmp_path, [(pos, ref, alt, "0.00005")])
    monkeypatch.setattr(NV, "REFERENCE_DIR", tmp_path)
    odd = [_allele(pos + 1, s[pos + 1], "*"), _allele(pos + 2, s[pos + 2], "<DEL>"), _allele(pos + 3, "N", "A"), _allele(pos + 4, s[pos + 4], "N"), _allele(pos + 5, s[pos + 5], "A[7:123["),
           _allele(pos + 6, s[pos + 6], ""), _allele(pos + 7, s[pos + 7], "<NON_REF>")]
    out = G.scan({"TOYP": [_allele(pos, ref, alt), *odd]}, "grch38", models={"TOYP": model})
    assert [(r["pos"], r["alt"]) for r in out["genes"]["TOYP"]["rare"]] == [(pos, alt)]
    lower = G.scan({"TOYP": [_allele(pos, ref.lower(), alt.lower())]}, "grch38", models={"TOYP": model})
    assert len(lower["genes"]["TOYP"]["rare"]) == 1, "lower-case bases are bases"
