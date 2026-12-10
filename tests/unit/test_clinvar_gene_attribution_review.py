# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Independent review of E-409 (2026-11-26): the defects found in the first version of the gene-attribution rule and the weekly job, one test each
(ledger E-413 to E-416). SYNTHETIC records only; the gene symbols and the shape of each case are taken from public ClinVar records named in the
review report (GLA VariationID 222420, ATM 3148568, RNU2-2 4540547, UGT1A1 2634101, ERCC5 800881), the positions are made up."""
from __future__ import annotations

import gzip

import pytest

from risk import clinical_variants as CV
from risk import clinvar_gene_attribution as A
from tests.unit.test_clinvar_gene_attribution import (  # noqa: F401  (the weekly-job fixture)
    by_pos,
    job,
    read_table_at,
)

ACMG = set(CV._ACMG_SF_INHERITANCE)
HEADER = "#Symbol\tGeneID\tVariationID\tAlleleID\tType\tAssembly\tNucleotideExpression\tNucleotideChange\tProteinExpression\tProteinChange\tUsedForNaming\tSubmitted\tOnRefSeqGene\n"


def _hgvs(path, rows, header=HEADER):
    with gzip.open(path, "wt") as f:
        f.write("##Report of HGVS expressions for VariationIDs and AlleleIDs\n")
        if header:
            f.write(header)
        for sym, vid, typ, nx, nc, pc, sub in rows:
            f.write(f"{sym}\t1\t{vid}\t9\t{typ}\tna\t{nx}\t{nc}\t-\t{pc}\tYes\t{sub}\tNo\n")


def _choose(tmp_path, listed, rows):
    p = tmp_path / "h.txt.gz"
    _hgvs(p, rows)
    return A.choose_gene(listed, A.load_gene_evidence(str(p), {"1"}).get("1"), ACMG)


def test_E413_a_gla_frameshift_whose_only_gla_expression_is_typed_genomic_stays_on_gla(tmp_path):
    """VariationID 222420: NM_000169.3(GLA):c.803_806del, Fabry disease, Pathogenic. The file types its only GLA transcript expression "genomic";
    the readthrough RPL36A-HNRNPH2 has an intronic coding one. The first version moved it to RPL36A-HNRNPH2 (an ACMG secondary finding lost)."""
    gene, how, _ = _choose(tmp_path, ["GLA", "RPL36A-HNRNPH2"], [
        ("GLA", "1", "genomic", "NM_000169.3:c.803_806del", "c.803_806del", "-", "No"),
        ("GLA", "1", "genomic", "NG_007119.1:g.14398_14401del", "g.14398_14401del", "-", "No"),
        ("RPL36A-HNRNPH2", "1", "coding", "NM_001199973.2:c.300+3109_300+3112del", "c.300+3109_300+3112del", "-", "No")])
    assert gene == "GLA" and how == A.LISTED_FIRST


def test_E413_an_atm_variant_with_only_refseqgene_expressions_stays_on_atm(tmp_path):
    """VariationID 3148568 (familial breast cancer, ATM): ATM has LRG/NG expressions only, C11orf65 an intronic one."""
    gene, how, _ = _choose(tmp_path, ["ATM", "C11orf65"], [
        ("ATM", "1", "genomic", "NG_009830.1:g.118015del", "g.118015del", "-", "No"),
        ("C11orf65", "1", "coding", "NM_001330368.2:c.641-26773del", "c.641-26773del", "-", "No")])
    assert gene == "ATM" and how == A.LISTED_FIRST


def test_E413_an_rna_gene_variant_is_not_moved_to_the_utr_of_its_host_gene(tmp_path):
    """VariationID 4540547: NR_199791.1(RNU2-2):n.183G>A, an RNU2-2 neurodevelopmental disorder variant; WDR74 has a 5' UTR expression."""
    gene, how, _ = _choose(tmp_path, ["RNU2-2", "WDR74"], [
        ("RNU2-2", "1", "non-coding", "NR_199791.1:n.183G>A", "n.183G>A", "-", "Current"),
        ("WDR74", "1", "coding", "NM_001369451.1:c.-356G>A", "c.-356G>A", "-", "No")])
    assert gene == "RNU2-2" and how == A.LISTED_FIRST


def test_E413_the_coordinators_case_and_a_coding_change_still_move(tmp_path):
    gene, how, on = _choose(tmp_path, ["DLG4", "ACADVL"], [
        ("ACADVL", "1", "coding", "NM_000018.4:c.37C>T", "c.37C>T", "p.Gln13Ter", "No"),
        ("DLG4", "1", "genomic", "NG_008391.3:g.5029G>A", "g.5029G>A", "-", "No"),
        ("DLG4", "1", "coding", "NM_001321074.1:c.-1172G>A", "c.-1172G>A", "-", "No")])
    assert (gene, how) == ("ACADVL", A.HGVS) and "ACADVL" in on


def test_E414_a_shared_ugt1a_exon_goes_to_the_gene_submitters_describe_it_on(tmp_path):
    """VariationID 2634101-like: UGT1A1's TATA box is UTR for UGT1A1 and deep intron for UGT1A3..10; a shared-exon change codes in all of them.
    The first version gave the UGT1A1 (Crigler-Najjar, Gilbert) records to UGT1A10, the first of the tied genes in ClinVar's order."""
    gene, _, _ = _choose(tmp_path, ["UGT1A", "UGT1A10", "UGT1A8", "UGT1A1"], [
        ("UGT1A10", "1", "coding", "NM_019075.4:c.1000G>A", "c.1000G>A", "p.Gly334Arg", "No"),
        ("UGT1A8", "1", "coding", "NM_019076.5:c.1000G>A", "c.1000G>A", "p.Gly334Arg", "No"),
        ("UGT1A1", "1", "coding", "NM_000463.3:c.1000G>A", "c.1000G>A", "p.Gly334Arg", "Current")])
    assert gene == "UGT1A1"


def test_E414_a_readthrough_gene_never_wins_a_tie_against_its_part(tmp_path):
    gene, _, _ = _choose(tmp_path, ["ERCC5", "BIVM-ERCC5"], [
        ("BIVM-ERCC5", "1", "coding", "NM_001204425.2:c.3500del", "c.3500del", "p.Asp1167fs", "Current"),
        ("ERCC5", "1", "coding", "NM_000123.4:c.2427del", "c.2427del", "p.Asp809fs", "No")])
    assert gene == "ERCC5"


def test_E416_a_changed_file_format_is_refused_not_read_as_no_evidence(tmp_path):
    p = tmp_path / "h.txt.gz"
    _hgvs(p, [("ACADVL", "1", "coding", "NM_000018.4:c.37C>T", "c.37C>T", "p.Gln13Ter", "No")],
          header="#Symbol\tGeneID\tVariationID\tAlleleID\tAssembly\tType\tNucleotideExpression\tNucleotideChange\tProteinExpression\tProteinChange\n")
    with pytest.raises(ValueError):
        A.load_gene_evidence(str(p), {"1"})


def test_E416_an_unreadable_expression_file_builds_the_tables_reports_incomplete_and_leaves_no_raw_file(job):  # noqa: F811
    import json
    setup, ref, calls = job
    real = setup.download_to

    def damaged(url, dest, label="", **kw):
        ok = real(url, dest, label=label, **kw)
        if "HGVS" in label:
            dest.write_bytes(dest.read_bytes()[:40])          # a truncated archive, as a spliced or damaged download would read
        return ok
    setup.download_to = damaged
    assert setup.setup_clinvar(force=True) is False
    meta = json.loads((ref / "clinvar" / "clinvar_plp_grch38.meta.json").read_text())
    assert meta["gene_attribution"] == "listed_first_only"
    left = [f.name for f in (ref / "clinvar").iterdir() if f.name.startswith("clinvar_grch3") and f.name.endswith(".vcf.gz")]
    assert not left and not (ref / "clinvar" / "hgvs4variation.txt.gz").exists()


def test_E416_a_partial_download_left_by_an_earlier_run_is_removed_before_the_fetch(job):  # noqa: F811
    setup, ref, calls = job
    (ref / "clinvar").mkdir(parents=True)
    part = ref / "clinvar" / "hgvs4variation.txt.gz.part"
    part.write_bytes(b"the first bytes of an older release")
    seen = {}
    real = setup.download_to

    def spy(url, dest, label="", **kw):
        if "HGVS" in label:
            seen["part"] = part.exists()
        return real(url, dest, label=label, **kw)
    setup.download_to = spy
    assert setup.setup_clinvar(force=True) is True and seen["part"] is False
