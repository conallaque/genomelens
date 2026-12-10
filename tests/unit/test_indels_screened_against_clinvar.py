# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every insertion and deletion is screened against ClinVar, and the run log says so (RC7 L2, 2026-12-02).

THE DEFECT. The vcf stage logged "non-curated indels are NOT screened by this build" on every whole-genome run (975,987 indels on
the run the coordinator read). The statement was false: the ClinVar screen (risk/clinical_variants.analyze_clinical_variants) reads
every record and looks each insertion or deletion allele up by its normalized key, as it does a substitution. A reader was told a
million variants went unchecked when they were checked. Now the log says they are screened and the screen says how many.

SYNTHETIC: a made-up ClinVar table with one pathogenic deletion that no curated registry row names.
"""
from __future__ import annotations

import contextlib
import io


def _table():
    return {("13", 32316462, "TG", "T"): {"sig": "Pathogenic", "stars": 2, "gene": "BRCA2", "condition": "synthetic", "vc": "Deletion",
                                          "is_vus": False, "mc": "frameshift_variant", "genes": (), "tx_genes": (), "ev_genes": (),
                                          "attribution": "single"}}


def _vcf(tmp_path):
    p = tmp_path / "s.vcf"
    p.write_text("##fileformat=VCFv4.2\n##contig=<ID=chr13,length=114364328>\n"
                 '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 "chr13\t32316462\t.\tTG\tT\t50\tPASS\t.\tGT\t0/1\n"
                 "chr13\t32316500\t.\tA\tAT\t50\tPASS\t.\tGT\t0/1\n"
                 "chr13\t32316600\t.\tC\tG\t50\tPASS\t.\tGT\t0/1\n")
    return p


def test_a_non_curated_pathogenic_deletion_is_found_and_every_indel_is_counted(tmp_path, monkeypatch):
    from risk import clinical_variants as CV
    from risk import variant_watch as VW
    monkeypatch.setattr(CV, "load_clinvar_table", lambda build: _table())
    monkeypatch.setattr(VW, "load_watch_index", lambda build: None)
    with contextlib.redirect_stdout(io.StringIO()):
        res = CV.analyze_clinical_variants(str(_vcf(tmp_path)), "grch38")
    assert [(f["gene"], f["pos"], f["ref"], f["alt"]) for f in res["findings"]] == [("BRCA2", 32316462, "TG", "T")]
    assert res["n_scanned"] == 3 and res["n_indel_alleles_screened"] == 2


def test_the_vcf_stage_log_no_longer_says_indels_go_unscreened():
    from core.genome_input import _log_record_classes
    lines: list[str] = []
    profile = {"total_variants": 3, "reference_blocks": 0, "snv_records": 1, "indel_records": 2, "multiallelic_records": 0,
               "without_rsid": 3, "acmg_gene_variants": 3}
    with contextlib.suppress(KeyError):   # later lines read profile keys this test does not need
        _log_record_classes(profile, lines.append)
    text = " ".join(lines)
    assert "NOT screened" not in text
    assert "every indel, curated or not, is screened against ClinVar" in text
