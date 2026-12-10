# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A reference block from a caller that reassembles locally reads an ACMG indel site; the "Not checked" text names the real cause
(RC7 D-A-202, 2026-12-02).

THE DEFECT. risk/variant_watch.SiteCoverage applied every reference block `snv_only`, so a known pathogenic insertion or deletion was
read only by an explicit record: on a gVCF the indel-heavy genes (BRCA1/2, MLH1/MSH2/MSH6, APC, TTN) fell below half read, and the
"Not checked" text blamed "a variants-only file" though the blocks had been read. The curated rows already let a block at depth from a
reassembling caller (DRAGEN, GATK HaplotypeCaller; core.caller_profile) exclude an indel. SYNTHETIC files and a made-up ClinVar table.
"""
from __future__ import annotations

import contextlib
import io

POS = 32316462                                    # a made-up BRCA2 deletion site: TG>T


def _table():
    return {("13", POS, "TG", "T"): {"sig": "Pathogenic", "stars": 2, "gene": "BRCA2", "condition": "x", "vc": "Deletion", "is_vus": False,
                                     "mc": "", "genes": (), "tx_genes": (), "ev_genes": (), "attribution": "single"}}


def _run(tmp_path, monkeypatch, header):
    from risk import clinical_variants as CV
    from risk import variant_watch as VW
    monkeypatch.setattr(CV, "load_clinvar_table", lambda build: _table())
    monkeypatch.setattr(VW, "load_watch_index", lambda build: None)
    p = tmp_path / "s.g.vcf"
    p.write_text("##fileformat=VCFv4.2\n" + (header + "\n" if header else "") + "##contig=<ID=chr13,length=114364328>\n"
                 "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n"
                 f"chr13\t{POS - 100}\t.\tN\t<NON_REF>\t.\tPASS\tEND={POS + 100}\tGT:MIN_DP\t0/0:30\n")
    with contextlib.redirect_stdout(io.StringIO()):
        cvr = CV.analyze_clinical_variants(str(p), "grch38")
    cvr["gene_status"] = VW.gene_status(cvr)
    return {r["gene"]: r for r in cvr["gene_status"]}["BRCA2"]


def test_a_dragen_block_at_depth_reads_an_indel_site(tmp_path, monkeypatch):
    row = _run(tmp_path, monkeypatch, "##source=DRAGEN 3.7.6")
    assert (row["sites_read"], row["pathogenic_sites"], row["state"]) == (1, 1, "CHECKED_NONE_FOUND")


def test_a_block_from_an_unnamed_caller_does_not_and_the_text_says_why_not_variants_only(tmp_path, monkeypatch):
    row = _run(tmp_path, monkeypatch, "")
    assert row["sites_read"] == 0 and row["state"] == "NOT_CHECKED"
    assert "variants-only" not in row["text"] and "reference blocks" in row["text"] and "insertions or deletions" in row["text"]
