# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The gene models behind the Neurodevelopment section's rare-variant list are the ones that were built and checked, and each still agrees with ClinVar's own names (D28).

`data/intelligence_transcripts/` holds, for 36 of the section's 38 genes, the MANE Select transcript (exons, CDS limits, exon windows with their GRCh38 sequence, a protein checksum), the ClinVar records cut from the weekly archive the engine's own ClinVar table
came from, the validation of the annotator against those records, and the registry the build read. It is built by `tools/builders/build_gene_detection_data.py` (see `data/PROVENANCE.md`). The two other genes have a stated reason and no model.
What is held here: every gene of the section is modeled or has its reason; the files are the ones the build wrote (checksums); each model passes its own checks and translates to the recorded protein; it lies inside the section's own gene span; the comparison with
ClinVar is recomputed and equals the recorded one; and each gene clears the same bars the repository's other gene data clear.
"""
from __future__ import annotations

import hashlib
import json

import pytest
from test_gene_detection_validation import BARS, BIG_INDEL_SET

from risk import gene_rare_variants as G
from risk.gene_detection.transcript import GeneModel
from risk.gene_detection.validate import compare_gene, rates
from risk.intelligence_markers import load_markers

DATA = G.DATA
TRANSCRIPTS = json.loads((DATA / "transcripts.json").read_text())
PROV = json.loads((DATA / "provenance.json").read_text())
PINNED = json.loads((DATA / "validation.json").read_text())["genes"]
REGISTRY = json.loads((DATA / "genes.json").read_text())
SHIPPED = sorted(TRANSCRIPTS["genes"])
SECTION = {g["gene"]: g for g in load_markers()["genes"]}


def test_every_gene_of_the_section_is_modeled_or_has_a_stated_reason_and_none_is_both():
    modeled, unscanned, unnamed = set(SHIPPED), set(G.NOT_SCANNED), set(G.NO_PROTEIN_NAMES)
    assert modeled | unscanned | unnamed == set(SECTION), "a gene of the section has neither a transcript model nor a stated reason"
    assert not (modeled & unscanned) and not (modeled & unnamed) and not (unscanned & unnamed)
    assert len(SECTION) == 38 and len(SHIPPED) == 36 and unscanned == {"HLA-DRB1"} and unnamed == {"SHANK3"}
    for reason in (*G.NOT_SCANNED.values(), *G.NO_PROTEIN_NAMES.values()):
        assert reason and reason == reason.strip() and not reason.endswith(".")


def test_the_files_are_the_ones_the_build_wrote():
    assert PROV["transcripts_sha256"] == hashlib.sha256((DATA / "transcripts.json").read_bytes()).hexdigest(), "transcripts.json changed after the build; rebuild and re-record"
    assert sorted(PROV["genes"]) == SHIPPED == sorted(REGISTRY["genes"]) == sorted(PINNED)
    for g in SHIPPED:
        snap = DATA / "clinvar" / f"{g}.tsv.gz"
        assert hashlib.sha256(snap.read_bytes()).hexdigest() == PROV["genes"][g]["clinvar"]["file_sha256"], f"{g}: the ClinVar snapshot changed after the build"
        assert PROV["genes"][g]["clinvar"]["rows"] == PINNED[g]["records"]
    assert {p["clinvar"]["last_modified"] for p in PROV["genes"].values()} == {"Thu, 24 Sep 2026 09:07:02 GMT"}, "every snapshot is cut from one ClinVar release"
    assert REGISTRY["clinvar_release"] == "20260923" and {p["clinvar"]["file"] for p in PROV["genes"].values()} == {"clinvar_20260923.vcf.gz"}


def test_no_file_holds_a_path_on_anyones_computer():
    for f in DATA.rglob("*.json"):
        t = f.read_text()
        assert "/Users/" not in t and "/home/" not in t and ".nosync" not in t, f.name


@pytest.mark.parametrize("gene", SHIPPED)
def test_a_model_passes_its_own_checks_translates_to_the_recorded_protein_and_lies_inside_the_sections_gene_span(gene):
    d = TRANSCRIPTS["genes"][gene]
    m = GeneModel(d)
    assert m.check() == [], gene
    assert len(m.protein) == d["protein_length"] and hashlib.sha256(m.protein.encode()).hexdigest() == d["protein_sha256"]
    reg = REGISTRY["genes"][gene]
    assert d["ensembl_transcript"] == f"{reg['ensembl_transcript']}.{reg['expected_version']}" and d["refseq_transcript"] == reg["refseq_transcript"] and d["mane_select"] is True
    span = SECTION[gene]["span_grch38"]
    lo, hi = m.span_g()
    assert str(d["chrom"]) == str(span["chrom"]).replace("chr", "") and int(span["start"]) <= lo and hi <= int(span["end"]), f"{gene}: the transcript is not inside the section's own gene span"


@pytest.mark.parametrize("gene", SHIPPED)
def test_the_recorded_comparison_with_clinvar_is_what_the_code_produces_now(gene):
    assert compare_gene(gene, DATA) == PINNED[gene], f"{gene}: the comparison with ClinVar changed; if that is intended, re-record data/intelligence_transcripts/validation.json"


@pytest.mark.parametrize("gene", SHIPPED)
def test_a_gene_clears_the_bars_of_the_repositorys_other_gene_data_and_has_no_reference_mismatch(gene):
    m = PINNED[gene]
    r = rates(m)
    for k, bar in BARS.items():
        assert r[k] >= bar, f"{gene}: {k} agreement is {r[k]:.4f}, below the bar of {bar}"
    if m["indel_n"] >= BIG_INDEL_SET[0]:
        assert r["indel_c"] >= BIG_INDEL_SET[1]
    assert m["ref_mismatch"] == 0 and m["snv_n"] > 0 and m["cons_n"] > 0


def test_every_single_base_name_in_all_36_genes_agrees_with_clinvar_which_is_the_claim_the_page_leans_on():
    """The page names a single-base change by its c. name; ClinVar's own name for the same record is the outside check, over 21,683 records."""
    assert sum(v["snv_n"] for v in PINNED.values()) == 21683 and sum(v["snv_c_ok"] for v in PINNED.values()) == 21683
    assert sum(v["records"] for v in PINNED.values()) == 25039


def test_the_loader_reads_exactly_the_shipped_models():
    G.load_models.cache_clear()
    try:
        assert sorted(G.load_models()) == SHIPPED
    finally:
        G.load_models.cache_clear()
