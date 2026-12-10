# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A usable Cyrius CYP2D6 call sets the phenotype everywhere a CYP2D6 drug row reads it (coordinator's item P-03, 2026-12-02). SYNTHETIC GENOME; the diplotypes are Cyrius's real outputs on public 1000 Genomes samples.

The report of a run with --bam printed CYP2D6 Indeterminate on many drug rows after the log said Cyrius had called it with filter PASS. The hand-off (`analyze_pgx(cyp2d6_read_call=)`, `pgx/cyp2d6_reads.apply_read_call`) was traced end to end:
the gene result, the drug-database rows' "Your call", the tier-1 summary the economics read, and the top-drugs tiers all carry the read call. The one case that stays Indeterminate is CPIC's own: a diplotype with an allele CPIC lists as
unknown or uncertain function (*106, *43), where the phenotype line names that allele. These tests pin both, so a regression cannot reopen the drop.
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from core.cyp2d6_cyrius import Cyp2d6Call
from core.tier1 import parse_dna_file
from pgx.core import analyze_pgx
from pipeline.stages.wellness import _pgx_summary
from report.pages.pgx import build_pgx_html

GENOME = str(Path(__file__).resolve().parents[2] / "data" / "test_genome.txt")


@pytest.fixture(scope="module")
def frame():
    return parse_dna_file(GENOME)


def _your_calls(html: str) -> list[str]:
    return re.findall(r"CYP2D6 ([^;<]+)", " ".join(re.findall(r'<em>Your call:</em>[^<]*', html)))


@pytest.mark.parametrize("diplotype,phenotype", [("*3/*68+*4", "Poor Metabolizer"), ("*4/*4", "Poor Metabolizer"), ("*1/*2", "Normal Metabolizer"), ("*1/*2x2", "Ultrarapid Metabolizer"),
                                                 ("*1/*5", "Intermediate Metabolizer"), ("*29/*29", "Intermediate Metabolizer")])
def test_a_pass_call_sets_the_gene_the_summary_and_every_drug_row(frame, diplotype, phenotype):
    r = analyze_pgx(frame, cyp2d6_read_call=Cyp2d6Call("called", diplotype, "PASS"))
    gene = r["per_gene"]["CYP2D6"]
    assert phenotype.split()[0] in gene["phenotype"] and gene["phenotype_code"] != "IND" and gene["structural_status"] == "RESOLVED_FROM_READS"
    assert _pgx_summary(r)["CYP2D6"]["phenotype"] == gene["phenotype"], "the summary the economics read carries the read call"
    calls = _your_calls(build_pgx_html(r))
    assert calls and all(phenotype.split()[0] in c for c in calls), calls
    assert not any("Indeterminate" in c for c in calls), "no CYP2D6 drug row is left Indeterminate by a usable call"


def test_a_diplotype_with_an_allele_cpic_lists_as_unknown_function_stays_indeterminate_and_names_the_allele(frame):
    r = analyze_pgx(frame, cyp2d6_read_call=Cyp2d6Call("called", "*106/*29", "PASS"))
    gene = r["per_gene"]["CYP2D6"]
    assert gene["phenotype_code"] == "IND" and "*106" in gene["phenotype"] and gene["diplotype"] == "*106/*29"
    assert all("*106" in c for c in _your_calls(build_pgx_html(r)))


def test_an_unusable_call_leaves_the_snv_result_exactly_as_it_was(frame):
    base = analyze_pgx(frame)["per_gene"]["CYP2D6"]
    for call in (Cyp2d6Call("no_call", None, "", "declined"), Cyp2d6Call("not_assessed", None, "", "tool missing")):
        assert analyze_pgx(frame, cyp2d6_read_call=call)["per_gene"]["CYP2D6"] == base


def test_a_pass_call_replaces_the_panels_not_assessed_lines_with_what_cyrius_resolved(frame):
    from pgx.core import GENES, _classify
    from pgx.cyp2d6_reads import apply_read_call
    r = analyze_pgx(frame)
    # the card of a whole-genome run whose deletion sites were unread, made as the SNV panel makes it
    r["per_gene"]["CYP2D6"].update(unread_deletion_sites=["rs35742686", "rs5030655"], deletion_site_note="rs35742686, rs5030655: no variant record, and no covering reference block from a caller that re-assembles reads",
                                   structural_status="CNV_UNRESOLVED", structural_unresolved=[])
    before = build_pgx_html(r)
    assert "Deletion sites not read" in before and "Structural variation not assessed" in before and "copy number not assessed" not in before
    assert "cannot see ." not in before and "it cannot see" not in before.split("Structural variation not assessed")[1][:200], "the sentence names nothing it cannot see, so it does not say it cannot see"
    call = Cyp2d6Call("called", "*1/*2", "PASS", provenance={"tag": "v1.1.1"})
    r["per_gene"]["CYP2D6"] = apply_read_call(r["per_gene"]["CYP2D6"], call, GENES["CYP2D6"], lambda a, b: _classify(round(a, 4), b))
    html = build_pgx_html(r)
    assert "Deletion sites not read" not in html and "Structural variation not assessed" not in html and "provisional" not in html.split("CYP2D6")[1]
    assert "Structural variation resolved" in html and "Cyrius v1.1.1" in html and "*3 and *6" in html and "filter PASS" in html
    from pgx import cyp2d6_reads  # the compact table's flag follows the same status
    from report.pages.pgx_compact import build_pgx_compact_table_html
    assert "copy number not assessed" not in build_pgx_compact_table_html(r)
    assert cyp2d6_reads.METHOD in r["per_gene"]["CYP2D6"]["method"]
