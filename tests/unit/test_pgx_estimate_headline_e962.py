# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A PGx card whose phenotype is an estimate never claims High confidence and never shows a score or a phenotype from two sources as one (ledger E-962, 2026-12-07). SYNTHETIC genomes.

THE DEFECT. On a variants-only whole-genome VCF the TPMT card read "Activity score: 2.0 (baseline 2.0), Intermediate Metabolizer (IM), High confidence, 2 of 2 defining variant(s) typed": the score and the "2 of 2" were the
scored panel's, the phenotype was CPIC's from the definitions read at every site (an observed *6 heterozygote with 40 sites read as reference), and nothing said so. Now the headline carries the Estimated label, the definition call's own
confidence and a note on what the phenotype rests on, the score is labeled as the panel's, and the estimate line names the sites actually seen in the file and says a gVCF or a targeted test would confirm it.
"""
from __future__ import annotations

import tempfile
from pathlib import Path

import pandas as pd
import pytest

import pgx.core as pc
from core import assay, evidence
from pgx import definition_calls as C
from report.pages.pgx import build_pgx_html
from tests.unit.test_pgx_reference_estimate_e912 import _reader

pysam = pytest.importorskip("pysam")


def _frame(**gts: str) -> pd.DataFrame:
    df = pd.DataFrame.from_dict({k: {"genotype": v} for k, v in gts.items()}, orient="index") if gts else pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid"))
    assay.stamp(df, assay.WGS)
    df.attrs[assay.ATTR_BASIS] = "a VCF with no array evidence in its header"
    return df


def _het_at(gene: str, allele: str) -> tuple[int, str, str]:
    g = C.genes()[gene]
    site = next(s for s in g["alleles"][allele]["sites"] if len(s["allele"]) == 1 and s["allele"] in "ACGT")
    return site["position"], g["grch38_reference"][str(site["position"])], site["allele"]


@pytest.fixture(autouse=True)
def _no_reader_left_behind():
    yield
    evidence.set_active_reader(None)


def _card(gene: str, reader, df) -> dict:
    evidence.set_active_reader(reader)
    return pc._analyze_gene(gene, pc.GENES[gene], df)


def _tmp() -> Path:
    return Path(tempfile.mkdtemp())


CASES = [("TPMT", "*6", {"rs1142345": "TT", "rs1800460": "CC"}), ("CYP2C19", "*2", {"rs4244285": "GG"}), ("CYP2C9", "*2", {"rs1799853": "CC", "rs1057910": "AA"}), ("CYP3A5", "*3", {"rs776746": "CC"})]


@pytest.mark.parametrize("gene,allele,panel", CASES)
def test_a_one_variant_estimate_names_the_site_seen_and_is_not_high_confidence(gene, allele, panel):
    card = _card(gene, _reader(_tmp(), gene=gene, het_at=_het_at(gene, allele)), _frame(**panel))
    assert card.get("phenotype_estimated") and card["phenotype_label"] == "Estimated"
    assert card["confidence"] != "high" and "Estimated from CPIC's definitions" in card["confidence_note"]
    line = card["reference_estimate_line"]
    assert "Seen in the file:" in line and allele in line and "A gVCF or a targeted test would confirm it." in line


def test_the_tpmt_headline_no_longer_pairs_an_activity_score_with_a_phenotype_it_does_not_match():
    card = _card("TPMT", _reader(_tmp(), gene="TPMT", het_at=_het_at("TPMT", "*6")), _frame(rs1142345="TT", rs1800460="CC"))
    assert card["phenotype_code"] == "IM" and card["activity_score"] == 2.0                        # the panel's own score, kept
    assert "scored panel's" in card["activity_score_source_line"] and "CPIC's" in card["activity_score_source_line"]


@pytest.mark.parametrize("gene", C.ENABLED)
def test_no_enabled_gene_reads_high_confidence_or_an_unexplained_score_on_an_estimate(gene):
    card = _card(gene, _reader(_tmp(), gene=gene), _frame())
    if card.get("phenotype_estimated"):
        assert card["phenotype_label"] == "Estimated" and card["confidence"] != "high", gene
        score = card.get("activity_score")
        assert score is None or card.get("activity_score_source_line") or card["phenotype_code"] == _bin_code(pc.GENES[gene], score), gene


def _bin_code(gene_def: dict, score: float) -> str:
    return next((b[2] for b in gene_def.get("phenotype_bins", []) if score <= b[0]), "")


def test_the_page_prints_the_label_the_source_of_the_score_and_never_none():
    evidence.set_active_reader(_reader(_tmp(), gene="TPMT", het_at=_het_at("TPMT", "*6")))
    html = build_pgx_html(pc.analyze_pgx(_frame(rs1142345="TT", rs1800460="CC")))
    assert "Activity score: </span> <span class=\"pgx-activity\">None" not in html and "Activity score:</span> <span class=\"pgx-activity\">None" not in html
    assert "the scored panel&#x27;s" in html or "the scored panel's" in html
