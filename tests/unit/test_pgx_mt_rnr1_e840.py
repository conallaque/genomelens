# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-840: MT-RNR1 is called from the callset's mitochondrial contig and the aminoglycoside rows read CPIC's own row. SYNTHETIC FILES, NOT REAL PEOPLE."""
from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from pgx import drug_phenotypes as D
from pgx import mt_rnr1 as M

pysam = pytest.importorskip("pysam")
HDR = ("##fileformat=VCFv4.2\n##contig=<ID=chrM,length=16569>\n"
       '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">\n'
       '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
       '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
       "##source=DRAGEN\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")


def _reader(tmp_path, variants=(), skip=(), name="m"):
    """A gVCF with a reference block at every CPIC SNV position, a variant record where `variants` names it (name -> (genotype, ref depth, alt depth))."""
    rows = []
    for r in M.cpic_snvs():
        if r["name"] in skip:
            continue
        p = r["pos"]
        if r["name"] in variants:
            gt, d0, d1 = variants[r["name"]]
            rows.append((p, f"chrM\t{p}\t.\t{r['ref']}\t{r['alt']}\t50\tPASS\t.\tGT:DP:GQ:AD\t{gt}:{d0 + d1}:60:{d0},{d1}"))
        elif not any(v.startswith(f"m.{p}") for v in variants):
            rows.append((p, f"chrM\t{p}\t.\t{r['ref']}\t<NON_REF>\t.\tPASS\tEND={p};MinDP=30\tGT:DP:GQ\t0/0:30:99"))
    raw = tmp_path / f"{name}.vcf"
    raw.write_text(HDR + "\n".join(r for _p, r in sorted(set(rows))) + "\n")
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    from core.evidence import EvidenceReader
    return EvidenceReader(gz, "GRCh38")


def test_cpic_table_is_the_source():
    names = {r["name"] for r in M.cpic_snvs()}
    assert {"m.1555A>G", "m.1494C>T", "m.1095T>C", "m.827A>G"} <= names and "m.960C>del" in M.unreadable()


def test_absent_normal_when_the_three_increased_risk_positions_read_as_reference(tmp_path):
    r = M.call(_reader(tmp_path))
    assert r["phenotype"] == "Normal risk of aminoglycoside-induced hearing loss" and r["phenotype_code"] == "NM"


def test_present_1555_is_increased_risk_with_its_fraction(tmp_path):
    r = M.call(_reader(tmp_path, {"m.1555A>G": ("1/1", 0, 40)}))
    assert r["phenotype"] == "Increased risk of aminoglycoside-induced hearing loss" and r["phenotype_code"] == "PM" and r["diplotype"] == "m.1555A>G"
    assert "fraction" in r["note"] and "flag" not in r


def test_low_fraction_counts_and_is_flagged(tmp_path):
    r = M.call(_reader(tmp_path, {"m.1494C>T": ("0/1", 36, 4)}))
    assert r["phenotype_code"] == "PM" and "below 50%" in r["flag"]


def test_uncertain_variant_is_uncertain_not_normal(tmp_path):
    r = M.call(_reader(tmp_path, {"m.663A>G": ("1/1", 0, 30)}))
    assert r["phenotype"].startswith("Uncertain risk") and r["phenotype_code"] == "OTHER"


def test_partial_unread_increased_position_is_no_call(tmp_path):
    r = M.call(_reader(tmp_path, skip=("m.1555A>G",)))
    assert r["phenotype_code"] == "IND" and "m.1555A>G" in r["reason"]


def test_partial_unread_uncertain_position_does_not_block_a_normal(tmp_path):
    r = M.call(_reader(tmp_path, skip=("m.663A>G",)))
    assert r["phenotype_code"] == "NM" and "m.663A>G" in r["alleles_excluded_unread"]


def test_no_callset_is_a_reason_not_a_crash():
    assert M.call(None)["phenotype_code"] == "IND"


def test_call_all_carries_mt_rnr1_and_does_not_move_the_four_genes(tmp_path):
    out = D.call_all(None, _reader(tmp_path, {"m.1555A>G": ("1/1", 0, 40)}))
    assert out["MT-RNR1"]["phenotype_code"] == "PM" and set(D.GENES) <= set(out)


def test_the_drug_rows_read_cpics_own_recommendation_for_the_call():
    import json
    from pathlib import Path
    t = json.loads((Path(__file__).resolve().parents[2] / "data" / "cpic_cc0" / "drug_table.json").read_text())["drugs"]
    rows = [d for d in (t.values() if isinstance(t, dict) else t) if d.get("genes") == ["MT-RNR1"]]
    assert rows and all("Avoid aminoglycoside" in d["dosing_recommendation"] for d in rows)


def test_a_callset_increased_risk_call_is_priced_by_the_aminoglycoside_decision():
    from econ.pathways import read_scan_value as R
    pgx = {"drug_phenotypes": {"MT-RNR1": {"phenotype_code": "PM", "diplotype": "m.1555A>G"}}}
    e = R.callset_mtrnr1_entries(pgx, [], {"age": 40, "sex": "female"})
    assert len(e) == 1 and e[0]["state"] == "conditional" and e[0]["conditional_value"] > 0 and e[0]["decision"] == "mtrnr1_aminoglycoside"
    assert R.callset_mtrnr1_entries(pgx, e, {}) == []                                   # the BAM scan's own entry is not doubled
    assert R.callset_mtrnr1_entries({"drug_phenotypes": {"MT-RNR1": {"phenotype_code": "NM"}}}, [], {}) == []


def test_the_aminoglycoside_row_marks_cpics_own_sentence_as_this_genomes_and_adds_none():
    from report.pages.pgx import _build_drug_database_html
    drugs = json.loads((Path(__file__).resolve().parents[2] / "data" / "cpic_cc0" / "drug_table.json").read_text())["drugs"]
    rec = next(d for d in drugs if d["drug_name"].lower() == "gentamicin")
    finding = {"drug": "gentamicin", "genes": ["MT-RNR1"], "matched_snps": [], "n_matched": 1, "n_markers": 1, "recommendation": rec.get("dosing_recommendation", ""),
               "recommendations": rec["recommendations"], "phenotypes": []}
    call = {"phenotype": "Increased risk of aminoglycoside-induced hearing loss", "phenotype_code": "PM",
            "basis": {"n_positions": 3, "n_positions_read": 3, "diplotype": "m.1555A>G", "alleles_excluded_unread": []}}
    before = _build_drug_database_html([finding], {}, None)
    after = _build_drug_database_html([finding], {"MT-RNR1": call}, None)
    assert "MT-RNR1 Increased risk of aminoglycoside-induced hearing loss</div>" in after and "For your phenotype" in after
    # DRUG-HIDE-01: CPIC's sentence prints as the pointer to the guideline (core/pgx_display_policy.py); the slot is still marked as this genome's
    assert "Avoid aminoglycoside" not in after and "See the CPIC guideline for this drug and phenotype (cpicpgx.org)." in after

    def advice(html):
        return sorted(re.findall(r"<li><strong>[^<]*:</strong> (.*?)</li>", html))
    assert advice(before) == advice(after) and advice(after)


def test_the_synthesis_helper_adds_the_entry_once_and_survives_a_failure():
    from econ.pathways import read_scan_value as R
    pgx = {"drug_phenotypes": {"MT-RNR1": {"phenotype_code": "PM", "diplotype": "m.1555A>G"}}}
    base = {"entries": []}
    out = R.with_callset_mtrnr1(base, pgx, {"age": 40, "sex": "female"})
    assert len(out["entries"]) == 1 and out["label"]
    assert R.with_callset_mtrnr1(out, pgx, {})["entries"] == out["entries"]
    assert R.with_callset_mtrnr1(base, {"drug_phenotypes": {"MT-RNR1": {"phenotype_code": "NM"}}}, {}) is base
    assert R.with_callset_mtrnr1(None, {"drug_phenotypes": {}}, {}) is None
    assert len(R.with_callset_mtrnr1(None, pgx, {"age": 40})["entries"]) == 1
    logged = []
    assert R.with_callset_mtrnr1({"entries": 5}, pgx, {}, logged.append) == {"entries": 5} and logged
