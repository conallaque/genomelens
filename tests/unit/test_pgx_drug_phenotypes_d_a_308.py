# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G6PD, CYP2B6, NAT2 and ABCG2 get a CPIC phenotype call from the callset, and the drug rows read it (RC7 D-A-308, "Wire them in"). SYNTHETIC FILES, NOT REAL PEOPLE.

Before this the drug-database rows for these genes printed CPIC's guideline with no "Your call" line. The tests write a small gVCF carrying chosen CPIC alleles at CPIC's own defining positions, call it,
and require CPIC's own phenotype; they require that an unread position is stated and excludes the alleles that need it, that a multiallelic ABCG2 genotype is not mapped, and that no recommendation text or gene card is added.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

from pgx import drug_phenotypes as D
from pgx.core import GENES

pysam = pytest.importorskip("pysam")
ROOT = Path(__file__).resolve().parents[2]
LENGTHS = {"4": 190_214_555, "8": 145_138_636, "19": 58_617_616, "X": 156_040_895}


def _gvcf(tmp_path, gene, a, b=None, skip=(), extra=None, name="t"):
    """A gVCF at the gene's defining positions for the diplotype a/b (b None: one X copy). `extra` maps position -> (ref, alt letters list, genotype string) overrides."""
    ref_letters, own, _rsid, _unread = D._allele_letters(gene)
    ref_name = next(n for n, x in D._defs()[gene]["alleles"].items() if x["reference"])

    def letters(allele):
        return dict(ref_letters) if allele == ref_name else {**ref_letters, **own[allele]}
    la, lb = letters(a), (letters(b) if b else None)
    chrom = D.CHROM[gene]
    hdr = "##fileformat=VCFv4.2\n" + "".join(f"##contig=<ID=chr{c},length={n}>\n" for c, n in LENGTHS.items()) + (
        '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">\n'
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
        '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
        '##source=DRAGEN\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n')
    alts_at = {p for letters_ in own.values() for p in letters_}
    rows = []
    for p in sorted(ref_letters):
        if p in skip or p not in alts_at or len(ref_letters[p]) != 1 or ref_letters[p] not in "ACGT":
            continue
        ref = D._defs()[gene].get("grch38_reference", {}).get(str(p), ref_letters[p])      # the file's reference is GRCh38's, which is not always CPIC's letter
        if extra and p in extra:
            r, alts, gt = extra[p]
            rows.append((p, f"chr{chrom}\t{p}\t.\t{r}\t{','.join(alts)}\t50\tPASS\t.\tGT:DP:GQ:AD\t{gt}:30:60:15,15"))
            continue
        pair = [la[p]] + ([lb[p]] if lb else [])
        alts = sorted({x for x in pair if x != ref})
        if not alts:
            rows.append((p, f"chr{chrom}\t{p}\t.\t{ref}\t<NON_REF>\t.\tPASS\tEND={p};MinDP=30\tGT:DP:GQ\t0/0:30:99"))
        else:
            idx = {x: i + 1 for i, x in enumerate(alts)}
            gt = "/".join(str(0 if x == ref else idx[x]) for x in pair) if lb else str(0 if pair[0] == ref else idx[pair[0]])
            rows.append((p, f"chr{chrom}\t{p}\t.\t{ref}\t{','.join(alts)}\t50\tPASS\t.\tGT:DP:GQ:AD\t{gt}:30:60:15,15"))
    raw = tmp_path / f"{name}.vcf"
    raw.write_text(hdr + "\n".join(r for _p, r in sorted(rows)) + "\n")
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    from core.evidence import EvidenceReader
    return EvidenceReader(gz, "GRCh38")


def test_abcg2_follows_cpics_three_rows_and_only_g_and_t_are_mapped(tmp_path):
    for a, b, want in (("rs2231142 reference (G)", "rs2231142 reference (G)", "Normal Function"),
                       ("rs2231142 reference (G)", "rs2231142 variant (T)", "Decreased Function"),
                       ("rs2231142 variant (T)", "rs2231142 variant (T)", "Poor Function")):
        got = D.call_gene("ABCG2", None, _gvcf(tmp_path, "ABCG2", a, b))
        assert got["phenotype"] == want and got["diplotype"] == f"{a}/{b}" and got["phenotype_code"] in ("NM", "IM", "PM"), got
    pos = next(iter(D._allele_letters("ABCG2")[0]))
    het_a = D.call_gene("ABCG2", None, _gvcf(tmp_path, "ABCG2", "rs2231142 reference (G)", "rs2231142 reference (G)", extra={pos: ("G", ["A", "T"], "1/2")}, name="ga"))
    assert het_a["phenotype"] == "Indeterminate" and het_a["phenotype_code"] == "IND", "a genotype with an A allele is not one of CPIC's three rows"


def test_cyp2b6_and_nat2_diplotypes_translate_through_cpics_own_table(tmp_path):
    got = D.call_gene("CYP2B6", None, _gvcf(tmp_path, "CYP2B6", "*1", "*1"))
    assert got["phenotype"] == "Normal Metabolizer" and got["diplotype"] == "*1/*1" and "*29" in got["alleles_excluded_unread"], got
    got = D.call_gene("CYP2B6", None, _gvcf(tmp_path, "CYP2B6", "*6", "*6", name="b6"))
    assert got["diplotype"] == "*6/*6" and got["phenotype"] == D.phenotype_of("CYP2B6", "*6", "*6") == "Poor Metabolizer"
    got = D.call_gene("NAT2", None, _gvcf(tmp_path, "NAT2", "*14", "*14", name="n14"))
    assert got["phenotype"] == "Poor Metabolizer" and got["diplotype"] == "*14/*14"


def test_an_unphased_ambiguity_that_changes_the_phenotype_is_indeterminate_with_the_pairs_named(tmp_path):
    got = D.call_gene("NAT2", None, _gvcf(tmp_path, "NAT2", "*5", "*6", name="n56"))
    pairs = got.get("alternatives") or ([got["diplotype"]] if got.get("diplotype") else [])
    assert pairs, got
    if got["phenotype"] == "Indeterminate":
        assert "do not agree" in got["reason"] and len(pairs) > 1
    else:
        assert all(D.phenotype_of("NAT2", *p.split("/")) == got["phenotype"] for p in pairs)


def test_g6pd_a_male_with_one_copy_and_a_female_pair_follow_cpics_classes(tmp_path):
    male = D.call_gene("G6PD", None, _gvcf(tmp_path, "G6PD", "A- 202A_376G", None, name="m"))
    assert male["phenotype"] == "Deficient" and male["diplotype"] == "A- 202A_376G/A- 202A_376G"
    normal = D.call_gene("G6PD", None, _gvcf(tmp_path, "G6PD", "B (reference)", "B (reference)", name="n"))
    assert normal["phenotype"] == "Normal" and normal["alleles_excluded_unread"], "alleles needing an unreadable position are named, not silently dropped"
    het = D.call_gene("G6PD", None, _gvcf(tmp_path, "G6PD", "A- 202A_376G", "B (reference)", name="h"))
    assert het["phenotype"] == "Variable"


def test_the_g6pd_class_rule_matches_every_diplotype_cpic_table_row_the_file_holds():
    tables = json.loads((ROOT / "data/cpic_cc0/diplotype_tables.json").read_text())["genes"]["G6PD"]["diplotypes"]
    assert tables
    for key, (cpic, _score) in tables.items():
        parts = key.split("/")
        assert D.g6pd_phenotype(*parts) == cpic, (key, cpic)


def test_a_position_that_was_not_read_excludes_the_alleles_that_need_it_and_says_so(tmp_path):
    ref_letters, own, _r, _u = D._allele_letters("NAT2")
    pos = next(iter(own["*14"]))
    got = D.call_gene("NAT2", None, _gvcf(tmp_path, "NAT2", "*4", "*4", skip={pos}, name="skip"))
    assert "*14" in got["alleles_excluded_unread"] and got["n_positions_read"] == got["n_positions"] - 1
    none = D.call_gene("NAT2", None, None)
    assert none["phenotype"] == "Indeterminate" and "no defining position" in none["reason"]


def test_no_gene_card_and_no_recommendation_text_is_added_and_the_drug_row_reads_the_call():
    assert not set(D.GENES) & set(GENES), "these genes get a call for the drug rows, not a gene card"
    from report.pages.pgx import _build_drug_database_html
    drugs = json.loads((ROOT / "data/cpic_cc0/drug_table.json").read_text())["drugs"]
    rec = next(d for d in drugs if d["drug_name"].lower() == "rosuvastatin")
    finding = {"drug": "rosuvastatin", "genes": ["SLCO1B1", "ABCG2"], "matched_snps": [], "n_matched": 1, "n_markers": 2, "recommendation": rec.get("dosing_recommendation", ""),
               "recommendations": rec["recommendations"], "phenotypes": []}
    base = {"SLCO1B1": {"phenotype": "Normal Function", "phenotype_code": "NM"}}
    before = _build_drug_database_html([finding], base, {"ABCG2": True})
    after = _build_drug_database_html([finding], {**base, "ABCG2": {"phenotype": "Decreased Function", "phenotype_code": "IM",
                                                                     "basis": {"n_positions": 1, "n_positions_read": 1, "diplotype": "x/y", "alleles_excluded_unread": []}}}, {"ABCG2": True})
    assert "; ABCG2 Decreased Function</div>" in after and "; ABCG2 Decreased Function</div>" not in before and "called from the sequence with CPIC" in after

    def advice(html):
        import re
        return sorted(re.findall(r"<li><strong>[^<]*:</strong> (.*?)</li>", html))
    assert advice(before) == advice(after) and advice(after), "every guideline sentence is the same; only which of them is marked as this genome's moved"
    assert "For your phenotype" in after


def test_the_top_drugs_tiers_read_the_new_calls_and_a_deficient_g6pd_is_never_standard_dosing(monkeypatch):
    import pandas as pd

    from pgx import top_drugs as T
    monkeypatch.setattr(T, "_load_reference", lambda: [{"generic": "rosuvastatin"}, {"generic": "rasburicase"}, {"generic": "efavirenz"}])
    monkeypatch.setattr(T, "_load_cpic_db", lambda: {"rosuvastatin": {"genes": {"ABCG2"}, "dosing": "d", "markers": set()}, "rasburicase": {"genes": {"G6PD"}, "dosing": "d", "markers": set()},
                                                    "efavirenz": {"genes": {"CYP2B6"}, "dosing": "d", "markers": set()}})
    monkeypatch.setattr(T, "_load_pgkb", lambda: {})
    monkeypatch.setattr("pgx.core.drug_database_license_block", lambda: "")
    df = pd.DataFrame(columns=["rsid", "chrom", "pos", "genotype"]).set_index("rsid", drop=False)

    def tiers(calls):
        res = T.analyze_top_drugs(df, {"per_gene": {}, "drug_phenotypes": calls})
        return {e["generic"]: t for t in ("actionable", "typed_normal", "pgx_relevant") for e in res[t]}
    assert set(tiers({}).values()) == {"pgx_relevant"}, "no call: every drug is 'your gene unresolved', as before"
    got = tiers({"G6PD": {"phenotype": "Deficient", "phenotype_code": "PM"}, "ABCG2": {"phenotype": "Normal Function", "phenotype_code": "NM"},
                 "CYP2B6": {"phenotype": "Poor Metabolizer", "phenotype_code": "PM"}})
    assert got == {"rasburicase": "actionable", "rosuvastatin": "typed_normal", "efavirenz": "actionable"}
    assert tiers({"G6PD": {"phenotype": "Indeterminate", "phenotype_code": "IND"}})["rasburicase"] == "pgx_relevant"
    from pgx import drug_phenotypes
    assert drug_phenotypes._CODES["Deficient"] == "PM" and drug_phenotypes._CODES["Deficient with CNSHA"] == "PM" and drug_phenotypes._CODES["Variable"] == "IM"


def test_a_reference_block_is_the_grch38_base_not_cpics_reference_letter(tmp_path):
    """G6PD c.1311C>T: GRCh38 carries CPIC's variant letter (A), CPIC's reference sequence has G. A block there says A/A, which is NOT B (reference): it must not be read as the reference allele."""
    pos = 154532439
    assert D._defs()["G6PD"]["grch38_reference"][str(pos)] == "A" and D._allele_letters("G6PD")[0][pos] == "G"
    reader = _gvcf(tmp_path, "G6PD", "B (reference)", "B (reference)", extra={pos: ("A", ["<NON_REF>"], "0/0")}, name="blk")
    # the writer's `extra` record with ALT <NON_REF> is not a reference block (no END), so build the block explicitly
    raw = Path(reader.path[:-3])
    text = raw.read_text().replace(f"chrX\t{pos}\t.\tA\t<NON_REF>\t50\tPASS\t.\tGT:DP:GQ:AD\t0/0:30:60:15,15", f"chrX\t{pos}\t.\tA\t<NON_REF>\t.\tPASS\tEND={pos};MinDP=30\tGT:DP:GQ\t0/0:30:99")
    raw.write_text(text)
    pysam.tabix_compress(str(raw), reader.path, force=True)
    pysam.tabix_index(reader.path, preset="vcf", force=True)
    from core.evidence import EvidenceReader
    got = D.call_gene("G6PD", None, EvidenceReader(reader.path, "GRCh38"))
    assert got["phenotype"] != "Normal" and got["diplotype"] != "B (reference)/B (reference)", got
