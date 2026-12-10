# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The public-truth checks' tables and scoring rules (`tools/benchmark/public_truth_*.py`, `validation/public_truth/`), without any network.

What is pinned: each committed truth table says where it came from (source, URL, SHA-256 and size of the file it was read from, license as
stated, retrieval date); the tables hold what they should (GeT-RM PGx rows for at least 180 of the 1000 Genomes 30x samples, the nine SMN
samples with their two one-copy carriers, PharmVar's star-to-site facts, CPIC's phenotype for the E-336 diplotype); every scoring rule sorts a
synthetic sample into the bucket it should, and a doctored call is caught (positive controls); and slicing a gVCF to the PGx regions changes no
call (NA12878's whole 3.8 GB gVCF against its slice, measured once and committed).
"""
from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest

from tools.benchmark import public_truth_cyp2d6 as C
from tools.benchmark import public_truth_hla as H
from tools.benchmark import public_truth_score as S
from tools.benchmark.hg002_concordance import hemizygous_match

ROOT = Path(__file__).resolve().parents[2]
TRUTH = ROOT / "validation" / "public_truth"
PHARMVAR = json.loads((TRUTH / "pharmvar_star_sites.json").read_text())


def provenance_of(path: Path) -> dict:
    with path.open(encoding="utf-8") as handle:
        first = handle.readline()
    assert first.startswith("# "), f"{path.name} has no provenance line"
    return json.loads(first[2:])


# ── the truth tables ─────────────────────────────────────────────────────────

@pytest.mark.parametrize("name", ["getrm_pgx.tsv", "getrm_smn.tsv"])
def test_every_truth_table_says_where_it_came_from(name):
    p = provenance_of(TRUTH / name)
    for key in ("source", "url", "file", "bytes", "sha256", "license", "built", "builder"):
        assert p.get(key), f"{name}: provenance lacks {key}"
    assert len(p["sha256"]) == 64 and p["bytes"] > 1000


@pytest.mark.parametrize("name", ["pharmvar_star_sites.json", "cpic_phenotypes.json"])
def test_the_fetched_tables_carry_hashes_and_licenses(name):
    p = json.loads((TRUTH / name).read_text())["provenance"]
    assert p["license"] and p["built"] and p["files"]
    assert all(len(f["sha256"]) == 64 and f["bytes"] > 0 and f["url"].startswith("http") for f in p["files"])


def test_getrm_pgx_holds_the_samples_and_genes_it_should():
    truth = S.load_truth()
    samples = {s for s, _ in truth}
    assert len(samples) >= 180 and not any(s.startswith("GM") for s in samples)
    per_gene = {g: sum(1 for _, gg in truth if gg == g) for g in {gg for _, gg in truth}}
    for gene, floor in {"CYP2C19": 95, "CYP2C9": 95, "DPYD": 110, "TPMT": 90, "SLCO1B1": 80, "CYP2B6": 80, "NAT2": 60, "CYP2D6": 115}.items():
        assert per_gene[gene] >= floor, (gene, per_gene[gene])
    assert truth[("HG01190", "CYP2C9")] == "*1/*61"                      # GeT-RM's own 2025-08-01 change, already in the table


def test_getrm_smn_has_the_nine_samples_and_the_two_one_copy_carriers():
    from tools.benchmark import public_truth_smn as M
    rows = M.load_truth()
    assert len(rows) == 9
    assert (rows["NA20760"]["smn1"], rows["NA20760"]["smn2"]) == (1, 1)
    assert (rows["HG01773"]["smn1"], rows["HG01773"]["smn2"]) == (1, 4)
    assert {s for s, r in rows.items() if r["marker"] == "yes"} == {"NA19123", "NA19235", "NA19360"}


def test_pharmvar_and_cpic_facts_the_checks_stand_on():
    c19 = PHARMVAR["stars"]["CYP2C19"]
    assert c19["*2"]["core"] == ["rs4244285:A"] and "rs12248560:T" in c19["*17"]["core"]
    assert PHARMVAR["stars"]["CYP2C9"]["*5"]["core"] == ["rs28371686:G"]
    cpic = json.loads((TRUTH / "cpic_phenotypes.json").read_text())["phenotypes"]
    assert cpic["CYP2C19"]["*2/*17"].startswith("Intermediate")         # E-336: the diplotype the program once called Normal


# ── scoring rules ────────────────────────────────────────────────────────────

C19_PANEL = {"rs4244285": "A", "rs12248560": "T"}


def result(gene_calls: dict[str, tuple[str, int]], code: str = "NM") -> dict:
    return {"phenotype_code": code, "variant_calls": {rs: {"star": "", "genotype": g, "dosage": d, "called": True} for rs, (g, d) in gene_calls.items()}}


def star(text: str, calls: dict, gene: str = "CYP2C19", panel: dict | None = None) -> dict:
    return S.score_star_gene(gene, text, result(calls), PHARMVAR, panel or C19_PANEL)


def test_a_star_gene_concordant_and_the_two_ways_to_be_wrong():
    assert star("*1/*2", {"rs4244285": ("AG", 1), "rs12248560": ("CC", 0)})["bucket"] == "concordant"
    assert star("*2/*17", {"rs4244285": ("AG", 1), "rs12248560": ("CT", 1)})["bucket"] == "concordant"
    miss = star("*2/*17", {"rs4244285": ("AG", 1), "rs12248560": ("CC", 0)})                   # a doctored call: the *17 not seen
    assert miss["bucket"] == "discordant"
    nocall = S.score_star_gene("CYP2C19", "*1/*2", {"phenotype_code": "NM", "variant_calls": {"rs4244285": {"called": False}}}, PHARMVAR, C19_PANEL)
    assert nocall["bucket"] == "input_nocall"


def test_an_allele_outside_the_panel_is_a_limit_not_an_error():
    r = star("*1/*3", {"rs4244285": ("GG", 0), "rs12248560": ("CC", 0)})
    assert r["bucket"] == "concordant_limit" and r["outside_panel"] == ["*3"]


def test_consensus_notations_become_readings():
    assert S.readings("*1/*2") == [[["*1"], ["*2"]]]
    assert S.readings("*28 + *60/*1") == [[["*28", "*60"], ["*1"]]] and "*1" in str(S.readings("*2/(*4)"))
    assert len(S.readings("*1(*5)/*1")) == 2 and S.readings("GG") == []


def test_vkorc1_dpyd_and_ugt1a1_proxy_rules():
    assert S.score_vkorc1("GA", result({"rs9923231": ("CT", 1)}))["bucket"] == "concordant"
    assert S.score_vkorc1("GG", result({"rs9923231": ("CT", 1)}))["bucket"] == "discordant"
    dp = result({"rs3918290": ("CC", 0), "rs55886062": ("AA", 0), "rs67376798": ("TT", 0), "rs56038477": ("CT", 1)})
    assert S.score_dpyd("c.1236G>A het", dp)["bucket"] == "concordant"
    assert S.score_dpyd("*1/*1", dp)["bucket"] == "discordant"
    u = result({"rs887829": ("CT", 1)})
    assert S.score_ugt1a1("*1/*28", u)["bucket"] == "proxy_concordant" and S.score_ugt1a1("*1/*1", u)["bucket"] == "proxy_discordant"


def test_cyp2b6_and_nat2_diplotype_comparison_is_unordered_and_reads_the_alternatives():
    assert S.score_cpic_defined("*6/*1", {"phenotype_code": "IM", "diplotype": "*1/*6"})["bucket"] == "concordant"
    assert S.score_cpic_defined("*6/*1", {"phenotype_code": "NM", "diplotype": "*1/*1"})["bucket"] == "discordant"       # a doctored call
    unphased = {"phenotype_code": "IM", "diplotype": None, "alternatives": ["*1/*6", "*4/*9"]}
    assert S.score_cpic_defined("*1/*6", unphased)["bucket"] == "concordant_among_alternatives"
    assert S.score_cpic_defined("*5/*6", {"phenotype_code": "IND", "diplotype": None, "alternatives": ["*16/*6", "*30/*4"]})["bucket"] == "discordant"
    assert S.score_cpic_defined("*4/*4", {"phenotype_code": "IND", "diplotype": "*4/*4", "alternatives": None})["bucket"] == "concordant_phenotype_indeterminate"


def test_dpyd_haplotype_notation_counts_one_copy_and_two():
    het = result({"rs3918290": ("CC", 0), "rs55886062": ("AC", 1), "rs67376798": ("TT", 0), "rs56038477": ("CC", 0)})
    assert S.score_dpyd("c.1679T>G/ no variant detected", het)["bucket"] == "concordant"
    assert S.score_dpyd("c.1679T>G/c.1679T>G", het)["bucket"] == "discordant"


def test_cyp2d6_scoring_buckets():
    assert C.score_one("*2/*36+*10", {"status": "called", "diplotype": "*10+*36/*2"})["bucket"] == "exact"
    assert C.score_one("*1/(*68)+*4", {"status": "called", "diplotype": "*1/*4"})["bucket"] == "exact_optional"
    assert C.score_one("*4/*5", {"status": "called", "diplotype": "*3/*5"})["bucket"] == "structure_only"
    assert C.score_one("*2 (*35)/*9", {"status": "called", "diplotype": "*35/*9"})["bucket"] == "exact_optional"          # "A (B)": either name
    assert C.score_one("*4/*5", {"status": "called", "diplotype": "*1/*2"})["bucket"] == "mismatch"
    assert C.score_one("*4/*5", {"status": "no_call", "reason": "x"})["bucket"] == "no_call"


def test_hla_truth_matching_and_metrics():
    types = {"DRB1": ["15:01", "03:01"], "DQB1": ["06:02", "02:01"], "B": ["27:05", "57:01"]}
    assert H.carries(types, "DRB1", ("15:01",)) and not H.carries(types, "DRB1", ("04:01",))
    assert H.carries(types, "B", ("27:",)) and H.carries(types, "DQB1", ("02:01",))
    assert H.carries({"DRB1": ["", ""]}, "DRB1", ("15:01",)) is None             # a missing type is not a negative
    m = H.metrics(__import__("collections").Counter(tp=9, fn=1, fp=2, tn=88))
    assert (m["sensitivity"], m["ppv"], m["specificity"]) == (0.9, 0.8182, 0.9778)


def test_a_haploid_truth_call_matches_only_its_own_allele_twice():
    assert hemizygous_match(("C",), ("C", "C"))
    assert not hemizygous_match(("C",), ("C", "T")) and not hemizygous_match(("C",), ("T", "T")) and not hemizygous_match(("A", "G"), ("A", "A"))


# ── slicing the gVCF to the PGx regions changes no call ──────────────────────

def test_the_region_slice_changes_no_call_for_na12878():
    d = json.loads((ROOT / "tests" / "fixtures" / "public_truth_na12878_slice_equivalence.json").read_text())
    assert len(d["full"]) >= 15 and d["full"] == d["slice"]


def test_every_defining_site_lies_inside_the_slice_regions():
    from tools.benchmark import public_truth_pgx as P
    sites = P.defining_sites()
    spans = P.regions(sites)
    assert sum(len(v) for v in sites.values()) >= 200
    for gene, gene_sites in sites.items():
        for chrom, pos in gene_sites:
            assert any(c == f"chr{chrom}" and s <= pos <= e for c, s, e in spans), (gene, chrom, pos)


def test_the_truth_tables_sort_the_same_way_the_checks_read_them():
    with (TRUTH / "getrm_pgx.tsv").open(encoding="utf-8") as h:
        rows = list(csv.DictReader((ln for ln in h if not ln.startswith("#")), delimiter="\t"))
    assert rows and set(rows[0]) == {"sample", "gene", "getrm_consensus"}


def test_vkorc1_counts_the_gene_strands_A_as_the_plus_strand_T():
    assert S.score_vkorc1("AA", result({"rs9923231": ("TT", 2)}))["bucket"] == "concordant"
    assert S.score_vkorc1("AA", result({"rs9923231": ("CC", 0)}))["bucket"] == "discordant"
    assert S.score_vkorc1("GG", result({"rs9923231": ("CC", 0)}))["bucket"] == "concordant"
    assert S.score_vkorc1("GG", result({"rs9923231": ("TT", 2)}))["bucket"] == "discordant"


def test_slco1b1_388_is_free_unless_1b_is_named_and_the_521_site_decides_the_rest():
    panel = {"rs4149056": "C", "rs2306283": "G"}
    g = {"rs4149056": ("TT", 0), "rs2306283": ("GG", 2)}                                       # 388G/G, 521 reference
    assert S.score_star_gene("SLCO1B1", "*1/*1", result(g), PHARMVAR, panel)["bucket"] == "concordant"      # GeT-RM's *1 does not assert 388A
    assert S.score_star_gene("SLCO1B1", "*1B/*1B", result(g), PHARMVAR, panel)["bucket"] == "concordant"
    assert S.score_star_gene("SLCO1B1", "*1B/*1B", result({"rs4149056": ("TT", 0), "rs2306283": ("AA", 0)}), PHARMVAR, panel)["bucket"] == "discordant"
    assert S.score_star_gene("SLCO1B1", "*1/*1", result({"rs4149056": ("CT", 1), "rs2306283": ("AA", 0)}), PHARMVAR, panel)["bucket"] == "discordant"
    assert S.score_star_gene("SLCO1B1", "*1/*21", result(g), PHARMVAR, panel)["bucket"] == "getrm_unmapped"   # an old name PharmVar uses differently


def test_nat2_is_scored_by_site_because_getrm_uses_the_old_nomenclature():
    defs = {"*1": {"sites": []}, "*4": {"sites": [{"rsid": "rs1208", "allele": "A"}]}, "*5": {"sites": [{"rsid": "rs1801280", "allele": "C"}]},
            "*6": {"sites": [{"rsid": "rs1799930", "allele": "A"}, {"rsid": "rs1208", "allele": "A"}]}, "*34": {"sites": [{"rsid": "rs1799930", "allele": "A"}]}}
    het_5_and_6 = {"phenotype_code": "IND", "diplotype": None, "alternatives": ["*5/*6", "*34/*5"]}
    assert S.score_nat2("*5/*6", het_5_and_6, defs)["bucket"] == "concordant"
    assert S.score_nat2("*4/*5 or *5/*6", het_5_and_6, defs)["bucket"] == "concordant_uncertain"            # two possible diplotypes, one matches
    assert S.score_nat2("*4/*5", het_5_and_6, defs)["bucket"] == "discordant"                                # the consensus has no 590G>A the reads carry
    assert S.readings("*4/*5 or *5/*6") == [[["*4"], ["*5"]], [["*5"], ["*6"]]]


def test_cpic_pairs_are_compared_without_regard_to_order():
    assert S.score_cpic_defined("*1/*6", {"phenotype_code": "IM", "diplotype": "*6/*1"})["bucket"] == "concordant"
    assert S.score_cpic_defined("*6/*1", {"phenotype_code": "IM", "diplotype": "*1/*6"})["bucket"] == "concordant"


def test_dpyd_two_variant_diplotype_counts_one_copy_of_each():
    one_each = result({"rs3918290": ("CC", 0), "rs55886062": ("AC", 1), "rs67376798": ("AT", 1), "rs56038477": ("CC", 0)})
    assert S.score_dpyd("c.1679T>G / c.2846A>T", one_each)["bucket"] == "concordant"
    assert S.score_dpyd("c.1601G>A / c.2846A>T", one_each)["bucket"] == "discordant"          # the c.1679T>G the program sees is not in the consensus


def test_slco1b1_388_is_asserted_once_1b_is_named():
    panel = {"rs4149056": "C", "rs2306283": "G"}
    two = result({"rs4149056": ("TT", 0), "rs2306283": ("GG", 2)})
    assert S.score_star_gene("SLCO1B1", "*1/*1B", two, PHARMVAR, panel)["bucket"] == "discordant"           # one *1B named, two copies of 388G read
    assert S.score_star_gene("SLCO1B1", "*1/*1", two, PHARMVAR, panel)["bucket"] == "concordant"           # the same reads under a bare *1: not asserted


def test_an_allele_the_program_lists_as_excluded_is_its_own_bucket_not_a_discordance():
    unreadable = {"phenotype_code": "IND", "diplotype": None, "alternatives": None, "alleles_excluded_unread": ["*18"], "n_positions": 48, "n_positions_read": 48}
    r = S.score_cpic_defined("*1/*18", unreadable)
    assert r["bucket"] == "program_cannot_call_allele" and r["alleles"] == ["*18"]
    assert S.score_cpic_defined("*1/*6", {**unreadable, "diplotype": "*1/*6"})["bucket"] == "concordant_phenotype_indeterminate"


def test_cyp2c19_4_is_outside_the_panel_although_some_of_its_suballeles_carry_a_panel_site():
    r = star("*1/*4", {"rs4244285": ("GG", 0), "rs12248560": ("CC", 0)})
    assert r["bucket"] == "concordant_limit" and r["outside_panel"] == ["*4"]
