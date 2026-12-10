# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The weight of each PheWAS and Mendelian randomization entry has the sign the GWAS Catalog reports for the table's own trait (ledger E-164, found by comparing every entry with the catalog; D-P3-18).

THE DEFECT. The allele-frequency screen of E-163 cannot see a wrong SIGN: an entry whose frequency is right and whose weight points the wrong way predicts the opposite of the truth for everyone but the average person.
Reading the GWAS Catalog (public REST API v2) for the effect allele and direction of each entry's own trait, 78 of 91 entries with evidence agree and four were contradicted by every source that reports a direction:
ARHGEF3 rs1354034 (T was entered as RAISING platelets; it lowers them), SHBG rs1799941 (A was entered as lowering testosterone; it raises total testosterone and lowers the free fraction, which the old comment described),
CUBN rs1801222 (G was entered as lowering B12; it raises it) and FUT2 rs602662 (A was entered as lowering B12; it raises it). SYNTHETIC genotypes only; the file holds aggregate association facts from public sources.

A FIFTH (ledger E-169, 27 November 2026). IL6R rs2228145 (Asp358Ala) was listed as unsettled on a wrong reading of the CRP literature ("the C allele raises CRP, as the table says"); it is the reverse. The Ala358 variant allele C raises circulating IL-6 and REDUCES C-reactive protein, 8.35% per
allele (Swerdlow 2012, PMID 22421340, the same SNP as rs8192284), and the catalog's protein-level entry names A, the other allele, as the CRP-raising one (Pietzner 2021, GCST90247165, +0.108, risk allele frequency 0.60). Lane A's independent re-run of this check found it. Corrected in the PheWAS CRP trait
and the MR CRP exposure.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from risk import mendelian_randomization as mr
from risk import phewas

DATA = json.loads((Path(__file__).resolve().parents[2] / "data" / "validation" / "table_af_check.json").read_text(encoding="utf-8"))
SIGNS = DATA["signs"]
CORRECTED = {c["rsid"]: c for c in SIGNS["corrected"]}


def frame(genotypes):
    return pd.DataFrame({"genotype": list(genotypes.values())}, index=pd.Index(list(genotypes), name="rsid"))


def entry(trait, rsid):
    (v,) = [v for v in phewas.PHEWAS_TRAITS[trait]["variants"] if v[0] == rsid]
    return v


def test_the_file_names_the_five_corrections_with_evidence_and_the_unsettled_ones_with_a_reason():
    assert set(CORRECTED) == {"rs1354034", "rs1799941", "rs1801222", "rs602662", "rs2228145"}
    for c in CORRECTED.values():
        assert c["sign_before"] != c["sign_now"] and c["why"] and c["evidence"] and all(e["pmid"] and e["accession"] for e in c["evidence"])
    assert {n["rsid"] for n in SIGNS["not_settled"]} == {"rs6259", "rs602662", "rs727428", "rs7903146", "rs524952", "rs1801198", "rs1800955"}
    assert all(n["note"] for n in SIGNS["not_settled"])


def test_every_corrected_entry_has_the_sign_the_file_says_in_every_table_that_lists_it():
    seen = 0
    for c in SIGNS["corrected"]:
        want = 1 if c["sign_now"] == "+" else -1
        for table, trait_tables in (("risk/phewas.py", [v for t, d in phewas.PHEWAS_TRAITS.items() for v in d["variants"] if t == c["trait"].split(",")[0]]),
                                    ("risk/mendelian_randomization.py", [v for m in mr.MR_LIBRARY for v in m["exposure_snps"] if m["exposure"] == c.get("mr_exposure")])):
            if table not in c["tables"]:
                continue
            hits = [v for v in trait_tables if v[0] == c["rsid"] and v[1] == c["letter"]]
            assert hits and all((v[2] > 0) == (want > 0) for v in hits), (c["rsid"], table, hits)
            seen += len(hits)
    assert seen == 7, "platelets, testosterone in the PheWAS trait and the MR exposure, the two B12 entries, and CRP in the PheWAS trait and the MR exposure"


def test_a_person_with_two_copies_of_the_platelet_lowering_allele_is_predicted_fewer_platelets_than_one_with_none():
    d = phewas.PHEWAS_TRAITS["Platelets"]
    assert phewas._score_trait(frame({"rs1354034": "TT"}), d, None)["predicted_value"] < phewas._score_trait(frame({"rs1354034": "CC"}), d, None)["predicted_value"]


def test_two_copies_of_the_shbg_raising_allele_predict_more_total_testosterone_in_the_phewas_trait_and_the_mr_exposure():
    d = phewas.PHEWAS_TRAITS["Testosterone (men)"]
    rest = {u[0]: u[1] + u[1] for u in d["variants"] if u[0] != "rs1799941"}
    assert phewas._score_trait(frame({**rest, "rs1799941": "AA"}), d, None)["predicted_value"] > phewas._score_trait(frame({**rest, "rs1799941": "GG"}), d, None)["predicted_value"]
    inst = next(m for m in mr.MR_LIBRARY if m["exposure"] == "Genetically predicted serum testosterone (men)")["exposure_snps"]
    rest = {u[0]: u[1] + u[1] for u in inst if u[0] != "rs1799941"}
    z_aa, _ = mr._score_exposure(frame({**rest, "rs1799941": "AA"}), inst)
    z_gg, _ = mr._score_exposure(frame({**rest, "rs1799941": "GG"}), inst)
    assert z_aa > z_gg


def test_the_two_b12_raising_alleles_are_predicted_higher_b12_when_carried():
    d = phewas.PHEWAS_TRAITS["Serum vitamin B12"]
    rest = {u[0]: u[1] + u[1] for u in d["variants"] if u[0] not in ("rs1801222", "rs602662")}
    base = phewas._score_trait(frame({**rest, "rs1801222": "AA", "rs602662": "GG"}), d, None)["predicted_value"]
    assert phewas._score_trait(frame({**rest, "rs1801222": "GG", "rs602662": "GG"}), d, None)["predicted_value"] > base, "G at CUBN raises B12"
    assert phewas._score_trait(frame({**rest, "rs1801222": "AA", "rs602662": "AA"}), d, None)["predicted_value"] > base, "A at FUT2 raises B12"


def test_two_copies_of_the_crp_lowering_il6r_allele_are_predicted_lower_crp_in_the_phewas_trait_and_the_mr_exposure():
    """E-169. C is the Asp358Ala allele: it raises IL-6 and LOWERS CRP (Swerdlow 2012), so CC is predicted lower than AA. Before, the weight was +0.06 and the person with two copies was predicted HIGHER."""
    d = phewas.PHEWAS_TRAITS["C-Reactive Protein"]
    rest = {u[0]: u[1] + u[1] for u in d["variants"] if u[0] != "rs2228145"}
    assert phewas._score_trait(frame({**rest, "rs2228145": "CC"}), d, None)["predicted_value"] < phewas._score_trait(frame({**rest, "rs2228145": "AA"}), d, None)["predicted_value"]
    inst = next(m for m in mr.MR_LIBRARY if m["exposure"] == "Genetically predicted CRP (chronic inflammation)")["exposure_snps"]
    rest = {u[0]: u[1] + u[1] for u in inst if u[0] != "rs2228145"}
    z_cc, n_cc = mr._score_exposure(frame({**rest, "rs2228145": "CC"}), inst)
    z_aa, n_aa = mr._score_exposure(frame({**rest, "rs2228145": "AA"}), inst)
    assert n_cc == n_aa == len(inst) and z_cc < z_aa


def test_the_il6r_crp_entry_has_the_same_negative_weight_in_both_tables_and_its_evidence_names_the_literature_and_the_catalog():
    (v,) = [v for v in phewas.PHEWAS_TRAITS["C-Reactive Protein"]["variants"] if v[0] == "rs2228145"]
    (w,) = [w for m in mr.MR_LIBRARY if m["exposure"] == "Genetically predicted CRP (chronic inflammation)" for w in m["exposure_snps"] if w[0] == "rs2228145"]
    assert v[1] == w[1] == "C" and v[2] == w[2] < 0
    c = CORRECTED["rs2228145"]
    assert c["sign_before"] == "+" and c["sign_now"] == "-" and c["mr_exposure"] == "Genetically predicted CRP (chronic inflammation)"
    assert {e["pmid"] for e in c["evidence"]} >= {"34648354", "31217584"} and all(e["accession"] for e in c["evidence"])
    assert [(x["pmid"], x["doi"]) for x in c["literature"]] == [("22421340", "10.1016/S0140-6736(12)60110-X")] and "8.35%" in c["literature"][0]["finding"]
