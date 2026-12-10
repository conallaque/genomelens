# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PharmCAT-vs-GeT-RM comparison rules (synthetic calls) and the committed result (lane E, T1 Part 1)."""
import json
from pathlib import Path

from tools.benchmark import public_truth_pharmcat as P

RES = json.loads((Path(__file__).resolve().parents[2] / "validation/public_truth/results/pharmcat_getrm.json").read_text())


def call(label):
    return {"labels": [label], "phenotypes": [], "call_source": "MATCHER"}


def test_the_cyp2c19_reference_allele_names_agree():
    assert P.score_gene("CYP2C19", "*1/*1", call("*38/*38"))["bucket"] == "concordant"
    assert P.score_gene("CYP2C19", "*1/*2", call("*38/*38"))["bucket"] == "discordant"


def test_a_parenthesized_allele_is_present_or_absent():
    assert P.score_gene("CYP2B6", "*6/(*27)", call("*1/*6"))["bucket"] == "concordant_ambiguous"
    assert P.score_gene("CYP2B6", "*1/*6", call("*1/*5"))["bucket"] == "discordant"


def test_an_extra_allele_beyond_the_consensus_is_not_a_disagreement_but_a_missing_one_is():
    assert P.score_gene("CYP2B6", "*1/*1", call("*1/*5"))["bucket"] == "pharmcat_extra_allele"
    assert P.score_gene("CYP2B6", "*6/*6", call("*1/*6"))["bucket"] == "discordant"


def test_slco1b1_37_beyond_a_plain_star1_is_more_specific():
    assert P.score_gene("SLCO1B1", "*1/*1", call("*1/*37"))["bucket"] == "concordant_pharmcat_more_specific"
    assert P.score_gene("SLCO1B1", "*1B/*1B", call("*37/*37"))["bucket"] == "concordant"


def test_ugt1a1_60_is_off_pharmcats_panel_and_80_stands_for_28():
    assert P.score_gene("UGT1A1", "*1/*60", call("*1/*1"))["bucket"] == "concordant_panel"
    assert P.score_gene("UGT1A1", "*60/*28", call("*1/*80+*28"))["bucket"] == "concordant_panel"
    assert P.score_gene("UGT1A1", "*28/*28", call("*1/*1"))["bucket"] == "discordant"


def test_dpyd_missing_a_named_variant_is_a_disagreement():
    assert P.score_gene("DPYD", "c.85T>C het", call("c.85T>C (*9A) (heterozygous)"))["bucket"] == "concordant"
    assert P.score_gene("DPYD", "c.85T>C het", call("Reference/Reference"))["bucket"] == "discordant"
    assert P.score_gene("DPYD", "*1/*1", call("c.1627A>G (*5) (heterozygous)"))["bucket"] == "concordant_pharmcat_more_specific"


def test_vkorc1_counts_variant_alleles():
    assert P.score_gene("VKORC1", "GA", call("rs9923231 reference (C)/rs9923231 variant (T)"))["bucket"] == "concordant"


def test_committed_result_names_its_inputs_and_keeps_its_counts():
    m = RES["measured_on"]
    assert m["pharmcat"] == "v3.4.0" and len(m["pharmcat_archive_sha256"]) == 64 and RES["samples"] >= 90 and RES["set"] == "development"
    disc = {g: b.get("discordant", 0) for g, b in RES["by_gene"].items()}
    assert disc["CYP2C19"] == disc["CYP3A5"] == disc["TPMT"] == disc["VKORC1"] == disc["UGT1A1"] == 0
    assert sum(disc.values()) <= 25        # a ratchet at the measured total: more disagreement than this needs a ledger row
