# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The allele frequencies of the PheWAS, Mendelian randomization and genetic-age tables agree with the 1000 Genomes European frequency of the listed effect allele (ledger E-163; the choices are D-P3-15).

THE DEFECT. Each table lists (rsID, effect allele, weight, allele frequency) and predicts a person's value from the dose of the effect allele minus its expectation, 2 x frequency. A frequency that belongs to the
other allele, or is only a rough number, shifts every person's prediction and its spread, and a letter that belongs to the other allele inverts it (the round-9 CAD defect moved the CAD z by about 1 SD).
Read against the observed European frequency of the listed letter in 1000 Genomes phase 3 (the INFO field EUR_AF, 503 samples; `data/validation/table_af_check.json`), 26 of 96 scored entries were more than 0.10 off:
two SORT1 entries carried the minor allele's letter beside the common allele's frequency and a positive weight (so the LDL-raising allele was scored as the lowering one), 16 carried a wrong number, and eight carry
the OTHER allele's frequency and cannot be settled by a frequency (the letter or the sign may be wrong; only the source paper can say). One of the 16 wrong numbers (rs6060369) was already removed from the PheWAS
table as a repeated signal (E-101), so 15 are corrected here.

WHAT THIS PINS. Every variant of the three tables has a measured row; every scored entry is within 0.10 of the measurement except the eight listed open ones; the two SORT1 letters point the right way and a prediction
moves the right way with them. SYNTHETIC genotypes only; the file holds aggregate frequencies, no genotype.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from risk import mendelian_randomization as mr
from risk import phewas
from wellness import genetic_age as ga

DATA = json.loads((Path(__file__).resolve().parents[2] / "data" / "validation" / "table_af_check.json").read_text(encoding="utf-8"))
ROWS = {(r["rsid"], r["effect_now"], r["af_now"]): r for r in DATA["rows"]}
TOL = DATA["rule"]["flagged_gap_above"]

#: entries whose frequency matches the OTHER allele's and that the GWAS Catalog could not settle (candidate-gene entries their sources do not list): the list may shrink, never grow. Six of the original eight
#: were settled from the catalog's effect allele and direction on 26 November 2026 (`SETTLED`).
OPEN = {"rs1800955", "rs1801198"}
#: rsID: (letter, status, the catalog's effect allele and direction for the table's trait): the evidence is in the data file's rows
SETTLED = {"rs1864163": ("G", "af_corrected_by_catalog"), "rs9349379": ("A", "af_corrected_by_catalog"), "rs77924615": ("G", "af_corrected_by_catalog"),
           "rs10741657": ("G", "af_corrected_by_catalog"), "rs2153960": ("A", "af_corrected_by_catalog"), "rs2954029": ("A", "letter_corrected_by_catalog"),
           "rs143384": ("G", "letter_corrected_by_catalog")}      # rs143384: E-170, 27 November 2026 (it had been `unscorable`: its T is the reverse-strand letter for A)
#: entries phase 3 cannot score (an insertion, or no coordinate): named, left alone. Three more were `unscorable` because their letter is not an allele at the site (dose 0 for everyone, the expected score still counting them): rs143384 was corrected and the other two removed (E-170)
UNSCORABLE = {"rs1799750", "rs909241"}
#: entries removed from the PheWAS table (E-170): a letter no genotype carries, a frequency that matches neither allele, and no record in the GWAS Catalog
REMOVED = {"rs10925130", "rs2810226"}


def table_entries():
    out = []
    for d in phewas.PHEWAS_TRAITS.values():
        out += [("risk/phewas.py", v[0], v[1], v[3]) for v in d["variants"]]
    for m in mr.MR_LIBRARY:
        out += [("risk/mendelian_randomization.py", v[0], v[1], v[3]) for v in m["exposure_snps"]]
    for name in ("LONGEVITY_VARIANTS", "SKIN_AGING_VARIANTS", "TELOMERE_VARIANTS"):
        out += [("wellness/genetic_age.py", v[0], v[1], v[3]) for v in getattr(ga, name)]
    return out


def observed(row):
    return row.get("eur_af_effect_now", row.get("eur_af_effect_before"))


def frame(genotypes):
    return pd.DataFrame({"genotype": list(genotypes.values())}, index=pd.Index(list(genotypes), name="rsid"))


# ── the measurement and its rules ────────────────────────────────────────────────────────────────

def test_every_scored_entry_names_a_letter_that_1000_genomes_phase_3_observes_somewhere():
    """R8's guard (E-424, review round R8-09, 2026-11-28) asked that every effect allele have a 1000 Genomes frequency above 0.01. As written it would stop four true rare variants (rs2229616 0.007, rs2814778 0.006,
    rs3798220 0.0099 and rs671, which is 0.0 in Europeans and 0.036 worldwide), so the rule is: the listed letter is observed in phase 3 SOMEWHERE (a European or a worldwide frequency of at least 0.005). A dead letter
    (rs143384's reverse-strand T) is observed nowhere; the entries that are not scored (removed, unscorable) are named elsewhere in this file. The plus-strand half of the guard is
    `tests/structure/test_effect_letters_are_alleles.py`; the agreement half is the test below this one and, for the polygenic panels, `test_prs_allele_frequencies_a32.py`."""
    dead = []
    for r in DATA["rows"]:
        if r["status"] in ("removed", "unscorable"):
            continue
        eur = r.get("eur_af_effect_now", r.get("eur_af_effect_before"))
        world = r.get("global_af_effect_now", r.get("global_af_effect_before"))
        if max(eur or 0.0, world or 0.0) < 0.005:
            dead.append((r["rsid"], r["effect_now"], eur, world))
    assert dead == [], dead


def test_the_file_states_its_rule_source_and_holds_no_genotype():
    assert TOL == 0.10 and DATA["rule"]["swap_suspect_when_af_within"] == 0.05
    assert "1000 Genomes phase 3" in DATA["source"]["samples"] and "EUR_AF" in DATA["source"]["samples"]
    assert not any("genotype" in k for r in DATA["rows"] for k in r), "aggregate frequencies only"
    assert {r["status"] for r in DATA["rows"]} <= {"agrees", "af_corrected", "letter_corrected", "af_corrected_by_catalog", "letter_corrected_by_catalog", "open_letter_unverified", "unscorable", "removed"}


def test_every_variant_of_the_three_tables_has_a_measured_row_that_says_what_the_table_says():
    """A variant added to a table without a measurement, or an af edited without one, fails here."""
    entries = table_entries()
    assert len(entries) >= 140, "the premise: the three tables still hold their entries (145 when this was written)"
    for table, rsid, effect, af in entries:
        row = ROWS.get((rsid, effect, af))
        assert row is not None, (table, rsid, effect, af, "no measured row with these values")
        assert table in row["tables"], (table, rsid)


def test_every_scored_entry_is_within_the_tolerance_of_the_measured_european_frequency_except_the_open_ones():
    checked = 0
    for r in DATA["rows"]:
        if r["status"] in ("agrees", "af_corrected", "letter_corrected", "af_corrected_by_catalog", "letter_corrected_by_catalog"):
            assert abs(r["af_now"] - observed(r)) <= TOL + 1e-9, (r["rsid"], r["effect_now"], r["af_now"], observed(r))
            checked += 1
    assert checked >= 80, checked


def test_the_open_and_unscorable_entries_are_exactly_the_listed_ones():
    assert {r["rsid"] for r in DATA["rows"] if r["status"] == "open_letter_unverified"} == OPEN
    assert {r["rsid"] for r in DATA["rows"] if r["status"] == "unscorable"} == UNSCORABLE
    assert {r["rsid"] for r in DATA["rows"] if r["status"] == "removed"} == REMOVED


def test_the_removed_entries_are_in_no_table_and_say_why():
    """E-170. An entry whose letter no genotype carries still added weight x 2 x frequency to the expected score: a constant bias in every prediction. Removed rows keep their numbers and their reason."""
    listed = {rsid for _table, rsid, _e, _a in table_entries()}
    for r in DATA["rows"]:
        if r["status"] == "removed":
            assert r["rsid"] not in listed, r["rsid"]
            assert r["effect_now"] is None and r["af_now"] is None and "neither the REF base" in r["why"] and "no record" in r["catalog_note"] and r["removed_in"].startswith("E-170"), r["rsid"]


def test_each_open_entry_really_carries_the_other_alleles_frequency():
    """The premise of leaving it open: its af is within 0.05 of one minus the observed frequency of its letter, and the gap to the letter's own frequency is above the tolerance."""
    for r in DATA["rows"]:
        if r["status"] == "open_letter_unverified":
            assert r["gap_before"] > TOL and abs(r["af_now"] - r["eur_af_other_allele"]) <= 0.05, r["rsid"]


def test_a_corrected_number_is_the_measured_frequency_and_the_corrected_letters_keep_their_frequency():
    for r in DATA["rows"]:
        if r["status"] == "af_corrected":
            assert r["af_before"] != r["af_now"] and abs(r["af_now"] - r["eur_af_effect_before"]) < 0.006, r["rsid"]
        if r["status"] == "letter_corrected":
            assert r["af_now"] == r["af_before"] and r["effect_now"] != r["effect_before"] and abs(r["af_now"] - r["eur_af_effect_now"]) <= TOL, r["rsid"]
    assert {r["rsid"] for r in DATA["rows"] if r["status"] == "letter_corrected"} == {"rs599839", "rs646776"}
    assert sum(1 for r in DATA["rows"] if r["status"] == "af_corrected") == 15


# ── the two SORT1 letters, and what a prediction does with them ──────────────────────────────────

def test_the_sort1_letters_are_the_common_alleles_that_raise_ldl():
    ldl = {v[0]: v for v in phewas.PHEWAS_TRAITS["LDL cholesterol"]["variants"]}
    assert ldl["rs599839"][1] == "A" and ldl["rs599839"][2] > 0 and ldl["rs599839"][3] == 0.78
    mr_ldl = next(m for m in mr.MR_LIBRARY if m["exposure"] == "Genetically predicted LDL cholesterol")
    inst = {v[0]: v for v in mr_ldl["exposure_snps"]}
    assert inst["rs646776"][1] == "T" and inst["rs646776"][2] > 0 and inst["rs646776"][3] == 0.78


def test_a_person_with_two_copies_of_the_common_sort1_allele_is_predicted_higher_ldl_than_one_with_none():
    """Before: the letter was the minor allele, so the person with two copies of the LDL-RAISING allele was predicted LOWER than the one with none."""
    d = phewas.PHEWAS_TRAITS["LDL cholesterol"]
    rest = {v[0]: v[1] + v[1] for v in d["variants"] if v[0] != "rs599839"}
    high = phewas._score_trait(frame({**rest, "rs599839": "AA"}), d, None)
    low = phewas._score_trait(frame({**rest, "rs599839": "GG"}), d, None)
    assert high["predicted_value"] > low["predicted_value"]


def test_the_mr_ldl_exposure_score_rises_with_the_common_sort1_allele():
    inst = next(m for m in mr.MR_LIBRARY if m["exposure"] == "Genetically predicted LDL cholesterol")["exposure_snps"]
    rest = {v[0]: v[1] + v[1] for v in inst if v[0] != "rs646776"}
    z_tt, n1 = mr._score_exposure(frame({**rest, "rs646776": "TT"}), inst)
    z_cc, n2 = mr._score_exposure(frame({**rest, "rs646776": "CC"}), inst)
    assert n1 == n2 == len(inst) and z_tt > z_cc


# ── the six the GWAS Catalog settled, and the two it could not (26 November 2026) ──────────────────

def test_the_settled_entries_carry_their_evidence_and_the_letter_and_number_the_evidence_says():
    by = {r["rsid"]: r for r in DATA["rows"]}
    for rs, (letter, status) in SETTLED.items():
        r = by[rs]
        assert r["status"] == status and r["effect_now"] == letter and r["evidence"], rs
        assert all(e["pmid"] and e["accession"] and e["effect_allele"] for e in r["evidence"]), rs
        assert abs(r["af_now"] - observed(r)) <= 0.01, (rs, r["af_now"], observed(r))
        assert (rs, letter, r["af_now"]) in ROWS, "the table says what the file says"


def test_the_two_that_stay_open_say_why_the_catalog_could_not_settle_them():
    by = {r["rsid"]: r for r in DATA["rows"]}
    for rs in OPEN:
        assert by[rs]["status"] == "open_letter_unverified" and "Not settled" in by[rs]["catalog_note"] and "candidate-gene" in by[rs]["catalog_note"], rs
    assert {r["rsid"] for r in DATA["rows"] if r["status"] == "open_letter_unverified"} == OPEN


def test_the_triglyceride_raising_allele_at_trib1_is_a_and_a_person_with_two_copies_is_predicted_higher_than_one_with_none():
    """Before: the letter was T, the allele that LOWERS triglycerides, with a positive weight, so two copies of the raising allele (AA) were predicted LOWER than none."""
    d = phewas.PHEWAS_TRAITS["Triglycerides"]
    (v,) = [v for v in d["variants"] if v[0] == "rs2954029"]
    assert v[1] == "A" and v[2] > 0 and abs(v[3] - 0.55) <= 0.01
    rest = {u[0]: u[1] + u[1] for u in d["variants"] if u[0] != "rs2954029"}
    high = phewas._score_trait(frame({**rest, "rs2954029": "AA"}), d, None)
    low = phewas._score_trait(frame({**rest, "rs2954029": "TT"}), d, None)
    assert high["predicted_value"] > low["predicted_value"]


def test_the_vitamin_d_entry_names_the_common_allele_that_lowers_it_in_the_phewas_trait_and_both_mr_exposures():
    """CYP2R1: A raises 25-hydroxyvitamin D (Jiang 2018, Sallinen 2020) and is the minor allele; the table's G is the common allele (0.62) and its negative weight is right."""
    (v,) = [v for v in phewas.PHEWAS_TRAITS["25-OH Vitamin D"]["variants"] if v[0] == "rs10741657"]
    assert v[1] == "G" and v[2] < 0 and abs(v[3] - 0.62) <= 0.01
    seen = [w for m in mr.MR_LIBRARY for w in m["exposure_snps"] if w[0] == "rs10741657"]
    assert len(seen) == 2 and all(w[1] == "G" and w[2] < 0 and abs(w[3] - 0.62) <= 0.01 for w in seen)
