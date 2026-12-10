# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-430: tier 1 does not score a curated row from a genotype written on the other strand.

`risk_copies` counts the row's risk letter inside the genotype with no strand flip. The committed synthetic chip types MTHFR C677T as C/T, the coding-strand letters, where the plus strand
(and this row: risk A, normal G) reads G/A, so the risk letter never appeared and the row read "no risk allele" with nothing said; a real file on the other strand would read every carrier the
same way. A genotype made only of the complements of the row's two letters, and of neither of them, is now refused with its reason (`curated_genotype_strand`), the way a row whose own letter
cannot be counted is. SYNTHETIC frames and the committed curated table only; no genome is read.
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from core.tier1 import curated_genotype_strand as strand
from core.tier1 import load_snp_database, tier1_lookup

ROOT = Path(__file__).resolve().parents[2]
DB = load_snp_database()
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _frame(rsid: str, gt: str) -> pd.DataFrame:
    return pd.DataFrame({"chrom": ["1"], "pos": [11796321], "genotype": [gt]}, index=pd.Index([rsid], name="rsid"))


def _row(rsid: str, gt: str) -> dict:
    rows, _apoe = tier1_lookup(_frame(rsid, gt), {rsid: DB[rsid]})
    [r] = rows
    return r


@pytest.mark.parametrize("gt", ["GG", "GA", "AG", "AA", "GC", "CG", "AC", "TG"])
def test_plus_strand_letters_and_a_row_letter_beside_a_third_letter_pass(gt):
    """MTHFR C677T (risk A, normal G): the four plus-strand genotypes pass, and so does one of the row's letters beside a rare third letter (counted as before)."""
    assert strand("rs1801133", "A", "G", gt) == (True, "")


@pytest.mark.parametrize("gt", ["CT", "TC", "CC", "TT"])
def test_the_complements_of_the_rows_letters_are_refused_with_the_reason(gt):
    ok, why = strand("rs1801133", "A", "G", gt)
    assert not ok and "complements of this row's letters" in why and "rs1801133" in why and "opposite strands" in why and "not scored" in why
    assert "not decided here" in why and "not on the plus strand" not in why      # the old text blamed the file; on a plus-strand VCF it is the row that is on the other strand


@pytest.mark.parametrize("gt", ["AA", "AT", "TA", "TT", "CG", "", "--", "DI", "DD", "II", "NN", "A", "T"])
def test_a_site_that_cannot_show_a_flip_and_unreadable_genotypes_pass(gt):
    """A/T rows cannot show a strand flip; a no-call or an indel code has nothing to compare with."""
    assert strand("rsX", "A", "T", gt) == (True, "")


def test_a_row_with_no_normal_letter_or_an_indel_marker_passes():
    assert strand("rsX", "A", "", "CT") == (True, "")
    assert strand("rsX", "DEL", "G", "CT") == (True, "")


def test_tier_one_estimates_the_mthfr_row_instead_of_reading_no_risk_allele():
    """The synthetic chip's reading: C/T at a G/A site. It was 0 copies with nothing said; then refused (E-430); since E-182 an expected count, flagged, with the reason beside it."""
    r = _row("rs1801133", "CT")
    e = r["strand_estimate"]
    assert r["unresolved"] is False and r["risk_copies"] is None and r["risk_copies_estimated"] is True and e["flag"] == "estimated: strand not confirmed"
    assert (e["copies_if_plus"], e["copies_if_other"]) == (0, 1) and e["p_plus"] == 0.0 and e["expected_copies"] == 1.0        # C/T is not a genotype anyone carries there; G/A is
    assert e["reason"].startswith("the file is written on the other strand") and "plus-strand letters" in e["reason"] and len(e["reason"].split(":")[0]) < 100
    assert r["my_genotype"] == "CT" and r["risk_allele"] == "A"


@pytest.mark.parametrize("gt,copies", [("GG", 0), ("GA", 1), ("AG", 1), ("AA", 2)])
def test_tier_one_counts_the_plus_strand_genotypes_as_before(gt, copies):
    r = _row("rs1801133", gt)
    assert r["unresolved"] is False and r["risk_copies"] == copies and r["unresolved_reason"] == ""


def test_no_plus_strand_genotype_of_any_curated_row_is_refused_and_every_other_strand_one_is():
    """Across the whole curated table: the three plus-strand genotypes built from a row's own letters always pass (no false alarm), and the three built from their
    complements are refused for every row whose two letters are not each other's complements (the flip is undetectable there, and passes)."""
    n_checked = n_flip_refused = 0
    for rsid, e in DB.items():
        risk, norm = str(e["risk_allele"]).upper(), str(e.get("normal_allele") or "").upper()
        if risk not in COMP or norm not in COMP or risk == norm:
            continue
        n_checked += 1
        for gt in (norm + norm, norm + risk, risk + risk):
            assert strand(rsid, risk, norm, gt) == (True, ""), (rsid, gt)
        flipped = [COMP[norm] * 2, COMP[norm] + COMP[risk], COMP[risk] * 2]
        for gt in flipped:
            ok, _why = strand(rsid, risk, norm, gt)
            if COMP[risk] == norm:                       # A/T or C/G: a complement IS the row's own letter
                assert ok, (rsid, gt)
            else:
                assert not ok, (rsid, gt)
        if COMP[risk] != norm:
            n_flip_refused += 1
    assert n_checked >= 500 and n_flip_refused >= 400, (n_checked, n_flip_refused)


# ── E-173b: the row is read by dbSNP's plus-strand letters (the author: "orient them") ─────────────────────────────────────────────────────────────────────

def test_the_normal_letter_is_read_as_the_plus_strand_reference_and_the_stored_letter_is_left_alone():
    from core.tier1 import curated_normal_as_plus_reference as plus_normal
    assert plus_normal("rs1801155", "G")[0] == "T" and plus_normal("rs1801155", "G")[2] is True           # APC I1307K: the stored G is another allele of the site
    assert plus_normal("rs76151636", "C")[:2] == ("G", "the curated normal letter C was read as the plus-strand reference G (dbSNP; the stored letter is written on the other strand)")
    assert plus_normal("rs28940279", "T")[0] == "A"                                                       # ASPA E285A: the stored T is the complement of the reference
    assert plus_normal("rs1801133", "G") == ("G", "", True)                                                # already the reference: nothing said
    assert plus_normal("rs1801133", "")[0] == "G"                                                          # a row with no normal letter is given the reference
    assert plus_normal("rs0000000001", "C") == ("C", "", False)                                           # a site dbSNP does not place keeps its letter
    assert DB["rs1801155"]["normal_allele"] == "G"                                                         # the curated table itself is untouched


#: three of the four high-significance rows tier 1 refused in each public genome (E-430's real-data effect); the risk letter is a correct plus-strand ALT, the stored normal letter is not. The fourth, BRCA2 rs28897743,
#: was a row whose own strand is not established (E-179); the author retired it on 2026-11-30 (its rsID is c.7007G>A/C/T, not the 6174delT it was named for). ATP7B's stored normal letter was
#: written on the plus strand the same day (E-179), and it still scores all four genotypes.
FOUR = {"rs1801155": ("APC I1307K", "T", "A"), "rs76151636": ("ATP7B H1069Q", "G", "T"), "rs28940279": ("ASPA E285A", "A", "C")}


@pytest.mark.parametrize("rsid", sorted(FOUR))
def test_the_four_rows_tier_one_refused_for_a_wrong_normal_letter_are_scored_from_a_plus_strand_genotype(rsid):
    _name, ref, risk = FOUR[rsid]
    for gt, copies in ((ref + ref, 0), (ref + risk, 1), (risk + ref, 1), (risk + risk, 2)):
        frame = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": [gt]}, index=pd.Index([rsid], name="rsid"))
        rows, _apoe = tier1_lookup(frame, {rsid: DB[rsid]})
        [r] = rows
        assert r["unresolved"] is False and r["risk_copies"] == copies and r["risk_allele"] == risk, (rsid, gt, r["unresolved_reason"])


def test_a_flipped_file_is_still_caught_at_those_rows_with_the_note_first():
    """ATP7B H1069Q (plus-strand G reference, T risk): a file on the other strand reads C/C for G/G and C/A for G/T. Both are refused, never read as clear."""
    for flipped, expected in (("CC", 0.0), ("CA", 1.0), ("AC", 1.0)):           # E-182: estimated, never read as clear; C is not a letter of the site, so the other strand's reading carries the weight
        frame = pd.DataFrame({"chrom": ["13"], "pos": [1], "genotype": [flipped]}, index=pd.Index(["rs76151636"], name="rsid"))
        [r], _apoe = tier1_lookup(frame, {"rs76151636": DB["rs76151636"]})
        e = r["strand_estimate"]
        assert r["unresolved"] is False and r["risk_copies"] is None and r["risk_copies_estimated"] is True and e["expected_copies"] == expected, (flipped, e)
        assert e["reason"].startswith("the file is written on the other strand at this site") and "plus-strand letters" in e["reason"]


def test_complementing_the_whole_row_would_have_missed_every_atp7b_carrier():
    """Why the RISK letter is not re-oriented: T is a correct plus-strand ALT of rs76151636 and its complement A is another ALT there."""
    import csv
    with open(ROOT / "data" / "dbsnp_alleles.tsv", encoding="utf-8", newline="") as fh:
        t = next(r for r in csv.DictReader(fh, delimiter="\t") if r["rsid"] == "rs76151636")
    assert t["ref"] == "G" and sorted(t["alts"].split(",")) == ["A", "T"]
    frame = pd.DataFrame({"chrom": ["13"], "pos": [1], "genotype": ["GT"]}, index=pd.Index(["rs76151636"], name="rsid"))
    [r], _apoe = tier1_lookup(frame, {"rs76151636": DB["rs76151636"]})
    assert r["risk_allele"] == "T" and r["risk_copies"] == 1                                                # the carrier is found


def test_every_curated_row_dbsnp_places_has_no_false_refusal_from_its_own_plus_strand_letters():
    """Across the whole curated table, with the row read by dbSNP's letters: the plus-strand genotypes made of the reference and the risk letter are never refused, and, where the
    pair is not an A/T or C/G one, the genotypes made of their complements are."""
    from core.tier1 import curated_letter_countable
    from core.tier1 import curated_normal_as_plus_reference as plus_normal
    n = n_refused = n_stored_wrong = 0
    for rsid, e in DB.items():
        risk = str(e["risk_allele"]).upper()
        norm, _note, from_db = plus_normal(rsid, str(e.get("normal_allele") or ""), risk)
        if not from_db or risk not in COMP or norm not in COMP or not curated_letter_countable(rsid, risk)[0]:
            continue                          # no placement, or the row's other allele is not known (a common-trait row with several ALTs): nothing is compared
        n += 1
        n_stored_wrong += norm != str(e.get("normal_allele") or "").upper()
        for gt in {norm + norm, norm + risk, risk + norm, risk + risk}:
            assert strand(rsid, risk, norm, gt, row_is_plus=True) == (True, ""), (rsid, gt)
        pair = {risk, norm}
        for gt in {COMP[a] + COMP[b] for a in pair for b in pair}:
            ok, why = strand(rsid, risk, norm, gt, row_is_plus=True)
            if set(gt) & pair or not {COMP[c] for c in gt} <= pair:
                assert ok, (rsid, gt)
            else:
                assert not ok and why.startswith(("the file is written on the other strand", "the genotype ")), (rsid, gt)       # E-382: a multiallelic homozygote says both explanations
                n_refused += 1
    assert n >= 500 and n_stored_wrong >= 5 and n_refused >= 250, (n, n_stored_wrong, n_refused)     # n_stored_wrong 9 since RC4a (2026-12-01) retired rows that stored one


@pytest.mark.parametrize("rsid,gt", [("rs1042714", "CC"), ("rs1800795", "GG"), ("rs1801282", "GG"), ("rs2070673", "TT")])      # ADRB2, IL6, PPARG, CYP2E1: genes on the plus strand (E-182: TP53 and SLC45A2, here until 2026-11-29, were written the way a minus-strand transcript reads and were corrected)
def test_a_common_trait_row_whose_risk_letter_is_the_reference_still_scores_its_homozygous_alternate(rsid, gt):
    """The first version collapsed such a row's pair to the reference alone and refused 11 correct homozygous-alternate genotypes in three public genomes (measured); the row keeps
    its other allele now (the stored letter when dbSNP registers it as an ALT)."""
    frame = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": [gt]}, index=pd.Index([rsid], name="rsid"))
    [r], _apoe = tier1_lookup(frame, {rsid: DB[rsid]})
    assert r["unresolved"] is False and r["risk_copies"] == 0, (rsid, gt, r["unresolved_reason"])


# ── E-382 (2026-11-29): the note says only what was detected; a whole-genome VCF is always on the plus strand ─────────────────────────────────────────────

#: RC4a (2026-12-01): KIF6 rs2549513 (a MAF-region site) and AMH rs7176464 (an RGMA-region site) were retired or re-keyed; the strand rule is tested on them as they stood on main 6bf5c36b
_FORMER = json.loads((Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "rc4a_flagged_rows_before.json").read_text(encoding="utf-8"))["rows"]

def _frame_row(rsid: str, gt: str, source: str, entry: dict | None = None) -> dict:
    frame = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": [gt], "source": [source]}, index=pd.Index([rsid], name="rsid"))
    [r], _apoe = tier1_lookup(frame, {rsid: entry or DB[rsid]})
    return r


@pytest.mark.parametrize("rsid,gt", [("rs2549513", "AA"), ("rs7176464", "GG")])
def test_a_plus_strand_file_with_another_allele_of_the_site_is_scored_as_no_copy_of_the_risk_letter(rsid, gt):
    """AMH rs7176464 GG and KIF6 rs2549513 AA, as the public genomes carry them: both the row's stored letters are plus-strand letters of the site (the reference or a registered ALT),
    and a whole-genome VCF cannot be on the other strand, so the genotype is one more allele of a multiallelic site and holds no copy of the risk letter."""
    r = _frame_row(rsid, gt, "wgs", _FORMER[rsid])
    assert r["unresolved"] is False and r["risk_copies"] == 0 and r["unresolved_reason"] == ""
    chip = _frame_row(rsid, gt, "chip", _FORMER[rsid])                      # a chip's strand is not known: estimated (E-182), with both explanations in the reason
    why = chip["strand_estimate"]["reason"]
    assert chip["unresolved"] is False and chip["risk_copies"] is None and chip["risk_copies_estimated"] is True
    assert "the file may be written on the other strand" in why and "the person may carry another allele of the site" in why


@pytest.mark.parametrize("rsid", ["rs143383"])
def test_a_plus_strand_file_at_a_row_stored_on_the_other_strand_blames_the_row_and_not_the_file(rsid):
    """A SYNTHETIC row with the letters GDF5 rs143383 held before E-179 (risk T, normal C; plus reference G, ALTs A, C, T): the stored normal letter C is the complement of the plus-strand
    reference G, so the row may be written on the other strand and AA may be its risk allele spelled the other way. The reason does not say that the FILE is. (COMT rs1799976, the first
    example, was retired on 2026-11-30; GDF5's real letters were written on the plus strand on 2026-11-29: `tests/unit/test_e179_row_orientation.py`.)"""
    r = _frame_row(rsid, "AA", "wgs", {**DB[rsid], "risk_allele": "T", "normal_allele": "C"})
    why = r["strand_estimate"]["reason"]
    assert r["unresolved"] is False and r["risk_copies"] is None and r["risk_copies_estimated"] is True       # estimated since E-182: the frequencies put the row on the other strand, so AA is two copies
    assert r["expected_risk_copies"] == 2.0 and r["strand_estimate"]["p_plus"] == 0.0
    assert why.startswith("this row may be written on the other strand") and "the file is written on the other strand" not in why
    assert "complement of the plus-strand reference G" in why and "plus-strand genotype AA" in why and why.endswith("(dbSNP: G>A/C/T)") and "scored" not in why      # the cause only (the row is estimated)


def test_on_a_chip_the_sentence_stays_where_a_third_allele_is_not_possible_and_both_explanations_are_said_where_it_is():
    ok, why = strand("rs76151636", "T", "G", "CC", row_is_plus=True)                  # ATP7B: C is not a letter dbSNP lists at the site (G>A/T), so the file is the only explanation
    assert not ok and why.startswith("the file is written on the other strand at this site") and "G (reference) and T (risk)" in why
    ok, why = strand("rs1801133", "A", "G", "CT", row_is_plus=True)                   # MTHFR: a heterozygote of two complement letters would need two rare third alleles
    assert not ok and why.startswith("the file is written on the other strand at this site")
    ok, why = strand("rs2549513", "C", "T", "AA", row_is_plus=True)                   # a homozygote of one registered letter at a multiallelic site can be either
    assert not ok and why.startswith("the genotype AA at rs2549513") and "(dbSNP: C>A/G/T)" in why and "T (the row's other letter) and C (reference, risk)" in why


def test_a_site_dbsnp_does_not_place_on_a_plus_strand_file_says_the_row_is_probably_the_one_on_the_other_strand():
    ok, why = strand("rs0000000001", "A", "G", "CT", file_is_plus=True)
    assert not ok and "this file is on the plus strand" in why and "the row's letters are probably written on the other strand" in why and "dbSNP does not place this site" in why
    assert "the file is written on the other strand" not in why
    ok, why = strand("rs0000000001", "A", "G", "CT")                                  # a chip: still not decided
    assert not ok and "not decided here" in why


def test_across_the_curated_table_a_plus_strand_file_is_never_said_to_be_on_the_other_strand_and_a_pass_needs_both_letters_to_be_plus_strand_ones():
    from core.tier1 import _site_alleles
    from core.tier1 import curated_normal_as_plus_reference as plus_normal
    n_refused = n_passed = 0
    for rsid, e in DB.items():
        risk, stored = str(e["risk_allele"]).upper(), str(e.get("normal_allele") or "").upper()
        norm, _note, from_db = plus_normal(rsid, stored, risk)
        if not from_db or risk not in COMP or norm not in COMP:
            continue
        ref, alts = _site_alleles(rsid)
        pair = {risk, norm}
        for gt in {COMP[a] + COMP[b] for a in pair for b in pair}:
            if set(gt) & pair or not {COMP[c] for c in gt} <= pair:
                continue                                                          # not a genotype of complement letters
            ok, why = strand(rsid, risk, norm, gt, row_is_plus=True, file_is_plus=True, stored_normal=stored)
            if ok:
                n_passed += 1
                assert risk in {ref, *alts} and (not stored or stored in {ref, *alts}) and not (stored != ref and stored == COMP[ref]), (rsid, gt)
            else:
                n_refused += 1
                assert why.startswith("this row may be written on the other strand") and "the file is written on the other strand" not in why, (rsid, gt)
    assert n_passed >= 20 and n_refused >= 20, (n_passed, n_refused)
