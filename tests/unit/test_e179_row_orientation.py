# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-179: a curated row whose own letters cannot say which strand they are written on is scored only where both readings agree, and the rows that could be checked were corrected (2026-11-29).

THE DEFECT. At six curated rows the stored normal letter is the complement of dbSNP's plus-strand reference and the stored risk letter AND its complement are both registered ALTs of the multiallelic site (COMT rs1799976,
GDF5 rs143383, BRCA2 rs28897743, CYP21A2 rs6467, ovarian rs10491378, ATP7B rs76151636). Tier 1 cannot tell whether the risk letter is the plus-strand letter or the other strand's spelling of its complement, and since batch 10
it counted a plus-strand genotype as if the first were true: the heterozygote of the reference and the complement of the risk letter read "no risk allele" with nothing said, and the genotype of the risk letter itself read as
carrying it. In the public genomes that was GDF5 AG (HG006, NA12878) and COMT AG (HG006) read clear, and CYP21A2 AA / AC read as a homozygote / carrier of the common harmless allele.

WHAT WAS DONE. Three rows were checked against a primary source and their letters written on the plus strand: ATP7B (the risk letter T was already right, ClinVar's Pathogenic G>T = H1069Q; the normal letter C became G),
GDF5 (the literature's transcript-strand T/C are the plus-strand A/G of a minus-strand gene: T to A, C to G) and CYP21A2 (ClinVar's Pathogenic/Likely pathogenic allele at the site is G, the intron 2 splice variant, and the table's A
is the common harmless one: A to G, G to C). The three that cannot be checked (COMT, BRCA2, ovarian) stayed as they were and `curated_genotype_strand` refuses a genotype the two readings count differently, with both counts in the reason.
On 2026-11-30 the author retired those three rows (COMT rs1799976 is dbSNP's rs380400, an AGTR1 variant; the BRCA2 row named "6174delT" held c.7007G>A/C/T, and 6174delT, rs80359550, keeps its own
row; the ovarian row named no source), so no row of the table is in the class today. The rule is pinned on SYNTHETIC rows that carry the letters GDF5 and CYP21A2 held before their correction.

WHAT THIS PINS. The text of the three corrected rows is byte-identical to batch 11 apart from the sentence letters the author approved on 2026-11-30 (the project's: significance and recommendation are not changed here); the corrected letters and notes; the set of rows nobody has verified; every genotype of
the six rows through `tier1_lookup` on a chip and on a whole-genome frame; and, across the whole table, that no genotype at an unverified row scores unless both readings give the same count. SYNTHETIC frames and the committed curated
table only; no genome is read.
"""
from __future__ import annotations

import hashlib
import itertools
import json

import pandas as pd
import pytest

from core.tier1 import (
    _site_alleles,
    curated_row_orientation_unverified,
    load_snp_database,
    tier1_lookup,
)

DB = load_snp_database()
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
SIX = ("rs143383", "rs6467", "rs76151636")                   # the three rows the author retired on 2026-11-30 are not in the table
RETIRED = ("rs1799976", "rs28897743", "rs10491378")
ALL_GENOTYPES = ["".join(p) for p in itertools.combinations_with_replacement("ACGT", 2)]

#: the fields whose words are the project's, hashed as batch 11 (`cbbbbea6`) held them: a letter correction touches none of them
#: `summary` left the hash on 2026-11-30, when the author had the GDF5 and CYP21A2 sentences quote the table's letter (ledger E-186; pinned in `test_the_sentence_names_the_tables_letter`)
TEXT_FIELDS = ("gene", "name", "category", "significance", "recommendation", "chip_coverage_note")
TEXT_SHA16 = {
    "rs143383": "86047a33b753c01f", "rs6467": "926b4085cfd3802a", "rs76151636": "9f8c990364ac0a6e",
}

#: rsID -> (risk letter, normal letter, dbSNP plus-strand reference, registered ALTs) after the correction
CORRECTED = {
    "rs76151636": ("T", "G", "G", ["A", "T"]),             # ATP7B H1069Q: ClinVar Pathogenic G>T; the risk letter was right, the normal letter was the coding-strand C
    "rs143383": ("A", "G", "G", ["A", "C", "T"]),          # GDF5 +104T/C on the transcript strand = A/G on the plus strand
    "rs6467": ("G", "C", "C", ["A", "G", "T"]),            # CYP21A2 c.293-13C>G: the Pathogenic/Likely pathogenic allele is G
}
#: SYNTHETIC rows in the class, on real sites: GDF5's letters before E-179 (plus reference G, ALTs A, C, T; risk T, normal C, the complement of G: the shape COMT and BRCA2 had) and CYP21A2's
#: (plus reference C, ALTs A, G, T; risk A, normal G: the shape the ovarian row had). The rule reads only the row's letters and dbSNP's site, so these stand for any later row in the class.
UNVERIFIED = {"rs143383": ("T", "C"), "rs6467": ("A", "G")}
SYN = {rs: {**DB[rs], "risk_allele": r, "normal_allele": n} for rs, (r, n) in UNVERIFIED.items()}


def _row(rsid: str, gt: str, source: str, entry: dict | None = None) -> dict:
    frame = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": [gt], "source": [source]}, index=pd.Index([rsid], name="rsid"))
    [r], _apoe = tier1_lookup(frame, {rsid: entry or DB[rsid]})
    return r


def _syn(rsid: str, gt: str, source: str) -> dict:
    return _row(rsid, gt, source, SYN[rsid])


def _scored(r: dict):
    return None if r["unresolved"] else r["risk_copies"]


# ── the words of the six rows are the project's: unchanged ───────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rsid", SIX)
def test_the_words_of_the_six_rows_are_byte_identical_to_batch_11(rsid):
    blob = json.dumps({k: DB[rsid].get(k) for k in TEXT_FIELDS}, sort_keys=True, ensure_ascii=False)
    assert hashlib.sha256(blob.encode()).hexdigest()[:16] == TEXT_SHA16[rsid], rsid


def test_the_sentence_names_the_tables_letter():
    assert "The susceptibility allele is the plus-strand A (coding-strand T, the +104T of the literature's +104T/C)." in DB["rs143383"]["summary"]
    assert "This row counts the G allele (c.293-13C>G, the intron 2 splice variant;" in DB["rs6467"]["summary"]
    assert DB["rs76151636"]["summary"] == DB["rs76151636"]["summary"].strip()      # ATP7B: no letter in its sentence, nothing changed


# ── the three corrected rows ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rsid", sorted(CORRECTED))
def test_a_corrected_row_holds_plus_strand_letters_dbsnp_registers(rsid):
    risk, normal, ref, alts = CORRECTED[rsid]
    assert (DB[rsid]["risk_allele"], DB[rsid]["normal_allele"]) == (risk, normal)
    site_ref, site_alts = _site_alleles(rsid)
    assert (site_ref, sorted(site_alts)) == (ref, alts)
    assert normal == site_ref and risk in site_alts                      # the normal letter is the reference (the documented contract), the risk letter a registered ALT
    assert not curated_row_orientation_unverified(rsid, risk, normal)


@pytest.mark.parametrize("rsid", sorted(CORRECTED))
def test_a_corrected_row_says_what_was_checked(rsid):
    note = DB[rsid]["provenance_note"]
    assert note.startswith("E-179 (2026-11-29): ")
    assert {"rs76151636": "ClinVar's Pathogenic record", "rs143383": "PMID 18299287", "rs6467": "ClinVar's Pathogenic/Likely pathogenic record"}[rsid] in note


def test_the_gdf5_note_gives_the_printed_figures_it_rests_on():
    note = DB["rs143383"]["provenance_note"]
    for printed in ("PMID 18299287", "odds ratio 1.21", "PMID 25467786", "odds ratio 0.85", "PMID 30374069", "frequency 0.64", "EUR 0.628", "NM_000557.5:c.-275C>T"):
        assert printed in note, printed


@pytest.mark.parametrize("source", ["chip", "wgs"])
@pytest.mark.parametrize("gt,copies", [("GG", 0), ("GT", 1), ("TT", 2), ("AG", 0)])
def test_atp7b_still_finds_every_h1069q_carrier_and_a_plus_strand_alternate_is_no_copy(gt, copies, source):
    """The reason the normal letter was corrected instead of the row being exempted: with the stored C the rule below would refuse GT and TT, the carriers."""
    r = _row("rs76151636", gt, source)
    assert r["unresolved"] is False and r["risk_copies"] == copies and r["risk_allele"] == "T", (gt, r["unresolved_reason"])


def test_the_atp7b_row_as_it_was_stored_would_have_refused_the_carriers():
    assert curated_row_orientation_unverified("rs76151636", "T", "C") and not curated_row_orientation_unverified("rs76151636", "T", "G")


def test_atp7b_aa_is_no_copy_on_a_whole_genome_file_and_is_estimated_on_a_chip():
    assert _scored(_row("rs76151636", "AA", "wgs")) == 0                  # a VCF is plus strand: A/A is the synonymous alternate twice
    r = _row("rs76151636", "AA", "chip")                                  # a chip may be on the other strand, where A/A is T/T: an expected count since E-182, flagged
    assert r["unresolved"] is False and r["risk_copies"] is None and r["risk_copies_estimated"] is True
    assert "the file may be written on the other strand" in r["strand_estimate"]["reason"]


@pytest.mark.parametrize("source", ["chip", "wgs"])
@pytest.mark.parametrize("gt,copies", [("GG", 0), ("AG", 1), ("GA", 1), ("AA", 2)])
def test_gdf5_counts_the_plus_strand_a_allele_the_literature_calls_t(gt, copies, source):
    """The public genomes: AG (HG006, NA12878) read clear and AA (NA12877) was refused; now one and two copies of the osteoarthritis susceptibility allele."""
    r = _row("rs143383", gt, source)
    assert r["unresolved"] is False and r["risk_copies"] == copies and r["risk_allele"] == "A", (gt, r["unresolved_reason"])


@pytest.mark.parametrize("source", ["chip", "wgs"])
@pytest.mark.parametrize("gt,copies", [("CC", 0), ("AC", 0), ("AA", 0), ("AG", 1), ("CG", 1), ("GG", 2)])
def test_cyp21a2_counts_the_splice_allele_and_not_the_common_one(gt, copies, source):
    """HG006 AA read as two copies of the 'risk' allele and NA12877 and NA12878 AC as one: the allele A has frequency 0.60. The pathogenic allele is G (frequency 0.002)."""
    r = _row("rs6467", gt, source)
    assert r["unresolved"] is False and r["risk_copies"] == copies and r["risk_allele"] == "G", (gt, r["unresolved_reason"])


@pytest.mark.parametrize("rsid", RETIRED)
def test_the_three_rows_the_owner_retired_are_gone(rsid):
    assert rsid not in DB


# ── the rule for a row nobody has verified (synthetic rows) ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_no_curated_row_is_unverified_today_and_a_new_one_is_noticed():
    got = {rsid: (e["risk_allele"], e["normal_allele"]) for rsid, e in DB.items()
           if curated_row_orientation_unverified(rsid, e["risk_allele"], e.get("normal_allele") or "")}
    assert got == {}, "a row entered the class: check its letters against a primary source before changing this set"
    assert all(curated_row_orientation_unverified(rs, *UNVERIFIED[rs]) for rs in UNVERIFIED)


def test_the_rule_needs_all_three_facts():
    assert curated_row_orientation_unverified("rs143383", "T", "C")
    assert not curated_row_orientation_unverified("rs143383", "T", "G")         # the normal letter is the reference: the pair is the plus strand's
    assert not curated_row_orientation_unverified("rs143383", "G", "C")         # the risk letter is the reference
    assert not curated_row_orientation_unverified("rs1042602", "A", "G")        # TYR: the risk letter's complement T is not a registered ALT (C>A), so the row can only be plus
    assert not curated_row_orientation_unverified("rs1800795", "C", "G")        # IL6: the risk letter is the reference (E-182: a palindromic pair is not this class; TP53 held the same letters until it was corrected)
    assert not curated_row_orientation_unverified("rs0000000001", "T", "C")     # a site dbSNP does not place
    assert not curated_row_orientation_unverified("rs143383", "T", "")          # no stored normal letter


#: the synthetic GDF5-shaped row (plus reference G, risk T, its complement A a registered ALT) and CYP21A2-shaped row (plus reference C, risk A, complement T): None = estimated
EXPECTED = {
    "rs143383": {"GG": 0, "CG": 0, "AT": 1, "AG": None, "GT": None, "TT": None, "CT": None, "AA": None, "AC": None, "CC": None},
    "rs6467": {"CC": 0, "CG": 0, "AT": 1, "AC": None, "AA": None, "CT": None, "AG": None, "TT": None, "GG": None, "GT": None},
}


@pytest.mark.parametrize("source", ["chip", "wgs"])
@pytest.mark.parametrize("rsid", sorted(EXPECTED))
def test_an_unverified_row_scores_what_both_readings_agree_on_and_estimates_the_rest(rsid, source):
    """None in the table: the two readings disagree, so the row carries an expected count (E-182), flagged; the value is pinned against a hand computation in `tests/unit/test_e182_unsettled_rows.py`."""
    for gt, want in EXPECTED[rsid].items():
        r = _syn(rsid, gt, source)
        if want is None:
            assert r["unresolved"] is False and r["risk_copies"] is None and r["risk_copies_estimated"] is True, (rsid, source, gt)
            assert r["strand_estimate"]["flag"] == "estimated: strand not confirmed"
        else:
            assert _scored(r) == want and "strand_estimate" not in r, (rsid, source, gt)


@pytest.mark.parametrize("rsid,gt,written,other", [("rs143383", "AG", "0 copies", "1 copy"), ("rs143383", "GT", "1 copy", "0 copies"), ("rs143383", "TT", "2 copies", "0 copies"),
                                                   ("rs6467", "AC", "1 copy", "0 copies")])
def test_the_refusal_says_both_counts_and_leads_with_the_finding(rsid, gt, written, other):
    r = _syn(rsid, gt, "wgs")
    why = r["strand_estimate"]["reason"]                                  # since E-182 the reason rides beside an expected count instead of a refusal
    assert r["unresolved"] is False and r["risk_copies"] is None and r["risk_copies_estimated"] is True
    assert why.startswith(f"the strand of this row is not established for the plus-strand genotype {gt} at {rsid}: ")      # the cause only: the row is estimated, not refused
    assert f"counted as written it has {written} of the risk letter" in why and "counted as the other strand's spelling of " in why and f"it has {other}," in why
    assert gt in why[:160] and rsid in why[:160] and "scored" not in why                    # the first 160 characters carry the finding
    assert "the row's normal letter C is the complement of the plus-strand reference G" in why or rsid == "rs6467"
    assert why.endswith("tells which")


def test_a_chip_is_not_called_a_plus_strand_file():
    why = _syn("rs143383", "AG", "chip")["strand_estimate"]["reason"]
    assert why.startswith("the strand of this row is not established for the genotype AG at rs143383") and "plus-strand genotype" not in why


@pytest.mark.parametrize("rsid", sorted(UNVERIFIED))
def test_the_estimated_row_is_returned_not_dropped_and_keeps_its_own_flags(rsid):
    """The project's rule: a curated row a check questions still surfaces, flagged. Since E-182 it is a returned row with an expected count and its reason."""
    r = _syn(rsid, "AG" if rsid != "rs6467" else "AC", "wgs")
    assert r["rsid"] == rsid and r["risk_copies_estimated"] is True and r["strand_estimate"]["reason"] and r["summary"] == DB[rsid]["summary"]


def test_across_the_table_no_genotype_scores_at_an_unverified_row_unless_both_readings_agree():
    """The property, for any row the rule selects (the table holds none today, so the two synthetic rows stand in): a scored genotype has the same count read either way."""
    n_rows = n_scored = n_refused = 0
    for rsid, e in {**DB, **SYN}.items():
        risk, stored = str(e["risk_allele"]).upper(), str(e.get("normal_allele") or "").upper()
        if not curated_row_orientation_unverified(rsid, risk, stored):
            continue
        n_rows += 1
        for gt in ALL_GENOTYPES:
            for source in ("chip", "wgs"):
                r = _row(rsid, gt, source, e)
                if r.get("risk_copies_estimated"):                        # E-182: the readings disagree, so an expected count rides with the flag instead of a count
                    assert r["risk_copies"] is None and r["strand_estimate"]["flag"] == "estimated: strand not confirmed", (rsid, source, gt)
                    n_refused += 1
                    continue
                got = _scored(r)
                n_scored += 1
                assert gt.count(risk) == gt.count(COMP[risk]) == got, (rsid, source, gt)
    assert (n_rows, n_scored, n_refused) == (2, 12, 28), (n_rows, n_scored, n_refused)        # two rows x ten genotypes x two sources: three exact genotypes per row and source, the rest estimated


def test_a_row_that_is_not_in_the_class_is_counted_exactly_as_before():
    """The class is narrow: a common-trait row whose risk letter is the reference, and a single-ALT site, are untouched."""
    for rsid, gt, copies in (("rs1800795", "CC", 2), ("rs1800795", "CG", 1), ("rs1042602", "AA", 2), ("rs1042602", "AC", 1), ("rs1801133", "AG", 1)):
        r = _row(rsid, gt, "wgs")
        assert r["unresolved"] is False and r["risk_copies"] == copies, (rsid, gt, r["unresolved_reason"])
