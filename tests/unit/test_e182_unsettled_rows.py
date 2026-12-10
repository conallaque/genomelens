# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-182: where tier 1 cannot confirm a strand, or a row's letters, it returns a labeled value instead of a refusal (the author: "the whole point of the calculations was to show it"); a new palindromic row is noticed (2026-11-29).

THE PROJECT'S RULING. "show the estimated value and put calculated value instead of refused. im a health economist we calculate this". Every strand refusal of tier 1 (a chip that may be on the other strand at a site, E-430;
a row whose own letters may be written on the other strand, E-179 and E-182) now carries E[copies] = P(plus) x copies_if_plus + (1 - P(plus)) x copies_if_other, with P(plus) from equal prior odds and the site's population
allele frequencies under Hardy-Weinberg (`data/curated_site_frequencies.tsv`: 1000 Genomes phase 3, all 2,504 people, or gnomAD where 1000 Genomes lists none), both readings' counts, the basis and source in plain words, and
the flag "estimated: strand not confirmed". `risk_copies` is None there (no exact count; 0 would read as a non-carrier) and `unresolved` False; the reason the strand is in doubt rides inside the estimate.

THE ROWS. NR3C2 rs2070951 and the psoriasis site rs1265181 (curated as CCHCR1) name no allele and are G/C pairs, which read the same on either strand: the frequencies cannot weigh the readings, so P(plus) = 0.5, said so.
COMT rs1799976, BRCA2 rs28897743 and ovarian rs10491378 (E-179) were weighed the same way (P(plus) about 0) until the author retired them on 2026-11-30; the rule for such a row is pinned on
synthetic rows in `tests/unit/test_e179_row_orientation.py`. GC rs7041, whose stored pair A/T is not the site's pair A/C, carries a count calculated over the two alleles it may mean (0.5 each), labeled "Calculated from published data". The seven rows whose letters could be checked were corrected instead (`tests/unit/test_e182_corrected_rows.py`).

WHAT THIS PINS. The words of the three E-182 rows are byte-identical to batch 12; each keeps its stored letters and carries a note; every estimate equals a hand computation from the committed snapshot (written out below,
independently of the code); a genotype both readings agree on keeps its exact count; the flag, basis, source and label are present on every valued row of the whole table; GC carries a count calculated over the site's two alleles; an entry lapses when a stored
letter changes; and each of the 22 rows of the palindromic class is at a plus-strand gene, unsettled, or was corrected, so a new one fails here until someone checks it. SYNTHETIC frames and committed tables only.

P1.1c (2026-11-30, the project's decisions on the held rows): NR3C2 rs2070951 is written on the plus strand from its source paper (van Leeuwen 2010, PMID 20855654: risk C, normal G) and GC rs7041 counts A
(Asp416) against the site's C, and the psoriasis site rs1265181 is renamed PSORS1C3 and counts the replication's plus-strand C (PMID 27073425), flagged as uncertain on the row and cited in small text; all
three left the unsettled table and are counted exactly. The rows' words changed with those decisions, so their hashes were taken again on that date. No real row is unsettled now, so the estimate's machinery is
pinned on rs1265181 as it stood before (risk G, normal C), patched in by the `former_row` fixture.
"""
from __future__ import annotations

import csv
import hashlib
import itertools
import json
from pathlib import Path

import pandas as pd
import pytest

from core.tier1 import (
    _STRAND_UNSETTLED,
    _site_alleles,
    curated_row_strand_unsettled,
    load_snp_database,
    tier1_lookup,
)

ROOT = Path(__file__).resolve().parents[2]
DB = load_snp_database()
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
ALL_GENOTYPES = ["".join(p) for p in itertools.combinations_with_replacement("ACGT", 2)]
FLAG = "estimated: strand not confirmed"

#: the fields whose words are the project's, hashed as batch 12 (`d41d0b32`) held them
TEXT_FIELDS = ("gene", "name", "category", "significance", "summary", "recommendation", "chip_coverage_note")
TEXT_SHA16 = {"rs7041": "0d96b7b4a5f1587b", "rs1265181": "751543b34dab734e", "rs2070951": "9506907a6c0c4d0a"}      # GC, PSORS1C3, NR3C2: taken again 2026-11-30 (P1.1c, the project's decisions)

#: rsID -> (stored risk letter, stored normal letter, the plus-strand letters the risk letter may stand for; () = the letters themselves are in doubt, refused): stored as before
UNSETTLED: dict[str, tuple[str, str, tuple[str, ...]]] = {}
#: rs1265181 as it stood before the project's choice: the synthetic unsettled row the estimate's tests run on
FORMER = {"rs1265181": ("G", "C", ("G", "C"))}
#: the class's rows the author settled on 2026-11-30 (P1.1c), each now with the letters he chose: NR3C2 from its source paper, GC counting A (Asp416)
OWNER_SETTLED = {"rs2070951": ("NR3C2", "C", "G"), "rs7041": ("GC", "A", "C"), "rs1265181": ("PSORS1C3", "C", "G")}
#: the rows whose own strand nobody has verified, weighed on the row's orientation: E-182's two G/C rows (E-179's three were retired on 2026-11-30)
ROW_ESTIMATED = tuple(FORMER)
#: the seven rows of the class that were corrected and left it (TP53, CYP1B1, SLC45A2, DRD2, NR3C1, PTGS2, TAS2R38)
CORRECTED_RSIDS = {"rs1042522", "rs1056836", "rs16891982", "rs1801028", "rs41423247", "rs20417", "rs713598"}
#: a row that ENTERED the class after a check against a primary source (P1.1, 2026-11-30, ledger E-188): SRD5A2 rs523349 held the transcript's C (Val89) against its sentence's Leu89;
#: complemented to risk G (the plus-strand reference, Leu89), normal C, it now reads the same on both strands, and the strand is settled by MANE NM_000348.4:c.265C>G p.Leu89Val
SETTLED_ENTRANTS = {"rs523349": "SRD5A2"}
#: rows of the class retired in RC4a (2026-12-01): PHACTR1 rs7560163 (its gene label was wrong and no source tied the rsID to its trait)
RETIRED_RC4A = {"rs7560163"}
#: the 12 rows of the class at a gene on the PLUS strand (11 since RC4a) (Ensembl REST lookup/symbol, 2026-11-29: strand +1 for each gene), where a coding-strand spelling is the plus-strand one
PLUS_STRAND_ROWS = {
    "rs1800544": "ADRA2A", "rs1042714": "ADRB2", "rs17609940": "ANKS1A", "rs10440833": "CDKAL1", "rs2070673": "CYP2E1", "rs1800795": "IL6",
    "rs328": "LPL", "rs6815464": "MAEA", "rs1801282": "PPARG", "rs1801198": "TCN2", "rs2010963": "VEGFA",
}


def _snapshot() -> dict[str, dict[str, float]]:
    with open(ROOT / "data" / "curated_site_frequencies.tsv", encoding="utf-8") as f:
        rows = csv.DictReader([line for line in f if not line.startswith("#")], delimiter="\t")
        return {r["rsid"]: {a: float(r[f"ALL_{a}"]) for a in "ACGT"} for r in rows if r["complete"] == "1"}


FREQ = _snapshot()


def hand_estimate(rsid: str, kind: str, risk: str, stored: str, gt: str) -> tuple[float, float]:
    """The ruling's formula, written out here and not taken from the code: (expected copies, P(plus)), both to three places. A letter the snapshot does not list counts as one chromosome in 5,008."""
    f = {a: max(FREQ[rsid][a], 1 / 5008) for a in "ACGT"}
    if kind == "file":                                                     # the observed genotype as written, against its other-strand spelling, under Hardy-Weinberg
        def hwe(g):
            return f[g[0]] * f[g[1]] * (2 if g[0] != g[1] else 1)
        l_plus, l_other = hwe(gt), hwe(COMP[gt[0]] + COMP[gt[1]])
    else:                                                                  # the share of genotypes made only of the two alleles the row names, under each reading
        pair_plus, pair_other = {risk, stored}, {COMP[risk], COMP[stored]}
        l_plus, l_other = sum(f[a] for a in pair_plus) ** 2, sum(f[a] for a in pair_other) ** 2
        if pair_plus == pair_other:
            l_plus = l_other = 1.0
    p = 0.5 if l_plus == l_other else round(l_plus / (l_plus + l_other), 3)
    return round(p * gt.count(risk) + (1 - p) * gt.count(COMP[risk]), 3), p


@pytest.fixture
def former_row(monkeypatch):
    """rs1265181 with its letters before 2026-11-30 (risk G, normal C) and its unsettled entry, patched into the table and tier 1 for one test."""
    import core.tier1 as T
    risk, normal, readings = FORMER["rs1265181"]
    monkeypatch.setitem(DB, "rs1265181", {**DB["rs1265181"], "risk_allele": risk, "normal_allele": normal})
    monkeypatch.setitem(T._STRAND_UNSETTLED, "rs1265181", (risk, normal, readings, ""))
    return "rs1265181"


def _row(rsid: str, gt: str, source: str) -> dict:
    frame = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": [gt], "source": [source]}, index=pd.Index([rsid], name="rsid"))
    [r], _apoe = tier1_lookup(frame, {rsid: DB[rsid]})
    return r


# ── the three E-182 rows: words, letters, notes ────────────────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rsid", sorted(TEXT_SHA16))
def test_the_words_of_the_three_rows_are_the_ones_pinned(rsid):
    blob = json.dumps({k: DB[rsid].get(k) for k in TEXT_FIELDS}, sort_keys=True, ensure_ascii=False)
    assert hashlib.sha256(blob.encode()).hexdigest()[:16] == TEXT_SHA16[rsid], rsid


def test_the_unsettled_table_matches_the_curated_rows_and_dbsnp(former_row):
    rsid = former_row
    risk, normal, readings = FORMER[rsid]
    assert _STRAND_UNSETTLED[rsid][:3] == (risk, normal, readings)
    ref, alts = _site_alleles(rsid)
    assert risk == ref and normal == COMP[ref] and normal in alts          # the stored pair is a palindromic pair, the risk letter the plus-strand reference
    if readings:
        assert readings == (ref, COMP[ref])
    assert curated_row_strand_unsettled(rsid, risk, normal) == (readings, _STRAND_UNSETTLED[rsid][3])


# ── the estimate: the hand computation, the exact counts kept, the flag ───────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("source", ["chip", "wgs"])
@pytest.mark.parametrize("rsid", ROW_ESTIMATED)
def test_a_row_of_unverified_strand_carries_the_hand_computed_expected_count_where_the_readings_disagree(rsid, source, former_row):
    risk, stored = DB[rsid]["risk_allele"], DB[rsid]["normal_allele"]
    n_exact = n_estimated = 0
    for gt in ALL_GENOTYPES:
        r = _row(rsid, gt, source)
        if not r.get("risk_copies_estimated"):                             # an exact count only where both readings agree
            assert gt.count(risk) == gt.count(COMP[risk]) and r["unresolved"] is False and r["risk_copies"] == gt.count(risk) and "strand_estimate" not in r, (rsid, gt)
            n_exact += 1
            continue
        e = r["strand_estimate"]
        want, p = hand_estimate(rsid, "row", risk, stored, gt)
        assert r["unresolved"] is False and r["unresolved_reason"] == "" and r["risk_copies"] is None and r["risk_copies_estimated"] is True, (rsid, gt)
        assert (e["expected_copies"], e["p_plus"]) == (want, p) and r["expected_risk_copies"] == want, (rsid, gt, e, want, p)
        assert (e["copies_if_plus"], e["copies_if_other"]) == (gt.count(risk), gt.count(COMP[risk])) and e["flag"] == FLAG
        assert e["reason"] and gt in e["reason"] and rsid in e["reason"], e["reason"]       # the check's own sentence (on a chip it may name the file's strand; the weighting is still the row's)
        n_estimated += 1
    assert n_exact >= 3 and n_estimated >= 6, (n_exact, n_estimated)       # every genotype the readings disagree on is estimated; a few they agree on are too, where the file's strand is also in doubt (COMT CC)


@pytest.mark.parametrize("rsid,gt,p_plus,basis", [
    ("rs1265181", "GG", 0.5, "reads the same on both strands"),      # a G/C row: no evidence the frequencies can give, said so
])
def test_what_the_frequencies_say_about_each_row_and_that_the_basis_says_it(rsid, gt, p_plus, basis, former_row):
    e = _row(rsid, gt, "wgs")["strand_estimate"]
    assert e["p_plus"] == p_plus and basis in e["basis"] and e["source"].startswith(("1000 Genomes phase 3", "gnomAD")), e


def test_a_row_on_the_other_strands_reading_lands_there():
    """The shape COMT rs1799976 had before it was retired, on a synthetic row at GDF5's site (plus G/A; risk T, normal C): read as written, T is a letter almost nobody carries; read as the other
    strand's spelling, A, the common allele. So AA is about two copies."""
    entry = {**DB["rs143383"], "risk_allele": "T", "normal_allele": "C"}
    frame = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": ["AA"], "source": ["wgs"]}, index=pd.Index(["rs143383"], name="rsid"))
    [r], _apoe = tier1_lookup(frame, {"rs143383": entry})
    assert r["expected_risk_copies"] == 2.0 and r["strand_estimate"]["copies_if_plus"] == 0 and r["strand_estimate"]["copies_if_other"] == 2


@pytest.mark.parametrize("rsid,gt", [("rs1801133", "CT"), ("rs1801133", "TT"), ("rs1801133", "CC"), ("rs76151636", "CA"), ("rs76151636", "AA")])
def test_a_chip_whose_strand_is_in_doubt_at_a_site_is_weighed_by_hardy_weinberg_on_the_observed_genotype(rsid, gt):
    """E-430's refusals: MTHFR C677T typed C/T (the synthetic chip) or T/T on the other strand, ATP7B C/A. The observed genotype's probability as written against its other-strand spelling's."""
    r = _row(rsid, gt, "chip")
    e = r["strand_estimate"]
    want, p = hand_estimate(rsid, "file", DB[rsid]["risk_allele"], DB[rsid]["normal_allele"], gt)
    assert r["risk_copies"] is None and r["risk_copies_estimated"] is True and (e["expected_copies"], e["p_plus"]) == (want, p), (gt, e, want, p)
    assert "Hardy-Weinberg" in e["basis"] and e["flag"] == FLAG


def test_every_estimated_row_of_the_whole_table_carries_its_flag_basis_source_and_reason_and_no_exact_count():
    """The flag is never missing: every curated row x every plus-strand genotype of its site, as a chip and as a whole-genome file."""
    reg = pd.read_csv(ROOT / "data" / "rsid_grch38_coordinates.tsv", sep="\t", dtype=str).fillna("")
    reg = reg[reg.rsid.isin(list(DB))].drop_duplicates("rsid").set_index("rsid")
    univ = {}
    for rsid, r in reg.iterrows():
        letters = sorted({x for x in [r["ref"], *r["alt"].split(",")] if len(x) == 1 and x in "ACGT"})
        if len(letters) >= 2:
            univ[rsid] = ["".join(p) for p in itertools.combinations_with_replacement(letters, 2)]
    n_estimated = 0
    for source in ("chip", "wgs"):
        for k in range(max(len(v) for v in univ.values())):
            rs = [x for x, g in univ.items() if len(g) > k]
            frame = pd.DataFrame({"chrom": ["1"] * len(rs), "pos": list(range(1, len(rs) + 1)), "genotype": [univ[x][k] for x in rs], "source": [source] * len(rs)}, index=pd.Index(rs, name="rsid"))
            rows, _apoe = tier1_lookup(frame, {x: DB[x] for x in rs})
            for row in rows:
                if row.get("risk_copies_estimated"):
                    n_estimated += 1
                    e = row["strand_estimate"]
                    assert row["risk_copies"] is None and row["unresolved"] is False and e["flag"].startswith(("estimated: ", "calculated: ")) and e["basis"] and e["source"] and e["reason"], row["rsid"]
                    assert e["provenance"] in ("Estimated", "Calculated from published data"), row["rsid"]
                    assert "scored" not in e["reason"] and not e["reason"].endswith(("is", "the", ",", ";")), e["reason"]      # the cause only, never "not scored" beside an estimate
                    assert 0.0 <= e["p_plus"] <= 1.0 and row["expected_risk_copies"] == e["expected_copies"]
                    assert min(e["copies_if_plus"], e["copies_if_other"]) <= e["expected_copies"] <= max(e["copies_if_plus"], e["copies_if_other"])
                else:
                    assert "strand_estimate" not in row and "expected_risk_copies" not in row
    assert n_estimated > 100, n_estimated


@pytest.mark.parametrize("rsid", sorted(CORRECTED_RSIDS))
def test_a_verified_row_keeps_its_exact_count_and_carries_no_estimate(rsid):
    risk, normal = DB[rsid]["risk_allele"], DB[rsid]["normal_allele"]
    for gt in (normal + normal, risk + normal, risk + risk):
        for source in ("chip", "wgs"):
            r = _row(rsid, gt, source)
            assert r["risk_copies"] == gt.count(risk) and "strand_estimate" not in r and not r.get("risk_copies_estimated")


# ── the rows the author settled (P1.1c): counted exactly with the letters he chose ───────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("source", ["chip", "wgs"])
@pytest.mark.parametrize("rsid", sorted(OWNER_SETTLED))
def test_a_row_the_owner_settled_holds_his_letters_cites_its_basis_and_is_counted_exactly(rsid, source):
    gene, risk, normal = OWNER_SETTLED[rsid]
    e = DB[rsid]
    assert (e["gene"], e["risk_allele"], e["normal_allele"]) == (gene, risk, normal)
    assert e["provenance_note"].startswith("P1.1c (2026-11-30, owner:")
    if rsid == "rs2070951":
        assert "PMID 20855654" in e["provenance_note"] and "C allele (coding-strand G = MR -2G)" in e["summary"]
    elif rsid == "rs1265181":
        assert e["allele_flag"].startswith("uncertain:") and "PMID 27073425" in e["allele_citation"] and "PMID 19169255" in e["allele_citation"]
        assert "does not print the allele in its abstract" in e["allele_citation"]
    else:
        assert "Asp416" in e["summary"] and "NM_000583.4:c.1296T>G" in e["provenance_note"]
    assert curated_row_strand_unsettled(rsid, risk, normal) is None
    for gt in (normal + normal, risk + normal, risk + risk):
        r = _row(rsid, gt, source)
        if source == "wgs":                                                # a whole-genome file is on the plus strand: an exact count
            assert r["risk_copies"] == gt.count(risk) and not r.get("risk_copies_estimated"), (rsid, gt, r.get("strand_estimate"))
        else:                                                              # a chip may still be weighed for its own strand (E-430), never for the row's
            assert r["risk_copies"] == gt.count(risk) or (r.get("strand_estimate") or {}).get("flag") == FLAG


def test_a_reason_names_the_file_as_plus_strand_only_for_a_whole_genome_file(former_row):
    assert "the plus-strand genotype GG at rs1265181" in _row("rs1265181", "GG", "wgs")["strand_estimate"]["reason"]
    chip = _row("rs1265181", "GG", "chip")["strand_estimate"]["reason"]
    assert "the genotype GG at rs1265181" in chip and "the plus-strand genotype" not in chip


def test_an_entry_lapses_the_moment_a_stored_letter_changes(former_row):
    assert curated_row_strand_unsettled("rs1265181", "G", "C") is not None   # the synthetic former entry
    assert curated_row_strand_unsettled("rs7041", "A", "T") is None            # the project's rows left the table (P1.1c), whatever letters are asked about
    assert curated_row_strand_unsettled("rs2070951", "G", "C") is None
    assert curated_row_strand_unsettled("rs1265181", "C", "G") is None
    assert curated_row_strand_unsettled("rs1265181", "G", None) is None        # no stored normal letter to compare
    assert curated_row_strand_unsettled("rs1042522", "C", "G") is None         # a corrected row is not listed
    assert curated_row_strand_unsettled("rs0000000001", "G", "C") is None


# ── the whole palindromic class, from dbSNP: a new row is noticed ──────────────────────────────────────────────────────────────────────────────────────────

def _the_class() -> dict[str, str]:
    """Every curated row whose stored risk letter is dbSNP's plus-strand reference and whose stored normal letter is its complement, that complement a registered ALT."""
    out = {}
    for rsid, e in DB.items():
        risk, normal = str(e["risk_allele"]).strip().upper(), str(e.get("normal_allele") or "").strip().upper()
        ref, alts = _site_alleles(rsid)
        if ref and risk == ref and normal == COMP.get(ref) and COMP.get(ref) in alts:
            out[rsid] = e["gene"]
    return out


def test_every_palindromic_row_is_at_a_plus_strand_gene_or_unsettled_and_a_new_one_is_noticed():
    """22 rows in batch 12: 7 were corrected (and left the class), 12 are at plus-strand genes, 3 are unsettled. A row that enters the class must be checked against a primary source before this set changes:
    at a minus-strand gene the transcript's letters read the opposite allele, and no letter check can tell."""
    got = _the_class()
    want = set(PLUS_STRAND_ROWS) | set(UNSETTLED) | set(SETTLED_ENTRANTS)
    assert not set(OWNER_SETTLED) & set(got)                               # NR3C2 now holds risk C against the plus-strand reference G, and GC was never a palindromic pair
    assert set(got) == want, sorted(set(got) ^ want)
    assert all(curated_row_strand_unsettled(rsid, DB[rsid]["risk_allele"], DB[rsid]["normal_allele"]) is None for rsid in SETTLED_ENTRANTS)
    assert set(_STRAND_UNSETTLED) == set(UNSETTLED)
    assert not CORRECTED_RSIDS & set(got)
    assert all(curated_row_strand_unsettled(rsid, DB[rsid]["risk_allele"], DB[rsid]["normal_allele"]) is None for rsid in CORRECTED_RSIDS)
    for rsid, gene in PLUS_STRAND_ROWS.items():
        assert got[rsid].split(" ")[0] == gene, (rsid, got[rsid])


def test_the_class_had_22_rows_in_batch_12_and_the_pieces_add_up():
    assert len(CORRECTED_RSIDS) + len(PLUS_STRAND_ROWS) + len(UNSETTLED) + len(OWNER_SETTLED) + len(RETIRED_RC4A) == 22


# ── the letter check's refusals, valued (the coordinator's rulings of 11-29 on the project's "visible but marked" rule) ─────────────────────────────────────

@pytest.mark.parametrize("rsid,gt,risk,normal", [("rs2802292", "GT", "A", "G"), ("rs143383", "AG", "T", "C")])
def test_a_row_storing_the_complement_of_an_alternate_carries_the_frequency_weighted_estimate(rsid, gt, risk, normal, monkeypatch):
    """SYNTHETIC rows at FOXO3's and GDF5's sites, written in the complements of their pairs: the shape SLC26A4, FOXO3 rs2811222, HJV, SLC6A2 and the HLA-B*57:01 proxy had before the project's decisions
    and P1.1b (2026-11-30) retired or re-curated them: the stored risk letter's complement is a registered ALT, so the row is weighed on its orientation like any row whose strand nobody verified."""
    monkeypatch.setitem(DB, rsid, {**DB[rsid], "risk_allele": risk, "normal_allele": normal})
    r = _row(rsid, gt, "wgs")
    e = r["strand_estimate"]
    want, p = hand_estimate(rsid, "row", DB[rsid]["risk_allele"], DB[rsid]["normal_allele"], gt)
    assert r["risk_copies"] is None and r["risk_copies_estimated"] is True and (e["expected_copies"], e["p_plus"]) == (want, p)
    assert e["provenance"] == "Estimated" and e["flag"] == FLAG and "scored" not in e["reason"]


@pytest.mark.parametrize("rsid", ["rs9344026"])     # NBPF3, ESR1, CLOCK, CDKN2A and LIN28B were re-curated or retired on 2026-11-30 (the project's decision); ZNF652 rs2810226 retired in RC4a
def test_a_row_whose_risk_letter_is_not_at_the_site_shows_a_calculated_zero_and_says_the_row_needs_recuration(rsid):
    ref, _alts = _site_alleles(rsid)
    for gt in (ref + ref, ref + ("A" if ref != "A" else "C")):
        e = _row(rsid, gt, "wgs")["strand_estimate"]
        assert e["expected_copies"] == 0.0 and e["provenance"] == "Calculated from published data" and e["flag"] == "calculated: risk letter not at this site"
        assert "the row needs re-curation" in e["basis"] and ("either strand" in e["basis"] or "the reference allele almost everyone carries" in e["basis"])


def test_a_hereditary_row_whose_risk_letter_is_the_reference_is_shown_and_not_interpreted():
    """A SYNTHETIC hereditary row whose risk letter is the reference (GDF5's site, plus reference G, filed as a hereditary condition): a count would call every reference genome affected
    (a known-wrong number). The genotype is shown, flagged, with the reason; no value. HTT rs362331, the real example, was retired on 2026-11-30 (Huntington disease is read from the CAG repeat)."""
    assert "rs362331" not in DB
    entry = {**DB["rs143383"], "category": "Hereditary Conditions", "risk_allele": "G", "normal_allele": "A"}
    frame = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": ["GG"], "source": ["wgs"]}, index=pd.Index(["rs143383"], name="rsid"))
    [r], _apoe = tier1_lookup(frame, {"rs143383": entry})
    assert r["not_interpreted"] is True and r["unresolved"] is True and r["risk_copies"] == 0 and r["my_genotype"] == "GG" and "strand_estimate" not in r
    assert "cannot separate carriers from non-carriers" in r["unresolved_reason"] and "not interpreted" in r["unresolved_reason"]



# ── the project's rule ("no errors lets fix it"): no curated row reaches the report without a value and its label, its genotype marked "not interpreted", or the explicit no-genotype state ───

def _state(row: dict) -> str:
    from core.provenance_labels import LABELS
    if row.get("call_state") == "no_call":
        assert row["unresolved"] is True and row["risk_copies"] is None and row["unresolved_reason"] == "no genotype at this position", row["rsid"]
        return "no_call"
    if row.get("not_interpreted"):
        assert row["unresolved"] is True and row["unresolved_reason"] and "not interpreted" in row["unresolved_reason"] and "strand_estimate" not in row, row["rsid"]
        return "not_interpreted"
    if row.get("risk_copies_estimated"):
        assert row["unresolved"] is False and row["risk_copies"] is None and row["strand_estimate"]["provenance"] in LABELS, row["rsid"]
        return "valued"
    assert row["unresolved"] is False and isinstance(row["risk_copies"], int) and not isinstance(row["risk_copies"], bool), (row["rsid"], row["unresolved_reason"])
    return "counted"


def test_every_curated_row_reaching_the_report_has_a_value_its_genotype_marked_or_the_no_genotype_state():
    """Every curated row x every plus-strand genotype of its site (and each indel row typed I/D), as a chip and as a whole-genome file, and every curated row with no call: exactly one of four states."""
    reg = pd.read_csv(ROOT / "data" / "rsid_grch38_coordinates.tsv", sep="\t", dtype=str).fillna("")
    reg = reg[reg.rsid.isin(list(DB))].drop_duplicates("rsid").set_index("rsid")
    univ = {}
    for rsid in DB:
        letters = []
        if rsid in reg.index:
            r = reg.loc[rsid]
            letters = sorted({x for x in [r["ref"], *r["alt"].split(",")] if len(x) == 1 and x in "ACGT"})
        if str(DB[rsid]["risk_allele"]).upper() in ("INS", "DEL", "I", "D"):
            univ[rsid] = ["II", "DI", "DD"] + ["".join(p) for p in itertools.combinations_with_replacement(letters, 2)]
        elif len(letters) >= 2:
            univ[rsid] = ["".join(p) for p in itertools.combinations_with_replacement(letters, 2)]
        else:
            univ[rsid] = ["AA", "CC", "GG", "TT"]
    seen = {"counted": 0, "valued": 0, "not_interpreted": 0, "no_call": 0}
    for source in ("chip", "wgs"):
        for k in range(max(len(v) for v in univ.values())):
            rs = [x for x, g in univ.items() if len(g) > k]
            frame = pd.DataFrame({"chrom": ["1"] * len(rs), "pos": list(range(1, len(rs) + 1)), "genotype": [univ[x][k] for x in rs], "source": [source] * len(rs)}, index=pd.Index(rs, name="rsid"))
            for row in tier1_lookup(frame, {x: DB[x] for x in rs})[0]:
                seen[_state(row)] += 1
        frame = pd.DataFrame({"chrom": ["1"] * len(DB), "pos": list(range(1, len(DB) + 1)), "genotype": ["--"] * len(DB), "source": [source] * len(DB)}, index=pd.Index(list(DB), name="rsid"))
        rows = tier1_lookup(frame, dict(DB))[0]
        assert {_state(r) for r in rows} == {"no_call"} and len(rows) == len(DB)       # a position with no call is the no-genotype state, never dropped
        seen["no_call"] += len(rows)
    assert all(seen.values()), seen


def test_an_indel_typed_by_a_chip_or_given_a_dosage_by_a_whole_genome_file_is_counted_exactly():
    def run(rsid, gt, source="chip", dose=None):
        d = {"chrom": ["1"], "pos": [1], "genotype": [gt], "source": [source]}
        if dose is not None:
            d["alt_dosage"] = [dose]
        return tier1_lookup(pd.DataFrame(d, index=pd.Index([rsid], name="rsid")), {rsid: DB[rsid]})[0][0]
    assert [run("rs1799752", g)["risk_copies"] for g in ("II", "DI", "DD")] == [0, 1, 2]                      # ACE I/D, risk D
    assert [run("rs113993960", "x", "wgs", d)["risk_copies"] for d in (0, 1, 2)] == [0, 1, 2]                # CFTR F508del: the deletion is the ALT of its kind
    assert [run("rs1799750", "x", "wgs", d)["risk_copies"] for d in (0, 1, 2)] == [2, 1, 0]                  # MMP1 1G/2G: the risk insertion is the reference state, the ALT the deletion
    r = run("rs366631", "AA", "wgs")                                                                          # GSTM1: dbSNP records a single-letter change here, so the row's indel cannot be matched
    assert r["not_interpreted"] is True and "cannot be counted" in r["unresolved_reason"] and "not evidence of non-carriage" in r["unresolved_reason"]


def test_the_uncertain_allele_is_flagged_and_cited_where_the_row_is():
    """The project's rule of 2026-11-28: an uncertain value carries a flag and a small citation on or under it. tier 1 passes the row's flag on, and both report surfaces print it."""
    from report.assemble import _identity_line
    from report.clinician_packet import _identity_note
    r = _row("rs1265181", "CG", "wgs")
    assert r["risk_copies"] == 1 and r["allele_flag"] == DB["rs1265181"]["allele_flag"] and "PMID 27073425" in r["allele_citation"]
    for html in (_identity_line(r), _identity_note(r)):
        assert 'class="allele-flag"' in html and '<small class="allele-cite">' in html and "PMID 27073425" in html
    assert "allele_flag" not in _row("rs1801133", "CT", "wgs") and _identity_line({}) == ""
