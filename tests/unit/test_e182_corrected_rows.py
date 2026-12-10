# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-182: seven curated rows written the way a minus-strand transcript reads were written on the plus strand (2026-11-29).

THE DEFECT. At 22 curated rows the stored risk letter IS dbSNP's plus-strand reference and the stored normal letter is its complement (a G/C or A/T pair), so no check of letters can tell a row written on the plus strand from one
written the way a transcript reads. Twelve of the 22 are at genes on the plus strand, where the two spellings are one. Ten are at genes on the MINUS strand, where the literature (and the curator) write the transcript's letters,
which are the complements of the plus-strand ones: the row then counts the OPPOSITE allele. In the public genomes that was the whole of TP53 Pro72Arg (Arg/Arg, about half of Europeans, read no copy of the Arg allele), SLC45A2 L374F
(the 88 percent who are G/G read no copy of the allele the sentence calls Phe374), DRD2 S311C (about 95 percent read two copies of the variant) and the others below.

WHAT WAS DONE. Seven rows were written on the plus strand, each checked against dbSNP's MANE annotation or the literature's position and the allele the row's own sentence or name says it counts: TP53 rs1042522 (Arg72 is the
plus-strand C), CYP1B1 rs1056836 (Val432 is C), SLC45A2 rs16891982 (Phe374 is G), DRD2 rs1801028 (Cys311 is C), NR3C1 rs41423247 (the BclI G allele is C), PTGS2 rs20417 (the -765C allele is G), TAS2R38 rs713598 (the PAV
taster allele, Pro49, is G). The three rows that name no allele stay as stored and refuse what they cannot settle: `tests/unit/test_e182_unsettled_rows.py`.

WHAT THIS PINS. The words of the seven rows are byte-identical to batch 12 (the project's: significance, recommendation and name are not changed here); the corrected letters and notes; and every genotype of the seven rows through
`tier1_lookup` on a chip and on a whole-genome frame. SYNTHETIC frames and the committed curated table only; no genome is read.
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
ALL_GENOTYPES = ["".join(p) for p in itertools.combinations_with_replacement("ACGT", 2)]

#: the fields whose words are the project's, hashed as batch 12 (`d41d0b32`) held them: a letter correction touches none of them. The sentence (`summary`) is not in the hash since 2026-11-30, when the author
#: had each sentence quote the plus-strand letter with the coding-strand letter in parentheses (ledger E-186); `SENTENCE_LETTERS` pins that wording.
TEXT_FIELDS = ("gene", "name", "category", "significance", "recommendation", "chip_coverage_note")
TEXT_SHA16 = {
    "rs1042522": "81c9b01f5c832f33",    # TP53
    "rs1056836": "93f323242e2476c7",    # CYP1B1
    "rs16891982": "9b9d3fb44783a215",   # SLC45A2
    "rs1801028": "5a37b34a336ee209",    # DRD2
    "rs41423247": "f408d6d5d301fb0d",   # NR3C1
    "rs20417": "cbdc0dd1997d3b65",      # PTGS2
    "rs713598": "5d0598c8d1f1b5d2",     # TAS2R38
}
#: rsID -> the sentence's words for the allele (the table's plus-strand letter first, the coding- or transcript-strand letter in parentheses), and the old wording that must be gone
SENTENCE_LETTERS = {
    "rs1042522": ("The Arg allele, C (coding-strand G),", "The Arg allele (G)"),
    "rs1056836": ("The C allele (coding-strand G; the Val variant)", "The G allele (Val variant)"),
    "rs16891982": ("The G allele (coding-strand C; Phe374)", "The C allele (Phe374)"),
    "rs1801028": ("The Cys311 allele is the plus-strand C (coding-strand G).", None),
    "rs41423247": ("BclI allele C (G on the transcript strand, the literature's BclI G allele)", "BclI G allele is"),
    "rs20417": ("rs20417 G allele (the literature's -765C, read on the transcript strand)", "rs20417 C allele"),
    "rs713598": ("This row counts the plus-strand G (coding-strand C), the Pro49 allele of PAV.", None),
}

#: rsID -> (gene, risk letter, normal letter, dbSNP plus-strand reference, registered ALTs, the allele the risk letter counts now, evidence the note must carry)
CORRECTED = {
    "rs1042522": ("TP53", "C", "G", "G", ["A", "C", "T"], "Arg72", ("NM_000546.6:c.215C>G", "0.715")),
    "rs1056836": ("CYP1B1", "C", "G", "G", ["A", "C"], "Val432", ("NM_000104.4:c.1294C>G", "0.44", "disagrees with gnomAD")),
    "rs16891982": ("SLC45A2", "G", "C", "C", ["A", "G"], "Phe374", ("NM_016180.5:c.1122G>C", "0.938")),
    "rs1801028": ("DRD2", "C", "G", "G", ["C"], "Cys311", ("NM_000795.4:c.932C>G", "0.023")),
    "rs41423247": ("NR3C1", "C", "G", "G", ["C"], "BclI G allele", ("PMID 14616881", "646 nucleotides downstream from exon 2", "ENST00000394464.7", "0.380")),
    "rs20417": ("PTGS2", "G", "C", "C", ["G", "T"], "-765C allele", ("PMID 15138244", "766 bases upstream", "0.151")),
    "rs713598": ("TAS2R38", "G", "C", "C", ["A", "G", "T"], "Pro49 (PAV)", ("NM_176817.5:c.145G>C", "PMID 12595690", "PMID 15466815")),
}


def _row(rsid: str, gt: str, source: str) -> dict:
    frame = pd.DataFrame({"chrom": ["1"], "pos": [1], "genotype": [gt], "source": [source]}, index=pd.Index([rsid], name="rsid"))
    [r], _apoe = tier1_lookup(frame, {rsid: DB[rsid]})
    return r


# ── the words of the seven rows are the project's: unchanged ─────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rsid", sorted(TEXT_SHA16))
def test_the_words_of_the_seven_rows_are_byte_identical_to_batch_12(rsid):
    blob = json.dumps({k: DB[rsid].get(k) for k in TEXT_FIELDS}, sort_keys=True, ensure_ascii=False)
    assert hashlib.sha256(blob.encode()).hexdigest()[:16] == TEXT_SHA16[rsid], rsid


# ── the seven corrected rows ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rsid", sorted(CORRECTED))
def test_a_corrected_row_holds_plus_strand_letters_dbsnp_registers(rsid):
    gene, risk, normal, ref, alts, _what, _evidence = CORRECTED[rsid]
    assert DB[rsid]["gene"].startswith(gene)
    assert (DB[rsid]["risk_allele"], DB[rsid]["normal_allele"]) == (risk, normal)
    site_ref, site_alts = _site_alleles(rsid)
    assert (site_ref, sorted(site_alts)) == (ref, alts)
    assert normal == site_ref and risk in site_alts                      # the normal letter is the reference (the documented contract), the risk letter a registered ALT
    assert risk == COMP[ref]                                             # a palindromic site: the risk allele is the other plus-strand letter
    assert not curated_row_orientation_unverified(rsid, risk, normal)    # not the E-179 class


@pytest.mark.parametrize("rsid", sorted(CORRECTED))
def test_a_corrected_row_says_what_was_checked(rsid):
    note = DB[rsid]["provenance_note"]
    assert note.startswith("E-182 (2026-11-29): risk and normal alleles written on the plus strand (")
    for printed in CORRECTED[rsid][6]:
        assert printed in note, (rsid, printed)
    assert "On 2026-11-30 (the owner's decision, ledger E-186) the sentence was changed to quote the plus-strand letter the table holds" in note
    assert "is the curator's wording; it is unchanged" not in note and "and are unchanged" not in note


@pytest.mark.parametrize("rsid", sorted(SENTENCE_LETTERS))
def test_the_sentence_quotes_the_tables_plus_strand_letter(rsid):
    new, old = SENTENCE_LETTERS[rsid]
    s = DB[rsid]["summary"]
    assert new in s and (old is None or old not in s), s
    assert f"{DB[rsid]['risk_allele']} " in new or f", {DB[rsid]['risk_allele']} (" in new or f"plus-strand {DB[rsid]['risk_allele']}" in new


def test_the_ptgs2_cardiovascular_claim_is_kept_as_written():
    """Cipollone 2004 (PMID 15138244) found -765C protective; the sentence's direction is the curator's, and changing it is a meaning change the author has not made (held for him)."""
    assert "Some studies link this allele (-765C) to increased cardiovascular risk" in DB["rs20417"]["summary"]


@pytest.mark.parametrize("source", ["chip", "wgs"])
@pytest.mark.parametrize("rsid", sorted(CORRECTED))
def test_a_corrected_row_counts_the_allele_its_sentence_names_in_every_genotype(rsid, source):
    """Every genotype of the site's letters scores, and the count is the copies of the risk letter (plus-strand letters of the site, so no strand reading is needed)."""
    _gene, risk, normal, *_ = CORRECTED[rsid]
    for gt in ALL_GENOTYPES:
        r = _row(rsid, gt, source)
        assert r["unresolved"] is False and r["risk_allele"] == risk and r["risk_copies"] == gt.count(risk), (rsid, gt, r["unresolved_reason"])
    assert _row(rsid, normal + normal, source)["risk_copies"] == 0 and _row(rsid, risk + normal, source)["risk_copies"] == 1 and _row(rsid, risk + risk, source)["risk_copies"] == 2


@pytest.mark.parametrize("rsid,gt,copies,who", [
    ("rs1042522", "CC", 2, "TP53 Arg/Arg, about half of Europeans: two copies of the Arg allele (it read none)"),
    ("rs1042522", "GG", 0, "TP53 Pro/Pro, about 8 percent: no copy of the Arg allele (it read two)"),
    ("rs16891982", "GG", 2, "SLC45A2 Phe/Phe, 88 percent of Europeans: two copies of the allele the sentence calls Phe374 (it read none)"),
    ("rs1801028", "GG", 0, "DRD2 Ser/Ser, about 95 percent of everyone: no copy of the S311C variant (it read two)"),
    ("rs1801028", "CG", 1, "DRD2 Ser/Cys: one copy"),
    ("rs41423247", "CC", 2, "NR3C1 BclI GG (plus-strand CC): two copies of the hypersensitive allele, as wellness/core.py already read it"),
    ("rs20417", "GG", 2, "PTGS2 -765CC (plus-strand GG), 2 to 6 percent of Europeans"),
    ("rs713598", "GG", 2, "TAS2R38 PAV/PAV (plus-strand GG): two copies of the taster allele, as wellness/nutrition.py already read it"),
    ("rs1056836", "CC", 2, "CYP1B1 Val/Val (plus-strand CC): two copies of the Val432 allele, as wellness/detox.py already read it"),
])
def test_the_public_genome_cases_these_corrections_move(rsid, gt, copies, who):
    r = _row(rsid, gt, "wgs")
    assert r["unresolved"] is False and r["risk_copies"] == copies, who
