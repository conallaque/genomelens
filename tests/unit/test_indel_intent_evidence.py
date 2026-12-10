# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""At an indel site the stored allele can BE the ClinVar-named ALT, decided without comparing ALT strings (lane B, phase 3; blocker BRCA1_185DELAG_PER_ALT_INTENT_UNDECLARED).

THE GAP. BRCA1 185delAG shares its site (rs80357914, REF CTCT) with a duplication. dbSNP writes the two ALTs `CT` (the deletion, ClinVar VID 17662) and `CTCTCT` (a different variant, VID 55667); the carrier coordinate
table writes the deletion `ACT>A` one base to the left. The ALT strings share no anchor, so the intent resolver called every indel row INTENT_UNKNOWN and the panel's declared identity stayed PARTIAL, with the reason
"which of the two registered ALTs the panel screens is inferable from the name but not evidenced per ALT".

THE FIX, in three parts: the named-variants table now holds the site's two ALT rows (it lacked rs80357914 altogether, built before dbSNP's allele table had it); the resolver decides "same edit" from two records alone
(`same_indel_event`: lay both REF spans on one window, apply each ALT, compare); and a bare `DEL`/`INS` resolves only when the site gives that direction to exactly one ALT AND the rsID's own coordinate backs it.
SYNTHETIC records for the rule; the shipped tables for the outcome. No genome is read.
"""
from __future__ import annotations

import csv
from pathlib import Path

import pytest

from tools.resolve_multiallelic_intent import indel_evidence, label_direction, same_indel_event

ROOT = Path(__file__).resolve().parents[2]


def _tsv(name: str) -> list[dict]:
    with open(ROOT / "data" / name, newline="") as f:
        return list(csv.DictReader((ln for ln in f if not ln.startswith("#")), delimiter="\t"))


# ── one edit, several spellings ─────────────────────────────────────────────────────────────────

DEL_185 = ("17", 43124027, "ACT", "A")         # the carrier coordinate table's spelling: left-aligned, one anchor base
DEL_185_SPDI = ("17", 43124028, "CTCT", "CT")   # dbSNP / ClinVar's spelling of the same deletion
DUP_185_SPDI = ("17", 43124028, "CTCT", "CTCTCT")
DEL_F508 = ("7", 117559590, "ATCT", "A")
DEL_F508_SPDI = ("7", 117559591, "TCTT", "T")
INS_F508_SPDI = ("7", 117559591, "TCTT", "TCTTCTT")


@pytest.mark.parametrize("a, b, want", [
    (DEL_185, DEL_185_SPDI, True),               # 185delAG, two anchors
    (DEL_185, DUP_185_SPDI, False),              # the sibling ALT at the same site is a different edit
    (DEL_185_SPDI, DUP_185_SPDI, False),
    (DEL_F508, DEL_F508_SPDI, True),             # F508del, two anchors
    (DEL_F508, INS_F508_SPDI, False),
    (DEL_185, DEL_185, True),                    # a record is the same edit as itself
    (("chr17", 43124027, "act", "a"), DEL_185_SPDI, True),   # chr prefix and case do not matter
    (("1", 100, "A", "G"), ("1", 100, "A", "C"), False),     # two substitutions at one base
    (("1", 100, "A", "G"), ("1", 99, "CA", "C"), False),     # a substitution is not a deletion
])
def test_two_spellings_are_the_same_edit_only_when_the_edited_sequence_agrees(a, b, want):
    assert same_indel_event(a, b) is want
    assert same_indel_event(b, a) is want, "the relation is symmetric"


def test_a_spelling_in_the_middle_of_a_repeat_is_the_same_edit_as_one_at_its_edge():
    """GACACAC: removing the first AC and removing the middle AC leave the same sequence, and the two records overlap, so the pair is decidable."""
    first, middle = ("1", 1, "GAC", "G"), ("1", 3, "CAC", "C")
    assert same_indel_event(first, middle) is True


@pytest.mark.parametrize("a, b, why", [
    (DEL_185, ("2", 43124028, "CTCT", "CT"), "different contigs"),
    (("1", 1, "GAC", "G"), ("1", 5, "CAC", "C"), "the two REF spans do not overlap, so the window between them is not known (the two ends of one repeat)"),
    (("1", 1, "GA", "G"), ("1", 3, "CT", "C"), "the spans touch but share no base"),
    (("1", 10, "AC", "A"), ("1", 11, "GT", "G"), "the REFs disagree about the one base they share"),
    (("1", 10, "AC", "-"), ("1", 10, "AC", "A"), "a '-' allele is not sequence"),
    (("1", 10, "AC", "<DEL>"), ("1", 10, "AC", "A"), "a symbolic allele is not sequence"),
    (("1", 10, "AC", "AN"), ("1", 10, "AC", "A"), "an ambiguity code is not a base"),
    (("1", 10, "", "A"), ("1", 10, "AC", "A"), "an empty REF"),
])
def test_records_that_cannot_decide_it_say_none_and_never_guess(a, b, why):
    assert same_indel_event(a, b) is None, why


# ── what a row's own name says ──────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("label, want", [
    ("185delAG (AJ founder)", -1), ("F508del (ΔF508)", -1), ("R608del", -1), ("6174delT", -1), ("c.68_69del", -1),
    ("5382insC (Slavic founder)", 1), ("1278insTATC", 1), ("c.35dup", 1), ("c.5266dup", 1),
    ("c.100delinsAG", 0), ("G542X", 0), ("N1303K", 0), ("Insulin receptor", 0), ("deletion of exon 2", 0), ("", 0), (None, 0),
])
def test_a_names_keyword_counts_only_when_it_follows_a_digit(label, want):
    assert label_direction(label) == want


# ── the rule, on synthetic records ──────────────────────────────────────────────────────────────

def named(alt, vid, pos=43124028, ref="CTCT", gene="BRCA1", hgvs_p="p.Glu23fs"):
    return {"rsid": "rs1", "chrom": "17", "pos_grch38_1based": str(pos), "ref": ref, "alt": alt, "clinvar_variation_id": vid, "gene": gene, "hgvs_p": hgvs_p}


SITE = dict(ref="CTCT", alts=("CT", "CTCTCT"))
RECORDS = [named("CT", "17662"), named("CTCTCT", "55667", hgvs_p="p.Cys24fs")]
COORDS = {"rs1": DEL_185}


def evidence(**over):
    kw = dict(rsid="rs1", source="carrier_coordinates", field="alt", stored="A", stored_ref="ACT", label="185delAG (AJ founder)", named=RECORDS, coords=COORDS) | SITE
    kw.update(over)
    return indel_evidence(**kw)


def test_a_coordinate_row_resolves_to_the_one_named_alt_it_is_the_same_edit_as():
    hit, basis = evidence()
    assert hit["clinvar_variation_id"] == "17662" and hit["alt"] == "CT" and basis == "clinvar_indel_same_event"


def test_the_sibling_duplication_is_never_chosen():
    hit, _ = evidence(coords={"rs1": ("17", 43124028, "CTCT", "CTCTCT")}, stored="CTCTCT", stored_ref="CTCT", label="")
    assert hit["clinvar_variation_id"] == "55667", "a coordinate that IS the duplication resolves to the duplication, not to the deletion"
    hit, _ = evidence(coords={"rs1": ("17", 43124028, "CTCT", "CTCTCT")}, stored="CTCTCT", stored_ref="CTCT", label="185delAG")
    assert hit is None, "a row whose own name says deletion cannot resolve to a duplication"


def test_a_stored_allele_that_disagrees_with_its_own_coordinate_row_is_not_evidence():
    assert evidence(stored="T") == (None, "")
    assert evidence(stored_ref="ACG") == (None, "")
    assert evidence(coords={}) == (None, "")


def test_only_a_site_alt_with_a_named_record_can_be_the_answer():
    assert evidence(named=[named("CT", ""), named("CTCTCT", "55667")]) == (None, "")
    assert evidence(named=[named("CTCT", "9")]) == (None, ""), "a record whose ALT is not one of the site's registered ALTs is not a candidate"


def test_a_bare_deletion_token_resolves_only_through_the_unique_deletion_alt_and_its_backing_coordinate():
    hit, basis = evidence(source="carrier", field="pathogenic_allele", stored="DEL", stored_ref="")
    assert hit["clinvar_variation_id"] == "17662" and basis == "clinvar_indel_type_unique_alt"
    hit, basis = evidence(source="snp_database", field="risk_allele", stored="DEL", stored_ref="")
    assert hit["alt"] == "CT" and basis == "clinvar_indel_type_unique_alt"


@pytest.mark.parametrize("over, why", [
    (dict(stored="INDEL"), "INDEL says no direction"),
    (dict(stored="INS"), "the only insertion ALT is the duplication, and the coordinate backs the deletion: the two disagree"),
    (dict(coords={}), "no coordinate row to back a bare type"),
    (dict(alts=("CT", "C")), "two deletion ALTs: the token cannot pick between them"),
    (dict(label="5382insC"), "the row's name says insertion; the allele it resolves to is a deletion"),
])
def test_a_bare_type_token_that_picks_nothing_or_contradicts_something_stays_unresolved(over, why):
    got = evidence(**({"source": "carrier", "field": "pathogenic_allele", "stored": "DEL", "stored_ref": ""} | over))
    assert got == (None, ""), why


def test_a_reference_axis_or_other_field_is_never_resolved_here():
    assert evidence(source="carrier", field="normal_allele", stored="INS", stored_ref="") == (None, "")
    assert evidence(source="registry", field="derived", stored="A", stored_ref="ACT") == (None, "")


# ── the shipped tables ──────────────────────────────────────────────────────────────────────────

def test_the_named_table_holds_both_alts_of_the_185delag_site_with_their_own_records():
    rows = {r["alt"]: r for r in _tsv("clinvar_named_variants.tsv") if r["rsid"] == "rs80357914"}
    assert set(rows) == {"CT", "CTCTCT"}
    assert (rows["CT"]["clinvar_variation_id"], rows["CT"]["hgvs_c"], rows["CT"]["hgvs_p"]) == ("17662", "c.68_69del", "p.Glu23fs")
    assert (rows["CTCTCT"]["clinvar_variation_id"], rows["CTCTCT"]["hgvs_c"], rows["CTCTCT"]["hgvs_p"]) == ("55667", "c.68_69dup", "p.Cys24fs")
    assert rows["CT"]["clinical_classification"] == "Pathogenic" and rows["CTCTCT"]["clinical_classification"].startswith("Pathogenic")
    dbsnp = next(r for r in _tsv("dbsnp_alleles.tsv") if r["rsid"] == "rs80357914")
    for r in rows.values():
        assert (r["chrom"], r["pos_grch38_1based"], r["ref"]) == (dbsnp["chrom"], dbsnp["pos_grch38_1based"], dbsnp["ref"]), "the named rows use dbSNP's spelling, so the join is exact"


def test_the_shipped_coordinate_for_185delag_is_the_same_edit_as_the_clinvar_deletion_and_not_the_duplication():
    c = next(r for r in _tsv("carrier_coordinates.tsv") if r["rsid"] == "rs80357914")
    coordinate = (c["chrom"], int(c["pos_grch38"]), c["ref"], c["alt"])
    named_rows = {r["alt"]: r for r in _tsv("clinvar_named_variants.tsv") if r["rsid"] == "rs80357914"}
    spell = {alt: (r["chrom"], int(r["pos_grch38_1based"]), r["ref"], alt) for alt, r in named_rows.items()}
    assert same_indel_event(coordinate, spell["CT"]) is True
    assert same_indel_event(coordinate, spell["CTCTCT"]) is False


def _intent_rows(rsid):
    return [r for r in _tsv("multiallelic_intent.tsv") if r["rsid"] == rsid]


def test_both_185delag_rows_are_confirmed_per_alt_and_neither_claims_the_duplication():
    rows = _intent_rows("rs80357914")
    assert {r["source"] for r in rows} == {"carrier", "carrier_coordinates"}
    for r in rows:
        assert (r["intent_status"], r["identity_status"]) == ("INTENT_CONFIRMED", "IDENTITY_VERIFIED"), r
        assert (r["intended_alt"], r["clinvar_vid_for_intended"]) == ("CT", "17662"), r
        assert r["intent_basis"] in ("clinvar_indel_same_event", "clinvar_indel_type_unique_alt") and r["confidence"] == "MEDIUM"
    assert "CTCTCT" not in {r["intended_alt"] for r in rows} and "55667" not in {r["clinvar_vid_for_intended"] for r in rows}


def test_f508del_resolves_where_its_stored_allele_names_one_alt_and_stays_unresolved_where_it_says_only_indel():
    by = {(r["source"], r["field"]): r for r in _intent_rows("rs113993960")}
    assert by[("carrier_coordinates", "alt")]["intent_basis"] == "clinvar_indel_same_event"
    assert by[("snp_database", "risk_allele")]["intent_basis"] == "clinvar_indel_type_unique_alt"
    for key in (("carrier_coordinates", "alt"), ("snp_database", "risk_allele")):
        assert (by[key]["intent_status"], by[key]["intended_alt"], by[key]["clinvar_vid_for_intended"]) == ("INTENT_CONFIRMED", "T", "7105")
    bare = by[("carrier", "pathogenic_allele")]
    assert bare["stored_allele"] == "INDEL" and bare["intent_status"] == "INTENT_UNKNOWN" and bare["intent_basis"] == "indel_site_alt_strings_not_comparable"


def test_no_indel_row_is_ever_a_mismatch_for_being_spelled_differently():
    assert not [r for r in _tsv("multiallelic_intent.tsv") if r["intent_basis"].startswith(("clinvar_indel_", "indel_site_")) and r["intent_status"] == "INTENT_MISMATCH"]


# ── the declaration follows the evidence ────────────────────────────────────────────────────────

def test_the_panel_declares_185delag_verified_and_says_which_alt_and_why():
    from risk import carrier_clinical as C
    v = C.BIOLOGICAL_VARIANTS["BRCA1:185delAG"]
    assert v.identity_status == C.VERIFIED and v.identity_permits_interpretation
    for evidence_text in ("17662", "c.68_69del", "55667", "c.68_69dup", "BIC 185delAG", "INTENT_CONFIRMED"):
        assert evidence_text in v.identity_note, evidence_text
    assert C.audit_identity_declarations() == []


def test_a_verified_indel_entry_whose_sibling_alt_is_also_classified_has_its_coordinate_row_confirmed():
    """The blocker's own lesson, as a rule: resolving the stated basis for a defect flag is not the same as establishing the positive claim. A site where the
    ALT NEXT TO the screened one is itself a classified pathogenic variant is exactly where a declaration cannot rest on the name."""
    from risk import carrier_clinical as C
    classified: dict[str, list[dict]] = {}
    for r in _tsv("clinvar_named_variants.tsv"):
        if r["clinvar_variation_id"] and r["clinical_classification"]:
            classified.setdefault(r["rsid"], []).append(r)
    dbsnp = {r["rsid"]: r for r in _tsv("dbsnp_alleles.tsv")}
    checked = []
    for cid, v in C.BIOLOGICAL_VARIANTS.items():
        for rsid in (v.rsid, *v.also_rsids):
            site = dbsnp.get(rsid)
            if v.identity_status != C.VERIFIED or not site or len(classified.get(rsid, [])) < 2:
                continue
            if not any(len(a) != len(site["ref"]) for a in site["alts"].split(",")):
                continue                                    # a substitution site: the SNV rules and their own ratchets cover it
            rows = [r for r in _intent_rows(rsid) if r["source"] == "carrier_coordinates"]
            for r in rows:
                assert r["intent_status"] == "INTENT_CONFIRMED", (cid, rsid, r["intent_basis"])
            checked.append(cid)
    assert "BRCA1:185delAG" in checked, "the rule has to actually reach the entry it was written for"
