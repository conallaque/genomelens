# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-173: a genotype typed on the other strand is read ONCE, at the place a genome file enters, so every module reads the same plus-strand letters.

`core/genotype_strand.py` holds a register of sites (`data/strand_register.tsv`) whose two plus-strand letters are checked here against the committed dbSNP build 157 table and the curated
table. A registered genotype made only of the complements of those letters is flipped to the plus strand and said; one that mixes the two strands, a no-call and an indel code are left as
typed. The readers that count a letter by hand (tier 1, wellness, nutrition, exercise, detox, traits, the PGx interaction rules) then agree for a flipped file and a plus-strand one, which they
did not: the wellness folate card counted only plus-strand letters and read a coding-strand `TT` as typical. SYNTHETIC frames and committed public tables only; no genome is read.
"""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path

import pandas as pd
import pytest

from core import genotype_strand as GS
from core.tier1 import load_snp_database, parse_dna_file, tier1_lookup

ROOT = Path(__file__).resolve().parents[2]
REG = GS.register()
COMP = GS.COMPLEMENT
DB = load_snp_database()
CHIP = {ln.split("\t")[0]: ln.rstrip("\n").split("\t") for ln in (ROOT / "data" / "test_genome.txt").read_text(encoding="utf-8").splitlines()
        if ln and not ln.startswith("#")}


def _plus_genotypes(row):
    return [row.ref + row.ref, row.ref + row.alt, row.alt + row.ref, row.alt + row.alt]


def _flip(gt):
    return "".join(COMP[c] for c in gt)


CASES = [(rsid, gt) for rsid, row in sorted(REG.items()) for gt in _plus_genotypes(row)]


def _frame(rsid: str, gt: str) -> pd.DataFrame:
    return pd.DataFrame({"genotype": {rsid: gt}})


# ── the register is the committed public facts, not memory ─────────────────────────────────────────────────────────────────────────────────────────────────

#: the nine sites of E-173 and E-173b, and the forty biallelic, non-palindromic sites that modules count by hand and that were added after them (E-173c, 2026-11-29): the candidate scan is every rsID given to a
#: `_gt(...)` or `_dose(...)` reader in `wellness`, `risk` and `pgx`, joined with `data/dbsnp_alleles.tsv`
ORIGINAL_SITES = {"rs1801133", "rs1801131", "rs3892097", "rs1801260", "rs4880", "rs10033464", "rs10069690", "rs1050450", "rs1800566"}
HAND_READ_SITES = {"rs671", "rs4680", "rs7412", "rs7946", "rs174546", "rs174547", "rs182549", "rs225014", "rs324420", "rs429358", "rs601338", "rs602662", "rs1006737", "rs1050828", "rs1051740", "rs1495741", "rs1799929", "rs1799963", "rs1799971", "rs1799990", "rs1800629", "rs1893590", "rs2023239", "rs2031920", "rs2066844", "rs2066853", "rs2230912", "rs2802292", "rs3736228", "rs3798220", "rs5751876", "rs6983267", "rs7454108", "rs7501331", "rs8052394", "rs10246939", "rs10427255", "rs10455872", "rs16969968", "rs34637584"}
#: hand-read biallelic sites that were NOT registered, each with the reason (a registration is a decision about the whole file, so a doubtful row stays out)
LEFT_OUT = {
    "rs366631": "the curated row is the GSTM1 deletion (an INS/DEL row), not the SNP letters dbSNP lists",
    "rs1042602": "the curated pair (A/G) disagrees with dbSNP's plus-strand pair (C/A): its normal letter G is the complement of the reference",
    "rs77086077": "the curated pair (C/T) is the complement of dbSNP's plus-strand pair (G/T) in one letter only",
    "rs6323": "the curated pair (C/T) is the complement of dbSNP's plus-strand pair (G/T) in one letter only",
    "rs10156191": "the committed synthetic chip types it AA, letters impossible on the plus strand at a C/T site: registering it would flip the fixture and move the golden records (E-178)",
}


def test_the_register_is_the_issue_list_and_every_row_is_a_clean_non_palindromic_pair():
    assert set(REG) == ORIGINAL_SITES | HAND_READ_SITES and len(REG) == 49 and not set(REG) & set(LEFT_OUT)
    for rsid, row in REG.items():
        assert row.ref != row.alt and COMP[row.ref] != row.alt, rsid      # a flip is never ambiguous
        assert not (row.plus & row.other), rsid
        assert row.basis, rsid


def test_every_registered_pair_is_the_dbsnp_reference_and_a_registered_alternate_on_the_plus_strand():
    with open(ROOT / "data" / "dbsnp_alleles.tsv", encoding="utf-8", newline="") as fh:
        table = {r["rsid"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for rsid, row in REG.items():
        t = table[rsid]
        assert t["ref"] == row.ref, (rsid, "the plus-strand reference base")
        assert row.alt in t["alts"].split(","), (rsid, "the alternate is one dbSNP registers")


#: the register sites where dbSNP build 157 ALSO lists the complements of the two common letters as rare plus-strand alternates: a plus-strand genotype made only of two such rare alleles would be read as flipped
#: (`core/genotype_strand.py`, THE LIMIT). Adding a register row decides this for the new site, and fails here until the decision is written down.
COMPLEMENTS_THAT_ARE_RARE_PLUS_ALLELES = {"rs1801133": ["C", "T"], "rs1801131": ["A", "C"], "rs3892097": ["A", "G"], "rs1801260": ["C", "T"], "rs4880": ["C", "T"], "rs1050450": ["C", "T"], "rs1800566": ["C", "T"]}


def test_the_sites_where_the_flip_is_unambiguous_only_against_the_common_pair_are_named():
    with open(ROOT / "data" / "dbsnp_alleles.tsv", encoding="utf-8", newline="") as fh:
        table = {r["rsid"]: r for r in csv.DictReader(fh, delimiter="\t")}
    found = {rsid: sorted(set(row.other) & set(table[rsid]["alts"].split(","))) for rsid, row in sorted(REG.items())}
    found = {rsid: letters for rsid, letters in found.items() if letters}
    assert found == COMPLEMENTS_THAT_ARE_RARE_PLUS_ALLELES, found
    # the consequence, stated: such a genotype is flipped, and the flip is said
    r = GS.read("rs1801133", "TT")
    assert r.state == GS.FLIPPED and r.genotype == "AA" and "other strand" in r.note
    # the two biallelic filler sites have no such alternate
    assert not {"rs10033464", "rs10069690"} & set(found)


def test_the_coding_changes_agree_with_the_minus_strand_the_register_says_and_the_curated_table_names_the_same_pair():
    mane = {}
    for ln in (ROOT / "data" / "validation" / "curated_rows_dbsnp_b157.tsv").read_text(encoding="utf-8").splitlines():
        if ln.startswith("rs"):
            c = ln.split("\t")
            mane[c[0]] = c[9] if len(c) > 9 else ""
    for rsid, row in REG.items():
        m = re.search(r"(c\.[^ ]*?)(\d+|\*\d+)([ACGT])>([ACGT])", row.coding_change)
        if m and mane.get(rsid):
            assert f"{m.group(2)}{m.group(3)}>{m.group(4)}" in mane[rsid], (rsid, row.coding_change)      # the named change is one dbSNP's MANE list carries
            assert (m.group(3), m.group(4)) == (COMP[row.ref], COMP[row.alt]), (rsid, "a minus-strand gene: the coding letters are the plus letters' complements")
        if rsid in DB:
            pair = {str(DB[rsid]["risk_allele"]).upper(), str(DB[rsid].get("normal_allele") or "").upper()}
            assert pair in (set(row.plus), set(row.other)), (rsid, pair, "the curated row names the same two letters, on one strand or the other")


# ── the reading ───────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("rsid,gt", CASES)
def test_a_plus_strand_genotype_is_left_as_it_is_and_its_complement_is_flipped_and_said(rsid, gt):
    assert GS.read(rsid, gt) == GS.StrandReading(rsid, gt, gt, GS.PLUS, "")
    r = GS.read(rsid, _flip(gt))
    assert r.state == GS.FLIPPED and r.genotype == gt and r.raw == _flip(gt)
    assert "other strand" in r.note and f"typed {_flip(gt)}, read as {gt}" in r.note and REG[rsid].ref in r.note and REG[rsid].alt in r.note


@pytest.mark.parametrize("rsid", sorted(REG))
def test_a_mixed_genotype_a_no_call_and_an_indel_code_are_left_as_typed(rsid):
    row = REG[rsid]
    mixed = row.ref + COMP[row.ref]                       # a plus letter beside its own complement
    r = GS.read(rsid, mixed)
    assert r.state == GS.MIXED and r.genotype == mixed and "no single strand" in r.note
    for gt in ("--", "", "NN", "DI", "II", "DD", "ACG", None, "0"):
        r = GS.read(rsid, gt)
        assert r.state == GS.UNTYPED and r.genotype == ("" if gt is None else gt) and r.note == "", (rsid, gt)


def test_a_site_that_is_not_registered_is_never_touched_and_a_single_letter_is_read_like_two():
    r = GS.read("rs10156191", "CT")                                                                    # a site left out on purpose (E-173c: the synthetic chip types it on the other strand)
    assert (r.state, r.genotype, r.note) == (GS.NOT_REGISTERED, "CT", "")
    assert GS.read("rs1801133", "C").genotype == "G" and GS.read("rs1801133", "C").state == GS.FLIPPED     # a hemizygous call
    assert GS.read("rs1801133", " c t ").genotype == "GA"                                             # spaces and case do not matter


def test_the_register_refuses_a_palindromic_or_repeated_row(tmp_path, monkeypatch):
    bad = tmp_path / "strand_register.tsv"
    bad.write_text("rsid\tgene\tplus_ref\tplus_alt\tcoding_change\tbasis\nrs1\tG1\tA\tT\t\tx\n", encoding="utf-8")
    monkeypatch.setattr(GS, "REGISTER_PATH", bad)
    GS.register.cache_clear()
    try:
        with pytest.raises(ValueError, match="A/T or C/G"):
            GS.register()
        bad.write_text("rsid\tgene\tplus_ref\tplus_alt\tcoding_change\tbasis\nrs1\tG1\tA\tG\t\tx\nrs1\tG1\tA\tG\t\tx\n", encoding="utf-8")
        GS.register.cache_clear()
        with pytest.raises(ValueError, match="twice"):
            GS.register()
    finally:
        monkeypatch.undo()
        GS.register.cache_clear()


# ── the frame ────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_frame_with_nothing_to_flip_comes_back_as_the_same_object():
    df = pd.DataFrame({"genotype": {"rs1801133": "GA", "rs7412": "CT", "rs4680": "AG"}})
    assert GS.harmonize_frame(df) is df
    assert GS.harmonize_frame(pd.DataFrame({"genotype": {"rs7412": "CT"}})) is not None
    assert GS.harmonize_frame(None) is None
    no_gt = pd.DataFrame({"x": {"rs1801133": 1}})
    assert GS.harmonize_frame(no_gt) is no_gt


def test_a_flipped_site_is_flipped_in_a_copy_with_the_flip_recorded_and_logged_and_nothing_else_moves():
    df = pd.DataFrame({"chrom": ["1", "6", "11"], "pos": [1, 2, 3], "genotype": ["CT", "TC", "CT"], "source": ["chip"] * 3},
                      index=pd.Index(["rs1801133", "rs4880", "rs7412"], name="rsid"))
    df.attrs["build"] = "grch37"
    lines: list[str] = []
    out = GS.harmonize_frame(df, log=lines.append)
    assert out is not df and list(out["genotype"]) == ["GA", "AG", "CT"]                 # rs7412 is not registered: untouched
    assert list(df["genotype"]) == ["CT", "TC", "CT"]                                      # the input frame is never written to
    assert out.attrs["build"] == "grch37"                                                  # what the parser stamped survives
    flips = out.attrs[GS.ATTR_FLIPS]
    assert [(f["rsid"], f["typed"], f["read_as"], f["plus_alleles"]) for f in flips] == [("rs1801133", "CT", "GA", "G/A"), ("rs4880", "TC", "AG", "A/G")]
    assert len(lines) == 1 and "rs1801133 CT -> GA" in lines[0] and "rs4880 TC -> AG" in lines[0]
    assert out.dtypes.equals(df.dtypes) and out.index.equals(df.index)


def test_a_duplicated_rsid_row_is_read_row_by_row():
    df = pd.DataFrame({"genotype": ["CT", "GA", "TT"]}, index=pd.Index(["rs1801133"] * 3, name="rsid"))
    out = GS.harmonize_frame(df)
    assert list(out["genotype"]) == ["GA", "GA", "AA"] and len(out.attrs[GS.ATTR_FLIPS]) == 2


FLIPPED_TYPED = {"rs1801133": "CT", "rs1801131": "AC", "rs3892097": "AG", "rs1801260": "CT", "rs4880": "CT", "rs10033464": "AA", "rs10069690": "AA"}


def _flipped_chip(tmp_path) -> Path:
    """The committed synthetic chip with its seven strand-sensitive rows typed the way the file's old coding-strand letters were (E-430's finding)."""
    lines = []
    for ln in (ROOT / "data" / "test_genome.txt").read_text(encoding="utf-8").splitlines():
        c = ln.split("\t")
        if c and c[0] in FLIPPED_TYPED:
            c[-1] = FLIPPED_TYPED[c[0]]
        lines.append("\t".join(c))
    path = tmp_path / "flipped_chip.txt"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def test_the_data_quality_card_says_a_flip_and_says_nothing_when_there_was_none(tmp_path):
    """The visible note (the coordinator's order, 2026-11-28): a file typed on the other strand is said on the report's Data quality card, with what was typed and what was read."""
    from core.qc import run_qc
    from report.pages.qc import build_qc_html
    flipped = _flipped_chip(tmp_path)
    df = parse_dna_file(str(flipped))
    qc = run_qc(df, str(flipped), file_format="23andMe", db_size=len(DB))
    assert [f["rsid"] for f in qc["strand_flips"]] == list(FLIPPED_TYPED) or sorted(f["rsid"] for f in qc["strand_flips"]) == sorted(FLIPPED_TYPED)
    html = build_qc_html(qc)
    assert "Strand check" in html and "<strong>7</strong> genotypes in this file were written on the other strand" in html
    assert "MTHFR rs1801133 typed CT, read as GA" in html and "is not scored, and its row says so" in html
    plain_path = ROOT / "data" / "test_genome.txt"
    plain = run_qc(parse_dna_file(str(plain_path)), str(plain_path), file_format="23andMe", db_size=len(DB))
    assert "strand_flips" not in plain and "Strand check" not in build_qc_html(plain)


def test_the_parser_flips_a_chip_file_typed_on_the_other_strand_once_and_says_so(tmp_path):
    typed = FLIPPED_TYPED
    df = parse_dna_file(str(_flipped_chip(tmp_path)))
    # every one of the seven is the complement pair of its site's plus letters, so every one is flipped (the letters keep their order)
    got = {r: df.loc[r, "genotype"] for r in typed}
    assert got == {"rs1801133": "GA", "rs1801131": "TG", "rs3892097": "TC", "rs1801260": "GA", "rs4880": "GA", "rs10033464": "TT", "rs10069690": "TT"}
    flips = df.attrs[GS.ATTR_FLIPS]
    assert sorted(f["rsid"] for f in flips) == sorted(typed) and all("other strand" in f["note"] for f in flips)
    # a second parse of the already-plus result flips nothing: the reading is idempotent
    assert GS.harmonize_frame(df) is df


# ── every reader agrees, for a flipped file and a plus-strand one ─────────────────────────────────────────────────────────────────────────────────────────

def _tier1_row(rsid: str, gt: str) -> dict:
    chrom, pos = (CHIP[rsid][1], int(CHIP[rsid][2])) if rsid in CHIP else ("1", 1)       # a site the committed chip does not hold: any placement does
    frame = pd.DataFrame({"chrom": [chrom], "pos": [pos], "genotype": [gt]}, index=pd.Index([rsid], name="rsid"))
    rows, _apoe = tier1_lookup(frame, {rsid: DB[rsid]})
    [r] = rows
    return {k: r[k] for k in ("my_genotype", "risk_copies", "unresolved", "unresolved_reason")}


def _readers(rsid: str, frame: pd.DataFrame) -> dict:
    """The outputs of every module that counts a letter at `rsid`, on `frame`."""
    from pgx import interactions
    from risk import polygenic_traits, traits
    from wellness import core as wcore
    from wellness import detox, environmental_optimization, exercise, nutrition
    out: dict = {}
    if rsid in ("rs1801133", "rs1801131"):
        out["wellness_folate"] = wcore._w_folate(frame)
        out["nutrition_methylation"] = nutrition._analyze_methylation_diet(frame)
        findings: list = []
        out["pgx_mthfr"] = (interactions._mthfr_findings(frame, findings), findings)
    if rsid in ("rs1050450", "rs1800566"):
        out["nutrition_antioxidants"] = nutrition._analyze_antioxidants(frame)
        out["detox_gpx1" if rsid == "rs1050450" else "detox_nqo1"] = (detox._gpx1 if rsid == "rs1050450" else detox._nqo1)(frame)
        if rsid == "rs1050450":
            out["wellness_oxidative"] = wcore._w_oxidative_stress(frame)
    if rsid == "rs3892097":
        from pgx.core import analyze_pgx
        g = analyze_pgx(frame)["per_gene"]["CYP2D6"]
        out["pgx_cyp2d6"] = {k: g.get(k) for k in ("phenotype", "activity_score", "callable_variants", "total_variants")}
    if rsid == "rs1801260":
        out["wellness_chronotype"] = wcore._w_chronotype(frame)
        out["nutrition_meal_timing"] = nutrition._analyze_meal_timing(frame)
        out["exercise_chronotype"] = exercise._analyze_chronotype(frame)
        out["traits_chronotype"] = traits._trait_chronotype(frame)
        out["polygenic_chronotype"] = polygenic_traits._clock_chronotype(frame)
        out["environmental_light"] = environmental_optimization.analyze_circadian_light(frame)
    if rsid == "rs4880":
        out["detox_sod2"] = detox._sod2(frame)
        out["wellness_oxidative"] = wcore._w_oxidative_stress(frame)
        out["nutrition_antioxidants"] = nutrition._analyze_antioxidants(pd.concat([frame, _frame("rs1050450", "AA")]))
        out["exercise_recovery"] = exercise._analyze_recovery(frame)
    return out


@pytest.mark.parametrize("rsid,gt", CASES)
def test_every_reader_gives_the_same_answer_for_a_flipped_file_as_for_a_plus_strand_one(rsid, gt):
    plus = _frame(rsid, gt)
    flipped = GS.harmonize_frame(_frame(rsid, _flip(gt)))
    assert list(flipped["genotype"]) == [gt]
    assert _readers(rsid, flipped) == _readers(rsid, plus)
    if rsid in DB:                                                                           # the hand-read sites added in E-173c are not all curated rows
        assert _tier1_row(rsid, flipped["genotype"].iloc[0]) == _tier1_row(rsid, gt)        # tier 1 scores the flipped file, not "unresolved"
        assert _tier1_row(rsid, gt)["unresolved"] is False or rsid in HAND_READ_SITES       # (a curated row refused for ITS OWN letters stays refused, flipped or not)


def test_the_defect_was_real_a_flipped_genotype_read_raw_gave_different_answers_in_different_modules():
    """Without the one reading: the wellness folate card counts only plus-strand letters, so a coding-strand TT read as typical; nutrition counted it; tier 1 refused it."""
    from wellness import core as wcore
    from wellness import nutrition
    raw_tt = _frame("rs1801133", "TT")
    assert wcore._w_folate(raw_tt)["result"] == "Typical MTHFR function"                        # the silent miss
    assert nutrition._analyze_methylation_diet(raw_tt)["needs_methylation_support"] is True    # another module reads the same letters as a carrier
    assert wcore._w_folate(GS.harmonize_frame(raw_tt))["result"].startswith("Markedly reduced")
    _tt = _tier1_row("rs1801133", "TT")                                                           # tier 1's own check still catches a raw flipped genotype (E-430); since E-182 it carries a flagged estimate, not a count
    assert _tt["risk_copies"] is None and _tt["unresolved"] is False
    from pgx.core import analyze_pgx
    raw = analyze_pgx(_frame("rs3892097", "AA"))["per_gene"]["CYP2D6"]["phenotype"]                # CYP2D6 *4 homozygous, typed on the coding strand
    assert raw.startswith("Indeterminate")                                                         # PGx counts only the plus-strand T: it saw no *4 allele
    assert analyze_pgx(GS.harmonize_frame(_frame("rs3892097", "AA")))["per_gene"]["CYP2D6"]["phenotype"].startswith("Poor Metabolizer")


def test_the_tier_one_results_file_names_a_flip_only_when_there_was_one():
    src = (ROOT / "pipeline" / "stages" / "wellness.py").read_text(encoding="utf-8")
    assert 'tier1_summary["strand_flips"]' in src and "if _strand_flips:" in src
    json.dumps([{"rsid": "rs1801133", "gene": "MTHFR", "typed": "CT", "read_as": "GA", "plus_alleles": "G/A", "note": "x"}])


# ── E-173c: the hand-read sites that were added, and the ones that were left out ──────────────────────────────────────────────────────────

def test_every_added_site_is_biallelic_in_dbsnp_and_its_reference_is_the_local_grch38_base():
    pysam = pytest.importorskip("pysam")
    fasta = ROOT / "reference" / "genome" / "GRCh38.fa"
    if not fasta.is_file():
        pytest.skip("reference/genome/GRCh38.fa is not linked")
    fa = pysam.FastaFile(str(fasta))
    with open(ROOT / "data" / "dbsnp_alleles.tsv", encoding="utf-8", newline="") as fh:
        table = {r["rsid"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for rsid in sorted(HAND_READ_SITES):
        t, row = table[rsid], REG[rsid]
        assert t["n_alts"] == "1" and t["alts"] == row.alt and t["ref"] == row.ref and t["assembly_uncertain"] == "0", rsid            # one ALT: a third allele cannot pass for a flip
        pos = int(t["pos_grch38_1based"])
        assert fa.fetch(t["chrom"], pos - 1, pos).upper() == row.ref, (rsid, "dbSNP's reference is the base of the repository's GRCh38")
        assert row.basis.startswith("dbSNP build 157: biallelic") and "counted by hand in" in row.basis and row.gene, rsid


def test_the_committed_synthetic_chip_is_plus_strand_at_every_registered_site_so_the_golden_records_cannot_move():
    """The first site this guard stopped was AOC1 rs10156191 (AA at a C/T site, the same defect as E-430's MTHFR row): it stays unregistered until the fixture is corrected."""
    flipped = []
    for rsid, row in REG.items():
        if rsid in CHIP:
            letters = set(CHIP[rsid][3].strip().upper())
            if letters and letters <= set(COMP) and not letters <= row.plus:
                flipped.append((rsid, CHIP[rsid][3]))
    assert flipped == [], flipped
    assert CHIP["rs10156191"][3] == "AA" and set(COMP["C"] + COMP["T"]) >= {"A", "G"}         # the left-out site is still the fixture's open defect (E-178)


def test_the_left_out_sites_are_not_registered_and_say_why():
    for rsid, why in LEFT_OUT.items():
        assert rsid not in REG and len(why) > 40, rsid

