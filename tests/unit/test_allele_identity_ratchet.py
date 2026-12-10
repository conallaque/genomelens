# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The live allele-identity audit is a ratchet: it may shrink, never grow.

WHAT THIS IS NOT. It is not the identity-phase stop condition. That is
`test_curated_source_coverage.test_stop_condition_no_clinical_curated_source_bypasses_validation`,
which is INTENTIONALLY RED and stays red: four clinically consequential
curated sources covering 741 variants still route through no identity gate.
This file does not close that and must not be mistaken for closing it.

WHAT IT IS. `core/allele_audit.py` compares every stored allele assertion
against the committed GRCh38/dbSNP table and runs offline. It was
TOOL_ONLY -- nothing in the test suite or production consulted it -- so the
numbers below could drift in either direction unobserved. They are now
pinned.

THE MEASURED STATE, and the distinction that matters most. 195 stored
alleles equal the GRCh38 reference base. That is NOT 195 defects:

  * 151 are COMMON_GWAS, where a risk allele equal to REF is legitimate --
    the risk-associated allele can be the major allele, and a
    homozygous-reference person genuinely carries two copies of it;
  *   2 are RARE_PATHOGENIC (MLH1 rs63750449, BTD rs80338686), where it is
    a real error -- and both already store the `UNRESOLVED` sentinel, which
    `risk.carrier._dose_and_reason` refuses;
  *  44 are UNCERTAIN, where the audit itself cannot adjudicate. Of those,
    25 report at `moderate` significance through the real
    `analyze.tier1_lookup` on a homozygous-reference genome, with no
    refusal and no flag.

Those 25 are the open exposure. They are NOT refused here, deliberately:
several -- PPARG Pro12Ala, MC1R, LEPR Q223R -- are
common variants where the reference base plausibly IS the risk allele (SLC45A2
rs16891982 was listed here until 2026-11-29: its risk letter was the reference
because the row was written the way the transcript reads, ledger E-182), and
refusing them would delete legitimate findings to close a metric.
"""
from __future__ import annotations

import collections
import csv
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
RECON = ROOT / "data" / "allele_reconciliation.tsv"

#: Counts measured 2026-09-22 against the committed dbSNP table. These are
#: a CEILING. A fix lowers them; anything that raises one has introduced a
#: stored-allele assertion the authority contradicts.
#:
#: RESET 2026-09-26 by the plus-strand repair (research/strand_repair_
#: 2026-09-26.md). WRONG_ORIENTATION 115->47, SIBLING_ALT 9->4 (8 after the
#: indel routing), NOT_A_REGISTERED_ALLELE 244->218 and MULTIALLELIC_
#: UNVERIFIED 366->346 fell, and are pinned at the new level. Three rose,
#: and each rise is the repair, not a regression:
#:   ALLELE_EQUALS_REF 195->231: 40 tier-1 rows now carry their plus-strand
#:     risk allele, which is the GRCh38 reference base. Every one is a low or
#:     moderate common allele (none high significance, none Hereditary
#:     Conditions); the triage split below still requires RARE_PATHOGENIC <= 2.
#:   SOURCE_DISAGREEMENT 26->29: the registry keeps coding-strand
#:     ancestral/derived labels for 13 rsids (read strand-aware by risk_dose).
#:   critical 203->235: the sum of the above.
CEILING = {
    # +1 round 9 (P4): ADH1B rs1229984's intended His48 allele is the GRCh38
    # REF (a genuine reference block is His/His), so its normal allele is
    # the non-reference Arg (NOT_A_REGISTERED_ALLELE +1, critical +1 too).
    # +1 2026-10-06: IRF6 rs642961. The associated allele for orofacial clefts
    # is A (Rahimov 2008; GWAS Catalog), and A is the GRCh38 reference base.
    # Adjudicated, not waved through: the row was UNRESOLVED and reported
    # "untested", and its dosage now goes through the orientation-aware
    # accessor (`risk.carrier._dose_and_reason`), so a reference-equal effect
    # allele cannot be read from an ALT count.
    # -2 2026-10-11: FADS1 rs174547. Registry `derived` and snp_database
    # `risk_allele` held T, the GRCh38 reference base, so a homozygous-reference
    # genome scored two copies; the slow-conversion allele is the minor C
    # (Wang 2021, PMID 33331250). Both now hold C, and the snp_database
    # `normal_allele` holds the reference T (NOT_A_REGISTERED_ALLELE -1).
    # +6 2026-11-27, ledger E-166: 22 snp_database rows named as the risk allele the allele that LOWERS the row's own trait (the GWAS Catalog's largest study for it says so; the evidence per row is in
    # each row's `provenance_note`) and were swapped. 14 of them now carry the allele that IS the GRCh38 reference base (the common allele that raises the trait: ALLELE_EQUALS_REF +14) and 8 no longer do
    # (-8), a net +6; NOT_A_REGISTERED_ALLELE rises 218->223 and the critical count 235->241 with it, the same way the 2026-10-11 FADS1 repair moved them the other way. Every one of the 14 is a low or
    # moderate common GWAS tag (none high significance, none Hereditary Conditions); the triage split below still requires RARE_PATHOGENIC <= 2 and UNCERTAIN <= 45. MULTIALLELIC_UNVERIFIED fell 346->341.
    # +1 2026-11-27, ledger E-167: GLUL rs10911021 named the protective T as the risk allele (Qi 2013's risk allele, frequency 0.68, is the common C); swapped, the risk allele C IS the GRCh38 reference base (a moderate,
    # common GWAS tag in Cardiovascular, not Hereditary Conditions). NOT_A_REGISTERED_ALLELE rises 223->224 and the critical count 241->242 with it, as in E-166 above.
    # -2 the same day, E-167 (second part): rs6905288 (blood pressure, named G) and rs2284665 (macular degeneration, named G) named the allele that LOWERS their trait, and that allele was the GRCh38 reference base; swapped, each names
    # an ALT (the reverse of the E-166 rows above). NOT_A_REGISTERED_ALLELE 224->222 and the critical count 242->240 with them; MULTIALLELIC_UNVERIFIED rises 341->342 because both ALTs sit at multiallelic sites whose intent is unknown.
    # -7 2026-11-29, ledger E-182: seven rows at genes on the minus strand (TP53 rs1042522, CYP1B1 rs1056836, SLC45A2 rs16891982, DRD2 rs1801028, NR3C1 rs41423247, PTGS2 rs20417, TAS2R38 rs713598) stored the transcript's letters,
    # so the stored risk letter was the plus-strand reference and the stored normal letter its complement; each now holds the plus-strand letters (risk a registered ALT, normal the reference). ALLELE_EQUALS_REF 236->229,
    # WRONG_ORIENTATION 44->37 and the critical count 240->233 fall with them; MULTIALLELIC_UNVERIFIED rises 345->350 (five of the seven sit at multiallelic sites whose per-ALT intent no table settles, as the E-166 swaps did) and
    # SOURCE_DISAGREEMENT 30->32 (the registry keeps the transcript's letters, under a plus-strand header, for NR3C1 and CYP1B1: ledger E-183, not changed here).
    # -1 2026-11-30, the project's retirements (ledger E-184 and E-187): COMT rs1799976, BRCA2 rs28897743, ovarian rs10491378 and HTT rs362331 left the curated table with their findings; HTT's risk letter was the
    # reference (ALLELE_EQUALS_REF 229->228). With them WRONG_ORIENTATION 37->34, NOT_A_REGISTERED_ALLELE 222->221, MULTIALLELIC_UNVERIFIED 350->347 and the critical count 233->232.
    # +1 2026-11-30, ledger E-185 (the project's re-curation): NBPF3's row moved from rs6584433 (an NRG3 variant) to rs4654748, the vitamin B6 locus its words describe; its risk letter is
    # the allele Tanaka 2009 (PMID 19303062) prints as lowering B6, C, which is the plus-strand reference (a low-significance Wellness row, not Hereditary Conditions), so ALLELE_EQUALS_REF 228->229 and
    # the critical count 232->233. ESR1 rs9342590, CLOCK rs10925130, LIN28B rs9536614 and CDKN2A rs187429064 were retired with it: WRONG_ORIENTATION 34->33, NOT_A_REGISTERED_ALLELE 221->215.
    "ALLELE_EQUALS_REF": 228,   # -1 2026-11-30, P1.1b: four mis-keyed rows retired, SLC26A4 and ABCC9 re-keyed, SLC6A2 rs36017 letters corrected;      # -1 2026-11-30, P1.1c (the project's decisions): NR3C2 rs2070951 complemented from its source paper to risk C, no longer the reference;     # +1 2026-11-30, P1.1 (E-188): SRD5A2 rs523349 complemented to risk G, the plus-strand reference (Leu89, a Testosterone & Hormones row)
    "SIBLING_ALT": 2,   # -2 2026-11-30, P1.1b: four mis-keyed rows retired, SLC26A4 and ABCC9 re-keyed, SLC6A2 rs36017 letters corrected;
    # -3 2026-11-29, ledger E-179: ATP7B rs76151636, GDF5 rs143383 and CYP21A2 rs6467 stored their normal letter as the complement of the plus-strand reference (the coding-strand letter of a gene on the minus strand, or of
    # a splice variant read the other way); each now holds the plus-strand reference, so three WRONG_ORIENTATION findings are gone (47->44). The risk letters of GDF5 (T->A) and CYP21A2 (A->G) moved to other registered ALTs of
    # their multiallelic sites, so ALLELE_EQUALS_REF, NOT_A_REGISTERED_ALLELE, MULTIALLELIC_UNVERIFIED and the critical count do not move.
    "WRONG_ORIENTATION": 23,   # -7 2026-11-30, P1.1b: four mis-keyed rows retired, SLC26A4 and ABCC9 re-keyed, SLC6A2 rs36017 letters corrected;        # -4 2026-11-30, P1.1c: rs763035 retired (two), NR3C2 rs2070951 now normal G (the reference), GC rs7041 now normal C (the site's other allele, not T);       # +1 2026-11-30, P1.1 (E-188): SRD5A2 rs523349 normal C is the complement of the reference G (the row's other allele, a registered ALT);       # -3 2026-11-30, the three E-179 rows the author retired (E-184); -1 E-185 (above)
    "NOT_A_REGISTERED_ALLELE": 215,   # -1 2026-11-30, P1.1b: four mis-keyed rows retired, SLC26A4 and ABCC9 re-keyed, SLC6A2 rs36017 letters corrected;    # +1 2026-11-30, P1.1c: the author chose A (Asp416, the plus-strand reference) for GC rs7041, so its normal C is the site's other allele where the audit's normal-is-reference contract wants A;   # -1 2026-11-30, HTT rs362331 retired (E-187); -6 E-185 (above)
    # +1 2026-10-06: IRF6 rs642961. The carrier table's effect allele (A, the
    # reference base) cannot equal carrier_coordinates' ALT (G) by
    # construction; the entry is adjudicated in
    # `risk.carrier.ADJUDICATED_REFERENCE_RISK_ALLELES`.
    "SOURCE_DISAGREEMENT": 30,   # -2 2026-11-30, P1.1b: four mis-keyed rows retired, SLC26A4 and ABCC9 re-keyed, SLC6A2 rs36017 letters corrected;
    # +3 2026-11-28, ledger E-174: the two MSUD founder rows (BCKDHA c.1312T>A rs137852870, two registered ALTs, and BCKDHB c.548G>C rs79761867, three) each add a carrier and a carrier_coordinates finding at a multiallelic
    # site; net of the retired BCKDHA row's findings (E-422) the count rises 342->345. Both are INTENT_CONFIRMED in data/multiallelic_intent.tsv (ClinVar per-ALT protein names p.Tyr438Asn and p.Arg183Pro, HIGH).
    "MULTIALLELIC_UNVERIFIED": 346,   # -1 2026-11-30, P1.1b: four mis-keyed rows retired, SLC26A4 and ABCC9 re-keyed, SLC6A2 rs36017 letters corrected;    # -3 2026-11-30, the three E-179 rows the author retired (E-184)
    "UNRESOLVED_IN_DBSNP": 14,
    # Indel rows this audit cannot adjudicate by base identity. Previously
    # these were judged by their SPELLING: a multi-base indel allele (T>TG)
    # fell through unchecked, while a left-aligned deletion whose ALT is the
    # single anchor base (ACT>A) entered the substitution path and was
    # wrongly reported NOT_A_REGISTERED_ALLELE. Routing on the row instead of
    # the string lowered NOT_A_REGISTERED_ALLELE 244->240, SIBLING_ALT 9->8,
    # MULTIALLELIC_UNVERIFIED 366->365 and critical 204->203. This ceiling
    # counts the remaining blind spot so it cannot quietly grow.
    "INDEL_REPRESENTATION_NOT_COMPARED": 8,
}
CRITICAL_CEILING = 230   # -4 2026-11-30, P1.1b (above); +1 2026-11-30, P1.1 (E-188), SRD5A2 rs523349 complemented (risk = reference); -1 2026-11-30, the project's retirements (E-184, E-187); +1 the same day, NBPF3 re-keyed (E-185); -2 2026-10-11, the FADS1 rs174547 rows above; +6 2026-11-27, the E-166 swaps above; +1 the same day, E-167 (GLUL, a moderate Cardiovascular row); -3 E-167 (second part, above); -7 2026-11-29, E-182 (above)


@pytest.fixture(scope="module")
def findings():
    import core.allele_audit as aa
    return aa.audit()


def test_the_audit_runs_offline_from_committed_data(findings):
    """If it needed a network or an uncommitted artifact it could not be a
    gate at all, and every number below would be unverifiable."""
    assert findings, "vacuous: the audit produced no findings"
    import core.allele_audit as aa
    assert aa.DBSNP_TABLE.exists(), "the ground-truth table is not committed"
    assert len(aa.load_truth()) > 500


@pytest.mark.parametrize("kind", sorted(CEILING))
def test_no_finding_class_grows(findings, kind):
    got = collections.Counter(f.kind for f in findings)[kind]
    assert got <= CEILING[kind], (
        f"{kind} rose from {CEILING[kind]} to {got}: a stored allele "
        f"assertion now contradicts the GRCh38/dbSNP authority where it "
        f"did not before")


def test_the_critical_count_does_not_grow(findings):
    import core.allele_audit as aa
    got = len(aa.critical(findings))
    assert got <= CRITICAL_CEILING, (
        f"critical identity findings rose from {CRITICAL_CEILING} to {got}")


def test_the_two_rare_pathogenic_ref_rows_stay_sentinel_guarded():
    """The only two REF_AS_PATHOGENIC rows the audit triages as real errors.

    Both are hereditary-disease targets -- MLH1 (Lynch syndrome) and BTD
    (biotinidase deficiency) -- where counting the reference base would
    report an unremarkable genome as affected. The guard is that the stored
    value is a sentinel the dose function refuses, so this asserts the
    sentinel AND the refusal.
    """
    import pandas as pd

    import risk.carrier as rc
    from risk.carrier import CARRIER_VARIANTS

    by_rsid = {r["rsid"]: r for r in CARRIER_VARIANTS}
    for rsid, ref in (("rs63750449", "A"), ("rs80338686", "C")):
        entry = by_rsid.get(rsid)
        if entry is None:
            pytest.skip(f"{rsid} left the carrier panel")
        assert str(entry["pathogenic_allele"]).upper() == "UNRESOLVED", (
            f"{rsid}: stored allele is {entry['pathogenic_allele']!r}; the "
            f"audit triages this row RARE_PATHOGENIC with the stored allele "
            f"equal to REF, so a base here counts a hom-reference genome as "
            f"affected")
        df = pd.DataFrame({"genotype": [ref * 2]}, index=[rsid])
        df.attrs["build"] = "grch38"
        dose, why = rc._dose_and_reason(df, rsid, str(entry["pathogenic_allele"]))
        assert dose is None, f"{rsid}: hom-reference scored {dose} copies"
        assert why != "called"


def test_the_uncertain_ref_rows_are_counted_and_do_not_grow():
    """44 rows the audit cannot adjudicate. Counted rather than refused --
    refusing would delete common variants where the reference base
    plausibly IS the risk allele."""
    rows = list(csv.DictReader(RECON.open(), delimiter="\t"))
    unc = [r for r in rows
           if "REF_AS_PATHOGENIC" in (r["defect_class"] or "")
           and (r["triage_population"] or "").upper() == "UNCERTAIN"]
    # 44 -> 45 (42 -> 43 rsids) with the 2026-09-26 plus-strand repair; the
    # four the repair flagged for source-study review are rs1042026 ADH1C,
    # rs20541 IL13, rs4880 SOD2 and rs6166 FSHR.
    assert len(unc) <= 41, (   # +1 2026-11-30, P1.1 (E-188): SRD5A2 rs523349
        f"unadjudicated REF-equals-allele rows rose to {len(unc)}")
    assert len({r["rsid"] for r in unc}) <= 39       # 44 rows and 42 rsids before 2026-11-29; E-182 corrected TP53, SLC45A2, DRD2 and CYP1B1's table row (its registry row stays: E-183)


def test_the_triage_split_is_recorded_not_assumed():
    """The split is the whole reason this is not a 195-defect alarm, so it
    is asserted rather than left in a comment."""
    rows = [r for r in csv.DictReader(RECON.open(), delimiter="\t")
            if "REF_AS_PATHOGENIC" in (r["defect_class"] or "")]
    split = collections.Counter(r["triage_population"] for r in rows)
    assert split["COMMON_GWAS"] >= 150, (
        "most REF-equals-allele rows are legitimate common tags; if that "
        "stops being true the ceiling above is the wrong shape")
    assert split["RARE_PATHOGENIC"] <= 2
    assert split["UNCERTAIN"] <= 41   # +1 2026-11-30, P1.1 (E-188)


# ── indel rows must be routed by the row, not by the spelling ─────────────
def test_a_left_aligned_deletion_is_not_judged_as_a_substitution():
    """The anchor base of a left-aligned deletion is one character, which is
    indistinguishable from a SNV allele by length alone.

    BRCA1 185delAG is stored ACT>A (left-aligned minimal VCF) and appears in
    dbSNP as CTCT>CT (SPDI). One two-base deletion, two spellings, neither
    wrong. Routing on `len(alt) == 1` sent it down the substitution path and
    reported a correct row as NOT_A_REGISTERED_ALLELE -- while a multi-base
    indel allele like T>TG fell through the same branch unchecked. Indels
    were being judged by their spelling.
    """
    import core.allele_audit as aa
    stored = [aa.StoredAllele("rs80357914", "carrier_coordinates", "alt", "A",
                              "BRCA1", {"ref": "ACT", "chrom": "17",
                                        "pos": 43124027})]
    truth = {"rs80357914": aa.Truth("rs80357914", "17", 43124028, "CTCT",
                                    ("CT", "CTCTCT"))}
    kinds = [f.kind for f in aa.audit(stored, truth)]
    assert kinds == ["INDEL_REPRESENTATION_NOT_COMPARED"], kinds
    assert "NOT_A_REGISTERED_ALLELE" not in kinds, (
        "a correctly-stored indel must not be reported as contradicting dbSNP "
        "merely because the two sources spell it differently")


def test_the_indel_finding_says_unverified_rather_than_verified():
    """An audit that cannot adjudicate a row must say so. Silently skipping
    it -- the old behavior for multi-base indel alleles -- lets a reader
    assume the row passed."""
    import core.allele_audit as aa
    stored = [aa.StoredAllele("rs80357914", "carrier_coordinates", "alt", "A",
                              "BRCA1", {"ref": "ACT"})]
    truth = {"rs80357914": aa.Truth("rs80357914", "17", 43124028, "CTCT",
                                    ("CT",))}
    f = aa.audit(stored, truth)
    assert len(f) == 1, "the row must produce a finding, not be skipped"
    assert "NOT verified" in f[0].detail
    assert f[0] not in aa.critical(f), (
        "unverified is a gap to close, not an allele known to be wrong")


def test_a_genuine_substitution_error_is_still_caught():
    """Vacuity guard: the indel branch must not swallow real SNV findings.

    Two same-length alleles are a substitution however they are spelled, so
    they must keep reaching the base-identity checks. Stored T against
    dbSNP G>A is the complement of the ALT -- a strand error, the failure
    mode that makes real carriers score zero copies.
    """
    import core.allele_audit as aa
    stored = [aa.StoredAllele("rs1800562", "carrier_coordinates", "alt", "T",
                              "HFE", {"ref": "G"})]
    truth = {"rs1800562": aa.Truth("rs1800562", "6", 26092913, "G", ("A",))}
    kinds = [f.kind for f in aa.audit(stored, truth)]
    assert kinds == ["WRONG_ORIENTATION"], kinds
    assert "INDEL" not in kinds[0], "a substitution must not route as an indel"
