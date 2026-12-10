# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Per-ALT intent at multiallelic sites, and what "correct" was hiding.

WHY THIS EXISTS. The reconciliation audit classed 724 assertions CORRECT, but
467 of them are at MULTIALLELIC sites where the only evidence was that the
stored letter is *a* registered ALT. Since 432 of 643 resolved sites are
multiallelic and dbSNP's ALT set is a union of all submissions -- 236 of 651
sites list all three other bases -- that evidence is nearly worthless.

Two confirmed defects had been sitting in exactly that state: rs17879961
stores the allele for p.Ile157Ser under a label reading CHEK2 I157T, and
rs1061472 stores the one for p.Lys832Thr under K832R. Both are registered
ALTs, so every membership and orientation check passed.

WHAT THE RESOLVER LEARNED THE HARD WAY. Its first run reported six mismatches;
four were its own false positives, and both causes are now guarded:

  * **Indel anchors are not comparable.** dbSNP anchors rs113993960 at
    TCTT>T while the curated panel uses ATCT>A one base to the left. Same
    biological event, different letters -- so an (rsid, alt) string join
    manufactured three mismatches for a correctly stored F508del.
  * **A benign record establishes no intent.** rs1051730 is a nicotine-
    dependence GWAS tag whose sole ClinVar record is a BENIGN synonymous
    p.Tyr215=. Treating it as the intended ALT made the genuinely stored
    allele look wrong.

The two survivors are real, and both are minus-strand PGx genes storing the
CODING allele where a plus-strand genomic allele is required.
"""
from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent.parent
TABLE = ROOT / "data" / "multiallelic_intent.tsv"
TOOL = ROOT / "tools" / "builders" / "resolve_multiallelic_intent.py"

needs_table = pytest.mark.skipif(not TABLE.exists(),
                                 reason="intent table not generated")


def _rows():
    with open(TABLE, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def _live():
    return [r for r in _rows() if r["field"] != "normal_allele"]


@needs_table
def test_intent_status_and_identity_status_agree():
    """The two columns must never disagree: a confirmed intent is a verified
    identity, an unknown intent is at best partial."""
    # INTENT_NOT_APPLICABLE covers REF-axis fields (`normal_allele`), where
    # no ALT target is being asked about. It maps to PARTIAL, never VERIFIED:
    # the field being irrelevant to intent does not make the row's identity
    # established.
    expect = {"INTENT_CONFIRMED": "IDENTITY_VERIFIED",
              "INTENT_MISMATCH": "IDENTITY_CONFLICT",
              "INTENT_UNKNOWN": "IDENTITY_PARTIAL",
              "INTENT_NOT_APPLICABLE": "IDENTITY_PARTIAL"}
    for r in _rows():
        assert r["identity_status"] == expect[r["intent_status"]], r["rsid"]


@needs_table
def test_unknown_intent_never_reaches_identity_verified():
    """The whole point. A registered ALT at a multiallelic site is not the
    RIGHT ALT, and must not be rounded up."""
    for r in _rows():
        if r["intent_status"] == "INTENT_UNKNOWN":
            assert r["identity_status"] != "IDENTITY_VERIFIED", r["rsid"]
            assert "fail closed" in r["recommended_action"], r["rsid"]


# Only these two bases identify an ALT strongly enough for HIGH confidence.
# Both work by matching the row's OWN nomenclature against a per-ALT record --
# a protein change or a coding change. Neither consults pathogenicity, because
# PGx relevance and pathogenicity are independent axes and ClinVar records
# them separately: TPMT's coding record is "Benign/Likely benign" while its
# star-allele record is "drug response".
STRONG_INTENT_BASES = {"clinvar_per_alt_protein_name",
                       "coding_change_named_by_row"}


@needs_table
def test_high_confidence_requires_nomenclature_matched_per_alt_evidence():
    for r in _rows():
        if r["confidence"] == "HIGH":
            assert r["intent_basis"] in STRONG_INTENT_BASES, (
                r["rsid"], r["intent_basis"])
            # A REF-axis field has its intended_alt cleared deliberately:
            # nothing was being asked of it, so naming a target would imply a
            # comparison that never happened.
            if r["intent_status"] != "INTENT_NOT_APPLICABLE":
                assert r["intended_alt"], r["rsid"]
        if not r["intent_basis"]:
            assert r["confidence"] == "LOW", r["rsid"]


@needs_table
def test_no_intent_basis_is_derived_from_pathogenicity():
    """A guard on the guard. An earlier version refused benign-only ClinVar
    records as intent evidence, which nearly suppressed both real PGx defects:
    TPMT survived only on a trailing "other" token and CYP2D6 only on "drug
    response". A star allele classed purely "Benign" would have been dropped.
    """
    for r in _rows():
        b = r["intent_basis"] or ""
        for banned in ("benign", "pathogenic"):
            assert banned not in b.lower(), (
                f"{r['rsid']}: intent basis {b!r} keys on pathogenicity, which "
                f"is independent of which ALT a row means")


@needs_table
def test_indel_sites_are_never_resolved_by_comparing_alt_strings():
    """The F508del false positive. Equivalent left-alignments do not share a
    REF anchor, so their ALT letters differ for the same event.

    Comparing the strings is still never how an indel row resolves. Since lane
    B's phase 3 a row can resolve a different way -- the stored allele laid
    against the named ClinVar ALT is the same edit, or a bare DEL/INS names the
    one ALT of that direction and the rsID's own coordinate backs it (pinned in
    test_indel_intent_evidence.py) -- and a row neither can place keeps the
    incomparability reason."""
    rows = [r for r in _rows() if r["rsid"] == "rs113993960"]
    assert rows, "expected the CFTR F508del rows to be present"
    alt_axis = [r for r in rows if r["field"] != "normal_allele"]
    assert alt_axis, "expected ALT-axis CFTR rows"
    for r in rows:
        assert r["intent_status"] != "INTENT_MISMATCH", (
            "an indel was judged by comparing ALT strings across anchors")
    for r in alt_axis:
        # The REF-axis row short-circuits before the indel rule, so only the
        # ALT-axis rows carry a reason at all.
        assert r["intent_basis"] in ("indel_site_alt_strings_not_comparable",
                                     "clinvar_indel_same_event",
                                     "clinvar_indel_type_unique_alt"), (
            r["field"], r["intent_basis"])


@needs_table
def test_a_benign_only_record_does_not_establish_intent():
    """rs1051730's only ClinVar record is a benign synonymous change; it
    cannot name the intended allele of a GWAS risk row."""
    rows = [r for r in _rows() if r["rsid"] == "rs1051730"]
    assert rows
    for r in rows:
        assert r["intent_status"] != "INTENT_MISMATCH", r


@needs_table
def test_the_two_confirmed_pgx_strand_errors_are_repaired():
    """Both are minus-strand genes that used to store the CODING allele 'A'.
    'A' is a registered ALT at both sites, so membership checks passed -- the
    same invisible failure mode as Factor V Leiden. The rows now store the
    plus-strand T (2026-09-26 strand sweep), and the resolver must confirm
    the intent rather than report a mismatch."""
    rows = {(r["rsid"], r["field"]): r for r in _live()}
    for rsid, gene in (("rs1800460", "TPMT"), ("rs3892097", "CYP2D6")):
        r = rows.get((rsid, "risk_allele"))
        assert r is not None, rsid
        assert r["gene"] == gene
        assert r["stored_allele"] == "T", (
            f"{rsid}: plus-strand ALT for a coding G>A on a minus-strand gene "
            f"is T")
        assert r["intended_alt"] == "T"
        assert r["intent_status"] == "INTENT_CONFIRMED", rsid
        assert r["identity_status"] == "IDENTITY_VERIFIED"


@needs_table
def test_no_other_live_mismatch_is_claimed():
    """Guards against the resolver regaining its false positives. If a new
    mismatch appears it must be adjudicated, not absorbed. The two previously
    adjudicated mismatches (rs1800460, rs3892097) were strand errors and are
    repaired, so none remain."""
    mism = {r["rsid"] for r in _live() if r["intent_status"] == "INTENT_MISMATCH"}
    assert mism == set(), (
        f"unadjudicated live INTENT_MISMATCH rows: {sorted(mism)}")


@needs_table
def test_priority_orders_clinical_consequence_before_trait_interest():
    live = _live()
    carrier = [r for r in live if r["finding_class"] == "CARRIER"]
    scores = [r for r in live if r["finding_class"] == "RISK_SCORE"]
    if carrier and scores:
        assert min(int(r["priority"]) for r in carrier) < \
               min(int(r["priority"]) for r in scores)


@needs_table
def test_the_resolver_is_reproducible(tmp_path):
    """Regenerating reproduces the committed table byte for byte. The rerun
    writes into `tmp_path`, so the suite never rewrites the tracked file, and
    bytes are compared because `read_text` would hide a line-ending change."""
    out = tmp_path / TABLE.name
    r = subprocess.run([sys.executable, str(TOOL), "--out", str(out)],
                       cwd=str(ROOT), capture_output=True, text=True)
    assert r.returncode == 0, r.stderr[-800:]
    assert out.read_bytes() == TABLE.read_bytes(), \
        "regeneration is not byte-identical"


# ── the adjudicated six, and why each lands where it does ───────────────────
#
# The resolver's first two versions each invented defects. Every case below is
# pinned so neither failure mode can return.

@needs_table
def test_cyp2c19_star2_is_not_declared_a_defect():
    """The second validator-created false positive, and the subtler one.

    CYP2C19 *2 is canonically c.681G>A, so the stored 'A' is CORRECT. But
    ClinVar attaches "drug response" to the T allele (c.681G>T) and labels the
    real *2 record "Likely benign; other" -- so a sole-pharmacogenomic-
    assertion rule declared a correct row wrong. A star allele's defining
    coding change is external knowledge that neither the row name nor a
    per-ALT join supplies, so where two ALTs are documented intent is
    genuinely unresolved.
    """
    rows = {(r["rsid"], r["field"]): r for r in _live()}
    r = rows.get(("rs4244285", "risk_allele"))
    assert r is not None
    assert r["intent_status"] == "INTENT_UNKNOWN"
    assert r["identity_status"] == "IDENTITY_PARTIAL"
    assert r["intent_basis"].startswith("star_allele_definition_not_derivable")
    assert r["stored_allele"] == "A"


@needs_table
def test_a_bare_tag_row_declares_no_molecular_intent():
    """rs1051730 names no coding or protein change, so no sibling record can
    be assumed to be the one it means."""
    rows = {(r["rsid"], r["field"]): r for r in _live()}
    r = rows.get(("rs1051730", "risk_allele"))
    assert r is not None
    assert r["intent_status"] == "INTENT_UNKNOWN"
    assert r["intent_basis"] == "no_evidence_for_none_named_row"


@needs_table
def test_the_two_pgx_defects_carry_the_evidence_that_identified_them():
    """Intent for a star allele comes from nomenclature or a PGx assertion --
    never from pathogenicity. TPMT's own name spells out its coding change,
    which is the strongest available evidence."""
    rows = {(r["rsid"], r["field"]): r for r in _live()}
    t = rows[("rs1800460", "risk_allele")]
    assert t["intent_basis"] == "coding_change_named_by_row"
    assert t["confidence"] == "HIGH"
    c = rows[("rs3892097", "risk_allele")]
    assert c["intent_basis"] == "sole_documented_pharmacogenomic_alt"


@needs_table
def test_absence_of_evidence_is_low_confidence_not_medium():
    """A 'no evidence' note is not partial evidence. An earlier version set a
    basis string for every row, which silently promoted 268 unresolved rows to
    MEDIUM."""
    for r in _rows():
        if (not r["intent_basis"]
                or r["intent_basis"].startswith(("no_evidence_for_",
                                                 "indel_site_",
                                                 "star_allele_definition"))):
            assert r["confidence"] == "LOW", (r["rsid"], r["intent_basis"])


# ── generalized synthetic cases, independent of the shipped data ────────────

def test_equivalent_indels_with_different_anchors_are_not_a_mismatch():
    """The CFTR class, stated generally: two valid left-alignments of one
    deletion share no REF anchor, so their ALT letters differ."""
    from core.identity_verify import PairFinding, Truth, verify
    # dbSNP anchors at TCTT>T; a curated table uses ATCT>A one base left.
    truth = Truth("7", 117_559_591, "TCTT", ("T",), site_is_indel=True)
    v = verify("A", truth, stored_ref="ATCT", rare_pathogenic=True)
    # It must not be reported as a sibling or strand error. An indel target
    # stored as a multi-base allele cannot be letter-compared at all.
    assert v.finding is not PairFinding.SIBLING_ALT_ERROR
    assert v.finding is not PairFinding.STRAND_REPRESENTATION
    assert not v.may_produce_clinical_finding      # partial, not a false pass


def test_a_benign_sibling_alt_does_not_establish_intent():
    """The CHRNA3 class. Pathogenicity is not an identity axis: a benign
    sibling neither proves nor disproves which ALT a row means."""
    from tools.resolve_multiallelic_intent import name_demands
    assert name_demands("rs1051730 (nicotine dependence)") == "none"
    assert name_demands("*4 (poor metabolizer)") == "star"
    assert name_demands("*3B (G460A)") == "star"
    assert name_demands("I157T") == "protein"
    assert name_demands("c.1846G>A") == "coding"


def test_a_minus_strand_coding_allele_is_detected_as_a_strand_error():
    """The TPMT / CYP2D6 class. Both store the coding allele where a
    plus-strand genomic allele is required, and both stored letters ARE
    registered ALTs -- so only pair reasoning catches it."""
    from core.identity_verify import PairFinding, Truth, verify
    # coding G>A on a minus-strand gene => plus-strand C>T
    truth = Truth("6", 18_138_997, "C", ("A", "G", "T"), intended_alt="T")
    v = verify("A", truth, stored_ref="G", rare_pathogenic=True)
    assert v.finding is PairFinding.STRAND_REPRESENTATION
    assert v.suggested_alt == "T"
    assert not v.may_produce_clinical_finding
    # and with only the ALT available it must still refuse, even though the
    # diagnosis degrades to a sibling error
    v2 = verify("A", truth, rare_pathogenic=True)
    assert not v2.may_produce_clinical_finding
    assert v2.suggested_alt == "T"


def test_coding_nomenclature_matching_requires_position_and_both_bases():
    """Guards against a loose match picking a different substitution."""
    from tools.resolve_multiallelic_intent import coding_matches_name
    assert coding_matches_name("*3B (G460A)", "c.460G>A")
    assert not coding_matches_name("*3B (G460A)", "c.460G>T")   # wrong alt
    assert not coding_matches_name("*3B (G460A)", "c.461G>A")   # wrong position
    assert not coding_matches_name("*3B (G460A)", "c.460C>A")   # wrong ref
    assert not coding_matches_name("*4 (poor metabolizer)", "c.460G>A")


def test_a_synonymous_name_cannot_impersonate_a_missense_target():
    """THE FALSE-NEGATIVE THIS CAUSED, which is the dangerous direction.

    ATP7B rs76151636 has two documented ALTs:
        A -> c.3207C>T, p.His1069=,   synonymous, Likely benign
        T -> c.3207C>A, p.His1069Gln, PATHOGENIC  (Wilson disease)
    Stripping non-alphanumerics turned the synonymous name `H1069=` into
    `H1069`, which substring-matches the row's label `H1069Q`. The resolver
    then accepted the benign sibling as the intended allele and declared a
    genuinely wrong stored allele CORRECT -- a validator-created false
    negative on a pathogenic variant.

    Two properties fix it and both are asserted: `=` survives normalization as
    a distinct token, and matching is exact-token rather than containment.
    """
    from tools.resolve_multiallelic_intent import _label_tokens, _norm
    syn, mis = _norm("H1069="), _norm("H1069Q")
    assert syn != mis
    assert syn not in mis, "prefix collision between synonymous and missense"
    assert syn not in _label_tokens("H1069Q")
    assert mis in _label_tokens("H1069Q")
    # the same protection for any codon
    assert _norm("P227=") not in _label_tokens("P227L")
    assert _norm("V726A") in _label_tokens("V726A (CFTR)")


def test_exact_token_matching_rejects_prefix_lookalikes():
    """A label naming residue 157 must not match a record for residue 1570."""
    from tools.resolve_multiallelic_intent import _label_tokens, _norm
    assert _norm("I157T") in _label_tokens("CHEK2 I157T")
    assert _norm("I157T") not in _label_tokens("CHEK2 I1570T")
    assert _norm("R46L") not in _label_tokens("PCSK9 R461L")


@needs_table
def test_ref_axis_fields_are_not_judged_on_the_alt_axis():
    """`normal_allele` holds the reference base, not a target ALT. Comparing
    it against `intended_alt` manufactured 15 spurious mismatches -- CYP2C9
    *3's risk_allele is correctly 'C' while its normal_allele 'A' was reported
    as a mismatch against that very 'C'."""
    for r in _rows():
        if r["field"] == "normal_allele":
            assert r["intent_status"] == "INTENT_NOT_APPLICABLE", r["rsid"]
            assert r["identity_status"] != "IDENTITY_CONFLICT", r["rsid"]
            assert not r["intended_alt"], r["rsid"]


@needs_table
def test_dpyd_star2a_is_stored_correctly_and_not_flagged():
    """rs3918290 stores T, and ClinVar's T record is c.1905+1G>A = *2A, drug
    response. It is unresolvable here only because a second ALT (c.1905+1G>C)
    is also documented -- a conservative unknown, never a defect claim."""
    rows = [r for r in _rows() if r["rsid"] == "rs3918290"]
    assert rows
    for r in rows:
        assert r["intent_status"] != "INTENT_MISMATCH", (
            "DPYD *2A is stored correctly and must not be reported as a defect")
