# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Blood Type Inference — ABO + Rh(D)
==================================

Predicts ABO phenotype (A / B / AB / O — including the hidden recessive-O
allele carried by A/B/AB individuals) and Rh(D) status from a consumer-chip
SNP file. Also reports secretor status via FUT2 (rs601338), which routinely accompanies
a full blood-type work-up.

Bombay phenotype (hh) is NOT screened. It is medically the most important
thing this module could report -- a Bombay individual types as O and will
react to O blood -- and that is precisely why it is not claimed on evidence
this pipeline lacks: the FUT1 variants that cause it are rare,
population-specific, and not represented on the loci read here. A blood-typing
card remains the definitive test, and this module does not substitute for it.

Method
------
**ABO.** The ABO gene (chr9:136,131,052–136,150,605 in GRCh37) has three
functionally distinct alleles, A (A1/A2 sub-alleles), B, and O. O is the
recessive loss-of-function allele — a single-base frameshift deletion in
exon 6 (rs8176719 delG) that truncates the glycosyltransferase. A and B are
distinguished by four missense SNPs in exon 7, of which **rs8176746** and
**rs8176747** are the strongest and most reliably typed on consumer chips.

  rs8176719 (frameshift):  D (deletion) = O allele   ·   I (insertion / G) = A or B allele
  rs8176746:               G             = A backbone ·   T                 = B backbone
  rs8176747:               C             = A backbone ·   G                 = B backbone

Because O is recessive, an A/O genotype presents phenotypically as A, and
similarly for B/O. Full O phenotype requires D/D (homozygous deletion).

**Rh(D).** ~85% of Europeans are Rh-positive; the ~15% Rh-negative phenotype
in Europeans is caused almost entirely by *deletion of the whole RHD gene*
(chr1:25,598,884–25,657,682). A homozygous RHD-deletion individual has no
RHD DNA at all — meaning consumer-chip probes at RHD-internal positions can't
hybridise and return no-calls. So the most reliable inference on a chip
lacking dedicated tag SNPs is the **RHD call-rate** across the gene body:
a high call rate (say, ≥80%) is strong evidence RHD is present on at least
one chromosome, i.e. Rh-positive.

A dedicated RHD/RHCE tag SNP would be preferred over the coverage inference,
but THE TAG PANEL IS CURRENTLY EMPTY: every marker it held has been withdrawn,
two for storing alleles that do not exist at their own registry coordinate and
one for an uncited polarity. The withdrawal note above `_RHD_TAG_SNPS` is the
full account. The coverage inference is an ARRAY heuristic and is not applied
to sequencing input -- see `analyze_rhd` -- so Rh status is reported from an
array and is honestly declined on a sequencing callset until a marker whose
orientation and polarity have been verified is added back.

Educational, not clinical. A $5 blood-typing card at any clinic or Red Cross
drive is the definitive test — critical before any transfusion or during
pregnancy.
"""

from __future__ import annotations

import logging

import pandas as pd

logger = logging.getLogger(__name__)

# ── ABO ────────────────────────────────────────────────────────────────────

_ABO_MARKERS = {
    "rs8176719": {"O": "D", "notO": "I",
                  "note": "Exon-6 frameshift delG — recessive O allele"},
    "rs8176746": {"A": "G", "B": "T",
                  "note": "Exon-7 missense (Leu266Met) — A vs B backbone"},
    "rs8176747": {"A": "C", "B": "G",
                  "note": "Exon-7 missense (Gly268Ala) — A vs B backbone"},
    # rs7853989 and rs8176743 are A/B additional tags; kept for evidence display
    "rs7853989": {"A": "G", "B": "C", "note": "A/B tag SNP"},
}


def _gt(snps_df: pd.DataFrame, rsid: str) -> str | None:
    """Allele string for `rsid`, block-aware.

    Delegates to `core.locus_resolution.resolve_locus`, which resolves the
    gVCF reference-block form and synthesizes the allele string from the
    CANONICAL GRCh38 reference base -- never from this module's own idea of
    which allele is "normal", which is the assumption that produced false
    "affected" calls. The string exists only in the returned observation and
    is never written back into the frame. Multi-base reference alleles
    (indels) resolve to NO_CALL and return None: a reference block speaks
    only about the variants the caller was asked to emit, so it cannot
    exclude a deletion at that position.
    """
    from core.locus_resolution import resolve_locus
    if snps_df is None:
        return None
    # NO `rsid in index` GUARD: on a variant-only WGS VCF a hom-reference
    # locus has no row, and only the resolver may say whether a callable
    # region mask or reference block establishes it.
    if rsid in snps_df.index and snps_df.index.duplicated().any():
        snps_df = snps_df[~snps_df.index.duplicated(keep="first")]
    return resolve_locus(snps_df, rsid).genotype


def _obs(snps_df, rsid: str):
    """The typed observation for a locus, not just its allele string.

    An allele string cannot express a length change, so the O-determinant --
    an insertion -- has `genotype is None` even when the locus is perfectly
    well resolved and its ALT dosage is known. Reading only `.genotype` is why
    ABO declined to type on whole-genome input.
    """
    from core.locus_resolution import resolve_locus
    if snps_df is None:
        return None
    # NO `rsid in index` GUARD: on a variant-only WGS VCF a hom-reference
    # locus has no row, and only the resolver may say whether a callable
    # region mask or reference block establishes it.
    if rsid in snps_df.index and snps_df.index.duplicated().any():
        snps_df = snps_df[~snps_df.index.duplicated(keep="first")]
    obs = resolve_locus(snps_df, rsid)
    # Preserve the contract: no row and no evidence is None, not an
    # observation object, so callers that test `is None` keep declining.
    return None if obs.state == "missing" else obs


#: Copies of the O allele implied by an ALT dosage at rs8176719.
#:
#: POLARITY, ESTABLISHED AND COUNTERINTUITIVE. On GRCh38 the REFERENCE allele
#: is the O (deleted) form and the ALT insertion restores the functional A/B
#: reading frame. The primary assembly carries c.261del: reverse-complemented,
#: the genome is missing one G relative to NM_020469.3, which GenBank notes
#: represents ABO*A1.01. ClinVar's O-allele record (VCV000017735) has no
#: placement on NC_000009.12 at all -- only on a FIX patch -- precisely because
#: the primary assembly already is the deleted allele. Allele frequency
#: corroborates independently: reference 65.6% (1000G) against global group O
#: of roughly 63-65%.
#:
#: DIRECT CONFIRMATION FROM THE CANONICAL REPRESENTATION, 2026-09-13. The
#: argument above was circumstantial -- frequency agreement and an absent
#: ClinVar placement are both consistent with the inverse. dbSNP's own
#: refsnp record for rs8176719 settles it without inference:
#:
#:     genomic  NC_000009.12:133257521::     reference, nothing deleted or
#:                                           inserted
#:     genomic  NC_000009.12:133257521::C    alternate, inserts one C
#:     transcript  NM_001424372.1:c.261=     reference
#:     transcript  NM_001424372.1:c.261dup   alternate
#:
#: THE ALTERNATE IS A DUPLICATION, NOT A DELETION. That is the whole proof.
#: If the reference were the functional allele, the O allele would have to
#: be spelled as a deletion from it -- c.261del. dbSNP spells the variant as
#: a dup, which means the REFERENCE IS THE SHORTER SEQUENCE: it is the state
#: missing the base that the alternate restores. The classic O allele is
#: c.261delG relative to the functional allele, so the reference is the
#: c.261del state, and the reference is O.
#:
#: The minus-strand transform is consistent and is what links the two rows:
#: ABO is on the minus strand (dbSNP reports orientation: minus), so
#: inserting a C on the forward genomic strand IS duplicating a G in
#: transcript orientation.
#:
#: GenomeLens's own registry row matches the SPDI exactly -- chr9:133257521,
#: REF '' , ALT 'C' -- so the observation this pipeline produces is the one
#: the proof is about, not a re-representation of it.
#:
#: WHAT THE POLARITY PROVES, AND WHAT IT DOES NOT. The invariant is about
#: ONE event -- presence or absence of the G at c.261 -- and nothing more:
#:
#:     ALT dosage  = copies of the c.261-G-PRESENT state
#:     ploidy - dosage = copies of the COMMON O1 c.261 DELETION
#:
#:     dose 0 -> 2 copies of the common O1 deletion
#:     dose 1 -> 1 common O1 deletion + 1 c.261-G-containing allele
#:     dose 2 -> 0 copies of the common O1 deletion
#:
#: DOSE 2 DOES NOT MEAN "NO O ALLELE". Recognized O alleles retain the G at
#: c.261 and are not detectable here at all: O2 is defined by c.802G>A
#: (p.G268R, rs41302905) on an otherwise A-like exon 7 backbone, and O3
#: likewise retains c.261 G. This panel does not type rs41302905, so an O2
#: allele presents at this locus exactly as an A or B allele does. Calling
#: dose 2 "A/A, A/B or B/B" would misreport an O2 carrier as group A or B,
#: and the error is invisible because the output looks like an ordinary
#: result. See `_UNTYPED_O_DISCRIMINATORS`.
#:
#: Reading the polarity the other way inverts every blood type; reading its
#: SCOPE too broadly misreports a smaller but real group of people.
_ABO_DIPLOID = 2

#: O-defining variants outside the c.261 event that this panel types only when the file resolves them (rs41302905 since 2026-10-14, when its
#: coordinate was added: a result that reads it drops it from `untyped_o_discriminators`).
#: Declared so the limitation is a value the code can consult rather than a
#: caveat someone remembers to write.
_UNTYPED_O_DISCRIMINATORS = {
    "rs41302905": ("ABO*O.02 (O2), c.802G>A p.G268R, exon 7. Retains G at "
                   "c.261, so it is indistinguishable from A or B on this "
                   "panel."),
}

#: True when a c.261-G-present result cannot exclude a non-O1 O allele.
#: Always true while `_UNTYPED_O_DISCRIMINATORS` is non-empty.
_NON_O1_O_ALLELES_EXCLUDED = not _UNTYPED_O_DISCRIMINATORS

#: The only `phenotype` strings that name ONE blood group. Everything else this
#: module can return -- "A or O", "A, B, or AB", "AB (rare)", "inconclusive" --
#: is a statement about what could not be narrowed, and must not be reduced to
#: a letter for the combined "A+"-style group string.
_DEFINITE_ABO = {"A", "B", "AB", "O"}


def _gap_reason(snps_df, rsid: str) -> str:
    """Say WHY a locus produced nothing, in terms true of THIS assay.

    The previous wording was "not on chip" unconditionally. On a whole-genome
    callset that is simply false, and it hid the real reason: rs8176719 is a
    single-base frameshift deletion, and a gVCF reference block asserts only
    that the caller emitted nothing in its span. It cannot exclude an indel, so the
    O-allele determinant is genuinely unresolvable from a block-compressed
    file however deeply that file was sequenced. That is a different fact from
    "the array had no probe here", and a reader deciding whether to order a
    confirmatory test needs the difference.
    """
    from core import assay as _assay
    from core.rsid_coordinates import lookup

    coord = lookup(rsid)
    present = snps_df is not None and rsid in getattr(snps_df, "index", ())
    is_wgs = _assay.assay_of(snps_df) == _assay.WGS

    if coord is None:
        return (f"no canonical GRCh38 coordinate is registered for {rsid}, so "
                f"it cannot be resolved from a reference block")
    # AN INSERTION'S REF IS THE EMPTY STRING, WHICH IS FALSY. Guarding on
    # `coord.ref and len(...) != 1` therefore skipped the exact locus this
    # branch exists for: rs8176719 is stored REF='' / ALT='C', so the test
    # fell through and the caller reported a generic "cannot interpret"
    # instead of the real, actionable reason. Classify the variant rather
    # than measuring the length of a string that may be empty.
    from core.callable_regions import classify_registry_variant, VC_SNV
    vclass = classify_registry_variant(coord.ref, coord.alt)
    if vclass != VC_SNV:
        return (f"this locus is an {vclass}; neither a reference block nor a "
                "confident-region definition yields an allele string for a "
                "length change, so the O-allele determinant carries "
                "zero-copies evidence rather than a genotype")
    if not present:
        return _assay.not_covered(snps_df)
    return (_assay.not_interpretable(snps_df) if is_wgs
            else "genotype present but not interpretable")


def _o2_copies(snps_df) -> int | None:
    """Copies of ABO*O.02 (rs41302905 plus-strand T), or None when the locus does not resolve. Oriented by the canonical reference base."""
    try:
        from core.locus_resolution import allele_dose
        d = allele_dose(snps_df, "rs41302905", "T")
    except Exception as exc:
        logger.warning("reading the ABO*O.02 dose at rs41302905 failed (%s: %s); "
                       "the O.02 copy count is left unresolved", type(exc).__name__, exc)
        return None
    if not getattr(d, "callable", False) or d.dose is None or not 0 <= int(d.dose) <= _ABO_DIPLOID:
        return None
    return int(d.dose)


def analyze_abo(snps_df: pd.DataFrame) -> dict:
    """Predict ABO phenotype and genotype from consumer-chip SNPs.

    Returns a dict with keys: available, phenotype ('A' | 'B' | 'AB' | 'O' |
    'inconclusive'), genotype (e.g. 'A/O', 'A/A', 'A/B', 'O/O'), confidence,
    carries_hidden_O (bool), evidence (list of {rsid, gt, interpretation})."""
    ev: list[dict] = []

    o_gt = _gt(snps_df, "rs8176719")   # Frameshift: D = O, I = A/B
    a_b_calls: list[str] = []          # 'A' or 'B' per non-O allele evidence

    def _record(rsid, interp):
        ev.append({"rsid": rsid, "gt": _gt(snps_df, rsid) or "—",
                   "interpretation": interp})

    # ── O determinant ────
    if o_gt is None:
        # NO ALLELE STRING IS NOT NO EVIDENCE. This locus is an insertion, so a
        # two-character genotype cannot represent it; the evidence lives in the
        # ALT dosage. Consuming it here is what lets whole-genome input type
        # ABO at all, and the polarity note on _ABO_DIPLOID is what keeps the
        # answer the right way round.
        _o_obs = _obs(snps_df, "rs8176719")
        _dose = getattr(_o_obs, "dosage", None) if _o_obs is not None else None
        _src = str(getattr(_o_obs, "source", "") or "")
        # GATE ON THE EVIDENCE, NOT ON `source_state`. That property reports
        # NO_CALL here for a precise but misleading reason: there is no allele
        # STRING. An indel never has one. The row is nonetheless an explicit
        # variant record carrying a real ALT dosage, which is exactly the
        # evidence this locus is read from.
        #
        # What must still be excluded is a reference BLOCK, which asserts
        # nothing about an indel, and an unreconciled marker row, which records
        # that a record existed and could not be interpreted.
        # One rule with panel coverage (core.locus_resolution.explicit_dosage_evidence): the file's own record or a chip's, or a block of a caller documented to
        # exclude indels in its blocks, which at adequate depth IS evidence of zero insertion copies.
        from core.locus_resolution import explicit_dosage_evidence
        _explicit = explicit_dosage_evidence(_o_obs)
        if (_dose is not None and _explicit
                and 0 <= int(_dose) <= _ABO_DIPLOID):
            n_deletion = _ABO_DIPLOID - int(_dose)
            _record("rs8176719",
                    f"{int(_dose)} functional (non-O) allele(s) by dosage "
                    f"→ {n_deletion} O allele(s)")
        else:
            _record("rs8176719",
                    f"O-allele frameshift undetermined: "
                    f"{_gap_reason(snps_df, 'rs8176719')}")
            n_deletion = None
    else:
        # DI-family notation: I = insertion (has G, non-O); D = deletion (O)
        # or GG/DG/DD-style on some chips.
        gt = o_gt.replace("--", "").replace("N", "")
        if len(gt) < 2:
            n_deletion = None
        else:
            # ONLY A SPELLING THAT CAN EXPRESS THE DELETION MAY BE READ FOR
            # IT. rs8176719 is a single-base frameshift deletion. A call
            # spelled in bases cannot say whether the deletion is present, and
            # defaulting such a call to zero copies types an O/O person as A
            # or B -- a transfusion-adjacent claim from a locus that was never
            # resolved. Anything outside the D/I and G/- conventions declines.
            if "-" in o_gt:
                n_deletion = o_gt.count("-")
            elif set(gt) <= {"D", "I"}:
                n_deletion = gt.count("D")
            else:
                n_deletion = None
        _record("rs8176719", f"{gt} → {n_deletion} O-deletion allele(s)"
                              if n_deletion is not None else f"{gt} → uncertain")

    # ── A vs B backbone SNPs ────
    for rsid, info in _ABO_MARKERS.items():
        if rsid == "rs8176719":
            continue
        gt = _gt(snps_df, rsid)
        if not gt:
            _record(rsid, _gap_reason(snps_df, rsid))
            continue
        a_al = info.get("A")
        b_al = info.get("B")
        n_a = gt.count(a_al) if a_al else 0
        n_b = gt.count(b_al) if b_al else 0
        interp = f"{gt} → {n_a}× A-backbone / {n_b}× B-backbone"
        _record(rsid, interp)
        if n_a and not n_b:
            a_b_calls.append("A")
        elif n_b and not n_a:
            a_b_calls.append("B")
        elif n_a and n_b:
            a_b_calls.append("AB_evidence")

    # ── Assemble the call ────
    phenotype = "inconclusive"
    genotype = "unknown"
    confidence = "low"
    carries_hidden_O = False
    limiting_extra = ""

    if n_deletion == 2:
        # Homozygous O → phenotype O regardless of A/B tags
        phenotype = "O"
        genotype = "O/O"
        confidence = "high"
    elif n_deletion is None:
        # No O info. The backbone SNPs still say A or B -- but WITHOUT THE O
        # DETERMINANT THAT IS NOT ENOUGH TO NAME A PHENOTYPE, because of one
        # fact about how the O1 allele arose.
        #
        # O1 SITS ON AN A BACKBONE. The common O allele is the A1 sequence with
        # the c.261 G deleted; rs8176746 and rs8176747 are unchanged by that
        # deletion. So an O/O person reads "A backbone, no B" at every locus
        # this panel types, EXACTLY as an A/A or A/O person does. The three
        # backbone SNPs cannot tell group A from group O at all -- separating
        # them is the entire job of rs8176719.
        #
        # This branch used to answer "A (probably)" at MODERATE confidence for
        # that state. Conditioning on "no B allele seen", European allele
        # frequencies put roughly half the people in it at O/O (O ~0.63 against
        # A ~0.27, so P(O/O) is near the same size as P(A/A) + P(A/O)). A
        # coin flip reported as "A (probably)" is a confident wrong answer for
        # about half its readers, and group O reading as group A is the wrong
        # direction to be wrong in on transfusion-adjacent output.
        #
        # THIS IS THE ABO HALF OF THE ARRAY/SEQUENCING DIVERGENCE. On a chip
        # rs8176719 is typed directly and none of this is reached. On a
        # whole-genome callset the determinant is an indel that neither a
        # reference block nor the current ingestion reconciles, so EVERY
        # genotype -- O/O, A/A, A/O alike -- lands here, and all three used to
        # print "A (probably)".
        if a_b_calls and set(a_b_calls) == {"A"}:
            phenotype = "A or O"
            genotype = "A/? — O/O not excluded"
            confidence = "low"
        elif a_b_calls and set(a_b_calls) == {"B"}:
            phenotype = "B or O"
            genotype = "B/? — O/O not excluded"
            confidence = "low"
        elif "AB_evidence" in a_b_calls:
            phenotype = "AB (probably)"
            genotype = "A/B"
            confidence = "moderate"
    else:
        # We know O-deletion dose. Combine with A/B info.
        has_A = any(c == "A" for c in a_b_calls)
        has_B = any(c == "B" for c in a_b_calls)
        both = "AB_evidence" in a_b_calls or (has_A and has_B)

        if n_deletion == 0:
            # NEITHER ALLELE CARRIES THE COMMON O1 DELETION. That is all this
            # locus establishes. It is NOT the same as "neither allele is O":
            # O2 (c.802G>A, rs41302905) and O3 retain the G at c.261 and are
            # untyped here, so an O2 allele is invisible at this locus and
            # presents exactly as A or B. The predicted PHENOTYPE is still
            # the most likely one, but the genotype claim is narrowed and the
            # confidence is capped, because a high-confidence "A/A" would
            # misreport an A/O2 person and the output would look ordinary.
            # PHRASED AS A LIMITATION, NOT AS AN ABSENCE. The wellness
            # absence ratchet flagged an earlier draft that opened with the
            # deletion being absent, and it was right to: that clause reads
            # as reassurance on a page rendered straight to HTML. The point
            # of the sentence is what this panel cannot exclude, so it leads
            # with that instead.
            _o2 = (" O alleles that retain c.261 G (O2, O3) are not typed by "
                   "this panel, so they are not excluded here.")
            if both:
                phenotype = "AB"
                genotype = "A/B"
                confidence = "high"
            elif has_A and not has_B:
                phenotype = "A"
                genotype = "A/A or A/(non-O1 O)"
                confidence = "moderate"
                limiting_extra = _o2
            elif has_B and not has_A:
                phenotype = "B"
                genotype = "B/B or B/(non-O1 O)"
                confidence = "moderate"
                limiting_extra = _o2
            else:
                phenotype = "A, B, or AB"
                genotype = "?/?"
                confidence = "low"
        elif n_deletion == 1:
            carries_hidden_O = True
            # One non-O + one O. THE O1 DELETION SITS ON AN A BACKBONE (see the
            # n_deletion-is-None branch), so the O allele itself reads "A" at
            # every backbone SNP. A heterozygous backbone with one deletion is
            # therefore the O on the A backbone plus a B allele: B/O, group B.
            # It used to print "AB (rare)" -- impossible with an O allele
            # present, and it is the common B/O state, not a rare one.
            # Found on a public DRAGEN gVCF (1000 Genomes HG00096, 2026-10-12).
            het = [c for c in a_b_calls if c == "AB_evidence"]
            if het and len(het) == len(a_b_calls):
                phenotype = "B"
                genotype = "B/O"
                confidence = "high"
            elif both:
                # backbone SNPs disagree with each other (some heterozygous,
                # some homozygous): a recombinant or an untyped allele
                phenotype = "A or B"
                genotype = "?/O (backbone SNPs disagree)"
                confidence = "low"
            elif has_A and not has_B:
                phenotype = "A"
                genotype = "A/O"
                confidence = "high"
            elif has_B and not has_A:
                # a homozygous B backbone with one O1 deletion puts the
                # deletion on a B backbone, which is uncommon; group B either way
                phenotype = "B"
                genotype = "B/O (O deletion on a B backbone: uncommon)"
                confidence = "moderate"
            else:
                phenotype = "A or B"
                genotype = "?/O"
                confidence = "moderate"

    # ── ABO*O.02 (c.802G>A, rs41302905), when the file can read it ────
    # ABO is on the minus strand: c.802A (the O2 allele) is plus-strand T at chr9:133,255,929 (GRCh38 REF C). Read only when the locus resolves
    # (an explicit call, or a reference block at depth for a single-base site); otherwise the O2 caveat above stands exactly as before.
    # O2 sits on an A-like backbone, so its backbone SNPs read "A".
    o2 = _o2_copies(snps_df)
    untyped = dict(_UNTYPED_O_DISCRIMINATORS)
    if o2 is not None:
        untyped.pop("rs41302905", None)
        ev.append({"rsid": "rs41302905", "gt": _gt(snps_df, "rs41302905") or "reference block",
                   "interpretation": f"{o2} copy(ies) of the O2 allele (c.802A; plus-strand T)"})
        if n_deletion is not None and n_deletion + o2 > _ABO_DIPLOID:
            phenotype, genotype, confidence = "inconclusive", "O1 and O2 counts exceed two alleles", "low"
            limiting_extra = " The O1 deletion and O2 counts are inconsistent (more than two O alleles)."
        elif n_deletion is not None and n_deletion + o2 == _ABO_DIPLOID and o2 > 0:
            phenotype, confidence, carries_hidden_O = "O", "high", True
            genotype = "O2/O2" if o2 == 2 else "O1/O2"
            limiting_extra = ""
        elif n_deletion == 0 and o2 == 1:
            carries_hidden_O = True
            het = [c for c in a_b_calls if c == "AB_evidence"]
            if het and len(het) == len(a_b_calls):
                phenotype, genotype, confidence = "B", "B/O2", "moderate"
            elif a_b_calls and set(a_b_calls) == {"A"}:
                phenotype, genotype, confidence = "A", "A/O2", "moderate"
            else:
                phenotype, genotype, confidence = "A or B", "?/O2", "low"
            limiting_extra = " O3 and other rare O alleles that retain c.261 G are not typed by this panel."
        elif n_deletion == 0 and o2 == 0 and limiting_extra:
            # O2 is now excluded; only the rare O3-type alleles remain untyped
            limiting_extra = " O3 and other rare O alleles that retain c.261 G are not typed by this panel (O2 is typed here, at rs41302905, and was read as 0 copies)."

    limiting = limiting_extra
    if n_deletion is None:
        limiting = ("the O-allele determinant (rs8176719) could not be "
                    "resolved, so an A or B call cannot be separated from "
                    "A/O or B/O and a full O phenotype cannot be excluded: "
                    + _gap_reason(snps_df, "rs8176719"))

    return {
        "available": bool(phenotype != "inconclusive" or ev),
        "phenotype": phenotype,
        "genotype": genotype,
        "confidence": confidence,
        "confidence_limited_by": limiting,
        "carries_hidden_O": carries_hidden_O,
        # NAMED FOR WHAT IT COUNTS. `o_allele_dose` read as "number of O
        # alleles", which this locus cannot establish -- O2 and O3 retain
        # c.261 G and are untyped. The canonical key says what is measured.
        "common_o1_deletion_copies": n_deletion,
        "o_allele_dose": n_deletion,
        "non_o1_o_alleles_excluded": _NON_O1_O_ALLELES_EXCLUDED,
        "untyped_o_discriminators": untyped,
        "o2_copies": o2,
        "evidence": ev,
        "estimate": _o_estimate(snps_df, n_deletion),
    }


#: the flag an estimated ABO reading carries (the project's rule of 2026-11-29: estimate, don't refuse)
ESTIMATE_FLAG = "estimated: site not read"


def _o_estimate(snps_df, n_deletion) -> dict | None:
    """The Estimated reading when a whole-genome file is silent at rs8176719, so the O-allele count was not read (P1, 2026-12-02; the coordinator, under the project's rule).

    The reference genome carries the O (deleted) form at this site, so a caller writes the site only for someone who carries the functional insertion: a silent site is
    most likely O/O, which is the expected value this returns, labeled Estimated. It may also mean the site was not covered, which a variant-only file cannot show, so the site is never counted as read (coverage stays 3 of 4) and
    the measured call above is unchanged. A record the file wrote and could not be read (a marker row), a chip, or a site already typed gives no estimate."""
    from core import assay as _assay
    from core import provenance_labels as PL
    if n_deletion is not None or snps_df is None or "rs8176719" in getattr(snps_df, "index", ()):
        return None
    wgs = _assay.assay_of(snps_df) == _assay.WGS or bool((getattr(snps_df, "attrs", {}) or {}).get("variant_only_callset"))   # assay_of never raises
    if not wgs:
        return None
    return {"phenotype": "O", "genotype": "O/O", "common_o1_deletion_copies": 2, "label": PL.ESTIMATED, "flag": ESTIMATE_FLAG,
            "basis": ("Estimated, not read: this whole-genome file is silent at rs8176719. The reference genome carries the O deletion here, so a caller writes the site only "
                      "where a person carries the functional (non-O) insertion; a silent site is therefore most likely O/O, the expected value shown. The site may instead be uncovered, which this file cannot "
                      "show, so it is not counted as read; an attached alignment (--bam) or a gVCF from a caller that excludes indels in its reference blocks settles it.")}


# ── Rh(D) ──────────────────────────────────────────────────────────────────
#
# The Rh-negative phenotype in Europeans is caused ~99% by full RHD gene
# deletion; East Asian and African Rh-negatives may involve different genetic
# mechanisms (RHD*Ψ pseudogene, RHD-CE-D hybrids), so this inference is most
# reliable for European-ancestry samples.

# TWO MARKERS WERE REMOVED FROM THIS TABLE, AND WHY.
#
# rs2280330 was listed as an "RHD region tag SNP". The canonical GRCh38
# coordinate registry places it at chr11:45,918,090. RHD and RHCE are at
# chr1:25.2-25.7 Mb. It is on a different chromosome from the gene it was
# said to tag, so every genotype it contributed was evidence about an
# unrelated locus being counted toward an Rh call.
#
# rs660 has no entry in the coordinate registry at all, so it can never be
# resolved from a reference block and was silently absent on every WGS
# callset while appearing in the table as though it were being read.
#
# THE THREE THAT REMAINED ARE NOW ALSO WITHDRAWN, AND THIS IS THE DEFECT THAT
# FORCED IT. Their chromosome and position survived the earlier audit -- all
# three really are in the chr1 RHD/RHCE span -- so the registry check passed.
# Their ALLELES were never checked against the same registry, and two of the
# three were spelled in an orientation that does not exist at their own
# coordinate:
#
#     rs676785  panel said T/C   ·  registry says chr1:25408711 REF=G ALT=A
#     rs586178  panel said T/C   ·  registry says chr1:25420739 REF=G ALT=A,C
#
# T/C is the reverse complement of A/G, i.e. the MINUS-strand spelling of a
# plus-strand G/A site. Genotypes reaching this module are plus-strand (a
# 23andMe export, a VCF, or an allele string `resolve_locus` synthesizes from
# the plus-strand reference base), so `gt.count("T")` at those two loci is
# structurally zero for every human being. Both markers could therefore only
# ever contribute evidence on the Rh-POSITIVE side, whatever the genome said.
#
# WHY THE CONSEQUENCE WAS A WRONG ANSWER RATHER THAN A MISSING ONE. The old
# decision rule was `n_neg_tags >= 2` with a bare `else: Rh-positive`. With two
# of three tags unable to reach the negative side, `n_neg_tags` could never
# reach 2, so the tag branch was a CONSTANT FUNCTION returning
# "Rh-positive (Rh+)" at "moderate" confidence -- verified exhaustively over
# every plus-strand genotype combination at the three loci. And because a
# non-empty `tag_hits` took priority over the coverage inference, the branch
# that could not produce a negative also SUPPRESSED the one that could.
#
# THIS IS WHY BLOOD TYPE WAS RIGHT ON A CHIP AND WRONG ON WHOLE-GENOME INPUT.
# None of these three markers is on a consumer array, so `tag_hits` was empty
# there and Rh fell through to the probe-call-rate inference, which works. On a
# 30x callset every registry position resolves -- from an explicit record or
# from a reference block -- so all three tags reported, the constant branch
# took over, and a homozygous RHD-deletion genome (`rs590787` G/G, the single
# strongest Rh-negative observation this panel had) was reported Rh-POSITIVE.
#
# rs590787 IS WITHDRAWN TOO, AND NOT FOR A SPELLING ERROR. Its A/G pair is
# coherent at chr1:25303452 (REF=A, ALT=C,G), so it alone could still be read.
# It is withdrawn because its POLARITY is unverifiable here: which allele tags
# the RHD deletion is asserted by this table and by nothing else. The marker is
# absent from `data/dbsnp_alleles.tsv`, the offline ground truth
# `core/allele_audit.py` audits against, and the registry flags the site
# "multiallelic: several ALT alleles" -- so even the choice of G over C is an
# uncited pick between registered siblings, which is `allele_audit`'s
# SIBLING_ALT case. Reading it the wrong way round inverts the Rh sign on
# transfusion- and pregnancy-adjacent output, and a 15%-prevalence phenotype is
# not the place to guess a direction from an uncited comment.
#
# The panel is therefore EMPTY, and Rh now comes from the probe-call-rate
# inference on an array or from an honest "Undetermined" on sequencing. The
# machinery below is kept correct rather than deleted so that re-adding a
# marker whose polarity HAS been verified is a one-line change: put it back in
# this table as (description, deletion-tagging allele, RHD-present allele).
#
#: rsid -> (description, allele tagging the RHD DELETION, allele tagging RHD PRESENT)
_RHD_TAG_SNPS: dict[str, tuple[str, str, str]] = {}

#: Markers withdrawn from the Rh panel, kept so the removal is auditable.
_RHD_WITHDRAWN = {
    "rs2280330": "registry places it on chr11, not in the chr1 RHD/RHCE span",
    "rs660": "no canonical coordinate is registered, so it is never resolvable",
    "rs676785": ("panel spelled it T/C; the registry says chr1:25408711 is "
                 "REF=G ALT=A, so neither stored allele exists at the locus "
                 "and the negative side was unreachable on plus-strand input"),
    "rs586178": ("panel spelled it T/C; the registry says chr1:25420739 is "
                 "REF=G ALT=A,C, so T does not exist at the locus and C is a "
                 "registered sibling ALT -- which variant was intended cannot "
                 "be recovered from the letters"),
    "rs590787": ("alleles are coherent at chr1:25303452 (REF=A ALT=C,G) but "
                 "the polarity is uncited: the marker has no row in "
                 "data/dbsnp_alleles.tsv and the site is multiallelic, so "
                 "'G tags the deletion' is an unverified pick between "
                 "registered siblings"),
}

_RHD_LOCUS = ("1", 25_580_000, 25_680_000)

#: GRCh38 spans for the sequencing depth test. RHD is the gene the common
#: RhD-negative deletion removes; the comparison spans are its unique
#: neighbors (upstream flank, TMEM50A), not the RHCE paralog, whose depth
#: shares RHD's mapping ambiguity.
_RHD_GRCH38 = ("1", 25_272_393, 25_330_445)
_RHD_DEPTH_REFS_GRCH38 = (("1", 25_200_000, 25_265_000), ("1", 25_338_000, 25_355_000))
#: the same gene body and neighbor windows on GRCh37 (RC9, ledger E-796 family, 2026-12-05): each edge lifted through Ensembl's open assembly mapping and kept because the 31 bases around it are identical on hs37d5 and GRCh38;
#: all six edges move by the same 326,491 bases (no indel between the assemblies across this stretch), so every window keeps its length
_RHD_GRCH37 = ("1", 25_598_884, 25_656_936)
_RHD_DEPTH_REFS_GRCH37 = (("1", 25_526_491, 25_591_491), ("1", 25_664_491, 25_681_491))
#: RHD depth / neighbor depth. Calibrated on 21 public 1000 Genomes DRAGEN
#: 3.7.6 gVCFs (HG00096-HG00118, 2026-10-12): two samples at 0.00, seven at
#: 0.41-0.50, twelve at 0.84-1.11, the three groups the RHD deletion's
#: European frequency predicts. Values between the bands are not called.
_RHD_RATIO_NONE = 0.15        # <= : no RHD copy
_RHD_RATIO_ONE = (0.25, 0.65)  # one RHD copy
_RHD_RATIO_TWO = 0.70         # >= : two RHD copies
_RHD_MIN_REF_DEPTH = 10.0
_RHD_MIN_REF_COVERED = 0.9


def _rhd_from_depth(snps_df: pd.DataFrame) -> dict | None:
    """RhD from read depth across RHD in a whole-genome gVCF, or None.

    The sequencing counterpart of the array call-rate test: the common
    RhD-negative genotype is a deletion of the whole RHD gene on both
    chromosomes, which leaves no reads across it. None (not called) unless the
    file is a gVCF on GRCh37 or GRCh38 whose neighboring spans are covered by blocks at
    adequate depth -- in a variant-only VCF a quiet gene means "nothing
    reported", and reading that as "no DNA" would invent an Rh-negative.
    """
    from core.evidence import active_reader
    rd = active_reader()
    build = str(snps_df.attrs.get("build") or getattr(rd, "assembly", "") or "").lower()
    if rd is None or not getattr(rd, "available", False) or build not in ("grch37", "grch38"):
        return None
    ref_windows, gene = (_RHD_DEPTH_REFS_GRCH37, _RHD_GRCH37) if build == "grch37" else (_RHD_DEPTH_REFS_GRCH38, _RHD_GRCH38)
    refs = [rd.region_depth(*r) for r in ref_windows]
    rhd = rd.region_depth(*gene)
    if rhd is None or any(r is None for r in refs):
        return None
    if any(r["covered_fraction"] < _RHD_MIN_REF_COVERED or not r["n_blocks"] for r in refs):
        return None
    ref_depth = sum(r["mean_depth"] for r in refs) / len(refs)
    if ref_depth < _RHD_MIN_REF_DEPTH:
        return None
    ratio = rhd["mean_depth"] / ref_depth
    return {"ratio": round(ratio, 2), "rhd_depth": round(rhd["mean_depth"], 1),
            "reference_depth": round(ref_depth, 1)}

#: Copies of a tag allele that must be present before an Rh-NEGATIVE call.
#: RHD-negative is recessive -- one intact RHD copy expresses D antigen -- so
#: nothing below homozygosity supports a negative. Named rather than written
#: as a bare 2 for the same reason as `_ABO_DIPLOID`.
_RHD_DIPLOID = 2


def analyze_rhd(snps_df: pd.DataFrame) -> dict:
    """Predict Rh(D) status. Prefer dedicated tag SNPs when present; otherwise
    fall back to a coverage-based inference over the RHD gene body."""

    # ── Preferred: dedicated tag SNPs ────
    #
    # COUNTED AS A PAIR, NOT AS A LETTER. `gt.count(rh_neg)` asks whether one
    # stored letter appears in the genotype, which is the antipattern
    # `core.variant_identity.complement_pair` exists to document: a single
    # letter can be "present" while the PAIR is on the wrong strand, and the
    # count then silently returns zero for every genome. That is exactly how
    # two of this panel's three markers went unnoticed -- see the withdrawal
    # note above. `core.snp_registry.risk_dose` is this repository's single
    # canonical dose helper: it decides the orientation from the {neg, pos}
    # pair actually observed in the genotype, so a minus-strand call reads
    # correctly instead of reading as zero, and it returns None rather than 0
    # for a no-call, which keeps "not typed" distinguishable from "typed and
    # carries no deletion allele".
    from core.snp_registry import risk_dose

    tag_hits: list[dict] = []
    for rsid, (desc, rh_neg, rh_pos) in _RHD_TAG_SNPS.items():
        gt = _gt(snps_df, rsid)
        if gt:
            n_neg = risk_dose(gt, risk_allele=rh_neg, ref_allele=rh_pos)
            tag_hits.append({"rsid": rsid, "gt": gt, "n_neg_allele": n_neg,
                              "desc": desc})

    # ── Coverage-based inference over the RHD gene body ────
    #
    # THIS HEURISTIC IS ONLY VALID ON AN ARRAY. It infers "RHD is present"
    # from a high probe call-rate, because a homozygous RHD deletion leaves
    # array probes with nothing to hybridise to. A block-compressed WGS
    # callset breaks both halves of that reasoning: absence of a row means the
    # caller emitted a reference block (i.e. the DNA is THERE and matches
    # reference), not that the DNA is missing, and the number of rows in the
    # span is a count of called variants rather than of interrogated
    # positions. Running it on sequencing data reads a well-covered reference
    # region as an uninformative one, or an RHD-deleted genome as
    # indeterminate, depending only on how many variants happened to be
    # called nearby.
    from core import assay as _assay
    coverage_inference_valid = _assay.assay_of(snps_df) != _assay.WGS

    chrom, lo, hi = _RHD_LOCUS
    if "chrom" in snps_df.columns and "pos" in snps_df.columns:
        # pos may be object; coerce
        pos_num = pd.to_numeric(snps_df["pos"], errors="coerce")
        region = snps_df[(snps_df["chrom"] == chrom) &
                         (pos_num.between(lo, hi))]
        n_total = len(region)
        n_called = 0
        for _, r in region.iterrows():
            g = str(r.get("genotype", "")).upper()
            if g and g not in ("--", "00", "NN", ""):
                n_called += 1
    else:
        n_total = n_called = 0

    call_rate = (n_called / n_total) if n_total else None

    # ── Decision ────
    #
    # ONLY TAGS THAT YIELDED A DOSE MAY DECIDE ANYTHING. The old gate was
    # `if tag_hits:` -- the mere presence of a row. A marker that resolved but
    # could not be interpreted still entered that branch, and entering it
    # SUPPRESSED the coverage inference below, so an unreadable tag replaced a
    # working answer with a fabricated one. Score first, then branch on whether
    # there is anything to score.
    scored = [h for h in tag_hits if h["n_neg_allele"] is not None]

    if scored:
        # RhD-NEGATIVE IS RECESSIVE, SO A HETEROZYGOTE IS Rh-POSITIVE. One
        # intact RHD copy expresses D antigen. The old rule counted a marker
        # onto the negative side at `n_neg_allele >= 1`, which classified every
        # heterozygote as evidence of Rh-negative -- backwards, and backwards
        # on the side of this call that drives anti-D prophylaxis and
        # transfusion choice. Homozygosity for the deletion-tagging allele is
        # the only genotype that supports a negative call.
        n_hom_neg = sum(1 for h in scored
                        if h["n_neg_allele"] == _RHD_DIPLOID)
        if n_hom_neg == len(scored):
            status, conf = "Rh-negative (Rh-)", "moderate"
            method = (f"tag-SNP consensus: all {len(scored)} typed marker(s) "
                      f"homozygous for the RHD-deletion-tagging allele")
        elif n_hom_neg:
            # PARTIAL AGREEMENT IS NOT A QUIET MAJORITY VOTE. Tags in LD with
            # the same deletion haplotype should agree; when they do not, the
            # disagreement is the result.
            status, conf = "Indeterminate", "low"
            method = (f"tag SNPs disagree: {n_hom_neg} of {len(scored)} typed "
                      f"marker(s) homozygous for the RHD-deletion-tagging "
                      f"allele and the rest not — no consensus")
        else:
            status, conf = "Rh-positive (Rh+)", "moderate"
            method = (f"tag-SNP consensus across {len(scored)} typed "
                      f"marker(s): none homozygous for the RHD-deletion-"
                      f"tagging allele, and a single intact RHD copy "
                      f"expresses D")
    elif not coverage_inference_valid and (depth := _rhd_from_depth(snps_df)) is not None:
        # SEQUENCING DEPTH, NOT PROBE CALL-RATE. What the array test infers
        # from failed probes, a gVCF states directly: reads across RHD.
        r = depth["ratio"]
        basis = (f"read depth across RHD is {depth['rhd_depth']}x against "
                 f"{depth['reference_depth']}x in its neighboring genes "
                 f"(ratio {r})")
        caveat = (". This detects the whole-gene RHD deletion behind most "
                  "RhD-negative people of European ancestry; it does not detect "
                  "weak or partial D, the RHD pseudogene (RHD*Psi, common in "
                  "African ancestry) or DEL, so laboratory typing remains the "
                  "answer for transfusion or pregnancy")
        if r <= _RHD_RATIO_NONE:
            status, conf = "Rh-negative (Rh-)", "moderate"
            method = f"{basis}: no RHD copy detected (deleted on both chromosomes){caveat}"
        elif _RHD_RATIO_ONE[0] <= r <= _RHD_RATIO_ONE[1]:
            status, conf = "Rh-positive (Rh+)", "moderate"
            method = (f"{basis}: one RHD copy, which expresses D; carries one "
                      f"RHD deletion that a child could inherit{caveat}")
        elif r >= _RHD_RATIO_TWO:
            status, conf = "Rh-positive (Rh+)", "moderate"
            method = f"{basis}: two RHD copies{caveat}"
        else:
            status, conf = "Indeterminate", "low"
            method = f"{basis}: between the calibrated bands, so not called{caveat}"
    elif not coverage_inference_valid:
        status, conf = "Undetermined", "none"
        method = ("no RHD/RHCE tag SNP yielded an interpretable dose (the tag "
                  "panel is currently empty — every marker was withdrawn), and "
                  "the probe-call-rate inference is not applicable to a "
                  "sequencing callset: an absent row there means a reference "
                  "block, not absent DNA. Rh status is not called from this "
                  "input. The sequencing test (read depth across RHD) needs an "
                  "indexed GRCh38 gVCF whose reference blocks cover the genes "
                  "next to RHD at adequate depth, and this input does not "
                  "provide that.")
    elif call_rate is not None and n_total >= 20:
        # Coverage-based decision
        if call_rate >= 0.75:
            status, conf = "Rh-positive (Rh+)", "moderate"
            method = (f"coverage-based inference: {n_called}/{n_total} "
                      f"SNPs called in RHD gene body — homozygous deletion "
                      f"would show mostly no-calls")
        elif call_rate <= 0.30:
            status, conf = "Rh-negative (Rh-)", "moderate"
            method = (f"coverage-based inference: only {n_called}/{n_total} "
                      f"RHD SNPs called — consistent with RHD deletion")
        else:
            status, conf = "Indeterminate", "low"
            method = f"partial RHD call-rate ({n_called}/{n_total}) — inconclusive"
    else:
        status, conf = "Undetermined", "none"
        method = (f"no RHD tag SNP resolved and the RHD gene body was not "
                  f"{_assay.not_covered(snps_df)}")

    return {
        "available": status != "Undetermined",
        "status": status,
        "confidence": conf,
        "method": method,
        "rhd_call_rate": call_rate,
        "rhd_snps_typed": n_total,
        "rhd_snps_called": n_called,
        "coverage_inference_applicable": coverage_inference_valid,
        "withdrawn_markers": dict(_RHD_WITHDRAWN),
        "tag_hits": tag_hits,
    }


# ── FUT2 secretor + Bombay ─────────────────────────────────────────────────

def analyze_secretor_status(snps_df: pd.DataFrame) -> dict:
    """FUT2 rs601338 secretor status.

    THE OLD FUNCTION NAME PROMISED A SCREEN FOR THE hh PHENOTYPE AND THERE
    WAS NEVER ANY CODE FOR IT. No FUT1 locus is read here and none is
    available to read. A name and a docstring asserting a screen that does not
    run is worse than no screen at all: a reader who sees it named in the
    output, and then sees an empty result, concludes they were tested and
    cleared. The absence is now reported explicitly instead.
    """
    ev: list[dict] = []

    # FUT2 rs601338 — A = non-secretor (loss of function); G = secretor
    fut2 = _gt(snps_df, "rs601338")
    secretor = None
    if fut2:
        n_A = fut2.count("A")
        if n_A == 2:
            secretor = "Non-secretor"
            note = ("Homozygous FUT2 W143X (rs601338 AA) — "
                                               "non-secretor. ABO antigens are not expressed "
                                               "in saliva or body fluids. Protective against "
                                               "norovirus (H. pylori susceptibility slightly higher).")
        elif n_A == 1:
            secretor = "Secretor (heterozygous carrier)"
            note = ("Heterozygous FUT2 W143X — "
                                               "phenotypically a secretor.")
        else:
            secretor = "Secretor"
            note = "Normal FUT2 — you secrete ABO antigens in body fluids."
        ev.append({"rsid": "rs601338", "gt": fut2, "interpretation": note})

    return {
        "available": secretor is not None,
        "secretor_status": secretor,
        "evidence": ev,
        "bombay_screened": False,
        "bombay_note": (
            "Bombay phenotype (hh) was NOT screened: the causal FUT1 variants "
            "are not among the loci this analysis reads. A person with the "
            "Bombay phenotype types as group O and must receive Bombay blood. "
            "Only laboratory typing can establish this."),
    }


#: Compatibility alias. The old name asserted a screen that never existed;
#: it is kept only so existing callers do not break, and is not the name any
#: new caller should use.
analyze_secretor_bombay = analyze_secretor_status


# ── Master analyzer ────────────────────────────────────────────────────────

def analyze_blood_type(snps_df: pd.DataFrame) -> dict:
    """Full blood-type work-up: ABO + Rh(D) + secretor status."""
    abo = analyze_abo(snps_df)
    rhd = analyze_rhd(snps_df)
    secretor = analyze_secretor_status(snps_df)

    # Consolidated blood-group string (e.g. "A+", "O-")
    # ONLY AN UNAMBIGUOUS PHENOTYPE MAY BECOME A LETTER. This used to be a
    # `startswith` scan over ("AB", "A", "B", "O"), which is a prefix test
    # applied to strings that are not prefixes of an answer: "A or O" starts
    # with "A", "A, B, or AB" starts with "A", and "A or B" starts with "A".
    # Every hedge this module carefully constructs was collapsed back into a
    # bare letter at exactly the point where it becomes the one string a reader
    # acts on -- "A+" on a page about blood type. `combined` is the headline,
    # so it is the last place an uncertainty may be silently dropped.
    ph = (abo.get("phenotype") or "").strip()
    letter = ph if ph in _DEFINITE_ABO else None
    rh_sign = None
    st = rhd.get("status", "")
    if st.startswith("Rh-positive"):
        rh_sign = "+"
    elif st.startswith("Rh-negative"):
        rh_sign = "-"
    combined = f"{letter}{rh_sign}" if letter and rh_sign else None

    return {
        "available": abo["available"] or rhd["available"],
        "abo": abo,
        "rhd": rhd,
        "secretor": secretor,
        "combined": combined,   # e.g. "A+", "O-", None if uncertain
        "population_context": (
            "US population blood-type distribution: O+ ~38%, A+ ~34%, "
            "B+ ~9%, AB+ ~3%, O- ~7%, A- ~6%, B- ~1.5%, AB- ~0.5%."
        ),
        "disclaimer": (
            "Educational estimate from consumer-chip SNPs. Consumer chips can "
            "miss rare ABO subtypes (A2, A3, weak-A/B, cis-AB) and use tag-SNP "
            "or coverage inference for RhD. A clinical blood-type test (~$5 at "
            "any clinic or Red Cross drive) is the definitive answer and is "
            "essential before any transfusion or during pregnancy."
        ),
    }
