# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ABO must read the evidence that exists, and must not invent the rest.

The defect: the O determinant (rs8176719) is an INSERTION, so it has no
two-character allele string even when perfectly well resolved. ABO read only
`.genotype`, saw None, and declined — on whole-genome input where the ALT
dosage was known.

The polarity is the dangerous part. On GRCh38 the REFERENCE allele is the O
(deleted) form; the ALT insertion restores the functional A/B frame. So ALT
dosage counts FUNCTIONAL alleles and n_O = 2 - dosage. Reading it the other
way inverts every blood type, on transfusion-adjacent output.
"""

import pandas as pd
import pytest

import wellness.blood_type as bt


def _wgs(rows):
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype",
                                     "source", "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "wgs"
    return df


# ── polarity ─────────────────────────────────────────────────────────────

def test_the_polarity_constant_is_documented_not_bare():
    """A bare 2 here would be the single most dangerous magic number in the
    module. The constant must carry why reference means O."""
    import inspect
    src = inspect.getsource(bt)
    assert "_ABO_DIPLOID" in src
    assert "REFERENCE allele" in src and "O (deleted) form" in src


@pytest.mark.parametrize("dosage,expected_o", [(0, 2), (1, 1), (2, 0)])
def test_alt_dosage_counts_functional_alleles(dosage, expected_o):
    """n_O = 2 - dosage, asserted through the REAL analysis path.

    An earlier version of this test asserted `2 - dosage == expected`, which is
    arithmetic on a constant and passed happily while the production gate never
    fired at all and while the polarity was inverted. Drive `analyze_abo` and
    read what it concluded.
    """
    res = bt.analyze_abo(_wgs([("rs8176719", "9", 133257521, None, "wgs", dosage)]))
    ev = [e for e in res.get("evidence", []) if e["rsid"] == "rs8176719"]
    assert ev, "the O determinant must appear in the evidence trail"
    interp = ev[0]["interpretation"]
    assert "undetermined" not in interp, (
        f"dosage {dosage} is real evidence and must not be discarded")
    assert f"{expected_o} O allele" in interp, (
        f"dosage {dosage} must yield {expected_o} O alleles; got: {interp}")


def test_the_polarity_is_not_inverted():
    """The decisive case. ALT is the FUNCTIONAL allele on GRCh38, so dosage 0
    means two O alleles. Inverting this inverts every blood type."""
    res = bt.analyze_abo(_wgs([("rs8176719", "9", 133257521, None, "wgs", 0)]))
    interp = [e for e in res["evidence"] if e["rsid"] == "rs8176719"][0]["interpretation"]
    assert "2 O allele" in interp
    assert "0 O allele" not in interp


# ── evidence consumption ─────────────────────────────────────────────────

def test_dosage_only_evidence_is_consumed_not_discarded():
    """The whole point: no allele string, but the locus is resolved."""
    from core.locus_resolution import SRC_EXPLICIT
    df = _wgs([("rs8176719", "9", 133257521, None, "wgs", 0)])
    o = bt._obs(df, "rs8176719")
    assert o is not None
    assert o.genotype is None, "an insertion has no allele string"
    assert o.dosage == 0, "but its dosage is known"


def test_absent_locus_still_declines():
    assert bt._obs(_wgs([]), "rs8176719") is None


# ── fail closed ──────────────────────────────────────────────────────────

@pytest.mark.parametrize("spelling", ["GG", "CC", "GC"])
def test_a_base_spelled_call_cannot_express_the_deletion(spelling):
    """0.3% lymphopenia logic applies here too: a base-spelled genotype at an
    indel cannot say whether the deletion is present."""
    res = bt.analyze_abo(_wgs([("rs8176719", "9", 133257521, spelling, "wgs", None)]))
    assert res["phenotype"] in ("inconclusive", None, "") or not res.get("available")


def test_a_reference_block_does_not_establish_the_indel():
    """A gVCF reference block asserts nothing about an indel; absence of a
    record is not a dosage of zero."""
    res = bt.analyze_abo(_wgs([("rs8176719", "9", 133257521, None, "wgs_refblock", None)]))
    assert res["phenotype"] in ("inconclusive", None, "") or not res.get("available")


def test_the_gap_reason_names_the_real_cause():
    reason = bt._gap_reason(_wgs([("rs8176719", "9", 133257521, None, "wgs", None)]),
                            "rs8176719")
    assert "insertion" in reason.lower()
    assert "chip" not in reason.lower()


# ── the scientific limit that survives the fix ───────────────────────────

def test_the_o_determinant_alone_does_not_prove_group_a_or_b():
    """ABO*O.02 (c.802G>A, rs41302905) sits on an A1 backbone with c.261G intact, so two functional alleles at rs8176719 do not establish A
    or B. Revisited deliberately 2026-10-14 (project approved): the coordinate is now in the registry, on the minus-strand gene's plus strand
    as REF C with the O2 allele T, and the O2 overlay in analyze_abo reads it. A file that cannot resolve it keeps the full caveat
    (tests/unit/test_abo_allele_scope.py)."""
    from core.rsid_coordinates import lookup
    c = lookup("rs41302905")
    assert c is not None and (c.chrom, c.pos, c.ref.upper()) == ("9", 133255929, "C") and "T" in c.alt_alleles