# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Round-7 audit G1: nine panel entries stored the minus-strand letter.

A plus-strand heterozygote (GRCh38 REF from dbSNP SPDI plus the named
variant's ALT) was reported "Non-carrier" for Factor V Leiden, the AAT Z
allele and seven others. Each case below is built from dbSNP's plus-strand
REF and the intended ALT and must land in `carriers`; its homozygous-REF
twin must land in `not_carriers`.
"""
import pandas as pd
import pytest

from risk.carrier import _NOT_SCREENED_STATUSES, CARRIER_VARIANTS, analyze_carriers

# rsid: (chrom, GRCh38 pos, plus-strand REF, intended plus-strand ALT)
PLUS = {
    "rs6025": ("1", 169549811, "C", "T"),        # F5 R534Q (Leiden)
    "rs17879961": ("22", 28725099, "A", "G"),    # CHEK2 I157T
    "rs33930165": ("11", 5227003, "C", "T"),     # HBB E7K (HbC)
    "rs28929474": ("14", 94378610, "C", "T"),    # SERPINA1 E366K (Z)
    "rs77931234": ("1", 75761161, "A", "G"),     # ACADM K329E
    "rs421016": ("1", 155235252, "A", "G"),      # GBA1 L483P (L444P)
    "rs76151636": ("13", 51944145, "G", "T"),    # ATP7B H1069Q
    "rs1061472": ("13", 51950352, "T", "C"),     # ATP7B K832R
    "rs5742904": ("2", 21006288, "C", "T"),      # APOB R3527Q (FDB)
}


#: the rows the panel screens: ATP7B K832R keeps its stored letter (the first test) but is not screened since E-421, so no genotype of it is a carrier
SCREENED = sorted(r for r in PLUS if next(v for v in CARRIER_VARIANTS if v["rsid"] == r).get("panel_status") not in _NOT_SCREENED_STATUSES)


def _df(rsid, gt):
    chrom, pos, _, _ = PLUS[rsid]
    return pd.DataFrame({"chrom": [chrom], "pos": [pos], "genotype": [gt]},
                        index=pd.Index([rsid], name="rsid"))


def _rsids(bucket):
    return {r.get("rsid") for r in bucket}


@pytest.mark.parametrize("rsid", sorted(PLUS))
def test_stored_allele_is_the_plus_strand_alt(rsid):
    entry = next(v for v in CARRIER_VARIANTS if v["rsid"] == rsid)
    assert entry["pathogenic_allele"] == PLUS[rsid][3]


@pytest.mark.parametrize("rsid", SCREENED)
def test_plus_strand_heterozygote_is_a_carrier(rsid):
    ref, alt = PLUS[rsid][2], PLUS[rsid][3]
    res = analyze_carriers(_df(rsid, ref + alt))
    assert rsid in _rsids(res["carriers"])
    assert rsid not in _rsids(res["not_carriers"])


@pytest.mark.parametrize("rsid", SCREENED)
def test_plus_strand_reference_homozygote_is_not_a_carrier(rsid):
    ref = PLUS[rsid][2]
    res = analyze_carriers(_df(rsid, ref + ref))
    assert rsid in _rsids(res["not_carriers"])
    assert rsid not in _rsids(res["carriers"])


def test_pah_row_screens_what_its_rsid_is():
    """rs5030849 is PAH c.782G>A p.R261Q (plus T); the row was named
    IVS12+1G>A (rs5030861) and stored A (R261L), so R261Q carriers read 0."""
    entry = next(v for v in CARRIER_VARIANTS if v["rsid"] == "rs5030849")
    assert entry["variant"] == "R261Q" and entry["pathogenic_allele"] == "T"
    df = pd.DataFrame({"chrom": ["12"], "pos": [102852875], "genotype": ["CT"]},
                      index=pd.Index(["rs5030849"], name="rsid"))
    assert "rs5030849" in _rsids(analyze_carriers(df)["carriers"])


def test_atp7b_k832r_is_not_screened_so_no_genotype_of_it_is_a_carrier_or_affected_state():
    """E-421: ClinVar classifies K832R Benign and the C allele is the commoner one; a C/C person was printed under AFFECTED. The row stays for audit, excluded with its reason."""
    assert "rs1061472" not in SCREENED
    for gt in ("TT", "CT", "CC"):
        res = analyze_carriers(_df("rs1061472", gt))
        for bucket in ("affected", "carriers", "not_carriers", "unresolved", "untestable"):
            assert "rs1061472" not in _rsids(res[bucket]), (gt, bucket)
        [row] = [r for r in res["excluded"] if r["rsid"] == "rs1061472"]
        assert row["carrier_state"] == "excluded" and row["dosage"] is None and "Benign" in row["reason"]
