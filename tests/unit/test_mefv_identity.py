# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""MEFV: plus-strand alleles on a minus-strand gene, at tri-allelic sites.

THE DEFECT THIS CATCHES. Both MEFV carrier targets named the wrong
substitution, and neither failed loudly, because every MEFV site in this
repository is TRI-ALLELIC and the sibling substitutions are not clinically
equivalent -- each carries its own ClinVar record and its own classification.

    rs61752717  16:3,243,407  REF T
        T>C  c.2080A>G  p.Met694Val  ClinVar 2538    Pathogenic/LP  <- intended
        T>A  c.2080A>T  p.Met694Leu  ClinVar 97487   Uncertain      <- was recorded
    rs28940579  16:3,243,310  REF A
        A>G  c.2177T>C  p.Val726Ala  ClinVar 2540    Pathogenic/LP  <- intended
        A>C  c.2177T>G  p.Val726Gly  ClinVar 2011491 Uncertain      <- was recorded
        A>T  c.2177T>A  p.Val726Asp  ClinVar 2637664 Uncertain

MEFV is transcribed from the minus strand, so the coding change and the VCF's
plus-strand ALT are complements. `_dose` counts a letter inside a plus-strand
genotype, so the allele on the panel has to be the plus-strand one. Both rows
carried a letter derived from the coding change instead -- which did not fail
to match, it matched a DIFFERENT variant of uncertain significance.

Consequence: a heterozygous A>G at rs28940579 (a V726A carrier) was reported
as a screened negative.

The authoritative table below is pinned from ClinVar and dbSNP so the suite
stays offline. It is the ground truth these tests compare the panel against.
"""
from __future__ import annotations

import os

import pytest

COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}

# ── ground truth, pinned from ClinVar/dbSNP ─────────────────────────────────
# Every allele registered at each site, with what it actually means. Recorded
# per-ALT precisely because a tri-allelic rsID does NOT have one meaning.
MEFV_SITES = {
    "rs61752717": {
        "chrom": "16", "pos": 3_243_407, "ref": "T", "strand": "-",
        "transcript": "NM_000243.3",
        "intended": "M694V",
        "alts": {
            "C": {"hgvs_c": "c.2080A>G", "hgvs_p": "p.Met694Val",
                  "legacy": "M694V", "vid": "2538",
                  "classification": "Pathogenic/Likely pathogenic"},
            "A": {"hgvs_c": "c.2080A>T", "hgvs_p": "p.Met694Leu",
                  "legacy": "M694L", "vid": "97487",
                  "classification": "Uncertain significance"},
        },
    },
    "rs28940579": {
        "chrom": "16", "pos": 3_243_310, "ref": "A", "strand": "-",
        "transcript": "NM_000243.3",
        "intended": "V726A",
        "alts": {
            "G": {"hgvs_c": "c.2177T>C", "hgvs_p": "p.Val726Ala",
                  "legacy": "V726A", "vid": "2540",
                  "classification": "Pathogenic/Likely pathogenic"},
            "C": {"hgvs_c": "c.2177T>G", "hgvs_p": "p.Val726Gly",
                  "legacy": "V726G", "vid": "2011491",
                  "classification": "Uncertain significance"},
            "T": {"hgvs_c": "c.2177T>A", "hgvs_p": "p.Val726Asp",
                  "legacy": "V726D", "vid": "2637664",
                  "classification": "Uncertain significance"},
        },
    },
}

# In snp_database.json only, not a carrier target. Verified correct already;
# pinned so a later edit cannot break it unnoticed.
E148Q = {"rsid": "rs3743930", "chrom": "16", "pos": 3_254_626, "ref": "C",
         "plus_alt": "G", "hgvs_c": "c.442G>C", "hgvs_p": "p.Glu148Gln",
         "vid": "2542"}

FASTA = "reference/genome/GRCh38.fa"
needs_ref = pytest.mark.skipif(not os.path.exists(FASTA),
                               reason="GRCh38 reference not present")


def _panel_rows():
    from risk.carrier import CARRIER_VARIANTS
    return {e["rsid"]: e for e in CARRIER_VARIANTS
            if str(e.get("gene")) == "MEFV"}


# ── the whole MEFV block ─────────────────────────────────────────────────────

def test_the_mefv_block_is_exactly_the_audited_targets():
    """A new MEFV row must come with its own audit, not inherit this one."""
    assert set(_panel_rows()) == set(MEFV_SITES), (
        "MEFV carrier targets changed; re-audit orientation and multiallelic "
        "meaning for any added row")


@pytest.mark.parametrize("rsid", sorted(MEFV_SITES))
def test_pathogenic_allele_is_the_plus_strand_allele_not_the_coding_one(rsid):
    """THE STRUCTURAL CHECK THAT WOULD HAVE CAUGHT THIS.

    Reconstruct the plus-strand ALT from the coding change and the gene's
    strand, and require the panel to carry that. A letter taken from the
    coding change fails here even when it is a real allele at the position.
    """
    site = MEFV_SITES[rsid]
    row = _panel_rows()[rsid]
    intended = next(a for a, m in site["alts"].items()
                    if m["legacy"] == site["intended"])
    # coding ALT -> plus-strand ALT, via the strand
    coding_alt = site["alts"][intended]["hgvs_c"].split(">")[-1]
    derived = COMPLEMENT[coding_alt] if site["strand"] == "-" else coding_alt
    assert derived == intended, "pinned table is internally inconsistent"
    assert row["pathogenic_allele"] == intended, (
        f"{rsid} carries {row['pathogenic_allele']!r}; the plus-strand allele "
        f"for {site['intended']} is {intended!r}. A coding-strand letter here "
        f"matches a sibling substitution instead of failing.")


@pytest.mark.parametrize("rsid", sorted(MEFV_SITES))
def test_the_recorded_allele_is_not_a_sibling_substitution(rsid):
    """The failure mode: matching a DIFFERENT variant at the same position."""
    site = MEFV_SITES[rsid]
    row = _panel_rows()[rsid]
    allele = row["pathogenic_allele"]
    assert allele in site["alts"], f"{rsid}: {allele!r} is not a registered allele"
    meaning = site["alts"][allele]
    assert meaning["legacy"] == site["intended"], (
        f"{rsid} labeled {site['intended']} but its allele {allele!r} means "
        f"{meaning['legacy']} ({meaning['hgvs_p']}, ClinVar {meaning['vid']}, "
        f"{meaning['classification']})")


@pytest.mark.parametrize("rsid", sorted(MEFV_SITES))
def test_protein_consequence_and_hgvs_agree_with_the_intended_variant(rsid):
    site = MEFV_SITES[rsid]
    row = _panel_rows()[rsid]
    truth = site["alts"][row["pathogenic_allele"]]
    assert row.get("hgvs_c") == truth["hgvs_c"], rsid
    assert row.get("hgvs_p") == truth["hgvs_p"], rsid
    assert row.get("clinvar_variation_id") == truth["vid"], rsid
    assert row.get("transcript") == site["transcript"], rsid
    assert row.get("gene_strand") == site["strand"], rsid
    assert row["variant"] == truth["legacy"], rsid


@pytest.mark.parametrize("rsid", sorted(MEFV_SITES))
def test_a_multiallelic_rsid_does_not_have_one_clinical_meaning(rsid):
    """Each ALT at these sites has its own record and its own classification.

    Guards the assumption that made the defect invisible: that naming the
    rsID was enough to name the variant.
    """
    site = MEFV_SITES[rsid]
    assert len(site["alts"]) >= 2, rsid
    proteins = {m["hgvs_p"] for m in site["alts"].values()}
    vids = {m["vid"] for m in site["alts"].values()}
    assert len(proteins) == len(site["alts"]), f"{rsid}: ALTs share a protein"
    assert len(vids) == len(site["alts"]), f"{rsid}: ALTs share a ClinVar VID"
    pathogenic = [a for a, m in site["alts"].items()
                  if m["classification"].lower().startswith("pathogenic")]
    assert len(pathogenic) == 1, (
        f"{rsid}: expected exactly one pathogenic ALT, got {pathogenic}")


# ── the two explicitly requested cases ───────────────────────────────────────

def test_rs28940579_a_to_g_is_v726a_and_a_to_c_is_v726g():
    site = MEFV_SITES["rs28940579"]
    assert site["ref"] == "A"
    assert site["alts"]["G"]["hgvs_p"] == "p.Val726Ala"
    assert site["alts"]["G"]["hgvs_c"] == "c.2177T>C"
    assert site["alts"]["C"]["hgvs_p"] == "p.Val726Gly"
    assert site["alts"]["C"]["hgvs_c"] == "c.2177T>G"
    # and V726A is the target the panel screens for
    assert _panel_rows()["rs28940579"]["pathogenic_allele"] == "G"
    assert _panel_rows()["rs28940579"]["variant"] == "V726A"


def test_rs61752717_t_to_c_is_m694v_and_t_to_a_is_m694l():
    site = MEFV_SITES["rs61752717"]
    assert site["ref"] == "T"
    assert site["alts"]["C"]["hgvs_p"] == "p.Met694Val"
    assert site["alts"]["A"]["hgvs_p"] == "p.Met694Leu"
    assert _panel_rows()["rs61752717"]["pathogenic_allele"] == "C"
    assert _panel_rows()["rs61752717"]["variant"] == "M694V"


# ── the other two truth sources must agree ───────────────────────────────────

def test_the_coordinate_table_agrees_on_ref_and_alt():
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent.parent
    rows = {}
    for line in (root / "data" / "carrier_coordinates.tsv").read_text().splitlines():
        if line.startswith("#") or not line.strip():
            continue
        c = line.split("\t")
        if len(c) >= 5 and c[2].isdigit():      # skips the header row
            rows[c[0]] = (c[1], int(c[2]), c[3], c[4])
    for rsid, site in MEFV_SITES.items():
        assert rsid in rows, rsid
        chrom, pos, ref, alt = rows[rsid]
        assert (chrom, pos, ref) == (site["chrom"], site["pos"], site["ref"]), rsid
        assert alt == _panel_rows()[rsid]["pathogenic_allele"], (
            f"{rsid}: coordinate table ALT {alt!r} disagrees with the panel")


def test_the_snp_database_agrees_on_the_risk_allele():
    """Third source. The CFTR defect survived two passes because this one
    was corrected last."""
    import json
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent.parent
    d = json.loads((root / "data" / "snp_database.json").read_text())
    found = {}

    def walk(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if isinstance(v, dict) and str(v.get("gene")) == "MEFV":
                    found[k] = v
                walk(v)
        elif isinstance(o, list):
            for x in o:
                walk(x)

    walk(d)
    for rsid in MEFV_SITES:
        assert rsid in found, rsid
        assert found[rsid]["risk_allele"] == _panel_rows()[rsid]["pathogenic_allele"], (
            f"{rsid}: snp_database risk_allele disagrees with the panel")
    # E148Q lives only here, and was already correct.
    assert found[E148Q["rsid"]]["risk_allele"] == E148Q["plus_alt"]


def test_the_snp_database_normal_allele_is_the_plus_strand_reference():
    """`normal_allele` means the plus-strand REF -- the contract asserted for
    CFTR in test_cftr_panel.py (`db["normal_allele"] == canon.ref`).

    Both MEFV rows violated it in a way that compounded the orientation bug:
    V726A carried the CODING reference, and M694V carried the coding ALT, so
    the pair described the substitution backwards and on the wrong strand at
    once. With `risk_allele` corrected to plus-strand and this field left
    alone, one record would have named two different strands.
    """
    import json
    from pathlib import Path
    root = Path(__file__).resolve().parent.parent.parent
    d = json.loads((root / "data" / "snp_database.json").read_text())
    for rsid, site in MEFV_SITES.items():
        rec = d[rsid]
        assert rec["normal_allele"] == site["ref"], (
            f"{rsid}: normal_allele {rec['normal_allele']!r} is not the "
            f"plus-strand REF {site['ref']!r}")
        assert rec["risk_allele"] != rec["normal_allele"], rsid
    e = d[E148Q["rsid"]]
    assert e["normal_allele"] == E148Q["ref"]


# ── against the assembly ─────────────────────────────────────────────────────

@needs_ref
@pytest.mark.parametrize("rsid", sorted(MEFV_SITES))
def test_ref_matches_grch38(rsid):
    from core.variant_norm import Reference
    site = MEFV_SITES[rsid]
    with Reference(FASTA) as ref:
        got = ref.fetch(site["chrom"], site["pos"] - 1, site["pos"])
    assert got.upper() == site["ref"], rsid


@needs_ref
def test_e148q_ref_matches_grch38():
    from core.variant_norm import Reference
    with Reference(FASTA) as ref:
        got = ref.fetch(E148Q["chrom"], E148Q["pos"] - 1, E148Q["pos"])
    assert got.upper() == E148Q["ref"]
