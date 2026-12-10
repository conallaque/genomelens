# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every registry rsID must lie in the gene its label claims.

THE DEFECT THIS CATCHES. Two entries were found pointing at the wrong gene
outright: a Tay-Sachs screen keyed to `rs121907968` (HEXA c.1453T>C, uncertain
significance) rather than the Ashkenazi founder allele, and a spinal-muscular-
atrophy entry keyed to `rs1554286236`, which is in RPS6KA2 on chromosome 6.
Neither could detect what it named, and both reported a screened negative --
false reassurance, which is strictly worse than reporting nothing.

WHY THE EXISTING AUDIT MISSED THEM. `audit_against_registry` compares the
pathogenic allele and the gene symbol between two internal tables. An rsID that
is wrong in both places agrees with itself. This test is an EXTERNAL check
against dbSNP's own gene annotation, cached in data/rsid_gene_map.tsv by
tools/refresh_rsid_map.py so the suite stays offline.
"""
from __future__ import annotations
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent.parent
MAP = ROOT / "data" / "rsid_gene_map.tsv"

# Gene symbols that changed name. dbSNP uses the current symbol; the registry
# may carry the one in the literature the variant came from.
ALIASES = {
    "GBA": "GBA1", "IKBKAP": "ELP1", "MRE11A": "MRE11",
}

# Entries where the registry deliberately names a REGION or a tagged allele
# rather than the gene the SNP sits in. Each needs a reason, because the
# alternative -- an open-ended allowlist -- would re-admit the defect above.
DELIBERATE_PROXIES = {
    # Established HLA tag SNPs. They lie outside the HLA gene by design; the
    # claim is linkage, not location. Whether the tag is *correct* is a
    # separate question from whether it is honestly labeled.
    "rs4349859": "HLA-B*27 tag, labeled 'region' and 'proxy'",
    "rs2395029": ("HLA-B*57:01 tag; lies in HCP5, adjacent to HLA-B. Replaced "
                  "rs763035, which was a megabase away in the class II region "
                  "with no risk annotation and therefore not a tag at all."),
    "rs7454108": "HLA-DQ8 tag; intergenic in dbSNP",
    # GWAS loci named for the cytoband, which is how the literature reports them.
    "rs1447295": "8q24 risk locus, labeled '(region)'",
    "rs6983267": "8q24 risk locus, labeled '(region)'",
    "rs4074995": "RGS14/SLC34A1 kidney locus; reported as SLC34A1 in GWAS",
    # Taq1A: historically attributed to DRD2, actually in ANKK1. The registry
    # label already says "DRD2 (ANKK1)", so it is not misleading.
    "rs1800497": "Taq1A, label already discloses ANKK1",
    # No gene annotation in dbSNP -- nothing to compare against.
    "rs642961": "intergenic in dbSNP (IRF6 enhancer)",
    "rs2229870": "no dbSNP gene annotation",
    "rs4324715": "no dbSNP gene annotation",
}

# Known-unresolved. Kept explicit so it fails loudly if someone adds more, and
# so the count cannot silently grow.
UNRESOLVED = {
    "rs121964939": "labeled BCKDHA Y393N (Mennonite MSUD); dbSNP annotates F10. "
                   "No verified replacement rsID identified. Retired from the "
                   "carrier screen (E-422), not guessed at.",
}


def _dbsnp_genes() -> dict[str, set[str]]:
    rows = MAP.read_text().splitlines()[1:]
    out: dict[str, set[str]] = {}
    for row in rows:
        if not row.strip():
            continue
        rsid, _, genes = row.partition("\t")
        out[rsid] = {ALIASES.get(g, g) for g in genes.split(",") if g}
    return out


def _claims() -> dict[str, set[str]]:
    from risk.carrier import CARRIER_VARIANTS
    from core.snp_registry import SNPS
    import pgx.core as pc

    out: dict[str, set[str]] = {}

    def add(rsid, gene):
        if not str(rsid or "").startswith("rs"):
            return
        out.setdefault(rsid, set())
        if gene:
            out[rsid].add(ALIASES.get(gene, gene))

    for e in CARRIER_VARIANTS:
        add(e.get("rsid"), e.get("gene"))
    for rsid, rec in SNPS.items():
        add(rsid, getattr(rec, "gene", "") or "")
    for gene, spec in (getattr(pc, "GENES", {}) or {}).items():
        for v in spec.get("variants") or []:
            add(v.get("rsid"), gene)
    return out


def test_the_cached_map_covers_every_claimed_rsid():
    """A new rsID with no cached annotation must not pass silently."""
    missing = sorted(set(_claims()) - set(_dbsnp_genes()))
    assert not missing, (
        "rsIDs absent from data/rsid_gene_map.tsv — run "
        f"tools/builders/refresh_rsid_map.py: {missing}")


def test_every_rsid_lies_in_the_gene_its_label_claims():
    db, claims = _dbsnp_genes(), _claims()
    bad = []
    for rsid, claimed in sorted(claims.items()):
        if rsid in DELIBERATE_PROXIES or rsid in UNRESOLVED:
            continue
        actual = db.get(rsid, set())
        if not claimed or not actual:
            continue
        if not (claimed & actual):
            bad.append(f"{rsid}: registry claims {sorted(claimed)}, "
                       f"dbSNP places it in {sorted(actual)}")
    assert not bad, (
        "rsID does not lie in the gene the registry names for it. This is the "
        "defect that made a Tay-Sachs screen test the wrong variant:\n  "
        + "\n  ".join(bad))


def test_proxy_and_unresolved_lists_stay_justified():
    """Each exemption carries a reason, and cannot be an empty string."""
    for rsid, reason in {**DELIBERATE_PROXIES, **UNRESOLVED}.items():
        assert rsid.startswith("rs"), rsid
        assert len(reason) > 20, f"{rsid} exemption needs a real reason"


def test_no_entry_claims_a_condition_whose_mechanism_is_copy_number():
    """SMA is the case that motivated this: exon 7 copy number cannot be
    represented by any single-position genotype, so no rsID may claim it."""
    from risk.carrier import CARRIER_VARIANTS
    offenders = [e for e in CARRIER_VARIANTS
                 if e.get("gene") in {"SMN1", "SMN2", "HBA1", "HBA2", "PMS2CL"}]
    assert not offenders, (
        "copy-number / paralog-gated gene claimed as an rsID screen: "
        f"{[e.get('gene') for e in offenders]}")


def test_a_known_unresolved_identity_is_not_screened_by_the_carrier_panel():
    """E-422: rs121964939 stayed in the carrier screen for months as "flagged", reading an F10 variant as BCKDHA Y393N. A known-unresolved identity is retired from the screen."""
    from risk.carrier import _NOT_SCREENED_STATUSES, CARRIER_VARIANTS
    held = [e for e in CARRIER_VARIANTS if e.get("rsid") in UNRESOLVED]
    assert held, "the known-unresolved identity is no longer on the panel; drop it from UNRESOLVED"
    for e in held:
        assert e.get("panel_status") in _NOT_SCREENED_STATUSES and e["pathogenic_allele"] == "UNRESOLVED", e["rsid"]
