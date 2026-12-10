# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HLA tag SNPs must not be keyed on the allele nearly everyone carries.

THE DEFECT THIS CATCHES. HLA-A*31:01 was tagged by rs1633021 with
carrier_allele "T". T is the REFERENCE allele at 6:29779091 (dbSNP SPDI
T:A, T:C, T:G) and the major allele in every population; the minor allele is C.
Keying the carrier call on T flagged roughly 96% of Europeans against a true
A*31:01 carrier rate of 2-5% -- a near-universal false positive, and it was a
priced finding.

WHY THE EXISTING STRAND TEST DID NOT CATCH IT. tests/unit/
test_pgx_strand_and_haplotype.py asserts no `effect_allele` equals the
plus-strand reference base, but this module uses `carrier_allele` in a separate
table, so HLA tags were outside its reach.

WHY "TAG == REFERENCE" IS NOT ALWAYS WRONG. The GRCh38 primary MHC is a single
haplotype (PGF: A*03:01, B*07:02, C*07:02, DRB1*15:01, DQB1*06:02). Across
chr6:29-33 Mb the reference allele is *that haplotype's* allele, not the
population-major one. So a tag for an allele PGF carries will legitimately equal
the reference while remaining a minority allele in the population. DRB1*15:01
is exactly that case, which is why it is exempted below with a reason rather
than "corrected".
"""
from __future__ import annotations
from pathlib import Path

import pgx.hla as ph

ROOT = Path(__file__).resolve().parent.parent.parent
REF_MAP = ROOT / "data" / "hla_tag_plus_strand_ref.tsv"

# Tags whose carrier allele equals the plus-strand reference FOR A REASON.
# Every entry needs the reason, because an open-ended allowlist would re-admit
# the A*31:01 defect.
REFERENCE_HAPLOTYPE_TAGS = {
    "rs3135388": (
        "GRCh38's primary MHC is the PGF haplotype, which carries "
        "DRB1*15:01 itself. The tagging allele is therefore the reference "
        "allele by construction, while still being a minority allele "
        "(~15%) in the population. Not a polarity error."),
    "rs3104373": (
        "The same haplotype carries DQB1*06:02, so the tagging base T is the GRCh38 reference base while a minority allele in the population "
        "(about 12% of the 1000 Genomes people with HLA types carry DQB1*06:02). Measured (RC9, 2026-12-04, ledger E-720) on 230 public genomes: T finds "
        "42 of 42 DQB1*06:02 carriers, positive predictive value 79%; counting the other base C, which 74 of 80 people carry, was the polarity error."),
}


def _tags():
    for name, value in vars(ph).items():
        if (isinstance(value, list) and value and isinstance(value[0], dict)
                and "allele" in value[0]):
            for entry in value:
                for tag in entry.get("tags") or []:
                    yield entry["allele"], tag
            return


def _plus_strand_ref() -> dict[str, str]:
    rows = REF_MAP.read_text().splitlines()[1:]
    return dict(r.split("\t") for r in rows if r.strip())


def test_no_hla_tag_is_keyed_on_the_reference_allele():
    ref = _plus_strand_ref()
    bad = []
    for allele, tag in _tags():
        rsid = tag["rsid"]
        if rsid in REFERENCE_HAPLOTYPE_TAGS:
            continue
        base = ref.get(rsid)
        if base and tag.get("carrier_allele") == base:
            bad.append(f"{allele} {rsid}: carrier_allele "
                       f"{tag['carrier_allele']} == plus-strand reference")
    assert not bad, (
        "an HLA tag keyed on the reference allele flags nearly every genome:\n  "
        + "\n  ".join(bad))


def test_the_cached_reference_map_covers_every_hla_tag():
    missing = sorted({t["rsid"] for _, t in _tags()} - set(_plus_strand_ref()))
    assert not missing, f"absent from {REF_MAP.name}: {missing}"


def test_reference_haplotype_exemptions_are_justified():
    for rsid, reason in REFERENCE_HAPLOTYPE_TAGS.items():
        assert rsid.startswith("rs")
        assert len(reason) > 60, f"{rsid} exemption needs a real reason"


def test_hla_a_3101_carries_no_tag():
    """Regression guard. A 4-digit HLA allele cannot be called from one
    moderately-linked SNP 163 kb outside the gene, and the r2 of ~0.7 the
    entry claimed is arithmetically unreachable in Europeans (ceiling ~0.12).
    Handled like B*15:02: no tag, clinical significance retained."""
    entries = {e["allele"]: e for _, e in
               [(None, e) for name, v in vars(ph).items()
                if isinstance(v, list) and v and isinstance(v[0], dict)
                and "allele" in v[0] for e in v]}
    a31 = entries.get("HLA-A*31:01")
    assert a31 is not None, "the A*31:01 entry itself should remain"
    assert a31.get("tags") == [], (
        "A*31:01 must carry no tag SNP; rs1633021 was keyed on the reference "
        "allele and flagged ~96% of Europeans")
    assert a31.get("clinical"), (
        "the carbamazepine interaction must stay documented even without a call")
