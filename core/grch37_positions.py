# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The GRCh37 positions of the loci the open-alignment consumers read (RC9 step 3, 2026-12-04, ledger E-790 and E-713).

Layer: core. The tier-1 no-call reads, the whole-gene depth screen, the carrier-panel callability, the ancient-DNA marker reads, the allergy indel loci and the insert-size repeat estimates ask an alignment for positions that
their tables hold on GRCh38. For a GRCh37 alignment they take the same loci from `data/grch37_positions.json` (built by `tools/builders/build_grch37_positions.py`: the table's own recorded GRCh37 position where it has one, else Ensembl's
assembly mapping, each kept only when the reference bases on the two assemblies agree). A locus that does not map is absent here, and the consumer reads nothing at it: never a GRCh38 position on a GRCh37 alignment.
"""
from __future__ import annotations

import json
from functools import cache
from pathlib import Path

DATA = Path(__file__).resolve().parents[1] / "data" / "grch37_positions.json"


@cache
def _doc() -> dict:
    try:
        return json.loads(DATA.read_text())
    except (OSError, ValueError):
        return {}


def snv(rsid: str) -> tuple[str, int] | None:
    """(chrom, GRCh37 position) of a curated single-nucleotide locus, or None."""
    d = _doc()
    v = (d.get("snv") or {}).get(str(rsid)) or (d.get("carrier_snv") or {}).get(str(rsid))
    return (str(v[0]), int(v[1])) if v else None


def indel(rsid: str) -> tuple[str, int, str, str] | None:
    """(chrom, GRCh37 position, REF, ALT) of a carrier-panel or curated indel, or None."""
    v = (_doc().get("indels") or {}).get(str(rsid))
    return (str(v[0]), int(v[1]), str(v[2]), str(v[3])) if v else None


def gene_span(gene: str) -> tuple[str, tuple[int, int]] | None:
    """(chrom, (start, end)) of a whole-gene depth gene on GRCh37, or None."""
    v = (_doc().get("gene_spans") or {}).get(gene)
    return (str(v["chrom"]), (int(v["span"][0]), int(v["span"][1]))) if v else None


def marker(rsid: str) -> tuple[str, int] | None:
    """(chrom, GRCh37 position) of an ancient-DNA marker, or None."""
    v = (_doc().get("ancient_markers") or {}).get(str(rsid))
    return (str(v[0]), int(v[1])) if v else None


def allergy_indel(chrom: str, pos: int, ref: str, alt: str) -> int | None:
    """The GRCh37 position of an allergy-registry indel given by its GRCh38 position and alleles, or None."""
    v = (_doc().get("allergy_indels") or {}).get(f"{str(chrom).removeprefix('chr')}:{int(pos)}:{ref}:{alt}")
    return int(v[0]) if v else None


def insert_locus(name: str) -> dict | None:
    """{"chrom", "left", "right"} of an insert-size repeat locus on GRCh37, or None."""
    return (_doc().get("insert_size") or {}).get(name)


def ace_junctions() -> dict | None:
    """{"chrom", "right", "left"}: the two flank junctions of the ACE intron 16 Alu on GRCh37 (the 13-base target site), or None."""
    return _doc().get("ace")


def indel_estimate(label: str) -> dict | None:
    """{"rsid", "chrom", "pos", "ref", "alt"} of a one-base-indel read-fraction row (GJB2 35delG, NOD2 1007fs, MMP1 1G/2G) on GRCh37, or None."""
    return (_doc().get("indel_estimates") or {}).get(label)


def curated_indel(rsid: str) -> tuple[str, int, str, str] | None:
    """(chrom, GRCh37 position, REF, ALT) of a curated tier-1 indel in the VCF's own spelling (E-947), or None when the row did not lift."""
    v = (_doc().get("curated_indels") or {}).get(str(rsid))
    return (str(v[0]), int(v[1]), str(v[2]), str(v[3])) if v else None


def curated_indels() -> dict[str, tuple[str, int, str, str]]:
    """Every curated tier-1 indel that lifted, {rsID: (chrom, position, REF, ALT)}."""
    return {rs: (str(v[0]), int(v[1]), str(v[2]), str(v[3])) for rs, v in (_doc().get("curated_indels") or {}).items()}


def curated_indels_unmapped() -> list[dict]:
    """The curated tier-1 indels that did not lift, each {rsid, why}: the program says they were not read on GRCh37."""
    return [dict(x) for x in (_doc().get("curated_indels_unmapped") or [])]
