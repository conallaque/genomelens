# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ancestry panel's SNPs read straight from a whole-genome VCF or gVCF (RC4b-2 / G5 follow-up, 2026-12-02).

Layer: ancestry. `ancestry/pc_projection.py` projects a person from the program's genotype frame, and a whole-genome frame reduced to the curated rsIDs holds almost none of the
panel's 30,000 SNPs, so it answered "not available". This module closes that gap: it asks the callset itself about every panel SNP, with `core.evidence.EvidenceReader` (indexed point
lookups, the one reader of per-locus evidence), and hands back the same ALT-count vector `pc_panel.dosage_from_frame` returns, so the projection code does not change.

WHAT IS A READ. A SNP is read as
  * the called genotype's ALT count, when a variant record spans it and the call is not low quality (`EvidenceState.POSITIVE`);
  * ZERO ALT copies, when a gVCF reference block spans it at the evidence layer's minimum depth (`NEGATIVE_WITH_ADEQUATE_EVIDENCE`): a reference block IS the caller's statement of homozygous reference;
  * UNREAD otherwise: no record, a block below the depth floor, a low-quality call, a third allele, or a record whose alleles are not the panel's. Nothing is guessed and nothing is filled from the reference.

A VARIANTS-ONLY VCF (no reference blocks) cannot say hom-ref from not-covered, so its absent SNPs stay unread and the result carries `refblock_reads == 0`; a projection from only the
positions where a person differs from the reference would be biased, so `callset_dosage` reports that and `usable` is False unless blocks were seen.

THE BUILD. The panel carries both builds' positions. The file's build is read from its chr1 contig length (248,956,422 = GRCh38; 249,250,621 = GRCh37), never assumed: Lane B2's R-01 found a
GRCh37 file read as GRCh38 reads the wrong bases silently. A file whose build cannot be told is not read (`build == ""`, reason given). The panel's alleles are GRCh38 forward-strand; on a GRCh37 file a
SNP whose record alleles are not the panel's two is left unread (a reference-allele difference between builds shows as an unresolved record, not a flipped one).
"""
from __future__ import annotations

import logging
from dataclasses import dataclass, field

import numpy as np

from ancestry import pc_panel
from core.evidence import EvidenceReader
from core.findings import EvidenceState

logger = logging.getLogger(__name__)

_CHR1_LENGTH = {248_956_422: "grch38", 249_250_621: "grch37"}
#: the share of the panel a callset must read for the projection to be worth drawing (the projection itself has its own floor in `pc_model`)
MIN_READ_FRACTION = 0.5


@dataclass
class CallsetDosage:
    dosage: np.ndarray
    build: str = ""
    n_panel: int = 0
    n_read: int = 0
    variant_reads: int = 0
    refblock_reads: int = 0
    unread: dict[str, int] = field(default_factory=dict)       # reason -> count
    reason: str = ""

    @property
    def usable(self) -> bool:
        """True when hom-ref could be told from not-covered (blocks seen) and enough of the panel was read."""
        return bool(self.build) and self.refblock_reads > 0 and self.n_read >= MIN_READ_FRACTION * max(1, self.n_panel)

    def as_dict(self) -> dict:
        return {"build": self.build, "n_snps_in_panel": self.n_panel, "n_snps_read": self.n_read, "variant_reads": self.variant_reads,
                "reference_block_reads": self.refblock_reads, "unread_by_reason": dict(self.unread), "usable": self.usable, "reason": self.reason}


def callset_build(path: str) -> str:
    """'grch37' or 'grch38' from the file's chr1 contig length, or '' when the header does not say."""
    try:
        import pysam
        with pysam.VariantFile(str(path)) as vf:
            for c in vf.header.contigs.values():
                if str(c.name).replace("chr", "") == "1" and c.length:
                    return _CHR1_LENGTH.get(int(c.length), "")
    except (ImportError, OSError, ValueError):
        return ""
    return ""


def callset_dosage(panel: pc_panel.PcPanel, path: str, build: str = "") -> CallsetDosage:
    """ALT counts at the panel's SNPs for the person in this VCF/gVCF (single sample), NaN where unread. `build` overrides the header (a caller who knows it)."""
    n = panel.n_snps
    out = CallsetDosage(np.full(n, np.nan), build="", n_panel=n)
    b = (build or callset_build(path)).lower()
    if b not in ("grch37", "grch38"):
        out.reason = "the file's genome build could not be told from its header (chr1 contig length), so it was not read"
        return out
    out.build = b
    tab = panel.position_table(b)
    unread = {"no record": 0, "reference block below the depth floor": 0, "low-quality call": 0, "alleles are not the panel's": 0, "no contig": 0}
    reader = EvidenceReader(str(path), "GRCh38" if b == "grch38" else "GRCh37")
    try:
        if not reader.available:
            out.reason = "the file is not indexed (a .tbi or .csi is needed for point lookups)"
            out.build = ""
            return out
        for r in tab.itertuples(index=False):
            ev = reader.at(str(r.chrom), int(r.pos), str(r.ref), str(r.alt))
            st = ev.state
            if ev.evidence_source == "absent":
                unread["no contig" if reader.resolve_contig(str(r.chrom)) is None else "no record"] += 1
            elif ev.evidence_source == "reference_block":
                if st == EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE:
                    out.dosage[r.index] = 0.0
                    out.refblock_reads += 1
                else:
                    unread["reference block below the depth floor"] += 1
            elif st == EvidenceState.POSITIVE:
                out.dosage[r.index] = float(ev.alt_dosage)
                out.variant_reads += 1
            elif st == EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE and _only_ref_and_panel_alleles(ev, str(r.ref), str(r.alt)):
                out.dosage[r.index] = 0.0
                out.variant_reads += 1
            elif st == EvidenceState.LOW_QUALITY:
                unread["low-quality call"] += 1
            else:
                unread["alleles are not the panel's"] += 1
    finally:
        reader.close()
    out.n_read = int(np.sum(~np.isnan(out.dosage)))
    out.unread = {k: v for k, v in unread.items() if v}
    if not out.refblock_reads:
        out.reason = "the file holds no reference blocks (a variants-only VCF), so homozygous reference cannot be told from not covered"
    return out


def _only_ref_and_panel_alleles(ev, ref: str, alt: str) -> bool:
    """A record that exists at the SNP but carries no copy of the panel's ALT is hom-ref for it only when its genotype is 0/0: a het with some OTHER alt is not."""
    g = str(ev.genotype or "")
    alleles = {a for a in g.replace("|", "/").split("/") if a}
    return bool(alleles) and alleles <= {"0"} and str(ev.ref).upper() == ref.upper()
