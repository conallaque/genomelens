# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Gene-level detection screens: every small variant a VCF carries in a condition's gene(s), named, classified and flagged.

    detect        the screen (`analyze_gene_detection`) and its result structure
    transcript    one MANE Select transcript: HGVS c./p. names, consequence class, exon/intron position
    clinvar_snapshot  vendored per-gene ClinVar records (benign through pathogenic, with VCV/RCV accessions)
    seq           strand-aware sequence primitives (normalization, translation)

Data lives in data/gene_detection and is rebuilt by tools/build_gene_detection_data.py. See detect.py for the design rules.
"""
from .detect import analyze_gene_detection, load_registry

__all__ = ["analyze_gene_detection", "load_registry"]
