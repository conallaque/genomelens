# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pharmacogenomics — drug-gene decisions.

    core         CPIC/DPWG star-allele calling and phenotype assignment
    simulation   Illustrative per-drug clearance and dose-factor modeling
    pharmgkb     ClinPGx clinical annotations (no direction of effect; see the
                 module docstring for why that limits what can be valued)
    top_drugs    The top-prescribed-drugs screen
    medications  Medication review against called phenotypes
    interactions Drug-drug and gene-drug interaction detection
    hla          HLA typing for drug-hypersensitivity risk
"""
