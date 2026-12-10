# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Connections the code's calls do not show, declared by hand for the connection map (`tools/dev/connections.py`).

Layer: outside the product (developer tooling). Two kinds:

- REPORT_TEXT_EDITS: a stage edits a document's HTML as text after it was built (searching for a marker or for
  `</body>`), so the edit is invisible from the page builders.
- GENERATED_DATA: a tool writes a data file that the program then reads, so the link between the tool's code and the
  report runs through a file. The program's readers are found from the code (`connections.py`); the writers are
  declared here from each tool's own description.

Every entry names text that must still be in the code (`anchor`; a builder must name its data path), and
`tests/structure/test_connections_seams.py` fails when one is gone, so this list cannot go stale silently.
"""
from __future__ import annotations

REPORT_TEXT_EDITS = [
    {"stage": "pipeline/stages/render.py", "anchor": "inject_report_section as _inject_supp",
     "what": "inserts the supplement section into the assembled main report by searching its text "
             "(`wellness/supplements.py::inject_report_section`)"},
    {"stage": "pipeline/stages/render.py", "anchor": 'html = html.replace("</body>", _style + _frag + "</body>", 1)',
     "what": "adds the batched interpretation to the main report just before `</body>`"},
    {"stage": "pipeline/stages/render.py", "anchor": "html = _reader_text(html)",
     "what": "rewrites the main report's reader-facing wording (`report/reader_text.py::reader_text`) before "
             "writing it"},
    {"stage": "pipeline/stages/consistency.py", "anchor": "_cur = _cur.replace(CANONICAL_ECON_SLOT, _canon_sec, 1)",
     "what": "reads the written main report back, fills `<!--GENOMELENS:CANONICAL-ECON-SLOT-->` with the canonical "
             "economics headline and writes it again"},
    {"stage": "pipeline/stages/documents.py",
     "anchor": 'cr_html = cr_html.replace("</body>", _rhv(econ_payload, standalone=True) + "</body>", 1)',
     "what": "adds the hypothetical-value section to the carrier report just before `</body>`"},
]

# data: the path under the repository root ("/" at the end for a folder); token: the string the program's code uses
# for it (a file name, or a folder name); built_by: the tools that write it; note: anything a reader must know.
GENERATED_DATA = [
    {"data": "data/pediatric_registry/", "token": "pediatric_registry",
     "built_by": ["tools/builders/build_pediatric_models.py", "tools/builders/add_pediatric_condition.py",
                  "tools/builders/merge_pediatric_dossier.py", "tools/builders/sync_pediatric_wiring.py",
                  "tools/builders/build_pediatric_age_rules.py", "tools/builders/build_pediatric_citations.py"],
     "note": "the calculation slots in `registry.json` and `economist_models.json` are generated from "
             "`econ/research/pediatric_models.py`, which runs only in tools: that is how the research models "
             "reach the report"},
    {"data": "data/allele_reconciliation.tsv", "token": "allele_reconciliation.tsv",
     "built_by": ["tools/builders/build_allele_reconciliation.py"],
     "note": "the program cites it as a provenance label (`risk/carrier_clinical.py`) but does not read it at run "
             "time; `core/curated_identity.py` explains why"},
    {"data": "data/allergy/", "token": "allergy", "built_by": ["tools/builders/build_allergy_registry.py"], "note": ""},
    {"data": "data/ancient_dna/", "token": "ancient_dna",
     "built_by": ["tools/builders/build_ancient_dna_reference.py"], "note": ""},
    {"data": "data/gene_detection/", "token": "gene_detection",
     "built_by": ["tools/builders/build_gene_detection_data.py", "tools/builders/build_urologic_conditions.py"],
     "note": ""},
    {"data": "data/urologic/", "token": "urologic",
     "built_by": ["tools/builders/build_urologic_hpo.py", "tools/builders/compile_urologic_evidence.py"], "note": ""},
    {"data": "data/cpic_cc0/", "token": "cpic_cc0", "built_by": ["scripts/build_cpic_cc0_tables.py"], "note": ""},
    {"data": "data/drug_database.json", "token": "drug_database.json", "built_by": ["scripts/refresh_cpic.py"],
     "note": ""},
    {"data": "data/dbsnp_alleles.tsv", "token": "dbsnp_alleles.tsv",
     "built_by": ["tools/builders/refresh_dbsnp_alleles.py"], "note": ""},
    {"data": "data/rsid_gene_map.tsv", "token": "rsid_gene_map.tsv", "built_by": ["tools/builders/refresh_rsid_map.py"],
     "note": ""},
    {"data": "data/rsid_grch38_coordinates.tsv", "token": "rsid_grch38_coordinates.tsv",
     "built_by": ["tools/builders/build_rsid_coordinates.py"], "note": ""},
    {"data": "data/mt_rcrs_reference.tsv", "token": "mt_rcrs_reference.tsv",
     "built_by": ["tools/builders/build_mt_reference.py"], "note": ""},
    {"data": "data/pgs_af/", "token": "pgs_af", "built_by": ["tools/builders/build_pgs_af_sidecar.py"], "note": ""},
    {"data": "data/nhanes/", "token": "nhanes", "built_by": ["tools/builders/build_nhanes_lipid_prior.py"],
     "note": ""},
    {"data": "data/econ/mortality/", "token": "mortality", "built_by": ["tools/builders/pin_ssa_life_table.py"],
     "note": ""},
    {"data": "data/literature_dossiers/", "token": "literature_dossiers",
     "built_by": ["tools/research/literature_dossier.py"], "note": ""},
    {"data": "data/clinvar_named_variants.tsv", "token": "clinvar_named_variants.tsv",
     "built_by": ["tools/builders/refresh_clinvar_variants.py"],
     "note": "read by the builders of the other identity tables, not by the program"},
    {"data": "data/multiallelic_intent.tsv", "token": "multiallelic_intent.tsv",
     "built_by": ["tools/builders/resolve_multiallelic_intent.py"],
     "note": "not read by the program; a unit test regenerates it into a temporary folder and compares the bytes"},
    {"data": "data/roh_backbone/", "token": "roh_backbone", "built_by": ["tools/builders/build_roh_backbone.py"],
     "note": "not read by the program; `tools/benchmark/validate_roh_backbone.py` and a unit test read them"},
]
