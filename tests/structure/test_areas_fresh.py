# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`econ/AREAS.md`, the index of the economics code by clinical topic, is current, and its matching rules hold.

Every gene the repository's own gene tables name must land in a topic, and a definition is filed by what its code
names, not by its docstring. After moving or renaming economics code, regenerate the index with
`python -m tools.dev.areas`.
"""
import ast

from tools.dev import areas


def test_the_area_index_is_current():
    assert areas.OUT.read_text() == areas.render(), "rerun `python -m tools.dev.areas` to rewrite econ/AREAS.md"


def test_every_gene_in_the_repositorys_gene_tables_lands_in_a_topic():
    covered = {g.upper() for t in areas.topics().values() for g in t.genes}
    missing = sorted(g for g in areas.gene_tables() if g.upper() not in covered)
    assert not missing, f"add these genes to a topic in tools/dev/areas.py: {missing}"


def test_a_short_gene_symbol_counts_only_in_upper_case():
    assert areas.gene_pattern("RET").search("RET variant") and not areas.gene_pattern("RET").search("ret = 0")
    assert not areas.gene_pattern("RET").search("RETURN")
    assert areas.gene_pattern("HFE").search("from econ.pathways.iron import hfe_degraaff2017 as _hfe")
    assert areas.gene_pattern("PALB2").search("palb2_surveillance") and areas.gene_pattern("CFTR").search("cftr_rows")


def test_a_docstring_does_not_file_a_definition():
    node = ast.parse('def f():\n    """Unlike BRCA2 carriers, this has nothing to do with them."""\n    return 1\n').body[0]
    assert "BRCA2" not in areas.tokens(node)
    node = ast.parse('def g():\n    return {"gene": "BRCA2"}\n').body[0]
    assert "BRCA2" in areas.tokens(node)
