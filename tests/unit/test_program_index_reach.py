# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The program index reaches what a newcomer looks for (index audit, 2026-11-12).

"Used by" follows names through re-export hubs to the real caller; every old module path is listed with its new home;
the front page lists every analysis; and a topic's citations from other code are only those near where it is named.
"""
from __future__ import annotations

import pytest

from tools.dev import program_index as pi


@pytest.fixture(scope="module")
def idx():
    return pi.build()


def test_every_product_directory_has_a_place_in_the_index():
    """`serve/` became a product directory in C7 without a slot in the index's package tables, and the generator then stopped with a
    ValueError on every branch that had it (found 2026-11-24, when the local CI gate ran it): a new product directory is added to both."""
    from tools.dev.code_metrics import PRODUCT_DIRS
    assert set(PRODUCT_DIRS) <= set(pi.PACKAGE_ORDER)
    assert set(pi.PACKAGE_ORDER) == set(pi.PACKAGE_TITLES)
    assert len(pi.PACKAGE_ORDER) == len(set(pi.PACKAGE_ORDER))


def test_a_stage_using_a_name_from_the_pipeline_hub_is_listed_as_a_user_of_the_real_module(idx):
    assert "pipeline/stages/ancestry.py" in idx.users["ancestry.pca"]
    assert "pipeline/stages/core_analyses.py" in idx.users["core.qc"]


def test_every_alias_is_listed_and_linked_to_its_code(idx):
    page = pi.render_aliases(idx)
    assert f"{len(idx.aliases)} aliases" in page
    assert "| `econ/health_economics.py` (`econ.health_economics`) | [`econ/totals/health_economics.py`]" in page


def test_the_front_page_lists_the_non_economic_analyses(idx):
    table = "\n".join(pi.render_analyses(idx))
    for value in ("intelligence_markers_result", "bloodwork_result", "ancestry_result", "read_findings_result"):
        assert f"`{value}`" in table
    assert "risk.intelligence_markers.analyze_intelligence_markers" in table


def test_a_citation_far_from_the_topic_does_not_count_for_it():
    import re
    patterns = [("LDLR", re.compile(r"\bLDLR\b"))]
    segment = "\n".join(["genes = ['LDLR']", *["x = 1"] * (pi.NEAR_LINES + 5), "# PMID 12345678"])
    far = segment.index("PMID")
    assert not pi._near_topic(segment, patterns, far)
    near = "genes = ['LDLR']  # PMID 12345678"
    assert pi._near_topic(near, patterns, near.index("PMID"))


def test_a_function_names_what_the_private_helpers_only_it_uses_name():
    """Phase 7 split long functions into private helpers, and a function's topic words moved into them; the feature
    pages then lost that function's callers and pipeline values. A helper one definition alone uses passes its
    tokens on (transitively); a helper two definitions use passes nothing; recursion ends."""
    import ast
    tree = ast.parse(
        "def _only_mine():\n    return 'HFE'\n"
        "def _shared():\n    return 'APOB'\n"
        "def public():\n    return _only_mine() + _shared()\n"
        "def other():\n    return _shared()\n"
        "def _inner():\n    return 'LDLR'\n"
        "def _middle():\n    return _inner()\n"
        "def top():\n    return _middle()\n"
        "def _a():\n    return _b()\n"
        "def _b():\n    return _a()\n")
    from tools.dev import areas
    nodes = pi.top_statements(tree)
    fs = pi.scan_file(tree)
    out = areas.with_sole_user_helpers(nodes, lambda n: fs.tokens.get(id(n), []))
    by = {n.name: out[id(n)] for n in nodes}
    assert "HFE" in by["public"] and "APOB" not in by["public"]
    assert "APOB" not in by["other"]
    assert "LDLR" in by["top"]
    assert by["_a"] and by["_b"]


def test_a_split_function_keeps_the_topics_of_its_helpers(idx):
    assert "familial_hypercholesterolemia" in idx.found[("pgx/interactions.py", "detect_interactions")]["topics"]
    assert "reproductive" in idx.found[("report/pages/economics/tables.py", "build_economics_html")]["topics"]
