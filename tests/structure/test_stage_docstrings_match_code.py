# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Each pipeline stage's "Reads:" and "Writes:" docstring lines name exactly what its code loads and saves.

Reads = the names the stage takes from the `RunContext` (its `if "x" in ctx:` lines and any direct `ctx.x`);
Writes = the names in its `ctx.save(...)` call. The stage table and `CONNECTIONS.md` are read from these.
"""
import ast
import re

import pytest

from tools.dev import connections

STAGES = connections._stages()


def _doc_names(doc: str, label: str) -> set[str]:
    m = re.search(rf"^\s*{label}:\s*(.*)$", doc, re.M)
    text = m.group(1) if m else ""
    if text.startswith("nothing"):
        return set()
    return {x.strip(" .") for x in text.split(",") if x.strip(" .")}


@pytest.mark.parametrize("number,module", STAGES, ids=[m.rsplit(".", 1)[-1] for _, m in STAGES])
def test_reads_and_writes_lines_match_the_code(number, module):
    tree = connections._parse(connections._module_file(module))
    fn = connections._run_function(tree, "run")
    doc = ast.get_docstring(fn) or ""
    assert _doc_names(doc, "Reads") == set(connections._loads(fn)), f"stage {number}: Reads line"
    assert _doc_names(doc, "Writes") == set(connections._saves(fn)), f"stage {number}: Writes line"
