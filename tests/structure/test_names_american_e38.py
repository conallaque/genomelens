# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E38 (ledger E-314): no new tracked path or production function or class name carries a British spelling.

The project's American-English rule and its scans read what files say, not what they are called, so eight tracked paths and eight production names (a module `data_licence`, a class `LicenceBucket`, a function `programme_cost`) kept
British spellings. This is a ratchet in the repository's own style: the names that exist today are listed here and may only go down. A new path or name with a British marker fails the test, and a listed one that no
longer exists fails it too, so the list is removed as each is renamed. The markers are British spellings that have an American form (licence, programme, colour, centre, organise, -elled and -elling, haem-, paediatric, ...);
"angioedema" is the American spelling and is not matched. A copy without git (an export) skips the test. Synthetic inputs only.
"""
from __future__ import annotations

import ast
import re
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]

#: British spellings that have an American form. `oedema` is anchored so that "angioedema" (already American) is not a hit.
MARKER = re.compile(
    r"licence|colour|behaviour|centre|organis(?!m)|recognis|catalogue|programme(?![rd])|defence|artefact|(?<![a-z])oedema|paediatric|haem[aeo]|anaem|leukaem|favour|honour|neighbour|tumour|oesophag|diarrhoea|foetal|aetiolog|"
    r"ischaem|gynaecolog|orthopaed|ageing|sulphur|aluminium|\banalyse\b|analysed|analysing|labelled|modelled|modelling|travelled|cancelled|\bfulfil\b|\benrol\b|learnt|whilst|amongst",
    re.I)

#: The tracked paths that carry a marker today (ledger E-314). Remove an entry when its file is renamed.
PATHS = frozenset({
    "core/data_licence.py",
    "tools/audit/dependency_licences.py",
    "tools/dependency_licences.py",
    "tests/unit/test_data_licence_registry.py",
    "tests/unit/test_drug_database_licence.py",
    "tests/unit/test_personal_sheet_assumptions_labelled.py",
    "tests/registry/test_rsid_denotes_labelled_variant.py",
    "tests/unit/test_variant_catalogue.py",
})

#: The production function and class names that carry a marker today: (file, name). Remove an entry when the name is changed.
NAMES = frozenset({
    ("core/caller_licensing.py", "LicenceBucket"),
    ("core/external_callers.py", "licence_file"),
    ("econ/pathways/eye/keratoconus_wgs.py", "programme_cost"),
    ("econ/research/multi_outcome.py", "is_material_and_unmodelled"),
    ("econ/research/multi_outcome.py", "unmodelled_harms"),
    ("econ/research/value_ledger.py", "replacement_testing_modelled"),
    ("tools/audit/dependency_licences.py", "_licence"),
    ("tools/demo/couple_genotypes.py", "cis_neighbours"),
})

_NOT_PRODUCTION = {"tests", "docs", "data", "reference", "validation", "private_runs"}


def _tracked() -> list[str]:
    try:
        out = subprocess.run(["git", "ls-files"], cwd=ROOT, capture_output=True, text=True, check=True).stdout
    except (OSError, subprocess.CalledProcessError):
        pytest.skip("not a git checkout")
    return [line for line in out.split("\n") if line]


def _paths_with_a_marker() -> set[str]:
    return {p for p in _tracked() if MARKER.search(p)}


def _names_with_a_marker() -> set[tuple[str, str]]:
    found = set()
    for path in _tracked():
        if not path.endswith(".py") or path.split("/")[0] in _NOT_PRODUCTION:
            continue
        try:
            tree = ast.parse((ROOT / path).read_text(encoding="utf-8"))
        except (OSError, SyntaxError, UnicodeDecodeError):
            continue
        found |= {(path, n.name) for n in ast.walk(tree) if isinstance(n, ast.FunctionDef | ast.AsyncFunctionDef | ast.ClassDef) and MARKER.search(n.name)}
    return found


def test_no_new_tracked_path_carries_a_british_spelling_and_the_list_only_goes_down():
    found = _paths_with_a_marker()
    new, stale = sorted(found - PATHS), sorted(PATHS - found)
    assert not new, f"a new path with a British spelling (rename it, or the owner's rule is broken by its name): {new}"
    assert not stale, f"these listed paths no longer exist or no longer carry a marker: remove them from PATHS: {stale}"


def test_no_new_production_name_carries_a_british_spelling_and_the_list_only_goes_down():
    found = _names_with_a_marker()
    new, stale = sorted(found - NAMES), sorted(NAMES - found)
    assert not new, f"a new function or class name with a British spelling: {new}"
    assert not stale, f"these listed names no longer exist or no longer carry a marker: remove them from NAMES: {stale}"


def test_the_marker_matches_the_british_forms_and_not_the_american_ones():
    british = ["data_licence", "LicenceBucket", "programme_cost", "colour_map", "unmodelled", "pulmonary_oedema", "paediatric_rows", "haemoglobin", "cis_neighbours", "cancelled", "organise"]
    american = ["data_license", "LicenseBucket", "program_cost", "color_map", "unmodeled", "angioedema", "pediatric_rows", "hemoglobin", "cis_neighbors", "canceled", "organize", "analyses", "programmer", "programmed", "organism", "model_organism", "organisms"]
    assert all(MARKER.search(w) for w in british), [w for w in british if not MARKER.search(w)]
    assert not any(MARKER.search(w) for w in american), [w for w in american if MARKER.search(w)]
