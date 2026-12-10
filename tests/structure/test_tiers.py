# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`tests/tiers.json` (written by `python -m tools.dev.test_tiers`) names real test files, every test file has a tier,
smoke is part of core and holds every structure check, and the tiers table in tests/README.md matches the file."""
import json
from pathlib import Path

from tools.dev import test_tiers as tiers_tool

ROOT = Path(__file__).resolve().parents[2]
TIERS = json.loads((ROOT / "tests" / "tiers.json").read_text())
MEASURE = "measure them and merge: pytest FILES --junitxml=new.xml; python -m tools.dev.test_tiers new.xml --merge"


def test_every_tier_file_exists():
    for tier in ("smoke", "core", "full_only", "unmeasured"):
        missing = [f for f in TIERS[tier] if not (ROOT / f).is_file()]
        assert not missing, f"{tier} names test files that do not exist: {missing} (python -m tools.dev.test_tiers --merge)"


def test_smoke_is_part_of_core():
    assert set(TIERS["smoke"]) <= set(TIERS["core"])


def test_every_structure_check_is_in_smoke():
    structure = {p.relative_to(ROOT).as_posix() for p in (ROOT / "tests" / "structure").glob("test_*.py")}
    missing = sorted(structure - set(TIERS["smoke"]))
    assert not missing, f"structure checks missing from smoke: {missing}; {MEASURE}"


def test_every_test_file_has_a_tier():
    """A file in no list runs only in a plain `pytest`, without anyone deciding that it should."""
    listed = set(TIERS["core"]) | set(TIERS["full_only"]) | set(TIERS["unmeasured"])
    missing = sorted(set(tiers_tool.test_files()) - listed)
    assert not missing, f"test files in no tier: {missing}; {MEASURE}"


def test_the_readme_table_matches_the_tiers():
    assert tiers_tool.readme_is_current(), "the tiers table in tests/README.md is stale: python -m tools.dev.test_tiers --merge"
