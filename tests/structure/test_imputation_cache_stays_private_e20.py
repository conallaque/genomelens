# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E20 (ledger E-320): the imputation cache stays out of git.

`core/imputation.py` saves the genotypes imputed for a person to `<home>/cache/imputed_<hash of the input file>.parquet`. With `GENOMELENS_HOME` unset the home is the checkout itself, so the file sits
inside the working tree (`tests/unit/test_genomelens_home.py` pins that default). The emission layer already treats the folder as private (`pipeline/stages/setup.py` names it a private root), but
the two nets that stop a commit did not know the name: `.gitignore` had no `cache/` and the privacy guard had no rule for it, so `git add -A` after an imputed run staged a person's imputed genotypes
and the guard passed them ("1 path checked, none refused"). `test_run_outputs_stay_private.py` covers what a run writes beside the report, not this file. The name is taken from the module's own
function, and each test below fails without the two rules. Synthetic inputs only: the input file is two lines of invented text.
"""
import re
import subprocess
from pathlib import Path

import pytest

from core import imputation
from tools.dev import privacy_guard

ROOT = Path(__file__).resolve().parents[2]


@pytest.fixture(scope="module")
def cache_name(tmp_path_factory) -> str:
    """The file name `cache_path_for` gives an input file, with the cache folder moved to a temp folder so the test writes nothing in the checkout."""
    tmp = tmp_path_factory.mktemp("e20")
    source = tmp / "synthetic_genome.txt"
    source.write_text("rs0000001\t1\t100\tAA\nrs0000002\t1\t200\tAG\n")
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(imputation, "CACHE_DIR", tmp / "cache")
        return imputation.cache_path_for(str(source)).name


def _where_the_checkout_puts_it(name: str) -> str:
    """Relative to the repository root, where the default home (the checkout) puts the file."""
    return f"{imputation.CACHE_DIR.name}/{name}"


def _ignored(paths: list[str]) -> set[str]:
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input="\n".join(paths), capture_output=True, text=True)
    return set(done.stdout.split())


def test_the_cache_file_has_the_name_the_rules_assume(cache_name):
    """The rules name this shape: change them with the cache, or this fails first."""
    assert re.fullmatch(r"imputed_[0-9a-f]{16}\.parquet", cache_name), cache_name
    assert imputation.CACHE_DIR.name == "cache"


def test_git_ignores_the_cache_file_where_the_default_home_puts_it(cache_name):
    path = _where_the_checkout_puts_it(cache_name)
    assert path in _ignored([path]), f"add the imputation cache to .gitignore: {path} would be staged by `git add -A`"


def test_git_ignores_a_copy_of_the_cache_file_wherever_it_lands(cache_name):
    paths = [cache_name, f"out/{cache_name}", f"private_runs/a_run/{cache_name}"]
    missing = [p for p in paths if p not in _ignored(paths)]
    assert not missing, f"`imputed_*.parquet` must be ignored in every folder: {missing}"


def test_the_privacy_guard_refuses_the_cache_file(cache_name):
    paths = [_where_the_checkout_puts_it(cache_name), cache_name, f"out/{cache_name}", f"cache/{cache_name.upper()}"]
    refused = {p for p, _ in privacy_guard.check(paths)}
    assert refused == set(paths), f"tools/dev/privacy_guard.py lets these through: {sorted(set(paths) - refused)}"


def test_the_guard_says_why(cache_name):
    (_, why), = privacy_guard.check([_where_the_checkout_puts_it(cache_name)])
    assert "imputation cache" in why and "genome" in why


def test_the_rule_is_narrow():
    """A synthetic fixture in the approved folder and a table of another name are not refused (the cache is the program's only parquet)."""
    allowed = ["tests/fixtures/synthetic/imputed_0123456789abcdef.parquet", "tests/fixtures/synthetic/panel.parquet",
               "data/reference_table.parquet", "docs/imputed_notes.md"]
    assert not privacy_guard.check(allowed), privacy_guard.check(allowed)
