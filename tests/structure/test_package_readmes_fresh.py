# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The generated module table in each package README matches the code.

After adding, moving or renaming a module, regenerate the reachability map (`python -m tools.production_reachability
--write`) and then the tables (`python -m tools.dev.package_tables`).
"""
from tools.dev import package_tables


def test_package_readme_tables_are_current():
    assert package_tables.main(["--check"]) == 0, "run `python -m tools.dev.package_tables` and commit the result"
