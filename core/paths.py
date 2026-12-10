# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The repository root, as `SCRIPT_DIR` (historically the directory of `analyze.py`).

Layer: L0 foundation. Moved from `analyze.py` (restructure Phase 6); one level deeper, so `parents[1]`.

THE CODE AND THE DATA CAN LIVE APART (2026-11-22). `SCRIPT_DIR` is where the code is: the files that ship with it
(`data/`, the packages) are read from there. The data a run needs or makes, which never ships with the code, lives under
`home()`: the downloaded reference data (`reference/`), the private run folders (`private_runs/`) and the list of failed
interpretation categories (`failed_categories.json`). `GENOMELENS_HOME` names that folder, so an installed copy of the
code can keep its data outside the install. Unset or empty, it is `SCRIPT_DIR`, exactly as before.

An explicit variable for one folder still wins over the home: `GENOMELENS_PRIVATE_RUN_DIR` for the run folders
(`core/personal_run.py`) and `GENOMELENS_TOOLS_DIR` for the external tools (`core/external_callers.py`).

Each helper reads the environment when called. A module that binds a constant at import (`REF_DIR = reference_dir()`)
sees the variable as it was when the process started, which is when an operator sets it.
"""
import os
from pathlib import Path

# The repository root. Named SCRIPT_DIR because it was the directory of analyze.py.
SCRIPT_DIR = Path(__file__).parents[1]

#: The environment variable naming the folder that holds a run's data (see the module docstring).
HOME_ENV = "GENOMELENS_HOME"


def explicit_home() -> Path | None:
    """The data folder the operator named with `GENOMELENS_HOME`, or None when the variable is unset or blank (the data then lives in
    the checkout, where git can vouch for what it ignores)."""
    value = os.environ.get(HOME_ENV, "").strip()
    return Path(value).expanduser() if value else None


def home() -> Path:
    """The folder holding `reference/`, `private_runs/` and `failed_categories.json`: `GENOMELENS_HOME`, else the code's
    own folder (`SCRIPT_DIR`)."""
    return explicit_home() or SCRIPT_DIR


def reference_dir() -> Path:
    """The downloaded reference data (`python setup.py` fills it)."""
    return home() / "reference"


#: the pinned reference FASTA each build is read against, under `reference/genome/` (`python setup.py` downloads the GRCh38 one, and `--genome37` the hs37d5 one)
REFERENCE_FASTA_NAMES = {"grch38": "GRCh38.fa", "grch37": "hs37d5.fa"}


def reference_fasta(build: str = "grch38") -> Path:
    """The reference FASTA of `build` under the setup home (`GENOMELENS_HOME`, else this checkout), never a path beside the code that ignores the home. A build the program has no FASTA for raises KeyError."""
    return reference_dir() / "genome" / REFERENCE_FASTA_NAMES[str(build).lower()]


def failed_categories_path() -> Path:
    """Where `--retry-failed` finds the interpretation categories that failed on the last run."""
    return home() / "failed_categories.json"


#: What an installed copy says, and does not do, when `GENOMELENS_HOME` is not set.
NO_HOME_MESSAGE = (
    "This is an installed copy of GenomeLens, which keeps nothing in the folder it is installed in. Set "
    f"{HOME_ENV} to a folder for its reference data and runs, outside Desktop, Documents and iCloud Drive, for "
    f"example:\n    export {HOME_ENV}=~/genomelens-data\nthen download the reference data once with: genomelens setup --all")


def is_installed_copy() -> bool:
    """A copy installed from a built package: it carries the build record the package build writes
    (`core/build_info.json`) and has no `.git` of its own. A checkout, or an unpacked source archive, is not one."""
    return (SCRIPT_DIR / "core" / "build_info.json").is_file() and not (SCRIPT_DIR / ".git").exists()


def require_home() -> None:
    """Stop an installed copy that has no `GENOMELENS_HOME` before it reads or writes any data: its own folder is the
    install folder, which must never hold a person's reports, runs or downloads (decided in Lane C under the project's
    delegation, 2026-11-22: fail closed rather than pick a folder for the person). A checkout runs as it always has."""
    if is_installed_copy() and not os.environ.get(HOME_ENV, "").strip():
        raise SystemExit(NO_HOME_MESSAGE)
