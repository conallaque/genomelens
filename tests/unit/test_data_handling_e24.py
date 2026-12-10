# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E24 (ranking B6): the data-handling sheet says what the program does, and a test holds each statement to the code.

`docs/DATA_HANDLING.md` answers a partner's fifth question, where the data goes. A sheet like that is worth only as much as its facts, and its facts are file names, folders, flags, environment variables, classes,
permissions and refusals, all of which the code can be asked. The tests recompute the run-files table from the run index, find every location, flag and variable the page names in the code (and fix the four
variables it names), read the classes and trust values from the emission module, measure the permissions it states (the library's run folders are mode 700 and a personal run's files mode 600, since E36), ask the privacy guard and git about what the page says they refuse, and check that every test the page cites exists. Each fails against a sheet that drifts. Synthetic inputs only.
"""
from __future__ import annotations

import contextlib
import inspect
import io
import os
import re
import subprocess
from pathlib import Path

import pytest

with contextlib.redirect_stdout(io.StringIO()):
    import cli
    from core import artifact_emission as ae
    from core import execution_provenance, imputation, paths, personal_run, read_slices
    from report import run_index
    from risk import variant_watch
    from serve import runs
from tools.dev import privacy_guard

ROOT = Path(__file__).resolve().parents[2]
TEXT = (ROOT / "docs" / "DATA_HANDLING.md").read_text(encoding="utf-8")
START, END = "<!-- run-files:start -->", "<!-- run-files:end -->"


def _section(heading: str) -> str:
    return re.search(rf"^## {re.escape(heading)}\n(.*?)(?=^## |\Z)", TEXT, re.S | re.M).group(1)


# ── the run-files table ──────────────────────────────────────────────────────────────────────────────────────────────────
def _run_files_table() -> str:
    by: dict[str, list[str]] = {}
    for name, entry in run_index.CATALOG.items():
        by.setdefault(entry.group, []).append(name)
    rows = ["| Group | Files |", "|---|---|"]
    rows += [f"| {heading} | " + ", ".join(f"`{n}`" for n in by[key]) + " |" for key, heading, _note in run_index.GROUPS if by.get(key)]
    return "\n".join(rows)


def test_the_run_files_table_is_the_run_indexs_catalog():
    assert TEXT.count(START) == TEXT.count(END) == 1
    written = TEXT.split(START, 1)[1].split(END, 1)[0].strip()
    assert written == _run_files_table(), "regenerate the table between the run-files markers from report.run_index.CATALOG"


def test_the_working_files_the_index_never_lists_are_named():
    assert variant_watch.CARRIED_NAME in TEXT and variant_watch.READABLE_NAME in TEXT
    assert {"ANALYSIS_CACHE", "GENOTYPE_INTERMEDIATE"} <= run_index._WORKING_KINDS, "the index still leaves working files out, which the page says"


# ── locations ────────────────────────────────────────────────────────────────────────────────────────────────────────────
def test_every_location_the_page_names_is_where_the_code_puts_it():
    assert paths.HOME_ENV in TEXT and personal_run.RUN_ROOT_ENV in TEXT
    assert f"{personal_run.DEFAULT_RUN_ROOT.name}/web/<run id>/" in TEXT and f"{personal_run.DEFAULT_RUN_ROOT.name}/<run id>/" in TEXT
    assert paths.reference_dir().name + "/" in TEXT and paths.failed_categories_path().name in TEXT
    for sub in personal_run.PrivateRunDir(root=Path("x"), run_id="r").as_dict()["subdirs"]:
        assert f"`{sub}/`" in TEXT, sub
    work_folders = re.findall(r"~/fastq-work[^\s`)]*", TEXT)
    assert len(work_folders) >= 2 and set(work_folders) == {"~/fastq-work.nosync/<sample>"}, work_folders
    assert "Path.home() / \"fastq-work.nosync\" / sample" in (ROOT / "core" / "fastq_input.py").read_text(encoding="utf-8")
    assert read_slices.ICLOUD_ROOTS == ("Desktop", "Documents") and "Desktop or Documents" in TEXT


def test_the_imputation_cache_file_is_the_shape_the_page_gives(tmp_path):
    source = tmp_path / "synthetic_genome.txt"
    source.write_text("rs0000001\t1\t100\tAA\n")
    with pytest.MonkeyPatch.context() as mp:
        mp.setattr(imputation, "CACHE_DIR", tmp_path / "cache")
        name = imputation.cache_path_for(str(source)).name
    assert re.fullmatch(r"imputed_[0-9a-f]{16}\.parquet", name) and f"{imputation.CACHE_DIR.name}/imputed_<16 hex>.parquet" in TEXT


def test_the_web_pages_run_folder_has_the_files_the_page_lists(tmp_path):
    store = runs.RunStore(tmp_path / "runs")
    run = store.create()
    folder = store.folder(run["id"])
    assert (folder / "run.json").is_file() and (folder / "inputs").is_dir() and (folder / "output").is_dir()
    for name in ("`inputs/`", "`output/`", "`run.json`", "`run.log`"):
        assert name in TEXT, name
    assert '"run.log"' in inspect.getsource(runs), "the runner still writes the console log the page names"


# ── the environment variables ───────────────────────────────────────────────────────────────────────────────────────────
def test_every_environment_variable_the_page_names_exists_and_the_page_names_them_all():
    named = set(re.findall(r"GENOMELENS_[A-Z_]+", TEXT))
    assert named == {paths.HOME_ENV, personal_run.RUN_ROOT_ENV, "GENOMELENS_PROMPT_AUDIT", "GENOMELENS_DUMP_MT_INPUTS"}, named
    assert "GENOMELENS_PROMPT_AUDIT" in (ROOT / "core" / "ollama.py").read_text(encoding="utf-8")
    assert "GENOMELENS_DUMP_MT_INPUTS" in (ROOT / "econ" / "voi" / "value_of_information.py").read_text(encoding="utf-8")


def test_every_flag_the_page_names_is_a_flag_of_the_command():
    flags = {opt for action in cli.build_parser()._actions for opt in action.option_strings}
    named = set(re.findall(r"`(--[a-z][a-z0-9-]*)`", TEXT))
    assert {"--output", "--no-ai", "--pdf", "--pdf-desktop", "--impute", "--work-dir", "--retry-failed"} <= named
    assert named <= flags, sorted(named - flags)


# ── classes, trust and the cloud-synced folders ──────────────────────────────────────────────────────────────────────────
def test_the_classes_and_destination_trust_values_are_the_programs():
    for member in [*ae.DataClassification, *ae.DestinationTrust]:
        assert f"`{member.value}`" in TEXT, member.value
    shouted = {name for name in re.findall(r"`([A-Z][A-Z_]{3,})`", TEXT) if not name.startswith("GENOMELENS_")}
    known = {m.value for m in [*ae.DataClassification, *ae.DestinationTrust]}
    assert shouted <= known, f"the page names a class or trust value the program does not have: {sorted(shouted - known)}"


def test_the_cloud_synced_folders_the_page_names_are_the_ones_the_boundary_records():
    folders = {prefix.name for prefix in ae._SYNCED_PREFIXES}
    assert folders == {"Desktop", "Documents", "Mobile Documents", "Dropbox", "Google Drive", "OneDrive"}, folders
    for shown in ("Desktop", "Documents", "iCloud Drive", "Dropbox", "Google Drive", "OneDrive"):
        assert shown in _section("How each write is accounted for"), shown


def test_the_cloud_model_markers_the_page_names_are_the_programs():
    for mark in execution_provenance._CLOUD_MARKERS:
        assert f"`{mark}`" in TEXT or f"`{mark}` " in TEXT or mark in TEXT, mark
    assert all(execution_provenance.model_is_cloud(f"m{mark}x") for mark in execution_provenance._CLOUD_MARKERS)


# ── permissions, measured ─────────────────────────────────────────────────────────────────────────────────────────
def _mode(path: Path) -> int:
    return path.stat().st_mode & 0o777


def test_the_web_pages_runs_folder_is_owner_only(tmp_path):
    store = runs.RunStore(tmp_path / "runs")
    assert _mode(store.web) == 0o700 and "mode 700" in TEXT


def test_the_librarys_run_folder_is_owner_only_as_the_page_says(tmp_path):
    """E36 (ledger E-324) hardened it: the run folder and its three subfolders are mode 700, whatever the umask."""
    old = os.umask(0o022)
    try:
        made = personal_run.PrivateRunDir(root=tmp_path, run_id="run-0").create()
    finally:
        os.umask(old)
    assert _mode(made) == 0o700 and all(_mode(made / sub) == 0o700 for sub in ("logs", "checkpoints", "artifacts"))
    assert "created owner-only (mode 700), the run folder and its three subfolders" in TEXT


def test_the_boundary_writes_a_personal_runs_files_owner_only_as_the_page_says(tmp_path):
    ae.reset()
    ae.establish(established_by="e24", classification=ae.DataClassification.PRIVATE_PERSONAL, private_roots=[tmp_path])
    old = os.umask(0o022)
    try:
        made = ae.emit_text(tmp_path / "report.txt", "x", writer_id="e24", artifact_kind=ae.ArtifactKind.HTML_REPORT)
    finally:
        os.umask(old)
        ae.reset()
    assert _mode(made) == 0o600
    assert "every file the program writes, or a PDF renderer or the imputation cache writes for it, is mode 600" in TEXT
    assert "A run of synthetic or public data keeps the system's default modes." in TEXT


# ── what the guard and git refuse ───────────────────────────────────────────────────────────────────────────────────────
def _refused(path: str) -> bool:
    return bool(privacy_guard.check([path]))


def test_the_guard_refuses_what_the_page_says_it_refuses():
    cache = f"{imputation.CACHE_DIR.name}/imputed_0123456789abcdef.parquet"
    refused = ["report.html", "allergy.json", "genome.vcf.gz", "sample.bam", cache, paths.failed_categories_path().name,
               "private_runs/web/run-1/inputs/raw.txt", "analysis_runs/run-1/b.json", ".genomelens_runs/a.json"]
    assert [p for p in refused if not _refused(p)] == []
    for folder in ("private_runs/", "analysis_runs/", ".genomelens_runs/"):
        assert f"`{folder}`" in TEXT, folder


def test_git_ignores_what_the_page_says_it_ignores():
    probes = ["report.html", "allergy.json", "private_runs/web/run-1/run.json", f"{imputation.CACHE_DIR.name}/imputed_0123456789abcdef.parquet", paths.failed_categories_path().name]
    done = subprocess.run(["git", "check-ignore", "--stdin"], cwd=ROOT, input="\n".join(probes), capture_output=True, text=True)
    assert set(done.stdout.split()) == set(probes)


def test_the_hook_command_the_page_gives_is_the_one_in_the_privacy_rules():
    assert "git config core.hooksPath .githooks" in TEXT and "git config core.hooksPath .githooks" in (ROOT / "PRIVACY.md").read_text(encoding="utf-8")
    assert (ROOT / ".githooks" / "pre-commit").is_file()


# ── the tests the page cites ────────────────────────────────────────────────────────────────────────────────────────────
def test_every_test_the_page_cites_exists():
    cited = re.findall(r"`(tests/[A-Za-z0-9_/]+\.py)(?:::(test_[A-Za-z0-9_]+))?`", _section("Checks"))
    assert len(cited) >= 8, "non-vacuity: the Checks section cites its tests"
    for file, name in cited:
        path = ROOT / file
        assert path.is_file(), file
        if name:
            assert f"def {name}(" in path.read_text(encoding="utf-8"), f"{file}::{name}"
