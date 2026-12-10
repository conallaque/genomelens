# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E36 (ledger E-324): what a run of a person's data writes is readable by its owner only.

Before, only the local web page's `web/` folder was created owner-only. The library's private run folders were a plain `mkdir`, and every file the command line writes through the emission boundary, or that a PDF renderer
or the parquet writer writes for it, took the system's default permissions (755 and 644 under a default macOS umask), so another account on a shared machine could read a person's report. Now the run folder and its
three subfolders are mode 700, and a file the boundary writes for a run that treats its data as personal is created mode 600 before its first byte is written, whatever the umask. What another program writes is made 600
once it finishes (`keep_owner_only`), and a run of synthetic or public data keeps the system's default modes. Every test runs under a permissive umask, so none passes by the umask's grace. Synthetic inputs only.
"""
from __future__ import annotations

import ast
import contextlib
import io
import os
from pathlib import Path

import pytest

with contextlib.redirect_stdout(io.StringIO()):
    from core import artifact_emission as ae
    from core import imputation, pdf_export, personal_run

ROOT = Path(__file__).resolve().parents[2]
KW = dict(writer_id="e36", artifact_kind=ae.ArtifactKind.HTML_REPORT)
PERSONAL, SYNTHETIC = ae.DataClassification.PRIVATE_PERSONAL, ae.DataClassification.SYNTHETIC_PUBLIC


def _mode(path: Path) -> int:
    return path.stat().st_mode & 0o777


@pytest.fixture(autouse=True)
def _permissive_umask_and_a_clean_boundary():
    ae.reset()
    old = os.umask(0o022)
    yield
    os.umask(old)
    ae.reset()


def _establish(tmp_path: Path, classification: ae.DataClassification) -> None:
    ae.establish(established_by="e36", classification=classification, private_roots=[tmp_path])


def test_a_run_folder_and_its_subfolders_are_mode_700_whatever_the_umask(tmp_path):
    for umask in (0o022, 0o000):
        old = os.umask(umask)
        try:
            made = personal_run.PrivateRunDir(root=tmp_path, run_id=f"run-{umask}").create()
        finally:
            os.umask(old)
        assert _mode(made) == 0o700 and all(_mode(made / sub) == 0o700 for sub in ("logs", "checkpoints", "artifacts"))


def test_a_run_folder_an_earlier_version_made_wider_is_narrowed(tmp_path):
    run = tmp_path / "run-old"
    for folder in (run, run / "logs", run / "checkpoints", run / "artifacts"):
        folder.mkdir(parents=True)
        folder.chmod(0o755)
    personal_run.PrivateRunDir(root=tmp_path, run_id="run-old").create()
    assert _mode(run) == 0o700 and all(_mode(run / sub) == 0o700 for sub in ("logs", "checkpoints", "artifacts"))


@pytest.mark.parametrize("umask", [0o022, 0o000])
def test_every_writer_of_the_boundary_creates_a_personal_file_mode_600(tmp_path, umask):
    _establish(tmp_path, PERSONAL)
    os.umask(umask)
    made = [
        ae.emit_text(tmp_path / "a.txt", "text", **KW),
        ae.emit_bytes(tmp_path / "b.bin", b"bytes", **KW),
        ae.emit_json(tmp_path / "c.json", {"k": 1}, **KW),
    ]
    with ae.open_for_write(tmp_path / "d.txt", **KW) as fh:
        fh.write("streamed")
    made.append(tmp_path / "d.txt")
    handle = ae.authorized_open(tmp_path / "e.txt", **KW)
    handle.write("pooled")
    handle.close()
    made.append(tmp_path / "e.txt")
    source = tmp_path / "src.txt"
    source.write_text("copy me")
    source.chmod(0o644)
    made.append(ae.emit_copy(source, tmp_path / "f.txt", **KW))
    assert [_mode(p) for p in made] == [0o600] * len(made), {p.name: oct(_mode(p)) for p in made}


def test_a_file_that_already_exists_wider_is_narrowed_before_the_data_is_written(tmp_path, monkeypatch):
    _establish(tmp_path, PERSONAL)
    target = tmp_path / "report.html"
    target.write_text("old")
    target.chmod(0o644)
    seen = []
    original = Path.write_text

    def spy(self, *args, **kwargs):
        seen.append(_mode(self))        # the mode at the moment the data is written
        return original(self, *args, **kwargs)

    monkeypatch.setattr(Path, "write_text", spy)
    ae.emit_text(target, "personal data", **KW)
    assert seen == [0o600] and target.read_text() == "personal data" and _mode(target) == 0o600


def test_a_new_file_is_never_wider_than_600_when_its_first_byte_is_written(tmp_path, monkeypatch):
    _establish(tmp_path, PERSONAL)
    seen = []
    original = Path.write_bytes

    def spy(self, data):
        seen.append(_mode(self))
        return original(self, data)

    monkeypatch.setattr(Path, "write_bytes", spy)
    ae.emit_bytes(tmp_path / "x.bin", b"personal", **KW)
    assert seen == [0o600]


def test_a_run_of_synthetic_data_keeps_the_default_modes(tmp_path):
    _establish(tmp_path, SYNTHETIC)
    made = ae.emit_text(tmp_path / "a.txt", "synthetic", **KW)
    assert _mode(made) == 0o644
    ae.keep_owner_only(made)
    assert _mode(made) == 0o644


def test_an_artifact_the_writer_argues_has_no_personal_content_keeps_the_default_modes(tmp_path):
    _establish(tmp_path, PERSONAL)
    made = ae.emit_text(tmp_path / "doc.txt", "a template", sensitivity=ae.ArtifactSensitivity.NO_PERSONAL_CONTENT, rationale="a blank form", **KW)
    assert _mode(made) == 0o644


def test_keep_owner_only_narrows_what_another_program_wrote_and_does_nothing_without_an_establishment(tmp_path):
    written = tmp_path / "from-another-program.pdf"
    written.write_bytes(b"%PDF")
    written.chmod(0o644)
    ae.keep_owner_only(written)                     # no establishment: nothing is known about the data, so nothing is changed
    assert _mode(written) == 0o644
    _establish(tmp_path, PERSONAL)
    ae.keep_owner_only(written)
    assert _mode(written) == 0o600
    ae.keep_owner_only(tmp_path / "does-not-exist.pdf")   # best effort: a missing file is not an error


def test_the_pdf_dispatcher_makes_a_personal_pdf_owner_only_whichever_backend_wrote_it(tmp_path, monkeypatch):
    def fake_backend(*, html_path, pdf_path, **_):
        Path(pdf_path).write_bytes(b"%PDF-fake")
        os.chmod(pdf_path, 0o644)                   # what a renderer's own writer leaves
        return "PDF written"

    monkeypatch.setattr(pdf_export, "weasyprint_available", lambda: True)
    monkeypatch.setattr(pdf_export, "html_to_pdf", fake_backend)
    for classification, expected in ((PERSONAL, 0o600), (SYNTHETIC, 0o644)):
        ae.reset()
        _establish(tmp_path, classification)
        pdf = tmp_path / f"{classification.value}.pdf"
        pdf_export.smart_html_to_pdf(tmp_path / "report.html", pdf)
        assert _mode(pdf) == expected, classification


def test_the_imputation_cache_is_owner_only_for_a_personal_run(tmp_path, monkeypatch):
    pd = pytest.importorskip("pandas")
    pytest.importorskip("pyarrow")
    cache = tmp_path / "imputed_x.parquet"
    monkeypatch.setattr(imputation, "cache_path_for", lambda _input: cache)
    _establish(tmp_path, PERSONAL)
    imputation.save_cache("input.txt", pd.DataFrame({"rsid": ["rs1"], "dosage": [1.0]}))
    assert cache.exists() and _mode(cache) == 0o600


_NOT_PRODUCTION = {"tests", "tools", "validation", "benchmarks", "docs", "data", "reference", "private_runs", ".git", "build", "dist"}


def test_every_module_that_hands_a_path_to_another_writer_also_narrows_the_result():
    """A new external writer (a subprocess, a C library) must call `keep_owner_only` when it finishes, or a personal file it writes keeps the default mode."""
    def calls(tree: ast.AST) -> set[str]:
        return {n.func.id if isinstance(n.func, ast.Name) else n.func.attr for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Name | ast.Attribute)}

    external, missing = [], []
    for path in sorted(ROOT.rglob("*.py")):
        rel = path.relative_to(ROOT)
        if rel.parts[0] in _NOT_PRODUCTION or path.name == "artifact_emission.py" or any(part.startswith(".") for part in rel.parts):
            continue
        used = calls(ast.parse(path.read_text(encoding="utf-8")))
        if "authorize_external_write" in used:
            external.append(str(rel))
            if "keep_owner_only" not in used:
                missing.append(str(rel))
    assert external == ["core/imputation.py", "core/pdf_export.py"], external
    assert not missing, f"these modules authorize another program's write and never narrow the file afterward: {missing}"


def test_the_page_that_states_the_modes_says_what_this_change_does():
    text = " ".join((ROOT / "docs" / "DATA_HANDLING.md").read_text(encoding="utf-8").split())
    assert "created owner-only (mode 700), the run folder and its three subfolders" in text
    assert "every file the program writes, or a PDF renderer or the imputation cache writes for it, is mode 600" in text
    assert "default permissions" not in text, "the page must no longer state the default permissions as a limit"
