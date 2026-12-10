# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Explicit input, private output, nothing copied into the repository.

Two rules this repository previously broke:

  * a revision globbed `~/Desktop`, `~/Desktop/*` and `~` for `*.vcf.gz` and
    `*.bam` — a crawl of a home directory for genome files;
  * `interpret/runstore.py` persists per-batch `interpretations` (an LLM's
    reading of a person's genomic findings) and `analysis_runs/` was NOT
    gitignored. Measured before the fix: `git check-ignore
    analysis_runs/run-1/x.json` reported not ignored.
"""
from __future__ import annotations

import pathlib
import subprocess

import pytest

from core import personal_run as pr
from core.personal_run import InputRejected, resolve_input

ROOT = pathlib.Path(__file__).resolve().parent.parent.parent


@pytest.fixture
def genome(tmp_path):
    g = tmp_path / "synthetic.vcf.gz"
    g.write_bytes(b"\x1f\x8b" + b"0" * 200)
    (tmp_path / "synthetic.vcf.gz.tbi").write_bytes(b"idx")
    return g


# ── input is explicit, never discovered ──────────────────────────────────

def test_a_valid_explicit_path_is_accepted(genome) -> None:
    c = resolve_input(genome)
    assert c.path == genome and c.suffix == ".vcf.gz"
    assert c.index_path is not None and c.readable


@pytest.mark.parametrize("bad", ["~/Desktop/*.vcf.gz", "*.vcf.gz",
                                 "/data/genome?.vcf", "/x/[ab].vcf"])
def test_a_glob_is_refused(bad) -> None:
    """A pattern could match a file the operator did not mean."""
    with pytest.raises(InputRejected, match="glob"):
        resolve_input(bad)


@pytest.mark.parametrize("empty", [None, "", "   "])
def test_no_path_means_refuse_not_search(empty) -> None:
    with pytest.raises(InputRejected, match="explicit"):
        resolve_input(empty)


def test_a_directory_is_refused(tmp_path) -> None:
    """Picking a file out of a directory is discovery by another name."""
    with pytest.raises(InputRejected, match="directory"):
        resolve_input(tmp_path)


def test_there_is_no_search_or_latest_genome_helper() -> None:
    """Asserted on the module's surface: a discovery helper must not exist
    to be called by accident."""
    names = [n for n in dir(pr) if not n.startswith("_")]
    for banned in ("find", "search", "discover", "latest", "glob", "locate"):
        assert not [n for n in names if banned in n.lower()], (banned, names)


def test_the_module_contains_no_home_anchored_genome_path() -> None:
    src = (ROOT / "core" / "personal_run.py").read_text(encoding="utf-8")
    for line in src.splitlines():
        if "expanduser" not in line and "glob(" not in line:
            continue
        # expanduser on an OPERATOR-SUPPLIED path is correct; a literal
        # home path is not.
        assert "~/" not in line or "operator" in line.lower() or \
            line.strip().startswith("#"), line


# ── validation happens without parsing ──────────────────────────────────

def test_an_unsupported_format_is_refused(tmp_path) -> None:
    p = tmp_path / "notes.docx"
    p.write_bytes(b"x" * 10)
    with pytest.raises(InputRejected, match="unsupported format"):
        resolve_input(p)


def test_a_missing_index_is_refused_for_a_bgzipped_vcf(tmp_path) -> None:
    p = tmp_path / "g.vcf.gz"
    p.write_bytes(b"x" * 50)
    with pytest.raises(InputRejected, match="index"):
        resolve_input(p)


def test_an_empty_file_is_refused(tmp_path) -> None:
    p = tmp_path / "g.vcf"
    p.write_bytes(b"")
    with pytest.raises(InputRejected, match="empty"):
        resolve_input(p)


def test_validation_does_not_read_the_file(genome, monkeypatch) -> None:
    """§26: privacy validation precedes any parse, so the validator must
    not open the genome either."""
    real_open = pathlib.Path.open
    opened: list[str] = []

    def spy(self, *a, **kw):
        opened.append(str(self))
        return real_open(self, *a, **kw)

    monkeypatch.setattr(pathlib.Path, "open", spy)
    resolve_input(genome)
    assert str(genome) not in opened, f"the genome was opened: {opened}"


def test_a_file_inside_the_repo_is_flagged(tmp_path, monkeypatch) -> None:
    """Accepted with a warning, not refused — it is the operator's file and
    their choice — but they are told it risks being staged."""
    monkeypatch.setattr(pr, "ROOT", tmp_path)
    p = tmp_path / "inside.vcf"
    p.write_bytes(b"x" * 20)
    c = resolve_input(p)
    assert c.inside_repo
    assert any("INSIDE the repository" in n for n in c.notes)


# ── private output stays out of git ──────────────────────────────────────

def test_the_default_run_root_is_gitignored() -> None:
    assert pr.new_run().is_gitignored, (
        f"{pr.DEFAULT_RUN_ROOT} is NOT gitignored; a personal run would "
        f"leave private content stageable")


@pytest.mark.parametrize("probe", [
    "private_runs/r/report.html", "analysis_runs/run-1/x.json",
    "output/analysis_runs/run-1/b.json", ".genomelens_runs/a.json",
    "private_runs/deep/nested/out.pdf",
])
def test_every_private_output_location_is_ignored(probe) -> None:
    r = subprocess.run(["git", "check-ignore", "-q", probe], cwd=ROOT)
    assert r.returncode == 0, f"{probe} is NOT gitignored"


def test_a_synthetic_run_leaves_git_status_clean(tmp_path) -> None:
    """The acceptance test for §15: writing outputs must not dirty the tree. It runs in a scratch git repository that carries THIS checkout's `.gitignore`,
    with the default root's own folder name under it, so the test never makes `private_runs/` in the checkout: it used to, with mode 755, and left it behind,
    where another test's `git status --porcelain --ignored` snapshot (test_local_web's end-to-end run) could see it appear (ledger E-948)."""
    repo = tmp_path / "repo"
    repo.mkdir()
    subprocess.run(["git", "init", "-q", str(repo)], check=True)
    (repo / ".gitignore").write_text((ROOT / ".gitignore").read_text())

    def status() -> str:
        return subprocess.run(["git", "status", "--porcelain"], cwd=repo, capture_output=True, text=True).stdout

    before = status()
    run = pr.new_run(root=repo / pr.DEFAULT_RUN_ROOT.name, run_id="run-synthetic-test-probe")
    run.create()
    (run.path / "artifacts" / "report.html").write_text("<p>x</p>")
    (run.path / "logs" / "run.log").write_text("started\n")
    (run.path / "checkpoints" / "batch-1.json").write_text("{}")
    after = status()
    assert after == before, (
        "a private run dirtied the tree:\n"
        + "".join(set(after.splitlines()) - set(before.splitlines())))
    assert not (ROOT / "private_runs" / "run-synthetic-test-probe").exists()


def test_the_run_dir_has_the_mandated_subdirectories(tmp_path) -> None:
    run = pr.new_run(root=tmp_path, run_id="run-x")
    run.create()
    for sub in ("logs", "checkpoints", "artifacts"):
        assert (run.path / sub).is_dir(), sub
    assert run.as_dict()["run_id"] == "run-x"


def test_gitignore_status_is_asked_of_git_not_pattern_matched() -> None:
    """A hand-rolled matcher would disagree with git eventually, and the
    question that matters is what `git add` would actually do."""
    import inspect
    src = inspect.getsource(pr.PrivateRunDir.is_gitignored.fget)
    assert "check-ignore" in src


# ── nothing is copied into the repo ──────────────────────────────────────

def test_the_module_never_copies_the_input(tmp_path) -> None:
    """§14. A copy helper must not exist to be called by accident."""
    import inspect
    src = inspect.getsource(pr)
    for bad in ("shutil.copy", "shutil.move", "copyfile", "copy2"):
        assert bad not in src, bad


def test_a_runtime_checksum_is_opt_in_and_separated(genome) -> None:
    """The one place personal content is read for a non-analysis purpose,
    so the caller has to ask for it explicitly."""
    c = resolve_input(genome)
    digest = pr.runtime_checksum(c)
    assert len(digest) == 64
    # and it is not computed as a side effect of validation
    import inspect
    assert "runtime_checksum" not in inspect.getsource(pr.resolve_input)
