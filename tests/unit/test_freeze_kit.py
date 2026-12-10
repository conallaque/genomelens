"""The freeze rehearsal kit (`tools/release/freeze_snapshot.py`, `freeze_tags.py`, `copyright_deposit.py`; 2026-11-26): what it writes is exactly what it says.

Every test builds a SYNTHETIC repository in a temporary folder (invented files, no personal data) and never touches the real one. The snapshot is made and then broken in each
way a snapshot can be broken, and `verify` must say so; the tag script is read as text and also run against a throwaway bare remote; the deposit pages are counted, blocked out
and checked for leaks.
"""
from __future__ import annotations

import io
import json
import os
import re
import subprocess
import tarfile
from pathlib import Path

import pytest

from tools.release import copyright_deposit as dep
from tools.release import freeze_snapshot as snap
from tools.release import freeze_tags as tags

ROOT = Path(__file__).resolve().parents[2]
ENV = {**os.environ, "GIT_CONFIG_GLOBAL": "/dev/null", "GIT_CONFIG_SYSTEM": "/dev/null", "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@example.invalid",
       "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@example.invalid"}


def sh(*args, cwd, check=True):
    return subprocess.run(args, cwd=cwd, env=ENV, capture_output=True, text=True, check=check)


def code(n: int, tag: str) -> str:
    return "".join(f"x_{tag}_{i} = {i}   # line {i}\n" for i in range(1, n + 1))


def make_repo(tmp_path: Path, files: dict[str, str] | None = None, executable=("run.sh",)) -> Path:
    repo = tmp_path / "repo"
    repo.mkdir(parents=True)
    sh("git", "init", "-q", "-b", "main", cwd=repo)
    base = {"core/version.py": 'RELEASE_NUMBER = "2.0"\nRELEASE_STATE = ""\n', "app.py": code(40, "app"), "pkg/a.py": code(30, "a"), "pkg/b.py": code(25, "b"),
            "run.sh": "#!/bin/sh\necho hi\n", "README.md": "# synthetic\n", "tests/test_a.py": "def test_a():\n    pass\n", ".gitignore": "ignored.txt\ncache/\n"}
    for name, text in {**base, **(files or {})}.items():
        path = repo / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    for name in executable:
        (repo / name).chmod(0o755)
    (repo / "link.py").symlink_to("app.py")
    sh("git", "add", "-A", cwd=repo)
    sh("git", "-c", "core.hooksPath=/dev/null", "commit", "-q", "-m", "synthetic", cwd=repo)
    (repo / "untracked.txt").write_text("never in a snapshot\n")
    (repo / "ignored.txt").write_text("never in a snapshot\n")
    (repo / "cache").mkdir()
    (repo / "cache" / "x.bin").write_bytes(b"\0\1\2")
    return repo


# ── the snapshot ─────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_snapshot_holds_exactly_the_tracked_files_and_verifies(tmp_path):
    repo = make_repo(tmp_path)
    out = tmp_path / "snap"
    manifest = snap.make(repo, "main", out)
    assert manifest["commit"] == sh("git", "rev-parse", "HEAD", cwd=repo).stdout.strip() and manifest["files"] == 9
    with tarfile.open(out / manifest["archive"]) as tf:
        members = {m.name.split("/", 1)[1] for m in tf.getmembers() if m.isfile() or m.issym()}
    tracked = set(sh("git", "ls-files", cwd=repo).stdout.split())
    assert members == tracked and not members & {"untracked.txt", "ignored.txt", "cache/x.bin"}          # nothing untracked or ignored got in
    assert snap.verify(out, repo) == [] and snap.verify(out) == []
    assert subprocess.run(["shasum", "-a", "256", "-c", "SHA256SUMS"], cwd=out, capture_output=True).returncode == 0     # the file a person checks by hand
    assert (out / "commit.txt").read_text().strip() == manifest["commit"]
    again = snap.make(repo, "main", tmp_path / "snap2")
    assert (tmp_path / "snap2" / again["archive"]).read_bytes() == (out / manifest["archive"]).read_bytes()      # the same commit gives the same bytes


def rewrite_archive(folder: Path, mutate) -> None:
    """Rewrite the snapshot's archive after `mutate(members: dict[name, (TarInfo, bytes|None)])`, and make SHA256SUMS agree (as a careful forger would)."""
    manifest = json.loads((folder / "MANIFEST.json").read_text())
    path = folder / manifest["archive"]
    with tarfile.open(path, "r:gz") as tf:
        header = dict(tf.pax_headers)
        members = {m.name: (m, tf.extractfile(m).read() if m.isfile() else None) for m in tf.getmembers()}
    mutate(members, manifest["prefix"])
    with tarfile.open(path, "w:gz", format=tarfile.PAX_FORMAT, pax_headers=header) as tf:
        for info, data in members.values():
            if data is None:
                tf.addfile(info)
            else:
                info.size = len(data)
                tf.addfile(info, io.BytesIO(data))
    resum(folder)


def resum(folder: Path) -> None:
    names = [line.split("  ", 1)[1] for line in (folder / "SHA256SUMS").read_text().splitlines()]
    (folder / "SHA256SUMS").write_text("".join(f"{snap.sha256_file(folder / n)}  {n}\n" for n in names))


@pytest.mark.parametrize(("what", "mutate", "expect"), [
    ("an extra file", lambda m, p: m.update({f"{p}/stolen.txt": (tarfile.TarInfo(f"{p}/stolen.txt"), b"x")}), "outside the tracked files"),
    ("a changed file", lambda m, p: m.update({f"{p}/app.py": (m[f"{p}/app.py"][0], b"x = 1\n")}), "content differs from the tree: app.py"),
    ("a missing file", lambda m, p: m.pop(f"{p}/pkg/a.py"), "in the tree and not in the unpacked archive: pkg/a.py"),
    ("a lost executable bit", lambda m, p: setattr(m[f"{p}/run.sh"][0], "mode", 0o644), "mode differs from the tree"),
    ("a path that climbs out", lambda m, p: m.update({"../escape.txt": (tarfile.TarInfo("../escape.txt"), b"x")}), "outside"),
])
def test_verify_notices_each_way_a_snapshot_can_be_broken(tmp_path, what, mutate, expect):
    repo = make_repo(tmp_path)
    out = tmp_path / "snap"
    snap.make(repo, "main", out)
    rewrite_archive(out, mutate)                                                      # SHA256SUMS is made to agree: only the unpacking can notice
    problems = snap.verify(out, repo)
    assert any(expect in p for p in problems), (what, problems)


def test_verify_notices_a_flipped_byte_and_a_commit_that_does_not_match_the_archive(tmp_path):
    repo = make_repo(tmp_path)
    out = tmp_path / "snap"
    manifest = snap.make(repo, "main", out)
    archive = out / manifest["archive"]
    good = archive.read_bytes()
    archive.write_bytes(good[:-20] + bytes([good[-20] ^ 1]) + good[-19:])
    assert any("does not hash as SHA256SUMS says" in p for p in snap.verify(out, repo))
    archive.write_bytes(good)
    (out / "commit.txt").write_text("0" * 40 + "\n")
    resum(out)
    assert any("the archive's header names commit" in p for p in snap.verify(out, repo))
    (out / "commit.txt").write_text(manifest["commit"] + "\n")
    (out / "tree.txt").write_text((out / "tree.txt").read_text().replace("app.py", "apq.py"))
    resum(out)
    assert any("tree.txt is not" in p or "not in the tree" in p or "not in the unpacked" in p for p in snap.verify(out, repo))


def test_make_refuses_a_folder_in_the_repository_a_full_folder_a_synced_folder_a_missing_commit_and_export_attributes(tmp_path, monkeypatch):
    repo = make_repo(tmp_path)
    with pytest.raises(snap.SnapshotError, match="inside the repository"):
        snap.make(repo, "main", repo / "snapshots")
    full = tmp_path / "full"
    full.mkdir()
    (full / "x").write_text("x")
    with pytest.raises(snap.SnapshotError, match="not an empty folder"):
        snap.make(repo, "main", full)
    monkeypatch.setattr(snap, "cloud_synced", lambda p: True)
    with pytest.raises(snap.SnapshotError, match="cloud-synced"):
        snap.make(repo, "main", tmp_path / "synced")
    monkeypatch.undo()
    with pytest.raises(snap.SnapshotError, match="not a commit"):
        snap.make(repo, "no-such-branch", tmp_path / "nope")
    (repo / ".gitattributes").write_text("README.md export-ignore\n")
    sh("git", "add", ".gitattributes", cwd=repo)
    sh("git", "-c", "core.hooksPath=/dev/null", "commit", "-q", "-m", "attrs", cwd=repo)
    with pytest.raises(snap.SnapshotError, match="export-ignore"):
        snap.make(repo, "main", tmp_path / "attrs")
    assert not (tmp_path / "attrs").exists() and not (tmp_path / "nope").exists()


def test_a_path_the_privacy_guard_refuses_stops_the_snapshot(tmp_path):
    repo = make_repo(tmp_path, {"exports/provider_23andme_export.txt": "synthetic stand-in\n"})
    with pytest.raises(snap.SnapshotError, match="privacy guard refuses"):
        snap.make(repo, "main", tmp_path / "snap")


# ── the tags ─────────────────────────────────────────────────────────────────────────────────────────────────────

FULL = "a" * 40


def test_the_tag_script_pushes_each_tag_by_its_own_full_refspec_and_never_pushes_every_tag_or_forces():
    text = tags.script(FULL, "private", "2027-01-02", "v2.0")
    commands = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    pushes = [ln for ln in commands if ln.startswith("git push")]
    assert len(pushes) == 2
    for ln in pushes:
        m = re.fullmatch(r'git push --no-follow-tags "\$REMOTE" refs/tags/(\S+):refs/tags/(\S+)', ln)
        assert m and m.group(1) == m.group(2), ln                                    # the same full name on both sides
    assert {ln.split(":")[0].rsplit("/", 1)[1] for ln in pushes} == {"snapshot-2027-01-02", "v2.0"}
    for bad in ("--tags", "--force", "-f ", "--mirror", "--all", "--delete"):
        assert not any(bad in ln for ln in commands), bad
    assert sum(ln.startswith("git tag -a") for ln in commands) == 2 and f"COMMIT={FULL}" in commands
    assert any('"$(git remote get-url --push "$REMOTE")" in *private*' in ln for ln in commands)                  # the private-remote guard
    assert subprocess.run(["sh", "-n"], input=text, text=True, capture_output=True).returncode == 0


def test_the_tag_tool_runs_only_read_only_git_and_needs_a_remote_and_a_full_hash(tmp_path, monkeypatch, capsys):
    repo = make_repo(tmp_path)
    calls = []
    real = subprocess.run

    def spy(cmd, *a, **k):
        calls.append(cmd)
        return real(cmd, *a, **k)
    monkeypatch.setattr(tags.subprocess, "run", spy)
    assert tags.main(["--repo", str(repo), "--commit", "main", "--remote", "private-origin"]) == 0
    printed = capsys.readouterr().out
    assert calls and all(c[:1] == ["git"] and "rev-parse" in c for c in calls), calls                              # nothing else is run
    assert sh("git", "rev-parse", "HEAD", cwd=repo).stdout.strip() in printed
    assert sh("git", "tag", "--list", cwd=repo).stdout.strip() == ""                                                # and no tag was made
    with pytest.raises(SystemExit):
        tags.main(["--repo", str(repo), "--commit", "main"])                                                        # no default remote
    assert tags.main(["--repo", str(repo), "--commit", "no-such", "--remote", "private-origin"]) == 2
    for bad in ("a b", "x;rm", "--delete"):
        with pytest.raises(ValueError):
            tags.script(FULL, bad, "2027-01-02", "v2.0")
    with pytest.raises(ValueError):
        tags.script("main", "private", "2027-01-02", "v2.0")                                                        # a name is not a full hash


def test_the_tag_script_run_on_a_throwaway_repository_pushes_those_two_tags_only(tmp_path):
    repo = make_repo(tmp_path)
    remote = tmp_path / "private-remote.git"
    sh("git", "init", "-q", "--bare", str(remote), cwd=tmp_path)
    sh("git", "remote", "add", "freeze", str(remote), cwd=repo)
    sh("git", "tag", "stray", cwd=repo)                                                                              # a local tag that must not ride along
    script = tmp_path / "make_tags.sh"
    script.write_text(tags.script(sh("git", "rev-parse", "HEAD", cwd=repo).stdout.strip(), "freeze", "2027-01-02", "v2.0"))
    done = sh("sh", str(script), cwd=repo, check=False)
    assert done.returncode == 0, done.stderr
    on_remote = sh("git", "ls-remote", "--tags", str(remote), cwd=repo).stdout
    assert "refs/tags/snapshot-2027-01-02" in on_remote and "refs/tags/v2.0" in on_remote and "stray" not in on_remote
    again = sh("sh", str(script), cwd=repo, check=False)
    assert again.returncode == 2 and "exists already" in again.stderr                                               # it will not move a tag
    other = tmp_path / "plain.git"
    sh("git", "init", "-q", "--bare", str(other), cwd=tmp_path)
    sh("git", "remote", "add", "elsewhere", os.path.relpath(other, repo), cwd=repo)                                  # a relative address: a temporary folder's own path may hold "private"
    sh("git", "tag", "-d", "snapshot-2027-01-02", "v2.0", cwd=repo)
    script.write_text(tags.script(sh("git", "rev-parse", "HEAD", cwd=repo).stdout.strip(), "elsewhere", "2027-01-02", "v2.0"))
    refused = sh("sh", str(script), cwd=repo, check=False)
    assert refused.returncode == 2 and "does not look like the private repository" in refused.stderr
    assert "snapshot-2027-01-02" not in sh("git", "tag", "--list", cwd=repo).stdout                                 # the guard came before the tags


# ── the copyright deposit material ───────────────────────────────────────────────────────────────────────────────

def numbered(n: int, tag: str) -> str:
    return "".join(f"def {tag}_{i}():\n    return {i}\n" for i in range(n))


def big_repo(tmp_path: Path, extra: dict[str, str] | None = None) -> Path:
    files = {f"mod/m{i:02d}.py": numbered(40, f"m{i:02d}") for i in range(40)}
    return make_repo(tmp_path, {**files, **(extra or {})})


def pages_of(path: Path) -> list[str]:
    return [p for p in path.read_text(encoding="utf-8").split(dep.FORM_FEED) if p.strip()]


def test_a_long_program_gives_its_first_and_last_twenty_five_pages_with_the_title_and_version_on_each(tmp_path):
    repo = big_repo(tmp_path)
    out = tmp_path / "deposit"
    m = dep.prepare(repo, "main", out, lines_per_page=40, columns=80)
    total = m["pages_in_listing"]
    assert total > 50 and not m["whole_program"] and m["deposit_pages"] == list(range(1, 26)) + list(range(total - 24, total + 1))
    first, last = pages_of(out / "first-25-pages.txt"), pages_of(out / "last-25-pages.txt")
    assert len(first) == 25 and len(last) == 25
    assert first[0].startswith(f"GenomeLens 2.0 | commit {m['commit'][:8]} | page 1 of {total}")                     # title and version on the first page
    assert last[-1].splitlines()[0].endswith(f"page {total} of {total}")
    assert "==== app.py ====" in first[0]                                                                          # by path: app.py comes first
    assert "tests/test_a.py" not in (out / "first-25-pages.txt").read_text() + (out / "last-25-pages.txt").read_text() + json.dumps(m)       # tests are not in the default selection
    assert all(len(p.splitlines()) <= 40 + 2 for p in first + last)                                                  # a page: its rows and a two-line header
    assert m["filed_or_sent"] is False and m["circular"]["number"] == 61 and m["circular"]["revised"] == "3/2021"
    again = dep.prepare(repo, "main", tmp_path / "deposit2", lines_per_page=40, columns=80)
    assert (tmp_path / "deposit2" / "first-25-pages.txt").read_bytes() == (out / "first-25-pages.txt").read_bytes() and again["deposit_pages"] == m["deposit_pages"]


def test_a_program_of_fifty_pages_or_fewer_is_deposited_whole(tmp_path):
    repo = make_repo(tmp_path)
    m = dep.prepare(repo, "main", tmp_path / "deposit", lines_per_page=55)
    assert m["whole_program"] and m["pages_in_listing"] <= 50 and (tmp_path / "deposit" / "all-pages.txt").is_file()
    assert not (tmp_path / "deposit" / "first-25-pages.txt").exists()
    assert len(pages_of(tmp_path / "deposit" / "all-pages.txt")) == m["pages_in_listing"]


def test_a_short_program_with_blocking_is_deposited_whole_with_the_same_rule(tmp_path):
    repo = make_repo(tmp_path, {"pkg/a.py": "SECRET_SHORT_1234 = 1\n" + code(29, "a")})
    blocks = tmp_path / "blocks.json"
    blocks.write_text(json.dumps({"regexes": ["SECRET_SHORT"]}))
    m = dep.prepare(repo, "main", tmp_path / "deposit", block_config=blocks)
    assert m["whole_program"] and m["blocking"]["blocked_source_lines"] == 1 and 0 < m["blocking"]["share"] < 0.5
    assert "SECRET_SHORT_1234" not in (tmp_path / "deposit" / "all-pages.txt").read_text(encoding="utf-8")
    everything = tmp_path / "all.json"
    everything.write_text(json.dumps({"files": ["*.py"]}))
    with pytest.raises(dep.DepositError, match="less than fifty percent"):
        dep.prepare(repo, "main", tmp_path / "deposit2", block_config=everything)


def test_the_ten_page_option_gives_ten_and_ten_and_blocks_nothing_out(tmp_path):
    repo = big_repo(tmp_path)
    m = dep.prepare(repo, "main", tmp_path / "deposit", option="first10-last10", lines_per_page=40)
    assert [len(pages_of(tmp_path / "deposit" / f"{n}-10-pages.txt")) for n in ("first", "last")] == [10, 10] and len(m["deposit_pages"]) == 20
    blocks = tmp_path / "blocks.json"
    blocks.write_text(json.dumps({"files": ["mod/m01.py"]}))
    with pytest.raises(dep.DepositError, match="blocks nothing out"):
        dep.prepare(repo, "main", tmp_path / "deposit-b", option="first10-last10", block_config=blocks)
    assert not (tmp_path / "deposit-b").exists()


def test_blocked_out_code_never_reaches_the_pages_and_the_share_is_held_under_half(tmp_path):
    secret = "SECRET_ALGORITHM_CONSTANT_7391"
    repo = big_repo(tmp_path, {"mod/m00.py": f"{secret} = 1\n" + numbered(20, "m00"), "mod/m01.py": "value = 'SECRET_WHOLE_FILE_5521'\n" * 12,
                               "mod/m02.py": "x = 1\nhidden_line = 'RANGE_HIDDEN_8842'\ny = 2\n"})
    blocks = tmp_path / "blocks.json"
    blocks.write_text(json.dumps({"files": ["mod/m01.py"], "ranges": [{"path": "mod/m02.py", "start": 2, "end": 2}], "regexes": ["SECRET_ALGORITHM"]}))
    out = tmp_path / "deposit"
    m = dep.prepare(repo, "main", out, block_config=blocks, lines_per_page=40, columns=80)
    everything = "".join(p.read_text(encoding="utf-8") for p in out.rglob("*.txt")) + (out / "MANIFEST.json").read_text()
    for leaked in (secret, "SECRET_WHOLE_FILE_5521", "RANGE_HIDDEN_8842"):
        assert leaked not in everything, leaked
    assert dep.BLOCK * 5 in everything                                                                              # the layout is kept, the text is not
    b = m["blocking"]
    assert b["used"] and b["blocked_source_lines"] >= 1 and 0 < b["share"] < 0.5 and b["unblocked_nonblank_lines"] > 0
    everything_blocked = tmp_path / "all.json"
    everything_blocked.write_text(json.dumps({"files": ["*.py"]}))
    with pytest.raises(dep.DepositError, match="less than fifty percent"):
        dep.prepare(repo, "main", tmp_path / "deposit-c", block_config=everything_blocked)
    unknown = tmp_path / "unknown.json"
    unknown.write_text(json.dumps({"colors": ["blue"]}))
    with pytest.raises(dep.DepositError, match="does not know"):
        dep.prepare(repo, "main", tmp_path / "deposit-d", block_config=unknown)


def test_the_copyright_notice_page_is_offered_when_the_notice_is_outside_the_deposit_pages(tmp_path):
    repo = big_repo(tmp_path, {"mod/m20.py": "# Copyright (c) 2026 An Author. All rights reserved.\n" + numbered(10, "m20")})
    out = tmp_path / "deposit"
    m = dep.prepare(repo, "main", out, lines_per_page=40, columns=80)
    cands = m["copyright_notice"]["candidates_outside"]
    assert len(cands) == 1 and cands[0]["path"] == "mod/m20.py" and cands[0]["line"] == 1 and cands[0]["page"] not in m["deposit_pages"]
    page = next((out / "notice-candidates").iterdir())
    assert "Copyright (c) 2026 An Author" in page.read_text(encoding="utf-8") and page.name.endswith("m20.py-line-1.txt")
    inside = big_repo(tmp_path / "second", {"app.py": "# Copyright (c) 2026 An Author\n" + code(40, "app")})
    n = dep.prepare(inside, "main", tmp_path / "deposit-e", lines_per_page=40, columns=80)
    assert n["copyright_notice"]["candidates_in_deposit_pages"] and not n["copyright_notice"]["candidates_outside"]


def test_the_page_layout_expands_tabs_wraps_long_lines_and_drops_trailing_spaces(tmp_path):
    repo = make_repo(tmp_path, {"app.py": "\tdef f():   \n" + "y = '" + "z" * 230 + "'\r\nlast\n"})
    out = tmp_path / "deposit"
    dep.prepare(repo, "main", out, columns=100)
    text = (out / "all-pages.txt").read_text(encoding="utf-8")
    assert "     1|     def f():\n" in text                                                                          # the tab is four spaces, the trailing spaces are gone
    lines = text.splitlines()
    i = next(n for n, ln in enumerate(lines) if ln.startswith("     2| y = "))
    assert lines[i + 1].startswith("     >| ") and lines[i + 2].startswith("     >| ") and "     3| last" in lines[i + 3]       # 2 + 230 + 1 characters in three rows of at most 100
    assert all(len(ln) <= 100 + 8 for ln in lines)                                                                   # eight characters of gutter


def test_the_deposit_refuses_personal_paths_binary_files_a_folder_in_the_repository_and_a_missing_version(tmp_path):
    repo = make_repo(tmp_path, {"data/genome_raw.txt": "synthetic\n"})
    with pytest.raises(dep.DepositError, match="privacy guard"):
        dep.prepare(repo, "main", tmp_path / "d1", include=("*.py", "*.txt"))
    binary = make_repo(tmp_path / "b", {"weird.py": "a\0b\n"})
    with pytest.raises(dep.DepositError, match="binary"):
        dep.prepare(binary, "main", tmp_path / "d2")
    plain = make_repo(tmp_path / "c")
    with pytest.raises(snap.SnapshotError, match="inside the repository"):
        dep.prepare(plain, "main", plain / "deposit")
    no_version = make_repo(tmp_path / "d", {"core/version.py": "X = 1\n"})
    with pytest.raises(dep.DepositError, match="give --version"):
        dep.prepare(no_version, "main", tmp_path / "d3")
    assert dep.prepare(no_version, "main", tmp_path / "d4", version="9.9")["version"] == "9.9"
    state = make_repo(tmp_path / "e", {"core/version.py": 'RELEASE_NUMBER = "2.0"\nRELEASE_STATE = "release candidate"\n'})
    assert dep.prepare(state, "main", tmp_path / "d5")["version"] == "2.0 (release candidate)"


def test_the_pdf_has_one_page_for_each_text_page_when_the_pdf_tools_are_there(tmp_path):
    fitz = pytest.importorskip("fitz")
    pytest.importorskip("matplotlib")
    repo = big_repo(tmp_path)
    out = tmp_path / "deposit"
    m = dep.prepare(repo, "main", out, lines_per_page=40, columns=80, pdf=True)
    assert m["pdf"] == {"first-25-pages.pdf": True, "last-25-pages.pdf": True}
    assert len(fitz.open(out / "first-25-pages.pdf")) == 25 and len(fitz.open(out / "last-25-pages.pdf")) == 25
    assert "GenomeLens 2.0" in fitz.open(out / "first-25-pages.pdf")[0].get_text()


# ── the kit's own README ─────────────────────────────────────────────────────────────────────────────────────────

README = ROOT / "tools" / "release" / "FREEZE_KIT.md"


def test_the_readme_cites_the_circular_and_says_nothing_about_who_the_owner_is_or_what_he_plans():
    text = README.read_text(encoding="utf-8")
    for fact in ("Circular 61", "Copyright Registration of Computer Programs", "3/2021", "https://www.copyright.gov/circs/circ61.pdf", "Nothing is filed or sent"):
        assert fact in text, fact
    for word in ("employer", "counsel", "lawyer", "attorney"):
        assert word not in text.lower(), f"the repository's README names {word!r}: that text belongs in the private notes"
