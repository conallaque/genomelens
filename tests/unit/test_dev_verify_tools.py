# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The pre-push helpers: `tools/dev/junit_compare.py`, `tools/dev/ci_local.py` and `tools/dev/two_way_verify.py`."""
import subprocess

import pytest

from tools.dev import ci_local, junit_compare, two_way_verify

BEFORE = """<testsuites><testsuite>
<testcase classname="t.a" name="kept"/>
<testcase classname="t.a" name="goes_red"/>
<testcase classname="t.a" name="removed"/>
<testcase classname="t.b" name="skips"><skipped/></testcase>
</testsuite></testsuites>"""
AFTER = """<testsuites><testsuite>
<testcase classname="t.a" name="kept"/>
<testcase classname="t.a" name="goes_red"><failure/></testcase>
<testcase classname="t.b" name="skips"><skipped/></testcase>
<testcase classname="t.c" name="new"/>
</testsuite></testsuites>"""


def test_a_lost_test_or_changed_outcome_fails_and_an_added_one_does_not(tmp_path):
    (tmp_path / "before.xml").write_text(BEFORE)
    (tmp_path / "after.xml").write_text(AFTER)
    old = junit_compare.outcomes(tmp_path / "before.xml")
    new = junit_compare.outcomes(tmp_path / "after.xml")
    assert junit_compare.compare(old, new) == {"added": ["t.c::new"], "lost": ["t.a::removed"],
                                               "changed": ["t.a::goes_red"]}
    assert junit_compare.main([str(tmp_path / "before.xml"), str(tmp_path / "after.xml")]) == 1
    assert junit_compare.main([str(tmp_path / "before.xml"), str(tmp_path / "before.xml")]) == 0


def test_a_ci_job_runs_its_shell_steps_but_not_the_runner_setup(tmp_path):
    pytest.importorskip("yaml")
    ci = tmp_path / "ci.yml"
    ci.write_text("jobs:\n  demo:\n    steps:\n"
                  "      - uses: actions/checkout@v4\n"
                  "      - name: Install dependencies\n        run: exit 7\n"
                  "      - name: passes\n        run: echo fine\n"
                  "      - name: fails\n        run: |\n          false\n          echo never\n")
    steps = ci_local.shell_steps(ci_local.jobs(ci)["demo"])
    assert [name for name, _ in steps] == ["passes", "fails"]
    assert ci_local.run(steps[:1], cwd=tmp_path) == 0
    assert ci_local.run(steps, cwd=tmp_path) == 1          # bash -e stops at `false`, as on GitHub


def test_every_job_in_the_real_ci_file_has_a_shell_step():
    pytest.importorskip("yaml")
    assert all(ci_local.shell_steps(job) for job in ci_local.jobs().values())


def test_the_fresh_export_has_no_reference_data_and_the_full_one_links_real_folders(tmp_path):
    out = tmp_path / "out"
    steps = two_way_verify.plan(out, py="python3")
    assert [log for log, _, _ in steps["fresh"]] == ["fresh_smoke", "fresh_run", "fresh_golden", "fresh_full"]
    assert all(two_way_verify.IGNORE in cmd for log, cmd, _ in steps["fresh"] + steps["full"] if "pytest" in cmd
               and log != "full_golden_tests")
    store, ref = tmp_path / "store", tmp_path / "ref"
    (store / "clinvar").mkdir(parents=True)
    ref.mkdir()
    (ref / "clinvar").symlink_to(store / "clinvar")           # a link to a link is followed to the real folder
    dest = tmp_path / "full"
    dest.mkdir()
    assert two_way_verify.link_reference(ref, dest) == ["clinvar"]
    assert (dest / "reference" / "clinvar").readlink() == (store / "clinvar").resolve()


def test_an_export_holds_exactly_the_commits_files(tmp_path):
    two_way_verify.export("HEAD", tmp_path / "x")
    ls = lambda *cmd, cwd: subprocess.run(["git", *cmd], cwd=cwd, capture_output=True, text=True,  # noqa: E731
                                           check=True).stdout.splitlines()
    assert ls("ls-files", cwd=tmp_path / "x") == ls("ls-tree", "-r", "--name-only", "HEAD", cwd=two_way_verify.ROOT)
