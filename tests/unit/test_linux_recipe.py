# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The Linux recipe as scripts (milestone C20, 2026-11-25): `packaging/linux/build_linux.sh` and `prove_in_container.sh`, and the proof script's launcher parameter.

What is pinned here WITHOUT Docker and without building anything: the proof script starts the macOS bundle's executable unless it is given another launcher (and then skips the code-signature check, which has no meaning
outside a bundle); the launcher script the build writes finds the Python beside itself, passes its arguments (`web` with none), sets the home and the bytecode cache outside the folder and clears PYTHONHOME and PYTHONPATH; both scripts
are valid shell and refuse a missing argument or an existing output folder; and the container script hands back the container's own exit code (a stand-in `docker`, not a real one) and mounts the repository read-only. The real proof,
in a Debian container with the real Python archive and the locked wheels, is `packaging/linux/README.md`'s record.
"""
from __future__ import annotations

import os
import re
import stat
import subprocess
import sys
import textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LINUX = ROOT / "packaging" / "linux"
WHEEL = "w-1.0-py3-none-any.whl"                                                           # a file name pip accepts (name-version-pythontag-abitag-platformtag)
PEP_427 = re.compile(r"^[A-Za-z0-9_.]+-[A-Za-z0-9_.+!]+(-\d[^-]*)?-[^-]+-[^-]+-[^-]+\.whl$")
sys.path.insert(0, str(ROOT / "packaging" / "macos"))
import prove_app  # noqa: E402


def test_the_proof_starts_the_bundle_unless_given_a_launcher():
    app = Path("/x/GenomeLens.app")
    assert prove_app.launcher(app) == "/x/GenomeLens.app/Contents/MacOS/GenomeLens"
    assert prove_app.launcher(app, Path("/y/genomelens")) == "/y/genomelens"


def test_both_scripts_are_valid_shell_and_refuse_missing_arguments_and_an_existing_output_folder(tmp_path):
    for name in ("build_linux.sh", "prove_in_container.sh"):
        assert subprocess.run(["sh", "-n", str(LINUX / name)], capture_output=True).returncode == 0, name
        none = subprocess.run(["sh", str(LINUX / name)], capture_output=True, text=True)
        assert none.returncode == 2 and "missing --" in none.stderr, (name, none.stderr)
        odd = subprocess.run(["sh", str(LINUX / name), "--bogus", "1"], capture_output=True, text=True)
        assert odd.returncode == 2 and "unknown argument" in odd.stderr
    taken = tmp_path / "app"
    taken.mkdir()
    done = subprocess.run(["sh", str(LINUX / "build_linux.sh"), "--python", "p.tgz", "--wheel", WHEEL, "--lock", "l", "--wheelhouse", str(tmp_path / "wh"), "--out", str(taken)],
                          capture_output=True, text=True)
    assert done.returncode == 2 and "exists already" in done.stderr                                                       # it never writes into a folder that is there


def test_the_launcher_the_build_writes_runs_the_apps_own_python_with_the_home_and_the_cache_outside(tmp_path):
    script = (LINUX / "build_linux.sh").read_text()
    launcher = re.search(r"<<'LAUNCHER'\n(.*?)\nLAUNCHER\n", script, re.S).group(1)
    app = tmp_path / "app"
    (app / "python" / "bin").mkdir(parents=True)
    stand_in = app / "python" / "bin" / "python3.13"                                  # a shell script of this test, not a downloaded program
    stand_in.write_text(textwrap.dedent("""\
        #!/bin/sh
        echo "args: $*"; echo "home: $GENOMELENS_HOME"; echo "cache: $PYTHONPYCACHEPREFIX"; echo "pythonhome: ${PYTHONHOME-unset}"; echo "pythonpath: ${PYTHONPATH-unset}"
        """))
    start = app / "genomelens"
    start.write_text(launcher + "\n")
    for p in (stand_in, start):
        p.chmod(p.stat().st_mode | stat.S_IXUSR)
    env = {"PATH": os.environ["PATH"], "HOME": str(tmp_path / "home"), "PYTHONHOME": "/nope", "PYTHONPATH": "/nope", "XDG_DATA_HOME": str(tmp_path / "data"), "XDG_CACHE_HOME": str(tmp_path / "cache")}
    out = subprocess.run([str(start), "worker", "g.vcf", "--no-ai"], capture_output=True, text=True, env=env).stdout
    assert "args: -m genomelens worker g.vcf --no-ai" in out
    assert f"home: {tmp_path / 'data' / 'genomelens'}" in out and f"cache: {tmp_path / 'cache' / 'genomelens' / 'pycache'}" in out
    assert "pythonhome: unset" in out and "pythonpath: unset" in out                                                      # cleared, however the shell was set up
    assert "args: -m genomelens web" in subprocess.run([str(start)], capture_output=True, text=True, env=env).stdout        # no argument: the page


def test_the_container_script_mounts_the_repository_read_only_and_returns_the_containers_exit_code(tmp_path):
    fake = tmp_path / "bin"
    fake.mkdir()
    docker = fake / "docker"
    docker.write_text('#!/bin/sh\necho "docker $*"\necho "stand-in output"\nexit 7\n')
    docker.chmod(0o755)
    work = tmp_path / "work"
    env = {"PATH": f"{fake}:{os.environ['PATH']}"}
    done = subprocess.run(["sh", str(LINUX / "prove_in_container.sh"), "--source", "/repo", "--python", "/in/py.tgz", "--wheel", f"/in/{WHEEL}", "--work", str(work)],
                          capture_output=True, text=True, env=env)
    assert done.returncode == 7, done.stdout + done.stderr                                                              # not hidden by a pipe
    assert "--platform linux/arm64" in done.stdout and "-v /repo:/src:ro" in done.stdout and "stand-in output" in done.stdout
    assert (work / "prove_in_container.log").read_text().count("stand-in output") == 1
    again = subprocess.run(["sh", str(LINUX / "prove_in_container.sh"), "--source", "/repo", "--python", "/in/py.tgz", "--wheel", f"/in/{WHEEL}", "--work", str(work)],
                           capture_output=True, text=True, env=env)
    assert again.returncode == 2 and "is not empty" in again.stderr                                                     # a work folder that holds a log is not empty: it never mixes two runs


def test_the_wheel_reaches_the_container_under_its_own_name_because_pip_refuses_any_other(tmp_path):
    """E-205: the first real run of the proof (2026-11-26, 01:28) stopped at `pip install <the product wheel>` with "Invalid wheel filename (wrong number of parts): 'product'": the script had mounted the wheel
    as /in/product.whl. pip takes a wheel's name, version and tags from its file name, so the container must see the file under the name it was built with. A stand-in `docker` records its arguments."""
    fake = tmp_path / "bin"
    fake.mkdir()
    (fake / "docker").write_text('#!/bin/sh\nprintf "%s\\n" "$@" > "$RECORD"\nexit 0\n')
    (fake / "docker").chmod(0o755)
    record = tmp_path / "args.txt"
    env = {"PATH": f"{fake}:{os.environ['PATH']}", "RECORD": str(record)}
    built = "dna_analysis_tool-7.0.0+g0a7209c2-py3-none-any.whl"                    # the shape `pip wheel .` gives the product
    done = subprocess.run(["sh", str(LINUX / "prove_in_container.sh"), "--source", "/repo", "--python", "/in/py.tgz", "--wheel", f"/somewhere/{built}", "--work", str(tmp_path / "work")],
                          capture_output=True, text=True, env=env)
    assert done.returncode == 0, done.stdout + done.stderr
    text = record.read_text()                                                                # one argument per line; the container's script is the last argument and spans several lines
    args = text.splitlines()
    mount = [a for a in args if a.startswith(f"/somewhere/{built}:")]
    assert len(mount) == 1, args
    host, inside, mode = mount[0].split(":")
    assert (host, inside, mode) == (f"/somewhere/{built}", f"/in/{built}", "ro")        # the same file name, read-only
    assert PEP_427.match(Path(inside).name), inside                                      # a name pip accepts
    assert f"WHEEL_NAME={built}" in args and '--wheel "/in/$WHEEL_NAME"' in text         # and the build inside is told that name, not another
    assert "product.whl" not in text


def test_a_wheel_pip_would_refuse_is_refused_before_anything_runs(tmp_path):
    out = tmp_path / "app"
    for script, extra in (("prove_in_container.sh", ["--source", "/repo", "--python", "p.tgz", "--work", str(tmp_path / "work")]),
                          ("build_linux.sh", ["--python", "p.tgz", "--lock", "l", "--wheelhouse", str(tmp_path / "wh"), "--out", str(out)])):
        for bad in ("product.whl", "/in/product.whl", "dna_analysis_tool-7.0.0.tar.gz"):
            done = subprocess.run(["sh", str(LINUX / script), *extra, "--wheel", bad], capture_output=True, text=True)
            assert done.returncode == 2 and "is not one" in done.stderr, (script, bad, done.stderr)
    assert not out.exists() and not (tmp_path / "wh").exists() and not (tmp_path / "work").exists()    # nothing was made
