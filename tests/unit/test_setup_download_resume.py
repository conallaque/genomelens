# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A transient network drop must not cost a whole refresh cycle.

THE INCIDENT THIS ENCODES. The scheduled ClinVar refresh reached 143.7 of
193.4 MB and hit "[Errno 54] Connection reset by peer". The downloader then
deleted the 143 MB it already had, the caller logged "download failed --
skipping", and `setup.py` exited 0. launchd recorded a green run. The GRCh38
table stayed at its 2026-08-01 distillation and was 50 days old before a
pipeline run mentioned it -- past the 45-day threshold, on the build the
published benchmarks actually use.

Three separate defects, each tested below: no resume, no retry, and a zero
exit status on a partial failure.
"""
from __future__ import annotations

import http.server
import threading
from pathlib import Path

import pytest

import setup as S

PAYLOAD = bytes(range(256)) * 900          # 230,400 bytes, verifiable content
CUT_AT = 100_000


class _FlakyHandler(http.server.BaseHTTPRequestHandler):
    """Serves PAYLOAD, but severs the first response partway through."""

    served: list[str] = []

    def log_message(self, *a):     # keep pytest output clean
        pass

    def do_GET(self):
        rng = self.headers.get("Range")
        _FlakyHandler.served.append(rng or "full")
        if rng is None:
            # First attempt: send a truncated body and hang up.
            self.send_response(200)
            self.send_header("Content-Length", str(len(PAYLOAD)))
            self.end_headers()
            self.wfile.write(PAYLOAD[:CUT_AT])
            self.close_connection = True
            return
        start = int(rng.split("=")[1].split("-")[0])
        body = PAYLOAD[start:]
        self.send_response(206)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Content-Range",
                         f"bytes {start}-{len(PAYLOAD) - 1}/{len(PAYLOAD)}")
        self.end_headers()
        self.wfile.write(body)


@pytest.fixture
def flaky_server():
    _FlakyHandler.served = []
    srv = http.server.HTTPServer(("127.0.0.1", 0), _FlakyHandler)
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    yield f"http://127.0.0.1:{srv.server_port}/clinvar.vcf.gz"
    srv.shutdown()


def test_a_severed_download_resumes_instead_of_restarting(flaky_server, tmp_path,
                                                          monkeypatch):
    monkeypatch.setattr(S.time, "sleep", lambda *_: None)   # no real backoff
    dest = tmp_path / "clinvar.vcf.gz"

    assert S.download_to(flaky_server, dest, label="ClinVar test") is True
    assert dest.read_bytes() == PAYLOAD, "resumed file must be byte-identical"

    # THE LOAD-BEARING ASSERTION. Completing is not enough -- a downloader
    # that silently restarted would also produce a correct file, and would
    # also have re-transferred the 143 MB that made this expensive. The
    # second request must be a Range request continuing from the cut.
    assert len(_FlakyHandler.served) == 2, _FlakyHandler.served
    assert _FlakyHandler.served[0] == "full"
    assert _FlakyHandler.served[1] == f"bytes={CUT_AT}-"


def test_a_failed_download_keeps_the_partial_for_the_next_run(tmp_path,
                                                              monkeypatch):
    """The old code unlinked the .part, so a retry began at zero."""
    monkeypatch.setattr(S.time, "sleep", lambda *_: None)

    class _Dead(http.server.BaseHTTPRequestHandler):
        def log_message(self, *a):
            pass

        def do_GET(self):
            self.send_response(200)
            self.send_header("Content-Length", str(len(PAYLOAD)))
            self.end_headers()
            self.wfile.write(PAYLOAD[:CUT_AT])
            self.close_connection = True

    srv = http.server.HTTPServer(("127.0.0.1", 0), _Dead)
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        dest = tmp_path / "x.gz"
        assert S.download_to(f"http://127.0.0.1:{srv.server_port}/x.gz",
                             dest, attempts=2) is False
        assert not dest.exists(), "a failed download must not look complete"
        part = dest.with_suffix(dest.suffix + ".part")
        assert part.exists() and part.stat().st_size > 0, (
            "the partial must survive so the next scheduled run resumes")
    finally:
        srv.shutdown()


def test_setup_clinvar_returns_false_when_a_build_fails(monkeypatch, tmp_path):
    """The silent-success defect, at the layer that hid it.

    `setup_clinvar` returned None and `main()` ignored it, so a run that
    refreshed GRCh37 and failed GRCh38 exited 0.
    """
    monkeypatch.setattr(S, "REF_DIR", tmp_path)
    monkeypatch.setattr(S, "_remote_last_modified",
                        lambda url: "Mon, 01 Jan 2029 00:00:00 GMT")
    monkeypatch.setattr(S, "download_to", lambda *a, **k: False)
    assert S.setup_clinvar() is False, (
        "a build that never downloaded must not report success")


def test_main_propagates_the_failure_to_the_exit_code(monkeypatch, tmp_path):
    # main() ends by writing the setup manifest under REF_DIR. Left pointing at the checkout, this test rewrote
    # the checkout's reference/setup_manifest.json on every full suite run (found 2026-10-30).
    checkout = Path(S.__file__).parent / "reference" / S.MANIFEST_NAME
    before = checkout.read_bytes() if checkout.exists() else None
    monkeypatch.setattr(S, "REF_DIR", tmp_path)
    monkeypatch.setattr("sys.argv", ["setup.py", "--clinvar"])
    # These touch the host toolchain (weasyprint/libpango) and are not
    # what this test is about.
    monkeypatch.setattr(S, "check_java", lambda *a, **k: True)
    monkeypatch.setattr(S, "check_python_packages", lambda *a, **k: True)
    monkeypatch.setattr(S, "check_disk_space", lambda *a, **k: True)
    monkeypatch.setattr(S, "setup_clinvar", lambda force=False: False)
    assert S.main() == 1, "launchd can only act on the status it is given"
    assert (tmp_path / S.MANIFEST_NAME).exists(), "the manifest is written under REF_DIR"
    assert (checkout.read_bytes() if checkout.exists() else None) == before, "a test rewrote the checkout's manifest"


# ── The check that stopped the job before it started ────────────────────

def test_a_broken_optional_package_does_not_abort_setup(monkeypatch):
    """REGRESSION, and the real reason the weekly refresh stopped working.

    `check_python_packages` caught only ImportError. `weasyprint` loads a
    system library through cffi and raises OSError when libpango is missing
    -- so the exception escaped a DEPENDENCY CHECK and killed setup.py
    before it reached any download. `--clinvar` could not run at all on a
    machine missing a system library for optional PDF export, which the
    ClinVar refresh does not use.

    A check that can abort the run is not a check.
    """
    real_import = __builtins__["__import__"] if isinstance(__builtins__, dict) \
        else __builtins__.__import__

    def _exploding(name, *a, **k):
        if name == "weasyprint":
            raise OSError("cannot load library 'libpango-1.0-0'")
        return real_import(name, *a, **k)

    monkeypatch.setitem(__import__("builtins").__dict__, "__import__", _exploding)
    res = S.check_python_packages()          # must not raise
    assert res["weasyprint"] is False
    assert res["pandas"] is True, "an unrelated package must still be probed"


def test_a_missing_package_is_still_distinguished_from_a_broken_one(capsys):
    """`pip install` is the wrong advice for installed-but-broken, so the
    two must not be collapsed into one message."""
    real_import = __import__("builtins").__import__

    def _mixed(name, *a, **k):
        if name == "weasyprint":
            raise OSError("cannot load library 'libpango-1.0-0'")
        if name == "pyarrow":
            raise ImportError("No module named 'pyarrow'")
        return real_import(name, *a, **k)

    import builtins
    saved = builtins.__import__
    try:
        builtins.__import__ = _mixed
        S.check_python_packages()
    finally:
        builtins.__import__ = saved
    out = capsys.readouterr().out
    assert "BROKEN weasyprint" in out
    assert "MISS   pyarrow" in out
    assert "pip install pyarrow" in out
    assert "pip install weasyprint" not in out
