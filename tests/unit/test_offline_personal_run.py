# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The personal workflow completes with outbound network blocked.

THE ACCEPTANCE TEST FOR THE WHOLE PRIVACY CLAIM. Auditing imports tells you
what a program *could* do; blocking the socket tells you what it *does*. Every
outbound connection attempt is recorded, so a path that tries and silently
falls back is caught rather than passing as "worked offline".

`socket.socket.connect` is patched rather than `requests` — patching the HTTP
library would miss a `urllib`, a raw socket, or a subprocess. Loopback is
allowed through and recorded separately, because local Ollama is loopback and
the point is to catch traffic LEAVING the machine.
"""
from __future__ import annotations

import socket

import pytest


def off_machine(attempts) -> list:
    """Connection attempts that left the machine.

    A loopback connect is NOT a privacy failure — local Ollama is loopback,
    and forbidding it would make "offline" mean "no local inference either".
    An earlier version of these tests asserted `not attempts`, which failed
    the moment the readiness gate started asking the local daemon which
    models are installed. The question is what left the machine.
    """
    out = []
    for kind, addr in attempts:
        if kind != "connect":
            continue
        host = str(addr[0]) if isinstance(addr, tuple) and addr else ""
        if host.startswith("127.") or host in ("::1", "localhost"):
            continue
        out.append((kind, addr))
    return out


class NetworkBlocked(AssertionError):
    """Raised by the harness on an off-machine connection attempt."""


@pytest.fixture
def no_network(monkeypatch):
    """Block non-loopback connects; record every attempt."""
    attempts: list[tuple] = []
    real_connect = socket.socket.connect
    real_getaddrinfo = socket.getaddrinfo

    def _is_loopback(addr) -> bool:
        if isinstance(addr, tuple) and addr:
            host = str(addr[0])
            return host.startswith("127.") or host in ("::1", "localhost")
        return False

    def guarded_connect(self, address, *a, **kw):
        attempts.append(("connect", address))
        if not _is_loopback(address):
            raise NetworkBlocked(
                f"outbound connection to {address!r} attempted while the "
                f"network was blocked")
        return real_connect(self, address, *a, **kw)

    def guarded_getaddrinfo(host, *a, **kw):
        attempts.append(("resolve", host))
        if str(host) not in ("localhost", "127.0.0.1", "::1"):
            raise NetworkBlocked(f"DNS lookup for {host!r} attempted")
        return real_getaddrinfo(host, *a, **kw)

    monkeypatch.setattr(socket.socket, "connect", guarded_connect)
    monkeypatch.setattr(socket, "getaddrinfo", guarded_getaddrinfo)
    return attempts


# ── the harness itself works ─────────────────────────────────────────────

def test_the_harness_actually_blocks(no_network) -> None:
    """Negative control. Without this, every test below could pass because
    nothing was ever blocked."""
    with pytest.raises(NetworkBlocked):
        socket.create_connection(("example.com", 80), timeout=1)
    assert no_network, "the attempt was recorded"


def test_the_harness_allows_loopback(no_network) -> None:
    """Local Ollama is loopback, and the point is to catch traffic leaving
    the machine — not to forbid local inference."""
    s = socket.socket()
    try:
        with pytest.raises(OSError):  # nothing listening; not NetworkBlocked
            s.connect(("127.0.0.1", 1))
    finally:
        s.close()
    assert ("connect", ("127.0.0.1", 1)) in no_network


# ── the deterministic economics workflow runs offline ────────────────────

def test_the_live_economics_path_completes_offline(no_network) -> None:
    from econ import health_economics as he
    res = he.analyze_health_economics(
        findings={"pgx_summary": {g: {"phenotype": "Poor Metabolizer"}
                                  for g in he.PGX_ECONOMICS}},
        snps_df=None)
    assert res["findings_with_economics"], "the path produced rows offline"
    assert all(f.get("result_qualification")
               for f in res["findings_with_economics"])
    assert not off_machine(no_network), (
        f"the economics path reached off-machine: {no_network}")


def test_report_rendering_completes_offline(no_network) -> None:
    from econ import health_economics as he
    from report.renderers import build_economics_html
    res = he.analyze_health_economics(
        findings={"pgx_summary": {"CYP2C19": {"phenotype":
                                              "Poor Metabolizer"}}},
        snps_df=None)
    html = build_economics_html(res)
    assert "UNRESOLVED" in html
    assert not off_machine(no_network)


def test_the_prevent_risk_path_completes_offline(no_network) -> None:
    from wellness.bloodwork import prevent_ascvd_10yr
    assert prevent_ascvd_10yr("F", 55, 200, 50, 120, 90) is not None
    assert not no_network


def test_preflight_completes_offline(no_network) -> None:
    """The tool an operator runs first must not need the network."""
    from core.personal_readiness import evaluate_readiness
    r = evaluate_readiness(suite=(13, 2819, 14))
    assert r.checks
    # The gate asks the LOCAL daemon which models are installed. That is a
    # loopback call and is allowed; what matters is that nothing leaves.
    assert not off_machine(no_network)


def test_the_benchmark_resolver_completes_offline(no_network) -> None:
    from core.benchmarks import status
    rows = status()
    assert rows, "manifests resolved without network"
    assert not off_machine(no_network)


# ── nothing reaches for the network on a private path ────────────────────

def test_a_cloud_model_is_refused_before_any_socket_is_opened(
        no_network) -> None:
    """The ordering that matters: refusal must precede the connection, not
    be discovered by it failing."""
    from analyze import call_ollama
    from core.privacy_mode import (ExecutionMode, PrivacyViolation,
                                   set_active_mode)
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    with pytest.raises(PrivacyViolation):
        call_ollama("a prompt naming a private finding",
                    "gpt-oss:120b-cloud", timeout=1)
    assert not no_network, (
        f"a socket was touched before the refusal: {no_network}")


def test_the_input_validator_needs_no_network(no_network, tmp_path) -> None:
    from core.personal_run import resolve_input
    g = tmp_path / "s.vcf"
    g.write_bytes(b"##fileformat=VCFv4.2\n")
    assert resolve_input(g).readable
    assert not off_machine(no_network)


# ── the synthetic release candidate, offline ─────────────────────────────

def test_the_synthetic_release_candidate_runs_offline(no_network) -> None:
    """§22, the key privacy acceptance test: the exact rehearsal for the
    personal command, with outbound network blocked."""
    from tools.synthetic_release_candidate import run
    r = run(keep=False)
    assert r["execution_mode"] == "personal_local"
    assert r["privacy"]["local_or_remote"] == "local"
    assert r["economics"]["n_rows"] > 0
    assert r["run_dir_gitignored"] is True
    assert not off_machine(no_network), (
        f"the release candidate reached off-machine: {no_network}")


def test_the_release_candidate_leaves_git_clean(no_network) -> None:
    """A private run must not dirty the tree."""
    import subprocess
    from pathlib import Path
    from tools.synthetic_release_candidate import run
    root = Path(__file__).resolve().parent.parent.parent
    before = subprocess.run(["git", "status", "--porcelain"], cwd=root,
                            capture_output=True, text=True).stdout
    r = run(keep=True)
    try:
        after = subprocess.run(["git", "status", "--porcelain"], cwd=root,
                               capture_output=True, text=True).stdout
        assert after == before, (
            "the release candidate dirtied the tree:\n"
            + "".join(set(after.splitlines()) - set(before.splitlines())))
    finally:
        import shutil
        shutil.rmtree(r["run_dir"], ignore_errors=True)


def test_the_release_candidate_reports_qualified_not_legacy(no_network
                                                            ) -> None:
    """§10: `qualified` is the personal-run default; `legacy` must not be."""
    from tools.synthetic_release_candidate import run
    r = run(keep=False)
    assert r["economics"]["economics_mode"] == "qualified"
    assert r["economics"]["payload_version"] == "economics_v2"


def test_no_unqualified_value_enters_the_release_candidate_total(no_network
                                                                 ) -> None:
    """§9: the headline must not aggregate qualified and unresolved rows."""
    from tools.synthetic_release_candidate import run
    r = run(keep=False)
    econ = r["economics"]
    assert econ["n_fully_qualified"] == 0
    assert econ["qualified_total"] == 0, (
        "8 unresolved rows must contribute nothing to a qualified total")
    assert econ["fully_qualified_coverage"] == 0.0


def test_the_release_candidate_marks_itself_synthetic(no_network) -> None:
    from tools.synthetic_release_candidate import build_context, run
    assert run(keep=False)["synthetic"] is True
    assert build_context().is_scenario is True, (
        "a scenario context cannot be booked")
