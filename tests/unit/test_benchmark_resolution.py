# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""How optional external benchmarks resolve, and what they refuse to do.

The failure this guards is silent by construction: a benchmark path goes
stale, a skip guard fires, the suite still reports green, and the passing
count drops by nine with nothing naming the cause. That happened twice — once
when a Desktop folder was flattened, once when the WGS VCF was deleted.

The second thing it guards is worse than a stale path. The fix-in-between
globbed `~/Desktop`, `~/Desktop/*` and `~` for `*.vcf.gz` and `*.bam`, which
is a crawl of a home directory looking for genome files. These tests assert
that resolution cannot do that any more — not by convention, by construction.
"""
from __future__ import annotations

import json

import pytest

from core import benchmarks as bm


@pytest.fixture(autouse=True)
def _no_env(monkeypatch):
    """Every test states its own resolution inputs."""
    monkeypatch.delenv(bm.ENV_VAR, raising=False)


# ── the registry is real ─────────────────────────────────────────────────

def test_the_registry_is_not_empty() -> None:
    """An empty registry would make every gated skip pass vacuously — the
    failure mode this repository keeps rediscovering in its own helpers."""
    reg = bm.registry()
    assert len(reg) >= 3
    assert set(reg) >= {"unverified-wgs-30x", "giab-hg002-slices",
                        "giab-hg002-carrier"}


def test_an_empty_manifest_dir_raises_rather_than_returning_nothing(
        monkeypatch, tmp_path) -> None:
    """Negative control for the test above."""
    monkeypatch.setattr(bm, "MANIFEST_DIR", tmp_path)
    with pytest.raises(bm.ManifestError, match="cannot"):
        bm.registry()


@pytest.mark.parametrize("bid", ["unverified-wgs-30x", "giab-hg002-slices",
                                 "giab-hg002-carrier"])
def test_every_manifest_states_status_build_and_cost(bid) -> None:
    b = bm.get(bid)
    assert b.public_status in ("operator_attested",
                              "public_reference_material")
    assert b.classification == "optional_external_benchmark"
    assert b.reference_build.strip()
    assert b.expected_sha256 and len(b.expected_sha256) == 64
    assert b.needed_by, "a missing benchmark must name what it disables"
    assert b.source_note.strip()


def test_no_benchmark_is_configured_for_automatic_download() -> None:
    for b in bm.registry().values():
        assert b.auto_download is False, b.benchmark_id


# ── containment: resolution cannot leave the benchmark dir ───────────────

def test_no_resolution_path_escapes_the_benchmark_dir(tmp_path) -> None:
    """The guarantee that replaces the home-directory glob."""
    for bid in bm.registry():
        # Path containment is a property of every benchmark, including the
        # ones whose public origin is only attested.
        r = bm.resolve_public_benchmark(bid, path=tmp_path,
                                        allow_unverified_provenance=True)
        for s in r.searched:
            assert str(tmp_path) in s or str(bm.DEFAULT_DIR) in s, s
            assert "Desktop" not in s
            assert ".." not in s


def test_a_manifest_cannot_point_outside_its_directory(tmp_path) -> None:
    """Without this, `../../../Desktop/x.vcf.gz` in a manifest would
    reintroduce exactly the behavior that was removed."""
    for bad in ("../../../Desktop/x.vcf.gz", "sub/dir/x.bam", "..", "."):
        p = tmp_path / "m.json"
        p.write_text(json.dumps({
            "benchmark_id": "b", "expected_filename": bad,
            "public_status": "operator_attested",
            "classification": "optional_external_benchmark"}))
        with pytest.raises(bm.ManifestError, match="bare filename"):
            bm._load(p)


def test_resolution_consults_exactly_three_locations(tmp_path,
                                                     monkeypatch) -> None:
    monkeypatch.setenv(bm.ENV_VAR, str(tmp_path / "env"))
    dirs = bm.benchmark_dirs(path=tmp_path / "explicit")
    assert len(dirs) == 3
    assert dirs[0] == tmp_path / "explicit"
    assert dirs[1] == tmp_path / "env"
    assert dirs[2] == bm.DEFAULT_DIR


def test_the_explicit_path_wins_then_the_env_var(tmp_path,
                                                 monkeypatch) -> None:
    b = bm.get("giab-hg002-carrier")
    env_dir, exp_dir = tmp_path / "env", tmp_path / "exp"
    for d in (env_dir, exp_dir):
        d.mkdir()
        (d / b.expected_filename).write_bytes(b"x")
    monkeypatch.setenv(bm.ENV_VAR, str(env_dir))
    # size check catches the decoys, but the SEARCH ORDER is what is asserted
    assert bm.resolve_public_benchmark(
        b.benchmark_id, path=exp_dir).searched[0].startswith(str(exp_dir))
    assert bm.resolve_public_benchmark(
        b.benchmark_id).searched[0].startswith(str(env_dir))


# ── explicit unavailable states, never a silent fallback ─────────────────

def test_an_absent_benchmark_reports_not_installed(tmp_path) -> None:
    r = bm.resolve_public_benchmark("unverified-wgs-30x", path=tmp_path,
                                    allow_unverified_provenance=True)
    assert r.availability is bm.Availability.NOT_INSTALLED
    assert r.available is False and r.path is None
    assert bm.NOT_INSTALLED_REASON in r.skip_reason
    assert "not auto-discovered" in r.skip_reason.lower()


def test_a_wrong_sized_file_is_not_the_benchmark(tmp_path) -> None:
    b = bm.get("giab-hg002-slices")
    (tmp_path / b.expected_filename).write_bytes(b"too short")
    r = bm.resolve_public_benchmark(b.benchmark_id, path=tmp_path)
    assert r.availability is bm.Availability.SIZE_MISMATCH
    assert r.available is False, "a mismatched file must not be usable"
    assert bm.NOT_INSTALLED_REASON in r.skip_reason


def test_a_checksum_mismatch_is_not_the_benchmark(tmp_path) -> None:
    """Same size, wrong bytes — the case a size check cannot catch."""
    b = bm.get("giab-hg002-carrier")
    (tmp_path / b.expected_filename).write_bytes(
        b"\0" * b.expected_size_bytes)
    r = bm.resolve_public_benchmark(b.benchmark_id, path=tmp_path,
                                    verify=True)
    assert r.availability is bm.Availability.CHECKSUM_MISMATCH
    assert r.available is False
    assert b.expected_sha256 in r.detail


def test_require_raises_instead_of_returning_a_wrong_path(tmp_path) -> None:
    with pytest.raises(bm.BenchmarkUnavailable) as e:
        bm.require_public_benchmark("unverified-wgs-30x", path=tmp_path,
                                    allow_unverified_provenance=True)
    msg = str(e.value)
    assert bm.NOT_INSTALLED_REASON in msg
    assert bm.ENV_VAR in msg
    assert "needed by" in msg


def test_an_unknown_benchmark_id_is_an_error_not_a_skip() -> None:
    with pytest.raises(bm.ManifestError, match="unknown benchmark"):
        bm.resolve_public_benchmark("no-such-benchmark")


# ── the installed ones really verify ─────────────────────────────────────

@pytest.mark.parametrize("bid", ["giab-hg002-slices", "giab-hg002-carrier"])
def test_the_installed_giab_benchmarks_match_their_recorded_checksum(bid
                                                                     ) -> None:
    r = bm.resolve_public_benchmark(bid, verify=True)
    if r.availability is bm.Availability.NOT_INSTALLED:
        pytest.skip(r.skip_reason)
    assert r.available, r.detail
    assert r.path is not None and r.path.is_file()


# ── privacy properties of the tracked half ───────────────────────────────

def test_no_manifest_tracks_a_provider_sample_id() -> None:
    """The WGS file's provider-assigned per-customer id stays in the
    gitignored run manifest. Version control is the wrong place for a
    customer identifier at a consumer sequencing service."""
    import re
    for b in bm.registry().values():
        text = b.manifest_path.read_text(encoding="utf-8")
        assert not re.search(r'"sample_id"\s*:', text), b.benchmark_id
        assert not re.search(r'\bNG[0-9A-Z]{8}\b', text), (
            f"{b.benchmark_id} leaks the provider sample id")
        assert not re.search(r'\bhu[0-9A-F]{6}\b', text), b.benchmark_id


def test_the_tracked_manifests_are_outside_every_ignored_tree() -> None:
    """They must be committed, and they must not sit inside `benchmarks/`,
    which is ignored because it holds genome-DERIVED output."""
    import subprocess
    for b in bm.registry().values():
        rel = b.manifest_path.relative_to(bm.ROOT)
        assert not str(rel).startswith("benchmarks/"), rel
        r = subprocess.run(["git", "check-ignore", "-q", str(rel)],
                           cwd=bm.ROOT)
        assert r.returncode != 0, f"{rel} is gitignored and cannot be tracked"


def test_the_payload_location_cannot_be_committed(tmp_path) -> None:
    """The tracked .gitignore ignores the payload location. Checked in a
    scratch repository holding only that file, so the answer does not depend
    on the checkout's layout (a worktree may link `benchmarks/`, and git will
    not evaluate a path beyond a symbolic link)."""
    import shutil
    import subprocess
    shutil.copy(bm.ROOT / ".gitignore", tmp_path / ".gitignore")
    subprocess.run(["git", "init", "-q"], cwd=tmp_path, check=True)
    probe = bm.DEFAULT_DIR.relative_to(bm.ROOT) / "probe.vcf.gz"
    (tmp_path / probe).parent.mkdir(parents=True)
    r = subprocess.run(["git", "check-ignore", "-q", str(probe)], cwd=tmp_path)
    assert r.returncode == 0, f"{probe} is NOT gitignored"


def test_the_wgs_attestation_caveat_is_carried_in_the_manifest() -> None:
    """Its public status is operator-attested, not verifiable in-file. The
    repository's own run manifest recorded that a full header scan found no
    public-cohort identifier, and that caveat must travel with the metadata
    rather than living only in a commit message."""
    d = json.loads(bm.get("unverified-wgs-30x").manifest_path.read_text())
    assert d["public_status"] == "operator_attested"
    detail = d["public_status_detail"]
    assert "NOT verifiable from the file" in detail
    assert "only in the filename" in detail
    assert d["substitutable"] is False


# ── no Desktop reference survives anywhere ───────────────────────────────

def test_no_module_resolves_a_genome_path_from_a_home_directory() -> None:
    """Asserted on source, because the defect IS a literal path.

    Scans code and tests for a home-anchored path to a genomic asset.
    Excludes this file (an earlier version flagged its own matcher) and the
    PDF exporter, whose `~/Desktop` use is an explicit `--pdf` output
    destination the user asks for, not fixture discovery.
    """
    import pathlib
    me = pathlib.Path(__file__).resolve()
    allowed = {"pdf_export.py", "cli.py"}
    offenders = []
    for sub in ("core", "tests", "econ", "risk", "report", "tools"):
        for p in (pathlib.Path(bm.ROOT) / sub).rglob("*.py"):
            if p.resolve() == me or p.name in allowed:
                continue
            for n, line in enumerate(p.read_text(
                    encoding="utf-8", errors="replace").splitlines(), 1):
                if "expanduser" not in line and "glob(" not in line:
                    continue
                if any(k in line for k in ("Desktop", "giab", "pgp",
                                           ".bam", ".vcf", ".cram")):
                    offenders.append(f"{p.name}:{n}: {line.strip()[:70]}")
    assert offenders == [], offenders


def test_that_scan_would_actually_catch_a_reintroduced_path() -> None:
    """Negative control. A matcher that never fires would make the scan
    above pass for the wrong reason."""
    for planted in ('X = os.path.expanduser("~/Desktop/some.vcf.gz")',
                    'Y = os.path.expanduser("~/giab-hg002-slices/a.bam")',
                    'Z = glob.glob(os.path.expanduser("~/x/*.cram"))'):
        hit = (("expanduser" in planted or "glob(" in planted)
               and any(k in planted for k in ("Desktop", "giab", "pgp",
                                              ".bam", ".vcf", ".cram")))
        assert hit, f"the matcher would miss: {planted}"
