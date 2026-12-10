# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The artifact-emission boundary, tested for the ways it could be hollow.

Each test here exists because a plausible version of this boundary
passes a weaker test while providing no protection:

  * a boundary every writer is *supposed* to use, checked by grepping
    for the word `emit_text` -- satisfied by a comment;
  * a refusal type that `except Exception` catches, so the run finishes
    successfully having written the artifact anyway;
  * an `UNKNOWN` classification that permits, because permitting was
    convenient while the establishment step was being wired;
  * an establishment check that every test satisfies from a fixture, so
    deleting the check breaks nothing.

The last one is the reason `test_an_unestablished_run_cannot_emit`
resets the autouse fixture by hand. Without that, the rule that keeps
this boundary from being silently un-wired would be the one rule with
no test behind it.
"""
from __future__ import annotations

import ast
import subprocess
import sys
from pathlib import Path

import pytest

from core import artifact_emission as ae
from core import input_provenance as ip
from tools.dev.pipeline_source import run_source

ROOT = Path(__file__).resolve().parent.parent.parent

#: A destination that is provably NOT private: inside the repository and
#: tracked by git, so `git check-ignore` reports it as not ignored.
#:
#: This deliberately avoids `Path.home()`. The mutation battery includes
#: a mutation that makes `destination_trust` trust everything, and under
#: it these tests write the file they assert cannot exist -- which, with
#: a home-directory target, scattered three real files into `$HOME` and
#: left them there, so the next full-suite run failed on its own debris.
#: A test that a permissive mutation turns into a mess outside the
#: repository is a test that cannot be run twice.
UNPROVEN_DIR = ROOT / "docs"


@pytest.fixture
def unproven_path():
    """A path the policy must refuse, cleaned up either way."""
    p = UNPROVEN_DIR / "__emission_boundary_probe.tmp"
    if p.exists():
        p.unlink()
    yield p
    if p.exists():
        p.unlink()


@pytest.fixture
def private_dir(tmp_path):
    """A directory declared private for the duration of one test."""
    ae.reset()
    ip.record(ip.InputProvenance(kind=ip.PERSONAL))
    ae.establish(established_by="test", private_roots=(tmp_path,))
    yield tmp_path
    ip.reset()
    ae.reset()


# ── 1. no production writer goes around the boundary ────────────────────
def test_no_production_artifact_writer_bypasses_the_boundary():
    """Every emission site is governed, and the count is recomputed.

    `discover_write_sites` re-derives the writer set from the tree on
    each call rather than comparing against a checked-in number, so
    this cannot pass because a constant went stale. Its own first run
    against this repository reported a bypass for a `json.dump` through
    a handle the boundary had opened, and credited the boundary's
    internal calls as governed writers; both are fixed, and this test
    is what would catch a regression.
    """
    sites = ae.discover_write_sites(ROOT)
    assert sites["bypasses"] == [], (
        "raw artifact writes outside the emission policy:\n"
        + "\n".join(f"  {s['file']}:{s['line']} {s['call']} in {s['func']}"
                    for s in sites["bypasses"]))
    assert sites["governed"], "discovery found no governed writers at all"


def test_the_audit_notices_a_newly_added_raw_write(tmp_path):
    """The discovery function must find a write it has never seen.

    An audit that cannot recount its own subject reports whatever it
    was told last. This plants a raw write in a throwaway tree and
    requires the enumeration to surface it.
    """
    (tmp_path / "econ").mkdir()
    (tmp_path / "econ" / "leaky.py").write_text(
        "from pathlib import Path\n"
        "def emit():\n"
        "    Path('/tmp/x.html').write_text('<html/>')\n", encoding="utf-8")
    found = ae.discover_write_sites(tmp_path)["bypasses"]
    assert any(s["file"].endswith("leaky.py") for s in found), found


# ── 2. a refusal cannot be downgraded to a log line ─────────────────────
def test_a_privacy_denial_cannot_be_swallowed_by_except_exception(
        private_dir, unproven_path):
    """The defect this boundary replaces, reproduced and refuted.

    15 of the 20 write sites in `pipeline.py` sit inside a `try` whose
    handler is `except Exception`. The previous refusal type derived
    from `RuntimeError`, so a denial raised there was caught, logged as
    a warning, and the run reported success.
    """
    outside = unproven_path
    swallowed = False
    denied = False
    try:
        try:
            ae.emit_text(outside, "<html/>", writer_id="probe",
                         artifact_kind=ae.ArtifactKind.HTML_REPORT)
        except Exception:                      # noqa: BLE001 -- the point
            swallowed = True
    except ae.EmissionDenied:
        denied = True
    assert denied and not swallowed
    assert not outside.exists()
    assert not issubclass(ae.EmissionDenied, Exception)


def test_no_handler_shape_on_a_production_path_can_catch_a_baseexception():
    """`except Exception` is safe here; a bare `except:` is not.

    `EmissionDenied` deriving from `BaseException` is only load-bearing
    while no production handler catches `BaseException` -- which a bare
    `except:` does. Asserting the class hierarchy alone would pass with
    a bare handler sitting around the write.
    """
    shapes = ae.audit_handler_shapes(ROOT)
    assert shapes["bare_handlers"] == [], shapes["bare_handlers"]
    assert shapes["base_exception_handlers"] == [], (
        shapes["base_exception_handlers"])
    # `contextlib.suppress(Exception)` is a handler wearing a
    # with-statement. None may enclose an emission.
    for sup in shapes["suppressors"]:
        assert "BaseException" not in sup["expr"], sup


# ── 3. unknown fails closed ─────────────────────────────────────────────
def test_unknown_classification_is_handled_as_personal():
    ae.reset()
    ip.reset()
    ae.establish(established_by="test")
    cls = ae.establishment().classification
    assert cls is ae.DataClassification.UNKNOWN
    assert cls.treat_as_personal
    assert not cls.may_reach_an_unproven_destination
    ae.reset()


def test_unknown_refuses_an_unproven_destination_for_a_genomic_artifact(
        unproven_path):
    ae.reset()
    ip.reset()
    ae.establish(established_by="test")
    outside = unproven_path
    with pytest.raises(ae.EmissionDenied) as exc:
        ae.emit_json(outside, {"variants": []}, writer_id="probe",
                     artifact_kind=ae.ArtifactKind.JSON_PAYLOAD)
    assert exc.value.ground is (
        ae.DenialGround.UNPROVEN_DESTINATION_FOR_PERSONAL_ARTIFACT)
    assert not outside.exists()
    ae.reset()


# ── 4. the rule most likely to survive its own deletion ─────────────────
def test_an_unestablished_run_cannot_emit(tmp_path):
    """Non-consultation is a defect, not a permit.

    This resets the autouse fixture deliberately. Every other test in
    the suite establishes a classification before writing, so without
    this one the `establishment() is None` branch could be deleted with
    no failure anywhere -- and that branch is the only thing preventing
    the boundary from being quietly bypassed by simply never wiring it
    in.
    """
    ae.reset()
    assert ae.establishment() is None
    with pytest.raises(ae.EmissionDenied) as exc:
        ae.emit_text(tmp_path / "r.html", "<html/>", writer_id="probe",
                     artifact_kind=ae.ArtifactKind.HTML_REPORT)
    assert exc.value.ground is ae.DenialGround.CLASSIFICATION_NOT_ESTABLISHED
    assert not (tmp_path / "r.html").exists()


def test_none_establishment_is_distinct_from_unknown_classification():
    """A fact about the data, and a fact about the wiring, are not one thing."""
    ae.reset()
    assert ae.establishment() is None
    ip.reset()
    ae.establish(established_by="test")
    assert ae.establishment() is not None
    assert ae.establishment().classification is ae.DataClassification.UNKNOWN
    ae.reset()


def test_a_real_production_writer_refuses_when_unestablished(tmp_path):
    """Behavioral, on a production writer, not on the boundary's own API.

    A structural check that `report/narrative.py` contains the string
    `emit_text` is satisfied by a comment. This calls the writer.
    """
    from report import narrative as N
    ae.reset()
    html_out = tmp_path / "narrative.html"
    with pytest.raises(ae.EmissionDenied):
        N.emit_text(html_out, "<html/>", writer_id="narrative.report",
                    artifact_kind=ae.ArtifactKind.HTML_REPORT)
    assert not html_out.exists()


# ── 5. synthetic and public work must not be forced down a private path ─
def test_a_synthetic_run_may_write_anywhere(tmp_path):
    ae.reset()
    ip.record(ip.InputProvenance(kind=ip.SYNTHETIC))
    ae.establish(established_by="test")
    outside = tmp_path / "nested" / "synthetic.html"
    p = ae.emit_text(outside, "<html/>", writer_id="probe",
                     artifact_kind=ae.ArtifactKind.HTML_REPORT)
    assert p.exists()
    ip.reset()
    ae.reset()


def test_a_public_benchmark_run_may_write_anywhere(tmp_path):
    ae.reset()
    ip.record(ip.InputProvenance(kind=ip.PUBLIC_BENCHMARK,
                                 attested_by="operator"))
    ae.establish(established_by="test")
    p = ae.emit_json(tmp_path / "bench.json", {"ok": True}, writer_id="probe",
                     artifact_kind=ae.ArtifactKind.JSON_PAYLOAD)
    assert p.exists()
    ip.reset()
    ae.reset()


def test_the_classification_mapping_covers_every_provenance_kind():
    """A new provenance kind upstream must not silently become permissive."""
    for kind in ip.KINDS:
        cls = ae.classification_for_provenance_kind(kind)
        assert isinstance(cls, ae.DataClassification)
    assert (ae.classification_for_provenance_kind("a_kind_nobody_declared")
            is ae.DataClassification.UNKNOWN)
    assert (ae.classification_for_provenance_kind(ip.PERSONAL)
            is ae.DataClassification.PRIVATE_PERSONAL)
    assert (ae.classification_for_provenance_kind(ip.SYNTHETIC)
            is ae.DataClassification.SYNTHETIC_PUBLIC)


# ── 6. claiming an artifact is harmless requires an argument ────────────
def test_claiming_no_personal_content_requires_a_stated_rationale(private_dir):
    with pytest.raises(ae.EmissionDenied) as exc:
        ae.emit_json(private_dir / "meta.json", {"v": 1}, writer_id="probe",
                     artifact_kind=ae.ArtifactKind.RUN_DIAGNOSTIC,
                     sensitivity=ae.ArtifactSensitivity.NO_PERSONAL_CONTENT)
    assert exc.value.ground is ae.DenialGround.UNARGUED_NON_PERSONAL_CLAIM


def test_the_default_sensitivity_is_the_protective_one(private_dir):
    p = ae.emit_text(private_dir / "d.html", "<html/>", writer_id="probe",
                     artifact_kind=ae.ArtifactKind.HTML_REPORT)
    assert p.exists()
    rec = ae.emission_records()[-1]
    assert rec.sensitivity == (
        ae.ArtifactSensitivity.MAY_CONTAIN_GENOMIC_OR_HEALTH.value)


# ── 7. the ledger says what happened, including what left ───────────────
def test_every_emission_is_recorded_with_its_decision(private_dir):
    ae.emit_text(private_dir / "a.html", "<html/>", writer_id="w.a",
                 artifact_kind=ae.ArtifactKind.HTML_REPORT)
    ae.emit_json(private_dir / "b.json", {"x": 1}, writer_id="w.b",
                 artifact_kind=ae.ArtifactKind.JSON_PAYLOAD)
    recs = ae.emission_records()
    assert [r.writer_id for r in recs] == ["w.a", "w.b"]
    for r in recs:
        assert r.classification == (
            ae.DataClassification.PRIVATE_PERSONAL.value)
        assert r.trust == ae.DestinationTrust.DECLARED_PRIVATE_ROOT.value
        assert r.bytes_written and r.bytes_written > 0


def test_an_emission_must_name_its_writer(private_dir):
    with pytest.raises(ae.EmissionDenied) as exc:
        ae.emit_text(private_dir / "x.html", "<html/>", writer_id="",
                     artifact_kind=ae.ArtifactKind.HTML_REPORT)
    assert exc.value.ground is ae.DenialGround.WRITER_NOT_IDENTIFIED


def test_an_attested_export_outside_every_private_root_is_disclosed(
        private_dir):
    """The Desktop copy is permitted, and the run says it happened.

    `--pdf-desktop` is an explicit operator request, so refusing it
    would be wrong. What would also be wrong is emitting a personal
    report to a directory outside every private root -- where
    `.gitignore` has no reach and which this platform syncs -- without
    the run recording that it left.
    """
    src = private_dir / "r.pdf"
    src.write_bytes(b"%PDF-1.4")
    dest = Path.home() / "Desktop" / "__emission_boundary_test.pdf"
    if not dest.parent.is_dir():
        pytest.skip("no Desktop directory on this host")
    try:
        ae.emit_copy(src, dest, attested_export=True,
                     writer_id="probe.desktop",
                     artifact_kind=ae.ArtifactKind.PDF_REPORT)
        rec = ae.emission_records()[-1]
        assert rec.trust == (
            ae.DestinationTrust.OPERATOR_ATTESTED_EXPORT.value)
        assert rec.cloud_synced is True
        assert ae.emission_audit(ROOT)["cloud_synced_emissions"]
    finally:
        if dest.exists():
            dest.unlink()


def test_an_unproven_destination_is_refused_without_attestation(
        private_dir, unproven_path):
    src = private_dir / "r.pdf"
    src.write_bytes(b"%PDF-1.4")
    dest = unproven_path
    with pytest.raises(ae.EmissionDenied):
        ae.emit_copy(src, dest, writer_id="probe",
                     artifact_kind=ae.ArtifactKind.PDF_REPORT)
    assert not dest.exists()


# ── 8. the declarations the audit depends on must stay true ─────────────
def test_the_external_writer_registry_is_not_stale():
    """Subprocess and C-library writers are declared, so they can rot.

    A path handed to headless Chrome or to pyarrow is not detectable by
    AST, so those sites are declared by hand. One of the original
    declarations named a function that did not exist -- the audit
    caught it on its first run, and this is what keeps it caught.
    """
    reg = ae.audit_external_writer_registry(ROOT)
    assert reg["stale"] == [], reg["stale"]
    assert len(reg["verified"]) == reg["declared"]


def test_every_exclusion_states_a_reason_and_is_scoped_to_one_call():
    """An exclusion that widens to its function is an escape hatch.

    The first version of the exclusion list excluded `chip_to_vcf`
    because that function opens with a `DataFrame.copy()`, and thereby
    excused the seven real disk writes in the same function.
    """
    for e in ae.EXCLUDED_SITES:
        assert e.reason.strip(), e
        assert e.call, e
        if e.file != "core/artifact_emission.py":
            assert e.call != "*", (
                f"{e.file}::{e.func} excludes every call shape at once")


def test_the_audit_reports_the_counts_the_release_gate_requires():
    a = ae.emission_audit(ROOT)
    for key in ("writers_discovered", "writers_governed_by_emission_policy",
                "bypasses", "swallowed_privacy_denials",
                "unknown_classification_allow_paths"):
        assert key in a, key
    assert a["bypasses"] == 0
    assert a["swallowed_privacy_denials"] == 0
    assert a["unknown_classification_allow_paths"] == 0
    assert (a["writers_discovered"]
            == a["writers_governed_by_emission_policy"] + a["bypasses"])


def test_an_externally_written_path_is_reconciled_against_the_filesystem(
        private_dir):
    """`governed` must not mean "called authorization and then did anything".

    `authorize_external_write` returns a plain path, so a writer could
    authorize one destination and write another. The audit therefore
    checks the authorized paths against what is actually on disk rather
    than trusting that the two agree.
    """
    target = private_dir / "external.pdf"
    ae.authorize_external_write(
        target, writer_id="probe.external",
        artifact_kind=ae.ArtifactKind.PDF_REPORT)
    a = ae.emission_audit(ROOT)
    assert a["emissions_not_wrapped_by_boundary"] == 1
    assert str(target) in a["unwrapped_authorized_paths_absent_on_disk"]
    target.write_bytes(b"%PDF-")
    a = ae.emission_audit(ROOT)
    assert a["unwrapped_authorized_paths_absent_on_disk"] == []


# ── the establishment is wired where it has to be ───────────────────────
def test_the_pipeline_establishes_before_its_first_write():
    """Ordering, checked on the source that has to satisfy it.

    The earlier classification site sat below the `--compare-genome`
    write, which emits a second person's kinship data, and below the
    `--retry-failed` exit, which writes two artifacts and returns.
    """
    src = run_source()
    tree = ast.parse(src)
    # The run is `run_pipeline` plus the `run` function of each stage module; `run_source()` joins the stage modules
    # in run order, so source line order is execution order.
    fns = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in ("run_pipeline", "run")]
    import pipeline
    assert len([n for n in fns if n.name == "run"]) == len(pipeline._STAGES), "a stage module has no run() or two"
    establish_lines = [n.lineno for fn in fns for n in ast.walk(fn)
                       if isinstance(n, ast.Call)
                       and isinstance(n.func, ast.Attribute)
                       and n.func.attr == "establish"]
    emission_lines = [n.lineno for fn in fns for n in ast.walk(fn)
                      if isinstance(n, ast.Call)
                      and (getattr(n.func, "attr", None) in ae._EMISSION_CALLS
                           or getattr(n.func, "id", None)
                           in ae._EMISSION_CALLS)]
    assert establish_lines, "run_pipeline never establishes a classification"
    assert emission_lines, "run_pipeline emits nothing -- test is vacuous"
    assert min(establish_lines) < min(emission_lines), (
        f"establish at {min(establish_lines)} is after the first emission at "
        f"{min(emission_lines)}")


def test_the_pipeline_establishment_is_not_wrapped_in_a_broad_handler():
    """An establishment that can fail silently is the defect this replaces."""
    src = run_source()
    tree = ast.parse(src)

    enclosing: dict[int, bool] = {}

    def walk(node, in_try):
        if isinstance(node, ast.Try):
            broad = any(h.type is None
                        or "Exception" in ast.unparse(h.type)
                        for h in node.handlers)
            for stmt in node.body:
                walk(stmt, in_try or broad)
            for h in node.handlers:
                for stmt in h.body:
                    walk(stmt, in_try)
            for stmt in node.orelse + node.finalbody:
                walk(stmt, in_try)
            return
        if isinstance(node, ast.Call) and getattr(
                node.func, "attr", None) == "establish":
            enclosing[node.lineno] = in_try
        for child in ast.iter_child_nodes(node):
            walk(child, in_try)

    walk(tree, False)
    assert enclosing, "no establish() call found in the pipeline"
    swallowed = [ln for ln, inside in enclosing.items() if inside]
    assert not swallowed, (
        f"establish() at {swallowed} sits inside a broad exception handler")


def test_the_repo_has_no_second_emission_authority():
    """One authoritative emission policy, not two.

    The failure this whole tranche addresses is a check at the wrong
    altitude coexisting with the real write path. A second module
    offering its own `emit_*` surface would recreate it.
    """
    # Names assembled at runtime so this file is not its own hit.
    names = ["def " + "emit_" + suffix
             for suffix in ("text", "bytes", "json", "copy")]
    args = ["grep", "-rln", "--include=*.py"]
    for n in names:
        args += ["-e", n]
    out = subprocess.run(args + ["."], cwd=ROOT, capture_output=True,
                         text=True, timeout=60).stdout
    files = {f for f in out.split()
             if f and ".claude/worktrees" not in f
             and not f.startswith("./tests/")}
    assert files == {"./core/artifact_emission.py"}, files


if __name__ == "__main__":
    sys.exit(pytest.main([__file__, "-q"]))
