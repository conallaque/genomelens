# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Hormone capability declarations must match production reachability.

THREE DISTINCT THINGS share the word "hormone" in this repository, and
conflating them is how a blanket claim goes wrong in either direction:

  1. the hormone SUBSYSTEM -- `wellness.hormone_*`, `report.hormone_html`,
     `core.marker_provenance`, `core.pdf_lab_tables`,
     `core.health_record_labs`, `wellness.phenoage_provenance`. Nine
     modules reachable only from `validation/`, plus
     `wellness.endocrine_context` reachable only from tests. ZERO executed
     on any of four traced `analyze.py` runs;
  2. hormone MARKERS in the clinical bloodwork panel -- `wellness.bloodwork`
     is production, and supplying testosterone and SHBG yields a
     "Hormones" system with measured values plus one DERIVED value;
  3. hormone TRAIT PREDICTION -- the "Predicted Biomarker & Trait Profile"
     section, genomically inferred from curated GWAS effect sizes, never
     measured.

A blanket `HORMONE_SUBSYSTEM = VALIDATION_ONLY` would have been wrong
about (2) and (3); a blanket "hormone analysis supported" would have been
wrong about (1). The status is genuinely mixed and is recorded that way.
"""
from __future__ import annotations

import json
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
ARTIFACT = ROOT / "validation" / "production_reachability.json"

#: The subsystem, as measured. Not inferred from filenames.
SUBSYSTEM_VALIDATION_ONLY = (
    "report.hormone_html",
    "wellness.hormone_genetics",
    "wellness.hormone_payload", "wellness.hormone_reconciliation",
    "wellness.phenoage_provenance",
)

#: PROMOTED DELIBERATELY, which is what this suite demanded be done rather
#: than edited around. `--bloodwork` accepts a PDF, and the consumer that
#: read it opened the path with `json.loads(read_text())` -- so a real PDF
#: failed with "'utf-8' codec can't decode byte 0xe2". Closing that required
#: one ingestion boundary (`core.bloodwork_ingest`), and the boundary had to
#: choose a normalized representation. It reuses the two modules below rather
#: than inventing a parallel schema:
#:
#:   core.marker_provenance      MarkerValue + the Provenance enum, which
#:                               already distinguished MEASURED from
#:                               SYNTHETIC_TEST_INPUT from DERIVED
#:   wellness.hormone_markers    classify_provenance, the page-level
#:                               synthetic-declaration classifier
#:
#: Both are now on the production import path. That is a genuine capability
#: change, recorded here as one, and the modules keep their own guarantees --
#: `classify_provenance` still reads only the document's words, never the
#: filename or page order.
#: PROMOTED 2026-09-23, and for the same reason as the two above: a second
#: implementation existed and the only way to remove it was to give the
#: boundary the capability it was working around.
#:
#: `validation/real_data_parity.py` read PDFs and XML health records itself
#: and built every marker with `provenance=Provenance.MEASURED` hardcoded --
#: so the harness meant to verify that production preserves provenance
#: overwrote provenance before comparing, and could not have failed. Removing
#: that required `core.bloodwork_ingest` to read health records, which it
#: never could: its docstring named `discover_labs_with_state` as the reader
#: that "dispatches on magic bytes" and then never wired it in.
#:
#:   core.health_record_labs   CCR/CCDA reading, now reached for XML input
#:   core.pdf_lab_tables       pulled in transitively by the above
#:
#: Both were already production-grade; what changed is that production now
#: reaches them. Recorded as a capability change rather than absorbed.
SUBSYSTEM_PROMOTED_TO_PRODUCTION = (
    "core.marker_provenance", "wellness.hormone_markers",
    "core.health_record_labs", "core.pdf_lab_tables",
)
SUBSYSTEM_TEST_ONLY = ("wellness.endocrine_context",)

#: Statuses that assert production reaches the code.
PRODUCTION_STATUSES = {"ACTIVE", "ACTIVE_UNDECLARED", "CONDITIONAL",
                       "REFUSED"}


@pytest.fixture(scope="module")
def doc() -> dict:
    return json.loads(ARTIFACT.read_text())


@pytest.fixture(scope="module")
def caps(doc) -> dict:
    return {c["capability"]: c for c in doc["capabilities"]}


# ── the measured reality ─────────────────────────────────────────────────
@pytest.mark.parametrize("module", SUBSYSTEM_VALIDATION_ONLY)
def test_each_subsystem_module_is_still_validation_only(doc, module):
    got = doc["module_seed_class"].get(module)
    assert got == "VALIDATION_ONLY", (
        f"{module} is now {got}. If it was wired into production that is a "
        f"real change and this suite must be revisited deliberately, not "
        f"updated to match.")


@pytest.mark.parametrize("module", SUBSYSTEM_TEST_ONLY)
def test_endocrine_context_is_still_test_only(doc, module):
    """A weaker status than the nine, recorded separately rather than
    folded in with them."""
    assert doc["module_seed_class"].get(module) == "TEST_ONLY"


def test_no_production_module_imports_the_hormone_subsystem():
    """The only production-namespace references are the cluster importing
    itself, plus one LOCATOR STRING in `core.curated_sources.DECLARED`
    which is not an import and whose own module is TEST_ONLY."""
    import re
    import subprocess

    tracked = subprocess.run(["git", "ls-files", "*.py"], cwd=ROOT,
                             capture_output=True, text=True,
                             check=True).stdout.split()
    hormone = (set(SUBSYSTEM_VALIDATION_ONLY) | set(SUBSYSTEM_TEST_ONLY)
               | set(SUBSYSTEM_PROMOTED_TO_PRODUCTION))
    own_files = {m.replace(".", "/") + ".py" for m in hormone}
    # THE ONE DECLARED CONSUMER, named so it cannot become a precedent.
    # `wellness/bloodwork_ingest.py` (moved from `core/` 2026-11-15) is the single `--bloodwork` ingestion
    # boundary. It reuses `core.marker_provenance` (MarkerValue, and the
    # Provenance enum that already separated MEASURED from
    # SYNTHETIC_TEST_INPUT) and `wellness.hormone_markers.classify_provenance`
    # rather than inventing a parallel schema and a second synthetic-
    # declaration classifier. Any OTHER production importer is still a
    # failure -- this exemption is one path, not an open door.
    own_files.add("wellness/bloodwork_ingest.py")
    offenders = []
    for rel in tracked:
        top = rel.split("/")[0]
        if top in ("tests", "tools", "validation", "benchmarks"):
            continue
        if rel in own_files:
            continue
        text = (ROOT / rel).read_text(encoding="utf-8", errors="ignore")
        for mod in hormone:
            # An IMPORT, not a mention: `import x.y` or `from x import y`.
            pkg, name = mod.rsplit(".", 1)
            if re.search(rf"^\s*(?:import\s+{re.escape(mod)}\b"
                         rf"|from\s+{re.escape(mod)}\s+import"
                         rf"|from\s+{re.escape(pkg)}\s+import\s+[^\n]*\b"
                         rf"{re.escape(name)}\b)", text, re.M):
                offenders.append(f"{rel} imports {mod}")
    assert not offenders, (
        "production now imports the hormone subsystem:\n  "
        + "\n  ".join(offenders))


# ── the capability declarations match ────────────────────────────────────
def test_the_subsystem_capability_claims_no_entrypoint(caps):
    c = caps["hormone_subsystem"]
    assert c["status"] == "VALIDATION_ONLY"
    assert c["entrypoint"] is None, (
        "a VALIDATION_ONLY capability naming a production entrypoint reads "
        "as production coverage")
    assert c["rendered"] is False


def test_no_hormone_capability_claims_production_without_evidence(caps):
    """THE FALSE-ACTIVE GATE. Any hormone capability asserting production
    must name an entrypoint, a producer and a consumer."""
    for name, c in caps.items():
        if "hormone" not in name:
            continue
        if c["status"] not in PRODUCTION_STATUSES:
            continue
        assert c.get("entrypoint"), f"{name}: {c['status']} with no entrypoint"
        assert c.get("producer"), f"{name}: {c['status']} with no producer"
        assert c.get("evidence"), f"{name}: {c['status']} with no evidence"
        # And it must not be one of the modules measured as non-production.
        producer = c.get("producer") or ""
        for mod in (*SUBSYSTEM_VALIDATION_ONLY, *SUBSYSTEM_TEST_ONLY,
                    *SUBSYSTEM_PROMOTED_TO_PRODUCTION):
            assert mod not in producer, (
                f"{name} is {c['status']} but its producer includes {mod}, "
                f"which is not production-reachable")


from tools.production_reachability import (
    capability_honesty_violations as _honesty_violations)


def test_the_honesty_rules_reject_a_planted_declaration():
    """THE NEGATIVE TEST, run in memory rather than by editing the
    committed artifact.

    Plants `hormone_subsystem.status = ACTIVE` while its producer is still
    the nine validation-only modules, which is exactly the false claim
    this phase exists to prevent.
    """
    planted = {
        "capability": "hormone_subsystem", "status": "ACTIVE",
        "entrypoint": "analyze.py", "rendered": True,
        "producer": "wellness.hormone_genetics, wellness.hormone_markers",
        "evidence": "asserted without measurement",
    }
    violations = _honesty_violations(planted)
    assert violations, "a false ACTIVE hormone declaration was accepted"
    assert any("wellness.hormone_genetics" in v for v in violations)

    # And the converse: the real declarations pass the same rules.
    doc = json.loads(ARTIFACT.read_text())
    for c in doc["capabilities"]:
        assert not _honesty_violations(c), _honesty_violations(c)


def test_a_production_claim_with_no_evidence_is_rejected():
    assert _honesty_violations({
        "capability": "hormone_subsystem", "status": "CONDITIONAL",
        "entrypoint": "analyze.py", "producer": "wellness.bloodwork"})


def test_every_hormone_capability_states_its_input_type(caps):
    """Step 6: measured, derived and inferred must never be interchangeable."""
    for name, c in caps.items():
        if "hormone" in name:
            assert c.get("input_type"), f"{name} states no input type"


# ── the production hormone paths that DO exist ───────────────────────────
def test_measured_hormone_markers_reach_the_production_panel():
    """Capability (2). Without this the suite could pass by declaring
    everything non-production, which would be the opposite error."""
    import wellness.bloodwork as bw

    r = bw.analyze_clinical_bloodwork(
        {"age": 54, "sex": "M", "testosterone": 480, "shbg": 32})
    systems = r.get("systems") or []
    horm = [s for s in systems if "ormon" in str(s.get("system", ""))]
    assert horm, "a supplied testosterone produced no Hormones system"
    ids = {m["id"] for m in horm[0]["markers"]}
    assert {"testosterone", "shbg"} <= ids


def test_a_derived_hormone_value_is_never_labelled_measured():
    """Step 6, and the one that would matter clinically. Free testosterone
    is COMPUTED from total testosterone and SHBG."""
    import wellness.bloodwork as bw

    r = bw.analyze_clinical_bloodwork(
        {"age": 54, "sex": "M", "testosterone": 480, "shbg": 32})
    horm = [s for s in (r.get("systems") or [])
            if "ormon" in str(s.get("system", ""))][0]
    by_id = {m["id"]: m for m in horm["markers"]}
    free = by_id["free_testosterone"]
    assert free["derived"] is True, (
        "free testosterone is computed from two other markers and must not "
        "be presented as a measured result")
    assert "est." in free["name"].lower() or "estimat" in free["name"].lower()
    assert by_id["testosterone"]["derived"] is False
    assert r["n_derived"] >= 1


def test_the_predicted_trait_section_does_not_claim_measurement():
    """Capability (3). Genomically inferred hormone TRAIT scores."""
    import inspect

    from report import renderers
    src = renderers.source_text()
    i = src.index("Predicted biomarker & trait profile")   # F2 (c): sentence case
    block = src[i:i + 600]
    assert "hormones" in block.lower()
    assert "Predicted" in block
    assert "scoring" in block.lower() or "effect sizes" in block.lower(), (
        "the section names hormones among its biomarkers without saying "
        "the values are scored rather than measured")


# ── PhenoAge must not be swept up with the hormone subsystem ─────────────
def test_phenoage_separation_is_preserved(doc, caps):
    """Step 13. Both use laboratory data; only one is production.

    `wellness.phenoage_inputs` is the production input contract.
    `wellness.phenoage_provenance` is a validation-only sibling. The names
    differ by one word and the statuses differ entirely.
    """
    assert doc["module_seed_class"].get("wellness.phenoage_inputs") == \
        "PROD_IMPORTED", "the PhenoAge input contract left production"
    assert doc["module_seed_class"].get("wellness.phenoage_provenance") == \
        "VALIDATION_ONLY"
    pa = caps["phenoage"]
    assert pa["status"] == "CONDITIONAL", (
        f"PhenoAge is now {pa['status']}; it must not be downgraded "
        f"alongside the hormone subsystem")
    assert pa["rendered"] is True
    assert pa.get("entrypoint") == "analyze.py"


def test_phenoage_is_not_listed_as_part_of_the_hormone_subsystem(caps):
    producer = caps["hormone_subsystem"].get("producer") or ""
    assert "phenoage_inputs" not in producer, (
        "the production PhenoAge contract is listed inside the "
        "validation-only hormone subsystem")


# ── a production report must not imply hormone analysis ran ──────────────
def test_a_report_without_hormone_labs_does_not_claim_hormone_results():
    """Step 12. The clinical panel must not assert a Hormones system when
    no hormone value was supplied."""
    import wellness.bloodwork as bw

    r = bw.analyze_clinical_bloodwork(
        {"age": 54, "sex": "M", "glucose": 92, "albumin": 4.2})
    horm = [s for s in (r.get("systems") or [])
            if "ormon" in str(s.get("system", ""))]
    for s in horm:
        assert not s.get("markers"), (
            "a Hormones system was rendered with markers when no hormone "
            "value was supplied")


# ── the promotion is real, and stays measured ───────────────────────────
@pytest.mark.parametrize("module", SUBSYSTEM_PROMOTED_TO_PRODUCTION)
def test_a_promoted_module_is_actually_reached_by_production(doc, module):
    """Anti-vacuity for the promotion. Moving a name out of the
    validation-only tuple must be justified by the measured closure, not by
    wanting the suite green."""
    assert doc["module_seed_class"].get(module) == "PROD_IMPORTED", (
        f"{module} was declared promoted but the closure does not reach it")


def test_the_promotion_is_justified_by_the_bloodwork_boundary():
    """Names the reason in code, so the promotion cannot become folklore."""
    import inspect

    from core import bloodwork_ingest
    src = inspect.getsource(bloodwork_ingest)
    assert "from core.marker_provenance import" in src
    assert "classify_provenance" in src
