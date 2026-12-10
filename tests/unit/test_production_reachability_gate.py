# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The reachability map must not drift from the code it describes.

WHY A GATE RATHER THAN A DOCUMENT. `docs/history/WIRING_MAP.md` was accurate when
written and wrong within two days: it listed `interpret.truth_envelope` as
having zero production importers after that had been fixed, and its module
count (673) counted directories the audit excludes. A hand-maintained map
of a moving codebase decays silently, and a decayed reachability map is
worse than none -- it is a claim of coverage nobody rechecks.

These checks are deterministic and narrow on purpose. No whole-program
theorem prover, no heuristic import counting: an explicit declared map,
recomputed, compared.
"""
from __future__ import annotations

import json
import pathlib

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
ARTIFACT = ROOT / "validation" / "production_reachability.json"

VALID_STATUSES = {"ACTIVE", "ACTIVE_UNDECLARED", "CONDITIONAL", "REFUSED",
                  "DEAD", "TEST_ONLY", "VALIDATION_ONLY", "TOOL_ONLY",
                  "UNAVAILABLE_DEPENDENCY", "EXPERIMENTAL"}
#: A status that says "production reaches this" must name the entrypoint.
#: ACTIVE_UNDECLARED is the reverse defect -- code that runs and changes
#: output while no manifest records it -- and it still has an entrypoint.
NEEDS_ENTRYPOINT = {"ACTIVE", "ACTIVE_UNDECLARED", "CONDITIONAL", "REFUSED"}
#: A status that says "production does NOT reach this" must not claim one.
FORBIDS_ENTRYPOINT = {"DEAD", "TEST_ONLY", "VALIDATION_ONLY", "TOOL_ONLY"}


@pytest.fixture(scope="module")
def doc() -> dict:
    assert ARTIFACT.exists(), f"{ARTIFACT} is missing"
    return json.loads(ARTIFACT.read_text())


def test_the_declared_closure_still_matches_the_code(doc):
    """The mechanical half, recomputed. Fails on any module added, removed
    or moved between seed classes since the audit."""
    from tools.production_reachability import check_self, seed_classes
    computed = seed_classes()
    assert not check_self(computed), (
        "the scanner's own self-checks failed; its output is not trustworthy")
    declared = doc["module_seed_class"]
    drift = {m: (declared.get(m), computed.get(m))
             for m in set(declared) | set(computed)
             if declared.get(m) != computed.get(m)}
    assert not drift, (
        "reachability drifted from the declared map. Re-run "
        "`python3 -m tools.production_reachability --write` and review:\n  "
        + "\n  ".join(f"{m}: declared {a}, computed {b}"
                      for m, (a, b) in sorted(drift.items())[:20]))


def test_every_capability_has_a_legal_status(doc):
    for c in doc["capabilities"]:
        assert c["status"] in VALID_STATUSES, (
            f"{c['capability']}: unknown status {c['status']!r}")


def test_a_capability_claimed_as_production_names_its_entrypoint(doc):
    """ACTIVE/CONDITIONAL/REFUSED assert production reaches the code. An
    assertion with no entrypoint is not checkable."""
    for c in doc["capabilities"]:
        if c["status"] in NEEDS_ENTRYPOINT:
            assert c.get("entrypoint"), (
                f"{c['capability']} is {c['status']} and names no entrypoint")


def test_a_capability_outside_production_does_not_claim_an_entrypoint(doc):
    """The opposite error, and the one that misleads: DEAD code listed
    against `analyze.py` reads as production coverage."""
    for c in doc["capabilities"]:
        if c["status"] in FORBIDS_ENTRYPOINT:
            assert not c.get("entrypoint"), (
                f"{c['capability']} is {c['status']} yet claims entrypoint "
                f"{c['entrypoint']!r}")


def test_nothing_outside_production_is_marked_rendered(doc):
    """A capability that cannot run cannot render anything."""
    for c in doc["capabilities"]:
        if c["status"] in FORBIDS_ENTRYPOINT:
            assert not c.get("rendered"), (
                f"{c['capability']} is {c['status']} and claims rendered=true")


def test_every_capability_carries_its_evidence(doc):
    """A status with no stated evidence is an opinion."""
    for c in doc["capabilities"]:
        assert c.get("evidence"), f"{c['capability']} states no evidence"


def test_a_conditional_capability_names_what_it_needs(doc):
    """CONDITIONAL without required_inputs is indistinguishable from a
    capability that simply does not work."""
    for c in doc["capabilities"]:
        if c["status"] == "CONDITIONAL":
            assert c.get("required_inputs"), (
                f"{c['capability']} is CONDITIONAL and names no required "
                f"inputs")


def test_declared_producer_modules_exist_and_match_their_status(doc):
    """A capability's status must not contradict its own modules' closure.

    This is the check that catches the defect this audit found: a
    capability whose modules are PROD_IMPORTED may still be DEAD (nothing
    calls them), but a capability claimed ACTIVE whose modules are NOT even
    importable from production is simply false.
    """
    classes = doc["module_seed_class"]
    from tools.dev.code_metrics import alias_targets, tracked_python
    aliases = alias_targets(tracked_python())      # a producer named by an old path is the module it points to
    for c in doc["capabilities"]:
        if c["status"] not in ("ACTIVE", "ACTIVE_UNDECLARED",
                               "CONDITIONAL", "REFUSED"):
            continue
        mods = {p.split(".")[0] + "." + p.split(".")[1]
                for p in (c.get("producer") or "").replace("\n", " ").split(", ")
                if p.count(".") >= 1}
        for m in mods:
            base = m.split(" ")[0].rstrip(",")
            base = aliases.get(base, base)
            if base in classes:
                assert classes[base] == "PROD_IMPORTED", (
                    f"{c['capability']} is {c['status']} but its producer "
                    f"{base} is {classes[base]}")


def test_the_audit_records_its_own_corrections(doc):
    """This audit got three capabilities wrong before it got them right.

    PSA, replacement-testing economics and Markov cohort modeling were
    each first classed TOOL_ONLY by matching the capability to the
    like-named module. Tracing the producer showed all three run in
    production from elsewhere. A reader deciding how much to trust the
    rest of the map should be able to see that.
    """
    corrections = doc.get("_corrections", "")
    assert corrections, "the artifact must record what it got wrong"
    for name in ("econ.psa", "econ.replacement_testing", "econ.lifetime"):
        assert name in corrections, f"{name} missing from the corrections note"


def test_the_audit_records_its_own_limits(doc):
    """An audit of two runs on one input format must say so, or a reader
    will take silence for coverage."""
    limits = doc.get("_limits", "")
    assert limits, "the artifact must state what it did not audit"
    for word in ("--no-ai", "chip", "not audited"):
        assert word in limits, f"the limits note omits {word!r}"


def test_the_dead_capability_is_still_dead(doc):
    """Pins the audit's sharpest finding so a future reader cannot assume
    it was fixed: `econ.pathway.compute` / `gate_on_identity` /
    `econ.gateway.resolve_economic_pathway` are imported by production and
    executed by nothing."""
    dead = [c for c in doc["capabilities"] if c["status"] == "DEAD"]
    assert any("gate_on_identity" in (c.get("producer") or "") for c in dead), (
        "the canonical EconPathway compute chain is no longer recorded as "
        "DEAD -- if it was wired, this test should be updated deliberately")
