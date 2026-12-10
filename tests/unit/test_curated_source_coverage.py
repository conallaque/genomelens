# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every production-reachable curated variant must be identity-auditable.

THE GAP THIS CLOSES, AND WHY A LIST WOULD NOT HAVE. All seven of the
highest-risk curated rows are absent from `core.snp_registry.SNPS`, so
`risk/carrier.py`'s `audit_against_registry` filed each under
`registry_missing` and never checked them -- while `core/genome_input.py` still
handed them coordinates via `_carrier_position_map()`. Reachable by the
back-fill, invisible to the audit.

A hand-maintained roster of "tables to validate" fails in exactly that shape:
the table most needing checks is the one nobody remembered to list. So
`core.curated_sources` discovers tables STRUCTURALLY -- walking the packages
for anything carrying rsIDs at any nesting depth, dicts or dataclasses alike.
Two shapes prove the point: `pgx.hla.HLA_TAGS` nests rsIDs under a per-allele
`tags` sub-list, and `core.cftr_panel.CFTR_PANEL` is dataclasses with `.rsid`
attributes. A shallow scan finds neither, and the HLA table contains a
confirmed permanently-dead tag.

What a source is ALLOWED to say cannot be discovered, only declared, so
`DECLARED` carries it -- and anything undeclared is UNKNOWN, which fails here.
Adding a curated table costs one line; forgetting costs a red test instead of a
silent bypass.
"""
from __future__ import annotations

from core.curated_sources import (DECLARED, annotate, bypasses, discover_all,
                                  partial_coverage, undeclared)

# The bypasses that existed when this test was written. This set may SHRINK and
# must never GROW. It is a ratchet, not an allowlist: each entry is a known
# open defect recorded in docs/history/ALLELE-RECONCILIATION.md, not an accepted exception.
KNOWN_BYPASSES_AT_BASELINE: set[str] = set()
#
# EMPTY AS OF 2026-09-22, and the ratchet above is what requires it to stay
# that way. All four sources now route through a production-reachable
# identity gate, declared in `core.curated_sources.DECLARED` and consulted
# by the consumer a traced `analyze.py` run executes:
#
#   data/snp_database.json   609  analyze.curated_row_is_orientable
#                                 (already ran inside tier1_lookup; it was
#                                  recorded as "NONE" while running)
#   core.snp_registry.SNPS   109  core.curated_identity.registry_entry_verdict
#                                 via risk_dose_from_df
#   pgx.hla.HLA_TAGS          12  core.curated_identity.tag_verdict
#                                 via analyze_hla
#   pgx.novelty_panels.NOVELTY_PANELS
#                             10  core.curated_identity.panel_variant_verdict
#                                 via analyze_novelty_panels
#
# None of the four was closed by exemption, by downgrading its finding
# class, or by a PARTIAL label. No legitimate finding changed: the three
# new gates verify 119 of 131 variants, find 0 conflicts, and leave the
# remainder as IDENTITY_UNKNOWN rather than promoting or refusing them.


def test_every_discovered_source_declares_what_it_may_say():
    """An undeclared curated table is an ungoverned one."""
    missing = undeclared()
    assert not missing, (
        "curated variant tables with no declared finding_class -- add them to "
        "core.curated_sources.DECLARED with a finding class and either an "
        "identity gate or a written exemption reason:\n  "
        + "\n  ".join(f"{s.locator} ({s.n_variants} variants)" for s in missing))


def test_discovery_finds_the_two_shapes_a_shallow_scan_misses():
    """Guards the discovery itself. If this regresses, every assertion below
    becomes vacuously true and the suite would still be green."""
    found = {s.locator for s in discover_all()}
    assert "pgx.hla.HLA_TAGS" in found, "nested tag sub-lists not discovered"
    assert "core.cftr_panel.CFTR_PANEL" in found, "dataclass tables not discovered"
    assert "data/snp_database.json" in found, "data-file sources not discovered"


def test_discovery_is_not_trivially_empty():
    """A discovery that finds nothing would satisfy every coverage assertion."""
    sources = annotate(discover_all())
    assert len(sources) >= 20, f"only {len(sources)} curated sources discovered"
    total = sum(s.n_variants for s in sources)
    assert total >= 1000, f"only {total} curated variants discovered"
    clinical = [s for s in sources if s.is_clinically_consequential]
    assert len(clinical) >= 8, "clinically consequential sources not identified"


def test_no_new_curated_source_bypasses_validation():
    """THE RATCHET. Green today; fails the moment a new ungated clinical
    source appears."""
    current = {s.locator for s in bypasses()}
    new = current - KNOWN_BYPASSES_AT_BASELINE
    assert not new, (
        "new clinically consequential curated source(s) with NO identity "
        "gate:\n  " + "\n  ".join(sorted(new))
        + "\n\nEither route it through the canonical identity layer or declare "
          "an exemption with a reason in core.curated_sources.DECLARED.")


def test_closed_bypasses_are_removed_from_the_baseline():
    """Keeps the ratchet honest: once a bypass is fixed its baseline entry must
    go, so the set cannot quietly stop meaning anything."""
    current = {s.locator for s in bypasses()}
    stale = KNOWN_BYPASSES_AT_BASELINE - current
    assert not stale, (
        "these are no longer bypasses; remove them from "
        "KNOWN_BYPASSES_AT_BASELINE so the ratchet keeps tightening:\n  "
        + "\n  ".join(sorted(stale)))


def test_partial_coverage_is_recorded_rather_than_counted_as_covered():
    """A PARTIAL gate is a known gap, not coverage. `audit_against_registry`
    runs on CARRIER_VARIANTS but skips every rsID absent from SNPS -- which is
    where all seven highest-risk rows live."""
    partial = partial_coverage()
    assert partial, "expected partial-coverage sources to be recorded"
    for s in partial:
        assert s.identity_gate.startswith("PARTIAL:"), s.locator
        assert len(s.identity_gate) > len("PARTIAL:"), (
            f"{s.locator}: PARTIAL gate must state what is not covered")


def test_exemptions_carry_a_written_reason():
    """An exemption without a reason is a bypass with better manners."""
    for s in annotate(discover_all()):
        if s.exempt_reason:
            assert not s.is_clinically_consequential, (
                f"{s.locator} is exempt but classed {s.finding_class}; a "
                f"clinically consequential source cannot be exempted")
            assert len(s.exempt_reason) > 20, (
                f"{s.locator}: exemption reason is too thin to review")


def test_declared_gates_name_something_real():
    """A gate that names a nonexistent validator is worse than none."""
    import importlib
    for locator, (_fc, gate, _ex) in DECLARED.items():
        if not gate or gate == "NONE" or gate.startswith("PARTIAL"):
            continue
        mod_path, _, attr = gate.rpartition(".")
        mod = importlib.import_module(mod_path)
        assert hasattr(mod, attr), f"{locator}: gate {gate} does not exist"


# ── the stop-condition test: intentionally red until every bypass is closed ──

def test_stop_condition_no_clinical_curated_source_bypasses_validation():
    """INTENTIONALLY RED. Part of the identity-phase stop condition.

    Turns green only when every clinically consequential curated source is
    either routed through the canonical identity gate or exempted with a
    reason. It must not be satisfied by reclassifying a source to a lower
    finding class -- the class must reflect what the source can actually make
    the report say.
    """
    open_bypasses = sorted((s.locator, s.n_variants, s.finding_class)
                           for s in bypasses())
    assert not open_bypasses, (
        f"{len(open_bypasses)} clinically consequential curated source(s) can "
        f"produce a finding without passing any identity gate, covering "
        f"{sum(n for _, n, _ in open_bypasses)} curated variants:\n  "
        + "\n  ".join(f"{loc} ({n} variants, {fc})"
                      for loc, n, fc in open_bypasses))
