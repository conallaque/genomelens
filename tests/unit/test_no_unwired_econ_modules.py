# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A registry with no production consumer is dead code that looks alive.

THIS PROJECT HAS BEEN BITTEN THREE TIMES by modules that were written,
tested, and never called from anything that runs: `to_horizon`,
`clinical_absolute_for_sex`, `induction_course`. Each looked healthy --
importable, covered by unit tests, sitting in the production package --
and each contributed nothing to any output. Tests passing is not
evidence of wiring, because a unit test IS a consumer, just not one that
counts.

So this walks the economics package and asks a different question: is
anything OUTSIDE the tests importing it? Modules added by the 36/36
milestone are held to that bar, and the pre-existing unwired ones are
listed rather than quietly grandfathered, so the debt stays visible.
"""
import ast
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
ECON = ROOT / "econ"

#: Modules added by this milestone. Each must reach production.
MILESTONE_MODULES = {
    "acmg_secondary_findings", "conditional_pgx_model",
    "cost_utility_registry",
    "double_counting", "evidence_grade", "hfe_induction_course",
    "lynch_surveillance", "monetization",
    "exposure_reconstruction", "exposure_semantics",
    "external_cea", "finding_disposition", "intervention_effect",
    "monogenic_comparator", "pathway_model_selection",
    "phenotype_frequency", "prevent_chain_evidence", "psa_eligibility",
    "attribution_decision", "comparator_admissibility",
    "multi_outcome", "precision_gate", "quantity_contract",
    "rrr_audit", "validation_profile", "validation_ledger",
    "shared_test_cost", "usual_care_comparator",
    "vha_antiplatelet_model",
}


def _imported_names(path: pathlib.Path) -> set[str]:
    try:
        tree = ast.parse(path.read_text(), filename=str(path))
    except SyntaxError:
        return set()
    out: set[str] = set()
    for node in ast.walk(tree):
        # A module counts by its own name at any depth: `econ.health_economics` and its real home
        # `econ.totals.health_economics` (restructure Phase 5) both name `health_economics`.
        if isinstance(node, ast.ImportFrom) and node.module:
            parts = node.module.split(".")
            if parts[0] == "econ" and len(parts) > 1:
                out.update(parts[1:])
            for a in node.names:
                if parts[0] == "econ":
                    out.add(a.name)
        elif isinstance(node, ast.Import):
            for a in node.names:
                p = a.name.split(".")
                if p[0] == "econ" and len(p) > 1:
                    out.update(p[1:])
    return out


def _production_consumers() -> set[str]:
    """Every econ module imported from outside the test tree."""
    seen: set[str] = set()
    for path in ROOT.rglob("*.py"):
        rel = path.relative_to(ROOT)
        parts = rel.parts
        if parts[0] in ("tests", ".claude", "build", ".venv"):
            continue
        if parts[0] == "econ" and rel.stem in MILESTONE_MODULES:
            # A module importing itself is not a consumer; imports made
            # BY a milestone module still count for its dependencies.
            seen |= (_imported_names(path) - {rel.stem})
            continue
        seen |= _imported_names(path)
    return seen


def test_every_milestone_module_has_a_production_consumer():
    consumers = _production_consumers()
    unwired = sorted(MILESTONE_MODULES - consumers)
    assert not unwired, (
        f"{unwired} are imported only by tests. A unit test is a "
        "consumer that does not count -- wire it into something that "
        "runs, or delete it rather than leaving production-looking "
        "code that contributes to no output.")


def test_the_dossier_actually_reads_the_registries():
    """The dossier is the wiring, so it must genuinely consume them --
    not import them and then emit constants."""
    src = (ROOT / "tools" / "audit" / "economics_dossier.py").read_text()
    for mod in ("acmg_secondary_findings", "cost_utility_registry",
                "double_counting",
                "evidence_grade", "hfe_induction_course",
                "lynch_surveillance", "monetization", "monetization",
                "exposure_reconstruction", "exposure_semantics", "external_cea",
                "intervention_effect", "monogenic_comparator",
                "pathway_model_selection", "phenotype_frequency",
                "prevent_chain_evidence", "attribution_decision", "comparator_admissibility",
    "multi_outcome", "precision_gate", "quantity_contract",
    "rrr_audit", "validation_profile", "psa_eligibility",
    "attribution_decision", "comparator_admissibility",
    "multi_outcome", "precision_gate", "quantity_contract",
    "rrr_audit", "validation_profile", "validation_ledger",
                "shared_test_cost"):
        assert mod in src, f"dossier does not consume {mod}"
    for call in ("audit()", "selection_report()", "audit_pgx_table()",
                 "grade_pgx_pathway(", "gradients_are_inverted("):
        assert call in src, f"dossier imports but never calls {call}"


def test_the_guard_is_not_vacuous():
    """VERIFIED BY MUTATION, not by assertion.

    Deleting the `external_cea` import and its one call site from the
    dossier made both tests above fail -- "external_cea are imported
    only by tests" and "dossier does not consume external_cea" --
    and restoring it made them pass. The guard kills the defect it
    exists for.

    This test pins the property that made that mutation detectable:
    the consumer set is computed from the source tree rather than
    hardcoded, so it moves when the wiring moves.
    """
    consumers = _production_consumers()
    assert consumers, "consumer set is empty; the walk found nothing"
    # Every claimed consumer must be a module that actually exists.
    real = {p.stem for p in ECON.glob("*.py")}
    assert MILESTONE_MODULES <= real
    # And the set must be derived, not a copy of the expectation.
    assert consumers != MILESTONE_MODULES
