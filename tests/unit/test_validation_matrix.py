# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The trustworthiness gate. Checks conditions, never a `validated` flag."""

from collections import Counter

import pytest

from tools.validation_matrix import TERMINAL, build, rows

_D = build()
_R = rows()

FORBIDDEN = {"MODEL_GAP", "UNRESOLVED", "PARTIAL", "UNKNOWN", "TODO", ""}


def test_exactly_thirty_six_rows():
    assert len(_R) == 40 == _D["total_findings"] == _D["executed"]  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)
    assert len({x["finding_id"] for x in _R}) == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)


def test_every_row_ends_in_a_terminal_status():
    """No PARTIAL, UNRESOLVED, UNKNOWN or TODO survives."""
    assert _D["terminal_status"] == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)
    for x in _R:
        s = x["final_validation_status"]
        assert s in TERMINAL, f"{x['finding_id']} is {s}"
        assert s not in FORBIDDEN


def test_model_gap_reaches_zero_without_sweeping():
    """The ten monogenic rows became refusals and scenarios on
    ESTABLISHED reasons, not by reclassification into a softer bucket.
    A refusal whose reason is structural is a finished result."""
    assert _D["model_gap"] == 0 and _D["model_conflict"] == 0
    fh = [x for x in _R if "hypercholesterolemia" in x["finding"]]
    assert len(fh) == 6
    for x in fh:
        assert x["final_validation_status"] == "VALIDATED_REFUSAL"
        assert "STRUCTURALLY ZERO INCREMENT" in x["limitations"]
    hboc = [x for x in _R if "BRCA" in x["finding"]]
    assert len(hboc) == 4
    assert all(x["final_validation_status"] == "VALIDATED_SCENARIO"
               for x in hboc)


def test_every_row_carries_both_pathway_identities():
    """No aggregation fallback may collapse unrelated findings because
    metadata is missing."""
    assert _D["rows_with_pathway_ids"] == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)
    for x in _R:
        assert x["clinical_pathway_id"] and x["economic_pathway_id"]
        assert x["clinical_pathway_id"] not in FORBIDDEN


def test_multi_gene_pathways_share_an_id_and_others_never_do():
    """Sharing is intentional for one decision across genes, and must
    never happen accidentally between unrelated findings."""
    shared = Counter(x["economic_pathway_id"] for x in _R)
    for pid, n in shared.items():
        genes = {x["gene"] for x in _R if x["economic_pathway_id"] == pid}
        assert len(genes) == 1, f"{pid} shared across unrelated {genes}"
    warfarin = [x for x in _R if x["gene"] == "CYP2C9,VKORC1"]
    assert len({x["economic_pathway_id"] for x in warfarin}) == 1


def test_no_row_reports_a_fake_zero():
    """Absent economics are None, never 0.0 standing in for missing."""
    assert _D["fake_zero"] == 0
    for x in _R:
        for k in ("incremental_cost", "incremental_qalys", "nmb"):
            assert x[k] is None or x[k] != 0.0


def test_negative_and_null_results_are_representable():
    """A trustworthy model must be able to show an intervention is not
    worth doing, and to show that nothing was detected."""
    assert any(x["incremental_cost"] and x["incremental_cost"] > 0
               for x in _R)                      # a cost increase
    assert any("NULL" in x["limitations"].upper() for x in _R)
    assert any("misses threshold" in x["uncertainty"] for x in _R)


def test_unsourced_parameters_are_counted_not_hidden():
    """THE INVARIANT THIS BUILD DOES NOT MEET, stated rather than
    asserted away. Most rows contain at least one model default, so
    'unsourced material parameters: 0' is FALSE for this build and the
    matrix must say so rather than claim otherwise."""
    assert _D["rows_containing_a_model_default"] == 11  # DPYD production row 2026-10-15: was 9
    assert _D["rows_containing_a_model_default"] > 0
    flagged = {x["finding_id"] for x in _R
               if x["parameter_validation"] == "CONTAINS_MODEL_DEFAULT"}
    assert flagged == set(_D["model_default_rows"])


def test_every_row_names_its_limitations():
    """A validated row is not an unqualified one."""
    for x in _R:
        assert len(x["limitations"]) > 40, x["finding_id"]


def test_external_validation_is_classified_not_assumed():
    """Directional agreement alone is never called validation."""
    allowed = {"DIRECTLY_COMPARABLE", "PARTIALLY_COMPARABLE",
               "DIFFERENT_COMPARATOR", "DIFFERENT_POPULATION",
               "NOT_COMPARABLE"}
    for x in _R:
        assert x["external_validation"] in allowed
    # Nothing in this build is directly comparable, and saying so is
    # the honest state rather than a failure.
    assert not any(x["external_validation"] == "DIRECTLY_COMPARABLE"
                   for x in _R)


def test_the_matrix_reconciles_with_the_live_engine_count():
    from econ.finding_disposition import accounting
    from tests.unit.test_finding_disposition_accounting import _RESULTS
    assert accounting(_RESULTS)["total_findings"] == len(_R) == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)


def test_scenario_rows_inherit_their_pathway_identity_not_new_parameters():
    """A scenario is a different question over the SAME decision, so it
    shares that decision's economic identity and its exposure. Giving it
    a separate parameter would imply a separate decision and invite the
    double counting the identity work exists to prevent."""
    scen = [x for x in _R if x["final_validation_status"]
            == "VALIDATED_SCENARIO" and "antiplatelet" in x["finding"]]
    assert len(scen) == 3
    clop = [x for x in _R if x["finding"].startswith("CYP2C19 / clop")]
    assert scen[0]["economic_pathway_id"] == clop[0]["economic_pathway_id"]
    assert scen[0]["exposure_source"] == clop[0]["exposure_source"]
    assert "not separately credited" in scen[0]["dedup_validation"]
