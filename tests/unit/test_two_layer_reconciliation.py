# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The two-layer artifact must stay honest about both layers."""

from tools.two_layer_reconciliation import build

_D = build()


def test_both_layers_total_thirty_six_independently():
    assert _D["total"] == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)
    assert sum(_D["disposition_layer"].values()) == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)
    assert sum(_D["qualification_layer"].values()) == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)


def test_the_layers_are_different_partitions_not_copies():
    """THE 13-VERSUS-9 REGRESSION. If these ever became identical, one
    would have been made to stand in for the other, which is the
    conflation this artifact exists to prevent."""
    assert _D["disposition_layer"] != _D["qualification_layer"]
    assert set(_D["disposition_layer"]) != set(_D["qualification_layer"])


def test_every_row_prints_both_statuses_and_a_binding_dimension():
    for r in _D["rows"]:
        assert r["disposition"]
        assert r["qualification_status"]
        assert r["qualification_binding_dimension"]
        assert r["comparator_decision"] and r["attribution_decision"]


def test_identity_is_closed():
    assert _D["canonical_identities"] == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)
    assert _D["legacy_identities"] == 0
    for r in _D["rows"]:
        assert r["economic_pathway_id"].startswith("benefit:")


def test_no_row_collapses_the_two_layers_into_one():
    """A row refused in one layer and unresolved in the other is
    coherent, and the artifact must be able to show it."""
    mixed = [r for r in _D["rows"]
             if r["disposition"] == "refused_or_error"
             and r["qualification_status"] != "refused"]
    same = [r for r in _D["rows"]
            if r["disposition"] == "refused_or_error"
            and r["qualification_status"] == "refused"]
    # Both shapes must be representable; today all three refusals align,
    # and the artifact would still print a divergence if one appeared.
    assert len(same) + len(mixed) == 3
    assert _D["reporting_is_consistent"]


def test_every_row_carries_all_six_gate_verdicts():
    """PART 26. A blank gate is indistinguishable from one nobody
    asked about, so every row answers all six."""
    fields = ("effect", "comparator_admissibility", "attribution",
              "transportability", "precision", "model_completeness")
    for r in _D["rows"]:
        for f in fields:
            assert r[f], f"{r['finding_id']} has no {f} verdict"
        assert isinstance(r["gates_passed"], int)
        assert r["terminal"]


def test_terminal_statuses_cover_all_thirty_six():
    assert sum(_D["terminal_statuses"].values()) == 40  # was 38 before B17 split the CYP2D6 finding in two (batch 2 adds the tricyclic rows), 36 before the DPYD production row (2026-10-15)


def test_no_row_passes_all_six_gates_today():
    """The honest state, pinned so it cannot drift upward silently."""
    assert _D["rows_passing_all_six"] == 0
    assert max(_D["gates_passed_distribution"]) in ("4", 4)


def test_a_non_pgx_row_takes_its_terminal_from_its_disposition():
    """Defaulting them to an evidence gap said 'more research would fix
    this' about rows where economics is the wrong frame, or where the
    beneficiary is a different person. Research closes neither."""
    repro = [r for r in _D["rows"]
             if r["disposition"] == "reproductive_only"]
    assert repro and repro[0]["terminal"] == "VALIDATED_REPRODUCTIVE"
    na = [r for r in _D["rows"]
          if r["disposition"] == "not_economically_applicable"]
    assert na and all(x["terminal"] == "VALIDATED_NOT_APPLICABLE"
                      for x in na)
