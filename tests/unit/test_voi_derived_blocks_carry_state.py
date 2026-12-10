# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""VOI_DERIVED_PAYLOAD_BLOCKS_CARRY_FIGURES_WITHOUT_STATE (audit close-out 2026-10-21).

`real_option`, `risk_adjusted`, `utility`, `behavioral`, `welfare` and
`information_economics` are derived from the ex-post value of information. With
nothing priced they restate the test cost against nothing, and the payload
carried them with no state beside them. Each now carries the state
`econ.qualified_surface.voi_state` states for every other consumer. The figures
are not withheld or changed: the AI prompt and the report builders read them.
Synthetic inputs only.
"""
from __future__ import annotations

import copy

import pytest

from econ.value_of_information import VOI_DERIVED_BLOCKS


@pytest.fixture(scope="module", params=[{}, {"pooled_gene": "BRCA1"}],
                ids=["nothing_priced", "pooled_unqualified"])
def built(request):
    from tools.econ_reference_scenario import build
    return build(**request.param)


def _present(voi):
    return {k: voi[k] for k in VOI_DERIVED_BLOCKS
            if isinstance(voi.get(k), dict) and voi[k].get("available", True) is not False}


def test_every_available_block_carries_the_one_voi_state(built):
    from econ.qualified_surface import voi_state
    voi = built["voi_result"]
    blocks = _present(voi)
    assert len(blocks) >= 5, sorted(blocks)
    want = voi_state(voi)
    assert want["established"] is False and want["reason"]
    for k, b in blocks.items():
        assert b["voi_state"] == {"established": False, "reason": want["reason"]}, k


def test_the_state_reaches_the_machine_readable_payload(built):
    adv = built["payload"].advanced
    for block in (adv.real_options, adv.risk_preferences, adv.behavioral):
        assert block["voi_state"]["established"] is False
        assert block["voi_state"]["reason"]


def test_a_block_that_did_not_run_is_not_given_a_state(monkeypatch):
    """`available: False` blocks carry no figure, so no state is stamped. The block is made to fail on purpose: the BRCA1-pooled build
    used to fail it by accident (a missing EVPI), and at the 2026 threshold (D-038) it runs."""
    import econ.voi.value_of_information as V
    from tools.econ_reference_scenario import build

    def _fail(**_kw):
        raise RuntimeError("the block did not run")
    monkeypatch.setattr(V, "analyze_insurance_economics", _fail)
    voi = build(pooled_gene="BRCA1")["voi_result"]
    assert voi["information_economics"].get("available") is False
    assert "voi_state" not in voi["information_economics"]


def test_the_state_is_read_not_constant(monkeypatch):
    """Plant: a qualified VOI state is carried as established."""
    import econ.qualified_surface as qs
    monkeypatch.setattr(qs, "voi_state", lambda v: {
        "established": True, "reason": "", "value": 1.0, "ci": None,
        "statement": "planted"})
    from tools.econ_reference_scenario import build
    voi = build()["voi_result"]
    blocks = _present(voi)
    assert blocks and all(b["voi_state"] == {"established": True, "reason": ""}
                          for b in blocks.values())


def test_no_figure_in_any_block_changed(monkeypatch):
    """The stamp adds one key and moves nothing: the same run with the stamp
    switched off is identical block for block."""
    from tools.econ_reference_scenario import build
    stamped = build()["voi_result"]
    import econ.value_of_information as voi_mod
    monkeypatch.setattr(voi_mod, "VOI_DERIVED_BLOCKS", ())
    plain = build()["voi_result"]
    for k in VOI_DERIVED_BLOCKS:
        a = copy.deepcopy(stamped.get(k) or {})
        a.pop("voi_state", None)
        assert a == (plain.get(k) or {}), k
