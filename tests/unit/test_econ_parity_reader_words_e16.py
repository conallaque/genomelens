# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E16 (ledger E-317, found by the first run-dir parity check of the rebased stack on 2026-11-26): the parity gate looked for a result's raw id in the page text.

A canonical result with no value (a result the model could not establish) is "rendered" when the page names it. The gate looked for its identity, `benefit:pooled:net_monetary_benefit`,
in the visible text. E6 put identities in words at the write boundary (`report.reader_text`: "pooled analysis: net monetary benefit"), so on a real run the gate reported 16 canonical
results "not rendered anywhere" that the pages did name, and the test of the reference scenario never saw it, because that scenario's pages are built without the boundary. The gate now
accepts the identity's words too. These tests run the reference scenario's pages as built and as the pipeline writes them, and check the gate still flags a result no page names. Each
fails on the gate at E15. Synthetic inputs only."""
from __future__ import annotations

import contextlib
import io

import pytest

with contextlib.redirect_stdout(io.StringIO()):
    from report.reader_text import identifiers_in_words, reader_text
    from tools.audit import econ_parity as ep
    from tools.demo.econ_reference_scenario import artifacts, build


@pytest.fixture(scope="module")
def scenario():
    with contextlib.redirect_stdout(io.StringIO()):
        built = build()
        return built, artifacts(built)


def _valueless(built) -> list[str]:
    _idx, results, _derived, _payload = ep._index(built)
    return sorted({e.benefit_id for e in results if e.value is None and e.benefit_id})


def test_the_pages_as_built_name_every_result_with_no_value(scenario):
    built, arts = scenario
    assert ep.audit(built, arts)["unrendered_results"] == []


def test_the_pages_as_the_pipeline_writes_them_do_too(scenario):
    built, arts = scenario
    got = ep.audit(built, {name: reader_text(html) for name, html in arts.items()})
    assert got["unrendered_results"] == [] and got["gates"]["ENTITY_LEVEL_PARITY"] == "PASS", got["unrendered_results"][:3]


def test_every_identity_of_the_scenario_has_words_of_its_own(scenario):
    built, _arts = scenario
    ids = _valueless(built)
    assert len(ids) >= 8, "non-vacuity: the scenario has results with no value"
    assert all(identifiers_in_words(i) != i for i in ids), [i for i in ids if identifiers_in_words(i) == i]


def test_a_result_no_page_names_in_either_form_is_still_flagged(scenario):
    built, arts = scenario
    target = _valueless(built)[0]
    words = identifiers_in_words(target)
    gone = {name: reader_text(html).replace(words, "").replace(target, "") for name, html in arts.items()}
    flagged = {r["benefit_id"] for r in ep.audit(built, gone)["unrendered_results"]}
    assert target in flagged
