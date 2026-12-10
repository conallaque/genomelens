# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D15 phase 39 - the engine's diagnostic is named for what it is.

`econ/engine.py` composes several findings routed to one condition on
the RISK SCALE and charges one cost of illness. That is epidemiology.
It was published under the key `"double_counting"`, which is the name of
a different operation -- credit attribution -- performed by a different
module on a different key.

The cost of the old name was not only rhetorical: an architecture check
tested `"double_counting" in engine.py` as SOURCE TEXT and was satisfied
by the engine's own key, so the one automated check that the ledger
governed the engine passed on a name collision.

Contract: §1 and §6.5 of docs/evidence/D15-AGGREGATION-SPEC.md
"""
from __future__ import annotations

import pathlib

import pytest

REPO = pathlib.Path(__file__).resolve().parent.parent.parent

#: Modules that participate in the engine's pooled-CEA output.
def _renderer_files():
    from report import renderers
    return [p.relative_to(REPO).as_posix() for p in renderers.source_files()]


_CONSUMERS = ("econ/methods/engine.py", "report/payload.py", *_renderer_files())


def test_the_engine_publishes_the_composition_key():
    src = (REPO / "econ/methods/engine.py").read_text()
    assert '"risk_scale_composition": {' in src


def test_the_engine_no_longer_publishes_a_dedup_named_key():
    """The definition, not just the reads. A renamed consumer reading an
    unrenamed producer is the worse half of a half-done rename."""
    src = (REPO / "econ/methods/engine.py").read_text()
    assert '"double_counting": {' not in src


@pytest.mark.parametrize("rel", _CONSUMERS)
def test_no_consumer_reads_the_old_key(rel):
    """Every consumer updated in the SAME commit as the producer. Two
    names for one field is how a second authority is born."""
    for line in (REPO / rel).read_text().splitlines():
        code = line.split("#", 1)[0]
        assert 'get("double_counting"' not in code, (rel, line)
        assert '["double_counting"]' not in code, (rel, line)


def test_the_composition_block_says_it_is_not_deduplication():
    """A reader who sees the figure must not infer a dedup authority
    ran. The explanation ships with the number."""
    src = (REPO / "econ/methods/engine.py").read_text()
    i = src.index('"risk_scale_composition": {')
    block = src[i:i + 2000]
    assert "NOT economic credit" in block


def test_the_engine_key_cannot_satisfy_an_architecture_check():
    """THE NAME COLLISION, ASSERTED DIRECTLY. `portfolio_closure` once
    tested for this substring in this file and concluded the ledger was
    consulted. Nothing in the engine may supply that substring as
    code again."""
    src = (REPO / "econ/methods/engine.py").read_text()
    code = [ln for ln in src.splitlines()
            if "double_counting" in ln.split("#", 1)[0]]
    assert code == [], code


def test_the_replacement_check_does_not_search_source_text():
    """And the check that replaced it must not have re-acquired the
    habit: reachability is traced by import graph, not by grepping a
    file for a name."""
    src = (REPO / "econ/audit/portfolio_closure.py").read_text()
    assert "read_text()" not in src.split(
        "PRODUCTION REACHABILITY, TRACED")[0]


def test_composition_and_attribution_are_different_modules():
    from econ import double_counting, engine
    assert hasattr(engine, "evaluate_pools")          # composition
    assert hasattr(double_counting, "aggregate_credits")   # attribution
    assert not hasattr(engine, "aggregate_credits")


# ── PHASE 38: exactly one canonical credit authority ──────────────────

def test_exactly_one_canonical_credit_authority_exists():
    """The map in §8 must stay true. Two functions that both decide
    subtotal entry is D15, whatever they are named."""
    from econ import double_counting as dc
    assert hasattr(dc, "aggregate_credits")
    # `aggregate_results` is a WRAPPER, not a second algorithm: its only
    # aggregation implementation must be the canonical one.
    import inspect
    src = inspect.getsource(dc.aggregate_results)
    assert "aggregate_credits(" in src
    for forbidden in ("fsum", "sum(", "seen", "+="):
        assert forbidden not in src, (
            f"{forbidden!r} in aggregate_results means credit logic has "
            f"started accumulating in the wrapper")


def test_the_duplicate_rule_has_one_implementation():
    src = (REPO / "econ/qualification/double_counting.py").read_text()
    assert src.count("def assert_unique_credit") == 1
    # And the lifetime layer must import it rather than reimplement it.
    lt = (REPO / "econ/lifetime/outputs.py").read_text()
    assert "assert_unique_credit" in lt
    assert "class DuplicateEconomicCredit" not in lt


def test_the_canonical_authority_is_production_reachable():
    """PHASE 35. Traced by import graph, not asserted by a label."""
    from econ.portfolio_closure import production_reachable_modules
    r = production_reachable_modules()
    assert "econ.qualification.double_counting" in r
    assert "econ.qualification.qualified_surface" in r


def test_the_surface_is_not_itself_a_credit_authority():
    """QUALIFICATION_ONLY in the §8 map. It may rank and filter for
    presentation; it may not resolve a credit collision."""
    import inspect

    from econ.qualified_surface import QualifiedEconomics
    src = inspect.getsource(QualifiedEconomics.aggregate)
    assert "aggregate_results" in src
    for forbidden in ("seen", "best[", "fsum"):
        assert forbidden not in src, forbidden
