# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Failure-class-aware split policy.

Run 02 performed 191 splits and 224 retries for 37 terminal failures, none of
which were size-related (16 identity echo, 21 malformed JSON). Bisecting a
batch does not change how a model formats a JSON document, so the generic
"failure -> bisect" rule multiplied model calls without addressing a cause.

But splitting also ISOLATES: one refused finding must not cost the other seven
in its batch. So the policy is not "stop splitting" -- it is "split shallowly
for isolation, split freely only when size is a plausible remedy, and never
bisect to depth 6 chasing a formatting bug."
"""
from __future__ import annotations

import json

import pytest

from interpret.batching import BatchStatus, plan_batches
from interpret.budget import TokenBudget
from interpret.engine import run_batch_with_recovery
from interpret.runstore import CoverageLedger
from interpret.work_ids import WorkIdMap

from tests.unit.test_interpretation_engine import answer, make_units


@pytest.fixture
def budget():
    return TokenBudget(context_tokens=16384)


def _malformed(batch):
    """A model that always emits unparseable JSON -- the Run-02 class."""
    return '[{"finding_id": "F0001", "plain_summary": "half', None


def _refuses_one(poison):
    def call(batch):
        if poison in batch.finding_ids:
            raise RuntimeError("model refused this batch")
        return answer(batch)
    return call


def test_truncated_output_may_split_but_stays_bounded(budget) -> None:
    """Truncation IS an output-size failure, so splitting is a real remedy.

    Measured, not assumed: against the live 120B model a 1-finding batch
    parsed cleanly while a 3-finding batch was cut off mid-object, because
    `max_output_tokens` was a FLAT 1,200 for every batch size. Splitting
    shrinks the document until it fits -- which is exactly why Run 02's
    bisection eventually "worked", at 191 splits of cost.

    The invariant is not "never split". It is: bounded, and nothing lost."""
    units = make_units(8, section="s")
    batch = plan_batches(units, budget, "r", "s")[0]
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section=batch.section_id)
    res = run_batch_with_recovery(batch, _malformed, coverage=cov)

    cov.verify()                                   # nothing unaccounted
    splits = [a for a in res.attempts if a.status is BatchStatus.SPLIT]
    # 8 findings bisecting to singletons is 7 splits; Run 02 reached depth 6
    # on batches far larger than this. The cap is the tree, not a cascade.
    assert len(splits) <= len(batch.finding_ids) - 1
    # every finding still has a terminal state
    assert cov.describe()["interpretation_failed"] == len(batch.finding_ids)


def test_output_budget_scales_with_batch_size(budget) -> None:
    """The flat 1,200-token output cap is what truncated Run 02's responses."""
    one = plan_batches(make_units(1, section="s"), budget, "r", "s")[0]
    many = plan_batches(make_units(8, section="s"), budget, "r", "s")[0]
    assert many.max_output_tokens > one.max_output_tokens, (
        "a batch of 8 needs more output room than a batch of 1")
    assert many.max_output_tokens >= 8 * 400


def test_a_refused_finding_is_still_isolated(budget) -> None:
    """Isolation is the legitimate reason to split. Do not lose it."""
    poison = "s:f3_0"
    units = make_units(8, section="s")
    batch = plan_batches(units, budget, "r", "s")[0]
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section=batch.section_id)
    res = run_batch_with_recovery(batch, _refuses_one(poison), coverage=cov)

    cov.verify()
    assert cov.describe()["interpretation_failed"] == 1, (
        "one poisoned finding must not cost the whole batch")
    assert cov.describe()["interpreted"] == len(batch.finding_ids) - 1


def test_failure_class_is_recorded_on_the_terminal_batch(budget) -> None:
    units = make_units(4, section="s")
    batch = plan_batches(units, budget, "r", "s")[0]
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section=batch.section_id)
    run_batch_with_recovery(batch, _malformed, coverage=cov)
    errors = " ".join(cov.failed.values())
    assert "class=" in errors, "policy decisions must be auditable"


def test_coverage_identity_holds_under_the_new_policy(budget) -> None:
    """Never improve runtime by making failures vanish from the ledger."""
    units = make_units(8, section="s")
    batch = plan_batches(units, budget, "r", "s")[0]
    cov = CoverageLedger()
    cov.declare(batch.finding_ids, section=batch.section_id)
    run_batch_with_recovery(batch, _malformed, coverage=cov)
    d = cov.describe()
    total = (d["interpreted"] + d["interpretation_failed"]
             + d.get("unsupported", 0) + d.get("excluded", 0))
    assert total == len(batch.finding_ids)
    cov.verify()
