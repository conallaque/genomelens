# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The record diff engine (`core/record_diff.py`), tested directly on small synthetic records (nothing real).

It was moved out of the change-audit tool (2026-11-27) so that the audit and the local app's comparison of two runs share ONE engine; `tests/unit/test_change_audit.py` pins how the tool uses it
and these tests pin the engine itself: what is a difference, how a list is matched, what is ignored, and that the tool and the app really do use the same functions.
"""
from __future__ import annotations

import pytest

from core import record_diff as rd
from tools.dev import change_audit as ca


def paths(before, after, **kw):
    return sorted((p, k) for p, k, _b, _a in rd.diff_json(before, after, **kw))


def test_an_added_a_removed_and_a_changed_field_are_one_difference_each():
    before = {"a": 1, "b": {"c": "x", "d": 2}, "gone": True}
    after = {"a": 1, "b": {"c": "y", "d": 2}, "new": [1]}
    assert paths(before, after) == [("b.c", "changed"), ("gone", "removed"), ("new", "added")]
    assert {p: (b, a) for p, k, b, a in rd.diff_json(before, after)} == {"b.c": ("x", "y"), "gone": (True, None), "new": (None, [1])}


def test_numbers_are_equal_within_a_relative_1e_minus_9_and_a_bool_is_not_a_number():
    assert rd.diff_json({"x": 100.0}, {"x": 100.0 * (1 + 1e-12)}) == []
    assert paths({"x": 100.0}, {"x": 100.0 * (1 + 1e-6)}) == [("x", "changed")]
    assert paths({"x": 1}, {"x": True}) == [("x", "changed")]
    assert paths({"x": 1}, {"x": 1.0}) == []
    assert rd.is_number(3) and rd.is_number(2.5) and not rd.is_number(True) and not rd.is_number("3")


def test_fields_that_differ_on_every_run_by_nature_are_ignored_at_any_depth():
    before = {"generated": "t1", "meta": {"generated_at": "t1", "build_id": "b1"}, "rows": [{"id": "r", "created": "t1", "v": 1}]}
    after = {"generated": "t2", "meta": {"generated_at": "t2", "build_id": "b2"}, "rows": [{"id": "r", "created": "t2", "v": 1}]}
    assert paths(before, after) == [("meta.build_id", "changed")]                           # a stamp that moves with the code is not volatile
    assert {"generated", "generated_at", "created", "timestamp", "seconds"} <= rd.VOLATILE


def test_a_list_with_an_identity_is_matched_by_it_so_an_insertion_is_one_difference():
    before = {"findings": [{"finding_id": "F-1", "cost": 1}, {"finding_id": "F-2", "cost": 2}]}
    after = {"findings": [{"finding_id": "F-1", "cost": 1}, {"finding_id": "F-3", "cost": 9}, {"finding_id": "F-2", "cost": 2}]}
    assert paths(before, after) == [("findings[F-3]", "added")]                             # not a shift of F-2
    (diff,) = rd.diff_json(before, after)
    assert diff[3] == {"finding_id": "F-3", "cost": 9}                                      # the whole item, once
    assert paths(before, {"findings": [{"finding_id": "F-2", "cost": 3}]}) == [("findings[F-1]", "removed"), ("findings[F-2].cost", "changed")]


def test_the_first_identity_key_every_item_of_both_lists_has_and_that_is_unique_wins():
    before = [{"id": 1, "gene": "A", "v": 1}, {"id": 2, "gene": "A", "v": 2}]                # `gene` repeats, so it is no identity; `id` is
    after = [{"id": 2, "gene": "A", "v": 5}, {"id": 1, "gene": "A", "v": 1}]
    assert paths({"x": before}, {"x": after}) == [("x[2].v", "changed")]
    assert rd.IDENTITY_KEYS[0] == "finding_id" and "gene" in rd.IDENTITY_KEYS


def test_rows_written_as_lists_are_matched_by_their_first_element():
    before = {"decisions": [["lynch", 100.0], ["dpyd", 10.0]]}
    after = {"decisions": [["dpyd", 10.0], ["lynch", 110.0]]}
    assert paths(before, after) == [("decisions[lynch][1]", "changed")]


def test_a_list_with_no_identity_pairs_equal_items_first_then_the_most_alike_then_by_position():
    before = {"tags": ["x", "y"], "rows": [{"v": 1, "w": 1}, {"v": 2, "w": 2}]}
    after = {"tags": ["x", "y", "z"], "rows": [{"v": 2, "w": 2}, {"v": 1, "w": 9}]}
    assert paths(before, after) == [("rows[0].w", "changed"), ("tags[2]", "added")]


def test_a_reordering_is_a_difference_only_when_asked_for():
    before = {"ranked": [{"id": "a"}, {"id": "b"}, {"id": "c"}]}
    after = {"ranked": [{"id": "c"}, {"id": "a"}, {"id": "b"}]}
    assert rd.diff_json(before, after) == []
    assert paths(before, after, order=True) == [("ranked", "reordered")]
    ((_, _, b, a),) = rd.diff_json(before, after, order=True)
    assert (b, a) == (["a", "b", "c"], ["c", "a", "b"])


@pytest.mark.parametrize("before, after", [({}, {}), ([], []), (None, None), ("a", "a"), ({"a": [1, {"b": 2}]}, {"a": [1, {"b": 2}]})])
def test_equal_records_have_no_difference(before, after):
    assert rd.diff_json(before, after) == []


def test_a_value_that_changes_type_is_a_change_and_a_record_that_changes_shape_is_one_change():
    assert paths({"x": "1"}, {"x": 1}) == [("x", "changed")]
    assert paths({"x": {"a": 1}}, {"x": [1]}) == [("x", "changed")]
    assert paths({"x": None}, {"x": 0}) == [("x", "changed")]


def _row(benefit, finding, quantity, **kw):
    return {"benefit_id": benefit, "source_finding": finding, "quantity": quantity, "value": 0, **kw}


def test_rows_that_share_a_benefit_are_matched_by_benefit_finding_and_quantity():
    """`qualified_economics.results` repeats a benefit for its cost-offset and its net-benefit quantity and has refused rows with no benefit, so no one key is unique, but these three fields are."""
    before = {"results": [_row("b:a", "A", "OFFSET"), _row("b:a", "A", "NET"), _row("", "Refused finding", "OFFSET"), _row("b:z", "Z", "OFFSET")]}
    after = {"results": [_row("b:a", "A", "OFFSET"), _row("b:new", "N", "OFFSET"), _row("b:a", "A", "NET", value=5), _row("", "Refused finding", "OFFSET"), _row("b:z", "Z", "OFFSET")]}
    assert paths(before, after) == [("results[b:a / A / NET].value", "changed"), ("results[b:new / N / OFFSET]", "added")]          # the insertion is ONE difference; nothing after it shifts
    assert paths(after, before) == [("results[b:a / A / NET].value", "changed"), ("results[b:new / N / OFFSET]", "removed")]
    assert paths({"results": [_row("", "Refused finding", "OFFSET")]}, {"results": [_row("", "Refused finding", "OFFSET", value=1)]}) == [("results[Refused finding / OFFSET].value", "changed")]       # an empty part is left out of the key
    assert rd.COMPOSITE_KEYS and ("benefit_id", "source_finding", "quantity") in rd.COMPOSITE_KEYS


def test_a_row_that_went_and_another_that_came_are_two_differences_not_one_row_that_changed():
    """The old pairing by position reported a row's identity and qualification as changed when a row went and another came (the standard audit's 21 index artifacts)."""
    before = {"results": [_row("b:a", "A", "OFFSET"), _row("b:gone", "G", "OFFSET")]}
    after = {"results": [_row("b:a", "A", "OFFSET"), _row("b:came", "C", "OFFSET")]}
    assert paths(before, after) == [("results[b:came / C / OFFSET]", "added"), ("results[b:gone / G / OFFSET]", "removed")]


def test_a_composite_that_is_not_whole_or_not_unique_in_both_lists_is_not_used():
    duplicate = {"r": [_row("b:a", "A", "OFFSET"), _row("b:a", "A", "OFFSET", value=1)]}
    assert paths(duplicate, {"r": [_row("b:a", "A", "OFFSET"), _row("b:a", "A", "OFFSET", value=2)]}) == [("r[1].value", "changed")]       # by position, as for any list with no identity
    missing = [{"benefit_id": "b", "quantity": "Q", "v": 1}]                                                                              # no source_finding: not whole
    assert paths({"r": missing}, {"r": [{"benefit_id": "b", "quantity": "Q", "v": 2}]}) == [("r[0].v", "changed")]
    assert paths({"r": [_row("b", "F", "Q")]}, {"r": [{**_row("b", "F", "Q"), "source_finding": None}]}) == [("r[0].source_finding", "changed")]       # a None part is not a key either


def test_a_single_identity_key_still_wins_over_the_composite():
    before = {"r": [{"id": 1, **_row("b", "F", "Q")}, {"id": 2, **_row("b", "F", "Q2")}]}
    after = {"r": [{"id": 2, **_row("b", "F", "Q2")}, {"id": 1, **_row("b", "F", "Q", value=3)}]}
    assert paths(before, after) == [("r[1].value", "changed")]


def test_the_change_audit_and_the_app_use_the_same_engine():
    assert ca.diff_json is rd.diff_json and ca.VOLATILE is rd.VOLATILE and ca._is_number is rd.is_number
