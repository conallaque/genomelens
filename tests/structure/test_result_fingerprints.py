# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The result-fingerprint recorder (`tools/dev/result_fingerprints.py`) sees what a code move could change.

Run on small functions defined here: a result, an in-place change to an argument during the call, the order of calls
and a raised exception each change the record, and a target called inside another target's call is covered by the
outer one. The recorder needs `sys.monitoring` (Python 3.12 and later).
"""
import contextlib
import sys

import pytest

from tools.dev import result_fingerprints as rf

pytestmark = pytest.mark.skipif(sys.version_info < (3, 12), reason="sys.monitoring needs Python 3.12 or later")


def _toy(xs, n=1):
    xs.append(n)
    return sum(xs)


def _outer(xs):
    return _toy(xs) + _toy(xs, 2)


def _mutate(xs, k):
    xs.append(k)
    return 0


def _fails(x):
    raise ValueError(x)


def _recording(targets, body):
    rec = rf.Recorder({label: f"{__name__}:{name}" for label, name in targets.items()})
    rec.labels = {rf.resolve(spec).__code__: label for label, spec in rec.targets.items()}
    rec.enable()
    try:
        body()
    finally:
        rec.disable()
    return rec.record()


def _only(record: dict) -> dict:
    (entry,) = record.values()
    return entry


def test_each_call_is_fingerprinted_in_order_under_the_running_test():
    rec = _recording({"toy": "_toy"}, lambda: (_toy([]), _toy([5], 2)))
    (key,) = rec
    assert key.endswith("test_each_call_is_fingerprinted_in_order_under_the_running_test::toy")
    entry = rec[key]
    assert entry["count"] == 2 and len(entry["first"]) == 2 and entry["first"][0] != entry["first"][1]
    assert _only(_recording({"toy": "_toy"}, lambda: (_toy([5], 2), _toy([])))) != entry, "call order counts"


def test_a_change_made_to_an_argument_during_the_call_is_seen():
    # The same input and the same return value; only what the call did to its argument differs.
    one = _only(_recording({"mutate": "_mutate"}, lambda: _mutate([], 1)))
    two = _only(_recording({"mutate": "_mutate"}, lambda: _mutate([], 2)))
    again = _only(_recording({"mutate": "_mutate"}, lambda: _mutate([], 1)))
    assert one != two and one == again


def test_a_target_inside_another_target_is_covered_by_the_outer_call():
    rec = _recording({"outer": "_outer", "toy": "_toy"}, lambda: _outer([]))
    assert [k.rsplit("::", 1)[1] for k in rec] == ["outer"] and _only(rec)["count"] == 1


def test_a_raised_exception_is_recorded_with_its_type_and_message():
    def call(message):
        def body():
            with contextlib.suppress(ValueError):
                _fails(message)
        return body
    assert _only(_recording({"fails": "_fails"}, call("boom")))["first"] == ["raised ValueError: boom"]
    assert _only(_recording({"fails": "_fails"}, call("bang"))) != _only(_recording({"fails": "_fails"}, call("boom")))


def test_a_record_does_not_depend_on_the_checkout_or_temporary_folders():
    import tempfile
    temp = tempfile.gettempdir()
    assert rf.normalize(f"{rf.ROOT}/data/x.tsv") == "<root>/data/x.tsv"
    assert rf.normalize(f"{temp}/pytest-of-u/pytest-41/test_a0/f") == rf.normalize(f"{temp}/pytest-of-u/pytest-7/test_a0/f")
    assert rf.normalize("<object at 0x7f8e9a1b2c3d>") == "<object at 0x?>"


def test_a_generator_cannot_be_a_target():
    with pytest.raises(SystemExit):
        rf.resolve(f"{__name__}:_a_generator")


def _a_generator():
    yield 1


def test_compare_reports_missing_new_and_changed_and_skips_unstable():
    a = {"count": 1, "digest": "d1", "first": ["f1"]}
    old = {"calls": {"t::x": a, "t::y": a, "t::z": a}, "unstable": ["t::z"]}
    new = {"calls": {"t::x": {"count": 1, "digest": "d2", "first": ["f2"]}, "t::w": a,
                     "t::z": {"count": 2, "digest": "d9", "first": ["f9"]}}}
    assert rf.compare(old, new) == {"missing": ["t::y"], "new": ["t::w"], "changed": ["t::x"]}
    assert "call 1 differs" in rf._report(old, new, rf.compare(old, new))
