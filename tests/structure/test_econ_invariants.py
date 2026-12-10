# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economics facts that moving code must keep exactly still match `validation/econ_invariants.json`.

They are the curated table names that `params` discovers (each bound to one object everywhere), the order and contents
of `CARRIER_VALUES`, and the pediatric tables after each revision pass (`tools/dev/econ_invariants.py`, computed in a
fresh interpreter). After an intended change to one of them, rerun `python -m tools.dev.econ_invariants --write` and
review the difference.
"""
import json

import pytest

from tools.dev import econ_invariants as inv

RECORD = json.loads(inv.RECORD.read_text())
pytestmark = pytest.mark.skipif(RECORD.get("environment") != inv.environment(),
                                reason=f"recorded under {RECORD.get('environment')}; the numbers can differ under "
                                       f"{inv.environment()}")


@pytest.fixture(scope="module")
def now() -> dict:
    return inv.facts()


def test_params_discovers_the_same_curated_tables_each_as_one_object(now):
    assert now["curated_tables"]["names"] == RECORD["curated_tables"]["names"], inv.differences(RECORD, now)
    assert not now["curated_tables"]["copies"], f"bound to a different object in: {now['curated_tables']['copies']}"


def test_carrier_values_keep_their_order_and_contents(now):
    assert now["carrier_values"]["keys"] == RECORD["carrier_values"]["keys"], "the order is the outputs' row order"
    assert now["carrier_values"]["fingerprint"] == RECORD["carrier_values"]["fingerprint"], "a value's contents changed"


def test_the_pediatric_tables_after_each_revision_pass_are_unchanged(now):
    assert now["pediatric_passes"] == RECORD["pediatric_passes"], inv.differences(RECORD, now)


def test_a_difference_names_the_first_pass_that_differs():
    passes = [["_a", "x"], ["_b", "y"], ["_c", "z"]]
    old = {"curated_tables": {"names": ["A"], "copies": {}}, "carrier_values": {"keys": ["k"], "fingerprint": "f"},
           "pediatric_passes": passes}
    new = json.loads(json.dumps(old))
    new["pediatric_passes"][1][1] = "changed"
    new["pediatric_passes"][2][1] = "changed too"
    assert inv.differences(old, new) == ["pediatric passes: the tables differ after pass 2 (_b) and possibly later"]
    new = json.loads(json.dumps(old))
    new["carrier_values"]["keys"] = ["k", "k2"]
    assert inv.differences(old, new) == ["CARRIER_VALUES: the keys or their order changed"]
