# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Compare two parsed JSON records field by field: what was added, what was removed, what changed (L0 foundation, standard library only).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Moved from `tools/dev/change_audit.py` (2026-11-27) so that the change audit (developer tooling) and the local app's comparison of two runs (`serve/compare.py`, product code, which never
imports `tools/`) use ONE engine and cannot disagree about what a difference is. Behavior is unchanged; `tests/unit/test_change_audit.py` pins it, and a rerun of the batch-5 audit with the moved
engine wrote a `differences.tsv` identical to the one written before the move.

A record is a parsed JSON value. `diff_json(before, after)` returns every difference as (path, kind, before, after), kind `added`, `removed`, `changed` (or `reordered` with `order=True`):
objects are compared key by key (the fields in `VOLATILE` differ on every run by nature and are ignored); a list whose items carry an identity (`IDENTITY_KEYS`: the first key that every item of
BOTH lists has, unique in each; or the first element of a row written as a list; or, when no single key is unique, a set of fields that is on every item and unique in each list: `COMPOSITE_KEYS`) is matched
by it, so an item inserted in the middle is ONE `added` difference and not a shift of everything after it; any other list is matched by content, then by the fields the items share, then by position; numbers are
equal within a relative 1e-9.
"""
from __future__ import annotations

import json
import math

IDENTITY_KEYS = ("finding_id", "id", "rsid", "pathway_id", "economic_pathway_id", "condition_id", "gene", "name", "key", "decision", "decision_key", "label", "finding")
#: Lists whose items have no single key that is unique but a SET of fields that is on every item and unique in each list, tried only after IDENTITY_KEYS: the rows of `qualified_economics.results` (a benefit repeats
#: for its cost-offset and its net-benefit quantity, and a refused row has no benefit at all, so its finding names it). The key shown in a path joins the parts that are not empty with " / ".
COMPOSITE_KEYS = (("benefit_id", "source_finding", "quantity"),)
#: Fields that differ on every run by nature (the last name of the path).
VOLATILE = frozenset({"generated", "generated_at", "built_at", "created", "created_at", "run_id", "timestamp", "elapsed_seconds", "seconds", "date_generated"})
#: the most pairs of left-over items of a list without an identity that are scored for how many fields they share (beyond it they pair by position)
_SIMILARITY_LIMIT = 40_000


def is_number(x: object) -> bool:
    return isinstance(x, int | float) and not isinstance(x, bool)


# ── comparing two records ────────────────────────────────────────────────────────────────────────────────────────────

def _common_identity(before: list, after: list) -> tuple[list[str], list[str]] | None:
    """A key for every item of two lists, under the first of IDENTITY_KEYS that is on every item of BOTH and unique in each (one list gaining an identity the other lacks is then
    matched by a key they share); for a list of rows written as lists (`["dpyd", 49.3, "EXPECTED"]`), the first element of each row; otherwise None, and the items are matched by their content."""
    if not before or not after:
        return None
    if all(isinstance(i, list) and i and isinstance(i[0], str | int) and not isinstance(i[0], bool) for i in (*before, *after)):         # a list of rows written as lists: the first element names the row
        keys = [[str(i[0]) for i in items] for items in (before, after)]
        return (keys[0], keys[1]) if all(len(set(k)) == len(k) for k in keys) else None
    if not all(isinstance(i, dict) for i in (*before, *after)):
        return None
    for key in IDENTITY_KEYS:
        values = [[i.get(key) for i in items] for items in (before, after)]
        if all(isinstance(v, str | int) and not isinstance(v, bool) for v in (*values[0], *values[1])):
            keys = [[str(v) for v in vs] for vs in values]
            if all(len(set(k)) == len(k) for k in keys):
                return keys[0], keys[1]
    for parts in COMPOSITE_KEYS:
        tuples = [[tuple(i.get(p) for p in parts) for i in items] for items in (before, after)]
        if all(isinstance(x, str | int) and not isinstance(x, bool) for ts in tuples for t in ts for x in t):
            keys = [[" / ".join(str(x) for x in t if x != "") for t in ts] for ts in tuples]
            if all(len(set(k)) == len(k) for k in keys):
                return keys[0], keys[1]
    return None


def _strip(x: object) -> object:
    """A record without the fields that differ on every run by nature."""
    if isinstance(x, dict):
        return {k: _strip(v) for k, v in x.items() if str(k) not in VOLATILE}
    if isinstance(x, list):
        return [_strip(v) for v in x]
    return x


def _content(x: object) -> str:
    return json.dumps(_strip(x), sort_keys=True, ensure_ascii=False, default=str)


def _fields(item: object) -> dict[str, str] | None:
    """The content of each field of an object item (None for any other item), for telling which changed item is the version of which."""
    return {str(k): _content(v) for k, v in item.items() if str(k) not in VOLATILE} if isinstance(item, dict) else None


def _pair_unkeyed(before: list, after: list) -> list[tuple[int | None, int | None, bool]]:
    """(index in before, index in after, same content) for every item of two lists with no identity: items with the same content pair up first, each once and in order, so that an item
    inserted or removed in the middle is ONE difference and not a shift of everything after it; what is left pairs by position, and any surplus is added or removed."""
    waiting: dict[str, list[int]] = {}
    for j, item in enumerate(after):
        waiting.setdefault(_content(item), []).append(j)
    pairs: list[tuple[int | None, int | None, bool]] = []
    left_before: list[int] = []
    taken: set[int] = set()
    for i, item in enumerate(before):
        same = waiting.get(_content(item))
        if same:
            j = same.pop(0)
            taken.add(j)
            pairs.append((i, j, True))
        else:
            left_before.append(i)
    left_after = [j for j in range(len(after)) if j not in taken]
    if len(left_before) * len(left_after) <= _SIMILARITY_LIMIT:                       # what is left: the item that shares most fields with it is the changed version of it
        fields_b, fields_a = {i: _fields(before[i]) for i in left_before}, {j: _fields(after[j]) for j in left_after}
        scored = sorted((-sum(1 for k, s in fb.items() if fa.get(k) == s), abs(i - j), i, j)
                        for i, fb in fields_b.items() if fb is not None for j, fa in fields_a.items() if fa is not None)
        used_before: set[int] = set()
        used_after: set[int] = set()
        for negative, _, i, j in scored:
            if negative < 0 and i not in used_before and j not in used_after:
                used_before.add(i)
                used_after.add(j)
                pairs.append((i, j, False))
        left_before = [i for i in left_before if i not in used_before]
        left_after = [j for j in left_after if j not in used_after]
    for n in range(max(len(left_before), len(left_after))):                           # an item with nothing in common with any other (all its fields moved) pairs by position
        pairs.append((left_before[n] if n < len(left_before) else None, left_after[n] if n < len(left_after) else None, False))
    return pairs


def _equal(a: object, b: object) -> bool:
    if is_number(a) and is_number(b):
        return math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12)
    if isinstance(a, dict | list) or isinstance(b, dict | list):
        return a == b
    return type(a) is type(b) and a == b


def diff_json(before: object, after: object, path: str = "", order: bool = False) -> list[tuple[str, str, object, object]]:
    """The differences between two parsed records as (path, kind, before, after); a whole added or removed object or list item is ONE difference, at its own path. With `order`, a list
    whose items present in both have changed their relative order is one more difference, of kind `reordered`, at the list's own path (before and after hold the two orders)."""
    out: list[tuple[str, str, object, object]] = []
    if isinstance(before, dict) and isinstance(after, dict):
        for key in sorted(set(before) | set(after), key=str):
            sub = f"{path}.{key}" if path else str(key)
            if str(key) in VOLATILE:
                continue
            if key not in before:
                out.append((sub, "added", None, after[key]))
            elif key not in after:
                out.append((sub, "removed", before[key], None))
            else:
                out += diff_json(before[key], after[key], sub, order)
    elif isinstance(before, list) and isinstance(after, list):
        out += _diff_lists(before, after, path, order)
    elif not _equal(before, after):
        out.append((path, "changed", before, after))
    return out


def _diff_lists(before: list, after: list, path: str, order: bool) -> list[tuple[str, str, object, object]]:
    out: list[tuple[str, str, object, object]] = []
    keys = _common_identity(before, after)
    if keys is not None:
        ka, kb = keys
        index_a, index_b = dict(zip(ka, before, strict=True)), dict(zip(kb, after, strict=True))
        for key in [k for k in ka if k in index_b] + [k for k in ka if k not in index_b] + [k for k in kb if k not in index_a]:
            sub = f"{path}[{key}]"
            if key not in index_a:
                out.append((sub, "added", None, index_b[key]))
            elif key not in index_b:
                out.append((sub, "removed", index_a[key], None))
            else:
                out += diff_json(index_a[key], index_b[key], sub, order)
        kept_before, kept_after = [k for k in ka if k in index_b], [k for k in kb if k in index_a]
        if order and kept_before != kept_after:
            out.append((path, "reordered", kept_before, kept_after))
        return out
    pairs = _pair_unkeyed(before, after)
    for i, j, same in pairs:
        if i is None and j is not None:
            out.append((f"{path}[{j}]", "added", None, after[j]))
        elif j is None and i is not None:
            out.append((f"{path}[{i}]", "removed", before[i], None))
        elif i is not None and j is not None and not same:
            out += diff_json(before[i], after[j], f"{path}[{i}]", order)
    both = sorted((i, j) for i, j, _ in pairs if i is not None and j is not None)
    if order and [j for _, j in both] != sorted(j for _, j in both):
        out.append((path, "reordered", [i for i, _ in both], [j for _, j in both]))
    return out
