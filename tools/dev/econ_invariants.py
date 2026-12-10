# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Facts about the economics tables that moving code must keep exactly: names, objects, order, and the pediatric passes.

Layer: outside the product (developer tooling). Moving code between modules can change behavior without changing any
function's code, through what is found by name and in what order. This records the three places in this repository
where that can happen, in `validation/econ_invariants.json`; `tests/structure/test_econ_invariants.py` checks them.

- Curated tables. `econ.parameters.params._curated_tables` finds the curated tables by name in `health_economics`
  (names ending `_ECONOMICS` or `_COSTS`), and the provenance audit counts what it finds. The names must stay exactly
  these, and every econ module that binds one of the names must bind the same object: a copy is a second table that
  the audit does not see. Every real econ module is loaded before the scan, so the answer does not depend on what
  else happens to be imported.
- Carrier values. `econ.totals.modeled_total.CARRIER_VALUES` is built in several steps, and its order is the row order
  in the outputs.
- Pediatric passes. `econ/research/pediatric_models.py` builds its models at import time, then applies dated revision
  passes in order, some of which loop over every condition. A fingerprint of the module's tables after each pass,
  taken in a fresh interpreter during the real import (the sibling modules register into it), pins each pass's
  effect. Only the module's own tables are fingerprinted (upper-case names, paths left out), by
  `tools.dev.connections_trace`, with the checkout's place blanked in every string, so the record holds in any checkout.

All three are computed in one fresh interpreter with a fixed hash seed, so a test that checks them changes nothing in
its own process. The record names the Python and numpy versions and the platform it was made under; the numbers can
differ under others (on Linux the CARRIER_VALUES fingerprint differs from the macOS record, most likely in the last
digits of floating-point results), so the check is skipped there.

    python -m tools.dev.econ_invariants            print the current facts
    python -m tools.dev.econ_invariants --write    rewrite the record
    python -m tools.dev.econ_invariants --check    exit 1 if a fact differs from the record
"""
from __future__ import annotations

import argparse
import ast
import json
import os
import platform
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

RECORD = ROOT / "validation" / "econ_invariants.json"
PEDIATRIC = "econ/research/pediatric_models.py"


def curated_tables() -> dict:
    """The names `params` discovers, in order, and any loaded econ module binding one of them to another object."""
    from econ.parameters import params
    from econ.totals import health_economics as he
    found = params._curated_tables(he)
    copies = {}
    for name, obj in found:
        other = sorted(m for m, mod in list(sys.modules.items()) if m.startswith("econ")
                       and name in getattr(mod, "__dict__", {}) and mod.__dict__[name] is not obj)
        if other:
            copies[name] = other
    return {"names": [n for n, _ in found], "copies": copies}


def carrier_values() -> dict:
    """The keys of `CARRIER_VALUES` in order, and a fingerprint of the whole tuple."""
    from econ.totals import modeled_total as mt
    from tools.dev.connections_trace import fingerprint
    return {"keys": [cv.key for cv in mt.CARRIER_VALUES], "fingerprint": fingerprint(mt.CARRIER_VALUES, _blank_root)}


def _blank_root(text: str) -> str:
    return text.replace(str(ROOT), "<root>")


def environment() -> dict:
    import numpy
    return {"python": "{}.{}".format(*sys.version_info[:2]), "numpy": numpy.__version__,
            "platform": f"{sys.platform}-{platform.machine()}"}


def pass_names() -> list[str]:
    """The functions `pediatric_models` calls at module level and inside `_apply_research`: its passes."""
    tree = ast.parse((ROOT / PEDIATRIC).read_text(encoding="utf-8"))
    names: list[str] = []

    def calls(body):
        for stmt in body:
            if isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Call) and isinstance(stmt.value.func, ast.Name):
                names.append(stmt.value.func.id)
    calls(tree.body)
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == "_apply_research":
            calls(node.body)
    return sorted(set(names))


_CHILD = r"""
import importlib, json, pathlib, sys
root, target, names = sys.argv[1], sys.argv[2], set(json.loads(sys.argv[3]))
sys.path.insert(0, root)
from tools.dev.connections_trace import fingerprint
blank = lambda s: s.replace(root, "<root>")
out = []
def profile(frame, event, arg):
    if event != "return" or frame.f_code.co_filename != target or frame.f_code.co_name not in names:
        return
    caller = frame.f_back
    if caller is None or caller.f_code.co_filename != target or caller.f_code.co_name not in ("<module>", "_apply_research"):
        return
    g = frame.f_globals
    out.append([frame.f_code.co_name, fingerprint({k: g[k] for k in sorted(g) if k.isupper() and not hasattr(g[k], "__path__")
                                                    and type(g[k]).__name__ != "module"
                                                    and not isinstance(g[k], pathlib.PurePath)}, blank)])
sys.setprofile(profile)
import econ.research.pediatric_models
sys.setprofile(None)
from tools.dev import econ_invariants as inv
from tools.dev.econ_coverage import modules
for path in modules():                        # every real econ module, so the copies scan sees them all
    importlib.import_module(path[:-3].replace("/", ".").removesuffix(".__init__"))
print(json.dumps({"curated_tables": inv.curated_tables(), "carrier_values": inv.carrier_values(),
                  "pediatric_passes": out}))
"""


def facts() -> dict:
    """The three facts, computed in a fresh interpreter (the pediatric module is imported first, under the profiler)."""
    done = subprocess.run([sys.executable, "-c", _CHILD, str(ROOT), str(ROOT / PEDIATRIC), json.dumps(pass_names())],
                          cwd=ROOT, capture_output=True, text=True, env={**os.environ, "PYTHONHASHSEED": "0"})
    if done.returncode != 0:
        raise RuntimeError(f"computing the econ invariants failed:\n{done.stderr[-2000:]}")
    return {"_what_this_is": "What moving econ code must keep exactly (python -m tools.dev.econ_invariants): the curated "
                             "table names params discovers, the CARRIER_VALUES order, and the pediatric tables after "
                             "each revision pass.",
            "environment": environment(), **json.loads(done.stdout.strip().splitlines()[-1])}


def differences(old: dict, new: dict) -> list[str]:
    out = []
    a, b = old["curated_tables"], new["curated_tables"]
    if a["names"] != b["names"]:
        out.append(f"curated table names: gone {sorted(set(a['names']) - set(b['names']))}, "
                   f"new {sorted(set(b['names']) - set(a['names']))}" if set(a["names"]) != set(b["names"])
                   else "curated table names: same names, different order")
    if b["copies"]:
        out.append(f"curated tables bound to a different object elsewhere: {b['copies']}")
    a, b = old["carrier_values"], new["carrier_values"]
    if a["keys"] != b["keys"]:
        out.append("CARRIER_VALUES: the keys or their order changed")
    elif a["fingerprint"] != b["fingerprint"]:
        out.append("CARRIER_VALUES: same keys in the same order, different contents")
    a, b = old["pediatric_passes"], new["pediatric_passes"]
    if [n for n, _ in a] != [n for n, _ in b]:
        out.append(f"pediatric passes: {len(a)} recorded, {len(b)} now, or in another order")
    else:
        for i, ((name, x), (_, y)) in enumerate(zip(a, b, strict=True), 1):
            if x != y:
                out.append(f"pediatric passes: the tables differ after pass {i} ({name}) and possibly later")
                break
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--check", action="store_true")
    args = ap.parse_args(argv)
    now = facts()
    if args.write:
        RECORD.write_text(json.dumps(now, indent=1) + "\n")
        print(f"wrote {RECORD.relative_to(ROOT)}")
        return 0
    if args.check:
        problems = differences(json.loads(RECORD.read_text()), now)
        for p in problems:
            print("DIFFERS:", p)
        print("invariants hold" if not problems else f"{len(problems)} difference(s)")
        return 1 if problems else 0
    t = now["curated_tables"]
    print(f"curated tables ({len(t['names'])}): {', '.join(t['names'])}; copies elsewhere: {t['copies'] or 'none'}")
    print(f"CARRIER_VALUES: {len(now['carrier_values']['keys'])} values")
    print(f"pediatric passes: {len(now['pediatric_passes'])}: " + ", ".join(n for n, _ in now["pediatric_passes"]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
