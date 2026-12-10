# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Classify every benefit id this repository can produce.

Written because the identity-drift audit reported "784 distinct benefit ids,
762 declaring no mechanism" and the natural next move -- declare a mechanism
for all 784 -- is the wrong one. Most of those ids are not economic benefits
at all, and giving them an economic mechanism would manufacture exactly the
false precision the identity contract exists to prevent.

So this classifies rather than converts. Two axes, kept separate:

  REACH       live_production | test_only | unreachable
  ECON ROLE   economic | non_economic | display_only | unknown

A row needs a mechanism if and only if it is BOTH live_production AND
economic. Everything else needs an accurate label.

Run: PYTHONDONTWRITEBYTECODE=1 python3 tools/classify_benefit_ids.py
"""
from __future__ import annotations
# Restructure Phase 6: `tools.classify_benefit_ids` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.classify_benefit_ids"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "classify_benefit_ids", _sys.modules[__name__])

import collections
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]

# States that cannot denote a realized economic benefit, by definition.
# `not_observed` is the absence of a finding; `identity_blocked` is a refusal
# to call one; `uncertain` is an unresolved call. None of the three can carry
# a treatment effect, so none can carry a dollar.
NON_ECONOMIC_STATES = {"not_observed", "identity_blocked", "uncertain"}


def combinatorial_family() -> dict[str, dict]:
    """`benefit:{context_id}:{clinical_state}` from risk/carrier_clinical.py.

    Enumerated, not sampled: the producer is an f-string over two closed
    vocabularies, so the id set is exactly their product.
    """
    from core.clinical_state import ClinicalState
    from risk.carrier_clinical import CLINICAL_CONTEXTS

    out: dict[str, dict] = {}
    for ctx in sorted(CLINICAL_CONTEXTS):
        for st in ClinicalState:
            out[f"benefit:{ctx}:{st.value}"] = {
                "family": "carrier_clinical_ctx_x_state",
                "producer": "risk/carrier_clinical.py::economic_benefit_id",
                "reach": "live_production",
                "econ_role": ("non_economic" if st.value in NON_ECONOMIC_STATES
                              else "display_only"),
                "context": ctx,
                "state": st.value,
            }
    return out


def literal_ids() -> dict[str, dict]:
    """Hard-coded `benefit:*` / `decision:*` literals, by grep over source.

    Uses git-tracked files only, so worktrees and caches cannot inflate it.
    """
    files = subprocess.run(["git", "ls-files", "*.py"], cwd=ROOT,
                           capture_output=True, text=True).stdout.split()
    pat = re.compile(r'"((?:benefit|decision):[A-Za-z0-9_:.*\-]+)"')
    sites: dict[str, set[str]] = collections.defaultdict(set)
    for rel in files:
        try:
            text = (ROOT / rel).read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        for m in pat.finditer(text):
            sites[m.group(1)].add(rel)

    out: dict[str, dict] = {}
    for bid, where in sites.items():
        # `tools/` is offline analysis, not the report the user receives.
        # Calling it live_production would inflate the live surface, which
        # is the number this whole classification exists to keep honest.
        if all(w.startswith("tests/") for w in where):
            reach = "test_only"
        elif all(w.startswith(("tests/", "tools/")) for w in where):
            reach = "analysis_tool_only"
        else:
            reach = "live_production"
        out[bid] = {
            "family": "literal",
            "producer": ", ".join(sorted(where)),
            "reach": reach,
            "econ_role": "unknown",
            "context": "", "state": "",
        }
    return out


def econ_surfaces() -> dict[str, str]:
    """Benefit ids that an ECONOMIC surface actually declares, with mechanism.

    Read from the producing tables, not inferred from the `benefit:` prefix.
    Raises if it finds nothing: an empty result here would make every count
    below vacuously clean, which is the exact failure this repository has
    already hit once (an Enum audit that passed because `dir()` on an Enum
    returns only member names). A classifier that cannot fail is not a
    classifier.
    """
    out: dict[str, str] = {}

    def note(bid, mech) -> None:
        if bid:
            out[str(bid)] = getattr(mech, "value", str(mech) if mech else "")

    from econ.pathways.pgx.pgx_pathways import (DRUG_GENE_PATHWAYS,
                                   SECONDARY_BENEFIT_IDS)
    for pw in DRUG_GENE_PATHWAYS:
        note(pw.economic_benefit_id, getattr(pw, "mechanism", None)
             or "pharmacogenomic")
    for bid in SECONDARY_BENEFIT_IDS.values():
        note(bid, "pharmacogenomic")

    from econ.pathways.iron import hfe_iron_pathways as hfe
    note(getattr(hfe, "BENEFIT_ID", ""), "individual_health")

    from econ.totals.health_economics import PGX_ECONOMICS
    from econ.totals.health_economics import _canonical_pgx_benefit_id as canon
    for gene in PGX_ECONOMICS:
        note(canon(gene, ""), "pharmacogenomic")

    from econ.pathways.reproductive.cascade_value import APOB_FH_CASCADE as _fh
    note(_fh.economic_benefit_id, getattr(_fh, "mechanism", None))

    from econ.research.lipid_pathways import LIPID_BENEFIT_ID
    note(LIPID_BENEFIT_ID, "individual_health")

    from econ.research import reproductive_state as _rs
    for obj in vars(_rs).values():
        bid = getattr(obj, "benefit_id", "") or getattr(
            obj, "economic_benefit_id", "")
        if isinstance(bid, str) and bid.startswith("benefit:"):
            note(bid, getattr(obj, "mechanism", None) or "reproductive")

    for mod_name in ("econ.gateway", "econ.value_mechanism"):
        mod = __import__(mod_name, fromlist=["*"])
        for obj in vars(mod).values():
            for attr in ("ECONOMIC_BENEFIT_IDS", "BENEFIT_IDS"):
                table = getattr(obj, attr, None)
                if isinstance(table, (set, frozenset, tuple, list)):
                    for bid in table:
                        note(bid, "")

    if not out:
        raise AssertionError(
            "found zero economic benefit ids -- the introspection is broken, "
            "not the repository")
    return out


def main() -> None:
    ids = combinatorial_family()
    for bid, meta in literal_ids().items():
        ids.setdefault(bid, meta)

    econ = econ_surfaces()
    print(f"economic surfaces declare {len(econ)} benefit ids\n")
    from econ.qualification.benefit_identity import ALIAS_OF, DECISION_ALIASES
    aliases = set(ALIAS_OF) | set(DECISION_ALIASES)
    for bid, meta in ids.items():
        if bid in econ:
            meta["econ_role"] = "economic"
        elif bid in aliases:
            # An alias is not a second benefit. Counting it as one is the
            # double-booking this tranche added a guard for.
            meta["econ_role"] = "alias_of_economic"
        meta["declared_mechanism"] = econ.get(bid, "")
    # ids an economic surface produces that the id census never saw
    for bid, mech in econ.items():
        if bid not in ids:
            ids[bid] = {"family": "econ_surface_only",
                        "producer": "economic surface",
                        "reach": "live_production", "econ_role": "economic",
                        "context": "", "state": "",
                        "declared_mechanism": mech}

    print(f"distinct ids: {len(ids)}\n")
    for axis in ("family", "reach", "econ_role"):
        print(f"— by {axis} —")
        for k, n in collections.Counter(
                m[axis] for m in ids.values()).most_common():
            print(f"  {str(k):34s} {n:5d}")
        print()

    needs = {b: m for b, m in ids.items()
             if m["reach"] == "live_production" and m["econ_role"] == "economic"}
    print(f"REQUIRE a declared mechanism (live AND economic): {len(needs)}")
    missing = sorted(b for b, m in needs.items() if not m["declared_mechanism"])
    print(f"  of which undeclared: {len(missing)}")
    for b in missing:
        print(f"    UNDECLARED {b}")
    print()
    declared_but_not_needed = sorted(
        b for b, m in ids.items()
        if m["declared_mechanism"] and b not in needs)
    print(f"declared but not live+economic: {len(declared_but_not_needed)}")
    for b in declared_but_not_needed:
        print(f"    {b}  ({ids[b]['declared_mechanism']})")
    print()
    print("— the economic ids, in full —")
    for b in sorted(x for x, m in ids.items() if m["econ_role"] == "economic"):
        print(f"    {b:52s} {ids[b]['declared_mechanism']}")
    print()
    print("— literals still unclassified (econ_role=unknown) —")
    for b in sorted(x for x, m in ids.items() if m["econ_role"] == "unknown"):
        print(f"    {b:46s} {ids[b]['reach']:16s} {ids[b]['producer'][:56]}")
    print()
    print("non-economic by state (cannot carry a dollar):")
    for st in sorted(NON_ECONOMIC_STATES):
        n = sum(1 for m in ids.values() if m["state"] == st)
        print(f"  {st:24s} {n:5d}")


if __name__ == "__main__":
    main()
