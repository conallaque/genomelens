# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""usage: lynch_published_check.py TABLE2.tsv [ENGINE.csv]     PUBLIC DATA ONLY. Independent Python recomputation of the arithmetic in Kastrinos
2021 (PMID 33839100), Table 2, from the table's own printed totals; imports nothing from this engine.

For each gene it classifies every strategy (strongly dominated, extendedly dominated, on the efficiency frontier), orders the frontier,
computes each ICER along it, finds the optimal strategy (the highest QALYs with an ICER no greater than the threshold, the source's own
definition) and checks that it is also the strategy with the highest net monetary benefit against the frontier's reference strategy, and
computes the optimal strategy's net monetary benefit (NMB = threshold x incremental QALYs - incremental cost) against two comparators:
the next efficient strategy and the least intensive strategy listed. Each printed ICER is set beside the recomputed one, allowing for the
rounding of QALYs to three decimals; a printed ICER the totals cannot reproduce is reported as such.

This reproduces the ARITHMETIC OF THE PRINTED TOTALS. It does not rebuild the source's Markov model, whose parameters are not in the table.
With ENGINE.csv (written by tools/lynch_published_fixture.py) the engine's figures are compared with this recomputation; exit status 1 on any
disagreement. Without it the recomputation is printed alone."""
# Restructure Phase 6: `tools.lynch_published_check` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.lynch_published_check"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "lynch_published_check", _sys.modules[__name__])
import csv
import sys

from econ.parameters.currency import inflate_usd as _inflate
from econ.parameters.params import value as _param_value

WTP = _param_value("wtp_per_qaly")            # the registered threshold, in price-year dollars
PF = _inflate(1.0, 2019)                      # the printed costs are 2019 USD; this restates them to the price year


def money(s):
    return float(str(s).replace("$", "").replace(",", ""))


def read_table(path):
    with open(path, encoding="utf-8") as f:
        lines = [ln for ln in f.read().splitlines() if ln and not ln.startswith("#")]
    rows = list(csv.DictReader(lines, delimiter="\t"))
    genes = {}
    for r in rows:
        genes.setdefault(r["gene"], []).append({"name": r["strategy_as_printed"], "qaly": float(r["QALYs"]), "cost": money(r["Cost"]),
                                                "icer": r["ICER"]})
    return genes


def classify(rows):
    """Strong dominance by pairwise comparison; extended dominance by dropping the vertex where the incremental ratio falls."""
    n = len(rows)
    strong = [any((rows[j]["cost"] <= rows[i]["cost"] and rows[j]["qaly"] >= rows[i]["qaly"]
                   and (rows[j]["cost"] < rows[i]["cost"] or rows[j]["qaly"] > rows[i]["qaly"])) for j in range(n) if j != i) for i in range(n)]
    alive = sorted((i for i in range(n) if not strong[i]), key=lambda i: rows[i]["cost"])
    ext = set()
    changed = True
    while changed:
        changed = False
        for k in range(1, len(alive) - 1):
            a, b, c = rows[alive[k - 1]], rows[alive[k]], rows[alive[k + 1]]
            if (b["cost"] - a["cost"]) / (b["qaly"] - a["qaly"]) > (c["cost"] - b["cost"]) / (c["qaly"] - b["qaly"]):
                ext.add(alive[k])
                alive.pop(k)
                changed = True
                break
    status = ["dominated" if strong[i] else "extended-dominated" if i in ext else "frontier" for i in range(n)]
    return status, alive


def analyze(name, rows, wtp=WTP):
    status, front = classify(rows)
    wtp_src = wtp / PF            # the threshold in the source's 2019 dollars: ICERs and costs below are the printed ones
    ref, least = rows[front[0]], rows[0]
    steps = []
    for k in range(1, len(front)):
        a, b = rows[front[k - 1]], rows[front[k]]
        dq, dc = b["qaly"] - a["qaly"], b["cost"] - a["cost"]
        icer = dc / dq
        lo, hi = dc / (dq + 0.001), dc / (dq - 0.001)
        printed = None if b["icer"] in ("--", "Dominated") else money(b["icer"])
        steps.append({"strategy": b["name"], "icer": icer, "printed": printed, "reproduced": printed is not None and lo - 1 <= printed <= hi + 1})
    eligible = [front[0]] + [front[k] for k in range(1, len(front)) if steps[k - 1]["icer"] <= wtp_src]
    opt = max(eligible, key=lambda i: rows[i]["qaly"])
    nmb_vs_ref = [wtp_src * (r["qaly"] - ref["qaly"]) - (r["cost"] - ref["cost"]) for r in rows]
    best_nmb = max(range(len(rows)), key=lambda i: nmb_vs_ref[i])
    k = front.index(opt)
    nxt = None
    if k > 0:
        p = rows[front[k - 1]]
        dq, dc = rows[opt]["qaly"] - p["qaly"], rows[opt]["cost"] - p["cost"]
        nxt = (p["name"], dq, dc, PF * (wtp_src * dq - dc))
    dq, dc = rows[opt]["qaly"] - least["qaly"], rows[opt]["cost"] - least["cost"]
    return {"gene": name, "optimal": rows[opt]["name"], "optimal_is_best_nmb": best_nmb == opt, "status": status, "steps": steps,
            "next": nxt, "least": (least["name"], dq, dc, PF * (wtp_src * dq - dc)), "reference": ref["name"],
            "flags_match": all((rows[i]["icer"] == "Dominated") == (status[i] != "frontier") and (rows[i]["icer"] == "--") == (i == front[0])
                               for i in range(len(rows)))}


def main(argv):
    genes = read_table(argv[1])
    res = {g: analyze(g, r) for g, r in genes.items()}
    bad = 0
    for g, a in res.items():
        print(f"{g}: optimal {a['optimal']} (highest NMB: {a['optimal_is_best_nmb']}; classification matches the printed column: {a['flags_match']})")
        for s in a["steps"]:
            tag = "reproduced" if s["reproduced"] else "NOT REPRODUCED"
            print(f"    ICER {s['strategy']}: printed {s['printed']:,.2f}, recomputed {s['icer']:,.2f}  {tag}")
        if a["next"]:
            print(f"    NMB against the next efficient strategy ({a['next'][0]}): {a['next'][3]:,.2f}  (dQALY {a['next'][1]:+.3f}, dCost {a['next'][2]:+,.2f})")
        else:
            print("    NMB against the next efficient strategy: none (the optimal strategy is the frontier's reference)")
        print(f"    NMB against the least intensive strategy ({a['least'][0]}): {a['least'][3]:,.2f}  (dQALY {a['least'][1]:+.3f}, dCost {a['least'][2]:+,.2f})")
        bad += (not a["flags_match"]) + (not a["optimal_is_best_nmb"])
    unrep = sum(1 for a in res.values() for s in a["steps"] if not s["reproduced"])
    print(f"printed ICERs not reproduced from the printed totals: {unrep}")
    if len(argv) > 2:
        eng = list(csv.DictReader(open(argv[2], encoding="utf-8")))
        for e in eng:
            a = res[e["gene"]]
            checks = [("optimal", e["optimal"] == a["optimal"]),
                      ("least NMB", abs(float(e["nmb_least"]) - a["least"][3]) < 0.01),
                      ("next NMB", (e["nmb_next"] == "" and a["next"] is None) or (a["next"] is not None and e["nmb_next"] != ""
                                                                                  and abs(float(e["nmb_next"]) - a["next"][3]) < 0.01)),
                      ("classes", e["classes"] == "".join({"frontier": "F", "dominated": "D", "extended-dominated": "E"}[x] for x in a["status"])),
                      ("unreproduced ICERs", int(e["icers_not_reproduced"]) == sum(1 for s in a["steps"] if not s["reproduced"]))]
            for what, ok in checks:
                if not ok:
                    bad += 1
                    print(f"DISAGREE {e['gene']}: {what}")
        print("engine figures agree with the recomputation" if not bad else f"{bad} disagreement(s)")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
