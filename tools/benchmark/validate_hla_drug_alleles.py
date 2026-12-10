# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""T1K's carrier detection for the four HLA drug-row alleles at the program's confidence floor, on PUBLIC 1000 Genomes genomes (RC9, 2026-12-05).

    python3 -m tools.benchmark.validate_hla_drug_alleles --run --ref FASTA --index SEQUENCE.index --truth HLA_TYPES.txt --out DIR [--carriers 4] [--controls 4]
    python3 -m tools.benchmark.validate_hla_drug_alleles --score --out DIR [--report validation/hla_drug_alleles_2026-12-05.json]

WHY. `pgx/hla_drug_rows.py` says "not carried" for B*57:01, B*58:01, B*15:02 and A*31:01 when T1K typed the gene at quality above 0 at both alleles and neither allele is the one. That is a negative statement on a safety row, so it
rests on this measurement: of the samples that carry the allele, how many T1K found (and how many it left "not determined"), and whether any carrier was called "not carried" above the floor (a missed carrier: the failure that matters).

TRUTH AND ITS LIMIT. The 1000 Genomes HLA types (Abi-Rached et al. 2018, `20181129_HLA_types_full_1000_Genomes_Project_panel.txt`) are COMPUTED (PolyPheMe on exome data), not laboratory-typed, so a disagreement is "disagrees with the computed type".
PUBLIC DATA ONLY. Each sample's NYGC 30x CRAM is read remotely, the MHC only, from the 1000 Genomes AWS mirror, and nothing else is fetched. The samples are chosen from the truth file: carriers of each allele (the first N by sample id)
and controls that carry none of the four, so the choice is fixed and repeatable.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from pgx import hla_drug_rows as H
from tools.benchmark.validate_hard_genes import S3, hla_truth

ALLELES = {"HLA-B*57:01": ("B", "B*57:01"), "HLA-B*58:01": ("B", "B*58:01"), "HLA-B*15:02": ("B", "B*15:02"), "HLA-A*31:01": ("A", "A*31:01")}


EAST_ASIAN_POPS = ("CHB", "CHS", "KHV", "CDX", "JPT")


def choose_expanded(truth: dict, ped: dict[str, str], available: set[str], carriers: int = 20, non_carriers: int = 20, keep: tuple[str, ...] = ()) -> list[str]:
    """The expanded, fixed-in-advance sample list: for each allele the first `carriers` carriers by sample id (those of B*15:02 and B*58:01 only from the East and Southeast Asian 1000 Genomes populations CHB, CHS, KHV, CDX, JPT; samples in `keep`, already typed, count first),
    then `non_carriers` people who carry none of the four, half of them from those East Asian populations. Chosen from the truth file and the index alone, before any reads are typed."""
    chosen: list[str] = list(keep)
    pool = [x for x in sorted(truth) if x in available]
    for _a, (g, name) in ALLELES.items():
        east_only = name in ("B*15:02", "B*58:01")
        have = [x for x in pool if name in truth[x][g] and (not east_only or ped.get(x) in EAST_ASIAN_POPS)]
        already = [x for x in chosen if name in truth.get(x, {}).get(g, [])]
        for x in have:
            if len(already) >= carriers:
                break
            if x not in already:
                already.append(x)
                if x not in chosen:
                    chosen.append(x)
    none = [x for x in pool if not any(name in truth[x][g] for g, name in ALLELES.values())]
    east = [x for x in none if ped.get(x) in EAST_ASIAN_POPS]
    other = [x for x in none if ped.get(x) not in EAST_ASIAN_POPS]
    have_none = [x for x in chosen if x in none]
    for group, want in ((east, non_carriers // 2), (other, non_carriers - non_carriers // 2)):
        got = [x for x in have_none if x in group]
        for x in group:
            if len(got) >= want:
                break
            if x not in got:
                got.append(x)
                if x not in chosen:
                    chosen.append(x)
    return chosen


def choose(truth: dict, carriers: int, controls: int) -> list[str]:
    """The first `carriers` carriers of each allele, then the first `controls` samples carrying none of them, by sample id."""
    picked: list[str] = []
    for _a, (g, name) in ALLELES.items():
        have = [s for s in sorted(truth) if name in truth[s][g] and s not in picked]
        picked += have[:carriers]
    none = [s for s in sorted(truth) if s not in picked and not any(name in truth[s][g] for g, name in ALLELES.values())]
    return picked + none[:controls]


def run(a) -> None:
    from core.hla_t1k import hla_input_from_typing, type_hla
    out = Path(a.out)
    (out / "work").mkdir(parents=True, exist_ok=True)
    paths = {}
    for line in Path(a.index).read_text().splitlines():
        if not line.startswith("#"):
            u = line.split("\t")[0]
            paths[u.rsplit("/", 1)[-1].split(".")[0]] = "/".join(u.split("/")[-2:])
    truth = hla_truth(Path(a.truth))
    samples = a.samples.split(",") if getattr(a, "samples", None) else [s for s in choose({k: v for k, v in truth.items() if k in paths}, a.carriers, a.controls)]
    done = {json.loads(x)["sample"] for x in (out / "typing.jsonl").read_text().splitlines()} if (out / "typing.jsonl").exists() else set()
    for s in samples:
        if s in done:
            continue
        ht = type_hla(f"{S3}/{paths[s]}", out / "work", reference=a.ref, slice_workers=a.workers)
        typing = hla_input_from_typing(ht)
        genes = {g: [None if x is None else {"allele": x.allele, "quality": x.quality} for x in pr] for g, pr in ht.genes.items()}
        row = {"sample": s, "status": ht.status, "reason": ht.reason, "truth": {g: truth[s][g] for g in ("A", "B")}, "genes": genes, "typing": typing}
        with open(out / "typing.jsonl", "a") as f:
            f.write(json.dumps(row) + "\n")
        print(json.dumps({"sample": s, "status": ht.status}), flush=True)
        missed = [al for al, (g, name) in ALLELES.items() if name in truth[s][g] and typing and H._row(al, typing, None)["state"] == "not_carried"]
        if missed:                                    # a carrier called "not carried": the row would have to say "not detected", so the run stops here and says so
            (out / "MISSED_CARRIER").write_text(json.dumps({"sample": s, "alleles": missed}) + "\n")
            print(json.dumps({"MISSED_CARRIER": s, "alleles": missed}), flush=True)
            raise SystemExit(3)


def lower_bound95(k: int, n: int) -> float | None:
    """The one-sided exact (Clopper-Pearson) lower 95% bound on a proportion k of n: the smallest p for which seeing k or more is at least 5% likely. None for n of 0."""
    from math import comb
    if n == 0:
        return None
    if k == 0:
        return 0.0
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        tail = sum(comb(n, i) * mid**i * (1 - mid) ** (n - i) for i in range(k, n + 1))
        lo, hi = (lo, mid) if tail >= 0.05 else (mid, hi)
    return round(hi, 4)


def score(a) -> dict:
    out = Path(a.out)
    rows = [json.loads(x) for x in (out / "typing.jsonl").read_text().splitlines()]
    res: dict = {"samples": len(rows), "typed": sum(r["status"] == "called" for r in rows), "alleles": {}}
    for allele, (g, name) in ALLELES.items():
        carriers_present = found = missed = undetermined = noncarriers = false_carried = noncarriers_cleared = noncarriers_undet = 0
        for r in rows:
            is_carrier = name in r["truth"][g]
            row = H._row(allele, r["typing"], None) if r["typing"] else {"state": "not_determined"}
            if is_carrier:
                carriers_present += 1
                found += row["state"] == "carried"
                missed += row["state"] == "not_carried"                  # a carrier called "not carried" above the floor: the failure that must be zero
                undetermined += row["state"] == "not_determined"
            else:
                noncarriers += 1
                false_carried += row["state"] == "carried"
                noncarriers_cleared += row["state"] == "not_carried"
                noncarriers_undet += row["state"] == "not_determined"
        sens = {"sensitivity": round(found / carriers_present, 4) if carriers_present else None, "sensitivity_lower95": lower_bound95(found, carriers_present),
                "specificity": round(noncarriers_cleared / noncarriers, 4) if noncarriers else None, "specificity_lower95": lower_bound95(noncarriers_cleared, noncarriers),
                "carriers_never_called_not_carried": carriers_present - missed == carriers_present}
        res["alleles"][allele] = {**sens, "carriers_present": carriers_present, "carriers_found": found, "carriers_not_determined": undetermined, "carriers_missed_as_not_carried": missed,
                                  "non_carriers": noncarriers, "non_carriers_called_not_carried": noncarriers_cleared, "non_carriers_not_determined": noncarriers_undet, "non_carriers_called_carried": false_carried}
    if a.report:
        Path(a.report).write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))
    return res


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--run", action="store_true")
    ap.add_argument("--score", action="store_true")
    ap.add_argument("--ref")
    ap.add_argument("--index")
    ap.add_argument("--truth")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", help="an explicit sample list (comma separated), chosen in advance, in place of the default choice")
    ap.add_argument("--carriers", type=int, default=4)
    ap.add_argument("--controls", type=int, default=4)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--report")
    a = ap.parse_args(argv)
    if a.run:
        run(a)
    if a.score:
        score(a)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
