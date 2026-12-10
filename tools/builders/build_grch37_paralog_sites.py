#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Lift the paralog-pair readers' site tables and windows to GRCh37 (RC9, 2026-12-06, ledger E-946).

    python3 -m tools.builders.build_grch37_paralog_sites --fasta37 hs37d5.fa --fasta38 GRCh38.fa [--cache FILE] [--write]

`core/paralog_pooled.py` (GBA1/GBAP1, HBA2/HBA1, PMS2/PMS2CL) counts reads at the sites where a gene and its near-identical paralog differ, and measures depth in windows of unique sequence, all at GRCh38 positions. This lifts every site
(both its gene position and its paralog position) and every window to GRCh37 through Ensembl's open assembly mapping, the way `build_grch37_positions.py` lifts everything else: a site is kept only when BOTH positions map in one
piece with 20 bases of flank each side identical on the two assemblies; a window is kept only when its two ends map in one piece (15 bases of flank identical) and its length agrees within 2 percent (depth is counted in a window, so a
few differing bases do not matter). A pair with any window that fails is NOT written (it reads nothing on GRCh37); a site that fails is dropped and counted, so the reader's `sites_total` says how many of the table were lifted.
The site ids keep their GRCh38 names (they are labels). Writes data/paralog_sites/pairs_grch37.json and one `<name>_grch37.tsv` per pair.
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from tools.builders.build_grch37_positions import Lifter

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "paralog_sites"
SITE_FLANK, WINDOW_FLANK, LENGTH_TOLERANCE = 20, 15, 0.02


def _lift_point(L: Lifter, chrom: str, pos: int, flank: int, label: str) -> int | None:
    hit = L.interval(chrom, pos - flank, pos + flank, label)
    return None if hit is None else hit[0] + flank


def _lift_window(L: Lifter, chrom: str, win: list[int], label: str) -> list[int] | None:
    a = _lift_point(L, chrom, win[0], WINDOW_FLANK, f"{label} start")
    b = _lift_point(L, chrom, win[1], WINDOW_FLANK, f"{label} end")
    if a is None or b is None or b <= a or abs((b - a) - (win[1] - win[0])) > LENGTH_TOLERANCE * (win[1] - win[0]):
        L.unmapped.append({"locus": label, "grch38": f"{chrom}:{win[0]}-{win[1]}", "why": "an end did not map or the length changed"})
        return None
    return [a, b]


def lift_pair(L: Lifter, key: str, spec: dict) -> tuple[dict | None, list[dict], dict]:
    chrom = spec["chrom"].removeprefix("chr")
    out = {k: v for k, v in spec.items() if k not in ("gene_window", "paralog_window", "gene_unique", "paralog_unique", "gene_block", "paralog_block", "controls", "sites_file", "reference_build")}
    out.update(reference_build="GRCh37", sites_file=f"{Path(spec['sites_file']).stem}_grch37.tsv")
    for name in ("gene_window", "paralog_window", "gene_unique", "paralog_unique", "gene_block", "paralog_block"):
        if spec.get(name) is None:
            out[name] = None
            continue
        w = _lift_window(L, chrom, spec[name], f"{key} {name}")
        if w is None:
            return None, [], {"reason": f"{name} did not lift"}
        out[name] = w
    out["controls"] = []
    for i, c in enumerate(spec["controls"]):
        w = _lift_window(L, chrom, c, f"{key} control {i}")
        if w is None:
            return None, [], {"reason": f"control {i} did not lift"}
        out["controls"].append(w)
    rows, dropped = [], 0
    path = DATA / spec["sites_file"]
    header, comments = None, []
    with open(path, encoding="utf-8", newline="") as fh:
        lines = fh.read().splitlines()
    comments = [ln for ln in lines if ln.startswith("#")]
    for r in csv.DictReader((ln for ln in lines if not ln.startswith("#")), delimiter="\t"):
        g = _lift_point(L, chrom, int(r["gene_pos"]), SITE_FLANK, f"{r['site_id']} gene")
        p = _lift_point(L, chrom, int(r["paralog_pos"]), SITE_FLANK, f"{r['site_id']} paralog")
        if g is None or p is None:
            dropped += 1
            continue
        r["gene_pos"], r["paralog_pos"] = str(g), str(p)
        rows.append(r)
        header = list(r)
    rows.sort(key=lambda r: int(r["gene_pos"]))
    return out, [{"comments": comments, "header": header, "rows": rows}], {"sites_kept": len(rows), "sites_dropped": dropped}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta37", required=True)
    ap.add_argument("--fasta38", required=True)
    ap.add_argument("--cache")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    L = Lifter(Path(a.fasta37), Path(a.fasta38), Path(a.cache) if a.cache else None)
    pairs = json.loads((DATA / "pairs.json").read_text())
    out_pairs: dict = {}
    for key, spec in pairs.items():
        n0 = len(L.unmapped)
        lifted, tables, stats = lift_pair(L, key, spec)
        print(key, stats, "unmapped now:", len(L.unmapped) - n0)
        if lifted is None:
            continue
        out_pairs[key] = lifted
        if a.write:
            t = tables[0]
            with open(DATA / lifted["sites_file"], "w", encoding="utf-8", newline="") as fh:
                for c in t["comments"]:
                    fh.write(c + "\n")
                fh.write(f"# GRCh37 (hs37d5) positions, lifted by tools/builders/build_grch37_paralog_sites.py (ledger E-946): {stats['sites_kept']} of {stats['sites_kept'] + stats['sites_dropped']} sites lifted; the comments above describe the GRCh38 table they come from.\n")
                w = csv.DictWriter(fh, fieldnames=t["header"], delimiter="\t", lineterminator="\n")
                w.writeheader()
                w.writerows(t["rows"])
    L.save()
    if a.write:
        (DATA / "pairs_grch37.json").write_text(json.dumps(out_pairs, indent=2, sort_keys=True) + "\n")
    print("pairs lifted:", sorted(out_pairs), "| unmapped:", len(L.unmapped))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
