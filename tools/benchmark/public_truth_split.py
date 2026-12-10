# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The development / held-out split of the GeT-RM samples, frozen by a hash (lane E, T1, 2026-12-04; owner request).

    python3 -m tools.benchmark.public_truth_split --seal           write validation/public_truth/heldout_manifest.json and its .sha256 (refuses to overwrite)
    python3 -m tools.benchmark.public_truth_split --verify         recompute the manifest from the truth table and the rule; fail if it differs from the committed hash

WHAT THE SETS ARE. The DEVELOPMENT set is every GeT-RM sample the fair PharmCAT/GenomeLens comparison ran on that the rule does not hold out. The HELD-OUT set is every sample
whose `sha256("getrm-heldout-v1:" + sample)` is divisible by 3 (about a third), chosen by that rule alone so nobody chooses samples. It is for scoring twice only: once on main before the
PGx calling fixes (baseline) and once after all of them land (final), with the same scorer for both tools. Per-sample results of the held-out set are not shared with the fixing lane
during development; only per-gene totals are committed.

WHAT THE HASH COVERS. The canonical JSON of {rule, samples: [{sample, superpopulation, population, truth by gene, truth source}]}. A change to the list, the rule or any truth entry
changes the hash, and `--verify` (run by a test) fails.

LIMITS, STATED. The 148 samples were run and their per-sample results seen by the fixing lane before this split existed, so the held-out set is less exposed, not unseen: it measures
generalization across samples of the same cohort and the same GeT-RM assays, not across populations or datasets. GeT-RM has no other sample with public sequence and truth for these
genes (the other 33 GeT-RM samples in 1000 Genomes 30x have a CYP2D6 consensus only; NA07357 has truth for the ten genes but no DRAGEN gVCF), so a fully unseen set does not exist yet.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TRUTH = ROOT / "validation" / "public_truth" / "getrm_pgx.tsv"
MANIFEST = ROOT / "validation" / "public_truth" / "heldout_manifest.json"
SHA_FILE = MANIFEST.with_suffix(".sha256")
PED = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "validation-public" / "g1k_3202_ped.txt"
RULE = "held out iff int(sha256('getrm-heldout-v1:' + sample), 16) % 3 == 0, among the samples the fair comparison ran on"
GENES = ("CYP2C19", "CYP2C9", "CYP3A5", "TPMT", "NUDT15", "SLCO1B1", "UGT1A1", "CYP2B6", "DPYD", "VKORC1")


def is_heldout(sample: str) -> bool:
    return int(hashlib.sha256(f"getrm-heldout-v1:{sample}".encode()).hexdigest(), 16) % 3 == 0


def truth_by_sample() -> dict[str, dict[str, str]]:
    out: dict[str, dict[str, str]] = {}
    with TRUTH.open(encoding="utf-8") as h:
        for r in csv.DictReader((ln for ln in h if not ln.startswith("#")), delimiter="\t"):
            if r["gene"] in GENES:
                out.setdefault(r["sample"], {})[r["gene"]] = r["getrm_consensus"]
    return out


def truth_source() -> dict:
    first = TRUTH.read_text(encoding="utf-8").splitlines()[0].lstrip("# ")
    return json.loads(first)


def population_of() -> dict[str, tuple[str, str]]:
    rows = [ln.split() for ln in PED.read_text().splitlines()[1:]] if PED.exists() else []
    return {r[1]: (r[5], r[6]) for r in rows}


def build(dev_candidates: list[str]) -> dict:
    t = truth_by_sample()
    pops = population_of()
    held = sorted(s for s in dev_candidates if is_heldout(s))
    src = truth_source()
    return {"rule": RULE, "truth_file": "validation/public_truth/getrm_pgx.tsv", "truth_source": {k: src.get(k) for k in ("source", "url", "sha256", "retrieved")},
            "samples": [{"sample": s, "population": pops.get(s, ("?", "?"))[0], "superpopulation": pops.get(s, ("?", "?"))[1], "truth": t[s]} for s in held]}


def digest(doc: dict) -> str:
    return hashlib.sha256(json.dumps(doc, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def load_manifest() -> dict:
    return json.loads(MANIFEST.read_text(encoding="utf-8"))


def heldout_samples() -> set[str]:
    return {r["sample"] for r in load_manifest()["samples"]}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--seal", action="store_true"), ap.add_argument("--verify", action="store_true")
    ap.add_argument("--candidates", type=Path, help="a file of the sample IDs the comparison ran on, whitespace separated (for --seal)")
    a = ap.parse_args(argv)
    if a.seal:
        if MANIFEST.exists():
            print("refused: the held-out manifest is already sealed; it is never rewritten", file=sys.stderr)
            return 2
        doc = build(a.candidates.read_text().split())
        MANIFEST.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
        SHA_FILE.write_text(digest(doc) + "\n")
        print(len(doc["samples"]), "held-out samples; sha256", digest(doc))
        return 0
    doc = load_manifest()
    ok = digest(doc) == SHA_FILE.read_text().strip()
    same_truth = all(truth_by_sample()[r["sample"]] == r["truth"] for r in doc["samples"])
    held_by_rule = all(is_heldout(r["sample"]) for r in doc["samples"])
    print("hash ok" if ok else "HASH DIFFERS", "| truth unchanged" if same_truth else "| TRUTH CHANGED", "| rule holds" if held_by_rule else "| RULE BROKEN")
    return 0 if ok and same_truth and held_by_rule else 1


if __name__ == "__main__":
    sys.exit(main())
