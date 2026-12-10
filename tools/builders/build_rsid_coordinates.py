# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the canonical GRCh38 rsID coordinate registry from dbSNP.

WHY THIS EXISTS. A reference block is addressed BY POSITION. Measured on the
current tree: 497 rsIDs are requested by production modules and 138 have a
GRCh38 coordinate anywhere in this repository, so 359 could never be resolved
homozygous-reference no matter how good the resolver was. All 50 Y-DNA
backbone markers are in that group, and `ancestry/y_haplogroup.py` stores
GRCh37 positions with no liftover — confirmed empirically, since dbSNP
reports rs2032595 at Y:14813991 on GRCh37, exactly the number the module
holds, and Y:12702062 on GRCh38.

PROVENANCE IS NOT OPTIONAL. Every row records where its coordinate came from,
which build, and whether it was a direct GRCh38 placement or a liftover.
Nothing is derived from a gene location or a nearby variant: an rsID without
a trustworthy placement gets `coordinate = null, status = unresolved`, which
is a useful answer and a fabricated coordinate is a catastrophic one.

PUBLIC METADATA ONLY. The queries contain rsIDs and nothing else. No
genotype, no sample identifier, no VCF content leaves the machine. This runs
during development to build a public reference asset; a personal run reads
the committed TSV and performs no network access at all.

    python3 -m tools.build_rsid_coordinates --out data/rsid_grch38_coordinates.tsv
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_rsid_coordinates` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_rsid_coordinates"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_rsid_coordinates", _sys.modules[__name__])

import argparse
import json
import pathlib
import re
import sys
import time
import urllib.error
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[2]
ESUMMARY = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi"
            "?db=snp&retmode=json&id=")

#: NCBI asks for <=3 requests/second without an API key.
BATCH = 150
DELAY = 0.4

COLUMNS = ("rsid", "canonical_rsid", "chrom", "pos_grch38", "ref", "alt",
           "source", "source_version", "source_accession", "source_build",
           "transform", "original_chrom", "original_pos", "original_build",
           "validation_status", "notes")


def production_rsids() -> dict[str, set[str]]:
    """Every rsID a production module references. Tests are excluded: a
    fixture's rsID is not production demand."""
    out: dict[str, set[str]] = {}
    for sub in ("ancestry", "wellness", "risk", "pgx", "interpret", "core",
                "econ", "report"):
        d = ROOT / sub
        if not d.exists():
            continue
        for p in d.rglob("*.py"):
            text = p.read_text(errors="replace")
            for rs in set(re.findall(r"\b(rs\d{3,})\b", text)):
                out.setdefault(rs, set()).add(
                    p.relative_to(ROOT).as_posix())
    # Data-driven registries name their rsIDs in JSON, not in code: the allergy evidence registry (2026-10-14).
    allergy = ROOT / "data" / "allergy" / "registry.json"
    if allergy.exists():
        try:
            for e in json.loads(allergy.read_text(encoding="utf-8")).get("entries", []):
                for v in e.get("variants") or []:
                    rs = str(v.get("rsid") or "")
                    if re.fullmatch(r"rs\d{3,}", rs):
                        out.setdefault(rs, set()).add("data/allergy/registry.json")
        except (OSError, json.JSONDecodeError):
            pass
    # The curated database names its rsIDs in JSON too (2026-11-10). Without them, 314 of its 610 rows had no
    # GRCh38 placement, so a whole-genome VCF that carries no rsIDs could never name them: they were skipped
    # without a row or a counter.
    curated = ROOT / "data" / "snp_database.json"
    if curated.exists():
        try:
            for rs in json.loads(curated.read_text(encoding="utf-8")):
                if re.fullmatch(r"rs\d{3,}", str(rs)):
                    out.setdefault(rs, set()).add("data/snp_database.json")
        except (OSError, json.JSONDecodeError):
            pass
    return out


def _fetch(uids: list[str]) -> dict:
    url = ESUMMARY + ",".join(uids)
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as fh:
                return json.load(fh).get("result", {})
        except (urllib.error.URLError, TimeoutError, json.JSONDecodeError):
            if attempt == 3:
                raise
            time.sleep(1.5 * (attempt + 1))
    return {}


def _parse_spdi(spdi: str) -> tuple[str, str, str]:
    """(accession, ref, alt-set). SPDI is `acc:0based_pos:ref:alt`, and a
    multiallelic site lists several comma-separated SPDIs."""
    accs, refs, alts = [], [], []
    for part in str(spdi or "").split(","):
        bits = part.split(":")
        if len(bits) == 4:
            accs.append(bits[0])
            refs.append(bits[2])
            alts.append(bits[3])
    acc = accs[0] if accs else ""
    ref = refs[0] if refs else ""
    return acc, ref, ",".join(a for a in alts if a)


REFSNP = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/"


def _par_x_placement(canonical: str):
    """dbSNP's own chrX placement of a pseudoautosomal variant, or None.

    Returns (chrom, pos_1based, accession, ref, alts, grch37_chrom,
    grch37_pos) read from the RefSNP record's NC_000023 placements.
    """
    try:
        with urllib.request.urlopen(REFSNP + canonical[2:], timeout=60) as fh:
            rec = json.load(fh)
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError):
        return None
    x38 = x37 = None
    for p in rec.get("primary_snapshot_data", {}).get(
            "placements_with_allele", []):
        seq = p.get("seq_id", "")
        if seq.startswith("NC_000023.11"):
            x38 = p
        elif seq.startswith("NC_000023.10"):
            x37 = p
    if x38 is None:
        return None
    spdis = [a["allele"]["spdi"] for a in x38.get("alleles", [])]
    ref = spdis[0]["deleted_sequence"] if spdis else ""
    alts = [s["inserted_sequence"] for s in spdis
            if s["inserted_sequence"] != s["deleted_sequence"]]
    pos = str(spdis[0]["position"] + 1) if spdis else ""
    ppos = ""
    if x37 is not None and x37.get("alleles"):
        ppos = str(x37["alleles"][0]["allele"]["spdi"]["position"] + 1)
    return ("X", pos, x38["seq_id"], ref, ",".join(alts),
            "X" if ppos else "", ppos)


def resolve(rsids: list[str], *, log=print) -> list[dict]:
    sys.path.insert(0, str(ROOT))
    from core.locus_resolution import in_par

    rows: list[dict] = []
    uid_of = {rs: rs[2:] for rs in rsids}
    batches = [rsids[i:i + BATCH] for i in range(0, len(rsids), BATCH)]
    for n, batch in enumerate(batches, 1):
        log(f"  batch {n}/{len(batches)} ({len(batch)} rsIDs)")
        res = _fetch([uid_of[r] for r in batch])
        for rs in batch:
            uid = uid_of[rs]
            rec = res.get(uid)
            if not isinstance(rec, dict) or rec.get("error"):
                rows.append(_unresolved(rs, "dbsnp returned no record"))
                continue
            # a merged rsID answers under its canonical uid
            canonical = f"rs{rec.get('snp_id', uid)}"
            chrpos = str(rec.get("chrpos") or "")
            prev = str(rec.get("chrpos_prev_assm") or "")
            if ":" not in chrpos:
                rows.append(_unresolved(
                    rs, "no GRCh38 placement in dbSNP", canonical=canonical,
                    prev=prev))
                continue
            chrom, _, pos = chrpos.partition(":")
            # A PLACEMENT ON AN UNPLACED SCAFFOLD IS NOT USABLE HERE.
            # dbSNP returned `NT_187633.1:270497` for rs4630 -- a real
            # placement, on a scaffold rather than a chromosome. A callset is
            # keyed by chromosome, so a scaffold coordinate can never match,
            # and storing it as `validated` would hand the resolver an
            # address that silently resolves nothing.
            if not re.fullmatch(r"[0-9]{1,2}|X|Y|MT|M", chrom.strip()):
                rows.append(_unresolved(
                    rs, f"placed on {chrom} (not a primary chromosome); "
                        f"not addressable in a chromosome-keyed callset",
                    canonical=canonical, prev=prev))
                continue
            acc, ref, alt = _parse_spdi(rec.get("spdi", ""))
            pchrom, _, ppos = prev.partition(":") if ":" in prev else ("", "", "")
            notes = []
            if canonical != rs:
                notes.append(f"requested {rs} answered by {canonical} "
                             f"(dbSNP merge)")
            if "," in alt:
                notes.append("multiallelic: several ALT alleles")
            # A PSEUDOAUTOSOMAL SITE IS CALLED ON chrX. dbSNP's primary
            # placement for a PAR variant is the Y copy (rs4446909, ASMT:
            # NC_000024.10), but GRCh38 analysis sets mask the Y PAR and
            # callers report it on chrX -- the GIAB HG002 chrXY benchmark has
            # 0 chrY records in PAR1. A Y key therefore never matches. dbSNP
            # also places the variant on NC_000023.11; that placement is the
            # one recorded, so nothing is derived.
            if chrom == "Y" and in_par("Y", pos, "grch38"):
                xp = _par_x_placement(canonical)
                if xp is None:
                    rows.append(_unresolved(
                        rs, "pseudoautosomal; dbSNP returned no "
                            "NC_000023.11 placement", canonical=canonical,
                        prev=prev))
                    continue
                notes.append(f"pseudoautosomal: dbSNP primary placement "
                             f"Y:{pos} ({acc}); chrX placement recorded "
                             f"because GRCh38 callsets report PAR on X")
                chrom, pos, acc, ref, alt, pchrom, ppos = xp
            rows.append({
                "rsid": rs, "canonical_rsid": canonical,
                "chrom": chrom, "pos_grch38": pos, "ref": ref, "alt": alt,
                "source": "dbSNP esummary",
                "source_version": time.strftime("%Y-%m-%d"),
                "source_accession": acc, "source_build": "GRCh38",
                "transform": "direct_grch38",
                "original_chrom": pchrom, "original_pos": ppos,
                "original_build": "GRCh37" if ppos else "",
                "validation_status": (
                    "validated" if (chrom and pos and ref) else "partial"),
                "notes": "; ".join(notes),
            })
        time.sleep(DELAY)
    return rows


def _unresolved(rs: str, reason: str, *, canonical: str = "",
                prev: str = "") -> dict:
    pchrom, _, ppos = prev.partition(":") if ":" in prev else ("", "", "")
    return {"rsid": rs, "canonical_rsid": canonical or rs, "chrom": "",
            "pos_grch38": "", "ref": "", "alt": "", "source": "dbSNP esummary",
            "source_version": time.strftime("%Y-%m-%d"),
            "source_accession": "", "source_build": "",
            "transform": "none", "original_chrom": pchrom,
            "original_pos": ppos,
            "original_build": "GRCh37" if ppos else "",
            "validation_status": "unresolved", "notes": reason}


def write_tsv(rows: list[dict], out: pathlib.Path) -> None:
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(COLUMNS)]
    for r in sorted(rows, key=lambda x: x["rsid"]):
        lines.append("\t".join(str(r.get(c, "")) for c in COLUMNS))
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="python3 -m tools.build_rsid_coordinates")
    ap.add_argument("--out", default="data/rsid_grch38_coordinates.tsv")
    ap.add_argument("--limit", type=int, default=None,
                    help="resolve at most N rsIDs (for a smoke run)")
    ap.add_argument("--only-missing", action="store_true",
                    help="skip rsIDs already present in the output file")
    ns = ap.parse_args(argv)

    demand = production_rsids()
    rsids = sorted(demand)
    print(f"production rsIDs requested: {len(rsids)}")

    out = pathlib.Path(ns.out)
    if not out.is_absolute():
        out = ROOT / out
    existing: dict[str, dict] = {}
    if ns.only_missing and out.exists():
        for line in out.read_text().splitlines()[1:]:
            parts = line.split("\t")
            if parts:
                existing[parts[0]] = dict(zip(COLUMNS, parts))
        rsids = [r for r in rsids if r not in existing]
        print(f"  already recorded: {len(existing)}; to fetch: {len(rsids)}")
    if ns.limit:
        rsids = rsids[:ns.limit]

    rows = resolve(rsids) if rsids else []
    rows.extend(existing.values())
    write_tsv(rows, out)

    total = len(rows)
    ok = sum(1 for r in rows if r["validation_status"] == "validated")
    merged = sum(1 for r in rows if r["canonical_rsid"] != r["rsid"])
    unres = sum(1 for r in rows if r["validation_status"] == "unresolved")
    print(f"\nwrote {total} rows to {out}")
    print(f"  validated GRCh38 : {ok}")
    print(f"  merged/aliased   : {merged}")
    print(f"  unresolved       : {unres}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
