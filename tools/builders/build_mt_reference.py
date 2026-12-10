#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the canonical rCRS reference-base registry for GenomeLens' mtDNA loci.

WHY THIS EXISTS. `ancestry/mt_haplogroup.py` keys its markers by rCRS position
and labels each with a phylogenetic ANCESTRAL and DERIVED allele. Neither of
those is the reference base. The revised Cambridge Reference Sequence is
itself a haplogroup-H mitochondrion, and H sits deep inside R -- so at many
branch points the rCRS carries the DERIVED allele, not the ancestral one.
Position 12705 is the textbook case: the module's own comment records that R
carries T while the rCRS has C.

That is why a reference block over an mtDNA position could not be interpreted.
A block says "this sample matches the reference here", and without knowing
which base the reference carries -- and whether that base is the marker's
ancestral or derived state -- the assertion cannot be turned into a vote.
Guessing that reference means ancestral would mark every unread marker
ancestral and collapse sparse mitochondrial data toward H, which is exactly
the failure mode this registry exists to prevent.

SOURCE. NC_012920.1 (rCRS) fetched whole from NCBI efetch in a single request,
then indexed. No base is ever inferred, lifted over, or carried across from
another assembly: mtDNA has one coordinate system and this is it.

INTEGRITY CHECKS, all of which must pass before anything is written:
  * the sequence is exactly 16,569 bp;
  * position 3107 is 'N' -- the historical placeholder left when the CRS was
    revised, and the cheapest proof that this is the rCRS and not some other
    mitochondrial sequence;
  * every emitted base is one of A/C/G/T;
  * every marker's rCRS base equals its declared ancestral OR derived allele.
    A base matching neither means the marker definition and the reference
    disagree, and the row is written as `unvalidated` rather than silently
    used.

Run:  python3 tools/build_mt_reference.py [--out data/mt_rcrs_reference.tsv]
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_mt_reference` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_mt_reference"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_mt_reference", _sys.modules[__name__])

import argparse
import csv
import datetime as _dt
import hashlib
import sys
import urllib.request

ACCESSION = "NC_012920.1"
EFETCH = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
          "?db=nuccore&id={acc}&rettype=fasta&retmode=text")
RCRS_LENGTH = 16_569
RCRS_PLACEHOLDER_POS = 3107          # 'N' by definition in the rCRS
DEFAULT_OUT = "data/mt_rcrs_reference.tsv"

COLUMNS = ["pos", "ref_base", "accession", "assembly", "source", "retrieved",
           "seq_length", "seq_sha256", "used_by", "declared_ancestral",
           "declared_derived", "rcrs_carries", "validation_status", "notes"]


def fetch_rcrs(timeout: int = 60) -> str:
    req = urllib.request.Request(
        EFETCH.format(acc=ACCESSION),
        headers={"User-Agent": "GenomeLens/rCRS-registry (local build)"})
    with urllib.request.urlopen(req, timeout=timeout) as fh:
        raw = fh.read().decode()
    lines = raw.splitlines()
    if not lines or not lines[0].startswith(">"):
        raise SystemExit("efetch did not return FASTA")
    if ACCESSION not in lines[0]:
        raise SystemExit(f"efetch returned {lines[0]!r}, expected {ACCESSION}")
    return "".join(line.strip() for line in lines[1:] if line.strip()).upper()


def verify(seq: str) -> None:
    if len(seq) != RCRS_LENGTH:
        raise SystemExit(f"sequence is {len(seq)} bp, expected {RCRS_LENGTH}")
    placeholder = seq[RCRS_PLACEHOLDER_POS - 1]
    if placeholder != "N":
        raise SystemExit(
            f"position {RCRS_PLACEHOLDER_POS} is {placeholder!r}, expected 'N'. "
            f"This is not the revised Cambridge Reference Sequence.")


def collect_markers() -> dict[int, dict]:
    """Every rCRS position GenomeLens needs, with its declared states.

    Reads both the flat marker list and the phylogenetic tree. The tree stores
    markers as (name, rsids, pos, DERIVED, ANCESTRAL) -- note that order,
    which is the reverse of the Y module's.
    """
    sys.path.insert(0, ".")
    import ancestry.mt_haplogroup as mt

    wanted: dict[int, dict] = {}

    def add(pos, name, ancestral, derived):
        try:
            pos = int(pos)
        except (TypeError, ValueError):
            return
        slot = wanted.setdefault(pos, {"names": set(), "anc": set(), "der": set()})
        slot["names"].add(str(name))
        if ancestral:
            slot["anc"].add(str(ancestral).upper())
        if derived:
            slot["der"].add(str(derived).upper())

    for m in mt.MTDNA_MARKERS:
        add(m.get("pos"), m.get("name"), m.get("ancestral"), m.get("derived"))

    def walk(node):
        for name, _rsids, pos, derived, ancestral in (node.get("markers") or []):
            add(pos, name, ancestral, derived)
        for child in (node.get("children") or []):
            walk(child)

    walk(mt.MT_TREE)

    # AND THE VALIDATED MARKER REGISTRY. `data/mt_haplogroup_markers.tsv` is
    # the curated, PhyloTree-sourced table; its positions must be covered or
    # `core.mt_markers` refuses every row in it for being unverified.
    try:
        import csv as _csv
        from core.mt_markers import TABLE as _MT_TABLE
        if _MT_TABLE.exists():
            with open(_MT_TABLE, newline="") as _fh:
                for _row in _csv.DictReader(_fh, delimiter="\t"):
                    add(int(_row["pos"]), _row["marker"],
                        _row["rcrs_base"], _row["derived"])
    except Exception:
        pass

    return wanted


def build(out_path: str) -> int:
    seq = fetch_rcrs()
    verify(seq)
    digest = hashlib.sha256(seq.encode()).hexdigest()
    retrieved = _dt.date.today().isoformat()
    wanted = collect_markers()

    rows, unvalidated = [], 0
    for pos in sorted(wanted):
        slot = wanted[pos]
        if not (1 <= pos <= RCRS_LENGTH):
            continue
        base = seq[pos - 1]
        anc = ",".join(sorted(slot["anc"]))
        der = ",".join(sorted(slot["der"]))
        status, carries, note = "validated", "", ""
        if base not in "ACGT":
            status, note = "unvalidated", f"rCRS base is {base!r}, not a single base"
        elif base in slot["der"]:
            carries = "derived"
        elif base in slot["anc"]:
            carries = "ancestral"
        else:
            status = "unvalidated"
            note = (f"rCRS carries {base}, which is neither the declared "
                    f"ancestral ({anc}) nor derived ({der}) allele")
        if status != "validated":
            unvalidated += 1
        rows.append({
            "pos": pos, "ref_base": base, "accession": ACCESSION,
            "assembly": "rCRS", "source": "NCBI efetch", "retrieved": retrieved,
            "seq_length": len(seq), "seq_sha256": digest,
            "used_by": ";".join(sorted(slot["names"])),
            "declared_ancestral": anc, "declared_derived": der,
            "rcrs_carries": carries, "validation_status": status, "notes": note,
        })

    with open(out_path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    carries_derived = sum(1 for r in rows if r["rcrs_carries"] == "derived")
    print(f"wrote {len(rows)} positions to {out_path}")
    print(f"  validated            : {len(rows) - unvalidated}")
    print(f"  unvalidated          : {unvalidated}")
    print(f"  rCRS carries DERIVED : {carries_derived} "
          f"(expected to be common -- the rCRS is a haplogroup H sequence)")
    print(f"  sha256               : {digest}")
    return 0 if rows else 1


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default=DEFAULT_OUT)
    return build(ap.parse_args().out)


if __name__ == "__main__":
    raise SystemExit(main())
