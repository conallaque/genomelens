# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Vendored per-gene ClinVar snapshots (data/gene_detection/clinvar/<GENE>.tsv.gz).

A snapshot holds every germline-classified ClinVar record inside a gene's transcript span, including the benign and uncertain ones the
screening table leaves out, so that a gene section can say "benign" where it knows, "uncertain" where it knows, and "not in ClinVar" only
where that is true. The records are keyed by the same canonical allele form the annotator computes (`plus_left`), which makes a match
independent of how the caller represented an indel.

Where the screening table (risk.clinical_variants) and a snapshot both hold a record, the screening table decides the classification.
Both are cut from one ClinVar release (see tools/build_gene_detection_data.py); the rule exists so that a table refreshed later with
`setup.py --clinvar` cannot make two sections of one report disagree.
"""
from __future__ import annotations

import gzip
import json
import re
from dataclasses import dataclass
from functools import cache, lru_cache
from pathlib import Path

DATA_DIR = Path(__file__).resolve().parent.parent.parent / "data" / "gene_detection"
_RELEASE = re.compile(r"clinvar_(\d{4})(\d{2})(\d{2})\.vcf")


@dataclass(frozen=True)
class ClinVarRecord:
    chrom: str
    pos: int
    ref: str
    alt: str
    vcv: str
    rcvs: tuple
    significance: str          # CLNSIG as ClinVar writes it, e.g. Likely_pathogenic
    review_status: str         # CLNREVSTAT, e.g. criteria_provided,_multiple_submitters,_no_conflicts
    stars: int
    variant_class: str
    molecular_consequence: str
    conditions: str
    title: str
    allele_id: str
    conflict_detail: str       # CLNSIGCONF, e.g. Pathogenic(1)|Uncertain_significance(2)


class Snapshot:
    def __init__(self, gene: str, meta: dict, records: dict[tuple, list[ClinVarRecord]]):
        self.gene = gene
        self.meta = meta
        self._records = records

    @property
    def release_date(self) -> str:
        m = _RELEASE.search(self.meta.get("clinvar_file", ""))
        return f"{m.group(1)}-{m.group(2)}-{m.group(3)}" if m else ""

    def __len__(self) -> int:
        return sum(len(v) for v in self._records.values())

    def lookup(self, key: tuple[int, str, str]) -> ClinVarRecord | None:
        """The record for a canonical (pos, ref, alt) key. Several records on one allele: the best reviewed, then the lowest id."""
        hit = self._records.get(key)
        if not hit:
            return None
        return min(hit, key=lambda r: (-r.stars, int(r.vcv[3:]) if r.vcv[3:].isdigit() else 0))

    def records(self):
        for v in self._records.values():
            yield from v


@cache
def load_lift(data_dir: Path = DATA_DIR) -> dict:
    """data/gene_detection/grch37_lift.json (tools/builders/build_gene_detection_grch37.py): per gene, the mapped stretches (one offset each) between GRCh38 and GRCh37. {} when absent."""
    p = data_dir / "grch37_lift.json"
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return {}


def lift_offset(gene: str, lo: int, hi: int, data_dir: Path = DATA_DIR) -> int | None:
    """The offset that takes GRCh38 positions lo..hi of `gene` to GRCh37, or None when that stretch, with the lift's flank on each side, does not lie inside one mapped segment."""
    doc = load_lift(data_dir)
    g = (doc.get("genes") or {}).get(gene)
    if not g:
        return None
    flank = int(doc.get("flank", 15))
    for a, b, off in g.get("segments") or g["runs"]:
        if a <= lo - flank and hi + flank <= b:
            return off
    return None


@lru_cache(maxsize=None)
def load_snapshot(gene: str, data_dir: Path = DATA_DIR, build: str = "grch38") -> Snapshot | None:
    """The gene's ClinVar snapshot. On GRCh37 every record is moved by its gene's offset (`lift_offset`); a record whose neighborhood is not an identical stretch is left out and counted in `meta`, and a gene that was not lifted has no snapshot."""
    path = data_dir / "clinvar" / f"{gene}.tsv.gz"
    if not path.exists():
        return None
    lift37 = build == "grch37"
    if lift37 and gene not in (load_lift(data_dir).get("genes") or {}):
        return None
    left_out = 0
    meta: dict[str, str] = {}
    records: dict[tuple, list[ClinVarRecord]] = {}
    with gzip.open(path, "rt", encoding="utf-8") as f:
        header: list[str] | None = None
        for line in f:
            line = line.rstrip("\n")
            if line.startswith("#"):
                k, _, v = line[1:].partition("=")
                meta[k] = v
                continue
            if header is None:
                header = line.split("\t")
                continue
            c = dict(zip(header, line.split("\t")))
            if lift37:
                off = lift_offset(gene, min(int(c["pos"]), int(c["key_pos"])), max(int(c["pos"]) + len(c["ref"]), int(c["key_pos"]) + len(c["key_ref"])) - 1, data_dir)
                if off is None:
                    left_out += 1
                    continue
                c["pos"], c["key_pos"] = str(int(c["pos"]) + off), str(int(c["key_pos"]) + off)
            rec = ClinVarRecord(
                chrom=c["chrom"], pos=int(c["pos"]), ref=c["ref"], alt=c["alt"], vcv=c["vcv"],
                rcvs=tuple(x for x in c["rcvs"].split("|") if x), significance=c["sig"], review_status=c["revstat"],
                stars=int(c["stars"]), variant_class=c["vc"], molecular_consequence=c["mc"], conditions=c["conditions"],
                title=c["title"], allele_id=c["allele_id"], conflict_detail=c.get("sig_conf", ""))
            records.setdefault((int(c["key_pos"]), c["key_ref"], c["key_alt"]), []).append(rec)
    meta["gene"] = gene
    if lift37:
        meta["build"], meta["records_not_lifted"] = "grch37", str(left_out)
    return Snapshot(gene, meta, records)


def load_provenance(data_dir: Path = DATA_DIR) -> dict:
    p = data_dir / "provenance.json"
    return json.loads(p.read_text()) if p.exists() else {}
