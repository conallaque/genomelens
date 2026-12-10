# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A scoring file held as packed arrays, not as a dict per variant (S1, 2026-12-07: peak memory of the expanded-PGS stage).

Layer: L1 analysis (risk). `parse_pgs_scoring_file` returns one Python dict per variant, about 700 bytes each: PGS020001 alone (6.8 million variants) was 5 GB, and the coordinate join kept EVERY panel's list alive from the pre-pass to the score, which is
what put the stage at 13 to 17 GB resident. `PackedVariants` holds the same rows in arrays (about 60 bytes a variant) and gives them back, one dict at a time and in the same order, with the same keys and values, so `calculate_pgs_by_coordinate` and
`calculate_pgs` (which only iterate and take `len`) compute exactly what they computed before: the floating-point sums run over the same numbers in the same order. The row rules are `risk.pgs_catalog._scoring_rows`'s, the one generator both the list parser and
this packer consume, so the two cannot drift.
"""
from __future__ import annotations

import gzip
import math
from array import array
from collections.abc import Iterable, Iterator


class _Strings:
    """A list of short ASCII strings as one bytes blob and an offset array: no Python object per string."""

    __slots__ = ("blob", "offs")

    def __init__(self) -> None:
        self.blob = bytearray()
        self.offs = array("Q", [0])

    def add(self, s: str) -> None:
        self.blob += s.encode("utf-8")
        self.offs.append(len(self.blob))

    def __getitem__(self, i: int) -> str:
        return self.blob[self.offs[i]:self.offs[i + 1]].decode("utf-8")


class PackedVariants:
    """The rows of one scoring file: `len()`, iteration and indexing, each row a dict {rsid, chrom, pos, effect_allele, other_allele, weight, af} (+ `af_source` where a frequency was filled), as the list parser gave them."""

    def __init__(self) -> None:
        self.rsid, self.ea, self.oa = _Strings(), _Strings(), _Strings()
        self.chrom_table: list[str] = []
        self._chrom_index: dict[str, int] = {}
        self.chrom = array("H")
        self.pos = array("q")
        self.weight = array("d")
        self.af = array("d")                    # NaN where the file publishes none (None in the dict)
        self.src_table: list[str] = [""]
        self._src_index: dict[str, int] = {"": 0}
        self.src = array("H")                   # index into src_table; 0 = no source recorded

    def append(self, row: dict) -> None:
        self.rsid.add(row["rsid"])
        self.ea.add(row["effect_allele"])
        self.oa.add(row["other_allele"])
        c = row["chrom"]
        ci = self._chrom_index.get(c)
        if ci is None:
            ci = self._chrom_index[c] = len(self.chrom_table)
            self.chrom_table.append(c)
        self.chrom.append(ci)
        self.pos.append(row["pos"])
        self.weight.append(row["weight"])
        self.af.append(math.nan if row["af"] is None else row["af"])
        self.src.append(self._source(row.get("af_source", "")))

    def _source(self, s: str) -> int:
        i = self._src_index.get(s)
        if i is None:
            i = self._src_index[s] = len(self.src_table)
            self.src_table.append(s)
        return i

    def __len__(self) -> int:
        return len(self.pos)

    def row(self, i: int) -> dict:
        a = self.af[i]
        d = {"rsid": self.rsid[i], "chrom": self.chrom_table[self.chrom[i]], "pos": self.pos[i], "effect_allele": self.ea[i], "other_allele": self.oa[i], "weight": self.weight[i],
             "af": None if a != a else a}
        s = self.src[i]
        if s:
            d["af_source"] = self.src_table[s]
        return d

    def __getitem__(self, i):
        if isinstance(i, slice):
            return [self.row(k) for k in range(*i.indices(len(self)))]
        n = len(self)
        return self.row(i + n if i < 0 else i) if -n <= i < n else (_ for _ in ()).throw(IndexError(i))

    def __iter__(self) -> Iterator[dict]:
        for i in range(len(self)):
            yield self.row(i)

    def coordinate_keys(self, pack) -> set:
        """The packed (chromosome, position) key of every row that has a position, as the dict loop computed them (`pack` is `risk.pgs_catalog._pack`, -1 for a chromosome it cannot place; a key is the chromosome's base plus the position)."""
        base = [pack(c, 0) for c in self.chrom_table]
        out = set()
        for c, p in zip(self.chrom, self.pos, strict=True):
            if p and base[c] > 0:
                out.add(base[c] + p)
        return out

    # the two frequency fills of `parse_pgs_scoring_file`, over the arrays (same rules, same results)
    def fill_af(self, i: int, value: float, source: str) -> None:
        self.af[i] = value
        self.src[i] = self._source(source)

    def missing_af(self) -> Iterable[int]:
        return (i for i in range(len(self)) if self.af[i] != self.af[i])

    def has_missing_af(self) -> bool:
        return any(a != a for a in self.af)

    def n_with_af(self) -> int:
        return sum(1 for a in self.af if a == a)


def fill_af_from_sidecar(pv: PackedVariants, pgs_id: str) -> None:
    """`_fill_af_from_sidecar` over a packed file: the same rules and the same values."""
    if not pgs_id or not pv.has_missing_af():
        return
    from risk import pgs_catalog as P
    f = P.AF_SIDECAR_DIR / f"{pgs_id}_nfe_af.json"
    if not f.exists():
        return
    import json
    side = json.loads(f.read_text(encoding="utf-8")).get("variants", {})
    for i in list(pv.missing_af()):
        v = pv.row(i)
        row = side.get(v.get("rsid") or "")
        if not row or row.get("af") is None:
            continue
        ea = str(row.get("effect_allele") or "").upper()
        if ea == v["effect_allele"]:
            pv.fill_af(i, float(row["af"]), f"gnomAD v4.1 nfe sidecar ({pgs_id})")
        elif v.get("other_allele") and ea == v["other_allele"]:
            pv.fill_af(i, 1.0 - float(row["af"]), f"gnomAD v4.1 nfe sidecar ({pgs_id}), flipped")


def fill_af_from_reference(pv: PackedVariants, pgs_id: str) -> None:
    """`_fill_af_from_reference` over a packed file: the reference column is read once into an array, not a list of strings, and applied to the rows that still have no frequency."""
    from risk import pgs_catalog as P
    f = P.PGS_AF_REFERENCE_DIR / f"{pgs_id}_af_1kg_{P.PGS_AF_POP}.tsv.gz"
    if not f.exists():
        return
    col = array("d")
    bad: dict[int, str] = {}
    with gzip.open(f, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            t = line.rstrip("\n")
            if not t:
                col.append(math.nan)
                continue
            try:
                col.append(float(t))
            except ValueError:
                bad[len(col)] = t
                col.append(math.nan)
    if len(col) != len(pv):
        P.logger.warning("the %s reference frequencies list %d rows and the scoring file %d; not used", pgs_id, len(col), len(pv))
        return
    src = f"1000 Genomes phase 3 {P.PGS_AF_POP} ({f.name})"
    for i in list(pv.missing_af()):
        if i in bad:
            raise ValueError(f"could not convert string to float: {bad[i]!r}")
        if col[i] == col[i]:
            pv.fill_af(i, col[i], src)
