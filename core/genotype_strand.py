# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One strand reading of a genotype, for the rsIDs whose modules count letters by hand (E-173, 2026-11-28).

WHY. A genome file is normally on the plus strand, and the modules that count a risk letter by hand (nutrition, the wellness traits, exercise, bloodwork, the PGx interaction rules,
the chronotype and MTHFR readers, the CYP2D6 *4 count) were written for the plus-strand letters. A file typed on the OTHER strand at a minus-strand gene (MTHFR, SOD2, CLOCK and CYP2D6 all
lie on the minus strand) is read by each of them its own way: tier 1 counted the plus letter and saw no risk allele, nutrition counts a coding-strand `T` or the plus-strand `A`, the wellness
folate card counts only plus-strand letters, detox reads through the registry's strand-aware dose. The committed synthetic chip carried exactly that (coding-strand letters at seven sites,
ledger E-173 and E-430), and one person got contradictory answers. E-430 made tier 1 refuse such a genotype; this module reads it ONCE, at the one place a genome file enters, so every module
reads the same plus-strand letters and nothing has to be told twice.

WHAT IT DOES. `data/strand_register.tsv` names the sites it is sure of: for each, the two plus-strand letters (the GRCh38 reference base and the alternate, checked against the committed dbSNP
build 157 table by `tests/unit/test_genotype_strand.py`) and the coding-strand change they stand for. For a registered rsID:
  * a genotype made only of the two plus-strand letters is left as it is (state `plus`);
  * a genotype made only of their complements, and of neither of them, is read as the other strand: it is flipped to the plus strand and SAID (state `flipped`: the run log, the frame's
    `attrs["genomelens_strand_flips"]` and, when there is one, a `strand_flips` entry of `tier1_results.json`); see THE LIMIT below;
  * a genotype that mixes a plus-strand letter with a complement ("TA" at G/A) cannot be one strand: it is left as typed (state `mixed`), and tier 1's own check (E-430) still refuses a curated
    row it cannot count;
  * a no-call, an indel code or anything that is not one or two bases is passed through (state `untyped`).
An A/T or C/G site, where the other strand cannot be told at all, is refused by the register.

THE LIMIT. "Unambiguous" is against the site's COMMON pair, not against every allele dbSNP knows. At seven of the nine sites (rs1801133, rs1801131, rs3892097, rs1801260, rs4880, rs1050450, rs1800566) dbSNP build 157 also registers the
two complement letters as rare plus-strand alternates (`tests/unit/test_genotype_strand.py` pins them), so a real plus-strand genotype made only of two such rare alleles (TT at rs1801133, say) would be read as the
other strand and flipped to a false 677AA. There is no frequency gate; the chance is the product of two rare allele frequencies and is negligible, but it is not zero, and the flip is said every time it happens. Only the two
filler sites (rs10033464, rs10069690) are truly biallelic in dbSNP. A row added to the register is a decision about this, and the test makes it visible.

WHAT IT DOES NOT DO. It does not read the CURATED table's letters as the authority: a curated row whose own letters are stored on the other strand, or are wrong (APC I1307K's normal letter G
where the reference is T), would flip a correct plus-strand genotype into a false carrier. The plus-strand pair here comes from dbSNP, and only registered sites are touched; tier 1 keeps refusing
a curated row whose letters it cannot reconcile (E-430, and the identity layer's refusals), which is the project's to decide (ledger E-173). Pure data; no genome is read here.
"""
from __future__ import annotations

import csv
from collections.abc import Callable
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
REGISTER_PATH = ROOT / "data" / "strand_register.tsv"
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
#: where a frame keeps what was flipped (a list of dicts: rsid, gene, typed, read_as, plus_alleles, note)
ATTR_FLIPS = "genomelens_strand_flips"

PLUS = "plus"
FLIPPED = "flipped"
MIXED = "mixed"
UNTYPED = "untyped"
NOT_REGISTERED = "not_registered"


@dataclass(frozen=True)
class StrandRow:
    """One registered site: its two plus-strand letters and where they come from."""
    rsid: str
    gene: str
    ref: str
    alt: str
    coding_change: str
    basis: str

    @property
    def plus(self) -> frozenset[str]:
        return frozenset({self.ref, self.alt})

    @property
    def other(self) -> frozenset[str]:
        return frozenset({COMPLEMENT[self.ref], COMPLEMENT[self.alt]})


@dataclass(frozen=True)
class StrandReading:
    """What one genotype is, on the plus strand."""
    rsid: str
    raw: str
    genotype: str      # the plus-strand genotype: the typed one unless it was flipped
    state: str         # plus, flipped, mixed, untyped or not_registered
    note: str          # what was done and why; empty unless something was


@lru_cache(maxsize=1)
def register() -> dict[str, StrandRow]:
    """The registered sites, rsID -> row. A row that is not a clean pair of non-complementary bases is refused at load, so no flip can be ambiguous."""
    out: dict[str, StrandRow] = {}
    with open(REGISTER_PATH, encoding="utf-8", newline="") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            row = StrandRow(r["rsid"].strip(), r["gene"].strip(), r["plus_ref"].strip().upper(), r["plus_alt"].strip().upper(),
                            r["coding_change"].strip(), r["basis"].strip())
            if row.ref not in COMPLEMENT or row.alt not in COMPLEMENT or row.ref == row.alt:
                raise ValueError(f"{row.rsid}: the plus-strand letters must be two different bases, not {row.ref!r} and {row.alt!r}")
            if COMPLEMENT[row.ref] == row.alt:
                raise ValueError(f"{row.rsid}: {row.ref}/{row.alt} is an A/T or C/G site, where the other strand cannot be told; it cannot be registered")
            if row.rsid in out:
                raise ValueError(f"{row.rsid} is registered twice")
            out[row.rsid] = row
    return out


def _clean(genotype: Any) -> str:
    return "" if genotype is None else str(genotype).strip().upper().replace(" ", "").replace("-", "").replace("/", "").replace("|", "")


def read(rsid: str, genotype: Any) -> StrandReading:
    """The plus-strand reading of `genotype` at `rsid` (see the module docstring for the four states)."""
    raw = "" if genotype is None else str(genotype)
    row = register().get(rsid)
    if row is None:
        return StrandReading(rsid, raw, raw, NOT_REGISTERED, "")
    gt = _clean(genotype)
    if not gt or len(gt) > 2 or any(c not in COMPLEMENT for c in gt):
        return StrandReading(rsid, raw, raw, UNTYPED, "")
    letters = set(gt)
    if letters <= row.plus:
        return StrandReading(rsid, raw, gt, PLUS, "")
    if letters <= row.other:
        flipped = "".join(COMPLEMENT[c] for c in gt)
        return StrandReading(rsid, raw, flipped, FLIPPED,
                             f"typed {gt}, read as {flipped}: the file wrote this site on the other strand (the plus-strand letters are {row.ref} and {row.alt})")
    return StrandReading(rsid, raw, gt, MIXED,
                         f"typed {gt}: a plus-strand letter ({row.ref} or {row.alt}) beside a letter of the other strand, which no single strand explains; "
                         f"read as typed")


def harmonize_frame(snps_df: Any, *, log: Callable[[str], None] | None = None) -> Any:
    """`snps_df` with every registered genotype that was typed on the other strand flipped to the plus strand, and what was flipped said.

    Returns the SAME frame when nothing needs flipping (the usual case: no copy of a whole-genome frame), else a copy that carries `attrs[ATTR_FLIPS]`."""
    if snps_df is None or "genotype" not in getattr(snps_df, "columns", ()):
        return snps_df
    reg = register()
    index = snps_df.index
    present = [rsid for rsid in reg if rsid in index]
    if not present:
        return snps_df
    col = snps_df.columns.get_loc("genotype")
    changes: list[tuple[int, str]] = []
    flips: list[dict[str, str]] = []
    for rsid in present:
        for pos in index.get_indexer_for([rsid]):
            reading = read(rsid, snps_df.iat[pos, col])
            if reading.state == FLIPPED:
                changes.append((int(pos), reading.genotype))
                flips.append({"rsid": rsid, "gene": reg[rsid].gene, "typed": reading.raw, "read_as": reading.genotype,
                              "plus_alleles": f"{reg[rsid].ref}/{reg[rsid].alt}", "note": reading.note})
    if not flips:
        return snps_df
    out = snps_df.copy()
    out.attrs = dict(snps_df.attrs)
    for pos, new in changes:
        out.iat[pos, col] = new
    out.attrs[ATTR_FLIPS] = flips
    if log is not None:
        log(f"  Strand: {len(flips)} genotype(s) were typed on the other strand and were read as their plus-strand complements: "
            + ", ".join(f"{f['rsid']} {f['typed']} -> {f['read_as']}" for f in flips))
    return out
