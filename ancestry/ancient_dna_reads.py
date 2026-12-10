# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Genotypes for the ancient-DNA page from the reads or the VCF, each labeled with where it came from.

Layer: L1 analysis. Runs in production (called by `ancestry/ancient_dna.py`, pipeline stage 27). Inputs: the parsed
genome
table (read only through `core.locus_resolution`) and, when `--bam` was given, the `core.reads.ReadSource` stage 3
attached. A BAM answers questions a variant-only VCF cannot: the genotype at any position, including the reference
genotypes such a VCF never lists. So when reads are attached:
  * each trait marker is genotyped from the reads with the engine's gated primitive `ReadSource.allele_counts`
    (MQ >= 50, base quality >= 15, mappability gate), and checked against the VCF when the VCF has a call;
  * the Y lineage is followed below the engine's own call through the published sub-tree (`core.y_phylogeny`),
    with chrY bases read from the reads on demand. This walk is read-specific (`_best_below`): it counts C/G and A/T
    markers, which reads place on the plus strand, and it leaves a branch only when every readable marker is
    ancestral, because the tree lists markers on some nodes that read ancestral in men who are on the branch;
  * the 20 mtDNA panel positions are read from the reads and handed to `ancestry.mt_haplogroup` unchanged.
Every call says whether it came from the reads, a VCF record, a gVCF reference block, the callable-region file, or
nowhere. Nothing here prices anything or makes a health claim.
"""
from __future__ import annotations

import logging
from typing import TYPE_CHECKING

from core.reads import ReadSourceError

if TYPE_CHECKING:
    from collections.abc import Mapping
    from typing import Any

    from ancestry.contracts import MtResult

logger = logging.getLogger(__name__)

# Autosomal genotype from reads: confident reads needed, and the allele-fraction bands for each genotype.
MIN_DEPTH_DIPLOID = 8
HOM_MAX_MINOR = 0.15
HET_BAND = (0.25, 0.75)
MAX_OTHER_FRACTION = 0.10
# Hemizygous chrY base, and a mtDNA base (high depth, heteroplasmy tolerated only below 10%).
MIN_DEPTH_HAPLOID = 3
HAPLOID_AGREEMENT = 0.90
MIN_DEPTH_MT = 10
# Upper bound on chrY positions read during one deep walk, and how many levels of unread branches (no marker read
# either way) the walk looks through for a derived descendant.
MAX_Y_QUERIES = 30_000
UNREAD_LOOKAHEAD = 2
# The mitochondrion is sequenced thousands of times over, so its gate is measured over the base itself rather than
# the 300-bp window used elsewhere; the mapping-quality filter is the same.
MT_FLANK = 0

READS, VCF_RECORD, CHIP_RECORD = "reads", "vcf_record", "chip_record"
VCF_REFERENCE_BLOCK, MASK_REFERENCE, NOT_READ = "vcf_reference_block", "callable_mask_reference", "not_read"

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def _copies_from_string(genotype: str | None, effect: str, other: str, assay_kind: str) -> tuple[int | None, str]:
    """Copies of the effect allele in a two-letter genotype from the file, with the reason when not read."""
    from core import assay
    from core.allele_calls import normalize

    if genotype is None:
        return None, "not observed in this file"
    gt = normalize(genotype)
    if gt is None or len(gt) != 2:
        return None, "no usable genotype at this site"
    palindromic = effect.translate(_COMPLEMENT) == other
    if palindromic and assay_kind != assay.WGS:
        return None, "strand-ambiguous on a genotyping chip (C/G site), so not read"
    if set(gt) <= {effect, other}:
        return gt.count(effect), ""
    if not palindromic and set(gt) <= {effect.translate(_COMPLEMENT), other.translate(_COMPLEMENT)}:
        return gt.count(effect.translate(_COMPLEMENT)), "reported on the opposite strand"
    return None, f"genotype {gt} carries neither panel allele"


def _file_call(marker: dict, snps_df, assay_kind: str) -> dict:
    """The genotype the parsed file gives, and which kind of evidence it is."""
    from core import assay
    from core import locus_resolution as lr
    from core.rsid_coordinates import lookup

    rsid = marker["rsid"]
    if snps_df is None:
        return {"copies": None, "genotype": None, "source": NOT_READ, "why": "no genome table"}
    gt = lr.genotype_or_reference(snps_df, rsid)
    copies, why = _copies_from_string(gt, marker["effect_allele"], marker["other_allele"], assay_kind)
    if copies is None:
        if gt is None and assay_kind == assay.WGS and lookup(rsid) is None:
            # A VCF row only gets an rsID through the engine's coordinate registry, so a marker missing from it
            # cannot be found in a callset without rsIDs even when the locus was sequenced.
            why = ("this engine has no GRCh38 coordinate for this marker, so it cannot be found in a VCF that "
                   "carries no rsIDs")
        return {"copies": None, "genotype": None, "source": NOT_READ, "why": why}
    source = CHIP_RECORD if assay_kind == assay.ARRAY else VCF_RECORD
    row = snps_df.loc[rsid] if rsid in snps_df.index else None
    if getattr(row, "ndim", 1) > 1:                         # duplicate rows: the first one, as genotype_or_reference
        row = row.iloc[0]
    if not (row is not None and str(row.get("genotype") or "").strip()
            and "refblock" not in str(row.get("source", ""))):
        try:
            state = lr.resolve_locus(snps_df, rsid).state
        except Exception as exc:
            logger.warning("resolving %s to tell a reference block from a record failed (%s: %s); "
                           "the file's own record kind is kept", rsid, type(exc).__name__, exc)
            state = ""
        source = {lr.REFERENCE_BLOCK_HOM_REF: VCF_REFERENCE_BLOCK,
                  lr.MASK_CONFIDENT_HOM_REF: MASK_REFERENCE}.get(state, source)
    return {"copies": copies, "genotype": gt, "source": source, "why": why}


def read_genotype(read_source, chrom: str, pos: int, effect: str, other: str) -> dict:
    """A diploid genotype from the reads at one position, with the read counts behind it."""
    from core.read_build import source_refusal
    wrong_build = source_refusal(read_source, ("grch37", "grch38"), "the markers have no positions for that build (ledger E-790)")
    if wrong_build:
        return {"copies": None, "why": wrong_build}
    try:
        ac = read_source.allele_counts(chrom, pos)
    except Exception as exc:                                    # contig missing from the alignment, unreadable file
        return {"copies": None, "why": f"reads not readable here ({exc})"}
    counts = {b: int(n) for b, n in ac.counts.items()}
    if ac.mappability.n_reads == 0:
        return {"copies": None, "counts": counts, "why": "the BAM has no reads at this position"}
    if ac.mappability.verdict() == "unusable":
        return {"copies": None, "counts": counts, "why": "reads here are not confidently placed (mapping quality)"}
    a, b, total = counts.get(effect, 0), counts.get(other, 0), sum(counts.values())
    depth = a + b
    if depth < MIN_DEPTH_DIPLOID:
        return {"copies": None, "counts": counts, "why": f"only {depth} confident reads"}
    if (total - depth) / total > MAX_OTHER_FRACTION:
        return {"copies": None, "counts": counts, "why": "the reads carry a third base here"}
    f = a / depth
    if f <= HOM_MAX_MINOR:
        copies = 0
    elif f >= 1 - HOM_MAX_MINOR:
        copies = 2
    elif HET_BAND[0] <= f <= HET_BAND[1]:
        copies = 1
    else:
        return {"copies": None, "counts": counts, "why": f"allele balance {f:.2f} falls between genotype bands"}
    return {"copies": copies, "counts": counts, "depth": depth,
            "genotype": "".join(sorted(effect * copies + other * (2 - copies)))}


def call_marker(marker: dict, snps_df, read_source, assay_kind: str) -> dict:
    """The reader's genotype at one panel marker: from the reads when attached, else from the file, labeled."""
    filed = _file_call(marker, snps_df, assay_kind)
    if read_source is None:
        return {**filed, "file_source": filed["source"], "reads": None, "conflict": False}
    pos = int(marker["pos_grch38"])
    if getattr(read_source, "build", "grch38") == "grch37":
        from core import grch37_positions as G37
        lifted = G37.marker(str(marker.get("rsid")))
        if not lifted or lifted[0] != str(marker["chrom"]):
            reads = {"copies": None, "why": "the marker does not map to GRCh37 in one piece, so the reads are not asked"}
            why = f"{reads['why']}; " + (filed["why"] if filed["copies"] is None else "used the file's call")
            return {**filed, "why": why, "file_source": filed["source"], "reads": reads, "conflict": False}
        pos = lifted[1]
    reads = read_genotype(read_source, marker["chrom"], pos, marker["effect_allele"], marker["other_allele"])
    if reads.get("copies") is None:
        why = f"{reads['why']}; " + (filed["why"] if filed["copies"] is None else "used the file's call")
        return {**filed, "why": why, "file_source": filed["source"], "reads": reads, "conflict": False}
    conflict = filed["copies"] is not None and filed["copies"] != reads["copies"]
    return {"copies": reads["copies"], "genotype": reads["genotype"], "source": READS, "why": "",
            "file_source": filed["source"], "file_genotype": filed["genotype"], "file_copies": filed["copies"],
            "reads": reads, "conflict": conflict}


# ── chrY below the engine's call ─────────────────────────────────────────────

class ReadBackedY(dict):
    """GRCh38 chrY position -> base for the deep walk, asked of the reads on demand.

    Seeded with the positions the VCF already called; any other position in `allowed` (the GRCh38 positions of the
    sub-tree's markers) is read from the reads once and cached. Positions outside `allowed` are never queried.
    """

    def __init__(self, read_source, seed: dict, allowed: set[int], budget: int = MAX_Y_QUERIES):
        super().__init__(seed)
        self._rs, self._allowed, self._budget = read_source, allowed, budget
        self._asked: dict[int, str] = {}
        self.from_reads = 0

    def get(self, pos, default=""):
        if pos in self:
            return self[pos]
        if pos not in self._allowed or self._rs is None:
            return default
        if pos not in self._asked:
            if len(self._asked) >= self._budget:
                return default
            at = int(pos)
            if getattr(self._rs, "build", "grch38") == "grch37":
                from core.y_phylogeny import grch37_lift
                at = grch37_lift().get(at, 0)          # the table's own GRCh38 -> GRCh37 lift of the Y marker positions (D8d); 0: it does not lift, so nothing is asked
            self._asked[pos] = _haploid_base(self._rs, "Y", at) if at else ""
            self.from_reads += bool(self._asked[pos])
        return self._asked[pos] or default

    @property
    def queried(self) -> int:
        return len(self._asked)


def _haploid_base(read_source, chrom: str, pos: int) -> str:
    from core.read_build import source_refusal
    if source_refusal(read_source, ("grch37", "grch38"), "the Y positions have no table for that build (ledger E-790)"):
        return ""                                           # a base read at a GRCh38 chrY position of another build is another locus's base
    try:
        ac = read_source.allele_counts(chrom, pos)
    except ReadSourceError:                                 # the alignment has no such contig: nothing to read
        return ""
    except Exception as exc:
        logger.warning("counting reads at %s:%s failed (%s: %s); "
                       "no base is read there", chrom, pos, type(exc).__name__, exc)
        return ""
    total = ac.total
    if total < MIN_DEPTH_HAPLOID or ac.mappability.verdict() == "unusable":
        return ""
    base, n = max(ac.counts.items(), key=lambda kv: kv[1])
    return base if n / total >= HAPLOID_AGREEMENT else ""


def _marker_index() -> dict[str, str]:
    """Marker name -> the clade it defines in the published tree (`data/y_phylogeny.tsv`)."""
    from core.y_phylogeny import markers_by_clade

    out: dict[str, str] = {}
    for clade, markers in markers_by_clade().items():
        for name, *_ in markers:
            out.setdefault(name, clade)
    return out


def table_clade(y_result: Mapping[str, Any] | None) -> str | None:
    """The published-tree name of the deepest node the engine confirmed.

    A backbone node is translated by its defining marker, because a hand-written name need not be the published one
    (the M269 node was `R1b1a2`, an older name, until 2026-11-22; it is `R1b1a1b` in both now); a grafted node already
    carries the published name.
    """
    from core.y_phylogeny import markers_by_clade

    confirmed = [n for n in (y_result or {}).get("path") or [] if n.get("snp_status") == "confirmed"]
    if not confirmed:
        return None
    node = confirmed[-1]
    by_marker = _marker_index().get(node.get("snp_name") or "")
    if by_marker:
        return by_marker
    return node["haplogroup"] if node["haplogroup"] in markers_by_clade() else None


def _y_vote(node: dict, evidence: ReadBackedY, positions: dict) -> tuple[int, int, list[str]]:
    """How many of `node`'s markers the reads show derived and ancestral, and the derived markers' names.

    Reads sit on the GRCh38 plus strand, as do the tree's alleles (99.95% of its unambiguous markers carry the
    reference base as one of their two alleles), so C/G and A/T markers are read like any other. The engine's own
    walk skips them because a genotyping chip's strand can be unknown.
    """
    der = anc = 0
    names: list[str] = []
    for marker in node.get("markers", ()):
        name, ancestral, derived = marker[0], marker[3].upper(), marker[4].upper()
        pos = positions.get(name)
        base = (evidence.get(pos, "") or "")[:1] if pos else ""
        if base and base == derived:
            der += 1
            names.append(name)
        elif base and base == ancestral:
            anc += 1
    return der, anc, names


def _support(der: int, anc: int) -> str:
    return "derived" if der > anc else ("mixed" if der else "unread")


def _path_score(path: list[dict]) -> tuple[int, int, int]:
    return (sum(s["derived"] for s in path), -sum(s["ancestral"] for s in path), len(path))


def _best_below(node: dict, evidence: ReadBackedY, positions: dict, lookahead: int = UNREAD_LOOKAHEAD) -> list[dict]:
    """The best-supported path of branches below `node`, one step per level.

    A child whose readable markers are all ancestral is off this man's line. A child with at least one derived marker
    stays in play even when others read ancestral: the published tree lists markers on some nodes that read
    ancestral in men who are on the branch (on HG00096, a published R1b-L1335 man, five of P312's six readable
    markers and 29 of DF13's 31). A child with no readable marker is passed only on the way to a derived descendant,
    at most `lookahead` levels down. Of the paths left, the one with the most derived markers wins (then the fewest
    ancestral, then the longest).
    """
    votes = [(child, *_y_vote(child, evidence, positions)) for child in node.get("children", ())]
    options: list[list[dict]] = []
    carried = [v for v in votes if v[1]]
    for child, der, anc, names in carried:
        options.append([{"clade": child["haplogroup"], "derived": der, "ancestral": anc, "support": _support(der, anc),
                         "derived_markers": names}, *_best_below(child, evidence, positions)])
    if not carried and lookahead > 0:
        for child, _der, anc, _names in votes:
            if anc:
                continue
            below = _best_below(child, evidence, positions, lookahead - 1)
            if below:
                options.append([{"clade": child["haplogroup"], "derived": 0, "ancestral": 0, "support": "unread",
                                 "derived_markers": []}, *below])
    return max(options, key=_path_score, default=[])


def split_path(path: list[dict]) -> tuple[list[dict], list[dict]]:
    """The path down to its deepest branch whose markers read mostly derived, and the steps below that."""
    clear = [i for i, s in enumerate(path) if s["support"] == "derived"]
    cut = clear[-1] + 1 if clear else 0
    return path[:cut], path[cut:]


def deep_y_walk(y_result: Mapping[str, Any] | None, snps_df, read_source) -> dict | None:
    """Follow the Y lineage below the engine's call through the published sub-tree, reading chrY from the reads.

    `path` lists every branch passed with its derived and ancestral marker counts; `terminal` is the deepest branch
    whose markers read mostly derived. Steps below it (a lone derived marker outvoted by ancestral ones) are kept in
    `path` as possible but are not used for any comparison.
    """
    if read_source is None:
        return None
    from ancestry.y_haplogroup import _build_lookup, _node
    from core.y_phylogeny import build_subtree, grch38_positions, markers_by_clade

    start = table_clade(y_result)
    if not start:
        return None
    root = _node(start, list(markers_by_clade().get(start, ())), description=f"Haplogroup {start}.",
                 children=build_subtree(_node, start))
    positions = grch38_positions()
    allowed: set[int] = set()
    stack = [root]
    while stack:
        node = stack.pop()
        allowed.update(p for p in (positions.get(m[0]) for m in node["markers"]) if p)
        stack.extend(node.get("children", []))
    _rsid_map, pos_map = _build_lookup(snps_df) if snps_df is not None else ({}, {})
    evidence = ReadBackedY(read_source, pos_map, allowed)
    path = _best_below(root, evidence, positions)
    kept, _beyond = split_path(path)
    return {"start": start, "terminal": kept[-1]["clade"] if kept else start, "path": path,
            "confirmed_path": [s["clade"] for s in kept], "beyond": path[len(kept):],
            "mixed": [s["clade"] for s in kept if s["support"] != "derived"],
            "positions_read": evidence.queried, "bases_from_reads": evidence.from_reads,
            "budget_reached": evidence.queried >= MAX_Y_QUERIES}


# ── mtDNA panel from the reads ───────────────────────────────────────────────

def mt_from_reads(read_source) -> MtResult | None:
    """The engine's mtDNA call, made from the 20 panel positions as the reads show them."""
    if read_source is None:
        return None
    import pandas as pd

    from ancestry.mt_haplogroup import MTDNA_MARKERS, analyze_mt_haplogroup
    from core import assay

    try:
        if read_source.contig_len.get(read_source.resolve_contig("MT")) != 16569:
            return None          # not the rCRS (an hg19 BAM carries the Yoruba sequence), so positions differ
    except ReadSourceError:                                 # no mitochondrial contig in this alignment
        return None
    except Exception as exc:
        logger.warning("checking the alignment's mitochondrial contig failed (%s: %s); "
                       "no mtDNA call is made from the reads", type(exc).__name__, exc)
        return None
    rows = []
    for pos in sorted({int(m["pos"]) for m in MTDNA_MARKERS}):
        try:
            ac = read_source.allele_counts("MT", pos, flank=MT_FLANK)
        except Exception as exc:
            logger.warning("counting reads at MT:%s failed (%s: %s); "
                           "no mtDNA call is made from the reads", pos, type(exc).__name__, exc)
            return None
        total = ac.total
        if total < MIN_DEPTH_MT:
            continue
        base, n = max(ac.counts.items(), key=lambda kv: kv[1])
        if n / total >= HAPLOID_AGREEMENT:
            rows.append((f"MT:{pos}", "MT", pos, base * 2, "bam_reads"))
    if not rows:
        return None
    frame = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype", "source"]).set_index("rsid")
    frame.attrs["build"] = "grch38"
    assay.stamp(frame, assay.WGS)
    result = analyze_mt_haplogroup(frame)
    result["positions_read"] = len(rows)
    return result
