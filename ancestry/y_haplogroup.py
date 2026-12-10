# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Y-DNA Haplogroup Analysis Module
Walks a decision tree of Y-chromosome haplogroup-defining SNPs covering the
major backbone of the human Y phylogeny (CT → CF → F → {G, IJK → {IJ → {I, J},
K → {LT → {L, T}, K2 → {NO → {N, O}, P → {Q, R → R1 → {R1a, R1b}}}}}}).

Marker data (rsID, GRCh37 position, ancestral→derived) is taken from the ISOGG
Y-SNP index. Each node carries SEVERAL co-defining markers and the call is by
majority vote across whichever of them the chip actually typed. This makes the
result robust to a single mistyped/missing SNP.

Tree-walking algorithm:
  1. For each node, look up every defining marker by rsID then by chrY position.
     DERIVED votes vs ANCESTRAL votes decide the node's status.
  2. ANCESTRAL  → this branch is ruled out; do not descend.
  3. DERIVED    → confirmed; descend into children.
  4. NOT_FOUND  → chip gap; descend ONLY toward a branch that contains a
                  genuinely-confirmed downstream marker (otherwise stop — never
                  guess a deeper subclade than the data supports).
  5. The reported terminal haplogroup is the DEEPEST CONFIRMED node. Inferred
     (chip-gap) ancestors between two confirmed markers are kept but labeled.

Strand safety: markers whose ancestral/derived alleles are a complementary pair
(A/T or C/G) cannot be oriented from genotype alone and are skipped — clades are
defined by non-ambiguous co-markers instead.

The published tree is read only from a Y worth reading (D8d). The hand-written backbone above is the tree this module has always walked; the clades grafted under it from `data/y_phylogeny.tsv`
(72,000 markers, most with no rsID) are read by position, in the file's own build (`core.y_phylogeny.grch37_lift` gives them a GRCh37 address). A whole-genome file carries Y calls that are not a Y
chromosome (a woman's, mis-mapped reads), so a whole-genome frame whose readable Y calls at table positions do not clear `core.y_reference.clears_the_floor` leaves every grafted node unread
(`_table_withheld`, `_lookup(table_ok=False)`) and says so (`table_withheld` in the result, a sentence in the note). A chip is not held to the floor.
"""


import contextlib
import copy
import csv
import logging
from typing import TYPE_CHECKING

import pandas as pd

from core.y_reference import is_y_key, y_key

if TYPE_CHECKING:
    from ancestry.contracts import YResult

logger = logging.getLogger(__name__)

# ── Complement helper ──────────────────────────────────────────────────────────
_COMP = str.maketrans("ACGT", "TGCA")


def complement(base: str) -> str:
    return base.upper().translate(_COMP)


def _comp(base: str) -> str:
    return base.upper().translate(_COMP)


# ── Node builder ────────────────────────────────────────────────────────────────
#
# markers: list of (name, rsid, GRCh37_pos, ancestral, derived). rsid may be ""
# (position-only lookup). Strand-ambiguous pairs (A/T, C/G) are skipped at
# lookup time, so a clade should always carry at least one non-ambiguous marker.

def _node(haplogroup: str, markers: list[tuple], description: str = "",
          migration: str = "", further: str = "", children: list | None = None) -> dict:
    rsids = [m[1] for m in markers if m[1]]
    return {
        "haplogroup": haplogroup,
        "snp_name": markers[0][0] if markers else haplogroup,
        "rsids": rsids,
        "pos": markers[0][2] if markers else None,
        "markers": markers,
        "description": description,
        "migration": migration,
        "further": further,
        "children": children or [],
    }


# ── Haplogroup decision tree (backbone) ─────────────────────────────────────────

HAPLOGROUP_TREE: dict = _node(
    "CT", [("M168", "rs2032595", 14813991, "C", "T"),
           ("M5576", "", 2744386, "G", "T"),
           ("M5577", "", 2757670, "C", "T")],
    description="All non-African lineages plus most African ones (everyone except A and B).",
    migration=(
        "Haplogroup CT (M168) marks the common patrilineal ancestor of the vast majority of "
        "men alive today, living in Africa roughly 70,000 years ago, just before the "
        "out-of-Africa expansion."
    ),
    further="Any confirmed downstream marker implicitly confirms CT.",
    children=[
        _node(
            "E", [("M66", "rs2032627", 21881573, "A", "C"),
                  ("M155", "", 21736331, "G", "A"),
                  ("M156", "", 21717227, "T", "C")],
            description="Common in Africa, the Middle East and southern Europe (approximates DE/E).",
            migration=(
                "Haplogroup E arose in Africa or the Near East ~50,000 years ago and is today "
                "the most common lineage in Africa, with significant frequencies in the Levant "
                "and Mediterranean Europe."
            ),
        ),
        _node(
            "CF", [("M3690", "", 15203676, "A", "G"),
                   ("P143", "rs4141886", 14197867, "G", "A")],
            description="Ancestor of haplogroups C and F — nearly all non-African men.",
            children=[
                _node(
                    "F", [("M89", "rs2032652", 21917313, "C", "T"),
                          ("M235", "rs7067496", 14832620, "T", "G"),
                          ("P135", "rs9786502", 21618856, "C", "T")],
                    description="Ancestor of >90% of all men outside Africa.",
                    migration=(
                        "Haplogroup F (M89) appeared ~48,000 years ago in South Asia or the Near "
                        "East. Its descendants — G, H, I, J, K and everything below K — account "
                        "for the overwhelming majority of non-African paternal lineages."
                    ),
                    children=[
                        _node(
                            "G", [("M201", "rs2032636", 15027529, "G", "T"),
                                  ("M3242", "", 7145960, "C", "T"),
                                  ("M3248", "", 7565637, "G", "A")],
                            description="Caucasus, Anatolia and Mediterranean Europe; early Neolithic farmers.",
                            migration=(
                                "Haplogroup G (M201) is associated with the spread of early "
                                "farming from the Near East and Caucasus into Neolithic Europe."
                            ),
                        ),
                        _node(
                            "IJK", [("M522", "rs9786714", 7173143, "G", "A"),
                                    ("M523", "rs9786139", 6753519, "A", "G")],
                            description="Ancestor of haplogroups I, J and K.",
                            children=[
                                _node(
                                    "IJ", [("P123", "rs17315821", 19166861, "T", "C"),
                                           ("P127", "rs7892893", 8590752, "C", "T"),
                                           ("P129", "rs17306699", 14144593, "A", "G")],
                                    description="Ancestor of haplogroups I and J.",
                                    children=[
                                        _node(
                                            "I", [("M170", "rs2032597", 14847792, "A", "C"),
                                                  ("M161", "", 21717515, "G", "T")],
                                            description="Indigenous European lineage (e.g. I1 Nordic, I2 Balkan/Sardinian).",
                                            migration=(
                                                "Haplogroup I (M170) is the oldest European-specific "
                                                "lineage, present among Palaeolithic hunter-gatherers "
                                                "and still common across Europe."
                                            ),
                                            children=[
                                                _node("I1", [("M253", "rs9341296", 15022707, "C", "T"),
                                                             ("P30", "rs112707890", 14496753, "G", "A"),
                                                             ("P40", "rs113686221", 14484394, "C", "T")],
                                                      description="Scandinavia / Northwest Europe."),
                                                _node("I2", [("M438", "rs17307294", 16638804, "A", "G"),
                                                             ("PF3781", "rs35547782", 18700150, "C", "T")],
                                                      description="Southeastern / Central Europe, Sardinia."),
                                            ],
                                        ),
                                        _node(
                                            "J", [("M304", "rs13447352", 22749853, "A", "C"),
                                                  ("M280", "rs13447367", 21878762, "G", "A"),
                                                  ("M289", "rs13447368", 21878708, "G", "A")],
                                            description="Near East, Arabia, Caucasus, Mediterranean.",
                                            migration=(
                                                "Haplogroup J (M304) originated in the Near East and "
                                                "spread with Neolithic farmers and later Semitic and "
                                                "Mediterranean populations."
                                            ),
                                            children=[
                                                _node("J1", [("M267", "rs9341313", 22741818, "T", "G")],
                                                      description="Arabia, Levant, Caucasus."),
                                                _node("J2", [("M172", "rs2032604", 14969634, "T", "G"),
                                                             ("L228", "", 7771358, "C", "T")],
                                                      description="Anatolia, Levant, Mediterranean."),
                                            ],
                                        ),
                                    ],
                                ),
                                _node(
                                    "K", [("P128", "rs17250121", 20837553, "C", "T"),
                                          ("P131", "rs9786043", 15472863, "C", "T"),
                                          ("P132", "rs3853054", 8679843, "G", "T")],
                                    description="Macro-haplogroup K — ancestor of L, T, N, O, Q, R and more.",
                                    migration=(
                                        "Macro-haplogroup K (M9 and equivalents) emerged ~45,000 years "
                                        "ago in South or Central Asia. Its descendants dominate Europe, "
                                        "Asia, Oceania and the Americas."
                                    ),
                                    further=(
                                        "Defined here by P128/P131/P132 rather than M9, which is not on "
                                        "most consumer chips."
                                    ),
                                    children=[
                                        _node(
                                            "LT", [("P326", "", 8467290, "T", "C"),
                                                   ("PF5525", "", 6994764, "G", "A"),
                                                   ("PF5531", "", 8628308, "C", "T")],
                                            description="Ancestor of haplogroups L and T (also called K1).",
                                            children=[
                                                _node("L", [("M20", "rs3911", 21733454, "A", "G"),
                                                            ("M11", "rs3902", 21730647, "A", "G"),
                                                            ("M185", "rs2032607", 14904859, "C", "T")],
                                                      description="South Asia, with branches in the Near East."),
                                                _node(
                                                    "T", [("M272", "rs9341308", 22738775, "A", "G"),
                                                          ("M320", "rs13447374", 15030767, "T", "G"),
                                                          ("PF5597", "", 6794129, "G", "A")],
                                                    description="A relatively rare lineage of the Near East, East Africa and the Mediterranean.",
                                                    migration=(
                                                        "Haplogroup T (M184/M272) is an old and "
                                                        "geographically scattered lineage found at low "
                                                        "frequency around the Near East, East Africa, the "
                                                        "Mediterranean and the Horn of Africa, with deep "
                                                        "roots tracing back to the early diversification "
                                                        "of macro-haplogroup K."
                                                    ),
                                                    children=[
                                                        _node(
                                                            "T1a", [("M70", "rs2032672", 21893881, "A", "C"),
                                                                    ("PF7472.1", "", 16212441, "G", "A")],
                                                            description="The dominant and most widespread branch of haplogroup T.",
                                                            children=[
                                                                _node(
                                                                    "T1a1", [("L454", "", 14577272, "C", "T"),
                                                                             ("FGC3945.2", "", 8032311, "G", "A"),
                                                                             ("CTS5542", "", 16350661, "A", "C")],
                                                                    description="Major sub-branch of T1a, common in Europe and the Near East.",
                                                                    children=[
                                                                        _node(
                                                                            "T1a1a", [("CTS2611", "", 14389760, "G", "A"),
                                                                                      ("L905", "", 6659212, "A", "C")],
                                                                            description="A widespread T1a1 subclade found across Europe, the Near East and North Africa.",
                                                                            further=(
                                                                                "FTDNA Big Y-700 or equivalent Y-sequencing "
                                                                                "would resolve subclades below T1a1a."
                                                                            ),
                                                                        ),
                                                                    ],
                                                                ),
                                                            ],
                                                        ),
                                                    ],
                                                ),
                                            ],
                                        ),
                                        _node(
                                            "K2", [("M526", "rs2033003", 23550924, "A", "C")],
                                            description="Ancestor of N, O, P, Q and R.",
                                            children=[
                                                _node(
                                                    "NO", [("M2313", "", 8674808, "C", "T"),
                                                           ("CTS11667", "", 23208284, "G", "A")],
                                                    description="Ancestor of haplogroups N and O.",
                                                    children=[
                                                        _node("N", [("M231", "rs9341278", 15469724, "G", "A"),
                                                                    ("M232", "", 15437152, "C", "T")],
                                                              description="Northern Eurasia, Siberia, Finland, Baltic.",
                                                              migration=(
                                                                  "Haplogroup N (M231) spread across northern "
                                                                  "Eurasia and is common among Uralic-speaking "
                                                                  "and Siberian populations.")),
                                                        _node("O", [("M297", "rs13447345", 22746689, "A", "G"),
                                                                    ("M1530", "", 7060243, "G", "A")],
                                                              description="East and Southeast Asia — the most common lineage there.",
                                                              migration=(
                                                                  "Haplogroup O (M175) is the dominant paternal "
                                                                  "lineage of East and Southeast Asia.")),
                                                    ],
                                                ),
                                                _node(
                                                    "P", [("P295", "rs895530", 7963031, "T", "G"),
                                                          ("PF5862", "rs7892927", 7628900, "G", "A")],
                                                    description="Ancestor of haplogroups Q and R (also called K2b2).",
                                                    children=[
                                                        _node("Q", [("M242", "rs8179021", 15018582, "C", "T"),
                                                                    ("M1064", "", 6778043, "G", "A")],
                                                              description="Siberia and the indigenous Americas.",
                                                              migration=(
                                                                  "Haplogroup Q (M242) crossed Beringia and is "
                                                                  "the predominant lineage of indigenous "
                                                                  "peoples of the Americas.")),
                                                        _node(
                                                            "R", [("M207", "rs2032658", 15581983, "A", "G"),
                                                                  ("P224", "rs17307398", 17285993, "C", "T")],
                                                            description="Ancestor of R1a and R1b — most common in Europe and South Asia.",
                                                            migration=(
                                                                "Haplogroup R (M207) is the most common lineage "
                                                                "in Europe and is widespread across South and "
                                                                "Central Asia."
                                                            ),
                                                            children=[
                                                                _node(
                                                                    "R1", [("M173", "rs2032624", 15026424, "A", "C"),
                                                                           ("M306", "rs1558843", 22750583, "C", "A"),
                                                                           ("P225", "rs17307070", 15590342, "G", "T")],
                                                                    description="Ancestor of R1a and R1b.",
                                                                    children=[
                                                                        _node("R1a", [("M420", "rs17250535", 23473201, "T", "A"),
                                                                                      ("M64.2", "rs2032626", 21903383, "A", "G"),
                                                                                      ("M87", "rs2032644", 21906109, "T", "C")],
                                                                              description="Eastern Europe, Central and South Asia."),
                                                                        _node(
                                                                            "R1b", [("M343", "rs9786184", 2887824, "C", "A"),
                                                                                    ("M228.1", "rs9341273", 15591445, "T", "C")],
                                                                            description="Western Europe — the most common European lineage.",
                                                                            children=[
                                                                                # M269 is R1b1a1b in data/y_phylogeny.tsv, which
                                                                                # is what `_graft_phylogeny` grafts under this leaf
                                                                                # by name. It was named R1b1a2, an older ISOGG name
                                                                                # that the table gives to V1636, so V1636's sub-tree
                                                                                # was grafted here and no M269 man resolved below M269.
                                                                                _node("R1b1a1b", [("M269", "rs9786153", 22739367, "T", "C"),
                                                                                                  ("PF6399", "rs2058276", 2668456, "C", "T")],
                                                                                      description="The dominant Western-European R1b branch."),
                                                                            ],
                                                                        ),
                                                                    ],
                                                                ),
                                                            ],
                                                        ),
                                                    ],
                                                ),
                                            ],
                                        ),
                                    ],
                                ),
                            ],
                        ),
                    ],
                ),
            ],
        ),
    ],
)


# ── Lookup tables ────────────────────────────────────────────────────────────────

class _RowBase:
    """Reference base for one Y position, taken from the row the VCF reader wrote (D8c): the stand-in for the rsID registry, which has no entry for it."""

    def __init__(self, base: str):
        self._base = base

    def get(self, _key):
        from types import SimpleNamespace
        return SimpleNamespace(ref=self._base, chrom="Y")


def _refblock_y_count(snps_df) -> int:
    """Y positions asserted hom-reference by a gVCF reference block."""
    try:
        if snps_df is None or "chrom" not in getattr(snps_df, "columns", ()):
            return 0
        is_y = snps_df["chrom"].astype(str).str.strip().str.upper().isin(("Y", "24"))
        if "source" not in snps_df.columns:
            return 0
        is_block = snps_df["source"].astype(str).str.contains(
            "refblock", case=False, na=False)
        return int((is_y & is_block).sum())
    except (AttributeError, KeyError, TypeError, ValueError):
        return 0


def _refblock_y_positions(snps_df) -> list[int]:
    """The positions of the Y rows a gVCF reference block wrote (the rows `_refblock_y_count` counts)."""
    try:
        if snps_df is None or not {"chrom", "source", "pos"} <= set(getattr(snps_df, "columns", ())):
            return []
        is_y = snps_df["chrom"].astype(str).str.strip().str.upper().isin(("Y", "24"))
        is_block = snps_df["source"].astype(str).str.contains("refblock", case=False, na=False)
        pos = pd.to_numeric(snps_df.loc[is_y & is_block, "pos"], errors="coerce").dropna()
        return [int(p) for p in pos]
    except (AttributeError, KeyError, TypeError, ValueError):
        return []


def _table_withheld(snps_df, pos_map: dict[int, str], build: str | None) -> dict | None:
    """None when the published tree's markers may be read from this file; otherwise what the file's own Y calls amount to (D8d, 2026-11-25).

    THE D8c FLOOR, APPLIED WHERE THE TABLE IS READ. The VCF reader admits the table's rows into the frame only for a file whose Y clears `core.y_reference.clears_the_floor`
    (500 table positions over 10 megabases). But this caller also reads every Y row the parser put in the frame, by position, and giving the table's 72,000 markers an address on
    GRCh37 (the lift) let those rows, which never faced the floor, vote. Found on a public woman's whole-genome VCF whose ID column carries rsIDs: 42,875 chrY records, half of them
    heterozygous, 101 readable calls at table positions in the file and 69 of them (over 9 megabases) in the frame this caller reads; the table gave her a lineage 27 levels deep from 2 derived markers with 6 contradictions, where the backbone alone had
    given "Unresolved". A woman's whole-genome file carries mis-mapped Y calls (`core.qc.sex_from_vcf` says so too), and the heterozygous share cannot tell her from a man: the same
    measure is 0.69 to 0.77 in the men of the same cohort.

    SO THE SAME FLOOR, UNCHANGED. A whole-genome frame whose readable Y calls at table positions, with its reference blocks, do not clear it reads the hand-written backbone only; the
    table's nodes are not read at all (`_lookup` with `table_ok=False`). A chip is not held to it: the floor was measured on sequencing callsets, a woman's chip has no Y calls to
    mistake, and a frame of unknown assay is read as before. Readable = a single allele (a heterozygous call on the Y is a mis-mapped read, not a genotype)."""
    from core import assay, y_reference
    if assay.assay_of(snps_df) != assay.WGS:
        return None
    called = [p for p, g in pos_map.items() if len(g) == 1] + _refblock_y_positions(snps_df)
    spoken = y_reference.spoken_positions(called, build)
    if y_reference.clears_the_floor(spoken):
        return None
    return {"positions": len(spoken), "megabases": len({p // 1_000_000 for p in spoken}),
            "minimum_positions": y_reference.MIN_POSITIONS, "minimum_megabases": y_reference.MIN_MEGABASES}


def _withheld_sentence(w: dict) -> str:
    """Why the published tree was not read, in words, from `_table_withheld`'s counts."""
    return (f"the Y calls that reached this analysis at the published tree's positions number {w['positions']:,}, over {w['megabases']} megabase{'s' if w['megabases'] != 1 else ''}, "
            f"and a call may rest on them only where there are {w['minimum_positions']:,} over {w['minimum_megabases']}. A whole-genome file can carry Y calls that are not a Y chromosome "
            "(mis-mapped reads), so only the hand-written backbone was read")


def _build_lookup(snps_df: pd.DataFrame) -> tuple[dict[str, str], dict[int, str]]:
    """
    Build two lookup tables from the parsed DataFrame:
      rsid_map  : rsid (str) → genotype (str, upper-case)
      pos_map   : chr-Y integer position → genotype
    Handles both hemizygous single-char ('A') and doubled ('AA') genotypes.
    Filters to chromosome Y rows only.
    """
    rsid_map: dict[str, str] = {}
    pos_map: dict[int, str] = {}

    def _is_y(chrom_val) -> bool:
        return str(chrom_val).strip().upper() in ("Y", "24")

    chrom_col = "chrom" if "chrom" in snps_df.columns else None

    for rsid_raw, row in snps_df.iterrows():
        if chrom_col and not _is_y(row[chrom_col]):
            continue

        raw_gt = row.get("genotype", "")
        if raw_gt is None or str(raw_gt).strip() == "" or str(raw_gt).lower() in ("none", "nan"):
            raw_gt = row.get("y_call", "")             # a Y-tree row written by the VCF reader (D8c) keeps its call here, out of the generic genotype column
        gt = ("" if raw_gt is None else str(raw_gt)).strip().upper()
        # A reference-block row carries genotype=None. `str(None)` is "NONE",
        # which passed the old sentinel list, was stored as a genotype, and
        # made `_lookup` read its first character as the allele "N" -- voting
        # neither derived nor ancestral and not even recording the marker as
        # unresolved. The marker vanished silently, and because the rsID was
        # present the reference-block fallback never ran. Accept only real
        # alleles; everything else is absence, which the block resolver in
        # `_lookup` is there to answer.
        if not gt or set(gt) - set("ACGT"):
            continue

        if len(gt) == 2 and gt[0] == gt[1]:
            gt = gt[0]

        # A HETEROZYGOUS CALL IS NOT A Y GENOTYPE (E-254, 2026-11-25). A man has one Y, so a call of two different bases is a read that mapped to the Y from somewhere else (D8c's reader drops
        # these records for the same reason), and `_lookup` would have voted with its first character, the reference base of a VCF-ordered `0/1`: a tie at a co-defining marker is enough to
        # leave a node unconfirmed. A longer string is not a single-base call either. In seven public PGP whole-genome VCFs half to three quarters of the chrY records are heterozygous.
        if len(gt) != 1:
            continue

        rsid_str = str(rsid_raw).strip()
        rsid_map[rsid_str] = gt

        pos = row.get("pos", None)
        if pos is not None:
            with contextlib.suppress(ValueError, TypeError):
                pos_map[int(pos)] = gt

    return rsid_map, pos_map


# ── Node lookup (multi-marker majority vote) ────────────────────────────────────

def _coord_lookup(rsid: str):
    """GRCh38 placement from the canonical registry, or None.

    Imported lazily so this module keeps working if the registry file is
    absent -- a missing coordinate degrades to the old behavior rather than
    raising during a run.
    """
    try:
        from core.rsid_coordinates import lookup
        return lookup(rsid)
    except (ImportError, OSError, ValueError, csv.Error):
        return None


def reference_base(rsid: str) -> str:
    """The GRCh38 REFERENCE base at a marker, from dbSNP. Never guessed.

    HOM-REF IS NOT AUTOMATICALLY ANCESTRAL. The ancestral allele of a Y
    marker usually equals the reference base and does not always: the
    orientation has to be resolved against the assembly rather than assumed,
    or a reference-matching genotype gets scored as ancestral at a site
    where the reference carries the derived allele.
    """
    c = _coord_lookup(rsid)
    return (c.ref or "").upper() if c is not None else ""


def _has_position(marker: tuple, build: str | None) -> bool:
    """Whether a marker has an address in the file's build: its stored GRCh37 position (a lifted one for the table's markers) on GRCh37, a GRCh38 position on GRCh38."""
    name, _rsid, pos, _anc, _der = marker
    if (build or "").strip().lower() == "grch37":
        return bool(pos)
    try:
        from core.y_coordinates import grch38_for
        from core.y_phylogeny import grch38_positions
        return grch38_for(name) is not None or name in grch38_positions()
    except Exception as exc:
        logger.warning("looking up the GRCh38 position of Y marker %s failed (%s: %s); it is counted as having none", name, type(exc).__name__, exc)
        return False


def _lookup(node: dict, rsid_map: dict, pos_map: dict,
            refblock=None, build: str | None = None, table_ok: bool = True) -> tuple[str, int, int, list[str]]:
    """
    Vote across all of a node's defining markers.

    Returns (status, n_derived, n_ancestral, evidence, unaddressable):
      status ∈ {'derived', 'ancestral', 'conflict', 'not_found'}
      evidence : human-readable per-marker calls, e.g. ['M89:T✓', 'P135:C–']

    Strand-ambiguous markers (ancestral/derived a complementary pair) are skipped
    because the observed base cannot be oriented.

    `table_ok=False` (D8d, `_table_withheld`) leaves every node of the published tree unread: such a node is `not_found` and its markers are returned as unaddressable, so a walk that
    stops above it says its lineage may run deeper. The hand-written backbone is read as always.

    POSITIONS ARE READ ONLY IN THE FILE'S OWN BUILD. `build` is the frame's
    `attrs["build"]`. On a GRCh37 file no GRCh38 position is looked up, and on
    a GRCh38 file the stored GRCh37 one is not: a position from the other
    build names an unrelated site that happens to share the number. Measured
    on public GRCh37 whole-genome files (about 45,000 chrY calls each), 4 to 7
    calls per file sat on a GRCh38 position of the M269 sub-tree, and the walk
    follows one derived vote down through unread levels. Without a known build
    (missing, "unknown" or "mixed") both are tried, as before.
    """
    build = (build or "").strip().lower()
    n_der = n_anc = 0
    evidence: list[str] = []
    unresolved: list[str] = []
    unaddressable: list[str] = []

    if not table_ok and node.get("haplogroup") not in _BACKBONE_CLADES:
        # the markers the lookup would have tried and could not read: a strand-ambiguous one is skipped before anything is counted, as below
        return "not_found", 0, 0, [], [m[0] for m in node.get("markers", []) if _comp(m[3].upper()) != m[4].upper()]

    for marker in node.get("markers", []):
        name, rsid, pos, anc, der = marker
        anc = anc.upper()
        der = der.upper()
        if _comp(anc) == der:        # strand-ambiguous → uninformative
            continue

        gt = ""
        provenance = ""
        if rsid:
            gt = rsid_map.get(rsid, "")
            provenance = "explicit_rsid" if gt else ""

        # GRCh38 COORDINATE, NOT THE STORED GRCh37 ONE.
        #
        # `pos` in this table is GRCh37 (module docstring). dbSNP places
        # rs2032595 at Y:14813991 on GRCh37 and Y:12702062 on GRCh38 -- the
        # stored number IS the GRCh37 one, so every position lookup against a
        # GRCh38 callset missed. The old `pos_map.get(int(pos))` is kept only
        # as a GRCh37 fallback for genuine GRCh37 callsets.
        grch38_pos = None
        if rsid and build != "grch37":
            coord = _coord_lookup(rsid)
            if coord is not None:
                grch38_pos = int(coord.pos)
        if grch38_pos is None and build != "grch37":
            # NO RSID, SO NO CANONICAL REGISTRY ENTRY. These markers had only
            # their stored GRCh37 position and were unaddressable on a GRCh38
            # callset -- which is what stopped the T walk at T1a. The table
            # read here holds this project's own GRCh37 coordinates lifted
            # through Ensembl's public assembly-mapping endpoint.
            try:
                from core.y_coordinates import grch38_for
                grch38_pos = grch38_for(name)
            except Exception as exc:
                logger.warning("looking up the GRCh38 position of Y marker %s failed (%s: %s); "
                               "the Y tree's own position is tried next", name, type(exc).__name__, exc)
                grch38_pos = None
        if grch38_pos is None and build != "grch37":
            try:
                from core.y_phylogeny import grch38_positions
                grch38_pos = grch38_positions().get(name)
            except Exception as exc:
                logger.warning("looking up the GRCh38 position of Y marker %s in the Y tree failed (%s: %s); "
                               "only its stored GRCh37 position is tried", name, type(exc).__name__, exc)
                grch38_pos = None
        if not gt and grch38_pos is not None:
            gt = pos_map.get(grch38_pos, "")
            provenance = "grch38_position" if gt else ""

        if not gt and pos and build != "grch38":
            gt = pos_map.get(int(pos), "")
            provenance = "grch37_position" if gt else ""

        # THE ANCESTRAL VOTE. A marker in its ancestral state matches the
        # reference, so a block-compressed WGS VCF emits no explicit row for
        # it and the old code did `continue` -- silently deleting exactly the
        # evidence that RULES A BRANCH OUT. Measured: ancestral votes across
        # the whole tree dropped from non-zero to zero under WGS semantics,
        # and the walk descended on one-sided evidence.
        #
        # A callable reference block over the marker's GRCh38 position is
        # positive evidence of the reference allele.
        if not gt and refblock is not None:
            # Ungated from `rsid` (D8c): a marker addressable by GRCh38 position is
            # equally entitled to reference-block evidence, and gating this on
            # an rsID removed the ancestral vote for every rsID-less marker. The
            # VCF reader keys such a position `Y:<GRCh38 position>` (core/y_reference)
            # and writes the reference base on the row, so the vote is read by that key.
            # On a GRCh37 file no GRCh38 position is looked up (above); its key is the lifted GRCh37 position (below).
            # On a GRCh37 file the key is the marker's GRCh37 position (D8d): the table's markers have one where their position lifted. A marker with an rsID is tried by it first and then by
            # position, because on GRCh37 a block over a curated Y marker is recorded under the position key (the curated row there is match-only and carries the GRCh38 base).
            keys = [k for k in (rsid, y_key(grch38_pos) if grch38_pos is not None else "", y_key(int(pos)) if pos and build == "grch37" else "") if k]
            base = next((b for b in (refblock(k) for k in keys) if b), None)
            if base:
                gt = base
                provenance = "reference_block"

        if not gt:
            # WHY THIS MARKER COULD NOT BE READ. A marker with no rsID has
            # only ONE lookup path -- its stored position -- and that position
            # is GRCh37 (see the module docstring). Against a GRCh38 callset it
            # can never match, and no reference-block fallback exists for it
            # either, because that fallback is keyed on rsID. Such a marker is
            # not "absent from the data"; it is unaddressable by this table.
            unresolved.append(name)
            if not rsid:
                unaddressable.append(name)
            continue

        g = gt[0]
        if g == der or g == _comp(der):
            n_der += 1
            evidence.append(f"{name}:{g}✓")
        elif g == anc or g == _comp(anc):
            n_anc += 1
            evidence.append(f"{name}:{g}–")

    if n_der and n_der > n_anc:
        status = "derived"
    elif n_anc and n_anc > n_der:
        status = "ancestral"
    elif n_der and n_anc:
        status = "conflict"          # equal split — treat as a gap, do not assert
    else:
        status = "not_found"
    return status, n_der, n_anc, evidence, unaddressable


# ── Tree walker ────────────────────────────────────────────────────────────────

#: §12 vocabulary. A node is POSITIVELY SUPPORTED only when a defining marker
#: was read and carried the derived allele. Everything else is some flavor of
#: "not excluded", which is not the same claim and must never be rendered as
#: though it were: a branch with no readable marker has not been confirmed,
#: it has merely failed to be ruled out.
SUPPORT_DERIVED = "positively_supported"
"""A defining marker was read and is derived. The branch is confirmed."""

SUPPORT_EXCLUDED = "excluded"
"""A defining marker was read and is ancestral. The branch is ruled OUT."""

SUPPORT_CONTRADICTED = "contradicted"
"""Defining markers disagree. No claim may be made in either direction."""

SUPPORT_NOT_EXCLUDED = "not_excluded"
"""No defining marker could be read. The branch is neither confirmed nor
ruled out, and the walker may only pass THROUGH it toward a descendant that
is positively supported -- never terminate on it."""

_SUPPORT = {
    "derived": SUPPORT_DERIVED,
    "ancestral": SUPPORT_EXCLUDED,
    "conflict": SUPPORT_CONTRADICTED,
    "not_found": SUPPORT_NOT_EXCLUDED,
}


def _make_entry(node: dict, status: str, n_der: int, n_anc: int, evidence: list[str]) -> dict:
    return {
        "support": _SUPPORT.get(status, SUPPORT_NOT_EXCLUDED),
        "n_unresolved_markers": max(0, len(node.get("markers", [])) - n_der - n_anc),
        "haplogroup": node["haplogroup"],
        "snp_name": node["snp_name"],
        "rsids": node.get("rsids", []),
        "pos": node.get("pos"),
        "description": node.get("description", ""),
        "migration": node.get("migration", ""),
        "further": node.get("further", ""),
        "children": node.get("children", []),
        "snp_status": "confirmed" if status == "derived" else "chip_gap",
        "found_genotype": ", ".join(evidence) if evidence else "–",
        "n_derived": n_der,
        "n_ancestral": n_anc,
        # markers the overlay withholds at this node (E-258, E-260: known-wrong votes); counted for the page, never voted (HV-53)
        "n_withheld": len(node.get("withheld_markers") or []),
        "withheld_markers": list(node.get("withheld_markers") or []),
        "contradiction": [],
    }


def _walk(node: dict, rsid_map: dict, pos_map: dict, prefix: list[dict], depth: int,
          refblock=None, build: str | None = None, table_ok: bool = True):
    """
    Recursive walk. Returns (path, status) or None if this node is ruled out
    (ancestral). Never descends past a node unless a downstream marker is
    genuinely confirmed, so the reported lineage cannot run deeper than the data.
    """
    # The published phylogeny runs past thirty levels on some
    # branches (J1a2a1a2d2b2b2c4... is 35 characters of clade name),
    # so a guard set at 30 truncated real lineages.
    if depth > 60:
        return prefix, "max_depth"

    status, n_der, n_anc, evidence, unaddressable = _lookup(
        node, rsid_map, pos_map, refblock, build, table_ok)
    if status == "ancestral":
        return None                                  # branch excluded

    entry = _make_entry(node, status, n_der, n_anc, evidence)
    path = [*prefix, entry]
    children = node.get("children", [])

    if not children:
        return path, ("resolved" if status == "derived" else "chip_gap")

    # WHY A STOP HAPPENED MATTERS. Terminating on a node whose CHILDREN could
    # not be addressed is not the same claim as terminating on a leaf. The
    # first says "the lineage may well continue and we could not read it";
    # the second says "the tree ends here". Reporting both as `resolved` is
    # what made an under-resolved WGS call look like it contradicted a deeper
    # array call, when in fact it never excluded it.
    unreadable_children: list[str] = []
    untested_children: list[str] = []
    for child in children:
        _cs, _cd, _ca, _cev, cun = _lookup(child, rsid_map, pos_map, refblock, build, table_ok)
        # AGAINST THE MARKERS THE LOOKUP COULD HAVE READ, not against all of them (D1c, ledger E-252). The lookup skips a
        # strand-ambiguous marker (A/T, C/G) before it counts anything, so comparing with every marker meant a child with even
        # one such marker was never unreadable, and a call that stopped above a clade nothing could read was labeled resolved.
        n_orientable = sum(1 for m in child.get("markers", []) if _comp(m[3].upper()) != m[4].upper())
        if cun and len(cun) == n_orientable:
            unreadable_children.append(child["haplogroup"])
        elif n_orientable and _cs in ("not_found", "conflict"):
            # A CHILD THE FILE DID NOT SETTLE (E-253, decided 2026-11-27 under the project's approval). Its markers could be read here and none was found, or
            # the ones found disagree: the lineage is neither excluded from it nor confirmed in it. A stop above such a child is not a statement that the
            # tree ends here, and "R1 (resolved, 1 confirmed marker)" with R1a and R1b untested read as a final answer. Only children read ANCESTRAL
            # (excluded) let a stop be called resolved. A child defined only by strand-ambiguous markers has nothing the lookup can read in any build:
            # it is left to `y_phylogeny.unorientable_clades`, as before.
            untested_children.append(child["haplogroup"])
    entry["unaddressable_children"] = unreadable_children
    entry["untested_children"] = untested_children

    confirmed: list[tuple[dict, int]] = []
    gaps: list[dict] = []
    for child in children:
        cs, cder, _canc, _ev, _cun = _lookup(child, rsid_map, pos_map, refblock, build, table_ok)
        if cs == "derived":
            confirmed.append((child, cder))
        elif cs in ("not_found", "conflict"):
            gaps.append(child)
        # ancestral children are excluded

    _stop = "under_resolved" if (unreadable_children or untested_children) else "resolved"

    if confirmed:
        confirmed.sort(key=lambda x: -x[1])
        if len(confirmed) > 1:
            # Biologically impossible: a man belongs to ONE lineage. Flag it.
            entry["contradiction"] = [c["haplogroup"] for c, _ in confirmed]
        res = _walk(confirmed[0][0], rsid_map, pos_map, path, depth + 1, refblock, build, table_ok)
        if res is None:
            return path, (_stop if status == "derived" else "chip_gap")
        return res

    # Only chip-gap children: descend only toward a confirmed descendant.
    best = None
    best_confirmed = 0
    branches_with_support: list[str] = []
    for child in gaps:
        res = _walk(child, rsid_map, pos_map, path, depth + 1, refblock, build, table_ok)
        if res is None:
            continue
        rpath, _rstatus = res
        # count confirmations strictly BELOW the current node
        below = sum(1 for n in rpath[len(path):] if n["snp_status"] == "confirmed")
        if below > 0:
            branches_with_support.append(child["haplogroup"])
        if below > best_confirmed:
            best_confirmed = below
            best = res
    if best and best_confirmed > 0:
        if len(branches_with_support) > 1:
            # Confirmed markers in two mutually-exclusive branches — impossible.
            entry["contradiction"] = sorted(set(branches_with_support))
        return best

    return path, (_stop if status == "derived" else "chip_gap")


# ── Public API ─────────────────────────────────────────────────────────────────

def _empty(status: str, y_count: int, message: str, **extra) -> dict:
    base = {
        "status": status,
        "confidence": "none",
        "y_snp_count": y_count,
        "haplogroup_path": "Unknown",
        "terminal_haplogroup": "Unknown",
        "terminal_description": "",
        "terminal_migration": None,
        "path": [],
        "chip_gaps": [],
        "not_tested_branches": [],
        "further_testing": "",
        "message": message,
    }
    base.update(extra)
    return base


def analyze_y_haplogroup(snps_df: pd.DataFrame) -> "YResult":
    """
    Analyze Y-chromosome SNPs and return a result dict. The terminal haplogroup
    reported is always the DEEPEST CONFIRMED node — markers that are merely
    inferred across chip gaps never drive the call.
    """
    rsid_map, pos_map = _build_lookup(snps_df)
    # The frame's coordinate build, so `_lookup` never reads a position from the other build.
    build = str((getattr(snps_df, "attrs", None) or {}).get("build") or "").strip().lower()

    # HOW MANY Y LOCI DID THIS FILE ACTUALLY SPEAK ABOUT.
    # This used to be `len(rsid_map)`, i.e. the count of explicit Y genotype
    # strings. On a block-compressed callset nearly every Y marker is
    # hom-reference and therefore silent, so a fully sequenced Y chromosome
    # counted as one or two loci and tripped the "insufficient Y data" guard
    # below. A reference block is a positive statement about a position and
    # has to count as one.
    y_count = len(rsid_map) + _refblock_y_count(snps_df)

    # A Y THAT IS NOT WORTH READING (D8d): the published tree's markers are left unread, the backbone is read as before.
    withheld = _table_withheld(snps_df, pos_map, build)
    table_ok = withheld is None

    # THE LAST HOP. `_lookup` has been able to read reference-block evidence
    # for a while, but nothing ever handed it a resolver, so the ancestral
    # votes it was written to recover stayed at zero on WGS input. An
    # ancestral marker matches the reference, so a block-compressed callset
    # emits no row for it -- and ancestral votes are what RULE BRANCHES OUT.
    # Without them the walk descends on one-sided derived evidence and
    # invents depth.
    def _refblock(rsid: str) -> str | None:
        if not rsid:
            return None
        try:
            from core.locus_resolution import REFERENCE_BLOCK_HOM_REF, resolve_locus
            if is_y_key(rsid):
                # A Y position with no rsID (D8c): only a row the VCF reader wrote counts, so a
                # chip, a variant-only callset or a file without Y blocks reaches no resolver at
                # all and no callable-region mask is consulted for it. The reference base is the
                # one written on the row; the resolver still applies its depth floor and its
                # span check.
                # No row means no vote, never an ancestral claim: the position is unread, not absent.
                try:
                    row = snps_df.loc[rsid]
                except (AttributeError, KeyError):
                    return None
                if getattr(row, "ndim", 1) > 1:                   # a duplicated key: the first row
                    row = row.iloc[0]
                base = str(row.get("ref_base") or "").strip().upper()
                if base not in ("A", "C", "G", "T"):
                    return None
                obs = resolve_locus(snps_df, rsid, registry=_RowBase(base))
            else:
                obs = resolve_locus(snps_df, rsid)
            if obs.state == REFERENCE_BLOCK_HOM_REF and obs.ref:
                return obs.ref.upper()
        except Exception as exc:
            logger.warning("reading the reference block at Y marker %s failed (%s: %s); "
                           "it gives no ancestral vote", rsid, type(exc).__name__, exc)
        return None

    if y_count == 0:
        return _empty(
            "no_y_data", 0,
            "No Y-chromosome SNPs found in this file. Possible reasons: the person is "
            "female, the chip does not genotype Y markers, or Y-SNPs are stored under "
            "an unrecognized chromosome label.",
        )

    if y_count < 10:
        return _empty(
            "insufficient_y_data", y_count,
            f"Insufficient Y-chromosome SNPs ({y_count} found, minimum 10 required) "
            "to make a reliable haplogroup call.",
            haplogroup_path="Insufficient Y-chromosome SNPs",
            terminal_haplogroup="Insufficient Y-chromosome SNPs",
        )

    res = _walk(HAPLOGROUP_TREE, rsid_map, pos_map, [], 0, _refblock, build, table_ok)

    if res is None:
        # Root (CT) is ancestral → haplogroup A or B (pre-CT), or no usable markers.
        return _empty(
            "pre_ct", y_count,
            "Y-chromosome does not carry the CT (M168) derived allele — the lineage "
            "appears to belong to haplogroup A or B, the deepest branches of the human "
            "Y tree. Specialist testing is needed to confirm and place it.",
            haplogroup_path="A or B (pre-CT)",
            terminal_haplogroup="A or B",
            further_testing="Contact a Y-chromosome phylogenetics specialist or FTDNA.",
        )

    full_path, walk_status = res

    confirmed_idx = [i for i, n in enumerate(full_path) if n["snp_status"] == "confirmed"]
    if not confirmed_idx:
        # No marker confirmed anywhere — cannot assert anything beyond the root.
        gap_names = [n["snp_name"] for n in full_path]
        return _empty(
            "partial", y_count,
            "Could not confirm any haplogroup-defining marker on this chip."
            + (f" The published tree was not read: {_withheld_sentence(withheld)}." if withheld else ""),
            haplogroup_path="Unresolved (defining markers not on chip)",
            chip_gaps=gap_names,
            further_testing=HAPLOGROUP_TREE.get("further", ""),
            # the report's Y section shows `confidence_note` under the badge and does not show `message`: the reason belongs where the reader looks
            **({"table_withheld": withheld, "confidence_note": f"The published tree was not read: {_withheld_sentence(withheld)}."} if withheld else {}),
        )

    # Terminal = deepest CONFIRMED node. Trailing inferred guesses are dropped.
    deepest = confirmed_idx[-1]
    path = full_path[: deepest + 1]
    terminal = path[-1]

    confirmed_count = sum(1 for n in path if n["snp_status"] == "confirmed")
    inferred = [n["snp_name"] for n in path if n["snp_status"] == "chip_gap"]
    contradictions = [c for n in path for c in n.get("contradiction", [])]

    # Untested branches immediately below the terminal node. Read with the same resolver as the walk (E-253): without it a child the file's reference
    # blocks showed ancestral was listed here as "not tested" while the walk had excluded it.
    not_tested: list[dict] = []
    for child in terminal.get("children", []):
        cs, _d, _a, _ev, _un = _lookup(child, rsid_map, pos_map, _refblock, build, table_ok)
        if cs in ("not_found", "conflict"):
            not_tested.append({
                "haplogroup": child["haplogroup"],
                "snp_name": child["snp_name"],
                "description": child.get("description", ""),
                "further": child.get("further", ""),
            })

    is_leaf = not terminal.get("children")
    # A WALK THAT STOPPED ON UNREADABLE OR UNTESTED CHILDREN IS NOT RESOLVED.
    # `under_resolved` means the terminal node has descendants whose defining
    # markers this table cannot address at all, or that the file did not settle
    # (E-253: `not_tested_branches`) -- so the true lineage may run deeper and
    # nothing here excludes it. `resolved` is a leaf, or a node whose every
    # child was read ancestral.
    under_resolved = (walk_status == "under_resolved") and not is_leaf
    resolved = is_leaf or (walk_status == "resolved")

    unaddressable_below = terminal.get("unaddressable_children") or []
    untested_below = terminal.get("untested_children") or []

    # ONE MARKER THROUGH UNREAD LEVELS (decided by the coordinator on the project's delegation, 2026-11-23: label the
    # evidence, do not hide the call). Gap descent follows a confirmed descendant however many unread levels lie
    # above it, so a single derived marker can carry the call far deeper than anything else that was read. The call
    # is kept and labeled low, and says why.
    previous = confirmed_idx[-2] if len(confirmed_idx) > 1 else None
    unread_between = deepest - previous - 1 if previous is not None else 0
    one_marker = int(terminal.get("n_derived") or 0) == 1 and unread_between > 0

    if contradictions or one_marker:
        confidence = "low"
    elif under_resolved:
        # The assignment is sound as far as it goes; the DEPTH is not.
        confidence = "moderate" if confirmed_count >= 3 else "low"
    elif confirmed_count >= 3:
        confidence = "high"
    elif confirmed_count >= 2:
        confidence = "moderate"
    else:
        confidence = "low"

    confidence_note = (
        f"{confirmed_count} of {len(path)} markers on the assigned path confirmed "
        f"(derived by majority vote of co-defining SNPs); the remainder inferred across "
        f"chip gaps. {y_count:,} Y-SNPs typed total."
    )
    if contradictions:
        confidence_note += (
            "  WARNING: conflicting derived calls were seen for branches that are "
            f"mutually exclusive ({', '.join(sorted(set(contradictions)))}) — the "
            "underlying genotypes or marker definitions may be unreliable here."
        )
    confidence_label = confidence
    if one_marker:
        confidence_label = (f"low: one derived marker, reached through {unread_between} unread "
                            f"level{'s' if unread_between != 1 else ''}")
        confidence_note += (
            f"  ONE MARKER: {terminal['haplogroup']} rests on a single derived marker "
            f"({terminal.get('found_genotype', '').split(':')[0] or terminal['snp_name']}), reached through "
            f"{unread_between} unread level{'s' if unread_between != 1 else ''} below "
            f"{path[previous]['haplogroup']}; nothing else that was read supports that depth. One miscalled or "
            "coincidental position would put the call here, so it is shown labeled rather than hidden.")
    if under_resolved:
        # WHICH KIND OF MARKER STOPPED THE WALK. The hand-written backbone's
        # rsID-less markers carry a GRCh37 position; the grafted table's carry
        # only a GRCh38 one (their GRCh37 slot is 0), so the GRCh37 sentence
        # below is false for them. They can be read wherever a call at that
        # GRCh38 position reaches this analysis, and none did. WHAT REACHED
        # IT, NOT WHAT THE FILE HOLDS: a whole-genome VCF has a record at
        # every one of those positions, but the VCF reader passes on only the
        # positions of its curated registry (found on a public whole-genome
        # gVCF, 2026-11-23), so the note must not say the file has no call.
        below = [c for c in terminal.get("children", [])
                 if c["haplogroup"] in unaddressable_below]
        # ADDRESSED IN THE FILE'S BUILD (D8d). The table's markers have a GRCh38 position and, where it lifted, a GRCh37 one
        # (`core.y_phylogeny.grch37_lift`); the backbone's rsID-less markers have a GRCh37 position and, for seven, a GRCh38 one.
        # A marker that has an address in the file's build was left unread because no call at that address reached this
        # analysis; one that has none cannot be read from this build at all. The note says which.
        addressed = bool(below) and all(
            _has_position(m, build) for c in below for m in c.get("markers", []))
        other_build = "GRCh37" if build == "grch38" else "GRCh38"
        label = {"grch37": "GRCh37 ", "grch38": "GRCh38 "}.get((build or "").strip().lower(), "")
        why = (f" whose defining markers carry no rsID, and no call at any of their {label}positions reached this "
               "analysis, so they cannot be read here. This is a limit of what was read, not evidence that the "
               "lineage ends here"
               if addressed else
               (" whose defining markers carry no rsID and only a GRCh38 position, and this file is on GRCh37, "
                "so they cannot be read from it. This is a limit of what was read, not evidence that the "
                "lineage ends here")
               if build == "grch37" else
               (f" whose defining markers carry no rsID and only a {other_build} position, "
                "so they cannot be addressed against a GRCh38 callset at any depth "
                "of coverage. This is a limitation of the marker table, not evidence "
                "that the lineage ends here"))
        if withheld:
            # THE PUBLISHED TREE WAS NOT READ AT ALL (D8d), whatever its markers' addresses.
            why = f" that were not read: {_withheld_sentence(withheld)}. This is a limit of what was read, not evidence that the lineage ends here"
        if unaddressable_below or withheld:
            confidence_note += (
                f"  DEPTH LIMIT: {terminal['haplogroup']} has "
                f"{'descendant branches' if (withheld or not unaddressable_below) else ', '.join(unaddressable_below)}"
                f"{why} — a deeper subclade is neither confirmed nor excluded."
            )
        if untested_below and not withheld:
            # E-253: children the file did not settle. Their markers can be read here; none was found, or the ones found disagree.
            confidence_note += (
                f"  {'ALSO: ' if unaddressable_below else 'DEPTH LIMIT: '}{terminal['haplogroup']} has {', '.join(untested_below)}, which this file did not settle "
                "(none of their defining markers was read, or the ones read disagree)"
                + ("." if unaddressable_below else " — a deeper subclade is neither confirmed nor excluded."))
    elif withheld:
        confidence_note += f"  PUBLISHED TREE NOT READ: {_withheld_sentence(withheld)}."

    result: YResult = {
        "status": ("under_resolved" if under_resolved
                   else "resolved" if resolved else "partial"),
        "under_resolved": under_resolved,
        "unaddressable_descendants": unaddressable_below,
        "confidence": confidence,
        "confidence_label": confidence_label,
        "confidence_note": confidence_note,
        "y_snp_count": y_count,
        "n_markers_confirmed": confirmed_count,
        "n_markers_on_path": len(path),
        "haplogroup_path": " > ".join(n["haplogroup"] for n in path),
        "terminal_haplogroup": terminal["haplogroup"],
        "terminal_description": terminal.get("description", ""),
        "terminal_migration": terminal.get("migration", ""),
        "path": path,
        "chip_gaps": inferred,
        "not_tested_branches": not_tested,
        "contradictions": sorted(set(contradictions)),
        "further_testing": terminal.get("further", "") or HAPLOGROUP_TREE.get("further", ""),
        "message": (
            f"Y-DNA: {terminal['haplogroup']} "
            f"({'resolved' if resolved else 'partial — chip gaps'}, "
            f"{confirmed_count} confirmed marker{'s' if confirmed_count != 1 else ''})"
        ),
    }
    if withheld:
        result["table_withheld"] = withheld
    return result


_E_EVIDENCE = (
    "M66, M155 and M156 read ancestral, by reference blocks of depth 8 or more, in both public E men checked (HG01882 E1a2a1b1a, and HG01885 E1b1a1a1a2a1a3a1c, where M155 could not be read), and the 1000 Genomes phase 3 chrY genotypes have "
    "no variant record at their GRCh37 positions. A vote that defines E is derived in every E man. None is in the published table, whose E marker is M96. With them E men stopped at CT on GRCh38. The wider check (docs/evidence/Y-BACKBONE-WIDE-CHECK.md) finds no public E man it reads, in the phase 3 call set or in whole-genome VCFs, derived at the coordinate the caller reads for any of the three (E-258)")

#: Backbone markers whose vote is withheld, with the evidence (D8, 2026-11-23; decided by the coordinator on the
#: project delegation). In code rather than in the overlay because the backbone ships in every build, the commercial
#: one included, and the overlay does not. The markers stay in the backbone literal above, so the tools that audit its
#: coordinates still see them.
_BACKBONE_EXCLUDED: dict[tuple[str, str], str] = {
    ("R1b", "M228.1"): (
        "the GRCh38 reference Y (Ensembl release 112) reads it ancestral, though its donor is R1b: derived at every "
        "table marker from R to L151, and at M207, 9.5 kb away (python -m tools.research.y_reference_donor). With "
        "M343 derived and M228.1 ancestral, the R1b vote split 1:1, so an R1b man off the M269 line was reported at R1. "
        "The table files it at P312, where the same donor also reads it ancestral, so no placement is established"),
    ("I", "M161"): (
        "the table places M161 at I2a1a1a1a1a1a1e6a5 and this backbone at I. Nothing on this machine says which is "
        "right, and a marker at two levels votes twice, so it is withheld at both. I keeps M170"),
    # THREE NODES THAT EXCLUDED THEIR OWN MEN (E-258, 2026-11-26). Read on each of 18 public men's GRCh38 gVCFs through the real reader (`docs/evidence/Y-GRCH37-LIFT.md` has the table): a marker that defines a
    # clade is derived in every man of it, and these read ANCESTRAL, by reference blocks of depth 8 or more, in men whose lineage is under the node. A node that reads ancestral excludes its branch, so on a
    # whole-genome file the E men stopped at CT, the J man at IJ, and the O men at K2 (until M1530, the node's other marker, became readable and tied M297). Withheld, the node reads from what remains.
    ("E", "M66"): _E_EVIDENCE,
    ("E", "M155"): _E_EVIDENCE,
    ("E", "M156"): _E_EVIDENCE,
    ("J", "M280"): (
        "M280 reads ancestral, by reference blocks, in the J2a2 man HG01589 where M304, the node's other defining marker, reads derived; a vote that defines J is derived in every J man, and no public J man of the wider check (docs/evidence/Y-BACKBONE-WIDE-CHECK.md) is derived at this coordinate (E-258)"),
    ("J", "M289"): (
        "M289 reads ancestral, by reference blocks, in the J2a2 man HG01589 where M304, the node's other defining marker, reads derived; a vote that defines J is derived in every J man, and no public J man of the wider check (docs/evidence/Y-BACKBONE-WIDE-CHECK.md) is derived at this coordinate (E-258)"),
    ("O", "M297"): (
        "M297 reads ancestral in all three public O men checked (HG00403 O2a1b1a1a1a1f2b, HG00406 O1b1a2c, HG00409 O2a2b1a1a1a1a) where M1530, the node's other marker, reads derived (the table's CTS874 sits at its "
        "GRCh38 position); a vote that defines O is derived in every O man, and no public O man of the wider check (docs/evidence/Y-BACKBONE-WIDE-CHECK.md) is derived at this coordinate (E-258)"),
    # FIVE MORE VOTES THAT READ ANCESTRAL IN THE MEN OF THEIR OWN NODE (E-260, 2026-11-26), found by D27's scan of every backbone marker in the men the published 1000 Genomes table puts under its node
    # (`docs/evidence/Y-VS-PUBLISHED.md`): a marker that defines a node is derived in every man under it, and these are derived in none. R1a's two stopped all 84 published R1a men at R1 (a vote of one derived, M420, against one ancestral, M64.2,
    # excluded the branch), which D27 measured as the largest defect of the caller. The nodes keep their other markers (R1a M420, IJ P127 and P129, NO M2313, T PF5597 and M272).
    ("R1a", "M64.2"): (
        "M64.2 reads ancestral in all 58 men the published 1000 Genomes table puts under R1a whose published SNP the tree can place, where M420 reads derived, and dbSNP places its rsID at this coordinate: it does not define R1a, "
        "and a vote that defines R1a is derived in every R1a man. With it, every one of the 84 published R1a men was called R1 on GRCh37 (E-260)"),
    ("R1a", "M87"): (
        "M87 has no record in the 1000 Genomes phase 3 call set, so each of the 58 men under R1a reads the reference base, which is the ancestral one, where M420 reads derived, and dbSNP places its rsID at this coordinate: it does not define R1a (E-260)"),
    ("IJ", "P123"): (
        "P123 has no record in the 1000 Genomes phase 3 call set, so each of the 104 men under IJ reads the reference base, which is the ancestral one, where P127 and P129 read derived, and dbSNP places its rsID at this coordinate: "
        "a vote that defines IJ is derived in every IJ man (E-260)"),
    ("NO", "CTS11667"): (
        "CTS11667 has no record in the 1000 Genomes phase 3 call set, so each of the 178 men under NO reads the reference base, which is the ancestral one, where M2313 reads derived; the coordinate has no rsID and no second source, "
        "so a wrong coordinate is not excluded; a vote that defines NO is derived in every N and O man (E-260)"),
    ("T", "M320"): (
        "M320 has no record in the 1000 Genomes phase 3 call set, so each of the 4 men under T reads the reference base, which is the ancestral one, where PF5597 and M272 read derived, and dbSNP places its rsID at this coordinate; "
        "four men are few, and the vote is withheld for the same reason as the others (E-260)"),
}


def _iter_nodes(node: dict):
    stack = [node]
    while stack:
        n = stack.pop()
        yield n
        stack.extend(n.get("children") or [])


def _add_routes(tree: dict, routes, by_clade: dict) -> None:
    """Hang each routed table clade under its backbone parent, as a leaf the graft then extends. A route whose parent
    is not in the backbone, whose clade is already in the tree, or whose clade has no markers is skipped: no route is
    invented."""
    index = {n["haplogroup"]: n for n in _iter_nodes(tree)}
    for parent, clade, _why in routes:
        node = index.get(parent)
        if node is None or clade in index or not by_clade.get(clade):
            continue
        child = _node(clade, list(by_clade[clade]), description=f"Haplogroup {clade}.")
        node["children"].append(child)
        index[clade] = child


def _withhold(tree: dict, excluded: dict) -> None:
    """Drop each (clade, marker) in `excluded` from that node's vote, and refresh the fields taken from its markers."""
    if not excluded:
        return
    for node in _iter_nodes(tree):
        hg = node["haplogroup"]
        markers = node.get("markers") or []
        kept = [m for m in markers if (hg, m[0]) not in excluded]
        if len(kept) == len(markers):
            continue
        node.update(markers=kept, rsids=[m[1] for m in kept if m[1]],
                    snp_name=kept[0][0] if kept else hg, pos=kept[0][2] if kept else None,
                    withheld_markers=[m[0] for m in markers if (hg, m[0]) in excluded])


def _graft_phylogeny(tree: dict | None = None, *, use_overlay: bool = True) -> None:
    """Extend every backbone leaf with the published sub-phylogeny.

    The hand-written backbone here stops at clades like T1a1a, R1b1a1b and J2,
    none of which is a leaf in the published tree. A man whose lineage
    continues past one of them could never be reported past it, because there
    was nowhere deeper to go, so a man in a deeper clade came back at a
    shallower one. `core.y_phylogeny` supplies the rest, built with this module's own
    `_node` so the grafted structures are indistinguishable from the rest.

    THE GRAFT IS BY NAME, so a backbone leaf must carry the table's name for
    the clade its markers define, or it receives another clade's sub-tree.
    `tests/unit/test_y_phylogeny.py` checks every leaf against the table.

    THE OVERLAY (D8). Before the graft, each table clade the overlay routes is
    hung under its backbone parent, so it is grafted like any leaf. After the
    graft, every marker the overlay or `_BACKBONE_EXCLUDED` withholds is dropped
    from its node's vote. `use_overlay=False` assembles the tree without the
    overlay, as a build without the table file has it.
    """
    tree = HAPLOGROUP_TREE if tree is None else tree
    excluded = dict(_BACKBONE_EXCLUDED)
    try:
        from core.y_phylogeny import build_subtree, excluded_markers, markers_by_clade, routes
    except ImportError:
        _withhold(tree, excluded)
        return

    if use_overlay:
        _add_routes(tree, routes(), markers_by_clade())
        excluded.update(excluded_markers())

    def graft(node):
        hg = node.get("haplogroup")
        if node.get("children"):
            for child in node["children"]:
                graft(child)
            return
        sub = build_subtree(_node, hg) if hg else []
        # A subtree must never contain its own root: that would be a cycle,
        # and the walker would descend it until the depth guard fired.
        sub = [n for n in sub if n.get("haplogroup") != hg]
        if sub:
            node["children"] = sub

    graft(tree)
    _withhold(tree, excluded)


#: The hand-written backbone, before the graft and the overlay; `assemble_tree` rebuilds from it.
_BACKBONE = copy.deepcopy(HAPLOGROUP_TREE)

#: The clades of the hand-written backbone. Every other node of the tree is the published table's (the graft, the overlay's routes), and is what `_lookup(table_ok=False)` leaves unread (D8d).
_BACKBONE_CLADES = frozenset(n["haplogroup"] for n in _iter_nodes(_BACKBONE))


def assemble_tree(*, use_overlay: bool = True) -> dict:
    """A freshly assembled tree, with or without the overlay. The module's own tree is assembled once, with it."""
    tree = copy.deepcopy(_BACKBONE)
    _graft_phylogeny(tree, use_overlay=use_overlay)
    return tree


_graft_phylogeny()
