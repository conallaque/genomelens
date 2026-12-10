# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
mtDNA Haplogroup Analysis Module
--------------------------------

Maternal-lineage classification from autosomal-chip mtDNA SNPs.

This is *approximate*. Consumer autosomal arrays type only a handful of
mitochondrial positions, which is sufficient to place most samples into one
of the macro-haplogroups (L, M, N, R, HV, H, V, J, T, U, K, I, W, X) but
rarely sufficient to resolve modern fine-grained subclades (e.g. H1a vs
H1b vs H1c). For high-resolution subclade calling, FTDNA's mtFull (full
mitochondrial sequence) is the appropriate test.

The module:
  1. Filters chrMT SNPs from the parsed DNA file.
  2. Looks up each defining marker by rsID first, then by mtDNA position.
  3. Walks a decision tree of mtDNA haplogroup-defining variants based on
     rCRS coordinates.
  4. Returns the best-guess haplogroup with confidence, matched markers,
     a migration narrative, and ancient-DNA comparisons.
"""

import csv
from typing import TYPE_CHECKING, Any, cast

import pandas as pd

from ancestry.mt_node_rules import NODE_EXCLUDED_BY, NODE_REQUIRES

if TYPE_CHECKING:
    from collections.abc import Mapping

    from ancestry.contracts import MtResult

# ─── Defining markers ─────────────────────────────────────────────────────────
#
# Each marker is identified by:
#   name      — conventional notation (e.g. "T7028C")
#   pos       — mtDNA position in rCRS coordinates
#   rsids     — list of rsIDs sometimes used for this position (chip-dependent)
#   derived   — THE STATE THAT DEFINES THIS HAPLOGROUP. It is NOT necessarily
#               the non-rCRS allele, and for five of the markers below it IS
#               the rCRS allele.
#   ancestral — the state that does NOT define this haplogroup.
#
# READ THIS BEFORE "CORRECTING" ANY ROW BELOW.
#
# The rCRS is itself a haplogroup-H mitochondrion (H2a2a1). "Matches the
# reference" therefore MEANS "carries the H-defining state" at every position
# where H differs from other lineages -- 7028 among them, where rCRS has C and
# non-H lineages have T. Labeling `ancestral` as "the rCRS allele" was wrong
# and actively hazardous: an editor who trusted that comment and flipped the
# rows to match rCRS would invert the H call for every sample.
#
# Verified against the real rCRS sequence: the defining state equals the rCRS
# base at 16223, 7028, 14766, 12705 and 4529. A test asserts this, so the
# relationship cannot drift silently.
#   defines   — the haplogroup the derived state defines
#   level     — broad-vs-fine: "macro" (L/M/N/R), "major" (H/V/J/T/U/K/I/W/X),
#               or "subclade" (e.g. H1, J1c)
#   description — short description shown in the report

MTDNA_MARKERS: list[dict] = [
    # ── Macro-haplogroups ─────────────────────────────────────────────────────
    {
        # Recorded from the non-R side until 2026-08-23 ("derived" T meaning
        # "retains the ancestral state, therefore not R"). That framing is
        # defensible in isolation but put this row in literal contradiction
        # with the 12705 row, which discriminates the same branch point. Both
        # now describe R in the same direction, so the marker table and the
        # lineage chain cannot disagree.
        "name": "T16223C", "pos": 16223, "rsids": ["rs41323649"],
        "derived": "C", "ancestral": "T",
        "defines": "R (and descendants)", "level": "macro",
        "description": "Position 16223 ancestral T is associated with non-R lineages "
                       "(L, M, N); derived C is the R-and-descendant state.",
    },
    {
        "name": "C7028T", "pos": 7028, "rsids": ["rs2854122", "rs3937033"],
        "derived": "C", "ancestral": "T",
        "defines": "H", "level": "major",
        "description": "Defining marker for haplogroup H — the most common European "
                       "haplogroup (~40% frequency). H descends from HV.",
    },
    {
        "name": "T14766C", "pos": 14766, "rsids": ["rs193302980"],
        "derived": "C", "ancestral": "T",
        "defines": "HV (and H/V descendants)", "level": "major",
        "description": "Defines haplogroup HV — the parent of H and V.",
    },
    {
        "name": "C4580T", "pos": 4580, "rsids": ["rs2032658"],
        "derived": "T", "ancestral": "C",
        "defines": "V", "level": "major",
        "description": "Defines haplogroup V — found at high frequency in Saami "
                       "and Iberian populations.",
    },
    {
        "name": "A4216G", "pos": 4216, "rsids": ["rs3088309"],
        "derived": "G", "ancestral": "A",
        "defines": "JT (and J/T descendants)", "level": "major",
        "description": "Defining marker for JT clade (parent of J and T).",
    },
    {
        "name": "A10398G", "pos": 10398, "rsids": ["rs2853826"],
        "derived": "G", "ancestral": "A",
        "defines": "J, I, N1a", "level": "subclade",
        "description": "Shared marker between J, I, and N1a — needs context "
                       "(e.g. 4216 status) to disambiguate.",
    },
    {
        "name": "A11251G", "pos": 11251, "rsids": ["rs28359178"],
        "derived": "G", "ancestral": "A",
        "defines": "T (within JT)", "level": "major",
        "description": "Defines haplogroup T (when combined with JT marker 4216).",
    },
    {
        # INVERTED UNTIL 2026-08-23. This read derived="T", which claims
        # haplogroup R carries T at 12705. The rCRS is itself a haplogroup H
        # sequence — H sits inside R — and rCRS has C here, so R carries C and
        # the entry contradicted both reality and the 16223 marker four rows
        # up, which correctly treats T as the non-R ancestral state.
        "name": "C12705T", "pos": 12705, "rsids": ["rs28358580"],
        "derived": "C", "ancestral": "T",
        "defines": "R (and descendants)", "level": "macro",
        "description": "Defines macro-haplogroup R — ancestor of HV, JT, U, B, F.",
    },
    {
        "name": "A12308G", "pos": 12308, "rsids": ["rs28359175"],
        "derived": "G", "ancestral": "A",
        "defines": "U (and K descendants)", "level": "major",
        "description": "Defining marker for haplogroup U — diverse Eurasian "
                       "lineage with deep subclades (U2–U8, K).",
    },
    {
        "name": "T9055A", "pos": 9055, "rsids": ["rs28358571"],
        "derived": "A", "ancestral": "T",
        "defines": "K (within U8)", "level": "subclade",
        "description": "Defines haplogroup K — common in Ashkenazi Jewish "
                       "and broader European populations.",
    },
    {
        "name": "T4529A", "pos": 4529, "rsids": ["rs3928306"],
        "derived": "A", "ancestral": "T",
        "defines": "I (within N1a-c)", "level": "subclade",
        "description": "Defines haplogroup I — northern European lineage.",
    },
    {
        "name": "G8994A", "pos": 8994, "rsids": ["rs41544112"],
        "derived": "A", "ancestral": "G",
        "defines": "W (within N2)", "level": "subclade",
        "description": "Defines haplogroup W — Central/Eastern European and "
                       "South Asian frequencies.",
    },
    {
        "name": "T6221C", "pos": 6221, "rsids": [],
        "derived": "C", "ancestral": "T",
        "defines": "X (within N)", "level": "subclade",
        "description": "Defines haplogroup X — uniquely distributed in Europe, "
                       "the Caucasus, and Native North American populations.",
    },
    # Position 489 — defines M
    {
        "name": "T489C", "pos": 489, "rsids": [],
        "derived": "C", "ancestral": "T",
        "defines": "M (and descendants)", "level": "macro",
        "description": "Defines macro-haplogroup M — Asian, Australian, "
                       "Oceanian, and Native American lineages.",
    },
]


# ─── Haplogroup metadata: migration & ancient DNA ─────────────────────────────
HAPLOGROUP_INFO: dict[str, dict[str, str]] = {
    "H": {
        "migration": (
            "Haplogroup H is the most common mtDNA lineage in Europe (~40% of "
            "Europeans, peaking at ~50% in some Western European populations). "
            "H originated in Southwest Asia approximately 25,000–30,000 years ago "
            "and spread into Europe during the Last Glacial Maximum and the "
            "subsequent post-glacial recolonization from Iberian and Italian "
            "refugia. The Neolithic farmer expansion from Anatolia ~8,000 years "
            "ago, and the Bronze Age steppe migrations ~5,000 years ago, both "
            "carried H subclades throughout Europe. Today H is also found at "
            "moderate frequency in North Africa, the Middle East, and Central Asia."
        ),
        "ancient_dna": (
            "Haplogroup H is widely represented in ancient European DNA: H is "
            "common in Linear Pottery Neolithic farmers (LBK, ~7,500 years ago), "
            "Bell Beaker culture individuals (~4,500 years ago), and Bronze Age "
            "samples from across Europe. Cheddar Man (~10,000-year-old Mesolithic "
            "Briton) carried haplogroup U5b1 — but the post-Neolithic European "
            "population is dominated by H lineages."
        ),
        "further_testing": (
            "FTDNA mtFull (full mitochondrial sequence) would resolve your "
            "H subclade (H1, H2, H3, … H11, etc.), of which there are dozens "
            "with different geographic distributions and historical contexts."
        ),
    },
    "V": {
        "migration": (
            "Haplogroup V is a Western European mtDNA lineage that arose from HV "
            "approximately 15,000 years ago, likely in the Franco-Cantabrian refugium "
            "during the Last Glacial Maximum. V reaches its highest frequencies in "
            "the Saami of northern Scandinavia (>50%), Basques (~10%), and certain "
            "Iberian populations. The post-glacial expansion northward carried V "
            "with the recolonization of Europe."
        ),
        "ancient_dna": (
            "V has been identified in Mesolithic and Neolithic European samples, "
            "particularly in northern populations. The Saami's distinctive V "
            "frequency reflects a founder effect and partial isolation."
        ),
        "further_testing": "FTDNA mtFull would resolve V subclades (V1, V2, V3, V7, etc.).",
    },
    "J": {
        "migration": (
            "Haplogroup J emerged in the Near East approximately 45,000 years ago "
            "and spread into Europe during the Neolithic transition. J is found at "
            "highest frequencies (~12%) in the Near East and Caucasus, with "
            "European frequencies of ~8–10%. The J1c subclade is strongly associated "
            "with the Neolithic farmer expansion from Anatolia ~8,000 years ago, "
            "and is found in many ancient farming sites across Europe."
        ),
        "ancient_dna": (
            "J haplogroups — particularly J1c — are common in Linear Pottery and "
            "Funnel Beaker Neolithic farmers. Ötzi the Iceman (~5,300 years ago, "
            "Italian Alps) carried haplogroup K1 (related to U8b'K), not J. The "
            "Neolithic farmer wave is well represented by J1c in central European "
            "Linear Pottery (LBK) sites."
        ),
        "further_testing": "FTDNA mtFull would resolve J subclades (J1a/b/c/d, J2, etc.).",
    },
    "T": {
        "migration": (
            "Haplogroup T also arose in the Near East ~30,000 years ago and "
            "expanded into Europe in two waves: one during the Upper Paleolithic "
            "and a major one during the Neolithic farming expansion ~8,000 years "
            "ago. T2 is the most common European T subclade. T is also notable "
            "for being the maternal lineage of Tsar Nicholas II of Russia and "
            "the rest of the Romanov family — used to identify their remains."
        ),
        "ancient_dna": (
            "T haplogroups are widely represented in European Neolithic farmer "
            "remains, including Linear Pottery and Funnel Beaker sites. The "
            "Romanov family carried haplogroup T (~T1)."
        ),
        "further_testing": "FTDNA mtFull would resolve T1 vs T2 vs T3 subclades.",
    },
    "U": {
        "migration": (
            "Haplogroup U is one of the oldest European mtDNA lineages, with "
            "U5 specifically being the dominant haplogroup among pre-Neolithic "
            "European hunter-gatherers (~50% of Mesolithic European mtDNA). "
            "U5 expanded across Europe during the late Paleolithic and Mesolithic "
            "(~30,000–10,000 years ago). U was substantially replaced in central "
            "and southern Europe by H during the Neolithic and Bronze Age but "
            "remains the dominant haplogroup in many northern European groups "
            "(Saami, Estonians, some northern Russians)."
        ),
        "ancient_dna": (
            "U5 is the haplogroup of Cheddar Man (~10,000-year-old Mesolithic "
            "Briton, U5b1) and many other Mesolithic European hunter-gatherers — "
            "including individuals from La Braña (Spain), Loschbour (Luxembourg), "
            "and Karelia (Russia). Pre-Neolithic European samples are dominated "
            "by U5 lineages."
        ),
        "further_testing": "FTDNA mtFull would resolve U2 vs U3 vs U4 vs U5 vs U6 vs U7 vs U8.",
    },
    "K": {
        "migration": (
            "Haplogroup K is a descendant of U8, originating in the Near East "
            "~30,000 years ago. K spread into Europe during the Neolithic and "
            "is found across Europe, the Near East, and North Africa. K reaches "
            "particularly high frequencies in Ashkenazi Jewish populations "
            "(~30%), reflecting both Near Eastern ancestry and significant "
            "founder effects during the medieval Ashkenazi diaspora."
        ),
        "ancient_dna": (
            "Ötzi the Iceman (~5,300 years ago, Alpine Copper Age) carried "
            "haplogroup K1f. K1a is common in Neolithic Linear Pottery (LBK) "
            "samples — particularly in Hungary and central Europe. K1a1b1a is "
            "one of four founder lineages of the modern Ashkenazi Jewish "
            "population."
        ),
        "further_testing": "FTDNA mtFull would resolve K1 vs K2 and many K subclades.",
    },
    "I": {
        "migration": (
            "Haplogroup I is a northern European and Caucasian mtDNA lineage "
            "within N1a-c, arising approximately 30,000 years ago. I is found "
            "at low frequencies (~2–3%) across Europe with somewhat higher "
            "frequencies in northern Europe and the Caucasus."
        ),
        "ancient_dna": (
            "I is found in some European Neolithic and Bronze Age samples but "
            "is not strongly associated with any single ancient migration."
        ),
        "further_testing": "FTDNA mtFull would resolve I1, I2, I3, I4, I5 subclades.",
    },
    "W": {
        "migration": (
            "Haplogroup W is found at low frequencies in Eastern Europe, the "
            "Caucasus, and South Asia. It arose within N2 approximately 25,000 "
            "years ago and likely spread with multiple Holocene migrations into "
            "Europe, including possible association with the Indo-European "
            "expansions."
        ),
        "ancient_dna": (
            "W has been identified in several Bronze Age and Iron Age European "
            "samples, with associations to steppe-origin populations."
        ),
        "further_testing": "FTDNA mtFull would resolve W1, W3, W6 subclades.",
    },
    "X": {
        "migration": (
            "Haplogroup X has an unusual distribution — it is found at low "
            "frequencies in Europe, the Caucasus, the Near East, and (notably) "
            "in Native North American populations (~3–5% in some Algonquin and "
            "Sioux groups). The Native American X2a subclade represents a "
            "founder lineage in the peopling of the Americas, complementing the "
            "more common A, B, C, D lineages. X arose within N approximately "
            "25,000 years ago."
        ),
        "ancient_dna": (
            "X has been identified in pre-Columbian Native American remains and "
            "in Neolithic European samples. The Kennewick Man controversy and "
            "later definitive Native American genetic studies confirmed that X2a "
            "in the Americas is part of the standard founder set, not evidence "
            "of an unusual migration."
        ),
        "further_testing": "FTDNA mtFull would resolve X1, X2 (and the Native American X2a).",
    },
    "HV": {
        "migration": (
            "Haplogroup HV is the parent of H and V. HV arose in the Near East / "
            "Caucasus region ~30,000 years ago. Outside Europe, HV* (without "
            "downstream H or V derivation) is found at low frequencies in the "
            "Near East and North Africa. Without further mtDNA testing, an HV* "
            "call may simply mean the test could not yet confirm derivation into "
            "H or V."
        ),
        "ancient_dna": (
            "HV* is rare in ancient remains; most ancient European samples are "
            "either H, V, or other macrohaplogroups."
        ),
        "further_testing": "Full mtDNA sequencing recommended to resolve H vs V vs HV*.",
    },
    "R": {
        "migration": (
            "Macro-haplogroup R is one of the major Eurasian mtDNA lineages, "
            "ancestor of H, V, HV, J, T, U, K, B, F, and many South Asian "
            "lineages. R arose in Asia ~55,000 years ago and seeded most of "
            "the maternal-line diversity of Eurasia and the Americas."
        ),
        "ancient_dna": (
            "R is the ancestor of the majority of Eurasian mtDNA in ancient remains."
        ),
        "further_testing": "Full mtDNA sequencing recommended to resolve specific subclade.",
    },
    "N": {
        "migration": (
            "Macro-haplogroup N is one of the two daughter clades of L3 that "
            "left Africa ~70,000 years ago — the other being M. N is the "
            "ancestor of most Western Eurasian mtDNA lineages (H, V, J, T, U, "
            "K, I, W, X). It originated in or near Arabia/the Near East."
        ),
        "ancient_dna": (
            "N is the macro-ancestor of most ancient European and Near Eastern "
            "samples."
        ),
        "further_testing": "Full mtDNA sequencing recommended to resolve specific subclade.",
    },
    "M": {
        "migration": (
            "Macro-haplogroup M arose in Asia from L3 shortly after the Out-of-"
            "Africa dispersal. M is the dominant maternal-line ancestor of "
            "South Asian, East Asian, Native American (haplogroups A, C, D), "
            "and Australian Aboriginal populations. M is essentially absent "
            "from autochthonous European populations."
        ),
        "ancient_dna": (
            "M is widely represented in ancient Asian and Native American DNA. "
            "M subclades C and D are major founder lineages of the peopling of "
            "the Americas."
        ),
        "further_testing": "Full mtDNA sequencing recommended to resolve subclade.",
    },
    "L": {
        "migration": (
            "Macro-haplogroup L is the root of the human mtDNA tree, found "
            "almost exclusively in sub-Saharan African populations. The "
            "deepest L lineages (L0, L1, L2) are found at highest frequency "
            "in Khoisan and Pygmy populations. L3 is the ancestor of all "
            "non-African mtDNA lineages."
        ),
        "ancient_dna": (
            "L is the ancestral state of all human mtDNA. Early human remains "
            "from Africa and the deepest non-African lineages all trace to L."
        ),
        "further_testing": "Full mtDNA sequencing recommended to resolve L subclade.",
    },
    "Unknown": {
        "migration": (
            # Static table entry, so it cannot be assay-conditional. It
            # names the shortage itself rather than the assay, which is
            # accurate on a chip and on a 30x run alike; the previous
            # wording told a whole-genome user their chip was the problem.
            "Too few mtDNA markers resolved to confidently assign a "
            "haplogroup. Maternal-line testing via a dedicated mtDNA test "
            "(a full mitochondrial sequence) is needed for reliable "
            "classification."
        ),
        "ancient_dna": "",
        "further_testing": (
            "FTDNA mtFull provides full mitochondrial sequencing and high-"
            "resolution haplogroup placement. 23andMe and AncestryDNA report "
            "mtDNA haplogroups using curated chip-marker subsets if you also "
            "want to compare results."
        ),
    },
}


# ─── Analysis function ────────────────────────────────────────────────────────

def _normalize_genotype(gt: object) -> str | None:
    if gt is None:
        return None
    s = str(gt).upper().strip().replace(" ", "").replace("-", "")
    if s in ("", "NAN", "--"):
        return None
    return s


#: Every spelling of the mitochondrion this module may see. `core/genome_input`
#: folds all of them onto "MT", but a frame can also reach here straight from a
#: chr-prefixed GRCh38 callset, and `core.rsid_coordinates` keeps its own
#: spelling. One list, used by every mitochondrial test in this module, so the
#: accepted set cannot drift between them again.
_MITO_NAMES = frozenset({"MT", "M", "CHRMT", "CHRM", "MITO"})


def _is_mito(chrom: object) -> bool:
    return str(chrom).strip().upper() in _MITO_NAMES


def _mito_rows(snps_df: pd.DataFrame) -> pd.DataFrame:
    """The mitochondrial rows of a parsed genome.

    Goes through `astype(str)` rather than `Series.map`: the `snps` library
    hands back `chrom` as a CategoricalDtype, and `map` over a Categorical
    returns a boolean *Categorical* rather than a plain mask. That still
    indexes correctly on today's pandas, but it is a silent dependency on
    behavior pandas has changed before, and every frame in the test suite is
    object dtype so nothing here would notice if it changed again.
    """
    if not len(snps_df) or "chrom" not in getattr(snps_df, "columns", ()):
        return snps_df
    return snps_df[snps_df["chrom"].astype(str).str.strip().str.upper()
                   .isin(_MITO_NAMES)]


def _rsid_agrees_with_marker(rsid: str, marker: dict) -> bool:
    """True when the canonical registry places `rsid` on the mitochondrion at
    this marker's rCRS position. Unmapped rsIDs return False: an unverifiable
    identifier is not a license to assert the reference allele."""
    try:
        from core.rsid_coordinates import lookup
        coord = lookup(rsid)
    except (ImportError, OSError, ValueError, csv.Error):
        return False
    if coord is None or _is_mito(coord.chrom) is False:
        return False
    try:
        return int(coord.pos) == int(marker.get("pos"))
    except (TypeError, ValueError):
        return False


def _row_is_marker_locus(row, marker: dict) -> bool:
    """True when the row's OWN coordinates put it on this marker's locus.

    The strongest available evidence, because it comes from the callset rather
    than from a label. A row with no usable coordinates returns False: absence
    of contradiction is not agreement.
    """
    if not _is_mito(row.get("chrom", "")):
        return False
    try:
        return int(row.get("pos")) == int(marker.get("pos"))
    except (TypeError, ValueError):
        return False


def _find_marker(snps_df: pd.DataFrame, marker: dict) -> dict | None:
    """Look up a marker by rsID list, then by chrMT+position. Returns dict
    with {found_genotype, rsid_hit, derived_status} or None if not found."""
    # rsID lookup.
    #
    # AN rsID IS ONLY AN ADDRESS IF IT RESOLVES TO THIS LOCUS. This branch used
    # to read a genotype from any row bearing the label and vote it, without
    # checking which position that row describes -- and `_rsid_agrees_with_marker`
    # was written to stop exactly that but never wired in, so the check sat dead
    # directly above the code that needed it.
    #
    # It is not a theoretical hazard. dbSNP places 4 of the 5 rsIDs still carried
    # by this table at a DIFFERENT locus from the one they are declared against:
    # rs28358580 at MT:2416 (declared 12705), rs41323649 at MT:228 (declared
    # 16223), rs28358571 at MT:1189 (declared 9055), and rs41544112 on chr6 in
    # the HLA region (declared MT:8994). The curated GRCh38 back-fill materializes
    # rows at precisely MT:228 / 1189 / 2416, so on WGS input this branch read the
    # wrong base and voted it at a backbone node. An ancestral vote at R is not a
    # small error: `_mt_walk` returns None on an ancestral node, so one genotype
    # taken from MT:2416 excluded H, V, J, T, U and K in a single step.
    #
    # The row's own coordinates are the authority, and the registry is a second
    # opinion. A label alone is never enough.
    for rsid in marker.get("rsids", []):
        if rsid not in snps_df.index:
            continue
        row = snps_df.loc[rsid]
        if getattr(row, "ndim", 1) > 1:
            # Duplicate index labels. `.loc` hands back a DataFrame, and
            # stringifying one yields its repr -- so `marker["derived"] in gt`
            # substring-matches the repr itself ("T" is in "DTYPE") and every
            # such marker reads as derived regardless of genotype.
            continue
        if not _row_is_marker_locus(row, marker) and not _rsid_agrees_with_marker(
                rsid, marker):
            continue
        gt = _normalize_genotype(row.get("genotype"))
        if gt:
            return {
                "rsid": rsid,
                "genotype": gt,
                "is_derived": marker["derived"] in gt,
            }
    # Position lookup
    pos = marker.get("pos")
    mt_rows = None
    if pos:
        mt_df = _mito_rows(snps_df)
        mt_rows = mt_df
        hits = mt_df[mt_df["pos"] == pos]
        if not hits.empty:
            row = hits.iloc[0]
            gt = _normalize_genotype(row.get("genotype"))
            if gt:
                return {
                    "rsid": str(row.name),
                    "genotype": gt,
                    "is_derived": marker["derived"] in gt,
                }

    # REFERENCE-BLOCK EVIDENCE, ORIENTED AGAINST THE rCRS.
    #
    # A block says the sample matches the reference here. Turning that into a
    # vote needs the rCRS base at this position AND whether that base is this
    # marker's ancestral or derived state -- and those are not the same
    # question. The rCRS is itself a haplogroup-H mitochondrion, so at five of
    # the eleven validated positions on this panel the reference carries the
    # DERIVED allele. Assuming reference means ancestral would mark every
    # block-resolved marker ancestral and collapse a sparse call toward H.
    #
    # Matching is by POSITION, never by rsID. Checked against the canonical
    # registry, 8 of 10 mapped mtDNA rsIDs in this table are placed elsewhere
    # by dbSNP and two are not mitochondrial at all, so a row's rsID label is
    # not evidence about which locus it describes. The rCRS position is.
    if pos and mt_rows is not None and not mt_rows.empty:
        from core.mt_reference import UNORIENTED, DERIVED, orient
        covering = mt_rows[mt_rows["pos"] == pos]
        for name, row in covering.iterrows():
            if "refblock" not in str(row.get("source", "")):
                continue
            state, base = orient(pos, marker.get("derived"), marker.get("ancestral"))
            if state == UNORIENTED:
                break        # covered, but no admissible orientation -> not found
            return {
                "rsid": str(name),
                "genotype": base * 2,
                "is_derived": state == DERIVED,
                "evidence": "reference_block",
            }
    return None


# ─── Phylogenetic tree ────────────────────────────────────────────────────────
#
# WHY THIS EXISTS. The flat marker list above answers "which haplogroup?" by
# scanning for derived markers and picking the most specific one off a fixed
# priority list. That returns a single label — "H" — and throws away the thing
# a maternal lineage actually is: a chain of branch points, each with its own
# marker, its own evidence, and its own date. The Y-DNA module has always
# reported that chain; mtDNA reported only the endpoint.
#
# The tree below is the same phylogeny the flat list encodes, written as the
# nested structure it always implicitly was, so it can be walked into a path:
#
#     mt-MRCA › N › R › HV › H
#
# Topology follows PhyloTree mtDNA build 17. Note that I, W and X hang off N
# directly, NOT off R — a detail the priority-list classifier could not
# express, and got wrong whenever someone carried both an R marker and an
# X marker.
#
# A NOTE ON READING rCRS COORDINATES. The revised Cambridge Reference Sequence
# is itself a haplogroup H2a2a1 sequence. So for any clade H belongs to
# (R, HV, H) the DERIVED allele is the rCRS allele, while for clades H does not
# belong to the derived allele differs from rCRS. Getting this backwards
# inverts a marker, and an inverted marker at a backbone node misroutes every
# sample that passes through it. ``test_mt_haplogroup.py`` pins the rule.


def _registry_markers(haplogroup: str) -> list[tuple]:
    """Validated markers for `haplogroup`, in this module's tuple shape.

    REGISTRY FIRST, LITERALS ONLY AS FALLBACK. `data/mt_haplogroup_markers.tsv`
    is PhyloTree-sourced and every row is checked against the NCBI rCRS
    sequence before it is offered here; a row that disagrees is refused and
    never reaches the tree. The hardcoded literals below remain only for
    haplogroups the registry does not yet cover.

    RSIDS ARE DELIBERATELY DROPPED. dbSNP places six of the rsIDs this module
    used to carry at a DIFFERENT position from the one they were listed
    against -- rs2854122 at MT:12706 rather than 7028, rs28359178 at MT:13708
    rather than 11251, and rs2032658 on chrY rather than the mitochondrion at
    all. Looking a marker up by an rsID that resolves elsewhere reads a
    genotype from the wrong locus and votes on it. A validated position is the
    more trustworthy key, so registry markers are matched by position only.
    """
    try:
        from core import mt_markers
    except ImportError:
        return []
    return [(m.marker, [], m.pos, m.derived, m.ancestral)
            for m in mt_markers.for_haplogroup(haplogroup)]


def _screen_literals(haplogroup: str, markers: list[tuple]) -> list[tuple]:
    """Drop hardcoded markers that misplace the rCRS on the phylogeny.

    The registry screens its own rows; these are the literals the registry
    does not yet cover, and they get the same check. A marker that would make
    every reference-matching genome vote for an off-lineage haplogroup is
    worse than no marker: it manufactures contradictions that suppress
    confidence in every other call.
    """
    try:
        from core.mt_markers import rcrs_lineage_violation
        from core.mt_reference import reference_base
    except ImportError:
        return markers
    kept = []
    for m in markers:
        name, _rsids, pos, derived, _anc = m
        if rcrs_lineage_violation(haplogroup, str(derived).upper(),
                                  reference_base(pos)):
            continue
        kept.append(m)
    return kept


def _mt_node(haplogroup: str, markers: list[tuple], description: str = "",
             migration: str = "", further: str = "",
             children: list[dict] | None = None) -> dict:
    """One branch point. ``markers`` are (name, rsids, pos, derived, ancestral)."""
    validated = _registry_markers(haplogroup)
    if validated:
        markers = validated
    else:
        markers = _screen_literals(haplogroup, markers)
    return {
        "haplogroup": haplogroup,
        "snp_name": markers[0][0] if markers else haplogroup,
        "rsids": markers[0][1] if markers else [],
        "pos": markers[0][2] if markers else None,
        "markers": markers,
        "description": description,
        "migration": migration,
        "further": further,
        "children": children or [],
    }


MT_TREE: dict = _mt_node(
    "mt-MRCA", [],
    description="Mitochondrial Eve — the most recent common maternal ancestor "
                "of every living person.",
    migration="All maternal lineages alive today descend from one woman in "
              "Africa roughly 150,000-200,000 years ago. She was not the only "
              "woman alive; she is simply the one whose maternal line never "
              "died out.",
    children=[
        _mt_node(
            "M", [("T489C", [], 489, "C", "T"),
                  ("A10400G", ["rs28358279"], 10400, "G", "A")],
            description="Macro-haplogroup M — the great Asian maternal branch.",
            migration="M left Africa with the southern coastal migration around "
                      "60,000 years ago and became the dominant maternal lineage "
                      "of South, East and Southeast Asia, and of Native America "
                      "via C and D.",
            further="Full mtDNA sequencing resolves M into C, D, E, G, Q and Z."),
        _mt_node(
            "N", [],
            description="Macro-haplogroup N — the branch behind almost every "
                        "European and West Eurasian maternal line.",
            migration="N is the other great out-of-Africa maternal branch, "
                      "arising around 60,000 years ago. Nearly all indigenous "
                      "European maternal lineages sit inside it.",
            further="No single N-defining marker sits on consumer arrays, so N "
                    "is normally inferred from a confirmed descendant rather "
                    "than observed directly.",
            children=[
                _mt_node(
                    "I", [("T4529A", ["rs3928306"], 4529, "A", "T")],
                    description="Haplogroup I — a small, old northern European "
                                "lineage.",
                    migration="I is found at low frequency across northern and "
                              "eastern Europe and is associated with early "
                              "post-glacial resettlement."),
                _mt_node(
                    "W", [("G8994A", ["rs41544112"], 8994, "A", "G")],
                    description="Haplogroup W — eastern European and South Asian.",
                    migration="W spread from the Near East into eastern Europe "
                              "and South Asia after the last glacial maximum."),
                _mt_node(
                    "X", [("T6221C", [], 6221, "C", "T")],
                    description="Haplogroup X — unusually scattered.",
                    migration="X is one of the few maternal lineages found on "
                              "both sides of the Atlantic, present in Europe, "
                              "the Near East and among some Native American "
                              "populations — a distribution long argued over."),
                _mt_node(
                    "R", [("C12705T", ["rs28358580"], 12705, "C", "T"),
                          ("T16223C", ["rs41323649"], 16223, "C", "T")],
                    description="Haplogroup R — the branch of N containing most "
                                "European maternal lineages.",
                    migration="R arose within N around 55,000 years ago and gave "
                              "rise to H, V, J, T, U and K, which together cover "
                              "the great majority of European maternal lines.",
                    children=[
                        _mt_node(
                            "HV", [("T14766C", ["rs193302980"], 14766, "C", "T")],
                            description="Haplogroup HV — parent of H and V.",
                            migration="HV emerged in the Near East and moved into "
                                      "Europe before the last glacial maximum.",
                            children=[
                                _mt_node(
                                    "H", [("C7028T", ["rs2854122", "rs3937033"],
                                           7028, "C", "T")],
                                    description="Haplogroup H — the most common "
                                                "European maternal lineage, "
                                                "around 40% of Europeans.",
                                    migration="H expanded out of the Franco-"
                                              "Cantabrian refuge as the ice "
                                              "retreated roughly 15,000 years "
                                              "ago and repopulated Europe.",
                                    further="H is enormous and highly "
                                            "substructured. Full mtDNA "
                                            "sequencing is the only way to "
                                            "resolve H1 from H3 from H5."),
                                _mt_node(
                                    "V", [("C4580T", ["rs2032658"], 4580, "T", "C")],
                                    description="Haplogroup V — western European, "
                                                "notably Saami and Basque.",
                                    migration="V shares H's post-glacial "
                                              "expansion but stayed far rarer, "
                                              "peaking in northern Scandinavia "
                                              "and the Basque country."),
                            ]),
                        _mt_node(
                            "JT", [("A4216G", ["rs3088309"], 4216, "G", "A")],
                            description="Haplogroup JT — parent of J and T.",
                            migration="JT arose in the Near East and entered "
                                      "Europe with the spread of farming.",
                            children=[
                                _mt_node(
                                    "J", [("A10398G", ["rs2853826"], 10398, "G", "A")],
                                    description="Haplogroup J — Near Eastern origin, "
                                                "widespread in Europe.",
                                    migration="J is strongly associated with the "
                                              "Neolithic expansion of agriculture "
                                              "out of the Fertile Crescent."),
                                _mt_node(
                                    "T", [("A11251G", ["rs28359178"], 11251, "G", "A")],
                                    description="Haplogroup T — Near Eastern origin.",
                                    migration="T accompanied J into Europe with "
                                              "early farming communities."),
                            ]),
                        _mt_node(
                            "U", [("A12308G", ["rs28359175"], 12308, "G", "A")],
                            description="Haplogroup U — one of the oldest European "
                                        "maternal lineages.",
                            migration="U is old enough to predate the last glacial "
                                      "maximum in Europe and is found in some of "
                                      "the earliest European hunter-gatherer "
                                      "remains.",
                            children=[
                                _mt_node(
                                    "K", [("T9055A", ["rs28358571"], 9055, "A", "T")],
                                    description="Haplogroup K — a major subclade of "
                                                "U8.",
                                    migration="K is common in Europe and reaches "
                                              "high frequency in Ashkenazi Jewish "
                                              "populations, where a few founder "
                                              "lineages dominate."),
                            ]),
                    ]),
            ]),
    ])


def _mt_lookup(node: dict, snps_df) -> tuple:
    """Resolve one node's markers. Returns (status, n_derived, n_ancestral,
    evidence) using the same vocabulary as the Y module."""
    n_der = n_anc = 0
    evidence: list[str] = []
    state: dict[str, bool] = {}
    for (name, rsids, pos, derived, ancestral) in node.get("markers", []):
        hit = _find_marker(snps_df, {"name": name, "rsids": rsids, "pos": pos,
                                     "derived": derived, "ancestral": ancestral})
        if hit is None:
            continue
        state[name] = bool(hit["is_derived"])
        if hit["is_derived"]:
            n_der += 1
            evidence.append(f"{name}={hit['genotype']} (derived)")
        else:
            n_anc += 1
            evidence.append(f"{name}={hit['genotype']} (ancestral)")
    for excluded_by in NODE_EXCLUDED_BY.get(node.get("haplogroup", ""), ()):
        marker = next((m for m in MTDNA_MARKERS if m["name"] == excluded_by), None)
        hit = _find_marker(snps_df, marker) if marker else None
        if hit is not None and hit["is_derived"]:       # why: `ancestry/mt_node_rules.py`, NODE_EXCLUDED_BY
            evidence.append(f"{excluded_by}={hit['genotype']} (derived: excludes {node.get('haplogroup')})")
            return "ancestral", n_der, n_anc, evidence
    required = NODE_REQUIRES.get(node.get("haplogroup", ""), ())
    if n_der and required:
        if any(state.get(r) is False for r in required):
            # the node's own marker reads ancestral: the derived marker that is shared with another lineage does not make this node
            return "ancestral", n_der, n_anc, evidence
        if any(r not in state for r in required):
            # the node's own marker was not read: the shared one cannot confirm the node alone
            return "not_found", 0, 0, evidence
    if n_der:
        return "derived", n_der, n_anc, evidence
    if n_anc:
        return "ancestral", n_der, n_anc, evidence
    return "not_found", 0, 0, evidence


def _mt_entry(node: dict, status: str, n_der: int, evidence: list[str]) -> dict:
    return {
        "haplogroup": node["haplogroup"],
        "snp_name": node["snp_name"],
        "rsids": node.get("rsids", []),
        "pos": node.get("pos"),
        "snp_status": "confirmed" if status == "derived" else "inferred",
        "n_derived": n_der,
        "found_genotype": (evidence[0].split("=", 1)[1].split(" ")[0]
                           if evidence else ""),
        "evidence": evidence,
        "description": node.get("description", ""),
        "migration": node.get("migration", ""),
        "further": node.get("further", ""),
    }


def _mt_walk(node: dict, snps_df, prefix: list[dict], depth: int = 0):
    """Walk the maternal tree, returning (path, status).

    Mirrors the Y-DNA walker deliberately, including its central rule: never
    descend past a node unless a marker below it is genuinely confirmed, so
    the reported lineage can never run deeper than the evidence. Returns None
    when a node is excluded by an ancestral call.
    """
    if depth > 20:
        return prefix, "max_depth"
    status, n_der, _n_anc, evidence = _mt_lookup(node, snps_df)
    if status == "ancestral" and node.get("markers"):
        return None
    entry = _mt_entry(node, status, n_der, evidence)
    path = [*prefix, entry]
    children = node.get("children", [])
    if not children:
        return path, ("resolved" if status == "derived" else "chip_gap")

    confirmed, gaps = [], []
    for child in children:
        cs, cder, _ca, _ce = _mt_lookup(child, snps_df)
        if cs == "derived":
            confirmed.append((child, cder))
        elif cs == "not_found":
            gaps.append(child)

    if confirmed:
        confirmed.sort(key=lambda x: -x[1])
        if len(confirmed) > 1:
            # One person, one maternal line. Two confirmed sibling branches
            # cannot both be true, and silently picking one would hide a real
            # data problem.
            entry["contradiction"] = [c["haplogroup"] for c, _ in confirmed]
        res = _mt_walk(confirmed[0][0], snps_df, path, depth + 1)
        return res if res else (path, "resolved")

    best, best_below = None, 0
    for child in gaps:
        res = _mt_walk(child, snps_df, path, depth + 1)
        if not res:
            continue
        below = sum(1 for n in res[0][len(path):] if n["snp_status"] == "confirmed")
        if below > best_below:
            best_below, best = below, res
    if best and best_below:
        return best
    return path, ("resolved" if status == "derived" else "chip_gap")


def _classify(matched: list[dict]) -> tuple:
    """From the set of confirmed-derived markers, pick the most-specific
    haplogroup call. Returns (haplogroup, confidence)."""
    derived_haplogroups: list[str] = []
    for m in matched:
        if m["status"] == "derived":
            # marker['defines'] may contain "/" — take the first clean token
            defines = m["defines"]
            token = defines.split()[0].split("/")[0]
            derived_haplogroups.append(token)

    if not derived_haplogroups:
        return "Unknown", "low"

    # Priority order from most-specific subclade to broadest macro
    priority = ["K", "V", "I", "W", "X", "T", "J", "H", "HV", "U", "R", "N", "M", "L"]
    for hg in priority:
        if hg in derived_haplogroups:
            # AN ANCESTRAL MARKER IS NOT SUPPORT FOR THE CALL.
            #
            # This counted `("derived", "ancestral")` together, so every
            # marker that resolved at all raised confidence -- including the
            # ones saying "you are NOT in this branch". Exclusion is not
            # evidence for the haplogroup that was called.
            #
            # It read as harmless while only a handful of markers resolved
            # from a chip. Once the reference-block back-fill began
            # materializing the panel, 19 of 20 markers resolve on a whole
            # genome and nearly all are reference-matching, so the >=3
            # threshold was met by ancestral calls alone and every WGS run
            # pinned to "high" -- reported as "H (high confidence) from 4
            # derived / 19 matched", which states its own problem.
            #
            # It bites hardest where this panel is weakest: the rCRS is
            # itself a haplogroup-H mitochondrion, so at several validated
            # positions reference IS the derived allele, and H is what a
            # reference-matching genome collapses toward. Counting those
            # matches as support made the least-informative outcome the
            # most confident one.
            #
            # Derived markers only. `not_tested_branches` and
            # `under_resolved` already disclose which branches the panel
            # could not test, so a thin call now reads thin in both places.
            # AND SUPPORT MUST BE FOR THIS NODE, NOT THE PATH TO IT.
            #
            # `derived_haplogroups` holds one token per derived marker, so
            # its count for `hg` is how many markers actually define the
            # haplogroup being reported. The rest define ancestors -- R, N,
            # HV on the way to H -- and confirm the lineage without
            # discriminating the terminal call at all. Totaling them
            # produced "H (high confidence) from 4 derived" where a single
            # marker distinguished H from its siblings.
            support = sum(1 for m in matched if m["status"] == "derived")
            for_this_node = derived_haplogroups.count(hg)
            if for_this_node >= 2 and support >= 3:
                confidence = "high"
            elif for_this_node >= 1:
                confidence = "moderate"
            else:
                confidence = "low"
            return hg, confidence

    return derived_haplogroups[0], "low"


def _tree_nodes(node: dict, out: list | None = None) -> list[dict]:
    """Every node in the phylogeny, root first."""
    out = [] if out is None else out
    out.append(node)
    for child in node.get("children", []):
        _tree_nodes(child, out)
    return out


def _callset_shape(snps_df) -> str:
    """"gvcf" / "variant_only" / "other" -- what this file can assert.

    A gVCF states homozygous-reference positions as reference blocks, and
    `core/genome_input.py` materializes a row for each marker inside one.
    A VARIANT-ONLY callset carries no blocks at all, so a marker sitting
    at the rCRS base produces no row and cannot be distinguished from a
    marker that was never covered.

    That distinction is not ours to collapse. `core/callable_regions.py`
    exists precisely for it and is explicit that a mask is opt-in,
    "because 'this locus is confidently reference' is a claim the producer
    has to make, not one the pipeline may assume". Absent such a mask the
    honest answer is that the lineage was not callable from this input --
    not a haplogroup of "Unknown", which reads as a result.
    """
    try:
        from core import assay as _assay
        kind = _assay.assay_of(snps_df)
    except ImportError:
        return "other"
    if kind != "wgs":
        return "other"
    try:
        src = snps_df["source"].astype(str)
        if src.str.contains("refblock", case=False, na=False).any():
            return "gvcf"
    except (AttributeError, KeyError, TypeError):
        return "other"
    return "variant_only"


def _no_data_message(snps_df) -> str:
    """Why no mtDNA marker was readable, in terms of the assay that was run.

    "No mtDNA SNPs found on this chip — most autosomal arrays include few or no
    mtDNA markers" is a true and useful sentence about an array and a false one
    about a 30x whole genome, which sequences the mitochondrion at far higher
    depth than the nuclear genome. Blaming the chip there sends the reader off
    to buy a test they already own, and hides an ingestion gap behind a
    plausible biological excuse.
    """
    # `_assay` must not be referenced outside the try: if the import itself
    # raises, the name is never bound and the comparison below raises
    # NameError -- inside the call `pipeline.py` wraps in a bare
    # `except Exception`, which would surface as "mtDNA analysis failed" and be
    # indistinguishable from every other route to "Unknown". The literal is the
    # same string `core.assay` exports.
    kind = None
    try:
        from core import assay as _assay
        kind = _assay.assay_of(snps_df)
    except ImportError:
        kind = None
    if kind == "wgs":
        return (
            "No mitochondrial rows reached this module, although the input is "
            "whole-genome sequencing, which normally covers the mitochondrion at "
            "high depth. Either the callset genuinely contains no chrM records or "
            "they were dropped before this point — this module sees only the "
            "parsed genome and cannot tell which. It is not a limitation of the "
            "assay. Treat the maternal lineage as untested rather than absent."
        )
    return (
        "No mtDNA SNPs found on this chip — most autosomal arrays include "
        "few or no mtDNA markers."
    )


def _unobserved_children(node: dict, snps_df) -> list[dict]:
    """Clades directly below `node` whose defining markers this file never
    spoke about at all.

    THE DIFFERENCE THIS RECORDS. A walk halts at a node for two reasons that
    look identical in the output and are not: every child was tested and
    excluded, or no child could be tested. The Y module has always reported the
    second as `not_tested`/`under_resolved`; this one reported nothing, so a
    lineage truncated by missing data was presented exactly like a resolved one.

    That is how a haplogroup-H genome comes back as HV. On a 30x WGS callset
    only 4 of this panel's 20 positions are materialized into `snps_df`, and
    7028 -- the single marker separating H from HV -- is not among them. The
    walk stops at HV having never asked the H question, and says so nowhere.
    """
    out: list[dict] = []
    for child in node.get("children", []):
        status, _d, _a, _e = _mt_lookup(child, snps_df)
        if status != "not_found":
            continue
        out.append({
            "haplogroup": child["haplogroup"],
            "snp_name": child.get("snp_name", child["haplogroup"]),
            "positions": [m[2] for m in child.get("markers", []) if m[2]],
            "description": child.get("description", ""),
            # `report/renderers.py` reads `further` off the Y module's
            # not-tested entries; same shape here so the same renderer works.
            "further": child.get("further", ""),
        })
    return out


def _assay_noun(snps_df) -> str:
    """"chip" / "sequencing" / "input data" for this frame.

    Carried onto the result because `report/renderers.py` renders the
    mitochondrial section from that dict and never sees the frame. Its
    wording was fixed to chip vocabulary -- "No mitochondrial-DNA SNPs
    were detected on this chip", "N mtDNA SNPs available on this chip" --
    which names an assay a 30x run did not use.
    """
    try:
        from core.assay import assay_of, noun
        return noun(assay_of(snps_df))
    except ImportError:
        return "input data"


def analyze_mt_haplogroup(snps_df: pd.DataFrame) -> "MtResult":
    """Walk MTDNA_MARKERS against the parsed SNPs and return a result dict."""
    mt_df = _mito_rows(snps_df)
    mt_count = len(mt_df)

    matched_markers: list[dict] = []
    for marker in MTDNA_MARKERS:
        hit = _find_marker(snps_df, marker)
        if hit is None:
            continue
        matched_markers.append({
            "name": marker["name"],
            "haplogroup_marker": f"{marker['name']} → {marker['defines']}",
            "rsid": hit["rsid"],
            "genotype": hit["genotype"],
            "is_derived": hit["is_derived"],
            "status": "derived" if hit["is_derived"] else "ancestral",
            "defines": marker["defines"],
            "description": marker["description"],
        })

    _shape = _callset_shape(snps_df)
    if not matched_markers and _shape == "variant_only":
        # Rows exist on chrM, so this is not the no-data case, but not one
        # marker resolved and the file cannot assert reference anywhere.
        # Reported through the same shape as no_data so the renderer shows
        # the explanatory panel instead of presenting "Unknown" as a call.
        return {
            "assay_noun": _assay_noun(snps_df),
            "status": "no_data",
            "not_callable_reason": "variant_only_callset",
            "haplogroup": "Unknown",
            "confidence": "low",
            "matched_markers": [],
            "path": [],
            "haplogroup_path": "Unknown",
            "terminal_haplogroup": "Unknown",
            "walk_status": "no_data",
            "chip_gaps": [],
            "contradictions": [],
            "n_branch_points": 0,
            "n_confirmed_branch_points": 0,
            "mt_snp_count": int(mt_count),
            "migration": HAPLOGROUP_INFO["Unknown"]["migration"],
            "ancient_dna": "",
            "further_testing": HAPLOGROUP_INFO["Unknown"]["further_testing"],
            "message": (
                f"The maternal lineage was not callable from this input. It "
                f"carries {int(mt_count)} mitochondrial record(s) but no "
                f"reference blocks, so a marker sitting at the reference base "
                f"produces no row and cannot be told apart from a marker that "
                f"was never covered. This is a property of the callset, not of "
                f"the sequencing: re-emit chrM as a gVCF with reference blocks, "
                f"or supply a callable-region mask asserting coverage, and the "
                f"lineage resolves. Not a haplogroup of Unknown -- untested."),
        }

    if not matched_markers and mt_count == 0:
        return {
            "assay_noun": _assay_noun(snps_df),
            "status": "no_data",
            "haplogroup": "Unknown",
            "confidence": "low",
            "matched_markers": [],
            "path": [],
            "haplogroup_path": "Unknown",
            "terminal_haplogroup": "Unknown",
            "walk_status": "no_data",
            "chip_gaps": [],
            "contradictions": [],
            "not_tested_branches": [],
            "under_resolved": False,
            "n_branch_points": 0,
            "n_confirmed_branch_points": 0,
            "mt_snp_count": 0,
            "migration": HAPLOGROUP_INFO["Unknown"]["migration"],
            "ancient_dna": "",
            "further_testing": HAPLOGROUP_INFO["Unknown"]["further_testing"],
            "message": _no_data_message(snps_df),
        }

    # Walk the phylogeny for the full maternal chain. The flat classifier
    # below still produces the terminal label, so every existing consumer of
    # this result keeps working; the tree adds the branch points that label
    # was hiding.
    walk = _mt_walk(MT_TREE, snps_df, [])
    path, walk_status = walk if walk else ([], "chip_gap")
    haplogroup_path = " > ".join(n["haplogroup"] for n in path) or "Unknown"
    terminal = path[-1]["haplogroup"] if path else "Unknown"
    chip_gaps = [n["haplogroup"] for n in path
                 if n["snp_status"] != "confirmed" and n["haplogroup"] != "mt-MRCA"]
    contradictions = [{"at": n["haplogroup"], "branches": n["contradiction"]}
                      for n in path if n.get("contradiction")]

    haplogroup, _ = _classify(matched_markers)
    # Prefer the tree's terminal call when the walk actually confirmed
    # something: it respects the phylogeny, whereas the flat classifier picks
    # off a fixed priority list and cannot tell an R lineage from an X one.
    if terminal not in ("Unknown", "mt-MRCA") and any(
            n["snp_status"] == "confirmed" for n in path):
        haplogroup = terminal
    elif not any(n["snp_status"] == "confirmed" for n in path):
        # THE LABEL AND THE PATH MUST TELL ONE STORY. When the walk confirms
        # nothing, `_classify` could still return a label off its fixed
        # priority list -- so the result reported `haplogroup: "HV"` beside
        # `haplogroup_path: "mt-MRCA"`, and the report renders those in two
        # different places. The flat classifier is a fallback for the label,
        # not a licence to assert a clade the phylogeny walk could not reach.
        haplogroup = "Unknown"
    info = HAPLOGROUP_INFO.get(haplogroup, HAPLOGROUP_INFO["Unknown"])

    # WHY THE WALK STOPPED WHERE IT DID.
    # A terminal call is only as final as the questions that were asked below
    # it. `not_tested` lists the clades directly under the terminal node whose
    # defining markers this file never spoke about, and `under_resolved` says
    # the lineage may genuinely run deeper. Without this a starved panel is
    # indistinguishable from a resolved lineage: on 30x WGS the H marker at
    # 7028 is never materialized, so an H genome halts at HV and previously
    # reported plain "HV" with no hint that H was never on the table.
    terminal_node = None
    if path and terminal not in ("Unknown",):
        for cand in _tree_nodes(MT_TREE):
            if cand["haplogroup"] == terminal:
                terminal_node = cand
                break
    not_tested = _unobserved_children(terminal_node, snps_df) if terminal_node else []
    under_resolved = bool(not_tested) and haplogroup not in ("Unknown",)

    # Coverage / confidence. Confidence in a *called* haplogroup is driven by
    # how many DERIVED markers support it (ancestral markers only rule clades
    # out). Autosomal chips carry very few mtDNA markers, so we never claim
    # "high" without at least 3 confirming derived markers.
    n_derived = sum(1 for m in matched_markers if m["status"] == "derived")
    # SUPPORT FOR THE CALL, NOT FOR THE PATH TO IT. The comment above states
    # the right rule and `n_derived` did not implement it: it counts every
    # derived marker, including the ones defining ANCESTORS of the call. On a
    # reference-matching whole genome the derived set is T7028C -> H,
    # C12705T -> R, T14766C -> HV, T16223C -> R, so four derived markers were
    # reported as "H (high confidence)" while exactly ONE of them
    # distinguished H from its siblings. The other three confirm the lineage
    # and say nothing about the terminal node.
    #
    # This is the same direction as the rCRS trap: the reference IS an H
    # mitochondrion, so H is what a reference-matching genome collapses
    # toward, and the ancestral confirmations come for free. Requiring two
    # markers ON the called node keeps "high" for a genuinely resolved
    # lineage and downgrades the free-H case to moderate.
    n_for_call = sum(
        1 for m in matched_markers
        if m["status"] == "derived"
        and str(m.get("defines", "")).split()[0].split("/")[0] == haplogroup)
    n_expected = len(MTDNA_MARKERS)
    if haplogroup == "Unknown" or n_derived == 0:
        confidence = "low"
    elif contradictions:
        # MUTUALLY EXCLUSIVE SIBLING BRANCHES BOTH READ AS DERIVED. One
        # mitochondrion has one maternal lineage, so this is a data or
        # marker-definition problem, not a close call between two candidates.
        # The walk still reports its best path -- but at high confidence it
        # would read as a settled answer, which is the one thing it is not.
        # The Y module has downgraded on contradiction since it was written;
        # this one did not, and reported H at "high" while simultaneously
        # recording that HV and JT were both derived.
        confidence = "low"
    elif n_derived >= 3 and n_for_call >= 2:
        confidence = "high"
    elif n_derived >= 2 or n_for_call >= 1:
        confidence = "moderate"
    else:
        confidence = "low"

    # A TERMINAL CALL WITH UNTESTED CLADES BENEATH IT IS NOT A HIGH-CONFIDENCE
    # CALL. The derived markers may be plentiful and still leave the branch
    # point that matters unasked -- which is exactly the WGS failure: three
    # derived markers put the walk at HV at "high", while 7028, the one marker
    # that would have said H, had no row at all. "High" there is a claim about
    # evidence the module never saw.
    if under_resolved and confidence == "high":
        confidence = "moderate"

    return {
        "assay_noun": _assay_noun(snps_df),
        "status": "called" if haplogroup != "Unknown" else "low_resolution",
        "haplogroup": haplogroup,
        "confidence": confidence,
        "confidence_note": (
            f"{n_derived} derived (haplogroup-defining) marker(s) of "
            f"{len(matched_markers)} matched, out of {n_expected} on this panel. "
            # The panel is the binding limit, not the assay: 20 markers
            # are coarse whether they came from an array or a 30x run.
            "a haplogroup called from this 20-marker panel is coarse — "
            "full mtDNA sequencing is the gold standard."
            + ("  WARNING: mutually exclusive branches were both read as "
               "derived (" + "; ".join(f"{c['at']}: {'/'.join(c['branches'])}"
                                        for c in contradictions)
               + ") — one mitochondrion has one maternal lineage, so the "
                 "underlying genotypes or marker definitions are unreliable "
                 "here and this call should not be relied on."
               if contradictions else "")
            + (f"  The lineage may run deeper than {haplogroup}: "
               + ", ".join(
                   f"{c['haplogroup']} ({c['snp_name']}"
                   + (f" at rCRS {'/'.join(str(p) for p in c['positions'])}"
                      if c["positions"] else "")
                   + ")" for c in not_tested)
               + " could not be tested because this input carried no data at "
                 "their defining positions. The call stops here for lack of "
                 "evidence, not because those branches were ruled out."
               if not_tested else "")
        ),
        # Clades directly below the terminal call that this input could not
        # address, and whether the lineage may therefore run deeper. Y-DNA has
        # reported both since it was written; mtDNA reported neither.
        "not_tested_branches": not_tested,
        "under_resolved": under_resolved,
        # Full maternal lineage, root to terminal — the chain the Y-DNA
        # section has always shown and this one did not.
        "path": path,
        "haplogroup_path": haplogroup_path,
        "terminal_haplogroup": terminal,
        "walk_status": walk_status,
        "chip_gaps": chip_gaps,
        "contradictions": contradictions,
        "n_branch_points": len([n for n in path if n["haplogroup"] != "mt-MRCA"]),
        "n_confirmed_branch_points": len(
            [n for n in path if n["snp_status"] == "confirmed"]),
        "matched_markers": matched_markers,
        "n_markers_matched": len(matched_markers),
        "n_markers_derived": n_derived,
        "n_markers_expected": n_expected,
        "mt_snp_count": int(mt_count),
        "migration": info["migration"],
        "ancient_dna": info["ancient_dna"],
        "further_testing": info["further_testing"],
        "message": (
            f"mtDNA haplogroup called as {haplogroup} ({confidence} confidence) "
            f"from {n_derived} derived / {len(matched_markers)} matched markers."
        ),
    }

def reported_mt_haplogroup(mt_result: "MtResult | Mapping[str, Any] | None") -> str | None:
    """The maternal haplogroup a page shows: the whole-genome call from the reads where `combine_with_reads` chose it, else the
    panel call in `haplogroup`. Comparisons that need the panel's depth (the ancient-DNA panels, `within_call`) keep reading
    `haplogroup`; only what is printed reads this."""
    r = mt_result or {}
    return r.get("reported_haplogroup") or r.get("haplogroup")


def _reported_call(out: dict, full: dict | None, scan_reason: str | None) -> tuple[str | None, str, str]:
    """(haplogroup to show, "whole_genome" or "panel", the plain-words reason). 2026-11-12.

    The whole-genome call is shown when the read scan named one and nothing the program already checks argues against it:
    Haplocheck found no mix of two mitochondrial genomes, the mean depth reaches `core.mito_reads.MIN_DEPTH_FOR_CALLS`, and it
    does not contradict the panel call. Otherwise the panel's coarser call is shown, and the reason says which check stopped it.
    HaploGrep's match quality is printed beside the call and not gated on: the program has no sourced cut-off for it."""
    from core.mito_reads import MIN_DEPTH_FOR_CALLS

    panel = out.get("haplogroup") if out.get("status") != "no_data" else None
    panel = None if panel in (None, "", "Unknown") else panel
    f = full or {}
    hg = f.get("haplogroup")
    if not hg:
        why = (f"The whole-mitochondrial-genome scan of the reads named no haplogroup ({scan_reason})"
               if scan_reason else "The whole-mitochondrial-genome scan of the reads named no haplogroup")
        return panel, "panel", (f"{why}, so this is the 20-position marker panel's call." if panel else f"{why}.")
    depth = f.get("mean_depth")
    stop = None
    if f.get("contamination") == "YES":
        stop = (f"the contamination check found a possible mix of two mitochondrial genomes, so the whole-genome call "
                f"{hg} may be wrong")
    elif isinstance(depth, int | float) and depth < MIN_DEPTH_FOR_CALLS:
        stop = (f"the reads cover the mitochondrial genome at {depth:g}x, below the {MIN_DEPTH_FOR_CALLS}x this program "
                f"needs for whole-genome calls, so {hg} is not relied on")
    elif f.get("within_call") is False:
        stop = (f"the whole-genome call {hg} does not fall within {panel}, so the two calls disagree and neither is "
                f"shown as the finer one")
    if stop:
        if panel:
            return panel, "panel", f"This shows the 20-position marker panel's call {panel}, not {hg}: {stop}."
        return None, "panel", f"No maternal haplogroup is shown: {stop}, and the marker panel could not call the lineage."
    if panel is None:
        tail = "the marker panel could not call the lineage from this input."
    elif f.get("within_call") is True:
        tail = f"it falls within {panel}, the 20-position marker panel's call."
    else:
        tail = f"the 20-position marker panel's call is {panel}; whether {hg} falls within it cannot be checked at the panel's depth."
    return hg, "whole_genome", f"{hg} is the whole-mitochondrial-genome call from your reads; {tail}"


def combine_with_reads(file_result: "MtResult", reads_result: "MtResult | None", full_call: dict | None,
                       scan_reason: str | None = None) -> "MtResult":
    """The maternal-lineage result for a run with an alignment attached. 2026-11-07, decision D-040.

    A variant-only VCF lists no reference mitochondrial sites, so `analyze_mt_haplogroup` cannot call the lineage from it
    (status "no_data"), while the reads of the same person can. When that happens and `reads_result` (this same engine run on
    the panel positions read from the alignment, `ancestry.ancient_dna_reads.mt_from_reads`) made a call, the result is the
    reads' call, labeled `source` "reads", with the file's own reason kept in `file_message`. A call the file did make is kept.

    `full_call` is the whole-mitochondrial-genome haplogroup the read scan named (HaploGrep 3 on mutserve's calls,
    `core.mito_reads`): far finer than this panel, so it is attached as `full_haplogroup`, with `within_call` saying whether
    it falls inside the panel call (True / False), or None when the two cannot be compared at the panel's depth (the
    comparison tree does not hold every lineage). `haplogroup` stays the panel call, because the comparisons run at the
    panel's depth.

    What the report shows (2026-11-12): `reported_haplogroup` is the whole-genome call when the read scan supports it, else
    the panel call; `reported_from` says which ("whole_genome" / "panel"), and `reported_note` says why in plain words,
    including `scan_reason` (the read scan's own reason) when it named no haplogroup. Before this, only one line of the
    mtDNA section printed the whole-genome call and every other surface showed the panel's "H" with no reason."""
    from ancestry.ancient_dna import MT_PARENT, mt_lineage, mt_within

    out: dict[str, Any] = dict(file_result)
    out["source"] = "file"
    if file_result.get("status") == "no_data" and reads_result and reads_result.get("status") not in (None, "no_data"):
        out = dict(reads_result)
        out["source"] = "reads"
        out["file_message"] = file_result.get("message", "")
        out["message"] = (f"mtDNA haplogroup called from the reads as {out.get('haplogroup')} "
                          f"({out.get('confidence')} confidence), from {out.get('positions_read', 0)} panel positions read "
                          f"from the alignment; the variant file could not call it.")
    hg = (full_call or {}).get("haplogroup")
    if hg:
        panel = out.get("haplogroup") if out.get("status") != "no_data" else None
        lin = mt_lineage(hg)
        if not panel or panel == "Unknown":
            within = None
        elif panel in MT_PARENT and lin and lin != "other":
            within = mt_within(lin, panel)
        elif panel == "L":
            within = hg.startswith("L")
        else:
            within = None
        out["full_haplogroup"] = {**(full_call or {}), "within_call": within}
    shown, basis, note = _reported_call(out, out.get("full_haplogroup"), scan_reason)
    if shown:
        out["reported_haplogroup"] = shown
    out["reported_from"] = basis
    out["reported_note"] = note
    return cast("MtResult", out)


def _sync_flat_markers() -> None:
    """Make the flat marker list agree with the tree, by construction.

    `MTDNA_MARKERS` and `MT_TREE` are two views of one marker set, and a test
    has always asserted they agree. Rewiring the tree onto the validated
    registry without rebuilding this list left the two describing different
    alleles at the same position -- which is the exact class of silent
    disagreement the registry exists to prevent.
    """
    from core.mt_markers import for_haplogroup, load

    by_pos = {m["pos"]: m for m in MTDNA_MARKERS}

    def walk(node):
        for (name, rsids, pos, derived, ancestral) in node.get("markers") or []:
            entry = by_pos.get(pos)
            if entry is None:
                by_pos[pos] = {
                    "name": name, "pos": pos, "rsids": list(rsids),
                    "derived": derived, "ancestral": ancestral,
                    "defines": node["haplogroup"], "level": "major",
                    "description": f"{node['haplogroup']}-defining marker.",
                }
            else:
                entry.update({"name": name, "derived": derived,
                              "ancestral": ancestral,
                              "defines": node["haplogroup"],
                              "rsids": list(rsids)})
        for child in node.get("children") or []:
            walk(child)

    walk(MT_TREE)

    # Drop any flat entry the screened tree no longer carries: a marker
    # refused for misplacing the rCRS must not survive in a second list.
    live = set()

    def collect(node):
        for m in node.get("markers") or []:
            live.add(m[2])
        for c in node.get("children") or []:
            collect(c)

    collect(MT_TREE)
    MTDNA_MARKERS[:] = [by_pos[p] for p in sorted(by_pos) if p in live]


_sync_flat_markers()
