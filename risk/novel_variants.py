# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Novel / Rare-Variant Computational Screening — Phase 3 (WGS/VCF)
================================================================

Phase 2 (``clinical_variants.py``) screens a VCF against *known* ClinVar variants.
It says nothing about the millions of variants ClinVar has not classified. Phase 3
fills that gap: for every protein-altering variant the sample carries that is **not**
already a ClinVar P/LP hit, look it up in offline, tabix-indexed **computational
predictors of protein damage** and report what each one established — always
labeled as **computational predictions, never clinical calls**.

WHAT THESE PREDICTORS DO AND DO NOT SAY. AlphaMissense estimates whether a
missense substitution impairs PROTEIN FUNCTION. It does not estimate clinical
pathogenicity, it is not an ACMG classification, and its own class name
"likely_pathogenic" is model vocabulary that this module deliberately does not
print through. Clinical significance is reported as UNKNOWN for every variant
in this screen, by construction: the screen runs only on variants the ClinVar
pass already excluded, so nothing reaching it carries a clinical assertion.

FREQUENCY IS EVIDENCE AND ITS ABSENCE IS NOT. A variant may be described as
rare or unobserved ONLY where a population database was actually consulted and
answered for that exact allele. "No gnomAD table installed", "no record at this
position" and "record present but a different alternate allele" are three
different facts, and only the last two support a statement about rarity. See
``FrequencyEvidence``.

Predictor registry (pluggable, each independently graceful):
  * **AlphaMissense** (CC BY 4.0 — commercial-OK) — missense protein-damage
    predictor. The only predictor whose table ships resolvable in this repo.
  * **gnomAD** (open) — population allele frequency. Without it NO rarity
    statement is made about any variant.
  * **REVEL / CADD** — additional missense predictors; non-commercial.
  * **SpliceAI** — splice prediction. Splice variants are reported ONLY when
    this table is present; AlphaMissense is a missense predictor and is never
    credited with a splice call.

Everything is queried by ``chrom:pos:ref:alt`` via ``pysam``/tabix — no Ensembl VEP.
If ``pysam`` or a predictor table is missing, the module degrades gracefully (it
never blocks the chip path, which has no need of it).

Educational screening, NOT a clinical diagnostic test.
"""

from __future__ import annotations

import re
from collections.abc import Callable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from core.paths import reference_dir

# Reuse the strand/indel-normalization + zygosity helpers from Phase 2 so the two
# modules agree on what "the same variant" and "carries this allele" mean.
from . import hard_regions as _hard_regions
from . import predictor_coverage
from .clinical_variants import _norm_chrom, norm_key, zygosity_for_alt

# .parent.parent: moved into the risk package, but reference/ stays at the
# repository root. Left at .parent these resolve inside risk/ and every
# consumer degrades quietly on a missing directory — so nothing raises
# and the screen silently reports no findings.
SCRIPT_DIR = Path(__file__).parent.parent
REFERENCE_DIR = reference_dir()   # under GENOMELENS_HOME (core/paths.py), this checkout unless set

try:                                    # pysam ships arm64 wheels; optional dep.
    import pysam
    _HAVE_PYSAM = True
except ImportError:                     # pragma: no cover - import guard
    pysam = None
    _HAVE_PYSAM = False

# ── thresholds (documented, adjustable) ───────────────────────────────────────
_REVEL_DAMAGING = 0.5           # REVEL ≥ 0.5 ≈ likely pathogenic
_CADD_DAMAGING = 20.0           # CADD PHRED ≥ 20 = top 1% most deleterious
_SPLICEAI_DELTA = 0.5           # SpliceAI Δ ≥ 0.5 = likely splice-altering
_RARE_AF = 0.01                 # ≤ 1% = rare
_VERY_RARE_AF = 0.001           # ≤ 0.1% = very rare
_COVERAGE_BUILD_AFTER = 200_000   # carried SNVs after which a genome-sized input is taken as certain and a missing position index is made (risk/predictor_coverage.py)
_COVERAGE_RECHECK_EVERY = 250_000   # and how often, after that, a run looks again for an index another process was making

_CHROM_ORDER = {**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24, "MT": 25}

_NEGATIVE_DISCLAIMER = (
    "No result here means 'no predictor flagged a carried variant as damaging to "
    "protein function' — NOT 'no risk'. This is a COMPUTATIONAL screen: predictors "
    "(AlphaMissense, REVEL, CADD, SpliceAI) estimate protein damage, they do not "
    "diagnose. It covers only single-nucleotide variants present in your file, "
    "excludes anything already in the ClinVar screen, and does not confirm any "
    "finding. It is a hypothesis-generating screen, not a clinical test.")

_DISCLAIMER = (
    "Computational predictions of protein damage only. A damaging prediction is a "
    "statistical estimate from a machine-learning model about PROTEIN FUNCTION, "
    "not a clinical determination about a person — most variants predicted "
    "damaging are not disease-causing. Clinical significance for every variant in "
    "this screen is UNKNOWN. Where population frequency could not be established, "
    "no claim of rarity is made. Nothing here should change medical decisions "
    "until confirmed in an accredited diagnostic laboratory and discussed with a "
    "board-certified genetic counselor.")

#: Description of what the screen covers, built from the predictors that
#: actually resolved. Naming a coverage the tables cannot deliver -- "missense
#: and splice" on a machine with no SpliceAI table -- is a claim, not a label.
def screen_scope(splice_present: bool, gnomad_present: bool) -> str:
    scope = "single-nucleotide missense variants"
    if splice_present:
        scope += " and splice-region variants"
    if gnomad_present:
        scope += ", screened against gnomAD population frequency"
    else:
        scope += ("; no population-frequency database was available, so no "
                  "variant in this run is described as rare")
    return scope



# ── gene assignment for predicted variants ────────────────────────────────────
#
# A predicted variant used to reach the economics with no gene symbol, so every
# one of them routed to the same generic bucket regardless of where it landed.
# The gene is recoverable two ways, and they are NOT equally good:
#
#   1. UniProt accession, carried in the AlphaMissense row itself. This is a
#      real assignment: the predictor scored a specific protein and says which.
#   2. Coordinate falling inside a gene's span. This is a GUESS. Gene spans are
#      not exon models, so an intronic position, or one inside an overlapping
#      gene, is assigned confidently and wrongly.
#
# Both are recorded, and which one answered is recorded with them, because a
# reader deciding whether to trust a gene label needs to know whether it came
# from the predictor or from arithmetic on an interval.
#
# The accession map is DERIVED, not transcribed. It comes from joining this
# repository's own ClinVar and AlphaMissense tables on coordinates and taking
# the most frequent accession per gene over ~60 supporting positions — first-hit
# picked a non-canonical MLH1 isoform, majority vote gives P40692. Every entry
# below reproduces from local data; none is from memory.
UNIPROT_TO_GENE: dict[str, str] = {
    'P04114': 'APOB',
    # Refused genes need an accession too: a gene that cannot be recognized
    # from a predictor row cannot be WITHHELD either, so the cited refusals
    # in `gene_anchors.NOT_VALUED_GENES` would never fire. Accessions taken
    # from `data/uniprot_gene_map.tsv.gz`, not from recall -- a wrong
    # accession here mislabels a variant as the wrong gene.
    'P00734': 'F2',
    'P12259': 'F5',
    'P42898': 'MTHFR',
    'P38398': 'BRCA1',
    'P51587': 'BRCA2',
    'Q12809': 'KCNH2',
    'P51787': 'KCNQ1',
    'P01130': 'LDLR',
    'P40692': 'MLH1',
    'P43246': 'MSH2',
    'P52701': 'MSH6',
    'Q14896': 'MYBPC3',
    'P12883': 'MYH7',
    'Q86YC2': 'PALB2',
    'Q8NBP7': 'PCSK9',
    'P54278': 'PMS2',
    'P06400': 'RB1',
    'P07949': 'RET',
    'Q14524': 'SCN5A',
    'P04637': 'TP53',
}


# The 18 entries above stay as an override, but they cover the ACMG-actionable
# genes and nothing else. That is adequate for a targeted chip export and badly
# insufficient for a whole genome, where predicted-damaging variants turn up
# right across the exome. With only those accessions plus a 2.0 Mb coordinate
# index — 0.065% of the genome — essentially nothing gets a gene name. Measured
# on a real 30x whole genome: 40 of 40 examined predictions came back
# unassigned and collapsed into a single indistinguishable
# "predicted-pathogenic" row, because the report deduplicates on display
# name and every one of them rendered alike.
#
# So the accession map is backed by UniProt's reviewed (Swiss-Prot) human
# proteome, shipped as data/uniprot_gene_map.tsv.gz: accession -> primary gene
# symbol, 20,283 entries, 126 KB. It covers 99.5% of the accessions
# AlphaMissense actually emits (measured over 826 distinct accessions). UniProt
# is CC BY 4.0; provenance is recorded in data/PROVENANCE.md.
_UNIPROT_MAP_PATH = SCRIPT_DIR / "data" / "uniprot_gene_map.tsv.gz"
_uniprot_map_cache: dict[str, str] | None = None


#: The sentence every finding begins its `interpretation` with (the data keeps it on each finding; the report prints it once, above the cards: RC7 G7 X-03).
STANDARD_INTERPRETATION = ("Computational prediction of protein damage only. AlphaMissense "
                           "estimates whether a missense substitution impairs protein "
                           "function; it does not establish that this variant causes disease "
                           "in any person.")

def _load_uniprot_map() -> dict[str, str]:
    """Accession -> primary gene symbol, read once. Empty dict if the file is absent.

    Absent is a real state, not an error: the map is a convenience file and the
    curated overrides still answer for the ACMG genes without it. It degrades to
    the old behavior rather than raising mid-scan.
    """
    global _uniprot_map_cache
    if _uniprot_map_cache is not None:
        return _uniprot_map_cache
    import gzip as _gz
    out: dict[str, str] = {}
    try:
        with _gz.open(_UNIPROT_MAP_PATH, "rt") as fh:
            for line in fh:
                acc, _, sym = line.partition("\t")
                acc, sym = acc.strip().upper(), sym.strip()
                if acc and sym:
                    out[acc] = sym
    except OSError:
        out = {}
    _uniprot_map_cache = out
    return out


def gene_for_uniprot(uniprot: str) -> str:
    """Gene symbol for a UniProt accession, or "" if nothing maps it.

    The curated map wins wherever it has an entry: it was resolved against this
    repository's own tables and picks canonical isoforms deliberately (P40692
    for MLH1, not the non-canonical isoform a first-hit join returns). UniProt's
    reviewed proteome answers everything else. Isoform suffixes ("P38398-2") are
    stripped first, since every isoform of an accession belongs to one gene.
    """
    acc = (uniprot or "").strip().upper()
    if not acc:
        return ""
    acc = acc.split("-", 1)[0]
    return UNIPROT_TO_GENE.get(acc) or _load_uniprot_map().get(acc, "")


def _window_gene(build: str, chrom: str, pos: int) -> str:
    """Gene whose span contains this position, or "". A guess, not an assignment."""
    try:
        from core.genome_input import _build_acmg_index
    except ImportError:
        return ""
    idx = _build_acmg_index(build)
    c = chrom[3:] if str(chrom).lower().startswith("chr") else str(chrom)
    for (start, end, gene) in idx.get(c, ()):
        if start <= int(pos) <= end:
            return gene
    return ""


# ── predictor registry ────────────────────────────────────────────────────────

# Filename tokens that identify which reference build a predictor table is keyed
# on. Every table this module reads is coordinate-keyed, so a table for the wrong
# build does not degrade gracefully — it answers a different question. A GRCh37
# position looked up in an hg38 table returns None wherever the coordinate is
# unused (silent under-detection) and, where the coordinate happens to be valid
# in hg38 for some other variant, returns THAT variant's score. Nothing about the
# result says it is misattributed.
#
# Worked example from this repository's own tables — APOE rs429358, whose GRCh37
# and GRCh38 positions are both real coordinates:
#     lookup 19:45411941 (its GRCh37 position) in AlphaMissense_hg38 -> None
#     lookup 19:44908684 (its GRCh38 position) in AlphaMissense_hg38 -> 0.0365
# Before this map existed, ``resolve()`` took the first glob hit and the ``build``
# argument was checked for membership in ("grch37","grch38") and then never used,
# so a GRCh37 whole genome was scored against whichever table happened to be on
# disk. The only table setup.py downloads by default is hg38.
_BUILD_TOKENS: dict[str, tuple[str, ...]] = {
    "grch37": ("hg19", "grch37", "b37"),
    "grch38": ("hg38", "grch38", "b38"),
}


def table_build(path: str) -> str | None:
    """Which build a predictor table FILENAME declares, or None if it is silent.

    A table that names no build cannot be checked, which is itself worth
    distinguishing from one that names a conflicting build: the first is
    unverifiable, the second is wrong.

    Only the file name is read (E-266). The folders above it belong to the
    machine, not to the table: a home folder, a drive or a temporary folder
    named for a build (`hg19-projects`, `b37`) used to change what every table
    under it declared, and the first build in the map wins, so a GRCh38 table
    read as GRCh37 and was ACCEPTED for a GRCh37 genome. The registry's globs
    are not recursive, so a table is always a file directly in its own folder
    and no folder of its own can carry a build.
    """
    name = re.split(r"[\\/]", str(path))[-1].lower()
    for build, tokens in _BUILD_TOKENS.items():
        if any(t in name for t in tokens):
            return build
    return None


class Predictor:
    """One pluggable pathogenicity predictor backed by a tabix-indexed table."""

    def __init__(self, name: str, axis: str, license: str, commercial_ok: bool,
                 parse: Callable[[list[list[str]], str, str], float | None],
                 subdir: str = "", glob: str = "", remote_url: str = ""):
        self.name = name
        self.axis = axis                 # 'missense' | 'splice' | 'rarity'
        self.license = license
        self.commercial_ok = commercial_ok
        self._parse = parse
        self.subdir = subdir
        self.glob = glob
        self.remote_url = remote_url
        self._tabix = None               # (TabixFile, chrom_fmt) once opened
        self.source = ""
        self.build = ""                  # build of the resolved table, if declared
        self.reject_reason = ""          # why resolve() refused, for the caller
        self.coverage = None             # CoverageIndex of the positions the table has rows for (risk/predictor_coverage.py), once known
        self._contig_of: dict[str, str] = {}   # a chromosome as the caller names it -> the table's own name for it

    # -- table resolution + open ------------------------------------------------
    def resolve(self, build: str = "") -> bool:
        """Locate + open the table for ``build``, refusing a mismatched one.

        ``build`` is the reference build of the *input genome*. A table keyed on
        a different build is not a degraded answer, it is an answer about other
        variants, so this refuses instead of scoring and records why in
        ``reject_reason``. Passing no build keeps the old first-hit behavior,
        which only the license manifest needs.
        """
        self.reject_reason = ""
        if not _HAVE_PYSAM:
            self.reject_reason = "pysam not installed"
            return False
        path = None
        d = REFERENCE_DIR / self.subdir
        if d.is_dir() and self.glob:
            hits = sorted(str(h) for h in d.glob(self.glob))
            if build and hits:
                # Prefer a table whose filename declares the input's build. A
                # table that declares nothing stays eligible — unverifiable is
                # not the same as wrong — but a declared conflict is fatal.
                matching = [h for h in hits if table_build(h) == build]
                silent = [h for h in hits if table_build(h) is None]
                if matching:
                    path = matching[0]
                elif silent:
                    path = silent[0]
                else:
                    wrong = sorted({table_build(h) or "?" for h in hits})
                    if self.name == "gnomAD":
                        # the gnomAD table has its own setup command: `--predictors` installs the AlphaMissense table for the build but the GRCh38 gnomAD table
                        # only (E-872, E-876). The reason still starts with the predictor's name; `frequency_screen_reason` reads that.
                        self.reject_reason = (
                            f"{self.name} table on disk is keyed on "
                            f"{'/'.join(wrong)} but the input genome is {build}; "
                            f"refusing to score coordinates against the wrong "
                            f"build (run `python setup.py --gnomad "
                            f"--build {build}`)")
                        return False
                    self.reject_reason = (
                        f"{self.name} table on disk is keyed on "
                        f"{'/'.join(wrong)} but the input genome is {build}; "
                        f"refusing to score coordinates against the wrong "
                        f"build (run `python setup.py --predictors "
                        f"--build {build}`)")
                    return False
            elif hits:
                path = hits[0]
        if path is None and self.remote_url:
            # NO GENOMIC COORDINATE LEAVES THIS MACHINE (project, 2026-09-28): a
            # remote tabix query sends the person's variant positions to an
            # external server; refused, whatever the configuration
            self.reject_reason = (f"{self.name}: remote table refused (a remote query would "
                                  "send variant positions off this machine); use a local table")
            return False
        if False and path is None and self.remote_url:
            if build and table_build(self.remote_url) not in (None, build):
                self.reject_reason = (
                    f"{self.name} remote table is keyed on "
                    f"{table_build(self.remote_url)}, input genome is {build}")
                return False
            path = self.remote_url          # pysam/htslib can open http(s) + .tbi
        if path is None:
            self.reject_reason = f"no {self.name} table found"
            return False
        self._tabix = _open_tabix(path)
        self.source = path
        self.build = table_build(path) or ""
        if self._tabix is None:
            self.reject_reason = f"could not open {path}"
            return False
        return True

    def lookup(self, chrom: str, pos: int, ref: str, alt: str) -> float | None:
        if self._tabix is None:
            return None
        if self.coverage is not None:
            # A position the table has no row for returns nothing from a fetch; the index says so without one.
            contig = self._contig_of.get(chrom)
            if contig is None:
                contig = self._contig_of[chrom] = self._tabix[1](chrom)
            if not self.coverage.contains(contig, pos):
                return None
        rows = _fetch(self._tabix, chrom, pos)
        if not rows:
            return None
        try:
            return self._parse(rows, ref.upper(), alt.upper())
        except AttributeError:
            return None


def _open_tabix(path: str):
    """Open a tabix file (local path or http(s) URL) and return
    ``(TabixFile, chrom_fmt)`` where ``chrom_fmt`` maps a plain chrom to the
    table's own naming ('1' vs 'chr1'), or None on failure."""
    try:
        tbx = pysam.TabixFile(str(path))
        contigs = set(tbx.contigs)
    except OSError:
        return None

    def fmt(chrom: str) -> str:
        c = _norm_chrom(chrom)
        if c in contigs:
            return c
        if f"chr{c}" in contigs:
            return f"chr{c}"
        if c == "MT" and "chrM" in contigs:
            return "chrM"
        return c
    return tbx, fmt


def _fetch(tabix_pair, chrom: str, pos: int) -> list[list[str]]:
    tbx, fmt = tabix_pair
    try:
        return [row.split("\t") for row in tbx.fetch(fmt(chrom), pos - 1, pos)]
    except (OSError, TypeError, ValueError):
        return []


def _info_field(info: str, key: str) -> str | None:
    for kv in info.split(";"):
        if kv.startswith(key + "="):
            return kv[len(key) + 1:]
        if kv == key:
            return ""
    return None


# -- per-predictor row parsers -------------------------------------------------

#: AlphaMissense's two published tables spell their classes differently: the hg38 file says likely_benign / ambiguous / likely_pathogenic and the hg19 file says benign / ambiguous / pathogenic
#: (ledger E-873: this module counted only "likely_pathogenic", so every GRCh37 genome read "0 predicted damaging"). One vocabulary is used from the parse on.
AM_CLASS_ALIASES = {"pathogenic": "likely_pathogenic", "benign": "likely_benign"}
RECOGNIZED_AM_CLASSES = frozenset({"likely_pathogenic", "likely_benign", "ambiguous"})
#: A genome-sized input that queried this many carried SNVs and met no AlphaMissense row did not count: the table was not read (contig naming, a wrong file), whatever the class names say.
MIN_QUERIED_TO_EXPECT_TABLE_ROWS = 10_000


def canonical_am_class(raw) -> str:
    """AlphaMissense's class in the one vocabulary this code uses. A name it does not know is returned as written, so the caller can see (and count) that it did not recognize it."""
    s = str(raw or "").strip().lower()
    return AM_CLASS_ALIASES.get(s, s) if (s in AM_CLASS_ALIASES or s in RECOGNIZED_AM_CLASSES) else str(raw or "")


def _build_label(build: str) -> str:
    return {"grch37": "GRCh37", "grch38": "GRCh38"}.get(str(build or "").lower(), "")


def frequency_screen_reason(build: str, gnomad_present: bool, dropped_build: list) -> str:
    """Why rarity was not tested, in words that are true for this genome (ledger E-872): "no gnomAD table is installed" was said on GRCh37 where a GRCh38 table IS installed and was refused."""
    if gnomad_present:
        return ""
    label = _build_label(build)
    text = f"no {label + ' ' if label else ''}gnomAD frequency table is installed"
    import re as _re
    for reason in dropped_build or ():
        if str(reason).startswith("gnomAD"):
            m = _re.search(r"keyed on (\w+)", str(reason))
            other = _build_label(m.group(1)) if m else ""
            text += f" (the {other + ' ' if other else ''}gnomAD table on disk was refused: it is keyed on another build)"
            break
    return text


def _parse_alphamissense(rows, ref, alt):
    """AlphaMissense TSV: CHROM POS REF ALT genome uniprot transcript prot_var
    am_pathogenicity am_class. Multiple transcript rows per locus → keep MAX
    pathogenicity (returned as a (score, class) tuple)."""
    best_s: float | None = None
    best_c = ""
    best_u = ""
    for c in rows:
        if len(c) < 10 or c[2].upper() != ref or c[3].upper() != alt:
            continue
        try:
            s = float(c[8])
        except ValueError:
            continue
        if best_s is None or s > best_s:
            # The UniProt accession travels with the score. It was being read
            # past and dropped, which is why a predicted variant reached the
            # economics anonymous: the predictor knew which protein it had
            # scored and nothing asked.
            best_s, best_c, best_u = s, canonical_am_class(c[9]), c[5]
    if best_s is None:
        return None
    return (best_s, best_c, best_u)


def _parse_revel(rows, ref, alt):
    """REVEL table (bgzipped CSV→TSV): ... ref alt ... REVEL ... Match ref/alt,
    return MAX REVEL score. Column layout after setup normalization:
    chr pos ref alt REVEL (5-col slim table produced by setup_revel)."""
    best = None
    for c in rows:
        if len(c) < 5 or c[2].upper() != ref or c[3].upper() != alt:
            continue
        try:
            v = float(c[4])
        except ValueError:
            continue
        best = v if best is None or v > best else best
    return best


def _parse_cadd(rows, ref, alt):
    """CADD whole_genome_SNVs.tsv: Chrom Pos Ref Alt RawScore PHRED. Return PHRED."""
    for c in rows:
        if len(c) < 6 or c[2].upper() != ref or c[3].upper() != alt:
            continue
        try:
            return float(c[5])
        except ValueError:
            return None
    return None


def _parse_spliceai(rows, ref, alt):
    """SpliceAI precomputed VCF: INFO SpliceAI=ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|
    DS_DL|.... Return max delta (DS_*) for the matching ALT."""
    best = None
    for c in rows:
        if len(c) < 8 or c[3].upper() != ref:
            continue
        raw = _info_field(c[7], "SpliceAI")
        if not raw:
            continue
        for entry in raw.split(","):
            parts = entry.split("|")
            if len(parts) < 6 or parts[0].upper() != alt:
                continue
            try:
                delta = max(float(parts[2]), float(parts[3]),
                            float(parts[4]), float(parts[5]))
            except ValueError:
                continue
            best = delta if best is None or delta > best else best
    return best


# ── population-frequency evidence, as a TYPED state ────────────────────────
#
# WHY THIS EXISTS. `_parse_gnomad` returned `float | None`, and `None` meant
# five different things: no gnomAD table installed, no row at the position,
# a REF that disagreed with the table, an ALT the table never observed, and an
# unparseable AF field. The classifier then mapped every one of them onto the
# single string "unknown" and bucketed "unknown" WITH genuinely rare variants:
#
#     elif rar in ("rare", "very_rare", "unknown"):
#         buckets["predicted_pathogenic_rare"].append(f)
#
# On a machine with no gnomAD table -- which is the state this repository
# actually ships in -- every scanned variant took that branch. The headline
# "rare/absent" count was therefore a count of variants with NO frequency
# evidence at all. Absence of evidence was being reported as evidence of
# rarity, which is the strongest claim the section makes and the one it had
# the least support for.

CONFIRMED_RARE = "CONFIRMED_RARE"
CONFIRMED_COMMON = "CONFIRMED_COMMON"
ABSENT_FROM_GNOMAD = "ABSENT_FROM_GNOMAD"
FREQUENCY_UNRESOLVED = "FREQUENCY_UNRESOLVED"

FREQUENCY_STATES = (CONFIRMED_RARE, CONFIRMED_COMMON, ABSENT_FROM_GNOMAD,
                    FREQUENCY_UNRESOLVED)

#: The only states that carry positive frequency evidence. A variant may be
#: described as rare or absent ONLY if its state is one of these.
_EVIDENCED_STATES = frozenset({CONFIRMED_RARE, CONFIRMED_COMMON,
                               ABSENT_FROM_GNOMAD})

FREQUENCY_LABEL = {
    CONFIRMED_RARE: "rare in gnomAD",
    CONFIRMED_COMMON: "common in gnomAD",
    ABSENT_FROM_GNOMAD: "not observed in gnomAD",
    FREQUENCY_UNRESOLVED: "frequency not established",
}


@dataclass(frozen=True)
class FrequencyEvidence:
    """What the population-frequency lookup actually established."""

    state: str
    af: float | None
    basis: str

    def __post_init__(self) -> None:
        if self.state not in FREQUENCY_STATES:
            raise ValueError(f"unknown frequency state {self.state!r}")
        if self.af is not None and self.state not in (CONFIRMED_RARE,
                                                      CONFIRMED_COMMON):
            raise ValueError(
                f"{self.state} carries an allele frequency; only a confirmed "
                f"state may")
        if self.af is None and self.state in (CONFIRMED_RARE, CONFIRMED_COMMON):
            raise ValueError(f"{self.state} without an allele frequency")

    @property
    def is_evidenced(self) -> bool:
        """Whether ANY population evidence was obtained for this allele."""
        return self.state in _EVIDENCED_STATES

    @property
    def may_be_called_rare(self) -> bool:
        return self.state in (CONFIRMED_RARE, ABSENT_FROM_GNOMAD)


def frequency_for(predictor, chrom: str, pos: int, ref: str,
                  alt: str, build: str = "") -> FrequencyEvidence:
    """Resolve one allele's population frequency into a typed state.

    Each refusal is a DIFFERENT state, because they support different claims:
    a variant the table never observed is evidence of rarity, and a variant we
    could not look up at all is evidence of nothing.
    """
    if predictor is None or getattr(predictor, "_tabix", None) is None:
        return FrequencyEvidence(
            FREQUENCY_UNRESOLVED, None,
            f"no gnomAD table is installed{' for ' + _build_label(build) if _build_label(build) else ''}, so no allele was looked up")
    try:
        rows = _fetch(predictor._tabix, chrom, pos)
    except Exception as exc:
        return FrequencyEvidence(FREQUENCY_UNRESOLVED, None,
                                 f"gnomAD lookup failed: {exc}")
    if not rows:
        # gnomAD sites files list observed variation only, so a position with
        # no record is a position at which this allele was not seen -- EXCEPT
        # where gnomAD has no usable data: it leaves out sites that fail QC or
        # that short reads cannot place, and those cluster in segmental
        # duplications and low-mappability regions (RC7 D-A-203). There, no
        # record is no evidence, and the allele's frequency is unresolved.
        hard = _hard_regions.in_hard_region(build, chrom, pos) if build else None
        if hard:
            return FrequencyEvidence(
                FREQUENCY_UNRESOLVED, None,
                "no gnomAD record, in a low-mappability or segmental-duplication "
                "region (GIAB): gnomAD may have no data here, and short-read "
                "calls here are least reliable")
        return FrequencyEvidence(
            ABSENT_FROM_GNOMAD, None,
            "no gnomAD record at this position" + (
                "" if hard is False else
                " (the low-mappability mask is not installed, so a hard-to-map "
                "region was not ruled out)"))

    ref, alt = ref.upper(), alt.upper()
    ref_seen = False
    for c in rows:
        if len(c) < 8:
            continue
        if c[3].upper() != ref:
            continue
        ref_seen = True
        alts = [a.upper() for a in c[4].split(",")]
        if alt not in alts:
            continue
        raw = _info_field(c[7], "AF")
        if raw is None:
            return FrequencyEvidence(
                FREQUENCY_UNRESOLVED, None,
                "gnomAD record carries no AF field for this allele")
        parts = raw.split(",")
        idx = alts.index(alt)
        # MULTIALLELIC MATCHING FAILS CLOSED. The previous code fell back to
        # `parts[0]` when the AF list was shorter than the ALT list, which
        # reports the FIRST allele's frequency for a different allele -- the
        # exact substitution a multiallelic site exists to make possible.
        if idx >= len(parts):
            return FrequencyEvidence(
                FREQUENCY_UNRESOLVED, None,
                f"gnomAD record lists {len(alts)} alternate alleles but only "
                f"{len(parts)} frequencies; refusing to guess which applies")
        try:
            af = float(parts[idx])
        except ValueError:
            return FrequencyEvidence(FREQUENCY_UNRESOLVED, None,
                                     "gnomAD AF is not a number")
        state = CONFIRMED_RARE if af <= _RARE_AF else CONFIRMED_COMMON
        return FrequencyEvidence(state, af,
                                 f"gnomAD AF {af:.3e} for this exact allele")

    if not ref_seen:
        # A record exists but its REF disagrees. That is a coordinate or build
        # problem, not an observation about this allele, so it fails closed.
        return FrequencyEvidence(
            FREQUENCY_UNRESOLVED, None,
            "gnomAD records at this position carry a different reference "
            "allele; the coordinate or build does not agree")
    return FrequencyEvidence(
        ABSENT_FROM_GNOMAD, None,
        "position is in gnomAD but this alternate allele was not observed")


def _frequency_parse_unused(rows, ref, alt):
    """Never called. `frequency_for` handles gnomAD; see its docstring."""
    raise AssertionError("gnomAD must be read through frequency_for()")


def _registry() -> list[Predictor]:
    return [
        Predictor("AlphaMissense", "missense", "CC BY 4.0", True,
                  _parse_alphamissense, subdir="alphamissense",
                  glob="AlphaMissense_*.tsv.gz"),
        # gnomAD is resolved through `frequency_for`, which returns a typed
        # state rather than a bare float. The Predictor entry exists only so
        # the table is located, opened and license-reported like the others;
        # its parse hook is never called.
        Predictor("gnomAD", "rarity", "open (no restrictions)", True,
                  _frequency_parse_unused, subdir="gnomad",
                  glob="gnomad*.vcf.*gz"),
        Predictor("REVEL", "missense", "non-commercial", False,
                  _parse_revel, subdir="revel", glob="revel*.tsv.gz"),
        Predictor("SpliceAI", "splice", "CC BY-NC 4.0", False,
                  _parse_spliceai, subdir="spliceai", glob="spliceai*.vcf.*gz"),
        Predictor("CADD", "meta", "non-commercial", False,
                  _parse_cadd, subdir="cadd", glob="*whole_genome_SNVs*.tsv.gz",
                  remote_url=_CADD_REMOTE_GRCH38),
    ]


# Public CADD v1.7 whole-genome SNV tables (tabix-indexed) — used for a remote
# demo query on PUBLIC data only (never the user's private genome).
_CADD_REMOTE_GRCH38 = ("https://krishna.gs.washington.edu/download/CADD/v1.7/"
                       "GRCh38/whole_genome_SNVs.tsv.gz")


# ── main analysis ─────────────────────────────────────────────────────────────

def analyze_novel_variants(vcf_path: str, build: str,
                           clinvar_result: Mapping[str, Any] | None = None,
                           inferred_sex: str | None = None,
                           commercial_safe: bool = False,
                           allow_remote: bool = False,
                           log=None) -> dict:
    """Screen a user VCF for predicted-damaging novel/rare variants. Mirrors the
    ``clinical_variants`` result-dict contract for drop-in wiring."""
    _log = log or (lambda *a, **k: None)

    if not _HAVE_PYSAM:
        return _unavailable("pysam not installed — run `pip install pysam` "
                            "(optional 'wgs' extra) to enable Phase-3 predictors.")
    if build not in ("grch37", "grch38"):
        return _unavailable(f"Build '{build}' — cannot select predictor tables "
                            "safely (try --assume-build grch38).")

    # Resolve which predictor tables are actually available FOR THIS BUILD.
    # A table keyed on the other build is refused rather than used: see
    # _BUILD_TOKENS for why a wrong-build lookup is worse than no lookup.
    predictors: list[Predictor] = []
    dropped_nc: list[str] = []
    dropped_build: list[str] = []
    for p in _registry():
        if commercial_safe and not p.commercial_ok:
            dropped_nc.append(p.name)
            continue
        pdir = REFERENCE_DIR / p.subdir
        local_exists = pdir.is_dir() and any(pdir.glob(p.glob))
        # Only fall back to a remote table (CADD demo) when explicitly allowed.
        if not local_exists and not (p.remote_url and allow_remote):
            continue
        if p.resolve(build):
            predictors.append(p)
            _log(f"  Predictor ready: {p.name} ({p.license})"
                 + (f" [{p.build}]" if p.build else ""))
        elif p.reject_reason:
            dropped_build.append(p.reject_reason)
            _log(f"  Predictor REFUSED: {p.reject_reason}")

    if not predictors:
        if dropped_build:
            return _unavailable(
                "No predictor table matches this genome's reference build. "
                + " · ".join(dropped_build))
        return _unavailable(
            "No Phase-3 predictor tables found — run `python setup.py --predictors` "
            "(AlphaMissense + REVEL + gnomAD). Falls back cleanly; no screen performed.")

    have = {p.name for p in predictors}
    gnomad_present = "gnomAD" in have

    # Variants already flagged by the ClinVar screen — skip to add only new signal.
    known: set = set()
    for f in (clinvar_result or {}).get("findings") or []:
        known.add(norm_key(f["chrom"], f["pos"], f["ref"], f["alt"]))

    findings: list[dict] = []
    n_scanned = 0
    n_queried = 0
    queried_by_chrom: dict[str, int] = {}
    _stats: dict = {"am_rows": 0, "unrecognized_class": 0}      # what the predictor tables answered, to say whether the screen could count (ledger E-873)
    _recent: list[dict] = []                      # carried SNVs within 2 bases of the current one (RC7 D-A-209)
    _pairs: list[tuple[dict, dict]] = []
    _attach_coverage(predictors, build_missing=False, log=_log)
    import gzip as _gz
    opener = _gz.open if str(vcf_path).lower().endswith((".gz", ".bgz")) else open
    with opener(vcf_path, "rt", errors="ignore") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            n_scanned += 1
            chrom, pos_s, ref, alt_field = cols[0], cols[1], cols[3], cols[4]
            try:
                pos = int(pos_s)
            except ValueError:
                continue
            if len(ref) != 1 or ref.upper() not in "ACGT":
                continue                          # SNV predictors only
            sample = cols[9] if len(cols) > 9 else ""
            _alt_list = alt_field.split(",")
            _is_multiallelic = len(_alt_list) > 1
            for ai, alt in enumerate(_alt_list, start=1):
                alt = alt.upper()
                if len(alt) != 1 or alt not in "ACGT":
                    continue
                zyg = (zygosity_for_alt(sample, ai, chrom, pos) if sample else "unknown")
                if zyg is None:                   # sample doesn't carry this allele
                    continue
                _here = {"chrom": chrom, "pos": pos, "alt": alt, "ai": ai, "rec": None, **_gt_ps(cols)}
                _recent = [w for w in _recent if w["chrom"] == chrom and 0 <= pos - w["pos"] <= 2]
                _pairs.extend((w, _here) for w in _recent if w["pos"] != pos)
                _recent.append(_here)
                if norm_key(chrom, pos, ref, alt) in known:
                    continue                      # already in ClinVar screen
                # NO CAP (RC7 D-A-200, 2026-12-02). `_MAX_CARRIED_SNVS = 3_000_000` stopped the screen silently, in file order:
                # on a 30x genome nothing from mid-chr14 on (chr15-22, X) was ever scored. Every carried SNV is queried now; the
                # coverage index (risk/predictor_coverage.py) answers a position no table has without a fetch, which is most of
                # them, and the result says, per chromosome, how many were queried.
                n_queried += 1
                _c = _norm_chrom(chrom)
                queried_by_chrom[_c] = queried_by_chrom.get(_c, 0) + 1
                if n_queried == _COVERAGE_BUILD_AFTER:
                    # A genome-sized input: most of its variants lie outside the predictor tables, and the index says which without a fetch each.
                    _attach_coverage(predictors, build_missing=True, log=_log)
                elif n_queried > _COVERAGE_BUILD_AFTER and (n_queried - _COVERAGE_BUILD_AFTER) % _COVERAGE_RECHECK_EVERY == 0:
                    _attach_coverage(predictors, build_missing=False, log=_log)    # one another process was making may be ready now
                rec = _score_variant(predictors, chrom, pos, ref, alt, build, stats=_stats)
                if rec is None:
                    continue
                rec.update({"chrom": _norm_chrom(chrom), "pos": pos,
                            "ref": ref.upper(), "alt": alt, "zygosity": zyg,
                            "multiallelic": _is_multiallelic,
                            "alt_index": ai})
                _here["rec"] = rec
                findings.append(rec)
    _flag_adjacent_snvs(_pairs)

    splice_present = "SpliceAI" in have
    result = _classify(findings, n_scanned, n_queried, gnomad_present,
                       build, splice_present=splice_present)
    result["queried_by_chrom"] = dict(sorted(queried_by_chrom.items(), key=lambda kv: _CHROM_ORDER.get(kv[0], 99)))
    result["chromosomes_scored"] = list(result["queried_by_chrom"])
    result["predictors_used"] = [{"name": p.name, "license": p.license,
                                  "commercial_ok": p.commercial_ok,
                                  "table_build": p.build,
                                  "table": p.source} for p in predictors]
    result["commercial_safe"] = commercial_safe
    result["dropped_noncommercial"] = dropped_nc
    # Which predictors were refused for being keyed on the wrong build. Reported
    # rather than dropped silently: a screen that skipped half its predictors is
    # a different screen, and the reader has to be able to see that it did.
    result["input_build"] = build
    result["dropped_build_mismatch"] = dropped_build
    # COULD THE SCREEN COUNT? "No carried variant was predicted damaging" is a statement only when the screen read the tables it names: at least one SNV was queried, every AlphaMissense class it met is
    # one this code recognizes, and a genome-sized input met at least one table row. Otherwise the page says the screen could not count instead of reassuring (ledger E-873).
    result["n_unrecognized_class"] = _stats["unrecognized_class"]
    result["n_table_rows_met"] = _stats["am_rows"]
    result["screen_counted"] = bool(n_queried > 0 and _stats["unrecognized_class"] == 0
                                    and not (n_queried >= MIN_QUERIED_TO_EXPECT_TABLE_ROWS and _stats["am_rows"] == 0))
    result["frequency_screen_reason"] = frequency_screen_reason(build, gnomad_present, dropped_build)
    # Name only the pathogenicity predictors actually used in the disclaimer, so a
    # --commercial-safe report never even mentions the non-commercial ones.
    used = ", ".join(p.name for p in predictors if p.axis != "rarity") or "AlphaMissense"
    result["negative_disclaimer"] = _NEGATIVE_DISCLAIMER.replace(
        "(AlphaMissense, REVEL, CADD, SpliceAI)", f"({used})")
    return result


def _attach_coverage(predictors: list[Predictor], build_missing: bool, log) -> None:
    """Give each per-variant predictor the index of the positions its table has rows for, when one is saved (or, with `build_missing`, made now).

    The index only lets `Predictor.lookup` skip a fetch that would return nothing, so a predictor without one is looked up exactly as before. gnomAD is read only for a
    variant that is going to be reported (`frequency_for`), so it gets none.
    """
    for p in predictors:
        if p.name == "gnomAD" or p.coverage is not None or not p.source:
            continue
        p.coverage = predictor_coverage.get(p.source, build_if_missing=build_missing, log=log)
        if p.coverage is not None and not build_missing:
            log(f"  Predictor positions ready: {p.name} ({p.coverage.n_runs:,} runs)")


def _gt_ps(cols: list[str]) -> dict:
    """The sample's GT and PS fields (empty when absent)."""
    if len(cols) < 10:
        return {"gt": "", "ps": ""}
    keys, vals = cols[8].split(":"), cols[9].split(":")
    got = dict(zip(keys, vals, strict=False))
    return {"gt": got.get("GT", ""), "ps": got.get("PS", "")}


def _pair_phase(a: dict, b: dict) -> str:
    """'same' when the file shows both alleles on one copy (both homozygous, or phased onto one haplotype in one phase set), 'opposite' when it
    shows them on different copies, else 'unknown'."""
    def haps(w):
        return [h == str(w["ai"]) for h in re.split(r"[|/]", w["gt"])]
    ha, hb = haps(a), haps(b)
    if len(ha) == 2 and len(hb) == 2 and all(ha) and all(hb):
        return "same"
    if "|" in a["gt"] and "|" in b["gt"] and a["ps"] == b["ps"] and len(ha) == 2 and len(hb) == 2:
        return "same" if any(x and y for x, y in zip(ha, hb, strict=True)) else "opposite"
    return "unknown"


def _flag_adjacent_snvs(pairs: list[tuple[dict, dict]]) -> None:
    """RC7 D-A-209: two carried SNVs one or two bases apart may be one multi-base change in one codon, whose amino-acid change neither base's
    score describes. Each scored row of such a pair carries `adjacent_snv` and `mnv_note`; a pair the file phases onto different copies is
    two separate changes and is left as it is."""
    for a, b in pairs:
        phase = _pair_phase(a, b)
        if phase == "opposite":
            continue
        for me, other in ((a, b), (b, a)):
            rec = me["rec"]
            if rec is None:
                continue
            rec["adjacent_snv"] = {"pos": other["pos"], "alt": other["alt"], "phase": phase}
            where = ("on the same copy" if phase == "same" else "in this file, with phase not shown")
            rec["mnv_note"] = (f"Multi-base change: another carried variant sits at position {other['pos']} ({other['alt']}), {where}. If the two "
                               "share a codon, the amino-acid change is not the one either base makes alone, so the per-base predictor scores do "
                               "not apply to it.")


def _score_variant(predictors: list[Predictor], chrom, pos, ref, alt, build: str = "", stats: dict | None = None) -> dict | None:
    """Query every predictor; return a finding dict only if the ensemble flags the
    variant as damaging or splice-altering. Otherwise None."""
    am_score = am_class = None
    uniprot = ""
    revel = cadd = splice = None
    gnomad = next((p for p in predictors if p.name == "gnomAD"), None)
    for p in predictors:
        if p.name == "gnomAD":
            continue
        v = p.lookup(chrom, pos, ref, alt)
        if v is None:
            continue
        if p.name == "AlphaMissense":
            am_score, am_class, uniprot = v
            if stats is not None:
                stats["am_rows"] = stats.get("am_rows", 0) + 1
                if am_class not in RECOGNIZED_AM_CLASSES:
                    stats["unrecognized_class"] = stats.get("unrecognized_class", 0) + 1
        elif p.name == "REVEL":
            revel = v
        elif p.name == "CADD":
            cadd = v
        elif p.name == "SpliceAI":
            splice = v

    missense_hits = []
    if am_class == "likely_pathogenic":
        missense_hits.append("AlphaMissense")
    if revel is not None and revel >= _REVEL_DAMAGING:
        missense_hits.append("REVEL")
    if cadd is not None and cadd >= _CADD_DAMAGING:
        missense_hits.append("CADD")
    splice_hit = splice is not None and splice >= _SPLICEAI_DELTA
    ambiguous = am_class == "ambiguous"

    if not missense_hits and not splice_hit and not ambiguous:
        return None

    # FREQUENCY IS RESOLVED SEPARATELY, as a typed state rather than a float.
    # Folding it into the float-or-None predictor loop is what allowed "no
    # table installed" and "rare" to become the same value. It is resolved only
    # here, for a variant that is going to be reported: it is a table fetch, and
    # nothing reads it for a variant the predictors leave out (it was the
    # largest cost of a whole-genome run, 3 million variants, 60% of this screen).
    freq = frequency_for(gnomad, chrom, pos, ref, alt, build)
    return {
        "am_score": am_score, "am_class": am_class, "uniprot": uniprot,
        "revel": revel, "cadd_phred": cadd, "spliceai_delta": splice,
        "gnomad_af": freq.af,
        "frequency_state": freq.state,
        "frequency_basis": freq.basis,
        "frequency_label": FREQUENCY_LABEL[freq.state],
        "consensus": missense_hits,
        "n_missense_hits": len(missense_hits), "splice_hit": splice_hit,
    }


def _predictor_category(rec: dict) -> str:
    """What the MISSENSE PREDICTOR said. Not a clinical statement.

    AlphaMissense estimates whether a missense substitution is damaging to
    protein function. It does not estimate whether a person has a disease, and
    its own class names ("likely_pathogenic") are model vocabulary rather than
    ACMG clinical classifications -- so they are translated here rather than
    printed through.
    """
    am = rec.get("am_class")
    if am == "likely_pathogenic":
        return "damaging"
    if am == "ambiguous":
        return "uncertain"
    if am == "likely_benign":
        return "tolerated"
    return "not scored"


def _predictor_strength(rec: dict) -> str:
    """How strong the COMPUTATIONAL signal is. Deliberately not "confidence".

    The previous vocabulary was "higher" / "moderate" / "low", which reads as
    confidence that the variant matters clinically. It was computed from the
    predictor score and the number of agreeing predictors and said nothing
    about clinical significance at all.
    """
    n = rec.get("n_missense_hits", 0)
    am = rec.get("am_score")
    if n >= 2 or (am is not None and am >= 0.9):
        return "strong predictor signal"
    if n == 1 or (am is not None and am >= 0.7):
        return "moderate predictor signal"
    return "weak predictor signal"


#: Gene families where a "rare damaging" call is unreliable for structural
#: reasons rather than statistical ones, and must be flagged for review.
_HLA_PREFIXES = ("HLA-",)
_OR_PREFIX = "OR"
_QC_PARALOG_GENES = frozenset({
    "RHD", "RHCE", "CYP2D6", "CYP2A6", "SMN1", "SMN2", "PMS2", "NEB",
    "GBA", "IKBKG", "STRC", "NCF1", "CFH", "CFHR1", "CFHR3", "HBA1", "HBA2",
    # CYP21A2 was missing while SMN1/SMN2 and PMS2 -- the same failure mode
    # -- were present. Its pseudogene CYP21A1P shares close to 98% exon
    # identity, which makes CYP21A2/CYP21A1P one of the standard short-read
    # mismapping cases rather than a borderline one. CYP21A1P appears
    # nowhere else in this repository, so nothing else was compensating.
    #
    # `data/snp_database.json` ships rs6467 as a curated CYP21A2
    # "21-hydroxylase deficiency proxy" at significance "moderate", so the
    # locus is already reported on. This flag is advisory and does not
    # re-grade a call; it is the minimum correct change, not a complete one.
    "CYP21A2",
})


def _technical_qc(rec: dict) -> list[str]:
    """Structural reasons to distrust this call, independent of the score.

    These are the regions where a short-read caller and a coordinate lookup
    are most likely to be confidently wrong: paralogues that absorb mismapped
    reads, hyper-polymorphic loci whose reference is one haplotype among many,
    and gene families under relaxed constraint where a damaging prediction is
    the expected background rather than a finding.
    """
    flags: list[str] = []
    gene = (rec.get("gene") or "").upper()

    if rec.get("zygosity") == "homozygous" and rec.get("frequency_state") in (
            CONFIRMED_RARE, ABSENT_FROM_GNOMAD):
        flags.append(
            "homozygous for an allele reported rare or unobserved: check for "
            "a mismapped paralogue or a reference-allele error before reading "
            "this as a real homozygote")
    if gene.startswith(_HLA_PREFIXES):
        flags.append(
            "HLA region: hyper-polymorphic and poorly represented by a single "
            "reference haplotype, so short-read calls and frequency lookups "
            "are both unreliable here")
    if gene.startswith(_OR_PREFIX) and gene[2:3].isdigit():
        flags.append(
            "olfactory receptor gene: this family is under relaxed selective "
            "constraint and carries damaging-looking substitutions at high "
            "population frequency, so a damaging prediction is uninformative")
    if gene in _QC_PARALOG_GENES:
        flags.append(
            "paralogue- or pseudogene-rich locus: short reads mismap between "
            "near-identical copies, which produces false variant calls")
    if rec.get("multiallelic"):
        flags.append(
            "multiallelic site: the frequency reported must correspond to "
            "this exact alternate allele, not to another at the same position")
    if rec.get("gene_basis") == "coordinate_window":
        flags.append(
            "gene assigned by coordinate overlap rather than by the accession "
            "the predictor scored, so the transcript is ambiguous")
    if rec.get("gene_basis") == "unassigned":
        flags.append("no gene could be assigned to this coordinate")
    return flags


#: The default, and the only value this module is entitled to emit.
CLINICAL_SIGNIFICANCE_UNKNOWN = "UNKNOWN — COMPUTATIONAL PREDICTION ONLY"


def _clinical_significance(rec: dict) -> str:
    """Clinical significance requires clinical evidence, which is not here.

    This screen deliberately runs on variants the ClinVar pass ALREADY
    excluded, so by construction nothing reaching it carries a clinical
    assertion. There is therefore no branch in which this function may return
    anything else, and it returns a constant on purpose: a reader comparing
    two rows must not find one of them implying a diagnosis.
    """
    return CLINICAL_SIGNIFICANCE_UNKNOWN


#: Buckets, keyed on (predicted damaging) x (what the frequency evidence
#: actually established). Frequency-unresolved gets its OWN bucket: it is not
#: discarded and it is not counted as rare.
B_RARE = "damaging_confirmed_rare"
B_ABSENT = "damaging_absent_from_gnomad"
B_UNRESOLVED = "damaging_frequency_unresolved"
B_COMMON = "damaging_confirmed_common"
B_SPLICE = "predicted_splice_disrupting"
B_UNCERTAIN = "predictor_uncertain"

BUCKET_LABEL = {
    B_RARE: "Predicted damaging by AlphaMissense · confirmed rare in gnomAD",
    B_ABSENT: "Predicted damaging by AlphaMissense · not observed in gnomAD",
    B_UNRESOLVED: "Predicted damaging by AlphaMissense · frequency not established",
    B_COMMON: "Predicted damaging by AlphaMissense · common in gnomAD",
    B_SPLICE: "Predicted splice-disrupting by SpliceAI",
    B_UNCERTAIN: "Predictor returned an uncertain class",
}


def bucket_of(f: dict) -> str:
    """The bucket of one scored row: splice first, then an uncertain call with no missense hit, then what gnomAD established."""
    state = f.get("frequency_state", FREQUENCY_UNRESOLVED)
    if f["splice_hit"]:
        return B_SPLICE
    if f["predictor_category"] == "uncertain" and f["n_missense_hits"] == 0:
        return B_UNCERTAIN
    return {CONFIRMED_RARE: B_RARE, ABSENT_FROM_GNOMAD: B_ABSENT, CONFIRMED_COMMON: B_COMMON}.get(state, B_UNRESOLVED)


def interpretation_of(f: dict, bucket: str) -> str:
    """RC7 H-19: the row's own evidence class in place of a constant "Clinical significance is unknown"."""
    t = (f"{STANDARD_INTERPRETATION} Evidence class: {BUCKET_LABEL[bucket]}; it is not among the ClinVar screen's findings above (records with one or more "
         "review stars; zero-star records are left out of that screen).")
    return t + (" " + f["mnv_note"] if f.get("mnv_note") else "")

#: Bucket ordering for display. Evidenced states rank above unevidenced ones
#: REGARDLESS of predictor score: a high AlphaMissense score on a variant whose
#: frequency was never looked up is not a stronger finding than a lower score
#: on a variant confirmed rare, and ranking it higher was how an unevidenced
#: variant reached the top of the report.
_BUCKET_ORDER = (B_SPLICE, B_RARE, B_ABSENT, B_UNRESOLVED, B_COMMON,
                 B_UNCERTAIN)


def _classify(findings: list[dict], n_scanned: int, n_queried: int,
              gnomad_present: bool, build: str = "",
              splice_present: bool = False) -> dict:
    buckets: dict[str, list[dict]] = {k: [] for k in _BUCKET_ORDER}

    for f in findings:
        # GENE ASSIGNMENT, WITH ITS PROVENANCE. The UniProt accession comes
        # from the predictor and names the protein it actually scored; a
        # coordinate falling inside a gene's span is a guess, because spans are
        # not exon models. Both are usable, they are not equally trustworthy,
        # and which one answered is recorded so a reader can tell.
        if not f.get("gene"):
            g = gene_for_uniprot(f.get("uniprot", ""))
            if g:
                f["gene"], f["gene_basis"] = g, "uniprot_accession"
            else:
                g = _window_gene(build, f.get("chrom", ""), f.get("pos", 0))
                if g:
                    f["gene"], f["gene_basis"] = g, "coordinate_window"
        f["gene"] = f.get("gene", "")
        f.setdefault("gene_basis", "unassigned")

        # THE FOUR AXES, KEPT APART. Each answers a different question and a
        # single "confidence" word answered none of them.
        f["predictor_category"] = _predictor_category(f)
        f["predictor_strength"] = _predictor_strength(f)
        f["technical_qc"] = _technical_qc(f)
        f["clinical_significance"] = _clinical_significance(f)
        f["needs_qc_review"] = bool(f["technical_qc"])

        parts = []
        if f.get("am_class"):
            parts.append(f"AlphaMissense {f['predictor_category']} "
                         f"({f['am_score']:.2f})")
        if f.get("revel") is not None:
            parts.append(f"REVEL {f['revel']:.2f}")
        if f.get("cadd_phred") is not None:
            parts.append(f"CADD {f['cadd_phred']:.0f}")
        if f.get("spliceai_delta") is not None:
            parts.append(f"SpliceAI \u0394{f['spliceai_delta']:.2f}")
        af = f.get("gnomad_af")
        parts.append(f"gnomAD AF {af:.2e}" if af is not None
                     else f"gnomAD: {f.get('frequency_basis', 'not looked up')}")
        f["evidence"] = "; ".join(parts)
        b = bucket_of(f)
        f["evidence_class"] = BUCKET_LABEL[b]
        f["interpretation"] = interpretation_of(f, b)
        buckets[b].append(f)

    strength_rank = {"strong predictor signal": 0,
                     "moderate predictor signal": 1,
                     "weak predictor signal": 2}
    for b in buckets.values():
        # Within a bucket every variant already shares a frequency state, so
        # ordering by predictor strength here cannot promote an unevidenced
        # variant above an evidenced one -- that separation is the bucket's job.
        b.sort(key=lambda x: (strength_rank.get(x["predictor_strength"], 3),
                              -(x.get("am_score") or 0)))

    n_damaging = sum(len(buckets[k]) for k in
                     (B_RARE, B_ABSENT, B_UNRESOLVED, B_COMMON, B_SPLICE))
    n_evidenced_rare = len(buckets[B_RARE]) + len(buckets[B_ABSENT])

    return {
        "available": True,
        "n_scanned": n_scanned,
        "n_queried": n_queried,
        "n_predicted_damaging": n_damaging,
        "n_confirmed_rare": len(buckets[B_RARE]),
        "n_absent_from_gnomad": len(buckets[B_ABSENT]),
        "n_frequency_unresolved": len(buckets[B_UNRESOLVED]),
        "n_confirmed_common": len(buckets[B_COMMON]),
        # Only evidenced states may be summed into a rare/absent headline.
        "n_rare_or_absent_with_evidence": n_evidenced_rare,
        "n_uncertain": len(buckets[B_UNCERTAIN]),
        "gnomad_present": gnomad_present,
        "splice_predictor_present": splice_present,
        "frequency_screen_performed": gnomad_present,
        "buckets": buckets,
        "bucket_labels": BUCKET_LABEL,
        "findings": [f for k in _BUCKET_ORDER for f in buckets[k]],
        "clinical_significance_default": CLINICAL_SIGNIFICANCE_UNKNOWN,
        "screen_scope": screen_scope(splice_present, gnomad_present),
        "negative_disclaimer": _NEGATIVE_DISCLAIMER,
        "disclaimer": _DISCLAIMER,
    }


def _unavailable(reason: str) -> dict:
    return {"available": False, "reason": reason,
            "negative_disclaimer": _NEGATIVE_DISCLAIMER, "disclaimer": _DISCLAIMER}
