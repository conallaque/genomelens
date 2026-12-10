# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read a gene and its near-identical paralog TOGETHER: pooled allele counts at the sites where the two differ (B21, 2026-11-27).

WHY. Short reads from a gene and its pseudogene (GBA1 and GBAP1, PMS2 and PMS2CL, HBA1 and HBA2) fit either copy. On a real 35x genome (HG002, BWA-MEM) about half of the reads over GBA1 exons 8 to 11 and
over PMS2 exon 15 have mapping quality 0, so a caller that reads one locus sees a mixture: it can neither say how many copies of each there are nor which copy carries a base it sees. Nothing there is a
negative result, and `core/caller_licensing.py` records why no permissive third-party tool exists for these genes.

THE METHOD (clean room: no third-party caller's source was read for this module; the idea is the generic one of counting reads at paralogous sequence variants, and the sites, windows and thresholds come from
the product's own reference and public data, see data/paralog_sites/ and validation/paralog_panel_gba1_gbap1_2026-11-28.json).
  * A SITE is a position where the gene's sequence and the paralog's differ (base X in the gene, base Y in the paralog). Reads of BOTH loci, whatever their mapping quality and wherever the aligner put
    them, are counted at the site: at the gene's position and at the paralog's position. The pooled fraction of X reads is what a diploid genome with `c_gene` gene copies and `c_paralog` paralog copies
    gives, c_gene / (c_gene + c_paralog): 0.5 for two copies each. Pooling makes the answer independent of where the aligner put an ambiguous read.
  * COPY NUMBER comes from depth in windows that belong to one locus only (the gene's and the paralog's own unique stretches) against control windows of unique sequence nearby: c = 2 x depth / control depth.
  * A TRACT is a run of at least three consecutive sites whose pooled fraction departs from the genome's own baseline in the same direction: sequence of one copy carried by the other (a gene conversion or a
    recombinant allele). A single shifted site is reported as a shifted site, not a tract: sample-specific polymorphisms sit at sites too.
  * FAIL CLOSED: `called`, `no_call` (the data cannot answer: too little coverage, copy numbers between integers, a pooled fraction the copy numbers cannot explain) or `not_assessed` (nothing could be read);
    a no-call is never read as a normal result, and a call carries its basis (copies, depths, the sites used).

WHAT IT DOES NOT DO. It reads single-base sites only (a deletion or insertion that tells the loci apart, such as the 55 bp deletion in GBAP1 exon 9, is not counted), it reads the build's own site table (GRCh38, or GRCh37 lifted by tools/builders/build_grch37_paralog_sites.py: a site is lifted only when both its positions map in one piece with identical flanks), and a build with no table is not read, and
it says nothing about a variant that both loci share. It is a screen: a shifted site or a tract is a reason to confirm by another assay (long-range PCR, long reads), never a diagnosis.
"""
from __future__ import annotations

import csv
import json
import math
import statistics
from dataclasses import dataclass
from pathlib import Path
from typing import Any

DATA_DIR = Path(__file__).resolve().parent.parent / "data" / "paralog_sites"

#: control windows must reach this depth (reads) before a copy number is read from them; the B21 panel's controls were 32 to 46x
MIN_CONTROL_DEPTH = 15.0
#: a locus's own window must reach this depth before its copy number is read
MIN_LOCUS_DEPTH = 10.0
#: a copy number is an integer only when the depth ratio lands this close to one (panel: normal genomes 1.82 to 2.16 copies, one extra GBAP1 copy 3.08)
CN_TOLERANCE = 0.3
#: a site needs this many informative reads (the X or Y base) to be used (panel: 77 to 82 reads per site on average)
MIN_SITE_READS = 15
#: the panel's pooled fractions spread 1.16 times wider than a binomial; 1.3 leaves room
OVERDISPERSION = 1.3
#: a site is "shifted" when its fraction departs from the baseline by at least this much AND by at least `Z_SHIFT` standard errors
MIN_SHIFT = 0.15
Z_SHIFT = 3.5
#: consecutive sites that make a tract, the smallest mean departure from the baseline a tract may have, and how many standard errors of the sum of its standardized departures it must reach
MIN_TRACT_SITES = 3
MIN_TRACT_GAP = 0.12
TRACT_Z = 4.5
#: when the baseline fraction and the one the copy numbers predict differ by more than this, the data are inconsistent and there is no call
MAX_BASELINE_GAP = 0.12


@dataclass(frozen=True)
class Site:
    site_id: str
    gene_pos: int          # GRCh38, 1-based, plus strand, at the gene's locus
    paralog_pos: int       # the same site at the paralog's locus
    gene_allele: str       # the base a gene copy carries
    paralog_allele: str    # the base a paralog copy carries
    stable: bool           # the panel found it a difference site in nearly every genome (a polymorphic site is never used)
    note: str = ""
    par_gene_like: str = ""   # the plus-strand base at the PARALOG's position that a gene-like read carries (the gene's own base, or its complement when the paralog lies on the other strand)
    par_own: str = ""         # the plus-strand base at the paralog's position that a paralog-like read carries

    def __post_init__(self) -> None:
        if not self.par_gene_like:
            object.__setattr__(self, "par_gene_like", self.gene_allele)
        if not self.par_own:
            object.__setattr__(self, "par_own", self.paralog_allele)


@dataclass(frozen=True)
class PairConfig:
    key: str
    chrom: str             # as the product's slices name it ("chr1")
    gene: str
    paralog: str
    gene_window: tuple[int, int]
    paralog_window: tuple[int, int]
    gene_unique: tuple[int, int] | None
    paralog_unique: tuple[int, int] | None
    controls: tuple[tuple[int, int], ...]
    sites: tuple[Site, ...]
    reference_build: str = "GRCh38"
    gene_block: tuple[int, int] | None = None       # the stretch the two loci share, used with `paralog_block` to count the copies of the shared sequence when a locus has no window of its own
    paralog_block: tuple[int, int] | None = None

    def regions(self) -> list[tuple[str, int, int]]:
        """Every window the reader needs, for a slice (contig names as the product's slices spell them)."""
        wins = [self.gene_window, self.paralog_window, *[w for w in (self.gene_unique, self.paralog_unique) if w is not None], *self.controls]
        return [(self.chrom, a, b) for a, b in wins]


@dataclass(frozen=True)
class SiteCount:
    site: Site
    gene_x: int            # reads at the gene's locus with the gene-like base
    gene_y: int            # reads at the gene's locus with the paralog-like base
    para_x: int            # reads at the paralog's locus with the gene-like base
    para_y: int
    other: int             # reads with neither base

    @property
    def n(self) -> int:
        return self.gene_x + self.gene_y + self.para_x + self.para_y

    @property
    def fraction_x(self) -> float | None:
        """The pooled share of gene-like reads, or None when no read carries either base."""
        return (self.gene_x + self.para_x) / self.n if self.n else None


@dataclass(frozen=True)
class Depths:
    gene_unique: float | None      # None when the pair has no window of the gene's own
    paralog_unique: float | None
    control: float                 # the mean of the control windows
    block_gene: float | None = None       # mean depth over the shared stretch at the gene's locus, and at the paralog's: their sum counts the copies of the shared sequence
    block_paralog: float | None = None


@dataclass(frozen=True)
class Tract:
    first_gene_pos: int
    last_gene_pos: int
    sites: int
    mean_fraction: float
    direction: str          # "more_paralog_like": the pooled fraction is BELOW the baseline; "more_gene_like": above it


@dataclass(frozen=True)
class PooledCall:
    status: str                         # "called", "no_call" or "not_assessed"
    reason: str
    gene: str
    paralog: str
    gene_copies: float | None           # the depth-based estimate, before rounding
    paralog_copies: float | None
    gene_cn: int | None                 # None when the estimate is not within CN_TOLERANCE of an integer
    paralog_cn: int | None
    expected_fraction: float | None     # c_gene / (c_gene + c_paralog) for the integer copy numbers, None without them
    baseline_fraction: float | None     # the median pooled fraction over the sites used
    sites_used: int
    sites_total: int
    tracts: tuple[Tract, ...]
    shifted_sites: tuple[str, ...]      # site ids shifted outside a tract
    site_fractions: tuple[tuple[str, int, float], ...]   # (site id, informative reads, pooled fraction) for every site used
    total_copies: float | None = None   # copies of the shared sequence (both loci together), from the depth over the shared stretch; None without blocks
    total_cn: int | None = None

    def engine_reading(self) -> dict[str, Any]:
        """What the engine reads: the counts and their basis, never a diagnosis."""
        return {"gene": self.gene, "paralog": self.paralog, "status": self.status, "reason": self.reason,
                "gene_cn": self.gene_cn, "paralog_cn": self.paralog_cn, "total_cn": self.total_cn,
                "total_copies_estimate": None if self.total_copies is None else round(self.total_copies, 2),
                "gene_copies_estimate": None if self.gene_copies is None else round(self.gene_copies, 2),
                "paralog_copies_estimate": None if self.paralog_copies is None else round(self.paralog_copies, 2),
                "expected_fraction": self.expected_fraction, "baseline_fraction": self.baseline_fraction,
                "sites_used": self.sites_used, "sites_total": self.sites_total,
                "tracts": [t.__dict__ for t in self.tracts], "shifted_sites": list(self.shifted_sites)}


# ── configuration ───────────────────────────────────────────────────────────────────────────

def load_sites(path: Path) -> tuple[Site, ...]:
    out: list[Site] = []
    with open(path, encoding="utf-8", newline="") as fh:
        rows = csv.DictReader((ln for ln in fh if not ln.startswith("#")), delimiter="\t")
        for r in rows:
            out.append(Site(r["site_id"], int(r["gene_pos"]), int(r["paralog_pos"]), r["gene_allele"], r["paralog_allele"], r["stable"] == "1", r.get("note", ""),
                            r.get("par_gene_like", "") or "", r.get("par_own", "") or ""))
    return tuple(sorted(out, key=lambda s: s.gene_pos))


def load_pair(key: str, data_dir: Path | None = None, build: str = "grch38") -> PairConfig:
    """The configuration of one gene and paralog pair from data/paralog_sites/pairs.json (GRCh38) or pairs_grch37.json (the lifted table, `tools/builders/build_grch37_paralog_sites.py`) and its site table.
    A build with no table for the pair raises KeyError: nothing is read at another build's positions."""
    base = data_dir or DATA_DIR
    if str(build).lower() not in ("grch38", "grch37"):
        raise KeyError(f"no paralog site table for build {build!r}")
    spec = json.loads((base / ("pairs.json" if str(build).lower() == "grch38" else "pairs_grch37.json")).read_text(encoding="utf-8"))[key]
    return PairConfig(key=key, chrom=spec["chrom"], gene=spec["gene"], paralog=spec["paralog"],
                      gene_window=tuple(spec["gene_window"]), paralog_window=tuple(spec["paralog_window"]),
                      gene_unique=tuple(spec["gene_unique"]) if spec.get("gene_unique") else None, paralog_unique=tuple(spec["paralog_unique"]) if spec.get("paralog_unique") else None,
                      controls=tuple(tuple(w) for w in spec["controls"]), sites=load_sites(base / spec["sites_file"]),
                      reference_build=spec.get("reference_build", "GRCh38"),
                      gene_block=tuple(spec["gene_block"]) if spec.get("gene_block") else None, paralog_block=tuple(spec["paralog_block"]) if spec.get("paralog_block") else None)


# ── reading an alignment ─────────────────────────────────────────────────────────────────────

def _open(path: str, reference: str | None) -> Any:
    import pysam
    pysam.set_verbosity(0)
    kw: dict[str, Any] = {"reference_filename": reference} if reference else {}
    return pysam.AlignmentFile(path, "rc" if str(path).endswith(".cram") else "rb", **kw)


def _contig(af: Any, chrom: str) -> str | None:
    names = set(af.references)
    bare = chrom[3:] if chrom.startswith("chr") else chrom
    for cand in (chrom, bare, "chr" + bare):
        if cand in names:
            return str(cand)
    return None


def _usable(read: Any) -> bool:
    return not (read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_qcfail or read.is_duplicate)


def _bases_at(af: Any, contig: str, window: tuple[int, int], positions: set[int]) -> dict[int, dict[str, int]]:
    """{position: {base: reads}} at the wanted positions: every mapping quality, primary alignments only, overlapping mates counted once."""
    out: dict[int, dict[str, int]] = {p: {} for p in positions}
    for col in af.pileup(contig, window[0] - 1, window[1], truncate=True, stepper="nofilter", min_base_quality=13, max_depth=1_000_000, ignore_overlaps=True):
        pos = col.reference_pos + 1
        if pos not in out:
            continue
        counts = out[pos]
        for pr in col.pileups:
            if pr.is_del or pr.is_refskip or not _usable(pr.alignment):
                continue
            b = pr.alignment.query_sequence[pr.query_position]
            counts[b] = counts.get(b, 0) + 1
    return out


def count_sites(af: Any, pair: PairConfig) -> list[SiteCount]:
    """The pooled counts at every site of the pair, from an open alignment (a slice or a person's own file)."""
    contig = _contig(af, pair.chrom)
    if contig is None:
        return []
    g = _bases_at(af, contig, pair.gene_window, {s.gene_pos for s in pair.sites})
    p = _bases_at(af, contig, pair.paralog_window, {s.paralog_pos for s in pair.sites})
    out: list[SiteCount] = []
    for s in pair.sites:
        cg, cp = g[s.gene_pos], p[s.paralog_pos]
        gx, gy = cg.get(s.gene_allele, 0), cg.get(s.paralog_allele, 0)
        px, py = cp.get(s.par_gene_like, 0), cp.get(s.par_own, 0)
        out.append(SiteCount(s, gx, gy, px, py, sum(cg.values()) + sum(cp.values()) - gx - gy - px - py))
    return out


def mean_depth(af: Any, contig: str, window: tuple[int, int], step: int = 25) -> float:
    """Mean read depth over a window (primary, non-duplicate reads of any mapping quality), sampled every `step` bases."""
    total = n = 0
    for col in af.pileup(contig, window[0] - 1, window[1], truncate=True, stepper="nofilter", min_base_quality=0, max_depth=1_000_000, ignore_overlaps=False):
        if col.reference_pos % step:
            continue
        total += sum(1 for pr in col.pileups if not (pr.is_del or pr.is_refskip) and _usable(pr.alignment))
        n += 1
    return total / n if n else 0.0


def read_depths(af: Any, pair: PairConfig) -> Depths | None:
    contig = _contig(af, pair.chrom)
    if contig is None:
        return None
    ctl = [mean_depth(af, contig, w) for w in pair.controls]
    return Depths(None if pair.gene_unique is None else mean_depth(af, contig, pair.gene_unique), None if pair.paralog_unique is None else mean_depth(af, contig, pair.paralog_unique),
                  sum(ctl) / len(ctl), None if pair.gene_block is None else mean_depth(af, contig, pair.gene_block), None if pair.paralog_block is None else mean_depth(af, contig, pair.paralog_block))


# ── calling ──────────────────────────────────────────────────────────────────────────────────

def _integer_cn(copies: float) -> int | None:
    r = round(copies)
    return int(r) if abs(copies - r) <= CN_TOLERANCE else None


def _shift(count: SiteCount, baseline: float) -> tuple[bool, str]:
    f, n = count.fraction_x, count.n
    if f is None or n < MIN_SITE_READS:
        return False, ""
    se = math.sqrt(max(baseline * (1 - baseline), 1e-9) / n) * OVERDISPERSION
    gap = f - baseline
    if abs(gap) >= MIN_SHIFT and abs(gap) / se >= Z_SHIFT:
        return True, "more_gene_like" if gap > 0 else "more_paralog_like"
    return False, ""


def _tracts(usable: list[SiteCount], baseline: float) -> tuple[list[Tract], set[str]]:
    """Runs of at least MIN_TRACT_SITES consecutive sites that shift the same way together, found by scoring every run of consecutive sites: the run's mean departure from the baseline must be at least
    MIN_TRACT_GAP and the sum of its sites' standardized departures at least TRACT_Z standard errors of that sum. The best runs are kept, none overlapping. Returns the tracts and the ids of the sites they cover."""
    z: list[float] = []
    gap: list[float] = []
    for c in usable:
        f = c.fraction_x if c.fraction_x is not None else baseline
        se = math.sqrt(max(baseline * (1 - baseline), 1e-9) / c.n) * OVERDISPERSION
        gap.append(f - baseline)
        z.append((f - baseline) / se)
    n = len(usable)
    cands: list[tuple[float, int, int, str]] = []
    for i in range(n):
        for j in range(i + MIN_TRACT_SITES - 1, n):
            k = j - i + 1
            g = sum(gap[i:j + 1]) / k
            zs = sum(z[i:j + 1]) / math.sqrt(k)
            if abs(g) >= MIN_TRACT_GAP and abs(zs) >= TRACT_Z and all((gap[m] > 0) == (g > 0) for m in range(i, j + 1)):
                cands.append((abs(zs), i, j, "more_gene_like" if g > 0 else "more_paralog_like"))
    cands.sort(reverse=True)
    taken: list[tuple[int, int, str]] = []
    for _, i, j, d in cands:
        if all(j < a or i > b for a, b, _ in taken):
            taken.append((i, j, d))
    taken.sort()
    tracts = [Tract(usable[i].site.gene_pos, usable[j].site.gene_pos, j - i + 1, round(statistics.mean(float(usable[m].fraction_x or 0.0) for m in range(i, j + 1)), 3), d) for i, j, d in taken]
    return tracts, {usable[m].site.site_id for i, j, _ in taken for m in range(i, j + 1)}


#: a joint fit of whole copy numbers to the depths and the pooled fraction: the relative spread of a depth-based copy number (the panel's robust SD at four copies was 4%) with a floor, and of the pooled fraction
JOINT_CN_SIGMA = 0.06
JOINT_CN_FLOOR = 0.12
JOINT_BASELINE_SIGMA = 0.05
#: the best whole-number fit must beat the next best by this much log-likelihood (7.4 to one), and must not itself be a poor fit
JOINT_MARGIN = 2.0
JOINT_MAX_MISFIT = 6.0
MAX_COPIES = 7
#: the depth-based number of copies of the shared sequence must lie this close to the whole number the fit picks (the panel's SD at four copies was 0.17)
JOINT_MAX_DEVIATION = 0.4
#: when the pooled fraction separates the best fit from the next by this much, the depth may sit a little farther from the whole number
JOINT_STRONG_MARGIN = 6.0
JOINT_MAX_DEVIATION_STRONG = 0.55


def _joint_cn(obs_gene: float | None, obs_par: float | None, total: float | None, baseline: float) -> tuple[int, int] | None:
    """The copy numbers (gene-like, paralog-like) that best explain the depth estimates and the pooled fraction, or None when two states fit about equally or the best fits poorly. Used where a pair has no window of
    one locus's own (HBA2/HBA1 has neither; PMS2/PMS2CL has none for the paralog), so a depth gives the number of copies of the shared sequence and the pooled fraction says how they divide."""
    fits: list[tuple[float, int, int]] = []
    for g in range(0, MAX_COPIES + 1):
        for p in range(0, MAX_COPIES + 1):
            if g + p == 0:
                continue
            ll = -0.5 * ((baseline - g / (g + p)) / JOINT_BASELINE_SIGMA) ** 2
            if total is not None:
                ll -= 0.5 * ((total - (g + p)) / max(JOINT_CN_FLOOR, JOINT_CN_SIGMA * (g + p))) ** 2
            if obs_gene is not None:
                ll -= 0.5 * ((obs_gene - g) / max(JOINT_CN_FLOOR, JOINT_CN_SIGMA * max(g, 1))) ** 2
            if obs_par is not None:
                ll -= 0.5 * ((obs_par - p) / max(JOINT_CN_FLOOR, JOINT_CN_SIGMA * max(p, 1))) ** 2
            fits.append((ll, g, p))
    fits.sort(reverse=True)
    if len(fits) < 2 or fits[0][0] < -JOINT_MAX_MISFIT or fits[0][0] - fits[1][0] < JOINT_MARGIN:
        return None
    g, p = fits[0][1], fits[0][2]
    limit = JOINT_MAX_DEVIATION if fits[0][0] - fits[1][0] < JOINT_STRONG_MARGIN else JOINT_MAX_DEVIATION_STRONG
    if (total is not None and abs(total - (g + p)) > limit) or (obs_gene is not None and abs(obs_gene - g) > CN_TOLERANCE) or (obs_par is not None and abs(obs_par - p) > CN_TOLERANCE):
        return None                          # a depth halfway between two whole numbers is not made a call by the pooled fraction, unless the fraction alone is decisive
    return g, p


def call_pair(counts: list[SiteCount], depths: Depths | None, pair: PairConfig) -> PooledCall:
    """The call for one gene and paralog pair from the pooled counts and the window depths."""
    def out(status: str, reason: str, **kw: Any) -> PooledCall:
        base: dict[str, Any] = dict(gene_copies=None, paralog_copies=None, gene_cn=None, paralog_cn=None, expected_fraction=None, baseline_fraction=None, sites_used=0,
                                    sites_total=len(pair.sites), tracts=(), shifted_sites=(), site_fractions=())
        base.update(kw)
        return PooledCall(status, reason, pair.gene, pair.paralog, **base)

    if depths is None or not counts:
        return out("not_assessed", f"the alignment holds no reads of {pair.chrom} at the windows of {pair.gene} and {pair.paralog}")
    if depths.control < MIN_CONTROL_DEPTH:
        return out("no_call", f"the control windows reach only {depths.control:.1f}x (at least {MIN_CONTROL_DEPTH:.0f}x is needed to read a copy number)")
    own = [d for d in (depths.gene_unique, depths.paralog_unique) if d is not None]
    if own and min(own) < MIN_LOCUS_DEPTH:
        return out("no_call", f"a locus's own window reaches only {min(own):.1f}x (at least {MIN_LOCUS_DEPTH:.0f}x is needed)")
    if depths.block_gene is not None and depths.block_paralog is not None and depths.block_gene + depths.block_paralog < MIN_LOCUS_DEPTH:
        return out("no_call", f"the shared stretch reaches only {depths.block_gene + depths.block_paralog:.1f}x over both loci (at least {MIN_LOCUS_DEPTH:.0f}x is needed)")
    ratio = 2.0 / depths.control
    obs_gene = None if depths.gene_unique is None else ratio * depths.gene_unique
    obs_par = None if depths.paralog_unique is None else ratio * depths.paralog_unique
    total = None if depths.block_gene is None or depths.block_paralog is None else ratio * (depths.block_gene + depths.block_paralog)
    joint = total is not None and (obs_gene is None or obs_par is None)
    c_gene, c_par = obs_gene, obs_par
    if joint:
        if c_par is None and c_gene is not None:
            c_par = total - c_gene             # an estimate to report; the whole numbers come from the joint fit below
        elif c_gene is None and c_par is not None:
            c_gene = total - c_par
    elif total is None and c_gene is not None and c_par is not None:
        total = c_gene + c_par
    gene_cn = None if joint or c_gene is None else _integer_cn(c_gene)
    par_cn = None if joint or c_par is None else _integer_cn(c_par)
    total_cn = None if total is None or joint else _integer_cn(total)
    if not joint and total is not None and total_cn is None and gene_cn is not None and par_cn is not None:
        total_cn = gene_cn + par_cn
    usable = [c for c in counts if c.site.stable and c.n >= MIN_SITE_READS and c.fraction_x is not None]
    if len(usable) < 10:
        return out("no_call", f"only {len(usable)} of {len(pair.sites)} sites have {MIN_SITE_READS} informative reads", gene_copies=c_gene, paralog_copies=c_par, gene_cn=gene_cn, paralog_cn=par_cn, sites_used=len(usable),
                   total_copies=total, total_cn=total_cn)
    fractions = [c.fraction_x for c in usable if c.fraction_x is not None]
    baseline = statistics.median(fractions)
    if joint:
        picked = _joint_cn(obs_gene, obs_par, total, baseline)
        if picked is None:
            return out("no_call", "the depth and the pooled fraction fit no whole number of copies of each locus clearly better than another", gene_copies=c_gene, paralog_copies=c_par, baseline_fraction=round(baseline, 3),
                       sites_used=len(usable), total_copies=total)
        gene_cn, par_cn = picked
        total_cn = gene_cn + par_cn
    expected = None
    if gene_cn is not None and par_cn is not None and gene_cn + par_cn > 0:
        expected = gene_cn / (gene_cn + par_cn)
    common: dict[str, Any] = dict(gene_copies=c_gene, paralog_copies=c_par, gene_cn=gene_cn, paralog_cn=par_cn, expected_fraction=expected, baseline_fraction=round(baseline, 3), sites_used=len(usable),
                                  total_copies=total, total_cn=total_cn)
    if total is None and c_gene is None and c_par is None:
        return out("no_call", "the pair has no depth window from which a copy number can be read", **common)
    if not joint and total is not None and total_cn is None:
        return out("no_call", "the number of copies of the shared sequence lies between two integers, so the sites cannot be read against it", **common)
    if not joint and (c_gene is not None or c_par is not None) and expected is None:
        return out("no_call", "a copy number lies between two integers, so the pooled fraction cannot be read against it", **common)
    if not joint and expected is not None and abs(baseline - expected) > MAX_BASELINE_GAP:
        return out("no_call", f"the pooled fraction ({baseline:.2f}) is not the one the copy numbers give ({expected:.2f}): the depth and the reads disagree", **common)
    tracts, covered = _tracts(usable, baseline)
    singles = [c.site.site_id for c in usable if _shift(c, baseline)[0] and c.site.site_id not in covered]
    return out("called", "pooled counts at the sites read against the copy numbers", **common, tracts=tuple(tracts), shifted_sites=tuple(singles),
               site_fractions=tuple((c.site.site_id, c.n, round(float(c.fraction_x), 3)) for c in usable if c.fraction_x is not None))


def read_pair(path: str, pair: PairConfig, *, reference: str | None = None) -> PooledCall:
    """Open an alignment (BAM, CRAM or a slice of one), count, and call: the whole of what this module does for one pair."""
    try:
        af = _open(path, reference)
    except (OSError, ValueError) as exc:
        return PooledCall("not_assessed", f"the alignment could not be opened ({type(exc).__name__})", pair.gene, pair.paralog, None, None, None, None, None, None, 0, len(pair.sites), (), (), ())
    try:
        return call_pair(count_sites(af, pair), read_depths(af, pair), pair)
    except (OSError, ValueError) as exc:
        return PooledCall("not_assessed", f"the alignment could not be read ({type(exc).__name__})", pair.gene, pair.paralog, None, None, None, None, None, None, 0, len(pair.sites), (), (), ())
    finally:
        af.close()


def slice_and_read(source: str, work_dir: str | Path, pair: PairConfig, *, reference: str | None = None, workers: int = 1) -> PooledCall:
    """Slice the pair's windows out of an alignment (a BAM or CRAM, local or a public CRAM over HTTPS, with the reference it was written against for a CRAM) into a private temporary folder, read it, and
    delete the slice: the whole of what a gene wrapper needs. An alignment that cannot be sliced or read is `not_assessed`, never normal."""
    import shutil
    import tempfile

    from core.read_slices import SliceError, extract_slice, refuse_synced_folder
    wd = Path(work_dir)
    refuse_synced_folder(wd)
    wd.mkdir(parents=True, exist_ok=True)
    tmp = Path(tempfile.mkdtemp(dir=str(wd), prefix=f"{pair.gene.lower()}_"))
    try:
        out = tmp / "slice.bam"
        try:
            extract_slice(source, pair.regions(), out, naming="ucsc", reference=reference, workers=workers)
        except (SliceError, OSError, ValueError, RuntimeError) as exc:
            return PooledCall("not_assessed", f"the alignment could not be sliced ({type(exc).__name__})", pair.gene, pair.paralog, None, None, None, None, None, None, 0, len(pair.sites), (), (), ())
        return read_pair(str(out), pair)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
