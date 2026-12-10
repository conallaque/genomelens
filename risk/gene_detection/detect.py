# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Gene-detection screen: every small variant a VCF carries inside a condition's gene(s), named, classified and flagged.

This is the engine behind the report's condition-detection section (BRCA1 first). It answers a narrower and more literal question than the
ClinVar screen in `risk.clinical_variants`: "what does this file carry in THIS gene, and what is each variant?" The screen lists
pathogenic and likely pathogenic matches across the genome; this lists everything in the gene, with a name (c., p.), a consequence
class, the ClinVar record (VCV and RCV accessions, classification, review stars) and a verdict flag.

DESIGN RULES, each one a defect found elsewhere in this repository
* ONE VERDICT. The classification of a variant comes from the same ClinVar table the screening section reads (`load_clinvar_table`),
  and the inheritance reading of a pathogenic variant comes from the same `_classify` the screening section calls. A vendored snapshot
  supplies what the screening table does not hold (benign, uncertain, accessions, names). Two classifiers in one report would sooner or later
  disagree, and a reader cannot tell which to believe.
* THE FLAG IS A STATEMENT ABOUT A REVIEW LEVEL. "Pathogenic?" is TRUE when ClinVar classifies the variant pathogenic or likely pathogenic
  AND the record has two or more review stars. A pathogenic variant with one star is shown as pathogenic-with-limited-review; it is never
  folded into "no pathogenic variant", because that line is the one sentence a reader may stop at.
* A NEGATIVE IS ONLY PRINTED WHEN THE SCREEN RAN. No VCF, a build other than GRCh37 or GRCh38, or a file with no sign that the gene was read at all
  gives "not assessed", with the reason. A GRCh37 file scanned with GRCh38 coordinates reads zero hits, which would otherwise print the
  reassuring sentence. On GRCh37 each gene's registry coordinates are moved by `data/gene_detection/grch37_lift.json`; a gene with no lift is not read and its conditions say so.
* ALLELES ARE PLUS-STRAND UNTIL NAMED. A VCF allele is GRCh38 plus strand; an HGVS allele is on the transcript strand. The annotator
  converts in one place (transcript.py) and a REF that disagrees with the vendored reference is flagged on the row, not silently trusted.
* NOTHING THAT IS ABSENT IS CALLED CLEAR. Small variants only; the report's scope and negative-result statements travel with every result.
"""
from __future__ import annotations

import bisect
import datetime
import gzip
import json
import re
from dataclasses import dataclass
from functools import cache, lru_cache
from pathlib import Path

from risk.clinical_variants import (CLINVAR_DIR, SCOPE_NOTES, _classify, _norm_chrom, allele_fraction, is_pathogenic_sig,
                                    load_clinvar_table, norm_key, zygosity_for_alt)

from .clingen_validity import for_condition as clingen_for_condition
from .clinvar_snapshot import DATA_DIR, load_lift, load_provenance, load_snapshot
from .condition_costs import cost as condition_cost
from .seq import vcf_anchor
from .transcript import GeneModel

try:                                                  # one definition of "enough depth/quality to read a call"
    from core.findings import MIN_DP_NEGATIVE as MIN_DEPTH, MIN_GQ_CONFIDENT as MIN_GQ
except ImportError:                                     # pragma: no cover - the constants exist in this repository
    MIN_DEPTH, MIN_GQ = 10, 20

def depth_floor(chrom: str, pos: int, build: str, sex: str | None) -> int:
    """The depth at which one record vouches for a base (ledger E-874). One copy of a chromosome is read at half the depth of two, so on a man's non-pseudoautosomal X or Y the floor is halved (rounded up);
    everywhere else, and wherever the sex is not male, it is MIN_DEPTH. `sex` is the program's own call (`inferred_sex`), so an unresolved sex keeps the full floor."""
    from core.locus_resolution import in_par
    if str(sex or "").strip().lower() != "male" or _norm_chrom(chrom) not in ("X", "Y") or in_par(chrom, pos, build):
        return MIN_DEPTH
    return -(-MIN_DEPTH // 2)


#: review stars at which a pathogenic classification counts as "pathogenic" in the flag (two or more submitters agreeing, or reviewed)
PATHOGENIC_MIN_STARS = 2
#: a ClinVar snapshot older than this many days is reported as stale (the screening table's own limit is 45; a snapshot is rebuilt by hand)
SNAPSHOT_STALE_DAYS = 90
#: variant types that change a protein or a splice site: a call of this kind with no ClinVar record still deserves a look
PROTEIN_ALTERING = {"missense", "nonsense", "frameshift", "inframe indel", "start lost", "stop lost", "splice", "protein altering", "complex"}
#: an intronic variant this far from every exon is not read for splicing; the page counts it and the JSON keeps it
DEEP_INTRONIC_BP = 50
#: A variant this common in the general population cannot be a rare-disease variant (ACMG BA1: an allele frequency above 5 percent is stand-alone evidence against). It no longer
#: raises "limited review" for a weakly reviewed or conflicting pathogenic-leaning ClinVar entry. A variant that meets the two-star pathogenic bar is never touched by this.
COMMON_AF = 0.05
_GNOMAD = {"p": None, "tried": False}


def _population_af(chrom: str, pos: int, ref: str, alt: str, build: str = "grch38") -> float | None:
    """gnomAD allele frequency of one exact allele, or None when no table is installed, the position has no record or the lookup fails. None never suppresses anything."""
    if not _GNOMAD["tried"]:
        _GNOMAD["tried"] = True
        try:
            from risk import novel_variants as _nv
            p = next(x for x in _nv._registry() if x.name == "gnomAD")
            _GNOMAD["p"] = p
        except (ImportError, OSError, StopIteration):       # pragma: no cover
            _GNOMAD["p"] = None
    if _GNOMAD["p"] is None or not _GNOMAD["p"].resolve(build):
        return None
    try:
        from risk import novel_variants as _nv
        ev = _nv.frequency_for(_GNOMAD["p"], str(chrom).removeprefix("chr"), pos, ref, alt)
        return ev.af if ev.af is not None else None
    except (ImportError, AttributeError):                   # pragma: no cover
        return None
_BENIGN = {"Benign", "Likely_benign", "Benign/Likely_benign"}

NEGATIVE_NOTE = (
    "No result here means 'no pathogenic variant was found by this screen', not 'no risk'. The screen reads small variants (single "
    "bases and short insertions or deletions) against ClinVar. It cannot see a deletion or duplication of whole exons, a change inside "
    "the gene's regulatory regions, or a variant ClinVar has not classified. It is not a clinical diagnostic test.")


DEFAULT_SECTION = "condition-detection"
ALL_SECTIONS = "all"


@dataclass(frozen=True)
class Condition:
    id: str
    name: str
    short: str
    genes: tuple
    inheritance: str
    description: str
    headline_none: str
    blind_spots: tuple                      # of {"text", "claims", "pmids"}; every sentence about what the screen cannot see names its source
    kind: str = "mendelian"                 # mendelian | susceptibility: the second never says "pathogenic" about a common risk genotype
    frequency: dict | None = None           # {"text", "population", "claims", "pmids"}: how common, from sourced evidence only
    genotype_rules: tuple = ()              # named-variant genotype readings, each with its sources
    named_variants: tuple = ()              # {"gene", "hgvs_c"}: always listed for attention when carried, whatever ClinVar says
    rules_only: bool = False                # the headline comes from a genotype reading alone: a pathogenic ClinVar variant no reading covers is listed, not headlined
    section: str = DEFAULT_SECTION          # which report section prints the condition ("condition-detection", "urologic")
    deletions_not_assessed: bool = False    # deletions or rearrangements may cause the condition and a screen of small variants cannot see them: a clean result is never "none detected"
    category: str = ""                      # the evidence framework's category letter, for grouping on the page (urologic section)
    validity: str = ""                      # the gene-disease validity grade, shown with the condition (urologic section)
    min_exon_fraction: float | None = None  # share of coding-exon bases that must be vouched at adequate depth before a clean negative is printed (None: the original rule)


def _with_costs(x):
    """RC7 D-A-208: every {cost:<id>} in a registry entry (description, blind spots, rule texts) is filled with the condition's labeled cost."""
    from .condition_costs import resolve_costs
    if isinstance(x, dict):
        return {k: _with_costs(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_with_costs(v) for v in x]
    return resolve_costs(x)


def _blind(b) -> dict:
    return b if isinstance(b, dict) else {"text": b, "claims": [], "pmids": []}


def _condition(cid: str, c: dict) -> Condition:
    c = _with_costs(c)
    return Condition(id=cid, name=c["name"], short=c["short"], genes=tuple(c["genes"]), inheritance=c["inheritance"],
                     description=c["description"], headline_none=c["headline_none"],
                     blind_spots=tuple(_blind(b) for b in c.get("blind_spots", ())), kind=c.get("kind", "mendelian"),
                     frequency=c.get("frequency"), genotype_rules=tuple(c.get("genotype_rules", ())),
                     named_variants=tuple(c.get("named_variants", ())), rules_only=bool(c.get("rules_only")),
                     section=c.get("section", DEFAULT_SECTION), deletions_not_assessed=bool(c.get("deletions_not_assessed")), category=c.get("category", ""),
                     validity=c.get("validity", ""), min_exon_fraction=c.get("min_exon_fraction"))


@lru_cache(maxsize=None)
def load_registry(data_dir: Path = DATA_DIR) -> dict:
    conds = json.loads((data_dir / "conditions.json").read_text())["conditions"]
    tr = json.loads((data_dir / "transcripts.json").read_text())["genes"]
    return {"conditions": {cid: _condition(cid, c) for cid, c in conds.items()}, "transcripts": tr}


@lru_cache(maxsize=None)
def load_model(gene: str, data_dir: Path = DATA_DIR, build: str = "grch38") -> GeneModel:
    """The gene's transcript model. On GRCh37 each exon, window and coding limit moves by the offset of the mapped segment it lies in (`data/gene_detection/grch37_lift.json`); the registry's own sequence stays as it is, and the bases GRCh37
    spells differently are listed in `model.assembly_differences`. KeyError for a gene that was not lifted (see `gene_lifted`)."""
    d = load_registry(data_dir)["transcripts"][gene]
    if build != "grch37":
        return GeneModel(d)
    runs = (load_lift(data_dir).get("genes") or {}).get(gene)
    if runs is None:
        raise KeyError(f"{gene} is not lifted to GRCh37")

    def at(lo: int, hi: int) -> int:
        for a, b, off in runs["segments"]:
            if a <= lo and hi <= b:
                return off
        raise KeyError(f"{gene}: {lo}-{hi} is not inside a mapped segment")
    moved = dict(d)
    moved["exons"] = [[a + at(a, b), b + at(a, b)] for a, b in d["exons"]]
    wins = []
    for a, b, seq in d["windows"]:
        for lo, hi, off in runs["windows"][f"{a}-{b}"]:     # the window as far as the mapped segment of each of its exons reaches
            wins.append([lo + off, hi + off, seq[lo - a:hi - a + 1]])
    moved["windows"] = wins
    moved["cds"] = {"start": int(d["cds"]["start"]) + at(int(d["cds"]["start"]), int(d["cds"]["start"])), "end": int(d["cds"]["end"]) + at(int(d["cds"]["end"]), int(d["cds"]["end"]))}
    m = GeneModel(moved)
    # Bases GRCh37 spells differently from the registry's (GRCh38) sequence, by GRCh37 position: (GRCh37 base, registry base). The registry is the transcript's own sequence and stays as it is; a call at such a
    # position is read in GRCh37's terms and translated to the registry's allele (`registry_view`).
    diffs: dict[int, tuple[str, str]] = {}
    for k, b37 in (runs.get("diffs") or {}).items():
        pos = int(k)
        for a, b, seq in d["windows"]:
            if a <= pos <= b:
                diffs[pos + at(pos, pos)] = (b37, seq[pos - a].upper())
                break
    m.assembly_differences = diffs
    return m


def _model(gene: str, build: str) -> GeneModel:
    """`load_model` called in the same form on GRCh38 as everywhere else, so one cached model (tests patch the cached snapshot and model objects in place)."""
    return load_model(gene) if build != "grch37" else load_model(gene, build=build)


def _snapshot(gene: str, build: str):
    return load_snapshot(gene) if build != "grch37" else load_snapshot(gene, build=build)


PARALOG_FLAG = "paralog region; may be mismapped"


@cache
def _paralog_doc(data_dir: Path = DATA_DIR) -> dict:
    try:
        return json.loads((data_dir / "paralog_regions.json").read_text())
    except (OSError, ValueError):
        return {}


def paralog_regions(gene: str, build: str = "grch38", data_dir: Path = DATA_DIR) -> list[tuple[int, int]]:
    """Stretches of the gene's exon windows, in the build's own coordinates, where the genome carries another near-identical copy, so short reads there may be placed on the wrong copy
    (`data/gene_detection/paralog_regions.json`, tools/builders/build_gene_detection_paralog_regions.py). [] when none or when the table is absent."""
    ivs = (_paralog_doc(data_dir).get("regions") or {}).get(gene) or []
    if build != "grch37":
        return [(int(a), int(b)) for a, b in ivs]
    pieces = [p for ps in ((load_lift(data_dir).get("genes") or {}).get(gene, {}).get("windows") or {}).values() for p in ps]
    out = []
    for a, b in ivs:
        for lo, hi, off in pieces:
            x, y = max(a, lo), min(b, hi)
            if x <= y:
                out.append((x + off, y + off))
    return sorted(set(out))


def gene_lifted(gene: str, build: str, data_dir: Path = DATA_DIR) -> bool:
    return build != "grch37" or gene in (load_lift(data_dir).get("genes") or {})


# ── reading the VCF ────────────────────────────────────────────────────────────────────────────────────────────────────
def _spans(models: dict) -> dict:
    out: dict[str, list] = {}
    for g, m in models.items():
        lo, hi = m.span_g()
        out.setdefault(_norm_chrom(m.chrom), []).append((lo, hi, g))
    for v in out.values():
        v.sort()
    return out


def _end_of(info: str) -> int | None:
    for kv in info.split(";"):
        if kv.startswith("END="):
            try:
                return int(kv[4:])
            except ValueError:
                return None
    return None


def _depth_of(info: str, fmt: str, sample: str) -> int | None:
    """The depth a record vouches with: a reference block's MinDP, else the sample's MIN_DP, else its DP. None when the file states none."""
    for kv in info.split(";"):
        if kv.startswith("MinDP="):
            try:
                return int(float(kv[6:]))
            except ValueError:
                return None
    ff = _format_fields(fmt, sample)
    for k in ("MIN_DP", "DP"):
        v = ff.get(k)
        if v not in (None, ".", ""):
            try:
                return int(float(v))
            except ValueError:
                return None
    return None


def read_gene_records(vcf_path: str, models: dict) -> tuple[dict, dict]:
    """Records overlapping each gene's transcript span, plus reference-block intervals, in one pass (or one tabix query per gene).

    Returns ({gene: [record, ...]}, {gene: [(start, end), ...] reference blocks and every record's own extent}).
    A record is {"chrom","pos","ref","alts","filter","fmt","sample","id","end"}.
    """
    spans = _spans(models)
    recs: dict[str, list] = {g: [] for g in models}
    blocks: dict[str, list] = {g: [] for g in models}

    def take(cols: list, gene: str, lo: int, hi: int) -> None:
        try:
            pos = int(cols[1])
        except ValueError:
            return
        info = cols[7] if len(cols) > 7 else ""
        end = _end_of(info) or (pos + len(cols[3]) - 1)
        if end < lo or pos > hi:
            return
        blocks[gene].append((pos, end))
        fmt, sample = (cols[8] if len(cols) > 8 else ""), (cols[9] if len(cols) > 9 else "")
        alts = cols[4].split(",")
        recs[gene].append({"chrom": _norm_chrom(cols[0]), "pos": pos, "id": cols[2], "ref": cols[3], "alts": alts,
                           "filter": cols[6] if len(cols) > 6 else ".", "fmt": fmt, "sample": sample, "end": end,
                           "min_dp": _depth_of(info, fmt, sample),
                           # a non-variant record (a gVCF block, or an all-sites file's "." site) shows the caller also wrote where it found nothing
                           "is_block": "END=" in info or all(a in (".", "", "<*>", "<NON_REF>") for a in alts)})

    path = str(vcf_path)
    try:
        import pysam                                      # optional (requirements.txt "wgs"): without it a large file is streamed
    except ImportError:
        pysam = None
    if pysam is not None and path.lower().endswith((".gz", ".bgz")) and (Path(path + ".tbi").exists() or Path(path + ".csi").exists()):
        tf = pysam.TabixFile(path)
        contigs = set(tf.contigs)
        for g, m in models.items():
            lo, hi = m.span_g()
            for name in (m.chrom, "chr" + m.chrom):
                if name in contigs:
                    for ln in tf.fetch(name, max(lo - 1, 0), hi):
                        take(ln.split("\t"), g, lo, hi)
                    break
        tf.close()
        return recs, blocks

    opener = gzip.open if path.lower().endswith((".gz", ".bgz")) else open
    with opener(path, "rt", errors="ignore") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            tab = line.find("\t")
            chrom = _norm_chrom(line[:tab])
            regions = spans.get(chrom)
            if not regions:
                continue
            tab2 = line.find("\t", tab + 1)
            try:
                pos = int(line[tab + 1:tab2])
            except ValueError:
                continue
            for lo, hi, g in regions:
                if pos > hi:
                    continue
                if pos >= lo or "END=" in line:           # a reference block may start before the gene and run into it
                    take(line.rstrip("\n").split("\t"), g, lo, hi)
    return recs, blocks


def phase_of(fmt: str, sample: str, alt_index: int) -> dict:
    """Which haplotype(s) of a PHASED call carry this ALT, and the call's phase set. Two variants are known to sit on opposite copies only when both calls are
    phased, both name the SAME phase set (PS), and the ALT haplotypes differ. A phased call without a PS is not read as sharing a phase set with anything:
    callers differ on what a missing PS means, and guessing it would turn "phase unknown" into "trans". GATK HaplotypeCaller names its physical-phasing group
    PID instead of PS, so PID stands in when PS is absent (an explicit PS wins)."""
    ff = _format_fields(fmt, sample)
    gt = ff.get("GT", "")
    if "|" not in gt or "/" in gt:
        return {"phased": False, "phase_set": None, "alt_haplotypes": []}
    ps = ff.get("PS", "")
    if ps in ("", "."):
        ps = ff.get("PID", "")
    return {"phased": True, "phase_set": ps if ps not in ("", ".") else None,
            "alt_haplotypes": [i for i, a in enumerate(gt.split("|")) if a == str(alt_index)]}


def _row_phase(fmt: str, sample: str, ai: int, rec: dict) -> dict:
    """`phase_of`, plus what the relation of two rows needs: the position and every alternate allele the genotype carries there (a `1/2` genotype puts two different
    variants on the two copies, phased or not)."""
    d = phase_of(fmt, sample, ai) if sample else {"phased": False, "phase_set": None, "alt_haplotypes": []}
    gt = _format_fields(fmt, sample).get("GT", "") if sample else ""
    d.update({"alt_index": ai, "site": f"{rec['chrom']}:{rec['pos']}:{rec['ref']}",
              "site_alts": sorted({int(x) for x in re.split(r"[/|]", gt) if x.isdigit() and int(x) > 0})})
    return d


READ_BACKED = "read-backed phase set"


def phase_relation(a: dict, b: dict) -> tuple[str, str]:
    """(relation, basis) of two carried variants: "trans" (different copies), "cis" (the same copy) or "unknown".

    Two alternate alleles of one position are on different copies whatever the phasing. Otherwise both calls must be phased INTO THE SAME NAMED PHASE SET
    (a `PS` or `PID` tag, which a read-backed or pedigree phaser writes), each carrying the allele on exactly one haplotype. Phased genotypes with no named set
    are not compared: nothing here guesses what a missing tag means."""
    pa, pb = a.get("phase") or {}, b.get("phase") or {}
    if not pa or not pb:
        return "unknown", "none"
    if pa.get("site") and pa["site"] == pb.get("site") and pa["alt_index"] != pb["alt_index"] and {pa["alt_index"], pb["alt_index"]} <= set(pa["site_alts"]):
        return "trans", "two alleles at one position"
    ha, hb = pa.get("alt_haplotypes") or [], pb.get("alt_haplotypes") or []
    if pa.get("phased") and pb.get("phased") and pa.get("phase_set") and pa["phase_set"] == pb.get("phase_set") and len(ha) == 1 and len(hb) == 1:
        return ("cis" if ha == hb else "trans"), READ_BACKED
    return "unknown", "none"


def _allele_groups(rows: list) -> list[list]:
    """Rows grouped into the alleles (copies of the gene) they sit on: variants phased onto one copy by a named phase set are ONE allele. Variants whose phase is
    unknown stay separate, so the count never falls below what was observed unless the phasing is read-backed."""
    groups: list[list] = []
    for r in rows:
        for g in groups:
            rel, basis = phase_relation(g[0], r)
            if rel == "cis":
                g.append(r)
                break
        else:
            groups.append([r])
    return groups


def _format_fields(fmt: str, sample: str) -> dict:
    keys, vals = (fmt or "").split(":"), (sample or "").split(":")
    return dict(zip(keys, vals))


def _gq_of(fmt: str, sample: str) -> int | None:
    v = _format_fields(fmt, sample).get("GQ")
    try:
        return int(float(v)) if v not in (None, ".", "") else None
    except ValueError:
        return None


def _merge(intervals: list) -> list:
    out: list[list[int]] = []
    for s, e in sorted(intervals):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


def _covered_bases(spans_g: list, intervals: list) -> int:
    merged = _merge(intervals)
    total = 0
    for lo, hi in spans_g:
        for s, e in merged:
            a, b = max(lo, s), min(hi, e)
            if a <= b:
                total += b - a + 1
    return total


def exon_coverage(model: GeneModel, exon_spans: list, records: list, mask, *, sex: str | None = None, build: str = "grch38") -> dict:
    """How much of the coding-exon span the file vouches for, and at what depth.

    `any`: bases inside any record's extent (a variant, or a reference block of whatever depth). `adequate`: bases inside a record whose stated depth
    is at least MIN_DEPTH (halved on a man's non-pseudoautosomal X or Y, `depth_floor`; a record that states none is given the benefit of the doubt) or inside a declared callable region. `block_evidence` is true
    when the file shows reference blocks or a callable-region mask at all: only then is a thin fraction evidence of a gap rather than a property of
    a variant-only file, which records variants and nothing else.
    """
    total = sum(hi - lo + 1 for lo, hi in exon_spans)
    if not total:
        return {"exon_bases_all": 0, "exon_fraction_vouched": 0.0, "exon_fraction_adequate": 0.0, "block_evidence": False}
    chrom = model.chrom
    any_cov, adq_cov = [bytearray(hi - lo + 1) for lo, hi in exon_spans], [bytearray(hi - lo + 1) for lo, hi in exon_spans]
    for r in records:
        ok = r.get("min_dp") is None or r["min_dp"] >= depth_floor(chrom, r["pos"], build, sex)
        for i, (lo, hi) in enumerate(exon_spans):
            a, b = max(lo, r["pos"]), min(hi, r["end"])
            if a <= b:
                any_cov[i][a - lo:b - lo + 1] = b"\x01" * (b - a + 1)
                if ok:
                    adq_cov[i][a - lo:b - lo + 1] = b"\x01" * (b - a + 1)
    mask_hit = False
    if mask is not None:
        for i, (lo, hi) in enumerate(exon_spans):
            for g in range(lo, hi + 1):
                if mask.covers(chrom, g):
                    any_cov[i][g - lo] = adq_cov[i][g - lo] = 1
                    mask_hit = True
    n_any, n_adq = sum(sum(a) for a in any_cov), sum(sum(a) for a in adq_cov)
    return {"exon_bases_all": total, "exon_fraction_vouched": round(n_any / total, 4), "exon_fraction_adequate": round(n_adq / total, 4),
            "block_evidence": bool(mask_hit or any(r.get("is_block") for r in records))}


# ── one gene ───────────────────────────────────────────────────────────────────────────────────────────────────────────
def _verdict(snapshot_rec, table_rec) -> dict:
    """Classification of one variant. The screening table wins where it has the record; the snapshot fills the rest."""
    if table_rec is not None:
        sig, stars, source = table_rec["sig"], int(table_rec["stars"]), "screening table"
        cond = (table_rec.get("condition") or "").replace("_", " ")
    elif snapshot_rec is not None:
        sig, stars, source = snapshot_rec.significance, snapshot_rec.stars, "gene snapshot"
        cond = snapshot_rec.conditions
    else:
        return {"in_clinvar": False, "significance": "", "stars": 0, "review_status": "", "source": "", "conditions": ""}
    return {"in_clinvar": True, "significance": sig, "stars": stars,
            "review_status": snapshot_rec.review_status if snapshot_rec is not None else "", "source": source, "conditions": cond}


def _humanize_sig(sig: str) -> str:
    return sig.replace("_", " ").replace("|", ", ") if sig else "not in ClinVar"


def zygosity_class(zyg: str, on_x: bool, sex: str | None) -> str:
    """What a genotype means for the carrier's own copies. A male has one X: a single called copy reads hemizygous (haploid, or
    homozygous in a diploid caller), and a heterozygous call on his non-PAR X is discordant, not a genotype."""
    if not on_x:
        return zyg
    s = str(sex or "").strip().lower()
    if s == "male":
        return "discordant_heterozygous" if zyg == "heterozygous" else "hemizygous"
    if s == "female":
        return zyg
    return f"sex_unresolved_{zyg}"


# ── a base the two assemblies spell differently ────────────────────────────────────────────────────────────────────────
def _split_gt(sample: str) -> tuple[list[str], str, list[str]]:
    """(allele numbers, separator, the sample's other fields) of a genotype string."""
    vals = (sample or "").split(":")
    gt = vals[0].replace("|", "/") if vals else ""
    sep = "|" if vals and "|" in vals[0] else "/"
    return [x for x in gt.split("/") if x != ""], sep, vals[1:]


def _translate_record(rec: dict, b37: str, b38: str) -> dict | None:
    """One callset record at a position where GRCh37's reference base (`b37`) is not the registry's (`b38`), re-expressed against the registry: its REF becomes `b38`, the base `b37` becomes an allele like
    any other, and the genotype and allele depths are renumbered to match. The call is not changed, only the letters it is written in. None when the record is not a plain single-base change."""
    letters = [rec["ref"].upper()] + [a.upper() for a in rec["alts"]]
    if rec["ref"].upper() != b37 or any(len(a) != 1 or a not in "ACGT" for a in letters if not a.startswith("<") and a != "*"):
        return None
    new_alts = [b37] + [a for a in letters[1:] if a in "ACGT" and a != b37 and a != b38 and len(a) == 1]
    new_alts = list(dict.fromkeys(new_alts))

    def renum(i: int) -> str:
        if i >= len(letters) or letters[i] not in ("A", "C", "G", "T"):
            return "."
        ch = letters[i]
        return "0" if ch == b38 else str(new_alts.index(ch) + 1)
    nums, sep, rest = _split_gt(rec["sample"])
    try:
        gt = sep.join(renum(int(x)) if x != "." else "." for x in nums)
    except ValueError:
        return None
    keys = (rec["fmt"] or "").split(":")
    fields = list(rec["sample"].split(":")[1:]) if rec["sample"] else []
    fields += [""] * (len(keys) - 1 - len(fields))
    if "AD" in keys:
        j = keys.index("AD") - 1
        try:
            ad = [int(x) for x in fields[j].split(",")]
            nad = [0] * (len(new_alts) + 1)
            for i, d in enumerate(ad[:len(letters)]):
                ch = letters[i]
                if ch in ("A", "C", "G", "T"):
                    nad[0 if ch == b38 else new_alts.index(ch) + 1] += d
            fields[j] = ",".join(map(str, nad))
        except (ValueError, IndexError):
            fields[j] = "."
    out = dict(rec)
    out.update(ref=b38, alts=new_alts, sample=":".join([gt, *fields]), orig={"ref": b37, "registry_ref": b38}, is_block=False)
    return out


def _reference_genotype(records: list, q: int, b37: str, b38: str, mask, chrom: str, *, sex: str | None = None, build: str = "grch37") -> dict | None:
    """The call a file makes at `q` without writing a variant there: it read GRCh37's own base on both copies. Only when the file vouches (a reference block at adequate depth, or a declared callable
    region): then the person carries `b37` twice, which against the registry is a homozygous change. A variant-only file says nothing about an absent record, so nothing is made up."""
    for r in records:
        if r.get("is_block") and r["pos"] <= q <= r["end"] and r.get("min_dp") is not None and r["min_dp"] >= depth_floor(chrom, q, build, sex):
            return {"chrom": r["chrom"], "pos": q, "id": ".", "ref": b38, "alts": [b37], "filter": r.get("filter", "."), "fmt": "GT:DP", "sample": f"1/1:{r['min_dp']}", "end": q,
                    "min_dp": r["min_dp"], "is_block": False, "orig": {"ref": b37, "registry_ref": b38}, "synthesized": "reference block"}
    if mask is not None and mask.covers(chrom, q):
        return {"chrom": _norm_chrom(chrom), "pos": q, "id": ".", "ref": b38, "alts": [b37], "filter": "PASS", "fmt": "GT", "sample": "1/1", "end": q, "min_dp": None, "is_block": False,
                "orig": {"ref": b37, "registry_ref": b38}, "synthesized": "callable region"}
    return None


def registry_view(records: list, differs: dict, mask, chrom: str, skipped: dict, *, sex: str | None = None, build: str = "grch37") -> list:
    """The gene's records with every position GRCh37 spells differently from the registry written against the registry (see `_translate_record`, `_reference_genotype`). A record that overlaps such a position
    and is not a plain single-base change is left out and counted under `assembly_difference`; a position the file does not speak about is counted under `assembly_difference_unread`."""
    out, done = [], set()
    for rec in records:
        hit = [q for q in range(rec["pos"], rec["pos"] + len(rec["ref"])) if q in differs]
        if not hit or rec.get("is_block"):
            out.append(rec)
            continue
        new = _translate_record(rec, *differs[hit[0]]) if len(hit) == 1 and len(rec["ref"]) == 1 else None
        if new is None:
            skipped["assembly_difference"] = skipped.get("assembly_difference", 0) + 1
            continue
        out.append(new)
        done.add(hit[0])
    for q, (b37, b38) in differs.items():
        if q in done:
            continue
        syn = _reference_genotype(records, q, b37, b38, mask, chrom, sex=sex, build=build)
        if syn is not None:
            out.append(syn)
        else:
            skipped["assembly_difference_unread"] = skipped.get("assembly_difference_unread", 0) + 1
    return out


def analyze_gene(gene: str, records: list, blocks: list, *, clinvar_table: dict | None, mask, sex: str | None,
                 named: tuple = (), build: str = "grch38") -> dict:
    model, snap = _model(gene, build), _snapshot(gene, build)
    on_x = _norm_chrom(model.chrom) == "X"
    named_c = {n["hgvs_c"] for n in named if n.get("gene") == gene}
    rows: list[dict] = []
    skipped = {"symbolic": 0, "not_carried": 0}
    paralogs = paralog_regions(gene, build)
    differs = getattr(model, "assembly_differences", None) or {}
    if differs:
        records = registry_view(records, differs, mask, model.chrom, skipped, sex=sex, build=build)
    for rec in records:
        for ai, alt in enumerate(rec["alts"], start=1):
            if alt in (".", "", "*") or alt.startswith("<"):
                skipped["symbolic"] += 1
                continue
            zyg = (zygosity_for_alt(rec["sample"], ai, model.chrom, rec["pos"])
                   if rec["sample"] else "unknown")
            if zyg is None:
                skipped["not_carried"] += 1
                continue
            ann = model.annotate(rec["pos"], rec["ref"], alt)
            if ann is None:
                skipped["symbolic"] += 1
                continue
            srec = snap.lookup(ann.normalized) if snap else None
            trec = None
            if clinvar_table is not None:
                o = rec.get("orig")            # the table is in the file's own terms: against GRCh37's base, and the base GRCh37 itself carries is no variant there
                trec = None if (o and alt == o["ref"]) else clinvar_table.get(norm_key(rec["chrom"], rec["pos"], o["ref"] if o else rec["ref"], alt))
                if trec is None and not (o and alt == o["ref"]):                                    # a right-aligned caller against a left-aligned table
                    try:
                        p, r, a = vcf_anchor(*ann.normalized, model.plus_base)
                        trec = clinvar_table.get(norm_key(rec["chrom"], p, r, a))
                    except ValueError:
                        trec = None
            v = _verdict(srec, trec)
            sig = v["significance"]
            plp = is_pathogenic_sig(sig)
            conflict_plp = ("Conflicting" in sig) and srec is not None and "athogenic" in (srec.conflict_detail or "")
            frac, depth = allele_fraction(rec["fmt"], rec["sample"], ai)
            ff = _format_fields(rec["fmt"], rec["sample"])
            if depth is None and ff.get("DP", ".") not in (".", ""):
                try:
                    depth = int(float(ff["DP"]))
                except ValueError:
                    pass
            gq = _gq_of(rec["fmt"], rec["sample"])
            qflags = []
            if rec["filter"] not in ("PASS", ".", ""):
                qflags.append(f"filter {rec['filter']}")
            if depth is not None and depth < depth_floor(rec["chrom"], rec["pos"], build, sex):
                qflags.append(f"depth {depth}")
            if gq is not None and gq < MIN_GQ:
                qflags.append(f"genotype quality {gq}")
            if zyg == "heterozygous" and frac is not None and (frac < 0.2 or frac > 0.8):
                qflags.append(f"allele fraction {frac:.0%}")
            if depth is None and frac is None:
                qflags.append("no depth evidence in this file")
            if rec.get("orig"):
                qflags.append(f"GRCh37 spells this base {rec['orig']['ref']} where the registry has {rec['orig']['registry_ref']}: read in the file's terms and translated"
                              + (f" (the file wrote no variant; read from a {rec['synthesized']})" if rec.get("synthesized") else ""))
            in_paralog = any(rec["pos"] <= hi and rec["pos"] + len(rec["ref"]) - 1 >= lo for lo, hi in paralogs)
            if in_paralog:
                qflags.append(PARALOG_FLAG)                      # kept, never dropped: a read from the other copy would look like this
            if ann.ref_check == "mismatch":
                qflags.append(f"reference allele differs from {'GRCh37' if build == 'grch37' else 'GRCh38'}")
            flagged = bool(plp and v["stars"] >= PATHOGENIC_MIN_STARS)
            limited = bool(plp and v["stars"] < PATHOGENIC_MIN_STARS)
            pop_af = None
            if (limited or conflict_plp) and not flagged and not rec.get("orig"):
                pop_af = _population_af(rec["chrom"], rec["pos"], rec["ref"], alt, build)
                if pop_af is not None and pop_af >= COMMON_AF:
                    limited, conflict_plp = False, False         # too common in the population to be a rare-disease variant
            benign = sig in _BENIGN
            if flagged or limited or conflict_plp or ann.hgvs_c in named_c:
                tier = "attention"
            elif v["in_clinvar"] and not benign:
                tier = "attention"
            elif not v["in_clinvar"] and (ann.variant_type in PROTEIN_ALTERING or ann.variant_type == "splice region"):
                tier = "attention"
            else:
                tier = "other"
            rows.append({
                "gene": gene, "chrom": rec["chrom"], "pos": rec["pos"], "ref": rec["ref"], "alt": alt,
                "hgvs_c": ann.hgvs_c, "hgvs_p": ann.hgvs_p, "effect": ann.effect, "variant_type": ann.variant_type,
                "consequence": ann.consequence, "consequences": list(ann.consequences), "location": ann.location, "exon": ann.exon,
                "legacy_exon": ann.legacy_exon, "splice_region": ann.splice_region, "annotation_flags": list(ann.flags),
                "deep_intronic": ann.variant_type == "intronic" and ann.intron_distance > DEEP_INTRONIC_BP,
                "ref_check": ann.ref_check,
                "clinvar": {"in_clinvar": v["in_clinvar"], "vcv": srec.vcv if srec else "", "rcvs": list(srec.rcvs) if srec else [],
                            "significance": sig, "significance_text": _humanize_sig(sig), "review_status": v["review_status"],
                            "stars": v["stars"], "conditions": v["conditions"], "title": srec.title if srec else "",
                            "classification_source": v["source"],
                            "table_and_snapshot_agree": (None if (srec is None or trec is None) else
                                                         (srec.significance == trec["sig"] and srec.stars == int(trec["stars"])))},
                "pathogenic": flagged, "plp_limited_review": limited, "conflicting_includes_plp": bool(conflict_plp),
                **({"population_af": pop_af, "common_in_population": pop_af >= COMMON_AF} if pop_af is not None else {}),
                "zygosity": zyg, "zygosity_class": zygosity_class(zyg, on_x, sex), "named_variant": ann.hgvs_c in named_c,
                "phase": _row_phase(rec["fmt"], rec["sample"], ai, rec),
                "allele_fraction": frac, "depth": depth, "genotype_quality": gq, "filter": rec["filter"],
                "quality_flags": qflags, "tier": tier,
                "paralog_region": in_paralog, "call_confidence": "Low" if in_paralog else None,
            })

    # the screening section's own reading of every >=1-star pathogenic variant, so inheritance wording is not written twice
    plp_findings = []
    for r in rows:
        c = r["clinvar"]
        if is_pathogenic_sig(c["significance"]) and c["stars"] >= 1:
            plp_findings.append({"chrom": r["chrom"], "pos": r["pos"], "ref": r["ref"], "alt": r["alt"], "gene": gene,
                                 "condition": c["conditions"], "significance": c["significance"], "stars": c["stars"], "vc": "",
                                 "is_vus": False, "zygosity": r["zygosity"], "allele_fraction": r["allele_fraction"], "depth": r["depth"]})
    classified = _classify(plp_findings, 0, sex)["findings"] if plp_findings else []
    reading = {(f["pos"], f["alt"]): f for f in classified}
    for r in rows:
        f = reading.get((r["pos"], r["alt"]))
        r["screen_category"] = f["category"] if f else None
        r["inheritance_reading"] = f["interpretation"] if f else None
        r["inheritance"] = f.get("inheritance") if f else None
        r["xl_state"] = f.get("xl_state") if f else None

    exon_spans = [(lo, hi) for lo, hi in model.exons_g]
    exon_bases = sum(hi - lo + 1 for lo, hi in exon_spans)
    block_bases = _covered_bases(exon_spans, [(s, e) for s, e in blocks])
    mask_bases = 0
    if mask is not None:
        mask_bases = sum(1 for lo, hi in exon_spans for g in range(lo, hi + 1) if mask.covers(model.chrom, g))
    in_exons = sum(1 for s, e in blocks if any(s <= hi and e >= lo for lo, hi in exon_spans))
    coverage = {"records_in_gene": len(records), "records_overlapping_exons": in_exons, "exon_bases": exon_bases,
                "bases_vouched_by_records_or_blocks": block_bases, "bases_vouched_by_callable_regions": mask_bases}
    coverage["read"] = bool(records) or mask_bases > 0
    coverage.update(exon_coverage(model, exon_spans, records, mask, sex=sex, build=build))

    rank = lambda r: (not r["pathogenic"], not r["plp_limited_review"], not r["conflicting_includes_plp"],   # noqa: E731
                      r["clinvar"]["significance"] != "Uncertain_significance", r["pos"])
    attention = sorted([r for r in rows if r["tier"] == "attention"], key=rank)
    other = sorted([r for r in rows if r["tier"] == "other"], key=lambda r: r["pos"])
    checked = [r for r in rows if r["ref_check"] in ("match", "mismatch")]
    mism = [r for r in checked if r["ref_check"] == "mismatch"]
    return {
        "gene": gene, "transcript": model.refseq_transcript, "ensembl_transcript": model.ensembl_transcript, "strand": model.strand,
        "span": {"chrom": model.chrom, "start": model.span_g()[0], "end": model.span_g()[1]},
        "attention": attention, "other": other,
        "n_variants": len(rows), "n_pathogenic": sum(r["pathogenic"] for r in rows),
        "n_plp_limited_review": sum(r["plp_limited_review"] for r in rows),
        "n_conflicting_includes_plp": sum(r["conflicting_includes_plp"] for r in rows),
        "n_reference_mismatch": len(mism), "n_reference_checked": len(checked), "coverage": coverage, "skipped": skipped,
        "snapshot": {"release": snap.release_date if snap else "", "records": len(snap) if snap else 0},
    }


# ── genotype rules ─────────────────────────────────────────────────────────────────────────────────────────────────────
_UNSPECIFIED = ("not provided", "not specified", "inborn genetic diseases", "see cases")


def _trait_ok(req: dict, row: dict) -> bool:
    """A requirement may demand that ClinVar's condition for the variant is the one the reading is about (an SCN5A variant filed for Brugada syndrome
    is not a cardiomyopathy finding). `trait_any`: regexes, any of which must match one of the record's conditions; `trait_unspecified`: a record with no
    named condition passes."""
    pats = req.get("trait_any")
    if not pats:
        return True
    pats = [pats] if isinstance(pats, str) else pats
    items = [t.strip().lower() for t in re.split(r"[|;]", row["clinvar"].get("conditions") or "") if t.strip()]
    if not items:
        return bool(req.get("trait_unspecified"))
    if any(re.search(p, t, re.I) for p in pats for t in items):
        return True
    return bool(req.get("trait_unspecified")) and all(t in _UNSPECIFIED or t.startswith(_UNSPECIFIED) for t in items)


def _req_matches(req: dict, row: dict, sex: str | None) -> bool:
    genes = req.get("gene")
    if genes and row["gene"] not in ([genes] if isinstance(genes, str) else genes):
        return False
    hc = req.get("hgvs_c")
    if hc and row["hgvs_c"] not in ([hc] if isinstance(hc, str) else hc):
        return False
    hp = req.get("hgvs_p")              # a published protein change (one frameshift has several c. spellings); opt-in, exact match
    if hp and row.get("hgvs_p") not in ([hp] if isinstance(hp, str) else hp):
        return False
    want = req.get("zygosity", "any")
    zc = row["zygosity_class"]
    if want != "any" and zc not in ([want] if isinstance(want, str) else want):
        return False
    if want == "any" and zc.startswith("discordant"):
        return False
    if req.get("classification") == "P/LP" and not row["pathogenic"]:       # any pathogenic or likely pathogenic variant (ClinVar, >= 2 stars) of the gene
        return False
    if req.get("consequence_in") and not (set(req["consequence_in"]) & ({row["consequence"]} | set(row.get("consequences") or ()))):
        return False
    return _trait_ok(req, row)


def _weight(req: dict, row: dict) -> int:
    """With `count_unit: alleles` a homozygous genotype counts as two."""
    return 2 if str(req.get("count_unit", "")).startswith("allele") and row["zygosity_class"] == "homozygous" else 1


def _count_matching(x: dict, rows: list, sex) -> int:
    """How many variants match an exclusion (or, with `phase_aware`, how many copies of the gene they sit on)."""
    m = [r for r in rows if _req_matches(x, r, sex)]
    return len(_allele_groups(m)) if x.get("phase_aware") else len(m)


def _enough(req: dict, rows: list, sex, used: list) -> list | None:
    """The distinct rows that satisfy a requirement, or None when fewer than `count` of them (alleles, when so stated) are carried.

    With `phase_aware` the count is of COPIES of the gene, not variants: two variants phased onto one copy by a read-backed phase set are one copy, and the
    hit is every variant on the copies counted (so a recessive condition's second copy is not assumed from two variants that share one)."""
    m = [r for r in rows if _req_matches(req, r, sex) and not any(r is u for u in used)]
    if req.get("phase_aware"):
        return m if len(_allele_groups(m)) >= int(req.get("count", 1)) else None
    if sum(_weight(req, r) for r in m) < int(req.get("count", 1)):
        return None
    return m if str(req.get("count_unit", "")).startswith("allele") else m[:int(req.get("count", 1))]


def thin_coverage(cond: Condition, per_gene: dict) -> list[dict]:
    """The condition's genes whose coding exons the file covers at adequate depth by less than the condition asks (`min_exon_fraction`), when the file shows reference
    blocks or a callable-region list at all (a variant-only file shows neither, so nothing can be said). Empty for a condition that sets no fraction."""
    if cond.min_exon_fraction is None:
        return []
    return [g for g in (per_gene[x] for x in cond.genes)
            if g["coverage"].get("block_evidence") and g["coverage"].get("exon_fraction_adequate", 1.0) < cond.min_exon_fraction]


def _pair_phase(hit: list) -> tuple[str, str]:
    """One statement about the copies of a set of variants: only when every pair agrees (a three-variant set with mixed relations is "unknown")."""
    rels = [(phase_relation(a, b)) for i, a in enumerate(hit) for b in hit[i + 1:]]
    kinds = {r for r, _ in rels}
    if len(kinds) != 1 or kinds == {"unknown"}:
        return "unknown", "none"
    return rels[0]


def evaluate_rules(cond: Condition, rows: list, sex: str | None) -> list:
    """Genotype readings that hold for this person's carried variants, in the order the registry lists them (most specific first).

    A rule's `requires` are ALL satisfied by carried rows; none of its `excludes` may be (an exclusion with a `count` applies from that many variants; one
    of the form {"rule_fires": id} applies when that other rule fires). Two heterozygous requirements on different variants of one gene describe compound
    heterozygosity, and phase is unknown from a single callset: the rule text says so.
    """
    s = str(sex or "").strip().lower()
    out = []
    for rule in cond.genotype_rules:
        if rule.get("sex") and s != rule["sex"]:
            continue
        hit, used = [], []
        for req in rule.get("requires", []):
            m = _enough(req, rows, sex, used)
            if m is None:
                hit = None
                break
            hit.extend(m)
            used.extend(m)
        if not hit:
            continue
        if any(_count_matching(x, rows, sex) >= int(x.get("count", 1)) for x in rule.get("excludes", []) if "rule_fires" not in x):
            continue                                                            # an exclusion with a `count` applies only from that many distinct variants
        finding = {"id": rule["id"], "title": rule["title"], "state": rule.get("state", ""), "text": rule["text"],
                   "headline": rule.get("headline", ""), "counts_as_detected": bool(rule.get("counts_as_detected")),
                   "claims": list(rule.get("claims", [])), "pmids": list(rule.get("pmids", [])), "_excludes": rule.get("excludes", []),
                   "variants": [{"pos": r["pos"], "ref": r["ref"], "alt": r["alt"], "hgvs_c": r["hgvs_c"], "zygosity": r["zygosity_class"]}
                                for r in hit]}
        if any(q.get("phase_aware") for q in rule.get("requires", [])) and len(hit) >= 2:
            rel, basis = _pair_phase(hit)
            finding["phase"] = {"relation": rel, "basis": basis}
            if rel == "trans" and rule.get("headline_phased"):
                # both copies are shown to carry a variant: the reading says so instead of "may lie on different copies"
                finding.update(headline=rule["headline_phased"], text=rule.get("text_phased") or rule["text"], state=rule.get("state_phased") or finding["state"])
        out.append(finding)
    fired = {f["id"] for f in out}
    out = [f for f in out if not any(x.get("rule_fires") in fired for x in f["_excludes"])]
    for f in out:
        f.pop("_excludes")
    return out


# ── the whole screen ───────────────────────────────────────────────────────────────────────────────────────────────────
def _status(cond: Condition, per_gene: dict, rules: list, sex: str | None = None) -> tuple[str, str, str, str]:
    """(status, headline, why-not-assessed, state-of-the-headline). A matched genotype rule can supply the headline's words."""
    genes = [per_gene[g] for g in cond.genes]
    n_path = sum(g["n_pathogenic"] for g in genes)
    n_lim = sum(g["n_plp_limited_review"] + g["n_conflicting_includes_plp"] for g in genes)
    rule = next((r for r in rules if r["counts_as_detected"] and r["headline"]), None)
    if rule:
        return "genotype_detected", rule["headline"], "", rule["state"]
    quiet = [r for r in rules if not r["counts_as_detected"]]
    if n_path and quiet and n_path <= sum(len(r["variants"]) for r in quiet):
        # every pathogenic variant is accounted for by a reading that the registry does not treat as a finding (one copy of a recessive condition's variant, a
        # compound genotype of low risk): not an alarm
        r0 = quiet[0]
        if r0["state"] in ("carrier", "none"):
            return "carrier_detected", r0["headline"] or f"One copy of a {cond.short} variant was found (carrier state); see the genotype reading below.", "", "carrier"
        return "reading_only", r0["headline"] or f"A {cond.short} genotype reading applies; see below.", "", r0["state"]
    if n_path and cond.rules_only:
        if not rules and str(sex or "").strip().lower() not in ("male", "female") and any(r.get("sex") for r in cond.genotype_rules):
            # the readings of this condition differ for males and females and none could be chosen: say what is missing instead of calling the variant unread
            return ("limited_review", "A pathogenic or likely pathogenic variant was found in these genes, but this condition is read differently for males and "
                    "females and the sex of this file could not be determined, so no reading is given; see the table.", "", "")
        return ("limited_review", f"A pathogenic or likely pathogenic variant was found in these genes, but it is not one this screen reads as {cond.short}; "
                "see the table.", "", "")
    if n_path:
        if cond.kind == "susceptibility":
            return ("genotype_detected", f"A {cond.short} variant was detected (ClinVar review of {PATHOGENIC_MIN_STARS} stars or more).", "", "risk")
        word = "variant" if n_path == 1 else "variants"
        return ("pathogenic_detected",
                f"{n_path} pathogenic or likely pathogenic {cond.short} {word} detected (ClinVar review of "
                f"{PATHOGENIC_MIN_STARS} stars or more).", "", "affected")
    if n_lim:
        word = "variant carries" if n_lim == 1 else "variants carry"
        return ("limited_review",
                f"No {cond.short} variant meeting the {PATHOGENIC_MIN_STARS}-star pathogenic criterion was detected, but {n_lim} {word} a "
                f"pathogenic or likely pathogenic ClinVar classification with weaker review or conflicting submitters. See the table.", "", "")
    if not all(g["coverage"]["read"] for g in genes):
        unread = [g["gene"] for g in genes if not g["coverage"]["read"]]
        nl = [g for g in genes if g["coverage"].get("not_lifted")]
        if nl:
            return ("not_assessed", f"{cond.short} was not assessed.",
                    f"{', '.join(g['gene'] for g in nl)} could not be read on GRCh37: {nl[0]['coverage']['not_lifted']}. Nothing here says anything about "
                    f"{'that gene' if len(nl) == 1 else 'those genes'}.", "")
        return ("not_assessed", f"{cond.short} was not assessed.",
                f"The file holds no records in {', '.join(unread)} and no declared callable region or reference block covers it, so the "
                "absence of a variant there cannot be read as the absence of a finding.", "")
    if cond.min_exon_fraction is not None:
        # A file that shows reference blocks or a callable-region mask is evidence about where it did NOT look: too little of the coding exons
        # at adequate depth means a variant there could have been missed, so the clean sentence is not printed. A variant-only file shows neither,
        # and keeps the original rule (a record in the gene means the caller ran there).
        thin = thin_coverage(cond, per_gene)
        if thin:
            share = "; ".join(f"{g['gene']} {g['coverage']['exon_fraction_adequate']:.0%}" for g in thin)
            # RC7 H-14: the covered part is read and said so, instead of a bare "not fully assessed"
            return ("not_assessed", f"No pathogenic {cond.short} variant was found in the part of the coding exons read at adequate depth ({share}); "
                    "the rest was not read, so this is a partial result, not a clean one."
                    + (" Small variants only: deletions and rearrangements were not assessed." if cond.deletions_not_assessed else ""),
                    f"Only part of the coding exons were covered at adequate depth in this file ({share}; at least {cond.min_exon_fraction:.0%} is needed "
                    "before a clean result is printed), so a variant in the uncovered part could have been missed.", "")
    if cond.deletions_not_assessed:
        # Deletions or rearrangements may cause this condition (a large share of its causal alleles, or a share nobody has measured) and a small-variant screen cannot
        # see them: never the clean sentence.
        return "small_variants_only", cond.headline_none, "", ""
    return "none_detected", cond.headline_none, "", ""


# ── RC7 D-A-206: one ClinVar release, and counts computed from it ─────────────────────────────────────────────────────────────────
_PLACEHOLDER = re.compile(r"\{(clinvar_release|n_plp:[A-Z0-9]+|plp_counts:[A-Z0-9,]+)\}")


def _release_of_table(meta: dict) -> str:
    """'Mon, 16 Nov 2026 22:23:38 GMT' (the weekly file's Last-Modified the table was distilled from) -> '2026-11-16'; '' if unreadable."""
    from email.utils import parsedate_to_datetime
    try:
        return parsedate_to_datetime(meta.get("source_last_modified") or "").date().isoformat()
    except (TypeError, ValueError, IndexError):
        return ""


def plp_counts(genes, table: dict | None, build: str = "grch38") -> dict:
    """Per gene, the ClinVar records classified pathogenic or likely pathogenic with at least PATHOGENIC_MIN_STARS review stars inside the
    gene's transcript span: from the screening table when one was loaded (the release the screen read), else from the gene's snapshot."""
    genes = list(dict.fromkeys(genes))
    if table is None:
        return {g: (sum(1 for r in snap.records() if r.stars >= PATHOGENIC_MIN_STARS and is_pathogenic_sig(r.significance))
                    if (snap := _snapshot(g, build)) else 0) for g in genes}
    spans = {g: (_norm_chrom(m.chrom), *m.span_g()) for g in genes if gene_lifted(g, build) for m in [_model(g, build)]}
    out = dict.fromkeys(genes, 0)
    for (chrom, pos, _r, _a), rec in table.items():
        if int(rec.get("stars") or 0) < PATHOGENIC_MIN_STARS or not is_pathogenic_sig(rec.get("sig", "")):
            continue
        for g, (c, lo, hi) in spans.items():
            if chrom == c and lo <= pos <= hi:
                out[g] += 1
    return out


def _count_list(genes: list, n: dict) -> str:
    """'BMPR2 has 83, TBX4 15, ..., and CAV1 and KDR none': the counted genes most first (ties in listed order), the genes with none last."""
    def _and(xs):
        return xs[0] if len(xs) == 1 else ", ".join(xs[:-1]) + " and " + xs[-1]
    have = sorted((g for g in genes if n.get(g)), key=lambda g: (-n[g], genes.index(g)))
    none = [g for g in genes if not n.get(g)]
    if not have:
        return f"{_and(none)} have none"
    head = f"{have[0]} has {n[have[0]]}" + "".join(f", {g} {n[g]}" for g in have[1:])
    return head + (f", and {_and(none)} none" if none else "")


def resolve_text(text: str, release: str, counts: dict) -> str:
    """Fill a registry sentence's {clinvar_release}, {n_plp:GENE} and {plp_counts:G1,G2,...} from the release the screen read."""
    def sub(m):
        k = m.group(1)
        if k == "clinvar_release":
            return release or "release date not recorded"
        kind, _, arg = k.partition(":")
        return str(counts.get(arg, 0)) if kind == "n_plp" else _count_list(arg.split(","), counts)
    return _PLACEHOLDER.sub(sub, text)


def _placeholder_genes(texts) -> list:
    return [g for t in texts for m in _PLACEHOLDER.finditer(t or "") if ":" in m.group(1) for g in m.group(1).split(":", 1)[1].split(",")]


def analyze_gene_detection(vcf_path: str, build: str, *, conditions: tuple | list | None = None, inferred_sex: str | None = None,
                           assay_scope: str = "UNKNOWN", clinvar_table: dict | None | str = "load", mask=None, log=None,
                           today: datetime.date | None = None, registry: dict | None = None, section: str = DEFAULT_SECTION, sv_files: list | None = None, gene_depth: dict | None = None) -> dict:
    """Run the gene-detection screen on a VCF. See the module docstring for what a result does and does not say.

    `conditions` names conditions explicitly. Otherwise `section` picks the registry's conditions of one report section (the original
    "condition-detection" by default, so existing callers are unchanged), or every section with section="all" (one pass over the file)."""
    _log = log or (lambda *a, **k: None)
    scope = assay_scope if assay_scope in SCOPE_NOTES else "UNKNOWN"
    base = {"assay_scope": scope, "assay_scope_note": SCOPE_NOTES[scope], "negative_note": NEGATIVE_NOTE}
    if build not in ("grch38", "grch37"):
        return {"available": False, "build": build, **base,
                "reason": ("This section needs GRCh37 or GRCh38 coordinates and the file's build was read as "
                           f"'{build}'. It was not run, so nothing here says anything about these genes.")}
    reg = registry or load_registry()
    wanted = (list(conditions) if conditions else
              [cid for cid, c in reg["conditions"].items() if section == ALL_SECTIONS or c.section == section])
    unknown = [c for c in wanted if c not in reg["conditions"]]
    if unknown:
        raise KeyError(f"unknown condition(s): {unknown}")
    conds = [reg["conditions"][c] for c in wanted]
    named_genes = set()
    for c in conds:
        for r in c.genotype_rules:
            for q in list(r.get("requires", [])) + list(r.get("excludes", [])):
                g = q.get("gene")
                named_genes |= set([g] if isinstance(g, str) else (g or []))
    genes = sorted({g for c in conds for g in c.genes} | named_genes)
    not_lifted = {g: (load_lift().get("unlifted") or {}).get(g, "this gene has no GRCh37 lift") for g in genes if not gene_lifted(g, build)}
    models = {g: _model(g, build) for g in genes if g not in not_lifted}
    table = load_clinvar_table(build) if clinvar_table == "load" else clinvar_table

    if mask is None:
        try:
            from core.callable_regions import active_mask
            mask = active_mask()
        except ImportError:                                 # pragma: no cover
            mask = None
    recs, blocks = read_gene_records(vcf_path, models)
    named = tuple(n for c in conds for n in c.named_variants)
    per_gene = {g: analyze_gene(g, recs[g], blocks[g], clinvar_table=table, mask=mask, sex=inferred_sex, named=named, build=build) for g in genes if g not in not_lifted}
    for g, why in not_lifted.items():                                  # a gene with no GRCh37 position is not read: a stub that says so, never a clean result
        t = load_registry()["transcripts"][g]
        per_gene[g] = {"gene": g, "transcript": t.get("refseq_transcript", ""), "ensembl_transcript": t.get("ensembl_transcript", ""), "strand": int(t.get("strand", 1)), "span": {},
                       "attention": [], "other": [], "n_variants": 0, "n_pathogenic": 0, "n_plp_limited_review": 0, "n_conflicting_includes_plp": 0,
                       "n_reference_mismatch": 0, "n_reference_checked": 0, "skipped": {"symbolic": 0, "not_carried": 0}, "snapshot": {"release": "", "records": 0},
                       "coverage": {"records_in_gene": 0, "records_overlapping_exons": 0, "exon_bases": 0, "bases_vouched_by_records_or_blocks": 0, "bases_vouched_by_callable_regions": 0,
                                    "read": False, "exon_bases_all": 0, "exon_fraction_vouched": 0.0, "exon_fraction_adequate": 0.0, "block_evidence": False, "not_lifted": why}}

    label = "GRCh37" if build == "grch37" else "GRCh38"
    bad = [g for g, r in per_gene.items() if r["n_reference_checked"] >= 5 and r["n_reference_mismatch"] / r["n_reference_checked"] > 0.2]
    if bad:
        return {"available": False, "build": build, **base,
                "reason": ("More than a fifth of the variants read in " + ", ".join(bad) + " have a reference base that differs from "
                           f"{label}, so the file's coordinates are not {label} or its alleles are swapped. The section was not run.")}

    per_gene_sv: dict = {}
    if sv_files:
        from risk.gene_detection import sv as _sv
        combined = _sv.combine(list(sv_files))
        per_gene_sv = {g: _sv.gene_events(g, models[g].chrom, [(lo, hi) for lo, hi in models[g].exons_g], combined) for g in genes if g in models}
    table_meta = {}
    try:
        table_meta = json.loads((CLINVAR_DIR / f"clinvar_plp_{build}.meta.json").read_text())
    except (OSError, ValueError):
        pass
    snap_releases = sorted({per_gene[g]["snapshot"]["release"] for g in genes if per_gene[g]["snapshot"]["release"]})
    # the committed two-row sample (no table installed) has no release and would count "none" for every gene: the snapshots speak instead
    from risk import clinical_variants as _cv
    real_table = table if table is not None and not _cv.subset_in_use() else None
    release = _release_of_table(table_meta) if real_table is not None else ", ".join(snap_releases)
    counts = plp_counts(_placeholder_genes([b["text"] for c in conds for b in c.blind_spots] + [c.description for c in conds]), real_table, build)
    out_conds = {}
    for c in conds:
        grows = [per_gene[g] for g in c.genes]
        # a rule may name a gene of another condition (factor V Leiden with prothrombin): it is read against every gene the screen read
        rules = evaluate_rules(c, [r for g in per_gene.values() for r in g["attention"] + g["other"]], inferred_sex)
        status, headline, why, hstate = _status(c, per_gene, rules, inferred_sex)
        struct, struct_note = None, ""
        if per_gene_sv:
            struct = _sv.condition_structural(list(c.genes), per_gene_sv)
            status, headline, struct_note = _sv.structural_status(c.short, list(c.genes), status, headline, struct)
            if status in ("structural_call", "no_deletion_called"):
                hstate = ""
        if gene_depth and status in ("none_detected", "small_variants_only"):
            from risk.gene_detection import sv as _sv_depth
            _prev = status
            status, headline, _dn = _sv_depth.depth_status(c.short, list(c.genes), status, headline, gene_depth)
            struct_note = struct_note or _dn
            if status != _prev:
                hstate = ""
        thin = thin_coverage(c, per_gene)
        out_conds[c.id] = {
            **({"structural": struct, "structural_note": struct_note} if struct is not None else {}),
            **({"coverage_note": ("Only part of the coding exons were covered at adequate depth in this file ("
                                  + "; ".join(f"{g['gene']} {g['coverage']['exon_fraction_adequate']:.0%}" for g in thin)
                                  + f"; at least {c.min_exon_fraction:.0%} is needed to read a gene as fully covered), so another variant in the uncovered part, "
                                  "including one on the other copy of the gene, could have been missed.")}
               if thin and status not in ("none_detected", "small_variants_only", "not_assessed", "no_deletion_called") else {}),
            "id": c.id, "name": c.name, "short": c.short, "genes": list(c.genes), "inheritance": c.inheritance, "kind": c.kind,
            "section": c.section, "category": c.category, "validity": c.validity, "deletions_not_assessed": c.deletions_not_assessed,
            "clingen": clingen_for_condition(c.id, c.genes),
            "cost": condition_cost(c.id),                          # RC7 D-A-208: the labeled US cost the condition's text states, or None       # P1.5: ClinGen's gene-disease validity for each gene (risk/gene_detection/clingen_validity.py)
            "description": resolve_text(c.description, release, counts), "frequency": c.frequency,
            "blind_spots": [{**b, "text": resolve_text(b["text"], release, counts)} for b in c.blind_spots],
            "status": status, "headline": headline, "headline_state": hstate, "not_assessed_reason": why, "genotype_findings": rules,
            "transcripts": {g: per_gene[g]["transcript"] for g in c.genes}, "strands": {g: per_gene[g]["strand"] for g in c.genes},
            "attention": sorted((r for g in grows for r in g["attention"]), key=lambda r: (not r["pathogenic"], not r["plp_limited_review"],
                                                                                         r["gene"], r["pos"])),
            "other": [r for g in grows for r in g["other"]],
            "n_pathogenic": sum(g["n_pathogenic"] for g in grows), "n_variants": sum(g["n_variants"] for g in grows),
            "coverage": {g["gene"]: g["coverage"] for g in grows},
        }
    prov = load_provenance()
    snaps = {g: per_gene[g]["snapshot"] for g in genes}
    today = today or datetime.date.today()
    stale = False
    for sn in snaps.values():
        try:
            if (today - datetime.date.fromisoformat(sn["release"])).days > SNAPSHOT_STALE_DAYS:
                stale = True
        except ValueError:
            stale = True                                   # a snapshot with no readable date cannot be called fresh
    return {"available": True, "build": build, **base, "conditions": out_conds, "genes": per_gene, "snapshots": snaps,
            **({"sv_inputs": [{"file": f.path.rsplit("/", 1)[-1], "caller": f.caller, "records": f.n_records, "events": len(f.calls), "unreadable": f.n_unreadable}
                              for f in sv_files]} if sv_files else {}),
            **({"gene_depth": gene_depth} if gene_depth else {}),
            "screening_table": {"loaded": table is not None, "source_last_modified": table_meta.get("source_last_modified", "")},
            "pathogenic_min_stars": PATHOGENIC_MIN_STARS, "snapshot_stale": stale,
            # RC7 D-A-206: the one release every sentence of the section names (the screening table's when loaded), and the snapshots' own when they differ
            "clinvar_release": release, "snapshot_releases": snap_releases,
            "provenance_transcripts_sha256": prov.get("transcripts_sha256", "")}
