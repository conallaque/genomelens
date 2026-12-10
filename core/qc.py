# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Quality Control & Callability Report
------------------------------------

Reports file-level metrics and per-domain callability:

  * File source, build, total SNPs, no-call rate
  * Autosomal / X / Y / MT coverage
  * Per-key-variant coverage (APOE, MTHFR, BRCA tags, top CYPs, etc.)
  * PRS panel callability per disease
  * Inferred sex
  * Inferred ancestry (very rough — based on tag SNPs)

This is a critical part of professional-grade reporting because it tells
the user how much of the report's confidence depends on chip coverage.
"""

import hashlib
import logging
import os
import shutil
import tempfile
from pathlib import Path
from typing import TYPE_CHECKING

import pandas as pd

if TYPE_CHECKING:
    from core.contracts import QcResult

logger = logging.getLogger(__name__)

# Sentinel for "the input cannot support a sex call". Deliberately does not
# begin with "m" or "f": downstream readers normalize with startswith("m")
# / startswith("f") and anything else resolves to an explicit unknown.
SEX_NOT_DETERMINABLE = "unknown \u2014 no sex-chromosome data in this input"
#: Round 6: data exists but does not decide (too few calls, or conflicting);
#: consumers read any non-"m"/"f" start as unknown, and --sex may fill it.
SEX_INCONCLUSIVE = "unknown \u2014 sex-chromosome calls inconclusive"

# ─── Key variants we'd want any clinical-grade analysis to cover ──────────────
KEY_VARIANTS_BY_DOMAIN: dict[str, list[dict]] = {
    "APOE / Alzheimer's": [
        {"rsid": "rs429358", "gene": "APOE ε4"},
        {"rsid": "rs7412",   "gene": "APOE ε2"},
        {"rsid": "rs75932628", "gene": "TREM2 R47H"},
    ],
    "Hemochromatosis": [
        {"rsid": "rs1800562", "gene": "HFE C282Y"},
        {"rsid": "rs1799945", "gene": "HFE H63D"},
    ],
    "Thrombophilia": [
        {"rsid": "rs6025",    "gene": "Factor V Leiden"},
        {"rsid": "rs1799963", "gene": "Prothrombin G20210A"},
    ],
    "Methylation": [
        {"rsid": "rs1801133", "gene": "MTHFR C677T"},
        {"rsid": "rs1801131", "gene": "MTHFR A1298C"},
    ],
    "Pharmacogenomics (CYP2D6)": [
        {"rsid": "rs3892097",  "gene": "CYP2D6 *4"},
        {"rsid": "rs1065852",  "gene": "CYP2D6 *10"},
        {"rsid": "rs28371725", "gene": "CYP2D6 *41"},
        {"rsid": "rs16947",    "gene": "CYP2D6 *2"},
    ],
    "Pharmacogenomics (CYP2C9 / VKORC1 — warfarin)": [
        {"rsid": "rs1799853", "gene": "CYP2C9 *2"},
        {"rsid": "rs1057910", "gene": "CYP2C9 *3"},
        {"rsid": "rs9923231", "gene": "VKORC1 -1639"},
    ],
    "Pharmacogenomics (CYP2C19 — clopidogrel / PPI / SSRI)": [
        {"rsid": "rs4244285",  "gene": "CYP2C19 *2"},
        {"rsid": "rs12248560", "gene": "CYP2C19 *17"},
    ],
    "Pharmacogenomics (TPMT / NUDT15 — thiopurines)": [
        {"rsid": "rs1142345",    "gene": "TPMT *3C"},
        {"rsid": "rs1800460",    "gene": "TPMT *3A"},
        {"rsid": "rs116855232",  "gene": "NUDT15 *3"},
    ],
    "Pharmacogenomics (SLCO1B1 — statins)": [
        {"rsid": "rs4149056", "gene": "SLCO1B1 *5"},
    ],
    "Coronary / Lp(a)": [
        {"rsid": "rs10455872", "gene": "LPA"},
        {"rsid": "rs3798220",  "gene": "LPA"},
        {"rsid": "rs10757278", "gene": "9p21"},
        {"rsid": "rs1333049",  "gene": "9p21"},
    ],
    "Diabetes": [
        {"rsid": "rs7903146",  "gene": "TCF7L2"},
        {"rsid": "rs10830963", "gene": "MTNR1B"},
    ],
    "Cancer Breast / Prostate": [
        {"rsid": "rs2981582",   "gene": "FGFR2"},
        {"rsid": "rs17879961",  "gene": "CHEK2 I157T"},
        {"rsid": "rs1447295",   "gene": "8q24"},
        {"rsid": "rs10993994",  "gene": "MSMB"},
    ],
}


def _is_call(g: str) -> bool:
    g = str(g).strip()
    return bool(g) and g.lower() not in ("nan", "--", "00", "./.", ".|.", ".", "none")


def _is_het(g: str) -> bool:
    alleles = [a for a in str(g).replace("|", "/").replace("/", " ").split()]
    if len(alleles) == 1 and len(alleles[0]) == 2:     # array style "AG"
        alleles = list(alleles[0])
    alleles = [a for a in alleles if a not in (".", "-")]
    return len(alleles) >= 2 and len(set(alleles)) > 1


#: Pseudoautosomal regions, per chromosome, GRCh37 and GRCh38 ranges
#: unioned (the build is not known here): men are diploid there, so a
#: heterozygous X call in a PAR is no evidence of female, and a chrY call in
#: a PAR is an X-shared call, no evidence of male. Bounds from
#: core.locus_resolution._PAR (NCBI GRC tables). Round 7 (S1): the Y PARs
#: were not excluded, and the X union spanned the GRCh38 non-PAR Xq28 gap
#: between 155,260,560 and 155,701,383.
_PAR = {
    "X": ((10_001, 2_781_479), (154_931_044, 155_260_560),
          (155_701_383, 156_030_895)),
    "Y": ((10_001, 2_781_479), (56_887_903, 57_217_415),
          (59_034_050, 59_363_566)),
}


def _in_par(pos, chrom: str = "X") -> bool:
    try:
        p = int(pos)
    except (TypeError, ValueError):
        return False
    return any(lo <= p <= hi for lo, hi in _PAR.get(chrom, ()))


def _sex_chrom_calls(snps_df) -> tuple[int, int, int, int]:
    """(homozygous/hemizygous called non-PAR chrY, CALLED non-PAR chrY,
    called non-PAR chrX, heterozygous non-PAR chrX).

    Round 7 (S2): the second figure counted chrY ROWS, and a gVCF stores
    reference blocks as rows with no genotype, so a man's 45 derived calls
    sat among hundreds of empty rows and the 90% arm could never fire.
    """
    if not {"chrom", "genotype"} <= set(getattr(snps_df, "columns", ())):
        return 0, 0, 0, 0
    chrom = snps_df["chrom"].astype(str)
    geno = snps_df["genotype"].astype(str)
    pos_col = next((c for c in ("pos", "position") if c in snps_df.columns), None)
    ymask, xmask = chrom == "Y", chrom == "X"
    if pos_col is not None:
        ymask = ymask & ~snps_df[pos_col].map(lambda p: _in_par(p, "Y"))
        xmask = xmask & ~snps_df[pos_col].map(lambda p: _in_par(p, "X"))
    y_calls = [g for g in geno[ymask] if _is_call(g)]
    x_calls = [g for g in geno[xmask] if _is_call(g)]
    y_hom = int(sum(not _is_het(g) for g in y_calls))
    return y_hom, len(y_calls), len(x_calls), int(sum(_is_het(g) for g in x_calls))


def sex_from_calls(snps_df) -> str:
    """"male", "female", SEX_INCONCLUSIVE or SEX_NOT_DETERMINABLE.

    One rule for QC and the polygenic panels. Male needs homozygous chrY
    calls (>100, or >=20 making up >=90% of called chrY); female needs
    heterozygous non-PAR X at >=5% of >=10 called X. THE TWO MUST AGREE
    (round 7, S1): male was decided before X was consulted, so a woman with
    150 mis-mapped homozygous chrY calls and 55% heterozygous X read male and
    a stated --sex female was overruled. Both signals present, or neither,
    is inconclusive, which --sex may fill.
    """
    y_hom, y_called, x_called, x_het = _sex_chrom_calls(snps_df)
    y_male = y_hom > 100 or (y_hom >= 20 and y_hom / max(y_called, 1) >= 0.9)
    x_frac = x_het / x_called if x_called else 0.0
    x_female = x_called >= 10 and x_frac >= 0.05
    # WHAT CONTRADICTS A Y SIGNAL (audit round 8, S). In a variant-only VCF
    # hom-ref X sites are absent from the denominator, so a man's stray
    # heterozygous calls can pass 5% of called X; that alone made men
    # INCONCLUSIVE. Against Y evidence, X must look diploid -- >=20%
    # heterozygous, well inside the female range (the woman in the round-7
    # repro was 55%) and a loose version of PLINK's male F > 0.8 band.
    x_contradicts_y = x_called >= 10 and x_frac >= 0.20
    if y_male and not x_contradicts_y:
        return "male"
    if x_female and not y_male:
        return "female"
    if not y_male and not x_female and x_called == 0 and y_called == 0 \
            and not _has_sex_rows(snps_df):
        return SEX_NOT_DETERMINABLE
    return SEX_INCONCLUSIVE


#: VCF-NATIVE SEX (2026-09-26). A whole-genome VCF without rsIDs parses to an
#: EMPTY frame at QC time (registry positions are back-filled later, by
#: coordinate), so `sex_from_calls` saw no X or Y and every such genome read
#: "not determinable" -- which sent each sex-dependent value (a BRCA2
#: carrier's, for one) to the conditional ledger. The reading below counts the
#: VCF's own non-PAR chrX calls. Measured on 19 public genomes of stated sex:
#: PASS non-PAR X heterozygous fraction 0.000-0.166 in 14 men (13 PGP-HMS +
#: Platinum NA12877) and 0.590-0.658 in 5 women (4 PGP-HMS + NA12878). chrY is
#: NOT used here: the women's PGP callsets carry ~28,000 chrY alt calls from
#: X-transposed and mis-mapped reads, more homozygous than the men's.
VCF_X_MALE_MAX = 0.30
VCF_X_FEMALE_MIN = 0.45
VCF_X_MIN_CALLS = 1000


def sex_from_vcf(path: str) -> tuple[str, dict]:
    """(sex, evidence) from non-PAR chrX calls carrying an ALT allele.

    PASS-filtered calls are used when there are at least VCF_X_MIN_CALLS of
    them, else all calls. Male at a heterozygous fraction <= VCF_X_MALE_MAX,
    female at >= VCF_X_FEMALE_MIN, inconclusive between; fewer calls than the
    minimum is not determinable."""
    import gzip as _gz
    opener = _gz.open if str(path).lower().endswith((".gz", ".bgz")) else open
    n = het = n_pass = het_pass = 0
    try:
        with opener(path, "rt", errors="ignore") as f:
            for line in f:
                if not (line.startswith("chrX\t") or line.startswith("X\t")):
                    continue
                c = line.rstrip("\r\n").split("\t", 10)
                if len(c) < 10 or _in_par(c[1], "X"):
                    continue
                al = c[9].split(":", 1)[0].replace("|", "/").split("/")
                if any(a in (".", "") for a in al) or all(a == "0" for a in al):
                    continue
                h = len(al) == 2 and al[0] != al[1]
                n += 1
                het += h
                if c[6] == "PASS":
                    n_pass += 1
                    het_pass += h
    except (OSError, EOFError, ValueError):
        return SEX_NOT_DETERMINABLE, {"source": "vcf_chrX", "error": "unreadable"}
    use_pass = n_pass >= VCF_X_MIN_CALLS
    calls, hets = (n_pass, het_pass) if use_pass else (n, het)
    frac = hets / calls if calls else 0.0
    ev = {"source": "vcf_chrX_heterozygosity", "calls": calls, "heterozygous": hets,
          "fraction": round(frac, 4), "pass_filtered": use_pass,
          "male_max": VCF_X_MALE_MAX, "female_min": VCF_X_FEMALE_MIN}
    if calls < VCF_X_MIN_CALLS:
        return SEX_NOT_DETERMINABLE, ev
    if frac <= VCF_X_MALE_MAX:
        return "male", ev
    if frac >= VCF_X_FEMALE_MIN:
        return "female", ev
    return SEX_INCONCLUSIVE, ev


def _has_sex_rows(snps_df) -> bool:
    if "chrom" not in getattr(snps_df, "columns", ()):
        return False
    return bool(snps_df["chrom"].astype(str).isin(("X", "Y")).any())


def _file_sha256(filepath: str) -> str:
    """The full SHA-256 of the input file, or 'unavailable'."""
    try:
        h = hashlib.sha256()
        with open(filepath, "rb") as f:
            for chunk in iter(lambda: f.read(1 << 20), b""):
                h.update(chunk)
        return h.hexdigest()
    except OSError:
        return "unavailable"


def _file_hash(filepath: str) -> str:
    """The first 16 hex characters of the file's SHA-256 (a short identifier;
    `file_sha256` carries the full digest)."""
    full = _file_sha256(filepath)
    return full[:16] if full != "unavailable" else full


# ── domain callability on a whole-genome callset ─────────────────────────────
# "Was this variant called?" is answered differently by an array and a genome.
# On an array the rsID either was on the chip or was not, so rsID presence is
# the right test. On a gVCF it is the wrong one: annotators attach rsIDs only
# to non-reference sites, so a key variant the sequencer called as homozygous
# reference carries no rsID and scores as UNCALLED. That is what produced
# "avg domain coverage 44.4%" on a 30x genome with 100% callability, and the
# 44.4% is what dragged a clinical-grade genome down to a "Fair" letter grade
# on page one of the report.
#
# The right question for a genome is whether the POSITION was sequenced.
# Positions come from data/key_variant_positions.tsv, assembled from this
# repository's own SNP registry, the PGS Catalog GRCh38 scoring files, and
# Ensembl - each row records which. None is written from memory.
_KEY_POS_FILE = Path(__file__).resolve().parent.parent / "data" / "key_variant_positions.tsv"
_key_pos_cache: dict | None = None


def key_variant_positions() -> dict:
    """rsID -> (chrom, pos) on GRCh38. Empty if the file is absent."""
    global _key_pos_cache
    if _key_pos_cache is not None:
        return _key_pos_cache
    out: dict = {}
    try:
        for line in _KEY_POS_FILE.read_text().splitlines():
            f = line.split("\t")
            if len(f) >= 3:
                out[f[0]] = (f[1], int(f[2]))
    except (OSError, ValueError):
        out = {}
    _key_pos_cache = out
    return out


def positions_covered(vcf_path, wanted: dict) -> set:
    """Which of `wanted` rsIDs sit at a position this callset actually covers.

    Uses the tabix index when the file is bgzipped so this costs a handful of
    region queries rather than another pass over 19 million records. A record
    carrying END= is a reference block: every position it spans was sequenced
    and called homozygous reference, which is a result, not a gap.
    """
    covered: set = set()
    if not vcf_path or not wanted:
        return covered
    try:
        import pysam
    except ImportError:
        return covered
    tmp_dir = None
    try:
        tb = pysam.TabixFile(str(vcf_path))
    except (OSError, ValueError):
        tb, tmp_dir = _open_with_temporary_index(pysam, vcf_path)
        if tb is None:
            return covered
    try:
        return _covered_positions(tb, wanted, covered)
    finally:
        tb.close()
        if tmp_dir is not None:
            shutil.rmtree(tmp_dir, ignore_errors=True)


def _open_with_temporary_index(pysam, vcf_path):
    """Open a bgzipped VCF that has no index, building the index in a temporary folder: `(TabixFile, folder)`.

    NEVER WRITES BESIDE THE INPUT. The input may sit in the user's own genome folder, and this used to call
    `tabix_index(..., keep_original=True)` on the input path, which wrote an index there and, for a plain-text VCF,
    a whole bgzipped copy of the genome. A plain-text VCF cannot be indexed without such a copy, so it is not indexed
    at all and `(None, None)` comes back: the same answer as before, when the copy was written and then not used.
    """
    try:
        with open(vcf_path, "rb") as fh:
            if fh.read(2) != b"\x1f\x8b":        # not gzip-compressed: plain text
                return None, None
    except OSError:
        return None, None
    tmp_dir = tempfile.mkdtemp(prefix="genomelens-qc-index-")
    index = os.path.join(tmp_dir, "input.tbi")
    try:
        pysam.tabix_index(str(vcf_path), preset="vcf", index=index, force=True)
        return pysam.TabixFile(str(vcf_path), index=index), tmp_dir
    except (OSError, ValueError):              # gzip but not BGZF, or unsortable: no index, no positions
        shutil.rmtree(tmp_dir, ignore_errors=True)
        return None, None


def _covered_positions(tb, wanted: dict, covered: set) -> set:
    """The rsIDs in `wanted` whose position the indexed callset `tb` covers (a record, or a reference block's span)."""
    names = set(tb.contigs)
    for rs, (chrom, pos) in wanted.items():
        c = chrom if chrom in names else (f"chr{chrom}" if f"chr{chrom}" in names
                                          else None)
        if c is None:
            continue
        try:
            for row in tb.fetch(c, max(pos - 1, 0), pos):
                f = row.split("\t")
                if len(f) < 8:
                    continue
                start = int(f[1])
                end = start
                if "END=" in f[7]:
                    try:
                        end = int(f[7].split("END=", 1)[1].split(";", 1)[0])
                    except (ValueError, IndexError):
                        end = start
                if start <= pos <= end:
                    covered.add(rs)
                    break
        except (ValueError, OSError):
            continue
    return covered


#: GRCh38's ungapped (non-N) length per primary chromosome, counted 2026-12-02 from reference/genome/GRCh38.fa (the same assembly
#: every GRCh38 run reads); 2,937,639,113 bases in all, GRCh38's published ungapped size. The denominator of the callable-genome share.
_GRCH38_UNGAPPED = {"1": 230481012, "2": 240548228, "3": 198100135, "4": 189752667, "5": 181265378, "6": 170078522,
                    "7": 158970131, "8": 144768136, "9": 121790550, "10": 133262962, "11": 134533742, "12": 133137816,
                    "13": 97983125, "14": 90568149, "15": 84641325, "16": 81805943, "17": 82920204, "18": 80089605,
                    "19": 58440758, "20": 63944257, "21": 40088619, "22": 39159777, "X": 154893029, "Y": 26415043}

#: GRCh37's ungapped (non-N) length per primary chromosome, as NCBI publishes it for GRCh37.p13 (the "ungapped-length" of each assembled molecule in
#: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.25_GRCh37.p13/GCF_000001405.25_GRCh37.p13_assembly_stats.txt; RefSeq assembly
#: GCF_000001405.25, GenBank GCA_000001405.14, dated 2013-06-28); 2,861,327,195 bases for 1-22, X and Y. Checked 2026-12-05 against a count of the pinned
#: hs37d5.fa that `setup.py --genome37` installs: every chromosome has the same total length, 1-22 and X differ by 21 bases at most (61 in all; hs37d5 turns a few
#: IUPAC codes into N) and Y by 2,669,037 (hs37d5 masks Y's pseudoautosomal regions), 0.09 percent of a male's denominator. The denominator of the callable-genome
#: share on a GRCh37 callset (ledger E-869).
_GRCH37_UNGAPPED = {"1": 225280621, "2": 238204522, "3": 194797140, "4": 187661676, "5": 177695260, "6": 167395067,
                    "7": 155353663, "8": 142888922, "9": 120143431, "10": 131314747, "11": 131129516, "12": 130481395,
                    "13": 95589878, "14": 88289540, "15": 81694769, "16": 78884753, "17": 77795210, "18": 74657248,
                    "19": 55808983, "20": 59505520, "21": 35106642, "22": 34894566, "X": 151100560, "Y": 25653566}
_UNGAPPED_BY_BUILD = {"grch38": _GRCH38_UNGAPPED, "grch37": _GRCH37_UNGAPPED}


def _mask_bases(mask) -> int:
    """Bases inside a callable-region mask, overlapping intervals merged."""
    total = 0
    for c, starts in getattr(mask, "_starts", {}).items():
        ends = mask._ends[c]
        cur_s = cur_e = None
        for s_, e_ in sorted(zip(starts, ends, strict=True)):
            if cur_e is None or s_ > cur_e:
                if cur_e is not None:
                    total += cur_e - cur_s
                cur_s, cur_e = s_, e_
            else:
                cur_e = max(cur_e, e_)
        if cur_e is not None:
            total += cur_e - cur_s
    return total


def callable_genome(vcf_profile: dict | None, build: str, inferred_sex: str | None, mask=None) -> dict:
    """How much of the genome this sequence callset READ, from its own evidence (RC7 Q-03, 2026-12-02).

    The QC card printed "Callability 100.0%": the share of the file's RECORDS that carry a genotype, which is 100% for any VCF,
    beside large stretches the file never read. A gVCF says where it read: its reference blocks at the depth floor every block
    reader uses (DEFAULT_MIN_BLOCK_DEPTH), plus its called records. A callable-regions BED says the same for a variants-only file.
    A variants-only file with neither records only where the person differs, so how much it read is not measurable, and the card
    says so instead of printing a number. The denominator is the ungapped length of chromosomes 1-22 and X, and Y for a male."""
    from core.locus_resolution import DEFAULT_MIN_BLOCK_DEPTH
    p = vcf_profile or {}
    chroms = [str(i) for i in range(1, 23)] + ["X"] + (["Y"] if inferred_sex == "male" else [])
    table = _UNGAPPED_BY_BUILD.get(str(build).lower())          # GRCh38 and GRCh37; any other build gets no share, only the Gb read
    denom = sum(table[c] for c in chroms) if table else None
    where = "chromosomes 1-22 and X" + (" and Y" if "Y" in chroms else "")
    if int(p.get("reference_blocks") or 0) > 0:
        read = int(p.get("block_bases_read") or 0) + int(p.get("called_record_bases") or 0)
        thin = int(p.get("block_bases_thin") or 0)
        return {"basis": "reference_blocks", "bases_read": read, "bases_thin": thin, "denominator": denom,
                "pct": (round(100.0 * min(read, denom) / denom, 1) if denom else None),
                "text": (f"{read / 1e9:.2f} Gb read: reference blocks at {DEFAULT_MIN_BLOCK_DEPTH}x or more and called records"
                         + (f", {100.0 * min(read, denom) / denom:.1f}% of the {denom / 1e9:.2f} Gb ungapped {where}" if denom else "")
                         + (f"; {thin / 1e6:,.1f} Mb more in blocks below {DEFAULT_MIN_BLOCK_DEPTH}x" if thin else ""))}
    if mask is not None:
        read = _mask_bases(mask)
        return {"basis": "callable_mask", "bases_read": read, "denominator": denom,
                "pct": (round(100.0 * min(read, denom) / denom, 1) if denom else None),
                "text": (f"{read / 1e9:.2f} Gb inside the callable-regions file ({mask.name})"
                         + (f", {100.0 * min(read, denom) / denom:.1f}% of the {denom / 1e9:.2f} Gb ungapped {where}" if denom else ""))}
    return {"basis": None, "pct": None,
            "reason": ("a variants-only file records only where the person differs from the reference, so it does not say how much "
                       "it read; its gVCF or a callable-regions BED would")}


def _likely_reference(snps_df, vcf_path: str) -> bool:
    """Whether a locus with no record may be read as most likely reference: a variants-only whole-genome VCF that shows genome-wide calling (`core/variants_only.py`). Never raises."""
    if not vcf_path:
        return False
    try:
        from core import variants_only
        from core.evidence import EvidenceReader
        reader = EvidenceReader(str(vcf_path))
        try:
            return variants_only.blocker(reader, snps_df) is None
        finally:
            reader.close()
    except Exception as exc:     # documented: an addition to the QC card; its failure leaves the loci as "not covered"
        logger.warning("the variants-only check was not made (%s: %s)", type(exc).__name__, exc)
        return False


def _panel_callability(snps_df, likely_reference: bool = False) -> dict | None:
    """Per-panel requested-versus-answered accounting, or None if unavailable.

    Never allowed to take the QC card down with it: a panel module that fails
    to import should cost its own row, not the report's quality section.
    """
    try:
        from core.panel_callability import summarize
        return summarize(snps_df, likely_reference=likely_reference)
    except Exception as exc:     # documented: never takes the QC card down, so it catches anything and says so
        logger.warning("summarizing panel callability failed (%s: %s); the QC card has no per-panel table",
                       type(exc).__name__, exc)
        return None


def run_qc(snps_df: pd.DataFrame, filepath: str = "",
           tier1_match_count: int = 0,
           file_format: str = "unknown",
           db_size: int = 0,
           vcf_path: str = "",
           build: str = "",
           tier1_unplaced: list | None = None,
           vcf_profile: dict | None = None) -> "QcResult":
    """Compute quality / callability metrics.

    `vcf_path` turns domain callability into a question about positions rather
    than rsIDs, which is the only correct reading for a whole-genome callset.
    `tier1_unplaced` lists the curated rows such a callset could not be checked
    for (`core.tier1.curated_rows_without_position`).
    """
    total = len(snps_df)
    no_call = 0
    if "genotype" in snps_df.columns:
        no_call = int(snps_df["genotype"].astype(str).isin(["nan", "--", "", "00"]).sum())

    # Per-chromosome counts
    chrom_counts = {}
    if "chrom" in snps_df.columns:
        chrom_counts = snps_df["chrom"].value_counts().to_dict()
    autosomal = sum(v for k, v in chrom_counts.items() if str(k).isdigit())
    x_count = int(chrom_counts.get("X", 0))
    y_count = int(chrom_counts.get("Y", 0))
    mt_count = int(chrom_counts.get("MT", 0) + chrom_counts.get("M", 0))

    # Inferred sex (Y chromosome SNP count)
    #
    # ABSENCE OF Y IS ONLY EVIDENCE OF FEMALE IF THE SEX CHROMOSOMES WERE
    # ASSAYED AT ALL. An autosomal-only callset carries no X rows and no Y
    # rows, so a zero Y count is the assay saying nothing rather than the
    # genome saying female. The two-way branch that used to stand here
    # reported "female" for HG002 -- a male reference sample -- out of a
    # chr1-22 truth set that cannot speak to sex in either direction.
    #
    # The third state is not new machinery: carrier_clinical maps any value
    # that is not an explicit male/female reading to Sex.UNKNOWN, and family
    # planning already has a neutral mtDNA-transmission branch. Only this
    # line fabricated a value.
    # CALLS, NOT ROWS (audit round 5, 2026-09-26): a female array lists chrY
    # no-call rows, and a male callset may lack chrY; counting rows read the
    # first as male and the second as female. Male needs >100 CALLED chrY
    # genotypes; female needs positive evidence, heterozygous X calls (men are
    # hemizygous on X outside the PARs) at >= 5% of called X; anything else is
    # not determinable, which --sex may then fill.
    # Round 6: heterozygous chrY calls are mis-mapping, not maleness; an
    # rsID-less genome back-fills only ~50 chrY sites, so ">100" could never
    # read male there; and one PAR-free heterozygous X call out of a handful
    # is too little to read female.
    inferred_sex = sex_from_calls(snps_df)
    sex_evidence = {"source": "parsed_calls"}
    if inferred_sex not in ("male", "female") and vcf_path:
        _vs, _ev = sex_from_vcf(vcf_path)
        sex_evidence = _ev
        if _vs in ("male", "female"):
            inferred_sex = _vs

    # Domain callability
    # A key variant counts as called when its rsID is in the frame OR - on a
    # genome - when the callset covers its position. The second clause is what
    # rescues homozygous-reference calls, which are results the sequencer
    # produced and the rsID index cannot represent.
    covered: set = set()
    is_wgs = bool(vcf_path) and str(build or "").lower() in ("grch37", "grch38")
    if is_wgs:
        kp = key_variant_positions()
        wanted = {v["rsid"]: kp[v["rsid"]]
                  for vs in KEY_VARIANTS_BY_DOMAIN.values() for v in vs
                  if v["rsid"] in kp and v["rsid"] not in snps_df.index}
        from core.position_resolver import lift_pairs
        wanted = lift_pairs(wanted, build)          # E-861: the key-variant positions are GRCh38; a GRCh37 callset is asked at its own positions, and a variant with none is not counted as covered
        covered = positions_covered(vcf_path, wanted)
        # A VARIANT-ONLY CALLSET CARRIES NO REFERENCE BLOCKS, so the scan above
        # finds nothing for it and every homozygous-reference key variant read
        # as "absent". A producer-vouched callable-region mask is that
        # callset's evidence of coverage, and is consulted only on GRCh38,
        # where the key-variant positions are expressed.
        try:
            from core.callable_regions import active_mask
            _m = active_mask()
            if (_m is not None and str(build or "").lower() == "grch38"
                    and str(getattr(_m, "assembly", "")).lower().replace("-", "")
                    in ("grch38", "hg38")):
                covered |= {r for r, (c, p) in wanted.items()
                            if _m.covers(c, p)}
        except (ImportError, AttributeError):     # an installed mask object without `covers`
            pass

    likely_ref = is_wgs and _likely_reference(snps_df, vcf_path)

    def _called(rsid: str) -> bool:
        return rsid in snps_df.index or rsid in covered

    domain_coverage = {}
    for domain, vs in KEY_VARIANTS_BY_DOMAIN.items():
        called = sum(1 for v in vs if _called(v["rsid"]))
        domain_coverage[domain] = {
            "called": called,
            "total": len(vs),
            "pct": round(100.0 * called / len(vs), 1),
            "not_in_file": sum(1 for v in vs if likely_ref and not _called(v["rsid"])),
            "variants": [
                {"rsid": v["rsid"], "gene": v["gene"], "called": _called(v["rsid"]),
                 "basis": ("rsid" if v["rsid"] in snps_df.index
                           else "position" if v["rsid"] in covered else "not_in_file" if likely_ref else "absent")}
                for v in vs
            ],
        }

    # Overall QC grade
    callability_pct = 100.0 * (total - no_call) / max(total, 1)
    avg_domain = sum(d["pct"] for d in domain_coverage.values()) / max(len(domain_coverage), 1)

    # GRADED ON WHAT THE INPUT ACTUALLY IS. Every threshold below was written
    # for a genotyping array: variant COUNT stands in for density, because on a
    # chip more markers means better coverage. That reasoning does not transfer.
    # A 30x whole genome interrogates every position rather than a pre-selected
    # panel, and its "variant count" after rsID filtering is an artifact of how
    # many sites happen to be non-reference - a property of the person, not the
    # assay. Judged on the chip ladder, a clinical-grade genome came out
    # "Fair", the same grade a mid-range array gets, and said so on page one.
    if is_wgs and callability_pct > 99 and avg_domain > 90:
        grade = "Excellent"
        grade_class = "qc-grade-excellent"
        # COVERAGE IS NOT INTERPRETATION. "every position interrogated" and
        # "report findings are well-supported" conflate four different things:
        # what the sequencer covered, what the callset resolved, what an
        # analytical module actually consumed, and what was interpreted. The
        # APOE defect sat precisely in that gap -- rs7412 was sequenced,
        # covered by a reference block and correctly resolved, and the APOE
        # module still could not consume it, so the report said "not
        # determined" on a genome that determines E3/E4. A sequencing-quality
        # grade cannot vouch for downstream interpretation.
        grade_note = (
            "Whole-genome callset: sequencing coverage spans the genome "
            "rather than a pre-selected panel, and callable-region quality "
            "is high. This grades the INPUT only — it does not assert that "
            "every locus was resolved, that every analytical module consumed "
            "the loci it needed, or that every finding was interpreted. See "
            "the coverage ledger for what this run actually accounted for.")
    elif is_wgs and callability_pct > 95:
        grade = "Good"
        grade_class = "qc-grade-good"
        grade_note = (
            "Whole-genome callset with some key positions uncovered. This "
            "grades input quality only; per-locus resolution and "
            "interpretation coverage are reported separately.")
    elif total > 600000 and callability_pct > 99 and avg_domain > 75:
        grade = "Excellent"
        grade_class = "qc-grade-excellent"
        grade_note = ("High-density chip with comprehensive probe coverage. "
                      "This grades input quality only, not whether each "
                      "finding was resolved or interpreted.")
    elif total > 400000 and callability_pct > 98 and avg_domain > 60:
        grade = "Good"
        grade_class = "qc-grade-good"
        grade_note = "Adequate coverage for most analyses; some specialized PGx / PRS panels may be partial."
    elif total > 200000 and avg_domain > 40:
        grade = "Fair"
        grade_class = "qc-grade-fair"
        grade_note = "Moderate coverage. Some risk scores and PGx phenotypes will be incomplete."
    else:
        grade = "Limited"
        grade_class = "qc-grade-limited"
        grade_note = "Sparse coverage. Many variants unable to be called; interpret results with caution."

    _sha = _file_sha256(filepath) if filepath else "n/a"
    qc: QcResult = {
        "file_path": filepath,
        "file_hash": (_sha[:16] if _sha != "unavailable" else _sha),
        "file_sha256": _sha,
        "file_format": file_format,
        "total_snps": total,
        "no_call_count": no_call,
        "callability_pct": round(callability_pct, 2),
        "autosomal_count": autosomal,
        "x_count": x_count,
        "y_count": y_count,
        "mt_count": mt_count,
        "inferred_sex": inferred_sex,
        "sex_evidence": sex_evidence,
        "sex_calls_counts": dict(zip(("y_hom", "y_called", "x_called", "x_het"), _sex_chrom_calls(snps_df), strict=True)),
        "tier1_match_count": tier1_match_count,
        "db_size": db_size,
        "tier1_match_pct": round(100.0 * tier1_match_count / max(db_size, 1), 1),
        "tier1_unplaced": list(tier1_unplaced or []),
        "domain_coverage": domain_coverage,
        "grade": grade,
        "grade_class": grade_class,
        "grade_note": grade_note,
        "average_domain_callability": round(avg_domain, 1),
        # PANEL LOCUS CALLABILITY IS A DIFFERENT QUESTION AND STAYS SEPARATE.
        # Everything above grades the FILE. This grades how much of what
        # GenomeLens wanted to ask the file could answer. Collapsing the two
        # is how a run printed "QC: Excellent, callability 100%" on the same
        # page as "not tested on this chip".
        "panel_callability": _panel_callability(snps_df, likely_ref),
    }
    if vcf_path:
        try:
            from core.callable_regions import active_mask
            qc["callable_genome"] = callable_genome(vcf_profile, build, inferred_sex, mask=active_mask())
        except Exception as exc:                    # a figure that cannot be computed is stated, never invented
            logger.warning("the callable-genome share could not be computed (%s: %s)", type(exc).__name__, exc)
            qc["callable_genome"] = {"basis": None, "pct": None, "reason": f"it could not be computed ({type(exc).__name__})"}
    # A genotype of a registered site that the file wrote on the other strand was flipped to the plus strand when it was parsed
    # (`core/genotype_strand.py`, E-173): the Data quality card says which, and only when there was one, so a run with none is unchanged.
    flips = getattr(snps_df, "attrs", {}).get("genomelens_strand_flips")
    if flips:
        qc["strand_flips"] = list(flips)
    return qc
