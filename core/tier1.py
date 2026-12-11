# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Tier 1: the deterministic lookup of curated SNPs in a parsed genome (no model involved).

Layer: L0 foundation. Moved verbatim from `analyze.py` (restructure Phase 6).
"""
import csv
import json
import sys
from pathlib import Path
from typing import TYPE_CHECKING
from core.console import log
from core.provenance_labels import CALCULATED_FROM_PUBLISHED, ESTIMATED
from core.paths import SCRIPT_DIR

if TYPE_CHECKING:
    from core.apoe_state import APOEState
    from core.contracts import Tier1Row


DB_PATH = SCRIPT_DIR / "data/snp_database.json"

APOE_INFO = {
    "E2/E2": {
        "risk_label": "Reduced Risk",
        "color_class": "apoe-green",
        "description": (
            "APOE E2/E2 (~1% of people) is associated with significantly reduced Alzheimer's "
            "risk and generally lower LDL cholesterol. However, this genotype is linked to a "
            "rare condition called Type III hyperlipoproteinemia in some individuals, where "
            "triglycerides can be markedly elevated. Discuss cardiovascular lipid monitoring "
            "with your doctor."
        ),
    },
    "E2/E3": {
        "risk_label": "Below Average Risk",
        "color_class": "apoe-green",
        "description": (
            "APOE E2/E3 confers below-average Alzheimer's risk and is typically associated "
            "with favorable cholesterol profiles. This is a protective genotype for "
            "neurodegeneration compared to the most common E3/E3."
        ),
    },
    "E3/E3": {
        "risk_label": "Average Risk",
        "color_class": "apoe-blue",
        "description": (
            "APOE E3/E3 is the most common genotype (~60–65% of the population) and is "
            "associated with average lifetime risk for Alzheimer's disease and cardiovascular "
            "disease. Standard prevention measures apply — the lifestyle factors below are "
            "meaningful even at average genetic risk."
        ),
    },
    "E2/E4": {
        "risk_label": "Mixed (Near Average)",
        "color_class": "apoe-yellow",
        "description": (
            "APOE E2/E4 carries opposing influences: E2 is protective while E4 increases risk. "
            "The net effect on Alzheimer's risk is roughly average, though the E4 allele may "
            "modestly increase cardiovascular risk. A heart-healthy lifestyle is particularly "
            "important. This is a rare genotype (~1% of people)."
        ),
    },
    "E3/E4": {
        "risk_label": "Above Average Risk",
        "color_class": "apoe-orange",
        "description": (
            "APOE E3/E4 (carried by ~20–25% of people) increases Alzheimer's risk approximately "
            "3-fold compared to E3/E3. It is also associated with higher LDL cholesterol and "
            "increased cardiovascular risk. Proactive lifestyle measures have the strongest "
            "evidence for risk reduction: daily aerobic exercise, Mediterranean/MIND diet, "
            "quality sleep (7–9 hours), cognitive engagement, and blood pressure control."
        ),
    },
    "E4/E4": {
        "risk_label": "High Risk",
        "color_class": "apoe-red",
        "description": (
            "APOE E4/E4 (~2% of the population) is the highest-risk APOE genotype, increasing "
            "Alzheimer's risk approximately 8–12 fold and significantly elevating cardiovascular "
            "risk. This does NOT mean Alzheimer's is certain — many E4/E4 carriers never develop "
            "it. However, preventive action is especially important: daily aerobic exercise "
            "(proven to reduce amyloid burden), Mediterranean or MIND diet, quality sleep "
            "(sleep clears amyloid beta), stress management, avoiding head trauma, and "
            "controlling blood pressure and cholesterol. Consider discussing risk-reduction "
            "strategies with a neurologist. Clinical trials for prevention in high-risk "
            "individuals are ongoing."
        ),
    },
}


def load_snp_database() -> dict:
    if not DB_PATH.exists():
        log(f"ERROR: SNP database not found at {DB_PATH}")
        sys.exit(1)
    with open(DB_PATH) as f:
        return json.load(f)


def parse_dna_file(filepath: str):
    """Parse a raw DNA file using the snps library (auto-detects format)."""
    try:
        from snps import SNPs
    except ImportError:
        log("ERROR: snps library not installed. Run: pip install snps")
        sys.exit(1)

    path = Path(filepath)
    if not path.exists():
        log(f"ERROR: File not found: {filepath}")
        sys.exit(1)

    name = path.name.lower()
    if name.endswith((".fq", ".fq.gz", ".fastq", ".fastq.gz")):
        log("ERROR: this is raw sequencing reads (FASTQ), not a genotype file. Align it first: "
            "python3 -m tools.fastq_to_bam preflight --r1 R1.fq.gz --r2 R2.fq.gz --out-dir DIR "
            "(see docs/FASTQ_INPUT.md), then run this with the resulting variant file and --bam.")
        sys.exit(1)
    if name.endswith((".cnv.vcf", ".cnv.vcf.gz", ".sv.vcf", ".sv.vcf.gz")):
        log("ERROR: this is a copy-number / structural-variant call file, not a small-variant genotype file. "
            "Pass the snp-indel (genome) VCF as the main input; the CNV and SV files are read separately.")
        sys.exit(1)
    log(f"Parsing DNA file: {path.name} ...")
    try:
        # assign_par_snps=False avoids some internet requests
        s = SNPs(str(path), assign_par_snps=False)
    except Exception as e:
        log(f"ERROR: Failed to parse DNA file: {e}")
        sys.exit(1)

    if s.snps is None or s.snps.empty:
        # A whole-genome/exome VCF whose variants lack rsIDs (e.g. GIAB) parses to
        # zero rsID-keyed SNPs — but the VCF-native modules (Phase-2 ClinVar,
        # Phase-3 predictors, VOI) stream the file directly, and enrich_and_profile
        # back-fills registry positions by coordinate. So for a VCF, proceed with an
        # empty-but-valid frame instead of aborting.
        try:
            from core import genome_input as _gi
            is_vcf = _gi.looks_like_vcf(str(path))
        except ImportError:
            is_vcf = False
        if is_vcf:
            log("  No rsID-keyed SNPs parsed (whole-genome VCF without rsIDs) — "
                "proceeding with VCF-native modules; registry positions will be "
                "back-filled by coordinate.")
            import pandas as _pd
            empty = _pd.DataFrame(columns=["chrom", "pos", "genotype"])
            empty.index.name = "rsid"
            empty.attrs["build"] = "unknown"
            from core import assay as _assay
            _assay.stamp(empty, _assay.WGS)
            return empty
        log("ERROR: No SNPs found in file. Check the file format.")
        sys.exit(1)

    from core import assay as _assay
    # A text export is a chip file (the same rule core.assay.stamp_from_path applies): the console line names it by its kind,
    # whichever company's layout the parser recognized, and keeps the parser's own name for a VCF.
    try:
        from core import genome_input as _gi
        chip_export = not _gi.looks_like_vcf(str(path))
    except ImportError:
        chip_export = False
    shown = "consumer DNA chip file" if chip_export else s.source
    log(f"  Loaded {len(s.snps):,} SNPs | Format detected: {shown}")

    # V8: tag every parsed variant with provenance + auto-detect chip build.
    # `source` column = "chip" for everything at this stage; imputation
    # overwrites imputed rows later. `attrs["build"]` is one of
    # grch37 / grch38 / mixed / unknown — surfaced by the QC card.
    try:
        from core.provenance import annotate_parsed
        snps_df = annotate_parsed(s.snps)
        log(f"  Build auto-detected: {snps_df.attrs.get('build', 'unknown')}")
    except ImportError:
        snps_df = s.snps
    # Stamp the assay at the single point every caller goes through.
    # `pipeline.py` stamps too, but `analyze.py` is also entered directly and
    # an unstamped frame degrades every coverage sentence downstream to
    # neutral wording -- or, worse, leaves an array-era default in place.
    try:
        from core import assay as _assay
        _assay.stamp_from_path(snps_df, filepath)
    except ImportError:
        pass
    # ONE STRAND READING FOR EVERY MODULE (E-173, 2026-11-28). A registered site typed on the other strand is flipped to the plus strand here, once, and
    # said; every module then reads the same letters (`core/genotype_strand.py` says why, and what it leaves alone).
    from core import genotype_strand as _strand
    return _strand.harmonize_frame(snps_df, log=log)


def determine_apoe(rs429358_gt: str | None, rs7412_gt: str | None) -> str | None:
    """
    Determine APOE genotype from the two defining SNPs.
    rs429358 C allele = E4 haplotype
    rs7412   T allele = E2 haplotype
    """
    if not rs429358_gt or not rs7412_gt:
        return None

    gt_429358 = str(rs429358_gt).upper().replace(" ", "").replace("-", "")
    gt_7412 = str(rs7412_gt).upper().replace(" ", "").replace("-", "")

    if len(gt_429358) < 1 or len(gt_7412) < 1:
        return None

    e4_count = gt_429358.count("C")
    e2_count = gt_7412.count("T")
    e3_count = 2 - e4_count - e2_count

    if e3_count < 0:
        return None

    alleles = sorted(["E4"] * e4_count + ["E2"] * e2_count + ["E3"] * e3_count)
    if len(alleles) == 2:
        return f"{alleles[0]}/{alleles[1]}"
    return None


#: Curated categories whose claim is "you carry a rare pathogenic variant".
#: The guard below is scoped to these ON PURPOSE. Across the curated database
#: 76 of 295 registry-mapped rows store a risk allele equal to the GRCh38
#: reference base, and for common trait variants that is simply correct --
#: lactase non-persistence (rs4988235) and the light-pigmentation allele
#: (rs1426654) really are the reference state. Refusing all 76 would delete a
#: quarter of the panel to fix three rows. What cannot be correct is a RARE
#: pathogenic claim whose risk allele is the reference: that would make a
#: reference genome affected, and almost nobody unaffected.
REF_ORIENTATION_CRITICAL_CATEGORIES = frozenset({"Hereditary Conditions"})



_REGISTRY_WARNED = False

def _registry_unreadable(rsid: str, exc: Exception) -> tuple[bool, str]:
    """Refuse a curated row whose check could not run because the GRCh38 coordinate registry could not be read.

    FAILS CLOSED (2026-11-15). These checks used to return `(True, "")` here, so a registry that failed to load let
    every row through unchecked, including the reference-equal rows `curated_row_is_orientable` exists to stop (the
    failure mode that invents a disease). The registry ships with the repository, so this fires only on a broken
    install; there it refuses the row with a reason instead of scoring it unverified. A row the registry simply does
    not place still passes, as before: that is a row with nothing to compare, not a check that could not run.
    """
    global _REGISTRY_WARNED
    if not _REGISTRY_WARNED:                  # once per run, not once per curated row
        _REGISTRY_WARNED = True
        log(f"  WARNING: the GRCh38 coordinate registry could not be read ({type(exc).__name__}: {exc}); "
            f"curated rows are refused rather than scored unchecked")
    return False, (f"the GRCh38 coordinate registry could not be read ({type(exc).__name__}), so {rsid} cannot be "
                   f"checked against it; this row is not scored")

def curated_row_is_orientable(rsid: str, risk_allele: str,
                              category: str = "") -> tuple[bool, str]:
    """May this curated row be scored at all?

    THE ONE FAILURE MODE THAT INVENTS A DISEASE. `risk_copies` counts the
    risk allele inside a genotype. When a curated row stores a risk allele
    that EQUALS the GRCh38 reference base, a homozygous-reference genome
    counts two copies and the report claims two pathogenic copies of, among
    others, a Lynch-syndrome variant. Four rows are in that state today
    (ALDOB rs1800546, BRCA1 rs80357906, BTD rs80338686, MLH1 rs63750449).

    Reading reference-block evidence makes this strictly worse. A block
    asserts hom-reference, so every one of those rows would fire on
    essentially every whole genome rather than only on files that happened
    to spell the locus out.

    A risk allele equal to the reference is not a scoreable variant under
    any reading: either the row is mis-oriented, or it claims a condition
    almost everyone has. Both mean the row cannot be interpreted, so it is
    refused with a reason rather than scored. Repairing the underlying rows
    is a curation decision against a clinical source, not something to infer
    here.
    """
    if category and category not in REF_ORIENTATION_CRITICAL_CATEGORIES:
        return True, ""
    want = str(risk_allele or "").strip().upper()
    if not want or want in ("INS", "DEL", "I", "D"):
        return True, ""
    try:
        from core.rsid_coordinates import lookup as _coord
        coord = _coord(rsid)
    except (ImportError, OSError, ValueError, csv.Error) as exc:
        return _registry_unreadable(rsid, exc)
    if coord is None or not coord.ref:
        return True, ""
    ref = coord.ref.upper()
    if len(ref) == 1 and want == ref:
        return False, (f"curated risk allele {want} equals the GRCh38 reference "
                       f"base at {rsid}; a hom-reference genome would score as "
                       f"affected, so this row cannot be interpreted")
    return True, ""


_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def curated_letter_countable(rsid: str, risk_allele: str) -> tuple[bool, str]:
    """Can this curated risk letter be counted inside a plus-strand genotype?

    Genotypes reach this table in plus-strand orientation: a VCF record is spelled with its own REF and ALT, and the
    chip parser (the `snps` library, `parse_dna_file`) returns plus-strand genotypes. It converts an Illumina export's
    "Forward" columns to plus strand with dbSNP's reverse-strand list and reads consumer exports (23andMe, AncestryDNA,
    MyHeritage, Living DNA) as given. This table counts letters with no strand flip. A risk letter that is neither the
    reference base nor a registered ALT can never appear in such a genotype, so its count is always zero and the row
    reads "no risk allele" for everyone, carriers included. A reference block or a confident-region mask makes that
    zero appear on essentially every whole genome. A letter whose complement is a registered ALT is the same defect
    (transcript orientation), and at a multiallelic site that complement is a DIFFERENT variant, so a real call of it
    would be counted under this row's name. An insertion/deletion site cannot be counted from one letter.

    Applied to every file type since 2026-11-10 (the project's decision). Same ground truth as `core.allele_audit`
    (dbSNP's GRCh38 alleles). Rows without a placement pass, because there is nothing to compare them with. Repairing a
    refused row is a curation decision, not something to infer here.
    """
    want = str(risk_allele or "").strip().upper()
    if want not in _COMPLEMENT:
        return True, ""                       # INS/DEL markers and empty values are handled by the caller
    try:
        from core.rsid_coordinates import lookup as _coord
        coord = _coord(rsid)
    except (ImportError, OSError, ValueError, csv.Error) as exc:
        return _registry_unreadable(rsid, exc)
    if coord is None or not coord.ref:
        return True, ""
    ref = coord.ref.upper()
    alts = [a.upper() for a in coord.alt_alleles]
    if len(ref) != 1 or any(len(a) != 1 for a in alts):
        return False, (f"{rsid} is an insertion/deletion site in dbSNP ({ref}>{'/'.join(alts)}); the single-letter "
                       f"risk allele {want} cannot be counted from a genotype there")
    if want == ref or want in alts:
        return True, ""
    comp = _COMPLEMENT[want]
    if comp in alts and len(alts) > 1:
        return False, (f"curated risk allele {want} at {rsid} is not a registered ALT, but its complement {comp} is, at "
                       f"a site with several ALTs ({ref}>{'/'.join(alts)}); counting it would screen for a different "
                       f"variant, so this row cannot be read from a genotype")
    if comp in alts:
        return False, (f"curated risk allele {want} at {rsid} is the complement of the registered ALT {comp} (stored on "
                       f"the other strand); a plus-strand genotype never contains it, so a carrier would read as "
                       f"negative")
    return False, (f"curated risk allele {want} at {rsid} is neither the GRCh38 reference base {ref} nor a registered "
                   f"ALT ({'/'.join(alts) or 'none'}); a plus-strand genotype never contains it, so a carrier would "
                   f"read as negative")


def curated_normal_as_plus_reference(rsid: str, normal_allele: str, risk_allele: str = "") -> tuple[str, str, bool]:
    """The row's OTHER letter (the one that is not the risk allele) as dbSNP's plus-strand letters give it: `(letter, note, from_dbsnp)` (E-173b, 2026-11-28; the author: "orient them").

    `risk_copies` counts the risk letter and never reads the other one, but the strand check below builds the row's pair from both, so a wrong normal letter made a correct plus-strand
    genotype look like the complement of the pair and the row was refused. The curated table's own contract is that `normal_allele` is the plus-strand REF (`core/allele_audit.py`), and
    `data/allele_reconciliation.tsv` classifies 232 normal letters as not being it (191 another allele, 41 the complement) with the action "set to the plus-strand REF"; of the 13 or 14 rows
    tier 1 refused in each of three public genomes, 8 or 9 had a correct plus-strand risk letter and a wrong normal one. The stored letter is left alone (the curated table is the project's);
    this READS it as the reference dbSNP places at the site, when the risk letter is a different allele. When the risk letter IS the reference (a common-trait row), the other letter
    is the stored one if dbSNP registers it as an ALT, else the site's only ALT, else none is known and nothing is compared: collapsing such a row's pair to the reference alone would
    have refused 11 correct homozygous-alternate genotypes in three public genomes (measured). The RISK letter is never re-oriented here: complementing a whole row can read a
    different ALT at a multiallelic site (ATP7B H1069Q: risk T is a correct plus-strand ALT, and its complement A is another one). A site dbSNP does not place, or an indel site,
    keeps the stored letter."""
    stored = str(normal_allele or "").strip().upper()
    want = str(risk_allele or "").strip().upper()
    try:
        from core.rsid_coordinates import lookup as _coord
        coord = _coord(rsid)
    except (ImportError, OSError, ValueError, csv.Error):
        return stored, "", False             # the checks that fail closed on an unreadable registry are the ones above; this one only reads
    if coord is None or not coord.ref or len(coord.ref) != 1 or coord.ref.upper() not in _COMPLEMENT:
        return stored, "", False
    ref = coord.ref.upper()
    alts = [a.upper() for a in coord.alt_alleles]
    if want == ref:
        other = stored if stored in alts else (alts[0] if len(alts) == 1 and alts[0] in _COMPLEMENT else "")
        return other, "", True
    if not stored or stored == ref:
        return ref, "", True
    what = "written on the other strand" if _COMPLEMENT.get(stored) == ref else "another allele of the site"
    return ref, f"the curated normal letter {stored} was read as the plus-strand reference {ref} (dbSNP; the stored letter is {what})", True


def _site_alleles(rsid: str) -> tuple[str, list[str]]:
    """dbSNP's plus-strand reference and ALT letters at a one-letter site, or ("", []) when dbSNP does not place the site or it is an insertion/deletion site."""
    try:
        from core.rsid_coordinates import lookup as _coord
        coord = _coord(rsid)
    except (ImportError, OSError, ValueError, csv.Error):
        return "", []
    if coord is None or not coord.ref or len(coord.ref) != 1:
        return "", []
    alts = [a.upper() for a in coord.alt_alleles]
    return (coord.ref.upper(), alts) if all(len(a) == 1 for a in alts) else ("", [])


def _orientation_unverified(ref: str, alts: list[str], risk: str, stored_normal: str | None) -> bool:
    """The test behind `curated_row_orientation_unverified`, on a site already read."""
    stored = str(stored_normal or "").strip().upper()
    comp = _COMPLEMENT.get(risk, "")
    return bool(ref and stored and comp and risk != ref and risk in alts and comp in alts and stored != ref and stored == _COMPLEMENT.get(ref))


def curated_row_orientation_unverified(rsid: str, risk_allele: str, normal_allele: str) -> bool:
    """Do this row's own letters fail to say which strand they are written on? (E-179, 2026-11-29)

    Three facts, all from the row and dbSNP: the risk letter is a registered ALT and not the plus-strand reference; its complement is ANOTHER registered ALT of the site; and the row's STORED normal
    letter is the complement of the plus-strand reference (the curator wrote the normal letter the way the coding strand of a gene on the minus strand reads). Then the risk letter is either a plus-strand
    letter, with only the normal letter written on the other strand, or the other strand's spelling of its complement, with the whole row written there, and nothing in the row, in dbSNP or in a plus-strand
    genotype tells which. The two readings count the same genotype differently: a heterozygote of the reference and the complement of the risk letter has no copy of the risk allele under the first and one
    under the second, so one reading of it was a carrier read as clear. `curated_genotype_strand` refuses a genotype the two readings count differently.

    A row whose letters have been checked against a primary source is CORRECTED in the table instead (the ledger row E-179: ATP7B rs76151636, GDF5 rs143383 and CYP21A2 rs6467 on 2026-11-29), so this holds
    only for a row nobody has verified: COMT rs1799976, BRCA2 rs28897743 and ovarian rs10491378 in that release. Those three rows were retired on 2026-11-30 (project call): COMT rs1799976 is now
    dbSNP's rs380400, an AGTR1 variant on chromosome 3; the BRCA2 row named "6174delT" held c.7007G>A/C/T (p.Arg2336), not 6174delT, which is rs80359550 and keeps its own row; the ovarian row
    named no source. The rule stays and needs no table of its own, so a row added later is caught without anyone listing it.
    """
    ref, alts = _site_alleles(rsid)
    return _orientation_unverified(ref, alts, str(risk_allele or "").strip().upper(), normal_allele)


def _copies(n: int) -> str:
    return f"{n} {'copy' if n == 1 else 'copies'}"


#: E-182 (2026-11-29): the curated rows whose strand nobody could settle, at a gene on the MINUS strand, where the stored risk letter IS dbSNP's plus-strand reference and the stored normal letter is its complement (a G/C or A/T pair),
#: so no check of letters can tell a row written on the plus strand from one written the way the transcript reads. `rsid: (stored risk letter, stored normal letter, the plus-strand letters the risk letter may stand for, or () when every
#: genotype is refused, why)`. An entry lapses the moment either stored letter changes (a correction), and `tests/unit/test_e182_palindromic_rows.py` accounts for the whole class from dbSNP, so a new row of it is noticed.
_STRAND_UNSETTLED: dict[str, tuple[str, str, tuple[str, ...], str]] = {
    # rs1265181 (PSORS1C3) left too, the same day: the author chose the replication's C (PMID 27073425), flagged as uncertain on the row (`allele_flag`, `allele_citation`).
    # P1.1c (2026-11-30, the project's decisions): NR3C2 rs2070951 is now written on the plus strand from its source paper (risk C, normal G) and GC rs7041 counts A against the site's C, so both entries are gone.
}


def curated_row_strand_unsettled(rsid: str, risk_allele: str, normal_allele: str | None) -> tuple[tuple[str, ...], str] | None:
    """Is this curated row one whose letters no strand can orient and no word of the row settles? `(readings, why)`, or None (E-182, 2026-11-29)

    At a gene on the minus strand the literature, and so the curator, writes the transcript's letters, which are the complements of the plus-strand ones. When the row's stored risk letter is dbSNP's plus-strand
    reference and the stored normal letter is its complement, the pair reads the same on either strand, so no check of letters can tell whether the risk letter is the plus-strand letter or the transcript's spelling of
    the other one. Ten such rows sat at minus-strand genes (22 palindromic rows in all; the other 12 are at plus-strand genes, where the two spellings are one). Seven were CORRECTED in the table (TP53, CYP1B1, SLC45A2,
    DRD2, NR3C1, PTGS2, TAS2R38: the row's own sentence or name says which allele it counts, and dbSNP's MANE annotation or the literature's position gives that allele's plus-strand letter). The three left,
    `_STRAND_UNSETTLED`, name no allele. `readings` are the two plus-strand letters the risk letter may stand for: `curated_genotype_strand` scores a genotype only when both count the same copies (the heterozygote)
    and refuses the rest, with both counts in the reason. For GC rs7041 the stored pair is not even the site's pair, so `readings` is empty and every genotype is refused.

    The listing is explicit because the letters cannot find these rows without also finding the twelve at plus-strand genes, which are right as written. It lapses when either stored letter changes.
    """
    entry = _STRAND_UNSETTLED.get(rsid)
    if entry is None:
        return None
    risk, normal, readings, why = entry
    if str(risk_allele or "").strip().upper() != risk or str(normal_allele or "").strip().upper() != normal:
        return None
    return readings, why



def _mark(detail: dict | None, kind: str) -> None:
    """Say what a strand refusal doubts: the row's strand ("row"), the file's strand at this site ("file"), or the row's letters themselves ("letters", which no weighting can settle)."""
    if detail is not None:
        detail["kind"] = kind


#: the reason on a row whose position the file did not call: the one state a curated row may carry with no value (E-182)
NO_CALL_REASON = "no genotype at this position"

SITE_FREQUENCIES_PATH = SCRIPT_DIR / "data/curated_site_frequencies.tsv"
#: the frequency given to a letter the snapshot does not list: one chromosome in the 5,008 of 1000 Genomes phase 3, so an unseen allele is improbable, not impossible
UNSEEN_FREQUENCY = 1 / 5008
_SITE_FREQUENCIES: dict[str, tuple[str, dict[str, float]]] | None = None


def _site_frequencies() -> dict[str, tuple[str, dict[str, float]]]:
    """rsID -> (source, frequency per plus-strand letter in everyone) from the committed snapshot; a site whose listing does not add up is left out (no frequency evidence)."""
    global _SITE_FREQUENCIES
    if _SITE_FREQUENCIES is None:
        out: dict[str, tuple[str, dict[str, float]]] = {}
        try:
            with open(SITE_FREQUENCIES_PATH, encoding="utf-8") as f:
                for row in csv.DictReader((line for line in f if not line.startswith("#")), delimiter="\t"):
                    if row.get("complete") == "1":
                        out[row["rsid"]] = (row["source"], {a: float(row[f"ALL_{a}"]) for a in "ACGT"})
        except OSError:
            out = {}
        _SITE_FREQUENCIES = out
    return _SITE_FREQUENCIES


def _population(source: str) -> str:
    return {"1000 Genomes phase 3": "1000 Genomes phase 3, all 2,504 people", "gnomAD genomes": "gnomAD genomes, all people",
            "gnomAD exomes": "gnomAD exomes, all people"}.get(source, source)



def _cause_only(reason: str) -> str:
    """A strand refusal's sentence cut to its cause, for an estimated row (Lane F: the report prints it after "Why the strand is not confirmed:", where "not scored" would contradict the estimate beside it)."""
    import re
    out = re.sub(r", so the ((?:plus-strand )?genotype \S+ at \S+) is not scored: ", r" for the \1: ", reason)
    for tail in (r",? so the row is not scored(?: from them)?(?:, because .*)?$", r";? ?(?:and )?not scored, because .*$", r"; a carrier would read as negative from these letters.*$",
                 r", and a genotype is scored only when both readings agree \(E-182\)$", r"; either reading could misstate a carrier as clear or a non-carrier as a carrier$",
                 r"; a plus-strand genotype never contains it, so a carrier would read as negative$", r"; counting it would screen for a different variant, so this row cannot be read from a genotype$"):
        out = re.sub(tail, "", out)
    return out.rstrip(" ;,")

def strand_estimate(rsid: str, risk_allele: str, stored_normal: str | None, genotype: str, kind: str) -> dict:
    """The EXPECTED risk-allele count where tier 1 cannot confirm a strand (E-182, 2026-11-29; the author: "show the estimated value and put calculated value instead of refused").

    E[copies] = P(plus) x copies_if_plus + (1 - P(plus)) x copies_if_other, where copies_if_plus counts the risk letter in the genotype as written and copies_if_other counts it with the other strand's spelling (the
    complement of the risk letter), the two readings tier 1 could not choose between. P(plus) is a posterior from equal prior odds and the site's population allele frequencies (the committed snapshot,
    `data/curated_site_frequencies.tsv`: 1000 Genomes phase 3, all 2,504 people, or gnomAD where 1000 Genomes lists none), under Hardy-Weinberg:

    * kind "file" (a chip whose strand at this site is in doubt): the likelihood of the OBSERVED genotype if the file is on the plus strand, against that of its complement if the file is on the other strand
      (a heterozygote counts twice). A genotype of letters the population carries is likely as written; one only a flipped file explains is likely flipped.
    * kind "row" (the row's own letters may be written on the other strand; on a whole-genome file the genotype is plus strand and the same under both readings, so it says nothing): the likelihood that a
      person's genotype is made only of the two alleles the row names, under each reading, (f(risk) + f(normal))^2. A row naming letters nobody carries is the wrong reading.

    Equal weights (0.5) when the site has no usable frequency, or when both readings name the same pair (a G/C or A/T row), and `basis` says so. A letter the snapshot does not list counts as one chromosome in
    5,008. The result carries both counts, P(plus), its basis and source in plain words, the flag "estimated: strand not confirmed", and the expected count rounded to three places.
    """
    want = str(risk_allele or "").strip().upper()
    stored = str(stored_normal or "").strip().upper()
    gt = str(genotype or "").strip().upper()
    comp = _COMPLEMENT[want]
    if_plus, if_other = gt.count(want), gt.count(comp)
    source, freq = _site_frequencies().get(rsid, ("", {}))
    p_plus, basis = 0.5, "no population frequency for this site in the committed snapshot, so both readings are weighted equally"
    if freq:
        f = {a: max(freq.get(a, 0.0), UNSEEN_FREQUENCY) for a in "ACGT"}
        if kind == "file":
            def hwe(g: str) -> float:
                a, b = g[0], g[-1]
                return f[a] * f[b] * (2 if a != b else 1)
            flipped = "".join(_COMPLEMENT[c] for c in gt)
            l_plus, l_other = hwe(gt), hwe(flipped)
            what = (f"the genotype {gt} as written has Hardy-Weinberg probability {l_plus:.3g} and its other-strand spelling {flipped} {l_other:.3g} in {_population(source)}")
        else:
            normal_other = _COMPLEMENT.get(stored, "")
            pair_plus, pair_other = {want, stored} - {""}, {comp, normal_other} - {""}
            l_plus = sum(f[a] for a in pair_plus) ** 2
            l_other = sum(f[a] for a in pair_other) ** 2
            what = (f"the row's alleles read as written ({'/'.join(sorted(pair_plus))}) cover a share {l_plus:.3g} of genotypes and read as the other strand's spelling "
                    f"({'/'.join(sorted(pair_other))}) {l_other:.3g} in {_population(source)}")
            if pair_plus == pair_other:
                l_plus = l_other = 1.0
                what = f"the row's two letters are a pair that reads the same on both strands, so the population frequencies cannot tell the readings apart ({_population(source)})"
        if l_plus + l_other > 0 and l_plus != l_other:
            p_plus = l_plus / (l_plus + l_other)
            basis = f"from equal prior odds: {what}"
        else:
            basis = f"{what}; both readings are weighted equally"
    p_plus = round(p_plus, 3)
    expected = round(p_plus * if_plus + (1 - p_plus) * if_other, 3)
    return {"expected_copies": expected, "p_plus": p_plus, "copies_if_plus": if_plus, "copies_if_other": if_other, "basis": basis,
            "source": _population(source) if freq else "none (no frequency in the committed snapshot)", "flag": "estimated: strand not confirmed", "provenance": ESTIMATED}


#: rows whose stored letters are not the site's pair, with the site's two plus-strand alleles they may mean: (allele A, what it is, allele B, what it is). The author (11-29, 12:45): "ideally all of this would be visible
#: but marked as computed ... the whole point of the calculations was to show it"; and on the label: "we use published data to calculate it".
_INTENDED_PAIRS: dict[str, tuple[str, str, str, str]] = {   # empty since P1.1c; kept for the next row whose letters are not its site's pair
    # GC rs7041 left this table on 2026-11-30 (P1.1c): the author chose A (Asp416), and the row now holds the site's pair A/C.
}


def letters_estimate(rsid: str, risk_allele: str, stored_normal: str | None, genotype: str) -> dict | None:
    """The expected count at a row whose stored letters are not the site's pair (GC rs7041), calculated over the site's two alleles it may mean, each weighted by what the population frequencies can say (E-182).

    Both readings name the same pair of the site's alleles, so the frequencies cannot weigh them and each gets 0.5; `basis` says what is assumed. Labeled "Calculated from published data": the site's alleles are
    published (dbSNP, 1000 Genomes), the assumption about which one the row counts is ours. None for a row not listed in `_INTENDED_PAIRS`.
    """
    pair = _INTENDED_PAIRS.get(rsid)
    if pair is None:
        return None
    a, what_a, b, what_b = pair
    gt = str(genotype or "").strip().upper()
    source, _freq = _site_frequencies().get(rsid, ("", {}))
    stored = f"{str(risk_allele or '').strip().upper()} and {str(stored_normal or '').strip().upper()}"
    if_a, if_b = gt.count(a), gt.count(b)
    return {"expected_copies": round(0.5 * if_a + 0.5 * if_b, 3), "p_plus": 0.5, "copies_if_plus": if_a, "copies_if_other": if_b,
            "basis": (f"the stored letters {stored} do not match this site, whose plus-strand alleles are {a} and {b}; calculated assuming the row means one of them, {a} ({what_a}) or {b} ({what_b}); "
                      f"no published source settles which and the population frequencies cannot weigh the two, so each is weighted 0.5"),
            "source": _population(source) if source else "dbSNP build 157", "flag": "estimated: letters not confirmed", "provenance": CALCULATED_FROM_PUBLISHED}


def letter_check_estimate(rsid: str, risk_allele: str, stored_normal: str | None, genotype: str, refusal: str) -> dict | None:
    """A value for a row `curated_letter_countable` refuses because its risk letter is not a letter of the site (E-182; the author, 11-29: "ideally all of this would be visible but marked as computed").

    * The risk letter's complement IS a registered ALT (the row is written on the other strand; FOXO3, SLC26A4, HLA-B*57:01 proxy, HJV, SLC6A2 in batch 12): the frequency-weighted expected count of
      `strand_estimate`, labeled Estimated.
    * Neither the letter nor its complement is an ALT (NBPF3, ESR1, CLOCK, CDKN2A, ZNF652, TERT/CLPTM1L, LIN28B): no one can carry the letter as written, so the calculated value is 0 copies for everyone,
      labeled "Calculated from published data", with the basis said in full (where the complement is the reference allele, the other-strand reading would make the reference the risk allele, which a risk row
      cannot mean); the row needs re-curation. An indel site, or a site dbSNP does not place, has no value here (None).
    """
    want = str(risk_allele or "").strip().upper()
    ref, alts = _site_alleles(rsid)
    if not ref or want not in _COMPLEMENT or "insertion/deletion" in refusal:
        return None
    comp = _COMPLEMENT[want]
    gt = str(genotype or "").strip().upper()
    if comp in alts:
        return strand_estimate(rsid, want, stored_normal, genotype, "row")
    site = f"{ref}>{'/'.join(alts)}"
    if comp == ref:
        basis = (f"the row's risk letter {want} is not an allele of this site ({site}) on the plus strand; read as the other strand's spelling it would be {comp}, the reference allele almost everyone "
                 f"carries, which a risk row cannot mean; so no one carries the row's allele and the value is 0 copies; the row needs re-curation")
    else:
        basis = f"the row's risk letter {want} does not occur at this site ({site}) on either strand, so no one can carry it; the value is 0 copies; the row needs re-curation"
    source, _freq = _site_frequencies().get(rsid, ("", {}))
    return {"expected_copies": 0.0, "p_plus": 1.0, "copies_if_plus": gt.count(want), "copies_if_other": gt.count(comp), "basis": basis,
            "source": "dbSNP build 157 (the site's alleles)" + (f"; {_population(source)}" if source else ""), "flag": "calculated: risk letter not at this site", "provenance": CALCULATED_FROM_PUBLISHED}


def indel_copies(rsid: str, risk_allele: str, genotype: str, snps_df, source: str = "chip") -> int | None:
    """Exact copies of a curated insertion/deletion (`INS`/`DEL`, `I`/`D`) from what the file says, or None when it cannot be matched (E-182; the author: "no errors lets fix it").

    A chip that types the indel writes I and D (ACE I/D, CCR5 delta32): the letters are counted. A whole-genome file gives the copies of the ALT at the position (`core.locus_resolution.resolve_locus`, the same
    dosage channel the reference blocks use); dbSNP's alleles say whether the ALT is the insertion or the deletion, so the risk copies are the ALT copies or two minus them. A site dbSNP records as a single-letter
    change, or with several alternates, cannot say which allele the row's indel is, and gives None.
    """
    want = str(risk_allele or "").strip().upper()
    insertion = want in ("INS", "I")
    gt = str(genotype or "").strip().upper()
    if gt and set(gt) <= {"I", "D"}:
        return gt.count("I" if insertion else "D")
    if not str(source or "").startswith("wgs"):
        return None                                 # a chip's single letters at an indel site do not say whether the indel is there: only a whole-genome record's dosage does
    try:
        from core.locus_resolution import resolve_locus
        from core.rsid_coordinates import lookup as _coord
        coord = _coord(rsid)
        obs = resolve_locus(snps_df, rsid)
    except (ImportError, OSError, ValueError, KeyError, csv.Error):
        return None
    dosage = getattr(obs, "dosage", None)
    if coord is None or not coord.ref or not coord.alt_alleles or dosage is None or isinstance(dosage, bool):
        return None
    ref = coord.ref.upper()
    alts = [a.upper() for a in coord.alt_alleles if len(a) != len(ref)]
    if len(alts) != len(coord.alt_alleles):
        return None                                 # a single-letter change is registered here too: the row's indel cannot be told from it
    same_kind = [a for a in alts if (len(a) > len(ref)) == insertion]
    d = int(dosage)
    if len(alts) == 1:
        return d if same_kind else 2 - d            # the one ALT is the row's indel, or the row's indel is the reference state
    # several indel ALTs (CFTR F508del: the deletion and a rare insertion): the dosage is taken as the copies of the one ALT of the row's kind; with none or two of that kind it cannot be told
    return d if len(same_kind) == 1 else None

def curated_genotype_strand(rsid: str, risk_allele: str, normal_allele: str, genotype: str, *, row_is_plus: bool = False,
                            file_is_plus: bool = False, stored_normal: str | None = None, detail: dict | None = None) -> tuple[bool, str]:
    """Are the letters of this genotype on the same strand as this row's letters? (E-430, 2026-11-28; the wording corrected the same day, E-173; what was detected, E-382, 2026-11-29; a row whose own strand is not established, E-179, the same day; a row whose letters no strand can orient, E-182, the same day)

    `risk_copies` counts the risk letter inside the genotype with no strand flip. A genotype written on the OTHER strand than the row's letters
    (the coding-strand letters of a gene that lies on the minus strand, as MTHFR C677T is usually written, C/T where the plus strand reads G/A)
    holds the complements of this row's two letters, so the risk letter never appears and every carrier reads "no risk allele". A genotype made of
    this row's own risk and normal letters is on the row's strand; one made only of their complements, and of neither of them, is on the other,
    and the row is then not scored from it, with the reason, never read as a non-carrier. A row whose two letters are each other's
    complements (A/T, C/G) cannot show a strand flip and passes (but for the three rows `curated_row_strand_unsettled` lists), and so does a genotype with one of the row's letters beside a third
    letter (a rare allele): both are counted as before. An indel marker, a no-call or a row with no normal letter has nothing to compare with.

    WHICH THING IS ON THE OTHER STRAND IS SAID ONLY AS FAR AS IT WAS DETECTED (E-382). A whole-genome VCF is always on the plus strand (`file_is_plus`, set by `tier1_lookup` from the
    frame row's source), so for it "the file is written on the other strand" can never be true: a genotype of complement letters is then either another allele of a multiallelic site,
    which scores as no copy of the risk letter when BOTH the row's stored letters are plus-strand letters of the site (each is dbSNP's reference or a registered ALT; AMH rs7176464 and
    KIF6 rs2549513, which the public genomes carry as a third allele), or the risk allele spelled the other way by a row whose own letters are not all plus-strand ones (as COMT rs1799976,
    retired on 2026-11-30, and GDF5 rs143383 before its letters were corrected on 2026-11-29), and then the reason blames the ROW and says it may be on the other strand. On a file whose strand is not
    known (a chip), the sentence stays for a site with one ALT, where a third allele is not possible; at a multiallelic site the letters cannot tell, and the reason says both explanations.

    WHEN THE ROW IS READ BY dbSNP's PLUS LETTERS (`row_is_plus`, set by `tier1_lookup` whenever dbSNP places the site: the normal letter is read as the plus-strand
    reference, `curated_normal_as_plus_reference`, and the risk letter has already passed `curated_letter_countable`), the reason names the plus-strand letters. Without a placement the
    neutral wording stays on a chip: which of the two is on the plus strand is not decided. A site in `data/strand_register.tsv`
    never reaches this refusal for a flipped file: `core/genotype_strand.py` flips it at parse. Before E-173b the pair was built from the STORED normal letter, which
    is wrong in 232 curated rows, and on a whole-genome VCF (always plus strand) that refused 13 or 14 curated rows of each of three public genomes for a defect of the row;
    8 or 9 of them are scored now (the ledger row E-173 has the measurements). The rows whose RISK letter is the problem are still refused by the checks above.

    A ROW WHOSE OWN STRAND IS NOT ESTABLISHED SCORES ONLY WHAT BOTH READINGS AGREE ON (E-179, `curated_row_orientation_unverified`). At such a row the risk letter and its complement are both letters of the site and the
    stored normal letter is the complement of the reference, so the stored risk letter may be the plus-strand letter or the other strand's spelling of its complement. A genotype is scored only when both readings
    count the same number of risk copies (the reference homozygote: none either way); a genotype they count differently (the reference with the complement of the risk letter: none, or one) is refused, with both
    counts in the reason, instead of being read the way one of them says. This is the shape the author gave for a check that cannot tell: a visible note, not a guessed call. It is judged first, for the genotypes
    made of the row's own letters too, which the passes below would count as before.

    A ROW WHOSE LETTERS NO STRAND CAN ORIENT IS JUDGED BEFORE ALL OF THE ABOVE (E-182, `curated_row_strand_unsettled`). A pair of complementary letters at a minus-strand gene reads the same on either strand, so the stored risk
    letter may be the plus-strand letter or the transcript's spelling of the other one. At the two rows that name no allele (NR3C2 rs2070951, the psoriasis site rs1265181) a genotype is scored only when both readings count
    the same copies (the heterozygote) and is refused otherwise, with both counts in the reason; at GC rs7041, whose stored pair is not the site's pair, every genotype is refused. The check does not wait for a letter of the
    genotype to be one of the row's: a homozygote of the site's other letter holds none of the stored ones, would pass the checks below, and is exactly what one of the readings counts as two copies.
    """
    want, norm = str(risk_allele or "").strip().upper(), str(normal_allele or "").strip().upper()
    gt = str(genotype or "").strip().upper()
    letters = set(gt)
    unsettled = curated_row_strand_unsettled(rsid, want, stored_normal) if want in _COMPLEMENT and letters and letters <= set(_COMPLEMENT) else None     # judged on the stored letters, whatever normal letter was read
    if unsettled is not None:
        readings, why = unsettled
        site = f"{'plus-strand ' if file_is_plus else ''}genotype {genotype} at {rsid}"
        if not readings:
            _mark(detail, "letters")
            return False, f"the letters of this row are not established, so the {site} is not scored: {why} (E-182)"
        read_a, read_b = readings
        if gt.count(read_a) != gt.count(read_b):
            _mark(detail, "row")
            return False, (f"the strand of this row is not established, so the {site} is not scored: the transcripts at this site lie on the minus strand, the row's letters {want} and {str(stored_normal).strip().upper()} are the two "
                           f"letters of the site and its words name no allele, so its risk letter may be the plus-strand {read_a} ({_copies(gt.count(read_a))} here) or the plus-strand {read_b} ({_copies(gt.count(read_b))} here), "
                           f"and a genotype is scored only when both readings agree (E-182)")
    if want not in _COMPLEMENT or norm not in _COMPLEMENT or not letters or not letters <= set(_COMPLEMENT):
        return True, ""
    row = {want, norm}
    ref, alts = _site_alleles(rsid) if row_is_plus else ("", [])
    if row_is_plus and letters & row and _orientation_unverified(ref, alts, want, stored_normal):
        as_written, as_other = gt.count(want), gt.count(_COMPLEMENT[want])        # the risk copies if the row is the plus strand's, and if it is the other strand's spelling
        if as_written != as_other:
            stored = str(stored_normal).strip().upper()
            _mark(detail, "row")
            return False, (f"the strand of this row is not established, so the {'plus-strand ' if file_is_plus else ''}genotype {genotype} at {rsid} is not scored: counted as written it has {_copies(as_written)} of the risk letter "
                           f"{want}, counted as the other strand's spelling of {_COMPLEMENT[want]} it has {_copies(as_other)}, and nothing in the row or in dbSNP ({ref}>{'/'.join(alts)}: both {want} and {_COMPLEMENT[want]} are "
                           f"letters of this site, and the row's normal letter {stored} is the complement of the plus-strand reference {ref}) tells which; either reading could misstate a carrier as clear or a non-carrier as a carrier")
    if letters <= row:
        return True, ""
    if not ({_COMPLEMENT[c] for c in letters} <= row and not letters & row):
        return True, ""

    def role(x: str) -> str:
        tags = [name for name, yes in (("reference", x == ref), ("risk", x == want)) if yes]
        return f"{x} ({', '.join(tags) or 'the row' + chr(39) + 's other letter'})"

    if file_is_plus:
        if row_is_plus:
            stored = None if stored_normal is None else str(stored_normal).strip().upper()
            site = {ref, *alts}
            looks_minus = bool(stored) and stored != ref and stored == _COMPLEMENT.get(ref)       # the normal letter is the complement of the reference, even where dbSNP also lists it as an ALT
            if stored is not None and not looks_minus and want in site and (stored == "" or stored in site):
                return True, ""             # both the row's letters are plus-strand letters of the site: the genotype is another allele of it, and holds no copy of the risk letter
            why_row = ("" if not stored else
                       (f", and the row's own normal letter {stored} is the complement of the plus-strand reference {ref} (dbSNP: {ref}>{'/'.join(alts)})" if looks_minus else
                        f", and the row's own normal letter {stored} is not a plus-strand letter of the site (dbSNP: {ref}>{'/'.join(alts)})"))
            _mark(detail, "row")
            return False, (f"this row may be written on the other strand: the plus-strand genotype {genotype} at {rsid} holds neither of the row's plus-strand letters, "
                           f"{role(norm)} and {role(want)}, only letters that are complements of them{why_row}; not scored, because a carrier would read as negative")
        _mark(detail, "row")
        return False, (f"the plus-strand genotype {genotype} at {rsid} is made only of the complements of this row's letters, {norm} (normal) and {want} (risk), and this file is on the plus strand, "
                       f"so the row's letters are probably written on the other strand (dbSNP does not place this site, so that cannot be checked); not scored, because a carrier would read as negative")
    if row_is_plus:
        if len(alts) > 1 and len(letters) == 1 and letters <= {ref, *alts}:    # a homozygous genotype of one registered letter can be one more allele of a multiallelic site; a heterozygous one would need two
            _mark(detail, "file")
            return False, (f"the genotype {genotype} at {rsid} is made only of the complements of this row's letters, {role(norm)} and {role(want)}: the file may be written on the other strand, "
                           f"or the person may carry another allele of the site (dbSNP: {ref}>{'/'.join(alts)}); the letters cannot tell which, so the row is not scored, "
                           f"because a carrier would read as negative if the file is on the other strand")
        # THE ROW'S LETTERS ARE THE PLUS STRAND HERE (the risk letter is dbSNP's reference or a registered ALT, the normal letter is dbSNP's reference) and a third allele is not a
        # plausible explanation (dbSNP lists one ALT, or the genotype is a heterozygote of two complement letters), so it is the FILE that is on the other strand. Said first, because the
        # report's evidence badge keeps the first 160 characters.
        _mark(detail, "file")
        return False, (f"the file is written on the other strand at this site: the genotype {genotype} at {rsid} is made only of the complements of this "
                       f"row's plus-strand letters, {role(norm)} and {role(want)}; not scored, because a carrier would read as negative from them")
    _mark(detail, "file")
    return False, (f"the genotype {genotype} at {rsid} is made only of the complements of this row's letters, {norm} (normal) and {want} (risk): "
                   f"the file and this row are written on opposite strands, and which of them is on the plus strand is not decided here; a carrier "
                   f"would read as negative from these letters, so the row is not scored from them")


def curated_rsid_is_distinct(rsid: str, database: dict) -> tuple[bool, str]:
    """Is this curated row a different variant from every other row, as dbSNP identifies variants?

    dbSNP merged rs4714 into rs699, so the two names are one variant (AGT M235T, 1:230710048), but the curated rs4714
    row describes GNB3 C825T. A whole-genome call at that position is rs699's, and a confident-region mask read
    rs4714 there as homozygous reference, a confident negative at a locus where GIAB HG002 carries a variant
    (2026-11-10). A row whose rsID dbSNP has merged into ANOTHER curated row's rsID is refused with a reason. The
    rs4714 row was retired on 2026-11-11 (project call; GNB3 C825T is rs5443, which has its own row); the rule stays
    so a later duplicate is caught the same way.
    """
    try:
        from core.rsid_coordinates import lookup as _coord
        coord = _coord(rsid)
    except (ImportError, OSError, ValueError, csv.Error) as exc:
        return _registry_unreadable(rsid, exc)
    if coord is None or not coord.is_merge or coord.canonical_rsid == rsid or coord.canonical_rsid not in database:
        return True, ""
    other = database[coord.canonical_rsid]
    return False, (f"dbSNP has merged {rsid} into {coord.canonical_rsid}, which has its own row "
                   f"({other.get('gene', '')} {other.get('name', '')}); the two rows name one variant, so a call "
                   f"there belongs to {coord.canonical_rsid} and this row cannot be interpreted")


def curated_rows_without_position(database: dict, snps_df) -> list[dict[str, str]]:
    """Curated rows a whole-genome file cannot be checked for: absent by rsID, and with no genome position to look up.

    `tier1_lookup` skips such a row without a row or a counter, so on a VCF that carries no rsIDs it was invisible:
    the report's match count simply did not include it. Listing them is the difference between "not found" and "not
    checked on this file". Neither the coordinate registry nor the curated registry may place them.
    """
    from core import snp_registry as _reg
    from core.rsid_coordinates import lookup as _coord
    placed = {r.rsid for r in _reg._RECORDS if getattr(r, "pos_grch38", None) or getattr(r, "pos_grch37", None)}
    have = set(snps_df.index) if snps_df is not None else set()
    out = []
    for rsid, entry in database.items():
        if rsid in have or rsid in placed or _coord(rsid) is not None:
            continue
        out.append({"rsid": rsid, "gene": str(entry.get("gene", "")), "name": str(entry.get("name", ""))})
    return out


def tier1_lookup(
    snps_df, database: dict, read_genotypes: "dict[str, dict] | None" = None
) -> "tuple[list[Tier1Row], APOEState]":
    """Match the person's SNPs against the curated database.

    `read_genotypes` (G3 L16, 2026-12-03): rsID -> the genotype the reads gave at a locus the callset left without one (`core.tier1_reads.read_genotypes`); such a locus is counted
    from it, labeled, instead of becoming a no-call row."""
    log("Matching SNPs against database ...")

    results: list[Tier1Row] = []
    refused_rows: list[dict] = []
    #: Curated loci that reached the resolver and produced no usable call,
    #: counted by canonical source state so the drop is inspectable.
    _dropped_states: dict[str, int] = {}
    apoe_gts: dict[str, str] = {}

    # A LOCUS WITH NO ROW IS NOT AUTOMATICALLY A LOCUS WITH NO EVIDENCE.
    # When an external confident-region mask is installed, an absent row
    # inside a vouched region IS the evidence -- the producer states that a
    # variant would have been called there had one been present. Those loci
    # have no row at all, so this skip discarded them one line before the
    # resolver could speak, which is why supplying a mask changed nothing in
    # this table. Without a mask the behavior is unchanged: absence stays
    # uninformative and the skip stands.
    from core.callable_regions import active_mask as _active_mask
    _mask_on = _active_mask() is not None

    # CURATED ROWS THAT NAME A VARIANT THEIR rsID IS NOT (2026-11-22, lane B, B5; core/curated_name_identity.py): such a row
    # is still scored and shown, with a note saying what the rsID is. The gene part of the check reads HGNC's chromosomes from a
    # committed snapshot (E-423), so it runs in every run, bare or not; for a symbol the snapshot lacks it reads the installed ClinVar table.
    from core.curated_name_identity import curated_gene_chromosomes as _gene_chromosomes
    from core.curated_name_identity import identity_note as _identity_note
    try:
        _gene_chroms = _gene_chromosomes(str(e.get("gene") or "") for e in database.values())
    except (OSError, EOFError, ValueError) as exc:
        _gene_chroms = {}
        log(f"  WARNING: the gene chromosomes could not be read for the curated gene check ({type(exc).__name__}: {exc})")
    if not _gene_chroms:
        log("  Curated rows: gene check not made (no gene chromosomes available); the variant-class check still runs")

    for rsid, entry in database.items():
        if rsid not in snps_df.index and not _mask_on:
            continue

        _has_row = rsid in snps_df.index
        row = snps_df.loc[rsid] if _has_row else None
        risk_allele = entry["risk_allele"].upper()

        orientable, refusal = curated_row_is_orientable(
            rsid, risk_allele, entry.get("category", ""))

        genotype = row.get("genotype", None) if _has_row else None
        blank = genotype is None or str(genotype).strip() in ("nan", "--", "", "None")
        evidence = "explicit"
        if blank:
            # BLOCK-RESOLVED CURATED LOCI. A hom-reference locus inside a
            # gVCF reference block has no genotype string, so every curated
            # entry at such a locus used to be skipped outright -- the
            # deterministic clinical layer only ever saw the explicitly
            # recorded, mostly non-reference rows. The allele string is
            # rebuilt from the canonical GRCh38 reference base and used
            # locally; it is never written back into the frame.
            from core.locus_resolution import (MASK_CONFIDENT_HOM_REF,
                                               REFERENCE_BLOCK_HOM_REF,
                                               resolve_locus)
            obs = resolve_locus(snps_df, rsid)
            # TWO STATES ESTABLISH HOMOZYGOUS REFERENCE, NOT ONE. A gVCF
            # reference block is the caller's own statement about a span it
            # processed; a confident-region mask is the producer's statement
            # that an absent variant in that region is absent. The evidence
            # has different authors and the same consequence for this table,
            # so both are accepted and the source is recorded separately.
            if obs.state == REFERENCE_BLOCK_HOM_REF and obs.genotype:
                genotype, evidence = obs.genotype, "reference_block"
            elif obs.state == MASK_CONFIDENT_HOM_REF and obs.genotype:
                genotype, evidence = obs.genotype, "confident_region"
            elif read_genotypes and rsid in read_genotypes:
                genotype, evidence = read_genotypes[rsid]["genotype"], "reads"
            else:
                # NO SILENT DISAPPEARANCE. Every other state -- no call,
                # insufficient coverage, outside the confident region -- was
                # dropped with no row and no counter, so a curated locus that
                # failed to resolve was indistinguishable from one the
                # database never contained.
                _dropped_states[obs.source_state] = (
                    _dropped_states.get(obs.source_state, 0) + 1)
                # NO GENOTYPE AT THIS POSITION (E-182; the author: "no errors lets fix it"): the one state that carries no value, as a row of its own, so the report can say exactly that.
                results.append({"rsid": rsid, "gene": entry["gene"], "variant_name": entry["name"], "category": entry["category"], "my_genotype": "", "risk_allele": risk_allele,
                                "risk_copies": None, "significance": entry["significance"], "summary": entry["summary"], "recommendation": entry["recommendation"],
                                "cross_references": entry.get("cross_references", []), "chip_coverage_note": entry.get("chip_coverage_note"), "source": "chip", "evidence": "no_call",
                                "unresolved": True, "unresolved_reason": NO_CALL_REASON, "r2": None, "call_state": "no_call"})
                continue

        # CHECKED BY LETTER, ON EVERY FILE TYPE (2026-11-10, the project's decision). Genotypes here are plus-strand,
        # so a curated letter that cannot appear in one reports "no risk allele" for everyone, carriers included;
        # a reference block or a confident-region mask spreads that to every whole genome. Such a row is refused
        # with a reason instead (`curated_letter_countable`).
        _estimate: dict | None = None
        _not_interpreted = ""
        if not orientable and refusal.startswith("curated risk allele") and "equals the GRCh38 reference" in refusal:
            # THE RISK LETTER IS THE REFERENCE IN A HEREDITARY ROW: a count would call every reference genome affected, a known-wrong number, so the genotype is shown and the
            # row is not interpreted (the coordinator's ruling of 11-29 on the project's "visible but marked" rule). HTT rs362331, the one such row, was retired on 2026-11-30 (project call):
            # Huntington disease is read from the CAG repeat by the repeat scan, and rs362331 is an allele-specific-silencing SNP, not a disease variant. The rule stays for a later row.
            _not_interpreted = (f"this row's risk letter {risk_allele} equals the GRCh38 reference base at {rsid}, so it cannot separate carriers from non-carriers; the genotype is shown and not interpreted; "
                                f"the row needs re-curation")
        if orientable:
            orientable, refusal = curated_letter_countable(rsid, risk_allele)
            if not orientable and (_letters := letter_check_estimate(rsid, risk_allele, str(entry.get("normal_allele") or ""), str(genotype or ""), refusal)):
                _estimate = {**_letters, "reason": _cause_only(refusal)}
                orientable, refusal = True, ""
                _letters_valued = True
            else:
                _letters_valued = False
        else:
            _letters_valued = False
        if orientable:
            orientable, refusal = curated_rsid_is_distinct(rsid, database)

        genotype = str(genotype).upper().strip()

        # LETTERS ON THE OTHER STRAND (E-430, 2026-11-28): a genotype made of the complements of the row's two letters is refused with its
        # reason, like a row whose own letter cannot be counted, instead of reading as "no risk allele" (`curated_genotype_strand`).
        # THE ROW IS READ BY dbSNP's PLUS-STRAND LETTERS (E-173b, the project's "orient them"): its normal letter is read as the reference base dbSNP
        # places at the site, so a wrong normal letter no longer refuses a correct plus-strand genotype, and a file on the other strand is still caught.
        # A STRAND THAT CANNOT BE CONFIRMED IS ESTIMATED, NOT REFUSED (E-182, 2026-11-29; the author: "show the estimated value and put calculated value instead of refused"): where the check below doubts the
        # row's strand or the file's, the row carries an expected risk-allele count weighted by the site's population frequencies (`strand_estimate`), `risk_copies` is None (no exact count, never a 0 that reads
        # as a non-carrier), and the reason stays beside it. A row whose LETTERS are not the site's pair (GC rs7041) carries a count calculated over the site's alleles it may mean (`letters_estimate`).
        if orientable and not _letters_valued:
            _normal, _normal_note, _row_is_plus = curated_normal_as_plus_reference(rsid, str(entry.get("normal_allele") or ""), risk_allele)
            # a whole-genome VCF is always on the plus strand (E-382): the sentence "the file is written on the other strand" is never said of it
            _file_is_plus = bool(_has_row and str(row.get("source", "chip")).startswith("wgs"))
            _doubt: dict = {}
            orientable, refusal = curated_genotype_strand(rsid, risk_allele, _normal, genotype, row_is_plus=_row_is_plus,
                                                          file_is_plus=_file_is_plus, stored_normal=str(entry.get("normal_allele") or ""), detail=_doubt)
            if not orientable and _doubt.get("kind") == "letters" and (_computed := letters_estimate(rsid, risk_allele, str(entry.get("normal_allele") or ""), genotype)):
                _estimate = {**_computed, "reason": _cause_only(refusal)}
                orientable, refusal = True, ""
            if not orientable and _doubt.get("kind") in ("row", "file"):
                _stored = str(entry.get("normal_allele") or "")
                # a row whose own strand nobody has verified (E-179, E-182) is weighed on the row's orientation even where a chip's strand is in doubt too: that is the documented doubt
                _kind = "row" if (curated_row_orientation_unverified(rsid, risk_allele, _stored) or curated_row_strand_unsettled(rsid, risk_allele, _stored)) else _doubt["kind"]
                _estimate = {**strand_estimate(rsid, risk_allele, _stored, genotype, _kind), "reason": _cause_only(refusal)}
                orientable, refusal = True, ""

        # INS/DEL cannot be counted from a raw genotype string.
        #
        # ZERO IS NOT THE SAFE ANSWER HERE. Returning 0 copies made an
        # unassessable locus indistinguishable from a locus assessed and found
        # clear, and the row then rendered as "no risk allele (normal
        # genotype)". The curated database holds twelve INS/DEL rows, five of
        # them high-significance -- CFTR F508del, BRCA2 6174delT, HEXA
        # 1278insTATC, SMPD1 R608del and SMN1 -- so the effect was to assert
        # NON-CARRIAGE of the commonest cystic-fibrosis allele in someone
        # whose locus had never been read. A missing answer is recoverable; a
        # confident wrong one is what sends a reader away from a confirmatory
        # test.
        #
        # These loci are assessable, just not from an allele string: the
        # dosage channel carries them. Until this path consumes that channel
        # it must decline, not answer.
        _is_indel_marker = risk_allele in ("INS", "DEL", "I", "D")
        risk_copies = None if _is_indel_marker else genotype.count(risk_allele)
        if _estimate is not None:
            risk_copies = None      # an estimate is not a count: the expected value rides in `expected_risk_copies` (E-182)
        if _is_indel_marker and orientable:
            _ic = (read_genotypes[rsid]["risk_copies"] if evidence == "reads" and read_genotypes else
                   indel_copies(rsid, risk_allele, genotype, snps_df, str(row.get("source", "chip")) if _has_row else "chip"))
            if _ic is not None:
                risk_copies, _is_indel_marker = _ic, False
            else:
                _not_interpreted = (f"this row names an insertion/deletion that cannot be counted from what is recorded at {rsid} (genotype {genotype or 'not written'}); it is not evidence of "
                                    f"non-carriage; the genotype is shown and not interpreted")
        if not orientable and not _not_interpreted:
            # EVERY OTHER REFUSAL IS SHOWN, NOT HIDDEN (E-182): an indel site the row stores as one letter, an rsID merged into another row, a registry that could not be read.
            _not_interpreted = f"{_cause_only(refusal)}; the genotype is shown and not interpreted"

        # Provenance: distinguish a directly-typed call from a statistically
        # imputed one. When --impute is used, snps_df carries `source`
        # ('chip'/'imputed') and `r2` columns; surface them so imputed matches
        # (which can be many) are never mistaken for measured genotypes.
        source = row.get("source", "chip") if hasattr(row, "get") else "chip"
        r2 = row.get("r2") if hasattr(row, "get") else None
        try:
            r2 = round(float(r2), 2) if r2 is not None and str(r2) != "nan" else None
        except (TypeError, ValueError):
            r2 = None

        if not orientable:
            # Returned, not dropped. Dropping it silently would read as
            # "checked, nothing found" -- a false reassurance about a locus
            # GenomeLens actually cannot interpret. Zero copies so no
            # downstream sum can turn it into an affected call, plus an
            # explicit flag so nothing renders it as a clean negative.
            refused_rows.append({"rsid": rsid, "gene": entry["gene"],
                                 "reason": refusal})
            risk_copies = 0

        results.append(
            {
                "rsid": rsid,
                "gene": entry["gene"],
                "variant_name": entry["name"],
                "category": entry["category"],
                "my_genotype": genotype,
                "risk_allele": risk_allele,
                "risk_copies": risk_copies,
                "significance": entry["significance"],
                "summary": entry["summary"],
                "recommendation": entry["recommendation"],
                "cross_references": entry.get("cross_references", []),
                "chip_coverage_note": entry.get("chip_coverage_note"),
                # P1.1c (2026-11-30): a row whose risk allele the author took from a weaker source carries a flag and a small citation, printed where the row is
                **({"allele_flag": entry["allele_flag"], "allele_citation": entry.get("allele_citation", "")} if entry.get("allele_flag") else {}),
                "source": source if source in ("chip", "imputed") else "chip",
                "evidence": evidence,
                "unresolved": (not orientable) or _is_indel_marker or bool(_not_interpreted),
                "unresolved_reason": (
                    refusal or
                    ("this locus is an insertion/deletion and cannot be "
                     "counted from an allele string; it is not evidence of "
                     "non-carriage" if _is_indel_marker else "")),
                "r2": r2,
            }
        )
        if evidence == "reads" and read_genotypes:
            _rg = read_genotypes[rsid]
            results[-1]["read_call"] = {"label": _rg["label"], "depth": _rg["depth"], "counts": _rg["counts"], "statement": _rg["statement"]}
        if _estimate is not None:
            results[-1].update({"risk_copies_estimated": True, "expected_risk_copies": _estimate["expected_copies"], "strand_estimate": _estimate})
        if _not_interpreted:
            results[-1].update({"not_interpreted": True, "unresolved_reason": _not_interpreted})
        if _note := _identity_note(rsid, entry, _gene_chroms):
            results[-1]["identity_note"] = _note
            log(f"  Curated row flagged: {entry['gene']} {entry['name']} ({rsid}) is not the variant its rsID is")

        if rsid in ("rs429358", "rs7412"):
            apoe_gts[rsid] = genotype

    # APOE is resolved from CANONICAL LOCUS OBSERVATIONS, not from the
    # genotype strings collected above. rs7412 is routinely hom-reference
    # under a gVCF reference block, which carries no genotype string, so the
    # `continue` guard earlier in this loop skips it and `apoe_gts` never
    # receives it. On the WGS benchmark that produced "not determined" for a
    # genome that plainly determines E3/E4, after which three downstream
    # modules independently reconstructed three different answers. The
    # returned object is the single authoritative APOE state -- no consumer
    # may re-derive it. See core/apoe_state.py.
    from core.apoe_state import APOEState, UNRESOLVED, resolve_apoe
    try:
        # NO `registry=` ARGUMENT. This passed `core.snp_registry` here, a module whose records carry no reference base,
        # so a homozygous-alternate chip genotype (E4/E4, E2/E2) was labeled homozygous-reference and reported E3/E3.
        # `resolve_apoe` defaults to the canonical GRCh38 registry, which knows the base.
        apoe_state = resolve_apoe(snps_df)
    except Exception as exc:  # the resolver must never break tier-1 matching
        apoe_state = APOEState(status=UNRESOLVED,
                               reason=f"resolver error: {exc}")
    log(
        f"  Matched {len(results)} variants | "
        f"APOE: {apoe_state.genotype or 'not determined'}"
        + (f" [{apoe_state.reason}]"
           if not apoe_state.determined and apoe_state.reason else "")
    )
    if _dropped_states:
        # Reported rather than merely counted. A curated locus that reached
        # the resolver and produced nothing is a gap in this table, and a gap
        # nobody can see is indistinguishable from a database that never held
        # the entry.
        log("  Curated loci that resolved to no usable call: "
            + ", ".join(f"{n}x {state}"
                        for state, n in sorted(_dropped_states.items())))
    return results, apoe_state
