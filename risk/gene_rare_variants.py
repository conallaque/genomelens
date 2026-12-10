# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Rare variants inside the Neurodevelopment section's genes (D28, 2026-11-26): listed one by one, research only, never added up.

THE PROJECT'S REQUEST (2026-11-26, "include"). The section counted the variants a whole-genome file carries in each of its genes ("Calls: 357 variants in the gene" for FOXP2 on public NA12878) but judged them only against ClinVar and
the GWAS Catalog. This lists, per gene, every rare variant the file carries there (gnomAD frequency under 1%, or not seen in gnomAD), each with its consequence on the protein, its gnomAD frequency, the predictor scores the program
holds and its ClinVar status. The project's rule for the section holds: nothing is added up (no gene total, no count of rare variants, no IQ conversion), no tier, no price. The list is an inventory a reader can take to a counselor.

WHAT IS REUSED. `risk/novel_variants.py` supplies the predictor tables (its registry, which refuses a table keyed on the other build and a non-commercial one in a commercial-safe run) and `frequency_for`, which says whether a variant is
rare, common, not seen or unresolved and never calls an unlooked-up variant rare. `risk/gene_detection/transcript.py` supplies the consequence: HGVS c. and p. names, the Sequence Ontology term and the exon or intron, from a single
MANE Select transcript per gene (`data/intelligence_transcripts/`, built by that module's own builder, which checks each model against Ensembl and compares the annotator with ClinVar's own names, see `data/PROVENANCE.md`). `risk/clinical_variants.py`
supplies the allele matching. Nothing here scores a variant by a rule of its own.

WHAT IS NEW. The novel-variant screen keeps only a variant a predictor flags; this keeps every rare variant and shows its scores, flagged or not. A predictor's class is put in words that say what the model measures (the protein's
function) and never in the model's own vocabulary for a disease.

BUILDS. The frequency table, the score tables and the gene models are GRCh38. A GRCh37 file (the user's own are) has each allele moved to GRCh38 first by `risk/grch37_lift.py` (a stretch of the UCSC chain that maps one to one, and a check of the
reference bases against the GRCh38 genome), is looked up and named there, and is shown with its own coordinates; an allele that cannot be placed is left out, never looked up at a guess. The move was checked against ClinVar's own two assemblies
(`data/intelligence_transcripts/lift_validation.json`).

WHAT IT DOES NOT SAY. A rare variant is not a finding, and most are harmless. The predictors estimate harm to a protein, not a disease or a trait; a negative here is not clearance. An insertion or deletion is matched to gnomAD by its exact
written form, and one written differently could be listed as not seen. A gene's transcript model is one transcript: a variant inside another transcript's exon is read as outside. Two genes of the section have no transcript model:
HLA-DRB1 (read in the HLA section, `NOT_SCANNED`) and SHANK3, whose clinical transcript lies on a patch of chromosome 22 that variant files are not aligned to (`NO_PROTEIN_NAMES`): its variants are listed with their frequency, scores and
ClinVar status, and their effect on the protein is not named.
"""
from __future__ import annotations

import functools
import json
import re
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

from risk import novel_variants as NV
from risk.clinical_variants import norm_key
from risk.gene_detection.transcript import SEVERITY, GeneModel

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data" / "intelligence_transcripts"
MODEL_PATH = DATA / "transcripts.json"

#: genes of the section this scan does not annotate, with the reason the page gives
NOT_SCANNED = {"HLA-DRB1": "its variants are read in the HLA section, because short reads map poorly in this region"}

#: genes whose variants are listed but not named on the protein, with the clause the page gives as the reason. SHANK3's MANE Select transcript (ENST00000710353.1, NM_001372044.2, 1,806 residues) lies on the fix patch
#: HG1311_HG2539_PATCH, which variant files are not aligned to, and the transcript on chromosome 22 itself (ENST00000692848.2) encodes 1,792 residues, so a name built from it could be wrong after the point where they differ.
#: Ensembl REST checked 2026-11-26. AlphaMissense's protein change is not used as a stand-in, because its numbering is its own transcript's.
NO_PROTEIN_NAMES = {"SHANK3": "the gene's clinical transcript (MANE Select, 1,806 residues) lies on a patch of chromosome 22 that variant files are not aligned to, and the version of the gene on chromosome 22 itself "
                              "encodes a protein 14 residues shorter, so a name built from it could be wrong"}

#: the tables this scan uses, in the order the page names them: the frequency table first, then the predictors
TABLE_ORDER = ("gnomAD", "AlphaMissense", "REVEL", "SpliceAI")
_AA3 = {"A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys", "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
        "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro", "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val"}

#: a predictor's class in words that say what it measures
ALPHAMISSENSE_WORDS = {"likely_pathogenic": "predicted to damage the protein", "ambiguous": "predicted uncertain", "likely_benign": "predicted to be tolerated"}
_PROTEIN_ALTERING = frozenset({"splice_acceptor_variant", "splice_donor_variant", "start_lost", "frameshift_variant", "stop_gained", "stop_lost", "inframe_insertion",
                               "inframe_deletion", "protein_altering_variant", "missense_variant"})
_RANK = {term: i for i, term in enumerate(SEVERITY)}

NOT_A_FINDING = ("These are rare variants this file carries in the gene, listed for a reader to take to a counselor. A rare variant is not a finding, and most are harmless. The scores estimate harm to a protein, not a disease or a trait, "
                 "and a gene with no rare variant listed is not cleared.")


@functools.lru_cache(maxsize=1)
def load_models() -> dict[str, GeneModel]:
    """The section's genes that have a transcript model, from the vendored file. Empty when the file does not exist."""
    if not MODEL_PATH.exists():
        return {}
    return {g: GeneModel(d) for g, d in json.loads(MODEL_PATH.read_text(encoding="utf-8"))["genes"].items()}


def resolve_tables(build: str, commercial_safe: bool = False) -> dict[str, Any]:
    """The predictor tables this build can use, by the novel-variant registry's own rules: {name: Predictor} for gnomAD, AlphaMissense, REVEL and SpliceAI, the names it refused and why, and the names not installed."""
    out: dict[str, Any] = {"tables": {}, "refused": [], "refused_tables": [], "not_installed": []}
    if not NV._HAVE_PYSAM:
        out["refused"].append("pysam is not installed")
        return out
    for p in sorted((p for p in NV._registry() if p.name in TABLE_ORDER), key=lambda p: TABLE_ORDER.index(p.name)):
        if commercial_safe and not p.commercial_ok:
            out["refused"].append(f"{p.name}: not licensed for commercial use")
            out["refused_tables"].append({"name": p.name, "why": "it is not licensed for commercial use"})
            continue
        pdir = NV.REFERENCE_DIR / p.subdir
        if not (pdir.is_dir() and any(pdir.glob(p.glob))):
            out["not_installed"].append(p.name)
            continue
        if p.resolve(build):
            out["tables"][p.name] = p
        elif p.reject_reason:
            out["refused"].append(p.reject_reason)
            out["refused_tables"].append({"name": p.name, "why": _refusal_clause(p.reject_reason)})
    return out


_BUILD_NAME = {"grch37": "GRCh37", "grch38": "GRCh38"}
#: an allele is a sequence change only when its reference and alternate are bases: a spanning-deletion marker (*), a symbolic allele (<DEL>), a breakend or an N is not one, matches nothing in gnomAD, and would read as "not seen"
_BASES = re.compile(r"[ACGTacgt]+")
#: the build of the vendored transcript models (`data/intelligence_transcripts/transcripts.json` says GRCh38). A model names a variant by the position it is given, so a GRCh37 position read against these windows would be
#: named wrongly and with confidence (FOXP2's GRCh37 and GRCh38 spans overlap from 114.08 to 114.33 Mb): a file on another build is refused whatever tables are installed, and installing tables is not the remedy.
MODELS_BUILD = "grch38"


def _refusal_clause(reason: str) -> str:
    """The registry's reason for refusing a table, as a short clause for the page."""
    m = re.search(r"keyed on (\S+) but the input genome is (\S+?);", reason)
    if m:
        return f"its table on disk is for {'/'.join(_BUILD_NAME.get(b, b) for b in m.group(1).split('/'))} and this file is {_BUILD_NAME.get(m.group(2), m.group(2))}"
    return reason


def _why_no_frequency_table(t: Mapping[str, Any], build: str) -> str:
    """The reason there is no gnomAD table for this build, as a clause: the table on disk is for the other build (and how to install one), or none is installed, or it was refused for another reason."""
    for r in t["refused"]:
        m = re.match(r"gnomAD table on disk is keyed on (\S+) but", r)
        if m:
            other = "/".join(_BUILD_NAME.get(b, b) for b in m.group(1).split("/"))
            return f"the table on disk is for {other} and this list reads {_BUILD_NAME[build]} tables; `python setup.py --predictors --build {build}` installs one for {_BUILD_NAME[build]}"
    return "; ".join(t["refused"]) or "no gnomAD table is installed"


def _clinvar_status(clinvar_result: Mapping[str, Any] | None) -> dict[tuple, str]:
    """{normalized allele: how ClinVar lists it}, from the ClinVar screen's own result: its findings and its uncertain and conflicting watchlist."""
    out: dict[tuple, str] = {}
    cv = clinvar_result or {}
    for f in cv.get("findings") or []:
        out[norm_key(f["chrom"], f["pos"], f["ref"], f["alt"])] = str(f.get("significance") or "disease-causing").lower()
    for w in (cv.get("watchlist") or {}).get("items") or []:
        if all(k in w for k in ("chrom", "pos", "ref", "alt")):
            out.setdefault(norm_key(w["chrom"], w["pos"], w["ref"], w["alt"]), "uncertain" if w.get("kind") == "U" else "conflicting")
    return out


#: what a variant the ClinVar screen did not match is called, by how much of ClinVar the screen covered
_NOT_MATCHED = {"full": "not listed", "no_watch": "not listed as disease-causing", "none": "not checked"}


def _clinvar_coverage(clinvar_result: Mapping[str, Any] | None) -> str:
    """How much of ClinVar the ClinVar screen's result covers: "full" (disease-causing, uncertain and conflicting), "no_watch" (the table of uncertain and conflicting records is not installed, so only disease-causing
    ones were looked for) or "none" (no result, a screen that could not run, or the two-record sample subset). Nothing is said to be absent from ClinVar unless the screen could have found it."""
    cv = clinvar_result
    if not cv or not cv.get("available", True) or cv.get("clinvar_subset_only"):
        return "none"
    wl = cv.get("watchlist")
    return "full" if isinstance(wl, Mapping) and wl.get("available", True) else "no_watch"


def _alphamissense(tables: Mapping[str, Any], chrom: str, pos: int, ref: str, alt: str) -> dict[str, Any] | None:
    """AlphaMissense's best row for this substitution: the score, its class in words, the protein change and the transcript it was scored on."""
    p = tables.get("AlphaMissense")
    if p is None or getattr(p, "_tabix", None) is None:
        return None
    best: list[str] | None = None
    for c in NV._fetch(p._tabix, chrom, pos):
        if len(c) >= 10 and c[2].upper() == ref and c[3].upper() == alt:
            try:
                if best is None or float(c[8]) > float(best[8]):
                    best = c
            except ValueError:
                continue
    if best is None:
        return None
    return {"score": float(best[8]), "words": ALPHAMISSENSE_WORDS.get(NV.canonical_am_class(best[9]), "not classified"), "protein_change": best[7], "transcript": best[6]}


def _hgvs_p(protein_variant: str) -> str:
    """AlphaMissense's one-letter protein change ("R5G") in the three-letter form the transcript model writes ("p.Arg5Gly"), so one list never mixes the two."""
    m = re.fullmatch(r"([A-Z])(\d+)([A-Z])", protein_variant or "")
    return f"p.{_AA3[m[1]]}{m[2]}{_AA3[m[3]]}" if m and m[1] in _AA3 and m[3] in _AA3 else f"p.{protein_variant}"


def _sort_key(row: Mapping[str, Any]) -> tuple:
    term = (row.get("consequence") or {}).get("term") or ""
    return (_RANK.get(term, len(_RANK)), row["pos"], row["alt"])


def _norm_contig(c: Any) -> str:
    c = str(c)
    return c[3:] if c.lower().startswith("chr") else c


def _row(gene: str, model: GeneModel | None, a: Mapping[str, Any], freq: Any, tables: Mapping[str, Any], clinvar: Mapping[tuple, str], not_matched: str = "not listed",
         q: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """One rare variant. `a` is the allele as the file writes it: it is what the row shows and what ClinVar's status is keyed on. `q` is where the tables and the gene models are read: the same allele for a GRCh38 file, the allele moved to
    GRCh38 for a GRCh37 file (then the row also carries it under "grch38")."""
    chrom, pos, ref, alt = _norm_contig(a["chrom"]), int(a["pos"]), a["ref"].upper(), a["alt"].upper()
    qc, qp, qr, qa = (_norm_contig(q["chrom"]), int(q["pos"]), q["ref"].upper(), q["alt"].upper()) if q is not None else (chrom, pos, ref, alt)
    snv = len(qr) == 1 and len(qa) == 1
    row: dict[str, Any] = {
        "gene": gene, "chrom": str(chrom), "pos": pos, "ref": ref, "alt": alt, "zygosity": a.get("zygosity", "unknown"),
        # an insertion, deletion or multi-base change that the table has no record of is weak evidence of rarity: measured on 21 public genomes, 53% of the listed indels had no record and a third of the distinct ones
        # were carried by 3 or more of 19 unrelated people (a single-base change: 9% and 4%); left-alignment against the genome resolved none of them
        "gnomad": {"state": freq.state, "af": freq.af, "label": NV.FREQUENCY_LABEL[freq.state], "weak_absence": freq.state == NV.ABSENT_FROM_GNOMAD and not snv},
        "consequence": None, "alphamissense": None, "revel": None, "spliceai": None,
        "clinvar": clinvar.get(norm_key(chrom, pos, ref, alt)) or not_matched,
    }
    if q is not None:
        row["grch38"] = {"chrom": qc, "pos": qp, "ref": qr, "alt": qa}
    named = gene not in NO_PROTEIN_NAMES
    if model is not None and named:
        ann = model.annotate(qp, qr, qa)
        if ann is not None and ann.ref_check != "mismatch":          # a REF that disagrees with the vendored sequence means wrong coordinates: name nothing
            row["consequence"] = {"term": ann.consequence, "type": ann.variant_type, "hgvs_c": ann.hgvs_c, "hgvs_p": ann.hgvs_p, "location": ann.location, "splice_region": ann.splice_region}
    if snv:
        am = _alphamissense(tables, qc, qp, qr, qa)
        row["alphamissense"] = am
        if "REVEL" in tables:
            row["revel"] = tables["REVEL"].lookup(qc, qp, qr, qa)
        if "SpliceAI" in tables:
            row["spliceai"] = tables["SpliceAI"].lookup(qc, qp, qr, qa)
        if row["consequence"] is None and am is not None and named:
            # a gene without a transcript model: the substitution is still named by the protein table that scored it
            row["consequence"] = {"term": "missense_variant", "type": "missense", "hgvs_c": "", "hgvs_p": _hgvs_p(am["protein_change"]), "location": "", "splice_region": False}
    return row


def scan(alleles: Mapping[str, Sequence[Mapping[str, Any]]], build: str, *, clinvar_result: Mapping[str, Any] | None = None,
         commercial_safe: bool = False, models: Mapping[str, GeneModel] | None = None, fasta: Path | str | None = None, lift: Any = None) -> dict[str, Any]:
    """Every rare variant among `alleles` ({gene: [{chrom, pos, ref, alt, zygosity}]}, the alleles the file carries inside each gene's span).

    The frequency table, the score tables and the gene models are GRCh38. A GRCh37 file's alleles are moved to GRCh38 first (`risk/grch37_lift.py`: only through a stretch of the UCSC chain that maps one to one, and only where the GRCh38 reference
    genome holds the allele's reference bases), looked up there, and shown with the file's own coordinates; an allele that cannot be moved is not listed (`left_out` says how many and why, and the page does not print it). `fasta` and `lift` replace the installed
    GRCh38 genome and the vendored lift table (tests).

    Returns {available, reason?, build, tables: [...], not_installed: [...], refused: [...], genes: {gene: {scanned, reason?, rare: [row]}}}. Without a gnomAD table for the file's build no rarity statement is made, so nothing is scanned.
    A variant whose frequency could not be established is not listed as rare."""
    if build not in _BUILD_NAME:
        return {"available": False, "reason": "the file's build is not known, and a frequency is looked up only against the build the file is on", "build": build, "refused": [], "not_installed": []}
    alleles = {g: [a for a in items if _BASES.fullmatch(str(a["ref"])) and _BASES.fullmatch(str(a["alt"]))] for g, items in alleles.items()}
    work: Mapping[str, Sequence[Mapping[str, Any]]] = alleles
    left_out: dict[str, int] | None = None
    lifted_from: str | None = None
    if build != MODELS_BUILD:
        # the tables and the gene models are for MODELS_BUILD, and a position of another build named against them would be wrong with confidence (E-265): move each allele there first
        from risk import grch37_lift
        if lift is None and not grch37_lift.table_available():
            return {"available": False, "build": build, "refused": [], "not_installed": [],
                    "reason": (f"this file is {_BUILD_NAME[build]}, and the table that moves its positions to {_BUILD_NAME[MODELS_BUILD]} is not in this build "
                               f"(it is derived from a UCSC chain file whose terms allow non-commercial use only, so a commercial build leaves it out)")}
        fasta_path = Path(fasta) if fasta else NV.REFERENCE_DIR / "genome" / "GRCh38.fa"
        if not NV._HAVE_PYSAM or not fasta_path.is_file() or not Path(str(fasta_path) + ".fai").is_file():
            return {"available": False, "build": build, "refused": [], "not_installed": [],
                    "reason": (f"this file is {_BUILD_NAME[build]}, its positions are moved to {_BUILD_NAME[MODELS_BUILD]} and checked against the {_BUILD_NAME[MODELS_BUILD]} reference genome before anything is looked up, "
                               f"and that genome is not installed (`python setup.py` installs it)")}
        work, counts = grch37_lift.lift_alleles(alleles, fasta_path, lift)
        left_out = {k: v for k, v in counts.items() if k != "moved"}
        lifted_from = build
    t = resolve_tables(MODELS_BUILD, commercial_safe)
    if "gnomAD" not in t["tables"]:
        return {"available": False, "reason": f"no frequency table is available for this build ({_why_no_frequency_table(t, MODELS_BUILD)})", "build": build, "refused": t["refused"], "not_installed": t["not_installed"]}
    models = load_models() if models is None else models
    clinvar = _clinvar_status(clinvar_result)
    coverage = _clinvar_coverage(clinvar_result)
    gnomad = t["tables"]["gnomAD"]
    genes: dict[str, Any] = {}
    for gene, items in work.items():
        if gene in NOT_SCANNED:
            genes[gene] = {"scanned": False, "reason": NOT_SCANNED[gene], "rare": []}
            continue
        rare = []
        for a in items:
            q = a.get("grch38")                    # where a moved allele is read; a GRCh38 file's allele is read where it is
            look = q if q is not None else a
            freq = NV.frequency_for(gnomad, look["chrom"], int(look["pos"]), look["ref"], look["alt"])
            if freq.may_be_called_rare:
                rare.append(_row(gene, models.get(gene), a, freq, t["tables"], clinvar, _NOT_MATCHED[coverage], q))
        genes[gene] = {"scanned": True, "rare": sorted(rare, key=_sort_key), "model": gene in models and gene not in NO_PROTEIN_NAMES}
        if gene in NO_PROTEIN_NAMES:
            genes[gene]["note"] = NO_PROTEIN_NAMES[gene]
    return {"available": True, "build": build, "tables": [{"name": n, "license": p.license, "table_build": p.build} for n, p in t["tables"].items()],
            "not_installed": t["not_installed"], "refused": t["refused"], "refused_tables": t["refused_tables"], "clinvar_coverage": coverage, "lifted_from": lifted_from, "left_out": left_out, "genes": genes}


def changes_the_protein(row: Mapping[str, Any]) -> bool:
    """Whether the row's consequence is one that changes the protein or its splicing."""
    return ((row.get("consequence") or {}).get("term") or "") in _PROTEIN_ALTERING
