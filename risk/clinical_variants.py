# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Clinical Variants — Phase 2 rare/pathogenic-variant interpretation (WGS/VCF)
============================================================================

The sequencing-grade payoff a chip structurally can't reach: screen a
whole-genome/exome VCF against **ClinVar** for known Pathogenic / Likely-
pathogenic (P/LP) variants, classify them (ACMG secondary finding / carrier /
possibly-affected), grade confidence by ClinVar review stars, and hand the
result to the local AI layer.

This module is deliberately conservative — a false "you're clear" is the worst
possible output, so every design choice favors honesty over reassurance.

Data
----
ClinVar is distilled once (``setup.py --clinvar`` → ``distill_clinvar_vcf``) into
a compact table keyed by a **normalized** ``chrom:pos:ref:alt`` so the same
variant represented differently in ClinVar vs the user VCF still matches. The
engine loads that table (fast dict) and streams the user VCF against it. If the
table isn't present, the module degrades gracefully.

Correctness decisions (each from review):
  * **inheritance-unknown is first-class.** We only assert carrier-vs-affected
    where a small, unambiguous curated ACMG-gene inheritance map applies;
    otherwise the finding is labeled "inheritance not determined."
  * **zygosity is resolved against the matched ALT index**, not generically —
    a ``1/2`` multi-allelic sample is heterozygous for whichever ALT matched.
  * **per-gene compound-het pass:** two distinct P/LP variants in one recessive
    gene → flagged *possible* compound heterozygote (phase unknown without
    parents) — the difference between "carrier" and "possibly affected".
  * **indel normalization:** both sides are trimmed to a canonical key so
    anchor-base/left-alignment differences don't cause false negatives; indel
    sensitivity is still reduced and the report says so.
  * **negative result ≠ clear:** an empty findings list always carries an
    explicit statement of what was and wasn't screened.

Educational screening, NOT a clinical diagnostic test.
"""

from __future__ import annotations

import gzip
import pathlib
import re
import zlib
from pathlib import Path
from typing import TYPE_CHECKING

from core.variant_norm import bare_chrom
from risk import acmg_sf as _acmg_sf
from risk import inheritance_modes as _inh

if TYPE_CHECKING:
    from risk.contracts import ClinicalVariantsResult

# .parent.parent: moved into the risk package, but reference/ stays at the
# repository root. Left at .parent these resolve inside risk/ and every
# consumer degrades quietly on a missing directory — so nothing raises
# and the screen silently reports no findings.
from core.paths import reference_dir

SCRIPT_DIR = Path(__file__).parent.parent
CLINVAR_DIR = reference_dir() / "clinvar"   # under GENOMELENS_HOME (core/paths.py), this checkout unless set

# ── ClinVar review status → star rating (verified against real ClinVar data) ──
_STAR = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "no_assertion_criteria_provided": 0,
    "no_classification_provided": 0,
    "no_classifications_from_unflagged_records": 0,
}


def revstat_to_stars(revstat: str) -> int:
    return _STAR.get((revstat or "").strip(), 0)


def is_pathogenic_sig(sig: str) -> bool:
    """True for Pathogenic / Likely_pathogenic (and the combined call), while
    excluding Conflicting / Benign / Uncertain."""
    s = (sig or "").strip()
    if not s or "Conflicting" in s or "Benign" in s or "Uncertain" in s:
        return False
    return (s in ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic")
            or s.startswith("Pathogenic") or s.startswith("Likely_pathogenic"))


def is_uncertain_sig(sig: str) -> bool:
    return "Uncertain_significance" in (sig or "")


# ── ACMG SF: each listed gene's inheritance, from the list itself ─────────────
# The screen's gene map IS ACMG SF v3.3: its 84 genes, each with the inheritance Table 1 gives it (risk/acmg_sf.py records the source).
# "SD" (LDLR, semidominant) is placed with the dominant genes, as it always was. Until 2026-11-23 this was a hand-kept map of 48 genes that
# lacked 38 genes of the list and carried CDH1 and EPCAM, which the list does not. A gene that is in no table here is never guessed:
# its inheritance is not determined.
_ACMG_SF_INHERITANCE: dict[str, str] = {g: ("AD" if code == "SD" else code) for g, code in _acmg_sf.INHERITANCE.items()}

#: X-linked genes outside the ACMG list that this tool classifies (and ABCD1, below). Each entry
#: names the condition and states what a heterozygous FEMALE is, because it
#: differs by gene: the Alport nomenclature consensus (Kashtan et al., Kidney
#: Int 2018) classes a woman with a heterozygous COL4A5 variant as having
#: X-linked Alport syndrome of variable severity, not as a carrier, while a
#: BTK heterozygote is generally unaffected. Before this table a P/LP variant
#: in either gene fell to "inheritance not determined" and the sex the caller
#: measured was never read. Add a gene only with a source for its inheritance
#: and for its female reading. ABCD1 is the one gene here that IS on the ACMG SF list: the list reports it for hemizygous or homozygous
#: variants and for two heterozygous ones, but not for a single heterozygous variant, so its entry gives the reading of that woman.
_XLINKED_GENES: dict[str, dict[str, str]] = {
    "ABCD1": {
        "condition": "X-linked adrenoleukodystrophy",
        "female_het": ("a heterozygous woman can be without symptoms or develop adrenomyeloneuropathy, which has no treatment that changes "
                       "its course; the ACMG SF list does not report a single heterozygous ABCD1 variant"),
    },
    "COL4A5": {
        "condition": "X-linked Alport syndrome",
        "female_het": ("X-linked Alport syndrome of variable severity: a "
                       "heterozygous woman is not merely a carrier, and her "
                       "kidney risk depends on X-inactivation and the variant"),
    },
    "BTK": {
        "condition": "X-linked agammaglobulinemia",
        "female_het": ("a carrier: heterozygous women are generally "
                       "unaffected, and each son has a 50% chance of "
                       "inheriting the variant"),
    },
}

# Broad set of well-known recessive carrier genes (for carrier framing).
_RECESSIVE_CARRIER_GENES = {
    "CFTR", "HBB", "HBA1", "HBA2", "HEXA", "GBA", "SMN1", "PAH", "GALT",
    "MUTYH", "ATP7B", "MCOLN1", "ASPA", "BCKDHB", "CLRN1", "FANCC", "IKBKAP",
    "DHDDS", "SMPD1", "GAA", "MEFV", "SERPINA1",
    # Current HGNC symbols. ClinVar names these genes GBA1 and ELP1, so the retired GBA and IKBKAP above never matched a
    # ClinVar row, and Gaucher and familial dysautonomia carriers were reported as inheritance unknown. The retired names
    # stay for inputs that still use them.
    "GBA1", "ELP1",
    # Surfactant dysfunction; disease is biallelic (Wambach 2014, PMID 24871971) and the gene is on the recessive panel
    # behind data/econ/carrier_frequency_gnomad4.json.
    "ABCA3",
    # brittle cornea syndrome 1 and 2 (2026-10-13): autosomal recessive, GenCC Definitive/Strong (ZNF469 OMIM:229200, PRDM5 OMIM:614170;
    # Abu 2008, PMID 18452888; Burkitt Wright 2011, PMID 21664999). Their only dominant GenCC claims (aortic disorder; PRDM5 Axenfeld-Rieger)
    # are single-submitter Limited, so one copy reads as a carrier (docs/research/keratoconus/kc_inputs.json, bcs_* entries)
    "ZNF469", "PRDM5",
    # recessive disorders with corneal ectasia (2026-10-13; owner: "add inheritance modes for those genes"; GenCC Definitive):
    # Ehlers-Danlos syndrome due to tenascin-X deficiency (TNXB), Leber congenital amaurosis 4 (AIPL1), osteogenesis imperfecta 15 (WNT1)
    "TNXB", "AIPL1", "WNT1",
    # added 2026-11-28 (the Genetics in Medicine issue of 2023, volume 25): EIF2AK4, pulmonary veno-occlusive disease, recessive, ClinGen Definitive
    # (Welch, Genet Med 2023, Table 3, PMID 37422716); TARS2, combined oxidative phosphorylation deficiency 21, recessive, 18 new cases from 15 families,
    # no carrier frequency reported (Accogli, Genet Med 2023, PMID 37454282), so a single P/LP call reads as a carrier and TARS2 is not on the gnomAD panel
    "EIF2AK4", "TARS2",
}

# PEX14 IS DELIBERATELY IN NEITHER SET ABOVE OR _DUAL_MODE BELOW (R3, 2026-11-28; Waterham, Genet Med 2023, PMID 37493040). Zellweger spectrum
# disorder is recessive across at least 13 PEX genes, but two unrelated patients with a MILD form carried a de novo heterozygous splice variant of PEX14
# (NM_004565.2 c.585+1G>T and c.585G>A: intron retention and a frameshift, p.A196Lfs*34 and p.A196Vfs*34; the shortened protein is stable, and the
# mechanism is dominant-negative through increased breakdown of peroxisomes; both variants are absent from gnomAD, ExAC and ClinVar). A single
# heterozygous PEX14 truncation at c.585 that escapes mRNA decay may therefore be dominant, not a carrier state. Two cases are about Limited-level
# evidence, and `_DUAL_MODE` requires GenCC Strong, so PEX14 stays unclassified: a single P/LP call reads "inheritance not determined". If the PEX
# genes are ever framed as carrier genes, this note is why PEX14 would need a variant-specific exception.

#: genes left unclassified on purpose, which ClinGen's gene-level mode must not override (PEX14: see the note above)
_DELIBERATELY_UNCLASSIFIED = frozenset({"PEX14"})

#: non-ACMG genes with one well-supported dominant mode (GenCC Definitive, 2026-10-13): reported as dominant_risk, never as ACMG secondary
#: findings. EDICT syndrome (MIR184), classical Ehlers-Danlos syndrome (COL5A1, COL5A2), COL1A1 osteogenesis imperfecta / Ehlers-Danlos
#: (docs/research/keratoconus/gene_analysis.md)
_CURATED_DOMINANT = frozenset({"MIR184", "COL5A1", "COL5A2", "COL1A1",
                               # POT1 tumor predisposition (R3, 2026-11-28): a dominant gene at RESEARCH tier, see _RESEARCH_TIER_NOTES
                               "POT1",
                               # on the engine's earlier ACMG map, not on ACMG SF v3.3: still dominant genes (hereditary diffuse gastric
                               # cancer; Lynch syndrome through EPCAM deletions), so they are reported as dominant_risk, never dropped
                               "CDH1", "EPCAM"})

#: genes reported at RESEARCH tier: the finding is shown with what is known, and with no value. POT1 (Herrera-Mullar et al., Genet Med 2023;25:100937, PMID 37466057, Table 1
#: and p. 3): 227 people with a POT1 pathogenic variant against 13,315 people whose multigene panel was negative, all from one laboratory. The figures are the paper's own
#: printed ones; its text says the odds ratios "do not reflect increased risk compared with the general population", so they are panel-cohort odds ratios and NOT penetrance.
#: ClinGen has no validity level for POT1 in the sources held here and no management guideline exists, so the finding is unpriced.
_RESEARCH_TIER_NOTES = {
    "POT1": (" Research tier: no ClinGen validity level and no consensus management guideline for POT1, so no value is assigned (unpriced). "
             "In 227 people with a POT1 pathogenic variant, compared with 13,315 people whose multigene panel was negative (one laboratory, tested for suspected "
             "hereditary cancer), melanoma was more common (13.22% against 2.12%; odds ratio 7.03, 95% CI 4.70-10.50), as was sarcoma (3.52% against 0.55%; odds ratio 6.62, "
             "95% CI 3.15-13.89), with weaker signals for kidney cancer (odds ratio 2.24, 1.13-4.41) and, in men, prostate cancer (odds ratio 2.4, 1.14-5.06). These are "
             "panel-cohort odds ratios, not penetrance or lifetime risk. Source: Herrera-Mullar, Genet Med 2023, Table 1, PMID 37466057."),
}

#: recessive genes that ALSO carry a well-supported single-copy disorder (GenCC Strong), so one copy is not "typically unaffected":
#: two copies read as affected-consistent as for any recessive gene; one copy reads as a dominant-gene risk naming the single-copy disorder
_DUAL_MODE = {
    "AIPL1": "a semidominant AIPL1-related retinopathy (GenCC Strong); the recessive disorder is Leber congenital amaurosis 4",
    "WNT1": "idiopathic juvenile osteoporosis, autosomal dominant (GenCC Strong); the recessive disorder is osteogenesis imperfecta 15",
}

#: genes whose 0-star P/LP calls are listed (not reported as findings) so the keratoconus assessment can say what was seen and why it is
#: not a risk: ClinVar labels several of their variants "Keratoconus" without assertion criteria (econ/keratoconus_wgs.py RARE_GENES)
#: ...and only when the ClinVar condition itself is corneal: a 0-star SOD1 (ALS) or COL4A1 call in the same genes stays unlisted, as the
#: 1-star floor intends
_CORNEA_LABEL = re.compile(r"keratoconus|brittle[ _]cornea|EDICT", re.I)
_ZERO_STAR_NOTED_GENES = frozenset({"VSX1", "DOCK9", "MIR184", "ZNF469", "PRDM5", "COL5A1", "COL5A2", "COL4A1", "COL2A1", "TNXB", "TGFBI",
                                    "SOD1", "LOX", "ZEB1", "TUBA3D", "ALDH3A1", "AIPL1", "COL1A1", "WNT1"})


# ── key normalization (SNV = identity; indels → canonical trimmed key) ────────

_norm_chrom = bare_chrom  # one chromosome normalizer: `core.variant_norm.bare_chrom` (chr7 -> 7, chrM -> MT)


def norm_key(chrom: str, pos: int, ref: str, alt: str) -> tuple[str, int, str, str]:
    """Canonical (chrom, pos, ref, alt). Trims shared suffix then shared prefix
    (advancing pos) so ``AG>A`` at 100 and ``G>`` representations collapse to the
    same key on both the ClinVar and user sides."""
    chrom = _norm_chrom(chrom)
    ref, alt = ref.upper(), alt.upper()
    # trim shared suffix
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    # trim shared prefix
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return (chrom, int(pos), ref, alt)


# ── distiller (called by setup.py --clinvar) ──────────────────────────────────

def _parse_info(info: str) -> dict[str, str]:
    out = {}
    for kv in info.split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            out[k] = v
    return out


def is_conflicting_sig(sig: str) -> bool:
    """ClinVar's 'Conflicting_classifications_of_pathogenicity' (and the older 'Conflicting_interpretations_...')."""
    return "Conflicting" in (sig or "")


WATCH_HEADER = "chrom\tpos\tref\talt\tkind\tstars\tgene\n"


def distill_clinvar_vcf(in_path: str, out_path: str, log=print, watch_path: str | None = None,
                        stats: dict | None = None, acmg_genes=None, hgvs_path: str | None = None) -> int:
    """Stream a ClinVar VCF and write a compact P/LP (+ VUS-in-ACMG) table.
    Returns the number of rows written.

    `watch_path` (2026-10-19, risk/variant_watch.py): in the SAME pass, also write the WATCH table -- every uncertain-significance and
    conflicting record not already in the main table (so VUS in the ACMG genes stay where they were), seven columns, no condition text.
    It is a second file so that no existing reader of the main table sees a changed row; `stats` receives its row count.

    `acmg_genes` names the genes whose uncertain variants stay in the main table: the ACMG SF v3.3 list unless a caller gives another (a table
    distilled before v3.3 held the earlier 48-gene map's).

    `hgvs_path` (ledger E-409, 2026-11-26): ClinVar's `hgvs4variation.txt.gz`. Where ClinVar lists several genes for a variant the first listed used to win, and a variant of one gene was counted and shown
    as another's; with the file, the `gene` column is the listed gene the variant's own transcript names put it on (`risk/clinvar_gene_attribution.py`: a variant leaves the first listed gene only for a gene with a
    protein change or a canonical splice site), and three columns appended last keep the rest: `genes` (every listed gene, only when more than one), `tx_genes` (the listed genes with that evidence, only when it
    decided it) and `ev_genes` (every listed gene with ANY coding expression; E-419: a variant kept on the first listed gene because it is the only one with any is "only_coding_gene", not a question). Without the file the first listed gene is kept as before, every listed gene is still written to `genes`, and `stats["gene_attribution"]` says "listed_first_only". A file that cannot be read raises
    (`HgvsFormatError`, OSError, EOFError, zlib.error) BEFORE any output is written, so the caller decides what to do and no table is half written; the weekly job keeps last week's tables (ledger E-416)."""
    from risk import clinvar_gene_attribution as _attr
    acmg_genes = set(_ACMG_SF_INHERITANCE if acmg_genes is None else acmg_genes)
    opener = gzip.open if str(in_path).lower().endswith((".gz", ".bgz")) else open
    evidence = None
    if hgvs_path:
        with opener(in_path, "rt", errors="ignore") as _f:
            _multi = _attr.multi_gene_variation_ids(_f)
        evidence = _attr.load_gene_evidence(hgvs_path, _multi)
        if log:
            _deciding = sum(1 for _g in evidence.values() if any(_e.strength >= _attr.MOVES_ON for _e in _g.values()))
            log(f"    {len(_multi):,} records (of every classification) list more than one gene; {_deciding:,} of them have a gene with a protein change or a canonical splice site to decide by")
    n_multi = n_changed = n_unresolved = n_acmg_uncertain = n_only_coding = 0
    n = 0
    n_watch = 0
    watch_out = gzip.open(watch_path, "wt") if watch_path else None
    if watch_out is not None:
        watch_out.write(WATCH_HEADER)
    with opener(in_path, "rt", errors="ignore") as f, \
         gzip.open(out_path, "wt") as out:
        # mc (appended last, 2026-10-09): ClinVar's molecular consequences, Sequence Ontology names
        # ("missense_variant,nonsense"); readers that index the first ten columns are unchanged
        # genes and tx_genes (appended last, 2026-11-26, E-409): every listed gene, and the listed genes the variant's coding transcript names put it on; ev_genes (2026-11-27, E-419): every
        # listed gene with any coding expression, so that a record kept on the only gene with one reads back as "only_coding_gene"
        out.write("chrom\tpos\tref\talt\tsig\tstars\tgene\tcondition\tvc\tis_vus\tmc\tgenes\ttx_genes\tev_genes\n")
        for line in f:
            if not line or line[0] == "#":
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            chrom, pos, _id, ref, alt = cols[0], cols[1], cols[2], cols[3], cols[4]
            if alt in (".", ""):
                continue
            info = _parse_info(cols[7])
            sig = info.get("CLNSIG", "")
            listed = _attr.parse_geneinfo(info.get("GENEINFO", ""))
            plp = is_pathogenic_sig(sig)
            vus = is_uncertain_sig(sig)
            gene, how, on_tx = _attr.choose_gene(listed, None if evidence is None else evidence.get(cols[2]), acmg_genes, uncertain=(vus and not plp))
            if len(listed) > 1:
                n_multi += 1
                n_changed += (gene != listed[0])
                n_unresolved += (how == _attr.LISTED_FIRST)
                n_acmg_uncertain += (how == _attr.ACMG_UNCERTAIN)
                n_only_coding += (how == _attr.ONLY_CODING_GENE)
            if not plp and not (vus and gene in acmg_genes):
                if watch_out is not None and not plp and (vus or is_conflicting_sig(sig)):
                    try:
                        wk = norm_key(chrom, int(pos), ref, alt)
                    except ValueError:
                        continue
                    watch_out.write(f"{wk[0]}\t{wk[1]}\t{wk[2]}\t{wk[3]}\t{'U' if vus else 'C'}\t"
                                    f"{revstat_to_stars(info.get('CLNREVSTAT', ''))}\t{gene}\n")
                    n_watch += 1
                continue
            try:
                k = norm_key(chrom, int(pos), ref, alt)
            except ValueError:
                continue
            stars = revstat_to_stars(info.get("CLNREVSTAT", ""))
            cond = info.get("CLNDN", "").replace("\t", " ")
            vc = info.get("CLNVC", "")
            mc = ",".join(t.split("|", 1)[-1] for t in info.get("MC", "").split(",") if t)
            out.write(f"{k[0]}\t{k[1]}\t{k[2]}\t{k[3]}\t{sig}\t{stars}\t{gene}"
                      f"\t{cond}\t{vc}\t{int(vus and not plp)}\t{mc}"
                      f"\t{'|'.join(listed) if len(listed) > 1 else ''}\t{'|'.join(on_tx)}"
                      f"\t{'|'.join(_attr.genes_with_evidence(listed, None if evidence is None else evidence.get(cols[2]))) if len(listed) > 1 else ''}\n")
            n += 1
            if log and n % 50000 == 0:
                log(f"    distilled {n:,} clinically-significant records ...")
    if watch_out is not None:
        watch_out.close()
    if stats is not None:
        stats["watch_rows"] = n_watch
        stats["gene_attribution"] = "hgvs" if hgvs_path else "listed_first_only"
        stats["multi_gene_records"], stats["gene_changed_records"], stats["gene_unresolved_records"] = n_multi, n_changed, n_unresolved
        stats["gene_acmg_uncertain_records"] = n_acmg_uncertain
        stats["gene_only_coding_records"] = n_only_coding
    return n


# ── table loading (with truncation guard) ─────────────────────────────────────

# A two-record subset of the distilled ClinVar table, committed so that a clean
# clone can reproduce the documented sample. ClinVar is an NCBI resource in the
# public domain, so vendoring records is license-clean.
#
# WHY IT EXISTS. `reference/` is gitignored, so the full distilled table is not
# in the repository. Without this, `scripts/make_econ_sample.py` on a fresh
# clone found no ClinVar table, matched none of its pathogenic variants, and
# fell through to the generic bucket — producing a report that rendered
# perfectly and disagreed with the committed one. Silent fallback is the one
# unacceptable outcome here: a sample that is quietly wrong is worse than a
# sample that refuses to build.
#
# It covers ONLY the sample's own variants. Any real genome needs the full
# table via `python setup.py --clinvar`, and `subset_in_use()` reports which
# one answered so a caller can say so rather than imply full coverage.
_SUBSET_DIR = pathlib.Path(__file__).resolve().parent.parent / "data"
SAMPLE_SUBSETS = {
    "grch37": _SUBSET_DIR / "clinvar_sample_subset_grch37.tsv.gz",
    "grch38": _SUBSET_DIR / "clinvar_sample_subset_grch38.tsv.gz",
}
SAMPLE_SUBSET = SAMPLE_SUBSETS["grch37"]

_USING_SUBSET = {"value": False}


def subset_in_use() -> bool:
    """Whether the last load fell back to the committed two-record subset."""
    return _USING_SUBSET["value"]


def load_clinvar_table(build: str) -> dict[tuple, dict] | None:
    """Load the distilled table for a build into {norm_key: record}, or None if
    absent. Refuses a truncated/headerless table.

    Falls back to the committed sample subset only for GRCh38, and records that
    it did so. The fallback is deliberately narrow: it makes the documented
    sample reproducible on a clean clone without ever letting a real genome be
    screened against two records while appearing fully covered.
    """
    _USING_SUBSET["value"] = False
    path = CLINVAR_DIR / f"clinvar_plp_{build}.tsv.gz"
    if not path.exists():
        _sub = SAMPLE_SUBSETS.get(build)
        if _sub is not None and _sub.exists():
            path = _sub
            _USING_SUBSET["value"] = True
        else:
            return None
    from risk.clinvar_gene_attribution import attribution_of
    table: dict[tuple, dict] = {}
    try:
        with gzip.open(path, "rt") as f:
            header = f.readline().rstrip("\n").split("\t")
            if header[:4] != ["chrom", "pos", "ref", "alt"]:
                return None                      # not our table / corrupt
            has_attribution = header[11:13] == ["genes", "tx_genes"]      # a table distilled before E-409 has neither column and cannot say how its genes were chosen
            has_ev_genes = header[13:14] == ["ev_genes"]                  # E-419: a table distilled before it cannot tell "only_coding_gene" from "listed_first" and reads as it did
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 10:
                    continue
                key = (p[0], int(p[1]), p[2], p[3])
                genes = tuple(p[11].split("|")) if len(p) > 11 and p[11] else ()
                tx_genes = tuple(p[12].split("|")) if len(p) > 12 and p[12] else ()
                ev_genes = tuple(p[13].split("|")) if has_ev_genes and len(p) > 13 and p[13] else ()
                table[key] = {"sig": p[4], "stars": int(p[5]), "gene": p[6],
                              "condition": p[7], "vc": p[8], "is_vus": p[9] == "1",
                              # a table distilled before the mc column carries none
                              "mc": p[10] if len(p) > 10 else "",
                              # E-409: every listed gene (only when ClinVar lists several) and the ones the evidence names (a protein change or a canonical splice site); a table distilled before this
                              # carries neither, and `attribution` then says "unknown" (E-418) instead of reading every record as having one gene
                              "genes": genes, "tx_genes": tx_genes, "ev_genes": ev_genes,
                              "attribution": attribution_of(p[6], genes, tx_genes, has_attribution, ev_genes if has_ev_genes else None)}
    except (OSError, EOFError, ValueError, zlib.error):
        return None
    return table or None


# ── zygosity resolved against the matched ALT ─────────────────────────────────

def allele_fraction(format_field: str, sample: str,
                    matched_alt_index: int) -> tuple[float | None, int | None]:
    """(fraction of reads carrying the matched ALT, total depth) from AD, or
    (None, None) when the file carries no per-allele depths."""
    keys = (format_field or "").split(":")
    vals = (sample or "").split(":")
    if "AD" not in keys:
        return None, None
    i = keys.index("AD")
    if i >= len(vals):
        return None, None
    try:
        ad = [int(x) for x in vals[i].split(",")]
    except ValueError:
        return None, None
    tot = sum(ad)
    if tot <= 0 or matched_alt_index >= len(ad):
        return None, None
    return ad[matched_alt_index] / tot, tot


#: Genes mutated in clonal hematopoiesis, where a low-fraction call in blood
#: may be somatic rather than germline (research/sprint_queue_genes, 2026-09-26:
#: classic Li-Fraumeni alleles in UK Biobank blood are mostly somatic).
CHIP_GENES = frozenset({"TP53"})
CHIP_VAF_MAX = 0.35
CHIP_MIN_DEPTH = 10


def zygosity_for_alt(gt_field: str, matched_alt_index: int,
                     chrom: str | None = None,
                     pos: int | None = None) -> str | None:
    """Zygosity of the sample for a SPECIFIC ALT allele index (1-based ALT →
    VCF allele number). Returns 'homozygous'/'heterozygous'/'hemizygous', or
    None if the sample doesn't carry that allele / is a no-call.

    `chrom` (and `pos`) are optional and only change one answer: a half-missing
    diploid call (`.|1`) on the mitochondrion or on X/Y outside the
    pseudoautosomal regions is read as HEMIZYGOUS -- the form several phased
    callers use for a male's single copy. On an autosome or inside a PAR the
    same string stays a partial no-call, because there the missing slot is a
    second allele nobody read, not a copy that does not exist. Without `chrom`
    behavior is exactly what it was.
    """
    core = (gt_field or "").split(":")[0].replace("|", "/")
    if not core or core in (".", "./.", "./", "/."):
        return None
    parts = [a for a in core.split("/") if a != ""]
    if not parts:
        return None
    if "." in parts:
        called = [a for a in parts if a != "."]
        from core.locus_resolution import half_call_is_haploid
        if (chrom is not None and len(parts) == 2 and len(called) == 1
                and half_call_is_haploid(chrom, pos)):
            try:
                return ("hemizygous" if int(called[0]) == matched_alt_index
                        else None)
            except ValueError:
                return None
        return None
    try:
        idxs = [int(a) for a in parts]
    except ValueError:
        return None
    haploid = len(idxs) == 1
    if haploid:
        return "hemizygous" if idxs[0] == matched_alt_index else None
    count = idxs.count(matched_alt_index)
    if count == 0:
        return None
    return "homozygous" if count >= 2 else "heterozygous"


# ── main analysis ──────────────────────────────────────────────────────────────

_NEGATIVE_DISCLAIMER = (
    "No result here means 'no ClinVar-classified pathogenic variant was matched' "
    "— NOT 'no risk'. This screens only variants already classified in ClinVar, "
    "only at positions present in your file, with reduced sensitivity for indels, "
    "and does not detect structural/repeat variants or reclassify variants of "
    "uncertain significance. It is a screen, not a clinical diagnostic test.")


#: What each declared assay scope lets the report say about an ABSENT variant.
SCOPE_NOTES = {
    "WGS": "Declared whole-genome. Absence of a matched variant is read against "
           "the regions the file's reference blocks or declared callable "
           "regions vouch for; structural classes are not assessed.",
    "WES": "Declared whole-exome. Absence says nothing about non-coding, "
           "deep-intronic or regulatory variants, and capture gaps are not "
           "known to this tool.",
    "PANEL": "Declared gene panel. Absence says nothing about any gene or "
             "region outside the panel.",
    "VCF_EXCERPT": "Declared an EXCERPT of a callset. Absence of a finding "
                   "says nothing about regions the excerpt does not contain.",
    "ARRAY": "Declared genotyping array exported as VCF. Only the positions the array probes were read: an absent variant was not looked for, "
             "a missing call is not a reference call, and an array reads rare variants poorly (see the chip reliability note on a result).",
    "UNKNOWN": "Assay scope not declared (--assay-scope). A negative result "
               "is not read as absence of a finding outside positions this "
               "file demonstrably covers.",
}


def analyze_clinical_variants(vcf_path: str, build: str,
                              inferred_sex: str | None = None,
                              x_copies: int | None = None,
                              log=None, assay_scope: str = "UNKNOWN", phase_reader=None, read_source=None,
                              read_identity: str | None = None) -> ClinicalVariantsResult:
    """Screen a user VCF against distilled ClinVar. Returns structured findings
    with classification, zygosity, star confidence, and compound-het detection.

    `phase_reader` (`core.read_phasing.make_phase_reader`) reads the phase of two heterozygous P/LP variants in one recessive gene from the alignment's reads; without it a pair stays
    "possible compound heterozygote, phase unknown".

    `read_source` (`core.reads.ReadSource`, the alignment given with --bam) reads every known pathogenic site in the ACMG genes that
    the file leaves unread (`risk.variant_watch.SiteCoverage.read_from_alignment`); `read_identity` is the sample-identity verdict."""
    _log = log or (lambda *a, **k: None)
    if build not in ("grch37", "grch38"):
        return {"available": False,
                "reason": f"Build '{build}' — cannot select a ClinVar table safely.",
                "negative_disclaimer": _NEGATIVE_DISCLAIMER}

    table = load_clinvar_table(build)
    if table is None:
        return {"available": False,
                "reason": ("ClinVar table not present — run `python setup.py "
                           "--clinvar`. (Falls back cleanly; no screen performed.)"),
                "negative_disclaimer": _NEGATIVE_DISCLAIMER}

    # Freshness (from the setup.py --clinvar sidecar) — ClinVar updates ~weekly.
    clinvar_date, stale = None, False
    meta_path = CLINVAR_DIR / f"clinvar_plp_{build}.meta.json"
    if meta_path.exists():
        try:
            import datetime as _dt
            import json as _json
            m = _json.loads(meta_path.read_text())
            clinvar_date = m.get("distilled")
            if clinvar_date:
                age = (_dt.datetime.now() - _dt.datetime.fromisoformat(clinvar_date)).days
                stale = age > 45
                if stale:
                    _log(f"  ClinVar table is {age} days old — re-run "
                         "`python setup.py --clinvar` to auto-update.")
        except (OSError, ValueError, TypeError, AttributeError):
            pass

    findings: list[dict] = []
    n_scanned = 0
    n_indel_alleles = 0             # insertion and deletion alleles screened, curated or not (the run log said none were: L2)
    # WATCH TABLE (2026-10-19): uncertain and conflicting records in every gene, a second file the main screen never reads
    watch = None
    watch_hits: list[dict] = []
    try:
        from risk.variant_watch import load_watch_index
        watch = load_watch_index(build)
    except Exception as e:
        _log(f"  Watch table not loaded: {e}")
    watch_present = watch is not None
    # SITE COVERAGE (2026-10-19, risk/variant_watch.py): which known pathogenic sites in the ACMG genes this file actually reads, counted
    # in this same pass so the genome is streamed once
    coverage = None
    try:
        from core.callable_regions import active_mask
        from core.genome_input import _caller_capability
        from risk.variant_watch import SiteCoverage
        coverage = SiteCoverage(table, _ACMG_SF_INHERITANCE, mask=active_mask(),
                                blocks_exclude_indels=_caller_capability(str(vcf_path))[0])
    except Exception as e:      # never fatal: the screen runs without it
        _log(f"  Site coverage not measured: {e}")
    # CARRIED ALLELES AND READABLE STRETCHES (2026-11-23, lane B, B8; risk/variant_watch.py), kept in this same pass so that a later
    # re-check can see a carried variant ClinVar has newly classified, without the genome. AS SENSITIVE AS THE GENOME: held
    # compressed on the result until the variant-watch writer moves them into the run folder.
    recorder = None
    try:
        from risk.variant_watch import CarriedRecorder
        recorder = CarriedRecorder()
    except Exception as e:      # never fatal: the screen runs without it
        _log(f"  Carried variants not kept for re-checks: {e}")
    opener = gzip.open if str(vcf_path).lower().endswith((".gz", ".bgz")) else open
    with opener(vcf_path, "rt", errors="ignore") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            n_scanned += 1
            if coverage is not None:
                coverage.observe(cols)
            if recorder is not None:
                recorder.observe(cols)
            chrom, pos_s, ref, alt_field = cols[0], cols[1], cols[3], cols[4]
            try:
                pos = int(pos_s)
            except ValueError:
                continue
            sample = cols[9] if len(cols) > 9 else ""
            for ai, alt in enumerate(alt_field.split(","), start=1):
                if alt in (".", "", "*") or alt.startswith("<"):
                    continue
                if len(alt) != len(ref):
                    n_indel_alleles += 1
                _k = norm_key(chrom, pos, ref, alt)
                # zygosity once per allele: a sites-only file (no sample column) carries nothing and is not recorded
                _zyg = zygosity_for_alt(sample, ai, chrom, pos) if sample else None
                if recorder is not None and _zyg is not None:
                    recorder.carried(_k, _zyg)
                rec = table.get(_k)
                if rec is None:
                    if watch is not None:
                        w = watch.lookup(_k)
                        if w is not None:
                            zyg = (_zyg if sample else "unknown")
                            if zyg is not None:
                                watch_hits.append({"chrom": _k[0], "pos": _k[1], "ref": _k[2], "alt": _k[3], "kind": w[0],
                                                   "stars": w[1], "gene": w[2], "zygosity": zyg})
                    continue
                zyg = (_zyg if sample else "unknown")
                if zyg is None:      # sample doesn't carry the matched allele
                    continue
                _vaf, _dp = allele_fraction(cols[8] if len(cols) > 8 else "",
                                            sample, ai)
                findings.append({
                    "chrom": _norm_chrom(chrom), "pos": pos, "ref": ref, "alt": alt,
                    "gene": rec["gene"], "condition": rec["condition"].replace("_", " "),
                    "significance": rec["sig"], "stars": rec["stars"],
                    "vc": rec["vc"], "is_vus": rec["is_vus"], "mc": rec.get("mc", ""),
                    "zygosity": zyg, "allele_fraction": _vaf, "depth": _dp,
                    # E-409: ClinVar lists more than one gene for this variant (`genes_listed`); `gene_attribution` says how the gene was chosen: "hgvs" (a protein change or a canonical splice site decided it),
                    # "listed_first" (nothing decided it, or the table was built without the expression file: the first listed was kept), "acmg_uncertain" (an uncertain variant kept on its ACMG gene, ruling b),
                    # "single" (one gene) or "unknown" (a table distilled before E-409)
                    "genes_listed": list(rec.get("genes") or ()),
                    "gene_attribution": rec.get("attribution", "unknown"),
                })

    result = _classify(findings, n_scanned, inferred_sex, phase_reader, x_copies=x_copies)
    result["n_indel_alleles_screened"] = n_indel_alleles
    _flag_possible_chip(result)
    if coverage is not None:
        if read_source is not None:
            try:
                coverage.read_from_alignment(read_source, build, identity=read_identity, log=_log)
            except Exception as e:      # never fatal: the callset's own coverage stands
                coverage.reads = {"available": False, "reason": f"the alignment could not be read ({type(e).__name__})"}
                _log(f"  Site coverage from the reads not measured: {e}")
        result["site_coverage"] = coverage.result()
    if recorder is not None and recorder.n_carried:
        result["_carried_record"] = recorder.finish()      # taken off the result by pipeline/common.py::_write_variant_watch
    result["assay_scope"] = assay_scope if assay_scope in SCOPE_NOTES else "UNKNOWN"
    result["assay_scope_note"] = SCOPE_NOTES[result["assay_scope"]]
    result["clinvar_date"] = clinvar_date
    result["clinvar_stale"] = stale
    # Say which table answered. A screen run against the two-record sample
    # subset is not a genome-wide screen, and a report that does not say so
    # implies coverage it does not have.
    result["clinvar_subset_only"] = subset_in_use()
    # A table distilled before v3.3 still holds the uncertain variants of genes that have since left the list (CDH1, EPCAM). They are watchlist
    # items now; without this they would appear nowhere until the next refresh moves them to the watch table.
    watch_hits += [{"chrom": f["chrom"], "pos": f["pos"], "ref": f["ref"], "alt": f["alt"], "kind": "U", "stars": f["stars"],
                    "gene": f["gene"], "zygosity": f["zygosity"]}
                   for f in findings if f["is_vus"] and f["gene"] not in _ACMG_SF_INHERITANCE]
    result["watchlist"] = _watchlist_result(watch_hits, watch_present)
    if subset_in_use():
        result["coverage_note"] = (
            "Screened against the committed two-record ClinVar subset, which "
            "covers only the variants in this repository's own sample. This is "
            "NOT a genome-wide screen. Run `python setup.py --clinvar` for the "
            "full distilled table before reading any absence of findings as "
            "meaningful.")
    return result


def _watchlist_result(hits: list[dict], present: bool) -> dict:
    """The uncertain/conflicting variants a person carries outside the main screen: counts by kind and the compact list, most-reviewed
    first. NOT findings: uncertain means not actionable; they are kept so a later ClinVar reclassification is noticed."""
    if not present:
        return {"available": False,
                "reason": ("watch table not present: run `python setup.py --clinvar-refresh` once (about 380 MB) to build it; until then "
                           "only uncertain variants in the actionable genes are watched")}
    items = sorted(hits, key=lambda h: (-h["stars"], h["gene"], h["pos"]))
    by_kind = {"uncertain": sum(1 for h in items if h["kind"] == "U"), "conflicting": sum(1 for h in items if h["kind"] == "C")}
    return {"available": True, "n": len(items), "by_kind": by_kind, "items": items,
            "note": ("Uncertain or conflicting in ClinVar: NOT actionable and not a finding. Most uncertain variants are later "
                     "reclassified as benign; a few become pathogenic, which is why they are watched.")}


def _flag_possible_chip(result: dict) -> None:
    """A heterozygous call in a clonal-hematopoiesis gene at a low allele
    fraction may be somatic: it is flagged, its interpretation says so, and
    it carries no economic value. Without per-allele depths the report says
    germline origin cannot be read from the file."""
    for bucket in (result.get("buckets") or {}).values():
        for f in bucket or ():
            if f.get("gene") not in CHIP_GENES or f.get("zygosity") != "heterozygous":
                continue
            vaf, dp = f.get("allele_fraction"), f.get("depth")
            if vaf is not None and dp is not None and dp >= CHIP_MIN_DEPTH \
                    and vaf < CHIP_VAF_MAX:
                f["possible_clonal_hematopoiesis"] = True
                f["not_valued_reason"] = (
                    f"low allele fraction ({vaf:.0%} of {dp} reads): possibly "
                    "clonal hematopoiesis rather than a germline variant; "
                    "confirm germline origin (e.g. a non-blood sample) before "
                    "any Li-Fraumeni management")
                f["interpretation"] = (
                    "Seen in a minority of reads: in adult blood this is often "
                    "an acquired (clonal hematopoiesis) change, not an "
                    "inherited one. Confirm on a non-blood sample before acting.")
            elif vaf is None:
                f["germline_origin_note"] = (
                    "no per-allele read depths in this file, so germline origin "
                    "cannot be checked from the allele fraction")



def _xlinked_reading(f: dict, inferred_sex: str | None,
                     gene_info: dict, x_copies: int | None = None) -> tuple[str, str]:
    """(state, sentence) for a P/LP variant in an X-linked gene.

    Sex decides what the same genotype means. A male has one X, so a single
    called copy is expected to read hemizygous (haploid, or homozygous in a
    diploid caller); a HETEROZYGOUS call in a male on the non-PAR X is not a
    valid hemizygous genotype and is flagged as discordant (artifact,
    mosaicism, or a wrong sex). A heterozygous female is read per gene. The
    sex is only what QC measured, or a stated one it labeled; with neither,
    the sentence says the reading is open rather than choosing one.
    """
    sex = str(inferred_sex or "").strip().lower()
    cond = gene_info.get("condition", "")
    c = f" ({cond})" if cond else ""
    zyg = f.get("zygosity")
    if sex == "male" and (x_copies or 1) >= 2:
        # THE SEX-CHROMOSOME COPY NUMBER (RC9): a man with two X copies (47,XXY, read from the depth) is diploid on the X, so a heterozygous call is a valid genotype, not a discordance
        two_x = "the depth reads two X copies (47,XXY), so a heterozygous call is a valid genotype; "
        if zyg == "heterozygous":
            return ("male_two_x_heterozygous", "P/LP in an X-linked gene called heterozygous" + c + ": " + two_x + gene_info.get("female_het", "its reading depends on the gene") + ". A Y chromosome is also present, so the "
                    "male-pattern reading may apply to the affected X. Confirm the karyotype and the call clinically.")
        return ("male_two_x_homozygous", "P/LP in an X-linked gene on both X copies" + c + ": " + two_x + "both carry the variant, so the condition is expected to be present or to develop. Confirm clinically.")
    if sex == "male":
        if zyg == "heterozygous":
            return ("male_heterozygous_discordant",
                    "P/LP in an X-linked gene called HETEROZYGOUS in a male" +
                    c + ": a male has one X, so this genotype is not expected "
                    "on the non-PAR X. It may be a calling artifact, somatic "
                    "mosaicism, or a sex that does not match the DNA. Do not "
                    "read it as a confirmed hemizygous result; confirm the "
                    "call and the sex first.")
        return ("male_hemizygous",
                "P/LP in an X-linked gene in a male" + c + ": one X "
                "chromosome carries the variant, so the condition is expected "
                "to be present or to develop. Confirm clinically.")
    if sex == "female":
        if zyg == "homozygous":
            return ("female_homozygous",
                    "P/LP on both X chromosomes in a female" + c + ": "
                    "consistent with being affected. Confirm clinically.")
        return ("female_heterozygous",
                "Heterozygous P/LP in an X-linked gene in a female" + c +
                ": " + gene_info.get("female_het",
                                     "her reading depends on the gene") +
                ". Confirm clinically.")
    return ("sex_unresolved",
            "P/LP in an X-linked gene" + c + ": what it means depends on "
            "sex, and sex is not established for this input. A male would be "
            "expected to be affected; for a heterozygous female see the "
            "gene's own reading.")


def _unmet_rule(f: dict, two_hits: bool) -> str | None:
    """Why the ACMG SF list does not report this finding, for the rules the screen CAN check (two variants for a recessive gene, HFE p.C282Y
    homozygotes only, truncating TTN variants, ABCD1 not as a single heterozygote); None when the list reports it, or narrows it in a way the
    screen cannot check (risk/acmg_sf.py::UNCHECKED_RULES)."""
    gene, zyg = f["gene"], f.get("zygosity")
    if gene == "HFE":
        key = (f.get("chrom"), f.get("pos"), f.get("ref"), f.get("alt"))
        return None if zyg == "homozygous" and key in _acmg_sf.HFE_C282Y else "the list reports HFE only for p.C282Y homozygotes, and this finding is not one"
    if gene in _acmg_sf.BIALLELIC:
        return (None if f["category"] in ("affected", "possible_compound_het") else
                f"the list reports {gene} only with two pathogenic or likely pathogenic variants, and this finding is one")
    if gene == "TTN" and not _acmg_sf.is_truncating(f.get("mc")):
        return "the list reports only truncating TTN variants, and ClinVar does not record this one as truncating"
    if gene == "ABCD1" and not (zyg in ("hemizygous", "homozygous")
                                or (zyg == "heterozygous" and two_hits and f.get("xl_state") != "male_heterozygous_discordant")):
        return ("the list reports ABCD1 for hemizygous or homozygous variants, or for two heterozygous ones, and this finding is a single "
                "heterozygous variant")
    return None


def _recessive_of(gene: str) -> dict | None:
    """The recessive disorder of a gene that ClinGen also curates for a dominant one (RC7 D-A-312), as the finding carries it."""
    rec = _inh.recessive_disorder(gene)
    return ({"disease": rec["disease"], "mondo": rec["mondo"], "classification": rec["classification"], "source": "ClinGen gene-disease validity"}
            if rec else None)


def _recessive_meaning(f: dict, gene: str, two_hits: bool) -> str:
    """RC7 D-A-312: a dominant gene that ClinGen also curates for a recessive childhood disorder (BRCA2 and Fanconi anemia D1, the
    mismatch-repair genes and constitutional mismatch-repair deficiency, ATM and ataxia-telangiectasia) keeps its dominant reading and
    gains the recessive one: a carrier of it, or, with two P/LP copies, consistent with it. Sets `recessive_carrier_of`."""
    rec = _recessive_of(gene)
    if not rec:
        return ""
    f["recessive_carrier_of"] = rec
    if f.get("zygosity") == "homozygous" or two_hits:
        where = "" if f.get("zygosity") == "homozygous" else " if they are on opposite copies of the gene"
        return (f" {gene} also causes {rec['disease']}, a recessive disorder (ClinGen {rec['classification']}): two P/LP copies are "
                f"consistent with it{where}. Confirm clinically.")
    return (f" One copy also makes you a carrier of {rec['disease']}, a recessive disorder of the same gene (ClinGen "
            f"{rec['classification']}): a child who inherits a P/LP variant from each parent could be affected, so partner testing is "
            "relevant for family planning.")


def _sf_reading(f: dict, two_hits: bool, xl_text: str | None) -> None:
    """Read one P/LP finding against the ACMG SF list (2026-11-23, lane B, B7b; review 2026-11-18, Q8). Sets `acmg_secondary` (the gene is on
    the list), `acmg_sf_version`, `acmg_sf_reportable` and `acmg_sf_note`. `acmg_sf_reportable` is True when the list reports the finding,
    False when a rule the screen checks says it does not, and None when the list narrows the gene's variants in a way the screen cannot
    check (the note says how). A finding the list does not report leaves the actionable bucket: a non-truncating TTN variant becomes a
    dominant-gene risk variant, and a single heterozygous ABCD1 variant an X-linked one."""
    gene, ver = f["gene"], _acmg_sf.VERSION
    f["acmg_secondary"] = _acmg_sf.is_on_current_list(gene)
    f["acmg_sf_version"] = ver
    if not f["acmg_secondary"]:
        if gene in _acmg_sf.COVERED_BEFORE_V33:        # CDH1 and EPCAM: on the engine's earlier map, not on the list
            f["acmg_sf_reportable"] = False
            f["acmg_sf_note"] = (f"{gene} is not on the ACMG SF v{ver} list; it is reported here as a dominant-gene risk variant, "
                                 "not as a secondary finding")
        return
    why = _unmet_rule(f, two_hits)
    if why:
        if gene == "TTN":
            f["category"] = "dominant_risk"
        elif gene == "ABCD1":
            f["category"] = "xlinked"
            if xl_text:
                f["interpretation"] = xl_text
        f["acmg_sf_reportable"] = False
        f["acmg_sf_note"] = f"{gene} is on the ACMG SF v{ver} list, but {why}"
    elif gene in _acmg_sf.UNCHECKED_RULES:
        f["acmg_sf_reportable"] = None
        f["acmg_sf_note"] = (f"{gene} is on the ACMG SF v{ver} list, which narrows which {gene} variants are reportable "
                             f"({_acmg_sf.UNCHECKED_RULES[gene]}); the screen does not check that, so confirm it before reading this as "
                             "a secondary finding")
    else:
        f["acmg_sf_reportable"] = True


def _sf_summary(plp: list[dict]) -> dict:
    """The result's `acmg_sf`: how many findings are on the list, how many the list reports, and the ones it does not."""
    on_list = [f for f in plp if f["acmg_secondary"]]
    row = lambda f: {"gene": f["gene"], "category": f["category"], "note": f["acmg_sf_note"]}   # noqa: E731
    return {"version": _acmg_sf.VERSION, "pmid": _acmg_sf.PMID, "genes_on_list": len(_acmg_sf.genes()),
            "findings_on_list": len(on_list),
            "reportable": sum(1 for f in on_list if f["acmg_sf_reportable"] is True),
            "reportable_unchecked_rule": sum(1 for f in on_list if f["acmg_sf_reportable"] is None),
            "not_reportable": [row(f) for f in on_list if f["acmg_sf_reportable"] is False],
            "off_the_list": [row(f) for f in plp if not f["acmg_secondary"] and f.get("acmg_sf_note")]}


#: R3, 2026-11-28: a pair of variants whose phase is not known is not always an affected genotype. The figure is the paper's own printed one, from one study: in Chen et al.,
#: JAMA Netw Open 2023;6(9):e2331162, p. 4 and p. 8, parental testing of 55 newborns with two variants in a gene found 7 (12.7%) on the same copy (in cis). It is shown wherever
#: such a pair is reported as unphased, and it is flagged as one study's figure (a newborn-screening cohort in China), not a rate for every gene.
CIS_PHASE_NOTE = ("In one newborn-screening study, 7 of 55 pairs of variants in a gene (12.7%) turned out to be on the same copy (in cis) when the parents were tested, "
                  "so a pair whose phase is unknown is not always an affected genotype (Chen et al., JAMA Netw Open 2023;6(9):e2331162, p. 4, PMID 37656460).")

_PHASE_UNKNOWN_TEXT = ("Two distinct P/LP variants in this recessive gene — POSSIBLE compound heterozygote (affected) IF the variants are on opposite copies. "
                       + CIS_PHASE_NOTE + " Phase is unknown without parental testing.")


def _phase_text(call) -> tuple[str, str]:
    """(category, interpretation) for a pair of heterozygous P/LP variants in a recessive gene, from the phase read from the alignment."""
    n = (call.fragments or {}).get("informative")
    if call.status == "trans":
        return "affected", (f"Two distinct P/LP variants in this recessive gene, on OPPOSITE copies: the reads put them on different DNA molecules ({n} fragments cover both sites), so "
                            "this is a compound heterozygote — consistent with being affected. Phase is read from the alignment, not assumed. Confirm clinically.")
    if call.status == "cis":
        return "carrier", (f"Two distinct P/LP variants in this recessive gene on the SAME copy: the reads put them together on one DNA molecule ({n} fragments cover both sites), so this is "
                           "one damaged chromosome and a carrier, not a compound heterozygote (typically unaffected; relevant for family planning). Phase is read from the alignment, not assumed.")
    return "possible_compound_het", (_PHASE_UNKNOWN_TEXT.replace("Phase is unknown without parental testing.", "")
                                     + f"Phase could not be established from the reads: {call.reason}. Parental testing or long reads would settle it.")


def _classify(findings: list[dict], n_scanned: int,
              inferred_sex: str | None, phase_reader=None, x_copies: int | None = None) -> dict:
    """Attach ACMG/inheritance classification, run the per-gene compound-het
    pass, split P/LP from uncertain, and bucket by category.

    With a `phase_reader` the pass reads the phase of a recessive gene's two heterozygous P/LP variants from the reads: opposite copies is an affected compound heterozygote, the same
    copy is a carrier, and anything the reads cannot show stays "possible compound heterozygote" with the reason."""
    plp = [f for f in findings if not f["is_vus"] and f["stars"] >= 1]
    vus_acmg = [f for f in findings if f["is_vus"] and f["gene"] in _ACMG_SF_INHERITANCE]
    excluded_0star = [f for f in findings if not f["is_vus"] and f["stars"] < 1]

    # per-gene compound-het detection (recessive genes, ≥2 distinct P/LP variants)
    by_gene: dict[str, list[dict]] = {}
    for f in plp:
        by_gene.setdefault(f["gene"], []).append(f)

    phase_by_gene: dict[str, object] = {}

    def _gene_phase(gene: str):
        """The phase of the gene's two heterozygous P/LP variants, or None when the question is not that (a homozygous variant, or other than two distinct alleles)."""
        if phase_reader is None:
            return None
        if gene not in phase_by_gene:
            group = by_gene.get(gene, [])
            alleles = sorted({(x["chrom"], x["pos"], x["ref"], x["alt"]) for x in group if x["zygosity"] == "heterozygous"})
            if any(x["zygosity"] == "homozygous" for x in group) or len(alleles) < 2:
                phase_by_gene[gene] = None
            else:
                from core.read_phasing import Site
                phase_by_gene[gene] = phase_reader([Site(c, p, r, a) for c, p, r, a in alleles])
        return phase_by_gene[gene]

    for f in plp:
        gene = f["gene"]
        inh = _ACMG_SF_INHERITANCE.get(gene) or (
            "XL" if gene in _XLINKED_GENES else None) or (
            "AD" if gene in _CURATED_DOMINANT else None)
        is_acmg = gene in _ACMG_SF_INHERITANCE
        recessive = inh == "AR" or gene in _RECESSIVE_CARRIER_GENES
        if inh is None and not recessive and gene not in _DELIBERATELY_UNCLASSIFIED:
            # RC7 D-A-204: a gene in no hand-kept set takes ClinGen's mode when every counted curation has the same one
            _mode = _inh.single_mode(gene)
            if _mode == "AD":
                inh = "AD"
            elif _mode == "AR":
                recessive = True
            if _mode:
                f["inheritance_source"] = "ClinGen gene-disease validity"
        distinct = {(x["pos"], x["alt"]) for x in by_gene.get(gene, [])}
        two_hits = len(distinct) >= 2
        _xl_text = None

        if inh is None and not recessive:
            f["inheritance"] = "unknown"
        else:
            f["inheritance"] = inh or ("AR" if recessive else "unknown")

        # classification
        if recessive:
            if f["zygosity"] == "homozygous":
                f["category"] = "affected"
                f["interpretation"] = ("Homozygous P/LP in a recessive gene — "
                                       "consistent with being affected. Confirm clinically.")
            elif two_hits:
                _phase = _gene_phase(gene)
                if _phase is not None:
                    f["category"], f["interpretation"] = _phase_text(_phase)
                    f["phase"] = _phase.as_dict()
                else:
                    f["category"] = "possible_compound_het"
                    f["interpretation"] = _PHASE_UNKNOWN_TEXT
            elif gene in _DUAL_MODE:
                f["category"] = "dominant_risk"
                f["inheritance"] = "AR/AD"
                f["recessive_carrier_of"] = _recessive_of(gene)
                f["interpretation"] = ("Heterozygous P/LP in a gene with both a recessive and a "
                                       "single-copy disorder: a carrier of the recessive form, and "
                                       "a single copy is also linked to " + _DUAL_MODE[gene] + ". "
                                       "Confirm in an accredited lab; genetic counseling advised.")
            elif (_dom := _inh.named_dominant(gene, f.get("condition"))) is not None:
                # RC7 D-A-204: this variant's own ClinVar condition names a dominant form that ClinGen curates for the gene
                f["category"] = "dominant_risk"
                f["inheritance"] = "AR/AD"
                f["recessive_carrier_of"] = _recessive_of(gene)
                f["interpretation"] = (f"Heterozygous P/LP in a gene with both a recessive and a dominant disorder. This variant's ClinVar "
                                       f"condition names the dominant form, {_dom['disease']} (ClinGen {_dom['classification']}), so a "
                                       "single copy can confer risk; it also makes you a carrier of the recessive form, which is relevant "
                                       "for family planning. Confirm in an accredited lab; genetic counseling advised.")
            else:
                f["category"] = "carrier"
                f["interpretation"] = ("Heterozygous P/LP in a recessive gene — "
                                       "carrier (typically unaffected; relevant for "
                                       "family planning).")
                _doms = _inh.dominant_disorders(gene)
                if _doms:
                    f["interpretation"] += (f" ClinGen also curates a dominant disorder of {gene} ({_doms[0]['disease']}); it belongs to "
                                            "particular variants, and this variant's ClinVar condition does not name it.")
        elif inh == "AD":
            f["category"] = "actionable" if is_acmg else "dominant_risk"
            f["interpretation"] = ("P/LP in a dominant gene — a single copy can "
                                   "confer risk. Confirm in an accredited lab; "
                                   "genetic counseling advised.") + _RESEARCH_TIER_NOTES.get(gene, "")
            f["interpretation"] += _recessive_meaning(f, gene, two_hits)
        elif inh == "XL":
            f["category"] = "actionable" if is_acmg else "xlinked"
            f["interpretation"] = "P/LP in an X-linked gene — interpretation depends on sex/zygosity."
            f["xl_state"], _xl_text = _xlinked_reading(
                f, inferred_sex, _XLINKED_GENES.get(gene) or {}, x_copies)
            if not is_acmg:
                f["interpretation"] = _xl_text
        else:
            f["category"] = "uncertain_inheritance"
            f["interpretation"] = ("P/LP variant found; this tool does not "
                                   "determine the inheritance mode for this gene.")
            _doms, _rec = _inh.dominant_disorders(gene), _inh.recessive_disorder(gene)
            if _doms and _rec and gene not in _DELIBERATELY_UNCLASSIFIED:
                # RC7 D-A-312: ClinGen curates both a dominant and a recessive disorder of the gene (ATM, BRIP1). Which one this variant
                # bears on is not decided here, so the bucket does not move (no value moves); the finding names both and its carrier meaning.
                f["inheritance"] = "AR/AD"
                f["interpretation"] = (f"P/LP variant in a gene ClinGen curates for a dominant disorder ({_doms[0]['disease']}, "
                                       f"{_doms[0]['classification']}) and a recessive one ({_rec['disease']}, {_rec['classification']}); "
                                       "which applies to this variant is not determined here. Confirm in an accredited lab; genetic "
                                       "counseling advised." + _recessive_meaning(f, gene, two_hits))
        _sf_reading(f, two_hits, _xl_text)

    buckets = {"actionable": [], "affected": [], "possible_compound_het": [],
               "carrier": [], "dominant_risk": [], "xlinked": [],
               "uncertain_inheritance": []}
    for f in plp:
        buckets.setdefault(f["category"], []).append(f)
    # sort each bucket by star confidence desc
    for b in buckets.values():
        b.sort(key=lambda x: -x["stars"])

    n_actionable = len(buckets["actionable"])
    return {
        "available": True,
        "n_scanned": n_scanned,
        "n_plp": len(plp),
        "n_actionable": n_actionable,
        "n_carrier": len(buckets["carrier"]),
        "n_xlinked": len(buckets["xlinked"]),
        "n_affected": len(buckets["affected"]) + len(buckets["possible_compound_het"]),
        "n_vus_in_acmg": len(vus_acmg),
        # the screen's reading of the ACMG SF list (v3.3): which findings are on it and whether the list reports them
        "acmg_sf": _sf_summary(plp),
        "n_excluded_0star": len(excluded_0star),
        # 0-star calls in the cornea-linked genes, listed only (never findings, never counted above as reportable)
        "zero_star_noted": [{k: f.get(k) for k in ("gene", "condition", "significance", "zygosity", "chrom", "pos", "ref", "alt", "stars")}
                            for f in excluded_0star if f["gene"] in _ZERO_STAR_NOTED_GENES
                            and _CORNEA_LABEL.search(str(f.get("condition") or ""))],
        "buckets": buckets,
        **({"compound_het_phase": {g: c.as_dict() for g, c in phase_by_gene.items() if c is not None}} if phase_reader is not None else {}),
        "vus_in_acmg": sorted(vus_acmg, key=lambda x: x["gene"]),
        "findings": plp,
        "negative_disclaimer": _NEGATIVE_DISCLAIMER,
        "disclaimer": (
            "Educational screening against ClinVar, NOT a clinical diagnostic "
            "test. A self-/consumer-sequencing VCF is not clinical-grade. Any "
            "finding — especially anything actionable — must be confirmed in an "
            "accredited diagnostic laboratory and discussed with a board-certified "
            "genetic counselor before it means anything for your health."),
    }
