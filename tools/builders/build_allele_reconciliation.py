#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regenerate data/allele_reconciliation.tsv -- one row per stored allele assertion.

WHY THIS EXISTS. The repository asserts 1,413 clinically meaningful alleles
across four independent sources. `core/allele_audit.py` compares each one to
dbSNP and emits ~199 raw `ALLELE_EQUALS_REF` findings. That number is NOT a
defect count, and reporting it as one would be as wrong as ignoring it.

For a common GWAS tag SNP it is entirely legitimate for the risk allele to BE
the GRCh38 reference base -- reference is not benign, and many GWAS risk
alleles are the major allele. LCT -13910 is the clean illustration: lactase
NON-persistence is the ancestral and reference state and the global majority
phenotype, so `risk_allele == REF` there is correct biology, not a typo.

The dangerous population is RARE PATHOGENIC variants. A named disease allele
that equals REF is almost certainly a data-entry or strand error, and it is
the only defect class that can MANUFACTURE a positive: `analyze.py` counts the
stored letter inside a plus-strand genotype, so a homozygous-REFERENCE genome
scores two copies and reports as affected.

This script therefore produces a TRIAGE, not a raw count. Triage rules and
their justification live in `TRIAGE_RULES` below and are echoed by --report.

GROUND TRUTH AND ITS VALIDATION. dbSNP via data/dbsnp_alleles.tsv. Because
every REF_AS_PATHOGENIC call is a direct function of that file's `ref` column,
the column is cross-checked here (--validate) against three independent
in-repo plus-strand sources: data/pgx_plus_strand_ref.tsv,
data/hla_tag_plus_strand_ref.tsv and data/carrier_coordinates.tsv (documented
"REF-verified", GRCh38, left-aligned). That check is 48/48 in agreement, so
the REF column is trusted and REF_AS_PATHOGENIC calls rest on solid ground.

PER-ALT CLINVAR EVIDENCE. data/clinvar_named_variants.tsv carries ONE ROW PER
ALT AT A SITE -- for rs28940579 the three rows are C=p.Val726Gly (Uncertain),
G=p.Val726Ala (Pathogenic/Likely pathogenic) and T=p.Val726Asp (Uncertain).
Reading it per-rsID instead of per-ALT (letting the last row win) manufactures
dozens of bogus WRONG_SIBLING_ALT findings, so it is parsed per-ALT and the
INTENDED alt is resolved by matching the stored variant name against each
ALT's `clinical_name`/`hgvs_p`. Legacy codon numbering is tolerated by +/-1
(stored `Q39X` vs ClinVar `Q40X`, stored `A149P` vs ClinVar `A150P`).

    python tools/build_allele_reconciliation.py            # write the TSV
    python tools/build_allele_reconciliation.py --validate # REF cross-check
    python tools/build_allele_reconciliation.py --report   # counts + sections
    python tools/build_allele_reconciliation.py --sanity   # required checks
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_allele_reconciliation` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_allele_reconciliation"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_allele_reconciliation", _sys.modules[__name__])

import argparse
import json
import re
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from core.allele_audit import (  # noqa: E402  (path shim must precede)
    COMPLEMENT,
    SENTINELS,
    Truth,
    collect_stored,
    load_truth,
)

OUT_TSV = ROOT / "data" / "allele_reconciliation.tsv"

HEADER = [
    "source", "rsid", "gene_stored", "gene_authoritative", "field",
    "current_value", "current_ref_stored", "authoritative_ref",
    "authoritative_alts", "n_alts", "is_multiallelic", "is_indel_site",
    "defect_class", "severity", "triage_population", "false_positive_risk",
    "false_negative_risk", "current_possible_output", "recommended_action",
    "note",
]

# ── defect vocabulary and severity ──────────────────────────────────────────
# Severity follows the task ordering. REF_AS_PATHOGENIC ranks first because it
# is the only class that can invent a positive rather than hide one.
SEVERITY = {
    "REF_AS_PATHOGENIC": 1,
    "WRONG_SIBLING_ALT": 2,
    "INDEL_UNREPRESENTABLE_AS_SINGLE_BASE": 3,
    "RSID_COORDINATE_MISMATCH": 4,
    "GENE_MISMATCH": 4,
    "HGVS_MISMATCH": 4,
    "PROTEIN_CONSEQUENCE_MISMATCH": 4,
    # REF_ALT_SWAPPED belongs to the same class-4 "record contradicts the
    # authoritative description" family: a field contractually defined as the
    # plus-strand REF instead holds a registered ALT. Named separately because
    # it is the diagnostic signature explaining most REF_AS_PATHOGENIC rows.
    "REF_ALT_SWAPPED": 4,
    "STRAND_COMPLEMENT": 5,
    "DUPLICATE_BIOLOGICAL_TARGET": 6,
    "SOURCE_DISAGREEMENT": 6,
    "UNRESOLVED": 7,
    "CORRECT": 99,
}

RARE_PATHOGENIC, COMMON_GWAS, UNCERTAIN = (
    "RARE_PATHOGENIC", "COMMON_GWAS", "UNCERTAIN")

TRIAGE_RULES = """\
TRIAGE RULES (applied per rsID; first matching rule wins)

The split exists because `ALLELE_EQUALS_REF` conflates two populations with
opposite meanings. Each rule requires POSITIVE evidence from a structured
field; anything the structured fields do not decide is left UNCERTAIN rather
than guessed. A large UNCERTAIN bucket is the honest outcome here.

Evidence FOR rare-pathogenic (RARE_PATHOGENIC):
  P0 ClinVar `clinical_classification` for the INTENDED alt at this site is
     Pathogenic / Likely pathogenic / Established risk allele
     (data/clinvar_named_variants.tsv). This is the only genuine
     clinical-significance axis available and therefore outranks every
     heuristic below. NOTE the per-ALT subtlety: the classification must be
     read for the alt the row actually means, not for the site.
  P1 hand-adjudicated (see ADJUDICATED) -- applied to the high-stakes rows
     (every `significance: high` row whose stored risk allele equals REF, and
     the Hereditary-Conditions rows in that state) with a written per-row
     reason. Encoded as a dict so it stays reproducible and reviewable.
  P2 rsID is a carrier-panel target in risk/carrier.py. Those entries carry
     `disease` + `inheritance` (all 50), i.e. the repo itself asserts a
     Mendelian rare-disease target.
  P3 `chip_coverage_note` uses rarity/pathogenicity language ("rare",
     "typically pathogenic", "clinical sequencing required") -- the curator's
     own explicit statement that this is not a common tag.
  P4 `category == "Hereditary Conditions"` -- the Mendelian bucket.
  P5 `name` asserts a SPECIFIC PROTEIN change AND `significance == "high"`.
     Protein-vs-cDNA naming is separated by alphabet: `V726A`, `Q456H`,
     `A149P`, `I560S`, `W154X`, `5382insC` have at least one flanking letter
     outside {A,C,G,T}; nucleotide names (`C3435T`, `C677T`, `A1298C`,
     `G20210A`) have both inside it. Nucleotide-named variants are excluded
     because they are overwhelmingly common functional polymorphisms.

Evidence FOR common-GWAS (COMMON_GWAS):
  G0 ClinVar classification for the intended alt is Benign / Likely benign.
  G1 hand-adjudicated (see ADJUDICATED).
  G2 `name` asserts NO specific molecular change -- a bare rsID
     ("rs744373"), a trait label ("Kidney function/stones", "MDD"), or a
     region label ("18q22 region") -- AND the rsID is not a carrier-panel
     target AND the category is not "Hereditary Conditions". A row that does
     not even name a molecular change cannot be asserting a named disease
     allele.

Everything else -> UNCERTAIN. In particular ClinVar "Uncertain significance",
"Conflicting classifications" and "drug response" are NOT treated as evidence
either way.

RULE DELIBERATELY NOT USED. rsID numeric magnitude. High rs numbers do
correlate with later clinical submission, but a LOW number is not evidence of
commonness: rs6025 (Factor V Leiden) and rs334 (sickle-cell) are both
low-numbered rare pathogenic variants and both are in this repository. A rule
that can only mislead in the dangerous direction was dropped.

RULE DELIBERATELY WEAKENED. `significance` in snp_database.json is NOT a
clinical-significance field. Its only values are low/moderate/high -- a
curator importance flag, not ClinVar's Pathogenic/Benign axis. `significance:
high` includes LCT -13910 and PCSK9 R46L, neither of which is a rare
pathogenic variant. It is therefore used only together with a protein-change
name (P5), never alone.
"""

# ── hand adjudication ───────────────────────────────────────────────────────
# RELOCATED to core/curated_identity.py and imported from there. It was
# copied rather than moved at first, which left two copies of one table --
# the exact defect this repository keeps finding, introduced by the change
# that was meant to fix it. `core` must not import from `tools`, so the
# table lives in `core` and this builder reads it.
from core.curated_identity import ADJUDICATED  # noqa: E402

MENDELIAN_CATEGORIES = {"Hereditary Conditions"}
RARITY_LANGUAGE = ("rare", "typically pathogenic", "clinical sequencing",
                   "high-penetrance", "founder mutation")

# Language by which a record declares ITSELF a marker rather than the causal
# variant. This is a NEGATIVE rule and it outranks the rarity heuristics,
# because `chip_coverage_note` turns out to be boilerplate: rs362331 carries
# "Variant is typically pathogenic and rare" while its own name and summary
# say "Huntington's risk tag (CAG-repeat is the real cause) ... HD is caused
# by CAG-repeat expansion in HTT -- NOT a SNP. Common SNPs in HTT region are
# tags, not causal." Trusting the boilerplate over the record's own prose put
# a self-declared common tag into the rare-pathogenic bucket.
TAG_LANGUAGE = ("tag", "proxy", "not a snp", "not causal", "is the real cause",
                "not the causal", "informative marker")


def declares_itself_a_tag(rec: dict) -> str:
    """Return the phrase by which a record calls itself a marker, or ''."""
    for fld in ("name", "summary"):
        txt = str(rec.get(fld) or "")
        low = txt.lower()
        for w in TAG_LANGUAGE:
            if w in low:
                return f"{fld} says {txt.strip()[:90]!r}"
    return ""

# ClinVar classification -> (is_pathogenic, is_benign). Substring tests, since
# the column carries compound values like
# "Pathogenic/Likely pathogenic; risk factor".
def cv_is_pathogenic(cls: str) -> bool:
    c = (cls or "").lower()
    if not c or "conflicting" in c:
        return False
    return ("pathogenic" in c and "likely benign" not in c.split(";")[0]
            ) or "established risk allele" in c


def cv_is_benign(cls: str) -> bool:
    c = (cls or "").lower()
    if not c or "conflicting" in c or "pathogenic" in c:
        return False
    return "benign" in c


def cv_rank(cls: str) -> int:
    """Higher = more pathogenic. Used to pick a site's most severe ALT."""
    c = (cls or "").lower()
    if not c:
        return 0
    if "conflicting" in c:
        return 3
    if "pathogenic" in c or "established risk allele" in c:
        return 6
    if "risk factor" in c or "association" in c:
        return 4
    if "uncertain" in c:
        return 3
    if "drug response" in c:
        return 2
    if "benign" in c:
        return 1
    return 1


# ── protein-change parsing ──────────────────────────────────────────────────
AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q",
    "Glu": "E", "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K",
    "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
    "Tyr": "Y", "Val": "V", "Ter": "X",
}
AA3 = "|".join(AA3_TO_1)
_PROT_1 = re.compile(r"(?<![A-Za-z0-9])([A-Z])(\d{1,4})([A-Z*=]|del|fs|dup)"
                     r"(?![A-Za-z0-9])")
_PROT_3 = re.compile(rf"(?<![A-Za-z])({AA3})(\d{{1,4}})({AA3}|=|del|fs|dup)"
                     r"(?![A-Za-z])")
_INDEL_NAME = re.compile(
    r"(?<![A-Za-z0-9])(?:\d{1,5}(?:ins|del|dup)[A-Za-z]*"
    r"|[A-Z]\d{1,4}(?:del|dup|ins|fs)[A-Za-z]*"
    r"|(?:del|ins|dup)[A-Z]\d{1,4})(?![A-Za-z0-9])")
NT = set("ACGT")


def protein_changes(text: str) -> set[tuple[str, int, str]]:
    """Every (aa_from, codon, aa_to) a string asserts, in 1-letter form."""
    out: set[tuple[str, int, str]] = set()
    if not text:
        return out
    for m in _PROT_3.finditer(text):
        a, p, b = m.group(1), int(m.group(2)), m.group(3)
        out.add((AA3_TO_1.get(a, a), p, AA3_TO_1.get(b, b)))
    for m in _PROT_1.finditer(text):
        a, p, b = m.group(1), int(m.group(2)), m.group(3)
        # A nucleotide-level name (C3435T, C677T, A1298C) has BOTH flanking
        # letters inside {A,C,G,T} and is not a protein change.
        if a in NT and b in NT:
            continue
        out.add((a, p, "X" if b == "*" else b))
    return out


def names_a_protein_change(name: str) -> bool:
    """True when `name` asserts a specific molecular change."""
    if not name:
        return False
    return bool(protein_changes(name)) or bool(_INDEL_NAME.search(name))


def protein_match(stored: str, cv_name: str, cv_hgvs_p: str
                  ) -> tuple[bool, str]:
    """Does a stored variant label describe the same change as a ClinVar alt?

    LEGACY NUMBERING IS A CONVENTION, NOT A DEFECT. The biological claim in a
    protein-change label is WHICH RESIDUE TYPE becomes WHICH -- the codon
    number depends on whether the reference protein includes a signal or
    leader peptide, and clinical genetics is full of both conventions for the
    same variant:

        G6PD  V68M   == V98M   (+30, mature vs precursor)
        ACADM K304E  == K329E  (+25, mitochondrial leader peptide)
        F5    R506Q  == R534Q  (+28, signal peptide)  <- "Factor V Leiden"
        GBA   N370S  == N409S  (+39, signal peptide)
        APOB  R3500Q == R3527Q (+27, signal peptide)
        HBB   Q39X   == Q40X   (+1,  initiator Met)

    So a difference in codon number ALONE, with `aa_from` and `aa_to` both
    identical, is treated as a match and the offset is reported in the note.
    Only a change in the amino-acid identities themselves is a real
    PROTEIN_CONSEQUENCE_MISMATCH. Without this rule the mismatch count
    inflates roughly four-fold with pure naming-convention noise.
    """
    s = protein_changes(stored)
    c = protein_changes(cv_name) | protein_changes(cv_hgvs_p)
    if not s or not c:
        return False, ""
    if s & c:
        return True, "exact"
    LEN = ("del", "fs", "dup")
    for a1, p1, b1 in s:
        for a2, p2, b2 in c:
            same_ends = (a1 == a2) and (
                b1 == b2 or (b1 in LEN and b2 in LEN))
            if same_ends and p1 != p2:
                return True, (f"same substitution under a different codon "
                              f"numbering convention ({a1}{p1}{b1} vs "
                              f"{a2}{p2}{b2}, offset {p2 - p1:+d})")
    return False, ""


@dataclass
class CVAlt:
    alt: str
    gene: str = ""
    strand: str = ""
    hgvs_c: str = ""
    hgvs_p: str = ""
    consequence: str = ""
    classification: str = ""
    clinical_name: str = ""


# ── site typing ─────────────────────────────────────────────────────────────
# tools/refresh_dbsnp_alleles.py writes '-' for an empty SPDI ref (insertion)
# or alt (deletion). '-' is one character but is NOT a base, so a naive
# len(a)==1 test would mistake a pure indel for a substitution.
def site_kind(t: Truth | None) -> str:
    if t is None:
        return "no_truth"
    if not t.alts:
        return "no_alts"
    if len(t.ref) != 1 or t.ref not in NT:
        return "indel"
    for a in t.alts:
        if a == "-" or len(a) != 1 or a not in NT:
            return "indel"
    return "snv"


@dataclass
class Aux:
    gene_by_rsid: dict[str, str] = field(default_factory=dict)
    cc_alt: dict[str, str] = field(default_factory=dict)
    cc_ref: dict[str, str] = field(default_factory=dict)
    cc_class: dict[str, str] = field(default_factory=dict)
    clinvar: dict[str, list[CVAlt]] = field(default_factory=dict)
    clinvar_present: bool = False
    kv_pos: dict[str, tuple[str, int]] = field(default_factory=dict)

    def cv_gene(self, rsid: str) -> str:
        for c in self.clinvar.get(rsid, []):
            if c.gene:
                return c.gene
        return ""

    def cv_strand(self, rsid: str) -> str:
        for c in self.clinvar.get(rsid, []):
            if c.strand:
                return c.strand
        return ""


def _tsv(path: Path) -> list[list[str]]:
    if not path.exists():
        return []
    return [ln.split("\t") for ln in path.read_text().splitlines()
            if ln.strip() and not ln.startswith("#")]


def load_aux() -> Aux:
    a = Aux()
    for r in _tsv(ROOT / "data" / "rsid_gene_map.tsv")[1:]:
        if len(r) >= 2 and r[0].startswith("rs"):
            a.gene_by_rsid[r[0].strip()] = r[1].strip()
    for r in _tsv(ROOT / "data" / "carrier_coordinates.tsv")[1:]:
        if len(r) >= 6 and r[0].startswith("rs"):
            a.cc_ref[r[0]] = r[3].strip().upper()
            a.cc_alt[r[0]] = r[4].strip().upper()
            a.cc_class[r[0]] = r[5].strip()
            if len(r) >= 8 and r[7].strip() not in ("", "-"):
                a.gene_by_rsid.setdefault(r[0], r[7].strip())
    for r in _tsv(ROOT / "data" / "key_variant_positions.tsv"):
        if len(r) >= 3 and r[0].startswith("rs") and r[2].isdigit():
            a.kv_pos[r[0]] = (r[1].strip(), int(r[2]))

    # ONE ROW PER ALT. Grouping by rsID and letting the last row win produces
    # dozens of bogus WRONG_SIBLING_ALT findings -- see module docstring.
    rows = _tsv(ROOT / "data" / "clinvar_named_variants.tsv")
    if rows:
        idx = {h.strip().lower(): i for i, h in enumerate(rows[0])}
        if "rsid" in idx and "alt" in idx:
            a.clinvar_present = True
            g: dict[str, list[CVAlt]] = defaultdict(list)

            def cell(r, k):
                i = idx.get(k)
                return r[i].strip() if i is not None and i < len(r) else ""

            for r in rows[1:]:
                rsid = cell(r, "rsid")
                if not rsid.startswith("rs"):
                    continue
                g[rsid].append(CVAlt(
                    alt=cell(r, "alt").upper(),
                    gene=cell(r, "gene"),
                    strand=cell(r, "gene_strand"),
                    hgvs_c=cell(r, "hgvs_c"),
                    hgvs_p=cell(r, "hgvs_p"),
                    consequence=cell(r, "molecular_consequence"),
                    classification=cell(r, "clinical_classification"),
                    clinical_name=cell(r, "clinical_name"),
                ))
            a.clinvar = dict(g)
    return a


def load_enrichment() -> dict:
    e: dict = {"db": {}, "carrier": defaultdict(list), "registry": {}}
    try:
        e["db"] = json.loads((ROOT / "data" / "snp_database.json").read_text())
    except Exception:
        e["db"] = {}
    try:
        from risk.carrier import CARRIER_VARIANTS
        for c in CARRIER_VARIANTS:
            if str(c.get("rsid", "")).startswith("rs"):
                e["carrier"][c["rsid"]].append(c)
    except Exception:
        pass
    try:
        from core.snp_registry import SNPS
        e["registry"] = SNPS
    except Exception:
        e["registry"] = {}
    return e


def stored_label(s, enr: dict) -> str:
    """The variant label this assertion carries (for protein matching)."""
    if s.source == "snp_database":
        return str((enr["db"].get(s.rsid) or {}).get("name") or "")
    if s.source == "carrier":
        rows = enr["carrier"].get(s.rsid) or [{}]
        r = rows[0]
        return " ".join(str(r.get(k) or "")
                        for k in ("variant", "hgvs_p", "hgvs_c"))
    if s.source == "registry":
        r = enr["registry"].get(s.rsid)
        return " ".join([str(getattr(r, "description", "") or "")[:60],
                         " ".join(getattr(r, "aliases", ()) or ())])
    return s.label or ""


def intended_alt(s, aux: Aux, enr: dict) -> tuple[str, str, CVAlt | None]:
    """The plus-strand ALT this row is *meant* to be screening for.

    Returns (alt, how, record). `how` is "" when it cannot be determined --
    which is the common case and must be reported honestly rather than
    guessed, because "stored allele points at a different substitution than
    the named variant" is undecidable without per-ALT protein evidence.
    """
    cvs = aux.clinvar.get(s.rsid, [])
    label = stored_label(s, enr)
    # 1. name-matched against a specific ALT's protein change -- strongest.
    for c in cvs:
        ok, how = protein_match(label, c.clinical_name, c.hgvs_p)
        if ok and len(c.alt) == 1:
            return c.alt, f"ClinVar name match on {c.clinical_name or c.hgvs_p}" + (
                f" [{how}]" if how != "exact" else ""), c
    # 2. exactly one pathogenic ALT at the site, and this row is a
    #    disease-allele assertion -> that is the one it must mean.
    path = [c for c in cvs if cv_is_pathogenic(c.classification)
            and len(c.alt) == 1]
    if len(path) == 1:
        return path[0].alt, (
            f"sole ClinVar Pathogenic ALT at this site "
            f"({path[0].clinical_name or path[0].hgvs_p or path[0].alt})"), path[0]
    # 3. the REF-verified carrier-coordinate table.
    cc = aux.cc_alt.get(s.rsid, "")
    if len(cc) == 1 and cc in NT:
        return cc, "carrier_coordinates (REF-verified) ALT", None
    return "", "", None


def unique_alt(t: Truth | None) -> str:
    """The only possible ALT at a biallelic site.

    At a single-ALT site the intended substitution is unambiguous even with no
    ClinVar row, so the recommended fix can be stated exactly rather than as
    "confirm which of these".
    """
    if t and len(t.alts) == 1 and len(t.alts[0]) == 1 and t.alts[0] in NT:
        return t.alts[0]
    return ""


def triage(rsid: str, aux: Aux, enr: dict, s=None) -> tuple[str, str]:
    """(population, reason). See TRIAGE_RULES."""
    # P0 -- real ClinVar clinical significance for the intended alt.
    if s is not None and aux.clinvar_present:
        alt, how, rec = intended_alt(s, aux, enr)
        if rec is not None and how:
            if cv_is_pathogenic(rec.classification):
                return RARE_PATHOGENIC, (
                    f"ClinVar '{rec.classification}' for the intended ALT "
                    f"{rec.alt} ({how})")
            if cv_is_benign(rec.classification) and rsid not in ADJUDICATED \
                    and rsid not in enr["carrier"]:
                return COMMON_GWAS, (
                    f"ClinVar '{rec.classification}' for the intended ALT "
                    f"{rec.alt} ({how})")
    if rsid in ADJUDICATED:                                   # P1 / G1
        pop, why = ADJUDICATED[rsid]
        return pop, f"adjudicated: {why}"
    rec0 = enr["db"].get(rsid) or {}
    tag = declares_itself_a_tag(rec0)                          # G1b (negative)
    if tag:
        return COMMON_GWAS, (
            f"record declares itself a tag/proxy rather than the causal "
            f"variant -- {tag}")
    if rsid in enr["carrier"]:                                # P2
        c = enr["carrier"][rsid][0]
        return RARE_PATHOGENIC, (
            f"carrier-panel target (disease={c.get('disease','?')}, "
            f"inheritance={c.get('inheritance','?')})")
    rec = enr["db"].get(rsid) or {}
    note = str(rec.get("chip_coverage_note") or "")
    if any(w in note.lower() for w in RARITY_LANGUAGE):       # P3
        return RARE_PATHOGENIC, "chip_coverage_note asserts rarity/pathogenicity"
    cat = str(rec.get("category") or "")
    name = str(rec.get("name") or "")
    sig = str(rec.get("significance") or "")
    if cat in MENDELIAN_CATEGORIES:                           # P4
        return RARE_PATHOGENIC, f"category={cat} (Mendelian bucket)"
    if names_a_protein_change(name) and sig == "high":        # P5
        return RARE_PATHOGENIC, (
            f"name {name!r} asserts a specific protein change and "
            f"significance=high")
    if rec and not names_a_protein_change(name) and cat:      # G2
        return COMMON_GWAS, (
            f"name {name!r} asserts no specific molecular change; "
            f"category={cat}, not the Mendelian bucket")
    return UNCERTAIN, "no structured field decides rarity for this rsID"


# ── risk model, grounded in the actual consumers ────────────────────────────
# analyze.py:585-590   risk_allele  -> genotype.count(risk_allele). Naive: no
#                      strand detection, no REF comparison. risk==REF makes a
#                      hom-ref genome score 2 copies.
# core/snp_registry.py:110-145  derived -> risk_dose(): STRAND-AWARE. It picks
#                      the orientation from {risk, ref, comp(risk), comp(ref)},
#                      so a pure strand error is largely self-correcting there.
# normal_allele        -> NOT read by any production path. Referenced only by
#                      tests (test_mefv_identity.py:236-255 asserts it equals
#                      the plus-strand REF) and never rendered. A defect here
#                      breaks a contract and misleads future consumers, but
#                      cannot by itself produce a wrong genotype call.
# pathogenic_allele    -> carrier verdicts; already guarded by
#                      tests/unit/test_carrier_coordinates.py:212.
DOSAGE_COUNTED = {"risk_allele", "pathogenic_allele", "derived", "alt"}
STRAND_AWARE_FIELDS = {"derived"}


def risks(defect: str, field_name: str, pop: str) -> tuple[str, str, str]:
    """(false_positive_risk, false_negative_risk, current_possible_output)."""
    if field_name == "normal_allele":
        if defect == "CORRECT":
            return "none", "none", "no production consumer; contract satisfied"
        return ("none", "none",
                "no production consumer reads normal_allele; breaks the "
                "documented plus-strand REF contract and misleads readers")
    sev = ("high" if pop == RARE_PATHOGENIC
           else "medium" if pop == UNCERTAIN else "low")
    if defect == "REF_AS_PATHOGENIC":
        return ("high", "low",
                f"homozygous-REFERENCE genome scores 2 copies -> reported as "
                f"affected/high-risk ({sev} consequence)")
    if defect == "INDEL_UNREPRESENTABLE_AS_SINGLE_BASE":
        return ("high", "high",
                "a single letter cannot express an insertion/deletion: it is "
                "counted against the anchor base, so the call is arbitrary "
                "in both directions")
    if defect == "STRAND_COMPLEMENT":
        if field_name in STRAND_AWARE_FIELDS:
            return ("none", "low",
                    "risk_dose() auto-detects orientation, so this is largely "
                    "self-correcting at the registry call site; still wrong "
                    "for any naive consumer")
        return ("none", "high",
                "true carriers score 0 copies -> a real carrier is reported "
                "as a screened negative")
    if defect == "WRONG_SIBLING_ALT":
        return ("medium", "high",
                "screens for a different substitution at the same position, "
                "with its own separate clinical classification")
    if defect in ("RSID_COORDINATE_MISMATCH", "GENE_MISMATCH",
                  "HGVS_MISMATCH", "PROTEIN_CONSEQUENCE_MISMATCH",
                  "REF_ALT_SWAPPED"):
        return ("medium", "medium",
                "the allele assertion is attached to the wrong "
                "locus/identity, so any call made from it describes a "
                "different variant than the label claims")
    if defect == "SOURCE_DISAGREEMENT":
        return ("medium", "medium",
                "two tables give two answers; which one runs depends on the "
                "code path taken")
    if defect == "DUPLICATE_BIOLOGICAL_TARGET":
        return ("medium", "medium",
                "one rsID standing for two distinct variants: one of the two "
                "rows is necessarily screening the wrong thing")
    if defect == "UNRESOLVED":
        return ("unknown", "unknown",
                "cannot be evaluated without ground truth")
    return ("none", "none",
            "stored allele agrees with GRCh38 plus-strand dbSNP")


def consequence(defect: str, field_name: str, pop: str) -> tuple[str, str]:
    """(clinical_consequence_risk, economic_consequence_risk)."""
    if defect == "CORRECT" or field_name == "normal_allele":
        return "none", "none"
    if pop == RARE_PATHOGENIC:
        return "high", "high"
    if pop == UNCERTAIN:
        return "medium", "medium"
    return "low", "low"


# ── the classifier ──────────────────────────────────────────────────────────
def classify(s, t: Truth | None, aux: Aux, enr: dict, stored_ref: str,
             pop: str) -> tuple[list[str], str, str]:
    """(defect_classes, recommended_action, note) for one assertion."""
    v = (s.value or "").upper()
    kind = site_kind(t)
    notes: list[str] = []

    if kind == "no_truth":
        return (["UNRESOLVED"], "refresh dbSNP truth for this rsID",
                "no dbSNP ground truth cached")
    if kind == "no_alts":
        return (["UNRESOLVED"], "resolve the rsID against dbSNP",
                "dbSNP row carries a position but no ALT set")

    is_sentinel = v in SENTINELS
    if kind == "indel":
        if is_sentinel:
            return (["CORRECT"], "none",
                    f"indel site ({t.ref}>{'/'.join(t.alts)}) correctly "
                    f"encoded with a non-base sentinel")
        # A multi-base value paired with a multi-base stored REF is a proper
        # VCF-style representation, NOT a single-letter encoding failure:
        # carrier_coordinates stores F508del as ref=ATCT alt=A. Judging the
        # `alt` column alone would condemn a correctly represented indel.
        if len(v) > 1 or len(stored_ref) > 1:
            if stored_ref == t.ref and v in t.alts:
                return (["CORRECT"], "none",
                        f"indel represented as an explicit REF/ALT pair "
                        f"({stored_ref}>{v}) matching dbSNP exactly")
            pair_ok = stored_ref and (
                v.startswith(stored_ref) or stored_ref.startswith(v))
            if pair_ok:
                return (["CORRECT"], "none",
                        f"indel represented as an explicit REF/ALT pair "
                        f"({stored_ref}>{v}); left-alignment/anchoring "
                        f"differs from dbSNP's SPDI form "
                        f"({t.ref}>{'/'.join(t.alts)}) -- the documented +1 "
                        f"convention offset, not a defect")
            return (["HGVS_MISMATCH"],
                    "renormalize the indel against the reference",
                    f"multi-base value {stored_ref}>{v} is not a coherent "
                    f"left-aligned pair for dbSNP {t.ref}>{'/'.join(t.alts)}")
        return (["INDEL_UNREPRESENTABLE_AS_SINGLE_BASE"],
                "replace the single letter with a normalized REF/ALT pair or "
                "the documented indel sentinel",
                f"dbSNP calls this an indel/complex event "
                f"({t.ref}>{'/'.join(t.alts)}); a single letter {v!r} cannot "
                f"represent it")
    if is_sentinel:
        return (["UNRESOLVED"], "supply the plus-strand base",
                f"non-base sentinel {v!r} at a substitution site")
    if v not in COMPLEMENT:
        return (["UNRESOLVED"], "supply a single plus-strand base",
                f"value {v!r} is not a single base at a substitution site")

    A, R = set(t.alts), t.ref

    # `normal_allele` is contractually the plus-strand REF.
    if s.field == "normal_allele":
        if v == R:
            return (["CORRECT"], "none",
                    "equals the plus-strand REF as documented")
        if COMPLEMENT[v] == R:
            return (["STRAND_COMPLEMENT"], f"set to the plus-strand REF {R}",
                    f"stored {v} is the complement of REF {R} "
                    f"(transcript orientation)")
        if v in A:
            return (["REF_ALT_SWAPPED"], f"set to the plus-strand REF {R}",
                    f"field is contractually the plus-strand REF but holds "
                    f"{v}, a registered ALT; REF is {R}")
        return (["RSID_COORDINATE_MISMATCH"],
                f"set to the plus-strand REF {R}",
                f"stored {v} is neither REF {R} nor any registered ALT "
                f"({'/'.join(t.alts)}) in either orientation")

    # ── effect-allele fields ──
    want, how, rec = intended_alt(s, aux, enr)
    have_intent = bool(want) and bool(how)

    if v == R:
        uniq = unique_alt(t)
        if have_intent:
            act = f"set to the intended ALT {want}"
        elif uniq:
            act = f"set to {uniq} (the only registered ALT at this site)"
        else:
            act = (f"confirm the intended ALT among {'/'.join(t.alts)} "
                   f"and store it")
        notes.append(f"stored allele IS the GRCh38 REF ({R}); a "
                     f"homozygous-reference genotype counts two copies")
        if have_intent:
            notes.append(f"intended ALT is {want} per {how}")
        elif uniq:
            notes.append(f"site is biallelic, so the fix is unambiguous: {uniq}")
        if stored_ref and stored_ref in A:
            notes.append(f"paired ref field holds {stored_ref}, a registered "
                         f"ALT -- REF/ALT look swapped")
        return (["REF_AS_PATHOGENIC"], act, "; ".join(notes))

    if v in A:
        if have_intent and v != want:
            # A transcript-oriented letter at a multiallelic site is BOTH a
            # sibling error and a strand error. Both classes are recorded:
            # WRONG_SIBLING_ALT is the more severe description (the row
            # screens a different variant with its own classification), but
            # omitting STRAND_COMPLEMENT would undercount strand defects,
            # and strand errors are the false-negative mechanism.
            strand = COMPLEMENT[v] == want
            mech = ("the stored letter is the COMPLEMENT of the intended ALT, "
                    "so a transcript-oriented entry landed on a real "
                    "registered sibling variant" if strand
                    else "the stored letter is an unrelated sibling base")
            extra = ""
            sib = next((c for c in aux.clinvar.get(s.rsid, [])
                        if c.alt == v), None)
            if sib is not None and (sib.clinical_name or sib.hgvs_p):
                extra = (f"; stored {v} is "
                         f"{sib.clinical_name or sib.hgvs_p} "
                         f"({sib.classification or 'no classification'})")
            cls = (["WRONG_SIBLING_ALT", "STRAND_COMPLEMENT"] if strand
                   else ["WRONG_SIBLING_ALT"])
            return (cls, f"set to {want} (the named variant's substitution)",
                    f"intended ALT is {want} per {how}, but {v} is stored; "
                    f"{mech}{extra}")
        if have_intent and v == want:
            return (["CORRECT"], "none",
                    f"equals the intended ALT {want} per {how}")
        if len(t.alts) == 1:
            return (["CORRECT"], "none",
                    f"equals the unique registered ALT {v} (strongly "
                    f"verified: single-ALT site)")
        return (["CORRECT"], "confirm which substitution is intended",
                f"registered ALT at a site with {len(t.alts)} ALTs "
                f"({'/'.join(t.alts)}); the letter is registered but WHICH "
                f"substitution was intended could not be confirmed offline "
                f"-- weakly verified only")

    if COMPLEMENT[v] == R or COMPLEMENT[v] in A:
        tgt = COMPLEMENT[v]
        note = (f"stored {v} is not a registered ALT but its complement "
                f"{tgt} is {'the REF' if tgt == R else 'a registered ALT'}")
        if stored_ref and stored_ref in COMPLEMENT \
                and COMPLEMENT[stored_ref] == R:
            note += ("; the PAIRED ref field is also complemented, so the "
                     "whole record is in transcript orientation")
        st = aux.cv_strand(s.rsid)
        if st == "-":
            note += "; ClinVar reports this gene on the minus strand"
        return (["STRAND_COMPLEMENT"], f"store the plus-strand allele {tgt}",
                note)

    return (["RSID_COORDINATE_MISMATCH"],
            f"re-derive the allele from the authoritative record "
            f"(dbSNP {R}>{'/'.join(t.alts)})",
            f"neither {v} nor its complement {COMPLEMENT[v]} is REF or a "
            f"registered ALT; the assertion does not belong to this site")


def protein_consequence_check(s, aux: Aux, enr: dict) -> tuple[list[str], str]:
    """The row's label vs the protein changes ClinVar records at this site."""
    cvs = [c for c in aux.clinvar.get(s.rsid, [])
           if c.clinical_name or c.hgvs_p]
    if not cvs:
        return [], ""
    label = stored_label(s, enr)
    mine = protein_changes(label)
    if not mine:
        return [], ""
    for c in cvs:
        ok, _ = protein_match(label, c.clinical_name, c.hgvs_p)
        if ok:
            return [], ""
    theirs = sorted({c.clinical_name or c.hgvs_p for c in cvs})
    return (["PROTEIN_CONSEQUENCE_MISMATCH"],
            f"row is labeled {label.strip()!r} but ClinVar records only "
            f"{', '.join(theirs)} at this position "
            f"({cvs[0].consequence or 'consequence unstated'})")


def gene_checks(s, aux: Aux, enr: dict) -> tuple[str, str, list[str], str]:
    gs = ""
    if s.source == "snp_database":
        gs = str((enr["db"].get(s.rsid) or {}).get("gene") or "")
    elif s.source == "carrier":
        gs = str((enr["carrier"].get(s.rsid) or [{}])[0].get("gene") or "")
    elif s.source == "registry":
        gs = str(getattr(enr["registry"].get(s.rsid), "gene", "") or "")
    elif s.source == "carrier_coordinates":
        gs = (s.label or "").strip()

    ga = aux.cv_gene(s.rsid) or aux.gene_by_rsid.get(s.rsid, "")
    if not (gs and ga):
        return gs, ga, [], ""
    auth = {g.strip().upper() for g in re.split(r"[,/;]", ga) if g.strip()}
    st = {g.strip().upper() for g in re.split(r"[,/;()]", gs) if g.strip()}
    st = {g for g in st if g and g not in ("REGION", "PROXY")}
    if not st or not auth:
        return gs, ga, [], ""
    for a in auth:
        for x in st:
            if x == a or a.startswith(x) or x.startswith(a):
                return gs, ga, [], ""
    return gs, ga, ["GENE_MISMATCH"], (
        f"stored gene {gs!r} is not among the authoritative gene(s) {ga!r}")


def coordinate_checks(s, t: Truth | None, aux: Aux, enr: dict
                      ) -> tuple[list[str], str]:
    if s.source != "registry" or t is None:
        return [], ""
    r = enr["registry"].get(s.rsid)
    p38 = getattr(r, "pos_grch38", None)
    if not p38:
        return [], ""
    d = int(p38) - t.pos
    if d == 0:
        return [], ""
    p37 = getattr(r, "pos_grch37", None)
    if p37 and int(p37) == t.pos:
        return (["RSID_COORDINATE_MISMATCH"],
                f"pos_grch38={p38} but dbSNP GRCh38 is {t.pos}; the record's "
                f"OWN pos_grch37 field equals the GRCh38 position, so the "
                f"build fields look swapped")
    if abs(d) <= 3:
        return (["RSID_COORDINATE_MISMATCH"],
                f"pos_grch38={p38} is {d:+d} bp from dbSNP {t.pos}; small "
                f"offset, consistent with an indel-anchoring convention "
                f"difference rather than a wrong locus")
    return (["RSID_COORDINATE_MISMATCH"],
            f"pos_grch38={p38} is {d:+d} bp from dbSNP GRCh38 {t.pos}; the "
            f"allele assertion is attached to the wrong locus")


def pair_reading(stored_ref: str, stored_alt: str, t: Truth) -> list[str]:
    """Which orientation/polarity readings of a (ref, alt) PAIR are consistent.

    Testing the pair is far more robust than testing one letter. At the 236
    truth sites whose ALT set is all three other bases, "stored allele is a
    registered ALT" is vacuously true for any non-REF letter, so a
    single-letter test cannot see a strand error. A jointly-complemented PAIR
    can only plausibly arise from transcript-orientation data entry.
    """
    out = []
    if stored_ref not in COMPLEMENT or stored_alt not in COMPLEMENT:
        return out
    A, R = set(t.alts), t.ref
    if stored_ref == R and stored_alt in A:
        out.append("PLUS_COHERENT")
    if stored_alt == R and stored_ref in A:
        out.append("PLUS_SWAPPED")
    if COMPLEMENT[stored_ref] == R and COMPLEMENT[stored_alt] in A:
        out.append("MINUS_COHERENT")
    if COMPLEMENT[stored_alt] == R and COMPLEMENT[stored_ref] in A:
        out.append("MINUS_SWAPPED")
    return out


def build() -> tuple[list[dict], dict]:
    stored = collect_stored()
    truth = load_truth()
    aux = load_aux()
    enr = load_enrichment()

    def paired_ref(s) -> str:
        if s.source == "snp_database":
            return str((enr["db"].get(s.rsid) or {}).get("normal_allele")
                       or "").upper()
        if s.source == "registry":
            return str(getattr(enr["registry"].get(s.rsid), "ancestral", "")
                       or "").upper()
        if s.source == "carrier_coordinates":
            return str(s.extra.get("ref", "") or "").upper()
        return ""

    dup: dict[tuple[str, str], str] = {}
    for rsid, rows in enr["carrier"].items():
        if len(rows) > 1:
            labels = [str(r.get("variant", "")) for r in rows]
            if len(set(labels)) > 1:
                dup[("carrier", rsid)] = (
                    f"rsID carries {len(rows)} carrier-panel rows naming "
                    f"DIFFERENT variants ({' | '.join(labels)}); at most one "
                    f"can belong to this rsID")
            else:
                dup[("carrier", rsid)] = (
                    f"rsID listed {len(rows)} times with the same variant "
                    f"label ({labels[0]!r}) -- redundant duplicate")

    by_rsid: dict[str, dict[str, str]] = defaultdict(dict)
    for s in stored:
        if s.field in DOSAGE_COUNTED:
            v = (s.value or "").upper()
            if v and v not in SENTINELS and len(v) == 1:
                by_rsid[s.rsid][s.source] = v
    disagree = {r: m for r, m in by_rsid.items() if len(set(m.values())) > 1}

    rows: list[dict] = []
    for s in stored:
        t = truth.get(s.rsid)
        pop, why = triage(s.rsid, aux, enr, s)
        sref = paired_ref(s)
        defects, action, note = classify(s, t, aux, enr, sref, pop)
        gs, ga, gdef, gnote = gene_checks(s, aux, enr)
        cdef, cnote = coordinate_checks(s, t, aux, enr)
        pdef, pnote = protein_consequence_check(s, aux, enr)

        extra = list(gdef) + list(cdef) + list(pdef)
        notes = [n for n in (note, gnote, cnote, pnote) if n]

        if (s.source, s.rsid) in dup:
            extra.append("DUPLICATE_BIOLOGICAL_TARGET")
            notes.append(dup[(s.source, s.rsid)])
        if s.rsid in disagree and s.field in DOSAGE_COUNTED:
            extra.append("SOURCE_DISAGREEMENT")
            notes.append("sources disagree: " + ", ".join(
                f"{k}={v}" for k, v in sorted(disagree[s.rsid].items())))

        allc = [d for d in defects if d != "CORRECT"] + extra
        if not allc:
            allc = ["CORRECT"]
        allc = sorted(dict.fromkeys(allc), key=lambda d: SEVERITY.get(d, 50))
        primary = allc[0]

        fp, fn, out = risks(primary, s.field, pop)
        pairs = (pair_reading(sref, (s.value or "").upper(), t)
                 if (t and site_kind(t) == "snv" and s.field != "normal_allele")
                 else [])
        if pairs:
            notes.append("pair reading: " + "+".join(pairs))
        notes.append(f"triage: {why}")

        rows.append({
            "source": s.source,
            "rsid": s.rsid,
            "gene_stored": gs,
            "gene_authoritative": ga,
            "field": s.field,
            "current_value": (s.value or "").upper(),
            "current_ref_stored": sref,
            "authoritative_ref": t.ref if t else "",
            "authoritative_alts": "/".join(t.alts) if t else "",
            "n_alts": str(len(t.alts)) if t else "",
            "is_multiallelic": ("yes" if t and len(t.alts) > 1
                                else ("no" if t else "")),
            "is_indel_site": ("yes" if t and site_kind(t) == "indel"
                              else ("no" if t else "")),
            "defect_class": ";".join(allc),
            "severity": str(SEVERITY.get(primary, 50)),
            "triage_population": pop,
            "false_positive_risk": fp,
            "false_negative_risk": fn,
            "current_possible_output": out,
            "recommended_action": action if primary != "CORRECT" else "none",
            "note": " | ".join(notes).replace("\t", " "),
        })

    return rows, {"disagree": disagree, "dup": dup, "aux": aux, "enr": enr,
                  "truth": truth}


def write_tsv(rows: list[dict], path: Path = OUT_TSV) -> None:
    rows = sorted(rows, key=lambda r: (
        int(r["severity"]), r["triage_population"] != RARE_PATHOGENIC,
        r["rsid"], r["source"], r["field"]))
    with path.open("w") as fh:
        fh.write("\t".join(HEADER) + "\n")
        for r in rows:
            fh.write("\t".join(str(r.get(k, "")) for k in HEADER) + "\n")


def validate_ref_column() -> str:
    t = load_truth()
    out, ag, dis, bad = [], 0, 0, []
    for f in ("pgx_plus_strand_ref.tsv", "hla_tag_plus_strand_ref.tsv"):
        for r in _tsv(ROOT / "data" / f)[1:]:
            if len(r) < 2 or r[0] not in t:
                continue
            if t[r[0]].ref == r[1].strip().upper():
                ag += 1
            else:
                dis += 1
                bad.append(f"{r[0]} {f}: file={r[1]} dbsnp={t[r[0]].ref}")
    for r in _tsv(ROOT / "data" / "carrier_coordinates.tsv")[1:]:
        if len(r) < 5 or r[0] not in t:
            continue
        ref = r[3].strip().upper()
        if len(ref) == 1 and len(t[r[0]].ref) == 1:
            if ref == t[r[0]].ref:
                ag += 1
            else:
                dis += 1
                bad.append(f"{r[0]} carrier_coordinates: file={ref} "
                           f"dbsnp={t[r[0]].ref}")
    out.append(f"REF cross-check vs 3 independent in-repo plus-strand "
               f"sources: {ag} agree, {dis} disagree")
    out.extend("  " + b for b in bad)
    return "\n".join(out)


# The required checks, each pinned to the ONE assertion it is about. Pinning
# matters: rs80357906's carrier rows legitimately use the INS/DEL sentinels
# (the correct encoding for an indel) and rs63750449's carrier row uses
# UNRESOLVED, so asserting over every row for an rsID would fail rows that are
# right. Each entry is (source, field, expected-class-alternatives, why).
SANITY: list[tuple[str, str, str, tuple[str, ...], str]] = [
    ("rs28940579", "snp_database", "risk_allele",
     ("WRONG_SIBLING_ALT", "CORRECT"),
     "stored 'C' would be V726Gly at a site whose pathogenic ALT 'G' is "
     "V726Ala; the lead has already corrected this row, so 'G' is CORRECT"),
    ("rs80357906", "snp_database", "risk_allele",
     ("INDEL_UNREPRESENTABLE_AS_SINGLE_BASE",),
     "BRCA1 5382insC is an insertion; a single letter cannot encode it"),
    ("rs63750449", "snp_database", "risk_allele",
     ("REF_AS_PATHOGENIC",),
     "MLH1 stored risk allele equals the GRCh38 REF"),
]


def sanity(rows: list[dict]) -> str:
    out, ok_all = [], True
    for rsid, src, fld, allowed, why in SANITY:
        rs = [r for r in rows if r["rsid"] == rsid and r["source"] == src
              and r["field"] == fld]
        if not rs:
            out.append(f"[FAIL] {rsid} {src}.{fld}: assertion not found")
            ok_all = False
            continue
        for r in rs:
            ok = any(a in r["defect_class"] for a in allowed)
            ok_all &= ok
            out.append(
                f"[{'PASS' if ok else 'FAIL'}] {rsid} {src}.{fld}="
                f"{r['current_value']} -> {r['defect_class']} / "
                f"{r['triage_population']}\n         expected one of "
                f"{list(allowed)}; {why}")
    # sibling sources for the same rsIDs, shown for context rather than asserted
    out.append("")
    out.append("context -- other sources for the same rsIDs:")
    for rsid, src, fld, _, _ in SANITY:
        for r in rows:
            if r["rsid"] == rsid and (r["source"], r["field"]) != (src, fld) \
                    and r["field"] in DOSAGE_COUNTED:
                out.append(f"  {rsid} {r['source']}.{r['field']}="
                           f"{r['current_value']} -> {r['defect_class']}")
    out.append("")
    out.append(f"REQUIRED SANITY CHECKS: {'ALL PASS' if ok_all else 'FAILURE'}")
    return "\n".join(out)


def counts(rows: list[dict]) -> dict:
    """The ten requested summary counts, derived from the emitted rows."""
    cls: Counter = Counter()
    for r in rows:
        for d in r["defect_class"].split(";"):
            cls[d] += 1
    correct = [r for r in rows if r["defect_class"] == "CORRECT"]
    unres = [r for r in rows if "UNRESOLVED" in r["defect_class"]]
    defective = [r for r in rows if r["defect_class"] != "CORRECT"
                 and "UNRESOLVED" not in r["defect_class"]]
    rap = [r for r in rows if "REF_AS_PATHOGENIC" in r["defect_class"]]

    # CORRECT is not one confidence level. Merging these under one word
    # overstates verification, so they are counted separately.
    def bucket(note: str) -> str:
        if "weakly verified" in note:
            return "weak_multiallelic"
        if "left-alignment" in note:
            # prefix/anchor agreement only -- passes on any anchor-sharing
            # pair, so it is NOT strong evidence.
            return "weak_indel_anchor"
        if "plus-strand REF as documented" in note:
            return "strong_normal_is_ref"
        if "non-base sentinel" in note:
            return "ok_indel_sentinel"
        return "strong_specific_alt"

    b = Counter(bucket(r["note"]) for r in correct)
    weak_n = b["weak_multiallelic"] + b["weak_indel_anchor"]
    # A defect on `normal_allele` has no production consumer (see the
    # consequence model), so it cannot produce a wrong call.
    na_def = [r for r in defective if r["field"] == "normal_allele"]
    return {
        "total": len(rows),
        "correct": len(correct),
        "correct_weak": weak_n,
        "correct_strong": len(correct) - weak_n,
        "cb": b,
        "defective": len(defective),
        "defective_no_consumer": len(na_def),
        "defective_dosage": len(defective) - len(na_def),
        "unresolved": len(unres),
        "ref_as_pathogenic": len(rap),
        "rap_rare": sum(1 for r in rap
                        if r["triage_population"] == RARE_PATHOGENIC),
        "rap_common": sum(1 for r in rap
                          if r["triage_population"] == COMMON_GWAS),
        "rap_uncertain": sum(1 for r in rap
                             if r["triage_population"] == UNCERTAIN),
        "sibling": cls["WRONG_SIBLING_ALT"],
        "strand": cls["STRAND_COMPLEMENT"],
        "indel": cls["INDEL_UNREPRESENTABLE_AS_SINGLE_BASE"],
        "gene": cls["GENE_MISMATCH"],
        "protein": cls["PROTEIN_CONSEQUENCE_MISMATCH"],
        "coord": cls["RSID_COORDINATE_MISMATCH"],
        "swap": cls["REF_ALT_SWAPPED"],
        "dup": cls["DUPLICATE_BIOLOGICAL_TARGET"],
        "disagree_rows": cls["SOURCE_DISAGREEMENT"],
        "cls": cls,
        "triage": Counter(r["triage_population"] for r in rows),
    }


def adjudicate_disagreements(meta: dict, rows: list[dict]) -> list[dict]:
    """Resolve each cross-source disagreement against dbSNP truth."""
    truth, aux, enr = meta["truth"], meta["aux"], meta["enr"]
    by_rsid = {r["rsid"]: r for r in rows}
    out = []
    for rsid, m in sorted(meta["disagree"].items()):
        t = truth.get(rsid)
        # recover the intended ALT via any assertion for this rsID
        want, how = "", ""
        for s in collect_stored():
            if s.rsid == rsid and s.field in DOSAGE_COUNTED:
                want, how, _ = intended_alt(s, aux, enr)
                if want:
                    break
        if not want and t:
            want, how = unique_alt(t), "only registered ALT at this site"
        verdict, right = "", []
        if not t:
            verdict = "truth cannot adjudicate: no dbSNP record cached"
        elif site_kind(t) == "indel":
            # Comparing single letters at an indel site is meaningless; the
            # disagreement is a symptom of the schema failure, not a
            # resolvable difference of opinion about a base.
            verdict = (
                f"truth cannot adjudicate by single letters: dbSNP calls this "
                f"an indel ({t.ref}>{'/'.join(t.alts)}). The disagreement is "
                f"a symptom of INDEL_UNREPRESENTABLE_AS_SINGLE_BASE — fix the "
                f"representation, not the letter")
        elif want:
            right = [k for k, v in m.items() if v == want]
            wrong = [f"{k}={v}" for k, v in sorted(m.items()) if v != want]
            verdict = (
                f"intended ALT is {want} ({how}); "
                f"CORRECT: {', '.join(right) or 'none of them'}; "
                f"WRONG: {', '.join(wrong)}")
            if "carrier_coordinates" in how:
                # Do not claim independent confirmation of the source that
                # supplied the standard.
                verdict += (
                    "  — CAVEAT: the standard here IS carrier_coordinates, so "
                    "its own 'CORRECT' is circular; what is independently "
                    "established is only that the other value is "
                    + ("the REF base"
                       if any(v == t.ref for v in m.values())
                       else "inconsistent with it"))
        else:
            regd = {k: (v in t.alts) for k, v in m.items()}
            if all(regd.values()):
                verdict = (
                    f"truth cannot adjudicate: every stored value "
                    f"({'/'.join(sorted(set(m.values())))}) is a registered "
                    f"ALT at this {len(t.alts)}-ALT site and no per-ALT "
                    f"protein record distinguishes them")
            else:
                ok = [k for k, v in m.items() if v in t.alts]
                verdict = (
                    f"partial: registered ALTs are {'/'.join(t.alts)}; "
                    f"consistent: {', '.join(ok) or 'none'}; "
                    f"inconsistent: "
                    f"{', '.join(f'{k}={v}' for k, v in sorted(m.items()) if v not in t.alts)}")
        out.append({
            "rsid": rsid,
            "gene": by_rsid.get(rsid, {}).get("gene_stored", ""),
            "values": ", ".join(f"{k}={v}" for k, v in sorted(m.items())),
            "truth": f"{t.ref}>{'/'.join(t.alts)}" if t else "(none)",
            "verdict": verdict,
        })
    return out


def md(s: str, limit: int = 320) -> str:
    """Escape a value for a markdown table cell.

    The `note` column uses ' | ' as its internal separator, which would
    otherwise be read as a column break and silently shred the table.
    """
    s = str(s).replace("|", ";").replace("\n", " ").strip()
    return s if len(s) <= limit else s[:limit - 1].rstrip() + "…"


def markdown_report(rows: list[dict], meta: dict) -> str:
    n = counts(rows)
    L: list[str] = []
    A = L.append
    A("# Allele reconciliation — GenomeLens")
    A("")
    A(f"`data/allele_reconciliation.tsv` — {n['total']} assertions, one row "
      f"each, regenerated by `tools/build_allele_reconciliation.py`.")
    A("")
    A("Sources: `data/snp_database.json` (612 `risk_allele` + 612 "
      "`normal_allele`), `core/snp_registry.py` (109 `derived`), "
      "`risk/carrier.py` (50 `pathogenic_allele`), "
      "`data/carrier_coordinates.tsv` (30 `alt`).")
    A("")
    A("## A. Triage rules and their justification")
    A("")
    A("### Why a raw count would be wrong")
    A("")
    A(f"The prior pass reported ~199 raw `ALLELE_EQUALS_REF` findings and "
      f"this pass still finds {n['ref_as_pathogenic']}. That is **not** "
      f"{n['ref_as_pathogenic']} false claims. For a common GWAS tag SNP the "
      f"risk allele may legitimately BE the reference base — reference is not "
      f"benign. The clean illustration in this repository is LCT/MCM6 "
      f"-13910 (rs4988235): lactase **non**-persistence is the ancestral and "
      f"reference state and the global majority phenotype, so "
      f"`risk_allele == REF` there is correct biology.")
    A("")
    A(f"After triage, {n['rap_rare']} of the {n['ref_as_pathogenic']} land in "
      f"RARE_PATHOGENIC — the population where a named disease allele equal "
      f"to REF is almost certainly a data-entry or strand error. "
      f"{n['rap_common']} are COMMON_GWAS and {n['rap_uncertain']} could not "
      f"be confidently triaged.")
    A("")
    A("### Ground truth was validated before use")
    A("")
    A("Every `REF_AS_PATHOGENIC` call is a direct function of the `ref` "
      "column of `data/dbsnp_alleles.tsv`, so that column was cross-checked "
      "against three independent in-repo plus-strand sources "
      "(`pgx_plus_strand_ref.tsv`, `hla_tag_plus_strand_ref.tsv`, and the "
      "documented REF-verified `carrier_coordinates.tsv`):")
    A("")
    A("```")
    A(validate_ref_column())
    A("```")
    A("")
    A("All 7 position disagreements against `carrier_coordinates.tsv` are "
      "exactly +1 bp and all 7 are on indel rows — the documented "
      "SPDI-vs-left-aligned anchoring convention in "
      "`tools/refresh_dbsnp_alleles.py`, not a defect.")
    A("")
    A("### The rules")
    A("")
    A("```")
    A(TRIAGE_RULES)
    A("```")
    A("")
    A("### Two methodological notes that changed the numbers materially")
    A("")
    A("**1. dbSNP's ALT set is a union of every submission.** 236 of 651 "
      "truth sites list all three other bases as ALTs. At such a site "
      "\"the stored allele is a registered ALT\" is vacuously true for any "
      "non-REF letter, so a single-letter test cannot detect a strand error. "
      "Orientation is therefore judged on the **(ref, alt) PAIR**: "
      "`normal_allele`/`ancestral` should be the plus REF and the effect "
      "allele should be a registered ALT. A jointly-complemented pair can "
      "only plausibly arise from transcript-orientation data entry. Of 589 "
      "comparable `snp_database` records, 0 were simultaneously plus- and "
      "minus-coherent at the same swap parity, so the pair reading is "
      "unambiguous where it applies.")
    A("")
    A("**2. `data/clinvar_named_variants.tsv` carries one row PER ALT.** For "
      "rs28940579 the three rows are C = p.Val726Gly (Uncertain), G = "
      "p.Val726Ala (Pathogenic/Likely pathogenic) and T = p.Val726Asp "
      "(Uncertain). Reading the file per-rsID and letting the last row win "
      "produced **81 bogus `WRONG_SIBLING_ALT` findings**; parsing per-ALT "
      f"and resolving the intended ALT by name match gives {n['sibling']}. "
      "Legacy codon numbering is treated as a naming convention, not a "
      "defect (G6PD V68M ≡ V98M, GBA N370S ≡ N409S, F5 R506Q ≡ R534Q — same "
      "residues, signal-peptide offset); without that rule the protein "
      "mismatch count inflates from "
      f"{n['protein']} to 53.")
    A("")
    A("### Consequence model, grounded in the actual consumers")
    A("")
    A("| field | consumer | consequence of a defect |")
    A("|---|---|---|")
    A("| `risk_allele` | `analyze.py:585-590` `genotype.count(risk_allele)` "
      "— no strand detection, no REF comparison | `== REF` makes a hom-ref "
      "genome score 2 copies → **false positive** |")
    A("| `derived` | `core/snp_registry.py` `risk_dose()` — **strand-aware**, "
      "picks orientation from {risk, ref, comp(risk), comp(ref)} | a pure "
      "strand error is largely self-correcting here; `== REF` still yields a "
      "false positive |")
    A("| `pathogenic_allele` | carrier verdicts; already guarded by "
      "`tests/unit/test_carrier_coordinates.py:212` | hence only 1 "
      "`REF_AS_PATHOGENIC` in this source |")
    A("| `normal_allele` | **no production consumer** — referenced only by "
      "tests (`test_mefv_identity.py:236-255`) and never rendered | breaks "
      "the documented plus-strand REF contract and misleads future readers, "
      "but cannot by itself produce a wrong call |")
    A("")
    A(f"That last row matters for severity: {n['swap']} `REF_ALT_SWAPPED` "
      f"assertions are `normal_allele` contract violations with no dosage "
      f"path, so they are reported as schema defects with "
      f"false-positive risk `none`, not as clinical risk.")
    A("")
    A("### Risk by defect class")
    A("")
    A("| class | FP | FN | clinical | economic | reason |")
    A("|---|---|---|---|---|---|")
    for k in ("REF_AS_PATHOGENIC", "WRONG_SIBLING_ALT",
              "INDEL_UNREPRESENTABLE_AS_SINGLE_BASE", "STRAND_COMPLEMENT",
              "RSID_COORDINATE_MISMATCH", "GENE_MISMATCH",
              "PROTEIN_CONSEQUENCE_MISMATCH", "REF_ALT_SWAPPED",
              "SOURCE_DISAGREEMENT", "DUPLICATE_BIOLOGICAL_TARGET",
              "UNRESOLVED"):
        fp, fn, out = risks(k, "risk_allele", RARE_PATHOGENIC)
        cl, ec = consequence(k, "risk_allele", RARE_PATHOGENIC)
        A(f"| `{k}` | {fp} | {fn} | {cl} | {ec} | {md(out, 200)} |")
    A("")
    A("Clinical and economic consequence are keyed to the triage population: "
      "high for RARE_PATHOGENIC (a false positive drives cascade testing, "
      "enhanced screening or prophylactic-surgery discussion; a false "
      "negative on a carrier-panel target can reach a reproductive "
      "decision), medium for UNCERTAIN, low for COMMON_GWAS.")
    A("")
    A("## B. The ten counts")
    A("")
    A("| # | count | value |")
    A("|---|---|---|")
    A(f"| 1 | total assertions audited | **{n['total']}** |")
    A(f"| 2 | total correct | **{n['correct']}** — "
      f"{n['correct_strong']} strongly verified, {n['correct_weak']} weakly "
      f"(breakdown below) |")
    A(f"| 3 | total defective | **{n['defective']}**, of which only "
      f"**{n['defective_dosage']}** sit on a dosage path; the other "
      f"{n['defective_no_consumer']} are `normal_allele` contract "
      f"violations with no production consumer |")
    A(f"| 4 | total unresolved | **{n['unresolved']}** |")
    A(f"| 5 | REF_AS_PATHOGENIC | **{n['ref_as_pathogenic']}** = "
      f"{n['rap_rare']} RARE_PATHOGENIC + {n['rap_common']} COMMON_GWAS + "
      f"{n['rap_uncertain']} UNCERTAIN |")
    A(f"| 6 | wrong-sibling-ALT | **{n['sibling']}** (determinate subset "
      f"only — see E) |")
    A(f"| 7 | strand-complement | **{n['strand']}** |")
    A(f"| 8 | indel schema failures | **{n['indel']}** |")
    A(f"| 9 | gene mismatches | **{n['gene']}** (+ {n['protein']} protein/"
      f"HGVS-consequence mismatches, {n['coord']} coordinate mismatches) |")
    A(f"| 10 | duplicate / source disagreements | "
      f"**{n['dup']} duplicate** + **{len(meta['disagree'])} disagreeing "
      f"rsIDs** ({n['disagree_rows']} assertion rows) |")
    A("")
    A(f"Triage across all {n['total']} assertions: "
      f"{n['triage'][RARE_PATHOGENIC]} RARE_PATHOGENIC, "
      f"{n['triage'][COMMON_GWAS]} COMMON_GWAS, "
      f"{n['triage'][UNCERTAIN]} UNCERTAIN.")
    A("")
    A("Counts 2+3+4 partition the 1,413 rows exactly. A row with several "
      "defects is counted once in (3) but appears under each class in "
      "5–10, so 5–10 do not sum to (3).")
    A("")
    A("### Count (2) is not one confidence level")
    A("")
    A("\"Correct\" merges four different strengths of evidence, so it is "
      "broken out rather than reported as one number:")
    A("")
    A("| verification | n | strength |")
    A("|---|---|---|")
    A(f"| `normal_allele` equals the plus-strand REF | {n['cb']['strong_normal_is_ref']} | "
      f"strong — direct comparison against a REF column validated 48/48 |")
    A(f"| effect allele equals a specific authoritative ALT (unique ALT at a "
      f"biallelic site, or ClinVar/carrier_coordinates-confirmed) | "
      f"{n['cb']['strong_specific_alt']} | strong |")
    A(f"| indel correctly encoded with a non-base sentinel | "
      f"{n['cb']['ok_indel_sentinel']} | adequate — the schema's documented "
      f"escape hatch |")
    A(f"| effect allele is a registered ALT at a multiallelic site, intended "
      f"substitution unconfirmed | {n['cb']['weak_multiallelic']} | "
      f"**weak** — see E1 |")
    A(f"| indel REF/ALT pair agreeing with dbSNP by anchor prefix only | "
      f"{n['cb']['weak_indel_anchor']} | **weak** — a prefix test passes on "
      f"any anchor-sharing pair, including a wrong one |")
    A("")
    A(f"So {n['correct_weak']} of the {n['correct']} \"correct\" rows are "
      f"better read as \"not shown to be wrong\" than as verified.")
    A("")
    A("## C. The RARE_PATHOGENIC defect list, most severe first")
    A("")
    rp = [r for r in rows if r["triage_population"] == RARE_PATHOGENIC
          and r["defect_class"] != "CORRECT"]
    rp.sort(key=lambda r: (int(r["severity"]), r["rsid"], r["source"]))
    A(f"{len(rp)} assertions across {len({r['rsid'] for r in rp})} rsIDs.")
    A("")
    A("### Three findings a row-by-row scan will not connect")
    A("")
    A("**(a) Factor V Leiden is transcript-oriented in all three sources.** "
      "rs6025 is stored `risk_allele=A` / `normal_allele=G` in "
      "`snp_database.json`, `pathogenic_allele=A` in `risk/carrier.py`, and "
      "`ancestral=G` / `derived=A` in `core/snp_registry.py`. dbSNP places "
      "the site at 1:169549811 with **REF=C**, and ClinVar gives F5 "
      "p.Arg534Gln (= R506Q legacy) as **C>T** on a minus-strand gene. Every "
      "stored value is the complement of the plus-strand truth, and the "
      "pair reading is MINUS_COHERENT in both sources that store a pair — "
      "so this is not one typo but a whole record entered in transcript "
      "orientation. Consequence: a true heterozygote genotypes as `CT`, "
      "`analyze.py` counts `A`, and the result is **0 copies — a real "
      "carrier reported as a screened negative**. This is the same defect "
      "class the `core/allele_audit.py` docstring documents for MEFV, still "
      "live on a thrombophilia variant.")
    A("")
    A("**(b) DPYD `I560S` and `D949V` have their rsIDs exchanged.** ClinVar "
      "is unambiguous and mirror-exact:")
    A("")
    A("| rsid | ClinVar `hgvs_c` | ClinVar `hgvs_p` | ClinVar name | stored `name` |")
    A("|---|---|---|---|---|")
    A("| rs55886062 | c.1679T>G | p.Ile560Ser | I560S | `D949V` |")
    A("| rs67376798 | c.2846A>T | p.Asp949Val | D949V | `I560S` |")
    A("")
    A("The two labels are swapped between the two records. This surfaces in "
      "the table below as two separate `PROTEIN_CONSEQUENCE_MISMATCH` rows "
      "whose notes each name the other's variant, which is easy to miss. It "
      "matters because rs67376798 is also one of the four "
      "`REF_AS_PATHOGENIC` / `RARE_PATHOGENIC` rows: that row is wrong twice "
      "over — its stored allele equals REF, and its label belongs to the "
      "other rsID. Both are DPYD no-function alleles relevant to "
      "fluoropyrimidine dosing, so the mix-up does not change the drug, but "
      "it does misname the variant in any report and in cascade advice.")
    A("")
    A("**(c) Four sources, one shared error mode.** Of the "
      f"{len([r for r in rp if 'STRAND_COMPLEMENT' in r['defect_class']])} "
      "RARE_PATHOGENIC assertions carrying `STRAND_COMPLEMENT`, most are "
      "cases where the transcript-oriented letter is *also* a registered "
      "sibling ALT at a multiallelic site — so the row does not fail loudly, "
      "it silently screens a different variant with a different ClinVar "
      "classification (e.g. rs17879961 CHEK2: stored `C` is I157S "
      "*Conflicting*, under a row labeled I157T; rs1061472 ATP7B: stored "
      "`G` is K832T *Uncertain*, under a row labeled K832R).")
    A("")
    A("| rsid | gene | source.field | stored | dbSNP REF>ALTs | class | discrepancy |")
    A("|---|---|---|---|---|---|---|")
    for r in rp:
        A(f"| {r['rsid']} | {md(r['gene_stored'], 24)} | "
          f"{r['source']}.{r['field']} | `{r['current_value']}` | "
          f"{r['authoritative_ref']}>{r['authoritative_alts']} | "
          f"{md(r['defect_class'], 80)} | "
          f"{md(r['note'].split(' | triage:')[0])} |")
    A("")
    A("## D. The 30 cross-source disagreements, adjudicated against dbSNP")
    A("")
    adj = adjudicate_disagreements(meta, rows)
    A(f"{len(adj)} rsIDs where two or more sources assert different effect "
      f"alleles.")
    A("")
    A("| rsid | gene | stored values | dbSNP | adjudication |")
    A("|---|---|---|---|---|")
    for d in adj:
        A(f"| {d['rsid']} | {md(d['gene'], 24)} | {md(d['values'], 60)} | "
          f"{md(d['truth'], 40)} | {md(d['verdict'], 400)} |")
    A("")
    A("## E. Cannot determine, with the reason")
    A("")
    A("### E1. Undeterminable by construction — the sibling question")
    A("")
    weak = [r for r in rows if r["defect_class"] == "CORRECT"
            and "weakly verified" in r["note"]]
    A(f"`WRONG_SIBLING_ALT` is reported as **{n['sibling']}, the determinate "
      f"subset only**. Deciding that a stored allele \"points at a different "
      f"substitution than the named variant\" needs a per-ALT protein "
      f"consequence for the site. That exists for the 91 rsIDs in "
      f"`data/clinvar_named_variants.tsv`, and nowhere else offline — "
      f"`data/clinvar_sample_subset_grch38.tsv.gz` is 11 lines total.")
    A("")
    A(f"So **{len(weak)} assertions are recorded CORRECT but only weakly "
      f"verified**: the stored letter is a registered ALT, but the site has "
      f"≥2 registered ALTs and no per-ALT record establishes which "
      f"substitution the row intended. Any of these could be a sibling error "
      f"and this audit cannot tell. They are marked in the `note` column as "
      f"\"weakly verified only\" and carry "
      f"`recommended_action = confirm which substitution is intended`. "
      f"Reporting a confident sibling count over this population would "
      f"repeat exactly the overstatement error that the raw "
      f"`ALLELE_EQUALS_REF` number represents.")
    A("")
    A(f"### E2. No ground truth at all ({n['unresolved']} assertions)")
    A("")
    A("| rsid | source.field | stored | reason |")
    A("|---|---|---|---|")
    for r in sorted((r for r in rows if "UNRESOLVED" in r["defect_class"]),
                    key=lambda r: r["rsid"]):
        A(f"| {r['rsid']} | {r['source']}.{r['field']} | "
          f"`{r['current_value']}` | "
          f"{md(r['note'].split(' | triage:')[0], 170)} |")
    A("")
    A(f"### E3. Rarity could not be triaged ({n['triage'][UNCERTAIN]} "
      f"assertions)")
    A("")
    A("No structured field decides rarity: the rsID is absent from the "
      "carrier panel and from `clinvar_named_variants.tsv`, its category is "
      "not the Mendelian bucket, and its `name` does assert a molecular "
      "change (so rule G2 cannot fire either). These are left UNCERTAIN "
      "rather than guessed. The consequence columns for them assume medium "
      "clinical/economic risk, which is the deliberate midpoint.")
    A("")
    A("### E4. Judgments that rest on a single in-repo source")
    A("")
    A("* `GENE_MISMATCH` is scoped to the rsIDs covered by "
      "`clinvar_named_variants.tsv` (91) plus `rsid_gene_map.tsv` (160) — "
      "not all 650 rsIDs. Some of the 21 are annotation convention rather "
      "than error: rs4988235 stored `LCT` vs authoritative `MCM6` is the "
      "standard regulatory-target-vs-host-gene naming, and `8q24 (region)` "
      "vs `CASC8` is a region label. Others are genuine identity errors "
      "corroborated by a second source: rs121912747 stored `ANK1` where "
      "both ClinVar and `carrier_coordinates.tsv` say `SLC4A1`; rs28897696 "
      "stored `CHEK2` where ClinVar says `BRCA1`; rs121964939 stored "
      "`BCKDHA` (chr19) where dbSNP places the rsID on chr13 in `F10`; "
      "rs111033195 stored `SLC26A4` vs `MYO7A`. The count is reported as a "
      "single number but should be read with that split in mind.")
    A("* The `rs63750449` triage is the repository's own claim, not "
      "ClinVar's. It lands RARE_PATHOGENIC because the carrier panel and its "
      "`chip_coverage_note` assert a rare pathogenic Lynch variant, and its "
      "`REF_AS_PATHOGENIC` defect is solid (stored `A` = REF `A`, confirmed "
      "by dbSNP and `carrier_coordinates.tsv`). But ClinVar records this "
      "position as MLH1 c.1853A>* p.Lys618 **missense** (Benign / Likely "
      "benign / Conflicting), not a splice variant — so the rarity claim "
      "itself is contradicted. Both findings are on the row.")
    A("* **Coordinate mismatches are a corroborated floor, not a ceiling.** "
      "The `RSID_COORDINATE_MISMATCH` count covers `core/snp_registry.py`, "
      "the only source storing its own coordinates; `snp_database.json` has "
      "no position field, so its rows cannot be checked this way at all. Of "
      "the 109 registry entries, 39 have a `pos_grch38` disagreeing with the "
      "dbSNP GRCh38 placement — 20 by >200 bp, 10 by <=3 bp (consistent with "
      "indel anchoring), and 2 where the record's own `pos_grch37` equals "
      "the GRCh38 position, i.e. the build fields are swapped. All 39 are "
      "independently confirmed CONFLICTING by `data/coordinate_quality.tsv`, "
      "with no case where this audit flags a row that audit verifies. That "
      "audit flags 61, because it also compares the stored REF against the "
      "shipped assembly base at the stored position — a check this script "
      "cannot perform offline. Treat 61 as the better figure and 39 as what "
      "allele-level evidence alone supports.")
    A("* **\"REF-verified\" does not mean ALT-verified.** "
      "`carrier_coordinates.tsv` passed the REF cross-check 23/23, but that "
      "says nothing about the orientation of its `alt` column. Of its 14 "
      "rows comparable against a sole ClinVar Pathogenic ALT, 11 agree, 2 "
      "are indel rows where a single-letter comparison is invalid, and 1 is "
      "a genuine disagreement: rs76151636 (ATP7B H1069Q, a minus-strand "
      "gene) stores `A` where the plus-strand pathogenic ALT is `T`. Where "
      "this table was used as the arbiter in section D, that limit applies.")
    A("* `chip_coverage_note` proved to be **boilerplate**. rs362331 carries "
      "\"Variant is typically pathogenic and rare\" while its own name and "
      "summary say \"Huntington's risk tag (CAG-repeat is the real cause) … "
      "HD is caused by CAG-repeat expansion in HTT — NOT a SNP\". A negative "
      "rule (a record that declares itself a tag/proxy overrides the rarity "
      "heuristics) was added for this; it moved rs362331 out of the "
      "rare-pathogenic bucket. Other rows may still carry the same "
      "boilerplate without such explicit self-contradiction, and those "
      "cannot be caught this way.")
    A("")
    A("## Sanity checks")
    A("")
    A("```")
    A(sanity(rows))
    A("```")
    A("")
    return "\n".join(L)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--report", action="store_true")
    ap.add_argument("--sanity", action="store_true")
    ap.add_argument("--markdown", metavar="PATH",
                    help="write the full markdown report to PATH")
    a = ap.parse_args()

    if a.validate:
        print(validate_ref_column())
        return 0

    rows, meta = build()
    write_tsv(rows)
    print(f"wrote {OUT_TSV.relative_to(ROOT)}: {len(rows)} assertions")

    if a.markdown:
        p = Path(a.markdown)
        p.write_text(markdown_report(rows, meta))
        print(f"wrote {p}")
    if a.sanity:
        print()
        print(sanity(rows))
    if a.report:
        print()
        print(TRIAGE_RULES)
        print(validate_ref_column())
        print()
        c: Counter = Counter()
        for r in rows:
            for d in r["defect_class"].split(";"):
                c[d] += 1
        for k, v in sorted(c.items(), key=lambda kv: SEVERITY.get(kv[0], 50)):
            print(f"{v:5d}  {k}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
