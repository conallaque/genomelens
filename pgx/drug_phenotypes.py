# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Phenotype calls for the CPIC genes the report types markers for but never phenotyped: G6PD, CYP2B6, NAT2, ABCG2 (RC7 D-A-308, "Wire them in", 2026-12-02).

THE DEFECT. The drug-database rows for rasburicase, primaquine, efavirenz, sertraline, hydralazine, rosuvastatin and others printed CPIC's guideline with no "Your call" line, because `pgx/core.py` defines eleven genes
and these four were not among them: their markers were read and no phenotype was made. The guideline tables hold a row for every phenotype; what was missing was which phenotype this genome has.

WHAT THIS DOES, AND DOES NOT. It makes the missing call from CPIC's own data (CC0): `data/cpic_cc0/allele_definitions.json` (which variants define each allele, `tools/builders/build_cpic_allele_definitions.py`) and CPIC's diplotype-to-phenotype
answers. It adds NO gene card and NO recommendation text: the result is a `drug_phenotypes` entry per gene that the drug-database rows read to say which of CPIC's own rows is the genome's (`report/pages/pgx.py`). Every recommendation string is
CPIC's and unchanged; only which phenotype is called changes.

HOW AN ALLELE PAIR IS FOUND. Each defining position is read from the callset (`core.evidence.EvidenceReader`: a variant record, or a reference block at adequate depth as homozygous reference) or, without a callset, from an explicit genotype row.
Every allele whose defining positions were all read and whose letters are all among the genome's letters at those positions is a candidate; a pair of candidates that reproduces the observed letters at every read position is a possible
diplotype. The call is made only when EVERY possible diplotype gives the same CPIC phenotype (an unphased genome often cannot tell *1/*10 + *2/*3 from *1/*3 + *2/*10, and where that matters the answer is Indeterminate, with the
alternatives named). A position that could not be read excludes the alleles that need it, and that exclusion is stated beside the call, never silent. A letter at a defining position that no CPIC allele explains gives no call.

G6PD is X-linked. A male has one copy, so his single allele is his result; a female's pair follows CPIC's rule over the alleles' WHO classes, which reproduces all 17,765 rows of CPIC's own table
(checked when the builder runs). A genotype with a single letter at every X position reads the same for either sex (a homozygous female and a hemizygous male carry the same allele), so no sex is needed to call it; a heterozygous X
genotype is a female's. ABCG2 rs2231142 is multiallelic in dbSNP (reference G; A, C and T alternatives): only {G,T} genotypes are mapped, anything with A or C is Indeterminate (P1.8).
"""
from __future__ import annotations

import itertools
import json
import logging
from functools import lru_cache
from pathlib import Path
from typing import Any

from core.provenance_labels import ESTIMATED
from pgx.cpic_tables import RESULT_CODES

logger = logging.getLogger(__name__)

_DATA = Path(__file__).resolve().parents[1] / "data" / "cpic_cc0"
GENES = ("ABCG2", "CYP2B6", "G6PD", "NAT2")
CHROM = {"ABCG2": "4", "CYP2B6": "19", "G6PD": "X", "NAT2": "8"}
METHOD = "CPIC allele definitions applied to the callset"
_COMP = str.maketrans("ACGT", "TGCA")
#: CPIC writes an IUPAC code where an allele allows either base (CYP2B6 *18 carries "R", A or G, at 785): such a site reads as any of its bases
_IUPAC = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def _bases(letter: str) -> str:
    """The bases a CPIC allele letter allows: itself for A, C, G or T; each base an IUPAC code names."""
    return _IUPAC.get(letter, letter)
#: G6PD's CPIC phenotypes, on the codes the rest of the program reads: a deficient result changes prescribing like a poor metabolizer's does, and must not read as normal (top_drugs tiers on these codes)
_CODES = {"Normal": "NM", "Variable": "IM", "Deficient": "PM", "Deficient with CNSHA": "PM"}


@lru_cache(maxsize=1)
def _defs() -> dict:
    return json.loads((_DATA / "allele_definitions.json").read_text())["genes"]


@lru_cache(maxsize=1)
def _functions() -> dict[str, dict[str, str]]:
    g = json.loads((_DATA / "diplotype_tables.json").read_text())["genes"]
    return {k: {a: v["function"] for a, v in g[k]["alleles"].items()} for k in GENES if k in g}


def _g6pd_class(function: str) -> str:
    return "N" if function.startswith("IV/Normal") else ("C" if "CNSHA" in function else ("D" if "Deficient" in function else "U"))


def g6pd_phenotype(a: str, b: str | None = None) -> str:
    """CPIC's G6PD phenotype for one allele (a male) or a pair, from the alleles' classes; reproduces CPIC's 17,765 table rows exactly."""
    fn = _functions()["G6PD"]
    ca = _g6pd_class(fn.get(a, "Uncertain function"))
    if b is None:
        return {"N": "Normal", "D": "Deficient", "C": "Deficient with CNSHA", "U": "Indeterminate"}[ca]
    cb = _g6pd_class(fn.get(b, "Uncertain function"))
    s = {ca, cb}
    if "U" in s:
        return "Indeterminate"
    if s == {"N"}:
        return "Normal"
    if "N" in s:
        return "Variable"
    return "Deficient with CNSHA" if s == {"C"} else "Deficient"


def phenotype_of(gene: str, a: str, b: str | None, haploid: bool = False) -> str:
    if gene == "G6PD":
        return g6pd_phenotype(a, None if haploid else b)
    table = _defs()[gene]["diplotype_phenotype"]
    return table.get(f"{a}/{b}") or table.get(f"{b}/{a}") or "Indeterminate"


# ── reading the positions ───────────────────────────────────────────────────────────────────────────────────────────────────
def _read_site(reader: Any, gene: str, pos: int, g38: str, cpic_ref: str, alts: list[str], alts_at_pos: set[str], chrom: str | None = None) -> list[str] | None:
    """The genome's letters at one CPIC defining position from the evidence reader, in the GRCh38 orientation the definitions are written in, or None.

    GRCh38: the position as written. GRCh37: the site lifted by `core.position_resolver.cpic_site` (GRCh37 position, hs37d5 base, strand), asked there with the letters of that strand, the answer put back on the definitions' strand; a site that did not lift
    (or any other build) is not asked at all (E-860 family: a block over the wrong place reads as "no variant")."""
    from core.position_resolver import cpic_site, from_grch38_letter, norm_build, to_grch38_letters
    if reader is None or not getattr(reader, "available", False):
        return None
    b = norm_build(getattr(reader, "assembly", "grch38"))
    if b == "grch38":
        return _letters_from_reader(reader, chrom or CHROM[gene], pos, g38, alts)
    if b != "grch37":
        return None
    site = cpic_site(gene, pos, "grch37")
    if site is None or site.window is not None:
        return None                           # no lifted position, or a multi-base site (read by its window elsewhere)
    base38 = to_grch38_letters(site, site.ref)       # the hs37d5 base, in the orientation of the definitions
    if base38 is None or len(base38) != 1 or base38 not in "ACGT":
        return None
    alts37 = sorted(({cpic_ref} | alts_at_pos) - {base38})
    got = _letters_from_reader(reader, site.chrom, site.pos, from_grch38_letter(site, base38), [from_grch38_letter(site, x) for x in alts37])
    return to_grch38_letters(site, got) if got is not None else None


def _reader_is_grch38(reader: Any) -> bool:
    """The CPIC defining positions below are GRCh38: only a GRCh38 callset's evidence reader is asked at them (E-860 family). A callset of another or an unreadable build is read through the genotype frame instead, never at the wrong place."""
    from core.position_resolver import norm_build
    return reader is not None and getattr(reader, "available", False) and norm_build(getattr(reader, "assembly", "grch38")) == "grch38"


def _letters_from_reader(reader: Any, chrom: str, pos: int, ref: str, alts: list[str]) -> list[str] | None:
    """The genome's two letters (one when the record is haploid) at a SNV position, or None when it cannot say."""
    from core.findings import EvidenceState
    copies = {}
    ploidy = 2
    zeros = 0
    evs = {alt: reader.at(chrom, pos, ref, alt) for alt in alts}
    if any(ev.evidence_source == "absent" for ev in evs.values()):
        return None
    record_positive = any(ev.state == EvidenceState.POSITIVE and ev.evidence_source == "variant_record" for ev in evs.values())
    for alt, ev in evs.items():
        if ev.state == EvidenceState.UNRESOLVED and ev.evidence_source == "variant_record" and record_positive:
            copies[alt] = 0                               # the record carries another of CPIC's letters at this position (CYP2B6 1459 T, not *33's A): none of this one
        elif ev.state == EvidenceState.POSITIVE:
            copies[alt] = int(ev.alt_dosage or 0)
            called = [x for x in str(ev.genotype or "").replace("|", "/").split("/") if x and x != "."]
            ploidy, zeros = len(called) or 2, called.count("0")
        elif ev.state == EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE:
            # A record carrying some OTHER alternate allele here says this one has no copy. When that other allele is one CPIC defines at this position (CYP2B6 1459C>T beside *33's C>A), its own query counts
            # it; when it is not (ABCG2 A or C), the letters below do not add up to the ploidy and the position is not read.
            copies[alt] = 0
            called = [x for x in str(ev.genotype or "").replace("|", "/").split("/") if x and x != "."]
            ploidy, zeros = len(called) or 2, called.count("0")
        else:
            return None
    n_alt = sum(copies.values())
    if n_alt > ploidy or zeros + n_alt != ploidy:
        return None                                      # an allele of the record that is neither the reference nor one CPIC defines here (ABCG2 A or C): not a letter pair this table can read
    return [ref] * (ploidy - n_alt) + [a for a, c in copies.items() for _ in range(c)]


def _letters_from_frame(snps_df: Any, rsid: str | None, ref: str, alts: list[str]) -> list[str] | None:
    """Letters from an explicit genotype row; None for a missing row, an off-allele letter or a palindromic site (strand not recoverable from a genotype alone)."""
    if snps_df is None or not rsid or rsid not in getattr(snps_df, "index", ()):
        return None
    row = snps_df.loc[rsid]
    if hasattr(row, "iloc") and getattr(row, "ndim", 1) > 1:
        row = row.iloc[0]
    g = str(row.get("genotype") or "").upper().replace("/", "").replace("|", "")
    allowed = {ref, *alts}
    if not g or len(g) > 2 or any(c not in "ACGT" for c in g) or not set(g) <= allowed:
        return None
    if any(a == ref.translate(_COMP) for a in alts):
        return None
    return list(g)


# ── one gene ────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _allele_letters(gene: str) -> tuple[dict[int, str], dict[str, dict[int, str]], dict[int, str | None], set[str]]:
    """(reference letter per position, each non-reference allele's letters at ITS positions, rsid per position, alleles with a site that is not a single-base letter)."""
    alleles = _defs()[gene]["alleles"]
    ref_letters: dict[int, str] = {}
    rsid_at: dict[int, str | None] = {}
    for _name, a in alleles.items():
        if a["reference"]:
            for s in a["sites"]:
                ref_letters[s["position"]] = s["allele"]
                rsid_at[s["position"]] = s["rsid"]
    own: dict[str, dict[int, str]] = {}
    unreadable: set[str] = set()
    for name, a in alleles.items():
        if a["reference"]:
            continue
        own[name] = {s["position"]: s["allele"] for s in a["sites"]}
        if not a["sites"]:
            unreadable.add(name)                      # CPIC lists no defining position for it (CYP2B6 *29, *30): nothing can be read for it
        for s in a["sites"]:
            rsid_at.setdefault(s["position"], s["rsid"])
            if len(s["allele"]) != 1 or s["allele"] not in "ACGT" + "".join(_IUPAC) or s["position"] not in ref_letters or len(ref_letters[s["position"]]) != 1:
                unreadable.add(name)
    return ref_letters, own, rsid_at, unreadable


def _g6pd_sex_basis(observed: dict[int, list[str]], sites: list[int], haploid: bool) -> tuple[int, str]:
    """How many X copies the letters show and what that says about sex (E-844). CPIC's G6PD table is read by allele, not by sex: a letter seen once
    reads as one copy and a letter seen twice as a homozygote, and CPIC gives a homozygous female and a hemizygous male the same phenotype for the same
    allele (checked for every allele in the test), so no sex is needed to call a single-letter genotype. A heterozygous X position means two X
    chromosomes, which is the female case (or XXY); the call then pairs the two alleles by CPIC's class rule."""
    if haploid:
        return 1, ("one copy read at every X position (a male's single X, or a homozygous female; CPIC gives the same phenotype for the same allele either way, "
                   "so the call does not depend on sex)")
    if any(len(set(observed[p])) > 1 for p in sites):
        return 2, ("heterozygous at an X position, so two X chromosomes are present (the female case, or XXY); the phenotype pairs the two alleles by CPIC's class rule; "
                   "this is a statement about the X letters, not a sex call from the callset")
    return 2, ("two identical copies read at every X position (a homozygous female, or a male whose caller wrote a diploid record; CPIC gives the same phenotype for "
               "the same allele either way, so the call does not depend on sex)")


#: Genes here that also take their pair from `pgx/definition_calls.py` (CPIC's allele definitions read at every position, phasing, and the most likely pair by published frequencies; E-902): CYP2B6.
ASSUME_REFERENCE_GENES: tuple[str, ...] = ("CYP2B6",)       # genes whose absent defining sites may be read as reference on a qualifying variants-only whole-genome VCF (pgx/definition_calls.py, E-912)
DEFINITION_CALLED: tuple[str, ...] = ("CYP2B6",)


def _definition_resolution(gene: str, snps_df: Any, reader: Any) -> dict | None:
    """What `definition_calls` makes of the pairs this genome leaves open: {"pair", "basis": "evidence"|"estimate", "estimate"} or None. A failure leaves the module's own call as it was."""
    try:
        from pgx import definition_calls as DC
        c = DC.call_gene(gene, snps_df, reader)
    except Exception as exc:                                  # an addition: its failure leaves the module's own call as it was, said in the log
        logger.warning("the definition call for %s was not worked out (%s: %s)", gene, type(exc).__name__, exc)
        return None
    if c.get("diplotype"):
        return {"pair": c["diplotype"], "basis": "evidence"}
    est = c.get("estimated_pair")
    if est and est.get("pair"):
        return {"pair": est["pair"], "basis": "estimate", "estimate": est}
    if est and est.get("statement"):                           # no pair is clearly more likely (or they are tied): nothing is named, and the shares are said beside the listed pairs
        return {"pair": None, "basis": "unclear", "statement": est["statement"]}
    return None


def _assume_reference(gene: str, snps_df: Any, reader: Any, pos: int, g38: str, alts: list[str], state: dict) -> list[str] | None:
    """The reference pair for a defining site with no record and no block in a qualifying variants-only whole-genome VCF (an estimate; `pgx/definition_calls.py`, E-912), else None."""
    if reader is None or not getattr(reader, "available", False):
        return None
    from pgx import definition_calls as dc
    if not state["known"]:
        state["blocker"], state["known"] = dc._assumption_blocker(reader, snps_df, gene, {q: "base" for q in _allele_letters(gene)[0]}), True
    ref = dc._absent_site(reader, gene, pos, g38, alts, CHROM[gene]) if state["blocker"] is None else None
    if ref:
        state["assumed"].append(pos)
        return [ref, ref]
    return None


def call_gene(gene: str, snps_df: Any = None, reader: Any = None) -> dict:
    """`_call_gene`, plus the Estimated label and the plain sentence where the call rests on defining sites read as reference because a variants-only whole-genome VCF has no record there."""
    res = _call_gene(gene, snps_df, reader)
    ra = res.get("reference_assumed")
    if ra and res.get("phenotype") not in (None, "Indeterminate"):
        dx = res.get("diplotype")
        tail = "no variant record at the defining sites in a whole-genome VCF; not confirmed by reference-block depth" if ra["n"] == ra["of"] else ra["statement"]
        line = f"Estimated{(' ' + dx) if dx else ''} ({res['phenotype']}): {tail}."
        res.update(phenotype_estimated=True, phenotype_label=ESTIMATED, reference_estimate_line=line, note=((res.get("note") + " ") if res.get("note") else "") + line)
    return res


def _call_gene(gene: str, snps_df: Any = None, reader: Any = None) -> dict:
    """One gene's phenotype from the callset (or the frame), as a `drug_phenotypes` entry. Never raises for missing data: it says why there is no call."""
    ref_letters, own, rsid_at, unreadable = _allele_letters(gene)
    ref_name = next(n for n, a in _defs()[gene]["alleles"].items() if a["reference"])
    genome_ref = _defs()[gene].get("grch38_reference", {})
    alts_at: dict[int, set[str]] = {}
    for letters in own.values():
        for p, ltr in letters.items():
            if len(ltr) == 1 and ltr in "ACGT" + "".join(_IUPAC):
                alts_at.setdefault(p, set()).update(_bases(ltr))
    observed: dict[int, list[str]] = {}
    state: dict[str, Any] = {"blocker": None, "known": False, "assumed": []}
    for p, ref in sorted(ref_letters.items()):
        if len(ref) != 1 or ref not in "ACGT":
            continue
        if not alts_at.get(p):
            continue
        # THE GENOME'S OWN BASE, NOT CPIC'S REFERENCE LETTER. A gVCF reference block says "the GRCh38 base is here", and CPIC's reference sequence is not always GRCh38's (G6PD c.1311C>T: GRCh38 carries
        # CPIC's variant letter), so the letters are read against the GRCh38 base and CPIC's own reference letter is one of the alternatives to ask about.
        g38 = genome_ref.get(str(p), ref)
        if len(g38) != 1 or g38 not in "ACGT":
            continue
        alts = sorted(({ref} | alts_at[p]) - {g38})
        got = _read_site(reader, gene, p, g38, ref, alts, alts_at[p])
        if got is None:
            got = _letters_from_frame(snps_df, rsid_at.get(p), g38, alts)
        if got is None and gene in ASSUME_REFERENCE_GENES:
            got = _assume_reference(gene, snps_df, reader, p, g38, alts, state)
        if got is not None:
            observed[p] = got
    read = set(observed)
    out: dict[str, Any] = {"gene": gene, "method": METHOD, "n_positions": len(alts_at), "n_positions_read": len(read & set(alts_at)),
                           "cpic_source": "data/cpic_cc0/allele_definitions.json"}
    if state["assumed"]:
        n, of = len(state["assumed"]), len(read & set(alts_at))
        out["reference_assumed"] = {"positions": sorted(state["assumed"]), "n": n, "of": of, "statement": f"{n} of {of} defining sites have no variant record in this whole-genome VCF and are read as reference; not confirmed by reference-block depth"}
    if not read & set(alts_at):
        return {**out, "phenotype": "Indeterminate", "phenotype_code": "IND", "diplotype": None, "reason": "no defining position of this gene was read from this input"}
    full = {ref_name: dict(ref_letters)}
    excluded = []
    for name, letters in own.items():
        if name in unreadable or not set(letters) <= read:
            excluded.append(name)
            continue
        full[name] = {**ref_letters, **letters}
    cands = [n for n, f in full.items() if all(set(_bases(f[p])) & set(observed[p]) for p in read if p in f)]
    pairs = []
    sites = sorted(p for p in read if p in alts_at)
    haploid = any(len(observed[p]) == 1 for p in sites)            # a male's X: one copy, one allele
    if haploid:
        pairs = [(a, a) for a in cands if all(observed[p][0] in _bases(full[a][p]) for p in sites if len(observed[p]) == 1)
                 and all(observed[p][0] == observed[p][1] and observed[p][0] in _bases(full[a][p]) for p in sites if len(observed[p]) == 2)]
    else:
        for a, b in itertools.combinations_with_replacement(cands, 2):
            if all(any(sorted([x, y]) == sorted(observed[p]) for x in _bases(full[a][p]) for y in _bases(full[b][p])) for p in sites):
                pairs.append((a, b))
    out["alleles_excluded_unread"] = sorted(excluded)
    if not pairs:
        return {**out, "phenotype": "Indeterminate", "phenotype_code": "IND", "diplotype": None,
                "reason": "the letters read match no pair of CPIC's defined alleles (a variant CPIC does not define, or a position that could not be read)"}
    all_pairs = list(pairs)
    resolution = _definition_resolution(gene, snps_df, reader) if gene in DEFINITION_CALLED and len(pairs) > 1 and not haploid else None
    if resolution and resolution.get("pair"):                  # phasing (phase sets, reads) settled it, or the most likely pair by published frequencies is named, Estimated; the other pairs stay listed
        a, b = resolution["pair"].split("/", 1)
        if (a, b) in all_pairs or (b, a) in all_pairs:
            pairs = [(a, b) if (a, b) in all_pairs else (b, a)]
        else:
            resolution = None
    unclear = resolution.get("statement") if resolution and not resolution.get("pair") else None
    if resolution and not resolution.get("pair"):
        resolution = None
    phenos = {phenotype_of(gene, a, b, haploid) for a, b in pairs}
    all_phenos = {phenotype_of(gene, a, b, haploid) for a, b in all_pairs}
    if len(phenos) != 1:
        return {**out, "phenotype": "Indeterminate", "phenotype_code": "IND", "diplotype": None, "alternatives": [f"{a}/{b}" for a, b in pairs[:12]],
                "reason": f"{len(pairs)} possible allele pairs and they do not agree on one phenotype ({', '.join(sorted(phenos))}): an unphased genome cannot settle it"}
    pheno = phenos.pop()
    if resolution is None and len(all_phenos) != 1:
        return {**out, "phenotype": "Indeterminate", "phenotype_code": "IND", "diplotype": None, "alternatives": [f"{a}/{b}" for a, b in all_pairs[:12]],
                "reason": f"{len(all_pairs)} possible allele pairs and they do not agree on one phenotype ({', '.join(sorted(all_phenos))}): an unphased genome cannot settle it"}
    diplotype = f"{pairs[0][0]}/{pairs[0][1]}" if len(pairs) == 1 else None
    code = "IND" if pheno == "Indeterminate" else _CODES.get(pheno) or RESULT_CODES.get(pheno, "OTHER")
    res = {**out, "phenotype": pheno, "phenotype_code": code, "diplotype": diplotype}
    if resolution:
        res["alternatives"] = [f"{a}/{b}" for a, b in all_pairs[:12]]
        if resolution["basis"] == "estimate":
            est = resolution["estimate"]
            res.update(diplotype_estimated=True, estimated_pair=est, phenotype_estimated=True, phenotype_label=ESTIMATED)
            res["note"] = f"{len(all_pairs)} allele pairs fit the letters read and nothing in this file tells them apart. " + est["statement"]
            if len(all_phenos) > 1 and "confirm with a targeted test" not in est["statement"]:
                res["note"] += f" Phenotype could be {' or '.join(sorted(all_phenos))}; confirm with a targeted test."
        else:
            res["resolved_by_phasing"] = True
            res["note"] = f"{len(all_pairs)} allele pairs fit the letters read; the genome's own phasing leaves one"
    if gene == "G6PD":
        res["x_copies"], res["sex_basis"] = _g6pd_sex_basis(observed, sites, haploid)
    if len(pairs) > 1:
        res["alternatives"] = [f"{a}/{b}" for a, b in pairs[:12]]
        res["note"] = f"{len(pairs)} allele pairs fit the letters read and all give {pheno}" + (f". {unclear}" if unclear else "")
    return res


def call_all(snps_df: Any = None, reader: Any = None) -> dict[str, dict]:
    """The four genes' entries. A failure for one gene is that gene's reason, not a crash of the report."""
    out: dict[str, dict] = {}
    for g in GENES:
        try:
            out[g] = call_gene(g, snps_df, reader)
        except Exception as exc:        # an addition to the report: its failure leaves the drug rows as they were
            out[g] = {"gene": g, "phenotype": "Indeterminate", "phenotype_code": "IND", "diplotype": None, "method": METHOD,
                      "reason": f"the call failed ({type(exc).__name__}: {exc})"}
    try:        # E-840: MT-RNR1 (aminoglycosides) from the mitochondrial contig, in the same shape; the BAM scan's own sentence is unchanged
        from pgx import mt_rnr1
        out[mt_rnr1.GENE] = mt_rnr1.call(reader)
    except Exception as exc:
        out["MT-RNR1"] = {"gene": "MT-RNR1", "phenotype": "Indeterminate", "phenotype_code": "IND", "diplotype": None, "method": METHOD,
                          "reason": f"the call failed ({type(exc).__name__}: {exc})"}
    from pgx import (
        extra_genes,  # E-842: drug genes CPIC defines alleles for that this module's table does not hold
    )
    for g in extra_genes.GENES:
        try:
            out[g] = extra_genes.call(g, snps_df, reader)
        except Exception as exc:
            out[g] = {"gene": g, "phenotype": "Indeterminate", "phenotype_code": "IND", "diplotype": None, "reason": f"the call failed ({type(exc).__name__}: {exc})"}
    return out


def as_per_gene(pgx_result: dict | None) -> dict[str, dict]:
    """The called genes as `per_gene`-shaped entries (phenotype, code, basis), for the readers that tier drugs by a gene's call; an Indeterminate gene is left out, as it is no call."""
    return {g: {"phenotype": c["phenotype"], "phenotype_code": c.get("phenotype_code"), "basis": c}
            for g, c in ((pgx_result or {}).get("drug_phenotypes") or {}).items() if c.get("phenotype") and c.get("phenotype_code") != "IND"}
