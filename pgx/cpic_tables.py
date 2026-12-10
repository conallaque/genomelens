# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CPIC's own diplotype-to-phenotype answers, read rather than re-derived (item P1.2, 2026-11-30).

WHY. `pgx.core` scores a gene as baseline + sum(function impact x dosage) and bins the total. CPIC uses that method for
three genes only -- CYP2C9, CYP2D6 and DPYD, whose `lookupmethod` is ACTIVITY_SCORE -- and publishes a diplotype table for
the rest. A sum that agrees with the table today is a property of a small typed panel, not of the model, and four defects
found that out: E-336, E-337, E-455 and E-456. So where this panel can name the diplotype, CPIC's table decides the
phenotype and the gene's own bins supply only the wording this program prints.

HOW. `assemble_diplotype` turns the called variants into a CPIC diplotype name, and refuses rather than guesses: a gene
whose variants carry no `cpic_allele`, a call of more than two copies, or any site the gene requires and this input did not
type all give None, and the caller keeps its scored answer. `phenotype_for` then reads the table. `bin_for_result` maps
CPIC's result onto the gene's own bin, so the displayed words and the phenotype code do not move when the two agree.

The table is `data/cpic_cc0/diplotype_tables.json` (CC0; `tools/builders/build_cpic_diplotype_tables.py`), which records
the retrieval date, each response's SHA-256, CPIC's gene version, and what it left out of a table too large to hold whole.
A missing or unreadable file leaves every function returning None or {}, so a run without it keeps the scored answer.
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

_PATH = Path(__file__).resolve().parents[1] / "data" / "cpic_cc0" / "diplotype_tables.json"

#: CPIC calls this allele the reference one under the name the diplotype table uses, where it is not "*1".
_REFERENCE = {"DPYD": "Reference", "RYR1": "Reference", "CACNA1S": "Reference", "G6PD": "B (reference)",
              "ABCG2": "rs2231142 reference (G)", "CFTR": "ivacaftor non-responsive CFTR sequence"}


@lru_cache(maxsize=1)
def _data() -> dict:
    try:
        return json.loads(_PATH.read_text())
    except (OSError, ValueError):
        return {}


def gene(name: str) -> dict:
    """CPIC's whole record for one gene: lookup method, alleles, phenotypes, diplotypes and counts. {} when absent."""
    return ((_data().get("genes") or {}).get(name)) or {}


def provenance() -> dict:
    return _data().get("provenance") or {}


def source_line(name: str) -> str:
    """One sentence naming the table, its CPIC gene version and the date it was retrieved, for printing beside a call."""
    p, g = provenance(), gene(name)
    if not g:
        return ""
    return (f"CPIC {name} diplotype table (version {g.get('cpic_gene_version')}), "
            f"retrieved {p.get('retrieved', '')}").strip()


def vocabulary(name: str) -> set[str]:
    """The phenotype strings CPIC permits for this gene (`gene_result`). The check a hand-written label set cannot do."""
    return set(gene(name).get("phenotypes") or ())


def lookup_method(name: str) -> str:
    """CPIC's own method for this gene: ACTIVITY_SCORE, PHENOTYPE or ALLELE_STATUS. "" when the gene is absent."""
    return gene(name).get("lookup_method") or ""


def reference_allele(name: str) -> str:
    return _REFERENCE.get(name, "*1")


def assemble_diplotype(name: str, variant_calls: list[dict], untyped_required: list[str] | None = None) -> str | None:
    """The CPIC diplotype name these calls make, or None when this panel cannot name one.

    None, never a guess, when: the gene is not in the table; a site the gene requires was not typed; no called variant
    carries a `cpic_allele`; or the called alleles come to more than two copies, which is a phase question a diplotype
    name would answer silently."""
    if not gene(name) or untyped_required:
        return None
    called = [(c["cpic_allele"], int(c.get("effective_dosage") or c.get("dosage") or 0))
              for c in variant_calls if c.get("called") and c.get("cpic_allele")]
    if not called or any(c.get("called") is not True for c in variant_calls):
        return None
    copies: list[str] = []
    for allele, dose in sorted(called):
        copies.extend([allele] * max(dose, 0))
    if len(copies) > 2:
        return None
    copies += [reference_allele(name)] * (2 - len(copies))
    for order in (copies, copies[::-1]):
        if "/".join(order) in (gene(name).get("diplotypes") or {}):
            return "/".join(order)
    return None


def phenotype_for(name: str, diplotype: str | None) -> tuple[str, float | None] | None:
    """(CPIC's result, its total activity score or None) for one diplotype, or None when the table does not hold it."""
    row = (gene(name).get("diplotypes") or {}).get(diplotype or "")
    if not row:
        return None
    score = row[1] if len(row) > 1 else None
    try:
        return row[0], float(score)
    except (TypeError, ValueError):                    # CPIC writes "n/a" where a gene has no activity score
        return row[0], None


#: The phenotype code each CPIC result carries, so a bin is matched on its code rather than on its words. Matching on
#: the words is what a label set cannot be trusted to do: CPIC writes "Ultrarapid Metabolizer" where this program writes
#: "Ultra-rapid Metabolizer (UM)", and CYP3A5's own label is "Non-expressor (PM)" because CPIC's dosing direction is
#: inverted for that gene. CPIC's "Likely" and "Possible" results have no bin here on purpose: the engine cannot express
#: them yet, so a diplotype that lands on one keeps its scored answer rather than being forced into a neighboring band.
RESULT_CODES: dict[str, str] = {
    "Normal Metabolizer": "NM", "Intermediate Metabolizer": "IM", "Poor Metabolizer": "PM",
    "Rapid Metabolizer": "RM", "Ultrarapid Metabolizer": "UM",
    "Normal Function": "NM", "Decreased Function": "IM", "Poor Function": "PM", "Increased Function": "IF",
}


#: Wording the engine adds beside CPIC's name, where it tells a reader something CPIC's own word does not. CYP3A5 is
#: the case: CPIC's direction is inverted there, and its POOR metabolizer is the common non-expressor who takes the
#: STANDARD tacrolimus dose, which "Poor Metabolizer" alone reads as the opposite of (E-275).
GLOSS: dict[tuple[str, str], str] = {
    ("CYP3A5", "PM"): "non-expressor", ("CYP3A5", "IM"): "intermediate expressor", ("CYP3A5", "NM"): "expressor",
}


def printed_name(cpic_result: str, engine_label: str, gloss: str) -> str:
    """CPIC's own name, keeping whatever the engine already put in parentheses, so only a real mismatch moves (E-275).

    A phenotype name is a key downstream -- the drug-database block matches a guideline's entries on it through
    `_pheno_key`, which strips parentheses -- so what must equal CPIC's name is the text OUTSIDE them. Most bands
    already did: "Intermediate Metabolizer (IM)" keys to CPIC's own string, and rewriting it would rename every
    finding id that carries it for no gain. Only two kinds moved: CYP3A5's "Non-expressor (PM)", whose declared
    gloss is kept because CPIC's direction is inverted there, and CYP2C19's hyphenated "Ultra-rapid Metabolizer"."""
    import re as _re
    suffix = _re.search(r"\(([^)]*)\)\s*$", engine_label)
    keep = gloss or (suffix.group(1) if suffix else "")
    return f"{cpic_result} ({keep})" if keep else cpic_result


def bin_for_result(result: str, bins: list) -> tuple | None:
    """The gene's own (label, code, class) for a CPIC result. None when the gene has no band for it."""
    code_wanted = RESULT_CODES.get(result)
    for _max_act, label, code, cls in bins:
        if (code_wanted and code == code_wanted) or label == result or label.startswith(result + " ("):
            return label, code, cls
    return None


def resolve(name: str, gene_def: dict, result: dict, untyped_required: list[str] | None) -> dict:
    """The fields that put CPIC's own answer on a scored call, or {} when this panel cannot name the diplotype.

    Applies to CPIC's PHENOTYPE genes only: for an ACTIVITY_SCORE gene (CYP2C9, CYP2D6, DPYD) the sum IS CPIC's method,
    and the table is the test's business rather than the call's. The gene's own bin supplies the wording, so nothing moves
    where the two agree; where they disagree the table wins and `cpic_table_disagreed` records that it did."""
    if lookup_method(name) != "PHENOTYPE" or result.get("indeterminate"):
        return {}
    diplotype = assemble_diplotype(name, result.get("variant_calls") or [], untyped_required)
    answer = phenotype_for(name, diplotype)
    if not answer:
        return {}
    chosen = bin_for_result(answer[0], gene_def.get("phenotype_bins") or [])
    if not chosen:
        return {}
    label, code, cls = chosen
    # E-275: THE PRINTED NAME IS CPIC'S, NOT THE ENGINE'S. A table-derived phenotype is a key downstream, not only
    # a display string: the drug-database block matches a guideline's entries on the phenotype NAME, so CYP3A5's
    # "Non-expressor (PM)" and CYP2C19's hyphenated "Ultra-rapid Metabolizer (UM)" matched nothing and the reader
    # was told no entry applied. Where the engine's own wording says more than CPIC's -- CYP3A5's non-expressor,
    # whose POOR metabolizer takes the STANDARD tacrolimus dose -- it is kept as a gloss beside CPIC's name.
    printed = printed_name(answer[0], label, GLOSS.get((name, code), ""))
    out = {"cpic_diplotype": diplotype, "cpic_result": answer[0], "cpic_table_source": source_line(name),
           "phenotype": printed, "phenotype_code": code, "phenotype_class": cls, "engine_phenotype": label}
    if result.get("phenotype_code") != code:
        out["cpic_table_disagreed"] = (
            f"The activity-score proxy read {result.get('phenotype')}; CPIC's own table calls {diplotype} "
            f"{answer[0]}, which is the answer shown.")
    return out


#: Card genes this report GENOTYPES elsewhere but does not phenotype for PGx, with the site it reads (E-282). Their
#: CPIC phenotype cannot be named on a drug card, so a card whose dose depends on one cannot single out an entry --
#: but only for a genome that HAS a result at that site (D2): with none, the gene is untested and CPIC's own
#: "No Result" row is that genome's.
READ_NOT_PHENOTYPED: dict[str, str] = {"ABCG2": "rs2231142"}


def read_sites(snps_df) -> dict[str, bool]:
    """For each site in READ_NOT_PHENOTYPED, whether this genome made a statement there (an observed call, a reference
    block, or a callable-region mask asserting reference). {} when the frame cannot be consulted."""
    if snps_df is None:
        return {}
    from core.locus_resolution import MASK_CONFIDENT_HOM_REF, resolve_locus
    out = {}
    for gene, rsid in READ_NOT_PHENOTYPED.items():
        try:
            obs = resolve_locus(snps_df, rsid)
            out[gene] = bool(obs.is_observed or obs.state == MASK_CONFIDENT_HOM_REF)
        except Exception:
            out[gene] = False
    return out
