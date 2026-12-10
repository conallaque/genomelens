# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/allergy/registry.json and data/allergy/gene_conditions.json from the research entries and the curation file.

    python3 -m tools.build_allergy_registry            # write both files
    python3 -m tools.build_allergy_registry --check    # exit 1 if either file is out of date

Inputs, both version-controlled:
  docs/research/allergy/entries/*.json   one researched entry per file (sources, quotes, effect sizes), as the research produced it
  data/allergy/curation.json             every decision that is not a copied field: which reader answers an entry, gene-screen trait filters,
                                         the copy-number specification, economics links

Deterministic: the same inputs give byte-identical outputs. Nothing here fetches, computes an effect size or edits a research entry.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.build_allergy_registry` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_allergy_registry"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_allergy_registry", _sys.modules[__name__])

import argparse
import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
ENTRIES_DIR = ROOT / "docs" / "research" / "allergy" / "entries"
CURATION = ROOT / "data" / "allergy" / "curation.json"
REGISTRY = ROOT / "data" / "allergy" / "registry.json"
GENE_CONDITIONS = ROOT / "data" / "allergy" / "gene_conditions.json"

_COPY = ("entry_id", "category", "condition", "specific_allergen_or_drug", "genes", "inheritance", "mechanism", "tier", "tier_rationale",
         "evidence_quality", "reproducibility", "effect_size", "populations", "clinical_validity", "clinical_actionability", "confirmatory_testing",
         "assay_requirements", "limitations", "not_allergy_note", "sources", "conflicting_evidence", "conflict_resolution", "gencc_clingen",
         "european_focus", "guideline_statements")
_GWAS = ("replicated_gwas", "single_gwas")
_BASES = set("ACGT")
_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}
_HLA_NAME = re.compile(r"(HLA-)?[A-Z0-9]+\*\d{2,3}(:\d{2,3}){0,3}")
_INHERITANCE_WORDS = {"AD": "autosomal dominant", "AR": "autosomal recessive", "XL": "X-linked"}


def load_entries(d: pathlib.Path = ENTRIES_DIR) -> list[dict]:
    return [json.loads(p.read_text(encoding="utf-8")) for p in sorted(d.glob("*.json"))]


def _is_hla(v: dict) -> bool:
    return not v.get("rsid") and bool(v.get("hla_resolution_needed") or str(v.get("effect_allele") or "").startswith("HLA-"))


def _hla_allele(v: dict, cur: dict) -> str | None:
    lab = str(v.get("label") or "")
    if lab in cur.get("hla_lead_allele", {}):
        return cur["hla_lead_allele"][lab]
    m = _HLA_NAME.search(str(v.get("effect_allele") or "")) or _HLA_NAME.search(lab)
    if not m:
        return None
    name = m.group(0)
    return name if name.startswith("HLA-") else "HLA-" + name


_COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def _catalog_accept(v: dict, check: dict | None) -> dict | None:
    """A catalog-sourced allele, read once its GWAS Catalog record agrees (project-approved 2026-10-14). The record must name the same allele
    (or its complement, when the study reported the minus strand) in every cited study."""
    if not check or not check.get("records"):
        return None
    ea = str(v.get("effect_allele") or "")
    if not all(r["catalog_effect_allele"] in (ea, _COMP.get(ea)) for r in check["records"]):
        return None
    cites = "; ".join(f"{r['accession']} {v['rsid']}-{r['catalog_effect_allele']} OR {r['or']}" for r in check["records"])
    return {**v, "engine_ready": True, "allele_source": "gwas_catalog",
            "effect_allele_quote": f"GWAS Catalog (checked {check['checked']}): {cites}" + (f". {check['strand_note']}" if check.get("strand_note") else ""),
            "catalog_check": check}


def _snv_ready(v: dict, check: dict | None = None) -> tuple[dict | None, str]:
    """A variant the position reader can use, or the reason it cannot."""
    if not v.get("rsid"):
        return None, "no rsID: cannot be read by position"
    if v.get("engine_ready") is False and _catalog_accept(v, check):
        v = _catalog_accept(v, check)
    if v.get("engine_ready") is False:
        return None, "the effect allele was not quoted from the primary source (taken from a catalog): documented, not read"
    if not v.get("effect_allele_quote"):
        return None, "no verbatim quote naming the effect allele: documented, not read"
    ea, ref, alt = str(v.get("effect_allele") or ""), str(v.get("ref") or ""), str(v.get("alt") or "")
    out = dict(v)
    alts = [a for a in re.split(r"[/,]", alt) if a]
    indel = len(ea) != 1 or (ref and len(ref) != 1) or any(len(a) != 1 for a in alts if a == ea)
    if indel:
        # the research records the VCF-normalized (left-aligned, anchored) form, checked against GRCh38.fa; the reader matches it exactly
        if not (v.get("pos") and ref and alt and len(alts) == 1):
            return None, "indel without a single VCF-normalized ref/alt at a position"
        out.update(type="indel", vcf_pos=int(v["pos"]), vcf_ref=ref, vcf_alt=alts[0])
        return out, ""
    if ea not in _BASES:
        return None, f"effect allele {ea!r} is not a base"
    if v.get("reference_base_at_site") not in _BASES:
        return None, "reference base at the site was not checked"
    if v.get("effect_allele_strand") == "minus":
        # the paper's allele is on the coding (minus) strand; the research converted it. Accept only when the plus-strand allele is exactly its complement
        pub = str(v.get("effect_allele_as_published") or "")
        if _COMPLEMENT.get(pub) != ea:
            return None, f"published allele {pub!r} (minus strand) does not complement the recorded plus-strand allele {ea!r}"
        out["effect_allele_strand"] = "plus"
        out["effect_allele_published_strand"] = "minus"
    elif v.get("effect_allele_strand") != "plus":
        return None, f"strand {v.get('effect_allele_strand')!r} is not stated as plus or minus"
    out["type"] = "snv"
    return out, ""


def _documented(vs: list[dict], why: str) -> list[dict]:
    return [{**v, "not_read_because": why} for v in vs]


def _follow_up(e: dict, kind: str, common: bool) -> dict | None:
    if e["tier"] not in (1, 2) or common or kind == "not_testable":
        return None
    confirm = str(e.get("confirmatory_testing") or "").strip()
    if e["category"] == "drug_hypersensitivity":
        drug = e.get("specific_allergen_or_drug") or "the medicine"
        text = (f"Tell the prescribing clinician before {drug} is considered; the decision is theirs. What the cited guidance says: "
                f"{str(e.get('clinical_actionability') or '').strip()}")
    else:
        text = ("Discuss with a clinician (an immunologist or a clinical genetics service), who will weigh it against symptoms and history.")
    if confirm:
        text += f" Confirmation: {confirm}"
    return {"warranted": True, "text": text}


def build_registry(entries: list[dict], cur: dict) -> tuple[dict, list[str]]:
    notes: list[str] = []
    out: list[dict] = []
    for src in entries:
        eid = src["entry_id"]
        e = {k: src[k] for k in _COPY if k in src}
        if not e.get("sources") and eid in cur.get("search_sources", {}):
            # a tier 4 "nothing was found" entry cites the searches that found nothing
            e["sources"] = cur["search_sources"][eid]
        pops = dict(e.get("populations") or {})
        pops["ancestry_specific"] = bool(src.get("ancestry_specific"))
        e["populations"] = pops
        variants = list(src.get("variants") or [])
        documented: list[dict] = []
        assessment: dict = {}
        split = None
        if eid in cur["gene_screen"]:
            g = cur["gene_screen"][eid]
            assessment = {"kind": "gene_screen", "condition_id": g["condition_id"]}
            if g.get("tier1_basis"):
                e["tier1_basis"] = g["tier1_basis"]
            documented, variants = _documented(variants, "named in the research; the gene screen reads all ClinVar-pathogenic variants of the gene"), []
        elif eid in cur["copy_number"]:
            assessment = {"kind": "copy_number", "copy_number": cur["copy_number"][eid]}
            documented, variants = _documented(variants, "copy number is read only from a validated copy-number input"), []
        elif e["tier"] == 4:
            assessment = {"kind": "not_testable"}
            documented, variants = _documented(variants, "tier 4: no supported association, so the variant is never read"), []
        else:
            hla = [v for v in variants if _is_hla(v)]
            snv = [v for v in variants if not _is_hla(v)]
            if hla and snv and eid in cur.get("split_hla", {}):
                split = cur["split_hla"][eid]
            if hla and not snv:
                assessment = {"kind": "hla_allele"}
                variants = []
                for v in hla:
                    a = _hla_allele(v, cur)
                    if a is None:
                        documented += _documented([v], "no plain HLA allele name could be read from the label")
                    else:
                        variants.append({**v, "hla_allele": a})
            else:
                ready = []
                for v in snv:
                    r, why = _snv_ready(v, cur.get("catalog_verified", {}).get(f"{eid}|{v.get('rsid')}"))
                    if r is None:
                        documented += _documented([v], why)
                    else:
                        ready.append(r)
                if split is None:
                    documented += _documented(hla, "a HLA allele is read only from HLA typing, never from SNP genotypes")
                variants = ready
                assessment = {"kind": "snv_alleles"} if ready else {"kind": "not_testable"}
                if not ready and e["tier"] in (1, 2):
                    notes.append(f"{eid}: tier {e['tier']} with no readable variant; documented and not read")
                    assessment["reason"] = ("The association is established, but its effect allele could not be confirmed from the primary source text, "
                                            "so this reading does not read it rather than risk reading the wrong allele: "
                                            + "; ".join(sorted({d['not_read_because'] for d in documented})))
        common = assessment.get("kind") == "snv_alleles" and e.get("evidence_quality") in _GWAS and eid not in cur.get("not_common", [])
        if common:
            assessment["common_variant"] = True
        e["assessment"] = assessment
        e["variants"] = variants
        if documented:
            e["documented_variants"] = documented
        fu = _follow_up(e, assessment["kind"], common)
        if fu:
            e["follow_up_if_detected"] = fu
        if e["category"] == "drug_hypersensitivity" and e["tier"] in (1, 2):
            e["heor"] = cur["heor"].get(eid) or cur["heor_default"]
        out.append(e)
        if split:
            h = {k: v for k, v in e.items() if k not in ("variants", "documented_variants", "assessment", "follow_up_if_detected")}
            h["entry_id"] = split["entry_id"]
            h["condition"] = e["condition"] + split.get("condition_suffix", "")
            h["assessment"] = {"kind": "hla_allele"}
            h["variants"] = [{**v, "hla_allele": _hla_allele(v, cur)} for v in hla]
            h["split_from"] = eid
            fu = _follow_up(h, "hla_allele", False)
            if fu:
                h["follow_up_if_detected"] = fu
            out.append(h)
    out.sort(key=lambda x: (x["category"], x["tier"], x["entry_id"]))
    return {"registry_version": cur["registry_version"], "about": "Built by tools/build_allergy_registry.py; do not edit by hand.", "entries": out}, notes


def _rules(cid: str, genes: list[str], inh: str, short: str, traits: list[str], unspecified: bool = False) -> list[dict]:
    rules: list[dict] = []
    for gene_set in ([genes] if inh != "AR" else [[g] for g in genes]):
        gl = gene_set if len(gene_set) > 1 else gene_set[0]
        gname = "/".join(gene_set)
        sfx = "" if len(gene_set) == len(genes) else "_" + gname.lower()
        base = {"gene": gl, "classification": "P/LP", "trait_any": traits, **({"trait_unspecified": True} if unspecified else {})}
        if inh == "AD":
            rules.append({"id": f"{cid}_het", "title": f"A pathogenic {gname} variant", "state": "risk", "counts_as_detected": True,
                          "headline": f"A pathogenic {gname} variant filed for {short} was found.",
                          "text": f"{short} is dominant: one pathogenic variant can cause it. Severity and penetrance vary; a clinician interprets it.",
                          "requires": [{**base, "zygosity": ["heterozygous", "homozygous"]}], "excludes": []})
        elif inh == "AR":
            rules += [
                {"id": f"{cid}{sfx}_homozygous", "title": f"Two copies of the same pathogenic {gname} variant", "state": "risk", "counts_as_detected": True,
                 "headline": f"Two copies of a pathogenic {gname} variant filed for {short} were found.",
                 "text": f"{short} is recessive and needs a pathogenic variant on both copies of {gname}; two copies of one variant fit that pattern.",
                 "requires": [{**base, "zygosity": "homozygous"}], "excludes": []},
                {"id": f"{cid}{sfx}_biallelic", "title": f"Two different pathogenic {gname} variants", "state": "risk", "counts_as_detected": True,
                 "headline": f"Two different pathogenic {gname} variants were found; they may lie on different copies of the gene.",
                 "text": f"{short} needs a pathogenic variant on both copies of {gname}. Whether these two are on different copies needs phasing or parental testing.",
                 "requires": [{**base, "zygosity": "heterozygous", "count": 2, "phase_aware": True}],
                 "excludes": [{**base, "zygosity": "homozygous"}],
                 "headline_phased": f"Two different pathogenic {gname} variants were found, one on each copy of the gene.", "state_phased": "risk",
                 "text_phased": f"{short} needs a pathogenic variant on both copies of {gname}."},
                {"id": f"{cid}{sfx}_carrier", "title": f"One copy of a pathogenic {gname} variant", "state": "carrier", "counts_as_detected": False,
                 "headline": f"One copy of a pathogenic {gname} variant was found (carrier state).",
                 "text": f"A carrier of one pathogenic {gname} variant does not have {short}, which is recessive.",
                 "requires": [{**base, "zygosity": "heterozygous", "count": 1, "phase_aware": True}],
                 "excludes": [{**base, "zygosity": "heterozygous", "count": 2, "phase_aware": True}, {**base, "zygosity": "homozygous"}]},
            ]
        elif inh == "XL":
            rules += [
                {"id": f"{cid}_male", "title": f"A pathogenic {gname} variant in a male", "state": "risk", "counts_as_detected": True, "sex": "male",
                 "headline": f"A pathogenic {gname} variant filed for {short} was found in a male.",
                 "text": f"{short} is X-linked; a male has one copy of {gname}, so one pathogenic variant can cause it.",
                 "requires": [{**base, "zygosity": "hemizygous"}], "excludes": []},
                {"id": f"{cid}_female_homozygous", "title": f"Two pathogenic {gname} variant copies in a female", "state": "risk", "counts_as_detected": True,
                 "sex": "female", "headline": f"Two copies of a pathogenic {gname} variant were found in a female.",
                 "text": f"{short} is X-linked and mainly affects males; two affected copies in a female are rare and need clinical review.",
                 "requires": [{**base, "zygosity": "homozygous"}], "excludes": []},
                {"id": f"{cid}_female_carrier", "title": f"One pathogenic {gname} variant in a female", "state": "carrier", "counts_as_detected": False,
                 "sex": "female", "headline": f"One copy of a pathogenic {gname} variant was found in a female (carrier state).",
                 "text": f"{short} is X-linked; a female carrier usually does not have it, and a son could inherit it.",
                 "requires": [{**base, "zygosity": "heterozygous"}], "excludes": [{**base, "zygosity": "homozygous"}]},
            ]
        else:
            raise ValueError(f"{cid}: inheritance {inh!r} has no rule pattern")
    return rules


def build_gene_conditions(entries: list[dict], cur: dict) -> dict:
    by_id = {e["entry_id"]: e for e in entries}
    conds: dict[str, dict] = {}
    for eid, g in sorted(cur["gene_screen"].items(), key=lambda kv: kv[1]["condition_id"]):
        e = by_id[eid]
        genes, short = g["genes"], g["short"]
        blind = [{"text": t, "claims": [], "pmids": []} for t in (e.get("assay_requirements") or {}).get("blind_spots") or []]
        tail = "; deletions and rearrangements were not assessed." if g.get("deletions_not_assessed") else "."
        from risk.allergy_genetics import gencc_records
        clingen = [r for r in gencc_records(e) if r.get("clingen") is True]
        conds[g["condition_id"]] = {
            "name": e["condition"], "short": short, "genes": genes, "inheritance": _INHERITANCE_WORDS[g["inheritance"]], "kind": "mendelian",
            "description": str(e.get("clinical_validity") or e.get("mechanism") or ""),
            "headline_none": f"No pathogenic {'/'.join(genes)} small variant filed for {short} was found{tail}",
            "blind_spots": blind, "frequency": None, "description_claims": [], "named_variants": [], "rules_only": True, "section": "allergy",
            "deletions_not_assessed": bool(g.get("deletions_not_assessed")), "category": "", "min_exon_fraction": 0.9,
            "validity": (clingen[0]["classification"].upper() if clingen else ""),
            "allergy_entry": eid,
            "genotype_rules": _rules(g["condition_id"], genes, g["inheritance"], short, g["traits"], bool(g.get("trait_unspecified"))),
        }
        named = cur.get("named_rules", {}).get(g["condition_id"])
        if named:
            # published named variants come first, so a named variant is reported as itself rather than by the generic ClinVar rule
            conds[g["condition_id"]]["genotype_rules"] = named["rules"] + conds[g["condition_id"]]["genotype_rules"]
            conds[g["condition_id"]]["named_variants"] = named["named_variants"]
    return {"about": "Built by tools/build_allergy_registry.py from data/allergy/curation.json; read by risk.allergy_genetics.gene_registry.",
            "conditions": conds}


def _dump(doc: dict) -> str:
    return json.dumps(doc, indent=1, ensure_ascii=False, sort_keys=False) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    cur = json.loads(CURATION.read_text(encoding="utf-8"))
    entries = load_entries()
    reg, notes = build_registry(entries, cur)
    gc = build_gene_conditions(entries, cur)
    from risk.allergy_genetics import validate_registry
    problems = validate_registry(reg)
    for n in notes:
        print("note:", n)
    if problems:
        print("\n".join("PROBLEM: " + p for p in problems))
        return 1
    stale = [p for p, d in ((REGISTRY, reg), (GENE_CONDITIONS, gc)) if not p.exists() or p.read_text(encoding="utf-8") != _dump(d)]
    if a.check:
        if stale:
            print("out of date:", ", ".join(str(p.relative_to(ROOT)) for p in stale), "(run python3 -m tools.build_allergy_registry)")
            return 1
        return 0
    for p, d in ((REGISTRY, reg), (GENE_CONDITIONS, gc)):
        p.write_text(_dump(d), encoding="utf-8")
    print(f"wrote {len(reg['entries'])} entries and {len(gc['conditions'])} gene conditions")
    return 0


if __name__ == "__main__":
    sys.exit(main())
