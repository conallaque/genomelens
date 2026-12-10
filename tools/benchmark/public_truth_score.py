# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Score the program's PGx calls on public 1000 Genomes genomes against GeT-RM consensus genotypes (lane E, T1, 2026-12-04).

    python3 -m tools.benchmark.public_truth_score --results DIR [--out TABLE.json]

THE RULE. GeT-RM's consensus names every allele its assays found, many of them at sites the program does not read; its "*1" means "no
tested allele found". So each consensus diplotype is PROJECTED onto the program's own defining sites (which of those sites each allele
carries, from `validation/public_truth/pharmvar_star_sites.json` for the PharmVar genes and from CPIC's definitions for the rest), and the
program is scored on what it can see. Every sample and gene lands in exactly one bucket:

  concordant           the projected site dosages equal the program's at every site it read
  concordant_limit     concordant, but GeT-RM names an allele that carries none of the program's sites (a panel limit, not an error);
                       listed so the panel's limits can be checked against `pgx.state.PGX_CAPABILITY`
  discordant           a site both sides test disagrees: a real miss (a ledger row)
  getrm_ambiguous      GeT-RM's consensus is uncertain ("(*4)", "or", a suballele-dependent site) and its readings project differently
  getrm_unmapped       a GeT-RM allele name the tables cannot place (a legacy or unknown name)
  input_nocall         a site the program needs was not read from the callset (a filter or depth gap in the input, not the caller)

PHENOTYPE. Where CPIC's diplotype table translates the GeT-RM diplotype (`validation/public_truth/cpic_phenotypes.json`), the program's
phenotype is compared with CPIC's for it: `pheno_match`, `pheno_mismatch` (with the bucket above, so a panel-limit mismatch is told from a
real one), or `pheno_untranslated`.
"""
from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TRUTH = ROOT / "validation" / "public_truth"

#: Legacy GeT-RM names mapped to the sites they carry among the program's (PharmVar renamed or merged them).
LEGACY_SITES = {
    "SLCO1B1": {"*1A": [], "*1B": ["rs2306283:G"]},
    "NUDT15": {"*2": ["rs116855232:T"]},                  # NUDT15*2 is PharmVar's *3.002 (CPIC keeps the name)
}
#: Non-PharmVar genes: which of the program's sites each CPIC allele carries (CPIC allele definitions).
CPIC_SITES = {
    "TPMT": {"*3A": ["rs1800460:T", "rs1142345:C"], "*3B": ["rs1800460:T"], "*3C": ["rs1142345:C"], "*3D": ["rs1800460:T", "rs1142345:C"]},
}
DPYD_CODING = {"c.1905+1G>A": "rs3918290", "c.1679T>G": "rs55886062", "c.2846A>T": "rs67376798", "c.1236G>A": "rs56038477"}
DPYD_STARS = {"*2A": "rs3918290", "*13": "rs55886062"}
PHENO_CODE = (("ultrarapid", "UM"), ("ultra-rapid", "UM"), ("poor", "PM"), ("intermediate", "IM"), ("decreased", "IM"), ("rapid", "RM"),
              ("increased", "RM"), ("normal", "NM"), ("indeterminate", "IND"))


def phenotype_code(text: str | None) -> str | None:
    s = (text or "").lower()
    for word, code in PHENO_CODE:
        if word in s:
            return code
    return None


def load_truth(path: Path = TRUTH / "getrm_pgx.tsv") -> dict[tuple[str, str], str]:
    with path.open(encoding="utf-8") as h:
        return {(r["sample"], r["gene"]): r["getrm_consensus"] for r in csv.DictReader((ln for ln in h if not ln.startswith("#")), delimiter="\t")}


def readings(text: str) -> list[list[list[str]]]:
    """Every reading of a consensus diplotype: a list of two haplotypes, each a list of allele names. "(*4)" may be present or not;
    "X or Y" and "X(Y)" give both; "*28 + *60" is one haplotype carrying both."""
    if " or " in text and all("/" in side for side in text.split(" or ")):         # "*4/*5 or *5/*6": two possible diplotypes
        return [r for side in text.split(" or ") for r in readings(side)]
    text = text.replace(" or ", "|")
    if "/" not in text:
        return []
    out = [[]]
    for hap in text.split("/", 1):
        options = []
        for alt in hap.split("|"):
            alt = alt.strip()
            m = re.fullmatch(r"(\*\w+)\((\*\w+)\)", alt.replace(" ", ""))
            if m:                                              # "*1(*5)": GeT-RM could not tell the two apart
                options += [[m.group(1)], [m.group(2)]]
                continue
            parts = [p.strip() for p in alt.replace("(", "").replace(")", "").split("+") if p.strip()]
            if "(" in alt and len(parts) == 1:                 # "(*4)": an inferred allele, or the reference
                options += [parts, ["*1"]]
            else:
                options.append(parts)
        out = [[*prev, opt] for prev in out for opt in options]
    return out


def allele_sites(gene: str, allele: str, pharmvar: dict) -> tuple[set[str], set[str]] | None:
    """(sites its core carries, sites only some suballeles carry) among the program's, or None for an unplaceable name."""
    if allele == "*1":
        return set(), set()
    if allele in LEGACY_SITES.get(gene, {}):
        return set(LEGACY_SITES[gene][allele]), set()
    if gene in CPIC_SITES:
        return set(CPIC_SITES[gene].get(allele, [])), set()
    if gene == "SLCO1B1" and allele not in ("*5", "*14", "*15"):
        return None            # old and PharmVar names differ beyond *1A, *1B, *5, *14 and *15 (GeT-RM's *17 and *21 are not PharmVar's): not placed
    star = pharmvar["stars"].get(gene, {}).get(allele)
    if star is None:
        return None
    return set(star["core"]), set(star["some_suballeles"])


def project(gene: str, reading: list[list[str]], pharmvar: dict, panel: dict[str, str]):
    """(low dosage, high dosage over the program's sites, alleles carrying none of the program's sites) for one reading. A site only some
    suballeles of an allele carry may read either way, so each site has a range: its core dosage up to its core plus those."""
    lo = {f"{rs}:{a}": 0 for rs, a in panel.items()}
    hi = dict(lo)
    limited: list[str] = []
    for hap in reading:
        core_carried: set[str] = set()
        some_carried: set[str] = set()
        for allele in hap:
            placed = allele_sites(gene, allele, pharmvar)
            if placed is None:
                return None, None, []
            core, some = placed
            core_carried |= core
            some_carried |= some
            if not core and allele != "*1":                 # no core site on the panel: outside it, even if some suballeles carry a panel site (CYP2C19 *4)
                limited.append(allele)
        for s in core_carried:
            if s in lo:
                lo[s] += 1
                hi[s] += 1
        for s in some_carried - core_carried:
            if s in hi:
                hi[s] += 1
    return lo, hi, limited


def observed(gene_result: dict, panel: dict[str, str]) -> dict[str, int] | None:
    calls = gene_result.get("variant_calls") or {}
    out = {}
    for rs, a in panel.items():
        c = calls.get(rs)
        if not c or not c.get("called") or c.get("dosage") is None:
            return None
        out[f"{rs}:{a}"] = int(c["dosage"])
    return out


def score_star_gene(gene: str, text: str, result: dict, pharmvar: dict, panel: dict[str, str]) -> dict:
    """Compare on the sites the program READ. A site it could not read (a deletion site in a gVCF, whose reference blocks exclude indels) is
    dropped from the comparison; a consensus allele that sits on an unread site is a panel limit, listed as `unread_site_alleles`. A site
    only some suballeles of a consensus allele carry may read either way (its range is `project`'s low to high dosage)."""
    rs = readings(text)
    if not rs:
        return {"bucket": "getrm_unmapped", "detail": f"not a diplotype: {text!r}"}
    if gene == "CYP2D6" and STRUCTURAL.search(text.replace(" ", "")):
        return {"bucket": "structural_outside_snv_path", "detail": text}           # deletion, duplication or hybrid: only the read-based call can see it
    projected = [project(gene, r, pharmvar, panel) for r in rs]
    if any(p[0] is None for p in projected):
        return {"bucket": "getrm_unmapped", "detail": text}
    calls = result.get("variant_calls") or {}
    read = {rs_: a for rs_, a in panel.items() if (calls.get(rs_) or {}).get("called") and calls[rs_].get("dosage") is not None}
    if not read:
        return {"bucket": "input_nocall", "detail": "no defining site was read"}
    obs = {f"{rs_}:{a}": int(calls[rs_]["dosage"]) for rs_, a in read.items()}
    unread = {f"{rs_}:{a}" for rs_, a in panel.items() if rs_ not in read}
    free = OPTIONAL_UNLESS_NAMED.get(gene)
    if free and not any(n in text for n in free[1]):
        projected = [(p[0], {**p[1], free[0]: 2}, p[2]) for p in projected]
    fits = [p for p in projected if all(p[0][s] <= obs[s] <= p[1][s] for s in obs)]
    if not fits:
        return {"bucket": "discordant", "projected": {s: [projected[0][0][s], projected[0][1][s]] for s in obs}, "observed": obs, "detail": text}
    pins = {json.dumps({s: p[0][s] for s in obs}, sort_keys=True) for p in projected}
    uncertain = len(pins) > 1
    limits = sorted({a for p in fits for a in p[2]})
    unread_alleles = sorted({s for p in fits for s in unread if p[1][s] > 0})
    if limits or unread_alleles:
        out = {"bucket": "concordant_limit"}
        if limits:
            out["outside_panel"] = limits
        if unread_alleles:
            out["unread_site_alleles"] = unread_alleles
        return out
    return {"bucket": "concordant_uncertain" if uncertain else "concordant"}


def score_ugt1a1(text: str, result: dict) -> dict:
    """The program reads rs887829 (*80), a tag in strong linkage with *28 and *37; GeT-RM types the TA repeat. Proxy agreement only."""
    rs = readings(text)
    obs = observed(result, {"rs887829": "T"})
    if obs is None:
        return {"bucket": "input_nocall"}
    if not rs:
        return {"bucket": "getrm_unmapped", "detail": text}
    counts = {sum(1 for hap in r for a in hap if a in ("*28", "*37", "*80")) for r in rs}
    counts = {min(c, 2) for c in counts}
    if obs["rs887829:T"] in counts:
        return {"bucket": "proxy_concordant" if len(counts) == 1 else "proxy_concordant_uncertain"}
    return {"bucket": "proxy_discordant", "observed": obs, "detail": text}


def score_vkorc1(text: str, result: dict) -> dict:
    """GeT-RM types c.-1639G>A on the gene's (minus) strand: its A is the plus-strand T the program counts at rs9923231."""
    obs = observed(result, {"rs9923231": "T"})
    if obs is None:
        return {"bucket": "input_nocall"}
    t = text.replace("/", "").strip().upper()
    if len(t) != 2 or set(t) - {"G", "A"}:
        return {"bucket": "getrm_unmapped", "detail": text}
    return {"bucket": "concordant"} if t.count("A") == obs["rs9923231:T"] else {"bucket": "discordant", "detail": text, "observed": obs}


def score_dpyd(text: str, result: dict) -> dict:
    panel = {rs: a for rs, a in (("rs3918290", "T"), ("rs55886062", "C"), ("rs67376798", "A"), ("rs56038477", "T"))}
    obs = observed(result, panel)
    if obs is None:
        return {"bucket": "input_nocall"}
    want = {f"{rs}:{a}": 0 for rs, a in panel.items()}
    seen_hapb3_cause = False
    low = text.replace("\n", " ")
    for coding, rs in DPYD_CODING.items():
        for m in re.finditer(re.escape(coding) + r"\s*(het|hom)", low):
            want[f"{rs}:{panel[rs]}"] += 1 if m.group(1) == "het" else 2
    # haplotype notation: "c.1679T>G/ no variant detected" is one copy, "c.1679T>G/c.1679T>G" two, "c.1601G>A / c.2846A>T" one of each
    side = re.fullmatch(r"\s*(c\.\S+?)\s*/\s*(c\.\S+|no variants? detected)\s*", low)
    if side:
        for coding in side.groups():
            if coding in DPYD_CODING:
                want[f"{DPYD_CODING[coding]}:{panel[DPYD_CODING[coding]]}"] += 1
    for star, rs in DPYD_STARS.items():
        want[f"{rs}:{panel[rs]}"] += len(re.findall(re.escape(star) + r"(?![0-9A-Z])", low))
    if "c.1129-5923C>G" in low and "c.1236G>A" not in low:
        seen_hapb3_cause = True
    if seen_hapb3_cause and want != obs:
        return {"bucket": "getrm_ambiguous", "detail": "GeT-RM names the HapB3 cause, not the c.1236G>A tag the program reads", "observed": obs}
    return {"bucket": "concordant"} if want == obs else {"bucket": "discordant", "projected": want, "observed": obs, "detail": text}


def _pair(text: str) -> tuple[str, ...]:
    return tuple(sorted(str(text).replace(" ", "").split("/")))


LEGACY_NAT2 = {"*5": "rs1801280", "*6": "rs1799930", "*7": "rs1799931", "*14": "rs1801279"}     # old (nat.mbg.duth.gr) allele -> the CPIC site its defining variant is
NAT2_SITES = {"rs1801280": "C", "rs1799930": "A", "rs1799931": "A", "rs1801279": "A"}


def nat2_dosage_of_named(pair_text: str, defs: dict) -> dict[str, int]:
    """Dosage at the four legacy-allele sites implied by a CPIC diplotype, from CPIC's own allele definitions."""
    dose = dict.fromkeys(NAT2_SITES, 0)
    for allele in pair_text.split("/"):
        for site in (defs.get(allele) or {}).get("sites", []):
            if site["rsid"] in NAT2_SITES and site["allele"] == NAT2_SITES[site["rsid"]]:
                dose[site["rsid"]] += 1
    return dose


def score_nat2(text: str, result: dict, defs: dict) -> dict:
    """GeT-RM's NAT2 stars are the OLD nomenclature (its column header says so), which is not CPIC's: old *5 is 341T>C, *6 590G>A, *7 857G>A,
    *14 191G>A. So the consensus is read as dosage at those four sites and compared with the dosage the program's named diplotype(s) imply there
    (every named candidate reproduces the genome's letters, so they agree). Old alleles outside the four are not asserted either way."""
    rs = readings(text)
    if not rs:
        return {"bucket": "getrm_unmapped", "detail": text}
    named = {result["diplotype"]} if result.get("diplotype") else set()
    named |= {a for a in (result.get("alternatives") or []) if "/" in str(a)}
    if not named:
        return {"bucket": "input_nocall", "detail": result.get("reason")} if result.get("n_positions_read", 0) < result.get("n_positions", 0) else {"bucket": "engine_names_no_diplotype", "detail": result.get("reason")}
    seen = {json.dumps(nat2_dosage_of_named(n, defs), sort_keys=True) for n in named}
    if len(seen) > 1:
        return {"bucket": "input_nocall", "detail": "the named candidates disagree at the four sites"}
    got = json.loads(next(iter(seen)))
    truths = []
    for r in rs:
        d = dict.fromkeys(NAT2_SITES, 0)
        for hap in r:
            for allele in hap:
                if allele in LEGACY_NAT2:
                    d[LEGACY_NAT2[allele]] += 1
        truths.append(d)
    if got in truths:
        return {"bucket": "concordant" if len(truths) == 1 else "concordant_uncertain"}
    return {"bucket": "discordant", "program_sites": got, "getrm_sites": truths[0], "detail": text}


def score_cpic_defined(text: str, result: dict) -> dict:
    """CYP2B6 and NAT2: the program calls full CPIC diplotypes (pgx.drug_phenotypes). Where every candidate gives one phenotype it states the
    phenotype and lists the candidates as `alternatives` (no single `diplotype`); where they differ it says Indeterminate, with or without
    a diplotype. The consensus is compared as an unordered pair with every diplotype the program names, one or several."""
    rs = readings(text)
    if not rs:
        return {"bucket": "getrm_unmapped", "detail": text}
    pairs = {tuple(sorted("+".join(sorted(h)) for h in r)) for r in rs}
    excluded = set(result.get("alleles_excluded_unread") or [])
    truth_alleles = {a for r in rs for hap in r for a in hap}
    named = {_pair(result["diplotype"])} if result.get("diplotype") else set()
    named |= {_pair(a) for a in (result.get("alternatives") or []) if "/" in str(a)}
    indeterminate = result.get("phenotype_code") == "IND"
    if truth_alleles & excluded and not (named & pairs):
        return {"bucket": "program_cannot_call_allele", "alleles": sorted(truth_alleles & excluded), "detail": text,
                "named": sorted("/".join(n) for n in named), "phenotype_indeterminate": indeterminate}
    if not named:
        if result.get("n_positions_read", 0) < result.get("n_positions", 0):
            return {"bucket": "input_nocall", "detail": result.get("reason")}
        return {"bucket": "engine_names_no_diplotype", "detail": result.get("reason")}
    if named <= pairs and len(named) == 1:
        return {"bucket": "concordant_phenotype_indeterminate" if indeterminate else ("concordant" if len(pairs) == 1 else "concordant_uncertain")}
    if named & pairs:
        return {"bucket": "concordant_among_alternatives", "named": sorted("/".join(n) for n in named)}
    return {"bucket": "getrm_ambiguous" if len(pairs) > 1 else "discordant", "named": sorted("/".join(n) for n in named), "detail": text,
            "phenotype_indeterminate": indeterminate}


STAR_GENES = ("CYP2C9", "CYP2C19", "CYP3A5", "NUDT15", "SLCO1B1", "TPMT", "CYP2D6")
#: Sites whose allele GeT-RM's "*1" does not assert is absent: SLCO1B1 rs2306283 (388A>G, the old *1B, now *37; normal function). GeT-RM's own rows list *1B in
#: some samples and "*1/*1" in YRI samples that are almost all G/G there, so its "*1" covers both. The site is free unless the consensus names *1B or *37.
OPTIONAL_UNLESS_NAMED = {"SLCO1B1": ("rs2306283:G", ("*1B", "*37"))}
STRUCTURAL = re.compile(r"\*(5|13|36|61|63|68)\b|x\d")


def undeclared(gene: str, alleles: list[str]) -> list[str]:
    """Outside-panel alleles of non-normal CPIC function that the panel's declared limits (`pgx.state.PGX_CAPABILITY`) do not name."""
    from pgx import state
    cap = state.PGX_CAPABILITY.get(gene)
    named = " ".join(getattr(cap, "untested_significant_alleles", ()) or ())
    tables = json.loads((ROOT / "data" / "cpic_cc0" / "diplotype_tables.json").read_text())["genes"].get(gene, {}).get("alleles", {})
    out = []
    for a in alleles:
        function = (tables.get(a) or {}).get("function", "")
        if function and "normal" not in function.lower() and not re.search(re.escape(a) + r"(?![0-9A-Z])", named):
            out.append(f"{a} ({function})")
    return out


def score(results_dir: Path) -> dict:
    from pgx import core
    truth = load_truth()
    pharmvar = json.loads((TRUTH / "pharmvar_star_sites.json").read_text())
    cpic = json.loads((TRUTH / "cpic_phenotypes.json").read_text())["phenotypes"]
    panels = {g: {v["rsid"]: v["effect_allele"] for v in d["variants"]} for g, d in core.GENES.items()}
    nat2_defs = json.loads((ROOT / "data" / "cpic_cc0" / "allele_definitions.json").read_text())["genes"]["NAT2"]["alleles"]
    rows = []
    for (sample, gene), text in sorted(truth.items()):
        path = results_dir / f"{sample}.json"
        if not path.exists():
            continue
        result = json.loads(path.read_text())["genes"].get(gene)
        if result is None:
            rows.append({"sample": sample, "gene": gene, "getrm": text, "bucket": "not_called_by_program"})
            continue
        if gene in STAR_GENES:
            s = score_star_gene(gene, text, result, pharmvar, panels[gene])
        elif gene == "UGT1A1":
            s = score_ugt1a1(text, result)
        elif gene == "VKORC1":
            s = score_vkorc1(text, result)
        elif gene == "DPYD":
            s = score_dpyd(text, result)
        elif gene == "NAT2":
            s = score_nat2(text, result, nat2_defs)
        else:
            s = score_cpic_defined(text, result)
        truth_pheno = cpic.get(gene, {}).get(text)
        engine_code = result.get("phenotype_code")
        if truth_pheno is None:
            s["phenotype"] = "pheno_untranslated"
        else:
            s["phenotype"] = "pheno_match" if phenotype_code(truth_pheno) == engine_code else "pheno_mismatch"
            s["cpic_phenotype"], s["program_phenotype"] = truth_pheno, result.get("phenotype")
        if s.get("outside_panel"):
            s["undeclared_limit"] = undeclared(gene, s["outside_panel"])
        rows.append({"sample": sample, "gene": gene, "getrm": text, **s})
    summary = defaultdict(Counter)
    pheno = defaultdict(Counter)
    for r in rows:
        summary[r["gene"]][r["bucket"]] += 1
        pheno[r["gene"]][r.get("phenotype", "n/a")] += 1
    return {"rows": rows, "by_gene": {g: dict(c) for g, c in sorted(summary.items())}, "phenotype_by_gene": {g: dict(c) for g, c in sorted(pheno.items())}}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--out", type=Path)
    args = ap.parse_args(argv)
    s = score(args.results)
    if args.out:
        args.out.write_text(json.dumps(s, indent=1) + "\n", encoding="utf-8")
    for g, c in s["by_gene"].items():
        print(g, dict(c), "| phenotype", s["phenotype_by_gene"][g])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
