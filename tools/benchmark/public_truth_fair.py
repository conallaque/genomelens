# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A fair head-to-head of GenomeLens and PharmCAT against the GeT-RM consensus, the same way for both (lane E, T1 Part 1b, 2026-12-04; owner request).

    python3 -m tools.benchmark.public_truth_fair --cache DIR --out validation/public_truth/results/fair_head_to_head.json [--markdown FILE]

INPUTS (read from the lane cache the two runners wrote, never from a person's data): `<cache>/t1/pgx/<sample>.json` (the production GenomeLens PGx path, `public_truth_pgx`)
and `<cache>/pharmcat/<sample>/<sample>.report.json` (PharmCAT v3.4.0, `public_truth_pharmcat`); truth `validation/public_truth/getrm_pgx.tsv`.

THE SAME RULES FOR BOTH TOOLS.
 (a) EXACT DIPLOTYPE. The tool's own stated diplotype, as an unordered pair of allele names, must equal one of the pairs the GeT-RM consensus allows (an "or" or a parenthesized
     allele gives alternatives). A panel limit is a miss for both tools. A tool that states no diplotype for a gene (a phenotype or an activity score only) misses. A tool that lists
     alternatives misses (it did not name one), and the row says whether the truth was among them. Only name aliases are applied, to both tools alike: CYP2C19 PharmCAT *38 is *1,
     SLCO1B1 *1A is *1 and *1B is *37, PharmCAT's UGT1A1 "*80+*28" is *28. DPYD and VKORC1 are compared as variant counts (their GeT-RM entries are variants, not stars).
 (b) PHENOTYPE. The tool's own stated phenotype (its code or CPIC term) against the phenotype CPIC gives for the consensus diplotype (CPIC tables in
     `validation/public_truth/cpic_phenotypes.json`; CYP2C9 and DPYD from CPIC activity scores, VKORC1 from the genotype). A tool that states none for a gene is "none stated", not a miss.
 (c) RESOLUTION. For every allele GeT-RM names in these genes, whether the tool's definitions can express it: PharmCAT from the allele definitions inside its jar, GenomeLens from the
     sites its star-allele tables and CPIC definitions read.
 (d) CAUSES. Every GenomeLens miss in (a) gets one cause: no_diplotype_stated, allele_outside_panel (a consensus allele the program has no site for), alternatives_listed, site_unread,
     both_tools_agree_with_each_other (the other tool makes the same call, so the consensus name or the truth is the suspect), or call_differs.
"""
from __future__ import annotations

import argparse
import json
import re
import sys
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

from tools.benchmark import public_truth_pharmcat as P

ROOT = Path(__file__).resolve().parents[2]
GENES = P.GENES
CODE = {"Normal Metabolizer": "NM", "Normal Function": "NM", "Intermediate Metabolizer": "IM", "Likely Intermediate Metabolizer": "IM", "Decreased Function": "IM",
        "Poor Metabolizer": "PM", "Likely Poor Metabolizer": "PM", "Poor Function": "PM", "Rapid Metabolizer": "RM", "Increased Function": "RM", "Ultrarapid Metabolizer": "UM"}
CYP2C9_AS = {"*1": 1.0, "*2": 0.5, "*3": 0.0, "*5": 0.0, "*6": 0.0, "*8": 0.5, "*11": 0.5, "*13": 0.0, "*14": 0.5}
DPYD_ALIAS = {"c.299_302del": "c.295_298delTCAT"}      # GeT-RM's spelling of the same deletion


def dpyd_activity() -> dict[str, float]:
    """Per-variant activity value (0, 0.5, 1) for DPYD, read from CPIC's own allele-function table (data/cpic_cc0/diplotype_tables.json). Keyed by every
    coding name in an allele label ("c.1236G>A", "c.1601G>A"); the label's star name or HapB3 grouping does not matter. SCORER CORRECTION 2026-12-05: this
    replaces two hand-written sets that left out alleles CPIC defines (c.1314T>G, c.2279C>T, c.1774C>T, c.1024G>A, ...)."""
    table = json.loads((ROOT / "data/cpic_cc0/diplotype_tables.json").read_text())["genes"]["DPYD"]["alleles"]
    out: dict[str, float] = {}
    for label, v in table.items():
        names = re.findall(r"c\.[\w>+\-_.]+", label)
        for n in names:
            if n == "c.1129-5923C>G":
                continue                              # co-reported with c.1236G>A as HapB3; the pair is scored once, by c.1236G>A
            out[n] = float(v["activity"])
    return out


def dpyd_as(counts: dict) -> float:
    """CPIC's DPYD gene activity score: the sum of the two lowest variant values, a missing haplotype counting as the reference (1.0)."""
    act = dpyd_activity()
    vals = []
    for n, (lo, _) in counts.items():
        n = DPYD_ALIAS.get(n, n)
        if n == "c.1129-5923C>G":
            continue
        vals += [act.get(n, 1.0)] * lo
    vals += [1.0, 1.0]
    return sum(sorted(vals)[:2])


def as_to_code(score: float) -> str:
    return "NM" if score >= 2 else "IM" if score >= 1 else "PM"


def phenotype_truth(gene: str, consensus: str, options: set, cpic: dict) -> set[str] | None:
    """The set of CPIC phenotype codes the consensus allows, or None where CPIC (or this table) does not translate it."""
    if gene == "VKORC1":
        return {{"GG": "NM", "GA": "IM", "AA": "PM"}[consensus]} if consensus in ("GG", "GA", "AA") else None
    if gene == "DPYD":
        if "exon" in consensus:
            return None
        counts = P.dpyd_counts(consensus, True)
        return {as_to_code(dpyd_as(counts))}
    if gene == "CYP2C9":
        out = set()
        for pair in options:
            if all(a in CYP2C9_AS for a in pair):
                out.add(as_to_code(sum(CYP2C9_AS[a] for a in pair)))
            else:
                return None
        return out or None
    table = cpic.get(gene) or {}
    out = set()
    for pair in options:
        key = "/".join(pair)
        key2 = "/".join(sorted(pair, key=lambda a: (len(a), a)))
        hit = table.get(key) or table.get(key2) or table.get("/".join(reversed(pair)))
        if hit is None:
            return None
        out.add(CODE.get(hit, "IND"))
    return out or None


def pc_phenotype(call: dict | None) -> str | None:
    if not call or not call["phenotypes"]:
        return None
    ph = call["phenotypes"][0]
    return CODE.get(ph, "IND" if ph in ("Indeterminate", "No Result") else None)


def pc_expressible() -> dict[str, set[str]]:
    jar = P.pharmcat_dir() / "pharmcat.jar"
    out = {}
    with zipfile.ZipFile(jar) as z:
        for gene in GENES:
            name = f"org/pharmgkb/pharmcat/definition/alleles/{gene}_translation.json"
            if name in z.namelist():
                d = json.loads(z.read(name))
                out[gene] = {a["name"] for a in d.get("namedAlleles", [])}
    return out


def gl_expressible() -> dict[str, set[str]]:
    from pgx import core, dpyd
    from pgx import drug_phenotypes as D
    out: dict[str, set[str]] = defaultdict(set)
    for gene, gd in core.GENES.items():
        for v in gd["variants"]:
            for star in re.split(r"[/ ]+", str(v.get("star_allele") or "")):
                if star:
                    out[gene].add(star)
    for a in dpyd.DPYD_ALLELES.values():
        out["DPYD"].add(a.name if hasattr(a, "name") else str(a))
    defs = D._defs()
    for gene in D.GENES:
        out[gene] |= set(defs[gene]["alleles"].keys())
    return out


def gl_stated(g: dict | None) -> tuple[str, object]:
    """('pair', tuple) | ('alternatives', [pairs]) | ('none', None) for one gene of the program's output."""
    if not g:
        return "none", None
    d = g.get("cpic_diplotype") or g.get("diplotype")
    if d:
        return "pair", d
    alts = g.get("alternatives")
    if alts:
        return ("pair", alts[0]) if len(alts) == 1 else ("alternatives", alts)
    return "none", None


def load(cache: Path, samples: list[str]) -> tuple[dict, dict]:
    gl, pc = {}, {}
    for s in samples:
        a = cache / "t1" / "pgx" / f"{s}.json"
        if not a.exists():
            a = cache / "pgx" / f"{s}.json"                # the unseen-set cache keeps the GenomeLens results in <cache>/pgx
        b = cache / "pharmcat" / s / f"{s}.report.json"
        if a.exists():
            gl[s] = json.loads(a.read_text())["genes"]
        if b.exists():
            pc[s] = P.diplotypes(json.loads(b.read_text()))
    return gl, pc


def pair_of(label: str, gene: str) -> tuple[str, ...]:
    label = label.replace("*80+*28", "*28")
    return P.norm_pair(label, gene)


def exact(gene: str, consensus: str, kind: str, call, options: set) -> dict:
    """One tool's exact-diplotype outcome for one sample-gene."""
    if kind == "none":
        return {"outcome": "no_diplotype_stated"}
    if kind == "alternatives":
        pairs = {pair_of(x, gene) for x in call}
        return {"outcome": "alternatives_listed", "truth_among_alternatives": bool(pairs & options), "alternatives": list(call)}
    label = call
    if gene == "VKORC1":
        want = {"GG": 0, "GA": 1, "AA": 2}.get(consensus)
        got = label.count("variant")
        return {"outcome": "match" if want == got else "differs", "call": label}
    if gene == "DPYD":
        want, got = P.dpyd_counts(consensus, True), P.dpyd_counts(label, False)
        keys = set(want) | set(got)
        ok = all(want.get(k, (0, 0))[0] <= got.get(k, (0, 0))[0] <= want.get(k, (0, 0))[1] for k in keys)
        return {"outcome": "match" if ok else "differs", "call": label}
    pair = pair_of(label, gene)
    if "Unknown" in label or "No Result" in label:
        return {"outcome": "no_call", "call": label}
    return {"outcome": "match" if pair in options else "differs", "call": label}


_E960_SLCO = {"*1A": "*1", "*1B": "*37", "*17": "*15", "*21": "*20"}    # retired names mapped to current ones first (ledger E-907)


def outside_cpic(gene: str, consensus: str) -> list[str]:
    """E-960. The alleles the truth diplotype names that CPIC's allele table for the gene does not define (after the name aliases both tools already get), or [].
    A truth with such an allele is "not comparable" on the exact diplotype, for both tools alike. DPYD and VKORC1 are variant-count comparisons and are not affected."""
    if gene in ("DPYD", "VKORC1"):
        return []
    table = _cpic_alleles().get(gene)
    if not table:
        return []
    alias = _E960_SLCO if gene == "SLCO1B1" else P.ALIAS.get(gene, {})
    names = [alias.get(n, n) for n in re.findall(r"\*\d+[A-Za-z]?", consensus)]
    out = sorted({n for n in names if n not in table})
    if "undefined" in consensus:
        out.append("undefined")
    return out


_CPIC_CACHE: dict = {}


def _cpic_alleles() -> dict[str, set[str]]:
    if not _CPIC_CACHE:
        for g, v in json.loads((ROOT / "data/cpic_cc0/diplotype_tables.json").read_text())["genes"].items():
            _CPIC_CACHE[g] = set(v["alleles"])
    return _CPIC_CACHE


def assembly_truth(path: Path) -> dict[tuple[str, str], str]:
    """The consensus strings the scorer reads, from truth derived from phased assemblies (public_truth_assembly_pgx --derive). A gene the assemblies leave
    unresolved gets no entry (it is excluded, never guessed). Stars give "a/b" (PharmCAT's "*80+*28" is *28), DPYD gives "c.X het" per copy, VKORC1 GG/GA/AA."""
    out = {}
    for rec in json.loads(path.read_text())["samples"]:
        for gene, g in rec["genes"].items():
            if g.get("status") != "called" or gene not in GENES:
                continue
            al = g["alleles"]
            if gene == "VKORC1":
                out[(rec["sample"], gene)] = {0: "GG", 1: "GA", 2: "AA"}[sum("variant" in a for a in al)]
            elif gene == "DPYD":
                names = [n for a in al for n in re.findall(r"c\.[\w>+\-_.]+", a)]
                out[(rec["sample"], gene)] = ", ".join(f"{n} het" for n in names) if names else "no variants detected"
            else:
                out[(rec["sample"], gene)] = "/".join(a.replace("*80+*28", "*28") for a in al)
    return out


def run(cache: Path, subset: str = "all", truth_file: Path | None = None) -> dict:
    from tools.benchmark import public_truth_split as SP
    if truth_file:
        t = assembly_truth(truth_file)
        samples = sorted({s for s, _ in t})
    else:
        t = P.truth()
        held = SP.heldout_samples()
        samples = sorted({s for s, _ in t if subset == "all" or (subset == "heldout") == (s in held)})
    gl, pc = load(cache, samples)
    cpic = json.loads((ROOT / "validation/public_truth/cpic_phenotypes.json").read_text())["phenotypes"]
    pcx, glx = pc_expressible(), gl_expressible()
    rows = []
    for s in samples:
        if s not in gl or s not in pc:
            continue
        for gene in GENES:
            if (s, gene) not in t:
                continue
            cons = t[(s, gene)]
            options = P.getrm_options(cons, gene) if gene not in ("DPYD", "VKORC1") else set()
            pcall = pc[s].get(gene)
            plabel = (pcall["labels"][0] if pcall and pcall["labels"] else None)
            pk, pv = ("pair", plabel) if plabel else ("none", None)
            gk, gv = gl_stated(gl[s].get(gene))
            row = {"sample": s, "gene": gene, "getrm": cons}
            if gene == "DPYD" and "exon" in cons:
                row["structural"] = True
            nc = outside_cpic(gene, cons)
            if nc:
                row["not_comparable"] = nc
            row["pharmcat"] = exact(gene, cons, pk, pv, options)
            row["genomelens"] = exact(gene, cons, gk, gv, options)
            ptruth = phenotype_truth(gene, cons, options, cpic)
            g_ph = (gl[s].get(gene) or {}).get("phenotype_code")
            p_ph = pc_phenotype(pcall)
            row["phenotype"] = {"truth": sorted(ptruth) if ptruth else None, "pharmcat": p_ph, "genomelens": g_ph,
                                "pharmcat_ok": None if not ptruth or p_ph in (None, "IND") else p_ph in ptruth, "genomelens_ok": None if not ptruth or g_ph in (None, "IND") else g_ph in ptruth}
            # cause of a GenomeLens miss
            if row["genomelens"]["outcome"] != "match" and not row.get("structural"):
                named = {a for pair in options for a in pair if a != "*1"}      # options are alias-normalized already
                glg = gl[s].get(gene) or {}
                if row["genomelens"]["outcome"] == "no_diplotype_stated":
                    cause = "no_diplotype_stated"
                elif row["genomelens"]["outcome"] == "alternatives_listed":
                    cause = "alternatives_listed"
                elif named and not named <= glx.get(gene, set()):
                    cause = "allele_outside_panel: " + ", ".join(sorted(named - glx.get(gene, set())))
                elif (glg.get("callable_variants") or 0) < (glg.get("total_variants") or 0):
                    cause = "site_unread"
                elif row["pharmcat"]["outcome"] != "match" and row["pharmcat"].get("call") == row["genomelens"].get("call"):
                    cause = "both_tools_agree_with_each_other"
                else:
                    cause = "call_differs"
                row["genomelens"]["cause"] = cause
            rows.append(row)
    return {"set": "assembly" if truth_file else subset, "_truth": t, "samples": len({r["sample"] for r in rows}), "rows": rows, "expressible": {"pharmcat": {g: sorted(v) for g, v in pcx.items()}, "genomelens": {g: sorted(v) for g, v in glx.items() if g in GENES}}}


def summarize(res: dict) -> dict:
    out = {}
    t = res.get("_truth") or P.truth()
    for gene in GENES:
        rs = [r for r in res["rows"] if r["gene"] == gene and not r.get("structural")]
        a = {tool: Counter(r[tool]["outcome"] for r in rs) for tool in ("pharmcat", "genomelens")}
        phc = {}
        for tool in ("pharmcat", "genomelens"):
            c = Counter()
            for r in rs:
                if r["phenotype"]["truth"] is None:
                    c["truth_untranslated"] += 1
                elif r["phenotype"][tool] is None:
                    c["none_stated"] += 1
                elif r["phenotype"][tool] == "IND":
                    c["indeterminate"] += 1
                else:
                    c["ok" if r["phenotype"][tool + "_ok"] else "wrong"] += 1
            phc[tool] = dict(c)
        alias = P.ALIAS.get(gene, {})
        names = Counter(alias.get(a_, a_) for s_, g_ in t if g_ == gene for a_ in re.findall(r"\*\w+|c\.[\w>+\-_.]+", t[(s_, gene)]) if a_ != "*1")
        px, gx = set(res["expressible"]["pharmcat"].get(gene, [])), set(res["expressible"]["genomelens"].get(gene, []))
        out[gene] = {"n": len(rs), "exact": {k: dict(v) for k, v in a.items()}, "phenotype": phc,
                     "alleles_named_by_getrm": len(names), "expressible_by_pharmcat": sum(1 for n in names if n in px), "expressible_by_genomelens": sum(1 for n in names if n in gx),
                     "not_expressible_by_genomelens": sorted(n for n in names if n not in gx), "not_expressible_by_pharmcat": sorted(n for n in names if n not in px),
                     "genomelens_miss_causes": dict(Counter(r["genomelens"]["cause"].split(":")[0] for r in rs if "cause" in r["genomelens"]))}
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cache", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--set", choices=("development", "heldout", "all"), default="development",
                    help="development: the samples the rule does not hold out (the default); heldout: the sealed set, scored for the baseline and the final only; all: both, for a reproduction check")
    ap.add_argument("--assembly-truth", type=Path, help="score against truth derived from phased assemblies instead of GeT-RM (the unseen set); --set is ignored")
    ap.add_argument("--summary-only", action="store_true", help="write per-gene totals and the allele resolution but no per-sample rows (what is committed for the held-out set)")
    a = ap.parse_args(argv)
    res = run(a.cache, a.set, a.assembly_truth)
    res["summary"] = summarize(res)
    res.pop("_truth", None)
    if a.summary_only:
        res.pop("rows")
        res.pop("expressible", None)
    a.out.write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res["summary"], indent=1)[:6000])
    return 0


if __name__ == "__main__":
    sys.exit(main())
