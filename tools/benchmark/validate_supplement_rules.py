# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""How often each genotype supplement rule fires, by 1000 Genomes superpopulation: a firing rate, not an accuracy
(D9, 2026-11-23).

Layer: outside the product (benchmark tooling). It reads public 1000 Genomes genotypes already on this machine and
calls the engine's own rule functions in `wellness.supplements`. It reads no other genome, no lab file and no run
folder, and it downloads nothing.

WHAT A FIRING RATE SAYS, AND WHAT IT DOES NOT. The share of people a rule would suggest a product to. A rule that
fires for nearly everyone (above 90%) or nearly no one (below 2%) does not tell people apart, whatever its evidence.
A rate says nothing about whether a suggestion is right for anyone, so it is never an accuracy.

A rule that suggests a product to everyone may still tell people apart by how strongly it suggests it, or by whether
a variant is carried at all (a baseline product shown with "no variant carried" is not the same as one a variant
selected). So the report also counts, among the founders a rule suggests a product to, how many rest on a carried
variant and the strongest tier of the suggestion (essential, recommended, optional).

HOW A RULE IS COUNTED.
  - Each rule's loci are the rsID literals in the rule function's own code (comments and docstrings aside), so this
    list cannot drift from the engine.
  - A sample counts for a rule only when every one of the rule's loci was read. Otherwise it is "not assessable" for
    that rule, never "did not fire".
  - The rule is called on a genotype table holding only those loci, with no other context (no wellness, carrier,
    tier-1 or PheWAS result). A rule that would read such a result is counted on its genotype part only; the report
    says which rules take one.
  - Founders only (FatherID and MotherID both 0 in the pedigree), so a family is not counted twice.

SOURCES (any combination):
  --vcf FILE ...       per-sample GRCh38 VCFs named <sample>.vcf.gz, each with a .tbi (the files themselves: this tool never looks for files of its own)
  --panel VCF          a multi-sample GRCh38 VCF, such as a region panel of the 1000 Genomes high-coverage set
  --regions DIR        per-locus files `<rsID>_chr<N>_<position>.tsv`, each the VCF records at one position of a
                       multi-sample panel (their sample columns named by the header of --panel, or --samples-from)
  --samples-from VCF   the VCF whose header names the sample columns of --regions
  --absent-is-reference
                       for per-sample files cut from a complete phased panel, which list only a sample's non-reference
                       sites: there an absent record at a rule locus is read as reference. Off by default, because in
                       an ordinary variant-only callset an absent record is not evidence of anything.

    python -m tools.benchmark.validate_supplement_rules --pedigree PED [--vcf FILE ...] [--panel VCF]
        [--regions DIR --samples-from VCF] [--absent-is-reference] --out OUT_DIR
"""
from __future__ import annotations

import argparse
import ast
import inspect
import json
import re
import textwrap
from collections import Counter
from collections.abc import Callable
from pathlib import Path
from typing import Any

import pandas as pd

#: a rule firing for more than this share of assessable founders, or fewer than LOW, does not tell people apart
HIGH, LOW = 0.90, 0.02
#: the rule functions' extra arguments, all passed as None: the context a real run would give them
CONTEXT_ARGS = ("wellness", "phewas", "carrier", "tier1")
OUTPUT_NAMES = ("supplement_rule_rates.json", "supplement_rule_rates.md")


def _rsid_literals(fn: Callable) -> tuple[str, ...]:
    """The rsIDs written as string literals in `fn`'s code: what it looks up, not what a comment mentions."""
    tree = ast.parse(textwrap.dedent(inspect.getsource(fn)))
    body = tree.body[0].body if tree.body and isinstance(tree.body[0], ast.FunctionDef) else []
    if body and isinstance(body[0], ast.Expr) and isinstance(getattr(body[0], "value", None), ast.Constant):
        body = body[1:]                                    # the docstring
    found = {n.value for stmt in body for n in ast.walk(stmt)
             if isinstance(n, ast.Constant) and isinstance(n.value, str) and re.fullmatch(r"rs\d+", n.value)}
    return tuple(sorted(found))


def rules() -> dict[str, tuple[Callable, tuple[str, ...], tuple[str, ...]]]:
    """rule name -> (the engine's function, the loci its code reads, the context arguments it takes)."""
    from wellness import supplements as S
    out: dict[str, tuple[Callable, tuple[str, ...], tuple[str, ...]]] = {}
    for name, fn in inspect.getmembers(S, inspect.isfunction):
        if name.startswith("_rule_") and fn.__module__ == S.__name__:
            loci = _rsid_literals(fn)
            context = tuple(a for a in inspect.signature(fn).parameters if a in CONTEXT_ARGS)
            out[name.removeprefix("_rule_")] = (fn, loci, context)
    return out


def genotype_table(genotypes: dict[str, str]) -> pd.DataFrame:
    """The engine's genotype table for one sample, holding only `genotypes` (rsID -> two-letter genotype)."""
    from core import assay
    from core.rsid_coordinates import lookup
    rows = []
    for rsid, gt in genotypes.items():
        c = lookup(rsid)
        rows.append({"rsid": rsid, "chrom": str(c.chrom) if c else "", "pos": int(c.pos) if c else 0,
                     "genotype": gt, "source": "explicit", "depth": 30})
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype", "source", "depth"]).set_index("rsid")
    df.attrs["build"] = "grch38"
    return assay.stamp(df, assay.WGS)


#: strongest first; a tier the rule makes up is counted under its own name after these
TIER_ORDER = ("essential", "recommended", "optional")


def suggestions(fn: Callable, loci: tuple[str, ...], context: tuple[str, ...], genotypes: dict[str, str]
                ) -> list[dict] | None:
    """The products the rule suggests for these genotypes (decision `genotype_suggested`); None when one of its loci
    was not read."""
    if any(rs not in genotypes for rs in loci):
        return None
    out = fn(genotype_table({rs: genotypes[rs] for rs in loci}), *[None] * len(context))
    return [i for i in out or [] if isinstance(i, dict) and i.get("decision") == "genotype_suggested"]


def fires(fn: Callable, loci: tuple[str, ...], context: tuple[str, ...], genotypes: dict[str, str]) -> bool | None:
    """Whether the rule suggests a product for these genotypes; None when one of its loci was not read."""
    got = suggestions(fn, loci, context, genotypes)
    return None if got is None else bool(got)


def strongest_tier(items: list[dict]) -> str:
    """The strongest tier among a founder's suggestions: essential, then recommended, then optional."""
    tiers = [str(i.get("tier", "")) for i in items]
    return next((t for t in TIER_ORDER if t in tiers), tiers[0] if tiers else "")


def founders(pedigree: Path) -> dict[str, str]:
    """Founder sample -> superpopulation, from the 1000 Genomes pedigree."""
    out = {}
    for line in pedigree.read_text().splitlines():
        a = line.split()
        if len(a) >= 7 and a[0] != "FamilyID" and a[2] == "0" and a[3] == "0":
            out[a[1]] = a[6]
    return out


def _genotype(rec, sample: str) -> str | None:
    gt = rec.samples[sample].get("GT")
    alleles = (rec.ref, *(rec.alts or ()))
    if not gt or any(g is None for g in gt) or len(gt) != 2:
        return None
    called = [alleles[g] for g in gt]
    return "".join(sorted(called)) if all(len(a) == 1 for a in called) else None


def read_loci(path: Path, loci: tuple[str, ...], samples: list[str] | None = None, *,
              absent_is_reference: bool = False) -> dict[str, dict[str, str]]:
    """sample -> {rsID: genotype} at `loci` from one VCF. A locus with no SNV record is left out, or read as reference
    when `absent_is_reference` (see the module docstring)."""
    import pysam

    from core.rsid_coordinates import lookup
    vcf = pysam.VariantFile(str(path))
    names = samples or list(vcf.header.samples)
    out: dict[str, dict[str, str]] = {s: {} for s in names}
    for rs in loci:
        c = lookup(rs)
        if c is None:
            continue
        chrom = next((x for x in (f"chr{c.chrom}".replace("chrchr", "chr"), str(c.chrom).replace("chr", ""))
                      if x in vcf.header.contigs), None)
        recs = [r for r in vcf.fetch(chrom, c.pos - 1, c.pos) if r.pos == c.pos] if chrom else []
        for s in names:
            for r in recs:
                gt = _genotype(r, s)
                if gt and gt != (r.ref or "") * 2:
                    out[s][rs] = gt
                    break
                if gt:
                    out[s].setdefault(rs, gt)
            if rs not in out[s] and absent_is_reference and chrom and c.ref and len(c.ref) == 1:
                out[s][rs] = c.ref.upper() * 2
    return out


def genotype_of(ref: str, alt: str, gt: str) -> str | None:
    """The two-letter genotype for a VCF genotype string (`0|1`, `1/1`, `.|.`; any `:`-separated fields after the call
    are ignored) at an SNV, or None when a call is missing or an allele is not one of A, C, G, T (an indel, `*`)."""
    alleles = [ref, *alt.split(",")]
    called = []
    for part in gt.split(":")[0].replace("/", "|").split("|"):
        if not part.isdigit() or int(part) >= len(alleles):
            return None
        called.append(alleles[int(part)])
    if len(called) != 2 or any(a not in ("A", "C", "G", "T") for a in called):
        return None
    return "".join(sorted(called))


def read_region_files(directory: Path, samples: list[str]) -> tuple[dict[str, dict[str, str]], dict[str, str]]:
    """(sample -> {rsID: genotype}, rsID -> why that file was not read) from the per-locus `.tsv` files in `directory`.

    A file is read only when it holds exactly one single-base record and a genotype column for every sample. Anything
    else is reported and never guessed at, so the founders show as not assessable for the rules that need that locus,
    and the report says why."""
    out: dict[str, dict[str, str]] = {s: {} for s in samples}
    skipped: dict[str, str] = {}
    for path in sorted(directory.glob("rs*_chr*_*.tsv")):
        rsid = path.name.split("_", 1)[0]
        rows = [line.split("\t") for line in path.read_text().splitlines() if line.strip()]
        snvs = [r for r in rows if len(r) > 4 and len(r[3]) == 1 and all(len(a) == 1 for a in r[4].split(","))]
        if len(snvs) != 1:
            skipped[rsid] = f"{len(snvs)} single-base records at the position, not exactly one"
            continue
        if len(snvs[0]) != 9 + len(samples):
            skipped[rsid] = f"{len(snvs[0]) - 9} genotype columns for {len(samples)} samples"
            continue
        ref, alt, gts = snvs[0][3], snvs[0][4], snvs[0][9:]
        for sample, gt in zip(samples, gts, strict=True):
            g = genotype_of(ref, alt, gt)
            if g:
                out[sample][rsid] = g
    return out, skipped


def merge_regions(genotypes: dict[str, dict[str, str]], regions: dict[str, dict[str, str]]) -> tuple[int, int]:
    """Add `regions` to `genotypes` in place. Where both hold a genotype for a sample and locus, the earlier reading
    stays, and the pair is counted: returns (pairs compared, pairs that differ)."""
    compared = differing = 0
    for sample, gts in regions.items():
        have = genotypes.setdefault(sample, {})
        for rsid, g in gts.items():
            if rsid in have:
                compared += 1
                differing += int(have[rsid] != g)
            else:
                have[rsid] = g
    return compared, differing


def rates(genotypes: dict[str, dict[str, str]], superpop: dict[str, str]) -> dict:
    """Per rule: the loci, the context it takes, and by superpopulation the founders assessable, fired, and the rate."""
    out = {}
    for name, (fn, loci, context) in sorted(rules().items()):
        tally: dict[str, Counter] = {}
        for sample, gts in genotypes.items():
            if sample not in superpop:
                continue
            got = suggestions(fn, loci, context, gts) if loci else []
            for group in (superpop[sample], "ALL"):
                t = tally.setdefault(group, Counter())
                t["founders"] += 1
                if got is None:
                    t["not_assessable"] += 1
                    continue
                t["assessable"] += 1
                if got:
                    t["fired"] += 1
                    t["carried"] += int(any(i.get("variant_carried", True) for i in got))
                    t[f"tier:{strongest_tier(got)}"] += 1
        by: dict[str, dict[str, Any]] = {
              g: {"founders": t["founders"], "assessable": t["assessable"], "fired": t["fired"],
                  "rate": round(t["fired"] / t["assessable"], 4) if t["assessable"] else None,
                  "on_a_carried_variant": t["carried"],
                  "strongest_tier": {k.removeprefix("tier:"): v for k, v in sorted(t.items()) if k.startswith("tier:")}}
              for g, t in sorted(tally.items())}
        overall, n = by.get("ALL", {}).get("rate"), by.get("ALL", {}).get("assessable", 0)
        out[name] = {"loci": list(loci), "takes_context": list(context), "by_superpopulation": by,
                     "note": ("by design: the rule never suggests a product" if not loci else
                              f"fires for nearly everyone ({n} founders assessable)" if overall is not None
                              and overall > HIGH else
                              f"fires for nearly no one ({n} founders assessable)" if overall is not None
                              and overall < LOW else "")}
    return out


def _share(k: int, n: int) -> str:
    return f"{k:,} ({k / n:.0%})"


def render_markdown(report: dict) -> str:
    groups = [*sorted({g for r in report["rules"].values() for g in r["by_superpopulation"]} - {"ALL"}), "ALL"]
    lines = ["# Supplement-rule firing rates by 1000 Genomes superpopulation", "",
             "A firing rate is the share of assessable founders a rule suggests a product to. It is not an accuracy: "
             "it says nothing about whether a suggestion is right for anyone.", "",
             f"Sources: {'; '.join(report['sources'])}. Founders only. Each cell is fired / assessable.", "",
             *([f"Region files not read: {'; '.join(f'{k} ({v})' for k, v in report['region_files_not_read'].items())}. "
                "The founders show as not assessable for any rule that needs one.", ""]
               if report.get("region_files_not_read") else []),
             *([f"Cross-check between sources: {c['pairs_compared']:,} genotype pairs compared, "
                f"{c['pairs_differing']:,} differ.", ""] if (c := report.get("cross_check_between_sources")) else []),
             "| Rule | Loci | " + " | ".join(groups) + " | Note |", "|" + "---|" * (len(groups) + 3)]
    for name, r in report["rules"].items():
        cells = []
        for g in groups:
            v = r["by_superpopulation"].get(g)
            cells.append(f"{v['fired']} / {v['assessable']}" + (f" ({v['rate']:.0%})" if v and v["rate"] is not None
                                                                 else "") if v else "")
        parts = [r["note"]] + ([f"takes {', '.join(r['takes_context'])}, passed as none"] if r["takes_context"] else [])
        note = "; ".join(x for x in parts if x)
        lines.append(f"| {name} | {', '.join(r['loci']) or 'none'} | " + " | ".join(cells) + f" | {note} |")
    lines += ["", "## What a suggestion rests on (all superpopulations)", "",
              "Among the founders a rule suggests a product to: how many of those rest on a carried variant (the rest "
              "are a baseline suggestion with no variant carried), and the strongest tier of the suggestion.", "",
              "| Rule | Suggested to | On a carried variant | Essential | Recommended | Optional |", "|---|---|---|---|---|---|"]
    for name, r in report["rules"].items():
        a = r["by_superpopulation"].get("ALL")
        if not a or not a["fired"]:
            continue
        n, tiers = a["fired"], a.get("strongest_tier", {})
        lines.append(f"| {name} | {n:,} | {_share(a['on_a_carried_variant'], n)} | "
                     f"{_share(tiers.get('essential', 0), n)} | {_share(tiers.get('recommended', 0), n)} | "
                     f"{_share(tiers.get('optional', 0), n)} |")
    return "\n".join(lines) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--pedigree", type=Path, required=True)
    ap.add_argument("--vcf", type=Path, nargs="+", help="per-sample VCFs, named by the caller")
    ap.add_argument("--panel", type=Path)
    ap.add_argument("--regions", type=Path)
    ap.add_argument("--samples-from", type=Path)
    ap.add_argument("--absent-is-reference", action="store_true")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args(argv)
    if not (args.vcf or args.panel or args.regions):
        ap.error("give --vcf, --panel, --regions or a combination")
    if args.regions and not (args.samples_from or args.panel):
        ap.error("--regions needs --samples-from (or --panel) to name its sample columns")
    loci = tuple(sorted({rs for _fn, ls, _c in rules().values() for rs in ls}))
    superpop = founders(args.pedigree)
    genotypes: dict[str, dict[str, str]] = {}
    sources = []
    not_read: dict[str, str] = {}
    cross_check: dict[str, int] | None = None
    if args.panel:
        genotypes.update(read_loci(args.panel, loci))
        sources.append(f"a multi-sample panel ({len(genotypes)} samples)")
    if args.regions:
        import pysam
        names = list(pysam.VariantFile(str(args.samples_from or args.panel)).header.samples)
        region_gts, not_read = read_region_files(args.regions, names)
        compared, differing = merge_regions(genotypes, region_gts)
        cross_check = {"pairs_compared": compared, "pairs_differing": differing} if compared else None
        sources.append(f"per-locus region files of a multi-sample panel ({len(list(args.regions.glob('rs*.tsv')))} "
                       f"positions, {len(names)} samples)")
    if args.vcf:
        for path in sorted(args.vcf):
            sample = path.name.removesuffix(".vcf.gz")
            per = read_loci(path, loci, [sample], absent_is_reference=args.absent_is_reference)
            genotypes.setdefault(sample, {}).update(per.get(sample, {}))
        sources.append(f"per-sample VCFs ({len(args.vcf)})"
                       + (", absent records read as reference" if args.absent_is_reference else ""))
    report = {"what": "supplement-rule firing rates by 1000 Genomes superpopulation; not an accuracy",
              "sources": sources, "founders_counted": sum(1 for s in genotypes if s in superpop),
              "region_files_not_read": not_read, "cross_check_between_sources": cross_check,
              "rules": rates(genotypes, superpop)}
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / OUTPUT_NAMES[0]).write_text(json.dumps(report, indent=1) + "\n")
    (args.out / OUTPUT_NAMES[1]).write_text(render_markdown(report))
    print(f"{report['founders_counted']} founders; wrote {', '.join(OUTPUT_NAMES)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
