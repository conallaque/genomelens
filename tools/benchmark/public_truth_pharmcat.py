# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PharmCAT v3.4.0 on the GeT-RM reference genomes in 1000 Genomes 30x, beside GenomeLens and the GeT-RM consensus (lane E, T1 Part 1, 2026-12-04).

    python3 -m tools.benchmark.public_truth_pharmcat --run --cache DIR [--shard K/N] [--samples A,B]
    python3 -m tools.benchmark.public_truth_pharmcat --score --cache DIR [--out validation/public_truth/results/pharmcat_getrm.json]

PUBLIC DATA ONLY. For each sample the DRAGEN 3.7.6 hg38 gVCF is read remotely over PharmCAT's own regions (`pharmcat_regions.bed`), prepared with PharmCAT's preprocessor
(`pharmcat_vcf_preprocessor`, the installed v3.4.0 tool) against the GRCh38 reference, and run through `pharmcat.jar` (matcher, phenotyper, reporter JSON), all under the
Java 17 runtime the pinned installer put in the tools folder. Measurement only: nothing here changes a caller or a recommendation.

SCORING. PharmCAT's diplotype for a gene is compared with the GeT-RM consensus as an unordered pair of allele names (SLCO1B1 `*1B` and `*37` are the same allele). A GeT-RM
consensus with an "or" or a parenthesized allele is `getrm_ambiguous`: PharmCAT is concordant if it equals any alternative with the parenthesized allele present or absent.
Genes PharmCAT does not report from a VCF (CYP2D6 needs an outside call; NAT2 is not on its panel) are left out. This is an exact-name comparison over PharmCAT's full panel, which is
a stricter and different test from `public_truth_score` (GenomeLens at the sites it reads); the two are laid side by side, not merged.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import subprocess
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TOOLS = Path(os.environ.get("GENOMELENS_TOOLS_DIR") or Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "tools")
DRAGEN = "https://1000genomes-dragen.s3.amazonaws.com/data/dragen-3.7.6/hg38-graph-based"
GENES = ("CYP2C19", "CYP2C9", "CYP3A5", "TPMT", "NUDT15", "SLCO1B1", "UGT1A1", "CYP2B6", "DPYD", "VKORC1")
# PharmCAT 3.4 names the CYP2C19 reference allele *38 (the "no variant" allele GeT-RM and PharmVar call *1); SLCO1B1 *1B is *37.
# NUDT15: PharmVar lists the former *2 as NUDT15*3.002 (legacy label *2, PV03044: 55_56insGAGTCG rs746071566 with 7973C>T rs116855232), a suballele of *3: https://www.pharmvar.org/gene/NUDT15 (version 6.2.29, read 2026-12-04); CPIC's *3 carries the same variants (Lane B (2)).
ALIAS = {"SLCO1B1": {"*1B": "*37", "*1A": "*1"}, "CYP2C19": {"*38": "*1"}, "NUDT15": {"*2": "*3"}}
REF = Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "validation-public/ref/GRCh38_full_analysis_set_plus_decoy_hla.fa"


def pharmcat_dir() -> Path:
    found = sorted(TOOLS.glob("pharmcat-v*"))
    if not found:
        raise SystemExit("PharmCAT is not installed: python3 -m tools.install_pinned_tool pharmcat --yes")
    return found[-1]


def java_bin() -> str:
    from core.external_callers import java_home
    jh = java_home()
    if not jh:
        raise SystemExit("Java 17 is not installed: python3 -m tools.install_pinned_tool temurin_jre17 --yes")
    return str(Path(jh) / "bin" / "java")


def truth() -> dict[tuple[str, str], str]:
    with (ROOT / "validation/public_truth/getrm_pgx.tsv").open(encoding="utf-8") as h:
        return {(r["sample"], r["gene"]): r["getrm_consensus"] for r in csv.DictReader((ln for ln in h if not ln.startswith("#")), delimiter="\t") if r["gene"] in GENES}


def run_sample(sample: str, cache: Path, shim: str | None, absent_to_ref: bool = True) -> None:
    out = cache / "pharmcat" / sample
    done = out / f"{sample}.report.json"
    if done.exists():
        return
    out.mkdir(parents=True, exist_ok=True)
    pc = pharmcat_dir()
    raw = out / f"{sample}.slice.vcf.gz"
    subprocess.run(["bcftools", "view", "-R", str(pc / "pharmcat_regions.bed"), "--regions-overlap", "1", "-Oz", "-o", str(raw), f"{DRAGEN}/{sample}/{sample}.hard-filtered.gvcf.gz"],
                   check=True, cwd=out, capture_output=True)
    subprocess.run(["tabix", "-f", "-p", "vcf", str(raw)], check=True)
    for stray in out.glob("*.hard-filtered.gvcf.gz.tbi"):
        stray.unlink()
    # PharmCAT's preprocessor does not read gVCFs: keep the records whose genotype carries an alternate allele (that drops the reference blocks; `-a` then trims the <NON_REF> allele) and let it treat absent PGx sites as
    # reference (`--absent-to-ref`): in a gVCF an absent site is inside a reference block, or uncovered. That is how a PharmCAT user prepares DRAGEN output.
    vcf = out / f"{sample}.variants.vcf.gz"
    drop = subprocess.Popen(["bcftools", "view", "-i", 'GT="alt"', "-Ou", str(raw)], stdout=subprocess.PIPE)
    subprocess.run(["bcftools", "view", "-a", "-Oz", "-o", str(vcf)], stdin=drop.stdout, check=True)
    drop.wait()
    subprocess.run(["tabix", "-f", "-p", "vcf", str(vcf)], check=True)
    env = {**os.environ, "PYTHONPATH": shim or ""} if shim else dict(os.environ)
    subprocess.run([sys.executable, str(pc / "pharmcat_vcf_preprocessor"), "-vcf", str(vcf), "-G", *(["--absent-to-ref"] if absent_to_ref else []), "-refFna", str(REF), "-o", str(out), "-bf", sample, "-bcftools", "bcftools"],
                   check=True, cwd=pc, env=env, capture_output=True)
    pre = out / f"{sample}.preprocessed.vcf.bgz"
    subprocess.run([java_bin(), "-jar", str(pc / "pharmcat.jar"), "-vcf", str(pre), "-o", str(out), "-bf", sample, "-reporterJson"], check=True, capture_output=True)
    for name in (f"{sample}.slice.vcf.gz", f"{sample}.slice.vcf.gz.tbi", f"{sample}.variants.vcf.gz", f"{sample}.variants.vcf.gz.tbi",
                 f"{sample}.preprocessed.vcf.bgz", f"{sample}.preprocessed.vcf.bgz.csi"):         # the intermediate files this run wrote, by name
        (out / name).unlink(missing_ok=True)


def diplotypes(report: dict) -> dict[str, dict]:
    """gene -> {labels, phenotypes, call_source} from the reporter JSON."""
    out = {}
    for gene in GENES:
        g = (report.get("genes") or {}).get(gene)
        if not g:
            continue
        rd = g.get("recommendationDiplotypes") or g.get("sourceDiplotypes") or []
        out[gene] = {"labels": [d.get("label") for d in rd], "phenotypes": [p for d in (g.get("sourceDiplotypes") or []) for p in (d.get("phenotypes") or [])], "call_source": g.get("callSource")}
    return out


def norm_pair(label: str, gene: str) -> tuple[str, ...]:
    a = ALIAS.get(gene, {})
    parts = [p.strip() for p in re.split(r"/", label)]
    return tuple(sorted(a.get(p, p) for p in parts))


def getrm_options(consensus: str, gene: str) -> set[tuple[str, ...]]:
    """Every pair the consensus allows: "or" splits alternatives, a parenthesized allele is present or absent (absent reads as *1), "*1(*5)" is either name."""
    opts = set()
    for alt in re.split(r"\s+or\s+", consensus):
        base = alt.replace(" ", "")
        variants = {base}
        for m in re.finditer(r"(\*\w+)\((\*\w+)\)", base):
            variants = {v.replace(m.group(0), x, 1) for v in variants for x in (m.group(1), m.group(2))}
        final = set()
        for v in variants:
            final.add(re.sub(r"\(\*\w+\)", "*1", v))                 # the optional allele absent
            final.add(v.replace("(", "").replace(")", ""))              # ... or present
        for v in final:
            if "/" in v and all(v.split("/")):
                opts.add(norm_pair(v, gene))
    return opts


DPYD_NAMES = {"*9": "c.85T>C", "*9A": "c.85T>C", "*5": "c.1627A>G", "*2A": "c.1905+1G>A", "*13": "c.1679T>G"}


def dpyd_counts(label: str, consensus: bool) -> dict[str, tuple[int, int]]:
    """variant -> (min, max) copies. A consensus lists het variants ("c.X het"), star names ("*1/*9") or "c.X/ no variants detected"; PharmCAT writes "A/B", "A (heterozygous)", "Reference"."""
    out: dict[str, list[int]] = {}
    def add(name, lo, hi):
        cur = out.setdefault(name, [0, 0])
        cur[0] += lo
        cur[1] += hi
    text = label.replace("(heterozygous)", "@HET")
    if "het" in text and "/" not in text.replace("1129-5923", ""):
        for part in re.split(r",\s*", text):
            for n in re.findall(r"c\.[\w>+\-_.]+", part):
                add(n, 1, 1)
        return {k: (v[0], v[1]) for k, v in out.items()}
    for side in text.split("/"):
        names = set(re.findall(r"c\.[\w>+\-_.]+", side)) | {DPYD_NAMES[t] for t in re.findall(r"\*\w+", side) if t in DPYD_NAMES}
        het = "@HET" in side
        for n in names:
            add(n, 1, 1)
        if het and "/" not in text:
            for n in names:
                out[n] = [1, 1]
    return {k: (v[0], v[1]) for k, v in out.items()}


def ugt1a1_counts(label: str) -> dict[str, tuple[int, int]]:
    out = {k: [0, 0] for k in ("*28", "*37", "*6", "*27")}
    for side in label.split("/"):
        s = side.replace(" ", "")
        for allele in out:
            if re.search(re.escape(allele) + r"(?!\d)", s):
                lo = 0 if re.search(r"\(([^)]*)" + re.escape(allele), s) else 1
                out[allele][0] += lo
                out[allele][1] += 1
        if "*80" in s and "*28" not in s and "*37" not in s:        # *80 alone is PharmCAT's proxy for the TA-repeat allele
            out["*28"][0] += 1
            out["*28"][1] += 1
    return {k: (v[0], v[1]) for k, v in out.items()}


def score_gene(gene: str, consensus: str, call: dict | None, tested: frozenset[str] = frozenset()) -> dict:
    if not call or not call["labels"] or not call["labels"][0]:
        return {"bucket": "pharmcat_no_call"}
    label = call["labels"][0]
    if "Unknown" in label or "No Result" in label:
        return {"bucket": "pharmcat_no_call", "pharmcat": label}
    if gene == "VKORC1":
        want = {"GG": 0, "GA": 1, "AA": 2}.get(consensus)
        return {"bucket": "concordant" if want == label.count("variant") else "discordant", "pharmcat": label}
    if gene == "DPYD":
        if "exon 4 deletion" in consensus:
            return {"bucket": "getrm_structural", "pharmcat": label}
        want, got = dpyd_counts(consensus, True), dpyd_counts(label, False)
        extra = {n: c for n, c in got.items() if n not in want}               # a variant PharmCAT sees that this sample's consensus does not name: not asserted absent
        got_t = {n: c for n, c in got.items() if n in want}
        wrong = [n for n in set(want) | set(got_t) if not (want.get(n, (0, 0))[0] <= got_t.get(n, (0, 0))[0] <= want.get(n, (0, 0))[1])]
        if not wrong:
            return {"bucket": "concordant_pharmcat_more_specific" if extra else "concordant", "pharmcat": label}
        # PharmCAT's label shows two alleles, each a haplotype or one variant: a person with three or more named variants cannot show them all, so a consensus that names more
        # variants than the label carries, all of the label's variants among them, is a display limit and not a disagreement
        if got and all(n in want for n in got) and len(want) > len(got) and all(want[n][0] >= got.get(n, (0, 0))[0] for n in got) and set(wrong) <= set(want) - set(got):
            return {"bucket": "pharmcat_label_shows_two_alleles", "pharmcat": label, "sites": sorted(wrong)}
        return {"bucket": "discordant", "pharmcat": label, "sites": sorted(wrong)}
    if gene == "UGT1A1":
        want, got = ugt1a1_counts(consensus), ugt1a1_counts(label)
        wrong = [k for k in want if not (want[k][0] <= got[k][1] and got[k][0] <= want[k][1])]
        return {"bucket": "concordant_panel" if not wrong else "discordant", "pharmcat": label, **({"sites": wrong} if wrong else {})}
    got = norm_pair(label, gene)
    ambiguous = bool(re.search(r"\sor\s|\(", consensus))
    opts = getrm_options(consensus, gene)
    if got in opts:
        return {"bucket": "concordant_ambiguous" if ambiguous else "concordant", "pharmcat": label}
    if gene == "SLCO1B1":
        if any(t in consensus for t in ("*17", "*21")):
            return {"bucket": "getrm_unmapped", "pharmcat": label}            # the old and PharmVar names differ
        # GeT-RM's *1 does not assert 388A>G (*37, normal function) is absent: only a *37 PharmCAT sees beyond a plain *1 is more specific, not a disagreement
        if any(tuple(sorted(("*1" if x == "*37" else x) for x in o)) == tuple(sorted(("*1" if x == "*37" else x) for x in got)) and not any("*37" in y or "*1B" in y for y in (consensus,)) for o in opts):
            return {"bucket": "concordant_pharmcat_more_specific", "pharmcat": label}
    mine = list(got)
    for o in opts:                                                   # every non-*1 allele the consensus names is also in PharmCAT's call, which adds more: more specific
        rest = list(mine)
        if all((x == "*1" or (x in rest and not rest.remove(x))) for x in o):
            return {"bucket": "pharmcat_extra_allele", "pharmcat": label}
    return {"bucket": "discordant", "pharmcat": label}


def score(cache: Path, subset: str = "all") -> dict:
    from tools.benchmark import public_truth_split as SP
    t = truth()
    held = SP.heldout_samples()
    samples = sorted({s for s, _ in t if subset == "all" or (subset == "heldout") == (s in held)})
    rows = []
    tested = frozenset(n for (s_, g), c in t.items() if g == "DPYD" for n in dpyd_counts(c, True))
    for s in samples:
        p = cache / "pharmcat" / s / f"{s}.report.json"
        if not p.exists():
            continue
        calls = diplotypes(json.loads(p.read_text()))
        for gene in GENES:
            if (s, gene) in t:
                rows.append({"sample": s, "gene": gene, "getrm": t[(s, gene)], **score_gene(gene, t[(s, gene)], calls.get(gene), tested)})
    by = {g: dict(Counter(r["bucket"] for r in rows if r["gene"] == g)) for g in GENES}
    return {"samples": len({r["sample"] for r in rows}), "by_gene": by, "rows": rows}


GL_OK = ("concordant", "concordant_uncertain", "concordant_among_alternatives", "concordant_phenotype_indeterminate", "proxy_concordant", "proxy_concordant_uncertain", "concordant_limit")
PC_OK = ("concordant", "concordant_ambiguous", "concordant_panel", "concordant_pharmcat_more_specific", "pharmcat_extra_allele", "pharmcat_label_shows_two_alleles")


def sha256(path: Path) -> str:
    import hashlib
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def compare(pc: dict) -> dict:
    """PharmCAT against GenomeLens on the same sample-gene pairs: GenomeLens's bucket is from `results/pgx_getrm.json` (its own rule: scored at the sites it reads)."""
    gl = {(r["sample"], r["gene"]): r["bucket"] for r in json.loads((ROOT / "validation/public_truth/results/pgx_getrm.json").read_text())["rows"]}
    table: dict[str, Counter] = {g: Counter() for g in GENES}
    for r in pc["rows"]:
        g = gl.get((r["sample"], r["gene"]))
        if g is None:
            table[r["gene"]]["genomelens_not_scored"] += 1
            continue
        pok, pbad = r["bucket"] in PC_OK, r["bucket"] == "discordant"
        gok, gbad = g in GL_OK, "discordant" in g
        key = ("both_agree_with_getrm" if pok and gok else "pharmcat_discordant_genomelens_agrees" if pbad and gok else "genomelens_discordant_pharmcat_agrees" if gbad and pok
               else "both_discordant" if pbad and gbad else "not_comparable")
        table[r["gene"]][key] += 1
    return {g: dict(c) for g, c in table.items()}


def report(cache: Path, out: Path, subset: str = "development") -> dict:
    pc = score(cache, subset)
    pcdir = pharmcat_dir()
    doc = {"set": subset, "measured_on": {"pharmcat": "v3.4.0", "pharmcat_archive_sha256": json.loads((pcdir / "PINNED.json").read_text())["archive_sha256"], "java": "Eclipse Temurin JRE 17.0.21.1+2 (tools root, pinned installer)",
                           "gvcf_source": DRAGEN + "/<sample>/<sample>.hard-filtered.gvcf.gz (DRAGEN 3.7.6, hg38, 1000 Genomes 30x)", "truth": "validation/public_truth/getrm_pgx.tsv (GeT-RM consolidated table V4; provenance in its header)",
                           "program_commit": "1e3cc276", "preparation": "gVCF slice over pharmcat_regions.bed; records with an alternate genotype kept; PharmCAT preprocessor with -G --absent-to-ref"},
           "samples": pc["samples"], "by_gene": pc["by_gene"], "rows": pc["rows"], "compared_with_genomelens": compare(pc)}
    out.write_text(json.dumps(doc, indent=1) + "\n")
    return doc


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run", action="store_true"), ap.add_argument("--score", action="store_true")
    ap.add_argument("--cache", type=Path, required=True), ap.add_argument("--shard", default="0/1"), ap.add_argument("--samples")
    ap.add_argument("--colorama-shim", help="a folder holding a colour-output stub for the preprocessor (it imports colorama only to colour messages)")
    ap.add_argument("--out", type=Path), ap.add_argument("--report", type=Path, help="write the committed result file (scores, both tools side by side, inputs)")
    a = ap.parse_args(argv)
    if a.report:
        d = report(a.cache, a.report)
        print(json.dumps({"samples": d["samples"], "by_gene": d["by_gene"], "compared": d["compared_with_genomelens"]}, indent=1))
        return 0
    if a.run:
        k, n = (int(x) for x in a.shard.split("/"))
        samples = a.samples.split(",") if a.samples else sorted({s for s, _ in truth()})
        for i, s in enumerate(samples):
            if i % n == k:
                try:
                    run_sample(s, a.cache, a.colorama_shim)
                    print(s, "ok", flush=True)
                except subprocess.CalledProcessError as e:
                    print(s, "FAILED", (e.stderr or b"")[-300:], flush=True)
        return 0
    s = score(a.cache)
    if a.out:
        a.out.write_text(json.dumps(s, indent=1) + "\n")
    print(json.dumps({"samples": s["samples"], "by_gene": s["by_gene"]}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
